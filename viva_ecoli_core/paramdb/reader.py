"""Reader: reassemble the exact nested config dicts from the parameter DB.

``ParamDBReader(db_dir).get_config(name)`` rebuilds the config bit-for-bit (proven
by Task 1's ``assert_configs_equal``) from the ``params`` rows + ``arrays`` parquet
written by :mod:`viva_ecoli_core.paramdb.writer`. No sim_data / live loader is
consulted and nothing is unpickled.
"""
from __future__ import annotations

import importlib
import json
from pathlib import Path

import numpy as np

from viva_ecoli_core.paramdb import schema
from viva_ecoli_core.paramdb.schema import Kind, decode_key, record_to_array


class ParamDBReader:
    def __init__(self, db_dir):
        self.db_dir = Path(db_dir)
        self._db_path = self.db_dir / schema.DB_FILENAME
        if not self._db_path.exists():
            raise FileNotFoundError(f"no parameter DB at {self._db_path}")
        self._arrays: dict[int, tuple[str, str, bytes]] | None = None
        self._by_config: dict[str, dict] | None = None
        self._schema_version: int | None = None

    # -- lazy loads ---------------------------------------------------------
    def _load(self):
        if self._by_config is not None:
            return
        import duckdb

        con = duckdb.connect(str(self._db_path), read_only=True)
        try:
            (self._schema_version,) = con.execute(
                "SELECT schema_version FROM meta"
            ).fetchone()
            cols = schema.PARAMS_COLUMNS
            rows = con.execute(
                f"SELECT {', '.join(cols)} FROM params"
            ).fetchall()
        finally:
            con.close()

        by_config: dict[str, dict] = {}
        for raw in rows:
            r = dict(zip(cols, raw))
            cfg = by_config.setdefault(
                r["config_name"], {"by_id": {}, "children": {}, "root": None}
            )
            cfg["by_id"][r["node_id"]] = r
            cfg["children"].setdefault(r["parent_id"], []).append(r)
            if r["parent_id"] is None:
                cfg["root"] = r["node_id"]
        for cfg in by_config.values():
            for kids in cfg["children"].values():
                kids.sort(key=lambda r: r["ord"])
        self._by_config = by_config

    def _load_arrays(self):
        if self._arrays is not None:
            return
        import pyarrow.parquet as pq

        path = self.db_dir / schema.ARRAYS_SUBDIR / schema.ARRAYS_FILENAME
        table = pq.read_table(path)
        d: dict[int, tuple[str, str, bytes]] = {}
        ids = table.column("array_id").to_pylist()
        dtypes = table.column("dtype").to_pylist()
        shapes = table.column("shape").to_pylist()
        datas = table.column("data").to_pylist()
        for aid, dt, sh, da in zip(ids, dtypes, shapes, datas):
            d[aid] = (dt, sh, da)
        self._arrays = d

    # -- public API ---------------------------------------------------------
    @property
    def schema_version(self) -> int:
        self._load()
        return self._schema_version

    def config_names(self) -> list[str]:
        self._load()
        return [n for n in self._by_config if n != schema.SIM_DATA_EXTRAS_NAME]

    def get_sim_data_extras(self) -> dict | None:
        """``{"unique_names", "dry_mass_inc_dict"}`` or None for a legacy DB."""
        self._load()
        if schema.SIM_DATA_EXTRAS_NAME not in self._by_config:
            return None
        return self.get_config(schema.SIM_DATA_EXTRAS_NAME)

    def get_config(self, name: str, time_step: int = 1) -> dict:
        self._load()
        if name not in self._by_config:
            raise KeyError(f"config {name!r} not in parameter DB")
        self._load_arrays()
        cfg = self._by_config[name]
        decoded = self._decode(cfg, cfg["root"], cache={})
        # The DB is built once (at time_step=1) and embeds ``"time_step": 1``.
        # ``time_step`` is a pure passthrough in sim_data.py (it only ever appears
        # as the literal config key ``"time_step": time_step`` — never used in a
        # computation), so honor the requested step by substituting it into every
        # ``time_step`` key, exactly as a live getter would have set it.
        _apply_time_step(decoded, int(time_step))
        return decoded

    # -- decode -------------------------------------------------------------
    def _children(self, cfg, node_id) -> list:
        return cfg["children"].get(node_id, [])

    def _child_by_edge(self, cfg, node_id, sentinel):
        for r in self._children(cfg, node_id):
            if r["edge"] and json.loads(r["edge"]).get("s") == sentinel:
                return r
        raise KeyError(f"missing child edge {sentinel!r} under node {node_id}")

    def _decode(self, cfg, node_id, cache):
        if node_id in cache:
            return cache[node_id]
        r = cfg["by_id"][node_id]
        kind = r["kind"]
        value = json.loads(r["value"]) if r["value"] is not None else None

        if kind == Kind.ALIAS:
            out = self._decode(cfg, value["target"], cache)
            cache[node_id] = out
            return out
        if kind == Kind.NONE:
            cache[node_id] = None
            return None
        if kind == Kind.SCALAR:
            out = _decode_scalar(value)
            cache[node_id] = out
            return out
        if kind == Kind.ARRAY:
            dt, sh, da = self._arrays[r["array_id"]]
            out = record_to_array(dt, sh, da)
            cache[node_id] = out
            return out
        if kind == Kind.SPARSE:
            out = self._decode_sparse(cfg, node_id, value, r, cache)
            cache[node_id] = out
            return out
        if kind == Kind.PINT:
            from viva_ecoli_core.types.quantity import ureg

            mag = self._decode(cfg, self._child_by_edge(cfg, node_id, "mag")["node_id"], cache)
            out = ureg.Quantity(mag, r["units"])
            cache[node_id] = out
            return out
        if kind == Kind.UNUM:
            from unum import Unum

            val = self._decode(cfg, self._child_by_edge(cfg, node_id, "value")["node_id"], cache)
            out = Unum(dict(value["unit"]), val)
            try:
                out._normal = bool(value["normal"])
            except Exception:  # noqa: BLE001
                pass
            cache[node_id] = out
            return out
        if kind == Kind.MAPPING:
            out: dict = {}
            cache[node_id] = out
            for child in self._children(cfg, node_id):
                k = decode_key(json.loads(child["edge"])["key"])
                out[k] = self._decode(cfg, child["node_id"], cache)
            return out
        if kind in (Kind.LIST, Kind.TUPLE, Kind.SET, Kind.FROZENSET):
            items = [self._decode(cfg, c["node_id"], cache)
                     for c in self._children(cfg, node_id)]
            out = {
                Kind.LIST: list, Kind.TUPLE: tuple,
                Kind.SET: set, Kind.FROZENSET: frozenset,
            }[kind](items)
            cache[node_id] = out
            return out
        if kind == Kind.BOUND_METHOD:
            owner = self._decode(cfg, self._child_by_edge(cfg, node_id, "self")["node_id"], cache)
            out = getattr(owner, value["name"])
            cache[node_id] = out
            return out
        if kind == Kind.OBJECT:
            cls = _resolve_type(value["type"])
            obj = cls.__new__(cls)
            cache[node_id] = obj  # register before filling, for cycle safety
            state = self._decode(cfg, self._child_by_edge(cfg, node_id, "state")["node_id"], cache)
            obj.__dict__.update(state)
            return obj

        raise ValueError(f"unknown node kind {kind!r} at node {node_id}")

    def _decode_sparse(self, cfg, node_id, value, r, cache):
        import scipy.sparse as sp

        fmt = value["fmt"]
        shape = tuple(json.loads(r["shape"]))
        comp = {}
        for child in self._children(cfg, node_id):
            s = json.loads(child["edge"])["s"]
            comp[s] = self._decode(cfg, child["node_id"], cache)
        if fmt == "csr":
            m = sp.csr_matrix((comp["data"], comp["indices"], comp["indptr"]), shape=shape)
        elif fmt == "csc":
            m = sp.csc_matrix((comp["data"], comp["indices"], comp["indptr"]), shape=shape)
        elif fmt == "coo":
            m = sp.coo_matrix((comp["data"], (comp["row"], comp["col"])), shape=shape)
            orig = value.get("orig_fmt")
            if orig and orig != "coo":
                m = m.asformat(orig)
        else:  # pragma: no cover - writer only emits the above
            raise ValueError(f"unknown sparse format {fmt!r}")
        return m


def _apply_time_step(obj, time_step: int) -> None:
    """Recursively set every ``"time_step"`` config key to ``time_step`` in place."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k == "time_step":
                obj[k] = time_step
            else:
                _apply_time_step(v, time_step)
    elif isinstance(obj, (list, tuple, set, frozenset)):
        for v in obj:
            _apply_time_step(v, time_step)


def _decode_scalar(value: dict):
    t = value["t"]
    if t == "int":
        return int(value["v"])
    if t == "float":
        return float(value["v"])
    if t == "bool":
        return bool(value["v"])
    if t == "str":
        return value["v"]
    if t == "bytes":
        return bytes.fromhex(value["v"])
    if t == "np_str":
        return np.str_(value["v"])
    if t == "np_bytes":
        return np.dtype(value["dtype"]).type(bytes.fromhex(value["v"]))
    if t == "np":
        return np.dtype(value["dtype"]).type(value["v"])
    raise ValueError(f"unknown scalar tag {t!r}")


def _resolve_type(type_ref: str):
    module_name, qualname = type_ref.split(":", 1)
    obj = importlib.import_module(module_name)
    for part in qualname.split("."):
        obj = getattr(obj, part)
    return obj
