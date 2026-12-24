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


BASE_REF_FILENAME = "base_ref.json"
OVERLAY_DB_FILENAME = "overlay.duckdb"
OVERLAY_ARRAYS_FILENAME = "overlay_arrays.parquet"
MODE_ROW, MODE_CONFIG, MODE_DROP = "row", "config", "drop"


def is_thin_dir(db_dir) -> bool:
    return (Path(db_dir) / BASE_REF_FILENAME).exists()


def thin_base_dir(db_dir) -> Path:
    """The shared base dir a thin dir's ``base_ref.json`` points at (a sibling
    under the same store root)."""
    ref = json.loads((Path(db_dir) / BASE_REF_FILENAME).read_text())
    return Path(db_dir).parent / ref["base_key"]


def _thin_build_params(db_dir) -> dict:
    """Build params recorded by a thin dir, merged from BOTH sources so a field
    (e.g. ``condition``) present in either is never lost: ``meta.json`` ``build``
    (always written by ``materialize_param_db``) as the base, overlaid by any
    non-None ``cache_version.json`` ``build_params`` (legacy/bundle path)."""
    db_dir = Path(db_dir)
    out: dict = {}
    meta = db_dir / "meta.json"
    if meta.exists():
        b = json.loads(meta.read_text()).get("build")
        if isinstance(b, dict):
            out.update(b)
    cv = db_dir / "cache_version.json"
    if cv.exists():
        bp = json.loads(cv.read_text()).get("build_params")
        if isinstance(bp, dict):
            out.update({k: v for k, v in bp.items() if v is not None})
    return out


def resolve_chassis(db_dir):
    """``(chassis_path_or_None, condition_or_None)`` for a legacy/base or thin
    dir. The base chassis is condition-NEUTRAL, so a thin dir's recorded
    condition (``cache_version.json`` ``build_params.condition``) must be
    re-applied by the consumer (``LoadSimData(..., condition=X)``)."""
    db_dir = Path(db_dir)
    if not is_thin_dir(db_dir):
        c = db_dir / "chassis.pkl"
        return (str(c) if c.exists() else None), None
    c = thin_base_dir(db_dir) / "chassis.pkl"
    cond = _thin_build_params(db_dir).get("condition")
    return (str(c) if c.exists() else None), cond


def thin_raw_loader_kw(db_dir) -> dict:
    """Raw-loader kwargs (``condition`` / ``fixed_media``, each only when non-None)
    recorded by a thin dir's ``cache_version.json`` ``build_params``; ``{}`` for a
    legacy/base dir.

    SCOPE: the compression's bit-identity guarantee is for CACHED configs +
    initial_state (stored/composed). Non-cached configs are served live from the
    condition-neutral base chassis with condition/fixed_media re-applied, which is
    MORE correct than the legacy full-copy path (``LoadSimData`` defaults
    condition="basal" and overwrites a baked non-basal chassis). Thin vs legacy
    may therefore differ for non-cached configs of non-basal conditions; that is
    a pre-existing legacy quirk, out of parity scope (the parity gate is basal).
    """
    db_dir = Path(db_dir)
    if not is_thin_dir(db_dir):
        return {}
    bp = _thin_build_params(db_dir)
    return {k: bp[k] for k in ("condition", "fixed_media") if bp.get(k) is not None}


class ParamDBReader:
    def __init__(self, db_dir):
        self.db_dir = Path(db_dir)
        self._db_path = self.db_dir / schema.DB_FILENAME
        # A THIN dir (base_ref.json present) holds an overlay over a shared base
        # dir (see paramdb.overlay); a legacy/base dir holds parameters.duckdb.
        self._base_dir: Path | None = None
        self._overlay_db_path: Path | None = None
        if (self.db_dir / BASE_REF_FILENAME).exists():
            self._base_dir = thin_base_dir(self.db_dir)
            self._db_path = self._base_dir / schema.DB_FILENAME
            self._overlay_db_path = self.db_dir / OVERLAY_DB_FILENAME
            if not self._db_path.exists():
                raise FileNotFoundError(
                    f"thin parameter DB {self.db_dir} references missing base "
                    f"{self._base_dir}")
            if not self._overlay_db_path.exists():
                raise FileNotFoundError(f"no overlay DB at {self._overlay_db_path}")
        elif not self._db_path.exists():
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
        if self._overlay_db_path is not None:
            rows = self._compose_overlay(rows)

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

    def _compose_overlay(self, base_rows):
        """Base rows patched by the overlay (rules: see ``paramdb.overlay``)."""
        import duckdb

        cols = schema.PARAMS_COLUMNS
        ci = cols.index("config_name")
        ni = cols.index("node_id")
        con = duckdb.connect(str(self._overlay_db_path), read_only=True)
        try:
            ov_rows = con.execute(
                f"SELECT {', '.join(cols)} FROM params").fetchall()
            modes = dict(con.execute(
                "SELECT config_name, mode FROM overlay_meta").fetchall())
        finally:
            con.close()
        if not modes and not ov_rows:
            return base_rows
        ov_by_cfg: dict[str, dict] = {}
        for r in ov_rows:
            ov_by_cfg.setdefault(r[ci], {})[r[ni]] = r
        out = []
        for r in base_rows:
            mode = modes.get(r[ci])
            if mode is None:
                out.append(r)
            elif mode == MODE_ROW:
                rep = ov_by_cfg.get(r[ci], {}).get(r[ni])
                out.append(rep if rep is not None else r)
            # 'config' / 'drop': base rows ignored
        for name, nodes in ov_by_cfg.items():
            if name not in modes:
                continue  # stray overlay rows for a config absent from
                # overlay_meta: base only (never duplicate)
            if modes[name] == MODE_CONFIG:
                out.extend(nodes.values())
            elif modes.get(name) == MODE_ROW:
                # overlay rows with no base counterpart (not expected) are kept
                base_ids = {r[ni] for r in base_rows if r[ci] == name}
                out.extend(r for n, r in nodes.items() if n not in base_ids)
        return out

    def _load_arrays(self):
        if self._arrays is not None:
            return
        import pyarrow.parquet as pq

        def _read(path):
            table = pq.read_table(path)
            return zip(table.column("array_id").to_pylist(),
                       table.column("dtype").to_pylist(),
                       table.column("shape").to_pylist(),
                       table.column("data").to_pylist())

        d: dict[int, tuple[str, str, bytes]] = {}
        root = self._base_dir if self._base_dir is not None else self.db_dir
        for aid, dt, sh, da in _read(
                root / schema.ARRAYS_SUBDIR / schema.ARRAYS_FILENAME):
            d[aid] = (dt, sh, da)
        if self._base_dir is not None:
            oap = self.db_dir / OVERLAY_ARRAYS_FILENAME
            if oap.exists():  # overlay ids are disjoint from the base's
                for aid, dt, sh, da in _read(oap):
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
