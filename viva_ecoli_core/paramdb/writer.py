"""Writer: decompose cached configs into typed rows + array parquet, in DuckDB.

``write_param_db(configs, out_dir)`` emits ``out_dir/parameters.duckdb`` (the
``params`` + ``meta`` tables) and ``out_dir/arrays/arrays.parquet`` (binary array
payloads), and returns ``out_dir``. The decomposition is recursive and lossless:
see :mod:`viva_ecoli_core.paramdb.schema` for the node kinds and
:mod:`viva_ecoli_core.paramdb.reader` for reassembly.
"""
from __future__ import annotations

import json
import os
import types
from pathlib import Path

import numpy as np

from viva_ecoli_core.paramdb import functions, schema
from viva_ecoli_core.paramdb.schema import Kind, encode_key


def _is_unum(x) -> bool:
    t = type(x)
    return t.__name__ == "Unum" and t.__module__.startswith("unum")


def _is_pint(x) -> bool:
    return (
        type(x).__module__.startswith("pint")
        and hasattr(x, "magnitude")
        and hasattr(x, "units")
    )


def _is_sparse(x) -> bool:
    return type(x).__module__.startswith("scipy.sparse")


def _type_ref(obj) -> str:
    t = type(obj)
    return f"{t.__module__}:{t.__qualname__}"


class _Encoder:
    """Flattens one config into ``params`` rows + array records.

    Object graphs are interned by ``id`` within a single config so a Metabolism
    instance shared by several bound methods is stored once.
    """

    def __init__(self, config_name: str, arrays: list):
        self.config_name = config_name
        self.arrays = arrays  # shared across configs: list of (dtype, shape, bytes)
        self.rows: list[dict] = []
        self._next_id = 0
        self._memo: dict[int, int] = {}  # id(obj) -> node_id (object interning)

    # -- row/array helpers --------------------------------------------------
    def _new_id(self) -> int:
        nid = self._next_id
        self._next_id += 1
        return nid

    def _add_array(self, arr: np.ndarray) -> tuple[int, str, str]:
        dtype_json, shape_json, data = schema.array_to_record(np.asarray(arr))
        array_id = len(self.arrays)
        self.arrays.append((array_id, dtype_json, shape_json, data))
        return array_id, dtype_json, shape_json

    def _emit(self, *, node_id, parent_id, ord_, edge, key_path, kind,
              value=None, units=None, dtype=None, shape=None, array_id=None):
        self.rows.append({
            "config_name": self.config_name,
            "node_id": node_id,
            "parent_id": parent_id,
            "ord": ord_,
            "edge": None if edge is None else json.dumps(edge),
            "key_path": key_path,
            "kind": kind,
            "value": None if value is None else json.dumps(value),
            "units": units,
            "dtype": dtype,
            "shape": shape,
            "array_id": array_id,
        })

    # -- edge/key-path helpers ---------------------------------------------
    @staticmethod
    def _child_path(parent_path: str, edge) -> str:
        if edge is None:
            return parent_path
        if "key" in edge:
            return f"{parent_path}[{edge['key'].get('v', edge['key']['t'])!r}]"
        if "i" in edge:
            return f"{parent_path}[{edge['i']}]"
        if "s" in edge:
            return f"{parent_path}.{edge['s']}"
        return parent_path

    # -- main recursion -----------------------------------------------------
    def encode(self, obj, *, parent_id, ord_, edge, key_path):
        # Object interning: same instance referenced twice -> one stored node.
        if (parent_id is not None and _should_intern(obj)
                and id(obj) in self._memo):
            # Re-attach via a lightweight alias row pointing at the shared node.
            nid = self._new_id()
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.ALIAS,
                       value={"target": self._memo[id(obj)]})
            return nid

        nid = self._new_id()

        # None
        if obj is None:
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.NONE)
            return nid

        # ndarray
        if isinstance(obj, np.ndarray):
            array_id, dtype_json, shape_json = self._add_array(obj)
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.ARRAY,
                       dtype=dtype_json, shape=shape_json, array_id=array_id)
            return nid

        # scipy sparse
        if _is_sparse(obj):
            self._encode_sparse(obj, nid, parent_id, ord_, edge, key_path)
            return nid

        # pint Quantity
        if _is_pint(obj):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.PINT, units=str(obj.units))
            self.encode(obj.magnitude, parent_id=nid, ord_=0,
                        edge={"s": "mag"}, key_path=key_path + ".magnitude")
            return nid

        # Unum
        if _is_unum(obj):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.UNUM, units=obj.strUnit(),
                       value={"unit": dict(obj._unit), "normal": bool(obj._normal)})
            self.encode(obj._value, parent_id=nid, ord_=0,
                        edge={"s": "value"}, key_path=key_path + ".value")
            return nid

        # numpy scalar
        if isinstance(obj, np.generic):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.SCALAR,
                       value=_encode_np_scalar(obj))
            return nid

        # python scalars (bool before int; str is exact)
        if isinstance(obj, bool):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.SCALAR,
                       value={"t": "bool", "v": bool(obj)})
            return nid
        if isinstance(obj, int):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.SCALAR,
                       value={"t": "int", "v": int(obj)})
            return nid
        if isinstance(obj, float):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.SCALAR,
                       value={"t": "float", "v": float(obj)})
            return nid
        if isinstance(obj, str):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.SCALAR,
                       value={"t": "str", "v": str(obj)})
            return nid
        if isinstance(obj, bytes):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.SCALAR,
                       value={"t": "bytes", "v": obj.hex()})
            return nid

        # bound method -> owner object + name (owner decomposed recursively)
        if isinstance(obj, types.MethodType):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.BOUND_METHOD,
                       value={"name": obj.__func__.__name__})
            self.encode(obj.__self__, parent_id=nid, ord_=0,
                        edge={"s": "self"}, key_path=key_path + ".__self__")
            return nid

        # dict -> mapping
        if isinstance(obj, dict):
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.MAPPING)
            for i, (k, v) in enumerate(obj.items()):
                kedge = {"key": encode_key(k)}
                self.encode(v, parent_id=nid, ord_=i, edge=kedge,
                            key_path=self._child_path(key_path, kedge))
            return nid

        # list / tuple / set / frozenset
        if isinstance(obj, (list, tuple, set, frozenset)):
            if isinstance(obj, list):
                kind = Kind.LIST
            elif isinstance(obj, tuple):
                kind = Kind.TUPLE
            elif isinstance(obj, frozenset):
                kind = Kind.FROZENSET
            else:
                kind = Kind.SET
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=kind)
            # sets are unordered; sort by repr for a deterministic on-disk order
            items = list(obj)
            if isinstance(obj, (set, frozenset)):
                items = sorted(items, key=repr)
            for i, v in enumerate(items):
                iedge = {"i": i}
                self.encode(v, parent_id=nid, ord_=i, edge=iedge,
                            key_path=self._child_path(key_path, iedge))
            return nid

        # plain object (reconstructed by type + __dict__ state)
        if _should_intern(obj):
            self._memo[id(obj)] = nid
            state = _object_state(obj)
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.OBJECT,
                       value={"type": _type_ref(obj)})
            self.encode(state, parent_id=nid, ord_=0, edge={"s": "state"},
                        key_path=key_path + ".__dict__")
            return nid

        raise NotImplementedError(
            f"cannot serialize value of type {type(obj)!r} at {key_path} "
            f"without pickling"
        )

    def _encode_sparse(self, obj, nid, parent_id, ord_, edge, key_path):
        fmt = obj.format
        self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                   key_path=key_path, kind=Kind.SPARSE,
                   value={"fmt": fmt, "dtype": obj.dtype.str},
                   shape=json.dumps(list(obj.shape)))
        if fmt in ("csr", "csc"):
            comps = [("data", obj.data), ("indices", obj.indices),
                     ("indptr", obj.indptr)]
        elif fmt == "coo":
            comps = [("data", obj.data), ("row", obj.row), ("col", obj.col)]
        else:
            coo = obj.tocoo()
            self.rows.pop()  # re-emit as coo
            self._emit(node_id=nid, parent_id=parent_id, ord_=ord_, edge=edge,
                       key_path=key_path, kind=Kind.SPARSE,
                       value={"fmt": "coo", "dtype": coo.dtype.str,
                              "orig_fmt": fmt},
                       shape=json.dumps(list(coo.shape)))
            comps = [("data", coo.data), ("row", coo.row), ("col", coo.col)]
        for i, (name, arr) in enumerate(comps):
            self.encode(np.asarray(arr), parent_id=nid, ord_=i,
                        edge={"s": name}, key_path=f"{key_path}.{name}")


def _encode_np_scalar(obj: np.generic) -> dict:
    if isinstance(obj, np.str_):
        return {"t": "np_str", "v": str(obj)}
    if isinstance(obj, np.bool_):
        return {"t": "np", "dtype": obj.dtype.str, "v": bool(obj)}
    if isinstance(obj, np.integer):
        return {"t": "np", "dtype": obj.dtype.str, "v": int(obj)}
    if isinstance(obj, np.floating):
        return {"t": "np", "dtype": obj.dtype.str, "v": float(obj)}
    if isinstance(obj, np.bytes_):
        return {"t": "np_bytes", "dtype": obj.dtype.str, "v": bytes(obj).hex()}
    raise NotImplementedError(f"unsupported numpy scalar: {type(obj)!r}")


def _should_intern(obj) -> bool:
    """A reconstruct-by-type-and-__dict__ plain object (not builtin/array/func)."""
    if isinstance(obj, (np.ndarray, np.generic, type)):
        return False
    if callable(obj) and not hasattr(obj, "__dict__"):
        return False
    if _is_unum(obj) or _is_pint(obj) or _is_sparse(obj):
        return False
    return hasattr(obj, "__dict__")


def _object_state(obj) -> dict:
    """The instance ``__dict__`` to store for a plain-object node."""
    return dict(vars(obj))


def write_param_db(configs: dict[str, dict], out_dir, *,
                   sim_data_extras: dict | None = None) -> Path:
    """Write ``configs`` to a parameter DB under ``out_dir``; return ``out_dir``.

    Emits ``out_dir/parameters.duckdb`` and ``out_dir/arrays/arrays.parquet``.

    ``sim_data_extras`` (``{"unique_names": [...], "dry_mass_inc_dict": {...}}``)
    holds the two non-config values the composite builders read off the live
    ``sim_data``. It is stored as one reserved config row-tree named
    :data:`schema.SIM_DATA_EXTRAS_NAME` (same typed-row encoding, so the Unum
    values keep their units), keeping the schema unchanged. Legacy DBs lack it.
    """
    import duckdb
    import pyarrow as pa
    import pyarrow.parquet as pq

    out_dir = Path(out_dir)
    arrays_dir = out_dir / schema.ARRAYS_SUBDIR
    arrays_dir.mkdir(parents=True, exist_ok=True)
    db_path = out_dir / schema.DB_FILENAME
    if db_path.exists():
        db_path.unlink()

    arrays: list = []
    all_rows: list[dict] = []
    to_write = dict(configs)
    if sim_data_extras is not None:
        to_write[schema.SIM_DATA_EXTRAS_NAME] = sim_data_extras
    for name, cfg in to_write.items():
        # Fail loud at write time if a {_function/_data} spec names a function the
        # registry can't resolve — the reader stores specs as generic mappings and
        # resolve_config would only blow up later, far from the cause.
        unregistered = sorted({
            fn for fn in functions.spec_function_names(cfg)
            if not functions.is_registered(fn)
        })
        if unregistered:
            raise ValueError(
                f"config {name!r} references unregistered _function name(s): "
                f"{unregistered}"
            )
        enc = _Encoder(name, arrays)
        enc.encode(cfg, parent_id=None, ord_=0, edge=None, key_path=f"<{name}>")
        all_rows.extend(enc.rows)

    # --- arrays parquet (always written, so arrays/*.parquet exists) --------
    if arrays:
        ids, dtypes, shapes, datas = zip(*arrays)
    else:
        ids, dtypes, shapes, datas = [], [], [], []
    arr_table = pa.table({
        "array_id": pa.array(list(ids), type=pa.int64()),
        "dtype": pa.array(list(dtypes), type=pa.string()),
        "shape": pa.array(list(shapes), type=pa.string()),
        "data": pa.array(list(datas), type=pa.binary()),
    })
    pq.write_table(arr_table, arrays_dir / schema.ARRAYS_FILENAME)

    # --- duckdb -------------------------------------------------------------
    cols = schema.PARAMS_COLUMNS
    col_types = {
        "config_name": pa.string(), "node_id": pa.int64(),
        "parent_id": pa.int64(), "ord": pa.int64(), "edge": pa.string(),
        "key_path": pa.string(), "kind": pa.string(), "value": pa.string(),
        "units": pa.string(), "dtype": pa.string(), "shape": pa.string(),
        "array_id": pa.int64(),
    }
    params_table = pa.table({
        c: pa.array([r[c] for r in all_rows], type=col_types[c]) for c in cols
    })

    con = duckdb.connect(str(db_path))
    try:
        con.execute(schema.META_DDL)
        con.execute(schema.PARAMS_DDL)
        con.execute("INSERT INTO meta VALUES (?)", [schema.SCHEMA_VERSION])
        if all_rows:
            # Bulk-insert from an Arrow table (orders of magnitude faster than a
            # row-by-row executemany for the ~hundreds-of-thousands of nodes).
            con.register("params_in", params_table)
            con.execute(
                f"INSERT INTO params ({', '.join(cols)}) "
                f"SELECT {', '.join(cols)} FROM params_in"
            )
            con.unregister("params_in")
    finally:
        con.close()

    return out_dir
