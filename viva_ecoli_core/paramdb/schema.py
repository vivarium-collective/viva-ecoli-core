"""Schema for the DuckDB parameter DB (Phase 2).

The parameter DB replaces the pickled ``sim_data`` bundle with a queryable,
dill-free store behind the frozen ``LoadSimData.get_*_config()`` seam. Each
cached config is decomposed into a tree of **typed rows** in ``parameters.duckdb``
(one row per node, keyed by ``(config_name, node_id)`` with a human-readable
``key_path``), and large/binary numpy arrays go to ``arrays/arrays.parquet``,
referenced from a row by ``array_id``. Reassembly (``reader.py``) rebuilds the
exact nested dict, proven bit-for-bit by Task 1's ``assert_configs_equal``.

Generic-but-typed by design: the columns are namespace/name/value + units/dtype/
shape/provenance, NOT a reorganization into biological entities (that is Phase 3).
"""
from __future__ import annotations

import json

import numpy as np

#: Bump when the on-disk layout changes incompatibly.
SCHEMA_VERSION: int = 1

DB_FILENAME = "parameters.duckdb"
#: Reserved (non-config) entry in ``params`` holding ``{"unique_names": [...],
#: "dry_mass_inc_dict": {...}}`` — the two values read off the live sim_data.
SIM_DATA_EXTRAS_NAME = "__sim_data_extras__"
ARRAYS_SUBDIR = "arrays"
ARRAYS_FILENAME = "arrays.parquet"


# --- node kinds -------------------------------------------------------------
class Kind:
    NONE = "none"
    SCALAR = "scalar"
    ARRAY = "array_ref"
    SPARSE = "sparse_ref"
    PINT = "quantity_pint"
    UNUM = "quantity_unum"
    MAPPING = "mapping"
    LIST = "list"
    TUPLE = "tuple"
    SET = "set"
    FROZENSET = "frozenset"
    OBJECT = "object"
    BOUND_METHOD = "bound_method"
    #: A node that re-attaches an already-stored object by its node id (object
    #: interning within one config, so a shared instance is stored once).
    ALIAS = "alias"


# --- DDL --------------------------------------------------------------------
PARAMS_DDL = """
CREATE TABLE params (
    config_name  VARCHAR NOT NULL,
    node_id      BIGINT  NOT NULL,
    parent_id    BIGINT,
    ord          BIGINT  NOT NULL,
    edge         VARCHAR,          -- JSON: how this node attaches to its parent
    key_path     VARCHAR,          -- human/debug path from the config root
    kind         VARCHAR NOT NULL,
    value        VARCHAR,          -- JSON payload (scalar value, type name, ...)
    units        VARCHAR,          -- pint/unum unit string
    dtype        VARCHAR,          -- numpy dtype descr (JSON) for arrays/sparse
    shape        VARCHAR,          -- JSON shape for arrays/sparse
    array_id     BIGINT            -- row id into arrays/arrays.parquet
);
"""

META_DDL = """
CREATE TABLE meta (
    schema_version BIGINT NOT NULL
);
"""

PARAMS_COLUMNS = (
    "config_name", "node_id", "parent_id", "ord", "edge", "key_path",
    "kind", "value", "units", "dtype", "shape", "array_id",
)

#: pyarrow schema for arrays/arrays.parquet is built in writer.py; column order:
ARRAY_COLUMNS = ("array_id", "dtype", "shape", "data")


# --- array <-> record (bit-exact, structured/multi-dim/str-dtype safe) ------
def array_to_record(arr: np.ndarray) -> tuple[str, str, bytes]:
    """Serialize an ndarray to ``(dtype_descr_json, shape_json, raw_bytes)``.

    Uses ``numpy.lib.format.dtype_to_descr`` so structured dtypes (incl. subarray
    fields) and unicode/byte dtypes round-trip exactly. Object-dtype arrays cannot
    be stored without pickling and are rejected (caller surfaces the concern).
    """
    if arr.dtype.hasobject:
        raise NotImplementedError(
            f"object-dtype ndarray cannot be stored without pickling (dtype={arr.dtype!r})"
        )
    arr = np.ascontiguousarray(arr)
    descr = np.lib.format.dtype_to_descr(arr.dtype)
    return json.dumps(descr), json.dumps(list(arr.shape)), arr.tobytes()


def record_to_array(dtype_descr_json: str, shape_json: str, data: bytes) -> np.ndarray:
    """Inverse of :func:`array_to_record`.

    The buffer is wrapped in a ``bytearray`` (not immutable ``bytes``) so the
    reconstructed array is WRITEABLE, matching the live-object getters. Several
    consumers mutate or hand their config arrays to Cython kernels that demand a
    writeable buffer (e.g. complexation's ``StochasticSystem.evolve`` over
    ``rates``); a read-only ``np.frombuffer(bytes(...))`` view raised
    ``ValueError: buffer source array is read-only`` at run time.
    """
    dtype = np.lib.format.descr_to_dtype(json.loads(dtype_descr_json))
    shape = tuple(json.loads(shape_json))
    arr = np.frombuffer(bytearray(data), dtype=dtype)
    return arr.reshape(shape)


# --- inline key codec (dict keys: str/int/float/bool/None/np-scalar/tuple) --
def encode_key(k):
    """Encode a dict key to a self-contained JSON-able descriptor (no array refs).

    Preserves numpy scalar key types (e.g. ``np.int32``) and nested tuple keys so
    reconstructed key sets compare equal to the originals.
    """
    if isinstance(k, str) and type(k) is str:
        return {"t": "str", "v": k}
    if isinstance(k, bool):
        return {"t": "bool", "v": bool(k)}
    if isinstance(k, int) and type(k) is int:
        return {"t": "int", "v": int(k)}
    if isinstance(k, float) and type(k) is float:
        return {"t": "float", "v": float(k)}
    if k is None:
        return {"t": "none"}
    if isinstance(k, tuple):
        return {"t": "tuple", "v": [encode_key(x) for x in k]}
    if isinstance(k, np.bool_):
        return {"t": "npbool", "v": bool(k)}
    if isinstance(k, np.integer):
        return {"t": "npint", "dtype": k.dtype.str, "v": int(k)}
    if isinstance(k, np.floating):
        return {"t": "npfloat", "dtype": k.dtype.str, "v": float(k)}
    if isinstance(k, np.str_):
        return {"t": "npstr", "v": str(k)}
    raise NotImplementedError(f"unsupported dict key type: {type(k)!r}")


def decode_key(d):
    t = d["t"]
    if t == "str":
        return d["v"]
    if t == "bool":
        return bool(d["v"])
    if t == "int":
        return int(d["v"])
    if t == "float":
        return float(d["v"])
    if t == "none":
        return None
    if t == "tuple":
        return tuple(decode_key(x) for x in d["v"])
    if t == "npbool":
        return np.bool_(d["v"])
    if t == "npint":
        return np.dtype(d["dtype"]).type(d["v"])
    if t == "npfloat":
        return np.dtype(d["dtype"]).type(d["v"])
    if t == "npstr":
        return np.str_(d["v"])
    raise ValueError(f"unknown key tag: {t!r}")
