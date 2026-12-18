"""Per-(compartment, class) bulk stores with O(1) gather/scatter.

``partition_bulk`` splits a flat bulk structured array into sub-arrays keyed
by ``(compartment, class)``. The returned ``BulkIndex`` keeps precomputed
global index arrays, so ``gather``/``scatter`` are vectorized fancy indexing
with no per-call searches. All functions are pure.
"""

from dataclasses import dataclass

import numpy as np

StoreKey = tuple[str, str]


@dataclass
class BulkIndex:
    """Global <-> local index maps for the per-class stores.

    ``global_idx[key][j]`` is the flat-array position of local row ``j`` of
    store ``key``. ``local_idx[g]`` is the row of flat position ``g`` within
    its store, and ``store_of[g]`` the position of its key in ``keys``.
    """

    keys: list[StoreKey]
    ids: dict[StoreKey, np.ndarray]
    global_idx: dict[StoreKey, np.ndarray]
    local_idx: np.ndarray
    store_of: np.ndarray
    n_total: int
    dtype: np.dtype


def partition_bulk(
    bulk_struct: np.ndarray, classification: dict
) -> tuple[dict[StoreKey, np.ndarray], BulkIndex]:
    """Split a flat bulk array into per-(compartment, class) sub-arrays.

    Returns ``(stores, index)``. Raises KeyError if an id is unclassified and
    ValueError if ``bulk_struct`` has duplicate ids.
    Row order within a store follows the flat order. dtype is preserved.
    """
    ids = bulk_struct["id"]
    n = len(ids)
    if len(np.unique(ids)) != n:
        dups = sorted({str(i) for i in ids if np.count_nonzero(ids == i) > 1})
        raise ValueError(f"duplicate bulk ids: {dups[:10]}")
    labels = [tuple(classification[str(i)]) for i in ids]
    keys = sorted(set(labels))
    key_pos = {k: p for p, k in enumerate(keys)}
    store_of = np.fromiter((key_pos[l] for l in labels), dtype=np.int64, count=n)
    local_idx = np.zeros(n, dtype=np.int64)
    stores, global_idx, ids_by = {}, {}, {}
    for k, p in key_pos.items():
        g = np.flatnonzero(store_of == p)
        local_idx[g] = np.arange(len(g))
        global_idx[k] = g
        stores[k] = bulk_struct[g].copy()
        ids_by[k] = stores[k]["id"].copy()
    index = BulkIndex(keys, ids_by, global_idx, local_idx, store_of, n,
                      bulk_struct.dtype)
    return stores, index


def gather(stores: dict, index: BulkIndex) -> np.ndarray:
    """Flat per-id count vector (in original flat order) from the stores."""
    flat = np.empty(index.n_total, dtype=index.dtype["count"])
    for k in index.keys:
        flat[index.global_idx[k]] = stores[k]["count"]
    return flat


def scatter(flat_counts: np.ndarray, index: BulkIndex, stores: dict | None = None) -> dict:
    """Write flat counts into per-class stores.

    With ``stores`` given, updates their ``count`` in place (other fields
    untouched) and returns it. Without ``stores``, builds fresh stores, but only
    when the dtype is just ``id``/``count``; otherwise raises ValueError.
    """
    flat_counts = np.asarray(flat_counts)
    if flat_counts.shape != (index.n_total,):
        raise ValueError(
            f"flat_counts has shape {flat_counts.shape}, expected ({index.n_total},)")
    if stores is None:
        extra = [f for f in index.dtype.names if f not in ("id", "count")]
        if extra:
            raise ValueError(
                f"fresh scatter would drop fields {extra} (submass); "
                "pass `stores` to update counts in place and preserve them")
        stores = {}
    else:
        if set(stores) != set(index.keys):
            raise ValueError("stores keys do not match index keys")
        for k in index.keys:
            if stores[k].shape != (len(index.global_idx[k]),):
                raise ValueError(
                    f"store {k} has shape {stores[k].shape}, expected "
                    f"({len(index.global_idx[k])},)")
    if not stores:
        for k in index.keys:
            s = np.zeros(len(index.global_idx[k]), dtype=index.dtype)
            s["id"] = index.ids[k]
            stores[k] = s
    for k in index.keys:
        stores[k]["count"] = flat_counts[index.global_idx[k]]
    return stores
