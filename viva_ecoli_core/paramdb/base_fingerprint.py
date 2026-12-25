"""Content hashes that replace ``chassis.pkl``'s dual role.

The pickled chassis used to carry two guarantees at once:

* **cross-condition invariance** — two conditions off the same fit share a base
  because their source objects are byte-identical modulo ``.condition``; and
* **base tamper gate** — a thin dir refuses to open against a corrupted base.

No single *persisted* DB artifact is condition-invariant (the DB holds
condition-specific derived configs), so these split in two:

* :func:`neutralized_source_sha256` — hashes the source object neutralized to the
  basal condition (the same bytes the chassis byte-compare used), computed at
  materialize from the transient object and stored in ``meta.json``. Not
  persisted as a pickle.
* :func:`base_content_fingerprint` — hashes the *persisted* base DB content
  (``params`` rows + ``arrays/arrays.parquet``), recomputable at open for the
  tamper gate.
"""
from __future__ import annotations

import hashlib
import pickle
from pathlib import Path

from viva_ecoli_core.paramdb import schema


def base_content_fingerprint(db_dir) -> str:
    """Stable hex sha256 over the persisted base content: every ``params`` row
    in a deterministic order (``__sim_data_extras__`` included, as it is stored
    as a config), plus the raw ``arrays/arrays.parquet`` bytes.
    """
    import duckdb

    db_dir = Path(db_dir)
    h = hashlib.sha256()

    con = duckdb.connect(str(db_dir / "parameters.duckdb"), read_only=True)
    try:
        cols = ", ".join(schema.PARAMS_COLUMNS)
        rows = con.execute(
            f"SELECT {cols} FROM params ORDER BY config_name, node_id, ord"
        ).fetchall()
    finally:
        con.close()
    for row in rows:
        # repr of a tuple of (str|int|None) columns is stable and injective
        # enough for a tamper hash; prefix a separator so rows can't merge.
        h.update(b"\x1e")
        h.update(repr(row).encode("utf-8"))

    arr = db_dir / schema.ARRAYS_SUBDIR / schema.ARRAYS_FILENAME
    if arr.exists():
        h.update(b"\x1d")
        with open(arr, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)

    return h.hexdigest()


def neutralized_source_sha256(sim_data_obj) -> str:
    """Hex sha256 of ``sim_data_obj`` pickled with ``.condition`` reset to the
    basal default — the one per-condition mutation on sim_data. Invariant across
    conditions off the same fit, so it proves two conditions share a base. The
    pickle bytes are produced in-memory and discarded; nothing is written.
    """
    from viva_ecoli_core.paramdb.overlay import _basal_condition_default

    original = getattr(sim_data_obj, "condition", None)
    try:
        sim_data_obj.condition = _basal_condition_default()
        data = pickle.dumps(sim_data_obj, protocol=pickle.HIGHEST_PROTOCOL)
    finally:
        sim_data_obj.condition = original
    return hashlib.sha256(data).hexdigest()
