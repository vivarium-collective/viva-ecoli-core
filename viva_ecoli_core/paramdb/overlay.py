"""Base + thin-overlay split of a freshly built parameter-DB dir.

A full build writes ``parameters.duckdb`` + ``arrays/arrays.parquet`` +
``chassis.pkl`` + ``meta.json`` (+ ``initial_state.json``, ``cache_version.json``).
Almost all of that is condition-invariant. :func:`split_to_base_overlay` stores
the invariant artifact ONCE under a shared base dir and leaves the per-condition
dir as a thin overlay.

On-disk contract (consumed by the Task-3 reader)
------------------------------------------------
Base dir ``<store_root>/<base_key>/``: ``parameters.duckdb``,
``arrays/arrays.parquet``, ``chassis.pkl``, ``meta.json`` (first builder's).

Thin dir ``<store_root>/<fit_content_key>/``:

* ``base_ref.json``  ``{"base_key": ..., "base_chassis_sha256": ...}`` (also the
  completeness marker). The base chassis is condition-NEUTRAL (``.condition`` =
  basal default; see ``write_neutral_chassis``); verify the served chassis against
  this sha, not the thin ``meta.json``.
* ``overlay.duckdb`` tables ``meta`` (schema_version), ``params`` (same columns
  as the base ``params``) and ``overlay_meta(config_name, mode)``.
* ``overlay_arrays.parquet`` (omitted when empty) same columns as the base
  arrays parquet. Its ``array_id`` values are DISJOINT from the base ids
  (``> max(base ids)``), so one id space: look up an overlay row's ``array_id``
  in the overlay arrays if present there, else in the base arrays. Overlay rows
  already point at the base id whenever the base holds identical array content.
* ``initial_state.json``, ``cache_version.json``, ``meta.json`` verbatim.

Per-config ``overlay_meta.mode``:

* ``row``    tree structure identical to base; ``params`` holds only the rows
             whose value/units/array content differ. Compose: base rows with the
             same ``(config_name, node_id)`` replaced by the overlay row.
* ``config`` tree structure changed; ``params`` holds ALL rows of the config.
             Compose: use ONLY the overlay rows, ignore base rows.
* ``drop``   config exists in the base but not in this condition; no overlay
             rows. Compose: omit the config.
Configs absent from ``overlay_meta`` use the base rows unchanged.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path

from viva_ecoli_core.paramdb import schema

BASE_REF_FILENAME = "base_ref.json"
OVERLAY_DB_FILENAME = "overlay.duckdb"
OVERLAY_ARRAYS_FILENAME = "overlay_arrays.parquet"
CHASSIS_FILENAME = "chassis.pkl"
META_FILENAME = "meta.json"
PASSTHROUGH_FILES = ("initial_state.json", "cache_version.json", META_FILENAME)

MODE_ROW, MODE_CONFIG, MODE_DROP = "row", "config", "drop"

OVERLAY_META_DDL = """
CREATE TABLE overlay_meta (
    config_name VARCHAR NOT NULL,
    mode        VARCHAR NOT NULL   -- 'row' | 'config' | 'drop'
);
"""

#: Columns that define tree structure (everything but value/units/array content).
_STRUCT_COLS = ("node_id", "parent_id", "ord", "edge", "key_path", "kind",
                "dtype", "shape")
_STRUCT_SELECT = ", ".join(_STRUCT_COLS) + ", (array_id IS NULL) AS no_arr"
_NODE_SELECT = ("config_name, node_id, parent_id, ord, edge, key_path, kind, "
                "value, units, dtype, shape, (array_id IS NULL) AS no_arr")


class OverlayError(RuntimeError):
    """Base for overlay split failures."""


class BaseArtifactMismatch(OverlayError):
    """A freshly built condition-invariant artifact differs from the stored base."""


class OverlayRoundTripError(OverlayError):
    """base + overlay did not reproduce the condition DB (a writer bug)."""


def _arrays_path(d: Path) -> Path:
    return Path(d) / schema.ARRAYS_SUBDIR / schema.ARRAYS_FILENAME


def _array_hash(dtype: str, shape: str, data: bytes) -> str:
    h = hashlib.sha256()
    h.update(dtype.encode())
    h.update(b"\0")
    h.update(shape.encode())
    h.update(b"\0")
    h.update(data)
    return h.hexdigest()


def _read_arrays(path: Path) -> dict:
    """``{array_id: (dtype, shape, data)}``; empty if the file is absent."""
    if not Path(path).exists():
        return {}
    import pyarrow.parquet as pq

    t = pq.read_table(path)
    return {
        a: (d, s, b) for a, d, s, b in zip(
            t.column("array_id").to_pylist(), t.column("dtype").to_pylist(),
            t.column("shape").to_pylist(), t.column("data").to_pylist())
    }


def _files_equal(a: Path, b: Path) -> bool:
    import filecmp

    return filecmp.cmp(a, b, shallow=False)


def _basal_condition_default() -> str:
    """The ``condition`` a basal (``condition=None``) build leaves on
    ``sim_data``: ``LoadSimData.__init__`` always assigns its own ``condition``
    default to ``sim_data.condition`` (materialize omits the kwarg for None), so
    the basal value is that signature default. Derived, not hardcoded."""
    import inspect

    from viva_ecoli_core.library.sim_data import LoadSimData

    return inspect.signature(LoadSimData.__init__).parameters["condition"].default


def write_neutral_chassis(src, dst, *, condition=None) -> None:
    """Write a condition-NEUTRAL copy of the pickled chassis ``src`` to ``dst``.

    CONTRACT: ``LoadSimData.__init__`` sets ``sim_data.condition`` and the
    materialized ``chassis.pkl`` is that mutated object, so a raw chassis bakes
    its condition in. ``.condition`` is the ONLY per-condition mutation to
    sim_data. The shared base therefore stores the chassis re-pickled with
    ``.condition`` set to the basal default (== what a ``condition=None`` build
    yields). The reader re-applies a non-basal condition via
    ``LoadSimData(sim_data_path=<base chassis>, condition=X)``; a basal thin dir
    needs no re-apply. Both the stored base chassis and the byte-compare basis are
    this neutral form (unpickle -> set -> re-pickle, identically for every
    condition, so the compare is on equal footing).
    """
    import pickle

    with open(src, "rb") as fh:
        obj = pickle.load(fh)
    obj.condition = _basal_condition_default() if condition is None else condition
    with open(dst, "wb") as fh:
        pickle.dump(obj, fh, protocol=pickle.HIGHEST_PROTOCOL)


def file_sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assert_base_invariants(stage_dir, base_dir) -> None:
    """Fail loud if the freshly built invariant artifact disagrees with an
    existing base. The condition-NEUTRALIZED chassis (see
    :func:`write_neutral_chassis`) must be byte-identical to the stored base
    chassis. The DB/arrays are *meant* to differ by condition and are covered by
    the diff + round-trip check instead, so any variation is captured exactly
    rather than assumed away.
    """
    import tempfile

    stage_dir, base_dir = Path(stage_dir), Path(base_dir)
    stored = base_dir / CHASSIS_FILENAME
    fd, tmp = tempfile.mkstemp(prefix=".neutral-", suffix=".pkl", dir=str(stage_dir))
    os.close(fd)
    try:
        write_neutral_chassis(stage_dir / CHASSIS_FILENAME, tmp)
        ok = stored.exists() and _files_equal(Path(tmp), stored)
    finally:
        os.unlink(tmp)
    if not ok:
        raise BaseArtifactMismatch(
            f"condition-neutral chassis built at {stage_dir} differs from the "
            f"stored base at {base_dir}; refusing to overwrite the base or "
            "silently proceed. The seed/condition-invariance assumption behind "
            "the shared base is violated (or pickling is non-deterministic).")
    _assert_source_hash_invariant(stage_dir, base_dir)


def _assert_source_hash_invariant(stage_dir, base_dir) -> None:
    """Chassis-free invariance proof: the ``source_content_sha256`` recorded in
    this condition's ``meta.json`` (at materialize) must equal the base's. This
    is the replacement for the neutral-chassis byte-compare; both run until the
    chassis is removed. Skipped only if either meta lacks the hash (legacy)."""
    import json

    stage_meta = Path(stage_dir) / META_FILENAME
    base_meta = Path(base_dir) / META_FILENAME
    if not (stage_meta.exists() and base_meta.exists()):
        return
    want = json.loads(base_meta.read_text()).get("source_content_sha256")
    got = json.loads(stage_meta.read_text()).get("source_content_sha256")
    if want is None or got is None:
        return
    if got != want:
        raise BaseArtifactMismatch(
            f"source_content_sha256 for the fit staged at {stage_dir} ({got}) "
            f"differs from the shared base at {base_dir} ({want}); the "
            "seed/condition-invariance assumption behind the shared base is "
            "violated. Refusing to proceed.")


def compute_overlay(base_dir, cond_dir, overlay_dir) -> dict:
    """Diff ``cond_dir``'s DB against ``base_dir``'s and write ``overlay.duckdb``
    (+ ``overlay_arrays.parquet`` if needed) into ``overlay_dir``.

    Returns ``{"modes": {config: mode}, "n_rows": int, "n_arrays": int}``.
    """
    import duckdb
    import pyarrow as pa
    import pyarrow.parquet as pq

    base_dir, cond_dir, overlay_dir = Path(base_dir), Path(cond_dir), Path(overlay_dir)
    overlay_dir.mkdir(parents=True, exist_ok=True)
    cols = schema.PARAMS_COLUMNS

    base_arrays = _read_arrays(_arrays_path(base_dir))
    cond_arrays = _read_arrays(_arrays_path(cond_dir))
    base_hash_by_id = {i: _array_hash(*v) for i, v in base_arrays.items()}
    base_id_by_hash: dict[str, int] = {}
    for i in sorted(base_hash_by_id):
        base_id_by_hash.setdefault(base_hash_by_id[i], i)
    cond_hash_by_id = {i: _array_hash(*v) for i, v in cond_arrays.items()}

    # overlay-only arrays, ids disjoint from the base's
    next_id = (max(base_arrays) + 1) if base_arrays else 0
    overlay_arrays: dict[str, tuple] = {}  # hash -> (new_id, dtype, shape, data)

    def remap(cond_array_id):
        """Resolve a condition array id to an id valid in base∪overlay."""
        nonlocal next_id
        if cond_array_id is None:
            return None
        h = cond_hash_by_id[cond_array_id]
        if h in base_id_by_hash:
            return base_id_by_hash[h]
        if h not in overlay_arrays:
            d, s, b = cond_arrays[cond_array_id]
            overlay_arrays[h] = (next_id, d, s, b)
            next_id += 1
        return overlay_arrays[h][0]

    con = duckdb.connect()
    try:
        con.execute(f"ATTACH '{base_dir / schema.DB_FILENAME}' AS b (READ_ONLY)")
        con.execute(f"ATTACH '{cond_dir / schema.DB_FILENAME}' AS c (READ_ONLY)")

        base_cfgs = {r[0] for r in con.execute(
            "SELECT DISTINCT config_name FROM b.params").fetchall()}
        cond_cfgs = {r[0] for r in con.execute(
            "SELECT DISTINCT config_name FROM c.params").fetchall()}

        modes: dict[str, str] = {}
        for cfg in base_cfgs - cond_cfgs:
            modes[cfg] = MODE_DROP

        # structural signature mismatch -> 'config' mode
        struct_bad = {r[0] for r in con.execute(f"""
            SELECT config_name FROM (
              SELECT config_name, {_STRUCT_SELECT} FROM b.params
              EXCEPT SELECT config_name, {_STRUCT_SELECT} FROM c.params
            ) UNION
            SELECT config_name FROM (
              SELECT config_name, {_STRUCT_SELECT} FROM c.params
              EXCEPT SELECT config_name, {_STRUCT_SELECT} FROM b.params
            )""").fetchall()} & cond_cfgs
        for cfg in struct_bad:
            modes[cfg] = MODE_CONFIG

        out_rows: list[dict] = []

        # config mode: every condition row
        if struct_bad:
            names = sorted(struct_bad)
            ph = ", ".join("?" for _ in names)
            for raw in con.execute(
                    f"SELECT {', '.join(cols)} FROM c.params "
                    f"WHERE config_name IN ({ph})", names).fetchall():
                r = dict(zip(cols, raw))
                r["array_id"] = remap(r["array_id"])
                out_rows.append(r)

        # row mode: rows with different value/units or array content
        diff_keys: set[tuple] = set()
        for cfg, nid in con.execute("""
            SELECT cp.config_name, cp.node_id FROM c.params cp
            JOIN b.params bp USING (config_name, node_id)
            WHERE cp.value IS DISTINCT FROM bp.value
               OR cp.units IS DISTINCT FROM bp.units""").fetchall():
            diff_keys.add((cfg, nid))
        for cfg, nid, ba, ca in con.execute("""
            SELECT cp.config_name, cp.node_id, bp.array_id, cp.array_id
            FROM c.params cp JOIN b.params bp USING (config_name, node_id)
            WHERE cp.array_id IS NOT NULL AND bp.array_id IS NOT NULL""").fetchall():
            if base_hash_by_id[ba] != cond_hash_by_id[ca]:
                diff_keys.add((cfg, nid))
        diff_keys = {k for k in diff_keys if k[0] not in struct_bad}
        if diff_keys:
            by_cfg: dict[str, list] = {}
            for cfg, nid in diff_keys:
                by_cfg.setdefault(cfg, []).append(nid)
            for cfg, nids in by_cfg.items():
                modes[cfg] = MODE_ROW
                ph = ", ".join("?" for _ in nids)
                for raw in con.execute(
                        f"SELECT {', '.join(cols)} FROM c.params "
                        f"WHERE config_name = ? AND node_id IN ({ph})",
                        [cfg, *nids]).fetchall():
                    r = dict(zip(cols, raw))
                    r["array_id"] = remap(r["array_id"])
                    out_rows.append(r)
    finally:
        con.close()

    col_types = {
        "config_name": pa.string(), "node_id": pa.int64(),
        "parent_id": pa.int64(), "ord": pa.int64(), "edge": pa.string(),
        "key_path": pa.string(), "kind": pa.string(), "value": pa.string(),
        "units": pa.string(), "dtype": pa.string(), "shape": pa.string(),
        "array_id": pa.int64(),
    }
    params_table = pa.table({
        c: pa.array([r[c] for r in out_rows], type=col_types[c]) for c in cols})
    meta_table = pa.table({
        "config_name": pa.array(sorted(modes), type=pa.string()),
        "mode": pa.array([modes[k] for k in sorted(modes)], type=pa.string()),
    })

    db_path = overlay_dir / OVERLAY_DB_FILENAME
    if db_path.exists():
        db_path.unlink()
    con = duckdb.connect(str(db_path))
    try:
        con.execute(schema.META_DDL)
        con.execute(schema.PARAMS_DDL)
        con.execute(OVERLAY_META_DDL)
        con.execute("INSERT INTO meta VALUES (?)", [schema.SCHEMA_VERSION])
        con.register("p_in", params_table)
        con.execute(f"INSERT INTO params ({', '.join(cols)}) "
                    f"SELECT {', '.join(cols)} FROM p_in")
        con.unregister("p_in")
        con.register("m_in", meta_table)
        con.execute("INSERT INTO overlay_meta SELECT config_name, mode FROM m_in")
        con.unregister("m_in")
    finally:
        con.close()

    arr_path = overlay_dir / OVERLAY_ARRAYS_FILENAME
    if overlay_arrays:
        vals = sorted(overlay_arrays.values())
        pq.write_table(pa.table({
            "array_id": pa.array([v[0] for v in vals], type=pa.int64()),
            "dtype": pa.array([v[1] for v in vals], type=pa.string()),
            "shape": pa.array([v[2] for v in vals], type=pa.string()),
            "data": pa.array([v[3] for v in vals], type=pa.binary()),
        }), arr_path)
    elif arr_path.exists():
        arr_path.unlink()

    return {"modes": modes, "n_rows": len(out_rows),
            "n_arrays": len(overlay_arrays)}


def verify_round_trip(base_dir, cond_dir, overlay_dir) -> None:
    """Compose base + overlay by the documented rules and require the result to
    equal the condition DB (structure, values, and array CONTENT). Raises
    :class:`OverlayRoundTripError` otherwise."""
    import duckdb

    base_dir, cond_dir, overlay_dir = Path(base_dir), Path(cond_dir), Path(overlay_dir)
    con = duckdb.connect()
    try:
        con.execute(f"ATTACH '{base_dir / schema.DB_FILENAME}' AS b (READ_ONLY)")
        con.execute(f"ATTACH '{cond_dir / schema.DB_FILENAME}' AS c (READ_ONLY)")
        con.execute(f"ATTACH '{overlay_dir / OVERLAY_DB_FILENAME}' AS o (READ_ONLY)")
        recon = f"""
            SELECT {_NODE_SELECT}, array_id FROM b.params
              WHERE config_name NOT IN (SELECT config_name FROM o.overlay_meta)
            UNION ALL
            SELECT {_NODE_SELECT}, array_id FROM b.params bp
              WHERE config_name IN
                    (SELECT config_name FROM o.overlay_meta WHERE mode = 'row')
                AND NOT EXISTS (SELECT 1 FROM o.params op
                    WHERE op.config_name = bp.config_name AND op.node_id = bp.node_id)
            UNION ALL
            SELECT {_NODE_SELECT}, array_id FROM o.params"""
        con.execute(f"CREATE TEMP TABLE recon AS {recon}")
        n_recon = con.execute("SELECT count(*) FROM recon").fetchone()[0]
        n_cond = con.execute("SELECT count(*) FROM c.params").fetchone()[0]
        flat = "config_name, node_id, parent_id, ord, edge, key_path, kind, " \
               "value, units, dtype, shape, no_arr"
        d1 = con.execute(f"SELECT count(*) FROM (SELECT {flat} FROM recon EXCEPT "
                         f"SELECT {_NODE_SELECT} FROM c.params)").fetchone()[0]
        d2 = con.execute(f"SELECT count(*) FROM (SELECT {_NODE_SELECT} FROM c.params "
                         f"EXCEPT SELECT {flat} FROM recon)").fetchone()[0]
        if n_recon != n_cond or d1 or d2:
            raise OverlayRoundTripError(
                f"base+overlay != condition DB (rows {n_recon} vs {n_cond}, "
                f"{d1} extra, {d2} missing)")
        rec_arr = {(c, n): a for c, n, a in con.execute(
            "SELECT config_name, node_id, array_id FROM recon "
            "WHERE array_id IS NOT NULL").fetchall()}
        cond_arr = {(c, n): a for c, n, a in con.execute(
            "SELECT config_name, node_id, array_id FROM c.params "
            "WHERE array_id IS NOT NULL").fetchall()}
    finally:
        con.close()

    base_arrays = _read_arrays(_arrays_path(base_dir))
    ov_arrays = _read_arrays(overlay_dir / OVERLAY_ARRAYS_FILENAME)
    cond_arrays = _read_arrays(_arrays_path(cond_dir))
    if set(rec_arr) != set(cond_arr):
        raise OverlayRoundTripError("array-bearing node set differs after compose")
    for key, cid in cond_arr.items():
        rid = rec_arr[key]
        got = ov_arrays[rid] if rid in ov_arrays else base_arrays.get(rid)
        if got is None or got != cond_arrays[cid]:
            raise OverlayRoundTripError(
                f"array content differs after compose at {key}")


def split_to_base_overlay(staging_dir, store_root, base_key: str,
                          fit_key: str, overlay_dir=None) -> Path:
    """Split the fully built ``staging_dir`` into the shared base dir
    ``<store_root>/<base_key>/`` and a thin overlay written to ``overlay_dir``
    (default ``<store_root>/<fit_key>/``). Returns the base dir.

    Base promotion is atomic and idempotent. If the base already exists, the
    invariant artifact is validated (:func:`assert_base_invariants`) and the
    condition DB is diffed against it; the diff is re-composed and verified
    (:func:`verify_round_trip`) before the overlay is accepted. Fails loud
    (:class:`BaseArtifactMismatch` / :class:`OverlayRoundTripError`) rather than
    overwriting the base or proceeding silently.
    """
    from viva_ecoli_core.paramdb.store import ParamStore

    staging_dir = Path(staging_dir)
    store = ParamStore(store_root)
    landed_now = False

    def _land_base(tmp):
        nonlocal landed_now
        tmp = Path(tmp)
        (tmp / schema.ARRAYS_SUBDIR).mkdir(parents=True, exist_ok=True)
        shutil.copy2(staging_dir / schema.DB_FILENAME, tmp / schema.DB_FILENAME)
        shutil.copy2(_arrays_path(staging_dir), _arrays_path(tmp))
        write_neutral_chassis(staging_dir / CHASSIS_FILENAME, tmp / CHASSIS_FILENAME)
        if (staging_dir / META_FILENAME).exists():
            shutil.copy2(staging_dir / META_FILENAME, tmp / META_FILENAME)
        landed_now = True

    # NOTE: if a later step fails, the landed base is left in place. A complete
    # base is valid and is simply reused by the next build (no orphan cleanup).
    base_dir = store.store_atomic(base_key, _land_base)

    if overlay_dir is None:
        overlay_dir = store.path_for(fit_key)
    overlay_dir = Path(overlay_dir)
    overlay_dir.mkdir(parents=True, exist_ok=True)

    if not landed_now:
        assert_base_invariants(staging_dir, base_dir)
    compute_overlay(base_dir, staging_dir, overlay_dir)
    verify_round_trip(base_dir, staging_dir, overlay_dir)

    with open(overlay_dir / BASE_REF_FILENAME, "w", encoding="utf-8") as fh:
        # base_content_sha256: a hash over the base's PERSISTED DB content
        # (params rows + arrays), recomputable at open — the chassis-free tamper
        # gate. base_chassis_sha256 is kept until the chassis is removed.
        from viva_ecoli_core.paramdb.base_fingerprint import base_content_fingerprint
        json.dump({"base_key": base_key,
                   "base_chassis_sha256": file_sha256(base_dir / CHASSIS_FILENAME),
                   "base_content_sha256": base_content_fingerprint(base_dir)},
                  fh)
    for name in PASSTHROUGH_FILES:
        src = staging_dir / name
        if src.exists():
            shutil.copy2(src, overlay_dir / name)
    return base_dir
