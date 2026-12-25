"""Resolve-or-build + open-time validation for the parameter DB (Task 4).

:func:`resolve_or_build` is the content-addressed discovery contract: it computes
the fit content key, returns the stored DB directory on a hit WITHOUT building,
and on a miss builds once (atomically, via :class:`ParamStore`) and returns the
new directory. It echoes the ``{status,path,reason}`` shape of
``workflow/parca_study.py:resolve_or_build_parca`` but returns the DB dir
``Path`` directly, per the plan's signature.

:func:`open_and_validate` is the structural gate applied at open time: it checks
the DB's :data:`paramdb.schema.SCHEMA_VERSION` (the Task-2 integer, NOT
``cache_version``'s ``"4"``) and that the required configs are present, raising a
typed error on either failure, and returns a :class:`ParamDBReader`.
"""
from __future__ import annotations

import os
import shutil
import tempfile
from pathlib import Path

from viva_ecoli_core.library.cache_version import REQUIRED_CACHE_CONFIG_NAMES
from viva_ecoli_core.paramdb.fingerprint import fit_content_key
from viva_ecoli_core.paramdb.reader import ParamDBReader
from viva_ecoli_core.paramdb.schema import SCHEMA_VERSION
from viva_ecoli_core.paramdb.store import ParamStore


# --- typed validation errors -----------------------------------------------
class ParamDBValidationError(RuntimeError):
    """Base for open-time parameter-DB validation failures."""


class ParamDBSchemaMismatch(ParamDBValidationError):
    """The stored DB's ``schema_version`` differs from the current code's."""


class ParamDBStale(ParamDBValidationError):
    """The stored DB is structurally unusable for the current code."""


class ParamDBMissingConfigs(ParamDBStale):
    """The stored DB is missing a required cache config."""


class ParamDBMissingBase(ParamDBStale):
    """A thin overlay dir references a base dir that is absent/incomplete (or whose
    chassis no longer matches the recorded sha)."""


#: Env override + fallback for the default store root (used when ``store_root``
#: is not passed to :func:`resolve_or_build`).
_STORE_ROOT_ENV = "VIVA_ECOLI_CORE_PARAMDB_STORE"
_DEFAULT_STORE_ROOT = os.path.join("out", "paramdb_store")


def _default_store_root() -> str:
    return os.environ.get(_STORE_ROOT_ENV) or _DEFAULT_STORE_ROOT


def resolve_or_build(build_params: dict, build_fn, *, store_root=None) -> Path:
    """Return the stored dir for ``build_params``, building it only on a miss.

    The per-(condition, seed) dir ``<fit_content_key>`` is a THIN overlay over a
    shared base dir ``<base_fit_key>`` (see :mod:`viva_ecoli_core.paramdb.overlay`
    for the on-disk contract). On a hit (thin dir, or a legacy full dir) the
    directory is returned WITHOUT calling ``build_fn``. On a miss ``build_fn`` is
    called exactly once with a staging dir to write the FULL artifact into; the
    base is landed/validated first, then the thin overlay is landed atomically.
    """
    from viva_ecoli_core.paramdb import overlay
    from viva_ecoli_core.paramdb.fingerprint import NEUTRALIZE_SEED, base_fit_key

    root = store_root if store_root is not None else _default_store_root()
    store = ParamStore(root)
    key = fit_content_key(build_params)
    if (store.is_hit(key, overlay.BASE_REF_FILENAME) or store.is_hit(key)):
        return store.path_for(key)
    base_key = base_fit_key(build_params, neutralize_seed=NEUTRALIZE_SEED)

    def build_thin(thin_tmp):
        stage = tempfile.mkdtemp(prefix=".stage-", dir=str(store.store_root))
        try:
            build_fn(stage)
            # base-first lock order: the base lands (or is validated) before the
            # thin dir is renamed into place.
            overlay.split_to_base_overlay(stage, root, base_key, key,
                                          overlay_dir=thin_tmp)
        finally:
            shutil.rmtree(stage, ignore_errors=True)

    return store.store_atomic(key, build_thin, marker=overlay.BASE_REF_FILENAME)


def resolve_store_param_db(store_root=None) -> str | None:
    """Newest-first, pull-only discovery of a VALIDATED param DB in the store.

    Scans ``<store_root>/*/`` for directories holding ``parameters.duckdb``,
    newest (by mtime) first, and returns the path of the first that passes
    :func:`open_and_validate` (schema version + required configs). Returns
    ``None`` if the store is absent or holds no usable DB.

    This is the read-only half of the content-addressed contract — it never
    builds. It lets the default cache slot (``out/cache``) discover an existing
    DB in the store instead of requiring one to be symlinked into place. The
    store root honors ``VIVA_ECOLI_CORE_PARAMDB_STORE`` via
    :func:`_default_store_root` when ``store_root`` is not given.
    """
    root = Path(store_root if store_root is not None else _default_store_root())
    if not root.is_dir():
        return None
    candidates = [d for d in root.iterdir()
                  if (d / "parameters.duckdb").exists()]
    candidates.sort(key=lambda d: d.stat().st_mtime, reverse=True)
    for d in candidates:
        try:
            open_and_validate(d)
        except (ParamDBValidationError, FileNotFoundError):
            continue
        return str(d)
    return None


def open_and_validate(db_dir) -> ParamDBReader:
    """Open ``db_dir`` as a :class:`ParamDBReader` after structural validation.

    Raises :class:`ParamDBSchemaMismatch` if the DB's recorded
    ``schema_version`` differs from the current :data:`SCHEMA_VERSION`, and
    :class:`ParamDBMissingConfigs` if any of
    :data:`REQUIRED_CACHE_CONFIG_NAMES` is absent. Returns the validated reader.
    """
    db_dir = Path(db_dir)
    from viva_ecoli_core.paramdb import reader as _rd

    if _rd.is_thin_dir(db_dir):
        _validate_thin_base(db_dir)
    reader = ParamDBReader(db_dir)  # raises FileNotFoundError if no DB present

    stored_version = reader.schema_version
    if stored_version != SCHEMA_VERSION:
        raise ParamDBSchemaMismatch(
            f"parameter DB at {db_dir} has schema_version {stored_version!r}, "
            f"but this code expects {SCHEMA_VERSION!r}. Rebuild the DB."
        )

    present = set(reader.config_names())
    missing = [c for c in REQUIRED_CACHE_CONFIG_NAMES if c not in present]
    if missing:
        raise ParamDBMissingConfigs(
            f"parameter DB at {db_dir} is missing required config(s) {missing} "
            f"(present: {sorted(present)}). Rebuild the DB."
        )
    return reader


def _validate_thin_base(db_dir: Path) -> None:
    import json

    from viva_ecoli_core.paramdb import overlay, reader as _rd

    ref = json.loads((db_dir / overlay.BASE_REF_FILENAME).read_text())
    base = _rd.thin_base_dir(db_dir)
    need = [base / SCHEMA_DB, base / "arrays" / "arrays.parquet"]
    absent = [str(p) for p in need if not p.exists()]
    if absent:
        raise ParamDBMissingBase(
            f"thin parameter DB {db_dir} references base {ref.get('base_key')!r} "
            f"but {absent} are missing. Rebuild the DB.")
    want = ref.get("base_chassis_sha256")
    chassis = base / "chassis.pkl"
    if want and not chassis.exists():
        raise ParamDBMissingBase(
            f"thin DB {db_dir} records a base chassis sha but {chassis} is missing. "
            "Rebuild the DB.")
    if want and overlay.file_sha256(chassis) != want:
        raise ParamDBMissingBase(
            f"base chassis {chassis} does not match the sha256 recorded by "
            f"thin DB {db_dir}. Rebuild the DB.")
    # Chassis-free tamper gate: recompute the base DB-content fingerprint and
    # compare to what the thin dir recorded. Catches base DB/array corruption
    # without the pickle. (Both gates run until the chassis is removed.)
    want_content = ref.get("base_content_sha256")
    if want_content:
        from viva_ecoli_core.paramdb.base_fingerprint import base_content_fingerprint
        if base_content_fingerprint(base) != want_content:
            raise ParamDBMissingBase(
                f"base content at {base} does not match the base_content_sha256 "
                f"recorded by thin DB {db_dir}. Rebuild the DB.")


SCHEMA_DB = "parameters.duckdb"
