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


#: Env override + fallback for the default store root (used when ``store_root``
#: is not passed to :func:`resolve_or_build`).
_STORE_ROOT_ENV = "VIVA_ECOLI_CORE_PARAMDB_STORE"
_DEFAULT_STORE_ROOT = os.path.join("out", "paramdb_store")


def _default_store_root() -> str:
    return os.environ.get(_STORE_ROOT_ENV) or _DEFAULT_STORE_ROOT


def resolve_or_build(build_params: dict, build_fn, *, store_root=None) -> Path:
    """Return the DB directory for ``build_params``, building it only on a miss.

    Computes ``fit_content_key(build_params)``; on a hit returns the stored
    directory WITHOUT calling ``build_fn``; on a miss calls ``build_fn(target_dir)``
    exactly once (with a staging directory to write the DB into), stores it
    atomically, and returns the final directory.
    """
    store = ParamStore(store_root if store_root is not None else _default_store_root())
    key = fit_content_key(build_params)
    if store.is_hit(key):
        return store.path_for(key)
    return store.store_atomic(key, build_fn)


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
