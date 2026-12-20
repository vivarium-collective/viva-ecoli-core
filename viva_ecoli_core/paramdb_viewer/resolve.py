"""Resolve which parameter-DB directory the viewer should browse for a workspace.

Preference order (v1): the workspace's default ``out/cache`` slot when it is a
param DB, else the newest content-addressed entry under ``out/paramdb_store/``.
Returns ``None`` when the workspace has no param DB — callers surface a clean
"no DB" state rather than a 500.

Once the Phase-2 discovery seam lands on ``ecoli_baseline`` (content-addressed
``resolve_or_build``), this helper can defer to the same resolver; until then the
``out/cache`` + store-scan fallback keeps the viewer independent.
"""
from __future__ import annotations

from pathlib import Path


def resolve_workspace_param_db(ws_root: str | Path) -> Path | None:
    """Return the param-DB dir to browse under ``ws_root``, or ``None``."""
    from viva_ecoli_core.core import _is_param_db_dir

    ws = Path(ws_root)

    cache = ws / "out" / "cache"
    if _is_param_db_dir(str(cache)):
        return cache

    store = ws / "out" / "paramdb_store"
    if store.is_dir():
        entries = [
            d for d in store.iterdir()
            if d.is_dir() and (d / "parameters.duckdb").exists()
        ]
        if entries:
            return max(entries, key=lambda d: d.stat().st_mtime)

    return None
