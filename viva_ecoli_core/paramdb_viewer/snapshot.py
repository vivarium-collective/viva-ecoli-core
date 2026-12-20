"""Offline snapshot readers — bake the viewer into a published (no-backend) bundle.

Each reader runs with only ``ws_root`` (no FastAPI request); its result is written
to ``api/plugins/param-db-viewer/<path>.json``, exactly where the panel's
``ctx.api(path)`` resolves in snapshot mode.

v1 bakes the ``configs`` audit landing (the "what's in this build" surface). Deep
tree browse stays live-only (a big bundle's full tree is not baked); the panel's
tree is fail-soft when its children routes are absent offline.
"""
from __future__ import annotations

from pathlib import Path

from viva_ecoli_core.paramdb_viewer.queries import configs_payload
from viva_ecoli_core.paramdb_viewer.resolve import resolve_workspace_param_db


def configs_reader(ws_root: str | Path) -> dict:
    """Snapshot of ``GET /configs`` — the bundle audit (no live app needed)."""
    db = resolve_workspace_param_db(ws_root)
    if db is None:
        return {"db": None, "configs": [],
                "notice": "No parameter DB baked into this bundle."}
    return {"db": str(db), "configs": configs_payload(db)}


#: api-path -> reader(ws_root). Passed to ``PluginRegistry.snapshot(routes=...)``.
SNAPSHOT_ROUTES: dict = {"configs": configs_reader}
