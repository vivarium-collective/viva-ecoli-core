"""``param-db-viewer`` — a vivarium-workbench plugin to browse the parameter DB.

Read-only. Surfaces the content-addressed DuckDB parameter DB (Phase 2) as a
dockable panel: a 27-bundle audit landing + a lazy, searchable tree that scales to
the big bundles (``ecoli-metabolism`` is ~262K nodes) without ever loading a whole
bundle into the browser. See
``docs/superpowers/specs/2026-12-20-param-db-viewer-design.md``.

Discovered via the ``vivarium_workbench.plugins`` entry point (or, for dev, the
``VIVARIUM_WORKBENCH_PLUGIN_MODULES`` shortcut) and, like any plugin, loaded only
when a workspace enables ``param-db-viewer`` in its ``workspace.yaml`` ``plugins:``
list or ``VIVARIUM_WORKBENCH_PLUGINS``.
"""
from __future__ import annotations

# The plugin class subclasses a vivarium-workbench base, but vivarium_workbench is
# NOT an engine dependency — the viewer's pure modules (resolve, snapshot, queries)
# must import in a headless/CI engine install without it. Guard the optional import
# so the package always imports; the plugin is defined only when the workbench is
# present (i.e. when something actually loads it as a plugin).
try:
    from vivarium_workbench.plugins.base import WorkbenchPlugin
except ModuleNotFoundError:
    WorkbenchPlugin = None

if WorkbenchPlugin is not None:

    class ParamDBViewerPlugin(WorkbenchPlugin):
        name = "param-db-viewer"

        def register(self, reg) -> None:
            from viva_ecoli_core.paramdb_viewer.router import router
            from viva_ecoli_core.paramdb_viewer.snapshot import SNAPSHOT_ROUTES

            # Read-only browse of the param DB; declares no write capability.
            reg.capabilities(["runs.db:read"])
            reg.api_router(router)       # routes  → /api/plugins/param-db-viewer/*
            reg.static_dir("static")     # assets  → /plugins/param-db-viewer/*
            reg.ui("ui-manifest.json")   # dockable panel manifest
            reg.snapshot(routes=SNAPSHOT_ROUTES)  # offline bake of the audit landing

    __all__ = ["ParamDBViewerPlugin"]
else:  # pragma: no cover - headless engine install
    __all__ = []
