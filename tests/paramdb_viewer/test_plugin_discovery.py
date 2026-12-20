"""The param-db-viewer plugin is discoverable (dev env-var shortcut) and opt-in."""


def test_param_db_viewer_discoverable(monkeypatch):
    from vivarium_workbench.plugins import discovery

    monkeypatch.setenv(
        "VIVARIUM_WORKBENCH_PLUGIN_MODULES",
        "viva_ecoli_core.paramdb_viewer:ParamDBViewerPlugin",
    )
    plugins = discovery.discover_plugins()
    names = [p.name for p in plugins]
    assert "param-db-viewer" in names, names


def test_plugin_registers_router_static_ui():
    """register() wires an API router, a static dir, and a UI manifest."""
    from viva_ecoli_core.paramdb_viewer import ParamDBViewerPlugin

    plugin = ParamDBViewerPlugin()
    assert plugin.name == "param-db-viewer"

    class _Reg:
        def __init__(self):
            self.routers = []
            self.statics = []
            self.uis = []
            self.caps = []

        def api_router(self, r):
            self.routers.append(r)

        def static_dir(self, p):
            self.statics.append(p)

        def ui(self, m):
            self.uis.append(m)

        def capabilities(self, c):
            self.caps.append(c)

        def snapshot(self, **kw):
            self.snap = kw

    reg = _Reg()
    plugin.register(reg)
    assert reg.routers and reg.statics and reg.uis
    assert "configs" in reg.snap["routes"]
