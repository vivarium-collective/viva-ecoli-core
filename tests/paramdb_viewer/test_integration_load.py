"""End-to-end: the plugin loads through the workbench's own loader and serves.

Exercises real discovery (env shortcut) + the enabled-gate + PluginRegistry +
route wiring — not just the router in isolation.
"""
import os

BASE = "/api/plugins/param-db-viewer"


def test_plugin_loads_through_workbench_loader(tmp_path, built_db):
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from vivarium_workbench.api.deps import get_workspace
    from vivarium_workbench.plugins import loader

    cache = tmp_path / "out" / "cache"
    cache.parent.mkdir(parents=True)
    os.symlink(built_db, cache)

    env = {
        "VIVARIUM_WORKBENCH_PLUGIN_MODULES":
            "viva_ecoli_core.paramdb_viewer:ParamDBViewerPlugin",
        "VIVARIUM_WORKBENCH_PLUGINS": "param-db-viewer",
    }
    app = FastAPI()
    contribs = loader.load_plugins(app, tmp_path, env=env)
    assert contribs, "loader wired no contributions"

    app.dependency_overrides[get_workspace] = lambda: tmp_path
    client = TestClient(app)

    r = client.get(f"{BASE}/configs")
    assert r.status_code == 200, r.text
    names = [c["name"] for c in r.json()["configs"]]
    assert "ecoli-metabolism" in names

    # a lazy children call works through the wired route too
    r2 = client.get(f"{BASE}/config/ecoli-mass-listener/children?parent=root")
    assert r2.status_code == 200
    assert r2.json()["nodes"]
