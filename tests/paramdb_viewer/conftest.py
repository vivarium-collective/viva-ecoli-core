"""Shared fixtures for param-db-viewer tests.

``built_db`` points at a materialized parameter DB in this worktree's ``out/``
(built by the ParCa CLI). Tests skip cleanly when none is present.

The viewer is a vivarium-workbench plugin, but vivarium_workbench is NOT an engine
dependency (and the engine CI installs the engine without it). Tests that load the
plugin through the workbench, discover it, or drive its routes through a workbench
TestClient only make sense where the workbench is installed; collect-ignore them
when it is absent so the engine suite stays green headless. The pure tests
(resolve, snapshot, manifest) still run.
"""
import glob
import os

import pytest

try:  # pragma: no cover - trivial import probe
    import vivarium_workbench  # noqa: F401
except ModuleNotFoundError:
    collect_ignore_glob = [
        "test_integration_load.py",
        "test_plugin_discovery.py",
        "test_routes_configs.py",
        "test_routes_tree.py",
    ]

_HERE = os.path.dirname(__file__)
_STORE = os.path.abspath(os.path.join(_HERE, "..", "..", "out", "paramdb_store"))


@pytest.fixture(scope="session")
def built_db() -> str:
    cands = [
        d for d in glob.glob(os.path.join(_STORE, "*"))
        if os.path.exists(os.path.join(d, "parameters.duckdb"))
    ]
    if not cands:
        pytest.skip(
            "no built param DB in out/paramdb_store; run "
            "`python -m viva_ecoli_core.cli.parca --mode fast "
            "-o out/sim_data --cache-dir out/cache`")
    return os.path.abspath(sorted(cands)[0])


@pytest.fixture
def client_built(tmp_path, built_db):
    """A TestClient over the viewer router, workspace resolved to ``built_db``."""
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from vivarium_workbench.api.deps import get_workspace

    from viva_ecoli_core.paramdb_viewer.router import router

    cache = tmp_path / "out" / "cache"
    cache.parent.mkdir(parents=True)
    os.symlink(built_db, cache)

    app = FastAPI()
    app.include_router(router, prefix="/api/plugins/param-db-viewer")
    app.dependency_overrides[get_workspace] = lambda: tmp_path
    return TestClient(app)
