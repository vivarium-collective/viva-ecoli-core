"""GET /configs — the 27-bundle audit landing."""

BASE = "/api/plugins/param-db-viewer"


def test_configs_lists_bundles_with_consumers(client_built):
    r = client_built.get(f"{BASE}/configs")
    assert r.status_code == 200
    body = r.json()
    assert body["db"]
    rows = {d["name"]: d for d in body["configs"]}
    assert "ecoli-metabolism" in rows
    assert rows["ecoli-metabolism"]["consumer_process"].endswith("metabolism.py")
    # metabolism is by far the largest bundle
    assert rows["ecoli-metabolism"]["node_count"] == max(
        d["node_count"] for d in body["configs"])
    # leaf_count <= node_count and arrays flagged as bool
    for d in body["configs"]:
        assert 0 <= d["leaf_count"] <= d["node_count"]
        assert isinstance(d["has_arrays"], bool)


def test_configs_no_db_is_clean_not_500(tmp_path):
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from vivarium_workbench.api.deps import get_workspace

    from viva_ecoli_core.paramdb_viewer.router import router

    app = FastAPI()
    app.include_router(router, prefix=BASE)
    app.dependency_overrides[get_workspace] = lambda: tmp_path / "empty"
    client = TestClient(app)

    r = client.get(f"{BASE}/configs")
    assert r.status_code == 200
    body = r.json()
    assert body["db"] is None
    assert body["configs"] == []
    assert "notice" in body
