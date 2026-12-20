"""Lazy tree + node + search routes."""

BASE = "/api/plugins/param-db-viewer"
MASS = f"{BASE}/config/ecoli-mass-listener"
METAB = f"{BASE}/config/ecoli-metabolism"


def test_children_root_then_lazy_one_level(client_built):
    r = client_built.get(f"{MASS}/children?parent=root")
    assert r.status_code == 200
    nodes = r.json()["nodes"]
    assert len(nodes) >= 1
    labels = [n["label"] for n in nodes]
    assert "cellDensity" in labels  # top-level key, edge decoded to a label
    parent = next(n for n in nodes if n["has_children"])
    r2 = client_built.get(f"{MASS}/children?parent={parent['node_id']}")
    assert r2.status_code == 200
    assert len(r2.json()["nodes"]) >= 1


def test_metabolism_children_is_one_level_not_whole_bundle(client_built):
    r = client_built.get(f"{METAB}/children?parent=root")
    assert r.status_code == 200
    nodes = r.json()["nodes"]
    # one level only — never the ~262K-node bundle
    assert 0 < len(nodes) < 2000


def test_search_is_bounded_and_matches(client_built):
    r = client_built.get(f"{MASS}/search?q=cellDensity&limit=50")
    assert r.status_code == 200
    body = r.json()
    assert 1 <= len(body["matches"]) <= 50
    assert any("cellDensity" in m["key_path"] for m in body["matches"])


def test_children_has_children_probe_is_scoped_not_whole_bundle(
        client_built, monkeypatch):
    """The has_children probe must query only the returned ids, never scan the
    whole bundle (the old impl did `parent_id is not null` over all of it)."""
    import viva_ecoli_core.paramdb_viewer.router as router_mod

    seen = []
    real_open = router_mod.open_db

    class Spy:
        def __init__(self, con):
            self._con = con

        def execute(self, sql, *a, **k):
            seen.append(sql)
            return self._con.execute(sql, *a, **k)

        def close(self):
            self._con.close()

    monkeypatch.setattr(router_mod, "open_db", lambda db: Spy(real_open(db)))
    r = client_built.get(f"{METAB}/children?parent=root")
    assert r.status_code == 200
    # old code scanned the whole bundle; the fix scopes to the level's ids
    assert not any("is not null" in s for s in seen), seen
    # has_children is still correct (metabolism root has expandable children)
    assert any(n["has_children"] for n in r.json()["nodes"])


def test_node_decodes_scalar_value(client_built):
    r = client_built.get(f"{MASS}/search?q=cellDensity")
    nid = r.json()["matches"][0]["node_id"]
    rn = client_built.get(f"{MASS}/node/{nid}")
    assert rn.status_code == 200
    body = rn.json()
    assert body["kind"] == "scalar"
    assert body["value"] == 1100
    assert "cellDensity" in body["key_path"]


def test_node_quantity_carries_units(client_built):
    # minimal_plus_amino_acids dry-mass increase is a quantity_unum (fg)
    r = client_built.get(
        f"{BASE}/config/ecoli-mass-listener/search?q=minimal_plus_amino_acids")
    matches = r.json()["matches"]
    assert matches
    # the quantity node (not its scalar 'value' child) carries a unit
    found_units = False
    for m in matches:
        rn = client_built.get(f"{MASS}/node/{m['node_id']}")
        b = rn.json()
        if b["kind"] == "quantity_unum":
            assert b.get("units")
            found_units = True
    assert found_units
