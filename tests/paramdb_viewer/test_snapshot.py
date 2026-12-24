"""Offline snapshot readers run without a live app and match the live /configs."""
import os

from viva_ecoli_core.paramdb_viewer.snapshot import configs_reader


def test_configs_reader_matches_route_shape(tmp_path, built_db):
    cache = tmp_path / "out" / "cache"
    cache.parent.mkdir(parents=True)
    os.symlink(built_db, cache)

    payload = configs_reader(tmp_path)
    assert payload["db"]
    by_name = {c["name"]: c for c in payload["configs"]}
    assert "ecoli-metabolism" in by_name
    assert by_name["ecoli-metabolism"]["consumer_process"].endswith("metabolism.py")
    assert by_name["ecoli-metabolism"]["node_count"] == max(
        c["node_count"] for c in payload["configs"])


def test_configs_reader_no_db(tmp_path):
    r = configs_reader(tmp_path / "empty")
    assert r["db"] is None
    assert r["configs"] == []
    assert "notice" in r
