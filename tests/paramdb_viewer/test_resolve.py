"""resolve_workspace_param_db finds the param-DB dir to browse, or None."""
import os
from pathlib import Path

from viva_ecoli_core.paramdb_viewer.resolve import resolve_workspace_param_db


def test_empty_workspace_returns_none(tmp_path):
    assert resolve_workspace_param_db(tmp_path / "empty") is None


def test_prefers_out_cache_when_param_db(tmp_path, built_db):
    cache = tmp_path / "out" / "cache"
    cache.parent.mkdir(parents=True)
    os.symlink(built_db, cache)
    got = resolve_workspace_param_db(tmp_path)
    assert got is not None
    assert Path(got).resolve() == Path(built_db).resolve()


def test_falls_back_to_newest_store_entry(tmp_path, built_db):
    store = tmp_path / "out" / "paramdb_store" / "abc123"
    store.mkdir(parents=True)
    os.symlink(os.path.join(built_db, "parameters.duckdb"),
               store / "parameters.duckdb")
    got = resolve_workspace_param_db(tmp_path)
    assert got is not None
    assert Path(got).name == "abc123"
