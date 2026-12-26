"""I3 part 2: a single resolver finds a raw sim_data pickle for the consumers that
need a hydrated SimulationDataEcoli object (the param DB stores precomputed outputs,
not the object). viva no longer writes simData.cPickle, so these resolve upstream.
"""
from __future__ import annotations

import pytest

from viva_ecoli_core.library.sim_data import resolve_upstream_sim_data_path


def test_prefers_cache_dir_pickle(tmp_path):
    (tmp_path / "simData.cPickle").write_bytes(b"x")
    got = resolve_upstream_sim_data_path(cache_dir=str(tmp_path))
    assert got == str((tmp_path / "simData.cPickle").resolve())


def test_falls_back_to_env(tmp_path, monkeypatch):
    up = tmp_path / "up.cPickle"
    up.write_bytes(b"x")
    monkeypatch.setenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", str(up))
    # cache_dir has no pickle -> env wins
    got = resolve_upstream_sim_data_path(cache_dir=str(tmp_path / "nope"))
    assert got == str(up)


def test_allow_env_false_ignores_env_uses_cache_only(tmp_path, monkeypatch):
    # inject/batch pass allow_env=False so a strain's DB cache (no own pickle) never
    # gets a generic upstream substituted.
    up = tmp_path / "up.cPickle"
    up.write_bytes(b"x")
    monkeypatch.setenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", str(up))
    monkeypatch.setenv("VIVA_ECOLI_SIMDATA_CACHE", str(tmp_path))
    db_cache = tmp_path / "dbcache"
    db_cache.mkdir()
    assert resolve_upstream_sim_data_path(cache_dir=str(db_cache), allow_env=False) is None
    # but the cache's OWN pickle is still used
    (db_cache / "simData.cPickle").write_bytes(b"x")
    got = resolve_upstream_sim_data_path(cache_dir=str(db_cache), allow_env=False)
    assert got == str((db_cache / "simData.cPickle").resolve())


def test_dir_valued_env_is_ignored(tmp_path, monkeypatch):
    # $…UPSTREAM_SIMDATA pointing at a directory must not be returned (isfile guard).
    monkeypatch.setenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", str(tmp_path))
    monkeypatch.delenv("VIVA_ECOLI_SIMDATA_CACHE", raising=False)
    assert resolve_upstream_sim_data_path(cache_dir=str(tmp_path / "nope")) is None


def test_returns_none_when_absent(tmp_path, monkeypatch):
    monkeypatch.delenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", raising=False)
    monkeypatch.delenv("VIVA_ECOLI_SIMDATA_CACHE", raising=False)
    assert resolve_upstream_sim_data_path(cache_dir=str(tmp_path)) is None


def test_require_raises_clear_message(tmp_path, monkeypatch):
    monkeypatch.delenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", raising=False)
    monkeypatch.delenv("VIVA_ECOLI_SIMDATA_CACHE", raising=False)
    with pytest.raises(FileNotFoundError, match="simData.cPickle"):
        resolve_upstream_sim_data_path(cache_dir=str(tmp_path), require=True)


def test_distilled_load_sim_data_fails_loud_without_upstream(tmp_path, monkeypatch):
    """_distilled_state.load_sim_data() no longer silently reads a dead
    out/cache/simData.cPickle; with no upstream it raises the clear resolver error."""
    monkeypatch.delenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", raising=False)
    monkeypatch.delenv("VIVA_ECOLI_SIMDATA_CACHE", raising=False)
    monkeypatch.chdir(tmp_path)  # so a stray ./out/cache can't be picked up
    from viva_ecoli_core.composites._distilled_state import load_sim_data
    # Match the RESOLVER's distinctive message (not just any simData.cPickle error):
    # the pre-change code opened "out/cache/simData.cPickle" and its OSError also
    # contained "simData.cPickle", so this phrase proves the resolver path is taken.
    with pytest.raises(FileNotFoundError, match="no longer writes simData.cPickle"):
        load_sim_data()
