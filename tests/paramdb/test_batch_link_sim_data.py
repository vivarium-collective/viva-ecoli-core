"""I3 part 2: batch_baseline.link_sim_data pairs a sweep with its ParCa sim_data
via the shared upstream resolver — so analyses still find a raw sim_data even when
the cache_dir is a param DB with no simData.cPickle (viva stopped writing one, I3).
"""
from __future__ import annotations

import os

from viva_ecoli_core.steps.batch_baseline_runner import link_sim_data


def test_links_cache_dir_pickle(tmp_path):
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / "simData.cPickle").write_bytes(b"x")
    out = tmp_path / "out"
    dest = link_sim_data(str(out), str(cache))
    assert dest == str(out / "simData.cPickle") and os.path.exists(dest)


def test_does_not_link_generic_upstream_for_db_cache(tmp_path, monkeypatch):
    # A param-DB cache has no own simData.cPickle. link_sim_data must NOT pair the
    # sweep with a GENERIC upstream pickle (that would mis-label a wild-type sim_data
    # as the sweep's exact pairing); it returns None and lets the analyses resolve
    # their own source.
    up = tmp_path / "up.cPickle"
    up.write_bytes(b"x")
    monkeypatch.setenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", str(up))
    cache = tmp_path / "dbcache"
    cache.mkdir()  # a param-DB cache: no simData.cPickle
    out = tmp_path / "out2"
    dest = link_sim_data(str(out), str(cache))
    assert dest is None, "must not pair a sweep with a generic upstream sim_data"


def test_none_when_no_sim_data_anywhere(tmp_path, monkeypatch):
    monkeypatch.delenv("VIVA_ECOLI_CORE_UPSTREAM_SIMDATA", raising=False)
    monkeypatch.delenv("VIVA_ECOLI_SIMDATA_CACHE", raising=False)
    dest = link_sim_data(str(tmp_path / "o"), str(tmp_path / "c"))
    assert dest is None
