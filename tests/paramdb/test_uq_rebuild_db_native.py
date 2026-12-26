"""I3 (UQ migration): deep-UQ REBUILD no longer reads/writes a raw pickle.

Without a raw ``sim_data`` (``simData.cPickle`` is retired) a REBUILD injector
fails loud; given one explicitly it materializes each per-sample bundle as a param
DB (``materialize_param_db``), not a pickle.
"""
from __future__ import annotations

import copy
import os

import pytest

from viva_ecoli_core._pbg.uq_sim_data_injection import (
    SimDataInjector, cell_dry_mass_fraction,
)
from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db

BP = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}


@pytest.fixture(scope="module")
def sim_data_obj(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


def test_rebuild_without_raw_sim_data_fails_loud(sim_data_obj, tmp_path):
    # A valid DB bundle (loads fine) that holds no simData.cPickle: the REBUILD
    # guard is what fires, not the base-bundle load.
    db = tmp_path / "db"
    materialize_param_db(copy.deepcopy(sim_data_obj), db, build_params=BP)
    with pytest.raises(FileNotFoundError, match="no longer writes simData.cPickle"):
        SimDataInjector([cell_dry_mass_fraction()], cache_dir=str(db))


def test_rebuild_materializes_db_bundle_no_pickle(sim_data_obj, legacy_cache_dir, tmp_path):
    sdp = os.path.join(str(legacy_cache_dir), "simData.cPickle")
    if not os.path.exists(sdp):
        pytest.skip("reference bundle has no simData.cPickle")
    # Base bundle = a valid DB (loads with no verify); the raw object the REBUILD
    # mutates comes from an explicit sim_data_path.
    db = tmp_path / "db"
    materialize_param_db(copy.deepcopy(sim_data_obj), db, build_params=BP)
    inj = SimDataInjector([cell_dry_mass_fraction()],
                          cache_dir=str(db), sim_data_path=sdp)
    bundle, overrides, cleanup = inj.materialize({"cell_dry_mass_fraction": 0.3}, seed=0)
    try:
        # The REBUILD sample materialized a param-DB bundle (configs + initial_state)
        # via materialize_param_db — no raw pickle (the capstone pins that artifact).
        assert "configs" in bundle and "initial_state" in bundle
    finally:
        cleanup()
