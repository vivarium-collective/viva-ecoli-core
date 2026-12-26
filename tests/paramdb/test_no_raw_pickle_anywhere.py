"""I3 capstone: viva_ecoli_core produces no raw ``SimulationDataEcoli`` pickle.

The param DB is the sole ParCa artifact. The three write paths that used to emit a
raw pickle — the fit (``parca_state.pkl``), the legacy bundle writer
(``simData.cPickle``), and the perturbed/UQ bundle (also ``simData.cPickle``) —
now emit a param DB or a config dill, never a pickled sim_data object. This pins
that the artifacts of ``materialize_param_db`` and ``save_sim_input`` contain no
``.cPickle`` and no raw ``.pkl`` of the sim_data object.
"""
from __future__ import annotations

import copy

import pytest

from viva_ecoli_core.core import save_sim_input
from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db

BP = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}


@pytest.fixture(scope="module")
def sim_data_obj(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


def _raw_pickles(root):
    return sorted(
        str(p.relative_to(root)) for p in root.rglob("*")
        if p.is_file() and (p.name == "simData.cPickle"
                            or p.name.endswith(".cPickle")
                            or p.name == "parca_state.pkl"))


def test_materialize_param_db_emits_no_raw_pickle(sim_data_obj, tmp_path):
    out = tmp_path / "db"
    materialize_param_db(copy.deepcopy(sim_data_obj), out, build_params=BP)
    assert _raw_pickles(out) == [], f"materialize emitted raw pickle(s): {_raw_pickles(out)}"


def test_save_sim_input_emits_no_simdata_cpickle(sim_data_obj, tmp_path):
    out = tmp_path / "bundle"
    save_sim_input(copy.deepcopy(sim_data_obj), bundle_dir=str(out), seed=0)
    assert not (out / "simData.cPickle").exists(), \
        "save_sim_input must not write a raw simData.cPickle (I3)"
    assert _raw_pickles(out) == [], f"save_sim_input emitted raw pickle(s): {_raw_pickles(out)}"


def test_shipped_fixture_has_no_raw_pickle():
    """The fixture this package SHIPS is a DB, never a raw pickle."""
    from viva_ecoli_core.paramdb.resolve import packaged_param_db
    db = packaged_param_db()
    if db is None:
        pytest.skip("no shipped param-DB fixture resolved (LFS not pulled)")
    from pathlib import Path
    assert _raw_pickles(Path(db)) == [], f"shipped fixture has raw pickle(s): {_raw_pickles(Path(db))}"
