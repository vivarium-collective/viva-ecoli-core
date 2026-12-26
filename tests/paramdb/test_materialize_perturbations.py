"""I3.2 Task 2: ``materialize_param_db`` applies genetic perturbations to the
transient fitted object before the config getters run, so a perturbed param DB is
produced with no raw-object re-pickle. The perturbation lands in the
``ecoli-transcript-initiation`` config's ``perturbations`` key (sim_data.py:906
sources it from ``sim_data.genetic_perturbations``).
"""
from __future__ import annotations

import copy

import pytest

from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db
from viva_ecoli_core.paramdb.reader import ParamDBReader

BP = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}


@pytest.fixture(scope="module")
def sim_data_obj(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


def test_materialize_applies_perturbations(sim_data_obj, tmp_path):
    tu = str(sim_data_obj.process.transcription.rna_data["id"][0])
    db = materialize_param_db(
        copy.deepcopy(sim_data_obj), tmp_path / "pert",
        build_params=BP, perturbations={tu: 1.1e-3})
    cfg = ParamDBReader(db).get_config("ecoli-transcript-initiation")
    assert cfg["perturbations"] == {tu: 1.1e-3}


def test_materialize_rejects_unknown_perturbation_tu(sim_data_obj, tmp_path):
    with pytest.raises(ValueError, match="does not have|unknown"):
        materialize_param_db(
            copy.deepcopy(sim_data_obj), tmp_path / "bad",
            build_params=BP, perturbations={"NOT_A_REAL_TU[c]": 1.0})


def test_materialize_no_perturbations_is_unchanged(sim_data_obj, tmp_path):
    db = materialize_param_db(
        copy.deepcopy(sim_data_obj), tmp_path / "plain", build_params=BP)
    cfg = ParamDBReader(db).get_config("ecoli-transcript-initiation")
    assert cfg["perturbations"] == {}
