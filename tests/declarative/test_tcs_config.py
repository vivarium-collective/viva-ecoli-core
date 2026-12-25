"""Task 5 — model file authoritative for TCS + static conservation discharge."""
from pathlib import Path

import numpy as np
import pytest

from viva_ecoli_core.declarative import load_model_spec
from viva_ecoli_core.declarative.compile import to_factory_config
from viva_ecoli_core.declarative.contract import conservation_discharged
from viva_ecoli_core.declarative.tcs_config import (
    default_tcs_model_path, tcs_ode_data,
)

_MODEL = default_tcs_model_path()


def _species():
    return list(load_model_spec(_MODEL).species)


def _stub_bookkeeping(species):
    n = len(species)
    return dict(
        molecule_names=species,
        independent_molecule_indexes=[0, 1],
        atp_reaction_reactant_mask=[False] * 29,
        independent_molecules_atp_index=0,
        dependency_matrix=np.zeros((n, 2)).tolist(),
    )


def test_tcs_ode_data_sources_rate_law_from_model_file():
    species = _species()
    data = tcs_ode_data(model_path=_MODEL, **_stub_bookkeeping(species))
    cfg = to_factory_config(load_model_spec(_MODEL))
    # the rate-law fields come from the compiled model file
    assert data["symbolic_rates_srepr"] == cfg["symbolic_rates_srepr"]
    assert data["symbolic_rates_jacobian_srepr"] == cfg["symbolic_rates_jacobian_srepr"]
    assert data["rates_fwd"] == cfg["rates_fwd"]
    # the solver-bookkeeping fields are carried through from the reconstruction
    assert data["independent_molecule_indexes"] == [0, 1]
    assert data["independent_molecules_atp_index"] == 0


def test_tcs_ode_data_guards_species_order_mismatch():
    species = _species()
    bad = _stub_bookkeeping(species)
    bad["molecule_names"] = list(reversed(species))  # order no longer matches
    with pytest.raises(ValueError):
        tcs_ode_data(model_path=_MODEL, **bad)


def test_tcs_conservation_is_statically_discharged():
    spec = load_model_spec(_MODEL)
    assert conservation_discharged(spec) is True


def test_tcs_model_ships_as_package_data():
    # The authoritative model file must live inside the package, or a non-editable
    # (wheel/git) install of the engine cannot find it and config-building crashes.
    from importlib.resources import files
    p = files("viva_ecoli_core.declarative").joinpath("models", "tcs.yaml")
    assert p.is_file(), "model/tcs.yaml is not shipped as viva_ecoli_core package data"
    # default_tcs_model_path must resolve under the package, not the repo root
    assert "viva_ecoli_core" in default_tcs_model_path()


def test_conservation_discharged_false_for_nonconserving_network(tmp_path):
    # a reaction that creates mass from nothing (no reactants) is not conserved
    p = tmp_path / "m.yaml"
    p.write_text(
        "name: open\nkinetics: mass_action\nsymbols: {A: {}}\nspecies: [A]\n"
        "parameters: {}\nreactions:\n  - id: synth\n    reactants: {}\n"
        "    products: {A: 1}\n    rate_fwd: 1.0\n    rate_rev: 0.0\ncontract: {}\n"
    )
    assert conservation_discharged(load_model_spec(str(p))) is False
