"""equilibrium_ode_data makes equilibrium.yaml the authoritative source of the
equilibrium rate law (stoichiometry, kf/kr constants, symbolic_rates), splicing
the derived solver bookkeeping (Rp/Pp/mets_to_rxn_fluxes/integrate_dt_mask) from
the reconstruction. A fail-loud guard refuses a species order that does not match
the reconstruction's molecule_names.
"""
import numpy as np
import pytest

from viva_ecoli_core.declarative import (
    load_model_spec, default_equilibrium_model_path,
)
from viva_ecoli_core.declarative.compile import compile_rates, assemble_stoichiometry
from viva_ecoli_core.declarative.equilibrium_config import equilibrium_ode_data
from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr


def _bookkeeping(n_s, n_r):
    return {
        "integrate_dt_mask": np.ones(n_r, dtype=bool),
        "mets_to_rxn_fluxes": np.zeros((n_r, n_s)),
        "Rp": np.zeros((n_s, n_r)),
        "Pp": np.zeros((n_s, n_r)),
    }


def test_equilibrium_ode_data_sources_rate_law_from_model():
    spec = load_model_spec(default_equilibrium_model_path())
    names = list(spec.species)
    n_s, n_r = len(names), len(spec.reactions)
    bk = _bookkeeping(n_s, n_r)
    data = equilibrium_ode_data(molecule_names=names, **bk)

    rates, jac = compile_rates(spec)
    _, _, _, S = assemble_stoichiometry(spec)
    # rate law + constants from the model
    assert data["symbolic_rates_srepr"] == matrix_to_srepr(rates)
    assert data["symbolic_rates_jacobian_srepr"] == matrix_to_srepr(jac)
    assert data["rates_fwd"] == [r.rate_fwd for r in spec.reactions]
    assert data["rates_rev"] == [r.rate_rev for r in spec.reactions]
    assert data["stoich_matrix"] == S.astype(np.float64).tolist()
    # bookkeeping spliced through
    assert data["integrate_dt_mask"] == bk["integrate_dt_mask"].tolist()
    assert data["Rp"] == bk["Rp"].tolist()
    assert data["molecule_names"] == names


def test_equilibrium_ode_data_guards_species_order():
    spec = load_model_spec(default_equilibrium_model_path())
    names = list(spec.species)
    bad = ["WRONG[c]"] + names[1:]
    with pytest.raises(ValueError, match="species order"):
        equilibrium_ode_data(molecule_names=bad, **_bookkeeping(len(names), len(spec.reactions)))
