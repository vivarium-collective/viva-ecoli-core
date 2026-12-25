"""equilibrium_ode_data makes equilibrium.yaml the authoritative source of the
equilibrium rate-law STRUCTURE (stoichiometry + kf/kr-symbolic rates), while the
numeric rate constants flow through from the reconstruction (ParCa). Fail-loud
guards: a species order that does not match the reconstruction, and rate constants
that have drifted from ParCa (a stale model file).
"""
import numpy as np
import pytest

from viva_ecoli_core.declarative import (
    load_model_spec, default_equilibrium_model_path,
)
from viva_ecoli_core.declarative.compile import compile_rates, assemble_stoichiometry
from viva_ecoli_core.declarative.equilibrium_config import equilibrium_ode_data
from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr


def _spec():
    return load_model_spec(default_equilibrium_model_path())


def _args(spec, rates_fwd=None, rates_rev=None):
    n_s, n_r = len(spec.species), len(spec.reactions)
    return {
        # ParCa rate constants (default: consistent with the model file)
        "rates_fwd": [r.rate_fwd for r in spec.reactions] if rates_fwd is None else rates_fwd,
        "rates_rev": [r.rate_rev for r in spec.reactions] if rates_rev is None else rates_rev,
        "integrate_dt_mask": np.ones(n_r, dtype=bool),
        "mets_to_rxn_fluxes": np.zeros((n_r, n_s)),
        "Rp": np.zeros((n_s, n_r)),
        "Pp": np.zeros((n_s, n_r)),
    }


def test_equilibrium_ode_data_sources_structure_from_model_and_rates_from_parca():
    spec = _spec()
    names = list(spec.species)
    args = _args(spec)
    data = equilibrium_ode_data(molecule_names=names, spec=spec, **args)

    rates, jac = compile_rates(spec)
    _, _, _, S = assemble_stoichiometry(spec)
    # structure from the model file
    assert data["symbolic_rates_srepr"] == matrix_to_srepr(rates)
    assert data["symbolic_rates_jacobian_srepr"] == matrix_to_srepr(jac)
    assert data["stoich_matrix"] == S.astype(np.float64).tolist()
    # numeric rate constants flow through from ParCa (the passed arrays)
    assert data["rates_fwd"] == args["rates_fwd"]
    assert data["rates_rev"] == args["rates_rev"]
    # bookkeeping spliced through
    assert data["Rp"] == args["Rp"].tolist()
    assert data["molecule_names"] == names


def test_equilibrium_ode_data_guards_species_order():
    spec = _spec()
    bad = ["WRONG[c]"] + list(spec.species)[1:]
    with pytest.raises(ValueError, match="species order"):
        equilibrium_ode_data(molecule_names=bad, spec=spec, **_args(spec))


def test_equilibrium_ode_data_fails_loud_on_rate_drift_from_parca():
    """A ParCa rate change that is not reflected in the model file must fail loud,
    not be silently overridden by the frozen file."""
    spec = _spec()
    drifted = [r.rate_fwd for r in spec.reactions]
    drifted[0] = drifted[0] + 1.0  # ParCa produced a different constant
    with pytest.raises(ValueError, match="drifted|stale"):
        equilibrium_ode_data(molecule_names=list(spec.species), spec=spec,
                             **_args(spec, rates_fwd=drifted))
