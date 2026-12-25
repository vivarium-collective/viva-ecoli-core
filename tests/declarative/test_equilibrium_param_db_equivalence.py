"""Bundle-gated: the YAML-sourced equilibrium ``_data`` block must be byte-equal
to one built directly from the reconstruction (the pre-declarative construction).
This is what guarantees the materialized param DB -- and thus the simulation -- is
unchanged when equilibrium.yaml becomes the authoritative source.

Skips without a sim_data bundle (VIVA_ECOLI_SIMDATA_CACHE); runs in CI with it.
"""
import json
import pickle

from viva_ecoli_core.declarative import equilibrium_ode_data
from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr


def _assert_byte_equal(a, b, key):
    """Byte-level equality: json serialization distinguishes 1.0 from 1 and str from
    other reprs, so this catches dtype/type divergences that `==` would hide."""
    assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True), (
        f"field {key!r} not byte-equal")


def _reconstruction_direct_data(eq):
    """The equilibrium `_data` built straight from the reconstruction object, exactly
    as get_equilibrium_config did before sourcing from the model file."""
    return {
        "stoich_matrix": eq._stoichMatrix.tolist(),
        "rates_fwd": eq.rates_fwd.tolist(),
        "rates_rev": eq.rates_rev.tolist(),
        "integrate_dt_mask": eq.integrate_dt_mask.tolist(),
        "mets_to_rxn_fluxes": eq.mets_to_rxn_fluxes.tolist(),
        "Rp": eq.Rp.tolist(),
        "Pp": eq.Pp.tolist(),
        "symbolic_rates_srepr": matrix_to_srepr(eq.symbolic_rates),
        "symbolic_rates_jacobian_srepr": matrix_to_srepr(eq.symbolic_rates_jacobian),
        "molecule_names": list(eq.molecule_names),
    }


def test_yaml_sourced_equilibrium_data_byte_equals_reconstruction(legacy_cache_dir):
    sd = pickle.load(open(legacy_cache_dir / "simData.cPickle", "rb"))
    eq = sd.process.equilibrium
    direct = _reconstruction_direct_data(eq)
    yaml_sourced = equilibrium_ode_data(
        molecule_names=list(eq.molecule_names),
        rates_fwd=eq.rates_fwd,
        rates_rev=eq.rates_rev,
        integrate_dt_mask=eq.integrate_dt_mask,
        mets_to_rxn_fluxes=eq.mets_to_rxn_fluxes,
        Rp=eq.Rp,
        Pp=eq.Pp,
    )
    assert set(yaml_sourced) == set(direct)
    for key in direct:
        assert yaml_sourced[key] == direct[key], f"field {key!r} diverged"
        _assert_byte_equal(yaml_sourced[key], direct[key], key)


def test_get_equilibrium_config_data_byte_equals_reconstruction(legacy_cache_dir):
    """End-to-end: the live get_equilibrium_config (now YAML-sourced) produces the
    same _data as a reconstruction-direct build, so the materialized param DB is
    unchanged."""
    from viva_ecoli_core.library.sim_data import LoadSimData

    loader = LoadSimData(sim_data_path=str(legacy_cache_dir / "simData.cPickle"))
    data = loader.get_equilibrium_config()["fluxesAndMoleculesToSS"]["_data"]
    direct = _reconstruction_direct_data(loader.sim_data.process.equilibrium)
    assert set(data) == set(direct)
    for key in direct:
        assert data[key] == direct[key], f"field {key!r} diverged"
        _assert_byte_equal(data[key], direct[key], key)
