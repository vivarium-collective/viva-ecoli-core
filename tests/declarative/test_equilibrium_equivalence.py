"""equilibrium.yaml must reproduce the reconstruction's equilibrium rate law
byte-for-byte. Pinned bundle-free against a committed fixture: the srepr of the
symbolic rates and Jacobian (byte-exact, so the materialized param DB is
identical) and the exact stoichiometry. Generated once from the native 95b0b45
reconstruction.
"""
import json
from pathlib import Path

import numpy as np

from viva_ecoli_core.declarative import load_model_spec, default_equilibrium_model_path
from viva_ecoli_core.declarative.compile import compile_rates, assemble_stoichiometry
from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr

FIXTURE = Path(__file__).parent / "fixtures" / "equilibrium_reconstruction_rates.json"


def _load():
    fx = json.loads(FIXTURE.read_text())
    spec = load_model_spec(str(default_equilibrium_model_path()))
    return fx, spec


def test_compiled_equilibrium_srepr_byte_exact_with_reconstruction():
    fx, spec = _load()
    rates, jac = compile_rates(spec)
    assert matrix_to_srepr(rates) == fx["reconstruction_rates_srepr"]
    assert matrix_to_srepr(jac) == fx["reconstruction_jacobian_srepr"]


def test_compiled_equilibrium_stoichiometry_matches_reconstruction():
    fx, spec = _load()
    _, _, _, S = assemble_stoichiometry(spec)
    expected = np.asarray(fx["reconstruction_stoichiometry"], dtype=np.int64)
    assert S.shape == expected.shape
    assert np.array_equal(S, expected)


def test_model_rate_constants_match_reconstruction():
    """The model file's documented rate constants must match the reconstruction's
    (ParCa) values. Pins the numerics bundle-free, so a stale/corrupted rate in the
    hand-generated YAML fails here instead of silently materializing a bad param DB."""
    fx, spec = _load()
    assert [r.rate_fwd for r in spec.reactions] == fx["reconstruction_rates_fwd"]
    assert [r.rate_rev for r in spec.reactions] == fx["reconstruction_rates_rev"]


def test_tetracycline_feature_constants_are_surfaced():
    """The marR-tet feature's tuned constants (previously buried in sim_data.py)
    are now identifiable in the model file's features block."""
    _, spec = _load()
    feat = spec.features["tetracycline"]
    (rxn,) = [r for r in feat.reactions if r.id == "marR-tet"]
    assert rxn.rate_fwd == 1.0
    assert rxn.rate_rev == 1e-6
    assert rxn.reactants == {"CPLX0-7710[c]": 1, "tetracycline[c]": 1}
    assert rxn.products == {"marR-tet[c]": 1}
    assert "tetracycline[c]" in feat.adds_species  # not in the base network
