"""Task 3 — the re-anchor measurement.

The compiled model file must reproduce the reconstruction's ``symbolic_rates``.
Equivalence is checked STRUCTURALLY (``simplify(compiled - reconstruction) == 0``
per reaction) against a committed srepr snapshot, so the test needs no external
simdata bundle. A secondary numeric check confirms sampled evaluations agree.
"""
import json
from pathlib import Path

import numpy as np
import sympy

from viva_ecoli_core.declarative import load_model_spec, default_tcs_model_path
from viva_ecoli_core.declarative.compile import (
    assemble_stoichiometry, compile_rates, to_factory_config,
)

_MODEL = default_tcs_model_path()
_FIXTURE = Path(__file__).resolve().parent / "fixtures" / "tcs_reconstruction_rates.json"


def _fixture():
    return json.loads(_FIXTURE.read_text())


def test_compiled_rates_structurally_identical_to_reconstruction():
    fx = _fixture()
    recon = sympy.sympify(fx["reconstruction_rates_srepr"])
    compiled, _ = compile_rates(load_model_spec(str(_MODEL)))
    assert compiled.shape == recon.shape == (fx["n_reactions"], 1)
    n_diff = sum(1 for j in range(recon.shape[0])
                 if sympy.simplify(compiled[j] - recon[j]) != 0)
    assert n_diff == 0, f"{n_diff} reaction(s) differ from the reconstruction"


def test_compiled_stoichiometry_matches_reconstruction():
    # dy/dt = S . r(y). With rate_rev=0 for every reaction, the PRODUCT species
    # enter the dynamics only through S, not through symbolic_rates -- so the rate
    # equivalence test alone cannot catch a wrong products: coefficient. Pin S too.
    fx = _fixture()
    _, _, _, S = assemble_stoichiometry(load_model_spec(_MODEL))
    recon_S = np.asarray(fx["reconstruction_stoichiometry"], dtype=np.int64)
    assert S.shape == recon_S.shape == (fx["n_species"], fx["n_reactions"])
    np.testing.assert_array_equal(S, recon_S)


def test_compiled_rates_match_sampled_values():
    fx = _fixture()
    compiled, _ = compile_rates(load_model_spec(str(_MODEL)))
    y = list(sympy.symbols([f"y[{i}]" for i in range(fx["n_species"])]))
    f = sympy.lambdify(y, compiled, "numpy")
    for yv, expected in zip(fx["samples"], fx["expected_rates"]):
        got = np.asarray(f(*yv), float).ravel()
        np.testing.assert_allclose(got, expected, atol=1e-6)


def test_to_factory_config_matches_reconstruction_math():
    fx = _fixture()
    cfg = to_factory_config(load_model_spec(str(_MODEL)))
    # the math fields the two_component_system.ode_solver factory consumes
    for key in ("stoich_matrix_I", "stoich_matrix_J", "stoich_matrix_V",
                "rates_fwd", "rates_rev", "symbolic_rates_srepr",
                "symbolic_rates_jacobian_srepr"):
        assert key in cfg, f"missing factory key {key!r}"
    # the emitted symbolic srepr must be structurally the reconstruction's rates
    emitted = sympy.sympify(cfg["symbolic_rates_srepr"])
    recon = sympy.sympify(fx["reconstruction_rates_srepr"])
    assert all(sympy.simplify(emitted[j] - recon[j]) == 0 for j in range(recon.shape[0]))
    assert len(cfg["rates_fwd"]) == fx["n_reactions"]
