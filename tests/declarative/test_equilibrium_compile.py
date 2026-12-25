"""Equilibrium declarative support — compiler mirrors the reconstruction's
_make_rates: symbolic kf[j]/kr[j] constants (not baked), reverse flux scaled by
kr**fwd_stoich for dissociation, single-product assumption, Jacobian over y only.
"""
import textwrap

import pytest
import sympy

from viva_ecoli_core.declarative.model_spec import load_model_spec, SpecError
from viva_ecoli_core.declarative.compile import compile_rates


def _spec(tmp_path, body):
    p = tmp_path / "m.yaml"
    p.write_text(textwrap.dedent(body))
    return load_model_spec(str(p))


EQ = """
name: eq
kinetics: equilibrium_mass_action
symbols: {A: {}, B: {}, C: {}}
species: [A, B, C]
parameters: {}
reactions:
  - id: assoc
    reactants: {A: 1, B: 1}
    products: {C: 1}
    rate_fwd: 2.0
    rate_rev: 0.5
  - id: dissoc
    reactants: {A: 2}
    products: {C: 1}
    rate_fwd: 1.0
    rate_rev: 0.5
contract: {}
"""


def test_equilibrium_rates_use_symbolic_kf_kr_and_dissociation_scaling(tmp_path):
    rates, jac = compile_rates(_spec(tmp_path, EQ))
    y0, y1, y2 = sympy.symbols(["y[0]", "y[1]", "y[2]"])
    kf0, kf1 = sympy.symbols(["kf[0]", "kf[1]"])
    kr0, kr1 = sympy.symbols(["kr[0]", "kr[1]"])
    # assoc: kf0*A*B - kr0*C ; dissoc (fwd_stoich=2): kf1*A**2 - kr1**2*C.
    # Float exponents (y**2.0, kr**2.0) match the reconstruction's srepr byte-for-byte.
    assert sympy.simplify(rates[0] - (kf0 * y0 * y1 - kr0 * y2)) == 0
    assert sympy.simplify(rates[1] - (kf1 * y0**2.0 - kr1**2.0 * y2)) == 0
    assert "Float" in sympy.srepr(rates[1])  # dissociation exponent is a Float, not Integer
    # rate constants are symbolic, not baked
    names = {s.name for s in rates.free_symbols}
    assert {"kf[0]", "kf[1]", "kr[0]", "kr[1]"} <= names
    # Jacobian is over y only (species columns), not kf/kr
    assert jac.shape == (2, 3)


def test_equilibrium_rejects_multi_product(tmp_path):
    body = EQ.replace("products: {C: 1}\n    rate_fwd: 2.0", "products: {C: 2}\n    rate_fwd: 2.0")
    with pytest.raises((SpecError, ValueError)):
        compile_rates(_spec(tmp_path, body))
