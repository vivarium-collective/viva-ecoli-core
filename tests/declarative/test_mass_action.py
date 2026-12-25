"""Task 3 (schema/compiler extension) — mass-action reaction form.

The reconstruction builds TCS symbolic_rates as pure mass-action over indexed
``y[i]`` symbols. The declarative mass-action form must reproduce that exactly:
``rate_j = rate_fwd * prod(reactant^coeff) - rate_rev * prod(product^coeff)``.
"""
import textwrap

import numpy as np
import sympy

from viva_ecoli_core.declarative.model_spec import load_model_spec
from viva_ecoli_core.declarative.compile import assemble_stoichiometry, compile_rates


def _spec(tmp_path, body):
    p = tmp_path / "m.yaml"
    p.write_text(textwrap.dedent(body))
    return load_model_spec(str(p))


MA = """
name: ma
kinetics: mass_action
symbols: {A: {}, B: {}, C: {}}
species: [A, B, C]
parameters: {}
reactions:
  - id: r1
    reactants: {A: 1, B: 1}
    products: {C: 1}
    rate_fwd: 2.0
    rate_rev: 0.5
contract: {}
"""


def test_mass_action_stoichiometry(tmp_path):
    spec = _spec(tmp_path, MA)
    _, _, _, S = assemble_stoichiometry(spec)
    # species [A,B,C] x reaction [r1]: reactants negative, product positive
    np.testing.assert_array_equal(S, np.array([[-1], [-1], [1]]))


def test_mass_action_rate_uses_index_symbols_and_handvalue(tmp_path):
    spec = _spec(tmp_path, MA)
    rates, _ = compile_rates(spec)
    # symbols must be the reconstruction's indexed y[i], not the species names
    names = {s.name for s in rates.free_symbols}
    assert names == {"y[0]", "y[1]", "y[2]"}
    y = sympy.symbols(["y[0]", "y[1]", "y[2]"])
    f = sympy.lambdify(y, rates, "numpy")
    # rate = 2.0*A*B - 0.5*C at A=3,B=4,C=5 -> 24 - 2.5 = 21.5
    val = np.asarray(f(3.0, 4.0, 5.0), float).ravel()
    np.testing.assert_allclose(val, [21.5])


def test_mass_action_arbitrary_coeff(tmp_path):
    body = MA.replace("reactants: {A: 1, B: 1}", "reactants: {A: 2}")
    spec = _spec(tmp_path, body)
    rates, _ = compile_rates(spec)
    y = sympy.symbols(["y[0]", "y[1]", "y[2]"])
    f = sympy.lambdify(y, rates, "numpy")
    # 2A -> C : rate = 2.0*A**2 - 0.5*C at A=3,C=5 -> 18 - 2.5 = 15.5
    val = np.asarray(f(3.0, 0.0, 5.0), float).ravel()
    np.testing.assert_allclose(val, [15.5])
    # stoich: A consumed with coeff 2
    _, _, _, S = assemble_stoichiometry(spec)
    assert S[0, 0] == -2 and S[2, 0] == 1
