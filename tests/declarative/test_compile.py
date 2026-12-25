"""Task 2 — rate-law compiler + stoichiometry assembly."""
import textwrap

import numpy as np
import sympy

from viva_ecoli_core.declarative.model_spec import load_model_spec
from viva_ecoli_core.declarative.compile import assemble_stoichiometry, compile_rates


def _spec(tmp_path, body):
    p = tmp_path / "m.yaml"
    p.write_text(textwrap.dedent(body))
    return load_model_spec(str(p))


# A spec with arbitrary (non +/-1) integer stoichiometry: 2A -> B ; B -> 2C.
ARBITRARY = """
name: toy
symbols: {k1: {}, k2: {}, A: {}, B: {}, C: {}}
species: [A, B, C]
parameters: {k1: 2.0, k2: 3.0}
reactions:
  - id: r1
    stoichiometry: {A: -2, B: 1}
    rate: "k1*A"
  - id: r2
    stoichiometry: {B: -1, C: 2}
    rate: "k2*B"
contract: {}
"""


def test_stoichiometry_arbitrary_integer(tmp_path):
    spec = _spec(tmp_path, ARBITRARY)
    I, J, V, S = assemble_stoichiometry(spec)
    # species x reactions
    assert S.shape == (3, 2)
    np.testing.assert_array_equal(S, np.array([[-2, 0], [1, -1], [0, 2]]))
    # sparse triplets reconstruct S
    S2 = np.zeros_like(S)
    S2[I, J] = V
    np.testing.assert_array_equal(S2, S)


def test_rate_vector_matches_handvalue(tmp_path):
    spec = _spec(tmp_path, ARBITRARY)
    rates, _ = compile_rates(spec)
    syms = [sympy.Symbol(s) for s in spec.species]
    f = sympy.lambdify(syms, rates, "numpy")
    # at A=5,B=7,C=0: r1=k1*A=2*5=10 ; r2=k2*B=3*7=21
    val = np.asarray(f(5.0, 7.0, 0.0), float).ravel()
    np.testing.assert_allclose(val, [10.0, 21.0])


def test_jacobian_matches_finite_difference(tmp_path):
    # non-linear rate so the Jacobian is state-dependent
    body = ARBITRARY.replace('rate: "k1*A"', 'rate: "k1*A*B"')
    spec = _spec(tmp_path, body)
    rates, jac = compile_rates(spec)
    syms = [sympy.Symbol(s) for s in spec.species]
    fr = sympy.lambdify(syms, rates, "numpy")
    fj = sympy.lambdify(syms, jac, "numpy")
    y = np.array([1.3, 2.1, 0.7])
    J_sym = np.asarray(fj(*y), float)
    # central finite difference of the rate vector
    n_r, n_s = J_sym.shape
    J_fd = np.zeros((n_r, n_s))
    h = 1e-6
    for k in range(n_s):
        yp = y.copy(); yp[k] += h
        ym = y.copy(); ym[k] -= h
        J_fd[:, k] = (np.asarray(fr(*yp), float).ravel()
                      - np.asarray(fr(*ym), float).ravel()) / (2 * h)
    np.testing.assert_allclose(J_sym, J_fd, atol=1e-6)
