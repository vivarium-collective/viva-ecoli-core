"""Task 4 — ProcessContract + env-gated boundary predicates."""
import textwrap

import numpy as np
import pytest

from viva_ecoli_core.declarative.model_spec import load_model_spec
from viva_ecoli_core.declarative.contract import (
    build_contract, check_pre, check_post, moiety_matrix, ContractViolation,
)

GATE = "VIVARIUM_WORKBENCH_CONTRACTS"

SMALL = """
name: ab
kinetics: mass_action
symbols: {A: {unit: count, description: species A}, B: {unit: count, description: species B}}
species: [A, B]
parameters: {}
reactions:
  - id: r1
    reactants: {A: 1}
    products: {B: 1}
    rate_fwd: 1.0
    rate_rev: 0.0
contract:
  math: ["dy/dt = S . r(y)"]
  references: [reconstruction _make_y_dy]
"""


def _spec(tmp_path, body=SMALL):
    p = tmp_path / "m.yaml"
    p.write_text(textwrap.dedent(body))
    return load_model_spec(str(p))


def test_build_contract_has_math_and_symbols(tmp_path):
    c = build_contract(_spec(tmp_path)).to_dict()
    assert any("dy/dt" in str(m) for m in c["math"])
    assert set(c["symbols"]) >= {"A", "B"}


def test_moiety_matrix_is_conserved(tmp_path):
    # A -> B conserves A+B: a left-null-space row m of S with m @ S == 0
    spec = _spec(tmp_path)
    from viva_ecoli_core.declarative.compile import assemble_stoichiometry
    _, _, _, S = assemble_stoichiometry(spec)
    M = moiety_matrix(spec)
    assert M.shape[1] == S.shape[0]
    assert M.shape[0] >= 1
    np.testing.assert_allclose(M @ S, 0.0, atol=1e-9)


def test_pre_rejects_negative_counts(tmp_path, monkeypatch):
    spec = _spec(tmp_path)
    from viva_ecoli_core.declarative.compile import assemble_stoichiometry
    _, _, _, S = assemble_stoichiometry(spec)
    monkeypatch.setenv(GATE, "1")
    with pytest.raises(ContractViolation):
        check_pre(np.array([-1.0, 2.0]), S)
    # gate off -> no-op
    monkeypatch.delenv(GATE, raising=False)
    check_pre(np.array([-1.0, 2.0]), S)


def test_post_moiety_conservation(tmp_path, monkeypatch):
    # two forms sharing a conserved total: M = [[1,1,0]] over [HK, HKp, X]
    M = np.array([[1.0, 1.0, 0.0]])
    y0 = np.array([10.0, 0.0, 5.0])
    y1_ok = np.array([7.0, 3.0, 5.0])      # HK+HKp = 10 conserved
    y1_bad = np.array([7.0, 5.0, 5.0])     # HK+HKp = 12 violated
    monkeypatch.setenv(GATE, "1")
    check_post(y0, y1_ok, M)               # passes
    with pytest.raises(ContractViolation):
        check_post(y0, y1_bad, M)
    # gate off -> no-op even when violated
    monkeypatch.delenv(GATE, raising=False)
    check_post(y0, y1_bad, M)


def test_post_rejects_negative(tmp_path, monkeypatch):
    M = np.array([[1.0, 1.0, 0.0]])
    y0 = np.array([10.0, 0.0, 5.0])
    y1_neg = np.array([11.0, -1.0, 5.0])   # conserves the moiety but negative
    monkeypatch.setenv(GATE, "1")
    with pytest.raises(ContractViolation):
        check_post(y0, y1_neg, M)
