"""Method-true process contract + env-gated boundary predicates for a
declarative reaction-ODE process.

``build_contract`` renders a :class:`bigraph_schema.ProcessContract` stating the
method (``dy/dt = S . r(y)``), the symbol legend, assumptions and references.
``check_pre`` / ``check_post`` enforce the requires/ensures at the process
boundary — non-negativity and per-moiety mass conservation — but only when the
``VIVARIUM_WORKBENCH_CONTRACTS`` environment gate is truthy, matching the
ecosystem's opt-in contract enforcement.
"""
from __future__ import annotations

import os

import numpy as np
import sympy

from bigraph_schema import ProcessContract

from viva_ecoli_core.declarative.compile import assemble_stoichiometry
from viva_ecoli_core.declarative.model_spec import ModelSpec

GATE_ENV = "VIVARIUM_WORKBENCH_CONTRACTS"


class ContractViolation(AssertionError):
    """A requires/ensures predicate failed at the process boundary."""


def contracts_enabled() -> bool:
    return bool(os.environ.get(GATE_ENV))


def moiety_matrix(spec: ModelSpec) -> np.ndarray:
    """Conserved moieties: an integer basis of the left null space of ``S``
    (rows ``m`` with ``m @ S == 0``, so ``m @ y`` is invariant under
    ``dy/dt = S . r``)."""
    _, _, _, S = assemble_stoichiometry(spec)
    Sm = sympy.Matrix(S.tolist())
    rows = []
    for v in Sm.T.nullspace():
        denom = sympy.ilcm(*[sympy.Rational(x).q for x in v]) if len(v) else 1
        rows.append([int(sympy.Rational(x) * denom) for x in v])
    if not rows:
        return np.zeros((0, S.shape[0]), dtype=float)
    return np.array(rows, dtype=float)


def conservation_discharged(spec: ModelSpec, atol: float = 1e-9) -> bool:
    """Static discharge of per-moiety mass conservation: every conserved moiety
    ``m`` (a left-null-space row of ``S``) satisfies ``m @ S == 0`` exactly, so
    the continuous ODE conserves it by construction. Returns False if the network
    has no conserved moieties (e.g. an open synthesis reaction)."""
    _, _, _, S = assemble_stoichiometry(spec)
    M = moiety_matrix(spec)
    if M.shape[0] == 0:
        return False
    return bool(np.allclose(M @ S, 0.0, atol=atol))


def build_contract(spec: ModelSpec) -> ProcessContract:
    """Render the method-true :class:`ProcessContract` for ``spec``."""
    contract = spec.contract or {}
    math = list(contract.get("math") or []) or ["dy/dt = S . r(y)"]
    symbols = {name: (sym.description or sym.unit) for name, sym in spec.symbols.items()}
    assumptions = list(contract.get("assumptions") or [])
    if spec.kinetics == "mass_action":
        assumptions.append("mass-action kinetics over net stoichiometry")
    return ProcessContract(
        summary=f"{spec.name}: reaction-network ODE ({len(spec.species)} species, "
                f"{len(spec.reactions)} reactions)",
        math=math,
        symbols=symbols,
        assumptions=assumptions,
        references=list(contract.get("references") or []),
    )


def check_pre(y0: np.ndarray, S: np.ndarray) -> None:
    """Pre-condition: counts non-negative and ``S`` well-formed. No-op unless gated."""
    if not contracts_enabled():
        return
    y0 = np.asarray(y0, float)
    if S.ndim != 2:
        raise ContractViolation(f"stoichiometry matrix must be 2-D, got shape {S.shape}")
    if np.any(y0 < 0):
        raise ContractViolation(f"pre-condition y0 >= 0 violated (min {y0.min():.3g})")


def check_post(y0: np.ndarray, y1: np.ndarray, moiety: np.ndarray,
               atol: float = 1e-6) -> None:
    """Post-condition: counts non-negative and every conserved moiety preserved.
    No-op unless gated."""
    if not contracts_enabled():
        return
    y0 = np.asarray(y0, float)
    y1 = np.asarray(y1, float)
    if np.any(y1 < 0):
        raise ContractViolation(f"post-condition y >= 0 violated (min {y1.min():.3g})")
    moiety = np.asarray(moiety, float)
    if moiety.size:
        drift = moiety @ y1 - moiety @ y0
        if not np.allclose(drift, 0.0, atol=atol):
            raise ContractViolation(
                f"per-moiety mass conservation violated (max drift {np.abs(drift).max():.3g})")
