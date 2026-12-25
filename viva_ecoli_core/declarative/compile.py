"""Compile a :class:`ModelSpec` to the symbolic reaction-ODE form the engine's
existing back half consumes.

``assemble_stoichiometry`` builds the stoichiometry matrix ``S`` (species x
reactions, arbitrary integer entries — not restricted to {-1,0,+1}).
``compile_rates`` turns each reaction's infix rate law into a ``sympy.Matrix``
rate vector ``r(y)`` (parameters substituted to their numeric values, so the
result is over the species symbols, matching the reconstruction's
``symbolic_rates``) and its analytic Jacobian ``dr/dy``.

The downstream path (srepr round-trip, ``build_ode`` compilation, the
``two_component_system.ode_solver`` factory) already exists and is reused; see
``library/symbolic_ode.py``.
"""
from __future__ import annotations

import numpy as np
import sympy

from viva_ecoli_core.declarative.model_spec import ModelSpec


def assemble_stoichiometry(spec: ModelSpec):
    """Return ``(I, J, V, S)``: sparse triplets and the dense stoichiometry
    matrix ``S`` of shape ``(n_species, n_reactions)`` with arbitrary integer
    entries. Column order follows ``spec.reactions``; row order ``spec.species``."""
    sp_index = {s: i for i, s in enumerate(spec.species)}
    n_s, n_r = len(spec.species), len(spec.reactions)
    S = np.zeros((n_s, n_r), dtype=np.int64)
    for j, rxn in enumerate(spec.reactions):
        for species, coeff in rxn.stoichiometry.items():
            S[sp_index[species], j] = coeff
    I, J = np.nonzero(S)
    V = S[I, J]
    return I, J, V, S


def _species_symbols(spec: ModelSpec) -> list[sympy.Symbol]:
    return [sympy.Symbol(s) for s in spec.species]


def compile_rates(spec: ModelSpec):
    """Return ``(rates, jacobian)`` as ``sympy.Matrix`` objects.

    ``rates`` is the ``(n_reactions, 1)`` rate vector ``r(y)`` with parameters
    substituted to their numeric values (so free symbols are exactly the
    species). ``jacobian`` is ``dr/dy`` over the species, ordered by
    ``spec.species``."""
    species_syms = _species_symbols(spec)
    local = {s: sympy.Symbol(s) for s in spec.allowed_names()}
    param_subs = {sympy.Symbol(k): v for k, v in spec.parameters.items()}

    rate_exprs = []
    for rxn in spec.reactions:
        expr = sympy.sympify(rxn.rate, locals=local).subs(param_subs)
        rate_exprs.append(expr)

    rates = sympy.Matrix(rate_exprs)
    jacobian = rates.jacobian(species_syms)
    return rates, jacobian
