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

from viva_ecoli_core.declarative.model_spec import ModelSpec, SpecError
from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr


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


def _index_symbols(n: int) -> list[sympy.Symbol]:
    """The reconstruction's indexed state symbols ``y[0] .. y[n-1]``."""
    return list(sympy.symbols([f"y[{i}]" for i in range(n)]))


def _compile_mass_action(spec: ModelSpec):
    """Generate mass-action rates over indexed ``y[i]`` symbols, mirroring the
    reconstruction's ``_make_y_dy``: for each reaction,
    ``rate_fwd * prod(y[i]^|S<0|) - rate_rev * prod(y[i]^S>0)`` over the *net*
    stoichiometry ``S``. Reproduces ``symbolic_rates`` structurally."""
    _, _, _, S = assemble_stoichiometry(spec)
    y = _index_symbols(len(spec.species))
    rates = []
    for j, rxn in enumerate(spec.reactions):
        col = S[:, j]
        reactant_flux = sympy.Float(rxn.rate_fwd)
        for i in np.where(col < 0)[0]:
            stoich = int(-col[i])
            reactant_flux *= y[i] if stoich == 1 else y[i] ** stoich
        product_flux = sympy.Float(rxn.rate_rev)
        for i in np.where(col > 0)[0]:
            stoich = int(col[i])
            product_flux *= y[i] if stoich == 1 else y[i] ** stoich
        rates.append(reactant_flux - product_flux)
    rates = sympy.Matrix(rates)
    return rates, rates.jacobian(y)


def _compile_equilibrium(spec: ModelSpec):
    """Generate equilibrium rates over indexed ``y[i]`` with **symbolic** rate
    constants ``kf[j]``/``kr[j]`` (not baked), mirroring the reconstruction's
    ``_make_rates``: the reverse flux is scaled by ``kr[j] ** fwd_stoich`` for a
    dissociation (max reactant stoichiometry > 1), and each reaction must have a
    single product (stoichiometry 1). The Jacobian is taken over ``y`` only.
    The numeric ``rate_fwd``/``rate_rev`` are bound to ``kf``/``kr`` at runtime by
    ``build_ode.rates(t, y, kf, kr)``."""
    _, _, _, S = assemble_stoichiometry(spec)
    n_s, n_r = S.shape
    y = _index_symbols(n_s)
    kf = [sympy.Symbol(f"kf[{j}]") for j in range(n_r)]
    kr = [sympy.Symbol(f"kr[{j}]") for j in range(n_r)]
    rates = []
    for j, rxn in enumerate(spec.reactions):
        col = S[:, j]
        # Float stoichiometry exponents, byte-for-byte matching the reconstruction's
        # _make_rates (which indexes a float stoich_matrix) so the compiled srepr is
        # identical to the engine's -- required for param-DB equivalence.
        fwd_stoich = 1.0
        reactant_flux = kf[j]
        for i in np.where(col < 0)[0]:
            stoich = float(-col[i])
            if stoich == 1:
                reactant_flux *= y[i]
            else:
                if stoich > fwd_stoich:
                    fwd_stoich = stoich
                reactant_flux *= y[i] ** stoich
        product_flux = kr[j] ** fwd_stoich if fwd_stoich > 1 else kr[j]
        for i in np.where(col > 0)[0]:
            stoich = float(col[i])
            if stoich != 1:
                raise SpecError(
                    f"equilibrium reaction {rxn.id!r} must have a single product "
                    f"(stoichiometry 1); got {stoich}")
            product_flux *= y[i]
        rates.append(reactant_flux - product_flux)
    rates = sympy.Matrix(rates)
    return rates, rates.jacobian(y)


def compile_rates(spec: ModelSpec):
    """Return ``(rates, jacobian)`` as ``sympy.Matrix`` objects.

    ``equilibrium_mass_action`` specs keep symbolic ``kf[j]``/``kr[j]`` constants
    (matching ``build_ode.rates``). ``mass_action`` specs generate rates over
    indexed ``y[i]`` with numeric constants baked (matching ``build_ode.derivatives``).
    Explicit specs sympify each ``rate`` with parameters substituted. ``jacobian``
    is ``dr/dy``."""
    if spec.kinetics == "equilibrium_mass_action":
        return _compile_equilibrium(spec)
    if spec.kinetics == "mass_action" or any(r.is_mass_action for r in spec.reactions):
        return _compile_mass_action(spec)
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


def to_factory_config(spec: ModelSpec) -> dict:
    """Emit the *mathematical* fields the ``two_component_system.ode_solver``
    factory consumes: sparse stoichiometry, forward/reverse rate constants, and
    the symbolic rate + Jacobian as srepr text (reusing
    ``symbolic_ode.matrix_to_srepr``). The factory's solver-bookkeeping fields
    (independent-molecule indexes, ATP masks, dependency matrix) are not part of
    the rate law and are supplied separately by the caller."""
    I, J, V, _ = assemble_stoichiometry(spec)
    rates, jacobian = compile_rates(spec)
    return {
        "stoich_matrix_I": I.tolist(),
        "stoich_matrix_J": J.tolist(),
        "stoich_matrix_V": V.tolist(),
        "rates_fwd": [r.rate_fwd for r in spec.reactions],
        "rates_rev": [r.rate_rev for r in spec.reactions],
        "symbolic_rates_srepr": matrix_to_srepr(rates),
        "symbolic_rates_jacobian_srepr": matrix_to_srepr(jacobian),
    }
