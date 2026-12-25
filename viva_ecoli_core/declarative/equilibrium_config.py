"""Make ``models/equilibrium.yaml`` the authoritative source of the equilibrium
rate law.

``equilibrium_ode_data`` compiles the model file into the ``_data`` block the
``equilibrium.ode_solver`` factory consumes -- stoichiometry, kf/kr constants and
the symbolic rates/Jacobian -- and splices the engine's derived solver bookkeeping
(``Rp``/``Pp``/``mets_to_rxn_fluxes``/``integrate_dt_mask``) back in from the
reconstruction. This flows the rate law ParCa -> materialize -> param DB -> sim,
instead of rebuilding it from imperative reconstruction code.

A fail-loud guard refuses a model whose species order does not match the
reconstruction's ``molecule_names`` (the bookkeeping is indexed by that order).

Scope: the BASE network. The tetracycline ``marR-tet`` feature (surfaced in the
model file's ``features`` block) is not compiled here; sim_data's existing
feature path is unchanged.
"""
from __future__ import annotations

from importlib.resources import files

import numpy as np

from viva_ecoli_core.declarative.compile import compile_rates, assemble_stoichiometry
from viva_ecoli_core.declarative.model_spec import load_model_spec
from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr


def default_equilibrium_model_path() -> str:
    """Path to the authoritative equilibrium model file, shipped as package data
    so it resolves in editable *and* wheel/git installs (``importlib.resources``)."""
    return str(files("viva_ecoli_core.declarative").joinpath("models", "equilibrium.yaml"))


def equilibrium_ode_data(
    molecule_names,
    rates_fwd,
    rates_rev,
    integrate_dt_mask,
    mets_to_rxn_fluxes,
    Rp,
    Pp,
    model_path: str | None = None,
    spec=None,
) -> dict:
    """Return the ``fluxesAndMoleculesToSS._data`` block.

    The model file owns the condition-invariant **rate law / structure** —
    stoichiometry and the ``kf``/``kr``-symbolic ``symbolic_rates`` (which carry no
    numeric rate constants). The **numeric rate constants** ``rates_fwd``/``rates_rev``
    are ParCa outputs and flow through from the reconstruction *unchanged* (not frozen
    in the model file), so a ParCa change reaches the simulation.

    A fail-loud guard refuses a species order that does not match the reconstruction's
    ``molecule_names``, and refuses a model file whose documented rate constants have
    drifted from ParCa (a stale ``equilibrium.yaml`` that must be regenerated)."""
    if spec is None:
        spec = load_model_spec(model_path or default_equilibrium_model_path())

    model_species = [str(s) for s in spec.species]
    recon_names = [str(m) for m in molecule_names]
    if model_species != recon_names:
        i = next((k for k, (a, b) in enumerate(zip(model_species, recon_names)) if a != b),
                 min(len(model_species), len(recon_names)))
        raise ValueError(
            f"equilibrium model file species order does not match the reconstruction's "
            f"molecule_names; refusing to mix model rate law with reconstruction "
            f"bookkeeping (first mismatch index {i}).")

    recon_fwd = np.asarray(rates_fwd).tolist()
    recon_rev = np.asarray(rates_rev).tolist()
    model_fwd = [r.rate_fwd for r in spec.reactions]
    model_rev = [r.rate_rev for r in spec.reactions]
    if model_fwd != recon_fwd or model_rev != recon_rev:
        raise ValueError(
            "equilibrium model file rate constants have drifted from the reconstruction "
            "(ParCa); equilibrium.yaml is stale and must be regenerated. The numeric "
            "constants are ParCa outputs and must flow from ParCa, not the frozen file.")

    rates, jac = compile_rates(spec)
    _, _, _, S = assemble_stoichiometry(spec)
    return {
        # rate-law structure, from the model file (float64 stoich byte-matches
        # the reconstruction's _stoichMatrix; srepr is kf/kr-symbolic, numeric-free)
        "stoich_matrix": S.astype(np.float64).tolist(),
        "symbolic_rates_srepr": matrix_to_srepr(rates),
        "symbolic_rates_jacobian_srepr": matrix_to_srepr(jac),
        # numeric rate constants: ParCa outputs, flowed through from the reconstruction
        "rates_fwd": recon_fwd,
        "rates_rev": recon_rev,
        # derived solver bookkeeping, from the reconstruction
        "integrate_dt_mask": np.asarray(integrate_dt_mask).tolist(),
        "mets_to_rxn_fluxes": np.asarray(mets_to_rxn_fluxes).tolist(),
        "Rp": np.asarray(Rp).tolist(),
        "Pp": np.asarray(Pp).tolist(),
        "molecule_names": list(recon_names),
    }
