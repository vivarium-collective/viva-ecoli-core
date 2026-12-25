"""Make ``model/tcs.yaml`` the authoritative source of the TCS rate law.

``tcs_ode_data`` compiles the model file into the ``_data`` block the
``two_component_system.ode_solver`` factory consumes, splicing the engine's
solver-bookkeeping fields (independent-molecule indexes, ATP masks, dependency
matrix) back in from the reconstruction. A fail-loud guard refuses to mix a
model file whose species order does not match the reconstruction's molecule
order, since the bookkeeping fields are indexed by that order.
"""
from __future__ import annotations

from importlib.resources import files

from viva_ecoli_core.declarative.compile import to_factory_config
from viva_ecoli_core.declarative.contract import conservation_discharged
from viva_ecoli_core.declarative.model_spec import load_model_spec


def default_tcs_model_path() -> str:
    """Path to the authoritative TCS model file, shipped as package data so it
    resolves in editable *and* wheel/git installs (``importlib.resources``)."""
    return str(files("viva_ecoli_core.declarative").joinpath("models", "tcs.yaml"))


def tcs_ode_data(
    molecule_names,
    independent_molecule_indexes,
    atp_reaction_reactant_mask,
    independent_molecules_atp_index,
    dependency_matrix,
    model_path: str | None = None,
) -> dict:
    """Return the ``moleculesToNextTimeStep._data`` block, with the rate law
    sourced from the model file and the solver bookkeeping carried through."""
    path = model_path or default_tcs_model_path()
    spec = load_model_spec(path)

    model_species = [str(s) for s in spec.species]
    recon_names = [str(m) for m in molecule_names]
    if model_species != recon_names:
        raise ValueError(
            f"TCS model file species order does not match the reconstruction's "
            f"molecule_names; refusing to mix model rate law with reconstruction "
            f"bookkeeping (first mismatch index "
            f"{next((i for i, (a, b) in enumerate(zip(model_species, recon_names)) if a != b), len(model_species))})."
        )
    if not conservation_discharged(spec):
        raise ValueError(
            f"TCS model file {path!r} does not conserve mass per moiety (M @ S != 0)")

    data = to_factory_config(spec)  # the 6 rate-law fields
    data.update({
        "independent_molecule_indexes": list(independent_molecule_indexes),
        "atp_reaction_reactant_mask": list(atp_reaction_reactant_mask),
        "independent_molecules_atp_index": int(independent_molecules_atp_index),
        "dependency_matrix": [list(row) for row in dependency_matrix],
    })
    return data
