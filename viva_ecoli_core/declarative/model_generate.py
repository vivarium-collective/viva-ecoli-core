"""Generate a declarative model file from the ParCa reconstruction.

Increment 1 of the ParCa -> param-DB-direct program (see
docs/design/2026-12-25-parca-to-paramdb-direct-and-generated-model-files.md).

The reconstruction (``sim_data.process.equilibrium`` / ``.two_component_system``)
is authoritative for the model's *data* — species, stoichiometry, numeric rate
constants. This module builds a :class:`ModelSpec` from that data, fused with a
hand-authored **template** that owns the parts ParCa cannot derive (the model
name, the kinetics tag, the ``contract`` method statement, and optional
``features`` such as the tetracycline augmentation), and serializes it back to the
committed YAML. ``write_model_file`` is the exact inverse of
``model_spec.load_model_spec``.

So the model file *adapts to ParCa's raw inputs*: regenerate it and the species /
stoichiometry / rates track the reconstruction; a drift gate fails loud if the
committed file no longer equals what the reconstruction generates.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml

from viva_ecoli_core.declarative.model_spec import (
    ModelSpec, Reaction, Symbol, _parse_feature,
)

# Emission order mirrors the committed model files (and reads top-down: identity,
# then legend, then state, then dynamics, then the method statement).
_KEY_ORDER = ("name", "kinetics", "symbols", "species", "parameters",
              "reactions", "features", "contract")


def _reaction_to_dict(r: Reaction) -> dict:
    if r.is_mass_action:
        return {"id": r.id, "reactants": dict(r.reactants or {}),
                "products": dict(r.products or {}),
                "rate_fwd": r.rate_fwd, "rate_rev": r.rate_rev}
    return {"id": r.id, "stoichiometry": dict(r.stoichiometry), "rate": r.rate}


def _spec_to_dict(spec: ModelSpec) -> dict:
    doc = {
        "name": spec.name,
        "kinetics": spec.kinetics,
        "symbols": {s.name: {"unit": s.unit, "description": s.description}
                    for s in spec.symbols.values()},
        "species": list(spec.species),
        "parameters": dict(spec.parameters),
        "reactions": [_reaction_to_dict(r) for r in spec.reactions],
    }
    if spec.features:
        doc["features"] = {
            name: {"description": f.description, "reference": f.reference,
                   "adds_species": list(f.adds_species),
                   "reactions": [_reaction_to_dict(r) for r in f.reactions]}
            for name, f in spec.features.items()
        }
    if spec.contract:
        doc["contract"] = spec.contract
    return {k: doc[k] for k in _KEY_ORDER if k in doc}


GENERATED_BANNER = (
    "# GENERATED from the ParCa reconstruction + the model template by\n"
    "# viva_ecoli_core.declarative.model_generate -- do not hand-edit.\n"
    "# species / symbols / reactions track the reconstruction; name / kinetics /\n"
    "# contract / features come from the template. Edit the template (method or\n"
    "# features) or ParCa (data), then regenerate. Drift from the reconstruction\n"
    "# fails tests/declarative/test_model_generate.py.\n"
)


def write_model_file(spec: ModelSpec, path: str, *, header: str = GENERATED_BANNER) -> None:
    """Serialize ``spec`` to ``path`` as a model file ``load_model_spec`` reads
    back unchanged, under a generated-file banner (``#`` comments the loader ignores)."""
    with open(path, "w") as fh:
        if header:
            fh.write(header)
        yaml.safe_dump(_spec_to_dict(spec), fh, sort_keys=False,
                       default_flow_style=False, width=1000, allow_unicode=True)


# --- generate a spec from the ParCa reconstruction -------------------------

def _models_dir() -> Path:
    return Path(__file__).parent / "models"


def default_equilibrium_template_path() -> Path:
    return _models_dir() / "equilibrium.template.yaml"


def default_tcs_template_path() -> Path:
    return _models_dir() / "tcs.template.yaml"


def load_template(path=None) -> dict:
    """The hand-authored template (name/kinetics/contract/features) for a model.
    Defaults to the equilibrium template."""
    path = path or default_equilibrium_template_path()
    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def load_tcs_template() -> dict:
    return load_template(default_tcs_template_path())



def _net_stoichiometry(reactants: dict, products: dict) -> dict:
    """Net stoichiometry (products consumed-from-reactants), matching
    model_spec._parse_mass_action so a generated reaction equals a loaded one."""
    stoich: dict[str, int] = {}
    for name, c in reactants.items():
        stoich[name] = stoich.get(name, 0) - c
    for name, c in products.items():
        stoich[name] = stoich.get(name, 0) + c
    return {k: v for k, v in stoich.items() if v != 0}


def _template_features(template: dict, base_species: list[str]) -> dict:
    """Parse the template's optional features (mass-action over base + adds_species)."""
    return {
        name: _parse_feature("<template>", name, fraw, set(base_species))
        for name, fraw in (template.get("features") or {}).items()
    }


def _mass_action_reactions(species, S, rxn_ids, fwd, rev) -> list[Reaction]:
    """One mass-action Reaction per stoichiometry column: reactants = negative
    entries, products = positive entries; ids and rate constants supplied."""
    reactions = []
    for j, rid in enumerate(rxn_ids):
        col = S[:, j]
        reactants = {species[i]: int(round(-col[i])) for i in np.nonzero(col < 0)[0]}
        products = {species[i]: int(round(col[i])) for i in np.nonzero(col > 0)[0]}
        reactions.append(Reaction(
            id=rid, stoichiometry=_net_stoichiometry(reactants, products),
            reactants=reactants, products=products,
            rate_fwd=float(fwd[j]), rate_rev=float(rev[j])))
    return reactions


def _symbols_for(species, template) -> dict:
    """Legend for each species: unit + human description from the template's
    (optional, partial) ``symbols`` legend, defaulting to count / empty. The
    species *set and order* come from the reconstruction; the descriptions are
    human annotation the template owns."""
    legend = template.get("symbols") or {}
    out = {}
    for s in species:
        e = legend.get(s) or {}
        out[s] = Symbol(name=s, unit=str(e.get("unit", "count")),
                        description=str(e.get("description", "")))
    return out


def _generate_spec(recon, template, *, default_name, default_kinetics,
                   stoich, rxn_ids, with_features) -> ModelSpec:
    species = [str(m) for m in recon.molecule_names]
    symbols = _symbols_for(species, template)
    fwd = np.asarray(recon.rates_fwd, dtype=float).tolist()
    rev = np.asarray(recon.rates_rev, dtype=float).tolist()
    reactions = _mass_action_reactions(species, np.asarray(stoich), rxn_ids, fwd, rev)
    return ModelSpec(
        name=str(template.get("name", default_name)),
        kinetics=str(template.get("kinetics", default_kinetics)),
        symbols=symbols, species=species, parameters={},
        reactions=reactions,
        contract=template.get("contract") or {},
        features=_template_features(template, species) if with_features else {},
    )


def generate_equilibrium_spec(recon, *, template: dict | None = None) -> ModelSpec:
    """Build the equilibrium ModelSpec from the reconstruction
    (``sim_data.process.equilibrium``) and a hand-authored template.

    Data (ParCa): ``species`` = ``molecule_names``; one mass-action reaction per
    ``_stoichMatrix`` column (reactants = negative entries, products = positive),
    ids from ``rxn_ids``, ``rate_fwd``/``rate_rev`` from ``rates_fwd``/``rates_rev``.
    Template (human): ``name``, ``kinetics``, ``contract``, ``features``.
    """
    template = load_template() if template is None else template
    return _generate_spec(
        recon, template, default_name="equilibrium",
        default_kinetics="equilibrium_mass_action",
        stoich=recon._stoichMatrix, rxn_ids=[str(r) for r in recon.rxn_ids],
        with_features=True)


def generate_tcs_spec(recon, *, template: dict | None = None) -> ModelSpec:
    """Build the two-component-system ModelSpec from the reconstruction
    (``sim_data.process.two_component_system``) and a template.

    Like equilibrium, but reaction ids are synthetic (``tcs_rxn_<j>`` — the
    reconstruction's ``rxn_ids`` are long reaction names the model file does not
    use) and there are no features.
    """
    template = load_tcs_template() if template is None else template
    S = recon.stoich_matrix() if callable(recon.stoich_matrix) else recon.stoich_matrix
    S = np.asarray(S)
    rxn_ids = [f"tcs_rxn_{j}" for j in range(S.shape[1])]
    return _generate_spec(
        recon, template, default_name="two_component_system",
        default_kinetics="mass_action", stoich=S, rxn_ids=rxn_ids,
        with_features=False)


def _write_generated_file(spec: ModelSpec, template: dict, out_path: str) -> None:
    """Write a generated model file: the spec's data core, under the banner, with
    the template's ``features`` block spliced **verbatim** (preserving human
    annotations such as per-reaction ``note`` keys the typed round-trip drops).
    """
    doc = _spec_to_dict(spec)
    if template.get("features"):
        doc["features"] = template["features"]        # verbatim, not round-tripped
    doc = {k: doc[k] for k in _KEY_ORDER if k in doc}
    with open(out_path, "w") as fh:
        fh.write(GENERATED_BANNER)
        yaml.safe_dump(doc, fh, sort_keys=False, default_flow_style=False,
                       width=1000, allow_unicode=True)


def generate_equilibrium_model_file(recon, out_path: str, *, template_path=None) -> None:
    """Generate and write the committed equilibrium model file from the
    reconstruction + the equilibrium template."""
    template = load_template(template_path or default_equilibrium_template_path())
    _write_generated_file(generate_equilibrium_spec(recon, template=template),
                          template, out_path)


def generate_tcs_model_file(recon, out_path: str, *, template_path=None) -> None:
    """Generate and write the committed two-component-system model file from the
    reconstruction + the TCS template."""
    template = load_template(template_path or default_tcs_template_path())
    _write_generated_file(generate_tcs_spec(recon, template=template),
                          template, out_path)
