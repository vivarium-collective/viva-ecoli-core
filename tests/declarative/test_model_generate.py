"""ParCa-generated model definition files (Increment 1).

The reconstruction (sim_data.process.equilibrium) is authoritative for the model's
*data* — species, stoichiometry, rate constants. model_generate builds a ModelSpec
from it (fused with a hand-authored template for the math/contract/features) and
serializes it back to the committed YAML, so the model file *adapts to ParCa's raw
inputs* instead of being hand-synced. A drift gate fails loud if the committed file
no longer equals what the reconstruction generates.

The serializer round-trip is bundle-free; the generator tests need a reconstruction
(bundle-gated, like the other paramdb tests).
"""
from __future__ import annotations

import os
import pickle
from pathlib import Path

import pytest

from viva_ecoli_core.declarative.model_spec import (
    ModelSpec, Reaction, Symbol, load_model_spec,
)


def test_write_load_roundtrip_is_identity(tmp_path):
    """write_model_file -> load_model_spec round-trips a spec unchanged — the
    serializer is the exact inverse of the loader."""
    from viva_ecoli_core.declarative.model_generate import write_model_file

    spec = ModelSpec(
        name="toy",
        kinetics="equilibrium_mass_action",
        symbols={"A[c]": Symbol("A[c]", "count", ""),
                 "B[c]": Symbol("B[c]", "count", ""),
                 "AB[c]": Symbol("AB[c]", "count", "")},
        species=["A[c]", "B[c]", "AB[c]"],
        parameters={},
        reactions=[Reaction(id="AB_RXN",
                            stoichiometry={"A[c]": -1, "B[c]": -1, "AB[c]": 1},
                            reactants={"A[c]": 1, "B[c]": 1},
                            products={"AB[c]": 1},
                            rate_fwd=1.0, rate_rev=9.3e-06)],
        contract={"math": ["dy/dt = S r(y)"], "assumptions": ["well-mixed"]},
    )
    path = tmp_path / "toy.yaml"
    write_model_file(spec, str(path))
    assert load_model_spec(str(path)) == spec


# --- generator (bundle-gated on a reconstruction) --------------------------

@pytest.fixture(scope="session")
def recon_equilibrium(legacy_cache_dir):
    """The reconstruction's equilibrium sub-object (ParCa output). The conftest
    v2ecoli->viva_ecoli_core unpickle shim lets the bundle load."""
    with open(legacy_cache_dir / "simData.cPickle", "rb") as fh:
        sim_data = pickle.load(fh)
    return sim_data.process.equilibrium


_MINIMAL_EQ_TEMPLATE = {"name": "equilibrium", "kinetics": "equilibrium_mass_action",
                        "contract": {}, "features": {}}


def test_generated_species_are_the_reconstruction_molecule_names(recon_equilibrium):
    from viva_ecoli_core.declarative.model_generate import generate_equilibrium_spec

    spec = generate_equilibrium_spec(recon_equilibrium, template=_MINIMAL_EQ_TEMPLATE)
    assert spec.species == [str(m) for m in recon_equilibrium.molecule_names]
    # one symbol per species, count-typed
    assert set(spec.symbols) == set(spec.species)
    assert all(sym.unit == "count" for sym in spec.symbols.values())


def test_generated_reactions_match_reconstruction_stoich_and_rates(recon_equilibrium):
    import numpy as np

    from viva_ecoli_core.declarative.model_generate import generate_equilibrium_spec

    spec = generate_equilibrium_spec(recon_equilibrium, template=_MINIMAL_EQ_TEMPLATE)
    S = np.asarray(recon_equilibrium._stoichMatrix)        # species x reactions
    species = [str(m) for m in recon_equilibrium.molecule_names]
    rxn_ids = [str(r) for r in recon_equilibrium.rxn_ids]
    fwd = np.asarray(recon_equilibrium.rates_fwd).tolist()
    rev = np.asarray(recon_equilibrium.rates_rev).tolist()

    assert [r.id for r in spec.reactions] == rxn_ids
    assert len(spec.reactions) == S.shape[1]
    for j, r in enumerate(spec.reactions):
        col = S[:, j]
        want_react = {species[i]: int(-col[i]) for i in np.nonzero(col < 0)[0]}
        want_prod = {species[i]: int(col[i]) for i in np.nonzero(col > 0)[0]}
        assert r.reactants == want_react
        assert r.products == want_prod
        assert r.rate_fwd == fwd[j]
        assert r.rate_rev == rev[j]


def _eq_ode_kwargs(eq):
    return dict(molecule_names=eq.molecule_names, rates_fwd=eq.rates_fwd,
                rates_rev=eq.rates_rev, integrate_dt_mask=eq.integrate_dt_mask,
                mets_to_rxn_fluxes=eq.mets_to_rxn_fluxes, Rp=eq.Rp, Pp=eq.Pp)


def test_generated_spec_leaves_param_db_byte_identical(recon_equilibrium):
    """Regenerating the model file is behavior-neutral: the equilibrium param-DB
    block from the generated spec is byte-identical to the one from the committed
    model file. (The guarantee that makes replacing the committed file safe.)"""
    import json

    from viva_ecoli_core.declarative.equilibrium_config import (
        default_equilibrium_model_path, equilibrium_ode_data,
    )
    from viva_ecoli_core.declarative.model_generate import generate_equilibrium_spec

    kw = _eq_ode_kwargs(recon_equilibrium)
    committed = equilibrium_ode_data(
        **kw, spec=load_model_spec(default_equilibrium_model_path()))
    generated = equilibrium_ode_data(
        **kw, spec=generate_equilibrium_spec(recon_equilibrium))
    assert json.dumps(committed, sort_keys=True) == json.dumps(generated, sort_keys=True)


def test_committed_equilibrium_yaml_is_the_generated_output(recon_equilibrium, tmp_path):
    """Drift gate: the committed equilibrium.yaml is byte-equal to what the
    reconstruction + template generate. A hand-edit to the data, or a
    reconstruction change, trips this — the model file is a generated artifact."""
    from viva_ecoli_core.declarative.equilibrium_config import default_equilibrium_model_path
    from viva_ecoli_core.declarative.model_generate import generate_equilibrium_model_file

    out = tmp_path / "equilibrium.yaml"
    generate_equilibrium_model_file(recon_equilibrium, str(out))
    committed = Path(default_equilibrium_model_path()).read_text()
    assert out.read_text() == committed


def test_generated_file_preserves_template_feature_annotations(recon_equilibrium, tmp_path):
    """The template's features (incl. human note keys) are spliced verbatim, not
    lost to the typed round-trip."""
    import yaml

    from viva_ecoli_core.declarative.model_generate import (
        generate_equilibrium_model_file, load_template,
    )

    out = tmp_path / "equilibrium.yaml"
    generate_equilibrium_model_file(recon_equilibrium, str(out))
    doc = yaml.safe_load(out.read_text())
    assert doc["features"] == load_template()["features"]


# --- TCS (same generator, synthetic ids, no features) ----------------------

@pytest.fixture(scope="session")
def recon_tcs(legacy_cache_dir):
    with open(legacy_cache_dir / "simData.cPickle", "rb") as fh:
        sim_data = pickle.load(fh)
    return sim_data.process.two_component_system


def test_generated_tcs_species_and_reactions_match_reconstruction(recon_tcs):
    import numpy as np

    from viva_ecoli_core.declarative.model_generate import generate_tcs_spec

    spec = generate_tcs_spec(recon_tcs)
    assert spec.species == [str(m) for m in recon_tcs.molecule_names]
    S = recon_tcs.stoich_matrix() if callable(recon_tcs.stoich_matrix) else recon_tcs.stoich_matrix
    S = np.asarray(S)
    assert [r.id for r in spec.reactions] == [f"tcs_rxn_{j}" for j in range(S.shape[1])]
    assert len(spec.reactions) == S.shape[1]


def test_generated_tcs_spec_leaves_param_db_byte_identical(recon_tcs):
    """Regenerating tcs.yaml is behavior-neutral: the TCS param-DB block from the
    generated spec is byte-identical to the one from the committed model file."""
    import json

    from viva_ecoli_core.declarative.tcs_config import default_tcs_model_path
    from viva_ecoli_core.declarative.model_generate import generate_tcs_spec, write_model_file

    t = recon_tcs
    kw = dict(molecule_names=t.molecule_names,
              independent_molecule_indexes=t.independent_molecule_indexes,
              atp_reaction_reactant_mask=t.atp_reaction_reactant_mask
              if hasattr(t, "atp_reaction_reactant_mask") else t.atpReactionReactantMask,
              independent_molecules_atp_index=t.independent_molecules_atp_index,
              dependency_matrix=t.dependency_matrix if hasattr(t, "dependency_matrix")
              else t.dependencyMatrix)
    import tempfile
    from viva_ecoli_core.declarative.tcs_config import tcs_ode_data

    def _norm(o):
        return o.item() if hasattr(o, "item") else str(o)

    committed = tcs_ode_data(**kw, model_path=default_tcs_model_path())
    with tempfile.NamedTemporaryFile("w", suffix=".yaml", delete=False) as fh:
        write_model_file(generate_tcs_spec(recon_tcs), fh.name)
        gen_path = fh.name
    generated = tcs_ode_data(**kw, model_path=gen_path)
    assert (json.dumps(committed, sort_keys=True, default=_norm)
            == json.dumps(generated, sort_keys=True, default=_norm))


def test_committed_tcs_yaml_is_the_generated_output(recon_tcs, tmp_path):
    """Drift gate: committed tcs.yaml is byte-equal to the generated output."""
    from viva_ecoli_core.declarative.tcs_config import default_tcs_model_path
    from viva_ecoli_core.declarative.model_generate import generate_tcs_model_file

    out = tmp_path / "tcs.yaml"
    generate_tcs_model_file(recon_tcs, str(out))
    assert out.read_text() == Path(default_tcs_model_path()).read_text()
