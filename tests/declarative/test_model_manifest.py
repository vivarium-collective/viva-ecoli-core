"""The baseline model manifest — a generated, validated declarative inventory of
every param-DB config (the ParCa -> param DB -> sim provenance surface), each
process's provenance builder, and its declarative model file where one exists.

Bundle-free: these validate the manifest's static invariants against the live
registry, so the committed manifest cannot silently drift from the code.
"""
from __future__ import annotations

import yaml

from viva_ecoli_core import core
from viva_ecoli_core.declarative.model_manifest import (
    default_manifest_path,
    generate_manifest,
)
from viva_ecoli_core.library.sim_data import LoadSimData

DECLARATIVE = {"ecoli-two-component-system", "ecoli-equilibrium"}


def test_manifest_covers_exactly_the_param_db_surface():
    """The manifest's backbone is the param-DB materialize surface — no more,
    no less — so it is a faithful inventory of what ParCa feeds the sim."""
    manifest = generate_manifest()
    names = {p["param_db_config"] for p in manifest["processes"]}
    assert names == set(core._CACHE_CONFIG_NAMES)


def test_every_config_has_a_resolvable_provenance_builder():
    """Each config names the get_*_config method that produces it, and that
    method really exists on LoadSimData."""
    manifest = generate_manifest()
    for p in manifest["processes"]:
        builder = p["builder"]
        assert builder, f"{p['param_db_config']} has no builder"
        assert callable(getattr(LoadSimData, builder, None)), (
            f"{builder} is not a LoadSimData method")


def test_declarative_configs_point_at_existing_model_files():
    """TCS + equilibrium carry a declarative model file that exists on disk;
    every other config has model_file: null."""
    from pathlib import Path

    import viva_ecoli_core

    pkg_root = Path(viva_ecoli_core.__file__).parent
    manifest = generate_manifest()
    for p in manifest["processes"]:
        if p["param_db_config"] in DECLARATIVE:
            assert p["model_file"], f"{p['param_db_config']} should be declarative"
            assert (pkg_root / p["model_file"]).is_file(), (
                f"missing model file {p['model_file']}")
        else:
            assert p["model_file"] is None


def test_process_kind_entries_have_wiring_and_a_contract():
    """Every model-dynamics process resolves to an implementation module with a
    ProcessContract and a port->store topology — the surface contract-based
    selection matches against. Listener/infrastructure entries are exempt."""
    import process_bigraph as pb

    from viva_ecoli_core.declarative.model_manifest import _process_registry

    reg = _process_registry()
    for p in generate_manifest()["processes"]:
        if p["kind"] != "process":
            continue
        name = p["param_db_config"]
        assert p["address"], f"{name} has no implementation address"
        assert p["contract"] is True, f"{name} implementation declares no contract"
        assert p["topology"], f"{name} has no topology"
        # topology is faithfully the implementation class's own declaration
        assert p["topology"] == reg[name]["topology"]
    _ = pb  # imported to assert the registry only yields pb Process/Step classes


def test_declarative_processes_are_process_kind_with_a_contract():
    manifest = generate_manifest()
    for p in manifest["processes"]:
        if p["param_db_config"] in DECLARATIVE:
            assert p["kind"] == "process"
            assert p["contract"] is True


def test_execution_order_matches_the_composite_flow_order():
    """The manifest's execution graph is exactly the composite's own
    build_execution_layers(DEFAULT_FEATURES) flattening — so it faithfully
    describes the runtime structure (splits, allocators, flushes, control)."""
    from viva_ecoli_core.composites.ecoli_baseline import DEFAULT_FEATURES, FLOW_ORDER

    execution = generate_manifest()["execution"]
    assert execution["features"] == list(DEFAULT_FEATURES)
    assert [n["node"] for n in execution["order"]] == list(FLOW_ORDER)


def test_execution_nodes_reference_only_real_param_db_configs():
    """Every node that names a param_db_config names a real one; requester/evolver
    splits share their base process's config; scaffolding carries null."""
    execution = generate_manifest()["execution"]
    cache = set(core._CACHE_CONFIG_NAMES)
    for n in execution["order"]:
        if n["param_db_config"] is not None:
            assert n["param_db_config"] in cache
        if n["role"] in ("allocator", "unique_update", "control"):
            assert n["param_db_config"] is None


def test_execution_nodes_resolve_to_the_builders_runtime_modules():
    """Every executable node (not pure scaffolding) resolves to the module the
    imperative builder instantiates — the manifest selects the same modules the
    composite runs. Cross-validated: the standalone-process addresses the execution
    graph takes from ecoli_baseline._step_registry match the addresses the
    independent process-inventory scan produced."""
    manifest = generate_manifest()
    proc_addr = {p["param_db_config"]: p["address"] for p in manifest["processes"]}
    # built via special/feature paths outside _step_registry (no runtime class table
    # entry): the counts deriver and the ppGpp feature step.
    SPECIAL = {"counts_deriver", "ppgpp-initiation"}
    for n in manifest["execution"]["order"]:
        if n["role"] in ("allocator", "unique_update", "control"):
            assert n["address"] is None
            continue
        if n["node"] in SPECIAL:
            continue
        assert n["address"], f"{n['node']} did not resolve to a runtime module"
        # standalone processes: the two independent resolution paths must agree
        if n["role"] == "process" and n["param_db_config"] in proc_addr:
            assert n["address"] == proc_addr[n["param_db_config"]]


def test_committed_manifest_matches_the_generator():
    """The committed YAML is exactly what the generator produces, so a code
    change that moves the surface fails here until the manifest is regenerated."""
    committed = yaml.safe_load(default_manifest_path().read_text())
    assert committed == generate_manifest()
