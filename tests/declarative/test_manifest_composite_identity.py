"""Capstone: the manifest IS the composite ecoli_baseline builds and runs.

The other manifest tests validate the description against the imperative builder's
static tables (``_step_registry``, ``FLOW_ORDER``, the class topologies) without
building anything. This one closes the loop end-to-end: it builds the real
``ecoli_baseline`` composite from a param-DB bundle and asserts the live composite's
node graph is exactly what ``generate_manifest()["execution"]`` describes — same
nodes, same order, bound to the same modules.

Bundle-gated. It needs a bundle whose stored fingerprint matches THIS tree (so
``build_composite`` passes its provenance check), which the live reference bundles
do not — regenerate one from this tree and point ``VIVA_ECOLI_NATIVE_CACHE`` at it:

    # from a hydrated raw sim_data (ParCa output is upstream of the declarative
    # layer, so it is reused; save_sim_input re-materializes the param DB from
    # this tree and writes a fresh fingerprint):
    from viva_ecoli_core.core import save_sim_input
    save_sim_input(sim_data, bundle_dir="out/cache_manifest", seed=0)
    # then:  VIVA_ECOLI_NATIVE_CACHE=out/cache_manifest pytest …

Without the env var (e.g. CI) the test skips, like the other bundle-gated tests.
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

NATIVE_CACHE_ENV = "VIVA_ECOLI_NATIVE_CACHE"

# The single-cell build injects shape/division scaffolding (ShapeStep) that is not
# part of build_execution_layers — so it is in the live composite but, correctly,
# not in the execution-layer manifest.
_SINGLE_CELL_EXTRAS = {"shape_step"}


@pytest.fixture(scope="session")
def native_cache_dir():
    raw = os.environ.get(NATIVE_CACHE_ENV)
    p = Path(raw) if raw else None
    if p is None or not (p / "simData.cPickle").exists():
        pytest.skip(
            f"no fingerprint-matching bundle: set {NATIVE_CACHE_ENV} to a param-DB "
            f"bundle regenerated from this tree (save_sim_input / "
            f"viva-ecoli-core-parca); looked at {p}"
        )
    return p


def _built_agent_nodes(cache_dir) -> list[tuple[str, object]]:
    """(name, address) for every process/step node of the built single cell, in
    build order. A node is an agents/0 child dict carrying an 'address'; a data
    store is not."""
    from viva_ecoli_core import build_composite

    composite = build_composite("ecoli_baseline", cache_dir=str(cache_dir))
    state = composite.state if hasattr(composite, "state") else composite
    agent = state["agents"]["0"]
    return [(k, v["address"]) for k, v in agent.items()
            if isinstance(v, dict) and "address" in v]


def test_manifest_execution_graph_is_the_built_composite(native_cache_dir):
    """The live composite's node graph, in build order, is exactly the manifest's
    execution graph (minus the single-cell shape scaffolding)."""
    from viva_ecoli_core.declarative.model_manifest import generate_manifest

    built_order = [name for name, _ in _built_agent_nodes(native_cache_dir)
                   if name not in _SINGLE_CELL_EXTRAS]
    manifest_order = [n["node"]
                      for n in generate_manifest()["execution"]["order"]]
    assert built_order == manifest_order


def test_built_nodes_bind_the_modules_the_manifest_selected(native_cache_dir):
    """Each node the composite instantiates binds the module the manifest recorded:
    the built address ends with the manifest's module.Class address. Scaffolding
    nodes the manifest left unresolved (null address) are not checked."""
    from viva_ecoli_core.declarative.model_manifest import generate_manifest

    built = dict(_built_agent_nodes(native_cache_dir))
    for node in generate_manifest()["execution"]["order"]:
        if node["address"] is None:
            continue
        built_addr = built.get(node["node"])
        assert isinstance(built_addr, str) and built_addr.endswith(node["address"]), (
            f"{node['node']}: composite binds {built_addr!r}, "
            f"manifest selected {node['address']!r}"
        )
