"""build_pbg_definition — compile the manifest into a process-bigraph composite
definition: for each process, a node naming its executable module (``local:`` address),
its wiring (topology), and its config. The "connect to executable modules" step.

Bundle-free except the config-fill test (which needs a loaded param DB).
"""
from __future__ import annotations

import pytest

from viva_ecoli_core.declarative.model_builder import build_pbg_definition
from viva_ecoli_core.declarative.model_manifest import generate_manifest, impl_class_map


def test_every_process_becomes_a_resolvable_pbg_node():
    """Each model-dynamics process compiles to a node whose local: address resolves
    to the registered implementation class and whose type is step/process."""
    defn = build_pbg_definition()
    classes = impl_class_map()
    procs = {n: v for n, v in defn["nodes"].items()
             if v["_type"] in ("step", "process")}
    assert len(procs) == 15
    for name, node in procs.items():
        assert node["address"].startswith("local:")
        cls = node["address"].split(":", 1)[1]
        assert cls == classes[name].__qualname__


def test_node_wiring_is_the_implementation_topology():
    """A node's wiring is exactly the implementation module's declared topology —
    the same port->store map the imperative composite wires."""
    defn = build_pbg_definition()
    classes = impl_class_map()
    for name, node in defn["nodes"].items():
        if node["_type"] not in ("step", "process"):
            continue
        expected = {k: list(v) for k, v in dict(classes[name].topology).items()}
        assert node["wiring"] == expected


def test_partitioned_processes_match_the_imperative_builder():
    """Cross-check against the imperative ecoli_baseline builder: the processes it
    registers in PARTITIONED_PROCESSES compile to the same implementation classes."""
    from viva_ecoli_core.composites._helpers import PARTITIONED_PROCESSES

    defn = build_pbg_definition()
    for name, cls in PARTITIONED_PROCESSES.items():
        assert defn["nodes"][name]["address"] == f"local:{cls.__qualname__}"


def test_config_is_filled_from_the_param_db(legacy_cache_dir):
    """With a loader, each process node carries its get_config_by_name config —
    the ParCa-materialized parameters, connected from the same provenance the
    manifest records."""
    from viva_ecoli_core.library.sim_data import LoadSimData

    loader = LoadSimData(sim_data_path=str(legacy_cache_dir / "simData.cPickle"))
    defn = build_pbg_definition(loader=loader)
    for name, node in defn["nodes"].items():
        if node["_type"] in ("step", "process"):
            assert node["config"], f"{name} config not filled"


def test_without_loader_config_is_null():
    defn = build_pbg_definition()
    for node in defn["nodes"].values():
        assert node["config"] is None
