"""Build a process-bigraph composite definition from the model manifest.

``build_pbg_definition`` is the "connect to executable modules" step: it takes the
compiled plan (which process, which module, which wiring) and emits a process-bigraph
composite definition — for each process a node naming its executable module as a
``local:`` address, its wiring (the topology port->store map), and its config
(the ParCa-materialized parameters, when a loader is given).

This is the declarative counterpart to the imperative ``ecoli_baseline`` builder for
the model-dynamics processes: it instantiates nothing and reproduces no execution
layering — it writes the model's module selection + connections out as a pbg
definition, faithful to the implementation modules and cross-checked against the
imperative builder's own registry.

Scope: covers the model-dynamics (process-kind) entries. Listener/infrastructure
nodes, the execution layering, and running the composite are later increments.
"""
from __future__ import annotations

from viva_ecoli_core.declarative.model_compiler import module_satisfies
from viva_ecoli_core.declarative.model_manifest import generate_manifest, impl_class_map


def _pbg_type(cls) -> str:
    import process_bigraph as pb

    return "process" if issubclass(cls, pb.Process) else "step"


def build_pbg_definition(manifest=None, loader=None) -> dict:
    """Compile the manifest into a process-bigraph composite definition.

    Returns ``{"model": ..., "nodes": {config_name: node}}`` where each
    process-kind node is ``{_type, address: "local:<Class>", wiring: <topology>,
    config: <get_config_by_name> | None, contract_appropriate: bool}``.
    Listener/infrastructure entries are passed through as ``kind``-typed stubs
    (no executable module resolved here).
    """
    manifest = manifest or generate_manifest()
    classes = impl_class_map()
    nodes: dict[str, dict] = {}
    for entry in manifest["processes"]:
        name = entry["param_db_config"]
        if entry["kind"] != "process":
            nodes[name] = {"_type": entry["kind"], "address": None,
                           "wiring": entry["topology"], "config": None}
            continue
        cls = classes[name]
        ok, reasons = module_satisfies(
            cls,
            ports=set((entry.get("topology") or {}).keys()),
            declarative=bool(entry["model_file"]),
        )
        nodes[name] = {
            "_type": _pbg_type(cls),
            "address": f"local:{cls.__qualname__}",
            "wiring": {k: list(v) for k, v in dict(cls.topology).items()},
            "config": loader.get_config_by_name(name) if loader is not None else None,
            "contract_appropriate": ok,
            "notes": reasons,
        }
    return {"model": manifest["model"], "nodes": nodes}
