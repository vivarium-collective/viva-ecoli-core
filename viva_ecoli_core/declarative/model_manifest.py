"""Model manifest — the baseline model written out as a declarative inventory.

The per-process rate-law model files (``models/tcs.yaml``, ``models/equilibrium.yaml``)
are the *leaves* of the declarative model; this manifest is the *trunk*: the full
set of param-DB configs that ParCa materializes, each tied to the provenance
builder that produces it and to its declarative model file where one exists.

It is **generated**, not hand-maintained — the backbone is
``core._CACHE_CONFIG_NAMES`` (the exact param-DB materialize surface) and the
config -> builder provenance is read straight from ``LoadSimData.get_config_by_name``.
A validated commit (``models/ecoli_baseline.manifest.yaml``) is checked against the
generator in CI, so it can never silently drift from the code.

This realizes the reproducibility goal: the model's structure and provenance are
readable in one file, independent of the imperative composite builder — the first
step toward a manifest a different engine could compile.
"""
from __future__ import annotations

import ast
import importlib
import inspect
import pkgutil
import textwrap
from pathlib import Path

# config name -> model file, relative to the viva_ecoli_core package root.
# Only the processes whose rate law is stated declaratively appear here.
_MODEL_FILES = {
    "ecoli-two-component-system": "declarative/models/tcs.yaml",
    "ecoli-equilibrium": "declarative/models/equilibrium.yaml",
}

# Packages scanned for implementation modules (a Process/Step with a ``name``).
_IMPL_PACKAGES = (
    "viva_ecoli_core.processes",
    "viva_ecoli_core.steps",
    "viva_ecoli_core.composites",
)

# config names that are observation (listeners) or partitioning/environment
# infrastructure rather than model dynamics.
_INFRASTRUCTURE = {"allocator", "media_update", "exchange_data"}


def _classify(name: str) -> str:
    if "listener" in name or name == "unique_molecule_counts":
        return "listener"
    if name in _INFRASTRUCTURE:
        return "infrastructure"
    return "process"


def impl_class_map() -> dict[str, type]:
    """``name -> implementation class`` for every Process/Step that declares a
    ``name``, scanning the implementation packages. On a name collision between a
    base class and its subclass (both declaring the same ``name``), the
    **most-derived** class wins — the composite wires the concrete subclass (e.g.
    ``SteadyStatePolypeptideElongation`` over ``BasePolypeptideElongation``)."""
    import process_bigraph as pb

    classes: dict[str, type] = {}
    for pkgname in _IMPL_PACKAGES:
        try:
            pkg = importlib.import_module(pkgname)
        except Exception:
            continue
        for modinfo in pkgutil.iter_modules(pkg.__path__):
            if modinfo.ispkg:
                continue
            try:
                mod = importlib.import_module(f"{pkgname}.{modinfo.name}")
            except Exception:
                continue
            for _, obj in vars(mod).items():
                if not (inspect.isclass(obj) and obj.__module__ == mod.__name__):
                    continue
                if obj in (pb.Process, pb.Step) or not issubclass(obj, (pb.Process, pb.Step)):
                    continue
                pname = getattr(obj, "name", None)
                if not pname:
                    continue
                prev = classes.get(pname)
                # most-derived wins; a first sighting always registers
                if prev is None or issubclass(obj, prev):
                    classes[pname] = obj
    return classes


def _address_of(cls) -> str:
    return f"{cls.__module__.split('.')[-1]}.{cls.__qualname__}"


def _process_registry() -> dict[str, dict]:
    """``{name: {address, topology, contract}}`` from each implementation class's
    own ``name`` / ``topology`` / ``contract`` attributes — faithful and bundle-free
    (no sim_data, no composite)."""
    reg: dict[str, dict] = {}
    for pname, obj in impl_class_map().items():
        topo = getattr(obj, "topology", None)
        reg[pname] = {
            "address": _address_of(obj),
            "topology": {k: list(v) for k, v in dict(topo).items()} if topo else None,
            "contract": bool(getattr(obj, "contract", None)),
        }
    return reg


def default_manifest_path() -> Path:
    """Path to the committed, generated manifest YAML."""
    return Path(__file__).parent / "models" / "ecoli_baseline.manifest.yaml"


def _dispatch_mapping() -> dict[str, str]:
    """Extract ``{config_name: builder_method_name}`` from the live
    ``LoadSimData.get_config_by_name`` dispatch, by parsing its source.

    Faithful and bundle-free: no sim_data instance is built, and the mapping
    tracks the code automatically because it is read from the dispatch dict
    literal (``"ecoli-equilibrium": self.get_equilibrium_config``).
    """
    from viva_ecoli_core.library.sim_data import LoadSimData

    src = textwrap.dedent(inspect.getsource(LoadSimData.get_config_by_name))
    tree = ast.parse(src)
    mapping: dict[str, str] = {}
    for node in ast.walk(tree):
        # find:  name_config_mapping = { "<name>": self.<method>, ... }
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "name_config_mapping"
            for t in node.targets
        ):
            if isinstance(node.value, ast.Dict):
                for key, val in zip(node.value.keys, node.value.values):
                    if (
                        isinstance(key, ast.Constant)
                        and isinstance(val, ast.Attribute)
                        and isinstance(val.value, ast.Name)
                        and val.value.id == "self"
                    ):
                        mapping[key.value] = val.attr
    if not mapping:
        raise RuntimeError(
            "could not extract name_config_mapping from "
            "LoadSimData.get_config_by_name — the dispatch shape changed"
        )
    return mapping


_CONTROL_NODES = {"emitter", "global_clock", "mark_d_period", "division"}


def _classify_node(node: str, cache_names) -> tuple[str, str | None]:
    """Classify an execution-graph node into (role, param_db_config).

    role ∈ {process, requester, evolver, allocator, unique_update, listener,
    control}. param_db_config is the materialize key the node draws from, or None
    for pure scaffolding (allocators, unique_updates, control)."""
    if node.endswith("_requester"):
        base = node[: -len("_requester")]
        return "requester", base if base in cache_names else None
    if node.endswith("_evolver"):
        base = node[: -len("_evolver")]
        return "evolver", base if base in cache_names else None
    if node.startswith("allocator"):
        return "allocator", None
    if node.startswith("unique_update"):
        return "unique_update", None
    if node in _CONTROL_NODES:
        return "control", None
    if "listener" in node or node == "counts_deriver":
        return "listener", node if node in cache_names else None
    return "process", node if node in cache_names else None


def generate_execution() -> dict:
    """The full execution graph, generated from the composite's own
    ``build_execution_layers(DEFAULT_FEATURES)`` — the ordered node list with each
    node's role and the param-DB config it draws from. This captures the runtime
    structure (partitioning splits, allocators, unique-update flushes, listeners,
    control nodes) that the per-process inventory does not."""
    from viva_ecoli_core import core
    from viva_ecoli_core.composites.ecoli_baseline import (
        DEFAULT_FEATURES, FLOW_ORDER, _step_registry,
    )

    cache_names = set(core._CACHE_CONFIG_NAMES)
    # the imperative builder's own step_id -> runtime class table (the ground truth
    # for which module each execution node instantiates; requester/evolver nodes
    # resolve to the generic partition wrappers).
    registry = {sid: cls for sid, (cls, _kind) in _step_registry().items()}
    order = []
    for node in FLOW_ORDER:
        role, cfg = _classify_node(node, cache_names)
        cls = registry.get(node)
        address = _address_of(cls) if cls is not None else None
        order.append({"node": node, "role": role,
                      "param_db_config": cfg, "address": address})
    return {"features": list(DEFAULT_FEATURES), "order": order}


def generate_manifest() -> dict:
    """Build the baseline model manifest from the live registry.

    The process list is exactly ``core._CACHE_CONFIG_NAMES`` (the param-DB
    materialize surface), in that order, each annotated with its provenance
    builder and declarative model file.
    """
    from viva_ecoli_core import core

    dispatch = _dispatch_mapping()
    registry = _process_registry()
    processes = []
    for name in core._CACHE_CONFIG_NAMES:
        impl = registry.get(name, {})
        processes.append(
            {
                "param_db_config": name,
                "kind": _classify(name),
                "address": impl.get("address"),
                "builder": dispatch.get(name),
                "model_file": _MODEL_FILES.get(name),
                "contract": impl.get("contract", False),
                "topology": impl.get("topology"),
            }
        )
    return {
        "model": "ecoli_baseline",
        "description": (
            "The baseline E. coli whole-cell model, written out as its param-DB "
            "provenance surface. Each entry is a config that ParCa materializes "
            "into the param DB and the sim consumes, tied to the implementation "
            "module (address) that executes it, its port->store wiring (topology), "
            "and — for declarative processes — the model file stating its rate law."
        ),
        "provenance": (
            "ParCa -> materialize (core._CACHE_CONFIG_NAMES) -> "
            "LoadSimData.get_config_by_name -> param DB -> sim"
        ),
        "processes": processes,
        "execution": generate_execution(),
    }
