"""Biological place-graph state builder for the distilled ecoli composite.

``build_distilled_state`` reuses the ParCa cache bundle's initial state (the
same ``initial_state`` ecoli_baseline deep-copies) and re-shapes it as
``cell/<compartment>/<class>`` per-class stores. No biology is recomputed.
"""

import copy

import numpy as np

from viva_ecoli_core.library.class_stores import BulkIndex, partition_bulk
from viva_ecoli_core.library.molecule_classes import classify_bulk_molecules

# Resolved on demand via resolve_upstream_sim_data_path (I3): viva_ecoli_core no
# longer writes simData.cPickle, and build_distilled_state needs a hydrated
# sim_data object (classify_bulk_molecules / calculate_cell_mass / cell_density),
# which the param DB does not store. None -> resolve upstream.
DEFAULT_SIM_DATA_PATH = None
# Compartment that carries the whole (unsplit) unique/chromosome stores.
UNIQUE_COMPARTMENT = "cytoplasm"


def load_sim_data(path: "str | None" = None):
    from viva_ecoli_core.library.sim_data import (
        LoadSimData, resolve_upstream_sim_data_path,
    )
    if path is None:
        path = resolve_upstream_sim_data_path(require=True)
    return LoadSimData(sim_data_path=path).sim_data


def _mass_fields(bulk, unique, sim_data) -> dict:
    """cell/dry mass (fg), volume (fL) from the baseline mass calculation."""
    from viva_ecoli_core.library.initial_conditions import calculate_cell_mass
    from viva_ecoli_core.library.unit_bridge import unum_to_pint
    cell_mass = float(calculate_cell_mass(bulk, unique, sim_data).to("fg").magnitude)
    water = float(np.dot(bulk["count"], bulk["water_submass"])) \
        if "water_submass" in bulk.dtype.names else 0.0
    density = unum_to_pint(sim_data.constants.cell_density).to("fg/fL").magnitude
    return {
        "cell_mass": cell_mass,
        "dry_mass": cell_mass - water,
        "volume": cell_mass / float(density),
        # No surface-area model exists in the baseline initial state.
        "surface_area": 0.0,  # TODO: placeholder; no baseline surface-area model
    }


def build_distilled_state(bundle, seed, *, sim_data=None,
                          sim_data_path: "str | None" = None,
                          ) -> tuple[dict, BulkIndex]:
    """Return ``(state, index)``.

    state = {cell: {<compartment>: {<class>: structured ndarray, ...,
                                    'machinery': {<molecule>: unique structured array}}},
             environment, boundary{cell_mass,dry_mass,volume,surface_area,
             external}, clock{global_time,timestep}}
    """
    init = copy.deepcopy(bundle["initial_state"])
    if sim_data is None:
        sim_data = load_sim_data(sim_data_path)
    bulk = init["bulk"]
    classification = classify_bulk_molecules(sim_data)
    stores, index = partition_bulk(bulk, classification)

    cell: dict = {}
    for (compartment, cls), arr in stores.items():
        cell.setdefault(compartment, {})[cls] = arr
    # One store per unique molecule (records + every attribute column kept).
    cell.setdefault(UNIQUE_COMPARTMENT, {})["machinery"] = dict(init["unique"])

    boundary = _mass_fields(bulk, init["unique"], sim_data)
    boundary["external"] = init.get("boundary", {}).get("external", {})
    state = {
        "cell": cell,
        "environment": init.get("environment", {}),
        "boundary": boundary,
        "listeners": listeners_state(),
        "clock": {"global_time": 0.0, "timestep": 1.0},
    }
    return state, index


# Listener leaves (path under ``listeners``) -> (schema type, initial value).
# Ordinary persistent last-write-wins values (overwrite[...], NOT reconcile_store):
# a value written on tick N stays in the store and is read back on tick N+1.
# Mirrors baseline's ``listeners/<namespace>/<leaf>`` nesting and leaf types.
LISTENER_LEAVES = {
    ("ribosome_data", "effective_elongation_rate"):
        ("overwrite[quantity[float,amino_acid/s]]", 0.0),
}


# Added to the listeners subtree only when ``with_homeostasis=True`` (keeps the
# default composite byte-identical). Same shape as LISTENER_LEAVES.
HOMEOSTASIS_LISTENER_LEAVES = {
    ("equilibrium_listener", "reaction_rates"):
        ("overwrite[array[float[1/s]]]", [0.0] * 39),
    ("rna_maturation_listener", "total_maturation_events"):
        ("overwrite[integer]", 0),
    ("rna_maturation_listener", "total_degraded_ntps"):
        ("overwrite[integer]", 0),
    ("rna_maturation_listener", "unprocessed_rnas_consumed"):
        ("overwrite[array[integer]]", [0] * 49),
    ("rna_maturation_listener", "mature_rnas_generated"):
        ("overwrite[array[integer]]", [0] * 99),
    ("rna_maturation_listener", "maturation_enzyme_counts"):
        ("overwrite[array[integer]]", [0, 0, 0]),
}


# Added to the listeners subtree only when ``with_rna_turnover=True`` (keeps the
# default / txtl-only composite byte-identical). Types mirror
# ``RnaDegradation.outputs()['listeners']['rna_degradation_listener']`` exactly so
# the adapter's output-port type matches the store leaf. Same shape as above.
RNA_TURNOVER_LISTENER_LEAVES = {
    ("rna_degradation_listener", "count_rna_degraded"):
        ("overwrite[array[integer]]", []),
    ("rna_degradation_listener", "nucleotides_from_degradation"):
        ("overwrite[integer[nt]]", 0),
    ("rna_degradation_listener", "count_RNA_degraded_per_cistron"):
        ("overwrite[array[integer]]", []),
    ("rna_degradation_listener", "fraction_active_endoRNases"):
        ("overwrite[float]", 0.0),
    ("rna_degradation_listener", "diff_relative_first_order_decay"):
        ("overwrite[float]", 0.0),
    ("rna_degradation_listener", "fragment_bases_digested"):
        ("overwrite[integer[nt]]", 0),
}
# ``fract_endo_rrna_counts`` is deliberately NOT routed: ``RnaDegradation.outputs()``
# declares it ``array[float]`` but ``calculate_request`` writes a SCALAR, an
# inconsistency in the upstream process. Typing the store ``array`` conflicts with
# the scalar write; typing it ``float`` conflicts with the adapter's port type
# (taken from the process's declared ``array[float]``) — "cannot resolve types".
# It is a minor diagnostic; leaving it unmapped drops it cleanly.


# Added only when ``with_regulation=True``. Types mirror
# ``TfBinding.outputs()['listeners']['rna_synth_prob']`` for the 4 per-TF leaves a
# study scores (the heavy n_bound_TF_per_TU matrix is deliberately not routed).
# Sized by n_TF at build time -> see ``regulation_listener_leaves``.
def regulation_listener_leaves(n_tf: int) -> dict:
    return {
        ("rna_synth_prob", "p_promoter_bound"):
            (f"overwrite[array[{n_tf},float]]", [0.0] * n_tf),
        ("rna_synth_prob", "n_promoter_bound"):
            (f"overwrite[array[{n_tf},integer]]", [0] * n_tf),
        ("rna_synth_prob", "n_actual_bound"):
            (f"overwrite[array[{n_tf},integer]]", [0] * n_tf),
        ("rna_synth_prob", "n_available_promoters"):
            (f"overwrite[array[{n_tf},integer]]", [0] * n_tf),
    }


# Added only when ``with_replication=True``. Types mirror
# ``ChromosomeReplication.outputs()['listeners']['replication_data']``.
REPLICATION_LISTENER_LEAVES = {
    ("replication_data", "critical_initiation_mass"):
        ("overwrite[float[fg]]", 0.0),
    ("replication_data", "critical_mass_per_oriC"):
        ("overwrite[float]", 0.0),
}


def replication_listener_leaves() -> dict:
    return dict(REPLICATION_LISTENER_LEAVES)


def listeners_state(leaves=None) -> dict:
    """Nested ``{namespace: {leaf: initial}}`` for the listeners subtree."""
    tree: dict = {}
    for path, (_t, init) in (leaves or LISTENER_LEAVES).items():
        node = tree
        for k in path[:-1]:
            node = node.setdefault(k, {})
        node[path[-1]] = init
    return tree


def listeners_schema(leaves=None) -> dict:
    tree: dict = {}
    for path, (typ, _i) in (leaves or LISTENER_LEAVES).items():
        node = tree
        for k in path[:-1]:
            node = node.setdefault(k, {})
        node[path[-1]] = {"_type": typ, "_default": _i}
    return tree


def listener_path(*leaf) -> tuple:
    """Place-graph path of a listener leaf, e.g. ``listener_path('ribosome_data','effective_elongation_rate')``."""
    return ("listeners",) + tuple(leaf)


def unique_store(state: dict, molecule: str):
    """Resolve a unique molecule's store (structured array) by name."""
    return state["cell"][UNIQUE_COMPARTMENT]["machinery"][molecule]


def unique_store_path(molecule: str) -> tuple:
    """Place-graph path of a unique molecule's store."""
    return ("cell", UNIQUE_COMPARTMENT, "machinery", molecule)


def _unique_schema(molecule: str) -> dict:
    # Named biological types resolve to unique_array[...] (schema_types).
    from viva_ecoli_core.library.schema_types import UNIQUE_TYPES
    return {"_type": UNIQUE_TYPES[molecule]}


def distilled_schema(state: dict) -> dict:
    """Schema tree mirroring ``state``: bulk leaves are ``reconcile_store``;
    each machinery molecule is its own ``unique_array``-typed store."""
    def leaf(cls, val):
        if cls == "machinery":
            return {m: _unique_schema(m) for m in val}
        return {"_type": "reconcile_store"}
    return {"cell": {
        comp: {cls: leaf(cls, classes[cls]) for cls in classes}
        for comp, classes in state["cell"].items()},
        "listeners": listeners_schema()}
