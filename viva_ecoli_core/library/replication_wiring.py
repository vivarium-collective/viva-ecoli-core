"""Centralized chromosome-replication wiring for ``ecoli_distilled``
(``with_replication``).

``ChromosomeReplication`` is a plain ``Step`` in baseline (NOT partitioned), so it
is wired as a direct-propose proposer via ``adapt_process`` and sees the FULL
start-of-tick snapshot (dNTPs and replisome subunits are read, not requested).
``update`` = ``_prepare`` + ``_evolve`` and ``_prepare`` sets instance state
``_evolve`` needs, so the real ``update`` is always called.

Four unique stores are written (ADD / SET / DELETE):

* ``oriC``              SET domain_index; ADD new origins.
* ``active_replisome``  ADD (2/oriC), SET coordinates+massDiff_DNA, DELETE terminated.
* ``chromosome_domain`` ADD (2/oriC), SET child_domains; never deletes.
* ``full_chromosome``   SET domain_index; ADD new with division_time (D-period).

Placement: INITIATION layer (baseline L5, alongside transcript_initiation /
polypeptide_initiation; no flush inside the layer) followed by ONE
:class:`UniqueFlushStep` over the four stores (merged set -> add -> delete).

Non-bulk inputs:
* ``listeners.mass.cell_mass`` <- ``boundary.cell_mass`` (FROZEN at t=0 in this
  rung; initiation therefore only fires if the t=0 mass already clears the gate).
* ``environment.media_id`` <- ``environment.media_id`` (initial state carries
  ``'minimal'``; the process default ``''`` would KeyError in
  ``nutrientToDoublingTime``).
"""

from __future__ import annotations

import copy

from viva_ecoli_core.composites._distilled_state import UNIQUE_COMPARTMENT, unique_store_path
from viva_ecoli_core.composites._helpers import _make_instance, make_edge
from viva_ecoli_core.library.config_resolver import resolve_config
from viva_ecoli_core.library.distilled_adapter import adapt_process, port_name
from viva_ecoli_core.library.distilled_unique_flush import UniqueFlushStep
from viva_ecoli_core.library.schema_types import UNIQUE_TYPES

REPLICATION_NAME = "chromosome_replication"
REPLICATION_FLUSH_NAME = "replication_flush"
_CFG_KEY = "ecoli-chromosome-replication"

# (process port name, singular unique molecule)
REPLICATION_UNIQUE_PORTS = (
    ("oriCs", "oriC"),
    ("active_replisomes", "active_replisome"),
    ("chromosome_domains", "chromosome_domain"),
    ("full_chromosomes", "full_chromosome"),
)
REPLICATION_UNIQUE_MOLECULES = tuple(m for _p, m in REPLICATION_UNIQUE_PORTS)
REPLICATION_DATA_LEAVES = ("critical_initiation_mass", "critical_mass_per_oriC")

_READ_ROOTS = {"boundary": ("boundary",), "listeners": ("listeners",),
               "environment": ("environment",),
               "unique": ("cell", UNIQUE_COMPARTMENT, "machinery")}


def replication_io():
    """``(input_map, const_inputs, output_map)`` — single source."""
    imap = {
        ("listeners", "mass", "cell_mass"): ("boundary", "cell_mass"),
        ("environment", "media_id"): ("environment", "media_id"),
    }
    imap.update({(p,): ("unique", m) for p, m in REPLICATION_UNIQUE_PORTS})
    omap = {(p,): unique_store_path(m) for p, m in REPLICATION_UNIQUE_PORTS}
    for leaf in REPLICATION_DATA_LEAVES:
        path = ("listeners", "replication_data", leaf)
        omap[path] = path
    return imap, {}, omap


def make_replication_process(bundle, core, seed):
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    from viva_ecoli_core.processes.chromosome_replication import ChromosomeReplication
    cfg = resolve_config(copy.deepcopy(bundle["configs"][_CFG_KEY]))
    cfg["seed"] = _derive_process_seed(seed, _CFG_KEY)
    return _make_instance(ChromosomeReplication, cfg, core)


def replication_flush_edge(state, name, core):
    stores, topo = {}, {}
    for mol in REPLICATION_UNIQUE_MOLECULES:
        path = unique_store_path(mol)
        port = "__".join(path)
        stores[port] = UNIQUE_TYPES[mol]
        topo[port] = list(path)
    state[name] = make_edge(UniqueFlushStep(config={"stores": stores}, core=core), topo)


def build_replication_edges(state, bundle, core, seed, index):
    """Add the replication edge + its flush to ``state``.

    Returns ``(init_layer_member, flush_layer)``: append the first to the txtl
    initiation layer; insert the second (``[flush]``) right after that layer.
    """
    imap, const, omap = replication_io()
    proc = make_replication_process(bundle, core, seed)
    adapter = adapt_process(proc, index, input_map=imap, const_inputs=const,
                            output_map=omap)
    topo = {port_name(k): ["cell", k[0], k[1]] for k in index.keys}
    for read in adapter.input_map.values():
        topo.setdefault(read[0], list(_READ_ROOTS[read[0]]))
    for dst in adapter.output_map.values():
        topo[adapter._out_port(dst)] = list(dst)
    state[REPLICATION_NAME] = make_edge(adapter, topo)
    replication_flush_edge(state, REPLICATION_FLUSH_NAME, core)
    return REPLICATION_NAME, [REPLICATION_FLUSH_NAME]


# --------------------------------------------------------------------------
# chromosome_structure (Rung 3b Task 3)
# --------------------------------------------------------------------------
#
# ``ChromosomeStructure`` is a plain ``Step`` (direct-propose via ``adapt_process``).
# It reads 10 unique stores and WRITES six: it DELETEs (positionally, via
# ``np.where`` over the active rows it read) from ``active_RNAP`` / ``RNA`` /
# ``active_ribosome`` -- the txtl-managed stores -- and DELETE+ADDs
# ``promoter`` / ``gene`` / ``DnaA_box`` (fork-doubling). Positional deletes are
# only valid against the exact store state they were computed on, so structure
# gets its OWN :class:`UniqueFlushStep` placed AFTER elongation's flush (mirrors
# rna_degradation's solo flush): it reads committed post-elongation state and
# commits its deletes before anything else touches those stores.
#
# ``chromosomal_segments`` is declared but never read/written -> left unmapped.
# The collision listeners (``rnap_data.n_total_collisions`` ...) are written by
# ``update`` but NOT declared in ``outputs()``, so the adapter cannot route them
# (output_map is validated against declared outputs); only the unique stores are.

STRUCTURE_NAME = "chromosome_structure"
STRUCTURE_FLUSH_NAME = "structure_flush"
_STRUCTURE_CFG_KEY = "ecoli-chromosome-structure"

# (process port name, singular unique molecule): reads
STRUCTURE_READ_PORTS = (
    ("active_replisomes", "active_replisome"),
    ("chromosome_domains", "chromosome_domain"),
    ("active_RNAPs", "active_RNAP"),
    ("oriCs", "oriC"),
    ("full_chromosomes", "full_chromosome"),
    ("RNAs", "RNA"),
    ("active_ribosome", "active_ribosome"),
    ("promoters", "promoter"),
    ("genes", "gene"),
    ("DnaA_boxes", "DnaA_box"),
)
# writes (the only stores structure changes)
STRUCTURE_WRITE_PORTS = (
    ("active_RNAPs", "active_RNAP"),
    ("RNAs", "RNA"),
    ("active_ribosome", "active_ribosome"),
    ("promoters", "promoter"),
    ("genes", "gene"),
    ("DnaA_boxes", "DnaA_box"),
)
STRUCTURE_FLUSH_MOLECULES = ("promoter", "gene", "DnaA_box",
                             "RNA", "active_RNAP", "active_ribosome")
# Declared with NO ``_default`` but never read by ``update``: must be fed.
RNAP_BOUND_RIBOSOMES = ("listeners", "rnap_data", "active_rnap_n_bound_ribosomes")


def structure_io():
    """``(input_map, const_inputs, output_map)`` for chromosome_structure."""
    import numpy as np
    imap = {(p,): ("unique", m) for p, m in STRUCTURE_READ_PORTS}
    const = {RNAP_BOUND_RIBOSOMES: np.zeros(0, dtype=int)}
    omap = {(p,): unique_store_path(m) for p, m in STRUCTURE_WRITE_PORTS}
    return imap, const, omap


def make_structure_process(bundle, core, seed):
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    from viva_ecoli_core.processes.chromosome_structure import ChromosomeStructure
    cfg = resolve_config(copy.deepcopy(bundle["configs"][_STRUCTURE_CFG_KEY]))
    cfg["seed"] = _derive_process_seed(seed, _STRUCTURE_CFG_KEY)
    return _make_instance(ChromosomeStructure, cfg, core)


def build_structure_edges(state, bundle, core, seed, index):
    """Add the chromosome_structure edge + its OWN solo flush to ``state``.

    Returns the two ordered layers ``[[structure], [structure_flush]]`` to be
    placed AFTER elongation's flush and BEFORE metabolism.
    """
    imap, const, omap = structure_io()
    proc = make_structure_process(bundle, core, seed)
    adapter = adapt_process(proc, index, input_map=imap, const_inputs=const,
                            output_map=omap)
    topo = {port_name(k): ["cell", k[0], k[1]] for k in index.keys}
    for read in adapter.input_map.values():
        topo.setdefault(read[0], list(_READ_ROOTS[read[0]]))
    for dst in adapter.output_map.values():
        topo[adapter._out_port(dst)] = list(dst)
    state[STRUCTURE_NAME] = make_edge(adapter, topo)
    stores, ftopo = {}, {}
    for mol in STRUCTURE_FLUSH_MOLECULES:
        path = unique_store_path(mol)
        port = "__".join(path)
        stores[port] = UNIQUE_TYPES[mol]
        ftopo[port] = list(path)
    state[STRUCTURE_FLUSH_NAME] = make_edge(
        UniqueFlushStep(config={"stores": stores}, core=core), ftopo)
    return [[STRUCTURE_NAME], [STRUCTURE_FLUSH_NAME]]
