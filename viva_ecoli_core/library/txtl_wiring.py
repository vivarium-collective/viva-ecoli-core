"""Centralized TXTL wiring for ``ecoli_distilled`` (the ``with_txtl`` loop).

Single source of truth — like ``distilled_compare.metabolism_io`` — for the
per-process ``input_map`` / ``const_inputs`` / ``output_map`` of the four
transcription+translation processes, plus the composite-step + flush topology
that assembles them. Tasks 2-4 build their harnesses on ``txtl_io``.

Mirrors ``ecoli_baseline``'s topology exactly:

* ``transcript_initiation`` / ``polypeptide_initiation`` — plain ``Step``s
  (baseline runs them standalone in layer 4b, NOT partitioned); wired here as
  direct-propose proposers via :func:`~viva_ecoli_core.library.distilled_adapter.adapt_process`.
  Both are STOCHASTIC → seeded via ``_derive_process_seed``.
* ``transcript_elongation`` / ``polypeptide_elongation`` — ``PartitionedProcess``es
  (baseline's allocator_3 layer); wired as request→grant→evolve contended
  consumers via :func:`~viva_ecoli_core.library.distilled_adapter.adapt_partitioned_process`,
  driven in-composite by :class:`PartitionedConsumerLayer` (the step form of
  ``reconcile_partitioned_tick``). transcript_elongation draws NTPs; polypeptide
  draws amino acids — two separate contended bulk pools, each resolved by the
  reconcile apply.

Within-tick ORDER: initiation layer → elongation layer → unique flush (mirrors
baseline: RNAP/ribosome created, then advanced). The co-written unique stores
(RNA, active_RNAP, active_ribosome: initiation ADDs, elongation SETs/DELETEs)
accumulate across both layers and are applied by a single :class:`UniqueFlushStep`
AFTER both — merged set→add→delete (the Rung-2a deferral, now real in-composite).

effective_elongation_rate coupling (polypeptide_elongation → polypeptide_initiation)
is INTER-tick (tick N → N+1) via the persistent ``listeners`` store, NOT a
same-tick dependency.

Units convention (Rung 2a T3 leaf)
----------------------------------
``listeners.ribosome_data.effective_elongation_rate`` is carried as a pint
``Quantity[amino_acid/s]`` — exactly what ``polypeptide_elongation.evolve_state``
emits. The store's initial/default value is the plain float ``0.0``, which is the
sentinel ``polypeptide_initiation`` tests (``if eff_rate == 0``) to fall back to
the media-dependent rate on tick 0 before elongation has ever run. From tick 1 on
the stored value is a Quantity, so ``polypeptide_initiation``'s ``.to(aa/s)`` call
succeeds. The ``overwrite[quantity[float,amino_acid/s]]`` store type preserves the
Quantity across ticks (a 2+-tick run that does not crash on ``.to()`` proves it).

Baseline-sourced / frozen inputs (NOT derived from the running distilled state)
-------------------------------------------------------------------------------
* ``promoters``       FROZEN — read from the distilled unique store, but no
  TF-binding / ppGpp process is wired to rebind them, so ``bound_TF`` (a promoter
  attribute column) is frozen along with them.
* ``full_chromosome`` FROZEN — no replication / chromosome-structure process is
  wired, so the single full chromosome never changes (gates transcript_initiation on).
* ``bulk_total``      BASELINE-SOURCED — the full unpartitioned bulk at t=0
  (= bulk; only read under tRNA attenuation, which stays disabled).
* ``listeners.mass.{cell_mass,dry_mass}`` BASELINE-SOURCED — baseline ``MassDeriver``
  on the initial state, fed through the ``boundary`` store exactly as the
  metabolism deriver does; ``polypeptide_elongation`` needs them for amino-acid
  supply.
"""

from __future__ import annotations

import copy

from viva_ecoli_core.composites._distilled_state import UNIQUE_COMPARTMENT, unique_store_path
from viva_ecoli_core.composites._helpers import _make_instance, make_edge
from viva_ecoli_core.library.config_resolver import resolve_config
from viva_ecoli_core.library.distilled_adapter import (
    adapt_partitioned_process,
    adapt_process,
    port_name,
    reconcile_partitioned_tick,
)
from viva_ecoli_core.library.distilled_step import DistilledStep
from viva_ecoli_core.library.distilled_unique_flush import UniqueFlushStep
from viva_ecoli_core.library.schema_types import UNIQUE_TYPES

# Unique molecules the TXTL loop co-writes (initiation ADDs, elongation
# SETs/DELETEs). Flushed together, merged set→add→delete, after both layers.
TXTL_UNIQUE_MOLECULES = ("RNA", "active_RNAP", "active_ribosome")

# The leaves of ``rna_degradation_listener`` the rna_degradation consumer writes
# (names only; the store schema/types live in
# ``_distilled_state.RNA_TURNOVER_LISTENER_LEAVES``).
RNA_DEG_LISTENER_LEAVES = (
    "count_rna_degraded",
    "nucleotides_from_degradation",
    "count_RNA_degraded_per_cistron",
    "fraction_active_endoRNases",
    "diff_relative_first_order_decay",
    "fragment_bases_digested",
    # ``fract_endo_rrna_counts`` intentionally omitted — see
    # _distilled_state.RNA_TURNOVER_LISTENER_LEAVES (scalar-vs-array mismatch).
)

# Documented baseline-sourced / frozen inputs (see module docstring).
TXTL_BASELINE_SOURCED = (
    "promoters",                      # FROZEN: no TF-binding wired
    "full_chromosome",                # FROZEN: no replication wired
    "bound_TF",                       # FROZEN: a promoter attribute column
    "bulk_total",                     # = bulk at t=0 (attenuation disabled)
    "listeners.mass.cell_mass",       # baseline MassDeriver (via boundary)
    "listeners.mass.dry_mass",
)

# snapshot read-root (``input_map`` read[0]) → place-graph wire path.
_READ_ROOTS = {
    "environment": ("environment",),
    "unique": ("cell", UNIQUE_COMPARTMENT, "machinery"),
    "boundary": ("boundary",),
    "listeners": ("listeners",),
}

_EFF_RATE_PATH = ("listeners", "ribosome_data", "effective_elongation_rate")


# ---------------------------------------------------------------------------
# Per-process adapter wiring (the single source of truth).
# ---------------------------------------------------------------------------
def _transcript_initiation_io():
    imap = {
        ("environment", "media_id"): ("environment", "media_id"),
        ("RNAs",): ("unique", "RNA"),
        ("promoters",): ("unique", "promoter"),
        ("full_chromosomes",): ("unique", "full_chromosome"),
    }
    const: dict = {}
    omap = {
        ("RNAs",): unique_store_path("RNA"),
        ("active_RNAPs",): unique_store_path("active_RNAP"),
    }
    return imap, const, omap


def _polypeptide_initiation_io():
    imap = {
        ("environment", "media_id"): ("environment", "media_id"),
        _EFF_RATE_PATH: _EFF_RATE_PATH,
        ("active_ribosome",): ("unique", "active_ribosome"),
        ("RNA",): ("unique", "RNA"),
    }
    const: dict = {}
    omap = {("active_ribosome",): unique_store_path("active_ribosome")}
    return imap, const, omap


def _transcript_elongation_io(flat_bulk):
    imap = {
        ("environment", "media_id"): ("environment", "media_id"),
        ("RNAs",): ("unique", "RNA"),
        ("active_RNAPs",): ("unique", "active_RNAP"),
    }
    const = {("bulk_total",): flat_bulk.copy()}
    omap = {
        ("RNAs",): unique_store_path("RNA"),
        ("active_RNAPs",): unique_store_path("active_RNAP"),
    }
    return imap, const, omap


def _polypeptide_elongation_io(flat_bulk):
    imap = {
        ("environment", "media_id"): ("environment", "media_id"),
        ("listeners", "mass", "cell_mass"): ("boundary", "cell_mass"),
        ("listeners", "mass", "dry_mass"): ("boundary", "dry_mass"),
        ("active_ribosome",): ("unique", "active_ribosome"),
        ("boundary",): ("boundary",),
    }
    const = {("bulk_total",): flat_bulk.copy()}
    omap = {
        ("active_ribosome",): unique_store_path("active_ribosome"),
        _EFF_RATE_PATH: _EFF_RATE_PATH,
    }
    return imap, const, omap


def _rna_degradation_io():
    """``(input_map, const_inputs, output_map)`` for the rna_degradation consumer.

    ``RNAs`` ← the unique RNA store (the TXTL loop manages it); ``cell_mass`` ←
    ``boundary`` (baseline-sourced, as polypeptide_elongation reads it);
    ``active_ribosome`` is declared-but-unread and keeps its ``_default`` (left
    unmapped). Outputs: the unique RNA set/delete update (to the RNA store, applied
    by this consumer's OWN flush) plus the rna_degradation listener leaves.
    """
    imap = {
        ("listeners", "mass", "cell_mass"): ("boundary", "cell_mass"),
        ("RNAs",): ("unique", "RNA"),
    }
    const: dict = {}
    rd = lambda leaf: ("listeners", "rna_degradation_listener", leaf)  # noqa: E731
    omap = {("RNAs",): unique_store_path("RNA")}
    for leaf in RNA_DEG_LISTENER_LEAVES:
        omap[rd(leaf)] = rd(leaf)
    return imap, const, omap


def txtl_io(flat_bulk):
    """``{process_name: (input_map, const_inputs, output_map)}`` for the 4 TXTL
    processes. Single source of truth shared by the composite wiring and the
    Tasks 2-4 harnesses (mirrors ``metabolism_io`` / ``transcript_elongation_io``)."""
    return {
        "transcript_initiation": _transcript_initiation_io(),
        "polypeptide_initiation": _polypeptide_initiation_io(),
        "transcript_elongation": _transcript_elongation_io(flat_bulk),
        "polypeptide_elongation": _polypeptide_elongation_io(flat_bulk),
    }


# (process name) -> (bundle config key, importer)
def _txtl_class(name):
    if name == "transcript_initiation":
        from viva_ecoli_core.processes.transcript_initiation import TranscriptInitiation
        return "ecoli-transcript-initiation", TranscriptInitiation
    if name == "polypeptide_initiation":
        from viva_ecoli_core.processes.polypeptide_initiation import PolypeptideInitiation
        return "ecoli-polypeptide-initiation", PolypeptideInitiation
    if name == "transcript_elongation":
        from viva_ecoli_core.processes.transcript_elongation import TranscriptElongation
        return "ecoli-transcript-elongation", TranscriptElongation
    if name == "polypeptide_elongation":
        from viva_ecoli_core.processes.polypeptide_elongation import (
            SteadyStatePolypeptideElongation)
        return "ecoli-polypeptide-elongation", SteadyStatePolypeptideElongation
    raise KeyError(name)


def _make_txtl_process(name, bundle, core, seed):
    """Real process built exactly like ``ecoli_baseline`` (resolve_config +
    derived per-process seed + ``_make_instance``). Initiation processes are
    stochastic, so the derived seed makes each one reproducible."""
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    cfg_key, cls = _txtl_class(name)
    cfg = resolve_config(copy.deepcopy(bundle["configs"][cfg_key]))
    cfg["seed"] = _derive_process_seed(seed, cfg_key)
    return _make_instance(cls, cfg, core)


def _make_rna_degradation(bundle, core, seed):
    """Real ``RnaDegradation`` built exactly like ``ecoli_baseline`` (resolve_config
    + derived per-process seed). Stochastic → the derived seed makes it
    reproducible, matching baseline's ``ecoli-rna-degradation`` requester/evolver."""
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    from viva_ecoli_core.processes.rna_degradation import RnaDegradation
    cfg = resolve_config(copy.deepcopy(bundle["configs"]["ecoli-rna-degradation"]))
    cfg["seed"] = _derive_process_seed(seed, "ecoli-rna-degradation")
    return _make_instance(RnaDegradation, cfg, core)


# ---------------------------------------------------------------------------
# In-composite partitioned-consumer step.
# ---------------------------------------------------------------------------
class PartitionedConsumerLayer(DistilledStep):
    """Run request→grant→evolve across a set of ``PartitionedBulkAdapter``s in ONE
    composite step — the in-composite form of
    :func:`~viva_ecoli_core.library.distilled_adapter.reconcile_partitioned_tick`.

    Phase 0's single-layer reconcile_store apply handles only direct-propose
    proposers; the request→grant→evolve substrate (Rung 2a) coordinates MULTIPLE
    adapters across three phases, which a per-edge step cannot express. This step
    holds the contended adapters and runs all three phases in its ``propose``,
    emitting the merged result: per-class reconcile triples (each consumer's
    granted draws concatenated — they sum to ≤ the pool by construction, so the
    ordinary reconcile_store apply lands them in full) plus each consumer's
    unique-molecule updates and listener writes as-is.
    """

    def __init__(self, adapters, index):
        super().__init__(parameters={})
        self.adapters = list(adapters)
        self.index = index

    def inputs(self):
        ports = {port_name(k): "reconcile_store" for k in self.index.keys}
        for a in self.adapters:
            for read in a.input_map.values():
                ports.setdefault(read[0], "node")
        return ports

    def outputs(self):
        ports = {port_name(k): "reconcile_store" for k in self.index.keys}
        for a in self.adapters:
            for src, dst in a.output_map.items():
                ports[a._out_port(dst)] = a._out_type(src)
        return ports

    def edge_topology(self):
        """``{port: wire path}`` for :func:`make_edge` — bulk leaves, the non-bulk
        read roots, and every mapped unique/listener output."""
        topo = {port_name(k): ["cell", k[0], k[1]] for k in self.index.keys}
        for a in self.adapters:
            for read in a.input_map.values():
                topo.setdefault(read[0], list(_READ_ROOTS[read[0]]))
            for dst in a.output_map.values():
                topo[a._out_port(dst)] = list(dst)
        return topo

    def propose(self, snapshot):
        result = reconcile_partitioned_tick(self.adapters, snapshot, self.index)
        merged = {port_name(k): [] for k in self.index.keys}
        for prop in result["proposals"]:
            for port, val in prop.items():
                if port in merged:          # bulk reconcile triples: concatenate
                    merged[port].extend(val)
                else:                        # unique update dict / listener value
                    merged[port] = val
        return merged


def _bulk_adapter_topology(adapter, index):
    """``{port: wire path}`` for a direct-propose ``BulkAdapter`` edge."""
    topo = {port_name(k): ["cell", k[0], k[1]] for k in index.keys}
    for read in adapter.input_map.values():
        topo.setdefault(read[0], list(_READ_ROOTS[read[0]]))
    for dst in adapter.output_map.values():
        topo[adapter._out_port(dst)] = list(dst)
    return topo


def _unique_flush_edge(state, name, core, molecules):
    """Add a :class:`UniqueFlushStep` edge named ``name`` covering ``molecules``."""
    flush_stores, flush_topo = {}, {}
    for mol in molecules:
        path = unique_store_path(mol)
        port = "__".join(path)
        flush_stores[port] = UNIQUE_TYPES[mol]
        flush_topo[port] = list(path)
    flush = UniqueFlushStep(config={"stores": flush_stores}, core=core)
    state[name] = make_edge(flush, flush_topo)


def build_rna_degradation_layer(state, bundle, core, seed, index):
    """Add the SOLO rna_degradation consumer + its OWN flush and return the two
    ordered layer lists ``[['txtl_rna_degradation'], ['txtl_rna_deg_flush']]``.

    rna_degradation is a ``PartitionedProcess`` baseline allocates ALONE
    (``allocator_2``), between initiation and elongation. Mirror that exactly: its
    own :class:`PartitionedConsumerLayer` (request→grant→evolve, NOT sharing the
    elongation allocator) immediately followed by its OWN
    :class:`UniqueFlushStep` on the RNA store. The separate flush is correctness-
    critical: rna_degradation's ``evolve_state`` emits RNA deletions as POSITIONAL
    indices into the active rows of the RNA store it read (``np.where(...)``). Its
    own flush commits those set/delete updates to the store BEFORE elongation reads
    it, so elongation sees the post-degradation store (baseline order) and the
    positional indices are never aliased by initiation's ``add`` or elongation's
    ``set``/``delete`` being merged first in a shared flush.
    """
    imap, const, omap = _rna_degradation_io()
    proc = _make_rna_degradation(bundle, core, seed)
    adapter = adapt_partitioned_process(
        proc, index, input_map=imap, const_inputs=const, output_map=omap)
    step = PartitionedConsumerLayer([adapter], index)
    state["txtl_rna_degradation"] = make_edge(step, step.edge_topology())
    # OWN flush, SEPARATE from the elongation flush and placed BEFORE elongation.
    # It covers ALL co-written unique stores (not just RNA): the initiation layer
    # ran before rna_degradation and left RNA + active_RNAP (transcript_initiation)
    # and active_ribosome (polypeptide_initiation) ADDs pending in the shared
    # updaters. rna_degradation itself writes only RNA (set/delete). Flushing just
    # RNA here would commit initiation's RNA adds WITHOUT their matching active_RNAP
    # adds, breaking transcript_elongation's partial-RNA↔active-RNAP invariant.
    # Baseline's post-rna_degradation FLUSH is likewise a full unique flush, so this
    # commits initiation's balanced adds AND rna_degradation's RNA set/delete
    # together — before elongation reads the store (the correctness guarantee).
    _unique_flush_edge(state, "txtl_rna_deg_flush", core, TXTL_UNIQUE_MOLECULES)
    return [["txtl_rna_degradation"], ["txtl_rna_deg_flush"]]


def build_txtl_edges(state, bundle, core, seed, index, flat_bulk,
                     with_rna_turnover=False):
    """Add the TXTL edges to ``state`` and return the ordered layer lists.

    Without ``with_rna_turnover``: ``[init_layer, elong_layer, flush_layer]``.
    With it: ``[init_layer, rna_deg_layer, rna_deg_flush, elong_layer, flush_layer]``
    — the rna_degradation solo consumer + its own flush inserted AFTER initiation
    and BEFORE elongation (see :func:`build_rna_degradation_layer`), mirroring
    ``ecoli_baseline``'s ``allocator_2`` placement.

    ``state["boundary"]`` must already carry the baseline-sourced
    ``cell_mass`` / ``dry_mass`` (the caller sets them, as the metabolism edge
    does). Mirrors ``ecoli_baseline``: initiation (standalone proposers) →
    [rna_degradation + flush] → elongation (partitioned consumers) → unique flush.
    """
    io = txtl_io(flat_bulk)

    # --- initiation layer: standalone direct-propose proposers --------------
    init_names = []
    for name in ("transcript_initiation", "polypeptide_initiation"):
        imap, const, omap = io[name]
        proc = _make_txtl_process(name, bundle, core, seed)
        adapter = adapt_process(proc, index, input_map=imap,
                                const_inputs=const, output_map=omap)
        state[name] = make_edge(adapter, _bulk_adapter_topology(adapter, index))
        init_names.append(name)

    layers = [init_names]

    # --- rna_degradation: SOLO consumer + OWN flush, between init and elong --
    if with_rna_turnover:
        layers.extend(build_rna_degradation_layer(state, bundle, core, seed, index))

    # --- elongation layer: request→grant→evolve partitioned consumers -------
    elong_adapters = []
    for name in ("transcript_elongation", "polypeptide_elongation"):
        imap, const, omap = io[name]
        proc = _make_txtl_process(name, bundle, core, seed)
        elong_adapters.append(adapt_partitioned_process(
            proc, index, input_map=imap, const_inputs=const, output_map=omap))
    elong_step = PartitionedConsumerLayer(elong_adapters, index)
    state["txtl_elongation"] = make_edge(elong_step, elong_step.edge_topology())

    # --- flush layer: apply the merged set→add→delete across co-writers -----
    _unique_flush_edge(state, "txtl_flush", core, TXTL_UNIQUE_MOLECULES)

    layers.extend([["txtl_elongation"], ["txtl_flush"]])
    return layers
