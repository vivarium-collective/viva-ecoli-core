"""Per-process fidelity harness: distilled pipeline vs baseline's per-process path.

Phase 0 ships a 2-process cell (complexation + protein_degradation), so full-cell
growth/mass parity against the 17-process baseline is not meaningful. Fidelity is
checked per process instead:

* baseline path  = the process's own ``update`` on the flat ``bulk`` array (that
  IS baseline's per-process computation; baseline's partition/allocate wrappers
  only scale requests, which is the identity when pools are abundant). Deltas are
  applied to the flat array each tick.
* distilled path = adapter -> DistilledStep ``propose`` triples -> the real
  ``reconcile_store`` ``apply`` on the per-class stores.

The contended comparison (``contended_divergence``) compares distilled's
flat-proportional reconcile against a priority-ordered sequential STAND-IN for
baseline's allocator; baseline's real priority-tiered+stochastic allocator is NOT
run here -- that comparison is arch-01, which needs the full cell.

Both start from the same matched initial state and use identically seeded fresh
process instances, so uncontended deltas must be bit-identical.
"""

import copy

import numpy as np

# (process name, bundle config key, base RNG seed; the per-run seed is base + seed)
SHIPPED = (
    ("complexation", "ecoli-complexation", 7),
    ("protein_degradation", "ecoli-protein-degradation", 3),
)


def _make_proc(name, cfg_key, bundle, core, seed):
    from viva_ecoli_core.processes.complexation import Complexation
    from viva_ecoli_core.processes.protein_degradation import ProteinDegradation
    cls = {"complexation": Complexation, "protein_degradation": ProteinDegradation}[name]
    cfg = dict(bundle["configs"][cfg_key])
    cfg["seed"] = seed
    return cls(parameters=cfg, core=core)


def matched_initial_state(bundle, seed=0, abundant=1000):
    """Matched flat bulk + per-class stores (+``abundant`` on complexation inputs
    so the already-complexed cached state gives the process work to do)."""
    from viva_ecoli_core.composites._distilled_state import build_distilled_state, load_sim_data
    from viva_ecoli_core.library.schema import bulk_name_to_idx
    flat = bundle["initial_state"]["bulk"].copy()
    state, index = build_distilled_state(bundle, seed=seed, sim_data=load_sim_data())
    mol = bulk_name_to_idx(bundle["configs"]["ecoli-complexation"]["molecule_names"],
                           flat["id"])
    flat["count"][mol] += abundant
    for g in mol:
        k = index.keys[index.store_of[g]]
        state["cell"][k[0]][k[1]]["count"][index.local_idx[g]] += abundant
    stores = {k: state["cell"][k[0]][k[1]] for k in index.keys}
    return flat, stores, index


def _flat_delta(out, n):
    d = np.zeros(n, dtype=np.int64)
    for idx, v in out.get("bulk", []):
        np.add.at(d, np.asarray(idx), np.asarray(v))
    return d


def _distilled_delta(adapter, stores, index):
    """One distilled tick: propose -> reconcile_store apply. Returns flat delta."""
    from viva_ecoli_core.library.class_stores import gather
    from viva_ecoli_core.library.distilled_adapter import port_name
    from viva_ecoli_core.types.reconcile_store import ReconcileStore, apply
    before = gather(stores, index).astype(np.int64)
    out = adapter.update({port_name(k): stores[k] for k in index.keys})
    for k in index.keys:
        triples = out[port_name(k)]
        if triples:
            stores[k] = apply(ReconcileStore(), stores[k], triples, [])[0]
    return gather(stores, index).astype(np.int64) - before


def compare_distilled_to_baseline(seed, n_steps, cache_dir="out/cache") -> dict:
    """Run each shipped reused process through both paths for ``n_steps`` ticks.

    Returns ``{"meta": {"seed", "n_steps"}, "processes": {process: {
    "max_abs_divergence": int, "n_molecules_diverged": int,
    "per_step_max_abs": [int,...], "n_touched": int,
    "diverged_molecules": {flat_idx: max_abs}}}}``. Iterate ``result["processes"]``
    (``meta`` is kept out of the process-keyed dict). Zero divergence is expected
    (uncontended).
    """
    from viva_ecoli_core.core import build_core, load_cache_bundle
    from viva_ecoli_core.library.distilled_adapter import adapt_bulk_process
    bundle = load_cache_bundle(cache_dir)
    core = build_core()
    result = {"meta": {"seed": seed, "n_steps": n_steps}, "processes": {}}
    for name, cfg_key, psd in SHIPPED:
        flat, stores, index = matched_initial_state(bundle, seed=seed)
        base = _make_proc(name, cfg_key, bundle, core, psd + seed)
        adapter = adapt_bulk_process(_make_proc(name, cfg_key, bundle, core, psd + seed), index)
        n = len(flat)
        per_step, worst, touched = [], np.zeros(n, dtype=np.int64), np.zeros(n, bool)
        for _ in range(n_steps):
            bd = _flat_delta(base.update({"bulk": flat, "timestep": 1}, interval=1), n)
            flat["count"] += bd
            dd = _distilled_delta(adapter, stores, index)
            diff = np.abs(bd - dd)
            worst = np.maximum(worst, diff)
            touched |= (bd != 0)
            per_step.append(int(diff.max()))
        bad = np.flatnonzero(worst)
        result["processes"][name] = {
            "max_abs_divergence": int(worst.max()),
            "n_molecules_diverged": int(len(bad)),
            "per_step_max_abs": per_step,
            "n_touched": int(touched.sum()),
            "diverged_molecules": {int(i): int(worst[i]) for i in bad},
        }
    return result


def contended_divergence(seed=0, cache_dir="out/cache", scarce=50) -> dict:
    """Compare ``allocate_draws`` against a priority-ordered sequential STAND-IN.

    What this exercises: the allocator FUNCTION ``allocate_draws`` called directly
    with weights (1.0, 1.0) on the two shipped processes' proposed draws against a
    scarce pool. It does NOT run the full ``reconcile_store.apply`` /
    DistilledStep pipeline (running-composite contention is proven separately by
    tests/test_distilled_composite.py::test_two_real_processes_contend_for_shared_pool).

    The reference is complexation-first, then protein_degradation, each capped at
    what remains. It is a STAND-IN: baseline's real priority-tiered+stochastic
    allocator is NOT run here (that is arch-01, needing the full cell).
    ``allocate_draws`` is deterministic (no RNG). Returns per-shared-molecule
    grants plus max divergence in counts and as a fraction of the pool."""
    from viva_ecoli_core.core import build_core, load_cache_bundle
    from viva_ecoli_core.library.schema import bulk_name_to_idx
    from viva_ecoli_core.types.reconcile_store import allocate_draws
    bundle = load_cache_bundle(cache_dir)
    core = build_core()
    flat = bundle["initial_state"]["bulk"].copy()
    mol = bulk_name_to_idx(bundle["configs"]["ecoli-complexation"]["molecule_names"], flat["id"])
    flat["count"][mol] += 1000  # give complexation work; pools are shrunk below
    deltas = {}
    for name, cfg_key, psd in SHIPPED:
        p = _make_proc(name, cfg_key, bundle, core, psd + seed)
        deltas[name] = _flat_delta(p.update({"bulk": flat, "timestep": 1}, interval=1),
                                   len(flat))
    cx, pd = deltas["complexation"], deltas["protein_degradation"]
    shared = np.flatnonzero((cx < 0) & (pd < 0))
    rows = []
    for g in shared:
        pool = min(scarce, int(-cx[g] - pd[g]) - 1)
        if pool <= 0:
            continue
        d_cx, d_pd = int(-cx[g]), int(-pd[g])
        got = allocate_draws(pool, [(-d_cx, 1.0), (-d_pd, 1.0)])
        ref_cx = min(d_cx, pool)
        ref = [ref_cx, min(d_pd, pool - ref_cx)]
        rows.append({"idx": int(g), "pool": pool, "demand": [d_cx, d_pd],
                     "distilled": got, "priority_ref": ref,
                     "max_abs": max(abs(got[0] - ref[0]), abs(got[1] - ref[1])),
                     "frac_of_pool": max(abs(got[0] - ref[0]), abs(got[1] - ref[1])) / pool})
    return {"n_contended": len(rows), "rows": rows,
            "max_frac_of_pool": max((r["frac_of_pool"] for r in rows), default=0.0),
            "max_abs": max((r["max_abs"] for r in rows), default=0)}


# --------------------------------------------------------------------------
# Rung 1: single matched-input-tick metabolism (FBA) parity
# --------------------------------------------------------------------------

# Inputs that are NOT derived from the distilled state; they are BASELINE-SOURCED
# (taken from baseline's own t=0 values / computed from baseline's initial bulk).
BASELINE_SOURCED = (
    "bulk_total",                                  # = bulk at t=0 (no partitioning)
    "listeners.mass.cell_mass",                    # baseline MassDeriver on initial state
    "listeners.mass.dry_mass",                     #   (also written into the distilled
    "listeners.mass.rna_mass",                     #    boundary so input_map reads it)
    "listeners.mass.protein_mass",
    "polypeptide_elongation.gtp_to_hydrolyze",     # translation output; 0 at t=0
    "polypeptide_elongation.aa_count_diff",        # translation output; 0 at t=0
    "polypeptide_elongation.aa_exchange_rates",    # translation output; 0 at t=0
)

def _make_metabolism(bundle, core, seed):
    """Real Metabolism from the bundle's config, built exactly like ecoli_baseline
    (resolve_config + derived per-process seed + _make_instance)."""
    from viva_ecoli_core.composites._helpers import _make_instance
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    from viva_ecoli_core.library.config_resolver import resolve_config
    from viva_ecoli_core.processes.metabolism import Metabolism
    cfg = resolve_config(copy.deepcopy(bundle["configs"]["ecoli-metabolism"]))
    cfg["seed"] = _derive_process_seed(seed, "ecoli-metabolism")
    return _make_instance(Metabolism, cfg, core)


def _baseline_masses(bundle, core):
    """cell/dry/rna/protein mass (fg) from baseline's real MassDeriver on the
    bundle's initial bulk + unique (baseline-sourced; the mass listener output)."""
    from viva_ecoli_core.composites._helpers import _make_instance
    from viva_ecoli_core.library.config_resolver import resolve_config
    from viva_ecoli_core.steps.derivers.mass_deriver import MassDeriver
    cfg = resolve_config(copy.deepcopy(bundle["configs"]["ecoli-mass-listener"]))
    md = _make_instance(MassDeriver, cfg, core)
    init = bundle["initial_state"]
    out = md.update({"bulk": init["bulk"], "unique": init["unique"],
                     "listeners": {"mass": {"dry_mass": 0.0}},
                     "global_time": 0.0, "timestep": 1.0}, interval=1)["listeners"]["mass"]
    return {k: float(getattr(out[k], "magnitude", out[k]))
            for k in ("cell_mass", "dry_mass", "rna_mass", "protein_mass")}


def _metabolism_inputs(flat, dstate, proc, masses):
    """Metabolism's full non-clock input dict (baseline t=0 values)."""
    n_aa = len(proc.aa_names)
    return {
        "bulk": flat,
        "bulk_total": flat,
        "listeners": {"mass": dict(masses)},
        "environment": {
            "media_id": dstate["environment"]["media_id"],
            "exchange_data": dstate["environment"]["exchange_data"]},
        "boundary": {"external": dstate["boundary"]["external"]},
        "polypeptide_elongation": {
            "gtp_to_hydrolyze": 0.0,
            "aa_count_diff": np.zeros(n_aa),
            "aa_exchange_rates": np.zeros(len(proc.aa_environment_names))},
        "global_time": 0.0,
        "timestep": 1,
        "next_update_time": 1.0,
    }


def _tap(proc):
    """Record the wrapped process's full ``update`` output (the adapter keeps
    only the bulk part; the FBA listeners are observed here, unmodified)."""
    orig = proc.update
    box = {}

    def update(states, interval=None):
        box["out"] = orig(states, interval=interval)
        return box["out"]
    proc.update = update
    return box


def _observables(out):
    fba = out["listeners"]["fba_results"]
    ex = out["environment"]["exchange"]
    return {
        "external_exchange_fluxes": np.asarray(fba["external_exchange_fluxes"], float),
        "reaction_fluxes": np.asarray(fba["reaction_fluxes"], float),
        "base_reaction_fluxes": np.asarray(fba["base_reaction_fluxes"], float),
        "objective_value": np.atleast_1d(float(fba["objective_value"])),
        "environment_exchange": np.array([ex[k] for k in sorted(ex)], float),
    }


def _diverge(a, b, integer=False):
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        return {"max_abs": float("inf"), "n": int(a.size), "integer": integer,
                "baseline_absmax": float(np.abs(a).max()) if a.size else 0.0,
                "note": f"shape mismatch {a.shape} vs {b.shape}"}
    d = np.abs(a.astype(float) - b.astype(float))
    return {"max_abs": float(d.max()) if d.size else 0.0, "n": int(a.size),
            "n_diverged": int((d > 0).sum()), "integer": integer,
            "baseline_absmax": float(np.abs(a).max()) if a.size else 0.0}


def metabolism_io(proc, flat_bulk, masses):
    """The ONE metabolism adapter wiring ``(input_map, const_inputs)``.

    Shared by the parity harness (``compare_metabolism_single_tick``) and the
    composite (``ecoli_distilled._metabolism_edge``) so the composite can never
    feed metabolism inputs that were not parity-checked. Masses / translation
    outputs are baseline-sourced (t=0) constants; place-graph reads come from
    ``boundary`` / ``environment``.
    """
    const = {
        ("bulk_total",): flat_bulk.copy(),
        ("listeners", "mass", "rna_mass"): masses["rna_mass"],
        ("listeners", "mass", "protein_mass"): masses["protein_mass"],
        ("polypeptide_elongation", "gtp_to_hydrolyze"): 0.0,
        ("polypeptide_elongation", "aa_count_diff"): np.zeros(len(proc.aa_names)),
        ("polypeptide_elongation", "aa_exchange_rates"):
            np.zeros(len(proc.aa_environment_names)),
    }
    imap = {
        ("listeners", "mass", "cell_mass"): ("boundary", "cell_mass"),
        ("listeners", "mass", "dry_mass"): ("boundary", "dry_mass"),
        ("environment", "media_id"): ("environment", "media_id"),
        ("environment", "exchange_data", "constrained"):
            ("environment", "exchange_data", "constrained"),
        ("environment", "exchange_data", "unconstrained"):
            ("environment", "exchange_data", "unconstrained"),
        ("boundary", "external"): ("boundary", "external"),
    }
    return imap, const


def compare_metabolism_single_tick(seed, cache_dir="out/cache") -> dict:
    """ONE metabolism FBA solve on identical inputs, two ways.

    * baseline-direct: the real ``Metabolism.update`` on the flat inputs.
    * distilled: a second identically-configured/seeded Metabolism wrapped by
      ``adapt_process`` (bulk gathered from the per-class stores; non-bulk via
      ``input_map``/``const_inputs``), proposals applied through the real
      ``reconcile_store`` ``apply``.

    The start state is the bundle's ``initial_state`` on both paths (the distilled
    stores are partitioned from that same bulk, so it is aligned by construction;
    ``_apply_match_simdata`` is not needed). Inputs in ``BASELINE_SOURCED`` come
    from baseline's t=0 values.

    Returns ``{"meta": {seed, baseline_sourced}, "baseline_sourced": [...],
    "inputs": <the input dict used>, "observables": {name: {"max_abs", "n",
    "n_diverged", "integer", "baseline_absmax"}}}``. Observables: external_exchange_fluxes,
    reaction_fluxes, base_reaction_fluxes, objective_value, environment_exchange
    (float) and delta_metabolites (flat bulk delta, integer).
    """
    from viva_ecoli_core.composites._distilled_state import build_distilled_state, load_sim_data
    from viva_ecoli_core.core import build_core, load_cache_bundle
    from viva_ecoli_core.library.class_stores import gather
    from viva_ecoli_core.library.distilled_adapter import adapt_process, port_name
    from viva_ecoli_core.types.reconcile_store import ReconcileStore, apply

    bundle = load_cache_bundle(cache_dir)
    core = build_core()
    dstate, index = build_distilled_state(bundle, seed=seed, sim_data=load_sim_data())
    stores = {k: dstate["cell"][k[0]][k[1]] for k in index.keys}
    flat = gather_flat(stores, index)

    base = _make_metabolism(bundle, core, seed)
    masses = _baseline_masses(bundle, core)
    dstate["boundary"] = dict(dstate["boundary"], cell_mass=masses["cell_mass"],
                              dry_mass=masses["dry_mass"])
    inputs = _metabolism_inputs(flat, dstate, base, masses)
    base_out = base.update(copy.deepcopy(inputs), interval=1)

    proc = _make_metabolism(bundle, core, seed)
    box = _tap(proc)
    imap, const = metabolism_io(proc, flat, masses)
    adapter = adapt_process(proc, index, input_map=imap, const_inputs=const)
    before = gather(stores, index).astype(np.int64)
    snap = {port_name(k): stores[k] for k in index.keys}
    snap["boundary"] = dstate["boundary"]
    snap["environment"] = copy.deepcopy(dstate["environment"])
    out = adapter.update(snap)
    for k in index.keys:
        triples = out[port_name(k)]
        if triples:
            stores[k] = apply(ReconcileStore(), stores[k], triples, [])[0]
    d_dist = gather(stores, index).astype(np.int64) - before
    d_base = _flat_delta(base_out, len(flat))

    ob, od = _observables(base_out), _observables(box["out"])
    obs = {n: _diverge(ob[n], od[n]) for n in ob}
    obs["delta_metabolites"] = _diverge(d_base, d_dist, integer=True)
    return {"meta": {"seed": seed}, "baseline_sourced": list(BASELINE_SOURCED),
            "inputs": inputs, "observables": obs}


def gather_flat(stores, index):
    """Flat structured bulk array (all fields) from the per-class stores."""
    flat = np.empty(index.n_total, dtype=index.dtype)
    for k in index.keys:
        flat[index.global_idx[k]] = stores[k]
    return flat


# --------------------------------------------------------------------------
# Rung 2a: one REAL contended partitioned transcription process
# --------------------------------------------------------------------------
#
# transcript_elongation is a PartitionedProcess: active RNAPs extend their
# partial transcripts by polymerizing NTPs. calculate_request sizes the NTP
# request from the sequences each RNAP could transcribe this tick (capped at the
# available pool); evolve_state polymerizes with the ALLOCATED NTPs. This is the
# substrate's acid test:
#
#   * grant-parity  -- the distilled request->grant->evolve path must reproduce
#     the real evolve_state's polymerize outputs bit-for-bit on a matched grant.
#   * no phantom polymer -- under a scarce NTP pool contended by two real
#     consumers, each evolve sees its reconciled grant (not its full request),
#     so polymer built == monomers consumed (mass conserved), never the
#     full-length transcript the request alone would have produced.
#
# Why TWO consumers to induce scarcity: a single consumer's request is already
# bounded by the pool it reads (calculate_request caps at ntpsTotal), so its
# grant can never fall below its demand -- the reduction path (where the
# phantom-polymer bug lives) is only exercised when summed demand > pool. Two
# real transcript_elongation instances sharing one scarce NTP pool is the
# minimal genuine contention over the REAL polymerize kernel.

# Inputs NOT derived from the distilled state (BASELINE-SOURCED):
#   * bulk_total -- the full unpartitioned bulk at t=0 (= bulk; only read under
#     tRNA attenuation, which is left disabled). Provided for faithfulness.
#   * listeners.mass.cell_mass -- read only under attenuation; left at its 0.0
#     default (attenuation disabled), so no value is sourced.
# The non-bulk biological inputs (environment.media_id, unique RNA / active_RNAP)
# come straight from the distilled state's own stores (not baseline-sourced).
# transcript_elongation's listener OUTPUT leaves (growth_limits.ntp_used,
# rnap_data.actual_elongations, transcript_elongation_listener.*) are plain
# integers / integer arrays -- NO pint units -- so the T3 units convention
# (which applies to ribosome_data.effective_elongation_rate) is a no-op here.
TXTL_BASELINE_SOURCED = (
    "bulk_total",                 # = bulk at t=0 (attenuation disabled -> unused)
)

_TXTL_CFG_KEY = "ecoli-transcript-elongation"
_TXTL_PROC_SEED_NAME = "ecoli-transcript-elongation"


def _make_transcript_elongation(bundle, core, seed, *, seed_name=_TXTL_PROC_SEED_NAME):
    """Real TranscriptElongation built exactly like ecoli_baseline
    (resolve_config + derived per-process seed + _make_instance)."""
    from viva_ecoli_core.composites._helpers import _make_instance
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    from viva_ecoli_core.library.config_resolver import resolve_config
    from viva_ecoli_core.processes.transcript_elongation import TranscriptElongation
    cfg = resolve_config(copy.deepcopy(bundle["configs"][_TXTL_CFG_KEY]))
    cfg["seed"] = _derive_process_seed(seed, seed_name)
    return _make_instance(TranscriptElongation, cfg, core)


def transcript_elongation_io(flat_bulk):
    """The ONE transcript_elongation adapter wiring ``(input_map, const_inputs,
    output_map)``.

    * input_map: non-bulk reads -- media_id from ``environment``, the unique RNA
      and active_RNAP stores from the ``unique`` snapshot node.
    * const_inputs: ``bulk_total`` (baseline-sourced full bulk; attenuation off).
    * output_map: unique RNA / active_RNAP updates routed to their per-molecule
      stores, and the polymerize listener leaves (ntp_used, actual_elongations)
      routed to listener write-paths so the harness can read them back.
    """
    from viva_ecoli_core.composites._distilled_state import unique_store_path
    imap = {
        ("environment", "media_id"): ("environment", "media_id"),
        ("RNAs",): ("unique", "RNA"),
        ("active_RNAPs",): ("unique", "active_RNAP"),
    }
    const = {("bulk_total",): flat_bulk.copy()}
    omap = {
        ("RNAs",): unique_store_path("RNA"),
        ("active_RNAPs",): unique_store_path("active_RNAP"),
        ("listeners", "growth_limits", "ntp_used"):
            ("listeners", "growth_limits", "ntp_used"),
        ("listeners", "rnap_data", "actual_elongations"):
            ("listeners", "rnap_data", "actual_elongations"),
    }
    return imap, const, omap


def _txtl_snapshot(state, index, stores):
    """Snapshot keyed by adapter port name + the non-bulk read nodes
    (environment, unique RNA/active_RNAP) that the input_map reads."""
    from viva_ecoli_core.composites._distilled_state import unique_store
    from viva_ecoli_core.library.distilled_adapter import port_name
    snap = {port_name(k): stores[k] for k in index.keys}
    snap["environment"] = state["environment"]
    snap["unique"] = {"RNA": unique_store(state, "RNA"),
                      "active_RNAP": unique_store(state, "active_RNAP")}
    return snap


def _flat_delta_from_proposal(proposal, index):
    """Flat int64 bulk delta from an adapter proposal's per-class triples."""
    from viva_ecoli_core.library.distilled_adapter import port_name
    d = np.zeros(index.n_total, dtype=np.int64)
    for k in index.keys:
        for e in proposal.get(port_name(k), []):
            d[index.global_idx[k][e[0]]] += e[1]
    return d


def compare_partitioned_single_tick(proc_name, seed, cache_dir="out/cache") -> dict:
    """ONE contended partitioned-transcription tick, proving the substrate.

    ``proc_name`` must select transcript_elongation (``"transcript_elongation"``
    or ``"ecoli-transcript-elongation"``). Runs, on a matched initial state:

    1. a scarce-pool tick with TWO real transcript_elongation consumers driven
       through ``reconcile_partitioned_tick`` (request -> grant -> evolve), whose
       bulk proposals are applied through the real ``reconcile_store`` apply and
       whose unique updates are flushed through the real ``UniqueFlushStep``;
    2. a grant-parity check: consumer 0's reconciled grant is replayed through
       the real process's native ``evolve_state`` (identically seeded) and
       compared, bit-for-bit, against the distilled path's polymerize outputs.

    Returns ``{"meta", "baseline_sourced", "ntp_ids", "scarcity", "grant_parity"}``
    (see the test for the exact fields consumed).
    """
    if proc_name not in ("transcript_elongation", _TXTL_CFG_KEY):
        raise ValueError(
            f"compare_partitioned_single_tick supports transcript_elongation; "
            f"got {proc_name!r}")

    from bigraph_schema import deep_merge

    from viva_ecoli_core.composites._distilled_state import (
        build_distilled_state, load_sim_data, unique_store, unique_store_path)
    from viva_ecoli_core.core import build_core, load_cache_bundle
    from viva_ecoli_core.library.distilled_adapter import (
        adapt_partitioned_process, reconcile_partitioned_tick)
    from viva_ecoli_core.library.distilled_unique_flush import UniqueFlushStep
    from viva_ecoli_core.library.schema import UniqueNumpyUpdater
    from viva_ecoli_core.library.schema_types import UNIQUE_TYPES
    from viva_ecoli_core.types.reconcile_store import ReconcileStore, apply as reconcile_apply
    from viva_ecoli_core.types.unique_numpy import clear_updater_registry

    bundle = load_cache_bundle(cache_dir)
    core = build_core()
    sim_data = load_sim_data()

    def fresh_state():
        st, ix = build_distilled_state(bundle, seed=seed, sim_data=sim_data)
        sto = {k: st["cell"][k[0]][k[1]] for k in ix.keys}
        return st, ix, sto

    # --- probe the abundant-pool demand to size a scarce pool -------------
    state, index, stores = fresh_state()
    flat0 = gather_flat(stores, index)
    imap, const0, omap = transcript_elongation_io(flat0)
    probe = adapt_partitioned_process(
        _make_transcript_elongation(bundle, core, seed, seed_name="probe"),
        index, input_map=imap, const_inputs=const0, output_map=omap)
    ntps_idx = np.asarray(
        probe.request(_txtl_snapshot(state, index, stores)).req_idx)
    assert ntps_idx.size, "transcript_elongation requested no NTPs at t=0"
    probe_proc = probe.proc
    demand_vec = np.zeros(index.n_total, dtype=np.int64)
    # Re-read the demand from a clean request (probe.request already ran once;
    # the cached indices make a second read on a fresh process cheap & honest).
    probe2 = adapt_partitioned_process(
        _make_transcript_elongation(bundle, core, seed, seed_name="probe2"),
        index, input_map=imap, const_inputs=const0, output_map=omap)
    req_probe = probe2.request(_txtl_snapshot(state, index, stores))
    demand_vec = req_probe.demand.astype(np.int64)
    ntp_demand = demand_vec[ntps_idx].copy()

    # --- build the scarce shared pool: pool == single-consumer demand, so two
    #     equal consumers jointly demand 2x -> genuine contention -------------
    state, index, stores = fresh_state()
    for gi, d in zip(ntps_idx, ntp_demand):
        k = index.keys[index.store_of[gi]]
        stores[k]["count"][int(index.local_idx[gi])] = int(d)
    flat = gather_flat(stores, index)
    imap, const, omap = transcript_elongation_io(flat)
    snap = _txtl_snapshot(state, index, stores)

    seed_names = [_TXTL_PROC_SEED_NAME, _TXTL_PROC_SEED_NAME + "-b"]
    a = adapt_partitioned_process(
        _make_transcript_elongation(bundle, core, seed, seed_name=seed_names[0]),
        index, input_map=imap, const_inputs=const, output_map=omap, weight=1.0)
    b = adapt_partitioned_process(
        _make_transcript_elongation(bundle, core, seed, seed_name=seed_names[1]),
        index, input_map=imap, const_inputs=const, output_map=omap, weight=1.0)

    result = reconcile_partitioned_tick([a, b], snap, index)
    pool = result["pool"]
    grants = result["grants"]
    demands = result["demands"]
    proposals = result["proposals"]

    rna_port = "__".join(unique_store_path("RNA"))
    rnap_port = "__".join(unique_store_path("active_RNAP"))
    used_port = "__".join(("listeners", "growth_limits", "ntp_used"))
    elong_port = "__".join(("listeners", "rnap_data", "actual_elongations"))

    def _native_elongations(seed_name, bulk_count_flat):
        """Total polymer built (actual_elongations) by a fresh, identically-seeded
        process whose ``evolve_state`` runs against ``bulk_count_flat`` -- used to
        measure the UNBOUNDED full-request build (the phantom the grant avoids).
        Reads the pristine ``snap``; must run before the apply/flush below."""
        p = _make_transcript_elongation(bundle, core, seed, seed_name=seed_name)
        ad = adapt_partitioned_process(
            p, index, input_map=imap, const_inputs=const, output_map=omap)
        rq = ad.request(snap)  # calc_request: init idx + advance RNG like the tick
        stt = rq.states
        bc = stt["bulk"].copy()
        bc["count"] = np.asarray(bulk_count_flat, dtype=bc["count"].dtype)
        stt["bulk"] = bc
        if rq.nonbulk:
            stt = deep_merge(stt, rq.nonbulk)
        up = p.evolve_state(ad.timestep, stt)
        return int(up["listeners"]["rnap_data"]["actual_elongations"])

    consumers = []
    contended = False
    for c, prop in enumerate(proposals):
        delta = _flat_delta_from_proposal(prop, index)
        consumed = (-delta[ntps_idx]).astype(np.int64)
        used = np.asarray(prop[used_port]).astype(np.int64)
        elong = int(prop[elong_port])
        grant_c = grants[c][ntps_idx].astype(np.int64)
        demand_c = demands[c][ntps_idx].astype(np.int64)
        if np.any(grant_c < demand_c):
            contended = True
        # What this SAME consumer would build if evolve saw its FULL REQUEST
        # (the phantom-polymer bug: unbounded NTPs -> full-length transcripts).
        full_req_flat = pool.copy()
        full_req_flat[ntps_idx] = demands[c][ntps_idx]
        full_req_elong = _native_elongations(seed_names[c], full_req_flat)
        consumers.append({
            "ntp_used": used.tolist(),
            "ntp_used_sum": int(used.sum()),
            # polymer built against the GRANT (what the substrate actually does).
            "actual_elongations": elong,
            # polymer built against the FULL REQUEST (what the bug would build).
            "full_request_elongations": full_req_elong,
            "bulk_consumed": consumed.tolist(),
            "grant": grant_c.tolist(),
            # kernel identity, NOT the no-phantom proof: polymerize advances one
            # position per monomer, so actual_elongations == sum(ntp_used) ALWAYS
            # (even under a full-request evolve). Kept as a sanity invariant.
            "kernel_identity_residual": int(elong - int(used.sum())),
            # >0 would mean an NTP was drawn beyond its grant.
            "overdraw": int((consumed - grant_c).max()),
        })

    # --- grant-parity: replay consumer 0's grant through the REAL native
    #     evolve_state (identically seeded) and compare, bit-for-bit. This runs
    #     BEFORE the end-to-end apply/flush below, which mutate the unique RNA /
    #     active_RNAP stores in place -- the baseline must read the pristine
    #     start-of-tick RNAs, exactly as consumer 0 did. ----------------------
    grant_flat_0 = pool.copy()
    grant_flat_0[ntps_idx] = grants[0][ntps_idx]

    base_proc = _make_transcript_elongation(
        bundle, core, seed, seed_name=_TXTL_PROC_SEED_NAME)  # same seed as `a`
    base_adapter = adapt_partitioned_process(
        base_proc, index, input_map=imap, const_inputs=const, output_map=omap)
    req_base = base_adapter.request(snap)  # calc_request: init idx + advance RNG
    base_states = req_base.states
    bulk_copy = base_states["bulk"].copy()
    bulk_copy["count"] = grant_flat_0.astype(bulk_copy["count"].dtype)
    base_states["bulk"] = bulk_copy
    if req_base.nonbulk:
        base_states = deep_merge(base_states, req_base.nonbulk)
    base_update = base_proc.evolve_state(base_adapter.timestep, base_states)

    base_delta = np.zeros(index.n_total, dtype=np.int64)
    for idx_, d_ in base_update.get("bulk", []):
        np.add.at(base_delta, np.asarray(idx_), np.asarray(d_))
    base_used = np.asarray(
        base_update["listeners"]["growth_limits"]["ntp_used"], dtype=np.int64)
    base_elong = int(base_update["listeners"]["rnap_data"]["actual_elongations"])
    base_tlen = np.asarray(base_update["RNAs"]["set"]["transcript_length"])

    prop0 = proposals[0]
    dist_delta = _flat_delta_from_proposal(prop0, index)
    dist_used = np.asarray(prop0[used_port], dtype=np.int64)
    dist_elong = int(prop0[elong_port])
    dist_tlen = np.asarray(prop0[rna_port]["set"]["transcript_length"])

    grant_parity = {
        "consumer": 0,
        "grant": grants[0][ntps_idx].astype(np.int64).tolist(),
        "ntp_used": _diverge(base_used, dist_used, integer=True),
        "actual_elongations": _diverge([base_elong], [dist_elong], integer=True),
        "bulk_delta": _diverge(base_delta, dist_delta, integer=True),
        "rna_transcript_length": _diverge(base_tlen, dist_tlen, integer=True),
    }

    # --- end-to-end apply: both bulk proposals through reconcile_store -----
    for prop in proposals:
        for k in index.keys:
            triples = prop.get(f"{k[0]}__{k[1]}", [])
            if triples:
                stores[k] = reconcile_apply(
                    ReconcileStore(), stores[k], triples, [])[0]
    min_store_count = min(int(stores[k]["count"].min()) for k in index.keys)
    pool_after_ntp = gather_flat(stores, index)["count"][ntps_idx].tolist()

    # --- unique flush through the real UniqueFlushStep --------------------
    clear_updater_registry()
    updater = UniqueNumpyUpdater()
    flush = UniqueFlushStep(
        config={"stores": {rna_port: UNIQUE_TYPES["RNA"],
                           rnap_port: UNIQUE_TYPES["active_RNAP"]}}, core=core)
    flush_signal = flush.propose({rna_port: None, rnap_port: None})
    flushed = {}
    for mol, port in (("RNA", rna_port), ("active_RNAP", rnap_port)):
        arr = unique_store(state, mol)
        for prop in proposals:
            arr = updater.updater(arr, prop[port])
        arr = updater.updater(arr, flush_signal[port])
        flushed[mol] = arr
    unique_flush_applied = all(len(flushed[m]) > 0 for m in flushed)

    scarcity = {
        "demand": [d.astype(np.int64)[ntps_idx].tolist() for d in demands],
        "pool": pool[ntps_idx].astype(np.int64).tolist(),
        "grants": [g[ntps_idx].astype(np.int64).tolist() for g in grants],
        "total_grant": sum(g[ntps_idx].astype(np.int64) for g in grants).tolist(),
        "contended": contended,
        "consumers": consumers,
        "min_store_count_after_apply": min_store_count,
        "pool_after_ntp": pool_after_ntp,
        "unique_flush_applied": bool(unique_flush_applied),
    }

    return {
        "meta": {"proc_name": proc_name, "seed": seed, "n_consumers": 2,
                 "weights": [1.0, 1.0]},
        "baseline_sourced": list(TXTL_BASELINE_SOURCED),
        "ntp_ids": list(probe_proc.ntp_ids),
        "scarcity": scarcity,
        "grant_parity": grant_parity,
    }


# --------------------------------------------------------------------------
# Rung 2b: unique-molecule + listener observables for the TXTL loop
# --------------------------------------------------------------------------
#
# Baseline path  = each real TXTL process's own combined ``update`` (for the
#   partitioned elongation processes: request sized, bulk := request, evolve --
#   baseline's uncontended computation) on the pristine start-of-tick state.
# Distilled path = adapters: initiation via direct-propose, elongation via
#   request -> grant -> evolve (``reconcile_partitioned_tick``).
# Both start from the same matched state, identically seeded process instances.
# Observables are read from the POST-TICK unique arrays (initiation + elongation
# updates applied through the real UniqueNumpyUpdater + a flush) and from the
# listener leaves each path emits.
#
# ppGpp / charged-tRNA: ``fraction_trna_charged`` is a growth_limits listener the
# wired polypeptide_elongation emits; ppGpp is only produced when the variant has
# ``ppgpp_regulation`` on -- ``TXTL_ABSENT`` records what the wired build lacks.

TXTL_PROCS = ("transcript_initiation", "polypeptide_initiation",
              "transcript_elongation", "polypeptide_elongation")
_TXTL_UNIQUE_OUT = (("RNA", ("RNAs",)), ("active_RNAP", ("active_RNAPs",)),
                    ("active_ribosome", ("active_ribosome",)))
# Listener leaves the harness taps (the composite drops these; see Task-1 report).
TXTL_LISTENER_LEAVES = (
    ("listeners", "growth_limits", "ntp_used"),
    ("listeners", "rnap_data", "actual_elongations"),
    ("listeners", "growth_limits", "fraction_trna_charged"),
    ("listeners", "ribosome_data", "actual_elongations"),
    ("listeners", "ribosome_data", "effective_elongation_rate"),
)
TXTL_ABSENT = {}   # filled per-run by compare_txtl_single_tick (e.g. ppGpp)


def unique_attr(arr, attr, active_only=True):
    """Values of a unique-molecule attribute column (``attr``), live rows only.
    ``attr=None`` returns the live-row count as a length-1 array."""
    live = arr[arr["_entryState"].view(np.bool_)] if active_only and \
        "_entryState" in arr.dtype.names else arr
    if attr is None:
        return np.array([len(live)], dtype=np.int64)
    return np.asarray(live[attr])


def listener_value(out, path):
    """Listener leaf at ``path`` from an update dict (None if absent); pint
    Quantities are reduced to their magnitude; result is a float/int ndarray."""
    val = out
    for k in path:
        if not isinstance(val, dict) or k not in val:
            return None
        val = val[k]
    val = getattr(val, "magnitude", val)
    return np.atleast_1d(np.asarray(val))


def _get_path(d, path):
    for k in path:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def _txtl_unique_post(state, updates, core):
    """Post-tick unique arrays: apply each update dict (init, elong order) through
    the real UniqueNumpyUpdater, then a flush signal."""
    from viva_ecoli_core.composites._distilled_state import unique_store, unique_store_path
    from viva_ecoli_core.library.distilled_unique_flush import UniqueFlushStep
    from viva_ecoli_core.library.schema import UniqueNumpyUpdater
    from viva_ecoli_core.library.schema_types import UNIQUE_TYPES
    from viva_ecoli_core.types.unique_numpy import clear_updater_registry
    clear_updater_registry()
    updater = UniqueNumpyUpdater()
    ports = {m: "__".join(unique_store_path(m)) for m, _ in _TXTL_UNIQUE_OUT}
    flush = UniqueFlushStep(
        config={"stores": {p: UNIQUE_TYPES[m] for m, p in ports.items()}}, core=core)
    sig = flush.propose({p: None for p in ports.values()})
    post = {}
    for mol, src in _TXTL_UNIQUE_OUT:
        arr = copy.deepcopy(unique_store(state, mol))
        for upd in updates:
            u = _get_path(upd, src) if "RNAs" in upd or "active_RNAPs" in upd \
                or "active_ribosome" in upd else None
            if u:
                arr = updater.updater(arr, u)
        arr = updater.updater(arr, sig[ports[mol]])
        post[mol] = arr
    return post


def txtl_observables(post, bulk_delta, listeners, monomer_idx, free_subunit_idx):
    """The named observables as float/int ndarrays.

    Unique: rna_count, transcript_length (live RNAs), is_mRNA count, active_RNAP
    count, active_ribosome count, ribosome_peptide_length, active_ribosome_fraction
    (active / (active + free 30S-limited pool)). Bulk: protein_monomer_delta.
    Listeners: ntp_used, rnap/ribosome actual_elongations, fraction_trna_charged,
    effective_elongation_rate. Absent listeners are omitted.
    """
    rna = post["RNA"]
    n_ribo = unique_attr(post["active_ribosome"], None)[0]
    free = int(free_subunit_idx) if np.isscalar(free_subunit_idx) else 0
    obs = {
        "rna_count": unique_attr(rna, None),
        "transcript_length": unique_attr(rna, "transcript_length"),
        "mrna_count": np.array([int(unique_attr(rna, "is_mRNA").sum())]),
        "active_rnap_count": unique_attr(post["active_RNAP"], None),
        "active_ribosome_count": np.array([n_ribo]),
        "peptide_length": unique_attr(post["active_ribosome"], "peptide_length"),
        "active_ribosome_fraction": np.array([n_ribo / max(n_ribo + free, 1)], float),
        "protein_monomer_delta": bulk_delta[monomer_idx],
    }
    for path, v in listeners.items():
        if v is not None:
            obs["listener:" + ".".join(path[1:])] = v
    return obs


def compare_txtl_single_tick(seed, cache_dir="out/cache") -> dict:
    """ONE TXTL tick (init -> elong), baseline-native vs distilled adapters, on a
    matched start state; per-observable divergence for unique/listener/bulk.

    Returns ``{"meta", "baseline_sourced", "absent", "observables": {name:
    {max_abs, n, n_diverged, integer, baseline_absmax}}, "baseline": {name:
    ndarray}, "distilled": {name: ndarray}}`` (the raw arrays let Task 3 assert
    non-vacuity / tier the parity) and ``pre`` holds PRE-tick unique values.
    ``active_ribosome_fraction`` is a PROXY: post-tick n_ribo over a t=0
    free-subunit denominator (derived from n_ribo, not an independent signal).
    """
    from viva_ecoli_core.composites._distilled_state import (
        build_distilled_state, load_sim_data, unique_store)
    from viva_ecoli_core.core import build_core, load_cache_bundle
    from viva_ecoli_core.library.distilled_adapter import (
        adapt_partitioned_process, adapt_process, port_name,
        reconcile_partitioned_tick)
    from viva_ecoli_core.library.txtl_wiring import (
        _make_txtl_process, txtl_io)
    from viva_ecoli_core.library.schema import bulk_name_to_idx

    bundle = load_cache_bundle(cache_dir)
    core = build_core()
    state, index = build_distilled_state(bundle, seed=seed, sim_data=load_sim_data())
    stores = {k: state["cell"][k[0]][k[1]] for k in index.keys}
    flat = gather_flat(stores, index)
    masses = _baseline_masses(bundle, core)
    state["boundary"] = dict(state["boundary"], cell_mass=masses["cell_mass"],
                             dry_mass=masses["dry_mass"])
    io = txtl_io(flat)

    snap = {port_name(k): stores[k] for k in index.keys}
    snap["environment"] = copy.deepcopy(state["environment"])
    snap["boundary"] = state["boundary"]
    snap["listeners"] = state.get("listeners", {})
    snap["unique"] = {m: unique_store(state, m)
                      for m in ("RNA", "promoter", "full_chromosome",
                                "active_RNAP", "active_ribosome")}

    def omap_with_listeners(omap, proc):
        omap = dict(omap)
        decl = proc.outputs()
        for p in TXTL_LISTENER_LEAVES:
            node = decl
            for k in p:
                node = node.get(k) if isinstance(node, dict) else None
            if node is not None:
                omap.setdefault(p, p)
        return omap

    def build(name, partitioned):
        imap, const, omap = io[name]
        proc = _make_txtl_process(name, bundle, core, seed)
        omap = omap_with_listeners(omap, proc)
        fn = adapt_partitioned_process if partitioned else adapt_process
        return fn(proc, index, input_map=imap, const_inputs=const, output_map=omap)

    # ---- baseline: native update on pristine state, deep-copied per proc ----
    base_out = {}
    for name in TXTL_PROCS:
        ad = build(name, partitioned=name.endswith("elongation"))
        s = ad._assemble(copy.deepcopy(snap), {k: copy.deepcopy(snap[port_name(k)])
                                               for k in index.keys})
        base_out[name] = ad.proc.update(s, interval=ad.timestep)

    # ---- distilled: init direct-propose; elongation request->grant->evolve --
    d_init = {}
    for name in ("transcript_initiation", "polypeptide_initiation"):
        ad = build(name, partitioned=False)
        d_init[name] = ad.propose(copy.deepcopy(snap))
    elong = [build(n, partitioned=True)
             for n in ("transcript_elongation", "polypeptide_elongation")]
    res = reconcile_partitioned_tick(elong, copy.deepcopy(snap), index)
    d_elong = dict(zip(("transcript_elongation", "polypeptide_elongation"),
                       res["proposals"]))

    # ---- post-tick unique arrays ------------------------------------------
    order = ("transcript_initiation", "polypeptide_initiation",
             "transcript_elongation", "polypeptide_elongation")
    post_b = _txtl_unique_post(state, [base_out[n] for n in order], core)
    from viva_ecoli_core.composites._distilled_state import unique_store_path
    dprops = {**d_init, **d_elong}
    d_updates = []
    for n in order:
        u = {}
        for mol, src in _TXTL_UNIQUE_OUT:
            v = dprops[n].get("__".join(unique_store_path(mol)))
            if v:
                u[src[0]] = v
        d_updates.append(u)
    post_d = _txtl_unique_post(state, d_updates, core)

    # ---- bulk delta + listeners -------------------------------------------
    bulk_b = np.zeros(index.n_total, dtype=np.int64)
    bulk_d = np.zeros(index.n_total, dtype=np.int64)
    for n in order:
        bulk_b += _flat_delta(base_out[n], index.n_total)
        bulk_d += _flat_delta_from_proposal(dprops[n], index)
    lis_b, lis_d = {}, {}
    for p in TXTL_LISTENER_LEAVES:
        for n in order:
            vb = listener_value(base_out[n], p)
            vd = dprops[n].get("__".join(p))
            if vb is not None:
                lis_b[p] = vb
            if vd is not None:
                lis_d[p] = listener_value({"x": vd}, ("x",))
    for p in set(lis_b) | set(lis_d):
        lis_b.setdefault(p, None); lis_d.setdefault(p, None)

    pe = elong[1].proc
    ppgpp_idx = np.atleast_1d(bulk_name_to_idx(pe.ppgpp, flat["id"])).astype(np.int64)
    monomer_idx = np.asarray(getattr(pe, "monomer_idx", []), dtype=np.int64)
    ids = flat["id"]
    free_idx = bulk_name_to_idx(["CPLX0-3953[c]", "CPLX0-3962[c]"], ids)
    free = int(min(flat["count"][free_idx]))
    ob = txtl_observables(post_b, bulk_b, lis_b, monomer_idx, free)
    od = txtl_observables(post_d, bulk_d, lis_d, monomer_idx, free)
    ob["ppgpp_bulk_delta"] = bulk_b[ppgpp_idx]
    od["ppgpp_bulk_delta"] = bulk_d[ppgpp_idx]
    # PRE-tick values so consumers compare real deltas, not static initial state.
    pre = {
        "rna_count": unique_attr(unique_store(state, "RNA"), None),
        "transcript_length": unique_attr(unique_store(state, "RNA"), "transcript_length"),
        "active_rnap_count": unique_attr(unique_store(state, "active_RNAP"), None),
        "active_ribosome_count": unique_attr(unique_store(state, "active_ribosome"), None),
        "peptide_length": unique_attr(unique_store(state, "active_ribosome"), "peptide_length"),
    }

    absent = {"ppGpp_concentration": "no ppGpp listener is wired/extracted; only the "
                                     "bulk ppGpp delta (ppgpp_bulk_delta) is observed"}
    for side, out in (("baseline", base_out["polypeptide_elongation"]),
                      ("distilled", dprops["polypeptide_elongation"])):
        v = (listener_value(out, ("listeners", "growth_limits", "fraction_trna_charged"))
             if side == "baseline"
             else lis_d.get(("listeners", "growth_limits", "fraction_trna_charged")))
        if v is None:
            absent[f"fraction_trna_charged[{side}]"] = "listener not emitted"
    obs = {n: _diverge(ob[n], od[n]) for n in ob if n in od}
    for n in ob:
        if n not in od:
            obs[n] = {"max_abs": float("inf"), "note": "missing in distilled"}
    return {"meta": {"seed": seed}, "baseline_sourced": list(TXTL_BASELINE_SOURCED),
            "absent": absent, "observables": obs, "baseline": ob, "distilled": od, "pre": pre}


# --------------------------------------------------------------------------
# Rung 2b Task 3: tiered TXTL parity vs baseline
# --------------------------------------------------------------------------
#
# Tier 1 (bit-identical): polymerize outputs of an elongation kernel GIVEN A
#   MATCHED GRANT (replayed through the real native evolve_state, identically
#   seeded). Scope: polymerize kernel only -- not full TXTL parity.
# Tier 2 (bounded / "redesigned"): contended trajectory. Reference = baseline's
#   FULL partitioned path: real calculate_request (Requester logic) -> the real
#   ``Allocator.update`` (calculatePartition, priority-tiered, stochastic
#   remainder; both TXTL consumers at the default priority 0) -> real
#   evolve_state on the allocation (Evolver logic: states["bulk"] := allocation).
#   Distilled = weighted-proportional largest-remainder (allocate_draws, equal
#   weights, capped at demand, deterministic). Divergence is EXPECTED.
#   CAVEAT: measured only with SYMMETRIC consumers (identical demands, same default
#   priority), where baseline's proportional+stochastic-remainder ~= distilled's
#   equal-weight water-filling, so divergence is rounding-level. ASYMMETRIC
#   demands/priorities would diverge more and are NOT measured here.


def _make_elong(name, bundle, core, seed, seed_name):
    from viva_ecoli_core.composites._helpers import _make_instance
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    from viva_ecoli_core.library.config_resolver import resolve_config
    from viva_ecoli_core.library.txtl_wiring import _txtl_class
    cfg_key, cls = _txtl_class(name)
    cfg = resolve_config(copy.deepcopy(bundle["configs"][cfg_key]))
    cfg["seed"] = _derive_process_seed(seed, seed_name)
    return _make_instance(cls, cfg, core)


class _ElongRig:
    """Fresh matched state + snapshot + adapter factory for one elongation proc."""

    def __init__(self, proc_name, seed, cache_dir, shrink=None):
        from viva_ecoli_core.composites._distilled_state import (
            build_distilled_state, load_sim_data, unique_store)
        from viva_ecoli_core.core import build_core, load_cache_bundle
        from viva_ecoli_core.library.distilled_adapter import port_name
        from viva_ecoli_core.library.txtl_wiring import txtl_io
        self.name, self.seed = proc_name, seed
        self.bundle = load_cache_bundle(cache_dir)
        self.core = build_core()
        state, index = build_distilled_state(self.bundle, seed=seed,
                                             sim_data=load_sim_data())
        stores = {k: state["cell"][k[0]][k[1]] for k in index.keys}
        if shrink is not None:
            for gi, v in zip(*shrink):
                k = index.keys[index.store_of[gi]]
                stores[k]["count"][int(index.local_idx[gi])] = int(v)
        masses = _baseline_masses(self.bundle, self.core)
        state["boundary"] = dict(state["boundary"], cell_mass=masses["cell_mass"],
                                 dry_mass=masses["dry_mass"])
        self.state, self.index, self.stores = state, index, stores
        self.flat = gather_flat(stores, index)
        self.io = txtl_io(self.flat)[proc_name]
        snap = {port_name(k): stores[k] for k in index.keys}
        snap["environment"] = copy.deepcopy(state["environment"])
        snap["boundary"] = state["boundary"]
        snap["listeners"] = state.get("listeners", {})
        snap["unique"] = {m: unique_store(state, m)
                          for m in ("RNA", "promoter", "full_chromosome",
                                    "active_RNAP", "active_ribosome")}
        self.snap = snap

    def adapter(self, seed_name):
        from viva_ecoli_core.library.distilled_adapter import adapt_partitioned_process
        proc = _make_elong(self.name, self.bundle, self.core, self.seed, seed_name)
        imap, const, omap = self.io
        omap = dict(omap)
        decl = proc.outputs()
        for p in TXTL_LISTENER_LEAVES:
            node = decl
            for k in p:
                node = node.get(k) if isinstance(node, dict) else None
            if node is not None:
                omap.setdefault(p, p)
        self.omap = omap
        return adapt_partitioned_process(proc, self.index, input_map=imap,
                                         const_inputs=const, output_map=omap)

    def evolve_native(self, ad, req, bulk_value):
        """Real evolve_state with ``bulk_value`` as states['bulk'] (replaying
        _do_update's non-bulk deep_merge)."""
        from bigraph_schema import deep_merge
        st = req.states
        st["bulk"] = bulk_value
        if req.nonbulk:
            st = deep_merge(st, req.nonbulk)
        upd = dict(ad.proc.evolve_state(ad.timestep, st))
        if "listeners" in (req.nonbulk or {}) and "listeners" in upd:
            # _do_update merges the request-phase listeners into the update.
            upd["listeners"] = deep_merge(upd["listeners"], req.nonbulk["listeners"])
        return upd


def _raw_view(update, index):
    """Named ndarray observables of a native evolve_state update dict."""
    from viva_ecoli_core.composites._distilled_state import unique_store_path  # noqa: F401
    d = np.zeros(index.n_total, dtype=np.int64)
    for idx_, d_ in update.get("bulk", []):
        np.add.at(d, np.asarray(idx_), np.asarray(d_))
    out = {"bulk_delta": d}
    for p in TXTL_LISTENER_LEAVES:
        v = listener_value(update, p)
        if v is not None:
            out["listener:" + ".".join(p[1:])] = v
    for key in ("RNAs", "active_RNAPs", "active_ribosome"):
        s = (update.get(key) or {}).get("set") if isinstance(update.get(key), dict) else None
        for f, a in (s or {}).items():
            out[f"unique:{key}.{f}"] = np.asarray(a)
    return out


def _prop_view(prop, index):
    from viva_ecoli_core.composites._distilled_state import unique_store_path
    out = {"bulk_delta": _flat_delta_from_proposal(prop, index)}
    for p in TXTL_LISTENER_LEAVES:
        v = prop.get("__".join(p))
        if v is not None:
            out["listener:" + ".".join(p[1:])] = listener_value({"x": v}, ("x",))
    for key, mol in (("RNAs", "RNA"), ("active_RNAPs", "active_RNAP"),
                     ("active_ribosome", "active_ribosome")):
        s = prop.get("__".join(unique_store_path(mol)))
        s = s.get("set") if isinstance(s, dict) else None
        for f, a in (s or {}).items():
            out[f"unique:{key}.{f}"] = np.asarray(a)
    return out


def _probe_pool(proc_name, seed, cache_dir):
    rig = _ElongRig(proc_name, seed, cache_dir)
    req = rig.adapter("probe").request(rig.snap)
    idx = np.asarray(req.req_idx, dtype=np.int64)
    assert idx.size, f"{proc_name} requested nothing at t=0"
    return idx, req.demand[idx].astype(np.int64)


def compare_elongation_grant_parity(proc_name, seed, cache_dir="out/cache") -> dict:
    """Tier 1: two identical consumers contend for a pool sized to ONE consumer's
    demand; consumer 0's reconciled grant is replayed through the real native
    evolve_state (identically seeded) and every polymerize output compared."""
    from viva_ecoli_core.library.distilled_adapter import reconcile_partitioned_tick
    idx, dem = _probe_pool(proc_name, seed, cache_dir)
    rig = _ElongRig(proc_name, seed, cache_dir, shrink=(idx, dem))
    names = [proc_name, proc_name + "-b"]
    a, b = rig.adapter(names[0]), rig.adapter(names[1])
    res = reconcile_partitioned_tick([a, b], rig.snap, rig.index)
    grants, demands, pool = res["grants"], res["demands"], res["pool"]
    contended = any(np.any(grants[c][idx] < demands[c][idx]) for c in (0, 1))
    base = rig.adapter(names[0])                 # same seed as consumer 0
    req = base.request(rig.snap)
    gflat = pool.copy()
    gflat[idx] = grants[0][idx]
    bulk = req.states["bulk"].copy()
    bulk["count"] = gflat.astype(bulk["count"].dtype)
    upd = rig.evolve_native(base, req, bulk)
    bv, dv = _raw_view(upd, rig.index), _prop_view(res["proposals"][0], rig.index)
    obs = {}
    for n in sorted(set(bv) | set(dv)):
        obs[n] = (_diverge(bv[n], dv[n], integer=True) if n in bv and n in dv
                  else {"max_abs": float("inf"), "baseline_absmax": 0.0,
                        "note": "present on one side only"})
    return {"meta": {"proc": proc_name, "seed": seed, "scope":
                     "polymerize-given-matched-grant only"},
            "contended": bool(contended), "observables": obs}


def compare_contended_vs_baseline_partitioned(proc_name, seed,
                                              cache_dir="out/cache") -> dict:
    """Tier 2: two identically-built consumers contend for a pool sized to one
    consumer's demand. Distilled = reconcile_partitioned_tick (flat
    proportional); reference = baseline FULL partitioned path (see section note).

    CAVEAT: consumers are SYMMETRIC (equal demand, same priority), so the small
    divergence does not generalize; asymmetric demands/priorities are unmeasured.
    """
    from viva_ecoli_core.composites._helpers import _make_instance
    from viva_ecoli_core.library.distilled_adapter import reconcile_partitioned_tick
    from viva_ecoli_core.steps.allocator import Allocator
    idx, dem = _probe_pool(proc_name, seed, cache_dir)
    rig = _ElongRig(proc_name, seed, cache_dir, shrink=(idx, dem))
    names = [proc_name, proc_name + "-b"]

    # ---- distilled ----
    da = [rig.adapter(nm) for nm in names]
    res = reconcile_partitioned_tick(da, rig.snap, rig.index)
    d_views = [_prop_view(p, rig.index) for p in res["proposals"]]
    grants, demands, pool = res["grants"], res["demands"], res["pool"]

    # ---- baseline full partitioned path ----
    ba = [rig.adapter(nm) for nm in names]
    reqs = [x.request(rig.snap) for x in ba]          # Requester: calculate_request
    flat = gather_flat(rig.stores, rig.index)
    alloc = _make_instance(Allocator, {
        "molecule_names": list(flat["id"]), "process_names": names,
        "custom_priorities": {}, "seed": seed}, rig.core)
    request = {nm: {"bulk": [(r.req_idx, r.demand[r.req_idx])]}
               for nm, r in zip(names, reqs)}
    aout = alloc.update({
        "bulk": flat, "request": request,
        "allocator_rng": np.random.RandomState(seed),
        "listeners": {"atp": {"atp_requested": np.zeros(2, int),
                              "atp_allocated_initial": np.zeros(2, int)}}})
    b_views, b_alloc = [], []
    for c, (x, r, nm) in enumerate(zip(ba, reqs, names)):
        col = np.asarray(aout["allocate"][nm]["bulk"], dtype=np.int64)
        b_alloc.append(col)
        upd = rig.evolve_native(x, r, col.copy())     # Evolver: bulk := allocation
        b_views.append(_raw_view(upd, rig.index))

    total_d = sum(demands[c][idx] for c in (0, 1))
    contended_mask = total_d > pool[idx]
    pool_i = np.maximum(pool[idx], 1)
    dg = np.array([grants[c][idx] for c in (0, 1)])
    bg = np.array([b_alloc[c][idx] for c in (0, 1)])
    frac = np.abs(dg - bg).max(axis=0) / pool_i
    frac_c = frac[contended_mask]
    per, elong_rel = [], 0.0
    for c in (0, 1):
        de = int(d_views[c]["listener:rnap_data.actual_elongations"][0]) \
            if "listener:rnap_data.actual_elongations" in d_views[c] else \
            int(d_views[c]["listener:ribosome_data.actual_elongations"][0])
        be = int(b_views[c]["listener:rnap_data.actual_elongations"][0]) \
            if "listener:rnap_data.actual_elongations" in b_views[c] else \
            int(b_views[c]["listener:ribosome_data.actual_elongations"][0])
        rel = abs(de - be) / max(be, 1)
        elong_rel = max(elong_rel, rel)
        per.append({"distilled_elongations": de, "baseline_elongations": be,
                    "rel_divergence": rel,
                    "grant_total_distilled": int(dg[c].sum()),
                    "grant_total_baseline": int(bg[c].sum())})
    def overdraw(views):
        tot = sum(-v["bulk_delta"][idx] for v in views)
        return int((tot - pool[idx]).max())
    return {
        "reference": ("baseline FULL partitioned path: calculate_request -> real "
                      "Allocator.update (priority-tiered, stochastic remainder; "
                      "both consumers at default priority 0) -> evolve_state on "
                      "allocation"),
        "distilled": "flat weighted-proportional largest-remainder (allocate_draws, "
                     "equal weights, capped at demand)",
        "contended": bool(contended_mask.any()),
        "n_contended_molecules": int(contended_mask.sum()),
        "max_grant_frac_of_pool": float(frac_c.max()) if frac_c.size else 0.0,
        "mean_grant_frac_of_pool": float(frac_c.mean()) if frac_c.size else 0.0,
        "max_grant_abs": int(np.abs(dg - bg).max()),
        "max_elong_rel": float(elong_rel),
        "distilled_overdraw": overdraw(d_views),
        "baseline_overdraw": overdraw(b_views),
        "per_consumer": per,
    }


def initiation_counts_vs_baseline(seed, cache_dir="out/cache") -> dict:
    """Stochastic initiation: new-RNA / new-ribosome counts, distilled vs
    baseline native update, identically seeded (via compare_txtl_single_tick)."""
    r = compare_txtl_single_tick(seed, cache_dir)
    pre = r["pre"]
    out = {}
    for tag, key, pk in (("rna", "rna_count", "rna_count"),
                         ("ribosomes", "active_ribosome_count",
                          "active_ribosome_count")):
        b = int(r["baseline"][key][0] - pre[pk][0])
        d = int(r["distilled"][key][0] - pre[pk][0])
        out[f"baseline_new_{tag}"], out[f"distilled_new_{tag}"] = b, d
        out[f"{tag}_rel"] = abs(b - d) / max(abs(b), 1)
    out["note"] = ("net post-tick count change (init + elongation termination); "
                   "identical RNG seeds so ~0 expected")
    return out


# --------------------------------------------------------------------------
# Rung 3a: homeostasis (equilibrium / two_component_system / rna_maturation)
#          + rna_degradation single-tick parity vs baseline
# --------------------------------------------------------------------------
#
# SCOPE (honesty): single tick at t=0 only. ``cell_mass`` is FROZEN at the
# baseline t=0 MassDeriver value on BOTH paths (the distilled composite maps
# ``boundary.cell_mass``, which is not advanced), and equilibrium / TCS / rna_deg
# rates and volumes scale with mass, so nothing here supports a multi-tick parity
# claim -- the frozen mass drifts from baseline's live mass after t=0.
#
# Baseline reference:
#   * equilibrium / two_component_system / rna_maturation are plain EcoliSteps in
#     baseline (not PartitionedProcess): the reference is the process's own
#     ``update`` on a HAND-BUILT full-count state (flat bulk + cell_mass), i.e. the
#     standalone direct-propose path, independent of the adapter's assembly.
#   * rna_degradation is a PartitionedProcess: the reference is baseline's solo
#     ``requester -> allocator_2 -> evolver`` path -- ``calculate_request`` -> the
#     real ``Allocator.update`` (single process) -> ``evolve_state`` on the
#     allocation. Solo => grant = min(demand, pool), which is what the distilled
#     ``reconcile_partitioned_tick`` grants, so outputs are expected bit-identical.
# Both sides use identically-seeded fresh instances (same ``_derive_process_seed``
# cfg_key as the composite) => bit-identical where stochastic.

HOMEOSTASIS_TURNOVER_PROCS = ("equilibrium", "two_component_system",
                              "rna_maturation", "rna_degradation")

_RM_LEAVES = ("total_maturation_events", "total_degraded_ntps",
              "unprocessed_rnas_consumed", "mature_rnas_generated",
              "maturation_enzyme_counts")

# Float observables (ODE solver output) get a tiny relative epsilon; integer
# observables (bulk deltas, counts) must match exactly.
FLOAT_REL_EPS = 1e-9


class _HtRig:
    """Fresh matched t=0 state (+ optional seeded rna_maturation substrates)."""

    def __init__(self, seed, cache_dir, seed_maturation=True):
        from viva_ecoli_core.composites._distilled_state import (
            build_distilled_state, load_sim_data, unique_store)
        from viva_ecoli_core.core import build_core, load_cache_bundle
        from viva_ecoli_core.library.distilled_adapter import port_name
        from viva_ecoli_core.library.schema import bulk_name_to_idx
        self.seed = seed
        self.bundle = load_cache_bundle(cache_dir)
        self.core = build_core()
        state, index = build_distilled_state(self.bundle, seed=seed,
                                             sim_data=load_sim_data())
        stores = {k: state["cell"][k[0]][k[1]] for k in index.keys}
        self.masses = _baseline_masses(self.bundle, self.core)
        state["boundary"] = dict(state["boundary"],
                                 cell_mass=self.masses["cell_mass"],
                                 dry_mass=self.masses["dry_mass"])
        self.seeded = []
        if seed_maturation:
            # The cached t=0 state may hold no unprocessed rRNA / maturation
            # enzymes, so maturation would be a vacuous no-op. Seed them (same
            # counts into the stores, hence into the flat view of BOTH paths).
            from viva_ecoli_core.library.homeostasis_wiring import make_homeostasis_process
            rm = make_homeostasis_process("rna_maturation", self.bundle, self.core, seed)
            ids = list(rm.unprocessed_rna_ids) + list(rm.rna_maturation_enzyme_ids)
            gi = np.atleast_1d(bulk_name_to_idx(ids, gather_flat(stores, index)["id"]))
            for g in gi:
                k = index.keys[index.store_of[g]]
                stores[k]["count"][int(index.local_idx[g])] = 10
            self.seeded = ids
        self.state, self.index, self.stores = state, index, stores
        self.flat = gather_flat(stores, index)
        self.snap = {port_name(k): stores[k] for k in index.keys}
        self.snap["boundary"] = state["boundary"]
        self.snap["listeners"] = state.get("listeners", {})
        self.snap["environment"] = copy.deepcopy(state["environment"])
        self.snap["unique"] = {m: unique_store(state, m) for m in
                               ("RNA", "promoter", "full_chromosome",
                                "active_RNAP", "active_ribosome")}


def _ht_views(base_update, prop, index, listener_paths, unique_key=None):
    """Return ``(baseline_obs, distilled_obs)`` named-ndarray dicts."""
    bo = {"bulk_delta": _flat_delta(base_update, index.n_total)}
    do = {"bulk_delta": _flat_delta_from_proposal(prop, index)}
    for p in listener_paths:
        vb = listener_value(base_update, p)
        raw = prop.get("__".join(p))
        vd = listener_value({"x": raw}, ("x",)) if raw is not None else None
        if vb is not None or vd is not None:
            name = "listener:" + ".".join(p[1:])
            bo[name], do[name] = vb, vd
    if unique_key is not None:
        from viva_ecoli_core.composites._distilled_state import unique_store_path
        bu = base_update.get(unique_key) or {}
        du = prop.get("__".join(unique_store_path("RNA"))) or {}
        for part in ("set", "delete"):
            b, d = bu.get(part), du.get(part)
            if isinstance(b, dict):
                for f in sorted(b):
                    bo[f"unique:{part}.{f}"] = np.asarray(b[f])
                    do[f"unique:{part}.{f}"] = (np.asarray(d[f])
                                                if isinstance(d, dict) and f in d else None)
            elif b is not None or d is not None:
                bo[f"unique:{part}"] = None if b is None else np.asarray(b)
                do[f"unique:{part}"] = None if d is None else np.asarray(d)
    return bo, do


def _ht_diverge(bo, do):
    out = {}
    for n in sorted(set(bo) | set(do)):
        b, d = bo.get(n), do.get(n)
        if b is None or d is None:
            out[n] = {"max_abs": float("inf"), "baseline_absmax": 0.0,
                      "note": "present on one side only"}
            continue
        integer = (np.asarray(b).dtype.kind in "iub") and (np.asarray(d).dtype.kind in "iub")
        r = _diverge(b, d, integer=integer)
        r["integer"] = integer
        out[n] = r
    return out


def _ht_homeostasis(proc_name, rig):
    from viva_ecoli_core.library.distilled_adapter import adapt_process
    from viva_ecoli_core.library.homeostasis_wiring import (
        homeostasis_io, make_homeostasis_process)
    imap, const, omap = homeostasis_io(rig.flat)[proc_name]
    # baseline: standalone Step.update on a hand-built FULL-count state.
    base = make_homeostasis_process(proc_name, rig.bundle, rig.core, rig.seed)
    states = {"bulk": rig.flat.copy(), "timestep": 1,
              "listeners": {"mass": {"cell_mass": rig.masses["cell_mass"]}}}
    base_out = base.update(states, interval=1)
    # distilled: the SAME adapter wiring the composite uses.
    ad = adapt_process(make_homeostasis_process(proc_name, rig.bundle, rig.core, rig.seed),
                       rig.index, input_map=imap, const_inputs=const, output_map=omap)
    prop = ad.propose(copy.deepcopy(rig.snap))
    lp = [tuple(v) for v in omap.values()]
    # equilibrium's reaction_rates is a single leaf path under listeners.
    return _ht_views(base_out, prop, rig.index, lp), base_out


def _ht_rna_degradation(rig):
    from viva_ecoli_core.composites._helpers import _make_instance
    from viva_ecoli_core.library.distilled_adapter import (
        adapt_partitioned_process, reconcile_partitioned_tick)
    from viva_ecoli_core.library.txtl_wiring import _make_rna_degradation, _rna_degradation_io
    from viva_ecoli_core.steps.allocator import Allocator
    imap, const, omap = _rna_degradation_io()
    lp = [tuple(v) for v in omap.values() if v[0] == "listeners"]
    # distilled: solo reconcile_partitioned_tick (grant = min(demand, pool)).
    dad = adapt_partitioned_process(_make_rna_degradation(rig.bundle, rig.core, rig.seed),
                                    rig.index, input_map=imap, const_inputs=const,
                                    output_map=omap)
    res = reconcile_partitioned_tick([dad], copy.deepcopy(rig.snap), rig.index)
    # baseline: requester -> allocator_2 -> evolver (solo): evolver sees
    # ``bulk := allocation`` (0 at unrequested molecules) -- the same view the
    # distilled substrate now feeds, so no matched-view workaround is needed.
    from bigraph_schema import deep_merge
    name = "ecoli-rna-degradation"
    bad = adapt_partitioned_process(
        _make_rna_degradation(rig.bundle, rig.core, rig.seed),
        rig.index, input_map=imap, const_inputs=const, output_map=omap)
    req = bad.request(copy.deepcopy(rig.snap))
    alloc = _make_instance(Allocator, {
        "molecule_names": list(rig.flat["id"]), "process_names": [name],
        "custom_priorities": {}, "seed": rig.seed}, rig.core)
    aout = alloc.update({
        "bulk": rig.flat.copy(),
        "request": {name: {"bulk": [(req.req_idx, req.demand[req.req_idx])]}},
        "allocator_rng": np.random.RandomState(rig.seed),
        "listeners": {"atp": {"atp_requested": np.zeros(1, int),
                              "atp_allocated_initial": np.zeros(1, int)}}})
    col = np.asarray(aout["allocate"][name]["bulk"], dtype=np.int64)
    st = req.states
    bulk = st["bulk"].copy()
    bulk["count"] = col.astype(bulk["count"].dtype)
    st["bulk"] = bulk
    if req.nonbulk:
        st = deep_merge(st, req.nonbulk)
    base_out = dict(bad.proc.evolve_state(bad.timestep, st))
    if "listeners" in (req.nonbulk or {}) and "listeners" in base_out:
        base_out["listeners"] = deep_merge(base_out["listeners"],
                                           req.nonbulk["listeners"])
    views = _ht_views(base_out, res["proposals"][0], rig.index, lp, unique_key="RNAs")
    grant, demand, pool = res["grants"][0], res["demands"][0], res["pool"]
    extra = {"grant_matches_min_demand_pool": bool(
        np.array_equal(grant, np.minimum(demand, pool))),
        "baseline_alloc_matches_distilled_grant": bool(
            np.array_equal(col[req.req_idx], grant[req.req_idx]))}
    return views, base_out, extra


def compare_homeostasis_turnover_single_tick(seed, cache_dir="out/cache") -> dict:
    """Single-tick (t=0) parity of the 4 Rung-3a processes vs baseline.

    Returns ``{"meta", "processes": {name: {"observables": {obs: {max_abs, n,
    n_diverged, integer, baseline_absmax}}, "activity": {...}}}}``. ``activity``
    holds BASELINE-side magnitudes (n bulk molecules changed, sum |delta|, etc.)
    so a caller can assert the comparison is non-vacuous. Scope: t=0 only, with
    cell_mass frozen at the baseline t=0 value (see section note); no multi-tick
    claim. rna_maturation substrates (unprocessed rRNA + maturation enzymes) are
    seeded to 10 on both paths because the cached state may hold none.
    """
    out = {"meta": {"seed": seed, "scope": "single tick at t=0; cell_mass frozen",
                    "float_rel_eps": FLOAT_REL_EPS}, "processes": {}}
    for name in ("equilibrium", "two_component_system", "rna_maturation"):
        rig = _HtRig(seed, cache_dir)
        (bo, do), base_out = _ht_homeostasis(name, rig)
        out["processes"][name] = {"observables": _ht_diverge(bo, do),
                                  "activity": _ht_activity(bo)}
    rig = _HtRig(seed, cache_dir)
    (bo, do), base_out, extra = _ht_rna_degradation(rig)
    act = _ht_activity(bo)
    act.update(extra)
    out["processes"]["rna_degradation"] = {"observables": _ht_diverge(bo, do),
                                           "activity": act}
    return out


def _ht_activity(bo):
    d = bo["bulk_delta"]
    act = {"n_bulk_changed": int((d != 0).sum()), "sum_abs_bulk_delta": int(np.abs(d).sum())}
    for k, v in bo.items():
        if k.startswith("listener:") and v is not None:
            act[k] = float(np.abs(np.asarray(v, float)).sum())
    return act


def cooldraw_probe(seed, cache_dir="out/cache") -> dict:
    """Do the homeostasis processes co-draw a shared molecule below its pool?
    If the summed draw per molecule is < pool the reconcile allocator never
    scales, so distilled's flat reconcile adds no divergence baseline lacks
    (baseline runs them as plain Steps with no allocator). Returns ``rows`` for
    molecules drawn (negative delta) by >=2 of the three, plus ``by_pair``.
    MEASURED at t=0 (rna_maturation substrates seeded to 10): equilibrium and
    rna_maturation share NO drawn molecule (maturation draws PPI + unprocessed
    RNAs; NMPs/PROTON are products), so that pair is trivially sub-pool;
    equilibrium x two_component_system DO co-draw and one molecule
    (PHOR-CPLX[c], pool 8 vs draw 15) exceeds its pool -- reported, not hidden.
    """
    from viva_ecoli_core.types.reconcile_store import allocate_draws
    deltas = {}
    for name in ("equilibrium", "two_component_system", "rna_maturation"):
        rig = _HtRig(seed, cache_dir)
        (bo, _do), _ = _ht_homeostasis(name, rig)
        deltas[name] = bo["bulk_delta"]
    pool = rig.flat["count"].astype(np.int64)
    ids = rig.flat["id"]
    draws = {n: np.where(d < 0, -d, 0) for n, d in deltas.items()}
    ncons = sum((d > 0).astype(int) for d in draws.values())
    shared = np.flatnonzero(ncons >= 2)
    rows = []
    for g in shared:
        contrib = [(n, int(draws[n][g])) for n in draws if draws[n][g] > 0]
        total = sum(v for _, v in contrib)
        grants = allocate_draws(int(pool[g]), [(-v, 1.0) for _, v in contrib])
        rows.append({"id": str(ids[g]), "pool": int(pool[g]), "draws": dict(contrib),
                     "total_draw": total, "frac_of_pool": total / max(int(pool[g]), 1),
                     "scaled": any(a != v for a, (_, v) in zip(grants, contrib))})
    by_pair = {}
    for a, b in (("equilibrium", "rna_maturation"),
                 ("equilibrium", "two_component_system"),
                 ("two_component_system", "rna_maturation")):
        # co-draw of the PAIR only: both draw g, summed vs pool.
        pr = []
        for g in np.flatnonzero((draws[a] > 0) & (draws[b] > 0)):
            tot = int(draws[a][g] + draws[b][g])
            pr.append({"id": str(ids[g]), "pool": int(pool[g]), "total_draw": tot,
                       "scaled": tot > int(pool[g])})
        by_pair[f"{a}+{b}"] = {"n_shared": len(pr), "rows": pr,
                               "any_scaled": any(r["scaled"] for r in pr)}
    return {"n_shared": len(rows), "rows": rows, "by_pair": by_pair,
            "max_frac_of_pool": max((r["frac_of_pool"] for r in rows), default=0.0),
            "any_scaled": any(r["scaled"] for r in rows),
            "own_draw_counts": {n: int((d > 0).sum()) for n, d in draws.items()}}


# --------------------------------------------------------------------------
# Rung 3b Task 4: regulation + replication single-tick parity
# --------------------------------------------------------------------------
#
# tf_unbinding / tf_binding / chromosome_replication / chromosome_structure are
# plain EcoliSteps in baseline (no partition/allocate wrapper), so the baseline
# reference is the standalone process ``update`` on a hand-built FULL-count
# state, identically seeded. The distilled path is the SAME adapter + io maps the
# composite builds (``regulation_io`` / ``replication_io`` / ``structure_io``).
# Both sides call the same process class, so what this measures is the wiring
# (input reads, const inputs, output routing, bulk-triple translation) -- not the
# process arithmetic.
#
# Scope / honesty:
#   * t=0 only, boundary.cell_mass FROZEN at the baseline t=0 value (or, for the
#     replication gate-fires state, a FORCED raised value). No multi-tick claim.
#   * Replication initiation is FORCED (raised cell_mass + mechanistic subunits
#     set to exactly 6n/2n), not emergent: the frozen-mass composite never reaches
#     the gate on its own.
#   * The cached t=0 state already carries bound TFs on promoters (607), so
#     tf_unbinding releases real TFs and tf_binding re-draws occupancy with no
#     forcing. tf_binding's NET bulk delta is 0 at t=0 (it sees bound TFs in
#     bulk_total, so it only redistributes them); the bound_TF change is the
#     non-vacuous observable there.
#   * chromosome_structure's collision listeners are written-but-undeclared and
#     NOT routed in the composite; it is compared on its unique-store effects
#     (deletes / fork-doubling adds / sets) and bulk recycle only.

RR_PROCESSES = ("tf_unbinding", "tf_binding",
                "chromosome_replication[gate_fires]",
                "chromosome_replication[gate_unmet]",
                "chromosome_structure[forced_collision]")


class _RrRig(_HtRig):
    """t=0 matched state exposing ALL unique stores for the Rung-3b processes."""

    UNIQ = ("promoter", "gene", "DnaA_box", "oriC", "active_replisome",
            "chromosome_domain", "full_chromosome", "active_RNAP", "RNA",
            "active_ribosome")

    def __init__(self, seed, cache_dir):
        super().__init__(seed, cache_dir, seed_maturation=False)
        from viva_ecoli_core.composites._distilled_state import unique_store
        self.U = {m: unique_store(self.state, m) for m in self.UNIQ}
        self.snap["unique"] = dict(self.U)

    def refresh(self):
        self.flat = gather_flat(self.stores, self.index)

    def set_bulk(self, ids, value):
        from viva_ecoli_core.library.schema import bulk_name_to_idx
        gi = np.atleast_1d(bulk_name_to_idx(list(ids), self.flat["id"]))
        for g in gi:
            k = self.index.keys[self.index.store_of[g]]
            self.stores[k]["count"][int(self.index.local_idx[g])] = value
        self.refresh()

    def set_cell_mass(self, m):
        self.state["boundary"]["cell_mass"] = m


def _rr_flatten(d, prefix=""):
    out = {}
    if isinstance(d, dict):
        for k in sorted(d, key=str):
            out.update(_rr_flatten(d[k], f"{prefix}.{k}" if prefix else str(k)))
    elif d is not None:
        try:
            out[prefix] = np.asarray(d)
        except Exception:  # pragma: no cover
            pass
    return out


def _rr_baseline_states(name, rig, extra=None):
    snap = copy.deepcopy(rig.snap)
    U = snap["unique"]
    s = {"bulk": rig.flat.copy(), "timestep": 1, "global_time": 0.0,
         "next_update_time": 1.0}
    if name in ("tf_unbinding", "tf_binding"):
        s["promoters"] = U["promoter"]
        if name == "tf_binding":
            s["bulk_total"] = s["bulk"]
            s["listeners"] = {"rna_synth_prob": {}}
    elif name == "chromosome_replication":
        s.update(active_replisomes=U["active_replisome"], oriCs=U["oriC"],
                 chromosome_domains=U["chromosome_domain"],
                 full_chromosomes=U["full_chromosome"],
                 listeners={"mass": {"cell_mass": rig.state["boundary"]["cell_mass"]}},
                 environment=copy.deepcopy(rig.state["environment"]))
    else:  # chromosome_structure
        s.update(active_replisomes=U["active_replisome"], oriCs=U["oriC"],
                 chromosome_domains=U["chromosome_domain"],
                 active_RNAPs=U["active_RNAP"], RNAs=U["RNA"],
                 active_ribosome=U["active_ribosome"],
                 full_chromosomes=U["full_chromosome"], promoters=U["promoter"],
                 DnaA_boxes=U["DnaA_box"], genes=U["gene"],
                 listeners={"rnap_data": {"active_rnap_n_bound_ribosomes":
                                          np.zeros(0, dtype=int)}})
    return s


def _rr_make(name, rig):
    from viva_ecoli_core.library import regulation_wiring as rw
    from viva_ecoli_core.library import replication_wiring as pw
    if name in ("tf_unbinding", "tf_binding"):
        return rw.make_regulation_process(name, rig.bundle, rig.core, rig.seed)
    if name == "chromosome_replication":
        return pw.make_replication_process(rig.bundle, rig.core, rig.seed)
    return pw.make_structure_process(rig.bundle, rig.core, rig.seed)


def _rr_io(name, rig):
    from viva_ecoli_core.library import regulation_wiring as rw
    from viva_ecoli_core.library import replication_wiring as pw
    if name in ("tf_unbinding", "tf_binding"):
        return rw.regulation_io(rig.flat)[name]
    if name == "chromosome_replication":
        return (*pw.replication_io(), ())
    return (*pw.structure_io(), ())


def _rr_run(name, rig, tweak=None):
    """Run ``name`` on baseline (standalone) and distilled (adapter) paths.

    ``tweak(proc)`` is applied to BOTH process instances (e.g. mechanistic mode).
    Returns ``(bo, do, base_out)`` observable dicts + the raw baseline update.
    """
    from viva_ecoli_core.library.distilled_adapter import adapt_process
    base = _rr_make(name, rig)
    dproc = _rr_make(name, rig)
    if tweak:
        tweak(base)
        tweak(dproc)
    base_out = base.update(_rr_baseline_states(name, rig), interval=1)
    imap, const, omap, live = _rr_io(name, rig)
    ad = adapt_process(dproc, rig.index, input_map=imap, const_inputs=const,
                       output_map=omap, live_bulk_inputs=live or None)
    prop = ad.propose(copy.deepcopy(rig.snap))
    bo = {"bulk_delta": _flat_delta(base_out, rig.index.n_total)}
    do = {"bulk_delta": _flat_delta_from_proposal(prop, rig.index)}
    for src, dst in omap.items():
        bv = base_out
        for k in src:
            bv = bv.get(k) if isinstance(bv, dict) else None
        dv = prop.get(ad._out_port(dst))
        label = ".".join(src[-1:] if src[0] == "cell" else src)
        bf = _rr_flatten(bv, label)
        df = _rr_flatten(dv, label)
        for n in sorted(set(bf) | set(df)):
            bo[n], do[n] = bf.get(n), df.get(n)
    return bo, do, base_out, prop


def _rr_diverge(bo, do):
    out = _ht_diverge(bo, do)
    for r in out.values():
        r["rel"] = (r["max_abs"] / r["baseline_absmax"]
                    if r.get("baseline_absmax") else r["max_abs"])
    return out


def _rr_count(base_out, port, part):
    d = (base_out.get(port) or {}).get(part)
    if d is None:
        return 0
    if isinstance(d, dict):
        for v in d.values():
            return int(np.asarray(v).shape[0]) if np.ndim(v) else 1
        return 0
    return int(np.asarray(d).size)


def _rr_activity(name, rig, base_out):
    d = _flat_delta(base_out, rig.index.n_total)
    act = {"n_bulk_changed": int((d != 0).sum()),
           "sum_abs_bulk_delta": int(np.abs(d).sum())}
    if "promoters" in base_out and "set" in base_out["promoters"]:
        old = rig.U["promoter"]["bound_TF"]
        new = np.asarray(base_out["promoters"]["set"]["bound_TF"])
        act["n_bound_TF_changed"] = int((new != old).sum())
        act["bound_TF_total_before"] = int(old.sum())
        act["bound_TF_total_after"] = int(new.sum())
    for port in ("promoters", "oriCs", "active_replisomes", "chromosome_domains",
                 "full_chromosomes", "active_RNAPs", "RNAs", "active_ribosome",
                 "genes", "DnaA_boxes"):
        for part in ("set", "add", "delete"):
            n = _rr_count(base_out, port, part)
            if n:
                act[f"{port}.{part}"] = n
    return act


def _rr_replication_state(rig, fire):
    """Force (or not) the initiation gate. Returns the tweak for the processes."""
    mech = lambda p: setattr(p, "mechanistic_replisome", True)  # noqa: E731
    if fire:
        proc = _rr_make("chromosome_replication", rig)
        n = int(rig.U["oriC"]["_entryState"].sum())
        rig.set_cell_mass(1.0e5)
        rig.set_bulk(proc.replisome_trimers_subunits, 6 * n)
        rig.set_bulk(proc.replisome_monomers_subunits, 2 * n)
        # set_bulk wrote 6n to trimers then monomers; subunit ids are disjoint.
    return mech


def _rr_force_collision(rig, k=7):
    A = rig.U["active_RNAP"]
    live = np.flatnonzero(A["_entryState"].astype(bool) & (A["domain_index"] == 0))
    pick = live[::max(1, len(live) // k)][:k]
    A["coordinates"][pick] = 0
    # Domain 0 holds the UN-replicated region outside the forks (the window
    # between them lives on child domains), so at t=0 no domain-0 promoter / gene
    # / DnaA box lies in the fork window and fork-doubling would be vacuous. Move
    # a few of each to coordinate 0 (inside the window) so it fires.
    for m in ("promoter", "gene", "DnaA_box"):
        M = rig.U[m]
        rows = np.flatnonzero(M["_entryState"].astype(bool) & (M["domain_index"] == 0))
        M["coordinates"][rows[::max(1, len(rows) // k)][:k]] = 0
    return len(pick)


def compare_regulation_replication_single_tick(seed, cache_dir="out/cache") -> dict:
    """Single-tick (t=0) parity of tf_unbinding, tf_binding, chromosome_replication
    (gate-fires AND gate-unmet) and chromosome_structure (forced collision) vs
    baseline's standalone process.

    Returns ``{"meta", "processes": {name: {"observables": {obs: {max_abs, rel,
    n, n_diverged, integer, baseline_absmax}}, "activity": {...}}}}``. ``activity``
    holds BASELINE-side event counts so callers can assert non-vacuity. See the
    section note above for scope (t=0, frozen/forced cell_mass, FORCED initiation,
    structure compared on effects not unrouted collision listeners).
    """
    out = {"meta": {"seed": seed, "float_rel_eps": FLOAT_REL_EPS,
                    "scope": "single tick at t=0; cell_mass frozen (replication "
                             "gate-fires: cell_mass + subunits FORCED)"},
           "processes": {}}

    def rec(label, name, rig, tweak=None):
        bo, do, base_out, _ = _rr_run(name, rig, tweak)
        out["processes"][label] = {"observables": _rr_diverge(bo, do),
                                   "activity": _rr_activity(name, rig, base_out)}
        return bo, base_out

    rig = _RrRig(seed, cache_dir)
    rec("tf_binding", "tf_binding", rig)
    rig = _RrRig(seed, cache_dir)
    rec("tf_unbinding", "tf_unbinding", rig)
    rig = _RrRig(seed, cache_dir)
    tweak = _rr_replication_state(rig, fire=True)
    rec("chromosome_replication[gate_fires]", "chromosome_replication", rig, tweak)
    rig = _RrRig(seed, cache_dir)
    tweak = _rr_replication_state(rig, fire=False)
    rec("chromosome_replication[gate_unmet]", "chromosome_replication", rig, tweak)
    rig = _RrRig(seed, cache_dir)
    n_forced = _rr_force_collision(rig)
    rec("chromosome_structure[forced_collision]", "chromosome_structure", rig)
    out["processes"]["chromosome_structure[forced_collision]"]["activity"][
        "n_forced_rnaps"] = n_forced
    return out


def dntp_contention_probe(seed, cache_dir="out/cache") -> dict:
    """chromosome_replication dNTP demand vs pool in BOTH gate states.

    Replication reads dNTPs FULL (direct-propose, no request/allocate), draws
    ``dNtpsUsed`` and writes ``-dNtpsUsed`` with ``+PPi = sum(dNtpsUsed)``. If the
    flat reconcile allocator ever scaled the dNTP draw below demand while PPi was
    not scaled, polymerization stoichiometry would break. The allocator only
    scales a molecule whose summed draw exceeds its pool, so the probe reports
    demand vs pool per dNTP; ``stays_subpool`` is True iff every demand <= pool.
    Caveat: this is scoped to replication ALONE at t=0; a co-drawer of dNTPs in a
    later rung (none exists in Rung 3b) would need re-probing.
    """
    from viva_ecoli_core.library.schema import bulk_name_to_idx
    from viva_ecoli_core.types.reconcile_store import allocate_draws
    res = {}
    for label, fire in (("gate_fires", True), ("gate_unmet", False)):
        rig = _RrRig(seed, cache_dir)
        tweak = _rr_replication_state(rig, fire)
        bo_do = _rr_run("chromosome_replication", rig, tweak)
        proc = _rr_make("chromosome_replication", rig)
        ids = rig.flat["id"]
        dn = np.atleast_1d(bulk_name_to_idx(list(proc.dntps), ids))
        ppi = int(np.atleast_1d(bulk_name_to_idx(proc.ppi, ids))[0])
        d = bo_do[0]["bulk_delta"]
        pool = rig.flat["count"].astype(np.int64)[dn]
        demand = np.where(d[dn] < 0, -d[dn], 0).astype(np.int64)
        grants = [allocate_draws(int(pl), [(-int(dm), 1.0)])[0]
                  for pl, dm in zip(pool, demand)]
        res[label] = {
            "dntp_ids": [str(i) for i in ids[dn]],
            "demand": demand.tolist(), "pool": pool.tolist(),
            "frac_of_pool": (demand / np.maximum(pool, 1)).tolist(),
            "ppi_delta": int(d[ppi]), "sum_demand": int(demand.sum()),
            "ppi_equals_sum_demand": int(d[ppi]) == int(demand.sum()),
            "grants_equal_demand": [int(g) == int(dm) for g, dm in zip(grants, demand)],
            "stays_subpool": bool((demand <= pool).all()),
        }
    return res
