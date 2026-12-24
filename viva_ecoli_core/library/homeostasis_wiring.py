"""Centralized homeostasis wiring for ``ecoli_distilled`` (``with_homeostasis``).

equilibrium + two_component_system + rna_maturation are plain ``EcoliStep``s in
baseline (NOT PartitionedProcess; they handle full counts internally), so they
are wired as direct-propose proposers via ``adapt_process`` and see the FULL
start-of-tick snapshot. They run in their own EARLY layer (after the layer-0
proposers, before txtl / metabolism), mirroring baseline Layer 2.

equilibrium / TCS are stochastic -> seeded via ``_derive_process_seed``.
``listeners.mass.cell_mass`` is fed from ``boundary.cell_mass``. rna_maturation
reads full counts via ``bulk`` only (its ``bulk_total`` port is unused; it keeps
its ``_default``, so nothing is fed).
Their bulk deltas route through the reconcile_store; listener outputs are
last-write-wins ``overwrite`` leaves. No unique stores -> no flush needed.
"""

from __future__ import annotations

import copy

from viva_ecoli_core.composites._helpers import _make_instance, make_edge
from viva_ecoli_core.library.config_resolver import resolve_config
from viva_ecoli_core.library.distilled_adapter import adapt_process, port_name

HOMEOSTASIS_PROCESSES = ("equilibrium", "two_component_system", "rna_maturation")

_CFG_KEYS = {
    "equilibrium": "ecoli-equilibrium",
    "two_component_system": "ecoli-two-component-system",
    "rna_maturation": "ecoli-rna-maturation",
}

_CELL_MASS_IMAP = {("listeners", "mass", "cell_mass"): ("boundary", "cell_mass")}

_READ_ROOTS = {"boundary": ("boundary",), "listeners": ("listeners",),
               "environment": ("environment",)}


def homeostasis_io(flat_bulk):
    """``{name: (input_map, const_inputs, output_map)}`` — single source."""
    rates = ("listeners", "equilibrium_listener", "reaction_rates")
    rm = lambda leaf: ("listeners", "rna_maturation_listener", leaf)  # noqa: E731
    return {
        "equilibrium": (dict(_CELL_MASS_IMAP), {}, {rates: rates}),
        "two_component_system": (dict(_CELL_MASS_IMAP), {}, {}),
        "rna_maturation": (
            {},
            {},
            {rm(k): rm(k) for k in (
                "total_maturation_events", "total_degraded_ntps",
                "unprocessed_rnas_consumed", "mature_rnas_generated",
                "maturation_enzyme_counts")},
        ),
    }


def _class(name):
    if name == "equilibrium":
        from viva_ecoli_core.processes.equilibrium import Equilibrium as C
    elif name == "two_component_system":
        from viva_ecoli_core.processes.two_component_system import TwoComponentSystem as C
    else:
        from viva_ecoli_core.processes.rna_maturation import RnaMaturation as C
    return C


def make_homeostasis_process(name, bundle, core, seed):
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    key = _CFG_KEYS[name]
    cfg = resolve_config(copy.deepcopy(bundle["configs"][key]))
    if "seed" in cfg:
        cfg["seed"] = _derive_process_seed(seed, key)
    return _make_instance(_class(name), cfg, core)


def build_homeostasis_edges(state, bundle, core, seed, index, flat_bulk):
    """Add the 3 edges to ``state``; return the ordered layer (list of names).
    ``state['boundary']`` must carry cell_mass (caller sets it)."""
    io = homeostasis_io(flat_bulk)
    names = []
    for name in HOMEOSTASIS_PROCESSES:
        imap, const, omap = io[name]
        proc = make_homeostasis_process(name, bundle, core, seed)
        adapter = adapt_process(proc, index, input_map=imap,
                                const_inputs=const, output_map=omap)
        topo = {port_name(k): ["cell", k[0], k[1]] for k in index.keys}
        for read in adapter.input_map.values():
            topo.setdefault(read[0], list(_READ_ROOTS[read[0]]))
        for dst in adapter.output_map.values():
            topo[adapter._out_port(dst)] = list(dst)
        state[name] = make_edge(adapter, topo)
        names.append(name)
    return names
