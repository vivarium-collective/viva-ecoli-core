"""Centralized TF-regulation wiring for ``ecoli_distilled`` (``with_regulation``).

``tf_unbinding`` and ``tf_binding`` are plain ``EcoliStep``s in baseline (NOT
partitioned), so they are wired as direct-propose proposers via ``adapt_process``
and see the FULL start-of-tick snapshot. Both SET ``promoters.bound_TF`` (+ the
promoter submass columns); neither adds/deletes promoters. This UNFREEZES
``bound_TF`` that ``transcript_initiation`` reads.

Layer placement (mirrors baseline):

* ``tf_unbinding`` -> its own EARLY layer (baseline L1), then a promoter flush so
  the zeroed ``bound_TF`` is COMMITTED before ``tf_binding`` reads it (otherwise
  binding would re-release the stale bound counts: double-release into bulk).
* ``tf_binding`` -> a layer AFTER homeostasis / BEFORE txtl initiation (baseline
  L3), then a promoter flush so initiation reads the new occupancy.

``bulk_total`` for tf_binding is the LIVE bulk snapshot (baseline topology maps
``bulk_total -> ("bulk",)``), fed through ``adapt_process(live_bulk_inputs=...)``
-- never a frozen t=0 copy (TF counts change as TFs bind/release).
"""

from __future__ import annotations

import copy

from viva_ecoli_core.composites._distilled_state import UNIQUE_COMPARTMENT, unique_store_path
from viva_ecoli_core.composites._helpers import _make_instance, make_edge
from viva_ecoli_core.library.config_resolver import resolve_config
from viva_ecoli_core.library.distilled_adapter import adapt_process, port_name
from viva_ecoli_core.library.distilled_unique_flush import UniqueFlushStep
from viva_ecoli_core.library.schema_types import UNIQUE_TYPES

REGULATION_PROCESSES = ("tf_unbinding", "tf_binding")
REGULATION_UNIQUE_MOLECULES = ("promoter",)

_CFG_KEYS = {"tf_unbinding": "ecoli-tf-unbinding", "tf_binding": "ecoli-tf-binding"}

_READ_ROOTS = {"unique": ("cell", UNIQUE_COMPARTMENT, "machinery"),
               "listeners": ("listeners",)}

# tf_binding listener outputs (names under listeners.rna_synth_prob); store types
# live in ``_distilled_state.REGULATION_LISTENER_LEAVES``.
RNA_SYNTH_PROB_LEAVES = ("p_promoter_bound", "n_promoter_bound",
                         "n_actual_bound", "n_available_promoters")


def regulation_io(flat_bulk=None):
    """``{name: (input_map, const_inputs, output_map, live_bulk_inputs)}``."""
    promoter_out = {("promoters",): unique_store_path("promoter")}
    rsp = lambda leaf: ("listeners", "rna_synth_prob", leaf)  # noqa: E731
    return {
        "tf_unbinding": (
            {("promoters",): ("unique", "promoter")}, {}, dict(promoter_out), ()),
        "tf_binding": (
            {("promoters",): ("unique", "promoter")},
            # no const inputs: TfBinding declares no listeners input since #903 (its update
            # never read one); it only WRITES listeners.rna_synth_prob, via the outputs below
            {},
            {**promoter_out, **{rsp(k): rsp(k) for k in RNA_SYNTH_PROB_LEAVES}},
            (("bulk_total",),),
        ),
    }


def _class(name):
    if name == "tf_unbinding":
        from viva_ecoli_core.processes.tf_unbinding import TfUnbinding as C
    else:
        from viva_ecoli_core.processes.tf_binding import TfBinding as C
    return C


def make_regulation_process(name, bundle, core, seed):
    from viva_ecoli_core.composites.ecoli_baseline import _derive_process_seed
    key = _CFG_KEYS[name]
    cfg = resolve_config(copy.deepcopy(bundle["configs"][key]))
    if "seed" in cfg or name == "tf_binding":
        cfg["seed"] = _derive_process_seed(seed, key)
    return _make_instance(_class(name), cfg, core)


def _promoter_flush_edge(state, name, core):
    stores, topo = {}, {}
    for mol in REGULATION_UNIQUE_MOLECULES:
        path = unique_store_path(mol)
        port = "__".join(path)
        stores[port] = UNIQUE_TYPES[mol]
        topo[port] = list(path)
    state[name] = make_edge(UniqueFlushStep(config={"stores": stores}, core=core), topo)


def _build_edge(state, name, bundle, core, seed, index, flat_bulk):
    imap, const, omap, live = regulation_io(flat_bulk)[name]
    proc = make_regulation_process(name, bundle, core, seed)
    adapter = adapt_process(proc, index, input_map=imap, const_inputs=const,
                            output_map=omap, live_bulk_inputs=live)
    topo = {port_name(k): ["cell", k[0], k[1]] for k in index.keys}
    for read in adapter.input_map.values():
        topo.setdefault(read[0], list(_READ_ROOTS[read[0]]))
    for dst in adapter.output_map.values():
        topo[adapter._out_port(dst)] = list(dst)
    state[name] = make_edge(adapter, topo)


def build_regulation_unbinding_layers(state, bundle, core, seed, index, flat_bulk):
    """Add tf_unbinding + its promoter flush; return ``[[unbinding], [flush]]``."""
    _build_edge(state, "tf_unbinding", bundle, core, seed, index, flat_bulk)
    _promoter_flush_edge(state, "tf_unbinding_flush", core)
    return [["tf_unbinding"], ["tf_unbinding_flush"]]


def build_regulation_binding_layers(state, bundle, core, seed, index, flat_bulk):
    """Add tf_binding + its promoter flush; return ``[[binding], [flush]]``."""
    _build_edge(state, "tf_binding", bundle, core, seed, index, flat_bulk)
    _promoter_flush_edge(state, "tf_binding_flush", core)
    return [["tf_binding"], ["tf_binding_flush"]]
