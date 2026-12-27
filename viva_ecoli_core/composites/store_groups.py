"""Biological grouping of the baseline store hierarchy — annotation ONLY.

This is the interpretable "reads as biology, not plumbing" grouping distilled
from the retired ``biological`` composite (see git history: composites/
biological.py + _remap.py, and docs/superpowers/specs/
2026-06-13-biological-composite-design.md). The ``biological`` composite applied
this map as a *path relabel*, which changed the emitted store paths and so broke
downstream analyses. This module keeps only the **grouping knowledge** as
metadata: baseline's emitted paths stay flat (``global_time``/``bulk``/
``listeners``/…), and display tools (Composite Explorer, loom) can render the
flat stores grouped biologically without moving any data.

``STORE_GROUPS`` maps each top-level baseline store to the biological group path
it belongs under. It is exposed as ``metadata['store_groups']`` on the baseline
generator; nothing in the simulation reads it.
"""
from __future__ import annotations

# top-level baseline store -> biological group path (compartment -> molecular class).
# Coordination/clock stores group under machinery/ and clock/ so the cell/ subtree
# reads as biology. This is the Phase-1 grouping: `bulk` and `unique` are grouped
# WHOLE (not split per-molecule) — see UNIQUE_GROUPS_PHASE2 for the deferred split.
STORE_GROUPS: dict[str, tuple[str, ...]] = {
    "bulk":                ("cell", "molecules"),
    "unique":              ("cell", "unique_molecules"),
    "listeners":           ("cell", "observables"),
    "ppgpp_state":         ("cell", "regulation", "ppgpp_state"),
    "attenuation_config":  ("cell", "regulation", "attenuation_config"),
    "boundary":            ("environment", "boundary"),
    "environment":         ("environment", "media"),
    "exchange":            ("environment", "exchange"),
    "process":             ("machinery", "process"),
    "allocator_rng":       ("machinery", "allocator_rng"),
    "process_state":       ("machinery", "process_state"),
    "next_update_time":    ("machinery", "next_update_time"),
    "request":             ("machinery", "request"),
    "allocate":            ("machinery", "allocate"),
    "pinned_flux_targets": ("machinery", "pinned_flux_targets"),
    "global_time":         ("clock", "global_time"),
    "timestep":            ("clock", "timestep"),
    "divide":              ("clock", "divide"),
    "division_threshold":  ("clock", "division_threshold"),
}

# Deferred Phase-2 refinement: split the monolithic `unique` store's molecules
# into chromosome / transcription / translation groups (with biological renames,
# e.g. active_RNAP -> rna_polymerases). Reference only — not applied. Realising
# this needs the per-molecule store split (same gate as splitting `bulk`), which
# is a genuine schema change, not a grouping annotation.
UNIQUE_GROUPS_PHASE2: dict[str, tuple[str, ...]] = {
    "full_chromosome":     ("cell", "chromosome", "full_chromosome"),
    "chromosome_domain":   ("cell", "chromosome", "chromosome_domain"),
    "oriC":                ("cell", "chromosome", "oriC"),
    "DnaA_box":            ("cell", "chromosome", "DnaA_box"),
    "chromosomal_segment": ("cell", "chromosome", "chromosomal_segment"),
    "gene":                ("cell", "chromosome", "gene"),
    "active_replisome":    ("cell", "chromosome", "active_replisome"),
    "active_RNAP":         ("cell", "transcription", "rna_polymerases"),
    "RNA":                 ("cell", "transcription", "transcripts"),
    "promoter":            ("cell", "transcription", "promoters"),
    "active_ribosome":     ("cell", "translation", "ribosomes"),
}


def group_of(store: str) -> tuple[str, ...] | None:
    """Biological group path for a top-level baseline store, or None if ungrouped."""
    return STORE_GROUPS.get(store)


def _remap_wire(wire):
    """Rewrite one topology wire's path root to its biological group, recursively.

    A wire is either a path (list/tuple of segments) or a nested ``{port: wire}``
    dict. A path whose FIRST segment names a top-level store in ``STORE_GROUPS`` is
    rebased under that store's biological path; the remaining segments are kept.
    Paths rooted at ``..`` (document-upward) or at a non-store token (flow/layer
    tokens, process-internal stores) are returned unchanged. Pure: builds new
    paths, never mutates in place.
    """
    if isinstance(wire, dict):
        return {port: _remap_wire(sub) for port, sub in wire.items()}
    if isinstance(wire, (list, tuple)) and wire:
        root = wire[0]
        group = STORE_GROUPS.get(root) if isinstance(root, str) else None
        if group is not None:
            return list(group) + list(wire[1:])
        return list(wire)
    return wire


def _is_edge(value) -> bool:
    """True if a cell_state value is a process/step/emitter EDGE (not a data store).

    Edges carry wiring/identity keys; data stores (``bulk`` arrays, the nested
    ``listeners`` dict, scalar ``global_time``) carry none of them.
    """
    return isinstance(value, dict) and any(
        k in value for k in ("inputs", "outputs", "address", "instance", "_type"))


def _nest(root: dict, path: tuple[str, ...], value) -> None:
    """Splice ``value`` into ``root`` at the biological ``path``, creating dicts.

    Merges into existing intermediate groups (so ``bulk`` and ``listeners`` can
    both land under ``cell``). Raises on a collision at the leaf.
    """
    node = root
    for seg in path[:-1]:
        existing = node.get(seg)
        if existing is None:
            existing = node[seg] = {}
        elif not isinstance(existing, dict):
            raise ValueError(
                f"store-group relabel collision: {seg!r} is both a store and a group")
        node = existing
    leaf = path[-1]
    if leaf in node:
        raise ValueError(f"store-group relabel collision at {'.'.join(path)!r}")
    node[leaf] = value


def _apply_store_groups(cell_state: dict) -> dict:
    """Relabel a baseline ``cell_state`` to the biological store hierarchy, in place.

    Two pure-relabel passes keyed off :data:`STORE_GROUPS`:

    1. **Wires** — every edge's ``inputs``/``outputs`` wires are rebased so a path
       rooted at a flat store (``['listeners','mass']``) points at the biological
       path (``['cell','observables','mass']``).
    2. **Stores** — every top-level flat data store (``bulk``, ``listeners``, …) is
       popped and re-nested under its biological group, merging shared parents.

    Same objects, same values — only the paths move; numerics are untouched.
    Returns ``cell_state`` for convenience.
    """
    # Pass 1: remap wires on every edge (reads keys, mutates each edge's wires).
    for value in cell_state.values():
        if _is_edge(value):
            for side in ("inputs", "outputs"):
                wires = value.get(side)
                if isinstance(wires, dict):
                    value[side] = {port: _remap_wire(w) for port, w in wires.items()}

    # Pass 2: relocate flat data stores into the biological tree.
    for store in list(cell_state):
        group = STORE_GROUPS.get(store)
        if group is None:
            continue
        value = cell_state[store]
        if _is_edge(value):  # a process whose name collides with a store key — leave it
            continue
        del cell_state[store]
        _nest(cell_state, group, value)
    return cell_state
