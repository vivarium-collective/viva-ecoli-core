"""Unit tests for `_apply_store_groups` — the physical top-level store relabel.

`_apply_store_groups(cell_state)` rewrites a baseline cell_state IN PLACE so the
flat top-level data stores (`bulk`, `listeners`, `unique`, …) are nested under the
biological hierarchy of `STORE_GROUPS`, and every process/step/emitter edge's
`inputs`/`outputs` wires whose path root names such a store are rewritten to the
same biological path. It is a PURE RELABEL: same objects, same values — only the
paths move. Wires rooted at `..` (document-upward) or at a non-store token are
left untouched.
"""
from __future__ import annotations

import numpy as np

from viva_ecoli_core.composites.store_groups import (
    _apply_store_groups, STORE_GROUPS, UNIQUE_GROUPS_PHASE2, unique_molecule_wires)


def test_relocates_single_data_store():
    arr = np.arange(3)
    cell_state = {"bulk": arr}
    _apply_store_groups(cell_state)
    assert "bulk" not in cell_state
    assert cell_state["cell"]["molecules"] is arr  # same object, moved


def test_merges_multiple_stores_under_one_group():
    cell_state = {"bulk": np.arange(2), "listeners": {"mass": {"cell_mass": 1.0}}}
    _apply_store_groups(cell_state)
    assert "molecules" in cell_state["cell"] and "observables" in cell_state["cell"]
    assert cell_state["cell"]["observables"]["mass"]["cell_mass"] == 1.0


def test_splits_unique_store_per_molecule():
    arr_r, arr_p, arr_o = object(), object(), object()
    cell_state = {"unique": {"RNA": arr_r, "active_RNAP": arr_p, "oriC": arr_o}}
    _apply_store_groups(cell_state)
    assert "unique" not in cell_state
    assert cell_state["cell"]["transcription"]["transcripts"] is arr_r
    assert cell_state["cell"]["transcription"]["rna_polymerases"] is arr_p
    assert cell_state["cell"]["chromosome"]["oriC"] is arr_o


def test_remaps_per_molecule_unique_wire():
    cell_state = {
        "proc": {
            "address": "local:Proc",
            "inputs": {"transcripts": ["unique", "RNA"],
                       "rnaps": ["unique", "active_RNAP", "coordinates"]},
        },
    }
    _apply_store_groups(cell_state)
    ins = cell_state["proc"]["inputs"]
    assert ins["transcripts"] == ["cell", "transcription", "transcripts"]
    assert ins["rnaps"] == ["cell", "transcription", "rna_polymerases", "coordinates"]


def test_remaps_dict_unique_wire_for_whole_consumer():
    cell_state = {
        "counts": {
            "address": "local:Counts",
            "inputs": {"unique": unique_molecule_wires(["active_RNAP", "RNA"])},
        },
    }
    _apply_store_groups(cell_state)
    wire = cell_state["counts"]["inputs"]["unique"]
    # dict wire keyed by ORIGINAL molecule name -> biological path
    assert wire["active_RNAP"] == ["cell", "transcription", "rna_polymerases"]
    assert wire["RNA"] == ["cell", "transcription", "transcripts"]


def test_expands_whole_unique_wire_to_dict_over_present_molecules():
    # A whole-store ('unique',) consumer wire is expanded to a dict wire over
    # exactly the molecules present, each at its split biological path — so the
    # consumer reassembles states['unique'] unchanged after the split.
    cell_state = {
        "unique": {"RNA": object(), "active_ribosome": object()},
        "masslistener": {
            "address": "local:Mass",
            "inputs": {"unique": ["unique"]},
        },
    }
    _apply_store_groups(cell_state)
    wire = cell_state["masslistener"]["inputs"]["unique"]
    assert isinstance(wire, dict)
    assert wire["RNA"] == ["cell", "transcription", "transcripts"]
    assert wire["active_ribosome"] == ["cell", "translation", "ribosomes"]
    # only the molecules that were present, nothing invented
    assert set(wire) == {"RNA", "active_ribosome"}


def test_unique_molecule_wires_helper():
    assert unique_molecule_wires(["RNA", "oriC"]) == {
        "RNA": ("unique", "RNA"), "oriC": ("unique", "oriC")}
    # default = all mapped molecules
    assert set(unique_molecule_wires()) == set(UNIQUE_GROUPS_PHASE2)


def test_remaps_edge_input_output_wires():
    cell_state = {
        "proc": {
            "address": "local:Proc",
            "inputs": {"mass": ["listeners", "mass"], "global_time": ["global_time"]},
            "outputs": {"bulk": ["bulk"]},
        },
    }
    _apply_store_groups(cell_state)
    edge = cell_state["proc"]
    assert edge["inputs"]["mass"] == ["cell", "observables", "mass"]
    assert edge["inputs"]["global_time"] == ["clock", "global_time"]
    assert edge["outputs"]["bulk"] == ["cell", "molecules"]
    assert "proc" in cell_state  # edge keeps its top-level key


def test_leaves_document_upward_and_token_wires_untouched():
    cell_state = {
        "proc": {
            "address": "local:Proc",
            "inputs": {"agents": [".."], "_flow_in_1": ["_flow_token_0"]},
        },
    }
    _apply_store_groups(cell_state)
    assert cell_state["proc"]["inputs"]["agents"] == [".."]
    assert cell_state["proc"]["inputs"]["_flow_in_1"] == ["_flow_token_0"]


def test_remaps_nested_wire_dicts():
    cell_state = {
        "proc": {
            "address": "local:Proc",
            "inputs": {"ports": {"a": ["bulk"], "b": ["listeners", "x"]}},
        },
    }
    _apply_store_groups(cell_state)
    ports = cell_state["proc"]["inputs"]["ports"]
    assert ports["a"] == ["cell", "molecules"]
    assert ports["b"] == ["cell", "observables", "x"]


def test_relocates_three_level_group():
    cell_state = {"ppgpp_state": {"v": 1}}
    _apply_store_groups(cell_state)
    assert cell_state["cell"]["regulation"]["ppgpp_state"] == {"v": 1}
    assert STORE_GROUPS["ppgpp_state"] == ("cell", "regulation", "ppgpp_state")
