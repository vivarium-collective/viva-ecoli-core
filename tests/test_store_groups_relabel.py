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

from viva_ecoli_core.composites.store_groups import _apply_store_groups, STORE_GROUPS


def test_relocates_single_data_store():
    arr = np.arange(3)
    cell_state = {"bulk": arr}
    _apply_store_groups(cell_state)
    assert "bulk" not in cell_state
    assert cell_state["cell"]["molecules"] is arr  # same object, moved


def test_merges_multiple_stores_under_one_group():
    cell_state = {"bulk": np.arange(2), "listeners": {"mass": {"cell_mass": 1.0}},
                  "unique": {"RNA": {}}}
    _apply_store_groups(cell_state)
    assert set(cell_state["cell"]) == {"molecules", "observables", "unique_molecules"}
    assert cell_state["cell"]["observables"]["mass"]["cell_mass"] == 1.0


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
