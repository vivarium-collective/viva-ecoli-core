"""Division daughters must share the MOTHER's store layout.

Regression for the colony division crash: the inner Division step rebuilds each
daughter FLAT (``baseline(biological_layout=False)`` + flat overlays) and then,
in a biological composite, relabels it to the biological STORE_GROUPS layout so
every generation matches the biological mother. In the EcoliWCM *colony*
sub-cell the mother is FLAT (``biological_layout=False``), but the Division step
used to relabel the daughter biological ANYWAY. A biological daughter added to
the flat inner agents map realizes its flat ``bulk`` store to the empty default,
so the colony carry (``workflow/lineage._carry_of_daughter`` reads the flat
``CORE_DIVISIBLE_KEYS``) snapshots ``[]`` and ``apply_carry_state`` overwrites
the rebuilt daughter's good bulk — ``TypeError: list indices must be integers or
slices, not str`` at the daughter's first tick.

The fix gates the relabel on ``biological_layout`` (``Division._biological_layout``,
applied by ``_finish_daughter_layout``). These tests pin that gate directly,
without the ParCa cache.
"""
from __future__ import annotations

import numpy as np

from viva_ecoli_core.steps.division import Division
from viva_ecoli_core.library.division import CORE_DIVISIBLE_KEYS


def _flat_daughter():
    """A freshly-built, FLAT daughter cell as it looks right after the divided
    bulk/unique/environment/boundary overlays, before the layout step."""
    return {
        "bulk": np.array([(b"A", 5), (b"B", 7)], dtype=[("id", "S1"), ("count", "i8")]),
        "unique": {"RNA": np.arange(3)},
        "environment": {"media_id": "minimal"},
        "boundary": {"x": 1.0},
        "listeners": {"mass": {"dry_mass": 0.0, "cell_mass": 0.0}},
    }


def test_flat_composite_daughter_stays_flat():
    div = Division.__new__(Division)
    div._biological_layout = False
    agent = _flat_daughter()
    div._finish_daughter_layout(agent)
    # No biological relabel: flat stores stay at their flat keys, no cell/ tree.
    assert "cell" not in agent
    assert "bulk" in agent and "unique" in agent and "boundary" in agent


def test_flat_daughter_keeps_divided_bulk_for_colony_carry():
    """The exact read the colony carry does must see the real divided array."""
    div = Division.__new__(Division)
    div._biological_layout = False
    agent = _flat_daughter()
    divided_bulk = agent["bulk"]
    div._finish_daughter_layout(agent)
    # _carry_of_daughter: carry = {k: dcell.get(k) for k in CORE_DIVISIBLE_KEYS}
    carry = {k: agent.get(k) for k in CORE_DIVISIBLE_KEYS}
    assert carry["bulk"] is divided_bulk          # the real array, NOT [] / None
    assert carry["bulk"]["count"].sum() == 12     # usable as a structured array


def test_biological_composite_daughter_is_relabeled():
    div = Division.__new__(Division)
    div._biological_layout = True
    agent = _flat_daughter()
    divided_bulk = agent["bulk"]
    div._finish_daughter_layout(agent)
    # Biological relabel applied exactly as for the single-cell mother.
    assert "bulk" not in agent
    assert agent["cell"]["molecules"] is divided_bulk   # same object, moved
    assert "observables" in agent["cell"]                # listeners moved too


def test_initialize_defaults_biological_layout_true():
    div = Division.__new__(Division)
    div.initialize({})
    assert div._biological_layout is True


def test_initialize_reads_biological_layout_false():
    div = Division.__new__(Division)
    div.initialize({"biological_layout": False})
    assert div._biological_layout is False
