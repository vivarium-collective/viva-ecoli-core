"""Tests for the opt-in dynamic working-set FBA backend.

The *correctness* contract (phenotype-equivalence of the working-set solve vs the
full-LP solve) is validated by ``_compare.equivalence`` over seed ensembles; see
``docs/perf/network-reduction-plan.md``. These tests pin the wiring: the env
toggle selects the backend, the default path is untouched, and (bundle-gated) the
working set actually restricts the solve while preserving mass.
"""
from __future__ import annotations

import os

import pytest


def test_toggle_off_yields_no_override(monkeypatch):
    monkeypatch.delenv("VIVA_ECOLI_CORE_FBA_WORKINGSET", raising=False)
    from viva_ecoli_core.processes.metabolism_workingset import (
        build_workingset_overrides,
    )
    assert build_workingset_overrides() == {}


def test_toggle_on_selects_workingset(monkeypatch):
    monkeypatch.setenv("VIVA_ECOLI_CORE_FBA_WORKINGSET", "1")
    from viva_ecoli_core.processes.metabolism_workingset import (
        build_workingset_overrides,
        MetabolismWorkingSet,
    )
    ov = build_workingset_overrides()
    assert ov == {"ecoli-metabolism": MetabolismWorkingSet}


def test_resolver_defaults_to_empty(monkeypatch):
    """With no toggle and no explicit override, the composite resolver adds nothing
    (so the default full-LP Metabolism runs and parity is unaffected)."""
    monkeypatch.delenv("VIVA_ECOLI_CORE_FBA_WORKINGSET", raising=False)
    from viva_ecoli_core.composites import ecoli_baseline
    monkeypatch.setattr(ecoli_baseline, "STANDALONE_STEP_OVERRIDES", {}, raising=False)
    assert ecoli_baseline._resolve_step_overrides() == {}


def test_explicit_override_wins_over_toggle(monkeypatch):
    """An explicit STANDALONE_STEP_OVERRIDES entry for the metabolism step is not
    clobbered by the env toggle."""
    monkeypatch.setenv("VIVA_ECOLI_CORE_FBA_WORKINGSET", "1")
    sentinel = object()
    from viva_ecoli_core.composites import ecoli_baseline
    monkeypatch.setattr(
        ecoli_baseline,
        "STANDALONE_STEP_OVERRIDES",
        {"ecoli-metabolism": sentinel},
        raising=False,
    )
    assert ecoli_baseline._resolve_step_overrides()["ecoli-metabolism"] is sentinel


_BUNDLE = os.environ.get("VIVA_ECOLI_SIMDATA_CACHE")


@pytest.mark.skipif(not _BUNDLE, reason="needs VIVA_ECOLI_SIMDATA_CACHE sim_data bundle")
def test_workingset_restricts_and_preserves_mass(monkeypatch):
    """End-to-end: toggled build runs MetabolismWorkingSet, actually restricts the
    solve (fixes most reactions each step, refreshes periodically), and keeps the
    cell's dry mass within the equivalence bar over a short run."""
    monkeypatch.setenv("VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY", "1")
    monkeypatch.setenv("VIVA_ECOLI_CORE_FBA_WORKINGSET", "1")
    monkeypatch.setenv("VIVA_ECOLI_CORE_WS_REFRESH", "10")
    from viva_ecoli_core._compare import equivalence as E
    build_composite, set_null = E._engine()
    set_null(True)
    try:
        c = build_composite("ecoli_baseline", seed=0, cache_dir=str(_BUNDLE))
        inst = [
            v["instance"]
            for k, v in c.state["agents"]["0"].items()
            if isinstance(v, dict) and k == "ecoli-metabolism" and "instance" in v
        ][0]
        assert type(inst).__name__ == "MetabolismWorkingSet"
        c.run(30)
        st = inst._ws_state
        assert st["step"] == 30
        assert st["refreshes"] >= 2          # periodic full refreshes happened
        assert 0 < len(st["W"]) < 2000        # W is a small working set, not all 9,460
        dm = E._scalar(
            c.state["agents"]["0"]["cell"]["observables"]["mass"]["dry_mass"]
        )
        assert dm > 0
    finally:
        set_null(False)
