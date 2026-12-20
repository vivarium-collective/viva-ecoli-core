"""Focus the composite set 6 -> 4 (design doc
``docs/superpowers/specs/2026-12-19-focus-composites-and-perf-design.md``).

Fold 1: ``parca_prep`` -> ``parca`` via ``mode`` ("pipeline" default | "prep").
Fold 2: ``ecoli_population`` -> ``ecoli_baseline`` via ``mode``
        ("standard" default | "population").

The two folded modules keep their builder functions (as plain helpers) but lose
their ``@composite_generator`` registration, so the registry lists exactly the
four focused composites.
"""
import pytest

import viva_ecoli_core as vec
from viva_superpowers.composite_generator import _REGISTRY


def _own_composite_names():
    """Names registered by viva_ecoli_core itself.

    ``_REGISTRY`` is global across every installed bigraph package (spatio_flux,
    viva_munk, ...), so filter to this engine's own generators by module.
    """
    return {
        e.name for e in _REGISTRY.values()
        if (getattr(e, "module", "") or "").startswith("viva_ecoli_core")
    }


# --- registry shape ---------------------------------------------------------

def test_only_four_composites_registered():
    names = _own_composite_names()
    assert names == {"parca", "ecoli_baseline", "ecoli_colony", "vecoli"}, names


def test_folded_names_no_longer_resolve():
    for gone in ("parca_prep", "ecoli_population"):
        with pytest.raises(ValueError):
            vec.build_composite(gone)


# --- Fold 1: parca pipeline (default) vs prep -------------------------------

def test_parca_default_mode_is_pipeline():
    """Default build is unchanged: the 9-step structural pipeline, no prep marker."""
    c = vec.build_composite("parca")
    state = c.state
    assert "parca_prep" not in state
    # The 9 ParCa steps wire as tick_0..tick_8.
    assert "tick_0" in state and "tick_8" in state


def test_parca_prep_mode_returns_marker(monkeypatch):
    """mode='prep' delegates to resolve_or_build_parca and returns the
    pull-or-compute marker document (no ParCa steps)."""
    import viva_ecoli_core.composites.parca_prep as pp

    def _fake_resolve(engine, cache_dir, **kw):
        return {"status": "fresh", "path": f"/resolved/{engine}", "reason": ""}

    monkeypatch.setattr(pp, "resolve_or_build_parca", _fake_resolve)

    from viva_ecoli_core.workflow.parca_study import CANDIDATE_ENGINE

    c = vec.build_composite("parca", mode="prep", candidate_cache_dir="/tmp/cand")
    state = c.state
    assert "parca_prep" in state
    assert state["parca_prep"]["candidate"]["status"] == "fresh"
    assert state["parca_prep"]["candidate"]["path"] == f"/resolved/{CANDIDATE_ENGINE}"
    # A marker, not the pipeline.
    assert "tick_0" not in state


# --- Fold 2: ecoli_baseline standard (default) vs population ----------------

def test_baseline_mode_default_is_standard():
    from viva_ecoli_core.composites.ecoli_baseline import WCM_PARAMETERS
    assert WCM_PARAMETERS["mode"]["default"] == "standard"


def test_baseline_population_mode_dispatches(monkeypatch):
    """mode='population' delegates to the population builder, forwarding the
    population knobs. Calls the generator function directly so the dispatch is
    proven without a ParCa cache or the generator's emitter installation (the
    real baseline_population doc carries bulk/listeners; a stub does not)."""
    import viva_ecoli_core.composites.ecoli_population as ep
    from viva_ecoli_core.composites.ecoli_baseline import baseline

    captured = {}

    def _fake_population(core=None, **kw):
        captured.update(kw)
        return {"state": {"global_time": 0.0, "population": {"cell_count": 0.0}}}

    monkeypatch.setattr(ep, "baseline_population", _fake_population)

    doc = baseline(mode="population", seed=7, cells_per_agent=3.0)
    assert doc["state"]["population"] == {"cell_count": 0.0}
    assert captured["seed"] == 7
    assert captured["cells_per_agent"] == 3.0


def test_baseline_population_mode_rejects_batch():
    """Population mode is single-cell only; a batch request fails loud."""
    from viva_ecoli_core.composites.ecoli_baseline import baseline
    with pytest.raises(ValueError):
        baseline(mode="population", n_seeds=4)


def test_baseline_rejects_unknown_mode():
    with pytest.raises(ValueError):
        vec.build_composite("ecoli_baseline", mode="bogus")
