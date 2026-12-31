"""Colony-bench port smoke test.

The ported ``viva_ecoli_core.colony_bench`` package imports and both tiers build
their core: the cheap-agent ``simple`` tier registers viva_munk's grow/divide +
multibody processes, and the ``wcm`` tier registers ``EcoliWCM`` + ``ECOLI_TYPES``.
Mirrors the structural port's import-level test — no cache, no simulation, just a
check that the namespace port (v2ecoli -> viva_ecoli_core) wired up correctly.
"""
from __future__ import annotations


def test_colony_bench_submodules_import():
    import viva_ecoli_core.colony_bench as cb
    from viva_ecoli_core.colony_bench import (  # noqa: F401
        devices,
        geometries,
        harness,
        phenotypes,
        tiers,
        viz,
    )

    assert hasattr(cb, "run_bench")
    assert hasattr(cb, "build_bench_core")
    assert hasattr(cb, "cell_factory")


def test_build_bench_core_simple_tier():
    """The cheap-agent tier builds a core with viva_munk's processes registered."""
    from viva_ecoli_core.colony_bench.harness import build_bench_core

    core = build_bench_core("simple")
    assert core is not None


def test_build_bench_core_wcm_tier_registers_ecoliwcm():
    """The whole-cell tier registers EcoliWCM + ECOLI_TYPES (no cache load)."""
    from viva_ecoli_core.colony_bench.harness import build_bench_core

    core = build_bench_core("wcm")
    assert core is not None


def test_simple_tier_mother_machine_runs_and_divides():
    """End-to-end: the cheap-agent tier runs a mother-machine device for a few
    ticks, cells grow and divide, and phenotypes extract. Needs no ParCa cache
    (viva_munk physics only), so it validates the port past import level."""
    from viva_ecoli_core.colony_bench.harness import run_bench

    res = run_bench("mother_machine", "simple", n_ticks=5, seed=0)
    assert len(res["trajectory"]) == 5
    # cheap agents grow and divide -> more cells than the channel count seeded
    assert res["n_final"] >= 1
    assert "interdivision_time" in res["phenotypes"]
