"""Opt-in guard: ppGpp stays bounded and growth does not decay across a division (#1012-style).

The failure this catches is the multigen stringent-response collapse: ppGpp runs away, the
growth rate decays generation over generation and the cell stalls. the upstream model has no single
named test for it (its guards are the multigen scripts, e.g. ``scripts/run_phase0_multigen.py``
tracking ``listeners.mass.instantaneous_growth_rate``); this is a tractable in-suite port:
run the basal composite through ONE division and well into the daughter, following a
single lineage, and assert (a) ppGpp concentration stays positive and bounded, (b) the
daughter's growth rate is not collapsing relative to the mother's, (c) the daughter keeps
gaining dry mass.

A reversion that would fail it: the emergent growth law (``library/function_registry.py``
``growth_law_mode`` default / ``library/transcription.synth_prob_from_ppgpp`` reading
``emergent_growth_rate``) being replaced by the fitted ppGpp->growth curve, which has no
nutrient-dependent set-point and drifts (see the audit).

Slow (~5-6 min wall), so OPT-IN: ``VIVA_ECOLI_CORE_RUN_MULTIGEN=1`` (plus the parity bundle
env ``VIVA_ECOLI_SIMDATA_CACHE`` and ``VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1``).
``VIVA_ECOLI_CORE_MULTIGEN_SECONDS`` overrides the sim length (default 3600 s).
A lightweight guard, not the long-horizon proof (the 8-seed x 10-gen run is that).
"""
import os

import numpy as np
import pytest

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(os.environ.get("VIVA_ECOLI_CORE_RUN_MULTIGEN") != "1",
                       reason="opt-in: set VIVA_ECOLI_CORE_RUN_MULTIGEN=1 (runs ~5-6 min)"),
]

PPGPP_MAX_UM = 200.0       # basal ppGpp is ~30-50 uM; a runaway goes far above this
MIN_GROWTH_RATIO = 0.5     # daughter mean growth must keep >= 50% of the mother's


def _mag(x):
    return float(getattr(x, "magnitude", x))


@pytest.mark.timeout(1800)   # overrides the global per-test cap
def test_ppgpp_bounded_and_growth_not_decaying_across_division(legacy_cache_dir,
                                                               legacy_bundle_verify_bypass):
    from viva_ecoli_core._compare.parity import _engine
    from viva_ecoli_core.library import function_registry as fr
    from viva_ecoli_core.library.sqlite_run import prune_to_followed_lineage

    seconds = int(os.environ.get("VIVA_ECOLI_CORE_MULTIGEN_SECONDS", "3600"))
    chunk = 100
    build, set_null = _engine()
    set_null(True)
    fr.reset_emergent_growth()
    try:
        comp = build("ecoli_baseline", cache_dir=str(legacy_cache_dir))
        followed = "0"
        gen, rows = 1, []                      # (t, gen, ppgpp_uM, growth_1_per_s, dry_mass_fg)
        for t in range(chunk, seconds + 1, chunk):
            comp.run(chunk)
            agents = comp.state["agents"]
            if followed not in agents:         # division: follow one daughter only
                followed = sorted(agents)[0]
                prune_to_followed_lineage(comp, followed)
                gen += 1
            cell = comp.state["agents"][followed]
            # Every generation shares ONE layout: the mother (agent "0") and each
            # division daughter both carry observables under cell/observables (the
            # Division step relabels the daughter with _apply_store_groups after
            # its flat overlays — steps/division.py). Read cell/observables, with a
            # flat-`listeners` fallback only for a non-biological build. _has_mass
            # picks the populated one.
            _nested = (cell.get("cell", {}) or {}).get("observables")
            _flat = cell.get("listeners")

            def _has_mass(obs):
                try:
                    return _mag(obs["mass"]["dry_mass"]) > 0
                except Exception:
                    return False
            lst = _nested if _has_mass(_nested) else (
                _flat if _has_mass(_flat) else (_nested or _flat))
            if gen >= 2:
                # Layout-migration guard: the daughter must be biological like the
                # mother — real observables under cell/observables, and the flat
                # top-level `listeners` store relocated (not left beside an empty
                # cell/observables scaffold, the pre-migration bug).
                assert _has_mass(_nested), (
                    f"daughter observables not under cell/observables at t={t}: "
                    f"nested={_nested!r}")
                assert "listeners" not in cell, (
                    f"daughter kept a flat top-level `listeners` store at t={t} "
                    f"— layout not migrated (keys={sorted(cell)[:12]})")
            rows.append((t, gen,
                         _mag(lst["growth_limits"]["ppgpp_conc"]),
                         _mag(lst["mass"]["instantaneous_growth_rate"]),
                         _mag(lst["mass"]["dry_mass"])))
    finally:
        set_null(False)
        fr.reset_emergent_growth()

    arr = np.array(rows)
    assert arr[-1, 1] >= 2, f"no division within {seconds}s (final gen {arr[-1, 1]}); raise VIVA_ECOLI_CORE_MULTIGEN_SECONDS"
    ppgpp, growth, dry, g = arr[:, 2], arr[:, 3], arr[:, 4], arr[:, 1]

    assert np.all(np.isfinite(arr)), "non-finite values in the trajectory"
    assert ppgpp.min() > 0 and ppgpp.max() < PPGPP_MAX_UM, (
        f"ppGpp left (0, {PPGPP_MAX_UM}) uM: min={ppgpp.min():.1f} max={ppgpp.max():.1f}")

    mother, daughter = growth[g == 1], growth[g == 2]
    assert mother.size >= 5 and daughter.size >= 5, (mother.size, daughter.size)
    assert daughter.mean() >= MIN_GROWTH_RATIO * mother.mean(), (
        f"growth decayed across division: mother {mother.mean():.3e}/s -> daughter {daughter.mean():.3e}/s")
    assert daughter.mean() > 0

    d = dry[g == 2]
    assert d[-1] > d[0], f"daughter stopped gaining dry mass: {d[0]:.1f} -> {d[-1]:.1f} fg"
