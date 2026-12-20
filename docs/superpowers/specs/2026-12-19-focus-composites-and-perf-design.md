# Focus the composite set (6 → 4) + a 3-engine performance comparison

**Date:** 2026-12-19
**Base:** `origin/main` @ `2971066` (Phase-2 parameter-DB impl)
**Worktree/branch:** `viva-ecoli-core--focus-composites` / `focus-composites`

## Intent & why

Keep viva-ecoli-core the *focused* engine: a small, legible composite set that a
newcomer can hold in their head — **ParCa → Ecoli → Colony**, plus the vEcoli
reference the comparison needs. v2ecoli carries ~15 composites (millard, FBA
bridges, reactors, distilled, structural, time-varying-env, nextflow, …); this
repo should stay deliberately smaller. Also add a performance comparison so the
three whole-cell models (vEcoli, v2ecoli, viva_ecoli_core) are compared on
runtime, not only phenotype.

## Current state (6 registered composites)

`parca`, `parca_prep`, `ecoli_baseline`, `ecoli_colony`, `ecoli_population`,
`vecoli`. All are registered (`composites/__init__.py`), pinned in
`library/cache_version.py` INPUT_FILES, and `tests/test_build_engine.py` builds
`ecoli_baseline`/`ecoli_colony`/`ecoli_population`.

What each is:
- **parca** — the real 9-step ParCa pipeline document (structural, not auto-run).
- **parca_prep** — a thin pull-or-compute *gate*; delegates to
  `workflow.parca_study.resolve_or_build_parca`. No ParCa science of its own.
- **ecoli_baseline** — the 55-process whole-cell E. coli composite. *The* Ecoli.
- **ecoli_colony** — multi-cell in pymunk 2D physics (`colony.make_colony_document`).
- **ecoli_population** — baseline + `PopulationAggregator` (non-spatial,
  reactor-scale OD/cells-per-agent aggregation). Different body from colony.
- **vecoli** — genuine vEcoli wrapped as a composite (comparison reference).

Cross-repo check: **no study** (viva-ecoli-studies) references
`ecoli_population` or `parca_prep`; studies reference `ecoli_baseline` and the
*v2ecoli* `vecoli`. So folding the two away breaks no study — only internal
tests + cache fingerprints.

## Target state (4 registered composites)

`parca`, `ecoli_baseline`, `ecoli_colony`, `vecoli`. Two folds, each via a
`config["mode"]` on the surviving generator; the folded module's builder logic
is preserved (merged in or imported), only its `@composite_generator`
registration is removed. Back-compat aliases keep the old ids resolvable.

### Fold 1 — `parca_prep` → `parca`, mode-dispatched
- `build_composite("parca")` → `config["mode"]`:
  - `"pipeline"` (default) → today's structural 9-step document.
  - `"prep"` → the pull-or-compute marker (delegates to
    `resolve_or_build_parca`, unchanged).
- Remove the `parca_prep` `@composite_generator`; register alias id
  `…composites.parca_prep` → `parca(mode="prep")` so existing callers/tests
  resolve. Keep `resolve_or_build_parca` where it is (tests monkeypatch it).

### Fold 2 — `ecoli_population` → `ecoli_baseline`, mode-dispatched

**Ruling (2026-12-19, user-confirmed):** fold into `ecoli_baseline`, NOT
`ecoli_colony`. Why the original (`→ ecoli_colony`) is unsound: `ecoli_colony`
builds a **fresh pymunk/viva_munk core** (`_register_colony_core` via
`core_import()`), because viva_munk's base types conflict with the baseline
core's (e.g. `positive_float`). `build_composite` applies a generator's
`core_extensions` *before* the builder runs and then wraps the document with
that same core (`Composite(doc, core=core)`), and a generator cannot vary its
core per-`mode`. So a `population` mode on `ecoli_colony` would get the pymunk
core, which cannot resolve the baseline processes → fails at Composite build.
`ecoli_population` IS `baseline + PopulationAggregator` on the **baseline**
core, so it belongs under `ecoli_baseline`. `ecoli_colony` is left untouched.

- `build_composite("ecoli_baseline")` → `config["mode"]`:
  - `"standard"` (default) → today's baseline document, **byte-identical**.
  - `"population"` → baseline + `PopulationAggregator` (delegates to the
    existing `ecoli_population.baseline_population` builder, which already calls
    `baseline(mode="standard")` + `add_population_aggregator` on the shared
    baseline core).
- Remove the `ecoli_population` `@composite_generator`; keep
  `baseline_population` / `add_population_aggregator` / `_carbon_arrest_overrides`
  as plain module helpers. The `ecoli_baseline` population branch lazy-imports
  `baseline_population` (breaks the module-load import cycle:
  `ecoli_population` imports `baseline` at module level).
- No back-compat alias: an alias entry cannot inject `mode`, and the only caller
  of the old id is `tests/test_build_engine.py`, updated to `mode=`.

### Mechanical updates
- `composites/__init__.py`: drop `ecoli_population` from `__all__` and the
  clean-alias loop; keep both modules imported (they still hold helper
  functions, just no longer register generators). No functional aliases.
- `library/cache_version.py`: **keep** the `parca_prep.py` / `ecoli_population.py`
  INPUT_FILES entries (Ruling 2026-12-19). Both files still exist and still hold
  cache-shaping composite logic now reached via mode-dispatch; removing them
  would re-open the #650 silent-staleness gap for no benefit, and no test
  requires removal (`test_fingerprint_inputs_all_exist` only checks the listed
  files exist, which they still do). The fold busts the fingerprint once
  regardless (it edits `parca.py`/`ecoli_baseline.py`, already inputs).
- `tests/test_build_engine.py`: build loop → `("ecoli_baseline","ecoli_colony")`;
  add `build_composite("parca", mode="prep")` (monkeypatched),
  `build_composite("ecoli_baseline", mode="population")`. TDD: each fold gets a
  RED test first.

## Performance comparison (studies repo)

Wall-clock (and peak RSS) **per generation** for `viva_ecoli_core` vs `v2ecoli`
vs `vEcoli` on basal, reusing the 3-engine run harness
(`scripts/_compare` + the per-arm venv wiring just validated). Captured as the
arms run (wrap each `run_comparison_ensemble` arm with a timer + `resource`
peak-RSS), rendered as a symmetric per-model card/figure like the behavioral
battery.

**Open — where it lives.** The existing `performance` investigation is **closed**
and **v2ecoli-only** (a compute-breakdown profiling study, not a cross-engine
race). Two homes:
1. A `performance` phenotype study **inside `whole-cell-model-comparison`** —
   coherent with the 3-way battery, reuses the basal stores/harness, symmetric
   3-column card. (Recommended.)
2. Reopen/extend the closed `performance` investigation with a new 3-engine
   study.

## Risks
- Cache fingerprint shifts when INPUT_FILES changes (one-time re-verify).
- Mode-dispatch must not change the default-path document (regression-guard:
  default `parca`/`ecoli_colony` docs byte-identical to today).
- `ecoli_colony` population mode must register the baseline core, not pymunk.
