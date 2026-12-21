# Growth-robustness audit: v2ecoli growth-rate-control fixes vs viva-ecoli-core

Status: PLAN / audit only (read-only, nothing implemented, untracked). Date 2026-12-20.
Worktree: `viva-ecoli-core--growth-robustness` @ main 9aecb8a. Reference: v2ecoli `origin/main` 92d372862.

## Headline

ecoli-core was forked from v2ecoli at `de5147b` (2026-12-16). Every v2ecoli fix in
question (#959, #984/#989, #1012, #1032/#1035, #1033/#1041, #1034) merged BEFORE that
date and is an ancestor of `de5147b`. v2ecoli main is only 1 commit ahead of the fork
(#1090, viz scripts, irrelevant). So nothing is "newer upstream"; the question is what
the fork carried or dropped. Result: the model code is carried over in full (after the
`v2ecoli`->`viva_ecoli_core`, `V2E_`->`VIVA_ECOLI_CORE_` rename), but the two things
that live OUTSIDE the library package were dropped: the runtime media threading + guard
(it lived in `scripts/run_condition_multigen_parquet.py`) and the guard tests.

| # | Finding | Status | Real gap |
|---|---|---|---|
| 1 | Emergent growth law default | PRESENT | none (no test) |
| 2 | ppGpp multigen stability | PRESENT (fix) / ABSENT (guard test) | `tests/test_multigen_stability.py` analog |
| 3 | Media threading + post-build guard (#1034) | PARTIAL (helper only) | runtime threading + guard + test: ABSENT |
| 4 | rpoBC min-cost NNLS (#969/#984) | PRESENT in code; UNVERIFIED in the fitted bundle | fixture/guard test; bundle likely pre-fix |
| 5 | Poor-media FBA latent bugs | PRESENT (code) / ABSENT (tests) | tests; no_oxygen still does not grow |

## 1. Emergent growth law as default (v2ecoli #959): PRESENT

Evidence (ecoli-core vs v2ecoli; identical modulo rename):
- `library/function_registry.py:35-83` (`growth_law_mode`, `record_emergent_growth`,
  `emergent_growth_rate`, `reset_emergent_growth`); default `"emergent"`, escape hatch
  `VIVA_ECOLI_CORE_GROWTH_LAW=fitted` (`:49`). v2ecoli: `v2ecoli/library/function_registry.py:49` (`V2E_GROWTH_LAW`).
- Producer: `processes/metabolism.py:878-880` calls `record_emergent_growth(cell_mass, timestep)`.
  v2ecoli `processes/metabolism.py:869-871`.
- Consumer: `library/transcription.py:129-137` and `library/function_registry.py:1152-1160`
  (`synth_prob_from_ppgpp` reads `emergent_growth_rate()`, falls back to fitted curve before
  first growth or in `fitted` mode). Same in v2ecoli.
- Reset per simulation: `__init__.py:51-62` and `composites/ecoli_baseline.py:1962-1973`.
- Env knobs are in the cache fingerprint: `paramdb/fingerprint.py:254-255`.
- `processes/metabolism_highs.py` does NOT record growth, same as v2ecoli (v2ecoli's "redux"
  process that lacked the call, commit 2d720ab10, is a trial branch, not main, and not in ecoli-core).

Needs: nothing functional. Add a small unit test (record -> rate -> `synth_prob` uses it;
`fitted` env restores old path). Parity: preserving (already the behavior the goldens were captured under).
Caveat inherited from v2ecoli: module-level shared state, valid for ONE agent per process;
`ecoli_colony` / multi-agent needs per-agent state or `GROWTH_LAW=fitted` (noted at `function_registry.py:40-42`).

## 2. ppGpp stringent-response multigen stability: fix PRESENT, guard test ABSENT

- The v2ecoli fix IS #959's emergent law (restores the ppGpp fixed point dynamically); it did
  not re-tune SpoT. So "SpoT provisioning matches post-#959" is satisfied by item 1. No separate
  SpoT/k_RelA change exists on v2ecoli main to port.
- Optional brake toggle also present, default off: `processes/polypeptide_elongation.py:294-300`
  (`ppgpp_gtp_brake`, `gtp_brake_ki`, `gtp_brake_h`); v2ecoli `library/sim_data.py:1255-1258`.
- ABSENT: v2ecoli `tests/test_multigen_stability.py` (#1012, slow/sim marker; asserts reaches N
  generations, ppGpp bounded, birth mass no collapse, FBA infeasibility not compounding). ecoli-core
  `tests/` has no multigen or lineage-stability test.
- Also absent: v2ecoli `tests/test_multigen_last_generation.py`.

Needs: port the test with rename, mark `slow`+`sim`, run locally/nightly only (bundle + ~multi-gen
runtime). Parity: test-only, preserving. Slice S2: port test, point at `workflow/lineage.py`
(`LineageProcess`) or `steps/batch_baseline_runner.py` instead of v2ecoli's script.

## 3. Media/condition threading (v2ecoli #1034): PARTIAL, the central gap

PRESENT (cache-build side + helper):
- `core.py:55-79` `cache_fixed_media(cache_dir)` (identical to v2ecoli `v2ecoli/core.py:55`).
- Cache write/read plumbing: `core.py:745-1044`, `paramdb/materialize.py:36`, `cli/build_cache.py:109-221`,
  `library/cache_version.py:70`, `cli/parca.py:143`, `processes/parca/steps/step_10_write_sim_input.py:57-101`.

ABSENT (runtime side):
- `cache_fixed_media` has ZERO callers in ecoli-core (`grep` finds only its definition).
- v2ecoli's threading + guard are in `scripts/run_condition_multigen_parquet.py:493-562`
  (`media_kw = {"media": cache_fixed_media(cache_dir)}` into every `build_composite`/`baseline_doc`
  call, gen-1 and division; `_composite_media_id` guard at `:91-96`, `:557-562` raises on mismatch)
  plus `tests/test_cache_fixed_media.py`. ecoli-core has no `scripts/` dir, so none of it came over.
- The latent bug is live: `composites/ecoli_baseline.py:2209-2215` (same as v2ecoli's `baseline`)
  overwrites `environment.media_id` with the `media` kwarg whenever `media != cache media_id`;
  the kwarg defaults to `"minimal"` (`:1785`). Every library runtime path defaults to `"minimal"`
  and none consults the cache: `workflow/lineage.py:358` (default) and `:554`
  (`media=self.config.get("media","minimal")`), `steps/batch_baseline_runner.py:271,609,663`
  (and `:326` only forwards media when it is not `"minimal"`, so a per-condition cache is clobbered
  by omission). Net: a per-condition cache (`minimal_acetate`, ...) run through `baseline()`,
  `LineageProcess`, or the batch runner silently runs glucose minimal. No post-build guard exists.

Needs (Slice S3):
1. Make the media override explicit-only: `media: str | None = None`; when None, resolve to
   `cache_fixed_media(cache_dir)` (None => leave composite untouched). Apply in `baseline()`,
   `LineageProcess` (`lineage.py:358/554`), `batch_baseline_runner.py` (`:271/326/609/663`),
   and the daughter/division rebuild path (`lineage.py`, same `baseline(...)` call).
2. Post-build guard: after build, if the cache has a fixed medium and built `environment.media_id`
   differs, raise (port `_composite_media_id` + the `:557-562` check). Option: a single helper
   `assert_media_applied(doc, cache_dir)` in `composites/_helpers.py`, called from `baseline()`.
3. Port `tests/test_cache_fixed_media.py` (6 cases, pure tmp_path, no bundle) + a new test that a
   fake cache with `fixed_media=minimal_acetate` is not clobbered by the default and that a
   conflicting explicit `media=` raises (or warns, decide).
Parity: PRESERVING. A basal cache has `fixed_media=None` and `environment.media_id="minimal"`, so the
resolved media equals today's default; the goldens use a basal cache.

## 4. rpoBC ParCa NNLS degeneracy (v2ecoli #969): code PRESENT, bundle/fixture UNVERIFIED

- v2ecoli: `4ab1d63f0` is on branch `fix/rpobc-cross-condition-nnls` ONLY (not on main). The
  SAME change landed on main as `e05da7a78` (#984, 2026-11-27), then `202388ead` (#1000, fixture
  guard test) and `2130e49f8` (#989, regenerated ParCa fixture `models/parca/parca_state.pkl.gz`),
  `4fc14b573` (#1052, fixture regenerated off current main). All are ancestors of `de5147b`.
- ecoli-core has it: `processes/parca/wholecell/utils/fast_nonnegative_least_squares.py:9-52,136-144`
  (`fast_nnls(..., cost=None)`, least-cost LP on the min-residual face) and
  `processes/parca/reconstruction/ecoli/dataclasses/process/transcription.py:1317-1345`
  (`fit_rna_expression` passes `cost=self._tu_length_cost()`); `:1363` the tRNA fit. A line diff of
  all three files (fast_nnls, process/transcription.py, fitting.py) against v2ecoli main shows only
  rename/comment differences (4 + 12 + 4 lines).
- Gap A (important, cannot be settled from code): the parity goldens' sim_data bundle is the
  reference engine's local `out/cache/simData.cPickle`, built 2026-11-19, which PREDATES the
  min-cost fix (2026-11-27). If the goldens used that bundle (golden meta says "reference-engine
  legacy bundle <VIVA_ECOLI_SIMDATA_CACHE>", not hashed), then the trajectories parity-gates a
  degenerate-NNLS fit. Fresh ParCa runs in ecoli-core (`cli/parca.py`) will use min-cost and
  therefore produce a different sim_data than the golden bundle.
- Gap B: no committed ParCa fixture and no guard test. v2ecoli has `tests/test_parca_invariants.py`
  (not located by name here; the guard test in #1000 asserts essential operons, incl. rpoBC, keep free-RNAP
  expression) and `models/parca/parca_state.pkl.gz`. ecoli-core has neither.

Needs (Slice S4): (a) port the #1000 fixture-level guard + a pure unit test of `fast_nnls(cost=...)`
(determinism, cost=None unchanged; no ParCa needed); (b) one ParCa run in the numpy-2.4.6 venv
(~minutes with `--mode fast`? confirm; full fit is long) to produce a post-fix bundle and run the guard;
(c) decide the golden policy (below). Parity: the unit test and guard port are preserving; a
fresh post-fix bundle is BEHAVIOR-CHANGING relative to a pre-fix golden bundle.

## 5. Poor-media FBA latent bugs: code PRESENT, tests ABSENT

- #1032 (acetate negative homeostatic target): both layers present.
  `processes/parca/reconstruction/ecoli/dataclasses/growth_rate_dependent_parameters.py:274-290`
  (`_clip_rp_ratio`, the real root-cause fix) and `processes/metabolism.py:218-221,1422-1426`
  (`clamp_homeostatic_targets`, the secondary guard). v2ecoli `metabolism.py` +
  `growth_rate_dependent_parameters.py` in `6f4aeae87`.
- #1033 (`no_oxygen`): the real fix was the Requester empty-bulk key, present at
  `steps/partition.py:151-155` (v2ecoli `steps/partition.py:154`, `895a5260d`). The earlier
  `OXYGEN-MOLECULE[p]` message is not present on v2ecoli main either ("gone on current main").
- Tests absent: `test_rp_ratio_clip.py`, `test_biomass_concentrations_nonneg.py` (needs the ParCa
  fixture), `test_homeostatic_target_clamp.py`, `test_requester_empty_bulk.py`.
- Known unfixed in BOTH: `no_oxygen` runs past t=32 but the cell does not grow anaerobically
  (dry mass drifts down, no division; v2ecoli grc09-f7; separate energy-metabolism limit). Do not
  promise anaerobic robustness.

Needs (Slice S5): port the three pure tests (clip math, clamp, requester) now; port the
fixture-dependent nonneg test after S4 provides a fixture. Parity: test-only, preserving.

## Parity impact summary (gate = bit-for-bit vs de5147b goldens, numpy 2.4.6; "gate, not cage")

- Preserving (no golden change): S1 tests, S2 stability test, S3 media threading + guard (basal cache
  resolves to the same `minimal`), S5 tests, S4a unit/guard-port tests.
- Behavior-changing: ONLY a rebuilt sim_data. If the golden bundle is pre-fix (Gap A), moving the gate to a
  post-fix bundle (S4b) changes the fitted RNA expression / RNAP and therefore the trajectory. That is an
  intentional re-baseline: own commit, message states "fitted sim_data now includes #984 min-cost NNLS",
  regenerate both goldens on the reference-engine-equivalent path. Do not mix with S3.
- Conditional: if the S3 default-flip is also applied to the colony/other composites with a non-basal
  cache in the goldens, re-check; the audited goldens use the basal bundle.

## Conditions / caches available for testing

- Locally, the only built cache is BASAL (`v2ecoli/out/cache`: `cond_basal_seed00..07`, `media_id: minimal`,
  `fixed_media: null`, built 2026-11-19). ecoli-core ships no cache, no fitted bundle, no ParCa fixture;
  bundle tests skip unless `VIVA_ECOLI_SIMDATA_CACHE` is set (`docs/parity-gate.md`).
- The fitted sim_data carries every nutrient condition, so per-condition caches are buildable without new
  fitting logic: `viva_ecoli_core/cli/build_cache.py --media-condition <cond> --fixed-media <media>`
  (`build_cache.py:108-221`) after a ParCa run. Conditions v2ecoli's grc-09 exercised: acetate
  (`minimal_acetate`), succinate (`minimal_succinate`), with-AA / rich, `minimal_minus_oxygen`.
  `baseline()` also accepts any `saved_media` condition as an in-cache shift (`ecoli_baseline.py:2209-2215`).
- Therefore "robust across conditions" can be tested ONLY after (i) a post-fix ParCa bundle exists
  (S4b) and (ii) the S3 threading lands; before that, a non-basal cache would silently run glucose.

## Recommended order

1. S3 media threading + guard + `test_cache_fixed_media` (pure, parity-preserving, the central item; small).
2. S5 + S1 pure unit tests (clip, clamp, requester, growth-law record/consume): cheap regression net.
3. S4a `fast_nnls(cost=)` unit test + decide Gap A: determine which bundle the goldens used (hash the
   bundle's rnapolymerase / `rna_expression` rows, or rebuild post-fix and compare to the goldens'
   RNAP counts). This decides whether a re-baseline is needed.
4. S4b one post-fix ParCa -> basal bundle + per-condition caches (acetate, succinate, with_aa);
   if Gap A is real, re-baseline goldens in a dedicated commit.
5. S2 `test_multigen_stability` (slow/sim, local/nightly) run on basal, then on the per-condition caches;
   S5 nonneg test with the new fixture.
Prerequisites for any cross-condition test: S3 and S4b. S1/S2/S5 tests are independent of both.

## Not determinable from code alone

- Which bundle the golden captures actually used (pre- or post-#984); only the build date of the local
  bundle (2026-11-19) and golden meta text are available.
- ParCa wall time in ecoli-core's native pipeline and whether `--mode fast` is adequate for the guard
  (not run, per instructions).
- Exact v2ecoli name/location of the #1000 guard test (not opened); confirm before porting.
- Whether any consumer outside this repo relies on `baseline(media="minimal")` as an explicit default
  (S3 changes the default to None).
