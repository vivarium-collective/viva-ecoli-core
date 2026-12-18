# viva-ecoli-core Phase 2 — Parameter DB Pipeline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the pickled `sim_data` bundle with a queryable, content-addressed **DuckDB parameter database** that feeds the existing `LoadSimData.get_*_config()` seam with identical outputs, proven by a config-equivalence harness and the Phase-1 parity gate.

**Architecture:** The 9-step ParCa fit is untouched. Its output is **materialized into a DuckDB parameter DB** (typed parameter rows + large arrays as referenced parquet + former dill'd functions as reconstructable rows). `get_*_config` becomes **queries/views** over the DB. A **two-level content-addressed store** separates the expensive fit (→ DB) from the cheap projection (→ queries). A raw `SimulationDataEcoli` chassis export is kept for the three live-object consumers. Every step is validated against the live-object path via a **config-equivalence harness** and against the Phase-1 goldens via the parity gate.

**Tech Stack:** Python 3.12.12, DuckDB, pyarrow/parquet, numpy, pint; process-bigraph engine; pytest.

**Spec:** `docs/superpowers/specs/2026-12-17-viva-ecoli-core-phase2-pipeline-design.md` (read it; the plan argues from it).

## Global Constraints

- **Seam outputs are frozen.** `get_*_config(time_step)` outputs must match the live-object path **exactly** (same keys, shapes, dtypes, values, units). Processes are not modified.
- **Parity-preserving.** Baseline (60s) + colony (20s) signatures must match the Phase-1 goldens at source commit `de5147b`; any change is a **deliberate, Eran-approved re-baseline**.
- **Configs are not plain numeric.** They embed `{_function/_data}` specs (`library/function_registry.py`), base64-dill'd rate functions (`library/sim_data.py:1322`), non-string-keyed dicts, structured arrays, nested dicts/lists, and pint Quantities. The DB encodes all of these as rows/arrays/function-rows — **no dill is stored in the DB**.
- **Pins stay:** `scipy>=1.14,<1.17` (runtime LSODA leak), the `<1.18` chassis-unpickle reason, `numpy>=2,<2.5` (golden bit-sensitivity), `requires-python == 3.12.12`. Phase 2 does **not** relax them.
- **Schema is generic-but-typed** (namespace/name/value/units/dtype/shape/provenance). Biological reorganization is **Phase 3** — do not do it here.
- **Keep the raw chassis export**; it is the only remaining pickle.
- **ecoli-sources input contract unchanged**; the fit remains build-time (tick-token DAG).
- **Stored/queried config set** = the 27 cached names (`core.py` `_CACHE_CONFIG_NAMES`); `REQUIRED_CACHE_CONFIG_NAMES` (mass-listener, metabolism) hard-fail; non-cached getters computed live as today.
- **No AI attribution** in commits/PRs; author `Eran Agmon <agmon.eran@gmail.com>`. Clean history; worktree discipline.
- **Tests materialize the DB from the existing fitted bundle** (set `VIVA_ECOLI_SIMDATA_CACHE` to the reference bundle) — **never run the ~60-min fit in a test**.

## Review Focus

1. **Function reconstruction** — former dill'd rate functions re-derived from `_data` via the registry must evaluate numerically identically to the originals (not just structurally). → Task 2 tests eval both on sample inputs.
2. **Array / ragged round-trip** — structured arrays (`rna_data`), non-string-keyed dicts, nested lists must survive DB+parquet round-trip bit-for-bit. → Task 2 asserts exact equality incl. dtype & field order.
3. **Unit round-trip** — pint/Unum Quantities must re-attach with identical magnitude + units. → Task 2 compares unit-carrying values via the equivalence comparator.
4. **Content-key completeness** — env-driven/module-level config inputs (`growth_law_mode`, emergent-growth, env `n_seeds`) must be in the key, or a wrong DB is reused. → Task 4 asserts the key changes when each does.
5. **Float ordering in query reassembly** — query-assembled dicts must not reorder/round values vs the live path (would break parity). → Task 3 harness + Task 7 parity gate.

---

### Task 1: Config-equivalence harness (the safety net, built first)

**Files:**
- Create: `viva_ecoli_core/paramdb/__init__.py`, `viva_ecoli_core/paramdb/equivalence.py`
- Test: `tests/paramdb/test_equivalence_comparator.py`

**Interfaces:**
- Produces: `assert_configs_equal(expected: dict, actual: dict, *, name: str) -> None` — deep-compares one `get_*_config` output: numpy arrays by `array_equal` incl. dtype + structured-field order; pint/Unum by magnitude+unit; `{_function/_data}` / reconstructed callables by evaluating both on a fixed sample grid; dicts (incl. non-string keys) and nested lists recursively; raises `AssertionError` naming the first differing key-path.
- Produces: `live_loader(bundle_dir) -> LoadSimData` and `all_cached_config_names() -> list[str]` helpers used by later tasks.

- [ ] **Step 1: Write the failing test** `test_comparator_flags_known_differences` + `test_comparator_passes_identical`: build two dicts covering each payload kind (ndarray, structured array, pint Quantity, nested dict with int keys, a `{_function/_data}` spec, a plain scalar); assert equal↔equal passes and a one-element perturbation of each kind raises `AssertionError` with the key-path.
- [ ] **Step 2: Run** `pytest tests/paramdb/test_equivalence_comparator.py -v` → FAIL (module missing).
- [ ] **Step 3: Implement** `assert_configs_equal` and helpers in `paramdb/equivalence.py`.
- [ ] **Step 4: Smoke the live path** — add `test_live_vs_live_cached_configs`: with `VIVA_ECOLI_SIMDATA_CACHE` set, load a `LoadSimData`, run every name in `all_cached_config_names()` twice, assert `assert_configs_equal(a, b)` passes for all (skip-with-reason if the bundle is absent). Proves the comparator handles the real config shapes.
- [ ] **Step 5: Run** the suite → PASS (or skip w/o bundle).
- [ ] **Step 6: Commit** (`feat(paramdb): config-equivalence harness`).

---

### Task 2: DuckDB schema + writer/reader round-trip of the cached configs (the equivalence milestone)

**Files:**
- Create: `viva_ecoli_core/paramdb/schema.py`, `paramdb/writer.py`, `paramdb/reader.py`, `paramdb/functions.py` (function spec↔row reconstruction via `library/function_registry`)
- Test: `tests/paramdb/test_db_roundtrip.py`

**Interfaces:**
- Consumes: Task 1 (`assert_configs_equal`, `all_cached_config_names`), `library/function_registry`.
- Produces: `write_param_db(configs: dict[str, dict], out_dir: Path) -> Path` (emits `parameters.duckdb` + `arrays/*.parquet`); `ParamDBReader(db_dir)` with `.get_config(name, time_step=1) -> dict`; a `SCHEMA_VERSION: int`.
- The schema decomposes each config into typed rows keyed by `(config_name, key_path, kind)`; `kind ∈ {scalar, array_ref, function_ref, mapping, list}` with units/dtype/shape columns; large arrays go to parquet referenced by `array_ref`; functions store registry-name + `_data` (no dill). Reassembly rebuilds the exact nested dict.

- [ ] **Step 1: Write the failing test** `test_db_roundtrips_all_cached_configs`: with the reference bundle, get `live = {name: loader.get_*_config(name)}` for all cached names; `write_param_db(live, tmp)`; `rt = {name: ParamDBReader(tmp).get_config(name)}`; assert `assert_configs_equal(live[name], rt[name], name=name)` for **every** name. Skip-with-reason w/o bundle.
- [ ] **Step 2: Run** → FAIL (modules missing).
- [ ] **Step 3: Implement** schema + writer + reader + function reconstruction, one payload kind at a time (scalars → arrays-to-parquet → pint units → nested/ragged/int-keyed dicts → functions), re-running Step 1 until all names round-trip.
- [ ] **Step 4: Add** `test_functions_eval_identically` (reconstructed functions vs originals on a sample grid) and `test_required_configs_present` (`REQUIRED_CACHE_CONFIG_NAMES` present or hard-fail).
- [ ] **Step 5: Run** → PASS.
- [ ] **Step 6: Commit** (`feat(paramdb): DuckDB schema + config round-trip`).

---

### Task 3: `LoadSimData` served from the parameter DB (seam swap, outputs unchanged)

**Files:**
- Modify: `viva_ecoli_core/library/sim_data.py` (`LoadSimData`)
- Test: `tests/paramdb/test_loadsimdata_db_source.py`

**Interfaces:**
- Consumes: Task 2 `ParamDBReader`.
- Produces: `LoadSimData.from_param_db(db_dir, **kw)` (or a `source=` ctor arg) whose `get_*_config(name, time_step)` returns results **identical** to the live-object path for the cached names, and still computes the non-cached getters live. Public getter signatures unchanged.

- [ ] **Step 1: Write the failing test** `test_db_backed_getters_match_live`: with the bundle, build `live = LoadSimData(live_object)` and `db = LoadSimData.from_param_db(written_db)`; for every cached name assert `assert_configs_equal(live.get(name), db.get(name))`; assert a non-cached getter (e.g. redux metabolism) still returns live.
- [ ] **Step 2: Run** → FAIL.
- [ ] **Step 3: Implement** the DB-backed source behind the existing getter dispatch; keep the live-object path intact (selected by how the loader was constructed).
- [ ] **Step 4: Run** → PASS; also run the existing `sim_data`/composite tests to confirm the live path is unregressed.
- [ ] **Step 5: Commit** (`feat(paramdb): LoadSimData served from the parameter DB`).

---

### Task 4: Content-addressing — fingerprint, key, store, resolve_or_build, open-time validation

**Files:**
- Create: `viva_ecoli_core/paramdb/fingerprint.py`, `paramdb/store.py`, `paramdb/resolve.py`
- Modify: `viva_ecoli_core/library/cache_version.py` (new validation API; deprecate source-byte `INPUT_FILES` path)
- Test: `tests/paramdb/test_addressing.py`

**Interfaces:**
- Produces: `fit_content_key(build_params, *, tool_versions, sources_identity) -> str` — AST-normalized import-closure hash of the fit code path ⊕ ecoli-sources identity (rev+overrides+data-file set) ⊕ fit build-params (`mode`, `rnaseq_source`, `rnaseq_cross_fill`, condition, media, seed, `n_seeds`, `allow_partial_fit`, strain identity, env-driven `growth_law_mode`/emergent-growth/env-`n_seeds`) ⊕ tool versions (numpy/scipy/cvxpy/ecos/numba) ⊕ provenance chain. (`cpus`, `resume-from-step` excluded.)
- Produces: `ParamStore(store_root)` with `path_for(key)`, temp-dir+atomic-rename-under-lock writes; `resolve_or_build(build_params, build_fn) -> db_dir` (compute key → hit returns dir, miss runs `build_fn` then stores); `open_and_validate(db_dir) -> ParamDBReader` (checks `SCHEMA_VERSION` + required configs; raises a typed `ParamDBStale`/`ParamDBSchemaMismatch`).

- [ ] **Step 1: Write failing tests** `test_key_deterministic_and_order_independent`; `test_key_changes_on_each_numeric_input` (parametrized over `mode`, `rnaseq_source`, strain identity, each env-driven input, and each tool version → key differs); `test_key_stable_across_harmless_edit` (AST-normalized: adding a comment/docstring to a closure module does **not** change the key — simulate via a normalized-source fixture); `test_resolve_hit_and_miss` (miss calls `build_fn` once + stores; hit does not); `test_open_validation_rejects_schema_bump_and_missing_required`.
- [ ] **Step 2: Run** → FAIL.
- [ ] **Step 3: Implement** fingerprint (AST-normalized closure walk from the fit entry), store (atomic+lock), resolve_or_build, and `open_and_validate`; wire `cache_version.py` consumers to the new validation API.
- [ ] **Step 4: Run** → PASS.
- [ ] **Step 5: Commit** (`feat(paramdb): content key, store, resolve_or_build, open-time validation`).

---

### Task 5: Materialize at fit time + raw chassis export + CLI produces the DB

**Files:**
- Modify: `viva_ecoli_core/processes/parca/steps/step_10_write_sim_input.py` (or its replacement), `viva_ecoli_core/core.py` (`save_sim_input`/`load_cache_bundle`), `viva_ecoli_core/cli/parca.py`
- Create: `viva_ecoli_core/paramdb/materialize.py`
- Test: `tests/paramdb/test_materialize_and_cli.py`

**Interfaces:**
- Consumes: Tasks 2 & 4.
- Produces: `materialize_param_db(sim_data_obj, out_dir) -> Path` — runs the cached getters against the fitted object and writes the DB (Task 2 writer) + a **raw `SimulationDataEcoli` chassis export** + meta/provenance. `cli/parca.py` writes `<store>/<key>/{parameters.duckdb, arrays/, chassis.pkl, meta.json}` via `resolve_or_build`; `core.load_cache_bundle` returns a DB-backed loader.

- [ ] **Step 1: Write the failing test** `test_materialize_from_bundle_matches_live`: load the reference `SimulationDataEcoli` (from the bundle, **no fit**); `materialize_param_db(obj, tmp)`; build `LoadSimData.from_param_db(tmp)` and assert every cached config equals the live path (harness). Assert the chassis export loads back to an equivalent object.
  > **Bootstrapping note:** the chassis export written here uses **native `viva_ecoli_core` module paths** (no alias needed to unpickle it), unlike the legacy `v2ecoli`-pickled bundle. This native chassis is the seed that lets Task 7 drop the conftest alias: a one-time local conversion (load legacy object *via the still-present alias* → `materialize_param_db` → native chassis + DB) produces a native local fixture that `VIVA_ECOLI_SIMDATA_CACHE` can then point at. The ~300 MB chassis is **not** committed; it stays a locally-provided fixture (tests skip without it, as in Phase 1).
- [ ] **Step 2: Run** → FAIL.
- [ ] **Step 3: Implement** `materialize_param_db`, swap step-10's dump for it, and point `core.load_cache_bundle`/`cli/parca.py` at `resolve_or_build` + the DB loader. Keep the chassis export.
- [ ] **Step 4: Add** `test_cli_builds_db_at_content_key` using `--mode fast` on a tiny input (or a monkeypatched fit that returns the bundle object) → asserts a DB appears at the computed key and re-invocation is a cache hit (no rebuild).
- [ ] **Step 5: Run** → PASS.
- [ ] **Step 6: Commit** (`feat(paramdb): materialize at fit time + chassis export + CLI`).

---

### Task 6: Two-level reuse + migrate downstream bundle/cache_dir consumers

**Files:**
- Modify: `viva_ecoli_core/steps/parca_bundle.py`, `workflow/parca_study.py`, `workflow/lineage.py`, `steps/batch_baseline_runner.py`, `composites/_helpers.py`, `cli/build_cache.py`, `composites/vecoli.py`
- Test: `tests/paramdb/test_two_level_and_consumers.py`

**Interfaces:**
- Consumes: Tasks 4 & 5.
- Produces: all bundle/`cache_dir` readers resolve the DB via `resolve_or_build`/`open_and_validate`; the `get_*_config` projection is recomputed from a cached DB without a refit.

- [ ] **Step 1: Write the failing test** `test_projection_edit_reuses_db` (changing projection code / `SCHEMA_VERSION` of the reader does not change the **fit** key → the cached DB is reused, no `build_fn` call) and `test_consumers_read_db` (each migrated consumer loads configs from a materialized DB and matches the live path where it has an equivalence point).
- [ ] **Step 2: Run** → FAIL.
- [ ] **Step 3: Migrate** each consumer off the dill/cPickle bundle layout onto `resolve_or_build`/DB; keep the raw chassis path for the three live-object features (independent-founders, UQ, metabolism-redux).
- [ ] **Step 4: Run** → PASS; run the broader suite to confirm no consumer regressed.
- [ ] **Step 5: Commit** (`refactor(paramdb): migrate consumers + two-level reuse`).

---

### Task 7: Parity gate on the native DB + Phase-1 cleanup

**Files:**
- Modify: `tests/test_parity_gate.py` (drive the baseline/colony composites from a natively materialized DB), `tests/conftest.py` (remove the `v2ecoli` pickle alias), delete `viva_ecoli_core/library/config_defaults.pickle`
- Test: the parity gate itself + `tests/paramdb/test_phase1_cleanup.py`

**Interfaces:**
- Consumes: Tasks 5 & 6.
- Produces: the parity gate passing against a DB materialized from the reference chassis (not the legacy dill bundle); the transitional pickle alias + legacy pickle removed.

- [ ] **Step 1: Write the failing test** `test_parity_on_native_db`: materialize a DB from the reference chassis, build the baseline + colony composites from it, compute signatures, assert they match the Phase-1 goldens (`de5147b`). **If they do not match**, STOP and surface to Eran — a re-baseline is his decision, not the implementer's.
- [ ] **Step 2: Run** → FAIL (gate not yet wired to the DB path).
- [ ] **Step 3: Wire** the parity gate to the native-DB path. If signatures match → proceed; else halt per Step 1.
- [ ] **Step 4: Remove** `library/config_defaults.pickle` (independent win) and, **gated on a native-chassis fixture existing** (per Task 5's bootstrapping note), remove the `v2ecoli` pickle alias from `tests/conftest.py`; add `test_phase1_cleanup.py` asserting the legacy pickle is gone and the suite still loads from the native fixture. **If no native-chassis fixture is available yet**, delete only `config_defaults.pickle`, keep the alias with a one-line comment marking it the last transitional shim, and record that in the ledger. Keep the parity gate **local** (do not add a blocking CI job).
- [ ] **Step 5: Run** the full suite → PASS (parity local; bundle-dependent tests skip w/o bundle).
- [ ] **Step 6: Commit** (`feat(paramdb): parity gate on native DB + remove Phase-1 pickle shims`).

---

## Notes
- **Execution is sequential-ish** (each task builds on the DB schema/reader + addressing); tight interface coupling makes per-task review valuable on parity-critical code. Recommend **subagent-driven** execution (as Phase 1).
- **Deferred to Phase 3** (not here): biological schema reorganization; retiring the raw chassis via DB-native UQ overlay rows + DB-drawn independent-founders; promoting the parity gate to a blocking CI check once a shared store exists.
