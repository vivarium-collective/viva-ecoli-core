# `chassis.pkl` Elimination Implementation Plan

> **For agentic workers:** execute task-by-task, TDD, checkbox steps.

**Goal:** Remove `chassis.pkl` from every parameter-DB bundle; re-base the
compaction base-invariance proof onto DB content.

**Architecture:** A new `base_content_fingerprint(dir)` hashes the
condition-invariant base content (`parameters.duckdb` params rows +
`arrays/arrays.parquet` + `__sim_data_extras__`). The compaction invariance
assertion, `base_ref.json`, and the thin-dir open-time gate all move onto this
fingerprint. `materialize_param_db` and overlay base-promotion stop writing the
pickle. Legacy (pre-extras) DBs and non-cached getters fail loud without it.

**Tech Stack:** Python, DuckDB, pyarrow/parquet, pytest.

**Spec:** `docs/design/2026-12-25-chassis-pkl-elimination.md`

## Global Constraints

- Run tests with the engine venv and worktree source winning:
  `PYTHONPATH=$PWD VIVA_ECOLI_SIMDATA_CACHE=<legacy-bundle> /Users/eranagmon/code/viva-ecoli-core/.venv/bin/python -m pytest`.
  Bundle-gated tests need a param-DB bundle (paramdb_store dir with
  `parameters.duckdb`); the 3way-compare store has one.
- Author commits as `git -c user.name=Eran -c user.email=agmon.eran@gmail.com`.
  **No AI attribution** in commits or PRs.
- Behavior-neutral is the bar: the param-DB *content* the runtime reads must be
  byte-identical before/after each task. Prove it, don't assume it.
- `base_content_fingerprint` must be deterministic and seed/condition-invariant
  (same guarantee `test_seed_invariance_probe` asserts for the raw files).

## Review Focus

- A thin dir whose base was tampered with (DB row changed) must still fail loud
  at open — the new `base_content_sha256` gate must catch DB/array drift, not
  just chassis drift. (Task 1 test.)
- Two different conditions off the same base must produce the **same**
  `base_content_fingerprint` (condition-invariance), or compaction wrongly
  rejects a valid shared base. (Task 1 test.)
- A fresh bundle with `chassis.pkl` deleted must build + run identically to one
  with it present. (Task 5 capstone.)
- A legacy DB (no extras) must fail loud with a re-materialize message, not an
  opaque `FileNotFoundError`/`None` deref. (Task 3 test.)
- Array-content differences (not just param rows) must enter the fingerprint,
  or a base that differs only in arrays passes invariance wrongly. (Task 1.)

---

### Task 1: two hashes replace the chassis's dual role (chassis still written)

**Refinement (ledgered):** the chassis served BOTH a cross-condition invariance
proof AND a base tamper gate. No single persisted DB artifact is
condition-invariant (the DB holds condition-specific derived configs), so these
split into two hashes:
- `source_content_sha256` — computed at **materialize** from the transient
  object as `sha256(neutralize_bytes(sim_data_obj))` (the same neutralized-pickle
  bytes the chassis compare used today, hashed in-memory and **not persisted**);
  stored in `meta.json`. Drives the cross-condition invariance proof.
- `base_content_sha256` — `base_content_fingerprint(dir)` over the **persisted**
  base DB+arrays+extras (recomputable at open). Drives the tamper gate.

**Files:**
- Create: `viva_ecoli_core/paramdb/base_fingerprint.py`
- Modify: `viva_ecoli_core/paramdb/materialize.py` (compute + store
  `source_content_sha256` in meta — chassis file still written this task),
  `viva_ecoli_core/paramdb/overlay.py` (`assert_base_invariants` →
  stored-source-hash compare; `split_to_base_overlay` writes
  `base_content_sha256`), `viva_ecoli_core/paramdb/resolve.py`
  (`_validate_thin_base` recompute+compare `base_content_sha256`)
- Test: `tests/paramdb/test_base_fingerprint.py`

**Interfaces:**
- Produces: `base_content_fingerprint(dir) -> str` (hex sha256 over ordered
  params rows + arrays.parquet bytes + extras); `neutralized_source_sha256(sim_data_obj) -> str`.
- `meta.json` gains `source_content_sha256`; `base_ref.json` gains
  `base_content_sha256`. `base_chassis_sha256` + chassis file kept this task
  (removed in Task 2/4) for a clean bisect.

- [ ] Step 1: Write `test_base_fingerprint_detects_db_drift` — fingerprint of a
  base dir is stable on recompute and CHANGES when a param row / array byte /
  extra is mutated.
- [ ] Step 2: Run → FAIL (module missing).
- [ ] Step 3: Implement `base_content_fingerprint` (ordered params table dump +
  `arrays/arrays.parquet` bytes + extras) and `neutralized_source_sha256`
  (reuse `overlay.write_neutral_chassis`'s neutralize logic on an in-memory
  buffer).
- [ ] Step 4: Run → PASS.
- [ ] Step 5: Write `test_assert_base_invariants_uses_stored_source_hash` — two
  staging dirs with equal stored `source_content_sha256` pass; differing ones
  raise `BaseArtifactMismatch`; and `test_thin_open_detects_base_tamper` — a
  thin dir whose base DB row was mutated fails `ParamDBMissingBase` at open.
- [ ] Step 6: Run → FAIL.
- [ ] Step 7: Store `source_content_sha256` in materialize meta; re-point
  `assert_base_invariants` onto the stored source hashes; write
  `base_content_sha256` in `split_to_base_overlay`; recompute+gate it in
  `_validate_thin_base` (keep the chassis gate too for now).
- [ ] Step 8: Run new tests + existing `test_overlay_writer.py`,
  `test_thin_dir_reader.py`, `test_materialize_and_cli.py`,
  `test_compression_integration.py` → PASS.
- [ ] Step 9: Commit.

### Task 2: Stop writing `chassis.pkl`

**Files:**
- Modify: `viva_ecoli_core/paramdb/materialize.py` (drop pickle.dump + chassis
  arg to `chassis_provenance`), `viva_ecoli_core/paramdb/overlay.py`
  (`_land_base`: drop `write_neutral_chassis`; drop `base_chassis_sha256`)
- Test: `tests/paramdb/test_materialize_and_cli.py` (update),
  `tests/paramdb/test_overlay_writer.py` (update)

**Interfaces:**
- Consumes: Task 1's `base_content_sha256` (now the sole base gate).

- [ ] Step 1: Update `test_materialize_and_cli.py` to assert the materialize dir
  has `{parameters.duckdb, arrays/, meta.json, initial_state.json}` and **no**
  `chassis.pkl`; drop the "chassis unpickles to equivalent object" assertion.
- [ ] Step 2: Run → FAIL (chassis still written).
- [ ] Step 3: Remove the pickle write from `materialize_param_db`; build
  `meta.json` without the chassis artifact hash. Remove `write_neutral_chassis`
  from `_land_base` and `base_chassis_sha256` from the base_ref write.
- [ ] Step 4: Run → PASS.
- [ ] Step 5: Update `test_overlay_writer.py` invariance/neutralization tests to
  the DB-content basis (drop `test_chassis_condition_neutralized_across_conditions`
  / `test_mismatched_chassis_fails_loud` in favor of DB-content equivalents).
- [ ] Step 6: Run overlay + migrate suites → PASS.
- [ ] Step 7: Commit.

### Task 3: R1 (legacy fail-loud) + R2 (non-cached getters)

**Files:**
- Modify: `viva_ecoli_core/core.py` (`_load_param_db_core` legacy fallback →
  fail loud), `viva_ecoli_core/library/sim_data.py` (`_raw_loader` /
  `get_config_by_name` non-cached path → fail loud when no chassis)
- Test: `tests/paramdb/test_fresh_db_no_raw_sim_data.py` (update legacy case),
  `tests/paramdb/test_loadsimdata_db_source.py` (update delegate tests),
  `tests/paramdb/test_two_level_and_consumers.py` (`"division"` path)

**Interfaces:**
- Consumes: a chassis-free bundle from Task 2.

- [ ] Step 1: Write `test_legacy_db_without_extras_fails_loud` — a DB with no
  `__sim_data_extras__` and no chassis raises a clear "re-materialize" error.
- [ ] Step 2: Run → FAIL.
- [ ] Step 3: In `_load_param_db_core`, when `get_unique_names() is None` and no
  chassis path, raise the re-materialize error (R1).
- [ ] Step 4: Run → PASS.
- [ ] Step 5: Update `test_loadsimdata_db_source.py::test_noncached_getter_*` to
  assert a non-cached name on a chassis-free `from_param_db` loader raises a
  clear error naming the config (R2); keep the `sim_data=`-live delegate path
  working (live loaders are unaffected).
- [ ] Step 6: Run → FAIL, then implement the R2 fail-loud message in
  `get_config_by_name`/`_raw_loader`, run → PASS.
- [ ] Step 7: Fix the `"division"` consumer test to confirm the existing
  `except → {}` still yields the same empty div_config without a chassis.
- [ ] Step 8: Commit.

### Task 4: Cleanup — `resolve_chassis`, `migrate`, provenance

**Files:**
- Modify: `viva_ecoli_core/paramdb/reader.py` (`resolve_chassis`),
  `viva_ecoli_core/paramdb/resolve.py` (drop the chassis sha branch),
  `viva_ecoli_core/paramdb/migrate.py` (`_heavy_bytes` / classify),
  `viva_ecoli_core/paramdb/overlay.py` (`CHASSIS_FILENAME` dead-code),
  `viva_ecoli_core/paramdb/materialize.py` (`CHASSIS_FILENAME`)
- Test: `tests/paramdb/test_migrate_*.py`, `test_thin_dir_reader.py`

**Interfaces:**
- Consumes: Tasks 1-3 (nothing writes/needs chassis anymore).

- [ ] Step 1: Update `test_thin_dir_reader.py` chassis-sha tests → base-content
  equivalents; update `test_migrate_classify.py` BASE marker (now `base_ref.json`
  / DB, not `chassis.pkl`).
- [ ] Step 2: Run → FAIL.
- [ ] Step 3: Simplify `resolve_chassis` to return `(None, condition)` /
  retire it where now unused; drop the `base_chassis_sha256` branch in
  `_validate_thin_base`; update `migrate` byte-accounting + classification to
  not key on `chassis.pkl`.
- [ ] Step 4: Run migrate + reader suites → PASS.
- [ ] Step 5: Commit.

### Task 5: Capstone — chassis-free ≡ chassis-present run parity

**Files:**
- Test: `tests/paramdb/test_chassis_free_run_parity.py`

**Interfaces:**
- Consumes: the whole increment.

- [ ] Step 1: Write `test_chassis_free_equals_chassis_present` — bundle-gated:
  materialize a fresh bundle; build + run N steps as-is; copy the bundle,
  delete `chassis.pkl` if present (post-Task-2 it won't be), build + run N
  steps; assert the two runs' output stores are byte-identical.
- [ ] Step 2: Run → PASS (if it fails, the runtime still touches chassis — a
  real bug, debug, don't skip).
- [ ] Step 3: Run the full `tests/paramdb/` suite + the full declarative suite +
  a broad engine run → confirm green (minus the pre-existing native-golden
  reds, which must be unchanged in count).
- [ ] Step 4: Commit.
