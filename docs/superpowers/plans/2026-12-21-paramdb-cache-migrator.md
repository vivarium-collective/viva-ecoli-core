# Param-DB cache migrator Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A one-time, crash-safe CLI that converts existing full-copy param-DB cache dirs in a store root to the shipped base + thin overlay layout, in place, bit-identically.

**Architecture:** Reuse the shipped `viva_ecoli_core.paramdb.overlay.split_to_base_overlay` (lands/validates the shared base and round-trip-verifies composed == original before the overlay is accepted) over existing dirs, with a crash-safe rename swap that keeps each original until its verified thin replacement is on disk. New module `viva_ecoli_core/paramdb/migrate.py` + a `__main__` CLI.

**Tech Stack:** Python 3.12, stdlib (`pathlib`, `os`, `shutil`, `json`, `argparse`, `dataclasses`), pytest. No new deps.

**Spec:** `docs/superpowers/specs/2026-12-21-paramdb-cache-migrator-design.md`

## Global Constraints

- **Content-key / provenance surface is untouched:** each thin dir keeps its exact `<fit_content_key>` dir name; never rename or recompute a fit key. (Only the base gets a new `base_fit_key` name.)
- **Never remove an original heavy file** (`parameters.duckdb`, `arrays/`, `chassis.pkl`) until its thin replacement AND the shared base exist and are verified on disk.
- **Fail-closed per dir:** any error on a dir leaves that dir intact, is recorded, and does not abort the others; the run exits non-zero if any dir failed.
- **`--dry-run` writes nothing.** It only classifies and reports projected bytes freed.
- **Idempotent + resumable:** re-running on a partly/fully migrated store is a no-op for done dirs and leaves exactly one valid state after any interruption.
- Reuse, don't reimplement: `split_to_base_overlay`, `base_fit_key`, `NEUTRALIZE_SEED`, and the filename constants from `overlay.py` / `schema.py`. Do not re-derive the overlay/compose logic.
- Author commits as `Eran <agmon.eran@gmail.com>`; no AI attribution anywhere.

## Review Focus

- **Recompose bit-identity after the swap:** a migrated thin dir, composed against its base, yields cached configs + `initial_state.json` byte-identical to the pre-migration full dir. (Task 2 test.)
- **Interrupted-swap recovery:** a crash between the two renames leaves a recoverable state, and `recover_interrupted` restores exactly one valid dir whether the crash was before or after the second rename. (Task 2 test.)
- **Classifier never mis-handles a base dir** (no `initial_state.json` → must be skipped, else it would be double-neutralized) **or a thin dir** (`base_ref.json` present → skip). (Task 1 test.)
- **`base_key` collision with a differing invariant artifact fails loud** (`BaseArtifactMismatch`) rather than overwriting a shared base. (Task 3 test.)
- **Idempotent re-run** on a fully migrated store performs zero writes and reports all-skipped. (Task 3 test.)

---

### Task 1: Directory classifier

**Files:**
- Create: `viva_ecoli_core/paramdb/migrate.py`
- Test: `tests/paramdb/test_migrate_classify.py`

**Interfaces:**
- Produces: `DirKind` (enum/str constants `FULL`, `THIN`, `BASE`, `OTHER`) and `classify_dir(path) -> str`. Consumed by Task 3's `migrate_store`.
- Constants to import: `from viva_ecoli_core.paramdb import schema` (`schema.DB_FILENAME`), `from viva_ecoli_core.paramdb.overlay import BASE_REF_FILENAME`. `initial_state.json` is a string literal (it is a member of `overlay.PASSTHROUGH_FILES`).

- [ ] **Step 1: Write failing tests** `tests/paramdb/test_migrate_classify.py`: build four temp dirs and assert `classify_dir` returns:
  - `FULL` for a dir with `parameters.duckdb` + `initial_state.json` + no `base_ref.json`.
  - `THIN` for a dir with `base_ref.json` (regardless of other files).
  - `BASE` for a dir with `parameters.duckdb` + `chassis.pkl` + `meta.json` but **no** `initial_state.json` and no `base_ref.json`.
  - `OTHER` for a dir with none of the markers (e.g. empty, or a `.migrate-tmp` scratch).
- [ ] **Step 2: Run, verify fail** (`classify_dir` undefined). Run: `PYTHONPATH=$(pwd) .../python -m pytest tests/paramdb/test_migrate_classify.py -q`.
- [ ] **Step 3: Implement** `classify_dir(path) -> str` with the precedence THIN (base_ref present) → FULL (db + initial_state) → BASE (db, no initial_state) → OTHER. Define the `DirKind` string constants at module top.
- [ ] **Step 4: Run, verify pass.**
- [ ] **Step 5: Commit.**

### Task 2: Single-dir migration + crash-safe swap + recovery

**Files:**
- Modify: `viva_ecoli_core/paramdb/migrate.py`
- Test: `tests/paramdb/test_migrate_one.py`

**Interfaces:**
- Consumes: `classify_dir` (Task 1); `overlay.split_to_base_overlay(staging_dir, store_root, base_key, fit_key, overlay_dir) -> Path`; `fingerprint.base_fit_key(build_params, neutralize_seed=NEUTRALIZE_SEED)`; `fingerprint.NEUTRALIZE_SEED`; `overlay.BASE_REF_FILENAME`, `overlay.META_FILENAME`.
- Produces: `migrate_one(full_dir, store_root, *, keep_backup=False) -> dict` (per-dir result: `{fit_key, base_key, bytes_before, bytes_after, freed}`); `recover_interrupted(store_root) -> list[str]` (dirs recovered). Consumed by Task 3.
- Swap convention: backup suffix `".migrating"`, temp thin dirs under `<store_root>/.migrate-tmp/<fit_key>/`. Document these as the recovery contract.

- [ ] **Step 1: Write failing tests** `tests/paramdb/test_migrate_one.py`:
  - `test_migrate_one_recomposes_identically`: use the existing paramdb test helpers (see `tests/paramdb/` for the synthetic full-dir writer used by the overlay tests — reuse it, do not hand-roll a DuckDB) to build a synthetic FULL dir at `<store>/<fitkey>/`. Capture its composed configs + `initial_state.json` bytes. Run `migrate_one`. Assert: the dir is now THIN (`base_ref.json` present, no `parameters.duckdb`/`chassis.pkl`/`arrays/`), a base dir exists at `<store>/<base_key>/`, composing the migrated thin dir (via `ParamDBReader`) yields the **same** cached configs and `initial_state.json` bytes, and `freed > 0`.
  - `test_recover_after_backup_rename`: simulate a crash *after* `rename(C → C.migrating)` and *after* `rename(tmp → C)` but *before* `rmtree(C.migrating)` — i.e. a valid `C` plus a leftover `C.migrating`. Assert `recover_interrupted` deletes the backup and leaves `C` valid.
  - `test_recover_before_second_rename`: simulate a crash *after* `rename(C → C.migrating)` but *before* `rename(tmp → C)` — `C` missing, `C.migrating` present. Assert `recover_interrupted` restores `C` from the backup (no data loss).
- [ ] **Step 2: Run, verify fail.**
- [ ] **Step 3: Implement** `migrate_one`: read `meta.json["build"]` → `build_params`; `base_key = base_fit_key(build_params, neutralize_seed=NEUTRALIZE_SEED)`; `fit_key = full_dir.name`; split into `tmp = <store_root>/.migrate-tmp/<fit_key>/` via `split_to_base_overlay(full_dir, store_root, base_key, fit_key, overlay_dir=tmp)` (this verifies round-trip, raising on mismatch — let it propagate so the caller records a failure and the original is untouched); then swap: `rename(full_dir → full_dir+".migrating")`, `rename(tmp → full_dir)`, and unless `keep_backup` `rmtree(full_dir+".migrating")`. Compute `bytes_before`/`after` by summing dir sizes. Implement `recover_interrupted` to scan for `*.migrating` siblings and apply the recovery contract (valid primary → drop backup; missing/invalid primary → restore backup), and to clear `.migrate-tmp`.
- [ ] **Step 4: Run, verify pass; then run the whole `tests/paramdb` suite.**
- [ ] **Step 5: Commit.**

### Task 3: Store walk + dry-run + report + CLI

**Files:**
- Modify: `viva_ecoli_core/paramdb/migrate.py`
- Test: `tests/paramdb/test_migrate_store.py`

**Interfaces:**
- Consumes: `classify_dir`, `migrate_one`, `recover_interrupted` (Tasks 1–2).
- Produces: `@dataclass MigrationReport` (counts: migrated, skipped_thin, skipped_base, skipped_other, failed; `total_freed`; `failures: list[(name, reason)]`); `migrate_store(store_root, *, dry_run=False, keep_backup=False, verbose=False) -> MigrationReport`; a `main(argv=None) -> int` and `if __name__ == "__main__"` entry.

- [ ] **Step 1: Write failing tests** `tests/paramdb/test_migrate_store.py`:
  - `test_migrate_store_two_conditions_share_one_base`: build a synthetic store with two FULL dirs that differ only by condition (same build_params except `condition`). `migrate_store`. Assert both are THIN, exactly **one** base dir exists, both thin dirs' `base_ref.json` name it, and `report.migrated == 2`.
  - `test_idempotent_rerun_is_noop`: run `migrate_store` twice; the second returns `migrated == 0`, all skipped, and writes nothing (assert mtimes of the thin dirs unchanged, or a write-counter of 0).
  - `test_dry_run_changes_nothing`: `migrate_store(dry_run=True)` on a FULL store leaves every dir FULL, creates no base, and reports the projected `total_freed > 0`.
  - `test_collision_fails_loud`: two FULL dirs that map to the same `base_key` but have a tampered (differing) invariant artifact → the second raises `BaseArtifactMismatch`, is recorded as a failure (not crash), the first stays migrated, `report.failed == 1`.
  - `test_cli_dry_run_exit_zero`: `main([store, "--dry-run"])` returns 0 and prints a summary line.
- [ ] **Step 2: Run, verify fail.**
- [ ] **Step 3: Implement** `migrate_store`: call `recover_interrupted(store_root)` first; iterate immediate children; `classify_dir`; for FULL call `migrate_one` (guarded by try/except recording failures; in `dry_run`, instead sum projected freed = sizes of db+arrays+chassis and don't write); tally into `MigrationReport`. `main` parses `store_root`, `--dry-run`, `--keep-backup`, `--verbose`; prints the summary; returns `0` iff `report.failed == 0`.
- [ ] **Step 4: Run, verify pass; then whole `tests/paramdb` suite.**
- [ ] **Step 5: Commit.**

### Task 4: Integration — real store + storage proof

**Files:**
- Test: `tests/paramdb/test_migrate_integration.py`

**Interfaces:**
- Consumes: the full module (Tasks 1–3).

- [ ] **Step 1: Write the test** `test_migrate_real_laptop_store` guarded by an env var (e.g. `VIVA_PARAMDB_MIGRATE_REAL=<path to a store root>`); skip cleanly when unset. It copies the real store to a temp dir (never mutate the original), runs `migrate_store`, and asserts: every originally-FULL dir is now THIN and recomposes bit-identically via `ParamDBReader` vs a pre-migration snapshot of its configs, one base per distinct base_key, and `total_freed` ≈ the summed heavy-file sizes.
- [ ] **Step 2: Run it** with the env var pointed at a copied real store (controller provides the path); confirm pass. Also run without the var to confirm it skips.
- [ ] **Step 3: Run the FULL gate** — `tests/paramdb tests/test_parity_gate.py tests/dataonly_light tests/elongation_dataonly` on the canonical venv — and confirm no regression.
- [ ] **Step 4: Commit.**
