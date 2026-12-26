# Plan — The param DB is ParCa's sole artifact (I3)

> REQUIRED SUB-SKILL: executing-plans (inline, this session). Steps use `- [ ]`.

**Goal:** No raw `SimulationDataEcoli` pickle is produced or loaded anywhere; the param DB is ParCa's sole artifact.

**Spec:** `docs/design/2026-12-25-parca-db-sole-artifact.md` (APPROVED).

**Base:** `parca-db-sole-artifact` off `chassis-elimination` (I2) @ `3a0a74d`.

## Global Constraints

- Tests: `PYTHONPATH=$PWD VIVA_ECOLI_SIMDATA_CACHE=/Users/eranagmon/code/viva-ecoli-studies--3way-compare/out/cache_vivacore /Users/eranagmon/code/viva-ecoli-core/.venv/bin/python -m pytest` (canonical numpy-2.4.6 venv).
- Author commits `git -c user.name=Eran -c user.email=agmon.eran@gmail.com`. No AI attribution.
- Behavior-neutral: a sim built the new (DB-only) way is bit-identical to the pre-I3 path. Prove it.
- No code path persists OR loads a raw `SimulationDataEcoli` pickle when done. A transient raw object may exist only inside a fit.

## Review Focus

- A fit run must produce a complete, loadable param DB and NO `parca_state.pkl` / `.provenance.json`. (I3.1)
- `cache_dir='packaged'` must still build a runnable input, now from the DB, with perturbations + media honored. (I3.2)
- Perturbations applied the DB way must give byte-identical configs + initial_state to the old raw-object-mutation way. (I3.2 capstone)
- Deep-UQ: POST_PARCA unchanged; REBUILD (`cell_dry_mass_fraction`) via DB-regenerated initial_state must equal the old `save_sim_input` rebuild. (I3.3)
- `measure_fit` must read the same fit-status values from the DB that it read from the raw state dict. (I3.3)

---

## I3.1 — Fit stops persisting the raw pickle

### Task 1: `_run_fit` writes no `parca_state.pkl` / sidecar

**Files:** Modify `viva_ecoli_core/cli/parca.py` (the `out_path = …parca_state.pkl` block + provenance sidecar, ~373-399; docstrings 112/122/188-190/195). Test: `tests/paramdb/test_parca_cli_no_raw_pickle.py` (new).

- [ ] Write a failing test: drive `cli.parca.main()` with `_run_fit`/`materialize_param_db`/`resolve_or_build` monkeypatched (mirror `test_materialize_and_cli.py::test_cli_hydrates_sibling_stores_before_materialize`) so the fit path runs against a synthetic state into a tmp `outdir`; assert NO `parca_state.pkl` and NO `parca_state.provenance.json` exist in `outdir`, and the materialize was called (DB is the product). Run → fails (pkl currently written).
- [ ] Remove the `parca_state.pkl` write + the `write_chassis_provenance` sidecar block from `_run_fit`; `_run_fit` still returns the `state` dict. The DB already carries provenance (I2's `chassis_provenance(out/DB)` in materialize).
- [ ] Update `_run_fit` docstring + the `main` cache-hit message + arg-help strings (112/122/188-190) to drop `parca_state.pkl`.
- [ ] Run the new test → passes. Run `tests/paramdb/` → only the 2 pre-existing native-golden reds.
- [ ] Commit.

---

## I3.2 — Consumers load the DB; retire the legacy bundle; perturbations → materialize-time

### Task 2: perturbations + media apply at materialize time (DB path)
**Files:** `viva_ecoli_core/paramdb/materialize.py` (accept `perturbations`/`condition`/`fixed_media` → set on the transient object before config extraction, exactly as `build_cache` does on the raw object today); `cli/parca.py` `build_fn` threads them. Test: a perturbed DB's `ecoli-transcript-initiation` config + `initial_state.json` equal the old raw-object-mutation path's (capstone-style, `diff`).

### Task 3: `build_cache` + `bridge` PACKAGED_CACHE load the DB
**Files:** `cli/build_cache.py` (resolve/materialize a param DB instead of `load_parca_state`→`hydrate`→`save_sim_input`); `bridge.py` (`_PACKAGED_PARCA_STATE`→DB dir; `_packaged_cache_dir` loads the DB); `processes/parca/data_loader.py` `_DEFAULT_PATH`; pyproject/docstrings. Test: `cache_dir='packaged'` builds a runnable bundle from the DB; perturbed-packaged path works.

### Task 4: retire the legacy `simData.cPickle`/dill bundle
**Files:** `viva_ecoli_core/core.py` (`save_sim_input` / `_write_sim_input_bundle_into`: drop the `simData.cPickle` + dill `cache` writes; keep `initial_state.json` + configs where still needed, or fold into materialize). Remove `load_parca_state`/`hydrate_sim_data_from_state` once no caller remains. Tests: the clean-engine + bundle tests updated.

### Task 5: regenerate + commit the param-DB fixture (Git-LFS)
Run a full fit; commit the materialized DB dir as the shipped fixture via LFS; verify it round-trips bit-identically (a sim from it == pre-I3). Update `.gitattributes` + pyproject package-data.

---

## I3.3 — Tooling: measure_fit + deep-UQ REBUILD

### Task 6: `measure_fit` reads fit-status from the DB
**Files:** `paramdb/materialize.py` (+ `schema`/`reader`): store `mechanistic_fit_status` (+ needed `cell_specs`/`conditions` summaries) in DB meta/extras. `library/genotype_build.py` `measure_fit`/`load_state`: read from the DB. Test: DB-sourced fit-status == raw-state-dict values.

### Task 7: deep-UQ REBUILD via DB-regenerated initial_state
**Files:** `_pbg/uq_sim_data_injection.py`: REBUILD params regenerate `initial_state.json` from the DB with the scalar overridden (no `simData.cPickle` read). POST_PARCA unchanged. Test: a REBUILD sample's bundle == the old `save_sim_input` rebuild (bit-identical).

### Task 8 (capstone): no raw pickle anywhere + end-to-end parity
`tests/paramdb/test_no_raw_pickle_anywhere.py`: assert no build/runtime path writes or reads a `.pkl`/`simData.cPickle`; a packaged + perturbed + UQ sim built the DB-only way == the pre-I3 path (`diff_signatures`). Then full suite.
