# Design — The param DB is ParCa's sole artifact (no raw pickle produced or consumed)

**Date:** 2026-12-25
**Status:** APPROVED (user, 2026-12-25) — execute; legacy `simData.cPickle` bundle removed entirely.
**Base:** `parca-db-sole-artifact` off `chassis-elimination` (I2, PR #21) @ `3a0a74d`
**Program:** Increment 3 (I3) of the declarative / standard-mathematical modeling program.
Part 1 of the approved architecture — *ParCa writes the param DB directly*.

## Intent

After I2, no param-DB **bundle** persists a pickled `SimulationDataEcoli`, and the
capstone proved the DB is a complete, chassis-free substitute for the raw object
on the simulation runtime path. This increment finishes part 1: make the DuckDB
**param DB the sole artifact ParCa produces and anything consumes** — no raw
`SimulationDataEcoli` pickle is produced *or* loaded anywhere, the shipped source
fixture included.

Approved scope (user, 2026-12-25): **"also replace the source fixture"** — the
external `parca_state.pkl.gz` becomes a param-DB fixture; no raw pickle is ever
loaded.

## Where we are (recon findings)

- **The fit already materializes the DB as its primary output** (`cli/parca.py main`:
  `_run_fit` → `hydrate_sim_data_from_state` → `materialize_param_db`). It writes the
  raw `parca_state.pkl` + `parca_state.provenance.json` only as a *legacy side
  artifact* (`cli/parca.py:373`).
- **The shipped source fixture `parca_state.pkl.gz` is external** — a ~41 MB Git-LFS
  blob resolved at runtime from a workspace root (`data_loader._DEFAULT_PATH`,
  `bridge._PACKAGED_PARCA_STATE`). It is NOT committed in this repo and NOT setuptools
  package-data; docstrings/pyproject describe it.
- **Raw-object / raw-pickle consumers that remain:**
  1. `cli/parca.py:373` — the fit still *persists* `parca_state.pkl` (+ sidecar).
  2. `cli/build_cache.py` + `bridge.py` `PACKAGED_CACHE` — the runtime `cache_dir='packaged'`
     path loads the raw fixture, **hydrates a raw object**, applies **perturbations**
     (mutates `sim_data.genetic_perturbations`) / media, then `save_sim_input` → a
     **legacy `simData.cPickle` + dill bundle** (its own persisted raw pickle).
  3. `_pbg/uq_sim_data_injection.py` — deep-UQ. **POST_PARCA** params already apply as
     `config_overrides` on the DB-served `configs` (DB-native). **REBUILD** params
     (e.g. `cell_dry_mass_fraction`) mutate a raw `sim_data` attribute and `save_sim_input`.
  4. `library/genotype_build.py` `measure_fit` — reads top-level state-dict keys
     (`mechanistic_fit_status`, `cell_specs`, `conditions`) the DB does not store.

### The two conflicts, and why each is resolvable at the DB layer

- **Perturbations.** `genetic_perturbations` is a top-level dict read only by
  `TranscriptInitiation` (runtime, from its config params) and `generate_initial_state`
  (`initial_conditions.py`). It is NOT baked into a cached getter's output. So a
  perturbed build does not need a raw-object re-fit: perturbations can be applied to
  the **transient** hydrated object before `materialize_param_db` (the fit path already
  holds that object), producing a perturbed DB whose transcript-initiation config +
  `initial_state.json` already reflect the perturbation. Content-addressed by build
  params (already is).
- **REBUILD-UQ (`cell_dry_mass_fraction`).** The scalar it mutates is **already in the
  DB** — it is the `ecoli-metabolism` config's `cell_dry_mass_fraction` key
  (`metabolism.py:374`, used for GAM). REBUILD exists only because
  `generate_initial_state` reads the scalar off the *raw* `sim_data.mass`, which a
  config override does not reach. Resolution: regenerate `initial_state.json` from the
  DB with the scalar overridden — a **materialize-time override**, not a raw object.

So the design produces a transient raw object **only during a fit** (which is inherent
to fitting and never persisted), and otherwise operates on the DB + materialize-time
overrides.

## Goals

1. No code path **persists** a raw `SimulationDataEcoli` pickle: the fit stops writing
   `parca_state.pkl`; `save_sim_input`'s `simData.cPickle` + dill bundle is retired as a
   build product.
2. No code path **loads** a raw pickle fixture: the shipped source fixture is a param-DB
   dir; `build_cache` / `bridge` `PACKAGED_CACHE` resolve/load the DB.
3. Perturbations, media, and deep-UQ continue to work, DB-native (materialize-time
   overrides / `config_overrides` / DB-regenerated `initial_state`).
4. `measure_fit` reads fit-status from the DB (stored at materialize).
5. Behavior-neutral: a sim built the new way is bit-identical to one built the old way,
   proven (same discipline as I2's capstone).

## Non-goals / anti-goals

- Not re-running or re-validating the ParCa **fit** itself (its math is untouched).
- Not changing the param-DB schema's data content (only adding fit-status +
  initial-state scalars needed to retire the raw object).
- Not keeping a dual raw-pickle export "just in case" — a flag that re-persists the raw
  object would defeat goal 1. (If a genuine external consumer needs the legacy
  `simData.cPickle`, that is a separate, explicitly-flagged export, not the default.)
- Not touching the simulation runtime trajectory (I2 already proved DB-only runtime).

## Decomposition (three sub-increments, each independently testable)

**I3.1 — Fit ships the DB; stop persisting `parca_state.pkl`.**
The fit's materialized DB is the artifact. `cli/parca.py` stops writing `parca_state.pkl`
+ `parca_state.provenance.json` (provenance moves onto the DB, already done in I2's
`chassis_provenance(out/DB)`). The shipped/external fixture reference
(`data_loader._DEFAULT_PATH`, `bridge._PACKAGED_PARCA_STATE`, pyproject/docstrings)
re-points at a param-DB dir. Regenerate + commit the DB fixture (LFS) from a full fit.

**I3.2 — Consumers load the DB; retire the legacy bundle; perturbations → materialize-time.**
`build_cache` and `bridge` `PACKAGED_CACHE` resolve/load the param DB (no `load_parca_state`
/ `hydrate_sim_data_from_state`). Perturbations + media apply at materialize time on the
transient fit object (or, for the packaged path, a materialize-from-DB-source with a
perturbation override on transcript-initiation + initial_state). `save_sim_input`'s
`simData.cPickle` + dill bundle is removed from the build path. `load_parca_state` /
`hydrate_sim_data_from_state` retired once no caller remains.

**I3.3 — Migrate tooling: `measure_fit` + deep-UQ REBUILD.**
Store fit-status scalars (`mechanistic_fit_status`, relevant `cell_specs`/`conditions`
summaries) in the DB meta/extras at materialize; `measure_fit` reads the DB. Deep-UQ:
POST_PARCA unchanged (already DB-native); REBUILD params re-point to a DB-materialize
with the scalar overridden, regenerating `initial_state.json` (no `simData.cPickle` read).

## Approaches considered

- **(A) Ship a DB fixture, operate on DB + materialize-time overrides (chosen).** The
  transient raw object exists only inside a fit; everything downstream is DB. Fully
  realizes the goal; the hard consumers resolve at the DB layer (shown above).
- **(B) Keep the raw fixture as a transient fit input, stop only re-emitting raw pickles.**
  Rejected per the user's "also replace the source fixture": leaves a raw pickle loaded.
- **(C) Deep-UQ REBUILD re-runs the full fit per sample.** Rejected: ~3 min/sample vs the
  current ~2 s; the DB-regenerated-initial_state path gives the same result cheaply.

## Decisions (resolved by approver, 2026-12-25)

1. **Legacy `simData.cPickle` export** — **REMOVE entirely.** No `--emit-legacy-bundle`
   flag; the DB is the only build product. Re-add only if a real external consumer surfaces.
2. **DB fixture regeneration/commit** — regenerate from a full fit and commit the param-DB
   fixture via Git-LFS as part of I3.1; verify it round-trips bit-identically.
3. **Sequencing** — one branch (`parca-db-sole-artifact`), three reviewed sub-increments,
   one stacked PR (#22 on #21).

## Parity strategy

Each sub-increment holds bit-for-bit: a sim built via the new DB-only path must produce
signatures identical to the pre-I3 path. The I3 capstone generalizes I2's: build the
packaged/perturbed/UQ cases both ways (old raw-object path vs new DB path) and assert
`diff_signatures` equality — independent of the de5147b goldens.
