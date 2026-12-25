# Eliminate `chassis.pkl` — the parameter DB is the sole data authority

**Status:** approved 2026-12-25 · Increment 2 (I2) of the
[ParCa → param-DB-direct program](2026-12-25-parca-to-paramdb-direct-and-generated-model-files.md).

## Intent

Drop the pickled `SimulationDataEcoli` (`chassis.pkl`) from every parameter-DB
bundle. After this increment the DB content — `parameters.duckdb` + `arrays/` +
`__sim_data_extras__` + `initial_state.json` — is the sole authority a bundle
carries. No bundle ships a monolithic pickled object; the object exists only
transiently in-process during a fit, and is never persisted.

This is the on-disk half of the program's goal ("ParCa → param DB, no
intermediate simData object with a pickle"). The runtime half is already done:
a fresh DB carries `__sim_data_extras__`, the canonical runtime decodes all 27
cached configs + extras touching **no** raw object, and a fail-loud guard
(`core.py`, `_load_param_db_core`) forbids a fresh-DB runtime from ever
constructing a raw `SimulationDataEcoli`.

## Background — what `chassis.pkl` does today

The dependency map (recon 2026-12-25) found `chassis.pkl` serves exactly two
roles:

1. **Data fallback.** `LoadSimData.from_param_db` delegates any *non-cached*
   config name (anything outside `all_cached_config_names()`) and the
   legacy `unique_names`/`dry_mass_inc_dict` getters to a lazily-unpickled
   chassis. For a **fresh** DB (one carrying `__sim_data_extras__`) this is
   already dead: the runtime requests only the 27 cached names, extras come
   from the DB, and the guard raises if anything builds a raw loader. The only
   remaining readers are *legacy* DBs (no extras) and *tooling* (UQ injection,
   declarative introspection).

2. **Compaction base-invariance** — load-bearing. The per-condition compaction
   (`overlay.py`) factors a shared condition-neutral base out of each fit:
   - `assert_base_invariants` re-neutralizes the staging chassis and
     **byte-compares** it against the stored base chassis (the proof that the
     base is seed/condition-invariant, modulo `.condition`);
   - `base_ref.json` records `base_chassis_sha256`, and `_validate_thin_base`
     (`resolve.py`) **fails loud** at open time if the base chassis is missing
     or its sha mismatches.

   This is the only hard "chassis absent → error" coupling in the read path.

## Goals

- No `chassis.pkl` written by `materialize_param_db` or by the compaction base
  promotion.
- The compaction base-invariance proof and the thin-dir open-time gate are
  re-based onto **DB content**, not pickle bytes, with the same fail-loud
  strength.
- Behavior-neutral: a sim driven from a chassis-free bundle produces output
  byte-identical to the same bundle with a chassis present.
- The existing compaction guarantees (base promoted once, thin == full on
  recompose, round-trip, seed-invariance) stay green.

## Non-goals / anti-goals

- **Not** rewriting the 27 config selectors to read from the composite state
  instead of a transient object. The object is already discarded after a fit;
  persisting nothing is the goal, not forbidding the transient. (A later
  increment may do this; it buys little once the pickle is gone.)
- **Not** supporting legacy (pre-extras) DBs without a chassis — see R1.
- **Not** changing the ParCa fixture `parca_state.pkl` or its provenance chain
  (`cache_version.py`); that is a different "chassis" and out of scope.

## Approach — re-base invariance onto DB content

Introduce `base_content_fingerprint(dir) -> str`: a stable hash over the
condition-invariant base content — the base `parameters.duckdb` `params` rows,
`arrays/arrays.parquet`, and `__sim_data_extras__`. These are exactly the bytes
`test_seed_invariance_probe` already asserts are identical across seeds, so the
fingerprint is a faithful stand-in for the neutralized-pickle byte-equality.

- `assert_base_invariants(stage_dir, base_dir)` compares
  `base_content_fingerprint(stage_dir)` against `base_content_fingerprint(base_dir)`
  (was: re-neutralize chassis + `filecmp`). Same `BaseArtifactMismatch` on drift.
- `split_to_base_overlay` writes `base_ref.json` with
  `base_content_sha256 = base_content_fingerprint(base_dir)` (was
  `base_chassis_sha256`), and `_land_base` no longer writes a neutral chassis.
- `_validate_thin_base` gates the open on `base_content_sha256` against the base
  dir's recomputed fingerprint (was: hash the base chassis file). Same
  `ParamDBMissingBase` on missing/mismatched base.
- `materialize_param_db` stops writing `chassis.pkl`; `meta.json` carries the
  build/config provenance without the chassis artifact hash.
- `resolve_chassis` / the `from_param_db(raw_sim_data_path=...)` seam: a bundle
  with no chassis resolves to `None`, which the runtime already tolerates.

## Rulings (approved)

- **R1 — legacy DBs without `__sim_data_extras__` are unservable without a
  chassis.** They now **fail loud** with a "re-materialize this DB (it predates
  `__sim_data_extras__`)" error instead of silently requiring a pickle. Every
  current/fresh materialize writes extras, so this affects only pre-extras DBs;
  all ecosystem bundles checked are fresh.
- **R2 — non-cached getters from a param-DB loader are removed.** A non-cached
  name on a `from_param_db` loader raises a clear error naming the config and
  pointing tooling at a live `sim_data=` loader. No simulation-runtime path
  needs them; the affected consumers are tooling (UQ injection, declarative
  introspection), and the ~3 delegate-mechanism tests are updated to assert the
  new fail-loud contract.

## Parity strategy

The native Phase-1 goldens are currently red in this workspace (a pre-existing
bundle↔golden mismatch, independent of this work), so the capstone does **not**
compare against them. Instead it proves **chassis-free ≡ chassis-present**: the
same fresh bundle is run once as-is (chassis present) and once with
`chassis.pkl` removed, and the two runs' outputs must be byte-identical. That
isolates exactly what this increment changes.

## What's left to the plan

Five parity-gated tasks: (1) `base_content_fingerprint` + re-based
`assert_base_invariants`/`base_ref.json`/`_validate_thin_base`, chassis still
written; (2) stop writing `chassis.pkl` (materialize + `_land_base`), drop the
`meta.json` chassis hash; (3) R1 + R2 fail-loud and tooling-test updates;
(4) `resolve_chassis` / `migrate` / provenance cleanup; (5) chassis-free ≡
chassis-present run-parity capstone.
