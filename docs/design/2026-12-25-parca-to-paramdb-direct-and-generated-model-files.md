# ParCa → param DB direct, with ParCa-generated model definition files

**Status:** design — awaiting approval before any code.
**Author:** Eran.
**Date:** 2026-12-25.

## Intent

Make the param DB the single, authoritative, inspectable representation of the
fitted model, produced **directly** from ParCa, with the declarative model
definition files **generated from the raw-data reconstruction** so the model
adapts to ParCa's inputs instead of being a hand-maintained mirror. Eliminate the
opaque `SimulationDataEcoli` pickle intermediate.

Governing goal (unchanged): *the model logic flows down from ParCa → param DB →
sim with no hidden, hard-to-locate assumptions.* Today two things cut against
that: (1) the model's structure lives in a hand-authored YAML that must be kept
in sync with the reconstruction by hand (a `ValueError` fires when it drifts),
and (2) the fit is carried by a ~300 MB `SimulationDataEcoli` object serialized as
`simData.cPickle` / `chassis.pkl` that nothing can inspect and that the param DB
still delegates to for everything not yet materialized.

## Goals

- ParCa-generated declarative model files (`declarative/models/*.yaml`),
  **committed** and **fail-loud on drift** from the reconstruction.
- The param DB written **directly** from ParCa's output, authoritative for all
  leaf data the simulation reads.
- No `SimulationDataEcoli` object and no `chassis.pkl` / `simData.cPickle` at the
  end of the program — the sim reads only the DB + the generated model files.
- Bit-for-bit signature parity preserved at **every** increment (the existing
  goldens are the gate).

## Non-goals

- Rewriting the ParCa fitting mathematics. ParCa's numeric steps are unchanged;
  only where their outputs *land* changes.
- A standalone manifest runner (covered + declined in the model-manifest design).
- Changing the rate-law *forms*. The symbolic rate law (how `kf`/`kr` combine) is
  a modeling choice that stays declarative; ParCa supplies structure + constants,
  not the law form.

## Key finding that makes this tractable

**ParCa is already a process-bigraph composite.** `build_parca_composite`
(`processes/parca/composite.py`) assembles a `Composite` from an ordered
`STEP_ORDER` of fitting steps, each writing to **typed, per-sub-object store
paths** (`STORE_PATH`, e.g. the `transcription` port lands at
`['process','transcription']`). `run_parca` returns `composite.state`. The
`SimulationDataEcoli` object is **assembled from** that store state.

Consequences:

- "ParCa writes the DB directly" is **re-targeting the composite's output store to
  param-DB tables**, sub-object by sub-object — not a math rewrite.
- The genuine residual is the object's computed **methods** (bound methods,
  derived properties) that selectors call — this is what `chassis.pkl` exists for
  (`materialize` exports it "for the live-object consumers"; the DB loader
  *delegates* to it via `LoadSimData.from_param_db(..., raw_sim_data_path=chassis)`).
  Eliminating the object means converting those methods to precomputed DB values
  or pure functions over DB data.

## Approaches considered

1. **Keep the object as a transient, kill only the on-disk pickle.** Rejected by
   the owner — leaves the object (and its opaque method surface) as the authority.
2. **Big-bang ParCa rewrite to emit the DB.** Rejected — the fit is numerically
   delicate and the object threads through fitting steps; an atomic flip is
   unreviewable and un-gatable.
3. **Staged re-targeting of ParCa's composite output + staged method migration,
   parity-gated per increment (chosen).** Exploits the composite structure: move
   data sub-object by sub-object, convert method-consumers one at a time, keep the
   goldens green throughout. The object shrinks to nothing incrementally.

## The program

Each increment is independently shippable and gated by the signature goldens
(`tests/paramdb/test_native_db_parity.py` + the capstone identity test).

### Increment 1 — ParCa-generated, committed, verified model files (change 2)

**This increment, in buildable detail.** The reconstruction is already treated as
authoritative: `equilibrium_ode_data` fails loud unless `model_species ==
recon_names`, and `_equilibrium_ode_data` says outright *"regenerate it from the
reconstruction."* I1 makes that regeneration real.

Deliverables:

- `declarative/model_generate.py`:
  - `generate_equilibrium_spec(recon) -> ModelSpec` — species from
    `recon.molecule_names`; one reaction per stoichiometry column of
    `recon._stoichMatrix`; each reaction's `rate_fwd`/`rate_rev` from a **fixed
    rate-law template** (the mass-action form the committed YAML already encodes),
    parameterized per reaction. No numbers baked — the srepr stays `kf`/`kr`-symbolic
    (rates flow from ParCa at materialize, exactly as today).
  - `generate_tcs_spec(recon) -> ModelSpec` — same shape against
    `sim_data.process.two_component_system`.
  - `write_model_file(spec, path)` — serialize a `ModelSpec` back to the YAML
    shape `load_model_spec` reads (round-trip: `load_model_spec(write_model_file(
    generate_*(recon))) == generate_*(recon)`).
- A generator entry point run at fit time (in `materialize` / the ParCa forward
  path) that writes the two YAMLs into their committed location.
- **Drift gate** (reuse the existing contract): a test that regenerates each spec
  from a reconstruction and asserts the committed YAML is byte-equal; CI fails if a
  hand-edit or a reconstruction change drifted the committed file. This upgrades
  the current runtime `ValueError` into a build-time guarantee.

Tests (TDD): round-trip generate→load identity; generated species/stoich equal the
reconstruction; generated rate-law srepr equals the current committed YAML's (so
I1 is behavior-neutral — the param DB is byte-identical); the drift gate.

Risk: low. The reconstruction is already authoritative; I1 only removes the manual
sync. Parity: the materialized param DB must stay byte-identical (asserted).

### Increment 2 — param DB written directly from ParCa's composite stores

Write ParCa's composite leaf data straight into `parameters.duckdb` (per sub-object
→ tables), making the DB the authoritative **data** sink at fit time. The object is
still assembled transiently for the method-consumers (I3+). Parity: the configs the
DB serves must stay byte-identical to the object-sourced ones (the existing
`assert_configs_equal` / native-DB parity gate).

### Increment 3… — migrate the live-object method-consumers

Inventory the `chassis.pkl` delegate reads (`LoadSimData.from_param_db` fallbacks:
unique-molecule defs, non-cached params, any bound-method consumers such as
Metabolism / ExternalState). Convert each to a precomputed DB value or a pure
function over DB data, one sub-object at a time, parity-gated. When the last
consumer is migrated, stop writing `chassis.pkl` and stop assembling the object:
ParCa → DB is direct, the pickle is gone.

## Rollout / safety

- Worktree-per-increment; squash-merge; each increment its own PR.
- Every increment keeps the signature goldens bit-for-bit green; a drift is a stop.
- I1 is behavior-neutral by construction (asserted byte-identical param DB), so it
  can land first with near-zero risk and gives I2+ their generator seam.

## Open questions for the owner

- **Sequencing:** recommend I1 first (above). Confirm, or start at I2.
- **Rate-law template location (I1):** keep the law form in a small template module
  the generator reads, or inline it in `model_generate.py`? (Recommend a template
  module, so adding a declarative process later is "add its template.")
