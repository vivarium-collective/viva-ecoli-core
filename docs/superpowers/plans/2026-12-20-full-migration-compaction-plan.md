# Full Data-Only Migration & Compaction — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan batch-by-batch. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Finish making the `viva-ecoli-core` whole-cell model **pure parameter settings + pure scientific code**: every parameter-config bundle data-only (no callables, no pickled functions), the data-only DB fully **in place of** the live `sim_data` object at runtime, and a streamlined `ecoli_baseline` initialize that loads + caches the simulator.

**Architecture:** Continues the established slice pattern (merged PR #6 elongation; PR #7 the 5 light slices): lift each embedded calculator verbatim into a process-owned **pure function** in `viva_ecoli_core/library/`, flatten its `_data` under the config key, and validate by **bit-for-bit parity** (calculators dark in baseline pinned by **differential oracles**). Then retire the residual live-`sim_data` reach-throughs by moving their data into the DB, and cache the built simulator.

**Tech Stack:** Python, numpy 2.4.6 parity venv, DuckDB content-addressed param store, process-bigraph composites.

**Spec:** this document (design decided with the user: real de-dill now; metabolism data-only now, mass-conservation deferred; full `sim_data` decouple). Prior slice recipe: `docs/superpowers/plans/2026-12-20-dataonly-light-slices-plan.md`.

## Global Constraints

- **Bit-for-bit parity is the gate.** `tests/test_parity_gate.py` (baseline + colony) + `tests/paramdb/test_native_db_parity.py` must stay bit-for-bit green, run FROM the worktree on the numpy-2.4.6 canonical venv `/Users/eranagmon/code/viva-ecoli-core/.venv` with `VIVA_ECOLI_SIMDATA_CACHE=/Users/eranagmon/code/v2ecoli/out/cache VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1`. Never the `--workbench` venv (numpy 2.5.5 → silent drift).
- **Dark calculators need a differential oracle.** Any extracted calculator not exercised by baseline+colony parity (verify with a spy) is pinned by a bitwise original-factory-vs-pure-fn oracle on a committed fixture.
- **Scope split:** data-only extraction and the `sim_data` decouple are IN scope. Per-process **de-switching** (mode flags: `mechanistic_replisome`, `trna_attenuation`, `ppgpp_regulation`, metabolism's `mass_conservation`) is OUT — a bool flag left in place is correct. Metabolism's mass-conservation structural-guarantee redesign is explicitly deferred.
- **Legacy shim:** reuse/extend the generic `_strip_legacy_function_refs(cfg, keys)` in `core.py`; in Batch C fold all per-config shims into one table-driven helper.
- **No AI attribution** in any commit or PR (hard repo rule). Commits authored Eran.
- **One branch per batch, one PR per batch** (not one giant PR). Never auto-merge; the user approves every merge.

## Review Focus

- **Lift fidelity** — each pure fn a verbatim lift; highest-severity risk is a transcription error in an oracle-only (dark) calculator. (metabolism has 15 calculators.)
- **Shape agreement** — fresh-getter flat shape == legacy-unwrapped shape == consumer, for every migrated key and both load paths.
- **De-dill correctness** — the source-as-data equilibrium/TCS kernels must reproduce the dilled functions bit-for-bit (same float op order), or parity fails. Prove it; do not hand-rewrite the rate law.
- **Decouple completeness** — after Batch C, assert the runtime constructs NO live/raw `sim_data` on the canonical path (grep + a runtime guard). A missed reach-through is a latent crash on a DB-only deployment.
- **Init-cache correctness** — a cached simulator must not leak mutable state between initializes (seeds, stochastic RNG, per-agent growth state) → would silently break determinism/parity.

---

## Batch A — metabolism + metabolism_redux data-only

Same recipe as the light slices (see the prior plan's per-slice recipe). 15 `_function` refs across the two configs, 0 dill. Heaviest batch — many calculators; coverage-spy each and oracle any that are dark in baseline.

### Task A1: metabolism_redux config data-only (8 `_function` refs)
- **Files:** `library/sim_data.py` (`get_metabolism_redux_config`), new/extended pure modules under `library/` (e.g. `library/metabolism.py`), `core.py` (`_METAB_REDUX_KEYS` via `_strip_legacy_function_refs`), consumer process/steps, `tests/dataonly_light/test_metabolism_redux.py`.
- Lift each of the 8 factories verbatim; flatten `_data`; rewire consumers; shim both load sites; zero-callable test; coverage-spy + oracle for any dark calculator.
- Gate: parity bit-for-bit green + new tests.

### Task A2: metabolism config data-only (7 `_function` refs)
- As A1 for `get_metabolism_config`; reuse any kernel A1 already lifted. `_METAB_KEYS`. `tests/dataonly_light/test_metabolism.py`.
- Note `mass_conservation` flag stays (deferred). Gate: parity green + tests.

**Deliverable:** all 10 callable-bearing configs data-only → the param DB is fully data-only. PR: "metabolism data-only".

## Batch B — de-dill equilibrium + two-component-system

### Task B0 (spike): de-dill feasibility
- Confirm how `_rates`/`_rates_jac` are generated (sympy codegen → source string, non-jit + jit). Decide the store form: **generated source as a text data field** (default, bit-for-bit safe), vs a generic mass-action kernel (only if it reproduces parity bit-for-bit). Record the decision in the ledger. Throwaway.

### Task B1: equilibrium data-only (de-dill)
- **Files:** `library/sim_data.py` (`get_equilibrium_config` — replace `rates_fn_dill`/`rates_jac_fn_dill` with the chosen data form), `library/equilibrium.py` (pure factory that rebuilds the solver from data, no `dill.loads`), `core.py` shim, consumer, `tests/dataonly_light/test_equilibrium.py`.
- The config must contain NO base64/dill blob and NO callable; the solver is rebuilt from arrays (+ source text if route B) at load.
- Gate: parity bit-for-bit green (equilibrium runs every tick) + a test asserting the config has no dill/callable + the rebuilt solver matches the dilled one bitwise on a fixture.

### Task B2: two-component-system data-only (de-dill)
- As B1 for `get_two_component_system_config` / `library/two_component_system.py`.

**Deliverable:** the param DB carries ONLY plain data (arrays/scalars/dicts/text) — no pickled callables anywhere. PR: "de-dill equilibrium + TCS".

## Batch C — full `sim_data` decouple

Retire every residual live/raw `sim_data` reach-through so the runtime never constructs a `LoadSimData.sim_data` on the canonical path.

### Task C1: migrate residual sim_data data into the DB
- **Reach-throughs (from recon):** unique-molecule definitions + `dry_mass_inc_dict` (`core.py:899/902`), unique_update step data (`_helpers.py:1397`), division step data (`_helpers.py:1838`), mass/bulk classification (`composites/_distilled_state.py`).
- Add these as data to the materialized bundle/DB (getter + materialize + reader), consumed by the `CachedConfigLoader`/`_MockSimData` stand-in (extend it to serve them), so no raw `sim_data` is needed at runtime.
- Gate: parity green on the native DB path with the raw-`sim_data` fallback disabled.

### Task C2: retire raw-sim_data fallbacks + consolidate shims
- Remove/guard the `loader._raw_loader(...).sim_data` fallbacks now that the data is in the DB. Add a runtime assert/guard that the canonical DB path builds no live `sim_data`.
- Fold the per-config legacy shims (`_unwrap_legacy_function_refs`, `_unwrap_legacy_tf_binding`, `_strip_legacy_function_refs` + all `_<CONFIG>_KEYS`) into ONE table-driven helper covering every migrated key at every load site (closes final-review Important-1).
- Gate: parity green; grep shows no canonical-path raw `sim_data` construction.

**Deliverable:** the data-only DB fully in place of the `sim_data` object. PR: "full sim_data decouple".

## Batch D — streamline `ecoli_baseline.initialize` (simulator caching)

### Task D1: load + cache the built simulator
- **Files:** `composites/ecoli_baseline.py` (the generate/initialize path), building on the existing `process_cache` (`_get_step_config`) + memoized `load_cache_bundle`.
- Cache the loaded simulator/composite build so repeated initializes (multiseed founders, colony daughters, repeated runs) reuse it instead of rebuilding. Key the cache on the inputs that determine the build (cache_dir/bundle hash, features, media); must NOT share mutable per-run state (seed, RNG, emergent-growth) — derive those per-initialize.
- Gate: parity bit-for-bit green (determinism preserved) + a timing check showing a second initialize is substantially faster + a test that two initializes with different seeds stay independent.

**Deliverable:** fast repeated initialize without parity/determinism regression. PR: "cache simulator in ecoli_baseline initialize".

---

## Self-review notes
- Ordering: A (finish data-only) → B (de-dill) makes the DB fully data-only before the decouple; C depends on A+B being merged (the decouple touches the same getters/loaders); D is independent and could run anytime but is placed last. Each batch is its own worktree+PR off the latest main.
- The slice recipe, parity-env details, `.so` copy step, and coverage/oracle mechanics are in the prior light-slices plan — implementers read that as the pattern reference.
