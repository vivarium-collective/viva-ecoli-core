# Data-Only Light Slices — Implementation Plan

> Phase-3 continuation of the elongation data-only slice (PR #6, merged). Applies the SAME proven pattern to the remaining non-metabolism configs that still carry `_function` refs / callables, one config at a time, on one branch, batched into one PR.

**Goal:** Make every non-metabolism `ecoli-*` config a true zero-callable, data-only DB config — the embedded `_function`-ref calculators lifted into process-owned pure functions fed by plain data — with bit-for-bit parity held throughout.

**Spec / precedent:** `docs/superpowers/specs/2026-12-20-elongation-data-only-slice-design.md` (Approach A; the elongation slice is the worked example).

## Global Constraints
- **Parity is the invariant.** Run on the numpy-2.4.6 canonical venv + bundle; bit-for-bit green (baseline + colony) after every slice:
  `cd <worktree> && PYTHONPATH=$(pwd) VIVA_ECOLI_SIMDATA_CACHE=/Users/eranagmon/code/v2ecoli/out/cache VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1 /Users/eranagmon/code/viva-ecoli-core/.venv/bin/python -m pytest <target> -q`
- **Only the target config changes** each slice. Other configs keep their `_function`/bound-method injections (metabolism especially — deferred). The legacy shim `_unwrap_legacy_function_refs` (core.py) is extended per slice to strip the newly-extracted keys for the target config ONLY.
- `viva_` prefix; no v2ecoli co-install; **no AI attribution** on commits/PRs; squash-merge; work only in the `viva-ecoli-core--dataonly-light` worktree. Compiled `.so` already present (gitignored).
- **Metabolism is OUT of scope** (needs the mass-conservation structural-guarantee design decision).

## Per-slice recipe (one config at a time)
For each config C with `_function` ref(s) F:
1. **Locate** F's injection in `library/sim_data.py` (the `"_function"` key + inline data) and the original body in the function registry / reconstruction source; find the consumer call site in the process.
2. **Validation choice:** if the calculator runs every tick in BASAL (most do), bit-for-bit parity validates the extraction — no separate oracle needed. If it is NOT basal-exercised (e.g. only fires in a non-basal regime), capture a small differential oracle in the exercising regime FIRST (like the elongation import/export case).
3. **Extract** F's body verbatim into a pure module (`library/<area>.py`), fed by the inline data; drop the `"_function"` key in the getter (keep data); rewire the consumer to call the pure fn.
4. **Legacy compat:** extend `_unwrap_legacy_function_refs` to strip F's key for config C (scoped), with a focused test.
5. **Zero-callable assertion** for C (extend the zero-callable gate or add a per-config check): config + materialized rows carry no `bound_method`/`alias`/`object`/`_function` for C.
6. **Gate:** bit-for-bit parity green (+ differential if used). Commit.

## Config worklist (callable/_function counts from the pre-#6 DB; elongation DONE)
- [ ] **equilibrium** — 1 `_function` (`equilibrium.ode_solver`)
- [ ] **tf-binding** — 1 `_function` (`transcription_regulation.p_promoter_bound_tf`)
- [ ] **two-component-system** — 1 `_function` (`two_component_system.ode_solver`)
- [ ] **polypeptide-initiation** — 2 `_function`
- [ ] **chromosome-replication** — 2 `_function` (`mass.get_dna_critical_mass`, `replication.make_elongation_rates`)
- [ ] **transcript-elongation** — 2 `_function` (+ switch-heavy process → de-switch step like elongation Task 2)
- [ ] **transcript-initiation** — 1 object + 4 `_function` (+ switch-heavy process → de-switch step)
- [ ] **exchange_data** — 2 `object` nodes (data bundle, not a process; may be a serialization fix)

## Review Focus
- **Shared-file serialization:** every slice edits `sim_data.py` + `core.py`; slices run strictly serially on one branch so each sees the prior's commits.
- **Verbatim lift:** each pure fn must match its original body (the registry factory / reconstruction method), not a reimplementation — parity catches basal-exercised divergence; a non-basal calculator needs a differential oracle.
- **Shim scoping:** each `_unwrap_legacy_function_refs` extension must strip ONLY the target config's keys, leaving other configs' callables intact.
- **ODE-solver `_function`s** (equilibrium, TCS): confirm the solver closes over only storable data (the DB showed no object/bound nodes for these, so the data is already inline) and the lifted solver reproduces the trajectory.
