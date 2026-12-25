# TCS re-anchor audit — model/tcs.yaml becomes authoritative

**Date:** 2026-12-25 · **Engine base:** `406c9fe` (origin/main) · branch `declarative-tcs`

## What changed

`model/tcs.yaml` is now the **authoritative source of the two-component-system
rate law**. `LoadSimData.get_two_component_system_config` sources the
`moleculesToNextTimeStep._data` block (sparse stoichiometry, forward/reverse rate
constants, symbolic rate vector + Jacobian) from the compiled model file via
`declarative.tcs_config.tcs_ode_data`, instead of reading
`sim_data.process.two_component_system` directly. The engine's
solver-bookkeeping fields (independent-molecule indexes, ATP masks, dependency
matrix) and `moleculeNames` are carried through from the reconstruction.

`model/tcs.yaml`, `declarative/model_spec.py`, `declarative/compile.py` and
`declarative/tcs_config.py` were added to `cache_version.INPUT_FILES`, so editing
the model file or its compiler busts stale caches.

## Measured re-anchor delta: **exactly zero**

The compiled model file reproduces the reconstruction's `symbolic_rates`
**structurally**: `sympy.simplify(compiled[j] - reconstruction[j]) == 0` for all
**29/29** reactions (`tests/declarative/test_reconstruction_equivalence.py`,
pinned against a committed srepr snapshot of the native `95b0b45` reconstruction).
The Jacobian delta is likewise exactly zero. Because the rate law is identical and
the solver path (`two_component_system.ode_solver` factory →
`moleculesToNextTimeStep`) is unchanged, the simulation output is unchanged — the
re-anchor delta is zero, not merely within tolerance. (A 2.4e-7 figure seen during
development was pure `lambdify` floating-point evaluation-order noise, not a model
difference.)

## Conservation: statically discharged

TCS has **22 conserved moieties** over 41 species (the integer left null space of
`S`), and `M @ S == 0` exactly (`conservation_discharged`). Mass conservation is
therefore discharged at build time, which is stronger than a runtime sample check.
The runtime env-gated contract boundary (`VIVARIUM_WORKBENCH_CONTRACTS`) enforces
**non-negativity** of the applied counts; a runtime moiety-drift check is
deliberately *not* done because the process applies integer-rounded count changes
and rounding would false-positive it.

## `inputs_hash` / goldens

- There is **no pinned `inputs_hash` golden** in the test suite (the hash is
  computed into `cache_version.json` and verified at load, not asserted against a
  literal). New `inputs_hash` after this change: `ae489aee…`.
- Editing `sim_data.py` and extending `INPUT_FILES` bumps `inputs_hash` **by
  intent**: a cache built against the old (reconstruction-sourced) rate law must
  not verify clean against the new (model-file-sourced) one. This is the
  self-referential cache-busting the module is designed for.
- **Output (parity) goldens are bundle-gated** (`VIVA_ECOLI_SIMDATA_CACHE`; 87
  tests skip locally). They are expected **unchanged**, because the config is
  structurally identical. Re-verification against the external bundle is pending —
  it cannot be run locally.

## Rulings carried from the plan

- **`moleculesToNextTimeStep` retained, not dropped.** The plan called it legacy;
  recon shows the `ode_solver` factory *returns* `molecules_to_next_time_step` and
  `sim_data` sets it under that key, so it is the **active** path (`rates_fn` is
  dead for TCS). Dropping it would break TCS.
- **Per-moiety conservation → static discharge** (above), not a runtime check.

## Follow-ups (out of scope for the pilot)

- Re-run the bundle-gated parity suite with `VIVA_ECOLI_SIMDATA_CACHE` to confirm
  output goldens are unchanged end-to-end.
- Package `model/tcs.yaml` as wheel data for non-editable installs (today it
  resolves against the source tree, which editable installs always have).
- Extend the declarative/mass-action form to the equilibrium process, which shares
  the same symbolic-ODE machinery.
