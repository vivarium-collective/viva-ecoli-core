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

`dy/dt = S · r(y)`, so the full right-hand side is pinned by verifying **both**
factors against the reconstruction (committed snapshot of the native `95b0b45`
reconstruction, `tests/declarative/test_reconstruction_equivalence.py`):

- **Rate law `r(y)`:** `sympy.simplify(compiled[j] - reconstruction[j]) == 0` for all
  **29/29** reactions, and the Jacobian delta is exactly zero.
- **Stoichiometry `S`:** `assemble_stoichiometry(model)` equals the reconstruction's
  `stoich_matrix()` **element-for-element** (41×29). This is verified separately and
  deliberately: **every TCS reaction has `rate_rev == 0`**, so the product (S>0)
  species do not appear in `symbolic_rates` at all — they enter the dynamics only
  through `S`. A rate-law-only check would therefore miss a wrong `products:`
  coefficient; pinning `S` closes that gap.

Because both `r(y)` and `S` are identical and the solver path
(`two_component_system.ode_solver` factory → `moleculesToNextTimeStep`) and the
reconstruction-sourced bookkeeping are unchanged, the simulation RHS is provably
identical — the re-anchor delta is zero, not merely within tolerance. (A 2.4e-7
figure seen during development was pure `lambdify` floating-point evaluation-order
noise, not a model difference.) End-to-end confirmation against the external parity
bundle remains pending (it cannot be run locally).

## Conservation

TCS has **22 conserved moieties** over 41 species (the integer left null space of
the model's `S`). Note `conservation_discharged` checks `M @ S == 0`, which holds
for *any* `S` by construction — it is a self-consistency guard (the network has a
non-trivial conservation structure and the `tcs_ode_data` guard refuses a fully
open network), **not** an independent proof that the model matches the
reconstruction. That equivalence is established by the `S`-equality and rate-law
tests above. Because the model's `S` equals the reconstruction's and `M @ S == 0`,
the continuous ODE conserves every moiety by construction — stronger than a runtime
sample check.

The runtime env-gated contract boundary (`VIVARIUM_WORKBENCH_CONTRACTS`) enforces
**non-negativity** of the applied counts; a runtime moiety-drift check is
deliberately *not* done because the process applies integer-rounded count changes
and rounding would false-positive it.

## Contract wiring (scope note)

The TCS `Step` keeps its pre-existing class-level `ProcessContract` (the method-true
statement in `two_component_system.py`). `declarative.contract.build_contract`
renders an equivalent contract *from the model file* for introspection, but is not
attached to the Step at runtime, and `check_pre` is not wired. Runtime enforcement
is limited to the env-gated non-negativity check plus the build-time conservation
and equivalence guarantees. Fuller runtime contract attachment (`build_contract`
on the Step, `check_pre`) is a deliberate follow-up, not part of this pilot.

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
