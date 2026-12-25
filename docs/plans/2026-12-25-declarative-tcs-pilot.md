# Declarative TCS pilot — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Author the two-component-system (TCS) process as a readable declarative model file that compiles to the engine's existing symbolic-ODE path, carries a checkable `bigraph_schema.ProcessContract`, and becomes the authoritative source for TCS's rate law — with the re-anchor delta vs the reconstruction measured, not assumed.

**Architecture:** A new `viva_ecoli_core/declarative/` subpackage loads `model/tcs.yaml` (symbols, species, reactions with infix rate-law expressions, parameters, contract), compiles the rate laws to `sympy.Matrix` form, and feeds the **existing** back half (`library/symbolic_ode.py` srepr round-trip → `wholecell/build_ode.py` → the `two_component_system.ode_solver` factory). A contract module builds a `ProcessContract` and checks pre/post predicates at the process boundary. The last task flips `sim_data` to compile TCS from the model file and re-anchors the affected goldens.

**Tech Stack:** Python 3.12, sympy 1.14, scipy, PyYAML, `bigraph_schema.ProcessContract`, pytest. All already installed in the engine `.venv`.

**Spec:** `docs/design/2026-12-25-declarative-model-and-contracts-design.md` (read it, including the "Recon addendum" — the symbolic/Jacobian/serialization back half already exists and is reused, not rebuilt).

## Global Constraints

- **Option B — re-anchor, not bit-for-bit parity.** The model file is a faithful, authoritative reference; the vEcoli/reconstruction delta is measured.
- **Reuse the back half.** `library/symbolic_ode.py` (`matrix_to_srepr`/`srepr_to_matrix`/`tcs_rates`), `wholecell/build_ode.py` (`derivatives`/`derivatives_jacobian`), and the `two_component_system.ode_solver` factory are consumed unchanged. Do not duplicate srepr handling or ODE compilation.
- **Model file is YAML**; the compiled pbg config stays JSON/dict.
- **`sim_data.py` is a cache-hashed `INPUT_FILE`** (`library/cache_version.py::INPUT_FILES`). Only Task 5 edits it; that bumps `inputs_hash` **by intent** and re-anchors the cache-version golden — no other task may edit an `INPUT_FILE`.
- **Contract enforcement is env-gated** by `VIVARIUM_WORKBENCH_CONTRACTS` (match the ecosystem; off by default).
- **No AI attribution** in commits. Author as `git -c user.name=Eran -c user.email=agmon.eran@gmail.com`.
- **Worktree discipline:** all work in `viva-ecoli-core--declarative-tcs`; canonical checkout read-only. Run tests with `PYTHONPATH=<worktree>` prepended so the worktree source wins over the editable install.

## Review Focus

- **Malformed / undefined-symbol rate law** → the loader must raise `SpecError`, never silently build a wrong RHS. (Task 1 tests.)
- **Jacobian correctness** → symbolic `∂r/∂y` must agree with finite-difference, not just "sympy returned something". (Task 2 tests.)
- **Arbitrary integer stoichiometry** (coeff ∉ {−1,0,+1}) → S assembly must handle it; `viva-reaction-transport`'s {−1,0,+1} limit must not leak in. (Task 2 tests.)
- **Conservation per moiety, not total count** → the post-condition predicate must check conserved *moieties* (e.g. total HK across phospho-forms), or legitimate synthesis/open reactions false-positive. (Task 4 tests.)
- **Compiled-vs-reconstruction numeric mismatch** → must be caught *before* re-anchoring, so a residual delta is attributable to the solver, not a transcription bug in `tcs.yaml`. (Task 3 tests.)

---

### Task 1: Model-file schema + loader/validator

**Files:**
- Create: `viva_ecoli_core/declarative/__init__.py`
- Create: `viva_ecoli_core/declarative/model_spec.py`
- Create: `model/tcs.yaml` (initial, hand-authored from the reconstruction — see Task 3 for the source of truth it must match)
- Test: `tests/declarative/test_model_spec.py`

**Interfaces:**
- Produces: `@dataclass Symbol(name: str, unit: str, description: str)`; `@dataclass Reaction(id: str, stoichiometry: dict[str, int], rate: str)` (`rate` is an infix expression string over declared symbols/species); `@dataclass ModelSpec(symbols: dict[str,Symbol], species: list[str], reactions: list[Reaction], parameters: dict[str,float], contract: dict)`; `load_model_spec(path: str) -> ModelSpec`; `class SpecError(ValueError)`.

- [ ] **Step 1: Write failing tests** `tests/declarative/test_model_spec.py`:
  - `test_loads_valid_spec`: a minimal valid YAML → a `ModelSpec` with the expected species/reactions/parameters.
  - `test_rate_with_undefined_symbol_raises`: a reaction whose `rate` names a symbol not in `symbols`/`species`/`parameters` → `SpecError`.
  - `test_malformed_rate_expression_raises`: `rate: "k_f * ("` → `SpecError`.
  - `test_stoichiometry_species_not_declared_raises`: stoichiometry keys a species absent from `species` → `SpecError`.
- [ ] **Step 2: Run, verify they fail** — `PYTHONPATH=$PWD .venv/bin/python -m pytest tests/declarative/test_model_spec.py -q`. Expected: FAIL (module missing).
- [ ] **Step 3: Implement** `model_spec.py` — dataclasses + `load_model_spec` (PyYAML `safe_load`) + validation. Validate each `rate` by `sympy.sympify` against the allowed symbol set; map `SympifyError`/`SyntaxError` → `SpecError`. Author `model/tcs.yaml` with the TCS species/reactions (placeholder rate laws, finalized in Task 3).
- [ ] **Step 4: Run, verify pass.**
- [ ] **Step 5: Commit** (`feat(declarative): model-file schema + loader/validator`).

### Task 2: Rate-law compiler + stoichiometry assembly

**Files:**
- Create: `viva_ecoli_core/declarative/compile.py`
- Test: `tests/declarative/test_compile.py`

**Interfaces:**
- Consumes: `ModelSpec` (Task 1).
- Produces: `assemble_stoichiometry(spec) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]` returning sparse `(I, J, V)` plus the dense `S` (species × reactions, arbitrary integer entries); `compile_rates(spec) -> tuple[sympy.Matrix, sympy.Matrix]` returning the rate-vector matrix `r(y)` and its Jacobian `∂r/∂y` (via `sympy.Matrix.jacobian` over the species symbols, ordered by `spec.species`).

- [ ] **Step 1: Write failing tests** `tests/declarative/test_compile.py`:
  - `test_stoichiometry_arbitrary_integer`: a 3-species/2-reaction spec incl a coefficient of `2` and a `-2` → dense `S` matches the hand-written matrix (Review Focus: arbitrary integer stoichiometry).
  - `test_rate_vector_matches_handvalue`: a mass-action reaction `k_f*A*B` evaluated at a known `(A,B)` → the compiled rate value matches.
  - `test_jacobian_matches_finite_difference`: for the same spec, the compiled Jacobian at a random state agrees with a central finite-difference of the rate vector to `1e-6` (Review Focus: Jacobian correctness).
- [ ] **Step 2: Run, verify fail.**
- [ ] **Step 3: Implement** `compile.py` — build sympy `Symbol`s for each species (order = `spec.species`), `sympify` each `rate` into the rate vector `sympy.Matrix`, `.jacobian(species_symbols)` for the Jacobian; assemble `S` by scattering each reaction's stoichiometry column.
- [ ] **Step 4: Run, verify pass.**
- [ ] **Step 5: Commit** (`feat(declarative): rate-law + Jacobian compiler and stoichiometry`).

### Task 3: Equivalence to the reconstruction (the re-anchor measurement)

**Files:**
- Modify: `viva_ecoli_core/declarative/compile.py` (add `to_factory_config`)
- Modify: `model/tcs.yaml` (finalize rate laws to match the reconstruction)
- Create: `tests/declarative/fixtures/tcs_reconstruction_rates.srepr.json` (committed snapshot of the reconstruction's `symbolic_rates` / `symbolic_rates_jacobian` srepr + the sampled-state reference values)
- Test: `tests/declarative/test_reconstruction_equivalence.py`

**Interfaces:**
- Consumes: `ModelSpec`, `compile_rates`, `library/symbolic_ode.matrix_to_srepr`.
- Produces: `to_factory_config(spec) -> dict` emitting exactly the keys `two_component_system.ode_solver` consumes (`stoich_matrix_I/J/V`, `rates_fwd`, `rates_rev`, `symbolic_rates_srepr`, `symbolic_rates_jacobian_srepr`, plus the `independent_molecule_indexes` / masks passed through from the spec).

- [ ] **Step 1: Extract the reconstruction reference** (one-time, needs the simdata fixture): build the TCS reconstruction object, read `symbolic_rates` / `symbolic_rates_jacobian`, evaluate both on a fixed seeded set of random states, and write `tcs_reconstruction_rates.srepr.json` (srepr text + sampled inputs + expected rate/Jacobian values). This file is the committed, bundle-free reference. Author `model/tcs.yaml`'s rate laws to reproduce this math.
- [ ] **Step 2: Write failing test** `test_reconstruction_equivalence.py`:
  - `test_compiled_rates_match_reconstruction`: compile `model/tcs.yaml`, evaluate `r(y)` and `∂r/∂y` on the fixture's sampled states, assert they match the stored reference values to `1e-9` (Review Focus: compiled-vs-reconstruction mismatch).
- [ ] **Step 3: Run, verify fail** (fixture/`to_factory_config` missing or `tcs.yaml` math not yet matching).
- [ ] **Step 4: Implement** `to_factory_config` and finalize `model/tcs.yaml` until the equivalence test passes. Any irreducible residual is recorded in the Task 5 audit note (expected: none — same math).
- [ ] **Step 5: Commit** (`feat(declarative): reconstruction-equivalence check + factory config`).

### Task 4: ProcessContract + boundary predicates

**Files:**
- Create: `viva_ecoli_core/declarative/contract.py`
- Test: `tests/declarative/test_contract.py`

**Interfaces:**
- Consumes: `ModelSpec` (its `contract`, `symbols`, and `S` from `assemble_stoichiometry`).
- Produces: `build_contract(spec) -> bigraph_schema.ProcessContract` (populating `summary`, `math`, `symbols`, `assumptions`, `references`, `predicates`); `check_pre(y0: np.ndarray, S: np.ndarray) -> None` (raises `ContractViolation` if `y0 < 0` or `S` malformed); `check_post(y0, y1, moiety_matrix: np.ndarray) -> None` (raises if `y1 < 0` or `moiety_matrix @ y1 != moiety_matrix @ y0` within tol); `class ContractViolation(AssertionError)`. All checks are **no-ops unless** `os.environ.get("VIVARIUM_WORKBENCH_CONTRACTS")` is truthy.

- [ ] **Step 1: Write failing tests** `tests/declarative/test_contract.py`:
  - `test_build_contract_has_math_and_symbols`: `build_contract` returns a `ProcessContract` whose `math` states `dy/dt = S·r(y)` and whose `symbols` include the TCS legend.
  - `test_pre_rejects_negative_counts`: `check_pre` with a negative entry raises (gate on) / is a no-op (gate off).
  - `test_post_moiety_conservation`: a `y1` that conserves each moiety passes; one that violates a moiety total raises (Review Focus: per-moiety, not total). Use a moiety matrix where two phospho-forms share a conserved total.
  - `test_post_rejects_negative`: negative `y1` raises when gated on.
- [ ] **Step 2: Run, verify fail.**
- [ ] **Step 3: Implement** `contract.py` using `bigraph_schema.ProcessContract`; derive the moiety matrix from conserved groups declared in the spec `contract` section.
- [ ] **Step 4: Run, verify pass.**
- [ ] **Step 5: Commit** (`feat(declarative): ProcessContract + env-gated boundary predicates`).

### Task 5: Make the model file authoritative + wire contract + re-anchor

**Files:**
- Modify: `viva_ecoli_core/library/sim_data.py::get_two_component_system_config` (source the symbolic config from `declarative.compile.to_factory_config(load_model_spec("model/tcs.yaml"))`) — **this is the one cache-hashed edit**
- Modify: `viva_ecoli_core/processes/two_component_system.py` (attach the contract; drop the `moleculesToNextTimeStep` reliance now that the model file is authoritative)
- Create: `docs/design/2026-12-25-tcs-reanchor-audit.md` (the audit note)
- Modify: the cache-version golden and any TCS-affected goldens (`tests/goldens/…`, `tests/test_cache_version_inputs.py` expected hash)
- Test: `tests/declarative/test_tcs_authoritative.py`

**Interfaces:**
- Consumes: Tasks 1–4.

- [ ] **Step 1: Write failing test** `test_tcs_authoritative.py`:
  - `test_config_sourced_from_model_file`: `get_two_component_system_config` returns a config whose `symbolic_rates_srepr` equals `to_factory_config(load_model_spec("model/tcs.yaml"))["symbolic_rates_srepr"]`.
  - `test_tcs_step_builds_and_runs`: build the TCS `Step` from the model-file config and run a few steps; it emits the expected `bulk` update shape (contract gate on → no violation).
- [ ] **Step 2: Run, verify fail.**
- [ ] **Step 3: Implement** — rewire `get_two_component_system_config`; attach `build_contract` to the TCS Step and call `check_pre`/`check_post` in `update` (env-gated); remove the `moleculesToNextTimeStep` fallback branch.
- [ ] **Step 4: Re-anchor** — run `PYTHONPATH=$PWD .venv/bin/python -m pytest tests/ -q`. For every golden that moved, confirm the move is the intended re-anchor (cross-check against Task 3 equivalence: the trajectory delta should be ~0); regenerate the golden and the `test_cache_version_inputs.py` expected `inputs_hash`. Write `tcs-reanchor-audit.md` recording old→new per-axis delta and the new `inputs_hash`.
- [ ] **Step 5: Run full suite, verify green** — `PYTHONPATH=$PWD .venv/bin/python -m pytest tests/ -q`. Expected: pass count ≥ prior baseline (179), with the re-anchored goldens.
- [ ] **Step 6: Commit** (`feat(declarative): make model/tcs.yaml authoritative for TCS + re-anchor goldens`).

---

## Self-review notes

- **Spec coverage:** model file (T1) · compiler + Jacobian (T2) · equivalence/re-anchor measurement (T3) · ProcessContract + predicates (T4) · authoritative + re-anchor (T5). Non-goals (foreign-format export, other processes, metabolism) are explicitly out.
- **Reuse honored:** srepr round-trip, `build_ode`, and the `ode_solver` factory are consumed (T3/T5), not rebuilt.
- **Cache-version constraint:** only T5 touches an `INPUT_FILE`, and it is the deliberate re-anchor with an audit note.
- **Review Focus → tests:** undefined-symbol (T1), Jacobian-vs-finite-diff (T2), arbitrary-integer stoichiometry (T2), per-moiety conservation (T4), compiled-vs-reconstruction mismatch (T3).
- **Bundle independence:** the equivalence test runs off a committed srepr/value snapshot (T3 Step 1), so it needs the external simdata bundle only once, at authoring time.
