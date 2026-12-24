# Elongation Data-Only Slice — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `polypeptide_elongation` the exemplar of "model = data, process = science": one baseline behavior (no mode switches) and a **true zero-callable** `ecoli-polypeptide-elongation` DB config, with the embedded calculators gone: six extracted into process-owned pure kernels fed by plain DB data, and `aa_supply_scaling` removed as dead (non-baseline) code.

**Architecture:** The config getter (`library/sim_data.py`) stops injecting callables and injects plain numeric data (in kernel units); the process (`processes/polypeptide_elongation.py`) calls process-owned pure modules (`library/aa_supply.py`, `library/elongation_rates.py`) that wrap the existing `*_jit` kernels. Behavior is pinned three ways: bit-for-bit parity goldens (basal + colony), DB-reconstruction parity (store round-trip), and a differential test against the original calculators in an AA-rich regime.

**Tech Stack:** Python 3.12.12, numpy/numba, duckdb+pyarrow (param DB), process-bigraph composites, pytest.

**Spec:** `docs/superpowers/specs/2026-12-20-elongation-data-only-slice-design.md`

## Global Constraints

- **Baseline defaults frozen (the one surviving behavior):** `ppgpp_regulation=True`, `trna_attenuation=False`, `supercoiling=False`, `mass_conservation=False`, `transcript_initiation_mode="discrete"`, `polypeptide_initiation_mode="discrete"`, and the aa-supply path **`aa_supply_in_charging=True` + `mechanistic_translation_supply=True`** (Task-1 finding: the shipped baseline is the mechanistic/charging path, NOT the fitted else-path), emergent-growth default. Any numeric change to the baseline path is a failure, not a re-baseline.
- **Parity gate is the invariant:** `tests/test_parity_gate.py` must stay bit-for-bit green (baseline + colony) against `de5147b`. It is local/pre-merge (reference bundle not on CI). Run it after every task that touches process or getter code.
- **Store storability:** the DB store rejects object-dtype/ragged arrays. Surface every calculator input as a **plain numeric magnitude in the kernel's expected units** (move `asNumber(...)` conversions getter-side); reshape any ragged/object array to a storable form (padded array + lengths), never store an object.
- **Runtime reads the reconstructed config** in a DB-backed run — extraction must survive a full store round-trip (Task 5 proves it).
- No v2ecoli co-install; `viva_` prefix; **no AI attribution** on commits/PRs; squash-merge; work only in this worktree (`viva-ecoli-core--elongation-dataonly`).
- **Test command — CORRECTED (Task 1 finding).** Parity goldens were captured on **numpy 2.4.6** and pyproject pins `numpy<2.5`; the `--workbench` venv has numpy 2.5.5 and silently breaks bit-for-bit (0.006% drift). So:
  - **Parity + any model-building/run test** → the **numpy-2.4.6 canonical venv** with the reference bundle:
    `cd <worktree> && PYTHONPATH=$(pwd) VIVA_ECOLI_SIMDATA_CACHE=/Users/eranagmon/code/v2ecoli/out/cache VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1 /Users/eranagmon/code/viva-ecoli-core/.venv/bin/python -m pytest <target> -q`
    (verified green at BASE: `tests/test_parity_gate.py::test_baseline_matches_golden`, 13.8s).
  - Pure unit tests with no model build may use either venv.
  - Verify `python -c "import viva_ecoli_core; print(viva_ecoli_core.__file__)"` resolves into this worktree (run from the worktree dir). The compiled Cython `.so` are already present in this worktree (copied from `--workbench`, gitignored).

## Review Focus

- **Unit-conversion drift (the #830 class):** moving `asNumber(METABOLITE_CONCENTRATION_UNITS)` / `asNumber(DRY_MASS_UNITS)` getter-side must preserve magnitude. A μM-vs-mol/L slip is a factor-1e6 error invisible to a loose tolerance. → the differential test asserts exact-to-tight-tolerance in mol/L units; add an explicit μM-input case.
- **Ragged/object reshape fidelity:** a padded-array+lengths reconstruction must reproduce the original ragged structure exactly → Task 1 captures the original shapes; Task 4's differential test feeds the reshaped data and asserts identical kernel output.
- **Store dtype round-trip:** float32 vs float64 and list-vs-ndarray must survive materialize→reconstruct unchanged → Task 5 asserts reconstructed field dtypes equal the getter's.
- **Deleted-guard reachability:** removing `not self.ppgpp_regulation` and the mechanistic branches must not drop a line the baseline path reaches → Task 2's parity run is the check; add an assertion that `_amino_acid_supply` still runs in baseline.
- **Differential coverage of import/export:** the goldens are basal (import/export ≡ 0), so the differential test MUST exercise an AA-rich condition with `mechanistic_aa_transport=True` or the extraction is unproven → Task 1 captures in exactly that regime.

---

### Task 1: Differential-test oracle — capture the original calculators (AA-rich)

**Files:**
- Create: `tests/elongation_dataonly/__init__.py`, `tests/elongation_dataonly/conftest.py`
- Create: `tests/elongation_dataonly/test_capture_oracle.py`
- Create (generated): `tests/elongation_dataonly/oracle/*.npz` (committed fixture)

**Interfaces:**
- Produces: `oracle/<calculator>.npz` per calculator (`aa_supply_scaling`, `amino_acid_synthesis`, `amino_acid_import`, `amino_acid_export`, `get_pathway_enzyme_counts_per_aa`, `make_elongation_rates`, `elong_rate_by_ppgpp`), each holding the captured input arrays + the output(s) the ORIGINAL bound method / `_function` produced. Later tasks load these as the differential oracle.
- Produces: a `CALCULATOR_INPUTS` doc comment / dict mapping each calculator → the `Metabolism`-instance attributes it reads (the field list Tasks 3–4 surface).

- [ ] **Step 1: Write the failing test** — `test_oracle_captures_all_seven_in_aa_rich_regime`: build the elongation config in an AA-rich condition (`with_aa`, `mechanistic_aa_transport=True`), monkeypatch-wrap each of the 7 calculators to record `(inputs, output)` on first call, run one `_amino_acid_supply` + one elongation-rate evaluation, assert an `.npz` oracle exists for all 7 and each has ≥1 non-trivial (non-zero) output (import/export must be non-zero here — proves the regime).
- [ ] **Step 2: Run → RED** (`pytest tests/elongation_dataonly/test_capture_oracle.py -q`) — fails: no capture harness.
- [ ] **Step 3: Implement** the capture harness in `conftest.py` (`capture_calculator(name, fn)` wrapper + `build_aa_rich_elongation()` helper using the existing config getter) and the test body that writes `oracle/*.npz`.
- [ ] **Step 4: Run → GREEN**; confirm each oracle npz has non-zero import/export outputs.
- [ ] **Step 5: Commit** (`feat(elongation): capture original-calculator oracle in AA-rich regime`).

### Task 2: De-switch the process to the single baseline behavior

> **Baseline-inversion ruling (Task 1 finding, confirmed by Eran):** the shipped baseline runs the **mechanistic/charging aa-supply path** — the elongation config class ships `aa_supply_in_charging=True` and `mechanistic_translation_supply=True` (sim_data.py:126/129, emitted :1205-6), overriding the process's `_default: False`. So the branch to KEEP is the charging/mechanistic one, and the fitted `else`-path + `aa_supply_scaling` are **dead in baseline** and get DELETED here (not extracted). Freeze each switch to its shipped-baseline value, then delete the branches for the other value.

**Files:**
- Modify: `viva_ecoli_core/processes/polypeptide_elongation.py` (flags L260/L288-290 + the class defaults; the aa-supply branch block ~L1393-1411; `not self.ppgpp_regulation` guards L1672/L1724; collapse to `SteadyStatePolypeptideElongation`)
- Modify: `viva_ecoli_core/library/sim_data.py` (REMOVE the `metabolism.aa_supply_scaling` bound-method injection ~L1313 — its only consumer, the `else`-branch, is deleted)
- Modify: `viva_ecoli_core/composites/ecoli_baseline.py` (drop the `mechanistic_*` / `aa_supply_in_charging` wiring passthroughs if any)
- Test: `tests/elongation_dataonly/test_baseline_only.py`

**Interfaces:**
- Consumes: nothing from Task 1. (Task 1's `aa_supply_scaling` oracle goes unused — harmless; it stays committed.)
- Produces: a process with no `mechanistic_translation_supply` / `mechanistic_aa_transport` / `mechanistic_supply` / `aa_supply_in_charging` config keys or branches — the shipped-baseline values are hardcoded, the other-value branches and the fitted `else`-path + `aa_supply_scaling` removed; the single wired model class. `_amino_acid_supply` still calls `amino_acid_synthesis`/`import`/`export` (baseline-live via the charging path) — those are extracted in later tasks, not here.

- [ ] **Step 1: Write the failing test** — `test_elongation_has_no_mode_switches`: import the process module, assert its `config_schema` contains none of the four switch keys, assert the getter no longer injects `aa_supply_scaling`, and assert `_amino_acid_supply` is still reached on a baseline build (a sentinel/spy).
- [ ] **Step 2: Run → RED** (switches + injection still present).
- [ ] **Step 3: Implement** — delete the four flags; hardcode each to its shipped-baseline value (`aa_supply_in_charging`→True, `mechanistic_translation_supply`→True, and the shipped values of `mechanistic_supply`/`mechanistic_aa_transport` — read them from the config, don't assume); keep the kept-value branch, delete the other-value branches **including the fitted `else`-path and its `aa_supply_scaling` call**; remove the `aa_supply_scaling` getter injection; delete the dead `not self.ppgpp_regulation` guards; remove the unwired model-variant classes leaving `SteadyStatePolypeptideElongation`.
- [ ] **Step 4: Run → GREEN**, then **run the parity gate** (numpy-2.4.6 venv + bundle, per Global Constraints) → bit-for-bit PASS (baseline + colony). Expected: PASS (deleted paths were non-baseline).
- [ ] **Step 5: Commit** (`refactor(elongation): collapse to the single baseline (mechanistic/charging) behavior`).

### Task 3: Extract the three `_function`-ref calculators (data already surfaced)

**Files:**
- Create: `viva_ecoli_core/library/elongation_rates.py` (`make_elongation_rates`, `elong_rate_by_ppgpp`)
- Modify: `viva_ecoli_core/library/aa_supply.py` (new) for `get_pathway_enzyme_counts_per_aa`
- Modify: `viva_ecoli_core/library/sim_data.py` (drop the `"_function"` keys at ~L1218/L1271/L1320, keep their data fields)
- Modify: `viva_ecoli_core/processes/polypeptide_elongation.py` (call the new pure functions)
- Test: `tests/elongation_dataonly/test_extract_function_refs.py`

**Interfaces:**
- Consumes: Task 1 oracle npz for the three; the data fields already present in the config (`enzyme_to_amino_acid_fwd/rev`, the `make_elongation_rates`/`elong_rate_by_ppgpp` data blocks).
- Produces: `library.elongation_rates.make_elongation_rates(data, ...) -> rates`, `.elong_rate_by_ppgpp(data, ...) -> rate`, `library.aa_supply.get_pathway_enzyme_counts_per_aa(enzyme_counts, fwd, rev) -> (fwd_counts, rev_counts)` — pure, data-in/data-out.

- [ ] **Step 1: Write the failing differential test** — for each of the three, load its oracle npz, call the new pure function with the oracle inputs, assert output `== oracle` (np.allclose, rtol=0, atol=0 where integer/exact; tight rtol for float).
- [ ] **Step 2: Run → RED** (functions don't exist / still registry refs).
- [ ] **Step 3: Implement** — lift each `_function` body verbatim into the pure module; change the getter to drop the `"_function"` key (keep the data); change the process to call the pure function with config data.
- [ ] **Step 4: Run → GREEN**, then **parity gate** → PASS.
- [ ] **Step 5: Commit** (`refactor(elongation): extract _function-ref calculators to pure modules`).

### Task 4: Extract `amino_acid_synthesis` / `import` / `export` (the array-heavy trio)

**Files:**
- Modify: `viva_ecoli_core/library/aa_supply.py` (wrappers over `amino_acid_synthesis_jit` L3149, `amino_acid_import_jit` L3208, export jit)
- Modify: `viva_ecoli_core/library/sim_data.py` (replace the three bound-method injections L1315-1317 with surfaced data fields; reshape any ragged/object array per policy)
- Modify: `viva_ecoli_core/processes/polypeptide_elongation.py` (L1222/L1225/L1232 call sites)
- Test: `tests/elongation_dataonly/test_extract_aa_supply_trio.py`

**Interfaces:**
- Consumes: Task 1 oracle for the three (captured in the AA-rich regime) + their `CALCULATOR_INPUTS`.
- Produces: `library.aa_supply.{amino_acid_synthesis,amino_acid_import,amino_acid_export}(<surfaced data>, <state args>) -> rates` (pure, wrapping the `*_jit` kernels).

- [ ] **Step 1: Write the failing differential test** — the REQUIRED proof: load each oracle (non-zero import/export from the rich regime), call the extracted kernel with the reshaped/surfaced data, assert `== oracle` to tight tolerance. Add a dtype-preservation assertion on the surfaced fields.
- [ ] **Step 2: Run → RED.**
- [ ] **Step 3: Implement** — surface each kernel's inputs as config data (unit conversions getter-side, ragged→padded+lengths); wrap the `*_jit` kernels in `aa_supply.py`; drop the three bound-method injections from the getter; rewire the three call sites.
- [ ] **Step 4: Run → GREEN** (differential), then **parity gate** → PASS (basal: import/export ≡ 0, synthesis exercised).
- [ ] **Step 5: Commit** (`refactor(elongation): extract aa synthesis/import/export to jit kernels + data`).

### Task 5: Zero-callable gate + DB-reconstruction round-trip

**Files:**
- Test: `tests/elongation_dataonly/test_zero_callable.py`
- (If needed) Modify: `viva_ecoli_core/library/sim_data.py` to clear any residual callable.

**Interfaces:**
- Consumes: the data-only getter from Tasks 3–4 (6 calculators extracted; `aa_supply_scaling` deleted in Task 2).

- [ ] **Step 1: Write the failing tests** — (a) `test_config_has_no_callable_nodes`: build the `ecoli-polypeptide-elongation` config from the getter, recursively assert no value is callable and no dict has a `"_function"` key; (b) `test_materialized_config_zero_callable`: materialize the config to a param DB (tmp store), query `params` for that config and assert zero `bound_method`/`alias`/`object` kinds; (c) `test_reconstructed_config_round_trip`: reconstruct via `ParamDBReader`/`LoadSimData.from_param_db`, assert no loaded value is callable AND field dtypes equal the getter's.
- [ ] **Step 2: Run → RED** (if any callable remains) or confirm GREEN if Tasks 2–4 fully cleared them.
- [ ] **Step 3: Implement** — clear any residual callable the tests surface.
- [ ] **Step 4: Run → GREEN**; run the **full parity gate** (baseline + colony) AND a **DB-build parity** (materialize a fresh DB from the updated getter, reconstruct, run baseline, compare to goldens) → bit-for-bit PASS.
- [ ] **Step 5: Commit** (`test(elongation): zero-callable config + DB round-trip gate`).
