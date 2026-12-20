# Elongation Data-Only Slice — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `polypeptide_elongation` the exemplar of "model = data, process = science": one baseline behavior (no mode switches) and a **true zero-callable** `ecoli-polypeptide-elongation` DB config, with all seven embedded calculators extracted into process-owned pure kernels fed by plain DB data.

**Architecture:** The config getter (`library/sim_data.py`) stops injecting callables and injects plain numeric data (in kernel units); the process (`processes/polypeptide_elongation.py`) calls process-owned pure modules (`library/aa_supply.py`, `library/elongation_rates.py`) that wrap the existing `*_jit` kernels. Behavior is pinned three ways: bit-for-bit parity goldens (basal + colony), DB-reconstruction parity (store round-trip), and a differential test against the original calculators in an AA-rich regime.

**Tech Stack:** Python 3.12.12, numpy/numba, duckdb+pyarrow (param DB), process-bigraph composites, pytest.

**Spec:** `docs/superpowers/specs/2026-12-20-elongation-data-only-slice-design.md`

## Global Constraints

- **Baseline defaults frozen (the one surviving behavior):** `ppgpp_regulation=True`, `trna_attenuation=False`, `supercoiling=False`, `mass_conservation=False`, `transcript_initiation_mode="discrete"`, `polypeptide_initiation_mode="discrete"`, emergent-growth default. Any numeric change to the baseline path is a failure, not a re-baseline.
- **Parity gate is the invariant:** `tests/test_parity_gate.py` must stay bit-for-bit green (baseline + colony) against `de5147b`. It is local/pre-merge (reference bundle not on CI). Run it after every task that touches process or getter code.
- **Store storability:** the DB store rejects object-dtype/ragged arrays. Surface every calculator input as a **plain numeric magnitude in the kernel's expected units** (move `asNumber(...)` conversions getter-side); reshape any ragged/object array to a storable form (padded array + lengths), never store an object.
- **Runtime reads the reconstructed config** in a DB-backed run — extraction must survive a full store round-trip (Task 6 proves it).
- No v2ecoli co-install; `viva_` prefix; **no AI attribution** on commits/PRs; squash-merge; work only in this worktree (`viva-ecoli-core--elongation-dataonly`).
- **Test command** (editable install points at the canonical checkout): run with the workbench venv + PYTHONPATH prepended —
  `PYTHONPATH=$(pwd) /Users/eranagmon/code/viva-ecoli-core--workbench/.venv/bin/python -m pytest <target> -q`
  (verify `python -c "import viva_ecoli_core; print(viva_ecoli_core.__file__)"` resolves into this worktree). The parity gate + full fit need the compiled Cython `.so` present in this worktree (copy from `--workbench` if missing).

## Review Focus

- **Unit-conversion drift (the #830 class):** moving `asNumber(METABOLITE_CONCENTRATION_UNITS)` / `asNumber(DRY_MASS_UNITS)` getter-side must preserve magnitude. A μM-vs-mol/L slip is a factor-1e6 error invisible to a loose tolerance. → the differential test asserts exact-to-tight-tolerance in mol/L units; add an explicit μM-input case.
- **Ragged/object reshape fidelity:** a padded-array+lengths reconstruction must reproduce the original ragged structure exactly → Task 1 captures the original shapes; Task 5's differential test feeds the reshaped data and asserts identical kernel output.
- **Store dtype round-trip:** float32 vs float64 and list-vs-ndarray must survive materialize→reconstruct unchanged → Task 6 asserts reconstructed field dtypes equal the getter's.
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
- Produces: a `CALCULATOR_INPUTS` doc comment / dict mapping each calculator → the `Metabolism`-instance attributes it reads (the field list Tasks 3–5 surface).

- [ ] **Step 1: Write the failing test** — `test_oracle_captures_all_seven_in_aa_rich_regime`: build the elongation config in an AA-rich condition (`with_aa`, `mechanistic_aa_transport=True`), monkeypatch-wrap each of the 7 calculators to record `(inputs, output)` on first call, run one `_amino_acid_supply` + one elongation-rate evaluation, assert an `.npz` oracle exists for all 7 and each has ≥1 non-trivial (non-zero) output (import/export must be non-zero here — proves the regime).
- [ ] **Step 2: Run → RED** (`pytest tests/elongation_dataonly/test_capture_oracle.py -q`) — fails: no capture harness.
- [ ] **Step 3: Implement** the capture harness in `conftest.py` (`capture_calculator(name, fn)` wrapper + `build_aa_rich_elongation()` helper using the existing config getter) and the test body that writes `oracle/*.npz`.
- [ ] **Step 4: Run → GREEN**; confirm each oracle npz has non-zero import/export outputs.
- [ ] **Step 5: Commit** (`feat(elongation): capture original-calculator oracle in AA-rich regime`).

### Task 2: De-switch the process to the single baseline behavior

**Files:**
- Modify: `viva_ecoli_core/processes/polypeptide_elongation.py` (flags L260/L288-290; branches L1393/L1402; `not self.ppgpp_regulation` guards L1672/L1724; collapse to `SteadyStatePolypeptideElongation`)
- Modify: `viva_ecoli_core/composites/ecoli_baseline.py` (drop the `mechanistic_*` wiring passthroughs if any)
- Test: `tests/elongation_dataonly/test_baseline_only.py`

**Interfaces:**
- Consumes: nothing from Task 1.
- Produces: a process with no `mechanistic_translation_supply` / `mechanistic_aa_transport` / `mechanistic_supply` / `aa_supply_in_charging` config keys or branches; the single wired model class.

- [ ] **Step 1: Write the failing test** — `test_elongation_has_no_mode_switches`: import the process module, assert its `config_schema` contains none of the four switch keys, and assert `_amino_acid_supply` is still reached on a baseline build (a sentinel/spy).
- [ ] **Step 2: Run → RED** (switches still present).
- [ ] **Step 3: Implement** — delete the four flags + their `if/elif` branches (keep the baseline `else` path), delete the dead `not self.ppgpp_regulation` guards, remove the unwired model-variant classes leaving `SteadyStatePolypeptideElongation`.
- [ ] **Step 4: Run → GREEN**, then **run the parity gate** (`pytest tests/test_parity_gate.py -q`) → bit-for-bit PASS (baseline + colony). Expected: PASS (deleted paths were non-baseline).
- [ ] **Step 5: Commit** (`refactor(elongation): collapse to the single baseline behavior`).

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

### Task 4: Extract `aa_supply_scaling` (baseline-live; surface its data)

**Files:**
- Modify: `viva_ecoli_core/library/aa_supply.py` (`aa_supply_scaling`)
- Modify: `viva_ecoli_core/library/sim_data.py` (replace the `metabolism.aa_supply_scaling` bound-method injection with its surfaced data fields, in kernel units)
- Modify: `viva_ecoli_core/processes/polypeptide_elongation.py` (L1411 call site)
- Test: `tests/elongation_dataonly/test_extract_aa_supply_scaling.py`

**Interfaces:**
- Consumes: Task 1 oracle for `aa_supply_scaling` + its `CALCULATOR_INPUTS` field list.
- Produces: `library.aa_supply.aa_supply_scaling(aa_conc_mag, aa_in_media, <surfaced params>) -> scaling_factor` (pure); getter emits those `<surfaced params>` as plain arrays/scalars in kernel units.

- [ ] **Step 1: Write the failing differential test** — load the `aa_supply_scaling` oracle, call the pure function with its inputs + the getter-surfaced params, assert `== oracle` to tight tolerance; include the explicit μM-input case (Review Focus).
- [ ] **Step 2: Run → RED.**
- [ ] **Step 3: Implement** — lift the scaling body into `aa_supply.py`; surface the `Metabolism` fields it reads as config data (conversions getter-side); rewire L1411.
- [ ] **Step 4: Run → GREEN**, then **parity gate** → PASS (this calculator IS exercised by the basal goldens, so parity is a second check here).
- [ ] **Step 5: Commit** (`refactor(elongation): extract aa_supply_scaling to data-driven kernel`).

### Task 5: Extract `amino_acid_synthesis` / `import` / `export` (the array-heavy trio)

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

### Task 6: Zero-callable gate + DB-reconstruction round-trip

**Files:**
- Test: `tests/elongation_dataonly/test_zero_callable.py`
- (If needed) Modify: `viva_ecoli_core/library/sim_data.py` to clear any residual callable.

**Interfaces:**
- Consumes: the data-only getter from Tasks 3–5.

- [ ] **Step 1: Write the failing tests** — (a) `test_config_has_no_callable_nodes`: build the `ecoli-polypeptide-elongation` config from the getter, recursively assert no value is callable and no dict has a `"_function"` key; (b) `test_materialized_config_zero_callable`: materialize the config to a param DB (tmp store), query `params` for that config and assert zero `bound_method`/`alias`/`object` kinds; (c) `test_reconstructed_config_round_trip`: reconstruct via `ParamDBReader`/`LoadSimData.from_param_db`, assert no loaded value is callable AND field dtypes equal the getter's.
- [ ] **Step 2: Run → RED** (if any callable remains) or confirm GREEN if Tasks 3–5 fully cleared them.
- [ ] **Step 3: Implement** — clear any residual callable the tests surface.
- [ ] **Step 4: Run → GREEN**; run the **full parity gate** (baseline + colony) AND a **DB-build parity** (materialize a fresh DB from the updated getter, reconstruct, run baseline, compare to goldens) → bit-for-bit PASS.
- [ ] **Step 5: Commit** (`test(elongation): zero-callable config + DB round-trip gate`).
