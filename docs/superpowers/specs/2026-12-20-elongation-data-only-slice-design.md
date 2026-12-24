# Elongation data-only slice — design

**Status:** approved-pending (brainstormed 2026-12-20; awaiting Eran's sign-off)
**Branch:** `elongation-data-only` (off `origin/main` e246c81)
**Owner:** Eran

## Intent / why

viva-ecoli-core's fitted model currently mixes **logic and data**: the
content-addressed parameter DB carries not just numbers but *callables*
(bound methods, aliased objects), and the process bodies carry *mode switches*
(feature flags selecting alternate model paths). The long-term goal is a clean
separation:

- **the model = pure parameter settings** — a data-only DB (scalars, arrays,
  quantities), no serialized functions or live objects;
- **the processes/simulators = pure scientific simulation code** — one
  behavior per process, no feature-flag branching, the science expressed
  directly in code that reads data from the DB.

This design covers the **first slice**, chosen to prove the pattern
end-to-end on the one process that has *both* embedded functions and switches:
**polypeptide-elongation**.

## What the slice does

For `polypeptide_elongation` specifically:

1. **De-switch** — collapse the process (and its `baseline()` wiring) to the
   single baseline behavior, deleting the non-default branches, hardcoding the
   frozen baseline defaults.
2. **Extract the calculator functions** — the three DB-embedded calculators
   (`amino_acid_synthesis`, `amino_acid_import`, `aa_supply_scaling`, all
   baseline-live) stop flowing into the config as bound `Metabolism`-dataclass
   methods. The process calls the **already-existing pure `*_jit` kernels**
   directly, owning the thin wrapper logic itself; the data those kernels need
   becomes **plain fields in the `ecoli-polypeptide-elongation` DB config**.
3. **Data-only DB config** — with no callables injected, the
   `ecoli-polypeptide-elongation` bundle materializes as pure data (no
   `bound_method` / `alias` / `object` nodes).
4. **Parity-proven** — the baseline default path stays **bit-for-bit** against
   the `de5147b` goldens (the gate is the safety net); the DB's
   reconstruction parity is re-proven for the changed config.

## Goals

- `ecoli-polypeptide-elongation` DB config is **data-only** — **true
  zero-callable**: no node resolves to a callable at load. That means not only
  no `bound_method` / `alias` / `object` nodes, but also none of the config's
  registry `_function` refs. **Seven** callables are extracted:
  `aa_supply_scaling`, `amino_acid_synthesis`, `amino_acid_import`,
  `amino_acid_export` (the four bound `Metabolism` methods), plus
  `get_pathway_enzyme_counts_per_aa`, `make_elongation_rates`,
  `elong_rate_by_ppgpp` (the `_function` registry refs).
- `polypeptide_elongation.py` has **one** baseline behavior: no
  `mechanistic_translation_supply` / `mechanistic_aa_transport` /
  `mechanistic_supply` / `aa_supply_in_charging` branching, and the single
  baseline aa-supply model (the fitted proteome-doubling estimate +
  `aa_supply_scaling`), collapsed to the one wired model class
  (`SteadyStatePolypeptideElongation` — the builder confirmed the other variants
  are referenced nowhere else).
- Each calculator's **science lives in the process** (or a small process-owned
  pure module, e.g. `library/aa_supply.py` + `library/elongation_rates.py`),
  calling the existing `*_jit` kernels where they exist, with its inputs
  surfaced as DB data.
- Baseline parity (bit-for-bit) holds; DB reconstruction parity re-proven;
  **and** the import/export extraction is proven by a differential test (below).

## Non-goals (this slice)

- Other processes (metabolism, transcript-initiation, …) — later slices,
  replicating this pattern. (`get_pathway_enzyme_counts_per_aa`,
  `make_elongation_rates`, `elong_rate_by_ppgpp` are **in** scope here because
  they live in the elongation config; any kernels they share with other
  processes are extracted to a shared pure module, not duplicated.)
- Removing `ppgpp_regulation` (it is **True** in baseline — it stays as the
  behavior, its `not self.ppgpp_regulation` guards are deleted as dead). Note
  `elong_rate_by_ppgpp` is extracted (it is a callable in the config) but its
  ppgpp-on behavior is kept.
- The `mass_conservation` question — that is a *metabolism* switch, parked:
  when we reach metabolism we inspect `mass_conservation=True` and consider
  guaranteeing conservation **structurally** (a port/invariant), not a flag.
- De-dilling the *other* configs' verbatim dill TEXT (Phase-3 at large).
- Changing the parameter-DB schema or the viewer.

## Anti-goals

- No behavior change to the baseline default path (any numeric drift is a
  failure, not a "re-baseline" — Eran chose "keep parity green").
- No reintroducing a switch "just in case"; deleted paths are deleted. A future
  mechanistic model, if wanted, returns as its **own process**, not a flag.
- No moving the science into the `parca/reconstruction` tree (that is
  model-prep); it lands in the process / a process-owned library module.

## Constraints (carried from the repo)

- **Parity gate** (`tests/test_parity_gate.py` + `tests/goldens/`) — bit-for-bit
  at `de5147b`; local/pre-merge (reference bundle not on CI runners). This is
  the invariant and the safety net.
- **Baseline defaults frozen:** `ppgpp_regulation=True`, `trna_attenuation=False`,
  `supercoiling=False`, `mass_conservation=False`,
  `transcript_initiation_mode="discrete"`, `polypeptide_initiation_mode="discrete"`,
  emergent-growth default.
- **No v2ecoli co-install**; **`viva_` prefix**; **no AI attribution** on
  commits/PRs; **squash-merge**; **dedicated worktree** (this one).
- duckdb + pyarrow are base deps; the param DB is content-addressed and
  immutable per key (changing the config getter changes the fit fingerprint →
  a new store key; expected).

## Approaches considered

**A — process-owned kernels + fully data-only DB (CHOSEN).** The process (and a
small pure `library/` module it owns) calls the existing `*_jit` kernels
directly; every datum the calculators closed over is surfaced as a plain field
in the DB config; all bound-method/object nodes dropped; mechanistic/model
switches deleted. The only approach that reaches *model=data, process=science*
for the slice; the pre-existing jit kernels make it tractable; parity guards it.
Cost: identify and surface each kernel input (the `Metabolism`-instance arrays:
enzyme indices/maps, kcats, stoich, KI/KM, conc conversions) and re-prove parity.

**B — imported stateless function + data-only DB (rejected).** Keep the logic in
`reconstruction/metabolism.py`, import it statelessly, DB passes only data.
Less relocation, faster to parity — but the science stays in the model-prep
tree, so "process = pure science" is only half-met. Rejected: does not reach
the stated end-state.

**C — de-switch only, defer extraction (rejected as the slice, kept as ordering).**
Strip switches now, leave baseline calculators as DB functions. Smallest diff
but the DB is not data-only. Rejected as the *end* of the slice; **adopted as
the first step within A** (de-switch, then extract).

## Data storability + runtime policy (resolved)

- The running process consumes the **DB-reconstructed** config (not the
  in-memory getter output) in a DB-backed run, so the extraction must survive a
  full store round-trip. The DB-reconstruction parity test exercises exactly
  this path.
- The store's `array_to_record` rejects object-dtype / ragged arrays. Policy:
  the getter surfaces **plain numeric magnitudes already in the kernels'
  expected units** — the `asNumber(METABOLITE_CONCENTRATION_UNITS)` /
  `asNumber(DRY_MASS_UNITS)` boundary conversions that the bound methods did
  move **getter-side**, so the stored data needs no unit object. Any ragged /
  object array is reshaped to a storable form (e.g. padded array + a lengths
  array), never stored as an object.

## The decided how (seam map)

Three touch points, in order:

1. **`viva_ecoli_core/library/sim_data.py` (the config getter, ~L1202-1332).**
   Today it injects the four bound `Metabolism` methods (`aa_supply_scaling`
   L1313, `amino_acid_synthesis` L1315, `amino_acid_import` L1316,
   `amino_acid_export`) and three `_function` registry refs
   (`make_elongation_rates` L1218, `elong_rate_by_ppgpp` L1271,
   `get_pathway_enzyme_counts_per_aa` L1320) into the
   `ecoli-polypeptide-elongation` config. Change: inject the **data** each
   kernel needs (named arrays/scalars in kernel units, per the storability
   policy) instead of any callable. This is the node that makes the DB
   zero-callable.

2. **`viva_ecoli_core/processes/polypeptide_elongation.py`.**
   - Replace every calculator call with a kernel call reading surfaced data
     from `self.parameters`: `self.amino_acid_synthesis(...)` (L1222),
     `self.amino_acid_import(...)` (L1225), `self.amino_acid_export(...)`
     (L1232), `self.aa_supply_scaling(...)` (L1411),
     `self.get_pathway_enzyme_counts_per_aa(...)` (L1202),
     `make_elongation_rates(...)` and `elong_rate_by_ppgpp(...)`.
   - Delete the mechanistic / `aa_supply_in_charging` branches (L1393/L1402 and
     the config-schema flags L260/L288-290), keeping only the baseline `else`
     path; collapse the aa-supply **model-variant classes** to the one wired
     class `SteadyStatePolypeptideElongation` (the selector flags were already
     removed from the schema — this finishes the collapse).
   - Delete `not self.ppgpp_regulation` dead guards (ppgpp is always on).

3. **Kernel home — a process-owned pure module.** The `*_jit` kernels
   (`amino_acid_synthesis_jit` L3149, `amino_acid_import_jit` L3208, and the
   export/scaling/elongation-rate equivalents) exist in
   `reconstruction/ecoli/dataclasses/process/metabolism.py`. Move them (and any
   scaling / `get_pathway` / elongation-rate logic that lives only inside a
   bound method) into process-owned pure, data-in/data-out modules — e.g.
   `viva_ecoli_core/library/aa_supply.py` and
   `viva_ecoli_core/library/elongation_rates.py` — so the process imports
   science from a process-adjacent module, not the model-prep tree. A kernel
   shared with another process is extracted once into the shared module, never
   duplicated. (Builder decides move vs thin re-export; parity + the
   differential test judge.)

## Validation (required — closes the parity blind spot)

The parity goldens run **basal** (minimal media, no amino acids): there
`amino_acid_import_jit` and `amino_acid_export_jit` return **identically zero**
regardless of their data fields (`aa_in_media` all-False, `mechanistic_uptake`
off), and the supply closure is `None`. So bit-for-bit basal parity would pass
even if the import/export extraction were wrong — a blind spot.

**Required deliverable:** a **differential test** that, across an amino-acid-rich
condition (e.g. `with_aa` / rich media) **with `mechanistic_aa_transport=True`**,
asserts the extracted kernels (fed the surfaced DB data) produce **the same
outputs** as the original bound `Metabolism` methods (synthesis, import_rates,
export_rates, and the `aa_supply_scaling` factor), to numerical tolerance. This
is what actually proves import/export/scaling, since the goldens cannot. The
"instrument the bound methods, capture inputs" task must capture inputs in this
rich regime, not just basal.

## What's left to the builder (resolved in the plan, not here)

- The **exact input set** each of the seven calculators reads off the
  `Metabolism` instance → the precise new DB fields (names, dtypes, units). The
  plan's first task maps this empirically (instrument the current calculators in
  the **AA-rich regime**, capture their closed-over inputs) and pins each as a
  typed config field in kernel units (per the storability policy).
- For each calculator whose body is not already a free `*_jit` kernel
  (`aa_supply_scaling`, `get_pathway_enzyme_counts_per_aa`, the elongation-rate
  pair likely), lift it verbatim into the process-owned pure module.

## Definition of done

- `ecoli-polypeptide-elongation` config materializes **true zero-callable**:
  no `bound_method`/`alias`/`object` node AND no `_function` registry ref for
  that config resolves to a callable at load (verified by a DB query test +
  a reconstruction test that asserts no loaded config value is callable).
- `polypeptide_elongation.py` has no `mechanistic_*` / `aa_supply_in_charging`
  config flags or branches, one aa-supply model
  (`SteadyStatePolypeptideElongation`), and no dead `not self.ppgpp_regulation`
  guards.
- The seven calculators' science lives in process-owned pure modules
  (`library/aa_supply.py`, `library/elongation_rates.py`), data-in/data-out.
- **Parity gate** passes bit-for-bit (baseline + colony) against `de5147b`,
  **and** DB-reconstruction parity passes (full store round-trip).
- **Differential test** passes: extracted kernels == original bound methods
  across an AA-rich condition with mechanistic transport on.
- The viewer's `/configs` shows `ecoli-polypeptide-elongation` with
  `has_arrays` true and no callable leaves (a nice visible confirmation).
