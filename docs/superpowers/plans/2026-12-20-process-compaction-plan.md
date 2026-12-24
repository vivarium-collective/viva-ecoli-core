# Process Compaction Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: superpowers:subagent-driven-development. Steps use checkbox (`- [ ]`) tracking.

**Goal:** Remove every remaining mode-switch flag from the PROCESS code (and its composite-build arg), collapsing each to its true shipped ecoli-baseline behavior, so processes = pure baseline science with no runtime switches. Bit-for-bit parity is the gate.

**Architecture:** The migration (PRs #6-9) made the model data-only and the DuckDB fully replace `sim_data`. This finishes the other half of the charter — "process = pure science" — by deleting the runtime `if self.<flag>` branches, inlining the baseline branch, and removing the flag from the composite-build args and the process `__init__`/config.

**Spec:** the data-only/compaction charter — model = data, process = pure science (see `project_viva_ecoli_core_extraction` memory; elongation slice PR #6 is the exemplar pattern).

## Global Constraints

- **Bit-for-bit parity** (`tests/test_parity_gate.py` baseline+colony) + native-DB parity (`tests/paramdb/`) MUST stay green on the numpy-2.4.6 canonical venv (`/Users/eranagmon/code/viva-ecoli-core/.venv`) with `VIVA_ECOLI_SIMDATA_CACHE=/Users/eranagmon/code/v2ecoli/out/cache VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1`. The `--workbench` venv's numpy 2.5.5 silently breaks bit-for-bit. `.so` files must be present in the worktree; `import viva_ecoli_core` must resolve into the worktree.
- **TWO flag layers — do not conflate:** (a) `library/sim_data.py` config-class flags are **ParCa FIT-time inputs** that shape the frozen, content-addressed DB — **DO NOT TOUCH** them (changing one drifts the DB content key). (b) `composites/ecoli_baseline.py` composite-build args are **RUNTIME process behavior** — THIS is what each slice de-switches. Each slice first PINS its flag's true RUNTIME value (resolve the composite-arg value and any process `_default`), then deletes the non-baseline branch.
- **Dark-branch rule:** a flag whose non-baseline branch never fires in baseline/colony parity MUST be oracle-pinned (a committed differential fixture: pre-compaction branch output == post-compaction inlined output on representative inputs) — parity cannot validate a deleted dead branch. Use a temporary coverage spy during a parity run to decide parity- vs oracle-validation, remove before commit.
- NO AI attribution; commits authored Eran; squash-merge; dedicated-worktree discipline.

## Review Focus

- A non-baseline branch that is secretly reachable on a condition the goldens don't exercise (a media/condition/edge path) — deleting it silently changes off-path behavior. Each slice proves its deleted branch is dead in the shipped baseline (coverage spy over baseline+colony) OR keeps it and explains why.
- A fit-time (`sim_data.py`) flag removed or mutated by mistake → DB content key drift / fresh-fit divergence. Slices touch only the runtime layer.
- `ppgpp_regulation` request/evolve coupling across processes: deleting an OFF branch in one process but leaving a store it used to write unwritten → a consumer reads a stale/missing store.

## Slices

Each slice: pin true runtime value → delete non-baseline branch(es) → inline baseline → remove flag from `ecoli_baseline.py` build args + the process `__init__`/config → parity gate (+ oracle pin for any dark branch). One commit per slice.

### Slice 1: mass_conservation (runtime False) — metabolism.py
### Slice 2: mechanistic_aa_transport (runtime True) — metabolism / aa transport
### Slice 3: trna_charging (runtime True; ~0 in-process conditional) — confirm + remove the flag surface
### Slice 4: mechanistic_replisome — chromosome_replication.py (PIN true runtime value first; ~10 conditional refs)
### Slice 5: trna_attenuation (runtime OFF — PR #7 found attenuation dark in baseline, despite fit-default True) — transcript_elongation/attenuation; delete attenuation branch, reuse/extend the PR #7 oracle pin
### Slice 6: ppgpp_regulation (runtime True) — LARGE: metabolism, transcript_initiation, steps/ppgpp_initiation + others (~8 conditional across 6 files). Delete the OFF branches, inline the ON path; verify no orphaned store writes.

Order is easiest-first so the parity harness and the pin-then-delete pattern are exercised on small slices before the large ppgpp slice.
