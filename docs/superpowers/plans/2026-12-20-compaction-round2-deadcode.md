# Compaction Round 2 + Dead-Code Removal — Implementation Plan

> **For agentic workers:** executed via subagent-driven-development, task-by-task, each gated by bit-for-bit parity.

**Goal:** Finish the process compaction (de-switch the two runtime mode-switches the first pass missed) and remove the CONFIRMED-dead code the streamlined baseline left behind — all parity-preserving.

**Architecture:** `viva-ecoli-core` is model=pure data (DuckDB) / processes=pure baseline science. This removes orphaned code and two leftover runtime switches without changing dynamics. Every task holds bit-for-bit parity vs the frozen goldens.

**Spec:** the three read-only audit files (session scratchpad): `audit-deadcode.md`, `audit-processes.md`, `audit-paramdb.md`. This plan is Tier 1 + Tier 2 of the synthesis.

## Global Constraints
- **Bit-for-bit parity is the gate.** Run FROM the worktree on the numpy-2.4.6 canonical venv:
  `cd /Users/eranagmon/code/viva-ecoli-core--compaction-r2 && PYTHONPATH=$(pwd) VIVA_ECOLI_SIMDATA_CACHE=/Users/eranagmon/code/v2ecoli/out/cache VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1 /Users/eranagmon/code/viva-ecoli-core/.venv/bin/python -m pytest tests/test_parity_gate.py tests/paramdb tests/dataonly_light tests/elongation_dataonly -q`
  The `--workbench` venv's numpy 2.5.5 silently breaks bit-for-bit — use the path above. The `.so` files under `processes/parca/wholecell/utils/` are gitignored and already copied into this worktree.
- **Verify-before-delete, including DYNAMIC references.** Before removing any symbol, grep the whole package AND tests, and check for: `getattr`, config-dict keys, string names in schemas/ports, registry/discovery by name, and `config_defaults.pickle` lookup by class name. If it is referenced any of those ways, STOP and report — it is not dead.
- **Do NOT touch fit-time `sim_data` config-class constructor args** (drifts the DB content key). Dropping a *schema-only* declared-but-unread key is safe; dropping an **emitted** key changes the content key and is OUT OF SCOPE here (needs a goldens regen — defer).
- No AI attribution in commits (author `Eran <agmon.eran@gmail.com>`). Do NOT `git add -f` or commit anything under `.superpowers/`.

## Review Focus
- A "dead" symbol that is actually reached via string/registry/pickle-by-name → deleting it breaks a build path silently (parity or import). Each task's first step is the dynamic-reference check.
- The `pdmp_initiation_mode` de-switch must pin the TRUE baseline runtime value (coverage-spy over a baseline+colony run), inline that arm, delete the other — exactly like the first compaction. A wrong pin changes dynamics.
- `include_ppgpp` removal: confirm it is uniformly False at runtime before deleting the True arm.

---

### Task 1: Remove dead `_compute_new_segment_attributes`

**Files:** Modify `viva_ecoli_core/processes/chromosome_structure.py` (~lines 880–1168).

- [ ] Verify `_compute_new_segment_attributes` is referenced nowhere but its own definition (package + tests + dynamic refs). STOP if referenced.
- [ ] Delete the method (~289 lines) and any now-unused helpers/imports it alone used.
- [ ] Parity gate green.
- [ ] Commit `refactor(chromosome-structure): remove dead _compute_new_segment_attributes`.

### Task 2: Batched CONFIRMED-dead removals (separate commit per item)

**Files:** `processes/polypeptide_elongation.py`, `processes/chromosome_initiation.py`, `processes/__init__.py`, `processes/metabolism.py`, `processes/transcript_initiation.py`, and the schema/config sites named below.

Each sub-item: dynamic-reference check → delete → parity green → its own commit. Skip (and report) any that fails its check.
- [ ] **BasePolypeptideElongation fallback hooks** (~105 lines) — all overridden by the sole subclass; confirm exactly one subclass, then remove the base fallbacks.
- [ ] **`chromosome_initiation.py` stubs** (~88 lines) — audit says only imported by `processes/__init__.py`; confirm nothing registers the class by name (discovery, `config_defaults.pickle`, string schema) before removing the module + its import.
- [ ] **`Metabolism.include_ppgpp`** (~30 lines) — confirm uniformly False at runtime, inline the live (False) path, delete the True arm and the flag.
- [ ] **Schema-only dead keys + cosmetics** — remove the ~14 declared-but-never-read schema keys (e.g. `aaNames`, `rrfa_idx`; confirm each is *schema-declared only*, never emitted/read), the unused `matplotlib` import in `transcript_initiation.py`, the stray `boundary` topology key on `BasePolypeptideElongation`, and the dormant `dnaa-*` wiring branches. Do NOT drop any *emitted* key (out of scope).

### Task 3: Process-registry table (kill `_requester` string-munging)

**Files:** `composites/ecoli_baseline.py`, `composites/_helpers.py` (and `_get_step_config`).

- [ ] Replace the `step_name.replace('_requester','')` string handling with one explicit `{step_id: (cls, kind)}` registry table; share the Requester/Evolver wiring; collapse the ~8 copy-pasted instance/topology trailers (~200 lines). Pure code motion — a layer-name typo must now fail loudly rather than silently mis-wire.
- [ ] Parity gate green (the wired composite must be byte-identical in behavior).
- [ ] Commit `refactor(composite): table-driven step registry, drop _requester string-munging`.

### Task 4: De-switch `pdmp_initiation_mode` (finish the compaction)

**Files:** `processes/transcript_initiation.py`, `processes/polypeptide_initiation.py`, plus the config-emission/plumbing sites that carry the flag.

- [ ] Pin the TRUE baseline runtime value of `pdmp_initiation_mode` (discrete vs poisson) with a temporary coverage spy over a baseline+colony parity run (remove the spy before commit).
- [ ] Inline the live arm; delete the dead arm; remove the flag from the runtime surface (process `__init__`/config_schema, getter emission, batch runner, `ecoli_baseline` build args, `run_provenance`). If the removed value is an emitted config key, de-switching inlines its CONSUMPTION but does not drop the emitted key (keep the content key stable) — note this.
- [ ] Parity gate green; oracle-pin any dark branch you cannot reach.
- [ ] Commit `refactor(initiation): de-switch pdmp_initiation_mode to the baseline value`.
