# Biological re-architecture — transcription pilot (design)

**Approved 2026-12-26.** Vertical slice proving the full pattern on the transcription
subsystem, then roll out to the rest of the engine.

## Intent
Make `viva-ecoli-core` biologically legible: ports named for biological
species/complexes (not reaches by index into a flat `bulk` array), computational
scaffolding separated from biological state, a store hierarchy grouped by biological
organization, units on biological ports, and ProcessContracts whose runtime-enforced
requires/ensures are stated in those biological terms.

## Governing constraint
The **bit-for-bit parity gate vs v2ecoli** must stay green at every increment
(`tests/test_parity_gate.py`: baseline + colony + build-check). Any step that
threatens numerics stops and is reported.

## Approach (user-chosen)
**Physical store re-layout** (not a projection/view): store paths and ports genuinely
change; state is physically reorganized. Piloted on **transcription** (transcript
elongation first, then the transcription subsystem).

### Shared-metabolites call (approved)
NTPs/PPi/charged-tRNA live in one `bulk` array the allocator partitions globally
across all processes. The re-layout physically relocates transcription-*owned*
entities (transcripts, RNA polymerase) into the biological tree, and reorganizes the
shared bulk array into a biologically-named **shared pool store**
(`/cell/metabolism/pools/...`) still globally allocated. Full per-process metabolite
ownership (allocator re-architecture) is explicitly OUT of scope.

### Target store hierarchy
```
/cell/gene_expression/transcription
    /transcripts                 (RNAs unique store; lengths in nt)
    /rna_polymerase/{active,inactive}
/cell/metabolism/pools
    /ribonucleotide/{ATP,CTP,GTP,UTP}   (shared, globally allocated, biologically named)
    /inorganic/PPi   /trna/charged/...
/environment/media_id
/observation/listeners/...       (split out of biological state)
/computation/...                 (allocation bookkeeping, RNG, timestep — split out)
```

### Units
Count ports as `molecule`, lengths `nt`, rates `nt/s`, mass `fg`, via the existing
pint `ureg`.

### Contracts reflect biology (last)
Runtime-enforced DbC (flag-gated EcoliStep evaluator, OFF by default → parity-neutral)
over the biological ports: pre `all NTP pools >= 0`; post `PPi released == NTPs
incorporated`, counts >= 0; invariant active-RNAP conserved, transcript length
non-decreasing. Conditions authored as framework `narrow_condition` expr strings
(single source for audit AND runtime), evaluated by a small safe evaluator over the
frozen `contract_expr.Expr` tree (kinds name/lit/cmp/bin/neg/call; reducers
sum/min/max/abs/all/any; no eval/exec).

## Increment sequence (each parity-gated)
1. Split **observation** + **computational** ports out (`/observation`, `/computation`).
2. Physically relocate transcription-owned **unique stores** → `/cell/gene_expression/transcription/...` + biological names.
3. Reorganize shared **bulk → `/cell/metabolism/pools/...`** (allocator-facing).
4. Add **units** to the biological ports.
5. Author the **biologically-expressed runtime contract** + EcoliStep enforcement infra.

## UPDATE (approved 2026-12-26): full physical relabel + migrate analyses

Confirmed via `composites/store_groups.py`: a `biological` composite once applied
this grouping as a path relabel and was **retired because it changed the emitted
store paths and broke downstream analyses**. `store_groups.py` now keeps paths flat
and offers the grouping as display-only metadata; the exact unique-molecule split we
want already exists there as `UNIQUE_GROUPS_PHASE2`, deferred as "a genuine schema
change, same gate as splitting bulk." The emitter captures flat roots
`("global_time","bulk","listeners")` (`_helpers.py:498`); those are read by the
analyses + 3-way comparison, which live in the **separate `viva-ecoli-studies` repo**
— so a naive relabel is a CROSS-REPO break. That is exactly what retired the last
attempt.

**User chose (eyes open): the full physical relabel AND migrate the analyses.**

### Doing it properly — physical relabel + a comparison translation step (user-directed)
The engine **physically relabels the top-level stores** to the biological hierarchy
(`STORE_GROUPS` becomes the real emitted paths, not just display metadata) and emits
ONLY biological paths — a true physical re-layout, no legacy aliases. The 3-way
comparison (and analyses that need it) gain a **translation step**: a single
path-normalization adapter that maps the biological ecoli-core paths onto the
comparison's common schema, so ecoli-core / v2ecoli / vEcoli outputs still align.
This is the migration mechanism the retired attempt lacked — the break it caused is
absorbed by one translation adapter instead of rewriting every analysis.

### Revised increment sequence (full physical + comparison translation)
- **I1 (engine):** apply `STORE_GROUPS` as the real physical top-level store paths
  (bulk→cell/molecules, listeners→cell/observables, …) in the composite + emitter.
  Gate: bit-for-bit parity (numerics unchanged); the emitted SCHEMA changes by design.
- **I2 (comparison):** add the translation step to the 3-way comparison (and any
  engine-local analysis) mapping biological→common schema. Gate: comparison reproduces
  the prior result on the same runs.
- **I3 (engine):** split the monolithic `unique` store into biological groups
  (`UNIQUE_GROUPS_PHASE2`: `RNA→transcripts`, `active_RNAP→rna_polymerases`, under
  `/cell/.../transcription`), with per-molecule renames. Parity-gated.
- **I4 (engine):** biological ports + computational/observation separation on the
  transcription processes, wired to the new physical stores.
- **I5 (engine):** reorganize shared bulk → `/cell/metabolism/pools/...`.
- **I6:** units on biological ports. **I7:** biologically-expressed runtime contracts
  + EcoliStep enforcement infra.

This is a multi-session, cross-repo program (engine + viva-ecoli-studies). Each
increment carries a parity gate (numerics) and, where it touches emitted paths, a
comparison/analysis-still-works gate via the translation step.

## Note (discovered during wiring recon)
The store tree is SHARED across processes: `RNAs`/`active_RNAPs` are touched by
transcript_initiation, transcript_elongation, rna_degradation, rna_maturation; `bulk`,
`listeners`, `environment` by nearly all. So the "transcription slice" is a SUBSYSTEM
(those RNA processes), not one process — increment boundaries are refined against the
composite wiring before each step, and the gate is re-proven each time.
