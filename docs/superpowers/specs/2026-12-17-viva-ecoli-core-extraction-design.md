# viva-ecoli-core — Phase 1: Extraction + Parity Gate

**Status:** draft for approval · **Date:** 2026-12-17 · **Author:** Eran Agmon (with Claude)

> This document specs **Phase 1 only** — carving the pure simulator out of
> `source-engine` into a new `viva-ecoli-core` repo and standing up a permanent
> parity gate. Phases 2 and 3 are captured as **charters** (intent + guardrails,
> not yet a buildable spec); each gets its own design doc when we reach it.

---

## 1. Intent and the why

`source-engine` today is a single repo that is *both* a simulator and a research
workspace — processes, ParCa, composites, plus investigations, studies,
dashboards, comparison harnesses, reports. Other E. coli workspaces
(`sms-ecoli`, `3d-ecoli`, `ecolicommunity`, `viva-ecoli-studies`) depend on it
as an engine through ad-hoc extras. Three chronic pains follow:

1. **sim_data drift.** `sim_data` is regenerated constantly and is "always out
   of sync." There is no versioned, cached, provenance-tracked artifact — the
   `ecoli-sources → ParCa → sim_data` path is not a real framework.
2. **A hostile state structure.** The whole-cell state is organized as a flat
   `bulk` counts-vector plus a `bulk_name_to_idx` map — a *computational*
   representation standing in for the biology. It is hard to read, hard to
   reason about, and conflates computational types (arrays, indices,
   stoichiometry matrices) with biological ones (species, counts,
   concentrations).
3. **No clean engine boundary.** Because the simulator and the research content
   live together, downstream workspaces pull in far more than the engine, and
   the engine has no independent release cadence or test surface.

**This program** extracts a pure simulator — `viva-ecoli-core` — that every
`viva-*` E. coli workspace depends on, then (later phases) rebuilds the sim_data
pipeline as a real framework and reorganizes the state around biology with
unit-typed ports.

Phase 1's job is narrow and safety-first: **move the engine into its own repo
with zero numeric change, and erect a permanent parity gate** so every later,
riskier change is checked against a frozen reference.

### Why now
sim_data regeneration/drift is a recurring tax, and a growing set of workspaces
depend on the engine. Establishing the boundary + gate now is the prerequisite
that makes the pipeline rebuild (Phase 2) and the biology-first redesign
(Phase 3) safe to attempt at all.

### Success looks like
- `viva-ecoli-core` exists as a private repo, `pip`-installable, importable as
  `viva_ecoli_core`, exposing `build_composite(...)` / `build_core(...)` and the
  ParCa CLI.
- `build_composite("ecoli_baseline")` (and colony/population) runs from the new
  repo and is **numerically identical** to today's `source-engine` on a frozen
  reference.
- A parity test runs in CI as a **permanent gate** and fails on any
  unintended numeric drift.
- `viva-ecoli-studies` consumes `viva-ecoli-core` as its engine; `source-engine`'s
  research content has a documented fold-in path (execution deferred — see §7).

---

## 2. Goals / non-goals / anti-goals

**Goals (Phase 1)**
- A standalone private `viva-ecoli-core` package: processes, steps, simulator
  composites (`ecoli_baseline` + helpers), **colony/population** composites,
  `library/` (schema, sim_data loader, step base), `types/`, `core.py`,
  `cache.py`, `cell_shape`, `bridge`, and the **full ParCa pipeline**.
- A frozen vEcoli-equivalence reference + a parity check wired into CI as a
  blocking gate.
- `viva-ecoli-studies` repointed at the new core.
- No behavioral/numeric change: this is lift-and-shift.

**Non-goals (Phase 1 — deferred to later phases)**
- Any change to the sim_data pipeline's machinery or output format (Phase 2).
- Any change to the state/store structure, port names, or types (Phase 3).
- Making the repo public (deferred until it's proven; public later).
- Physically preserving git history/blame on moved files (we accept losing it —
  see Approach B, §4.2).

**Anti-goals (would make this a failure even if it "works")**
- A new repo that silently diverges numerically from `source-engine` — the gate exists
  precisely to prevent this.
- A "partial" engine where a downstream workspace still has to reach back into
  `source-engine` for some processes — the cut must be clean.
- Dragging research/workspace content (investigations, dashboards, comparison
  harnesses) into the engine repo.
- Recreating the drift problem by shipping yet another un-versioned sim_data
  blob as if it were Phase 2's solution.

---

## 3. Constraints

- **Parity = gate, not cage** (the governing decision). Phase 1 changes *nothing*
  numerically. In later phases, rework may move numerics *where clearly better*,
  but only by **deliberately re-baselining** the frozen reference, never silently.
- **ParCa keeps reading `ecoli-sources`.** The pinned `ecoli-sources` git bundle
  (`rev 86607c4…`) remains the raw-data source of configuration. ParCa may be
  adjusted internally, but its input contract (ecoli-sources raw data) is fixed
  for Phase 1.
- **`AGENTS.md` working discipline.** Canonical `~/code/<repo>` checkouts are
  read-only/shared; all commits happen in a dedicated worktree. No AI attribution
  in commits/PRs. Squash-merge. Never auto-merge.
- **Scale.** The core is large: ~135 process modules, 46 steps, 21 composites,
  76 library modules, 12 type modules, 114 ParCa modules. The extraction is
  mechanically broad; the gate is what keeps it honest.
- **Existing cross-repo `build_core` convention.** `source-engine.core` composes other
  repos' `build_core(core)`; the new package must preserve this seam so
  downstream workspaces keep extending the core.

---

## 4. Approaches

### 4.1 Governing approach — parity stance (decided)
Three were considered: **strict parity** (representation-only, numerics frozen
forever), **parity as a gate not a cage** (frozen reference for the unchanged
core; rework may move numerics where clearly better, re-baselined deliberately),
and **clean break** (drop vEcoli parity as the organizing goal). **Chosen: gate,
not cage.** It keeps a validated safety net while leaving room for the Phase-3
biology-first rework to improve numerics where justified. Strict parity would
forbid the very improvements that motivate the program; a clean break throws
away the only external validation we have.

### 4.2 Extraction method (decided)
- **A — history-preserving surgical split** (`git filter-repo`): keeps blame;
  fiddly on a repo this size; husk cleanup separate.
- **B — fresh repo, copy-forward** (one import commit, no history): fastest to a
  real repo; loses per-file blame. **← CHOSEN.**
- **C — seam-first, split last** (draw the package boundary inside `source-engine`,
  prove the gate, then split): safest, but delays the repo existing.

**Chosen: B.** The user wants the private repo to physically exist sooner and
accepts losing blame. We mitigate B's main risk (a broken intermediate) by
bringing the parity gate up *immediately* after the copy, before any cleanup.

### 4.3 Repo topology (decided)
- **`viva-ecoli-core`** (new, private → public later): the single engine
  dependency every `viva-*` E. coli workspace points at.
- **`viva-ecoli-studies`** (exists): repoint its `[engine]` extra from `source-engine`
  → `viva-ecoli-core`.
- **`source-engine`**: **retire** — its research content (investigations, comparison,
  validation, perturbations, millard/distilled composites, inference, dashboards)
  folds into `viva-ecoli-studies`. End state: two repos (engine + studies)
  instead of three. *The fold-in itself is scoped but its execution is deferred —
  see §7.*

Alternative (keeping `source-engine` as a husk workspace) was rejected: more repos,
more drift, exactly what we're trying to end.

---

## 5. The decided "how" (Phase 1)

### 5.1 The cut — what moves into `viva-ecoli-core`
**In (engine):**
- `source-engine/processes/` (incl. `processes/parca/` — the full 9-step ParCa
  pipeline)
- `source-engine/steps/`
- `source-engine/composites/` — the **simulator** composites: `ecoli_baseline` +
  `_helpers`, colony (`ecoli_colony`, `ecoli_population`), `parca`/`parca_prep`,
  `store_groups`, `vecoli`, and their direct helpers
- `source-engine/library/` — schema, `sim_data` loader, `ecoli_step`, cache/version,
  initial conditions, media, class/molecule stores, etc.
- `source-engine/types/`
- `source-engine/core.py`, `source-engine/__init__.py` (the `build_composite`/`build_core`/
  registry surface), `source-engine/cache.py`, `source-engine/cell_shape.py`,
  `source-engine/bridge.py`, `source-engine/colony.py`
- `pbg_source-engine/` (the pbg core/evaluators) — travels with the engine
- Console scripts: `…-parca`, `…-colony` (renamed under the new package)
- The ParCa input override files **for now** (the pipeline's redesign is Phase 2,
  out of scope here). **The large ParCa blob is NOT shipped in the wheel** —
  `pyproject.toml` already excludes it; it is provisioned from
  `ecoli-sources`/workspace/cache. The engine carries the *provisioning
  mechanism*, not the blob.
- **Engine-essential `scripts/`** become proper modules inside the package: the
  parity gate (`parity_check.py`), the ParCa drivers (`parca_run.py`,
  `build_cache.py`), and the `scripts/_compare/` package that `core.py` imports
  for report-card-Step registration → a `viva_ecoli_core/_compare` subpackage.
  Pure-research scripts (ABC-SMC, calibration, comparison ensembles, S3 report
  tooling) fold out with studies.

**Out (folds into `viva-ecoli-studies`, not Phase-1 engine):**
- `investigations/`, `workspace/`, studies, `reports/`, `out/`
- `source-engine/comparison/`, `source-engine/validation/`, `source-engine/visualizations/`,
  `source-engine/dashboard_sources.py`, `source-engine/workbench_viewers.py`
- `source-engine/perturbations/`, `source-engine/inference/`
- Research composites: `ecoli_millard*`, `ecoli_distilled*`, `_distilled_state`,
  `ecoli_structural`, millard/reactor/pdmp variants
- `source-engine/structural/` (structural lives with `3d-ecoli`/studies, not the engine)

**Cross-cut imports — the rule (decided, because it guards an anti-goal).**
The directory cut is not clean at the import level: some IN files import OUT
content today (all via guarded `try/except` hooks):
- `core.py` → `scripts._compare.report_cards` (report-card Step registration)
- `ecoli_baseline.py` → `scripts.run_comparison_ensemble` (the opt-in
  `match_simdata` path) and `source-engine.perturbations` (opt-in perturbation
  overlays)
- `vecoli.py` → `scripts._compare.config_adapter`

Ruling: **no engine→research import survives.** Split by *kind*, not directory:
- *Engine-structural* bits (`_compare` report-card registration, `config_adapter`)
  move **into** `viva_ecoli_core` (the `_compare` subpackage above).
- *Research* paths (`run_comparison_ensemble`'s matched-initial-state,
  `perturbations`) become **registration seams**: the engine keeps the
  extension point (its `try/except` already tolerates absence), and
  `viva-ecoli-studies` registers the behavior back via the existing cross-repo
  `build_core(core)` convention.

Why this is safe for the gate: every research hook above is **opt-in and
off the default `ecoli_baseline` trajectory** (`match_simdata`/`perturbations`
are unset in the gated run), and report-card registration is **non-numeric**
(it registers grading Steps, it does not change the simulation). So moving them
out leaves the **gated baseline numerics unchanged** — the signature gate then
*proves* no silent behavioral drift crept in.

**Remaining builder judgment** (§8): the exact home of a handful of dual-use
`library/` modules (e.g. `comparison_composite.py`, `distilled_adapter.py`) — the
import graph decides (engine-imported → core; research-only → folds out);
document each call.

### 5.2 Rename
Package import path `source-engine` → `viva_ecoli_core`. Provide a thin back-compat
shim **only** where a downstream workspace still imports `source-engine` during the
transition; the shim is temporary and tracked for removal. CLI entry points
re-prefixed (`viva-ecoli-core-parca`, etc.) with the old names aliased during
transition.

### 5.3 The parity gate (the heart of Phase 1)

**There are two distinct "parity" mechanisms in the repo, and they answer
different questions. Phase 1 uses the first as its blocking gate.**

- **Extraction-parity (THE Phase-1 blocking gate): self-referential
  deterministic signature.** `scripts/parity_check.py` builds `ecoli_baseline`
  (and a smaller colony check) with a null emitter, runs a fixed
  (seed, condition, n_steps), and compares a deep-state **signature** to a
  committed golden. It is bit-deterministic, runs in seconds, needs only
  `build_composite` — **no vEcoli, no stochastic ensemble sweep**. This is
  exactly what a lift-and-shift must guarantee: *the new repo is numerically
  identical to today's `source-engine`.* It runs as a **blocking CI check** in
  `viva-ecoli-core`.

- **Model-validity (NOT the Phase-1 gate): vEcoli-equivalence card.**
  `scripts/pin_vecoli_equivalence_reference.py` + `grade_vecoli_equivalence.py`
  + `source-engine/comparison/{vecoli_adapter,vecoli_parca}.py` grade a v2-vs-**real
  Covert vEcoli** ensemble. This validates *model fidelity to vEcoli*, which a
  pure extraction does not change, and it is heavy (requires a full vEcoli
  ensemble sweep, local or `s3://`). It therefore **folds OUT with studies**
  (`viva-ecoli-studies`), where it stays runnable but non-blocking. This removes
  the apparent §5.1 conflict: `source-engine/comparison/` is research content and
  folds out; the Phase-1 gate does not touch it.

- **Re-baselining is explicit:** changing the committed golden signature requires
  a dedicated commit that says why; the gate never auto-updates.

- **Golden provisioning:** the committed golden is the small **trajectory
  signature**, not a large artifact. The ParCa bundle needed to *build* the
  composite is obtained in CI the **same way `source-engine` CI obtains it today**
  (from `ecoli-sources`/workspace/cache — reuse, don't invent); if no such CI
  provisioning exists yet, regenerating ParCa in CI (minutes) is the fallback.
  The gate environment must honor the `scipy>=1.14,<1.17` pin (authoritative in
  `source-engine/pyproject.toml`; ParCa pickles are scipy-version-fragile) and record
  the exact scipy version in the golden metadata.

Builder decides (§8): bit-identical vs per-observable tolerance in the signature
comparison, and the exact (seed, condition, n_steps) of the golden — but the
*choice of mechanism* (self-referential signature), the blocking gate, and the
"re-baseline only deliberately" rule are fixed here.

### 5.4 CI / packaging
- `pyproject.toml` for the new repo carries the engine deps (`vEcoli[dev]`,
  `ecoli-sources` pinned, emitters, bigraph-schema/process-bigraph, numpy/cython
  build) and the engine extras (`dev`, `ray`, `perf`, `structural` if kept, etc.).
  Research-only extras (`report`) fold out.
- Workspace CI mirrors `source-engine`'s but drops study/investigation jobs; adds the
  parity gate as a required check.

---

## 6. Phase 2 & 3 charters (not buildable specs — captured for sequencing)

### Phase 2 — sim_data pipeline as a real framework
`ecoli-sources → ParCa → <parameter object>` becomes a **cached,
content-addressed, versioned, provenance-tracked** artifact instead of a
constantly-regenerated, drift-prone pickle. ParCa's output is a **streamlined,
more-organized successor to `sim_data`** (not the old pickle re-homed) — and it
will naturally inherit Phase 3's biology-first organization + units. Keeps
reading the same `ecoli-sources` raw data. Parity-preserving: same numbers,
better machinery. *Gets its own design doc.*

### Phase 3 — biology-first state + process migration
Reorganize the whole-cell state so the **store hierarchy, store names, port
names, and the types flowing through ports are biological**, with the
array/index/stoichiometry machinery pushed behind a projection seam — never
reached into directly by a process. **Cleanly separate computational types from
biological types.** Ports carry unit-typed biological quantities
(`Counts[...]`, `Concentration [mmol/L]`, `Δψ [mV]`). Migrate processes onto the
new structure, bringing the mathematics forward via the `ProcessContract`
math/symbols and making ports unit-typed. Done subsystem-by-subsystem behind the
Phase-1 parity gate, re-baselining deliberately where numerics improve.
`library/{molecule_classes,class_stores}.py` are a starting point. *Gets its own
design doc.*

---

## 7. What's deferred (scoped, not executed in Phase 1)

- **Folding `source-engine` research content into `viva-ecoli-studies`** and archiving
  `source-engine`. Phase 1 *defines* the cut and repoints the engine extra; the actual
  migration of investigations/comparison/etc. and the archival of `source-engine` is a
  follow-on so Phase 1 stays a clean lift-and-shift of the engine. (Until it
  lands, `source-engine` remains readable but frozen as the source of truth for the
  parity reference.)
- **Making `viva-ecoli-core` public.**

**Co-installation is forbidden (correctness, not just hygiene).** `source-engine` and
`viva_ecoli_core` must never be importable in the same interpreter: both run the
same composite-generator/process decorators into process-bigraph's **global**
registries and both declare `[project.scripts]`, so co-installation causes an
"ambiguous architecture name" collision. Therefore the parity reference is a
**captured frozen artifact** (the committed golden signature + a reference ParCa
bundle), generated once from `source-engine` in a *separate* environment — CI for
`viva-ecoli-core` never imports `source-engine`. When `viva-ecoli-studies` repoints, it
drops `source-engine` from its deps entirely (no transitional co-install). Any
back-compat `source-engine` shim (§5.2) therefore lives *in a consumer that does not
also install the real `source-engine`*.

---

## 8. Left to the builder

- Exact home of dual-use `library/` modules — resolved by the import graph
  (engine-imported → core; research-only → folds out); document each decision.
  (The cross-cut imports in `core.py`/`ecoli_baseline.py`/`vecoli.py` and the
  `scripts/` split are **already ruled on** in §5.1 — not open.)
- Parity-gate specifics: bit-identical vs per-observable tolerance bands, and the
  golden's (seed, condition, n_steps). The blocking gate + deliberate-rebaseline
  rule are fixed; the thresholds are the builder's, reusing the existing
  comparison harness's metrics.
- Mechanics of Approach B: how the single import commit is assembled, shim
  placement for transitional `source-engine` imports, and CLI-alias wiring.
- CI job layout in the new repo (which `source-engine` jobs carry over, which drop).
- The transitional back-compat shim's lifetime and removal tracking.
```
