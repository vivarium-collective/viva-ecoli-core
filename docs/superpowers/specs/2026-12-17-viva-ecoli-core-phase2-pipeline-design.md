# viva-ecoli-core — Phase 2: the parameter DB (sim_data pipeline as a real framework)

**Status:** DRAFT for review (v2 — incorporates the builder-check + decisions of
2026-12-17). Design doc for Phase 2 of the three-phase program (Phase 1 =
extraction + parity gate, DONE; Phase 3 = biology-first state + process
migration, charter). Supersedes the Phase-2 charter in
`2026-12-17-viva-ecoli-core-extraction-design.md` §6.

**Nothing is built from this doc until it is approved.** Decisions made with Eran
are recorded in §8; calls I made on smaller points are marked **[call]**.

---

## 1. Intent and the why

Today `ecoli-sources → ParCa → sim_data` is not a framework. A ~60-minute fit
produces a giant nested `SimulationDataEcoli` object; the pipeline persists it as
a **~300 MB pickled "chassis"** (`parca_state.pkl`) plus a consumable bundle of a
**dill'd configs dict** (`sim_data_cache.dill`), a **raw `simData.cPickle`**, and
`initial_state.json`, dropped into a human-chosen directory (`out/cache`). Three
taxes follow, all confirmed in the code:

1. **Drift — false rebuilds.** Cache identity is a sha256 over the *source bytes*
   of a **hand-maintained `INPUT_FILES` list** (`library/cache_version.py`).
   Editing any listed file — even a docstring — busts every cache and forces a
   refit.
2. **Drift — silent staleness.** Because the list is hand-maintained, a step or
   composite that changes the artifact's shape but isn't listed busts **no**
   cache: a stale bundle verifies clean and mis-hydrates. The module's history is
   a running chase after exactly this bug.
3. **Opacity + fragility.** The parameters are locked inside pickled Python
   objects (and the configs even embed base64-**dill'd** scipy rate functions —
   `library/sim_data.py:1322`), so you can't *query* a parameter, and the
   artifact only loads under a narrow scipy range.

Meanwhile the consumption side is already clean and must be preserved: **every
process reads only flat config dicts** produced by the single projection seam
`LoadSimData.get_*_config(time_step)` (`library/sim_data.py`). Processes never
touch `sim_data`.

**Phase 2 turns the artifact into a parameter database.** Instead of an opaque
pickled object, the fit populates a **queryable DuckDB parameter DB**: each
parameter is a typed, unit-tagged, provenance-carrying record. The existing
`get_*_config` outputs become **queries/views over the DB**. The DB is
**content-addressed, versioned, and provenance-tracked**; it is produced once per
set of inputs and reused; and it carries none of the three taxes. This is the
charter's "streamlined, more-organized successor to sim_data," and it is the
natural substrate for Phase 3's biology-first reorganization.

### Why now
Phase 1 left a validated frozen reference and a parity gate, so we can change the
pipeline's machinery while *proving* the numbers are unchanged. Several `viva-*`
workspaces are about to adopt this engine; fixing the pipeline first stops the
drift tax from multiplying.

### Success looks like
- A composite asks for parameters; the framework computes a **content key** from
  the fit inputs, returns the cached **parameter DB** on a hit, or fits once and
  populates it on a miss — no human `--cache-dir`, no wrong-strain reuse, no
  cwd-dependent ambiguity.
- Parameters are **queryable** (`SELECT … FROM parameters WHERE …`) with values,
  units, dtype/shape, and provenance per row.
- `get_*_config` is a set of **views/queries** that reproduce today's config
  dicts **bit-for-bit** (parity gate), re-derivable in **seconds** from the DB —
  so editing projection code never triggers a refit.
- A harmless code edit does not refit; a fit-affecting change produces a new DB;
  a contract change is a **deliberate schema-version bump**; a shape mismatch is
  caught **structurally at open**, never mis-hydrated.
- Phase 2 also retires the Phase-1 transitional pieces that native regeneration
  makes unnecessary (the `tests/conftest.py` pickle alias, the legacy
  `library/config_defaults.pickle`).

## 2. Goals / non-goals / anti-goals

**Goals**
- Make the fit's output a **DuckDB parameter DB**: typed, unit-tagged,
  provenance-per-row parameter records, with large structured arrays stored as
  referenced parquet and embedded functions stored as **reconstructable rows**
  (form + `_data`), not dill.
- Make `get_*_config` **queries/views** over the DB that reproduce today's config
  contracts exactly.
- **Content-address** the DB and make discovery automatic (pull-or-compute),
  replacing path + fingerprint-stamp.
- Replace hand-maintained `INPUT_FILES` with a **principled, auto-computed,
  AST-normalized code fingerprint**, plus structural validation at open.
- **Two-level**: the DB is the (expensive) fit artifact; the queries are the
  (cheap) projection — a projection-code edit re-projects without a refit.
- Preserve the provenance chain and fold it into the content address + per-row
  provenance.
- Keep numbers identical — **gate every change with the Phase-1 parity gate**,
  run against a natively built DB.
- Retire the Phase-1 pickle alias + legacy `config_defaults.pickle`.

**Non-goals**
- **Not** speeding up the ParCa *fit* (the ~60-min science is unchanged; the win
  is never re-running it needlessly + fast queries).
- **Not** reorganizing parameters into **biological** entities/units — that is
  Phase 3. Phase 2's schema is generic-but-typed; the queries reproduce the same
  config outputs. **[call]**
- **Not** changing ParCa's input contract (pinned `ecoli-sources` TSVs stay the
  source).
- **Not** relaxing the scipy/numpy pins (see §3 — they are runtime/golden
  concerns, not artifact concerns).

**Anti-goals**
- Shipping another un-versioned blob as the "solution."
- Re-homing the pickle into a DB wrapper without making parameters first-class
  and queryable.
- Re-introducing either drift failure mode.
- Coupling Phase 2 to Phase 3's biological reorganization.

## 3. Constraints (corrected from the builder-check)

- **Preserve the seam.** `get_*_config()` outputs must match today's exactly
  (same keys/shapes/dtypes/units). Processes are untouched.
- **Parity-preserving.** Baseline + colony signatures match the Phase-1 goldens
  (source commit `de5147b`) bit-for-bit, or a re-baseline is deliberate and
  recorded.
- **The configs are not plain numeric.** They contain `{_function/_data}` specs
  (`library/function_registry.py`), base64-dill'd rate functions
  (`sim_data.py:1322`), dicts with non-string keys, structured arrays, nested
  dicts/lists, and pint Quantities. The DB design must encode all of these as
  rows/arrays/functions — not store dill.
- **The scipy/numpy pins stay.** `scipy<1.17` is a **runtime LSODA memory leak**
  (two-component-system + equilibrium processes call LSODA every tick), not an
  artifact concern. `scipy<1.18` is chassis-unpickle + fit-time `CubicSpline`.
  `numpy<2.5` is golden bit-sensitivity. **Phase 2 does not relax them.**
- **The raw chassis stays.** `SimulationDataEcoli` is still needed live by
  independent-founders, UQ injection, and metabolism-redux (§5.4), so a raw
  export remains — the one pickled artifact.
- **ecoli-sources fixed; fit is build-time** (tick-token DAG, not
  `Composite.run`).
- **No AI attribution; clean history; worktree discipline.**

## 4. Approaches

### A — Parameter DB + query projection  **(chosen)**
Keep the 9 fit steps untouched. Replace the output: a **materializer** loads the
fitted parameters into a **DuckDB parameter DB** (typed rows + referenced parquet
arrays + reconstructable function rows). `get_*_config` becomes **views/queries**
over the DB. The DB is content-addressed (fit level); the queries are the
projection level. A raw chassis export is kept for the three live-object
consumers. Parity-gated.

### B — Keep the pickle, add a cache registry
Rejected: parameters stay opaque/un-queryable and the dill/scipy fragility
remains — re-homes the pickle (anti-goal).

### C — Go straight to Phase-3 biological schema
Rejected: couples Phase 2 and Phase 3 and conflates "better machinery, same
numbers" with "reorganize the biology." Phase 2's DB is merely *designed to
accommodate* the biological schema later.

**Chosen: A.**

## 5. The decided "how" (Phase 2)

### 5.1 The parameter DB (DuckDB)  — the artifact
A single DuckDB file per content key. At the right altitude (exact schema → the
plan):
- A **parameters** relation of typed records: a namespace/name path, a scalar
  value **or** a reference to a large array, `dtype`/`shape`, **units as data**,
  and a provenance reference. Generic-but-typed now; biological entities are
  Phase 3. **[call]**
- **Large structured arrays** (e.g. `rna_data`) stored as **parquet** in the
  store, which DuckDB queries in place; the DB row holds the reference +
  dtype/shape/units. **[call]**
- **Embedded functions** (the former dill'd rate functions, and the
  `{_function/_data}` specs) stored as **rows**: the registry function name +
  its `_data`; reconstructed on read by `library/function_registry.py`. **No dill
  in the DB.** (Per decision §8.1.)
- A **meta/provenance** relation: artifact-schema version, content key, build
  params, ecoli-sources identity, tool versions, the `derived_from` chain (per
  row + overall), build timestamp/host.

### 5.2 `get_*_config` as queries  — the projection (the seam, unchanged outputs)
Each `get_<name>_config(time_step)` becomes a **view/query** that assembles the
flat config dict the process expects: reading parameter rows, dereferencing array
parquet, reconstructing functions, and re-attaching units. Signatures and outputs
are unchanged; processes see nothing new. The stored/queried set is the **27
cached configs** (`core.py` `_CACHE_CONFIG_NAMES`) with
`REQUIRED_CACHE_CONFIG_NAMES` (mass-listener, metabolism) a hard-fail; the
getters that are never cached today (redux metabolism, mass, bulk-timeline,
rna-interference) are computed live as now. **[call]** `time_step` is stored at
its default and re-stamped on read. **[call]**

### 5.3 Two-level content-addressed store
- **Level 1 — the DB (expensive).** Content key = **AST-normalized import-closure
  fingerprint** of the *fit* code path ⊕ **ecoli-sources identity** (pinned rev +
  overrides + data-file set) ⊕ **fit build params** (`mode`, `rnaseq_source`,
  `rnaseq_cross_fill`, condition, media, seed, `n_seeds`, `allow_partial_fit`,
  strain identity: `new_genes`/`bundle_overrides`/`bundle_manifest`/
  `perturbations`, and env-driven config inputs: `growth_law_mode`,
  emergent-growth, env `n_seeds`) ⊕ **tool versions** (numpy, scipy, cvxpy, ecos,
  numba) ⊕ **provenance chain**. (`cpus`/`resume-from-step` are operational, not
  in the key.) **[call]**
- **Level 2 — the queries (cheap).** The `get_*_config` views depend on
  projection code + artifact-schema version only; they recompute from the DB in
  seconds, so **editing a getter/view never refits**. Optionally memoized.
- **Store:** `<store_root>/<level-1-key>/` holds `parameters.duckdb`,
  `arrays/*.parquet`, the raw chassis export, and meta. Default `store_root` is a
  per-user/workspace cache dir; a **remote/shared store is a later seam**, not in
  Phase 2 (per §8). Writes are **temp-dir-then-atomic-rename under a lock**
  (carried over from `core.py`); GC deferred. **[call]**
- **Discovery:** `resolve_or_build(build_params)` computes the key and
  returns-or-fits — generalizing today's `resolve_or_build_parca` in
  `workflow/parca_study.py` (which shells to the CLI). No human `--cache-dir`;
  wrong-strain reuse and cwd ambiguity disappear because identity is the key.
- **Validation at open (replaces `verify_cache_version`/`StaleCacheError`):**
  check schema version + presence of required configs/namespaces structurally; a
  contract change is a deliberate **schema-version bump**. Consumers that import
  `verify_cache_version`/`StaleCacheError` today
  (`workflow/parca_study.py`, `steps/parca_bundle.py`, `tests/test_clean_engine.py`)
  migrate to the new API.

### 5.4 The raw chassis export (kept)
A raw `SimulationDataEcoli` export (the chassis pickle) is written alongside the
DB, because three features need the live object:
`composites/ecoli_baseline.py` independent-founders (re-draws a founder per seed
via `generate_initial_state`), `_pbg/uq_sim_data_injection.py` (perturbs
attribute paths from `simData.cPickle`), and `library/inject.py`
metabolism-redux. This is the **one remaining pickle** (scoped; it carries the
`scipy<1.18` unpickle coupling). **Future:** UQ perturbation has a DB-native
successor (override/overlay rows) and independent-founders can draw from the DB —
candidates to retire the raw export in Phase 3; out of scope here.

### 5.5 Parity + Phase-1 cleanup (scoped correctly)
- The parity gate re-runs against a **natively built DB** (via the query
  projection); signatures must match the `de5147b` goldens, or re-baseline
  deliberately. **If the round-trip reorders floats or a fresh fit differs, a
  deliberate re-baseline is Eran's call** (bit-exactness on a fresh fit is not
  guaranteed given dependency sensitivity).
- **Parity gate stays local/pre-merge** in Phase 2 (the ~60-min fit isn't
  CI-cheap); revisit CI-blocking when a shared store exists. (Per §8.)
- Native regeneration lets us **delete the `tests/conftest.py` pickle alias and
  the legacy `library/config_defaults.pickle`**. The scipy/numpy pins are **not**
  relaxed (§3).

## 6. What this touches (sizing sketch — not the plan)
- **New:** the materializer (DuckDB populate; replaces `step_10_write_sim_input`'s
  dump), the parameter-DB reader + `get_*_config` views, the content-addressing +
  AST-normalized fingerprint module (replaces `INPUT_FILES`), structural
  open-time validation, `resolve_or_build` (generalizes
  `workflow/parca_study.py`), the function-reconstruction path.
- **Changed:** `library/sim_data.py` (`LoadSimData` source → DB queries),
  `core.py` (`save_sim_input`/`load_cache_bundle`), `cli/parca.py` output,
  `cache_version.py` (fingerprint), and the downstream bundle/`cache_dir`
  readers: `steps/parca_bundle.py`, `workflow/lineage.py`,
  `steps/batch_baseline_runner.py`, `composites/_helpers.py`,
  `cli/build_cache.py`, `composites/vecoli.py`, `workflow/parca_study.py`.
- **Removed (end of Phase 2):** pickle alias, legacy `config_defaults.pickle`,
  hand-maintained `INPUT_FILES` source-byte hashing.
- **Untouched:** the 9 fit steps' science; processes; ecoli-sources input; the
  `get_*_config` output contracts.

## 7. Risks
- **Numeric equivalence of the query projection.** Re-attaching units,
  dereferencing parquet arrays, and reconstructing functions must reproduce the
  getters' outputs exactly. Mitigation: a **getter-level equivalence harness**
  (old live-object path vs DB-query path, per config name) + the parity gate.
- **Function reconstruction.** Re-deriving the former dill'd rate functions from
  `_data` via the registry must match the originals numerically. Mitigation: the
  equivalence harness covers these specifically; if a function genuinely can't be
  reconstructed, that row is the exception to the "no dill" rule and gets flagged.
- **Fingerprint blind spots.** AST-normalized import-closure can still miss
  in-function imports, `__import__`/`importlib`, registry string lookups, and
  runtime data files; the fit closure is large (~40k lines) so broad edits refit
  regardless. Mitigation: include ecoli-sources + explicit data-file set + tool
  versions in the key; two-level split limits blast radius; parity is the numeric
  backstop.
- **Env/module-level state** (`growth_law_mode`, emergent-growth,
  `_resolve_n_seeds`) shapes configs; it must be captured in build params or the
  key is incomplete. Mitigation: fold these into build params (§5.3).
- **Golden re-baseline** may be needed if the DB round-trip changes float
  ordering — Eran decides (§5.5).
- **DuckDB dependency weight** + array-in-parquet ergonomics; mitigated by
  keeping big arrays external and the DB embeddable/single-file.

## 8. Decisions (made with Eran, 2026-12-17)
1. **Artifact = parameter DB on DuckDB.** Embedded functions reconstructed from
   `_data` via the named-function registry — **no dill stored**. Large arrays as
   referenced parquet; scalars/units/provenance as typed rows.
2. **Keep the raw chassis export** for independent-founders / UQ / metabolism-redux
   (§5.4).
3. **Two-level cache** — DB (fit) vs queries (projection); projection edits don't
   refit (§5.3).
4. **Parity gate stays local** in Phase 2 (§5.5).
5. **Schema generic-but-typed now; biological reorganization is Phase 3** (my
   call, §2 non-goals).

## 9. Left to the builder
The exact DuckDB schema (tables/columns, how function rows and array refs are
keyed), the parquet array conventions, the AST-normalized closure walker, the
unit-as-data encoding, the `resolve_or_build` + validation API shapes, and the
getter-level equivalence harness. The plan (next step: `writing-plans`) pins
task-level interfaces and tests.
