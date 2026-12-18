# viva-ecoli-core — Phase 2: sim_data pipeline as a real framework

**Status:** DRAFT for review. Design doc for Phase 2 of the three-phase program
(Phase 1 = extraction + parity gate, DONE; Phase 3 = biology-first state +
process migration, charter). Supersedes the Phase-2 charter in
`2026-12-17-viva-ecoli-core-extraction-design.md` §6.

**Nothing gets built from this doc until it is approved.** Engineering calls I
made where the charter was silent are marked **[call]**; decisions that are
genuinely yours are collected in §8.

---

## 1. Intent and the why

Today `ecoli-sources → ParCa → sim_data` is not a framework — it is a
~60-minute fit that dumps a **~300 MB pickled `SimulationDataEcoli` object**,
plus a projected `sim_data_cache.dill` and a raw `simData.cPickle`, into a
human-chosen directory (`out/cache`). Three recurring taxes follow from that
(all confirmed in the current code):

1. **Drift — false rebuilds.** Cache identity is a sha256 over the *source
   bytes* of a **hand-maintained `INPUT_FILES` list** (`library/cache_version.py`:
   `sim_data.py`, `core.py`, `cache_version.py` itself, every composite, some
   ParCa steps…). Editing any listed file — even a docstring — busts every
   cache and forces a ~60-minute refit.
2. **Drift — silent staleness.** Because the list is hand-maintained, a
   composite or step that changes the artifact's shape but *isn't* listed busts
   **no** cache: a stale bundle verifies clean and mis-hydrates. The module's
   own history is a chase after exactly this class of bug.
3. **Fragility.** The artifact pickles live scipy `PPoly`/`CubicSpline`
   interpolators, so it only loads under `scipy>=1.14,<1.17` (hence the hard pin
   and `processes/parca/_scipy_compat.py` shims). A scipy bump breaks every
   existing cache.

The consumption side is already clean and must be preserved: **every process
reads only flat config dicts** produced by the single projection seam
`LoadSimData.get_*_config(time_step)` (`library/sim_data.py`). Processes never
touch `sim_data`. So the drift and fragility live entirely in *how the artifact
is built, serialized, discovered, and validated* — not in what processes need.

**Phase 2 rebuilds that machinery into a real framework**: a streamlined,
self-describing, **content-addressed, versioned, provenance-tracked** artifact
that feeds the *same* `get_*_config` contracts, with the same numbers (the
Phase-1 parity gate is the backstop), better machinery, and none of the three
taxes.

### Why now
Phase 1 left a validated, frozen reference and a parity gate. That makes it safe
to change the pipeline's machinery without changing its numbers — we can prove
"same numbers, better machinery" on every step. Several `viva-*` workspaces are
about to depend on this engine; fixing the pipeline before they adopt it stops
the drift tax from multiplying.

### Success looks like
- A composite asks for a parameter artifact; the framework **computes a content
  key** from (code identity ⊕ build params ⊕ ecoli-sources identity ⊕
  provenance chain ⊕ artifact-schema version) and **returns a cached artifact on
  a hit, or fits once and stores it on a miss** — no human `--cache-dir`, no
  wrong-strain reuse, no cwd-dependent ambiguity.
- The artifact is a **version-neutral numeric store** (no pickled Python object
  graph, no live scipy objects) that loads under any supported scipy/numpy.
- A harmless code edit does **not** force a refit; a code change that could move
  the numbers **does** produce a new key; a shape/contract mismatch is **caught
  structurally at load**, never mis-hydrated.
- The **parity gate runs against a freshly built native artifact** (not the
  Phase-1 legacy pickled bundle) — which lets it run in CI and lets us delete
  the transitional pickle alias (`tests/conftest.py`), the legacy
  `config_defaults.pickle`, and relax the scipy pin.

## 2. Goals / non-goals / anti-goals

**Goals**
- Replace the drift-prone pickle bundle with a streamlined, self-describing,
  version-neutral numeric artifact behind the existing `get_*_config` seam.
- Make artifact identity **content-addressed** and discovery automatic
  (pull-or-compute), replacing path + fingerprint-stamp.
- Replace the hand-maintained `INPUT_FILES` fingerprint with a **principled,
  auto-computed code fingerprint**.
- Preserve provenance (`derived_from`: founder → sim_data → chassis, each with
  source sha256 + commit/dirty) and fold it into the content address.
- Keep numbers identical — **gate every change with the Phase-1 parity gate**,
  run against a natively regenerated artifact.
- As a consequence, retire the Phase-1 transitional pieces (pickle alias, legacy
  bundle, `config_defaults.pickle`, scipy pin) and make the parity gate CI-able.

**Non-goals**
- **Not** speeding up the ParCa *fit* itself. The ~60-min science is unchanged;
  the win is never re-running it needlessly and loading fast.
- **Not** changing the config *contracts* (keys/semantics processes read). That
  reorganization — biological store hierarchy, names, units — is **Phase 3**.
  Phase 2 keeps the same `get_*_config` outputs; it only changes how they are
  stored.
- **Not** changing ParCa's input contract. It keeps reading the pinned
  `ecoli-sources` raw TSVs via `KnowledgeBaseEcoli`/`SourceBundle`.

**Anti-goals**
- Shipping yet another un-versioned blob as if it were the solution.
- Re-homing the pickle into a registry without fixing format fragility.
- Re-introducing either drift failure mode (false invalidation OR silent stale
  hydration).
- Coupling Phase 2 to Phase 3's biological reorganization.

## 3. Constraints

- **Preserve the seam.** The successor must reproduce
  `LoadSimData.get_*_config()` output contracts exactly (flat config dicts,
  same keys/shapes/dtypes/units). Processes are not touched.
- **Parity-preserving.** The baseline + colony signatures must match the Phase-1
  goldens (source commit `de5147b`) bit-for-bit, or a re-baseline is
  deliberate and recorded (parity = gate, not cage).
- **ecoli-sources fixed.** Pinned raw-data bundle stays the configuration source.
- **The fit is build-time.** The 9-step DAG runs at composite build (tick
  tokens), not via `Composite.run`; Phase 2 keeps that shape.
- **Version-neutral artifact.** No pickled object graphs, no live scipy objects
  in the stored artifact.
- **No AI attribution; squash/clean history; worktree discipline** per repo
  norms.

## 4. Approaches

### A — Materialize-and-content-address  **(recommended)**
Keep the 9 fit steps untouched. Replace the *output* (step 10's dill + cPickle
dump) with a **materializer** that projects the fitted `SimulationDataEcoli`
into the same flat config payload `LoadSimData` already computes, and writes it
as a **self-describing numeric store** (arrays + scalars + units-as-data + a
typed manifest). Address that store by a content key; discover it via
pull-or-compute; validate it structurally at load. A thin new **loader** feeds
the existing `get_*_config` contracts from the store instead of from a live
object.
*Trades:* a real build (new materializer + loader + store + addressing), but
every stated goal is met and the result is Phase-3-ready.

### B — Keep the pickle, add a cache registry
Leave the dill/cPickle bundle as-is; only wrap it in a content-addressed
registry with a better fingerprint.
*Rejected:* does not kill scipy/dill fragility (constraint) and re-homes the
pickle (anti-goal). Fixes drift-discovery but not format.

### C — Rewrite the artifact straight into Phase 3's biological store now
Materialize directly into the biological hierarchy/units of Phase 3.
*Rejected:* couples Phase 2 and Phase 3, is far larger, and conflates "better
machinery, same numbers" with "reorganize the state." Phase 3 is deliberately
separate; Phase 2's store format is merely designed to *accommodate* it (§5).

**Chosen: A.**

## 5. The decided "how" (Phase 2)

### 5.1 The streamlined artifact
The artifact is the **materialized projected payload** — the union of what the
~40 `get_*_config` getters and the initial-state builder produce — stored as a
**self-describing, hierarchical numeric store**, not a pickled object. **[call]**
Contents:
- Per-config groups holding named arrays (structured/ndarray) + scalars.
- **Units carried as data** (e.g. a `units` attr per array), so no pint/Unum
  objects are serialized — the loader re-attaches units on read. This is also
  the hook Phase 3 uses to make ports unit-typed.
- `initial_state` (bulk/unique molecules) as arrays, not `initial_state.json`
  re-homed.
- A **manifest**: artifact-schema version, content key, build params, provenance
  chain, ecoli-sources identity, tool versions, build timestamp/host.

The raw `SimulationDataEcoli` is **not** the artifact. It remains a transient
intermediate during the fit. **[decision →§8]** whether to also emit an optional
raw export for the (reference-only) vEcoli consumer, or drop it with the
deferred studies.

### 5.2 Content-addressed store + pull-or-compute
- **Identity (the content key)** = hash of: the **code fingerprint** (§5.3) ⊕
  **build params** (condition/media/seed/n_seeds + strain identity:
  `new_genes`, `bundle_overrides`, `bundle_manifest`, `perturbations`) ⊕
  **ecoli-sources identity** (pinned rev + overrides) ⊕ **provenance chain**
  (`derived_from`) ⊕ **artifact-schema version**.
- **Store layout:** `<store_root>/<key>/…` with the manifest. **[call]** Default
  `store_root` is a per-user/workspace cache dir; a remote/shared store (S3 or an
  artifact registry) is left as a **seam**, not built in Phase 2.
- **Discovery:** `resolve_or_build(build_params)` computes the key, returns the
  stored artifact on a hit, else runs the fit once and stores it — generalizing
  today's `parca_prep.resolve_or_build_parca` gate. No human `--cache-dir`; the
  wrong-strain and cwd-ambiguity failure modes disappear because identity is the
  key, not a path.

### 5.3 Principled fingerprint (replaces `INPUT_FILES`)
**[call, decision granularity →§8]** The code fingerprint is **auto-computed
from the import-closure of the build+projection code path** (from the ParCa
composite entry and `LoadSimData`), hashing the bytes of exactly the modules
that contribute to the artifact — not a hand-maintained list. This busts the key
only when contributing code changes, and can never silently omit a contributing
module. Simpler coarse alternative (repo commit / package version) noted in §8.

Defense-in-depth: **structural validation at load** checks the stored artifact's
keys/shapes/dtypes/units against the current `get_*_config` contract and the
artifact-schema version. A contract change is a **deliberate schema-version
bump** (same discipline as a parity re-baseline). This catches mis-hydration
structurally, so we no longer hash-everything to approximate it.

### 5.4 The seam, unchanged
`LoadSimData.get_*_config(time_step)` keeps its signatures and outputs. Phase 2
swaps its *source*: instead of reading deep attribute paths off a live
`SimulationDataEcoli`, it reads the materialized store and re-attaches units.
Processes see no change. A compatibility path can still build `LoadSimData` from
a live object during the fit itself.

### 5.5 Parity integration + Phase-1 cleanup
- The parity gate re-runs against an artifact **freshly materialized by the new
  pipeline**; signatures must match the `de5147b` goldens (or re-baseline
  deliberately).
- Because the artifact is now cheaply + natively regenerable and
  version-neutral, Phase 2 **closes several Phase-1 follow-ons**: delete the
  transitional pickle alias (`tests/conftest.py`), drop the legacy
  `library/config_defaults.pickle`, relax the `scipy<1.17` pin, and **run the
  parity gate as a blocking CI check** (it was local-only in Phase 1 precisely
  because the bundle wasn't CI-cheap).

## 6. What this touches (sketch, for sizing — not the plan)
- New: a materializer step (replaces `step_10_write_sim_input`'s dump), the
  numeric store writer/reader, the content-addressing + fingerprint module
  (replaces the `INPUT_FILES` machinery in `cache_version.py`), structural load
  validation, the `resolve_or_build` gate (generalizes `parca_prep`).
- Changed: `LoadSimData` source; `core.save_sim_input`/`load_cache_bundle`;
  `cli/parca.py` output; `cache_version.py` (fingerprint).
- Removed (end of Phase 2): pickle alias, legacy bundle, scipy pin, source-byte
  `INPUT_FILES`.
- Untouched: the 9 fit steps' science; processes; ecoli-sources input; the
  `get_*_config` contracts.

## 7. Risks
- **Numeric equivalence of the materialized payload.** Re-attaching units and
  round-tripping arrays through a version-neutral format must reproduce the
  getters' outputs exactly. Mitigation: the parity gate + a getter-level
  equivalence check (old live-object path vs new store path) during the build.
- **Losing a numeric-affecting code change that the import-closure misses**
  (e.g. data read at runtime from an unhashed file). Mitigation: include
  ecoli-sources identity + a data-file set in the fingerprint; structural + parity
  gates as backstop.
- **The reference (vEcoli) consumer** still wants the raw pickle (§8).

## 8. Decisions for you
1. **Artifact storage format.** My lean: a **zarr** hierarchical store (groups +
   array attrs for units; partial/lazy reads; cross-version; already in the
   ecosystem). Alternatives: a directory of `.npz` + a typed JSON/YAML manifest
   (simplest), or HDF5. Which?
2. **Fingerprint granularity.** My lean: **import-closure hash** (precise,
   auto-maintained). Cheaper alternative: coarse repo-commit/package-version
   (simple, but busts on any commit or misses dev edits). Which?
3. **Raw-object export.** Keep an optional raw `SimulationDataEcoli` export for
   the vEcoli reference composite, or drop it (the reference folds out with the
   deferred studies)?
4. **Store scope.** Local content-addressed store only for Phase 2 (remote/shared
   as a later seam) — confirm, or do you want a shared/remote store in scope now?
5. **Phase-1 cleanup in scope?** Confirm Phase 2 should also delete the pickle
   alias + legacy bundle, relax the scipy pin, and promote the parity gate to a
   blocking CI check (I recommend yes).

## 9. Left to the builder
Idiomatic choices within the decided design: the exact manifest schema, the
store directory conventions, the import-closure walker's implementation, the
unit-as-data encoding, and the getter-level equivalence harness. The plan
(next step, `writing-plans`) pins task-level interfaces and tests.
