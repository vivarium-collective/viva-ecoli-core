# Parameter-DB per-condition compression — design

**Status:** proposed (awaiting approval)
**Date:** 2026-12-20
**Repo:** viva-ecoli-core (private engine)
**Audit basis:** `.superpowers/.../audit-paramdb.md` (empirical basal-vs-acetate diff)

## Intent & why

The content-addressed parameter store (`viva_ecoli_core/paramdb/`) lays every
fitted parameter DB out at `<store_root>/<fit_content_key>/`. The
`fit_content_key` bakes `condition`, `fixed_media`, and `seed` into its inputs
(`fingerprint.py:_FIT_BUILD_PARAM_KEYS`), so every `(condition, fixed_media,
seed)` tuple gets its **own full ~140 MB directory**: `parameters.duckdb`
(~29 MB) + `arrays.parquet` (~22 MB) + `chassis.pkl` (85 MB) +
`initial_state.json` (~10 MB) + `meta.json`/`cache_version.json`.

Measured (basal vs acetate, all 27 getter configs, leaf-compared): **8 leaves /
~587 bytes differ — 0.0003 % of bytes.** The DB, arrays, and chassis are
condition-invariant to ~6 significant figures; only `initial_state.json` (~7 %
of bytes) genuinely varies with condition+seed. So N conditions × M seeds cost
N·M·140 MB to store ~130 MB of pure duplication each.

A condition is **not** a separate ParCa fit — one fitted `sim_data` holds every
condition; `build_cache --media-condition` just re-runs the pure getters with
`sim_data.condition` set. The compression exploits exactly this.

**Goal:** store the condition-invariant artifact (DB + arrays + chassis) **once**
per fit, and make each `(condition, seed)` a thin directory that reuses it —
saving ~130 MB per extra condition/seed — while keeping **bit-for-bit parity**
and an **unchanged provenance surface**.

## Goals / non-goals / anti-goals

**Goals**
- One shared *base* directory per fit identity; thin per-`(condition, seed)` dirs.
- Byte-identical composed output vs a full-copy build (parity gate is the proof).
- The content-key / provenance surface (`fit_content_key`, `cache_version.json`,
  `cache_fixed_media`, `assert_media_applied`) is **unchanged** — the per-condition
  directory keeps its full-key name and its `cache_version.json`; only its *bytes*
  shrink.
- Read-both: the reader still serves existing legacy full-copy dirs and the
  legacy bundle unchanged. No forced rebuild.

**Non-goals**
- Content-addressing arrays to kill the ~38 % intra-DB blob duplication
  (audit option C) — parquet already hides it on disk; separate, low-value.
- Row-level "diff to basal" across the whole 486k-row DB — unnecessary; the
  invariant fraction is ~100 % at the config level, so a tiny leaf overlay suffices.
- Changing anything on the ParCa fit / config-constructor side (`sim_data.py`
  constructor args) — that would drift the fit content and is out of scope.

**Anti-goals (would make this a failure even if it "works")**
- A composed cache whose getter output differs from a full build by even one bit
  (silent science drift). Parity is the gate; anything less is a reject.
- A provenance break: a condition's cache that no longer records which condition
  / medium it is for, or a key collision between two different conditions.
- A hand-maintained list of "the 8 condition-varying leaves" that silently rots
  when a new condition varies a 9th (the overlay-completeness trap).

## Constraints

- **Bit-for-bit parity** (numpy-2.4.6 canonical venv). The composed base+overlay
  reader output must hash-match the full-copy output. Gate:
  `tests/test_parity_gate.py tests/paramdb tests/dataonly_light tests/elongation_dataonly`.
- **Mutable-array contract:** `record_to_array` returns a writeable bytearray;
  shared base arrays must be shared **on disk**, copied into a fresh writeable
  buffer per read — never aliased in memory across conditions/processes.
- **Concurrency:** `ParamStore.store_atomic` locks per key. A base+overlay layout
  needs a lock order — **base built/validated before any overlay that points at
  it** — to avoid a thin dir referencing a half-built base.
- **Read-both:** legacy full-copy key dirs and the legacy bundle must still load.
- **`fixed_media` provenance:** per-condition dir still carries its own
  `cache_version.json` with `build_params.fixed_media` so `cache_fixed_media()`
  keeps working.

## Approaches considered

- **A — base + stored leaf overlay, hand-scoped.** Store the differing leaves per
  condition from a known list. Rejected: overlay-completeness risk (a new
  condition that varies an un-listed leaf silently drops it → wrong numbers).
- **B — base + overlay *derived by a full build-time diff* (chosen).** At build
  time (chassis already loaded) run the getters for the condition, **leaf-diff the
  whole getter output against basal**, and store *whatever differs* as a compact
  overlay. No human enumerates the leaves, so there is no completeness list to rot
  — this is the sense in which B "sidesteps overlay-completeness." Load applies the
  overlay rows over the base DB rows; no chassis reload at load time.
- **C — content-address arrays.** Independent, low value; explicitly deferred.

## The design

### Storage layout

```
<store_root>/
  <base_key>/                     # one per fit identity (condition/media neutralized)
    parameters.duckdb             # basal getter output (full)
    arrays/arrays.parquet         # full
    chassis.pkl                   # full (raw sim_data)
    meta.json                     # schema_version, base marker
  <full_content_key>/             # one per (condition, fixed_media, seed) — UNCHANGED name
    base_ref.json                 # { "base_key": "<base_key>" }  ← the pointer
    overlay.duckdb                # ONLY the (config_name,node_id) rows that differ from basal
    initial_state.json            # condition+seed specific (genuinely varies)
    cache_version.json            # build_params incl. condition/fixed_media/seed (provenance, unchanged)
    meta.json                     # schema_version, thin marker
```

- **`base_key`** = `fit_content_key(build_params)` computed with the
  condition/media (and, pending the §Precondition check, seed) keys **neutralized
  to sentinels**, so all conditions (and seeds) of one fit share one base. Added as
  a `fit_content_key(..., base_only=True)` mode or a small `base_fit_key()` wrapper
  — it reuses the exact same closure/tool/provenance components, only zeroing the
  condition/media(/seed) entries of `_extract_fit_params`.
- The **per-condition directory name stays `<full_content_key>`** — identical to
  today. Nothing that computes the key sees any change; `cache_fixed_media`,
  `resolve_media`, `assert_media_applied` are untouched.

### Build (writer)

`resolve_or_build` grows a two-phase path:
1. Resolve/build the **base** dir under `base_key` (full DB + arrays + chassis),
   atomically, first — reusing today's build for the basal getter output.
2. For the requested `(condition, seed)`: run the getters for the condition
   (chassis in hand), **leaf-diff every config's output against the base**, and
   write `overlay.duckdb` (differing rows only) + `initial_state.json` +
   `cache_version.json` + `base_ref.json` into the `<full_content_key>` dir,
   atomically, after the base is validated present.

The overlay-diff walks the *same* generic typed node tree the base DB stores
(`schema.py` `params(config_name, node_id, …)`), so a differing leaf anywhere —
listed or not — is captured. A config with zero differing leaves contributes zero
overlay rows.

### Load (reader, read-both)

`open_and_validate` / `ParamDBReader` gain a thin-dir path:
- **Thin dir** (has `base_ref.json`): open the base dir's `parameters.duckdb` +
  `arrays.parquet` + `chassis.pkl`; apply `overlay.duckdb` rows as an overlay —
  a `(config_name, node_id)` present in the overlay wins over the base row.
  `get_config(name)` returns base rows patched by overlay rows; arrays resolve
  from the base parquet (copied into a fresh writeable buffer per read).
- **Legacy full-copy dir** (no `base_ref.json`, has `parameters.duckdb`): served
  exactly as today. The legacy bundle path is unchanged.

`is_hit(full_key)` must treat a thin dir as a hit: present `base_ref.json` + a
resolvable base counts, not only `parameters.duckdb`.

### Why parity holds

The composed reader returns, for every `(config, leaf)`: the base (basal) value
unless the condition's build-time diff found it differs, in which case the
overlay's value — which is exactly the condition's getter output. That is
byte-identical to what a full-copy build stored for the condition. `initial_state`
is stored verbatim per condition. So the reader's output is bit-identical; the
parity gate proves it on basal and on any condition built both ways.

## Precondition the build resolves FIRST (empirical, not a judgment call)

The audit measured condition-invariance (basal vs acetate: 8 leaves). It did **not**
measure **seed-invariance** of the DB/arrays/chassis. The local heavy duplication
is across *seeds* (`cond_basal_seed00..07`), so whether the base may neutralize
`seed` decides most of the payoff:

- **Task 1 of the build** builds basal at two seeds and asserts whether
  `parameters.duckdb` + `arrays.parquet` + `chassis.pkl` are byte-identical across
  seed (expected yes — the ParCa fit is seed-independent; seed drives only
  `initial_state`).
- **If seed-invariant:** `base_key` neutralizes `{condition, fixed_media, seed}` →
  one base shared across all conditions *and* seeds (max payoff).
- **If not:** `base_key` neutralizes `{condition, fixed_media}` only → base shared
  across conditions within a seed; seed stays a full base. Compression still holds
  across conditions; we document the narrower scope.

This is a fact to measure, not a decision to make — the layout above is the same
either way; only the set of neutralized keys changes.

## What's left to the builder

- Exact `overlay.duckdb` schema (reuse `schema.py` `params` table verbatim, or a
  2-column `(config_name, node_id) → row` delta) and the overlay-apply query.
- `base_ref.json` resolution + a typed error when a thin dir's base is missing
  (parallel to `ParamDBStale`).
- The `base_fit_key()` / `base_only=True` wiring in `fingerprint.py`.
- Lock ordering in `store_atomic` for the base-before-overlay invariant.
- Tests: seed-invariance probe (Task 1); overlay round-trips a condition
  bit-identically; thin-dir reader parity; legacy full-copy still loads; a
  condition that differs in a *non-basal-listed* leaf is still captured.
- A one-time migrator is **out of scope** for v1 (read-both means old dirs keep
  working); note it as a follow-up.
  STATUS: deferred follow-up (not started); legacy full dirs remain readable.
```