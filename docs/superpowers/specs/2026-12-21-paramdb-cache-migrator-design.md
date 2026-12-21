# Param-DB cache migrator — design

**Date:** 2026-12-21 · **Status:** proposed, awaiting approval · **Branch:** `paramdb-migrate` (off main `71d05e0`)

## Intent / why

The per-condition compression (PR #13) shrinks caches built **from now on**. Existing
content-addressed caches — one full ~140 MB dir per `(condition, seed)` — stay full
until rebuilt. A one-time migrator converts them to the new base + thin layout **in
place**, realizing the saving (~130 MB per extra condition/seed) without a rebuild,
and making future builds reuse the same shared base.

## Goals

- Convert existing full-copy dirs in a store root to `base_fit_key` base + thin
  `<fit_content_key>` overlay, **bit-identical** on recompose (gated).
- **Idempotent** (skip already-thin dirs and base dirs) and **resumable** (safe to
  re-run after an interruption; no half-states that read as valid).
- Future builds in the same environment **reuse** the migrated base (no second base).
- `--dry-run` first: report what would convert and the projected saving, change nothing.

## Non-goals / anti-goals

- Not compressing `initial_state.json` (separate follow-up; it stays per-dir verbatim).
- Not touching the content-key / provenance surface — each thin dir **keeps its exact
  `<fit_content_key>` name**. The migrator never renames or recomputes a fit key.
- Not a cross-machine sync. Operates on one local store root per invocation.

## Approach (chosen)

Reuse the shipped writer. `split_to_base_overlay(staging_dir, store_root, base_key,
fit_key, overlay_dir)` already: lands/validates the neutral base, computes the overlay,
and **round-trip-verifies composed == original** (`OverlayRoundTripError` /
`BaseArtifactMismatch`) before the overlay is accepted. The migrator orchestrates it
over existing dirs with a crash-safe swap.

Per store root, for each immediate child dir `C`:

1. **Classify** (filesystem, no build): migrate `C` iff it has `parameters.duckdb` **and**
   `initial_state.json` **and** no `base_ref.json`. Skip base dirs (no `initial_state.json`),
   already-thin dirs (`base_ref.json` present), and non-param dirs.
2. **Key:** `build_params = json(meta.json)["build"]`; `base_key =
   base_fit_key(build_params, neutralize_seed=NEUTRALIZE_SEED)` — defaults resolve
   `tool_versions`/`sources_identity` from the **current** environment, so the base
   matches what a future build here produces. A key collision with a differing
   invariant artifact raises `BaseArtifactMismatch` (loud, never silent overwrite).
3. **Split to a temp thin dir:** `overlay_dir = <store_root>/.migrate-tmp/<fit_key>/`.
   `split_to_base_overlay(C, store_root, base_key, fit_key, overlay_dir=tmp)`. This
   lands the shared base (once per base_key) and writes + **verifies** the thin dir.
   If verification raises, leave `C` untouched and record a failure; do not proceed.
4. **Crash-safe swap** (only after step 3 verified): `rename(C → C.migrating)`,
   `rename(tmp → C)`, `rmtree(C.migrating)`. Recovery on restart: a leftover
   `C.migrating` with a valid `C` → delete the backup; a `C.migrating` but no/invalid
   `C` → restore from backup. `.migrate-tmp` leftovers are discarded.

Savings: `C` loses `parameters.duckdb` (~28 MB) + `arrays/` (~21 MB) + `chassis.pkl`
(~81 MB) ≈ 130 MB, keeping `initial_state.json` + a small `overlay.duckdb` + refs. The
base holds one shared copy of the 130 MB.

### Alternatives considered

- **Write to a new store, then swap the root.** Safer (originals untouched until the
  end) but needs ~2× transient disk and a separate cutover. Rejected: the in-place
  swap already keeps each original until its replacement is verified on disk, giving
  the same safety per-dir at 1× disk.
- **Decompress-nothing, just gzip each full dir.** No base sharing; far smaller win.
  Rejected — misses the whole point.

## Safety (destructive on real, irreplaceable caches)

- **`--dry-run` is the default stance in the plan:** the first thing built and tested;
  a real run is an explicit flag. Dry-run prints per-dir classification + projected
  bytes freed, writes nothing.
- No original heavy file is removed until its thin replacement **and** the shared base
  exist and verified on disk (step 3 gate, step 4 ordering).
- Fail-closed per dir: any error on `C` leaves `C` intact and moves on; a summary lists
  successes, skips, and failures with reasons. Exit non-zero if any dir failed.
- `--keep-backup` leaves each `C.migrating` in place (no `rmtree`) for a paranoid first
  run; default removes it after the swap.

## Interfaces / deliverables

- New: `viva_ecoli_core/paramdb/migrate.py` — `migrate_store(store_root, *, dry_run,
  keep_backup) -> MigrationReport`, plus `classify_dir`, `recover_interrupted`.
- CLI: `python -m viva_ecoli_core.paramdb.migrate <store_root> [--dry-run]
  [--keep-backup] [--verbose]`.
- Tests: classify (all four dir kinds); end-to-end migrate a synthetic 2-condition
  store → both thin, one shared base, recompose bit-identical, bytes freed; idempotent
  re-run is a no-op; interrupted-swap recovery (both directions); dry-run changes
  nothing; collision on a tampered base raises. Real-data smoke on an existing laptop
  store behind an env guard.

## Review focus

- Recompose bit-identity after swap (cached configs + initial_state) — the whole point.
- Idempotent re-run and interrupted-swap recovery leave exactly one valid state.
- Classifier never mis-handles a base dir as migratable (would double-neutralize) nor a
  thin dir (would read `meta` build of a thin dir).
- `base_key` recomputation matches a live build in the same env (future reuse).
