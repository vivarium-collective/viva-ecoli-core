# Model manifest — the baseline model written out

**Date:** 2026-12-25 · **Builds on:** the declarative rate-law model files (TCS +
equilibrium, PR #18).

## Why

The governing goal is to "write the full model out in a model file" that is
readable, provenance-explicit, and eventually compilable by a different engine.
The per-process rate-law files (`models/tcs.yaml`, `models/equilibrium.yaml`) are
the **leaves** of that — they state two processes' mathematics. The **trunk** was
missing: nowhere was the *whole* baseline model written out as a single declarative
inventory tying every process to the ParCa output that parameterizes it.

## What this adds

`models/ecoli_baseline.manifest.yaml` — a generated, validated manifest listing
every param-DB config (the ParCa → param DB → sim surface), each tied to:

- `param_db_config` — the materialize key (what ParCa writes, what the sim reads).
- `builder` — the `get_*_config` method that produces it (the provenance function).
- `model_file` — the declarative rate-law file, for the processes that have one
  (TCS, equilibrium); `null` otherwise.

## Faithful by construction

The manifest is **generated**, never hand-maintained:

- The process list is exactly `core._CACHE_CONFIG_NAMES` — the same list
  `materialize_param_db` iterates — in that order.
- The config → builder mapping is read straight from
  `LoadSimData.get_config_by_name`'s dispatch dict by parsing its source (AST),
  so it tracks the code automatically and needs no sim_data bundle.

`tests/declarative/test_model_manifest.py` validates, bundle-free, that the
committed YAML equals the generator's output, that the config set equals the
materialize surface exactly (drift guard), that every builder resolves to a real
`LoadSimData` method, and that the declarative model files exist. A code change
that moves the surface fails CI until the manifest is regenerated.

## Scope / follow-ups

This first increment is the **provenance inventory** — export-first, the same
playbook as the rate-law files (prove faithfulness before authority). Deliberately
out of scope, as later increments:

- **Topology / wiring** — the execution layering (`BASE_EXECUTION_LAYERS`) and
  per-process port→store topology, so the manifest describes the composite's
  structure, not just its parts.
- **Compile target** — inverting control so the composite is built *from* the
  manifest, the step that makes it engine-portable.
