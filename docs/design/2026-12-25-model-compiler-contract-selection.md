# Model compiler — contract-based module selection

**Date:** 2026-12-25 · **Builds on:** the model manifest (topology + provenance).

## The step: manifest → executable modules

`model_compiler.compile_from_manifest()` reads the manifest and, for each process,
resolves it to the simulation module (a process-bigraph `Process`/`Step`) that
executes it, emitting a **connect-ready plan**: `{param_db_config, kind, address,
topology, contract_appropriate, candidates, notes}` per entry, in materialize order.
That is the seam a composite builder consumes to select-and-connect modules from the
declarative definition.

## Using process contracts to decide appropriateness

"Which processes are appropriate to implement this model definition?" is answered
from each candidate module's **`ProcessContract`**:

- **Ports** — the contract must declare every port the model wires
  (`topology` ports ⊆ contract `inputs ∪ outputs`), so it accounts for every
  connection the composite makes.
- **Rate law** — a *declarative* definition (one with a `model_file`) is a compiled
  symbolic rate law over a stoichiometry; only a module whose contract declares a
  rate function (`rates_fn` + `rates_jac_fn`) and a stoichiometry key can execute it.

`appropriate_modules(entry)` scans the registered implementations and returns those
whose contract satisfies the definition. Today each process has one primary
implementation, so selection *validates* that the wired module is appropriate; the
same mechanism is where an alternative solver — or another engine's module — would
compete to implement the same declarative definition. The declarative rate-law check
is discriminating: `Equilibrium` qualifies for the equilibrium definition; `Metabolism`
(FBA, same bulk/listeners ports, no rate-law surface) does not.

## What it found: 5 contract-coverage gaps

Running the contract check over the 15 model-dynamics processes surfaced **5 whose
`ProcessContract` omits a port the composite actually wires** — the validation
working as intended:

| process | module | omitted port(s) |
|---|---|---|
| ecoli-rna-degradation | RnaDegradation | `active_ribosome` |
| ecoli-transcript-elongation | TranscriptElongation | `timestep` |
| ecoli-polypeptide-elongation | BasePolypeptideElongation | `boundary` |
| ecoli-chromosome-structure | ChromosomeStructure | `chromosomal_segments`, `oriCs` |
| ecoli-metabolism | Metabolism | `imposed_flux_bounds` |

The other 10 (including both declarative processes, TCS + equilibrium) have complete
contracts. `contract_coverage_gaps()` reports the list. These are small completeness
fixes to each process's contract (declare the missing port) — a tracked follow-up
that moves the contracts closer to the true method definitions.

## Done: the 5 contracts completed

All five gaps are filled — each process's `ProcessContract` now declares every port
it wires, with a description grounded in the process's `inputs()`/`outputs()` and
usage. `contract_coverage_gaps()` is empty; the test asserts every process contract
covers its wiring. A registry-resolution fix (`impl_class_map` prefers the
most-derived class on a name collision) also corrected the one collision, so
`ecoli-polypeptide-elongation` resolves to the concrete `SteadyStatePolypeptideElongation`
the composite actually wires.

## Done: build-from-manifest (pbg definition)

`model_builder.build_pbg_definition(manifest, loader=None)` compiles the manifest into
a **process-bigraph composite definition** — for each model-dynamics process a node:

```yaml
ecoli-equilibrium:
  _type: step
  address: local:Equilibrium        # the executable module
  wiring: {bulk: [bulk], listeners: [listeners], timestep: [timestep], ...}  # topology
  config: <get_config_by_name>      # ParCa-materialized params, when a loader is given
  contract_appropriate: true
```

This is the "select & connect to executable modules" step and the "compiled to the
process-bigraph definition with specific modules" deliverable: it writes the model's
module selection + connections out as a pbg definition, faithful to each
implementation module's own topology, and **cross-checked against the imperative
builder** — the processes `ecoli_baseline` registers in `PARTITIONED_PROCESSES`
compile to the same classes. Config is filled from the same param-DB provenance the
manifest records (bundle-gated test).

## Done: the execution graph — the manifest is now a complete composite description

`model_manifest.generate_execution()` captures the full runtime graph from the
composite's own `build_execution_layers(DEFAULT_FEATURES)` as `manifest["execution"]`:
the ordered 45-node list (15 processes, 3+3 requester/evolver partitioning splits,
2 allocators, 11 unique-update flushes, 7 listeners, 4 control nodes), each node
carrying its `role`, the `param_db_config` it draws from (null for scaffolding), and
its runtime `address` resolved from the imperative builder's own
`ecoli_baseline._step_registry()` — the ground-truth `step_id -> class` table the
composite instantiates.

Validated (bundle-free) against the imperative builder at every level:

- **Order** — the execution node list is exactly `FLOW_ORDER`.
- **Configs** — every node that names a `param_db_config` names a real
  `core._CACHE_CONFIG_NAMES` entry; scaffolding carries null.
- **Module selection** — every executable node resolves to the module
  `_step_registry()` instantiates, and the standalone-process addresses the
  execution graph takes from `_step_registry()` agree with the addresses the
  independent process-inventory scan produced. (Two nodes — `counts_deriver`,
  `ppgpp-initiation` — build via special/feature paths outside the registry;
  recorded as such.)

So the manifest now describes the **complete** composite: process set + configs +
topology + the full execution graph, every part cross-checked against the exact
composite `ecoli_baseline` builds and runs.

## Parity: by construction, not by a parallel runner

The manifest is a complete, faithful description of the exact composite
`ecoli_baseline` builds — same modules (via `_step_registry`), same order (via
`FLOW_ORDER`), same configs (via `get_config_by_name`), same topology (via each
class's `.topology`). `tests/paramdb/test_native_db_parity.py` builds and runs that
composite and confirms bit-for-bit golden-signature parity. So a build driven by
the manifest is parity-equivalent **by construction**.

A standalone manifest *runner* would reimplement `_build_batch_document`'s 55-node
assembly (partitioning wrappers, allocators, unique-update flushes, emitter / clock
/ division) — no added assurance over the identity the validations already prove,
and real divergence risk. Not built, by design.

## Scope / follow-ups

- **Capstone identity test** (opt-in, heavy): regenerate the param-DB bundle from
  this tree (~2.7 min ParCa — the live bundle's stored fingerprint predates the
  declarative files, so `build_composite` fails loud here), then a bundle-gated test
  that builds the real `ecoli_baseline` composite and asserts its node set + order
  match the manifest node-for-node. Turns "parity by construction" into a passing
  end-to-end assertion in CI.
- **Engine portability** — emit the pbg definition + execution graph for a second
  backend once a non-reference engine target exists.
