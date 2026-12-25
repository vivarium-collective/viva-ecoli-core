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

## Scope / follow-ups

- **Complete the 5 contracts** so every process's contract covers its wiring.
- **Build-from-manifest** — a composite builder that consumes the compiled plan to
  instantiate + wire the modules, validated against the imperative `ecoli_baseline`
  builder; the step that makes the manifest the authoritative composite source and,
  ultimately, engine-portable.
