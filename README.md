# viva-ecoli-core

The pure whole-cell *E. coli* simulator **engine**, built on
[process-bigraph](https://github.com/vivarium-collective/process-bigraph) and
[bigraph-schema](https://github.com/vivarium-collective/bigraph-schema).

`viva-ecoli-core` is a partitioned whole-cell model of *Escherichia coli*
expressed as a process-bigraph **Composite**: a ParCa-reconstructed parameter
set drives the coupled submodels — metabolism (FBA), transcription, translation,
complexation, replication, the two-component and equilibrium systems, and more —
wired together through a typed bigraph and advanced one tick at a time. Cells
grow, divide, and interact in a shared spatial environment, so the same engine
runs a single cell, a lineage across generations, or a whole colony in a
microfluidic device.

## This repo is the engine — the research lives next door

This repository is the **simulation code**. The science built on it — the
investigations, studies, acceptance tests, findings, and figures — lives in the
companion repository
**[`viva-ecoli-studies`](https://github.com/vivarium-collective/viva-ecoli-studies)**
and is published as a browsable, no-server dashboard on VivaWorkbench:

### → **https://viva-ecoli-studies.vivaworkbench.org**

|                         | [`viva-ecoli-core`](https://github.com/vivarium-collective/viva-ecoli-core) (this repo) | [`viva-ecoli-studies`](https://github.com/vivarium-collective/viva-ecoli-studies) |
| ----------------------- | --------------------------------------------------------------- | --------------------------------------------------------------- |
| **Holds**               | the engine: composites, processes, ParCa, colony/division       | the research: `study.yaml` / `investigation.yaml`, figures, provenance |
| **Answers**             | *how* the cell is simulated                                     | *what we asked* and *what we found*                             |
| **Import surface**      | `viva_ecoli_core.composites.*`, `.colony`, `.bridge`, `.processes.*` | cites the engine's composites by dotted path; pins it as the optional `engine` extra |
| **Published as**        | a Python package + CLIs                                         | the VivaWorkbench dashboard above                              |

The studies dashboard renders from committed assets, so **anyone can read every
investigation, study, and figure without this engine**. Re-running a study
(executing the composites) is what needs `viva-ecoli-core` installed.

## What's inside

```
viva_ecoli_core/
  composites/     # the whole-cell Composites (ecoli_baseline, ecoli_colony, …) + store groups
  processes/      # the submodel Processes — metabolism, transcription, translation,
                  #   replication, equilibrium, two_component_system, … + parca/
  steps/          # per-tick Steps, including division
  colony.py       # colony-scale growth in a shared environment
  bridge.py       # the EcoliWCM ↔ colony bridge (per-cell sub-composites, carry/division)
  workflow/       # lineage / multi-generation orchestration
  library/        # division, store-group layout, sweep I/O, shared helpers
  structural/     # optional 3D structural packing (opt-in extra)
  paramdb/        # the reconstructed parameter database + workbench viewer plugin
  cli/            # the parca / colony command-line entry points
```

A cell is a **biological-layout** Composite (stores nested as
`cell/molecules`, `cell/unique_molecules`, `environment/…`); the colony builds a
flat sub-cell per agent and carries divided state across division. The layout and
the division path are covered by the engine's own tests.

## Install

Requires **Python 3.12.12** and [`uv`](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/vivarium-collective/viva-ecoli-core.git
cd viva-ecoli-core
uv sync                 # core engine
uv sync --extra ray     # + parallel multiseed runs (one worker per seed)
uv sync --extra perf    # + numba JIT for the hot polymerization kernels
uv sync --extra structural   # + 3D structural packing
```

The engine pins several packages from the
[vivarium-collective](https://github.com/vivarium-collective) ecosystem via git
(see `[tool.uv.sources]` in `pyproject.toml`); `uv sync` resolves them. The
ParCa reconstruction ships its override files in-tree and loads the bulk
knowledge base from the separate `ecoli-sources` bundle (see
`models/parca/` and `viva_ecoli_core/processes/parca/`).

## Quickstart

```bash
# 1. Build / refresh the ParCa parameter reconstruction (cached under out/cache).
uv run viva-ecoli-core-parca

# 2. Run a colony.
uv run viva-ecoli-core-colony --help
```

Or drive the engine from Python — build a colony Composite and step it:

```python
from viva_ecoli_core.colony import make_colony

colony = make_colony(n_cells=1, env_size=30.0, cache_dir="out/cache", seed=0)
colony.run(10.0)          # advance 10 simulated seconds
state = colony.state      # cells, environment, fields — inspectable each tick
```

(For a single cell, `viva_ecoli_core.composites.ecoli_baseline.baseline(...)`
returns the whole-cell composite **document** to hand to a
`process_bigraph.Composite`.)

See [`viva-ecoli-studies`](https://github.com/vivarium-collective/viva-ecoli-studies)
for the runner scripts and study configurations that exercise the engine at
scale (N-cell colonies, multi-generation lineages, perturbation sweeps).

## Provenance

`viva-ecoli-core` is the extracted, process-bigraph-native engine descended from
the `v2ecoli` partitioned whole-cell model (itself a reimplementation of the
Covert-lab *E. coli* whole-cell model on the Vivarium / process-bigraph stack).
The extraction is held to a **bit-for-bit parity gate** against the original
trajectory (`tests/goldens/`), which is why the numpy / scipy pins in
`pyproject.toml` are exact — the stochastic trajectory is sensitive to them.

## License

[Apache-2.0](LICENSE).

---

Part of the [Vivarium Collective](https://github.com/vivarium-collective) —
composable, multiscale simulation on process-bigraph.
