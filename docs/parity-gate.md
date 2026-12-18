# Parity gate

The parity gate checks that this engine reproduces the frozen golden trajectories
captured from the reference engine. In Phase 1 it is a local / pre-merge gate, not a GitHub
blocking check: the ParCa sim_data bundle is not available on a stock runner.
GitHub CI runs the fast suite (`pytest tests`); bundle-dependent tests skip with a
reason when `VIVA_ECOLI_SIMDATA_CACHE` is unset. Phase 2 will make the bundle
regenerable natively so the gate can run in CI.

## Run it locally

```bash
source .venv/bin/activate
VIVA_ECOLI_SIMDATA_CACHE=/path/to/out/cache pytest tests/test_parity_gate.py
```

`/path/to/out/cache` is a directory containing `simData.cPickle` (a pre-built
ParCa bundle). Run the full suite the same way with `pytest tests`.

## Golden provenance

The goldens in `tests/goldens` were captured from the reference engine at commit `de5147b` at
scipy 1.16.3 and numpy 2.4.6. Baseline ran 60 s, colony ran 20 s, chunk size 10.
The goldens are bit-sensitive to the numpy version (numpy 2.5 changes the
stochastic trajectory), which is why `pyproject.toml` caps numpy below 2.5 and
scipy below 1.17.

## Re-baseline rule

The committed golden changes only through a deliberate, explained commit. A
parity failure is a regression until proven otherwise. If a change legitimately
alters the trajectory, regenerate the golden in its own commit and state in the
message what changed and why. Never refresh a golden just to make the gate pass.

## No co-install rule

The reference engine and `viva_ecoli_core` must never be installed in the same interpreter.
Use a separate virtualenv for each. Sharing one interpreter makes the comparison
meaningless and can shadow modules.
