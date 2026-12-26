"""I3 fix: SimInputWriteStep must thread ``perturbations`` into the param-DB
materialize call, not just the dill bundle. The DB is now the authoritative
artifact, so a perturbed step build whose materialize call drops perturbations
would write a perturbed dill but a WILD-TYPE DB — a silent divergence.
"""
from __future__ import annotations

import viva_ecoli_core.core as core
import viva_ecoli_core.paramdb.materialize as materialize_mod
from viva_ecoli_core.processes.parca.steps.step_10_write_sim_input import (
    SimInputWriteStep,
)


def test_step10_threads_perturbations_into_materialize(monkeypatch, tmp_path):
    captured = {}

    monkeypatch.setattr(core, "save_sim_input", lambda *a, **k: None)

    def fake_materialize(sim_data_obj, out_dir, *, build_params, perturbations=None):
        captured["perturbations"] = perturbations
        return out_dir

    monkeypatch.setattr(materialize_mod, "materialize_param_db", fake_materialize)

    # Bypass Step.__init__ (needs a core); drive update() against a config
    # carrying both paramdb_dir and a perturbation.
    step = SimInputWriteStep.__new__(SimInputWriteStep)
    step.config = {
        "cache_dir": str(tmp_path / "cache"),
        "paramdb_dir": str(tmp_path / "db"),
        "seed": 0,
        "perturbations": {"EG10001_RNA[c]": 0.5},
    }
    step.update({"sim_data_root": object()})

    assert captured["perturbations"] == {"EG10001_RNA[c]": 0.5}, \
        "step_10 must pass perturbations into materialize_param_db (DB is authoritative)"
