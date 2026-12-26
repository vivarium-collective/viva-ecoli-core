"""I3.1: the ParCa fit persists NO raw ``parca_state.pkl`` (the param DB is the
sole artifact). ``_run_fit`` runs the fit and returns the live state dict; it must
not write ``parca_state.pkl`` or ``parca_state.provenance.json`` beside it.

The heavy fit internals (SourceBundle / KnowledgeBaseEcoli / build_parca_composite)
are stubbed so ``_run_fit``'s real OUTPUT tail runs cheaply — that tail is exactly
what this increment changes.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from viva_ecoli_core.cli import parca


def _fake_args(**over):
    base = dict(
        mode="fast", cpus=1, resume_from_step=1, resume_pickle=None,
        no_operons=False, new_genes="off", bundle_overrides=(),
        bundle_manifest_path=None, rnaseq_source="reference",
        rnaseq_cross_fill=True, allow_partial_fit=False,
    )
    base.update(over)
    return SimpleNamespace(**base)


@pytest.fixture
def _stub_fit(monkeypatch):
    """Stub the expensive fit so ``_run_fit`` reaches its output tail cheaply."""
    import viva_ecoli_core.processes.parca.reconstruction.ecoli.sources as sources
    import viva_ecoli_core.processes.parca.reconstruction.ecoli.knowledge_base_raw as kb
    import viva_ecoli_core.processes.parca.composite as composite
    import viva_ecoli_core.processes.parca.steps as steps

    monkeypatch.setattr(sources, "SourceBundle", lambda *a, **k: object())
    monkeypatch.setattr(kb, "KnowledgeBaseEcoli", lambda *a, **k: object())
    # No step classes -> the per-step checkpoint-wrapping loop is a no-op.
    monkeypatch.setattr(steps, "ALL_STEP_CLASSES", {})
    fake_state_tree = {
        "sim_data_root": SimpleNamespace(),
        "expected_dry_mass_increase_dict": {"minimal_000000": 150.0},
        "tick_0": "dropped", "_private": "dropped", "global_time": "dropped",
    }
    monkeypatch.setattr(
        composite, "build_parca_composite",
        lambda *a, **k: SimpleNamespace(state=fake_state_tree))
    return fake_state_tree


def test_run_fit_writes_no_raw_pickle(tmp_path, _stub_fit):
    outdir = tmp_path / "out"
    cache_dir = tmp_path / "cache"
    outdir.mkdir()
    cache_dir.mkdir()

    state = parca._run_fit(_fake_args(), str(outdir), str(cache_dir))

    assert not (outdir / "parca_state.pkl").exists(), \
        "the fit must not persist a raw parca_state.pkl (DB is the sole artifact)"
    assert not (outdir / "parca_state.provenance.json").exists(), \
        "the raw-pickle provenance sidecar must not be written"
    # The live state dict is still returned for main() to hydrate + materialize.
    assert "sim_data_root" in state
    assert "tick_0" not in state and "_private" not in state
