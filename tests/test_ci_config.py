from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_ci_runs_full_fast_suite_on_pinned_python():
    ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text()
    assert "uv python install 3.12.12" in ci
    assert "uv venv --python 3.12.12" in ci
    assert "actions/setup-python" not in ci  # uv provides the exact pinned patch
    assert "pytest tests" in ci


def test_parity_gate_doc_has_rules():
    doc = (ROOT / "docs" / "parity-gate.md").read_text().lower()
    assert "re-baseline" in doc
    assert "never be installed in the same interpreter" in doc
    assert "VIVA_ECOLI_SIMDATA_CACHE".lower() in doc
