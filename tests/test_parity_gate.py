"""Self-referential parity gate: extracted engine must reproduce viva_ecoli_core's frozen numbers."""
from pathlib import Path

import pytest

from viva_ecoli_core._compare.parity import build_check, check_parity, load_golden

GOLD = Path(__file__).parent / "goldens"
BASELINE = GOLD / "ecoli_baseline.signature.json"
COLONY = GOLD / "ecoli_colony.signature.json"


def _meta_args(path):
    _, meta = load_golden(path)
    return {"seconds": meta["seconds"], "chunk": meta["chunk"]}


def test_baseline_matches_golden(legacy_cache_dir, legacy_bundle_verify_bypass):
    check_parity("ecoli_baseline", BASELINE, cache_dir=legacy_cache_dir, **_meta_args(BASELINE))


def test_colony_matches_golden(legacy_cache_dir, legacy_bundle_verify_bypass, monkeypatch):
    # the colony document names the cache dir; trust it (test-scoped)
    monkeypatch.setenv("VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES", "1")
    check_parity("ecoli_colony", COLONY, cache_dir=legacy_cache_dir, **_meta_args(COLONY))


def test_build_check_baseline(legacy_cache_dir, legacy_bundle_verify_bypass):
    build_check("ecoli_baseline", legacy_cache_dir)  # real emitter; raises on resolve failure


def test_missing_parca_bundle_errors_clearly(tmp_path):
    with pytest.raises(RuntimeError, match="ParCa bundle"):
        check_parity("ecoli_baseline", BASELINE, seconds=1, bundle_path=tmp_path / "nope")
    with pytest.raises(RuntimeError, match="ParCa bundle"):
        check_parity("ecoli_baseline", BASELINE, seconds=1, cache_dir=tmp_path / "nope")
