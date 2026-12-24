import viva_ecoli_core as vec


def test_build_baseline_and_colony(legacy_cache_dir, legacy_bundle_verify_bypass):
    # Skips (conftest) unless VIVA_ECOLI_SIMDATA_CACHE points at a legacy bundle.
    for name in ("ecoli_baseline", "ecoli_colony"):
        doc = vec.build_composite(name, cache_dir=str(legacy_cache_dir))
        assert doc, name


def test_build_baseline_population_mode(legacy_cache_dir, legacy_bundle_verify_bypass):
    # ecoli_population folded into ecoli_baseline as mode="population"
    # (fold 2026-12-19). Full build is gated on a legacy bundle like the above.
    c = vec.build_composite(
        "ecoli_baseline", mode="population", cache_dir=str(legacy_cache_dir))
    assert "population" in c.state
