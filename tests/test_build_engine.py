import viva_ecoli_core as vec


def test_build_baseline_and_colony(legacy_cache_dir, legacy_bundle_verify_bypass):
    # Skips (conftest) unless VIVA_ECOLI_SIMDATA_CACHE points at a legacy bundle.
    for name in ("ecoli_baseline", "ecoli_colony", "ecoli_population"):
        doc = vec.build_composite(name, cache_dir=str(legacy_cache_dir))
        assert doc, name
