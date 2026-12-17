def test_package_imports():
    import viva_ecoli_core

    assert viva_ecoli_core.__all__ == ["build_composite", "build_core", "register_types"]
