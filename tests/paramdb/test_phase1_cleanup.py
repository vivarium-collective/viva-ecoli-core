"""Phase-1 cleanup dispositions (Task 7).

Task 7 proposed two Phase-1 removals. BOTH are deferred with proof, and this
file ENCODES those dispositions as guards so a future removal fails loudly with
the reason rather than silently changing behavior:

  1. ``viva_ecoli_core/library/config_defaults.pickle`` — RETAINED. It is live,
     not legacy: ``ecoli_step._build_parameters`` merges its per-class default
     dicts into every ``EcoliStep``/process ``parameters`` at construction.
     Deleting it makes ``_get_config_defaults()`` return ``{}``, dropping those
     defaults and changing the built composite — so it is NOT deleted.

  2. the ``v2ecoli`` -> ``viva_ecoli_core`` import alias in ``tests/conftest.py``
     — RETAINED as the last transitional shim. The paramdb/parity tests source
     their reference ``SimulationDataEcoli`` from the legacy ``v2ecoli``-pickled
     bundle, which needs the alias to unpickle. No committed native-chassis
     fixture exists yet; full removal awaits one (Phase 3).
"""
from pathlib import Path

PKG = Path(__file__).resolve().parents[2] / "viva_ecoli_core"


def test_config_defaults_pickle_retained_because_live():
    """RETAINED: config_defaults.pickle is a live dependency of ecoli_step."""
    pickle_path = PKG / "library" / "config_defaults.pickle"
    assert pickle_path.exists(), (
        "config_defaults.pickle was removed, but ecoli_step._build_parameters "
        "still consumes it on every step build — removing it drops the vEcoli "
        "per-class parameter defaults and changes the composite. Do NOT delete.")

    from viva_ecoli_core.library.ecoli_step import _get_config_defaults

    defaults = _get_config_defaults()
    assert isinstance(defaults, dict) and defaults, "defaults unexpectedly empty"
    # A couple of load-bearing entries that feed the online sim.
    assert defaults.get("Metabolism"), "Metabolism defaults missing"
    assert defaults.get("PolypeptideElongation"), "PolypeptideElongation defaults missing"


def test_v2ecoli_alias_still_required_for_legacy_bundle():
    """RETAINED: the legacy reference bundle unpickles only via the alias.

    conftest installs the ``v2ecoli`` -> ``viva_ecoli_core`` alias when the real
    package is absent (it is here). Prove the shim is active and still needed:
    the legacy ``SimulationDataEcoli`` pickle names ``v2ecoli.*`` modules, so
    ``import v2ecoli`` must resolve (to this package) for the bundle to load.
    When a native-chassis fixture lands (Phase 3), this requirement — and the
    alias — go away.
    """
    import importlib

    mod = importlib.import_module("v2ecoli")
    # Aliased to this package, not a separately-installed legacy package.
    assert getattr(mod, "__name__", "").startswith("viva_ecoli_core") or (
        Path(getattr(mod, "__file__", "")).parent == PKG), (
        "v2ecoli no longer aliases viva_ecoli_core — if a native-chassis fixture "
        "now exists, remove the alias AND this test; otherwise the legacy "
        "reference bundle can no longer be unpickled.")


def test_verify_cache_version_rejects_param_db_dir(tmp_path):
    """A parameter-DB dir reaching the legacy validator fails loudly and clearly."""
    import pytest
    from viva_ecoli_core.library.cache_version import verify_cache_version

    (tmp_path / "parameters.duckdb").write_bytes(b"")
    with pytest.raises(ValueError, match="parameter-DB.*load_cache_bundle"):
        verify_cache_version(str(tmp_path))
