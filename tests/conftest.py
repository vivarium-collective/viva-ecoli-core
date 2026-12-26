"""Test-only shim: let pre-built sim_data bundles load without the legacy upstream package.

Some pre-built ``sim_data_cache.dill`` / ``simData.cPickle`` bundles were pickled under an
older top-level module name (the functional string below matches the pickled module path).
This package does not co-install that package, so we alias that old name to
``viva_ecoli_core`` at import time. Only the parity/paramdb tests that SOURCE their reference
``SimulationDataEcoli`` from such a legacy bundle need it; everything else loads from native
``viva_ecoli_core`` module paths. Removable once a native-chassis fixture is committed.
See ``tests/paramdb/test_phase1_cleanup.py``.
"""
# The legacy-name unpickle alias now lives in an importable runtime helper so
# the differ CLI and other plain-python consumers get it too; install it here at
# collection time (idempotent) exactly as before.
from viva_ecoli_core._compare.legacy_sim_data_alias import install_v2ecoli_alias  # noqa: E402

install_v2ecoli_alias()


# --- legacy reference bundle (Phase-1 seam) --------------------------------
import os  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402

SIMDATA_CACHE_ENV = "VIVA_ECOLI_SIMDATA_CACHE"


@pytest.fixture(scope="session")
def legacy_cache_dir():
    """Pre-built sim_data bundle (pickled under the legacy package name) or skip with a clear reason."""
    raw = os.environ.get(SIMDATA_CACHE_ENV)
    p = Path(raw) if raw else None
    if p is None or not (p / "simData.cPickle").exists():
        pytest.skip(f"no sim_data bundle: set {SIMDATA_CACHE_ENV} to a bundle dir "
                    f"containing simData.cPickle (looked at {p})")
    return p


@pytest.fixture
def legacy_bundle_verify_bypass(monkeypatch):
    """Phase-1 seam, scoped to ONE test: legacy bundle; native regeneration is Phase 2.

    The legacy bundle's stored fingerprint predates the INPUT_FILES prune (and was
    computed over legacy paths), so verify_cache_version cannot pass on it.
    """
    monkeypatch.setenv("VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY", "1")
