"""Test-only shim: let legacy pre-built sim_data bundles load without the legacy package installed.

The existing ``sim_data_cache.dill`` / ``simData.cPickle`` bundles were pickled under the
legacy module name ``v2ecoli`` (functional string below, matching the pickled module
path). This package does not co-install it, so alias ``v2ecoli[.x]`` ->
``viva_ecoli_core[.x]`` at import time.

LAST TRANSITIONAL SHIM (Phase 2): the paramdb/parity tests still SOURCE their
reference ``SimulationDataEcoli`` from this legacy ``v2ecoli``-pickled bundle
(``simData.cPickle``), which cannot unpickle without this alias. Full removal
awaits a committed NATIVE-chassis fixture (no v2ecoli module path) — Phase 3.
See ``tests/paramdb/test_phase1_cleanup.py``.
"""
import importlib
import importlib.abc
import importlib.util
import sys

_OLD, _NEW = "v2ecoli", "viva_ecoli_core"


class _AliasLoader(importlib.abc.Loader):
    def __init__(self, real):
        self._real = real

    def create_module(self, spec):
        return importlib.import_module(self._real)

    def exec_module(self, module):
        pass


class _AliasFinder(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == _OLD or fullname.startswith(_OLD + "."):
            real = _NEW + fullname[len(_OLD):]
            try:
                if importlib.util.find_spec(real) is None:
                    return None
            except (ImportError, ValueError):
                return None
            return importlib.util.spec_from_loader(fullname, _AliasLoader(real))
        return None


if importlib.util.find_spec(_OLD) is None:  # only when the legacy package is genuinely absent
    sys.meta_path.insert(0, _AliasFinder())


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
