"""Test-only shim: let legacy pre-built sim_data bundles load without v2ecoli installed.

The existing ``sim_data_cache.dill`` / ``simData.cPickle`` bundles were pickled by
v2ecoli and reference classes as ``v2ecoli.processes.parca...``. This package does NOT
co-install v2ecoli, so alias ``v2ecoli[.x]`` -> ``viva_ecoli_core[.x]`` at import time.
Regenerating the bundle with this package makes the shim unnecessary.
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


if importlib.util.find_spec(_OLD) is None:  # only when v2ecoli is genuinely absent
    sys.meta_path.insert(0, _AliasFinder())


# --- legacy reference bundle (Phase-1 seam) --------------------------------
import os  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402

SIMDATA_CACHE_ENV = "VIVA_ECOLI_SIMDATA_CACHE"
# Fallback only for the maintainer's machine; anywhere else the fixture skips.
_LEGACY_FALLBACK = Path.home() / "code" / "v2ecoli" / "out" / "cache"


@pytest.fixture(scope="session")
def legacy_cache_dir():
    """Pre-built sim_data bundle (pickled by v2ecoli) or skip with a clear reason."""
    p = Path(os.environ.get(SIMDATA_CACHE_ENV) or _LEGACY_FALLBACK)
    if not (p / "simData.cPickle").exists():
        pytest.skip(f"no sim_data bundle: set {SIMDATA_CACHE_ENV} to a bundle dir "
                    f"containing simData.cPickle (looked at {p})")
    return p


@pytest.fixture
def legacy_bundle_verify_bypass(monkeypatch):
    """Phase-1 seam, scoped to ONE test: legacy bundle; native regeneration is Phase 2.

    The legacy bundle's stored fingerprint predates the INPUT_FILES prune (and was
    computed over v2ecoli paths), so verify_cache_version cannot pass on it.
    """
    monkeypatch.setenv("V2ECOLI_SKIP_CACHE_VERIFY", "1")
