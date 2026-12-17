import os
from pathlib import Path

import pytest

import viva_ecoli_core as vec

# Pre-built sim_data bundle (simData.cPickle / sim_data_cache.dill). The engine
# resolves ``cache_dir`` relative to CWD by default; point it at an absolute path
# so the test does not depend on CWD. Override with VIVA_ECOLI_CORE_TEST_CACHE.
_CACHE = Path(os.environ.get(
    "VIVA_ECOLI_CORE_TEST_CACHE",
    "/Users/eranagmon/code/v2ecoli/out/cache",
))


@pytest.mark.skipif(not (_CACHE / "simData.cPickle").exists(),
                    reason=f"no sim_data bundle at {_CACHE}")
def test_build_baseline_and_colony(monkeypatch):
    # The pre-built bundle was fingerprinted against v2ecoli's tree (and the ParCa blob
    # is not shipped in this repo yet), so the cache-version check cannot pass here.
    monkeypatch.setenv("V2ECOLI_SKIP_CACHE_VERIFY", "1")
    for name in ("ecoli_baseline", "ecoli_colony", "ecoli_population"):
        doc = vec.build_composite(name, cache_dir=str(_CACHE))
        assert doc, name
