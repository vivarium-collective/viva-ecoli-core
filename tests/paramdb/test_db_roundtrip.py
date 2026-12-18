"""Round-trip test: the DuckDB parameter DB stores every cached config and
reads it back bit-for-bit identical (proven by Task 1's comparator).

This is the Phase-2 "equivalence milestone": for every cached config name the
live ``get_config_by_name`` output must survive ``write_param_db`` →
``ParamDBReader.get_config`` unchanged, per ``assert_configs_equal``.
"""
import os

import numpy as np
import pytest

from viva_ecoli_core.paramdb.equivalence import (
    all_cached_config_names,
    assert_configs_equal,
    live_loader,
)
from viva_ecoli_core.paramdb.reader import ParamDBReader
from viva_ecoli_core.paramdb.schema import SCHEMA_VERSION
from viva_ecoli_core.paramdb.writer import write_param_db
from viva_ecoli_core.library.cache_version import REQUIRED_CACHE_CONFIG_NAMES


def _live_configs(cache_dir):
    loader = live_loader(str(cache_dir))
    configs = {}
    for name in all_cached_config_names():
        configs[name] = loader.get_config_by_name(name, time_step=1)
    return configs


@pytest.fixture(scope="module")
def built_db(tmp_path_factory):
    """Build live configs and write them to a parameter DB once for the module.

    Loading the sim_data bundle + running all 27 getters is expensive, so share
    it across the round-trip/function/required tests.
    """
    cache_dir = os.environ.get("VIVA_ECOLI_SIMDATA_CACHE")
    from pathlib import Path as _P
    if not cache_dir or not (_P(cache_dir) / "simData.cPickle").exists():
        pytest.skip("no sim_data bundle: set VIVA_ECOLI_SIMDATA_CACHE to a bundle dir")
    os.environ.setdefault("VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY", "1")
    live = _live_configs(cache_dir)
    db_dir = write_param_db(live, tmp_path_factory.mktemp("paramdb"))
    return live, db_dir


def test_schema_version_is_int():
    assert isinstance(SCHEMA_VERSION, int) and SCHEMA_VERSION >= 1


@pytest.mark.timeout(600)
def test_db_roundtrips_all_cached_configs(built_db):
    live, db_dir = built_db
    reader = ParamDBReader(db_dir)

    failures = []
    for name in all_cached_config_names():
        rt = reader.get_config(name, time_step=1)
        try:
            assert_configs_equal(live[name], rt, name=name)
        except AssertionError as e:  # collect every failure, don't stop at the first
            failures.append(str(e))
    assert not failures, (
        f"{len(failures)}/{len(live)} configs failed to round-trip:\n"
        + "\n".join(failures)
    )


@pytest.mark.timeout(600)
def test_functions_eval_identically(built_db):
    """Reconstructed ``{_function/_data}`` specs and base64-dill strings resolve
    to functions that evaluate identically to the live ones on a sample grid."""
    from viva_ecoli_core.library.config_resolver import resolve_config

    live, db_dir = built_db
    reader = ParamDBReader(db_dir)

    # A grid-evaluable registry function present in a cached config:
    # transcription.get_rnap_active_fraction_from_ppGpp(ppgpp) -> float.
    name = "ecoli-transcript-initiation"
    live_fn = resolve_config(live[name])["get_rnap_active_fraction_from_ppGpp"]
    rt_fn = resolve_config(reader.get_config(name))["get_rnap_active_fraction_from_ppGpp"]
    from viva_ecoli_core.processes.parca.wholecell.utils import units as u
    for x in (0.0, 1.0, 10.0, 100.0):
        a = live_fn(x * u.umol / u.L)
        b = rt_fn(x * u.umol / u.L)
        assert np.isclose(float(a), float(b)), f"fn mismatch at {x}: {a} vs {b}"


@pytest.mark.timeout(600)
def test_required_configs_present(built_db):
    live, db_dir = built_db
    reader = ParamDBReader(db_dir)
    stored = set(reader.config_names())
    missing = [n for n in REQUIRED_CACHE_CONFIG_NAMES if n not in stored]
    assert not missing, f"required configs missing from DB: {missing}"
    # And a missing required config is a hard failure, not a silent empty read.
    for n in REQUIRED_CACHE_CONFIG_NAMES:
        assert reader.get_config(n), f"required config {n!r} read back empty"
