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
def test_one_registry_spec_evaluates_equal(built_db):
    """Sanity check that a reconstructed ``{_function/_data}`` spec resolves to a
    callable that evaluates identically to the live one on a sample grid.

    Scope — what this does and does NOT prove:
    - PROVES: one grid-evaluable registry spec
      (``transcription.get_rnap_active_fraction_from_ppGpp``) rebuilt from the DB
      evaluates equal to the live spec. The full bit-for-bit equality of every
      spec's ``_data`` is already covered by ``test_db_roundtrips_all_cached_configs``.
    - DOES NOT execute the base64-dill functions (they are only text-compared, by
      design per ruling R3) nor the 5 live bound methods (equality of those is
      proven structurally by the round-trip comparator: owner ``__dict__`` + method
      code identity), so do not read this as end-to-end execution coverage of them.
    """
    from viva_ecoli_core.library.transcription import get_rnap_active_fraction_from_ppGpp

    live, db_dir = built_db
    reader = ParamDBReader(db_dir)

    # A grid-evaluable pure calculator fed by a cached config's plain data block (the config is
    # data-only now; no ``_function`` ref to resolve):
    # transcription.get_rnap_active_fraction_from_ppGpp(data, ppgpp) -> float.
    name = "ecoli-transcript-initiation"
    live_data = live[name]["get_rnap_active_fraction_from_ppGpp"]
    rt_data = reader.get_config(name)["get_rnap_active_fraction_from_ppGpp"]
    live_fn = lambda q: get_rnap_active_fraction_from_ppGpp(live_data, q)  # noqa: E731
    rt_fn = lambda q: get_rnap_active_fraction_from_ppGpp(rt_data, q)  # noqa: E731
    from viva_ecoli_core.processes.parca.wholecell.utils import units as u
    for x in (0.0, 1.0, 10.0, 100.0):
        a = live_fn(x * u.umol / u.L)
        b = rt_fn(x * u.umol / u.L)
        assert np.isclose(float(a), float(b)), f"fn mismatch at {x}: {a} vs {b}"


@pytest.mark.timeout(600)
def test_get_config_honors_requested_time_step(built_db):
    """``get_config`` must inject the REQUESTED ``time_step``, not the step the DB
    was built at (1). Uses step=2 so a parity gate that happens to run at step=1
    can't mask this regression."""
    live, db_dir = built_db
    reader = ParamDBReader(db_dir)
    # ecoli-metabolism carries a top-level "time_step" key (confirmed from the
    # live config) and is a REQUIRED config.
    name = "ecoli-metabolism"
    assert "time_step" in live[name]
    assert reader.get_config(name, time_step=1)["time_step"] == 1
    assert reader.get_config(name, time_step=2)["time_step"] == 2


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
