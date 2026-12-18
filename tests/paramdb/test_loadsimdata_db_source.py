"""LoadSimData served from the parameter DB (seam swap): cached configs come
from the DB, identical to the live path; non-cached names delegate to a lazily
built live loader."""
import os

import pytest

from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import (
    all_cached_config_names,
    assert_configs_equal,
    live_loader,
)
from viva_ecoli_core.paramdb.writer import write_param_db


@pytest.fixture(scope="module")
def live(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir))


@pytest.fixture(scope="module")
def db_dir(live, tmp_path_factory):
    out = tmp_path_factory.mktemp("paramdb")
    write_param_db({n: live.get_config_by_name(n) for n in all_cached_config_names()}, out)
    return out


def test_db_backed_getters_match_live(live, db_dir, legacy_cache_dir):
    db = LoadSimData.from_param_db(
        db_dir, raw_sim_data_path=os.path.join(str(legacy_cache_dir), "simData.cPickle")
    )
    for n in all_cached_config_names():
        assert_configs_equal(live.get_config_by_name(n), db.get_config_by_name(n), name=n)
    assert db._raw_loader_instance is None  # cached path never loaded the raw object


def test_cached_path_needs_no_raw(live, db_dir):
    db = LoadSimData.from_param_db(db_dir)
    n = all_cached_config_names()[0]
    assert_configs_equal(live.get_config_by_name(n), db.get_config_by_name(n), name=n)


def test_noncached_getter_delegates_live(live, db_dir, legacy_cache_dir):
    db = LoadSimData.from_param_db(
        db_dir, raw_sim_data_path=os.path.join(str(legacy_cache_dir), "simData.cPickle")
    )
    name = "ecoli-mass"
    assert name not in all_cached_config_names()
    got = db.get_config_by_name(name)
    assert db._raw_loader_instance is not None  # delegation exercised
    assert_configs_equal(live.get_config_by_name(name), got, name=name)


def test_noncached_without_raw_raises(db_dir):
    db = LoadSimData.from_param_db(db_dir)
    with pytest.raises(RuntimeError, match="ecoli-mass.*raw"):
        db.get_config_by_name("ecoli-mass")
