"""``unique_names`` + ``dry_mass_inc_dict`` live in the DB; the DB-backed loader
serves them with no raw sim_data."""
import numpy as np
import pytest

from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import (
    all_cached_config_names, assert_configs_equal, live_loader)
from viva_ecoli_core.paramdb.writer import write_param_db


def _live_extras(live):
    return {
        "unique_names": list(live.sim_data.internal_state.unique_molecule
                             .unique_molecule_definitions.keys()),
        "dry_mass_inc_dict": live.sim_data.expectedDryMassIncreaseDict,
    }


@pytest.fixture(scope="module")
def live(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir))


@pytest.fixture(scope="module")
def db_dir(live, tmp_path_factory):
    out = tmp_path_factory.mktemp("paramdb_extras")
    write_param_db({n: live.get_config_by_name(n) for n in all_cached_config_names()},
                   out, sim_data_extras=_live_extras(live))
    return out


def test_db_roundtrips_extras(live, db_dir):
    want = _live_extras(live)
    db = LoadSimData.from_param_db(db_dir)
    assert db.get_unique_names() == want["unique_names"]
    got = db.get_dry_mass_inc_dict()
    assert list(got) == list(want["dry_mass_inc_dict"])
    assert_configs_equal(want["dry_mass_inc_dict"], got, name="dry_mass_inc_dict")
    assert db._raw_loader_instance is None


def test_helpers_branches_never_touch_raw(live, db_dir, monkeypatch):
    from viva_ecoli_core.composites import _helpers
    db = LoadSimData.from_param_db(db_dir)

    def boom(self, name):
        raise AssertionError("raw sim_data touched")
    monkeypatch.setattr(LoadSimData, "_raw_loader", boom)
    assert _helpers._unique_names_from(db) == _live_extras(live)["unique_names"]
    got = _helpers._dry_mass_inc_from(db)
    assert set(got) == set(live.sim_data.expectedDryMassIncreaseDict)


def test_legacy_db_without_extras_errors_clearly(live, tmp_path):
    write_param_db({"ecoli-mass-listener": live.get_config_by_name(
        all_cached_config_names()[0])}, tmp_path)
    db = LoadSimData.from_param_db(tmp_path)
    assert db.get_unique_names() is None
    with pytest.raises(RuntimeError, match="Rebuild the DB"):
        from viva_ecoli_core.composites import _helpers
        _helpers._unique_names_from(db)
