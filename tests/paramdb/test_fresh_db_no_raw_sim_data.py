"""A fresh DB (carrying ``__sim_data_extras__``) must build the canonical runtime
with NO raw sim_data ever constructed; the raw-chassis fallback in
``_load_param_db_core`` is reachable only for legacy DBs without extras."""
from pathlib import Path

import pytest

from viva_ecoli_core import core
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db
from viva_ecoli_core._compare.parity import load_golden, run_signature

GOLD = Path(__file__).resolve().parents[1] / "goldens"
BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}
pytestmark = pytest.mark.filterwarnings("ignore:baking from a DIRTY tree")


@pytest.fixture(scope="module")
def native_db_dir(legacy_cache_dir, tmp_path_factory):
    ref = live_loader(str(legacy_cache_dir)).sim_data
    out = tmp_path_factory.mktemp("noraw_db")
    return materialize_param_db(ref, out, build_params=BP)


@pytest.fixture
def raw_spy(monkeypatch):
    calls = []
    orig = LoadSimData._raw_loader

    def spy(self, name):
        calls.append(name)
        return orig(self, name)

    monkeypatch.setattr(LoadSimData, "_raw_loader", spy)
    core._load_param_db_core.cache_clear()
    yield calls
    core._load_param_db_core.cache_clear()


def test_fresh_db_core_builds_no_raw_sim_data(native_db_dir, raw_spy):
    loader, _, unique_names, dry, _ = core._load_param_db_core(str(native_db_dir))
    assert unique_names is not None and dry is not None
    assert loader._raw_loader_instance is None
    assert raw_spy == []  # fallback (core.py raw chassis read) not reached


def test_guard_raises_if_raw_built_on_fresh_db(native_db_dir, monkeypatch):
    core._load_param_db_core.cache_clear()
    orig = core.load_param_db_loader

    def tainted(db_dir):
        loader = orig(db_dir)
        loader._raw_loader_instance = object()  # simulate a stray raw build
        return loader

    monkeypatch.setattr(core, "load_param_db_loader", tainted)
    with pytest.raises(RuntimeError, match="raw sim_data"):
        core._load_param_db_core(str(native_db_dir))
    core._load_param_db_core.cache_clear()


def test_legacy_db_without_chassis_fails_loud(native_db_dir, monkeypatch):
    # R1: simulate a pre-extras DB (no __sim_data_extras__). With no chassis.pkl
    # to fall back to, the runtime cannot supply unique_names/dry_mass and must
    # fail loud rather than build a half-populated bundle.
    monkeypatch.setattr(LoadSimData, "get_unique_names", lambda self: None)
    monkeypatch.setattr(LoadSimData, "get_dry_mass_inc_dict", lambda self: None)
    core._load_param_db_core.cache_clear()
    with pytest.raises(RuntimeError, match="predates chassis-free|[Rr]e-materialize"):
        core._load_param_db_core(str(native_db_dir))
    core._load_param_db_core.cache_clear()


@pytest.mark.parametrize("name,golden", [
    ("ecoli_baseline", "ecoli_baseline.signature.json"),
    ("ecoli_colony", "ecoli_colony.signature.json"),
])
def test_canonical_build_never_builds_raw(native_db_dir, raw_spy, monkeypatch, name, golden):
    monkeypatch.setenv("VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES", "1")
    _, m = load_golden(GOLD / golden)
    run_signature(name, m["seconds"], m["chunk"], cache_dir=str(native_db_dir))
    assert raw_spy == [], f"{name}: raw sim_data built on a fresh-DB build: {raw_spy}"
