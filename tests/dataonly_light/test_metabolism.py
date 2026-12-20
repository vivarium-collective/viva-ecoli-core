"""Data-only gate for ``ecoli-metabolism``: its seven calculators are pure library functions.

``get_import_constraints``, ``exchange_data_from_media``, ``get_masses`` and ``get_biomass_as_concentrations``
run in the baseline parity gate. ``get_ppGpp_conc`` never fires there (include_ppgpp is False in baseline),
and the process builds its FBA model purely from plain config data (no live ``metabolism`` sim_data object;
``concentration_updates`` / ``get_kinetic_constraints`` / ``exchange_constraints`` are pure library fns);
the differential oracles below pin the lifted functions against the ORIGINAL registry factories.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from viva_ecoli_core.core import _strip_legacy_function_refs
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader

CFG = "ecoli-metabolism"
KEYS = ("concentration_updates", "get_import_constraints", "get_kinetic_constraints",
        "get_biomass_as_concentrations", "get_ppGpp_conc", "exchange_data_from_media", "get_masses")
FIXTURE = Path(__file__).parent / "fixtures" / "metabolism_dark_oracle.json"


def _walk(obj, path="cfg"):
    yield path, obj
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk(k, f"{path}.<key {k!r}>")
            yield from _walk(v, f"{path}[{k!r}]")
    elif isinstance(obj, (list, tuple, set, frozenset)):
        for i, v in enumerate(obj):
            yield from _walk(v, f"{path}[{i}]")


def _assert_no_callables(cfg, keys):
    bad = []
    for k in keys:
        for path, v in _walk(cfg[k], f"cfg[{k!r}]"):
            if callable(v):
                bad.append(f"callable at {path}: {v!r}")
            if isinstance(v, dict) and "_function" in v:
                bad.append(f"_function key at {path}")
    assert not bad, "ecoli-metabolism calculator blocks are not data-only:\n" + "\n".join(bad)


@pytest.fixture(scope="module")
def live_cfg(legacy_cache_dir):
    sd = live_loader(str(legacy_cache_dir)).sim_data
    return LoadSimData(sim_data=sd, seed=0).get_config_by_name(CFG)


def _umol(v):
    from viva_ecoli_core.types.quantity import ureg
    return v * ureg.umol / ureg.L


def test_built_config_zero_callable(live_cfg):
    _assert_no_callables(live_cfg, KEYS)
    assert "all_external_exchange_molecules" in live_cfg["get_import_constraints"]
    assert {"saved_media", "env_to_exchange_map", "secretion_exchange_molecules",
            "import_constraint_threshold", "carbon_sources"} <= set(live_cfg["exchange_data_from_media"])
    assert {"all_total_masses", "mass_units_value"} <= set(live_cfg["get_masses"])
    assert "fit_params" in live_cfg["get_ppGpp_conc"]
    assert {"enzymes_expr", "saturations_expr", "kcats"} <= set(live_cfg["get_kinetic_constraints"])
    assert "dry_mass_params" in live_cfg["get_biomass_as_concentrations"]
    assert "default_concentrations_dict" in live_cfg["concentration_updates"]


def test_whole_config_data_only(live_cfg):
    """The ENTIRE built config: no callable, no ``_function`` key, no live sim_data object."""
    assert "metabolism" not in live_cfg
    assert "exchange_constraints" not in live_cfg
    bad = []
    for path, v in _walk(live_cfg):
        if callable(v):
            bad.append(f"callable at {path}: {v!r}")
        if isinstance(v, dict) and "_function" in v:
            bad.append(f"_function key at {path}")
        mod = type(v).__module__
        if hasattr(v, "__dict__") and not isinstance(v, type) and not mod.startswith(
                ("builtins", "numpy", "pint", "scipy")) and "quantity" not in mod:
            bad.append(f"live object at {path}: {type(v)!r}")
    assert not bad, "ecoli-metabolism config is not fully data-only:\n" + "\n".join(bad[:20])


def test_exchange_constraints_matches_live_unum(legacy_cache_dir, live_cfg):
    """Pure ``exchange_constraints`` (data-fed) == the ORIGINAL live Unum bound method."""
    from unum.units import mmol, L, g, h

    from viva_ecoli_core.library.metabolism import exchange_constraints
    from viva_ecoli_core.library.unit_bridge import pint_to_unum, unum_to_pint
    from viva_ecoli_core.types.quantity import ureg

    sd = live_loader(str(legacy_cache_dir)).sim_data
    live = sd.process.metabolism.exchange_constraints
    media = live_cfg["media_id"]
    ids = sorted(live_cfg["exchange_molecules"])
    unc = set(ids[:5])
    con_u = {ids[5]: 1.5 * mmol / g / h, ids[6]: 0.25 * mmol / g / h}
    coeff = 0.4 * g * h / L
    target = 1 * mmol / L
    mod = {ids[7]: 3.0}
    l1, o1 = live(ids, coeff, target, media, unc, con_u, mod)
    l2, o2 = exchange_constraints(
        live_cfg["concentration_updates"], ids, unum_to_pint(coeff), unum_to_pint(target),
        media, unc, {k: unum_to_pint(v) for k, v in con_u.items()}, mod)
    np.testing.assert_array_equal(l1, l2)
    assert o1.keys() == o2.keys()
    for k in o1:
        a, b = unum_to_pint(o1[k]), unum_to_pint(o2[k])
        a = a.magnitude if hasattr(a, "magnitude") else a
        b = b.magnitude if hasattr(b, "magnitude") else b
        assert a == b, k


def test_get_masses_matches_registry(live_cfg):
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.getter import get_masses

    ids = list(live_cfg["exchange_molecules"])
    orig = get_function("getter.get_masses")(**live_cfg["get_masses"])(ids)
    new = get_masses(live_cfg["get_masses"], ids)
    assert new.units == orig.units
    np.testing.assert_array_equal(new.magnitude, orig.magnitude)


def test_ppgpp_conc_matches_registry(live_cfg):
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.growth_rate import get_ppGpp_conc
    from viva_ecoli_core.types.quantity import ureg

    orig = get_function("growth_rate.get_ppGpp_conc")(**live_cfg["get_ppGpp_conc"])
    for dt in (20.0, 44.0, 100.0):
        q = dt * ureg.min
        a, b = get_ppGpp_conc(live_cfg["get_ppGpp_conc"], q), orig(q)
        assert a.units == b.units and a.magnitude == b.magnitude
    fx = json.loads(FIXTURE.read_text())["ppgpp"]
    orig = get_function("growth_rate.get_ppGpp_conc")(**fx["data"])
    for dt, e in zip(fx["doubling_time_min"], fx["expected_pmol_per_L"]):
        q = dt * ureg.min
        a = get_ppGpp_conc(fx["data"], q)
        assert a.magnitude == orig(q).magnitude == e


def test_exchange_data_and_import_constraints_match_registry(live_cfg):
    from viva_ecoli_core.library.external_state import (
        exchange_data_from_media, get_import_constraints)
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.unit_bridge import pint_to_unum
    from viva_ecoli_core.types.quantity import ureg

    d = live_cfg["exchange_data_from_media"]
    orig_edm = get_function("external_state.exchange_data_from_media")(**d)
    orig_gic = get_function("external_state.get_import_constraints")(**live_cfg["get_import_constraints"])
    for media in list(d["saved_media"])[:6]:
        a, b = exchange_data_from_media(d, media), orig_edm(media)
        assert a.keys() == b.keys()
        for k in a:
            if k == "importConstrainedExchangeMolecules":
                assert {m: v.magnitude for m, v in a[k].items()} == {m: v.magnitude for m, v in b[k].items()}
            else:
                assert a[k] == b[k]
        constrained = {k: pint_to_unum(v) for k, v in a["importConstrainedExchangeMolecules"].items()}
        units = pint_to_unum(ureg.mmol / ureg.g / ureg.h * 1.0)
        ra = get_import_constraints(live_cfg["get_import_constraints"], a["importUnconstrainedExchangeMolecules"],
                                    constrained, units)
        rb = orig_gic(b["importUnconstrainedExchangeMolecules"], constrained, units)
        assert ra[0] == rb[0] and ra[1] == rb[1]
        np.testing.assert_array_equal(np.array(ra[2]), np.array(rb[2]))


def test_biomass_matches_registry(live_cfg):
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.mass import get_biomass_as_concentrations
    from viva_ecoli_core.processes.parca.wholecell.utils import units as u

    data = live_cfg["get_biomass_as_concentrations"]
    orig = get_function("mass.get_biomass_as_concentrations")(**data)
    for dt, rp in ((44.0, None), (60.0, 0.5)):
        a = get_biomass_as_concentrations(data, dt * u.min, rp)
        b = orig(dt * u.min, rp)
        assert a.keys() == b.keys()
        for k in a:
            assert a[k].asNumber() == b[k].asNumber()


# ---- dark calculators (not read by the process): differential oracles ----

def test_kinetic_constraints_oracle():
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.metabolism import get_kinetic_constraints

    fx = json.loads(FIXTURE.read_text())["kinetic"]
    e, s = _umol(np.array(fx["enzymes_umol_per_L"])), _umol(np.array(fx["substrates_umol_per_L"]))
    new = get_kinetic_constraints(fx["data"], e, s)
    orig = get_function("metabolism.get_kinetic_constraints")(**fx["data"])(e, s)
    np.testing.assert_array_equal(new.magnitude, orig.magnitude)
    np.testing.assert_array_equal(new.to("umol/L/s").magnitude, np.array(fx["expected_umol_per_L_per_s"]))


def test_kinetic_constraints_real_data(live_cfg):
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.metabolism import get_kinetic_constraints

    data = live_cfg["get_kinetic_constraints"]
    n_e, n_s = len(live_cfg["kinetic_constraint_enzymes"]), len(live_cfg["kinetic_constraint_substrates"])
    rng = np.random.RandomState(0)
    e, s = _umol(rng.rand(n_e) + 0.1), _umol(rng.rand(n_s) + 0.1)
    new = get_kinetic_constraints(data, e, s)
    orig = get_function("metabolism.get_kinetic_constraints")(**data)(e, s)
    np.testing.assert_array_equal(new.magnitude, orig.magnitude)


def test_kinetic_constraints_matches_live_unum_mmol(legacy_cache_dir, live_cfg):
    """mmol/L inputs (as the process passes them): bit-identical to the live Unum method.

    pint's ``.to`` is x*1000 but Unum ``asNumber`` is x/0.001 (1 ulp apart) - the parity gate needs the latter.
    """
    from viva_ecoli_core.library.metabolism import get_kinetic_constraints
    from viva_ecoli_core.library.unit_bridge import pint_to_unum, unum_to_pint
    from viva_ecoli_core.types.quantity import ureg

    m = live_loader(str(legacy_cache_dir)).sim_data.process.metabolism
    n_e, n_s = len(live_cfg["kinetic_constraint_enzymes"]), len(live_cfg["kinetic_constraint_substrates"])
    rng = np.random.RandomState(1)
    e = rng.rand(n_e) * 1e-3 * ureg.mmol / ureg.L
    s = rng.rand(n_s) * 1e-1 * ureg.mmol / ureg.L
    live = unum_to_pint(m.get_kinetic_constraints(pint_to_unum(e), pint_to_unum(s)))
    new = unum_to_pint(get_kinetic_constraints(live_cfg["get_kinetic_constraints"], e, s))
    assert live.units == new.units
    np.testing.assert_array_equal(live.magnitude, new.magnitude)


def test_concentration_updates_oracle():
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.metabolism import concentrations_based_on_nutrients

    fx = json.loads(FIXTURE.read_text())["concentration_updates"]
    orig = get_function("metabolism.concentration_updates")(**fx["data"])
    for c in fx["cases"]:
        imp = None if c["imports"] is None else set(c["imports"])
        new = concentrations_based_on_nutrients(fx["data"], media_id=c["media_id"], imports=imp)
        ref = orig.concentrations_based_on_nutrients(media_id=c["media_id"], imports=imp)
        assert new.keys() == ref.keys() == c["expected"].keys()
        for k in new:
            assert new[k].magnitude == ref[k].magnitude == c["expected"][k]


def test_concentration_updates_real_data(live_cfg):
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.metabolism import concentrations_based_on_nutrients

    data = live_cfg["concentration_updates"]
    orig = get_function("metabolism.concentration_updates")(**data)
    for media in list(data["exchange_fluxes"])[:6] + ["minimal"]:
        new = concentrations_based_on_nutrients(data, media_id=media)
        ref = orig.concentrations_based_on_nutrients(media_id=media)
        assert new.keys() == ref.keys()
        for k in new:
            assert new[k].magnitude == ref[k].magnitude


def test_legacy_strip_unwraps_function_refs_only():
    cfg = {k: {"_function": f"x.{k}", "_data": {"d": 1}} for k in KEYS}
    cfg["other"] = {"_function": "keep"}
    cfg["keep"] = 1
    _strip_legacy_function_refs(cfg, KEYS)
    assert all(cfg[k] == {"d": 1} for k in KEYS)
    assert cfg["other"] == {"_function": "keep"} and cfg["keep"] == 1
    _strip_legacy_function_refs(cfg, KEYS)  # idempotent
    _strip_legacy_function_refs(None, KEYS)  # absent config tolerated
