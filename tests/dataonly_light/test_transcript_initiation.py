"""Data-only gate for ``ecoli-transcript-initiation``: all four calculators are pure library functions.

``make_elongation_rates`` (reused from the transcript-elongation slice) and ``copy_number`` run in
the baseline parity gate. ``synth_prob`` and ``get_rnap_active_fraction_from_ppGpp`` are exercised only
by the ppGpp-initiation step; the differential oracles below pin all three new lifts against the
ORIGINAL registry factories (committed fixture + a live real-data comparison).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from viva_ecoli_core.core import _strip_legacy_function_refs
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader

CFG = "ecoli-transcript-initiation"
KEYS = ("make_elongation_rates", "synth_prob", "copy_number", "get_rnap_active_fraction_from_ppGpp")
FIXTURE = Path(__file__).parent / "fixtures" / "tx_init_ppgpp_oracle.json"


def _walk(obj, path="cfg"):
    yield path, obj
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk(k, f"{path}.<key {k!r}>")
            yield from _walk(v, f"{path}[{k!r}]")
    elif isinstance(obj, (list, tuple, set, frozenset)):
        for i, v in enumerate(obj):
            yield from _walk(v, f"{path}[{i}]")


def _assert_no_callables(cfg):
    bad = []
    for path, v in _walk(cfg):
        if callable(v):
            bad.append(f"callable at {path}: {v!r}")
        if isinstance(v, dict) and "_function" in v:
            bad.append(f"_function key at {path}")
    assert not bad, "transcript-initiation config is not data-only:\n" + "\n".join(bad)


@pytest.fixture(scope="module")
def live_cfg(legacy_cache_dir):
    sd = live_loader(str(legacy_cache_dir)).sim_data
    return LoadSimData(sim_data=sd, seed=0).get_config_by_name(CFG)


def test_built_config_zero_callable(live_cfg):
    _assert_no_callables(live_cfg)
    assert {"n_TUs", "rRNA_indexes", "stable_RNA_elongation_rate"} <= set(live_cfg["make_elongation_rates"])
    assert {"exp_free", "exp_ppgpp", "ppgpp_growth_parameters", "rna_deg_rates",
            "wt_replication_coordinates", "is_rRNA", "ppgpp_km_squared"} <= set(live_cfg["synth_prob"])
    assert {"replichore_lengths", "c_period_in_mins", "d_period_in_mins"} <= set(live_cfg["copy_number"])
    assert {"fraction_active_rnap_bound", "fraction_active_rnap_free",
            "ppgpp_km_squared"} <= set(live_cfg["get_rnap_active_fraction_from_ppGpp"])


def _q(v):
    from viva_ecoli_core.types.quantity import ureg
    return ureg.Quantity(v, ureg.umol / ureg.L)


def test_copy_number_differential_oracle():
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.replication import get_average_copy_number

    fx = json.loads(FIXTURE.read_text())["copy_number"]
    coords = np.array(fx["coords"])
    orig_fn = get_function("replication.get_average_copy_number")(**fx["data"])
    for tau in fx["tau"]:
        new = get_average_copy_number(fx["data"], tau, coords)
        np.testing.assert_array_equal(new, orig_fn(tau, coords))
        np.testing.assert_array_equal(new, np.array(fx["expected"][str(tau)]))


def test_rnap_active_fraction_differential_oracle(live_cfg):
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.transcription import get_rnap_active_fraction_from_ppGpp

    fx = json.loads(FIXTURE.read_text())["rnap"]
    for data in (fx["data"], live_cfg["get_rnap_active_fraction_from_ppGpp"]):
        orig = get_function("transcription.get_rnap_active_fraction_from_ppGpp")(**data)
        for p in fx["ppgpp_umol_per_L"]:
            assert get_rnap_active_fraction_from_ppGpp(data, _q(p)) == orig(_q(p))
    for p, e in zip(fx["ppgpp_umol_per_L"], fx["expected"]):
        assert get_rnap_active_fraction_from_ppGpp(fx["data"], _q(p)) == e


def _synth_pair(data, cn_data, p, balanced=True):
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.replication import get_average_copy_number
    from viva_ecoli_core.library.transcription import synth_prob_from_ppgpp

    orig_cn = get_function("replication.get_average_copy_number")(**cn_data)
    orig = get_function("transcription.synth_prob_from_ppgpp")(**data)(_q(p), orig_cn, balanced)
    new = synth_prob_from_ppgpp(
        data, _q(p), lambda tau, c: get_average_copy_number(cn_data, tau, c), balanced)
    return orig, new


@pytest.mark.parametrize("mode", ["fitted", "emergent"])
def test_synth_prob_differential_oracle(mode, monkeypatch, live_cfg):
    import viva_ecoli_core.library.function_registry as fr

    fx = json.loads(FIXTURE.read_text())
    sp = fx["synth_prob"]
    cn = fx["copy_number"]["data"]
    monkeypatch.setitem(fr._emergent_growth, "value", None if mode == "fitted" else sp["emergent"]["growth"])
    expected = sp["fitted"] if mode == "fitted" else sp["emergent"]["expected"]
    for p, e in zip(sp["ppgpp_umol_per_L"], expected):
        (o_prob, o_fac), (n_prob, n_fac) = _synth_pair(sp["data"], cn, p)
        np.testing.assert_array_equal(n_prob, o_prob)
        np.testing.assert_array_equal(n_fac, o_fac)
        np.testing.assert_array_equal(n_prob, np.array(e["prob"]))
        np.testing.assert_array_equal(n_fac, np.array(e["factor"]))
    # real-size data from the live config, both balanced_rRNA_prob settings
    for p in sp["ppgpp_umol_per_L"]:
        for bal in (True, False):
            (o_prob, o_fac), (n_prob, n_fac) = _synth_pair(
                live_cfg["synth_prob"], live_cfg["copy_number"], p, bal)
            np.testing.assert_array_equal(n_prob, o_prob)
            np.testing.assert_array_equal(n_fac, o_fac)


def test_legacy_strip_unwraps_function_refs_only():
    cfg = {
        "make_elongation_rates": {"_function": "transcription.make_elongation_rates", "_data": {"n_TUs": 3}},
        "synth_prob": {"_function": "transcription.synth_prob_from_ppgpp", "_data": {"exp_free": [1.0]}},
        "copy_number": {"_function": "replication.get_average_copy_number", "_data": {"c_period_in_mins": 40.0}},
        "get_rnap_active_fraction_from_ppGpp": {
            "_function": "transcription.get_rnap_active_fraction_from_ppGpp", "_data": {"ppgpp_km_squared": 2.0}},
        "other": {"_function": "keep"},
        "keep": 1,
    }
    _strip_legacy_function_refs(cfg, KEYS)
    assert cfg["make_elongation_rates"] == {"n_TUs": 3}
    assert cfg["synth_prob"] == {"exp_free": [1.0]}
    assert cfg["copy_number"] == {"c_period_in_mins": 40.0}
    assert cfg["get_rnap_active_fraction_from_ppGpp"] == {"ppgpp_km_squared": 2.0}
    assert cfg["other"] == {"_function": "keep"} and cfg["keep"] == 1
    _strip_legacy_function_refs(cfg, KEYS)  # idempotent
    _strip_legacy_function_refs(None, KEYS)  # absent config tolerated
