"""Guard: the emergent growth law is the DEFAULT (v2ecoli #959).

Locks ``library/function_registry.py`` (``growth_law_mode`` default, emergent growth
EMA state) and ``library/transcription.synth_prob_from_ppgpp`` (reads
``emergent_growth_rate`` when the mode is not ``fitted``). Pure unit tests, no sim.

Reverting the default (``or "emergent"`` -> ``or "fitted"`` in ``growth_law_mode``), or
making ``synth_prob_from_ppgpp`` ignore ``emergent_growth_rate()``, fails these.
"""
import numpy as np
import pytest

from viva_ecoli_core.library import function_registry as fr
from viva_ecoli_core.library.transcription import synth_prob_from_ppgpp
from viva_ecoli_core.types.quantity import ureg

ENV = "VIVA_ECOLI_CORE_GROWTH_LAW"
FITTED_GROWTH = 1.5e-4   # 1/s, from the synthetic fitted curve below (slope 0, intercept)
EMERGENT_GROWTH = 3.0e-4  # 1/s


@pytest.fixture(autouse=True)
def _clean_state(monkeypatch):
    monkeypatch.delenv(ENV, raising=False)
    fr.reset_emergent_growth()
    yield
    fr.reset_emergent_growth()


def _data():
    n = 3
    return {
        "exp_free": np.ones(n), "exp_ppgpp": np.ones(n),
        "rna_deg_rates": np.zeros(n),
        "wt_replication_coordinates": np.zeros(n),
        "is_rRNA": np.zeros(n, dtype=bool),
        # constant fitted curve: growth == FITTED_GROWTH regardless of ppGpp
        "ppgpp_growth_parameters": ("none", "none", 0.0, FITTED_GROWTH),
        "ppgpp_km_squared": 1.0,
    }


def _growth_seen_by_synth():
    """Run synth_prob_from_ppgpp and recover the growth rate it used (via tau)."""
    seen = {}

    def copy_number(tau, coords):
        seen["tau"] = tau
        return np.ones_like(coords, dtype=float)

    synth_prob_from_ppgpp(_data(), 30.0 * ureg.umol / ureg.L, copy_number)
    return float(np.log(2) / seen["tau"] / 60)


def _feed_emergent():
    # two ticks of 1 s with +EMERGENT_GROWTH relative mass gain seeds the EMA
    fr.record_emergent_growth(100.0, 1.0)
    fr.record_emergent_growth(100.0 * (1 + EMERGENT_GROWTH), 1.0)
    return fr.emergent_growth_rate()


def test_growth_law_defaults_to_emergent_and_env_restores_fitted(monkeypatch):
    assert fr.growth_law_mode() == "emergent"            # no env override
    monkeypatch.setenv(ENV, "fitted")
    assert fr.growth_law_mode() == "fitted"
    monkeypatch.setenv(ENV, " Emergent ")
    assert fr.growth_law_mode() == "emergent"


def test_record_emergent_growth_tracks_real_mass_rate_and_skips_division():
    assert fr.emergent_growth_rate() is None             # nothing before real growth
    g = _feed_emergent()
    assert g == pytest.approx(EMERGENT_GROWTH)
    # a division halving (ratio outside 0.9..1.1) must not poison the rate
    fr.record_emergent_growth(100.0 * (1 + EMERGENT_GROWTH) / 2, 1.0)
    assert fr.emergent_growth_rate() == pytest.approx(g)


def test_ppgpp_synthesis_reads_emergent_rate_by_default():
    assert _growth_seen_by_synth() == pytest.approx(FITTED_GROWTH)  # init: fitted fallback
    g = _feed_emergent()
    assert _growth_seen_by_synth() == pytest.approx(g)              # emergent, NOT fitted
    assert _growth_seen_by_synth() != pytest.approx(FITTED_GROWTH)


def test_fitted_env_ignores_emergent_rate(monkeypatch):
    _feed_emergent()
    monkeypatch.setenv(ENV, "fitted")
    assert _growth_seen_by_synth() == pytest.approx(FITTED_GROWTH)
