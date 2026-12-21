"""Guards for the poor-media (acetate / no_oxygen) FBA robustness fixes (v2ecoli #1032/#1033).

Pure unit tests, no sim. Each names the reversion that would fail it:

* ``_clip_rp_ratio`` (growth_rate_dependent_parameters.py): removing the clip in
  ``get_mass_fractions_from_rna_protein_ratio`` lets splev extrapolate NEGATIVE mass
  fractions for an out-of-range RNA/protein ratio.
* ``clamp_homeostatic_targets`` (processes/metabolism.py): removing it (or the call in
  ``set_molecule_levels``) lets a negative target (e.g. BIOTIN[c] on acetate) reach the FBA.
* ``Requester.update`` (steps/partition.py): dropping the always-set bulk key makes an
  empty ``calculate_request`` leave ``request['request'] == {}`` -> allocator KeyError.
"""
import numpy as np
import pytest
from scipy import interpolate

from viva_ecoli_core.processes.metabolism import (
    HOMEOSTATIC_TARGET_CLAMP_TOL, clamp_homeostatic_targets)
from viva_ecoli_core.processes.parca.reconstruction.ecoli.dataclasses.growth_rate_dependent_parameters import Mass
from viva_ecoli_core.steps.partition import Requester


# --- rp_ratio clip (#1032 root cause) -------------------------------------------
def _mass_with_declining_splines():
    """Mass instance (no ParCa) whose rp_ratio splines extrapolate negative below the range."""
    rp = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    frac = 0.05 + 0.3 * (rp - 0.1)          # positive in range, goes negative for rp << 0.1
    params = interpolate.splrep(rp, frac, k=1)
    m = object.__new__(Mass)
    for name in ("lipid", "lps", "murein", "glycogen", "solublePool", "inorganicIon"):
        setattr(m, f"_{name}MassFractionParams", (None, params))
    return m, rp


def test_rp_ratio_clipped_to_fitted_range():
    m, rp = _mass_with_declining_splines()
    assert m._clip_rp_ratio(-5.0) == pytest.approx(rp.min())
    assert m._clip_rp_ratio(99.0) == pytest.approx(rp.max())
    assert m._clip_rp_ratio(0.35) == pytest.approx(0.35)


def test_out_of_range_rp_ratio_never_gives_negative_mass_fractions():
    m, rp = _mass_with_declining_splines()
    params = m._glycogenMassFractionParams[1]
    assert float(interpolate.splev(-1.0, params)) < 0        # unclipped splev WOULD go negative
    for ratio in (-1.0, 0.0, rp.min() / 10, rp.max() * 10):
        fr = m.get_mass_fractions_from_rna_protein_ratio(ratio)
        assert all(v >= 0 for v in fr.values()), (ratio, fr)
    lo = m.get_mass_fractions_from_rna_protein_ratio(rp.min())
    assert m.get_mass_fractions_from_rna_protein_ratio(-1.0) == lo   # pinned at the edge


# --- homeostatic target clamp (#1032 secondary guard) ---------------------------
def test_clamp_zeroes_negative_targets_and_classifies_them():
    obj = {"BIOTIN[c]": -1e-5, "BAD[c]": -0.5, "ATP[c]": 2.5, "ZERO[c]": 0.0}
    clamped, noise, large = clamp_homeostatic_targets(obj)
    assert clamped == {"BIOTIN[c]": 0.0, "BAD[c]": 0.0, "ATP[c]": 2.5, "ZERO[c]": 0.0}
    assert all(v >= 0 for v in clamped.values())
    assert noise == [("BIOTIN[c]", -1e-5)]                  # roundoff-size negative
    assert large == [("BAD[c]", -0.5)]                      # real upstream problem, still clamped
    assert obj["BIOTIN[c]"] == -1e-5                        # input not mutated
    assert HOMEOSTATIC_TARGET_CLAMP_TOL == pytest.approx(1e-3)


def test_clamp_is_noop_on_valid_targets():
    obj = {"A[c]": 1.0, "B[c]": 0.0}
    clamped, noise, large = clamp_homeostatic_targets(obj)
    assert clamped == obj and noise == [] and large == []


# --- Requester empty bulk key (#1033) -------------------------------------------
class _EmptyRequestProcess:
    def __init__(self, request):
        self._request = request
        self.request_set = False

    def calculate_request(self, timestep, states):
        return dict(self._request)


def _requester():
    r = object.__new__(Requester)
    r.cached_bulk_ports = ["bulk"]
    return r


def test_requester_sets_empty_bulk_key_when_process_requests_nothing():
    proc = _EmptyRequestProcess({})          # e.g. transcript_elongation with no active RNAP
    out = _requester().update({"process": (proc,), "timestep": 1})
    assert out["request"] == {"bulk": []}    # key present, not {} -> allocator can index it
    assert out["process"] == (proc,)
    assert proc.request_set is True


def test_requester_passes_real_bulk_request_through():
    req = [(np.array([0, 1]), np.array([5, 6]))]
    out = _requester().update({"process": (_EmptyRequestProcess({"bulk": req}),), "timestep": 1})
    assert out["request"]["bulk"] is req


def test_requester_tolerates_missing_process():
    assert _requester().update({"process": ()}) == {}
