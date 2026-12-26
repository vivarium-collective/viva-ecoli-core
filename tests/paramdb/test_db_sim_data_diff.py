"""Tests for the DB-vs-sim_data parameter differ (viva_ecoli_core._compare.db_sim_data_diff).

The differ answers "does ecoli-core's parameter DB hold the same parameters as
a reference SimulationDataEcoli object (e.g. v2ecoli's)?" config-by-config, as a
LEGIBLE report (collect-all, not fail-fast) rather than a pass/fail gate.

The reporting-logic tests use fake loaders (fast, CI-safe). The real round-trip
grounding is skip-gated on the legacy/v2ecoli bundle.
"""
from __future__ import annotations

import os

import numpy as np
import pytest

from viva_ecoli_core._compare.db_sim_data_diff import (
    ConfigDiff,
    DiffReport,
    diff_configs,
    render_text,
)


class _FakeLoader:
    """A stand-in for LoadSimData: get_config_by_name returns a canned dict."""

    def __init__(self, configs: dict):
        self._configs = configs

    def get_config_by_name(self, name):
        return self._configs[name]


def test_identical_loaders_all_match():
    cfgs = {
        "a": {"x": np.array([1, 2, 3]), "u": 1.5},
        "b": {"y": [0.0, 1.0], "s": "hello"},
    }
    db = _FakeLoader(cfgs)
    ref = _FakeLoader({k: dict(v) for k, v in cfgs.items()})  # deep-ish copy

    report = diff_configs(db, ref, config_names=["a", "b"])

    assert isinstance(report, DiffReport)
    assert report.n_total == 2
    assert report.n_match == 2
    assert report.n_mismatch == 0
    assert report.all_match is True
    assert report.mismatches() == []


def test_mismatch_reported_with_key_path():
    db = _FakeLoader({"a": {"x": np.array([1, 2, 3])}, "b": {"y": 5}})
    ref = _FakeLoader({"a": {"x": np.array([1, 2, 99])}, "b": {"y": 5}})

    report = diff_configs(db, ref, config_names=["a", "b"])

    assert report.n_total == 2
    assert report.n_match == 1
    assert report.n_mismatch == 1
    assert report.all_match is False
    bad = report.mismatches()
    assert len(bad) == 1
    assert bad[0].name == "a"
    assert bad[0].match is False
    # The detail must localize the difference (array value diff on key 'x').
    assert "x" in bad[0].detail
    assert bad[0].detail != ""


def test_per_config_entries_preserve_order_and_shape():
    db = _FakeLoader({"a": {"v": 1}, "b": {"v": 2}, "c": {"v": 3}})
    ref = _FakeLoader({"a": {"v": 1}, "b": {"v": 999}, "c": {"v": 3}})

    report = diff_configs(db, ref, config_names=["a", "b", "c"])

    assert [d.name for d in report.diffs] == ["a", "b", "c"]
    assert [d.match for d in report.diffs] == [True, False, True]
    assert all(isinstance(d, ConfigDiff) for d in report.diffs)


def test_render_text_summarizes_and_lists_mismatches():
    db = _FakeLoader({"a": {"v": 1}, "b": {"v": 2}})
    ref = _FakeLoader({"a": {"v": 1}, "b": {"v": 7}})
    report = diff_configs(db, ref, config_names=["a", "b"])

    text = render_text(report)

    assert "1/2" in text or "1 / 2" in text  # match count surfaced
    assert "b" in text  # the mismatching config is named
    # The mismatch block lists only mismatching configs: 'b' is listed, 'a' (matched) is not.
    mismatch_block = text.split("MISMATCH:", 1)[1]
    assert "  b:" in mismatch_block
    assert "  a:" not in mismatch_block


def test_comparator_exception_is_a_mismatch_not_a_crash(monkeypatch):
    """A comparator that raises a NON-AssertionError (pint units, unum, etc. can)
    must mark THAT config a mismatch and keep going — never abort the collect-all
    report. Monkeypatch the comparator to raise deterministically at this seam."""
    import viva_ecoli_core._compare.db_sim_data_diff as mod

    seen = []

    def boom(expected, actual, *, name):
        seen.append(name)
        if name == "b":
            raise TypeError("comparator blew up")  # NOT an AssertionError

    monkeypatch.setattr(mod, "assert_configs_equal", boom)
    db = _FakeLoader({"a": {}, "b": {}, "c": {}})
    ref = _FakeLoader({"a": {}, "b": {}, "c": {}})

    report = mod.diff_configs(db, ref, config_names=["a", "b", "c"])

    assert report.n_total == 3
    assert report.n_mismatch == 1
    bad = report.mismatches()[0]
    assert bad.name == "b"
    assert bad.detail  # explains the comparator crash
    assert seen == ["a", "b", "c"]  # continued past the exception


def test_render_text_empty_report_does_not_claim_match():
    """An empty comparison (no configs) must not read as 'ALL CONFIGS MATCH' —
    that would be a false green for a gate whose verdict (all_match) is False."""
    empty = diff_configs(_FakeLoader({}), _FakeLoader({}), config_names=[])

    assert empty.all_match is False
    text = render_text(empty)
    assert "ALL CONFIGS MATCH" not in text


def test_missing_config_on_one_side_is_a_mismatch_not_a_crash():
    db = _FakeLoader({"a": {"v": 1}})  # 'b' absent -> KeyError inside loader
    ref = _FakeLoader({"a": {"v": 1}, "b": {"v": 2}})

    report = diff_configs(db, ref, config_names=["a", "b"])

    assert report.n_mismatch == 1
    bad = report.mismatches()[0]
    assert bad.name == "b"
    assert bad.match is False
    assert bad.detail  # non-empty explanation


# --- real round-trip grounding (skip without the reference bundle) ---------

_BUNDLE = os.environ.get("VIVA_ECOLI_SIMDATA_CACHE")
_HAVE_BUNDLE = bool(_BUNDLE) and os.path.isfile(os.path.join(_BUNDLE or "", "simData.cPickle"))


@pytest.mark.skipif(not _HAVE_BUNDLE, reason="no reference bundle (VIVA_ECOLI_SIMDATA_CACHE)")
def test_db_materialized_from_bundle_matches_that_bundle():
    """A DB materialized FROM a sim_data reproduces every cached config of that
    same sim_data — the round-trip fidelity grounding, on real data."""
    import tempfile

    from viva_ecoli_core._compare.db_sim_data_diff import diff_db_vs_bundle

    with tempfile.TemporaryDirectory() as tmp:
        report = diff_db_vs_bundle(
            db_dir=None, bundle_dir=_BUNDLE, materialize_into=tmp,
        )
    assert report.all_match, "DB round-trip diverges from its source:\n" + render_text(report)
