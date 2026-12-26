"""I3 part 2: _compare/parity.resolve_bundle_dir accepts a param-DB dir as a
valid ParCa bundle (it no longer requires a raw simData.cPickle).
"""
from __future__ import annotations

import pytest

from viva_ecoli_core._compare.parity import resolve_bundle_dir


def test_resolve_bundle_dir_accepts_param_db(tmp_path):
    db = tmp_path / "db"
    db.mkdir()
    (db / "parameters.duckdb").write_bytes(b"DUCK")  # marker; presence is what matters
    got = resolve_bundle_dir(cache_dir=str(db))
    assert str(got) == str(db)


def test_resolve_bundle_dir_still_accepts_legacy_bundle(tmp_path):
    b = tmp_path / "legacy"
    b.mkdir()
    (b / "simData.cPickle").write_bytes(b"")
    got = resolve_bundle_dir(cache_dir=str(b))
    assert str(got) == str(b)


def test_resolve_bundle_dir_rejects_empty_dir(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(RuntimeError, match="ParCa bundle"):
        resolve_bundle_dir(cache_dir=str(empty))
