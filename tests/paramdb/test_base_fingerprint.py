"""DB-content fingerprint + neutralized-source hash that replace the chassis's
dual role (cross-condition invariance + base tamper gate). Bundle-gated.
"""
import pytest

from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db

BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}


@pytest.fixture(scope="module")
def sim_data_obj(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


@pytest.fixture(scope="module")
def base_dir(sim_data_obj, tmp_path_factory):
    out = tmp_path_factory.mktemp("fp_base")
    return materialize_param_db(sim_data_obj, out, build_params=BP)


def test_base_content_fingerprint_stable(base_dir):
    from viva_ecoli_core.paramdb.base_fingerprint import base_content_fingerprint
    assert base_content_fingerprint(base_dir) == base_content_fingerprint(base_dir)


def test_base_content_fingerprint_detects_param_drift(base_dir):
    import duckdb

    from viva_ecoli_core.paramdb.base_fingerprint import base_content_fingerprint

    before = base_content_fingerprint(base_dir)
    db = str(base_dir / "parameters.duckdb")
    con = duckdb.connect(db)
    # mutate exactly one row's value, then restore, to prove sensitivity
    row = con.execute(
        "SELECT config_name, node_id, value FROM params "
        "WHERE value IS NOT NULL LIMIT 1").fetchone()
    con.execute("UPDATE params SET value = '\"__tampered__\"' "
                "WHERE config_name = ? AND node_id = ?", [row[0], row[1]])
    con.close()
    after = base_content_fingerprint(base_dir)
    assert after != before, "fingerprint must change when a param row changes"
    # restore
    con = duckdb.connect(db)
    con.execute("UPDATE params SET value = ? WHERE config_name = ? AND node_id = ?",
                [row[2], row[0], row[1]])
    con.close()
    assert base_content_fingerprint(base_dir) == before


def test_base_content_fingerprint_detects_array_drift(base_dir, tmp_path):
    import shutil

    from viva_ecoli_core.paramdb.base_fingerprint import base_content_fingerprint

    clone = tmp_path / "clone"
    shutil.copytree(base_dir, clone)
    before = base_content_fingerprint(clone)
    arr = clone / "arrays" / "arrays.parquet"
    data = bytearray(arr.read_bytes())
    data[-1] ^= 0x01  # flip one byte of the array payload
    arr.write_bytes(bytes(data))
    assert base_content_fingerprint(clone) != before


def test_thin_open_detects_base_db_tamper(tmp_path):
    """The chassis-free content gate catches base DB corruption the chassis sha
    (unchanged file) would miss. Uses the synthetic compaction path."""
    import duckdb
    import numpy as np

    from .test_overlay_writer import _basal, _stage
    from viva_ecoli_core.paramdb import overlay as ov
    from viva_ecoli_core.paramdb.resolve import ParamDBMissingBase, open_and_validate

    store = tmp_path / "store"
    s0 = _stage(tmp_path, "s0", _basal())
    ov.split_to_base_overlay(s0, store, "BASE", "fit0")
    v = _basal(); v["cfg-a"]["p7"] = 123.5
    s1 = _stage(tmp_path, "s1", v)
    ov.split_to_base_overlay(s1, store, "BASE", "fit1")

    # tamper the BASE db content but leave the chassis file untouched, so the
    # chassis sha gate passes and ONLY the content gate can catch it.
    con = duckdb.connect(str(store / "BASE" / "parameters.duckdb"))
    row = con.execute("SELECT config_name, node_id FROM params "
                      "WHERE value IS NOT NULL LIMIT 1").fetchone()
    con.execute("UPDATE params SET value = '\"__tampered__\"' "
                "WHERE config_name = ? AND node_id = ?", [row[0], row[1]])
    con.close()
    with pytest.raises(ParamDBMissingBase, match="base_content_sha256"):
        open_and_validate(store / "fit1")


def test_assert_source_hash_invariant_fails_on_mismatch(tmp_path):
    """Two staging dirs with differing materialize-recorded source hashes must
    not share a base (independently of the chassis bytes)."""
    import json

    from viva_ecoli_core.paramdb import overlay as ov

    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir(); b.mkdir()
    (a / "meta.json").write_text(json.dumps({"source_content_sha256": "aaa"}))
    (b / "meta.json").write_text(json.dumps({"source_content_sha256": "bbb"}))
    with pytest.raises(ov.BaseArtifactMismatch, match="source_content_sha256"):
        ov.assert_base_invariants(a, b)
    # equal hashes pass
    (b / "meta.json").write_text(json.dumps({"source_content_sha256": "aaa"}))
    ov.assert_base_invariants(a, b)
    # a missing source hash cannot prove base-sharing -> fails loud
    (a / "meta.json").write_text(json.dumps({"build": "x"}))
    with pytest.raises(ov.BaseArtifactMismatch, match="source_content_sha256"):
        ov.assert_base_invariants(a, b)


def test_neutralized_source_sha256_condition_invariant(sim_data_obj):
    """The source hash is invariant to ``.condition`` (the one per-condition
    mutation), so two conditions off the same fit share a base. Mirrors how
    compaction reuses ONE object with ``.condition`` reset — not a deepcopy,
    whose pickle bytes differ for reasons unrelated to ``.condition``."""
    from viva_ecoli_core.paramdb.base_fingerprint import neutralized_source_sha256

    original = sim_data_obj.condition
    try:
        sim_data_obj.condition = "basal"
        basal = neutralized_source_sha256(sim_data_obj)
        sim_data_obj.condition = "with_aa"
        alt = neutralized_source_sha256(sim_data_obj)
    finally:
        sim_data_obj.condition = original
    assert alt == basal
    # and the hash restores cleanly (no residual mutation)
    assert neutralized_source_sha256(sim_data_obj) == basal
