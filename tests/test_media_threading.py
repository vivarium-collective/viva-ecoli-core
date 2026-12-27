"""Per-condition cache medium threading + post-build guard (ports #1034).

Synthetic cache metadata only: exercises the threading logic, not a ParCa fit.
"""
import json

import pytest

from viva_ecoli_core.core import (
    assert_media_applied,
    cache_fixed_media,
    resolve_media,
)


def _cache(tmp_path, fixed=None, media_id=None):
    if fixed is not None or media_id is None:
        (tmp_path / "cache_version.json").write_text(
            json.dumps({"build_params": {"fixed_media": fixed}}))
    if media_id is not None:
        (tmp_path / "initial_state.json").write_text(
            json.dumps({"environment": {"media_id": media_id}}))
    return str(tmp_path)


def test_cache_fixed_media_sources(tmp_path):
    assert cache_fixed_media(_cache(tmp_path, fixed="minimal_acetate")) == "minimal_acetate"
    d2 = tmp_path / "b"; d2.mkdir()
    assert cache_fixed_media(_cache(d2, fixed=None, media_id="minimal_succinate")) == "minimal_succinate"
    d3 = tmp_path / "c"; d3.mkdir()
    assert cache_fixed_media(str(d3)) is None


def test_resolve_media_precedence(tmp_path):
    cd = _cache(tmp_path, fixed="minimal_acetate")
    assert resolve_media(cd, "minimal") == "minimal_acetate"   # default -> cache
    assert resolve_media(cd, None) == "minimal_acetate"
    assert resolve_media(cd, "minimal_plus_amino_acids") == "minimal_plus_amino_acids"  # explicit wins


def test_resolve_media_generic_cache_unchanged(tmp_path):
    cd = _cache(tmp_path, fixed=None)
    assert resolve_media(cd, "minimal") == "minimal"
    assert resolve_media(str(tmp_path / "missing"), "minimal") == "minimal"


def test_guard_raises_on_mismatch():
    with pytest.raises(ValueError, match="media guard"):
        assert_media_applied("minimal", "minimal_acetate")
    assert_media_applied("minimal_acetate", "minimal_acetate")
    assert_media_applied("minimal", None)  # nothing intended -> no check


def test_runner_config_threads_cache_medium(tmp_path):
    from viva_ecoli_core.steps import batch_baseline_runner as r
    cd = _cache(tmp_path, fixed="minimal_acetate")
    cfg = r.build_workflow_config(analyses="none", cache_dir=cd)
    assert cfg["media"] == "minimal_acetate"
    # explicit wins; generic cache keeps the old behaviour (key omitted)
    assert r.build_workflow_config(analyses="none", cache_dir=cd, media="minimal_plus_amino_acids")["media"] == "minimal_plus_amino_acids"
    d2 = tmp_path / "g"; d2.mkdir()
    assert "media" not in r.build_workflow_config(analyses="none", cache_dir=_cache(d2, fixed=None))


def _synthetic_condition_cache(legacy_cache_dir, tmp_path, fixed):
    """Legacy bundle symlinked, with only cache_version.json rewritten to claim `fixed`."""
    import os
    for e in os.listdir(legacy_cache_dir):
        if e != "cache_version.json" and not e.endswith(".lock"):
            os.symlink(os.path.join(legacy_cache_dir, e), tmp_path / e)
    cv = json.loads((legacy_cache_dir / "cache_version.json").read_text())
    cv["build_params"]["fixed_media"] = fixed
    (tmp_path / "cache_version.json").write_text(json.dumps(cv))
    return str(tmp_path)


def _media_id(doc):
    st = doc.state
    cell = st.get("agents", {}).get("0") or st
    # Biological store re-layout (I1): the standalone baseline nests the
    # environment store under environment/media. Fall back to the flat path for
    # non-relabeled documents (colony sub-cells, raw cache).
    env = cell["environment"]
    media = env.get("media")
    if isinstance(media, dict) and "media_id" in media:
        return media["media_id"]
    return env["media_id"]


def test_baseline_threads_cache_medium(legacy_cache_dir, legacy_bundle_verify_bypass, tmp_path):
    import viva_ecoli_core as vec
    cd = _synthetic_condition_cache(legacy_cache_dir, tmp_path, "minimal_plus_amino_acids")
    assert _media_id(vec.build_composite("ecoli_baseline", cache_dir=cd)) == "minimal_plus_amino_acids"
    # explicit caller medium wins over the cache's
    assert _media_id(vec.build_composite("ecoli_baseline", cache_dir=cd, media="minimal_acetate")) == "minimal_acetate"


def test_baseline_generic_cache_default_unchanged(legacy_cache_dir, legacy_bundle_verify_bypass):
    import viva_ecoli_core as vec
    assert _media_id(vec.build_composite("ecoli_baseline", cache_dir=str(legacy_cache_dir))) == "minimal"
