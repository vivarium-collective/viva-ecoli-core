"""Task 4 — content-addressing: fingerprint, content key, store, resolve, validate.

These tests are deliberately *bundle-independent*: they never run the real ParCa
fit. The fingerprint tests exercise the AST-normalization primitive and the
content-key composition directly; ``resolve_or_build`` is driven with a tiny fake
``build_fn`` that writes a marker; ``open_and_validate`` is driven against a real
(but trivial) parameter DB written by Task 2's ``write_param_db``.
"""
from __future__ import annotations

from pathlib import Path

import duckdb
import pytest

from viva_ecoli_core.paramdb.fingerprint import (
    fit_content_key,
    normalized_source_hash,
)
from viva_ecoli_core.paramdb.resolve import (
    ParamDBMissingConfigs,
    ParamDBSchemaMismatch,
    open_and_validate,
    resolve_or_build,
)
from viva_ecoli_core.paramdb.schema import DB_FILENAME
from viva_ecoli_core.paramdb.writer import write_param_db


# --- fingerprint: AST-normalized source hash -------------------------------
def test_normalized_source_hash_ignores_comments_and_docstrings():
    base = "def f(x):\n    return x + 1\n"
    with_comment = (
        "def f(x):\n"
        "    # add one to x\n"
        "    return x + 1  # trailing comment\n"
    )
    with_docstring = (
        '"""Module docstring that should not matter."""\n'
        "def f(x):\n"
        '    """Function docstring that should not matter."""\n'
        "    return x + 1\n"
    )
    h_base = normalized_source_hash(base)
    assert h_base == normalized_source_hash(with_comment)
    assert h_base == normalized_source_hash(with_docstring)

    # A real code change (the constant 1 -> 2) must hash differently.
    changed = "def f(x):\n    return x + 2\n"
    assert normalized_source_hash(changed) != h_base


# --- content key: determinism + order-independence -------------------------
_TOOLS = {"numpy": "1.0.0", "scipy": "1.0.0"}
_BASE_BP = {
    "mode": "fast",
    "rnaseq_source": "reference",
    "rnaseq_cross_fill": True,
    "condition": None,
    "fixed_media": None,
    "seed": 0,
    "n_seeds": 10,
    "allow_partial_fit": False,
    "new_genes": "off",
    "growth_law_mode": "emergent",
    "emergent_growth_ema": "0.05",
    "env_n_seeds": "10",
}


def test_key_deterministic_and_order_independent():
    bp1 = dict(_BASE_BP)
    # Same content, different insertion order.
    bp2 = {k: _BASE_BP[k] for k in reversed(list(_BASE_BP))}
    k1 = fit_content_key(bp1, tool_versions=_TOOLS)
    assert k1 == fit_content_key(bp1, tool_versions=_TOOLS)  # deterministic
    assert k1 == fit_content_key(bp2, tool_versions=_TOOLS)  # order-independent


@pytest.mark.parametrize(
    "key,newval",
    [
        ("mode", "full"),
        ("rnaseq_source", "experimental"),
        ("rnaseq_cross_fill", False),
        ("seed", 1),
        ("n_seeds", 20),
        ("allow_partial_fit", True),
        ("new_genes", "my_strain"),          # strain identity
        ("growth_law_mode", "fitted"),       # env-driven
        ("emergent_growth_ema", "0.1"),      # env-driven
        ("env_n_seeds", "20"),               # env-driven
    ],
)
def test_key_changes_on_each_numeric_input(key, newval):
    k0 = fit_content_key(_BASE_BP, tool_versions=_TOOLS)
    bp = {**_BASE_BP, key: newval}
    assert fit_content_key(bp, tool_versions=_TOOLS) != k0, (
        f"changing {key!r} did not change the content key"
    )


def test_key_changes_on_tool_version():
    k0 = fit_content_key(_BASE_BP, tool_versions=_TOOLS)
    k1 = fit_content_key(_BASE_BP, tool_versions={**_TOOLS, "numpy": "2.0.0"})
    assert k0 != k1


def test_key_changes_on_fit_env_var(monkeypatch):
    """A fit-shaping env var the source-hash closure cannot see
    (``VIVA_ECOLI_CORE_REALIZED_TRANSLATION``, read INSIDE the fit) must move
    the key across its three regimes: unset, truthy, and ``"empirical"``.
    """
    bp = {"mode": "fast", "seed": 0}

    monkeypatch.delenv("VIVA_ECOLI_CORE_REALIZED_TRANSLATION", raising=False)
    k_unset = fit_content_key(bp, tool_versions=_TOOLS)

    monkeypatch.setenv("VIVA_ECOLI_CORE_REALIZED_TRANSLATION", "1")
    k_truthy = fit_content_key(bp, tool_versions=_TOOLS)

    monkeypatch.setenv("VIVA_ECOLI_CORE_REALIZED_TRANSLATION", "empirical")
    k_empirical = fit_content_key(bp, tool_versions=_TOOLS)

    assert len({k_unset, k_truthy, k_empirical}) == 3


# --- store / resolve_or_build ----------------------------------------------
def _write_artifact(target_dir):
    """Tiny but REAL full artifact (resolve_or_build now splits it into a shared
    base + thin overlay, which reads the DB)."""
    write_param_db({"cfg": {"x": 1}}, target_dir)
    Path(target_dir, "chassis.pkl").write_bytes(__import__("pickle").dumps(__import__("types").SimpleNamespace(condition="basal")))


def test_resolve_hit_and_miss(tmp_path):
    calls: list[str] = []

    def build_fn(target_dir):
        calls.append(str(target_dir))
        # A trivial marker DB — resolve uses the DB file as the completeness
        # marker; we never run the real fit here.
        _write_artifact(target_dir)

    bp = {"mode": "fast", "seed": 0}

    d1 = resolve_or_build(bp, build_fn, store_root=tmp_path)
    assert len(calls) == 1                      # miss -> built once
    assert (Path(d1) / "base_ref.json").exists()

    d2 = resolve_or_build(bp, build_fn, store_root=tmp_path)
    assert len(calls) == 1                      # hit -> build_fn NOT called again
    assert Path(d1) == Path(d2)

    # A different fit (different params) is a miss and builds a distinct dir.
    d3 = resolve_or_build({"mode": "full", "seed": 0}, build_fn,
                          store_root=tmp_path)
    assert len(calls) == 2
    assert Path(d3) != Path(d1)


# --- open-time validation --------------------------------------------------
def _write_trivial_db(out_dir, config_names):
    configs = {name: {"x": i} for i, name in enumerate(config_names)}
    return write_param_db(configs, out_dir)


def test_open_validation_rejects_schema_bump_and_missing_required(tmp_path):
    # A complete, schema-current DB validates and reads back.
    good = _write_trivial_db(tmp_path / "good",
                             ["ecoli-mass-listener", "ecoli-metabolism"])
    reader = open_and_validate(good)
    assert {"ecoli-mass-listener", "ecoli-metabolism"}.issubset(
        set(reader.config_names()))

    # Tamper the recorded schema version -> ParamDBSchemaMismatch.
    con = duckdb.connect(str(Path(good) / DB_FILENAME))
    try:
        con.execute("UPDATE meta SET schema_version = schema_version + 1")
    finally:
        con.close()
    with pytest.raises(ParamDBSchemaMismatch):
        open_and_validate(good)

    # Drop a required config -> ParamDBMissingConfigs.
    missing = _write_trivial_db(tmp_path / "missing", ["ecoli-mass-listener"])
    with pytest.raises(ParamDBMissingConfigs):
        open_and_validate(missing)
