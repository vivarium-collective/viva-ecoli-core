"""Task 4 -- amino_acid_synthesis/import/export are pure, data-fed wrappers over the JIT kernels.

REQUIRED differential (the primary gate; basal parity cannot see import/export): each wrapper
reproduces its committed AA-rich oracle (import/export NON-ZERO) from the oracle's captured
inputs + the config data block the getter surfaces.
"""
import numpy as np
import pytest

from .conftest import build_aa_rich_elongation, load_oracle

KEYS = ("amino_acid_synthesis", "amino_acid_import", "amino_acid_export")

# field -> dtype the JIT kernel expects (float64 params; int64 stoich/count matrices that the
# kernel itself casts to float64 for the matmul).
EXPECTED = {
    "amino_acid_synthesis": {
        "aa_upstream_kms": np.float64, "aa_kis": np.float64, "aa_reverse_kms": np.float64,
        "aa_degradation_kms": np.float64, "aa_forward_stoich": np.float64,
        "aa_kcats_fwd": np.float64, "aa_reverse_stoich": np.float64, "aa_kcats_rev": np.float64},
    "amino_acid_import": {
        "aa_import_kis": np.float64, "aa_to_importers_matrix": np.int64,
        "import_kcats_per_aa": np.float64, "max_specific_import_rates": np.float64},
    "amino_acid_export": {
        "aa_to_exporters_matrix": np.int64, "export_kcats_per_aa": np.float64,
        "aa_export_kms": np.float64},
}


@pytest.fixture(scope="module")
def proc(aa_rich_bundle):
    _, p = build_aa_rich_elongation(aa_rich_bundle)
    return p


def _dry_mass_fg(o):
    assert "fg" in str(o["in__dry_mass__unit"])
    return float(o["in__dry_mass"])


def test_config_holds_plain_data_not_bound_methods(proc):
    for k in KEYS:
        d = proc.parameters[k]
        assert isinstance(d, dict) and not callable(d), k


@pytest.mark.parametrize("key", KEYS)
def test_surfaced_fields_dtype_and_storability(proc, key):
    d = proc.parameters[key]
    assert set(d) == set(EXPECTED[key])
    for f, dt in EXPECTED[key].items():
        a = d[f]
        assert isinstance(a, np.ndarray), f
        assert a.dtype == np.dtype(dt), (f, a.dtype)
        assert a.dtype != object  # DB store rejects object/ragged arrays
        assert not np.isnan(a.astype(float)).any(), f  # inf (no-inhibition KI) is legitimate


def test_no_ragged_fields_so_padding_not_needed(proc):
    # every surfaced field is already rectangular & numeric: nothing to pad+lengths.
    for k in KEYS:
        for f, a in proc.parameters[k].items():
            assert a.dtype.kind in "fi" and a.ndim in (1, 2), (k, f)


def test_synthesis_matches_oracle_exact(proc):
    from viva_ecoli_core.library.aa_supply import amino_acid_synthesis

    o = load_oracle("amino_acid_synthesis")
    syn, fwd, loss = amino_acid_synthesis(
        proc.parameters["amino_acid_synthesis"], o["in__counts_per_aa_fwd"],
        o["in__counts_per_aa_rev"], o["in__aa_conc_molar"])
    np.testing.assert_allclose(syn, o["out__synthesis"], rtol=1e-12, atol=0)
    np.testing.assert_allclose(fwd, o["out__forward_fraction"], rtol=1e-12, atol=0)
    np.testing.assert_allclose(loss, o["out__loss_fraction"], rtol=1e-12, atol=0)
    np.testing.assert_array_equal(syn, o["out__synthesis"])  # same kernel, same data: bitwise


def test_import_matches_oracle_exact_and_nonzero(proc):
    from viva_ecoli_core.library.aa_supply import amino_acid_import

    o = load_oracle("amino_acid_import")
    out = amino_acid_import(
        proc.parameters["amino_acid_import"], o["in__aa_in_media"], _dry_mass_fg(o),
        o["in__aa_conc_molar"], o["in__importer_counts"], bool(o["in__mechanistic_uptake"]))
    assert np.any(o["out__import_rates"] != 0), "oracle must be the non-zero AA-rich regime"
    np.testing.assert_array_equal(out, o["out__import_rates"])


def test_export_matches_oracle_exact_and_nonzero(proc):
    from viva_ecoli_core.library.aa_supply import amino_acid_export

    o = load_oracle("amino_acid_export")
    out = amino_acid_export(
        proc.parameters["amino_acid_export"], o["in__exporter_counts"],
        o["in__aa_conc_molar"], bool(o["in__mechanistic_uptake"]))
    assert np.any(o["out__export_rates"] != 0), "oracle must be the non-zero AA-rich regime"
    np.testing.assert_array_equal(out, o["out__export_rates"])


def test_unit_conversion_factor_is_molar_per_micromolar(proc):
    assert proc.charging_params["unit_conversion"] == pytest.approx(1e-6, rel=0, abs=0) \
        or np.isclose(proc.charging_params["unit_conversion"], 1e-6, rtol=1e-12)


def test_micromolar_vs_molar_drift_guard(proc):
    """A uM-magnitude concentration fed to the mol/L kernels is a 1e6 error (#830 class)."""
    from viva_ecoli_core.library.aa_supply import (
        amino_acid_export, amino_acid_import, amino_acid_synthesis)

    uc = proc.charging_params["unit_conversion"]
    # synthesis
    o = load_oracle("amino_acid_synthesis")
    d = proc.parameters["amino_acid_synthesis"]
    c_uM = o["in__aa_conc_molar"] / uc
    ok = amino_acid_synthesis(d, o["in__counts_per_aa_fwd"], o["in__counts_per_aa_rev"], c_uM * uc)
    np.testing.assert_allclose(ok[0], o["out__synthesis"], rtol=1e-12, atol=0)
    bad = amino_acid_synthesis(d, o["in__counts_per_aa_fwd"], o["in__counts_per_aa_rev"], c_uM)
    assert not np.allclose(bad[0], o["out__synthesis"], rtol=1e-2, atol=0)
    # import
    o = load_oracle("amino_acid_import")
    d = proc.parameters["amino_acid_import"]
    c_uM = o["in__aa_conc_molar"] / uc
    args = (o["in__aa_in_media"], _dry_mass_fg(o))
    tail = (o["in__importer_counts"], True)
    ok = amino_acid_import(d, *args, c_uM * uc, *tail)
    np.testing.assert_allclose(ok, o["out__import_rates"], rtol=1e-12, atol=0)
    bad = amino_acid_import(d, *args, c_uM, *tail)
    assert not np.allclose(bad, o["out__import_rates"], rtol=1e-2, atol=0)
    # export
    o = load_oracle("amino_acid_export")
    d = proc.parameters["amino_acid_export"]
    c_uM = o["in__aa_conc_molar"] / uc
    ok = amino_acid_export(d, o["in__exporter_counts"], c_uM * uc, True)
    np.testing.assert_allclose(ok, o["out__export_rates"], rtol=1e-12, atol=0)
    bad = amino_acid_export(d, o["in__exporter_counts"], c_uM, True)
    assert not np.allclose(bad, o["out__export_rates"], rtol=1e-2, atol=0)


def test_legacy_bound_methods_are_converted_to_data():
    """Legacy bundles carry the trio as live ``Metabolism`` bound methods."""
    from viva_ecoli_core.core import _unwrap_legacy_function_refs
    from viva_ecoli_core.library import aa_supply

    class FakeMet:
        pass

    m = FakeMet()
    for k, fields in EXPECTED.items():
        for f, dt in fields.items():
            setattr(m, f, np.ones((3, 3), dtype=dt))
    m.amino_acid_synthesis = lambda: None  # bound-method stand-in below
    import types
    cfg = {k: types.MethodType(lambda self: None, m) for k in KEYS}
    _unwrap_legacy_function_refs(cfg)
    for k in KEYS:
        assert isinstance(cfg[k], dict) and set(cfg[k]) == set(EXPECTED[k]), k
    # idempotent
    before = {k: dict(v) for k, v in cfg.items()}
    _unwrap_legacy_function_refs(cfg)
    assert all(cfg[k].keys() == before[k].keys() for k in KEYS)
