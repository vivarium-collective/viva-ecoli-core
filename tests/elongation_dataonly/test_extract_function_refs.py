"""Task 3 -- the three ``_function``-ref calculators are pure, data-fed library functions.

Differential: each reproduces its committed Task-1 oracle (captured from the original
registry-resolved callable) when fed the live config data block.
"""
import numpy as np
import pytest

from .conftest import build_aa_rich_elongation, load_oracle


@pytest.fixture(scope="module")
def proc(aa_rich_bundle):
    _, p = build_aa_rich_elongation(aa_rich_bundle)
    return p


def test_config_data_has_no_function_marker(proc):
    for k in ("make_elongation_rates", "elong_rate_by_ppgpp", "get_pathway_enzyme_counts_per_aa"):
        d = proc.parameters[k]
        assert isinstance(d, dict) and "_function" not in d, k


def test_make_elongation_rates_matches_oracle(proc):
    from viva_ecoli_core.library.elongation_rates import make_elongation_rates

    o = load_oracle("make_elongation_rates")
    rs = np.random.RandomState()
    rs.set_state(("MT19937", o["in__random_state__mt_key"], int(o["in__random_state__mt_pos"]),
                  int(o["in__random_state__mt_has_gauss"]),
                  float(o["in__random_state__mt_cached_gaussian"])))
    out = make_elongation_rates(
        proc.parameters["make_elongation_rates"], rs, float(o["in__base"]),
        float(o["in__time_step"]), bool(o["in__variable_elongation"]))
    np.testing.assert_array_equal(out, o["out__rates"])


def test_elong_rate_by_ppgpp_matches_oracle(proc):
    from viva_ecoli_core.library.elongation_rates import elong_rate_by_ppgpp
    from viva_ecoli_core.types.quantity import ureg

    o = load_oracle("elong_rate_by_ppgpp")
    conc = float(o["in__ppgpp_conc"]) * ureg(str(o["in__ppgpp_conc__unit"]))
    out = elong_rate_by_ppgpp(proc.parameters["elong_rate_by_ppgpp"], conc, int(o["in__base_rate"]))
    assert str(out.units) == str(o["out__rate__unit"]) or out.to(str(o["out__rate__unit"]))
    np.testing.assert_allclose(out.to(str(o["out__rate__unit"])).magnitude,
                               float(o["out__rate"]), rtol=1e-12, atol=0)


def test_get_pathway_enzyme_counts_per_aa_matches_oracle(proc):
    from viva_ecoli_core.library.aa_supply import get_pathway_enzyme_counts_per_aa

    o = load_oracle("get_pathway_enzyme_counts_per_aa")
    fwd, rev = get_pathway_enzyme_counts_per_aa(
        o["in__enzyme_counts"],
        proc.parameters["get_pathway_enzyme_counts_per_aa"]["enzyme_to_amino_acid_fwd"],
        proc.parameters["get_pathway_enzyme_counts_per_aa"]["enzyme_to_amino_acid_rev"])
    np.testing.assert_array_equal(fwd, o["out__counts_per_aa_fwd"])
    np.testing.assert_array_equal(rev, o["out__counts_per_aa_rev"])


def test_pure_functions_need_no_bundle():
    from viva_ecoli_core.library.aa_supply import get_pathway_enzyme_counts_per_aa
    from viva_ecoli_core.library.elongation_rates import make_elongation_rates

    f, r = get_pathway_enzyme_counts_per_aa(np.array([1, 2]), [[1, 0], [0, 1]], [[2, 0], [0, 2]])
    np.testing.assert_array_equal(f, [1, 2])
    np.testing.assert_array_equal(r, [2, 4])
    d = {"n_monomers": 3, "ribosomal_protein_indexes": [0], "max_elongation_rate": 20}
    out = make_elongation_rates(d, np.random.RandomState(0), 10, 1.0, True)
    assert out.shape == (3,) and out[0] == 20 and out[1] == 10
