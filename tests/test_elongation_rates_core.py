"""Unit tests for the shared ribosome/RNA elongation-rate core.

The ribosome (``library.elongation_rates.make_elongation_rates``) and RNA
(``library.transcription.make_elongation_rates``) calculators had byte-identical
arithmetic differing only in their data-dict key names. They now delegate to one
pure core; these tests pin the core's behaviour and prove each public adapter
stays equivalent (so the dedup is behaviour-neutral).
"""
import numpy as np

from viva_ecoli_core.library.elongation_rates import (
    make_elongation_rates_core, make_elongation_rates as ribosome_rates,
)
from viva_ecoli_core.library import transcription


def test_core_amplifies_indexes_when_variable_enabled():
    # base*dt = 2 everywhere, ceiling*dt = 10 at the amplified indexes; both are
    # exact integers so stochastic rounding is the identity.
    r = make_elongation_rates_core(
        size=5, amplified_indexes=[1, 3], base=2.0, ceiling=10.0, time_step=1,
        random=np.random.RandomState(0), variable_elongation=True)
    assert r.dtype == np.int64
    assert np.array_equal(r, [2, 10, 2, 10, 2])


def test_core_does_not_amplify_when_disabled():
    r = make_elongation_rates_core(
        size=5, amplified_indexes=[1, 3], base=2.0, ceiling=10.0, time_step=1,
        random=np.random.RandomState(0), variable_elongation=False)
    assert np.array_equal(r, [2, 2, 2, 2, 2])


def test_ribosome_adapter_equivalent_to_core():
    data = {"n_monomers": 5, "ribosomal_protein_indexes": [1, 3],
            "max_elongation_rate": 10.0}
    got = ribosome_rates(data, np.random.RandomState(7), 2.0, 1,
                         variable_elongation=True)
    want = make_elongation_rates_core(
        size=5, amplified_indexes=[1, 3], base=2.0, ceiling=10.0, time_step=1,
        random=np.random.RandomState(7), variable_elongation=True)
    assert np.array_equal(got, want)


def test_rna_adapter_equivalent_to_core():
    data = {"n_TUs": 5, "rRNA_indexes": [1, 3],
            "stable_RNA_elongation_rate": 10.0}
    got = transcription.make_elongation_rates(data, np.random.RandomState(7), 2.0, 1,
                                              variable_elongation=True)
    want = make_elongation_rates_core(
        size=5, amplified_indexes=[1, 3], base=2.0, ceiling=10.0, time_step=1,
        random=np.random.RandomState(7), variable_elongation=True)
    assert np.array_equal(got, want)
