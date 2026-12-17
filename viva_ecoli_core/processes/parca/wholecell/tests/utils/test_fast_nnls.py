"""
Test the fast nonnegative least squares (NNLS) utils function

        cd wcEcoli
        pytest wholecell/tests/utils/test_fast_nnls.py
"""

from viva_ecoli_core.processes.parca.wholecell.utils.fast_nonnegative_least_squares import fast_nnls

import numpy as np
import numpy.testing as npt
from scipy import sparse
from scipy.optimize import nnls
import unittest
import time

# Silence Sphinx autodoc warning
unittest.TestCase.__module__ = "unittest"


def time_this(code_to_measure):
    """
    Time the execution of code_to_measure() and return elapsed time in
    fractional seconds.
    """
    elapsed_start = time.monotonic()
    code_to_measure()
    elapsed_end = time.monotonic()

    elapsed_time = elapsed_end - elapsed_start
    return elapsed_time


class Test_fast_nnls(unittest.TestCase):
    def setUp(self):
        self.default_array_size = 10
        np.random.seed(0)

    def test_return_value_dimensions(self):
        """
        Test that return values have the correct dimensions.
        """
        m = 5
        n = 3
        A = np.random.rand(m, n)
        b = np.random.rand(m)

        x, r = fast_nnls(A, b)
        assert x.shape == (n,)
        assert b.shape == (m,)

    def test_type_error(self):
        """
        Test that arguments with wrong array types or dimensions raise
        TypeError exceptions.
        """
        m = 5
        n = 3
        A = np.random.rand(m, n)
        sA = sparse.csr_matrix(A)
        A_wrongdim = np.random.rand(m)
        b = np.random.rand(m)
        sb = sparse.csr_matrix(b)
        b_wrongsize = np.random.rand(n)

        with self.assertRaisesRegex(TypeError, r"two-dimensional"):
            fast_nnls(A_wrongdim, b)
        with self.assertRaisesRegex(TypeError, r"one-dimensional"):
            fast_nnls(A, sb)
        with self.assertRaisesRegex(TypeError, r"one-dimensional"):
            fast_nnls(sA, sb)
        with self.assertRaisesRegex(TypeError, r"Dimensions of"):
            fast_nnls(sA, b_wrongsize)

    def test_identity_matrix(self):
        """
        Test fast_nnls with an identity matrix A returns an array x that is
        equivalent to b.
        """
        A = np.eye(self.default_array_size)
        b = np.random.rand(self.default_array_size)
        x, r = fast_nnls(A, b)

        npt.assert_array_equal(x, b)
        npt.assert_array_equal(r, np.zeros(self.default_array_size))

    def test_full_sparse_equivalence(self):
        """
        Test if function returns same values for full and sparse matrix A's.
        """
        A = np.random.rand(self.default_array_size, self.default_array_size)
        sA = sparse.csr_matrix(A)
        b = np.random.rand(self.default_array_size)

        x1, r1 = fast_nnls(A, b)
        x2, r2 = fast_nnls(sA, b)

        npt.assert_array_equal(x1, x2)
        npt.assert_array_almost_equal(r1, r2)

    def test_reproducibility(self):
        """
        Test reproducibility of fast_nnls outputs.
        """
        A = np.random.rand(self.default_array_size, self.default_array_size)
        b = np.random.rand(self.default_array_size)

        x1, r1 = fast_nnls(A, b)
        x2, r2 = fast_nnls(A, b)

        npt.assert_array_equal(x1, x2)
        npt.assert_array_equal(r1, r2)

    def test_equilvalence_to_nnls(self):
        """
        Test fast_nnls returns the same norm of the residual as scipy nnls for a
        random matrix A.
        """
        A = np.random.rand(self.default_array_size, self.default_array_size)
        b = np.random.rand(self.default_array_size)

        _, rnorm_slow = nnls(A, b)
        _, r = fast_nnls(A, b)

        rnorm_fast = np.linalg.norm(r)

        self.assertAlmostEqual(rnorm_slow, rnorm_fast)

    def test_zero_column(self):
        """
        Test fast_nnls returns a solution with a value of zero in the index
        corresponding to a column of zeros in matrix A.
        """
        A = np.random.rand(self.default_array_size, self.default_array_size)
        b = np.random.rand(self.default_array_size)

        for i in range(A.shape[1]):
            A_copy = A.copy()
            A_copy[:, i] = 0
            x, _ = fast_nnls(A_copy, b)

            assert x[i] == 0

    # ------------------------------------------------------------------
    # cost: deterministic, least-transcriptional-cost resolution of the
    # under-determined cistron -> transcription-unit map
    # (vivarium-collective/v2ecoli#969)
    # ------------------------------------------------------------------

    def _rpobc_like_block(self):
        """
        A minimal under-determined operon block like rplKAJL / rplJL / rpoBC:
        two cistrons (rpoB, rpoC) are carried by both a short TU (rpoBC) and a
        long TU (rplL-rpoBC); rplL is carried by the long TU and a TU of its own.
        rows = cistrons (rpoB, rpoC, rplL); cols = TUs (short, long, rplL).
        The split between the short and long TU is a free degree of freedom.
        """
        A = np.array(
            [
                [1.0, 1.0, 0.0],  # rpoB: short TU + long TU
                [1.0, 1.0, 0.0],  # rpoC: short TU + long TU
                [0.0, 1.0, 1.0],  # rplL: long TU + rplL TU
            ]
        )
        return A

    def test_cost_none_is_identity(self):
        """cost=None reproduces the original solve exactly."""
        A = self._rpobc_like_block()
        b = np.array([1.0, 1.0, 1.0])
        x0, r0 = fast_nnls(A, b)
        x1, r1 = fast_nnls(A, b, cost=None)
        npt.assert_array_equal(x0, x1)
        npt.assert_array_equal(r0, r1)

    def test_cost_prefers_cheap_support_without_hurting_residual(self):
        """
        With the long TU made expensive, the least-cost solution moves rpoBC onto
        the short TU + rplL TU, reproducing the cistron levels exactly (equal
        residual, zero fit cost).
        """
        A = self._rpobc_like_block()
        b = np.array([1.0, 1.0, 1.0])
        cost = np.array([1.0, 10.0, 1.0])  # the long TU (col 1) is costly
        x, r = fast_nnls(A, b, cost=cost)
        self.assertEqual(x[1], 0.0)  # long TU carries nothing
        self.assertGreater(x[0], 0.0)  # short TU expressed
        self.assertGreater(x[2], 0.0)  # rplL TU expressed
        npt.assert_array_almost_equal(r, np.zeros(3))  # same (zero) residual
        # and no worse than the plain NNLS residual
        _, r_plain = fast_nnls(A, b)
        self.assertLessEqual(np.linalg.norm(r), np.linalg.norm(r_plain) + 1e-9)

    def test_cost_choice_follows_the_cost_vector(self):
        """The selected support is driven by cost, not by NNLS's arbitrary vertex."""
        A = self._rpobc_like_block()
        b = np.array([1.0, 1.0, 1.0])
        x_long_cheap, _ = fast_nnls(A, b, cost=np.array([10.0, 1.0, 10.0]))
        self.assertGreater(x_long_cheap[1], 0.0)  # long TU now preferred
        x_long_dear, _ = fast_nnls(A, b, cost=np.array([1.0, 10.0, 1.0]))
        self.assertEqual(x_long_dear[1], 0.0)  # long TU avoided

    def test_cost_gives_consistent_support_across_conditions(self):
        """
        Two conditions (basal; with-amino-acids with rpoBC repressed, rplL
        unchanged) select the SAME transcription units under a fixed cost — the
        invariant #969 asks for (no TU expressed in some conditions and not
        others), achieved deterministically without any reference.
        """
        A = self._rpobc_like_block()
        cost = np.array([1.0, 10.0, 1.0])
        x_basal, _ = fast_nnls(A, np.array([1.0, 1.0, 1.0]), cost=cost)
        x_with_aa, _ = fast_nnls(A, np.array([0.6, 0.6, 1.0]), cost=cost)
        npt.assert_array_equal(x_basal > 0, x_with_aa > 0)
        self.assertEqual(x_basal[1], 0.0)
        self.assertEqual(x_with_aa[1], 0.0)

    def test_cost_wrong_shape_raises(self):
        A = self._rpobc_like_block()
        b = np.array([1.0, 1.0, 1.0])
        with self.assertRaisesRegex(TypeError, r"cost"):
            fast_nnls(A, b, cost=np.array([1.0, 1.0]))

    def test_cost_reproducible(self):
        A = self._rpobc_like_block()
        b = np.array([1.0, 1.0, 1.0])
        cost = np.array([1.0, 10.0, 1.0])
        x1, r1 = fast_nnls(A, b, cost=cost)
        x2, r2 = fast_nnls(A, b, cost=cost)
        npt.assert_array_equal(x1, x2)
        npt.assert_array_equal(r1, r2)

    def test_improved_performance(self):
        """
        Test fast_nnls is faster than nnls for sparse arrays that can be
        decomposed into multiple nnls problems.
        """
        # Decomposable array
        A = np.array(
            [
                [1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
                [1, 0, 1, 0, 0, 0, 0, 0, 0, 0],
                [0, 1, 1, 0, 0, 0, 0, 0, 0, 0],
                [0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
                [0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
                [0, 0, 0, 0, 0, 1, 1, 0, 0, 0],
                [0, 0, 0, 0, 0, 1, 1, 1, 0, 0],
                [0, 0, 0, 0, 0, 0, 1, 1, 0, 0],
                [0, 0, 0, 0, 0, 0, 0, 1, 1, 0],
                [0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
            ]
        )
        b = np.random.rand(10)

        time_slow = time_this(lambda: nnls(A, b))
        time_fast = time_this(lambda: fast_nnls(A, b))

        self.assertLess(time_slow, time_fast)
