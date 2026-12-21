"""Guard: fast_nnls ``cost=`` picks the minimum-transcriptional-cost vertex (v2ecoli #969/#984).

Resolves the under-determined cistron->TU fit (rpoBC TU-vs-TU degeneracy) by least total
cost on the minimum-residual face. Reverting the ``linprog`` block in
``processes/parca/wholecell/utils/fast_nonnegative_least_squares.py`` (or ignoring
``cost``) makes the selected vertex independent of cost, failing the swap assertions.
"""
import numpy as np
import numpy.testing as npt
import pytest
from scipy.optimize import nnls

from viva_ecoli_core.processes.parca.wholecell.utils.fast_nonnegative_least_squares import fast_nnls

# columns: [TU_long (cistrons a+b), TU_a, TU_b]; rows: cistrons a, b.
A = np.array([[1.0, 1.0, 0.0],
              [1.0, 0.0, 1.0]])
B = np.array([1.0, 1.0])
LONG_VERTEX = np.array([1.0, 0.0, 0.0])    # one long TU makes both cistrons
SPLIT_VERTEX = np.array([0.0, 1.0, 1.0])   # two short TUs; both have zero residual


def test_both_vertices_are_exact_fits():
    npt.assert_allclose(A @ LONG_VERTEX, B)
    npt.assert_allclose(A @ SPLIT_VERTEX, B)


def test_cost_selects_cheapest_vertex_either_way():
    # lengths: long TU = 3, short TUs = 1 each -> split costs 2 < long 3
    x, r = fast_nnls(A, B, cost=np.array([3.0, 1.0, 1.0]))
    npt.assert_allclose(x, SPLIT_VERTEX, atol=1e-9)
    npt.assert_allclose(r, 0, atol=1e-9)
    # make the long TU the cheap one -> the other vertex must be chosen
    x, r = fast_nnls(A, B, cost=np.array([1.0, 3.0, 3.0]))
    npt.assert_allclose(x, LONG_VERTEX, atol=1e-9)
    npt.assert_allclose(r, 0, atol=1e-9)


def test_cost_does_not_trade_residual_for_cost():
    # inconsistent target: cost must not pull the solution off the min-residual face
    b = np.array([1.0, 2.0])
    x0, _ = fast_nnls(A, b)
    x1, _ = fast_nnls(A, b, cost=np.array([0.0, 100.0, 100.0]))
    ref = np.linalg.norm(A @ x0 - b)
    assert np.linalg.norm(A @ x1 - b) == pytest.approx(ref, abs=1e-9)
    assert np.all(x1 >= 0)


def test_cost_none_is_plain_nnls_and_cost_is_validated():
    x, _ = fast_nnls(A, B)
    npt.assert_allclose(A @ x, B, atol=1e-9)      # still an exact fit (vertex arbitrary)
    xr, _ = nnls(A, B)
    npt.assert_allclose(x, xr, atol=1e-9)         # cost=None == original behaviour
    with pytest.raises(TypeError):
        fast_nnls(A, B, cost=np.ones(2))
