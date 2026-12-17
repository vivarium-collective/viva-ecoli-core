"""
Faster implementation of nonnegative least squares.
"""

import numpy as np
from scipy.optimize import linprog, nnls


def fast_nnls(A, b, cost=None):
    """
    Faster implementation of the nonnegative least squares algorithm, which
    returns a nonnegative vector x that minimizes ||Ax - b||_2. This function
    utilizes the property that both matrix A and vector b can be divided into
    matrices and vectors that each form a smaller nonnegative least squares
    problem, which can each be solved independently and the solutions later
    concatenated to yield the full vector x. Argument A can given as either a
    full numpy array or a scipy sparse matrix.

    Args:
            A: np.ndarray or scipy.sparse.csr.csr_matrix of size (M, N)
            b: numpy.ndarray of size (M, )
            cost: optional non-negative array of size (N, ) giving a per-column
                    cost. When given, the NNLS solution is made UNIQUE and
                    DETERMINISTIC on under-determined subproblems by selecting,
                    among all non-negative solutions that achieve the minimum
                    residual, the one of least total cost ``sum(cost * x)`` — a
                    small linear program solved on each multi-column subproblem's
                    minimum-residual face.

                    The cistron -> transcription-unit map is under-determined
                    wherever operons overlap (e.g. the rplKAJL / rplJL / rpoBC
                    block, where several TUs carry the same cistrons): plain NNLS
                    returns an arbitrary vertex that drifts between fitted
                    conditions, between the free / ppGpp-bound solves, and across
                    numpy/scipy/BLAS builds, which can leave an RNAP operon with
                    no free-RNAP expression (vivarium-collective/v2ecoli#969).
                    Passing transcript lengths as ``cost`` resolves the ambiguity
                    by biological parsimony — the fewest nucleotides of RNA
                    synthesized to achieve the required cistron abundances — which
                    is deterministic, needs no reference, and avoids expressing a
                    cistron from a long transcript on which many copies never
                    finish. ``cost=None`` reproduces the original behaviour exactly.
    Returns:
            x: numpy.ndarray of size (N, ), the solution to the NNLS problem.
            r: numpy.ndarray of size (M, ), the residual vector (Ax - b) of the NNLS
                    problem.
    """
    if cost is not None:
        cost = np.asarray(cost, dtype=float).ravel()
        if cost.shape != (A.shape[1],):
            raise TypeError(
                "cost must be a one-dimensional array matching the number of "
                "columns of A."
            )
    # Check input types and dimensions
    if A.ndim != 2:
        raise TypeError(
            "Input array A must be a two-dimensional numpy ndarray or sparse csr_matrix"
        )
    elif not isinstance(b, np.ndarray) or b.ndim != 1:
        raise TypeError("Input array b must be a one-dimensional ndarray.")
    elif A.shape[0] != len(b):
        raise TypeError("Dimensions of input arrays A and b do not match.")

    # Divide matrix A into smaller submatrices
    A_nonzero_row_indexes, A_nonzero_column_indexes = A.nonzero()

    visited_row_indexes = set()
    visited_column_indexes = set()
    submatrix_indexes = []

    def column_DFS(index, all_row_indexes, all_column_indexes):
        """
        Recursive function to look for columns and rows in matrix A that should
        be grouped into the same NNLS problem.
        """
        visited_column_indexes.add(index)
        all_column_indexes.append(index)

        for i in A_nonzero_row_indexes[A_nonzero_column_indexes == index]:
            if i not in visited_row_indexes:
                row_DFS(i, all_row_indexes, all_column_indexes)

    def row_DFS(index, all_row_indexes, all_column_indexes):
        """
        Recursive function to look for columns and rows in matrix A that should
        be grouped into the same NNLS problem.
        """
        visited_row_indexes.add(index)
        all_row_indexes.append(index)

        for i in A_nonzero_column_indexes[A_nonzero_row_indexes == index]:
            if i not in visited_column_indexes:
                column_DFS(i, all_row_indexes, all_column_indexes)

    # Loop through each column of matrix A
    for column_index in range(A.shape[1]):
        # Search for columns and rows that can be grouped into a single NNLS
        # problem as the given column
        if column_index not in visited_column_indexes:
            submatrix_row_indexes = []
            submatrix_column_indexes = []
            column_DFS(column_index, submatrix_row_indexes, submatrix_column_indexes)

            if len(submatrix_row_indexes) > 0:
                submatrix_indexes.append(
                    (
                        np.array(submatrix_row_indexes),
                        np.array(submatrix_column_indexes),
                    )
                )

    # Initialize x
    x = np.zeros(A.shape[1])

    # Solve NNLS for each subproblem identified above
    for row_indexes, column_indexes in submatrix_indexes:
        if len(row_indexes) == 1 and len(column_indexes) == 1:
            x[column_indexes] = max(0, b[row_indexes])
        else:
            # Build a full submatrix A for each subproblem
            submatrix = np.zeros((len(row_indexes), len(column_indexes)))
            mask = np.isin(A_nonzero_row_indexes, row_indexes)
            for i, j in zip(
                A_nonzero_row_indexes[mask], A_nonzero_column_indexes[mask]
            ):
                submatrix[
                    np.where(row_indexes == i)[0][0],
                    np.where(column_indexes == j)[0][0],
                ] = A[i, j]

            # Solve the subproblem
            x_subproblem, _ = nnls(submatrix, b[row_indexes])

            # Make the solution deterministic on under-determined subproblems by
            # picking the least-cost solution on the minimum-residual face (see
            # cost). Constrain to the residual face via the achievable target
            # ``submatrix @ x_subproblem`` so the linear program cannot trade fit
            # quality for cost.
            if cost is not None and len(column_indexes) > 1:
                sub_cost = cost[column_indexes]
                achievable = submatrix.dot(x_subproblem)
                lp = linprog(
                    c=sub_cost,
                    A_eq=submatrix,
                    b_eq=achievable,
                    bounds=[(0, None)] * len(column_indexes),
                    method="highs",
                )
                if lp.success:
                    x_subproblem = np.maximum(lp.x, 0.0)

            x[column_indexes] = x_subproblem

    assert np.all(x >= 0)

    # Calculate residuals vector
    r = A.dot(x) - b

    return x, r
