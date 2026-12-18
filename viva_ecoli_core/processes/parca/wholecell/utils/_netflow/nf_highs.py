"""
NetworkFlow's interface to the HiGHS linear-programming solver.

HiGHS (https://highs.dev, ``pip install highspy``) is a high-performance
open-source simplex / interior-point LP solver. It is typically several times
faster than GLPK on the FBA problems viva_ecoli_core solves every timestep and, because
the model is built once and only coefficients / bounds / costs change each tick,
HiGHS reuses its simplex basis for a warm start between solves.

This wrapper is a drop-in alternative to :class:`NetworkFlowGLPK`. It exposes
the same ``NetworkFlowProblemBase`` interface *and* the same post-solve cached
attributes that :mod:`viva_ecoli_core.library.fba_fast` reads directly:

* ``_flows`` - ordered dict mapping flow (column) name -> 0-based column index
* ``_materialIdxLookup`` - dict mapping material (row) name -> 0-based row index,
  ordered by sorted material name (identical ordering to GLPK's ``buildEqConst``)
* ``_col_primals`` - np.ndarray of column primal values (flux rates)
* ``_col_duals`` - np.ndarray of column dual values (reduced costs)
* ``_row_duals`` - np.ndarray of row dual values (shadow prices)

Only linear objectives are supported (HiGHS is an LP solver); construct with
``quadratic_objective=False``.
"""

from collections import defaultdict

import numpy as np
from scipy.sparse import coo_matrix
import highspy

from ._base import NetworkFlowProblemBase


# HiGHS treats this magnitude (and larger) as +/- infinity.
_HIGHS_INF = highspy.kHighsInf


def _to_highs_bound(value):
    """Clamp a possibly-infinite Python/numpy bound to HiGHS's infinity."""
    if value == np.inf or value >= _HIGHS_INF:
        return _HIGHS_INF
    if value == -np.inf or value <= -_HIGHS_INF:
        return -_HIGHS_INF
    return float(value)


class NetworkFlowHighs(NetworkFlowProblemBase):
    def __init__(self, quadratic_objective=False):
        if quadratic_objective:
            raise ValueError("Quadratic objective not supported for HiGHS")

        self._h = highspy.Highs()
        self._h.setOptionValue("output_flag", False)
        # Deterministic single-threaded simplex, matching GLPK's behaviour and
        # keeping the warm-started basis valid across per-tick coefficient edits.
        self._h.setOptionValue("threads", 1)
        self._h.setOptionValue("solver", "simplex")
        # The metabolism process re-solves a model that changes only in its
        # bounds / costs / a few coefficients each tick. Presolve rebuilds a
        # reduced problem from scratch on every run() and discards the retained
        # simplex basis, so it defeats warm-starting on this repeated-solve
        # workload. Turn it off so HiGHS warm-starts dual simplex from the
        # previous optimal basis; the robustness fallback re-enables it.
        self._h.setOptionValue("presolve", "off")

        self._n_vars = 0

        self._flows = {}  # flow name -> 0-based column index
        self._lb = {}  # flow name -> lower bound
        self._ub = {}  # flow name -> upper bound
        self._objective = {}  # flow name -> objective coefficient

        # material name -> list of (coefficient, column index); mirrors the GLPK
        # backend so getSMatrix() and coefficient updates behave identically.
        self._materialCoeffs = defaultdict(list)
        # (material, column index) -> position within self._materialCoeffs[material]
        self._coeffPosition = defaultdict(dict)
        self._materialIdxLookup = {}  # material name -> 0-based row index

        self._eqConstBuilt = False
        self._solved = False

        self.quadratic_objective = False
        self.inf = np.inf

        self._lowerBoundDefault = 0
        self._upperBoundDefault = self.inf

        # Populated by _solve().
        self._col_primals = None
        self._col_duals = None
        self._row_duals = None

    # -- variable (column) management ------------------------------------

    def _getVar(self, flow):
        if flow in self._flows:
            return self._flows[flow]
        if self._eqConstBuilt:
            raise ValueError(
                'Equality constraints already built. Unable to add new flow: "{}".'.format(
                    flow
                )
            )
        idx = len(self._flows)
        self._flows[flow] = idx
        self._lb[flow] = self._lowerBoundDefault
        self._ub[flow] = self._upperBoundDefault
        self._n_vars += 1
        return idx

    def setFlowMaterialCoeff(self, flow, material, coefficient):
        if self._eqConstBuilt:
            if material not in self._materialIdxLookup:
                raise ValueError("Invalid material: {}".format(material))
            if flow not in self._flows:
                raise ValueError("Invalid flow: {}".format(flow))

            colIdx = self._flows[flow]
            pos = self._coeffPosition[material][colIdx]
            old_coeff, _ = self._materialCoeffs[material][pos]
            self._materialCoeffs[material][pos] = (coefficient, colIdx)
            self._h.changeCoeff(
                self._materialIdxLookup[material], colIdx, float(coefficient)
            )
        else:
            idx = self._getVar(flow)
            pos = self._coeffPosition[material].get(idx)
            if pos is None:
                self._coeffPosition[material][idx] = len(self._materialCoeffs[material])
                self._materialCoeffs[material].append((coefficient, idx))
            else:
                # Duplicate (material, flow) before build: keep last-write-wins,
                # matching the additive overwrite semantics callers rely on.
                self._materialCoeffs[material][pos] = (coefficient, idx)

        self._solved = False

    def setFlowBounds(self, flow, lowerBound=None, upperBound=None):
        """Set the lower and/or upper bound for a flow (column)."""
        reset_bounds = False
        idx = self._getVar(flow)
        if lowerBound is not None and self._lb[flow] != lowerBound:
            self._lb[flow] = lowerBound
            # Prevent lb > ub when only the lower bound is supplied.
            if upperBound is None and self._lb[flow] > self._ub[flow]:
                self._ub[flow] = self._lb[flow]
            reset_bounds = True
        if upperBound is not None and self._ub[flow] != upperBound:
            self._ub[flow] = upperBound
            # Prevent lb > ub when only the upper bound is supplied.
            if lowerBound is None and self._lb[flow] > self._ub[flow]:
                self._lb[flow] = self._ub[flow]
            reset_bounds = True

        if reset_bounds:
            if self._eqConstBuilt:
                self._h.changeColBounds(
                    idx,
                    _to_highs_bound(self._lb[flow]),
                    _to_highs_bound(self._ub[flow]),
                )
            self._solved = False

    def setFlowObjectiveCoeff(self, flow, coefficient):
        idx = self._getVar(flow)
        self._objective[flow] = coefficient
        if self._eqConstBuilt:
            self._h.changeColCost(idx, float(coefficient))
        self._solved = False

    def getFlowObjectiveCoeff(self, flow):
        return self._objective[flow]

    # -- results ---------------------------------------------------------

    def getFlowRates(self, flows):
        if isinstance(flows, str):
            flows = (flows,)
        self._solve()
        return np.array(
            [
                self._col_primals[self._flows[flow]] if flow in self._flows else None
                for flow in flows
            ]
        )

    def getShadowPrices(self, materials):
        if not self._eqConstBuilt:
            raise RuntimeError(
                "Equality constraints not yet built. Finish construction of the problem before accessing dual values."
            )
        self._solve()
        return np.array(
            [
                self._row_duals[self._materialIdxLookup[material]]
                if material in self._materialIdxLookup
                else None
                for material in materials
            ]
        )

    def getReducedCosts(self, fluxNames):
        if not self._eqConstBuilt:
            raise RuntimeError(
                "Equality constraints not yet built. Finish construction of the problem before accessing dual values."
            )
        self._solve()
        return np.array(
            [
                self._col_duals[self._flows[fluxName]]
                if fluxName in self._flows
                else None
                for fluxName in fluxNames
            ]
        )

    def getObjectiveValue(self):
        self._solve()
        return self._h.getObjectiveValue()

    def getSMatrix(self):
        if not self._eqConstBuilt:
            raise RuntimeError(
                "Equality constraints not yet built. Finish construction of the problem before accessing S matrix."
            )
        A = np.zeros((len(self._materialCoeffs), len(self._flows)))
        for materialIdx, material in enumerate(sorted(self._materialCoeffs)):
            for coeff, colIdx in self._materialCoeffs[material]:
                A[materialIdx, colIdx] = coeff
        return A

    def getFlowNames(self):
        if not self._eqConstBuilt:
            raise RuntimeError(
                "Equality constraints not yet built. Finish construction of the problem before accessing flow names."
            )
        return sorted(self._flows, key=self._flows.__getitem__)

    def getMaterialNames(self):
        if not self._eqConstBuilt:
            raise RuntimeError(
                "Equality constraints not yet built. Finish construction of the problem before accessing material names."
            )
        return sorted(self._materialIdxLookup, key=self._materialIdxLookup.__getitem__)

    def getUpperBounds(self):
        return self._ub.copy()

    def getLowerBounds(self):
        return self._lb.copy()

    def getObjective(self):
        return self._objective.copy()

    # -- model build -----------------------------------------------------

    def buildEqConst(self):
        if self._eqConstBuilt:
            raise RuntimeError("Equality constraints already built.")

        n_rows = len(self._materialCoeffs)
        n_cols = len(self._flows)

        # Row ordering: sorted by material name, identical to GLPK's buildEqConst
        # so _materialIdxLookup / _row_duals line up with fba_fast's shadow_idx.
        self._materialIdxLookup = {}
        A_row = []
        A_col = []
        A_data = []
        for materialIdx, material in enumerate(sorted(self._materialCoeffs)):
            self._materialIdxLookup[material] = materialIdx
            for coeff, colIdx in self._materialCoeffs[material]:
                A_row.append(materialIdx)
                A_col.append(colIdx)
                A_data.append(coeff)

        A_csc = coo_matrix(
            (A_data, (A_row, A_col)), shape=(n_rows, n_cols)
        ).tocsc()

        col_cost = np.zeros(n_cols, dtype=np.float64)
        for flow, coeff in self._objective.items():
            col_cost[self._flows[flow]] = coeff

        col_lower = np.empty(n_cols, dtype=np.float64)
        col_upper = np.empty(n_cols, dtype=np.float64)
        for flow, idx in self._flows.items():
            col_lower[idx] = _to_highs_bound(self._lb[flow])
            col_upper[idx] = _to_highs_bound(self._ub[flow])

        lp = highspy.HighsLp()
        lp.num_col_ = n_cols
        lp.num_row_ = n_rows
        lp.col_cost_ = col_cost
        lp.col_lower_ = col_lower
        lp.col_upper_ = col_upper
        # All equality constraints: b = A v with b = 0.
        lp.row_lower_ = np.zeros(n_rows, dtype=np.float64)
        lp.row_upper_ = np.zeros(n_rows, dtype=np.float64)
        lp.sense_ = (
            highspy.ObjSense.kMaximize if self._maximize else highspy.ObjSense.kMinimize
        )
        lp.offset_ = 0.0
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = A_csc.indptr.astype(np.int32)
        lp.a_matrix_.index_ = A_csc.indices.astype(np.int32)
        lp.a_matrix_.value_ = A_csc.data.astype(np.float64)

        self._h.passModel(lp)
        self._eqConstBuilt = True

    # -- solve -----------------------------------------------------------

    def _solve(self):
        if self._solved:
            return

        self._h.changeObjectiveSense(
            highspy.ObjSense.kMaximize if self._maximize else highspy.ObjSense.kMinimize
        )

        status = self._h.run()
        model_status = self._h.getModelStatus()

        if model_status != highspy.HighsModelStatus.kOptimal:
            # Robustness fallback: a warm-started basis can occasionally land in
            # a numerically awkward state; re-solve from scratch with presolve.
            self._h.setOptionValue("presolve", "on")
            status = self._h.run()
            model_status = self._h.getModelStatus()
            self._h.setOptionValue("presolve", "off")
            if model_status != highspy.HighsModelStatus.kOptimal:
                raise RuntimeError(
                    "HiGHS did not reach an optimal solution: {}".format(
                        self._h.modelStatusToString(model_status)
                    )
                )

        solution = self._h.getSolution()
        self._col_primals = np.asarray(solution.col_value, dtype=np.float64)
        self._col_duals = np.asarray(solution.col_dual, dtype=np.float64)
        self._row_duals = np.asarray(solution.row_dual, dtype=np.float64)

        self._solved = True
