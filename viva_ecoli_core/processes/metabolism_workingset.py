"""``MetabolismWorkingSet`` — opt-in dynamic working-set FBA.

A deviating (Tier-B) speedup: instead of solving the full ~9,460-reaction LP every
tick, the solver works on a small *working set* ``W`` of reactions that can currently
carry flux. Between periodic FULL refreshes (every ``WS_REFRESH`` solves, which rebuild
``W`` from the full solve's active support), reactions outside ``W`` are fixed to
``[0, 0]`` so the solve routes only through ``W`` — the restricted optimum.

Why this is sound and dynamic:
  * **Phenotype-equivalent, not bit-exact.** Restricting picks a different optimal
    *vertex* (FBA alternate optima), but the biological phenotype — dry mass, mass
    fractions — is preserved to ~0.1% (validated via ``_compare.equivalence``; see
    ``docs/perf/network-reduction-plan.md``). Governed by the equivalence gate, NOT the
    bit-for-bit parity gate.
  * **Nothing is locked out.** Every ``WS_REFRESH`` steps a full solve re-admits
    whatever reactions the biology now needs (new medium, expressed enzyme). And if a
    restricted solve is ever infeasible (``W`` missing a needed reaction), it falls back
    to a full solve and relearns ``W`` — so ``W`` can only be *too small* transiently,
    never wrong.

This subclass only wraps ``self.model.fba.solve``; all of ``Metabolism``'s per-tick
bound/target setters keep running on the full LP (every column still exists — fixing,
not deletion), so the engine's machinery is untouched. Default ``Metabolism`` is never
affected. A faster deletion-based variant (which needs a separate restricted LP and can
run its refresh oracle as a parallel step) is the planned follow-on.

Opt in by selecting this process for the ``ecoli-metabolism`` step (see
``ecoli_baseline._resolve_step_overrides`` / ``VIVA_ECOLI_CORE_FBA_WORKINGSET``).
"""
from __future__ import annotations

import os
from typing import Any

import numpy as np

from viva_ecoli_core.processes.metabolism import Metabolism

_BIG = 1e308
_FLUX_TOL = 1e-11


class MetabolismWorkingSet(Metabolism):
    """Metabolism process whose FBA LP is solved on a dynamic working set (opt-in)."""

    name = "ecoli-metabolism-workingset"

    def initialize(self, config: dict) -> None:
        super().initialize(config)
        self._ws_refresh = int(os.environ.get("VIVA_ECOLI_CORE_WS_REFRESH", "10"))
        self._install_working_set()

    # -- working-set machinery -------------------------------------------------
    def _install_working_set(self) -> None:
        import swiglpk as glp

        fba = self.model.fba
        solver = fba._solver
        lp = solver._lp
        rxn_cols = np.array(
            [1 + solver._flows[n] for n in fba._reactionIDs], dtype=np.int64
        )
        orig_solve = fba.solve
        state = {
            "W": set(int(j) for j in rxn_cols),  # start full -> first solve is a refresh
            "step": 0,
            "refreshes": 0,
            "fallbacks": 0,
        }

        def _active_cols() -> set:
            f = np.abs(np.asarray(fba.getReactionFluxes(), dtype=float))
            return {int(rxn_cols[i]) for i in np.flatnonzero(f > _FLUX_TOL)}

        def _restore(saved):
            for j, ub in saved:
                if ub >= _BIG:
                    glp.glp_set_col_bnds(lp, j, glp.GLP_LO, 0.0, 0.0)
                else:
                    glp.glp_set_col_bnds(lp, j, glp.GLP_DB, 0.0, ub)

        def ws_solve(iterations):
            state["step"] += 1
            full = (state["step"] % self._ws_refresh == 1)
            if full:
                orig_solve(iterations)
                state["W"] = _active_cols()
                state["refreshes"] += 1
                return
            # restricted solve: fix reactions outside W to [0, 0]
            W = state["W"]
            saved = []
            for j in rxn_cols:
                jj = int(j)
                if jj not in W:
                    ub = glp.glp_get_col_ub(lp, jj)
                    if ub != 0.0:
                        saved.append((jj, ub))
                        glp.glp_set_col_bnds(lp, jj, glp.GLP_FX, 0.0, 0.0)
            orig_solve(iterations)
            status = glp.glp_get_status(lp)
            _restore(saved)
            if status != glp.GLP_OPT:
                # W was insufficient this step: fall back to a full solve and relearn W.
                orig_solve(iterations)
                state["W"] = _active_cols()
                state["fallbacks"] += 1

        fba.solve = ws_solve
        self._ws_state = state


def build_workingset_overrides() -> dict:
    """``{'ecoli-metabolism': MetabolismWorkingSet}`` when the env toggle is set, else
    ``{}``. Imported lazily by the composite's step-override resolver."""
    if os.environ.get("VIVA_ECOLI_CORE_FBA_WORKINGSET"):
        return {"ecoli-metabolism": MetabolismWorkingSet}
    return {}
