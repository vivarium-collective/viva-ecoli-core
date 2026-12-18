"""HiGHS-backed variant of the metabolism FBA process.

``MetabolismHighs`` is a thin subclass of :class:`~viva_ecoli_core.processes.metabolism.Metabolism`
that solves the per-timestep flux-balance-analysis LP with the **HiGHS** backend
(``highs-linear``) instead of the default GLPK (``glpk-linear``). It is a
separately-registered process (``name = "ecoli-metabolism-highs"``, Registry
link ``MetabolismHighs``) so composites opt in by *selecting* this process —
the default :class:`Metabolism` is left completely unchanged.

Two things differ from the default process, and nothing else:

1. The FBA object is built from viva_ecoli_core's **vendored** FBA stack
   (``viva_ecoli_core.processes.parca.wholecell.utils.modular_fba``), which is where the
   ``highs-linear`` backend is registered. (The default ``Metabolism`` imports
   the externally-installed ``wholecell`` distribution, which only ships GLPK /
   CPLEX.)
2. The solver is forced to ``highs-linear`` regardless of the string baked into
   ``sim_data`` (which is always ``glpk-linear``).

Everything else -- the whole metabolism update/partition logic, the config
schema, every listener -- is inherited verbatim. Correctness vs. GLPK: the FBA
objective and biomass match within FBA tolerance (cell_mass ~1e-7); individual
reaction fluxes can differ where the LP optimum is degenerate (alternative
optima), which does not change the biology.
"""

from __future__ import annotations

from typing import Any

import viva_ecoli_core.processes.metabolism as _metabolism
from viva_ecoli_core.processes.metabolism import Metabolism
from viva_ecoli_core.processes.parca.wholecell.utils.modular_fba import (
    FluxBalanceAnalysis as _VendoredFluxBalanceAnalysis,
    S_HIGHS,
)


def _build_highs_fba(**fba_options: Any):
    """Construct the vendored FluxBalanceAnalysis forced onto the HiGHS backend.

    Signature-compatible with ``wholecell.utils.modular_fba.FluxBalanceAnalysis``
    so it can stand in for the module-global ``FluxBalanceAnalysis`` that
    ``Metabolism.initialize`` -> ``FluxBalanceAnalysisModel`` looks up.
    """
    fba_options = dict(fba_options)
    fba_options["solver"] = S_HIGHS
    return _VendoredFluxBalanceAnalysis(**fba_options)


class MetabolismHighs(Metabolism):
    """Metabolism process whose FBA LP is solved by HiGHS (opt-in)."""

    name = "ecoli-metabolism-highs"

    def initialize(self, config):
        # Reuse the parent's entire initialization, only swapping which
        # FluxBalanceAnalysis class it instantiates. ``FluxBalanceAnalysisModel``
        # (in the metabolism module) resolves ``FluxBalanceAnalysis`` as a
        # module global at call time, so temporarily rebinding it here redirects
        # construction to the vendored HiGHS-backed solver without touching the
        # default ``Metabolism`` code path. Restored in ``finally`` so the
        # default process is never affected.
        saved = _metabolism.FluxBalanceAnalysis
        _metabolism.FluxBalanceAnalysis = _build_highs_fba
        try:
            super().initialize(config)
        finally:
            _metabolism.FluxBalanceAnalysis = saved
