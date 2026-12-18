"""build_core() — bigraph-schema core with viva_ecoli_core + viva_munk types registered.

Mirrors viva_ecoli_core's own ``viva_ecoli_core.core.build_core`` plus the colony composite's
viva_munk base. Required because dashboard composite runs go through the
run-runner with a non-None ``core`` argument, so each generator's own
``if core is None: register…`` branch is skipped — the core handed in must
already have everything the composites need.

Provides:
- viva_munk base types (notably ``pymunk_agent`` for colony physics).
- ``ECOLI_TYPES`` (16 viva_ecoli_core-specific types).
- ``EcoliWCM`` link (the whole-cell bridge process).
"""
from viva_munk import core_import
from viva_ecoli_core.bridge import EcoliWCM
from viva_ecoli_core.types import ECOLI_TYPES


def build_core():
    core = core_import()
    core.register_types(ECOLI_TYPES)
    core.register_link("EcoliWCM", EcoliWCM)
    # pbg-torch NeuralProcess — the learned surrogate of the baseline
    # (investigations/surrogate-modeling). Registered explicitly so it appears
    # in the dashboard Registry. Guarded: a viva_ecoli_core env without pbg-torch
    # installed still builds (the surrogate investigation is its only consumer).
    try:
        from pbg_torch import NeuralProcess
        core.register_link("NeuralProcess", NeuralProcess)
    except Exception:
        pass
    return core
