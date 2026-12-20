"""PpgppInitiation applies the fitted attenuation adjustments unconditionally
(baseline behavior); the runtime ``trna_attenuation`` switch is gone."""
import inspect

import numpy as np

from viva_ecoli_core.steps.ppgpp_initiation import PpgppInitiation


def test_no_trna_attenuation_switch():
    assert "trna_attenuation" not in PpgppInitiation.config_schema
    src = inspect.getsource(PpgppInitiation)
    assert "self.trna_attenuation" not in src
    assert "if self.trna_attenuation" not in src


def test_runtime_build_surface_has_no_switch():
    from viva_ecoli_core.composites import ecoli_baseline
    from viva_ecoli_core.steps.batch_baseline_runner import BatchBaselineRunner
    assert "trna_attenuation" not in inspect.signature(ecoli_baseline.baseline).parameters
    assert "trna_attenuation" not in BatchBaselineRunner.config_schema
    # the optional feature module stays reachable by name
    assert "trna_attenuation" in ecoli_baseline.FEATURE_MODULES
