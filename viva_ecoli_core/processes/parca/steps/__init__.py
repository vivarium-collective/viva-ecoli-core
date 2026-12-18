"""
Process-bigraph Step classes for the ParCa pipeline — one per step.

Each step module exposes its Step class and any pure helpers.  Every Step
declares its ports at the **subsystem-object / top-level-dict** level: one
port per sim_data subsystem it reads/writes, plus one port per top-level
pure-data dict.  The composite wires each port to its canonical path in a
nested bigraph store that mirrors sim_data's own structure.

``ALL_STEP_CLASSES`` is the flat registry for
``process_bigraph.allocate_core(top=...)``.
"""

from viva_ecoli_core.processes.parca.steps.step_01_initialize            import InitializeStep
from viva_ecoli_core.processes.parca.steps.step_02_input_adjustments     import InputAdjustmentsStep
from viva_ecoli_core.processes.parca.steps.step_03_basal_specs           import BasalSpecsStep
from viva_ecoli_core.processes.parca.steps.step_04_tf_condition_specs    import TfConditionSpecsStep
from viva_ecoli_core.processes.parca.steps.step_05_fit_condition         import FitConditionStep
from viva_ecoli_core.processes.parca.steps.step_06_promoter_binding      import PromoterBindingStep
from viva_ecoli_core.processes.parca.steps.step_07_adjust_promoters      import AdjustPromotersStep
from viva_ecoli_core.processes.parca.steps.step_08_set_conditions        import SetConditionsStep
from viva_ecoli_core.processes.parca.steps.step_09_final_adjustments     import FinalAdjustmentsStep
from viva_ecoli_core.processes.parca.steps.step_10_write_sim_input       import SimInputWriteStep


ALL_STEP_CLASSES = {
    'InitializeStep':       InitializeStep,
    'InputAdjustmentsStep': InputAdjustmentsStep,
    'BasalSpecsStep':       BasalSpecsStep,
    'TfConditionSpecsStep': TfConditionSpecsStep,
    'FitConditionStep':     FitConditionStep,
    'PromoterBindingStep':  PromoterBindingStep,
    'AdjustPromotersStep':  AdjustPromotersStep,
    'SetConditionsStep':    SetConditionsStep,
    'FinalAdjustmentsStep': FinalAdjustmentsStep,
    # Optional persist step -- registered so a ParCa document can reference it by
    # name, but deliberately NOT in STEP_ORDER (the default fit chain), so a plain
    # ParCa run is unchanged. Append it to a document to have ParCa write its
    # cache bundle (the pbg-native one-document run, sms-ecoli #166).
    'SimInputWriteStep':    SimInputWriteStep,
}


__all__ = [
    'ALL_STEP_CLASSES',
    'InitializeStep', 'InputAdjustmentsStep', 'BasalSpecsStep',
    'TfConditionSpecsStep', 'FitConditionStep', 'PromoterBindingStep',
    'AdjustPromotersStep', 'SetConditionsStep', 'FinalAdjustmentsStep',
    'SimInputWriteStep',
]
