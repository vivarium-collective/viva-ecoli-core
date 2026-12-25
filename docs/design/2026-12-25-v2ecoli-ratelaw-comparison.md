# Declarative rate laws vs v2ecoli (upstream) — comparison

**Date:** 2026-12-25 · **Scope:** validate the declarative TCS + equilibrium model
files against v2ecoli, the upstream reference the engine was extracted from.

## Method

1. The reconstruction rate-law builders are verbatim ports — `diff` of
   `_make_y_dy` (TCS) and `_make_rates` (equilibrium) between
   `~/code/v2ecoli/.../dataclasses/process/{two_component_system,equilibrium}.py` and
   the viva-ecoli-core copies is **empty** (identical).
2. Extracted v2ecoli's live rate law from its built simData
   (`~/code/v2ecoli/out/cache/simData.cPickle`, in the v2ecoli venv): species order,
   dense stoichiometry, `rates_fwd`/`rates_rev`, and `sympy.srepr(symbolic_rates)`.
3. Compiled the declarative model files (`models/tcs.yaml`, `models/equilibrium.yaml`)
   in the viva venv and compared field-by-field.

(Scripts: `scratchpad/v2_extract.py` + `v2_compare.py`; reproducible against any
v2ecoli checkout with a built simData.)

## Result

| process | species order | stoichiometry | rates_fwd | rates_rev | symbolic rate law (srepr) |
|---|---|---|---|---|---|
| **TCS** (41 sp / 29 rxn) | ✅ | ✅ | ✅ | ✅ | ✅ |
| **equilibrium** (110 sp / 40 rxn) | ✅ | ✅ | ✅ | ⚠️ 9/40 differ | ✅ |

**TCS is byte-identical to v2ecoli** across every field, including the symbolic rate
law — the declarative model faithfully represents the upstream method.

**Equilibrium** matches v2ecoli in species, stoichiometry, `rates_fwd`, and the
symbolic rate law (which is `kf`/`kr`-symbolic and carries no numeric constants).
`rates_rev` differs on **9 of 40** reactions (max abs diff 1.2e-4); the fallback mode
(`1e-6`, used by 20 reactions) is identical in both builds.

## Interpretation — this validates "rates flow from ParCa"

Equilibrium `rates_rev` come from `reverse_rates.get(id, median_reverse_rate)` — ParCa
output derived from `raw_data`, with a median fallback. The 9 differing values are the
build-specific KB entries; they differ between the viva-ecoli-core `95b0b45` build and
this v2ecoli build. This is exactly the class of value the governing principle targets:
a **ParCa-computed numeric that is build-dependent and must flow from ParCa**, not be
frozen in a model file.

The design handles it correctly: the equilibrium model file owns the condition-invariant
**structure + symbolic law** (all ✅ against v2ecoli), while `rates_fwd`/`rates_rev` flow
through from the reconstruction (ParCa). The committed `equilibrium.yaml` documents the
`95b0b45` build's reverse rates; `equilibrium_ode_data`'s fail-loud guard would reject a
build whose ParCa reverse rates have drifted (e.g. this v2ecoli build), forcing a
regenerate rather than silently materializing stale numerics.
