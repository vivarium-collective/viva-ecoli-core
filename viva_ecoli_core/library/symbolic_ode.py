"""Data-only ODE rate functions: store the SYMBOLIC sympy matrices as text, rebuild at load.

``equilibrium`` / ``two_component_system`` used to pickle (dill) their compiled rate functions into
the config. Those functions are just ``build_ode`` compilations of sympy ``Matrix`` expressions, and
``build_ode`` is deterministic (it renders ``str(expr)`` per nonzero element into a function body and
``exec``s it). So the config carries ``sympy.srepr(matrix)`` text and the factory recompiles with the
same ``build_ode`` call -> identical function bodies -> bit-for-bit identical numerics.
"""
from __future__ import annotations

import base64
from typing import Callable

import sympy

from viva_ecoli_core.processes.parca.wholecell.utils import build_ode


def matrix_to_srepr(matrix: sympy.Matrix) -> str:
    """Lossless text form of a sympy Matrix (``sympy.srepr``)."""
    return sympy.srepr(matrix)


def srepr_to_matrix(text: str) -> sympy.Matrix:
    """Inverse of :func:`matrix_to_srepr` (config text is trusted, build-time data)."""
    return sympy.sympify(text)


def _legacy_dill(blob: str):
    """Legacy bundles only: old configs carried ``base64(dill(compiled fns))``."""
    import dill
    return dill.loads(base64.b64decode(blob))


def rebuild_rates(srepr, legacy_dill, compile_fn: Callable):
    """``compile_fn(matrix)`` of the stored symbolic; falls back to a legacy dill blob if no srepr."""
    if srepr is not None:
        return compile_fn(srepr_to_matrix(srepr))
    if legacy_dill is not None:
        return _legacy_dill(legacy_dill)
    raise ValueError("ODE config carries neither symbolic srepr nor legacy dill rates")


def equilibrium_rates(rates_srepr, rates_jac_srepr, rates_fn_dill=None, rates_jac_fn_dill=None):
    return (rebuild_rates(rates_srepr, rates_fn_dill, build_ode.rates),
            rebuild_rates(rates_jac_srepr, rates_jac_fn_dill, build_ode.rates_jacobian))


def tcs_rates(rates_srepr, rates_jac_srepr, rates_fn_dill=None, rates_jac_fn_dill=None):
    return (rebuild_rates(rates_srepr, rates_fn_dill, build_ode.derivatives),
            rebuild_rates(rates_jac_srepr, rates_jac_fn_dill, build_ode.derivatives_jacobian))
