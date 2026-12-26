"""Unit tests for the equilibrium process's ODE method-fallback helper.

The two-phase steady-state solve repeats the same "try each solver method in
order, return the first that doesn't raise ValueError, else raise" loop; this
helper factors it out. These tests pin its behaviour so the extraction is
provably equivalent to the two inline loops it replaces.
"""
import numpy as np
import pytest

from viva_ecoli_core.processes.equilibrium import _solve_ivp_try_methods


def _deriv(t, y):
    return -y          # dy/dt = -y (exponential decay)


def _jac(t, y):
    return np.array([[-1.0]])


def test_returns_first_successful_method():
    sol = _solve_ivp_try_methods(_deriv, _jac, [0, 1.0], np.array([1.0]),
                                 ["LSODA", "BDF"], error_msg="boom")
    assert sol.success
    assert np.isclose(sol.y[0, -1], np.exp(-1.0), atol=1e-3)


def test_falls_through_to_next_method_on_valueerror():
    # An unknown method string makes solve_ivp raise ValueError -> fall through.
    sol = _solve_ivp_try_methods(_deriv, _jac, [0, 1.0], np.array([1.0]),
                                 ["NOT_A_METHOD", "LSODA"], error_msg="boom")
    assert sol.success


def test_raises_runtimeerror_when_every_method_fails():
    with pytest.raises(RuntimeError, match="boom"):
        _solve_ivp_try_methods(_deriv, _jac, [0, 1.0], np.array([1.0]),
                               ["NOT_A_METHOD", "ALSO_BAD"], error_msg="boom")
