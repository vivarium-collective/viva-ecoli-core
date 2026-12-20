"""Data-only gate for ``ecoli-equilibrium`` / ``ecoli-two-component-system``.

The configs carry the SYMBOLIC sympy rate matrices as ``srepr`` text (no base64/dill, no callable);
the factories recompile them with the (deterministic) ``build_ode``. The rebuilt functions must be
bitwise-identical to the ORIGINAL compiled functions that used to be dilled into the config.
"""
from __future__ import annotations

import base64

import numpy as np
import pytest

from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader

CASES = {
    "ecoli-equilibrium": ("fluxesAndMoleculesToSS", "equilibrium"),
    "ecoli-two-component-system": ("moleculesToNextTimeStep", "two_component_system"),
}


def _walk(obj, path="cfg"):
    yield path, obj
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk(k, f"{path}.<key {k!r}>")
            yield from _walk(v, f"{path}[{k!r}]")
    elif isinstance(obj, (list, tuple, set, frozenset)):
        for i, v in enumerate(obj):
            yield from _walk(v, f"{path}[{i}]")


@pytest.fixture(scope="module")
def sd(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


@pytest.mark.parametrize("cfg_name", list(CASES))
def test_no_dill_no_callable_in_ode_block(sd, cfg_name):
    key, _ = CASES[cfg_name]
    block = LoadSimData(sim_data=sd, seed=0).get_config_by_name(cfg_name)[key]
    data = block["_data"]
    assert {"symbolic_rates_srepr", "symbolic_rates_jacobian_srepr"} <= set(data)
    bad = []
    for path, v in _walk(data, "_data"):
        if isinstance(v, str) and path.endswith("_dill']"):
            bad.append(path)
        if isinstance(v, dict) and any(str(k).endswith("_dill") for k in v):
            bad.append(f"dill key at {path}")
        if callable(v) or isinstance(v, (bytes, bytearray)):
            bad.append(f"callable/bytes at {path}: {type(v)!r}")
    assert not bad, bad
    for s in (data["symbolic_rates_srepr"], data["symbolic_rates_jacobian_srepr"]):
        assert isinstance(s, str) and s.startswith(("MutableDenseMatrix(", "Matrix("))


def test_srepr_roundtrip_lossless(sd):
    from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr, srepr_to_matrix
    from viva_ecoli_core.processes.parca.wholecell.utils import build_ode
    for nm in ("equilibrium", "two_component_system"):
        o = getattr(sd.process, nm)
        for m in (o.symbolic_rates, o.symbolic_rates_jacobian):
            m2 = srepr_to_matrix(matrix_to_srepr(m))
            assert m == m2
            assert build_ode._matrix_to_array(m) == build_ode._matrix_to_array(m2)


def test_equilibrium_rebuild_bitwise_vs_original(sd):
    from viva_ecoli_core.library.symbolic_ode import equilibrium_rates, matrix_to_srepr
    eq = sd.process.equilibrium
    new = equilibrium_rates(matrix_to_srepr(eq.symbolic_rates), matrix_to_srepr(eq.symbolic_rates_jacobian))
    rng = np.random.default_rng(0)
    n_mol = len(eq.molecule_names)
    for _ in range(5):
        y = rng.random(n_mol) * 1e-3
        for ref, got in ((eq._rates, new[0]), (eq._rates_jacobian, new[1])):
            for i in (0, 1):
                np.testing.assert_array_equal(
                    ref[i](0.0, y, eq.rates_fwd, eq.rates_rev), got[i](0.0, y, eq.rates_fwd, eq.rates_rev))


def test_tcs_rebuild_bitwise_vs_original(sd):
    from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr, tcs_rates
    t = sd.process.two_component_system
    new = tcs_rates(matrix_to_srepr(t.symbolic_rates), matrix_to_srepr(t.symbolic_rates_jacobian))
    rng = np.random.default_rng(1)
    n_mol = len(t.molecule_names)
    for _ in range(5):
        y = rng.random(n_mol) * 1e-3
        for ref, got in ((t._rates, new[0]), (t._rates_jacobian, new[1])):
            for i in (0, 1):
                np.testing.assert_array_equal(ref[i](y, 0.0), got[i](y, 0.0))


def test_legacy_dill_blob_still_loads(sd):
    """A legacy bundle carrying the OLD ``rates_fn_dill`` fields still builds the same solver."""
    import dill
    from viva_ecoli_core.library.symbolic_ode import equilibrium_rates
    eq = sd.process.equilibrium
    b = lambda o: base64.b64encode(dill.dumps(o)).decode()
    legacy = equilibrium_rates(None, None, b(eq._rates), b(eq._rates_jacobian))
    y = np.full(len(eq.molecule_names), 1e-4)
    np.testing.assert_array_equal(legacy[0][0](0.0, y, eq.rates_fwd, eq.rates_rev),
                                  eq._rates[0](0.0, y, eq.rates_fwd, eq.rates_rev))
