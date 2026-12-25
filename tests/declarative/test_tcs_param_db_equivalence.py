"""Bundle-gated TCS regeneration-consistency guard.

The frozen-fixture tests pin the compiled rates against a committed snapshot, but
cannot catch *drift*: if a knowledge-base change made the live reconstruction
produce a different TCS rate law than the frozen ``tcs.yaml``, nothing would fail
and a stale param DB would materialize silently.

This guard rebuilds the TCS rate law from the LIVE reconstruction and asserts the
YAML-sourced ``get_two_component_system_config`` reproduces it: the same dense
stoichiometry (the sparse ``I/J/V`` serialization is order-equivalent, not ordered,
and the factory scatters it order-independently), the same rate constants, the same
symbolic rates/Jacobian, and the same solver bookkeeping. KB drift surfaces here as
a failure (regenerate the model file) instead of silently diverging.

Skips without a sim_data bundle (VIVA_ECOLI_SIMDATA_CACHE); runs in CI with it.
"""
import numpy as np

from viva_ecoli_core.library.symbolic_ode import matrix_to_srepr


def _dense(I, J, V):
    I, J, V = np.asarray(I), np.asarray(J), np.asarray(V)
    m = np.zeros((int(I.max()) + 1, int(J.max()) + 1))
    for i, j, v in zip(I, J, V):
        m[int(i), int(j)] += v
    return m


def test_get_tcs_config_rate_law_equals_reconstruction(legacy_cache_dir):
    from viva_ecoli_core.library.sim_data import LoadSimData

    loader = LoadSimData(sim_data_path=str(legacy_cache_dir / "simData.cPickle"))
    data = loader.get_two_component_system_config()["moleculesToNextTimeStep"]["_data"]
    tcs = loader.sim_data.process.two_component_system

    # dense stoichiometry (sparse I/J/V order is not significant)
    cfg_dense = _dense(data["stoich_matrix_I"], data["stoich_matrix_J"], data["stoich_matrix_V"])
    recon_dense = _dense(tcs._stoichMatrixI, tcs._stoichMatrixJ, tcs._stoichMatrixV)
    assert np.array_equal(cfg_dense, recon_dense), "TCS stoichiometry diverged from reconstruction"

    # rate constants (ParCa/KB) must match the reconstruction, else the model file is stale
    assert data["rates_fwd"] == tcs.rates_fwd.tolist(), "TCS rates_fwd stale vs reconstruction"
    assert data["rates_rev"] == tcs.rates_rev.tolist(), "TCS rates_rev stale vs reconstruction"

    # symbolic rate law + Jacobian (byte-exact srepr)
    assert data["symbolic_rates_srepr"] == matrix_to_srepr(tcs.symbolic_rates)
    assert data["symbolic_rates_jacobian_srepr"] == matrix_to_srepr(tcs.symbolic_rates_jacobian)

    # solver bookkeeping carried through from the reconstruction
    assert data["independent_molecule_indexes"] == tcs.independent_molecule_indexes.tolist()
    assert data["atp_reaction_reactant_mask"] == tcs.atp_reaction_reactant_mask.tolist()
    assert data["independent_molecules_atp_index"] == int(tcs.independent_molecules_atp_index)
    assert data["dependency_matrix"] == tcs.dependency_matrix.tolist()
