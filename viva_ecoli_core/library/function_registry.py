"""Function registry for serializable process configs.

Maps string keys to callable functions so that configs can store
function references as strings instead of bound methods. This enables
JSON serialization of process configs for .pbg files.

Usage:
    # Registration (at module level):
    @register("equilibrium.ode_solver")
    def equilibrium_ode_solver(stoich_matrix, rates_fwd, rates_rev):
        def solver(counts, volume, avogadro, random, jit=False):
            ...
        return solver

    # In config:
    config = {"solver": {"_function": "equilibrium.ode_solver", "_data": {...}}}

    # Resolution (at init time):
    from viva_ecoli_core.library.config_resolver import resolve_config
    resolved = resolve_config(config)
    # resolved["solver"] is now a callable
"""

import os
import numpy as np
from viva_ecoli_core.library.random import stochasticRound
from viva_ecoli_core.library.unit_bridge import unum_to_pint
from viva_ecoli_core.types.quantity import ureg as _pint_units


# --- Emergent growth law (default) -------------------------------------------
# The ppGpp->synthesis coupling (``synth_prob_from_ppgpp`` below) uses the cell's
# REAL instantaneous growth rate, computed from the mass trajectory in Metabolism,
# instead of the fitted ppGpp->growth curve. This is the default; set
# ``VIVA_ECOLI_CORE_GROWTH_LAW=fitted`` to restore the original fitted law. Adopted per the
# growth-rate-control investigation (upgrade_decision: emergent-growth-law = GO):
# the fitted law is not load-bearing for stability and the emergent law gives a
# bounded, nutrient-dependent ppGpp set-point.
#
# NOTE: the growth rate is shared module state, so this assumes ONE agent per
# process (the single-lineage multigen path). A multi-agent colony would need a
# per-agent growth state; use VIVA_ECOLI_CORE_GROWTH_LAW=fitted there until that lands.
_EMERGENT_GROWTH_EMA = float(os.environ.get("VIVA_ECOLI_CORE_EMERGENT_GROWTH_EMA", "0.05"))
_emergent_growth = {"value": None, "prev_mass": None}


def growth_law_mode() -> str:
    """``"emergent"`` (default) or ``"fitted"`` (restore the original law)."""
    return (os.environ.get("VIVA_ECOLI_CORE_GROWTH_LAW") or "emergent").strip().lower()


def record_emergent_growth(cell_mass_fg, dt_s) -> None:
    """Update the shared emergent growth rate from the cell-mass trajectory:
    ``g = (m - m_prev)/(m_prev*dt)``, EMA-smoothed. Division halving and glitches
    (mass ratio outside 0.9..1.1) are skipped. Called once per Metabolism tick;
    guarded so a bad value never breaks the sim."""
    try:
        m = float(cell_mass_fg)
        dt = float(dt_s)
    except Exception:
        return
    st = _emergent_growth
    if m == m and m > 0 and dt == dt and dt > 0 and st["prev_mass"]:
        ratio = m / st["prev_mass"]
        if 0.9 < ratio < 1.1:   # a normal growth tick (skip division + glitches)
            g = (m - st["prev_mass"]) / (st["prev_mass"] * dt)
            if g == g and g > -1e-3:
                g = max(g, 0.0)
                st["value"] = g if st["value"] is None else (
                    (1 - _EMERGENT_GROWTH_EMA) * st["value"] + _EMERGENT_GROWTH_EMA * g)
    if m == m and m > 0:
        st["prev_mass"] = m


def emergent_growth_rate():
    """The EMA-smoothed emergent growth rate (1/s), or None before any real
    growth is available (init / ParCa / first ticks) — the fitted fallback."""
    return _emergent_growth["value"]


def reset_emergent_growth() -> None:
    _emergent_growth["value"] = None
    _emergent_growth["prev_mass"] = None

# ---------------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------------

_REGISTRY = {}


def register(name):
    """Decorator to register a function/factory in the registry."""
    def decorator(fn):
        _REGISTRY[name] = fn
        return fn
    return decorator


def get_function(name):
    """Look up a registered function by name."""
    if name not in _REGISTRY:
        raise KeyError(f"Unknown function: {name!r}. "
                       f"Available: {sorted(_REGISTRY.keys())}")
    return _REGISTRY[name]


def list_functions():
    """Return sorted list of all registered function names."""
    return sorted(_REGISTRY.keys())


# ---------------------------------------------------------------------------
# Underlying elongation rate function (from wholecell.utils.random)
# ---------------------------------------------------------------------------

def _make_elongation_rates_core(random, size, base, amplified_indexes,
                                ceiling, time_step, variable_elongation=False):
    """Create elongation rate array with optional amplification.

    Standalone version of wholecell.utils.random.make_elongation_rates.

    Args:
        random: numpy RandomState
        size: number of elements
        base: base elongation rate (per second)
        amplified_indexes: indexes to set to ceiling rate
        ceiling: max rate for amplified indexes
        time_step: simulation timestep
        variable_elongation: if True, add gaussian noise
    """
    rates = np.full(size, base * time_step)

    # Only amplify ribosomal protein / rRNA indexes when variable_elongation
    # is enabled — matches wholecell.utils.random.make_elongation_rates
    if variable_elongation and len(amplified_indexes) > 0:
        rates[amplified_indexes] = ceiling * time_step

    # Always stochastically round when a random state is provided
    rates = stochasticRound(random, rates).astype(np.int64)

    return rates


# ---------------------------------------------------------------------------
# Tier A: Pure stateless functions
# ---------------------------------------------------------------------------

@register("replication.make_elongation_rates")
def replication_make_elongation_rates(random, replisomes, base, time_step):
    """Replication fork elongation rates.

    Pure function — no closure data needed.
    """
    return np.full(replisomes, stochasticRound(random, base * time_step),
                   dtype=np.int64)


# ---------------------------------------------------------------------------
# Tier A+: Stateless-ish functions (need closure data extracted at config time)
# ---------------------------------------------------------------------------

@register("transcription.make_elongation_rates")
def transcription_make_elongation_rates_factory(n_TUs, rRNA_indexes,
                                                 stable_RNA_elongation_rate):
    """Factory: creates transcription elongation rate function.

    Closure data (extracted from sim_data.process.transcription):
        n_TUs: number of transcription units
        rRNA_indexes: numpy array of rRNA TU indexes
        stable_RNA_elongation_rate: max rate for stable RNAs
    """
    rRNA_indexes = np.asarray(rRNA_indexes)

    def make_elongation_rates(random, base, time_step, variable_elongation=False):
        return _make_elongation_rates_core(
            random, n_TUs, base, rRNA_indexes,
            stable_RNA_elongation_rate, time_step, variable_elongation)

    return make_elongation_rates


@register("translation.make_elongation_rates")
def translation_make_elongation_rates_factory(n_monomers,
                                               ribosomal_protein_indexes,
                                               max_elongation_rate):
    """Factory: creates translation elongation rate function.

    Closure data (extracted from sim_data.process.translation):
        n_monomers: number of monomers
        ribosomal_protein_indexes: numpy array of ribosomal protein indexes
        max_elongation_rate: max rate for ribosomal proteins
    """
    ribosomal_protein_indexes = np.asarray(ribosomal_protein_indexes)

    def make_elongation_rates(random, base, time_step, variable_elongation=False):
        return _make_elongation_rates_core(
            random, n_monomers, base, ribosomal_protein_indexes,
            max_elongation_rate, time_step, variable_elongation)

    return make_elongation_rates


# ---------------------------------------------------------------------------
# Tier B: Factory functions (need closure data)
# ---------------------------------------------------------------------------

@register("replication.get_average_copy_number")
def get_average_copy_number_factory(replichore_lengths, c_period_in_mins,
                                     d_period_in_mins):
    """Factory: gene copy number based on replication fork position.

    Closure data from sim_data.process.replication:
        replichore_lengths: array of 2 ints (forward, reverse)
        c_period_in_mins: float
        d_period_in_mins: float
    """
    replichore_lengths = np.asarray(replichore_lengths)

    def get_average_copy_number(tau, coords):
        right_replichore_length = replichore_lengths[0]
        left_replichore_length = replichore_lengths[1]
        relative_pos = np.array(coords, float)
        relative_pos[coords > 0] = relative_pos[coords > 0] / right_replichore_length
        relative_pos[coords < 0] = -relative_pos[coords < 0] / left_replichore_length
        return 2 ** (
            ((1 - relative_pos) * c_period_in_mins + d_period_in_mins) / tau
        )

    return get_average_copy_number


@register("transcription.get_rnap_active_fraction_from_ppGpp")
def get_rnap_active_fraction_factory(fraction_active_rnap_bound,
                                      fraction_active_rnap_free,
                                      ppgpp_km_squared):
    """Factory: RNAP active fraction as function of ppGpp concentration.

    Closure data from sim_data.process.transcription:
        fraction_active_rnap_bound: float
        fraction_active_rnap_free: float
        ppgpp_km_squared: float (squared KM for ppGpp binding)
    """
    PPGPP_CONC_UNITS = _pint_units.umol / _pint_units.L

    def fraction_rnap_bound_ppgpp(ppgpp):
        q = unum_to_pint(ppgpp)
        ppgpp_val = q.to(PPGPP_CONC_UNITS).magnitude if hasattr(q, "magnitude") else float(q)
        return ppgpp_val ** 2 / (ppgpp_km_squared + ppgpp_val ** 2)

    def get_rnap_active_fraction_from_ppGpp(ppgpp):
        f_ppgpp = fraction_rnap_bound_ppgpp(ppgpp)
        return (
            fraction_active_rnap_bound * f_ppgpp
            + fraction_active_rnap_free * (1 - f_ppgpp)
        )

    return get_rnap_active_fraction_from_ppGpp


@register("transcription_regulation.p_promoter_bound_tf")
def p_promoter_bound_tf(tfActive, tfInactive):
    """Single-promoter TF binding probability (pure function; no closure data).

    Replaces the sim_data bound method
    ``process.transcription_regulation.p_promoter_bound_tf(tfActive, tfInactive)``
    = tfActive / (tfActive + tfInactive). Registered as a direct function (no
    ``_data``), so ``resolve_config`` hands the process this callable itself.
    """
    return float(tfActive) / (float(tfActive) + float(tfInactive))


@register("mass.get_dna_critical_mass")
def get_dna_critical_mass_factory(dry_mass_params, cell_dry_mass_fraction,
                                  critical_mass_scale=1.0):
    """Factory: critical initiation mass for DNA replication.

    Closure data from sim_data.mass (GrowthRateParameters):
        dry_mass_params: array of 2 floats (slope, intercept for 1/dryMass vs tau)
        cell_dry_mass_fraction: float
        critical_mass_scale: post-ParCa multiplier applied to the returned M*
            (default 1.0 = no scaling). Accepted for backward-compat with
            composite specs / caches built on the aim2-dnaa-oric branch that
            baked this Stage-1 knob into the DnaaCriticalMass step config — a
            non-default value delays the per-oriC mass criterion when overridden
            C/D periods stretch the cycle. At 1.0 the behaviour is identical to
            omitting it, so existing v3 specs are unaffected.
    """
    units = _pint_units
    NORMAL_CRITICAL_MASS = 975 * units.fg
    SLOW_GROWTH_FACTOR = 1.2

    dry_mass_params = np.asarray(dry_mass_params)

    def get_dna_critical_mass(doubling_time):
        q = unum_to_pint(doubling_time)
        tau = q.to(units.min).magnitude if hasattr(q, "magnitude") else float(q)
        inverse_mass = dry_mass_params[0] * tau + dry_mass_params[1]
        if inverse_mass < 0:
            raise ValueError(f"Negative inverse mass at tau={tau}")
        avg_dry_mass = units.fg / inverse_mass
        mass = avg_dry_mass / cell_dry_mass_fraction
        capped = min(mass * SLOW_GROWTH_FACTOR, NORMAL_CRITICAL_MASS)
        return capped * critical_mass_scale

    return get_dna_critical_mass


@register("growth_rate.get_ribosome_elongation_rate_by_ppgpp")
def get_ribosome_elongation_rate_by_ppgpp_factory(
        ppgpp_units_str, rate_units_str, fit_vmax, KI, H,
        charging_fraction_of_max_elong_rate):
    """Factory: ribosome elongation rate as Hill function of ppGpp.

    Closure data from sim_data.growth_rate_parameters:
        ppgpp_units_str: string representation of ppGpp concentration units
        rate_units_str: string representation of rate units
        fit_vmax: float (fitted Vmax)
        KI: float (Hill inhibition constant)
        H: float (Hill coefficient)
        charging_fraction_of_max_elong_rate: float (default 0.9)
    """
    units = _pint_units
    ppgpp_units = units.umol / units.L
    rate_units = units.aa / units.s

    def get_ribosome_elongation_rate_by_ppgpp(ppgpp, max_rate=None):
        vmax = fit_vmax if max_rate is None else max_rate
        q = unum_to_pint(ppgpp)
        ppgpp_val = q.to(ppgpp_units).magnitude if hasattr(q, "magnitude") else float(q)
        return (
            rate_units * vmax
            / (1 + (ppgpp_val / KI) ** H)
            / charging_fraction_of_max_elong_rate
        )

    return get_ribosome_elongation_rate_by_ppgpp


@register("transcription.get_attenuation_stop_probabilities")
def get_attenuation_stop_probabilities_factory(aa_from_trna, attenuation_k):
    """Factory: tRNA attenuation stop probabilities.

    Closure data from sim_data.process.transcription:
        aa_from_trna: 2D array (n_amino_acids × n_trnas), binary mapping
        attenuation_k: 2D array (n_amino_acids × n_attenuated_genes), in L/umol
    """
    units = _pint_units
    aa_from_trna = np.asarray(aa_from_trna)
    _attenuation_k = np.asarray(attenuation_k)

    def get_attenuation_stop_probabilities(trna_conc):
        target = units.umol / units.L

        def _strip(x):
            q = unum_to_pint(x)
            return float(q.to(target).magnitude) if hasattr(q, "magnitude") else float(q)
        trna_vals = np.array([_strip(x) for x in trna_conc])
        trna_by_aa = aa_from_trna @ trna_vals
        exponent = trna_by_aa @ _attenuation_k
        return 1 - np.exp(exponent)

    return get_attenuation_stop_probabilities


@register("transcription.rna_id_to_cistron_indexes")
def rna_id_to_cistron_indexes_factory(mapping):
    """Factory: static TU-id → cistron-index lookup.

    Replaces the sim_data bound method
    ``process.transcription.rna_id_to_cistron_indexes(rna_id)``, which returns
    the nonzero rows of that TU's column in the cistron↔TU mapping matrix.

    Closure data:
        mapping: dict rna_id (str) → list[int] of cistron indexes, precomputed
            from that bound method (order-preserving — the same ``nonzero()[0]``
            the method returns).
    """
    prepared = {rna_id: np.asarray(idxs, dtype=int) for rna_id, idxs in mapping.items()}

    def rna_id_to_cistron_indexes(rna_id):
        return prepared[rna_id]

    return rna_id_to_cistron_indexes


def _negative_ss_detail(mols, molecule_names=None, k=5, input_counts=None):
    """Human-readable detail for the equilibrium negative-steady-state guard.

    ``mols`` is the steady-state endpoint in MOLECULE counts. Returns a string
    naming the worst offenders (most negative first) with their magnitudes, so
    the guard says WHICH species went negative and by how much — the difference
    between numerical round-off (a few molecules) and a real infeasibility. Falls
    back to positional indices when ``molecule_names`` is not available.

    ``input_counts``, when given (the allocated ``moleculeCounts`` fed to the
    solver on this tick), is reported as ``(in=…)`` next to each offender. That
    is the one fact #784 needed and could not get from the message alone: a
    negative steady state starting from a near-zero *allocated* pool is a
    partitioning/infeasibility story, while one starting from a large pool points
    at the stiff solve — the guard now answers that from the first failing run.
    """
    mols = np.asarray(mols)
    input_counts = None if input_counts is None else np.asarray(input_counts)
    neg = np.nonzero(mols <= -1)[0]
    order = neg[np.argsort(mols[neg])]  # most negative first
    parts = []
    for i in order[:k]:
        name = (molecule_names[i]
                if molecule_names is not None and i < len(molecule_names)
                else f"index {i}")
        piece = f"{name}={mols[i]:.1f}"
        if input_counts is not None and i < len(input_counts):
            piece += f" (in={input_counts[i]:.1f})"
        parts.append(piece)
    extra = "" if len(neg) <= k else f" (+{len(neg) - k} more)"
    return f"{len(neg)} species < -1 molecule; worst: " + ", ".join(parts) + extra


@register("equilibrium.ode_solver")
def equilibrium_ode_solver_factory(stoich_matrix, rates_fwd, rates_rev,
                                    mets_to_rxn_fluxes, Rp, Pp,
                                    symbolic_rates_srepr=None, symbolic_rates_jacobian_srepr=None,
                                    integrate_dt_mask=None, molecule_names=None,
                                    rates_fn_dill=None, rates_jac_fn_dill=None):
    """Factory: equilibrium ODE solver.

    Closure data from sim_data.process.equilibrium:
        stoich_matrix: array (n_mets × n_rxns)
        rates_fwd, rates_rev: arrays (n_rxns,)
        mets_to_rxn_fluxes: array (n_rxns × n_mets)
        Rp, Pp: arrays (n_mets × n_rxns)
        symbolic_rates_srepr, symbolic_rates_jacobian_srepr: sympy ``srepr`` text of the symbolic
            rates / jacobian; recompiled here via ``build_ode`` (no pickled callables).
        rates_fn_dill, rates_jac_fn_dill: LEGACY bundles only (base64 dill); used iff no srepr.
        integrate_dt_mask: optional bool array (n_rxns,). Reactions where
            True are integrated only over the simulation timestep instead
            of being solved to t -> infinity. Used for slow binding
            reactions that violate the fast-equilibrium assumption (e.g.
            DnaA-ADP, whose dissociation rate is much slower than the
            simulation timestep).
    """
    from scipy import integrate
    from viva_ecoli_core.library.symbolic_ode import equilibrium_rates

    _stoichMatrix = np.asarray(stoich_matrix)
    _rates_fwd = np.asarray(rates_fwd)
    _rates_rev = np.asarray(rates_rev)
    _mets_to_rxn_fluxes = np.asarray(mets_to_rxn_fluxes)
    _Rp = np.asarray(Rp)
    _Pp = np.asarray(Pp)
    _molecule_names = list(molecule_names) if molecule_names is not None else None
    if integrate_dt_mask is None:
        _integrate_dt_mask = np.zeros(_rates_fwd.shape, dtype=bool)
    else:
        _integrate_dt_mask = np.asarray(integrate_dt_mask, dtype=bool)
    _rates_fwd_ss = np.where(_integrate_dt_mask, 0.0, _rates_fwd)
    _rates_rev_ss = np.where(_integrate_dt_mask, 0.0, _rates_rev)
    _has_kinetic = bool(_integrate_dt_mask.any())

    _rates, _rates_jac = equilibrium_rates(
        symbolic_rates_srepr, symbolic_rates_jacobian_srepr, rates_fn_dill, rates_jac_fn_dill)

    def derivatives(t, y):
        return _stoichMatrix.dot(_rates[0](t, y, _rates_fwd, _rates_rev))

    def derivatives_jit(t, y):
        return _stoichMatrix.dot(_rates[1](t, y, _rates_fwd, _rates_rev))

    def derivatives_jacobian(t, y):
        return _stoichMatrix.dot(_rates_jac[0](t, y, _rates_fwd, _rates_rev))

    def derivatives_jacobian_jit(t, y):
        return _stoichMatrix.dot(_rates_jac[1](t, y, _rates_fwd, _rates_rev))

    # SS-only derivatives (kinetic-only reactions zeroed) — used in the
    # second integration phase so the remaining fast equilibria can settle.
    def derivatives_ss(t, y):
        return _stoichMatrix.dot(_rates[0](t, y, _rates_fwd_ss, _rates_rev_ss))

    def derivatives_ss_jit(t, y):
        return _stoichMatrix.dot(_rates[1](t, y, _rates_fwd_ss, _rates_rev_ss))

    def derivatives_jacobian_ss(t, y):
        return _stoichMatrix.dot(_rates_jac[0](t, y, _rates_fwd_ss, _rates_rev_ss))

    def derivatives_jacobian_ss_jit(t, y):
        return _stoichMatrix.dot(_rates_jac[1](t, y, _rates_fwd_ss, _rates_rev_ss))

    def _solve_ivp_to_completion(fun, jac, t_end, y0, phase):
        """Run ``solve_ivp`` with an LSODA→BDF fallback that falls back on a
        non-convergent *return*, not only on a raised error.

        ``solve_ivp`` does not raise when the integrator fails to converge: it
        returns a result with ``success is False``, and on a first-step failure
        it leaves ``sol.y`` an empty *list* rather than an ndarray (confirmed in
        scipy's ``_ivp/ivp.py``: with ``t_eval`` set, ``ys`` is only stacked
        into an array once at least one t_eval point is reached). The previous
        code broke out of the method loop on the first call that merely did not
        *raise*, then did ``sol.y.T`` — an opaque ``AttributeError: 'list'
        object has no attribute 'T'`` (#784). Here a non-convergent return is
        treated like a failed method: try the next integrator, and if all fail
        raise an informative, catchable ``RuntimeError`` carrying scipy's own
        diagnostic so the caller can record/skip the offending input instead of
        dying on an uninformative crash.
        """
        sol = None
        for method in ("LSODA", "BDF"):
            try:
                sol = integrate.solve_ivp(
                    fun, [0, t_end], y0, method=method,
                    t_eval=[0, t_end], jac=jac)
            except ValueError as e:
                print(f"Warning: switching solver method ({phase}), {e!r}")
                continue
            if sol.success:
                return sol
            print(f"Warning: {method} did not converge ({phase}, "
                  f"status={sol.status}): {sol.message!r}")
        detail = sol.message if sol is not None else "solver raised on every method"
        raise RuntimeError(
            f"Could not solve equilibrium {phase} ODE to steady state "
            f"(LSODA and BDF both failed: {detail})")

    def fluxes_and_molecules_to_SS(moleculeCounts, cellVolume, nAvogadro,
                                    random_state, time_limit=1e20,
                                    max_iter=100, jit=True,
                                    timestep=1.0,
                                    skip_kinetic_phase=False):
        # skip_kinetic_phase = True is used by ParCa's equilibrium-SS
        # convergence loop (step 5 fit_condition), which only needs the
        # binding equilibria to settle and must not advance irreversible
        # kinetic reactions like the DnaA-ATP intrinsic hydrolysis.
        y_init = moleculeCounts / (cellVolume * nAvogadro)

        deriv = derivatives_jit if jit else derivatives
        jac = derivatives_jacobian_jit if jit else derivatives_jacobian
        deriv_ss = derivatives_ss_jit if jit else derivatives_ss
        jac_ss = derivatives_jacobian_ss_jit if jit else derivatives_jacobian_ss

        # Phase 1: kinetic integration over `timestep` (only if any
        # reaction is flagged kinetic-only). The full rate equations
        # advance toward equilibrium for `timestep` seconds.
        if _has_kinetic and not skip_kinetic_phase:
            sol1 = _solve_ivp_to_completion(
                deriv, jac, timestep, y_init, "phase 1 (kinetic)")
            y_after_dt = sol1.y[:, -1].copy()
            y_after_dt[y_after_dt < 0] = 0
        else:
            y_after_dt = y_init

        # Phase 2: continue to steady state with kinetic-only reactions
        # disabled, so the fast equilibria settle around the phase-1
        # molecule pool without re-equilibrating the slow ones.
        sol = _solve_ivp_to_completion(
            deriv_ss, jac_ss, time_limit, y_after_dt, "phase 2 (steady state)")

        y = sol.y.T
        if np.any(y[-1, :] * (cellVolume * nAvogadro) <= -1):
            mols = y[-1, :] * (cellVolume * nAvogadro)
            raise ValueError(
                "Negative values at equilibrium steady state: "
                + _negative_ss_detail(mols, _molecule_names,
                                      input_counts=moleculeCounts))
        if np.linalg.norm(deriv_ss(0, y[-1, :]), np.inf) * (cellVolume * nAvogadro) > 1:
            raise RuntimeError("Did not reach steady state for equilibrium.")

        y[y < 0] = 0
        yMolecules = y * (cellVolume * nAvogadro)
        # Total delta = phase-1 advance + phase-2 advance = y_final - y_init,
        # so the molecule change captures both phases.
        dYMolecules = yMolecules[-1, :] - y_init * (cellVolume * nAvogadro)

        for i in range(max_iter):
            rxnFluxes = stochasticRound(
                random_state, np.dot(_mets_to_rxn_fluxes, dYMolecules))
            if np.all(moleculeCounts + _stoichMatrix.dot(rxnFluxes) >= 0):
                break
        else:
            raise ValueError("Negative counts in equilibrium steady state.")

        rxnFluxesN = -1.0 * (rxnFluxes < 0) * rxnFluxes
        rxnFluxesP = 1.0 * (rxnFluxes > 0) * rxnFluxes
        moleculesNeeded = np.dot(_Rp, rxnFluxesP) + np.dot(_Pp, rxnFluxesN)

        return rxnFluxes, moleculesNeeded

    return fluxes_and_molecules_to_SS


@register("two_component_system.ode_solver")
def two_component_system_ode_solver_factory(
        stoich_matrix_I, stoich_matrix_J, stoich_matrix_V,
        rates_fwd, rates_rev,
        independent_molecule_indexes, atp_reaction_reactant_mask,
        independent_molecules_atp_index, dependency_matrix,
        symbolic_rates_srepr=None, symbolic_rates_jacobian_srepr=None,
        rates_fn_dill=None, rates_jac_fn_dill=None):
    """Factory: two-component system ODE solver.

    Closure data from sim_data.process.two_component_system.
    """
    from scipy import integrate
    from viva_ecoli_core.library.symbolic_ode import tcs_rates

    _stoichMatrixI = np.asarray(stoich_matrix_I)
    _stoichMatrixJ = np.asarray(stoich_matrix_J)
    _stoichMatrixV = np.asarray(stoich_matrix_V)
    _rates_fwd = np.asarray(rates_fwd)
    _rates_rev = np.asarray(rates_rev)
    _independent_molecule_indexes = np.asarray(independent_molecule_indexes)
    _atp_reaction_reactant_mask = np.asarray(atp_reaction_reactant_mask)
    _independent_molecules_atp_index = int(independent_molecules_atp_index)
    _dependency_matrix = np.asarray(dependency_matrix)

    _rates, _rates_jac = tcs_rates(
        symbolic_rates_srepr, symbolic_rates_jacobian_srepr, rates_fn_dill, rates_jac_fn_dill)

    IVP_METHODS = ["LSODA", "BDF", "Radau", "RK45", "RK23", "DOP853"]

    def _build_stoich():
        shape = (_stoichMatrixI.max() + 1, _stoichMatrixJ.max() + 1)
        out = np.zeros(shape, np.float64)
        out[_stoichMatrixI, _stoichMatrixJ] = _stoichMatrixV
        return out

    _stoich_full = _build_stoich()

    def derivatives(t, y):
        return _stoich_full.dot(_rates[0](y, t))

    def derivatives_jit(t, y):
        return _stoich_full.dot(_rates[1](y, t))

    def derivatives_jacobian(t, y):
        return _stoich_full.dot(_rates_jac[0](y, t))

    def derivatives_jacobian_jit(t, y):
        return _stoich_full.dot(_rates_jac[1](y, t))

    def molecules_to_next_time_step(
            moleculeCounts, cellVolume, nAvogadro, timeStepSec,
            random_state, method="LSODA", min_time_step=None,
            jit=True, methods_tried=None):

        y_init = moleculeCounts / (cellVolume * nAvogadro)
        deriv = derivatives_jit if jit else derivatives
        jac = derivatives_jacobian_jit if jit else derivatives_jacobian

        sol = integrate.solve_ivp(
            deriv, [0, timeStepSec], y_init,
            method=method, t_eval=[0, timeStepSec],
            atol=1e-8, jac=jac)
        y = sol.y.T

        if np.any(y[-1, :] * (cellVolume * nAvogadro) <= -1e-3):
            if min_time_step and timeStepSec > min_time_step:
                return molecules_to_next_time_step(
                    moleculeCounts, cellVolume, nAvogadro,
                    timeStepSec / 2, random_state, method=method,
                    min_time_step=min_time_step, jit=jit)

            if methods_tried is None:
                methods_tried = set()
            methods_tried.add(method)
            for new_method in IVP_METHODS:
                if new_method in methods_tried:
                    continue
                print(f"Warning: switching to {new_method} method in TCS")
                return molecules_to_next_time_step(
                    moleculeCounts, cellVolume, nAvogadro,
                    timeStepSec, random_state, method=new_method,
                    min_time_step=min_time_step, jit=jit,
                    methods_tried=methods_tried)
            else:
                raise Exception("ODE for two-component systems has negative values.")

        y[y < 0] = 0
        yMolecules = y * (cellVolume * nAvogadro)
        dYMolecules = yMolecules[-1, :] - yMolecules[0, :]

        independentMoleculesCounts = np.round(
            dYMolecules[_independent_molecule_indexes])

        max_atp_rxns = moleculeCounts[_atp_reaction_reactant_mask].min()
        independentMoleculesCounts[_independent_molecules_atp_index] = np.fmin(
            independentMoleculesCounts[:_independent_molecules_atp_index].sum()
            + independentMoleculesCounts[(_independent_molecules_atp_index + 1):].sum(),
            max_atp_rxns)

        allMoleculesChanges = _dependency_matrix.dot(independentMoleculesCounts)

        negative = independentMoleculesCounts.copy()
        negative[negative > 0] = 0
        negative[_independent_molecules_atp_index] = (
            negative[:_independent_molecules_atp_index].sum()
            + negative[(_independent_molecules_atp_index + 1):].sum())
        moleculesNeeded = _dependency_matrix.dot(-negative).clip(min=0)
        positive = independentMoleculesCounts.copy()
        positive[positive < 0] = 0
        moleculesNeeded += _dependency_matrix.dot(-positive).clip(min=0)

        return moleculesNeeded, allMoleculesChanges

    return molecules_to_next_time_step


@register("external_state.get_import_constraints")
def get_import_constraints_factory(all_external_exchange_molecules):
    """Factory: import constraints from media composition."""
    def get_import_constraints(unconstrained, constrained, constraint_units):
        unconstrained_molecules = [
            mol_id in unconstrained
            for mol_id in all_external_exchange_molecules
        ]
        constrained_molecules = [
            mol_id in constrained
            for mol_id in all_external_exchange_molecules
        ]
        target = unum_to_pint(constraint_units).units
        constraints = [
            unum_to_pint(constrained.get(mol_id, np.nan * constraint_units))
            .to(target).magnitude
            for mol_id in all_external_exchange_molecules
        ]
        return unconstrained_molecules, constrained_molecules, constraints
    return get_import_constraints


@register("external_state.exchange_data_from_media")
def exchange_data_from_media_factory(saved_media, env_to_exchange_map,
                                      secretion_exchange_molecules,
                                      import_constraint_threshold,
                                      carbon_sources):
    """Factory: exchange data from media label."""
    units = _pint_units
    secretion_set = set(secretion_exchange_molecules)

    def exchange_data_from_concentrations(molecules):
        exchange_molecules = {
            env_to_exchange_map[mol]: conc for mol, conc in molecules.items()
        }
        importUnconstrainedExchangeMolecules = {
            mol_id for mol_id, conc in exchange_molecules.items()
            if conc >= import_constraint_threshold
        }
        externalExchangeMolecules = set(importUnconstrainedExchangeMolecules)
        importExchangeMolecules = set(importUnconstrainedExchangeMolecules)

        importConstrainedExchangeMolecules = {}
        oxygen_id = "OXYGEN-MOLECULE[p]"
        for cs_id in carbon_sources:
            if cs_id in importUnconstrainedExchangeMolecules:
                if oxygen_id in importUnconstrainedExchangeMolecules:
                    importConstrainedExchangeMolecules[cs_id] = 20.0 * (
                        units.mmol / units.g / units.h)
                else:
                    importConstrainedExchangeMolecules[cs_id] = 100.0 * (
                        units.mmol / units.g / units.h)
                importUnconstrainedExchangeMolecules.remove(cs_id)

        externalExchangeMolecules.update(secretion_set)
        return {
            "externalExchangeMolecules": externalExchangeMolecules,
            "importExchangeMolecules": importExchangeMolecules,
            "importConstrainedExchangeMolecules": importConstrainedExchangeMolecules,
            "importUnconstrainedExchangeMolecules": importUnconstrainedExchangeMolecules,
            "secretionExchangeMolecules": secretion_set,
        }

    def exchange_data_from_media(media_label):
        return exchange_data_from_concentrations(saved_media[media_label])

    return exchange_data_from_media


@register("growth_rate.get_ppGpp_conc")
def get_ppGpp_conc_factory(x_units_str, y_units_str, fit_params):
    """Factory: ppGpp concentration from doubling time."""
    units = _pint_units
    from wholecell.utils.fitting import interpolate_linearized_fit

    x_units = units.min
    y_units = units.pmol / units.L

    def get_ppGpp_conc(doubling_time):
        q = unum_to_pint(doubling_time)
        x = q.to(x_units).magnitude if hasattr(q, "magnitude") else float(q)
        return y_units * interpolate_linearized_fit(x, *fit_params)

    return get_ppGpp_conc


@register("getter.get_masses")
def get_masses_factory(all_total_masses, mass_units_value):
    """Factory: get molecular masses by ID."""
    units = _pint_units
    import re
    _compartment_tag = re.compile(r'\[.*\]')
    _mass_units = mass_units_value * units.g / units.mol

    def get_masses(mol_ids):
        masses = [
            all_total_masses[_compartment_tag.sub("", mol_id)]
            for mol_id in mol_ids
        ]
        return _mass_units * np.array(masses)

    return get_masses


@register("getter.get_mass")
def get_mass_factory(all_total_masses, mass_units_value):
    """Factory: get single molecular mass by ID."""
    units = _pint_units
    import re
    _compartment_tag = re.compile(r'\[.*\]')
    _mass_units = mass_units_value * units.g / units.mol

    def get_mass(mol_id):
        return _mass_units * all_total_masses[_compartment_tag.sub("", mol_id)]

    return get_mass


@register("metabolism.concentration_updates")
def concentration_updates_factory(default_concentrations_dict, exchange_fluxes,
                                   relative_changes, molecule_set_amounts,
                                   molecule_scale_factors, linked_metabolites):
    """Factory: concentration updates object for metabolism.

    Returns an object with concentrations_based_on_nutrients() method
    and linked_metabolites attribute.
    """
    u = _pint_units
    mol_per_L = u.mol / u.L

    # Reconstruct unit-bearing values for molecule_set_amounts. Anything
    # that already carries a unit (Unum from cache, pint Quantity from
    # earlier in the migration) is normalized through the bridge and
    # converted to mol/L.
    def _to_mol_per_L(v):
        if isinstance(v, (int, float)):
            return v * mol_per_L
        q = unum_to_pint(v)
        return q.to(mol_per_L) if hasattr(q, "magnitude") else v * mol_per_L
    _molecule_set_amounts = {k: _to_mol_per_L(v) for k, v in molecule_set_amounts.items()}

    class _ConcentrationUpdates:
        def __init__(self):
            self.default_concentrations_dict = default_concentrations_dict
            self.exchange_fluxes = exchange_fluxes
            self.relative_changes = relative_changes
            self.molecule_set_amounts = _molecule_set_amounts
            self.molecule_scale_factors = molecule_scale_factors
            self.linked_metabolites = linked_metabolites
            self.units = mol_per_L

        def concentrations_based_on_nutrients(self, media_id=None,
                                               imports=None,
                                               conversion_units=None):
            if conversion_units:
                conversion = self.units.to(unum_to_pint(conversion_units).units).magnitude
            else:
                conversion = self.units

            if imports is None and media_id is not None:
                imports = self.exchange_fluxes.get(media_id, set())

            concDict = self.default_concentrations_dict.copy()
            metaboliteTargetIds = sorted(concDict.keys())
            concentrations = conversion * np.array(
                [concDict[k] for k in metaboliteTargetIds])
            concDict = dict(zip(metaboliteTargetIds, concentrations))

            if imports is not None:
                if conversion_units:
                    conversion_to_no_units = unum_to_pint(conversion_units).to(self.units)

                if media_id in self.relative_changes:
                    for mol_id, conc_change in self.relative_changes[media_id].items():
                        if mol_id in concDict:
                            concDict[mol_id] *= conc_change

                for moleculeName, setAmount in self.molecule_set_amounts.items():
                    if (moleculeName in imports
                        and (moleculeName[:-3] + "[c]" not in self.molecule_scale_factors
                             or moleculeName == "L-SELENOCYSTEINE[c]")
                    ) or (moleculeName in self.molecule_scale_factors
                           and moleculeName[:-3] + "[p]" in imports):
                        if conversion_units:
                            setAmount = unum_to_pint(setAmount / conversion_to_no_units).magnitude
                        concDict[moleculeName] = setAmount

            for met, linked in self.linked_metabolites.items():
                concDict[met] = concDict[linked["lead"]] * linked["ratio"]

            return concDict

    return _ConcentrationUpdates()


@register("metabolism.exchange_constraints")
def exchange_constraints_factory(concentration_updates_obj):
    """Factory: exchange constraints for FBA.

    Takes a concentration_updates object (from the concentration_updates factory).
    """
    units = _pint_units

    def exchange_constraints(exchangeIDs, coefficient, targetUnits, media_id,
                             unconstrained, constrained,
                             concModificationsBasedOnCondition=None):
        newObjective = concentration_updates_obj.concentrations_based_on_nutrients(
            imports=unconstrained.union(constrained),
            media_id=media_id,
            conversion_units=targetUnits)

        if concModificationsBasedOnCondition is not None:
            newObjective.update(concModificationsBasedOnCondition)

        target = unum_to_pint(targetUnits).units
        coeff = unum_to_pint(coefficient)
        externalMoleculeLevels = np.zeros(len(exchangeIDs), np.float64)
        for index, moleculeID in enumerate(exchangeIDs):
            if moleculeID in unconstrained:
                externalMoleculeLevels[index] = np.inf
            elif moleculeID in constrained:
                externalMoleculeLevels[index] = (
                    unum_to_pint(constrained[moleculeID]) * coeff
                ).to(target).magnitude

        # Match v1 return order: (externalMoleculeLevels, newObjective)
        return externalMoleculeLevels, newObjective

    return exchange_constraints


@register("metabolism.get_kinetic_constraints")
def get_kinetic_constraints_factory(enzymes_expr, saturations_expr, kcats):
    """Factory: kinetic constraints from enzyme/substrate concentrations.

    Closure data from sim_data.process.metabolism:
        enzymes_expr: string expression for enzyme indexing
        saturations_expr: string expression for saturation calculation
        kcats: array (n_reactions × 3) of kcat values
    """
    units = _pint_units
    CONC_UNITS = units.umol / units.L

    _kcats = np.asarray(kcats)
    _compiled_enzymes = eval(f"lambda e: {enzymes_expr}")
    _compiled_saturation = eval(f"lambda s: {saturations_expr}")

    def get_kinetic_constraints(enzymes, substrates):
        enzs = unum_to_pint(enzymes).to(CONC_UNITS).magnitude
        subs = unum_to_pint(substrates).to(CONC_UNITS).magnitude

        capacity = np.array(_compiled_enzymes(enzs))[:, None] * _kcats
        saturation = np.array(
            [[min(v), sum(v) / len(v), max(v)] for v in _compiled_saturation(subs)]
        )
        return CONC_UNITS / units.s * capacity * saturation

    return get_kinetic_constraints


#: Mass-fraction fits captured for the biomass-concentrations factory. Each is a
#: ``(doubling_time_tck, rna_protein_ratio_tck)`` pair on the Mass dataclass.
_BIOMASS_MASS_FRACTION_FITS = (
    "protein", "rna", "lipid", "lps", "murein", "glycogen",
    "solublePool", "inorganicIon",
)

#: Submass-fraction lists captured for the biomass-concentrations factory.
_BIOMASS_FRACTION_LISTS = (
    ("glycogen", "_glycogenFractions"),
    ("murein", "_mureinFractions"),
    ("lps", "_LPSFractions"),
    ("lipid", "_lipidFractions"),
    ("ion", "_ionFractions"),
    ("soluble", "_solubleFractions"),
)


def _tck_to_data(tck):
    """Serialize a scipy splrep tck tuple ``(t, c, k)`` to plain JSON data."""
    t, c, k = tck
    return [np.asarray(t).tolist(), np.asarray(c).tolist(), int(k)]


def _data_to_tck(data):
    """Rebuild a scipy splrep tck tuple from :func:`_tck_to_data` output."""
    t, c, k = data
    return (np.asarray(t, dtype=float), np.asarray(c, dtype=float), int(k))


def build_biomass_concentrations_data(mass):
    """Extract the static closure data the biomass-concentrations factory needs.

    Called at config-build time with the live ``sim_data.mass`` (Mass dataclass).
    Returns a fully JSON-serializable dict (floats / lists / dicts / str) that
    :func:`get_biomass_as_concentrations_factory` rehydrates into the canonical
    ``Mass.getBiomassAsConcentrations`` computation. Magnitudes are captured in
    the exact units the method converts to, so the rebuilt values are identical.
    """
    from viva_ecoli_core.processes.parca.wholecell.utils import units as _u

    data = {
        "dry_mass_params": [float(x) for x in mass._dryMassParams],
        "cell_density_g_per_L": float(mass._cellDensity.asNumber(_u.g / _u.L)),
        "avg_cell_to_initial_cell_conversion_factor": float(
            mass.avg_cell_to_initial_cell_conversion_factor
        ),
        "cell_dry_mass_fraction": float(mass.cell_dry_mass_fraction),
        "cell_water_mass_fraction": float(mass.cell_water_mass_fraction),
        "c_period_s": float(mass._c_period.asNumber(_u.s)),
        "d_period_s": float(mass._d_period.asNumber(_u.s)),
        "chromosome_sequence_mass_g": float(mass.chromosome_sequence_mass.asNumber(_u.g)),
        "doubling_time_vector_min": [
            float(x) for x in mass._doubling_time_vector.asNumber(_u.min)
        ],
        "met_target_ids": [str(x) for x in mass._metTargetIds],
        "mws_g_per_mol": {
            str(k): float(v.asNumber(_u.g / _u.mol)) for k, v in mass._mws.items()
        },
    }
    for name, attr in _BIOMASS_FRACTION_LISTS:
        data[f"{name}_fractions"] = [
            {"metaboliteId": str(e["metaboliteId"]), "massFraction": float(e["massFraction"])}
            for e in getattr(mass, attr)
        ]
    for name in _BIOMASS_MASS_FRACTION_FITS:
        dt_tck, rp_tck = getattr(mass, f"_{name}MassFractionParams")
        data[f"{name}_fit"] = [_tck_to_data(dt_tck), _tck_to_data(rp_tck)]
    return data


@register("mass.get_biomass_as_concentrations")
def get_biomass_as_concentrations_factory(**data):
    """Factory: biomass metabolite concentrations from doubling time (+ rp_ratio).

    Rebuilds a data-only ``Mass`` shim from the serializable closure data produced
    by :func:`build_biomass_concentrations_data` and runs the **canonical**
    ``Mass.getBiomassAsConcentrations`` on it — bit-identical to the former bound
    method, including the ``rp_ratio`` path (``get_mass_fractions_from_rna_protein_ratio``)
    the old precomputed-table factory dropped. The serialized ``data`` is exactly
    what a native (Rust) reimplementation needs: the dry-mass linear fit, the
    mass-fraction spline fits, the submass fraction lists, molecular weights, and
    the cell mass/volume scalars.
    """
    from viva_ecoli_core.processes.parca.reconstruction.ecoli.dataclasses.growth_rate_dependent_parameters import (
        Mass,
    )
    from viva_ecoli_core.processes.parca.wholecell.utils import units as _u

    shim = Mass.__new__(Mass)
    shim._dryMassParams = list(data["dry_mass_params"])
    shim._cellDensity = (_u.g / _u.L) * data["cell_density_g_per_L"]
    shim.avg_cell_to_initial_cell_conversion_factor = data[
        "avg_cell_to_initial_cell_conversion_factor"
    ]
    shim.cell_dry_mass_fraction = data["cell_dry_mass_fraction"]
    shim.cell_water_mass_fraction = data["cell_water_mass_fraction"]
    shim._c_period = _u.s * data["c_period_s"]
    shim._d_period = _u.s * data["d_period_s"]
    shim.chromosome_sequence_mass = _u.g * data["chromosome_sequence_mass_g"]
    shim._doubling_time_vector = _u.min * np.asarray(
        data["doubling_time_vector_min"], dtype=float
    )
    shim._metTargetIds = list(data["met_target_ids"])
    shim._mws = {k: (_u.g / _u.mol) * v for k, v in data["mws_g_per_mol"].items()}
    for name, attr in _BIOMASS_FRACTION_LISTS:
        setattr(shim, attr, data[f"{name}_fractions"])
    for name in _BIOMASS_MASS_FRACTION_FITS:
        dt_data, rp_data = data[f"{name}_fit"]
        setattr(
            shim,
            f"_{name}MassFractionParams",
            (_data_to_tck(dt_data), _data_to_tck(rp_data)),
        )

    def get_biomass_as_concentrations(doubling_time, rp_ratio=None):
        return shim.getBiomassAsConcentrations(doubling_time, rp_ratio=rp_ratio)

    return get_biomass_as_concentrations


@register("metabolism.get_pathway_enzyme_counts_per_aa")
def get_pathway_enzyme_counts_per_aa_factory(enzyme_to_amino_acid_fwd,
                                              enzyme_to_amino_acid_rev):
    """Factory: enzyme counts per amino acid for supply calculation.

    Closure data from sim_data.process.metabolism:
        enzyme_to_amino_acid_fwd: array (n_enzymes × n_amino_acids)
        enzyme_to_amino_acid_rev: array (n_enzymes × n_amino_acids)
    """
    fwd = np.asarray(enzyme_to_amino_acid_fwd)
    rev = np.asarray(enzyme_to_amino_acid_rev)

    def get_pathway_enzyme_counts_per_aa(enzyme_counts):
        return enzyme_counts @ fwd, enzyme_counts @ rev

    return get_pathway_enzyme_counts_per_aa


@register("transcription.synth_prob_from_ppgpp")
def synth_prob_from_ppgpp_factory(exp_free, exp_ppgpp,
                                   ppgpp_growth_parameters,
                                   rna_deg_rates, wt_replication_coordinates,
                                   is_rRNA, ppgpp_km_squared):
    """Factory: synthesis probability as function of ppGpp concentration.

    Closure data from sim_data.process.transcription:
        exp_free: array (n_TUs,) — expression without ppGpp
        exp_ppgpp: array (n_TUs,) — expression with ppGpp
        ppgpp_growth_parameters: tuple (x_transform, y_transform, slope, intercept)
        rna_deg_rates: array (n_TUs,) — degradation rates in 1/s
        wt_replication_coordinates: array (n_TUs,) — WT replication coordinates
        is_rRNA: boolean array (n_TUs,)
        ppgpp_km_squared: float — squared KM for ppGpp binding
    """
    from wholecell.utils.fitting import interpolate_linearized_fit
    units = _pint_units

    exp_free = np.asarray(exp_free, dtype=float)
    exp_ppgpp = np.asarray(exp_ppgpp, dtype=float)
    rna_deg_rates = np.asarray(rna_deg_rates, dtype=float)
    wt_replication_coordinates = np.asarray(wt_replication_coordinates)
    is_rRNA = np.asarray(is_rRNA, dtype=bool)
    x_transform, y_transform, slope, intercept = ppgpp_growth_parameters

    def fraction_rnap_bound_ppgpp(ppgpp_val):
        return ppgpp_val ** 2 / (ppgpp_km_squared + ppgpp_val ** 2)

    def normalize(x):
        total = x.sum()
        if total > 0:
            return x / total
        return x

    PPGPP_CONC_UNITS = units.umol / units.L

    def synth_prob_from_ppgpp(ppgpp, copy_number, balanced_rRNA_prob=True):
        q = unum_to_pint(ppgpp)
        ppgpp_val = q.to(PPGPP_CONC_UNITS).magnitude if hasattr(q, "magnitude") else float(q)

        f_ppgpp = fraction_rnap_bound_ppgpp(ppgpp_val)

        # Emergent growth law (default): use the cell's real growth rate from the
        # mass trajectory; fall back to the fitted ppGpp->growth curve during init
        # (before any real growth) or when VIVA_ECOLI_CORE_GROWTH_LAW=fitted.
        g_emergent = emergent_growth_rate() if growth_law_mode() != "fitted" else None
        if g_emergent is not None and g_emergent > 0:
            growth = float(g_emergent)
        else:
            y = interpolate_linearized_fit(
                ppgpp_val, x_transform, y_transform, slope, intercept)
            growth = max(float(y), 0.0)
        tau = np.log(2) / growth / 60 if growth > 0 else 1e12

        loss = growth + rna_deg_rates
        n_avg_copy = copy_number(tau, wt_replication_coordinates)

        factor = loss / n_avg_copy
        prob = normalize(
            (exp_free * (1 - f_ppgpp) + exp_ppgpp * f_ppgpp) * factor
        )

        if balanced_rRNA_prob:
            prob[is_rRNA] = prob[is_rRNA].mean()

        return prob, factor

    return synth_prob_from_ppgpp
