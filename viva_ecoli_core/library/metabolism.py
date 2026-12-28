"""Pure, data-fed metabolism calculators.

Lifted verbatim from the ``metabolism.concentration_updates`` and ``metabolism.get_kinetic_constraints``
function-registry factories; the closure data is now an explicit plain ``data`` dict (the config block).
"""
import numpy as np

from viva_ecoli_core.library.unit_bridge import unum_to_pint
from viva_ecoli_core.types.quantity import ureg as _pint_units


# Run-scoped memo: this is a pure function of (data, media_id, imports,
# conversion_units); in a fixed-media run every call returns the identical dict,
# but it was recomputed from scratch each timestep (profile: ~6 ms/call, every
# metabolism tick). Cache keyed on all four inputs, so a media/import change is a
# miss and recomputes — correctness (and the bit-for-bit parity gate) is unaffected.
# Keyed on id(data): the config block lives for the whole process, so its identity
# is a stable, cheap proxy for its (array-laden, expensive-to-hash) contents.
_CONC_NUTRIENTS_CACHE: dict = {}


def _conc_cache_key(data, media_id, imports, conversion_units):
    imp = frozenset(imports) if imports is not None else None
    cu = None if conversion_units is None else str(conversion_units)
    return (id(data), media_id, imp, cu)


def concentrations_based_on_nutrients(data, media_id=None, imports=None, conversion_units=None):
    """Metabolite target concentrations for a media / import set (memoized wrapper).

    Pure function of its inputs; see ``_CONC_NUTRIENTS_CACHE``. Returns a fresh
    shallow copy each call so callers may freely ``.update()`` the result.
    """
    key = _conc_cache_key(data, media_id, imports, conversion_units)
    hit = _CONC_NUTRIENTS_CACHE.get(key)
    if hit is None:
        hit = _concentrations_based_on_nutrients_impl(
            data, media_id=media_id, imports=imports, conversion_units=conversion_units)
        _CONC_NUTRIENTS_CACHE[key] = hit
    return dict(hit)


def _concentrations_based_on_nutrients_impl(data, media_id=None, imports=None, conversion_units=None):
    """Metabolite target concentrations for a media / import set.

    ``data``: ``default_concentrations_dict``, ``exchange_fluxes``, ``relative_changes``,
    ``molecule_set_amounts``, ``molecule_scale_factors``, ``linked_metabolites``.
    """
    u = _pint_units
    mol_per_L = u.mol / u.L
    default_concentrations_dict = data["default_concentrations_dict"]
    exchange_fluxes = data["exchange_fluxes"]
    relative_changes = data["relative_changes"]
    molecule_scale_factors = data["molecule_scale_factors"]
    linked_metabolites = data["linked_metabolites"]

    # Reconstruct unit-bearing values for molecule_set_amounts. Anything
    # that already carries a unit (Unum from cache, pint Quantity from
    # earlier in the migration) is normalized through the bridge and
    # converted to mol/L.
    def _to_mol_per_L(v):
        if isinstance(v, (int, float)):
            return v * mol_per_L
        q = unum_to_pint(v)
        return q.to(mol_per_L) if hasattr(q, "magnitude") else v * mol_per_L
    molecule_set_amounts = {k: _to_mol_per_L(v) for k, v in data["molecule_set_amounts"].items()}
    units = mol_per_L

    if conversion_units:
        conversion = (1 * units).to(unum_to_pint(conversion_units).units).magnitude
    else:
        conversion = units

    if imports is None and media_id is not None:
        imports = exchange_fluxes.get(media_id, set())

    concDict = default_concentrations_dict.copy()
    metaboliteTargetIds = sorted(concDict.keys())
    concentrations = conversion * np.array(
        [concDict[k] for k in metaboliteTargetIds])
    concDict = dict(zip(metaboliteTargetIds, concentrations))

    if imports is not None:
        if conversion_units:
            conversion_to_no_units = unum_to_pint(conversion_units).to(units)

        if media_id in relative_changes:
            for mol_id, conc_change in relative_changes[media_id].items():
                if mol_id in concDict:
                    concDict[mol_id] *= conc_change

        for moleculeName, setAmount in molecule_set_amounts.items():
            if (moleculeName in imports
                and (moleculeName[:-3] + "[c]" not in molecule_scale_factors
                     or moleculeName == "L-SELENOCYSTEINE[c]")
            ) or (moleculeName in molecule_scale_factors
                   and moleculeName[:-3] + "[p]" in imports):
                if conversion_units:
                    setAmount = unum_to_pint(setAmount / conversion_to_no_units).magnitude
                concDict[moleculeName] = setAmount

    for met, linked in linked_metabolites.items():
        concDict[met] = concDict[linked["lead"]] * linked["ratio"]

    return concDict


def _as_number_umol_per_L(q):
    from unum import Unum
    from unum.units import L as _L, umol as _umol

    from viva_ecoli_core.library.unit_bridge import pint_to_unum

    u = q if isinstance(q, Unum) else pint_to_unum(q)
    return u.asNumber(_umol / _L)


def get_kinetic_constraints(data, enzymes, substrates):
    """Kinetic reaction-flux constraints from enzyme/substrate concentrations.

    ``data``: ``enzymes_expr`` / ``saturations_expr`` (string expressions), ``kcats`` (n_reactions x 3).
    """
    units = _pint_units
    CONC_UNITS = units.umol / units.L

    _kcats = np.asarray(data["kcats"])
    _compiled_enzymes = eval(f"lambda e: {data['enzymes_expr']}")
    _compiled_saturation = eval(f"lambda s: {data['saturations_expr']}")

    # Strip units with the SAME (Unum ``asNumber``) arithmetic as the original
    # ``Metabolism.get_kinetic_constraints`` (x / 0.001, not pint's x * 1000): the two
    # differ by 1 ulp and the whole-cell parity gate is bit-for-bit.
    enzs = _as_number_umol_per_L(enzymes)
    subs = _as_number_umol_per_L(substrates)

    capacity = np.array(_compiled_enzymes(enzs))[:, None] * _kcats
    saturation = np.array(
        [[min(v), sum(v) / len(v), max(v)] for v in _compiled_saturation(subs)]
    )
    return CONC_UNITS / units.s * capacity * saturation


def exchange_constraints(data, exchangeIDs, coefficient, targetUnits, media_id,
                         unconstrained, constrained,
                         concModificationsBasedOnCondition=None):
    """Homeostatic objective + external-molecule levels for the current media.

    Lifted verbatim from the ``metabolism.exchange_constraints`` registry factory;
    ``data`` is the ``concentration_updates`` data block.
    """
    newObjective = concentrations_based_on_nutrients(
        data,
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
