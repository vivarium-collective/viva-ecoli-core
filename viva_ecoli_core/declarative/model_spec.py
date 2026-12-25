"""Model-file schema, loader and validator for a declarative reaction-ODE process.

A model file declares a process as its true mathematical method:

  * ``symbols``     — a legend (unit + description) for every name used.
  * ``species``     — the ODE state variables ``y`` (order is significant).
  * ``parameters``  — numeric constants referenced by rate laws.
  * ``reactions``   — each a stoichiometry column + an infix rate-law expression
                      ``r_j(y)`` over species and parameters.
  * ``contract``    — the method statement, conserved moieties, and requires/ensures.

The loader validates structure, that every reaction's stoichiometry names a
declared species, and that every rate law parses and references only declared
species/parameters. Any problem raises :class:`SpecError`.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import sympy
import yaml


class SpecError(ValueError):
    """Any structural or expression problem in a model file."""


@dataclass
class Symbol:
    name: str
    unit: str = ""
    description: str = ""


@dataclass
class Reaction:
    """A reaction in one of two forms.

    * explicit    — ``stoichiometry`` + an infix ``rate`` expression.
    * mass-action — ``reactants``/``products`` + ``rate_fwd``/``rate_rev``; the
      net stoichiometry is derived (reactants negative, products positive) and
      the rate is generated as mass-action over the *net* stoichiometry, matching
      the reconstruction's ``_make_y_dy``.
    """
    id: str
    stoichiometry: dict[str, int]
    rate: str | None = None
    reactants: dict[str, int] | None = None
    products: dict[str, int] | None = None
    rate_fwd: float | None = None
    rate_rev: float | None = None

    @property
    def is_mass_action(self) -> bool:
        return self.rate_fwd is not None


@dataclass
class Feature:
    """An optional, conditionally-activated extension to the base network.

    A feature surfaces a previously-buried imperative augmentation into the
    declarative layer: its reactions are compiled into the network only when
    sim_data enables the feature. ``adds_species`` are state variables absent
    from the base ``species`` list (so the base compiles unchanged)."""
    name: str
    description: str = ""
    reference: str = ""
    adds_species: list[str] = field(default_factory=list)
    reactions: list[Reaction] = field(default_factory=list)


@dataclass
class ModelSpec:
    name: str
    symbols: dict[str, Symbol]
    species: list[str]
    parameters: dict[str, float]
    reactions: list[Reaction]
    kinetics: str = "explicit"
    contract: dict = field(default_factory=dict)
    features: dict[str, Feature] = field(default_factory=dict)

    def allowed_names(self) -> set[str]:
        """Names a rate law may reference: species and parameters."""
        return set(self.species) | set(self.parameters)


def load_model_spec(path: str) -> ModelSpec:
    """Load, build and validate a model file. Raises :class:`SpecError`."""
    with open(path) as fh:
        raw = yaml.safe_load(fh)
    if not isinstance(raw, dict):
        raise SpecError(f"model file {path!r} is not a mapping")

    try:
        name = str(raw["name"])
        species = list(raw["species"])
        parameters = {str(k): float(v) for k, v in (raw.get("parameters") or {}).items()}
        raw_reactions = list(raw["reactions"])
    except (KeyError, TypeError, ValueError) as e:
        raise SpecError(f"malformed model file {path!r}: {e}") from e

    symbols = {
        str(k): Symbol(name=str(k), unit=str(v.get("unit", "")),
                       description=str(v.get("description", "")))
        for k, v in (raw.get("symbols") or {}).items()
    }

    spec = ModelSpec(
        name=name, symbols=symbols, species=species, parameters=parameters,
        reactions=[], kinetics=str(raw.get("kinetics", "explicit")),
        contract=raw.get("contract") or {},
    )
    allowed = spec.allowed_names()
    sp_set = set(species)

    for rr in raw_reactions:
        if "reactants" in rr or "products" in rr or "rate_fwd" in rr:
            spec.reactions.append(_parse_mass_action(path, rr, sp_set))
        else:
            spec.reactions.append(_parse_explicit(path, rr, sp_set, allowed))

    for fname, fraw in (raw.get("features") or {}).items():
        spec.features[str(fname)] = _parse_feature(path, str(fname), fraw, sp_set)

    return spec


def _parse_feature(path, fname, fraw, base_species) -> Feature:
    """Parse one optional feature. Its reactions are mass-action over the base
    species plus the feature's own ``adds_species``."""
    if not isinstance(fraw, dict):
        raise SpecError(f"feature {fname!r} in {path!r} is not a mapping")
    adds = [str(s) for s in (fraw.get("adds_species") or [])]
    relaxed = set(base_species) | set(adds)
    reactions = [_parse_mass_action(path, rr, relaxed)
                 for rr in (fraw.get("reactions") or [])]
    return Feature(name=fname, description=str(fraw.get("description", "")),
                   reference=str(fraw.get("reference", "")),
                   adds_species=adds, reactions=reactions)


def _parse_explicit(path, rr, sp_set, allowed) -> Reaction:
    try:
        rid = str(rr["id"])
        stoich = {str(k): int(v) for k, v in rr["stoichiometry"].items()}
        rate = str(rr["rate"])
    except (KeyError, TypeError, ValueError) as e:
        raise SpecError(f"malformed reaction in {path!r}: {e}") from e
    bad = set(stoich) - sp_set
    if bad:
        raise SpecError(
            f"reaction {rid!r} stoichiometry names undeclared species {sorted(bad)}")
    _validate_rate(rid, rate, allowed)
    return Reaction(id=rid, stoichiometry=stoich, rate=rate)


def _parse_mass_action(path, rr, sp_set) -> Reaction:
    try:
        rid = str(rr["id"])
        reactants = {str(k): int(v) for k, v in (rr.get("reactants") or {}).items()}
        products = {str(k): int(v) for k, v in (rr.get("products") or {}).items()}
        rate_fwd = float(rr["rate_fwd"])
        rate_rev = float(rr["rate_rev"])
    except (KeyError, TypeError, ValueError) as e:
        raise SpecError(f"malformed mass-action reaction in {path!r}: {e}") from e
    bad = (set(reactants) | set(products)) - sp_set
    if bad:
        raise SpecError(
            f"reaction {rid!r} names undeclared species {sorted(bad)}")
    # net stoichiometry: products minus reactants (reactants consumed)
    stoich: dict[str, int] = {}
    for sp_name, c in reactants.items():
        stoich[sp_name] = stoich.get(sp_name, 0) - c
    for sp_name, c in products.items():
        stoich[sp_name] = stoich.get(sp_name, 0) + c
    stoich = {k: v for k, v in stoich.items() if v != 0}
    return Reaction(id=rid, stoichiometry=stoich, reactants=reactants,
                    products=products, rate_fwd=rate_fwd, rate_rev=rate_rev)


def _validate_rate(rid: str, rate: str, allowed: set[str]) -> None:
    """Parse ``rate`` and confirm its free symbols are all declared."""
    local = {n: sympy.Symbol(n) for n in allowed}
    try:
        expr = sympy.sympify(rate, locals=local)
    except (sympy.SympifyError, SyntaxError, TypeError, AttributeError) as e:
        raise SpecError(f"reaction {rid!r} rate {rate!r} does not parse: {e}") from e
    unknown = {s.name for s in expr.free_symbols} - allowed
    if unknown:
        raise SpecError(
            f"reaction {rid!r} rate references undeclared symbols {sorted(unknown)}")
