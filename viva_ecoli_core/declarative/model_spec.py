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
    id: str
    stoichiometry: dict[str, int]
    rate: str


@dataclass
class ModelSpec:
    name: str
    symbols: dict[str, Symbol]
    species: list[str]
    parameters: dict[str, float]
    reactions: list[Reaction]
    contract: dict = field(default_factory=dict)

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
        reactions=[], contract=raw.get("contract") or {},
    )
    allowed = spec.allowed_names()

    for rr in raw_reactions:
        try:
            rid = str(rr["id"])
            stoich = {str(k): int(v) for k, v in rr["stoichiometry"].items()}
            rate = str(rr["rate"])
        except (KeyError, TypeError, ValueError) as e:
            raise SpecError(f"malformed reaction in {path!r}: {e}") from e

        bad = set(stoich) - set(species)
        if bad:
            raise SpecError(
                f"reaction {rid!r} stoichiometry names undeclared species {sorted(bad)}")

        _validate_rate(rid, rate, allowed)
        spec.reactions.append(Reaction(id=rid, stoichiometry=stoich, rate=rate))

    return spec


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
