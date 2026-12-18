"""The type of EcoliWCM's ``perturbations`` config: a document's map of transcription unit ids to synthesis
probabilities, held exactly as the document wrote it.

Held as written so ``check_perturbations`` (viva_ecoli_core/cli/build_cache.py) sees what the document said. A typed
``map[float]`` coerces first: a document's ``"x"``, ``true``, ``null`` or ``[0.1]`` becomes 0.0 (a unit fixed at zero) and
a bare list, string or number becomes ``{}`` (a silent wild-type cell). An untyped field holds the value as written but
serializes as ``{}``, so ``Composite.save()`` (compose-api writes ``state_*.pbg`` on every run) would record a perturbed
cell as wild type. This type does neither: nothing is coerced, and the value is serialized as it is.
"""

from dataclasses import dataclass

from bigraph_schema.methods import serialize
from bigraph_schema.schema import Node


@dataclass(kw_only=True)
class PerturbationMap(Node):
    """A value this type holds is whatever the document gave; ``check_perturbations`` refuses what is not a map of
    unit ids to numbers in [0, 1]."""


@serialize.dispatch
def serialize(schema: PerturbationMap, state):
    return state
