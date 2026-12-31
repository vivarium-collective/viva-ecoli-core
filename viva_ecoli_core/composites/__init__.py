"""Composite generators for viva_ecoli_core architectures.

Importing this package forces the per-architecture modules to load, which
fires their ``@composite_generator`` decorators and registers the generators
in ``viva_superpowers.composite_generator._REGISTRY``.
"""

import dataclasses as _dataclasses

from viva_superpowers.composite_generator import _REGISTRY as _COMPOSITE_REGISTRY

from viva_ecoli_core.composites import (  # noqa: F401
    ecoli_baseline,
    ecoli_colony,
    # ecoli_structural (baseline_parsimony): the 3D structural composite. Its
    # module stays parsimony-free at import — pbg_parsimony / structural.build
    # are pulled only lazily (inside the core_extensions hook and Step bodies),
    # so this eager import does NOT break the lean-core invariant
    # (tests/test_no_parsimony.py).
    ecoli_structural,
    # ecoli_population / parca_prep are no longer @composite_generators (fold
    # 2026-12-19): their builders are now MODES of ecoli_baseline / parca
    # respectively. They stay imported for their preserved helper functions
    # (baseline_population, add_population_aggregator, build_parca_prep_document);
    # they register nothing.
    ecoli_population,
    parca,
    parca_prep,
    vecoli,
)


# --- Alias registration -----------------------------------------------------
# A generator ids as ``{__module__}.{name}``; because module slug == composite
# name (e.g. ``ecoli_baseline`` in ``ecoli_baseline.py``), that id DOUBLES to
# ``viva_ecoli_core.composites.ecoli_baseline.ecoli_baseline``. The dashboard resolver
# matches on the trailing segment after ``.composites.``, so studies that
# reference the short ``ecoli_baseline`` need a clean-id alias whose trailing
# segment is exactly that. All alias keys point at the identical
# ``GeneratorEntry.func``, so ``build_composite`` dedupes them by function
# identity rather than raising "ambiguous architecture name".
def _register_alias(alias_id: str, source_id: str) -> None:
    orig = _COMPOSITE_REGISTRY.get(source_id)
    if orig is not None and alias_id not in _COMPOSITE_REGISTRY:
        _COMPOSITE_REGISTRY[alias_id] = _dataclasses.replace(orig, id=alias_id)


def _register_clean_alias(name: str, module: str | None = None) -> None:
    module = module or name
    _register_alias(f"viva_ecoli_core.composites.{name}",
                    f"viva_ecoli_core.composites.{module}.{name}")


# The ecoli_* whole-cell family was renamed from the legacy ``baseline*`` /
# ``colony`` scheme (2026-07). Every in-repo reference (workspace studies,
# scripts, tests, committed composite-state snapshots) was updated to the new
# ids in the same change, so no legacy-id alias is registered — a stale
# ``baseline`` id resolving silently would only hide a missed reference.
for _new in (
    "ecoli_baseline",
    "ecoli_colony",
    "ecoli_structural",
    "parca",
    "vecoli",
):
    _register_clean_alias(_new)


# The four focused @composite_generator modules (fold 2026-12-19). The folded
# helper modules (ecoli_population, parca_prep) are still importable but are not
# listed here, as they register no composite.
__all__ = [
    "ecoli_baseline",
    "ecoli_colony",
    "ecoli_structural",
    "parca",
    "vecoli",
]
