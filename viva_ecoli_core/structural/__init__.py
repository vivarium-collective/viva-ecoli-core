"""3D structural E. coli — pack a viva_ecoli_core molecular state into a 3D cell via
pbg-parsimony, and render it in the bundled webapp / online viewer.

- :func:`build_model` — the bridge (state → ingredients → ``pbg_parsimony.build_pack``).
- ``parsimony-ecoli`` composite — the process-bigraph wiring (see :mod:`viva_ecoli_core.structural.composite`).

This package *imports* viva_ecoli_core (for the molecular state + cell-envelope geometry)
and pbg-parsimony (the packing engine); neither is vendored.
"""
from viva_ecoli_core.structural.build import build_model, select_ingredients, load_state, categorize
from viva_ecoli_core.structural import composite  # noqa: F401 — registers the "parsimony-ecoli" composite

__all__ = ["build_model", "select_ingredients", "load_state", "categorize", "composite"]
