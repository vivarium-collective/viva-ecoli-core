"""Declarative mathematical model files for viva_ecoli_core processes.

A model file (YAML) states a process as its true mathematical method — symbols,
species, reactions (stoichiometry + symbolic rate law), parameters, and a
contract — and compiles to the engine's existing symbolic-ODE path. See
docs/design/2026-12-25-declarative-model-and-contracts-design.md.
"""
from viva_ecoli_core.declarative.model_spec import (
    ModelSpec, Reaction, Symbol, SpecError, load_model_spec,
)

__all__ = ["ModelSpec", "Reaction", "Symbol", "SpecError", "load_model_spec"]
