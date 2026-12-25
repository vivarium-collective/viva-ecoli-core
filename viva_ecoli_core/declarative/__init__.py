"""Declarative mathematical model files for viva_ecoli_core processes.

A model file (YAML) states a process as its true mathematical method — symbols,
species, reactions (stoichiometry + symbolic rate law), parameters, and a
contract — and compiles to the engine's existing symbolic-ODE path. See
docs/design/2026-12-25-declarative-model-and-contracts-design.md.
"""
from viva_ecoli_core.declarative.model_spec import (
    ModelSpec, Reaction, Symbol, Feature, SpecError, load_model_spec,
)
from viva_ecoli_core.declarative.tcs_config import (
    default_tcs_model_path, tcs_ode_data,
)
from viva_ecoli_core.declarative.equilibrium_config import (
    default_equilibrium_model_path, equilibrium_ode_data,
)
from viva_ecoli_core.declarative.model_manifest import (
    default_manifest_path, generate_manifest,
)
from viva_ecoli_core.declarative.model_compiler import (
    appropriate_modules, compile_from_manifest, contract_coverage_gaps,
)
from viva_ecoli_core.declarative.model_builder import build_pbg_definition
from viva_ecoli_core.declarative.model_generate import (
    generate_equilibrium_spec, generate_tcs_spec,
    generate_equilibrium_model_file, generate_tcs_model_file, write_model_file,
)

__all__ = [
    "ModelSpec", "Reaction", "Symbol", "Feature", "SpecError", "load_model_spec",
    "default_tcs_model_path", "tcs_ode_data",
    "default_equilibrium_model_path", "equilibrium_ode_data",
    "default_manifest_path", "generate_manifest",
    "appropriate_modules", "compile_from_manifest", "contract_coverage_gaps",
    "build_pbg_definition",
    "generate_equilibrium_spec", "generate_tcs_spec",
    "generate_equilibrium_model_file", "generate_tcs_model_file", "write_model_file",
]
