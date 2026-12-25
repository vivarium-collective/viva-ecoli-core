"""Model manifest — the baseline model written out as a declarative inventory.

The per-process rate-law model files (``models/tcs.yaml``, ``models/equilibrium.yaml``)
are the *leaves* of the declarative model; this manifest is the *trunk*: the full
set of param-DB configs that ParCa materializes, each tied to the provenance
builder that produces it and to its declarative model file where one exists.

It is **generated**, not hand-maintained — the backbone is
``core._CACHE_CONFIG_NAMES`` (the exact param-DB materialize surface) and the
config -> builder provenance is read straight from ``LoadSimData.get_config_by_name``.
A validated commit (``models/ecoli_baseline.manifest.yaml``) is checked against the
generator in CI, so it can never silently drift from the code.

This realizes the reproducibility goal: the model's structure and provenance are
readable in one file, independent of the imperative composite builder — the first
step toward a manifest a different engine could compile.
"""
from __future__ import annotations

import ast
import inspect
import textwrap
from pathlib import Path

# config name -> model file, relative to the viva_ecoli_core package root.
# Only the processes whose rate law is stated declaratively appear here.
_MODEL_FILES = {
    "ecoli-two-component-system": "declarative/models/tcs.yaml",
    "ecoli-equilibrium": "declarative/models/equilibrium.yaml",
}


def default_manifest_path() -> Path:
    """Path to the committed, generated manifest YAML."""
    return Path(__file__).parent / "models" / "ecoli_baseline.manifest.yaml"


def _dispatch_mapping() -> dict[str, str]:
    """Extract ``{config_name: builder_method_name}`` from the live
    ``LoadSimData.get_config_by_name`` dispatch, by parsing its source.

    Faithful and bundle-free: no sim_data instance is built, and the mapping
    tracks the code automatically because it is read from the dispatch dict
    literal (``"ecoli-equilibrium": self.get_equilibrium_config``).
    """
    from viva_ecoli_core.library.sim_data import LoadSimData

    src = textwrap.dedent(inspect.getsource(LoadSimData.get_config_by_name))
    tree = ast.parse(src)
    mapping: dict[str, str] = {}
    for node in ast.walk(tree):
        # find:  name_config_mapping = { "<name>": self.<method>, ... }
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "name_config_mapping"
            for t in node.targets
        ):
            if isinstance(node.value, ast.Dict):
                for key, val in zip(node.value.keys, node.value.values):
                    if (
                        isinstance(key, ast.Constant)
                        and isinstance(val, ast.Attribute)
                        and isinstance(val.value, ast.Name)
                        and val.value.id == "self"
                    ):
                        mapping[key.value] = val.attr
    if not mapping:
        raise RuntimeError(
            "could not extract name_config_mapping from "
            "LoadSimData.get_config_by_name — the dispatch shape changed"
        )
    return mapping


def generate_manifest() -> dict:
    """Build the baseline model manifest from the live registry.

    The process list is exactly ``core._CACHE_CONFIG_NAMES`` (the param-DB
    materialize surface), in that order, each annotated with its provenance
    builder and declarative model file.
    """
    from viva_ecoli_core import core

    dispatch = _dispatch_mapping()
    processes = []
    for name in core._CACHE_CONFIG_NAMES:
        processes.append(
            {
                "param_db_config": name,
                "builder": dispatch.get(name),
                "model_file": _MODEL_FILES.get(name),
            }
        )
    return {
        "model": "ecoli_baseline",
        "description": (
            "The baseline E. coli whole-cell model, written out as its param-DB "
            "provenance surface. Each entry is a config that ParCa materializes "
            "into the param DB and the sim consumes; declarative processes also "
            "name the model file that states their rate law."
        ),
        "provenance": (
            "ParCa -> materialize (core._CACHE_CONFIG_NAMES) -> "
            "LoadSimData.get_config_by_name -> param DB -> sim"
        ),
        "processes": processes,
    }
