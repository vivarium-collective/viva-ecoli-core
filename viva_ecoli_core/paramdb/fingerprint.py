"""Content fingerprinting for the parameter DB (Phase 2, Task 4).

Two primitives:

* :func:`normalized_source_hash` — the "harmless edit = no refit" primitive. It
  parses a Python source with :mod:`ast`, STRIPS docstrings (module/class/
  function) and — because comments never enter the AST — comments too, then
  re-emits canonical source with :func:`ast.unparse` and hashes it. A comment-
  or docstring-only edit therefore hashes identically; a real code change does
  not.

* :func:`fit_content_key` — a stable hash over everything that determines the
  *numbers* a ParCa fit produces, so a stored parameter DB can be discovered by
  it and never mistaken for one built from different inputs. It composes:

    1. the AST-normalized import-closure of the FIT code path (first-party
       modules only — ``viva_ecoli_core.*`` and ``ecoli_sources.*``; third-party
       code is captured via ``tool_versions``, not walked);
    2. ecoli-sources identity (``sources_identity``, defaulting to the installed
       ``ecoli_sources`` version);
    3. the fit build-params that change numbers (mode / rnaseq source+cross-fill
       / condition / media / seed / n_seeds / allow_partial_fit / strain
       identity / operons, and the env-driven ``growth_law_mode`` /
       emergent-growth EMA / env ``n_seeds``) — pure-resource params
       (``cpus``, ``resume_from_step``) are EXCLUDED;
    4. tool versions (defaulting to :func:`cache_version.probe_context`);
    5. a provenance projection (the ``viva_ecoli_core`` code commit, via
       :mod:`run_provenance`).

The import-closure walk is static (file reads + ``ast`` only — no module bodies
are executed) and is seeded from the ParCa fit entry points; see
:data:`_FIT_SEED_MODULES`.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
from functools import lru_cache
from pathlib import Path

import viva_ecoli_core
from viva_ecoli_core.library.cache_version import probe_context


# --- AST-normalized source hash --------------------------------------------
def _strip_docstrings(tree: ast.AST) -> ast.AST:
    """Remove module/class/function docstrings from ``tree`` in place."""
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef,
                             ast.ClassDef)):
            body = node.body
            if (body and isinstance(body[0], ast.Expr)
                    and isinstance(body[0].value, ast.Constant)
                    and isinstance(body[0].value.value, str)):
                node.body = body[1:] or [ast.Pass()]
    return tree


def normalized_source_hash(source: str) -> str:
    """SHA-256 of ``source`` after stripping comments + docstrings and
    re-emitting canonical source via :func:`ast.unparse`.

    Comments are dropped inherently (they are not represented in the AST);
    docstrings are stripped explicitly. Two sources differing only by comments
    or docstrings therefore hash equal, while any real code change hashes
    differently. A source that does not parse falls back to hashing its raw
    bytes (so an unparseable fixture still produces a stable, distinguishing
    value rather than raising).
    """
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return hashlib.sha256(source.encode("utf-8")).hexdigest()
    _strip_docstrings(tree)
    ast.fix_missing_locations(tree)
    canonical = ast.unparse(tree)
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


# --- first-party import-closure walk ---------------------------------------
#: Package roots walked for the closure. Third-party code is NOT walked (it is
#: captured by ``tool_versions``); everything under these is.
_FIRST_PARTY_PREFIXES = ("viva_ecoli_core", "ecoli_sources")

#: The ParCa fit entry points the closure is seeded from. Walking their
#: first-party imports (including imports inside function bodies — ``ast.walk``
#: sees them) transitively reaches the reconstruction, fitting and source-bundle
#: modules. Listed explicitly so the walked set is auditable and does not depend
#: on which imports happen to be top-level.
_FIT_SEED_MODULES = (
    "viva_ecoli_core.cli.parca",
    "viva_ecoli_core.processes.parca.composite",
    "viva_ecoli_core.processes.parca.steps",
    "viva_ecoli_core.processes.parca.steps.step_01_initialize",
    "viva_ecoli_core.processes.parca.steps.step_02_input_adjustments",
    "viva_ecoli_core.processes.parca.steps.step_03_basal_specs",
    "viva_ecoli_core.processes.parca.steps.step_04_tf_condition_specs",
    "viva_ecoli_core.processes.parca.steps.step_05_fit_condition",
    "viva_ecoli_core.processes.parca.steps.step_06_promoter_binding",
    "viva_ecoli_core.processes.parca.steps.step_07_adjust_promoters",
    "viva_ecoli_core.processes.parca.steps.step_08_set_conditions",
    "viva_ecoli_core.processes.parca.steps.step_09_final_adjustments",
    "viva_ecoli_core.processes.parca.steps.step_10_write_sim_input",
    "viva_ecoli_core.processes.parca.fitting",
    "viva_ecoli_core.processes.parca.data_loader",
    "viva_ecoli_core.processes.parca.reconstruction.ecoli.knowledge_base_raw",
    "viva_ecoli_core.processes.parca.reconstruction.ecoli.sources",
)


def _is_first_party(name: str) -> bool:
    top = name.split(".", 1)[0]
    return top in _FIRST_PARTY_PREFIXES


@lru_cache(maxsize=None)
def _package_base(top: str) -> Path | None:
    """Directory holding the top-level package ``top``, or ``None``.

    Resolved from an already-importable package's ``__file__`` so no submodule
    body is executed. ``viva_ecoli_core`` is resolved directly; ``ecoli_sources`` is
    located via its (lightweight) top-level import.
    """
    if top == "viva_ecoli_core":
        return Path(viva_ecoli_core.__file__).resolve().parent
    try:
        import importlib
        mod = importlib.import_module(top)
        if getattr(mod, "__file__", None):
            return Path(mod.__file__).resolve().parent
    except Exception:
        return None
    return None


def _module_file(name: str) -> Path | None:
    """Static source-file path for dotted module ``name`` (no import executed),
    or ``None`` if it is not a first-party source file (e.g. an attribute name,
    or a namespace package with no ``__init__``)."""
    parts = name.split(".")
    base = _package_base(parts[0])
    if base is None:
        return None
    rest = parts[1:]
    target = base.joinpath(*rest) if rest else base
    if rest:
        mod = target.with_suffix(".py")
        if mod.is_file():
            return mod
    pkg = target / "__init__.py"
    if pkg.is_file():
        return pkg
    return None


def _import_targets(source: str, module_name: str, is_package: bool) -> set[str]:
    """Candidate dotted module names imported by ``source`` (absolute + resolved
    relative), including imports nested in function/class bodies."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return set()
    if is_package:
        anchor_parts = module_name.split(".")
    else:
        anchor_parts = module_name.split(".")[:-1]

    out: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                out.add(alias.name)
        elif isinstance(node, ast.ImportFrom):
            if node.level == 0:
                base = node.module or ""
            else:
                up = node.level - 1
                parts = anchor_parts[:len(anchor_parts) - up] if up <= len(anchor_parts) else []
                base = ".".join(parts)
                if node.module:
                    base = f"{base}.{node.module}" if base else node.module
            if base:
                out.add(base)
                # Each imported name MAY be a submodule; add it as a candidate
                # (``_module_file`` returns None for plain attribute names).
                for alias in node.names:
                    if alias.name != "*":
                        out.add(f"{base}.{alias.name}")
    return out


@lru_cache(maxsize=1)
def _fit_closure_hashes() -> tuple[tuple[str, str], ...]:
    """The AST-normalized source hash of every first-party module reachable from
    the fit entry points, as a sorted ``((module, hash), ...)`` tuple."""
    hashes: dict[str, str] = {}
    visited: set[str] = set()
    queue: list[str] = list(_FIT_SEED_MODULES)
    while queue:
        name = queue.pop()
        if name in visited:
            continue
        visited.add(name)
        path = _module_file(name)
        if path is None:
            continue
        try:
            source = path.read_text(encoding="utf-8")
        except OSError:
            continue
        hashes[name] = normalized_source_hash(source)
        is_pkg = path.name == "__init__.py"
        for dep in _import_targets(source, name, is_pkg):
            if _is_first_party(dep) and dep not in visited:
                queue.append(dep)
    return tuple(sorted(hashes.items()))


def fit_closure_modules() -> list[str]:
    """The sorted list of first-party modules folded into the content key's code
    identity (diagnostic / auditing helper)."""
    return [name for name, _ in _fit_closure_hashes()]


# --- fit build-params that change the fit numbers --------------------------
#: build-param keys that change the NUMBERS a fit produces. Pure-resource params
#: (``cpus``, ``resume_from_step``, ``resume_pickle``, ``outdir``, ``cache_dir``)
#: are deliberately absent — they do not change the fitted artifact.
_FIT_BUILD_PARAM_KEYS = (
    "mode",
    "rnaseq_source",
    "rnaseq_cross_fill",
    "operons_on",          # --no-operons shapes the KB the fit is built from
    "condition",
    "fixed_media",
    "seed",
    "n_seeds",
    "allow_partial_fit",
    "condition_manifest_hash",
    # strain identity
    "new_genes",
    "bundle_overrides",
    "bundle_manifest",
    "perturbations",
)

#: Env-driven fit inputs: ``key -> (ENV_VAR, default)``. Folded from
#: ``build_params`` when the caller passes the key, else read from the
#: environment (the same source the fit/sim code reads them from), so an
#: env-set growth law / emergent-growth EMA / seed count changes the key.
_ENV_DRIVEN_INPUTS = {
    "growth_law_mode": ("VIVA_ECOLI_CORE_GROWTH_LAW", "emergent"),
    "emergent_growth_ema": ("VIVA_ECOLI_CORE_EMERGENT_GROWTH_EMA", "0.05"),
    "env_n_seeds": ("V2PARCA_N_SEEDS", "10"),
    # Read INSIDE the fit: parca/fitting.py gates a realized-translation uplift
    # pass on a truthy value, and reconstruction .../process/transcription.py
    # branches on == "empirical" for a different phi computation. The fit code
    # is byte-identical whether the var is set or not — only the runtime value
    # changes the fitted numbers — so the source-hash closure cannot catch it
    # and it MUST be folded here. The RAW value is captured (default "") so all
    # three regimes (unset / truthy / "empirical") produce distinct keys.
    "realized_translation": ("VIVA_ECOLI_CORE_REALIZED_TRANSLATION", ""),
}


def _extract_fit_params(build_params: dict | None) -> dict:
    bp = dict(build_params or {})
    out: dict = {k: bp.get(k) for k in _FIT_BUILD_PARAM_KEYS}
    for key, (env_var, default) in _ENV_DRIVEN_INPUTS.items():
        out[key] = bp[key] if key in bp else os.environ.get(env_var, default)
    return out


@lru_cache(maxsize=1)
def _default_sources_identity() -> tuple[tuple[str, str], ...]:
    """Identity of the installed ecoli-sources, as a sorted items tuple."""
    version = "absent"
    try:
        import importlib.metadata as metadata
        for dist in ("ecoli_sources", "ecoli-sources"):
            try:
                version = metadata.version(dist)
                break
            except Exception:
                continue
    except Exception:
        pass
    return (("ecoli_sources_version", version),)


@lru_cache(maxsize=1)
def _provenance_identity() -> tuple[tuple[str, str | None], ...]:
    """The provenance projection folded into the key — the ``viva_ecoli_core`` code
    commit (via :mod:`run_provenance`). Git/dirty warnings are suppressed so key
    computation never pollutes output; the source-hash closure already captures
    uncommitted content changes, so only the commit lineage is folded here."""
    import warnings

    from viva_ecoli_core.library import run_provenance

    repo_root = Path(viva_ecoli_core.__file__).resolve().parents[1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            prov = run_provenance._repo_code_provenance(
                repo_root, dist_name="viva_ecoli_core")
        except Exception:
            prov = {}
    return (("commit", prov.get("commit")),)


#: Whether the shared base may neutralize ``seed``. Sound (verified by code
#: inspection): build_params ``seed`` is consumed ONLY at parca
#: step_10_write_sim_input (save_sim_input/materialize_param_db ->
#: initial_conditions.RandomState(seed)), i.e. it parameterizes only
#: initial_state.json. The fit that produces sim_data (steps 01-09;
#: step_05_fit_condition uses a LOCAL ``for seed in range(N_SEEDS)`` loop
#: independent of build_params seed) does not consume it, so parameters.duckdb
#: and chassis.pkl are seed-invariant. The runtime probe and the downstream
#: base-match assert are belt-and-suspenders, not the proof.
NEUTRALIZE_SEED: bool = True

_BASE_SENTINEL = "__BASE__"


def _content_key(fit_params: dict, tool_versions: dict | None,
                 sources_identity: dict | None) -> str:
    """Shared hashing for :func:`fit_content_key` and :func:`base_fit_key`."""
    if tool_versions is None:
        tool_versions = probe_context()
    if sources_identity is None:
        src_identity: object = dict(_default_sources_identity())
    else:
        src_identity = sources_identity

    agg = hashlib.sha256()
    agg.update(b"closure\n")
    agg.update(json.dumps(list(_fit_closure_hashes()), sort_keys=True).encode())
    agg.update(b"\nsources_identity\n")
    agg.update(json.dumps(src_identity, sort_keys=True, default=str).encode())
    agg.update(b"\nfit_params\n")
    agg.update(json.dumps(fit_params, sort_keys=True, default=str).encode())
    agg.update(b"\ntool_versions\n")
    agg.update(json.dumps(tool_versions, sort_keys=True, default=str).encode())
    agg.update(b"\nprovenance\n")
    agg.update(json.dumps(dict(_provenance_identity()),
                          sort_keys=True, default=str).encode())
    return agg.hexdigest()


def fit_content_key(build_params: dict, *,
                    tool_versions: dict | None = None,
                    sources_identity: dict | None = None) -> str:
    """Stable content key over everything that determines the fit numbers.

    See the module docstring for the five composed components. ``tool_versions``
    defaults to :func:`cache_version.probe_context`; ``sources_identity``
    defaults to the installed ecoli-sources version. The returned hex digest is
    deterministic and independent of dict key order.
    """
    return _content_key(_extract_fit_params(build_params),
                        tool_versions, sources_identity)


def base_fit_key(build_params: dict, *,
                 tool_versions: dict | None = None,
                 sources_identity: dict | None = None,
                 neutralize_seed: bool = NEUTRALIZE_SEED) -> str:
    """Neutralized content key naming the base directory shared by conditions
    (and seeds, if ``neutralize_seed``) of one fit.

    ``condition`` and ``fixed_media`` are always neutralized; ``seed`` only when
    ``neutralize_seed``. ``n_seeds``/``env_n_seeds`` define the fit population
    and are kept.
    """
    fp = _extract_fit_params(build_params)
    fp["condition"] = _BASE_SENTINEL
    fp["fixed_media"] = _BASE_SENTINEL
    if neutralize_seed:
        fp["seed"] = 0
    return _content_key(fp, tool_versions, sources_identity)
