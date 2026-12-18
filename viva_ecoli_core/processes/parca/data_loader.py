"""Convenience loader for the pre-computed ParCa state shipped in
``models/parca/parca_state.pkl.gz``.

Lets downstream callers skip the expensive ParCa run (a few minutes on
many cores, up to roughly an hour at low core counts).  The file ships
as a gzipped pickle; the bigraph-schema ``.pbg`` refactor that will
replace it is tracked in ``models/parca/README.md``.
"""

from __future__ import annotations

import gzip
import importlib
import pickle
import sys
from pathlib import Path
from typing import Any

from viva_ecoli_core.library.cache_version import candidate_repo_roots
from viva_ecoli_core.processes.parca import _scipy_compat

# ParCa states pickled before a scipy upgrade embed old-format interpolators
# (CubicSpline mass fits) that fail when called under the current scipy. Bridge
# them on load so the analysis viewers render. No-op on matching scipy versions.
_scipy_compat.install()


# ``viva_ecoli_core/processes/parca/data_loader.py`` → repo root is four parents up.
# Kept as the final fallback candidate below: when viva_ecoli_core is an INSTALLED
# dependency (e.g. a downstream workspace), source lives under the package but this data
# file lives in the consuming WORKSPACE, so the package root alone may not
# have it — see ``viva_ecoli_core.library.cache_version.candidate_repo_roots``,
# which this reuses to also try the workspace root first.
_REPO_ROOT = Path(__file__).resolve().parents[3]
_PARCA_STATE_REL = Path('models') / 'parca' / 'parca_state.pkl.gz'


def _resolve_default_parca_state_path() -> Path:
    """First candidate root (workspace, then package) that has the file.

    Falls back to the package-anchored path (the historical default) if
    none of the candidate roots has it, so a genuinely-missing file still
    fails with the same, familiar ``FileNotFoundError`` at ``open()`` time
    instead of a confusing path swap.
    """
    for root in candidate_repo_roots():
        candidate = Path(root) / _PARCA_STATE_REL
        if candidate.exists():
            return candidate
    return _REPO_ROOT / _PARCA_STATE_REL


_DEFAULT_PATH = _resolve_default_parca_state_path()

# Module-name remapping applied during unpickling.  Pickles created by
# v2parca or vEcoli embed module paths like ``v2parca.reconstruction.ecoli…``
# or bare ``reconstruction.ecoli…``.  This table rewrites them to the
# canonical ``viva_ecoli_core.processes.parca.*`` path **without** touching
# ``sys.modules`` globally — which is critical because viva_ecoli_core's own
# code depends on the pypi ``wholecell.*`` / ``reconstruction.*`` from
# vEcoli[dev], and global aliasing would clobber those.
_MODULE_REMAP_PREFIXES = [
    ('v2parca.',          'viva_ecoli_core.processes.parca.'),
    ('vparca.',           'viva_ecoli_core.processes.parca.'),
    ('reconstruction.',   'viva_ecoli_core.processes.parca.reconstruction.'),
    ('wholecell.',        'viva_ecoli_core.processes.parca.wholecell.'),
    ('ecoli.',            'viva_ecoli_core.processes.parca.ecoli.'),
    # SciPy vendored array-api-compat under ``scipy._lib.array_api_compat``
    # in older releases; SciPy >=1.16 dropped the vendored copy and depends
    # on the external ``array_api_compat`` package instead.  Blobs pickled
    # under the old SciPy embed a reference to e.g.
    # ``scipy._lib.array_api_compat.numpy._aliases.asarray``; rewrite it to
    # the identical function in the external package so the load still
    # resolves.  (The vendored copy was taken verbatim from that package.)
    ('scipy._lib.array_api_compat.', 'array_api_compat.'),
]


def _ensure_parca_modules_loaded() -> None:
    """Pre-import the viva_ecoli_core.processes.parca submodules that the pickle's
    class references resolve to, so ``find_class`` finds them in
    ``sys.modules``."""
    for modpath in (
        'viva_ecoli_core.processes.parca',
        'viva_ecoli_core.processes.parca.reconstruction.ecoli.simulation_data',
        'viva_ecoli_core.processes.parca.reconstruction.ecoli.dataclasses',
        'viva_ecoli_core.processes.parca.reconstruction.ecoli.dataclasses.process',
        'viva_ecoli_core.processes.parca.wholecell.utils.units',
        'viva_ecoli_core.processes.parca.ecoli.library.schema',
    ):
        try:
            importlib.import_module(modpath)
        except Exception:
            pass


class _RemappingUnpickler(pickle.Unpickler):
    """Unpickler that rewrites legacy module names to the merged
    ``viva_ecoli_core.processes.parca.*`` namespace on the fly.

    This avoids global ``sys.modules`` aliasing, so the pypi
    ``wholecell.*`` / ``reconstruction.*`` from vEcoli[dev] remain
    intact for viva_ecoli_core's own non-parca code."""

    def find_class(self, module: str, name: str):
        for old_prefix, new_prefix in _MODULE_REMAP_PREFIXES:
            if module == old_prefix.rstrip('.') or module.startswith(old_prefix):
                module = new_prefix + module[len(old_prefix):]
                break
        return super().find_class(module, name)


def _install_legacy_pickle_aliases() -> None:
    """Install ``v2parca.*`` / ``vparca.*`` aliases in ``sys.modules``
    so that code outside the loader (e.g. dill.load, compare scripts)
    can also unpickle legacy artifacts.

    Only installs v2parca/vparca aliases — does NOT touch the bare
    ``wholecell.*`` / ``reconstruction.*`` names to avoid clobbering
    the pypi vEcoli versions that viva_ecoli_core's own processes depend on."""
    _ensure_parca_modules_loaded()
    base = 'viva_ecoli_core.processes.parca'
    for name, mod in list(sys.modules.items()):
        if name == base or name.startswith(base + '.'):
            tail = name[len(base):]
            for legacy_root in ('v2parca', 'vparca'):
                sys.modules.setdefault(legacy_root + tail, mod)


# Git LFS stores ``models/parca/parca_state.pkl.gz`` (see ``.gitattributes``).
# An install from git (``pip``/``uv``/``pixi`` with a ``git+https://…@<sha>``
# source) or a clone made without Git LFS fetches no LFS content, so the file on
# disk is the small ASCII *pointer*, not the 41 MB pickle. Every such pointer
# begins with this line; detecting it lets the loader say what is wrong and how
# to fix it instead of failing deep in the unpickler with ``invalid load key``.
_LFS_POINTER_MAGIC = b'version https://git-lfs.github.com/spec/v1'


class ParcaFixtureLFSPointerError(RuntimeError):
    """The ParCa fixture on disk is a Git LFS pointer, not the real content."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        super().__init__(
            f"The ParCa fixture at {self.path} is a Git LFS pointer, not the "
            f"41 MB pickle. Git LFS content was never fetched — this happens when "
            f"viva_ecoli_core is installed from git (pip/uv/pixi `git+https://…`) or cloned "
            f"without Git LFS.\n"
            f"Fix one of these ways:\n"
            f"  • In a git checkout: run `git lfs install && git lfs pull`.\n"
            f"  • Installing from git: set up Git LFS before the install, or install "
            f"from a checkout where `git lfs pull` has already run.\n"
            f"  • Or point the run at a prebuilt cache directory instead of "
            f"cache_dir='packaged'.\n"
            f"See source-engine issue #1029."
        )


def load_parca_state(path: str | Path | None = None) -> dict[str, Any]:
    """Return the gzipped, pre-computed viva_ecoli_core-ParCa composite state.

    Uses a custom ``Unpickler`` that remaps legacy module names
    (``v2parca.*``, ``vparca.*``, bare ``reconstruction.*`` /
    ``wholecell.*``) to the canonical ``viva_ecoli_core.processes.parca.*``
    path — without modifying ``sys.modules`` globally.

    Accepts both the gzipped fixture and an UNCOMPRESSED ``parca_state.pkl``:
    ``viva-ecoli-core-parca`` writes the latter (see ``cli/parca.py``), so a state
    produced by a local run could not be read back through this loader.
    Compression is detected from the gzip magic bytes rather than the file
    extension, because the CLI's output keeps a ``.pkl`` name either way.

    Args:
        path: optional path to a ``parca_state.pkl.gz`` or ``parca_state.pkl``
            file.  Defaults to ``<repo>/models/parca/parca_state.pkl.gz``.

    Returns:
        Dict of top-level stores (``process``, ``cell_specs``, ``mass``,
        ``constants``, …).  See ``models/parca/README.md`` for layout.

    Raises:
        ParcaFixtureLFSPointerError: the file is a Git LFS pointer (LFS content
            was never fetched), with remediation — rather than a cryptic
            ``UnpicklingError`` from treating the pointer as a pickle.
    """
    p = Path(path) if path is not None else _DEFAULT_PATH
    _ensure_parca_modules_loaded()
    with open(p, 'rb') as probe:
        head = probe.read(len(_LFS_POINTER_MAGIC))
    if head.startswith(_LFS_POINTER_MAGIC):
        raise ParcaFixtureLFSPointerError(p)
    gzipped = head[:2] == b'\x1f\x8b'
    opener = gzip.open if gzipped else open
    with opener(p, 'rb') as f:
        return _RemappingUnpickler(f).load()


# Sibling composite stores that are produced by Steps 1–9 but never
# installed onto ``sim_data_root`` during the run (the ParCa composite
# keeps pure-data leaves at sibling store paths; see
# ``viva_ecoli_core/processes/parca/composite.py`` STORE_PATH).  Downstream
# online-sim code reaches these via ``sim_data.<attr>``, so the
# extraction step must copy them over.  Each tuple is
# ``(store_key, sim_data_attr, install_if_present_and_empty_only)``.
_SIM_DATA_SIBLING_STORES: tuple[tuple[str, str, bool], ...] = (
    # Step 8 emits this; never lands on sim_data_root.
    ('expected_dry_mass_increase_dict', 'expectedDryMassIncreaseDict', False),
    # Step 1 initializes an empty dict on sim_data_root; steps populate
    # the sibling store.  Overwrite only if the root's copy is empty.
    ('translation_supply_rate', 'translation_supply_rate', True),
)


def hydrate_sim_data_from_state(state: dict[str, Any]) -> Any:
    """Extract ``sim_data_root`` and install sibling composite stores.

    The ParCa composite stores per-nutrient / per-condition data leaves
    (``expected_dry_mass_increase_dict``, ``translation_supply_rate``,
    …) as *siblings* of ``sim_data_root`` in the store tree, not as
    attributes of the sim_data object itself.  Downstream online-sim
    code — e.g. ``LoadSimData.get_mass_listener_config`` and
    ``LoadSimData.get_metabolism_config`` — reaches these via
    ``sim_data.<attr>``, so extraction without hydration leaves them
    missing or empty and produces a cache that crashes the online
    simulation's ``Equilibrium`` / ``PolypeptideElongation`` steps.

    Args:
        state: the dict returned by ``load_parca_state`` or by
            ``composite.state`` after ``build_parca_composite`` runs.

    Returns:
        The ``sim_data_root`` object, with the sibling stores installed
        as attributes in-place so the returned object is fully
        consumable by the online pipeline.
    """
    sim_data = state['sim_data_root']
    for store_key, sd_attr, install_only_if_empty in _SIM_DATA_SIBLING_STORES:
        if store_key not in state:
            continue
        value = state[store_key]
        if install_only_if_empty:
            existing = getattr(sim_data, sd_attr, None)
            # Only overwrite when the root's copy is empty/missing.
            if existing and existing != value:
                continue
        setattr(sim_data, sd_attr, value)

    # Defensive cleanup: an older ``condition_defs.tsv`` shipped with a
    # trailing ``""`` row that parsed into ``condition_to_doubling_time[""] = ""``.
    # That empty-string doubling time crashes
    # ``LoadSimData._precompute_biomass_concentrations`` with
    # ``AttributeError: 'str' object has no attribute 'to'`` because
    # ``unum_to_pint('')`` blows up.  The TSV is fixed going forward,
    # but existing pickles still carry the ghost row — strip it here.
    ctdt = getattr(sim_data, 'condition_to_doubling_time', None)
    if isinstance(ctdt, dict) and '' in ctdt and not ctdt['']:
        del ctdt['']

    return sim_data
