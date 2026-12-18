"""Colony composite generator — multi-cell E. coli in pymunk 2D physics.

Exposes ``viva_ecoli_core.colony.make_colony_document`` as a process-bigraph
``@composite_generator`` so the colony shows up alongside ``baseline``
in workspace catalogs / dashboards.

Each cell embeds the full whole-cell model via the ``EcoliWCM`` bridge; a
``PymunkProcess`` drives 2D physics. See ``viva_ecoli_core/colony.py`` for the
document body — this module is a thin registration shim.
"""
from __future__ import annotations

from typing import Any

from viva_superpowers.composite_generator import composite_generator

from viva_ecoli_core.colony import make_colony_document


def _register_colony_core(core=None):
    """Return a core with everything the colony composite needs registered:
    viva_munk base + pymunk types (notably ``pymunk_agent``), viva_ecoli_core
    ``ECOLI_TYPES``, and the ``EcoliWCM`` link. Declared as a ``core_extension``
    so tooling can INSTANTIATE the colony on a proper core — notably the loom
    Explorer, which instantiates it to drill into / preview a cell's inner model.
    Builds a FRESH ``core_import()`` core (viva_munk's base) rather than mutating
    the passed ``allocate_core()`` — whose base types conflict with viva_munk's
    (e.g. ``positive_float``). ``apply_core_extensions`` captures this return."""
    from viva_munk import core_import
    from viva_ecoli_core.bridge import EcoliWCM
    from viva_ecoli_core.colony_emitter import ColonyManifestWriter, ColonyPhenotypeRecorder
    from viva_ecoli_core.types import ECOLI_TYPES
    from viva_ecoli_core.visualizations.colony_growth_gif import ColonyGrowthGif

    core = core_import()
    core.register_types(ECOLI_TYPES)
    core.register_link("EcoliWCM", EcoliWCM)
    # The whole-colony save head process wired in when ``save_after`` is set.
    core.register_link("ColonyManifestWriter", ColonyManifestWriter)
    # The per-cell phenotype recorder wired in when ``phenotype_store`` is set. A
    # runner builds its core from THIS extension (not ``build_core``), so without the
    # link a dispatched colony with a store cannot resolve local:ColonyPhenotypeRecorder.
    core.register_link("ColonyPhenotypeRecorder", ColonyPhenotypeRecorder)
    # The colony-growth GIF viz Step is wired into make_colony_document; register
    # its link so the fresh viva_munk core can resolve local:ColonyGrowthGif.
    core.register_link("ColonyGrowthGif", ColonyGrowthGif)
    return core


# Visualizations for the multi-cell colony composite.
#
# The colony declares NO canonical visualizations, so the run's analysis flush
# falls back to the standard `_render_default_viz` → `TimeSeriesFromObservables`,
# which reads this run's emitter output and plots every numeric observable
# (per-cell mass, length, position, colony totals) over time — the same
# "standard flush visualization of simulation outputs" every other composite
# gets. The former `ColonyVisualization` needed a flat `history` list the run
# never supplies (so it rendered all "?"), and the bigraph `topology` view added
# no simulation-output insight; both are dropped. Richer colony-specific views
# (spatial GIF, per-cell traces) are being added as post-hoc analyses that read
# the emitter output in the flush — not per-tick Steps.
DEFAULT_COLONY_VISUALIZATIONS: list = []


@composite_generator(
    name="ecoli_colony",
    description=(
        "Multi-cell colony — whole-cell E. coli agents embedded in a "
        "pymunk 2D physics environment via the EcoliWCM bridge."
    ),
    parameters={
        "seed": {
            "type": "integer",
            "default": 0,
            "description": "Base RNG seed; per-cell seed is offset by cell index.",
        },
        "cache_dir": {
            "type": "string",
            "default": "out/cache",
            "description": "Path to the ParCa cache directory.",
        },
        "n_cells": {
            "type": "integer",
            "default": 2,
            "description": "Number of initial cells in the colony.",
        },
        "env_size": {
            "type": "number",
            "default": 30,
            "description": "Side length of the 2D environment (micrometers).",
        },
        "physics_interval": {
            "type": "number",
            "default": 1.0,
            "description": "Seconds between PymunkProcess updates.",
        },
        "ecoli_interval": {
            "type": "number",
            "default": 1.0,
            "description": "Seconds between per-cell EcoliWCM updates.",
        },
        "transport": {
            "type": "string",
            "default": "local",
            "description": (
                "Per-cell EcoliWCM transport: 'local' (single-threaded, in-process) "
                "or 'ray' (one actor pool per shard, distributed across a Ray "
                "cluster's nodes when the process attaches to a multi-node one). "
                "make_colony_document already implements both; this exposes the "
                "existing knob through the registered composite (backlog item 88)."
            ),
        },
        "carry_dir": {
            "type": "string",
            "default": "",
            "description": (
                "Where each dividing cell writes its daughters' carry files (the "
                "daughters continue the mother's divided state). Must be unique per "
                "run; a Ray shard on another node cannot read a local path, so a "
                "remote colony passes an s3:// prefix that includes the run id. "
                "Empty = a private temp dir per cell (single-host runs only). With "
                "save_after set this is also the job's store: end-of-window cell "
                "files go to <carry_dir>/cells/ and the manifest to <carry_dir>/manifest.json."
            ),
        },
        "init_mass": {
            "type": "number",
            "default": None,
            "description": (
                "Seed each founder's physical body mass (fg) with an absolute dry "
                "mass. Unset, a founder's body starts at ~0.04 and only counts growth "
                "while daughters start at the mother's absolute dry mass, so the "
                "colony's mass field changes baseline at the first division. A fresh "
                "cell's dry mass is ~380.6 fg (the cache's initial state)."
            ),
        },
        "restore_from": {
            "type": "string",
            "default": "",
            "description": (
                "Previous job's store dir (the carry_dir of the job that wrote it, "
                "local or s3://): the colony resumes from its manifest.json "
                "instead of starting n_cells fresh founders (n_cells is ignored). "
                "Must be a different store from carry_dir (not equal to it, nor "
                "containing or inside it); the manifest's env_size, base seed "
                "(seed) and ecoli_interval must equal this job's, and job_index "
                "must exceed the manifest's."
            ),
        },
        "save_after": {
            "type": "number",
            "default": 0.0,
            "description": (
                "Colony-time window W (s) of one job in a chain: every live cell "
                "saves itself to <carry_dir>/cells/ at its first update at or past "
                "W and one manifest.json is written last (the commit marker). Run "
                "W + 2 ecoli_intervals. 0 = no end-of-window save. Needs carry_dir."
            ),
        },
        "job_index": {
            "type": "integer",
            "default": 0,
            "description": (
                "Position of this job in a chain: recorded in the manifest and "
                "mixed into every restored cell's derived seed."
            ),
        },
        "phenotype_store": {
            "type": "string",
            "default": "",
            "description": (
                "Where to stream the per-cell phenotype record (time, cell id, "
                "mass, length, volume, x, y, angle, radius): a *.zarr store, or a "
                "results directory (local or s3://) that then holds "
                "colony_phenotype.zarr. Empty = no record, and the in-run "
                "colony-growth GIF Step is wired instead. With save_after set the "
                "record carries the chain's colony time and stops at the window's "
                "end."
            ),
        },
        "brownian": {
            "type": "boolean",
            "default": True,
            "description": (
                "Overdamped Brownian (low-Reynolds) cell motion: each cell "
                "jitters (translation + rotation) and is dragged by viscosity "
                "rather than coasting. False restores the legacy inertial jitter."
            ),
        },
        "temperature": {
            "type": "number",
            "default": 300.0,
            "description": "Medium temperature (K); sets the thermal magnitude.",
        },
        "viscosity": {
            "type": "number",
            "default": 1e-3,
            "description": "Medium dynamic viscosity (Pa·s); water ≈ 1e-3.",
        },
        "translational_drag_scale": {
            "type": "number",
            "default": 1.0,
            "description": (
                "Multiplier on the geometry-derived translational drag — scales "
                "D_t without touching the geometry formula (calibration knob)."
            ),
        },
        "rotational_drag_scale": {
            "type": "number",
            "default": 4.0,
            "description": (
                "Multiplier on the geometry-derived rotational drag — scales D_r "
                "into the passive E. coli band (~0.03–0.06 rad²/s). Default 4.0 "
                "is calibrated; see study colonies-10-jitter-calibration."
            ),
        },
    },
    visualizations=DEFAULT_COLONY_VISUALIZATIONS,
    core_extensions=[_register_colony_core],
)
def colony(
    core: Any = None,
    *,
    seed: int = 0,
    cache_dir: str = "out/cache",
    n_cells: int = 2,
    env_size: float = 30,
    physics_interval: float = 1.0,
    ecoli_interval: float = 1.0,
    transport: str = "local",
    carry_dir: str = "",
    init_mass: float | None = None,
    restore_from: str = "",
    save_after: float = 0.0,
    job_index: int = 0,
    phenotype_store: str = "",
    brownian: bool = True,
    temperature: float = 300.0,
    viscosity: float = 1e-3,
    translational_drag_scale: float = 1.0,
    rotational_drag_scale: float = 4.0,
) -> dict:
    """Build the colony composite document.

    The colony requires both the ``viva_munk`` package (``PymunkProcess``,
    ``build_microbe``) and viva_ecoli_core's ``EcoliWCM`` bridge. If ``core`` is not
    supplied, one is bootstrapped with both registries; otherwise the caller
    is responsible for having ``ECOLI_TYPES`` registered and ``EcoliWCM``
    linked.

    Args:
        core: bigraph-schema core. If None, builds a colony-ready core.
        seed: RNG seed for stochastic initialisation; per-cell seeds are
            ``seed + cell_index``.
        cache_dir: Path to the ParCa cache directory.
        n_cells: Number of cells in the initial colony.
        env_size: 2D environment edge length (micrometers).
        physics_interval: PymunkProcess step interval (seconds).
        ecoli_interval: Per-cell EcoliWCM step interval (seconds).
        transport: 'local' (default) or 'ray' — see make_colony_document.
        carry_dir: carry-file directory/prefix for dividing cells (see the
            composite parameter of the same name).
        init_mass / restore_from / save_after / job_index: see the composite
            parameters of the same names (whole-colony save/restore chain).
        phenotype_store: see the composite parameter of the same name.

    Returns:
        Process-bigraph document dict with a single ``state`` key.
    """
    if core is None:
        from viva_munk import core_import
        from viva_ecoli_core.bridge import EcoliWCM
        from viva_ecoli_core.types import ECOLI_TYPES

        core = core_import()
        core.register_types(ECOLI_TYPES)
        core.register_link("EcoliWCM", EcoliWCM)

    doc = make_colony_document(
        n_cells=n_cells,
        env_size=env_size,
        physics_interval=physics_interval,
        ecoli_interval=ecoli_interval,
        cache_dir=cache_dir,
        seed=seed,
        transport=transport,
        carry_dir=carry_dir,
        init_mass=init_mass,
        restore_from=restore_from,
        save_after=save_after,
        job_index=job_index,
        phenotype_store=phenotype_store,
        brownian=brownian,
        temperature=temperature,
        viscosity=viscosity,
        translational_drag_scale=translational_drag_scale,
        rotational_drag_scale=rotational_drag_scale,
    )

    return {"state": doc}
