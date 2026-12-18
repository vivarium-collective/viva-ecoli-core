"""FBABridge Process — translates between Millard 2017 ODE and viva_ecoli_core WCM namespaces.

viva_ecoli_core-pdmp Phase 1 milestone: this Process is the seam where the kinetic ODE
(central carbon, ~30 metabolites in mM) hands off concentrations to the
viva_ecoli_core WCM bulk store (BioCyc IDs, ~16k metabolites in molecule counts)
and vice versa.

Originally implemented as a reactive Step (fired whenever inputs changed).
That caused COPASI to NaN at t=0.2s during the first integration step —
the Step fired at t=0 with empty central_metabolites before Millard had
populated them. Converted to a scheduled Process with explicit interval
matching Millard's update interval (1.0 s by convention) so the bridge
always fires AFTER the COPASI process has populated its outputs for
the current tick.

Scope of this implementation (intentionally minimal):
  - Reads a `mapping_file` (YAML, see viva_ecoli_core/data/millard_viva_ecoli_core_species_map.yaml)
  - Translates Millard concentrations (mM) → viva_ecoli_core counts using
    count = conc_mM * 1e-3 * V_cell_L * N_avogadro
  - And the reverse direction (counts → mM)
  - Logs per-step diagnostics into a `bridge_diagnostics` store

Out of scope (deferred to a later Phase 1 milestone):
  - Coupling to viva_ecoli_core's Metabolism process (the full WCM context — cache,
    bulk, unique, boundary, partition allocator — is required by Metabolism
    and a bigger lift than the bridge translation itself).
  - Flux-based mass-balance enforcement (the bridge currently only
    translates concentrations; flux-routing decisions belong in the
    composite topology, not the bridge).
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Any

import yaml

from process_bigraph import Process
from viva_ecoli_core.types.stores import InPlaceDict


# Default cell volume for an average E. coli cell at division.
# Matches the viva_ecoli_core ParCa default (1 fL ~= 1.0e-15 L); the actual mean
# cell volume varies with growth condition but 1 fL is a reasonable
# zero-th order constant. The bridge accepts an override via config.
DEFAULT_CELL_VOLUME_L = 1.0e-15
AVOGADRO = 6.02214076e23


def _load_mapping(mapping_file: str) -> dict[str, Any]:
    """Load and flatten the species-mapping YAML into a usable form.

    Returns:
      {
        "millard_to_viva_ecoli_core": {millard_id: viva_ecoli_core_id, ...},  # role: shared only
        "viva_ecoli_core_to_millard": {viva_ecoli_core_id: millard_id, ...},
        "all_shared_pairs": [(millard_id, viva_ecoli_core_id, notes), ...],
        "unit_conversion": {...},  # passthrough
        "millard_only": [millard_id, ...],
      }
    """
    path = Path(mapping_file)
    if not path.is_absolute():
        path = Path.cwd() / path
    if not path.exists():
        raise FileNotFoundError(
            f"FBABridge mapping file not found: {mapping_file}. "
            f"Resolved to {path}. See "
            f"viva_ecoli_core/data/millard_viva_ecoli_core_species_map.yaml for the canonical map."
        )

    raw = yaml.safe_load(path.read_text(encoding="utf-8"))

    m2v: dict[str, str] = {}
    v2m: dict[str, str] = {}
    pairs: list[tuple[str, str, str]] = []
    for section in ("adenylates", "redox", "glycolysis", "tca", "ppp", "common"):
        for entry in raw.get(section, []) or []:
            if entry.get("role") != "shared":
                continue
            mid = entry["millard_id"]
            vid = entry["viva_ecoli_core_id"]
            m2v[mid] = vid
            v2m[vid] = mid
            pairs.append((mid, vid, entry.get("notes", "")))

    millard_only = [
        e.get("millard_id") for e in raw.get("millard_only", []) or []
    ]

    return {
        "millard_to_viva_ecoli_core": m2v,
        "viva_ecoli_core_to_millard": v2m,
        "all_shared_pairs": pairs,
        "unit_conversion": raw.get("unit_conversion", {}),
        "millard_only": millard_only,
    }


def mM_to_count(conc_mM: float, cell_volume_L: float) -> float:
    """Concentration (mM) -> molecule count in a cell of given volume."""
    return conc_mM * 1e-3 * cell_volume_L * AVOGADRO


def count_to_mM(count: float, cell_volume_L: float) -> float:
    """Molecule count -> concentration (mM) in a cell of given volume."""
    if cell_volume_L <= 0:
        return 0.0
    return count / (cell_volume_L * AVOGADRO) * 1e3


class FBABridge(Process):
    """Translate metabolite state between Millard ODE and viva_ecoli_core bulk stores.

    Scheduled Process (NOT a reactive Step) — the composite must declare an
    explicit `interval` matching the upstream Millard process's interval
    (typically 1.0 s). This guarantees the bridge fires AFTER Millard has
    populated its outputs for the current tick, avoiding the t=0.2s NaN
    that bit the original Step-based implementation.

    Topology (composite-side):
        inputs:
          central_metabolites_millard: ["shared", "central_metabolites"]
          viva_ecoli_core_bulk:                ["viva_ecoli_core", "bulk"]
        outputs:
          central_metabolites_millard: ["shared", "central_metabolites"]
          viva_ecoli_core_bulk:                ["viva_ecoli_core", "bulk"]
          bridge_diagnostics:          ["shared", "bridge_diagnostics"]

    Direction modes:
      - "millard_to_viva_ecoli_core" — Millard concentrations drive viva_ecoli_core counts.
      - "viva_ecoli_core_to_millard" — viva_ecoli_core counts drive Millard concentrations.
      - "bidirectional"      — both directions; viva_ecoli_core is treated as the
                               authoritative state and Millard is rebound
                               to match it (useful when viva_ecoli_core's allocator
                               just updated the bulk pool).
    """

    name = "fba_bridge"
    config_schema = {
        "mapping_file": {"_default": "viva_ecoli_core/data/millard_viva_ecoli_core_species_map.yaml"},
        "direction": {"_default": "millard_to_viva_ecoli_core"},
        "cell_volume_L": {"_default": DEFAULT_CELL_VOLUME_L},
    }

    topology = {
        "central_metabolites_millard": ("shared", "central_metabolites"),
        "viva_ecoli_core_bulk": ("viva_ecoli_core", "bulk"),
        "bridge_diagnostics": ("shared", "bridge_diagnostics"),
    }

    def initialize(self, config):
        self.parameters = config or {}
        self.mapping_file = self.parameters.get(
            "mapping_file", self.config_schema["mapping_file"]["_default"]
        )
        self.direction = self.parameters.get(
            "direction", self.config_schema["direction"]["_default"]
        )
        if self.direction not in (
            "millard_to_viva_ecoli_core", "viva_ecoli_core_to_millard", "bidirectional"
        ):
            raise ValueError(
                f"FBABridge: unknown direction {self.direction!r}. "
                "Must be one of: millard_to_viva_ecoli_core | viva_ecoli_core_to_millard | bidirectional."
            )
        self.cell_volume_L = float(self.parameters.get(
            "cell_volume_L", DEFAULT_CELL_VOLUME_L
        ))
        self._mapping = _load_mapping(self.mapping_file)
        self.m2v = self._mapping["millard_to_viva_ecoli_core"]
        self.v2m = self._mapping["viva_ecoli_core_to_millard"]
        self.millard_only = set(self._mapping["millard_only"])

    def __init__(self, config=None, core=None):
        """Process expects __init__; route to initialize for our config setup."""
        super().__init__(config or {}, core)
        self.initialize(config or {})

    def inputs(self):
        return {
            "central_metabolites_millard": InPlaceDict(),
            "viva_ecoli_core_bulk": InPlaceDict(),
        }

    def outputs(self):
        """Outputs are direction-conditional. Declaring an output makes PB
        composite treat the store as a write target — if Millard ALSO outputs
        to that same store, schema reconciliation between two writers triggers
        the COPASI integrator NaN at t=0.1s. The bridge in millard_to_viva_ecoli_core
        direction never writes central_metabolites_millard, so don't declare
        it as an output for that direction."""
        out = {
            "viva_ecoli_core_bulk": InPlaceDict(),
            "bridge_diagnostics": InPlaceDict(),
        }
        if self.direction in ("viva_ecoli_core_to_millard", "bidirectional"):
            out["central_metabolites_millard"] = InPlaceDict()
        return out

    def update(self, state, interval):
        """Process API entry point — Composite scheduler calls this once per
        scheduled tick with the time interval since last fire."""
        return self.next_update(interval, state)

    def next_update(self, timestep, states):
        millard_state = dict(states.get("central_metabolites_millard", {}) or {})
        viva_ecoli_core_state = dict(states.get("viva_ecoli_core_bulk", {}) or {})

        millard_update: dict[str, float] = {}
        viva_ecoli_core_update: dict[str, float] = {}

        shared_pool_count = 0
        mass_residual = 0.0

        if self.direction in ("millard_to_viva_ecoli_core", "bidirectional"):
            for mid, vid in self.m2v.items():
                if mid in millard_state:
                    raw = millard_state[mid]
                    try:
                        conc = float(raw)
                    except (TypeError, ValueError):
                        continue
                    if conc != conc:
                        continue
                    count = mM_to_count(conc, self.cell_volume_L)
                    viva_ecoli_core_update[vid] = count
                    shared_pool_count += 1

        if self.direction in ("viva_ecoli_core_to_millard", "bidirectional"):
            for vid, mid in self.v2m.items():
                if vid in viva_ecoli_core_state:
                    conc_mM = count_to_mM(
                        float(viva_ecoli_core_state[vid]), self.cell_volume_L
                    )
                    prev = float(millard_state.get(mid, conc_mM))
                    mass_residual += abs(conc_mM - prev)
                    millard_update[mid] = conc_mM
                    if self.direction == "viva_ecoli_core_to_millard":
                        shared_pool_count += 1

        millard_unmapped = [
            k for k in millard_state.keys()
            if k not in self.m2v and k not in self.millard_only
        ]
        viva_ecoli_core_keys_in_state = list(viva_ecoli_core_state.keys())[:20]

        diagnostics = {
            "shared_pool_count": shared_pool_count,
            "viva_ecoli_core_unmapped_sample": [
                k for k in viva_ecoli_core_keys_in_state if k not in self.v2m
            ][:10],
            "millard_unmapped": millard_unmapped,
            "mass_balance_residual_mM": round(mass_residual, 6),
            "cell_volume_L_used": self.cell_volume_L,
            "direction": self.direction,
        }

        update: dict[str, Any] = {"bridge_diagnostics": diagnostics}
        if millard_update:
            update["central_metabolites_millard"] = millard_update
        if viva_ecoli_core_update:
            update["viva_ecoli_core_bulk"] = viva_ecoli_core_update
        return update


def register(core):
    """Register FBABridge under the local: address used by composite YAMLs.

    Call this from viva_ecoli_core.core.build_core if the composite needs the bridge,
    or invoke it ad-hoc in a test setup:

        from viva_ecoli_core.core import build_core
        from viva_ecoli_core.steps.fba_bridge import register as register_bridge
        core = build_core()
        register_bridge(core)
    """
    core.register_link("FBABridge", FBABridge)


__all__ = [
    "FBABridge",
    "register",
    "mM_to_count",
    "count_to_mM",
    "_load_mapping",
    "DEFAULT_CELL_VOLUME_L",
    "AVOGADRO",
]
