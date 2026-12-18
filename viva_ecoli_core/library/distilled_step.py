"""DistilledStep: base class for distilled-ecoli biological steps.

Subclass contract
-----------------
* Declare ONLY biological ports in ``inputs()`` / ``outputs()`` (typically
  ``reconcile_store`` leaves). No ``global_time`` / ``timestep`` / ``listeners``.
* Implement ``propose(snapshot) -> {out_port: [(idx, value[, weight]), ...]}``.
  ``snapshot`` is the START-OF-TICK view of the input stores (arrays copied).
* Set the class attribute ``weight`` (default 1.0) to tag the step's draws;
  the base fills it in for any entry that omits a weight.
* Optionally override ``divides(state) -> bool``; when True the step is gated off.

Clock trigger (process-bigraph 1.8.3)
-------------------------------------
``wire_step_layers`` / the baseline layer wiring only re-fire a layer-0 step when
the trigger name matches one of its INPUT ports. A step whose only input is a
``bulk`` leaf would fire once at init and then go silent. Rather than rely on a
root-trigger auto-fix in newer process-bigraph, the base wraps each subclass's
``inputs()`` (via ``__init_subclass__``) to add a ``global_time: float`` port.
Builders wire it like any layer-0 input: ``inputs['global_time'] = ['global_time']``
(``inject_flow_dependencies`` already does this for layer 0; layers > 0 are
re-fired by the previous layer's token). Because the port is injected into
``inputs()`` itself, ``find_step_triggers`` (which reads ``instance.inputs()``)
and ``interface()`` both see it.
"""

import numpy as np

from viva_ecoli_core.library.ecoli_step import EcoliStep

CLOCK_PORT = "global_time"


def _snapshot(value):
    """Start-of-tick read-only view of an input value (dicts recursed)."""
    if isinstance(value, np.ndarray):
        v = value.view()
        v.flags.writeable = False
        return v
    if isinstance(value, dict):
        return {k: _snapshot(v) for k, v in value.items()}
    return value


def _with_clock(fn):
    def inputs(self):
        ports = dict(fn(self))
        ports.setdefault(CLOCK_PORT, "float")
        return ports
    inputs._distilled_clock = True
    inputs.__wrapped__ = fn
    return inputs


class DistilledStep(EcoliStep):
    """Biological-ports step with auto clock trigger, snapshot read, triple output."""

    weight = 1.0

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        fn = cls.__dict__.get("inputs")
        if fn is not None and not getattr(fn, "_distilled_clock", False):
            cls.inputs = _with_clock(fn)

    # ---- subclass hooks -------------------------------------------------
    def propose(self, snapshot):
        """Return ``{out_port: [(idx, value[, weight]), ...]}`` from the snapshot."""
        return {}

    def divides(self, state):
        """Biological division-check hook; True gates the step off."""
        return False

    # ---- framework ------------------------------------------------------
    def inputs(self):
        return {CLOCK_PORT: "float"}

    def _triples(self, proposal):
        out = {}
        for port, entries in (proposal or {}).items():
            if isinstance(entries, list):
                out[port] = [
                    (e[0], e[1], e[2] if len(e) > 2 else self.weight)
                    for e in entries
                ]
            else:
                out[port] = entries
        return out

    def update(self, state, interval=None):
        snapshot = {k: _snapshot(v) for k, v in state.items()}
        return self._triples(self.propose(snapshot))

    def perform_update(self, state):
        if self.divides(state):
            return False
        return super().perform_update(state)
