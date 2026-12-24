"""Opt-in research-content seams. Every hook defaults to ABSENT (no-op).

The engine does not ship the research tooling that implements these (a
reference-engine matched-initial-state overlay; gene-knockout perturbation
resolution). A downstream package registers an implementation on a ``core``::

    register_match_simdata_hook(core, fn)   # fn(cell_state, *, match_simdata, seed, condition) -> dict
    register_perturbation_hook(core, fn)    # fn(bundle, knockouts) -> config_overrides dict

Hooks live on the core instance (``build_core()`` returns a fresh, hook-free one),
so registration never leaks between cores. ``install_default_hooks`` is the single
point ``build_core`` calls; with nothing registered it does nothing.
"""
from __future__ import annotations

from typing import Any, Callable

_MATCH_ATTR = "_viva_match_simdata_hook"
_PERTURB_ATTR = "_viva_perturbation_hook"


def register_match_simdata_hook(core: Any, fn: Callable) -> None:
    setattr(core, _MATCH_ATTR, fn)


def register_perturbation_hook(core: Any, fn: Callable) -> None:
    setattr(core, _PERTURB_ATTR, fn)


def get_match_simdata_hook(core: Any) -> Callable | None:
    return getattr(core, _MATCH_ATTR, None)


def get_perturbation_hook(core: Any) -> Callable | None:
    return getattr(core, _PERTURB_ATTR, None)


def install_default_hooks(core: Any) -> None:
    """Called by ``build_core``. No hooks are registered by default: no-op."""
    return None
