"""Function-payload handling for the parameter DB.

Two kinds of callable payload appear in the cached configs, and NEITHER is
pickled into the DB:

1. ``{_function, _data}`` specs — a registry name (str) plus plain-data closure
   args. These are ordinary dicts, so the writer stores them as ``mapping`` nodes
   and the reader rebuilds the identical dict; ``library.config_resolver.resolve_config``
   later turns them into live callables via ``library.function_registry``. This
   module only *recognizes* and *validates* them.

2. base64-dill STRINGS baked into the equilibrium / two-component-system specs at
   keys ``rates_fn_dill`` / ``rates_jac_fn_dill`` (sim_data.py). Per ruling R3
   these are part of the FROZEN config contract — stored verbatim as opaque text
   (ordinary string scalars) so they round-trip byte-for-byte. Eliminating them
   needs process changes and is deferred to Phase 3; this module does not touch
   them.

Live bound methods (e.g. ``Metabolism.amino_acid_synthesis``) are handled by the
writer/reader object-decomposition path, not here.
"""
from __future__ import annotations


def is_function_spec(obj) -> bool:
    """True for a ``{_function: <name>, _data: {...}}`` registry spec."""
    return (
        isinstance(obj, dict)
        and "_function" in obj
        and "_data" in obj
        and isinstance(obj["_function"], str)
    )


def is_registered(name: str) -> bool:
    """Whether ``name`` resolves in the function registry (import-safe)."""
    try:
        from viva_ecoli_core.library.function_registry import get_function

        get_function(name)
        return True
    except Exception:  # noqa: BLE001 - registry lookup must never crash the DB
        return False


def spec_function_names(config: dict) -> list[str]:
    """Collect every ``_function`` registry name reachable in a config tree."""
    found: list[str] = []

    def walk(o):
        if is_function_spec(o):
            found.append(o["_function"])
            walk(o["_data"])
            return
        if isinstance(o, dict):
            for v in o.values():
                walk(v)
        elif isinstance(o, (list, tuple)):
            for v in o:
                walk(v)

    walk(config)
    return found
