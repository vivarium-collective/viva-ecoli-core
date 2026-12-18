"""scipy cross-version compatibility for pickled interpolators.

scipy's array-API refactor (1.15+) reimplemented ``PPoly`` / ``CubicSpline`` so
that ``.c`` and ``.x`` became *properties* backed by an internal ``_delegate_to``
object (plus ``_xp`` / ``_xp_internal``) constructed in ``__init__``.  An
interpolator **pickled by an older scipy** stored ``c`` / ``x`` as plain instance
attributes and carries none of the new-format guts.  Unpickled and then *called*
under the new scipy it raises, e.g.::

    AttributeError: 'CubicSpline' object has no attribute '_delegate_to'
    AttributeError: 'CubicSpline' object has no attribute '_xp'

ParCa ``sim_data`` embeds such interpolators (the growth-rate-dependent mass
fits in ``growth_rate_dependent_parameters.py`` build ``CubicSpline``s that get
pickled into the state), so a state pickled *before* a scipy upgrade breaks the
analysis viewers — even though the simulation itself, which rebuilds/uses its own
sim_data, is fine.

``install()`` adds a lazy ``__getattr__`` to ``PPoly`` / ``BPoly`` that, the first
time a stale instance is touched, rebuilds an equivalent new-format object from
its stored ``(c, x)`` and transplants that object's ``__dict__`` in place — after
which every method (``__call__``, ``derivative``, ``integrate``, re-pickling, …)
works.  Fresh instances already carry ``_delegate_to`` so the hook never fires
for them.  Idempotent.

**Both directions need bridging, and which one is live depends on the running
scipy.**  This repo pins ``scipy>=1.14,<1.17`` (a binding ceiling: >=1.17 leaks
LSODA work arrays every tick — see ``pyproject.toml``), so the DOWNGRADE
direction is the one that bites in practice:

    AttributeError: 'CubicSpline' object has no attribute 'c'. Did you mean: '_c'?

Under <=1.16 ``c`` / ``x`` / ``extrapolate`` / ``axis`` live in
``_PPolyBase.__slots__`` and a fresh instance's ``__dict__`` is empty.  A state
pickled by a delegate-backed scipy (>=1.17) restores ``_c`` / ``_x`` /
``_asarray`` into ``__dict__`` instead — where nothing reads them — so the
object unpickles without complaint and then raises on first call.  The reverse
hook rebuilds ``PPoly(c, x)`` and transplants its SLOTS (verified bit-exact
against the original spline: ``atol=0``).

A >=1.17 state carries no ``extrapolate`` / ``axis``, so those fall back to the
constructor defaults (``True`` / ``0``), which is what ParCa's growth-rate fits
are built with; a spline pickled with a non-default ``axis`` cannot be bridged
faithfully and is reported via ``bridged_with_assumed_defaults()``.

Affects ``models/parca/parca_state.pkl.gz`` (the committed blob) as well as
locally built ParCa states: both embed splines pickled under >=1.17 and so
cannot have ``growth_rate_parameters.get_ribosome_elongation_rate()`` called
under the pin without this bridge.  The runtime path is unaffected either way —
``get_ppGpp_conc`` is rebuilt from a linearized fit in
``viva_ecoli_core/library/function_registry.py``, not from a pickled interpolator.
"""

from __future__ import annotations


def install() -> None:
    """Idempotently install the delegate-rehydration hook (see module docstring).

    Safe to call repeatedly and safe on any scipy version — it self-disables
    when scipy/numpy are absent or when the running scipy predates the
    delegate-backed interpolator design.
    """
    try:
        import numpy as np
        from scipy.interpolate import BPoly, PPoly
    except Exception:
        return

    # Which direction needs bridging is decided by the RUNNING scipy, not by the
    # pickle: a freshly built PPoly on a delegate-backed scipy (>=1.17) carries
    # ``_delegate_to``, while on a slots-based one (<=1.16) its ``__dict__`` is
    # empty. The forward bridge below rehydrates an OLD pickle under a NEW scipy;
    # ``_install_reverse`` handles a NEW pickle under the pinned OLD scipy, which
    # is the case this repo actually runs in.
    try:
        probe = PPoly(np.zeros((1, 1)), np.array([0.0, 1.0]))
    except Exception:
        return
    if "_delegate_to" not in probe.__dict__:
        _install_reverse(PPoly, BPoly)
        return

    def _flatten_state(state):
        """Merge a pickle *state* into one attr mapping.

        Handles both shapes seen across scipy versions: a plain ``__dict__``
        mapping (new, dict-based) and the ``(dict_state, slots_state)`` 2-tuple
        the old ``__slots__``-based ``PPoly`` produced.
        """
        merged = {}
        if isinstance(state, tuple) and len(state) == 2:
            for part in state:
                if isinstance(part, dict):
                    merged.update(part)
        elif isinstance(state, dict):
            merged.update(state)
        return merged

    def _old_coeffs(merged):
        """``(c, x, extrapolate, axis)`` from an old-format attr map, or None.

        Old scipy stored coefficients in ``__slots__`` as ``_c`` / ``_x`` (public
        ``c`` / ``x`` were properties); some builds used plain ``c`` / ``x``.
        """
        c = merged.get("_c", merged.get("c"))
        x = merged.get("_x", merged.get("x"))
        if c is None or x is None:
            return None
        return c, x, merged.get("extrapolate", True), merged.get("axis", 0)

    def _rebuild_dict(base, c, x, extrapolate, axis):
        """New-format ``__dict__`` for a delegate-backed object from coeffs."""
        rebuilt = base(c, x, extrapolate=bool(extrapolate), axis=int(axis))
        return dict(rebuilt.__dict__)

    def _apply_plain(self, state):
        """Default state restore (new-format), tolerant of the 2-tuple shape."""
        if isinstance(state, tuple) and len(state) == 2:
            base_dict, slots = state
            if isinstance(base_dict, dict):
                self.__dict__.update(base_dict)
            if isinstance(slots, dict):
                self.__dict__.update(slots)
        elif isinstance(state, dict):
            self.__dict__.update(state)

    def _make_setstate(base):
        def __setstate__(self, state):
            # An OLD-scipy pickle restores through here with a state that lacks
            # the new-format guts; rebuild them from the stored coefficients so
            # the property setters (which read ``_delegate_to``) never run
            # against a half-built object. New-format states pass through.
            merged = _flatten_state(state)
            if "_delegate_to" not in merged:
                coeffs = _old_coeffs(merged)
                if coeffs is not None:
                    self.__dict__.update(_rebuild_dict(base, *coeffs))
                    return
            _apply_plain(self, state)
        return __setstate__

    def _make_getattr(base):
        def __getattr__(self, name):
            # Belt-and-suspenders for any stale object built via ``__new__`` +
            # direct ``__dict__`` assignment (not the pickle path): rehydrate on
            # first missing-attr access.
            d = object.__getattribute__(self, "__dict__")
            if "_delegate_to" not in d:
                coeffs = _old_coeffs(d)
                if coeffs is not None:
                    new_dict = _rebuild_dict(base, *coeffs)
                    d.clear()
                    d.update(new_dict)
                    if name in d:
                        return d[name]
            raise AttributeError(name)
        return __getattr__

    # PPoly covers CubicSpline (a PPoly subclass) via inheritance; BPoly is the
    # Bernstein-basis sibling. Each gets its own basis-correct rebuild closures.
    for cls in (PPoly, BPoly):
        if cls.__dict__.get("_v2e_delegate_shim"):
            continue
        cls.__setstate__ = _make_setstate(cls)
        cls.__getattr__ = _make_getattr(cls)
        cls._v2e_delegate_shim = True


# Splines the reverse bridge had to rebuild without a recorded extrapolate/axis.
# Keyed by ``(c.shape, x.shape)``; read via ``bridged_with_assumed_defaults()``.
_ASSUMED: set[tuple] = set()

_SLOTS = ("c", "x", "extrapolate", "axis")


def bridged_with_assumed_defaults() -> list[tuple]:
    """Shapes the reverse bridge rebuilt using default extrapolate/axis.

    A >=1.17 pickle state carries ``_c`` / ``_x`` / ``_asarray`` and nothing
    else, so a spline written with a non-default ``axis`` or ``extrapolate``
    cannot be bridged faithfully. Empty is the expected reading for ParCa's
    growth-rate fits (all built with the constructor defaults); a non-empty list
    means some interpolator's extrapolation behaviour may differ from the one
    that was pickled, and the state should be rebuilt under the pinned scipy
    rather than bridged.
    """
    return sorted(_ASSUMED)


def _install_reverse(ppoly, bpoly) -> None:
    """Bridge a delegate-backed (>=1.17) pickle onto a slots-based (<=1.16) scipy.

    See the module docstring. Lazy: the hook fires only when an attribute lookup
    fails, which for a correctly restored instance never happens.
    """
    def _make_getattr(base):
        def __getattr__(self, name):
            # Private/dunder lookups are probes (copy, pickle, numpy dispatch);
            # answering them here would mask real errors and risk recursion.
            if name.startswith("_"):
                raise AttributeError(name)
            d = object.__getattribute__(self, "__dict__")
            c = d.get("_c", d.get("c"))
            x = d.get("_x", d.get("x"))
            if c is None or x is None:
                raise AttributeError(name)
            if "extrapolate" not in d or "axis" not in d:
                _ASSUMED.add((tuple(getattr(c, "shape", ())),
                              tuple(getattr(x, "shape", ()))))
            rebuilt = base(c, x,
                           extrapolate=bool(d.get("extrapolate", True)),
                           axis=int(d.get("axis", 0)))
            for slot in _SLOTS:
                object.__setattr__(self, slot, getattr(rebuilt, slot))
            d.clear()                      # drop _c/_x/_asarray: now in the slots
            return object.__getattribute__(self, name)
        return __getattr__

    for cls in (ppoly, bpoly):
        if cls.__dict__.get("_v2e_reverse_shim"):
            continue
        cls.__getattr__ = _make_getattr(cls)
        cls._v2e_reverse_shim = True
