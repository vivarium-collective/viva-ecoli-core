"""Re-export shim: XArrayEmitter from pbg-emitters.

The emitter implementation was extracted to a focused library
(https://github.com/vivarium-collective/pbg-emitters) so it can ship
heavy optional deps (xarray / zarr / zarrs) per-emitter and iterate
independently. viva_ecoli_core imports from here go through this shim so
existing call sites (and external users of
``viva_ecoli_core.library.xarray_emitter``) keep working.

viva_ecoli_core-specific layers stay in this package:
  * ``viva_ecoli_core.library.emitter_presets`` — the xarray emitter preset
    builder that reproduces vEcoli's exact metadata keys / validators.
  * ``viva_ecoli_core.library.xarray_run`` — lineage walk over xarray output.
  * the vEcoli-parity test + golden fixture in ``tests/`` exercise the
    shimmed class against the vendored baseline.
"""

# Re-export the public API from pbg-emitters. If the [xarray] extra
# (and therefore xarray / zarr / zarrs) isn't installed,
# ``from viva_emitters.xarray_emitter import XArrayEmitter`` raises
# ImportError; we wrap that in a friendlier message that points at the
# viva_ecoli_core extra (which now pulls pbg-emitters[xarray]).
try:
    from viva_emitters.xarray_emitter import XArrayEmitter  # noqa: F401
except ImportError as e:
    raise ImportError(
        f"viva_ecoli_core.library.xarray_emitter requires the [xarray] extra. "
        f"Install with: pip install 'viva-ecoli-core[xarray]'. (missing: {e.name})"
    ) from e

__all__ = ["XArrayEmitter"]
