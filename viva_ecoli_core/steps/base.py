"""
Base step class for viva_ecoli_core.

Subclasses define inputs()/outputs() directly using bigraph-schema types.
"""

from __future__ import annotations

import logging
import os
import warnings

from process_bigraph import Step
from process_bigraph.composite import SyncUpdate

from viva_ecoli_core.library.cache_version import StaleCacheError

logger = logging.getLogger(__name__)

#: Env var that forces strict mode on EVERY V2Step for the process: a caught
#: ``update()`` exception is re-raised instead of swallowed. Set it (``1`` /
#: ``true`` / ``yes`` / ``on``) in CI or a debugging run to make broken steps
#: fail loud without editing code. Read at invoke time so it can be toggled per
#: run. See ``_strict_env``.
_STRICT_ENV = "VIVA_ECOLI_CORE_STRICT_STEPS"

# Classes that have already had one swallowed-update warning emitted in this
# process. One line per class, not per tick: a per-tick listener that trips on
# missing data would otherwise flood the warnings channel, while zero lines is
# how the chain-dispatch batch runner lost whole generations without a trace.
# NOTE: this dedup is for the concise ``warnings.warn`` summary only -- the
# full-traceback ERROR log (#654) fires on every caught exception.
_SWALLOW_WARNED: set[str] = set()


def _strict_env() -> bool:
    """True when ``VIVA_ECOLI_CORE_STRICT_STEPS`` is set to a truthy value."""
    return os.environ.get(_STRICT_ENV, "").strip().lower() in {
        "1",
        "true",
        "yes",
        "on",
    }


class V2Step(Step):
    """Step base class for viva_ecoli_core.

    Subclasses override inputs()/outputs() with explicit bigraph-schema
    types.  Wraps update() in error handling so missing data doesn't
    crash the Composite's step cascade.

    ``raise_update_errors`` opts a subclass OUT of that swallow. The swallow
    is a per-tick listener convenience: a derived-value step that trips on a
    store that is not seeded yet should skip the tick, not abort the cell. It
    is the wrong default for an ORCHESTRATOR step whose single invocation IS
    the run -- ``BatchBaselineRunner`` dispatches every generation of every
    seed from one ``update()``, so an exception there (a stale ParCa cache, an
    injection-seam error, an S3 write failure) means the composite ran,
    produced nothing, and still reported success: the outer document's only
    artifact is the always-present global_time-only emitter row. That is the
    CD2 chain-dispatch "no emitted output" signature, reproduced locally
    (StaleCacheError inside the batch -> ``Composite.run()`` returned normally
    with an empty ``batch`` store). Such a step sets this True so the failure
    propagates out of ``Composite.run()`` with its real traceback.
    """

    config_schema = {}

    #: When True, an exception raised by ``update()`` propagates instead of
    #: being replaced by an empty update. Set on orchestrator steps. Strict
    #: mode can also be forced process-wide with the ``VIVA_ECOLI_CORE_STRICT_STEPS`` env
    #: var (see ``_STRICT_ENV``) without editing the class.
    raise_update_errors: bool = False

    def inputs(self):
        return {}

    def outputs(self):
        return {}

    def invoke(self, state, interval=None):
        """Override invoke to catch errors from missing data (see class doc).

        Tolerant default (#654): the exception is swallowed and the step
        returns ``SyncUpdate({})`` so a genuinely-missing input skips the tick
        rather than aborting the cell -- but the swallow is NOT silent. The
        full traceback is logged at ERROR with the step's identity on every
        occurrence, so a broken step is distinguishable from one with nothing
        to say. Strict mode (``raise_update_errors`` on the class, or the
        ``VIVA_ECOLI_CORE_STRICT_STEPS`` env var) re-raises the original exception instead.

        One exception is NEVER swallowed, regardless of strict mode (#902): a
        ``StaleCacheError`` means the cache on disk no longer matches the
        current code/fixtures, which is never a legitimate "nothing to say this
        tick" condition -- it is a correctness error that must abort the run.
        Swallowed, it let ``Division`` silently skip building a daughter: the
        cell grew to the per-generation cap and never divided, and the run
        exited 0 with plausible-but-wrong parquet (one unused-import deletion
        rehashed a fingerprinted file -> 8 generations silently dropped to 1).
        Re-raising it here closes that class for every step, not just Division.
        """
        try:
            update = self.update(state)
        except StaleCacheError:
            # A stale cache is a correctness error, never a skip-this-tick
            # condition -- propagate it even for tolerant (non-strict) steps.
            raise
        except Exception as exc:
            if self.raise_update_errors or _strict_env():
                raise
            _log_swallowed(type(self), exc)
            update = {}
        return SyncUpdate(update)


def _log_swallowed(cls: type, exc: BaseException) -> None:
    """Make a swallowed ``update()`` exception loud (#654).

    Before this, a swallowed exception left no trace at all. Two channels now:

    * the full traceback at ERROR through the module logger, every occurrence,
      so operators see exactly which step failed and why; and
    * a single concise ``RuntimeWarning`` per class, so an interactive run
      surfaces the misbehaving step once without a per-tick listener flooding
      the warnings channel.
    """
    key = f"{cls.__module__}.{cls.__qualname__}"
    logger.error(
        "%s.update() raised %s and was swallowed (replaced by {}); the step "
        "contributed no update this tick. Set raise_update_errors on the class "
        "or VIVA_ECOLI_CORE_STRICT_STEPS=1 to re-raise instead.",
        key,
        type(exc).__name__,
        exc_info=exc,
    )
    if key in _SWALLOW_WARNED:
        return
    _SWALLOW_WARNED.add(key)
    warnings.warn(
        f"{key}.update() raised {type(exc).__name__}: {exc} -- the step's update "
        f"was replaced by {{}} (V2Step swallows update errors unless "
        f"raise_update_errors is set). Further occurrences for this class are "
        f"not reported.",
        RuntimeWarning,
        stacklevel=3,
    )
