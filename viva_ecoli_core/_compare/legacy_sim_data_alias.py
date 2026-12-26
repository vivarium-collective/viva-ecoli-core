"""Runtime import alias so a legacy/v2ecoli ``simData.cPickle`` unpickles here.

Some pre-built reference bundles (including v2ecoli's) were pickled under an
older top-level module name. Their pickles name ``<old>.*`` modules, so a plain
``import <old>`` must resolve for the bundle to load. This package does not
co-install that package (they share a global registry and MUST NOT import
together), so we alias the old name to ``viva_ecoli_core`` via a meta-path
finder — only when the real package is genuinely absent.

This is the importable, runtime equivalent of the collection-time shim in
``tests/conftest.py`` (which delegates here). It lets the DB-vs-sim_data differ
and any other plain-python consumer load a reference bundle without pytest.

NOTE: this module references the legacy name only as a STRING and installs a
finder; it never ``import``s it, so the engine's no-foreign-import hygiene gates
(``tests/test_clean_engine.py``) are not tripped.
"""
from __future__ import annotations

import importlib
import importlib.abc
import importlib.util
import sys

_OLD = "v2ecoli"
_NEW = "viva_ecoli_core"


class _AliasLoader(importlib.abc.Loader):
    def __init__(self, real: str):
        self._real = real

    def create_module(self, spec):
        return importlib.import_module(self._real)

    def exec_module(self, module):
        pass


class _AliasFinder(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == _OLD or fullname.startswith(_OLD + "."):
            real = _NEW + fullname[len(_OLD):]
            try:
                if importlib.util.find_spec(real) is None:
                    return None
            except (ImportError, ValueError):
                return None
            return importlib.util.spec_from_loader(fullname, _AliasLoader(real))
        return None


def install_v2ecoli_alias() -> bool:
    """Install the legacy-name import alias if needed. Idempotent.

    Returns True if an alias finder is active afterwards, False if the real
    legacy package is importable (then no alias is installed, and its own
    modules load).
    """
    # Already installed? (idempotent — never stack duplicate finders.)
    if any(isinstance(f, _AliasFinder) for f in sys.meta_path):
        return True
    # Our finder is not present, so find_spec reflects reality: if a real
    # package by that name is importable, do NOT shadow it.
    try:
        if importlib.util.find_spec(_OLD) is not None:
            return False
    except (ImportError, ValueError):
        pass
    sys.meta_path.insert(0, _AliasFinder())
    return True
