import importlib, sys


def test_import_viva_ecoli_core_does_not_import_pbg_parsimony():
    """viva_ecoli_core CORE must stay lean: importing it (and the baseline composite) must
    not eagerly import pbg_parsimony. Structural packing lives behind the OPTIONAL
    `viva_ecoli_core[structural]` extra and is imported lazily (viva_ecoli_core/structural/,
    workbench_viewers delegation), so a plain viva_ecoli_core install never pulls the
    parsimony/rust toolchain."""
    for m in list(sys.modules):
        if m == "pbg_parsimony" or m.startswith("pbg_parsimony."):
            del sys.modules[m]
    importlib.import_module("viva_ecoli_core")
    import viva_ecoli_core.composites.ecoli_baseline  # noqa: F401
    assert not any(m == "pbg_parsimony" or m.startswith("pbg_parsimony.")
                   for m in sys.modules), "viva_ecoli_core must not import pbg_parsimony"


# NOTE: `test_structural_modules_gone` was removed when the structural (3D)
# investigation was deliberately brought back into viva_ecoli_core (viva_ecoli_core/structural/ +
# the ecoli_structural composite + the structural-ecoli investigation), reversing
# PR #615's removal. The lean-core invariant above is what still matters: structural
# is present but opt-in (the `structural` extra) and never imported by viva_ecoli_core core.
