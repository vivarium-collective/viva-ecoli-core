import sys

import viva_ecoli_core as vec

FORBIDDEN = ("v2ecoli", "scripts.", "runscripts")


def _is_third_party(mod):
    f = getattr(mod, "__file__", None) or ""
    return "site-packages" in f or "dist-packages" in f


def _foreign():
    # Not foreign: (a) the conftest legacy-pickle shim's legacy-name ALIASES of
    # viva_ecoli_core modules; (b) top-level packages that merely live in
    # site-packages -- bigraph-schema's package discovery imports every
    # installed distribution, including the vEcoli fork's own `runscripts`.
    # That is third-party discovery, not engine code reaching out; the static
    # AST test below is what proves no engine source imports them.
    return [m for m, mod in list(sys.modules.items())
            if (m == "scripts" or m.startswith(FORBIDDEN))
            and not getattr(mod, "__name__", "").startswith("viva_ecoli_core")
            and not _is_third_party(mod)]


def test_no_foreign_imports():
    # viva_ecoli_core.workflow.* is engine now and is NOT flagged.
    assert not _foreign()


def test_builds_with_no_research_content(legacy_cache_dir, legacy_bundle_verify_bypass):
    assert vec.build_composite("ecoli_baseline", cache_dir=str(legacy_cache_dir))
    core = vec.build_core()
    assert core is not None
    assert not _foreign()


def test_build_core_runs_without_bundle():
    assert vec.build_core() is not None
    assert not _foreign()


def test_opt_in_hooks_off_by_default():
    from viva_ecoli_core.composites.ecoli_baseline import WCM_PARAMETERS
    # The engine's real config accessor: the baseline generator's declared params.
    assert "match_simdata" in WCM_PARAMETERS and "perturbations" in WCM_PARAMETERS
    assert WCM_PARAMETERS["match_simdata"]["default"] in (None, "")
    assert WCM_PARAMETERS["perturbations"]["default"] in (None, {})


def test_hook_seams_default_noop_and_registrable():
    from viva_ecoli_core.hooks import (
        get_match_simdata_hook, get_perturbation_hook,
        register_match_simdata_hook, register_perturbation_hook)
    core = vec.build_core()
    assert get_match_simdata_hook(core) is None
    assert get_perturbation_hook(core) is None
    fn = lambda *a, **k: None  # noqa: E731
    register_match_simdata_hook(core, fn)
    register_perturbation_hook(core, fn)
    assert get_match_simdata_hook(core) is fn
    assert get_perturbation_hook(core) is fn
    assert get_match_simdata_hook(vec.build_core()) is None  # per-core, not global


def test_no_static_scripts_or_v2ecoli_imports():
    """No import statement (any depth) targets scripts/runscripts/v2ecoli."""
    import ast
    import pathlib
    root = pathlib.Path(vec.__file__).parent
    bad = []
    for f in list(root.rglob("*.py")) + list((root.parent / "tests").glob("*.py")):
        if f.name in ("test_clean_engine.py", "conftest.py"):
            continue
        if f.name == "vivarium_ecoli_engine.py":  # runscripts = the external vEcoli FORK package, guarded ImportError
            continue
        for n in ast.walk(ast.parse(f.read_text())):
            mods = ([a.name for a in n.names] if isinstance(n, ast.Import)
                    else [n.module or ""] if isinstance(n, ast.ImportFrom) and not n.level
                    else [])
            for m in mods:
                if m.split(".")[0] in ("scripts", "runscripts", "v2ecoli"):
                    bad.append(f"{f.relative_to(root.parent)}:{n.lineno}: {m}")
    assert not bad, "\n".join(bad)


def test_fingerprint_inputs_all_exist():
    import os
    from viva_ecoli_core.library import cache_version as cv
    root = os.path.dirname(os.path.dirname(vec.__file__))
    missing = [f for f in cv.INPUT_FILES if not os.path.exists(os.path.join(root, f))]
    assert not missing, missing
    assert "models/parca/parca_state.pkl.gz" not in cv.INPUT_FILES


def test_verify_cache_version_passes_on_self_built_fingerprint(tmp_path):
    from viva_ecoli_core.library import cache_version as cv
    d = tmp_path / "bundle"
    d.mkdir()
    (d / cv.CACHE_VERSION_FILENAME).write_text(
        __import__("json").dumps(cv.compute_cache_version().to_dict()))
    cv.verify_cache_version(str(d))  # must not raise
