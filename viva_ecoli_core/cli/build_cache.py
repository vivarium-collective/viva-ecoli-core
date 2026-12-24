"""Build out/cache/ from the shipped ParCa fixture.

Hydrates models/parca/parca_state.pkl.gz into a SimulationDataEcoli
in memory (nothing is pickled and read back in between) and writes the
simulation-input bundle: initial_state.json, sim_data_cache.dill,
metadata.json, cache_version.json, and simData.cPickle -- the raw
SimulationData, for the vEcoli reference composite and for tools that need
the full sim_data (e.g. the viva_ecoli_core Explorer's builders). No ParCa re-run.

Use this whenever:
  - You pulled a branch that changed sim_data.py, the pint boundary,
    or models/parca/parca_state.pkl.gz.
  - Tests or reports abort with StaleCacheError.
  - You removed out/cache/ and want to recreate it.

Usage (the `viva_ecoli_core-cache` command, from an installed package or a checkout):
    viva_ecoli_core-cache                                 # default: out/cache, under the current directory
    viva_ecoli_core-cache --cache out/my                  # custom destination
    viva_ecoli_core-cache --fixture path/to/parca_state.pkl.gz

`python scripts/build_cache.py` runs the same from a checkout's root, so its relative paths resolve there.

For a full ParCa re-run (several hours) see docs/generate_full_parca.md.
"""
from __future__ import annotations

import argparse
import os
import time

from viva_ecoli_core.core import save_sim_input
from viva_ecoli_core.library.cache_version import (
    StaleCacheError,
    read_cache_version,
    verify_cache_version,
)
from viva_ecoli_core.processes.parca.data_loader import (
    _DEFAULT_PATH, hydrate_sim_data_from_state, load_parca_state,
)


# None: the ParCa state viva_ecoli_core ships (models/parca/parca_state.pkl.gz), found from a source checkout or an installed
# package alike (data_loader, through cache_version.candidate_repo_roots).
DEFAULT_FIXTURE = None
DEFAULT_CACHE_DIR = "out/cache"


def _normalize_strain(value: str | None) -> str | None:
    """Map wild-type sentinels to ``None`` for build_params consistency.

    ``viva-ecoli-core-parca --new-genes off`` means "no heterologous insertion", i.e.
    the wild-type build, which :data:`cache_version.DEFAULT_BUILD_PARAMS`
    represents as ``None`` (and which the in-process ``core.save_sim_input``
    path records as ``None`` when no strain is passed). Stamping the literal
    ``"off"`` instead would make a wild-type cache's stored ``new_genes`` differ
    from a wild-type request's ``None`` and trip ``verify_cache_version``'s
    wrong-strain check on a cache that is in fact correct. Normalize here so the
    CLI build path stamps the same value the other build paths do.
    """
    if value is None:
        return None
    v = value.strip()
    if v in ("", "off"):
        return None
    return v


def _cache_is_valid(cache_dir: str) -> bool:
    """Whether THIS process already sees a compatible cache at ``cache_dir``.

    Runs the same ``verify_cache_version`` the sim load path runs. Used by
    ``--if-stale`` to skip a redundant rebuild — the a1 fingerprint (with
    ``$VIVA_ECOLI_CORE_ROOT`` pinning the source tree) makes "valid for this process" the
    same answer another session gets, so two sessions that both "rebuild the
    cache" converge instead of ping-ponging each other's out/cache. Checks
    code/inputs compatibility only, not the requested strain/condition
    build_params; use a distinct ``--cache`` dir for a distinct strain.
    """
    if read_cache_version(cache_dir) is None:
        return False
    try:
        verify_cache_version(cache_dir)
        return True
    except StaleCacheError:
        return False


def check_perturbations(perturbations) -> dict[str, float]:
    """``perturbations`` as ``{transcription unit id: synthesis probability}`` with float values, or ``ValueError``.

    ``None`` and ``{}`` mean wild type. Anything else must be a map of string ids to plain numbers (not bools) in
    [0, 1], which is what ``rescale_initiation_probs`` divides among a unit's promoters; NaN fails the bound. It is
    checked before anything is loaded, and a document's value arrives here as written (see EcoliWCM's schema).
    """
    if perturbations is None or perturbations == {}:
        return {}
    if not isinstance(perturbations, dict) or not all(
            isinstance(k, str) and isinstance(v, (int, float)) and not isinstance(v, bool)
            for k, v in perturbations.items()):
        raise ValueError(f"perturbations must map transcription unit ids to numbers, got {perturbations!r}")
    bad = {k: v for k, v in perturbations.items() if not 0.0 <= v <= 1.0}
    if bad:
        raise ValueError(f"a perturbation is a synthesis probability in [0, 1]: {bad}")
    return {k: float(v) for k, v in perturbations.items()}


def build_cache(fixture: str | None, cache_dir: str,
                media_condition: str | None = None,
                fixed_media: str | None = None,
                new_genes: str | None = None,
                bundle_overrides: str | None = None,
                if_stale: bool = False,
                perturbations: dict[str, float] | None = None) -> None:
    """Build the simulation-input bundle at ``cache_dir`` from the ParCa state at ``fixture``.

    ``perturbations`` fixes the total synthesis probability of named transcription units
    (``{rna_data id: probability}``, e.g. ``{"TU00259[c]": 1.1e-3}``), as ``sim_data.genetic_perturbations`` does for
    the initial conditions and for TranscriptInitiation. It is stamped into the bundle's strain fingerprint, so the
    perturbed cache is not mistaken for wild type. An id the fixture does not have, or a value ``check_perturbations``
    refuses, raises ``ValueError``: the model would otherwise silently ignore it.
    """
    perturbations = check_perturbations(perturbations)
    fixture = fixture or str(_DEFAULT_PATH)

    if if_stale and _cache_is_valid(cache_dir):
        version = read_cache_version(cache_dir)
        print(f"--if-stale: cache at {cache_dir} is already valid for this "
              f"process (inputs_hash {version.inputs_hash[:16]}...); "
              f"skipping rebuild.")
        return

    t0 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] Loading fixture {fixture} ...")
    state = load_parca_state(fixture)
    print(f"    loaded in {time.time()-t0:.1f}s")

    t1 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] Hydrating sim_data ...")
    sim_data = hydrate_sim_data_from_state(state)
    print(f"    hydrated in {time.time()-t1:.1f}s")

    if perturbations:
        known = {str(i) for i in sim_data.process.transcription.rna_data["id"]}
        unknown = sorted(set(perturbations) - known)
        if unknown:
            raise ValueError(f"perturbations name transcription units the ParCa state does not have: {unknown}")
        sim_data.genetic_perturbations = perturbations

    if media_condition is not None:
        avail = dict(getattr(sim_data, "condition_to_doubling_time", {}) or {})
        if media_condition not in avail:
            raise SystemExit(f"unknown media_condition {media_condition!r}; "
                             f"known: {sorted(avail)}")
        print(f"    nutrient condition {media_condition!r} "
              f"(doubling {avail[media_condition]}), media {fixed_media!r}")

    t2 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] Building bundle at {cache_dir} ...")
    # save_sim_input (-> viva_ecoli_core.core._write_sim_input_bundle) already writes
    # a complete cache_version.json — with build_params (condition/
    # fixed_media/seed/n_seeds, T3/A7-A9) and configs (A6) — as its last
    # step. A SECOND write_cache_version(cache_dir, repo_root=repo_root)
    # call here used to re-derive a version with none of that (build_params
    # all None, configs empty) and clobber the correct file with it, purely
    # to have a `version` object to print inputs_hash from. Read the
    # already-written file back instead: same print, no clobber.
    # Declare the ParCa chassis this cache is derived from (schema 3): the
    # fixture pickle becomes the bundle's ``derived_from`` chain, so a swap of
    # the chassis moves ``inputs_hash`` and its provenance sidecar (if one
    # sits beside the fixture) is embedded. A schema-3 cache with no declared
    # chain is rejected by ``verify_cache_version`` (guard a).
    save_sim_input(sim_data, cache_dir,
                   condition=media_condition, fixed_media=fixed_media,
                   new_genes=_normalize_strain(new_genes),
                   bundle_overrides=_normalize_strain(bundle_overrides),
                   perturbations=perturbations,
                   sources=[{"layer": "chassis",
                             "path": os.path.abspath(fixture)}])

    version = read_cache_version(cache_dir)
    print(f"    bundle built in {time.time()-t2:.1f}s")
    print(f"    inputs_hash: {version.inputs_hash[:16]}...")

    print(f"\nTotal: {time.time()-t0:.1f}s")
    print("Bundle contents:")
    for f in sorted(os.listdir(cache_dir)):
        p = os.path.join(cache_dir, f)
        print(f"  {f}: {os.path.getsize(p)/1e6:.2f} MB")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fixture", default=DEFAULT_FIXTURE,
                        help="ParCa fixture pickle (default: the state viva_ecoli_core ships, "
                             "models/parca/parca_state.pkl.gz)")
    parser.add_argument("--cache", default=DEFAULT_CACHE_DIR, dest="cache_dir",
                        help=f"output bundle dir (default: {DEFAULT_CACHE_DIR})")
    parser.add_argument("--media-condition", default=None,
                        help="ParCa nutrient condition for the initial state / "
                             "doubling time (e.g. acetate; default basal)")
    parser.add_argument("--fixed-media", default=None,
                        help="media id pinned for the run (e.g. minimal_acetate)")
    parser.add_argument("--new-genes", default=None,
                        help="strain new-gene insertion subdir this cache was built "
                             "for (e.g. a new-gene strain name). Recorded into the bundle's "
                             "cache_version.json build_params so verify_cache_version "
                             "can reject a wrong-strain cache (P1-6). 'off'/empty = "
                             "wild-type. MUST match the value passed to viva-ecoli-core-parca.")
    parser.add_argument("--bundle-overrides", default=None,
                        help="bundle-overrides manifest path this cache was built for. "
                             "Recorded into build_params alongside --new-genes; same "
                             "wrong-strain-guard purpose. MUST match viva-ecoli-core-parca.")
    parser.add_argument("--if-stale", action="store_true",
                        help="skip the rebuild when this process already sees a "
                             "valid cache at --cache (verify_cache_version passes). "
                             "Lets two sessions that both rebuild converge instead "
                             "of ping-ponging. No-op build when the cache is valid.")
    args = parser.parse_args()
    build_cache(args.fixture, args.cache_dir,
                media_condition=args.media_condition, fixed_media=args.fixed_media,
                new_genes=args.new_genes, bundle_overrides=args.bundle_overrides,
                if_stale=args.if_stale)


if __name__ == "__main__":
    main()
