from viva_ecoli_core.paramdb.fingerprint import base_fit_key, fit_content_key


def test_base_fit_key_shared_across_conditions():
    base = {"mode": "basal", "seed": 0}
    k_basal = base_fit_key({**base, "condition": "basal", "fixed_media": None}, neutralize_seed=True)
    k_acet = base_fit_key({**base, "condition": "with_acetate", "fixed_media": "minimal_acetate"}, neutralize_seed=True)
    assert k_basal == k_acet


def test_base_fit_key_shared_across_seeds_when_neutralized():
    b = {"mode": "basal", "condition": "basal", "fixed_media": None}
    assert base_fit_key({**b, "seed": 0}, neutralize_seed=True) == base_fit_key({**b, "seed": 7}, neutralize_seed=True)
    assert base_fit_key({**b, "seed": 0}, neutralize_seed=False) != base_fit_key({**b, "seed": 7}, neutralize_seed=False)


def test_base_fit_key_distinguishes_fits():
    b = {"condition": "basal", "fixed_media": None, "seed": 0}
    assert base_fit_key({**b, "mode": "basal"}, neutralize_seed=True) != base_fit_key({**b, "mode": "super"}, neutralize_seed=True)


def test_base_fit_key_keeps_population_params():
    b = {"mode": "basal", "condition": "basal", "seed": 0}
    assert base_fit_key({**b, "n_seeds": 3}, neutralize_seed=True) != base_fit_key({**b, "n_seeds": 5}, neutralize_seed=True)


def test_fit_content_key_unchanged_by_refactor():
    # Pinned: must equal the pre-refactor hashing of the same components.
    import hashlib, json
    from viva_ecoli_core.paramdb import fingerprint as fp
    bp = {"mode": "basal", "condition": "basal", "seed": 3}
    tv, si = {"a": "1"}, {"v": "2"}
    agg = hashlib.sha256()
    agg.update(b"closure\n"); agg.update(json.dumps(list(fp._fit_closure_hashes()), sort_keys=True).encode())
    agg.update(b"\nsources_identity\n"); agg.update(json.dumps(si, sort_keys=True, default=str).encode())
    agg.update(b"\nfit_params\n"); agg.update(json.dumps(fp._extract_fit_params(bp), sort_keys=True, default=str).encode())
    agg.update(b"\ntool_versions\n"); agg.update(json.dumps(tv, sort_keys=True, default=str).encode())
    agg.update(b"\nprovenance\n"); agg.update(json.dumps(dict(fp._provenance_identity()), sort_keys=True, default=str).encode())
    assert fit_content_key(bp, tool_versions=tv, sources_identity=si) == agg.hexdigest()


def test_env_n_seeds_not_neutralized(monkeypatch):
    bp = {"mode": "basal", "condition": "basal", "fixed_media": None, "seed": 0}
    monkeypatch.setenv("V2PARCA_N_SEEDS", "3")
    k3 = base_fit_key(bp, neutralize_seed=True)
    monkeypatch.setenv("V2PARCA_N_SEEDS", "4")
    assert k3 != base_fit_key(bp, neutralize_seed=True)


def test_condition_and_fixed_media_neutralized_independently():
    b = {"mode": "basal", "seed": 0}
    ref = base_fit_key({**b, "condition": "basal", "fixed_media": None}, neutralize_seed=True)
    assert ref == base_fit_key({**b, "condition": "basal", "fixed_media": "minimal_acetate"}, neutralize_seed=True)
    assert ref == base_fit_key({**b, "condition": "with_aa", "fixed_media": None}, neutralize_seed=True)
