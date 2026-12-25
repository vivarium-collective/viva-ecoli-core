"""Probe: is the basal DB content byte-identical across seeds?

Needs two built param-DB dirs (seed 0 and seed 7), given via env vars
VIVA_PARAMDB_PROBE_SEED0 / VIVA_PARAMDB_PROBE_SEED7. Skips otherwise.

These are exactly the files ``base_content_fingerprint`` hashes, so this probe
is the empirical backing for the chassis-free base-invariance proof.
"""
import os
from pathlib import Path

import pytest

FILES = ("parameters.duckdb", "arrays/arrays.parquet")


def test_db_content_byte_identical_across_seed():
    d0, d7 = (os.environ.get(v) for v in
              ("VIVA_PARAMDB_PROBE_SEED0", "VIVA_PARAMDB_PROBE_SEED7"))
    if not (d0 and d7 and Path(d0).is_dir() and Path(d7).is_dir()):
        pytest.skip("no built basal param-DB at seed 0 and seed 7 "
                    "(set VIVA_PARAMDB_PROBE_SEED0/SEED7)")
    for f in FILES:
        assert (Path(d0) / f).read_bytes() == (Path(d7) / f).read_bytes(), f
