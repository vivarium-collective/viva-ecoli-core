"""The UI manifest declares one dockable panel wired to a real JS entry + assets."""
import json
import re
from pathlib import Path

PKG = Path(__file__).resolve().parents[2] / "viva_ecoli_core" / "paramdb_viewer"


def test_manifest_declares_one_panel_with_matching_entry_and_assets():
    manifest = json.loads((PKG / "ui-manifest.json").read_text())

    assert len(manifest["panels"]) == 1
    panel = manifest["panels"][0]
    for field in ("id", "title", "icon", "group", "side", "entry"):
        assert panel.get(field), f"panel missing {field}"

    js = (PKG / "static" / "viewer.js").read_text()
    assert re.search(r"\b" + re.escape(panel["entry"]) + r"\b", js), (
        f"entry {panel['entry']} not defined in viewer.js")

    for rel in manifest["css"] + manifest["js"]:
        assert (PKG / "static" / rel).exists(), f"missing asset {rel}"


def test_viewer_js_normalizes_api_paths_to_leading_slash():
    """Regression guard: the host's ctx.api joins apiBase + path with NO
    separator and expects a leading-slash path. A trailing slash on API_BASE or
    a missing normalization makes every call 404 — and curl tests miss it."""
    js = (PKG / "static" / "viewer.js").read_text()
    assert "API_BASE = '/api/plugins/param-db-viewer'" in js  # no trailing slash
    assert "charAt(0) === '/'" in js  # bare paths normalized to a leading slash
