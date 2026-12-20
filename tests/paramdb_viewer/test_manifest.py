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
