"""Shared provenance for the dashboard and its downloads."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "bacdive-data-manifest.json"


def load_manifest():
    if not MANIFEST_PATH.is_file():
        return {}
    return json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))


def release_filename(filename):
    stem, suffix = filename.rsplit(".", 1)
    release = load_manifest().get("release", "unversioned")
    return f"{stem}-{release}.{suffix}"
