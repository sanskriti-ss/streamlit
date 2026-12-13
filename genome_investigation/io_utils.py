"""Shared I/O helpers."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd
import yaml


def normalize_bacid(value: Any) -> str:
    """Normalize BacID for joins across CSVs (158570 vs 158570.0)."""
    if pd.isna(value):
        return ""
    s = str(value).strip()
    if s.lower() in ("nan", "none", ""):
        return ""
    if s.endswith(".0"):
        s = s[:-2]
    return s


def rows_for_bacid(frame: pd.DataFrame, value: Any) -> pd.DataFrame:
    bacid = normalize_bacid(value)
    if not bacid or "BacID" not in frame:
        return frame.iloc[0:0]
    return frame[frame["BacID"].map(normalize_bacid).eq(bacid)]


def rows_for_assembly(frame: pd.DataFrame, row) -> pd.DataFrame:
    accession = str(row.get("genome_accession", "")).strip()
    if not re.fullmatch(r"GC[AF]_\d+\.\d+", accession) or "genome_accession" not in frame:
        return frame.iloc[0:0]
    strain = rows_for_bacid(frame, row.get("BacID"))
    return strain[strain["genome_accession"].astype(str).str.strip().eq(accession)]


def verified_assembly(row) -> str:
    """Return the versioned assembly only when strain identity was verified."""
    accession = str(row.get("genome_accession", "")).strip()
    score = pd.to_numeric(row.get("match_confidence"), errors="coerce")
    source = str(row.get("source_database", ""))
    notes = str(row.get("match_notes", ""))
    trusted = source.startswith("bacdive") or "matches species and full strain designation" in notes
    if trusted and pd.notna(score) and score >= 0.9 and re.fullmatch(r"GC[AF]_\d+\.\d+", accession):
        return accession
    return ""


def species_slug(name: str) -> str:
    s = re.sub(r"[^\w\s-]", "", str(name).strip().lower())
    s = re.sub(r"[-\s]+", "_", s)
    return s[:80] or "unknown_species"


def load_yaml(path: Path) -> dict:
    with path.open(encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def load_selected_species(path: Path) -> Dict[str, Any]:
    cfg = load_yaml(path)
    species: List[str] = []
    bacdive_ids: List[str] = []

    if isinstance(cfg.get("species"), list):
        species.extend(str(s) for s in cfg["species"])
    if isinstance(cfg.get("bacdive_ids"), list):
        bacdive_ids.extend(str(x) for x in cfg["bacdive_ids"])

    for block in cfg.get("categories") or []:
        if isinstance(block, dict) and isinstance(block.get("species"), list):
            species.extend(str(s) for s in block["species"])

    return {
        "species": list(dict.fromkeys(species)),
        "bacdive_ids": list(dict.fromkeys(bacdive_ids)),
        "enable_antismash": bool(cfg.get("enable_antismash", False)),
        "raw": cfg,
    }
