"""Match confidence scoring for genome metadata lookups."""

from __future__ import annotations

import re
from typing import Any, Dict, Optional, Tuple

RowLike = Dict[str, Any]


def _norm(s: Any) -> str:
    if s is None:
        return ""
    if isinstance(s, float) and s != s:  # NaN
        return ""
    t = str(s).strip().lower()
    if t in ("nan", "none", ""):
        return ""
    return re.sub(r"\s+", " ", t)


def score_bacdive_direct() -> Tuple[float, str]:
    return 1.0, "BacDive strain record lists genome assembly accession"


def _contains_designation(text: str, designation: str) -> bool:
    return bool(designation and re.search(rf"(?<![a-z0-9]){re.escape(designation)}(?![a-z0-9])", text))


def score_ncbi_match(
    row: RowLike,
    candidate: Dict[str, Any],
    *,
    allow_species_only: bool,
) -> Tuple[float, str]:
    """
    Score NCBI assembly match against input row.
    candidate expects keys: organism_name, assembly_accession, strain_name (optional)
    """
    species = _norm(row.get("species"))
    genus = _norm(row.get("genus"))
    strain = _norm(row.get("strain"))
    if strain in {"strain", "type strain", "unknown", "unassigned", "not available", "na", "n/a", "type"}:
        strain = ""

    org = _norm(candidate.get("organism_name"))
    asm_name = _norm(candidate.get("assembly_name", ""))
    cand_strain = _norm(candidate.get("strain_name", ""))

    if not species and not genus:
        return 0.0, "missing species/genus in input row"

    species_match = _contains_designation(org or asm_name, species)
    genus_match = _contains_designation(org or asm_name, genus)
    strain_hit = bool(strain) and (
        cand_strain == strain if cand_strain
        else _contains_designation(org, strain) or _contains_designation(asm_name, strain)
    )

    if species_match and strain_hit:
        return 0.92, "NCBI assembly matches species and full strain designation"
    if species_match and allow_species_only:
        return 0.58, "NCBI species-level match only (strain not verified)"
    if genus_match and allow_species_only:
        return 0.45, "NCBI genus-level match only"
    return 0.0, "species match too weak without --allow-species-only"


def pick_best_candidate(
    row: RowLike,
    candidates: list[Dict[str, Any]],
    *,
    allow_species_only: bool,
) -> Tuple[Optional[Dict[str, Any]], float, str]:
    best: Optional[Dict[str, Any]] = None
    best_score = -1.0
    best_note = ""
    tied_accessions = set()
    for cand in candidates:
        score, note = score_ncbi_match(row, cand, allow_species_only=allow_species_only)
        if score > best_score:
            best_score = score
            best = cand
            best_note = note
            tied_accessions = {_norm(cand.get("assembly_accession"))}
        elif score == best_score and score > 0:
            tied_accessions.add(_norm(cand.get("assembly_accession")))
    if len(tied_accessions) > 1:
        return None, 0.0, "multiple NCBI accessions share the highest match score"
    if best is None or best_score <= 0:
        return None, 0.0, "no acceptable NCBI candidate"
    return best, best_score, best_note
