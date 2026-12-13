"""
Per-metabolite phenotype confidence (resistance / production / utilization).

Combines BacDive-tested calls (pinned to 1.0 / 0.0) with genomic evidence for
*untested* metabolites:
  - resistance:   AMRFinder gene Class/Subclass + %identity*%coverage
  - production:   antiSMASH BGC product types (putative, capped)
  - utilization:  CAZyme / transporter annotations in protein FASTA (saturating)

These are heuristic, genomic-evidence confidences, NOT calibrated probabilities.
Only BacDive-observed phenotypes reach 1.0; untested production/utilization are
capped below 1.0 because genomic potential does not prove the phenotype.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from genome_investigation.genome_paths import find_protein_fasta
from bacdive_release.observations import outcome
from genome_investigation.io_utils import normalize_bacid, rows_for_assembly, rows_for_bacid, species_slug, verified_assembly

CONF_COLUMNS = [
    "BacID", "species", "genome_accession", "activity", "metabolite", "assay_method",
    "call_status", "confidence", "evidence", "observed",
]

PRODUCTION_PUTATIVE_CAP = 0.65
UTILIZATION_CAP = 0.9
RESISTANCE_CAP = 0.98

# antiSMASH product token -> displayed compound class
BGC_PRODUCT_LABELS: Dict[str, str] = {
    "nrps": "Nonribosomal peptide",
    "t1pks": "Polyketide (type I)",
    "t2pks": "Polyketide (type II)",
    "t3pks": "Polyketide (type III)",
    "pks": "Polyketide",
    "transatpks": "Polyketide (trans-AT)",
    "terpene": "Terpene",
    "terpene-precursor": "Terpene",
    "ripp-like": "RiPP",
    "lassopeptide": "Lasso peptide",
    "proteusin": "Proteusin (RiPP)",
    "lanthipeptide": "Lanthipeptide",
    "thiopeptide": "Thiopeptide",
    "sactipeptide": "Sactipeptide",
    "rre-containing": "RiPP (RRE)",
    "siderophore": "Siderophore",
    " nrp-metallophore": "Metallophore",
    "ectoine": "Ectoine",
    "betalactone": "Beta-lactone",
    "cyclic-lactone-autoinducer": "Acyl-homoserine-lactone",
    "redox-cofactor": "Redox cofactor",
    "butyrolactone": "Butyrolactone",
}

# utilization substrate -> annotation keywords (lowercase substrings)
UTILIZATION_ENZYMES: Dict[str, List[str]] = {
    "cellulose": ["cellulase", "endoglucanase", "cellobiohydrolase", "glycoside hydrolase"],
    "xylan": ["xylanase", "xylosidase", "xylan"],
    "starch": ["amylase", "pullulanase", "glucoamylase", "starch"],
    "chitin": ["chitinase", "chitin"],
    "pectin": ["pectinase", "pectate lyase", "polygalacturonase"],
    "lactose": ["beta-galactosidase", "lacz", "lactose"],
    "sucrose": ["sucrase", "invertase", "levanase", "sucrose"],
    "mannan": ["mannanase", "mannosidase", "mannan"],
    "arabinose": ["arabinofuranosidase", "arabinosidase", "arabinose"],
    "glucose": ["glucokinase", "glucose-6", "pts system glucose"],
    "fructose": ["fructokinase", "fructose", "pts system fructose"],
    "maltose": ["maltose", "maltodextrin", "malphosphorylase"],
}

# AMRFinder Class/Subclass token -> displayed antibiotic class
RESISTANCE_DRUGS: Dict[str, str] = {
    "beta-lactam": "Beta-lactams",
    "carbapenem": "Carbapenems",
    "cephalosporin": "Cephalosporins",
    "tetracycline": "Tetracycline",
    "macrolide": "Macrolides",
    "aminoglycoside": "Aminoglycosides",
    "phenicol": "Chloramphenicol",
    "glycopeptide": "Vancomycin",
    "vancomycin": "Vancomycin",
    "fosfomycin": "Fosfomycin",
    "streptogramin": "Streptogramins",
    "lincosamide": "Lincosamides",
    "fluoroquinolone": "Fluoroquinolones",
    "quinolone": "Fluoroquinolones",
    "sulfonamide": "Sulfonamides",
    "trimethoprim": "Trimethoprim",
    "rifamycin": "Rifampicin",
    "bleomycin": "Bleomycin",
    "nitroimidazole": "Nitroimidazoles",
}


def _amr_tsv_path(amr_root: Path, species: str, accession: str) -> Optional[Path]:
    p = amr_root / species_slug(species) / str(accession) / "amrfinder.tsv"
    return p if p.exists() else None


def resistance_confidence(amr_tsv: Optional[Path]) -> Dict[str, float]:
    """Antibiotic class label -> best confidence from matching AMR genes."""
    out: Dict[str, float] = {}
    if not amr_tsv or not amr_tsv.exists() or amr_tsv.stat().st_size == 0:
        return out
    df = pd.read_csv(amr_tsv, sep="\t", low_memory=False)
    if df.empty:
        return out

    ident = pd.to_numeric(df.get("% Identity to reference"), errors="coerce").fillna(80) / 100.0
    cov = pd.to_numeric(df.get("% Coverage of reference"), errors="coerce").fillna(80) / 100.0
    cls = df.get("Class", pd.Series([""] * len(df))).astype(str)
    sub = df.get("Subclass", pd.Series([""] * len(df))).astype(str)
    blob = (cls + " " + sub).str.lower()

    for i, text in blob.items():
        # 0.5 (gene present) .. ~1.0 (perfect identity+coverage)
        score = 0.5 + 0.5 * float(ident.get(i, 0.8)) * float(cov.get(i, 0.8))
        score = round(min(score, RESISTANCE_CAP), 3)
        for token, label in RESISTANCE_DRUGS.items():
            if token in text:
                out[label] = max(out.get(label, 0.0), score)
    return out


def production_confidence(bgc_types: str) -> Dict[str, float]:
    """Compound class label -> putative production confidence (capped)."""
    out: Dict[str, float] = {}
    for tok in str(bgc_types or "").split(";"):
        tok = tok.strip().lower()
        if not tok:
            continue
        label = BGC_PRODUCT_LABELS.get(tok)
        if label is None:
            for key, val in BGC_PRODUCT_LABELS.items():
                if key.strip() and key.strip() in tok:
                    label = val
                    break
        if label:
            out[label] = max(out.get(label, 0.0), PRODUCTION_PUTATIVE_CAP)
    return out


def utilization_confidence(faa: Optional[Path]) -> Dict[str, float]:
    """Substrate label -> saturating confidence from enzyme annotation counts."""
    out: Dict[str, float] = {}
    if not faa or not faa.exists():
        return out
    counts = {s: 0 for s in UTILIZATION_ENZYMES}
    with faa.open(encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith(">"):
                continue
            header = line.lower()
            for sub, kws in UTILIZATION_ENZYMES.items():
                if any(kw in header for kw in kws):
                    counts[sub] += 1
    for sub, n in counts.items():
        if n > 0:
            # n=1 -> 0.5, n=2 -> 0.75, n=3 -> 0.875, saturating at cap
            # Keep the lowercase substrate key so names merge with other layers.
            out[sub] = round(min(UTILIZATION_CAP, 1 - 0.5 ** n), 3)
    return out


def _observed_calls(phenotypes: pd.DataFrame):
    """Aggregate observed outcomes at the assay level, independent of row order."""
    statuses = {}
    for _, row in phenotypes.iterrows():
        activity = str(row["activity"])
        if activity not in {"utilization", "production", "resistance", "sensitivity"} or pd.isna(row["metabolite"]):
            continue
        metabolite = str(row["metabolite"]).strip()
        if not metabolite:
            continue
        method = row.get("detail") if activity == "utilization" else ""
        method = " ".join(str(method).lower().split()) if pd.notna(method) else ""
        result = str(row["result"]).strip().lower()
        call = "positive" if result in {"resistant", "sensitive"} else outcome(result)
        statuses.setdefault((activity, metabolite, method), set()).add(call)

    resolved = {}
    for key, calls in statuses.items():
        determinate = calls & {"positive", "negative"}
        resolved[key] = "conflicting" if len(determinate) == 2 else next(iter(determinate), "ambiguous")
    return resolved


def build_confidence_table(
    focal: pd.DataFrame,
    pheno: pd.DataFrame,
    *,
    amr_root: Path,
    genome_root: Path,
    antismash_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Join BacDive observations by strain and genome evidence by verified assembly."""
    rows = []
    for _, row in focal.iterrows():
        bacid = normalize_bacid(row.get("BacID"))
        if not bacid:
            continue
        species = str(row["species"])
        accession = verified_assembly(row)
        record = {"BacID": bacid, "species": species, "genome_accession": accession}
        observed = _observed_calls(rows_for_bacid(pheno, bacid))
        observed_labels = {(activity, metabolite.casefold()) for activity, metabolite, _ in observed}
        for (activity, metabolite, method), call in sorted(observed.items()):
            rows.append({
                **record, "activity": activity, "metabolite": metabolite, "assay_method": method,
                "call_status": call, "confidence": {"positive": 1.0, "negative": 0.0}.get(call),
                "evidence": "BacDive (observed)", "observed": True,
            })
        if not accession:
            continue

        matches = rows_for_assembly(antismash_summary, row)
        bgc_types = ";".join(matches.get("bgc_types", pd.Series(dtype=str)).dropna().astype(str).unique())
        predictions = {
            "resistance": resistance_confidence(_amr_tsv_path(amr_root, species, accession)),
            "production": production_confidence(bgc_types),
            "utilization": utilization_confidence(find_protein_fasta(genome_root / species_slug(species) / accession)),
        }
        for activity, values in predictions.items():
            for metabolite, score in sorted(values.items()):
                if (activity, metabolite.casefold()) in observed_labels:
                    continue
                rows.append({
                    **record, "activity": activity, "metabolite": metabolite, "assay_method": "",
                    "call_status": "predicted", "confidence": score,
                    "evidence": f"genomic ({activity})", "observed": False,
                })
    return pd.DataFrame(rows, columns=CONF_COLUMNS).drop_duplicates()
