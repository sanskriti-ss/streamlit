"""
Load and merge cross-kingdom phenotype layers for the symbiosis network app.
"""

from __future__ import annotations

import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import yaml

from utils.compound_identity import CompoundIndex
from utils.utilization import GRAPH_DEFAULT_METHODS, METHOD_NOT_REPORTED

REPO_ROOT = Path(__file__).resolve().parent.parent

LAYER_LABELS = {
    "bacteria_experimental": "Experimental bacteria",
    "bacteria_predicted": "Predicted bacteria",
    "fungi_experimental": "Experimental fungi",
    "fungi_predicted": "Predicted fungi",
}

UNIFIED_COLUMNS = [
    "entity_key",
    "kingdom",
    "species",
    "genus",
    "activity",
    "metabolite",
    "confidence",
    "observed",
    "source_layer",
    "source_metabolite",
    "evidence",
    "source_record",
    "genome_accession",
    "bridge_rule",
    "assay_method",
    "chemical_id",
    "source_chemical_id",
    "identity_status",
]

METADATA_COLS = {
    "BacID",
    "species",
    "genus",
    "order",
    "type_strain",
    "is_strain",
    "species_with_id",
    "strain",
    "entity_id",
    "kingdom",
    "entity_key",
    "species_count",
}


@dataclass
class LayerStatus:
    name: str
    label: str
    available: bool
    path: Optional[Path]
    row_count: int
    message: str = ""


def load_paths_config(config_path: Optional[Path] = None) -> dict:
    path = config_path or (REPO_ROOT / "symbiosis_data_paths.yaml")
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def load_metabolite_aliases(path: Optional[Path]) -> Dict[str, str]:
    """Map alternate metabolite names to canonical BacDive-style names."""
    if not path or not Path(path).exists():
        return {}
    df = pd.read_csv(path)
    if df.empty or "alias" not in df.columns or "canonical" not in df.columns:
        return {}
    return {
        str(a).strip().lower(): str(c).strip()
        for a, c in zip(df["alias"], df["canonical"])
        if pd.notna(a) and pd.notna(c)
    }


def normalize_metabolite(name: str, aliases: Dict[str, str]) -> str:
    """Canonicalize a metabolite name to a lowercase key.

    Aliases take precedence; otherwise fall back to a lowercased form so that
    differently-cased spellings (e.g. ``Glucose`` vs ``glucose``) collapse to a
    single canonical metabolite and merge across layers.
    """
    key = str(name).strip()
    return aliases.get(key.lower(), key.lower())


# Display casing for canonical (lowercase) metabolite keys. Carbon sources stay
# lowercase (matching the experimental convention); antiSMASH BGC classes are
# restored to their readable form.
METABOLITE_DISPLAY_OVERRIDES: Dict[str, str] = {
    "nonribosomal peptide": "Nonribosomal peptide",
    "polyketide": "Polyketide",
    "polyketide (type i)": "Polyketide (type I)",
    "polyketide (type ii)": "Polyketide (type II)",
    "polyketide (type iii)": "Polyketide (type III)",
    "polyketide (trans-at)": "Polyketide (trans-AT)",
    "terpene": "Terpene",
    "ripp": "RiPP",
    "ripp (rre)": "RiPP (RRE)",
    "lasso peptide": "Lasso peptide",
    "proteusin (ripp)": "Proteusin (RiPP)",
    "lanthipeptide": "Lanthipeptide",
    "thiopeptide": "Thiopeptide",
    "sactipeptide": "Sactipeptide",
    "siderophore": "Siderophore",
    "metallophore": "Metallophore",
    "ectoine": "Ectoine",
    "beta-lactone": "Beta-lactone",
    "acyl-homoserine-lactone": "Acyl-homoserine-lactone",
    "redox cofactor": "Redox cofactor",
    "butyrolactone": "Butyrolactone",
    "n-acetylglucosamine": "N-acetylglucosamine",
}


def prettify_metabolite(name: str) -> str:
    """Display form for a canonical metabolite key (see overrides above)."""
    key = str(name).strip()
    return METABOLITE_DISPLAY_OVERRIDES.get(key.lower(), key)


def canonical_species_key(species: str, kingdom: str) -> str:
    """Case-insensitive identity for one organism, shared across all layers."""
    return f"{str(species).strip().lower()}|{str(kingdom).strip().lower()}"


def species_display_name(names) -> str:
    """Pick a clean binomial display name from same-organism spelling variants.

    Prefers a variant that already begins with an uppercase genus (e.g.
    ``Aspergillus niger`` over the slug-derived ``aspergillus niger``); if none
    do, capitalizes the first letter. Avoids mangling strain designations like
    ``Streptomyces sp. NPDC059396``.
    """
    variants = []
    for n in names:
        s = str(n).strip()
        if s and s.lower() != "nan":
            variants.append(s)
    if not variants:
        return ""
    proper = [v for v in variants if v[:1].isupper()]
    pool = proper if proper else variants
    best = sorted(set(pool))[0]
    if best[:1].islower():
        best = best[:1].upper() + best[1:]
    return best


DEGRADATION_SUFFIX = "+degradation"


def load_metabolite_bridges(path: Optional[Path]) -> List[Tuple[str, str, float]]:
    """Load hypothetical polymer-to-monomer release rules and score multipliers."""
    if not path or not Path(path).exists():
        return []
    df = pd.read_csv(path)
    if df.empty or "polymer" not in df.columns or "monomer" not in df.columns:
        return []
    out: List[Tuple[str, str, float]] = []
    for _, r in df.iterrows():
        polymer = str(r.get("polymer", "")).strip()
        monomer = str(r.get("monomer", "")).strip()
        if not polymer or not monomer:
            continue
        try:
            factor = float(r.get("release_confidence", 0.7))
        except (TypeError, ValueError):
            factor = 0.7
        factor = min(max(factor, 0.0), 1.0)
        out.append((polymer, monomer, factor))
    return out


def apply_degradation_bridges(
    df: pd.DataFrame,
    bridges: List[Tuple[str, str, float]],
    aliases: Dict[str, str],
    compounds: Optional[CompoundIndex] = None,
) -> pd.DataFrame:
    """Add hypothetical release rows while retaining the source utilization records."""
    if df.empty or not bridges:
        return df

    definitions = []
    for polymer, monomer, factor in bridges:
        source = normalize_metabolite(polymer, aliases)
        target = normalize_metabolite(monomer, aliases)
        chemical_id = ""
        status = "label only"
        if compounds is not None:
            first = compounds.resolve(polymer, alias=source)
            second = compounds.resolve(monomer, alias=target)
            if not first.graph_eligible or not second.graph_eligible:
                continue
            source, target, chemical_id, status = first.label, second.label, second.chebi_id, second.status
        definitions.append((source, target, factor, f"{polymer} → {monomer} (factor {factor:g})", chemical_id, status))
    rules = pd.DataFrame(
        definitions, columns=["metabolite", "_release", "_factor", "_rule", "_chemical_id", "_identity_status"]
    )
    candidates = df[df["activity"].eq("utilization") & df["metabolite"].isin(rules["metabolite"])]
    derived = candidates.merge(rules, on="metabolite")
    if derived.empty:
        return df
    derived["activity"] = "production"
    derived["metabolite"] = derived.pop("_release")
    derived["confidence"] = (derived["confidence"] * derived.pop("_factor")).round(3)
    derived["observed"] = False
    derived["source_layer"] = derived["source_layer"].astype(str) + DEGRADATION_SUFFIX
    derived["bridge_rule"] = derived.pop("_rule")
    derived["chemical_id"] = derived.pop("_chemical_id")
    derived["identity_status"] = derived.pop("_identity_status")
    return pd.concat([df, derived], ignore_index=True)


def _phenotype_chunks(path: Path):
    if path.suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as archive:
            csvs = [name for name in archive.namelist()
                    if name.lower().endswith(".csv") and not name.startswith("__MACOSX/")]
            if not csvs:
                raise ValueError(f"No CSV in zip: {path}")
            with archive.open(csvs[0]) as source, pd.read_csv(source, chunksize=2048) as reader:
                yield from reader
    else:
        with pd.read_csv(path, chunksize=2048) as reader:
            yield from reader


def _metabolite_columns(df: pd.DataFrame) -> List[str]:
    return [c for c in df.columns if c not in METADATA_COLS]


def _entity_key_from_row(row: pd.Series, kingdom: str) -> str:
    if pd.notna(row.get("entity_key")) and str(row["entity_key"]).strip():
        return str(row["entity_key"]).strip()
    if kingdom == "bacteria" and pd.notna(row.get("BacID")):
        sp = str(row.get("species", "") or "")
        return f"{row['BacID']} | {sp}" if sp else str(row["BacID"])
    if pd.notna(row.get("entity_id")):
        sp = str(row.get("species", "") or "")
        return f"{row['entity_id']} | {sp}" if sp else str(row["entity_id"])
    return str(row.get("species", "unknown"))


def _wide_to_long_positive(
    df: pd.DataFrame,
    activity: str,
    kingdom: str,
    source_layer: str,
    aliases: Dict[str, str],
) -> pd.DataFrame:
    """Convert wide matrix to long format, keeping only positive phenotypes."""
    mets = _metabolite_columns(df)
    if not mets:
        return pd.DataFrame(columns=UNIFIED_COLUMNS)

    assays = df[mets]
    if not all(pd.api.types.is_numeric_dtype(dtype) for dtype in assays.dtypes):
        assays = assays.apply(pd.to_numeric, errors="coerce")
    values = assays.to_numpy()
    positions, columns = np.nonzero(values > 0 if activity in {"production", "utilization"} else values == 1)
    column_names = np.asarray(mets, dtype=object)
    observed_rows = df.drop(columns=mets).iloc[positions].reset_index(drop=True)
    if observed_rows.empty:
        return pd.DataFrame(columns=UNIFIED_COLUMNS)
    keys = [_entity_key_from_row(row, kingdom) for _, row in df.drop(columns=mets).iterrows()]
    observed_rows["entity_key"] = np.asarray(keys, dtype=object)[positions]
    observed_rows["species"] = observed_rows["species"].fillna(observed_rows["entity_key"])
    observed_rows["kingdom"] = kingdom
    observed_rows["activity"] = activity
    observed_rows["source_metabolite"] = column_names[columns]
    normalized = np.asarray([normalize_metabolite(met, aliases) for met in mets], dtype=object)
    observed_rows["metabolite"] = normalized[columns]
    observed_rows["confidence"] = 1.0
    observed_rows["observed"] = True
    observed_rows["source_layer"] = source_layer
    observed_rows["evidence"] = "Recorded positive in the source matrix"
    observed_rows["assay_method"] = METHOD_NOT_REPORTED
    if kingdom == "bacteria" and "BacID" in observed_rows:
        records = df["BacID"].map(
            lambda bacid: f"https://bacdive.dsmz.de/strain/{int(bacid)}" if pd.notna(bacid) else ""
        )
        observed_rows["source_record"] = records.to_numpy()[positions]
    return observed_rows.reindex(columns=UNIFIED_COLUMNS)


def _bacteria_positives(path, activity, aliases, aggregation):
    parts = []
    entities = set()
    labels = set()
    for chunk in _phenotype_chunks(path):
        labels.update(_metabolite_columns(chunk))
        if aggregation == "genus":
            chunk = chunk.dropna(subset=["genus"])
        else:
            metadata = chunk.drop(columns=_metabolite_columns(chunk))
            entities.update(_entity_key_from_row(row, "bacteria") for _, row in metadata.iterrows())
        parts.append(_wide_to_long_positive(chunk, activity, "bacteria", "bacteria_experimental", aliases))
    return pd.concat(parts, ignore_index=True), entities, labels


def _bacteria_compound_calls(path, record_path, activity, methods):
    records = pd.read_csv(record_path, usecols=["BacID", "species", "genus"])
    calls = pd.read_csv(path, dtype={"call": "int8"}, keep_default_na=False)
    eligible = calls["call"].eq(1) & calls["identity_status"].ne("ambiguous label")
    if activity == "utilization":
        eligible &= calls["assay_method"].isin(methods)
    retained = calls.loc[eligible].merge(records, on="BacID", how="left", validate="many_to_one", indicator=True)
    if not retained["_merge"].eq("both").all():
        raise ValueError("Phenotype references an unknown BacDive record")
    retained["entity_key"] = retained["BacID"].astype(str) + " | " + retained["species"].fillna("")
    retained["source_record"] = "https://bacdive.dsmz.de/strain/" + retained["BacID"].astype(str)
    if activity == "production":
        retained["assay_method"] = METHOD_NOT_REPORTED
    retained["activity"] = activity
    retained["kingdom"] = "bacteria"
    retained["source_layer"] = "bacteria_experimental"
    retained["evidence"] = "Recorded positive" if activity == "production" else "Recorded positive within the reported BacDive assay method"
    retained["confidence"] = 1.0
    retained["observed"] = True
    entities = set(records["BacID"].astype(str) + " | " + records["species"].fillna(""))
    return retained.reindex(columns=UNIFIED_COLUMNS), entities, set(calls["metabolite"])


def load_bacteria_experimental(
    config: dict,
    aliases: Dict[str, str],
    *,
    max_entities: int = 500,
    aggregation: str = "species",
    utilization_methods: Tuple[str, ...] = GRAPH_DEFAULT_METHODS,
) -> Tuple[pd.DataFrame, LayerStatus]:
    label = LAYER_LABELS["bacteria_experimental"]
    paths = (config.get("bacteria_experimental") or {})
    production_calls = paths.get("production_compounds")
    prod_path = REPO_ROOT / (production_calls or paths.get("production", ""))
    method_path = paths.get("utilization_methods")
    util_path = REPO_ROOT / (method_path or paths.get("utilization", ""))
    if not prod_path.is_file() or not util_path.is_file():
        return pd.DataFrame(columns=UNIFIED_COLUMNS), LayerStatus(
            "bacteria_experimental",
            label,
            False,
            None,
            0,
            "BacDive production or utilization data files not found",
        )
    try:
        if production_calls:
            production, prod_entities, prod_labels = _bacteria_compound_calls(
                prod_path, REPO_ROOT / paths["records"], "production", ()
            )
        else:
            production, prod_entities, prod_labels = _bacteria_positives(
                prod_path, "production", aliases, aggregation
            )
        if method_path:
            utilization, util_entities, util_labels = _bacteria_compound_calls(
                util_path, REPO_ROOT / paths["records"], "utilization", utilization_methods
            )
        else:
            utilization, util_entities, util_labels = _bacteria_positives(
                util_path, "utilization", aliases, aggregation
            )
        out = pd.concat([production, utilization], ignore_index=True)
        if aggregation == "genus":
            out = out.dropna(subset=["genus"]).copy()
            out["species"] = out["genus"]
        else:
            common = sorted(prod_entities & util_entities)
            shared_labels = prod_labels & util_labels
            breadth = (
                out.loc[out["metabolite"].isin(shared_labels) if production_calls and method_path else out["source_metabolite"].isin(shared_labels)]
                .drop_duplicates(["entity_key", "activity", "metabolite"])
                .groupby("entity_key").size().reindex(common, fill_value=0)
            )
            keep = breadth.sort_values(ascending=False, kind="stable").head(max_entities).index
            out = out[out["entity_key"].isin(keep)]
        return out, LayerStatus(
            "bacteria_experimental",
            label,
            True,
            prod_path,
            len(out),
            f"Loaded {len(out):,} positive phenotype rows ({aggregation} level)",
        )
    except Exception as exc:
        return pd.DataFrame(columns=UNIFIED_COLUMNS), LayerStatus(
            "bacteria_experimental",
            label,
            False,
            prod_path,
            0,
            str(exc),
        )


def _evidence_value(row, column):
    value = row.get(column)
    return str(value) if pd.notna(value) else ""


def load_long_phenotype_file(
    path: Path,
    *,
    kingdom: str,
    source_layer: str,
    aliases: Dict[str, str],
    default_activity: Optional[str] = None,
) -> pd.DataFrame:
    df = pd.read_csv(path)
    if df.empty:
        return pd.DataFrame(columns=UNIFIED_COLUMNS)

    rows: List[dict] = []
    for _, r in df.iterrows():
        activity = str(r.get("activity", default_activity or "")).strip()
        if not activity:
            continue
        met = normalize_metabolite(str(r.get("metabolite", "")), aliases)
        if not met:
            continue
        conf = float(r.get("confidence", 1.0))
        if conf <= 0:
            continue
        observed = str(r.get("observed", conf >= 1.0)).strip().lower() in {"true", "1", "yes"}
        kingdom_val = str(r.get("kingdom", kingdom))
        species = str(r.get("species", "") or "")
        genus = str(r.get("genus", "") or "")
        entity_key = str(r.get("entity_key", "") or "")
        if not entity_key:
            if kingdom_val == "bacteria" and pd.notna(r.get("BacID")):
                entity_key = f"{r['BacID']} | {species}" if species else str(r["BacID"])
            elif pd.notna(r.get("entity_id")):
                entity_key = f"{r['entity_id']} | {species}" if species else str(r["entity_id"])
            else:
                entity_key = f"{species} | {source_layer}" if species else source_layer
        rows.append(
            {
                "entity_key": entity_key,
                "kingdom": kingdom_val,
                "species": species or entity_key,
                "genus": genus,
                "activity": activity,
                "metabolite": met,
                "confidence": conf,
                "observed": observed,
                "source_layer": source_layer,
                "source_metabolite": _evidence_value(r, "metabolite"),
                "evidence": _evidence_value(r, "evidence") or _evidence_value(r, "source") or source_layer,
                "source_record": _evidence_value(r, "entity_id") or entity_key,
                "genome_accession": _evidence_value(r, "genome_accession"),
                "assay_method": _evidence_value(r, "assay_method") or (
                    "Carbon-source growth screen (FUNG-GROWTH)" if source_layer == "fungi_experimental"
                    else METHOD_NOT_REPORTED if observed else "Genome prediction"
                ),
            }
        )
    return pd.DataFrame(rows, columns=UNIFIED_COLUMNS)


def load_bacteria_predicted(
    config: dict, aliases: Dict[str, str]
) -> Tuple[pd.DataFrame, LayerStatus]:
    label = LAYER_LABELS["bacteria_predicted"]
    rel = config.get("bacteria_predicted", "")
    path = REPO_ROOT / rel if rel else None
    if not path or not path.exists():
        return pd.DataFrame(columns=UNIFIED_COLUMNS), LayerStatus(
            "bacteria_predicted",
            label,
            False,
            path,
            0,
            "phenotype_confidence.csv not found",
        )
    try:
        raw = pd.read_csv(path)
        if not {"BacID", "genome_accession", "call_status"} <= set(raw.columns):
            raise ValueError("Regenerate the legacy genome confidence file with strain and assembly provenance")
        rows: List[dict] = []
        for _, r in raw.iterrows():
            conf = float(r.get("confidence", 0))
            if not np.isfinite(conf) or conf <= 0:
                continue
            activity = str(r.get("activity", ""))
            if activity not in ("production", "utilization"):
                continue
            sp = str(r.get("species", ""))
            rows.append(
                {
                    "entity_key": f"{r['BacID']} | {sp} | {_evidence_value(r, 'genome_accession')}",
                    "kingdom": "bacteria",
                    "species": sp,
                    "genus": sp.split()[0] if sp else "",
                    "activity": activity,
                    "metabolite": normalize_metabolite(str(r["metabolite"]), aliases),
                    "confidence": conf,
                    "observed": str(r.get("observed", False)).strip().lower() in {"true", "1", "yes"},
                    "source_layer": "bacteria_predicted",
                    "source_metabolite": _evidence_value(r, "metabolite"),
                    "evidence": _evidence_value(r, "evidence") or "Genome follow-up",
                    "source_record": _evidence_value(r, "BacID"),
                    "genome_accession": _evidence_value(r, "genome_accession"),
                    "assay_method": _evidence_value(r, "assay_method") or "Not supplied by genome follow-up",
                }
            )
        out = pd.DataFrame(rows, columns=UNIFIED_COLUMNS)
        return out, LayerStatus(
            "bacteria_predicted",
            label,
            True,
            path,
            len(out),
            f"Loaded {len(out):,} predicted phenotype rows",
        )
    except Exception as exc:
        return pd.DataFrame(columns=UNIFIED_COLUMNS), LayerStatus(
            "bacteria_predicted", label, False, path, 0, str(exc)
        )


def load_fungi_experimental(
    config: dict, aliases: Dict[str, str]
) -> Tuple[pd.DataFrame, LayerStatus]:
    label = LAYER_LABELS["fungi_experimental"]
    rel = config.get("fungi_experimental", "")
    path = REPO_ROOT / rel if rel else None
    if not path or not path.exists():
        return pd.DataFrame(columns=UNIFIED_COLUMNS), LayerStatus(
            "fungi_experimental",
            label,
            False,
            path,
            0,
            "FUNG-GROWTH data not found — see fungi_investigation/README.md",
        )
    try:
        if path.suffix.lower() == ".csv" and "wide" in path.name:
            df = pd.read_csv(path)
            out = _wide_to_long_positive(
                df, "utilization", "fungi", "fungi_experimental", aliases
            )
        else:
            out = load_long_phenotype_file(
                path, kingdom="fungi", source_layer="fungi_experimental", aliases=aliases
            )
        return out, LayerStatus(
            "fungi_experimental",
            label,
            True,
            path,
            len(out),
            f"Loaded {len(out):,} experimental fungi phenotype rows",
        )
    except Exception as exc:
        return pd.DataFrame(columns=UNIFIED_COLUMNS), LayerStatus(
            "fungi_experimental", label, False, path, 0, str(exc)
        )


def load_fungi_predicted(
    config: dict, aliases: Dict[str, str]
) -> Tuple[pd.DataFrame, List[LayerStatus]]:
    statuses: List[LayerStatus] = []
    parts: List[pd.DataFrame] = []

    for key, activity in (
        ("fungi_predicted_production", "production"),
        ("fungi_predicted_utilization", "utilization"),
    ):
        rel = config.get(key, "")
        path = REPO_ROOT / rel if rel else None
        label = f"{LAYER_LABELS['fungi_predicted']} ({activity})"
        if not path or not path.exists():
            statuses.append(
                LayerStatus(
                    f"fungi_predicted_{activity}",
                    label,
                    False,
                    path,
                    0,
                    f"{path.name if path else key} not found",
                )
            )
            continue
        try:
            chunk = load_long_phenotype_file(
                path,
                kingdom="fungi",
                source_layer="fungi_predicted",
                aliases=aliases,
                default_activity=activity,
            )
            chunk["activity"] = activity
            n_spp = int(chunk["species"].nunique()) if not chunk.empty else 0
            parts.append(chunk)
            statuses.append(
                LayerStatus(
                    f"fungi_predicted_{activity}",
                    label,
                    True,
                    path,
                    len(chunk),
                    f"{len(chunk):,} rows · {n_spp} species from {path.name}",
                )
            )
        except Exception as exc:
            statuses.append(
                LayerStatus(
                    f"fungi_predicted_{activity}", label, False, path, 0, str(exc)
                )
            )

    if not parts:
        return pd.DataFrame(columns=UNIFIED_COLUMNS), statuses
    return pd.concat(parts, ignore_index=True), statuses


def _resolve_external_compounds(frame, compounds):
    """Resolve rows without a release identity, including fungal and prediction inputs."""
    needs_identity = frame["identity_status"].isna()
    pending = frame.loc[needs_identity].copy()
    pending[["chemical_id", "identity_status"]] = pending[["chemical_id", "identity_status"]].astype("object")
    for (source, alias), group in pending.groupby(["source_metabolite", "metabolite"], dropna=False):
        original = source if pd.notna(source) else alias
        identity = compounds.resolve(original, alias=alias)
        pending.loc[group.index, ["metabolite", "chemical_id", "identity_status"]] = (
            identity.label, identity.chebi_id, identity.status
        )
    classes = pending["activity"].eq("production") & ~pending["observed"].astype(bool)
    pending.loc[classes, "metabolite"] = pending.loc[classes, "source_metabolite"].str.strip().str.lower() + " [BGC class]"
    pending.loc[classes, "chemical_id"] = ""
    pending.loc[classes, "identity_status"] = "predicted class"
    pending["source_chemical_id"] = ""
    return pd.concat([frame.loc[~needs_identity], pending.loc[pending["identity_status"].ne("ambiguous label")]],
                     ignore_index=True)


def load_layers(
    selected_layers: Set[str],
    *,
    config_path: Optional[Path] = None,
    max_entities: int = 500,
    aggregation: str = "species",
    confidence_threshold: float = 0.5,
    include_degradation: bool = False,
    utilization_methods: Tuple[str, ...] = GRAPH_DEFAULT_METHODS,
) -> Tuple[pd.DataFrame, List[LayerStatus]]:
    config = load_paths_config(config_path)
    alias_path = config.get("metabolite_aliases")
    aliases = load_metabolite_aliases(REPO_ROOT / alias_path if alias_path else None)

    frames: List[pd.DataFrame] = []
    statuses: List[LayerStatus] = []

    if "bacteria_experimental" in selected_layers:
        df, st = load_bacteria_experimental(
            config, aliases, max_entities=max_entities, aggregation=aggregation,
            utilization_methods=utilization_methods,
        )
        statuses.append(st)
        if st.available and not df.empty:
            frames.append(df)

    if "bacteria_predicted" in selected_layers:
        df, st = load_bacteria_predicted(config, aliases)
        statuses.append(st)
        if st.available and not df.empty:
            frames.append(df)

    if "fungi_experimental" in selected_layers:
        df, st = load_fungi_experimental(config, aliases)
        statuses.append(st)
        if st.available and not df.empty:
            frames.append(df)

    if "fungi_predicted" in selected_layers:
        df, sts = load_fungi_predicted(config, aliases)
        statuses.extend(sts)
        if not df.empty:
            frames.append(df)

    if not frames:
        return pd.DataFrame(columns=UNIFIED_COLUMNS), statuses

    merged = pd.concat(frames, ignore_index=True)
    catalog = config.get("compound_catalog")
    compounds = CompoundIndex(pd.read_csv(REPO_ROOT / catalog, keep_default_na=False)) if catalog else None
    if compounds is not None:
        merged = _resolve_external_compounds(merged, compounds)

    if include_degradation:
        bridge_rel = config.get("metabolite_bridges")
        bridges = load_metabolite_bridges(REPO_ROOT / bridge_rel if bridge_rel else None)
        merged = apply_degradation_bridges(merged, bridges, aliases, compounds)

    merged = merged[merged["confidence"] >= confidence_threshold].copy()
    merged = merged.drop_duplicates()
    for column in ("species", "genus", "kingdom", "activity", "metabolite", "entity_key",
                   "source_metabolite", "source_record", "source_layer", "evidence", "bridge_rule", "assay_method", "chemical_id", "source_chemical_id", "identity_status"):
        merged[column] = merged[column].astype("category")
    return merged, statuses


def list_metabolites(df: pd.DataFrame, query: str = "") -> List[str]:
    mets = sorted({prettify_metabolite(m) for m in df["metabolite"].dropna().unique()})
    if not query:
        return mets
    q = query.strip().lower()
    return [m for m in mets if q in m.lower()]


def list_species(df: pd.DataFrame, query: str = "") -> List[str]:
    """One entry per organism (canonical species × kingdom), not per entity_key.

    Collapses the layer/accession/casing duplicates that ``entity_key`` would
    otherwise produce, matching the species-level granularity of the synergy math.
    """
    if df.empty:
        return []
    work = df[["species", "kingdom"]].copy()
    work["species"] = work["species"].astype(str)
    work["kingdom"] = work["kingdom"].astype(str)
    work["_sk"] = (
        work["species"].str.strip().str.lower()
        + "|"
        + work["kingdom"].str.strip().str.lower()
    )
    items = set()
    for _, grp in work.groupby("_sk"):
        display = species_display_name(grp["species"])
        if display:
            items.add(f"{display} ({grp['kingdom'].iloc[0]})")
    result = sorted(items)
    if not query:
        return result
    q = query.strip().lower()
    return [s for s in result if q in s.lower()]
