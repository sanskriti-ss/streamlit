"""Normalize the historical BacDive CSV export without collapsing assays."""

import ast
import csv
import json
from collections import Counter

FIELDS = {
    "metabolite production": {"production": "production"},
    "metabolite utilization": {"utilization": "utilization activity"},
    "antibiotic resistance": {
        "resistance": "is resistant",
        "sensitivity": "is sensitive",
    },
}
RECORD_COLUMNS = ("BacID", "species", "genus", "order", "type_strain")
OBSERVATION_COLUMNS = (
    *RECORD_COLUMNS, "activity", "metabolite", "chebi_id", "outcome",
    "raw_outcome", "reference_id", "reference", "section", "assay_index", "assay",
)


def requested_ids(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for line in handle:
            if line.strip().startswith(("ID,", '"ID",')):
                break
        else:
            raise ValueError("Selection CSV has no ID header")
        ids = [int(row[0]) for row in csv.reader(handle) if row and row[0].strip()]
    if not ids or min(ids) <= 0:
        raise ValueError("Selection CSV must contain positive BacDive IDs")
    return set(ids), len(ids)


def entries(value):
    if isinstance(value, dict):
        return [value]
    if isinstance(value, list) and all(isinstance(row, dict) for row in value):
        return value
    raise ValueError(f"Expected an object or list of objects, got {type(value).__name__}")


def section(row, name):
    return ast.literal_eval(row[name]) if row[name] else {}


def outcome(value):
    normalized = str(value).strip().lower()
    if normalized in {"yes", "+", "positive", "true"}:
        return "positive"
    if normalized in {"no", "-", "negative", "false"}:
        return "negative"
    return "ambiguous"


def observations(physiology, references, record):
    reference_lookup = {str(ref.get("@id")): ref for ref in references}
    for section_name, activities in FIELDS.items():
        for index, assay in enumerate(entries(physiology.get(section_name, []))):
            ref_id = str(assay.get("@ref", ""))
            calls = [(activity, field) for activity, field in activities.items() if field in assay]
            if "is intermediate" in assay:
                calls.append(("intermediate", "is intermediate"))
            if not calls:
                calls = list(activities.items()) if len(activities) == 1 else [("antibiotic", "")]
            for activity, field in calls:
                yield {
                    **record,
                    "activity": activity,
                    "metabolite": str(assay.get("metabolite") or "").strip(),
                    "chebi_id": assay.get("Chebi-ID") or assay.get("ChEBI") or "",
                    "outcome": outcome(assay.get(field)),
                    "raw_outcome": assay.get(field),
                    "reference_id": ref_id,
                    "reference": json.dumps(reference_lookup.get(ref_id), sort_keys=True),
                    "section": section_name,
                    "assay_index": index,
                    "assay": json.dumps(assay, sort_keys=True),
                }


def normalize(raw_path, selection_path, output):
    requested, requested_rows = requested_ids(selection_path)
    csv.field_size_limit(100 * 1024 * 1024)
    output.mkdir(parents=True, exist_ok=True)
    seen = set()
    counts = Counter()
    with (
        raw_path.open(encoding="utf-8-sig", newline="") as source,
        (output / "records.csv").open("w", encoding="utf-8", newline="") as strains,
        (output / "observations.csv").open("w", encoding="utf-8", newline="") as assays,
    ):
        records_writer = csv.DictWriter(strains, RECORD_COLUMNS)
        assays_writer = csv.DictWriter(assays, OBSERVATION_COLUMNS)
        records_writer.writeheader()
        assays_writer.writeheader()
        for line, row in enumerate(csv.DictReader(source), 2):
            try:
                general = entries(section(row, "General"))[0]
                bacid = int(general["BacDive-ID"])
                if bacid in seen:
                    raise ValueError(f"Duplicate BacDive ID {bacid}")
                seen.add(bacid)
                taxonomy = entries(section(row, "Name and taxonomic classification"))[0]
                record = {
                    "BacID": bacid,
                    **{
                        column: taxonomy.get(column.replace("_", " "), "")
                        for column in RECORD_COLUMNS[1:]
                    },
                }
                records_writer.writerow(record)
                physiology = section(row, "Physiology and metabolism")
                references = entries(section(row, "Reference"))
                for assay in observations(physiology, references, record):
                    assays_writer.writerow(assay)
                    counts[assay["activity"], assay["outcome"]] += 1
                    counts["missing_metabolite", "all"] += not assay["metabolite"]
            except (KeyError, IndexError, ValueError, TypeError, SyntaxError, AttributeError) as error:
                raise ValueError(f"Invalid raw BacDive record at CSV line {line}: {error}") from error

    if requested != seen:
        missing = sorted(requested - seen)
        extra = sorted(seen - requested)
        raise ValueError(
            f"Selection mismatch: {len(missing)} missing (first: {missing[:10]}), "
            f"{len(extra)} unexpected (first: {extra[:10]})"
        )
    return {
        "selection_rows": requested_rows,
        "requested_ids": len(requested),
        "returned_ids": len(seen),
        "orphan_observations": 0,
        "observation_counts": {
            f"{activity}/{status}": count
            for (activity, status), count in sorted(counts.items())
        },
    }
