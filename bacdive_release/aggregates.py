"""Derive independent activity matrices and genus summaries from assay rows."""

import io
import json
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd

from bacdive_release.observations import RECORD_COLUMNS
from utils.compound_identity import COMPOUND_CATALOG, PRODUCTION_CALLS, CompoundIndex, build_compound_catalog, resolve_assays
from utils.utilization import METHOD_NOT_REPORTED, UTILIZATION_CALLS, UTILIZATION_SUMMARY

ACTIVITIES = {"production": "prod", "utilization": "util", "resistance": "res", "sensitivity": "sen"}
CALLS = {"positive": 1, "negative": 2, "ambiguous": 4}
MATRIX_CODES = np.array([0, 1, -1, -2, -3, 1, -1, -2], dtype=np.int8)


def summarize_calls(observations):
    clean = observations.dropna(subset=["metabolite"]).copy()
    reserved = set(clean["metabolite"]) & {*RECORD_COLUMNS, "species_count"}
    if reserved:
        raise ValueError(f"Metabolites collide with reserved column names: {sorted(reserved)}")
    clean["flag"] = clean["outcome"].map(CALLS).astype("int8")
    flags = clean.groupby(["BacID", "metabolite"])["flag"].agg(np.bitwise_or.reduce)
    return pd.Series(MATRIX_CODES[flags.to_numpy()], index=flags.index)


def utilization_calls(observations):
    """Resolve repeated outcomes within each strain, compound and reported method."""
    def reported_method(value):
        method = json.loads(value).get("kind of utilization tested")
        return " ".join(str(method or "").lower().split()) or METHOD_NOT_REPORTED

    rows = observations.reindex(columns=[
        "BacID", "metabolite", "outcome", "chemical_id", "identity_status", "source_metabolite", "source_chemical_id",
    ]).copy()
    rows["source_metabolite"] = rows["source_metabolite"].fillna(rows["metabolite"])
    rows["chemical_id"] = rows["chemical_id"].fillna("")
    rows["identity_status"] = rows["identity_status"].fillna("label only")
    rows["source_chemical_id"] = rows["source_chemical_id"].fillna("")
    rows["assay_method"] = observations["assay"].map(reported_method)
    return identified_calls(rows, method=True)


def identified_calls(rows, *, method=False):
    keys = ["BacID", *(["assay_method"] if method else []), "metabolite", "chemical_id", "identity_status"]
    outcomes = pd.get_dummies(rows["outcome"]).reindex(columns=CALLS, fill_value=False)
    grouped = outcomes.join(rows[keys]).groupby(keys)[list(CALLS)].max()
    flags = grouped.to_numpy(dtype=np.int8) @ np.array(list(CALLS.values()), dtype=np.int8)
    def joined(column):
        return (
            rows.loc[rows[column].ne(""), [*keys, column]].drop_duplicates().sort_values(column)
            .groupby(keys)[column].agg(" | ".join)
        )

    output = grouped.assign(call=MATRIX_CODES[flags])
    for column in ("source_metabolite", "source_chemical_id"):
        output[column] = joined(column).reindex(output.index, fill_value="")
    return output[["call", "source_metabolite", "source_chemical_id"]].reset_index()



def write_compressed_csv(frame, path):
    import gzip

    with path.open("wb") as destination:
        with gzip.GzipFile(filename="", mode="wb", fileobj=destination, mtime=0) as archive:
            with io.TextIOWrapper(archive, encoding="utf-8", newline="") as output:
                frame.to_csv(output, index=False, lineterminator="\n")


def generate_utilization_by_method(assays, records, statuses, output):
    calls = utilization_calls(assays)
    write_compressed_csv(calls, output / UTILIZATION_CALLS)

    outcome_columns = {1: "positive", -1: "negative", -2: "conflicting", -3: "ambiguous_only"}
    support = calls.join(records[["genus"]], on="BacID")
    support["type_strain"] = support["BacID"].map(statuses)
    keys = ["assay_method", "genus", "type_strain", "metabolite", "chemical_id", "identity_status"]
    summary = (
        support.groupby([*keys, "call"], dropna=False)
        .size().unstack(fill_value=0).reindex(columns=outcome_columns, fill_value=0)
        .rename(columns=outcome_columns).reset_index()
    )
    summary["determinate"] = summary["positive"] + summary["negative"]
    summary["recorded"] = summary[["determinate", "conflicting", "ambiguous_only"]].sum(axis=1)
    write_compressed_csv(summary, output / UTILIZATION_SUMMARY)

    totals = (
        calls.groupby(["assay_method", "call"]).size().unstack(fill_value=0)
        .reindex(columns=outcome_columns, fill_value=0).rename(columns=outcome_columns)
    )
    return totals.to_dict(orient="index")


def write_matrix(frame, path):
    # The fixed member metadata makes identical builds byte-for-byte reproducible.
    from zipfile import ZipInfo

    member = ZipInfo(path.stem)
    member.compress_type = ZIP_DEFLATED
    with ZipFile(path, "w") as archive, archive.open(member, "w") as entry:
        with io.TextIOWrapper(entry, encoding="utf-8", newline="") as output:
            frame.to_csv(output, index=False, lineterminator="\n")


def generate_aggregates(normalized, output):
    records = pd.read_csv(normalized / "records.csv", dtype={"type_strain": "string"})
    records = records.set_index("BacID", verify_integrity=True).sort_index()
    assays = pd.read_csv(
        normalized / "observations.csv",
        usecols=["BacID", "activity", "metabolite", "outcome", "assay", "chebi_id"],
        dtype={"chebi_id": str},
        keep_default_na=False,
        na_values={"metabolite": [""]},
    )
    if not assays["BacID"].isin(records.index).all():
        raise ValueError("An assay references an unknown BacDive ID")
    species_data = output / "species_data"
    genus_data = output / "data_files"
    species_data.mkdir(parents=True, exist_ok=True)
    genus_data.mkdir(parents=True, exist_ok=True)

    labels = set()
    activity_totals = {}
    for activity, suffix in ACTIVITIES.items():
        calls = summarize_calls(assays.loc[assays["activity"] == activity])
        matrix = (
            calls.unstack(fill_value=0)
            .reindex(records.index, fill_value=0)
            .astype("int8")
        )
        labels.update(matrix.columns)
        write_matrix(records.join(matrix).reset_index(), species_data / f"step3_met_{suffix}_exploded.csv.zip")
        values = matrix.to_numpy()
        activity_totals[activity] = {
            "metabolite_labels": len(matrix.columns),
            "tested_record_label_pairs": int(np.count_nonzero(values)),
            "positive": int(np.count_nonzero(values == 1)),
            "negative": int(np.count_nonzero(values == -1)),
            "conflicting": int(np.count_nonzero(values == -2)),
            "ambiguous_only": int(np.count_nonzero(values == -3)),
        }

        for status, legacy_suffix in [("yes", "strain"), ("no", "isolate"), ("unknown", "unknown")]:
            type_status = records["type_strain"].str.strip().str.lower()
            mask = ~type_status.isin(["yes", "no"]) if status == "unknown" else type_status.eq(status).fillna(False)
            subset = records.loc[mask].dropna(subset=["genus"])
            species_count = subset.groupby("genus")["species"].nunique().rename("species_count")
            for call, label in [(1, "positively"), (-1, "negatively")]:
                counts = matrix.loc[subset.index].eq(call).groupby(subset["genus"]).sum()
                result = counts.join(species_count).reset_index()
                result.to_csv(
                    genus_data / f"step4_{label}_tested_by_genera_{suffix}_{legacy_suffix}.csv",
                    index=False,
                    lineterminator="\n",
                )

    (genus_data / "step3_overall_unique_mets.txt").write_text(
        "".join(f"{label}\n" for label in sorted(labels)), encoding="utf-8"
    )
    statuses = records["type_strain"].str.strip().str.lower()
    statuses = statuses.where(statuses.isin(["yes", "no"]), "unknown")
    labeled = assays.dropna(subset=["metabolite"])
    catalog = build_compound_catalog(labeled)
    catalog.to_csv(output / COMPOUND_CATALOG, index=False, lineterminator="\n")
    compounds = CompoundIndex(catalog)
    utilization_methods = generate_utilization_by_method(
        resolve_assays(labeled.loc[labeled["activity"].eq("utilization")], compounds),
        records, statuses, output,
    )
    production = identified_calls(resolve_assays(labeled.loc[labeled["activity"].eq("production")], compounds))
    write_compressed_csv(production, output / PRODUCTION_CALLS)
    return {
        "records": len(records),
        "distinct_species_labels": records["species"].nunique(),
        "distinct_genus_labels": records["genus"].nunique(),
        "distinct_metabolite_labels": len(labels),
        "type_strain_groups": {
            str(status): {"records": len(group), "species_labels": group["species"].nunique()}
            for status, group in records.groupby(statuses)
        },
        "activities": activity_totals,
        "utilization_methods": utilization_methods,
        "compound_identity_labels": catalog["identity_status"].value_counts().to_dict(),
    }
