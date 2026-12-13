"""Derive independent activity matrices and genus summaries from assay rows."""

import io
import json
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd

from bacdive_release.observations import RECORD_COLUMNS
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
    """Resolve repeated outcomes within each strain, source label and reported method."""
    def reported_method(value):
        method = json.loads(value).get("kind of utilization tested")
        return " ".join(str(method or "").lower().split()) or METHOD_NOT_REPORTED

    rows = observations[["BacID", "metabolite", "outcome"]].copy()
    rows["assay_method"] = observations["assay"].map(reported_method)
    outcomes = pd.get_dummies(rows.pop("outcome")).reindex(columns=CALLS, fill_value=False)
    outcomes = outcomes.join(rows)
    keys = ["BacID", "assay_method", "metabolite"]
    grouped = outcomes.groupby(keys)[list(CALLS)].max()
    flags = grouped.to_numpy(dtype=np.int8) @ np.array(list(CALLS.values()), dtype=np.int8)
    return grouped.reset_index()[keys].assign(call=MATRIX_CODES[flags])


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
    keys = ["assay_method", "genus", "type_strain", "metabolite"]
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
        usecols=["BacID", "activity", "metabolite", "outcome", "assay"],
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
    utilization_methods = generate_utilization_by_method(
        assays.loc[assays["activity"].eq("utilization")].dropna(subset=["metabolite"]),
        records, statuses, output,
    )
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
    }
