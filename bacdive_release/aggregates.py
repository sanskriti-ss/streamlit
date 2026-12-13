"""Derive independent activity matrices and genus summaries from assay rows."""

import io
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd

from bacdive_release.observations import RECORD_COLUMNS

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
        usecols=["BacID", "activity", "metabolite", "outcome"],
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
    }
