"""Per-method coverage summaries for recorded BacDive utilization calls."""

import pandas as pd
import streamlit as st

from utils.compound_identity import COMPOUND_CATALOG
from utils.data_release import ROOT, load_manifest, release_filename
from utils.utilization import UTILIZATION_SUMMARY


@st.cache_data(max_entries=2)
def load_summary(release):
    return pd.read_csv(ROOT / UTILIZATION_SUMMARY)


def genus_tables_for_method(data_frames, summary, method):
    """Adapt one method to the existing genus-table consumers."""
    selected = summary.loc[summary["assay_method"].eq(method)]
    metabolites = sorted(selected["metabolite"].unique())
    updated = data_frames.copy()
    for status, suffix in [("yes", "strain"), ("no", "isolate"), ("unknown", "unknown")]:
        rows = selected.loc[selected["type_strain"].eq(status)].dropna(subset=["genus"])
        population = data_frames[f"step4_positively_tested_by_genera_util_{suffix}.csv"]
        population = population.set_index("genus")[["species_count"]]
        for call, key in [("positive", "positively"), ("negative", "negatively")]:
            counts = rows.pivot(index="genus", columns="metabolite", values=call)
            counts = counts.reindex(index=population.index, columns=metabolites).fillna(0).astype(int)
            updated[f"step4_{key}_tested_by_genera_util_{suffix}.csv"] = population.join(counts).reset_index()
    return updated


def display():
    release = load_manifest()
    summary = load_summary(release.get("release", ""))
    methods = sorted(summary["assay_method"].unique())
    method = st.selectbox("Utilization assay method", methods, index=methods.index("carbon source") if "carbon source" in methods else 0)
    view = summary.loc[summary["assay_method"].eq(method)]
    strain_status = st.selectbox("Type-strain status", ["All records", "Type strain", "Non-type strain", "Unknown"])
    if strain_status != "All records":
        status = {"Type strain": "yes", "Non-type strain": "no", "Unknown": "unknown"}[strain_status]
        view = view.loc[view["type_strain"].eq(status)]

    counts = ["positive", "negative", "conflicting", "ambiguous_only", "determinate", "recorded"]
    if strain_status == "All records":
        # A BacDive record belongs to exactly one type-strain group.
        view = view.groupby(["assay_method", "genus", "metabolite", "chemical_id", "identity_status"], dropna=False)[counts].sum().reset_index()
    genus = st.selectbox("Genus", ["All genera", *sorted(view["genus"].dropna().unique())])
    if genus != "All genera":
        view = view.loc[view["genus"].eq(genus)]
    query = st.text_input("Filter metabolite labels").strip()
    if query:
        view = view.loc[view["metabolite"].str.contains(query, case=False, regex=False)]
    view = view.sort_values(["recorded", "genus", "metabolite"], ascending=[False, True, True]).copy()
    view["positive_fraction"] = view["positive"].div(view["determinate"].where(view["determinate"].gt(0)))
    catalog = ROOT / COMPOUND_CATALOG
    if catalog.is_file():
        st.caption(
            "Rows with ChEBI identities group supported spellings. Labels linked to conflicting IDs are "
            "flagged for review and excluded from automatic Symbiosis links."
        )
        st.download_button(
            "Download compound identity review", catalog.read_bytes(),
            file_name=release_filename("bacdive-compound-identities.csv"), mime="text/csv",
        )
    st.caption(
        "Each row counts BacDive strain records for one reported method. Positive fraction uses determinate "
        "positive and negative calls for the same genus and metabolite. Conflicting and ambiguous calls are shown separately."
    )
    st.dataframe(
        view.head(1000), hide_index=True,
        column_config={"positive_fraction": st.column_config.NumberColumn("Positive fraction", format="percent")},
    )
    if len(view) > 1000:
        st.caption(f"Showing 1,000 of {len(view):,} rows. The download includes every matching row.")
    st.download_button(
        "Download utilization summary", view.to_csv(index=False),
        file_name=release_filename("utilization-by-assay-method.csv"), mime="text/csv",
    )
