import streamlit as st
from utils.data_release import load_manifest
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from io import BytesIO
import sys
from pathlib import Path

# Add parent directory to path to import utils
sys.path.append(str(Path(__file__).parent.parent))
from utils.tooltip_title import display_title_with_tooltip

def summary_bargraphs(data_frames):
    display_title_with_tooltip(
        "Metabolite Counts Bar Graph",
        sample_image_filename="bythenumbers_metcount.png",
        description_text=(
            "Get the 15 genera that have the greatest number of unique metabolite data available for production, "
            "utilization, resistance, and sensitivity for your specific selections (you can also tick the checkbox "
            "to override the defaults, and choose your own genera you want to plot)."
        )
    )
    
    # Widget commands (outside cached functions)
    test_type = st.radio("Choose Test Type:", ["Negatively Tested", "Positively Tested"], index=1)
    strain_option = st.radio("Type-strain status", ["Non-type strain", "Type strain", "Unknown"], index=0)
    sort_category = st.selectbox(
        "Select category to sort top 15 by:",
        ["Production", "Utilization", "Resistance", "Sensitivity"],
        index=0
    )
    
    # Override option: let user choose specific genera instead of auto top 15.
    override = st.checkbox("Override Top 15 Selection (choose specific genera)")
    
    # Compute the combined DataFrame to extract available genera.
    combined = _compute_combined_df(data_frames, test_type, strain_option)
    available_genera = sorted(list(combined.index))
    
    override_genera = None
    if override:
        override_genera = st.multiselect(
            "Select up to fifteen genera to plot:",
            options=available_genera,
            default=[]
        )
        if len(override_genera) > 15:
            st.warning("Please select no more than fifteen genera. Only the first 15 will be used.")
            override_genera = override_genera[:15]
    
    # Call the cached computation/plotting function with the widget selections as parameters.
    fig = _compute_summary_bargraphs(data_frames, test_type, strain_option, sort_category, override_genera)
    st.pyplot(fig)

@st.cache_data
def _compute_combined_df(data_frames, test_type, strain_option):
    # Process widget input values
    test_type_short = "negatively" if test_type == "Negatively Tested" else "positively"
    strain_short = {"Non-type strain": "isolate", "Type strain": "strain", "Unknown": "unknown"}[strain_option]
    
    # Mapping for the four categories
    category_mapping = {
        "Production": "prod",
        "Utilization": "util",
        "Resistance": "res",
        "Sensitivity": "sen"
    }
    
    category_counts = {}
    all_genera = set()
    
    for cat, cat_short in category_mapping.items():
        file_key = f"step4_{test_type_short}_tested_by_genera_{cat_short}_{strain_short}.csv"
        if file_key in data_frames:
            df = data_frames[file_key].copy()
            # Exclude the non-metabolite columns.
            metabolite_cols = df.columns.difference(['genus', 'species_count'])
            # Count each metabolite as 1 if its value is > 0.
            df['unique_metabolites'] = (df[metabolite_cols] > 0).sum(axis=1)
            counts_series = df.set_index('genus')['unique_metabolites']
            category_counts[cat] = counts_series
            all_genera.update(counts_series.index.tolist())
        else:
            raise FileNotFoundError(f"File not found: {file_key}")
    
    combined = pd.DataFrame(index=list(all_genera))
    for cat in category_mapping.keys():
        combined[cat] = category_counts.get(cat, pd.Series()).reindex(combined.index, fill_value=0)
    return combined

@st.cache_data
def _compute_summary_bargraphs(data_frames, test_type, strain_option, sort_category, override_genera):
    # Retrieve the combined DataFrame from the cached helper.
    combined = _compute_combined_df(data_frames, test_type, strain_option)
    
    # Use override genera if provided; otherwise, select the top 15 by sort_category.
    if override_genera is not None and len(override_genera) > 0:
        top_selection = combined.loc[combined.index.intersection(override_genera)]
        top_selection = top_selection.sort_values(sort_category, ascending=False)
    else:
        top_selection = combined.sort_values(sort_category, ascending=False).head(15)
    
    labels = top_selection.index.tolist()
    x = np.arange(len(labels))
    n_categories = len(combined.columns)  # Should be 4
    total_width = 0.8  # Total width for all bars at one x value
    bar_width = total_width / n_categories
    
    fig, ax = plt.subplots(figsize=(12, 8))
    
    # Colors for the four categories.
    colors = {
        "Production": "#4c72b0",
        "Utilization": "#55a868",
        "Resistance": "#c44e52",
        "Sensitivity": "#8172b2"
    }
    
    # Plot each category as a side-by-side bar.
    for i, cat in enumerate(["Production", "Utilization", "Resistance", "Sensitivity"]):
        offset = -total_width/2 + i*bar_width + bar_width/2
        ax.bar(x + offset, top_selection[cat], bar_width, 
               color=colors[cat], alpha=0.8, label=cat)
    
    ax.set_xlabel("Genera")
    ax.set_ylabel("Unique Metabolite Count")
    ax.set_title(f"Genera by Unique Metabolite Counts (Sorted by {sort_category})\n({test_type}, {strain_option})")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha='right')
    ax.legend()
    
    return fig

def display(data_frames):
    display_title_with_tooltip(
        "By the Numbers",
        description_text="Summary statistics:"
    )
    
    totals = load_manifest().get("counts", {})
    if totals:
        st.write(f"**BacDive strain records:** {totals['records']:,}")
        st.write(f"**Distinct species labels:** {totals['distinct_species_labels']:,}")
        st.write(f"**Distinct genus labels:** {totals['distinct_genus_labels']:,}")
        st.write(f"**Distinct metabolite labels:** {totals['distinct_metabolite_labels']:,}")
        groups = pd.DataFrame.from_dict(totals["type_strain_groups"], orient="index")
        groups = groups.rename(index={"yes": "Type strain", "no": "Non-type strain", "unknown": "Unknown"})
        st.dataframe(groups.rename(columns={"records": "Strain records", "species_labels": "Distinct species labels"}))

    # Draw the grouped bar chart below the summaries.
    summary_bargraphs(data_frames)

    
    ###########################################
    # New Section: Homogeneous Metabolite Summary
    ###########################################
    st.markdown("---")
    display_title_with_tooltip(
        "Homogeneous Metabolite Summary by Genus",
        sample_image_filename="bythenumbers_metsummary.png",
        description_text=(
            "Each row shows a genus and metabolite with at least five determinate strain records, all with the same call."
        )
    )
    
    # New selection options for metabolite category and strain.
    homo_category = st.selectbox(
        "Select Metabolite Category:",
        ["Production", "Utilization", "Resistance", "Sensitivity"],
        index=0
    )
    homo_strain = st.selectbox(
        "Select Strain Option:",
        ["Non-type strain", "Type strain", "Unknown"],
        index=0
    )
    
    if st.button("Generate Homogeneous Summary"):
        summary_df = _compute_homogeneous_summary(data_frames, homo_category, homo_strain)
        if summary_df.empty:
            st.write("No genera found meeting the criteria.")
        else:
            st.dataframe(summary_df)


@st.cache_data
def _compute_homogeneous_summary(data_frames, homo_category, homo_strain):
    category = {"Production": "prod", "Utilization": "util", "Resistance": "res", "Sensitivity": "sen"}[homo_category]
    status = {"Non-type strain": "isolate", "Type strain": "strain", "Unknown": "unknown"}[homo_strain]
    positive = data_frames[f"step4_positively_tested_by_genera_{category}_{status}.csv"].set_index("genus")
    negative = data_frames[f"step4_negatively_tested_by_genera_{category}_{status}.csv"].set_index("genus")
    positive = positive.drop(columns="species_count")
    negative = negative.drop(columns="species_count")
    rows = []
    for outcome, counts, opposite in [
        ("Positive", positive, negative), ("Negative", negative, positive),
    ]:
        matches = counts.where(counts.ge(5) & opposite.eq(0)).stack()
        for (genus, metabolite), tested in matches.items():
            rows.append({"Genus": genus, "Metabolite": metabolite, "Result": outcome, "Determinate strain records": int(tested)})
    return pd.DataFrame(rows)
