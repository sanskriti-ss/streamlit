import streamlit as st
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import textwrap
from io import BytesIO
import pandas as pd

def create_heatmap_by_numbers(df, num_genera, num_metabolites, fmt="d", test_type=None, strain_option=None, category=None):
    """Creates a heatmap by numbers, filtering out all-zero columns."""
    metabolite_columns = df.columns.difference(['genus', 'species_count']).tolist()
    df = df.copy()
    df[metabolite_columns] = df[metabolite_columns].apply(pd.to_numeric, errors='coerce')

    # Select top genera first
    top_genera = df[metabolite_columns].sum(axis=1).nlargest(num_genera).index
    df_top_genera = df.iloc[top_genera]
    
    # Filter metabolites: only keep those with at least one non-zero value in the selected genera
    non_zero_metabolites = df_top_genera[metabolite_columns].columns[(df_top_genera[metabolite_columns] > 0).any()]
    
    # If we have more non-zero metabolites than requested, select top N by sum
    if len(non_zero_metabolites) > num_metabolites:
        top_metabolites = df_top_genera[non_zero_metabolites].sum().nlargest(num_metabolites).index
    else:
        # Use all non-zero metabolites if we have fewer than requested
        top_metabolites = non_zero_metabolites

    if len(top_metabolites) == 0:
        st.info("No matching assay results for these filters.")
        return None, ""

    heatmap_data = df_top_genera[top_metabolites].set_index(df['genus'].iloc[top_genera])

    plt.figure(figsize=(12, 8))
    
    # Determine format automatically if not specified
    if fmt == "auto":
        fmt = "d" if np.all(heatmap_data.dropna().astype(int) == heatmap_data.dropna()) else ".2f"
    
    # Build descriptive title
    if test_type and strain_option and category:
        title = f"{test_type} - {strain_option} - {category} - Showing {len(top_metabolites)} metabolites"
    else:
        title = f"Heatmap - Showing {len(top_metabolites)} metabolites"
    
    sns.heatmap(heatmap_data, annot=True, fmt=fmt, cmap="viridis", linewidths=.5)
    plt.title(title)
    
    buf = BytesIO()
    plt.savefig(buf, format='jpg')
    buf.seek(0)
    
    st.pyplot(plt)
    
    return buf, title

def create_heatmap_by_proportions(df, opposite, num_genera, num_metabolites, test_type=None, strain_option=None, category=None):
    """Calculate the selected call fraction among determinate strain records."""
    metadata = ["genus", "species_count"]
    counts = df.set_index("genus").drop(columns="species_count")
    other = opposite.set_index("genus").reindex(index=counts.index, columns=counts.columns)
    tested = counts + other
    shares = counts.div(tested.where(tested > 0))
    shares = df[metadata].join(shares, on="genus")
    return create_heatmap_by_numbers(
        shares, num_genera, num_metabolites, fmt=".2f", test_type=test_type,
        strain_option=strain_option, category=category,
    )
