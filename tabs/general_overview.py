import streamlit as st
import textwrap
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from io import BytesIO
from utils.visualization import create_heatmap_by_numbers, create_heatmap_by_proportions
import sys
from pathlib import Path

# Add parent directory to path to import utils
sys.path.append(str(Path(__file__).parent.parent))
from utils.data_release import release_filename
from tabs import utilization_methods
from utils.tooltip_title import display_title_with_tooltip

def display(data_frames):
    display_title_with_tooltip(
        "General Overview",
        description_text="This section will show a summary of the antibiotic data."
        "You can generate heatmaps for the highest density genera (either by number, or proportion) based on your selections."
    )

    category = st.selectbox("Select Category:", ["Production", "Utilization", "Resistance", "Sensitivity"])
    if category == "Utilization":
        utilization_methods.display()
        return

    # User choices
    test_type = st.radio("Choose Test Type:", ["Negatively Tested", "Positively Tested"])
    strain_option = st.radio("Type-strain status", ["Non-type strain", "Type strain", "Unknown"])

    # Mapping selections to filename
    test_type_short = "negatively" if test_type == "Negatively Tested" else "positively"
    strain_short = {"Non-type strain": "isolate", "Type strain": "strain", "Unknown": "unknown"}[strain_option]
    category_mapping = {"Production": "prod", "Utilization": "util", "Resistance": "res", "Sensitivity": "sen"}
    category_short = category_mapping[category]

    file_key = f"step4_{test_type_short}_tested_by_genera_{category_short}_{strain_short}.csv"

    # Check if file exists
    if file_key in data_frames:
        selected_file = file_key
        st.caption("Counts refer to BacDive strain records.")
    else:
        st.error("File not found! Please check your selections.")
        return

    # Sliders
    num_genera = st.slider("Number of Genera:", 5, 20, 10)
    num_metabolites = st.slider("Number of Metabolites:", 5, 40, 20)

    # Generate heatmap by numbers
    display_title_with_tooltip(
        "By Numbers",
        sample_image_filename="general_heatmapbynumbers.jpg"
    )
    if st.button("Generate Heatmap by Numbers"):
        buf, title = _generate_heatmap_by_numbers(
            data_frames[selected_file], 
            num_genera, 
            num_metabolites,
            test_type,
            strain_option,
            category
        )
        if buf is not None:
            st.download_button("Download Heatmap", buf, file_name=release_filename(f"{title.replace(' ', '_')}.jpg"), mime="image/jpeg")

    st.markdown("---")

    # Generate heatmap by proportions
    display_title_with_tooltip(
        "By Proportions",
        sample_image_filename="general_heatmapbyproportions.jpg"
    )
    st.caption("Each cell uses positive and negative strain records for that genus and metabolite. Untested, ambiguous and conflicting calls are excluded from the denominator.")
    if st.button("Generate Heatmap by Proportions"):
        opposite = "negatively" if test_type_short == "positively" else "positively"
        opposite_key = f"step4_{opposite}_tested_by_genera_{category_short}_{strain_short}.csv"
        buf, title = _generate_heatmap_by_proportions(
            data_frames[selected_file], data_frames[opposite_key],
            num_genera, 
            num_metabolites,
            test_type,
            strain_option,
            category
        )
        if buf is not None:
            st.download_button("Download Heatmap", buf, file_name=release_filename(f"{title.replace(' ', '_')}.jpg"), mime="image/jpeg")

@st.cache_data
def _generate_heatmap_by_numbers(df, num_genera, num_metabolites, test_type, strain_option, category):
    # Heavy lifting: creating heatmap by numbers
    return create_heatmap_by_numbers(df, num_genera, num_metabolites, test_type=test_type, strain_option=strain_option, category=category)

@st.cache_data
def _generate_heatmap_by_proportions(df, opposite, num_genera, num_metabolites, test_type, strain_option, category):
    # Heavy lifting: creating heatmap by proportions
    return create_heatmap_by_proportions(df, opposite, num_genera, num_metabolites, test_type=test_type, strain_option=strain_option, category=category)
