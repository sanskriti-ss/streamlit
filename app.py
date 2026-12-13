from importlib import import_module

import streamlit as st

from utils.data_loader import load_data
from utils.data_release import MANIFEST_PATH, ROOT, load_manifest, release_filename

st.set_page_config(page_title="Visualizing BacDive")

TABS = {
    "General Overview": "general_overview",
    "Circos": "circos",
    "Circle graph": "circos_viewer",
    "Trends": "trends",
    "Cards": "cards2",
    "By the Numbers": "by_the_numbers",
    "Comparison": "comparison",
    "Species Analysis": "species_analysis",
    "Genome and BGC Evidence": "genome_bgc_evidence",
    "Symbiosis Network": "symbiosis_network",
}
GENUS_TABS = {"General Overview", "Trends", "Cards", "By the Numbers", "Comparison"}


@st.cache_data
def load_genus_tables(folder, manifest_digest):
    return load_data(folder)


def on_tab_change():
    st.query_params["tab"] = st.session_state.tab_radio


st.sidebar.title("Navigation")
available_tabs = list(TABS)
requested_tab = st.session_state.pop("selected_tab", None)
if requested_tab in TABS:
    st.session_state.tab_radio = requested_tab
initial = st.query_params.get("tab", available_tabs[0])
tab = st.sidebar.radio(
    "Go to", available_tabs,
    key="tab_radio",
    index=available_tabs.index(initial) if initial in TABS else 0,
    on_change=on_tab_change,
)

manifest = load_manifest()
if manifest:
    st.sidebar.caption(f"Data release {manifest['release']}")
    st.sidebar.download_button(
        "Download data manifest",
        MANIFEST_PATH.read_bytes(),
        file_name=release_filename(MANIFEST_PATH.name),
        mime="application/json",
    )

module = import_module(f"tabs.{TABS[tab]}")
if tab in {"Circos", "Circle graph"}:
    module.display()
else:
    frames = load_genus_tables(ROOT / "data_files", manifest.get("artifacts", {})) if tab in GENUS_TABS else {}
    methods = list(manifest.get("counts", {}).get("utilization_methods", {}))
    if tab in GENUS_TABS - {"General Overview"} and methods:
        from tabs.utilization_methods import genus_tables_for_method, load_summary

        method = st.sidebar.selectbox(
            "Utilization assay method", methods,
            index=methods.index("carbon source") if "carbon source" in methods else 0,
            key="genus_utilization_method",
            help="Applies to utilization counts in this view.",
        )
        frames = genus_tables_for_method(frames, load_summary(manifest["release"]), method)
    module.display(frames)
