import streamlit as st
import pandas as pd
from pathlib import Path

st.title("Part 1 — Diabetes Target Mapping (ChEMBL)")

ROOT = Path(__file__).resolve().parents[2]
drugs_path = ROOT / "data" / "processed" / "drugs_diabetes.csv"
links_path = ROOT / "data" / "processed" / "drug_target_links.csv"
top_path   = ROOT / "results" / "tables" / "top_targets.csv"
fig_path   = ROOT / "results" / "figures" / "top_targets_bar.png"

if not (drugs_path.exists() and links_path.exists() and top_path.exists()):
    st.warning("Artifacts not found yet. Run notebooks/01_target_mapping.ipynb first.")
    st.stop()

drugs = pd.read_csv(drugs_path)
links = pd.read_csv(links_path)
top_targets = pd.read_csv(top_path)

st.subheader("Top targets")
st.dataframe(top_targets.head(25), use_container_width=True)

if fig_path.exists():
    st.subheader("Bar chart")
    st.image(str(fig_path), use_container_width=True)

st.subheader("Downloads")
st.download_button("Download drugs_diabetes.csv", data=drugs.to_csv(index=False), file_name="drugs_diabetes.csv")
st.download_button("Download drug_target_links.csv", data=links.to_csv(index=False), file_name="drug_target_links.csv")
st.download_button("Download top_targets.csv", data=top_targets.to_csv(index=False), file_name="top_targets.csv")
