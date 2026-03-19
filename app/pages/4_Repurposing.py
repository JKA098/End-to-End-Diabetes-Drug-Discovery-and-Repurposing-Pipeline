from pathlib import Path
import pandas as pd
import streamlit as st

# Page title
st.title("Part 4 — Drug Repurposing Candidates")

# Resolve results folder
ROOT = Path(__file__).resolve().parents[2]
tables = ROOT / "results" / "tables"

candidates_file = tables / "repurposing_candidates.csv"
top20_file = tables / "repurposing_top20.csv"

# Stop early if artifacts do not exist yet
if not candidates_file.exists():
    st.warning("Run Part 4 first: python -m src.run_part4_repurposing")
    st.stop()

# Load full candidate list
df = pd.read_csv(candidates_file)

# Show a smaller, easier-to-read shortlist first
st.subheader("Top Repurposing Candidates")

if top20_file.exists():
    top20 = pd.read_csv(top20_file)
    st.dataframe(top20, use_container_width=True)
else:
    st.dataframe(df.head(20), use_container_width=True)

# Show the full ranked table below
st.subheader("Full Candidate List")
st.dataframe(df, use_container_width=True)

# Allow the user to download the full table
st.download_button(
    "Download candidates",
    df.to_csv(index=False),
    file_name="repurposing_candidates.csv",
)