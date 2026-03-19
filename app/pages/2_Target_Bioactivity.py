# Standard library imports
import json 
from pathlib import Path

# Third-party libraries
import pandas as pd
import streamlit as st

# Set page title in Streamlit UI
st.title("Part 2 — Target Bioactivity Dataset")

# Determine project root:
# This file lives in app/pages/,
# so parents[2] points back to project root
ROOT = Path(__file__).resolve().parents[2]

# Define the processed data directory path
processed = ROOT / "data" / "processed"

# Define path to target selection file (created in notebook step)
choice_path = processed / "target_choice.json"

# If target has not been selected yet, stop execution
if not choice_path.exists():
    st.warning("Target not selected yet. Run notebooks/02_target_bioactivity.ipynb first.")
    st.stop()

# Load selected target metadata from JSON file
choice = json.loads(choice_path.read_text())

# Extract selected target ID and preferred name
target_id = choice["target_chembl_id"]
target_name = choice["target_pref_name"]

# Display selected target info in UI
st.subheader("Target selected")
st.write({"target_chembl_id": target_id, "target_pref_name": target_name})

# Create a filesystem-safe slug based on target name or ID
# (used to build filenames consistently)
# slug_guess = (target_name or target_id).lower().replace(" ", "_")

# # Remove special characters (keep alphanumeric, underscore, dash)
# slug_guess = "".join([c for c in slug_guess if c.isalnum() or c in {"_", "-"}])[:40]

# slug_guess = slug_guess.strip("_-")  # IMPORTANT: remove trailing/leading underscores/dashes






# Create a filesystem-safe slug based on target name or ID
slug_guess = (target_name or target_id).lower().strip()

# Replace spaces with single underscore
slug_guess = slug_guess.replace(" ", "_")

# Keep only safe characters
slug_guess = "".join(
    c for c in slug_guess if c.isalnum() or c in {"_", "-"}
)

# Collapse multiple consecutive underscores
while "__" in slug_guess:
    slug_guess = slug_guess.replace("__", "_")

# Remove leading/trailing underscores or dashes
slug_guess = slug_guess.strip("_-")

# Optional safety length limit
slug_guess = slug_guess[:40]
# Construct expected file paths for artifacts generated in notebook
raw_path   = processed / f"{slug_guess}_bioactivity_raw.csv"
clean_path = processed / f"{slug_guess}_bioactivity_clean.csv"
smiles_path = processed / f"{slug_guess}_smiles.txt"

# debug step
# st.write("Looking for:", str(clean_path))
# st.write("Exists?", clean_path.exists())

# If clean dataset does not exist, stop and notify user
if not clean_path.exists():
    st.warning("Bioactivity artifacts not found yet. Run notebooks/02_target_bioactivity.ipynb first.")
    st.stop()

# Load raw dataset if available
raw = pd.read_csv(raw_path) if raw_path.exists() else None

# Load cleaned dataset (required)
clean = pd.read_csv(clean_path)

# Display first 50 rows of cleaned dataset
st.subheader("Clean dataset preview")
st.dataframe(clean.head(10), width="stretch")

# Display summary statistics
st.write(
    f"Rows: {len(clean):,} | "
    f"Unique SMILES: {clean['canonical_smiles'].nunique():,}"
)

# Section header for download options
st.subheader("Downloads")

# Download cleaned dataset
st.download_button("Download clean bioactivity CSV", clean.to_csv(index=False), file_name=clean_path.name)

# Download raw dataset (if it exists)
if raw is not None:
    st.download_button("Download raw bioactivity CSV", 
                        raw.to_csv(index=False), 
                        file_name=raw_path.name)
    
# Download SMILES file (used later for descriptor generation e.g. PaDEL)
if smiles_path.exists():
    st.download_button("Download SMILES file (for PaDEL)", smiles_path.read_text(), file_name=smiles_path.name)
