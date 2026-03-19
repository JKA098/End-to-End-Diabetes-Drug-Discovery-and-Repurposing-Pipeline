import json
import pickle
import tempfile
from pathlib import Path
import sys

import pandas as pd
import streamlit as st

# Ensure project root is in the Python path so "src" can be imported
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.padel_utils import run_padel_pubchem_fps, load_padel_descriptors



processed = ROOT / "data" / "processed"
padel_dir = ROOT / "PaDEL-Descriptor"

choice_path = processed / "target_choice.json"
if not choice_path.exists():
    st.warning("target_choice.json missing. Run Part 2 first.")
    st.stop()

choice = json.loads(choice_path.read_text(encoding="utf-8"))
target_id = choice["target_chembl_id"]
target_name = choice.get("target_pref_name", target_id)

slug = (target_name or target_id).lower().replace(" ", "_")
slug = "".join([c for c in slug if c.isalnum() or c in {"_", "-"}])[:40]

model_path = ROOT / "results" / "models" / f"{slug}_model.pkl"
desc_list_path = ROOT / "results" / "tables" / "descriptor_list.csv"
metrics_path = ROOT / "results" / "tables" / f"{slug}_metrics.json"

st.subheader("Current model target")
st.write({"target_chembl_id": target_id, "target_pref_name": target_name})

if not (model_path.exists() and desc_list_path.exists()):
    st.error("Model artifacts missing. Run: python -m src.run_part3_train_model")
    st.stop()

if metrics_path.exists():
    st.subheader("Model metrics")
    st.json(json.loads(metrics_path.read_text(encoding="utf-8")))

uploaded = st.file_uploader(
    "Upload a SMILES .txt file (one SMILES per line, or SMILES + tab + name)",
    type=["txt"],
)

if uploaded is None:
    st.info("Upload a SMILES file to predict pIC50.")
    st.stop()

raw_text = uploaded.read().decode("utf-8")
lines = [line.strip() for line in raw_text.splitlines() if line.strip()]

if not lines:
    st.error("The uploaded file is empty.")
    st.stop()

# Build a dataframe with explicit IDs
records = []
for i, line in enumerate(lines):
    smiles = line.split("\t")[0].strip()
    if smiles:
        records.append({"padel_id": f"user_{i:06d}", "canonical_smiles": smiles})

user_df = pd.DataFrame(records)

if user_df.empty:
    st.error("No valid SMILES were found in the uploaded file.")
    st.stop()

processed.mkdir(parents=True, exist_ok=True)

with tempfile.TemporaryDirectory() as tmpdir:
    tmpdir_path = Path(tmpdir)
    user_smi_path = tmpdir_path / "user_input.smi"

    smi_lines = [
        f"{smiles}\t{padel_id}"
        for smiles, padel_id in zip(user_df["canonical_smiles"], user_df["padel_id"])
    ]
    user_smi_path.write_text("\n".join(smi_lines), encoding="utf-8")

    st.write("Running PaDEL fingerprints (isolated temp folder to avoid mixing SMILES files)...")

    user_desc_out = processed / "user_descriptors_output.csv"
    run_padel_pubchem_fps(
        smiles_path=user_smi_path,
        padel_dir=padel_dir,
        out_csv=user_desc_out,
        java_xmx="-Xmx4G",
    )

desc = load_padel_descriptors(user_desc_out)

if desc.empty:
    st.error("PaDEL produced 0 descriptor rows for the uploaded molecules.")
    st.stop()

if "Name" not in desc.columns:
    st.error("PaDEL output is missing the Name column, so predictions cannot be aligned.")
    st.stop()

desc = desc.rename(columns={"Name": "padel_id"})

# Subset to training columns
Xlist = list(pd.read_csv(desc_list_path).columns)
fp_cols = [c for c in Xlist if c.startswith("PubchemFP")]

missing = [c for c in fp_cols if c not in desc.columns]
if missing:
    st.error(f"Missing {len(missing)} expected fingerprint columns. Check PaDEL config/XML.")
    st.stop()

X = desc[fp_cols].copy()

with open(model_path, "rb") as f:
    model = pickle.load(f)

pred = model.predict(X)

out = user_df.merge(
    desc[["padel_id"]],
    on="padel_id",
    how="inner",
).copy()

out["pIC50_pred"] = pred

st.subheader("Predictions")
st.dataframe(out[["canonical_smiles", "pIC50_pred"]], use_container_width=True)

st.download_button(
    "Download predictions CSV",
    out[["canonical_smiles", "pIC50_pred"]].to_csv(index=False),
    file_name=f"{slug}_predictions.csv",
)