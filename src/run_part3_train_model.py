import json
import tempfile
from pathlib import Path

import pandas as pd

from src.padel_utils import run_padel_pubchem_fps, load_padel_descriptors
from src.ml_utils import train_regression_model, save_pickle, save_json
from src.io_utils import RESULTS_MODELS, RESULTS_TABLES


ROOT = Path(__file__).resolve().parents[1]
processed = ROOT / "data" / "processed"
padel_dir = ROOT / "PaDEL-Descriptor"

choice_path = processed / "target_choice.json"
if not choice_path.exists():
    raise FileNotFoundError("target_choice.json not found. Run Part 2 first.")

choice = json.loads(choice_path.read_text(encoding="utf-8"))
target_id = choice["target_chembl_id"]
target_name = choice.get("target_pref_name", target_id)

slug = (target_name or target_id).lower().replace(" ", "_")
slug = "".join([c for c in slug if c.isalnum() or c in {"_", "-"}])[:40]


clean_path = processed / f"{slug}_bioactivity_clean.csv"
if not clean_path.exists():
    raise FileNotFoundError(f"Missing clean bioactivity CSV: {clean_path}")

print("Target:", target_id, target_name)
print("Slug:", slug)

# 1) Load cleaned labels
clean = pd.read_csv(clean_path)
clean = clean.dropna(subset=["canonical_smiles", "pIC50"]).copy()
clean["canonical_smiles"] = clean["canonical_smiles"].astype(str).str.strip()

if clean.empty:
    raise ValueError("Clean bioactivity dataset is empty after dropping missing canonical_smiles/pIC50.")

# Add stable PaDEL IDs
clean = clean.reset_index(drop=True)
clean["padel_id"] = [f"mol_{i:06d}" for i in range(len(clean))]

# 2) Build a temporary .smi file in SMILES<TAB>ID format
with tempfile.TemporaryDirectory() as tmpdir:
    tmpdir_path = Path(tmpdir)
    temp_smi_path = tmpdir_path / f"{slug}_train_input.smi"

    smi_lines = [
        f"{smiles}\t{padel_id}"
        for smiles, padel_id in zip(clean["canonical_smiles"], clean["padel_id"])
    ]
    temp_smi_path.write_text("\n".join(smi_lines), encoding="utf-8")

    # 3) Run PaDEL
    padel_out = processed / f"{slug}_descriptors_output.csv"
    run_padel_pubchem_fps(
        smiles_path=temp_smi_path,
        padel_dir=padel_dir,
        out_csv=padel_out,
        java_xmx="-Xmx4G",
    )

# 4) Load descriptors
desc = load_padel_descriptors(padel_out)

print("\n--- DEBUG: shapes after PaDEL ---")
print("clean shape:", clean.shape)
print("desc shape:", desc.shape)

if desc.empty:
    raise ValueError(
        "PaDEL output contains 0 rows. "
        "This usually means the SMILES input format was not accepted, "
        "or PaDEL could not parse the molecules."
    )

if "Name" not in desc.columns:
    raise ValueError(
        "PaDEL output is missing the 'Name' column. "
        "Cannot align descriptors back to molecules."
    )

desc = desc.rename(columns={"Name": "padel_id"})

print("\n--- DEBUG: first 5 padel IDs from clean ---")
print(clean["padel_id"].head().tolist())

print("\n--- DEBUG: first 5 padel IDs from desc ---")
print(desc["padel_id"].head().tolist())

# 5) Merge descriptors + labels using padel_id
merged = clean[["padel_id", "canonical_smiles", "pIC50"]].merge(
    desc,
    on="padel_id",
    how="inner",
)

print("\n--- DEBUG: merged shape ---")
print(merged.shape)

if merged.empty:
    raise ValueError(
        "Merged ML dataset is empty after merging on padel_id. "
        "Check whether PaDEL preserved the Name/ID column correctly."
    )

# 6) Feature matrix
fp_cols = [c for c in merged.columns if c.startswith("PubchemFP")]
if not fp_cols:
    raise ValueError("No PubchemFP columns found in merged dataset.")

X = merged[fp_cols].copy()
y = merged["pIC50"].copy()

# Save dataset artifact
ml_dataset_path = processed / f"{slug}_ml_dataset.csv"
merged.to_csv(ml_dataset_path, index=False)
print(
    "Saved ML dataset:",
    ml_dataset_path,
    "rows:",
    len(merged),
    "features:",
    len(fp_cols),
)

# 7) Train model
model, metrics = train_regression_model(X, y)
print("Metrics:", metrics)

# 8) Save artifacts
model_path = RESULTS_MODELS / f"{slug}_model.pkl"
metrics_path = RESULTS_TABLES / f"{slug}_metrics.json"
descriptor_list_path = RESULTS_TABLES / "descriptor_list.csv"

save_pickle(model, model_path)
save_json(metrics, metrics_path)

pd.DataFrame(columns=fp_cols).to_csv(descriptor_list_path, index=False)

print("Saved model:", model_path)
print("Saved metrics:", metrics_path)
print("Saved descriptor list:", descriptor_list_path)