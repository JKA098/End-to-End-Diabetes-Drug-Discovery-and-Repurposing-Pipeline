import json
import pickle
import tempfile
from pathlib import Path

import pandas as pd

from src.padel_utils import run_padel_pubchem_fps, load_padel_descriptors


# Resolve project root and key folders
ROOT = Path(__file__).resolve().parents[1]

processed = ROOT / "data" / "processed"
results_tables = ROOT / "results" / "tables"
results_models = ROOT / "results" / "models"
padel_dir = ROOT / "PaDEL-Descriptor"


# Create a filename-safe slug from the target name
def slugify(name: str) -> str:
    slug = name.lower().replace(" ", "_")
    slug = "".join([c for c in slug if c.isalnum() or c in {"_", "-"}])
    return slug[:40]


def main():
    # Load selected target information from Part 2
    choice_path = processed / "target_choice.json"
    if not choice_path.exists():
        raise FileNotFoundError("target_choice.json not found. Run Part 2 first.")

    choice = json.loads(choice_path.read_text(encoding="utf-8"))

    target_id = choice["target_chembl_id"]
    target_name = choice.get("target_pref_name", target_id)
    slug = slugify(target_name)

    print("Target:", target_name)

    # Load clean bioactivity dataset from Part 2
    bio_path = processed / f"{slug}_bioactivity_clean.csv"
    if not bio_path.exists():
        raise FileNotFoundError(f"Missing clean bioactivity file: {bio_path}")

    df = pd.read_csv(bio_path)
    df = df.dropna(subset=["canonical_smiles", "pIC50"]).copy()
    df["canonical_smiles"] = df["canonical_smiles"].astype(str).str.strip()

    # Load known diabetes drugs from Part 1 so we can exclude them
    drugs_path = processed / "drugs_diabetes.csv"
    if not drugs_path.exists():
        raise FileNotFoundError(
            f"Missing diabetes drug list: {drugs_path}. Run Part 1 first."
        )

    diabetes_drugs = pd.read_csv(drugs_path)

    # Build a set of known diabetes drug ChEMBL IDs
    known_diabetes_ids = set(
        diabetes_drugs["molecule_chembl_id"]
        .dropna()
        .astype(str)
        .str.strip()
        .tolist()
    )

    # Keep stronger experimental compounds
    # pIC50 >= 6 is a reasonable first-pass potency threshold
    df_candidates = df[df["pIC50"] >= 6].copy()
    if df_candidates.empty:
        raise ValueError("No strong experimental compounds found with pIC50 >= 6.")

    print("Strong experimental compounds before exclusion:", len(df_candidates))

    # Exclude known diabetes drugs so the output better reflects repurposing candidates
    if "molecule_chembl_id" in df_candidates.columns:
        df_candidates["molecule_chembl_id"] = (
            df_candidates["molecule_chembl_id"].astype(str).str.strip()
        )
        df_candidates = df_candidates[
            ~df_candidates["molecule_chembl_id"].isin(known_diabetes_ids)
        ].copy()

    if df_candidates.empty:
        raise ValueError(
            "All strong compounds were excluded because they are already known diabetes drugs."
        )

    print("Candidates after excluding known diabetes drugs:", len(df_candidates))

    # Create stable IDs so PaDEL output can be merged back reliably
    df_candidates = df_candidates.reset_index(drop=True)
    df_candidates["padel_id"] = [f"rep_{i:06d}" for i in range(len(df_candidates))]

    # Build a temporary .smi file in SMILES<TAB>ID format for PaDEL
    with tempfile.TemporaryDirectory() as tmpdir:
        tmpdir_path = Path(tmpdir)
        smiles_file = tmpdir_path / f"{slug}_repurposing_input.smi"

        smi_lines = [
            f"{smiles}\t{padel_id}"
            for smiles, padel_id in zip(
                df_candidates["canonical_smiles"],
                df_candidates["padel_id"],
            )
        ]
        smiles_file.write_text("\n".join(smi_lines), encoding="utf-8")

        # Generate PubChem fingerprints with PaDEL
        desc_file = processed / f"{slug}_repurposing_descriptors.csv"
        run_padel_pubchem_fps(
            smiles_path=smiles_file,
            padel_dir=padel_dir,
            out_csv=desc_file,
            java_xmx="-Xmx4G",
        )

    # Load descriptor output from PaDEL
    descriptors = load_padel_descriptors(desc_file)

    if descriptors.empty:
        raise ValueError("PaDEL produced 0 descriptor rows for repurposing candidates.")

    if "Name" not in descriptors.columns:
        raise ValueError("PaDEL output is missing the Name column.")

    # Rename PaDEL's Name column so we can merge back using stable IDs
    descriptors = descriptors.rename(columns={"Name": "padel_id"})

    # Load the descriptor list saved during Part 3 training
    descriptor_list_path = results_tables / "descriptor_list.csv"
    if not descriptor_list_path.exists():
        raise FileNotFoundError(
            f"Missing descriptor list: {descriptor_list_path}. Run Part 3 first."
        )

    # In this project, descriptor_list.csv stores the feature names as columns
    descriptor_list = list(pd.read_csv(descriptor_list_path).columns)

    if not descriptor_list:
        raise ValueError("descriptor_list.csv is empty.")

    # Ensure all expected descriptor columns exist in the new repurposing fingerprints
    missing = [c for c in descriptor_list if c not in descriptors.columns]
    if missing:
        raise ValueError(
            f"Missing {len(missing)} expected fingerprint columns in repurposing descriptors."
        )

    X = descriptors[descriptor_list].copy()

    # Load the trained model from Part 3
    model_path = results_models / f"{slug}_model.pkl"
    if not model_path.exists():
        raise FileNotFoundError(f"Missing trained model: {model_path}")

    with open(model_path, "rb") as f:
        model = pickle.load(f)

    # Predict pIC50 using the trained model
    predictions = model.predict(X)

    # Merge predictions back into the candidate dataframe using padel_id
    pred_df = descriptors[["padel_id"]].copy()
    pred_df["predicted_pIC50"] = predictions

    df_candidates = df_candidates.merge(pred_df, on="padel_id", how="inner")

    if df_candidates.empty:
        raise ValueError("Repurposing merge failed; no candidates remained after prediction merge.")

    # Create a simple candidate score that blends:
    # - predicted activity
    # - observed experimental activity
    # You can tune these weights later
    df_candidates["candidate_score"] = (
        0.7 * df_candidates["predicted_pIC50"]
        + 0.3 * df_candidates["pIC50"]
    )

    # Rank candidates from strongest to weakest
    df_candidates = df_candidates.sort_values(
        "candidate_score",
        ascending=False,
    ).reset_index(drop=True)

    df_candidates["rank"] = range(1, len(df_candidates) + 1)

    # Save the full ranked candidate list
    out_full = results_tables / "repurposing_candidates.csv"
    df_candidates.to_csv(out_full, index=False)

    # Save a smaller top-20 shortlist for quick review in the Streamlit app
    top20 = df_candidates.head(20)
    out_top = results_tables / "repurposing_top20.csv"
    top20.to_csv(out_top, index=False)

    print("Saved:", out_full)
    print("Saved:", out_top)


if __name__ == "__main__":
    main()