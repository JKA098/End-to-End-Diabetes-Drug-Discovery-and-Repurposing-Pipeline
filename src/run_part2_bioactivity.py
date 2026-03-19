import json
from pathlib import Path
import pandas as pd

from src.chembl_bioactivity import fetch_target_activities  # your file with fetch_target_activities()
from src.clean_utils import clean_bioactivity_df            # your cleaning function

ROOT = Path(__file__).resolve().parents[1]
processed = ROOT / "data" / "processed"
processed.mkdir(parents=True, exist_ok=True)

choice_path = processed / "target_choice.json"
if not choice_path.exists():
    raise FileNotFoundError("target_choice.json not found in data/processed/")

choice = json.loads(choice_path.read_text())
target_id = choice["target_chembl_id"]
target_name = choice.get("target_pref_name", target_id)

slug = (target_name or target_id).lower().replace(" ", "_")
slug = "".join([c for c in slug if c.isalnum() or c in {"_", "-"}])[:40]

raw_path = processed / f"{slug}_bioactivity_raw.csv"
clean_path = processed / f"{slug}_bioactivity_clean.csv"
smiles_path = processed / f"{slug}_smiles.txt"

print("Target:", target_id, target_name)
print("Slug:", slug)

raw = fetch_target_activities(target_id, standard_types=("IC50", "Ki"), max_records=20000)
raw.to_csv(raw_path, index=False)
print("Saved raw:", raw_path, "rows:", len(raw))

clean = clean_bioactivity_df(raw)
clean.to_csv(clean_path, index=False)
print("Saved clean:", clean_path, "rows:", len(clean))

# Save SMILES (one per line)
smiles = clean["canonical_smiles"].dropna().drop_duplicates().tolist()
smiles_path.write_text("\n".join(smiles))
print("Saved smiles:", smiles_path, "unique:", len(smiles))
