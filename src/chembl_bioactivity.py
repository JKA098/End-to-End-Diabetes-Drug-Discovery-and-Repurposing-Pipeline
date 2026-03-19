from __future__ import annotations

import pandas as pd
from chembl_webresource_client.new_client import new_client

def pick_target_from_top(top_targets_csv: pd.DataFrame, preferred: str | None = None) -> tuple[str, str]:
    """
    Pick a target.
    - If preferred provided: match by substring against target_pref_name or exact target_chembl_id.
    - Else: use top row.
    Returns (target_chembl_id, target_pref_name).
    """
    if top_targets_csv.empty:
        raise ValueError("top_targets table is empty")
    df = top_targets_csv.copy()
    df["target_pref_name"] = df["target_pref_name"].fillna("")

    if preferred:
        p = preferred.strip().lower()
        # exact ID match first
        hit = df[df["target_chembl_id"].str.lower() == p]
        if not hit.empty:
            r = hit.iloc[0]
            return r["target_chembl_id"], r["target_pref_name"]
        
        # name substring match
        hit = df[df["target_pref_name"].str.lower().str.contains(p, na=False)]
        if not hit.empty:
            r = hit.iloc[0]
            return r["target_chembl_id"], r["target_pref_name"]
        
    r = df.iloc[0]
    return r["target_chembl_id"], r["target_pref_name"]



def fetch_target_activities(
    target_chembl_id: str,
    standard_types: tuple[str, ...] = ("IC50", "Ki"),
    max_records: int = 20000,
) -> pd.DataFrame:
    """
    Pull bioactivity data from ChEMBL for a target.
    We request standardized fields and include canonical_smiles for descriptor generation later.
    """
    activity = new_client.activity

    # Build query: target + standard_type in {IC50, Ki}
    records = []
    for stype in standard_types:
        q = activity.filter(target_chembl_id=target_chembl_id, standard_type=stype).only(
            "molecule_chembl_id",
            "target_chembl_id",
            "standard_type",
            "standard_relation",
            "standard_value",
            "standard_units",
            "standard_flag",
            "pchembl_value",
            "canonical_smiles",
        )[:max_records]
        records.extend(list(q))
    df = pd.DataFrame(records)
    if df.empty:
        return df
    
    # Attach target preferred name (consistent with Part 1)
    target_client = new_client.target
    target_info = target_client.get(target_chembl_id)
    target_pref_name = target_info.get("pref_name")

    df["target_pref_name"] = target_pref_name

    # add molecule pref_name (helpful for reporting)
    mol = new_client.molecule
    # do it in a light way: map only unique IDs
    mids = df["molecule_chembl_id"].dropna().unique().tolist()
    name_map = {}
    for mid in mids:
        try:
            m = mol.get(mid)
            name_map[mid] = m.get("pref_name")
        except Exception:
            name_map[mid] = None
    df["pref_name"] = df["molecule_chembl_id"].map(name_map)

    return df