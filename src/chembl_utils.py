from __future__ import annotations

from typing import List, Dict, Tuple
import pandas as pd

from chembl_webresource_client.new_client import new_client


def fetch_diabetes_drugs_atc_a10(limit: int = 5000) -> pd.DataFrame:
    """
    Pull diabetes drugs using ATC A10 where possible.

    ChEMBL ATC support depends on the specific API fields available.
    So we try a couple of strategies and fall back to a keyword approach.

    Returns a dataframe with at least:
        - molecule_chembl_id
        - pref_name
    """
    # Strategy 1: Use atc_class endpoint (best when it works)
    try:
        atc = new_client.atc_class
        # Many ChEMBL deployments store ATC levels like level1..level5
        # We try to fetch any records that begin with A10 at deeper levels.
        records = list(atc.filter(level1="A").only("level1", "level2", "level3","level4", "level5")[:limit])
        # Not all atc_class payloads include molecule IDs directly.
        # If it doesn't, we'll fall back.
        if records and any("molecule_chembl_id" in r for r in records):
            drugs = pd.DataFrame(records)
            drugs = drugs[drugs["molecule_chembl_id"].notna()].copy()
            drugs = drugs.drop_duplicates(subset=["molecule_chembl_id"])
            # Enrich with molecule names
            mol = new_client.molecule
            mol_info = []
            for mid in drugs["molecule_chembl_id"].tolist():
                m = mol.get(mid)
                mol_info.append(
                    {
                    "molecule_chembl_id": mid,
                    "pref_name": m.get("pref_name"),
                    "max_phase":m.get("max_phase"),
                    "molecule_type":m.get("molecule_type"),
                    }
                )
            return pd.DataFrame(mol_info).dropna(subset=["molecule_chembl_id"])
    except Exception:
        pass
    # Strategy 2 (fallback): Use drug_indication keyword search and map to molecules
    # This is slower, but usually works.
    ind = new_client.drug_indication
    mol = new_client.molecule
    indications = list(
        ind.filter(efo_term_icontains="diabetes").only("molecule_chembl_id", "efo_term")[:limit]
    )

    if not indications:
        # fallback fallback: mesh heading
        indications = list(
            ind.filter(mesh_heading_icontains="diabetes").only("molecule_chembl_id", "mesh_heading")[:limit]
        )
    df_ind = pd.DataFrame(indications)
    if df_ind.empty or "molecule_chembl_id" not in df_ind.columns:
        raise RuntimeError("Could not retrieve diabetes drugs via ATC or indication keyword fallback.")
    df_ind = df_ind.dropna(subset=["molecule_chembl_id"]).drop_duplicates(subset=["molecule_chembl_id"])

    # enrich molecule metadata
    mol_info = []
    for mid in df_ind["molecule_chembl_id"].tolist():
        try:
            m = mol.get(mid)
            mol_info.append({
                "molecule_chembl_id":mid,
                "pref_name": m.get("pref_name"),
                "max_phase": m.get("max_phase"),
                "molecule_type": m.get("molecule_type"),
            })
        except Exception:
            continue

        drugs = pd.DataFrame(mol_info)
        drugs = drugs.dropna(subset=["molecule_chembl_id"].drop_duplicates(subset=["molecule_chembl_id"]))
        return drugs



def build_drug_target_links(drugs: pd.DataFrame, limit_per_drug: int = 100) -> pd.DataFrame:
    """
    For each drug (molecule_chembl_id), pull mechanism-of-action links to targets.
    Returns one row per drug-target mechanism link.
    """
    mech = new_client.mechanism
    tgt = new_client.target

    rows: List[Dict] = []

    for mid, name in zip(drugs["molecule_chembl_id"], drugs.get("pref_name", pd.Series([None]*len(drugs)))):
        try:
            mechs = list(
                mech.filter(molecule_chembl_id=mid).only(
                    "molecule_chembl_id",
                    "target_chembl_id",
                    "mechanism_of_action",
                    "action_type",
                    "direct_interaction",
                )[:limit_per_drug]
            )
        except Exception:
            mechs = []
        
        if not mechs:
            continue
        for m in mechs:
            target_id = m.get("target_chembl_id")
            tinfo = {}
            if target_id:
                try:
                    t = tgt.get(target_id)
                    tinfo = {
                        "target_pref_name": t.get("pref_name"),
                        "target_type": t.get("target_type"),
                        "organism": t.get("organism"),
                    }
                except Exception:
                    tinfo = []
            rows.append(
                {
                    "molecule_chembl_id": mid,
                    "drug_pref_name": name,
                    "target_chembl_id": target_id,
                    "mechanism_of_action": m.get("mechanism_of_action"),
                    "action_type": m.get("action_type"),
                    "direct_interaction": m.get("direct_interaction"),
                    **tinfo,
                }
            )
    links = pd.DataFrame(rows)
    if links.empty:
        return links
    
    # cleanup
    links = links.dropna(subset=["molecule_chembl_id",
                                    "target_chembl_id"])
    links = links.drop_duplicates(
        subset=["molecule_chembl_id", 
                "target_chembl_id", 
                "mechanism_of_action", 
                "action_type"]
    )
    return links


def top_targets_table(drug_target_links: pd.DataFrame) -> pd.DataFrame:
    """
    Top targets by number of unique diabetes drugs linked to them.
    """
    if drug_target_links.empty:
        return pd.DataFrame(columns=["target_chembl_id", "target_pref_name", "n_unique_drugs"])
    
    grp = (
        drug_target_links.groupby(["target_chembl_id", "target_pref_name"], dropna=False)["molecule_chembl_id"]
        .nunique()
        .reset_index(name="n_unique_drugs")
        .sort_values("n_unique_drugs", ascending=False)
    )
    return grp
