from __future__ import annotations
import numpy as np
import pandas as pd


def to_nM(value: float, units: str) -> float | None:
    """Convert common concentration units to nM. Returns None if unknown."""
    if value is None or pd.isna(value):
        return None
    if units is None or pd.isna(units):
        return None

    u = str(units).strip().lower()

    # most common: nM already
    if u in {"nm", "nanomolar", "nanomolars"}:
        return float(value)
    
    # µM -> nM
    if u in {"um", "µm", "micromolar", "micromolars"}:
        return float(value) * 1000.0
    # mM -> nM
    if u in {"mm", "millimolar", "millimolars"}:
        return float(value) * 1_000_000.0

    # M -> nM
    if u in {"m", "mol/l", "mol/litre", "mol/liter"}:
        return float(value) * 1_000_000_000.0
    
    return None

def calc_pIC50_from_nM(nM: float) -> float | None:
    """pIC50 = -log10(IC50 in molar). If nM is given: molar = nM * 1e-9."""
    if nM is None or pd.isna(nM) or nM <= 0:
        return None
    molar = float(nM) * 1e-9
    return float(-np.log10(molar))



def clean_bioactivity_df(df: pd.DataFrame) -> pd.DataFrame:
    """
    Clean ChEMBL activity table to a modeling-ready dataset:
    - keep valid standard_value + standard_units
    - convert to nM
    - compute pIC50
    - drop duplicates and missing SMILES
    """
    if df.empty:
        return df
    work = df.copy()

    # normalize numeric

    work["standard_value"] = pd.to_numeric(work["standard_value"], errors="coerce")

    # convert units -> nM
    work["standard_value_nM"] = [
        to_nM(v, u) for v, u in zip(work["standard_value"], work["standard_units"])
    ]
    work["standard_value_nM"] = pd.to_numeric(work["standard_value_nM"], errors="coerce")

    # compute pIC50
    work["pIC50"] = work["standard_value_nM"].apply(calc_pIC50_from_nM)

    # basic filters
    work = work.dropna(subset=["canonical_smiles", "standard_value_nM", "pIC50"])
    work = work[work["standard_value_nM"] > 0].copy()

    # keep only sensible range (optional but common)
    work = work[(work["pIC50"] >= 3) & (work["pIC50"] <= 12)].copy()

    # de-duplicate:
    # prefer unique SMILES, keep the median pIC50 if multiple records
    work = (
        work.groupby("canonical_smiles", as_index=False)
        .agg(
            molecule_chembl_id=("molecule_chembl_id", "first"),
            pref_name=("pref_name", "first"),
            target_chembl_id=("target_chembl_id", "first"),
            target_pref_name=("target_pref_name", "first"),
            standard_type=("standard_type", "first"),
            n_records=("pIC50", "count"),
            pIC50=("pIC50", "median"),
            standard_value_nM=("standard_value_nM", "median"),
        )
    )

    
    return work