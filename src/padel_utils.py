from __future__ import annotations

from pathlib import Path
import subprocess
import pandas as pd

import tempfile 
import shutil


def run_padel_pubchem_fps(
    smiles_path: Path,
    padel_dir: Path,
    out_csv: Path,
    java_xmx: str = "-Xmx2G",
) -> Path:
    """
    Runs PaDEL-Descriptor to compute PubChem fingerprints from a SMILES file.

    Parameters
    ----------
    smiles_path : Path
        A text file containing SMILES (one per line) OR SMILES + tab + name.
    padel_dir : Path
        Directory containing PaDEL-Descriptor.jar and PubchemFingerprinter.xml.
    out_csv : Path
        Path to write output CSV.
    java_xmx : str
        Java memory, e.g. "-Xmx2G" or "-Xmx4G".
    """
    jar = padel_dir / "PaDEL-Descriptor.jar"
    xml = padel_dir / "PubchemFingerprinter.xml"
    if not jar.exists():
        raise FileNotFoundError(f"Missing PaDEL jar: {jar}")
    if not xml.exists():
        raise FileNotFoundError(f"Missing PuChem XML: {xml}")
    if not smiles_path.exists():
        raise FileNotFoundError(f"Missing SMILES file: {smiles_path}")
    
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    # IMPORTANT:
    # PaDEL reads ALL .smi/.smiles/.txt inside -dir.
    # Your data/processed folder contains multiple smiles.txt files (DPP4 + insulin receptor),
    # so using smiles_path.parent would mix datasets.
    # Solution: copy ONLY the chosen smiles file into a temporary folder and run PaDEL there.
    
    with tempfile.TemporaryDirectory() as tmpdir:
        tmpdir_path = Path(tmpdir)
        tmp_smiles = tmpdir_path / smiles_path.name
        shutil.copy2(smiles_path, tmp_smiles)

        cmd = [
            "java",
            "-Xms2G",
            java_xmx,
            "-Djava.awt.headless=true",
            "-jar",
            str(jar),
            "-removesalt",
            "-standardizenitro",
            "-fingerprints",
            "-descriptortypes",
            str(xml),
            "-dir",
            str(tmpdir_path),
            "-file",
            str(out_csv),
        ]

        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                "PaDEL failed.\n"
                f"STDOUT:\n{proc.stdout}\n\nSTDERR:\n{proc.stderr}\n"
            )
        
        if not out_csv.exists():
            raise RuntimeError("PaDEL ran but output CSV was not created.")

        return out_csv



def load_padel_descriptors(out_csv: Path) -> pd.DataFrame:
    """
    Reads PaDEL output. Expect PubchemFP* columns plus a first 'Name' column (often).
    """
    return pd.read_csv(out_csv)

































