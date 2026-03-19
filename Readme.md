# End-to-End Diabetes Drug Discovery and Repurposing Pipeline

*A reproducible bioinformatics and machine learning workflow using ChEMBL, PaDEL, Random Forest, and Streamlit.*

![License](https://img.shields.io/badge/license-MIT-blue)![Python](https://img.shields.io/badge/made%20with-Python-3776AB)![Machine Learning](https://img.shields.io/badge/ML-RandomForest-orange)![Cheminformatics](https://img.shields.io/badge/Cheminformatics-PaDEL-green)![Data Source](https://img.shields.io/badge/Data-ChEMBL-red)![App](https://img.shields.io/badge/Streamlit-App-FF4B4B)![Status](https://img.shields.io/badge/status-Complete-brightgreen)

## Core Question

Can known bioactivity data and machine learning be combined to identify non-diabetes compounds with strong potential against diabetes-relevant targets?

##  What This Project Does

1. Identifies `high-value` diabetes-related molecular targets from ChEMBL
2. Retrieves and cleans quantitative bioactivity data for a selected target
3. Generates molecular fingerprints and trains a machine learning model to predict `pIC50`
4. Filters out known diabetes drugs to focus on true repurposing opportunities
5. Ranks promising compounds using both `experimental evidence and model predictions`
6. Presents results through a `reproducible artifact pipeline` and Streamlit dashboard

##  Why This Project Is Strong

- Clear biological and pharmacological motivation
- Real translational relevance for drug repurposing
- Combines cheminformatics, machine learning, and data engineering
- Uses reproducible artifact-based workflow design
- Moves beyond prediction into decision-oriented candidate ranking
- Demonstrates an end-to-end portfolio-ready scientific pipeline



##  Project Introduction

This project presents an end-to-end computational drug discovery and repurposing pipeline focused on diabetes-related targets using data from the ChEMBL database. It begins by identifying therapeutically relevant targets linked to diabetes drugs, then builds a clean quantitative bioactivity dataset, generates molecular fingerprints, trains a machine learning model to predict bioactivity, and finally ranks promising repurposing candidates.

The workflow is designed to be modular, reproducible, and artifact-based, with each stage producing reusable outputs for downstream analysis and Streamlit integration. Together, these components demonstrate how cheminformatics, machine learning, and data engineering can be combined into a practical portfolio project for bioactivity modeling and candidate discovery.

##  Key Features

- End-to-end diabetes drug discovery pipeline
- ChEMBL-based target and bioactivity data retrieval
- Molecular fingerprint generation using PaDEL
- Random Forest bioactivity prediction model
- Repurposing candidate ranking workflow
- Streamlit interface for interactive exploration
- Reproducible artifact-based architecture

##  Project Pipeline

```text
[ChEMBL Database]
        │
        ▼
[Part 1: Target Mapping]
        │
        ▼
[Part 2: Bioactivity Dataset]
        │
        ▼
[Part 3: Fingerprints + ML Model]
        │
        ▼
[Part 4: Repurposing Candidates]
        │
        ▼
[Streamlit Dashboard]
```

# Part 1 — Target Mapping (Diabetes Drugs → Targets)

## 🎯 Objective

Build the **foundation dataset** for a diabetes drug discovery pipeline by:

1. Identifying diabetes-related drugs from **ChEMBL**
2. **Mapping** drugs to their known molecular targets
3. **Ranking** targets by number of associated diabetes drugs
4. Saving all outputs as reusable research artifacts

This forms the base layer for:

* Bioactivity modeling (**Part 2**)
* Machine learning prediction (**Part 3**)
* Drug repurposing analysis (**Part 4**)

---

# Data Source

All data is retrieved from:

**ChEMBL Database**

Accessed using:

```
chembl_webresource_client
```

Drug selection strategy:

* Primary attempt: ATC class `A10` (Drugs used in diabetes)
* Fallback: Indication keyword search (`"diabetes"`)

---

#  Project Structure (Relevant to Part 1)

```
diabetes-chembl-project/
│
├── notebooks/
│   └── 01_target_mapping.ipynb
│
├── src/
│   ├── chembl_utils.py
│   └── io_utils.py
│
├── data/
│   └── processed/
│       ├── drugs_diabetes.csv
│       └── drug_target_links.csv
│
├── results/
│   ├── tables/
│   │   └── top_targets.csv
│   └── figures/
│       └── top_targets_bar.png (optional)
│
└── app/
    └── pages/
        └── 1_Target_Mapping.py

```

---

#  Workflow

## Step 1 — Retrieve Diabetes Drugs

Pull molecules from ChEMBL that are indicated for diabetes.

Output:

```bash
data/processed/drugs_diabetes.csv
```

Columns include:

* `molecule_chembl_id`
* `pref_name`
* `max_phase`
* `molecule_type`

---

## Step 2 — Map Drugs to Targets

For each diabetes drug:

* Retrieve mechanism-of-action records
* Extract target information
* Merge drug-target relationships

Output:

```bash
data/processed/drug_target_links.csv
```

Columns include:

* `molecule_chembl_id`
* `drug_pref_name`
* `target_chembl_id`
* `target_pref_name`
* `mechanism_of_action`
* `action_type`
* `organism`

---

## Step 3 — Identify Top Targets

Rank targets by number of unique diabetes drugs linked to them.

Output:

```bash
results/tables/top_targets.csv
```

Columns:

* `target_chembl_id`
* `target_pref_name`
* `n_unique_drugs`

Optional figure:

```bash
results/figures/top_targets_bar.png
```

---

#  Streamlit Integration

Run the app from the project root:

```bash
streamlit run app/Home.py
```

Navigate to:

**"1_Target_Mapping"**

The page displays:

* Top targets table
* Bar chart (if generated)
* Download buttons for all artifacts

If artifacts are missing, run:

```python
notebooks/01_target_mapping.ipynb
```

---

#  Why This Matters

This step transforms raw ChEMBL data into a structured, reusable dataset.

It establishes:

* The most pharmacologically relevant targets in diabetes
* A target ranking justified by real drug evidence
* A clean artifact pipeline for downstream modeling

This prevents:

* **Repeated API calls**
* **Streamlit timeout issues**
* Unstructured notebook-only workflows

---

# Reproducibility

To recreate Part 1 outputs:

1. Activate environment:

```bash
   conda activate diabetes-chembl
```
2. Run:

```bash
   notebooks/01_target_mapping.ipynb
```
3. Confirm the following files exist:

```bash
   data/processed/drugs_diabetes.csv
   data/processed/drug_target_links.csv
   results/tables/top_targets.csv
```



# Part 2 — Target Bioactivity Dataset Construction

## Objective

Construct a **clean, modeling-ready bioactivity dataset** for a selected diabetes-relevant target using ChEMBL.

This stage transforms:

**Drug → Target mapping (Part 1)**

into

**Quantitative activity data (IC50/Ki → pIC50)**

It prepares the dataset required for:

* Molecular descriptor generation (**Part 3**)
* Machine learning modeling
* Drug repurposing analysis

---

#  Conceptual Role in the Pipeline


- **Part 1** → Identify high-value targets
- **Part 2** → Build quantitative bioactivity dataset
- **Part 3** → Generate fingerprints + train ML model
- **Part 4** → Identify repurposing candidates


`Part 2` is the  **bridge between mapping and modeling** .

---

#  Inputs

From `Part 1`:

```python
data/processed/target_choice.json
```

Example:

```
{
"target_chembl_id":"CHEMBL284",
"target_pref_name": "Dipeptidyl peptidase 4"
}
```

---

#  Outputs (Artifacts)

Saved to: `data/processed/`

Files generated:

- `_bioactivity_raw.csv`
- `_bioactivity_clean.csv`
- `_smiles.txt`

Example:

- dipeptidyl_peptidase_4_bioactivity_raw.csv
- dipeptidyl_peptidase_4_bioactivity_clean.csv
- dipeptidyl_peptidase_4_smiles.txt

---

#  Data Generation Script

##  `run_part2_bioactivity.py`

This script is  **not Streamlit** .

It is a **data generation engine** that produces the artifacts used by:

* `Streamlit Page 2`
* `Part 3 ML modeling`
* `Part 4 repurposing`

---

##  Script Location

```python
src/run_part2_bioactivity.py
```

---

##  How To Run

From project root:

```python
conda activate diabetes-chembl
python src/run_part2_bioactivity.py
```

---

##  What The Script Does

### 1️. Reads Target Selection

```
target_choice.json
```

Determines:

* `target_chembl_id`
* `target_pref_name`

Creates filename-safe slug:

```
dipeptidyl_peptidase_4
```

---

### 2. Fetches Raw Bioactivity Data

Calls:

```
fetch_target_activities()
```

Retrieves from ChEMBL:

* **IC50 values**
* **Ki values**
* **canonical SMILES**
* **molecule IDs**

Saves:

```
bioactivity_raw.csv
```

Example:

```
rows:6456
```

###  3. Cleans the Dataset

Calls:

```
clean_bioactivity_df()
```

This performs:

* Unit normalization → `nM`
* `pIC50` calculation
* Removal of missing `SMILES`
* Removal of invalid `values`
* Deduplication by `SMILES`
* `Median aggregation` for duplicates
* `Reasonable pIC50` range filtering

Saves:

```
bioactivity_raw.csv
```

Example:

```
rows:5204
```

This dataset is  **model-ready** .

---

###  4. Exports SMILES File

Creates:

```
_smiles.txt
```

Format:

```
- SMILES1
- SMILES2
- SMILES3
...
```

This file is used later for:

* `RDKit descriptors`
* `PaDEL fingerprint generation`
* `ML feature construction`

---

#  Architecture Philosophy

This script follows the  **Artifact Rule** :

> Each stage produces small, stable files that downstream stages consume.

This prevents:

* Repeated API calls
* Streamlit timeouts
* Slow deployments
* Cloud execution failures

---

#  Streamlit Integration

Streamlit Page 2:

```bash
app/pages/2_Target_Bioactivity.py
```

This page:

* Reads saved artifacts
* Displays dataset preview
* Shows row counts
* Provides download buttons

It **does not** call ChEMBL directly.

---

#  Reproducibility

To regenerate the dataset:

```bash
python src/run_part2_bioactivity.py
```

Confirm existence of:

```bash
data/processed/_bioactivity_raw.csv
data/processed/_bioactivity_clean.csv
data/processed/_smiles.txt
```

Then run:

```bash
streamlit run app/Home.py
```

---

# 📊 Example Dataset Summary (DPP4)
```
| Stage                  | Rows   |
| ---------------------- | ------ |
| Raw ChEMBL records     | ~6,400 |
| Clean modeling dataset | ~5,200 |
| Unique SMILES          | ~5,000 |
```



#  Part 3 — Fingerprints + Machine Learning

## 🎯 Objective

Train a machine learning model that predicts **bioactivity (`pIC50`)** from molecular structure using **PubChem fingerprints** generated by  **PaDEL-Descriptor** .

This stage converts the clean bioactivity dataset from Part 2 into a **predictive model** that can later be used in the Streamlit app for compound activity prediction.

It prepares the project for:

* interactive prediction in Streamlit
* artifact-based reproducible model training
* downstream repurposing analysis in Part 4

---

#  Conceptual Role in the Pipeline


- Part 1 → Identify high-value targets
- Part 2 → Build quantitative bioactivity dataset
- Part 3 → Generate fingerprints + train ML model
- Part 4 → Identify repurposing candidates


Part 3 is the **predictive modeling layer** of the pipeline.

---

#  Inputs

From Part 2:

```bash
data/processed/target_choice.json
data/processed/_bioactivity_clean.csv
data/processed/_smiles.txt
```

Example:

```bash
data/processed/dipeptidyl_peptidase_4_bioactivity_clean.csv
data/processed/dipeptidyl_peptidase_4_smiles.txt
```

---

# Outputs (Artifacts)

Saved to:

```bash
data/processed/
results/models/
results/tables/
```

Files generated:

```bash
data/processed/<slug>_descriptors_output.csv
data/processed/<slug>_ml_dataset.csv
results/models/<slug>_model.pkl
results/tables/descriptor_list.csv
results/tables/<slug>_metrics.json
```

Example:

```bash
data/processed/dipeptidyl_peptidase_4_descriptors_output.csv
data/processed/dipeptidyl_peptidase_4_ml_dataset.csv
results/models/dipeptidyl_peptidase_4_model.pkl
results/tables/descriptor_list.csv
results/tables/dipeptidyl_peptidase_4_metrics.json
```

#  Data Generation Script

##  `run_part3_train_model.py`

This script is  **not Streamlit** .

It is the **training engine** that:

* generates **PubChem** fingerprints with **PaDEL**
* merges fingerprints with `pIC50`
* trains the machine learning model
* evaluates performance
* saves model artifacts

---

## Script Location

```bash
src/run_part3_train_model.py
```

## How To Run

From project root:

```bash
conda activate diabetes-chembl
python src/run_part3_train_model.py
```

# What The Script Does

### 1️. Reads Target Selection

It loads:

```bash
data/processed/target_choice.json
```

This determines:

* `target_chembl_id`
* `target_pref_name`

It then creates a filename-safe slug such as:

```bash
dipeptidyl_peptidase_4
```

### 2️. Loads the Clean Bioactivity Dataset

It reads:

```bash
data/processed/<slug>_bioactivity_clean.csv
```

This dataset already includes:

* cleaned activity values
* deduplicated SMILES
* computed `pIC50`

This becomes the **label source** for machine learning.

---

### 3️. Generates PubChem Fingerprints Using PaDEL

The script calls:

```bash
run_padel_pubchem_fps()
```

from:

```bash
src/padel_utils.py
```

Using:

```bash
PaDEL-Descriptor/PaDEL-Descriptor.jar
PaDEL-Descriptor/PubchemFingerprinter.xml
```

Input:

```bash
data/processed/_smiles.txt
```

Output:

```bash
data/processed/_descriptors_output.csv
```

This file contains molecular fingerprint features such as:

```bash
PubchemFP3
PubchemFP12
PubchemFP13
...
PubchemFP824
```

These are binary structural indicators used as model features.

### 4️. Merges Fingerprints with Bioactivity Labels

The script merges:

* PaDEL descriptor output
* clean bioactivity table

to produce a modeling dataset containing:

* `canonical_smiles`
* `pIC50`
* `PubchemFP*` fingerprint columns

This merged dataset is saved as:

```bash
data/processed/_ml_dataset.csv
```

### 5️. Builds the Feature Matrix

The model uses only columns beginning with:

```bash
PubchemFP
```

These become the feature matrix `X`.

The prediction target is:

```bash
pIC50
```

This becomes the label vector `y`.

### 6️. Trains the Machine Learning Model

The script calls:

```bash
train_regression_model()
```

from:

```bash
src/ml_utils.py
```

Current baseline model:

```bash
RandomForestRegressor
```

The dataset is split into `train/test` subsets, and the model is evaluated on held-out data.

---

### 7️. Evaluates Model Performance

The training script saves performance metrics such as:

* `r2`
* `mae`
* `rmse`
* `number of samples`
* `number of features`
* `test size`
* `random state`

Saved as:

```bash
results/tables/<slug>_metrics.json
```

Example:

```bash
{
   "n_samples": 5000,
   "n_features": 881,
   "test_size": 0.2,
   "random_state": 42,
   "r2": 0.71,
   "mae": 0.42,
   "rmse": 0.58
}
```

### 8️. Saves the Final Model

The trained model is saved as:

```bash
results/models/model.pkl
```

Example:

```bash
results/models/dipeptidyl_peptidase_4_model.pkl
```

This is the model loaded later by the Streamlit predictor page.

---

### 9️. Saves `descriptor_list.csv`

The script saves the exact feature columns used during training:

```bash
results/tables/descriptor_list.csv
```

This is critical because prediction-time data must match the same feature columns used during training.

This follows the same architecture used in the  **Data Professor bioactivity prediction app** .

---

#  Architecture Philosophy

This stage also follows the  **Artifact Rule** :

> Each stage performs heavy computation once, saves stable files, and downstream pages only load those saved artifacts.

This prevents:

* retraining every time Streamlit runs
* repeated PaDEL computation during app startup
* inconsistent feature definitions
* deployment instability

---

#  Streamlit Integration

Streamlit Page 3:

```bash
app/pages/3_ML_Predictor.py
```

This page:

* reads the saved trained model
* loads `descriptor_list.csv`
* accepts uploaded SMILES from the user
* runs PaDEL on the uploaded molecules
* subsets descriptor columns to match training
* predicts `pIC50`
* displays and exports prediction results

It  **does not train the model** .

Training is intentionally separated from the UI.

---

#  Reproducibility

To regenerate the model artifacts:

```bash
python src/run_part3_train_model.py
```

Confirm existence of:

```bash
data/processed/_descriptors_output.csv
data/processed/ml_dataset.csv
results/models/model.pkl
results/tables/descriptor_list.csv
results/tables/metrics.json
```

Then run:

```bash
streamlit run app/Home.py
```

Navigate to:

**"3_ML_Predictor"**

---

# 📊 Example Modeling Summary

| Stage              | Output                                |
| ------------------ | ------------------------------------- |
| Input molecules    | Clean target bioactivity compounds    |
| Features           | PubChem fingerprints (`PubchemFP*`) |
| Label              | `pIC50`                             |
| Model              | Random Forest Regressor               |
| Saved model        | `<slug>_model.pkl`                  |
| Saved metrics      | `<slug>_metrics.json`               |
| Saved feature list | `descriptor_list.csv`               |






#  Part 4 — Drug Repurposing Analysis

##  Objective

Identify **potential drug repurposing candidates** for diabetes by combining:

* experimental bioactivity data (Part 2)
* machine learning predictions (Part 3)
* known diabetes drugs (Part 1)

This stage moves the project from:

**prediction → candidate discovery**

It produces a ranked list of compounds that:

* are **active against a diabetes-relevant target**
* are **NOT already known diabetes drugs**
* show **strong predicted + experimental activity**

---

# 🧠 Conceptual Role in the Pipeline

- Part 1 → Identify high-value targets
- Part 2 → Build quantitative bioactivity dataset
- Part 3 → Train ML model
- Part 4 → Identify repurposing candidates


Part 4 is the **decision-making layer** of the pipeline.

---

#  Inputs

From previous parts:

```bash
data/processed/target_choice.json
data/processed/_bioactivity_clean.csv
data/processed/drugs_diabetes.csv

results/models/_model.pkl
results/tables/descriptor_list.csv
```


#  Outputs (Artifacts)

Saved to:
```bash
results/tables/
```




Files generated:

```bash
repurposing_candidates.csv
repurposing_top20.csv
```


Optional intermediate:
```bash
data/processed/_repurposing_descriptors.csv
```




#  Data Generation Script

##  `run_part4_repurposing.py`

This script is  **not Streamlit** .

It is the **candidate discovery engine** that:

* filters strong compounds
* removes known diabetes drugs
* generates fingerprints with PaDEL
* predicts activity using the trained model
* ranks compounds by a combined score
* saves final candidate lists

---

##  Script Location
```bash
src/run_part4_repurposing.py
```


##  How To Run

From project root:
```bash
conda activate diabetes-chembl
python -m src.run_part4_repurposing
```




#  What The Script Does

### 1️. Loads Target and Dataset

Reads:
```bash
target_choice.json
_bioactivity_clean.csv
```

This provides:

* SMILES
* experimental `pIC50`

---

### 2️. Filters Strong Compounds

Applies:
```bash
pIC50 ≥ 6
```


This ensures only **meaningful biological activity** is considered.

---

### 3️. Removes Known Diabetes Drugs

Uses:
```bash
data/processed/drugs_diabetes.csv
```


to exclude compounds already used for diabetes.

This step is critical for true  **repurposing discovery** .

---

### 4️. Generates Fingerprints (PaDEL)

Creates a temporary `.smi` file:
```bash
SMILESID
```


Then runs:
```bash
run_padel_pubchem_fps(...)
```


Output:
```bash
_repurposing_descriptors.csv
```


---

### 5️. Aligns Features with Training

Loads:
```bash
results/tables/descriptor_list.csv
```


Important design detail:

* descriptors are stored as **column names**
* NOT as a "descriptor" column

Correct usage:
```bash
descriptor_list=list(pd.read_csv(descriptor_list_path).columns)
```


This ensures:
```bash
prediction features == training features
```



### 6️. Loads Trained Model
```bash
results/models/_model.pkl
```


This is the model trained in Part 3.

---

### 7️. Predicts Bioactivity

Generates:
```bash
predicted_pIC50
```


for each candidate molecule.

---

### 8️. Computes Candidate Score

Combines:
```bash
candidate_score =
    0.7 × predicted_pIC50
  + 0.3 × experimental pIC50
```

This balances:

* model prediction (generalization)
* experimental evidence (ground truth)

---

### 9️. Ranks Candidates

Sorts compounds by:
```bash
candidate_score (descending)
```


Adds:
```bash
rank = 1, 2, 3, ...
```



### 10. Saves Results

Full dataset:
```bash
repurposing_candidates.csv
```


Top shortlist:
```bash
repurposing_top20.csv
```


# Architecture Philosophy

This stage follows the  **Artifact Rule** :

> Heavy computation is done once → saved → reused by Streamlit

This ensures:

* fast app performance
* no repeated PaDEL execution
* no model reloading issues
* reproducible candidate rankings

---

#  Streamlit Integration

Streamlit Page 4:
```bash
app/pages/4_Repurposing.py
```


This page:

* loads saved candidate files
* displays top 20 candidates
* shows full ranked dataset
* allows CSV download

It  **does not perform computation** .

---

#  Reproducibility

To regenerate candidates:
```bash
python -m src.run_part4_repurposing
```


Confirm existence of:
```bash
results/tables/repurposing_candidates.csv
results/tables/repurposing_top20.csv
```


Then run:
```bash
streamlit run app/Home.py
```


Navigate to:

**"4_Repurposing"**

---

# 📊 Example Output

```
| Rank | Compound   | Experimental pIC50 | Predicted pIC50 | Score |
| ---- | ---------- | ------------------ | --------------- | ----- |
| 1    | CHEMBLXXXX | 7.1                | 8.0             | 7.73  |
| 2    | CHEMBLXXXX | 6.8                | 7.9             | 7.49  |
| ...  | ...        | ...                | ...             | ...   |
```

