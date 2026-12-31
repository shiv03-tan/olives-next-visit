# Next-visit forecasting on OLIVES

Code for testing whether next-visit central subfield thickness (CST) and best-corrected visual acuity (BCVA) can be predicted better than by assuming no change, within a pooled cohort and across the PRIME and TREX-DME trials.

Work in progress. Results have not been peer reviewed.

## Run

```bash
bash run_all.sh
```

This installs the packages, downloads the OLIVES labels (6.3 MB), builds the eye-visit table and saves the results in `paper_results`. No GPU or images are needed.

## Files

| File | Purpose |
|---|---|
| `00_download_labels.py` | Downloads and checks the OLIVES labels |
| `01_match_visits_and_weeks.py` | Links image visits to trial sheets and recovers visit weeks |
| `02_build_table.py` | Builds the eye-visit table, with next-visit targets and patient-grouped folds |
| `03_paper_results.py` | Pooled, stability and cross-trial results with patient-level confidence intervals |
| `04_robustness.py` | Checks the unstable-eye result against simple baselines and other thresholds |

## Data

The eye-visit table is derived from the clinical labels of the [OLIVES dataset](https://zenodo.org/records/7105232) (CC BY 4.0). Visit weeks, next-visit targets and folds were added. One visit with an impossible date in the source spreadsheet has its week set to missing. Please cite:

Prabhushankar M, Kokilepersaud K, Logan Y, Trejo Corona S, AlRegib G, Wykoff C. OLIVES Dataset: Ophthalmic Labels for Investigating Visual Eye Semantics. NeurIPS Datasets and Benchmarks, 2022.
