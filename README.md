# Next-visit forecasting on OLIVES

Code for testing whether next-visit central subfield thickness (CST) and best-corrected visual acuity (BCVA) can be predicted better than by assuming no change, within a pooled cohort and across the PRIME and TREX-DME trials.

Work in progress. Results have not been peer reviewed.

## Run

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
python 03_paper_results.py olives_eye_visit_table.csv
```

No GPU is needed. Results are saved in `paper_results`.

## Files

| File | Purpose |
|---|---|
| `01_match_visits_and_weeks.py` | Links OLIVES image visits to trial sheets and recovers visit weeks (to be added) |
| `02_table_and_baselines.py` | Builds the eye-visit table and the first baselines (to be added) |
| `olives_eye_visit_table.csv` | One row per eye per visit, with patient-grouped folds (to be added) |
| `03_paper_results.py` | Pooled, stability and cross-trial results with patient-level confidence intervals |

## Data

The eye-visit table is derived from the clinical labels of the [OLIVES dataset](https://zenodo.org/records/7105232) (CC BY 4.0). Visit weeks, next-visit targets and folds were added. Please cite:

Prabhushankar M, Kokilepersaud K, Logan Y, Trejo Corona S, AlRegib G, Wykoff C. OLIVES Dataset: Ophthalmic Labels for Investigating Visual Eye Semantics. NeurIPS Datasets and Benchmarks, 2022.
