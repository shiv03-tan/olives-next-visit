#!/usr/bin/env bash
# Downloads the labels, builds the table and produces the paper results.
set -e
python -m pip install -q -r requirements.txt
python 00_download_labels.py
mkdir -p work
python 01_match_visits_and_weeks.py "$(cat labels_path.txt)" work
python 02_build_table.py work
python 03_paper_results.py olives_eye_visit_table.csv
python 04_robustness.py olives_eye_visit_table.csv
