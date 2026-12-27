
## Extended cohort (56 patients) - added Dec 2026
23 further TCGA-OV patients (sites 09, 61, OY) were added; see `data/series_choices_extended.csv` (series chosen by rule, not manual review; the 4 earlier-added patients are included so one DICOM root can be used).
Scripts: `tcga_ov_census.py` (who has CT + FIGO stage), `pick_series.py`, `download_series.py`.
Results: `results/extended56/results_summary_56.csv`, `results/extended56/within_site_summary_56.csv`.
Run: `python ct_rebuild_unified.py --ref-csv <33 csv> --v1-summary <summary> --dicom-root <folder with all DICOM> --series-csv ../data/series_choices_extended.csv --mode spacing --out out56\spacing`
