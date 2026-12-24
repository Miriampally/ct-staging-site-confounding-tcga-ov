@echo off
REM Edit the five paths below, then run from this folder in Command Prompt (Python 3.10+, venv active):
REM   pip install -r ..\requirements.txt
set REF_CSV=PATH\TO\stage19V5_25_9_FINAL_33_PATIENT_MODELING_READY_DATASET.csv
set V1_SUMMARY=PATH\TO\stage17V1_volume_summary.csv
set DICOM_ROOT=PATH\TO\TCGA-OV
set SERIES_CSV=..\data\series_choices.csv
set OUT=..\results

python ct_rebuild_unified.py --ref-csv "%REF_CSV%" --v1-summary "%V1_SUMMARY%" --dicom-root "%DICOM_ROOT%" --series-csv "%SERIES_CSV%" --mode spacing --out "%OUT%\spacing"
python ct_rebuild_unified.py --ref-csv "%REF_CSV%" --v1-summary "%V1_SUMMARY%" --dicom-root "%DICOM_ROOT%" --series-csv "%SERIES_CSV%" --mode fixed --out "%OUT%\fixed"

for %%M in (spacing fixed) do (
  pushd "%OUT%\%%M"
  python "%~dp0ct_confounding_checks.py" REBUILT_FEATURES_%%M.csv --perms 200
  python "%~dp0ct_within_site_checks.py" REBUILT_FEATURES_%%M.csv --perms 500
  popd
)
