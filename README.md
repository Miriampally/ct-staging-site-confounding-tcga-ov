[![DOI](https://zenodo.org/badge/github/1510092409.svg)](https://doi.org/10.5281/zenodo.25601491)

# CT stage prediction on TCGA-OV: site and processing confounding

Code and tables for the manuscript *A processing error and site imbalance created an apparent CT stage signal
in a small TCGA-OV cohort* (Miriampally VR, Neelapala AK).

## What this repository contains
- `scripts/ct_rebuild_unified.py` rebuilds all 33 patients' volumes with ONE pipeline (real voxel spacing, HU clip
  -1000 to 400, resampling to 3.0 x 1.5 x 1.5 mm (z,y,x), or a fixed 64x128x128 sensitivity version) and extracts the
  91 whole-volume features (feature code copied unchanged from the original V4.2 extractor).
- `scripts/ct_confounding_checks.py` site-only, geometry-only and feature-removal controls, label permutation, leave-one-patient-out.
- `scripts/ct_within_site_checks.py` within-site early-versus-advanced pair test.
- `scripts/list_series.py` lists the CT series of a patient (to choose a series UID).
- `scripts/run_all.bat` runs everything (edit the paths at the top).
- `data/series_choices.csv` the manually confirmed DICOM series for the four patients added at the 29-to-33 step.
- `results/` summary tables (see `results/README_results.md`).

## What is NOT included
- The original locked pipeline (Stage 17 to Stage 19 scripts) and the stored HU reconstructions of the 29 original patients.
  The rebuild starts from those stored reconstructions for the 29 original patients and from DICOM for the four added patients.
- CT images and clinical data: public from The Cancer Imaging Archive (TCGA-OV, doi:10.7937/K9/TCIA.2016.NDO1MDFQ)
  and the Genomic Data Commons. Download them yourself.
- The patient list and endpoint file (`..._MODELING_READY_DATASET.csv`) is an input to the scripts; add it under `data/` if you wish to share it.

## Known issues of the original pipeline (the reason for the rebuild)
1. Voxel spacing stored as (x,y,z) was applied as (z,y,x), producing wrong volume shapes.
2. Four added patients and six external patients were processed by a different script (fixed 64x128x128, different intensity range).

## Reproduce
Edit paths in `scripts/run_all.bat` and run it. Randomness: repeated stratified 5-fold CV with random_state=42; permutations are seeded in the scripts.

## Licence
Add a licence file of your choice before archiving (for example MIT for code).

## Citation
Cite the paper and the archived Zenodo version (DOI to be added).
