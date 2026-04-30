# Peptide NHM Screening

This directory is a clean standalone subset of the NHM work currently staged under `DL_for_Peptide/NHM_DL/`.

Despite the old `NHM_DL` name, this package is focused on NHM screening itself, not the downstream deep-learning training code.

## What This Contains

- `scripts/sequence_nhm_analysis.R`
  Main per-sequence NHM fitting script.
- `scripts/peptide_nhm_functions.R`
  Core ERGM/NHM helper functions used by the fitting pipeline.
- `scripts/config.R`
  NHM configuration file.
- `scripts/batch_random_analysis.sh`
  Batch submission helper for random sequence screening.
- `scripts/check_job_status.sh`
- `scripts/extract_failed_jobs.sh`
- `scripts/resubmit_failed_jobs.sh`
- `scripts/clean_submitted_jobs_log.sh`

## Included Results

- `data/nhm_monomer_data.csv`
  Combined NHM parameter table for monomer-state screening.
- `data/nhm_dimer_data.csv`
  Combined NHM parameter table for dimer-state screening.
- `results/nhm_analysis.db`
  Main SQLite database for NHM analysis outputs.
- `results/nhm_raw_data.db`
  Raw NHM data database.
- `results/nhm_distance_analysis.txt`
- `results/nhm_similarity_analysis.txt`

## What Is Intentionally Omitted

- Deep-learning training scripts and model-training result tables.
- MLflow-style run directories and model artifacts.
- Large per-job log directories.
- The full per-sequence `NHM_out/` CSV tree.

The combined `data/` tables and `results/` databases/text files are the compact outputs to keep under Git.

## Purpose

This package captures the NHM screening layer for peptide assembly networks:

- sequence-by-sequence NHM fitting
- monomer vs dimer screening outputs
- compact combined result tables
- core analysis databases

If this later becomes a dedicated NHM repository, this directory can serve as the repo root directly.
