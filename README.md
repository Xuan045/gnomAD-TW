# gnomAD-TW

This repository contains the analysis scripts and pipeline for performing gnomAD-style Quality Control (QC) on genomic data (specifically for the Taiwan Biobank / TWB cohort) using [Hail](https://hail.is/).

## Overview

The pipeline processes raw genomic variant data (GVCFs/VDS) and performs rigorous sample-level and variant-level quality control, including sex inference, hard filtering, relatedness inference, PCA, ancestry assignment, and outlier filtering, ultimately generating a clean dataset ready for downstream association studies.

## Pipeline Steps

The workflow is orchestrated primarily by `00_run_hail.sh` via SLURM and consists of the following steps:

- **Step 1: Data Ingestion (`01_create_vds.py`)**
  Combines multiple GVCFs or existing Variant Datasets (VDSes) into a unified dataset.
- **Step 2: Sex Inference (`02_sex_infer.py`, `02_sex_plot.py`)**
  Infers biological sex based on coverage and heterozygosity on sex chromosomes and generates visualizations.
- **Step 3: Sample Hard Filtering (`03_sample_hard_filtering.py`)**
  Filters samples based on poor quality metrics (call rate, DP, GQ, etc.) to ensure high sample quality.
- **Step 4: Generate QC MatrixTable (`04_generate_mt_qc.py`)**
  Subsets the dataset to high-quality variants (e.g., matching gnomAD high-quality sites) for subsequent QC steps.
- **Step 5: LD Pruning (`05_ld_pruning_by_chr.py`)**
  Performs linkage disequilibrium (LD) pruning per chromosome to obtain a set of independent variants.
- **Step 6: Relatedness Inference (`06_relatedness_inference.py`, `06_pc_relate_tuning.ipynb`)**
  Identifies related individuals using methods like KING or PC-Relate to handle population structure and relatedness.
- **Step 7: PCA (`07_plot_pca.py`, `07_plink_pca.sh`)**
  Runs Principal Component Analysis (PCA) to capture population structure.
- **Step 8: Genetic Ancestry (`08_gen_anc_rf.py`)**
  Trains a Random Forest classifier to assign genetic ancestry based on PCA components.
- **Step 9: Outlier Filtering (`09_outlier_filtering.py`)**
  Removes outliers from the dataset based on ancestry and other metrics.
- **Step 10: Final Table Generation (`10_generate_final_table.py`)**
  Generates the final, fully QC'd sample table for release and downstream analysis.

## Repository Structure

- `*.py`: Hail/Python scripts for individual QC steps.
- `*.sh`: SLURM submission wrappers.
- `environment.yml`: Conda environment specification.
- `resources/`: Contains utility functions (`utils.py`) and versioned resource path management (`twb_versioned_resources.py`).
- `archive_scripts/`: Older, archived scripts for reference.
- `TWB1492_metadata/`: Scripts related to compiling and extracting metadata.

## Environment Setup

An `environment.yml` is provided to set up the necessary conda environment. For specific notes on setting up Hail on Taiwania 3, please refer to `hail_setup_on_taiwania3.md`.

```bash
conda env create -f environment.yml
conda activate hail_qc_env
```

## Usage

To run the full pipeline, edit `00_run_hail.sh` to configure SLURM parameters and toggle the appropriate steps, then submit the job:

```bash
sbatch 00_run_hail.sh
```
