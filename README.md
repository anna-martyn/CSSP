# CSSP – root microbiome analysis

This repository contains all scripts and processed data required to reproduce the statistical analyses and figures of the paper:

**The common symbiosis pathway controls plant root microbiomes in a host-specific manner**

Martyn, A., Jensen, I. T., et al. (in revision). Preprint available on [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.05.08.723321v1).

## Overview

We studied how mutations in the common symbiosis signalling pathway (CSSP; *symrk*, *ccamk*, *nsp1*, *nsp2*) affect root-associated bacterial communities in *Lotus japonicus* and *Hordeum vulgare*. The repository covers three experimental parts:

1. **Soil experiments** – wild-type and CSSP mutants grown in three soils from the Askov long-term fertilisation experiment (NPK, PK, UF).
2. **Root exudates** – non-targeted LC-MS/MS of root exudates from wild-type and CSSP mutants grown under microbe-free conditions.
3. **SynCom experiments** – reconstitution experiments with host-derived bacterial culture collections (Lotus and Hordeum SynComs).

## Repository structure

| Folder | Content |
|---|---|
| `0_files/` | Shared files (e.g. colour definitions for bacterial orders) |
| `1_soil/` | Soil experiments: pre-processing (`0_preprocessing`), input data (`1_data`), rarefaction, bulk soil (Fig. 1), wild-type (Fig. 2, Fig. S1), soil-type prediction (Fig. 3, Tables S2, S3), CSSP mutants (Fig. 4, Fig. S2–S4, Table S4) and bacterial load (Fig. S5) |
| `2_rootexudates/` | Root exudate analyses: MZmine batch files (`0_settings`), input data, background filtering, PCA, genotype effects (Tobit and two-part models), pathway, volcano and bubble plots, QC (Fig. 5, Fig. S6, S11, S12, Tables S5–S9) |
| `3_syncoms/` | SynCom experiments for Lotus and Hordeum: pre-processing, input data, shoot fresh weight, nodule counts, rarefaction, alpha and beta diversity, order-level analyses, differential abundance and bacterial load (Fig. 6, Fig. S7–S9, Tables S12, S13) |
| `4_rarefaction_curves/` | Rarefaction curves for all amplicon datasets (Fig. S10) |
| `5_all_figures/` | Final main and supplementary figures (SVG) |
| `6_other_suppl_tables/` | Remaining supplementary tables (Tables S10, S11, S14, S15) |

Folders and scripts are numbered in the order in which they should be run. Unnumbered scripts are either the only script in their folder or contain helper functions that are sourced by other scripts (e.g. `Structural_zeros.R`, `Tobit_function.R`). Exception: in `3_syncoms/3_final_figures/`, the `Combined_*.R` scripts need to be run before the figure scripts. Output is saved in sub-folders named `1_rds_files`, `2_figures` and `3_tables` (or `Results`), and supplementary tables in the respective `suppl_tables` folders.

## Pre-processing

Amplicon data were processed with QIIME 2 (DADA2 denoising). Shell scripts and a step-by-step description (`.docx`) are provided in the `0_preprocessing` folders of each dataset. For SynCom datasets, ASVs were matched to the 16S rRNA V5-V7 sequences of the SynCom members; only matched ASVs were used for all downstream analyses.

## Requirements

All analyses were performed in R (version 4.5.2). A full list of R packages and versions is provided in Table S15 (`6_other_suppl_tables/Table_S15_packages_info.xlsx`).

Scripts set the working directory to their own location using `rstudioapi`, and should therefore be run from RStudio. Paths within the repository are relative, so the folder structure should be kept as is.

## Data availability

- 16S rRNA amplicon raw data: NCBI Sequence Read Archive, BioProject [PRJNA1483402](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1483402)
- LC-MS/MS raw data, MZmine and SIRIUS project files: MassIVE, [MSV000102266](https://doi.org/10.25345/C5GX45829) (Lotus) and [MSV000102269](https://doi.org/10.25345/C53N20T9V) (Hordeum)

## Citation

If you use code or data from this repository, please cite the paper (citation will be updated upon publication).