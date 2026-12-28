# Depot-Specific Genomic Decomposition of Adiposity and Atrial Fibrillation

Analysis and figure-generation code accompanying the manuscript:

> **Depot-specific genomic decomposition separates central adiposity from intrinsic left atrial appendage genetics in atrial fibrillation**  
> Zhao Z, Liu M, Song Y, Zheng X, Shi Y*  
> *Department of Cardiology & Department of Ultrasound, The Second Hospital of Jilin University, Changchun, China*

## Overview

This repository provides the reproducible R and Python pipeline integrating six European anthropometric and MRI-quantified regional adipose depot GWAS with two non-overlapping European atrial fibrillation (AF) cohorts (Primary AF: Yuan et al. 2025, EUR excluding UK Biobank, `GCST90624413`; Replication AF: FinnGen Release 13 `I9_AF`) and two human left atrial appendage (LAA) cis-eQTL cohorts (CTSN EUR and Harbin EAS; Leblanc et al. 2024).

## Repository Structure

```
scripts/
  00_harmonize_phase1b.py                   # Harmonise 8 primary EUR GWAS to GRCh38 HapMap3 SNPs
  00b_sentinel_check.py                     # Verify effect-allele orientation on canonical sentinels
  01_phase1_ldsc_cfa.R                      # Multivariable LDSC, CFA (M1/M2a), and structural SEM
  02_phase2_gwas_by_subtraction.R           # Genome-wide GWAS-by-subtraction + 500-SNP userGWAS check
  03_phase2_variant_mediation_replication.R # 427-locus mediation decomposition & FinnGen R13 replication
  04_phase2_laa_coloc.R                     # CTSN (EUR) & Harbin (EAS) LAA cis-eQTL coloc.abf (±500/±100 kb)
  05a_harmonize_sex_strat.py                # Harmonise 14 UKB sex-stratified GWAS
  05_phase2b_sex_stratified_ldsc.R          # Exploratory sex-stratified LDSC & Genomic SEM
  06_phase2b_pathway_druggability.py        # g:Profiler GO enrichment & Open Targets v4 GraphQL druggability
  06b_build_master_metrics.py               # Build locked master_metrics.json with 16 consistency assertions
  07_phase3_figures.R                       # Publication-grade R figures (Figs. 1–5)
results/
  master_metrics.json                       # Single-source locked summary metrics
  reference_verification.json               # Bibliographic verification log
  *.csv                                     # Aggregate summary tables (no individual-level data)
figures/
  Fig1–Fig5 (.png)                          # Rendered main figures
```

## Software Requirements

- **R (>= 4.3)**: `GenomicSEM`, `data.table`, `coloc`, `ggplot2`, `patchwork`, `ggrepel`, `scales`, `RColorBrewer`, `jsonlite`
- **Python (>= 3.10)**: `pandas`, `numpy`
- **PLINK v1.9**: LD clumping against 1000 Genomes Phase 3 EUR reference

## Reproduction Order

1. Download public GWAS summary statistics listed in the manuscript Data Availability section into `raw/`.
2. Run `scripts/00_harmonize_phase1b.py` and `scripts/00b_sentinel_check.py`.
3. Run `scripts/01_phase1_ldsc_cfa.R` through `scripts/04_phase2_laa_coloc.R`.
4. Run `scripts/05a_harmonize_sex_strat.py`, `scripts/05_phase2b_sex_stratified_ldsc.R`, and `scripts/06_phase2b_pathway_druggability.py`.
5. Run `scripts/06b_build_master_metrics.py` and `scripts/07_phase3_figures.R`.

## Data Privacy & Licence

No individual-level data or raw GWAS files are included in this repository. All code is released under the MIT Licence (see `LICENSE`).
