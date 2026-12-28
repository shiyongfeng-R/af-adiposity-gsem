# Genomic Decomposition of Adiposity-Related and Adiposity-Independent Genetic Architecture in Atrial Fibrillation

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Reproducible analysis scripts, figure-generation code, and aggregate summary tables accompanying:

> **Genomic decomposition of adiposity-related and adiposity-independent genetic architecture in atrial fibrillation**  
> Zhuo Zhao, Meijia Liu, Yihang Song, Xin Zheng, Yongfeng Shi*  
> Department of Cardiology & Department of Ultrasound, The Second Hospital of Jilin University, Changchun, China.  
> *Correspondence: Yongfeng Shi, MD, PhD (shiyf@jlu.edu.cn; ORCID: 0000-0002-0963-4443)

## Version 2.0 (Major Revision) Highlights
- **0%-Sample-Overlap Primary Independent Replication**: Discovery AF uses Yuan et al. (2025) European AF excluding UK Biobank (`GCST90624413`, 192,851 cases / 1,239,541 controls); primary independent replication uses UK Biobank EUR AF (`GCST90624414`, 36,075 cases / 371,874 controls, strictly 0% sample overlap). FinnGen Release 13 (`I9_AF`, 67,783 cases / 241,269 controls) is retained strictly as a non-independent single-biobank sensitivity analysis (noting FinnGen R12 overlap in `GCST90624413`).
- **Formal Depot-Equality Testing & BMI-Adjusted MRI Sensitivity**: Formal 1-df nested $\chi^2$ and Wald path-equality tests in M2a (`P_Wald = 0.155` discovery; `0.656` UKB) and Agrawal et al. (2022) BMI+height-adjusted MRI fat-depot sensitivity (`VATadj`, `ASATadj`, `GFATadj`; joint $R^2 = 0.48\%$ discovery / $0.76\%$ UKB) establish that shared AF–adiposity genetic liability reflects common overall adiposity ($6.87\%$ discovery / $6.55\%$ UKB) rather than BMI-independent fat-depot partitioning.
- **427-Locus Statistical Decomposition Strata & $Q_{\mathrm{SNP}}$ Heterogeneity**: Transparent 5-stratum classification separating 3 substantial (>50%: *FTO*, *GNPDA2*, *TMEM18*) from 10 partial (20–50%) adiposity-associated AF loci, with full $Q_{\mathrm{SNP}}$ heterogeneity and 0%-overlap UKB replication.
- **Strict $\ge 20$-SNP Human LAA cis-eQTL Colocalisation & Raw AF Benchmark**: Uniform $\ge 20$ overlapping SNPs across CTSN EUR ($n = 62$: 46 strong hits / 45 unique genes vs 51 hits / 49 genes in raw AF; 43 shared, 2 newly unmasked [*FAM13B*, *HIVEP3*], 6 attenuated) and Harbin EAS ($n = 65$: 31 strong hits / 30 unique genes; 6 cross-ancestry LAA eQTL replicated genes with 100% directional concordance).

## Repository Structure
- `scripts/`: Complete R and Python pipeline scripts (`00` through `07`), verified in fresh `Rscript --vanilla` sessions.
  - `00_harmonize_phase1b.py`, `00b_sentinel_check.py`, `00c_harmonize_major_revision.py`: GRCh38 HapMap3 harmonisation and sentinel polarity QC.
  - `01_phase1_ldsc_cfa.R`: 9-trait multivariate LDSC, CFA (M1, M2a), structural Genomic SEM, and formal M2a path-equality tests.
  - `01b_phase1_adjbmi_sensitivity.R`: Agrawal 2022 `VATadj`/`ASATadj`/`GFATadj` 5-trait LDSC and multivariable Genomic SEM.
  - `02_phase2_gwas_by_subtraction.R`: Genome-wide GWAS-by-subtraction across 1,127,630 HapMap3 SNPs with 500-SNP `userGWAS()` verification.
  - `03_phase2_variant_mediation_replication.R`: 427-locus statistical decomposition, $Q_{\mathrm{SNP}}$ heterogeneity, UKB EUR 0%-overlap replication, and FinnGen R13 sensitivity.
  - `04_phase2_laa_coloc.R`: Strict $\ge 20$-SNP Bayesian cis-eQTL colocalisation (CTSN EUR & Harbin EAS) and raw AF incremental benchmark.
  - `05a_harmonize_sex_strat.py`, `05_phase2b_sex_stratified_ldsc.R`: Exploratory sex-stratified UKB LDSC & Genomic SEM.
  - `06_phase2b_pathway_druggability.py`, `06b_build_master_metrics.py`: g:Profiler enrichment, Open Targets v4 druggability, and single locked `master_metrics.json` builder (18/18 consistency checks PASS).
  - `07_phase3_figures.R`: Pure R (`ggplot2` + `patchwork` + `ggrepel`) generation of Main Figures 1–5.
- `results/`: Aggregate summary statistics and locked verification JSON/CSV/TSV tables (zero individual-level data).
- `figures/`: High-resolution 300-dpi PNG renderings of Main Figures 1–5.

## Data Privacy
This repository contains **only** reproducible scripts and aggregate summary-level tables derived from publicly available GWAS and cis-eQTL summary statistics. Zero individual-level participant data are included.

## License
Released under the [MIT License](LICENSE).
