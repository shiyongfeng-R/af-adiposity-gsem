# Genomic Decomposition of Atrial Fibrillation and Adiposity

Reproducible R and Python analysis scripts and aggregate summary tables supporting:

**Genomic decomposition of atrial fibrillation reveals shared and distinct genetic architectures with adiposity**

Zhuo Zhao, Meijia Liu, Yihang Song, Xin Zheng, and Yongfeng Shi*
Department of Cardiology & Department of Ultrasound, The Second Hospital of Jilin University, Changchun, China.
Corresponding author: Yongfeng Shi (shiyf@jlu.edu.cn)

## Overview

This repository provides the complete summary-level statistical pipeline:

1. **Multivariate LDSC & Genomic SEM (`scripts/01_phase1_ldsc_cfa.R`, `01b_phase1_adjbmi_sensitivity.R`, `09_v3_intercept_and_nonukb_bmi.R`)**
   - Nine-trait LDSC across six European adiposity GWAS (BMI, unadjusted WHR, BF%, MRI VAT, ASAT, GFAT) and three AF GWAS (discovery AF excluding UK Biobank, UK Biobank EUR replication AF, and FinnGen R13 sensitivity AF).
   - Full 9 × 9 LDSC cross-trait intercept matrix and Locke et al. (2015) GIANT-only zero-UK Biobank BMI sensitivity analysis.
   - Confirmatory factor models (M1 common adiposity vs M2a central/visceral and subcutaneous/peripheral depots), formal Wald/TOST equivalence tests, and Agrawal et al. (2022) BMI- and height-adjusted MRI sensitivity models.
2. **GWAS-by-Subtraction & UK Biobank Internal Decomposition (`scripts/02_phase2_gwas_by_subtraction.R`, `08_v3_ukb_internal_decomposition.R`, `10_v3_usergwas_exact_validation.R`)**
   - Genome-wide partitioning across 1,127,630 GRCh38 HapMap3 SNPs into common adiposity and residual AF independent of modelled common adiposity.
   - Internal UK Biobank EUR GWAS-by-subtraction replication across 266 residual AF lead loci and 425 matched total AF lead loci.
   - Direct verification against full `GenomicSEM::userGWAS()` across all 427 AF lead loci and 723 regional SNPs at *FAM13B* and *HIVEP3*.
3. **Variant-Level Uncertainty, Threshold & Multi-Model Sensitivity (`scripts/03_phase2_variant_mediation_replication.R`, `11_v3_sensitivity_ci_power.R`)**
   - Delta-method and 5,000-draw parametric bootstrap 95% confidence intervals for adiposity-associated proportions across 427 AF lead loci.
   - Threshold sensitivity (10%, 20%, 30%, 50% at BH FDR < 0.05), four-model sensitivity for *Q*_SNP-heterogeneous loci (*FTO*, *TMEM18*, *SNRPC*), liability-scale heritability reconciliation across prevalence 1%–5%, and sex-stratified Wald tests.
4. **LAA cis-eQTL Colocalisation, SuSiE Fine-Mapping & Seven-Tissue Profiling (`scripts/04_phase2_laa_coloc.R`, `12_v3_fam13b_hivep3_finemapping.R`, `13_v3_cross_tissue_coloc_and_ld_enrichment.R`, `fetch_gtex_eqtl_cache.py`)**
   - European CTSN (n = 62) and East Asian Harbin (n = 65) LAA cis-eQTL colocalisation (>=20 overlapping SNPs).
   - *p*_12 prior sensitivity, SuSiE fine-mapping, `coloc.susie`, and GTEx v8 Heart Atrial Appendage replication for *FAM13B* and *HIVEP3*.
   - Matched-locus colocalisation across 44 LD-independent loci and seven GTEx v8 tissues (EBI eQTL Catalogue).
5. **Pathway Enrichment, Target Tractability & Figures (`scripts/06_phase2b_pathway_druggability.py`, `14_v3_lock_master_metrics.R`, `15_v3_figures.R`, `16_v3_build_submission_package.py`)**

## Data Privacy

This repository contains **aggregate summary tables and scripts only**. No individual-level participant data are included. All upstream GWAS and eQTL summary statistics are publicly available from their respective consortia (GIANT, UK Biobank / Neale Lab, FinnGen, GWAS Catalog, Leblanc et al. 2024, and EBI eQTL Catalogue / GTEx v8).

## Licence

MIT Licence. See `LICENSE` for details.
