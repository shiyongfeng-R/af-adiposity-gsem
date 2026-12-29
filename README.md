# Genomic Decomposition of Atrial Fibrillation and Adiposity

Reproducible R and Python analysis scripts and aggregate summary tables supporting:

**Genomic decomposition of atrial fibrillation reveals shared and distinct genetic architectures with adiposity**

Zhuo Zhao, MD, PhD; Meijia Liu, MD; Yihang Song, MD; Xin Zheng, MD; and Yongfeng Shi, MD, PhD*  
Department of Cardiology & Department of Ultrasound, The Second Hospital of Jilin University, Changchun, China.  
Corresponding author: Yongfeng Shi (shiyf@jlu.edu.cn)

## Overview

This repository provides the complete summary-level statistical pipeline:

1. **Multivariate LDSC & Genomic SEM (`scripts/01_phase1_ldsc_cfa.R`, `01b_phase1_adjbmi_sensitivity.R`, `09_v3_intercept_and_nonukb_bmi.R`)**
   - Nine-trait LDSC across six European adiposity GWAS (BMI, unadjusted WHR, BF%, MRI VAT, ASAT, GFAT) and three AF GWAS (discovery AF excluding UK Biobank, UK Biobank EUR replication AF, and FinnGen R13 sensitivity AF).
   - Full 9 × 9 LDSC cross-trait intercept matrix and Locke et al. (2015) GIANT-only zero-UK Biobank BMI sensitivity analysis.
   - Confirmatory factor models (M1 common adiposity vs M2a central/visceral and subcutaneous/peripheral depots), formal Wald/TOST equivalence tests, and Agrawal et al. (2022) BMI- and height-adjusted MRI sensitivity models.
2. **GWAS-by-Subtraction & UK Biobank Internal Decomposition (`scripts/02_phase2_gwas_by_subtraction.R`, `08_v3_ukb_internal_decomposition.R`, `10_v3_usergwas_exact_validation.R`)**
   - Genome-wide partitioning across 1,127,630 GRCh38 HapMap3 SNPs into common adiposity (605 lead loci) and residual AF independent of modelled common adiposity (266 lead loci; 92.94% of liability-scale AF heritability retained).
   - Internal UK Biobank EUR GWAS-by-subtraction replication benchmarked side-by-side against raw AF across 266 residual AF leads and 425 testable discovery AF lead loci.
   - Direct verification against full `GenomicSEM::userGWAS()` across all 427 AF lead loci and 723 regional SNPs at *FAM13B* and *HIVEP3*.
3. **Variant-Level Uncertainty, Authoritative *Q*_SNP & Sensitivity (`scripts/03_phase2_variant_mediation_replication.R`, `11_v3_sensitivity_ci_power.R`, `18_v31_replication_classification_qsnp.R`)**
   - Delta-method and 10,000-draw parametric bootstrap 95% confidence intervals for adiposity-associated proportions across all 427 AF lead loci, stratified strictly by Bonferroni-adjusted criteria.
   - Authoritative `GenomicSEM::userGWAS()` *Q*_SNP heterogeneity (33/427 genome-wide; 4/13 primary adiposity-associated loci: *FTO*, *GNPDA2*, *TMEM18*, *SNRPC*) with four-model sensitivity, proportion-threshold sensitivity (10%–50%), liability-scale heritability reconciliation (1%–5% prevalence), and sex-stratified Wald tests.
4. **LAA cis-eQTL Colocalisation, Unified-SNP-Set Cross-Cohort Diagnostics & Seven-Tissue Profiling (`scripts/04_phase2_laa_coloc.R`, `12_v3_fam13b_hivep3_finemapping.R`, `13_v3_cross_tissue_coloc_and_ld_enrichment.R`, `17_v31_fam13b_unified_coloc.R`, `19_v31_unified_tissue_specificity.R`, `fetch_gtex_eqtl_cache.py`)**
   - European CTSN (n = 62) and East Asian Harbin (n = 65; cross-ancestry tissue eQTL support against European AF GWAS) LAA cis-eQTL colocalisation (>=20 overlapping SNPs), including same-window (±500 kb) residual AF recomputation confirming that only *TAPBP* attenuated below PP.H4 = 0.80 while five unscreened raw-AF genes retained PP.H4 >= 0.80.
   - Unified-SNP-set cross-cohort colocalisation, SuSiE/coloc.susie fine-mapping, approximate conditional diagnostics, and UK Biobank single-SNP association power diagnostics (explicitly distinguished from colocalisation power) at *FAM13B* (104 SNPs; discovery shift not replicated in UK Biobank, consistent with allelic heterogeneity across correlated haplotypes) and *HIVEP3* (68 SNPs; underpowered in UK Biobank).
   - Paired-denominator seven-tissue GTEx v8 colocalisation across 43 LD-independent loci (5,458 tuples) with 10,000 locus-clustered bootstrap resamples and paired locus permutations (two-sided permutation P = 0.823; no statistically significant cardiac enrichment).
5. **Pathway Enrichment, Target Tractability & Figures (`scripts/06_phase2b_pathway_druggability.py`, `14_v3_lock_master_metrics.R`, `20_v31_lock_master_metrics.R`, `15_v3_figures.R`, `16_v3_build_submission_package.py`, `21_build_nc_final_package.py`)**

## Data Privacy

This repository contains **aggregate summary tables and scripts only**. No individual-level participant data are included. All upstream GWAS and eQTL summary statistics are publicly available from their respective consortia (GIANT, UK Biobank / Neale Lab, FinnGen, GWAS Catalog, Leblanc et al. 2024, and EBI eQTL Catalogue / GTEx v8).

## Licence

MIT Licence. See `LICENSE` for details.
