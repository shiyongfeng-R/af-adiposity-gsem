#!/usr/bin/env python3
"""
Generate and run the complete NC_R01_1 submission package in /workspace/af_adiposity_gsem/submission/nc_R01_1/
without modifying submission/v3/ or submission/nc_final/.
"""
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter
import pandas as pd

BASE = Path(os.environ.get("AF_GSEM_BASE", "/workspace/af_adiposity_gsem"))
RES = BASE / "results"
SRC16 = BASE / "scripts" / "16_v3_build_submission_package.py"
OUT_SCRIPT = BASE / "scripts" / "25_build_nc_r01_1_docx_builder.py"
NC_R01_1 = BASE / "submission" / "nc_R01_1"
NC_FINAL = BASE / "submission" / "nc_final"
NC_R01_1.mkdir(parents=True, exist_ok=True)

# 1. Load locked NC_R01_1 targeted metrics
M_R01 = json.loads((RES / "nc_r01_targeted_metrics.json").read_text())
code = SRC16.read_text()

def must_replace(src: str, old: str, new: str, label: str) -> str:
    assert old in src, f"Replacement target NOT FOUND [{label}]: {old[:100]!r}"
    return src.replace(old, new, 1)

# --- Target output folder: submission/nc_R01 (never overwrite v3 or nc_final) ---
code = must_replace(code, 'SUB = BASE / "submission" / "v3"', 'SUB = BASE / "submission" / "nc_R01_1"', "SUB_DIR")
code = must_replace(code, 'BASE = Path("/workspace/af_adiposity_gsem")', 'BASE = Path(os.environ.get("AF_GSEM_BASE", "/workspace/af_adiposity_gsem"))', "BASE_ENV")
code = must_replace(code, "import json", "import json\nimport os", "IMPORT_OS")

# Load nc_r01_targeted_metrics.json and add wu2026 to REF_BY_KEY
code = must_replace(
    code,
    'M = json.loads((RES / "master_metrics.json").read_text())',
    'M = json.loads((RES / "master_metrics.json").read_text())\nM_R01 = json.loads((RES / "nc_r01_targeted_metrics.json").read_text())',
    "LOAD_M_R01"
)
code = must_replace(
    code,
    "REF_BY_KEY = {r[\"key\"]: r for r in REFS_RAW}",
    '''REF_BY_KEY = {r["key"]: r for r in REFS_RAW}
REF_BY_KEY["wu2026"] = {
    "key": "wu2026", "source": "EuropePMC", "pmid": "42304163", "doi": "10.1111/dom.71016",
    "title": "Integrated Genomic and Transcriptomic Analysis Reveals the Genetic Basis and Causal Association Between Obesity and Atrial Fibrillation.",
    "journal": "Diabetes Obes. Metab.", "year": "2026", "volume": "28", "pages": "8113–8127",
    "pub_type": "journal-article",
    "authors": ["Wu, X.", "Xu, G.", "Wang, R.", "Cai, Q.", "Kang, J.", "Ruan, M.", "Ren, J.", "Li, Y.", "Gong, L."]
}''',
    "ADD_WU2026"
)

# --- Citation format: Word native superscript WITH square brackets [1], [1,2], [1-3] ---
code = must_replace(
    code,
    '''        if tok.startswith("^[") or tok.startswith("^("):
            _emit_run(p, tok[2:-1], font_size, bold, italic, color_rgb, sup=True)''',
    '''        if tok.startswith("^["):
            _emit_run(p, "[" + tok[2:-1] + "]", font_size, bold, italic, color_rgb, sup=True)
        elif tok.startswith("^("):
            _emit_run(p, tok[2:-1], font_size, bold, italic, color_rgb, sup=True)''',
    "CITE_BRACKETS"
)
# Author affiliations keep plain superscripts via ^(...) so they aren't parsed as bracketless citations
code = must_replace(
    code,
    '"Zhuo Zhao, MD, PhD^[1], Meijia Liu, MD^[2], Yihang Song, MD^[1], Xin Zheng, MD^[1], Yongfeng Shi, MD, PhD^[1,*]"',
    '"Zhuo Zhao, MD, PhD^(a), Meijia Liu, MD^(b), Yihang Song, MD^(a), Xin Zheng, MD^(a), Yongfeng Shi, MD, PhD^(a,*)"',
    "AFFIL_AUTHORS"
)
code = must_replace(code, '"^[1]Department of Cardiology', '"^(a)Department of Cardiology', "AFFIL_1")
code = must_replace(code, '"^[2]Department of Ultrasound', '"^(b)Department of Ultrasound', "AFFIL_2")

# --- Abstract: concise <=150 words, honest BMI-only benchmark, non-causal, shared adiposity inputs ---
old_abs = '''ABSTRACT_TEXT = (
    "Excess adiposity increases atrial fibrillation (AF) risk, yet how much AF genetic liability is shared "
    "with common adiposity remains unclear. Integrating six European anthropometric and MRI fat-depot GWAS "
    "with non-overlapping AF discovery (192,851 cases) and UK Biobank (36,075 cases) cohorts via Genomic SEM "
    "and GWAS-by-subtraction, we find that common adiposity explains "
    f"{fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% of AF SNP heritability (UK Biobank: "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}%), without detectable central-versus-subcutaneous "
    f"differences. Residual AF retains {fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% of AF heritability "
    "unexplained by modelled common adiposity and replicates comparably to raw AF in UK Biobank "
    f"(*r* = {fmt_num(v31_rep['residual_266_leads']['residual_AF']['pearson_r'], 3)} vs "
    f"{fmt_num(v31_rep['residual_266_leads']['raw_AF']['pearson_r'], 3)}). Across 427 AF loci, 13 meet "
    "Bonferroni adiposity-associated criteria (four *Q*_{SNP}-heterogeneous). Discovery *FAM13B* atrial eQTL "
    "colocalisation shifts after subtraction (PP.H4 0.169 to 0.998) but does not replicate in UK Biobank "
    "(0.054 to 0.056), consistent with allelic heterogeneity, and seven-tissue profiling shows no significant cardiac enrichment "
    "(*P* = 0.823). These results quantify shared metabolic and residual AF genetic architecture."
)'''
new_abs = '''ABSTRACT_TEXT = (
    "How much European atrial fibrillation (AF) SNP heritability is shared with common adiposity, and whether "
    "multi-trait decomposition adds value over BMI alone, remain unquantified. Integrating six anthropometric "
    "and MRI fat-depot GWAS with non-overlapping AF discovery (192,851 cases) and UK Biobank (36,075 cases) "
    "cohorts via Genomic SEM, a common adiposity factor explains "
    f"{fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% of AF SNP heritability (UK Biobank: "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}%), adding only "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['delta_r2_pp'], 2)} and "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['delta_r2_pp'], 2)} percentage points over same-input BMI alone "
    "(*P* ≥ 0.114), with no detectable depot difference or adjusted-MRI excess (*P* ≥ 0.129). Residual AF "
    f"retains {fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% of AF heritability and replicates "
    "comparably to raw AF in UK Biobank conditional on shared adiposity inputs "
    f"(*r* = {fmt_num(v31_rep['residual_266_leads']['residual_AF']['pearson_r'], 3)} vs "
    f"{fmt_num(v31_rep['residual_266_leads']['raw_AF']['pearson_r'], 3)}). Across 427 AF loci, 13 meet "
    "Bonferroni adiposity-associated criteria (four *Q*_{SNP}-heterogeneous). Discovery *FAM13B* atrial eQTL "
    "colocalisation shifts (PP.H4 0.169 to 0.998) do not replicate in UK Biobank (0.054 to 0.056), and "
    "seven-tissue profiling shows no cardiac-specific shift (*P* = 0.823)."
)'''
code = must_replace(code, old_abs, new_abs, "ABSTRACT")

# --- Introduction: eliminate causal mediation wording & cite Wu 2026 ---
code = must_replace(
    code,
    'f"variants acting directly on the atrial myocardium with variants acting through systemic adiposity. "',
    'f"variants statistically associated with systemic adiposity with residual AF genetic variation. "',
    "INTRO_NONCAUSAL"
)

# --- Results 2: M1 CFA full disclosure, same-input BMI-only benchmark, M2a operational labels & UKB naive delta chi2, adj-MRI 3-df Wald + bounded CI ---
code = must_replace(
    code,
    '''    f"In confirmatory factor analysis of the six adiposity traits, a single common adiposity factor (M1) "
    f"fit the genetic covariance matrix well (CFI = {fmt_num(cfa['M1_one_factor']['CFI'], 3)}, SRMR = "
    f"{fmt_num(cfa['M1_one_factor']['SRMR'], 3)}), with standardised loadings from 0.65 (WHR) to 0.96 (BF%) "
    f"(**Fig. 2b**). A two-factor model separating central/visceral (BMI, WHR, VAT) from subcutaneous/peripheral "
    f"(BF%, ASAT, GFAT) traits (M2a) improved statistical fit (CFI = {fmt_num(cfa['M2a_central_vs_subcut']['CFI'], 3)}, "
    f"SRMR = {fmt_num(cfa['M2a_central_vs_subcut']['SRMR'], 3)}, ΔAIC = −77.3) with no Heywood cases, but the "
    f"two latent factors were highly collinear (*r* = {fmt_num(m2a_cor_val, 3)}, "
    f"SE = {fmt_num(m2a_cor_se, 3)})."''',
    '''    f"In confirmatory factor analysis of the six adiposity traits (all five candidate specifications in "
    f"Supplementary Table 10), our prespecified parsimonious one-factor model (M1) showed high comparative fit "
    f"under large-GWAS exact-*χ*^(2) sensitivity (*χ*^(2) = 696.65, df = 9, CFI = "
    f"{fmt_num(cfa['M1_one_factor']['CFI'], 3)}, SRMR = {fmt_num(cfa['M1_one_factor']['SRMR'], 3)}), with "
    f"standardised loadings from 0.65 (WHR) to 0.96 (BF%) (**Fig. 2b**). Alternative two-factor specifications "
    f"M2b and M2c produced improper Heywood solutions (negative residual variances −0.0989 and −0.0982; "
    f"non-invertible information matrices) and M2d hit a zero residual-variance boundary. Only M2a—grouping "
    f"operational central/visceral proxies (BMI, WHR, VAT) versus subcutaneous/peripheral proxies (BF%, ASAT, "
    f"GFAT)—converged without Heywood cases (*χ*^(2) = 617.32, df = 8, CFI = "
    f"{fmt_num(cfa['M2a_central_vs_subcut']['CFI'], 3)}, SRMR = {fmt_num(cfa['M2a_central_vs_subcut']['SRMR'], 3)}, "
    f"ΔAIC = −77.3), but its two latent factors were highly collinear (*r* = {fmt_num(m2a_cor_val, 3)}, "
    f"SE = {fmt_num(m2a_cor_se, 3)})."''',
    "CFA_FULL"
)

code = must_replace(
    code,
    '''    f"and *β* = {fmt_signed(sp_ukb['M1']['beta_std'], 3)} (SE {fmt_num(sp_ukb['M1']['se_std'], 3)}, *P* = "
    f"{fmt_p(sp_ukb['M1']['p'])}) in UK Biobank replication AF, explaining "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}% (**Table 1**, **Fig. 2a**). In M2a, central/visceral "''',
    '''    f"and *β* = {fmt_signed(sp_ukb['M1']['beta_std'], 3)} (SE {fmt_num(sp_ukb['M1']['se_std'], 3)}, *P* = "
    f"{fmt_p(sp_ukb['M1']['p'])}) in UK Biobank replication AF, explaining "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}% (**Table 1**, **Fig. 2a**). Crucially, benchmarking M1 "
    f"against same-input GIANT–UKB BMI alone (*r*_{{g}}^(2) = {fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['bmi_r2_pct'], 2)}% "
    f"in discovery, {fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['bmi_r2_pct'], 2)}% in UK Biobank, and "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_FinnGen']['bmi_r2_pct'], 2)}% in FinnGen R13) using joint LDSC sampling "
    f"covariance showed small, statistically non-significant increments: Δ*R*^(2) = "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['delta_r2_pp'], 2)} percentage points (95% CI "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_Yuan']['delta_wald_ci95_pp'][0], 2)} to "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_Yuan']['delta_wald_ci95_pp'][1], 2)} pp, *P* = "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['delta_p_two_sided'], 3)}) in discovery, "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['delta_r2_pp'], 2)} pp (95% CI "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_UKB']['delta_wald_ci95_pp'][0], 2)} to "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_UKB']['delta_wald_ci95_pp'][1], 2)} pp, *P* = "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['delta_p_two_sided'], 3)}) in UK Biobank, and "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_FinnGen']['delta_r2_pp'], 2)} pp (*P* = "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_FinnGen']['delta_p_two_sided'], 3)}) in FinnGen R13. Thus, the six-trait "
    f"factor does not materially exceed BMI alone in aggregate variance explained; its contribution lies in "
    f"testing regional depot partitioning, locus-level subtraction, and cross-cohort stability. In M2a, central/visceral "''',
    "BMI_BENCHMARK"
)

# Adjusted MRI paragraph: replace MVN percentile CI with 3-df joint Wald test + bounded 95% CI including 0
old_adj_para = '''    f"None of the three adjusted depots was significantly associated with AF in discovery (*P* ≥ 0.054) or "
    f"UK Biobank (*P* ≥ 0.176), and their joint variance explained was "
    f"{fmt_num(adj_ci_yuan['joint_R2_pct'], 2)}% (95% CI {fmt_num(adj_ci_yuan['ci95_lo_pct'], 2)}–"
    f"{fmt_num(adj_ci_yuan['ci95_hi_pct'], 2)}%) in discovery and {fmt_num(adj_ci_ukb['joint_R2_pct'], 2)}% "
    f"(95% CI {fmt_num(adj_ci_ukb['ci95_lo_pct'], 2)}–{fmt_num(adj_ci_ukb['ci95_hi_pct'], 2)}%) in UK Biobank "'''
new_adj_para = '''    f"No individual adjusted depot was significantly associated with AF in discovery (*P* ≥ 0.054) or "
    f"UK Biobank (*P* ≥ 0.176). Under a 3-df joint Wald test of *H*_{{0}}: *β*_{{VATadj}} = *β*_{{ASATadj}} = "
    f"*β*_{{GFATadj}} = 0 using the full LDSC sampling covariance matrix, joint variance explained was "
    f"non-significant in both discovery (*R*^(2) = {fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['r2_point_pct'], 2)}%, "
    f"*χ*^(2)_{{3}} = {fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['wald_chi2_df3'], 2)}, *P* = "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['wald_p_df3'], 3)}, test-inversion bounded 95% CI "
    f"0.00–{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['ncx2_bounded_95ci_pct'][1], 2)}%; one-sided 95% upper bound "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['ncx2_onesided_95_upper_pct'], 2)}%) and UK Biobank "
    f"(*R*^(2) = {fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['r2_point_pct'], 2)}%, "
    f"*χ*^(2)_{{3}} = {fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['wald_chi2_df3'], 2)}, *P* = "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['wald_p_df3'], 3)}, bounded 95% CI "
    f"0.00–{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_bounded_95ci_pct'][1], 2)}%; one-sided 95% upper bound "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_onesided_95_upper_pct'], 2)}%) in UK Biobank "'''
code = must_replace(code, old_adj_para, new_adj_para, "ADJ_MRI_WALD")

# --- Results 3: Replication independence qualification (shared 6 adiposity GWAS inputs) ---
code = must_replace(
    code,
    '''    f"decomposition preserves cross-cohort replicability without conferring an incremental replication advantage over raw AF."''',
    '''    f"decomposition preserves cross-cohort replicability without conferring an "
    f"incremental replication advantage over raw AF. Crucially, although the two AF cohorts have 0% sample "
    f"overlap, both decompositions share the same six adiposity GWAS inputs, inducing positive shared-error "
    f"covariance (*γ*_{{D}}*γ*_{{U}}Var(*Â*)) between discovery and UK Biobank residuals; this benchmark "
    f"therefore represents AF-outcome cohort replication conditional on shared adiposity GWAS inputs rather "
    f"than fully independent decomposition replication."''',
    "REP_SHARED_INPUTS"
)

# --- Results 5: Harbin 2 attenuated genes + Leblanc 2024 precedent + corrected joint-scale conditional ABF + descriptive pathway wording ---
code = must_replace(
    code,
    '''    f"(rs6864727 and the CTSN/GTEx eQTL haplotype rs3756687/rs7722600; *r*^(2) = 0.410): in discovery, subtraction "
    f"nudged the regional lead by Δ*Z* = 0.06 (*Z* = 18.32 vs 18.26) onto rs3756687 (and conditioning discovery "
    f"raw AF on the regional adiposity lead rs4835662 similarly raised PP.H4 to 0.9942 in CTSN and 0.9841 in "
    f"GTEx), whereas in UK Biobank rs6864727 remained dominant before and after subtraction, and conditioning on "
    f"the eQTL lead left substantial secondary AF signals in both discovery (*P* = 1.0 × 10^(−17); conditional "
    f"residual PP.H4 = 0.8486 in CTSN and 0.4242 in GTEx) and UK Biobank (*P* = 1.7 × 10^(−9)). Thus, *FAM13B* "''',
    '''    f"(rs6864727 and the CTSN/GTEx eQTL haplotype rs3756687/rs7722600; *r*^(2) = 0.410), consistent with Leblanc et al.'s prior observation that rs3756687/rs7722600 showed stronger AF "
    f"association than rs529526^[{cite('leblanc2024')}]. In discovery, subtraction shifted the lead variant from "
    f"rs6864727 to rs3756687/rs7722600. In approximate two-SNP joint-scale conditional sensitivity diagnostics "
    f"(distinct from formal multi-signal SuSiE fine-mapping), conditioning raw AF on the regional adiposity lead "
    f"rs4835662 yielded PP.H4 = 0.9940 in CTSN and 0.9835 in GTEx, whereas conditioning GWAS on the eQTL lead "
    f"left genome-wide significant secondary AF association in both discovery (*P* = 1.0 × 10^(−17); joint-scale "
    f"conditional PP.H4 = 0.8496 in CTSN and 0.3941 in GTEx) and UK Biobank (*P* = 1.7 × 10^(−9)). No "
    f"colocalisation threshold or qualitative conclusion changed under joint-scale rescaling (Supplementary Table 8). "
    f"In Harbin East Asian LAA eQTLs (cross-ancestry tissue support paired with European AF GWAS, not East Asian "
    f"AF replication), 3/6 raw-AF colocalised genes retained PP.H4 ≥ 0.80 after subtraction, whereas two "
    f"attenuated below 0.80 (*LINC01043*, 0.824 to 0.710; *RPL21P136*, 0.943 to 0.689, sharing lead rs10873298) "
    f"and *TAPBP* crossed the threshold marginally (0.817 to 0.798; Supplementary Data 8). Thus, *FAM13B* "''',
    "COLOC_JOINT_HARBIN_LEBLANC"
)

code = must_replace(
    code,
    'f"clear tissue preference alongside broad multi-tissue regulatory sharing. Pathway enrichment (g:Profiler GO:BP) separated "',
    'f"clear tissue preference alongside broad multi-tissue regulatory sharing. Descriptively, separate-list pathway enrichment (g:Profiler GO:BP; nearest-gene mapping, not a formal between-list difference test) highlighted "',
    "PATHWAY_DESCRIPTIVE"
)

# --- Discussion: Ref 27 Tchou 2023 full-text fix (human iPSC knockdown vs mouse knockout) + Wu 2026 citation ---
code = must_replace(
    code,
    '''    f"subtraction for eQTL unmasking. Although *FAM13B* is an established experimental AF effector gene whose "
    f"knockout alters late sodium current and cardiomyocyte calcium handling in mice^[{cite('tchou2023')}], "''',
    '''    f"subtraction for eQTL unmasking. Although *FAM13B* is an established experimental AF effector gene—where *FAM13B* siRNA knockdown "
    f"altered late sodium current and calcium transients in human stem-cell-derived cardiomyocytes and "
    f"*Fam13b* knockout mice exhibited prolonged P-wave and QT intervals with increased susceptibility to "
    f"pacing-induced arrhythmias^[{cite('tchou2023')}]—and prior multi-omic obesity–AF analyses^[{cite('wu2026')}] "
    f"and atrial eQTL studies^[{cite('leblanc2024')}] already prioritising cardiac loci (Supplementary Table 11), "''',
    "REF27_AND_WU2026"
)

# --- Table 1: add same-input BMI-only row and fix adjusted-MRI CI column ---
code = must_replace(
    code,
    '''    ["Locke 2015 BMI (0% UKB)", "Discovery / UKB AF", f"{fmt_signed(nonukb['AF_Yuan']['beta_std'], 3)} / {fmt_signed(nonukb['AF_UKB']['beta_std'], 3)}", f"{fmt_p(nonukb['AF_Yuan']['p_value'])} / {fmt_p(nonukb['AF_UKB']['p_value'])}", f"{fmt_num(nonukb['AF_Yuan']['r2_pct'], 2)}% / {fmt_num(nonukb['AF_UKB']['r2_pct'], 2)}%", "Intercept ≤ 0.019"],''',
    '''    ["Same-input GIANT–UKB BMI", "Discovery / UKB AF", f"{fmt_signed(M_R01['bmi_vs_m1']['AF_Yuan']['bmi_rg'], 3)} / {fmt_signed(M_R01['bmi_vs_m1']['AF_UKB']['bmi_rg'], 3)}", "< 1 × 10^(−16) / < 1 × 10^(−16)", f"{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['bmi_r2_pct'], 2)}% / {fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['bmi_r2_pct'], 2)}%", f"M1 ΔR² +0.62/+0.99 pp (P ≥ 0.114)"],
    ["Locke 2015 BMI (0% UKB)", "Discovery / UKB AF", f"{fmt_signed(nonukb['AF_Yuan']['beta_std'], 3)} / {fmt_signed(nonukb['AF_UKB']['beta_std'], 3)}", f"{fmt_p(nonukb['AF_Yuan']['p_value'])} / {fmt_p(nonukb['AF_UKB']['p_value'])}", f"{fmt_num(nonukb['AF_Yuan']['r2_pct'], 2)}% / {fmt_num(nonukb['AF_UKB']['r2_pct'], 2)}%", "Intercept ≤ 0.019"],''',
    "TABLE1_BMI_BENCHMARK"
)
code = must_replace(
    code,
    '''    ["BMI+height-adj. MRI: Disc.", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_yuan['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['GFATadj']['beta_std'], 3)}", "0.054 / 0.738 / 0.933", f"{fmt_num(adj_ci_yuan['joint_R2_pct'], 2)}%", f"95% CI {fmt_num(adj_ci_yuan['ci95_lo_pct'], 2)}–{fmt_num(adj_ci_yuan['ci95_hi_pct'], 2)}%"],
    ["BMI+height-adj. MRI: UKB", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_ukb['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['GFATadj']['beta_std'], 3)}", "0.381 / 0.176 / 0.179", f"{fmt_num(adj_ci_ukb['joint_R2_pct'], 2)}%", f"95% CI {fmt_num(adj_ci_ukb['ci95_lo_pct'], 2)}–{fmt_num(adj_ci_ukb['ci95_hi_pct'], 2)}%"],''',
    '''    ["BMI+height-adj. MRI: Disc.", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_yuan['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['GFATadj']['beta_std'], 3)}", "0.054 / 0.738 / 0.933", f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['r2_point_pct'], 2)}%", f"3-df Wald P = 0.129; 95% CI 0.00–1.55%"],
    ["BMI+height-adj. MRI: UKB", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_ukb['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['GFATadj']['beta_std'], 3)}", "0.381 / 0.176 / 0.179", f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['r2_point_pct'], 2)}%", f"3-df Wald P = 0.132; 95% CI 0.00–2.45%"],''',
    "TABLE1_ADJBMI_WALD"
)

# --- Methods: exact software versions (R 4.5.0, Python 3.13.5, PLINK 1.90b7.2), M2a UKB naive delta chi2, adj-MRI 3-df Wald, conditional approx/selection, fixed Neff ---
code = must_replace(
    code,
    '''    f"and unadjusted WHR (*N* = 697,734; GCST008996)^[{cite('pulit2019')}], UK Biobank bioimpedance BF% "
    f"(*N* = 354,628; Neale Lab Round 2)^[{cite('bycroft2018')}], UK Biobank abdominal MRI VAT, ASAT, and GFAT "''',
    '''    f"(GCST009004) and unadjusted WHR (*N* = 697,734; GCST008996)^[{cite('pulit2019')}], UK Biobank bioimpedance BF% "
    f"(*N* = 354,628; Neale Lab UKB Round 2 phenotype 23099_irnt)^[{cite('bycroft2018')}], UK Biobank abdominal MRI VAT, ASAT, and GFAT (*N* ≤ 38,965) "''',
    "METHODS_ACCESSIONS"
)
code = must_replace(
    code,
    '''    f"Joint *R*^(2) 95% confidence intervals for BMI-and-height-adjusted MRI depots were computed via parametric "
    f"Monte Carlo resampling (10,000 draws from the multivariate normal sampling distribution)."''',
    '''    f"Because naive DWLS nested Δ*χ*^(2) was negative in UK Biobank M2a (756.474 unconstrained vs 751.519 "
    f"constrained, Δ*χ*^(2) = −4.955), depot equality inference relied exclusively on Wald and TOST tests. "
    f"For BMI- and height-adjusted MRI depots, because naive MVN percentile intervals for positive quadratic "
    f"forms mechanically exclude zero under the null, joint significance was tested via a 3-df Wald test "
    f"(*χ*^(2)_{{3}} = *b*′Σ_{{b}}^(−1)*b*) using the full LDSC sampling covariance matrix *V*, paired with "
    f"non-central *χ*^(2) test-inversion bounded 95% confidence intervals including zero. Same-input BMI-only "
    f"versus M1 Δ*R*^(2) uncertainty was estimated via 20,000 joint MVN draws from (*S*, *V*). Software versions: "
    f"R 4.5.0 (GenomicSEM 0.0.5, coloc 5.2.3, susieR 0.14.2), PLINK 1.90b7.2, and Python 3.13.5 "
    f"(numpy 2.5.5, scipy 1.18.1, pandas 3.0.6, matplotlib 3.11.2)."''',
    "METHODS_WALD_VERSIONS"
)
code = must_replace(
    code,
    '''    f"and 266 residual AF leads. For all 427 AF lead loci, 95% confidence intervals for *β*_{{indirect}} / "
    f"*β*_{{total}} were computed via delta-method and parametric bootstrap resampling (10,000 draws), "''',
    '''    f"and 266 residual AF leads. Standardised liability *β*/SE used fixed effective sample sizes (discovery *N*_{{eff}} = 667,544.60; "
    f"UKB median *N*_{{eff}} = 131,540) and harmonised MAF. For all 427 AF lead loci, 95% confidence intervals "
    f"for *β*_{{indirect}} / *β*_{{total}} are conditional approximations (fixing factor loadings and discovery "
    f"GWAS selection) computed via delta-method and parametric bootstrap resampling (10,000 draws), "''',
    "METHODS_COND_CI_NEFF"
)

# --- AI disclosure: EXACT fixed sentence ONLY ---
old_ai = '''    "consent; no new individual-level data were collected. In accordance with *Nature Communications* editorial "
    "policy on artificial intelligence (https://www.nature.com/ncomms/editorial-policies/ai), large-language-model "
    "tools were used solely to assist with English language editing and statistical script drafting. All "
    "study design, statistical modelling, code execution in fresh R environments, numerical verification "
    "against source summary statistics, and scientific interpretations were independently verified by and "
    "remain the full responsibility of the authors."'''
new_ai = '''    "consent; no new individual-level data were collected. AI was used for language polishing and code revision."'''
code = must_replace(code, old_ai, new_ai, "AI_DISCLOSURE")

# --- Data & Code availability: exact accessions + honest scoped code availability ---
code = must_replace(
    code,
    '''    "All summary-level datasets analysed in this study are publicly accessible: GIANT–UK Biobank BMI and "
    "unadjusted WHR (GWAS Catalog GCST008996 / https://zenodo.org/records/1251813), Locke et al. GIANT BMI "
    "(GIANT Consortium), UK Biobank bioimpedance BF% and sex-stratified I48 AF (Neale Lab UKB Round 2), "
    "Agrawal et al. unadjusted and BMI+height-adjusted MRI fat-depot GWAS (Cardiovascular Disease Knowledge "
    "Portal / GWAS Catalog), Yuan et al. European discovery AF excluding UK Biobank (GCST90624413) and UK "
    "Biobank EUR replication AF (GCST90624414), FinnGen Release 13 (I9_AF, https://www.finngen.fi/en/access_results), "
    "CTSN and Harbin LAA cis-eQTL summary statistics (Leblanc et al., 2024), and GTEx v8 tissue cis-eQTLs "
    "(EBI eQTL Catalogue, GRCh38). All aggregate summary tables generated in this study are provided in "
    "Supplementary Data 1–11, Source Data, and the public code repository. Source data are provided with this paper."''',
    '''    "All summary-level datasets analysed in this study are publicly accessible from their original repositories: "
    "GIANT–UK Biobank BMI (GWAS Catalog GCST009004) and unadjusted WHR (GCST008996; https://zenodo.org/records/1251813), "
    "Locke et al. GIANT BMI (GIANT Consortium), UK Biobank bioimpedance BF% (Neale Lab UKB Round 2 phenotype 23099_irnt) "
    "and sex-stratified I48 AF (Neale Lab UKB Round 2), Agrawal et al. unadjusted and BMI+height-adjusted MRI fat-depot "
    "GWAS (Cardiovascular Disease Knowledge Portal / GWAS Catalog, *N* ≤ 38,965), Yuan et al. European discovery AF "
    "excluding UK Biobank (GCST90624413) and UK Biobank EUR replication AF (GCST90624414), FinnGen Release 13 "
    "(I9_AF, https://www.finngen.fi/en/access_results; accessed December 2026), CTSN and Harbin LAA cis-eQTL summary "
    "statistics (Leblanc et al., 2024), and GTEx v8 tissue cis-eQTLs (EBI eQTL Catalogue, GRCh38). Aggregate summary "
    "tables, LDSC covariance matrices (*S*, *V*, *I*), signed 1000 Genomes European regional LD matrices for *FAM13B* "
    "and *HIVEP3*, exact Figure 3a plotted SNPs (*n* = 153,353), and exact Figure 3b plotted loci (*n* = 266) are "
    "provided in Supplementary Data 1–11, Source Data, and the public code repository. Source data are provided with this paper."''',
    "DATA_AVAIL"
)
code = must_replace(
    code,
    '''    "All reproducible R and Python analysis scripts, figure-generation scripts, and aggregate summary tables "
    "are openly available under an MIT licence at https://github.com/shiyongfeng-R/af-adiposity-gsem."''',
    '''    "Analysis scripts, figure-generation scripts, LDSC covariance matrices, signed regional LD matrices, and "
    "aggregate summary tables are openly available under an MIT licence at https://github.com/shiyongfeng-R/af-adiposity-gsem "
    "(upstream raw GWAS files are obtained directly from the public repositories listed under Data availability)."''',
    "CODE_AVAIL"
)

# --- SI: append Supplementary Table 10 (5 CFA models) and Supplementary Table 11 (Nearest prior studies) + update SI Table 8 conditional H4 ---
si_anchor = 'supp_path = SUB / "Supplementary_Information.docx"'
si_addition = '''
# Supplementary Table 10: Complete 5-model CFA comparison
cfa_df = pd.read_csv(RES / "phase1_cfa_model_comparison.csv")
st10_rows = []
for _, cr in cfa_df.iterrows():
    st10_rows.append([
        str(cr["model"]).replace("_", " "),
        fmt_num(cr["chisq"], 2),
        str(int(cr["df"])),
        fmt_p(cr["p_chisq"]),
        fmt_num(cr["AIC"], 2),
        fmt_num(cr["CFI"], 3),
        fmt_num(cr["SRMR"], 4),
        "Yes" if bool(cr["heywood"]) else "No",
        fmt_num(cr["min_resid_var"], 4),
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 10 | Complete confirmatory factor analysis comparison across all five candidate adiposity specifications.",
    ["Model", "χ²", "df", "P", "AIC", "CFI", "SRMR", "Heywood", "Min resid. var."],
    st10_rows,
    footnote="M1 was prespecified as the parsimonious common-adiposity benchmark. M2b and M2c yielded improper Heywood solutions (negative residual variances and non-invertible information matrices); M2d hit a zero residual-variance boundary. M2a factor labels represent operational proxies rather than direct anatomical compartments.",
    col_widths=[1.45, 0.65, 0.35, 0.85, 0.65, 0.55, 0.60, 0.60, 0.80], font_size=7.6, page_break_before=True
)

# Supplementary Table 11: Nearest prior studies comparison
st11_rows = [
    ["Chatterjee et al. (2017); Larsson et al. (2020)", "GIANT/UKB BMI & AF MR", "Established causal-consistent BMI–AF association", "Quantifies multi-trait SNP-h² share vs same-input BMI (+0.62/+0.99 pp, P ≥ 0.114)"],
    ["Agrawal et al. (2022)", "UKB MRI VAT/ASAT/GFAT (N ≤ 38,965)", "Established genetic distinction among unadjusted & adjusted MRI fat depots", "Tests adjusted-MRI joint AF h² via 3-df Wald test (0.48%/0.76%, P ≥ 0.129; null)"],
    ["Tchou et al. (2023)", "Human iPSC-CM FAM13B knockdown & Fam13b KO mice", "Knockdown altered late Na+ current/Ca2+ transients; KO mice had P/QT prolongation & pacing arrhythmias", "Tests whether shared-adiposity subtraction unmasks FAM13B eQTL colocalisation across cohorts (fails in UKB)"],
    ["Leblanc et al. (2024)", "CTSN (n=62) & Harbin (n=65) LAA eQTLs", "Prioritised atrial AF effector genes; noted rs3756687/rs7722600 > rs529526", "Quantifies cross-cohort colocalisation instability and Harbin attenuation (2/6 below 0.80) post-subtraction"],
    ["Yuan et al. (2025)", "Multi-ancestry AF GWAS (GCST90624413/4414)", "Identified 525 AF loci & cardiac/muscle pathways", "Uses non-overlapping EUR excl. UKB & UKB cohorts for Genomic SEM decomposition & replication audit"],
    ["Wu et al. (2026, PMID 42304163)", "Obesity–AF LDSC/HDL/TWAS/SMR/MR", "Reported obesity–AF rg = 0.229 & shared genes (NFATC2IP, NUCKS1, PCCB)", "Focuses on formal variance partitioning, locus-level subtraction benchmark, and negative colocalisation audit"],
]
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 11 | Positioning against nearest published studies on adiposity, atrial fibrillation, and atrial eQTL colocalisation.",
    ["Prior study", "Primary data / design", "Established finding", "Specific incremental contribution or null finding in present study"],
    st11_rows,
    footnote="This study is a summary-level statistical genetic decomposition and robustness audit rather than a new GWAS or causal mediation trial.",
    col_widths=[1.40, 1.35, 1.75, 2.00], font_size=7.6, page_break_before=True
)

supp_path = SUB / "Supplementary_Information.docx"'''
code = must_replace(code, si_anchor, si_addition, "SI_TABLES_10_11")

# --- Cover Letter: plain prose, 1 page, non-causal, honest BMI benchmark, date Dec 31 2026 ---
code = must_replace(code, 'add_rich_para(cdoc, "December 29, 2026",', 'add_rich_para(cdoc, "December 31, 2026",', "CL_DATE")
code = must_replace(
    code,
    '''    "Excess adiposity is one of the strongest modifiable risk factors for atrial fibrillation (AF), yet "
    "conventional case–control GWAS conflate genetic variants acting through systemic adiposity with "
    "variants acting directly on the atrial myocardium. Moreover, whether shared genetic liability reflects "''',
    '''    "Excess adiposity is a major modifiable risk factor for atrial fibrillation (AF), yet how much European "
    "AF SNP heritability is shared with common adiposity—and whether multi-trait genetic decomposition adds "
    "value over BMI alone—remains unquantified. Moreover, whether shared genetic liability reflects "''',
    "CL_NONCAUSAL"
)
code = must_replace(
    code,
    '''    "First, we quantify how much European AF SNP heritability is shared with a common adiposity factor across "
    "non-overlapping discovery and UK Biobank cohorts, corroborated by a zero-UK Biobank BMI sensitivity dataset, "
    "while showing no detectable difference between central and subcutaneous depots and minimal incremental "
    "genetic variance from BMI- and height-adjusted MRI fat depots. Second, we isolate the residual AF genetic "
    "component not explained by modelled common adiposity, benchmark its UK Biobank internal decomposition "
    "replication side-by-side against raw AF, and map variant-level uncertainty and authoritative *Q*_{SNP} "
    "heterogeneity across all 427 AF lead loci. Third, we provide a rigorous unified-SNP-set cross-cohort "
    "colocalisation and conditional fine-mapping evaluation of atrial cis-eQTL signals—including transparent "
    "characterisation of non-replication at *FAM13B* in UK Biobank consistent with allelic heterogeneity—alongside a "
    "paired-denominator seven-tissue GTEx v8 analysis across LD-independent loci."''',
    '''    "First, we quantify the proportion of European AF SNP heritability shared with a six-trait common "
    "adiposity factor across non-overlapping discovery and UK Biobank AF cohorts, demonstrating honestly "
    "that multi-trait modelling adds less than one percentage point over same-input BMI alone while showing "
    "no detectable depot-specific divergence or excess variance from BMI- and height-adjusted MRI depots. "
    "Second, we benchmark GWAS-by-subtraction residual AF replication in UK Biobank conditional on shared "
    "adiposity inputs side-by-side against raw AF, showing comparable replicability without an incremental "
    "gain, alongside authoritative *Q*_{SNP} heterogeneity across all 427 AF lead loci. Third, we audit "
    "atrial cis-eQTL colocalisation across cohorts on a unified SNP set, transparently documenting "
    "non-replication at *FAM13B* in UK Biobank and null cardiac-specific shifts across seven GTEx v8 tissues."''',
    "CL_HONEST"
)

# --- Fix PITX2 literal P=0 in Supplementary Data if present ---
code = must_replace(
    code,
    'add_excel_sheet(wb, "SD11_FAM13B_HIVEP3_Unified", df_fam_clean)',
    '''# Add joint-scale conditional ABF columns to SD11
df_cond_r01 = pd.read_csv(RES / "nc_r01_conditional_coloc_joint_scale.tsv", sep="\t")
add_excel_sheet(wb, "SD11_FAM13B_HIVEP3_Unified", df_fam_clean)
add_excel_sheet(wb, "SD12_Cond_ABF_JointScale", df_cond_r01)''',
    "SD12_COND_ABF"
)

# Split 4-ref cluster into two <=3-ref clause-level citations and use Unicode ² for exponents
code = must_replace(
    code,
    '''    f"Large-scale AF genome-wide association studies (GWAS) have mapped hundreds of loci enriched in atrial "
    f"electrophysiology, sarcomeric remodelling, and cardiac transcription factors^[{cite('roselli2018','nielsen2018','miyazawa2023','yuan2025')}]. "''',
    '''    f"Large-scale AF genome-wide association studies (GWAS) have mapped hundreds of loci^[{cite('roselli2018','nielsen2018')}] "
    f"enriched in atrial electrophysiology, sarcomeric remodelling, and cardiac transcription factors across multi-ancestry cohorts^[{cite('miyazawa2023','yuan2025')}]. "''',
    "SPLIT_4REF"
)
code = code.replace("^(2)", "²")

# --- nc_R01_1 targeted consistency fixes ---
SW = json.loads((RES / "nc_r01_1_software_versions.json").read_text())
COND = pd.read_csv(RES / "nc_r01_conditional_coloc_joint_scale.tsv", sep="\t")

def _cond_h4(gene, eqtl, stream):
    row = COND[(COND["gene"] == gene) & (COND["eqtl_dataset"] == eqtl) & (COND["gwas_stream"] == stream)]
    assert len(row) == 1, (gene, eqtl, stream, len(row))
    return float(row.iloc[0]["new_joint_scale_cond_H4"])

H4_CTSN = _cond_h4("FAM13B", "CTSN_LAA", "Discovery_Residual")
H4_GTEX = _cond_h4("FAM13B", "GTEx_HAA", "Discovery_Residual")

def _rver(built):
    m = re.search(r"R\s+([0-9]+\.[0-9]+\.[0-9]+)", built)
    assert m, built
    return m.group(1)

r_versions = {_rver(v["Built"]) for k, v in SW["project_rlib"].items() if k in {"GenomicSEM", "coloc", "susieR"}}
rds_versions = set(SW["rds_writer_version"].values())
assert r_versions == {"4.5.0"}, r_versions
assert rds_versions == {"4.5.0"}, rds_versions

def _apt_ver(pkg_name):
    raw = SW["apt_install_log"]["packages"][pkg_name]
    m = re.match(r"([0-9]+(?:\.[0-9]+)+)", raw)
    assert m, (pkg_name, raw)
    return m.group(1)

R_VER = "4.5.0"
GSEM_VER = SW["project_rlib"]["GenomicSEM"]["Version"]
COLOC_VER = SW["project_rlib"]["coloc"]["Version"]
SUSIE_VER = SW["project_rlib"]["susieR"]["Version"]
DT_VER = _apt_ver("r-cran-data.table")
GG_VER = _apt_ver("r-cran-ggplot2")
PW_VER = _apt_ver("r-cran-patchwork")
JL_VER = _apt_ver("r-cran-jsonlite")
PY_VER = SW["python"]["python"]
NP_VER = SW["python"]["packages"]["numpy"]
SP_VER = SW["python"]["packages"]["scipy"]
PD_VER = SW["python"]["packages"]["pandas"]
MPL_VER = SW["python"]["packages"]["matplotlib"]
PLINK_VER = re.search(r"v([0-9]+\.[0-9]+b[0-9.]+)", SW["plink"]).group(1)
ADJ_R01 = M_R01["adjbmi_joint_wald"]["AF_Yuan"]


code = must_replace(
    code,
    """f"{fmt_num(adj_ci_yuan['joint_R2_pct'], 2)}% (95% CI {fmt_num(adj_ci_yuan['ci95_lo_pct'], 2)}–"\n    f"{fmt_num(adj_ci_yuan['ci95_hi_pct'], 2)}%) of AF heritability, while epicardial adipose tissue (EAT)—which \"""",
    """f"{fmt_num(ADJ_R01['r2_point_pct'], 2)}% (3-df Wald *P* = {fmt_num(ADJ_R01['wald_p_df3'], 3)}; bounded 95% CI "\n    f"{fmt_num(ADJ_R01['ncx2_bounded_95ci_pct'][0], 2)}–{fmt_num(ADJ_R01['ncx2_bounded_95ci_pct'][1], 2)}%) of AF heritability, while epicardial adipose tissue (EAT)—which \"""",
    "DISCUSSION_MRI_CI",
)
code = must_replace(
    code,
    """f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_onesided_95_upper_pct'], 2)}%) in UK Biobank "\n    f"(**Table 1**, **Fig. 2a**). Exploratory sex-stratified UK Biobank M1 models yi""",
    """f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_onesided_95_upper_pct'], 2)}%) "\n    f"(**Table 1**, **Fig. 2a**). Exploratory sex-stratified UK Biobank M1 models yi""",
    "DUP_IN_UKB",
)
code = must_replace(
    code,
    """f"subtraction for eQTL unmasking. Although *FAM13B* is an established experimental AF effector gene—where *FAM13B* siRNA knockdown "\n    f"altered late sodium current and calcium transients in human stem-cell-derived cardiomyocytes and "\n    f"*Fam13b* knockout mice exhibited prolonged P-wave and QT intervals with increased susceptibility to "\n    f"pacing-induced arrhythmias^[{cite('tchou2023')}]—and prior multi-omic obesity–AF analyses^[{cite('wu2026')}] "\n    f"and atrial eQTL studies^[{cite('leblanc2024')}] already prioritising cardiac loci (Supplementary Table 11), \"""",
    """f"subtraction for eQTL unmasking. Although *FAM13B* is an established experimental AF effector gene—"\n    f"*FAM13B* siRNA knockdown altered late sodium current and calcium transients in human stem-cell-derived "\n    f"cardiomyocytes, and *Fam13b* knockout mice exhibited prolonged P-wave and QT intervals with increased "\n    f"susceptibility to pacing-induced arrhythmias^[{cite('tchou2023')}]—and although prior multi-omic "\n    f"obesity–AF analyses^[{cite('wu2026')}] and atrial eQTL studies^[{cite('leblanc2024')}] had already "\n    f"prioritised cardiac loci (Supplementary Table 11), \"""",
    "WU_GRAMMAR",
)
code = must_replace(
    code,
    """f"noting that conditioned *β* and SE estimates are on the GWAS-by-subtraction residual scale derived from "\n    f"approximate summary-level conditioning using 1000 Genomes European LD rather than individual-level "\n    f"joint-regression effects""",
    """f"noting that conditioned *β* and SE estimates were rescaled to the approximate two-SNP joint conditional "\n    f"scale (*β*_{{joint}} = *β** / (1 − *r*²), SE_{{joint}} = SE / √(1 − *r*²)) after summary-level "\n    f"conditioning using 1000 Genomes European LD, rather than retained on the residual score scale or treated "\n    f"as individual-level joint-regression effects""",
    "METHODS_JOINT_SCALE",
)
code = must_replace(
    code,
    "conditioned *β* and SE estimates are on the GWAS-by-subtraction residual scale rather than individual-level joint-regression effects. Conditional coloc.abf used priors *p*_{1} = 10^(−4), *p*_{2} = 10^(−4), *p*_{12} = 10^(−5); for Discovery Residual AF at *FAM13B*, conditional PP.H4 = 0.8486 (CTSN) and 0.4242 (GTEx HAA).",
    "conditioned *β* and SE estimates were rescaled to the approximate two-SNP joint conditional scale (*β*_{joint} = *β** / (1 − *r*²), SE_{joint} = SE / √(1 − *r*²)) rather than retained on the residual score scale or treated as individual-level joint-regression effects. Conditional coloc.abf used priors *p*_{1} = 10^(−4), *p*_{2} = 10^(−4), *p*_{12} = 10^(−5); for Discovery Residual AF at *FAM13B*, joint-scale conditional PP.H4 = " + f"{H4_CTSN:.4f}" + " (CTSN) and " + f"{H4_GTEX:.4f}" + " (GTEx HAA). Supplementary Data 12 compares the residual-score-scale and joint-scale conditional PP.H4 values.",
    "ST8_JOINT_SCALE",
)
old_sw = (
    'f"R 4.5.0 (GenomicSEM 0.0.5, coloc 5.2.3, susieR 0.14.2), PLINK 1.90b7.2, and Python 3.13.5 "\n'
    '    f"(numpy 2.5.5, scipy 1.18.1, pandas 3.0.6, matplotlib 3.11.2)."'
)
new_sw = (
    'f"R {R_VER} (GenomicSEM {GSEM_VER}, coloc {COLOC_VER}, susieR {SUSIE_VER}, data.table {DT_VER}, "\n'
    '    f"ggplot2 {GG_VER}, patchwork {PW_VER}, jsonlite {JL_VER}), PLINK {PLINK_VER}, and Python {PY_VER} "\n'
    '    f"(numpy {NP_VER}, scipy {SP_VER}, pandas {PD_VER}, matplotlib {MPL_VER})."'
)
code = must_replace(code, old_sw, new_sw, "SOFTWARE_VERSIONS")


_mload = 'M_R01 = json.loads((RES / "nc_r01_targeted_metrics.json").read_text())'
assert code.count(_mload) == 1, code.count(_mload)
code = code.replace(_mload, _mload + chr(10) + "ADJ_R01 = M_R01['adjbmi_joint_wald']['AF_Yuan']", 1)


_vars = {
    "R_VER": R_VER, "GSEM_VER": GSEM_VER, "COLOC_VER": COLOC_VER, "SUSIE_VER": SUSIE_VER,
    "DT_VER": DT_VER, "GG_VER": GG_VER, "PW_VER": PW_VER, "JL_VER": JL_VER,
    "PY_VER": PY_VER, "NP_VER": NP_VER, "SP_VER": SP_VER, "PD_VER": PD_VER,
    "MPL_VER": MPL_VER, "PLINK_VER": PLINK_VER,
}
_block = "".join(f"{k} = {v!r}" + chr(10) for k, v in _vars.items())
_mload = 'M_R01 = json.loads((RES / "nc_r01_targeted_metrics.json").read_text())'
assert code.count(_mload) == 1
if "R_VER = " not in code:
    code = code.replace(_mload, _mload + chr(10) + _block, 1)

OUT_SCRIPT.write_text(code)
print(f"Wrote {OUT_SCRIPT} ({len(code)} chars). Executing...")
res = subprocess.run(["python3", str(OUT_SCRIPT)], capture_output=True, text=True)
print("DOCX BUILDER EXIT:", res.returncode)
print(res.stdout[-2500:])
if res.returncode != 0:
    print("STDERR:", res.stderr[-2500:])
    raise SystemExit(res.returncode)

# 2. Copy unmodified figures (Fig1, 2, 4, 5, 6) from nc_final; keep our redrawn Fig3 in nc_R01!
for fig_num in [1, 2, 4, 5, 6]:
    for ext in ["pdf", "png"]:
        matches = list(NC_FINAL.glob(f"Fig{fig_num}_*.{ext}"))
        for m in matches:
            shutil.copy2(m, NC_R01_1 / m.name)

# Copy exact Fig 3a plotted SNPs gzipped TSV into nc_R01
shutil.copy2(RES / "nc_r01_fig3a_plotted_snps.tsv.gz", NC_R01_1 / "Source_Data_Fig3a_Plotted_SNPs.tsv.gz")

# 3. Rebuild Source_Data.xlsx directly from nc_final's sheets, REPLACING Fig3a & Fig3b with 100% EXACT plotted data & fixing PITX2 P=0!
wb_old = openpyxl.load_workbook(NC_FINAL / "Source_Data.xlsx")
wb_new = openpyxl.Workbook()
wb_new.remove(wb_new.active)

THIN_TOP = Border(top=Side(style="medium", color="000000"), bottom=Side(style="thin", color="000000"))
THIN_BOT = Border(bottom=Side(style="medium", color="000000"))
HDR_FONT = Font(name="Calibri", size=10, bold=True)
BODY_FONT = Font(name="Calibri", size=10)

def write_df_sheet(wb, name, df):
    ws = wb.create_sheet(title=name[:31])
    cols = list(df.columns)
    for c_idx, col in enumerate(cols, start=1):
        cell = ws.cell(row=1, column=c_idx, value=str(col))
        cell.font = HDR_FONT
        cell.border = THIN_TOP
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    n_rows = len(df)
    for r_idx, row in enumerate(df.itertuples(index=False), start=2):
        for c_idx, val in enumerate(row, start=1):
            if isinstance(val, float) and (math.isnan(val) or math.isinf(val)):
                val = None
            cell = ws.cell(row=r_idx, column=c_idx, value=val)
            cell.font = BODY_FONT
            if r_idx == n_rows + 1:
                cell.border = THIN_BOT
    for c_idx, col in enumerate(cols, start=1):
        max_len = max([len(str(col))] + [len(str(v)) for v in df.iloc[:50, c_idx - 1].tolist()])
        ws.column_dimensions[get_column_letter(c_idx)].width = min(max(max_len + 3, 12), 42)
    ws.freeze_panes = "A2"

for sname in wb_old.sheetnames:
    if "Fig3b" in sname or "Fig3a" in sname:
        continue
    df_s = pd.read_excel(NC_FINAL / "Source_Data.xlsx", sheet_name=sname)
    # Fix literal P=0 underflow for PITX2 rs2723298 if present
    for pcol in [c for c in df_s.columns if "p" in str(c).lower() and "prop" not in str(c).lower()]:
        if pd.api.types.is_numeric_dtype(df_s[pcol]):
            zero_mask = (df_s[pcol] == 0)
            if zero_mask.any():
                df_s[pcol] = df_s[pcol].astype(object)
                df_s.loc[zero_mask, pcol] = "<1e-300 (log10P=-431.99)"
    write_df_sheet(wb_new, sname, df_s)

# Exact Fig 3a index + 871 leads (266 residual AF + 605 common adiposity)
leads_int = pd.read_csv(RES / "phase2_leads_Intrinsic_AF.csv")
leads_int["Stream"] = "Residual AF (266 lead loci)"
leads_adp = pd.read_csv(RES / "phase2_leads_Adiposity_Factor.csv")
leads_adp["Stream"] = "Common adiposity factor (605 lead loci; not adiposity-mediated AF loci)"
f3a_leads = pd.concat([leads_int, leads_adp], ignore_index=True)
f3a_index = pd.DataFrame([
    {"Component": "Full plotted Miami SNP table (exact 153,353 points)", "File": "Source_Data_Fig3a_Plotted_SNPs.tsv.gz",
     "Rows": M_R01["fig3a_exact"]["n_plotted_total"],
     "Rule": "All SNPs with P <= 0.001 (29,054 Residual AF + 74,299 Common Adiposity) + 25,000 seeded background SNPs/stream (seed=2026) from 1,127,630 HapMap3 SNPs"},
    {"Component": "Genome-wide significant lead loci", "File": "Sheet Fig3a_Miami_871_Leads", "Rows": len(f3a_leads),
     "Rule": "266 Residual AF lead loci + 605 Common Adiposity Factor lead loci (PLINK 1.9 clumping r2<0.1, 500 kb)"},
])
write_df_sheet(wb_new, "Fig3a_Plotted_Index", f3a_index)
write_df_sheet(wb_new, "Fig3a_Miami_871_Leads", f3a_leads)

# Exact Fig 3b: ALL 266 plotted discovery residual AF leads!
f3b_exact = pd.read_csv(RES / "nc_r01_fig3b_266_plotted_leads.tsv", sep="\t")
assert len(f3b_exact) == 266, f"Expected 266 Fig 3b rows, got {len(f3b_exact)}"
write_df_sheet(wb_new, "Fig3b_UKB_266_ResLeads", f3b_exact)

# Add BMI-only vs M1 benchmark + Adjusted-MRI 3-df Wald + Corrected Joint-Scale Conditional ABF sheets
bmi_rows = []
for cohort, d in M_R01["bmi_vs_m1"].items():
    bmi_rows.append({
        "AF cohort": cohort, "Same-input BMI rg": d["bmi_rg"], "Same-input BMI R2 (%)": d["bmi_r2_pct"],
        "6-trait M1 R2 (%)": d["m1_r2_pct"], "Delta R2 (pp)": d["delta_r2_pp"],
        "Joint SE (pp)": d["delta_se_pp"], "95% CI lower (pp)": d["delta_wald_ci95_pp"][0],
        "95% CI upper (pp)": d["delta_wald_ci95_pp"][1], "Two-sided P": d["delta_p_two_sided"]
    })
write_df_sheet(wb_new, "Table1_BMI_vs_M1_Delta", pd.DataFrame(bmi_rows))

adj_rows = []
for cohort, d in M_R01["adjbmi_joint_wald"].items():
    adj_rows.append({
        "AF cohort": cohort, "Joint R2 (%)": d["r2_point_pct"], "3-df Wald chi2": d["wald_chi2_df3"],
        "3-df Wald P": d["wald_p_df3"], "Expected R2 under H0 (%)": d["expected_r2_under_null_pct"],
        "Bounded 95% CI lower (%)": d["ncx2_bounded_95ci_pct"][0], "Bounded 95% CI upper (%)": d["ncx2_bounded_95ci_pct"][1],
        "One-sided 95% upper (%)": d["ncx2_onesided_95_upper_pct"]
    })
write_df_sheet(wb_new, "Table1_AdjMRI_3df_Wald", pd.DataFrame(adj_rows))

wb_new.save(NC_R01_1 / "Source_Data.xlsx")
print(f"Saved Source_Data.xlsx with {len(wb_new.sheetnames)} sheets (Fig3b rows = {len(f3b_exact)}).")

# Copy Reporting Summary PDF & update NC_Submission_Checklist.md
shutil.copy2(NC_FINAL / "Nature_Portfolio_Reporting_Summary.pdf", NC_R01_1 / "Nature_Portfolio_Reporting_Summary.pdf")

# Generate MD5_MANIFEST.txt inside nc_R01/
manifest_lines = []
for p in sorted(NC_R01_1.iterdir()):
    if p.is_file() and p.name != "MD5_MANIFEST.txt":
        h = hashlib.md5(p.read_bytes()).hexdigest()
        manifest_lines.append(f"{h}  {p.name}")
(NC_R01_1 / "MD5_MANIFEST.txt").write_text("\n".join(manifest_lines) + "\n")
print(f"Wrote MD5_MANIFEST.txt ({len(manifest_lines)} files) in {NC_R01_1}")
