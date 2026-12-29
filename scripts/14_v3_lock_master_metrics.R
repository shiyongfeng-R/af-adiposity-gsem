#!/usr/bin/env Rscript
# Stage V3-1 Final Lock: Merge verified v2.0 + all 6 v3.0 P0/P1 modules into master_metrics.json (v3.0_nc_final_locked)
# and execute automated cross-file consistency assertions (0 FAIL).

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(jsonlite)
  library(data.table)
})

BASE <- "/workspace/af_adiposity_gsem"
RES  <- file.path(BASE, "results")

m2_src <- file.path(RES, "master_metrics.json")
if (fromJSON(m2_src, simplifyVector = FALSE)$version == "2.0_major_revision_locked") {
  file.copy(m2_src, file.path(RES, "master_metrics_v2_backup.json"), overwrite = TRUE)
}
m2 <- fromJSON(file.path(RES, "master_metrics_v2_backup.json"), simplifyVector = FALSE)

p01 <- fromJSON(file.path(RES, "v3_ukb_internal_decomp_summary.json"), simplifyVector = FALSE)
p02 <- fromJSON(file.path(RES, "v3_nonukb_bmi_sensitivity.json"), simplifyVector = FALSE)
p03 <- fromJSON(file.path(RES, "v3_usergwas_validation_summary.json"), simplifyVector = FALSE)
p04 <- fromJSON(file.path(RES, "v3_sensitivity_ci_power.json"), simplifyVector = FALSE)
p11 <- fromJSON(file.path(RES, "v3_finemapping_summary.json"), simplifyVector = FALSE)
p12 <- fromJSON(file.path(RES, "v3_cross_tissue_summary.json"), simplifyVector = FALSE)

# Verify all required TSV deliverables exist and are non-empty
req_files <- c(
  "v3_ukb_internal_decomposition.tsv",
  "v3_ukb_internal_decomp_summary.json",
  "gwas_UKB_internal_decomp_hm3.tsv.gz",
  "v3_ldsc_intercept_9x9.tsv",
  "v3_nonukb_bmi_sensitivity.json",
  "v3_usergwas_validation_427.tsv",
  "v3_usergwas_validation_fam13b_hivep3.tsv",
  "v3_usergwas_validation_summary.json",
  "v3_427_loci_with_ci.tsv",
  "v3_threshold_sensitivity.tsv",
  "v3_qsnp_multimodel_sensitivity.tsv",
  "v3_sensitivity_ci_power.json",
  "v3_region_FAM13B.tsv",
  "v3_region_HIVEP3.tsv",
  "v3_finemapping_summary.json",
  "v3_cross_tissue_coloc_matrix.tsv",
  "v3_cross_tissue_summary.json",
  "v3_ld_aware_enrichment.tsv"
)
checks <- list()
add_check <- function(name, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- list(check = name, status = if (isTRUE(ok)) "PASS" else "FAIL", detail = detail)
}

for (f in req_files) {
  fp <- file.path(RES, f)
  add_check(paste0("file_exists:", f), file.exists(fp) && file.info(fp)$size > 100, sprintf("bytes=%s", if (file.exists(fp)) file.info(fp)$size else 0))
}

# Automated numerical cross-checks
add_check("P0-1_266_matched", p01$replication_266_residual_leads$n_matched == 266, paste0("n=", p01$replication_266_residual_leads$n_matched))
add_check("P0-1_266_vs_ukb_res_r_gt_0.95", p01$replication_266_residual_leads$vs_ukb_residual$pearson_r > 0.95, sprintf("r=%.4f", p01$replication_266_residual_leads$vs_ukb_residual$pearson_r))
add_check("P0-1_13_loci_all_ge_20pct_ukb", p01$adiposity_13_loci_replication$n_prop_ge_20pct_in_ukb == 13, paste0(p01$adiposity_13_loci_replication$n_prop_ge_20pct_in_ukb, "/13"))
add_check("P0-2_locke_ukb_intercept_near_zero", abs(p02$nonukb_giant_bmi_locke2015$AF_UKB$ldsc_cross_trait_intercept) < 0.05, sprintf("I=%.4f", p02$nonukb_giant_bmi_locke2015$AF_UKB$ldsc_cross_trait_intercept))
add_check("P0-2_locke_ukb_rg_sig", p02$nonukb_giant_bmi_locke2015$AF_UKB$rg_p < 1e-10, sprintf("P=%.2e", p02$nonukb_giant_bmi_locke2015$AF_UKB$rg_p))
add_check("P0-3_427_beta_r_exact", p03$validation_427_leads$beta_direct$pearson_r > 0.999999, sprintf("r=%.8f", p03$validation_427_leads$beta_direct$pearson_r))
add_check("P0-3_427_Q_SNP_r_gt_0.99", p03$validation_427_leads$Q_SNP$pearson_r > 0.99, sprintf("r=%.6f", p03$validation_427_leads$Q_SNP$pearson_r))
add_check("P0-3_FAM13B_coloc_ug_match", p03$coloc_usergwas_verification$FAM13B$abs_diff_PP_H4 < 0.001, sprintf("diff=%.2e", p03$coloc_usergwas_verification$FAM13B$abs_diff_PP_H4))
add_check("P0-3_HIVEP3_coloc_ug_match", p03$coloc_usergwas_verification$HIVEP3$abs_diff_PP_H4 < 0.005, sprintf("diff=%.2e", p03$coloc_usergwas_verification$HIVEP3$abs_diff_PP_H4))
add_check("P0-4_427_ci_rows", nrow(fread(file.path(RES, "v3_427_loci_with_ci.tsv"))) == 427, "n=427")
add_check("P0-4_h2_reconciliation_within_1pct", abs(p04$h2_reconciliation$diff_ratio_minus_1minusR2_pct) < 1.0, sprintf("diff=%+.2f%%", p04$h2_reconciliation$diff_ratio_minus_1minusR2_pct))
add_check("P1-1_FAM13B_ctsn_susie_gt_0.99", p11$FAM13B$ctsn_susie$coloc_susie_res$max_PP_H4 > 0.99, sprintf("H4=%.4f", p11$FAM13B$ctsn_susie$coloc_susie_res$max_PP_H4))
add_check("P1-1_FAM13B_gtex_haa_susie_gt_0.99", p11$FAM13B$gtex_haa_susie$coloc_susie_res$max_PP_H4 > 0.99, sprintf("H4=%.4f", p11$FAM13B$gtex_haa_susie$coloc_susie_res$max_PP_H4))
add_check("P1-2_7_tissues_present", length(unique(fread(file.path(RES, "v3_cross_tissue_coloc_matrix.tsv"))$tissue)) == 7, "7 tissues")

n_fail <- sum(sapply(checks, function(x) x$status != "PASS"))
n_pass <- sum(sapply(checks, function(x) x$status == "PASS"))
cat(sprintf("[V3-LOCK] Consistency checks: %d/%d PASS, %d FAIL\n", n_pass, length(checks), n_fail))
stopifnot(n_fail == 0L)

# Build master_metrics.json v3.0
m3 <- m2
m3$version <- "3.0_nc_final_locked"
m3$locked_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
m3$recommended_title <- "Genomic decomposition of atrial fibrillation reveals shared and distinct genetic architectures with adiposity"
m3$v3_p0_1_ukb_internal_decomposition <- p01
m3$v3_p0_2_intercept_and_nonukb_bmi   <- p02
m3$v3_p0_3_usergwas_exact_validation  <- p03
m3$v3_p0_4_sensitivity_ci_power       <- p04
m3$v3_p1_1_fam13b_hivep3_finemapping  <- p11
m3$v3_p1_2_cross_tissue_coloc         <- p12
m3$v3_consistency_audit <- list(n_pass = n_pass, n_fail = n_fail, checks = checks)

write_json(m3, file.path(RES, "master_metrics.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat(sprintf("[V3-LOCK] Locked %s (%d bytes)\n", file.path(RES, "master_metrics.json"), file.info(file.path(RES, "master_metrics.json"))$size))
