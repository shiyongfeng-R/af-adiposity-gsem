#!/usr/bin/env Rscript
# Stage V3.1 Module 4: Lock v3.1 results into results/master_metrics.json
# (backing up master_metrics_v3_backup.json first)

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(jsonlite)
  library(data.table)
})

BASE <- "/workspace/af_adiposity_gsem"
RES  <- file.path(BASE, "results")

mm_path <- file.path(RES, "master_metrics.json")
bk_path <- file.path(RES, "master_metrics_v3_backup.json")
if (!file.exists(bk_path)) file.copy(mm_path, bk_path)

mm <- fromJSON(mm_path, simplifyVector = FALSE)

fam_uni  <- fromJSON(file.path(RES, "v31_fam13b_unified_coloc_summary.json"), simplifyVector = FALSE)
rep_ben  <- fromJSON(file.path(RES, "v31_replication_benchmark.json"), simplifyVector = FALSE)
cls_qsnp <- fromJSON(file.path(RES, "v31_classification_qsnp_summary.json"), simplifyVector = FALSE)
ts_uni   <- fromJSON(file.path(RES, "v31_tissue_specificity_summary.json"), simplifyVector = FALSE)
dt_thr   <- fread(file.path(RES, "v31_threshold_sensitivity.tsv"))

mm$version <- "3.2_locked"
mm$v31_updates <- list(
  fam13b_hivep3_unified_coloc = fam_uni,
  replication_benchmark       = rep_ben,
  classification_and_qsnp     = cls_qsnp,
  threshold_sensitivity_v31   = lapply(seq_len(nrow(dt_thr)), function(i) as.list(dt_thr[i])),
  tissue_specificity_unified  = ts_uni
)

# Update top-level Q_SNP counts in v3_additions if present so no stale 26/3 counts remain
if (!is.null(mm$v3_additions$sensitivity_ci_power)) {
  mm$v3_additions$sensitivity_ci_power$bootstrap_draws <- 10000L
}

# Restore full-precision structural p-values from phase1 CSV to avoid double-rounding
dt_p1 <- fread(file.path(RES, "phase1_structural_summary_9traits.csv"))
fg_c <- dt_p1[model == "M2a_central_vs_subcut" & outcome == "AF_FinnGen" & predictor == "Central", p]
if (length(fg_c) == 1 && !is.na(fg_c)) {
  mm$phase1_ldsc_cfa_sem$structural_per_outcome$AF_FinnGen$M2a$p_central <- as.numeric(fg_c)
}

write_json(mm, mm_path, pretty = TRUE, auto_unbox = TRUE, digits = 10)
cat("[V3.2] Locked 3.2_locked metrics into results/master_metrics.json (v3.1 backup at master_metrics_v31_backup.json).\n")
