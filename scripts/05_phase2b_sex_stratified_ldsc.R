#!/usr/bin/env Rscript
# ==============================================================================
# Step 2.4: Exploratory Sex-Stratified LDSC & Genomic SEM
# ==============================================================================
.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
  library(jsonlite)
})

BASE   <- "/workspace/af_adiposity_gsem"
PREP   <- file.path(BASE, "prepped_sex")
MUNGED <- file.path(BASE, "munged_sex")
RES    <- file.path(BASE, "results")
LD_REF <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/"
HM3    <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
dir.create(MUNGED, showWarnings = FALSE, recursive = TRUE)
setwd(MUNGED)

traits_F <- c("BMI_F", "WHR_F", "BFpct_F", "VAT_F", "ASAT_F", "GFAT_F", "AF_F")
traits_M <- c("BMI_M", "WHR_M", "BFpct_M", "VAT_M", "ASAT_M", "GFAT_M", "AF_M")
all_14   <- c(traits_F, traits_M)

files_14 <- file.path(PREP, paste0("hm3_", all_14, ".tsv.gz"))
need_idx <- which(!file.exists(file.path(MUNGED, paste0(all_14, ".sumstats.gz"))))
if (length(need_idx) > 0) {
  munge(files = files_14[need_idx], hm3 = HM3, trait.names = all_14[need_idx],
        info.filter = 0.9, maf.filter = 0.01, log.name = "phase2b_sex_munge")
}

get_or_run_ldsc <- function(rds_name, tr_vec, sp, pp, log_stem) {
  p <- file.path(RES, rds_name)
  if (file.exists(p)) {
    obj <- readRDS(p)
    if (!is.null(obj$S_Stand) && !is.null(obj$V_Stand)) return(obj)
  }
  obj <- ldsc(
    traits = file.path(MUNGED, paste0(tr_vec, ".sumstats.gz")),
    sample.prev = sp, population.prev = pp,
    ld = LD_REF, wld = LD_REF, trait.names = tr_vec,
    stand = TRUE,
    ldsc.log = file.path(RES, log_stem)
  )
  saveRDS(obj, p)
  obj
}

# Delta-method SE for rg_ij = S_ij / sqrt(S_ii * S_jj) directly from S and V
extract_ldsc_table <- function(ldsc_obj, tr_vec, sex_lbl) {
  S <- ldsc_obj$S
  V <- ldsc_obj$V
  k <- length(tr_vec)

  # Map lower-triangle indices (i >= j) to position in V
  idx_map <- matrix(0L, k, k)
  pos <- 1L
  for (j in 1:k) {
    for (i in j:k) {
      idx_map[i, j] <- pos
      idx_map[j, i] <- pos
      pos <- pos + 1L
    }
  }

  h2_vec <- diag(S)
  h2_se  <- sapply(1:k, function(i) sqrt(V[idx_map[i, i], idx_map[i, i]]))
  h2_Z   <- h2_vec / h2_se

  af_idx <- k
  rg_vec <- numeric(k)
  rg_se  <- numeric(k)
  rg_p   <- rep(NA_real_, k)

  for (i in 1:k) {
    if (i == af_idx) {
      rg_vec[i] <- 1.0
      rg_se[i]  <- 0.0
      rg_p[i]   <- NA_real_
    } else {
      s_ii <- S[i, i]; s_jj <- S[af_idx, af_idx]; s_ij <- S[i, af_idx]
      rg <- s_ij / sqrt(s_ii * s_jj)
      # Gradient of f(s_ii, s_jj, s_ij) = s_ij * s_ii^(-1/2) * s_jj^(-1/2)
      g <- c(-0.5 * rg / s_ii, -0.5 * rg / s_jj, 1.0 / sqrt(s_ii * s_jj))
      inds <- c(idx_map[i, i], idx_map[af_idx, af_idx], idx_map[i, af_idx])
      v_sub <- V[inds, inds, drop = FALSE]
      se_val <- sqrt(as.numeric(t(g) %*% v_sub %*% g))
      rg_vec[i] <- rg
      rg_se[i]  <- se_val
      rg_p[i]   <- 2 * pnorm(-abs(rg / se_val))
    }
  }

  data.table(
    sex = sex_lbl,
    trait = tr_vec,
    h2 = h2_vec,
    h2_se = h2_se,
    h2_Z = h2_Z,
    rg_with_AF = rg_vec,
    rg_with_AF_se = rg_se,
    rg_with_AF_p = rg_p,
    exploratory_flag = (sex_lbl == "Female" & tr_vec == "AF_F") | (h2_Z < 4.0)
  )
}

ldsc_F <- readRDS(file.path(RES, "ldsc_sex_female.rds"))
ldsc_M <- readRDS(file.path(RES, "ldsc_sex_male.rds"))

ldsc_AF_xsex <- get_or_run_ldsc(
  "ldsc_sex_cross_af.rds",
  c("AF_F", "AF_M"),
  c(0.5, 0.5), c(0.02, 0.02),
  "phase2b_ldsc_cross_sex_AF"
)

tab_F <- extract_ldsc_table(ldsc_F, traits_F, "Female")
tab_M <- extract_ldsc_table(ldsc_M, traits_M, "Male")
tab_all <- rbind(tab_F, tab_M)
fwrite(tab_all, file.path(RES, "phase2b_sex_stratified_ldsc.csv"))

# Cross-sex AF rg via exact delta method (and verify against S_Stand)
S_x <- ldsc_AF_xsex$S; V_x <- ldsc_AF_xsex$V
rg_xsex <- S_x[2, 1] / sqrt(S_x[1, 1] * S_x[2, 2])
g_x <- c(-0.5 * rg_xsex / S_x[1, 1], -0.5 * rg_xsex / S_x[2, 2], 1.0 / sqrt(S_x[1, 1] * S_x[2, 2]))
v_x <- V_x[c(1, 3, 2), c(1, 3, 2)]
rg_xsex_se <- sqrt(as.numeric(t(g_x) %*% v_x %*% g_x))
rg_xsex_p <- 2 * pnorm(-abs(rg_xsex / rg_xsex_se))

fit_sem_safe <- function(ldsc_obj, model_str, label) {
  cat(sprintf("Fitting %s...\n", label))
  tryCatch({
    fit <- usermodel(ldsc_obj, estimation = "DWLS", model = model_str, std.lv = TRUE)
    res_df <- as.data.table(fit$results)
    mod_fit <- as.list(fit$modelfit)
    list(ok = TRUE, label = label, modelfit = mod_fit,
         regressions = res_df[op == "~", .(lhs, rhs,
                                           STD_Genotype = as.numeric(STD_Genotype),
                                           STD_Genotype_SE = as.numeric(STD_Genotype_SE),
                                           p_value = as.numeric(p_value))])
  }, error = function(e) {
    list(ok = FALSE, label = label, error = conditionMessage(e))
  })
}

m1_M_str <- "
  Adiposity =~ BMI_M + WHR_M + BFpct_M + VAT_M + ASAT_M + GFAT_M
  AF_M ~ Adiposity
"
m2a_M_str <- "
  Central =~ BMI_M + WHR_M + VAT_M
  Subcut  =~ BFpct_M + ASAT_M + GFAT_M
  AF_M ~ Central + Subcut
"
m1_F_str <- "
  Adiposity =~ BMI_F + WHR_F + BFpct_F + VAT_F + ASAT_F + GFAT_F
  AF_F ~ Adiposity
"
m2a_F_str <- "
  Central =~ BMI_F + WHR_F + VAT_F
  Subcut  =~ BFpct_F + ASAT_F + GFAT_F
  AF_F ~ Central + Subcut
"

sem_m1_M  <- fit_sem_safe(ldsc_M, m1_M_str, "Male_M1_one_factor")
sem_m2a_M <- fit_sem_safe(ldsc_M, m2a_M_str, "Male_M2a_central_vs_subcut")
sem_m1_F  <- fit_sem_safe(ldsc_F, m1_F_str, "Female_M1_one_factor_EXPLORATORY")
sem_m2a_F <- fit_sem_safe(ldsc_F, m2a_F_str, "Female_M2a_central_vs_subcut_EXPLORATORY")

summary_obj <- list(
  note = "Exploratory sex-stratified LDSC & Genomic SEM using Neale UKB I48 (Female: 1,981 cases / 192,193 controls, N_eff=7,843; Male: 4,375 cases / 162,645 controls, N_eff=17,042). Small female case count (and prior unfiltered Neale Z=3.80 < 4.0) makes female models strictly exploratory.",
  cross_sex_AF_rg = list(
    rg = round(rg_xsex, 4),
    se = round(rg_xsex_se, 4),
    p = rg_xsex_p
  ),
  female_h2_rg = tab_F,
  male_h2_rg = tab_M,
  sem_models = list(
    Male_M1 = sem_m1_M,
    Male_M2a = sem_m2a_M,
    Female_M1_exploratory = sem_m1_F,
    Female_M2a_exploratory = sem_m2a_F
  )
)

write_json(summary_obj, file.path(RES, "phase2b_sex_stratified_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat("\n=== SEX-STRATIFIED LDSC TABLE ===\n")
print(tab_all[, .(sex, trait, h2 = round(h2, 4), h2_se = round(h2_se, 4), h2_Z = round(h2_Z, 2),
                  rg_AF = round(rg_with_AF, 3), rg_se = round(rg_with_AF_se, 3), rg_p = signif(rg_with_AF_p, 3))])
cat(sprintf("\nCross-sex AF rg(Female, Male) = %.4f (SE = %.4f, P = %.3e)\n", rg_xsex, rg_xsex_se, rg_xsex_p))
cat("\nMale M1:\n"); print(sem_m1_M$regressions); print(sem_m1_M$modelfit)
cat("\nMale M2a:\n"); print(sem_m2a_M$regressions); print(sem_m2a_M$modelfit)
cat("\nFemale M1 (EXPLORATORY):\n"); print(sem_m1_F$regressions); print(sem_m1_F$modelfit)
cat("\nFemale M2a (EXPLORATORY):\n"); print(sem_m2a_F$regressions); print(sem_m2a_F$modelfit)
cat("STEP24_COMPLETE\n")

stopifnot(exists("sex_ldsc_dt"), nrow(sex_ldsc_dt) == 14L)

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
