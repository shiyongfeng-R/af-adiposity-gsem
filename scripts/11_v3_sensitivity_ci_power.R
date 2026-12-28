#!/usr/bin/env Rscript
# Stage V3-1 Module P0-4:
#   4A. 427-Locus Proportion 95% CIs (10,000 parametric bootstrap draws + delta method) & threshold sensitivity (10/20/30/50% x FDR/nominal)
#   4B. FTO, TMEM18, SNRPC 6-trait standardised effects & 4-model sensitivity (1-factor, 2-factor M2a, 5-trait excl WHR, BMI-only)
#   4C. Full-precision h2 reconciliation, AF prevalence sensitivity (1/2/3/5%), M2a TOST/80%-power MDD, adjBMI R2 95% CIs, & sex-stratified M1 Wald test

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(GenomicSEM)
  library(data.table)
  library(jsonlite)
})
setDTthreads(6)

BASE <- "/workspace/af_adiposity_gsem"
RES  <- file.path(BASE, "results")

t0 <- proc.time()
set.seed(20261229)

SS7    <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
ldsc9  <- readRDS(file.path(RES, "ldsc_primary_9traits.rds"))
dt_427 <- fread(file.path(RES, "step22_427_AF_loci_decomposition_v2.tsv"))
traits6 <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT")

sub_cov <- function(covstruc, keep) {
  kk <- ncol(covstruc$S)
  idx <- matrix(0L, kk, kk)
  idx[lower.tri(idx, diag = TRUE)] <- seq_len(kk * (kk + 1) / 2)
  idx[upper.tri(idx)] <- t(idx)[upper.tri(idx)]
  sel <- idx[keep, keep][lower.tri(idx[keep, keep], diag = TRUE)]
  list(
    V = covstruc$V[sel, sel, drop = FALSE],
    S = covstruc$S[keep, keep, drop = FALSE],
    I = covstruc$I[keep, keep, drop = FALSE],
    N = covstruc$N[sel],
    m = covstruc$m,
    V_Stand = covstruc$V_Stand[sel, sel, drop = FALSE],
    S_Stand = covstruc$S_Stand[keep, keep, drop = FALSE]
  )
}
ldsc7 <- sub_cov(ldsc9, 1:7)
ldsc6 <- sub_cov(ldsc9, 1:6)

# Refit M1 to get exact lam7 and gamma7
mod_m1 <- '
  Adiposity =~ NA*BMI + WHR + BFpct + VAT + ASAT + GFAT
  Adiposity ~~ 1*Adiposity
  AF_Yuan ~ Adiposity
'
fit_m1 <- usermodel(ldsc7, estimation = "DWLS", model = mod_m1, CFIcalc = TRUE, std.lv = TRUE)
r_m1   <- fit_m1$results
lam7   <- r_m1$Unstand_Est[r_m1$lhs == "Adiposity" & r_m1$op == "=~"]
names(lam7) <- r_m1$rhs[r_m1$lhs == "Adiposity" & r_m1$op == "=~"]
lam7   <- lam7[traits6]
gamma7    <- r_m1$Unstand_Est[r_m1$lhs == "AF_Yuan" & r_m1$op == "~" & r_m1$rhs == "Adiposity"]
gamma7_se <- as.numeric(r_m1$Unstand_SE[r_m1$lhs == "AF_Yuan" & r_m1$op == "~" & r_m1$rhs == "Adiposity"])
gamma7_std    <- r_m1$STD_Genotype[r_m1$lhs == "AF_Yuan" & r_m1$op == "~" & r_m1$rhs == "Adiposity"]
gamma7_std_se <- as.numeric(r_m1$STD_Genotype_SE[r_m1$lhs == "AF_Yuan" & r_m1$op == "~" & r_m1$rhs == "Adiposity"])

# ------------------------------------------------------------------
# 4A. Parametric Bootstrap (10,000 draws) & Delta-Method 95% CIs for all 427 loci
# ------------------------------------------------------------------
cat("[P0-4A] Computing 10,000-draw parametric bootstrap + delta-method 95% CIs for 427 loci...\n")
dt_ss427 <- as.data.table(SS7)[match(dt_427$SNP, SS7$SNP)]
stopifnot(all(dt_ss427$SNP == dt_427$SNP))

S6_427 <- as.matrix(dt_ss427[, paste0("se.", traits6), with = FALSE])
W6_427 <- 1 / (S6_427^2)
A6_427 <- sweep(W6_427, 2, lam7, "*") / as.vector(W6_427 %*% (lam7^2))
AS6_427 <- A6_427 * S6_427
# Exact Cov(beta_total, beta_indirect) = gamma7 * se_total * (AS6 %*% I7[7, 1:6])
cov_tot_ind <- gamma7 * dt_427$se_total * as.vector(AS6_427 %*% ldsc7$I[7, 1:6])
# Include LDSC intercept on se_total^2 and se_indirect^2 (matching DWLS variance)
var_tot <- ldsc7$I[7, 7] * dt_427$se_total^2
var_ind <- dt_427$se_indirect^2

n_boot <- 10000L
ci_lo_boot <- numeric(nrow(dt_427))
ci_hi_boot <- numeric(nrow(dt_427))
ci_lo_delt <- numeric(nrow(dt_427))
ci_hi_delt <- numeric(nrow(dt_427))
se_prop_delt <- numeric(nrow(dt_427))

for (i in seq_len(nrow(dt_427))) {
  bt <- dt_427$beta_total[i]
  bi <- dt_427$beta_indirect[i]
  vt <- var_tot[i]
  vi <- var_ind[i]
  cv <- cov_tot_ind[i]
  # Delta method for ratio X/Y = bi/bt
  vr <- (vi / bt^2) + (bi^2 * vt / bt^4) - 2 * (bi * cv / bt^3)
  sr <- sqrt(max(vr, 0))
  se_prop_delt[i] <- sr
  ci_lo_delt[i] <- (bi / bt) - 1.959964 * sr
  ci_hi_delt[i] <- (bi / bt) + 1.959964 * sr
  # Parametric bootstrap from bivariate normal (bt, bi)
  rho <- max(min(cv / sqrt(vt * vi), 0.999999), -0.999999)
  z1 <- rnorm(n_boot)
  z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n_boot)
  bt_sim <- bt + sqrt(vt) * z1
  bi_sim <- bi + sqrt(vi) * z2
  pr_sim <- bi_sim / bt_sim
  qs <- quantile(pr_sim, probs = c(0.025, 0.975), na.rm = TRUE)
  ci_lo_boot[i] <- qs[1]
  ci_hi_boot[i] <- qs[2]
}

dt_427_ci <- copy(dt_427)
dt_427_ci[, ":="(
  q_indirect_bh   = p.adjust(p_indirect, method = "BH"),
  cov_total_ind   = cov_tot_ind,
  prop_se_delta   = se_prop_delt,
  prop_ci95_lo_delta = ci_lo_delt,
  prop_ci95_hi_delta = ci_hi_delt,
  prop_ci95_lo_boot  = ci_lo_boot,
  prop_ci95_hi_boot  = ci_hi_boot
)]
fwrite(dt_427_ci, file.path(RES, "v3_427_loci_with_ci.tsv"), sep = "\t")

# Threshold sensitivity table (10%, 20%, 30%, 50% x BH q < 0.05 vs nominal P < 0.05)
thresh_list <- list()
for (th in c(0.10, 0.20, 0.30, 0.50)) {
  n_fdr <- sum(dt_427_ci$prop_adip_component >= th & dt_427_ci$q_indirect_bh < 0.05 & !dt_427_ci$opposite_dir, na.rm = TRUE)
  n_nom <- sum(dt_427_ci$prop_adip_component >= th & dt_427_ci$p_indirect < 0.05 & !dt_427_ci$opposite_dir, na.rm = TRUE)
  n_gws <- sum(dt_427_ci$prop_adip_component >= th & dt_427_ci$p_indirect < 5e-8 & !dt_427_ci$opposite_dir, na.rm = TRUE)
  thresh_list[[length(thresh_list) + 1L]] <- data.table(
    prop_threshold_pct = th * 100,
    n_nominal_p05 = n_nom,
    n_fdr_q05     = n_fdr,
    n_gws_5e8     = n_gws,
    genes_fdr_q05 = paste(dt_427_ci[prop_adip_component >= th & q_indirect_bh < 0.05 & !opposite_dir][order(-prop_adip_component)]$nearest_gene, collapse = ", ")
  )
}
dt_thresh <- rbindlist(thresh_list)
fwrite(dt_thresh, file.path(RES, "v3_threshold_sensitivity.tsv"), sep = "\t")

# ------------------------------------------------------------------
# 4B. FTO, TMEM18, SNRPC 6-Trait Effects & 4-Model Sensitivity
# ------------------------------------------------------------------
cat("[P0-4B] Running multi-model sensitivity for FTO, TMEM18, SNRPC (all 3 Q_SNP-heterogeneous adiposity loci)...\n")
target3 <- dt_427_ci[nearest_gene %in% c("FTO", "TMEM18", "SNRPC") & category == "Adiposity_Mediated"]
stopifnot(nrow(target3) == 3L)

# Fit Model (ii) M2a 2-factor (Central + Subcut)
mod_m2a <- '
  Central =~ NA*WHR + VAT + BMI
  Subcut  =~ NA*BFpct + ASAT + GFAT
  Central ~~ 1*Central
  Subcut  ~~ 1*Subcut
  Central ~~ Subcut
  AF_Yuan ~ Central + Subcut
'
fit_m2a <- usermodel(ldsc7, estimation = "DWLS", model = mod_m2a, CFIcalc = TRUE, std.lv = TRUE)
r_m2a   <- fit_m2a$results
lam_c   <- setNames(r_m2a$Unstand_Est[r_m2a$lhs == "Central" & r_m2a$op == "=~"],
                    r_m2a$rhs[r_m2a$lhs == "Central" & r_m2a$op == "=~"])[c("WHR", "VAT", "BMI")]
lam_s   <- setNames(r_m2a$Unstand_Est[r_m2a$lhs == "Subcut"  & r_m2a$op == "=~"],
                    r_m2a$rhs[r_m2a$lhs == "Subcut"  & r_m2a$op == "=~"])[c("BFpct", "ASAT", "GFAT")]
g_c     <- r_m2a$Unstand_Est[r_m2a$lhs == "AF_Yuan" & r_m2a$op == "~" & r_m2a$rhs == "Central"]
g_s     <- r_m2a$Unstand_Est[r_m2a$lhs == "AF_Yuan" & r_m2a$op == "~" & r_m2a$rhs == "Subcut"]

# Fit Model (iii) 5-trait excluding WHR (indices c(1, 3, 4, 5, 6, 7))
ldsc6_nowhr <- sub_cov(ldsc9, c(1, 3, 4, 5, 6, 7))
traits5 <- c("BMI", "BFpct", "VAT", "ASAT", "GFAT")
mod_5t <- '
  Adip5 =~ NA*BMI + BFpct + VAT + ASAT + GFAT
  Adip5 ~~ 1*Adip5
  AF_Yuan ~ Adip5
'
fit_5t <- usermodel(ldsc6_nowhr, estimation = "DWLS", model = mod_5t, CFIcalc = TRUE, std.lv = TRUE)
r_5t   <- fit_5t$results
lam_5t <- setNames(r_5t$Unstand_Est[r_5t$lhs == "Adip5" & r_5t$op == "=~"],
                   r_5t$rhs[r_5t$lhs == "Adip5" & r_5t$op == "=~"])[traits5]
g_5t   <- r_5t$Unstand_Est[r_5t$lhs == "AF_Yuan" & r_5t$op == "~" & r_5t$rhs == "Adip5"]

# Fit Model (iv) BMI-only (indices c(1, 7))
ldsc2_bmi <- sub_cov(ldsc9, c(1, 7))
mod_bmi <- '
  F_BMI =~ 1*BMI
  BMI ~~ 0*BMI
  AF_Yuan ~ F_BMI
'
fit_bmi <- usermodel(ldsc2_bmi, estimation = "DWLS", model = mod_bmi, CFIcalc = FALSE, std.lv = TRUE)
r_bmi   <- fit_bmi$results
g_bmi_unstd <- r_bmi$Unstand_Est[r_bmi$lhs == "AF_Yuan" & r_bmi$op == "~" & r_bmi$rhs == "F_BMI"]
# On standardized per-SD BMI scale (since SS7 beta.BMI is already per-SD):
# Note F_BMI variance = S[1,1] = h2_BMI; gamma_per_SD_BMI = cov_g(BMI, AF_Yuan) / h2_BMI = g_bmi_unstd / sqrt(S[1,1])?
# Wait: in mod_bmi with std.lv=TRUE, F_BMI =~ NA*BMI would give std.lv=1; with 1*BMI, F_BMI has var=S[1,1], so Unstand_Est = S[1,7]/S[1,1] directly!
g_bmi_ratio <- ldsc9$S[1, 7] / ldsc9$S[1, 1]

mm_rows <- list()
for (i in seq_len(nrow(target3))) {
  snp_i <- target3$SNP[i]
  row_s <- as.data.table(SS7)[SNP == snp_i]
  bt    <- target3$beta_total[i]
  # 6-trait effects
  b6 <- sapply(traits6, function(tr) row_s[[paste0("beta.", tr)]])
  s6 <- sapply(traits6, function(tr) row_s[[paste0("se.", tr)]])
  p6 <- 2 * pnorm(-abs(b6 / s6))
  # (i) Primary 6-trait 1-factor
  prop_m1 <- target3$prop_adip_component[i]
  # (ii) 2-factor M2a (DWLS factor scores for Central and Subcut)
  wc <- 1 / s6[c("WHR", "VAT", "BMI")]^2
  bc_hat <- sum(wc * lam_c * b6[c("WHR", "VAT", "BMI")]) / sum(wc * lam_c^2)
  ws <- 1 / s6[c("BFpct", "ASAT", "GFAT")]^2
  bs_hat <- sum(ws * lam_s * b6[c("BFpct", "ASAT", "GFAT")]) / sum(ws * lam_s^2)
  ind_m2a <- g_c * bc_hat + g_s * bs_hat
  prop_m2a <- ind_m2a / bt
  # (iii) 5-trait excl WHR
  w5 <- 1 / s6[traits5]^2
  b5_hat <- sum(w5 * lam_5t * b6[traits5]) / sum(w5 * lam_5t^2)
  prop_5t <- (g_5t * b5_hat) / bt
  # (iv) BMI-only
  prop_bmi <- (g_bmi_ratio * b6["BMI"]) / bt

  mm_rows[[i]] <- data.table(
    SNP = snp_i, gene = target3$nearest_gene[i], A1 = target3$A1[i], A2 = target3$A2[i],
    Q_SNP = target3$Q_SNP[i], Q_SNP_P = target3$Q_SNP_P[i],
    beta_BMI = b6["BMI"], se_BMI = s6["BMI"], p_BMI = p6["BMI"],
    beta_WHR = b6["WHR"], se_WHR = s6["WHR"], p_WHR = p6["WHR"],
    beta_BFpct = b6["BFpct"], se_BFpct = s6["BFpct"], p_BFpct = p6["BFpct"],
    beta_VAT = b6["VAT"], se_VAT = s6["VAT"], p_VAT = p6["VAT"],
    beta_ASAT = b6["ASAT"], se_ASAT = s6["ASAT"], p_ASAT = p6["ASAT"],
    beta_GFAT = b6["GFAT"], se_GFAT = s6["GFAT"], p_GFAT = p6["GFAT"],
    prop_M1_6trait = prop_m1,
    prop_M2a_2factor = prop_m2a,
    prop_5trait_noWHR = prop_5t,
    prop_BMI_only = prop_bmi
  )
}
dt_mm <- rbindlist(mm_rows)
fwrite(dt_mm, file.path(RES, "v3_qsnp_multimodel_sensitivity.tsv"), sep = "\t")

# ------------------------------------------------------------------
# 4C. Full-Precision h2 Reconciliation, Prevalence Sensitivity, M2a Power/Equivalence, adjBMI R2 CIs, Sex-Stratified M1 Diff
# ------------------------------------------------------------------
cat("[P0-4C] Computing full-precision h2 reconciliation, prevalence sensitivity, M2a TOST/MDD, adjBMI R2 CIs, and sex Wald test...\n")
ldsc_qc <- readRDS(file.path(RES, "ldsc_phase2_subtraction_qc.rds"))
# Traits in ldsc_qc: check names
qc_names <- colnames(ldsc_qc$S)
cat("  ldsc_phase2_subtraction_qc traits:", paste(qc_names, collapse = ", "), "\n")
h2_af_yuan  <- ldsc9$S[7, 7]
h2_af_se    <- sqrt(ldsc9$V[28, 28]) # check exact index below
kk9 <- 9L
idx9 <- matrix(0L, kk9, kk9)
idx9[lower.tri(idx9, diag = TRUE)] <- seq_len(kk9 * (kk9 + 1) / 2)
idx9[upper.tri(idx9)] <- t(idx9)[upper.tri(idx9)]
h2_af_se <- sqrt(ldsc9$V[idx9[7, 7], idx9[7, 7]])

# In ldsc_qc, find AF_Yuan and Intrinsic_AF indices
i_af_qc  <- grep("AF_Yuan", qc_names)[1]
i_int_qc <- grep("Intrinsic", qc_names)[1]
kk_qc <- ncol(ldsc_qc$S)
idx_qc <- matrix(0L, kk_qc, kk_qc)
idx_qc[lower.tri(idx_qc, diag = TRUE)] <- seq_len(kk_qc * (kk_qc + 1) / 2)
idx_qc[upper.tri(idx_qc)] <- t(idx_qc)[upper.tri(idx_qc)]

h2_af_qc  <- ldsc_qc$S[i_af_qc, i_af_qc]
h2_int_qc <- ldsc_qc$S[i_int_qc, i_int_qc]
h2_int_se <- sqrt(ldsc_qc$V[idx_qc[i_int_qc, i_int_qc], idx_qc[i_int_qc, i_int_qc]])
h2_af_qc_se <- sqrt(ldsc_qc$V[idx_qc[i_af_qc, i_af_qc], idx_qc[i_af_qc, i_af_qc]])
cov_h2 <- ldsc_qc$V[idx_qc[i_int_qc, i_int_qc], idx_qc[i_af_qc, i_af_qc]]
ratio_h2 <- h2_int_qc / h2_af_qc
se_ratio_h2 <- sqrt((h2_int_se^2 / h2_af_qc^2) + (h2_int_qc^2 * h2_af_qc_se^2 / h2_af_qc^4) - 2 * h2_int_qc * cov_h2 / h2_af_qc^3)

r2_m1 <- gamma7_std^2
se_r2_m1 <- 2 * abs(gamma7_std) * gamma7_std_se
one_minus_r2 <- 1 - r2_m1

# Liability-scale h2 across AF prevalences K = 1%, 2%, 3%, 5%
liab_factor <- function(pop, samp) (pop^2 * (1 - pop)^2) / (samp * (1 - samp) * dnorm(qnorm(1 - pop))^2)
lf_base <- liab_factor(0.02, 0.5)
prev_sens <- lapply(c(0.01, 0.02, 0.03, 0.05), function(K) {
  scale_k <- liab_factor(K, 0.5) / lf_base
  list(
    prevalence_K = K,
    h2_AF_Yuan = h2_af_yuan * scale_k,
    h2_AF_Yuan_se = h2_af_se * scale_k,
    h2_AF_UKB = ldsc9$S[8, 8] * scale_k,
    h2_Residual_AF = h2_int_qc * scale_k,
    prop_retained_pct = 100 * ratio_h2,
    M1_R2_pct = 100 * r2_m1
  )
})

# M2a TOST equivalence & 80%-power Minimum Detectable Difference (MDD)
# Use exact Wald difference SE from phase1_ldsc_metrics.json or compute from M2a model
p1_met <- fromJSON(file.path(RES, "phase1_ldsc_metrics.json"))
# Check exact fields in phase1_structural_summary_9traits.csv
s9 <- fread(file.path(RES, "phase1_structural_summary_9traits.csv"))
m2a_power_fn <- function(cohort_name) {
  eqt <- p1_met$structural_per_outcome[[cohort_name]]$M2a_equality_test
  rc  <- s9[model == "M2a_central_vs_subcut" & outcome == cohort_name & predictor == "Central"]
  rs  <- s9[model == "M2a_central_vs_subcut" & outcome == cohort_name & predictor == "Subcut"]
  diff_est <- eqt$diff_std
  diff_se  <- eqt$diff_std_se
  mdd_80 <- (qnorm(0.975) + qnorm(0.80)) * diff_se
  ci90_lo <- diff_est - qnorm(0.95) * diff_se
  ci90_hi <- diff_est + qnorm(0.95) * diff_se
  tost_min_margin <- max(abs(ci90_lo), abs(ci90_hi))
  p_tost_025 <- max(pnorm((diff_est - 0.25) / diff_se), 1 - pnorm((diff_est + 0.25) / diff_se))
  p_tost_050 <- max(pnorm((diff_est - 0.50) / diff_se), 1 - pnorm((diff_est + 0.50) / diff_se))
  list(
    cohort = cohort_name,
    beta_central_std = rc$beta_std,
    beta_subcut_std  = rs$beta_std,
    diff_std = diff_est, diff_se_std = diff_se, wald_p = eqt$p_wald_std,
    mdd_80pct_power_std = mdd_80,
    ci90_lo = ci90_lo, ci90_hi = ci90_hi,
    tost_min_supported_margin_std = tost_min_margin,
    tost_p_margin_025 = p_tost_025,
    tost_p_margin_050 = p_tost_050
  )
}
m2a_disc_pow <- m2a_power_fn("AF_Yuan")
m2a_ukb_pow  <- m2a_power_fn("AF_UKB")

# 95% CIs for adjBMI MRI joint R2 (parametric Monte Carlo from LDSC S_Stand and V_Stand!)
ldsc_adj <- readRDS(file.path(RES, "ldsc_adjbmi_5traits.rds"))
adj_names <- colnames(ldsc_adj$S_Stand)
# Joint R2 of Y on X = (VATadj, ASATadj, GFATadj) is r_xy^T R_xx^-1 r_xy
calc_adj_r2_ci <- function(af_col_name) {
  y_idx <- which(adj_names == af_col_name)
  x_idx <- 1:3
  R_xx <- ldsc_adj$S_Stand[x_idx, x_idx]
  r_xy <- ldsc_adj$S_Stand[x_idx, y_idx]
  r2_pt <- as.numeric(t(r_xy) %*% solve(R_xx) %*% r_xy)
  # Sample full lower-triangle of S_Stand from MVN(vech(S_Stand), V_Stand)
  kk <- ncol(ldsc_adj$S_Stand)
  lt <- lower.tri(ldsc_adj$S_Stand, diag = TRUE)
  mu_v <- ldsc_adj$S_Stand[lt]
  V_v  <- ldsc_adj$V_Stand
  eig  <- eigen(V_v, symmetric = TRUE)
  eig$values[eig$values < 0] <- 0
  L_v  <- eig$vectors %*% diag(sqrt(eig$values))
  r2_draws <- numeric(10000L)
  for (b in 1:10000L) {
    v_sim <- mu_v + as.vector(L_v %*% rnorm(length(mu_v)))
    M_sim <- matrix(0, kk, kk)
    M_sim[lt] <- v_sim
    M_sim[upper.tri(M_sim)] <- t(M_sim)[upper.tri(M_sim)]
    diag(M_sim) <- 1
    Rxx_s <- M_sim[x_idx, x_idx]
    rxy_s <- M_sim[x_idx, y_idx]
    if (det(Rxx_s) > 1e-6) {
      r2_draws[b] <- as.numeric(t(rxy_s) %*% solve(Rxx_s) %*% rxy_s)
    } else {
      r2_draws[b] <- NA_real_
    }
  }
  r2_draws <- r2_draws[is.finite(r2_draws) & r2_draws >= 0 & r2_draws <= 1]
  qs <- quantile(r2_draws, probs = c(0.025, 0.975))
  list(
    cohort = af_col_name,
    joint_R2_pct = 100 * r2_pt,
    ci95_lo_pct = 100 * qs[1],
    ci95_hi_pct = 100 * qs[2],
    se_pct = 100 * sd(r2_draws)
  )
}
adj_ci_yuan <- calc_adj_r2_ci("AF_Yuan")
adj_ci_ukb  <- calc_adj_r2_ci("AF_UKB")

# Formal sex-stratified M1 difference Wald test (beta_male - beta_female)
sex_sum <- fromJSON(file.path(RES, "phase2b_sex_stratified_summary.json"))
bm_std <- as.numeric(sex_sum$sem_models$Male_M1$regressions$STD_Genotype[1])
bm_se  <- as.numeric(sex_sum$sem_models$Male_M1$regressions$STD_Genotype_SE[1])
bf_std <- as.numeric(sex_sum$sem_models$Female_M1_exploratory$regressions$STD_Genotype[1])
bf_se  <- as.numeric(sex_sum$sem_models$Female_M1_exploratory$regressions$STD_Genotype_SE[1])
sex_diff_std <- bm_std - bf_std
sex_diff_se  <- sqrt(bm_se^2 + bf_se^2)
sex_diff_z   <- sex_diff_std / sex_diff_se
sex_diff_p   <- 2 * pnorm(-abs(sex_diff_z))
sex_un_diff <- NA_real_; sex_un_se <- NA_real_; sex_un_p <- NA_real_

out_p04 <- list(
  threshold_sensitivity = dt_thresh,
  qsnp_multimodel_3loci = dt_mm,
  top13_with_ci = dt_427_ci[category == "Adiposity_Mediated"][order(-prop_adip_component),
    .(SNP, nearest_gene, prop_adip_component, prop_ci95_lo_boot, prop_ci95_hi_boot, prop_ci95_lo_delta, prop_ci95_hi_delta, q_indirect_bh, Q_SNP, Q_SNP_P)],
  h2_reconciliation = list(
    h2_AF_Yuan_ldsc9 = h2_af_yuan, h2_AF_Yuan_se = h2_af_se,
    h2_AF_Yuan_qc = h2_af_qc, h2_Residual_AF_qc = h2_int_qc, h2_Residual_AF_se = h2_int_se,
    ratio_h2_res_over_total = ratio_h2, ratio_h2_se = se_ratio_h2,
    ratio_h2_ci95 = c(ratio_h2 - 1.96 * se_ratio_h2, ratio_h2 + 1.96 * se_ratio_h2),
    M1_R2 = r2_m1, M1_R2_se = se_r2_m1, M1_R2_ci95 = c(r2_m1 - 1.96 * se_r2_m1, r2_m1 + 1.96 * se_r2_m1),
    one_minus_M1_R2 = one_minus_r2,
    diff_ratio_minus_1minusR2_pct = 100 * (ratio_h2 - one_minus_r2)
  ),
  prevalence_sensitivity = prev_sens,
  m2a_power_equivalence = list(AF_Yuan = m2a_disc_pow, AF_UKB = m2a_ukb_pow),
  adjbmi_joint_r2_ci = list(AF_Yuan = adj_ci_yuan, AF_UKB = adj_ci_ukb),
  sex_stratified_m1_diff = list(
    male_beta_std = bm_std, male_se_std = bm_se,
    female_beta_std = bf_std, female_se_std = bf_se,
    diff_std = sex_diff_std, diff_se_std = sex_diff_se, z_std = sex_diff_z, p_std = sex_diff_p,
    diff_unstd = sex_un_diff, diff_se_unstd = sex_un_se, p_unstd = sex_un_p
  )
)

write_json(out_p04, file.path(RES, "v3_sensitivity_ci_power.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)

cat("\n=== P0-4 SUMMARY ===\n")
print(dt_thresh[, .(prop_threshold_pct, n_nominal_p05, n_fdr_q05, n_gws_5e8)])
cat("\nMulti-model sensitivity (FTO, TMEM18, SNRPC):\n")
print(dt_mm[, .(SNP, gene, M1_6t = round(100*prop_M1_6trait, 1), M2a_2f = round(100*prop_M2a_2factor, 1), noWHR_5t = round(100*prop_5trait_noWHR, 1), BMI_only = round(100*prop_BMI_only, 1))])
cat(sprintf("\nh2 reconciliation: h2_res/h2_AF = %.4f (%.2f%%, SE=%.2f%%) vs 1-R2_M1 = %.4f (%.2f%%), diff = %+.2f%%\n",
            ratio_h2, 100*ratio_h2, 100*se_ratio_h2, one_minus_r2, 100*one_minus_r2, 100*(ratio_h2 - one_minus_r2)))
cat(sprintf("M2a power/TOST (AF_Yuan): diff=%.3f (SE=%.3f), 80%%-power MDD=%.3f SD, TOST min margin=%.3f SD\n",
            m2a_disc_pow$diff_std, m2a_disc_pow$diff_se_std, m2a_disc_pow$mdd_80pct_power_std, m2a_disc_pow$tost_min_supported_margin_std))
cat(sprintf("M2a power/TOST (AF_UKB):  diff=%.3f (SE=%.3f), 80%%-power MDD=%.3f SD, TOST min margin=%.3f SD\n",
            m2a_ukb_pow$diff_std, m2a_ukb_pow$diff_se_std, m2a_ukb_pow$mdd_80pct_power_std, m2a_ukb_pow$tost_min_supported_margin_std))
cat(sprintf("adjBMI joint R2 95%% CI: AF_Yuan = %.2f%% (%.2f%%-%.2f%%); AF_UKB = %.2f%% (%.2f%%-%.2f%%)\n",
            adj_ci_yuan$joint_R2_pct, adj_ci_yuan$ci95_lo_pct, adj_ci_yuan$ci95_hi_pct,
            adj_ci_ukb$joint_R2_pct, adj_ci_ukb$ci95_lo_pct, adj_ci_ukb$ci95_hi_pct))
cat(sprintf("Sex-stratified M1 diff (M - F): beta_std diff = %+.4f (SE=%.4f, Z=%.2f, P=%.4f)\n",
            sex_diff_std, sex_diff_se, sex_diff_z, sex_diff_p))
cat(sprintf("Done in %.1fs.\n", (proc.time() - t0)[3]))
