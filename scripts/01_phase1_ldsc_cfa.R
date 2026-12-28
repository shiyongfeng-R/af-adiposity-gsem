#!/usr/bin/env Rscript
# Phase 1B (Major Revision): GenomicSEM munge + multivariable LDSC (9 traits) + adiposity CFA (1 vs 2 factors)
# + structural models of adiposity factor(s) -> AF across:
#   - Discovery: AF_Yuan (Yuan 2025 GCST90624413, EUR excl. UKB, includes FinnGen R12)
#   - Primary Independent Replication (0% sample overlap): AF_UKB (Yuan 2025 GCST90624414, UKB EUR)
#   - Non-independent Single-Biobank Sensitivity: AF_FinnGen (FinnGen R13, overlaps FinnGen R12 in AF_Yuan)
# + Formal depot specificity equality tests (M2a: beta_central == beta_subcutaneous; nested Delta chi2 [1 df] & Wald diff)

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({library(GenomicSEM); library(data.table); library(jsonlite)})

t0 <- proc.time()
BASE <- "/workspace/af_adiposity_gsem"
PREP <- file.path(BASE, "prepped")
MUNGED <- file.path(BASE, "munged")
RES <- file.path(BASE, "results")
HM3 <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
LDREF <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/"
dir.create(MUNGED, showWarnings = FALSE); dir.create(RES, showWarnings = FALSE)

traits <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT", "AF_Yuan", "AF_UKB", "AF_FinnGen")
adip <- traits[1:6]
afs <- traits[7:9]
files <- file.path(PREP, paste0("hm3_", traits, ".tsv.gz"))
stopifnot(all(file.exists(files)))

# Binary AF: N column is effective N, N_eff = 4/(1/N_cases + 1/N_controls).
# GenomicSEM convention: effective N -> sample.prev = 0.5; population.prev converts to liability.
AF_POP_PREV <- 0.02
sample.prev <- c(rep(NA, 6), 0.5, 0.5, 0.5)
population.prev <- c(rep(NA, 6), AF_POP_PREV, AF_POP_PREV, AF_POP_PREV)

# ---- 1. munge ---------------------------------------------------------------------------
setwd(MUNGED)
munged_files <- file.path(MUNGED, paste0(traits, ".sumstats.gz"))
need_munge <- !file.exists(munged_files) | file.info(munged_files)$size < 1000000
if (any(need_munge)) {
  munge(files = files[need_munge], hm3 = HM3, trait.names = traits[need_munge], info.filter = 0.9, maf.filter = 0.01,
        log.name = "phase1b_9traits", parallel = FALSE)
}
stopifnot(all(file.exists(munged_files)))
munge_counts <- sapply(munged_files, function(f) nrow(fread(f)))
print(munge_counts)

# allele check on munged output: munge re-orients Z to the HM3 reference A1
sent <- c("rs1558902", "rs1421085", "rs2200733", "rs10033464", "rs11672660")
mz <- lapply(traits, function(t) { d <- fread(munged_files[traits == t]); d <- d[SNP %in% sent]; d$trait <- t; d })
mz <- rbindlist(mz)
write.csv(mz, file.path(RES, "phase1b_munged_sentinel_Z.csv"), row.names = FALSE)
print(dcast(mz, SNP + A1 + A2 ~ trait, value.var = "Z"))

# ---- 2. LDSC (9 traits) -----------------------------------------------------------------
setwd(RES)
LDSCoutput <- ldsc(traits = munged_files, sample.prev = sample.prev, population.prev = population.prev,
                   ld = LDREF, wld = LDREF, trait.names = traits, ldsc.log = "phase1b_ldsc_9traits", stand = TRUE)
saveRDS(LDSCoutput, file.path(RES, "ldsc_primary_9traits.rds"))

S <- LDSCoutput$S; V <- LDSCoutput$V
k <- length(traits)
dimnames(S) <- list(traits, traits)

lg <- readLines(file.path(RES, "phase1b_ldsc_9traits_ldsc.log"))
num <- function(x) as.numeric(sub("^\\s*([-+0-9.eE]+).*$", "\\1", x))
block_for <- function(trait) {
  i <- grep(paste0("^Heritability Results for trait: ", trait, "\\s*$"), lg)
  if (length(i) == 0) i <- grep("Heritability Results for trait: ", lg, fixed = TRUE)[which(traits == trait)]
  i <- i[1]
  lg[i:min(i + 12, length(lg))]
}
get_tag <- function(trait, tag, paren = FALSE) {
  blk <- block_for(trait)
  j <- grep(tag, blk, fixed = TRUE)[1]
  if (is.na(j)) return(NA_real_)
  s <- sub(paste0(".*", tag), "", blk[j], fixed = TRUE)
  if (paren) as.numeric(sub(".*\\(([-+0-9.eE]+)\\).*", "\\1", s)) else num(s)
}
h2_obs <- sapply(traits, get_tag, tag = "Total Observed Scale h2: ")
h2_obs_se <- sapply(traits, get_tag, tag = "Total Observed Scale h2: ", paren = TRUE)
h2_Z <- sapply(traits, get_tag, tag = "h2 Z: ")
intercept <- sapply(traits, get_tag, tag = "Intercept: ")
intercept_se <- sapply(traits, get_tag, tag = "Intercept: ", paren = TRUE)
mean_chi2 <- sapply(traits, get_tag, tag = "Mean Chi^2 across remaining SNPs: ")
lambda_gc <- sapply(traits, get_tag, tag = "Lambda GC: ")

se_S <- matrix(NA_real_, k, k)
se_S[lower.tri(S, diag = TRUE)] <- sqrt(diag(V)); se_S[upper.tri(se_S)] <- t(se_S)[upper.tri(se_S)]
dimnames(se_S) <- list(traits, traits)

liab_factor <- function(pop, samp) (pop^2 * (1 - pop)^2) / (samp * (1 - samp) * dnorm(qnorm(1 - pop))^2)
lf02 <- liab_factor(0.02, 0.5); lf03 <- liab_factor(0.03, 0.5)
is_bin <- traits %in% afs
h2_tab <- data.frame(trait = traits, n_snps_munged = as.integer(munge_counts[munged_files]),
                     h2_observed = as.numeric(h2_obs), h2_observed_se = as.numeric(h2_obs_se),
                     h2_liability_popprev0.02 = ifelse(is_bin, h2_obs * lf02, NA),
                     h2_liability_popprev0.02_se = ifelse(is_bin, h2_obs_se * lf02, NA),
                     h2_liability_popprev0.03 = ifelse(is_bin, h2_obs * lf03, NA),
                     h2_in_S_diag = diag(S), h2_in_S_se = diag(se_S),
                     Z = as.numeric(h2_Z), intercept = as.numeric(intercept), intercept_se = as.numeric(intercept_se),
                     mean_chi2 = as.numeric(mean_chi2), lambda_GC = as.numeric(lambda_gc), row.names = NULL)
write.csv(h2_tab, file.path(RES, "phase1_ldsc_h2.csv"), row.names = FALSE)
print(h2_tab)

Rg <- cov2cor(S)
Vs <- LDSCoutput$V_Stand
se_Rg <- matrix(NA_real_, k, k)
se_Rg[lower.tri(se_Rg, diag = TRUE)] <- sqrt(diag(Vs)); se_Rg[upper.tri(se_Rg)] <- t(se_Rg)[upper.tri(se_Rg)]
dimnames(Rg) <- list(traits, traits); dimnames(se_Rg) <- list(traits, traits)
P_Rg <- 2 * pnorm(-abs(Rg / se_Rg)); diag(P_Rg) <- NA
rg_long <- do.call(rbind, lapply(1:(k - 1), function(i) do.call(rbind, lapply((i + 1):k, function(j)
  data.frame(trait1 = traits[i], trait2 = traits[j], rg = Rg[i, j], se = se_Rg[i, j],
             z = Rg[i, j] / se_Rg[i, j], p = P_Rg[i, j])))))
write.csv(rg_long, file.path(RES, "phase1_ldsc_rg_pairs.csv"), row.names = FALSE)
write.csv(data.frame(trait = traits, Rg, check.names = FALSE), file.path(RES, "phase1_ldsc_rg_matrix.csv"), row.names = FALSE)
write.csv(data.frame(trait = traits, se_Rg, check.names = FALSE), file.path(RES, "phase1_ldsc_rg_se_matrix.csv"), row.names = FALSE)
write.csv(data.frame(trait = traits, P_Rg, check.names = FALSE), file.path(RES, "phase1_ldsc_rg_p_matrix.csv"), row.names = FALSE)
Scov <- data.frame(trait = traits, S, check.names = FALSE)
write.csv(Scov, file.path(RES, "phase1_ldsc_S_genetic_covariance.csv"), row.names = FALSE)
print(round(Rg, 3))

# ---- 3. Helper to subset LDSC covariance structure --------------------------------------
sub_cov <- function(covstruc, keep) {
  kk <- ncol(covstruc$S)
  idx <- matrix(0L, kk, kk)
  lt <- which(lower.tri(idx, diag = TRUE), arr.ind = TRUE)
  lt <- lt[order(lt[, 2], lt[, 1]), ]
  pos <- matrix(0L, kk, kk)
  pos[lt] <- seq_len(nrow(lt)); pos[upper.tri(pos)] <- t(pos)[upper.tri(pos)]
  sub_lt <- which(lower.tri(pos[keep, keep, drop = FALSE], diag = TRUE), arr.ind = TRUE)
  sub_lt <- sub_lt[order(sub_lt[, 2], sub_lt[, 1]), ]
  sel <- pos[keep, keep][cbind(sub_lt[, 1], sub_lt[, 2])]
  out <- covstruc
  out$S <- covstruc$S[keep, keep, drop = FALSE]
  out$V <- covstruc$V[sel, sel, drop = FALSE]
  if (!is.null(covstruc$I)) out$I <- covstruc$I[keep, keep, drop = FALSE]
  if (!is.null(covstruc$N)) out$N <- covstruc$N[sel]
  if (!is.null(covstruc$S_Stand)) out$S_Stand <- covstruc$S_Stand[keep, keep, drop = FALSE]
  if (!is.null(covstruc$V_Stand)) out$V_Stand <- covstruc$V_Stand[sel, sel, drop = FALSE]
  out
}

fit_model <- function(model, covstruc) {
  warns <- character()
  fit <- withCallingHandlers(
    usermodel(covstruc, estimation = "DWLS", model = model, CFIcalc = TRUE, std.lv = TRUE, imp_cov = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(fit = fit, warnings = warns)
}

# ---- 4. CFA of the 6 adiposity traits ---------------------------------------------------
ad <- sub_cov(LDSCoutput, 1:6)
m1 <- "Adiposity =~ BMI + WHR + BFpct + VAT + ASAT + GFAT"
models2 <- list(
  M2a_central_vs_subcut    = "Central =~ BMI + WHR + VAT\nSubcut =~ BFpct + ASAT + GFAT\nCentral ~~ Subcut",
  M2b_overall_vs_central   = "Overall =~ BMI + BFpct + VAT + ASAT + GFAT\nCentral =~ WHR + VAT\nOverall ~~ Central",
  M2c_general_vs_gynoid    = "General =~ BMI + BFpct + WHR + VAT + ASAT\nGynoid =~ GFAT + ASAT\nGeneral ~~ Gynoid",
  M2d_mass_vs_distribution = "Mass =~ BMI + BFpct + VAT + ASAT + GFAT\nDistrib =~ WHR\nMass ~~ Distrib"
)

R6 <- Rg[1:6, 1:6]
efa <- tryCatch(round(unclass(factanal(covmat = R6, factors = 2, rotation = "varimax")$loadings), 3),
                error = function(e) { message("factanal failed: ", conditionMessage(e)); NULL })
if (!is.null(efa)) { print(efa); write.csv(efa, file.path(RES, "phase1_efa_2factor_varimax_loadings.csv")) }
ev <- eigen(R6)$values
write.csv(data.frame(component = 1:6, eigenvalue = ev), file.path(RES, "phase1_rg6_eigenvalues.csv"), row.names = FALSE)

fits <- list(M1_one_factor = tryCatch(fit_model(m1, ad), error = function(e) { message("M1 failed: ", conditionMessage(e)); NULL }))
for (nm in names(models2)) {
  fits[[nm]] <- tryCatch(fit_model(models2[[nm]], ad), error = function(e) { message(nm, " failed: ", conditionMessage(e)); NULL })
}

summ <- function(x) {
  if (is.null(x)) return(NULL)
  res <- x$fit$results
  rv <- res[res$op == "~~" & res$lhs == res$rhs & res$lhs %in% adip, ]
  loads <- res[res$op == "=~", ]
  heywood <- any(rv$Unstand_Est < 0, na.rm = TRUE) || any(abs(loads$STD_Genotype) > 1.001, na.rm = TRUE)
  list(modelfit = x$fit$modelfit, loadings = loads, resid = rv, heywood = heywood, warnings = x$warnings,
       factor_cor = res[res$op == "~~" & res$lhs != res$rhs, ], results = res)
}
fs <- lapply(fits, summ)
cmp <- do.call(rbind, lapply(names(fs), function(nm) {
  x <- fs[[nm]]
  if (is.null(x)) return(data.frame(model = nm, chisq = NA, df = NA, p_chisq = NA, AIC = NA, CFI = NA, SRMR = NA,
                                    heywood = NA, min_resid_var = NA, warnings = "model failed"))
  mr <- x$modelfit
  data.frame(model = nm, chisq = mr$chisq, df = mr$df, p_chisq = mr$p_chisq, AIC = mr$AIC, CFI = mr$CFI, SRMR = mr$SRMR,
             heywood = x$heywood, min_resid_var = min(x$resid$Unstand_Est, na.rm = TRUE),
             warnings = paste(unique(x$warnings), collapse = " | "))
}))
write.csv(cmp, file.path(RES, "phase1_cfa_model_comparison.csv"), row.names = FALSE)
print(cmp)
for (nm in names(fs)) {
  if (is.null(fs[[nm]])) next
  write.csv(fs[[nm]]$results, file.path(RES, paste0("phase1_cfa_results_", nm, ".csv")), row.names = FALSE)
}

# ---- 5. Structural Models (per-outcome 7-trait for exact clean inference & 1-df tests) --
# Each AF cohort is modelled cleanly with the 6 adiposity traits:
#   - AF_Yuan (Discovery, GCST90624413)
#   - AF_UKB (Primary Independent Replication, GCST90624414, 0% overlap with AF_Yuan)
#   - AF_FinnGen (Non-independent Single-Biobank Sensitivity, FinnGen R13)

run_single_outcome_struct <- function(af_trait, af_idx, role_label) {
  cov7 <- sub_cov(LDSCoutput, c(1:6, af_idx))

  # M1: One-factor Common Adiposity -> AF
  m1_str <- paste0(m1, "\n", af_trait, " ~ Adiposity")
  f_m1 <- fit_model(m1_str, cov7)
  r_m1 <- f_m1$fit$results
  p_m1 <- r_m1[r_m1$op == "~" & r_m1$lhs == af_trait, ]
  rv_m1 <- r_m1[r_m1$op == "~~" & r_m1$lhs == af_trait & r_m1$rhs == af_trait, ]
  r2_m1 <- 1 - rv_m1$STD_All[1]

  # M2a: Two-factor Central + Subcut -> AF with defined difference parameter (Wald test)
  m2a_str <- paste0(
    "Central =~ BMI + WHR + VAT\n",
    "Subcut =~ BFpct + ASAT + GFAT\n",
    "Central ~~ Subcut\n",
    af_trait, " ~ bc*Central + bs*Subcut\n",
    "diff_c_minus_s := bc - bs"
  )
  f_m2a <- fit_model(m2a_str, cov7)
  r_m2a <- f_m2a$fit$results
  p_m2a <- r_m2a[r_m2a$op == "~" & r_m2a$lhs == af_trait, ]
  d_m2a <- r_m2a[r_m2a$op == ":=" & r_m2a$lhs == "diff_c_minus_s", ]
  rv_m2a <- r_m2a[r_m2a$op == "~~" & r_m2a$lhs == af_trait & r_m2a$rhs == af_trait, ]
  r2_m2a <- 1 - rv_m2a$STD_All[1]
  fcor_m2a <- r_m2a[r_m2a$op == "~~" & ((r_m2a$lhs == "Central" & r_m2a$rhs == "Subcut") | (r_m2a$lhs == "Subcut" & r_m2a$rhs == "Central")), ]

  # M2a_eq: Constrained equality model (beta_central == beta_subcut) for 1-df nested Delta chi2
  m2a_eq_str <- paste0(
    "Central =~ BMI + WHR + VAT\n",
    "Subcut =~ BFpct + ASAT + GFAT\n",
    "Central ~~ Subcut\n",
    af_trait, " ~ b_eq*Central + b_eq*Subcut"
  )
  f_m2a_eq <- fit_model(m2a_eq_str, cov7)
  r_m2a_eq <- f_m2a_eq$fit$results

  delta_chisq <- f_m2a_eq$fit$modelfit$chisq - f_m2a$fit$modelfit$chisq
  delta_df    <- f_m2a_eq$fit$modelfit$df - f_m2a$fit$modelfit$df
  p_chisq_diff <- pchisq(max(delta_chisq, 0), df = delta_df, lower.tail = FALSE)

  # Wald test from standardized diff_c_minus_s := bc - bs
  diff_std <- as.numeric(d_m2a$STD_Genotype[1])
  diff_std_se <- as.numeric(d_m2a$STD_Genotype_SE[1])
  diff_unstd <- as.numeric(d_m2a$Unstand_Est[1])
  diff_unstd_se <- as.numeric(d_m2a$Unstand_SE[1])
  z_wald <- diff_unstd / diff_unstd_se
  p_wald <- 2 * pnorm(-abs(z_wald))
  z_wald_std <- diff_std / diff_std_se
  p_wald_std <- 2 * pnorm(-abs(z_wald_std))

  write.csv(r_m1, file.path(RES, paste0("phase1_struct_7t_M1_", af_trait, ".csv")), row.names = FALSE)
  write.csv(r_m2a, file.path(RES, paste0("phase1_struct_7t_M2a_", af_trait, ".csv")), row.names = FALSE)
  write.csv(r_m2a_eq, file.path(RES, paste0("phase1_struct_7t_M2a_eq_", af_trait, ".csv")), row.names = FALSE)

  list(
    outcome = af_trait,
    role = role_label,
    M1 = list(
      modelfit = f_m1$fit$modelfit,
      beta_unstd = as.numeric(p_m1$Unstand_Est[1]),
      se_unstd = as.numeric(p_m1$Unstand_SE[1]),
      beta_std = as.numeric(p_m1$STD_Genotype[1]),
      se_std = as.numeric(p_m1$STD_Genotype_SE[1]),
      p = as.numeric(p_m1$p_value[1]),
      R2 = as.numeric(r2_m1),
      pct_h2_explained = as.numeric(100 * r2_m1)
    ),
    M2a = list(
      modelfit = f_m2a$fit$modelfit,
      factor_cor = as.numeric(fcor_m2a$STD_Genotype[1]),
      factor_cor_se = as.numeric(fcor_m2a$STD_Genotype_SE[1]),
      beta_central_unstd = as.numeric(p_m2a$Unstand_Est[p_m2a$rhs == "Central"]),
      se_central_unstd = as.numeric(p_m2a$Unstand_SE[p_m2a$rhs == "Central"]),
      beta_central_std = as.numeric(p_m2a$STD_Genotype[p_m2a$rhs == "Central"]),
      se_central_std = as.numeric(p_m2a$STD_Genotype_SE[p_m2a$rhs == "Central"]),
      p_central = as.numeric(p_m2a$p_value[p_m2a$rhs == "Central"]),
      beta_subcut_unstd = as.numeric(p_m2a$Unstand_Est[p_m2a$rhs == "Subcut"]),
      se_subcut_unstd = as.numeric(p_m2a$Unstand_SE[p_m2a$rhs == "Subcut"]),
      beta_subcut_std = as.numeric(p_m2a$STD_Genotype[p_m2a$rhs == "Subcut"]),
      se_subcut_std = as.numeric(p_m2a$STD_Genotype_SE[p_m2a$rhs == "Subcut"]),
      p_subcut = as.numeric(p_m2a$p_value[p_m2a$rhs == "Subcut"]),
      R2 = as.numeric(r2_m2a),
      pct_h2_explained = as.numeric(100 * r2_m2a)
    ),
    M2a_equality_test = list(
      chisq_free = as.numeric(f_m2a$fit$modelfit$chisq),
      df_free = as.integer(f_m2a$fit$modelfit$df),
      chisq_eq = as.numeric(f_m2a_eq$fit$modelfit$chisq),
      df_eq = as.integer(f_m2a_eq$fit$modelfit$df),
      delta_chisq = as.numeric(delta_chisq),
      delta_df = as.integer(delta_df),
      p_chisq_diff = as.numeric(p_chisq_diff),
      diff_unstd = diff_unstd,
      diff_unstd_se = diff_unstd_se,
      z_wald_unstd = z_wald,
      p_wald_unstd = p_wald,
      diff_std = diff_std,
      diff_std_se = diff_std_se,
      diff_std_ci_lo = diff_std - 1.96 * diff_std_se,
      diff_std_ci_hi = diff_std + 1.96 * diff_std_se,
      z_wald_std = z_wald_std,
      p_wald_std = p_wald_std
    )
  )
}

s7_yuan <- run_single_outcome_struct("AF_Yuan",    7L, "Discovery (EUR excl. UKB, includes FinnGen R12)")
s7_ukb  <- run_single_outcome_struct("AF_UKB",     8L, "Primary Independent Replication (UKB EUR, 0% overlap with AF_Yuan)")
s7_fg   <- run_single_outcome_struct("AF_FinnGen", 9L, "Non-independent Single-Biobank Sensitivity (FinnGen R13, overlaps FinnGen R12)")

# Also save flat CSV summary of structural models across all 3 cohorts
struct_rows <- list()
for (obj in list(s7_yuan, s7_ukb, s7_fg)) {
  struct_rows[[length(struct_rows) + 1]] <- data.frame(
    model = "M1_one_factor", outcome = obj$outcome, role = obj$role, predictor = "Adiposity",
    beta_unstd = obj$M1$beta_unstd, se_unstd = obj$M1$se_unstd,
    beta_std = obj$M1$beta_std, se_std = obj$M1$se_std, p = obj$M1$p,
    R2_outcome = obj$M1$R2, pct_AF_h2_explained = obj$M1$pct_h2_explained
  )
  struct_rows[[length(struct_rows) + 1]] <- data.frame(
    model = "M2a_central_vs_subcut", outcome = obj$outcome, role = obj$role, predictor = "Central",
    beta_unstd = obj$M2a$beta_central_unstd, se_unstd = obj$M2a$se_central_unstd,
    beta_std = obj$M2a$beta_central_std, se_std = obj$M2a$se_central_std, p = obj$M2a$p_central,
    R2_outcome = obj$M2a$R2, pct_AF_h2_explained = obj$M2a$pct_h2_explained
  )
  struct_rows[[length(struct_rows) + 1]] <- data.frame(
    model = "M2a_central_vs_subcut", outcome = obj$outcome, role = obj$role, predictor = "Subcut",
    beta_unstd = obj$M2a$beta_subcut_unstd, se_unstd = obj$M2a$se_subcut_unstd,
    beta_std = obj$M2a$beta_subcut_std, se_std = obj$M2a$se_subcut_std, p = obj$M2a$p_subcut,
    R2_outcome = obj$M2a$R2, pct_AF_h2_explained = obj$M2a$pct_h2_explained
  )
}
struct_tab <- do.call(rbind, struct_rows)
write.csv(struct_tab, file.path(RES, "phase1_structural_summary_9traits.csv"), row.names = FALSE)
cat("\n=== STRUCTURAL MODELS (7-trait per-outcome) ===\n")
print(struct_tab[, c("model", "outcome", "predictor", "beta_std", "se_std", "p", "pct_AF_h2_explained")])

cat("\n=== M2a FORMAL EQUALITY TESTS (beta_central == beta_subcutaneous) ===\n")
for (obj in list(s7_yuan, s7_ukb, s7_fg)) {
  eq <- obj$M2a_equality_test
  cat(sprintf("%s: Delta_chisq=%.4f (df=%d, P=%.4g) | Wald diff_std=%.4f (SE=%.4f, 95%% CI %.4f to %.4f, Z=%.3f, P=%.4g)\n",
              obj$outcome, eq$delta_chisq, eq$delta_df, eq$p_chisq_diff,
              eq$diff_std, eq$diff_std_se, eq$diff_std_ci_lo, eq$diff_std_ci_hi, eq$z_wald_std, eq$p_wald_std))
}

# ---- 6. metrics json --------------------------------------------------------------------
metrics <- list(
  settings = list(GenomicSEM = as.character(packageVersion("GenomicSEM")),
                  sample_prev = setNames(as.list(sample.prev), traits),
                  population_prev = setNames(as.list(population.prev), traits),
                  AF_N_definition = "N_eff = 4/(1/N_cases + 1/N_controls); Yuan (192,851/1,239,541) & UKB (36,075/371,874) per-SNP N scaled by N_eff/N_total; FinnGen constant N_eff",
                  ld_reference = LDREF, info_filter = 0.9, maf_filter = 0.01),
  h2 = h2_tab,
  rg_pairs = rg_long,
  rg_matrix = Rg,
  rg_se_matrix = se_Rg,
  rg_p_matrix = P_Rg,
  efa_varimax_2factor = efa,
  rg6_eigenvalues = ev,
  cfa_comparison = cmp,
  cfa_loadings = lapply(fs, function(x) if (is.null(x)) NULL else x$loadings),
  structural_per_outcome = list(
    AF_Yuan = s7_yuan,
    AF_UKB = s7_ukb,
    AF_FinnGen = s7_fg
  )
)
write_json(metrics, file.path(RES, "phase1_ldsc_metrics.json"), pretty = TRUE, auto_unbox = TRUE, digits = 8, na = "null")
cat(sprintf("PHASE1B_9TRAITS_DONE in %.1fs\n", (proc.time() - t0)[3]))

stopifnot(exists("LDSCoutput"), nrow(LDSCoutput$S) == 9L, ncol(LDSCoutput$S) == 9L)
stopifnot(s7_yuan$M2a_equality_test$delta_df == 1L, s7_ukb$M2a_equality_test$delta_df == 1L)

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
