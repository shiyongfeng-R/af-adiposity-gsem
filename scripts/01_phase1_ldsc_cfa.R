#!/usr/bin/env Rscript
# Phase 1B: GenomicSEM munge + multivariable LDSC (8 traits) + adiposity CFA (1 vs 2 factors)
# + structural preview of adiposity factor(s) -> AF (Yuan 2025 GCST90624413; FinnGen R13)
# Inputs: prepped/hm3_*.tsv.gz with columns SNP, A1 (=effect allele), A2, BETA, SE, P, EAF, N, INFO

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({library(GenomicSEM); library(data.table); library(jsonlite)})

BASE <- "/workspace/af_adiposity_gsem"
PREP <- file.path(BASE, "prepped")
MUNGED <- file.path(BASE, "munged")
RES <- file.path(BASE, "results")
HM3 <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
LDREF <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/"
dir.create(MUNGED, showWarnings = FALSE); dir.create(RES, showWarnings = FALSE)

traits <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT", "AF_Yuan", "AF_FinnGen")
adip <- traits[1:6]
afs <- traits[7:8]
files <- file.path(PREP, paste0("hm3_", traits, ".tsv.gz"))
stopifnot(all(file.exists(files)))

# Binary AF: N column is effective N, N_eff = 4/(1/N_cases + 1/N_controls).
# GenomicSEM convention: effective N -> sample.prev = 0.5; population.prev converts to liability.
AF_POP_PREV <- 0.02
sample.prev <- c(rep(NA, 6), 0.5, 0.5)
population.prev <- c(rep(NA, 6), AF_POP_PREV, AF_POP_PREV)

# ---- 1. munge ---------------------------------------------------------------------------
setwd(MUNGED)
munge(files = files, hm3 = HM3, trait.names = traits, info.filter = 0.9, maf.filter = 0.01,
      log.name = "phase1b", parallel = FALSE)
munged_files <- file.path(MUNGED, paste0(traits, ".sumstats.gz"))
stopifnot(all(file.exists(munged_files)))
munge_counts <- sapply(munged_files, function(f) nrow(fread(f)))
print(munge_counts)

# allele check on munged output: munge re-orients Z to the HM3 reference A1
sent <- c("rs1558902", "rs1421085", "rs2200733", "rs10033464", "rs11672660")
mz <- lapply(traits, function(t) { d <- fread(munged_files[traits == t]); d <- d[SNP %in% sent]; d$trait <- t; d })
mz <- rbindlist(mz)
write.csv(mz, file.path(RES, "phase1b_munged_sentinel_Z.csv"), row.names = FALSE)
print(dcast(mz, SNP + A1 + A2 ~ trait, value.var = "Z"))

# ---- 2. LDSC ----------------------------------------------------------------------------
setwd(RES)
LDSCoutput <- ldsc(traits = munged_files, sample.prev = sample.prev, population.prev = population.prev,
                   ld = LDREF, wld = LDREF, trait.names = traits, ldsc.log = "phase1b_ldsc", stand = TRUE)
saveRDS(LDSCoutput, file.path(RES, "ldsc_primary_8traits.rds"))

S <- LDSCoutput$S; V <- LDSCoutput$V
k <- length(traits)
dimnames(S) <- list(traits, traits)

lg <- readLines(file.path(RES, "phase1b_ldsc_ldsc.log"))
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

# ---- 3. CFA of the 6 adiposity traits ---------------------------------------------------
sub_cov <- function(covstruc, keep) {
  kk <- ncol(covstruc$S)
  idx <- matrix(0L, kk, kk)
  idx[lower.tri(idx, diag = TRUE)] <- seq_len(kk * (kk + 1) / 2)
  idx[upper.tri(idx)] <- t(idx)[upper.tri(idx)]
  sel <- idx[keep, keep][lower.tri(idx[keep, keep], diag = TRUE)]
  # order of V follows column-major lower triangle including diagonal, matching lavaan vech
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
  if (!is.null(covstruc$S_Stand)) out$S_Stand <- covstruc$S_Stand[keep, keep, drop = FALSE]
  if (!is.null(covstruc$V_Stand)) out$V_Stand <- covstruc$V_Stand[sel, sel, drop = FALSE]
  out
}
ad <- sub_cov(LDSCoutput, 1:6)

fit_model <- function(model, covstruc) {
  warns <- character()
  fit <- withCallingHandlers(
    usermodel(covstruc, estimation = "DWLS", model = model, CFIcalc = TRUE, std.lv = TRUE, imp_cov = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(fit = fit, warnings = warns)
}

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
print(ev)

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
  cat("\n=====", nm, "=====\n")
  print(fs[[nm]]$loadings[, intersect(c("lhs", "op", "rhs", "Unstand_Est", "Unstand_SE", "STD_Genotype", "STD_Genotype_SE", "STD_All", "p_value"), names(fs[[nm]]$loadings))])
  print(fs[[nm]]$resid[, intersect(c("lhs", "Unstand_Est", "Unstand_SE", "STD_All", "p_value"), names(fs[[nm]]$resid))])
  print(fs[[nm]]$factor_cor[, intersect(c("lhs", "op", "rhs", "Unstand_Est", "STD_Genotype", "STD_All", "p_value"), names(fs[[nm]]$factor_cor))])
  if (length(fs[[nm]]$warnings)) cat("warnings:", fs[[nm]]$warnings, sep = "\n")
}

# ---- 4. structural preview --------------------------------------------------------------
latents_of <- function(model) unique(trimws(sub("=~.*", "", grep("=~", strsplit(model, "\n")[[1]], value = TRUE))))
run_struct <- function(meas, label) {
  lat <- latents_of(meas)
  regs <- c(paste("AF_Yuan ~", paste(lat, collapse = " + ")), paste("AF_FinnGen ~", paste(lat, collapse = " + ")))
  model <- paste(c(meas, regs, "AF_Yuan ~~ AF_FinnGen"), collapse = "\n")
  x <- tryCatch(fit_model(model, LDSCoutput), error = function(e) { message(label, " failed: ", conditionMessage(e)); NULL })
  if (is.null(x)) return(NULL)
  res <- x$fit$results
  paths <- res[res$op == "~", ]
  rv <- res[res$op == "~~" & res$lhs == res$rhs & res$lhs %in% c(afs, adip, lat), ]
  af_rv <- rv[rv$lhs %in% afs, ]
  r2 <- data.frame(outcome = af_rv$lhs, resid_std_all = af_rv$STD_All, R2 = 1 - af_rv$STD_All)
  write.csv(res, file.path(RES, paste0("phase1_struct_results_", label, ".csv")), row.names = FALSE)
  list(label = label, model = model, modelfit = x$fit$modelfit, paths = paths, r2 = r2, resid = rv, warnings = x$warnings)
}
struct <- list(S3_M1_one_factor = run_struct(m1, "S3_M1_one_factor"))
for (nm in names(models2)) if (!is.null(fits[[nm]])) struct[[paste0("S3_", nm)]] <- run_struct(models2[[nm]], paste0("S3_", nm))

struct_rows <- list()
for (nm in names(struct)) {
  x <- struct[[nm]]; if (is.null(x)) next
  cat("\n=====", nm, "=====\n"); cat(x$model, "\n"); print(x$modelfit)
  print(x$paths[, intersect(c("lhs", "op", "rhs", "Unstand_Est", "Unstand_SE", "STD_Genotype", "STD_Genotype_SE", "STD_All", "p_value"), names(x$paths))])
  print(x$r2)
  neg <- x$resid[x$resid$Unstand_Est < 0, ]
  cat("negative residual variances:", nrow(neg), "\n")
  p <- x$paths
  if (is.null(p) || nrow(p) == 0) { message(nm, ": no structural paths returned (model improper or failed)"); next }
  for (i in seq_len(nrow(p))) {
    rr <- x$r2[x$r2$outcome == p$lhs[i], ]
    struct_rows[[length(struct_rows) + 1]] <- data.frame(model = nm, outcome = p$lhs[i], predictor = p$rhs[i],
      beta_std = p$STD_Genotype[i], se = if ("STD_Genotype_SE" %in% names(p)) p$STD_Genotype_SE[i] else p$Unstand_SE[i],
      p = p$p_value[i], R2_outcome = if (nrow(rr)) rr$R2 else NA, pct_AF_h2_explained = if (nrow(rr)) 100 * rr$R2 else NA,
      negative_resid_var = nrow(neg) > 0)
  }
}
struct_tab <- do.call(rbind, struct_rows)
write.csv(struct_tab, file.path(RES, "phase1_structural_preview.csv"), row.names = FALSE)
print(struct_tab)

# ---- 5. metrics json --------------------------------------------------------------------
metrics <- list(
  settings = list(GenomicSEM = as.character(packageVersion("GenomicSEM")),
                  sample_prev = setNames(as.list(sample.prev), traits),
                  population_prev = setNames(as.list(population.prev), traits),
                  AF_N_definition = "N_eff = 4/(1/N_cases + 1/N_controls); Yuan per-SNP total N scaled by N_eff/1,432,392; FinnGen constant N_eff",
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
  structural_preview = struct_tab
)
write_json(metrics, file.path(RES, "phase1_ldsc_metrics.json"), pretty = TRUE, auto_unbox = TRUE, digits = 8, na = "null")
cat("PHASE1B_DONE\n")

stopifnot(exists("LDSC_out"), nrow(LDSC_out$S) == 8L, ncol(LDSC_out$S) == 8L)

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
