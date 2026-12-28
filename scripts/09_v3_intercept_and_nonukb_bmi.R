#!/usr/bin/env Rscript
# Stage V3-1 Module P0-2: 9x9 LDSC Cross-Trait Intercept Matrix + Zero-UKB GIANT-Only BMI Sensitivity (Locke 2015)

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(GenomicSEM)
  library(data.table)
  library(jsonlite)
})
setDTthreads(6)

BASE   <- "/workspace/af_adiposity_gsem"
RAW    <- file.path(BASE, "raw")
MUNGED <- file.path(BASE, "munged")
RES    <- file.path(BASE, "results")
HM3    <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
LDREF  <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/"

t0 <- proc.time()
cat("[P0-2A] Extracting 9x9 LDSC cross-trait intercept matrix & S/V summary...\n")
ldsc9 <- readRDS(file.path(RES, "ldsc_primary_9traits.rds"))
traits9 <- colnames(ldsc9$S)
stopifnot(length(traits9) == 9L)

I_mat <- ldsc9$I
dimnames(I_mat) <- list(traits9, traits9)
I_dt <- cbind(data.table(Trait = traits9), as.data.table(round(I_mat, 6)))
fwrite(I_dt, file.path(RES, "v3_ldsc_intercept_9x9.tsv"), sep = "\t")

S_mat <- ldsc9$S
dimnames(S_mat) <- list(traits9, traits9)

adip_idx <- 1:6
cat("  Cross-trait intercepts (6 adiposity traits vs AF):\n")
cat("    vs AF_Yuan:   ", paste(sprintf("%s=%.4f", traits9[adip_idx], I_mat[adip_idx, "AF_Yuan"]), collapse = ", "), "\n")
cat("    vs AF_UKB:    ", paste(sprintf("%s=%.4f", traits9[adip_idx], I_mat[adip_idx, "AF_UKB"]), collapse = ", "), "\n")
cat("    vs AF_FinnGen:", paste(sprintf("%s=%.4f", traits9[adip_idx], I_mat[adip_idx, "AF_FinnGen"]), collapse = ", "), "\n")
cat(sprintf("    AF_Yuan vs AF_UKB = %.4f; AF_Yuan vs AF_FinnGen = %.4f; AF_UKB vs AF_FinnGen = %.4f\n",
            I_mat["AF_Yuan", "AF_UKB"], I_mat["AF_Yuan", "AF_FinnGen"], I_mat["AF_UKB", "AF_FinnGen"]))

cat("\n[P0-2B] Preparing & munging Locke 2015 GIANT-only BMI (0% UKB overlap)...\n")
locke_raw <- file.path(RAW, "SNP_gwas_mc_merge_nogc.tbl.uniq.gz")
stopifnot(file.exists(locke_raw))

locke_prep <- file.path(BASE, "prepped", "hm3_BMI_Locke2015.tsv.gz")
if (!file.exists(locke_prep)) {
  dt_l <- fread(locke_raw)
  dt_l <- dt_l[is.finite(b) & is.finite(se) & se > 0 & is.finite(p) & N > 0]
  setnames(dt_l, c("SNP", "A1", "A2", "Freq1.Hapmap", "b", "se", "p", "N"),
                 c("SNP", "A1", "A2", "EAF", "BETA", "SE", "P", "N"))
  fwrite(dt_l, locke_prep, sep = "\t")
  cat(sprintf("  Prepared Locke 2015 BMI: %d SNPs, max N = %d, median N = %.0f\n", nrow(dt_l), max(dt_l$N), median(dt_l$N)))
}

locke_munged <- file.path(MUNGED, "BMI_Locke2015.sumstats.gz")
if (!file.exists(locke_munged) || file.info(locke_munged)$size < 1000000) {
  setwd(MUNGED)
  munge(files = locke_prep, hm3 = HM3, trait.names = "BMI_Locke2015",
        info.filter = 0.9, maf.filter = 0.01, log.name = "v3_locke2015_munge", parallel = FALSE)
}
stopifnot(file.exists(locke_munged))

setwd(RES)
traits_sens <- c("BMI_Locke2015", "AF_Yuan", "AF_UKB", "AF_FinnGen")
mfiles_sens <- file.path(MUNGED, paste0(traits_sens, ".sumstats.gz"))
stopifnot(all(file.exists(mfiles_sens)))

ldsc_locke <- ldsc(
  traits = mfiles_sens,
  sample.prev = c(NA, 0.5, 0.5, 0.5),
  population.prev = c(NA, 0.02, 0.02, 0.02),
  ld = LDREF, wld = LDREF,
  trait.names = traits_sens,
  ldsc.log = "v3_ldsc_locke2015_nonukb",
  stand = TRUE
)
saveRDS(ldsc_locke, file.path(RES, "ldsc_locke2015_nonukb.rds"))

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

run_bmi_reg <- function(af_idx, af_name) {
  sub <- sub_cov(ldsc_locke, c(1L, af_idx))
  mod <- sprintf("
    F_BMI =~ 1*BMI_Locke2015
    BMI_Locke2015 ~~ 0*BMI_Locke2015
    %s ~ F_BMI
  ", af_name)
  fit <- usermodel(sub, estimation = "DWLS", model = mod, CFIcalc = FALSE, std.lv = TRUE)
  rr  <- fit$results[fit$results$lhs == af_name & fit$results$op == "~" & fit$results$rhs == "F_BMI", ]
  rg  <- ldsc_locke$S_Stand[1, af_idx]
  kk <- ncol(ldsc_locke$S)
  idx <- matrix(0L, kk, kk)
  idx[lower.tri(idx, diag = TRUE)] <- seq_len(kk * (kk + 1) / 2)
  idx[upper.tri(idx)] <- t(idx)[upper.tri(idx)]
  rg_se <- sqrt(ldsc_locke$V_Stand[idx[1, af_idx], idx[1, af_idx]])
  rg_p  <- 2 * pnorm(-abs(rg / rg_se))
  list(
    af_cohort = af_name,
    ldsc_cross_trait_intercept = ldsc_locke$I[1, af_idx],
    rg = rg, rg_se = rg_se, rg_p = rg_p,
    beta_std = as.numeric(rr$STD_Genotype),
    beta_std_se = as.numeric(rr$STD_Genotype_SE),
    beta_unstd = as.numeric(rr$Unstand_Est),
    beta_unstd_se = as.numeric(rr$Unstand_SE),
    p_value = as.numeric(rr$p_value),
    r2_pct = 100 * as.numeric(rr$STD_Genotype)^2
  )
}

reg_yuan <- run_bmi_reg(2L, "AF_Yuan")
reg_ukb  <- run_bmi_reg(3L, "AF_UKB")
reg_fg   <- run_bmi_reg(4L, "AF_FinnGen")

stopifnot(abs(reg_ukb$ldsc_cross_trait_intercept) < 0.05)

out_json <- list(
  ldsc_9x9_summary = list(
    traits = traits9,
    intercept_matrix = I_mat,
    max_abs_intercept_adip_vs_AF_Yuan = max(abs(I_mat[1:6, "AF_Yuan"])),
    range_intercept_adip_vs_AF_Yuan   = range(I_mat[1:6, "AF_Yuan"]),
    range_intercept_adip_vs_AF_UKB    = range(I_mat[1:6, "AF_UKB"]),
    range_intercept_adip_vs_AF_FinnGen = range(I_mat[1:6, "AF_FinnGen"]),
    intercept_AF_Yuan_vs_AF_UKB       = I_mat["AF_Yuan", "AF_UKB"],
    intercept_AF_Yuan_vs_AF_FinnGen   = I_mat["AF_Yuan", "AF_FinnGen"],
    S_diag_h2 = setNames(diag(S_mat), traits9),
    V_diag_dim = dim(ldsc9$V)
  ),
  nonukb_giant_bmi_locke2015 = list(
    source = "Locke et al. Nature 2015 (GIANT-only BMI, N_max=339,224, 0% UK Biobank overlap)",
    bmi_locke_h2 = ldsc_locke$S[1, 1],
    bmi_locke_intercept = ldsc_locke$I[1, 1],
    AF_Yuan = reg_yuan,
    AF_UKB  = reg_ukb,
    AF_FinnGen = reg_fg
  )
)

write_json(out_json, file.path(RES, "v3_nonukb_bmi_sensitivity.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)

cat("\n=== P0-2B ZERO-UKB GIANT BMI (LOCKE 2015) SENSITIVITY ===\n")
for (rr in list(reg_yuan, reg_ukb, reg_fg)) {
  cat(sprintf("  Locke2015 BMI -> %-10s: intercept=%+.4f, rg=%.4f (SE=%.4f, P=%.2e), beta_STD=%.4f (SE=%.4f), R2=%.2f%%\n",
              rr$af_cohort, rr$ldsc_cross_trait_intercept, rr$rg, rr$rg_se, rr$rg_p, rr$beta_std, rr$beta_std_se, rr$r2_pct))
}
cat(sprintf("Done in %.1fs.\n", (proc.time() - t0)[3]))
