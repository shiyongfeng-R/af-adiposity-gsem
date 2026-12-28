#!/usr/bin/env Rscript
# Phase 2.1: Genome-Wide Common-Factor Adiposity GWAS (with Q_SNP) &
#            GWAS-by-Subtraction (Adiposity_AF vs Intrinsic_AF) + LDSC Orthogonality QC

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(GenomicSEM)
  library(data.table)
  library(jsonlite)
})
setDTthreads(6)

BASE   <- "/workspace/af_adiposity_gsem"
RES    <- file.path(BASE, "results")
MUNGED <- file.path(BASE, "munged")
HM3    <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
LDREF  <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/"

t0 <- proc.time()
SS7   <- readRDS(file.path(RES, "sumstats_7traits_hm3.rds"))
ldsc8 <- readRDS(file.path(RES, "ldsc_primary_8traits.rds"))
traits7 <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT", "AF_Yuan")

# Harmonize AF_Yuan in SS7 to the exact liability scale (pop_prev = 0.02, samp_prev = 0.5, N_eff = 667544.60)
# matching ldsc_primary_8traits.rds so S_AF_Yuan and beta.AF_Yuan share the exact same unit!
liab_factor <- function(pop, samp) (pop^2 * (1 - pop)^2) / (samp * (1 - samp) * dnorm(qnorm(1 - pop))^2)
lf02 <- liab_factor(0.02, 0.5)
N_eff_yuan <- 667544.60
z_af <- SS7$beta.AF_Yuan / SS7$se.AF_Yuan
denom_af <- sqrt(N_eff_yuan * 2 * SS7$MAF * (1 - SS7$MAF))
SS7$beta.AF_Yuan <- (z_af / denom_af) * sqrt(lf02)
SS7$se.AF_Yuan   <- (1    / denom_af) * sqrt(lf02)
saveRDS(SS7, file.path(RES, "sumstats_7traits_hm3_liab.rds"))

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
ldsc6 <- sub_cov(ldsc8, 1:6)
ldsc7 <- sub_cov(ldsc8, 1:7)

# 1. Fit exact 7-trait structural model (1-factor Adiposity -> AF_Yuan)
model_base7 <- '
  Adiposity =~ NA*BMI + WHR + BFpct + VAT + ASAT + GFAT
  Adiposity ~~ 1*Adiposity
  AF_Yuan ~ Adiposity
'
fit7 <- usermodel(ldsc7, estimation = "DWLS", model = model_base7, CFIcalc = TRUE, std.lv = TRUE)
res7 <- fit7$results
lam7 <- res7$Unstand_Est[res7$lhs == "Adiposity" & res7$op == "=~"]
names(lam7) <- res7$rhs[res7$lhs == "Adiposity" & res7$op == "=~"]
lam7 <- lam7[traits7[1:6]]
gamma7 <- res7$Unstand_Est[res7$lhs == "AF_Yuan" & res7$op == "~" & res7$rhs == "Adiposity"]
gamma7_se <- as.numeric(res7$Unstand_SE[res7$lhs == "AF_Yuan" & res7$op == "~" & res7$rhs == "Adiposity"])
gamma7_std <- res7$STD_Genotype[res7$lhs == "AF_Yuan" & res7$op == "~" & res7$rhs == "Adiposity"]

cat(sprintf("[1] Base 7-trait model: gamma = %.6f (SE = %.6f, STD = %.4f)
", gamma7, gamma7_se, gamma7_std))

# 2. Vectorized exact DWLS GWAS-by-subtraction across all 1,127,630 HM3 SNPs
cat(sprintf("[2] Computing genome-wide DWLS GWAS-by-subtraction on %d SNPs...
", nrow(SS7)))
B6 <- as.matrix(SS7[, paste0("beta.", traits7[1:6])])
S6 <- as.matrix(SS7[, paste0("se.", traits7[1:6])])
B7 <- as.matrix(SS7[, paste0("beta.", traits7)])
S7 <- as.matrix(SS7[, paste0("se.", traits7)])
I6 <- ldsc6$I
I7 <- ldsc7$I

W6 <- 1 / (S6^2)
denom7 <- as.vector(W6 %*% (lam7^2))
A7 <- sweep(W6, 2, lam7, "*") / denom7

# Adiposity common factor (per-SD latent genetic factor)
beta_Adip <- rowSums(A7 * B6)
AS7 <- A7 * S6
se_Adip <- sqrt(rowSums((AS7 %*% I6) * AS7))
z_Adip  <- beta_Adip / se_Adip
p_Adip  <- 2 * pnorm(-abs(z_Adip))

# Adiposity_AF (mediated effect on AF_Yuan liability scale: gamma * beta_Adip)
beta_AdipAF <- gamma7 * beta_Adip
se_AdipAF   <- abs(gamma7) * se_Adip
z_AdipAF    <- beta_AdipAF / se_AdipAF
p_AdipAF    <- 2 * pnorm(-abs(z_AdipAF))

# Intrinsic_AF (adiposity-independent AF on liability scale: beta_AF_Yuan - gamma * beta_Adip)
beta_Int <- B7[, 7] - gamma7 * beta_Adip
C7  <- cbind(-gamma7 * A7, 1)
CS7 <- C7 * S7
se_Int <- sqrt(rowSums((CS7 %*% I7) * CS7))
z_Int  <- beta_Int / se_Int
p_Int  <- 2 * pnorm(-abs(z_Int))

# Vectorized GLS Q_SNP heterogeneity test across the 6 adiposity traits (df = 5)
I6_inv <- solve(I6)
U  <- B6 / S6
L  <- sweep(1 / S6, 2, lam7, "*")
LI <- L %*% I6_inv
num_gls <- rowSums(LI * U)
den_gls <- rowSums(LI * L)
b_gls   <- num_gls / den_gls
R_gls   <- U - L * b_gls
Q_snp   <- pmax(0, rowSums((R_gls %*% I6_inv) * R_gls))
Q_pval  <- pchisq(Q_snp, df = 5, lower.tail = FALSE)

# Effective sample sizes (Demange 2021 / GenomicSEM formula, MAF 0.10-0.40)
maf <- SS7$MAF
maf_idx <- maf >= 0.10 & maf <= 0.40
neff_Adip <- median(1 / (2 * maf[maf_idx] * (1 - maf[maf_idx]) * se_Adip[maf_idx]^2), na.rm = TRUE)
# For Intrinsic_AF on liability scale (variance = lf02 * obs_var), scale N_eff back to observed-scale N_eff for LDSC
neff_Int_liab <- median(lf02 / (2 * maf[maf_idx] * (1 - maf[maf_idx]) * se_Int[maf_idx]^2), na.rm = TRUE)

cat(sprintf("  Computed %d SNPs in %.1fs
", nrow(SS7), (proc.time() - t0)[3]))
cat(sprintf("  N_eff: Adiposity_Factor = %.0f, Intrinsic_AF (obs-equiv for LDSC) = %.0f
",
            neff_Adip, neff_Int_liab))
cat(sprintf("  GWS SNPs (P < 5e-8): AF_Yuan = %d, Adiposity_Factor = %d, Intrinsic_AF = %d, Q_SNP_het = %d
",
            sum(2 * pnorm(-abs(B7[,7]/S7[,7])) < 5e-8, na.rm=TRUE),
            sum(p_Adip < 5e-8, na.rm=TRUE),
            sum(p_Int < 5e-8, na.rm=TRUE),
            sum(Q_pval < 5e-8, na.rm=TRUE)))

# 3. Cross-verification on 500 SNPs against official GenomicSEM::userGWAS
cat("[3] Running 500-SNP cross-verification against official GenomicSEM::userGWAS...
")
set.seed(42)
top_af  <- head(order(abs(B7[,7] / S7[,7]), decreasing = TRUE), 50)
top_bmi <- head(order(abs(B7[,1] / S7[,1]), decreasing = TRUE), 50)
rand400 <- sample(setdiff(seq_len(nrow(SS7)), c(top_af, top_bmi)), 400)
idx500  <- sort(c(top_af, top_bmi, rand400))

model_sub <- '
  Adiposity =~ NA*BMI + WHR + BFpct + VAT + ASAT + GFAT
  Adiposity ~~ 1*Adiposity
  AF_Yuan ~ Adiposity
  Intrinsic_AF =~ 1*AF_Yuan
  AF_Yuan ~~ 0*AF_Yuan
  Adiposity ~ SNP
  Intrinsic_AF ~ SNP
  Adiposity ~~ 0*Intrinsic_AF
'
ug500 <- userGWAS(covstruc = ldsc7, SNPs = SS7[idx500, ], estimation = "DWLS", model = model_sub,
                  sub = c("Adiposity~SNP", "Intrinsic_AF~SNP"),
                  cores = 6, parallel = TRUE, fix_measurement = TRUE, Q_SNP = FALSE)

verif <- list(
  n_snps = length(idx500),
  adiposity_beta_r = cor(beta_Adip[idx500], ug500[[1]]$est, use="complete.obs"),
  adiposity_beta_max_diff = max(abs(beta_Adip[idx500] - ug500[[1]]$est), na.rm=TRUE),
  adiposity_se_r = cor(se_Adip[idx500], ug500[[1]]$SE, use="complete.obs"),
  adiposity_z_r = cor(z_Adip[idx500], ug500[[1]]$Z_Estimate, use="complete.obs"),
  intrinsic_beta_r = cor(beta_Int[idx500], ug500[[2]]$est, use="complete.obs"),
  intrinsic_beta_max_diff = max(abs(beta_Int[idx500] - ug500[[2]]$est), na.rm=TRUE),
  intrinsic_se_r = cor(se_Int[idx500], ug500[[2]]$SE, use="complete.obs"),
  intrinsic_z_r = cor(z_Int[idx500], ug500[[2]]$Z_Estimate, use="complete.obs")
)
cat(sprintf("  Verification: Intrinsic_AF beta r=%.8f (max diff=%.2e), Z r=%.8f | Adiposity beta r=%.8f (max diff=%.2e), Z r=%.8f
",
            verif$intrinsic_beta_r, verif$intrinsic_beta_max_diff, verif$intrinsic_z_r,
            verif$adiposity_beta_r, verif$adiposity_beta_max_diff, verif$adiposity_z_r))

# 4. Save full genome-wide summary statistics (GRCh38)
cat("[4] Saving genome-wide summary statistics...
")
dt_adip <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = beta_Adip, SE = se_Adip, Z = z_Adip, P = p_Adip,
  Q_SNP = Q_snp, Q_SNP_P = Q_pval, N = round(neff_Adip)
)
dt_adip_af <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = beta_AdipAF, SE = se_AdipAF, Z = z_AdipAF, P = p_AdipAF,
  Q_SNP = Q_snp, Q_SNP_P = Q_pval, N = round(neff_Adip)
)
dt_int <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = beta_Int, SE = se_Int, Z = z_Int, P = p_Int, N = round(neff_Int_liab)
)

f_adip    <- file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz")
f_adip_af <- file.path(RES, "gwas_Adiposity_AF_hm3.tsv.gz")
f_int     <- file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz")
fwrite(dt_adip,    f_adip,    sep = "	")
fwrite(dt_adip_af, f_adip_af, sep = "	")
fwrite(dt_int,     f_int,     sep = "	")

# 5. LDSC QC verification
cat("[5] Running LDSC orthogonality & FinnGen replication QC...
")
setwd(MUNGED)
munge(files = c(f_adip, f_int), hm3 = HM3,
      trait.names = c("Adiposity_Factor", "Intrinsic_AF"),
      maf.filter = 0.01, log.name = "phase2_sub", parallel = FALSE)

m_files <- file.path(MUNGED, paste0(c("Adiposity_Factor", "Intrinsic_AF", "AF_Yuan", "AF_FinnGen"), ".sumstats.gz"))
setwd(RES)
ldsc_qc <- ldsc(
  traits = m_files,
  sample.prev = c(NA, 0.5, 0.5, 0.5),
  population.prev = c(NA, 0.02, 0.02, 0.02),
  ld = LDREF, wld = LDREF,
  trait.names = c("Adiposity_Factor", "Intrinsic_AF", "AF_Yuan", "AF_FinnGen"),
  ldsc.log = "phase2_subtraction_qc",
  stand = TRUE
)
saveRDS(ldsc_qc, file.path(RES, "ldsc_phase2_subtraction_qc.rds"))

S_qc <- ldsc_qc$S; V_qc <- ldsc_qc$V; Vs_qc <- ldsc_qc$V_Stand
tn <- c("Adiposity_Factor", "Intrinsic_AF", "AF_Yuan", "AF_FinnGen")
dimnames(S_qc) <- list(tn, tn)
Rg_qc <- cov2cor(S_qc)
se_Rg <- matrix(NA_real_, 4, 4)
se_Rg[lower.tri(se_Rg, diag = TRUE)] <- sqrt(diag(Vs_qc))
se_Rg[upper.tri(se_Rg)] <- t(se_Rg)[upper.tri(se_Rg)]
dimnames(se_Rg) <- list(tn, tn)
se_S <- matrix(NA_real_, 4, 4)
se_S[lower.tri(se_S, diag = TRUE)] <- sqrt(diag(V_qc))
se_S[upper.tri(se_S)] <- t(se_S)[upper.tri(se_S)]
dimnames(se_S) <- list(tn, tn)

cat("
=== LDSC QC (Liability-Matched): Genetic Correlations (rg) ===
")
print(round(Rg_qc, 4))
cat("=== LDSC QC: h2 (diag S) and h2 Z ===
")
h2_qc <- data.frame(
  trait = tn,
  h2 = diag(S_qc),
  h2_se = diag(se_S),
  h2_Z = diag(S_qc) / diag(se_S),
  intercept = diag(ldsc_qc$I)
)
print(h2_qc)
write.csv(h2_qc, file.path(RES, "phase2_ldsc_qc_h2.csv"), row.names = FALSE)

rg_pairs <- do.call(rbind, lapply(1:3, function(i) do.call(rbind, lapply((i+1):4, function(j) {
  z <- Rg_qc[i,j] / se_Rg[i,j]
  data.frame(trait1 = tn[i], trait2 = tn[j], rg = Rg_qc[i,j], se = se_Rg[i,j], z = z, p = 2*pnorm(-abs(z)))
}))))
write.csv(rg_pairs, file.path(RES, "phase2_ldsc_qc_rg.csv"), row.names = FALSE)
print(rg_pairs)

summary_21 <- list(
  n_snps_hm3 = nrow(SS7),
  gamma_AF_on_Adiposity = gamma7,
  gamma_se = gamma7_se,
  gamma_std = gamma7_std,
  neff_Adiposity_Factor = round(neff_Adip),
  neff_Intrinsic_AF = round(neff_Int_liab),
  gws_snps = list(
    AF_Yuan = sum(2 * pnorm(-abs(B7[,7]/S7[,7])) < 5e-8, na.rm=TRUE),
    Adiposity_Factor = sum(p_Adip < 5e-8, na.rm=TRUE),
    Intrinsic_AF = sum(p_Int < 5e-8, na.rm=TRUE),
    Q_SNP_het = sum(Q_pval < 5e-8, na.rm=TRUE)
  ),
  verification_500snps = verif,
  ldsc_qc_h2 = h2_qc,
  ldsc_qc_rg = rg_pairs
)
write_json(summary_21, file.path(RES, "phase2_step21_summary.json"), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("
Step 2.1 COMPLETED in %.1fs
", (proc.time() - t0)[3]))

stopifnot(exists("dt_int"), exists("dt_adip"), nrow(dt_int) == nrow(dt_adip), nrow(dt_int) > 1000000L)

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
