#!/usr/bin/env Rscript
# Stage V3-1 Module P0-1: True Internal GWAS-by-Subtraction Replication INSIDE UKB (GCST90624414)
# Computes UKB residual AF and UKB adiposity-associated proportion using exact 9-trait LDSC sampling covariance,
# benchmarks Discovery residual AF vs UKB residual AF (266 residual leads & 427 total AF leads),
# checks replication of adiposity-associated proportion across the 13 adiposity-associated loci (incl. FTO, GNPDA2, TMEM18),
# and evaluates CTSN EUR LAA colocalisation for FAM13B & HIVEP3 in UKB raw AF vs UKB residual AF (STRICT n_snps >= 20).

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(GenomicSEM)
  library(data.table)
  library(coloc)
  library(jsonlite)
})
setDTthreads(6)

BASE <- "/workspace/af_adiposity_gsem"
PREP <- file.path(BASE, "prepped")
RES  <- file.path(BASE, "results")
CTSN_RDS <- "/workspace/lettre_laa_eqtl/raw/cis_eqtls_CTSN_raw.rds"
MIN_SNPS <- 20L

t0 <- proc.time()
cat("[P0-1] Loading SS7, 9-trait LDSC, UKB AF (GCST90624414), and discovery decomposition tables...\n")
SS7    <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
ldsc9  <- readRDS(file.path(RES, "ldsc_primary_9traits.rds"))
dt_ukb <- fread(file.path(PREP, "hm3_AF_UKB.tsv.gz"))
dt_disc_427 <- fread(file.path(RES, "step22_427_AF_loci_decomposition_v2.tsv"))
leads_266   <- fread(file.path(RES, "phase2_leads_Intrinsic_AF.csv"))

traits6 <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT")
stopifnot(all(colnames(ldsc9$S)[c(1:6, 8)] == c(traits6, "AF_UKB")))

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
ldsc7_ukb <- sub_cov(ldsc9, c(1:6, 8))
ldsc6     <- sub_cov(ldsc9, 1:6)

model_ukb <- '
  Adiposity =~ NA*BMI + WHR + BFpct + VAT + ASAT + GFAT
  Adiposity ~~ 1*Adiposity
  AF_UKB ~ Adiposity
'
fit_ukb <- usermodel(ldsc7_ukb, estimation = "DWLS", model = model_ukb, CFIcalc = TRUE, std.lv = TRUE)
res_ukb <- fit_ukb$results
lam_ukb <- res_ukb$Unstand_Est[res_ukb$lhs == "Adiposity" & res_ukb$op == "=~"]
names(lam_ukb) <- res_ukb$rhs[res_ukb$lhs == "Adiposity" & res_ukb$op == "=~"]
lam_ukb <- lam_ukb[traits6]
gamma_ukb     <- res_ukb$Unstand_Est[res_ukb$lhs == "AF_UKB" & res_ukb$op == "~" & res_ukb$rhs == "Adiposity"]
gamma_ukb_se  <- as.numeric(res_ukb$Unstand_SE[res_ukb$lhs == "AF_UKB" & res_ukb$op == "~" & res_ukb$rhs == "Adiposity"])
gamma_ukb_std <- res_ukb$STD_Genotype[res_ukb$lhs == "AF_UKB" & res_ukb$op == "~" & res_ukb$rhs == "Adiposity"]

cat(sprintf("  UKB M1: gamma_UKB = %.6f (SE = %.6f, STD = %.4f, R2 = %.2f%%)\n",
            gamma_ukb, gamma_ukb_se, gamma_ukb_std, 100 * gamma_ukb_std^2))

dt_ss <- as.data.table(SS7)
m <- merge(dt_ss, dt_ukb[, .(SNP, ukb_A1 = A1, ukb_A2 = A2, ukb_BETA_raw = BETA, ukb_SE_raw = SE, ukb_P_raw = P, ukb_N = N)],
           by = "SNP", sort = FALSE)
m[, ukb_sign := ifelse(A1 == ukb_A1 & A2 == ukb_A2, 1,
                ifelse(A1 == ukb_A2 & A2 == ukb_A1, -1, NA_real_))]
m <- m[!is.na(ukb_sign) & is.finite(ukb_BETA_raw) & is.finite(ukb_SE_raw) & ukb_SE_raw > 0]

liab_factor <- function(pop, samp) (pop^2 * (1 - pop)^2) / (samp * (1 - samp) * dnorm(qnorm(1 - pop))^2)
lf02 <- liab_factor(0.02, 0.5)
N_eff_ukb <- median(m$ukb_N, na.rm = TRUE)
z_ukb <- (m$ukb_BETA_raw * m$ukb_sign) / m$ukb_SE_raw
denom_ukb <- sqrt(N_eff_ukb * 2 * m$MAF * (1 - m$MAF))
m[, beta_total_UKB := (z_ukb / denom_ukb) * sqrt(lf02)]
m[, se_total_UKB   := (1     / denom_ukb) * sqrt(lf02)]
m[, z_total_UKB    := beta_total_UKB / se_total_UKB]
m[, p_total_UKB    := 2 * pnorm(-abs(z_total_UKB))]

B6 <- as.matrix(m[, paste0("beta.", traits6), with = FALSE])
S6 <- as.matrix(m[, paste0("se.", traits6), with = FALSE])
B7_ukb <- cbind(B6, m$beta_total_UKB)
S7_ukb <- cbind(S6, m$se_total_UKB)
I6     <- ldsc6$I
I7_ukb <- ldsc7_ukb$I

W6 <- 1 / (S6^2)
denom_w <- as.vector(W6 %*% (lam_ukb^2))
A6 <- sweep(W6, 2, lam_ukb, "*") / denom_w

beta_adip_ukb <- rowSums(A6 * B6)
AS6 <- A6 * S6
se_adip_ukb <- sqrt(rowSums((AS6 %*% I6) * AS6))

beta_ind_UKB <- gamma_ukb * beta_adip_ukb
se_ind_UKB   <- abs(gamma_ukb) * se_adip_ukb
z_ind_UKB    <- beta_ind_UKB / se_ind_UKB
p_ind_UKB    <- 2 * pnorm(-abs(z_ind_UKB))

cov_ukb_adip <- m$se_total_UKB * as.vector(AS6 %*% I7_ukb[7, 1:6])
beta_res_UKB <- m$beta_total_UKB - beta_ind_UKB
C7_ukb  <- cbind(-gamma_ukb * A6, 1)
CS7_ukb <- C7_ukb * S7_ukb
se_res_UKB <- sqrt(rowSums((CS7_ukb %*% I7_ukb) * CS7_ukb))
var_explicit <- I7_ukb[7, 7] * m$se_total_UKB^2 + se_ind_UKB^2 - 2 * gamma_ukb * cov_ukb_adip
stopifnot(max(abs(se_res_UKB^2 - var_explicit)) < 1e-12)

z_res_UKB <- beta_res_UKB / se_res_UKB
p_res_UKB <- 2 * pnorm(-abs(z_res_UKB))

m[, ":="(
  beta_adip_UKB = beta_adip_ukb,
  se_adip_UKB   = se_adip_ukb,
  beta_ind_UKB  = beta_ind_UKB,
  se_ind_UKB    = se_ind_UKB,
  p_ind_UKB     = p_ind_UKB,
  cov_total_adip_UKB = cov_ukb_adip,
  beta_res_UKB  = beta_res_UKB,
  se_res_UKB    = se_res_UKB,
  z_res_UKB     = z_res_UKB,
  p_res_UKB     = p_res_UKB,
  prop_adip_UKB = beta_ind_UKB / beta_total_UKB
)]
cat(sprintf("  Computed UKB internal GWAS-by-subtraction across %d HM3 SNPs (N_eff_UKB=%.2f)\n", nrow(m), N_eff_ukb))

ukb_gwas_out <- m[, .(SNP, CHR, BP, A1, A2, MAF,
                      beta_total_UKB, se_total_UKB, z_total_UKB, p_total_UKB,
                      beta_res_UKB, se_res_UKB, z_res_UKB, p_res_UKB,
                      beta_ind_UKB, se_ind_UKB, p_ind_UKB, prop_adip_UKB)]
fwrite(ukb_gwas_out, file.path(RES, "gwas_UKB_internal_decomp_hm3.tsv.gz"), sep = "\t")

eval_rep <- function(disc_dt, disc_beta_col, label) {
  j <- merge(disc_dt, ukb_gwas_out[, .(SNP, ukb_A1 = A1, ukb_A2 = A2,
                                       beta_total_UKB, se_total_UKB, p_total_UKB,
                                       beta_res_UKB, se_res_UKB, p_res_UKB,
                                       beta_ind_UKB, se_ind_UKB, p_ind_UKB, prop_adip_UKB)],
             by = "SNP", sort = FALSE)
  j[, sgn := ifelse(A1 == ukb_A1 & A2 == ukb_A2, 1, ifelse(A1 == ukb_A2 & A2 == ukb_A1, -1, NA_real_))]
  j <- j[!is.na(sgn)]
  n <- nrow(j)
  b_disc <- j[[disc_beta_col]]
  b_ukb_res <- j$beta_res_UKB * j$sgn
  b_ukb_tot <- j$beta_total_UKB * j$sgn

  k_res_dir <- sum(sign(b_disc) == sign(b_ukb_res))
  k_res_nom <- sum(sign(b_disc) == sign(b_ukb_res) & j$p_res_UKB < 0.05)
  k_res_bonf <- sum(sign(b_disc) == sign(b_ukb_res) & j$p_res_UKB < 0.05 / n)
  r_res <- cor(b_disc, b_ukb_res, use = "complete.obs")
  p_binom_res <- binom.test(k_res_dir, n, 0.5, alternative = "greater")$p.value

  k_tot_dir <- sum(sign(b_disc) == sign(b_ukb_tot))
  k_tot_nom <- sum(sign(b_disc) == sign(b_ukb_tot) & j$p_total_UKB < 0.05)
  k_tot_bonf <- sum(sign(b_disc) == sign(b_ukb_tot) & j$p_total_UKB < 0.05 / n)
  r_tot <- cor(b_disc, b_ukb_tot, use = "complete.obs")
  p_binom_tot <- binom.test(k_tot_dir, n, 0.5, alternative = "greater")$p.value

  list(
    label = label,
    n_matched = n,
    vs_ukb_residual = list(
      same_dir_n = k_res_dir, same_dir_pct = 100 * k_res_dir / n, binom_p = p_binom_res,
      nominal_p05_n = k_res_nom, nominal_p05_pct = 100 * k_res_nom / n,
      bonf_n = k_res_bonf, bonf_pct = 100 * k_res_bonf / n,
      pearson_r = r_res
    ),
    vs_ukb_total = list(
      same_dir_n = k_tot_dir, same_dir_pct = 100 * k_tot_dir / n, binom_p = p_binom_tot,
      nominal_p05_n = k_tot_nom, nominal_p05_pct = 100 * k_tot_nom / n,
      bonf_n = k_tot_bonf, bonf_pct = 100 * k_tot_bonf / n,
      pearson_r = r_tot
    )
  )
}

rep_266 <- eval_rep(leads_266, "BETA", "Discovery_266_residual_leads")
rep_427_res <- eval_rep(dt_disc_427, "beta_direct", "Discovery_427_AF_leads_direct_component")
rep_427_tot <- eval_rep(dt_disc_427, "beta_total",  "Discovery_427_AF_leads_total_component")

out_427 <- merge(
  dt_disc_427[, .(SNP, CHR, BP, A1, A2, nearest_gene, stat_stratum, category,
                  beta_total_disc = beta_total, se_total_disc = se_total, p_total_disc = p_total,
                  beta_direct_disc = beta_direct, se_direct_disc = se_direct, p_direct_disc = p_direct,
                  beta_indirect_disc = beta_indirect, se_indirect_disc = se_indirect, p_indirect_disc = p_indirect,
                  prop_adip_disc = prop_adip_component)],
  ukb_gwas_out[, .(SNP, ukb_A1 = A1, ukb_A2 = A2,
                   beta_total_UKB, se_total_UKB, p_total_UKB,
                   beta_res_UKB, se_res_UKB, p_res_UKB,
                   beta_ind_UKB, se_ind_UKB, p_ind_UKB, prop_adip_UKB)],
  by = "SNP", all.x = TRUE, sort = FALSE
)
out_427[, sgn := ifelse(A1 == ukb_A1 & A2 == ukb_A2, 1, ifelse(A1 == ukb_A2 & A2 == ukb_A1, -1, NA_real_))]
out_427[, ":="(
  beta_total_UKB = beta_total_UKB * sgn,
  beta_res_UKB   = beta_res_UKB   * sgn,
  beta_ind_UKB   = beta_ind_UKB   * sgn
)]
out_427[, c("ukb_A1", "ukb_A2", "sgn") := NULL]
fwrite(out_427, file.path(RES, "v3_ukb_internal_decomposition.tsv"), sep = "\t")

sub13 <- out_427[category == "Adiposity_Mediated"]
stopifnot(nrow(sub13) == 13L)
sub13 <- sub13[order(-prop_adip_disc)]
sub13_valid <- sub13[is.finite(prop_adip_UKB) & is.finite(beta_total_UKB)]

r_prop13_pearson  <- cor(sub13_valid$prop_adip_disc, sub13_valid$prop_adip_UKB, method = "pearson")
r_prop13_spearman <- cor(sub13_valid$prop_adip_disc, sub13_valid$prop_adip_UKB, method = "spearman")
p_prop13_spearman <- cor.test(sub13_valid$prop_adip_disc, sub13_valid$prop_adip_UKB, method = "spearman")$p.value
r_ind13_pearson   <- cor(sub13_valid$beta_indirect_disc, sub13_valid$beta_ind_UKB, method = "pearson")

sub427_nom <- out_427[is.finite(p_total_UKB) & p_total_UKB < 0.05 & sign(beta_total_disc) == sign(beta_total_UKB)]
r_prop427_spearman <- cor(sub427_nom$prop_adip_disc, sub427_nom$prop_adip_UKB, method = "spearman")
r_prop427_pearson  <- cor(sub427_nom$prop_adip_disc, sub427_nom$prop_adip_UKB, method = "pearson")

top3_genes <- c("FTO", "GNPDA2", "TMEM18")
top3_ukb <- sub13[nearest_gene %in% top3_genes, .(SNP, nearest_gene, prop_adip_disc, prop_adip_UKB,
                                                   beta_total_UKB, p_total_UKB, beta_res_UKB, p_res_UKB,
                                                   beta_ind_UKB, p_ind_UKB)]
n_13_same_dir_ind <- sum(sign(sub13_valid$beta_indirect_disc) == sign(sub13_valid$beta_ind_UKB))
n_13_gt20_ukb     <- sum(sub13_valid$prop_adip_UKB >= 0.20)
n_13_gt50_ukb     <- sum(sub13_valid$prop_adip_UKB > 0.50)

cat("[P0-1] Running CTSN EUR LAA coloc for FAM13B & HIVEP3 in UKB raw AF vs UKB residual AF...\n")
eq <- as.data.table(readRDS(CTSN_RDS))
eq[, ensg_base := sub("\\..*$", "", gene)]
eq[, se_eqtl := abs(beta / statistic)]
eq <- eq[is.finite(se_eqtl) & se_eqtl > 0 & is.finite(beta)]
eq[, CHR := as.integer(sub("^chr([0-9]+)_.*$", "\\1", chr_pos))]
eq[, BP  := as.integer(sub("^chr[0-9]+_([0-9]+)$", "\\1", chr_pos))]
eq <- eq[ensg_base %in% c("ENSG00000031003", "ENSG00000127124")]
ukb_gwas_out[, chr_pos := paste0("chr", CHR, "_", BP)]

run_gene_coloc_ukb <- function(ensg, gname) {
  eg <- eq[ensg_base == ensg]
  mm <- merge(eg[, .(chr_pos, eq_A1 = A1, eq_A2 = A2, eq_beta = beta, eq_se = se_eqtl, eq_p = pvalue, eq_maf = MAF)],
              ukb_gwas_out[, .(chr_pos, SNP, CHR, BP, gw_A1 = A1, gw_A2 = A2, gw_maf = MAF,
                               beta_total_UKB, se_total_UKB, p_total_UKB,
                               beta_res_UKB, se_res_UKB, p_res_UKB)],
              by = "chr_pos")
  mm[, eq_sign := ifelse(gw_A1 == eq_A2 & gw_A2 == eq_A1, 1,
                  ifelse(gw_A1 == eq_A1 & gw_A2 == eq_A2, -1, NA_real_))]
  mm <- mm[!is.na(eq_sign)]
  mm <- unique(mm, by = "SNP")
  stopifnot(nrow(mm) >= MIN_SNPS)
  eq_b <- mm$eq_beta * mm$eq_sign
  maf_v <- pmin(pmax(mm$gw_maf, 0.005), 0.495)
  d_eq <- list(snp = mm$SNP, beta = eq_b, varbeta = mm$eq_se^2, MAF = maf_v, N = 62L, type = "quant", sdY = 1)
  d_raw <- list(snp = mm$SNP, beta = mm$beta_total_UKB, varbeta = mm$se_total_UKB^2, MAF = maf_v, N = round(N_eff_ukb), type = "quant", sdY = 1)
  d_res <- list(snp = mm$SNP, beta = mm$beta_res_UKB,   varbeta = mm$se_res_UKB^2,   MAF = maf_v, N = round(N_eff_ukb), type = "quant", sdY = 1)
  c_raw <- suppressWarnings(coloc.abf(d_raw, d_eq)$summary)
  c_res <- suppressWarnings(coloc.abf(d_res, d_eq)$summary)
  list(
    gene = gname, ensg = ensg, n_snps = nrow(mm),
    ukb_raw_min_p = min(mm$p_total_UKB), ukb_res_min_p = min(mm$p_res_UKB),
    eqtl_min_p = min(mm$eq_p),
    ukb_raw_PP_H3 = unname(c_raw["PP.H3.abf"]), ukb_raw_PP_H4 = unname(c_raw["PP.H4.abf"]),
    ukb_res_PP_H3 = unname(c_res["PP.H3.abf"]), ukb_res_PP_H4 = unname(c_res["PP.H4.abf"]),
    delta_PP_H4 = unname(c_res["PP.H4.abf"] - c_raw["PP.H4.abf"])
  )
}

coloc_ukb_fam13b <- run_gene_coloc_ukb("ENSG00000031003", "FAM13B")
coloc_ukb_hivep3 <- run_gene_coloc_ukb("ENSG00000127124", "HIVEP3")

summary_obj <- list(
  ukb_m1_model = list(
    gamma_unstd = gamma_ukb, gamma_se = gamma_ukb_se, gamma_std = gamma_ukb_std,
    r2_pct = 100 * gamma_ukb_std^2, N_eff_ukb = N_eff_ukb, n_hm3_snps = nrow(m),
    cross_trait_intercepts_ukb_vs_adip = setNames(as.numeric(I7_ukb[7, 1:6]), traits6)
  ),
  replication_266_residual_leads = rep_266,
  replication_427_AF_leads_direct = rep_427_res,
  replication_427_AF_leads_total  = rep_427_tot,
  adiposity_13_loci_replication = list(
    n_loci = nrow(sub13),
    n_matched_ukb = nrow(sub13_valid),
    indirect_same_dir_n = n_13_same_dir_ind,
    indirect_beta_pearson_r = r_ind13_pearson,
    prop_adip_pearson_r = r_prop13_pearson,
    prop_adip_spearman_rho = r_prop13_spearman,
    prop_adip_spearman_p = p_prop13_spearman,
    n_prop_ge_20pct_in_ukb = n_13_gt20_ukb,
    n_prop_gt_50pct_in_ukb = n_13_gt50_ukb,
    all_427_nominal_ukb_n = nrow(sub427_nom),
    all_427_nominal_prop_spearman_rho = r_prop427_spearman,
    all_427_nominal_prop_pearson_r = r_prop427_pearson,
    top3_loci = top3_ukb,
    all_13_loci = sub13[, .(SNP, nearest_gene, prop_adip_disc, prop_adip_UKB,
                            beta_total_disc, beta_total_UKB, p_total_UKB,
                            beta_direct_disc, beta_res_UKB, p_res_UKB,
                            beta_indirect_disc, beta_ind_UKB, p_ind_UKB)]
  ),
  ukb_ctsn_coloc = list(FAM13B = coloc_ukb_fam13b, HIVEP3 = coloc_ukb_hivep3)
)

write_json(summary_obj, file.path(RES, "v3_ukb_internal_decomp_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)

cat("\n=== P0-1 SUMMARY ===\n")
cat(sprintf("266 residual leads vs UKB residual: %d/%d (%.2f%%) dir, %d (%.2f%%) P<0.05, %d (%.2f%%) Bonf, r=%.4f\n",
            rep_266$vs_ukb_residual$same_dir_n, rep_266$n_matched, rep_266$vs_ukb_residual$same_dir_pct,
            rep_266$vs_ukb_residual$nominal_p05_n, rep_266$vs_ukb_residual$nominal_p05_pct,
            rep_266$vs_ukb_residual$bonf_n, rep_266$vs_ukb_residual$bonf_pct, rep_266$vs_ukb_residual$pearson_r))
cat(sprintf("266 residual leads vs UKB total:    %d/%d (%.2f%%) dir, %d (%.2f%%) P<0.05, %d (%.2f%%) Bonf, r=%.4f\n",
            rep_266$vs_ukb_total$same_dir_n, rep_266$n_matched, rep_266$vs_ukb_total$same_dir_pct,
            rep_266$vs_ukb_total$nominal_p05_n, rep_266$vs_ukb_total$nominal_p05_pct,
            rep_266$vs_ukb_total$bonf_n, rep_266$vs_ukb_total$bonf_pct, rep_266$vs_ukb_total$pearson_r))
cat(sprintf("427 AF leads (direct) vs UKB res:   %d/%d (%.2f%%) dir, %d (%.2f%%) P<0.05, %d (%.2f%%) Bonf, r=%.4f\n",
            rep_427_res$vs_ukb_residual$same_dir_n, rep_427_res$n_matched, rep_427_res$vs_ukb_residual$same_dir_pct,
            rep_427_res$vs_ukb_residual$nominal_p05_n, rep_427_res$vs_ukb_residual$nominal_p05_pct,
            rep_427_res$vs_ukb_residual$bonf_n, rep_427_res$vs_ukb_residual$bonf_pct, rep_427_res$vs_ukb_residual$pearson_r))
cat(sprintf("13 adiposity loci prop_adip disc vs UKB: Pearson r=%.4f, Spearman rho=%.4f (P=%.3e); >=20%% in UKB: %d/13; >50%% in UKB: %d/13\n",
            r_prop13_pearson, r_prop13_spearman, p_prop13_spearman, n_13_gt20_ukb, n_13_gt50_ukb))
print(sub13[, .(SNP, nearest_gene, prop_disc = round(100*prop_adip_disc, 1), prop_ukb = round(100*prop_adip_UKB, 1), p_tot_ukb = signif(p_total_UKB, 3), p_res_ukb = signif(p_res_UKB, 3))])
cat(sprintf("UKB CTSN coloc FAM13B (n=%d): raw PP.H4=%.4f -> res PP.H4=%.4f (delta=%+.4f)\n",
            coloc_ukb_fam13b$n_snps, coloc_ukb_fam13b$ukb_raw_PP_H4, coloc_ukb_fam13b$ukb_res_PP_H4, coloc_ukb_fam13b$delta_PP_H4))
cat(sprintf("UKB CTSN coloc HIVEP3 (n=%d): raw PP.H4=%.4f -> res PP.H4=%.4f (delta=%+.4f)\n",
            coloc_ukb_hivep3$n_snps, coloc_ukb_hivep3$ukb_raw_PP_H4, coloc_ukb_hivep3$ukb_res_PP_H4, coloc_ukb_hivep3$delta_PP_H4))
cat(sprintf("Done in %.1fs.\n", (proc.time() - t0)[3]))
