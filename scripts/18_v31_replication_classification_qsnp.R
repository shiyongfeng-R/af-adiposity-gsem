#!/usr/bin/env Rscript
# Stage V3.1 Module 2:
#   - Side-by-side Raw AF vs Residual AF replication benchmark in UKB (425 testable loci & 266 residual leads)
#   - Exact code-aligned locus classification with transparent sub-counts (111 nominal / 75 BH-FDR among 378; 6 >=20% among 26)
#   - Official GenomicSEM::userGWAS Q_SNP as authoritative (33/427 genome-wide; 4/13 adiposity-associated: FTO, TMEM18, SNRPC, GNPDA2)
#   - Updated 4-locus multi-model sensitivity (adding GNPDA2)

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(data.table)
  library(GenomicSEM)
  library(jsonlite)
})
setDTthreads(6)

BASE <- "/workspace/af_adiposity_gsem"
RES  <- file.path(BASE, "results")

cat("[V3.1-2] Loading 427-locus tables, official userGWAS Q_SNP, UKB internal decomposition, and LDSC inputs...\n")
dt_ci  <- fread(file.path(RES, "v3_427_loci_with_ci.tsv"))
dt_ug  <- fread(file.path(RES, "v3_usergwas_validation_427.tsv"))
dt_ukb <- fread(file.path(RES, "v3_ukb_internal_decomposition.tsv"))
g_ukb  <- fread(file.path(RES, "gwas_UKB_internal_decomp_hm3.tsv.gz"))
leads_res <- fread(file.path(RES, "phase2_leads_Intrinsic_AF.csv"))
SS7    <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
dt_int <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
ldsc9  <- readRDS(file.path(RES, "ldsc_primary_9traits.rds"))

# ------------------------------------------------------------------
# 1. Side-by-side Raw AF vs Residual AF replication benchmark in UKB
# ------------------------------------------------------------------
calc_rep_stats <- function(b_disc, b_ukb, p_ukb, label) {
  ok <- is.finite(b_disc) & is.finite(b_ukb) & is.finite(p_ukb)
  bd <- b_disc[ok]; bu <- b_ukb[ok]; pu <- p_ukb[ok]
  n  <- length(bd)
  same_sign <- sum(sign(bd) == sign(bu))
  bt_p <- binom.test(same_sign, n, p = 0.5, alternative = "greater")$p.value
  nom  <- sum(sign(bd) == sign(bu) & pu < 0.05)
  bonf <- sum(sign(bd) == sign(bu) & pu < (0.05 / n))
  list(
    label = label, n_testable = n,
    n_same_sign = same_sign, pct_same_sign = 100 * same_sign / n, binom_p = bt_p,
    n_nominal_same_sign = nom, pct_nominal = 100 * nom / n,
    n_bonf_same_sign = bonf, pct_bonf = 100 * bonf / n, bonf_alpha = 0.05 / n,
    pearson_r = cor(bd, bu, method = "pearson"),
    spearman_rho = cor(bd, bu, method = "spearman")
  )
}

# A) All 425 testable discovery AF lead loci
rep_425_raw <- calc_rep_stats(dt_ukb$beta_total_disc,  dt_ukb$beta_total_UKB, dt_ukb$p_total_UKB, "425_discovery_AF_loci_Raw_AF")
rep_425_res <- calc_rep_stats(dt_ukb$beta_direct_disc, dt_ukb$beta_res_UKB,   dt_ukb$p_res_UKB,   "425_discovery_AF_loci_Residual_AF")

# B) All 266 testable Residual AF genome-wide lead loci
# Merge leads_res with SS7 (raw AF), dt_int (residual AF), and g_ukb (UKB raw & residual AF)
m_res <- merge(leads_res[, .(SNP)],
               data.table(SNP = SS7$SNP, A1 = SS7$A1, A2 = SS7$A2, beta_raw_disc = SS7$beta.AF_Yuan),
               by = "SNP")
m_res <- merge(m_res, dt_int[, .(SNP, iA1 = A1, iA2 = A2, beta_res_disc = BETA)], by = "SNP")
m_res <- merge(m_res, g_ukb[, .(SNP, uA1 = A1, uA2 = A2, beta_raw_ukb = beta_total_UKB, p_raw_ukb = p_total_UKB,
                                beta_res_ukb = beta_res_UKB, p_res_ukb = p_res_UKB)], by = "SNP")
s_i <- ifelse(m_res$A1 == m_res$iA1 & m_res$A2 == m_res$iA2, 1, ifelse(m_res$A1 == m_res$iA2 & m_res$A2 == m_res$iA1, -1, NA_real_))
s_u <- ifelse(m_res$A1 == m_res$uA1 & m_res$A2 == m_res$uA2, 1, ifelse(m_res$A1 == m_res$uA2 & m_res$A2 == m_res$uA1, -1, NA_real_))
m_res <- m_res[!is.na(s_i) & !is.na(s_u)]
m_res[, ":="(beta_res_disc = beta_res_disc * s_i, beta_raw_ukb = beta_raw_ukb * s_u, beta_res_ukb = beta_res_ukb * s_u)]

rep_266_raw <- calc_rep_stats(m_res$beta_raw_disc, m_res$beta_raw_ukb, m_res$p_raw_ukb, "266_residual_AF_leads_Raw_AF")
rep_266_res <- calc_rep_stats(m_res$beta_res_disc, m_res$beta_res_ukb, m_res$p_res_ukb, "266_residual_AF_leads_Residual_AF")

rep_bench <- list(
  note = "Discovery and UKB decompositions share the same 6 adiposity GWAS; indirect-effect concordance (13/13, r~1) is expected by construction and is not independent evidence.",
  discovery_425_loci = list(raw_AF = rep_425_raw, residual_AF = rep_425_res),
  residual_266_leads = list(raw_AF = rep_266_raw, residual_AF = rep_266_res)
)
write_json(rep_bench, file.path(RES, "v31_replication_benchmark.json"), pretty = TRUE, auto_unbox = TRUE, digits = 6)

cat(sprintf("  425 loci: Raw AF r=%.5f (%.2f%% concord, %.2f%% nom, %.2f%% bonf) | Residual AF r=%.5f (%.2f%% concord, %.2f%% nom, %.2f%% bonf)\n",
            rep_425_raw$pearson_r, rep_425_raw$pct_same_sign, rep_425_raw$pct_nominal, rep_425_raw$pct_bonf,
            rep_425_res$pearson_r, rep_425_res$pct_same_sign, rep_425_res$pct_nominal, rep_425_res$pct_bonf))
cat(sprintf("  266 leads: Raw AF r=%.5f (%.2f%% concord, %.2f%% nom, %.2f%% bonf) | Residual AF r=%.5f (%.2f%% concord, %.2f%% nom, %.2f%% bonf)\n",
            rep_266_raw$pearson_r, rep_266_raw$pct_same_sign, rep_266_raw$pct_nominal, rep_266_raw$pct_bonf,
            rep_266_res$pearson_r, rep_266_res$pct_same_sign, rep_266_res$pct_nominal, rep_266_res$pct_bonf))

# ------------------------------------------------------------------
# 2. Exact code-aligned classification + Official userGWAS Q_SNP
# ------------------------------------------------------------------
dt <- merge(dt_ci, dt_ug[, .(SNP, ug_Q_SNP, ug_Q_SNP_P, an_Q_SNP, an_Q_SNP_P)], by = "SNP", sort = FALSE)
stopifnot(nrow(dt) == 427L)

# Promote official userGWAS Q_SNP to authoritative Q_SNP / Q_SNP_P
dt[, ":="(
  Q_SNP_analytic   = Q_SNP,
  Q_SNP_P_analytic = Q_SNP_P,
  Q_SNP            = ug_Q_SNP,
  Q_SNP_P          = ug_Q_SNP_P,
  Q_SNP_gws        = ug_Q_SNP_P < 5e-8
)]

alpha_bonf <- 0.05 / nrow(dt)
dt[, q_indirect_bh := p.adjust(p_indirect, method = "BH")]

# Exact code-aligned stratum names (transparently describing the statistical decision rule)
dt[, stratum_v31 := fcase(
  p_indirect < alpha_bonf & p_direct >= alpha_bonf,
    "Adiposity-associated (Bonferroni indirect, non-Bonferroni direct)",
  p_indirect < alpha_bonf & p_direct < alpha_bonf & opposite_dir == FALSE,
    "Shared concordant (Bonferroni indirect & direct, same sign)",
  p_indirect < alpha_bonf & p_direct < alpha_bonf & opposite_dir == TRUE,
    "Discordant / antagonistic (Bonferroni indirect & direct, opposite sign)",
  p_direct < alpha_bonf & p_indirect >= alpha_bonf,
    "Not meeting Bonferroni adiposity-associated criteria",
  default = "Other"
)]

# Verify exact counts
n_adip13 <- sum(dt$stratum_v31 == "Adiposity-associated (Bonferroni indirect, non-Bonferroni direct)")
n_shared <- sum(dt$stratum_v31 == "Shared concordant (Bonferroni indirect & direct, same sign)")
n_disc   <- sum(dt$stratum_v31 == "Discordant / antagonistic (Bonferroni indirect & direct, opposite sign)")
n_notmet <- sum(dt$stratum_v31 == "Not meeting Bonferroni adiposity-associated criteria")
stopifnot(n_adip13 == 13L, n_shared == 26L, n_disc == 10L, n_notmet == 378L)

sub378 <- dt[stratum_v31 == "Not meeting Bonferroni adiposity-associated criteria"]
n_378_nom <- sum(sub378$p_indirect < 0.05)
n_378_fdr <- sum(sub378$q_indirect_bh < 0.05)
n_378_ge05 <- sum(sub378$p_indirect >= 0.05)

sub26 <- dt[stratum_v31 == "Shared concordant (Bonferroni indirect & direct, same sign)"]
n_26_ge20 <- sum(sub26$prop_adip_component >= 0.20)
n_26_lt20 <- sum(sub26$prop_adip_component < 0.20)

sub13 <- dt[stratum_v31 == "Adiposity-associated (Bonferroni indirect, non-Bonferroni direct)"][order(-prop_adip_component)]
n_13_gt50 <- sum(sub13$prop_adip_component > 0.50)
n_13_20_50 <- sum(sub13$prop_adip_component >= 0.20 & sub13$prop_adip_component <= 0.50)
n_13_nom_dir <- sum(sub13$p_direct < 0.05)

n_qsnp_all_ug <- sum(dt$Q_SNP_P < 5e-8)
n_qsnp_all_an <- sum(dt$Q_SNP_P_analytic < 5e-8)
n_qsnp_13_ug  <- sum(sub13$Q_SNP_P < 5e-8)
qsnp_13_genes <- sub13[Q_SNP_P < 5e-8]$nearest_gene

cat(sprintf("  Classification verified: 13 (%d >50%%, %d 20-50%%, min=%.1f%%, max=%.1f%%), 26 (%d >=20%%), 10 discordant, 378 (%d nominal P<0.05, %d BH-FDR<0.05, %d P>=0.05)\n",
            n_13_gt50, n_13_20_50, 100*min(sub13$prop_adip_component), 100*max(sub13$prop_adip_component),
            n_26_ge20, n_378_nom, n_378_fdr, n_378_ge05))
cat(sprintf("  Official userGWAS Q_SNP < 5e-8: %d/427 (analytic=%d/427); among 13 loci: %d/13 (%s)\n",
            n_qsnp_all_ug, n_qsnp_all_an, n_qsnp_13_ug, paste(qsnp_13_genes, collapse = ", ")))

fwrite(dt, file.path(RES, "v31_427_loci_master.tsv"), sep = "\t")

# Consistent threshold sensitivity table across 10/20/30/50% x (Bonferroni, BH-FDR<0.05, nominal P<0.05)
thr_rows <- list()
for (th in c(0.10, 0.20, 0.30, 0.50)) {
  thr_rows[[length(thr_rows) + 1L]] <- data.table(
    prop_threshold_pct = th * 100,
    n_all_concordant_ge_thr = sum(dt$opposite_dir == FALSE & dt$prop_adip_component >= th),
    n_bonf_indirect_ge_thr  = sum(dt$opposite_dir == FALSE & dt$p_indirect < alpha_bonf & dt$prop_adip_component >= th),
    n_bonf_indirect_nonbonf_direct_ge_thr = sum(dt$p_indirect < alpha_bonf & dt$p_direct >= alpha_bonf & dt$prop_adip_component >= th),
    n_bonf_shared_concordant_ge_thr       = sum(dt$p_indirect < alpha_bonf & dt$p_direct < alpha_bonf & dt$opposite_dir == FALSE & dt$prop_adip_component >= th),
    n_fdr_indirect_ge_thr   = sum(dt$opposite_dir == FALSE & dt$q_indirect_bh < 0.05 & dt$prop_adip_component >= th),
    n_nom_indirect_ge_thr   = sum(dt$opposite_dir == FALSE & dt$p_indirect < 0.05 & dt$prop_adip_component >= th)
  )
}
dt_thr <- rbindlist(thr_rows)
fwrite(dt_thr, file.path(RES, "v31_threshold_sensitivity.tsv"), sep = "\t")
print(dt_thr)

# ------------------------------------------------------------------
# 3. Multi-model sensitivity for ALL 4 official Q_SNP-heterogeneous loci: FTO, TMEM18, SNRPC, GNPDA2
# ------------------------------------------------------------------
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
traits6 <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT")
traits5 <- c("BMI", "BFpct", "VAT", "ASAT", "GFAT")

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

ldsc6_nowhr <- sub_cov(ldsc9, c(1, 3, 4, 5, 6, 7))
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
g_bmi_ratio <- ldsc9$S[1, 7] / ldsc9$S[1, 1]

target4 <- sub13[Q_SNP_P < 5e-8][order(-prop_adip_component)]
stopifnot(nrow(target4) == 4L)

mm_rows <- list()
for (i in seq_len(nrow(target4))) {
  snp_i <- target4$SNP[i]
  row_s <- as.data.table(SS7)[SNP == snp_i]
  bt    <- target4$beta_total[i]
  b6 <- sapply(traits6, function(tr) row_s[[paste0("beta.", tr)]])
  s6 <- sapply(traits6, function(tr) row_s[[paste0("se.", tr)]])
  p6 <- 2 * pnorm(-abs(b6 / s6))

  prop_m1  <- target4$prop_adip_component[i]
  wc <- 1 / s6[c("WHR", "VAT", "BMI")]^2
  bc_hat <- sum(wc * lam_c * b6[c("WHR", "VAT", "BMI")]) / sum(wc * lam_c^2)
  ws <- 1 / s6[c("BFpct", "ASAT", "GFAT")]^2
  bs_hat <- sum(ws * lam_s * b6[c("BFpct", "ASAT", "GFAT")]) / sum(ws * lam_s^2)
  prop_m2a <- (g_c * bc_hat + g_s * bs_hat) / bt
  w5 <- 1 / s6[traits5]^2
  b5_hat <- sum(w5 * lam_5t * b6[traits5]) / sum(w5 * lam_5t^2)
  prop_5t <- (g_5t * b5_hat) / bt
  prop_bmi <- (g_bmi_ratio * b6["BMI"]) / bt

  mm_rows[[i]] <- data.table(
    SNP = snp_i, gene = target4$nearest_gene[i], A1 = target4$A1[i], A2 = target4$A2[i],
    Q_SNP_official = target4$Q_SNP[i], Q_SNP_P_official = target4$Q_SNP_P[i],
    Q_SNP_analytic = target4$Q_SNP_analytic[i], Q_SNP_P_analytic = target4$Q_SNP_P_analytic[i],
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
dt_mm4 <- rbindlist(mm_rows)
fwrite(dt_mm4, file.path(RES, "v31_qsnp_multimodel_sensitivity.tsv"), sep = "\t")
print(dt_mm4[, .(SNP, gene, Q_P = signif(Q_SNP_P_official, 3),
                 M1 = round(100*prop_M1_6trait, 1),
                 M2a = round(100*prop_M2a_2factor, 1),
                 noWHR = round(100*prop_5trait_noWHR, 1),
                 BMI = round(100*prop_BMI_only, 1))])

sum_cls <- list(
  n_total = 427L,
  alpha_bonf = alpha_bonf,
  bootstrap_draws = 10000L,
  strata_counts = list(
    adiposity_associated_bonf_ind_nonbonf_dir = n_adip13,
    adiposity_associated_gt50 = n_13_gt50,
    adiposity_associated_20_to_50 = n_13_20_50,
    adiposity_associated_min_prop = min(sub13$prop_adip_component),
    adiposity_associated_max_prop = max(sub13$prop_adip_component),
    adiposity_associated_nominal_direct_p05 = n_13_nom_dir,
    shared_concordant = n_shared,
    shared_concordant_ge20 = n_26_ge20,
    shared_concordant_lt20 = n_26_lt20,
    discordant_antagonistic = n_disc,
    not_meeting_bonf_adiposity_criteria = n_notmet,
    not_meeting_nominal_p_ind_lt005 = n_378_nom,
    not_meeting_bh_fdr_lt005 = n_378_fdr,
    not_meeting_p_ind_ge005 = n_378_ge05
  ),
  official_qsnp = list(
    n_gws_all_427_official = n_qsnp_all_ug,
    n_gws_all_427_analytic = n_qsnp_all_an,
    n_gws_among_13_official = n_qsnp_13_ug,
    genes_among_13_official = qsnp_13_genes
  ),
  multimodel_4loci = lapply(seq_len(nrow(dt_mm4)), function(i) as.list(dt_mm4[i]))
)
write_json(sum_cls, file.path(RES, "v31_classification_qsnp_summary.json"), pretty = TRUE, auto_unbox = TRUE, digits = 6)
