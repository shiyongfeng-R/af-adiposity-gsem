#!/usr/bin/env Rscript
# Phase 2.2: 1000G EUR LD Clumping, Official GenomicSEM::userGWAS Variant-Level
#            Direct vs Indirect Mediation & FinnGen R13 Independent Replication

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(GenomicSEM)
  library(data.table)
  library(jsonlite)
})
setDTthreads(6)

BASE  <- "/workspace/af_adiposity_gsem"
PREP  <- file.path(BASE, "prepped")
RES   <- file.path(BASE, "results")
PLINK <- "/workspace/afdep_mr/gwas/tools_plink1.9/plink"
BFILE <- "/workspace/afdep_mr/gwas/LDref_1000G_EUR_MAGMA/g1000_eur"
GENCODE <- "/workspace/laa_cross_ancestry_atlas/data/gencode_map_v38.tsv"

t0 <- proc.time()
SS7     <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
ldsc8   <- readRDS(file.path(RES, "ldsc_primary_8traits.rds"))
dt_adip <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"))
dt_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
dt_fg   <- fread(file.path(PREP, "hm3_AF_FinnGen.tsv.gz"))

dt_af <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = SS7$beta.AF_Yuan, SE = SS7$se.AF_Yuan,
  Z = SS7$beta.AF_Yuan / SS7$se.AF_Yuan,
  P = 2 * pnorm(-abs(SS7$beta.AF_Yuan / SS7$se.AF_Yuan))
)

clump_trait <- function(dt, label) {
  gws <- dt[!is.na(P) & P < 5e-8]
  if (nrow(gws) == 0) return(gws)
  tmp_in  <- file.path(RES, paste0("_tmp_clump_", label, ".tsv"))
  tmp_out <- file.path(RES, paste0("_tmp_clump_", label))
  fwrite(gws[, .(SNP, P)], tmp_in, sep = "\t")
  cmd <- sprintf("%s --bfile %s --clump %s --clump-p1 5e-8 --clump-p2 5e-8 --clump-r2 0.1 --clump-kb 500 --out %s --threads 6 > /dev/null 2>&1",
                 PLINK, BFILE, tmp_in, tmp_out)
  system(cmd)
  cl_file <- paste0(tmp_out, ".clumped")
  leads_ld <- if (file.exists(cl_file)) fread(cl_file)$SNP else character(0)
  leads_dt <- gws[SNP %in% leads_ld]
  rem <- gws[!SNP %in% leads_ld][order(P)]
  if (nrow(rem) > 0 && nrow(leads_dt) > 0) {
    for (i in seq_len(nrow(rem))) {
      ch <- rem$CHR[i]; bp <- rem$BP[i]
      if (nrow(leads_dt[CHR == ch & abs(BP - bp) <= 500000L]) == 0) {
        leads_dt <- rbind(leads_dt, rem[i])
      }
    }
  }
  leads_dt <- leads_dt[order(P)]
  keep <- logical(nrow(leads_dt))
  kept_chr <- integer(0); kept_bp <- integer(0)
  for (i in seq_len(nrow(leads_dt))) {
    ch <- leads_dt$CHR[i]; bp <- leads_dt$BP[i]
    if (!any(kept_chr == ch & abs(kept_bp - bp) <= 500000L)) {
      keep[i] <- TRUE
      kept_chr <- c(kept_chr, ch)
      kept_bp  <- c(kept_bp, bp)
    }
  }
  unlink(c(tmp_in, paste0(tmp_out, c(".clumped", ".log", ".nosex"))))
  leads_dt[keep][order(CHR, BP)]
}

cat("[1] Running 1000G EUR LD clumping (r2 < 0.1, +/-500 kb consolidation)...\n")
leads_af   <- clump_trait(dt_af,   "AF_Yuan")
leads_int  <- clump_trait(dt_int,  "Intrinsic_AF")
leads_adip <- clump_trait(dt_adip, "Adiposity_Factor")

cat(sprintf("  Independent GWS loci: AF_Yuan = %d, Intrinsic_AF = %d, Adiposity_Factor = %d\n",
            nrow(leads_af), nrow(leads_int), nrow(leads_adip)))

gc <- fread(GENCODE)
gc[, chrom_num := suppressWarnings(as.integer(chrom))]
gc_pc <- gc[!is.na(chrom_num) & type == "protein_coding"]

annotate_nearest_gene <- function(dt) {
  genes <- character(nrow(dt))
  dists <- integer(nrow(dt))
  for (i in seq_len(nrow(dt))) {
    ch <- dt$CHR[i]; bp <- dt$BP[i]
    sub <- gc_pc[chrom_num == ch]
    d <- ifelse(bp >= sub$start & bp <= sub$stop, 0L,
                pmin(abs(bp - sub$start), abs(bp - sub$stop)))
    j <- which.min(d)
    genes[i] <- sub$gene_name[j]
    dists[i] <- d[j]
  }
  dt[, nearest_gene := genes]
  dt[, dist_bp := dists]
  dt
}

leads_af   <- annotate_nearest_gene(leads_af)
leads_int  <- annotate_nearest_gene(leads_int)
leads_adip <- annotate_nearest_gene(leads_adip)

leads_int[, in_AF_Yuan_locus := sapply(seq_len(.N), function(i) {
  any(leads_af$CHR == CHR[i] & abs(leads_af$BP - BP[i]) <= 500000L)
})]
cat(sprintf("  Intrinsic_AF loci NOT in AF_Yuan GWS loci (potentially masked): %d\n",
            sum(!leads_int$in_AF_Yuan_locus)))
if (sum(!leads_int$in_AF_Yuan_locus) > 0) {
  print(leads_int[in_AF_Yuan_locus == FALSE, .(SNP, CHR, BP, nearest_gene, Z, P)])
}

key_genes <- c("FTO", "PITX2", "ZFHX3", "KCNN3", "TBX5", "PPARG", "PRRX1", "CAV1", "TTN", "SYNE2")
extra_snps <- character(0)
for (kg in c("FTO", "PPARG")) {
  if (!any(leads_af$nearest_gene == kg)) {
    cand <- leads_adip[nearest_gene == kg]
    if (nrow(cand) > 0) extra_snps <- c(extra_snps, cand$SNP[which.min(cand$P)])
  }
}
med_snps <- unique(c(leads_af$SNP, leads_int[in_AF_Yuan_locus == FALSE]$SNP, extra_snps))
cat(sprintf("[2] Running OFFICIAL GenomicSEM::userGWAS variant-level mediation on %d lead SNPs...\n", length(med_snps)))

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
ldsc7 <- sub_cov(ldsc8, 1:7)

model_base7 <- "Adiposity =~ NA*BMI + WHR + BFpct + VAT + ASAT + GFAT\nAdiposity ~~ 1*Adiposity\nAF_Yuan ~ Adiposity"
fit7 <- usermodel(ldsc7, estimation = "DWLS", model = model_base7, CFIcalc = FALSE, std.lv = TRUE)
res7 <- fit7$results
gamma7    <- res7$Unstand_Est[res7$lhs == "AF_Yuan" & res7$op == "~" & res7$rhs == "Adiposity"]
gamma7_se <- as.numeric(res7$Unstand_SE[res7$lhs == "AF_Yuan" & res7$op == "~" & res7$rhs == "Adiposity"])

SS7_med <- SS7[SS7$SNP %in% med_snps, ]
model_med <- "Adiposity =~ NA*BMI + WHR + BFpct + VAT + ASAT + GFAT\nAdiposity ~~ 1*Adiposity\nAF_Yuan ~ Adiposity\nIntrinsic_AF =~ 1*AF_Yuan\nAF_Yuan ~~ 0*AF_Yuan\nAdiposity ~ SNP\nIntrinsic_AF ~ SNP\nAdiposity ~~ 0*Intrinsic_AF"
ug_med <- userGWAS(covstruc = ldsc7, SNPs = SS7_med, estimation = "DWLS", model = model_med,
                   sub = c("Adiposity~SNP", "Intrinsic_AF~SNP"),
                   cores = 6, parallel = TRUE, fix_measurement = TRUE, Q_SNP = FALSE)

dt_a <- as.data.table(ug_med[[1]])[, .(SNP, CHR, BP, A1, A2, MAF, beta_adip = est, se_adip = SE, z_adip = Z_Estimate, p_adip = Pval_Estimate)]
dt_c <- as.data.table(ug_med[[2]])[, .(SNP, beta_direct = est, se_direct = SE, z_direct = Z_Estimate, p_direct = Pval_Estimate)]
# gamma7 and gamma7_se come from the 7-trait base structural model

med_tab <- merge(dt_a, dt_c, by = "SNP")
med_tab[, gamma := gamma7]; med_tab[, se_gamma := gamma7_se]
med_tab <- merge(med_tab, dt_af[, .(SNP, beta_total = BETA, se_total = SE, z_total = Z, p_total = P)], by = "SNP")
med_tab <- merge(med_tab, dt_adip[, .(SNP, Q_SNP, Q_SNP_P)], by = "SNP")
med_tab <- annotate_nearest_gene(med_tab)

med_tab[, beta_indirect := beta_adip * gamma7]
med_tab[, se_indirect   := sqrt((gamma7 * se_adip)^2 + (beta_adip * gamma7_se)^2)]
med_tab[, z_indirect    := beta_indirect / se_indirect]
med_tab[, p_indirect    := 2 * pnorm(-abs(z_indirect))]
med_tab[, prop_mediated := beta_indirect / beta_total]
max_arith_err <- max(abs((med_tab$beta_direct + med_tab$beta_indirect) - med_tab$beta_total), na.rm=TRUE)
cat(sprintf("  HARD GATE CHECK: max |beta_direct + beta_indirect - beta_total| = %.2e\n", max_arith_err))
stopifnot(max_arith_err < 1e-3)
med_tab[, opposite_dir  := sign(beta_direct) != sign(beta_indirect)]
med_tab[, is_AF_Yuan_lead := SNP %in% leads_af$SNP]
med_tab[, is_masked_Intrinsic_lead := SNP %in% leads_int[in_AF_Yuan_locus == FALSE]$SNP]

fg_m <- merge(med_tab[, .(SNP, A1, A2)], dt_fg[, .(SNP, fg_A1 = A1, fg_A2 = A2, fg_BETA = BETA, fg_SE = SE, fg_P = P)],
              by = "SNP", all.x = TRUE)
fg_m[, flip := ifelse(A1 == fg_A1 & A2 == fg_A2, 1, ifelse(A1 == fg_A2 & A2 == fg_A1, -1, NA_real_))]
fg_m[, fg_beta_aligned := fg_BETA * flip]
fg_m[, fg_se := fg_SE]
fg_m[, fg_p := fg_P]
med_tab <- merge(med_tab, fg_m[, .(SNP, fg_beta_aligned, fg_se, fg_p)], by = "SNP", all.x = TRUE)
med_tab[, fg_same_sign_total := sign(fg_beta_aligned) == sign(beta_total)]
med_tab[, fg_same_sign_direct := sign(fg_beta_aligned) == sign(beta_direct)]

n_af_loci <- nrow(leads_af)
alpha_bonf <- 0.05 / n_af_loci

med_tab[, category := fcase(
  p_indirect < alpha_bonf & p_direct < alpha_bonf & opposite_dir == TRUE,  "Discordant_Antagonistic",
  p_indirect < alpha_bonf & p_direct < alpha_bonf & opposite_dir == FALSE, "Dual_Concordant_Pleiotropic",
  p_indirect < alpha_bonf & p_direct >= alpha_bonf,                        "Adiposity_Mediated",
  p_direct < alpha_bonf   & p_indirect >= 0.05,                            "Purely_Intrinsic_Atrial",
  p_direct < alpha_bonf   & p_indirect < 0.05 & p_indirect >= alpha_bonf,  "Intrinsic_with_Nominal_Adiposity",
  default = "Other_Attenuated"
)]

af_med <- med_tab[is_AF_Yuan_lead == TRUE][order(p_total)]
cat(sprintf("\n=== CLASSIFICATION OF %d INDEPENDENT AF_Yuan LEAD LOCI (Bonferroni P < %.2e) ===\n",
            nrow(af_med), alpha_bonf))
print(af_med[, .N, by = category][order(-N)])

cat("\n=== ADIPOSITY-MEDIATED AF LOCI ===\n")
print(af_med[category == "Adiposity_Mediated",
             .(SNP, CHR, BP, nearest_gene, p_total, beta_total, beta_direct, p_direct, beta_indirect, p_indirect, prop_mediated, Q_SNP_P, fg_p)][order(p_indirect)])

cat("\n=== DUAL / CONCORDANT PLEIOTROPIC AF LOCI ===\n")
print(af_med[category == "Dual_Concordant_Pleiotropic",
             .(SNP, CHR, BP, nearest_gene, p_total, beta_direct, p_direct, beta_indirect, p_indirect, prop_mediated, fg_p)][order(p_indirect)])

cat("\n=== DISCORDANT / ANTAGONISTIC AF LOCI (Bonferroni) ===\n")
print(af_med[category == "Discordant_Antagonistic",
             .(SNP, CHR, BP, nearest_gene, p_total, beta_direct, p_direct, beta_indirect, p_indirect, prop_mediated, fg_p)][order(p_indirect)])

cat("\n=== MASKED INTRINSIC_AF LOCI (GWS in Intrinsic_AF, NOT GWS in AF_Yuan) ===\n")
print(med_tab[is_masked_Intrinsic_lead == TRUE,
              .(SNP, CHR, BP, nearest_gene, p_total, beta_direct, p_direct, beta_indirect, p_indirect, opposite_dir, fg_p)][order(p_direct)])

cat("\n=== KEY SENTINEL LOCI ===\n")
print(med_tab[nearest_gene %in% key_genes,
              .(SNP, CHR, BP, nearest_gene, category, p_total, beta_direct, p_direct, beta_indirect, p_indirect, prop_mediated, fg_p)][order(nearest_gene)])

rep_stats <- function(leads_dt, label) {
  m <- merge(leads_dt[, .(SNP, A1, A2, BETA, P)], dt_fg[, .(SNP, fg_A1 = A1, fg_A2 = A2, fg_BETA = BETA, fg_P = P)], by = "SNP")
  m[, flip := ifelse(A1 == fg_A1 & A2 == fg_A2, 1, ifelse(A1 == fg_A2 & A2 == fg_A1, -1, NA_real_))]
  m <- m[!is.na(flip)]
  m[, fg_beta := fg_BETA * flip]
  n_avail <- nrow(m)
  n_sign  <- sum(sign(m$BETA) == sign(m$fg_beta))
  n_p05   <- sum(sign(m$BETA) == sign(m$fg_beta) & m$fg_P < 0.05)
  n_bonf  <- sum(sign(m$BETA) == sign(m$fg_beta) & m$fg_P < (0.05 / n_avail))
  data.frame(
    locus_set = label,
    n_leads = nrow(leads_dt),
    n_in_finngen = n_avail,
    n_same_sign = n_sign,
    pct_same_sign = round(100 * n_sign / n_avail, 2),
    n_rep_p05 = n_p05,
    pct_rep_p05 = round(100 * n_p05 / n_avail, 2),
    n_rep_bonf = n_bonf,
    pct_rep_bonf = round(100 * n_bonf / n_avail, 2)
  )
}

rep_summary <- rbind(
  rep_stats(leads_af,   "AF_Yuan_leads"),
  rep_stats(leads_int,  "Intrinsic_AF_leads"),
  rep_stats(leads_adip, "Adiposity_Factor_leads")
)
cat("\n=== FINNGEN R13 INDEPENDENT REPLICATION SUMMARY ===\n")
print(rep_summary)

fwrite(leads_af,   file.path(RES, "phase2_leads_AF_Yuan.csv"))
fwrite(leads_int,  file.path(RES, "phase2_leads_Intrinsic_AF.csv"))
fwrite(leads_adip, file.path(RES, "phase2_leads_Adiposity_Factor.csv"))
fwrite(med_tab[order(p_total)], file.path(RES, "phase2_variant_mediation_all.csv"))
fwrite(af_med,     file.path(RES, "phase2_variant_mediation_AF_Yuan_leads.csv"))
fwrite(rep_summary, file.path(RES, "phase2_finngen_replication_summary.csv"))

cat(sprintf("\nStep 2.2 COMPLETED in %.1fs\n", (proc.time() - t0)[3]))

stopifnot(exists("af_med"), nrow(af_med) == 427L)

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
