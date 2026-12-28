#!/usr/bin/env Rscript
# Phase 2.3: Left Atrial Appendage (LAA) cis-eQTL Colocalisation (coloc.abf)
#            Primary EUR: CTSN (n=62); East Asian Sensitivity: Harbin (n=65)
#            Separate colocalisation for Intrinsic_AF, Adiposity_AF, and total AF_Yuan

.libPaths(c("/workspace/af_adiposity_gsem/rlib", "/workspace/incretin_af_mr/Rlib", .libPaths()))
suppressMessages({
  library(data.table)
  library(coloc)
  library(jsonlite)
})
setDTthreads(6)

BASE    <- "/workspace/af_adiposity_gsem"
RES     <- file.path(BASE, "results")
GENCODE <- "/workspace/laa_cross_ancestry_atlas/data/gencode_map_v38.tsv"
CTSN_RDS   <- "/workspace/lettre_laa_eqtl/raw/cis_eqtls_CTSN_raw.rds"
HARBIN_RDS <- "/workspace/lettre_laa_eqtl/raw/cis_eqtls_Harbin_raw.rds"

t0 <- proc.time()
cat("[1] Loading GWAS-by-subtraction summary stats, lead loci, and GENCODE map...\n")
SS7     <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
dt_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
dt_adAF <- fread(file.path(RES, "gwas_Adiposity_AF_hm3.tsv.gz"))
dt_af   <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = SS7$beta.AF_Yuan, SE = SS7$se.AF_Yuan,
  Z = SS7$beta.AF_Yuan / SS7$se.AF_Yuan,
  P = 2 * pnorm(-abs(SS7$beta.AF_Yuan / SS7$se.AF_Yuan)), N = 667545L
)

dt_int[,  chr_pos := paste0("chr", CHR, "_", BP)]
dt_adAF[, chr_pos := paste0("chr", CHR, "_", BP)]
dt_af[,   chr_pos := paste0("chr", CHR, "_", BP)]

leads_af   <- fread(file.path(RES, "phase2_leads_AF_Yuan.csv"))
leads_int  <- fread(file.path(RES, "phase2_leads_Intrinsic_AF.csv"))
leads_adip <- fread(file.path(RES, "phase2_leads_Adiposity_Factor.csv"))
med_af     <- fread(file.path(RES, "phase2_variant_mediation_AF_Yuan_leads.csv"))

gc <- fread(GENCODE)
gc[, ensg_base := sub("\\..*$", "", gencode_id)]
gene_map <- unique(gc[, .(ensg_base, gene_name, type)], by = "ensg_base")

run_coloc_cohort <- function(eqtl_rds, cohort_name, n_eqtl) {
  cat(sprintf("\n[2-%s] Loading %s LAA cis-eQTLs (n=%d)...\n", cohort_name, cohort_name, n_eqtl))
  eq <- as.data.table(readRDS(eqtl_rds))
  eq[, ensg_base := sub("\\..*$", "", gene)]
  eq[, se_eqtl := abs(beta / statistic)]
  eq <- eq[is.finite(se_eqtl) & se_eqtl > 0 & is.finite(beta)]
  # Parse CHR and BP from chr_pos
  eq[, CHR := as.integer(sub("^chr([0-9]+)_.*$", "\\1", chr_pos))]
  eq[, BP  := as.integer(sub("^chr[0-9]+_([0-9]+)$", "\\1", chr_pos))]
  eq <- eq[!is.na(CHR) & !is.na(BP)]
  setkey(eq, chr_pos)

  # Intersect eQTL SNPs with our HM3 GRCh38 GWAS panel
  common_pos <- intersect(unique(eq$chr_pos), dt_int$chr_pos)
  cat(sprintf("  %s unique eQTL SNPs: %d; overlapping HM3 GWAS panel: %d\n",
              cohort_name, uniqueN(eq$chr_pos), length(common_pos)))
  eq_ov <- eq[chr_pos %in% common_pos]

  # Helper to run coloc.abf for one GWAS trait across its lead loci
  coloc_for_trait <- function(gwas_dt, leads_dt, trait_label, win_kb = 500L) {
    g_sub <- gwas_dt[chr_pos %in% common_pos]
    # Merge g_sub and eq_ov on chr_pos once, check allele compatibility
    m_all <- merge(eq_ov[, .(chr_pos, CHR, BP, gene, ensg_base, eq_A1 = A1, eq_A2 = A2, eq_beta = beta, eq_se = se_eqtl, eq_p = pvalue, eq_fdr = FDR, eq_maf = MAF)],
                   g_sub[, .(chr_pos, SNP, gw_A1 = A1, gw_A2 = A2, gw_beta = BETA, gw_se = SE, gw_p = P, gw_maf = MAF, gw_N = N)],
                   by = "chr_pos", allow.cartesian = TRUE)
    # Keep allele-compatible SNPs; recall MatrixEQTL beta is for eq_A2!
    m_all[, eq_sign := ifelse(gw_A1 == eq_A2 & gw_A2 == eq_A1, 1,
                       ifelse(gw_A1 == eq_A1 & gw_A2 == eq_A2, -1, NA_real_))]
    m_all <- m_all[!is.na(eq_sign)]
    m_all[, eq_beta_aligned := eq_beta * eq_sign]
    setkey(m_all, CHR, BP)

    res_list <- list()
    idx_out <- 0L
    win_bp <- win_kb * 1000L

    for (i in seq_len(nrow(leads_dt))) {
      ch <- leads_dt$CHR[i]; lbp <- leads_dt$BP[i]; lsnp <- leads_dt$SNP[i]; lgene <- leads_dt$nearest_gene[i]
      sub <- m_all[CHR == ch & BP >= (lbp - win_bp) & BP <= (lbp + win_bp)]
      if (nrow(sub) == 0) next
      # Pre-filter genes with at least 10 overlapping SNPs and min(eq_p) < 0.01 (or FDR < 0.2)
      g_stats <- sub[, .(n_snps = .N, min_eq_p = min(eq_p), min_gw_p = min(gw_p)), by = gene]
      g_cand <- g_stats[n_snps >= 10 & min_eq_p < 0.01 & min_gw_p < 1e-5]
      if (nrow(g_cand) == 0) next

      for (g in g_cand$gene) {
        sg <- sub[gene == g]
        sg <- sg[!duplicated(SNP)]
        if (nrow(sg) < 10) next
        d1 <- list(snp = sg$SNP, beta = sg$gw_beta, varbeta = sg$gw_se^2, MAF = sg$gw_maf, N = median(sg$gw_N), type = "quant", sdY = 1)
        d2 <- list(snp = sg$SNP, beta = sg$eq_beta_aligned, varbeta = sg$eq_se^2, MAF = sg$eq_maf, N = n_eqtl, type = "quant", sdY = 1)
        col <- suppressWarnings(suppressMessages(tryCatch(coloc.abf(d1, d2), error = function(e) NULL)))
        if (is.null(col)) next
        sm <- col$summary
        top_eq <- sg[which.min(eq_p)]
        top_gw <- sg[which.min(gw_p)]
        idx_out <- idx_out + 1L
        res_list[[idx_out]] <- data.table(
          cohort = cohort_name,
          trait = trait_label,
          window_kb = win_kb,
          lead_snp = lsnp,
          lead_chr = ch,
          lead_bp = lbp,
          locus_nearest_gene = lgene,
          gene_id = g,
          ensg_base = sg$ensg_base[1],
          n_snps = as.integer(sm["nsnps"]),
          PP.H0 = as.numeric(sm["PP.H0.abf"]),
          PP.H1 = as.numeric(sm["PP.H1.abf"]),
          PP.H2 = as.numeric(sm["PP.H2.abf"]),
          PP.H3 = as.numeric(sm["PP.H3.abf"]),
          PP.H4 = as.numeric(sm["PP.H4.abf"]),
          top_gw_snp = top_gw$SNP,
          top_gw_p = top_gw$gw_p,
          top_eq_snp = top_eq$SNP,
          top_eq_p = top_eq$eq_p,
          top_eq_fdr = top_eq$eq_fdr,
          eq_beta_for_gwA1 = top_gw$eq_beta_aligned,
          gw_beta_for_gwA1 = top_gw$gw_beta,
          same_dir_AF_expr = sign(top_gw$gw_beta) == sign(top_gw$eq_beta_aligned)
        )
      }
    }
    if (length(res_list) == 0) return(data.table())
    out <- rbindlist(res_list)
    out <- merge(out, gene_map, by = "ensg_base", all.x = TRUE)
    out[is.na(gene_name), gene_name := gene_id]
    out[order(-PP.H4)]
  }

  r_int  <- coloc_for_trait(dt_int,  leads_int,  "Intrinsic_AF", 500L)
  r_adAF <- coloc_for_trait(dt_adAF, leads_adip, "Adiposity_AF", 500L)
  r_af   <- coloc_for_trait(dt_af,   leads_af,   "AF_Yuan",      500L)
  all_500 <- rbindlist(list(r_int, r_adAF, r_af), fill = TRUE)

  # +/-100 kb sensitivity window for all pairs with PP.H4 >= 0.50 in +/-500 kb
  sens_list <- list()
  if (nrow(all_500[PP.H4 >= 0.50]) > 0) {
    r_int_100  <- coloc_for_trait(dt_int,  leads_int[SNP %in% all_500[trait=="Intrinsic_AF" & PP.H4 >= 0.50]$lead_snp],  "Intrinsic_AF", 100L)
    r_adAF_100 <- coloc_for_trait(dt_adAF, leads_adip[SNP %in% all_500[trait=="Adiposity_AF" & PP.H4 >= 0.50]$lead_snp], "Adiposity_AF", 100L)
    r_af_100   <- coloc_for_trait(dt_af,   leads_af[SNP %in% all_500[trait=="AF_Yuan" & PP.H4 >= 0.50]$lead_snp],        "AF_Yuan",      100L)
    all_100 <- rbindlist(list(r_int_100, r_adAF_100, r_af_100), fill = TRUE)
  } else {
    all_100 <- data.table()
  }
  list(w500 = all_500, w100 = all_100)
}

res_ctsn   <- run_coloc_cohort(CTSN_RDS,   "CTSN_EUR",   62L)
res_harbin <- run_coloc_cohort(HARBIN_RDS, "Harbin_EAS", 65L)

w500 <- rbindlist(list(res_ctsn$w500, res_harbin$w500), fill = TRUE)
w100 <- rbindlist(list(res_ctsn$w100, res_harbin$w100), fill = TRUE)

# Attach +/-100kb PP.H4 to w500 table for clean side-by-side comparison
if (nrow(w100) > 0) {
  w100_key <- w100[, .(cohort, trait, lead_snp, gene_id, n_snps_100kb = n_snps, PP.H4_100kb = PP.H4)]
  w500 <- merge(w500, w100_key, by = c("cohort", "trait", "lead_snp", "gene_id"), all.x = TRUE)
}

fwrite(w500[order(cohort, trait, -PP.H4)], file.path(RES, "phase2_laa_coloc_all_500kb.csv"))
fwrite(w500[PP.H4 >= 0.50][order(cohort, trait, -PP.H4)], file.path(RES, "phase2_laa_coloc_hits_pph4_050.csv"))

cat("\n=== SUMMARY: LAA cis-eQTL COLOCALISATION HITS (PP.H4 >= 0.80 & 0.50-0.80) ===\n")
sum_tab <- w500[, .(
  n_tested = .N,
  n_pph4_ge80 = sum(PP.H4 >= 0.80),
  n_pph4_50_80 = sum(PP.H4 >= 0.50 & PP.H4 < 0.80),
  n_genes_ge80 = uniqueN(gene_name[PP.H4 >= 0.80])
), by = .(cohort, trait)]
print(sum_tab)

cat("\n=== CTSN EUR PRIMARY: Intrinsic_AF LAA eQTL HITS (PP.H4 >= 0.80) ===\n")
print(w500[cohort == "CTSN_EUR" & trait == "Intrinsic_AF" & PP.H4 >= 0.80,
           .(lead_snp, lead_chr, locus_nearest_gene, gene_name, n_snps, PP.H4, PP.H4_100kb, top_eq_p, same_dir_AF_expr)][order(-PP.H4)])

cat("\n=== CTSN EUR PRIMARY: Adiposity_AF LAA eQTL HITS (PP.H4 >= 0.80) ===\n")
print(w500[cohort == "CTSN_EUR" & trait == "Adiposity_AF" & PP.H4 >= 0.80,
           .(lead_snp, lead_chr, locus_nearest_gene, gene_name, n_snps, PP.H4, PP.H4_100kb, top_eq_p, same_dir_AF_expr)][order(-PP.H4)])

cat("\n=== CTSN EUR PRIMARY: AF_Yuan LAA eQTL HITS (PP.H4 >= 0.80) ===\n")
print(w500[cohort == "CTSN_EUR" & trait == "AF_Yuan" & PP.H4 >= 0.80,
           .(lead_snp, lead_chr, locus_nearest_gene, gene_name, n_snps, PP.H4, PP.H4_100kb, top_eq_p, same_dir_AF_expr)][order(-PP.H4)])

cat("\n=== HARBIN EAS SENSITIVITY: ALL HITS (PP.H4 >= 0.80) ===\n")
print(w500[cohort == "Harbin_EAS" & PP.H4 >= 0.80,
           .(trait, lead_snp, lead_chr, locus_nearest_gene, gene_name, n_snps, PP.H4, PP.H4_100kb, top_eq_p, same_dir_AF_expr)][order(trait, -PP.H4)])

cat(sprintf("\nStep 2.3 COMPLETED in %.1fs\n", (proc.time() - t0)[3]))

stopifnot(exists("res_all"), nrow(res_all) > 0L)

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
