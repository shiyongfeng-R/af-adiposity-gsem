#!/usr/bin/env Rscript
# Phase 2.3 (Major Revision): Left Atrial Appendage (LAA) cis-eQTL Colocalisation (coloc.abf)
#            STRICT MIN_SNPS <- 20L enforced across BOTH 500 kb and 100 kb windows!
#            Primary EUR: CTSN (n=62); Cross-ancestry LAA eQTL cohort: Harbin (n=65)
#            Side-by-side benchmark: Adiposity_independent_AF vs raw unadjusted AF_Yuan vs Adiposity_AF

.libPaths(c("/workspace/af_adiposity_gsem/rlib", "/workspace/incretin_af_mr/Rlib", .libPaths()))
suppressMessages({
  library(data.table)
  library(coloc)
  library(jsonlite)
})
setDTthreads(6)

MIN_SNPS <- 20L
BASE     <- "/workspace/af_adiposity_gsem"
RES      <- file.path(BASE, "results")
GENCODE  <- "/workspace/laa_cross_ancestry_atlas/data/gencode_map_v38.tsv"
CTSN_RDS   <- "/workspace/lettre_laa_eqtl/raw/cis_eqtls_CTSN_raw.rds"
HARBIN_RDS <- "/workspace/lettre_laa_eqtl/raw/cis_eqtls_Harbin_raw.rds"

t0 <- proc.time()
cat(sprintf("[1] Loading GWAS summary stats, lead loci, and GENCODE map (STRICT MIN_SNPS = %d)...\n", MIN_SNPS))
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

gc <- fread(GENCODE)
gc[, ensg_base := sub("\\..*$", "", gencode_id)]
gene_map <- unique(gc[, .(ensg_base, gene_name, type)], by = "ensg_base")

run_coloc_cohort <- function(eqtl_rds, cohort_name, n_eqtl) {
  cat(sprintf("\n[2-%s] Loading %s LAA cis-eQTLs (n=%d)...\n", cohort_name, cohort_name, n_eqtl))
  eq <- as.data.table(readRDS(eqtl_rds))
  eq[, ensg_base := sub("\\..*$", "", gene)]
  eq[, se_eqtl := abs(beta / statistic)]
  eq <- eq[is.finite(se_eqtl) & se_eqtl > 0 & is.finite(beta)]
  eq[, CHR := as.integer(sub("^chr([0-9]+)_.*$", "\\1", chr_pos))]
  eq[, BP  := as.integer(sub("^chr[0-9]+_([0-9]+)$", "\\1", chr_pos))]
  eq <- eq[!is.na(CHR) & !is.na(BP)]
  setkey(eq, chr_pos)

  common_pos <- intersect(unique(eq$chr_pos), dt_int$chr_pos)
  cat(sprintf("  %s unique eQTL SNPs: %d; overlapping HM3 GWAS panel: %d\n",
              cohort_name, uniqueN(eq$chr_pos), length(common_pos)))
  eq_ov <- eq[chr_pos %in% common_pos]

  coloc_for_trait <- function(gwas_dt, leads_dt, trait_label, win_kb = 500L) {
    g_sub <- gwas_dt[chr_pos %in% common_pos]
    m_all <- merge(eq_ov[, .(chr_pos, CHR, BP, gene, ensg_base, eq_A1 = A1, eq_A2 = A2, eq_beta = beta, eq_se = se_eqtl, eq_p = pvalue, eq_fdr = FDR, eq_maf = MAF)],
                   g_sub[, .(chr_pos, SNP, gw_A1 = A1, gw_A2 = A2, gw_beta = BETA, gw_se = SE, gw_p = P, gw_maf = MAF, gw_N = N)],
                   by = "chr_pos", allow.cartesian = TRUE)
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
      g_stats <- sub[, .(n_snps = .N, min_eq_p = min(eq_p), min_gw_p = min(gw_p)), by = gene]
      g_cand <- g_stats[n_snps >= MIN_SNPS & min_eq_p < 0.01 & min_gw_p < 1e-5]
      if (nrow(g_cand) == 0) next

      for (g in g_cand$gene) {
        sg <- sub[gene == g]
        sg <- sg[!duplicated(SNP)]
        if (nrow(sg) < MIN_SNPS) next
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

  r_int  <- coloc_for_trait(dt_int,  leads_int,  "Adiposity_independent_AF", 500L)
  r_adAF <- coloc_for_trait(dt_adAF, leads_adip, "Adiposity_AF",             500L)
  r_af   <- coloc_for_trait(dt_af,   leads_af,   "AF_Yuan",                  500L)
  all_500 <- rbindlist(list(r_int, r_adAF, r_af), fill = TRUE)

  if (nrow(all_500[PP.H4 >= 0.50]) > 0) {
    r_int_100  <- coloc_for_trait(dt_int,  leads_int[SNP %in% all_500[trait == "Adiposity_independent_AF" & PP.H4 >= 0.50]$lead_snp], "Adiposity_independent_AF", 100L)
    r_adAF_100 <- coloc_for_trait(dt_adAF, leads_adip[SNP %in% all_500[trait == "Adiposity_AF" & PP.H4 >= 0.50]$lead_snp],            "Adiposity_AF",             100L)
    r_af_100   <- coloc_for_trait(dt_af,   leads_af[SNP %in% all_500[trait == "AF_Yuan" & PP.H4 >= 0.50]$lead_snp],                   "AF_Yuan",                  100L)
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

if (nrow(w100) > 0) {
  w100_key <- w100[, .(cohort, trait, lead_snp, gene_id, n_snps_100kb = n_snps, PP.H4_100kb = PP.H4)]
  w500 <- merge(w500, w100_key, by = c("cohort", "trait", "lead_snp", "gene_id"), all.x = TRUE)
}

# Verify strict >= 20 SNPs everywhere
stopifnot(all(w500$n_snps >= MIN_SNPS))
if (nrow(w100) > 0) stopifnot(all(w100$n_snps >= MIN_SNPS))

fwrite(w500[order(cohort, trait, -PP.H4)], file.path(RES, "phase2_laa_coloc_all_500kb.csv"))
fwrite(w500[PP.H4 >= 0.50][order(cohort, trait, -PP.H4)], file.path(RES, "phase2_laa_coloc_hits_pph4_050.csv"))

# ---- Side-by-side benchmark: Raw AF_Yuan vs Adiposity_independent_AF (CTSN_EUR & Harbin_EAS) ----
# Recompute residual AF coloc in the exact same +/-500 kb window around raw_lead for any raw-strong
# gene not evaluated in the primary 266-lead residual AF genome-wide significant screen.
build_benchmark <- function(coh, eqtl_rds, n_eqtl) {
  raw_g <- w500[cohort == coh & trait == "AF_Yuan",
                .(raw_max_PPH4 = max(PP.H4), raw_n_snps = n_snps[which.max(PP.H4)], raw_lead = lead_snp[which.max(PP.H4)], type = type[1]),
                by = .(ensg_base, gene_name)]
  sub_g <- w500[cohort == coh & trait == "Adiposity_independent_AF",
                .(sub_max_PPH4 = max(PP.H4), sub_n_snps = n_snps[which.max(PP.H4)], sub_lead = lead_snp[which.max(PP.H4)], type = type[1]),
                by = .(ensg_base, gene_name)]
  bm <- merge(raw_g, sub_g, by = c("ensg_base", "gene_name"), all = TRUE, suffixes = c("_raw", "_sub"))
  bm[, gene_type := fifelse(!is.na(type_sub), type_sub, type_raw)]
  bm[, cohort := coh]
  bm[, raw_strong := !is.na(raw_max_PPH4) & raw_max_PPH4 >= 0.80]
  bm[, sub_strong := !is.na(sub_max_PPH4) & sub_max_PPH4 >= 0.80]
  bm <- bm[raw_strong == TRUE | sub_strong == TRUE]
  bm[, same_window_sub_PPH4 := NA_real_]
  bm[, same_window_sub_n_snps := NA_integer_]
  bm[, same_window_min_res_p := NA_real_]
  bm[, eval_note := "Evaluated in primary GWS screens"]

  need_recomp <- which(bm$raw_strong & is.na(bm$sub_max_PPH4))
  if (length(need_recomp) > 0L) {
    eq <- as.data.table(readRDS(eqtl_rds))
    eq[, ensg_base := sub("\\..*$", "", gene)]
    eq <- eq[ensg_base %in% bm$ensg_base[need_recomp]]
    eq[, se_eqtl := abs(beta / statistic)]
    eq <- eq[is.finite(se_eqtl) & se_eqtl > 0 & is.finite(beta)]
    eq[, CHR := as.integer(sub("^chr([0-9]+)_.*$", "\\1", chr_pos))]
    eq[, BP  := as.integer(sub("^chr[0-9]+_([0-9]+)$", "\\1", chr_pos))]
    eq <- eq[!is.na(CHR) & !is.na(BP)]
    for (idx in need_recomp) {
      ld <- leads_af[SNP == bm$raw_lead[idx]]
      if (nrow(ld) == 0L) {
        bm[idx, eval_note := "Not evaluated in primary residual GWS screen (lead not found)"]
        next
      }
      ch <- ld$CHR[1]; bp <- ld$BP[1]
      e_sub <- eq[ensg_base == bm$ensg_base[idx] & CHR == ch & BP >= bp - 500000L & BP <= bp + 500000L]
      g_sub <- dt_int[CHR == ch & BP >= bp - 500000L & BP <= bp + 500000L]
      m <- merge(e_sub[, .(chr_pos, eq_A1 = A1, eq_A2 = A2, eq_beta = beta, eq_se = se_eqtl, eq_p = pvalue, eq_maf = MAF)],
                 g_sub[, .(chr_pos, SNP, gw_A1 = A1, gw_A2 = A2, gw_beta = BETA, gw_se = SE, gw_p = P, gw_maf = MAF, gw_N = N)],
                 by = "chr_pos", allow.cartesian = TRUE)
      m[, eq_sign := ifelse(gw_A1 == eq_A2 & gw_A2 == eq_A1, 1,
                     ifelse(gw_A1 == eq_A1 & gw_A2 == eq_A2, -1, NA_real_))]
      m <- unique(m[!is.na(eq_sign)], by = "SNP")
      if (nrow(m) >= MIN_SNPS) {
        maf_v <- pmin(pmax(m$gw_maf, 0.005), 0.495)
        d1 <- list(snp = m$SNP, beta = m$gw_beta, varbeta = m$gw_se^2, MAF = maf_v, N = as.integer(median(m$gw_N)), type = "quant", sdY = 1)
        d2 <- list(snp = m$SNP, beta = m$eq_beta * m$eq_sign, varbeta = m$eq_se^2, MAF = maf_v, N = n_eqtl, type = "quant", sdY = 1)
        sm <- suppressWarnings(suppressMessages(coloc.abf(d1, d2)$summary))
        bm[idx, ":="(
          same_window_sub_PPH4   = as.numeric(sm["PP.H4.abf"]),
          same_window_sub_n_snps = nrow(m),
          same_window_min_res_p  = min(m$gw_p),
          eval_note              = sprintf("Not in primary 266-lead residual GWS screen (min residual P=%.2e); recomputed in same 500 kb raw-AF window", min(m$gw_p))
        )]
      } else {
        bm[idx, ":="(
          same_window_sub_n_snps = nrow(m),
          eval_note              = sprintf("Not evaluated / did not meet >=%d SNP filter in same 500 kb window (n=%d)", MIN_SNPS, nrow(m))
        )]
      }
    }
  }

  bm[, status := fcase(
    raw_strong & sub_strong,
      "Shared_both_strong",
    !raw_strong & sub_strong,
      "Newly_unmasked_in_Adiposity_independent_AF",
    raw_strong & is.na(sub_max_PPH4) & !is.na(same_window_sub_PPH4) & same_window_sub_PPH4 >= 0.80,
      "Not_evaluated_in_GWS_screen_retained_same_window",
    raw_strong & is.na(sub_max_PPH4) & is.na(same_window_sub_PPH4),
      "Not_evaluated_did_not_meet_filter",
    default = "Attenuated_after_adiposity_subtraction"
  )]
  bm[, .(cohort, ensg_base, gene_name, gene_type, status, raw_max_PPH4, raw_n_snps, raw_lead,
         sub_max_PPH4, sub_n_snps, sub_lead, same_window_sub_PPH4, same_window_sub_n_snps,
         same_window_min_res_p, eval_note)][order(status, -fifelse(is.na(sub_max_PPH4), raw_max_PPH4, sub_max_PPH4))]
}

bm_ctsn   <- build_benchmark("CTSN_EUR", CTSN_RDS, 62L)
bm_harbin <- build_benchmark("Harbin_EAS", HARBIN_RDS, 65L)
bm_all    <- rbindlist(list(bm_ctsn, bm_harbin))
fwrite(bm_all, file.path(RES, "step23_laa_coloc_raw_vs_subtracted.tsv"), sep = "\t")

cat("\n=== SUMMARY: STRICT >=20 SNPs LAA cis-eQTL COLOCALISATION ===\n")
sum_tab <- w500[, .(
  n_tested = .N,
  n_pph4_ge80 = sum(PP.H4 >= 0.80),
  n_pph4_50_80 = sum(PP.H4 >= 0.50 & PP.H4 < 0.80),
  n_genes_ge80 = uniqueN(gene_name[PP.H4 >= 0.80]),
  n_pc_genes_ge80 = uniqueN(gene_name[PP.H4 >= 0.80 & type == "protein_coding"]),
  min_n_snps = min(n_snps)
), by = .(cohort, trait)]
print(sum_tab)

cat("\n=== CTSN_EUR RAW AF_Yuan vs ADIPOSITY-INDEPENDENT AF BENCHMARK ===\n")
print(bm_ctsn[, .N, by = status])
cat("Newly unmasked in CTSN_EUR:\n"); print(bm_ctsn[status == "Newly_unmasked_in_Adiposity_independent_AF"])
cat("Attenuated in CTSN_EUR:\n");     print(bm_ctsn[status == "Attenuated_after_adiposity_subtraction"])

ctsn_sub_genes <- unique(w500[cohort == "CTSN_EUR" & trait == "Adiposity_independent_AF" & PP.H4 >= 0.80]$gene_name)
harb_sub_genes <- unique(w500[cohort == "Harbin_EAS" & trait == "Adiposity_independent_AF" & PP.H4 >= 0.80]$gene_name)
xanc_genes     <- sort(intersect(ctsn_sub_genes, harb_sub_genes))
cat("\n=== CROSS-ANCESTRY LAA eQTL SUPPORTED GENES (CTSN_EUR ∩ Harbin_EAS, >=20 SNPs in BOTH; EUR AF GWAS) ===\n")
print(xanc_genes)
print(w500[trait == "Adiposity_independent_AF" & PP.H4 >= 0.80 & gene_name %in% xanc_genes,
           .(cohort, gene_name, n_snps, PP.H4 = round(PP.H4, 4), PP.H4_100kb = round(PP.H4_100kb, 4))][order(gene_name, cohort)])

bm_json <- list(
  min_snps_enforced = MIN_SNPS,
  summary_table = sum_tab,
  ctsn_benchmark_counts = as.list(setNames(bm_ctsn[, .N, by = status]$N, bm_ctsn[, .N, by = status]$status)),
  ctsn_newly_unmasked = bm_ctsn[status == "Newly_unmasked_in_Adiposity_independent_AF"],
  ctsn_attenuated = bm_ctsn[status == "Attenuated_after_adiposity_subtraction"],
  ctsn_same_window_recomputed = bm_ctsn[status == "Not_evaluated_in_GWS_screen_retained_same_window"],
  harbin_benchmark_counts = as.list(setNames(bm_harbin[, .N, by = status]$N, bm_harbin[, .N, by = status]$status)),
  harbin_same_window_recomputed = bm_harbin[status == "Not_evaluated_in_GWS_screen_retained_same_window"],
  cross_ancestry_laa_eqtl_supported_genes = xanc_genes,
  cross_ancestry_laa_eqtl_replicated_genes = xanc_genes
)
write_json(bm_json, file.path(RES, "step23_laa_coloc_benchmark.json"), pretty = TRUE, auto_unbox = TRUE, digits = 6, na = "null")

cat(sprintf("\nStep 2.3 COMPLETED in %.1fs\n", (proc.time() - t0)[3]))

stopifnot(exists("w500"), nrow(w500) > 0L, all(w500$n_snps >= MIN_SNPS))

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
