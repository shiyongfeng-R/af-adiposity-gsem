#!/usr/bin/env Rscript
# Stage V3.1 Module 3 (True Unified Denominator):
#   - Recomputes coloc.abf directly from cached GTEx v8 7-tissue eQTLs on a SINGLE UNIFIED
#     paired denominator (same LD-independent loci x tissues x genes x exact common SNP set >= 20,
#     stream-agnostic filter min_eq_p < 0.01, NO stream-specific min_gw_p filter!) across all 3 GWAS streams.
#   - Collapses 44 matched loci into 43 LD-independent loci (1000G EUR r2 < 0.1 & +/-500 kb).
#   - Runs locus-clustered bootstrap (10,000 resamples) and paired locus-level permutation test
#     (10,000 permutations) for the Cardiac vs Metabolic/Neural contrast.

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(data.table)
  library(coloc)
  library(jsonlite)
})
setDTthreads(6)
set.seed(20261229L)

BASE    <- "/workspace/af_adiposity_gsem"
RES     <- file.path(BASE, "results")
CACHE   <- file.path(RES, "eqtl_cache")
GENCODE <- "/workspace/laa_cross_ancestry_atlas/data/gencode_map_v38.tsv"
PLINK   <- "/workspace/afdep_mr/gwas/tools_plink1.9/plink"
BFILE   <- "/workspace/afdep_mr/gwas/LDref_1000G_EUR_MAGMA/g1000_eur"
MIN_SNPS <- 20L

cat("[V3.1-3] Loading 3 GWAS streams and collapsing 44 matched loci to LD-independent loci...\n")
SS7     <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
dt_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
dt_adip <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"))
dt_raw  <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = SS7$beta.AF_Yuan, SE = SS7$se.AF_Yuan,
  P = 2 * pnorm(-abs(SS7$beta.AF_Yuan / SS7$se.AF_Yuan)), N = 667545L
)

# Build one unified GWAS table on exact common HM3 SNPs across all 3 streams (aligned to dt_raw A1/A2)
gw <- merge(dt_raw[, .(SNP, CHR, BP, A1, A2, MAF, b_raw = BETA, se_raw = SE, p_raw = P, n_raw = N)],
            dt_int[, .(SNP, iA1 = A1, iA2 = A2, b_res = BETA, se_res = SE, p_res = P, n_res = N)], by = "SNP")
gw <- merge(gw, dt_adip[, .(SNP, aA1 = A1, aA2 = A2, b_adip = BETA, se_adip = SE, p_adip = P, n_adip = N)], by = "SNP")
si <- ifelse(gw$A1 == gw$iA1 & gw$A2 == gw$iA2, 1, ifelse(gw$A1 == gw$iA2 & gw$A2 == gw$iA1, -1, NA_real_))
sa <- ifelse(gw$A1 == gw$aA1 & gw$A2 == gw$aA2, 1, ifelse(gw$A1 == gw$aA2 & gw$A2 == gw$aA1, -1, NA_real_))
gw <- gw[!is.na(si) & !is.na(sa)]
gw[, ":="(b_res = b_res * si[!is.na(si) & !is.na(sa)], b_adip = b_adip * sa[!is.na(si) & !is.na(sa)])]
gw[, chr_pos := paste0("chr", CHR, "_", BP)]
gw <- unique(gw, by = "chr_pos")

gc <- fread(GENCODE)
gc[, ensg_base := sub("\\..*$", "", gencode_id)]
gene_map <- unique(gc[, .(ensg_base, gene_name, type)], by = "ensg_base")

loci_dt <- as.data.table(fromJSON(file.path(CACHE, "matched_loci_list.json")))
tmp_snps <- file.path(RES, "_tmp_v31_loci44.snps")
tmp_out  <- file.path(RES, "_tmp_v31_loci44_ld")
writeLines(unique(loci_dt$SNP), tmp_snps)
rc <- system(sprintf("%s --bfile %s --extract %s --r2 inter-chr --ld-window-r2 0.1 --out %s --threads 6 > /dev/null 2>&1",
                     PLINK, BFILE, tmp_snps, tmp_out))
stopifnot(rc == 0L)
ld_pairs <- if (file.exists(paste0(tmp_out, ".ld"))) fread(paste0(tmp_out, ".ld")) else data.table()
unlink(c(tmp_snps, paste0(tmp_out, c(".ld", ".log", ".nosex"))))

n_loc <- nrow(loci_dt)
parent <- seq_len(n_loc)
find_p <- function(x) { while (parent[x] != x) x <- parent[x]; x }
union_p <- function(a, b) { pa <- find_p(a); pb <- find_p(b); if (pa != pb) parent[pb] <<- pa }
for (i in seq_len(n_loc - 1L)) {
  for (j in (i + 1L):n_loc) {
    if (loci_dt$CHR[i] == loci_dt$CHR[j] && abs(loci_dt$BP[i] - loci_dt$BP[j]) <= 500000L) union_p(i, j)
  }
}
if (nrow(ld_pairs) > 0) {
  for (k in seq_len(nrow(ld_pairs))) {
    i <- which(loci_dt$SNP == ld_pairs$SNP_A[k])
    j <- which(loci_dt$SNP == ld_pairs$SNP_B[k])
    if (length(i) == 1L && length(j) == 1L && ld_pairs$R2[k] >= 0.1) union_p(i, j)
  }
}
loci_dt[, ld_cluster_id := sapply(seq_len(n_loc), find_p)]
uniq_cl <- sort(unique(loci_dt$ld_cluster_id))
loci_dt[, ld_locus_id := paste0("LD_", match(ld_cluster_id, uniq_cl))]
n_indep_loci <- length(uniq_cl)
cat(sprintf("  %d matched loci -> %d LD-independent loci.\n", n_loc, n_indep_loci))

tissues_meta <- list(
  Heart_Atrial_Appendage   = list(qtd = "QTD000251", n = 372L, domain = "Cardiac"),
  Heart_Left_Ventricle     = list(qtd = "QTD000256", n = 382L, domain = "Cardiac"),
  Adipose_Subcutaneous     = list(qtd = "QTD000116", n = 581L, domain = "Metabolic_Neural"),
  Adipose_Visceral_Omentum = list(qtd = "QTD000121", n = 469L, domain = "Metabolic_Neural"),
  Brain_Hypothalamus       = list(qtd = "QTD000186", n = 170L, domain = "Metabolic_Neural"),
  Muscle_Skeletal          = list(qtd = "QTD000281", n = 702L, domain = "Other_Somatic"),
  Artery_Aorta             = list(qtd = "QTD000131", n = 387L, domain = "Other_Somatic")
)

all_rows <- list()
ri <- 0L
n_raw_med  <- 667545L
n_res_med  <- as.integer(median(gw$n_res, na.rm = TRUE))
n_adip_med <- as.integer(median(gw$n_adip, na.rm = TRUE))

for (tname in names(tissues_meta)) {
  tinfo <- tissues_meta[[tname]]
  eq <- fread(file.path(CACHE, paste0("gtex_", tname, ".tsv.gz")))
  eq[, ensg_base := sub("\\..*$", "", gene_id)]
  eq[, chr_pos := paste0("chr", CHR, "_", BP)]
  eq <- eq[is.finite(beta) & is.finite(se) & se > 0 & is.finite(pvalue)]
  eq <- merge(eq, loci_dt[, .(locus_snp = SNP, ld_locus_id)], by = "locus_snp")

  # Join once with unified 3-stream GWAS table on chr_pos
  m <- merge(eq[, .(ld_locus_id, ensg_base, chr_pos, ref, alt, eq_beta = beta, eq_se = se, eq_p = pvalue)],
             gw[chr_pos %in% unique(eq$chr_pos), .(chr_pos, SNP, A1, A2, MAF, b_raw, se_raw, p_raw, b_res, se_res, p_res, b_adip, se_adip, p_adip)],
             by = "chr_pos", allow.cartesian = TRUE)
  m[, eq_sgn := ifelse(A1 == alt & A2 == ref, 1, ifelse(A1 == ref & A2 == alt, -1, NA_real_))]
  m <- m[!is.na(eq_sgn)]
  m[, eq_beta_al := eq_beta * eq_sgn]

  # Deduplicate SNPs within each (ld_locus_id, ensg_base)
  m <- unique(m, by = c("ld_locus_id", "ensg_base", "SNP"))

  # Stream-agnostic candidate filter: >= 20 common SNPs and min_eq_p < 0.01 (NO stream-specific GWAS P filter!)
  cands <- m[, .(n_snps = .N, min_eq_p = min(eq_p)), by = .(ld_locus_id, ensg_base)]
  cands <- cands[n_snps >= MIN_SNPS & min_eq_p < 0.01]
  cat(sprintf("  [%s] %d unified (LD-locus x gene) pairs across %d LD-loci...\n",
              tname, nrow(cands), uniqueN(cands$ld_locus_id)))

  setkey(m, ld_locus_id, ensg_base)
  for (k in seq_len(nrow(cands))) {
    li <- cands$ld_locus_id[k]; eg <- cands$ensg_base[k]
    sg <- m[.(li, eg)]
    maf_v <- pmin(pmax(sg$MAF, 0.005), 0.495)
    d_eq <- list(snp = sg$SNP, beta = sg$eq_beta_al, varbeta = sg$eq_se^2, MAF = maf_v, N = tinfo$n, type = "quant", sdY = 1)

    d_raw  <- list(snp = sg$SNP, beta = sg$b_raw,  varbeta = sg$se_raw^2,  MAF = maf_v, N = n_raw_med,  type = "quant", sdY = 1)
    d_adip <- list(snp = sg$SNP, beta = sg$b_adip, varbeta = sg$se_adip^2, MAF = maf_v, N = n_adip_med, type = "quant", sdY = 1)
    d_res  <- list(snp = sg$SNP, beta = sg$b_res,  varbeta = sg$se_res^2,  MAF = maf_v, N = n_res_med,  type = "quant", sdY = 1)

    cr <- suppressWarnings(suppressMessages(coloc.abf(d_raw,  d_eq)$summary))
    ca <- suppressWarnings(suppressMessages(coloc.abf(d_adip, d_eq)$summary))
    cs <- suppressWarnings(suppressMessages(coloc.abf(d_res,  d_eq)$summary))

    ri <- ri + 1L
    all_rows[[ri]] <- data.table(
      ld_locus_id = li, tissue = tname, domain = tinfo$domain, tissue_n = tinfo$n,
      ensg_base = eg, n_snps = nrow(sg), min_eq_p = cands$min_eq_p[k],
      PP.H4_Raw = unname(cr["PP.H4.abf"]), PP.H3_Raw = unname(cr["PP.H3.abf"]), min_p_Raw = min(sg$p_raw),
      PP.H4_Adip = unname(ca["PP.H4.abf"]), PP.H3_Adip = unname(ca["PP.H3.abf"]), min_p_Adip = min(sg$p_adip),
      PP.H4_Res = unname(cs["PP.H4.abf"]), PP.H3_Res = unname(cs["PP.H3.abf"]), min_p_Res = min(sg$p_res)
    )
  }
}

dt_wide <- rbindlist(all_rows)
dt_wide <- merge(dt_wide, gene_map, by = "ensg_base", all.x = TRUE)
dt_wide[is.na(gene_name), gene_name := ensg_base]
fwrite(dt_wide, file.path(RES, "v31_cross_tissue_coloc_unified.tsv"), sep = "\t")

# Locus-clustered bootstrap (10,000) & paired locus-level permutation test (10,000)
run_locus_tests <- function(thr, B = 10000L) {
  sub <- dt_wide[domain %in% c("Cardiac", "Metabolic_Neural")]
  lids <- sort(unique(sub$ld_locus_id))
  L <- length(lids)

  streams <- c("Raw", "Adip", "Res")
  C_hit <- matrix(0, nrow = L, ncol = 3, dimnames = list(lids, streams))
  M_hit <- matrix(0, nrow = L, ncol = 3, dimnames = list(lids, streams))
  C_cnt <- matrix(0, nrow = L, ncol = 3, dimnames = list(lids, streams))
  M_cnt <- matrix(0, nrow = L, ncol = 3, dimnames = list(lids, streams))

  for (i in seq_len(L)) {
    li <- lids[i]
    sc <- sub[ld_locus_id == li & domain == "Cardiac"]
    sm <- sub[ld_locus_id == li & domain == "Metabolic_Neural"]
    for (s in streams) {
      col_h4 <- paste0("PP.H4_", s)
      C_cnt[i, s] <- sum(sc[[col_h4]] >= thr)
      M_cnt[i, s] <- sum(sm[[col_h4]] >= thr)
      C_hit[i, s] <- as.numeric(C_cnt[i, s] > 0)
      M_hit[i, s] <- as.numeric(M_cnt[i, s] > 0)
    }
  }

  stream_sum <- lapply(streams, function(s) {
    c_n <- sum(C_hit[, s]); m_n <- sum(M_hit[, s])
    list(
      n_ld_loci_tested = L,
      n_loci_cardiac_hit = c_n,
      n_loci_metabolic_neural_hit = m_n,
      cardiac_locus_rate = c_n / L,
      metabolic_neural_locus_rate = m_n / L,
      cardiac_share_of_domain_hits = if ((c_n + m_n) > 0) c_n / (c_n + m_n) else NA_real_,
      n_gene_tissue_cardiac_hits = sum(C_cnt[, s]),
      n_gene_tissue_metab_hits = sum(M_cnt[, s])
    )
  })
  names(stream_sum) <- c("Raw_AF", "Common_Adiposity", "Residual_AF")

  d_res  <- C_hit[, "Res"]  - M_hit[, "Res"]
  d_adip <- C_hit[, "Adip"] - M_hit[, "Adip"]
  d_raw  <- C_hit[, "Raw"]  - M_hit[, "Raw"]

  obs_did_ra   <- mean(d_res - d_adip)
  obs_share_ra <- stream_sum$Residual_AF$cardiac_share_of_domain_hits - stream_sum$Common_Adiposity$cardiac_share_of_domain_hits
  obs_did_rr   <- mean(d_res - d_raw)

  boot_did_ra   <- numeric(B)
  boot_share_ra <- numeric(B)
  boot_did_rr   <- numeric(B)
  boot_gt_diff  <- numeric(B)

  obs_gt_res  <- sum(C_cnt[, "Res"])  / (sum(C_cnt[, "Res"])  + sum(M_cnt[, "Res"]))
  obs_gt_adip <- sum(C_cnt[, "Adip"]) / (sum(C_cnt[, "Adip"]) + sum(M_cnt[, "Adip"]))
  obs_gt_diff <- obs_gt_res - obs_gt_adip

  for (b in seq_len(B)) {
    idx <- sample.int(L, L, replace = TRUE)
    boot_did_ra[b] <- mean(d_res[idx] - d_adip[idx])
    boot_did_rr[b] <- mean(d_res[idx] - d_raw[idx])
    cr <- sum(C_hit[idx, "Res"]);  mr <- sum(M_hit[idx, "Res"])
    ca <- sum(C_hit[idx, "Adip"]); ma <- sum(M_hit[idx, "Adip"])
    boot_share_ra[b] <- (if ((cr+mr)>0) cr/(cr+mr) else NA_real_) - (if ((ca+ma)>0) ca/(ca+ma) else NA_real_)
    gcr <- sum(C_cnt[idx, "Res"]);  gmr <- sum(M_cnt[idx, "Res"])
    gca <- sum(C_cnt[idx, "Adip"]); gma <- sum(M_cnt[idx, "Adip"])
    boot_gt_diff[b] <- (if ((gcr+gmr)>0) gcr/(gcr+gmr) else NA_real_) - (if ((gca+gma)>0) gca/(gca+gma) else NA_real_)
  }

  diff_ra <- d_res - d_adip
  diff_rr <- d_res - d_raw
  perm_ra <- numeric(B)
  perm_rr <- numeric(B)
  for (b in seq_len(B)) {
    sgn <- sample(c(-1, 1), L, replace = TRUE)
    perm_ra[b] <- mean(sgn * diff_ra)
    perm_rr[b] <- mean(sgn * diff_rr)
  }
  perm_p_two_ra <- (sum(abs(perm_ra) >= abs(obs_did_ra) - 1e-12) + 1) / (B + 1)
  perm_p_one_ra <- (sum(perm_ra >= obs_did_ra - 1e-12) + 1) / (B + 1)
  perm_p_two_rr <- (sum(abs(perm_rr) >= abs(obs_did_rr) - 1e-12) + 1) / (B + 1)

  list(
    threshold = thr,
    n_ld_independent_loci = L,
    n_resamples = B,
    per_stream = stream_sum,
    residual_vs_adiposity = list(
      locus_DiD_obs = obs_did_ra,
      locus_DiD_boot_ci95 = as.numeric(quantile(boot_did_ra, c(0.025, 0.975), na.rm = TRUE)),
      locus_DiD_perm_p_twosided = perm_p_two_ra,
      locus_DiD_perm_p_onesided = perm_p_one_ra,
      locus_cardiac_share_diff_obs = obs_share_ra,
      locus_cardiac_share_diff_boot_ci95 = as.numeric(quantile(boot_share_ra, c(0.025, 0.975), na.rm = TRUE)),
      gene_tissue_cardiac_share_res = obs_gt_res,
      gene_tissue_cardiac_share_adip = obs_gt_adip,
      gene_tissue_cardiac_share_diff_obs = obs_gt_diff,
      gene_tissue_cardiac_share_diff_boot_ci95 = as.numeric(quantile(boot_gt_diff, c(0.025, 0.975), na.rm = TRUE))
    ),
    residual_vs_raw = list(
      locus_DiD_obs = obs_did_rr,
      locus_DiD_boot_ci95 = as.numeric(quantile(boot_did_rr, c(0.025, 0.975), na.rm = TRUE)),
      locus_DiD_perm_p_twosided = perm_p_two_rr
    )
  )
}

res_080 <- run_locus_tests(0.80, B = 10000L)
res_050 <- run_locus_tests(0.50, B = 10000L)

# Per-tissue unified summary
per_tissue <- dt_wide[, .(
  n_pairs_tested = .N,
  n_ld_loci_tested = uniqueN(ld_locus_id),
  raw_hits_080  = sum(PP.H4_Raw >= 0.80),  raw_loci_080  = uniqueN(ld_locus_id[PP.H4_Raw >= 0.80]),
  adip_hits_080 = sum(PP.H4_Adip >= 0.80), adip_loci_080 = uniqueN(ld_locus_id[PP.H4_Adip >= 0.80]),
  res_hits_080  = sum(PP.H4_Res >= 0.80),  res_loci_080  = uniqueN(ld_locus_id[PP.H4_Res >= 0.80]),
  raw_hits_050  = sum(PP.H4_Raw >= 0.50),  adip_hits_050 = sum(PP.H4_Adip >= 0.50), res_hits_050 = sum(PP.H4_Res >= 0.50)
), by = .(tissue, domain, tissue_n)][order(domain, tissue)]

out_ts <- list(
  n_matched_loci_input = n_loc,
  n_ld_independent_loci = n_indep_loci,
  n_unified_paired_gene_tissue_tuples = nrow(dt_wide),
  contrast_PP_H4_080 = res_080,
  contrast_PP_H4_050 = res_050,
  per_tissue_unified = lapply(seq_len(nrow(per_tissue)), function(i) as.list(per_tissue[i]))
)
write_json(out_ts, file.path(RES, "v31_tissue_specificity_summary.json"), pretty = TRUE, auto_unbox = TRUE, digits = 6)

cat("\n=== TRUE UNIFIED DENOMINATOR TISSUE SPECIFICITY (ALL 43 LD-LOCI) ===\n")
print(per_tissue[, .(tissue, domain, pairs = n_pairs_tested, raw80 = raw_hits_080, adip80 = adip_hits_080, res80 = res_hits_080)])
for (nm in c("0.80", "0.50")) {
  rr <- if (nm == "0.80") res_080 else res_050
  cat(sprintf("\n[PP.H4 >= %s | L=%d LD-loci]\n", nm, rr$n_ld_independent_loci))
  cat(sprintf("  Residual_AF:      Cardiac=%d/%d, Metab/Neural=%d/%d (cardiac share=%.1f%%; gene-tissue %d vs %d = %.1f%%)\n",
              rr$per_stream$Residual_AF$n_loci_cardiac_hit, rr$n_ld_independent_loci,
              rr$per_stream$Residual_AF$n_loci_metabolic_neural_hit, rr$n_ld_independent_loci,
              100*rr$per_stream$Residual_AF$cardiac_share_of_domain_hits,
              rr$per_stream$Residual_AF$n_gene_tissue_cardiac_hits, rr$per_stream$Residual_AF$n_gene_tissue_metab_hits,
              100*rr$residual_vs_adiposity$gene_tissue_cardiac_share_res))
  cat(sprintf("  Common_Adiposity: Cardiac=%d/%d, Metab/Neural=%d/%d (cardiac share=%.1f%%; gene-tissue %d vs %d = %.1f%%)\n",
              rr$per_stream$Common_Adiposity$n_loci_cardiac_hit, rr$n_ld_independent_loci,
              rr$per_stream$Common_Adiposity$n_loci_metabolic_neural_hit, rr$n_ld_independent_loci,
              100*rr$per_stream$Common_Adiposity$cardiac_share_of_domain_hits,
              rr$per_stream$Common_Adiposity$n_gene_tissue_cardiac_hits, rr$per_stream$Common_Adiposity$n_gene_tissue_metab_hits,
              100*rr$residual_vs_adiposity$gene_tissue_cardiac_share_adip))
  cat(sprintf("  Raw_AF:           Cardiac=%d/%d, Metab/Neural=%d/%d (cardiac share=%.1f%%)\n",
              rr$per_stream$Raw_AF$n_loci_cardiac_hit, rr$n_ld_independent_loci,
              rr$per_stream$Raw_AF$n_loci_metabolic_neural_hit, rr$n_ld_independent_loci,
              100*rr$per_stream$Raw_AF$cardiac_share_of_domain_hits))
  cat(sprintf("  Res vs Adip locus DiD = %+.4f (95%% boot CI [%+.4f, %+.4f]), 2-sided perm P = %.4f (1-sided %.4f)\n",
              rr$residual_vs_adiposity$locus_DiD_obs,
              rr$residual_vs_adiposity$locus_DiD_boot_ci95[1], rr$residual_vs_adiposity$locus_DiD_boot_ci95[2],
              rr$residual_vs_adiposity$locus_DiD_perm_p_twosided, rr$residual_vs_adiposity$locus_DiD_perm_p_onesided))
  cat(sprintf("  Res vs Adip locus cardiac share diff = %+.1f pp (95%% boot CI [%+.1f, %+.1f] pp)\n",
              100*rr$residual_vs_adiposity$locus_cardiac_share_diff_obs,
              100*rr$residual_vs_adiposity$locus_cardiac_share_diff_boot_ci95[1],
              100*rr$residual_vs_adiposity$locus_cardiac_share_diff_boot_ci95[2]))
}
