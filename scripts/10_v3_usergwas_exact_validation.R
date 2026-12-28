#!/usr/bin/env Rscript
# Stage V3-1 Module P0-3:
#   3A. WHR Raw Phenotype Definition Audit (GCST008996, unadjusted WHR vs WHRadjBMI via FTO rs1421085)
#   3B. Exact Official GenomicSEM::userGWAS() Validation (beta, SE, Z, P, AND Q_SNP) on:
#       - ALL 427 AF lead SNPs
#       - ALL HapMap3 SNPs in FAM13B (+/-500 kb) and HIVEP3 (+/-500 kb) colocalisation windows
#       + coloc.abf verification directly on official userGWAS() summary stats

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(GenomicSEM)
  library(data.table)
  library(coloc)
  library(jsonlite)
})
setDTthreads(6)

BASE <- "/workspace/af_adiposity_gsem"
RAW  <- file.path(BASE, "raw")
RES  <- file.path(BASE, "results")
CTSN_RDS <- "/workspace/lettre_laa_eqtl/raw/cis_eqtls_CTSN_raw.rds"

t0 <- proc.time()

# ------------------------------------------------------------------
# 3A. WHR Raw Phenotype Definition Audit
# ------------------------------------------------------------------
cat("[P0-3A] Auditing raw WHR file (Pulit 2019 GCST008996, unadjusted WHR)...\n")
whr_file <- file.path(RAW, "fat-distn.giant.ukbb.meta-analysis.whr.combined.tbl.gz")
stopifnot(file.exists(whr_file))
whr_hdr <- system(sprintf("zcat %s | head -1", shQuote(whr_file)), intern = TRUE)
whr_fto <- system(sprintf("zcat %s | grep -m 1 -w rs1421085", shQuote(whr_file)), intern = TRUE)
whr_fto2 <- system(sprintf("zcat %s | grep -m 1 -w rs1558902", shQuote(whr_file)), intern = TRUE)
stopifnot(length(whr_fto) == 1L)
hdr_cols <- strsplit(trimws(whr_hdr), "\\s+")[[1]]
fto_vals <- strsplit(trimws(whr_fto), "\\s+")[[1]]
fto_named <- setNames(as.list(fto_vals), hdr_cols[seq_along(fto_vals)])
cat(sprintf("  WHR file: %s\n  Header: %s\n  FTO rs1421085: BETA=%s, SE=%s, P=%s, N=%s\n",
            basename(whr_file), whr_hdr, fto_named$BETA, fto_named$SE, fto_named$P, fto_named$N))
stopifnot(as.numeric(fto_named$P) < 1e-50)

# ------------------------------------------------------------------
# 3B. Official GenomicSEM::userGWAS() Validation (with Q_SNP = TRUE)
# ------------------------------------------------------------------
cat("\n[P0-3B] Loading SS7, 9-trait LDSC, analytical GWAS-by-subtraction, and 427 lead loci...\n")
SS7     <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
ldsc9   <- readRDS(file.path(RES, "ldsc_primary_9traits.rds"))
dt_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
dt_adip <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"))
dt_427  <- fread(file.path(RES, "step22_427_AF_loci_decomposition_v2.tsv"))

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

# Locate all HM3 SNPs in FAM13B (+/-500 kb) and HIVEP3 (+/-500 kb)
# FAM13B (GRCh37): chr5:137273198-137352354; HIVEP3 (GRCh37): chr1:41971825-42385647
# Also include every SNP overlapping CTSN eQTL for ENSG00000031003 & ENSG00000127124
eq <- as.data.table(readRDS(CTSN_RDS))
eq[, ensg_base := sub("\\..*$", "", gene)]
eq_fh <- eq[ensg_base %in% c("ENSG00000031003", "ENSG00000127124")]
eq_fh[, CHR := as.integer(sub("^chr([0-9]+)_.*$", "\\1", chr_pos))]
eq_fh[, BP  := as.integer(sub("^chr[0-9]+_([0-9]+)$", "\\1", chr_pos))]

dt_ss <- as.data.table(SS7)
dt_ss[, chr_pos := paste0("chr", CHR, "_", BP)]

fam_chr <- unique(eq_fh[ensg_base == "ENSG00000031003"]$CHR)[1]
fam_mid <- median(eq_fh[ensg_base == "ENSG00000031003"]$BP)
hiv_chr <- unique(eq_fh[ensg_base == "ENSG00000127124"]$CHR)[1]
hiv_mid <- median(eq_fh[ensg_base == "ENSG00000127124"]$BP)

snps_fam <- unique(dt_ss[CHR == 5L & BP >= 138014789L - 500000L & BP <= 138014789L + 500000L]$SNP)
snps_hiv <- unique(dt_ss[CHR == 1L & BP >= 41291385L - 500000L & BP <= 41291385L + 500000L]$SNP)
snps_427 <- dt_427$SNP
all_snps <- unique(c(snps_427, snps_fam, snps_hiv))
cat(sprintf("  SNPs for official userGWAS(Q_SNP=TRUE): 427 leads=%d, FAM13B win=%d, HIVEP3 win=%d, total unique=%d\n",
            length(snps_427), length(snps_fam), length(snps_hiv), length(all_snps)))

SS_sub <- SS7[SS7$SNP %in% all_snps, ]
stopifnot(nrow(SS_sub) == length(all_snps))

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

cat("  Running official GenomicSEM::userGWAS(..., fix_measurement = TRUE, Q_SNP = TRUE)...\n")
ug <- userGWAS(
  covstruc = ldsc7,
  SNPs = SS_sub,
  estimation = "DWLS",
  model = model_sub,
  sub = c("Adiposity~SNP", "Intrinsic_AF~SNP"),
  cores = 6,
  parallel = TRUE,
  fix_measurement = TRUE,
  Q_SNP = TRUE
)

ug_adip <- as.data.table(ug[[1]])
ug_int  <- as.data.table(ug[[2]])
cat("  userGWAS columns (Adiposity~SNP):", paste(names(ug_adip), collapse = ", "), "\n")
cat("  userGWAS columns (Intrinsic_AF~SNP):", paste(names(ug_int), collapse = ", "), "\n")

# Merge with analytical outputs
an_m <- merge(
  dt_int[SNP %in% all_snps, .(SNP, CHR, BP, A1, A2, MAF,
                              an_beta_direct = BETA, an_se_direct = SE, an_z_direct = Z, an_p_direct = P)],
  dt_adip[SNP %in% all_snps, .(SNP, an_beta_adip = BETA, an_se_adip = SE, an_Q_SNP = Q_SNP, an_Q_SNP_P = Q_SNP_P)],
  by = "SNP"
)
ug_m <- merge(
  ug_int[, .(SNP, ug_beta_direct = est, ug_se_direct = SE, ug_z_direct = Z_Estimate, ug_p_direct = Pval_Estimate)],
  ug_adip[, .(SNP, ug_beta_adip = est, ug_se_adip = SE, ug_Q_SNP = Q_SNP, ug_Q_SNP_P = Q_SNP_pval)],
  by = "SNP"
)
val_all <- merge(an_m, ug_m, by = "SNP")
val_all[, ":="(
  diff_beta_direct = abs(an_beta_direct - ug_beta_direct),
  diff_se_direct   = abs(an_se_direct   - ug_se_direct),
  diff_z_direct    = abs(an_z_direct    - ug_z_direct),
  diff_p_direct    = abs(an_p_direct    - ug_p_direct),
  diff_Q_SNP       = abs(an_Q_SNP       - ug_Q_SNP),
  region = ifelse(SNP %in% snps_fam, "FAM13B", ifelse(SNP %in% snps_hiv, "HIVEP3", "Lead_427"))
)]

val_427 <- val_all[SNP %in% snps_427]
val_fh  <- val_all[SNP %in% c(snps_fam, snps_hiv)]
stopifnot(nrow(val_427) == 427L)

fwrite(val_427, file.path(RES, "v3_usergwas_validation_427.tsv"), sep = "\t")
fwrite(val_fh,  file.path(RES, "v3_usergwas_validation_fam13b_hivep3.tsv"), sep = "\t")

calc_stats <- function(dt, label) {
  list(
    label = label,
    n_snps = nrow(dt),
    beta_direct = list(
      pearson_r = cor(dt$an_beta_direct, dt$ug_beta_direct, use = "complete.obs"),
      median_abs_diff = median(dt$diff_beta_direct, na.rm = TRUE),
      max_abs_diff    = max(dt$diff_beta_direct, na.rm = TRUE)
    ),
    se_direct = list(
      pearson_r = cor(dt$an_se_direct, dt$ug_se_direct, use = "complete.obs"),
      median_abs_diff = median(dt$diff_se_direct, na.rm = TRUE),
      max_abs_diff    = max(dt$diff_se_direct, na.rm = TRUE)
    ),
    z_direct = list(
      pearson_r = cor(dt$an_z_direct, dt$ug_z_direct, use = "complete.obs"),
      median_abs_diff = median(dt$diff_z_direct, na.rm = TRUE),
      max_abs_diff    = max(dt$diff_z_direct, na.rm = TRUE)
    ),
    p_direct = list(
      pearson_r_neglog10p = cor(-log10(pmax(dt$an_p_direct, 1e-300)), -log10(pmax(dt$ug_p_direct, 1e-300)), use = "complete.obs"),
      median_abs_diff = median(dt$diff_p_direct, na.rm = TRUE),
      max_abs_diff    = max(dt$diff_p_direct, na.rm = TRUE)
    ),
    Q_SNP = list(
      pearson_r = cor(dt$an_Q_SNP, dt$ug_Q_SNP, use = "complete.obs"),
      spearman_rho = cor(dt$an_Q_SNP, dt$ug_Q_SNP, method = "spearman", use = "complete.obs"),
      median_abs_diff = median(dt$diff_Q_SNP, na.rm = TRUE),
      max_abs_diff    = max(dt$diff_Q_SNP, na.rm = TRUE),
      n_gws_analytical = sum(dt$an_Q_SNP_P < 5e-8, na.rm = TRUE),
      n_gws_usergwas   = sum(dt$ug_Q_SNP_P < 5e-8, na.rm = TRUE),
      gws_concordance_pct = 100 * mean((dt$an_Q_SNP_P < 5e-8) == (dt$ug_Q_SNP_P < 5e-8), na.rm = TRUE)
    )
  )
}

st_427 <- calc_stats(val_427, "All_427_AF_lead_SNPs")
st_fh  <- calc_stats(val_fh,  "FAM13B_and_HIVEP3_regions")

# Re-run coloc.abf directly on official userGWAS() summary stats for FAM13B & HIVEP3
val_fh[, chr_pos := paste0("chr", CHR, "_", BP)]
eq_fh[, se_eqtl := abs(beta / statistic)]
eq_fh <- eq_fh[is.finite(se_eqtl) & se_eqtl > 0 & is.finite(beta)]

coloc_ug_check <- function(ensg, gname, lchr, lbp) {
  eg <- eq_fh[ensg_base == ensg & CHR == lchr & BP >= lbp - 500000L & BP <= lbp + 500000L]
  mm <- merge(eg[, .(chr_pos, eq_A1 = A1, eq_A2 = A2, eq_beta = beta, eq_se = se_eqtl)],
              val_fh[CHR == lchr & BP >= lbp - 500000L & BP <= lbp + 500000L,
                     .(chr_pos, SNP, gw_A1 = A1, gw_A2 = A2, MAF,
                       an_beta_direct, an_se_direct, ug_beta_direct, ug_se_direct)],
              by = "chr_pos")
  mm[, eq_sign := ifelse(gw_A1 == eq_A2 & gw_A2 == eq_A1, 1, ifelse(gw_A1 == eq_A1 & gw_A2 == eq_A2, -1, NA_real_))]
  mm <- unique(mm[!is.na(eq_sign)], by = "SNP")
  stopifnot(nrow(mm) >= 20L)
  maf_v <- pmin(pmax(mm$MAF, 0.005), 0.495)
  d_eq <- list(snp = mm$SNP, beta = mm$eq_beta * mm$eq_sign, varbeta = mm$eq_se^2, MAF = maf_v, N = 62L, type = "quant", sdY = 1)
  d_an <- list(snp = mm$SNP, beta = mm$an_beta_direct, varbeta = mm$an_se_direct^2, MAF = maf_v, N = 491239L, type = "quant", sdY = 1)
  d_ug <- list(snp = mm$SNP, beta = mm$ug_beta_direct, varbeta = mm$ug_se_direct^2, MAF = maf_v, N = 491239L, type = "quant", sdY = 1)
  c_an <- suppressWarnings(coloc.abf(d_an, d_eq)$summary)
  c_ug <- suppressWarnings(coloc.abf(d_ug, d_eq)$summary)
  list(
    gene = gname, ensg = ensg, n_snps = nrow(mm),
    analytical_PP_H4 = unname(c_an["PP.H4.abf"]),
    usergwas_PP_H4   = unname(c_ug["PP.H4.abf"]),
    abs_diff_PP_H4   = abs(unname(c_an["PP.H4.abf"]) - unname(c_ug["PP.H4.abf"]))
  )
}

col_fam <- coloc_ug_check("ENSG00000031003", "FAM13B", 5L, 138014789L)
col_hiv <- coloc_ug_check("ENSG00000127124", "HIVEP3", 1L, 41291385L)

stopifnot(st_427$beta_direct$pearson_r > 0.999999)
stopifnot(st_427$se_direct$pearson_r   > 0.9999)
stopifnot(st_427$z_direct$pearson_r    > 0.9999)
stopifnot(col_fam$abs_diff_PP_H4 < 0.01)
stopifnot(col_hiv$abs_diff_PP_H4 < 0.01)

out_summary <- list(
  whr_raw_audit = list(
    filename = basename(whr_file),
    gwas_catalog_accession = "GCST008996",
    phenotype_confirmed = "Unadjusted WHR (Pulit et al. 2019 GIANT+UKB combined; NOT WHRadjBMI)",
    header = whr_hdr,
    sentinel_FTO_rs1421085 = fto_named,
    sentinel_FTO_rs1558902_line = whr_fto2
  ),
  validation_427_leads = st_427,
  validation_fam13b_hivep3 = st_fh,
  coloc_usergwas_verification = list(FAM13B = col_fam, HIVEP3 = col_hiv)
)
write_json(out_summary, file.path(RES, "v3_usergwas_validation_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)

cat("\n=== P0-3 SUMMARY ===\n")
cat(sprintf("427 leads: beta r=%.8f (max diff=%.2e), SE r=%.8f (max diff=%.2e), Z r=%.8f (max diff=%.2e), Q_SNP r=%.6f (rho=%.6f, GWS concord=%.2f%%)\n",
            st_427$beta_direct$pearson_r, st_427$beta_direct$max_abs_diff,
            st_427$se_direct$pearson_r,   st_427$se_direct$max_abs_diff,
            st_427$z_direct$pearson_r,    st_427$z_direct$max_abs_diff,
            st_427$Q_SNP$pearson_r,       st_427$Q_SNP$spearman_rho, st_427$Q_SNP$gws_concordance_pct))
cat(sprintf("FAM13B+HIVEP3 (%d SNPs): beta r=%.8f, SE r=%.8f, Z r=%.8f, Q_SNP r=%.6f\n",
            st_fh$n_snps, st_fh$beta_direct$pearson_r, st_fh$se_direct$pearson_r, st_fh$z_direct$pearson_r, st_fh$Q_SNP$pearson_r))
cat(sprintf("Coloc on userGWAS: FAM13B an=%.4f vs ug=%.4f (diff=%.2e); HIVEP3 an=%.4f vs ug=%.4f (diff=%.2e)\n",
            col_fam$analytical_PP_H4, col_fam$usergwas_PP_H4, col_fam$abs_diff_PP_H4,
            col_hiv$analytical_PP_H4, col_hiv$usergwas_PP_H4, col_hiv$abs_diff_PP_H4))
cat(sprintf("Done in %.1fs.\n", (proc.time() - t0)[3]))
