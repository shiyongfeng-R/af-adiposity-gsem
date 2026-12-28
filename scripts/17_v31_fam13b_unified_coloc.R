#!/usr/bin/env Rscript
# Stage V3.1 Module 1: Unified-SNP-Set FAM13B & HIVEP3 Cross-Cohort Colocalisation,
# SuSiE / coloc.susie, Approximate Conditional Colocalisation, and UKB Power Diagnostics.

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(data.table)
  library(susieR)
  library(coloc)
  library(jsonlite)
})
setDTthreads(6)

BASE     <- "/workspace/af_adiposity_gsem"
RES      <- file.path(BASE, "results")
CACHE    <- file.path(RES, "eqtl_cache")
PLINK    <- "/workspace/afdep_mr/gwas/tools_plink1.9/plink"
BFILE    <- "/workspace/afdep_mr/gwas/LDref_1000G_EUR_MAGMA/g1000_eur"
CTSN_RDS <- "/workspace/lettre_laa_eqtl/raw/cis_eqtls_CTSN_raw.rds"

cat("[V3.1-1] Loading Discovery Raw/Residual, UKB Raw/Residual, CTSN LAA, GTEx v8 HAA...
")
SS7     <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
dt_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
dt_adip <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"))
dt_ukb  <- fread(file.path(RES, "gwas_UKB_internal_decomp_hm3.tsv.gz"))
ukb_sum <- fromJSON(file.path(RES, "v3_ukb_internal_decomp_summary.json"))
N_UKB_EFF <- 131540L

dt_raw <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  beta_disc_raw = SS7$beta.AF_Yuan, se_disc_raw = SS7$se.AF_Yuan,
  z_disc_raw = SS7$beta.AF_Yuan / SS7$se.AF_Yuan,
  p_disc_raw = 2 * pnorm(-abs(SS7$beta.AF_Yuan / SS7$se.AF_Yuan))
)

eq_ctsn <- as.data.table(readRDS(CTSN_RDS))
eq_ctsn[, ensg_base := sub("\\..*$", "", gene)]
eq_ctsn <- eq_ctsn[ensg_base %in% c("ENSG00000031003", "ENSG00000127124")]
eq_ctsn[, se_eqtl := abs(beta / statistic)]
eq_ctsn <- eq_ctsn[is.finite(se_eqtl) & se_eqtl > 0 & is.finite(beta)]
eq_ctsn[, CHR := as.integer(sub("^chr([0-9]+)_.*$", "\\1", chr_pos))]
eq_ctsn[, BP  := as.integer(sub("^chr[0-9]+_([0-9]+)$", "\\1", chr_pos))]

eq_gtex <- fread(file.path(CACHE, "gtex_Heart_Atrial_Appendage.tsv.gz"))
eq_gtex[, ensg_base := sub("\\..*$", "", gene_id)]
eq_gtex <- eq_gtex[ensg_base %in% c("ENSG00000031003", "ENSG00000127124")]
eq_gtex[, chr_pos := paste0("chr", CHR, "_", BP)]

get_ld_matrix <- function(dt_snps, prefix) {
  tmp_list <- file.path(RES, paste0("_tmp_v31_ld_", prefix, ".snps"))
  tmp_out  <- file.path(RES, paste0("_tmp_v31_ld_", prefix))
  writeLines(dt_snps$SNP, tmp_list)
  cmd <- sprintf("%s --bfile %s --extract %s --make-bed --out %s_sub --threads 6 > /dev/null 2>&1 && %s --bfile %s_sub --r square --out %s --threads 6 > /dev/null 2>&1",
                 PLINK, BFILE, tmp_list, tmp_out, PLINK, tmp_out, tmp_out)
  rc <- system(cmd)
  stopifnot(rc == 0L)
  bim <- fread(paste0(tmp_out, "_sub.bim"), col.names = c("CHR", "SNP", "CM", "BP", "bim_A1", "bim_A2"))
  R   <- as.matrix(fread(paste0(tmp_out, ".ld"), header = FALSE))
  rownames(R) <- bim$SNP; colnames(R) <- bim$SNP
  unlink(c(tmp_list, paste0(tmp_out, "_sub.", c("bed","bim","fam","log","nosex")), paste0(tmp_out, c(".ld",".log",".nosex"))))

  m <- merge(bim[, .(SNP, bim_A1, bim_A2)], dt_snps[, .(SNP, A1, A2)], by = "SNP", sort = FALSE)
  m[, sgn := ifelse(A1 == bim_A1 & A2 == bim_A2, 1, ifelse(A1 == bim_A2 & A2 == bim_A1, -1, NA_real_))]
  m <- m[!is.na(sgn)]
  keep <- m$SNP
  R <- R[keep, keep, drop = FALSE]
  R[!is.finite(R)] <- 0
  diag(R) <- 1
  S_flip <- outer(m$sgn, m$sgn)
  R <- R * S_flip
  R <- (R + t(R)) / 2
  diag(R) <- 1
  R
}

# Approximate single-SNP GCTA-COJO conditional statistics using standardized LD matrix R
cond_single_snp <- function(beta, se, R, cond_idx) {
  r_c <- as.numeric(R[, cond_idx])
  b_c <- beta[cond_idx]
  se_c <- se[cond_idx]
  b_cond <- beta - r_c * (se / se_c) * b_c
  # Guard against |r| ~ 1
  denom <- pmax(1 - r_c^2, 1e-4)
  se_cond <- se * sqrt(denom)
  z_cond <- b_cond / se_cond
  p_cond <- 2 * pnorm(-abs(z_cond))
  # Set conditioning SNP itself and perfect proxies (r2 > 0.98) to NA for post-conditioning summaries
  mask <- (seq_along(beta) == cond_idx) | (r_c^2 > 0.98)
  list(beta = b_cond, se = se_cond, z = z_cond, p = p_cond, mask = mask, r_c = r_c)
}

power_from_ez <- function(ez, alpha) {
  zc <- qnorm(1 - alpha / 2)
  pnorm(abs(ez) - zc) + pnorm(-abs(ez) - zc)
}

all_coloc_rows <- list()

run_unified_gene <- function(gname, ensg, lead_chr, lead_bp, ref_lead) {
  cat(sprintf("\n[V3.1-1] Unified-set analysis for %s (%s) chr%d:%d +/- 500 kb...\n",
              gname, ensg, lead_chr, lead_bp))
  win_lo <- lead_bp - 500000L
  win_hi <- lead_bp + 500000L

  g_raw  <- dt_raw[CHR == lead_chr & BP >= win_lo & BP <= win_hi]
  g_res  <- dt_int[CHR == lead_chr & BP >= win_lo & BP <= win_hi,
                   .(SNP, res_A1 = A1, res_A2 = A2, beta_disc_res = BETA, se_disc_res = SE, z_disc_res = Z, p_disc_res = P)]
  g_adip <- dt_adip[CHR == lead_chr & BP >= win_lo & BP <= win_hi,
                    .(SNP, adip_A1 = A1, adip_A2 = A2, beta_adip = BETA, se_adip = SE, z_adip = Z, p_adip = P)]
  g_ukb  <- dt_ukb[CHR == lead_chr & BP >= win_lo & BP <= win_hi,
                   .(SNP, ukb_A1 = A1, ukb_A2 = A2,
                     beta_ukb_raw = beta_total_UKB, se_ukb_raw = se_total_UKB, z_ukb_raw = z_total_UKB, p_ukb_raw = p_total_UKB,
                     beta_ukb_res = beta_res_UKB,   se_ukb_res = se_res_UKB,   z_ukb_res = z_res_UKB,   p_ukb_res = p_res_UKB)]

  reg <- merge(g_raw, g_res, by = "SNP")
  reg <- merge(reg, g_adip, by = "SNP")
  reg <- merge(reg, g_ukb, by = "SNP")

  # Align all GWAS betas to A1/A2 of dt_raw
  align_sgn <- function(a1, a2, r1, r2) ifelse(a1 == r1 & a2 == r2, 1, ifelse(a1 == r2 & a2 == r1, -1, NA_real_))
  s_res  <- align_sgn(reg$A1, reg$A2, reg$res_A1,  reg$res_A2)
  s_adip <- align_sgn(reg$A1, reg$A2, reg$adip_A1, reg$adip_A2)
  s_ukb  <- align_sgn(reg$A1, reg$A2, reg$ukb_A1,  reg$ukb_A2)
  reg <- reg[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)]
  reg[, ":="(
    beta_disc_res = beta_disc_res * s_res[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)],
    z_disc_res    = z_disc_res    * s_res[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)],
    beta_adip     = beta_adip     * s_adip[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)],
    z_adip        = z_adip        * s_adip[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)],
    beta_ukb_raw  = beta_ukb_raw  * s_ukb[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)],
    z_ukb_raw     = z_ukb_raw     * s_ukb[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)],
    beta_ukb_res  = beta_ukb_res  * s_ukb[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)],
    z_ukb_res     = z_ukb_res     * s_ukb[!is.na(s_res) & !is.na(s_adip) & !is.na(s_ukb)]
  )]

  reg[, chr_pos := paste0("chr", CHR, "_", BP)]

  # Merge CTSN (A2 = effect allele)
  ec <- eq_ctsn[ensg_base == ensg & CHR == lead_chr & BP >= win_lo & BP <= win_hi,
                .(chr_pos, ctsn_A1 = A1, ctsn_A2 = A2, ctsn_beta = beta, ctsn_se = se_eqtl, ctsn_p = pvalue)]
  ec <- unique(ec, by = "chr_pos")
  reg <- merge(reg, ec, by = "chr_pos")
  reg[, ctsn_sgn := ifelse(A1 == ctsn_A2 & A2 == ctsn_A1, 1, ifelse(A1 == ctsn_A1 & A2 == ctsn_A2, -1, NA_real_))]
  reg <- reg[!is.na(ctsn_sgn)]
  reg[, ":="(eqtl_ctsn_beta = ctsn_beta * ctsn_sgn, eqtl_ctsn_se = ctsn_se, eqtl_ctsn_p = ctsn_p,
             eqtl_ctsn_z = (ctsn_beta * ctsn_sgn) / ctsn_se)]

  # Merge GTEx HAA (alt = effect allele)
  eg <- eq_gtex[ensg_base == ensg & CHR == lead_chr & BP >= win_lo & BP <= win_hi,
                .(chr_pos, gtex_ref = ref, gtex_alt = alt, gtex_beta = beta, gtex_se = se, gtex_p = pvalue)]
  eg <- unique(eg, by = "chr_pos")
  reg <- merge(reg, eg, by = "chr_pos")
  reg[, gtex_sgn := ifelse(A1 == gtex_alt & A2 == gtex_ref, 1, ifelse(A1 == gtex_ref & A2 == gtex_alt, -1, NA_real_))]
  reg <- reg[!is.na(gtex_sgn)]
  reg[, ":="(eqtl_gtex_beta = gtex_beta * gtex_sgn, eqtl_gtex_se = gtex_se, eqtl_gtex_p = gtex_p,
             eqtl_gtex_z = (gtex_beta * gtex_sgn) / gtex_se)]

  # Require all finite and positive SEs
  reg <- reg[is.finite(beta_disc_raw) & is.finite(se_disc_raw) & se_disc_raw > 0 &
             is.finite(beta_disc_res) & is.finite(se_disc_res) & se_disc_res > 0 &
             is.finite(beta_ukb_raw)  & is.finite(se_ukb_raw)  & se_ukb_raw > 0 &
             is.finite(beta_ukb_res)  & is.finite(se_ukb_res)  & se_ukb_res > 0 &
             is.finite(eqtl_ctsn_beta) & is.finite(eqtl_ctsn_se) & eqtl_ctsn_se > 0 &
             is.finite(eqtl_gtex_beta) & is.finite(eqtl_gtex_se) & eqtl_gtex_se > 0]
  reg <- unique(reg, by = "SNP")[order(BP)]

  # Restrict to 1000G EUR LD matrix SNPs so coloc.abf, SuSiE, and conditional coloc all use the EXACT SAME SNP set!
  R <- get_ld_matrix(reg, gname)
  reg <- reg[SNP %in% rownames(R)]
  reg <- reg[match(rownames(R), SNP)]
  stopifnot(all(reg$SNP == rownames(R)))
  n_uni <- nrow(reg)
  cat(sprintf("  %s unified SNP set (all 6 datasets + 1000G EUR LD): N = %d SNPs\n", gname, n_uni))

  maf_v <- pmin(pmax(reg$MAF, 0.005), 0.495)
  snps  <- reg$SNP

  gwas_defs <- list(
    Discovery_Raw      = list(beta = reg$beta_disc_raw, se = reg$se_disc_raw, z = reg$z_disc_raw, p = reg$p_disc_raw, N = 667545L),
    Discovery_Residual = list(beta = reg$beta_disc_res, se = reg$se_disc_res, z = reg$z_disc_res, p = reg$p_disc_res, N = 491239L),
    UKB_Raw            = list(beta = reg$beta_ukb_raw,  se = reg$se_ukb_raw,  z = reg$z_ukb_raw,  p = reg$p_ukb_raw,  N = N_UKB_EFF),
    UKB_Residual       = list(beta = reg$beta_ukb_res,  se = reg$se_ukb_res,  z = reg$z_ukb_res,  p = reg$p_ukb_res,  N = N_UKB_EFF)
  )
  eqtl_defs <- list(
    CTSN_LAA = list(beta = reg$eqtl_ctsn_beta, se = reg$eqtl_ctsn_se, z = reg$eqtl_ctsn_z, p = reg$eqtl_ctsn_p, N = 62L),
    GTEx_HAA = list(beta = reg$eqtl_gtex_beta, se = reg$eqtl_gtex_se, z = reg$eqtl_gtex_z, p = reg$eqtl_gtex_p, N = 372L)
  )

  # Run SuSiE once per dataset on the unified SNP set
  susie_gwas <- lapply(names(gwas_defs), function(gn) {
    g <- gwas_defs[[gn]]
    d <- list(snp = snps, position = reg$BP, beta = g$beta, varbeta = g$se^2, MAF = maf_v, N = g$N, type = "quant", sdY = 1, LD = R)
    suppressWarnings(runsusie(d, L = 10, estimate_residual_variance = FALSE, max_iter = 200))
  })
  names(susie_gwas) <- names(gwas_defs)

  susie_eqtl <- lapply(names(eqtl_defs), function(en) {
    e <- eqtl_defs[[en]]
    d <- list(snp = snps, position = reg$BP, beta = e$beta, varbeta = e$se^2, MAF = maf_v, N = e$N, type = "quant", sdY = 1, LD = R)
    suppressWarnings(runsusie(d, L = 10, estimate_residual_variance = FALSE, max_iter = 200))
  })
  names(susie_eqtl) <- names(eqtl_defs)

  # All 2 x 4 combos
  combo_list <- list()
  for (en in names(eqtl_defs)) {
    e <- eqtl_defs[[en]]
    d_eq <- list(snp = snps, beta = e$beta, varbeta = e$se^2, MAF = maf_v, N = e$N, type = "quant", sdY = 1)
    eq_lead_idx <- which.min(e$p)
    eq_lead_snp <- snps[eq_lead_idx]

    for (gn in names(gwas_defs)) {
      g <- gwas_defs[[gn]]
      d_gw <- list(snp = snps, beta = g$beta, varbeta = g$se^2, MAF = maf_v, N = g$N, type = "quant", sdY = 1)

      c_1e5 <- suppressWarnings(suppressMessages(coloc.abf(d_gw, d_eq, p12 = 1e-5)$summary))
      c_1e6 <- suppressWarnings(suppressMessages(coloc.abf(d_gw, d_eq, p12 = 1e-6)$summary))

      # coloc.susie
      cs_gw_n <- length(susie_gwas[[gn]]$sets$cs)
      cs_eq_n <- length(susie_eqtl[[en]]$sets$cs)
      cs_max_h4 <- NA_real_; cs_max_h3 <- NA_real_; cs_n_pairs <- 0L
      if (cs_gw_n > 0 && cs_eq_n > 0) {
        cc <- tryCatch(suppressWarnings(coloc.susie(susie_gwas[[gn]], susie_eqtl[[en]])), error = function(er) NULL)
        if (!is.null(cc) && !is.null(cc$summary) && nrow(cc$summary) > 0) {
          sm <- as.data.table(cc$summary)[order(-PP.H4.abf)]
          cs_n_pairs <- nrow(sm)
          cs_max_h4  <- sm$PP.H4.abf[1]
          cs_max_h3  <- sm$PP.H3.abf[1]
        }
      }

      # Conditional analysis: condition GWAS on eQTL lead SNP
      gw_lead_idx <- which.min(g$p)
      gw_lead_snp <- snps[gw_lead_idx]
      r2_leads    <- as.numeric(R[gw_lead_snp, eq_lead_snp]^2)

      c_on_eq <- cond_single_snp(g$beta, g$se, R, eq_lead_idx)
      keep_c  <- !c_on_eq$mask & is.finite(c_on_eq$beta) & is.finite(c_on_eq$se) & c_on_eq$se > 0
      min_p_after_eq <- min(c_on_eq$p[keep_c])
      max_z_after_eq <- max(abs(c_on_eq$z[keep_c]))
      gw_lead_z_after_eq <- if (!c_on_eq$mask[gw_lead_idx]) c_on_eq$z[gw_lead_idx] else NA_real_
      gw_lead_p_after_eq <- if (!c_on_eq$mask[gw_lead_idx]) c_on_eq$p[gw_lead_idx] else NA_real_

      # Conditional coloc.abf (conditioned GWAS vs eQTL on non-masked SNPs)
      d_gw_c <- list(snp = snps[keep_c], beta = c_on_eq$beta[keep_c], varbeta = c_on_eq$se[keep_c]^2,
                     MAF = maf_v[keep_c], N = g$N, type = "quant", sdY = 1)
      d_eq_c <- list(snp = snps[keep_c], beta = e$beta[keep_c], varbeta = e$se[keep_c]^2,
                     MAF = maf_v[keep_c], N = e$N, type = "quant", sdY = 1)
      c_cond_eq <- suppressWarnings(suppressMessages(coloc.abf(d_gw_c, d_eq_c, p12 = 1e-5)$summary))

      # Also condition eQTL on GWAS lead SNP
      e_on_gw <- cond_single_snp(e$beta, e$se, R, gw_lead_idx)
      keep_e  <- !e_on_gw$mask & is.finite(e_on_gw$beta) & is.finite(e_on_gw$se) & e_on_gw$se > 0
      eq_min_p_after_gw <- min(e_on_gw$p[keep_e])

      row_dt <- data.table(
        gene = gname, ensg = ensg, n_snps_unified = n_uni,
        eqtl_dataset = en, gwas_stream = gn,
        gwas_lead_snp = gw_lead_snp, gwas_lead_z = g$z[gw_lead_idx], gwas_min_p = g$p[gw_lead_idx],
        eqtl_lead_snp = eq_lead_snp, eqtl_lead_z = e$z[eq_lead_idx], eqtl_min_p = e$p[eq_lead_idx],
        r2_gwas_eqtl_leads = r2_leads,
        PP_H3_p12_1e5 = unname(c_1e5["PP.H3.abf"]),
        PP_H4_p12_1e5 = unname(c_1e5["PP.H4.abf"]),
        PP_H3_p12_1e6 = unname(c_1e6["PP.H3.abf"]),
        PP_H4_p12_1e6 = unname(c_1e6["PP.H4.abf"]),
        susie_n_cs_gwas = cs_gw_n, susie_n_cs_eqtl = cs_eq_n,
        coloc_susie_n_pairs = cs_n_pairs,
        coloc_susie_max_H3 = cs_max_h3,
        coloc_susie_max_H4 = cs_max_h4,
        cond_on_eqtl_gwas_min_p = min_p_after_eq,
        cond_on_eqtl_gwas_max_absZ = max_z_after_eq,
        cond_on_eqtl_gwas_lead_z = gw_lead_z_after_eq,
        cond_on_eqtl_gwas_lead_p = gw_lead_p_after_eq,
        cond_on_eqtl_PP_H4_1e5 = unname(c_cond_eq["PP.H4.abf"]),
        cond_on_eqtl_PP_H3_1e5 = unname(c_cond_eq["PP.H3.abf"]),
        cond_on_gwas_eqtl_min_p = eq_min_p_after_gw
      )
      all_coloc_rows[[length(all_coloc_rows) + 1L]] <<- row_dt
      combo_list[[paste0(en, "__", gn)]] <- as.list(row_dt)
    }
  }

  # Also test conditioning Discovery Raw AF on the regional Adiposity Factor lead SNP!
  adip_lead_idx <- which.min(reg$p_adip)
  adip_lead_snp <- snps[adip_lead_idx]
  raw_cond_adip <- cond_single_snp(reg$beta_disc_raw, reg$se_disc_raw, R, adip_lead_idx)
  keep_a <- !raw_cond_adip$mask & is.finite(raw_cond_adip$beta) & is.finite(raw_cond_adip$se) & raw_cond_adip$se > 0
  d_raw_ca <- list(snp = snps[keep_a], beta = raw_cond_adip$beta[keep_a], varbeta = raw_cond_adip$se[keep_a]^2,
                   MAF = maf_v[keep_a], N = 667545L, type = "quant", sdY = 1)
  d_ctsn_a <- list(snp = snps[keep_a], beta = reg$eqtl_ctsn_beta[keep_a], varbeta = reg$eqtl_ctsn_se[keep_a]^2,
                   MAF = maf_v[keep_a], N = 62L, type = "quant", sdY = 1)
  d_gtex_a <- list(snp = snps[keep_a], beta = reg$eqtl_gtex_beta[keep_a], varbeta = reg$eqtl_gtex_se[keep_a]^2,
                   MAF = maf_v[keep_a], N = 372L, type = "quant", sdY = 1)
  c_raw_ca_ctsn <- suppressWarnings(suppressMessages(coloc.abf(d_raw_ca, d_ctsn_a, p12 = 1e-5)$summary))
  c_raw_ca_gtex <- suppressWarnings(suppressMessages(coloc.abf(d_raw_ca, d_gtex_a, p12 = 1e-5)$summary))

  # UKB power diagnostics at (a) Discovery Residual lead SNP, (b) CTSN eQTL lead SNP, (c) GTEx HAA eQTL lead SNP
  disc_res_lead <- snps[which.min(reg$p_disc_res)]
  disc_raw_lead <- snps[which.min(reg$p_disc_raw)]
  ukb_raw_lead  <- snps[which.min(reg$p_ukb_raw)]
  ukb_res_lead  <- snps[which.min(reg$p_ukb_res)]
  ctsn_lead     <- snps[which.min(reg$eqtl_ctsn_p)]
  gtex_lead     <- snps[which.min(reg$eqtl_gtex_p)]

  diag_snps <- unique(c(disc_res_lead, disc_raw_lead, ctsn_lead, gtex_lead, ukb_res_lead))
  power_diag <- lapply(diag_snps, function(sp) {
    r <- reg[SNP == sp]
    ez_raw <- r$beta_disc_raw / r$se_ukb_raw
    ez_res <- r$beta_disc_res / r$se_ukb_res
    list(
      SNP = sp, BP = r$BP, MAF = r$MAF,
      disc_raw_beta = r$beta_disc_raw, disc_raw_se = r$se_disc_raw, disc_raw_z = r$z_disc_raw, disc_raw_p = r$p_disc_raw,
      disc_res_beta = r$beta_disc_res, disc_res_se = r$se_disc_res, disc_res_z = r$z_disc_res, disc_res_p = r$p_disc_res,
      ukb_raw_beta  = r$beta_ukb_raw,  ukb_raw_se  = r$se_ukb_raw,  ukb_raw_z  = r$z_ukb_raw,  ukb_raw_p  = r$p_ukb_raw,
      ukb_res_beta  = r$beta_ukb_res,  ukb_res_se  = r$se_ukb_res,  ukb_res_z  = r$z_ukb_res,  ukb_res_p  = r$p_ukb_res,
      expected_ukb_raw_z = ez_raw,
      expected_ukb_res_z = ez_res,
      ukb_res_power_5e8  = power_from_ez(ez_res, 5e-8),
      ukb_res_power_1e4  = power_from_ez(ez_res, 1e-4),
      ukb_res_power_005  = power_from_ez(ez_res, 0.05),
      ukb_raw_power_5e8  = power_from_ez(ez_raw, 5e-8),
      ukb_raw_power_1e4  = power_from_ez(ez_raw, 1e-4),
      ukb_raw_power_005  = power_from_ez(ez_raw, 0.05),
      ctsn_eqtl_p = r$eqtl_ctsn_p, gtex_eqtl_p = r$eqtl_gtex_p
    )
  })
  names(power_diag) <- diag_snps

  lead_set <- c(
    disc_raw_lead = disc_raw_lead, disc_res_lead = disc_res_lead,
    ukb_raw_lead  = ukb_raw_lead,  ukb_res_lead  = ukb_res_lead,
    ctsn_lead     = ctsn_lead,     gtex_lead     = gtex_lead,
    adip_lead     = adip_lead_snp
  )
  ld_r2_mat <- R[lead_set, lead_set, drop = FALSE]^2
  rownames(ld_r2_mat) <- names(lead_set)
  colnames(ld_r2_mat) <- names(lead_set)

  # Save unified regional SNP table for Figure 6 (with LD r2 to disc_res_lead)
  reg[, r2_to_disc_res_lead := as.numeric(R[, disc_res_lead]^2)]
  reg[, r2_to_ctsn_lead     := as.numeric(R[, ctsn_lead]^2)]
  reg[, ":="(
    pip_disc_raw = susie_gwas$Discovery_Raw$pip,
    pip_disc_res = susie_gwas$Discovery_Residual$pip,
    pip_ukb_raw  = susie_gwas$UKB_Raw$pip,
    pip_ukb_res  = susie_gwas$UKB_Residual$pip,
    pip_ctsn     = susie_eqtl$CTSN_LAA$pip,
    pip_gtex     = susie_eqtl$GTEx_HAA$pip
  )]
  fwrite(reg[, .(SNP, CHR, BP, A1, A2, MAF,
                 beta_disc_raw, se_disc_raw, z_disc_raw, p_disc_raw,
                 beta_disc_res, se_disc_res, z_disc_res, p_disc_res,
                 beta_ukb_raw,  se_ukb_raw,  z_ukb_raw,  p_ukb_raw,
                 beta_ukb_res,  se_ukb_res,  z_ukb_res,  p_ukb_res,
                 beta_adip, se_adip, z_adip, p_adip,
                 eqtl_ctsn_beta, eqtl_ctsn_se, eqtl_ctsn_z, eqtl_ctsn_p,
                 eqtl_gtex_beta, eqtl_gtex_se, eqtl_gtex_z, eqtl_gtex_p,
                 r2_to_disc_res_lead, r2_to_ctsn_lead,
                 pip_disc_raw, pip_disc_res, pip_ukb_raw, pip_ukb_res, pip_ctsn, pip_gtex)],
         file.path(RES, paste0("v31_region_", gname, "_unified.tsv")), sep = "\t")

  list(
    gene = gname, ensg = ensg, n_snps_unified = n_uni,
    N_disc_raw = 667545L, N_disc_res = 491239L, N_ukb_eff = N_UKB_EFF,
    leads = as.list(lead_set),
    lead_ld_r2 = lapply(seq_len(nrow(ld_r2_mat)), function(i) as.list(round(ld_r2_mat[i, ], 4))),
    lead_ld_r2_names = rownames(ld_r2_mat),
    raw_cond_on_adip_lead = list(
      adip_lead_snp = adip_lead_snp,
      adip_lead_p = reg$p_adip[adip_lead_idx],
      ctsn_PP_H4_1e5 = unname(c_raw_ca_ctsn["PP.H4.abf"]),
      ctsn_PP_H3_1e5 = unname(c_raw_ca_ctsn["PP.H3.abf"]),
      gtex_PP_H4_1e5 = unname(c_raw_ca_gtex["PP.H4.abf"]),
      gtex_PP_H3_1e5 = unname(c_raw_ca_gtex["PP.H3.abf"])
    ),
    power_diagnostics = power_diag,
    combos = combo_list
  )
}

res_fam13b <- run_unified_gene("FAM13B", "ENSG00000031003", 5L, 138014789L, "rs9327807")
res_hivep3 <- run_unified_gene("HIVEP3", "ENSG00000127124", 1L, 41291385L,  "rs12035913")

dt_all <- rbindlist(all_coloc_rows)
fwrite(dt_all, file.path(RES, "v31_fam13b_unified_coloc.tsv"), sep = "\t")

out_json <- list(
  description = "V3.1 Unified-SNP-Set Cross-Cohort Colocalisation, SuSiE, Conditional Coloc, and UKB Power Diagnostics for FAM13B and HIVEP3",
  FAM13B = res_fam13b,
  HIVEP3 = res_hivep3
)
write_json(out_json, file.path(RES, "v31_fam13b_unified_coloc_summary.json"), pretty = TRUE, auto_unbox = TRUE, digits = 6)

cat("\n=== SUMMARY TABLE (v31_fam13b_unified_coloc.tsv) ===\n")
print(dt_all[, .(gene, n = n_snps_unified, eqtl = eqtl_dataset, gwas = gwas_stream,
                 minP = signif(gwas_min_p, 2),
                 H4_1e5 = round(PP_H4_p12_1e5, 4), H4_1e6 = round(PP_H4_p12_1e6, 4),
                 susieH4 = round(coloc_susie_max_H4, 4),
                 condP = signif(cond_on_eqtl_gwas_min_p, 2),
                 condH4 = round(cond_on_eqtl_PP_H4_1e5, 4))])
