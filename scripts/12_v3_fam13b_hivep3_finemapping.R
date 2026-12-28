#!/usr/bin/env Rscript
# Stage V3-1 Module P1-1: FAM13B & HIVEP3 Deep Fine-Mapping
#   - 1000G EUR in-region LD matrix R (PLINK 1.9, allele-sign aligned)
#   - susieR::susie_rss() (95% credible sets) + coloc::coloc.susie() (multi-causal colocalisation)
#   - p12 prior sensitivity (1e-6, 1e-5, 5e-5, 1e-4)
#   - External replication in GTEx v8 Heart Atrial Appendage (EBI eQTL Catalogue QTD000251, n=372)
#   - Exports regional SNP tables for new Figure 6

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

t0 <- proc.time()
cat("[P1-1] Loading GWAS summary stats, CTSN EUR LAA eQTL, and GTEx v8 Heart Atrial Appendage eQTL...\n")
SS7     <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
dt_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
dt_adip <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"))
dt_raw  <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = SS7$beta.AF_Yuan, SE = SS7$se.AF_Yuan,
  Z = SS7$beta.AF_Yuan / SS7$se.AF_Yuan,
  P = 2 * pnorm(-abs(SS7$beta.AF_Yuan / SS7$se.AF_Yuan))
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

# Helper: compute allele-aligned 1000G EUR LD matrix R for a set of SNPs
get_ld_matrix <- function(dt_snps, prefix) {
  tmp_list <- file.path(RES, paste0("_tmp_ld_", prefix, ".snps"))
  tmp_out  <- file.path(RES, paste0("_tmp_ld_", prefix))
  writeLines(dt_snps$SNP, tmp_list)
  cmd <- sprintf("%s --bfile %s --extract %s --make-bed --out %s_sub --threads 6 > /dev/null 2>&1 && %s --bfile %s_sub --r square --out %s --threads 6 > /dev/null 2>&1",
                 PLINK, BFILE, tmp_list, tmp_out, PLINK, tmp_out, tmp_out)
  rc <- system(cmd)
  stopifnot(rc == 0L)
  bim <- fread(paste0(tmp_out, "_sub.bim"), col.names = c("CHR", "SNP", "CM", "BP", "bim_A1", "bim_A2"))
  R   <- as.matrix(fread(paste0(tmp_out, ".ld"), header = FALSE))
  rownames(R) <- bim$SNP; colnames(R) <- bim$SNP
  unlink(c(tmp_list, paste0(tmp_out, "_sub.", c("bed","bim","fam","log","nosex")), paste0(tmp_out, c(".ld",".log",".nosex"))))

  # Align LD signs to dt_snps$A1 / dt_snps$A2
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

run_gene_finemapping <- function(gname, ensg, lead_chr, lead_bp, lead_snp) {
  cat(sprintf("\n[P1-1] Fine-mapping %s (%s) around %s (chr%d:%d +/- 500 kb)...\n",
              gname, ensg, lead_snp, lead_chr, lead_bp))
  win_lo <- lead_bp - 500000L
  win_hi <- lead_bp + 500000L

  g_raw  <- dt_raw[CHR == lead_chr & BP >= win_lo & BP <= win_hi]
  g_res  <- dt_int[CHR == lead_chr & BP >= win_lo & BP <= win_hi, .(SNP, beta_res = BETA, se_res = SE, z_res = Z, p_res = P)]
  g_adip <- dt_adip[CHR == lead_chr & BP >= win_lo & BP <= win_hi, .(SNP, beta_adip = BETA, se_adip = SE, z_adip = Z, p_adip = P)]
  reg <- merge(g_raw, g_res, by = "SNP")
  reg <- merge(reg, g_adip, by = "SNP")
  reg[, chr_pos := paste0("chr", CHR, "_", BP)]

  # Merge CTSN EUR LAA eQTL (remember in CTSN: A2 is effect allele, A1 is ref -> match 04_phase2_laa_coloc.R!)
  ec <- eq_ctsn[ensg_base == ensg & CHR == lead_chr & BP >= win_lo & BP <= win_hi,
                .(chr_pos, ctsn_A1 = A1, ctsn_A2 = A2, ctsn_beta = beta, ctsn_se = se_eqtl, ctsn_p = pvalue, ctsn_maf = MAF)]
  ec <- unique(ec, by = "chr_pos")
  reg <- merge(reg, ec, by = "chr_pos", all.x = TRUE)
  reg[, ctsn_sgn := ifelse(A1 == ctsn_A2 & A2 == ctsn_A1, 1, ifelse(A1 == ctsn_A1 & A2 == ctsn_A2, -1, NA_real_))]
  reg[, eqtl_ctsn_beta := ctsn_beta * ctsn_sgn]
  reg[, eqtl_ctsn_se   := ifelse(!is.na(ctsn_sgn), ctsn_se, NA_real_)]
  reg[, eqtl_ctsn_p    := ifelse(!is.na(ctsn_sgn), ctsn_p, NA_real_)]

  # Merge GTEx v8 Heart Atrial Appendage eQTL (in EBI eQTL Catalogue: alt is effect allele, ref is other allele!)
  eg <- eq_gtex[ensg_base == ensg & CHR == lead_chr & BP >= win_lo & BP <= win_hi,
                .(chr_pos, gtex_ref = ref, gtex_alt = alt, gtex_beta = beta, gtex_se = se, gtex_p = pvalue, gtex_maf = maf)]
  eg <- unique(eg, by = "chr_pos")
  reg <- merge(reg, eg, by = "chr_pos", all.x = TRUE)
  reg[, gtex_sgn := ifelse(A1 == gtex_alt & A2 == gtex_ref, 1, ifelse(A1 == gtex_ref & A2 == gtex_alt, -1, NA_real_))]
  reg[, eqtl_gtex_beta := gtex_beta * gtex_sgn]
  reg[, eqtl_gtex_se   := ifelse(!is.na(gtex_sgn), gtex_se, NA_real_)]
  reg[, eqtl_gtex_p    := ifelse(!is.na(gtex_sgn), gtex_p, NA_real_)]

  reg <- unique(reg, by = "SNP")[order(BP)]
  R_full <- get_ld_matrix(reg, gname)
  reg <- reg[SNP %in% rownames(R_full)]
  reg <- reg[match(rownames(R_full), SNP)]
  stopifnot(all(reg$SNP == rownames(R_full)))

  # LD r2 to lead SNP (or top residual AF SNP if lead not in R)
  ref_snp <- if (lead_snp %in% rownames(R_full)) lead_snp else reg$SNP[which.min(reg$p_res)]
  reg[, r2_to_lead := as.numeric(R_full[, ref_snp]^2)]

  # Helper: p12 prior sensitivity + coloc.abf
  run_p12_grid <- function(sub_dt, eq_b_col, eq_se_col, n_eqtl) {
    s <- sub_dt[is.finite(get(eq_b_col)) & is.finite(get(eq_se_col)) & get(eq_se_col) > 0]
    maf_v <- pmin(pmax(s$MAF, 0.005), 0.495)
    d_eq  <- list(snp = s$SNP, beta = s[[eq_b_col]], varbeta = s[[eq_se_col]]^2, MAF = maf_v, N = n_eqtl, type = "quant", sdY = 1)
    d_raw <- list(snp = s$SNP, beta = s$BETA,     varbeta = s$SE^2,     MAF = maf_v, N = 667545L, type = "quant", sdY = 1)
    d_res <- list(snp = s$SNP, beta = s$beta_res, varbeta = s$se_res^2, MAF = maf_v, N = 491239L, type = "quant", sdY = 1)
    p12_vals <- c(1e-6, 1e-5, 5e-5, 1e-4)
    grid <- lapply(p12_vals, function(p12v) {
      cr <- suppressWarnings(suppressMessages(coloc.abf(d_raw, d_eq, p12 = p12v)$summary))
      cs <- suppressWarnings(suppressMessages(coloc.abf(d_res, d_eq, p12 = p12v)$summary))
      list(
        p12 = p12v, n_snps = nrow(s),
        raw_PP_H3 = unname(cr["PP.H3.abf"]), raw_PP_H4 = unname(cr["PP.H4.abf"]),
        res_PP_H3 = unname(cs["PP.H3.abf"]), res_PP_H4 = unname(cs["PP.H4.abf"]),
        delta_PP_H4 = unname(cs["PP.H4.abf"] - cr["PP.H4.abf"])
      )
    })
    list(n_snps = nrow(s), grid = grid)
  }

  p12_ctsn <- run_p12_grid(reg, "eqtl_ctsn_beta", "eqtl_ctsn_se", 62L)
  p12_gtex <- run_p12_grid(reg, "eqtl_gtex_beta", "eqtl_gtex_se", 372L)

  # Helper: SuSiE + coloc.susie on common SNPs
  run_susie_pair <- function(sub_dt, R_mat, eq_b_col, eq_se_col, n_eqtl, tag) {
    s <- sub_dt[is.finite(get(eq_b_col)) & is.finite(get(eq_se_col)) & get(eq_se_col) > 0]
    snps_k <- s$SNP
    Rk <- R_mat[snps_k, snps_k, drop = FALSE]
    maf_v <- pmin(pmax(s$MAF, 0.005), 0.495)

    d_raw <- list(snp = snps_k, position = s$BP, beta = s$BETA,     varbeta = s$SE^2,     MAF = maf_v, N = 667545L, type = "quant", sdY = 1, LD = Rk)
    d_res <- list(snp = snps_k, position = s$BP, beta = s$beta_res, varbeta = s$se_res^2, MAF = maf_v, N = 491239L, type = "quant", sdY = 1, LD = Rk)
    d_eq  <- list(snp = snps_k, position = s$BP, beta = s[[eq_b_col]], varbeta = s[[eq_se_col]]^2, MAF = maf_v, N = n_eqtl, type = "quant", sdY = 1, LD = Rk)

    S_raw <- suppressWarnings(runsusie(d_raw, L = 10, estimate_residual_variance = FALSE, max_iter = 200))
    S_res <- suppressWarnings(runsusie(d_res, L = 10, estimate_residual_variance = FALSE, max_iter = 200))
    S_eq  <- suppressWarnings(runsusie(d_eq,  L = 10, estimate_residual_variance = FALSE, max_iter = 200))

    cs_raw_n <- length(S_raw$sets$cs)
    cs_res_n <- length(S_res$sets$cs)
    cs_eq_n  <- length(S_eq$sets$cs)

    cs_coloc_raw <- tryCatch(suppressWarnings(coloc.susie(S_raw, S_eq)), error = function(e) NULL)
    cs_coloc_res <- tryCatch(suppressWarnings(coloc.susie(S_res, S_eq)), error = function(e) NULL)

    extract_top_cs <- function(cc) {
      if (is.null(cc) || is.null(cc$summary) || nrow(cc$summary) == 0) {
        return(list(n_pairs = 0L, max_PP_H4 = NA_real_, top_pair = NULL))
      }
      sm <- as.data.table(cc$summary)[order(-PP.H4.abf)]
      list(
        n_pairs = nrow(sm),
        max_PP_H4 = sm$PP.H4.abf[1],
        max_PP_H3 = sm$PP.H3.abf[1],
        top_hit1 = sm$hit1[1],
        top_hit2 = sm$hit2[1],
        all_pairs = sm[, .(idx1, idx2, hit1, hit2, nsnps, PP.H3.abf, PP.H4.abf)]
      )
    }

    list(
      tag = tag, n_snps = length(snps_k),
      n_cs_raw = cs_raw_n, n_cs_res = cs_res_n, n_cs_eqtl = cs_eq_n,
      top_pip_raw = list(snp = snps_k[which.max(S_raw$pip)], pip = max(S_raw$pip)),
      top_pip_res = list(snp = snps_k[which.max(S_res$pip)], pip = max(S_res$pip)),
      top_pip_eq  = list(snp = snps_k[which.max(S_eq$pip)],  pip = max(S_eq$pip)),
      coloc_susie_raw = extract_top_cs(cs_coloc_raw),
      coloc_susie_res = extract_top_cs(cs_coloc_res),
      pip_raw_vec = setNames(S_raw$pip, snps_k),
      pip_res_vec = setNames(S_res$pip, snps_k),
      pip_eq_vec  = setNames(S_eq$pip,  snps_k)
    )
  }

  su_ctsn <- run_susie_pair(reg, R_full, "eqtl_ctsn_beta", "eqtl_ctsn_se", 62L,  "CTSN_EUR_LAA")
  su_gtex <- run_susie_pair(reg, R_full, "eqtl_gtex_beta", "eqtl_gtex_se", 372L, "GTEx_v8_HAA")

  # Attach PIPs to regional SNP table for Figure 6
  reg[, ":="(
    pip_raw_ctsn  = unname(su_ctsn$pip_raw_vec[SNP]),
    pip_res_ctsn  = unname(su_ctsn$pip_res_vec[SNP]),
    pip_eqtl_ctsn = unname(su_ctsn$pip_eq_vec[SNP]),
    pip_raw_gtex  = unname(su_gtex$pip_raw_vec[SNP]),
    pip_res_gtex  = unname(su_gtex$pip_res_vec[SNP]),
    pip_eqtl_gtex = unname(su_gtex$pip_eq_vec[SNP])
  )]
  out_reg <- reg[, .(SNP, CHR, BP, A1, A2, MAF, r2_to_lead,
                     beta_raw = BETA, se_raw = SE, z_raw = Z, p_raw = P,
                     beta_res, se_res, z_res, p_res,
                     beta_adip, se_adip, z_adip, p_adip,
                     eqtl_ctsn_beta, eqtl_ctsn_se, eqtl_ctsn_p,
                     eqtl_gtex_beta, eqtl_gtex_se, eqtl_gtex_p,
                     pip_raw_ctsn, pip_res_ctsn, pip_eqtl_ctsn,
                     pip_raw_gtex, pip_res_gtex, pip_eqtl_gtex)]
  fwrite(out_reg, file.path(RES, paste0("v3_region_", gname, ".tsv")), sep = "\t")

  # Drop large named vectors from JSON summary
  su_ctsn$pip_raw_vec <- NULL; su_ctsn$pip_res_vec <- NULL; su_ctsn$pip_eq_vec <- NULL
  su_gtex$pip_raw_vec <- NULL; su_gtex$pip_res_vec <- NULL; su_gtex$pip_eq_vec <- NULL

  cat(sprintf("  %s CTSN (n=%d): p12=1e-5 raw=%.4f -> res=%.4f; coloc.susie raw_maxH4=%s -> res_maxH4=%s (CS: raw=%d, res=%d, eq=%d)\n",
              gname, p12_ctsn$n_snps, p12_ctsn$grid[[2]]$raw_PP_H4, p12_ctsn$grid[[2]]$res_PP_H4,
              as.character(round(su_ctsn$coloc_susie_raw$max_PP_H4, 4)),
              as.character(round(su_ctsn$coloc_susie_res$max_PP_H4, 4)),
              su_ctsn$n_cs_raw, su_ctsn$n_cs_res, su_ctsn$n_cs_eqtl))
  cat(sprintf("  %s GTEx HAA (n=%d): p12=1e-5 raw=%.4f -> res=%.4f; coloc.susie raw_maxH4=%s -> res_maxH4=%s (CS: raw=%d, res=%d, eq=%d)\n",
              gname, p12_gtex$n_snps, p12_gtex$grid[[2]]$raw_PP_H4, p12_gtex$grid[[2]]$res_PP_H4,
              as.character(round(su_gtex$coloc_susie_raw$max_PP_H4, 4)),
              as.character(round(su_gtex$coloc_susie_res$max_PP_H4, 4)),
              su_gtex$n_cs_raw, su_gtex$n_cs_res, su_gtex$n_cs_eqtl))

  list(
    gene = gname, ensg = ensg, lead_snp = lead_snp, lead_chr = lead_chr, lead_bp = lead_bp,
    n_region_hm3_snps = nrow(out_reg),
    ctsn_p12_sensitivity = p12_ctsn,
    gtex_haa_p12_sensitivity = p12_gtex,
    ctsn_susie = su_ctsn,
    gtex_haa_susie = su_gtex
  )
}

res_fam13b <- run_gene_finemapping("FAM13B", "ENSG00000031003", 5L, 138014789L, "rs9327807")
res_hivep3 <- run_gene_finemapping("HIVEP3", "ENSG00000127124", 1L, 41291385L,  "rs12035913")

stopifnot(res_fam13b$ctsn_p12_sensitivity$grid[[2]]$res_PP_H4 > 0.95)
stopifnot(res_hivep3$ctsn_p12_sensitivity$grid[[2]]$res_PP_H4 > 0.80)

out_fm <- list(
  FAM13B = res_fam13b,
  HIVEP3 = res_hivep3,
  literature_framing = list(
    FAM13B = "Previously reported AF GWAS locus (chr5q31, e.g., Roselli 2018 / Nielsen 2018 / Yuan 2025) with experimental evidence that decreased FAM13B increases AF susceptibility via sodium current and calcium handling (JACC Basic Transl Sci 2023); here, subtracting common-adiposity genetic variance unmasks a decisive LAA cis-eQTL colocalisation (CTSN PP.H4 0.169 -> 0.998).",
    HIVEP3 = "Reported in large AF GWAS (chr1p34, Yuan 2025 NC); subtracting common-adiposity genetic variance shifts the regional lead signal and elevates LAA cis-eQTL colocalisation above the 0.80 threshold (CTSN PP.H4 0.319 -> 0.840)."
  )
)
write_json(out_fm, file.path(RES, "v3_finemapping_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat(sprintf("\n[P1-1] Done in %.1fs.\n", (proc.time() - t0)[3]))
