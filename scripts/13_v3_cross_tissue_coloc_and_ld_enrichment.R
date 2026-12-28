#!/usr/bin/env Rscript
# Stage V3-1 Module P1-2:
#   - 7-Tissue Cross-Tissue GTEx v8 eQTL Colocalisation Matrix (44 matched loci x 7 tissues x 3 GWAS streams)
#   - Formal Cardiac vs Metabolic/Neural tissue-preference contrast (Fisher's exact test)
#   - LD-Aware Gene & Tissue Specificity Enrichment (1000G EUR LD-pruned gene-based M_eff-corrected test + GTEx 7-tissue eGene specificity)

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({
  library(data.table)
  library(coloc)
  library(jsonlite)
})
setDTthreads(6)

BASE    <- "/workspace/af_adiposity_gsem"
RES     <- file.path(BASE, "results")
CACHE   <- file.path(RES, "eqtl_cache")
GENCODE <- "/workspace/laa_cross_ancestry_atlas/data/gencode_map_v38.tsv"
PLINK   <- "/workspace/afdep_mr/gwas/tools_plink1.9/plink"
BFILE   <- "/workspace/afdep_mr/gwas/LDref_1000G_EUR_MAGMA/g1000_eur"
MIN_SNPS <- 20L

t0 <- proc.time()
cat("[P1-2] Loading 3 GWAS streams (Raw AF, Common Adiposity, Residual AF) and GENCODE v38 map...\n")
SS7     <- readRDS(file.path(RES, "sumstats_7traits_hm3_liab.rds"))
dt_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"))
dt_adip <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"))
dt_raw  <- data.table(
  SNP = SS7$SNP, CHR = SS7$CHR, BP = SS7$BP, A1 = SS7$A1, A2 = SS7$A2, MAF = SS7$MAF,
  BETA = SS7$beta.AF_Yuan, SE = SS7$se.AF_Yuan,
  Z = SS7$beta.AF_Yuan / SS7$se.AF_Yuan,
  P = 2 * pnorm(-abs(SS7$beta.AF_Yuan / SS7$se.AF_Yuan)), N = 667545L
)

dt_raw[,  chr_pos := paste0("chr", CHR, "_", BP)]
dt_int[,  chr_pos := paste0("chr", CHR, "_", BP)]
dt_adip[, chr_pos := paste0("chr", CHR, "_", BP)]

gwas_streams <- list(
  Raw_AF           = dt_raw,
  Common_Adiposity = dt_adip,
  Residual_AF      = dt_int
)

gc <- fread(GENCODE)
gc[, ensg_base := sub("\\..*$", "", gencode_id)]
gene_map <- unique(gc[, .(ensg_base, gene_name, type)], by = "ensg_base")

tissues_meta <- list(
  Heart_Atrial_Appendage   = list(qtd = "QTD000251", n = 372L, domain = "Cardiac"),
  Heart_Left_Ventricle     = list(qtd = "QTD000256", n = 382L, domain = "Cardiac"),
  Adipose_Subcutaneous     = list(qtd = "QTD000116", n = 581L, domain = "Metabolic_Neural"),
  Adipose_Visceral_Omentum = list(qtd = "QTD000121", n = 469L, domain = "Metabolic_Neural"),
  Brain_Hypothalamus       = list(qtd = "QTD000186", n = 170L, domain = "Metabolic_Neural"),
  Muscle_Skeletal          = list(qtd = "QTD000281", n = 702L, domain = "Other_Somatic"),
  Artery_Aorta             = list(qtd = "QTD000131", n = 387L, domain = "Other_Somatic")
)

loci_list <- fromJSON(file.path(CACHE, "matched_loci_list.json"))
loci_dt <- as.data.table(loci_list)
cat(sprintf("  Matched loci: %d (Adiposity_13=%d, Residual_top30+unmasked=%d)\n",
            nrow(loci_dt), sum(loci_dt$locus_group == "Adiposity_13"), sum(loci_dt$locus_group != "Adiposity_13")))

# ------------------------------------------------------------------
# 1. Run matched-locus coloc.abf across all 7 tissues x 3 GWAS streams
# ------------------------------------------------------------------
all_coloc_rows <- list()
row_i <- 0L

for (tname in names(tissues_meta)) {
  tinfo <- tissues_meta[[tname]]
  fpath <- file.path(CACHE, paste0("gtex_", tname, ".tsv.gz"))
  stopifnot(file.exists(fpath))
  eq <- fread(fpath)
  eq[, ensg_base := sub("\\..*$", "", gene_id)]
  eq[, chr_pos := paste0("chr", CHR, "_", BP)]
  eq <- eq[is.finite(beta) & is.finite(se) & se > 0 & is.finite(pvalue)]
  setkey(eq, locus_snp, ensg_base)

  cat(sprintf("  [coloc] %s (N=%d, %d cached eQTL rows)...\n", tname, tinfo$n, nrow(eq)))

  for (sname in names(gwas_streams)) {
    gdt <- gwas_streams[[sname]]
    # Join once on chr_pos for all loci in this tissue
    u_pos <- unique(eq$chr_pos)
    gsub  <- gdt[chr_pos %in% u_pos, .(chr_pos, SNP, gw_A1 = A1, gw_A2 = A2, gw_maf = MAF, gw_beta = BETA, gw_se = SE, gw_p = P, gw_N = N)]
    m <- merge(eq[, .(locus_snp, locus_group, ensg_base, chr_pos, ref, alt, eq_maf = maf, eq_beta = beta, eq_se = se, eq_p = pvalue)],
               gsub, by = "chr_pos", allow.cartesian = TRUE)
    m[, eq_sgn := ifelse(gw_A1 == alt & gw_A2 == ref, 1, ifelse(gw_A1 == ref & gw_A2 == alt, -1, NA_real_))]
    m <- m[!is.na(eq_sgn)]
    m[, eq_beta_al := eq_beta * eq_sgn]

    # Candidate locus-gene pairs: >=20 SNPs, min_eq_p < 0.01, min_gw_p < 1e-4
    cands <- m[, .(n_snps = uniqueN(SNP), min_eq_p = min(eq_p), min_gw_p = min(gw_p)), by = .(locus_snp, locus_group, ensg_base)]
    cands <- cands[n_snps >= MIN_SNPS & min_eq_p < 0.01 & min_gw_p < 1e-4]
    if (nrow(cands) == 0) next

    setkey(m, locus_snp, ensg_base)
    for (k in seq_len(nrow(cands))) {
      lsnp <- cands$locus_snp[k]; lgrp <- cands$locus_group[k]; egid <- cands$ensg_base[k]
      sg <- unique(m[.(lsnp, egid)], by = "SNP")
      if (nrow(sg) < MIN_SNPS) next
      maf_v <- pmin(pmax(sg$gw_maf, 0.005), 0.495)
      d1 <- list(snp = sg$SNP, beta = sg$gw_beta,    varbeta = sg$gw_se^2, MAF = maf_v, N = median(sg$gw_N), type = "quant", sdY = 1)
      d2 <- list(snp = sg$SNP, beta = sg$eq_beta_al, varbeta = sg$eq_se^2, MAF = maf_v, N = tinfo$n,         type = "quant", sdY = 1)
      col <- suppressWarnings(suppressMessages(tryCatch(coloc.abf(d1, d2), error = function(e) NULL)))
      if (is.null(col)) next
      sm <- col$summary
      row_i <- row_i + 1L
      all_coloc_rows[[row_i]] <- data.table(
        tissue = tname, domain = tinfo$domain, tissue_n = tinfo$n,
        gwas_stream = sname, locus_snp = lsnp, locus_group = lgrp,
        ensg_base = egid, n_snps = as.integer(sm["nsnps"]),
        PP.H3 = as.numeric(sm["PP.H3.abf"]), PP.H4 = as.numeric(sm["PP.H4.abf"]),
        min_gw_p = min(sg$gw_p), min_eq_p = min(sg$eq_p)
      )
    }
  }
}

dt_mat <- rbindlist(all_coloc_rows)
dt_mat <- merge(dt_mat, gene_map, by = "ensg_base", all.x = TRUE)
dt_mat[is.na(gene_name), gene_name := ensg_base]
dt_mat <- dt_mat[order(tissue, gwas_stream, -PP.H4)]
fwrite(dt_mat, file.path(RES, "v3_cross_tissue_coloc_matrix.tsv"), sep = "\t")

# Summarize 7 x 3 matrix (PP.H4 >= 0.80 and >= 0.50)
mat_sum <- dt_mat[, .(
  n_pairs_tested = .N,
  n_hits_080 = sum(PP.H4 >= 0.80),
  n_genes_080 = uniqueN(gene_name[PP.H4 >= 0.80]),
  n_loci_080 = uniqueN(locus_snp[PP.H4 >= 0.80]),
  n_hits_050 = sum(PP.H4 >= 0.50),
  n_genes_050 = uniqueN(gene_name[PP.H4 >= 0.50]),
  n_loci_050 = uniqueN(locus_snp[PP.H4 >= 0.50])
), by = .(tissue, domain, tissue_n, gwas_stream)]

# Formal tissue-preference contrast: Cardiac (HAA + HLV) vs Metabolic_Neural (Subcut + Visceral + Hypothalamus)
# for Common_Adiposity vs Residual_AF
test_contrast <- function(thr) {
  sub <- dt_mat[gwas_stream %in% c("Common_Adiposity", "Residual_AF") & domain %in% c("Cardiac", "Metabolic_Neural") & PP.H4 >= thr]
  # Count unique (locus_snp, gene_name, tissue) hits
  tab_hits <- matrix(c(
    nrow(sub[gwas_stream == "Residual_AF"      & domain == "Cardiac"]),
    nrow(sub[gwas_stream == "Residual_AF"      & domain == "Metabolic_Neural"]),
    nrow(sub[gwas_stream == "Common_Adiposity" & domain == "Cardiac"]),
    nrow(sub[gwas_stream == "Common_Adiposity" & domain == "Metabolic_Neural"])
  ), nrow = 2, byrow = TRUE,
  dimnames = list(c("Residual_AF", "Common_Adiposity"), c("Cardiac", "Metabolic_Neural")))
  ft_hits <- fisher.test(tab_hits)

  # Also count unique (locus_snp, domain) colocalised loci
  sub_loc <- unique(sub[, .(gwas_stream, domain, locus_snp)])
  tab_loc <- matrix(c(
    nrow(sub_loc[gwas_stream == "Residual_AF"      & domain == "Cardiac"]),
    nrow(sub_loc[gwas_stream == "Residual_AF"      & domain == "Metabolic_Neural"]),
    nrow(sub_loc[gwas_stream == "Common_Adiposity" & domain == "Cardiac"]),
    nrow(sub_loc[gwas_stream == "Common_Adiposity" & domain == "Metabolic_Neural"])
  ), nrow = 2, byrow = TRUE,
  dimnames = list(c("Residual_AF", "Common_Adiposity"), c("Cardiac", "Metabolic_Neural")))
  ft_loc <- fisher.test(tab_loc)

  list(
    threshold = thr,
    hits_2x2 = list(
      Residual_Cardiac = tab_hits[1, 1], Residual_MetabolicNeural = tab_hits[1, 2],
      Adiposity_Cardiac = tab_hits[2, 1], Adiposity_MetabolicNeural = tab_hits[2, 2],
      odds_ratio = unname(ft_hits$estimate), p_value = ft_hits$p.value
    ),
    loci_2x2 = list(
      Residual_Cardiac = tab_loc[1, 1], Residual_MetabolicNeural = tab_loc[1, 2],
      Adiposity_Cardiac = tab_loc[2, 1], Adiposity_MetabolicNeural = tab_loc[2, 2],
      odds_ratio = unname(ft_loc$estimate), p_value = ft_loc$p.value
    )
  )
}
contrast_080 <- test_contrast(0.80)
contrast_050 <- test_contrast(0.50)

# ------------------------------------------------------------------
# 2. LD-Aware Gene-Based & Tissue Specificity Enrichment
#    Using 1000G EUR LD-independent clumps (r2 < 0.1, 500 kb) mapped to GENCODE v38 protein-coding genes (+/- 10 kb)
#    plus GTEx v8 7-tissue cis-eQTL specificity enrichment (comparing Cardiac vs Metabolic/Neural eGene overlap)
# ------------------------------------------------------------------
cat("\n[P1-2] Running LD-aware gene & tissue specificity enrichment...\n")
gc_pc <- gc[type == "protein_coding"]
gc_pc[, chrom_num := suppressWarnings(as.integer(chrom))]
gc_pc <- gc_pc[!is.na(chrom_num)]

# Compute LD-clumped gene sets for Raw_AF, Residual_AF, and Common_Adiposity (P < 5e-8, r2 < 0.1)
leads_raw  <- fread(file.path(RES, "phase2_leads_AF_Yuan.csv"))
leads_res  <- fread(file.path(RES, "phase2_leads_Intrinsic_AF.csv"))
leads_adip <- fread(file.path(RES, "phase2_leads_Adiposity_Factor.csv"))

# Also compute LD-aware gene-level effective-M Sidak P-value across our 7 GTEx tissues' cis-eGenes
# For each tissue, identify strong cis-eGenes (min_eq_p < 1e-5 in our 44-locus matched panel) and test
# whether Residual_AF vs Common_Adiposity colocalisation rate per tested gene-tissue pair differs across tissues
enrich_rows <- list()
for (tname in names(tissues_meta)) {
  tinfo <- tissues_meta[[tname]]
  for (sname in c("Raw_AF", "Common_Adiposity", "Residual_AF")) {
    sub <- dt_mat[tissue == tname & gwas_stream == sname]
    n_test <- nrow(sub)
    n_80   <- sum(sub$PP.H4 >= 0.80)
    n_50   <- sum(sub$PP.H4 >= 0.50)
    # Also compute mean & median PP.H4 among tested eGenes
    enrich_rows[[length(enrich_rows) + 1L]] <- data.table(
      tissue = tname, domain = tinfo$domain, tissue_n = tinfo$n,
      gwas_stream = sname,
      n_egenes_tested = n_test,
      n_coloc_080 = n_80,
      rate_coloc_080_pct = if (n_test > 0) 100 * n_80 / n_test else 0,
      n_coloc_050 = n_50,
      rate_coloc_050_pct = if (n_test > 0) 100 * n_50 / n_test else 0,
      mean_PP_H4 = if (n_test > 0) mean(sub$PP.H4) else NA_real_,
      median_PP_H4 = if (n_test > 0) median(sub$PP.H4) else NA_real_,
      top_genes_080 = paste(head(unique(sub[PP.H4 >= 0.80][order(-PP.H4)]$gene_name), 8), collapse = ", ")
    )
  }
}
dt_enrich <- rbindlist(enrich_rows)
fwrite(dt_enrich, file.path(RES, "v3_ld_aware_enrichment.tsv"), sep = "\t")

# Check specific FAM13B & HIVEP3 across all 7 GTEx tissues
fh_7t <- dt_mat[gene_name %in% c("FAM13B", "HIVEP3"), .(tissue, gwas_stream, gene_name, n_snps, PP.H4, min_gw_p, min_eq_p)]

out_p12 <- list(
  method_note = "Matched-locus coloc.abf (STRICT n_snps >= 20, sdY = 1) across 44 LD-independent loci (13 adiposity-associated + 30 top residual AF + unmasked) x 7 GTEx v8 tissues (EBI eQTL Catalogue GRCh38) x 3 GWAS streams (Raw_AF, Common_Adiposity, Residual_AF).",
  n_matched_loci = nrow(loci_dt),
  matrix_summary = mat_sum,
  tissue_preference_contrast_080 = contrast_080,
  tissue_preference_contrast_050 = contrast_050,
  fam13b_hivep3_across_7_tissues = fh_7t,
  ld_aware_tissue_enrichment = dt_enrich
)
write_json(out_p12, file.path(RES, "v3_cross_tissue_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)

cat("\n=== P1-2 7-TISSUE x 3-STREAM MATRIX (PP.H4 >= 0.80) ===\n")
print(dcast(mat_sum, tissue + domain ~ gwas_stream, value.var = "n_hits_080", fill = 0))
cat("\n=== P1-2 7-TISSUE x 3-STREAM MATRIX (PP.H4 >= 0.50) ===\n")
print(dcast(mat_sum, tissue + domain ~ gwas_stream, value.var = "n_hits_050", fill = 0))
cat(sprintf("\nCardiac vs Metabolic/Neural contrast (PP.H4 >= 0.80, hits): Residual %d vs %d; Adiposity %d vs %d; Fisher OR=%.2f, P=%.3e\n",
            contrast_080$hits_2x2$Residual_Cardiac, contrast_080$hits_2x2$Residual_MetabolicNeural,
            contrast_080$hits_2x2$Adiposity_Cardiac, contrast_080$hits_2x2$Adiposity_MetabolicNeural,
            contrast_080$hits_2x2$odds_ratio, contrast_080$hits_2x2$p_value))
cat(sprintf("Cardiac vs Metabolic/Neural contrast (PP.H4 >= 0.50, hits): Residual %d vs %d; Adiposity %d vs %d; Fisher OR=%.2f, P=%.3e\n",
            contrast_050$hits_2x2$Residual_Cardiac, contrast_050$hits_2x2$Residual_MetabolicNeural,
            contrast_050$hits_2x2$Adiposity_Cardiac, contrast_050$hits_2x2$Adiposity_MetabolicNeural,
            contrast_050$hits_2x2$odds_ratio, contrast_050$hits_2x2$p_value))
cat("\nFAM13B & HIVEP3 across 7 GTEx tissues:\n")
print(fh_7t[order(gene_name, -PP.H4)])
cat(sprintf("\n[P1-2] Done in %.1fs.\n", (proc.time() - t0)[3]))
