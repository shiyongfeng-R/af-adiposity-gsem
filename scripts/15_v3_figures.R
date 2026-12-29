#!/usr/bin/env Rscript
# Main Figures 1-6 (R / ggplot2 + patchwork)
.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(RColorBrewer)
})

BASE <- "/workspace/af_adiposity_gsem"
RES  <- file.path(BASE, "results")
PREP <- file.path(BASE, "prepped")
FIG  <- file.path(BASE, "figures", "v3")
SUB  <- file.path(BASE, "submission", "v3")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(SUB, showWarnings = FALSE, recursive = TRUE)

theme_nat <- function(base_size = 9.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 0.6, hjust = 0, colour = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 1.1, hjust = 0, colour = "#444444", margin = margin(b = 6)),
      axis.title = element_text(face = "bold", size = base_size - 0.3, colour = "#1A1A1A"),
      axis.text = element_text(size = base_size - 0.9, colour = "#222222"),
      axis.line = element_line(colour = "#222222", linewidth = 0.45),
      axis.ticks = element_line(colour = "#222222", linewidth = 0.4),
      legend.title = element_text(face = "bold", size = base_size - 0.7),
      legend.text = element_text(size = base_size - 1.0),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F0F3F7", colour = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.9, colour = "#1A1A1A"),
      plot.tag = element_text(face = "bold", size = base_size + 2.8, colour = "#111111"),
      plot.margin = margin(7, 12, 7, 9)
    )
}

save_fig <- function(plot_obj, stem, width, height) {
  pdf_path <- file.path(FIG, paste0(stem, ".pdf"))
  png_path <- file.path(FIG, paste0(stem, ".png"))
  ggsave(pdf_path, plot = plot_obj, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot = plot_obj, width = width, height = height, units = "in", dpi = 300, bg = "white")
  file.copy(pdf_path, file.path(SUB, paste0(stem, ".pdf")), overwrite = TRUE)
  file.copy(png_path, file.path(SUB, paste0(stem, ".png")), overwrite = TRUE)
  cat(sprintf("Saved %s (.pdf & .png, %.1fx%.1f in)\n", stem, width, height))
}

trait_labels <- c(
  BMI        = "BMI",
  WHR        = "WHR",
  BFpct      = "Body fat %",
  VAT        = "Visceral adipose (VAT)",
  ASAT       = "Abdominal subcut. (ASAT)",
  GFAT       = "Gluteofemoral (GFAT)",
  AF_Yuan    = "Discovery AF (Yuan 2025)",
  AF_UKB     = "Replication AF (UKB EUR)",
  AF_FinnGen = "Sensitivity AF (FinnGen R13)"
)
trait_short <- c(
  BMI        = "BMI",
  WHR        = "WHR",
  BFpct      = "Body fat %",
  VAT        = "MRI VAT",
  ASAT       = "MRI ASAT",
  GFAT       = "MRI GFAT",
  AF_Yuan    = "Discovery AF",
  AF_UKB     = "UKB EUR AF",
  AF_FinnGen = "FinnGen AF"
)
trait_order <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT", "AF_Yuan", "AF_UKB", "AF_FinnGen")

# ==============================================================================
# FIGURE 1: LDSC Genetic Architecture (9x9 rg Heatmap + h2 & Z Bar Chart)
# ==============================================================================
cat("Building Fig 1...\n")
rg_mat <- fread(file.path(RES, "phase1_ldsc_rg_matrix.csv"))
rg_p   <- fread(file.path(RES, "phase1_ldsc_rg_p_matrix.csv"))
h2_dt  <- fread(file.path(RES, "phase1_ldsc_h2.csv"))

rg_long <- melt(rg_mat, id.vars = "trait", variable.name = "trait2", value.name = "rg")
p_long  <- melt(rg_p,   id.vars = "trait", variable.name = "trait2", value.name = "pval")
rg_df   <- merge(rg_long, p_long, by = c("trait", "trait2"))
rg_df[, t1 := factor(trait_short[as.character(trait)], levels = trait_short[trait_order])]
rg_df[, t2 := factor(trait_short[as.character(trait2)], levels = rev(trait_short[trait_order]))]
rg_df[, star := fifelse(as.character(trait) == as.character(trait2), "",
                 fifelse(pval < 0.001 / 36, "***",
                  fifelse(pval < 0.01 / 36, "**",
                   fifelse(pval < 0.05 / 36, "*", ""))))]
rg_df[, lbl := fifelse(as.character(trait) == as.character(trait2), "1.00", sprintf("%.2f%s", rg, star))]
rg_df[, txt_col := fifelse(abs(rg) > 0.62, "white", "#111111")]

p1a <- ggplot(rg_df, aes(x = t1, y = t2, fill = rg)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = lbl, colour = txt_col), size = 2.6, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0, limits = c(-0.2, 1.0), oob = squish,
    name = expression("Genetic correlation (" * italic(r)[g] * ")")
  ) +
  geom_hline(yintercept = 3.5, colour = "#111111", linewidth = 0.75) +
  geom_vline(xintercept = 6.5, colour = "#111111", linewidth = 0.75) +
  labs(
    title = "Genetic correlation matrix across six adiposity and three AF GWAS",
    subtitle = "Nine-trait LDSC (GRCh38 HapMap3; *** Bonferroni P < 2.8 × 10⁻⁵)",
    x = NULL, y = NULL
  ) +
  theme_nat(9) +
  theme(
    axis.text.x = element_text(angle = 38, hjust = 1, vjust = 1),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.key.width = unit(1.5, "cm"),
    legend.key.height = unit(0.28, "cm")
  )

h2_dt[, trait_lbl := factor(trait_labels[trait], levels = rev(trait_labels[trait_order]))]
h2_dt[, h2 := as.numeric(h2_in_S_diag)]
h2_dt[, h2_se := as.numeric(h2_in_S_se)]
h2_dt[, h2_Z := h2 / h2_se]
h2_dt[, ci_lo := pmax(0, h2 - 1.96 * h2_se)]
h2_dt[, ci_hi := h2 + 1.96 * h2_se]
h2_dt[, grp := fifelse(trait %in% c("BMI", "WHR", "BFpct"), "Anthropometric / bioimpedance",
                fifelse(trait %in% c("VAT", "ASAT", "GFAT"), "MRI adipose depot", "Atrial fibrillation (liability)"))]
h2_dt[, grp := factor(grp, levels = c("Anthropometric / bioimpedance", "MRI adipose depot", "Atrial fibrillation (liability)"))]

p1b <- ggplot(h2_dt, aes(x = h2, y = trait_lbl, fill = grp)) +
  geom_col(width = 0.64, alpha = 0.9) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.22, linewidth = 0.45, colour = "#222222") +
  geom_text(aes(x = ci_hi + 0.006, label = sprintf("%.3f (Z=%.1f)", h2, h2_Z)),
            hjust = 0, size = 2.55, colour = "#111111", fontface = "bold") +
  scale_fill_manual(values = c(
    "Anthropometric / bioimpedance" = "#C83E37",
    "MRI adipose depot"             = "#008080",
    "Atrial fibrillation (liability)" = "#1B365D"
  ), name = "Trait domain") +
  scale_x_continuous(limits = c(0, 0.34), breaks = seq(0, 0.30, 0.05)) +
  labs(
    title = "SNP-based heritability across nine traits",
    subtitle = "LDSC h² Z = 11.8–34.3; non-overlapping AF discovery and UKB replication",
    x = expression("Observed / liability-scale SNP heritability (" * italic(h)^2 * " ± 95% CI)"),
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    panel.grid.major.x = element_line(colour = "#EBEBEB", linewidth = 0.3)
  )

fig1 <- (p1a | p1b) +
  plot_layout(widths = c(1.18, 1.0)) +
  plot_annotation(tag_levels = "a")
save_fig(fig1, "Fig1_LDSC_Genetic_Architecture", 13.0, 5.8)

# ==============================================================================
# FIGURE 2: Genomic SEM Decomposition + Non-UKB BMI + adjBMI MRI + CFA Loadings
# ==============================================================================
cat("Building Fig 2...\n")
struct9  <- fread(file.path(RES, "phase1_structural_summary_9traits.csv"))
mv_yuan  <- fread(file.path(RES, "phase1b_adjbmi_mvreg_AF_Yuan.csv"))
mv_ukb   <- fread(file.path(RES, "phase1b_adjbmi_mvreg_AF_UKB.csv"))
cfa_m1   <- fread(file.path(RES, "phase1_cfa_results_M1_one_factor.csv"))
cfa_m2a  <- fread(file.path(RES, "phase1_cfa_results_M2a_central_vs_subcut.csv"))
nonukb   <- fromJSON(file.path(RES, "v3_nonukb_bmi_sensitivity.json"))$nonukb_giant_bmi_locke2015

reg_m12 <- struct9[, .(
  model = fifelse(model == "M1_one_factor",
                  "M1: Common adiposity (R² = 6.87% disc. / 6.55% UKB)",
                  "M2a: Unadjusted depots (r = 0.925; Wald P = 0.155 / 0.656)"),
  predictor = fifelse(predictor == "Adiposity", "Common adiposity",
               fifelse(predictor == "Central", "Central / visceral", "Subcutaneous / peripheral")),
  outcome = outcome,
  beta = as.numeric(beta_std),
  se = as.numeric(se_std),
  p = as.numeric(p)
)]

reg_locke <- data.table(
  model = "M1: Common adiposity (R² = 6.87% disc. / 6.55% UKB)",
  predictor = "GIANT-only BMI (Locke 2015, 0% UKB)",
  outcome = c("AF_Yuan", "AF_UKB", "AF_FinnGen"),
  beta = c(nonukb$AF_Yuan$beta_std, nonukb$AF_UKB$beta_std, nonukb$AF_FinnGen$beta_std),
  se   = c(nonukb$AF_Yuan$beta_std_se, nonukb$AF_UKB$beta_std_se, nonukb$AF_FinnGen$beta_std_se),
  p    = c(nonukb$AF_Yuan$p_value, nonukb$AF_UKB$p_value, nonukb$AF_FinnGen$p_value)
)

reg_adj <- rbind(
  mv_yuan[op == "~", .(
    model = "Agrawal 2022 BMI+height-adjusted MRI (R² = 0.48% / 0.76%)",
    predictor = fifelse(rhs == "VATadj", "VATadj (BMI+height adj.)",
                 fifelse(rhs == "ASATadj", "ASATadj (BMI+height adj.)", "GFATadj (BMI+height adj.)")),
    outcome = "AF_Yuan",
    beta = as.numeric(STD_Genotype),
    se = as.numeric(STD_Genotype_SE),
    p = as.numeric(p_value)
  )],
  mv_ukb[op == "~", .(
    model = "Agrawal 2022 BMI+height-adjusted MRI (R² = 0.48% / 0.76%)",
    predictor = fifelse(rhs == "VATadj", "VATadj (BMI+height adj.)",
                 fifelse(rhs == "ASATadj", "ASATadj (BMI+height adj.)", "GFATadj (BMI+height adj.)")),
    outcome = "AF_UKB",
    beta = as.numeric(STD_Genotype),
    se = as.numeric(STD_Genotype_SE),
    p = as.numeric(p_value)
  )]
)

reg_df <- rbind(reg_m12, reg_locke, reg_adj)
reg_df[, model := factor(model, levels = c(
  "M1: Common adiposity (R² = 6.87% disc. / 6.55% UKB)",
  "M2a: Unadjusted depots (r = 0.925; Wald P = 0.155 / 0.656)",
  "Agrawal 2022 BMI+height-adjusted MRI (R² = 0.48% / 0.76%)"
))]
reg_df[, outcome_lbl := factor(
  fifelse(outcome == "AF_Yuan", "Discovery AF (Yuan 2025, EUR excl. UKB)",
   fifelse(outcome == "AF_UKB", "Replication AF (UK Biobank EUR)",
           "Sensitivity AF (FinnGen R13)")),
  levels = c("Discovery AF (Yuan 2025, EUR excl. UKB)",
             "Replication AF (UK Biobank EUR)",
             "Sensitivity AF (FinnGen R13)")
)]
pred_levels <- rev(c(
  "Common adiposity",
  "GIANT-only BMI (Locke 2015, 0% UKB)",
  "Central / visceral",
  "Subcutaneous / peripheral",
  "VATadj (BMI+height adj.)",
  "ASATadj (BMI+height adj.)",
  "GFATadj (BMI+height adj.)"
))
reg_df[, predictor := factor(predictor, levels = pred_levels)]
reg_df[, ci_lo := beta - 1.96 * se]
reg_df[, ci_hi := beta + 1.96 * se]
reg_df[, p_lbl := fifelse(p < 0.001, sprintf("P = %.1e", p), sprintf("P = %.3f", p))]
reg_df[, est_lbl := sprintf("%+.3f (%s)", beta, p_lbl)]

p2a <- ggplot(reg_df, aes(x = beta, y = predictor, colour = outcome_lbl, shape = outcome_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.20, linewidth = 0.58,
                 position = position_dodge(width = 0.68)) +
  geom_point(size = 2.45, position = position_dodge(width = 0.68)) +
  geom_text(aes(x = pmax(ci_hi, beta) + 0.02, label = est_lbl),
            position = position_dodge(width = 0.68), hjust = 0, size = 2.2, fontface = "bold", show.legend = FALSE) +
  facet_wrap(~ model, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c(
    "Discovery AF (Yuan 2025, EUR excl. UKB)" = "#1B365D",
    "Replication AF (UK Biobank EUR)"         = "#008080",
    "Sensitivity AF (FinnGen R13)"            = "#C83E37"
  ), name = "AF cohort") +
  scale_shape_manual(values = c(16, 15, 17), name = "AF cohort") +
  scale_x_continuous(limits = c(-0.36, 1.08), breaks = seq(-0.2, 0.8, 0.2)) +
  labs(
    title = "Common adiposity vs depot-specific genetic effects on AF",
    subtitle = "Overall adiposity & zero-UKB BMI replicate; no detectable depot difference (MDD = 0.504 / 0.666 SD)",
    x = expression("Standardised genetic effect on AF (" * beta[" STD"] * " ± 95% CI)"),
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    panel.grid.major.x = element_line(colour = "#EBEBEB", linewidth = 0.3)
  )

load_m1 <- cfa_m1[op == "=~", .(
  model = "M1: One-factor (CFI = 0.973, SRMR = 0.081)",
  factor_name = "Common adiposity",
  trait = rhs,
  loading = as.numeric(STD_Genotype),
  se = as.numeric(STD_Genotype_SE)
)]
load_m2a <- cfa_m2a[op == "=~", .(
  model = "M2a: Two-factor (CFI = 0.976, SRMR = 0.074, ΔAIC = −77.3)",
  factor_name = fifelse(lhs == "Central", "Central / visceral", "Subcutaneous / peripheral"),
  trait = rhs,
  loading = as.numeric(STD_Genotype),
  se = as.numeric(STD_Genotype_SE)
)]
load_df <- rbind(load_m1, load_m2a)
load_df[, trait_lbl := factor(trait_labels[trait], levels = rev(trait_labels[c("BMI", "WHR", "VAT", "BFpct", "ASAT", "GFAT")]))]
load_df[, ci_lo := loading - 1.96 * se]
load_df[, ci_hi := pmin(1.05, loading + 1.96 * se)]

fac_cols <- c(
  "Common adiposity" = "#4A6FA5",
  "Central / visceral" = "#C83E37",
  "Subcutaneous / peripheral" = "#008080"
)

p2b <- ggplot(load_df, aes(x = loading, y = trait_lbl, fill = factor_name)) +
  geom_col(width = 0.62, alpha = 0.9) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.22, linewidth = 0.45, colour = "#222222") +
  geom_text(aes(x = ci_hi + 0.018, label = sprintf("%.2f", loading)), hjust = 0, size = 2.55, fontface = "bold", colour = "#111111") +
  facet_wrap(~ model, ncol = 1) +
  scale_fill_manual(values = fac_cols, name = "Latent factor") +
  scale_x_continuous(limits = c(0, 1.18), breaks = seq(0, 1.0, 0.2)) +
  labs(
    title = "Standardised CFA factor loadings (six traits)",
    subtitle = "M2a inter-factor correlation: r = 0.925 (SE = 0.014); zero Heywood cases",
    x = expression("Standardised loading (" * lambda[" STD"] * " ± 95% CI)"),
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    panel.grid.major.x = element_line(colour = "#EBEBEB", linewidth = 0.3)
  ) +
  guides(fill = guide_legend(ncol = 2))

fig2 <- (p2a | p2b) +
  plot_layout(widths = c(1.26, 0.94)) +
  plot_annotation(tag_levels = "a")
save_fig(fig2, "Fig2_GenomicSEM_Depot_Decomposition", 13.2, 8.2)

# ==============================================================================
# FIGURE 3: GWAS-by-Subtraction Mirrored Miami + UKB Internal Decomposition Rep.
# ==============================================================================
cat("Building Fig 3...\n")
gwas_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"), select = c("SNP", "CHR", "BP", "P"))
gwas_adp  <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"), select = c("SNP", "CHR", "BP", "P"))
leads_int <- fread(file.path(RES, "phase2_leads_Intrinsic_AF.csv"))
leads_adp <- fread(file.path(RES, "phase2_leads_Adiposity_Factor.csv"))

chr_len <- gwas_int[, .(max_bp = max(BP)), by = CHR][order(CHR)]
chr_len[, offset := cumsum(as.numeric(shift(max_bp, fill = 0)))]
chr_len[, center := offset + max_bp / 2]

gwas_int <- merge(gwas_int, chr_len[, .(CHR, offset)], by = "CHR")
gwas_int[, pos := BP + offset]
gwas_int[, mlogp := pmin(40, -log10(pmax(P, 1e-300)))]
gwas_int[, stream := "Residual AF"]

gwas_adp <- merge(gwas_adp, chr_len[, .(CHR, offset)], by = "CHR")
gwas_adp[, pos := BP + offset]
gwas_adp[, mlogp := -pmin(40, -log10(pmax(P, 1e-300)))]
gwas_adp[, stream := "Common adiposity"]

set.seed(2026)
int_plot <- rbind(gwas_int[mlogp >= 3], gwas_int[mlogp < 3][sample(.N, min(.N, 25000))])
adp_plot <- rbind(gwas_adp[mlogp <= -3], gwas_adp[mlogp > -3][sample(.N, min(.N, 25000))])
miami_df <- rbind(int_plot, adp_plot)
miami_df[, col_grp := fifelse(stream == "Residual AF",
                       fifelse(CHR %% 2 == 1, "int_odd", "int_even"),
                       fifelse(CHR %% 2 == 1, "adp_odd", "adp_even"))]

top_int_genes <- c("PITX2", "ZFHX3", "PRRX1", "CAV1", "TBX5", "TTN", "FAM13B", "KCNN3")
lbl_int <- merge(leads_int[nearest_gene %in% top_int_genes], chr_len[, .(CHR, offset)], by = "CHR")
lbl_int <- lbl_int[, .SD[which.min(P)], by = nearest_gene]
lbl_int[, pos := BP + offset]
lbl_int[, mlogp := pmin(40, -log10(pmax(P, 1e-300)))]

top_adp_genes <- c("FTO", "MC4R", "TMEM18", "GNPDA2", "SEC16B", "BDNF", "NEGR1")
lbl_adp <- merge(leads_adp[nearest_gene %in% top_adp_genes], chr_len[, .(CHR, offset)], by = "CHR")
lbl_adp <- lbl_adp[, .SD[which.min(P)], by = nearest_gene]
lbl_adp[, pos := BP + offset]
lbl_adp[, mlogp := -pmin(40, -log10(pmax(P, 1e-300)))]

p3a <- ggplot(miami_df, aes(x = pos, y = mlogp, colour = col_grp)) +
  geom_point(size = 0.55, alpha = 0.78, stroke = 0) +
  geom_hline(yintercept = 0, colour = "#222222", linewidth = 0.55) +
  geom_hline(yintercept = c(-log10(5e-8), log10(5e-8)), linetype = "dashed", colour = "#C83E37", linewidth = 0.45) +
  geom_text_repel(
    data = lbl_int, aes(x = pos, y = mlogp, label = nearest_gene),
    inherit.aes = FALSE, size = 2.65, fontface = "bold.italic", colour = "#0B2545",
    nudge_y = 2.8, box.padding = 0.25, point.padding = 0.15, min.segment.length = 0,
    segment.colour = "#555555", segment.size = 0.28, max.overlaps = Inf, seed = 11
  ) +
  geom_text_repel(
    data = lbl_adp, aes(x = pos, y = mlogp, label = nearest_gene),
    inherit.aes = FALSE, size = 2.65, fontface = "bold.italic", colour = "#7B1E1E",
    nudge_y = -2.8, box.padding = 0.25, point.padding = 0.15, min.segment.length = 0,
    segment.colour = "#555555", segment.size = 0.28, max.overlaps = Inf, seed = 22
  ) +
  annotate("text", x = max(chr_len$offset) * 0.01, y = 38.5,
           label = "Residual AF independent of common adiposity (266 lead loci; 92.94% h² retained)",
           hjust = 0, vjust = 1, size = 2.9, fontface = "bold", colour = "#1B365D") +
  annotate("text", x = max(chr_len$offset) * 0.38, y = -38.5,
           label = "Common adiposity factor (605 lead loci)",
           hjust = 0, vjust = 0, size = 2.9, fontface = "bold", colour = "#A93226") +
  scale_colour_manual(values = c(
    int_odd  = "#1B4F72",
    int_even = "#5DADE2",
    adp_odd  = "#B03A2E",
    adp_even = "#EC7063"
  ), guide = "none") +
  scale_x_continuous(breaks = chr_len$center, labels = chr_len$CHR, expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(-43, 43), breaks = seq(-40, 40, 10), labels = function(x) abs(x)) +
  labs(
    title = "Genome-wide GWAS-by-subtraction decomposition of AF across 1,127,630 HapMap3 SNPs",
    subtitle = "Capped at −log₁₀(P) = 40; dashed red lines indicate genome-wide significance (P = 5 × 10⁻⁸)",
    x = "Chromosome",
    y = expression("−log"[10] * "(" * italic(P) * ")")
  ) +
  theme_nat(9) +
  theme(panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = 0.3))

# Panel B: UK Biobank internal decomposition replication of all 266 discovery residual AF leads
ukb_int <- fread(file.path(RES, "gwas_UKB_internal_decomp_hm3.tsv.gz"),
                 select = c("SNP", "A1", "A2", "beta_res_UKB", "se_res_UKB", "p_res_UKB"))
setnames(ukb_int, c("A1", "A2"), c("ukb_A1", "ukb_A2"))
rep_df <- merge(leads_int[, .(SNP, A1, A2, beta_direct = BETA, p_direct = P, nearest_gene)], ukb_int, by = "SNP")
rep_df[, ukb_beta_aligned := fifelse(A1 == ukb_A1 & A2 == ukb_A2, beta_res_UKB,
                              fifelse(A1 == ukb_A2 & A2 == ukb_A1, -beta_res_UKB, NA_real_))]
rep_df <- rep_df[!is.na(ukb_beta_aligned) & !is.na(p_res_UKB)]

n_rep_tot <- nrow(rep_df)
n_same    <- sum(sign(rep_df$beta_direct) == sign(rep_df$ukb_beta_aligned))
n_p05     <- sum(rep_df$p_res_UKB < 0.05 & sign(rep_df$beta_direct) == sign(rep_df$ukb_beta_aligned))
n_bonf    <- sum(rep_df$p_res_UKB < 0.05 / n_rep_tot & sign(rep_df$beta_direct) == sign(rep_df$ukb_beta_aligned))
r_val     <- cor(rep_df$beta_direct, rep_df$ukb_beta_aligned)

tier_lvls <- c(
  sprintf("Bonferroni P < %.1e (n = %d)", 0.05 / n_rep_tot, n_bonf),
  sprintf("Nominal P < 0.05 (n = %d)", n_p05 - n_bonf),
  sprintf("P ≥ 0.05 (n = %d)", n_rep_tot - n_p05)
)
rep_df[, rep_tier := fifelse(p_res_UKB < 0.05 / n_rep_tot & sign(beta_direct) == sign(ukb_beta_aligned), tier_lvls[1],
                      fifelse(p_res_UKB < 0.05 & sign(beta_direct) == sign(ukb_beta_aligned), tier_lvls[2], tier_lvls[3]))]
rep_df[, rep_tier := factor(rep_tier, levels = tier_lvls)]

rep_lbl_genes <- rep_df[nearest_gene %in% c("PITX2", "ZFHX3", "CAV1", "PRRX1", "TBX5", "TTN", "FAM13B"),
                        .SD[which.max(abs(beta_direct))], by = nearest_gene]

p3b <- ggplot(rep_df, aes(x = beta_direct, y = ukb_beta_aligned, colour = rep_tier)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "#222222", fill = "#D6DBDF", linewidth = 0.55, linetype = "dotted") +
  geom_point(size = 1.85, alpha = 0.85) +
  geom_text_repel(
    data = rep_lbl_genes, aes(label = nearest_gene),
    size = 2.65, fontface = "bold.italic", colour = "#111111",
    box.padding = 0.55, point.padding = 0.35, nudge_y = 0.004, min.segment.length = 0,
    segment.colour = "#666666", segment.size = 0.3, max.overlaps = Inf, seed = 42
  ) +
  annotate("label", x = min(rep_df$beta_direct) * 0.96, y = max(rep_df$ukb_beta_aligned) * 0.97,
           label = {
             rb <- fromJSON(file.path(RES, "v31_replication_benchmark.json"))
             r266_res <- rb$residual_266_leads$residual_AF
             r266_raw <- rb$residual_266_leads$raw_AF
             r425_res <- rb$discovery_425_loci$residual_AF
             r425_raw <- rb$discovery_425_loci$raw_AF
             sprintf(
               "266 residual leads (UKB):\n  Residual: r = %.3f (%.1f%% conc., %.1f%% Bonf.)\n  Raw AF:   r = %.3f (%.1f%% conc., %.1f%% Bonf.)\nAll 425 AF loci (UKB):\n  Residual: r = %.3f (%.1f%% conc.)\n  Raw AF:   r = %.3f (%.1f%% conc.)",
               r266_res$pearson_r, r266_res$pct_same_sign, r266_res$pct_bonf,
               r266_raw$pearson_r, r266_raw$pct_same_sign, r266_raw$pct_bonf,
               r425_res$pearson_r, r425_res$pct_same_sign,
               r425_raw$pearson_r, r425_raw$pct_same_sign
             )
           },
           hjust = 0, vjust = 1, size = 2.35, fill = "#F8F9FA", colour = "#111111") +
  scale_colour_manual(values = setNames(c("#1B365D", "#008080", "#95A5A6"), tier_lvls), name = "UKB internal residual AF replication") +
  labs(
    title = "Replication of residual AF loci via UK Biobank internal decomposition",
    subtitle = "All 266 discovery residual AF leads evaluated against UKB internal residual AF (non-overlapping AF cohort)",
    x = expression("Discovery residual AF effect (" * beta[" res, disc"] * ")"),
    y = expression("UK Biobank internal residual AF effect (" * beta[" res, UKB"] * ")")
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    panel.grid.major = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

fig3 <- (p3a / p3b) +
  plot_layout(heights = c(1.25, 1.0)) +
  plot_annotation(tag_levels = "a")
save_fig(fig3, "Fig3_GWAS_by_Subtraction_Miami", 11.4, 8.8)

# ==============================================================================
# FIGURE 4: Variant Decomposition (427 Loci + Bootstrap CIs + 6-Trait Q_SNP Forest)
# ==============================================================================
cat("Building Fig 4...\n")
loci_ci <- fread(file.path(RES, "v31_427_loci_master.tsv"))
qsnp3   <- fread(file.path(RES, "v31_qsnp_multimodel_sensitivity.tsv"))

loci_ci[, sgn := ifelse(beta_total >= 0, 1, -1)]
loci_ci[, b_dir_or := beta_direct * sgn]
loci_ci[, b_ind_or := beta_indirect * sgn]

cat_map <- c(
  "Substantial adiposity-associated (>50%)" = "Substantial adiposity-associated (>50%, n = 3)",
  "Partial adiposity-associated (20-50%)"   = "Partial adiposity-associated (20–50%, n = 10)",
  "Shared concordant"                       = "Shared concordant (n = 26; 6 ≥20%)",
  "Adiposity-independent"                   = "Not meeting adiposity criteria (n = 378)",
  "Discordant / antagonistic"               = "Discordant / antagonistic (n = 10)"
)
loci_ci[, cat_lbl := factor(cat_map[stat_stratum], levels = unname(cat_map))]

cat_cols <- c(
  "Substantial adiposity-associated (>50%, n = 3)"  = "#C83E37",
  "Partial adiposity-associated (20–50%, n = 10)"   = "#D9822B",
  "Shared concordant (n = 26; 6 ≥20%)"              = "#008080",
  "Not meeting adiposity criteria (n = 378)"        = "#9AA5B1",
  "Discordant / antagonistic (n = 10)"              = "#8E44AD"
)

lbl_4a <- loci_ci[nearest_gene %in% c("FTO", "GNPDA2", "TMEM18", "NRXN3", "SNRPC", "PITX2", "ZFHX3", "PRRX1", "TTN"),
                  .SD[which.max(abs(beta_total))], by = nearest_gene]

p4a <- ggplot(loci_ci, aes(x = b_dir_or, y = b_ind_or, colour = cat_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_point(aes(size = stat_stratum %in% c("Substantial adiposity-associated (>50%)", "Partial adiposity-associated (20-50%)")),
             alpha = 0.85, show.legend = c(size = FALSE, colour = TRUE)) +
  scale_size_manual(values = c("FALSE" = 1.6, "TRUE" = 2.6)) +
  geom_text_repel(
    data = lbl_4a, aes(label = nearest_gene),
    size = 2.55, fontface = "bold.italic", colour = "#111111",
    box.padding = 0.32, point.padding = 0.22, min.segment.length = 0,
    segment.colour = "#555555", segment.size = 0.28, max.overlaps = Inf, seed = 42
  ) +
  scale_colour_manual(values = cat_cols, name = "Decomposition stratum") +
  labs(
    title = "Direct vs adiposity-associated effects across 427 AF lead loci",
    subtitle = "Oriented to AF risk allele; among 378 not meeting Bonferroni criteria: 111 P < 0.05, 75 BH-FDR < 0.05",
    x = expression("Direct residual AF effect (" * beta[" direct"] * ")"),
    y = expression("Adiposity-associated AF effect (" * beta[" indirect"] * ")")
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    panel.grid.major = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

# Panel B: 13 adiposity-associated loci with 95% bootstrap CIs
top13 <- loci_ci[stat_stratum %in% c("Substantial adiposity-associated (>50%)", "Partial adiposity-associated (20-50%)")][order(prop_adip_component)]
top13[, gene_lbl := paste0(nearest_gene, ifelse(Q_SNP_gws, "†", ""))]
top13[, gene_lbl := factor(gene_lbl, levels = gene_lbl)]
top13[, stratum_short := fifelse(prop_adip_component > 0.50, "Substantial (>50%, n = 3)", "Partial (20–50%, n = 10)")]

p4b <- ggplot(top13, aes(x = prop_adip_component * 100, y = gene_lbl, colour = stratum_short)) +
  geom_vline(xintercept = c(20, 50), linetype = "dashed", colour = c("#888888", "#C83E37"), linewidth = 0.4) +
  geom_errorbarh(aes(xmin = prop_ci95_lo_boot * 100, xmax = prop_ci95_hi_boot * 100), height = 0.25, linewidth = 0.55) +
  geom_point(size = 2.7) +
  geom_text(aes(x = prop_ci95_hi_boot * 100 + 2.0,
                label = sprintf("%.1f%% [%.1f–%.1f]", prop_adip_component * 100, prop_ci95_lo_boot * 100, prop_ci95_hi_boot * 100)),
            hjust = 0, size = 2.35, fontface = "bold", colour = "#111111") +
  scale_colour_manual(values = c("Substantial (>50%, n = 3)" = "#C83E37", "Partial (20–50%, n = 10)" = "#D9822B"),
                      name = "Adiposity component stratum") +
  scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 20)) +
  labs(
    title = "Adiposity-associated proportion (95% bootstrap CI)",
    subtitle = expression("Bonferroni indirect & non-Bonferroni direct " * italic(P) * "; † official userGWAS " * italic(Q)[SNP] * " " * italic(P) * " < 5 × 10"^{-8} * " (4/13)"),
    x = "Adiposity-associated AF proportion (%)",
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.x = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

# Panel C: Six-trait adiposity forest plot for the 3 Q_SNP-heterogeneous loci (FTO, TMEM18, SNRPC)
traits6 <- c("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT")
trait6_lbl <- c(BMI = "BMI", WHR = "WHR", BFpct = "Body fat %", VAT = "MRI VAT", ASAT = "MRI ASAT", GFAT = "MRI GFAT")
qs_long <- rbindlist(lapply(traits6, function(tr) {
  qsnp3[, .(
    gene = sprintf("%s (%s; M1–BMI: %.1f–%.1f%%)",
                   gene, SNP,
                   pmin(prop_M1_6trait, prop_M2a_2factor, prop_5trait_noWHR, prop_BMI_only) * 100,
                   pmax(prop_M1_6trait, prop_M2a_2factor, prop_5trait_noWHR, prop_BMI_only) * 100),
    trait = factor(trait6_lbl[tr], levels = rev(trait6_lbl[traits6])),
    beta = get(paste0("beta_", tr)),
    se   = get(paste0("se_", tr)),
    p    = get(paste0("p_", tr))
  )]
}))
qs_long[, ci_lo := beta - 1.96 * se]
qs_long[, ci_hi := beta + 1.96 * se]
qs_long[, sig := fifelse(p < 5e-8, "P < 5 × 10⁻⁸", fifelse(p < 0.05, "P < 0.05", "P ≥ 0.05"))]
qs_long[, sig := factor(sig, levels = c("P < 5 × 10⁻⁸", "P < 0.05", "P ≥ 0.05"))]

p4c <- ggplot(qs_long, aes(x = beta, y = trait, colour = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.22, linewidth = 0.55) +
  geom_point(size = 2.4) +
  facet_wrap(~ gene, ncol = 4) +
  scale_colour_manual(values = c("P < 5 × 10⁻⁸" = "#C83E37", "P < 0.05" = "#008080", "P ≥ 0.05" = "#95A5A6"),
                      name = "Single-trait GWAS significance") +
  labs(
    title = expression("Six-trait adiposity effect profiles of all four official " * italic(Q)[SNP] * "-heterogeneous loci (four-model sensitivity)"),
    subtitle = "Facet headers show adiposity-associated proportion range across M1, M2a, 5-trait (excl. WHR), and BMI-only models",
    x = expression("Standardised effect on adiposity trait (" * beta * " ± 95% CI)"),
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

fig4 <- ((p4a | p4b) / p4c) +
  plot_layout(heights = c(1.25, 0.85)) +
  plot_annotation(tag_levels = "a")
save_fig(fig4, "Fig4_Variant_Mediation_Landscape", 13.0, 9.8)

# ==============================================================================
# FIGURE 5: 7-Tissue GTEx Cross-Tissue Coloc Heatmap + Cross-Ancestry + Drug + Pathway
# ==============================================================================
cat("Building Fig 5...\n")
ts_v31 <- fromJSON(file.path(RES, "v31_tissue_specificity_summary.json"))
pt_dt  <- as.data.table(ts_v31$per_tissue_unified)
ct_enr <- rbind(
  pt_dt[, .(tissue, domain, gwas_stream = "Raw_AF",           n_coloc_080 = raw_hits_080,  n_pairs = n_pairs_tested, rate_coloc_080_pct = 100 * raw_hits_080  / n_pairs_tested)],
  pt_dt[, .(tissue, domain, gwas_stream = "Residual_AF",      n_coloc_080 = res_hits_080,  n_pairs = n_pairs_tested, rate_coloc_080_pct = 100 * res_hits_080  / n_pairs_tested)],
  pt_dt[, .(tissue, domain, gwas_stream = "Common_Adiposity", n_coloc_080 = adip_hits_080, n_pairs = n_pairs_tested, rate_coloc_080_pct = 100 * adip_hits_080 / n_pairs_tested)]
)
coloc_all <- fread(file.path(RES, "phase2_laa_coloc_all_500kb.csv"))
setnames(coloc_all, "PP.H4", "PPH4")
coloc_all <- coloc_all[n_snps >= 20]
drug_dt  <- fread(file.path(RES, "phase2b_druggability.csv"))
pw_dt    <- fread(file.path(RES, "phase2b_pathways.csv"))

tissue_lbl <- c(
  Heart_Atrial_Appendage   = "Heart: Atrial Appendage (n=372)",
  Heart_Left_Ventricle     = "Heart: Left Ventricle (n=382)",
  Adipose_Subcutaneous     = "Adipose: Subcutaneous (n=581)",
  Adipose_Visceral_Omentum = "Adipose: Visceral Omentum (n=469)",
  Brain_Hypothalamus       = "Brain: Hypothalamus (n=170)",
  Artery_Aorta             = "Artery: Aorta (n=387)",
  Muscle_Skeletal          = "Muscle: Skeletal (n=702)"
)
stream_lbl <- c(
  Raw_AF           = "Raw AF",
  Residual_AF      = "Residual AF",
  Common_Adiposity = "Common adiposity"
)
ct_enr[, t_lbl := factor(tissue_lbl[tissue], levels = rev(unname(tissue_lbl)))]
ct_enr[, s_lbl := factor(stream_lbl[gwas_stream], levels = c("Raw AF", "Residual AF", "Common adiposity"))]
ct_enr[, cell_txt := sprintf("%d\n(%.2f%%)", n_coloc_080, floor(rate_coloc_080_pct * 100 + 0.5 + 1e-9) / 100)]

p5a <- ggplot(ct_enr, aes(x = s_lbl, y = t_lbl, fill = rate_coloc_080_pct)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = cell_txt, colour = rate_coloc_080_pct > 1.25), size = 2.65, fontface = "bold") +
  scale_colour_manual(values = c("FALSE" = "#111111", "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = "#F4F6F9", high = "#1B4F72", name = "eGene coloc rate (%, PP.H4 ≥ 0.80)") +
  geom_hline(yintercept = c(2.5, 5.5), colour = "#222222", linewidth = 0.6, linetype = "dashed") +
  labs(
    title = "Seven-tissue GTEx v8 colocalisation (43 LD-independent loci)",
    subtitle = sprintf("Unified paired denominator (5,458 tuples; PP.H4 ≥ 0.80):\nLocus-clustered DiD = %+.3f (95%% boot CI [%+.3f, %+.3f]), perm P = %.3f",
                       ts_v31$contrast_PP_H4_080$residual_vs_adiposity$locus_DiD_obs,
                       ts_v31$contrast_PP_H4_080$residual_vs_adiposity$locus_DiD_boot_ci95[1],
                       ts_v31$contrast_PP_H4_080$residual_vs_adiposity$locus_DiD_boot_ci95[2],
                       ts_v31$contrast_PP_H4_080$residual_vs_adiposity$locus_DiD_perm_p_twosided),
    x = NULL, y = NULL
  ) +
  theme_nat(9) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.key.width = unit(1.3, "cm"),
    legend.key.height = unit(0.28, "cm")
  )

# Panel B: Cross-ancestry LAA cis-eQTL support (EUR CTSN vs EAS Harbin; EUR AF GWAS)
ctsn_max <- coloc_all[cohort == "CTSN_EUR" & trait == "Adiposity_independent_AF",
                      .(pph4_eur = max(PPH4, na.rm = TRUE), gene_name = gene_name[which.max(PPH4)],
                        same_eur = same_dir_AF_expr[which.max(PPH4)]), by = ensg_base]
harb_max <- coloc_all[cohort == "Harbin_EAS" & trait == "Adiposity_independent_AF",
                      .(pph4_eas = max(PPH4, na.rm = TRUE),
                        same_eas = same_dir_AF_expr[which.max(PPH4)]), by = ensg_base]
xanc <- merge(ctsn_max, harb_max, by = "ensg_base")
xanc[, rep_both := pph4_eur >= 0.80 & pph4_eas >= 0.80]
xanc[, tier := fifelse(rep_both, "Cross-ancestry LAA eQTL support (n = 6)",
                fifelse(pph4_eur >= 0.80, "EUR CTSN only (PP.H4 ≥ 0.80)",
                 fifelse(pph4_eas >= 0.80, "EAS Harbin only (PP.H4 ≥ 0.80; 31 hits)", "Below threshold")))]
xanc[, tier := factor(tier, levels = c(
  "Cross-ancestry LAA eQTL support (n = 6)",
  "EUR CTSN only (PP.H4 ≥ 0.80)",
  "EAS Harbin only (PP.H4 ≥ 0.80; 31 hits)",
  "Below threshold"
))]

xanc_rep <- copy(xanc[rep_both == TRUE])
xanc_rep[, c("nx", "ny") := .(-0.16, -0.05)]
xanc_rep[gene_name == "LINC01629",   c("nx", "ny") := .(-0.48,  0.08)]
xanc_rep[gene_name == "RP11-7F17.1", c("nx", "ny") := .(-0.26,  0.02)]
xanc_rep[gene_name == "GNB4",        c("nx", "ny") := .(-0.12,  0.08)]
xanc_rep[gene_name == "SPON1",       c("nx", "ny") := .(-0.24, -0.08)]
xanc_rep[gene_name == "SPATS2L",     c("nx", "ny") := .(-0.18, -0.14)]
xanc_rep[gene_name == "MYOZ1",       c("nx", "ny") := .(-0.28, -0.25)]

p5b <- ggplot(xanc, aes(x = pph4_eur, y = pph4_eas, colour = tier)) +
  geom_vline(xintercept = 0.80, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_hline(yintercept = 0.80, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_point(aes(size = rep_both), alpha = 0.8, show.legend = c(size = FALSE, colour = TRUE)) +
  scale_size_manual(values = c("FALSE" = 1.5, "TRUE" = 3.0)) +
  geom_text_repel(
    data = xanc_rep, aes(label = gene_name),
    size = 2.6, fontface = "bold.italic", colour = "#8B1E3F",
    nudge_x = xanc_rep$nx, nudge_y = xanc_rep$ny,
    force = 6.0, box.padding = 0.65, point.padding = 0.35,
    min.segment.length = 0, segment.colour = "#8B1E3F", segment.size = 0.3, max.overlaps = Inf, seed = 77
  ) +
  scale_colour_manual(values = c(
    "Cross-ancestry LAA eQTL support (n = 6)" = "#C83E37",
    "EUR CTSN only (PP.H4 ≥ 0.80)"               = "#1B4F72",
    "EAS Harbin only (PP.H4 ≥ 0.80; 31 hits)"    = "#008080",
    "Below threshold"                            = "#CBD2D9"
  ), name = "LAA cis-eQTL colocalisation (≥20 SNPs)") +
  scale_x_continuous(limits = c(0, 1.06), breaks = seq(0, 1.0, 0.2)) +
  scale_y_continuous(limits = c(0, 1.13), breaks = seq(0, 1.0, 0.2)) +
  labs(
    title = "Cross-ancestry LAA eQTL support for residual AF signals",
    subtitle = "6/6 EUR AF–EAS LAA eQTL supported genes (79–227 SNPs; concordant direction)",
    x = "EUR CTSN PP.H4 (n = 62)",
    y = "EAS Harbin PP.H4 (n = 65)"
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    panel.grid.major = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

# Panel C: Hypothesis-generating target tractability (Open Targets v4)
drug_dt[, grp_lbl := fifelse(gene_group == "Intrinsic_AF_LAA_PC", "Residual AF LAA\nprotein-coding (n = 28)",
                      "Adiposity-associated AF\n+ PPARG sentinel (n = 14)")]
drug_dt[, bucket_lbl := factor(
  fifelse(best_tractability == "Approved_Drug", "Approved drug (Phase 4)",
   fifelse(best_tractability == "Clinical_Precedence", "Clinical precedence (Phase 1–3)",
    fifelse(best_tractability == "Discovery_Precedence", "Discovery precedence",
     fifelse(best_tractability == "Predicted_Tractable", "Predicted tractable", "No current evidence")))),
  levels = c("Approved drug (Phase 4)", "Clinical precedence (Phase 1–3)", "Discovery precedence", "Predicted tractable", "No current evidence")
)]
tract_sum <- drug_dt[, .N, by = .(grp_lbl, bucket_lbl)]

p5c <- ggplot(tract_sum, aes(x = grp_lbl, y = N, fill = bucket_lbl)) +
  geom_col(width = 0.56, colour = "white", linewidth = 0.4) +
  geom_text(aes(label = as.character(N)), position = position_stack(vjust = 0.5),
            size = 2.55, fontface = "bold", colour = "white") +
  scale_fill_manual(values = c(
    "Approved drug (Phase 4)"         = "#C83E37",
    "Clinical precedence (Phase 1–3)" = "#D9822B",
    "Discovery precedence"            = "#1B4F72",
    "Predicted tractable"             = "#5DADE2",
    "No current evidence"             = "#BDC3C7"
  ), name = "Open Targets tractability") +
  labs(
    title = "Target tractability (hypothesis generation)",
    subtitle = "Open Targets v4: IGF1R (LAA), PPARG (adiposity), FTO (Phase 2)",
    x = NULL,
    y = "Number of genes"
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

# Panel D: Pathway enrichment (g:Profiler GO:BP)
pw_int <- pw_dt[gene_set == "Purely_Intrinsic_AF_Leads" & source == "GO:BP" &
                  term_name %in% c("heart development", "cardiac muscle tissue development",
                                   "striated muscle cell development", "myofibril assembly", "muscle structure development")]
if (nrow(pw_int) < 4) pw_int <- pw_dt[gene_set == "Purely_Intrinsic_AF_Leads" & source == "GO:BP"][order(p_adj_fdr)][1:5]
pw_int <- pw_int[order(p_adj_fdr)][1:min(.N, 5)]
pw_int[, axis_grp := "Residual AF loci"]

pw_adp <- pw_dt[gene_set == "Adiposity_Factor_Leads" & source == "GO:BP" &
                  term_name %in% c("nervous system development", "neurogenesis", "neuron differentiation",
                                   "generation of neurons", "central nervous system development", "synapse organization")]
if (nrow(pw_adp) < 4) pw_adp <- pw_dt[gene_set == "Adiposity_Factor_Leads" & source == "GO:BP"][order(p_adj_fdr)][1:5]
pw_adp <- pw_adp[order(p_adj_fdr)][1:min(.N, 5)]
pw_adp[, axis_grp := "Common adiposity loci"]

pw_plot <- rbind(pw_int, pw_adp)
pw_plot[, mlog10_fdr := -log10(p_adj_fdr)]
pw_plot[, term_clean := tools::toTitleCase(term_name)]
pw_plot[, term_clean := ifelse(nchar(term_clean) > 34, paste0(substr(term_clean, 1, 32), "..."), term_clean)]
pw_plot <- pw_plot[order(axis_grp, mlog10_fdr)]
pw_plot[, term_clean := factor(term_clean, levels = unique(term_clean))]

p5d <- ggplot(pw_plot, aes(x = mlog10_fdr, y = term_clean, fill = axis_grp)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(x = mlog10_fdr + 0.5, label = sprintf("n=%d", intersection_size)), hjust = 0, size = 2.55, colour = "#222222") +
  facet_grid(axis_grp ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("Residual AF loci" = "#1B4F72", "Common adiposity loci" = "#C83E37"), guide = "none") +
  scale_x_continuous(limits = c(0, max(pw_plot$mlog10_fdr) * 1.36)) +
  labs(
    title = "Pathway enrichment (g:Profiler GO:BP)",
    subtitle = "Cardiac structural/muscle vs central neurodevelopmental terms",
    x = expression("−log"[10] * "(FDR-adjusted " * italic(P) * ")"),
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    strip.text.y = element_text(angle = 0, hjust = 0),
    panel.grid.major.x = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

fig5 <- ((p5a | p5b) / (p5c | p5d)) +
  plot_layout(heights = c(1.08, 1.0)) +
  plot_annotation(tag_levels = "a")
save_fig(fig5, "Fig5_Cross_Tissue_Coloc_Druggability", 13.0, 9.8)

# ==============================================================================
# FIGURE 6: FAM13B & HIVEP3 Unified-SNP-Set Cross-Cohort Regional Colocalisation
# ==============================================================================
cat("Building Fig 6 (v3.1 unified SNP set with UKB raw & residual tracks)...\n")
fam_uni <- fread(file.path(RES, "v31_region_FAM13B_unified.tsv"))
hiv_uni <- fread(file.path(RES, "v31_region_HIVEP3_unified.tsv"))
col_uni <- fread(file.path(RES, "v31_fam13b_unified_coloc.tsv"))

make_unified_tracks <- function(dt, gene_sym, chr_lbl, subtitle_txt, lead_snps_hl) {
  d <- copy(dt)
  d[, mb := BP / 1e6]
  d[, r2_bin := cut(pmin(1, pmax(0, ifelse(is.na(r2_to_disc_res_lead), 0, r2_to_disc_res_lead))),
                    breaks = c(-0.01, 0.2, 0.4, 0.6, 0.8, 1.01),
                    labels = c("0.0–0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "0.8–1.0"))]
  trk_lvls <- c("Discovery Raw AF", "Discovery Residual AF", "UKB Raw AF", "UKB Residual AF", "CTSN LAA cis-eQTL", "GTEx v8 HAA cis-eQTL")
  tracks <- rbind(
    d[, .(SNP, mb, r2_bin, track = trk_lvls[1], mlogp = -log10(pmax(p_disc_raw,  1e-300)))],
    d[, .(SNP, mb, r2_bin, track = trk_lvls[2], mlogp = -log10(pmax(p_disc_res,  1e-300)))],
    d[, .(SNP, mb, r2_bin, track = trk_lvls[3], mlogp = -log10(pmax(p_ukb_raw,   1e-300)))],
    d[, .(SNP, mb, r2_bin, track = trk_lvls[4], mlogp = -log10(pmax(p_ukb_res,   1e-300)))],
    d[, .(SNP, mb, r2_bin, track = trk_lvls[5], mlogp = -log10(pmax(eqtl_ctsn_p, 1e-300)))],
    d[, .(SNP, mb, r2_bin, track = trk_lvls[6], mlogp = -log10(pmax(eqtl_gtex_p, 1e-300)))]
  )
  tracks[, track := factor(track, levels = trk_lvls)]
  hl <- tracks[SNP %in% lead_snps_hl]

  ggplot(tracks, aes(x = mb, y = mlogp, colour = r2_bin)) +
    geom_point(size = 1.35, alpha = 0.88) +
    geom_point(data = hl, shape = 18, size = 2.8, colour = "#8B008B") +
    geom_text_repel(
      data = hl, aes(label = SNP), colour = "#111111", size = 2.2, fontface = "bold",
      box.padding = 0.22, point.padding = 0.18, min.segment.length = 0,
      segment.colour = "#555555", segment.size = 0.25, max.overlaps = Inf, seed = 10
    ) +
    facet_wrap(~ track, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = c(
      "0.0–0.2" = "#355C7D",
      "0.2–0.4" = "#5DADE2",
      "0.4–0.6" = "#52BE80",
      "0.6–0.8" = "#F39C12",
      "0.8–1.0" = "#C83E37"
    ), name = expression("LD " * italic(r)^2 * " to discovery residual lead")) +
    labs(
      title = bquote(italic(.(gene_sym)) ~ "unified-SNP-set cross-cohort tracks (" * .(chr_lbl) * ")"),
      subtitle = subtitle_txt,
      x = paste0("Position on ", chr_lbl, " (Mb, GRCh38)"),
      y = expression("−log"[10] * "(" * italic(P) * ")")
    ) +
    theme_nat(8.4) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(size = 7.6, face = "bold"),
      panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = 0.3)
    )
}

make_unified_bar <- function(gene_sym, n_snps_lbl) {
  sub <- copy(col_uni[gene == gene_sym])
  g_lvls <- c("Discovery_Raw", "Discovery_Residual", "UKB_Raw", "UKB_Residual")
  g_lbls <- c("Discovery\nRaw AF", "Discovery\nResidual AF", "UKB\nRaw AF", "UKB\nResidual AF")
  sub[, gwas_f := factor(gwas_stream, levels = g_lvls, labels = g_lbls)]
  sub[, eqtl_f := factor(eqtl_dataset, levels = c("CTSN_LAA", "GTEx_HAA"), labels = c("CTSN LAA eQTL", "GTEx v8 HAA eQTL"))]

  ggplot(sub, aes(x = gwas_f, y = PP_H4_p12_1e5, fill = eqtl_f)) +
    geom_hline(yintercept = 0.80, linetype = "dashed", colour = "#C83E37", linewidth = 0.45) +
    geom_col(position = position_dodge(width = 0.72), width = 0.65, colour = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.3f", PP_H4_p12_1e5)),
              position = position_dodge(width = 0.72), vjust = -0.35, size = 2.4, fontface = "bold", colour = "#111111") +
    scale_fill_manual(values = c("CTSN LAA eQTL" = "#1B4F72", "GTEx v8 HAA eQTL" = "#008080"), name = "Atrial eQTL dataset") +
    scale_y_continuous(limits = c(0, 1.14), breaks = seq(0, 1, 0.2)) +
    labs(
      title = bquote(italic(.(gene_sym)) ~ "unified-set PP.H4 (" * .(n_snps_lbl) * "; p12 = 10"^{-5} * ")"),
      subtitle = "Identical SNP set across Discovery, UKB, CTSN, and GTEx HAA",
      x = NULL,
      y = "Colocalisation PP.H4"
    ) +
    theme_nat(8.4) +
    theme(
      legend.position = "bottom",
      panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = 0.3)
    )
}

p6a <- make_unified_tracks(
  fam_uni, "FAM13B", "chr5q31",
  "104 unified SNPs: Discovery flips rs6864727 → rs3756687 (r² = 0.41); UKB retains rs6864727 (Z = 10.84 vs 9.73)",
  c("rs6864727", "rs3756687", "rs7722600")
)
p6c <- make_unified_tracks(
  hiv_uni, "HIVEP3", "chr1p34",
  "68 unified SNPs: Discovery CTSN 0.470 → 0.871; GTEx HAA 0.048; UKB underpowered (0.9% power at 5 × 10⁻⁸, PP.H4 ≤ 0.002)",
  c("rs2154319", "rs12035913", "rs2363810")
)
p6b <- make_unified_bar("FAM13B", "n = 104 SNPs")
p6d <- make_unified_bar("HIVEP3", "n = 68 SNPs")

fig6 <- ((p6a | p6c) / (p6b | p6d)) +
  plot_layout(heights = c(2.15, 0.85)) +
  plot_annotation(tag_levels = "a")
save_fig(fig6, "Fig6_FAM13B_HIVEP3_Regional_Coloc", 13.4, 12.2)

cat("ALL_6_FIGURES_V31_SUCCESS\n")
