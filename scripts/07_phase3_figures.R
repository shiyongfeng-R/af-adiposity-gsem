#!/usr/bin/env Rscript
# ==============================================================================
# Publication-Grade Main Figures 1-5 (v2.0 Major Revision; 100% R / ggplot2)
# ==============================================================================
.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(RColorBrewer)
})

BASE <- "/workspace/af_adiposity_gsem"
RES  <- file.path(BASE, "results")
PREP <- file.path(BASE, "prepped")
FIG  <- file.path(BASE, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

theme_nat <- function(base_size = 9.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 0.8, hjust = 0, colour = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 1.0, hjust = 0, colour = "#444444", margin = margin(b = 6)),
      axis.title = element_text(face = "bold", size = base_size - 0.2, colour = "#1A1A1A"),
      axis.text = element_text(size = base_size - 0.8, colour = "#222222"),
      axis.line = element_line(colour = "#222222", linewidth = 0.45),
      axis.ticks = element_line(colour = "#222222", linewidth = 0.4),
      legend.title = element_text(face = "bold", size = base_size - 0.6),
      legend.text = element_text(size = base_size - 0.9),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F0F3F7", colour = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.9, colour = "#1A1A1A"),
      plot.tag = element_text(face = "bold", size = base_size + 3, colour = "#111111"),
      plot.margin = margin(8, 14, 8, 10)
    )
}

save_fig <- function(plot_obj, stem, width, height) {
  pdf_path <- file.path(FIG, paste0(stem, ".pdf"))
  png_path <- file.path(FIG, paste0(stem, ".png"))
  ggsave(pdf_path, plot = plot_obj, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot = plot_obj, width = width, height = height, units = "in", dpi = 300, bg = "white")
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
  AF_UKB     = "UKB AF (0% overlap)",
  AF_FinnGen = "FinnGen R13 AF (sens.)"
)
trait_short <- c(
  BMI        = "BMI",
  WHR        = "WHR",
  BFpct      = "Body fat %",
  VAT        = "MRI VAT",
  ASAT       = "MRI ASAT",
  GFAT       = "MRI GFAT",
  AF_Yuan    = "Discovery AF",
  AF_UKB     = "UKB AF (0%)",
  AF_FinnGen = "FinnGen (sens.)"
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
rg_df[, star := fifelse(trait == trait2, "",
                 fifelse(pval < 0.001 / 36, "***",
                  fifelse(pval < 0.01, "**",
                   fifelse(pval < 0.05, "*", ""))))]
rg_df[, lbl := fifelse(trait == trait2, "1.00", sprintf("%.2f%s", rg, star))]
rg_df[, txt_col := fifelse(abs(rg) > 0.62, "white", "#1A1A1A")]

p1a <- ggplot(rg_df, aes(x = t1, y = t2, fill = rg)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lbl, colour = txt_col), size = 2.45, fontface = "bold", show.legend = FALSE) +
  scale_colour_identity() +
  scale_fill_gradientn(
    colours = c("#2166AC", "#F7F7F7", "#F4A582", "#B2182B"),
    values  = rescale(c(-0.2, 0, 0.5, 1.0)),
    limits  = c(-0.2, 1.0),
    name    = expression("LDSC " * italic(r)[g])
  ) +
  labs(
    title = "Genetic correlation matrix across 6 adiposity and 3 AF GWAS",
    subtitle = "9-trait multivariate LDSC (GRCh38 HapMap3; *** Bonferroni P < 2.8e-5)",
    x = NULL, y = NULL
  ) +
  coord_fixed() +
  theme_nat(9) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right",
    legend.key.height = unit(1.1, "cm")
  )

h2_dt[, trait_lbl := factor(trait_labels[trait], levels = rev(trait_labels[trait_order]))]
h2_dt[, grp := fifelse(trait %in% c("AF_Yuan", "AF_UKB", "AF_FinnGen"), "Atrial fibrillation (liability)",
                fifelse(trait %in% c("VAT", "ASAT", "GFAT"), "MRI fat depots", "Anthropometric adiposity"))]
h2_dt[, grp := factor(grp, levels = c("Anthropometric adiposity", "MRI fat depots", "Atrial fibrillation (liability)"))]
h2_dt[, h2 := as.numeric(h2_in_S_diag)]
h2_dt[, h2_se := as.numeric(h2_in_S_se)]
h2_dt[, h2_Z := h2 / h2_se]
h2_dt[, ci_lo := pmax(0, h2 - 1.96 * h2_se)]
h2_dt[, ci_hi := h2 + 1.96 * h2_se]
h2_dt[, z_lbl := sprintf("h²=%.3f (Z=%.1f)", h2, h2_Z)]

grp_cols <- c(
  "Anthropometric adiposity" = "#1B4F72",
  "MRI fat depots" = "#008080",
  "Atrial fibrillation (liability)" = "#C83E37"
)

p1b <- ggplot(h2_dt, aes(x = h2, y = trait_lbl, fill = grp)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.22, linewidth = 0.45, colour = "#222222") +
  geom_text(aes(x = ci_hi + 0.006, label = z_lbl), hjust = 0, size = 2.45, colour = "#1A1A1A") +
  scale_fill_manual(values = grp_cols, name = "Trait domain") +
  scale_x_continuous(limits = c(0, 0.405), breaks = seq(0, 0.35, 0.05), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "SNP-based heritability across 9 traits",
    subtitle = "All traits strongly powered (LDSC h² Z = 11.8-34.4); UKB AF = 0% overlap",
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
# FIGURE 2: Genomic SEM Decomposition + adjBMI MRI Sensitivity + CFA Loadings
# ==============================================================================
cat("Building Fig 2...\n")
struct9 <- fread(file.path(RES, "phase1_structural_summary_9traits.csv"))
mv_yuan <- fread(file.path(RES, "phase1b_adjbmi_mvreg_AF_Yuan.csv"))
mv_ukb  <- fread(file.path(RES, "phase1b_adjbmi_mvreg_AF_UKB.csv"))
cfa_m1  <- fread(file.path(RES, "phase1_cfa_results_M1_one_factor.csv"))
cfa_m2a <- fread(file.path(RES, "phase1_cfa_results_M2a_central_vs_subcut.csv"))

reg_m12 <- struct9[, .(
  model = fifelse(model == "M1_one_factor",
                  "M1: Common adiposity (R² = 6.87% disc. / 6.55% UKB)",
                  "M2a: Unadjusted depots (r = 0.926; Wald P = 0.155 / 0.656)"),
  predictor = fifelse(predictor == "Adiposity", "Common adiposity",
               fifelse(predictor == "Central", "Central / visceral", "Subcutaneous / peripheral")),
  outcome = outcome,
  beta = as.numeric(beta_std),
  se = as.numeric(se_std),
  p = as.numeric(p)
)]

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

reg_df <- rbind(reg_m12, reg_adj)
reg_df[, model := factor(model, levels = c(
  "M1: Common adiposity (R² = 6.87% disc. / 6.55% UKB)",
  "M2a: Unadjusted depots (r = 0.926; Wald P = 0.155 / 0.656)",
  "Agrawal 2022 BMI+height-adjusted MRI (R² = 0.48% / 0.76%)"
))]
reg_df[, outcome_lbl := factor(
  fifelse(outcome == "AF_Yuan", "Discovery AF (Yuan 2025, EUR no-UKB)",
   fifelse(outcome == "AF_UKB", "Primary replication AF (UKB EUR, 0% overlap)",
           "Sensitivity AF (FinnGen R13, non-independent)")),
  levels = c("Discovery AF (Yuan 2025, EUR no-UKB)",
             "Primary replication AF (UKB EUR, 0% overlap)",
             "Sensitivity AF (FinnGen R13, non-independent)")
)]
pred_levels <- rev(c(
  "Common adiposity",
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
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.20, linewidth = 0.6,
                 position = position_dodge(width = 0.68)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.68)) +
  geom_text(aes(x = pmax(ci_hi, beta) + 0.02, label = est_lbl),
            position = position_dodge(width = 0.68), hjust = 0, size = 2.25, fontface = "bold", show.legend = FALSE) +
  facet_wrap(~ model, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c(
    "Discovery AF (Yuan 2025, EUR no-UKB)" = "#1B365D",
    "Primary replication AF (UKB EUR, 0% overlap)" = "#008080",
    "Sensitivity AF (FinnGen R13, non-independent)" = "#C83E37"
  ), name = "AF cohort") +
  scale_shape_manual(values = c(16, 15, 17), name = "AF cohort") +
  scale_x_continuous(limits = c(-0.36, 1.05), breaks = seq(-0.2, 0.8, 0.2)) +
  labs(
    title = "Common adiposity vs depot-specific genetic effects on AF",
    subtitle = "Shared risk is driven by overall adiposity; BMI+height-adjusted MRI depots are null",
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
  geom_text(aes(x = ci_hi + 0.018, label = sprintf("%.2f", loading)), hjust = 0, size = 2.6, fontface = "bold", colour = "#111111") +
  facet_wrap(~ model, ncol = 1) +
  scale_fill_manual(values = fac_cols, name = "Latent factor") +
  scale_x_continuous(limits = c(0, 1.18), breaks = seq(0, 1.0, 0.2)) +
  labs(
    title = "Standardised CFA factor loadings (6 traits)",
    subtitle = "High collinearity in M2a (r = 0.926, SE = 0.014); zero Heywood cases",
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
  plot_layout(widths = c(1.22, 0.95)) +
  plot_annotation(tag_levels = "a")
save_fig(fig2, "Fig2_GenomicSEM_Depot_Decomposition", 13.0, 7.6)

# ==============================================================================
# FIGURE 3: GWAS-by-Subtraction Mirrored Miami Plot + UKB EUR 0%-Overlap Replication
# ==============================================================================
cat("Building Fig 3...\n")
gw_int  <- fread(file.path(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"), select = c("SNP", "CHR", "BP", "P"))
gw_adip <- fread(file.path(RES, "gwas_Adiposity_Factor_hm3.tsv.gz"), select = c("SNP", "CHR", "BP", "P"))

chr_len <- gw_int[, .(max_bp = max(as.numeric(BP))), by = CHR][order(CHR)]
chr_len[, offset := c(0, cumsum(head(max_bp, -1)) + seq_len(.N - 1) * 2.5e7)]
chr_len[, center := offset + max_bp / 2]
x_max <- max(chr_len$offset + chr_len$max_bp)

prep_miami <- function(dt, sign_dir, cap_mlog10 = 40) {
  d <- merge(dt, chr_len[, .(CHR, offset)], by = "CHR")
  d[, mlog10p := -log10(pmax(P, 1e-300))]
  keep_sig <- d[mlog10p >= 2.0]
  set.seed(42)
  keep_bg  <- d[mlog10p < 2.0][sample(.N, min(.N, 45000))]
  out <- rbind(keep_sig, keep_bg)
  out[, pos := as.numeric(BP) + offset]
  out[, y := sign_dir * pmin(mlog10p, cap_mlog10)]
  out[, chr_grp := fifelse(CHR %% 2 == 1, "odd", "even")]
  out
}

top_dt <- prep_miami(gw_int,  +1, cap_mlog10 = 40)
bot_dt <- prep_miami(gw_adip, -1, cap_mlog10 = 40)
top_dt[, col_key := fifelse(chr_grp == "odd", "top_odd", "top_even")]
bot_dt[, col_key := fifelse(chr_grp == "odd", "bot_odd", "bot_even")]
miami_dt <- rbind(top_dt, bot_dt)

med_all    <- fread(file.path(RES, "phase2_variant_mediation_all.csv"))
leads_int  <- fread(file.path(RES, "phase2_leads_Intrinsic_AF.csv"))
leads_adip <- fread(file.path(RES, "phase2_leads_Adiposity_Factor.csv"))

top_genes_want <- c("PITX2", "ZFHX3", "CAV1", "PRRX1", "TBX5", "TTN", "UBAP2")
top_ann <- med_all[nearest_gene %in% top_genes_want, .SD[which.min(p_direct)], by = nearest_gene]
top_ann <- merge(top_ann[, .(SNP, CHR, BP, nearest_gene, p_direct)], chr_len[, .(CHR, offset)], by = "CHR")
top_ann[, pos := as.numeric(BP) + offset]
top_ann[, y := pmin(-log10(pmax(p_direct, 1e-300)), 40)]
top_ann[, label := fifelse(nearest_gene == "UBAP2", "UBAP2 (masked)", nearest_gene)]

bot_genes_want <- c("FTO", "TMEM18", "GNPDA2", "MC4R", "PPARG")
bot_ann <- leads_adip[nearest_gene %in% bot_genes_want, .SD[which.min(P)], by = nearest_gene]
bot_ann <- merge(bot_ann[, .(SNP, CHR, BP, nearest_gene, P)], chr_len[, .(CHR, offset)], by = "CHR")
bot_ann[, pos := as.numeric(BP) + offset]
bot_ann[, y := -pmin(-log10(pmax(P, 1e-300)), 40)]
bot_ann[, label := nearest_gene]
if (!("PPARG" %in% bot_ann$nearest_gene) && ("PPARG" %in% med_all$nearest_gene)) {
  pp <- med_all[nearest_gene == "PPARG", .SD[which.min(p_adip)]]
  pp <- merge(pp[, .(SNP, CHR, BP, nearest_gene, P = p_adip)], chr_len[, .(CHR, offset)], by = "CHR")
  pp[, pos := as.numeric(BP) + offset]
  pp[, y := -pmin(-log10(pmax(P, 1e-300)), 40)]
  pp[, label := "PPARG"]
  bot_ann <- rbind(bot_ann[, .(SNP, CHR, BP, nearest_gene, P, offset, pos, y, label)], pp[, .(SNP, CHR, BP, nearest_gene, P, offset, pos, y, label)])
}

gws_thr <- -log10(5e-8)

p3a <- ggplot(miami_dt, aes(x = pos, y = y, colour = col_key)) +
  geom_point(size = 0.52, alpha = 0.72, show.legend = FALSE) +
  geom_hline(yintercept = 0, colour = "#222222", linewidth = 0.5) +
  geom_hline(yintercept = c(gws_thr, -gws_thr), linetype = "dashed", colour = "#C83E37", linewidth = 0.45) +
  geom_point(data = top_ann, aes(x = pos, y = y), inherit.aes = FALSE, colour = "#1B365D", fill = "#FFD166", shape = 21, size = 2.4, stroke = 0.6) +
  geom_point(data = bot_ann, aes(x = pos, y = y), inherit.aes = FALSE, colour = "#8B1E3F", fill = "#FFD166", shape = 21, size = 2.4, stroke = 0.6) +
  geom_text_repel(
    data = top_ann, aes(x = pos, y = y, label = label), inherit.aes = FALSE,
    size = 2.75, fontface = "bold.italic", colour = "#1B365D",
    nudge_y = 3.0, ylim = c(10, 46.5), box.padding = 0.35, point.padding = 0.2, min.segment.length = 0,
    segment.colour = "#555555", segment.size = 0.3, max.overlaps = Inf, seed = 42
  ) +
  geom_text_repel(
    data = bot_ann, aes(x = pos, y = y, label = label), inherit.aes = FALSE,
    size = 2.75, fontface = "bold.italic", colour = "#8B1E3F",
    nudge_y = -3.0, ylim = c(-46.5, -10), box.padding = 0.35, point.padding = 0.2, min.segment.length = 0,
    segment.colour = "#555555", segment.size = 0.3, max.overlaps = Inf, seed = 42
  ) +
  annotate("text", x = x_max * 0.995, y = 51, label = sprintf("Adiposity-independent AF (92.9%% of total AF h²; %d lead loci)", nrow(leads_int)), hjust = 1, size = 2.95, fontface = "bold", colour = "#1B365D") +
  annotate("text", x = x_max * 0.995, y = -51, label = sprintf("Common adiposity factor (h² Z = 41.2; %d lead loci)", nrow(leads_adip)), hjust = 1, size = 2.95, fontface = "bold", colour = "#8B1E3F") +
  scale_colour_manual(values = c(
    top_odd = "#1B4F72", top_even = "#5DADE2",
    bot_odd = "#922B21", bot_even = "#E6B0AA"
  )) +
  scale_x_continuous(
    breaks = chr_len$center,
    labels = ifelse(chr_len$CHR %in% c(1:16, 18, 20, 22), as.character(chr_len$CHR), ""),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_y_continuous(
    limits = c(-54, 54),
    breaks = c(-40, -30, -20, -10, 0, 10, 20, 30, 40),
    labels = c("40+", "30", "20", "10", "0", "10", "20", "30", "40+")
  ) +
  labs(
    title = "Genome-wide GWAS-by-subtraction decomposition of AF across 1,127,630 HapMap3 SNPs",
    subtitle = expression("Orthogonal verification: " * italic(r)[g] * "(Common adiposity, Adiposity-independent AF) = −0.024 (P = 0.084); y-axis capped at −log"[10] * "(P) = 40"),
    x = "Chromosome (GRCh38)",
    y = expression("−log"[10] * "(" * italic(P) * ")")
  ) +
  theme_nat(9) +
  theme(panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = 0.3))

# Panel B: Merge ALL 266 Adiposity-independent AF leads with 0%-overlap UKB EUR AF (GCST90624414)
ukb_hm3 <- fread(file.path(PREP, "hm3_AF_UKB.tsv.gz"), select = c("SNP", "A1", "A2", "BETA", "SE", "P"))
setnames(ukb_hm3, c("A1", "A2", "BETA", "SE", "P"), c("ukb_A1", "ukb_A2", "ukb_BETA", "ukb_SE", "ukb_P"))
rep_df <- merge(leads_int[, .(SNP, A1, A2, beta_direct = BETA, p_direct = P, nearest_gene)], ukb_hm3, by = "SNP")
rep_df[, ukb_beta_aligned := fifelse(A1 == ukb_A1 & A2 == ukb_A2, ukb_BETA,
                              fifelse(A1 == ukb_A2 & A2 == ukb_A1, -ukb_BETA, NA_real_))]
rep_df <- rep_df[!is.na(ukb_beta_aligned) & !is.na(ukb_P)]

n_rep_tot <- nrow(rep_df)
n_same    <- sum(sign(rep_df$beta_direct) == sign(rep_df$ukb_beta_aligned))
n_p05     <- sum(rep_df$ukb_P < 0.05 & sign(rep_df$beta_direct) == sign(rep_df$ukb_beta_aligned))
n_bonf    <- sum(rep_df$ukb_P < 0.05 / n_rep_tot & sign(rep_df$beta_direct) == sign(rep_df$ukb_beta_aligned))
r_val     <- cor(rep_df$beta_direct, rep_df$ukb_beta_aligned)

tier_lvls <- c(
  sprintf("Bonferroni P < %.1e (n = %d)", 0.05 / n_rep_tot, n_bonf),
  sprintf("Nominal P < 0.05 (n = %d)", n_p05 - n_bonf),
  sprintf("P ≥ 0.05 (n = %d)", n_rep_tot - n_p05)
)
rep_df[, rep_tier := fifelse(ukb_P < 0.05 / n_rep_tot & sign(beta_direct) == sign(ukb_beta_aligned), tier_lvls[1],
                      fifelse(ukb_P < 0.05 & sign(beta_direct) == sign(ukb_beta_aligned), tier_lvls[2], tier_lvls[3]))]
rep_df[, rep_tier := factor(rep_tier, levels = tier_lvls)]

rep_lbl_genes <- rep_df[nearest_gene %in% c("PITX2", "ZFHX3", "CAV1", "PRRX1", "TBX5", "TTN", "NEURL1"), .SD[which.max(abs(beta_direct))], by = nearest_gene]

p3b <- ggplot(rep_df, aes(x = beta_direct, y = ukb_beta_aligned, colour = rep_tier)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.4) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "#222222", fill = "#D6DBDF", linewidth = 0.55, linetype = "dotted") +
  geom_point(size = 1.85, alpha = 0.85) +
  geom_text_repel(
    data = rep_lbl_genes, aes(label = nearest_gene),
    size = 2.7, fontface = "bold.italic", colour = "#111111",
    box.padding = 0.35, point.padding = 0.25, min.segment.length = 0,
    segment.colour = "#666666", segment.size = 0.3, max.overlaps = Inf, seed = 42
  ) +
  annotate("label", x = min(rep_df$beta_direct) * 0.96, y = max(rep_df$ukb_beta_aligned) * 0.95,
           label = sprintf("0%% sample overlap (UKB EUR)\nSign concordance: %d/%d (%.1f%%)\nP < 0.05: %d/%d (%.1f%%)\nBonferroni: %d/%d (%.1f%%)\nPearson r = %.3f",
                           n_same, n_rep_tot, 100 * n_same / n_rep_tot,
                           n_p05, n_rep_tot, 100 * n_p05 / n_rep_tot,
                           n_bonf, n_rep_tot, 100 * n_bonf / n_rep_tot, r_val),
           hjust = 0, vjust = 1, size = 2.6, fill = "#F8F9FA", colour = "#111111") +
  scale_colour_manual(values = setNames(c("#1B365D", "#008080", "#95A5A6"), tier_lvls), name = "UKB EUR independent replication") +
  labs(
    title = "Primary independent replication of adiposity-independent AF loci in UK Biobank EUR (0% overlap)",
    subtitle = "All 266 matched lead variants in GCST90624414 (36,075 cases / 371,874 controls; strictly excluded from discovery)",
    x = expression("Direct adiposity-independent effect in discovery (" * beta[" direct"] * ")"),
    y = expression("UK Biobank EUR AF effect (" * beta[" UKB"] * ")")
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    panel.grid.major = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

fig3 <- (p3a / p3b) +
  plot_layout(heights = c(1.28, 1.0)) +
  plot_annotation(tag_levels = "a")
save_fig(fig3, "Fig3_GWAS_by_Subtraction_Miami", 11.4, 8.8)

# ==============================================================================
# FIGURE 4: Variant-Level Statistical Decomposition Landscape (427 AF Loci + Lollipop)
# ==============================================================================
cat("Building Fig 4...\n")
med_leads <- fread(file.path(RES, "step22_427_AF_loci_decomposition_v2.tsv"))

stratum_map <- c(
  "Adiposity-independent"                   = "Adiposity-independent (n = 378)",
  "Shared concordant"                       = "Shared concordant (n = 26)",
  "Partial adiposity-associated (20-50%)"   = "Partial adiposity-associated, 20-50% (n = 10)",
  "Substantial adiposity-associated (>50%)" = "Substantial adiposity-associated, >50% (n = 3)",
  "Discordant / antagonistic"               = "Discordant / antagonistic (n = 10)"
)
med_leads[, str_lbl := factor(stratum_map[stat_stratum], levels = unname(stratum_map))]

str_cols <- c(
  "Adiposity-independent (n = 378)"                = "#7F8C8D",
  "Shared concordant (n = 26)"                     = "#1B4F72",
  "Partial adiposity-associated, 20-50% (n = 10)"  = "#E67E22",
  "Substantial adiposity-associated, >50% (n = 3)" = "#C83E37",
  "Discordant / antagonistic (n = 10)"             = "#8E44AD"
)

extra_pts <- med_all[nearest_gene %in% c("PPARG", "UBAP2"), .(
  SNP, nearest_gene, beta_direct, beta_indirect, prop_mediated
)]
extra_pts[, lbl := fifelse(nearest_gene == "PPARG", "PPARG (sentinel)", "UBAP2 (masked)")]

lbl_genes_p4 <- c("FTO", "GNPDA2", "TMEM18", "NRXN3", "IGF1R", "HEY2", "JMJD1C", "ATP2A2", "PITX2", "ZFHX3")
ann_p4 <- med_leads[nearest_gene %in% lbl_genes_p4, .SD[which.max(abs(beta_indirect) + 0.15 * abs(beta_direct))], by = nearest_gene]

med_plot <- copy(med_leads)
med_plot[, sgn := fifelse(beta_total < 0, -1, 1)]
med_plot[, bd := beta_direct * sgn]
med_plot[, bi := beta_indirect * sgn]

ann_p4_plot <- med_plot[SNP %in% ann_p4$SNP]
extra_plot <- copy(extra_pts)
extra_plot[, sgn := fifelse((beta_direct + beta_indirect) < 0, -1, 1)]
extra_plot[, bd := beta_direct * sgn]
extra_plot[, bi := beta_indirect * sgn]

all_lbl_p4 <- rbind(
  ann_p4_plot[, .(bd, bi, label = nearest_gene, txt_col = "#111111")],
  extra_plot[,  .(bd, bi, label = lbl,          txt_col = "#6C3483")]
)
all_lbl_p4[, nx := 0]
all_lbl_p4[, ny := 0]
all_lbl_p4[label == "PPARG (sentinel)", c("nx", "ny") := .(-0.0085, 0.0005)]
all_lbl_p4[label == "HEY2",             c("nx", "ny") := .(-0.0080, -0.0006)]
all_lbl_p4[label == "UBAP2 (masked)",   c("nx", "ny") := .(-0.0095, -0.0018)]
all_lbl_p4[label == "GNPDA2",           c("nx", "ny") := .(-0.0030, 0.0014)]
all_lbl_p4[label == "IGF1R",            c("nx", "ny") := .(0.0030,  0.0018)]

p4a <- ggplot(med_plot, aes(x = bd, y = bi, colour = str_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.45) +
  geom_point(aes(size = stat_stratum != "Adiposity-independent"),
             alpha = 0.85, show.legend = c(size = FALSE, colour = TRUE)) +
  scale_size_manual(values = c("FALSE" = 1.6, "TRUE" = 2.65)) +
  geom_point(data = extra_plot, aes(x = bd, y = bi), inherit.aes = FALSE,
             shape = 23, size = 3.1, fill = "#FFD166", colour = "#111111", stroke = 0.65) +
  geom_text_repel(
    data = all_lbl_p4, aes(x = bd, y = bi, label = label), inherit.aes = FALSE,
    colour = all_lbl_p4$txt_col, size = 2.7, fontface = "bold.italic",
    nudge_x = all_lbl_p4$nx, nudge_y = all_lbl_p4$ny,
    box.padding = 0.65, point.padding = 0.35, force = 5.0, min.segment.length = 0,
    segment.colour = "#555555", segment.size = 0.32, max.overlaps = Inf, seed = 101
  ) +
  scale_colour_manual(values = str_cols, name = "Statistical decomposition stratum") +
  scale_x_continuous(expand = expansion(mult = c(0.18, 0.08))) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.12))) +
  labs(
    title = "Direct vs adiposity-associated effects across 427 AF lead loci",
    subtitle = "Oriented to AF risk-increasing allele; diamonds mark PPARG sentinel & UBAP2 masked locus",
    x = expression("Direct adiposity-independent effect (" * beta[" direct"] * ")"),
    y = expression("Adiposity-associated indirect effect (" * beta[" indirect"] * " = " * gamma * beta[" adip"] * ")")
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    panel.grid.major = element_line(colour = "#F0F0F0", linewidth = 0.3)
  ) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2.8)))

lolli <- med_leads[stat_stratum %in% c("Substantial adiposity-associated (>50%)", "Partial adiposity-associated (20-50%)"), .(
  SNP, nearest_gene, prop_adip = prop_adip_component, ukb_p, ukb_same_sign_total,
  q_gws = Q_SNP_gws, is_sentinel = FALSE
)]
pp_row <- med_all[nearest_gene == "PPARG", .(
  SNP, nearest_gene, prop_adip = prop_mediated, ukb_p = 0.3266, ukb_same_sign_total = TRUE,
  q_gws = FALSE, is_sentinel = TRUE
)][1]
lolli <- rbind(lolli, pp_row)
lolli[, pct := 100 * prop_adip]
lolli[, ukb_rep := !is.na(ukb_p) & ukb_p < 0.05 & ukb_same_sign_total]
lolli[, locus_lbl := fifelse(is_sentinel, sprintf("%s* (%s)", nearest_gene, SNP),
                      fifelse(q_gws, sprintf("%s† (%s)", nearest_gene, SNP),
                              sprintf("%s (%s)", nearest_gene, SNP)))]
lolli <- lolli[order(pct)]
lolli[, locus_lbl := factor(locus_lbl, levels = locus_lbl)]
lolli[, rep_lbl := fifelse(is_sentinel, "Sentinel locus (PPARG; 59.2%)",
                    fifelse(ukb_rep, "UKB 0%-overlap replicated (P < 0.05; 5/13)",
                            "UKB same sign, P ≥ 0.05 (8/13; 13/13 same sign)"))]

p4b <- ggplot(lolli, aes(x = pct, y = locus_lbl, colour = rep_lbl)) +
  geom_vline(xintercept = 50, linetype = "dashed", colour = "#888888", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = pct, y = locus_lbl, yend = locus_lbl), linewidth = 0.9, alpha = 0.85) +
  geom_point(size = 3.1) +
  geom_text(aes(x = pct + 1.8, label = sprintf("%.1f%%", pct)), hjust = 0, size = 2.7, fontface = "bold", colour = "#111111", show.legend = FALSE) +
  annotate("text", x = 51.5, y = 2, label = ">50% substantial\n(n = 3)", hjust = 0, vjust = 0, size = 2.45, colour = "#555555", fontface = "italic") +
  scale_colour_manual(values = c(
    "UKB 0%-overlap replicated (P < 0.05; 5/13)" = "#C83E37",
    "UKB same sign, P ≥ 0.05 (8/13; 13/13 same sign)" = "#5DADE2",
    "Sentinel locus (PPARG; 59.2%)" = "#7D3C98"
  ), name = "UKB EUR (0% overlap) replication") +
  scale_x_continuous(limits = c(0, 82), breaks = seq(0, 80, 20), labels = function(x) paste0(x, "%")) +
  labs(
    title = "Adiposity-associated component across 13 leads + PPARG*",
    subtitle = expression("3 substantial (>50%), 10 partial (20–50%); † = " * italic(Q)[SNP] * " < 5×10"^{-8} * " heterogeneity"),
    x = "Adiposity-associated component (%)",
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.justification = "left",
    axis.text.y = element_text(face = "bold", size = 8.1),
    panel.grid.major.x = element_line(colour = "#EBEBEB", linewidth = 0.3)
  )

fig4 <- (p4a | p4b) +
  plot_layout(widths = c(1.22, 1.0)) +
  plot_annotation(tag_levels = "a")
save_fig(fig4, "Fig4_Variant_Mediation_Landscape", 12.6, 6.7)

# ==============================================================================
# FIGURE 5: LAA cis-eQTL Colocalisation (>=20 SNPs), Cross-Ancestry & Druggability
# ==============================================================================
cat("Building Fig 5...\n")
coloc_all <- fread(file.path(RES, "phase2_laa_coloc_all_500kb.csv"))
setnames(coloc_all, "PP.H4", "PPH4")
coloc_all <- coloc_all[n_snps >= 20]
drug_dt   <- fread(file.path(RES, "phase2b_druggability.csv"))
pw_dt     <- fread(file.path(RES, "phase2b_pathways.csv"))

ctsn_cmp <- coloc_all[cohort == "CTSN_EUR" & trait %in% c("AF_Yuan", "Adiposity_independent_AF", "Adiposity_AF")]
ctsn_cmp[, trait_lbl := factor(
  fifelse(trait == "AF_Yuan", "Raw AF GWAS\n(51 hits; 49 genes)",
   fifelse(trait == "Adiposity_independent_AF", "Adiposity-indep. AF\n(46 hits; 45 genes)",
           "Adiposity-related AF\n(0 hits)")),
  levels = c("Raw AF GWAS\n(51 hits; 49 genes)",
             "Adiposity-indep. AF\n(46 hits; 45 genes)",
             "Adiposity-related AF\n(0 hits)")
)]
ctsn_cmp[, strong := PPH4 >= 0.80]
unmasked_pts <- ctsn_cmp[trait == "Adiposity_independent_AF" & gene_name %in% c("FAM13B", "HIVEP3")]

set.seed(42)
p5a <- ggplot(ctsn_cmp, aes(x = trait_lbl, y = PPH4, colour = strong)) +
  geom_hline(yintercept = 0.80, linetype = "dashed", colour = "#C83E37", linewidth = 0.5) +
  geom_jitter(width = 0.22, height = 0, size = 1.25, alpha = 0.55, show.legend = FALSE) +
  geom_boxplot(aes(group = trait_lbl), width = 0.35, outlier.shape = NA, fill = NA, colour = "#222222", linewidth = 0.45) +
  geom_point(data = unmasked_pts, aes(x = trait_lbl, y = PPH4), inherit.aes = FALSE,
             shape = 21, size = 3.0, fill = "#FFD166", colour = "#C83E37", stroke = 0.8) +
  geom_text_repel(
    data = unmasked_pts, aes(x = trait_lbl, y = PPH4, label = paste0(gene_name, " (new)")), inherit.aes = FALSE,
    size = 2.55, fontface = "bold.italic", colour = "#C83E37",
    nudge_x = 0.35, box.padding = 0.35, min.segment.length = 0, segment.colour = "#C83E37", seed = 42
  ) +
  annotate("text", x = 3.0, y = 0.85, label = "PP.H4 = 0.80", size = 2.5, colour = "#C83E37", fontface = "bold") +
  scale_colour_manual(values = c("FALSE" = "#AEB6BF", "TRUE" = "#1B365D")) +
  scale_y_continuous(limits = c(0, 1.07), breaks = seq(0, 1.0, 0.2)) +
  labs(
    title = "EUR LAA cis-eQTL colocalisation (≥20 SNPs)",
    subtitle = "CTSN (n = 62): 43 shared with raw AF, 2 newly unmasked, 6 attenuated",
    x = NULL,
    y = "Colocalisation posterior probability (PP.H4)"
  ) +
  theme_nat(9) +
  theme(panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = 0.3))

ctsn_max <- coloc_all[cohort == "CTSN_EUR" & trait == "Adiposity_independent_AF",
                      .(pph4_eur = max(PPH4, na.rm = TRUE), gene_name = gene_name[which.max(PPH4)],
                        same_eur = same_dir_AF_expr[which.max(PPH4)]), by = ensg_base]
harb_max <- coloc_all[cohort == "Harbin_EAS" & trait == "Adiposity_independent_AF",
                      .(pph4_eas = max(PPH4, na.rm = TRUE),
                        same_eas = same_dir_AF_expr[which.max(PPH4)]), by = ensg_base]
xanc <- merge(ctsn_max, harb_max, by = "ensg_base")
xanc[, rep_both := pph4_eur >= 0.80 & pph4_eas >= 0.80]
xanc[, tier := fifelse(rep_both, "Cross-ancestry LAA eQTL replicated (n = 6)",
                fifelse(pph4_eur >= 0.80, "EUR CTSN only (PP.H4 ≥ 0.80)",
                 fifelse(pph4_eas >= 0.80, "EAS Harbin only (PP.H4 ≥ 0.80; 31 hits)", "Below threshold")))]
xanc[, tier := factor(tier, levels = c(
  "Cross-ancestry LAA eQTL replicated (n = 6)",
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
    size = 2.65, fontface = "bold.italic", colour = "#8B1E3F",
    nudge_x = xanc_rep$nx, nudge_y = xanc_rep$ny,
    force = 6.0, box.padding = 0.65, point.padding = 0.35,
    min.segment.length = 0, segment.colour = "#8B1E3F", segment.size = 0.3, max.overlaps = Inf, seed = 77
  ) +
  scale_colour_manual(values = c(
    "Cross-ancestry LAA eQTL replicated (n = 6)" = "#C83E37",
    "EUR CTSN only (PP.H4 ≥ 0.80)" = "#1B4F72",
    "EAS Harbin only (PP.H4 ≥ 0.80; 31 hits)" = "#008080",
    "Below threshold" = "#CBD2D9"
  ), name = "LAA cis-eQTL colocalisation (≥20 SNPs)") +
  scale_x_continuous(limits = c(0, 1.06), breaks = seq(0, 1.0, 0.2)) +
  scale_y_continuous(limits = c(0, 1.13), breaks = seq(0, 1.0, 0.2)) +
  labs(
    title = "Cross-ancestry LAA eQTL replication of EUR AF signals",
    subtitle = "6/6 replicated genes (79-227 SNPs) show 100% concordant expression direction",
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

drug_dt[, grp_lbl := fifelse(gene_group == "Intrinsic_AF_LAA_PC", "Adiposity-indep. AF LAA\nprotein-coding (n = 28)",
                      "Adiposity-associated AF\n+ PPARG sentinel (n = 14)")]
drug_dt[, bucket_lbl := factor(
  fifelse(best_tractability == "Approved_Drug", "Approved drug (Phase 4)",
   fifelse(best_tractability == "Clinical_Precedence", "Clinical precedence (Phase 1-3)",
    fifelse(best_tractability == "Discovery_Precedence", "Discovery precedence",
     fifelse(best_tractability == "Predicted_Tractable", "Predicted tractable", "No current evidence")))),
  levels = c("Approved drug (Phase 4)", "Clinical precedence (Phase 1-3)", "Discovery precedence", "Predicted tractable", "No current evidence")
)]
tract_sum <- drug_dt[, .N, by = .(grp_lbl, bucket_lbl)]

p5c1 <- ggplot(tract_sum, aes(x = grp_lbl, y = N, fill = bucket_lbl)) +
  geom_col(width = 0.56, colour = "white", linewidth = 0.4) +
  geom_text(aes(label = as.character(N)), position = position_stack(vjust = 0.5),
            size = 2.55, fontface = "bold", colour = "white") +
  scale_fill_manual(values = c(
    "Approved drug (Phase 4)" = "#C83E37",
    "Clinical precedence (Phase 1-3)" = "#D9822B",
    "Discovery precedence" = "#1B4F72",
    "Predicted tractable" = "#5DADE2",
    "No current evidence" = "#BDC3C7"
  ), name = "Open Targets tractability") +
  labs(
    title = "Target druggability (Open Targets v4)",
    subtitle = "Approved: IGF1R (LAA), PPARG (adiposity); Ph2: FTO",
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

pw_int <- pw_dt[gene_set == "Purely_Intrinsic_AF_Leads" & source == "GO:BP" &
                  term_name %in% c("heart development", "cardiac muscle tissue development",
                                   "striated muscle cell development", "myofibril assembly", "muscle structure development")]
if (nrow(pw_int) < 4) pw_int <- pw_dt[gene_set == "Purely_Intrinsic_AF_Leads" & source == "GO:BP"][order(p_adj_fdr)][1:5]
pw_int <- pw_int[order(p_adj_fdr)][1:min(.N, 5)]
pw_int[, axis_grp := "Adiposity-indep. AF loci"]

pw_adp <- pw_dt[gene_set == "Adiposity_Factor_Leads" & source == "GO:BP" &
                  term_name %in% c("nervous system development", "neurogenesis", "neuron differentiation",
                                   "generation of neurons", "central nervous system development", "synapse organization")]
if (nrow(pw_adp) < 4) pw_adp <- pw_dt[gene_set == "Adiposity_Factor_Leads" & source == "GO:BP"][order(p_adj_fdr)][1:5]
pw_adp <- pw_adp[order(p_adj_fdr)][1:min(.N, 5)]
pw_adp[, axis_grp := "Common adiposity factor loci"]

pw_plot <- rbind(pw_int, pw_adp)
pw_plot[, mlog10_fdr := -log10(p_adj_fdr)]
pw_plot[, term_clean := tools::toTitleCase(term_name)]
pw_plot[, term_clean := ifelse(nchar(term_clean) > 34, paste0(substr(term_clean, 1, 32), "..."), term_clean)]
pw_plot <- pw_plot[order(axis_grp, mlog10_fdr)]
pw_plot[, term_clean := factor(term_clean, levels = unique(term_clean))]

p5c2 <- ggplot(pw_plot, aes(x = mlog10_fdr, y = term_clean, fill = axis_grp)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(x = mlog10_fdr + 0.5, label = sprintf("n=%d", intersection_size)), hjust = 0, size = 2.6, colour = "#222222") +
  facet_grid(axis_grp ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("Adiposity-indep. AF loci" = "#1B4F72", "Common adiposity factor loci" = "#C83E37"), guide = "none") +
  scale_x_continuous(limits = c(0, max(pw_plot$mlog10_fdr) * 1.36)) +
  labs(
    title = "Pathway dichotomy (g:Profiler GO:BP)",
    subtitle = "Cardiac structural/muscle vs central neurodevelopmental axes",
    x = expression("−log"[10] * "(FDR-adjusted " * italic(P) * ")"),
    y = NULL
  ) +
  theme_nat(9) +
  theme(
    strip.text.y = element_text(angle = 0, hjust = 0),
    panel.grid.major.x = element_line(colour = "#F0F0F0", linewidth = 0.3)
  )

fig5 <- ((p5a | p5b) / (p5c1 | p5c2)) +
  plot_layout(heights = c(1.05, 1.0)) +
  plot_annotation(tag_levels = "a")
save_fig(fig5, "Fig5_LAA_eQTL_Coloc_Druggability", 12.6, 9.6)

cat("ALL_5_FIGURES_SUCCESS\n")
