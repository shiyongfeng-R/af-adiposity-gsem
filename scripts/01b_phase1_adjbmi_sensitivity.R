#!/usr/bin/env Rscript
# Phase 1B Sensitivity: Agrawal 2022 BMI-and-Height-Adjusted MRI Fat Depots (VATadj, ASATadj, GFATadj)
# Multivariate LDSC (5 traits: VATadj, ASATadj, GFATadj, AF_Yuan, AF_UKB) +
# Joint Genomic SEM regression of AF_Yuan and AF_UKB on VATadj + ASATadj + GFATadj
# + Pairwise equality tests (Wald diff & nested Delta chi2 [1 df])

.libPaths(c("/workspace/af_adiposity_gsem/rlib", .libPaths()))
suppressMessages({library(GenomicSEM); library(data.table); library(jsonlite)})

t0 <- proc.time()
BASE   <- "/workspace/af_adiposity_gsem"
PREP   <- file.path(BASE, "prepped")
MUNGED <- file.path(BASE, "munged")
RES    <- file.path(BASE, "results")
HM3    <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
LDREF  <- "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/"

adj_traits <- c("VATadj", "ASATadj", "GFATadj")
adj_files  <- file.path(PREP, paste0("hm3_", adj_traits, ".tsv.gz"))
stopifnot(all(file.exists(adj_files)))

# ---- 1. Munge VATadj, ASATadj, GFATadj --------------------------------------------------
setwd(MUNGED)
adj_munged <- file.path(MUNGED, paste0(adj_traits, ".sumstats.gz"))
need_adj <- !file.exists(adj_munged) | file.info(adj_munged)$size < 1000000
if (any(need_adj)) {
  munge(files = adj_files[need_adj], hm3 = HM3, trait.names = adj_traits[need_adj], info.filter = 0.9, maf.filter = 0.01,
        log.name = "phase1b_adjbmi", parallel = FALSE)
}

traits5 <- c("VATadj", "ASATadj", "GFATadj", "AF_Yuan", "AF_UKB")
munged5 <- file.path(MUNGED, paste0(traits5, ".sumstats.gz"))
stopifnot(all(file.exists(munged5)))

# ---- 2. 5-trait LDSC --------------------------------------------------------------------
setwd(RES)
AF_POP_PREV <- 0.02
sample.prev5 <- c(NA, NA, NA, 0.5, 0.5)
pop.prev5    <- c(NA, NA, NA, AF_POP_PREV, AF_POP_PREV)

LDSC_adj <- ldsc(traits = munged5, sample.prev = sample.prev5, population.prev = pop.prev5,
                 ld = LDREF, wld = LDREF, trait.names = traits5, ldsc.log = "phase1b_adjbmi_ldsc", stand = TRUE)
saveRDS(LDSC_adj, file.path(RES, "ldsc_adjbmi_5traits.rds"))

S <- LDSC_adj$S; V <- LDSC_adj$V; k <- length(traits5)
dimnames(S) <- list(traits5, traits5)
Rg <- cov2cor(S)
Vs <- LDSC_adj$V_Stand
se_Rg <- matrix(NA_real_, k, k)
se_Rg[lower.tri(se_Rg, diag = TRUE)] <- sqrt(diag(Vs)); se_Rg[upper.tri(se_Rg)] <- t(se_Rg)[upper.tri(se_Rg)]
dimnames(Rg) <- list(traits5, traits5); dimnames(se_Rg) <- list(traits5, traits5)
P_Rg <- 2 * pnorm(-abs(Rg / se_Rg)); diag(P_Rg) <- NA

se_S <- matrix(NA_real_, k, k)
se_S[lower.tri(S, diag = TRUE)] <- sqrt(diag(V)); se_S[upper.tri(se_S)] <- t(se_S)[upper.tri(se_S)]
dimnames(se_S) <- list(traits5, traits5)

h2_adj <- data.frame(
  trait = traits5,
  h2 = diag(S),
  h2_se = diag(se_S),
  h2_Z = diag(S) / diag(se_S),
  row.names = NULL
)
rg_pairs <- do.call(rbind, lapply(1:(k - 1), function(i) do.call(rbind, lapply((i + 1):k, function(j)
  data.frame(trait1 = traits5[i], trait2 = traits5[j], rg = Rg[i, j], se = se_Rg[i, j],
             z = Rg[i, j] / se_Rg[i, j], p = P_Rg[i, j])))))

fwrite(data.table(trait = traits5, Rg), file.path(RES, "phase1b_adjbmi_rg_matrix.tsv"), sep = "\t")
fwrite(as.data.table(rg_pairs), file.path(RES, "phase1b_adjbmi_rg_pairs.tsv"), sep = "\t")

cat("\n=== adjBMI 5-TRAIT LDSC h2 ===\n"); print(h2_adj)
cat("\n=== adjBMI 5-TRAIT LDSC r_g MATRIX ===\n"); print(round(Rg, 4))
cat("\n=== adjBMI LDSC r_g PAIRS ===\n"); print(rg_pairs)

# ---- 3. Helper to subset LDSC covariance structure --------------------------------------
sub_cov <- function(covstruc, keep) {
  kk <- ncol(covstruc$S)
  idx <- matrix(0L, kk, kk)
  lt <- which(lower.tri(idx, diag = TRUE), arr.ind = TRUE)
  lt <- lt[order(lt[, 2], lt[, 1]), ]
  pos <- matrix(0L, kk, kk)
  pos[lt] <- seq_len(nrow(lt)); pos[upper.tri(pos)] <- t(pos)[upper.tri(pos)]
  sub_lt <- which(lower.tri(pos[keep, keep, drop = FALSE], diag = TRUE), arr.ind = TRUE)
  sub_lt <- sub_lt[order(sub_lt[, 2], sub_lt[, 1]), ]
  sel <- pos[keep, keep][cbind(sub_lt[, 1], sub_lt[, 2])]
  out <- covstruc
  out$S <- covstruc$S[keep, keep, drop = FALSE]
  out$V <- covstruc$V[sel, sel, drop = FALSE]
  if (!is.null(covstruc$I)) out$I <- covstruc$I[keep, keep, drop = FALSE]
  if (!is.null(covstruc$N)) out$N <- covstruc$N[sel]
  if (!is.null(covstruc$S_Stand)) out$S_Stand <- covstruc$S_Stand[keep, keep, drop = FALSE]
  if (!is.null(covstruc$V_Stand)) out$V_Stand <- covstruc$V_Stand[sel, sel, drop = FALSE]
  out
}

# ---- 4. Multivariate Genomic SEM regression: AF ~ VATadj + ASATadj + GFATadj ------------
run_mv_adj <- function(af_trait, af_idx) {
  cov4 <- sub_cov(LDSC_adj, c(1:3, af_idx))
  # Just-identified multiple regression with standardized/unstandardized pairwise differences
  m_free <- paste0(
    af_trait, " ~ bv*VATadj + ba*ASATadj + bg*GFATadj\n",
    "VATadj ~~ ASATadj + GFATadj\n",
    "ASATadj ~~ GFATadj\n",
    "diff_vat_asat := bv - ba\n",
    "diff_vat_gfat := bv - bg\n",
    "diff_asat_gfat := ba - bg"
  )
  fit_free <- usermodel(cov4, estimation = "DWLS", model = m_free, CFIcalc = FALSE, std.lv = FALSE, imp_cov = FALSE)
  res <- fit_free$results
  regs <- res[res$op == "~" & res$lhs == af_trait, ]
  diffs <- res[res$op == ":=", ]
  rv <- res[res$op == "~~" & res$lhs == af_trait & res$rhs == af_trait, ]
  r2 <- 1 - rv$STD_All[1]

  # Pairwise 1-df nested equality tests (since m_free has df = 0, chisq_eq IS the exact 1-df Delta chisq!)
  fit_eq <- function(con_str) {
    fm <- usermodel(cov4, estimation = "DWLS", model = con_str, CFIcalc = FALSE, std.lv = FALSE, imp_cov = FALSE)
    list(chisq = as.numeric(fm$modelfit$chisq), df = as.integer(fm$modelfit$df), p = as.numeric(fm$modelfit$p_chisq))
  }
  eq_va <- fit_eq(paste0(af_trait, " ~ b1*VATadj + b1*ASATadj + bg*GFATadj\nVATadj ~~ ASATadj + GFATadj\nASATadj ~~ GFATadj"))
  eq_vg <- fit_eq(paste0(af_trait, " ~ b1*VATadj + ba*ASATadj + b1*GFATadj\nVATadj ~~ ASATadj + GFATadj\nASATadj ~~ GFATadj"))
  eq_ag <- fit_eq(paste0(af_trait, " ~ bv*VATadj + b1*ASATadj + b1*GFATadj\nVATadj ~~ ASATadj + GFATadj\nASATadj ~~ GFATadj"))

  write.csv(res, file.path(RES, paste0("phase1b_adjbmi_mvreg_", af_trait, ".csv")), row.names = FALSE)

  get_reg <- function(pred) {
    r <- regs[regs$rhs == pred, ]
    list(
      beta_unstd = as.numeric(r$Unstand_Est[1]),
      se_unstd = as.numeric(r$Unstand_SE[1]),
      beta_std = as.numeric(r$STD_Genotype[1]),
      se_std = as.numeric(r$STD_Genotype_SE[1]),
      p = as.numeric(r$p_value[1])
    )
  }
  get_diff <- function(nm, eq_obj) {
    r <- diffs[diffs$lhs == nm, ]
    d_std <- as.numeric(r$STD_Genotype[1]); se_std <- as.numeric(r$STD_Genotype_SE[1])
    d_u   <- as.numeric(r$Unstand_Est[1]);  se_u   <- as.numeric(r$Unstand_SE[1])
    list(
      diff_std = d_std, se_std = se_std,
      z_wald_std = d_std / se_std, p_wald_std = 2 * pnorm(-abs(d_std / se_std)),
      diff_unstd = d_u, se_unstd = se_u,
      z_wald_unstd = d_u / se_u, p_wald_unstd = 2 * pnorm(-abs(d_u / se_u)),
      delta_chisq_1df = eq_obj$chisq, p_chisq_1df = eq_obj$p
    )
  }

  list(
    outcome = af_trait,
    R2 = as.numeric(r2),
    pct_AF_h2_explained = as.numeric(100 * r2),
    paths = list(
      VATadj = get_reg("VATadj"),
      ASATadj = get_reg("ASATadj"),
      GFATadj = get_reg("GFATadj")
    ),
    pairwise_equality = list(
      VATadj_vs_ASATadj = get_diff("diff_vat_asat", eq_va),
      VATadj_vs_GFATadj = get_diff("diff_vat_gfat", eq_vg),
      ASATadj_vs_GFATadj = get_diff("diff_asat_gfat", eq_ag)
    )
  )
}

mv_yuan <- run_mv_adj("AF_Yuan", 4L)
mv_ukb  <- run_mv_adj("AF_UKB",  5L)

cat("\n=== MULTIVARIATE SEM: AF_Yuan ~ VATadj + ASATadj + GFATadj ===\n")
print(mv_yuan$paths)
print(mv_yuan$pairwise_equality)
cat("\n=== MULTIVARIATE SEM: AF_UKB ~ VATadj + ASATadj + GFATadj ===\n")
print(mv_ukb$paths)
print(mv_ukb$pairwise_equality)

out_json <- list(
  description = "Agrawal 2022 BMI-and-height-adjusted MRI fat depots (VATadj, ASATadj, GFATadj) sensitivity analysis",
  h2 = h2_adj,
  rg_matrix = Rg,
  rg_se_matrix = se_Rg,
  rg_p_matrix = P_Rg,
  rg_pairs = rg_pairs,
  multivariate_sem = list(
    AF_Yuan = mv_yuan,
    AF_UKB = mv_ukb
  )
)
write_json(out_json, file.path(RES, "phase1b_adjbmi_metrics.json"), pretty = TRUE, auto_unbox = TRUE, digits = 8, na = "null")
cat(sprintf("PHASE1B_ADJBMI_DONE in %.1fs\n", (proc.time() - t0)[3]))

stopifnot(exists("LDSC_adj"), nrow(LDSC_adj$S) == 5L, ncol(LDSC_adj$S) == 5L)

# --- Pipeline integrity & warning capture ---
w_list <- warnings()
if (length(w_list) > 0) {
  cat(sprintf("\nCaptured %d R warning(s):\n", length(w_list)))
  print(w_list)
} else {
  cat("\nCaptured 0 R warnings.\n")
}
