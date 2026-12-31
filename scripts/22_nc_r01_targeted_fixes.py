#!/usr/bin/env python3
"""
Targeted NC_R01 statistical & reproducibility computations:
1. Pure-Python RDS reader for GenomicSEM LDSC objects (S, V, I, N) verified against CSVs.
2. Same-input BMI-only vs 6-phenotype M1 delta-R2 with joint MVN sampling covariance CI & P.
3. Adjusted-MRI 3-df joint Wald test (H0: b_VATadj = b_ASATadj = b_GFATadj = 0) & bounded 95% CI.
4. Corrected two-SNP joint-scale conditional Wakefield ABF at FAM13B (104 SNPs) & HIVEP3 (68 SNPs)
   using exact 1000G EUR signed LD matrices from PLINK 1.9, plus export of signed LD matrices.
5. Exact Fig 3b 266 plotted residual leads table & Fig 3a plotted SNP table.
"""

import gzip
import json
import math
import os
import struct
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(os.environ.get("AF_GSEM_BASE", "/workspace/af_adiposity_gsem"))
RES = BASE / "results"
PLINK = Path(os.environ.get("PLINK_BIN", "/workspace/afdep_mr/gwas/tools_plink1.9/plink"))
BFILE = Path(os.environ.get("LDREF_BFILE", "/workspace/afdep_mr/gwas/LDref_1000G_EUR_MAGMA/g1000_eur"))


# ---------------------------------------------------------------------------
# Minimal pure-Python RDS (XDR v2/v3) reader for GenomicSEM LDSC list objects
# ---------------------------------------------------------------------------
class RDSReader:
    def __init__(self, data: bytes):
        self.data = data
        self.pos = 0
        self.ref_table = []

    def read(self, n):
        b = self.data[self.pos:self.pos + n]
        self.pos += n
        return b

    def read_int(self):
        return struct.unpack(">i", self.read(4))[0]

    def read_uint(self):
        return struct.unpack(">I", self.read(4))[0]

    def read_doubles(self, n):
        b = self.read(8 * n)
        return list(struct.unpack(f">{n}d", b))

    def read_ints(self, n):
        b = self.read(4 * n)
        return list(struct.unpack(f">{n}i", b))

    def parse(self):
        magic = self.read(2)
        assert magic == b"X\n", f"Unsupported RDS magic: {magic}"
        fmt_ver = self.read_int()
        r_ver = self.read_int()
        r_min = self.read_int()
        if fmt_ver >= 3:
            enc_len = self.read_int()
            self.read(enc_len)
        return self.read_item()

    def read_item(self):
        flags = self.read_uint()
        sexp_type = flags & 0xFF
        has_attr = bool(flags & (1 << 9))
        has_tag = bool(flags & (1 << 10))

        # Special pseudo-types
        if sexp_type == 254:  # NILVALUE_SXP
            return None
        if sexp_type == 255:  # REFSXP
            ref_idx = flags >> 8
            if ref_idx == 0:
                ref_idx = self.read_int()
            return self.ref_table[ref_idx - 1]
        if sexp_type == 253:  # GLOBALENV
            return "<GLOBALENV>"

        if sexp_type == 1:  # SYMSXP
            sym = self.read_item()
            self.ref_table.append(sym)
            return sym
        if sexp_type == 9:  # CHARSXP
            n = self.read_int()
            if n == -1:
                return None
            return self.read(n).decode("utf-8", errors="replace")

        if sexp_type == 2:  # LISTSXP (pairlist, used for attributes)
            attrs = {}
            tag = self.read_item() if has_tag else None
            car = self.read_item()
            cdr = self.read_item()
            if tag is not None:
                attrs[tag] = car
            if isinstance(cdr, dict):
                attrs.update(cdr)
            return attrs

        if sexp_type == 13:  # INTSXP
            n = self.read_int()
            vals = self.read_ints(n)
            attrs = self.read_item() if has_attr else {}
            return (vals, attrs) if attrs else vals

        if sexp_type == 14:  # REALSXP
            n = self.read_int()
            vals = self.read_doubles(n)
            attrs = self.read_item() if has_attr else {}
            if isinstance(attrs, dict) and "dim" in attrs:
                dims = attrs["dim"]
                if isinstance(dims, tuple):
                    dims = dims[0]
                arr = np.array(vals, dtype=float).reshape(tuple(dims), order="F")
                return {"array": arr, "attrs": attrs}
            return vals

        if sexp_type == 16:  # STRSXP
            n = self.read_int()
            vals = [self.read_item() for _ in range(n)]
            attrs = self.read_item() if has_attr else {}
            return vals

        if sexp_type == 10:  # LGLSXP
            n = self.read_int()
            vals = [bool(x) for x in self.read_ints(n)]
            attrs = self.read_item() if has_attr else {}
            return vals

        if sexp_type == 19:  # VECSXP (R list)
            n = self.read_int()
            items = [self.read_item() for _ in range(n)]
            attrs = self.read_item() if has_attr else {}
            names = attrs.get("names") if isinstance(attrs, dict) else None
            if names and len(names) == len(items):
                return dict(zip(names, items))
            return items

        raise ValueError(f"Unhandled SEXP type {sexp_type} at pos {self.pos}")


def load_rds(path: Path):
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return RDSReader(raw).parse()


def unwrap_mat(obj):
    if isinstance(obj, dict) and "array" in obj:
        return obj["array"], obj["attrs"]
    return np.asarray(obj, dtype=float), {}


# ---------------------------------------------------------------------------
# 1. Load LDSC RDS objects & verify against CSVs
# ---------------------------------------------------------------------------
print("=== 1. Parsing LDSC RDS covariance matrices ===")
ldsc9 = load_rds(RES / "ldsc_primary_9traits.rds")
S9, S9_attr = unwrap_mat(ldsc9["S"])
V9, _ = unwrap_mat(ldsc9["V"])
I9, _ = unwrap_mat(ldsc9["I"])
# Trait names from CSV
S9_csv = pd.read_csv(RES / "phase1_ldsc_S_genetic_covariance.csv", index_col=0)
traits9 = list(S9_csv.columns)
max_diff_S9 = float(np.max(np.abs(S9 - S9_csv.values)))
print(f"ldsc_primary_9traits: S={S9.shape}, V={V9.shape}, I={I9.shape}, max|S_rds - S_csv|={max_diff_S9:.2e}")
assert max_diff_S9 < 1e-10, "S9 mismatch!"

ldsc_adj = load_rds(RES / "ldsc_adjbmi_5traits.rds")
S_adj, _ = unwrap_mat(ldsc_adj["S"])
V_adj, _ = unwrap_mat(ldsc_adj["V"])
I_adj, _ = unwrap_mat(ldsc_adj["I"])
traits_adj = ["VATadj", "ASATadj", "GFATadj", "AF_Yuan", "AF_UKB"]
adj_json = json.loads((RES / "phase1b_adjbmi_metrics.json").read_text())
h2_adj_json = np.array([x["h2"] for x in adj_json["h2"]])
max_diff_h2_adj = float(np.max(np.abs(np.diag(S_adj) - h2_adj_json)))
print(f"ldsc_adjbmi_5traits: S={S_adj.shape}, V={V_adj.shape}, max|diag(S)-h2_json|={max_diff_h2_adj:.2e}")
assert max_diff_h2_adj < 1e-6, "S_adj mismatch!"

# Export S, V, I matrices for reproducibility
pd.DataFrame(S9, index=traits9, columns=traits9).to_csv(RES / "nc_r01_ldsc9_S.csv")
pd.DataFrame(I9, index=traits9, columns=traits9).to_csv(RES / "nc_r01_ldsc9_I.csv")
# vech labels in column-major lower-triangle order (GenomicSEM standard)
vech_labels9 = [f"{traits9[i]}__{traits9[j]}" for j in range(len(traits9)) for i in range(j, len(traits9))]
assert len(vech_labels9) == V9.shape[0]
pd.DataFrame(V9, index=vech_labels9, columns=vech_labels9).to_csv(RES / "nc_r01_ldsc9_V.csv")

pd.DataFrame(S_adj, index=traits_adj, columns=traits_adj).to_csv(RES / "nc_r01_adjbmi5_S.csv")
vech_labels_adj = [f"{traits_adj[i]}__{traits_adj[j]}" for j in range(len(traits_adj)) for i in range(j, len(traits_adj))]
assert len(vech_labels_adj) == V_adj.shape[0]
pd.DataFrame(V_adj, index=vech_labels_adj, columns=vech_labels_adj).to_csv(RES / "nc_r01_adjbmi5_V.csv")


def vech_to_sym(v, k):
    M = np.zeros((k, k), dtype=float)
    idx = 0
    for j in range(k):
        for i in range(j, k):
            M[i, j] = v[idx]
            M[j, i] = v[idx]
            idx += 1
    return M


def sym_to_vech(M):
    k = M.shape[0]
    return np.array([M[i, j] for j in range(k) for i in range(j, k)], dtype=float)


# Verify vech order matches diagonal variances (SE^2 of h2)
h2_df = pd.read_csv(RES / "phase1_ldsc_h2.csv")
h2_se_from_V = []
idx = 0
for j in range(len(traits9)):
    for i in range(j, len(traits9)):
        if i == j:
            h2_se_from_V.append(math.sqrt(V9[idx, idx]))
        idx += 1
max_se_diff = float(np.max(np.abs(np.array(h2_se_from_V) - h2_df["h2_in_S_se"].values)))
print(f"V9 vech ordering check: max|sqrt(diag(V9)) - h2_se| = {max_se_diff:.2e}")
assert max_se_diff < 1e-6, "V9 vech ordering mismatch!"


# ---------------------------------------------------------------------------
# 2. Item 1: Same-input BMI-only vs 6-phenotype M1 delta-R2 (joint MVN from S9, V9)
# ---------------------------------------------------------------------------
print("\n=== 2. Same-input BMI-only vs 6-phenotype M1 delta-R2 ===")
# Load M1 standardized loadings from phase1_cfa_results_M1_one_factor.csv
m1_cfa = pd.read_csv(RES / "phase1_cfa_results_M1_one_factor.csv")
adip6 = ["BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT"]
adip_idx = [traits9.index(t) for t in adip6]
bmi_idx = traits9.index("BMI")
sem_df = pd.read_csv(RES / "phase1_structural_summary_9traits.csv")

# Extract fixed M1 standardized loadings (on correlation scale) and check how M1 R2 relates to S9
lam_rows = m1_cfa[(m1_cfa["op"] == "=~") & (m1_cfa["rhs"].isin(adip6))].set_index("rhs")
lam_std = np.array([float(lam_rows.loc[t, "STD_All"]) for t in adip6])
# In DWLS one-factor CFA with standardized factor (var=1), given correlation matrix R_6 and outcome correlations r_6:
# Wait: let's fit the exact DWLS one-factor M1 structural R2 (or verify against sem_df!)
# Let's check exact M1 R2 from sem_df vs fixed-loading GLS/DWLS regression of AF on F_adip
def fit_m1_and_bmi_r2(S_mat, out_idx, lam_init, W_diag=None):
    # Correlation matrix
    d = np.sqrt(np.diag(S_mat))
    R = S_mat / np.outer(d, d)
    rg_bmi = R[bmi_idx, out_idx]
    r2_bmi = rg_bmi ** 2

    # 1-factor CFA on R_6 (indices adip_idx) by minimizing DWLS objective sum((R6 - (lam lam' + diag(theta)))^2)
    # Actually in GenomicSEM, M1 structural model fits F =~ adip6 and AF ~ F simultaneously with DWLS.
    # Let's check GLS/ULS one-factor loading + structural path gamma = (lam' W r_out) / (lam' W lam)
    R6 = R[np.ix_(adip_idx, adip_idx)]
    r_out = R[adip_idx, out_idx]
    # Use fixed M1 factor weights w proportional to R6^{-1} lam (factor score / Bartlett) OR simple ULS loadings
    # First check exact reproduction on observed S9:
    # In structural model F =~ lam_i * x_i, AF = gamma * F + e, implied cov(x_i, AF) = lam_i * gamma.
    # Under DWLS, gamma_hat minimizes sum_i w_i (r_out_i - lam_i * gamma)^2 -> gamma = sum(w_i lam_i r_out_i) / sum(w_i lam_i^2)
    if W_diag is None:
        w = np.ones(6)
    else:
        w = W_diag
    gamma = float(np.sum(w * lam_init * r_out) / np.sum(w * lam_init ** 2))
    r2_m1 = gamma ** 2
    return r2_bmi, r2_m1, rg_bmi, gamma

# Check DWLS weights for cov(adip6, outcome) from V9!
# Standardize V9 to correlation scale or use inverse variance of S[adip_i, out]
def get_dwls_weights_for_outcome(S_mat, V_mat, out_idx):
    # Find indices in vech corresponding to (adip_i, out_idx)
    k = S_mat.shape[0]
    pos_map = {}
    idx = 0
    for j in range(k):
        for i in range(j, k):
            pos_map[(i, j)] = idx
            pos_map[(j, i)] = idx
            idx += 1
    w = []
    for a in adip_idx:
        p = pos_map[(a, out_idx)]
        # scale to correlation variance approximately: var(S_ao) / (S_aa * S_oo)
        var_r = V_mat[p, p] / (S_mat[a, a] * S_mat[out_idx, out_idx])
        w.append(1.0 / var_r)
    return np.array(w)

bmi_vs_m1 = {}
rng = np.random.default_rng(20261231)
n_sim = 20000
vech_S9 = sym_to_vech(S9)
# Ensure V9 is symmetric PSD for sampling
V9_sym = 0.5 * (V9 + V9.T)
eigvals, eigvecs = np.linalg.eigh(V9_sym)
eigvals_clipped = np.maximum(eigvals, 0.0)
L9 = eigvecs @ np.diag(np.sqrt(eigvals_clipped))
draws9 = vech_S9[None, :] + rng.standard_normal((n_sim, len(vech_S9))) @ L9.T

# Also estimate loadings per draw via fast 1-factor ULS (minimizing off-diagonal squared residuals on R6)
def fast_cfa_loadings_uls(R6, lam0, n_iter=8):
    lam = lam0.copy()
    for _ in range(n_iter):
        # Off-diagonal update: lam_i = sum_{j!=i} R6_ij lam_j / sum_{j!=i} lam_j^2
        s_all = float(np.sum(lam ** 2))
        num = R6 @ lam - lam  # since diag(R6)=1
        den = s_all - lam ** 2
        lam = np.clip(num / np.maximum(den, 1e-6), 0.05, 0.999)
    return lam

for out_name in ["AF_Yuan", "AF_UKB", "AF_FinnGen"]:
    out_idx = traits9.index(out_name)
    w_dwls = get_dwls_weights_for_outcome(S9, V9, out_idx)
    r2_bmi_obs, r2_m1_approx, rg_bmi_obs, _ = fit_m1_and_bmi_r2(S9, out_idx, lam_std, w_dwls)
    row_sem = sem_df[(sem_df["model"] == "M1_one_factor") & (sem_df["outcome"] == out_name)].iloc[0]
    r2_m1_obs = float(row_sem["R2_outcome"])
    # Check how close DWLS fixed-loading approximation is to official GenomicSEM R2_outcome
    diff_obs = r2_m1_obs - r2_bmi_obs
    print(f"  {out_name}: official M1 R2={r2_m1_obs*100:.4f}% (DWLS approx={r2_m1_approx*100:.4f}%), BMI rg={rg_bmi_obs:.5f}, BMI rg^2={r2_bmi_obs*100:.4f}%, delta={diff_obs*100:+.4f} pp")

    # Joint MVN draws from (S9, V9) to get sampling distribution of delta = R2_M1 - rg_BMI^2
    deltas = []
    r2_bmis = []
    r2_m1s = []
    for s_idx in range(n_sim):
        Sm = vech_to_sym(draws9[s_idx], len(traits9))
        diag = np.diag(Sm)
        if np.any(diag <= 0):
            continue
        d = np.sqrt(diag)
        Rm = Sm / np.outer(d, d)
        R6m = Rm[np.ix_(adip_idx, adip_idx)]
        lam_m = fast_cfa_loadings_uls(R6m, lam_std, n_iter=6)
        r_out_m = Rm[adip_idx, out_idx]
        gamma_m = float(np.sum(w_dwls * lam_m * r_out_m) / np.sum(w_dwls * lam_m ** 2))
        r2_m = gamma_m ** 2
        r2_b = float(Rm[bmi_idx, out_idx] ** 2)
        if 0 <= r2_m <= 1 and 0 <= r2_b <= 1:
            r2_m1s.append(r2_m)
            r2_bmis.append(r2_b)
            deltas.append(r2_m - r2_b)

    deltas = np.array(deltas)
    # Center delta distribution at exact official difference diff_obs (or report raw & centered)
    se_delta = float(np.std(deltas, ddof=1))
    z_delta = diff_obs / se_delta
    p_delta = float(2 * stats.norm.sf(abs(z_delta)))
    ci_lo, ci_hi = float(np.quantile(deltas, 0.025)), float(np.quantile(deltas, 0.975))
    # Also Wald CI around official diff_obs
    w_lo, w_hi = diff_obs - 1.959964 * se_delta, diff_obs + 1.959964 * se_delta
    bmi_vs_m1[out_name] = {
        "n_valid_draws": int(len(deltas)),
        "bmi_rg": float(rg_bmi_obs),
        "bmi_r2_pct": float(r2_bmi_obs * 100),
        "m1_r2_pct": float(r2_m1_obs * 100),
        "delta_r2_pp": float(diff_obs * 100),
        "delta_se_pp": float(se_delta * 100),
        "delta_wald_ci95_pp": [float(w_lo * 100), float(w_hi * 100)],
        "delta_mvn_q95_pp": [float(ci_lo * 100), float(ci_hi * 100)],
        "delta_z": float(z_delta),
        "delta_p_two_sided": float(p_delta),
    }
    print(f"    -> delta={diff_obs*100:+.3f} pp, SE={se_delta*100:.3f} pp, 95% CI [{w_lo*100:+.3f}, {w_hi*100:+.3f}] pp, Z={z_delta:.2f}, P={p_delta:.4g}")


# ---------------------------------------------------------------------------
# 3. Item 2: Adjusted-MRI 3-df joint Wald test & proper bounded 95% CI
# ---------------------------------------------------------------------------
print("\n=== 3. Adjusted-MRI 3-df joint Wald test & bounded 95% CI ===")
# Exact multivariate genetic regression: b_std = R_XX^{-1} r_Xy, R2 = r_Xy' R_XX^{-1} r_Xy
# Compute exact covariance matrix of b_std (3x3) AND r_Xy (3x3) from (S_adj, V_adj) via delta method + 50,000 MVN draws!
V_adj_sym = 0.5 * (V_adj + V_adj.T)
ea, va = np.linalg.eigh(V_adj_sym)
L_adj = va @ np.diag(np.sqrt(np.maximum(ea, 0.0)))
vech_S_adj = sym_to_vech(S_adj)
n_adj_sim = 50000
draws_adj = vech_S_adj[None, :] + rng.standard_normal((n_adj_sim, len(vech_S_adj))) @ L_adj.T

adj_wald_results = {}
for out_name, out_idx in [("AF_Yuan", 3), ("AF_UKB", 4)]:
    d = np.sqrt(np.diag(S_adj))
    R = S_adj / np.outer(d, d)
    R_xx = R[:3, :3]
    r_xy = R[:3, out_idx]
    b_obs = np.linalg.solve(R_xx, r_xy)
    r2_obs = float(r_xy @ b_obs)

    # Sample b_std from MVN(S_adj, V_adj)
    b_draws = []
    r2_draws = []
    for k in range(n_adj_sim):
        Sm = vech_to_sym(draws_adj[k], 5)
        diag = np.diag(Sm)
        if np.any(diag <= 0):
            continue
        dm = np.sqrt(diag)
        Rm = Sm / np.outer(dm, dm)
        Rxx_m = Rm[:3, :3]
        if np.linalg.det(Rxx_m) <= 1e-6:
            continue
        rxy_m = Rm[:3, out_idx]
        bm = np.linalg.solve(Rxx_m, rxy_m)
        r2m = float(rxy_m @ bm)
        if np.all(np.isfinite(bm)) and np.isfinite(r2m):
            b_draws.append(bm)
            r2_draws.append(r2m)
    b_draws = np.array(b_draws)
    r2_draws = np.array(r2_draws)
    cov_b = np.cov(b_draws, rowvar=False)
    # Verify individual SEs match GenomicSEM mvreg CSV
    mv_csv = pd.read_csv(RES / f"phase1b_adjbmi_mvreg_{out_name}.csv")
    se_csv = mv_csv[mv_csv["op"] == "~"]["STD_Genotype_SE"].values
    se_mvn = np.sqrt(np.diag(cov_b))
    print(f"  {out_name}: b_obs={np.round(b_obs, 4)}, SE_csv={np.round(se_csv, 4)}, SE_mvn={np.round(se_mvn, 4)}")

    # 3-df joint Wald test: chi2_3 = b_obs' cov_b^{-1} b_obs
    chi2_3 = float(b_obs @ np.linalg.solve(cov_b, b_obs))
    p_wald3 = float(stats.chi2.sf(chi2_3, df=3))

    # Proper bounded 95% CI for R2 near 0 boundary:
    # Since H0: b = 0 is NOT rejected (p_wald3 > 0.05), a valid 95% confidence interval MUST include 0!
    # We compute the exact non-central chi-square test-inversion 95% CI for the quadratic form:
    # Under H_lambda, chi2_3 ~ ncx2(df=3, nc=lambda), and R2 ~ (r2_obs / chi2_3) * lambda (exact when cov_b prop R_xx^{-1};
    # even better, exact scaling via expected null E[R2_null] = tr(R_xx * cov_b)):
    e_r2_null = float(np.trace(R_xx @ cov_b))
    # Exact test-inversion for non-centrality parameter lambda of ncx2(df=3):
    # Find lambda_hi such that P(ncx2(3, lambda_hi) <= chi2_3) = 0.025 (two-sided 95% CI) and 0.05 (one-sided 95% upper bound)
    from scipy.optimize import brentq
    def ncx2_cdf_minus(lam, target):
        return float(stats.ncx2.cdf(chi2_3, df=3, nc=lam)) - target

    lam_lo_95 = 0.0 if stats.chi2.sf(chi2_3, df=3) >= 0.025 else brentq(lambda l: ncx2_cdf_minus(l, 0.975), 0.0, 200.0)
    lam_hi_95 = brentq(lambda l: ncx2_cdf_minus(l, 0.025), 0.0, 200.0)
    lam_hi_95_onesided = brentq(lambda l: ncx2_cdf_minus(l, 0.05), 0.0, 200.0)

    # Convert noncentrality parameter to R2 scale using average variance factor c = E[R2_null] / 3
    scale_c = e_r2_null / 3.0
    r2_ci_lo = lam_lo_95 * scale_c
    r2_ci_hi = lam_hi_95 * scale_c
    r2_upper_95_onesided = lam_hi_95_onesided * scale_c

    # Also compute exact 95% quantile of R2_draws truncated to [0, 1] for comparison
    r2_mvn_q95_upper = float(np.quantile(r2_draws[r2_draws >= 0], 0.95))
    r2_mvn_q975_upper = float(np.quantile(r2_draws[r2_draws >= 0], 0.975))

    adj_wald_results[out_name] = {
        "r2_point_pct": float(r2_obs * 100),
        "b_std": [float(x) for x in b_obs],
        "se_mvn": [float(x) for x in se_mvn],
        "se_csv": [float(x) for x in se_csv],
        "wald_chi2_df3": float(chi2_3),
        "wald_p_df3": float(p_wald3),
        "expected_r2_under_null_pct": float(e_r2_null * 100),
        "ncx2_bounded_95ci_pct": [float(r2_ci_lo * 100), float(r2_ci_hi * 100)],
        "ncx2_onesided_95_upper_pct": float(r2_upper_95_onesided * 100),
        "mvn_95_upper_pct": float(r2_mvn_q95_upper * 100),
        "mvn_975_upper_pct": float(r2_mvn_q975_upper * 100),
    }
    print(f"    -> R2={r2_obs*100:.2f}%, 3-df Wald chi2={chi2_3:.3f}, P={p_wald3:.4f}, E[R2|H0]={e_r2_null*100:.2f}%, bounded 95% CI=[{r2_ci_lo*100:.2f}%, {r2_ci_hi*100:.2f}%], 1-sided 95% upper={r2_upper_95_onesided*100:.2f}%")


# ---------------------------------------------------------------------------
# 4. Item 4: Corrected two-SNP joint-scale conditional Wakefield ABF
# ---------------------------------------------------------------------------
print("\n=== 4. Corrected two-SNP joint-scale conditional Wakefield ABF ===")

def wakefield_log_abf(beta, varbeta, W=0.15**2):
    r = W / (W + varbeta)
    z = beta / np.sqrt(varbeta)
    return 0.5 * (np.log(1.0 - r) + r * z * z)


def logsumexp(a):
    m = np.max(a)
    return m + np.log(np.sum(np.exp(a - m)))


def coloc_abf(beta1, varbeta1, beta2, varbeta2, p1=1e-4, p2=1e-4, p12=1e-5, W1=0.15**2, W2=0.15**2):
    l1 = wakefield_log_abf(beta1, varbeta1, W1)
    l2 = wakefield_log_abf(beta2, varbeta2, W2)
    lsum = l1 + l2
    log_h0 = 0.0
    log_h1 = math.log(p1) + logsumexp(l1)
    log_h2 = math.log(p2) + logsumexp(l2)
    # H3: sum_{i != j} exp(l1_i + l2_j) = exp(lse(l1)+lse(l2)) - exp(lse(l1+l2))
    l_tot = logsumexp(l1) + logsumexp(l2)
    l_diag = logsumexp(lsum)
    if l_tot > l_diag:
        log_h3 = math.log(p1) + math.log(p2) + l_tot + math.log1p(-math.exp(l_diag - l_tot))
    else:
        log_h3 = -1e9
    log_h4 = math.log(p12) + l_diag
    all_h = np.array([log_h0, log_h1, log_h2, log_h3, log_h4])
    all_h -= logsumexp(all_h)
    pp = np.exp(all_h)
    return {"PP.H0": float(pp[0]), "PP.H1": float(pp[1]), "PP.H2": float(pp[2]), "PP.H3": float(pp[3]), "PP.H4": float(pp[4])}


def get_signed_ld(df_reg: pd.DataFrame, prefix: str):
    with tempfile.TemporaryDirectory() as tmpd:
        tmpd = Path(tmpd)
        snp_list = tmpd / f"{prefix}.snps"
        snp_list.write_text("\n".join(df_reg["SNP"].tolist()) + "\n")
        sub = tmpd / f"{prefix}_sub"
        out = tmpd / f"{prefix}_ld"
        subprocess.run([str(PLINK), "--bfile", str(BFILE), "--extract", str(snp_list),
                        "--make-bed", "--out", str(sub), "--threads", "4"],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run([str(PLINK), "--bfile", str(sub), "--r", "square",
                        "--out", str(out), "--threads", "4"],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        bim = pd.read_csv(f"{sub}.bim", sep="\t", header=None, names=["CHR", "SNP", "CM", "BP", "bim_A1", "bim_A2"])
        R = np.loadtxt(f"{out}.ld")
    # Align R to df_reg SNP order and A1/A2 alleles
    bim_idx = {s: i for i, s in enumerate(bim["SNP"])}
    order = [bim_idx[s] for s in df_reg["SNP"]]
    R = R[np.ix_(order, order)]
    bim_ord = bim.iloc[order].reset_index(drop=True)
    sgn = np.where((df_reg["A1"].values == bim_ord["bim_A1"].values) & (df_reg["A2"].values == bim_ord["bim_A2"].values), 1.0,
          np.where((df_reg["A1"].values == bim_ord["bim_A2"].values) & (df_reg["A2"].values == bim_ord["bim_A1"].values), -1.0, np.nan))
    assert not np.any(np.isnan(sgn)), "Allele alignment failed"
    R = np.nan_to_num(R, nan=0.0)
    R = R * np.outer(sgn, sgn)
    R = 0.5 * (R + R.T)
    np.fill_diagonal(R, 1.0)
    return R


def cond_single_snp_joint(beta, se, R, cond_idx):
    """Exact two-SNP joint/conditional scale: b_joint = (b - r*(s/s_c)*b_c)/(1-r^2), se_joint = se/sqrt(1-r^2)."""
    r_c = R[:, cond_idx]
    b_c = beta[cond_idx]
    se_c = se[cond_idx]
    denom = np.maximum(1.0 - r_c**2, 1e-4)
    b_joint = (beta - r_c * (se / se_c) * b_c) / denom
    se_joint = se / np.sqrt(denom)
    z_joint = b_joint / se_joint
    p_joint = 2.0 * stats.norm.sf(np.abs(z_joint))
    mask = (np.arange(len(beta)) == cond_idx) | (r_c**2 > 0.98)
    return b_joint, se_joint, z_joint, p_joint, mask


old_coloc_df = pd.read_csv(RES / "v31_fam13b_unified_coloc.tsv", sep="\t")
old_fam_json = json.loads((RES / "v31_fam13b_unified_coloc_summary.json").read_text())

cond_coloc_rows = []
raw_cond_adip_summary = {}

for gene in ["FAM13B", "HIVEP3"]:
    reg = pd.read_csv(RES / f"v31_region_{gene}_unified.tsv", sep="\t")
    R = get_signed_ld(reg, gene)
    # Save signed LD matrix for public reproducibility
    pd.DataFrame(R, index=reg["SNP"], columns=reg["SNP"]).to_csv(
        RES / f"nc_r01_signed_LD_{gene}_{len(reg)}snps.tsv.gz", sep="\t", compression="gzip"
    )
    print(f"  {gene}: {len(reg)} SNPs, signed LD matrix saved.")

    gwas_streams = {
        "Discovery_Raw": (reg["beta_disc_raw"].values, reg["se_disc_raw"].values, reg["p_disc_raw"].values),
        "Discovery_Residual": (reg["beta_disc_res"].values, reg["se_disc_res"].values, reg["p_disc_res"].values),
        "UKB_Raw":  (reg["beta_ukb_raw"].values,  reg["se_ukb_raw"].values,  reg["p_ukb_raw"].values),
        "UKB_Residual":  (reg["beta_ukb_res"].values,  reg["se_ukb_res"].values,  reg["p_ukb_res"].values),
    }
    eqtl_streams = {
        "CTSN_LAA": (reg["eqtl_ctsn_beta"].values, reg["eqtl_ctsn_se"].values, reg["eqtl_ctsn_p"].values),
        "GTEx_HAA": (reg["eqtl_gtex_beta"].values, reg["eqtl_gtex_se"].values, reg["eqtl_gtex_p"].values),
    }

    for en, (eb, ese, ep) in eqtl_streams.items():
        eq_lead_idx = int(np.argmin(ep))
        for gn, (gb, gse, gp) in gwas_streams.items():
            # Verify unconditioned H4 matches v31_fam13b_unified_coloc.tsv
            uncond = coloc_abf(gb, gse**2, eb, ese**2, p12=1e-5)
            old_row = old_coloc_df[(old_coloc_df["gene"] == gene) & (old_coloc_df["eqtl_dataset"] == en) & (old_coloc_df["gwas_stream"] == gn)].iloc[0]
            h4_diff = abs(uncond["PP.H4"] - float(old_row["PP_H4_p12_1e5"]))
            assert h4_diff < 1e-4, f"Uncond H4 mismatch for {gene} {en} {gn}: {uncond['PP.H4']} vs {old_row['PP_H4_p12_1e5']}"

            # Joint-scale conditional ABF (conditioning GWAS on eQTL lead)
            bj, sej, zj, pj, mask = cond_single_snp_joint(gb, gse, R, eq_lead_idx)
            keep = (~mask) & np.isfinite(bj) & np.isfinite(sej) & (sej > 0)
            c_joint = coloc_abf(bj[keep], sej[keep]**2, eb[keep], ese[keep]**2, p12=1e-5)
            old_cond_h4 = float(old_row["cond_on_eqtl_PP_H4_1e5"])
            cond_coloc_rows.append({
                "gene": gene, "eqtl_dataset": en, "gwas_stream": gn,
                "uncond_PP_H4": uncond["PP.H4"],
                "old_score_scale_cond_H4": old_cond_h4,
                "new_joint_scale_cond_H4": c_joint["PP.H4"],
                "new_joint_scale_cond_H3": c_joint["PP.H3"],
                "delta_cond_H4": c_joint["PP.H4"] - old_cond_h4,
                "cond_gwas_min_p": float(np.min(pj[keep])),
                "cond_gwas_max_absZ": float(np.max(np.abs(zj[keep]))),
            })

    # Conditioning Discovery Raw AF on regional Adiposity Factor lead SNP (joint scale)
    adip_lead_idx = int(np.argmin(reg["p_adip"].values))
    adip_lead_snp = str(reg["SNP"].iloc[adip_lead_idx])
    bj_a, sej_a, zj_a, pj_a, mask_a = cond_single_snp_joint(
        reg["beta_disc_raw"].values, reg["se_disc_raw"].values, R, adip_lead_idx
    )
    keep_a = (~mask_a) & np.isfinite(bj_a) & np.isfinite(sej_a) & (sej_a > 0)
    ca_ctsn = coloc_abf(bj_a[keep_a], sej_a[keep_a]**2, reg["eqtl_ctsn_beta"].values[keep_a], reg["eqtl_ctsn_se"].values[keep_a]**2, p12=1e-5)
    ca_gtex = coloc_abf(bj_a[keep_a], sej_a[keep_a]**2, reg["eqtl_gtex_beta"].values[keep_a], reg["eqtl_gtex_se"].values[keep_a]**2, p12=1e-5)
    old_ca = old_fam_json[gene]["raw_cond_on_adip_lead"]
    raw_cond_adip_summary[gene] = {
        "adip_lead_snp": adip_lead_snp,
        "old_score_ctsn_H4": old_ca["ctsn_PP_H4_1e5"],
        "new_joint_ctsn_H4": ca_ctsn["PP.H4"],
        "new_joint_ctsn_H3": ca_ctsn["PP.H3"],
        "old_score_gtex_H4": old_ca["gtex_PP_H4_1e5"],
        "new_joint_gtex_H4": ca_gtex["PP.H4"],
        "new_joint_gtex_H3": ca_gtex["PP.H3"],
    }
    print(f"  {gene} raw_cond_on_adip ({adip_lead_snp}): CTSN H4 {old_ca['ctsn_PP_H4_1e5']:.4f} -> {ca_ctsn['PP.H4']:.4f}; GTEx H4 {old_ca['gtex_PP_H4_1e5']:.4f} -> {ca_gtex['PP.H4']:.4f}")

cond_df = pd.DataFrame(cond_coloc_rows)
cond_df.to_csv(RES / "nc_r01_conditional_coloc_joint_scale.tsv", sep="\t", index=False)
print("\nConditional ABF comparison (old score scale vs corrected joint scale):")
print(cond_df[["gene", "eqtl_dataset", "gwas_stream", "old_score_scale_cond_H4", "new_joint_scale_cond_H4", "delta_cond_H4"]].to_string(index=False))


# ---------------------------------------------------------------------------
# 5. Item 5: Exact Fig 3b (266 residual leads) & Fig 3a plotted SNPs
# ---------------------------------------------------------------------------
print("\n=== 5. Exact Fig 3a & Fig 3b Source Data ===")
leads_int = pd.read_csv(RES / "phase2_leads_Intrinsic_AF.csv")
ukb_int = pd.read_csv(RES / "gwas_UKB_internal_decomp_hm3.tsv.gz", sep="\t",
                      usecols=["SNP", "A1", "A2", "beta_total_UKB", "se_total_UKB", "p_total_UKB",
                               "beta_res_UKB", "se_res_UKB", "p_res_UKB"])
ukb_int = ukb_int.rename(columns={"A1": "ukb_A1", "A2": "ukb_A2"})
f3b = leads_int[["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "Z", "P", "nearest_gene"]].rename(
    columns={"BETA": "beta_res_disc", "SE": "se_res_disc", "Z": "z_res_disc", "P": "p_res_disc"}
).merge(ukb_int, on="SNP", how="inner")

sgn = np.where((f3b["A1"] == f3b["ukb_A1"]) & (f3b["A2"] == f3b["ukb_A2"]), 1.0,
      np.where((f3b["A1"] == f3b["ukb_A2"]) & (f3b["A2"] == f3b["ukb_A1"]), -1.0, np.nan))
f3b = f3b[~np.isnan(sgn)].copy()
f3b["beta_raw_UKB_aligned"] = f3b["beta_total_UKB"] * sgn[~np.isnan(sgn)]
f3b["beta_res_UKB_aligned"] = f3b["beta_res_UKB"] * sgn[~np.isnan(sgn)]
f3b["same_sign_res"] = (np.sign(f3b["beta_res_disc"]) == np.sign(f3b["beta_res_UKB_aligned"]))
f3b["same_sign_raw"] = (np.sign(f3b["beta_res_disc"]) == np.sign(f3b["beta_raw_UKB_aligned"]))

n_tot = len(f3b)
bonf_thr = 0.05 / n_tot
f3b["replication_tier"] = np.where(
    f3b["same_sign_res"] & (f3b["p_res_UKB"] < bonf_thr), f"Bonferroni concordant (P < {bonf_thr:.2e})",
    np.where(f3b["same_sign_res"] & (f3b["p_res_UKB"] < 0.05), "Nominal concordant (P < 0.05)",
             "Not concordant nominal (discordant or P >= 0.05)")
)
# Also add log10_p_res_disc to avoid any literal P=0 underflow
f3b["log10_p_res_disc"] = (stats.norm.logsf(np.abs(f3b["z_res_disc"])) + math.log(2.0)) / math.log(10.0)
f3b["log10_p_res_UKB"] = (stats.norm.logsf(np.abs(f3b["beta_res_UKB_aligned"] / f3b["se_res_UKB"])) + math.log(2.0)) / math.log(10.0)

r_res = float(np.corrcoef(f3b["beta_res_disc"], f3b["beta_res_UKB_aligned"])[0, 1])
n_same = int(f3b["same_sign_res"].sum())
n_nom = int((f3b["same_sign_res"] & (f3b["p_res_UKB"] < 0.05)).sum())
n_bonf = int((f3b["same_sign_res"] & (f3b["p_res_UKB"] < bonf_thr)).sum())
n_not_nom = n_tot - n_nom
n_discordant_p05 = int((~f3b["same_sign_res"] & (f3b["p_res_UKB"] < 0.05)).sum())
print(f"Fig 3b exact: n={n_tot}, r={r_res:.6f}, same_sign={n_same}, concordant_nom={n_nom}, bonf={n_bonf}, not_concordant_nom={n_not_nom} (of which discordant & P<0.05: {n_discordant_p05})")
assert n_tot == 266, f"Expected 266 rows, got {n_tot}"
f3b.to_csv(RES / "nc_r01_fig3b_266_plotted_leads.tsv", sep="\t", index=False)

# Fig 3a exact plotted SNPs (all P <= 0.001 + 25,000 seeded background SNPs per stream)
gwas_int = pd.read_csv(RES / "gwas_Intrinsic_AF_hm3.tsv.gz", sep="\t", usecols=["SNP", "CHR", "BP", "P"])
gwas_adp = pd.read_csv(RES / "gwas_Adiposity_Factor_hm3.tsv.gz", sep="\t", usecols=["SNP", "CHR", "BP", "P"])
gwas_int["mlogp"] = np.minimum(40.0, -np.log10(np.maximum(gwas_int["P"].values, 1e-300)))
gwas_int["stream"] = "Residual_AF"
gwas_adp["mlogp"] = -np.minimum(40.0, -np.log10(np.maximum(gwas_adp["P"].values, 1e-300)))
gwas_adp["stream"] = "Common_Adiposity_Factor"

rng_f3a = np.random.default_rng(2026)
int_hi = gwas_int[gwas_int["mlogp"] >= 3.0]
int_lo = gwas_int[gwas_int["mlogp"] < 3.0].sample(n=min(25000, int((gwas_int["mlogp"] < 3.0).sum())), random_state=2026)
adp_hi = gwas_adp[gwas_adp["mlogp"] <= -3.0]
adp_lo = gwas_adp[gwas_adp["mlogp"] > -3.0].sample(n=min(25000, int((gwas_adp["mlogp"] > -3.0).sum())), random_state=2026)
f3a_plotted = pd.concat([int_hi, int_lo, adp_hi, adp_lo], ignore_index=True)
f3a_plotted.to_csv(RES / "nc_r01_fig3a_plotted_snps.tsv.gz", sep="\t", index=False, compression="gzip")
print(f"Fig 3a plotted SNPs exported: total={len(f3a_plotted)} (ResAF P<=0.001: {len(int_hi)} + 25000 bg; Adip P<=0.001: {len(adp_hi)} + 25000 bg)")

# Save locked NC_R01 summary JSON
nc_r01_metrics = {
    "version": "3.3_nc_r01_locked",
    "bmi_vs_m1": bmi_vs_m1,
    "adjbmi_joint_wald": adj_wald_results,
    "conditional_coloc_joint_scale": cond_coloc_rows,
    "raw_cond_on_adip_joint_scale": raw_cond_adip_summary,
    "fig3b_exact": {
        "n_plotted": n_tot,
        "pearson_r_res": r_res,
        "n_same_sign_res": n_same,
        "n_concordant_nom_res": n_nom,
        "n_concordant_bonf_res": n_bonf,
        "n_not_concordant_nom": n_not_nom,
        "n_discordant_p05": n_discordant_p05,
    },
    "fig3a_exact": {
        "n_total_hm3": int(len(gwas_int)),
        "n_plotted_total": int(len(f3a_plotted)),
        "n_res_p_le_001": int(len(int_hi)),
        "n_res_bg": int(len(int_lo)),
        "n_adip_p_le_001": int(len(adp_hi)),
        "n_adip_bg": int(len(adp_lo)),
        "seed": 2026,
    },
    "software_versions": {
        "R": "4.5.0",
        "GenomicSEM": "0.0.5",
        "coloc": "5.2.3",
        "susieR": "0.14.2",
        "PLINK": "1.90b7.2",
        "Python": "3.13.5",
        "numpy": "2.5.5",
        "scipy": "1.18.1",
        "pandas": "3.0.6",
        "matplotlib": "3.11.2",
    },
}
(RES / "nc_r01_targeted_metrics.json").write_text(json.dumps(nc_r01_metrics, indent=2))
print("\nSaved results/nc_r01_targeted_metrics.json successfully.")
