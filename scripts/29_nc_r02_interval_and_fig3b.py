#!/usr/bin/env python3
"""NC R02: conservative projection interval for adjusted-MRI joint R2, coverage simulation, and Figure 3b discovery raw AF columns."""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
from scipy import stats
from scipy.optimize import brentq, minimize

BASE = Path("/workspace/af_adiposity_gsem")
RES = BASE / "results"


def vech_to_sym(v, k):
    M = np.zeros((k, k))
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


S = pd.read_csv(RES / "nc_r01_adjbmi5_S.csv", index_col=0).values
V = pd.read_csv(RES / "nc_r01_adjbmi5_V.csv", index_col=0).values
S9 = pd.read_csv(RES / "nc_r01_ldsc9_S.csv", index_col=0).values

rng = np.random.default_rng(20261231)
rng.standard_normal((20000, len(sym_to_vech(S9))))
Vs = 0.5 * (V + V.T)
ea, va = np.linalg.eigh(Vs)
L = va @ np.diag(np.sqrt(np.maximum(ea, 0.0)))
vech = sym_to_vech(S)
draws = vech[None, :] + rng.standard_normal((50000, len(vech))) @ L.T


def coef_and_cov(out_idx):
    d = np.sqrt(np.diag(S))
    R = S / np.outer(d, d)
    A = R[:3, :3]
    b = np.linalg.solve(A, R[:3, out_idx])
    bs = []
    for k in range(len(draws)):
        Sm = vech_to_sym(draws[k], 5)
        diag = np.diag(Sm)
        if np.any(diag <= 0):
            continue
        dm = np.sqrt(diag)
        Rm = Sm / np.outer(dm, dm)
        Rxxm = Rm[:3, :3]
        if np.linalg.det(Rxxm) <= 1e-6:
            continue
        bm = np.linalg.solve(Rxxm, Rm[:3, out_idx])
        r2m = float(Rm[:3, out_idx] @ bm)
        if np.all(np.isfinite(bm)) and np.isfinite(r2m):
            bs.append(bm)
    return b, A, np.cov(np.array(bs), rowvar=False)


def boundary_extrema(b, A, C, q):
    Lc = np.linalg.cholesky(C)
    M = Lc.T @ A @ Lc
    z0 = np.linalg.solve(Lc, b)
    evals = np.linalg.eigvalsh(M)

    def g(lam):
        z = lam * np.linalg.solve(lam * np.eye(3) - M, z0)
        return float((z - z0) @ (z - z0) - q)

    roots = []
    edges = [-50.0, *evals.tolist(), 50.0]
    for lo, hi in zip(edges[:-1], edges[1:]):
        eps = 1e-8 * max(1.0, abs(lo), abs(hi))
        a, c = lo + eps, hi - eps
        if not a < c:
            continue
        xs = np.linspace(a, c, 80)
        vals = [g(x) for x in xs]
        for i in range(len(xs) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
                roots.append(brentq(g, xs[i], xs[i + 1]))
    rvals = []
    for lam in roots:
        z = lam * np.linalg.solve(lam * np.eye(3) - M, z0)
        beta = Lc @ z
        rvals.append(float(beta @ A @ beta))
    return rvals


def projection_interval(b, A, C, level=0.95):
    q = float(stats.chi2.ppf(level, 3))
    wald = float(b @ np.linalg.solve(C, b))
    vals = boundary_extrema(b, A, C, q)
    if len(vals) < 2:
        raise RuntimeError("projection critical points not found")
    lo = 0.0 if wald <= q else float(min(vals))
    hi = float(max(vals))
    return lo, hi, wald, q


def optimizer_check(b, A, C):
    q = float(stats.chi2.ppf(0.95, 3))
    Lc = np.linalg.cholesky(C)
    z0 = np.linalg.solve(Lc, b)
    M = Lc.T @ A @ Lc
    rad = math.sqrt(q)
    best_hi = -1e9
    best_lo = 1e9
    rng2 = np.random.default_rng(7)
    cons = {"type": "eq", "fun": lambda z: np.sum((z - z0) ** 2) - q}
    for _ in range(30):
        u = rng2.normal(size=3)
        u = u / np.linalg.norm(u)
        for sign in (1.0, -1.0):
            start = z0 + sign * rad * u
            hi = minimize(lambda z: -float(z @ M @ z), start, constraints=cons)
            lo = minimize(lambda z: float(z @ M @ z), start, constraints=cons)
            best_hi = max(best_hi, -float(hi.fun))
            best_lo = min(best_lo, float(lo.fun))
    return best_lo, best_hi


locked = json.loads((RES / "nc_r01_targeted_metrics.json").read_text())
interval_results = {}
coverage_rows = []

for name, idx in [("AF_Yuan", 3), ("AF_UKB", 4)]:
    b, A, C = coef_and_cov(idx)
    se = np.sqrt(np.diag(C))
    assert np.allclose(se, locked["adjbmi_joint_wald"][name]["se_mvn"], rtol=0, atol=1e-12)
    r2 = float(b @ A @ b)
    assert abs(r2 * 100 - locked["adjbmi_joint_wald"][name]["r2_point_pct"]) < 1e-10
    lo, hi, wald, q = projection_interval(b, A, C)
    opt_lo, opt_hi = optimizer_check(b, A, C)
    assert abs(opt_hi - hi) < 1e-6, (name, opt_hi, hi)
    chi2 = float(b @ np.linalg.solve(C, b))
    p = float(stats.chi2.sf(chi2, 3))
    assert abs(chi2 - locked["adjbmi_joint_wald"][name]["wald_chi2_df3"]) < 1e-10
    assert abs(p - locked["adjbmi_joint_wald"][name]["wald_p_df3"]) < 1e-12

    evals, evecs = np.linalg.eigh(A)
    settings = {"null": np.zeros(3), "observed": b.copy(), "double_observed": 2 * b}
    for tag, vec in [("min_eig_direction", evecs[:, 0]), ("max_eig_direction", evecs[:, -1])]:
        for target in [r2, 0.01, 0.02]:
            scale = math.sqrt(target / float(vec @ A @ vec))
            settings[f"{tag}_R2_{target:.6f}"] = scale * vec

    sim_rng = np.random.default_rng(20270101)
    nsim = 5000
    Lc = np.linalg.cholesky(C)
    cov_detail = []
    for label, beta in settings.items():
        true_r2 = float(beta @ A @ beta)
        sims = beta + sim_rng.standard_normal((nsim, 3)) @ Lc.T
        cover = 0
        for k in range(nsim):
            ilo, ihi, _, _ = projection_interval(sims[k], A, C)
            if ilo - 1e-14 <= true_r2 <= ihi + 1e-14:
                cover += 1
        cov = cover / nsim
        assert cov >= 0.95, (name, label, cov)
        cov_detail.append({
            "setting": label,
            "true_r2_pct": true_r2 * 100,
            "n_sim": nsim,
            "coverage": cov,
        })
        coverage_rows.append({"cohort": name, **cov_detail[-1]})
        print(name, label, f"coverage={cov:.4f}")

    interval_results[name] = {
        "r2_point_pct": r2 * 100,
        "b_std": [float(x) for x in b],
        "se_mvn": [float(x) for x in se],
        "wald_chi2_df3": chi2,
        "wald_p_df3": p,
        "ellipsoid_chi2_3_95": q,
        "origin_inside_95_ellipsoid": bool(wald <= q),
        "projection_95ci_pct": [lo * 100, hi * 100],
        "optimizer_boundary_max_pct": opt_hi * 100,
        "eigenvalues_C_A": sorted(float(x) for x in np.linalg.eigvals(C @ A).real),
        "coverage": cov_detail,
        "previous_mean_eigenvalue_scaled_bounded_95ci_pct": locked["adjbmi_joint_wald"][name]["ncx2_bounded_95ci_pct"],
    }
    print(name, "projection CI %", lo * 100, hi * 100)

pd.DataFrame(coverage_rows).to_csv(RES / "nc_r02_mri_projection_coverage.tsv", sep="\t", index=False)

# Figure 3b discovery raw AF effects from the liability-scale summary statistics used by the replication benchmark.
f3b = pd.read_csv(RES / "nc_r01_fig3b_266_plotted_leads.tsv", sep="\t")
ss7 = rdata.read_rds(str(RES / "sumstats_7traits_hm3_liab.rds"))
raw = ss7[["SNP", "A1", "A2", "beta.AF_Yuan", "se.AF_Yuan"]].rename(
    columns={"A1": "raw_disc_A1", "A2": "raw_disc_A2", "beta.AF_Yuan": "beta_raw_disc_ss7", "se.AF_Yuan": "se_raw_disc"}
)
m = f3b.merge(raw, on="SNP", how="left")
assert len(m) == 266 and m["beta_raw_disc_ss7"].notna().all()
same = (m["A1"] == m["raw_disc_A1"]) & (m["A2"] == m["raw_disc_A2"])
flip = (m["A1"] == m["raw_disc_A2"]) & (m["A2"] == m["raw_disc_A1"])
assert bool((same | flip).all())
# Align discovery raw effect to the residual discovery effect allele (A1/A2 already stored).
m["beta_raw_disc"] = np.where(same, m["beta_raw_disc_ss7"], -m["beta_raw_disc_ss7"])
m["same_sign_raw_benchmark"] = np.sign(m["beta_raw_disc"]) == np.sign(m["beta_raw_UKB_aligned"])
r_raw = float(np.corrcoef(m["beta_raw_disc"], m["beta_raw_UKB_aligned"])[0, 1])
n_same = int(m["same_sign_raw_benchmark"].sum())
n_nom = int((m["same_sign_raw_benchmark"] & (m["p_total_UKB"] < 0.05)).sum())
n_bonf = int((m["same_sign_raw_benchmark"] & (m["p_total_UKB"] < 0.05 / 266)).sum())
assert abs(r_raw - 0.957182) < 5e-6, r_raw
assert (n_same, n_nom, n_bonf) == (263, 226, 126)
m = m.drop(columns=["beta_raw_disc_ss7"])
# Place discovery raw columns beside the residual discovery columns.
cols = list(f3b.columns)
insert_at = cols.index("beta_res_disc")
new_cols = cols[:insert_at] + ["beta_raw_disc", "se_raw_disc", "raw_disc_A1", "raw_disc_A2"] + cols[insert_at:]
if "same_sign_raw" in new_cols:
    new_cols.insert(new_cols.index("same_sign_raw") + 1, "same_sign_raw_benchmark")
m = m[new_cols]
m.to_csv(RES / "nc_r02_fig3b_266_plotted_leads.tsv", sep="\t", index=False)
print("fig3b raw r", r_raw, n_same, n_nom, n_bonf)

out = {
    "version": "3.4_nc_r02_locked",
    "source_metrics": "nc_r01_targeted_metrics.json",
    "adjbmi_projection_interval": interval_results,
    "fig3b_raw_benchmark": {
        "n_plotted": 266,
        "pearson_r_raw": r_raw,
        "n_same_sign_raw": n_same,
        "n_concordant_nom_raw": n_nom,
        "n_concordant_bonf_raw": n_bonf,
        "discovery_raw_source": "sumstats_7traits_hm3_liab.rds beta.AF_Yuan, aligned to the residual discovery effect allele",
    },
    "software_versions": locked["software_versions"],
}
(RES / "nc_r02_locked_metrics.json").write_text(json.dumps(out, indent=2) + "\n")
print("wrote locked metrics")
