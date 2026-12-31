#!/usr/bin/env python3
"""Redraw Figure 3 (a: Mirrored Miami; b: UKB 266 residual leads replication) directly from exact Source Data."""
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(os.environ.get("AF_GSEM_BASE", "/workspace/af_adiposity_gsem"))
RES = BASE / "results"
OUT = BASE / "submission" / "nc_R01"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.linewidth": 0.7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

f3a = pd.read_csv(RES / "nc_r01_fig3a_plotted_snps.tsv.gz", sep="\t")
f3b = pd.read_csv(RES / "nc_r01_fig3b_266_plotted_leads.tsv", sep="\t")
leads_int = pd.read_csv(RES / "phase2_leads_Intrinsic_AF.csv")
leads_adp = pd.read_csv(RES / "phase2_leads_Adiposity_Factor.csv")
rb = json.loads((RES / "v31_replication_benchmark.json").read_text())

chr_len = f3a.groupby("CHR")["BP"].max().reset_index().sort_values("CHR")
chr_len["offset"] = chr_len["BP"].shift(1, fill_value=0).cumsum()
chr_len["center"] = chr_len["offset"] + chr_len["BP"] / 2.0
off_map = dict(zip(chr_len["CHR"], chr_len["offset"]))

f3a["pos"] = f3a["BP"] + f3a["CHR"].map(off_map)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11.2, 8.8), gridspec_kw={"height_ratios": [1.22, 1.0]})
fig.subplots_adjust(hspace=0.34, left=0.075, right=0.98, top=0.94, bottom=0.085)

for stream, odd_col, even_col in [
    ("Residual_AF", "#1B4F72", "#5DADE2"),
    ("Common_Adiposity_Factor", "#922B21", "#E6B0AA"),
]:
    sub = f3a[f3a["stream"] == stream]
    odd = sub[sub["CHR"] % 2 == 1]
    evn = sub[sub["CHR"] % 2 == 0]
    ax1.scatter(odd["pos"], odd["mlogp"], s=3.0, c=odd_col, alpha=0.75, linewidths=0, rasterized=True)
    ax1.scatter(evn["pos"], evn["mlogp"], s=3.0, c=even_col, alpha=0.75, linewidths=0, rasterized=True)

ax1.axhline(0, color="#222222", lw=0.7)
gws = -np.log10(5e-8)
ax1.axhline(gws, color="#C83E37", lw=0.7, ls="--")
ax1.axhline(-gws, color="#C83E37", lw=0.7, ls="--")

top_int = ["PITX2", "ZFHX3", "PRRX1", "CAV1", "TBX5", "TTN", "FAM13B", "KCNN3"]
li = leads_int[leads_int["nearest_gene"].isin(top_int)].sort_values("P").drop_duplicates("nearest_gene").copy()
li["pos"] = li["BP"] + li["CHR"].map(off_map)
li["y"] = np.minimum(40.0, -np.log10(np.maximum(li["P"].values, 1e-300)))
int_offsets = {"PITX2": (-3e7, 3.8), "ZFHX3": (0, 3.8), "PRRX1": (4e7, 3.8), "CAV1": (0, 3.8),
               "TBX5": (0, 3.8), "TTN": (0, 3.8), "FAM13B": (5e7, 3.8), "KCNN3": (-6e7, 3.8)}
for _, r in li.iterrows():
    dx, dy = int_offsets.get(r["nearest_gene"], (0, 2.5))
    ax1.annotate(r["nearest_gene"], xy=(r["pos"], r["y"]), xytext=(r["pos"] + dx, min(44.5, r["y"] + dy)),
                 fontsize=7.5, fontweight="bold", fontstyle="italic", color="#0B2545", ha="center",
                 arrowprops=dict(arrowstyle="-", color="#666666", lw=0.45))

top_adp = ["FTO", "MC4R", "TMEM18", "GNPDA2", "SEC16B", "BDNF", "NEGR1"]
la = leads_adp[leads_adp["nearest_gene"].isin(top_adp)].sort_values("P").drop_duplicates("nearest_gene").copy()
la["pos"] = la["BP"] + la["CHR"].map(off_map)
la["y"] = -np.minimum(40.0, -np.log10(np.maximum(la["P"].values, 1e-300)))
adp_offsets = {"FTO": (0, -4.0), "MC4R": (3e7, -4.0), "TMEM18": (1.1e8, -4.0), "GNPDA2": (0, -4.0),
               "SEC16B": (-6e7, -4.0), "BDNF": (0, -4.0), "NEGR1": (-5e7, -4.0)}
for _, r in la.iterrows():
    dx, dy = adp_offsets.get(r["nearest_gene"], (0, -3.0))
    ax1.annotate(r["nearest_gene"], xy=(r["pos"], r["y"]), xytext=(r["pos"] + dx, max(-44.8, r["y"] + dy)),
                 fontsize=7.5, fontweight="bold", fontstyle="italic", color="#7B1E1E", ha="center",
                 arrowprops=dict(arrowstyle="-", color="#666666", lw=0.45))

ax1.text(chr_len["offset"].max() * 0.01, 51.0,
         "Residual AF independent of modelled common adiposity (266 lead loci; 92.94% h² retained)",
         fontsize=8.2, fontweight="bold", color="#1B365D", va="top")
ax1.text(chr_len["offset"].max() * 0.30, -51.0,
         "Common adiposity factor (605 lead loci; not adiposity-mediated AF loci)",
         fontsize=8.2, fontweight="bold", color="#922B21", va="bottom")

ax1.set_xticks(chr_len["center"].values)
ax1.set_xticklabels([str(c) if c <= 18 or c in (20, 22) else "" for c in chr_len["CHR"]], fontsize=7.5)
ax1.set_ylim(-53.5, 53.5)
ax1.set_yticks([-40, -20, 0, 20, 40])
ax1.set_yticklabels(["40", "20", "0", "20", "40"])
ax1.set_xlabel("Chromosome", fontsize=8.8)
ax1.set_ylabel("−log₁₀(P)", fontsize=8.8)
ax1.set_title("Genome-wide GWAS-by-subtraction decomposition across 1,127,630 HapMap3 SNPs (plotted n = 153,353; capped at 40)",
              fontsize=9.4, fontweight="bold", loc="left", pad=8)
ax1.text(-0.055, 1.05, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="top")
ax1.grid(axis="y", color="#EFEFEF", lw=0.5)

n_tot = len(f3b)
bonf_thr = 0.05 / n_tot
tiers = [
    (f"Bonferroni concordant (P < {bonf_thr:.2e})", f"Bonferroni concordant (n = {int((f3b['replication_tier'].str.startswith('Bonferroni')).sum())})", "#1B365D"),
    ("Nominal concordant (P < 0.05)", f"Nominal concordant (n = {int((f3b['replication_tier'].str.startswith('Nominal')).sum())})", "#008080"),
    ("Not concordant nominal (discordant or P >= 0.05)", f"Not concordant nominal (n = {int((f3b['replication_tier'].str.startswith('Not concordant')).sum())})", "#95A5A6"),
]

ax2.axhline(0, color="#888888", lw=0.6, ls="--")
ax2.axvline(0, color="#888888", lw=0.6, ls="--")

x_all = f3b["beta_res_disc"].values
y_all = f3b["beta_res_UKB_aligned"].values
slope, intercept = np.polyfit(x_all, y_all, 1)
xs = np.linspace(x_all.min(), x_all.max(), 100)
ax2.plot(xs, slope * xs + intercept, color="#222222", lw=0.9, ls=":")

for raw_lbl, leg_lbl, col in tiers:
    sub = f3b[f3b["replication_tier"] == raw_lbl]
    ax2.scatter(sub["beta_res_disc"], sub["beta_res_UKB_aligned"], s=18, c=col, alpha=0.85,
                edgecolors="white", linewidths=0.25, label=leg_lbl, zorder=3)

lbl_genes = ["PITX2", "ZFHX3", "CAV1", "PRRX1", "TBX5", "TTN", "FAM13B"]
lg = f3b[f3b["nearest_gene"].isin(lbl_genes)].copy()
lg["abs_b"] = lg["beta_res_disc"].abs()
lg = lg.sort_values("abs_b", ascending=False).drop_duplicates("nearest_gene")
g_off = {"PITX2": (0.018, -0.002), "ZFHX3": (-0.018, 0.003), "CAV1": (-0.018, 0.016),
         "PRRX1": (-0.024, -0.022), "TBX5": (0.018, -0.018), "TTN": (-0.018, 0.002), "FAM13B": (0.018, 0.008)}
for _, r in lg.iterrows():
    dx, dy = g_off.get(r["nearest_gene"], (0.01, 0.01))
    ax2.annotate(r["nearest_gene"], xy=(r["beta_res_disc"], r["beta_res_UKB_aligned"]),
                 xytext=(r["beta_res_disc"] + dx, r["beta_res_UKB_aligned"] + dy),
                 fontsize=7.5, fontweight="bold", fontstyle="italic", color="#111111",
                 arrowprops=dict(arrowstyle="-", color="#666666", lw=0.45))

r266_res = rb["residual_266_leads"]["residual_AF"]
r266_raw = rb["residual_266_leads"]["raw_AF"]
r425_res = rb["discovery_425_loci"]["residual_AF"]
r425_raw = rb["discovery_425_loci"]["raw_AF"]
box_txt = (
    f"266 residual leads (UKB, shared adiposity inputs):\n"
    f"  Residual AF: r = {r266_res['pearson_r']:.3f} ({r266_res['pct_same_sign']:.1f}% conc., {r266_res['pct_bonf']:.1f}% Bonf.)\n"
    f"  Raw AF:      r = {r266_raw['pearson_r']:.3f} ({r266_raw['pct_same_sign']:.1f}% conc., {r266_raw['pct_bonf']:.1f}% Bonf.)\n"
    f"All 425 testable AF loci (UKB):\n"
    f"  Residual AF: r = {r425_res['pearson_r']:.3f} ({r425_res['pct_same_sign']:.1f}% conc.)\n"
    f"  Raw AF:      r = {r425_raw['pearson_r']:.3f} ({r425_raw['pct_same_sign']:.1f}% conc.)"
)
ax2.text(0.015, 0.96, box_txt, transform=ax2.transAxes, fontsize=7.3, family="DejaVu Sans",
         va="top", ha="left", bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC", lw=0.7))

ax2.set_xlabel("Discovery residual AF effect (β_res, disc)", fontsize=8.8)
ax2.set_ylabel("UK Biobank internal residual AF effect (β_res, UKB)", fontsize=8.8)
ax2.set_title("AF-outcome cohort replication of all 266 discovery residual AF leads in UK Biobank (shared adiposity GWAS inputs)",
              fontsize=9.4, fontweight="bold", loc="left", pad=8)
ax2.text(-0.055, 1.05, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="top")
ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.8, title="UKB internal residual AF tier", title_fontsize=7.8)
ax2.set_ylim(-0.080, 0.082)
ax2.set_xlim(-0.075, 0.078)
ax2.grid(color="#F2F2F2", lw=0.5)

fig.savefig(OUT / "Fig3_GWAS_by_Subtraction_Miami.png", dpi=300)
fig.savefig(OUT / "Fig3_GWAS_by_Subtraction_Miami.pdf")
plt.close(fig)
print("Redrew Fig3_GWAS_by_Subtraction_Miami.png and .pdf successfully.")
