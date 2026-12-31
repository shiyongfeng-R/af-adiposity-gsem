#!/usr/bin/env python3
"""Build submission/nc_R01_1 from the nc_R01 build scripts without modifying nc_R01, nc_final, or v3."""
import hashlib
import os
import subprocess
from pathlib import Path

BASE = Path(os.environ.get("AF_GSEM_BASE", "/workspace/af_adiposity_gsem"))
SRC24 = BASE / "scripts" / "24_build_nc_r01_package.py"
OUT_PKG = BASE / "scripts" / "25_build_nc_r01_1_from_r01.py"
NC_R01 = BASE / "submission" / "nc_R01"
OUT = BASE / "submission" / "nc_R01_1"
PROTECTED = [NC_R01, BASE / "submission" / "nc_final", BASE / "submission" / "v3"]


def snapshot(folder: Path) -> dict:
    return {p.name: hashlib.md5(p.read_bytes()).hexdigest() for p in sorted(folder.iterdir()) if p.is_file()}


before = {str(p): snapshot(p) for p in PROTECTED}

pkg = SRC24.read_text()
pkg = pkg.replace("submission/nc_R01/", "submission/nc_R01_1/")
pkg = pkg.replace('BASE / "submission" / "nc_R01"', 'BASE / "submission" / "nc_R01_1"')
pkg = pkg.replace('scripts" / "24_build_nc_r01_docx_builder.py"', 'scripts" / "25_build_nc_r01_1_docx_builder.py"')
pkg = pkg.replace("NC_R01", "NC_R01_1")
assert 'submission" / "nc_R01"' not in pkg, "nc_R01 path remains"
assert "24_build_nc_r01_docx_builder.py" not in pkg

inject = r'''
# --- nc_R01_1 targeted consistency fixes ---
SW = json.loads((RES / "nc_r01_1_software_versions.json").read_text())
COND = pd.read_csv(RES / "nc_r01_conditional_coloc_joint_scale.tsv", sep="\t")

def _cond_h4(gene, eqtl, stream):
    row = COND[(COND["gene"] == gene) & (COND["eqtl_dataset"] == eqtl) & (COND["gwas_stream"] == stream)]
    assert len(row) == 1, (gene, eqtl, stream, len(row))
    return float(row.iloc[0]["new_joint_scale_cond_H4"])

H4_CTSN = _cond_h4("FAM13B", "CTSN_LAA", "Discovery_Residual")
H4_GTEX = _cond_h4("FAM13B", "GTEx_HAA", "Discovery_Residual")

def _rver(built):
    m = re.search(r"R\s+([0-9]+\.[0-9]+\.[0-9]+)", built)
    assert m, built
    return m.group(1)

r_versions = {_rver(v["Built"]) for k, v in SW["project_rlib"].items() if k in {"GenomicSEM", "coloc", "susieR"}}
rds_versions = set(SW["rds_writer_version"].values())
assert r_versions == {"4.5.0"}, r_versions
assert rds_versions == {"4.5.0"}, rds_versions

def _apt_ver(pkg_name):
    raw = SW["apt_install_log"]["packages"][pkg_name]
    m = re.match(r"([0-9]+(?:\.[0-9]+)+)", raw)
    assert m, (pkg_name, raw)
    return m.group(1)

R_VER = "4.5.0"
GSEM_VER = SW["project_rlib"]["GenomicSEM"]["Version"]
COLOC_VER = SW["project_rlib"]["coloc"]["Version"]
SUSIE_VER = SW["project_rlib"]["susieR"]["Version"]
DT_VER = _apt_ver("r-cran-data.table")
GG_VER = _apt_ver("r-cran-ggplot2")
PW_VER = _apt_ver("r-cran-patchwork")
JL_VER = _apt_ver("r-cran-jsonlite")
PY_VER = SW["python"]["python"]
NP_VER = SW["python"]["packages"]["numpy"]
SP_VER = SW["python"]["packages"]["scipy"]
PD_VER = SW["python"]["packages"]["pandas"]
MPL_VER = SW["python"]["packages"]["matplotlib"]
PLINK_VER = re.search(r"v([0-9]+\.[0-9]+b[0-9.]+)", SW["plink"]).group(1)
ADJ = M_R01["adjbmi_joint_wald"]["AF_Yuan"]
'''

edits = r'''
code = must_replace(
    code,
    """f"{fmt_num(adj_ci_yuan['joint_R2_pct'], 2)}% (95% CI {fmt_num(adj_ci_yuan['ci95_lo_pct'], 2)}–"\n    f"{fmt_num(adj_ci_yuan['ci95_hi_pct'], 2)}%) of AF heritability, while epicardial adipose tissue (EAT)—which \"""",
    """f"{fmt_num(ADJ['r2_point_pct'], 2)}% (3-df Wald *P* = {fmt_num(ADJ['wald_p_df3'], 3)}; bounded 95% CI "\n    f"{fmt_num(ADJ['ncx2_bounded_95ci_pct'][0], 2)}–{fmt_num(ADJ['ncx2_bounded_95ci_pct'][1], 2)}%) of AF heritability, while epicardial adipose tissue (EAT)—which \"""",
    "DISCUSSION_MRI_CI",
)
code = must_replace(
    code,
    """f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_onesided_95_upper_pct'], 2)}%) in UK Biobank "\n    f"(**Table 1**, **Fig. 2a**). Exploratory sex-stratified UK Biobank M1 models yi""",
    """f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_onesided_95_upper_pct'], 2)}%) "\n    f"(**Table 1**, **Fig. 2a**). Exploratory sex-stratified UK Biobank M1 models yi""",
    "DUP_IN_UKB",
)
code = must_replace(
    code,
    """f"subtraction for eQTL unmasking. Although *FAM13B* is an established experimental AF effector gene—where *FAM13B* siRNA knockdown "\n    f"altered late sodium current and calcium transients in human stem-cell-derived cardiomyocytes and "\n    f"*Fam13b* knockout mice exhibited prolonged P-wave and QT intervals with increased susceptibility to "\n    f"pacing-induced arrhythmias^[{cite('tchou2023')}]—and prior multi-omic obesity–AF analyses^[{cite('wu2026')}] "\n    f"and atrial eQTL studies^[{cite('leblanc2024')}] already prioritising cardiac loci (Supplementary Table 11), \"""",
    """f"subtraction for eQTL unmasking. Although *FAM13B* is an established experimental AF effector gene—"\n    f"*FAM13B* siRNA knockdown altered late sodium current and calcium transients in human stem-cell-derived "\n    f"cardiomyocytes, and *Fam13b* knockout mice exhibited prolonged P-wave and QT intervals with increased "\n    f"susceptibility to pacing-induced arrhythmias^[{cite('tchou2023')}]—and although prior multi-omic "\n    f"obesity–AF analyses^[{cite('wu2026')}] and atrial eQTL studies^[{cite('leblanc2024')}] had already "\n    f"prioritised cardiac loci (Supplementary Table 11), \"""",
    "WU_GRAMMAR",
)
code = must_replace(
    code,
    """f"noting that conditioned *β* and SE estimates are on the GWAS-by-subtraction residual scale derived from "\n    f"approximate summary-level conditioning using 1000 Genomes European LD rather than individual-level "\n    f"joint-regression effects""",
    """f"noting that conditioned *β* and SE estimates were rescaled to the approximate two-SNP joint conditional "\n    f"scale (*β*_{{joint}} = *β** / (1 − *r*²), SE_{{joint}} = SE / √(1 − *r*²)) after summary-level "\n    f"conditioning using 1000 Genomes European LD, rather than retained on the residual score scale or treated "\n    f"as individual-level joint-regression effects""",
    "METHODS_JOINT_SCALE",
)
code = must_replace(
    code,
    "conditioned *β* and SE estimates are on the GWAS-by-subtraction residual scale rather than individual-level joint-regression effects. Conditional coloc.abf used priors *p*_{1} = 10^(−4), *p*_{2} = 10^(−4), *p*_{12} = 10^(−5); for Discovery Residual AF at *FAM13B*, conditional PP.H4 = 0.8486 (CTSN) and 0.4242 (GTEx HAA).",
    "conditioned *β* and SE estimates were rescaled to the approximate two-SNP joint conditional scale (*β*_{joint} = *β** / (1 − *r*²), SE_{joint} = SE / √(1 − *r*²)) rather than retained on the residual score scale or treated as individual-level joint-regression effects. Conditional coloc.abf used priors *p*_{1} = 10^(−4), *p*_{2} = 10^(−4), *p*_{12} = 10^(−5); for Discovery Residual AF at *FAM13B*, joint-scale conditional PP.H4 = " + f"{H4_CTSN:.4f}" + " (CTSN) and " + f"{H4_GTEX:.4f}" + " (GTEx HAA). Supplementary Data 12 compares the residual-score-scale and joint-scale conditional PP.H4 values.",
    "ST8_JOINT_SCALE",
)
old_sw = (
    'f"R 4.5.0 (GenomicSEM 0.0.5, coloc 5.2.3, susieR 0.14.2), PLINK 1.90b7.2, and Python 3.13.5 "\n'
    '    f"(numpy 2.5.5, scipy 1.18.1, pandas 3.0.6, matplotlib 3.11.2)."'
)
new_sw = (
    'f"R {R_VER} (GenomicSEM {GSEM_VER}, coloc {COLOC_VER}, susieR {SUSIE_VER}, data.table {DT_VER}, "\n'
    '    f"ggplot2 {GG_VER}, patchwork {PW_VER}, jsonlite {JL_VER}), PLINK {PLINK_VER}, and Python {PY_VER} "\n'
    '    f"(numpy {NP_VER}, scipy {SP_VER}, pandas {PD_VER}, matplotlib {MPL_VER})."'
)
code = must_replace(code, old_sw, new_sw, "SOFTWARE_VERSIONS")
'''

anchor = "OUT_SCRIPT.write_text(code)"
assert pkg.count(anchor) == 1
pkg = pkg.replace(anchor, inject + "\n" + edits + "\n" + anchor, 1)
OUT_PKG.write_text(pkg)
print("wrote", OUT_PKG)

res = subprocess.run(["python3", str(OUT_PKG)], cwd=str(BASE), capture_output=True, text=True)
print(res.stdout[-4000:])
print(res.stderr[-4000:])
if res.returncode != 0:
    raise SystemExit(res.returncode)

after = {str(p): snapshot(p) for p in PROTECTED}
assert before == after, "Protected submission folders changed"
print("protected folders unchanged")
print("nc_R01_1 files", sorted(p.name for p in OUT.iterdir()) if OUT.exists() else "MISSING")
