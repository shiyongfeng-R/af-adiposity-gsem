#!/usr/bin/env python3
"""Harmonize 14 sex-stratified GWAS (7 Female + 7 Male) to HapMap3 SNPs."""
import gzip
import json
import math
from pathlib import Path

BASE = Path("/workspace/af_adiposity_gsem")
RAW  = BASE / "raw"
RAW_SEX = RAW / "sex_strat"
OUT  = BASE / "prepped_sex"
OUT.mkdir(parents=True, exist_ok=True)

HM3_REF = BASE / "prepped" / "hm3_ref_grch38.tsv"
hm3_snps = set()
with open(HM3_REF) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix_snp = hdr.index("SNP") if "SNP" in hdr else 0
    for line in f:
        hm3_snps.add(line.rstrip("\n").split("\t")[ix_snp])
print(f"Loaded {len(hm3_snps)} HapMap3 reference SNPs", flush=True)

VALID_A = {"A", "C", "G", "T"}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except Exception:
        return None

def write_prepped(name, row_iter):
    out_path = OUT / f"hm3_{name}.tsv.gz"
    kept = 0
    seen = set()
    with gzip.open(out_path, "wt") as o:
        o.write("SNP\tA1\tA2\tBETA\tSE\tP\tMAF\tN\tINFO\n")
        for rsid, a1, a2, beta_s, se_s, p_s, af_s, n_s, info_s in row_iter:
            if not rsid or rsid not in hm3_snps or rsid in seen:
                continue
            a1 = a1.upper(); a2 = a2.upper()
            if a1 not in VALID_A or a2 not in VALID_A or a1 == a2 or COMP[a1] == a2:
                continue
            beta = fnum(beta_s); se = fnum(se_s); p = fnum(p_s); af = fnum(af_s); n = fnum(n_s)
            if beta is None or se is None or se <= 0 or p is None or p <= 0 or p > 1 or n is None or n <= 0:
                continue
            if af is not None:
                maf = min(af, 1.0 - af)
                if maf < 0.01:
                    continue
            else:
                maf = 0.25
            if info_s is not None:
                info = fnum(info_s)
                if info is None or info < 0.9:
                    continue
            else:
                info = 1.0
            seen.add(rsid)
            o.write(f"{rsid}\t{a1}\t{a2}\t{beta}\t{se}\t{p}\t{maf:.5f}\t{n:.1f}\t{info:.4f}\n")
            kept += 1
    print(f"Harmonized {name}: {kept} HM3 SNPs", flush=True)
    return kept

report = {}

# 1. Pulit 2019 Zenodo (BMI & WHR, Female & Male)
pulit_map = [
    ("BMI_F", RAW_SEX / "bmi.females.zenodo.txt.gz"),
    ("BMI_M", RAW_SEX / "bmi.males.zenodo.txt.gz"),
    ("WHR_F", RAW_SEX / "whr.females.zenodo.txt.gz"),
    ("WHR_M", RAW_SEX / "whr.males.zenodo.txt.gz"),
]
for name, path in pulit_map:
    def it_pulit(p=path):
        with gzip.open(p, "rt") as f:
            h = f.readline().strip().split()
            ix = {k: i for i, k in enumerate(h)}
            for line in f:
                parts = line.strip().split()
                if len(parts) < 10:
                    continue
                rsid = parts[ix["SNP"]].split(":")[0]
                yield (rsid, parts[ix["Tested_Allele"]], parts[ix["Other_Allele"]],
                       parts[ix["BETA"]], parts[ix["SE"]], parts[ix["P"]],
                       parts[ix["Freq_Tested_Allele"]], parts[ix["N"]], parts[ix["INFO"]])
    report[name] = write_prepped(name, it_pulit())

# 2. Neale UKB (BFpct 23099_irnt & AF I48, Female & Male)
# Load neale_variants HM3 subset into dict once (fast: ~1.2M entries!)
print("Indexing Neale HM3 variants...", flush=True)
neale_hm3 = {}
with gzip.open(RAW / "neale_variants.tsv.bgz", "rt") as fv:
    hv = fv.readline().rstrip("\n").split("\t")
    iv = {k: i for i, k in enumerate(hv)}
    for line in fv:
        p = line.rstrip("\n").split("\t")
        rsid = p[iv["rsid"]]
        if rsid in hm3_snps:
            neale_hm3[p[iv["variant"]]] = (rsid, p[iv["alt"]], p[iv["ref"]], p[iv["AF"]], p[iv["info"]])
print(f"Indexed {len(neale_hm3)} Neale HM3 variants", flush=True)

NEFF_AF_F = 4.0 / (1.0 / 1981.0 + 1.0 / 192193.0)   # 7843.16
NEFF_AF_M = 4.0 / (1.0 / 4375.0 + 1.0 / 162645.0)   # 17041.61

neale_map = [
    ("BFpct_F", RAW_SEX / "23099_irnt.female.tsv.bgz", None),
    ("BFpct_M", RAW_SEX / "23099_irnt.male.tsv.bgz", None),
    ("AF_F",    RAW_SEX / "I48.female.tsv.bgz", NEFF_AF_F),
    ("AF_M",    RAW_SEX / "I48.male.tsv.bgz",   NEFF_AF_M),
]
for name, path, const_n in neale_map:
    def it_neale(p=path, cn=const_n):
        with gzip.open(p, "rt") as fg:
            hg = fg.readline().rstrip("\n").split("\t")
            ig = {k: i for i, k in enumerate(hg)}
            for line in fg:
                g = line.rstrip("\n").split("\t")
                v = neale_hm3.get(g[ig["variant"]])
                if v is None:
                    continue
                if g[ig["low_confidence_variant"]].lower() == "true":
                    continue
                rsid, alt, ref, af, info = v
                n_val = cn if cn is not None else g[ig["n_complete_samples"]]
                yield (rsid, alt, ref, g[ig["beta"]], g[ig["se"]], g[ig["pval"]], af, n_val, info)
    report[name] = write_prepped(name, it_neale())

# 3. Agrawal 2022 MRI sex-stratified (Female N=20038, Male N=19038)
for sex, s_code, n_val in [("Female", "F", 20038), ("Male", "M", 19038)]:
    for tr in ["vat", "asat", "gfat"]:
        name = f"{tr.upper()}_{s_code}"
        path = RAW / "agrawal" / f"0321_{tr}_{sex}_bgen_stats.gz"
        def it_ag(p=path, nv=n_val):
            with gzip.open(p, "rt") as f:
                h = f.readline().rstrip("\n").split("\t")
                ix = {k: i for i, k in enumerate(h)}
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    yield (parts[ix["SNP"]], parts[ix["ALLELE1"]], parts[ix["ALLELE0"]],
                           parts[ix["BETA"]], parts[ix["SE"]], parts[ix["P_BOLT_LMM"]],
                           parts[ix["A1FREQ"]], nv, parts[ix["INFO"]])
        report[name] = write_prepped(name, it_ag())

with open(BASE / "results" / "phase2b_sex_harmonisation_qc.json", "w") as o:
    json.dump(report, o, indent=2)
print("SEX_HARMONISATION_COMPLETE", flush=True)
