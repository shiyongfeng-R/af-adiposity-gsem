#!/usr/bin/env python3
"""Sentinel SNP allele-polarity check on raw files (independent of HM3 membership).
Reports each sentinel with A1 = effect allele, and the beta re-oriented to a common allele."""
import gzip, json
RAW = "/workspace/af_adiposity_gsem/raw"
YUAN = "/workspace/afdep_mr/gwas/AF_Yuan2025_GCST90624413_EUR_noUKB/GCST90624413.h.tsv.gz"
S = ["rs9939609", "rs1558902", "rs1421085", "rs2200733", "rs10033464", "rs11672660"]
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def rows(path, match):
    out = []
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(h)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            m = match(p, ix)
            if m in S:
                out.append((m, p, ix))
    return out

res = {}
def add(trait, rs, a1, a2, beta, se, p, eaf):
    res.setdefault(rs, {})[trait] = dict(A1=a1.upper(), A2=a2.upper(), beta=float(beta), se=float(se), p=p, eaf=eaf)

for trait, fn in [("BMI", "fat-distn.giant.ukbb.meta-analysis.bmi.combined.tbl.gz"), ("WHR", "fat-distn.giant.ukbb.meta-analysis.whr.combined.tbl.gz")]:
    for rs, p, ix in rows(RAW + "/" + fn, lambda p, ix: p[0].split(":")[0]):
        add(trait, rs, p[ix["Allele1"]], p[ix["Allele2"]], p[ix["Effect"]], p[ix["StdErr"]], p[ix["P-value"]], p[ix["Freq1"]])

ann = {}
with gzip.open(RAW + "/neale_variants.tsv.bgz", "rt") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[ix["rsid"]] in S:
            ann[p[ix["variant"]]] = (p[ix["rsid"]], p[ix["ref"]].upper(), p[ix["alt"]].upper(), p[ix["AF"]])
with gzip.open(RAW + "/23099_irnt.gwas.imputed_v3.both_sexes.tsv.bgz", "rt") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[0] in ann:
            rs, ref, alt, af = ann[p[0]]
            add("BFpct", rs, alt, ref, p[ix["beta"]], p[ix["se"]], p[ix["pval"]], af)

for trait in ["vat", "asat", "gfat"]:
    for rs, p, ix in rows(RAW + "/agrawal/0321_" + trait + "_bgen_stats.gz", lambda p, ix: p[0]):
        add(trait.upper(), rs, p[ix["ALLELE1"]], p[ix["ALLELE0"]], p[ix["BETA"]], p[ix["SE"]], p[ix["P_BOLT_LMM"]], p[ix["A1FREQ"]])

for rs, p, ix in rows(YUAN, lambda p, ix: p[ix["rsid"]] if p[ix["rsid"]].startswith("rs") else p[ix["rs_id"]]):
    add("AF_Yuan", rs, p[ix["effect_allele"]], p[ix["other_allele"]], p[ix["beta"]], p[ix["standard_error"]], p[ix["p_value"]], p[ix["effect_allele_frequency"]])

def fgmatch(p, ix):
    for r in p[ix["rsids"]].split(","):
        if r in S:
            return r
    return None
for rs, p, ix in rows(RAW + "/finngen_R13_I9_AF.gz", fgmatch):
    add("AF_FinnGen", rs, p[ix["alt"]], p[ix["ref"]], p[ix["beta"]], p[ix["sebeta"]], p[ix["pval"]], p[ix["af_alt"]])

# orient to BMI effect allele where BMI has the SNP; strand flips resolved by complement if alleles disjoint
lines = ["SNP\ttrait\tA1_effect\tA2_other\tBETA\tSE\tP\tEAF\tcommon_allele\tBETA_on_common_allele\tn_records"]
summary = {}
for rs in S:
    d = res.get(rs, {})
    ref = d.get("BMI") or next(iter(d.values()), None)
    common = ref["A1"] if ref else None
    signs = []
    for trait, v in d.items():
        a1, a2, b = v["A1"], v["A2"], v["beta"]
        pair = {a1, a2}
        note = ""
        if common not in pair:
            flipped = {COMP.get(common, "?")}
            if flipped <= pair or COMP.get(a1) == common or COMP.get(a2) == common:
                a1c, a2c = COMP[a1], COMP[a2]
                note = "strand_complement"
                a1, a2 = a1c, a2c
        if a1 == common:
            bc = b
        elif a2 == common:
            bc = -b
        else:
            bc = float("nan"); note += " allele_mismatch"
        if trait in ("BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT"):
            signs.append((trait, bc > 0))
        lines.append("\t".join([rs, trait, v["A1"], v["A2"], str(v["beta"]), str(v["se"]), str(v["p"]), str(v["eaf"]), str(common), "%.6g" % bc, note]))
        summary.setdefault(rs, {})[trait] = {"A1": v["A1"], "A2": v["A2"], "beta": v["beta"], "common": common, "beta_common": bc, "note": note}
open("/workspace/af_adiposity_gsem/results/phase1b_sentinel_allele_check.tsv", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
