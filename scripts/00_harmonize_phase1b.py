#!/usr/bin/env python3
"""Phase 1B harmonisation: standardise 8 primary GWAS to SNP A1 A2 BETA SE P EAF N INFO,
A1 = effect allele, alleles upper-cased, restricted to HapMap3 rsIDs (HM3 files).
Raw files are only read, never modified."""
import gzip, json, collections

BASE = "/workspace/af_adiposity_gsem"
RAW = BASE + "/raw"
OUT = BASE + "/prepped"
HM3 = "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
YUAN = "/workspace/afdep_mr/gwas/AF_Yuan2025_GCST90624413_EUR_noUKB/GCST90624413.h.tsv.gz"
ACGT = {"A", "C", "G", "T"}

hm3 = set()
with open(HM3) as f:
    next(f)
    for line in f:
        hm3.add(line.split()[0])
print("HM3 rsIDs:", len(hm3), flush=True)

YC, YK = 192851, 1239541
Y_TOTAL = YC + YK
Y_NEFF = 4.0 / (1.0 / YC + 1.0 / YK)
FC, FK = 67783, 241269
F_NEFF = 4.0 / (1.0 / FC + 1.0 / FK)
print("Yuan N_eff", Y_NEFF, "FinnGen N_eff", F_NEFF, flush=True)

def fnum(x):
    try:
        v = float(x)
    except Exception:
        return None
    if v != v:
        return None
    return v

def pick_rsid(s):
    if s is None:
        return None
    s = s.strip()
    if s in hm3:
        return s
    if "," in s or ";" in s:
        parts = [p.strip() for p in s.replace(";", ",").split(",")]
        hits = [p for p in parts if p in hm3]
        if len(hits) == 1:
            return hits[0]
    return None

def run(trait, rows_iter):
    stats = collections.Counter()
    seen = {}
    dup = set()
    for rsid, a1, a2, beta, se, p, eaf, n, info in rows_iter:
        stats["rows_read"] += 1
        rid = pick_rsid(rsid)
        if rid is None:
            continue
        stats["hm3_matched"] += 1
        a1 = (a1 or "").strip().upper()
        a2 = (a2 or "").strip().upper()
        if a1 not in ACGT or a2 not in ACGT or a1 == a2:
            stats["drop_non_snp_or_bad_allele"] += 1
            continue
        b, s, pv, ef = fnum(beta), fnum(se), fnum(p), fnum(eaf)
        if pv == 0 and b is not None and s not in (None, 0):
            import math
            pv = math.erfc(abs(b / s) / math.sqrt(2)) or 1e-300
            stats["P_zero_recomputed_from_beta_se"] += 1
        if b is None or s is None or pv is None or s <= 0 or pv < 0 or pv > 1:
            stats["drop_missing_stats"] += 1
            continue
        nn = fnum(n)
        if nn is None or nn <= 0:
            stats["drop_missing_n"] += 1
            continue
        inf = fnum(info)
        rec = (rid, a1, a2, b, s, pv, ef, nn, inf)
        if rid in seen:
            dup.add(rid)
            stats["dup_rows"] += 1
            continue
        seen[rid] = rec
    for d in dup:
        seen.pop(d, None)
    stats["dup_rsids_removed"] = len(dup)
    path = OUT + "/hm3_" + trait + ".tsv.gz"
    with gzip.open(path, "wt") as o:
        o.write("SNP\tA1\tA2\tBETA\tSE\tP\tEAF\tN\tINFO\n")
        for rid in sorted(seen):
            r = seen[rid]
            ef = "NA" if r[6] is None else "%.6g" % r[6]
            inf = "NA" if r[8] is None else "%.6g" % r[8]
            nn = r[7]
            nn_s = str(int(round(nn))) if abs(nn - round(nn)) < 1e-6 else "%.2f" % nn
            o.write("%s\t%s\t%s\t%.6g\t%.6g\t%.6g\t%s\t%s\t%s\n" % (r[0], r[1], r[2], r[3], r[4], r[5], ef, nn_s, inf))
    stats["written"] = len(seen)
    print(trait, dict(stats), flush=True)
    return dict(stats)

def reader(path):
    f = gzip.open(path, "rt")
    header = f.readline().rstrip("\n").rstrip("\r").split("\t")
    return f, {h: i for i, h in enumerate(header)}, header

report = {"hm3_n": len(hm3), "yuan_neff": Y_NEFF, "finngen_neff": F_NEFF,
          "yuan_cases": YC, "yuan_controls": YK, "finngen_cases": FC, "finngen_controls": FK}

for trait, fn, N in [("BMI", "fat-distn.giant.ukbb.meta-analysis.bmi.combined.tbl.gz", 806834),
                     ("WHR", "fat-distn.giant.ukbb.meta-analysis.whr.combined.tbl.gz", 697734)]:
    f, ix, h = reader(RAW + "/" + fn)
    def it(f=f, ix=ix, N=N):
        for line in f:
            p = line.rstrip("\n").split("\t")
            yield (p[ix["SNP"]].split(":")[0], p[ix["Allele1"]], p[ix["Allele2"]], p[ix["Effect"]],
                   p[ix["StdErr"]], p[ix["P-value"]], p[ix["Freq1"]], N, None)
    report[trait] = run(trait, it())
    f.close()

fg = gzip.open(RAW + "/23099_irnt.gwas.imputed_v3.both_sexes.tsv.bgz", "rt")
fv = gzip.open(RAW + "/neale_variants.tsv.bgz", "rt")
hg = fg.readline().rstrip("\n").split("\t"); hv = fv.readline().rstrip("\n").split("\t")
ig = {h: i for i, h in enumerate(hg)}; iv = {h: i for i, h in enumerate(hv)}
def it_bf():
    order_mismatch = 0
    for lg, lv in zip(fg, fv):
        g = lg.rstrip("\n").split("\t"); v = lv.rstrip("\n").split("\t")
        var = g[ig["variant"]]
        if var != v[iv["variant"]]:
            order_mismatch += 1
            continue
        parts = var.split(":")
        ref, alt = parts[2].upper(), parts[3].upper()
        if v[iv["ref"]].upper() != ref or v[iv["alt"]].upper() != alt:
            order_mismatch += 1
            continue
        yield (v[iv["rsid"]], alt, ref, g[ig["beta"]], g[ig["se"]], g[ig["pval"]],
               v[iv["AF"]], g[ig["n_complete_samples"]], v[iv["info"]])
    if order_mismatch:
        raise RuntimeError("Neale order/allele mismatches: %d" % order_mismatch)
report["BFpct"] = run("BFpct", it_bf())
fg.close(); fv.close()

for trait in ["vat", "asat", "gfat"]:
    f, ix, h = reader(RAW + "/agrawal/0321_" + trait + "_bgen_stats.gz")
    def it(f=f, ix=ix):
        for line in f:
            p = line.rstrip("\n").split("\t")
            yield (p[ix["SNP"]], p[ix["ALLELE1"]], p[ix["ALLELE0"]], p[ix["BETA"]], p[ix["SE"]],
                   p[ix["P_BOLT_LMM"]], p[ix["A1FREQ"]], 38965, p[ix["INFO"]])
    report[trait.upper()] = run(trait.upper(), it())
    f.close()

f, ix, h = reader(YUAN)
def it_yuan():
    for line in f:
        p = line.rstrip("\n").split("\t")
        rid = p[ix["rsid"]]
        if not rid.startswith("rs"):
            rid = p[ix["rs_id"]]
        n = fnum(p[ix["n"]])
        neff = None if n is None else n * Y_NEFF / Y_TOTAL
        yield (rid, p[ix["effect_allele"]], p[ix["other_allele"]], p[ix["beta"]], p[ix["standard_error"]],
               p[ix["p_value"]], p[ix["effect_allele_frequency"]], neff, None)
report["AF_Yuan"] = run("AF_Yuan", it_yuan())
f.close()

f, ix, h = reader(RAW + "/finngen_R13_I9_AF.gz")
def it_fg():
    for line in f:
        p = line.rstrip("\n").split("\t")
        yield (p[ix["rsids"]], p[ix["alt"]], p[ix["ref"]], p[ix["beta"]], p[ix["sebeta"]],
               p[ix["pval"]], p[ix["af_alt"]], F_NEFF, None)
report["AF_FinnGen"] = run("AF_FinnGen", it_fg())
f.close()

with open(BASE + "/results/phase1b_harmonisation_qc.json", "w") as o:
    json.dump(report, o, indent=2)
print("ALL_DONE", flush=True)
