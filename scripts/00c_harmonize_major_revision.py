#!/usr/bin/env python3
"""Major Revision harmonisation: standardise AF_UKB (GCST90624414) and Agrawal 2022
BMI+height-adjusted MRI fat depots (VATadj, ASATadj, GFATadj) to HM3 format:
SNP A1 A2 BETA SE P EAF N INFO (A1 = effect allele)."""
import gzip, json, math, collections

BASE = "/workspace/af_adiposity_gsem"
RAW = BASE + "/raw"
OUT = BASE + "/prepped"
HM3 = "/workspace/afdep_mr/gwas/LDSC_eur_w_ld_chr_1000G/eur_w_ld_chr/w_hm3.snplist"
UKB_AF = "/workspace/afdep_mr/gwas/AF_UKB_Yuan2025_GCST90624414/GCST90624414.h.tsv.gz"
ACGT = {"A", "C", "G", "T"}

hm3 = set()
with open(HM3) as f:
    next(f)
    for line in f:
        hm3.add(line.split()[0])
print("HM3 rsIDs:", len(hm3), flush=True)

# Yuan 2025 GCST90624414 (UKB EUR AF, 0% overlap with GCST90624413)
UC, UK = 36075, 371874
U_TOTAL = UC + UK  # 407949
U_NEFF = 4.0 / (1.0 / UC + 1.0 / UK)
print(f"UKB AF cases={UC}, controls={UK}, total={U_TOTAL}, N_eff={U_NEFF:.2f}", flush=True)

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
    has_info = any(r[8] is not None for r in seen.values())
    with gzip.open(path, "wt") as o:
        o.write("SNP\tA1\tA2\tBETA\tSE\tP\tEAF\tN\tINFO\n" if has_info else "SNP\tA1\tA2\tBETA\tSE\tP\tEAF\tN\n")
        for rid in sorted(seen):
            r = seen[rid]
            ef = "NA" if r[6] is None else "%.6g" % r[6]
            nn = r[7]
            nn_s = str(int(round(nn))) if abs(nn - round(nn)) < 1e-6 else "%.2f" % nn
            if has_info:
                inf = "NA" if r[8] is None else "%.6g" % r[8]
                o.write("%s\t%s\t%s\t%.6g\t%.6g\t%.6g\t%s\t%s\t%s\n" % (r[0], r[1], r[2], r[3], r[4], r[5], ef, nn_s, inf))
            else:
                o.write("%s\t%s\t%s\t%.6g\t%.6g\t%.6g\t%s\t%s\n" % (r[0], r[1], r[2], r[3], r[4], r[5], ef, nn_s))
    stats["written"] = len(seen)
    print(trait, dict(stats), flush=True)
    return dict(stats)

def reader(path):
    f = gzip.open(path, "rt")
    header = f.readline().rstrip("\n").rstrip("\r").split("\t")
    return f, {h: i for i, h in enumerate(header)}, header

report = {"ukb_cases": UC, "ukb_controls": UK, "ukb_total": U_TOTAL, "ukb_neff": U_NEFF}

# 1. AF_UKB (GCST90624414)
f, ix, h = reader(UKB_AF)
def it_ukb():
    for line in f:
        p = line.rstrip("\n").split("\t")
        rid = p[ix["rsid"]]
        if not rid.startswith("rs"):
            rid = p[ix["rs_id"]]
        n = fnum(p[ix["n"]])
        neff = U_NEFF if n is None else n * U_NEFF / U_TOTAL
        yield (rid, p[ix["effect_allele"]], p[ix["other_allele"]], p[ix["beta"]], p[ix["standard_error"]],
               p[ix["p_value"]], p[ix["effect_allele_frequency"]], neff, None)
report["AF_UKB"] = run("AF_UKB", it_ukb())
f.close()

# 2. Agrawal 2022 adjBMI3 (VATadj, ASATadj, GFATadj)
for trait, fn in [("VATadj", "0321_vatadjbmi3_bgen_stats.gz"),
                  ("ASATadj", "0321_asatadjbmi3_bgen_stats.gz"),
                  ("GFATadj", "0321_gfatadjbmi3_bgen_stats.gz")]:
    f, ix, h = reader(RAW + "/agrawal/" + fn)
    def it(f=f, ix=ix):
        for line in f:
            p = line.rstrip("\n").split("\t")
            yield (p[ix["SNP"]], p[ix["ALLELE1"]], p[ix["ALLELE0"]], p[ix["BETA"]], p[ix["SE"]],
                   p[ix["P_BOLT_LMM"]], p[ix["A1FREQ"]], 38965, p[ix["INFO"]])
    report[trait] = run(trait, it())
    f.close()

with open(BASE + "/results/major_revision_harmonisation_qc.json", "w") as o:
    json.dump(report, o, indent=2)
print("MAJOR_REV_HARMONIZE_DONE", flush=True)
