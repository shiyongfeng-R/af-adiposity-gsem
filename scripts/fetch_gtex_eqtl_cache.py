#!/usr/bin/env python3
"""
Fetch GTEx v8 cis-eQTL summary statistics from EBI eQTL Catalogue (GRCh38, remote HTTPS tabix)
for 7 tissues across matched AF/adiposity loci (13 adiposity-associated + top 30 residual AF + FAM13B/HIVEP3),
filtering on-the-fly to HM3 GWAS SNP coordinates and caching under results/eqtl_cache/.
"""
import os, sys, json, gzip, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import pysam

BASE = "/workspace/af_adiposity_gsem"
RES  = os.path.join(BASE, "results")
CACHE = os.path.join(RES, "eqtl_cache")
os.makedirs(CACHE, exist_ok=True)

GTEX7 = {
    "Heart_Atrial_Appendage":    {"qtd": "QTD000251", "n": 372, "url": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000251/QTD000251.all.tsv.gz"},
    "Heart_Left_Ventricle":      {"qtd": "QTD000256", "n": 382, "url": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000256/QTD000256.all.tsv.gz"},
    "Adipose_Subcutaneous":      {"qtd": "QTD000116", "n": 581, "url": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000116/QTD000116.all.tsv.gz"},
    "Adipose_Visceral_Omentum":  {"qtd": "QTD000121", "n": 469, "url": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000121/QTD000121.all.tsv.gz"},
    "Brain_Hypothalamus":        {"qtd": "QTD000186", "n": 170, "url": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000186/QTD000186.all.tsv.gz"},
    "Muscle_Skeletal":           {"qtd": "QTD000281", "n": 702, "url": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000281/QTD000281.all.tsv.gz"},
    "Artery_Aorta":              {"qtd": "QTD000131", "n": 387, "url": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000131/QTD000131.all.tsv.gz"},
}

# 1. Load HM3 SNP coordinates (chr, pos -> snp) from gwas_Intrinsic_AF_hm3.tsv.gz
t0 = time.time()
hm3_pos = set()
with gzip.open(os.path.join(RES, "gwas_Intrinsic_AF_hm3.tsv.gz"), "rt") as f:
    hdr = f.readline().strip().split("\t")
    ic, ib = hdr.index("CHR"), hdr.index("BP")
    for line in f:
        parts = line.split("\t", 4)
        hm3_pos.add((parts[ic], int(parts[ib])))
print(f"[cache] Loaded {len(hm3_pos)} HM3 GRCh38 coordinates in {time.time()-t0:.1f}s", flush=True)

# 2. Build matched locus list: all 13 Adiposity_Mediated + top 30 residual AF leads (+ ensure FAM13B & HIVEP3 included)
loci = []
seen = set()

# 13 Adiposity_Mediated
with open(os.path.join(RES, "step22_427_AF_loci_decomposition_v2.tsv")) as f:
    hdr = f.readline().strip().split("\t")
    for line in f:
        r = dict(zip(hdr, line.strip().split("\t")))
        if r["category"] == "Adiposity_Mediated":
            key = (int(r["CHR"]), int(r["BP"]))
            if key not in seen:
                seen.add(key)
                loci.append({"locus_group": "Adiposity_13", "SNP": r["SNP"], "CHR": int(r["CHR"]), "BP": int(r["BP"]), "gene": r["nearest_gene"]})

# Top 30 residual AF leads (from phase2_leads_Intrinsic_AF.csv sorted by P)
res_rows = []
with open(os.path.join(RES, "phase2_leads_Intrinsic_AF.csv")) as f:
    hdr = f.readline().strip().split(",")
    for line in f:
        r = dict(zip(hdr, line.strip().split(",")))
        res_rows.append(r)
res_rows.sort(key=lambda x: float(x["P"]))
added_res = 0
for r in res_rows:
    ch, bp = int(r["CHR"]), int(r["BP"])
    if any(l["CHR"] == ch and abs(l["BP"] - bp) < 250000 for l in loci):
        continue
    loci.append({"locus_group": "Residual_top30", "SNP": r["SNP"], "CHR": ch, "BP": bp, "gene": r["nearest_gene"]})
    added_res += 1
    if added_res >= 30:
        break

# Ensure FAM13B (rs9327807, chr5:138014789) and HIVEP3 (rs12035913, chr1:41291385) are included
for snp, ch, bp, gn in [("rs9327807", 5, 138014789, "FAM13B"), ("rs12035913", 1, 41291385, "HIVEP3")]:
    if not any(l["SNP"] == snp for l in loci):
        loci.append({"locus_group": "Residual_unmasked", "SNP": snp, "CHR": ch, "BP": bp, "gene": gn})

with open(os.path.join(CACHE, "matched_loci_list.json"), "w") as f:
    json.dump(loci, f, indent=2)
print(f"[cache] Total matched loci to query: {len(loci)} (13 adiposity + {added_res} residual top30 + unmasked)", flush=True)

# 3. Standard EBI eQTL Catalogue 19-column schema (verified against QTD000251)
# 0:molecular_trait_id 1:chromosome 2:position 3:ref 4:alt 5:variant 6:ma_samples 7:maf 8:pvalue 9:beta 10:se 11:type 12:ac 13:an 14:r2 15:molecular_trait_object_id 16:gene_id 17:median_tpm 18:rsid
idx_gene, idx_chr, idx_pos, idx_ref, idx_alt = 16, 1, 2, 3, 4
idx_maf, idx_p, idx_b, idx_se, idx_rs = 7, 8, 9, 10, 18

import subprocess
def open_tbx(url, tbi_path):
    for a in range(5):
        try:
            return pysam.TabixFile(url, index=tbi_path)
        except Exception:
            time.sleep(1.0 * (a + 1))
    return pysam.TabixFile(url, index=tbi_path)

def fetch_tissue(tname, info):
    out_path = os.path.join(CACHE, f"gtex_{tname}.tsv.gz")
    done_marker = os.path.join(CACHE, f"gtex_{tname}.done")
    if os.path.exists(done_marker) and os.path.exists(out_path):
        return (tname, -1, "cached")
    tbi_path = os.path.join(CACHE, f"{info['qtd']}.all.tsv.gz.tbi")
    if not os.path.exists(tbi_path) or os.path.getsize(tbi_path) < 1000:
        subprocess.check_call(["curl", "-sSL", "--retry", "5", info["url"] + ".tbi", "-o", tbi_path])
    tbx = open_tbx(info["url"], tbi_path)
    n_kept = 0
    loci_ok = 0
    with gzip.open(out_path, "wt") as out:
        out.write("locus_snp\tlocus_group\tgene_id\tCHR\tBP\tref\talt\tmaf\tbeta\tse\tpvalue\trsid\n")
        for loc in loci:
            ch_str = str(loc["CHR"])
            start = max(1, loc["BP"] - 500000)
            end   = loc["BP"] + 500000
            for attempt in range(5):
                try:
                    buf = []
                    for row in tbx.fetch(ch_str, start, end):
                        c = row.split("\t")
                        pos = int(c[idx_pos])
                        if (ch_str, pos) not in hm3_pos:
                            continue
                        buf.append(f"{loc['SNP']}\t{loc['locus_group']}\t{c[idx_gene]}\t{ch_str}\t{pos}\t{c[idx_ref]}\t{c[idx_alt]}\t{c[idx_maf]}\t{c[idx_b]}\t{c[idx_se]}\t{c[idx_p]}\t{c[idx_rs]}\n")
                    for ln in buf:
                        out.write(ln)
                    n_kept += len(buf)
                    loci_ok += 1
                    break
                except Exception as e:
                    try: tbx.close()
                    except Exception: pass
                    time.sleep(0.8 * (attempt + 1))
                    tbx = open_tbx(info["url"], tbi_path)
                    if attempt == 4:
                        print(f"  FAIL {tname} {loc['SNP']}: {e}", file=sys.stderr, flush=True)
    try: tbx.close()
    except Exception: pass
    if loci_ok == len(loci):
        open(done_marker, "w").write(str(n_kept))
    return (tname, n_kept, f"fetched({loci_ok}/{len(loci)})")

for t, info in GTEX7.items():
    tname, n_kept, status = fetch_tissue(t, info)
    print(f"  [cache] {tname}: {status}, rows={n_kept}", flush=True)

print(f"[cache] All 7 GTEx tissues ready in {time.time()-t0:.1f}s!", flush=True)
