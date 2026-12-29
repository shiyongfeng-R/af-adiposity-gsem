#!/usr/bin/env python3
"""
Step 2.5: Live Pathway Enrichment (g:Profiler REST API) & Druggable Target
Annotation (Open Targets Platform GraphQL API v4) for Phase 2 Gene Sets.
"""
import csv
import json
import time
import urllib.request
import urllib.error
from pathlib import Path

BASE = Path("/workspace/af_adiposity_gsem/results")
COLOC_FILE = BASE / "phase2_laa_coloc_hits_pph4_050.csv"
MED_LEADS_FILE = BASE / "phase2_variant_mediation_AF_Yuan_leads.csv"
MED_ALL_FILE = BASE / "phase2_variant_mediation_all.csv"
ADIP_LEADS_FILE = BASE / "phase2_leads_Adiposity_Factor.csv"

OUT_PATHWAYS = BASE / "phase2b_pathways.csv"
OUT_DRUG = BASE / "phase2b_druggability.csv"
OUT_JSON = BASE / "phase2b_pathway_druggability_summary.json"

GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

CV_METAB_KW = [
    "atrial", "fibrillation", "arrhythm", "heart", "cardiac", "cardiovasc",
    "hypertens", "coronary", "myocard", "vascular", "thrombo", "stroke",
    "diabet", "obes", "lipid", "cholesterol", "metabolic", "insulin", "glyc",
    "atheroscler", "triglycerid", "fatty liver", "steato", "cardiomyopath",
    "angina", "ischemi", "ischaemi"
]

STAGE_TO_NUM = {
    "APPROVAL": 4,
    "PHASE_4": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 3,
    "PHASE_2": 2,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
    "EARLY_PHASE_1": 1,
    "PRECLINICAL": 0,
    "UNKNOWN": 0,
}

def post_json(url, payload, retries=3):
    data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        req = urllib.request.Request(
            url,
            data=data,
            headers={"Content-Type": "application/json", "User-Agent": "AF-Adiposity-GSEM/1.0"}
        )
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))

def load_gene_sets():
    ctsn_pc = {}
    harbin_80 = set()
    with open(COLOC_FILE) as f:
        for r in csv.DictReader(f):
            pph4 = float(r["PP.H4"])
            if r["cohort"] == "Harbin_EAS" and r["trait"] in ("Intrinsic_AF", "Adiposity_independent_AF") and pph4 >= 0.80:
                harbin_80.add(r["gene_name"])
            if r["cohort"] == "CTSN_EUR" and r["trait"] in ("Intrinsic_AF", "Adiposity_independent_AF") and pph4 >= 0.80:
                if r["type"] == "protein_coding":
                    g = r["gene_name"]
                    if g not in ctsn_pc or pph4 > ctsn_pc[g]["pph4_ctsn"]:
                        ctsn_pc[g] = {
                            "gene": g,
                            "ensg": r["ensg_base"],
                            "pph4_ctsn": pph4,
                            "lead_snp": r["lead_snp"],
                            "same_dir": r["same_dir_AF_expr"],
                        }
    for g in ctsn_pc:
        ctsn_pc[g]["replicated_harbin"] = g in harbin_80

    adip_med, discordant, dual, pure_intrinsic = [], [], [], []
    with open(MED_LEADS_FILE) as f:
        for r in csv.DictReader(f):
            cat = r["category"]
            item = {
                "gene": r["nearest_gene"],
                "snp": r["SNP"],
                "prop_mediated": float(r["prop_mediated"]) if r["prop_mediated"] not in ("", "NA") else None,
                "category": cat,
            }
            if cat == "Adiposity_Mediated":
                adip_med.append(item)
            elif cat == "Discordant_Antagonistic":
                discordant.append(item)
            elif cat == "Dual_Concordant_Pleiotropic":
                dual.append(item)
            elif cat == "Purely_Intrinsic_Atrial":
                pure_intrinsic.append(item)

    pparg_item = None
    with open(MED_ALL_FILE) as f:
        for r in csv.DictReader(f):
            if r["nearest_gene"] == "PPARG":
                pparg_item = {
                    "gene": "PPARG",
                    "snp": r["SNP"],
                    "prop_mediated": float(r["prop_mediated"]),
                    "category": "Adiposity_Mediated_Sentinel",
                }
                break

    adip_factor_genes = []
    if ADIP_LEADS_FILE.exists():
        with open(ADIP_LEADS_FILE) as f:
            for r in csv.DictReader(f):
                g = r.get("nearest_gene") or r.get("gene") or ""
                if g and g != "NA":
                    adip_factor_genes.append(g)

    return ctsn_pc, adip_med, pparg_item, discordant, dual, pure_intrinsic, sorted(set(adip_factor_genes))

def query_gprofiler(gene_list, set_name):
    payload = {
        "organism": "hsapiens",
        "query": gene_list,
        "sources": ["GO:BP", "GO:CC", "GO:MF", "KEGG", "REAC"],
        "significance_threshold_method": "fdr",
        "user_threshold": 0.05,
        "no_evidences": False,
    }
    res = post_json(GPROFILER_URL, payload)
    rows = []
    for item in res.get("result", []):
        inter = item.get("intersections", [])
        genes_hit = []
        if isinstance(inter, list) and len(inter) == len(gene_list):
            for g, ev in zip(gene_list, inter):
                if ev:
                    genes_hit.append(g)
        rows.append({
            "gene_set": set_name,
            "n_query_genes": len(gene_list),
            "source": item.get("source", ""),
            "term_id": item.get("native", ""),
            "term_name": item.get("name", ""),
            "p_adj_fdr": item.get("p_value", None),
            "term_size": item.get("term_size", None),
            "query_size": item.get("query_size", None),
            "intersection_size": item.get("intersection_size", None),
            "overlapping_genes": ";".join(genes_hit),
        })
    return rows

def resolve_ensg_ot(symbol):
    q = """
    query SearchTarget($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 10}) {
        hits {
          id
          entity
          object {
            ... on Target {
              id
              approvedSymbol
            }
          }
        }
      }
    }
    """
    res = post_json(OT_URL, {"query": q, "variables": {"q": symbol}})
    hits = res.get("data", {}).get("search", {}).get("hits", [])
    for h in hits:
        obj = h.get("object") or {}
        if obj.get("approvedSymbol", "").upper() == symbol.upper():
            return obj["id"]
    for h in hits:
        if h.get("entity") == "target":
            return h["id"]
    return None

def query_ot_target(ensg):
    q = """
    query TargetInfo($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        approvedName
        biotype
        tractability {
          label
          modality
          value
        }
        drugAndClinicalCandidates {
          count
          rows {
            maxClinicalStage
            drug {
              id
              name
              drugType
              mechanismsOfAction {
                rows {
                  mechanismOfAction
                }
              }
            }
            diseases {
              disease {
                id
                name
              }
            }
          }
        }
      }
    }
    """
    res = post_json(OT_URL, {"query": q, "variables": {"id": ensg}})
    return res.get("data", {}).get("target")

def classify_tractability(tract_list):
    sm_true = {t["label"] for t in tract_list if t["modality"] == "SM" and t["value"]}
    ab_true = {t["label"] for t in tract_list if t["modality"] == "AB" and t["value"]}
    oc_true = {t["label"] for t in tract_list if t["modality"] == "OC" and t["value"]}

    def bucket(s):
        if "Approved Drug" in s:
            return "Approved_Drug"
        if "Advanced Clinical" in s or "Phase 1 Clinical" in s:
            return "Clinical_Precedence"
        if "Structure with Ligand" in s or "High-Quality Ligand" in s or "UniProt loc high conf" in s:
            return "Discovery_Precedence"
        if any(k in s for k in [
            "High-Quality Pocket", "Med-Quality Pocket", "Druggable Family",
            "GO CC high conf", "UniProt loc med conf", "GO CC med conf", "UniProt SigP or TMHMM"
        ]):
            return "Predicted_Tractable"
        return "No_Evidence"

    sm_b = bucket(sm_true)
    ab_b = bucket(ab_true)
    rank = {"Approved_Drug": 4, "Clinical_Precedence": 3, "Discovery_Precedence": 2, "Predicted_Tractable": 1, "No_Evidence": 0}
    best = sm_b if rank[sm_b] >= rank[ab_b] else ab_b
    if best == "No_Evidence":
        if "Approved Drug" in oc_true:
            best = "Approved_Drug"
        elif "Advanced Clinical" in oc_true or "Phase 1 Clinical" in oc_true:
            best = "Clinical_Precedence"
    return sm_b, ab_b, best, sorted(sm_true), sorted(ab_true)

def is_cv_metab(disease_name):
    if not disease_name:
        return False
    dn = disease_name.lower()
    return any(kw in dn for kw in CV_METAB_KW)

def main():
    ctsn_pc, adip_med, pparg_item, discordant, dual, pure_intrinsic, adip_factor_genes = load_gene_sets()
    print(f"Loaded: CTSN_PC={len(ctsn_pc)}, PureIntrinsic={len(pure_intrinsic)}, AdipMed={len(adip_med)}, PPARG={pparg_item is not None}, Disc={len(discordant)}, Dual={len(dual)}, AdipFactorLeads={len(adip_factor_genes)}")

    gene_sets = [
        ("Intrinsic_AF_LAA_PC", sorted(ctsn_pc.keys())),
        ("Purely_Intrinsic_AF_Leads", sorted({x["gene"] for x in pure_intrinsic if x["gene"] and x["gene"] != "NA"})),
        ("Adiposity_Mediated_AF", [x["gene"] for x in adip_med] + (["PPARG"] if pparg_item else [])),
        ("Dual_Concordant_AF", sorted({x["gene"] for x in dual})),
        ("Discordant_Antagonistic_AF", sorted({x["gene"] for x in discordant})),
    ]
    if adip_factor_genes:
        gene_sets.append(("Adiposity_Factor_Leads", adip_factor_genes))

    all_pathways = []
    for name, glist in gene_sets:
        rows = query_gprofiler(glist, name)
        print(f"g:Profiler {name} ({len(glist)} genes): {len(rows)} FDR<0.05 terms")
        all_pathways.extend(rows)
        time.sleep(0.25)

    pw_fields = ["gene_set", "n_query_genes", "source", "term_id", "term_name", "p_adj_fdr", "term_size", "query_size", "intersection_size", "overlapping_genes"]
    with open(OUT_PATHWAYS, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=pw_fields)
        w.writeheader()
        w.writerows(all_pathways)

    targets_to_query = []
    for g, info in sorted(ctsn_pc.items()):
        targets_to_query.append({
            "gene_group": "Intrinsic_AF_LAA_PC",
            "gene_symbol": g,
            "ensg_init": info["ensg"],
            "evidence_detail": f"PP.H4={info['pph4_ctsn']:.3f};Harbin_rep={info['replicated_harbin']}",
            "replicated_harbin": info["replicated_harbin"],
        })
    for x in adip_med:
        targets_to_query.append({
            "gene_group": "Adiposity_Mediated_AF",
            "gene_symbol": x["gene"],
            "ensg_init": None,
            "evidence_detail": f"SNP={x['snp']};prop_med={x['prop_mediated']*100:.1f}%",
            "replicated_harbin": False,
        })
    if pparg_item:
        targets_to_query.append({
            "gene_group": "Adiposity_Mediated_Sentinel",
            "gene_symbol": "PPARG",
            "ensg_init": None,
            "evidence_detail": f"SNP={pparg_item['snp']};prop_med={pparg_item['prop_mediated']*100:.1f}%",
            "replicated_harbin": False,
        })

    drug_rows = []
    for t in targets_to_query:
        ensg = t["ensg_init"] or resolve_ensg_ot(t["gene_symbol"])
        ot = query_ot_target(ensg) if ensg else None
        if not ot and t["ensg_init"]:
            ensg2 = resolve_ensg_ot(t["gene_symbol"])
            if ensg2:
                ensg = ensg2
                ot = query_ot_target(ensg)
        if not ot:
            drug_rows.append({
                "gene_group": t["gene_group"],
                "gene_symbol": t["gene_symbol"],
                "approved_symbol": "",
                "ensembl_id": ensg or "",
                "approved_name": "",
                "replicated_harbin": t["replicated_harbin"],
                "evidence_detail": t["evidence_detail"],
                "sm_tractability": "Not_Found",
                "ab_tractability": "Not_Found",
                "best_tractability": "Not_Found",
                "sm_labels": "",
                "ab_labels": "",
                "known_drugs_total_rows": 0,
                "max_clinical_phase": 0,
                "n_unique_drugs": 0,
                "n_cv_metab_drugs": 0,
                "top_drugs_phase2plus": "",
                "cv_metab_drugs": "",
            })
            continue

        sm_b, ab_b, best_b, sm_lbl, ab_lbl = classify_tractability(ot.get("tractability") or [])
        kd = ot.get("drugAndClinicalCandidates") or {}
        kd_rows = kd.get("rows") or []

        by_drug = {}
        cv_drugs = {}
        max_phase = 0
        for kr in kd_rows:
            d_obj = kr.get("drug") or {}
            dname = d_obj.get("name") or d_obj.get("id") or "Unknown"
            stage_str = kr.get("maxClinicalStage") or "UNKNOWN"
            ph = STAGE_TO_NUM.get(stage_str, 0)
            moa_rows = (d_obj.get("mechanismsOfAction") or {}).get("rows") or []
            moa = "; ".join(sorted({m.get("mechanismOfAction", "") for m in moa_rows if m.get("mechanismOfAction")}))
            dis_list = [(x.get("disease") or {}).get("name") or "" for x in (kr.get("diseases") or [])]
            dis_list = [x for x in dis_list if x]
            cv_dis = [x for x in dis_list if is_cv_metab(x)]
            if ph > max_phase:
                max_phase = ph
            if dname not in by_drug or ph > by_drug[dname]["phase"]:
                by_drug[dname] = {"phase": ph, "stage": stage_str, "moa": moa, "disease": dis_list[0] if dis_list else ""}
            if cv_dis:
                if dname not in cv_drugs or ph > cv_drugs[dname]["phase"]:
                    cv_drugs[dname] = {"phase": ph, "stage": stage_str, "moa": moa, "disease": cv_dis[0]}

        top_p2 = sorted([(v["phase"], k, v["moa"], v["disease"]) for k, v in by_drug.items() if v["phase"] >= 2], reverse=True)
        top_cv = sorted([(v["phase"], k, v["moa"], v["disease"]) for k, v in cv_drugs.items()], reverse=True)

        drug_rows.append({
            "gene_group": t["gene_group"],
            "gene_symbol": t["gene_symbol"],
            "approved_symbol": ot.get("approvedSymbol", ""),
            "ensembl_id": ot.get("id", ""),
            "approved_name": ot.get("approvedName", ""),
            "replicated_harbin": t["replicated_harbin"],
            "evidence_detail": t["evidence_detail"],
            "sm_tractability": sm_b,
            "ab_tractability": ab_b,
            "best_tractability": best_b,
            "sm_labels": ";".join(sm_lbl),
            "ab_labels": ";".join(ab_lbl),
            "known_drugs_total_rows": kd.get("count", 0),
            "max_clinical_phase": max_phase,
            "n_unique_drugs": len(by_drug),
            "n_cv_metab_drugs": len(cv_drugs),
            "top_drugs_phase2plus": " | ".join([f"{k} (Ph{ph}; {moa}; {dis})" for ph, k, moa, dis in top_p2[:6]]),
            "cv_metab_drugs": " | ".join([f"{k} (Ph{ph}; {moa}; {dis})" for ph, k, moa, dis in top_cv[:6]]),
        })
        time.sleep(0.12)

    drug_fields = [
        "gene_group", "gene_symbol", "approved_symbol", "ensembl_id", "approved_name",
        "replicated_harbin", "evidence_detail", "sm_tractability", "ab_tractability",
        "best_tractability", "sm_labels", "ab_labels", "known_drugs_total_rows",
        "max_clinical_phase", "n_unique_drugs", "n_cv_metab_drugs",
        "top_drugs_phase2plus", "cv_metab_drugs"
    ]
    with open(OUT_DRUG, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=drug_fields)
        w.writeheader()
        w.writerows(drug_rows)

    summary = {
        "pathway_counts_fdr005": {},
        "top_pathways_by_set": {},
        "tractability_counts_by_group": {},
        "clinical_or_approved_targets": [],
    }
    for name, _ in gene_sets:
        sub = sorted([r for r in all_pathways if r["gene_set"] == name], key=lambda x: x["p_adj_fdr"])
        summary["pathway_counts_fdr005"][name] = len(sub)
        summary["top_pathways_by_set"][name] = [
            {"source": r["source"], "term_name": r["term_name"], "p_adj_fdr": r["p_adj_fdr"], "intersection_size": r["intersection_size"]}
            for r in sub[:8]
        ]
    for grp in ["Intrinsic_AF_LAA_PC", "Adiposity_Mediated_AF", "Adiposity_Mediated_Sentinel"]:
        sub = [r for r in drug_rows if r["gene_group"] == grp]
        bc = {}
        for r in sub:
            b = r["best_tractability"]
            bc[b] = bc.get(b, 0) + 1
        summary["tractability_counts_by_group"][grp] = bc
    for r in drug_rows:
        if r["max_clinical_phase"] >= 2 or r["best_tractability"] in ("Approved_Drug", "Clinical_Precedence"):
            summary["clinical_or_approved_targets"].append({
                "gene_group": r["gene_group"],
                "gene": r["approved_symbol"] or r["gene_symbol"],
                "best_tractability": r["best_tractability"],
                "max_phase": r["max_clinical_phase"],
                "n_unique_drugs": r["n_unique_drugs"],
                "n_cv_metab_drugs": r["n_cv_metab_drugs"],
                "top_drugs": r["top_drugs_phase2plus"],
                "cv_metab_drugs": r["cv_metab_drugs"],
            })

    with open(OUT_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    print("DONE Step 2.5!")
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
