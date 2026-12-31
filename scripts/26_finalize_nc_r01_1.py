#!/usr/bin/env python3
"""Finalize submission/nc_R01_1: Fig3, corrected conditional columns, metadata, Reporting Summary, checklist."""
import hashlib
import json
import re
import shutil
import subprocess
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from xml.sax.saxutils import escape

import openpyxl
import pandas as pd
import pikepdf
from PIL import Image

BASE = Path("/workspace/af_adiposity_gsem")
OUT = BASE / "submission" / "nc_R01_1"
SRC = BASE / "submission" / "nc_R01"
RES = BASE / "results"
RS_TEMPLATE = Path("/workspace/afdep_mr/manuscript_v6/reporting_summary_official/nr-reporting-summary.pdf")
TITLE = "Genomic decomposition of atrial fibrillation reveals shared and distinct genetic architectures with adiposity"
STAMP = datetime(2026, 12, 31, 0, 0, 0, tzinfo=timezone.utc)

for ext in ("pdf", "png"):
    shutil.copy2(SRC / f"Fig3_GWAS_by_Subtraction_Miami.{ext}", OUT / f"Fig3_GWAS_by_Subtraction_Miami.{ext}")

cond = pd.read_csv(RES / "nc_r01_conditional_coloc_joint_scale.tsv", sep="\t")
lookup = {
    (r.gene, str(r.eqtl_dataset).replace("_", " "), str(r.gwas_stream).replace("_", " ")): float(r.new_joint_scale_cond_H4)
    for r in cond.itertuples(index=False)
}
assert len(lookup) == 16


def norm_eqtl(x):
    return str(x).replace("_", " ")


def norm_stream(x):
    return str(x).replace("_", " ")


def update_conditional(path: Path, sheet: str, col: str, new_col: str):
    wb = openpyxl.load_workbook(path)
    ws = wb[sheet]
    headers = [c.value for c in ws[1]]
    if col not in headers and new_col in headers:
        col = new_col
    assert col in headers, (path.name, sheet, headers)
    ci = headers.index(col) + 1
    gi = headers.index("Gene" if "Gene" in headers else "gene") + 1
    ei = headers.index("eQTL dataset" if "eQTL dataset" in headers else "eqtl_dataset") + 1
    si = headers.index("GWAS stream" if "GWAS stream" in headers else "gwas_stream") + 1
    n = 0
    for row in range(2, ws.max_row + 1):
        key = (ws.cell(row, gi).value, norm_eqtl(ws.cell(row, ei).value), norm_stream(ws.cell(row, si).value))
        assert key in lookup, key
        ws.cell(row, ci).value = lookup[key]
        n += 1
    assert n == 16, n
    ws.cell(1, ci).value = new_col
    wb.save(path)
    print(f"updated {path.name} {sheet}: {n} conditional values")


update_conditional(
    OUT / "Source_Data.xlsx",
    "Fig6cd_Unified_Coloc",
    "Conditioned on eQTL lead PP.H4 (p12=1e-5)",
    "Joint-scale conditional PP.H4, conditioned on eQTL lead (p12=1e-5)",
)
update_conditional(
    OUT / "Supplementary_Data.xlsx",
    "SD11_FAM13B_HIVEP3_Unified",
    "Conditioned on eQTL lead: PP.H4",
    "Joint-scale conditional PP.H4, conditioned on eQTL lead",
)

# Readable SD12 headers
wb = openpyxl.load_workbook(OUT / "Supplementary_Data.xlsx")
ws = wb["SD12_Cond_ABF_JointScale"]
rename = {
    "gene": "Gene",
    "eqtl_dataset": "eQTL dataset",
    "gwas_stream": "GWAS stream",
    "uncond_PP_H4": "Unconditional PP.H4",
    "old_score_scale_cond_H4": "Residual-score-scale conditional PP.H4",
    "new_joint_scale_cond_H4": "Joint-scale conditional PP.H4",
    "new_joint_scale_cond_H3": "Joint-scale conditional PP.H3",
    "delta_cond_H4": "Joint-scale minus residual-score-scale PP.H4",
    "cond_gwas_min_p": "Conditional minimum GWAS P",
    "cond_gwas_max_absZ": "Conditional maximum absolute Z",
}
for cell in ws[1]:
    if cell.value in rename:
        cell.value = rename[cell.value]
wb.save(OUT / "Supplementary_Data.xlsx")


def scrub_xlsx(path: Path, title: str):
    tmp = path.with_suffix(".tmp.xlsx")
    core = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
        'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
        'xmlns:dcmitype="http://purl.org/dc/dcmitype/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
        f"<dc:title>{escape(title)}</dc:title>"
        "<dc:creator>Yongfeng Shi</dc:creator>"
        "<cp:lastModifiedBy>Yongfeng Shi</cp:lastModifiedBy>"
        "<cp:revision>1</cp:revision>"
        '<dcterms:created xsi:type="dcterms:W3CDTF">2026-12-31T00:00:00Z</dcterms:created>'
        '<dcterms:modified xsi:type="dcterms:W3CDTF">2026-12-31T00:00:00Z</dcterms:modified>'
        "</cp:coreProperties>"
    )
    app = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">'
        "<Application></Application></Properties>"
    )
    with zipfile.ZipFile(path, "r") as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            if item.filename == "docProps/core.xml":
                zout.writestr(item, core.encode())
            elif item.filename == "docProps/app.xml":
                zout.writestr(item, app.encode())
            else:
                zout.writestr(item, zin.read(item.filename))
    tmp.replace(path)


scrub_xlsx(OUT / "Source_Data.xlsx", "Source Data - " + TITLE)
scrub_xlsx(OUT / "Supplementary_Data.xlsx", "Supplementary Data - " + TITLE)

for png in sorted(OUT.glob("*.png")):
    im = Image.open(png)
    if im.mode != "RGB":
        im = im.convert("RGB")
    else:
        im = im.copy()
    clean = Image.new("RGB", im.size)
    clean.putdata(list(im.getdata()))
    clean.save(png, format="PNG", dpi=(300, 300))

for pdf in sorted(OUT.glob("Fig*.pdf")):
    with pikepdf.open(pdf, allow_overwriting_input=True) as doc:
        if "/Metadata" in doc.Root:
            del doc.Root["/Metadata"]
        for k in list(doc.docinfo.keys()):
            del doc.docinfo[k]
        doc.docinfo["/Author"] = "Yongfeng Shi"
        doc.save(pdf, fix_metadata_version=False)

SW = json.loads((RES / "nc_r01_1_software_versions.json").read_text())

def apt_ver(pkg):
    raw = SW["apt_install_log"]["packages"][pkg]
    return re.match(r"([0-9]+(?:\.[0-9]+)+)", raw).group(1)

analysisinfo = (
    f"R 4.5.0 (GenomicSEM {SW['project_rlib']['GenomicSEM']['Version']}, "
    f"coloc {SW['project_rlib']['coloc']['Version']}, susieR {SW['project_rlib']['susieR']['Version']}, "
    f"data.table {apt_ver('r-cran-data.table')}, ggplot2 {apt_ver('r-cran-ggplot2')}, "
    f"patchwork {apt_ver('r-cran-patchwork')}, jsonlite {apt_ver('r-cran-jsonlite')}), "
    f"PLINK 1.90b7.2, and Python {SW['python']['python']} "
    f"(numpy {SW['python']['packages']['numpy']}, scipy {SW['python']['packages']['scipy']}, "
    f"pandas {SW['python']['packages']['pandas']}, matplotlib {SW['python']['packages']['matplotlib']}). "
    "Functional enrichment used g:Profiler (GO:BP, BH-FDR < 0.05) and tractability annotations used Open Targets Platform v4. "
    "Analysis scripts and aggregate summary tables are publicly available under an MIT licence at "
    "https://github.com/shiyongfeng-R/af-adiposity-gsem."
)
das = (
    "All summary-level datasets are publicly accessible: GIANT-UK Biobank BMI (GWAS Catalog GCST009004) and "
    "unadjusted WHR (GCST008996 / Zenodo 1251813), Locke et al. GIANT BMI, UK Biobank bioimpedance BF% and "
    "sex-stratified I48 AF (Neale Lab Round 2), Agrawal et al. unadjusted and BMI+height-adjusted MRI fat-depot "
    "GWAS (CVDKP / GWAS Catalog), Yuan et al. European discovery AF excluding UK Biobank (GCST90624413) and "
    "UK Biobank EUR replication AF (GCST90624414), FinnGen R13 (I9_AF), CTSN and Harbin LAA cis-eQTLs "
    "(Leblanc et al., 2024), and GTEx v8 cis-eQTLs (EBI eQTL Catalogue, GRCh38). Source Data, including the "
    "Figure 3a plotted SNPs, and Supplementary Data 1-12 are provided with this paper. Manuscript: " + TITLE + "."
)

A = {
    "author": "Yongfeng Shi",
    "lastupdate": "2026-12-31",
    "samplesize": "y",
    "collection": "na",
    "statstests": "y",
    "covariates": "y",
    "assumptions": "y",
    "descstats": "y",
    "nullhypothesis": "y",
    "bayesian": "y",
    "hierarchical": "na",
    "effectsizes": "y",
    "collectioninfo": "No new individual-level data were collected. All analyses used publicly available summary-level GWAS and cis-eQTL statistics from published cohorts listed in Table 1 and Data availability.",
    "analysisinfo": analysisinfo,
    "DAS": das,
    "sex": "Primary Genomic SEM and GWAS-by-subtraction analyses used sex-combined European GWAS summary statistics; sex-stratified LDSC sensitivity analyses were additionally performed using Neale Lab UK Biobank male and female I48 AF and anthropometric summary statistics.",
    "ancestry": "Primary AF and adiposity GWAS cohorts are restricted to European genetic ancestry as defined in the original studies. East Asian Harbin LAA cis-eQTLs (n = 65) were evaluated against European AF GWAS as cross-ancestry tissue eQTL support rather than independent East Asian AF GWAS validation.",
    "population": "Published European GWAS cohorts: discovery AF excluding UK Biobank (192,851 cases / 1,239,541 controls), UK Biobank EUR AF (36,075 cases / 371,874 controls), FinnGen R13 AF (67,783 cases / 241,269 controls), six European adiposity GWAS (N = 38,965 to 806,834), CTSN LAA (n = 62), Harbin LAA (n = 65), and seven GTEx v8 tissues (n = 170 to 702).",
    "recruitment": "No participants were recruited for this secondary summary-statistics study.",
    "ethics": "All analyses relied exclusively on publicly available, de-identified summary-level statistics from previously published studies with institutional ethics approval and participant informed consent; no new ethical approval was required.",
    "Type": "life",
    "sample_size": "No sample-size calculation was performed prior to analysis; the largest publicly available non-overlapping European GWAS summary statistics were used. Post-hoc power diagnostics were computed for M2a central-versus-subcutaneous contrasts (80%-power MDD = 0.504 and 0.666 SD) and UK Biobank single-SNP association power at FAM13B (distinguished from colocalisation power).",
    "exclusions": "Standard LDSC/Genomic SEM QC restricted variants to 1,127,630 well-imputed HapMap3 SNPs (INFO >= 0.9, MAF >= 0.01, MHC excluded for LDSC). Colocalisation required >= 20 overlapping SNPs within +/-500 kb; cross-tissue profiling used a unified paired denominator of 5,458 tuples across 43 LD-independent loci.",
    "replication": "Structural heritability decomposition was compared across non-overlapping discovery AF (6.87%), UK Biobank AF (6.55%), FinnGen R13 (9.16%), and zero-UK Biobank Locke et al. BMI (6.31% in discovery and 4.71% in UK Biobank). The six-trait factor added only +0.62 and +0.99 percentage points over same-input BMI alone (P >= 0.114). Residual AF lead replication in UK Biobank (r = 0.958 across 266 leads; r = 0.944 across 425 loci), conditional on shared adiposity GWAS inputs, is benchmarked side-by-side against raw AF (r = 0.957 and 0.945). Non-replication of the FAM13B colocalisation shift in UK Biobank (PP.H4 0.054 to 0.056) and no significant cardiac tissue enrichment (permutation P = 0.823) are explicitly reported in the Abstract, Results, and Discussion.",
    "randomization": "Not applicable; this is a secondary summary-statistics genetic epidemiology study without experimental group allocation.",
    "blinding": "Not applicable; all analyses used published summary-level GWAS and eQTL statistics.",
}

def xe(s):
    return escape(s)

xml = (
    '<?xml version="1.0" encoding="UTF-8"?>\n'
    '<xfa:datasets xmlns:xfa="http://www.xfa.org/schema/xfa-data/1.0/"><xfa:data><form><Maincontent>'
    f"<Header><author>{xe(A['author'])}</author><lastupdate>{xe(A['lastupdate'])}</lastupdate></Header>"
    "<Universal><Statistics><questions>"
    f"<samplesize>{A['samplesize']}</samplesize><collection>{A['collection']}</collection>"
    f"<statstests>{A['statstests']}</statstests><covariates>{A['covariates']}</covariates>"
    f"<assumptions>{A['assumptions']}</assumptions><descstats>{A['descstats']}</descstats>"
    f"<nullhypothesis>{A['nullhypothesis']}</nullhypothesis><bayesian>{A['bayesian']}</bayesian>"
    f"<hierarchical>{A['hierarchical']}</hierarchical><effectsizes>{A['effectsizes']}</effectsizes>"
    "</questions></Statistics>"
    f"<Software><collectioninfo>{xe(A['collectioninfo'])}</collectioninfo><analysisinfo>{xe(A['analysisinfo'])}</analysisinfo></Software>"
    f"<Dataavail><DAS><howselectedsamplesize>{xe(A['DAS'])}</howselectedsamplesize></DAS></Dataavail></Universal>"
    f"<Humans><humandetails>{xe(A['sex'])}</humandetails><humandetails>{xe(A['ancestry'])}</humandetails>"
    f"<humandetails>{xe(A['population'])}</humandetails><recruitment>{xe(A['recruitment'])}</recruitment>"
    f"<ethics>{xe(A['ethics'])}</ethics></Humans>"
    f"<SelectField><Type>{A['Type']}</Type></SelectField>"
    f"<Life><howselectedsamplesize>{xe(A['sample_size'])}</howselectedsamplesize><exclusions>{xe(A['exclusions'])}</exclusions>"
    f"<limitations>{xe(A['replication'])}</limitations><methodrandomization>{xe(A['randomization'])}</methodrandomization>"
    f"<blindinggroupallocation>{xe(A['blinding'])}</blindinggroupallocation></Life>"
    "<Behavioural><description/><researchsample/><samplingmethod/><collectionprocedure/><timing/><exclusions/><droppedout/><randomization/></Behavioural>"
    "<EEE><Studydesign><studydescription/><sample/><howselectedsamplesize/><collection/><timing/><exclusions/><replication/><methodrandomization/><blindinggroupallocation/><field><answers/></field></Studydesign><FieldWork><conditions/><location/><importexport/><disturbance/></FieldWork></EEE>"
    "<MethodModules><MethodspecificReporting><materials><antibodies>na</antibodies><celllines>na</celllines><palaeontology>na</palaeontology><animals>na</animals><clinical>na</clinical><durc>na</durc><plants>na</plants></materials><methods><chip-seq>na</chip-seq><flowcytometry>na</flowcytometry><mri>na</mri></methods></MethodspecificReporting></MethodModules>"
    "<Antibodies><antibodyprofile/><antibodyvalidation/></Antibodies>"
    '<Celllines><celllinesource/><celllineauthentication/><celllinemycoplasma/><misidentified><misidentified xmlns:xfa="http://www.xfa.org/schema/xfa-data/1.0/" xfa:dataNode="dataGroup"/><rationaleICLAC/></misidentified></Celllines>'
    "<Palaeontology><provenance/><deposition/><dating/><datescheck>0</datescheck><ethics/></Palaeontology>"
    "<Animals><animaldetails/><wildanimals/><ethics/></Animals>"
    "<Clinical><trialreg/><studyprotocol/><datacollection/><outcomes/></Clinical>"
    "<DURC><threatsyn><threatsradio><publichealth/><nationalsecurity/><cropslivestock/><ecosystems/><other/></threatsradio><otherimpacts/><calculatehazards/></threatsyn><hazards><hazardsfield/></hazards><concernyn><experimentsradio><vaccine/><resistance/><virulence/><transmissibility/><hostrange/><evadediagnostic/><weaponization/><other/></experimentsradio><otherexperiments/><calculateexperiments/></concernyn><calculatehazardsexperiments/><precautionsbenefits><biosecurityprecautions/><biosecurityoversight/><benefits/><communicationbenefits/></precautionsbenefits></DURC>"
    "<seedstocks/><novelplantgenotypes/><authentication/>"
    '<ChIPseq><DataPresentation><confirm><deposition>0</deposition><graphfiles>0</graphfiles></confirm><refaccess/><GEOlist/><genome><browser xmlns:xfa="http://www.xfa.org/schema/xfa-data/1.0/" xfa:dataNode="dataGroup"/><genomebrowser/></genome></DataPresentation><MethodologicalDetails><replicates/><seqdepth/><antibodies/><peakcalling/><dataquality/><software/></MethodologicalDetails></ChIPseq>'
    "<FlowCytometry><DataPresentation><axislabels>0</axislabels><axisscales>0</axisscales><plots>0</plots><numberpercentage>0</numberpercentage></DataPresentation><MethodologicalDetails><sampleprep/><instrumentdata/><software/><abundancecellpop/><gating/><gatingcheck>0</gatingcheck></MethodologicalDetails></FlowCytometry>"
    '<MRI><ExperimentalDesign><DescExDes/><UnitsIntervals/><BehavMeas/></ExperimentalDesign><Acquisition><TypeImaging/><FieldStrength/><ImgParam/><AreaAcquisition/><DiffMRI><DiffMRIradio/><Parameters/></DiffMRI></Acquisition><Preprocessing><SoftwarepreProcessing/><Approaches/><Template/><ArtifactRemoval/><MethodVolCens/></Preprocessing><Statisticalmodelinginterference><ModelType/><EffectTested/><Analysistype><participants/><IfROI/></Analysistype><Inference><Inference xmlns:xfa="http://www.xfa.org/schema/xfa-data/1.0/" xfa:dataNode="dataGroup"/><Inferenceresponse/></Inference><TypeCorrection/><Models><checklist><connectivity/><graph/><multimod/></checklist><Connectivity/><GraphAnalysis/><MultiMod/></Models></Statisticalmodelinginterference></MRI>'
    "</Maincontent></form></xfa:data></xfa:datasets>"
)

rs_out = OUT / "Nature_Portfolio_Reporting_Summary.pdf"
with pikepdf.open(RS_TEMPLATE) as pdf:
    xfa = pdf.Root.AcroForm.XFA
    replaced = False
    for i in range(0, len(xfa), 2):
        if str(xfa[i]) == "datasets":
            xfa[i + 1] = pdf.make_stream(xml.encode("utf-8"))
            replaced = True
            break
    assert replaced
    pdf.Root["/NeedsRendering"] = True
    if "/Metadata" in pdf.Root:
        del pdf.Root["/Metadata"]
    for k in list(pdf.docinfo.keys()):
        del pdf.docinfo[k]
    pdf.docinfo["/Author"] = "Yongfeng Shi"
    pdf.docinfo["/Title"] = "Nature Portfolio Reporting Summary"
    pdf.save(rs_out, fix_metadata_version=False)
print("wrote reporting summary")
print(analysisinfo)
