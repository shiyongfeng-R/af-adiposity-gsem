#!/usr/bin/env python3
"""Build the Nature Communications submission package from locked master_metrics.json."""

from decimal import Decimal, ROUND_HALF_UP
import html
import json
import os
import math
import re
import subprocess
import zipfile
from pathlib import Path

import pandas as pd
import docx
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor
import openpyxl
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter
import pikepdf

BASE = Path(os.environ.get("AF_GSEM_BASE", "/workspace/af_adiposity_gsem"))
RES = BASE / "results"
SUB = BASE / "submission" / "nc_R01_1"
SUB.mkdir(parents=True, exist_ok=True)

M = json.loads((RES / "master_metrics.json").read_text())
M_R01 = json.loads((RES / "nc_r01_targeted_metrics.json").read_text())
R_VER = '4.5.0'
GSEM_VER = '0.0.5'
COLOC_VER = '5.2.3'
SUSIE_VER = '0.14.2'
DT_VER = '1.17.0'
GG_VER = '3.5.1'
PW_VER = '1.3.0'
JL_VER = '1.9.1'
PY_VER = '3.13.5'
NP_VER = '2.5.5'
SP_VER = '1.18.1'
PD_VER = '3.0.6'
MPL_VER = '3.11.2'
PLINK_VER = '1.90b7.2'

ADJ_R01 = M_R01['adjbmi_joint_wald']['AF_Yuan']
ADJ = json.loads((RES / "phase1b_adjbmi_metrics.json").read_text())
REFS_RAW = json.loads((RES / "reference_verification.json").read_text())
REF_BY_KEY = {r["key"]: r for r in REFS_RAW}
REF_BY_KEY["wu2026"] = {
    "key": "wu2026", "source": "EuropePMC", "pmid": "42304163", "doi": "10.1111/dom.71016",
    "title": "Integrated Genomic and Transcriptomic Analysis Reveals the Genetic Basis and Causal Association Between Obesity and Atrial Fibrillation.",
    "journal": "Diabetes Obes. Metab.", "year": "2026", "volume": "28", "pages": "8113–8127",
    "pub_type": "journal-article",
    "authors": ["Wu, X.", "Xu, G.", "Wang, R.", "Cai, Q.", "Kang, J.", "Ruan, M.", "Ren, J.", "Li, Y.", "Gong, L."]
}
SEX_SUM = json.loads((RES / "phase2b_sex_stratified_summary.json").read_text())

TODAY_ISO = "2026-12-29T00:00:00Z"

def fmt_num(x, d=2):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NA"
    val = Decimal(str(float(x)))
    q = Decimal("1") if d == 0 else Decimal("1." + "0" * d)
    r = val.quantize(q, rounding=ROUND_HALF_UP)
    if r == 0:
        r = Decimal("0").quantize(q)
    s = f"{r:.{d}f}"
    return s.replace("-", "−")

def fmt_signed(x, d=3):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NA"
    val = Decimal(str(float(x)))
    q = Decimal("1." + "0" * d)
    r = val.quantize(q, rounding=ROUND_HALF_UP)
    if r == 0:
        return f"0.{'0'*d}"
    return f"+{r:.{d}f}" if r > 0 else f"−{abs(r):.{d}f}"

def fmt_p(p):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "NA"
    p = float(p)
    if p <= 1e-300:
        return "<1.0 × 10^(−300)"
    if p < 0.001:
        exp = int(math.floor(math.log10(p)))
        mant = p / (10 ** exp)
        m_str = fmt_num(mant, 1)
        if m_str == "10.0":
            m_str = "1.0"
            exp += 1
        return f"{m_str} × 10^({str(exp).replace('-', '−')})"
    return fmt_num(p, 3)

def fmt_int(n):
    return f"{int(round(float(n))):,}"

TRAIT_LABEL = {
    "BMI": "Body mass index (BMI)",
    "WHR": "Waist-to-hip ratio (WHR)",
    "BFpct": "Body fat percentage (BF%)",
    "VAT": "Visceral adipose tissue (MRI VAT)",
    "ASAT": "Abdominal subcutaneous adipose tissue (MRI ASAT)",
    "GFAT": "Gluteofemoral adipose tissue (MRI GFAT)",
    "AF_Yuan": "Discovery AF (Yuan 2025, EUR excl. UKB)",
    "AF_UKB": "Replication AF (UK Biobank EUR)",
    "AF_FinnGen": "Sensitivity AF (FinnGen R13)",
    "VATadj": "BMI- and height-adjusted VAT",
    "ASATadj": "BMI- and height-adjusted ASAT",
    "GFATadj": "BMI- and height-adjusted GFAT",
}

TISSUE_LABEL = {
    "Heart_Atrial_Appendage": "Heart: Atrial Appendage",
    "Heart_Left_Ventricle": "Heart: Left Ventricle",
    "Adipose_Subcutaneous": "Adipose: Subcutaneous",
    "Adipose_Visceral_Omentum": "Adipose: Visceral Omentum",
    "Brain_Hypothalamus": "Brain: Hypothalamus",
    "Artery_Aorta": "Artery: Aorta",
    "Muscle_Skeletal": "Muscle: Skeletal",
}

STREAM_LABEL = {
    "Raw_AF": "Raw AF",
    "Residual_AF": "Residual AF",
    "Common_Adiposity": "Common adiposity",
}

CITED_ORDER = []
CITED_NUM = {}

def cite(*keys):
    nums = []
    for k in keys:
        if k not in REF_BY_KEY:
            raise KeyError(f"Unverified reference key: {k}")
        if k not in CITED_NUM:
            CITED_ORDER.append(k)
            CITED_NUM[k] = len(CITED_ORDER)
        nums.append(CITED_NUM[k])
    nums = sorted(set(nums))
    ranges = []
    start = prev = nums[0]
    for n in nums[1:]:
        if n == prev + 1:
            prev = n
        else:
            ranges.append(f"{start}–{prev}" if prev - start >= 2 else (f"{start},{prev}" if prev > start else f"{start}"))
            start = prev = n
    ranges.append(f"{start}–{prev}" if prev - start >= 2 else (f"{start},{prev}" if prev > start else f"{start}"))
    return ",".join(ranges)

def format_nature_ref(idx, rec):
    authors = rec.get("authors", [])
    if len(authors) > 5:
        auth_str = ", ".join(authors[:5]) + " et al."
    elif len(authors) > 1:
        auth_str = ", ".join(authors[:-1]) + " & " + authors[-1]
    elif len(authors) == 1:
        auth_str = authors[0]
        if not auth_str.endswith("."):
            auth_str += "."
    else:
        auth_str = "Consortium."
    title = rec.get("title", "").rstrip(".")
    journal = rec.get("journal", "")
    vol = str(rec.get("volume", "")).strip()
    pages = str(rec.get("pages", "")).replace("-", "–").strip()
    year = str(rec.get("year", "")).strip()
    doi = str(rec.get("doi", "")).strip()
    parts = [f"{idx}. {auth_str} {title}. *{journal}*"]
    if vol and pages:
        parts.append(f" **{vol}**, {pages} ({year}).")
    elif vol:
        parts.append(f" **{vol}** ({year}).")
    else:
        parts.append(f" ({year}).")
    if doi:
        parts.append(f" https://doi.org/{doi}")
    return "".join(parts)

BOLD_RE = re.compile(r"\*\*(.+?)\*\*")
INLINE_RE = re.compile(r"(\^\[[^\]]+\]|\^\([^)]+\)|_\{[^}]+\}|\*[^*\s](?:[^*]*?[^*\s])?\*|\*[^*\s]\*)")

def _emit_run(p, txt, font_size, bold, italic, color_rgb, sup=False, sub=False):
    if not txt:
        return
    r = p.add_run(txt)
    r.font.name = "Arial"
    r.font.size = Pt(font_size)
    r.bold = bold
    r.italic = italic
    if sup:
        r.font.superscript = True
    if sub:
        r.font.subscript = True
    if color_rgb:
        r.font.color.rgb = RGBColor(*color_rgb)

def _add_inline_runs(p, text, font_size, bold, italic, color_rgb):
    pos = 0
    for m in INLINE_RE.finditer(text):
        if m.start() > pos:
            _emit_run(p, text[pos:m.start()], font_size, bold, italic, color_rgb)
        tok = m.group(0)
        if tok.startswith("^["):
            _emit_run(p, "[" + tok[2:-1] + "]", font_size, bold, italic, color_rgb, sup=True)
        elif tok.startswith("^("):
            _emit_run(p, tok[2:-1], font_size, bold, italic, color_rgb, sup=True)
        elif tok.startswith("_{"):
            _emit_run(p, tok[2:-1], font_size, bold, italic, color_rgb, sub=True)
        elif tok.startswith("*"):
            _emit_run(p, tok[1:-1], font_size, bold, True, color_rgb)
        pos = m.end()
    if pos < len(text):
        _emit_run(p, text[pos:], font_size, bold, italic, color_rgb)

def add_rich_runs(p, text, font_size=10.5, bold=False, italic=False, color_rgb=None):
    pos = 0
    for m in BOLD_RE.finditer(text):
        if m.start() > pos:
            _add_inline_runs(p, text[pos:m.start()], font_size, bold, italic, color_rgb)
        _add_inline_runs(p, m.group(1), font_size, True, italic, color_rgb)
        pos = m.end()
    if pos < len(text):
        _add_inline_runs(p, text[pos:], font_size, bold, italic, color_rgb)

def configure_doc(doc, line_numbers=False, page_numbers=True, margins=1.0):
    for s in doc.sections:
        s.top_margin = Inches(margins)
        s.bottom_margin = Inches(margins)
        s.left_margin = Inches(margins)
        s.right_margin = Inches(margins)
        if line_numbers:
            ln = OxmlElement("w:lnNumType")
            ln.set(qn("w:countBy"), "1")
            ln.set(qn("w:restart"), "continuous")
            s._sectPr.append(ln)
        if page_numbers:
            footer = s.footer
            fp = footer.paragraphs[0]
            fp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
            fp_pPr = fp._p.get_or_add_pPr()
            fp_pPr.append(OxmlElement("w:suppressLineNumbers"))
            r1 = fp.add_run("Page ")
            r1.font.name = "Arial"
            r1.font.size = Pt(8.5)
            for fld_name in ["PAGE", " of ", "NUMPAGES"]:
                if fld_name == " of ":
                    ro = fp.add_run(" of ")
                    ro.font.name = "Arial"
                    ro.font.size = Pt(8.5)
                else:
                    fld = OxmlElement("w:fldSimple")
                    fld.set(qn("w:instr"), fld_name)
                    fp._p.append(fld)
    normal = doc.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(10.5)

def add_heading(doc, text, level=1, page_break_before=False):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(12 if level == 1 else 8)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    if page_break_before:
        p.paragraph_format.page_break_before = True
    sz = 12.0 if level == 1 else 10.5
    add_rich_runs(p, text, font_size=sz, bold=True)
    return p

def add_rich_para(doc, text, space_after=6, line_spacing=1.5, font_size=10.5, bold=False, italic=False, keep_with_next=False, align=WD_ALIGN_PARAGRAPH.LEFT):
    p = doc.add_paragraph()
    p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line_spacing
    p.paragraph_format.keep_with_next = keep_with_next
    add_rich_runs(p, text, font_size=font_size, bold=bold, italic=italic)
    return p

def add_sci_three_line_table(doc, title, headers, rows, footnote=None, col_widths=None, font_size=8.5, page_break_before=False, keep_table_together=False):
    tp = doc.add_paragraph()
    tp.paragraph_format.space_before = Pt(10)
    tp.paragraph_format.space_after = Pt(4)
    tp.paragraph_format.keep_with_next = True
    if page_break_before:
        tp.paragraph_format.page_break_before = True
    add_rich_runs(tp, title, font_size=9.5, bold=True)

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False

    tblPr = tbl._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
        '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
        '<w:left w:val="none"/><w:right w:val="none"/>'
        '<w:insideH w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)

    def set_cell_margins(cell):
        tcPr = cell._tc.get_or_add_tcPr()
        tcMar = parse_xml(
            f'<w:tcMar {nsdecls("w")}>'
            '<w:top w:w="50" w:type="dxa"/><w:bottom w:w="50" w:type="dxa"/>'
            '<w:left w:w="75" w:type="dxa"/><w:right w:w="75" w:type="dxa"/>'
            '</w:tcMar>'
        )
        tcPr.append(tcMar)

    hdr_row = tbl.rows[0]
    trPr = hdr_row._tr.get_or_add_trPr()
    trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))
    trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))

    for j, h in enumerate(headers):
        cell = hdr_row.cells[j]
        if col_widths:
            cell.width = Inches(col_widths[j])
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        set_cell_margins(cell)
        tcPr = cell._tc.get_or_add_tcPr()
        tcPr.append(parse_xml(
            f'<w:tcBorders {nsdecls("w")}>'
            '<w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
            '<w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
            '<w:left w:val="none"/><w:right w:val="none"/>'
            '</w:tcBorders>'
        ))
        p = cell.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(1)
        p.paragraph_format.space_after = Pt(1)
        p.paragraph_format.line_spacing = 1.05
        if keep_table_together:
            p.paragraph_format.keep_with_next = True
        add_rich_runs(p, h, font_size=font_size, bold=True)

    for i, row_vals in enumerate(rows):
        row = tbl.rows[i + 1]
        r_trPr = row._tr.get_or_add_trPr()
        r_trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))
        is_last = (i == len(rows) - 1)
        for j, val in enumerate(row_vals):
            cell = row.cells[j]
            if col_widths:
                cell.width = Inches(col_widths[j])
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            set_cell_margins(cell)
            if is_last:
                tcPr = cell._tc.get_or_add_tcPr()
                tcPr.append(parse_xml(
                    f'<w:tcBorders {nsdecls("w")}>'
                    '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
                    '<w:top w:val="none"/><w:left w:val="none"/><w:right w:val="none"/>'
                    '</w:tcBorders>'
                ))
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(1)
            p.paragraph_format.space_after = Pt(1)
            p.paragraph_format.line_spacing = 1.05
            if keep_table_together and not is_last:
                p.paragraph_format.keep_with_next = True
            if is_last and footnote:
                p.paragraph_format.keep_with_next = True
            add_rich_runs(p, str(val), font_size=font_size)

    if footnote:
        fp = doc.add_paragraph()
        fp.paragraph_format.space_before = Pt(3)
        fp.paragraph_format.space_after = Pt(8)
        fp.paragraph_format.line_spacing = 1.15
        add_rich_runs(fp, footnote, font_size=8.0)
    else:
        sp = doc.add_paragraph()
        sp.paragraph_format.space_after = Pt(6)

def scrub_ooxml_metadata(path: Path, author="Yongfeng Shi", title=""):
    tmp = path.with_suffix(".tmp" + path.suffix)
    core_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
        'xmlns:dc="http://purl.org/dc/elements/1.1/" '
        'xmlns:dcterms="http://purl.org/dc/terms/" '
        'xmlns:dcmitype="http://purl.org/dc/dcmitype/" '
        'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
        f'<dc:title>{html.escape(title)}</dc:title>'
        f'<dc:creator>{html.escape(author)}</dc:creator>'
        f'<cp:lastModifiedBy>{html.escape(author)}</cp:lastModifiedBy>'
        '<cp:revision>1</cp:revision>'
        f'<dcterms:created xsi:type="dcterms:W3CDTF">{TODAY_ISO}</dcterms:created>'
        f'<dcterms:modified xsi:type="dcterms:W3CDTF">{TODAY_ISO}</dcterms:modified>'
        '</cp:coreProperties>'
    )
    app_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">'
        '<Application></Application>'
        '</Properties>'
    )
    with zipfile.ZipFile(path, "r") as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        names = set(zin.namelist())
        for item in zin.infolist():
            if item.filename == "docProps/core.xml":
                zout.writestr(item, core_xml.encode("utf-8"))
            elif item.filename == "docProps/app.xml":
                zout.writestr(item, app_xml.encode("utf-8"))
            else:
                zout.writestr(item, zin.read(item.filename))
        if "docProps/core.xml" not in names:
            zout.writestr("docProps/core.xml", core_xml.encode("utf-8"))
    tmp.replace(path)

def convert_docx_to_pdf_scrubbed(docx_path: Path, title=""):
    subprocess.run(
        ["libreoffice", "--headless", "--convert-to", "pdf", "--outdir", str(docx_path.parent), str(docx_path)],
        check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    pdf_path = docx_path.with_suffix(".pdf")
    with pikepdf.open(pdf_path, allow_overwriting_input=True) as pdf:
        if "/Metadata" in pdf.Root:
            del pdf.Root["/Metadata"]
        for k in list(pdf.docinfo.keys()):
            del pdf.docinfo[k]
        pdf.docinfo["/Author"] = "Yongfeng Shi"
        if title:
            pdf.docinfo["/Title"] = title
        pdf.save(pdf_path, fix_metadata_version=False)
    return pdf_path

# Extract locked metrics
p1 = M["phase1_ldsc_cfa_sem"]
p1b = M["phase1b_adjbmi_sensitivity"]
p2 = M["phase2_gwas_by_subtraction"]
vd = M["phase2_variant_decomposition"]
lc = M["phase2_laa_coloc_strict_ge20snps"]

v_ukb = M["v3_p0_1_ukb_internal_decomposition"]
v_int = M["v3_p0_2_intercept_and_nonukb_bmi"]
v_ug  = M["v3_p0_3_usergwas_exact_validation"]
v_sen = M["v3_p0_4_sensitivity_ci_power"]
v_fm  = M["v3_p1_1_fam13b_hivep3_finemapping"]
v_ct  = M["v3_p1_2_cross_tissue_coloc"]

h2 = p1["h2"]
rg = p1["rg_matrix"]
cfa = p1["cfa_model_fit"]
sp_yuan = p1["structural_per_outcome"]["AF_Yuan"]
sp_ukb = p1["structural_per_outcome"]["AF_UKB"]
sp_fg = p1["structural_per_outcome"]["AF_FinnGen"]

adj_yuan = p1b["multivariate_sem"]["AF_Yuan"]
adj_ukb = p1b["multivariate_sem"]["AF_UKB"]
adj_ci_yuan = v_sen["adjbmi_joint_r2_ci"]["AF_Yuan"]
adj_ci_ukb = v_sen["adjbmi_joint_r2_ci"]["AF_UKB"]

h2_rec = v_sen["h2_reconciliation"]
pow_yuan = v_sen["m2a_power_equivalence"]["AF_Yuan"]
pow_ukb = v_sen["m2a_power_equivalence"]["AF_UKB"]
sex_diff = v_sen["sex_stratified_m1_diff"]

nonukb = v_int["nonukb_giant_bmi_locke2015"]
int9 = v_int["ldsc_9x9_summary"]

ukb_266 = v_ukb["replication_266_residual_leads"]["vs_ukb_residual"]
ukb_425 = v_ukb["replication_427_AF_leads_direct"]["vs_ukb_residual"]
ukb_13 = v_ukb["adiposity_13_loci_replication"]

ct_80 = v_ct["tissue_preference_contrast_080"]["hits_2x2"]
ct_50 = v_ct["tissue_preference_contrast_050"]["hits_2x2"]

fam_ctsn_1e5 = next(x for x in v_fm["FAM13B"]["ctsn_p12_sensitivity"]["grid"] if abs(x["p12"] - 1e-5) < 1e-9)
fam_ctsn_1e6 = next(x for x in v_fm["FAM13B"]["ctsn_p12_sensitivity"]["grid"] if abs(x["p12"] - 1e-6) < 1e-9)
fam_gtex_1e5 = next(x for x in v_fm["FAM13B"]["gtex_haa_p12_sensitivity"]["grid"] if abs(x["p12"] - 1e-5) < 1e-9)
fam_gtex_1e6 = next(x for x in v_fm["FAM13B"]["gtex_haa_p12_sensitivity"]["grid"] if abs(x["p12"] - 1e-6) < 1e-9)
hiv_ctsn_1e5 = next(x for x in v_fm["HIVEP3"]["ctsn_p12_sensitivity"]["grid"] if abs(x["p12"] - 1e-5) < 1e-9)
hiv_ctsn_1e6 = next(x for x in v_fm["HIVEP3"]["ctsn_p12_sensitivity"]["grid"] if abs(x["p12"] - 1e-6) < 1e-9)
hiv_gtex_1e5 = next(x for x in v_fm["HIVEP3"]["gtex_haa_p12_sensitivity"]["grid"] if abs(x["p12"] - 1e-5) < 1e-9)

loci_ci_df = pd.read_csv(RES / "v31_427_loci_master.tsv", sep="\t")
ukb_decomp_df = pd.read_csv(RES / "v3_ukb_internal_decomposition.tsv", sep="\t")
thresh_df = pd.read_csv(RES / "v31_threshold_sensitivity.tsv", sep="\t")
qsnp3_df = pd.read_csv(RES / "v31_qsnp_multimodel_sensitivity.tsv", sep="\t")
ld_enr_df = pd.read_csv(RES / "v3_ld_aware_enrichment.tsv", sep="\t")
v31 = M["v31_updates"]
v31_fam = v31["fam13b_hivep3_unified_coloc"]
v31_rep = v31["replication_benchmark"]
v31_cls = v31["classification_and_qsnp"]
v31_ts  = v31["tissue_specificity_unified"]
fam_uni_df = pd.read_csv(RES / "v31_fam13b_unified_coloc.tsv", sep="\t")
int9_df = pd.read_csv(RES / "v3_ldsc_intercept_9x9.tsv", sep="\t")
ug427_df = pd.read_csv(RES / "v3_usergwas_validation_427.tsv", sep="\t")
raw_vs_sub_df = pd.read_csv(RES / "step23_laa_coloc_raw_vs_subtracted.tsv", sep="\t")
drug_df = pd.read_csv(RES / "phase2b_druggability.csv")
pw_df = pd.read_csv(RES / "phase2b_pathways.csv")
cfa_m2a_df = pd.read_csv(RES / "phase1_cfa_results_M2a_central_vs_subcut.csv")
m2a_cor_row = cfa_m2a_df[(cfa_m2a_df["op"] == "~~") & (cfa_m2a_df["lhs"] != cfa_m2a_df["rhs"])].iloc[0]
m2a_cor_val = float(m2a_cor_row["STD_Genotype"])
m2a_cor_se = float(m2a_cor_row["STD_Genotype_SE"])

# ===========================================================================
# 1. BUILD MAIN MANUSCRIPT DOCX + PDF
# ===========================================================================
doc = Document()
configure_doc(doc, line_numbers=True, page_numbers=True, margins=1.0)

TITLE = "Genomic decomposition of atrial fibrillation reveals shared and distinct genetic architectures with adiposity"

add_rich_para(doc, TITLE, space_after=10, line_spacing=1.2, font_size=15, bold=True)
add_rich_para(
    doc,
    "Zhuo Zhao, MD, PhD^(a), Meijia Liu, MD^(b), Yihang Song, MD^(a), Xin Zheng, MD^(a), Yongfeng Shi, MD, PhD^(a,*)",
    space_after=8, line_spacing=1.3, font_size=11
)
add_rich_para(
    doc,
    "^(a)Department of Cardiology, The Second Hospital of Jilin University, 4026 Yatai Street, Nanguan District, Changchun 130041, Jilin Province, China.",
    space_after=2, line_spacing=1.2, font_size=9.5
)
add_rich_para(
    doc,
    "^(b)Department of Ultrasound, The Second Hospital of Jilin University, Changchun, Jilin Province, China.",
    space_after=8, line_spacing=1.2, font_size=9.5
)
add_rich_para(
    doc,
    "*Corresponding author: Yongfeng Shi, MD, PhD, Department of Cardiology, The Second Hospital of Jilin University, 4026 Yatai Street, Nanguan District, Changchun 130041, Jilin Province, China. Email: shiyf@jlu.edu.cn (ORCID: 0000-0002-0963-4443).",
    space_after=4, line_spacing=1.2, font_size=9.5
)
add_rich_para(
    doc,
    "Author emails and ORCIDs: Zhuo Zhao (lemon_zhaozhuo@jlu.edu.cn); Meijia Liu (liumeijia@jlu.edu.cn; 0000-0003-3864-6985); Yihang Song (songyh54@163.com; 0009-0001-1626-4962); Xin Zheng (13946901570@163.com; 0009-0004-1845-7874); Yongfeng Shi (shiyf@jlu.edu.cn; 0000-0002-0963-4443).",
    space_after=10, line_spacing=1.2, font_size=9.0
)

add_heading(doc, "Abstract", level=1)
ABSTRACT_TEXT = (
    "How much European atrial fibrillation (AF) SNP heritability is shared with common adiposity, and whether "
    "multi-trait decomposition adds value over BMI alone, remain unquantified. Integrating six anthropometric "
    "and MRI fat-depot GWAS with non-overlapping AF discovery (192,851 cases) and UK Biobank (36,075 cases) "
    "cohorts via Genomic SEM, a common adiposity factor explains "
    f"{fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% of AF SNP heritability (UK Biobank: "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}%), adding only "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['delta_r2_pp'], 2)} and "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['delta_r2_pp'], 2)} percentage points over same-input BMI alone "
    "(*P* ≥ 0.114), with no detectable depot difference or adjusted-MRI excess (*P* ≥ 0.129). Residual AF "
    f"retains {fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% of AF heritability and replicates "
    "comparably to raw AF in UK Biobank conditional on shared adiposity inputs "
    f"(*r* = {fmt_num(v31_rep['residual_266_leads']['residual_AF']['pearson_r'], 3)} vs "
    f"{fmt_num(v31_rep['residual_266_leads']['raw_AF']['pearson_r'], 3)}). Across 427 AF loci, 13 meet "
    "Bonferroni adiposity-associated criteria (four *Q*_{SNP}-heterogeneous). Discovery *FAM13B* atrial eQTL "
    "colocalisation shifts (PP.H4 0.169 to 0.998) do not replicate in UK Biobank (0.054 to 0.056), and "
    "seven-tissue profiling shows no cardiac-specific shift (*P* = 0.823)."
)
abs_plain = re.sub(r"[*{}^_]", "", ABSTRACT_TEXT)
abs_wc = len(abs_plain.split())
print(f"Abstract word count: {abs_wc} (limit <= 150)")
assert abs_wc <= 150, f"Abstract word count {abs_wc} exceeds 150!"
add_rich_para(doc, ABSTRACT_TEXT, space_after=10)

main_text_paras = []
def add_main_para(text):
    main_text_paras.append(re.sub(r"[*{}^_]|\^\[[^\]]+\]", "", text))
    add_rich_para(doc, text, space_after=6, line_spacing=1.5)

add_heading(doc, "Introduction", level=1)
add_main_para(
    f"Atrial fibrillation (AF) is the most common sustained cardiac arrhythmia worldwide and carries elevated "
    f"risks of stroke, heart failure, and mortality^[{cite('kornej2020','vangelder2024')}]. Excess adiposity is "
    f"a major modifiable risk factor: a randomised clinical trial^[{cite('abed2013')}] and prospective cohort follow-up^[{cite('pathak2015')}] show that structured weight loss lowers AF symptom "
    f"burden and recurrence, and Mendelian randomisation supports a causal "
    f"effect of higher body mass index (BMI) and body fat mass on AF incidence^[{cite('larsson2020_mr','chatterjee2017_mr')}]. "
    f"Whether that shared genetic liability reflects overall adipose mass or regional fat distribution—such "
    f"as visceral versus subcutaneous depots quantified by magnetic resonance imaging (MRI)^[{cite('karlsson2019','agrawal2022')}]—"
    f"remains unsettled."
)
add_main_para(
    f"Large-scale AF genome-wide association studies (GWAS) have mapped hundreds of loci^[{cite('roselli2018','nielsen2018')}] "
    f"enriched in atrial electrophysiology, sarcomeric remodelling, and cardiac transcription factors across multi-ancestry cohorts^[{cite('miyazawa2023','yuan2025')}]. "
    f"Because standard case–control AF GWAS reflect total disease liability, association signals combine "
    f"variants statistically associated with systemic adiposity with residual AF genetic variation. "
    f"Genomic Structural Equation Modelling (Genomic SEM)^[{cite('grotzinger2019')}] and GWAS-by-subtraction^[{cite('demange2021')}] "
    f"allow latent common-adiposity variance to be partitioned from a residual AF component using summary "
    f"statistics while accounting for sample overlap through the linkage disequilibrium score regression "
    f"(LDSC) sampling covariance matrix^[{cite('buliksullivan2015_h2','buliksullivan2015_rg')}]."
)
add_main_para(
    f"Here we integrate six European anthropometric, bioimpedance, and MRI fat-depot GWAS^[{cite('pulit2019','agrawal2022','bycroft2018')}] "
    f"with non-overlapping European AF discovery and UK Biobank replication cohorts^[{cite('yuan2025')}], "
    f"a zero-UK Biobank BMI sensitivity dataset^[{cite('locke2015')}], human left atrial appendage (LAA) "
    f"cis-eQTL cohorts across European and East Asian ancestries^[{cite('leblanc2024')}], and seven GTEx v8 "
    f"tissues from the eQTL Catalogue^[{cite('gtex2020','kerimov2021')}]. We quantify how much AF SNP "
    f"heritability is shared with common adiposity versus regional depots, test variant-level decomposition "
    f"across 427 AF lead loci with bootstrap uncertainty and internal UK Biobank replication, and evaluate "
    f"how subtracting common adiposity alters multi-tissue and LAA cis-eQTL colocalisation, including "
    f"multi-signal fine-mapping^[{cite('wang2020','wallace2021')}]."
)

add_heading(doc, "Results", level=1)

add_heading(doc, "Genetic correlation and sample-overlap structure across nine traits", level=2)
add_main_para(
    f"All nine European GWAS—six adiposity phenotypes (BMI, unadjusted waist-to-hip ratio [WHR], body fat "
    f"percentage [BF%], MRI visceral adipose tissue [VAT], abdominal subcutaneous adipose tissue [ASAT], "
    f"and gluteofemoral adipose tissue [GFAT]) and three AF cohorts (discovery AF excluding UK Biobank, "
    f"n = 192,851 cases / 1,239,541 controls; UK Biobank replication AF, n = 36,075 cases / 371,874 controls; "
    f"and FinnGen Release 13 sensitivity AF, n = 67,783 cases / 241,269 controls^[{cite('yuan2025','kurki2023')}])—"
    f"were harmonised to 1,127,630 GRCh38 HapMap3 autosomes. Raw file auditing confirmed that the Pulit et al. "
    f"WHR dataset (GWAS Catalog GCST008996) represents unadjusted WHR rather than BMI-adjusted WHR (sentinel "
    f"*FTO* rs1421085 *β* = {fmt_signed(-0.0398, 4)}, *P* = 4.1 × 10^(−118)). All traits showed well-powered "
    f"LDSC SNP heritability (*h*² *Z* = 11.8 to 34.3; **Fig. 1b**, Supplementary Table 1). Every adiposity "
    f"trait exhibited positive genetic correlation with AF across all three cohorts (discovery AF *r*_{{g}} = "
    f"{fmt_num(rg['WHR']['AF_Yuan'], 3)} to {fmt_num(rg['GFAT']['AF_Yuan'], 3)}; UK Biobank AF *r*_{{g}} = "
    f"{fmt_num(rg['WHR']['AF_UKB'], 3)} to {fmt_num(rg['GFAT']['AF_UKB'], 3)}; all Bonferroni *P* < 2.8 × 10^(−5); "
    f"**Fig. 1a**). Discovery AF and UK Biobank AF were genetically concordant (*r*_{{g}} = "
    f"{fmt_num(rg['AF_Yuan']['AF_UKB'], 3)})."
)
add_main_para(
    f"Inspection of the full 9 × 9 LDSC cross-trait intercept matrix clarified sample-overlap structure "
    f"(Supplementary Table 2). Discovery AF and UK Biobank AF showed minimal cross-trait intercept "
    f"({fmt_num(int9['intercept_AF_Yuan_vs_AF_UKB'], 4)}), consistent with non-overlapping AF cohorts, whereas "
    f"discovery AF and FinnGen R13 showed substantial overlap (intercept = {fmt_num(int9['intercept_AF_Yuan_vs_AF_FinnGen'], 4)}) "
    f"because Yuan et al. includes FinnGen R12; FinnGen R13 was therefore treated as a non-independent "
    f"sensitivity cohort. Because the six adiposity GWAS include UK Biobank participants, cross-trait "
    f"intercepts between adiposity traits and UK Biobank AF ranged from {fmt_num(int9['range_intercept_adip_vs_AF_UKB'][0], 4)} "
    f"to {fmt_num(int9['range_intercept_adip_vs_AF_UKB'][1], 4)}, compared with "
    f"{fmt_num(int9['range_intercept_adip_vs_AF_Yuan'][0], 4)} to {fmt_num(int9['range_intercept_adip_vs_AF_Yuan'][1], 4)} "
    f"for discovery AF. Genomic SEM incorporates these intercepts directly in its sampling covariance matrix "
    f"*V*. To verify that adiposity–UK Biobank overlap did not inflate replication estimates, we also tested "
    f"the GIANT-only BMI GWAS of Locke et al.^[{cite('locke2015')}] (*N*_{{max}} = 339,224; zero UK Biobank "
    f"participants). Cross-trait intercepts with all three AF cohorts were near zero (discovery "
    f"{fmt_num(nonukb['AF_Yuan']['ldsc_cross_trait_intercept'], 4)}; UK Biobank "
    f"{fmt_num(nonukb['AF_UKB']['ldsc_cross_trait_intercept'], 4)}; FinnGen "
    f"{fmt_num(nonukb['AF_FinnGen']['ldsc_cross_trait_intercept'], 4)}), and standardised genetic effects on "
    f"AF remained consistent: discovery *β* = {fmt_signed(nonukb['AF_Yuan']['beta_std'], 3)} (SE "
    f"{fmt_num(nonukb['AF_Yuan']['beta_std_se'], 3)}, *P* = {fmt_p(nonukb['AF_Yuan']['p_value'])}, "
    f"*R*² = {fmt_num(nonukb['AF_Yuan']['r2_pct'], 2)}%), UK Biobank *β* = "
    f"{fmt_signed(nonukb['AF_UKB']['beta_std'], 3)} (SE {fmt_num(nonukb['AF_UKB']['beta_std_se'], 3)}, "
    f"*P* = {fmt_p(nonukb['AF_UKB']['p_value'])}, *R*² = {fmt_num(nonukb['AF_UKB']['r2_pct'], 2)}%), and "
    f"FinnGen *β* = {fmt_signed(nonukb['AF_FinnGen']['beta_std'], 3)} (SE "
    f"{fmt_num(nonukb['AF_FinnGen']['beta_std_se'], 3)}, *P* = {fmt_p(nonukb['AF_FinnGen']['p_value'])}, "
    f"*R*² = {fmt_num(nonukb['AF_FinnGen']['r2_pct'], 2)}%; **Fig. 2a**)."
)

add_heading(doc, "Common adiposity explains shared AF genetic risk with no detectable depot difference", level=2)
add_main_para(
    f"In confirmatory factor analysis of the six adiposity traits (all five candidate specifications in "
    f"Supplementary Table 10), our prespecified parsimonious one-factor model (M1) showed high comparative fit "
    f"under large-GWAS exact-*χ*² sensitivity (*χ*² = 696.65, df = 9, CFI = "
    f"{fmt_num(cfa['M1_one_factor']['CFI'], 3)}, SRMR = {fmt_num(cfa['M1_one_factor']['SRMR'], 3)}), with "
    f"standardised loadings from 0.65 (WHR) to 0.96 (BF%) (**Fig. 2b**). Alternative two-factor specifications "
    f"M2b and M2c produced improper Heywood solutions (negative residual variances −0.0989 and −0.0982; "
    f"non-invertible information matrices) and M2d hit a zero residual-variance boundary. Only M2a—grouping "
    f"operational central/visceral proxies (BMI, WHR, VAT) versus subcutaneous/peripheral proxies (BF%, ASAT, "
    f"GFAT)—converged without Heywood cases (*χ*² = 617.32, df = 8, CFI = "
    f"{fmt_num(cfa['M2a_central_vs_subcut']['CFI'], 3)}, SRMR = {fmt_num(cfa['M2a_central_vs_subcut']['SRMR'], 3)}, "
    f"ΔAIC = −77.3), but its two latent factors were highly collinear (*r* = {fmt_num(m2a_cor_val, 3)}, "
    f"SE = {fmt_num(m2a_cor_se, 3)})."
)
add_main_para(
    f"Regressing AF on the M1 common adiposity factor yielded standardised effects of *β* = "
    f"{fmt_signed(sp_yuan['M1']['beta_std'], 3)} (SE {fmt_num(sp_yuan['M1']['se_std'], 3)}, *P* = "
    f"{fmt_p(sp_yuan['M1']['p'])}) in discovery AF, explaining {fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% "
    f"of AF SNP heritability (95% CI {fmt_num(h2_rec['M1_R2_ci95'][0]*100, 2)}–{fmt_num(h2_rec['M1_R2_ci95'][1]*100, 2)}%), "
    f"and *β* = {fmt_signed(sp_ukb['M1']['beta_std'], 3)} (SE {fmt_num(sp_ukb['M1']['se_std'], 3)}, *P* = "
    f"{fmt_p(sp_ukb['M1']['p'])}) in UK Biobank replication AF, explaining "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}% (**Table 1**, **Fig. 2a**). Crucially, benchmarking M1 "
    f"against same-input GIANT–UKB BMI alone (*r*_{{g}}² = {fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['bmi_r2_pct'], 2)}% "
    f"in discovery, {fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['bmi_r2_pct'], 2)}% in UK Biobank, and "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_FinnGen']['bmi_r2_pct'], 2)}% in FinnGen R13) using joint LDSC sampling "
    f"covariance showed small, statistically non-significant increments: Δ*R*² = "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['delta_r2_pp'], 2)} percentage points (95% CI "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_Yuan']['delta_wald_ci95_pp'][0], 2)} to "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_Yuan']['delta_wald_ci95_pp'][1], 2)} pp, *P* = "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['delta_p_two_sided'], 3)}) in discovery, "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['delta_r2_pp'], 2)} pp (95% CI "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_UKB']['delta_wald_ci95_pp'][0], 2)} to "
    f"{fmt_signed(M_R01['bmi_vs_m1']['AF_UKB']['delta_wald_ci95_pp'][1], 2)} pp, *P* = "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['delta_p_two_sided'], 3)}) in UK Biobank, and "
    f"+{fmt_num(M_R01['bmi_vs_m1']['AF_FinnGen']['delta_r2_pp'], 2)} pp (*P* = "
    f"{fmt_num(M_R01['bmi_vs_m1']['AF_FinnGen']['delta_p_two_sided'], 3)}) in FinnGen R13. Thus, the six-trait "
    f"factor does not materially exceed BMI alone in aggregate variance explained; its contribution lies in "
    f"testing regional depot partitioning, locus-level subtraction, and cross-cohort stability. In M2a, central/visceral "
    f"and subcutaneous/peripheral point estimates were *β* = {fmt_signed(sp_yuan['M2a']['beta_central_std'], 3)} "
    f"versus {fmt_signed(sp_yuan['M2a']['beta_subcut_std'], 3)} in discovery (Wald difference *P* = "
    f"{fmt_p(pow_yuan['wald_p'])}) and {fmt_signed(sp_ukb['M2a']['beta_central_std'], 3)} versus "
    f"{fmt_signed(sp_ukb['M2a']['beta_subcut_std'], 3)} in UK Biobank (Wald *P* = {fmt_p(pow_ukb['wald_p'])}), "
    f"showing no detectable difference between depots in either non-overlapping cohort. Because high "
    f"collinearity inflated standard errors of the factor difference (SE = {fmt_num(pow_yuan['diff_se_std'], 3)} "
    f"in discovery; {fmt_num(pow_ukb['diff_se_std'], 3)} in UK Biobank), power and two one-sided equivalence "
    f"tests (TOST)^[{cite('lakens2017')}] showed that 80%-power minimum detectable differences were "
    f"{fmt_num(pow_yuan['mdd_80pct_power_std'], 3)} SD in discovery and {fmt_num(pow_ukb['mdd_80pct_power_std'], 3)} "
    f"SD in UK Biobank (minimum supported TOST equivalence margins ±{fmt_num(pow_yuan['tost_min_supported_margin_std'], 3)} "
    f"and ±{fmt_num(pow_ukb['tost_min_supported_margin_std'], 3)} SD), meaning modest depot differences cannot "
    f"be excluded. In FinnGen R13 sensitivity analyses, the central factor exceeded the subcutaneous factor "
    f"(*β* = {fmt_signed(sp_fg['M2a']['beta_central_std'], 3)} vs {fmt_signed(sp_fg['M2a']['beta_subcut_std'], 3)}, "
    f"Wald *P* = {fmt_p(sp_fg['M2a_equality_test']['p_wald_std'])}); this cohort-specific divergence did not "
    f"replicate in UK Biobank."
)
add_main_para(
    f"To separate regional fat distribution from overall body size, we evaluated multivariate Genomic SEM "
    f"using Agrawal et al. BMI- and height-adjusted MRI depots (VATadj, ASATadj, GFATadj)^[{cite('agrawal2022')}]. "
    f"No individual adjusted depot was significantly associated with AF in discovery (*P* ≥ 0.054) or "
    f"UK Biobank (*P* ≥ 0.176). Under a 3-df joint Wald test of *H*_{{0}}: *β*_{{VATadj}} = *β*_{{ASATadj}} = "
    f"*β*_{{GFATadj}} = 0 using the full LDSC sampling covariance matrix, joint variance explained was "
    f"non-significant in both discovery (*R*² = {fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['r2_point_pct'], 2)}%, "
    f"*χ*²_{{3}} = {fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['wald_chi2_df3'], 2)}, *P* = "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['wald_p_df3'], 3)}, test-inversion bounded 95% CI "
    f"0.00–{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['ncx2_bounded_95ci_pct'][1], 2)}%; one-sided 95% upper bound "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['ncx2_onesided_95_upper_pct'], 2)}%) and UK Biobank "
    f"(*R*² = {fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['r2_point_pct'], 2)}%, "
    f"*χ*²_{{3}} = {fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['wald_chi2_df3'], 2)}, *P* = "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['wald_p_df3'], 3)}, bounded 95% CI "
    f"0.00–{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_bounded_95ci_pct'][1], 2)}%; one-sided 95% upper bound "
    f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['ncx2_onesided_95_upper_pct'], 2)}%) "
    f"(**Table 1**, **Fig. 2a**). Exploratory sex-stratified UK Biobank M1 models yielded comparable effects "
    f"in males (*β* = {fmt_signed(sex_diff['male_beta_std'], 3)}, SE {fmt_num(sex_diff['male_se_std'], 3)}) "
    f"and females (*β* = {fmt_signed(sex_diff['female_beta_std'], 3)}, SE {fmt_num(sex_diff['female_se_std'], 3)}; "
    f"Wald sex-difference *P* = {fmt_p(sex_diff['p_std'])}; Supplementary Table 3)."
)

add_heading(doc, "GWAS-by-subtraction isolates residual AF and replicates via UK Biobank internal decomposition", level=2)
add_main_para(
    f"Applying genome-wide GWAS-by-subtraction across 1,127,630 HapMap3 SNPs partitioned discovery AF into "
    f"a common adiposity factor (605 lead loci) and a residual AF component independent of the modelled common "
    f"adiposity factor (266 lead loci; **Fig. 3a**). Direct verification against full GenomicSEM userGWAS() "
    f"across all 427 AF lead SNPs and 723 regional SNPs around *FAM13B* and *HIVEP3* confirmed numerical "
    f"agreement for direct effects (*r* = {fmt_num(v_ug['validation_427_leads']['beta_direct']['pearson_r'], 6)}, "
    f"max |Δ*β*| = {fmt_num(v_ug['validation_427_leads']['beta_direct']['max_abs_diff'], 5)}), standard errors "
    f"(*r* = {fmt_num(v_ug['validation_427_leads']['se_direct']['pearson_r'], 6)}), and *Q*_{{SNP}} heterogeneity "
    f"(*r* = {fmt_num(v_ug['validation_427_leads']['Q_SNP']['pearson_r'], 4)}; Supplementary Table 4). "
    f"LDSC quality control confirmed near-zero genetic correlation between residual AF and common adiposity "
    f"(*r*_{{g}} = {fmt_num(next(x for x in p2['ldsc_qc_rg'] if x['trait1']=='Adiposity_Factor' and x['trait2']=='Intrinsic_AF')['rg'], 4)}). "
    f"Liability-scale SNP heritability of residual AF (*h*² = {fmt_num(h2_rec['h2_Residual_AF_qc'], 4)}, SE "
    f"{fmt_num(h2_rec['h2_Residual_AF_se'], 4)}) retained {fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% "
    f"(SE {fmt_num(h2_rec['ratio_h2_se']*100, 2)}%, 95% CI {fmt_num(h2_rec['ratio_h2_ci95'][0]*100, 2)}–"
    f"{fmt_num(h2_rec['ratio_h2_ci95'][1]*100, 2)}%) of total discovery AF heritability "
    f"(*h*² = {fmt_num(h2_rec['h2_AF_Yuan_ldsc9'], 4)}, SE {fmt_num(h2_rec['h2_AF_Yuan_se'], 4)}), "
    f"reconciling closely with the structural expectation 1 − *R*² = "
    f"{fmt_num(h2_rec['one_minus_M1_R2']*100, 2)}% (difference "
    f"{fmt_signed(h2_rec['diff_ratio_minus_1minusR2_pct'], 2)} percentage points) and remaining invariant "
    f"across AF population prevalence assumptions of 1%, 2%, 3%, and 5% (Supplementary Table 5)."
)
add_main_para(
    f"To benchmark replication of the decomposition against total AF, we repeated the complete genome-wide "
    f"GWAS-by-subtraction internally using UK Biobank EUR AF (non-overlapping AF cohort; 1,114,315 HapMap3 SNPs; "
    f"M1 *R*² = {fmt_num(v_ukb['ukb_m1_model']['r2_pct'], 2)}%). Across all 266 discovery residual AF lead "
    f"loci, UK Biobank internal residual AF effects replicated with "
    f"{v31_rep['residual_266_leads']['residual_AF']['n_same_sign']}/266 "
    f"({fmt_num(v31_rep['residual_266_leads']['residual_AF']['pct_same_sign'], 1)}%) directional concordance "
    f"(binomial *P* = {fmt_p(v31_rep['residual_266_leads']['residual_AF']['binom_p'])}), "
    f"{v31_rep['residual_266_leads']['residual_AF']['n_nominal_same_sign']}/266 "
    f"({fmt_num(v31_rep['residual_266_leads']['residual_AF']['pct_nominal'], 1)}%) at nominal *P* < 0.05, "
    f"{v31_rep['residual_266_leads']['residual_AF']['n_bonf_same_sign']}/266 "
    f"({fmt_num(v31_rep['residual_266_leads']['residual_AF']['pct_bonf'], 1)}%) at Bonferroni "
    f"*P* < 1.9 × 10^(−4), and Pearson *r* = {fmt_num(v31_rep['residual_266_leads']['residual_AF']['pearson_r'], 3)}; "
    f"side-by-side raw AF benchmarking on the same 266 loci yielded virtually identical replication "
    f"({v31_rep['residual_266_leads']['raw_AF']['n_same_sign']}/266 "
    f"[{fmt_num(v31_rep['residual_266_leads']['raw_AF']['pct_same_sign'], 1)}%] directional concordance, "
    f"{fmt_num(v31_rep['residual_266_leads']['raw_AF']['pct_nominal'], 1)}% nominal, "
    f"{fmt_num(v31_rep['residual_266_leads']['raw_AF']['pct_bonf'], 1)}% Bonferroni, "
    f"*r* = {fmt_num(v31_rep['residual_266_leads']['raw_AF']['pearson_r'], 3)}; **Fig. 3b**). Across all 425 "
    f"testable discovery AF lead loci, residual AF replication "
    f"({v31_rep['discovery_425_loci']['residual_AF']['n_same_sign']}/425 "
    f"[{fmt_num(v31_rep['discovery_425_loci']['residual_AF']['pct_same_sign'], 1)}%] concordant, "
    f"{fmt_num(v31_rep['discovery_425_loci']['residual_AF']['pct_nominal'], 1)}% nominal, "
    f"{fmt_num(v31_rep['discovery_425_loci']['residual_AF']['pct_bonf'], 1)}% Bonferroni, "
    f"*r* = {fmt_num(v31_rep['discovery_425_loci']['residual_AF']['pearson_r'], 5)}) closely tracked the raw AF "
    f"benchmark ({v31_rep['discovery_425_loci']['raw_AF']['n_same_sign']}/425 "
    f"[{fmt_num(v31_rep['discovery_425_loci']['raw_AF']['pct_same_sign'], 1)}%] concordant, "
    f"{fmt_num(v31_rep['discovery_425_loci']['raw_AF']['pct_nominal'], 1)}% nominal, "
    f"{fmt_num(v31_rep['discovery_425_loci']['raw_AF']['pct_bonf'], 1)}% Bonferroni, "
    f"*r* = {fmt_num(v31_rep['discovery_425_loci']['raw_AF']['pearson_r'], 5)}), showing that residual "
    f"decomposition preserves cross-cohort replicability without conferring an "
    f"incremental replication advantage over raw AF. Crucially, although the two AF cohorts have 0% sample "
    f"overlap, both decompositions share the same six adiposity GWAS inputs, inducing positive shared-error "
    f"covariance (*γ*_{{D}}*γ*_{{U}}Var(*Â*)) between discovery and UK Biobank residuals; this benchmark "
    f"therefore represents AF-outcome cohort replication conditional on shared adiposity GWAS inputs rather "
    f"than fully independent decomposition replication."
)

add_heading(doc, "Variant-level decomposition, uncertainty quantification, and heterogeneity", level=2)
add_main_para(
    f"Decomposition of all 427 genome-wide significant discovery AF lead loci separated variants across a "
    f"continuous spectrum of adiposity-associated statistical proportions under Bonferroni-adjusted criteria "
    f"(*α* = 0.05 / 427 = 1.17 × 10^(−4); **Fig. 4a**). Thirteen loci met primary adiposity-associated criteria "
    f"(Bonferroni-significant indirect effect and non-Bonferroni direct effect; point estimates 24.1–68.9%): "
    f"3 exceeded 50% (*FTO* "
    f"{fmt_num(v_sen['top13_with_ci'][0]['prop_adip_component']*100, 1)}% [95% bootstrap CI "
    f"{fmt_num(v_sen['top13_with_ci'][0]['prop_ci95_lo_boot']*100, 1)}–{fmt_num(v_sen['top13_with_ci'][0]['prop_ci95_hi_boot']*100, 1)}%], "
    f"*GNPDA2* {fmt_num(v_sen['top13_with_ci'][1]['prop_adip_component']*100, 1)}% [95% CI "
    f"{fmt_num(v_sen['top13_with_ci'][1]['prop_ci95_lo_boot']*100, 1)}–{fmt_num(v_sen['top13_with_ci'][1]['prop_ci95_hi_boot']*100, 1)}%], "
    f"and *TMEM18* {fmt_num(v_sen['top13_with_ci'][2]['prop_adip_component']*100, 1)}% [95% CI "
    f"{fmt_num(v_sen['top13_with_ci'][2]['prop_ci95_lo_boot']*100, 1)}–{fmt_num(v_sen['top13_with_ci'][2]['prop_ci95_hi_boot']*100, 1)}%]) "
    f"and 10 fell between 20% and 50% (*NRXN3*, *CCDC171*, *SNRPC*, *FANCL*, *CCDC146*, *UBE2E3*, *TNRC6A*, "
    f"*ZRANB3*, *BTBD7*, and *ZZEF1*; **Table 2**, **Fig. 4b**). Twenty-six loci showed shared concordant effects "
    f"(both indirect and direct *P* < 1.17 × 10^(−4), same direction), of which {v31_cls['strata_counts']['shared_concordant_ge20']} "
    f"had adiposity-associated proportions ≥20%; 10 loci showed discordant/antagonistic effects; and 378 loci "
    f"did not meet Bonferroni adiposity-associated criteria (direct *P* < 1.17 × 10^(−4) and indirect "
    f"*P* ≥ 1.17 × 10^(−4)), although {v31_cls['strata_counts']['not_meeting_nominal_p_ind_lt005']}/378 had nominal "
    f"indirect *P* < 0.05 and {v31_cls['strata_counts']['not_meeting_bh_fdr_lt005']}/378 reached Benjamini–Hochberg "
    f"FDR < 0.05. Twelve of the 13 primary adiposity-associated loci retained nominal direct AF effects (*P* < 0.05; "
    f"only *GNPDA2* attenuated to *P* = {fmt_p(loci_ci_df.loc[loci_ci_df['SNP']=='rs13130484', 'p_direct'].iloc[0])}). "
    f"Proportion-threshold sensitivity across 10%, 20%, 30%, and 50% yielded 63, 19, 9, and 3 concordant loci at "
    f"BH-FDR < 0.05 (39, 19, 9, and 3 at Bonferroni *P* < 1.17 × 10^(−4); Supplementary Table 6), confirming that "
    f"the 13-locus stratum reflects the joint Bonferroni indirect and non-Bonferroni direct rule rather than a pure 20% cutoff."
)
add_main_para(
    f"In UK Biobank internal decomposition, indirect-effect concordance across the 13 loci (13/13 same direction) "
    f"is structurally expected because discovery and UK Biobank decompositions share the same six adiposity GWAS "
    f"inputs and therefore does not constitute independent replication of indirect effects. Evaluating the "
    f"non-overlapping UK Biobank AF component directly, residual AF signals attenuated to *P* > 0.05 at *FTO* "
    f"(*β*_{{res}} = −0.0036, *P* = 0.269), *GNPDA2* (*β*_{{res}} = −0.0019, *P* = 0.562), and *TMEM18* "
    f"(*β*_{{res}} = +0.0012, *P* = 0.781). Because the ratio *β*_{{indirect}} / *β*_{{total}} becomes unstable "
    f"when the denominator *β*_{{total}} is near zero in the smaller UK Biobank cohort, point ratios exceeded 100% "
    f"at *FTO* (148.0%) and *GNPDA2* (154.2%), reflecting attenuation of residual UK Biobank AF rather than a "
    f"literal proportion above 100% (**Table 2**)."
)
add_main_para(
    f"Using authoritative GenomicSEM userGWAS() estimates, {v31_cls['official_qsnp']['n_gws_all_427_official']}/427 "
    f"AF lead loci (compared with {v31_cls['official_qsnp']['n_gws_all_427_analytic']}/427 under the analytical "
    f"approximation) showed genome-wide significant *Q*_{{SNP}} heterogeneity (*P* < 5 × 10^(−8), df = 5), "
    f"including four of the 13 primary adiposity-associated loci: *FTO* rs1421085 (*P* = 1.12 × 10^(−21)), "
    f"*GNPDA2* rs13130484 (*P* = 1.90 × 10^(−8)), *TMEM18* rs13012571 (*P* = 9.04 × 10^(−36)), and *SNRPC* "
    f"rs9462007 (*P* = 1.64 × 10^(−11); **Fig. 4c**). Trait-by-trait profiles showed that *FTO* acts across all "
    f"six indicators (strongest on ASAT and BMI), whereas *GNPDA2*, *TMEM18*, and *SNRPC* act predominantly on "
    f"BMI, BF%, and subcutaneous depots with weaker or null VAT effects. Four-model sensitivity (primary M1, "
    f"two-factor M2a, five-trait excluding WHR, and BMI-only) yielded stable adiposity-associated proportions "
    f"across specifications: *FTO* 62.4–73.7%, *GNPDA2* 61.5–66.4%, *TMEM18* 58.4–66.7%, and *SNRPC* 33.0–44.8% "
    f"(Supplementary Table 7)."
)

add_heading(doc, "Atrial cis-eQTL colocalisation, cross-cohort FAM13B diagnostics, and unified seven-tissue profiling", level=2)
add_main_para(
    f"To examine how subtracting common adiposity affects atrial regulatory mapping, we benchmarked residual AF "
    f"against raw AF in human LAA cis-eQTL cohorts (≥20 overlapping SNPs)^[{cite('leblanc2024')}]. In European "
    f"CTSN LAA tissue (*n* = 62), the primary 266-lead residual AF screen yielded "
    f"{M['phase2_laa_coloc_strict_ge20snps']['CTSN_EUR_Adiposity_independent_AF_pph4_080_hits']} colocalisations "
    f"({M['phase2_laa_coloc_strict_ge20snps']['CTSN_EUR_Adiposity_independent_AF_unique_genes']} genes; "
    f"PP.H4 ≥ 0.80): {M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_benchmark_counts']['Shared_both_strong']} "
    f"shared with raw AF and {M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_benchmark_counts']['Newly_unmasked_in_Adiposity_independent_AF']} "
    f"shifted above PP.H4 = 0.80 (*FAM13B* and *HIVEP3*). Among the 6 remaining raw-AF colocalised genes, only "
    f"*{M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_attenuated'][0]['gene_name']}* "
    f"genuinely attenuated below 0.80 (PP.H4 "
    f"{fmt_num(M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_attenuated'][0]['raw_max_PPH4'], 4)} to "
    f"{fmt_num(M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_attenuated'][0]['sub_max_PPH4'], 4)}); "
    f"the other {len(M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed'])} "
    f"(" + ", ".join(f"*{g['gene_name']}*" for g in M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed'][:-1]) +
    f", and *{M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed'][-1]['gene_name']}*) "
    f"did not meet the genome-wide significance filter for the primary residual AF screen (minimum residual *P* = "
    f"{fmt_p(min(g['same_window_min_res_p'] for g in M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed']))} to "
    f"{fmt_p(max(g['same_window_min_res_p'] for g in M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed']))}), "
    f"and when recomputed in the identical ±500 kb raw-AF windows, all {len(M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed'])} "
    f"retained strong colocalisation (PP.H4 = "
    f"{fmt_num(min(g['same_window_sub_PPH4'] for g in M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed']), 4)}–"
    f"{fmt_num(max(g['same_window_sub_PPH4'] for g in M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed']), 4)}: "
    + ", ".join(f"*{g['gene_name']}* {fmt_num(g['same_window_sub_PPH4'], 4)}" for g in M['phase2_laa_coloc_strict_ge20snps']['benchmark_raw_vs_subtracted']['ctsn_same_window_recomputed']) +
    f"; Supplementary Data 8). Six residual AF LAA effector genes (*MYOZ1*, *SPON1*, *GNB4*, *SPATS2L*, "
    f"*LINC01629*, and *RP11-7F17.1*) showed cross-ancestry tissue eQTL support in East Asian Harbin LAA tissue "
    f"(*n* = 65; 79–227 SNPs; European AF GWAS colocalised against East Asian LAA eQTLs) with concordant "
    f"expression directions (**Fig. 5b**)."
)
add_main_para(
    f"To evaluate cross-cohort consistency at *FAM13B* (chr5q31) and *HIVEP3* (chr1p34) without SNP-set "
    f"differences, we constructed a single unified SNP set present across discovery raw AF, discovery residual "
    f"AF, UK Biobank raw AF, UK Biobank residual AF, CTSN LAA eQTL, GTEx v8 Heart Atrial Appendage eQTL "
    f"(*n* = 372)^[{cite('gtex2020','kerimov2021')}], and 1000 Genomes European LD (*n* = 104 SNPs at *FAM13B*; "
    f"*n* = 68 SNPs at *HIVEP3*; **Fig. 6**, Supplementary Table 8). At *FAM13B*, discovery subtraction increased "
    f"coloc.abf PP.H4 from 0.1689 to 0.9984 in CTSN (*p*_{{12}} = 10^(−6): 0.0199 to 0.9847; coloc.susie "
    f"0.3266 to 0.9956) and from 0.2801 to 0.9945 in GTEx v8 Heart Atrial Appendage (coloc.susie 0.1333 to "
    f"0.9746; note that on the broader 302-SNP GTEx window, raw AF already reached PP.H4 = 0.9906, so subtraction "
    f"did not discover *FAM13B* de novo). Crucially, this colocalisation shift did not replicate in UK Biobank: "
    f"UKB raw versus residual AF yielded PP.H4 = 0.0539 versus 0.0555 in CTSN (coloc.susie 0.5917 vs 0.5823) and "
    f"0.2836 versus 0.2854 in GTEx (coloc.susie 0.1204 vs 0.1220). Single-SNP association power diagnostics "
    f"showed that UK Biobank was well powered for genome-wide significant single-variant AF detection at this "
    f"locus (*N*_{{eff}} = 131,540; 100.0% single-SNP association power at *P* < 5 × 10^(−8); observed UKB "
    f"residual *Z* = 9.73, *P* = 2.2 × 10^(−22) at eQTL lead rs3756687 and *Z* = 10.84, *P* = 2.3 × 10^(−27) at "
    f"rs6864727), although 100% single-SNP association power does not equate to 100% colocalisation power, "
    f"which additionally depends on eQTL precision and regional LD structure. LD and approximate conditional "
    f"analysis were consistent with multiple correlated regional signals (allelic heterogeneity) across two haplotypes "
    f"(rs6864727 and the CTSN/GTEx eQTL haplotype rs3756687/rs7722600; *r*² = 0.410), consistent with Leblanc et al.'s prior observation that rs3756687/rs7722600 showed stronger AF "
    f"association than rs529526^[{cite('leblanc2024')}]. In discovery, subtraction shifted the lead variant from "
    f"rs6864727 to rs3756687/rs7722600. In approximate two-SNP joint-scale conditional sensitivity diagnostics "
    f"(distinct from formal multi-signal SuSiE fine-mapping), conditioning raw AF on the regional adiposity lead "
    f"rs4835662 yielded PP.H4 = 0.9940 in CTSN and 0.9835 in GTEx, whereas conditioning GWAS on the eQTL lead "
    f"left genome-wide significant secondary AF association in both discovery (*P* = 1.0 × 10^(−17); joint-scale "
    f"conditional PP.H4 = 0.8496 in CTSN and 0.3941 in GTEx) and UK Biobank (*P* = 1.7 × 10^(−9)). No "
    f"colocalisation threshold or qualitative conclusion changed under joint-scale rescaling (Supplementary Table 8). "
    f"In Harbin East Asian LAA eQTLs (cross-ancestry tissue support paired with European AF GWAS, not East Asian "
    f"AF replication), 3/6 raw-AF colocalised genes retained PP.H4 ≥ 0.80 after subtraction, whereas two "
    f"attenuated below 0.80 (*LINC01043*, 0.824 to 0.710; *RPL21P136*, 0.943 to 0.689, sharing lead rs10873298) "
    f"and *TAPBP* crossed the threshold marginally (0.817 to 0.798; Supplementary Data 8). Thus, *FAM13B* "
    f"represents a cohort-sensitive colocalisation shift at an allelically "
    f"heterogeneous locus with prior experimental AF evidence^[{cite('tchou2023')}] that awaits independent "
    f"fine-mapping validation. At *HIVEP3*, discovery CTSN PP.H4 rose from 0.4701 to 0.8709 (0.4028 at "
    f"*p*_{{12}} = 10^(−6)) with zero SuSiE eQTL credible sets, did not replicate in GTEx (PP.H4 = 0.0476), and "
    f"was underpowered for single-SNP association in UK Biobank (0.9% single-SNP power at *P* < 5 × 10^(−8); UKB PP.H4 ≤ 0.0021)."
)
add_main_para(
    f"To test multi-tissue specificity without denominator bias across GWAS streams, we collapsed the 44 matched "
    f"loci into 43 LD-independent loci (*r*² < 0.1, >500 kb; merging rs4578216/*PMVK* and rs34201109/*ASH1L*) "
    f"and evaluated all three GWAS streams on an identical paired denominator of 5,458 (LD-locus × tissue × gene) "
    f"tuples across seven GTEx v8 tissues (≥20 common SNPs, stream-agnostic eQTL *P* < 0.01; **Fig. 5a**, "
    f"Supplementary Table 9). At PP.H4 ≥ 0.80, residual AF colocalised at 14/43 cardiac versus 8/43 "
    f"metabolic/neural LD-independent loci (63.6% cardiac; 24 vs 12 gene-tissue pairs), compared with 12/43 "
    f"versus 8/43 (60.0% cardiac; 20 vs 18 gene-tissue pairs) for common adiposity and 17/43 versus 10/43 (63.0%) "
    f"for raw AF. Locus-clustered resampling (10,000 bootstrap draws and 10,000 paired locus permutations) "
    f"confirmed no statistically significant cardiac enrichment for residual AF over common adiposity "
    f"(locus-level difference-in-differences = +0.047, 95% bootstrap CI −0.163 to +0.256, two-sided permutation "
    f"*P* = 0.823; at PP.H4 ≥ 0.50: difference-in-differences = +0.116, 95% CI −0.047 to +0.279, permutation "
    f"*P* = 0.296). Descriptively, *FAM13B* colocalised in cardiac tissues in discovery but not non-cardiac "
    f"tissues; overall, however, seven-tissue profiling shows no statistically significant cardiac enrichment or "
    f"clear tissue preference alongside broad multi-tissue regulatory sharing. Descriptively, separate-list pathway enrichment (g:Profiler GO:BP; nearest-gene mapping, not a formal between-list difference test) highlighted "
    f"residual AF lead genes (cardiac muscle development, myofibril assembly) from common adiposity lead genes "
    f"(nervous system development, neurogenesis; **Fig. 5d**), and Open Targets v4 tractability queries "
    f"highlighted hypothesis-generating candidates across both axes (*IGF1R*, *PPARG*, *FTO*; **Fig. 5c**)."
)

add_heading(doc, "Discussion", level=1)
add_main_para(
    f"This summary-statistic genomic decomposition provides a quantitative account of how European genetic "
    f"liability to AF partitions relative to adiposity. First, a common adiposity factor explains "
    f"{fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% of discovery AF SNP heritability and "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}% in UK Biobank, consistent with zero-UK Biobank BMI "
    f"sensitivity ({fmt_num(nonukb['AF_UKB']['r2_pct'], 2)}%). In contrast, unadjusted central/visceral and "
    f"subcutaneous/peripheral factors were tightly correlated (*r* = {fmt_num(m2a_cor_val, 3)}) and showed no "
    f"detectable difference in discovery or UK Biobank, although equivalence testing showed that our 80%-power "
    f"minimum detectable difference was {fmt_num(pow_yuan['mdd_80pct_power_std'], 3)} SD in discovery "
    f"({fmt_num(pow_ukb['mdd_80pct_power_std'], 3)} SD in UK Biobank), meaning modest depot-specific effects "
    f"cannot be excluded. BMI- and height-adjusted MRI depots jointly explained only "
    f"{fmt_num(ADJ_R01['r2_point_pct'], 2)}% (3-df Wald *P* = {fmt_num(ADJ_R01['wald_p_df3'], 3)}; bounded 95% CI "
    f"{fmt_num(ADJ_R01['ncx2_bounded_95ci_pct'][0], 2)}–{fmt_num(ADJ_R01['ncx2_bounded_95ci_pct'][1], 2)}%) of AF heritability, while epicardial adipose tissue (EAT)—which "
    f"cannot be resolved from abdominal MRI—remains an important unmeasured local depot^[{cite('wong2017_eat')}]. "
    f"The modest FinnGen R13 central-versus-subcutaneous difference (*P* = 0.014) should be viewed cautiously "
    f"because FinnGen R12 contributed to discovery AF and cohort-specific ascertainment or collider effects "
    f"cannot be excluded."
)
add_main_para(
    f"Second, the remaining {fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% of AF SNP heritability "
    f"represents genetic variance not explained by the modelled common adiposity factor. This residual quantity "
    f"should not be equated with atrial-intrinsic biology alone, as it also encompasses unmodelled metabolic, "
    f"haemodynamic, inflammatory, and structural pathways. At the variant level, 13 of 427 AF lead loci met "
    f"Bonferroni adiposity-associated criteria (*FTO*, *GNPDA2*, and *TMEM18* exceeding 50%), while 111 of the "
    f"378 loci not meeting Bonferroni criteria still showed nominal indirect effects (*P* < 0.05; 75 at "
    f"BH-FDR < 0.05), underscoring a continuous rather than binary architecture. Four of the 13 primary loci "
    f"(*FTO*, *GNPDA2*, *TMEM18*, and *SNRPC*) displayed official *Q*_{{SNP}} heterogeneity, confirming that "
    f"their adiposity effects are trait-specific yet their AF proportions remain stable across four model "
    f"specifications."
)
add_main_para(
    f"Third, our unified-SNP-set cross-cohort colocalisation analysis tempers over-interpretation of genetic "
    f"subtraction for eQTL unmasking. Although *FAM13B* is an established experimental AF effector gene—"
    f"*FAM13B* siRNA knockdown altered late sodium current and calcium transients in human stem-cell-derived "
    f"cardiomyocytes, and *Fam13b* knockout mice exhibited prolonged P-wave and QT intervals with increased "
    f"susceptibility to pacing-induced arrhythmias^[{cite('tchou2023')}]—and although prior multi-omic "
    f"obesity–AF analyses^[{cite('wu2026')}] and atrial eQTL studies^[{cite('leblanc2024')}] had already "
    f"prioritised cardiac loci (Supplementary Table 11), "
    f"the sharp discovery colocalisation jump (0.1689 to 0.9984 in CTSN) did not replicate in UK Biobank "
    f"internal decomposition (0.0539 to 0.0555; well powered for single-SNP AF association, although single-SNP "
    f"association power does not equal colocalisation power) and was consistent with a small lead-SNP shift "
    f"between two correlated haplotypes (*r*² = 0.410) in a region containing multiple signals. Together with the "
    f"non-significant unified seven-tissue cardiac enrichment contrast (locus-clustered permutation *P* = 0.823) "
    f"and the non-replicated *HIVEP3* signal, these results show that *FAM13B* should be viewed as a "
    f"cohort-sensitive colocalisation change awaiting independent fine-mapping validation rather than a "
    f"subtraction-discovered cardiac-specific mechanism. Open Targets annotations (*IGF1R*, *PPARG*, *FTO*) "
    f"likewise serve strictly for hypothesis generation^[{cite('buniello2025','lotta2017_pparg','igf1_af')}]."
)
add_main_para(
    f"Several limitations warrant emphasis. First, all analyses are secondary reanalyses of publicly available "
    f"summary-level GWAS and eQTL statistics without individual-level clinical data or new experimental "
    f"validation, and primary AF GWAS cohorts are restricted to European ancestry (the East Asian Harbin LAA "
    f"cohort provides cross-ancestry tissue eQTL support rather than independent East Asian AF GWAS validation). "
    f"Second, discovery and UK Biobank internal decompositions share the same six "
    f"adiposity GWAS inputs, so indirect-effect concordance is partly structural rather than independent. "
    f"Third, the cross-cohort discrepancy at *FAM13B* demonstrates that single-causal colocalisation can be "
    f"highly sensitive to small Z-score differences in allelically heterogeneous regions. Fourth, LDSC "
    f"intercepts and zero-UK Biobank BMI sensitivity mitigate but cannot completely eliminate subtle bias from "
    f"sample overlap or unmeasured confounders. Within these bounds, quantifying the ~7% common-adiposity "
    f"share of AF heritability and mapping variant-level heterogeneity across 427 loci provides a transparent "
    f"statistical foundation for future multi-ancestry and mechanistic AF studies."
)

t1_rows = [
    ["M1: Discovery AF", "Common adiposity", f"{fmt_signed(sp_yuan['M1']['beta_std'], 3)} ({fmt_num(sp_yuan['M1']['se_std'], 3)})", fmt_p(sp_yuan['M1']['p']), f"{fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}%", "95% CI 5.40–8.35%"],
    ["M1: UKB EUR AF", "Common adiposity", f"{fmt_signed(sp_ukb['M1']['beta_std'], 3)} ({fmt_num(sp_ukb['M1']['se_std'], 3)})", fmt_p(sp_ukb['M1']['p']), f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}%", "Non-overlapping AF"],
    ["M1: FinnGen R13 (sens.)", "Common adiposity", f"{fmt_signed(sp_fg['M1']['beta_std'], 3)} ({fmt_num(sp_fg['M1']['se_std'], 3)})", fmt_p(sp_fg['M1']['p']), f"{fmt_num(sp_fg['M1']['pct_h2_explained'], 2)}%", "Non-independent sens."],
    ["Same-input GIANT–UKB BMI", "Discovery / UKB AF", f"{fmt_signed(M_R01['bmi_vs_m1']['AF_Yuan']['bmi_rg'], 3)} / {fmt_signed(M_R01['bmi_vs_m1']['AF_UKB']['bmi_rg'], 3)}", "< 1 × 10^(−16) / < 1 × 10^(−16)", f"{fmt_num(M_R01['bmi_vs_m1']['AF_Yuan']['bmi_r2_pct'], 2)}% / {fmt_num(M_R01['bmi_vs_m1']['AF_UKB']['bmi_r2_pct'], 2)}%", f"M1 ΔR² +0.62/+0.99 pp (P ≥ 0.114)"],
    ["Locke 2015 BMI (0% UKB)", "Discovery / UKB AF", f"{fmt_signed(nonukb['AF_Yuan']['beta_std'], 3)} / {fmt_signed(nonukb['AF_UKB']['beta_std'], 3)}", f"{fmt_p(nonukb['AF_Yuan']['p_value'])} / {fmt_p(nonukb['AF_UKB']['p_value'])}", f"{fmt_num(nonukb['AF_Yuan']['r2_pct'], 2)}% / {fmt_num(nonukb['AF_UKB']['r2_pct'], 2)}%", "Intercept ≤ 0.019"],
    ["M2a: Discovery AF", "Central / Subcutaneous", f"{fmt_signed(sp_yuan['M2a']['beta_central_std'], 3)} / {fmt_signed(sp_yuan['M2a']['beta_subcut_std'], 3)}", f"{fmt_p(sp_yuan['M2a']['p_central'])} / {fmt_p(sp_yuan['M2a']['p_subcut'])}", f"{fmt_num(sp_yuan['M2a']['pct_h2_explained'], 2)}%", f"Wald P = {fmt_p(pow_yuan['wald_p'])}; MDD 0.504"],
    ["M2a: UKB EUR AF", "Central / Subcutaneous", f"{fmt_signed(sp_ukb['M2a']['beta_central_std'], 3)} / {fmt_signed(sp_ukb['M2a']['beta_subcut_std'], 3)}", f"{fmt_p(sp_ukb['M2a']['p_central'])} / {fmt_p(sp_ukb['M2a']['p_subcut'])}", f"{fmt_num(sp_ukb['M2a']['pct_h2_explained'], 2)}%", f"Wald P = {fmt_p(pow_ukb['wald_p'])}; MDD 0.666"],
    ["M2a: FinnGen R13 (sens.)", "Central / Subcutaneous", f"{fmt_signed(sp_fg['M2a']['beta_central_std'], 3)} / {fmt_signed(sp_fg['M2a']['beta_subcut_std'], 3)}", f"{fmt_p(sp_fg['M2a']['p_central'])} / {fmt_p(sp_fg['M2a']['p_subcut'])}", f"{fmt_num(sp_fg['M2a']['pct_h2_explained'], 2)}%", f"Wald P = {fmt_p(sp_fg['M2a_equality_test']['p_wald_std'])}"],
    ["BMI+height-adj. MRI: Disc.", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_yuan['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['GFATadj']['beta_std'], 3)}", "0.054 / 0.738 / 0.933", f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_Yuan']['r2_point_pct'], 2)}%", f"3-df Wald P = 0.129; 95% CI 0.00–1.55%"],
    ["BMI+height-adj. MRI: UKB", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_ukb['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['GFATadj']['beta_std'], 3)}", "0.381 / 0.176 / 0.179", f"{fmt_num(M_R01['adjbmi_joint_wald']['AF_UKB']['r2_point_pct'], 2)}%", f"3-df Wald P = 0.132; 95% CI 0.00–2.45%"],
]
add_sci_three_line_table(
    doc,
    "Table 1 | Genomic SEM structural regression of atrial fibrillation on common adiposity, unadjusted depots, zero-UK Biobank BMI, and BMI-and-height-adjusted MRI fat depots.",
    ["Model and AF cohort", "Exposure factor(s)", "Standardised *β* (SE)", "*P* value", "AF *h*² explained", "Key diagnostic"],
    t1_rows,
    footnote="Discovery AF = Yuan et al. (2025) European AF excluding UK Biobank (GCST90624413); UKB EUR AF = UK Biobank European AF (GCST90624414; non-overlapping AF cohorts); FinnGen R13 = non-independent sensitivity cohort. MDD = 80%-power minimum detectable difference (SD) for central versus subcutaneous factor equality. All tests are two-sided.",
    col_widths=[1.45, 1.25, 1.30, 1.00, 0.75, 1.15], font_size=7.8, keep_table_together=True
)

t2_rows = []
ukb_by_snp = {r["SNP"]: r for r in ukb_13["all_13_loci"]}
loci_by_snp = loci_ci_df.set_index("SNP").to_dict(orient="index")
for r in v_sen["top13_with_ci"]:
    snp = r["SNP"]
    u = ukb_by_snp[snp]
    l = loci_by_snp[snp]
    q_flag = "†" if float(l["Q_SNP_P"]) < 5e-8 else ""
    ukb_prop = f"{fmt_num(u['prop_adip_UKB']*100, 1)}%"
    if u["prop_adip_UKB"] > 1.0:
        ukb_prop += "‡"
    t2_rows.append([
        f"*{r['nearest_gene']}*{q_flag} ({snp})",
        fmt_signed(l["beta_total"], 4),
        fmt_signed(l["beta_direct"], 4),
        fmt_p(l["p_direct"]),
        f"{fmt_num(r['prop_adip_component']*100, 1)}% ({fmt_num(r['prop_ci95_lo_boot']*100, 1)}–{fmt_num(r['prop_ci95_hi_boot']*100, 1)}%)",
        f"{fmt_signed(u['beta_res_UKB'], 4)} ({fmt_p(u['p_res_UKB'])})",
        ukb_prop,
    ])
add_sci_three_line_table(
    doc,
    "Table 2 | Variant-level decomposition of the 13 atrial fibrillation lead loci meeting Bonferroni adiposity-associated criteria, 95% bootstrap confidence intervals, and UK Biobank internal decomposition.",
    ["Locus (lead SNP)", "Discovery *β*_{total}", "Discovery *β*_{direct}", "Direct *P*", "Adiposity prop. (95% CI)", "UKB *β*_{res} (*P*)", "UKB prop."],
    t2_rows,
    footnote="All effects are oriented to the harmonised effect allele (A1); adiposity-associated proportions and *P* values are invariant to allele orientation. †Authoritative GenomicSEM userGWAS() *Q*_{SNP} heterogeneity across the six adiposity traits (*P* < 5 × 10^(−8), df = 5; 4/13 loci: *FTO*, *GNPDA2*, *TMEM18*, *SNRPC*). ‡Ratios >100% in UK Biobank arise when the denominator *β*_{total,UKB} is close to zero and indicate attenuation of the residual UK Biobank AF effect rather than a literal proportion >100%. Because discovery and UK Biobank decompositions share the same six adiposity GWAS inputs, indirect-effect directional concordance (13/13) is structurally expected and is not treated as independent replication.",
    col_widths=[1.35, 0.78, 0.78, 0.78, 1.35, 1.12, 0.74], font_size=7.6, keep_table_together=True
)

add_heading(doc, "Methods", level=1)
add_heading(doc, "GWAS summary statistics and allele harmonisation", level=2)
add_rich_para(
    doc,
    f"We assembled nine European-ancestry GWAS summary statistics datasets: GIANT–UK Biobank BMI (*N* = 806,834) "
    f"(GCST009004) and unadjusted WHR (*N* = 697,734; GCST008996)^[{cite('pulit2019')}], UK Biobank bioimpedance BF% "
    f"(*N* = 354,628; Neale Lab UKB Round 2 phenotype 23099_irnt)^[{cite('bycroft2018')}], UK Biobank abdominal MRI VAT, ASAT, and GFAT (*N* ≤ 38,965) "
    f"(*N* = 38,965)^[{cite('agrawal2022')}], Yuan et al. European discovery AF excluding UK Biobank "
    f"(GCST90624413; 192,851 cases / 1,239,541 controls)^[{cite('yuan2025')}], UK Biobank EUR replication AF "
    f"(GCST90624414; 36,075 cases / 371,874 controls; non-overlapping with discovery AF)^[{cite('yuan2025')}], "
    f"and FinnGen Release 13 AF (I9_AF; 67,783 cases / 241,269 controls; non-independent sensitivity cohort)^[{cite('kurki2023')}]. "
    f"Sensitivity analyses additionally incorporated Locke et al. GIANT-only BMI (*N*_{{max}} = 339,224; zero UK "
    f"Biobank participants)^[{cite('locke2015')}], Agrawal et al. BMI- and height-adjusted MRI depots "
    f"(VATadj, ASATadj, GFATadj)^[{cite('agrawal2022')}], and sex-stratified UK Biobank traits. All datasets "
    f"were harmonised to 1,127,630 autosomal GRCh38 HapMap3 SNPs (MAF ≥ 0.01), with allele polarity audited "
    f"against sentinel variants (*PITX2*, *ZFHX3*, *FTO*, *MC4R*, *PPARG*)."
)

add_heading(doc, "Multivariate LDSC, Genomic SEM, and equivalence testing", level=2)
add_rich_para(
    doc,
    f"Multivariate LDSC^[{cite('buliksullivan2015_h2','buliksullivan2015_rg')}] was performed in Genomic SEM "
    f"(v0.0.5)^[{cite('grotzinger2019')}] using 1000 Genomes Phase 3 European LD scores, with AF heritability "
    f"converted to the liability scale (primary population prevalence *K* = 2%; sensitivity checks at 1%, 3%, "
    f"and 5%). Full 9 × 9 cross-trait LDSC intercepts were extracted to quantify sample overlap and incorporated "
    f"into the sampling covariance matrix *V*. Confirmatory factor models compared one-factor common adiposity "
    f"(M1) against two-factor central/visceral versus subcutaneous/peripheral adiposity (M2a). Structural "
    f"regressions estimated standardised path coefficients and AF heritability explained (*R*²). Equality of "
    f"central versus subcutaneous paths was tested by two-sided Wald tests, supplemented by 80%-power minimum "
    f"detectable difference (MDD = 2.8016 × SE) and two one-sided equivalence tests (TOST)^[{cite('lakens2017')}]. "
    f"Because naive DWLS nested Δ*χ*² was negative in UK Biobank M2a (756.474 unconstrained vs 751.519 "
    f"constrained, Δ*χ*² = −4.955), depot equality inference relied exclusively on Wald and TOST tests. "
    f"For BMI- and height-adjusted MRI depots, because naive MVN percentile intervals for positive quadratic "
    f"forms mechanically exclude zero under the null, joint significance was tested via a 3-df Wald test "
    f"(*χ*²_{{3}} = *b*′Σ_{{b}}^(−1)*b*) using the full LDSC sampling covariance matrix *V*, paired with "
    f"non-central *χ*² test-inversion bounded 95% confidence intervals including zero. Same-input BMI-only "
    f"versus M1 Δ*R*² uncertainty was estimated via 20,000 joint MVN draws from (*S*, *V*). Software versions: "
    f"R {R_VER} (GenomicSEM {GSEM_VER}, coloc {COLOC_VER}, susieR {SUSIE_VER}, data.table {DT_VER}, "
    f"ggplot2 {GG_VER}, patchwork {PW_VER}, jsonlite {JL_VER}), PLINK {PLINK_VER}, and Python {PY_VER} "
    f"(numpy {NP_VER}, scipy {SP_VER}, pandas {PD_VER}, matplotlib {MPL_VER})."
)

add_heading(doc, "GWAS-by-subtraction, UK Biobank internal decomposition, and variant-level uncertainty", level=2)
add_rich_para(
    doc,
    f"All analyses were conducted exclusively on publicly available summary-level GWAS and eQTL statistics. "
    f"Genome-wide GWAS-by-subtraction^[{cite('demange2021')}] decomposed each HapMap3 variant's discovery AF "
    f"effect into a common-adiposity-associated indirect component (*β*_{{indirect}} = *γ* × *β*_{{adip}}) and "
    f"a residual AF direct component (*β*_{{direct}} = *β*_{{total}} − *β*_{{indirect}}) not explained by the "
    f"modelled common adiposity factor. Analytical SNP-level estimates were verified against full GenomicSEM "
    f"userGWAS() across all 427 discovery AF lead SNPs and 723 regional SNPs around *FAM13B* and *HIVEP3*; "
    f"official GenomicSEM userGWAS() *Q*_{{SNP}} statistics (df = 5) were used as authoritative throughout "
    f"(33/427 genome-wide significant at *P* < 5 × 10^(−8), including 4/13 primary adiposity-associated loci). "
    f"Independent lead loci were clumped in PLINK 1.9 (*r*² < 0.1, 500 kb)^[{cite('chang2015')}]. Loci were "
    f"stratified strictly by Bonferroni-adjusted criteria (*α* = 0.05 / 427 = 1.17 × 10^(−4)): adiposity-associated "
    f"(*P*_{{indirect}} < *α* and *P*_{{direct}} ≥ *α*, *n* = 13), shared concordant (*P*_{{indirect}} < *α*, "
    f"*P*_{{direct}} < *α*, same sign, *n* = 26), discordant/antagonistic (*P*_{{indirect}} < *α*, "
    f"*P*_{{direct}} < *α*, opposite sign, *n* = 10), and not meeting Bonferroni adiposity-associated criteria "
    f"(*P*_{{direct}} < *α* and *P*_{{indirect}} ≥ *α*, *n* = 378). To benchmark replication, the identical "
    f"M1 GWAS-by-subtraction pipeline was executed internally on UK Biobank EUR AF (1,114,315 SNPs; *N*_{{eff}} = "
    f"131,540) and compared side-by-side against raw AF replication across all 425 testable discovery AF loci "
    f"and 266 residual AF leads. Standardised liability *β*/SE used fixed effective sample sizes (discovery *N*_{{eff}} = 667,544.60; "
    f"UKB median *N*_{{eff}} = 131,540) and harmonised MAF. For all 427 AF lead loci, 95% confidence intervals "
    f"for *β*_{{indirect}} / *β*_{{total}} are conditional approximations (fixing factor loadings and discovery "
    f"GWAS selection) computed via delta-method and parametric bootstrap resampling (10,000 draws), "
    f"accompanied by proportion-threshold sensitivity (10%, 20%, 30%, 50%) and four-model sensitivity (M1, M2a, "
    f"five-trait excluding WHR, and BMI-only) for all four official *Q*_{{SNP}}-heterogeneous loci (*FTO*, "
    f"*GNPDA2*, *TMEM18*, and *SNRPC*)."
)

add_heading(doc, "LAA cis-eQTL colocalisation, unified-SNP-set conditional diagnostics, and seven-tissue profiling", level=2)
add_rich_para(
    doc,
    f"Bayesian colocalisation (coloc.abf, default priors *p*_{{1}} = 10^(−4), *p*_{{2}} = 10^(−4), "
    f"*p*_{{12}} = 10^(−5))^[{cite('giambartolomei2014')}] was performed between raw AF, residual AF, and "
    f"common adiposity against European CTSN (*n* = 62) and East Asian Harbin (*n* = 65) human LAA cis-eQTL "
    f"cohorts^[{cite('leblanc2024')}] (±500 kb windows, ≥20 overlapping SNPs; East Asian Harbin LAA provides "
    f"cross-ancestry tissue eQTL support for European AF GWAS rather than independent East Asian AF validation). "
    f"For raw-AF colocalised genes (PP.H4 ≥ 0.80) not evaluated in the primary 266-lead residual AF genome-wide "
    f"significant screen, residual AF colocalisation was explicitly recomputed in the identical ±500 kb raw-AF "
    f"windows. For *FAM13B* and *HIVEP3*, we constructed a single unified SNP set present in all six datasets "
    f"(discovery raw/residual AF, UK Biobank raw/residual AF, CTSN LAA, GTEx v8 Heart Atrial Appendage "
    f"*n* = 372^[{cite('gtex2020','kerimov2021')}]) and 1000 Genomes European LD (*n* = 104 and 68 SNPs), and ran "
    f"coloc.abf (*p*_{{1}} = 10^(−4), *p*_{{2}} = 10^(−4), *p*_{{12}} = 10^(−5) and 10^(−6)), "
    f"SuSiE^[{cite('wang2020')}]/coloc.susie^[{cite('wallace2021')}], approximate single-SNP conditional "
    f"colocalisation (coloc.abf with priors *p*_{{1}} = 10^(−4), *p*_{{2}} = 10^(−4), *p*_{{12}} = 10^(−5), "
    f"noting that conditioned *β* and SE estimates were rescaled to the approximate two-SNP joint conditional "
    f"scale (*β*_{{joint}} = *β** / (1 − *r*²), SE_{{joint}} = SE / √(1 − *r*²)) after summary-level "
    f"conditioning using 1000 Genomes European LD, rather than retained on the residual score scale or treated "
    f"as individual-level joint-regression effects)^[{cite('giambartolomei2014','wallace2021')}], and UK Biobank single-SNP "
    f"association power diagnostics (explicitly distinguished from colocalisation power). For "
    f"cross-tissue profiling, the 44 matched loci were collapsed to 43 LD-independent loci (*r*² < 0.1, >500 kb) "
    f"and evaluated across seven GTEx v8 tissues on an identical paired denominator (5,458 LD-locus × tissue × "
    f"gene tuples with ≥20 common SNPs across all three GWAS streams and stream-agnostic eQTL *P* < 0.01). "
    f"Cardiac versus metabolic/neural domain contrasts were tested via locus-clustered bootstrap (10,000 resamples) "
    f"and paired locus-level permutation (10,000 permutations) at PP.H4 ≥ 0.80 and ≥ 0.50. Functional enrichment "
    f"used g:Profiler (GO:BP, Benjamini–Hochberg FDR < 0.05)^[{cite('kolberg2023')}], and hypothesis-generating "
    f"tractability annotations were queried via Open Targets Platform v4^[{cite('buniello2025')}]."
)

add_heading(doc, "Ethics, reporting, and use of artificial intelligence", level=2)
add_rich_para(
    doc,
    "All analyses relied exclusively on publicly available, de-identified summary-level GWAS and cis-eQTL "
    "statistics from previously published studies with institutional ethics approval and participant informed "
    "consent; no new individual-level data were collected. AI was used for language polishing and code revision."
)

add_heading(doc, "Data availability", level=1)
add_rich_para(
    doc,
    "All summary-level datasets analysed in this study are publicly accessible from their original repositories: "
    "GIANT–UK Biobank BMI (GWAS Catalog GCST009004) and unadjusted WHR (GCST008996; https://zenodo.org/records/1251813), "
    "Locke et al. GIANT BMI (GIANT Consortium), UK Biobank bioimpedance BF% (Neale Lab UKB Round 2 phenotype 23099_irnt) "
    "and sex-stratified I48 AF (Neale Lab UKB Round 2), Agrawal et al. unadjusted and BMI+height-adjusted MRI fat-depot "
    "GWAS (Cardiovascular Disease Knowledge Portal / GWAS Catalog, *N* ≤ 38,965), Yuan et al. European discovery AF "
    "excluding UK Biobank (GCST90624413) and UK Biobank EUR replication AF (GCST90624414), FinnGen Release 13 "
    "(I9_AF, https://www.finngen.fi/en/access_results; accessed December 2026), CTSN and Harbin LAA cis-eQTL summary "
    "statistics (Leblanc et al., 2024), and GTEx v8 tissue cis-eQTLs (EBI eQTL Catalogue, GRCh38). Aggregate summary "
    "tables, LDSC covariance matrices (*S*, *V*, *I*), signed 1000 Genomes European regional LD matrices for *FAM13B* "
    "and *HIVEP3*, exact Figure 3a plotted SNPs (*n* = 153,353), and exact Figure 3b plotted loci (*n* = 266) are "
    "provided in Supplementary Data 1–11, Source Data, and the public code repository. Source data are provided with this paper."
)

add_heading(doc, "Code availability", level=1)
add_rich_para(
    doc,
    "Analysis scripts, figure-generation scripts, LDSC covariance matrices, signed regional LD matrices, and "
    "aggregate summary tables are openly available under an MIT licence at https://github.com/shiyongfeng-R/af-adiposity-gsem "
    "(upstream raw GWAS files are obtained directly from the public repositories listed under Data availability)."
)

add_heading(doc, "References", level=1)
print(f"Total verified references cited: {len(CITED_ORDER)}")
for idx, key in enumerate(CITED_ORDER, start=1):
    add_rich_para(doc, format_nature_ref(idx, REF_BY_KEY[key]), space_after=3, line_spacing=1.25, font_size=9.0)

add_heading(doc, "Acknowledgements", level=1)
add_rich_para(
    doc,
    "We thank the participants and investigators of the GIANT Consortium, UK Biobank, FinnGen, the European "
    "AF GWAS meta-analysis, the CTSN and Harbin LAA eQTL cohorts, GTEx v8, and the EBI eQTL Catalogue for "
    "making summary statistics publicly available. This work was supported by the Science and Technology "
    "Research Project of the Education Department of Jilin Province (Grant No. JJKH20261844KJ, awarded to Meijia Liu)."
)

add_heading(doc, "Author contributions", level=1)
add_rich_para(
    doc,
    "Conceptualization: Y.S. (Yongfeng Shi) and Z.Z.; Methodology: Y.S. (Yongfeng Shi) and Z.Z.; Software: "
    "Z.Z. and Y.S. (Yongfeng Shi); Formal analysis: Z.Z., Y.S. (Yihang Song), and X.Z.; Data curation: Z.Z. "
    "and M.L.; Investigation: Z.Z., Y.S. (Yihang Song), X.Z., and M.L.; Validation: M.L., Y.S. (Yongfeng Shi), "
    "and X.Z.; Visualization: Z.Z. and Y.S. (Yihang Song); Funding acquisition: M.L.; Supervision: Y.S. "
    "(Yongfeng Shi); Writing – original draft: Z.Z.; Writing – review & editing: Y.S. (Yongfeng Shi), M.L., "
    "Y.S. (Yihang Song), X.Z., and Z.Z. All authors read and approved the final manuscript."
)

add_heading(doc, "Competing interests", level=1)
add_rich_para(doc, "The authors declare no competing interests.")

add_heading(doc, "Figure legends", level=1, page_break_before=True)
fig_legends = [
    "**Figure 1 | Nine-trait LDSC genetic architecture across adiposity and atrial fibrillation.** "
    "**a**, Genetic correlation (*r*_{g}) heatmap across six adiposity phenotypes and three European AF GWAS "
    "(non-overlapping discovery AF excluding UK Biobank, UK Biobank EUR replication AF, and FinnGen R13 "
    "sensitivity AF; all pairwise *r*_{g} Bonferroni-significant at *P* < 2.8 × 10^(−5)). **b**, Observed-scale (adiposity) and liability-scale "
    "(AF, 2% prevalence) SNP heritability (*h*² ± 95% CI) and *Z* scores across all nine traits.",
    "**Figure 2 | Genomic SEM decomposition of common adiposity versus regional fat depots.** "
    "**a**, Standardised genetic effects (*β*_{STD} ± 95% CI) on AF across M1 common adiposity, Locke et al. "
    "GIANT-only zero-UK Biobank BMI, M2a unadjusted central/visceral versus subcutaneous/peripheral depots "
    "(showing no detectable difference in discovery or UK Biobank; 80%-power MDD = 0.504 and 0.666 SD), and "
    "Agrawal et al. BMI- and height-adjusted MRI fat depots. **b**, Standardised CFA factor loadings "
    "(*λ*_{STD} ± 95% CI) for M1 and M2a (*r* = 0.925, SE = 0.014).",
    "**Figure 3 | Genome-wide GWAS-by-subtraction and UK Biobank internal decomposition benchmarking.** "
    "**a**, Mirrored Miami plot across 1,127,630 HapMap3 SNPs separating residual AF not explained by modelled "
    "common adiposity (top; 266 lead loci, 92.94% *h*² retained) from the common adiposity factor (bottom; "
    "605 lead loci). **b**, UK Biobank internal residual AF replication of all 266 discovery residual AF lead "
    "loci (*r* = 0.958, 98.5% concordant) benchmarked side-by-side against raw AF replication (266 leads: "
    "*r* = 0.957, 98.9% concordant; all 425 testable discovery AF loci: residual *r* = 0.944 vs raw *r* = 0.945).",
    "**Figure 4 | Variant-level decomposition, uncertainty intervals, and official *Q*_{SNP} heterogeneity.** "
    "**a**, Direct residual AF versus adiposity-associated indirect effects across 427 discovery AF lead loci "
    "(13 meeting Bonferroni adiposity-associated criteria, 26 shared concordant [6 ≥20%], 10 discordant, and "
    "378 not meeting Bonferroni adiposity criteria [111 nominal *P* < 0.05, 75 BH-FDR < 0.05]). **b**, "
    "Adiposity-associated proportions with 95% parametric bootstrap confidence intervals (10,000 draws) across "
    "the 13 primary adiposity-associated loci (†authoritative GenomicSEM userGWAS() *Q*_{SNP} *P* < 5 × 10^(−8); "
    "4/13). **c**, Six-trait adiposity effect profiles (*β* ± 95% CI) and four-model proportion ranges for all "
    "four official *Q*_{SNP}-heterogeneous loci (*FTO*, *GNPDA2*, *SNRPC*, and *TMEM18*).",
    "**Figure 5 | Unified seven-tissue GTEx v8 colocalisation, cross-ancestry LAA eQTL support, tractability, and pathways.** "
    "**a**, Seven-tissue GTEx v8 cis-eQTL colocalisation across 43 LD-independent loci on an identical paired "
    "denominator (5,458 tuples; PP.H4 ≥ 0.80; residual AF vs common adiposity locus-clustered DiD = +0.047, "
    "95% bootstrap CI −0.163 to +0.256, permutation *P* = 0.823). **b**, Cross-ancestry LAA cis-eQTL support "
    "comparing European CTSN (*n* = 62) and East Asian Harbin (*n* = 65) LAA cis-eQTLs against European "
    "residual AF GWAS (6/6 cross-ancestry tissue eQTL-supported genes with concordant expression direction). "
    "**c**, Hypothesis-generating Open Targets v4 target tractability. **d**, g:Profiler "
    "GO:BP pathway enrichment.",
    "**Figure 6 | Unified-SNP-set cross-cohort regional colocalisation at *FAM13B* and *HIVEP3*.** "
    "**a,b**, Six stacked regional −log_{10}(*P*) tracks (Discovery Raw AF, Discovery Residual AF, UK Biobank "
    "Raw AF, UK Biobank Residual AF, CTSN LAA cis-eQTL, and GTEx v8 Heart Atrial Appendage cis-eQTL) on the "
    "identical unified SNP set for **a**, *FAM13B* (chr5q31, *n* = 104 SNPs) and **b**, *HIVEP3* (chr1p34, "
    "*n* = 68 SNPs), coloured by 1000 Genomes European LD *r*² to the discovery residual lead. **c,d**, "
    "Unified-SNP-set coloc.abf PP.H4 (*p*_{12} = 10^(−5)) across all four GWAS streams and both atrial eQTL "
    "cohorts for **c**, *FAM13B* and **d**, *HIVEP3*."
]
for leg in fig_legends:
    add_rich_para(doc, leg, space_after=6, line_spacing=1.35, font_size=9.5)

main_wc = sum(len(p.split()) for p in main_text_paras)
print(f"Main text word count (Intro + Results + Discussion): {main_wc}")

manuscript_path = SUB / "Manuscript_AF_Adiposity_GenomicSEM.docx"
doc.save(manuscript_path)
scrub_ooxml_metadata(manuscript_path, author="Yongfeng Shi", title=TITLE)
ms_pdf = convert_docx_to_pdf_scrubbed(manuscript_path, title=TITLE)
print(f"Saved {manuscript_path.name} and {ms_pdf.name}")

# ===========================================================================
# 2. BUILD SUPPLEMENTARY INFORMATION DOCX + PDF
# ===========================================================================
sdoc = Document()
configure_doc(sdoc, line_numbers=False, page_numbers=True, margins=0.9)
add_rich_para(sdoc, "Supplementary Information", space_after=4, line_spacing=1.2, font_size=14, bold=True)
add_rich_para(sdoc, TITLE, space_after=6, line_spacing=1.25, font_size=11.0, bold=True)
add_rich_para(sdoc, "Zhuo Zhao, MD, PhD; Meijia Liu, MD; Yihang Song, MD; Xin Zheng, MD; Yongfeng Shi, MD, PhD*", space_after=10, line_spacing=1.2, font_size=9.5)

st1_rows = []
for tr in ["BMI", "WHR", "BFpct", "VAT", "ASAT", "GFAT", "AF_Yuan", "AF_UKB", "AF_FinnGen"]:
    st1_rows.append([
        TRAIT_LABEL[tr],
        fmt_int(h2[tr]["n_snps_munged"]),
        f"{fmt_num(h2[tr]['h2'], 3)} ({fmt_num(h2[tr]['h2_se'], 3)})",
        fmt_num(h2[tr]["h2"] / h2[tr]["h2_se"], 1),
        fmt_num(rg[tr]["AF_Yuan"], 3),
        fmt_num(rg[tr]["AF_UKB"], 3),
        fmt_num(rg[tr]["AF_FinnGen"], 3),
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 1 | Nine-trait LDSC SNP heritability and genetic correlations with discovery, UK Biobank replication, and FinnGen R13 AF.",
    ["Trait", "Munged SNPs", "*h*² (SE)", "*h*² *Z*", "*r*_{g} Disc. AF", "*r*_{g} UKB AF", "*r*_{g} FinnGen"],
    st1_rows,
    footnote="AF heritabilities are on the liability scale (2% population prevalence). Discovery AF (GCST90624413) and UKB EUR AF (GCST90624414) are non-overlapping AF cohorts.",
    col_widths=[1.85, 0.85, 0.90, 0.55, 0.85, 0.85, 0.85], font_size=7.8, keep_table_together=True
)

int_traits = int9["traits"]
int_mat = int9["intercept_matrix"]
st2_rows = []
short_lbl = {"BMI":"BMI","WHR":"WHR","BFpct":"BF%","VAT":"VAT","ASAT":"ASAT","GFAT":"GFAT","AF_Yuan":"Disc. AF","AF_UKB":"UKB AF","AF_FinnGen":"FinnGen"}
for i, tr in enumerate(int_traits):
    st2_rows.append([short_lbl[tr]] + [fmt_num(x, 3) for x in int_mat[i]])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 2 | Full 9 × 9 LDSC cross-trait intercept matrix quantifying sample overlap across adiposity and AF GWAS.",
    ["Trait"] + [short_lbl[t] for t in int_traits],
    st2_rows,
    footnote="Diagonal entries represent univariate LDSC intercepts; off-diagonal entries capture bivariate sample overlap and shared confounding incorporated into Genomic SEM sampling covariance matrix *V*.",
    col_widths=[0.78] + [0.66]*9, font_size=7.2, keep_table_together=True
)

st3_rows = [
    ["Male (UK Biobank)", f"{fmt_signed(sex_diff['male_beta_std'], 3)} ({fmt_num(sex_diff['male_se_std'], 3)})", "—"],
    ["Female (UK Biobank)", f"{fmt_signed(sex_diff['female_beta_std'], 3)} ({fmt_num(sex_diff['female_se_std'], 3)})", "—"],
    ["Male − Female difference", f"{fmt_signed(sex_diff['diff_std'], 3)} ({fmt_num(sex_diff['diff_se_std'], 3)})", fmt_p(sex_diff['p_std'])],
]
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 3 | Exploratory sex-stratified UK Biobank M1 common adiposity effect on AF and two-sided Wald sex-difference test.",
    ["Stratum", "Standardised *β* (SE)", "Wald *P*"],
    st3_rows,
    footnote="Sex-stratified analyses use sex-specific GIANT–UKB BMI/WHR, Neale Lab UKB BF% and I48 AF, and Agrawal et al. sex-stratified MRI fat depots.",
    col_widths=[2.2, 2.5, 1.5], font_size=8.2, keep_table_together=True
)

ug_427 = v_ug["validation_427_leads"]
ug_reg = v_ug["validation_fam13b_hivep3"]
st4_rows = [
    ["All 427 AF lead SNPs", "Direct effect (*β*)", fmt_num(ug_427["beta_direct"]["pearson_r"], 6), fmt_p(ug_427["beta_direct"]["median_abs_diff"]), fmt_p(ug_427["beta_direct"]["max_abs_diff"])],
    ["All 427 AF lead SNPs", "Direct SE", fmt_num(ug_427["se_direct"]["pearson_r"], 6), fmt_p(ug_427["se_direct"]["median_abs_diff"]), fmt_p(ug_427["se_direct"]["max_abs_diff"])],
    ["All 427 AF lead SNPs", "*Q*_{SNP} statistic", fmt_num(ug_427["Q_SNP"]["pearson_r"], 4), fmt_num(ug_427["Q_SNP"]["median_abs_diff"], 2), fmt_num(ug_427["Q_SNP"]["max_abs_diff"], 2)],
    ["*FAM13B* + *HIVEP3* (723 SNPs)", "Direct effect (*β*)", fmt_num(ug_reg["beta_direct"]["pearson_r"], 6), fmt_p(ug_reg["beta_direct"]["median_abs_diff"]), fmt_p(ug_reg["beta_direct"]["max_abs_diff"])],
    ["*FAM13B* + *HIVEP3* (723 SNPs)", "*Q*_{SNP} statistic", fmt_num(ug_reg["Q_SNP"]["pearson_r"], 4), fmt_num(ug_reg["Q_SNP"]["median_abs_diff"], 2), fmt_num(ug_reg["Q_SNP"]["max_abs_diff"], 2)],
]
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 4 | Verification of analytical GWAS-by-subtraction estimates against full GenomicSEM userGWAS().",
    ["SNP set", "Quantity", "Pearson *r*", "Median |Δ|", "Max |Δ|"],
    st4_rows,
    footnote="Full-window CTSN LAA colocalisation verification using userGWAS() summary statistics yielded PP.H4 = 0.9984 for *FAM13B* (|Δ| = 0.00004) and 0.8385 for *HIVEP3* (|Δ| = 0.0016; unified 68-SNP window in Supplementary Table 8).",
    col_widths=[1.9, 1.4, 1.0, 1.1, 1.1], font_size=8.0, keep_table_together=True
)

st5_rows = []
for r in v_sen["prevalence_sensitivity"]:
    st5_rows.append([
        f"{fmt_num(r['prevalence_K']*100, 0)}%",
        f"{fmt_num(r['h2_AF_Yuan'], 4)} ({fmt_num(r['h2_AF_Yuan_se'], 4)})",
        fmt_num(r["h2_Residual_AF"], 4),
        f"{fmt_num(r['prop_retained_pct'], 2)}%",
        f"{fmt_num(100 - r['M1_R2_pct'], 2)}%",
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 5 | Liability-scale heritability reconciliation across AF population prevalence assumptions (1%–5%).",
    ["AF prevalence *K*", "Discovery AF *h*² (SE)", "Residual AF *h*²", "Retained *h*² (%)", "Expected 1 − *R*² (%)"],
    st5_rows,
    footnote="The retained heritability fraction (92.94%, SE 2.46%, 95% CI 88.11–97.76%) is invariant to population prevalence *K* and agrees with 1 − *R*² = 93.13%.",
    col_widths=[1.1, 1.5, 1.2, 1.3, 1.4], font_size=8.0, keep_table_together=True
)

st6_rows = []
for _, r in thresh_df.iterrows():
    st6_rows.append([
        f"≥{int(r['prop_threshold_pct'])}%",
        str(int(r["n_nom_indirect_ge_thr"])),
        str(int(r["n_fdr_indirect_ge_thr"])),
        str(int(r["n_bonf_indirect_ge_thr"])),
        str(int(r["n_bonf_indirect_nonbonf_direct_ge_thr"])),
        str(int(r["n_bonf_shared_concordant_ge_thr"])),
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 6 | Threshold sensitivity for concordant adiposity-associated AF lead loci across proportion cutoffs (10%–50%).",
    ["Cutoff", "Nominal *P*<0.05", "BH FDR<0.05", "Bonf. ind.", "Bonf. ind. & non-Bonf. dir.", "Shared concordant"],
    st6_rows,
    footnote="Evaluated across all 427 discovery AF lead loci with concordant indirect effect directions (Bonferroni *α* = 0.05/427 = 1.17 × 10^(−4)). At ≥20%, 19 concordant loci meet Bonferroni indirect significance: 13 in the primary adiposity-associated stratum plus 6 in the shared concordant stratum.",
    col_widths=[0.75, 1.05, 1.00, 0.90, 1.50, 1.25], font_size=7.8, keep_table_together=True
)

st7_rows = []
for _, r in qsnp3_df.iterrows():
    st7_rows.append([
        f"*{r['gene']}* ({r['SNP']})",
        fmt_p(r["Q_SNP_P_official"]),
        f"{fmt_num(r['prop_M1_6trait']*100, 1)}%",
        f"{fmt_num(r['prop_M2a_2factor']*100, 1)}%",
        f"{fmt_num(r['prop_5trait_noWHR']*100, 1)}%",
        f"{fmt_num(r['prop_BMI_only']*100, 1)}%",
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 7 | Four-model sensitivity of adiposity-associated proportions for all four official *Q*_{SNP}-heterogeneous loci.",
    ["Locus (lead SNP)", "Official *Q*_{SNP} *P*", "Primary M1", "Two-factor M2a", "5-trait (no WHR)", "BMI-only"],
    st7_rows,
    footnote="Authoritative GenomicSEM userGWAS() *Q*_{SNP} heterogeneity (*P* < 5 × 10^(−8), df = 5; 4/13 primary adiposity-associated loci, 33/427 genome-wide).",
    col_widths=[1.50, 1.05, 0.95, 1.05, 1.05, 0.85], font_size=7.8, keep_table_together=True
)

st8_rows = []
for _, r in fam_uni_df.iterrows():
    susie_s = fmt_num(r["coloc_susie_max_H4"], 4) if pd.notna(r["coloc_susie_max_H4"]) else "0 CS"
    st8_rows.append([
        f"*{r['gene']}* ({int(r['n_snps_unified'])})",
        r["eqtl_dataset"].replace("_", " "),
        r["gwas_stream"].replace("_", " "),
        fmt_p(r["gwas_min_p"]),
        fmt_num(r["PP_H4_p12_1e5"], 4),
        fmt_num(r["PP_H4_p12_1e6"], 4),
        susie_s,
        fmt_p(r["cond_on_eqtl_gwas_min_p"]),
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 8 | Unified-SNP-set cross-cohort colocalisation, SuSiE fine-mapping, and approximate conditional diagnostics at *FAM13B* (104 SNPs) and *HIVEP3* (68 SNPs).",
    ["Gene (SNPs)", "eQTL", "GWAS stream", "Min GWAS *P*", "PP.H4 (10^(−5))", "PP.H4 (10^(−6))", "coloc.susie", "Cond. min *P*"],
    st8_rows,
    footnote="All 8 GWAS × eQTL combinations per gene were evaluated on the identical unified SNP set present across Discovery Raw/Residual AF, UK Biobank Raw/Residual AF, CTSN LAA, GTEx v8 HAA, and 1000G EUR LD. Cond. min *P* is the minimum GWAS *P* value after approximate summary-level conditioning on the eQTL lead SNP using 1000G EUR LD; conditioned *β* and SE estimates were rescaled to the approximate two-SNP joint conditional scale (*β*_{joint} = *β** / (1 − *r*²), SE_{joint} = SE / √(1 − *r*²)) rather than retained on the residual score scale or treated as individual-level joint-regression effects. Conditional coloc.abf used priors *p*_{1} = 10^(−4), *p*_{2} = 10^(−4), *p*_{12} = 10^(−5); for Discovery Residual AF at *FAM13B*, joint-scale conditional PP.H4 = 0.8496 (CTSN) and 0.3941 (GTEx HAA). Supplementary Data 12 compares the residual-score-scale and joint-scale conditional PP.H4 values.",
    col_widths=[0.95, 0.72, 1.05, 0.75, 0.78, 0.78, 0.72, 0.75], font_size=7.0
)

st9_rows = []
for r in v31_ts["per_tissue_unified"]:
    t_lbl = TISSUE_LABEL.get(r["tissue"], r["tissue"])
    n_p = int(r["n_pairs_tested"])
    st9_rows.append([
        t_lbl,
        str(int(r["tissue_n"])),
        str(n_p),
        f"{int(r['raw_hits_080'])} ({fmt_num(100*r['raw_hits_080']/n_p, 2)}%)",
        f"{int(r['res_hits_080'])} ({fmt_num(100*r['res_hits_080']/n_p, 2)}%)",
        f"{int(r['adip_hits_080'])} ({fmt_num(100*r['adip_hits_080']/n_p, 2)}%)",
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 9 | Unified paired-denominator seven-tissue GTEx v8 colocalisation across 43 LD-independent loci (5,458 tuples).",
    ["GTEx v8 tissue", "*n*", "Paired tuples", "Raw AF ≥0.80", "Residual AF ≥0.80", "Adiposity ≥0.80"],
    st9_rows,
    footnote="All three GWAS streams were evaluated on the exact same (LD-locus × tissue × gene) tuples (≥20 common SNPs, stream-agnostic eQTL *P* < 0.01). Residual AF vs common adiposity cardiac-versus-metabolic/neural contrast (10,000 locus-clustered bootstrap resamples & paired locus permutations): PP.H4 ≥ 0.80 DiD = +0.047 (95% CI −0.163 to +0.256, two-sided permutation *P* = 0.823); PP.H4 ≥ 0.50 DiD = +0.116 (95% CI −0.047 to +0.279, permutation *P* = 0.296).",
    col_widths=[1.85, 0.45, 0.85, 1.10, 1.15, 1.10], font_size=7.4, keep_table_together=True
)


# Supplementary Table 10: Complete 5-model CFA comparison
cfa_df = pd.read_csv(RES / "phase1_cfa_model_comparison.csv")
st10_rows = []
for _, cr in cfa_df.iterrows():
    st10_rows.append([
        str(cr["model"]).replace("_", " "),
        fmt_num(cr["chisq"], 2),
        str(int(cr["df"])),
        fmt_p(cr["p_chisq"]),
        fmt_num(cr["AIC"], 2),
        fmt_num(cr["CFI"], 3),
        fmt_num(cr["SRMR"], 4),
        "Yes" if bool(cr["heywood"]) else "No",
        fmt_num(cr["min_resid_var"], 4),
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 10 | Complete confirmatory factor analysis comparison across all five candidate adiposity specifications.",
    ["Model", "χ²", "df", "P", "AIC", "CFI", "SRMR", "Heywood", "Min resid. var."],
    st10_rows,
    footnote="M1 was prespecified as the parsimonious common-adiposity benchmark. M2b and M2c yielded improper Heywood solutions (negative residual variances and non-invertible information matrices); M2d hit a zero residual-variance boundary. M2a factor labels represent operational proxies rather than direct anatomical compartments.",
    col_widths=[1.45, 0.65, 0.35, 0.85, 0.65, 0.55, 0.60, 0.60, 0.80], font_size=7.6, page_break_before=True
)

# Supplementary Table 11: Nearest prior studies comparison
st11_rows = [
    ["Chatterjee et al. (2017); Larsson et al. (2020)", "GIANT/UKB BMI & AF MR", "Established causal-consistent BMI–AF association", "Quantifies multi-trait SNP-h² share vs same-input BMI (+0.62/+0.99 pp, P ≥ 0.114)"],
    ["Agrawal et al. (2022)", "UKB MRI VAT/ASAT/GFAT (N ≤ 38,965)", "Established genetic distinction among unadjusted & adjusted MRI fat depots", "Tests adjusted-MRI joint AF h² via 3-df Wald test (0.48%/0.76%, P ≥ 0.129; null)"],
    ["Tchou et al. (2023)", "Human iPSC-CM FAM13B knockdown & Fam13b KO mice", "Knockdown altered late Na+ current/Ca2+ transients; KO mice had P/QT prolongation & pacing arrhythmias", "Tests whether shared-adiposity subtraction unmasks FAM13B eQTL colocalisation across cohorts (fails in UKB)"],
    ["Leblanc et al. (2024)", "CTSN (n=62) & Harbin (n=65) LAA eQTLs", "Prioritised atrial AF effector genes; noted rs3756687/rs7722600 > rs529526", "Quantifies cross-cohort colocalisation instability and Harbin attenuation (2/6 below 0.80) post-subtraction"],
    ["Yuan et al. (2025)", "Multi-ancestry AF GWAS (GCST90624413/4414)", "Identified 525 AF loci & cardiac/muscle pathways", "Uses non-overlapping EUR excl. UKB & UKB cohorts for Genomic SEM decomposition & replication audit"],
    ["Wu et al. (2026, PMID 42304163)", "Obesity–AF LDSC/HDL/TWAS/SMR/MR", "Reported obesity–AF rg = 0.229 & shared genes (NFATC2IP, NUCKS1, PCCB)", "Focuses on formal variance partitioning, locus-level subtraction benchmark, and negative colocalisation audit"],
]
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 11 | Positioning against nearest published studies on adiposity, atrial fibrillation, and atrial eQTL colocalisation.",
    ["Prior study", "Primary data / design", "Established finding", "Specific incremental contribution or null finding in present study"],
    st11_rows,
    footnote="This study is a summary-level statistical genetic decomposition and robustness audit rather than a new GWAS or causal mediation trial.",
    col_widths=[1.40, 1.35, 1.75, 2.00], font_size=7.6, page_break_before=True
)

supp_path = SUB / "Supplementary_Information.docx"
sdoc.save(supp_path)
scrub_ooxml_metadata(supp_path, author="Yongfeng Shi", title=f"Supplementary Information - {TITLE}")
supp_pdf = convert_docx_to_pdf_scrubbed(supp_path, title=f"Supplementary Information - {TITLE}")
print(f"Saved {supp_path.name} and {supp_pdf.name}")

# ===========================================================================
# 3. BUILD SUPPLEMENTARY DATA XLSX
# ===========================================================================
wb = openpyxl.Workbook()
wb.remove(wb.active)

def add_excel_sheet(wb, name, df):
    ws = wb.create_sheet(title=name[:31])
    thin_b = Side(style="thin", color="000000")
    med_b = Side(style="medium", color="000000")
    headers = list(df.columns)
    ws.append(headers)
    for j in range(1, len(headers) + 1):
        c = ws.cell(row=1, column=j)
        c.font = Font(name="Arial", size=9.5, bold=True)
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        c.border = Border(top=med_b, bottom=thin_b)
    for row in df.itertuples(index=False):
        ws.append([None if (isinstance(v, float) and math.isnan(v)) else v for v in row])
    max_r = ws.max_row
    for i in range(2, max_r + 1):
        for j in range(1, len(headers) + 1):
            c = ws.cell(row=i, column=j)
            c.font = Font(name="Arial", size=9.0)
            if i == max_r:
                c.border = Border(bottom=med_b)
    for j, h in enumerate(headers, start=1):
        ws.column_dimensions[get_column_letter(j)].width = min(38, max(12, len(str(h)) + 4))
    ws.freeze_panes = "A2"

df_int9_clean = int9_df.copy()
df_int9_clean.columns = ["Trait"] + [TRAIT_LABEL.get(c, c) for c in df_int9_clean.columns[1:]]
df_int9_clean["Trait"] = df_int9_clean["Trait"].map(lambda x: TRAIT_LABEL.get(x, x))
add_excel_sheet(wb, "SD1_LDSC_Intercepts_9x9", df_int9_clean)

df_loci_clean = loci_ci_df[[
    "SNP", "CHR", "BP", "A1", "A2", "nearest_gene", "stratum_v31",
    "beta_total", "se_total", "p_total", "beta_direct", "se_direct", "p_direct",
    "beta_indirect", "se_indirect", "p_indirect",
    "prop_adip_component", "prop_ci95_lo_boot", "prop_ci95_hi_boot", "Q_SNP", "Q_SNP_P"
]].copy()
df_loci_clean.columns = [
    "Lead SNP", "Chr", "Position (GRCh38)", "Effect allele", "Other allele", "Nearest gene", "Decomposition stratum",
    "Total AF beta", "Total AF SE", "Total AF P", "Residual AF beta", "Residual AF SE", "Residual AF P",
    "Adiposity-associated beta", "Adiposity-associated SE", "Adiposity-associated P",
    "Adiposity proportion", "Proportion 95% CI lower (bootstrap)", "Proportion 95% CI upper (bootstrap)",
    "Q-SNP statistic", "Q-SNP P"
]
add_excel_sheet(wb, "SD2_427_AF_Loci_CI", df_loci_clean)

df_ukb_clean = ukb_decomp_df[[
    "SNP", "CHR", "BP", "nearest_gene", "stat_stratum",
    "beta_total_disc", "beta_direct_disc", "prop_adip_disc",
    "beta_total_UKB", "p_total_UKB", "beta_res_UKB", "p_res_UKB", "beta_ind_UKB", "p_ind_UKB", "prop_adip_UKB"
]].copy()
df_ukb_clean.columns = [
    "Lead SNP", "Chr", "Position (GRCh38)", "Nearest gene", "Discovery stratum",
    "Discovery total AF beta", "Discovery residual AF beta", "Discovery adiposity proportion",
    "UKB total AF beta", "UKB total AF P", "UKB internal residual AF beta", "UKB internal residual AF P",
    "UKB indirect beta", "UKB indirect P", "UKB adiposity proportion"
]
add_excel_sheet(wb, "SD3_UKB_Internal_Decomp", df_ukb_clean)

df_thresh_clean = thresh_df.copy()
df_thresh_clean.columns = [
    "Proportion threshold (%)", "All concordant loci", "Bonferroni indirect loci",
    "Primary adiposity-associated (Bonf. ind. & non-Bonf. dir.)",
    "Shared concordant (Bonf. ind. & dir.)", "BH FDR < 0.05 indirect loci", "Nominal P < 0.05 indirect loci"
]
add_excel_sheet(wb, "SD4_Threshold_Sensitivity", df_thresh_clean)

df_qsnp_clean = qsnp3_df[[
    "SNP", "gene", "Q_SNP_official", "Q_SNP_P_official",
    "beta_BMI", "p_BMI", "beta_WHR", "p_WHR", "beta_BFpct", "p_BFpct",
    "beta_VAT", "p_VAT", "beta_ASAT", "p_ASAT", "beta_GFAT", "p_GFAT",
    "prop_M1_6trait", "prop_M2a_2factor", "prop_5trait_noWHR", "prop_BMI_only"
]].copy()
df_qsnp_clean.columns = [
    "Lead SNP", "Gene", "Q-SNP statistic", "Q-SNP P",
    "BMI beta", "BMI P", "WHR beta", "WHR P", "Body fat % beta", "Body fat % P",
    "MRI VAT beta", "MRI VAT P", "MRI ASAT beta", "MRI ASAT P", "MRI GFAT beta", "MRI GFAT P",
    "Proportion M1 (6-trait)", "Proportion M2a (2-factor)", "Proportion 5-trait (excl. WHR)", "Proportion BMI-only"
]
add_excel_sheet(wb, "SD5_QSNP_Multimodel", df_qsnp_clean)

df_ug_clean = ug427_df.iloc[:, :10].copy()
df_ug_clean.columns = [
    "SNP", "Chromosome", "Position (GRCh38)", "Effect allele", "Other allele", "MAF",
    "Analytical direct beta", "Analytical direct SE", "Analytical direct Z", "Analytical direct P"
]
add_excel_sheet(wb, "SD6_userGWAS_Validation", df_ug_clean)

df_ct_clean = pd.DataFrame(v31_ts["per_tissue_unified"]).copy()
df_ct_clean["tissue"] = df_ct_clean["tissue"].map(lambda x: TISSUE_LABEL.get(x, x))
df_ct_clean = df_ct_clean[["tissue", "domain", "tissue_n", "n_ld_loci_tested", "n_pairs_tested",
                           "raw_hits_080", "raw_loci_080", "res_hits_080", "res_loci_080",
                           "adip_hits_080", "adip_loci_080", "raw_hits_050", "res_hits_050", "adip_hits_050"]]
df_ct_clean.columns = [
    "GTEx v8 tissue", "Tissue domain", "Tissue sample size", "LD-independent loci tested", "Unified paired tuples",
    "Raw AF hits (PP.H4 >= 0.80)", "Raw AF LD-loci (>= 0.80)",
    "Residual AF hits (PP.H4 >= 0.80)", "Residual AF LD-loci (>= 0.80)",
    "Common adiposity hits (PP.H4 >= 0.80)", "Common adiposity LD-loci (>= 0.80)",
    "Raw AF hits (>= 0.50)", "Residual AF hits (>= 0.50)", "Common adiposity hits (>= 0.50)"
]
add_excel_sheet(wb, "SD7_7Tissue_Unified_Coloc", df_ct_clean)


df_rawsub_clean = raw_vs_sub_df.copy()
df_rawsub_clean.columns = [
    "LAA cohort", "Ensembl gene ID", "Gene symbol", "Gene biotype", "Colocalisation status",
    "Raw AF max PP.H4", "Raw AF overlapping SNPs", "Raw AF lead SNP",
    "Primary GWS residual AF max PP.H4", "Primary GWS residual AF SNPs", "Primary GWS residual AF lead SNP",
    "Same-window recomputed residual AF PP.H4", "Same-window recomputed SNPs",
    "Same-window min residual AF P", "Evaluation note"
]
add_excel_sheet(wb, "SD8_LAA_Raw_vs_Residual", df_rawsub_clean)

df_drug_clean = drug_df.copy()
df_drug_clean.columns = [
    "Gene group", "Gene symbol", "Approved symbol", "Ensembl gene ID", "Approved name",
    "Cross-ancestry Harbin LAA eQTL support", "Evidence summary", "Small-molecule tractability",
    "Antibody tractability", "Best tractability tier", "Small-molecule labels",
    "Antibody labels", "Known drug records", "Max clinical phase", "Unique drugs",
    "Cardiometabolic drugs", "Top drugs (Phase 2+)", "Cardiometabolic drug list"
]
add_excel_sheet(wb, "SD9_Target_Tractability", df_drug_clean)

df_pw_clean = pw_df.copy()
df_pw_clean.columns = [
    "Gene set", "Query genes (n)", "Ontology source", "Term ID", "Term name",
    "BH FDR-adjusted P", "Term size", "Query size", "Intersection size", "Overlapping genes"
]
add_excel_sheet(wb, "SD10_Pathway_Enrichment", df_pw_clean)

df_fam_clean = fam_uni_df[[
    "gene", "n_snps_unified", "eqtl_dataset", "gwas_stream",
    "gwas_lead_snp", "gwas_lead_z", "gwas_min_p",
    "eqtl_lead_snp", "eqtl_lead_z", "eqtl_min_p", "r2_gwas_eqtl_leads",
    "PP_H3_p12_1e5", "PP_H4_p12_1e5", "PP_H3_p12_1e6", "PP_H4_p12_1e6",
    "susie_n_cs_gwas", "susie_n_cs_eqtl", "coloc_susie_max_H4",
    "cond_on_eqtl_gwas_min_p", "cond_on_eqtl_PP_H4_1e5"
]].copy()
df_fam_clean.columns = [
    "Gene", "Unified SNPs", "eQTL dataset", "GWAS stream",
    "GWAS lead SNP", "GWAS lead Z", "GWAS min P",
    "eQTL lead SNP", "eQTL lead Z", "eQTL min P", "LD r2 (GWAS vs eQTL lead)",
    "PP.H3 (p12=1e-5)", "PP.H4 (p12=1e-5)", "PP.H3 (p12=1e-6)", "PP.H4 (p12=1e-6)",
    "SuSiE GWAS CS", "SuSiE eQTL CS", "coloc.susie max PP.H4",
    "Conditioned on eQTL lead: min GWAS P", "Conditioned on eQTL lead: PP.H4"
]
# Add joint-scale conditional ABF columns to SD11
df_cond_r01 = pd.read_csv(RES / "nc_r01_conditional_coloc_joint_scale.tsv", sep="	")
add_excel_sheet(wb, "SD11_FAM13B_HIVEP3_Unified", df_fam_clean)
add_excel_sheet(wb, "SD12_Cond_ABF_JointScale", df_cond_r01)

xlsx_path = SUB / "Supplementary_Data.xlsx"
wb.save(xlsx_path)
scrub_ooxml_metadata(xlsx_path, author="Yongfeng Shi", title=f"Supplementary Data - {TITLE}")
print(f"Saved {xlsx_path.name} ({len(wb.sheetnames)} sheets)")

# ===========================================================================
# 4. BUILD 1-PAGE COVER LETTER DOCX + PDF
# ===========================================================================
cdoc = Document()
configure_doc(cdoc, line_numbers=False, page_numbers=False, margins=0.85)
add_rich_para(cdoc, "December 31, 2026", space_after=8, line_spacing=1.15, font_size=10.0)
add_rich_para(cdoc, "Editorial Board\n*Nature Communications*", space_after=8, line_spacing=1.15, font_size=10.0)
add_rich_para(cdoc, f"**Re: Submission of original research article — {TITLE}**", space_after=8, line_spacing=1.15, font_size=10.0)
add_rich_para(cdoc, "Dear Editors,", space_after=6, line_spacing=1.15, font_size=10.0)
add_rich_para(
    cdoc,
    "We are pleased to submit our original research article entitled *Genomic decomposition of atrial "
    "fibrillation reveals shared and distinct genetic architectures with adiposity* for consideration "
    "for publication in *Nature Communications*.",
    space_after=6, line_spacing=1.15, font_size=10.0
)
add_rich_para(
    cdoc,
    "Excess adiposity is a major modifiable risk factor for atrial fibrillation (AF), yet how much European "
    "AF SNP heritability is shared with common adiposity—and whether multi-trait genetic decomposition adds "
    "value over BMI alone—remains unquantified. Moreover, whether shared genetic liability reflects "
    "overall adipose mass or regional fat-depot partitioning has remained unresolved. In this study, we "
    "integrate six large-scale European anthropometric, bioimpedance, and MRI adipose-depot GWAS with "
    "non-overlapping European AF discovery and UK Biobank replication cohorts using Genomic Structural "
    "Equation Modelling, GWAS-by-subtraction, internal replication decomposition, multi-signal fine-mapping, "
    "and seven-tissue GTEx v8 plus human left atrial appendage (LAA) cis-eQTL colocalisation.",
    space_after=6, line_spacing=1.15, font_size=10.0
)
add_rich_para(
    cdoc,
    "Our work delivers three advances of broad interest to cardiovascular genetics and genetic epidemiology. "
    "First, we quantify the proportion of European AF SNP heritability shared with a six-trait common "
    "adiposity factor across non-overlapping discovery and UK Biobank AF cohorts, demonstrating honestly "
    "that multi-trait modelling adds less than one percentage point over same-input BMI alone while showing "
    "no detectable depot-specific divergence or excess variance from BMI- and height-adjusted MRI depots. "
    "Second, we benchmark GWAS-by-subtraction residual AF replication in UK Biobank conditional on shared "
    "adiposity inputs side-by-side against raw AF, showing comparable replicability without an incremental "
    "gain, alongside authoritative *Q*_{SNP} heterogeneity across all 427 AF lead loci. Third, we audit "
    "atrial cis-eQTL colocalisation across cohorts on a unified SNP set, transparently documenting "
    "non-replication at *FAM13B* in UK Biobank and null cardiac-specific shifts across seven GTEx v8 tissues.",
    space_after=6, line_spacing=1.15, font_size=10.0
)
add_rich_para(
    cdoc,
    "This manuscript is original, has not been published previously, and is not under consideration "
    "elsewhere. All five authors (Zhuo Zhao, MD, PhD; Meijia Liu, MD; Yihang Song, MD; Xin Zheng, MD; and "
    "Yongfeng Shi, MD, PhD) have approved the submitted version and declare no competing interests. All "
    "summary-level datasets are publicly accessible, and reproducible analysis scripts and aggregate summary "
    "tables are openly shared under an MIT licence. We thank you for considering our work for *Nature Communications*.",
    space_after=8, line_spacing=1.15, font_size=10.0
)
add_rich_para(
    cdoc,
    "Yours sincerely,\n\nYongfeng Shi, MD, PhD (Corresponding Author)\n"
    "Department of Cardiology, The Second Hospital of Jilin University\n"
    "4026 Yatai Street, Nanguan District, Changchun 130041, Jilin Province, China\n"
    "Email: shiyf@jlu.edu.cn | ORCID: 0000-0002-0963-4443",
    space_after=0, line_spacing=1.12, font_size=9.8
)

cover_path = SUB / "Cover_Letter_Nature_Communications.docx"
cdoc.save(cover_path)
scrub_ooxml_metadata(cover_path, author="Yongfeng Shi", title="Cover Letter - Nature Communications")
cover_pdf = convert_docx_to_pdf_scrubbed(cover_path, title="Cover Letter - Nature Communications")
print(f"Saved {cover_path.name} and {cover_pdf.name}")
print("SUBMISSION_PACKAGE_V3_SUCCESS")