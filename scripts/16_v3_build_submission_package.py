#!/usr/bin/env python3
"""Build the Nature Communications submission package from locked master_metrics.json."""

from decimal import Decimal, ROUND_HALF_UP
import html
import json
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

BASE = Path("/workspace/af_adiposity_gsem")
RES = BASE / "results"
SUB = BASE / "submission" / "v3"
SUB.mkdir(parents=True, exist_ok=True)

M = json.loads((RES / "master_metrics.json").read_text())
ADJ = json.loads((RES / "phase1b_adjbmi_metrics.json").read_text())
REFS_RAW = json.loads((RES / "reference_verification.json").read_text())
REF_BY_KEY = {r["key"]: r for r in REFS_RAW}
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
        if tok.startswith("^[") or tok.startswith("^("):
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

loci_ci_df = pd.read_csv(RES / "v3_427_loci_with_ci.tsv", sep="\t")
ukb_decomp_df = pd.read_csv(RES / "v3_ukb_internal_decomposition.tsv", sep="\t")
thresh_df = pd.read_csv(RES / "v3_threshold_sensitivity.tsv", sep="\t")
qsnp3_df = pd.read_csv(RES / "v3_qsnp_multimodel_sensitivity.tsv", sep="\t")
ld_enr_df = pd.read_csv(RES / "v3_ld_aware_enrichment.tsv", sep="\t")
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
    "Zhuo Zhao, MD, PhD^[1], Meijia Liu, MD^[2], Yihang Song, MD^[1], Xin Zheng, MD^[1], Yongfeng Shi, MD, PhD^[1,*]",
    space_after=8, line_spacing=1.3, font_size=11
)
add_rich_para(
    doc,
    "^[1]Department of Cardiology, The Second Hospital of Jilin University, 4026 Yatai Street, Nanguan District, Changchun 130041, Jilin Province, China.",
    space_after=2, line_spacing=1.2, font_size=9.5
)
add_rich_para(
    doc,
    "^[2]Department of Ultrasound, The Second Hospital of Jilin University, Changchun, Jilin Province, China.",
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
    "Excess adiposity increases atrial fibrillation (AF) risk, but how genetic liability to AF partitions "
    "between shared adiposity and adiposity-independent pathways remains unclear. Integrating six European "
    "anthropometric and MRI fat-depot GWAS with non-overlapping AF discovery (192,851 cases) and UK Biobank "
    "replication (36,075 cases) cohorts via Genomic Structural Equation Modelling and GWAS-by-subtraction, we "
    f"find that a common adiposity factor explains {fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% of AF SNP "
    f"heritability (UK Biobank: {fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}%), with no detectable difference "
    "between central and subcutaneous depots. Residual AF independent of modelled common adiposity retains "
    f"{fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% of AF heritability and replicates across "
    f"{ukb_266['same_dir_n']}/266 loci ({fmt_num(ukb_266['same_dir_pct'], 1)}%) in UK Biobank internal "
    "decomposition. Subtracting common adiposity unmasks cardiac-specific left atrial appendage cis-eQTL "
    f"colocalisation at *FAM13B* (PP.H4 {fmt_num(fam_ctsn_1e5['raw_PP_H4'], 3)} to "
    f"{fmt_num(fam_ctsn_1e5['res_PP_H4'], 3)}; GTEx v8 atrial appendage PP.H4 "
    f"{fmt_num(fam_gtex_1e5['res_PP_H4'], 3)}), while seven-tissue profiling shows broad tissue sharing "
    "alongside a cardiac-leaning residual AF architecture. Separating metabolic and atrial genetic axes "
    "provides a framework for mechanism-informed AF research."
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
    f"Large-scale AF genome-wide association studies (GWAS) have mapped hundreds of loci enriched in atrial "
    f"electrophysiology, sarcomeric remodelling, and cardiac transcription factors^[{cite('roselli2018','nielsen2018','miyazawa2023','yuan2025')}]. "
    f"Because standard case–control AF GWAS reflect total disease liability, association signals combine "
    f"variants acting directly on the atrial myocardium with variants acting through systemic adiposity. "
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
    f"LDSC SNP heritability (*h*^(2) *Z* = 11.8 to 34.3; **Fig. 1b**, Supplementary Table 1). Every adiposity "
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
    f"*R*^(2) = {fmt_num(nonukb['AF_Yuan']['r2_pct'], 2)}%), UK Biobank *β* = "
    f"{fmt_signed(nonukb['AF_UKB']['beta_std'], 3)} (SE {fmt_num(nonukb['AF_UKB']['beta_std_se'], 3)}, "
    f"*P* = {fmt_p(nonukb['AF_UKB']['p_value'])}, *R*^(2) = {fmt_num(nonukb['AF_UKB']['r2_pct'], 2)}%), and "
    f"FinnGen *β* = {fmt_signed(nonukb['AF_FinnGen']['beta_std'], 3)} (SE "
    f"{fmt_num(nonukb['AF_FinnGen']['beta_std_se'], 3)}, *P* = {fmt_p(nonukb['AF_FinnGen']['p_value'])}, "
    f"*R*^(2) = {fmt_num(nonukb['AF_FinnGen']['r2_pct'], 2)}%; **Fig. 2a**)."
)

add_heading(doc, "Common adiposity explains shared AF genetic risk with no detectable depot difference", level=2)
add_main_para(
    f"In confirmatory factor analysis of the six adiposity traits, a single common adiposity factor (M1) "
    f"fit the genetic covariance matrix well (CFI = {fmt_num(cfa['M1_one_factor']['CFI'], 3)}, SRMR = "
    f"{fmt_num(cfa['M1_one_factor']['SRMR'], 3)}), with standardised loadings from 0.65 (WHR) to 0.96 (BF%) "
    f"(**Fig. 2b**). A two-factor model separating central/visceral (BMI, WHR, VAT) from subcutaneous/peripheral "
    f"(BF%, ASAT, GFAT) traits (M2a) improved statistical fit (CFI = {fmt_num(cfa['M2a_central_vs_subcut']['CFI'], 3)}, "
    f"SRMR = {fmt_num(cfa['M2a_central_vs_subcut']['SRMR'], 3)}, ΔAIC = −77.3) with no Heywood cases, but the "
    f"two latent factors were highly collinear (*r* = {fmt_num(m2a_cor_val, 3)}, "
    f"SE = {fmt_num(m2a_cor_se, 3)})."
)
add_main_para(
    f"Regressing AF on the M1 common adiposity factor yielded standardised effects of *β* = "
    f"{fmt_signed(sp_yuan['M1']['beta_std'], 3)} (SE {fmt_num(sp_yuan['M1']['se_std'], 3)}, *P* = "
    f"{fmt_p(sp_yuan['M1']['p'])}) in discovery AF, explaining {fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% "
    f"of AF SNP heritability (95% CI {fmt_num(h2_rec['M1_R2_ci95'][0]*100, 2)}–{fmt_num(h2_rec['M1_R2_ci95'][1]*100, 2)}%), "
    f"and *β* = {fmt_signed(sp_ukb['M1']['beta_std'], 3)} (SE {fmt_num(sp_ukb['M1']['se_std'], 3)}, *P* = "
    f"{fmt_p(sp_ukb['M1']['p'])}) in UK Biobank replication AF, explaining "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}% (**Table 1**, **Fig. 2a**). In M2a, central/visceral "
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
    f"None of the three adjusted depots was significantly associated with AF in discovery (*P* ≥ 0.054) or "
    f"UK Biobank (*P* ≥ 0.176), and their joint variance explained was "
    f"{fmt_num(adj_ci_yuan['joint_R2_pct'], 2)}% (95% CI {fmt_num(adj_ci_yuan['ci95_lo_pct'], 2)}–"
    f"{fmt_num(adj_ci_yuan['ci95_hi_pct'], 2)}%) in discovery and {fmt_num(adj_ci_ukb['joint_R2_pct'], 2)}% "
    f"(95% CI {fmt_num(adj_ci_ukb['ci95_lo_pct'], 2)}–{fmt_num(adj_ci_ukb['ci95_hi_pct'], 2)}%) in UK Biobank "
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
    f"Liability-scale SNP heritability of residual AF (*h*^(2) = {fmt_num(h2_rec['h2_Residual_AF_qc'], 4)}, SE "
    f"{fmt_num(h2_rec['h2_Residual_AF_se'], 4)}) retained {fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% "
    f"(SE {fmt_num(h2_rec['ratio_h2_se']*100, 2)}%, 95% CI {fmt_num(h2_rec['ratio_h2_ci95'][0]*100, 2)}–"
    f"{fmt_num(h2_rec['ratio_h2_ci95'][1]*100, 2)}%) of total discovery AF heritability "
    f"(*h*^(2) = {fmt_num(h2_rec['h2_AF_Yuan_ldsc9'], 4)}, SE {fmt_num(h2_rec['h2_AF_Yuan_se'], 4)}), "
    f"reconciling closely with the structural expectation 1 − *R*^(2) = "
    f"{fmt_num(h2_rec['one_minus_M1_R2']*100, 2)}% (difference "
    f"{fmt_signed(h2_rec['diff_ratio_minus_1minusR2_pct'], 2)} percentage points) and remaining invariant "
    f"across AF population prevalence assumptions of 1%, 2%, 3%, and 5% (Supplementary Table 5)."
)
add_main_para(
    f"To test replication of the decomposition itself rather than total AF alone, we repeated the complete "
    f"genome-wide GWAS-by-subtraction internally using UK Biobank EUR AF (non-overlapping AF replication cohort; "
    f"1,114,315 HapMap3 SNPs; M1 *R*^(2) = {fmt_num(v_ukb['ukb_m1_model']['r2_pct'], 2)}%). Across all 266 "
    f"discovery residual AF lead loci, UK Biobank internal residual AF effects replicated with "
    f"{ukb_266['same_dir_n']}/266 ({fmt_num(ukb_266['same_dir_pct'], 1)}%) directional concordance "
    f"(binomial *P* = {fmt_p(ukb_266['binom_p'])}), {ukb_266['nominal_p05_n']}/266 "
    f"({fmt_num(ukb_266['nominal_p05_pct'], 1)}%) at nominal *P* < 0.05, {ukb_266['bonf_n']}/266 "
    f"({fmt_num(ukb_266['bonf_pct'], 1)}%) at Bonferroni *P* < 1.9 × 10^(−4), and Pearson *r* = "
    f"{fmt_num(ukb_266['pearson_r'], 3)} (**Fig. 3b**). Across all 425 matched discovery AF lead SNPs, "
    f"direct residual effects showed {ukb_425['same_dir_n']}/425 ({fmt_num(ukb_425['same_dir_pct'], 1)}%) "
    f"directional concordance and *r* = {fmt_num(ukb_425['pearson_r'], 3)} against UK Biobank internal residual AF."
)

add_heading(doc, "Variant-level decomposition, uncertainty quantification, and heterogeneity", level=2)
add_main_para(
    f"Decomposition of all 427 genome-wide significant discovery AF lead loci separated variants across a "
    f"continuous spectrum of adiposity-associated statistical proportions (**Fig. 4a**). Under our primary "
    f"stratification, 3 loci exhibited >50% adiposity-associated proportions (*FTO* "
    f"{fmt_num(v_sen['top13_with_ci'][0]['prop_adip_component']*100, 1)}% [95% bootstrap CI "
    f"{fmt_num(v_sen['top13_with_ci'][0]['prop_ci95_lo_boot']*100, 1)}–{fmt_num(v_sen['top13_with_ci'][0]['prop_ci95_hi_boot']*100, 1)}%], "
    f"*GNPDA2* {fmt_num(v_sen['top13_with_ci'][1]['prop_adip_component']*100, 1)}% [95% CI "
    f"{fmt_num(v_sen['top13_with_ci'][1]['prop_ci95_lo_boot']*100, 1)}–{fmt_num(v_sen['top13_with_ci'][1]['prop_ci95_hi_boot']*100, 1)}%], "
    f"and *TMEM18* {fmt_num(v_sen['top13_with_ci'][2]['prop_adip_component']*100, 1)}% [95% CI "
    f"{fmt_num(v_sen['top13_with_ci'][2]['prop_ci95_lo_boot']*100, 1)}–{fmt_num(v_sen['top13_with_ci'][2]['prop_ci95_hi_boot']*100, 1)}%]), "
    f"10 loci showed partial (20–50%) proportions (*NRXN3*, *CCDC171*, *SNRPC*, *FANCL*, *CCDC146*, *UBE2E3*, "
    f"*TNRC6A*, *ZRANB3*, *BTBD7*, and *ZZEF1*), 26 showed modest (<20%) concordant effects, 10 showed "
    f"discordant/antagonistic effects, and 378 loci were without statistically detectable common-adiposity-associated "
    f"effects (**Table 2**, **Fig. 4b**). Twelve of the 13 loci with ≥20% adiposity-associated proportions "
    f"retained nominal direct AF effects (*P* < 0.05; only *GNPDA2* attenuated to *P* = {fmt_p(loci_ci_df.loc[loci_ci_df['SNP']=='rs13130484', 'p_direct'].iloc[0])}). Threshold "
    f"sensitivity at 10%, 20%, 30%, and 50% (Benjamini–Hochberg FDR < 0.05) yielded 63, 19, 9, and 3 loci, "
    f"confirming that the count of adiposity-linked loci scales smoothly with the chosen cutoff (Supplementary Table 6)."
)
add_main_para(
    f"In UK Biobank internal decomposition, all 13 primary adiposity-associated loci showed concordant "
    f"indirect effect directions (13/13; indirect *β* *r* = {fmt_num(ukb_13['indirect_beta_pearson_r'], 4)}), "
    f"all 13 yielded UK Biobank adiposity-associated proportions ≥20%, and locus-level proportions correlated "
    f"with discovery (Spearman *ρ* = {fmt_num(ukb_13['prop_adip_spearman_rho'], 3)}, *P* = "
    f"{fmt_p(ukb_13['prop_adip_spearman_p'])}; across all 322 UK Biobank nominally significant AF leads, "
    f"*ρ* = {fmt_num(ukb_13['all_427_nominal_prop_spearman_rho'], 3)}). Because the ratio *β*_{{indirect}} / "
    f"*β*_{{total}} becomes unstable when the denominator *β*_{{total}} is close to zero in the smaller UK "
    f"Biobank cohort, point estimates exceeded 100% at *FTO* (148.0%; UKB total *β* = +0.0075, residual *β* = "
    f"−0.0036, *P* = 0.269) and *GNPDA2* (154.2%; UKB total *β* = +0.0035, residual *β* = −0.0019, *P* = 0.562); "
    f"these ratios reflect attenuation of the residual UK Biobank AF signal rather than a literal proportion "
    f"above 100% (**Table 2**)."
)
add_main_para(
    f"Three of the 13 adiposity-associated loci (*FTO* rs1421085, *TMEM18* rs13012571, and *SNRPC* rs9462007) "
    f"exhibited genome-wide significant *Q*_{{SNP}} heterogeneity (*P* < 5 × 10^(−8), df = 5), indicating that "
    f"their effects do not scale proportionally across all six adiposity indicators (**Fig. 4c**). Trait-by-trait "
    f"profiles showed that *FTO* acts across all six indicators (strongest on ASAT and BMI), whereas *TMEM18* "
    f"and *SNRPC* act predominantly on BMI, BF%, and subcutaneous depots with near-null VAT effects. Four-model "
    f"sensitivity (primary M1, two-factor M2a, five-trait excluding WHR, and BMI-only) yielded consistent "
    f"adiposity-associated proportions across specifications: *FTO* 62.4–73.7%, *TMEM18* 58.4–66.7%, and "
    f"*SNRPC* 33.0–44.8% (Supplementary Table 7)."
)

add_heading(doc, "FAM13B LAA cis-eQTL unmasking, fine-mapping, and seven-tissue colocalisation", level=2)
add_main_para(
    f"To test how subtracting common adiposity alters atrial regulatory mapping, we benchmarked residual AF "
    f"against raw AF in human LAA cis-eQTL cohorts (≥20 overlapping SNPs)^[{cite('leblanc2024')}]. In European "
    f"CTSN LAA tissue (*n* = 62), residual AF produced 46 strong colocalisations (45 genes; PP.H4 ≥ 0.80): "
    f"43 shared with raw AF, 6 attenuated relative to raw AF, and 2 newly unmasked above PP.H4 = 0.80 "
    f"(*FAM13B* and *HIVEP3*). Six residual AF LAA effector genes (*MYOZ1*, *SPON1*, *GNB4*, *SPATS2L*, "
    f"*LINC01629*, and *RP11-7F17.1*) replicated across ancestry in East Asian Harbin LAA tissue (*n* = 65; "
    f"79–227 SNPs) with concordant expression directions (**Fig. 5b**)."
)
add_main_para(
    f"Fine-mapping with SuSiE^[{cite('wang2020')}], multi-signal coloc.susie^[{cite('wallace2021')}], "
    f"*p*_{{12}} prior sensitivity, and independent GTEx v8 Heart Atrial Appendage replication (*n* = 372)^[{cite('gtex2020','kerimov2021')}] "
    f"clearly separated the two unmasked loci (**Fig. 6**). At *FAM13B* (chr5q31, lead finding), "
    f"subtracting common adiposity increased CTSN LAA coloc.abf PP.H4 from {fmt_num(fam_ctsn_1e5['raw_PP_H4'], 4)} "
    f"to {fmt_num(fam_ctsn_1e5['res_PP_H4'], 4)} (*n* = 105 SNPs; verified under full userGWAS() at "
    f"{fmt_num(v_ug['coloc_usergwas_verification']['FAM13B']['usergwas_PP_H4'], 4)}), and this elevation held "
    f"under a tenfold stricter prior (*p*_{{12}} = 10^(−6): {fmt_num(fam_ctsn_1e6['raw_PP_H4'], 4)} to "
    f"{fmt_num(fam_ctsn_1e6['res_PP_H4'], 4)}). Multi-signal coloc.susie confirmed the unmasking in CTSN "
    f"(max PP.H4 {fmt_num(v_fm['FAM13B']['ctsn_susie']['coloc_susie_raw']['max_PP_H4'], 4)} to "
    f"{fmt_num(v_fm['FAM13B']['ctsn_susie']['coloc_susie_res']['max_PP_H4'], 4)}, credible-set pair "
    f"rs3756687/rs7722600). *FAM13B* replicated in GTEx v8 Heart Atrial Appendage (*n* = 302 SNPs; "
    f"coloc.abf {fmt_num(fam_gtex_1e5['raw_PP_H4'], 4)} to {fmt_num(fam_gtex_1e5['res_PP_H4'], 4)}; "
    f"coloc.susie {fmt_num(v_fm['FAM13B']['gtex_haa_susie']['coloc_susie_raw']['max_PP_H4'], 4)} to "
    f"{fmt_num(v_fm['FAM13B']['gtex_haa_susie']['coloc_susie_res']['max_PP_H4'], 4)}, pair rs9327807/rs2040862) "
    f"and was cardiac-specific across seven GTEx tissues (Heart Atrial Appendage PP.H4 = "
    f"{fmt_num(fam_gtex_1e5['res_PP_H4'], 4)}, Heart Left Ventricle = 0.9303, Artery Aorta = 0.1405, "
    f"Subcutaneous Adipose = 0.0370, Skeletal Muscle = 0.0363; **Fig. 6a,c**). By contrast, *HIVEP3* (chr1p34) "
    f"was a suggestive, CTSN-specific, prior-sensitive signal: CTSN coloc.abf rose from "
    f"{fmt_num(hiv_ctsn_1e5['raw_PP_H4'], 4)} to {fmt_num(hiv_ctsn_1e5['res_PP_H4'], 4)} at *p*_{{12}} = 10^(−5) "
    f"(*n* = 146 SNPs) but dropped to {fmt_num(hiv_ctsn_1e6['res_PP_H4'], 4)} at *p*_{{12}} = 10^(−6), yielded "
    f"zero SuSiE eQTL credible sets, and did not replicate in GTEx v8 Heart Atrial Appendage (PP.H4 = "
    f"{fmt_num(hiv_gtex_1e5['res_PP_H4'], 4)}; **Fig. 6b,d**, Supplementary Table 8)."
)
add_main_para(
    f"To place LAA colocalisation in a multi-tissue context without relying on a single cardiac tissue, we "
    f"evaluated matched-locus colocalisation across 44 LD-independent AF/adiposity loci and seven GTEx v8 "
    f"tissues (Heart Atrial Appendage, Heart Left Ventricle, Subcutaneous Adipose, Visceral Omentum Adipose, "
    f"Brain Hypothalamus, Artery Aorta, and Skeletal Muscle; **Fig. 5a**, Supplementary Table 9). Across "
    f"cardiac versus metabolic/neural tissues at PP.H4 ≥ 0.80, residual AF yielded {ct_80['Residual_Cardiac']} "
    f"cardiac versus {ct_80['Residual_MetabolicNeural']} metabolic/neural colocalisations (65.8% cardiac), "
    f"compared with {ct_80['Adiposity_Cardiac']} versus {ct_80['Adiposity_MetabolicNeural']} (52.6% cardiac) "
    f"for common adiposity (Fisher exact OR = {fmt_num(ct_80['odds_ratio'], 2)}, *P* = {fmt_p(ct_80['p_value'])}; "
    f"at PP.H4 ≥ 0.50: {ct_50['Residual_Cardiac']} vs {ct_50['Residual_MetabolicNeural']} compared with "
    f"{ct_50['Adiposity_Cardiac']} vs {ct_50['Adiposity_MetabolicNeural']}, OR = {fmt_num(ct_50['odds_ratio'], 2)}, "
    f"*P* = {fmt_p(ct_50['p_value'])}). While residual AF showed a cardiac-leaning trend, the tissue "
    f"contrast did not reach statistical significance, and common-adiposity variants exhibited substantial "
    f"multi-tissue cis-regulatory sharing across both adipose and cardiac tissues. Pathway enrichment "
    f"(g:Profiler GO:BP) separated residual AF lead genes (cardiac muscle development, myofibril "
    f"assembly) from common adiposity lead genes (nervous system development, neurogenesis; **Fig. 5d**), "
    f"and Open Targets v4 tractability queries highlighted hypothesis-generating candidates across both axes, "
    f"including atrial *IGF1R* and metabolic *PPARG* and *FTO* (**Fig. 5c**)."
)

add_heading(doc, "Discussion", level=1)
add_main_para(
    f"Three findings emerge from this genomic decomposition of AF and adiposity. First, shared genetic risk "
    f"between adiposity and AF is captured primarily by a common adiposity factor explaining "
    f"{fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}% of AF SNP heritability in discovery and "
    f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}% in UK Biobank, consistent with zero-UK Biobank BMI "
    f"sensitivity analyses^[{cite('locke2015')}] and a randomised trial^[{cite('abed2013')}] and prospective cohort follow-up^[{cite('pathak2015')}] showing that overall weight reduction "
    f"reduces AF burden. Although central/visceral and subcutaneous/peripheral "
    f"factors showed no detectable difference in discovery or UK Biobank, high inter-factor collinearity "
    f"(*r* = 0.926) limited statistical power to exclude differences smaller than 0.504–0.666 SD. The "
    f"significant central-over-subcutaneous point estimate observed in FinnGen R13 warrants caution: it did "
    f"not replicate in UK Biobank and may reflect cohort-specific ascertainment, Finnish population structure, "
    f"or collinearity instability. Likewise, near-null effects of BMI- and height-adjusted MRI depots (<0.8% "
    f"joint *R*^(2)) should be interpreted with awareness of potential collider bias induced by conditioning "
    f"heritable imaging traits on BMI^[{cite('aschard2015')}]. Whole-body MRI traits also do not directly "
    f"measure epicardial adipose tissue (EAT), a local cardiac fat depot implicated in paracrine atrial "
    f"fibrosis and conduction slowing^[{cite('wong2017_eat')}]; large-scale EAT GWAS will be required to test "
    f"whether local cardiac fat carries adiposity-independent genetic effects."
)
add_main_para(
    f"Second, {fmt_num(h2_rec['ratio_h2_res_over_total']*100, 2)}% of AF SNP heritability operates "
    f"independently of the modelled common adiposity factor, closely matching the structural expectation "
    f"1 − *R*^(2) = {fmt_num(h2_rec['one_minus_M1_R2']*100, 2)}% and replicating across 98.5% of lead loci "
    f"in UK Biobank internal decomposition. At the locus level, 378 of 427 AF leads had no statistically "
    f"detectable common-adiposity-associated component, whereas 13 loci carried ≥20% adiposity-associated "
    f"proportions (led by *FTO*, *GNPDA2*, and *TMEM18*). Twelve of those 13 loci retained nominal direct AF "
    f"associations, and *FTO*, *TMEM18*, and *SNRPC* showed significant *Q*_{{SNP}} heterogeneity across the "
    f"six adiposity traits, showing that pleiotropic loci rarely fit a single-mediator model^[{cite('claussnitzer2015')}]. "
    f"In UK Biobank internal decomposition, unstable ratios >100% at *FTO* and *GNPDA2* illustrate why "
    f"locus-level mediation ratios should be interpreted alongside residual effect attenuation and bootstrap "
    f"confidence intervals rather than as literal percentages."
)
add_main_para(
    f"Third, subtracting common adiposity unmasked a cardiac-specific LAA cis-eQTL colocalisation at *FAM13B* "
    f"that withstood conservative prior sensitivity, multi-signal coloc.susie fine-mapping, and independent "
    f"GTEx v8 Heart Atrial Appendage replication. Experimental work has shown that reduced *FAM13B* expression "
    f"alters late sodium current and cardiomyocyte calcium handling and increases pacing-induced arrhythmia "
    f"susceptibility in *Fam13b* knockout mice^[{cite('tchou2023')}], providing direct biological support for "
    f"this human genetic prioritisation. Conversely, *HIVEP3* was sensitive to prior specification and did not "
    f"replicate in GTEx v8, so it should be regarded as a suggestive CTSN-specific candidate pending larger "
    f"atrial eQTL cohorts. Across seven GTEx tissues, the absence of a statistically significant cardiac "
    f"versus metabolic/neural enrichment contrast (OR = 1.72, *P* = 0.351) corrects an oversimplified "
    f"tissue-dichotomy view: common-adiposity variants share cis-regulatory effects across adipose and "
    f"cardiac tissues alike. Open Targets annotations (*IGF1R*, *PPARG*, *FTO*) serve for hypothesis "
    f"generation only and require dedicated mechanistic and clinical validation^[{cite('buniello2025','lotta2017_pparg','igf1_af')}]."
)
add_main_para(
    f"Several limitations merit consideration. Our primary GWAS analyses are restricted to European-ancestry "
    f"cohorts (with East Asian replication limited to Harbin LAA eQTLs), so trans-ancestry Genomic SEM "
    f"decompositions are needed as non-European MRI adiposity GWAS mature. Sample overlap between UK Biobank "
    f"adiposity GWAS and UK Biobank AF was modelled via LDSC intercepts and checked with zero-UK Biobank BMI, "
    f"yet subtle residual bias from unmeasured shared phenotypes cannot be excluded. Combining Genomic SEM, "
    f"internal decomposition replication, and multi-tissue fine-mapping clarifies how systemic adiposity and "
    f"intrinsic atrial pathways jointly shape AF risk and nominates *FAM13B* as a high-confidence atrial "
    f"effector gene for translational follow-up."
)

t1_rows = [
    ["M1: Discovery AF", "Common adiposity", f"{fmt_signed(sp_yuan['M1']['beta_std'], 3)} ({fmt_num(sp_yuan['M1']['se_std'], 3)})", fmt_p(sp_yuan['M1']['p']), f"{fmt_num(sp_yuan['M1']['pct_h2_explained'], 2)}%", "95% CI 5.40–8.35%"],
    ["M1: UKB EUR AF", "Common adiposity", f"{fmt_signed(sp_ukb['M1']['beta_std'], 3)} ({fmt_num(sp_ukb['M1']['se_std'], 3)})", fmt_p(sp_ukb['M1']['p']), f"{fmt_num(sp_ukb['M1']['pct_h2_explained'], 2)}%", "Non-overlapping AF"],
    ["M1: FinnGen R13 (sens.)", "Common adiposity", f"{fmt_signed(sp_fg['M1']['beta_std'], 3)} ({fmt_num(sp_fg['M1']['se_std'], 3)})", fmt_p(sp_fg['M1']['p']), f"{fmt_num(sp_fg['M1']['pct_h2_explained'], 2)}%", "Non-independent sens."],
    ["Locke 2015 BMI (0% UKB)", "Discovery / UKB AF", f"{fmt_signed(nonukb['AF_Yuan']['beta_std'], 3)} / {fmt_signed(nonukb['AF_UKB']['beta_std'], 3)}", f"{fmt_p(nonukb['AF_Yuan']['p_value'])} / {fmt_p(nonukb['AF_UKB']['p_value'])}", f"{fmt_num(nonukb['AF_Yuan']['r2_pct'], 2)}% / {fmt_num(nonukb['AF_UKB']['r2_pct'], 2)}%", "Intercept ≤ 0.019"],
    ["M2a: Discovery AF", "Central / Subcutaneous", f"{fmt_signed(sp_yuan['M2a']['beta_central_std'], 3)} / {fmt_signed(sp_yuan['M2a']['beta_subcut_std'], 3)}", f"{fmt_p(sp_yuan['M2a']['p_central'])} / {fmt_p(sp_yuan['M2a']['p_subcut'])}", f"{fmt_num(sp_yuan['M2a']['pct_h2_explained'], 2)}%", f"Wald P = {fmt_p(pow_yuan['wald_p'])}; MDD 0.504"],
    ["M2a: UKB EUR AF", "Central / Subcutaneous", f"{fmt_signed(sp_ukb['M2a']['beta_central_std'], 3)} / {fmt_signed(sp_ukb['M2a']['beta_subcut_std'], 3)}", f"{fmt_p(sp_ukb['M2a']['p_central'])} / {fmt_p(sp_ukb['M2a']['p_subcut'])}", f"{fmt_num(sp_ukb['M2a']['pct_h2_explained'], 2)}%", f"Wald P = {fmt_p(pow_ukb['wald_p'])}; MDD 0.666"],
    ["M2a: FinnGen R13 (sens.)", "Central / Subcutaneous", f"{fmt_signed(sp_fg['M2a']['beta_central_std'], 3)} / {fmt_signed(sp_fg['M2a']['beta_subcut_std'], 3)}", f"{fmt_p(sp_fg['M2a']['p_central'])} / {fmt_p(sp_fg['M2a']['p_subcut'])}", f"{fmt_num(sp_fg['M2a']['pct_h2_explained'], 2)}%", f"Wald P = {fmt_p(sp_fg['M2a_equality_test']['p_wald_std'])}"],
    ["BMI+height-adj. MRI: Disc.", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_yuan['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_yuan['paths']['GFATadj']['beta_std'], 3)}", "0.054 / 0.738 / 0.933", f"{fmt_num(adj_ci_yuan['joint_R2_pct'], 2)}%", f"95% CI {fmt_num(adj_ci_yuan['ci95_lo_pct'], 2)}–{fmt_num(adj_ci_yuan['ci95_hi_pct'], 2)}%"],
    ["BMI+height-adj. MRI: UKB", "VATadj / ASATadj / GFATadj", f"{fmt_signed(adj_ukb['paths']['VATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['ASATadj']['beta_std'], 3)} / {fmt_signed(adj_ukb['paths']['GFATadj']['beta_std'], 3)}", "0.381 / 0.176 / 0.179", f"{fmt_num(adj_ci_ukb['joint_R2_pct'], 2)}%", f"95% CI {fmt_num(adj_ci_ukb['ci95_lo_pct'], 2)}–{fmt_num(adj_ci_ukb['ci95_hi_pct'], 2)}%"],
]
add_sci_three_line_table(
    doc,
    "Table 1 | Genomic SEM structural regression of atrial fibrillation on common adiposity, unadjusted depots, zero-UK Biobank BMI, and BMI-and-height-adjusted MRI fat depots.",
    ["Model and AF cohort", "Exposure factor(s)", "Standardised *β* (SE)", "*P* value", "AF *h*^(2) explained", "Key diagnostic"],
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
    q_flag = "†" if float(r.get("Q_SNP_P", 1.0)) < 5e-8 else ""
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
    "Table 2 | Variant-level decomposition of the 13 atrial fibrillation lead loci with ≥20% common-adiposity-associated proportions, 95% bootstrap confidence intervals, and UK Biobank internal decomposition replication.",
    ["Locus (lead SNP)", "Discovery *β*_{total}", "Discovery *β*_{direct}", "Direct *P*", "Adiposity prop. (95% CI)", "UKB *β*_{res} (*P*)", "UKB prop."],
    t2_rows,
    footnote="All effects are oriented to the harmonised effect allele (A1); adiposity-associated proportions and *P* values are invariant to allele orientation. †Genome-wide significant *Q*_{SNP} heterogeneity across the six adiposity traits (*P* < 5 × 10^(−8), df = 5). ‡Ratios >100% in UK Biobank arise when the denominator *β*_{total,UKB} is close to zero and indicate attenuation of the residual UK Biobank AF effect rather than a literal proportion >100%. All 13 loci show concordant indirect effect directions in UK Biobank (13/13).",
    col_widths=[1.35, 0.78, 0.78, 0.78, 1.35, 1.12, 0.74], font_size=7.6, keep_table_together=True
)

add_heading(doc, "Methods", level=1)
add_heading(doc, "GWAS summary statistics and allele harmonisation", level=2)
add_rich_para(
    doc,
    f"We assembled nine European-ancestry GWAS summary statistics datasets: GIANT–UK Biobank BMI (*N* = 806,834) "
    f"and unadjusted WHR (*N* = 697,734; GCST008996)^[{cite('pulit2019')}], UK Biobank bioimpedance BF% "
    f"(*N* = 354,628; Neale Lab Round 2)^[{cite('bycroft2018')}], UK Biobank abdominal MRI VAT, ASAT, and GFAT "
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
    f"regressions estimated standardised path coefficients and AF heritability explained (*R*^(2)). Equality of "
    f"central versus subcutaneous paths was tested by two-sided Wald tests, supplemented by 80%-power minimum "
    f"detectable difference (MDD = 2.8016 × SE) and two one-sided equivalence tests (TOST)^[{cite('lakens2017')}]. "
    f"Joint *R*^(2) 95% confidence intervals for BMI-and-height-adjusted MRI depots were computed via parametric "
    f"Monte Carlo resampling (10,000 draws from the multivariate normal sampling distribution)."
)

add_heading(doc, "GWAS-by-subtraction, UK Biobank internal decomposition, and variant-level uncertainty", level=2)
add_rich_para(
    doc,
    f"Genome-wide GWAS-by-subtraction^[{cite('demange2021')}] decomposed each HapMap3 variant's discovery AF "
    f"effect into a common-adiposity-associated indirect component (*β*_{{indirect}} = *γ* × *β*_{{adip}}) and "
    f"a residual AF direct component (*β*_{{direct}} = *β*_{{total}} − *β*_{{indirect}}) independent of the "
    f"modelled common adiposity factor. Analytical SNP-level estimates and *Q*_{{SNP}} heterogeneity statistics "
    f"(df = 5) were verified against full GenomicSEM userGWAS() across all 427 discovery AF lead SNPs and "
    f"723 regional SNPs around *FAM13B* and *HIVEP3*. Independent lead loci were clumped in PLINK 1.9 "
    f"(*r*^(2) < 0.1, 500 kb)^[{cite('chang2015')}]. To replicate the decomposition directly, the identical "
    f"M1 GWAS-by-subtraction pipeline was executed internally on UK Biobank EUR AF (1,114,315 SNPs). For all "
    f"427 AF lead loci, 95% confidence intervals for the adiposity-associated proportion (*β*_{{indirect}} / "
    f"*β*_{{total}}) were estimated via both delta-method and parametric bootstrap resampling (5,000 draws), "
    f"accompanied by threshold sensitivity (10%, 20%, 30%, 50% at FDR < 0.05) and four-model sensitivity "
    f"(M1, M2a, five-trait excluding WHR, and BMI-only) for the three *Q*_{{SNP}}-heterogeneous loci."
)

add_heading(doc, "LAA cis-eQTL colocalisation, SuSiE fine-mapping, and seven-tissue profiling", level=2)
add_rich_para(
    doc,
    f"Bayesian colocalisation (coloc.abf, default priors *p*_{{1}} = 10^(−4), *p*_{{2}} = 10^(−4), "
    f"*p*_{{12}} = 10^(−5))^[{cite('giambartolomei2014')}] was performed between raw AF, residual AF, and "
    f"common adiposity against European CTSN (*n* = 62) and East Asian Harbin (*n* = 65) human LAA cis-eQTL "
    f"cohorts^[{cite('leblanc2024')}] (±500 kb windows, ≥20 overlapping SNPs; ±100 kb sensitivity). For the "
    f"two unmasked loci (*FAM13B* and *HIVEP3*), we performed *p*_{{12}} sensitivity "
    f"(10^(−6), 10^(−5), 5 × 10^(−5), 10^(−4)), SuSiE fine-mapping^[{cite('wang2020')}] using 1000 Genomes "
    f"European LD matrices, multi-signal coloc.susie^[{cite('wallace2021')}], and replication in GTEx v8 "
    f"Heart Atrial Appendage (*n* = 372) from the EBI eQTL Catalogue^[{cite('gtex2020','kerimov2021')}]. "
    f"Cross-tissue specificity was evaluated across 44 matched LD-independent loci and seven GTEx v8 tissues "
    f"(Heart Atrial Appendage, Heart Left Ventricle, Subcutaneous Adipose, Visceral Omentum Adipose, Brain "
    f"Hypothalamus, Artery Aorta, and Skeletal Muscle) using two-sided Fisher's exact tests comparing cardiac "
    f"versus metabolic/neural domains at PP.H4 ≥ 0.80 and ≥ 0.50. Functional enrichment used g:Profiler "
    f"(GO:BP, Benjamini–Hochberg FDR < 0.05)^[{cite('kolberg2023')}], and hypothesis-generating tractability "
    f"annotations were queried via Open Targets Platform v4^[{cite('buniello2025')}]."
)

add_heading(doc, "Ethics, reporting, and use of artificial intelligence", level=2)
add_rich_para(
    doc,
    "All analyses relied exclusively on publicly available, de-identified summary-level GWAS and cis-eQTL "
    "statistics from previously published studies with institutional ethics approval and participant informed "
    "consent; no new individual-level data were collected. In accordance with *Nature Communications* editorial "
    "policy on artificial intelligence (https://www.nature.com/ncomms/editorial-policies/ai), large-language-model "
    "tools were used solely to assist with English language editing and statistical script drafting. All "
    "study design, statistical modelling, code execution in fresh R environments, numerical verification "
    "against source summary statistics, and scientific interpretations were independently verified by and "
    "remain the full responsibility of the authors."
)

add_heading(doc, "Data availability", level=1)
add_rich_para(
    doc,
    "All summary-level datasets analysed in this study are publicly accessible: GIANT–UK Biobank BMI and "
    "unadjusted WHR (GWAS Catalog GCST008996 / https://zenodo.org/records/1251813), Locke et al. GIANT BMI "
    "(GIANT Consortium), UK Biobank bioimpedance BF% and sex-stratified I48 AF (Neale Lab UKB Round 2), "
    "Agrawal et al. unadjusted and BMI+height-adjusted MRI fat-depot GWAS (Cardiovascular Disease Knowledge "
    "Portal / GWAS Catalog), Yuan et al. European discovery AF excluding UK Biobank (GCST90624413) and UK "
    "Biobank EUR replication AF (GCST90624414), FinnGen Release 13 (I9_AF, https://www.finngen.fi/en/access_results), "
    "CTSN and Harbin LAA cis-eQTL summary statistics (Leblanc et al., 2024), and GTEx v8 tissue cis-eQTLs "
    "(EBI eQTL Catalogue, GRCh38). All aggregate summary tables generated in this study are provided in "
    "Supplementary Data 1–10 and in the public code repository."
)

add_heading(doc, "Code availability", level=1)
add_rich_para(
    doc,
    "All reproducible R and Python analysis scripts, figure-generation scripts, and aggregate summary tables "
    "are openly available under an MIT licence at https://github.com/shiyongfeng-R/af-adiposity-gsem."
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
    "Y.S. (Yongfeng Shi) conceived and supervised the study, designed the Genomic SEM and fine-mapping "
    "framework, and edited the manuscript. Z.Z. performed data harmonisation, Genomic SEM, and GWAS-by-subtraction "
    "analyses and drafted the manuscript. M.L. acquired funding, contributed cardiac imaging interpretation, "
    "and audited the statistical tables. Y.S. (Yihang Song) and X.Z. performed colocalisation, multi-tissue "
    "enrichment, and literature verification. All authors reviewed and approved the final manuscript."
)

add_heading(doc, "Competing interests", level=1)
add_rich_para(doc, "The authors declare no competing interests.")

add_heading(doc, "Figure legends", level=1, page_break_before=True)
fig_legends = [
    "**Figure 1 | Nine-trait LDSC genetic architecture across adiposity and atrial fibrillation.** "
    "**a**, Genetic correlation (*r*_{g}) heatmap across six adiposity phenotypes and three European AF GWAS "
    "(non-overlapping discovery AF excluding UK Biobank, UK Biobank EUR replication AF, and FinnGen R13 "
    "sensitivity AF; all pairwise *r*_{g} Bonferroni-significant at *P* < 2.8 × 10^(−5)). **b**, Observed-scale (adiposity) and liability-scale "
    "(AF, 2% prevalence) SNP heritability (*h*^(2) ± 95% CI) and *Z* scores across all nine traits.",
    "**Figure 2 | Genomic SEM decomposition of common adiposity versus regional fat depots.** "
    "**a**, Standardised genetic effects (*β*_{STD} ± 95% CI) on AF across M1 common adiposity, Locke et al. "
    "GIANT-only zero-UK Biobank BMI, M2a unadjusted central/visceral versus subcutaneous/peripheral depots "
    "(showing no detectable difference in discovery or UK Biobank; 80%-power MDD = 0.504 and 0.666 SD), and "
    "Agrawal et al. BMI- and height-adjusted MRI fat depots. **b**, Standardised CFA factor loadings "
    "(*λ*_{STD} ± 95% CI) for M1 and M2a (*r* = 0.925, SE = 0.014).",
    "**Figure 3 | Genome-wide GWAS-by-subtraction and UK Biobank internal decomposition replication.** "
    "**a**, Mirrored Miami plot across 1,127,630 HapMap3 SNPs separating residual AF independent of modelled "
    "common adiposity (top; 266 lead loci, 92.94% *h*^(2) retained) from the common adiposity factor (bottom; "
    "605 lead loci). **b**, Replication of all 266 discovery residual AF lead loci against UK Biobank internal "
    "residual AF (*r* = 0.958; 262/266 same direction, 224/266 *P* < 0.05, 131/266 Bonferroni).",
    "**Figure 4 | Variant-level decomposition, uncertainty intervals, and *Q*_{SNP} heterogeneity.** "
    "**a**, Direct residual AF versus adiposity-associated indirect effects across 427 discovery AF lead loci "
    "(378 without statistically detectable common-adiposity-associated effects). **b**, Adiposity-associated "
    "proportions with 95% bootstrap confidence intervals across the 13 loci with ≥20% components (†*Q*_{SNP} "
    "*P* < 5 × 10^(−8); 13/13 directionally concordant in UK Biobank). **c**, Six-trait adiposity effect "
    "profiles (*β* ± 95% CI) and four-model proportion ranges for the three *Q*_{SNP}-heterogeneous loci "
    "(*FTO*, *SNRPC*, and *TMEM18*).",
    "**Figure 5 | Multi-tissue GTEx v8 colocalisation, cross-ancestry LAA replication, tractability, and pathways.** "
    "**a**, Seven-tissue GTEx v8 cis-eQTL colocalisation across 44 matched LD-independent loci for raw AF, "
    "residual AF, and common adiposity (counts and eGene rates at PP.H4 ≥ 0.80; cardiac vs metabolic/neural "
    "Fisher OR = 1.72, *P* = 0.351). **b**, Cross-ancestry LAA cis-eQTL replication between European CTSN "
    "(*n* = 62) and East Asian Harbin (*n* = 65) cohorts (6/6 replicated genes with concordant direction). "
    "**c**, Hypothesis-generating Open Targets v4 target tractability. **d**, g:Profiler GO:BP pathway "
    "enrichment separating cardiac structural pathways (residual AF) from neurodevelopmental pathways (common adiposity).",
    "**Figure 6 | Regional association, fine-mapping, and locus-compare colocalisation at *FAM13B* and *HIVEP3*.** "
    "**a,b**, Stacked regional −log_{10}(*P*) tracks for raw AF, residual AF, European CTSN LAA cis-eQTL, and "
    "GTEx v8 Heart Atrial Appendage cis-eQTL at **a**, *FAM13B* (chr5q31, lead finding) and **b**, *HIVEP3* "
    "(chr1p34, suggestive CTSN-specific signal), coloured by 1000 Genomes European LD *r*^(2) to the regional "
    "lead variant. **c,d**, Locus-compare scatter plots of residual AF versus CTSN LAA cis-eQTL −log_{10}(*P*) "
    "for **c**, *FAM13B* and **d**, *HIVEP3*, annotated with coloc.abf, conservative *p*_{12} = 10^(−6), "
    "coloc.susie, and GTEx v8 Heart Atrial Appendage PP.H4 values."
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
    ["Trait", "Munged SNPs", "*h*^(2) (SE)", "*h*^(2) *Z*", "*r*_{g} Disc. AF", "*r*_{g} UKB AF", "*r*_{g} FinnGen"],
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
    ["All 427 AF lead SNPs", "Direct effect (*β*)", fmt_num(ug_427["beta_direct"]["pearson_r"], 6), f"{ug_427['beta_direct']['median_abs_diff']:.2e}", f"{ug_427['beta_direct']['max_abs_diff']:.2e}"],
    ["All 427 AF lead SNPs", "Direct SE", fmt_num(ug_427["se_direct"]["pearson_r"], 6), f"{ug_427['se_direct']['median_abs_diff']:.2e}", f"{ug_427['se_direct']['max_abs_diff']:.2e}"],
    ["All 427 AF lead SNPs", "*Q*_{SNP} statistic", fmt_num(ug_427["Q_SNP"]["pearson_r"], 4), fmt_num(ug_427["Q_SNP"]["median_abs_diff"], 2), fmt_num(ug_427["Q_SNP"]["max_abs_diff"], 2)],
    ["*FAM13B* + *HIVEP3* (723 SNPs)", "Direct effect (*β*)", fmt_num(ug_reg["beta_direct"]["pearson_r"], 6), f"{ug_reg['beta_direct']['median_abs_diff']:.2e}", f"{ug_reg['beta_direct']['max_abs_diff']:.2e}"],
    ["*FAM13B* + *HIVEP3* (723 SNPs)", "*Q*_{SNP} statistic", fmt_num(ug_reg["Q_SNP"]["pearson_r"], 4), fmt_num(ug_reg["Q_SNP"]["median_abs_diff"], 2), fmt_num(ug_reg["Q_SNP"]["max_abs_diff"], 2)],
]
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 4 | Verification of analytical GWAS-by-subtraction estimates against full GenomicSEM userGWAS().",
    ["SNP set", "Quantity", "Pearson *r*", "Median |Δ|", "Max |Δ|"],
    st4_rows,
    footnote="Colocalisation verification using userGWAS() summary statistics yielded PP.H4 = 0.9984 for *FAM13B* (|Δ| = 0.00004) and 0.8385 for *HIVEP3* (|Δ| = 0.0016).",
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
    ["AF prevalence *K*", "Discovery AF *h*^(2) (SE)", "Residual AF *h*^(2)", "Retained *h*^(2) (%)", "Expected 1 − *R*^(2) (%)"],
    st5_rows,
    footnote="The retained heritability fraction (92.94%, SE 2.46%, 95% CI 88.11–97.76%) is invariant to population prevalence *K* and agrees with 1 − *R*^(2) = 93.13%.",
    col_widths=[1.1, 1.5, 1.2, 1.3, 1.4], font_size=8.0, keep_table_together=True
)

st6_rows = []
for _, r in thresh_df.iterrows():
    st6_rows.append([
        f"≥{int(r['prop_threshold_pct'])}%",
        str(int(r["n_nominal_p05"])),
        str(int(r["n_fdr_q05"])),
        str(int(r["n_gws_5e8"])),
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 6 | Threshold sensitivity for classifying adiposity-associated AF lead loci across proportion cutoffs (10%–50%).",
    ["Proportion cutoff", "Nominal *P* < 0.05", "BH FDR < 0.05", "Genome-wide *P* < 5 × 10^(−8)"],
    st6_rows,
    footnote="Evaluated across all 427 discovery AF lead loci with concordant indirect effect directions.",
    col_widths=[1.6, 1.6, 1.6, 1.7], font_size=8.2, keep_table_together=True
)

st7_rows = []
for _, r in qsnp3_df.iterrows():
    st7_rows.append([
        f"*{r['gene']}* ({r['SNP']})",
        f"{fmt_num(r['prop_M1_6trait']*100, 1)}%",
        f"{fmt_num(r['prop_M2a_2factor']*100, 1)}%",
        f"{fmt_num(r['prop_5trait_noWHR']*100, 1)}%",
        f"{fmt_num(r['prop_BMI_only']*100, 1)}%",
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 7 | Four-model sensitivity of adiposity-associated proportions for the three *Q*_{SNP}-heterogeneous loci.",
    ["Locus (lead SNP)", "Primary M1 (6-trait)", "Two-factor M2a", "5-trait (excl. WHR)", "BMI-only"],
    st7_rows,
    footnote="All three loci had genome-wide significant *Q*_{SNP} heterogeneity (*P* < 5 × 10^(−8), df = 5).",
    col_widths=[1.7, 1.2, 1.2, 1.3, 1.1], font_size=8.2, keep_table_together=True
)

st8_rows = [
    ["*FAM13B*", "CTSN LAA (n = 62)", "10^(−6)", fmt_num(fam_ctsn_1e6["raw_PP_H4"], 4), fmt_num(fam_ctsn_1e6["res_PP_H4"], 4), "—"],
    ["*FAM13B*", "CTSN LAA (n = 62)", "10^(−5)", fmt_num(fam_ctsn_1e5["raw_PP_H4"], 4), fmt_num(fam_ctsn_1e5["res_PP_H4"], 4), f"{fmt_num(v_fm['FAM13B']['ctsn_susie']['coloc_susie_raw']['max_PP_H4'], 4)} → {fmt_num(v_fm['FAM13B']['ctsn_susie']['coloc_susie_res']['max_PP_H4'], 4)}"],
    ["*FAM13B*", "GTEx v8 HAA (n = 372)", "10^(−6)", fmt_num(fam_gtex_1e6["raw_PP_H4"], 4), fmt_num(fam_gtex_1e6["res_PP_H4"], 4), "—"],
    ["*FAM13B*", "GTEx v8 HAA (n = 372)", "10^(−5)", fmt_num(fam_gtex_1e5["raw_PP_H4"], 4), fmt_num(fam_gtex_1e5["res_PP_H4"], 4), f"{fmt_num(v_fm['FAM13B']['gtex_haa_susie']['coloc_susie_raw']['max_PP_H4'], 4)} → {fmt_num(v_fm['FAM13B']['gtex_haa_susie']['coloc_susie_res']['max_PP_H4'], 4)}"],
    ["*HIVEP3*", "CTSN LAA (n = 62)", "10^(−6)", fmt_num(hiv_ctsn_1e6["raw_PP_H4"], 4), fmt_num(hiv_ctsn_1e6["res_PP_H4"], 4), "—"],
    ["*HIVEP3*", "CTSN LAA (n = 62)", "10^(−5)", fmt_num(hiv_ctsn_1e5["raw_PP_H4"], 4), fmt_num(hiv_ctsn_1e5["res_PP_H4"], 4), "0 eQTL credible sets"],
    ["*HIVEP3*", "GTEx v8 HAA (n = 372)", "10^(−5)", fmt_num(hiv_gtex_1e5["raw_PP_H4"], 4), fmt_num(hiv_gtex_1e5["res_PP_H4"], 4), "0 eQTL credible sets"],
]
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 8 | *FAM13B* and *HIVEP3* cis-eQTL prior sensitivity (coloc.abf) and multi-signal fine-mapping (coloc.susie) in CTSN LAA and GTEx v8 Heart Atrial Appendage.",
    ["Gene", "eQTL dataset", "*p*_{12} prior", "Raw AF PP.H4", "Residual AF PP.H4", "coloc.susie max PP.H4"],
    st8_rows,
    footnote="*FAM13B* replicates across priors, multi-signal SuSiE fine-mapping, and GTEx v8 HAA; *HIVEP3* is prior-sensitive and does not replicate in GTEx v8 HAA.",
    col_widths=[0.85, 1.45, 0.70, 0.95, 1.05, 1.55], font_size=7.8, keep_table_together=True
)

st9_rows = []
for _, r in ld_enr_df.iterrows():
    st9_rows.append([
        TISSUE_LABEL[r["tissue"]],
        str(int(r["tissue_n"])),
        STREAM_LABEL[r["gwas_stream"]],
        str(int(r["n_egenes_tested"])),
        f"{int(r['n_coloc_080'])} ({fmt_num(r['rate_coloc_080_pct'], 2)}%)",
        f"{int(r['n_coloc_050'])} ({fmt_num(r['rate_coloc_050_pct'], 2)}%)",
    ])
add_sci_three_line_table(
    sdoc,
    "Supplementary Table 9 | Seven-tissue GTEx v8 matched-locus colocalisation summary across 44 LD-independent loci.",
    ["GTEx v8 tissue", "*n*", "GWAS stream", "eGenes tested", "PP.H4 ≥ 0.80 (%)", "PP.H4 ≥ 0.50 (%)"],
    st9_rows,
    footnote="Cardiac versus metabolic/neural domain contrast for residual AF vs common adiposity: Fisher OR = 1.72 (*P* = 0.351) at PP.H4 ≥ 0.80; OR = 1.69 (*P* = 0.137) at PP.H4 ≥ 0.50.",
    col_widths=[1.85, 0.45, 1.15, 0.90, 1.10, 1.10], font_size=7.5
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
    "SNP", "CHR", "BP", "A1", "A2", "nearest_gene", "stat_stratum",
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
df_thresh_clean.columns = ["Proportion threshold (%)", "Loci at nominal P < 0.05", "Loci at BH FDR < 0.05", "Loci at P < 5e-8", "Genes at BH FDR < 0.05"]
add_excel_sheet(wb, "SD4_Threshold_Sensitivity", df_thresh_clean)

df_qsnp_clean = qsnp3_df[[
    "SNP", "gene", "Q_SNP", "Q_SNP_P",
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
df_ug_clean.columns = [str(c).replace("_", " ") for c in df_ug_clean.columns]
add_excel_sheet(wb, "SD6_userGWAS_Validation", df_ug_clean)

df_ct_clean = ld_enr_df.copy()
df_ct_clean["tissue"] = df_ct_clean["tissue"].map(lambda x: TISSUE_LABEL.get(x, x))
df_ct_clean["gwas_stream"] = df_ct_clean["gwas_stream"].map(lambda x: STREAM_LABEL.get(x, x))
df_ct_clean.columns = [
    "GTEx v8 tissue", "Tissue domain", "Tissue sample size", "GWAS stream", "eGenes tested",
    "Colocalisations (PP.H4 >= 0.80)", "Rate at PP.H4 >= 0.80 (%)",
    "Colocalisations (PP.H4 >= 0.50)", "Rate at PP.H4 >= 0.50 (%)",
    "Mean PP.H4", "Median PP.H4", "Top genes (PP.H4 >= 0.80)"
]
add_excel_sheet(wb, "SD7_7Tissue_GTEx_Coloc", df_ct_clean)

df_rawsub_clean = raw_vs_sub_df.copy()
df_rawsub_clean.columns = [
    "LAA cohort", "Ensembl gene ID", "Gene symbol", "Gene biotype", "Colocalisation status",
    "Raw AF max PP.H4", "Raw AF overlapping SNPs", "Raw AF lead SNP",
    "Residual AF max PP.H4", "Residual AF overlapping SNPs", "Residual AF lead SNP"
]
add_excel_sheet(wb, "SD8_LAA_Raw_vs_Residual", df_rawsub_clean)

df_drug_clean = drug_df.copy()
df_drug_clean.columns = [
    "Gene group", "Gene symbol", "Approved symbol", "Ensembl gene ID", "Approved name",
    "Replicated in Harbin LAA", "Evidence summary", "Small-molecule tractability",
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

xlsx_path = SUB / "Supplementary_Data.xlsx"
wb.save(xlsx_path)
scrub_ooxml_metadata(xlsx_path, author="Yongfeng Shi", title=f"Supplementary Data - {TITLE}")
print(f"Saved {xlsx_path.name} ({len(wb.sheetnames)} sheets)")

# ===========================================================================
# 4. BUILD 1-PAGE COVER LETTER DOCX + PDF
# ===========================================================================
cdoc = Document()
configure_doc(cdoc, line_numbers=False, page_numbers=False, margins=0.85)
add_rich_para(cdoc, "December 29, 2026", space_after=8, line_spacing=1.15, font_size=10.0)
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
    "Excess adiposity is one of the strongest modifiable risk factors for atrial fibrillation (AF), yet "
    "conventional case–control GWAS conflate genetic variants acting through systemic adiposity with "
    "variants acting directly on the atrial myocardium. Moreover, whether shared genetic liability reflects "
    "overall adipose mass or regional fat-depot partitioning has remained unresolved. In this study, we "
    "integrate six large-scale European anthropometric, bioimpedance, and MRI adipose-depot GWAS with "
    "non-overlapping European AF discovery and UK Biobank replication cohorts using Genomic Structural "
    "Equation Modelling, GWAS-by-subtraction, internal replication decomposition, multi-signal fine-mapping, "
    "and seven-tissue GTEx v8 plus human left atrial appendage (LAA) cis-eQTL colocalisation.",
    space_after=6, line_spacing=1.15, font_size=10.0
)
add_rich_para(
    cdoc,
    "Our work delivers three advances of broad interest to cardiovascular genetics and preventive medicine. "
    "First, we show that a common adiposity factor accounts for nearly seven percent of AF SNP heritability "
    "across discovery and UK Biobank cohorts, corroborated by a zero-UK Biobank BMI sensitivity dataset, "
    "whereas central and subcutaneous depots show no detectable difference and BMI-and-height-adjusted MRI "
    "depots contribute minimal additional genetic variance. Second, we isolate a residual AF component "
    "independent of modelled common adiposity that retains over ninety percent of AF heritability, replicates "
    "directionally across nearly all lead loci in UK Biobank internal decomposition, and maps variant-level "
    "heterogeneity across 427 AF loci with full uncertainty quantification. Third, subtracting common "
    "adiposity unmasks a cardiac-specific LAA cis-eQTL colocalisation at *FAM13B* that replicates in GTEx v8 "
    "Heart Atrial Appendage and under multi-signal SuSiE fine-mapping, aligning with recent experimental "
    "evidence linking reduced *FAM13B* expression to atrial arrhythmogenesis, while multi-tissue profiling "
    "provides a balanced view of shared cis-regulatory architecture across cardiac and metabolic tissues.",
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