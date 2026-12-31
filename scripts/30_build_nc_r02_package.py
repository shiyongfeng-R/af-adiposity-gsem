#!/usr/bin/env python3
"""Build submission/nc_R02 from submission/nc_R01_1 without modifying earlier packages."""
import hashlib
import json
import shutil
import subprocess
import zipfile
from copy import deepcopy
from pathlib import Path

import openpyxl
from lxml import etree
from PIL import Image
import pikepdf

BASE = Path("/workspace/af_adiposity_gsem")
SRC = BASE / "submission" / "nc_R01_1"
OUT = BASE / "submission" / "nc_R02"
RES = BASE / "results"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
NSMAP_SKIP = None

PROTECTED = [SRC, BASE / "submission" / "nc_R01", BASE / "submission" / "nc_final", BASE / "submission" / "v3"]


def snapshot(folder):
    return {p.name: hashlib.md5(p.read_bytes()).hexdigest() for p in sorted(folder.iterdir()) if p.is_file()}


before = {str(p): snapshot(p) for p in PROTECTED}
if OUT.exists():
    shutil.rmtree(OUT)
shutil.copytree(SRC, OUT)

M = json.loads((RES / "nc_r02_locked_metrics.json").read_text())
Y = M["adjbmi_projection_interval"]["AF_Yuan"]["projection_95ci_pct"]
U = M["adjbmi_projection_interval"]["AF_UKB"]["projection_95ci_pct"]


def pct(x):
    return f"{x:.2f}"


Y_HI = pct(Y[1])
U_HI = pct(U[1])
assert Y_HI == "2.31" and U_HI == "3.70", (Y_HI, U_HI)


def paragraph_replace(paragraph, old, new):
    nodes = list(paragraph.iter(W + "t"))
    texts = [n.text or "" for n in nodes]
    full = "".join(texts)
    if old not in full:
        return 0
    # Replace from the end so earlier offsets remain valid.
    starts = []
    pos = 0
    while True:
        i = full.find(old, pos)
        if i < 0:
            break
        starts.append(i)
        pos = i + len(old)
    for start in reversed(starts):
        end = start + len(old)
        texts = [n.text or "" for n in nodes]
        cursor = 0
        inserted = False
        for node, text in zip(nodes, texts):
            n0, n1 = cursor, cursor + len(text)
            cursor = n1
            if n1 <= start or n0 >= end:
                continue
            left = text[: max(0, start - n0)]
            right = text[max(0, end - n0):] if end < n1 else ""
            if not inserted:
                node.text = left + new + right
                inserted = True
            else:
                node.text = left + right
            if node.text[:1].isspace() or node.text[-1:].isspace():
                node.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    return len(starts)


def replace_in_docx(path, replacements):
    zin = zipfile.ZipFile(path)
    root = etree.fromstring(zin.read("word/document.xml"))
    counts = {}
    paragraphs = list(root.iter(W + "p"))
    for old, new in replacements:
        n = 0
        for para in paragraphs:
            n += paragraph_replace(para, old, new)
        counts[old] = n
    missing = [old for old, n in counts.items() if n == 0]
    if missing:
        raise SystemExit(f"{path.name} missing replacements: {missing}")
    new_xml = etree.tostring(root, xml_declaration=True, encoding="UTF-8", standalone=True)
    tmp = path.with_suffix(".tmp.docx")
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = new_xml if item.filename == "word/document.xml" else zin.read(item.filename)
            zout.writestr(item, data)
    zin.close()
    tmp.replace(path)
    print(path.name, counts)


ms_repl = [
    ("with no detectable depot difference or adjusted-MRI excess", "with no evidence of a depot difference or adjusted-MRI excess"),
    ("Common adiposity explains shared AF genetic risk with no detectable depot difference", "Common adiposity explains shared AF genetic risk with no evidence of a depot difference"),
    ("our prespecified parsimonious one-factor model (M1)", "our parsimonious one-factor model (M1), chosen as a parsimonious benchmark,"),
    ("does not materially exceed BMI alone in aggregate variance explained", "did not demonstrate incremental variance explained over BMI alone"),
    (
        "test-inversion bounded 95% CI 0.00–1.55%; one-sided 95% upper bound 1.31%",
        f"conservative projection 95% CI 0.00–{Y_HI}%",
    ),
    (
        "bounded 95% CI 0.00–2.45%; one-sided 95% upper bound 2.06%",
        f"conservative projection 95% CI 0.00–{U_HI}%",
    ),
    ("inducing positive shared-error covariance (", "inducing a positive shared-error contribution ("),
    ("LD-independent loci", "LD-clumped loci"),
    (
        "First, a common adiposity factor explains 6.87% of discovery AF SNP heritability and 6.55% in UK Biobank, consistent with zero-UK Biobank BMI sensitivity (4.71%).",
        "First, a common adiposity factor explains 6.87% of discovery AF SNP heritability and 6.55% in UK Biobank, consistent with zero-UK Biobank BMI sensitivity (4.71%). The six-trait factor was not significantly better than same-input BMI alone (ΔR² = +0.62 and +0.99 percentage points; P = 0.166 and P = 0.114).",
    ),
    ("showed no detectable difference in discovery or UK Biobank", "showed no evidence of a difference in discovery or UK Biobank"),
    (f"bounded 95% CI 0.00–1.55%", f"conservative projection 95% CI 0.00–{Y_HI}%"),
    ("Although FAM13B is an established experimental AF effector gene—", "Although FAM13B is a gene with prior experimental evidence relevant to AF—"),
    ("3-df Wald P = 0.129; 95% CI 0.00–1.55%", f"3-df Wald P = 0.129; conservative projection 95% CI 0.00–{Y_HI}%"),
    ("3-df Wald P = 0.132; 95% CI 0.00–2.45%", f"3-df Wald P = 0.132; conservative projection 95% CI 0.00–{U_HI}%"),
    ("UK Biobank abdominal MRI VAT, ASAT, and GFAT (N ≤ 38,965) (N = 38,965)", "UK Biobank abdominal MRI VAT, ASAT, and GFAT (N ≤ 38,965)"),
    (", paired with non-central ", ", paired with conservative projection "),
    (
        "² test-inversion bounded 95% confidence intervals including zero. Same-input BMI-only versus M1 Δ",
        " confidence intervals for the joint R², obtained as the minimum and maximum of the R² quadratic form over the 95% confidence ellipsoid of the three adjusted-depot coefficients defined by the χ² distribution with 3 degrees of freedom, with the lower bound truncated at zero. Coverage was checked by simulation of 5,000 datasets for each of nine true-coefficient settings per cohort, including the null; the lowest achieved coverage was 95.24%. Same-input BMI-only versus M1 Δ",
    ),
    (
        "² uncertainty was estimated via 20,000 joint MVN draws from (",
        "² uncertainty was estimated by approximate joint MVN uncertainty from 20,000 draws from (",
    ),
    (
        "). Software versions:",
        "), using ULS-updated loadings and fixed DWLS weights and centred on the official Genomic SEM point difference. Software versions:",
    ),
    (
        "²)) after summary-level conditioning using 1000 Genomes European LD, rather than retained on the residual score scale or treated as individual-level joint-regression effects)",
        "²)), where β* = β − r(SE / SE_c)β_c is the residual-score conditioned estimate and SE is the original standard error, after summary-level conditioning using 1000 Genomes European LD, rather than retained on the residual score scale or treated as individual-level joint-regression effects; the conditioning SNP and SNPs with r² > 0.98 with that SNP were excluded, retaining 102 of 104 SNPs at FAM13B and 67 of 68 SNPs at HIVEP3)",
    ),
    ("Supplementary Data 1–11", "Supplementary Data 1–12"),
]

si_repl = [
    ("LD-independent loci", "LD-clumped loci"),
    ("M1 was prespecified as the parsimonious common-adiposity benchmark.", "M1 was chosen as the parsimonious common-adiposity benchmark."),
    (
        "* / (1 − ",
        "* / (1 − ",
    ),
    (
        "²)) rather than retained on the residual score scale or treated as individual-level joint-regression effects.",
        "²)), where β* = β − r(SE / SE_c)β_c is the residual-score conditioned estimate and SE is the original standard error, rather than retained on the residual score scale or treated as individual-level joint-regression effects. The conditioning SNP and SNPs with r² > 0.98 with that SNP were excluded, retaining 102 of 104 SNPs at FAM13B and 67 of 68 SNPs at HIVEP3.",
    ),
]
# The identity replacement is unnecessary; drop it.
si_repl = [x for x in si_repl if x[0] != x[1]]

cv_repl = [
    ("showing no detectable depot-specific divergence or excess variance", "showing no evidence of depot-specific divergence or excess variance"),
    ("remains unquantified.", "has not been jointly quantified for a six-trait factor against a same-input BMI benchmark in these cohorts."),
]

replace_in_docx(OUT / "Manuscript_AF_Adiposity_GenomicSEM.docx", ms_repl)
# Keep the abstract at its previous wording so it stays within 150 words.
replace_in_docx(
    OUT / "Manuscript_AF_Adiposity_GenomicSEM.docx",
    [("with no evidence of a depot difference or adjusted-MRI excess", "with no detectable depot difference or adjusted-MRI excess")],
)
replace_in_docx(OUT / "Supplementary_Information.docx", si_repl)
replace_in_docx(OUT / "Cover_Letter_Nature_Communications.docx", cv_repl)

# Source Data interval and Figure 3b columns
wb = openpyxl.load_workbook(OUT / "Source_Data.xlsx")
ws = wb["Table1_AdjMRI_3df_Wald"]
headers = [c.value for c in ws[1]]
print("adjmri headers", headers)
# replace interval columns
rename = {
    "Bounded 95% CI lower (%)": "Projection 95% CI lower (%)",
    "Bounded 95% CI upper (%)": "Projection 95% CI upper (%)",
}
for cell in ws[1]:
    if cell.value in rename:
        cell.value = rename[cell.value]
headers = [c.value for c in ws[1]]
lo_i = headers.index("Projection 95% CI lower (%)") + 1
hi_i = headers.index("Projection 95% CI upper (%)") + 1
# drop one-sided column if present
if "One-sided 95% upper (%)" in headers:
    ws.delete_cols(headers.index("One-sided 95% upper (%)") + 1)
    headers = [c.value for c in ws[1]]
    lo_i = headers.index("Projection 95% CI lower (%)") + 1
    hi_i = headers.index("Projection 95% CI upper (%)") + 1
for row in range(2, ws.max_row + 1):
    cohort = ws.cell(row, 1).value
    key = "AF_Yuan" if "Yuan" in str(cohort) or "Disc" in str(cohort) else "AF_UKB"
    vals = M["adjbmi_projection_interval"][key]["projection_95ci_pct"]
    ws.cell(row, lo_i).value = vals[0]
    ws.cell(row, hi_i).value = vals[1]
    print("source row", cohort, vals)

import pandas as pd
f3b = pd.read_csv(RES / "nc_r02_fig3b_266_plotted_leads.tsv", sep="\t")
ws = wb["Fig3b_UKB_266_ResLeads"]
# rewrite sheet
ws.delete_rows(1, ws.max_row)
for j, col in enumerate(f3b.columns, 1):
    ws.cell(1, j).value = col
for i, row in enumerate(f3b.itertuples(index=False), 2):
    for j, val in enumerate(row, 1):
        if pd.isna(val):
            ws.cell(i, j).value = None
        elif isinstance(val, (bool,)):
            ws.cell(i, j).value = bool(val)
        else:
            ws.cell(i, j).value = val.item() if hasattr(val, "item") else val
idx = wb["Fig3a_Plotted_Index"]
# append note if not present
note = "A stored P value of 0 denotes floating-point underflow, not a true P of zero; plotted −log10(P) is capped at 40."
found = False
for row in idx.iter_rows(values_only=True):
    if row and any(isinstance(v, str) and "underflow" in v for v in row):
        found = True
if not found:
    idx.append([note])
wb.save(OUT / "Source_Data.xlsx")

# Rename LD-independent column headers to LD-clumped
for book, sheet, coord in [
    ("Source_Data.xlsx", "Fig5a_7Tissue_Coloc", "C1"),
    ("Supplementary_Data.xlsx", "SD7_7Tissue_Unified_Coloc", "D1"),
]:
    book_path = OUT / book
    book_wb = openpyxl.load_workbook(book_path)
    cell = book_wb[sheet][coord]
    if cell.value and "LD-independent" in str(cell.value):
        cell.value = str(cell.value).replace("LD-independent", "LD-clumped")
    book_wb.save(book_path)


# redraw figure 3 into nc_R02
fig_src = (BASE / "scripts" / "23_redraw_fig3_nc_r01.py").read_text()
fig_src = fig_src.replace('OUT = BASE / "submission" / "nc_R01"', 'OUT = BASE / "submission" / "nc_R02"')
fig_src = fig_src.replace(
    "Residual AF independent of modelled common adiposity",
    "Residual AF not explained by modelled common adiposity",
)
fig_src = fig_src.replace(
    'ax1.set_xticklabels([str(c) if c <= 18 or c in (20, 22) else "" for c in chr_len["CHR"]], fontsize=7.5)',
    'ax1.set_xticklabels([str(c) for c in chr_len["CHR"]], fontsize=6.2, rotation=90)',
)
fig_src = fig_src.replace(
    'ax2.text(-0.055, 1.05, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="top")',
    'ax2.text(-0.005, 1.14, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="top")',
)
fig_src = fig_src.replace(
    'ax1.text(-0.055, 1.05, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="top")',
    'ax1.text(-0.005, 1.12, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="top")',
)
fig_script = BASE / "scripts" / "30_redraw_fig3_nc_r02.py"
fig_script.write_text(fig_src)
subprocess.run(["python3", str(fig_script)], check=True)

def scrub_pdf(path, title=None):
    with pikepdf.open(path, allow_overwriting_input=True) as doc:
        if "/Metadata" in doc.Root:
            del doc.Root["/Metadata"]
        for k in list(doc.docinfo.keys()):
            del doc.docinfo[k]
        doc.docinfo["/Author"] = "Yongfeng Shi"
        if title:
            doc.docinfo["/Title"] = title
        doc.save(path, fix_metadata_version=False)


def scrub_png(path):
    im = Image.open(path)
    im = im.convert("RGB")
    clean = Image.new("RGB", im.size)
    clean.putdata(list(im.get_flattened_data()) if hasattr(im, "get_flattened_data") else list(im.getdata()))
    clean.save(path, format="PNG", dpi=(300, 300))


scrub_pdf(OUT / "Fig3_GWAS_by_Subtraction_Miami.pdf")
scrub_png(OUT / "Fig3_GWAS_by_Subtraction_Miami.png")

# regenerate document PDFs
for stem in [
    "Manuscript_AF_Adiposity_GenomicSEM",
    "Supplementary_Information",
    "Cover_Letter_Nature_Communications",
]:
    subprocess.run(
        ["libreoffice", "--headless", "--convert-to", "pdf", "--outdir", str(OUT), str(OUT / f"{stem}.docx")],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    scrub_pdf(OUT / f"{stem}.pdf")

def scrub_xlsx(path, title):
    tmp = path.with_suffix(".tmp.xlsx")
    core = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
        'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
        'xmlns:dcmitype="http://purl.org/dc/dcmitype/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
        f"<dc:title>{title}</dc:title>"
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


scrub_xlsx(OUT / "Source_Data.xlsx", "Source Data")
scrub_xlsx(OUT / "Supplementary_Data.xlsx", "Supplementary Data")

after = {str(p): snapshot(p) for p in PROTECTED}
assert before == after, "protected package changed"
print("protected packages unchanged")
print("nc_R02 files", sorted(p.name for p in OUT.iterdir()))
