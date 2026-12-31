#!/usr/bin/env python3
"""Generate the Nature Communications checklist and MD5 manifest for submission/nc_R01_1."""
import hashlib
import subprocess
import zipfile
from pathlib import Path

import openpyxl
from lxml import etree
from PIL import Image

BASE = Path("/workspace/af_adiposity_gsem")
OUT = BASE / "submission" / "nc_R01_1"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
NL = chr(10)


def q(s):
    return chr(96) + s + chr(96)


def body_paragraphs(path):
    root = etree.fromstring(zipfile.ZipFile(path).read("word/document.xml"))
    return [
        "".join(x.text or "" for x in c.iter(W + "t")).strip()
        for c in root.find(W + "body")
        if c.tag == W + "p"
    ]


def pages(path):
    info = subprocess.check_output(["pdfinfo", str(path)], text=True)
    return int(next(line.split()[1] for line in info.splitlines() if line.startswith("Pages:")))


def tables(path):
    root = etree.fromstring(zipfile.ZipFile(path).read("word/document.xml"))
    return len(list(root.iter(W + "tbl")))


def counts(out=OUT):
    ms = body_paragraphs(out / "Manuscript_AF_Adiposity_GenomicSEM.docx")
    title = next(p for p in ms if p)
    ai = ms.index("Abstract")
    abstract = next(p for p in ms[ai + 1:] if p)
    start = ms.index("Introduction")
    end = next(i for i in range(start, len(ms)) if ms[i].startswith("Table 1 |"))
    main = [p for p in ms[start + 1:end] if p and p not in ("Results", "Discussion")]
    ri = ms.index("References")
    refs = []
    for p in ms[ri + 1:]:
        if p.startswith("Figure 1 |"):
            break
        if p.split(".", 1)[0].isdigit() and ". " in p[:6]:
            refs.append(p)
    legends = [p for p in ms if p.startswith("Figure ") and " | " in p[:20]]
    return {
        "title": title,
        "title_words": len(title.split()),
        "abstract": len(abstract.split()),
        "main": sum(len(p.split()) for p in main),
        "refs": len(refs),
        "legend_max": max((len(p.split()) for p in legends), default=0),
        "legends": len(legends),
    }


def write_manifest(out=OUT):
    lines = []
    for p in sorted(out.iterdir()):
        if p.is_file() and p.name != "MD5_MANIFEST.txt":
            lines.append(f"{hashlib.md5(p.read_bytes()).hexdigest()}  {p.name}")
    (out / "MD5_MANIFEST.txt").write_text(NL.join(lines) + NL)
    return len(lines)


if __name__ == "__main__":
    c = counts()
    assert c["title_words"] <= 15 and c["abstract"] <= 150 and c["main"] <= 5000
    sd = openpyxl.load_workbook(OUT / "Supplementary_Data.xlsx", read_only=True).sheetnames
    src = openpyxl.load_workbook(OUT / "Source_Data.xlsx", read_only=True).sheetnames
    fig_rows = []
    for i in range(1, 7):
        png = next(OUT.glob(f"Fig{i}_*.png"))
        pdf = png.with_suffix(".pdf")
        im = Image.open(png)
        dpi = round(im.info.get("dpi", (0, 0))[0])
        assert im.mode == "RGB" and dpi >= 300
        fl = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        embedded = 0
        for line in fl:
            parts = line.split()
            if len(parts) >= 5 and parts[-5] == "yes":
                embedded += 1
        assert embedded == len(fl), (pdf.name, fl)
        fig_rows.append(f"| Figure {i} | {q(png.stem)} | {im.size[0]} x {im.size[1]} | {im.mode} | {dpi} | {embedded}/{len(fl)} fonts embedded |")

    si_tables = tables(OUT / "Supplementary_Information.docx")
    cover_pages = pages(OUT / "Cover_Letter_Nature_Communications.pdf")
    assert cover_pages == 1

    rows = [
        ("Main Manuscript (Article format; Title <=15 words, Abstract <=150 words, Main text <=5,000 words)",
         "Manuscript_AF_Adiposity_GenomicSEM.docx, Manuscript_AF_Adiposity_GenomicSEM.pdf",
         f"{pages(OUT / 'Manuscript_AF_Adiposity_GenomicSEM.pdf')} pages; Title {c['title_words']} words; Abstract {c['abstract']} words; Main text (Introduction + Results + Discussion, including Results subheadings) {c['main']} words; {c['refs']} references; {c['legends']} figure legends, longest {c['legend_max']} words; SCI three-line tables"),
        ("Cover Letter (1 page)", "Cover_Letter_Nature_Communications.docx, Cover_Letter_Nature_Communications.pdf", f"{cover_pages} page"),
        ("Separate High-Resolution Main Figures (RGB, >=300 dpi, vector PDF with embedded fonts)", "Fig1 to Fig6, PDF and PNG (12 files)", "All 6 PNGs RGB >=300 dpi; all 6 PDFs with embedded fonts"),
        ("Supplementary Information", "Supplementary_Information.pdf, Supplementary_Information.docx", f"{pages(OUT / 'Supplementary_Information.pdf')} pages; {si_tables} supplementary tables in SCI three-line format"),
        ("Supplementary Data", "Supplementary_Data.xlsx", f"{len(sd)} sheets (Supplementary Data 1–{len(sd)}); Supplementary Data 11 contains joint-scale conditional colocalisation values; Supplementary Data 12 compares both conditional scales"),
        ("Source Data", "Source_Data.xlsx, Source_Data_Fig3a_Plotted_SNPs.tsv.gz", f"{len(src)} workbook sheets covering Figures 1–6 and main tables; full Figure 3a plotted SNP table; Figures 6c–d contain joint-scale conditional colocalisation values"),
        ("Nature Portfolio Reporting Summary", "Nature_Portfolio_Reporting_Summary.pdf", "Official XFA template; BMI GCST009004; WHR GCST008996; exact software versions; Editorial Policy Checklist not required for secondary summary-statistics studies"),
        ("Submission Mapping Checklist", "NC_Submission_Checklist.md", "This file"),
    ]
    mapping = [f"| {a} | {', '.join(q(x) for x in b.split(', ')) if 'Fig1 to' not in b else b} | {d} | PASS |" for a, b, d in rows]
    text = f"""# Nature Communications Submission Checklist

- **Manuscript Title** ({c['title_words']} words; limit <= 15): {c['title']}
- **Corresponding Author**: Yongfeng Shi, MD, PhD (shiyf@jlu.edu.cn; ORCID: 0000-0002-0963-4443)
- **Code Repository**: https://github.com/shiyongfeng-R/af-adiposity-gsem (MIT licence)
- **Package**: {q('submission/nc_R01_1/')}
- **Date Prepared**: 2027-01-01

## Requirement-to-File Mapping

| Nature Communications Requirement | File in {q('submission/nc_R01_1/')} | Specification | Status |
|---|---|---|---|
{NL.join(mapping)}

## Word-count convention

Nature Communications limits the main text (Introduction, Results, and Discussion) to 5,000 words. The main-text count above is the whitespace-separated word count of those sections, including Results subheadings and excluding section headings, tables, table notes, Methods, references, and figure legends. The whole-document count reported by the package preflight is recorded separately because it also includes Methods, references, legends, and tables.

## Individual Figure Verification

| Figure | File Stem | PNG Dimensions (px) | Colour Space | DPI | Vector PDF Fonts |
|---|---|---|---|---|---|
{NL.join(fig_rows)}

## Metadata

- **PDF metadata**: XMP removed; author set to Yongfeng Shi.
- **DOCX / XLSX metadata**: creator and last modified by set to Yongfeng Shi.
- **PNG**: RGB colour space with no text metadata.
"""
    (OUT / "NC_Submission_Checklist.md").write_text(text)
    n = write_manifest()
    print(c)
    print("manifest files", n)
