#!/usr/bin/env python3
"""Capture software versions from files and command output that still exist."""
import gzip
import importlib.metadata
import json
import os
import platform
import re
import struct
import subprocess
import sys
from pathlib import Path

BASE = Path(os.environ.get("AF_GSEM_BASE", "/workspace/af_adiposity_gsem"))
RES = BASE / "results"
RLIB = BASE / "rlib"
APT_LOG = BASE / "logs" / "apt_r.log"
PLINK = Path(os.environ.get("PLINK_BIN", "/workspace/afdep_mr/gwas/tools_plink1.9/plink"))


def desc_fields(path: Path) -> dict:
    text = path.read_text(errors="replace")
    out = {}
    for key in ("Package", "Version", "Built"):
        m = re.search(rf"^{key}:\s*(.+)$", text, re.M)
        if m:
            out[key] = m.group(1).strip()
    return out


def rds_writer(path: Path) -> str:
    raw = path.read_bytes()[:32]
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.open(path, "rb").read(32)
    if raw[:2] != b"X\n":
        return ""
    _fmt, writer, _minimum = struct.unpack(">III", raw[2:14])
    return f"{writer // 65536}.{(writer // 256) % 256}.{writer % 256}"


def which(name: str) -> str:
    for d in os.environ.get("PATH", "").split(":"):
        p = Path(d) / name
        if p.is_file() and os.access(p, os.X_OK):
            return str(p)
    return ""


r_bin = which("R") or which("Rscript")
project_libs = {}
for desc in sorted(RLIB.glob("*/DESCRIPTION")):
    fields = desc_fields(desc)
    project_libs[fields.get("Package", desc.parent.name)] = {
        "Version": fields.get("Version", ""),
        "Built": fields.get("Built", ""),
        "description": str(desc),
    }

rds = {}
for p in sorted(RES.glob("*.rds")):
    rds[p.name] = rds_writer(p)

apt = {"log": str(APT_LOG), "packages": {}}
if APT_LOG.exists():
    text = APT_LOG.read_text(errors="replace")
    for pkg in ("r-base-core", "r-cran-data.table", "r-cran-ggplot2", "r-cran-patchwork", "r-cran-jsonlite"):
        hits = re.findall(rf"Unpacking {re.escape(pkg)} \(([^)]+)\)", text)
        apt["packages"][pkg] = hits[-1] if hits else ""

py = {"python": platform.python_version(), "executable": sys.executable, "packages": {}}
for pkg in ("numpy", "scipy", "pandas", "matplotlib", "openpyxl", "python-docx", "pikepdf", "Pillow"):
    try:
        py["packages"][pkg] = importlib.metadata.version(pkg)
    except importlib.metadata.PackageNotFoundError:
        py["packages"][pkg] = None

plink = ""
if PLINK.exists():
    plink = subprocess.check_output([str(PLINK), "--version"], text=True, stderr=subprocess.STDOUT).splitlines()[0].strip()

record = {
    "r_binary_on_path": r_bin,
    "r_binary_available": bool(r_bin),
    "project_rlib": project_libs,
    "rds_writer_version": rds,
    "apt_install_log": apt,
    "python": py,
    "plink": plink,
    "system_r_library_present": Path("/usr/lib/R/library").exists() or Path("/usr/lib/R/site-library").exists(),
}
out = RES / "nc_r01_1_software_versions.json"
out.write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps(record, indent=2))
