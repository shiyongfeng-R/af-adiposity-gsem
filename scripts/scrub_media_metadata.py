#!/usr/bin/env python3
from pathlib import Path
from PIL import Image
import pikepdf

for folder in [Path("/workspace/af_adiposity_gsem/figures/v3"), Path("/workspace/af_adiposity_gsem/submission/v3")]:
    for png in sorted(folder.glob("*.png")):
        im = Image.open(png)
        clean = Image.new(im.mode, im.size)
        clean.putdata(list(im.getdata()))
        clean.save(png, format="PNG", dpi=(300, 300))
    for pdf in sorted(folder.glob("*.pdf")):
        with pikepdf.open(pdf, allow_overwriting_input=True) as doc:
            if "/Metadata" in doc.Root:
                del doc.Root["/Metadata"]
            for k in list(doc.docinfo.keys()):
                del doc.docinfo[k]
            doc.docinfo["/Author"] = "Yongfeng Shi"
            doc.save(pdf, fix_metadata_version=False)
print("SCRUB_ALL_MEDIA_OK")
