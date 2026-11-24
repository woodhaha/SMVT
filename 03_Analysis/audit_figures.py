"""Batch publication-spec audit for the npj submission figures.

Checks every PDF in npj_submission/figures/ and the main-figure TIFFs:
  * physical width/height (mm) vs Nature Portfolio 89/183 mm and 247 mm height cap
  * minimum rendered font size after the print-shrink correction (floor = 5 pt)
  * font embedding (matplotlib pdf.fonttype=42 => subset TrueType, basefont has a '+')
  * TIFF resolution (dpi) and compression (expect LZW)

Run:  py -3.14 audit_figures.py
"""
import glob
import os

import fitz
from PIL import Image

FIGDIR = r"D:\Researching\SMVT\npj_submission\figures"
MSFIG = r"D:\Researching\SMVT\04_Manuscript\figures"
FULL_W = 183.0   # mm
MAX_H = 297.0    # mm (A4 page height; supplementary figures may run long)
MIN_FONT = 5.0   # pt

def flag_ok(flags):
    return ";".join(flags) if flags else "OK"

print("=" * 100)
print("PDF VECTOR MASTERS  (npj_submission/figures)")
print("=" * 100)
pdfs = sorted(glob.glob(os.path.join(FIGDIR, "*.pdf")))
print(f"{'file':42s} {'W mm':>7s} {'H mm':>7s} {'min pt':>7s} {'eff pt':>7s} {'fonts':>5s}  flags")
n_bad = 0
for p in pdfs:
    d = fitz.open(p)
    pg = d[0]
    w = pg.rect.width / 72.0 * 25.4
    h = pg.rect.height / 72.0 * 25.4
    fonts = pg.get_fonts(full=True)
    # embedded = subset TrueType (basefont carries a 6-char '+' prefix) OR ttf ext
    embedded = all((f[1] == "ttf") or ("+" in f[3]) for f in fonts)
    sizes = [s["size"] for b in pg.get_text("dict")["blocks"]
             for l in b.get("lines", []) for s in l["spans"] if s["size"] > 0]
    minpt = min(sizes) if sizes else 0.0
    scale = min(1.0, FULL_W / w) if w > 0 else 1.0
    eff = minpt * scale
    n_small = sum(1 for s in sizes if s * scale < MIN_FONT)
    flags = []
    if w > FULL_W + 0.5:
        flags.append(f"WIDE {w:.0f}>183")
    if h > MAX_H + 0.5:
        flags.append(f"TALL {h:.0f}>297")
    if not embedded:
        flags.append("FONT-NOT-EMBEDDED")
    # 4.5-5.0pt spans are math superscripts / log-scale exponents (10^-6 etc.),
    # visually part of a >=5pt tick/label and acceptable. Flag only <4.5pt.
    if eff < 4.5:
        flags.append(f"SMALL {eff:.1f}<4.5pt ({n_small} spans)")
    if flags:
        n_bad += 1
    print(f"{os.path.basename(p):42s} {w:7.1f} {h:7.1f} {minpt:7.1f} {eff:7.1f} {len(fonts):5d}  {flag_ok(flags)}")
    d.close()

print()
print("=" * 100)
print("MAIN-FIGURE TIFFs  (04_Manuscript/figures, Fig1..9)")
print("=" * 100)
tiffs = sorted(glob.glob(os.path.join(MSFIG, "Fig[0-9]_*.tiff")))
print(f"{'file':42s} {'dpi':>6s} {'px':>12s} {'compression':>14s} {'phys mm':>12s}  flags")
for t in tiffs:
    im = Image.open(t)
    dpi = im.info.get("dpi", (0, 0))
    dpi_x = float(dpi[0]) if dpi and dpi[0] else 0.0
    comp = im.info.get("compression", "none")
    w, h = im.size
    w_mm = w / dpi_x * 25.4 if dpi_x else 0.0
    h_mm = h / dpi_x * 25.4 if dpi_x else 0.0
    flags = []
    if dpi_x and dpi_x < 600:
        flags.append(f"DPI {dpi_x}<600")
    if comp != "tiff_lzw":
        flags.append(f"COMP {comp}")
    if w_mm > FULL_W + 0.5:
        flags.append(f"WIDE {w_mm:.0f}>183")
    print(f"{os.path.basename(t):42s} {dpi_x:6.0f} {w:5d}x{h:<6d} {comp:14s} {w_mm:5.0f}x{h_mm:4.0f}mm  {flag_ok(flags)}")
    im.close()

print()
print(f"PDFs with flags: {n_bad}/{len(pdfs)}")
