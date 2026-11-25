"""Text sitting under pasted-in artwork: the defect class the other gates cannot see.

Found 2026-11-25 by eye in Fig 7: the RDKit structure in nearly every tile was rendered
over its own caption block, so bonds and highlighted atom markers printed on top of the
"-8.51 kcal/mol" text. Canvas width, printed point size, panel letters and off-canvas
text were all clean, so every existing gate passed a figure a reviewer would reject.

Two heuristics were tried first and both were wrong, and the reasons are worth keeping:

1. "fraction of a text box covered by filled paths" flagged 19 of 23 masters at 100%,
   because a label inside its own bar, a heatmap cell or an axis background is filled ink
   over text and is normal design.
2. "drawn line segments crossing the interior of the text box" missed Fig 7 entirely -
   its 20 structures are 20 embedded raster images and the page has exactly one vector
   path - while reporting 6,144 "collisions" on FigS4, a free-energy landscape whose
   contour lines legitimately sit under its title.

So the rule matches the actual mechanism: a figure injects external artwork as an image
(RDKit, a PyMOL/ChimeraX render, a photomicrograph) and that image box overlaps a text
box. Vector ink over text is a design judgement for a human; a raster pasted across a
caption is not.
"""
import glob
import os
import sys

import fitz

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGDIR = os.path.join(ROOT, "npj_submission", "figures")

# fraction of a text span's box that an image must cover before it is a collision
COVER = 0.20


def spans_of(page):
    out = []
    for blk in page.get_text("dict")["blocks"]:
        for ln in blk.get("lines", []):
            for sp in ln.get("spans", []):
                t = sp["text"].strip()
                if t:
                    out.append((fitz.Rect(sp["bbox"]), t))
    return out


def coverage(text_rect, imgs):
    """Largest single-image coverage of a text box, and which image."""
    area = max(text_rect.get_area(), 1e-6)
    best, who = 0.0, None
    for r in imgs:
        inter = text_rect & r
        if inter.is_empty:
            continue
        c = inter.get_area() / area
        if c > best:
            best, who = c, r
    return best, who


rows = []
for f in sorted(glob.glob(os.path.join(FIGDIR, "*.pdf")), key=os.path.basename):
    d = fitz.open(f)
    page = d[0]
    imgs = [fitz.Rect(im["bbox"]) for im in page.get_image_info()]
    hits = []
    for rect, txt in spans_of(page):
        if len(txt) <= 1:
            continue
        c, who = coverage(rect, imgs)
        if c >= COVER:
            hits.append((c, txt[:40]))
    d.close()
    rows.append((os.path.basename(f)[:-4], len(imgs), len(hits),
                 max(hits)[0] if hits else 0.0, max(hits)[1] if hits else ""))

print(f"{'master':44s} {'images':>7s} {'covered spans':>14s} {'worst':>7s}  text under artwork")
print("-" * 104)
for name, ni, n, worst, t in sorted(rows, key=lambda r: -r[2]):
    print(f"{name:44s}{ni:>7d}{n:>14d}{worst * 100:>6.0f}%  {t!r}")

flagged = [r for r in rows if r[2]]
print(f"\nthreshold: an embedded image covering >= {COVER:.0%} of a text span's box")
print(f"candidates to adjudicate by eye: {len(flagged)}/{len(rows)}")
for name, ni, n, worst, t in flagged:
    print(f"  {name:44s} {n:3d} spans, worst {worst * 100:.0f}%  e.g. {t!r}")

# Triage, not a gate. Adjudicated by eye on 2026-11-25:
#   Fig7  94 spans  REAL DEFECT - molecule rasters intrude on the caption block below
#   Fig4  25 spans  benign    - the image IS the evidence-matrix heatmap; the numbers are
#                               in-cell annotations, which is the intended design
#   Fig2   9 spans  benign    - direct labels placed on the UMAP raster, also intended
# Geometry cannot separate "text annotating an image" from "image intruding on text";
# the difference is semantic. So this reports candidates and a human decides, which is
# also the only way the vector-ink class (contours under titles, FigS4) gets judged.
print("\nThis is a TRIAGE report, not a pass/fail gate: text inside a raster heatmap or")
print("on an embedding is intended design, text under a molecule tile is a defect, and")
print("no geometric rule distinguishes them. Exit code is always 0.")
sys.exit(0)
