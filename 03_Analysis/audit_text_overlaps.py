"""Measure the two visual-pass claim classes that are actually decidable from the PDF.

1. Text over text. Two spans whose boxes overlap substantially is a collision, and it is
   computable - FigS13's MESO/LGG/KIRP/SARC cluster and FigS11's "BIO" on its own marker
   are both this. No figure pipeline catches it today, which is why it took a human.
2. Colour as the only encoding. If a page contains a single stroke dash pattern, then any
   two-series distinction is being carried by hue alone, which the contract forbids.
   FigS15 is accused of exactly that; the dash inventory settles it.

Axis-range waste (a y axis to +15 or 0..40 for data in a narrow band) is NOT decided
here: it needs the source arrays, and the lane that owns each figure can measure it
better than a proxy on tick labels.
"""
import glob
import itertools
import os
import sys

import fitz

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGDIR = os.path.join(ROOT, "npj_submission", "figures")

# fraction of the smaller span covered before it counts. 0.30 was the shipped value and it
# hid 52 real collisions in FigS3 (long pathway labels at 21%), plus FigS13's three and
# Fig5's one; 0.10 is the new gate. Override with OVERLAP=0.05 to see near-touches as a
# triage question without lowering the shipped gate.
#
# Known limits of this check, so a clean run is not mistaken for a visual pass:
# - text over DATA is not measured here, only text over text; a label sitting on its own
#   marker (FigS11's "BIO") or on 3D bonds (FigS12) needs fig_style.overlay_collisions or
#   an eye. That is why the docstring's own FigS11 example reports 0 pairs from this file.
# - rotated text carries an axis-aligned bbox, which inflates its footprint and would
#   manufacture collisions. Measured on the current set: 0 of the pairs involve a rotated
#   line, so no correction is applied; if that ever changes, split by line["dir"] first.
OVERLAP = float(os.environ.get("OVERLAP", "0.10"))


def spans_of(page):
    out = []
    for blk in page.get_text("dict")["blocks"]:
        for ln in blk.get("lines", []):
            for sp in ln.get("spans", []):
                t = sp["text"].strip()
                if t and len(t) > 1:
                    out.append((fitz.Rect(sp["bbox"]), t))
    return out


def dash_inventory(page):
    kinds = {}
    for dr in page.get_drawings():
        d = dr.get("dashes")
        if d is None:
            continue
        solid = bool(dr.get("fill") is None and dr.get("color") is not None)
        if not solid:
            continue
        kinds[d] = kinds.get(d, 0) + 1
    return kinds


def overlaps(rects):
    bad = []
    for (r1, t1), (r2, t2) in itertools.combinations(rects, 2):
        inter = r1 & r2
        if inter.is_empty:
            continue
        smaller = min(r1.get_area(), r2.get_area())
        if smaller <= 0:
            continue
        f = inter.get_area() / smaller
        if f >= OVERLAP:
            bad.append((round(f, 2), t1[:22], t2[:22]))
    return bad


rows = []
for f in sorted(glob.glob(os.path.join(FIGDIR, "*.pdf")), key=os.path.basename):
    d = fitz.open(f)
    p = d[0]
    sp = spans_of(p)
    bad = overlaps(sp)
    dashes = dash_inventory(p)
    d.close()
    rows.append((os.path.basename(f)[:-4], len(bad), max(bad)[0] if bad else 0.0,
                 max(bad)[1:] if bad else (), len(dashes), sorted(dashes.values(), reverse=True)[:3]))

print(f"{'master':44s} {'colliding':>10s} {'worst':>7s} {'distinct dash patterns':>21s}  example pair")
print("-" * 118)
for name, n, worst, ex, ndash, counts in sorted(rows, key=lambda r: -r[1]):
    print(f"{name:44s}{n:>10d}{worst * 100:>6.0f}%{ndash:>21d}  {ex if ex else ''}")

print("\n" + "=" * 78)
collide = [r for r in rows if r[1]]
mono = [r for r in rows if r[4] <= 1]
print(f"masters with text-over-text: {len(collide)}/{len(rows)}")
for name, n, worst, ex, *_ in collide:
    print(f"  {name:44s} {n:3d} pairs, worst {worst * 100:.0f}%  {ex}")
print(f"\nmasters with <=1 stroke dash pattern (colour may be the only encoding): "
      f"{len(mono)}/{len(rows)}")
for name, n, worst, ex, ndash, counts in mono:
    print(f"  {name:44s} dash patterns={ndash}")
print("\nNote: <=1 dash pattern is a QUESTION, not a verdict - a figure with one series,")
print("or one that encodes by marker shape or direct labels, is fine. Adjudicate by eye.")
sys.exit(0)
