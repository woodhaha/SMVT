"""Adjudicate the visual pass's SI findings against measurements, before dispatching fixes.

Nine FIX verdicts came back for FigS1-S10. Some are layout, one (FigS9) is possibly a
data problem rather than a drawing problem, and one (FigS10) claims text runs off the
canvas - which the off-canvas gate says is not happening. Measure each before anyone
edits a figure.
"""
import os
import re
import sys

import fitz
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "npj_submission", "figures")
AN = os.path.join(ROOT, "03_Analysis", "outputs")


def page_items(name):
    d = fitz.open(os.path.join(FIG, name))
    p = d[0]
    items = []
    for blk in p.get_text("dict")["blocks"]:
        for ln in blk.get("lines", []):
            for sp in ln.get("spans", []):
                if sp["text"].strip():
                    items.append((fitz.Rect(sp["bbox"]), sp["text"].strip()))
    out = (p.rect, items)
    d.close()
    return out


print("=" * 78)
print("FigS10 - claim: panel b caption runs off the right canvas edge, truncated")
rect, items = page_items("FigS10_SMVT_cross_structure_docking.pdf")
right = rect.x1
off = [(t, round(r.x1 * 25.4 / 72, 1)) for r, t in items if r.x1 > right - 0.5]
print(f"  canvas right edge {right*25.4/72:.1f} mm; spans reaching it: {len(off)}")
for t, x in off[:4]:
    print(f"    x1={x} mm  {t[:70]!r}")
has_clause = any("cryo-EM" in t or "26va" in t for _, t in items)
print(f"  a cryo-EM/26va clause exists anywhere in the page text: {has_clause}")

print("\nFigS3 - claim: panel c row labels cut mid-word at the LEFT canvas edge")
rect, items = page_items("FigS3_SMVT_enrichment.pdf")
left = rect.x0
edge = [(t, round(r.x0 * 25.4 / 72, 2)) for r, t in items if r.x0 < left + 0.6]
print(f"  spans starting within 0.6 pt of the left edge: {len(edge)}")
for t, x in edge[:5]:
    print(f"    x0={x} mm  {t[:60]!r}")

print("\nFigS7 - claim: numeric y ticks but no y axis label / units")
rect, items = page_items("FigS7_SMVT_binding_modes.pdf")
labels = [t for _, t in items if re.search(r"\(.*\)|\bA\b|kcal|Å|distance", t) and len(t) < 40]
xl = [t for _, t in items if "X (" in t or "Y (" in t or "(Å)" in t]
print(f"  axis-label-like strings found: {xl[:6]}")
print(f"  total short strings: {len(labels)}; sample: {labels[:6]}")

print("\nFigS1 - claim: High/Low distinguished by colour only (solid red vs solid blue)")
rect, items = page_items("FigS1_SMVT_survival.pdf")
dash = [t for _, t in items if re.search(r"High|Low", t)]
print(f"  legend text items: {sorted(set(dash))[:8]}")
d = fitz.open(os.path.join(FIG, "FigS1_SMVT_survival.pdf"))
p = d[0]
styles = set()
for dr in p.get_drawings():
    if dr.get("dashes"):
        styles.add(dr["dashes"])
print(f"  distinct dash patterns used by stroked paths: {sorted(styles) if styles else 'NONE - all solid'}")
d.close()

print("\nFigS9 - claim: hydromorphone DCCM is a flat fill at the colorbar ceiling")
cands = [f for f in os.listdir(AN) if "dccm" in f.lower()] if os.path.isdir(AN) else []
print(f"  dccm arrays in 03_Analysis/outputs: {cands[:6]}")
for sub in (os.path.join(ROOT, "SMVT-MD-Analysis"), os.path.join(ROOT, "MM-GBSA Analysis")):
    hits = [os.path.join(dp, f) for dp, _, fs in os.walk(sub) for f in fs
            if "dccm" in f.lower() and f.endswith(".npy")] if os.path.isdir(sub) else []
    print(f"  {sub}: {len(hits)} .npy")
    for h in hits:
        if "ydromorphone" in os.path.basename(h) or "HYDROMORPHONE" in os.path.basename(h).upper():
            a = np.load(h)
            print(f"    {os.path.basename(h)} shape={a.shape} min={a.min():.3f} "
                  f"max={a.max():.3f} mean={a.mean():.3f} std={a.std():.4f} "
                  f"unique={len(np.unique(np.round(a,3)))}")
        elif len(hits) <= 10:
            a = np.load(h)
            print(f"    {os.path.basename(h):34s} min={a.min():.3f} max={a.max():.3f} std={a.std():.4f}")

print("\nFigS2 - claim: axis to +15 for 3 outliers compresses the boxes into 15% of height")
for f in ("docking_final/results.csv",):
    p2 = os.path.join(AN, f)
    if os.path.exists(p2):
        d2 = pd.read_csv(p2, low_memory=False)
        col = [c for c in d2.columns if "affin" in c.lower()]
        if col:
            v = d2[col[0]].dropna()
            print(f"  {f}: {len(v)} values, min {v.min():.2f}, max {v.max():.2f}, "
                  f"99th pct {v.quantile(0.99):.2f}")

print("\nFigS6 - claim: white cells are an undefined category (no-contact vs missing)")
print("  check the source matrix for NaN vs 0 encoding:")
for sub in (os.path.join(ROOT, "SMVT-MD-Analysis"), os.path.join(ROOT, "MM-GBSA Analysis")):
    hits = [os.path.join(dp, f) for dp, _, fs in os.walk(sub) for f in fs
            if "contact" in f.lower() and f.endswith((".npy", ".csv"))] if os.path.isdir(sub) else []
    for h in hits[:3]:
        try:
            a = np.load(h) if h.endswith(".npy") else pd.read_csv(h).to_numpy(dtype=float)
            nan = np.isnan(a).sum() if a.dtype.kind == "f" else 0
            print(f"    {os.path.basename(h):32s} shape={a.shape} NaN={nan} zeros={(a==0).sum()}")
        except Exception as e:
            print(f"    {os.path.basename(h)}: unreadable {type(e).__name__}")
