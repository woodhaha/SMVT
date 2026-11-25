"""What the figures actually look like ON THE PAGE.

Two facts drive this, both measured rather than assumed:

1. Every figure enters the document as \\includegraphics[width=\\textwidth].
   So the printed size = authored size * (textwidth / authored width), and the
   printed font size scales with it.
2. \\textwidth in this sn-jnl build is NOT the 183 mm Nature double-column width
   the style module assumes. It is measured here from the compiled PDF as the
   widest vector extent (figures fill the column) and cross-checked against the
   widest prose span.

Report the printed result, because that is the only number an editor or reviewer
can see.
"""
import glob
import os
import re
import sys

import fitz  # pymupdf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGDIR = os.path.join(ROOT, "npj_submission", "figures")
PDF = os.path.join(ROOT, "npj_submission", "npj_manuscript.pdf")

MM = 25.4 / 72


# \\textwidth of the compiled sn-jnl build, measured 2026-11-24 by three independent
# routes that agree: widest placed figure extent 147.1 mm, widest prose block extent
# 146.6 mm, and the same 147.1 mm on the renumbered build once the one overflowing
# figure page is excluded. It is a CONSTANT here on purpose: deriving it from the
# compiled PDF is unreliable (overfull table rows inflate prose extents; matplotlib
# hatch/patch paths inflate vector extents past their clip), and an overflowing
# figure must never get to redefine the column it is measured against.
TW = 147.1


def column_consistency(path):
    """Cross-check the constant against the compiled PDF.

    Ink wider than the column is a per-figure defect (content clipped in print),
    not a wider column. Report those pages; only warn if the widest NON-overflowing
    figure page disagrees with the constant, which would mean the class changed.
    """
    d = fitz.open(path)
    widths = []
    for i, p in enumerate(d):
        xs = [c for dr in p.get_drawings() for c in (dr["rect"].x0, dr["rect"].x1)]
        if not xs:
            continue
        u = (max(xs) - min(xs)) * MM
        if u > 100:
            widths.append((u, i + 1))
    d.close()
    over = [(pg, u) for u, pg in widths if u > TW + 5]
    clean = [u for u, _ in widths if u <= TW + 5]
    top_clean = max(clean) if clean else 0.0
    return over, top_clean


over_pages, top_clean = column_consistency(PDF)
print(f"column = {TW:.1f} mm (constant; widest non-overflowing figure page "
      f"{top_clean:.1f} mm)")
if abs(top_clean - TW) > 3:
    print(f"WARNING widest clean figure page is {top_clean:.1f} mm, not {TW:.1f} mm - "
          f"the class geometry may have changed, re-measure before trusting flags")
for pg, u in over_pages:
    print(f"  page {pg}: unclipped path bbox spans {u:.1f} mm on a {TW:.1f} mm column. "
          f"This is normally matplotlib hatch/patch geometry running past its clip - "
          f"viewers clip it, so it is NOT automatically lost ink. Judge it with the "
          f"'text outside canvas' column below, which is the check that matters.")
print()

rows = []
for f in sorted(glob.glob(os.path.join(FIGDIR, "*.pdf"))):
    d = fitz.open(f)
    p = d[0]
    w = p.rect.width * MM
    h = p.rect.height * MM
    R = p.rect
    sizes = []
    texts = []
    outside = 0
    for blk in p.get_text("dict")["blocks"]:
        for ln in blk.get("lines", []):
            for sp in ln.get("spans", []):
                if not sp["text"].strip():
                    continue
                sizes.append(sp["size"])
                texts.append(sp["text"])
                b = sp["bbox"]
                if b[0] < R.x0 - 0.5 or b[2] > R.x1 + 0.5 or b[1] < R.y0 - 0.5 or b[3] > R.y1 + 0.5:
                    outside += 1
    d.close()
    if not sizes:
        continue
    mn = min(sizes)
    scale = TW / w
    text = " ".join(texts)
    rows.append(dict(name=os.path.basename(f), w=w, h=h, mn=mn, mx=max(sizes),
                     sc=scale, pp=mn * scale, ph=h * scale, outside=outside,
                     ascii_neg=len(re.findall(r"(?<![\w.])-(?=\d)", text)),
                     u2212=text.count("−")))

hdr = f"{'figure':44s}{'authW':>7}{'authPt':>8}{'scale':>7}{'printPt':>9}{'printH':>8}  issue"
print(hdr)
print("-" * len(hdr))
for r in rows:
    iss = []
    if r["pp"] < 5.0:
        iss.append(f"prints {r['pp']:.1f} pt < 5 pt floor")
    if r.get("outside"):
        iss.append(f"{r['outside']} text spans drawn OUTSIDE the canvas = lost in print")
    if r.get("ascii_neg") and r.get("u2212"):
        iss.append(f"mixes ASCII-hyphen negatives ({r['ascii_neg']}) with the Unicode "
                   f"minus ({r['u2212']})")
    elif r.get("ascii_neg"):
        iss.append(f"{r['ascii_neg']} negative numbers use the ASCII hyphen, not the "
                   f"Unicode minus used by tick labels")
    if r["ph"] > 220:
        iss.append(f"prints {r['ph']:.0f} mm tall")
    if abs(r["w"] - TW) > 6:
        iss.append(f"authored {r['w']:.0f} mm vs {TW:.0f} mm column ({r['sc']:.2f}x)")
    print(f"{r['name']:44s}{r['w']:7.1f}{r['mn']:8.1f}{r['sc']:7.3f}{r['pp']:9.1f}{r['ph']:8.0f}"
          f"  {'; '.join(iss) or 'ok'}")

pp = [r["pp"] for r in rows]
print("\n" + "=" * len(hdr))
print(f"printed type floor : {min(pp):.1f} -> {max(pp):.1f} pt   ({max(pp)/min(pp):.2f}x spread)")
print(f"below the 5 pt floor when printed : {sum(1 for x in pp if x < 5.0)}/{len(pp)}")
print(f"below the 6 pt floor when printed : {sum(1 for x in pp if x < 6.0)}/{len(pp)}")
print(f"authored off the {TW:.0f} mm column : {sum(1 for r in rows if abs(r['w']-TW) > 6)}/{len(rows)}")
lost = [(r['name'], r['outside']) for r in rows if r.get("outside")]
print(f"text drawn outside its own canvas : {len(lost)}/{len(rows)}"
      + ("" if not lost else "  " + ", ".join(f"{n}({k})" for n, k in lost)))
bad_minus = [(r['name'], r['ascii_neg']) for r in rows if r.get("ascii_neg")]
print(f"ASCII-hyphen negative numbers   : {len(bad_minus)}/{len(rows)}"
      + ("" if not bad_minus else "  " + ", ".join(f"{n}({k})" for n, k in bad_minus)))
sys.exit(1 if (any(x < 5.0 for x in pp) or lost or bad_minus) else 0)
