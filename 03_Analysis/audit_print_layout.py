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
import sys

import fitz  # pymupdf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGDIR = os.path.join(ROOT, "npj_submission", "figures")
PDF = os.path.join(ROOT, "npj_submission", "npj_manuscript.pdf")

MM = 25.4 / 72


def measure_textwidth(path):
    """Widest vector/image extent over all pages = \\textwidth (figures fill it)."""
    d = fitz.open(path)
    fig = 0.0
    prose = 0.0
    for p in d:
        xs = [c for dr in p.get_drawings() for c in (dr["rect"].x0, dr["rect"].x1)]
        xs += [b for im in p.get_image_info() for b in (im["bbox"][0], im["bbox"][2])]
        if xs:
            fig = max(fig, (max(xs) - min(xs)) * MM)
        for blk in p.get_text("dict")["blocks"]:
            if blk.get("type") == 0:
                for ln in blk.get("lines", []):
                    if ln["spans"] and len(ln["spans"][0]["text"].strip()) > 60:
                        prose = max(prose, (ln["bbox"][2] - ln["bbox"][0]) * MM)
    d.close()
    return fig, prose


TW, prose_w = measure_textwidth(PDF)
print(f"measured \\textwidth = {TW:.1f} mm   (widest prose span {prose_w:.1f} mm)\n")

rows = []
for f in sorted(glob.glob(os.path.join(FIGDIR, "*.pdf"))):
    d = fitz.open(f)
    p = d[0]
    w = p.rect.width * MM
    h = p.rect.height * MM
    sizes = [sp["size"] for blk in p.get_text("dict")["blocks"]
             for ln in blk.get("lines", []) for sp in ln.get("spans", [])
             if sp["text"].strip()]
    d.close()
    if not sizes:
        continue
    mn = min(sizes)
    scale = TW / w
    rows.append(dict(name=os.path.basename(f), w=w, h=h, mn=mn, mx=max(sizes),
                     sc=scale, pp=mn * scale, ph=h * scale))

hdr = f"{'figure':44s}{'authW':>7}{'authPt':>8}{'scale':>7}{'printPt':>9}{'printH':>8}  issue"
print(hdr)
print("-" * len(hdr))
for r in rows:
    iss = []
    if r["pp"] < 5.0:
        iss.append(f"prints {r['pp']:.1f} pt < 5 pt floor")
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
sys.exit(1 if any(x < 5.0 for x in pp) else 0)
