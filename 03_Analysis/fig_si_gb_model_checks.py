#!/usr/bin/env python3
"""S11_SMVT_mmgbsa_method_checks — merged old S13 (GB models) + S14 (GB vs PB).

Both old figures compared GB(OBC1) with GB(OBC2); a true MM-PBSA arm never
existed (APBS unavailable), so the honest label is "GB model robustness check"
and the merged figure is two panels of one comparison. Data: obc1_results.json
and per-compound mmgbsa_results.json.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
ANALYSIS = Path(r"D:\Researching\SMVT\MM-GBSA Analysis")
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"

COMPS = ["NAFTAZONE", "BIOTIN", "ESKETAMINE", "FUROSEMIDE", "GABAPENTIN_ENACARBIL",
         "HYDROMORPHONE", "PHENOBARBITAL", "RIBOFLAVIN"]
SHORT = {"NAFTAZONE": "NAF", "BIOTIN": "BIO", "ESKETAMINE": "ESK", "FUROSEMIDE": "FUR",
         "GABAPENTIN_ENACARBIL": "GAB", "HYDROMORPHONE": "HYD", "PHENOBARBITAL": "PHE",
         "RIBOFLAVIN": "RIB"}
obc1 = json.load(open(ANALYSIS / "obc1_results.json"))
# OBC2 paired values come from docking_comparison.json — the record written by
# _compare_docking.py when OBC1 ran. The per-compound mmgbsa_results.json files
# have since been overwritten by a different water-box calculation (biotin is
# +47.7 there), which is NOT the run the OBC1 comparison used.
obc2 = {c: v["mmgbsa"] for c, v in json.load(open(ANALYSIS / "docking_comparison.json")).items()}
valid = [c for c in COMPS if c in obc1 and c in obc2]
a = np.array([obc1[c] for c in valid])
b = np.array([obc2[c] for c in valid])
rho, p = spearmanr(a, b)
r2 = np.corrcoef(a, b)[0, 1] ** 2
dev = b - a

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(COLUMN, 80 * MM))
x = np.arange(len(valid))
w = 0.34
ax1.bar(x - w / 2, a, w, color=PALETTE["blue"], edgecolor="white", lw=0.3, label="GB(OBC1)")
ax1.bar(x + w / 2, b, w, color=PALETTE["orange"], hatch="///", edgecolor="white",
        lw=0.3, label="GB(OBC2)")
ax1.axhline(0, color="k", lw=0.5)
ax1.set_xticks(x)
ax1.set_xticklabels([SHORT[c] for c in valid], fontsize=6)
ax1.set_ylabel("ΔG (kcal/mol)")
ax1.set_title("Per-compound ΔG by GB model", fontsize=7)
# headroom band above the highest bar (+6.4, FUR/OBC2): the legend sits fully
# over blank canvas, never over a bar (legends-over-data gate + explicit flag)
ax1.set_ylim(a.min() * 1.08, max(a.max(), b.max()) + 22)
ax1.legend(fontsize=6, loc="upper left", ncol=2)
ax1.grid(axis="y", alpha=0.2)
add_panel_label(ax1, "a", x=-0.10)

ax2.scatter(a, b, s=42, c=PALETTE["navy"], edgecolors="k", linewidths=0.4, zorder=5)
# Each label starts on its own point; where it ends up is settled below, once the scales
# are final. zorder 6 because the markers paint at 5 - a marker on top of a glyph is
# precisely how "ESK" printed as "K".
texts = [ax2.text(xi, yi, SHORT[c], fontsize=5.5, ha="center", va="center", zorder=6)
         for c, xi, yi in zip(valid, a, b)]
lim = [min(a.min(), b.min()) - 3, max(a.max(), b.max()) + 3]
ax2.plot(lim, lim, ls="--", color="gray", lw=0.8, alpha=0.7)
ax2.set_xlim(lim)
ax2.set_ylim(lim)
ax2.set_xlabel("GB(OBC1) ΔG (kcal/mol)")
ax2.set_ylabel("GB(OBC2) ΔG (kcal/mol)")
ax2.set_title(f"R²={r2:.3f}, Spearman ρ={rho:.3f} (P={p:.1e})", fontsize=7)
ax2.grid(alpha=0.2)
add_panel_label(ax2, "b", x=-0.10)
note = ax2.text(0.03, 0.97, "GB robustness check only (no MM-PBSA).\n"
                            f"RMS deviation {np.sqrt((dev ** 2).mean()):.1f} kcal/mol",
                transform=ax2.transAxes, fontsize=5.8, va="top", color="#444",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#bbb", lw=0.4))

# The eight labels are pushed apart AFTER the axis scales, ticks and note box are final, so
# the search optimises the geometry that actually prints (same ordering fix as FigS13). A
# fixed offset cannot work on points that lie on y=x a few points apart: along the diagonal
# the label lands on the NEXT point ((3,3) printed "BIO" as "B"), on one perpendicular side
# it stacks into the point below (that is how HYD's marker ate "ESK"). What changes here is
# position only - never type size, never the data. Each label is moved one at a time by the
# least translation that clears every obstacle, then clamped inside the axes so nothing can
# drift onto the tick labels. The obstacle set is the MARKERS plus the other labels plus the
# note box, because the defect is marker-over-glyph, which audit_text_overlaps cannot see
# (it reported 0 pairs while "ESK" was visibly eaten). A gutter is demanded, not mere
# non-touching: the PDF span box prints ~1 pt taller than matplotlib's text extent, so boxes
# that only touch here still print fused. Moving labels one by one is what makes it settle -
# simultaneous pairwise pushes cancel in the ESK-HYD-PHE triangle and never converge. A
# white halo behind the labels was tried and rejected: it whitened the markers themselves,
# which misrepresents the data.
fig.canvas.draw()
rend = fig.canvas.get_renderer()
abox = ax2.get_window_extent(rend)
GUTTER = 2.0
grow = lambda b: Bbox([[b.x0 - GUTTER, b.y0 - GUTTER], [b.x1 + GUTTER, b.y1 + GUTTER]])
# half-side of a marker in display px: s is an AREA in pt^2, so r = sqrt(s/pi)
r = (ax2.collections[0].get_sizes().max() / np.pi) ** 0.5 * fig.dpi / 72 + 0.5
obstacles = [grow(Bbox([[x - r, y - r], [x + r, y + r]]))
             for x, y in ax2.transData.transform(np.column_stack([a, b]))]
obstacles.append(grow(note.get_window_extent(rend)))
boxes = [t.get_window_extent(rend) for t in texts]
for _ in range(120):
    moved = False
    for k, t in enumerate(texts):
        tb = boxes[k]
        for _ in range(60):
            need = None
            for o in obstacles + [grow(x) for i, x in enumerate(boxes) if i != k]:
                ox, oy = min(tb.x1, o.x1) - max(tb.x0, o.x0), min(tb.y1, o.y1) - max(tb.y0, o.y0)
                if ox <= 0 or oy <= 0:
                    continue
                # four ways out of one box; a way the frame blocks is not a way - FUR sits
                # 3 units under the top edge, so its 2 px vertical escape only pins it half
                # inside its own marker and it must go sideways instead
                out = [(o.x1 - tb.x0 + 0.5, 0.0), (o.x0 - tb.x1 - 0.5, 0.0),
                       (0.0, o.y1 - tb.y0 + 0.5), (0.0, o.y0 - tb.y1 - 0.5)]
                free = [d for d in out if abox.x0 <= tb.x0 + d[0] and tb.x1 + d[0] <= abox.x1
                        and abox.y0 <= tb.y0 + d[1] and tb.y1 + d[1] <= abox.y1]
                for d in (free or out):
                    if need is None or abs(d[0]) + abs(d[1]) < abs(need[0]) + abs(need[1]):
                        need = d
            if need is None:
                break
            dx = min(max(need[0], abox.x0 - tb.x0), abox.x1 - tb.x1)
            dy = min(max(need[1], abox.y0 - tb.y0), abox.y1 - tb.y1)
            if not (dx or dy):
                break
            xy = ax2.transData.inverted().transform(
                ax2.transData.transform(t.get_position()) + (dx, dy))
            t.set_position(xy)
            tb = boxes[k] = t.get_window_extent(rend)
            moved = True
    if not moved:
        break
# residual touches that survived the clamp: markers, note box, other labels
clashes = sum(tb.overlaps(o) for i, tb in enumerate(boxes)
              for o in obstacles + boxes[:i] + boxes[i + 1:])

files = save_pub(fig, "FigS11_SMVT_mmgbsa_method_checks", outdir=OUT_FIGS, panels=2)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print(f"saved S11: rho={rho:.3f} r2={r2:.3f} rmsdev={np.sqrt((dev**2).mean()):.2f} "
      f"label_clashes={clashes}")
