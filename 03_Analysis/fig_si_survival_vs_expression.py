#!/usr/bin/env python3
"""S13_SMVT_survival_vs_expression — old FigS16, same real inputs.

Scatter of Cox HR against median SLC5A6 expression (one point per cancer type
that has both), plus the expression distribution of the six FDR-significant
types versus the rest. Spearman and Mann-Whitney recomputed, not hard-coded.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.transforms import Bbox
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"
SMVT = Path(r"D:\Researching\SMVT")

surv = pd.read_csv(SMVT / "03_Analysis/outputs/pancan_survival_corrected.csv")
import json
expr = json.load(open(SMVT / "03_Analysis/data/slc5a6_by_cancer.json"))
rows = []
for _, r in surv.iterrows():
    c = r["cancer"]
    if c in expr:
        rows.append({"c": c, "med": float(np.median(expr[c])), "hr": r["hr"], "q": r["q"]})
df = pd.DataFrame(rows)
sig = df[df.q < 0.05]
nsig = df[df.q >= 0.05]
rho, prho = stats.spearmanr(df.med, df.hr)
mwu, pmwu = stats.mannwhitneyu(nsig.med, sig.med, alternative="two-sided")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(COLUMN, 84 * MM),
                               gridspec_kw={"width_ratios": [1.25, 1.0]})
ax1.scatter(nsig.med, nsig.hr, s=34, facecolor="white", edgecolor=PALETTE["gray"],
            linewidths=0.8, label=f"Not significant (n={len(nsig)})")
ax1.scatter(sig.med, sig.hr, s=48, marker="D", color=PALETTE["blue"], edgecolors="k",
            linewidths=0.4, label=f"FDR q < 0.05 (n={len(sig)})")
# every type gets a direct label; no type below 5 pt.
texts = [ax1.text(r.med + 0.025, r.hr * 1.02, r.c, fontsize=5.5, alpha=0.9,
                  va="bottom", ha="left")
         for _, r in df.iterrows()]
ax1.set_yscale("log")
# log minor ticks otherwise draw lone '0'/'1' glyphs at 0.7x the tick size (4.9 pt)
ax1.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax1.set_yticks([1, 2, 5])
fmt = matplotlib.ticker.ScalarFormatter()
fmt.set_scientific(False)
ax1.yaxis.set_major_formatter(fmt)
ax1.axhline(1, color="gray", ls="--", lw=0.8)
ax1.set_xlabel("Median SLC5A6 expression (log2 TPM)")
ax1.set_ylabel("Cox HR (log scale)")
ax1.set_title(f"ρ={rho:.2f}, P={prho:.2f}", fontsize=7)
ax1.legend(fontsize=5.5, loc="upper right")
ax1.grid(alpha=0.2)
# Direct labels get nudged apart after the axes are final. Nudging used to run before
# set_yscale("log") and the fixed y ticks, so it optimised a geometry that never printed
# and left STAD on a tick label and LGG on MESO/KIRP (audit_text_overlaps). Each label is
# moved - never shrunk, no type below 5 pt - one at a time, out of whatever it overlaps by
# the least distance, and clamped inside the axes so nothing can drift onto the ticks.
# Moving labels one by one (not all at once) is what makes it settle: simultaneous
# pairwise pushes cancel in the LGG-KIRP-MESO triangle and the loop never converged.
fig.canvas.draw()
rend = fig.canvas.get_renderer()
axb = ax1.get_window_extent(rend)
GUTTER = 2.0  # display px of clearance demanded, not just non-touching: the PDF span
              # box sits ~1 pt taller than matplotlib's text extent, so boxes that merely
              # touch in the figure still print overlapping.
grow = lambda b: Bbox([[b.x0 - GUTTER, b.y0 - GUTTER], [b.x1 + GUTTER, b.y1 + GUTTER]])
obstacles = [Bbox([[x - 2, y - 2], [x + 2, y + 2]])
             for x, y in (ax1.transData.transform((m, h)) for m, h in zip(df.med, df.hr))]
if (leg := ax1.get_legend()) is not None:
    obstacles.append(grow(leg.get_window_extent(rend)))
boxes = [t.get_window_extent(rend) for t in texts]
for _ in range(120):
    moved = False
    for k, t in enumerate(texts):
        b = boxes[k]
        for _ in range(60):
            need = None
            for o in obstacles + [grow(x) for i, x in enumerate(boxes) if i != k]:
                ox, oy = min(b.x1, o.x1) - max(b.x0, o.x0), min(b.y1, o.y1) - max(b.y0, o.y0)
                if ox <= 0 or oy <= 0:
                    continue
                d = ((ox + 0.5, 0.0) if b.x0 >= o.x0 else (-(ox + 0.5), 0.0)) if ox <= oy \
                    else ((0.0, oy + 0.5) if b.y0 >= o.y0 else (0.0, -(oy + 0.5)))
                if need is None or abs(d[0]) + abs(d[1]) < abs(need[0]) + abs(need[1]):
                    need = d
            if need is None:
                break
            # keep it on the plot; a label pinned at the frame stays overlapping rather
            # than escaping into the tick labels
            dx = min(max(need[0], axb.x0 - b.x0), axb.x1 - b.x1)
            dy = min(max(need[1], axb.y0 - b.y0), axb.y1 - b.y1)
            if not (dx or dy):
                break
            xy = ax1.transData.inverted().transform(
                ax1.transData.transform(t.get_position()) + (dx, dy))
            t.set_position(xy)
            b = boxes[k] = t.get_window_extent(rend)
            moved = True
    if not moved:
        break
add_panel_label(ax1, "a", x=-0.10)

parts = ax2.boxplot([nsig.med.to_numpy(), sig.med.to_numpy()],
                    tick_labels=[f"Not significant\n(n={len(nsig)})", f"q < 0.05\n(n={len(sig)})"],
                    patch_artist=True, widths=0.55)
for p, fc, ht in zip(parts["boxes"], [PALETTE["gray"], PALETTE["blue"]], ["", "xx"]):
    p.set_facecolor(fc)
    p.set_hatch(ht)
    p.set_edgecolor("k")
    p.set_linewidth(0.6)
rng = np.random.default_rng(0)
for xi, vals, fc, mk in [(1, nsig.med, PALETTE["gray"], "o"), (2, sig.med, PALETTE["blue"], "D")]:
    ax2.scatter(xi + rng.normal(0, 0.05, len(vals)), vals, s=26, marker=mk,
                facecolor=fc, edgecolor="k", linewidths=0.3, alpha=0.85)
ax2.set_ylabel("Median SLC5A6 expression (log2 TPM)")
ax2.set_title(f"Mann–Whitney P={pmwu:.3f}", fontsize=7)
ax2.grid(axis="y", alpha=0.2)
add_panel_label(ax2, "b", x=-0.14)

files = save_pub(fig, "FigS13_SMVT_survival_vs_expression", outdir=OUT_FIGS, panels=2)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print(f"saved S13: n={len(df)} types; sig med {sig.med.median():.2f} vs nsig {nsig.med.median():.2f}; "
      f"rho={rho:.3f} P={prho:.3f}; MWU P={pmwu:.4f}")
