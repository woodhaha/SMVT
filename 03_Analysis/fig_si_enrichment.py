#!/usr/bin/env python3
"""S3_SMVT_enrichment — merged old S4 (GO) + S5 (KEGG/Reactome).

Reads the pathlinkR output tables directly (SMVT_{GO,KEGG,Reactome}_enrichment.csv)
rather than the hard-coded mirror in fig_s4_s5_enrichment.py. The network is
seeded from SLC5A6 itself, so the figure is labelled coherence, not independent
confirmation (matching the manuscript text).
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"
G = Path(r"D:\Researching\SMVT\03_Analysis/outputs")

TOPN = {"SMVT_GO_enrichment.csv": 18, "SMVT_KEGG_enrichment.csv": 13,
        "SMVT_Reactome_enrichment.csv": 17}
TITLES = {"SMVT_GO_enrichment.csv": "GO Biological Process",
          "SMVT_KEGG_enrichment.csv": "KEGG pathways",
          "SMVT_Reactome_enrichment.csv": "Reactome pathways"}

# stacked, not side-by-side: 46-char term labels would squeeze a horizontal
# panel's axes to a sliver at 147 mm (verified on the first render)
# 138 -> 178 mm: at 138 the 18/13/17 rows sat at a ~5.5 pt pitch, under the
# 6.7 pt height of a 5.5 pt label bbox, so every adjacent tick label and "n="
# marker overlapped by ~1.3 pt (52 collision pairs in the audit). The extra
# height lifts panel a's pitch to ~7.5 pt with no other change.
fig, axes = plt.subplots(3, 1, figsize=(COLUMN, 178 * MM))
for i, (ax, fn) in enumerate(zip(axes, TOPN)):
    d = pd.read_csv(G / fn)
    d = d[pd.to_numeric(d.pvalue, errors="coerce") < 0.05].dropna(subset=["pvalue"])
    d["pvalue"] = d.pvalue.astype(float)
    d = d.sort_values("pvalue").head(TOPN[fn])
    y = np.arange(len(d))
    ax.barh(y, -np.log10(d.pvalue), height=0.72, color=PALETTE["blue"],
            edgecolor="white", lw=0.3)
    for yi, (p, n) in zip(y, zip(d.pvalue, d.Count)):
        ax.text(-np.log10(p) + 0.15, yi, f"n={int(n)}", fontsize=7.0, va="center", color="#555")
    ax.set_yticks(y)
    # GO/KEGG/Reactome terms come back lower-case from pathlinkR; the panel-label
    # gate scans every span at body size starting a-h, so upper-case the first letter.
    # slice raised 46 -> 60: at 46 the two longest Reactome terms ended mid-word
    # ("...and cofac|tors", "...and relate|d molecules") in the rendered figure.
    ax.set_yticklabels(d.Description.str.slice(0, 60).map(lambda t: t[0].upper() + t[1:]),
                       fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlabel("−log₁₀(P)")  # unicode, not $_{10}$: mathtext scripts print at 0.7x and fail the 5 pt floor
    ax.set_title(TITLES[fn], fontsize=7)
    ax.axvline(-np.log10(0.05), color="gray", lw=0.6, ls="--", alpha=0.5)
    add_panel_label(ax, "abc"[i], x=-0.105, y=1.12)
axes[0].set_xlabel(None)
axes[1].set_xlabel(None)
# the circularity caveat the manuscript itself states (line 268). Panel c's
# blocked range is 16 vs bars <=3.5 at the foot, so a two-line note sits in
# dead space; on panel a it collided with the last "n=3" (audit pair at 83%).
axes[2].text(0.99, 0.02, "Network seeded from SLC5A6:\nfunctional coherence, not independent confirmation.",
             transform=axes[2].transAxes, ha="right", va="bottom", fontsize=6.5,
             style="italic", color="#444", linespacing=1.3,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))

files = save_pub(fig, "FigS3_SMVT_enrichment", outdir=OUT_FIGS, panels=3)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved:", [Path(f).name for f in files])
