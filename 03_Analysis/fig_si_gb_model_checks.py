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
# These nine points sit on the identity line, so the offset direction matters more than
# its size. Along the diagonal ((3,3), (7.5,3.5)) the label always lands on the NEXT
# point: at 300 dpi that printed "BIO" as "B" and "IO". A white halo behind the label was
# tried and rejected - it whitened the markers themselves, which misrepresents the data.
# Perpendicular to y=x is empty canvas, so down-and-right clears every neighbour. One side
# only, though, stacks the labels into the point BELOW the neighbour along the line (that is
# how "ESK" lost its first two glyphs to HYD's marker), so alternate the perpendicular side.
for i, (c, xi, yi) in enumerate(zip(valid, a, b)):
    right = (i % 2 == 0)
    ax2.annotate(SHORT[c], (xi, yi), fontsize=5.5,
                 ha="left" if right else "right", va="top" if right else "bottom",
                 xytext=(5.5, -5.5) if right else (-5.5, 5.5), textcoords="offset points")
lim = [min(a.min(), b.min()) - 3, max(a.max(), b.max()) + 3]
ax2.plot(lim, lim, ls="--", color="gray", lw=0.8, alpha=0.7)
ax2.set_xlim(lim)
ax2.set_ylim(lim)
ax2.set_xlabel("GB(OBC1) ΔG (kcal/mol)")
ax2.set_ylabel("GB(OBC2) ΔG (kcal/mol)")
ax2.set_title(f"R²={r2:.3f}, Spearman ρ={rho:.3f} (P={p:.1e})", fontsize=7)
ax2.grid(alpha=0.2)
add_panel_label(ax2, "b", x=-0.10)
ax2.text(0.03, 0.97, "GB robustness check only (no MM-PBSA).\n"
                     f"RMS deviation {np.sqrt((dev ** 2).mean()):.1f} kcal/mol",
         transform=ax2.transAxes, fontsize=5.8, va="top", color="#444",
         bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#bbb", lw=0.4))

files = save_pub(fig, "FigS11_SMVT_mmgbsa_method_checks", outdir=OUT_FIGS, panels=2)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print(f"saved S11: rho={rho:.3f} r2={r2:.3f} rmsdev={np.sqrt((dev**2).mean()):.2f}")
