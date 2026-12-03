#!/usr/bin/env python3
"""S2_SMVT_family_SAR — chemical-family docking affinities (paper-figure restyle).

Data: 03_Analysis/outputs/screening_master_results.csv (one row per screened
compound, best Vina affinity). Biotin reference read from the same CSV, not
hard-coded.

2026-11-29 restyle v3 — align with the restrained house style (matches Fig1/3/5):
  * dropped the hit-zone background band, gridlines, and hatch fills that read as
    "dashboard"; the dashed -7.0 threshold + navy biotin line carry the references.
  * solid print-safe light tints + same-hue saturated edges (greyscale-safe without
    hatch — families are also x-labelled, so colour is never the only cue).
  * plain black/grey annotation text (no coloured labels); fonts at 7 pt.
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
from matplotlib.patches import Patch
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub

apply_style()
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"

df = pd.read_csv(Path(OUT_FIGS).parents[1] / "03_Analysis/outputs/screening_master_results.csv")
df["best_affinity"] = pd.to_numeric(df["best_affinity"], errors="coerce")
n_drop = int((~(df.best_affinity.notna() & (df.best_affinity < 0))).sum())
df = df[df.best_affinity.notna() & (df.best_affinity < 0)]
print(f"FigS2: dropped {n_drop} non-negative rows; kept {len(df)}")

fam = df.groupby("family").filter(lambda x: len(x) >= 3)
order = fam.groupby("family")["best_affinity"].median().sort_values().index
biotin_ref = float(df.loc[df.name.str.lower() == "biotin", "best_affinity"].max())

# family -> (fill tint, edge); tints are solid light (print-safe), edges carry the
# saturated semantic colour (green=native, orange=NSAID, blue=simple, grey=other)
FAM_STYLE = {
    "Biotin_analog":    ("#C7E6C7", PALETTE["green"]),   # native substrate
    "Fenamate":         ("#FBD2A8", PALETTE["orange"]),  # NSAID carboxylate
    "Profens":          ("#FBD2A8", PALETTE["orange"]),
    "Amino_acid":       ("#BBD3EC", PALETTE["blue"]),    # simple carboxylate
    "Carboxylic_acid":  ("#BBD3EC", PALETTE["blue"]),
    "Other":            ("#E0E0E0", PALETTE["gray"]),    # residual bin
}

groups = [fam[fam.family == f]["best_affinity"].to_numpy() for f in order]
labels = [f"{f.replace('_', ' ')}\n(n={int((fam.family == f).sum())})" for f in order]
lo = min(g.min() for g in groups)
Y_CAP = -2.5                      # clip 11 near-zero "Other" non-binders
n_clipped = int((fam.best_affinity > Y_CAP).sum())

fig, ax = plt.subplots(figsize=(COLUMN, 86 * MM))

bp = ax.boxplot(groups, tick_labels=labels, patch_artist=True, widths=0.62,
                showfliers=False,   # every compound is jittered below instead
                medianprops=dict(color="#222222", lw=1.4),
                whiskerprops=dict(lw=1.0, color="#333333"),
                capprops=dict(lw=1.0, color="#333333"))
for art, f in zip(bp["boxes"], order):
    fill, edge = FAM_STYLE[f]
    art.set(facecolor=fill, edgecolor=edge, lw=0.8)

# jittered dots: the residual bin lighter/sparser so it cannot smear into a wall
rng = np.random.default_rng(20261126)
for i, (f, g) in enumerate(zip(order, groups), start=1):
    sparse = f == "Other"
    ax.scatter(rng.uniform(i - 0.16, i + 0.16, len(g)), g,
               s=(2.8 if sparse else 5.0), linewidths=0.3, edgecolor="white",
               color="#444444", alpha=(0.32 if sparse else 0.65), zorder=4)

# references: dashed threshold + navy biotin line, single-line labels in the gutter
ax.axhline(-7.0, color="#222222", ls="--", lw=0.9, zorder=3)
ax.axhline(biotin_ref, color=PALETTE["blue"], ls=(0, (1, 1.5)), lw=1.1, zorder=3)
x_right = len(order) + 0.55
ax.text(x_right, -7.0 - 0.10, "hit threshold −7.0", ha="left", va="top",
        fontsize=7, color="#333333", zorder=5)
ax.text(x_right, biotin_ref + 0.10, f"biotin −{abs(biotin_ref):.2f}", ha="left", va="bottom",
        fontsize=7, color=PALETTE["blue"], zorder=5)

ax.set_ylabel("Vina ΔG (kcal/mol)")
ax.set_xlabel("Chemical family (≥3 screened compounds)")
ax.set_xlim(0.4, len(order) + 1.9)
ax.set_ylim(lo - 0.3, Y_CAP)
ax.tick_params(axis="x", labelsize=7)

ax.legend(handles=[
    Patch(fc="#C7E6C7", ec=PALETTE["green"],  label="biotin analog (native)"),
    Patch(fc="#FBD2A8", ec=PALETTE["orange"], label="NSAID carboxylate"),
    Patch(fc="#BBD3EC", ec=PALETTE["blue"],   label="simple carboxylate"),
    Patch(fc="#E0E0E0", ec=PALETTE["gray"],   label="other (residual)"),
], loc="upper left", fontsize=7, frameon=False, handlelength=1.2,
    handleheight=1.0, borderaxespad=0.3, labelspacing=0.5)

ax.text(x_right, Y_CAP - 0.15, f"{n_clipped} non-binders\n> −2.5 not shown",
        ha="left", va="top", fontsize=7, color="#333333", zorder=5, linespacing=1.2)

files = save_pub(fig, "FigS2_SMVT_family_SAR", outdir=OUT_FIGS, panels=1)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved:", [Path(f).name for f in files])
