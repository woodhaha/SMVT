#!/usr/bin/env python3
"""S2_SMVT_family_SAR — chemical-family docking affinities (was FigS3).

Data: 03_Analysis/outputs/screening_master_results.csv (one row per screened
compound, best Vina affinity). Biotin reference read from the same CSV, not
hard-coded.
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
from matplotlib.lines import Line2D
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"

df = pd.read_csv(Path(OUT_FIGS).parents[1] / "03_Analysis/outputs/screening_master_results.csv")
df["best_affinity"] = pd.to_numeric(df["best_affinity"], errors="coerce")
nn = df.best_affinity.dropna()
n_zero = int((nn == 0).sum())
n_pos = int((nn > 0).sum())
max_dropped = float(nn[nn >= 0].max()) if len(nn[nn >= 0]) else float("nan")
# failed dockings (Vina no-solution sentinel 0.000, positive/repulsive scores) are
# not affinities: they pinned the axis at +15.5 and squeezed the informative band.
df = df[df.best_affinity.notna() & (df.best_affinity < 0)]
print(f"FigS2: dropped {n_zero + n_pos} non-negative rows ({n_zero} no-solution "
      f"0.000 sentinels, {n_pos} positive, max {max_dropped:+.2f}); kept {len(df)}")
fam = df.groupby("family").filter(lambda x: len(x) >= 3)
order = fam.groupby("family")["best_affinity"].median().sort_values().index
biotin_ref = df.loc[df.name.str.lower() == "biotin", "best_affinity"].max()  # -6.762 (R1-R3)

fig, ax = plt.subplots(figsize=(COLUMN, 82 * MM))
bp = ax.boxplot([fam[fam.family == f]["best_affinity"].to_numpy() for f in order],
                tick_labels=[f"{f.replace('_', ' ')}\n(n={int((fam.family == f).sum())})" for f in order],
                patch_artist=True, widths=0.6,
                flierprops=dict(marker="o", ms=2.5, alpha=0.5, mfc=PALETTE["gray"], mec="none"),
                medianprops=dict(color=PALETTE["red"], lw=1.2),
                boxprops=dict(facecolor="#DCE6F1", edgecolor="k", lw=0.6),
                whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
ax.axhline(biotin_ref, color=PALETTE["green"], ls=":", lw=1.0)
ax.axhline(-7.0, color=PALETTE["gray"], ls="--", lw=0.9)
ax.set_ylabel("Vina ΔG (kcal/mol)")
ax.set_xlabel("Chemical family (≥3 screened compounds)")
# reference lines as a legend — inline labels collided with the right-most box
ax.legend(handles=[
    Line2D([], [], color=PALETTE["green"], ls=":", lw=1.2, label=f"Biotin {biotin_ref:.2f} kcal/mol"),
    Line2D([], [], color=PALETTE["gray"], ls="--", lw=1.0, label="Hit threshold −7.0 kcal/mol")],
    loc="upper left", ncol=2, fontsize=6.5)
ax.grid(axis="y", alpha=0.2)
ax.tick_params(axis="x", labelsize=6)

files = save_pub(fig, "FigS2_SMVT_family_SAR", outdir=OUT_FIGS, panels=1)  # single plate: no letter
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved:", [Path(f).name for f in files])
