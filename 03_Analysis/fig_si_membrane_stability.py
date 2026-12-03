#!/usr/bin/env python3
"""S15_SMVT_membrane_MD_stability — old FigS18, read from the same analysis CSVs.

Time series over the 100 ns POPC-bilayer Na+-bound simulations for biotin
(carboxylate), phenobarbital (neutral) and 5-HTP (zwitterion):
(a) ligand heavy-atom RMSD, (b) protein Calpha RMSD, (c) bilayer thickness,
(d) minimum Na+-ligand distance.
"""
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
BASE = Path(r"D:\Researching\SMVT\SMVT_membrane_MD")
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"

ORDER = ["BIOTIN", "PHENOBARBITAL", "5HTP"]
STY = {"BIOTIN": (PALETTE["blue"], "-", "Biotin (carboxylate)"),
       "PHENOBARBITAL": (PALETTE["red"], "--", "Phenobarbital (neutral)"),
       "5HTP": (PALETTE["green"], "-.", "5-HTP (zwitterion)")}
PANELS = [("rmsd_ligand.csv", "Ligand heavy-atom RMSD (Å)", "a", None),
          ("rmsd_protein.csv", "Protein Cα RMSD (Å)", "b", None),
          ("membrane_thickness.csv", "Bilayer thickness (Å)", "c", None),
          ("na_ligand_dist.csv", "Min Na⁺–ligand distance (Å)", "d", "min")]


def load(name, f):
    return np.loadtxt(BASE / name / "analysis" / f, delimiter=",", skiprows=1)


fig, axes = plt.subplots(2, 2, figsize=(COLUMN, 112 * MM))
xmax = max(load(n, PANELS[0][0])[-1, 0] for n in ORDER) * 1.30
for pi, (ax, (f, ylab, letter, kind)) in enumerate(zip(axes.flat, PANELS)):
    ymin = ymax = None
    for n in ORDER:
        d = load(n, f)
        y = d[:, 1:].min(axis=1) if kind == "min" else d[:, 1]
        ymin = y.min() if ymin is None else min(ymin, y.min())
        ymax = y.max() if ymax is None else max(ymax, y.max())
        color, ls, label = STY[n]
        ax.plot(d[:, 0], y, color=color, ls=ls, lw=1.0)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(ylab)
    if letter == "c":  # bilayer thickness ~40 Å; 0-anchoring squashes the curves into a band
        pad = (ymax - ymin) * 0.10
        ax.set_ylim(ymin - pad, ymax + pad)
    else:
        ax.set_ylim(0, None)
    ax.grid(alpha=0.2)
    ax.set_xlim(left=0, right=xmax)
    add_panel_label(ax, letter, x=-0.11)

# one legend shared by all four panels (same three series throughout)
handles = [Line2D([], [], color=STY[n][0], ls=STY[n][1], lw=1.2, label=STY[n][2]) for n in ORDER]
fig.legend(handles=handles, loc="outside upper center", ncol=3,
           frameon=False, fontsize=7, columnspacing=1.2)

files = save_pub(fig, "FigS15_SMVT_membrane_MD_stability", outdir=OUT_FIGS, panels=4)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved S15")
