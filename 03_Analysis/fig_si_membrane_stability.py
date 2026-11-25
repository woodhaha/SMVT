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
    for n in ORDER:
        d = load(n, f)
        y = d[:, 1:].min(axis=1) if kind == "min" else d[:, 1]
        color, ls, label = STY[n]
        ax.plot(d[:, 0], y, color=color, ls=ls, lw=1.0)
        if pi == 0:  # direct labels in panel a; dash style carries them through
            ax.annotate(label, (d[-1, 0], y[-1]), xytext=(2, -1), textcoords="offset points",
                        fontsize=5.8, color=color)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(ylab)
    ax.set_ylim(0, None)
    ax.grid(alpha=0.2)
    ax.set_xlim(left=0, right=xmax)
    add_panel_label(ax, letter, x=-0.11)

files = save_pub(fig, "FigS15_SMVT_membrane_MD_stability", outdir=OUT_FIGS, panels=4)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved S15")
