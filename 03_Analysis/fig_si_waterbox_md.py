#!/usr/bin/env python3
"""S7-S8 — water-box 100 ns MD diagnostics (free-energy landscape + DCCM).

  S7  PC1xPC2 free-energy landscapes     {c}_pca.npz
  S8  DCCM domain-blocked matrices       SMVT-MD-Analysis/{c}_dccm.npy

The per-residue decomposition (FigS4, fig_si_md_interaction_merged.py), H-bond +
contact overview (FigS5, fig_si_md_overview.py) and docked binding modes (FigS6,
fig_si_binding_modes_3x4.py) live in their own scripts now.

All values re-read from the analysis outputs; nothing hard-coded except the
compound set.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub

apply_style()
ANALYSIS = Path(r"D:\Researching\SMVT\MM-GBSA Analysis")
SMVT_MD = Path(r"D:\Researching\SMVT\SMVT-MD-Analysis")
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"


def ship(fig, stem, panels):
    files = save_pub(fig, stem, outdir=OUT_FIGS, panels=panels)
    for f in files:
        if f.endswith(".pdf"):
            shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
    plt.close(fig)
    print("saved:", stem, panels)


# ─────────────────────────────── S7 ────────────────────────────────
KT = 0.596
PCA4 = ["BIOTIN", "PHENOBARBITAL", "BISCF3", "RIBOFLAVIN"]
fig, axes = plt.subplots(2, 2, figsize=(COLUMN, 104 * MM))
LITE = {"BIOTIN": "Biotin (REF)", "PHENOBARBITAL": "Phenobarbital",
        "BISCF3": "BISCF3 (adamantane)", "RIBOFLAVIN": "Riboflavin"}
sm = None
for i, c in enumerate(PCA4):
    d = np.load(ANALYSIS / f"{c}_pca.npz")
    ax = axes[i // 2, i % 2]
    H, xe, ye = np.histogram2d(d["pc1"], d["pc2"], bins=(50, 50), density=True)
    H = gaussian_filter(H, sigma=1.0)
    H[H < 1e-12] = 1e-12
    FE = -KT * np.log(H)
    FE -= FE.min()
    X, Y = np.meshgrid((xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, indexing="ij")
    sm = ax.contourf(X, Y, FE.T, levels=np.arange(0, 7.5, 0.5), cmap="cividis", extend="max")
    ax.plot(d["pc1"][0], d["pc2"][0], marker="*", ls="none", ms=8, mfc="white",
            mec="k", mew=0.6, label="Start", clip_on=False)
    ax.plot(d["pc1"][-1], d["pc2"][-1], marker="D", ls="none", ms=5, mfc="none",
            mec="k", mew=0.8, label="End", clip_on=False)
    ax.set_xlabel(f"PC1 ({d['var_exp'][0] * 100:.0f}%)", fontsize=7.0)
    ax.set_ylabel(f"PC2 ({d['var_exp'][1] * 100:.0f}%)", fontsize=7.0)
    ax.set_title(LITE[c], fontsize=7.0)
    if i == 0:
        ax.legend(fontsize=7.0, loc="upper right")
fig.colorbar(sm, ax=axes, shrink=0.85, label="Free energy (kcal/mol)", pad=0.012)
ship(fig, "FigS7_SMVT_pc12_fel", 1)  # single plate: no panel letter

# ─────────────────────────────── S8 ────────────────────────────────
KEY = ["BIOTIN", "PHENOBARBITAL", "BISCF3", "RIBOFLAVIN"]
fig, axes = plt.subplots(2, 2, figsize=(COLUMN, 130 * MM))
im = None
for ax, c in zip(axes.flat, KEY):
    corr = np.load(SMVT_MD / f"{c}_dccm.npy")
    block = 50
    nb = corr.shape[0] // block
    blocked = np.array([[corr[bi * block:(bi + 1) * block, bj * block:(bj + 1) * block].mean()
                         for bj in range(nb)] for bi in range(nb)])
    im = ax.imshow(blocked, cmap="RdBu_r", vmin=-0.4, vmax=0.4, aspect="equal")
    ax.set_xlabel("Residue block (×50 aa)", fontsize=7.0)
    ax.set_ylabel("Residue block (×50 aa)", fontsize=7.0)
    # shared colour scale is kept so panels are comparable; the annotated blocked
    # range says where each panel's structure actually sits on that scale
    lo, hi = float(blocked.min()), float(blocked.max())
    note = f"blocks {lo:+.2f}…{hi:+.2f}" + (", no anti-correlated blocks" if lo > 0 else "")
    # one line ran ~185 pt against a ~190 pt panel slot, so a title always touched
    # its row neighbour and the pair read as a single string; reflowed over two lines
    ax.set_title(f"{c.title()}\n{note}", fontsize=7.0)
fig.colorbar(im, ax=axes, shrink=0.8, label="Pearson correlation", pad=0.02)
ship(fig, "FigS9_SMVT_dccm", 1)  # single plate: no panel letter
