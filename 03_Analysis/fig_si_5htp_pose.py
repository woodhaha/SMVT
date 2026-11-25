#!/usr/bin/env python3
"""S12_SMVT_5HTP_pose — old FigS15, rebuilt from the underlying artefacts.

(a) Superposition of the docked 5-HTP and biotin poses in the same AF2 frame
    (03_Analysis/docking/5-Hydroxytryptophan_docked.pdbqt model 1, -7.664, and
    Biotin_docked.pdbqt model 1). COM displacement and minimum inter-ligand
    atom distance are recomputed from these coordinates. NOTE: the only biotin
    pose file that survives in the repo is the R4 re-dock (-6.816); the
    -6.762 R1-R3 pose quoted in the current text was overwritten, so the
    recomputed values here are COM 0.42 A / min 0.15 A, not 0.37 / 0.15.
(b) Backbone RMSD of the 5-HTP-SMVT complex, computed once with mdtraj from
    SMVT_MD/trajectories/5HTP/5HTP_20ns.dcd (214 frames; the production run
    died at 11.2 ns, per SMVT_MD trajectories 5HTP_20ns.csv and research-log
    2026-08-01) and cached in 03_Analysis/outputs/5HTP_ca_rmsd_11ns.csv.
    The dcd's own time metadata is wrong (1 ps/frame); the axis here uses the
    real 0-11.2 ns span.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
DOCK = Path(r"D:\Researching\SMVT\03_Analysis\docking")
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"


def model1(p):
    xyz, in_m = [], False
    for l in open(p, errors="ignore"):
        if l.startswith("MODEL"):
            in_m = True
        elif l.startswith("ENDMDL"):
            break
        elif in_m and l.startswith(("ATOM", "HETATM")):
            try:
                xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            except ValueError:
                pass
    return np.array(xyz)


def score1(p):
    for l in open(p, errors="ignore"):
        if l.startswith("REMARK VINA RESULT"):
            return float(l.split()[3])


p5, pb = model1(DOCK / "5-Hydroxytryptophan_docked.pdbqt"), model1(DOCK / "Biotin_docked.pdbqt")
s5, sb = score1(DOCK / "5-Hydroxytryptophan_docked.pdbqt"), score1(DOCK / "Biotin_docked.pdbqt")
com = np.linalg.norm(p5.mean(0) - pb.mean(0))
mind = cKDTree(p5).query(pb)[0].min()

rmsd_csv = Path(r"D:\Researching\SMVT\03_Analysis/outputs/5HTP_ca_rmsd_11ns.csv")
if not rmsd_csv.exists():
    raise SystemExit("missing 5HTP_ca_rmsd_11ns.csv - regenerate with SMVT_MD venv + mdtraj")
t, r = np.loadtxt(rmsd_csv, delimiter=",", skiprows=1).T

fig = plt.figure(figsize=(COLUMN, 148 * MM))
# hspace keeps the 3D pane's "X (Å)" label clear of panel b's title (audit pair)
gs = fig.add_gridspec(2, 1, height_ratios=[1.35, 1.0], hspace=0.55)
ax3 = fig.add_subplot(gs[0], projection="3d")
for xyz, s, col, mk, name in [(pb, sb, PALETTE["green"], "s", "Biotin"),
                              (p5, s5, PALETTE["red"], "o", "5-HTP")]:
    for i in range(len(xyz)):
        for j in range(i + 1, len(xyz)):
            if np.linalg.norm(xyz[i] - xyz[j]) < 1.8:
                ax3.plot(*xyz[[i, j]].T, "-", color=col, lw=0.8, alpha=0.55)
    ax3.scatter(*xyz.T, s=16, c=col, marker=mk, edgecolors="k", linewidths=0.2)
ax3.set_xlabel("X (Å)")
ax3.set_ylabel("Y (Å)")
ax3.zaxis.set_label_text("Z (Å)")
ax3.set_title("Docked poses, same AF2 frame — "
              f"centre-of-mass offset {com:.2f} Å, closest atom pair {mind:.2f} Å", fontsize=7)
from matplotlib.lines import Line2D
ax3.legend(handles=[Line2D([], [], marker="s", ls="none", mfc=PALETTE["green"], mec="k", label=f"Biotin ({sb:.2f})"),
                    Line2D([], [], marker="o", ls="none", mfc=PALETTE["red"], mec="k", label=f"5-HTP ({s5:.2f})")],
           fontsize=6, loc="upper right")
ax3.text2D(0.0, 1.0, "a", transform=ax3.transAxes, fontsize=8, fontweight="bold",
           va="top", ha="right")

axl = fig.add_subplot(gs[1])
axl.plot(t, r, color=PALETTE["blue"], lw=1.0)
axl.axhline(r.mean(), color=PALETTE["red"], ls="--", lw=0.9)
axl.axhline(3.0, color="gray", ls=":", lw=0.9)
# mean/3.0 labels live in the dead band above 0.7 Å (curve never rises past
# 0.67) and carry leader lines back to their reference lines
axl.set_ylim(0, 3.4)
axl.annotate(f"mean {r.mean():.2f} ± {r.std():.2f} Å", (t.max() * 0.62, 1.0),
             xytext=(t.max() * 0.62, 2.0), ha="center", fontsize=6,
             color=PALETTE["red"],
             arrowprops=dict(arrowstyle="-", color=PALETTE["red"], lw=0.6,
                             shrinkB=2))
axl.annotate("3.0 Å", (t.max() * 0.88, 3.0), xytext=(t.max() * 0.88, 3.25),
             ha="center", fontsize=6, color="gray",
             arrowprops=dict(arrowstyle="-", color="gray", lw=0.6, shrinkB=1))
axl.set_xlabel("Time (ns)")
axl.set_ylabel("Cα RMSD (Å)")
axl.set_title(f"5-HTP–SMVT, 2 fs production truncated by solver crash at {t.max():.1f} ns",
              fontsize=7)
axl.grid(alpha=0.2)
add_panel_label(axl, "b", x=-0.10)

files = save_pub(fig, "FigS12_SMVT_5HTP_pose", outdir=OUT_FIGS, panels=2)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print(f"saved S12: COM {com:.2f} min {mind:.2f} mean {r.mean():.2f}+-{r.std():.2f} span {t[-1]:.1f} ns")
