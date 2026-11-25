#!/usr/bin/env python3
"""S10_SMVT_cross_structure_docking — old FigS12, but scores recomputed.

The old script hard-coded a table that disagreed with the underlying docking
artefacts (biotin AF2 score and two others). Here:
  AF2   scores = mode 1 of MM-GBSA Analysis/<lig>_vina_log.txt (SMVT_receptor AF2)
  cryo  scores = first REMARK VINA RESULT of 05_PDB/validation/<lig>_vina2.pdbqt
                 (fallback _vina.pdbqt); receptor.pdbqt there is the 26va cryo-EM
                 structure (3,844 atoms, byte-count identical to 26va.pdb).
Pocket-residue overlap sets have no artefact behind them; the two lists from
_figS12_cross_structure.py are kept as the manuscript's record and the metrics
are recomputed from them.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
ANALYSIS = Path(r"D:\Researching\SMVT\MM-GBSA Analysis")
VALID = Path(r"D:\Researching\SMVT\05_PDB\validation")
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"

COMPS = ["NAFTAZONE", "PHENOBARBITAL", "ESKETAMINE", "FUROSEMIDE", "BIOTIN",
         "GABAPENTIN_ENACARBIL", "HYDROMORPHONE", "RIBOFLAVIN"]


def af2_score(c):
    for ln in open(ANALYSIS / f"{c}_vina_log.txt"):
        p = ln.split()
        if p and p[0] == "1" and len(p) > 1:
            try:
                return float(p[1])
            except ValueError:
                pass
    raise RuntimeError(f"no mode-1 score for {c}")


def cryo_score(c):
    for suffix in ("_vina2.pdbqt", "_vina.pdbqt"):
        fn = VALID / f"{c}{suffix}"
        if fn.exists():
            for l in open(fn, errors="ignore"):
                if l.startswith("REMARK VINA RESULT"):
                    return float(l.split()[3])
    raise RuntimeError(f"no cryo-EM pose for {c}")


af2 = {c: af2_score(c) for c in COMPS}
cryo = {c: cryo_score(c) for c in COMPS}
rank = lambda d: {c: i + 1 for i, c in enumerate(sorted(d, key=d.get))}  # most negative = 1
ra, rc = rank(af2), rank(cryo)
SHORT = {"NAFTAZONE": "Naftazone", "PHENOBARBITAL": "Phenobarbital", "ESKETAMINE": "Esketamine",
         "FUROSEMIDE": "Furosemide", "BIOTIN": "Biotin", "GABAPENTIN_ENACARBIL": "Gabapentin enac.",
         "HYDROMORPHONE": "Hydromorphone", "RIBOFLAVIN": "Riboflavin"}

pocket_af2 = {"PHE79", "PHE80", "TYR84", "GLU91", "PHE98", "LEU99", "ASN132", "ILE133",
              "LEU135", "ALA138", "ALA139", "SER213", "GLY214", "ILE217", "THR265",
              "MET267", "TYR271", "GLN276", "GLN277", "ALA299", "ALA300", "GLN301", "ILE501"}
pocket_cryo = {"PHE79", "PHE80", "TYR84", "GLU91", "PHE98", "LEU99", "ASN132", "LEU135",
               "ALA138", "ALA139", "GLY214", "ILE217", "THR265", "MET267", "TYR271",
               "GLN276", "GLN277", "ALA299", "GLN300", "GLN301", "ILE501"}
shared, only_a, only_c = pocket_af2 & pocket_cryo, pocket_af2 - pocket_cryo, pocket_cryo - pocket_af2
prec = len(shared) / (len(shared) + len(only_a))
rec = len(shared) / (len(shared) + len(only_c))
f1 = 2 * prec * rec / (prec + rec)

fig, (axv, axb) = plt.subplots(1, 2, figsize=(COLUMN, 84 * MM),
                               gridspec_kw={"width_ratios": [0.85, 1.3]})
# a: pocket overlap
axv.set_xlim(0, 10)
axv.set_ylim(0, 7)
axv.set_aspect("equal")
axv.axis("off")
axv.add_patch(Circle((3.8, 3.4), 2.1, fc=PALETTE["blue"], alpha=0.25, ec=PALETTE["blue"], lw=1.2))
axv.add_patch(Circle((6.2, 3.4), 2.1, fc=PALETTE["orange"], alpha=0.25, ec=PALETTE["orange"], lw=1.2))
axv.text(5.0, 3.4, f"{len(shared)}", ha="center", va="center", fontsize=9, fontweight="bold")
axv.text(2.3, 3.4, f"{len(only_a)}", ha="center", va="center", fontsize=8)
axv.text(7.7, 3.4, f"{len(only_c)}", ha="center", va="center", fontsize=8)
axv.text(1.4, 5.9, "AF2 pocket", ha="left", fontsize=6.5, color=PALETTE["blue"])
axv.text(8.6, 5.9, "Cryo-EM 26va", ha="right", fontsize=6.5, color=PALETTE["orange"])
axv.text(5.0, 0.5, f"Precision {prec:.0%}  ·  Recall {rec:.0%}  ·  F1 {f1:.0%}",
         ha="center", fontsize=6.5, fontweight="bold")
axv.set_title("Pocket-residue overlap", fontsize=7)
add_panel_label(axv, "a", x=-0.06)

# b: paired horizontal bars (8 vertical groups could not carry the names legibly)
order = sorted(COMPS, key=lambda c: cryo[c])
y = np.arange(len(order))[::-1]
w = 0.36
axb.barh(y + w / 2, [af2[c] for c in order], w, color=PALETTE["blue"], hatch="///",
         edgecolor="white", lw=0.3)
axb.barh(y - w / 2, [cryo[c] for c in order], w, color=PALETTE["orange"],
         edgecolor="white", lw=0.3)
# direct receptor labels at the shared zero end of the top pair (legend would
# sit on the longest bars); "26va" is the cryo-EM entry
axb.text(-0.25, y[0] + w / 2, "AF2", ha="right", va="center", fontsize=6,
         color="white", fontweight="bold")
axb.text(-0.25, y[0] - w / 2, "26va", ha="right", va="center", fontsize=6,
         color="white", fontweight="bold")
for yi, c in zip(y, order):
    axb.text(af2[c] - 0.15, yi + w / 2, f"#{ra[c]}", ha="right", va="center",
             fontsize=5.8, color="#222")
    axb.text(cryo[c] - 0.15, yi - w / 2, f"#{rc[c]}", ha="right", va="center",
             fontsize=5.8, color="#222")
axb.set_yticks(y)
axb.set_yticklabels([SHORT[c] for c in order], fontsize=6)
axb.set_xlabel("Vina score (kcal/mol)")
axb.set_xlim(-9.4, 0)
# receptor key is on the bars themselves; full clause ran to x=147.2 mm and
# clipped the cryo-EM wording off the 147.1 mm canvas
axb.set_title("In-bar number = rank on that receptor", fontsize=6.8)
axb.grid(axis="x", alpha=0.2)
add_panel_label(axb, "b", x=-0.10)

files = save_pub(fig, "FigS10_SMVT_cross_structure_docking", outdir=OUT_FIGS, panels=2)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved S10; F1=%.2f" % f1, "| af2:", af2, "| cryo:", cryo)
