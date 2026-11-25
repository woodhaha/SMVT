"""Fig4 (new main set): SLC5A6 PPI neighbourhood — one STRING call, one figure.

Contract: npj_submission/FIGURE_PLAN.md (2026-11-24). Merges the two outputs of
visualize_string_network.py (old Fig5 hub-and-spoke + old Fig6 evidence matrix):
  (a) hub-and-spoke network, direct-labelled nodes, PDZD11 (0.969) as the hero
  (b) per-partner evidence-channel matrix with in-cell scores + combined score
  (c) PDZ-binding-motif callout (mechanism, nabokina2011)
Dropped from old Fig5: the combined-score bar ladder (duplicates Table 3 and
panel b) — kept only panels carrying unique evidence.

Data: the STRING v12 (Homo sapiens, combined score >= 0.4) call recorded in
visualize_string_network.py (partners + evidence sub-scores from the STRING
JSON). Combined scores are STRING's own probabilistic combination, not a sum
of the channels, so they are carried as recorded, not recomputed.
Run with the pythoncore-3.14 runtime, NOT smvt-md.
"""
import os
import shutil
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig_style import apply_style, PALETTE, MM, COLUMN, save_pub, add_panel_label

apply_style()

ROOT = r"D:\Researching\SMVT"
FINAL = os.path.join(ROOT, r"04_Manuscript\figures")
NPJ = os.path.join(ROOT, r"npj_submission\figures")
STEM = "Fig4_SMVT_interaction_network"

# STRING v12 record (visualize_string_network.py): name, combined score, module
partners = [
    ("PDZD11",   0.969, "Anchor"),
    ("SLC5A7",   0.655, "SLC"),
    ("HLCS",     0.635, "Biotin"),
    ("SLC22A12", 0.631, "SLC"),
    ("SLC26A4",  0.578, "SLC"),
    ("BTD",      0.555, "Biotin"),
    ("SLC5A3",   0.511, "SLC"),
    ("SLC23A1",  0.493, "SLC"),
    ("DPH2",     0.471, "Other"),
    ("SLC19A2",  0.469, "SLC"),
]
evidence = {
    "PDZD11":   {"exp": 0.292, "db": 0.900, "txt": 0.609, "coe": 0.000},
    "SLC5A7":   {"exp": 0.000, "db": 0.000, "txt": 0.581, "coe": 0.000, "phy": 0.212},
    "HLCS":     {"exp": 0.000, "db": 0.000, "txt": 0.625, "coe": 0.067, "ngh": 0.042},
    "SLC22A12": {"exp": 0.045, "db": 0.000, "txt": 0.629, "coe": 0.042},
    "SLC26A4":  {"exp": 0.000, "db": 0.000, "txt": 0.574, "coe": 0.050},
    "BTD":      {"exp": 0.000, "db": 0.000, "txt": 0.551, "coe": 0.049},
    "SLC5A3":   {"exp": 0.137, "db": 0.000, "txt": 0.316, "coe": 0.054, "phy": 0.228},
    "SLC23A1":  {"exp": 0.000, "db": 0.000, "txt": 0.454, "coe": 0.110, "fus": 0.003},
    "DPH2":     {"exp": 0.000, "db": 0.000, "txt": 0.000, "coe": 0.471},
    "SLC19A2":  {"exp": 0.000, "db": 0.000, "txt": 0.459, "coe": 0.059},
}
CHANNELS = ["exp", "db", "txt", "coe", "phy", "ngh", "fus"]
CH_LABELS = ["Experimental", "Database", "Text mining", "Co-expression",
             "Co-occurrence", "Neighborhood", "Fusion"]
assert len(partners) == 10 and partners[0][1] == 0.969

fig = plt.figure(figsize=(COLUMN, 96 * MM))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.08], height_ratios=[3.4, 1])

# ── (a) hub-and-spoke, direct labels, no colour legend ───────────────────────
ax = fig.add_subplot(gs[0, 0])
ax.set_aspect("equal")
ax.axis("off")
ax.set_xlim(-4.5, 4.5)
ax.set_ylim(-4.6, 4.4)
R = 2.6
for i, (name, score, module) in enumerate(partners):
    th = np.pi / 2 - i * 2 * np.pi / len(partners)   # PDZD11 at 12 o'clock
    x, y = R * np.cos(th), R * np.sin(th)
    hero = name == "PDZD11"
    # blue = main/high: the hero is encoded by size, weight and position, not hue
    ax.plot([0, x], [0, y], color=PALETTE["blue"] if hero else PALETTE["gray"],
            lw=0.4 + 2.6 * score, alpha=0.95 if hero else 0.6, zorder=1,
            solid_capstyle="round")
    r = 0.40 if hero else 0.20 + 0.10 * (score - 0.45)
    ax.add_patch(Circle((x, y), r, facecolor=PALETTE["blue"],
                        edgecolor="white", lw=1.0, zorder=3))
    lr = R + r + 0.18
    lx, ly = lr * np.cos(th), lr * np.sin(th)
    ha = "left" if np.cos(th) > 0.35 else "right" if np.cos(th) < -0.35 else "center"
    va = "bottom" if np.sin(th) > 0.35 else "top" if np.sin(th) < -0.35 else "center"
    ax.text(lx, ly, f"{name}\n{score:.3f}", ha=ha, va=va,
            fontsize=7 if hero else 6.5, fontweight="bold" if hero else "normal",
            color=PALETTE["blue"] if hero else "#333333", zorder=4)
ax.add_patch(Circle((0, 0), 0.85, facecolor=PALETTE["navy"], edgecolor="white", lw=1.5, zorder=5))
ax.text(0, 0, "SLC5A6\n(SMVT)", ha="center", va="center", fontsize=7,
        color="white", fontweight="bold", zorder=6)
ax.text(0, -4.45, "STRING v12, combined score ≥ 0.4; edge width scales with score",
        ha="center", fontsize=6, color="#555555")
add_panel_label(ax, "a")

# ── (b) evidence-channel matrix, in-cell values (colour never sole encoding) ──
ax = fig.add_subplot(gs[0, 1])
mat = np.array([[evidence[n].get(ch, 0.0) for ch in CHANNELS] for n, _, _ in partners])
ax.imshow(mat, cmap="Blues", vmin=0, vmax=1, aspect="auto")
for i in range(len(partners)):
    for j in range(len(CHANNELS)):
        if mat[i, j] > 0:
            # 3 decimals below 0.01 so the 0.003 fusion score never reads as 0.00
            fmt = f"{mat[i, j]:.3f}" if mat[i, j] < 0.01 else f"{mat[i, j]:.2f}"
            ax.text(j, i, fmt, ha="center", va="center", fontsize=6,
                    color="white" if mat[i, j] > 0.55 else "#333333")
ax.set_yticks(range(len(partners)))
ax.set_yticklabels([n for n, _, _ in partners], fontsize=6.5)
ax.get_yticklabels()[0].set_fontweight("bold")
ax.get_yticklabels()[0].set_color(PALETTE["blue"])
ax.set_xticks(range(len(CHANNELS)))
# vertical: at 30 deg the rotated labels' boxes overlap their neighbours
# (audit_text_overlaps); at 90 deg the box width is the type height, well under
# the ~14 pt column pitch
ax.set_xticklabels(CH_LABELS, fontsize=6, rotation=90, ha="center", va="top")
for i, (n, score, _) in enumerate(partners):
    ax.text(len(CHANNELS) + 0.35, i, f"{score:.3f}", ha="center", va="center", fontsize=6,
            fontweight="bold", color=PALETTE["blue"] if n == "PDZD11" else "#333333")
ax.text(len(CHANNELS) + 0.35, -0.85, "Combined", ha="center", va="center",
        fontsize=6, fontweight="bold")
ax.set_xlim(-0.5, len(CHANNELS) + 0.9)
ax.set_ylim(len(partners) - 0.5, -1.3)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
add_panel_label(ax, "b")

# ── (c) PDZ mechanism callout — unique evidence, not a STRING rendering ──────
# C-terminal pentapeptide read off the UniProt Q9Y289 sequence stored in
# esm_pathogenicity_mc3.py (SMVT_SEQUENCE ends ...SSSTCILQETSL): class I PDZ
# ligand, S at -2 and L at -1. The tex's \texttt{SERTL} does not match this
# sequence; the figure ships the sequence-derived motif.
ax = fig.add_subplot(gs[1, :])
ax.axis("off")
ax.set_xlim(0, 10)
ax.set_ylim(0, 4.2)
ax.add_patch(FancyBboxPatch((0.25, 0.9), 4.6, 2.9, boxstyle="round,pad=0.08",
                            facecolor="white", edgecolor=PALETTE["navy"], lw=0.7))
ax.add_patch(FancyBboxPatch((5.45, 0.9), 4.3, 2.9, boxstyle="round,pad=0.08",
                            facecolor="white", edgecolor=PALETTE["blue"], lw=0.7))
ax.text(0.5, 3.35, "SLC5A6 C-terminus", fontsize=6.5, fontweight="bold", color=PALETTE["navy"])
ax.text(0.5, 2.45, "...Q-E-T-S-L-COOH", fontsize=6.5, color="#333333")
ax.text(0.5, 1.55, "Class I PDZ ligand (x-S/T-x-Φ)", fontsize=6, color="#333333")
ax.text(5.7, 3.35, "PDZD11", fontsize=6.5, fontweight="bold", color=PALETTE["blue"])
ax.text(5.7, 2.45, "PDZ-domain scaffold", fontsize=6, color="#333333")
ax.text(5.7, 1.55, "apical membrane retention", fontsize=6, color="#333333")
ax.annotate("", xy=(5.35, 2.4), xytext=(4.95, 2.4),
            arrowprops=dict(arrowstyle="<->", color="#333333", lw=1.0))
ax.text(0.25, 0.35, "motif: UniProt Q9Y289 C-terminus; interaction: nabokina2011",
        fontsize=6, color="#555555")
add_panel_label(ax, "c")

written = save_pub(fig, STEM, outdir=FINAL, panels=3)
os.makedirs(NPJ, exist_ok=True)
shutil.copy(os.path.join(FINAL, STEM + ".pdf"), os.path.join(NPJ, STEM + ".pdf"))
plt.close(fig)
print("saved:", *written, sep="\n  ")
print("PDF copied to", NPJ)
