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

fig = plt.figure(figsize=(COLUMN, 124 * MM))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.08], height_ratios=[3.4, 2.3])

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
# panel a is set_aspect("equal") so its axes bbox is inset within the gridspec
# cell; pin the label to the figure so it aligns with b (same top) and c (same
# left edge) instead of drifting with the inset axes.
fig.text(0.0072, 0.9915, "a", fontsize=8, fontweight="bold", va="top", ha="left",
         transform=fig.transFigure)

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

# ── (c) PDZ mechanism — three-part structural callout ────────────────────────
# C-terminal motif read off UniProt Q9Y289 (SMVT_SEQUENCE ends ...SSSTCILQETSL).
# Class I PDZ ligand x-S/T-x-Φ: Thr at P-2 is the Ser/Thr determinant, Leu at P0
# is the C-terminal hydrophobic Φ (the manuscript body/legend were corrected from
# "serine at -2" to "threonine at -2" to match this).
#
# Display method (deep-searched): the PDZ–peptide interface is best shown as a
# LIGPLOT-style contact map — the peptide residues wired by dashed lines to the
# three canonical recognition features of the PDZ fold (GLGF/carboxylate-binding
# loop, αB-His, hydrophobic P0 pocket; Doyle et al. Cell 1996, 1BE9). The 4-residue
# motif is drawn as x–S/T–x–Φ so the two determinants (P-2, P0) are unambiguous.
ax = fig.add_subplot(gs[1, :])
ax.axis("off")
ax.set_xlim(0, 12.6)
ax.set_ylim(0, 5.0)

navy = PALETTE["navy"]
blue = PALETTE["blue"]
gray = "#5a5a5a"
light = "#D9E6F5"
motif_fill = "#EAF2FB"

# section headers (short, non-duplicative)
for (hx, ht) in ((2.25, "C-terminal motif"),
                 (6.6, "PDZ-domain recognition"),
                 (10.6, "Apical retention → uptake")):
    ax.text(hx, 4.80, ht, ha="center", va="top", fontsize=7.5, fontweight="bold", color=navy)
for sx in (4.5, 8.7):
    ax.plot([sx, sx], [0.15, 4.68], color="#dcdcdc", lw=0.5, ls=(0, (2, 2)), zorder=0)

# ── Section 1 (left): full C-terminus + class-I motif (4 residues x-S/T-x-Φ) ──
ax.text(0.5, 4.30, "SLC5A6 C-terminus (Q9Y289)", ha="left", va="center",
        fontsize=6.5, fontweight="bold", color=navy)
ax.text(0.5, 3.70, "…SSSTCILQETSL", ha="left", va="center",
        fontsize=8, fontfamily="monospace", color="#333333")

# 4-residue motif E T S L (P-3..P0); T (P-2) and L (P0) are the determinants,
# E (P-3) and S (P-1) are the "x" positions.
res = [("E", 0, "x"), ("T", 1, "S/T"), ("S", 0, "x"), ("L", 1, "Φ")]
rpos = ["−3", "−2", "−1", "0"]
bx, by, bw, bh = 0.70, 2.00, 0.56, 0.72
gap = 0.16
for i, (aa, det, tag) in enumerate(res):
    x0 = bx + i * (bw + gap)
    cx = x0 + bw / 2
    ax.add_patch(FancyBboxPatch((x0, by), bw, bh, boxstyle="round,pad=0.04,rounding_size=0.06",
                                facecolor=blue if det else motif_fill,
                                edgecolor=blue, lw=0.9))
    ax.text(cx, by + bh / 2, aa, ha="center", va="center",
            fontsize=9, fontweight="bold", color="white" if det else navy)
    ax.text(cx, by - 0.30, rpos[i], ha="center", va="top", fontsize=6, color=gray)
    # callout above each box: S/T and Φ in blue (determinants), x in gray
    ax.text(cx, by + bh + 0.30, tag, ha="center", va="bottom",
            fontsize=6.5, fontweight="bold" if det else "normal",
            color=blue if det else gray)
# C-terminal carboxylate (the group the GLGF loop recognises)
ax.text(bx + 4 * (bw + gap) + 0.08, by + bh / 2, "-COOH", ha="left", va="center",
        fontsize=6.5, fontfamily="monospace", color="#333333")
# motif bracket spanning E..L only (the 4-residue class-I motif)
mx0 = bx - 0.10
mx1 = bx + 3 * (bw + gap) + bw + 0.10
my = by - 0.66
ax.plot([mx0, mx0, mx1, mx1], [my + 0.18, my, my, my + 0.18], color=blue, lw=0.9)
ax.text((mx0 + mx1) / 2, my - 0.24, "Class I PDZ ligand  x-S/T-x-Φ",
        ha="center", va="top", fontsize=6.5, color=blue)

# ── Section 2 (middle): PDZ domain + peptide, LIGPLOT-style contact map ──────
# PDZ domain body (β-sandwich) with a peptide-binding groove on its left edge.
ax.add_patch(FancyBboxPatch((6.1, 1.55), 2.2, 2.25, boxstyle="round,pad=0.05,rounding_size=0.12",
                            facecolor=light, edgecolor=navy, lw=1.0))
ax.add_patch(FancyBboxPatch((5.98, 2.45), 0.18, 0.50, boxstyle="round,pad=0.02",
                            facecolor="white", edgecolor=navy, lw=0.8))     # binding groove
ax.text(7.2, 1.22, "PDZD11 PDZ domain", ha="center", va="center",
        fontsize=6.5, fontweight="bold", color=navy)

# peptide as 4 residue boxes docking into the groove (extended β-strand)
pys, ph, pw, pg = 2.70, 0.30, 0.28, 0.04
for i, aa in enumerate(["E", "T", "S", "L"]):
    px = 4.30 + i * (pw + pg)
    det = aa in ("T", "L")
    ax.add_patch(FancyBboxPatch((px, pys - ph / 2), pw, ph, boxstyle="round,pad=0.02",
                                facecolor=blue if det else "white",
                                edgecolor=blue, lw=0.9))
    ax.text(px + pw / 2, pys, aa, ha="center", va="center",
            fontsize=6.5, fontweight="bold", color="white" if det else navy)
# three canonical contacts, wired to the peptide by dashed lines
# (line start names the peptide residue: T box → His, L box → pocket, the
# C-terminal carboxylate (C-terminus, right of L) → GLGF loop; no mid-line
# labels, they crowded the groove)
contacts = [
    (5.60, 2.80, 6.35, 3.42, "GLGF loop"),
    (4.76, 2.95, 6.35, 2.70, "His (αB)"),
    (5.40, 2.50, 6.35, 2.02, "hydrophobic\npocket"),
]
for (x0, y0, x1, y1, feat) in contacts:
    ax.plot([x0, x1], [y0, y1], color=blue, lw=0.8, ls=(0, (2, 2)), zorder=2)
    ax.add_patch(FancyBboxPatch((6.35, y1 - 0.24), 1.35, 0.48,
                                boxstyle="round,pad=0.02,rounding_size=0.05",
                                facecolor="white", edgecolor=blue, lw=0.8, zorder=3))
    ax.text(7.03, y1, feat, ha="center", va="center",
            fontsize=6, fontweight="bold", color=navy, zorder=4)

# ── Section 3 (right): apical retention → vectorial uptake ───────────────────
# Polarized-epithelium cross-section: luminal biotin/pantothenate are taken up
# through SMVT (not a side channel), which PDZD11 retains at the apical membrane.
ax.text(11.6, 4.44, "lumen", ha="center", va="center", fontsize=6.5,
        fontweight="bold", color=gray)

# apical membrane + microvilli
ax.plot([9.0, 12.3], [3.45, 3.45], color="#555555", lw=2.0)
for vx in np.linspace(9.2, 12.1, 6):
    ax.plot([vx, vx], [3.45, 3.72], color="#555555", lw=1.1)

# luminal substrate → SMVT: arrow points into the transporter top (substrate
# enters the carrier, not a side channel); release is the "intracellular" label
ax.text(11.35, 4.05, "biotin / pantothenate", ha="center", va="center",
        fontsize=6.5, color=blue)
ax.annotate("", xy=(11.35, 3.52), xytext=(11.35, 3.85),
            arrowprops=dict(arrowstyle="-|>", color=blue, lw=1.6))

# SMVT transporter in the membrane (top just under the lipid bilayer)
ax.add_patch(FancyBboxPatch((10.80, 2.55), 1.10, 0.88, boxstyle="round,pad=0.05,rounding_size=0.08",
                            facecolor=light, edgecolor=blue, lw=1.0))
ax.text(11.35, 2.99, "SLC5A6 (SMVT)", ha="center", va="center",
        fontsize=6.5, fontweight="bold", color=navy)

# PDZD11 tether below SMVT
ax.add_patch(Circle((11.35, 2.12), 0.15, facecolor=navy, edgecolor="white", lw=0.7, zorder=3))
ax.text(11.35, 1.70, "PDZD11", ha="center", va="top", fontsize=6, color=navy)
ax.plot([11.35, 11.35], [2.52, 2.30], color=navy, lw=0.9, ls=(0, (2, 2)))

ax.text(10.6, 1.42, "intracellular (uptake)", ha="center", va="top",
        fontsize=6.5, color=gray)

ax.text(0.35, 0.22, "motif: UniProt Q9Y289 C-terminus (…SSSTCILQETSL); "
        "interaction: Nabokina et al. 2011", fontsize=6.5, color="#555555")

add_panel_label(ax, "c")

written = save_pub(fig, STEM, outdir=FINAL, panels=3)
os.makedirs(NPJ, exist_ok=True)
shutil.copy(os.path.join(FINAL, STEM + ".pdf"), os.path.join(NPJ, STEM + ".pdf"))
plt.close(fig)
print("saved:", *written, sep="\n  ")
print("PDF copied to", NPJ)
