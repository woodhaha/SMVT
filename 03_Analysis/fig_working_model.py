"""Fig8 — Working model (closing schematic).

DEPRECATED (2026-11-26): Fig8 is now authored as
figures/Fig8_SMVT_working_model.drawio and exported via the draw.io CLI
(paper-workflow skill), not by this script. Do not re-run this script — it
regenerates the superseded matplotlib version. See the .drawio for the live source.

Moved out of visualize_tcga_nature.py (old Fig2 panel b) per
npj_submission/FIGURE_PLAN.md: a model belongs after the reader has seen the
evidence. Schematic only — the old expression bar panel duplicated Fig1 and is
dropped. Visually distinct from the data figures: rounded boxes, soft fills,
no axes/ticks, dashed arrows marking every link as proposed rather than measured.

Evidence tags cite the rebuilt main-figure numbers; the TCGA counts are read
from outputs/pancan_de.csv, not typed in.
"""
import os
import sys

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from fig_style import apply_style, PALETTE, save_pub, COLUMN

FIGDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")
apply_style()
# manual axes: savefig re-enables constrained layout from rcParams otherwise
matplotlib.rcParams["figure.constrained_layout.use"] = False

de = pd.read_csv(os.path.join(HERE, "outputs", "pancan_de.csv"))
n_up = int(((de.log2FC > 0) & (de.sig == "*")).sum())
n_dn = int(((de.log2FC < 0) & (de.sig == "*")).sum())
cp = pd.read_csv(os.path.join(ROOT, "02_Data", "HPA", "extract",
                              "cancer_cptac_axis.tsv"), sep="\t")
cp = cp[(cp.Gene == "ENSG00000138074") & (cp.pval_adj < 0.05)]
cp = cp.sort_values("logFC", ascending=False)
cptac_tag = "; ".join(f"{r.Cancer.replace(' AC', '').replace(' SQCC', ' SCC')} "
                      f"{r.logFC:+.2f}" for r in cp.itertuples())

fig = plt.figure(figsize=(COLUMN, 90 / 25.4), layout="none")  # manual axes
ax = fig.add_axes([0.01, 0.10, 0.98, 0.88])
ax.axis("off")

# No figure title and no panel letter on the canvas: single-plate figure,
# Nature style (the legend carries the title; a lone "a" reads as a missing "b").

boxes = [
    (0.87, "SLC5A6 (SMVT)\nNa⁺-dependent multivitamin transporter",
     PALETTE["blue"], "white"),
    (0.62, "Biotin & pantothenate uptake\nincreased in tumour epithelium",
     "#FDE0DD", "#333333"),
    (0.37, "Acetyl-CoA carboxylase (ACC)\nactivation", "#DEEBF7", "#333333"),
    (0.12, "FASN / de novo lipogenesis\nproliferation", "#E5F5E0", "#333333"),
]
for cy, txt, bg, fg in boxes:
    ax.add_patch(FancyBboxPatch((0.06, cy - 0.075), 0.52, 0.15,
                                boxstyle="round,pad=0.025", facecolor=bg,
                                edgecolor="#888888", linewidth=0.6,
                                transform=ax.transAxes))
    ax.text(0.32, cy, txt, transform=ax.transAxes, ha="center", va="center",
            fontsize=7, color=fg, fontweight="bold")

# dashed arrows: every step is a proposed link, not a measurement of this study.
# Plain plot lines + triangle head: ax.annotate arrows vanished from the raster
# backends in this manual-axes figure (same failure as the ax.text title).
for y_top, y_bot in [(0.765, 0.725), (0.515, 0.475), (0.265, 0.225)]:
    ax.plot([0.32, 0.32], [y_top, y_bot + 0.012], transform=ax.transAxes,
            color="#555555", linewidth=1.1, linestyle=(0, (2, 1.5)))
    ax.plot([0.32], [y_bot], transform=ax.transAxes, marker="v",
            markersize=3.5, color="#555555", linestyle="none")

# evidence tags, right column — only where the paper actually has evidence
tags = [
    (0.87, f"RNA up in {n_up}/21 TCGA types ({n_dn} down);\nCPTAC protein: {cptac_tag} (Fig. 1)"),
    (0.62, "tumour-epithelial localisation:\nsingle-cell + Visium HCC (Fig. 2)"),
    (0.37, "carboxyl-dependent ligand recognition;\nNa⁺ coupling allosteric in MD (Fig. 6)"),
    (0.12, "proposed downstream axis —\nnot measured in this study"),
]
for cy, txt in tags:
    ax.text(0.62, cy, txt, transform=ax.transAxes, ha="left", va="center",
            fontsize=6, color="#444444")
    ax.plot([0.585, 0.605], [cy, cy], transform=ax.transAxes,
            color="#AAAAAA", linewidth=0.6)

ax.text(0.0, -0.04, "Schematic. Dashed arrows mark proposed links; expression and "
        "localisation evidence are observational,\nand the downstream metabolic "
        "steps remain to be tested.", transform=ax.transAxes, fontsize=6,
        color="#666666", va="top", ha="left")

STEM = "Fig8_SMVT_working_model"
files = save_pub(fig, STEM, outdir=FIGDIR, panels=1)
os.makedirs(NPJDIR, exist_ok=True)
import shutil
shutil.copy(os.path.join(FIGDIR, STEM + ".pdf"), NPJDIR)
print("wrote:", [os.path.basename(f) for f in files],
      "+ PDF copied to npj_submission/figures")
plt.close(fig)
