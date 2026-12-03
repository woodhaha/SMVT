#!/usr/bin/env python3
"""S14_SMVT_HPA_detection_floor — panels b + c of old FigS24 (IHC tile strip and
MS quantification completeness). Panel a (CPTAC log2FC) moved to a main figure
owned elsewhere and is NOT reproduced here.

Data: Human Protein Atlas bulk TSVs subset in 02_Data/HPA/extract. HPA's
ordinal levels used verbatim. Honest-limitation figure: SLC5A6 sits at the MS
detection floor in normal tissue while the axis enzymes do not.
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
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
HPA = Path(r"D:\Researching\SMVT\02_Data\HPA\extract")
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"
SLC5A6 = "ENSG00000138074"
LEVELS = ["Not detected", "Low", "Medium", "High"]
LV_COL = {"Not detected": "#E9E9E9", "Low": "#9ECAE1",
          "Medium": PALETTE["blue"], "High": PALETTE["navy"]}

ihc = pd.read_csv(HPA / "normal_ihc_data_axis.tsv", sep="\t")
ms = pd.read_csv(HPA / "ms_tissue_axis.tsv", sep="\t")
ms["det"] = ms["Intensity"].notna()

s = ihc[ihc.Gene == SLC5A6].copy()
s["rank"] = s.Level.map({l: i for i, l in enumerate(LEVELS)})
best = s.loc[s.groupby("Tissue")["rank"].idxmax(), ["Tissue", "Level"]]
best = best.sort_values(["Level", "Tissue"],
                        key=lambda c: c.map({l: i for i, l in enumerate(LEVELS)})
                        if c.name == "Level" else c.str.lower(),
                        ascending=[False, True]).reset_index(drop=True)

fig, (axb, axc) = plt.subplots(2, 1, figsize=(COLUMN, 116 * MM),
                               gridspec_kw={"height_ratios": [1.0, 1.25]})
for i, r in enumerate(best.itertuples()):
    axb.bar(i, 1, color=LV_COL[r.Level], edgecolor="#7A7A7A", linewidth=0.35, width=0.92)
axb.set_xlim(-0.6, len(best) - 0.4)
axb.set_ylim(0, 1.30)
axb.set_yticks([0.5])
axb.set_yticklabels(["HPA level"])
axb.set_xticks(range(len(best)))
axb.set_xticklabels(best.Tissue.str.title(), rotation=90, fontsize=6, ha="center")
axb.tick_params(axis="x", length=0, pad=2.5)
for spine in axb.spines.values():
    spine.set_visible(False)
counts = {l: int((best.Level == l).sum()) for l in LEVELS}
axb.set_title("SLC5A6 normal-tissue IHC, best level per tissue (n=%d)\n"
              "Antibody HPA036958 (Reliability: Approved)"
              % len(best), fontsize=7)
axb.legend(handles=[Patch(facecolor=LV_COL[l], edgecolor="#7A7A7A",
                          label=f"{l} ({counts[l]})") for l in LEVELS],
           fontsize=6.5, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.06))
add_panel_label(axb, "a", x=-0.16)

tab = ms.groupby("Gene name")["det"].agg(["sum", "size"]).sort_values("sum")
y = np.arange(len(tab))
for yi, (g, r) in enumerate(tab.iterrows()):
    pct = r["sum"] / r["size"] * 100
    axc.barh(yi, pct, height=0.7,
             color=PALETTE["red"] if g == "SLC5A6" else PALETTE["gray"],
             hatch="xx" if g == "SLC5A6" else "", edgecolor="k", linewidth=0.4)
    if g == "SLC5A6":
        axc.text(2.0, yi, "0/20", va="center", fontsize=7,
                 color=PALETTE["red"], fontweight="bold")
    else:
        axc.text(pct - 1.5, yi, f"{int(r['sum'])}/{int(r['size'])}",
                 va="center", ha="right", fontsize=7, color="black")
axc.set_yticks(y)
axc.set_yticklabels(tab.index, fontsize=7)
# the 0/20 bar has no ink, so the identity must survive greyscale via the label itself
for yi, g in enumerate(tab.index):
    if g == "SLC5A6":
        axc.get_yticklabels()[yi].set_color(PALETTE["red"])
        axc.get_yticklabels()[yi].set_fontweight("bold")
axc.set_xlim(0, 100)
axc.set_xticks([0, 50, 100])
axc.set_xlabel("% of 20 tissues with a quantified MS value")
axc.set_title("MS detection floor: SLC5A6 never quantified while axis enzymes are (red = SLC5A6)",
              fontsize=7)
add_panel_label(axc, "b", x=-0.16)

files = save_pub(fig, "FigS14_SMVT_HPA_detection_floor", outdir=OUT_FIGS, panels=2)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved S14:", counts, "| MS:", {r.Index: f"{int(r.sum)}/{int(r.size)}" for r in tab.itertuples()})
