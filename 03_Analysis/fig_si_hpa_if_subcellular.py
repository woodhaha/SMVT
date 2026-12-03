#!/usr/bin/env python3
"""FigS24 — HPA immunofluorescence (ICC-IF) subcellular localization of SMVT
(SLC5A6): individual channels + merge. (a) SLC5A6 (green), (b) microtubules
(red), (c) nucleus/DAPI (blue), (d) merge. MCF-7, antibody HPA036958. The merged
HPA image stores SLC5A6 in the green channel, tubulin in red, DAPI in blue."""
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fig_style import apply_style, COLUMN, MM, save_pub

apply_style()

OUT = Path(r"D:\Researching\SMVT\04_Manuscript\figures")
STEM = "FigS24_SMVT_hpa_if_subcellular"
TMP = Path(r"D:\Researching\SMVT\03_Analysis\outputs\hpa_if")
FN = "1129_G5_1_blue_red_green.jpg"

UM_PER_PX = 0.0801276   # HPA IF image scale (from XML)
BAR_UM = 20.0

img = np.array(Image.open(TMP / FN).convert("RGB")).astype(float)
R, G, B = img[:, :, 0], img[:, :, 1], img[:, :, 2]


def channel(c, color):
    """Return an RGB image with a single channel shown in its colour."""
    out = np.zeros_like(img)
    out[:, :, {"green": 1, "red": 0, "blue": 2}[color]] = c
    return out.astype(np.uint8)


panels = [
    ("SLC5A6 (SMVT)", channel(G, "green"), "a"),
    ("Microtubules", channel(R, "red"), "b"),
    ("Nucleus (DAPI)", channel(B, "blue"), "c"),
    ("Merge", img.astype(np.uint8), "d"),
]

fig, axes = plt.subplots(2, 2, figsize=(COLUMN, COLUMN * 1.15))
fig.suptitle("SMVT (SLC5A6) Subcellular Localization (MCF-7) — Human Protein Atlas (HPA036958)",
             fontsize=9.5, fontweight="bold")

for ax, (title, im, letter) in zip(axes.ravel(), panels):
    ax.imshow(im)
    ax.set_xticks([])
    ax.set_yticks([])
    # thin frame around each panel (explicit "frame" box)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.6)
        spine.set_color("black")
    ax.set_title(title, fontsize=8.5, fontweight="bold", pad=6)
    # panel letter upper-left, inside the frame
    ax.text(0.05, 0.90, letter, transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="top", ha="left", color="black",
            bbox=dict(facecolor="white", edgecolor="none", pad=2), zorder=20)
    # scale bar (20 um), bottom-left, inside the frame
    frac = (BAR_UM / UM_PER_PX) / im.shape[1]
    ax.add_patch(plt.Rectangle((0.06, 0.07), frac, 0.02, transform=ax.transAxes,
                               facecolor="white", edgecolor="black", lw=0.6, zorder=20))
    # scale-bar label ABOVE the bar, inside the frame
    ax.text(0.06 + frac / 2, 0.115, f"{int(BAR_UM)} µm", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=7, fontweight="bold", color="white", zorder=21,
            bbox=dict(facecolor="black", edgecolor="none", pad=1.5, alpha=0.6))

save_pub(fig, str(OUT / STEM), strict=False)
print("saved", OUT / f"{STEM}.pdf")
