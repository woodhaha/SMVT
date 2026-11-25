"""Fig. 7 | Expanded-library chemotypes (main figure, npj SBA; restyle of old Fig9).

A compact 20-structure plate, grouped by chemotype (cage carboxylates first), with
direct Delta-G labels and no separate colour legend. It ADDS what Table 6 cannot show:
the scaffold geometry and the presence/placement of the transport-essential carboxyl
group (highlighted blue, counted per tile; 6 of 20 bear COOH).

Layout (fixed 2026-11-25 after a pixel-level review found structures printing over the
captions and names truncated):
  * each cell has an explicit DRAWING BOX (upper portion, axes y 0.52-0.99) and a
    reserved CAPTION BLOCK below it (y 0.0-0.46). The RDKit canvas is sized to the
    drawing box's own aspect ratio and the molecule is auto-fit by its longest
    dimension with an 8% margin, so the drawing cannot reach the caption y-range.
  * FULL compound names, wrapped onto up to three lines at 6 pt (measured with
    TextPath against the cell width) — no ellipsis.
  * carboxyl blue highlight + per-tile COOH count kept; chemotype grouping kept.

Data: docking_final/hits20_for_fig.json (name, dG, chemotype, smiles); dG == Table 6.
The empty-SMILES "tricyclic amine" is recovered from data/combined_candidates.csv via
its InChIKey matched through docking_final/results.csv.

Runtime: pythoncore-3.14-64. fig_style only; 147.1 mm canvas; printed type >= 6 pt;
panels=1 (single plate, no panel letter). Manual grid (constrained_layout off).
"""
import io
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties
from PIL import Image
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from fig_style import apply_style, PALETTE, COLUMN, save_pub

apply_style()
matplotlib.rcParams["figure.constrained_layout.use"] = False  # manual 20-tile grid
OUTDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")
SRC = os.path.join(ROOT, "03_Analysis", "outputs", "docking_final", "hits20_for_fig.json")

GROUP_ORDER = ["adamantane COOH", "diamondoid COOH", "adamantane",
               "barbiturate", "glutarimide", "aldose-reductase inh.",
               "NMDA antagonist", "tricyclic amine", "sesquiterpene", "alkaloid",
               "oxindole", "guanidine", "cyclic carbonate", "nitroindole COOH",
               "benzotriazole"]
COOH_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,OX1-]")
FP_NAME = FontProperties(family="Arial", size=6, weight="bold")
FP_INFO = FontProperties(family="Arial", size=6)

# cell fractions: drawing box above, caption block below (no overlap by construction)
DRAW_X0, DRAW_X1 = 0.03, 0.97
DRAW_Y0, DRAW_Y1 = 0.52, 0.99
NAME_Y = [0.46, 0.38, 0.30]   # up to 3 wrapped name lines (va=top)
DG_Y, CT_Y, COOH_Y = 0.22, 0.14, 0.06


def recover_smiles(hits):
    res = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs", "docking_final",
                                   "results.csv"))
    lib = pd.read_csv(os.path.join(ROOT, "03_Analysis", "data",
                                   "combined_candidates.csv"))
    lib_by_key = dict(zip(lib["name"].astype(str), lib["smiles"].astype(str)))
    for h in hits:
        if h.get("smiles"):
            continue
        row = res[(res["best_affinity"] - float(h["dG"])).abs() < 0.002]
        if len(row):
            smi = lib_by_key.get(str(row.iloc[0]["key"]), "")
            if smi and smi != "nan":
                h["smiles"] = smi
    return hits


def draw(mol, cw, ch):
    """RDKit auto-fit (clamps by longest dimension) into a cw x ch canvas, 8% margin."""
    d = rdMolDraw2D.MolDraw2DCairo(cw, ch)
    opts = d.drawOptions()
    opts.addStereoAnnotation = False
    opts.bondLineWidth = 2.0
    opts.padding = 0.08
    try:
        opts.clearBackground = True
    except Exception:
        pass
    atoms = sorted({a for m in mol.GetSubstructMatches(COOH_SMARTS) for a in m})
    blue = tuple(int(PALETTE["blue"].lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4))
    d.DrawMolecule(mol, highlightAtoms=atoms,
                   highlightAtomColors={a: blue for a in atoms}, highlightBonds=[])
    d.FinishDrawing()
    img = Image.open(io.BytesIO(d.GetDrawingText())).convert("RGBA")
    return img, len(mol.GetSubstructMatches(COOH_SMARTS))


def wrap_name(name, max_pt):
    """Greedy wrap to <= max_pt width per line at 6 pt bold; keep delimiters."""
    tokens = [t for t in re.split(r"(?<=[-\s\]\)])", name) if t]
    lines, cur = [], ""
    for tok in tokens:
        trial = cur + tok
        w = TextPath((0, 0), trial.rstrip(), prop=FP_NAME).get_extents().width
        if w <= max_pt or not cur:
            cur = trial
        else:
            lines.append(cur.rstrip())
            cur = tok
    if cur.strip():
        lines.append(cur.rstrip())
    # hard-split any single over-long token, then cap at 3 lines
    out = []
    for ln in lines:
        while TextPath((0, 0), ln, prop=FP_NAME).get_extents().width > max_pt and len(ln) > 1:
            cut = len(ln) - 1
            while cut > 1 and TextPath((0, 0), ln[:cut], prop=FP_NAME).get_extents().width > max_pt:
                cut -= 1
            out.append(ln[:cut])
            ln = ln[cut:]
        out.append(ln)
    return out[:3]


def main():
    import json
    hits = recover_smiles(json.load(open(SRC, encoding="utf-8")))
    gidx = {g: i for i, g in enumerate(GROUP_ORDER)}
    hits.sort(key=lambda h: (gidx.get(h["chemotype"], 99), float(h["dG"])))
    assert len(hits) == 20
    print("missing SMILES:", [h["name"] for h in hits if not h.get("smiles")] or "none")

    ncol, nrow = 5, 4
    fig, axes = plt.subplots(nrow, ncol, figsize=(COLUMN, 150 / 25.4))
    fig.subplots_adjust(left=0.012, right=0.988, top=0.988, bottom=0.012,
                        wspace=0.06, hspace=0.10)
    fw_in, fh_in = fig.get_size_inches()
    ellipsis = []
    for ax, h in zip(axes.ravel(), hits):
        ax.axis("off")
        # Pin the axes to [0,1]x[0,1] so the imshow extent is a SUB-rectangle (the
        # drawing box) rather than autoscaling the image to fill the whole cell —
        # that autoscale was what printed structures over the captions.
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("auto")
        pos = ax.get_position()
        tile_w_mm = pos.width * fw_in * 25.4
        tile_h_mm = pos.height * fh_in * 25.4
        box_w_mm = (DRAW_X1 - DRAW_X0) * tile_w_mm
        box_h_mm = (DRAW_Y1 - DRAW_Y0) * tile_h_mm
        mol = Chem.MolFromSmiles(h["smiles"]) if h.get("smiles") else None
        if mol is not None:
            cw = max(2, int(box_w_mm * 600 / 25.4))
            ch = max(2, int(box_h_mm * 600 / 25.4))
            img, ncooh = draw(mol, cw, ch)
            ax.imshow(img, extent=(DRAW_X0, DRAW_X1, DRAW_Y0, DRAW_Y1),
                      aspect="auto", zorder=2)
        else:
            ncooh = 0
        max_pt = (tile_w_mm - 1.5) * 72 / 25.4
        lines = wrap_name(h["name"], max_pt)
        if any("…" in ln or "..." in ln for ln in lines):
            ellipsis.append(h["name"])
        for i, ln in enumerate(lines):
            ax.text(0.5, NAME_Y[i], ln, ha="center", va="top", fontsize=6,
                    fontweight="bold", transform=ax.transAxes)
        ax.text(0.5, DG_Y, f"{float(h['dG']):.2f} kcal/mol", ha="center", va="top",
                fontsize=6, transform=ax.transAxes)
        ax.text(0.5, CT_Y, h["chemotype"], ha="center", va="top", fontsize=6,
                color="#444444", transform=ax.transAxes)
        if ncooh:
            ax.text(0.5, COOH_Y, f"{ncooh}× COOH", ha="center", va="top", fontsize=6,
                    color=PALETTE["blue"], fontweight="bold", transform=ax.transAxes)
        else:
            ax.text(0.5, COOH_Y, "no carboxyl", ha="center", va="top", fontsize=6,
                    color="#999999", transform=ax.transAxes)
    print("names with ellipsis:", ellipsis or "none")
    files = save_pub(fig, "Fig7_SMVT_expanded_chemotypes", outdir=OUTDIR, panels=1)
    plt.close(fig)
    os.makedirs(NPJDIR, exist_ok=True)
    shutil.copy(os.path.join(OUTDIR, "Fig7_SMVT_expanded_chemotypes.pdf"),
                os.path.join(NPJDIR, "Fig7_SMVT_expanded_chemotypes.pdf"))
    print("wrote:", [os.path.basename(f) for f in files])


if __name__ == "__main__":
    main()
