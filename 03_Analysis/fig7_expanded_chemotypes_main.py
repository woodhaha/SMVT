"""Fig. 7 | Expanded-library chemotypes (main figure, npj SBA; restyle of old Fig9).

A compact 20-structure plate, grouped by chemotype, with direct Delta-G labels and
no separate colour legend. It ADDS what Table 6 cannot show: the actual scaffold
geometry and the presence/placement of the transport-essential carboxyl group
(highlighted blue, counted per tile). 6 of the 20 hits bear a carboxyl; the rest are
cage / imide / terpene / alkaloid scaffolds without one -- visible at a glance.

Data: 03_Analysis/outputs/docking_final/hits20_for_fig.json (name, dG, chemotype,
smiles). dG values are the Table 6 values (2 dp). The one entry with an empty SMILES
("tricyclic amine") is recovered from the library input combined_candidates.csv via
its InChIKey (matched through docking_final/results.csv by dG), so every tile draws a
real structure -- no "unparsable" placeholder.

Tile order: chemotype groups (cage carboxylates first), strongest-first within group.
Runtime: pythoncore-3.14-64. fig_style only; 147.1 mm canvas; constrained_layout.
"""
import io
import os
import shutil
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from fig_style import apply_style, PALETTE, COLUMN, save_pub

apply_style()
# 20-tile image plate: constrained_layout collapses (axes sizes -> 0). Turn it off
# for this manual grid and use explicit fixed-canvas spacing (lead-prescribed pattern).
# NOT bbox_inches='tight' / tight_layout: the canvas stays exactly COLUMN wide.
matplotlib.rcParams["figure.constrained_layout.use"] = False
OUTDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")
SRC = os.path.join(ROOT, "03_Analysis", "outputs", "docking_final", "hits20_for_fig.json")

GROUP_ORDER = ["adamantane COOH", "diamondoid COOH", "adamantane",
               "barbiturate", "glutarimide", "aldose-reductase inh.",
               "NMDA antagonist", "tricyclic amine", "sesquiterpene", "alkaloid",
               "oxindole", "guanidine", "cyclic carbonate", "nitroindole COOH",
               "benzotriazole"]
COOH_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,OX1-]")


def recover_smiles(hits):
    """Fill empty SMILES from the library input via InChIKey matched by dG."""
    res = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs", "docking_final",
                                   "results.csv"))
    lib = pd.read_csv(os.path.join(ROOT, "03_Analysis", "data",
                                   "combined_candidates.csv"))
    lib_by_key = dict(zip(lib["name"].astype(str), lib["smiles"].astype(str)))
    for h in hits:
        if h.get("smiles"):
            continue
        dg = float(h["dG"])
        row = res[(res["best_affinity"] - dg).abs() < 0.002]
        if len(row):
            key = str(row.iloc[0]["key"])
            smi = lib_by_key.get(key, "")
            if smi and smi != "nan":
                h["smiles"] = smi
                h["_recovered"] = key
    return hits


def draw(mol, size=(300, 230)):
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    opts = d.drawOptions()
    opts.addStereoAnnotation = False
    opts.bondLineWidth = 1.8
    opts.padding = 0.02
    atoms = sorted({a for m in mol.GetSubstructMatches(COOH_SMARTS) for a in m})
    blue = tuple(int(PALETTE["blue"].lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4))
    cols = {a: blue for a in atoms}
    d.DrawMolecule(mol, highlightAtoms=atoms, highlightAtomColors=cols, highlightBonds=[])
    d.FinishDrawing()
    return Image.open(io.BytesIO(d.GetDrawingText())), len(mol.GetSubstructMatches(COOH_SMARTS))


def main():
    import json
    hits = json.load(open(SRC, encoding="utf-8"))
    hits = recover_smiles(hits)
    gidx = {g: i for i, g in enumerate(GROUP_ORDER)}
    hits.sort(key=lambda h: (gidx.get(h["chemotype"], 99), float(h["dG"])))
    assert len(hits) == 20, len(hits)
    missing = [h["name"] for h in hits if not h.get("smiles")]
    print("compounds:", len(hits), "| missing SMILES:", missing or "none")

    ncol, nrow = 5, 4
    fig, axes = plt.subplots(nrow, ncol, figsize=(COLUMN, 122 / 25.4))
    fig.subplots_adjust(left=0.012, right=0.988, top=0.988, bottom=0.012,
                        wspace=0.06, hspace=0.16)
    for ax, h in zip(axes.ravel(), hits):
        ax.axis("off")
        mol = Chem.MolFromSmiles(h["smiles"]) if h.get("smiles") else None
        if mol is None:
            ax.text(0.5, 0.6, "no structure", ha="center", fontsize=6)
            ncooh = 0
        else:
            img, ncooh = draw(mol)
            ax.imshow(img, extent=(0, 1, 0.32, 1.0), aspect="auto", zorder=2)
        name = h["name"]
        short = name if len(name) <= 22 else name[:21] + "…"
        ax.text(0.5, 0.30, short, ha="center", va="top", fontsize=6.0,
                fontweight="bold", transform=ax.transAxes)
        ax.text(0.5, 0.205, f"{float(h['dG']):.2f} kcal/mol", ha="center", va="top",
                fontsize=6.0, transform=ax.transAxes)
        ct = h["chemotype"]
        ct = ct if len(ct) <= 20 else ct[:19] + "…"
        ax.text(0.5, 0.12, ct, ha="center", va="top", fontsize=6.0,
                color="#444444", transform=ax.transAxes)
        if ncooh:
            ax.text(0.5, 0.035, f"{ncooh}× COOH", ha="center", va="top",
                    fontsize=6.0, color=PALETTE["blue"], fontweight="bold",
                    transform=ax.transAxes)
        else:
            ax.text(0.5, 0.035, "no carboxyl", ha="center", va="top", fontsize=6.0,
                    color="#999999", transform=ax.transAxes)
    files = save_pub(fig, "Fig7_SMVT_expanded_chemotypes", outdir=OUTDIR, panels=1)
    plt.close(fig)
    os.makedirs(NPJDIR, exist_ok=True)
    shutil.copy(os.path.join(OUTDIR, "Fig7_SMVT_expanded_chemotypes.pdf"),
                os.path.join(NPJDIR, "Fig7_SMVT_expanded_chemotypes.pdf"))
    print("wrote:", [os.path.basename(f) for f in files])
    print("dG on plate (== Table 6):")
    for h in hits:
        print(f"  {float(h['dG']):+.2f}  {h['name'][:46]:48s} {h['chemotype']}")


if __name__ == "__main__":
    main()
