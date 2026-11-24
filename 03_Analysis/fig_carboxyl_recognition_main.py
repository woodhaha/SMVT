"""Fig. 6 | Carboxyl recognition determines binding (main figure, npj SBA).

The title's own evidence, promoted from the supplement (old Fig8 + S17 + S19 + S21).
Four panels tell one reconciliation:

  (a) biotin ureido ring vs barbituric-acid malonylurea: the shared N-H donor /
      C=O acceptor geometry (blue highlight), and the carboxylate barbiturates LACK.
  (b) docking Delta-G ladder for the barbiturate series (AF2 rigid-receptor screen,
      Na+-free): the carboxyl-free scaffold out-scores biotin. Recomputed from
      outputs/sar_barbiturate_deep_dive.csv (12 barbiturates, not the 8 shown in the
      old Fig8 / Table 2 -- heptabarbital is a non-hit and is shown hatched as such).
  (c) membrane MM-GBSA Delta-G by ligand charge class: the monotonic carboxylate
      gradient (biotin ~ BISCF3 > 5-HTP > phenobarbital). The cryo-EM Vina re-dock
      score is annotated on each bar so the docking-vs-MMGBSA rank discordance
      (old S21) sits in the same panel. MM-GBSA is rank-ordering within a series only.
  (d) Na+-substrate RDF: g(r) is zero below ~6 A (no direct contact) while the two
      functional Na+ stay coordinated by ~5.4-5.6 protein O/N in a first shell at
      ~2.3 A -> allosteric, not direct, coupling.

Provenance / recomputation:
  * (b) every Delta-G read from 03_Analysis/outputs/sar_barbiturate_deep_dive.csv;
        biotin reference from screening_master_results.csv (pilot 'Biotin', R1-R3).
  * (d) every curve read from SMVT_membrane_MD/{BIOTIN,5HTP,PHENOBARBITAL}/analysis/
        rdf_Na_ligandHeavy.csv and rdf_funcNa_proteinON.csv.
  * (c) MM-GBSA / SD / Vina re-dock constants imported from the established producing
        script SMVT_membrane_MD/make_mmgbsa_figures.py (raw per-frame MMPBSA outputs
        are not in the repo); they agree with the manuscript text.

Runtime: pythoncore-3.14-64 (NOT smvt-md). fig_style only; 147.1 mm canvas;
constrained_layout; no tight_layout / bbox_inches='tight'. Unicode super/subscripts
(not mathtext) so no glyph prints below the 5 pt floor.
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
MEM = os.path.join(ROOT, "SMVT_membrane_MD")
sys.path.insert(0, HERE)
sys.path.insert(0, MEM)
from fig_style import apply_style, PALETTE, COLUMN, style_axis, save_pub
from make_mmgbsa_figures import MMGBSA, MMGBSA_ERR, DOCK

apply_style()

OUTDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")

CHARGE = {"BIOTIN": ("carboxylate", PALETTE["blue"], ""),
          "BISCF3": ("carboxylate", PALETTE["blue"], "///"),
          "5HTP": ("zwitterion", PALETTE["orange"], "..."),
          "PHENOBARBITAL": ("neutral", PALETTE["red"], "xxx")}
NAME = {"BIOTIN": "Biotin", "BISCF3": "BISCF3", "5HTP": "5-HTP",
        "PHENOBARBITAL": "Phenobarbital"}
ORDER_C = ["BIOTIN", "BISCF3", "5HTP", "PHENOBARBITAL"]
RDF_ORDER = ["BIOTIN", "PHENOBARBITAL", "5HTP"]
RDF_COL = {"BIOTIN": PALETTE["blue"], "PHENOBARBITAL": PALETTE["red"],
           "5HTP": PALETTE["orange"]}
RDF_LBL = {"BIOTIN": "Biotin (COO⁻)", "PHENOBARBITAL": "Phenobarbital (neutral)",
           "5HTP": "5-HTP (zwitterion)"}


def plabel(ax, letter, x=-0.02, y=1.14):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")


def hex2rgb(h):
    return tuple(int(h.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4))


def mol_img(smi, highlights, size=(600, 460)):
    """RDKit 2D depiction; highlights = list of (smarts, rgb)."""
    mol = Chem.MolFromSmiles(smi)
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    opts = d.drawOptions()
    opts.addStereoAnnotation = False
    opts.bondLineWidth = 2.2
    opts.padding = 0.10
    atoms, cols = [], {}
    for smarts, rgb in highlights:
        patt = Chem.MolFromSmarts(smarts)
        for m in mol.GetSubstructMatches(patt):
            for a in m:
                if a not in cols:
                    atoms.append(a)
                    cols[a] = rgb
    d.DrawMolecule(mol, highlightAtoms=atoms, highlightAtomColors=cols,
                   highlightBonds=[])
    d.FinishDrawing()
    return Image.open(io.BytesIO(d.GetDrawingText()))


def panel_a(ax):
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ureido = "[NX3][CX3](=[OX1])[NX3]"
    carboxyl = "[CX3](=[OX1])[OX2H1,OX1-]"
    blue, green = hex2rgb(PALETTE["blue"]), hex2rgb(PALETTE["green"])
    biotin = "C1C2C(C(S1)CCCCC(=O)O)NC(=O)N2"
    barb = "O=C1CC(=O)NC(=O)N1"
    ax.imshow(mol_img(biotin, [(ureido, blue), (carboxyl, green)]),
              extent=(0.0, 4.9, 4.9, 9.1), aspect="auto", zorder=2)
    ax.imshow(mol_img(barb, [(ureido, blue)]),
              extent=(5.1, 10.0, 5.1, 8.9), aspect="auto", zorder=2)
    ax.text(2.45, 9.45, "Biotin", ha="center", fontsize=6.8, fontweight="bold")
    ax.text(7.55, 9.45, "Barbituric acid", ha="center", fontsize=6.8,
            fontweight="bold")
    ax.text(2.45, 4.35, "COO⁻ present", ha="center", fontsize=6.3,
            color=PALETTE["green"], fontweight="bold")
    ax.text(7.55, 4.35, "no COO⁻", ha="center", fontsize=6.3,
            color=PALETTE["red"], fontweight="bold")
    ax.text(5.0, 3.15, "shared ureido motif (blue);", ha="center", fontsize=6.0,
            color="#333333")
    ax.text(5.0, 2.35, "barbiturates lack the carboxylate", ha="center",
            fontsize=6.0, color="#333333")
    ax.text(5.0, 1.25, "docking rewards the ring, not the charge", ha="center",
            fontsize=5.8, style="italic", color="#555555")
    plabel(ax, "a", x=-0.02, y=1.0)


def panel_b(ax):
    sar = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                   "sar_barbiturate_deep_dive.csv"))
    sar = sar.sort_values("best_affinity").reset_index(drop=True)
    master = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                      "screening_master_results.csv"))
    biotin = float(master.loc[master["name"] == "Biotin", "best_affinity"].iloc[0])
    y = np.arange(len(sar))
    vals = sar["best_affinity"].values
    hit = vals < -7.0
    bars = ax.barh(y, vals, color=[PALETTE["red"] if h else "#E8B4B8" for h in hit],
                   edgecolor="black", linewidth=0.4, height=0.66, zorder=3)
    for b, h in zip(bars, hit):
        if not h:
            b.set_hatch("///")
    ax.axvline(-7.0, color="#666666", ls="--", lw=0.8, zorder=2)
    ax.axvline(biotin, color=PALETTE["blue"], ls=":", lw=1.1, zorder=2)
    ax.text(biotin - 0.05, -0.95, f"biotin {biotin:.2f}", color=PALETTE["blue"],
            fontsize=5.8, va="bottom", ha="right")
    ax.text(-7.0, len(sar) - 0.30, "−7.0 threshold", color="#666666", fontsize=5.6,
            va="bottom", ha="center")
    for i, v in enumerate(vals):
        ax.text(v - 0.07, i, f"{v:.2f}", va="center", ha="right", fontsize=5.8)
    ax.set_yticks(y)
    ax.set_yticklabels([n.capitalize() for n in sar["name"]], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("docking ΔG (kcal/mol)", fontsize=7)
    ax.set_xlim(-9.0, 0.4)
    ax.set_title("AF2 screen · Na⁺-free · carboxyl-free", fontsize=6.3,
                 fontweight="normal", color="#333333", pad=7)
    style_axis(ax)
    plabel(ax, "b", x=-0.26, y=1.10)


def panel_c(ax):
    y = np.arange(len(ORDER_C))
    vals = [MMGBSA[n] for n in ORDER_C]
    errs = [MMGBSA_ERR[n] for n in ORDER_C]
    bars = ax.barh(y, vals, xerr=errs, color=[CHARGE[n][1] for n in ORDER_C],
                   edgecolor="black", linewidth=0.4, height=0.58, capsize=2.5,
                   zorder=3, error_kw=dict(lw=0.8, capsize=2.5))
    for b, n in zip(bars, ORDER_C):
        b.set_hatch(CHARGE[n][2])
    for i, n in enumerate(ORDER_C):
        v, e = MMGBSA[n], MMGBSA_ERR[n]
        ax.text(v - e - 1.2, i, f"{v:.1f}", va="center", ha="right",
                fontsize=6.2, fontweight="bold")
        ax.text(2.0, i, f"Vina {DOCK[n]:.2f}", va="center", ha="left",
                fontsize=5.8, color="#333333")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{NAME[n]} ({CHARGE[n][0]})" for n in ORDER_C], fontsize=6)
    ax.invert_yaxis()
    ax.axvline(0, color="#888888", lw=0.5)
    ax.set_xlabel("membrane MM-GBSA ΔG (kcal/mol)", fontsize=7)
    ax.set_xlim(-74, 17)
    ax.set_title("charge gradient · rank-ordering within series only",
                 fontsize=6.3, fontweight="normal", color="#333333", pad=7)
    style_axis(ax)
    plabel(ax, "c", x=-0.30, y=1.10)


def panel_d(fig, spec):
    sub = spec.subgridspec(2, 1, height_ratios=[1, 1], hspace=0.30)
    axg = fig.add_subplot(sub[0])
    axn = fig.add_subplot(sub[1])  # independent x: g(r) 0-12 A, n(r) 0-6 A
    for n in RDF_ORDER:
        r, g = np.loadtxt(os.path.join(MEM, n, "analysis", "rdf_Na_ligandHeavy.csv"),
                          delimiter=",", skiprows=1).T
        axg.plot(r, g, color=RDF_COL[n], lw=1.1, label=RDF_LBL[n])
        rp, hp, cp = np.loadtxt(os.path.join(MEM, n, "analysis",
                                             "rdf_funcNa_proteinON.csv"),
                                delimiter=",", skiprows=1).T
        axn.plot(rp, cp, color=RDF_COL[n], lw=1.1)
    axg.axvspan(0, 6, color="#F0F0F0", zorder=0)
    axg.axvline(6, color="#999999", ls="--", lw=0.7)
    axg.set_xlim(0, 12)
    axg.set_ylim(0, 5.4)
    axg.text(3.0, 0.55, "no Na⁺ within ~6 Å", ha="center", fontsize=5.8,
             color="#555555")
    axg.set_ylabel("g(r) Na⁺–substrate", fontsize=6.5)
    axg.legend(fontsize=5.6, loc="upper left", frameon=False, handlelength=1.4,
               bbox_to_anchor=(0.0, 0.99))
    axg.tick_params(labelbottom=True, labelsize=6)
    style_axis(axg)
    axn.axvline(2.3, color="#999999", ls=":", lw=0.7)
    axn.axvline(3.2, color="#999999", ls="--", lw=0.7)
    axn.set_xlim(0, 6)
    axn.set_ylim(0, 7)
    axn.text(2.35, 6.7, "2.3 Å shell", fontsize=5.6, color="#555555", va="top")
    axn.text(3.30, 5.0, "n≈5.4–5.6\nat 3.2 Å", fontsize=5.6, color="#555555",
             va="top")
    axn.set_ylabel("n(r) protein O/N", fontsize=6.5)
    axn.set_xlabel("distance (Å)", fontsize=7)
    style_axis(axn)
    plabel(axg, "d", x=-0.26, y=1.06)


def main():
    fig = plt.figure(figsize=(COLUMN, 122 / 25.4))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.06], hspace=0.34)
    top = outer[0].subgridspec(1, 2, width_ratios=[1.0, 1.42], wspace=0.34)
    bot = outer[1].subgridspec(1, 2, width_ratios=[1.06, 1.0], wspace=0.50)
    panel_a(fig.add_subplot(top[0]))
    panel_b(fig.add_subplot(top[1]))
    panel_c(fig.add_subplot(bot[0]))
    panel_d(fig, bot[1])
    files = save_pub(fig, "Fig6_SMVT_carboxyl_recognition", outdir=OUTDIR, panels=4)
    plt.close(fig)
    os.makedirs(NPJDIR, exist_ok=True)
    shutil.copy(os.path.join(OUTDIR, "Fig6_SMVT_carboxyl_recognition.pdf"),
                os.path.join(NPJDIR, "Fig6_SMVT_carboxyl_recognition.pdf"))
    print("wrote:", [os.path.basename(f) for f in files])


if __name__ == "__main__":
    main()
