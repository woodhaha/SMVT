"""Fig. 6 | Carboxyl recognition determines binding (main figure, npj SBA).

Rebuilt 2026-11-25 on the author's decision: the membrane MM-GBSA panel is REMOVED
(its four values / SDs / decomposition have no source artefact on this machine —
cloud-pod summary only, commit 8deffb0). Every panel now recomputes from files on disk.

  (a) biotin ureido vs barbituric-acid malonylurea 2D: shared N-H / C=O geometry
      (blue), and the carboxylate barbiturates LACK. A geometry statement.
  (b) docking Delta-G ladder for the barbiturate series, recomputed from
      outputs/sar_barbiturate_deep_dive.csv (12 barbiturates; heptabarbital is a
      non-hit, shown hatched). All 12 are round R4 / chembl_ml_screen / AF2 / Na+-free,
      prepared with meeko partial charges (docking_batch_screen.py:29) — verified, so
      the bars are NOT inflated by the zero-charge defect that affects R1-R3 / R5-FDA.
      Labelled "R4 chembl_ml_screen · AF2 · Na+-free · meeko partial charges". The
      biotin reference is the R4 (charged) biotin -6.82, like-for-like with the bars;
      the R1-R3 pilot -6.76 is zero-charge and on a different scale. Cross-figure note:
      naftazone / hydromorphone / furosemide scores quoted elsewhere come from the
      zero-charge rounds and are not directly comparable to this charged ladder.
  (c) Na+-substrate RDF g(r) + functional-Na+ protein running coordination n(r),
      from {BIOTIN,5HTP,PHENOBARBITAL}/analysis/rdf_*.csv. The quantitative heart:
      coupling-site Na+ never reaches coordination distance of any substrate
      (min 7.93 / 7.26 / 5.90 A per complex) while its protein first shell holds
      5.44-5.64 O/N by 3.2 A -> allosteric, not direct, coupling.
  (d) membrane stability from the same analysis/ CSVs: ligand heavy-atom RMSD and
      bilayer thickness over 100 ns (drift 1.3-1.7 A annotated). Sourced.

No panel reads the unsourced MMGBSA / MMGBSA_ERR / DOCK dicts any more.
Runtime: pythoncore-3.14-64. fig_style only; 147.1 mm canvas; constrained_layout;
Unicode super/subscripts (no mathtext). No tight_layout / bbox_inches='tight'.
"""
import io
import os
import re
import shutil
import sys
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Polygon
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MEM = os.path.join(ROOT, "SMVT_membrane_MD")
sys.path.insert(0, HERE)
from fig_style import apply_style, PALETTE, COLUMN, style_axis, save_pub

apply_style()
OUTDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")

RDF_ORDER = ["BIOTIN", "PHENOBARBITAL", "5HTP"]
RDF_COL = {"BIOTIN": PALETTE["blue"], "PHENOBARBITAL": PALETTE["red"],
           "5HTP": PALETTE["orange"]}
# colour is never the only encoding: each ligand also gets a distinct linestyle
RDF_LS = {"BIOTIN": "-", "PHENOBARBITAL": "--", "5HTP": ":"}
RDF_LBL = {"BIOTIN": "Biotin (COO⁻)", "PHENOBARBITAL": "Phenobarbital (neutral)",
           "5HTP": "5-HTP (zwitterion)"}


def plabel(ax, letter, x=-0.02, y=1.14):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")


def hex2rgb(h):
    return tuple(int(h.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4))


def mol_img(smi, highlights, w=600, h=450, template=None):
    """Render one molecule to a PIL RGBA image (highlights as halo colours)."""
    mol = Chem.MolFromSmiles(smi)
    if template is not None:
        Chem.rdDepictor.GenerateDepictionMatching2DStructure(mol, template)
    else:
        Chem.rdDepictor.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = d.drawOptions()
    opts.addStereoAnnotation = False
    opts.bondLineWidth = 2
    opts.fillHighlights = False
    opts.multipleBondOffset = 0.22   # cleaner C=O double-bond gap (ChemDraw ~18-20%)
    opts.padding = 0.08               # breathing room so halos / labels don't clip
    atoms, acols = [], {}
    bonds, bcols = [], {}
    for smarts, rgb in highlights:
        patt = Chem.MolFromSmarts(smarts)
        for m in mol.GetSubstructMatches(patt):
            for a in m:
                if a not in acols:
                    atoms.append(a)
                    acols[a] = rgb
            for pb in patt.GetBonds():
                a1, a2 = m[pb.GetBeginAtomIdx()], m[pb.GetEndAtomIdx()]
                mb = mol.GetBondBetweenAtoms(a1, a2)
                if mb is not None and mb.GetIdx() not in bcols:
                    bonds.append(mb.GetIdx())
                    bcols[mb.GetIdx()] = rgb
    d.DrawMolecule(mol, highlightAtoms=atoms, highlightAtomColors=acols,
                   highlightBonds=bonds, highlightBondColors=bcols)
    d.FinishDrawing()
    return Image.open(io.BytesIO(d.GetDrawingText())).convert("RGBA")


def panel_a(ax):
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ureido = "[NX3][CX3](=[OX1])[NX3]"
    carboxyl = "[CX3](=[OX1])[OX2H1,OX1-]"
    blue, green = hex2rgb(PALETTE["blue"]), hex2rgb(PALETTE["green"])
    biotin = "C1C2C(C(S1)CCCCC(=O)O)NC(=O)N2"
    barb = "O=C1CC(=O)NC(=O)N1"
    # align both on the shared ureido motif so the N-C(=O)-N is visually superposed
    urea = Chem.MolFromSmiles("NC(=O)N")
    Chem.rdDepictor.Compute2DCoords(urea)
    img1 = mol_img(biotin, [(ureido, blue), (carboxyl, green)], template=urea)
    img2 = mol_img(barb, [(ureido, blue)], template=urea)
    for img, x in [(img1, 2.5), (img2, 7.5)]:
        oi = OffsetImage(img, zoom=0.10)
        ax.add_artist(AnnotationBbox(oi, (x, 6.3), frameon=False, pad=0, zorder=6))
    ax.text(2.5, 9.5, "Biotin", ha="center", fontsize=6.8, fontweight="bold")
    ax.text(7.5, 9.5, "Barbituric acid", ha="center", fontsize=6.8, fontweight="bold")
    ax.text(2.5, 3.9, "COO⁻ present", ha="center", fontsize=6.3,
            color=PALETTE["green"], fontweight="bold")
    ax.text(7.5, 3.9, "no COO⁻", ha="center", fontsize=6.3,
            color=PALETTE["red"], fontweight="bold")
    ax.text(5.0, 2.9, "shared ureido motif (blue);", ha="center", fontsize=6.0,
            color="#333333")
    ax.text(5.0, 2.35, "barbiturates lack the carboxylate", ha="center",
            fontsize=6.0, color="#333333")
    ax.text(5.0, 1.25, "docking rewards the ring, not the charge", ha="center",
            fontsize=5.8, style="italic", color="#555555")
    plabel(ax, "a", x=-0.02, y=1.08)


def panel_b(ax):
    sar = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                   "sar_barbiturate_deep_dive.csv"))
    sar = sar.sort_values("best_affinity").reset_index(drop=True)
    master = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                      "screening_master_results.csv"))
    # R4 biotin (meeko-charged, like-for-like with the R4 barbiturate bars). The
    # R1-R3 "Biotin" pilot (-6.76) is zero-charge and sits on a different scale.
    biotin = float(master.loc[master["name"] == "BIOTIN", "best_affinity"].iloc[0])
    # all 12 barbiturates are R4 / chembl_ml_screen / meeko partial charges (verified)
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
    # both reference labels at the top, on opposite sides of their lines, so they
    # cannot collide with each other or with the bottom-row heptabarbital value
    ax.text(biotin + 0.20, -0.95, f"biotin (R4) {biotin:.2f}", color=PALETTE["blue"],
            fontsize=5.8, va="bottom", ha="left")
    ax.text(-7.06, -0.95, "−7.0 threshold", color="#666666", fontsize=5.6,
            va="bottom", ha="right")
    for i, v in enumerate(vals):
        ax.text(v + 0.07, i, f"{v:.2f}", va="center", ha="left", fontsize=5.8)
    ax.set_yticks(y)
    ax.set_yticklabels([n.capitalize() for n in sar["name"]], fontsize=6)
    ax.invert_yaxis()
    ax.set_ylim(len(sar) - 0.5, -1.35)  # headroom above row 0 for the reference labels
    ax.set_xlabel("docking ΔG (kcal/mol)", fontsize=7)
    ax.set_xlim(-9.0, 0.4)
    ax.set_title("R4 chembl_ml_screen · AF2 · Na⁺-free · meeko partial charges",
                 fontsize=6.0, fontweight="normal", color="#333333", pad=6)
    style_axis(ax)
    plabel(ax, "b", x=-0.15, y=1.08)


def panel_c(fig, spec):
    """Na+-substrate g(r) over functional-Na+ protein n(r); sourced, the heart."""
    sub = spec.subgridspec(2, 1, height_ratios=[1, 1], hspace=0.22)
    axg = fig.add_subplot(sub[0])
    axn = fig.add_subplot(sub[1])
    mins = {}
    n32 = {}
    for n in RDF_ORDER:
        r, g = np.loadtxt(os.path.join(MEM, n, "analysis", "rdf_Na_ligandHeavy.csv"),
                          delimiter=",", skiprows=1).T
        axg.plot(r, g, color=RDF_COL[n], ls=RDF_LS[n], lw=1.1, label=RDF_LBL[n])
        rp, hp, cp = np.loadtxt(os.path.join(MEM, n, "analysis",
                                             "rdf_funcNa_proteinON.csv"),
                                delimiter=",", skiprows=1).T
        axn.plot(rp, cp, color=RDF_COL[n], ls=RDF_LS[n], lw=1.1)
        n32[n] = cp[np.argmin(abs(rp - 3.2))]
        nd = pd.read_csv(os.path.join(MEM, n, "analysis", "na_ligand_dist.csv"))
        mins[n] = nd["Na0_min_A"].min()
    axg.axvspan(0, 6, color="#F0F0F0", zorder=0)
    axg.axvline(6, color="#999999", ls="--", lw=0.7)
    axg.set_xlim(0, 12)
    axg.set_ylim(0, 5.4)
    axg.text(3.0, 0.5, "no Na⁺ within ~6 Å", ha="center", fontsize=5.8, color="#555555")
    axg.set_ylabel("g(r) Na⁺–substrate", fontsize=6.5)
    # series key is a shared figure-level legend (outside the axes) so it cannot
    # print over the data / background shading; see main()
    axg.tick_params(labelbottom=True, labelsize=6)
    style_axis(axg)
    axn.axvline(2.3, color="#999999", ls=":", lw=0.7)
    axn.axvline(3.2, color="#999999", ls="--", lw=0.7)
    axn.set_xlim(0, 6)
    axn.set_ylim(0, 7)
    axn.text(2.35, 6.9, "2.3 Å shell", fontsize=5.6, color="#555555", va="top")
    axn.text(3.30, 4.6, f"n={min(n32.values()):.2f}–{max(n32.values()):.2f}\nat 3.2 Å",
             fontsize=5.6, color="#555555", va="top")
    axn.set_ylabel("n(r) protein O/N", fontsize=6.5)
    axn.set_xlabel("distance (Å)", fontsize=7)
    style_axis(axn)
    # closest-approach annotation (sourced from na_ligand_dist.csv), g(r) panel
    axg.text(11.8, 5.15, f"min Na⁺–substrate {min(mins.values()):.1f}–{max(mins.values()):.1f} Å",
             ha="right", va="top", fontsize=5.6, color="#333333")
    plabel(axg, "c", x=-0.20, y=1.08)


def panel_d(fig, spec):
    """Membrane stability: ligand RMSD + bilayer thickness, 3 ligands, 100 ns."""
    sub = spec.subgridspec(2, 1, height_ratios=[1, 1], hspace=0.22)
    axr = fig.add_subplot(sub[0])
    axt = fig.add_subplot(sub[1])
    drifts = []
    for n in RDF_ORDER:
        r = pd.read_csv(os.path.join(MEM, n, "analysis", "rmsd_ligand.csv"))
        axr.plot(r["ns"], r["rmsd_A"], color=RDF_COL[n], ls=RDF_LS[n], lw=1.0,
                 label=RDF_LBL[n])
        t = pd.read_csv(os.path.join(MEM, n, "analysis", "membrane_thickness.csv"))
        axt.plot(t["ns"], t["thickness_A"], color=RDF_COL[n], ls=RDF_LS[n], lw=1.0)
        d = pd.read_csv(os.path.join(MEM, n, "analysis", "ligand_drift.csv"))
        drifts.append(d["drift_A"].mean())
    axr.set_xlim(0, 100)
    axr.set_ylim(0, 1.6)
    axr.set_ylabel("ligand RMSD (Å)", fontsize=6.5)
    dlo = np.floor(min(drifts) * 10) / 10
    dhi = np.ceil(max(drifts) * 10) / 10
    axr.text(2, 1.45, f"drift {dlo:.1f}–{dhi:.1f} Å", fontsize=5.6,
             color="#555555", va="top")
    axr.tick_params(labelbottom=True, labelsize=6)  # numbered time axis, no orphan ticks
    style_axis(axr)
    axt.set_xlim(0, 100)
    axt.set_ylim(35, 45)
    axt.set_ylabel("bilayer thickness (Å)", fontsize=6.5)
    axt.set_xlabel("time (ns)", fontsize=7)
    axt.text(2, 44.3, "stable ~40 Å", fontsize=5.6, color="#555555", va="top")
    style_axis(axt)
    plabel(axr, "d", x=-0.20, y=1.08)


def main():
    fig = plt.figure(figsize=(COLUMN, 124 / 25.4))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.06], hspace=0.34)
    top = outer[0].subgridspec(1, 2, width_ratios=[1.0, 1.42], wspace=0.34)
    bot = outer[1].subgridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.46)
    panel_a(fig.add_subplot(top[0]))
    panel_b(fig.add_subplot(top[1]))
    panel_c(fig, bot[0])
    panel_d(fig, bot[1])
    # one shared series key for c and d, placed OUTSIDE the axes (colour + linestyle)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=RDF_COL[n], ls=RDF_LS[n], lw=1.2, label=RDF_LBL[n])
               for n in RDF_ORDER]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False,
               fontsize=5.6, handlelength=1.6)
    files = save_pub(fig, "Fig6_SMVT_carboxyl_recognition", outdir=OUTDIR, panels=4)
    plt.close(fig)
    os.makedirs(NPJDIR, exist_ok=True)
    shutil.copy(os.path.join(OUTDIR, "Fig6_SMVT_carboxyl_recognition.pdf"),
                os.path.join(NPJDIR, "Fig6_SMVT_carboxyl_recognition.pdf"))
    print("wrote:", [os.path.basename(f) for f in files])


if __name__ == "__main__":
    main()
