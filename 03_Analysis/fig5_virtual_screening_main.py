"""Fig. 5 | SMVT virtual screen (main figure, npj SBA; restyle of old Fig7).

Three panels, all recomputed from 03_Analysis/outputs/screening_master_results.csv
(423 valid docks; 17 failed dockings excluded — 4 Vina 0.000 no-solution sentinels
and 13 positive best_affinity up to +15.54, all NonHit, none in the top-20):
  (a) volcano: docking Delta-G vs per-round Z-score, six hit levels (L1-L5 + non-hit),
      colour + marker redundant encoding, biotin / threshold reference lines.
  (b) ECFP4 (Morgan r=2, 1024 bit) chemical-space PCA, hit vs non-hit, top hits named.
  (c) top-20 hits ranked by Delta-G with clinical-use annotation.

Hit-level colours follow fig_style.PALETTE semantics (blue=main/high, green=positive,
orange/purple=intermediate, gray=non-hit, navy=strongest); markers make every level
readable in greyscale. Clinical-use tags in (c): barbiturate uses verbatim from
manuscript Table 2; naftazone/esketamine/5-HTP from the Results text; the remainder
from the Drug Repurposing Hub MOA (03_Analysis/data/rephub) / standard pharmacology.

Fixes vs the old Fig7: the PCA hit-flag array is now built in lockstep with the
fingerprint list (the old zip(is_hit, fps) mis-aligned whenever a SMILES failed to
parse); canvas is the 147.1 mm column; no tight_layout / bbox_inches='tight'.

Runtime: pythoncore-3.14-64. fig_style only.
"""
import os
import shutil
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from sklearn.decomposition import PCA
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from fig_style import apply_style, PALETTE, COLUMN, style_axis, save_pub

apply_style()
OUTDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")

LEVELS = ["L1_Strong", "L2_Moderate", "L3_Absolute", "L4_BiotinLike", "L5_Weak", "NonHit"]
LCOL = {"L1_Strong": PALETTE["navy"], "L2_Moderate": PALETTE["blue"],
        "L3_Absolute": PALETTE["green"], "L4_BiotinLike": PALETTE["orange"],
        "L5_Weak": PALETTE["purple"], "NonHit": PALETTE["gray"]}
LMARK = {"L1_Strong": "P", "L2_Moderate": "o", "L3_Absolute": "s",
         "L4_BiotinLike": "^", "L5_Weak": "v", "NonHit": "."}
LSIZE = {"L1_Strong": 26, "L2_Moderate": 18, "L3_Absolute": 15,
         "L4_BiotinLike": 14, "L5_Weak": 10, "NonHit": 4}
LLBL = {"L1_Strong": "L1 strong", "L2_Moderate": "L2 moderate",
        "L3_Absolute": "L3 absolute", "L4_BiotinLike": "L4 biotin-like",
        "L5_Weak": "L5 weak", "NonHit": "non-hit"}

CLINICAL = {
    "NAFTAZONE": "hemostatic", "PHENOBARBITAL": "anticonvulsant",
    "CYCLOBARBITAL": "sedative", "BUTALBITAL": "migraine",
    "APROBARBITAL": "sedative", "BUTABARBITAL": "sedative",
    "5-Hydroxytryptophan": "5-HT precursor", "TASIMELTEON": "melatonin agonist",
    "PRIMIDONE": "anticonvulsant", "GLUTETHIMIDE": "sedative",
    "HYDROFLUMETHIAZIDE": "diuretic", "AMOBARBITAL": "anesthetic",
    "ESKETAMINE": "antidepressant", "MEPHOBARBITAL": "anticonvulsant",
    "PENTOBARBITAL": "anesthetic", "TETRAHYDROZOLINE": "decongestant",
    "MEPHENYTOIN": "anticonvulsant", "DEBRISOQUIN": "antihypertensive",
    "DEXRAZOXANE": "cardioprotectant", "CENOBAMATE": "anticonvulsant",
}


def plabel(ax, letter, x=-0.02, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")


def load():
    df = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                  "screening_master_results.csv"))
    # Failed docks are not weak binders: Vina's 0.000 no-solution sentinel (4) and
    # positive best_affinity (13, up to +15.54) are excluded. 440 -> 423 valid.
    df = df[df["best_affinity"].notna() & (df["best_affinity"] < 0)].copy()
    return df.sort_values("best_affinity").reset_index(drop=True)


def panel_a(ax, df, biotin, n_excluded):
    for lv in ["NonHit", "L5_Weak", "L4_BiotinLike", "L3_Absolute", "L2_Moderate",
               "L1_Strong"]:
        s = df[df["hit_level"] == lv]
        ax.scatter(s["best_affinity"], s["z_score"], c=LCOL[lv], s=LSIZE[lv],
                   marker=LMARK[lv], alpha=0.75, edgecolors="none",
                   label=LLBL[lv], zorder=2 if lv != "NonHit" else 1)
    ax.axhline(-1.5, color="#999999", ls="--", lw=0.7)
    ax.axhline(-2.0, color="#999999", ls="--", lw=0.7)
    ax.axvline(-7.0, color="#999999", ls="--", lw=0.7)
    ax.axvline(biotin, color=PALETTE["blue"], ls=":", lw=1.0)
    ax.set_xlim(-9.3, -5.2)
    ax.set_ylim(-2.6, 0.9)
    ax.text(biotin - 0.06, -0.8, f"biotin (R4) {biotin:.2f}", color=PALETTE["blue"],
            fontsize=5.6, va="center", ha="right", rotation=90)
    ax.text(-7.06, -0.8, "−7.0 threshold", color="#777777", fontsize=5.4,
            va="center", ha="right", rotation=90)
    ax.set_xlabel("docking ΔG (kcal/mol)", fontsize=7)
    ax.set_ylabel("per-round Z-score", fontsize=7)
    ax.legend(fontsize=5.6, loc="upper left", ncol=2, frameon=False,
              handletextpad=0.3, columnspacing=0.8, markerscale=0.9,
              bbox_to_anchor=(-0.02, 1.0))
    ax.text(0.99, 0.02, f"{len(df)} valid docks · {n_excluded} failed excluded",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.8,
            color="#555555")
    style_axis(ax)
    plabel(ax, "a", x=-0.10, y=1.06)


def panel_b(ax, df):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    fps, hit, names, affs = [], [], [], []
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(str(row["smiles"])) if pd.notna(row["smiles"]) else None
        if mol is None:
            continue
        fps.append(list(gen.GetFingerprint(mol)))
        hit.append(row["hit_level"] != "NonHit")
        names.append(row["name"])
        affs.append(row["best_affinity"])
    fps = np.array(fps)
    hit = np.array(hit)
    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(fps)
    ax.scatter(coords[~hit, 0], coords[~hit, 1], c=PALETTE["gray"], s=5, alpha=0.45,
               marker=".", label="non-hit", zorder=1)
    ax.scatter(coords[hit, 0], coords[hit, 1], c=PALETTE["blue"], s=16, alpha=0.8,
               marker="o", edgecolors="none", label="hit", zorder=2)
    # annotate three chemically distinct hits (spread in PCA space) to avoid the
    # label pile-up that top-N-by-affinity produces for the clustered barbiturates
    show = {"NAFTAZONE": (8, -13, "left"), "5-Hydroxytryptophan": (6, 9, "left"),
            "PHENOBARBITAL": (-6, 6, "right")}
    for i, nm in enumerate(names):
        if nm in show:
            dx, dy, ha = show[nm]
            ax.annotate(nm[:14].capitalize(), (coords[i, 0], coords[i, 1]),
                        fontsize=5.8, ha=ha, va="center", xytext=(dx, dy),
                        textcoords="offset points", color="#222222",
                        arrowprops=dict(arrowstyle="-", lw=0.5, color="#888888"))
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.0%})", fontsize=7)
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.0%})", fontsize=7)
    ax.legend(fontsize=6, loc="lower right", frameon=False, markerscale=1.0)
    style_axis(ax)
    plabel(ax, "b", x=-0.10, y=1.06)


def panel_c(ax, df, biotin):
    top = df.head(20).iloc[::-1].reset_index(drop=True)
    y = np.arange(len(top))
    vals = top["best_affinity"].values
    bars = ax.barh(y, vals, color=[LCOL[h] for h in top["hit_level"]],
                   edgecolor="black", linewidth=0.35, height=0.68, zorder=3)
    ax.axvline(biotin, color=PALETTE["blue"], ls=":", lw=1.0, zorder=2)
    ax.axvline(0, color="#888888", lw=0.5, zorder=2)
    ax.text(biotin, len(top) - 0.35, f"biotin (R4) {biotin:.2f}", color=PALETTE["blue"],
            fontsize=5.8, va="bottom", ha="center")
    for i, (_, row) in enumerate(top.iterrows()):
        v = row["best_affinity"]
        ax.text(v - 0.05, i, f"{v:.2f}", va="center", ha="right", fontsize=5.8)
        tag = CLINICAL.get(row["name"], "")
        if tag:
            ax.text(0.25, i, tag, va="center", ha="left", fontsize=5.8,
                    color="#333333")
    ax.set_yticks(y)
    ax.set_yticklabels([n[:26] for n in top["name"]], fontsize=6)
    ax.set_xlabel("docking ΔG (kcal/mol)", fontsize=7)
    ax.set_xlim(-9.0, 3.7)
    ax.text(0.25, len(top) - 0.35, "clinical use", fontsize=5.8, color="#333333",
            va="bottom", ha="left", style="italic")
    # decode the bar-colour split standalone (hit level; thresholds defined in a)
    ax.set_title("top-20 by ΔG · bar colour = hit level: navy L1 strong, blue L2 moderate, "
                 "green L3 absolute", fontsize=6.0, fontweight="normal",
                 color="#333333", pad=3)
    style_axis(ax)
    plabel(ax, "c", x=-0.10, y=1.12)


def main():
    df = load()
    master = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                      "screening_master_results.csv"))
    biotin = float(master.loc[master["name"] == "BIOTIN", "best_affinity"].iloc[0])  # R4 charged
    n_total = int(master["best_affinity"].notna().sum())
    n_excluded = n_total - len(df)
    print(f"{n_total} rows -> {len(df)} valid docks ({n_excluded} failed excluded); "
          f"biotin reference {biotin:.3f}")
    fig = plt.figure(figsize=(COLUMN, 128 / 25.4))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.12], hspace=0.30)
    top = outer[0].subgridspec(1, 2, wspace=0.26)
    panel_a(fig.add_subplot(top[0]), df, biotin, n_excluded)
    panel_b(fig.add_subplot(top[1]), df)
    panel_c(fig.add_subplot(outer[1, :]), df, biotin)
    files = save_pub(fig, "Fig5_SMVT_virtual_screening", outdir=OUTDIR, panels=3)
    plt.close(fig)
    os.makedirs(NPJDIR, exist_ok=True)
    shutil.copy(os.path.join(OUTDIR, "Fig5_SMVT_virtual_screening.pdf"),
                os.path.join(NPJDIR, "Fig5_SMVT_virtual_screening.pdf"))
    print("wrote:", [os.path.basename(f) for f in files])


if __name__ == "__main__":
    main()
