"""Fig. 5 | SMVT virtual screen (main figure, npj SBA; restyle of old Fig7).

Three panels, R4-only population (author decision 2026-11-26) recomputed from
03_Analysis/outputs/screening_master_results.csv: 356 R4 rows -> 352 valid docks
(4 Vina 0.000 no-solution sentinels excluded; the 13 positive-score failures live in
R1-R3 and are out of scope). z-score and hit levels recomputed WITHIN R4; biotin
reference is the R4 meeko-charged -6.82. Bar colour = hit level, redundantly encoded
by hatch and a direct L1/L2/L3 code per bar (greyscale-safe):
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
    "METYRAPONE": "cortisol inhibitor",
}

# carboxyl recognition is the paper's core mechanistic axis (Fig. 6/7): distinguish
# carboxyl-bearing ligands (transported substrates) from carboxyl-free scaffolds
# (barbiturates etc.), so panels (a)/(b) carry that axis rather than only the
# statistical L1-L5 hit levels.
CARBOXYL = Chem.MolFromSmarts("[CX3](=O)[OX2H1,O-]")


def _carboxyl(smiles):
    if pd.isna(smiles):
        return False
    m = Chem.MolFromSmiles(str(smiles))
    return m is not None and m.HasSubstructMatch(CARBOXYL)
# greyscale redundancy: each hit level also gets a distinct hatch (colour is never
# the only encoding), and each bar carries a direct L1/L2/L3 code.
LHATCH = {"L1_Strong": "", "L2_Moderate": "///", "L3_Absolute": "...",
          "L4_BiotinLike": "xxx", "L5_Weak": "\\\\\\", "NonHit": "|||"}


def plabel(ax, letter, x=-0.02, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")


def load(biotin):
    """R4-only population (author decision 2026-11-26): the master file mixes R4
    (chembl_ml_screen, meeko charges, exh 16) with R1-R3 (hand_picked, obabel zero
    charges, exh 8). Restrict to R4, drop the 4 no-solution zeros (356 -> 352 valid),
    and RECOMPUTE z-score and hit levels within R4 (rule from analyze_screening_results.py,
    L4 anchored on the R4 biotin reference)."""
    from scipy import stats
    m = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                 "screening_master_results.csv"))
    df = m[(m["round"] == "R4") & m["best_affinity"].notna()
           & (m["best_affinity"] < 0)].copy()
    df["z_score"] = stats.zscore(df["best_affinity"])
    z, a = df["z_score"], df["best_affinity"]
    lvl = pd.Series("NonHit", index=df.index)
    lvl[z < -2.0] = "L1_Strong"
    lvl[(z < -1.5) & (z >= -2.0)] = "L2_Moderate"
    lvl[(a < -7.0) & (z >= -1.5)] = "L3_Absolute"
    lvl[(a <= biotin) & (a > -7.0) & (z >= -1.5)] = "L4_BiotinLike"
    lvl[(lvl == "NonHit") & (a < -6.0)] = "L5_Weak"
    df["hit_level"] = lvl
    return df.sort_values("best_affinity").reset_index(drop=True)


def panel_a(ax, df, biotin, n_excluded):
    for lv in ["NonHit", "L5_Weak", "L4_BiotinLike", "L3_Absolute", "L2_Moderate",
               "L1_Strong"]:
        s = df[df["hit_level"] == lv]
        ax.scatter(s["best_affinity"], s["z_score"], c=LCOL[lv], s=LSIZE[lv],
                   marker=LMARK[lv], alpha=0.75, edgecolors="none",
                   label=LLBL[lv], zorder=2 if lv != "NonHit" else 1)
    # carboxyl-bearing ligands get an open black ring, on top of the hit-level colour
    carb = df[df["carboxyl"]]
    ax.scatter(carb["best_affinity"], carb["z_score"], s=24, facecolors="none",
               edgecolors="black", linewidths=0.5, marker="o", zorder=4, label=None)
    ax.axhline(-1.5, color="#999999", ls="--", lw=0.7)
    ax.axhline(-2.0, color="#999999", ls="--", lw=0.7)
    ax.axvline(-7.0, color="#999999", ls="--", lw=0.7)
    ax.axvline(biotin, color=PALETTE["blue"], ls=":", lw=1.0)
    ax.set_xlim(-9.3, -5.2)
    ax.set_ylim(-2.6, 0.9)
    ax.text(-7.05, 0.8, "−7.0 threshold", color="#777777", fontsize=5.4,
            va="bottom", ha="right")
    ax.text(biotin + 0.05, 0.8, f"biotin (R4) {biotin:.2f}", color=PALETTE["blue"],
            fontsize=5.6, va="bottom", ha="left")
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
    fps, carb, names, affs = [], [], [], []
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(str(row["smiles"])) if pd.notna(row["smiles"]) else None
        if mol is None:
            continue
        fps.append(list(gen.GetFingerprint(mol)))
        carb.append(bool(row["carboxyl"]))
        names.append(row["name"])
        affs.append(row["best_affinity"])
    fps = np.array(fps)
    carb = np.array(carb)
    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(fps)
    ax.scatter(coords[~carb, 0], coords[~carb, 1], c=PALETTE["gray"], s=5, alpha=0.45,
               marker=".", label="carboxyl-free", zorder=1)
    ax.scatter(coords[carb, 0], coords[carb, 1], c=PALETTE["blue"], s=16, alpha=0.8,
               marker="o", edgecolors="none", label="carboxyl-bearing", zorder=2)
    # annotate three chemically distinct hits (spread in PCA space) to avoid the
    # label pile-up that top-N-by-affinity produces for the clustered barbiturates
    # Esketamine's point sits 0.97 PC2 below Naftazone's, so a label pushed up-right
    # from it landed in the one pushed down-right from Naftazone (audit_text_overlaps
    # 23%); sent down-left instead, away from both.
    show = {"NAFTAZONE": (8, -13, "left"), "ESKETAMINE": (-8, -10, "right"),
            "PHENOBARBITAL": (-6, 6, "right")}
    for i, nm in enumerate(names):
        if nm in show:
            dx, dy, ha = show[nm]
            ax.annotate(nm[:14].capitalize(), (coords[i, 0], coords[i, 1]),
                        fontsize=5.8, ha=ha, va="center", xytext=(dx, dy),
                        textcoords="offset points", color="#222222",
                        bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.85),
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
    for b, h in zip(bars, top["hit_level"]):
        b.set_hatch(LHATCH[h])
    ax.axvline(biotin, color=PALETTE["blue"], ls=":", lw=1.0, zorder=2)
    ax.axvline(0, color="#888888", lw=0.5, zorder=2)
    ax.text(biotin, len(top) - 0.35, f"biotin (R4) {biotin:.2f}", color=PALETTE["blue"],
            fontsize=5.8, va="bottom", ha="center")
    for i, (_, row) in enumerate(top.iterrows()):
        v = row["best_affinity"]
        ax.text(v - 0.10, i, f"{v:.2f} {row['hit_level'][:2]}", va="center",
                ha="right", fontsize=5.8, color="#333333")
        tag = CLINICAL.get(row["name"], "")
        if tag:
            ax.text(0.12, i, tag, va="center", ha="left", fontsize=5.8,
                    color="#333333")
    ax.set_yticks(y)
    ax.set_yticklabels([n[:26] for n in top["name"]], fontsize=6)
    ax.set_xlabel("docking ΔG (kcal/mol)", fontsize=7)
    ax.set_xlim(-9.3, 2.5)
    ax.text(0.12, len(top) - 0.35, "clinical use", fontsize=5.8, color="#333333",
            va="bottom", ha="left", style="italic")
    # decode the bar-colour split standalone (hit level; thresholds defined in a)
    ax.set_title("top-20 by ΔG · bar colour = hit level: navy L1 strong, blue L2 moderate, "
                 "green L3 absolute", fontsize=6.0, fontweight="normal",
                 color="#333333", pad=3)
    style_axis(ax)
    plabel(ax, "c", x=-0.197, y=1.12)


def main():
    master = pd.read_csv(os.path.join(ROOT, "03_Analysis", "outputs",
                                      "screening_master_results.csv"))
    biotin = float(master.loc[master["name"] == "BIOTIN", "best_affinity"].iloc[0])  # R4 charged
    df = load(biotin)
    df["carboxyl"] = df["smiles"].apply(_carboxyl)
    n_total = int(((master["round"] == "R4") & master["best_affinity"].notna()).sum())
    n_excluded = n_total - len(df)
    print(f"R4 {n_total} rows -> {len(df)} valid docks ({n_excluded} failed excluded); "
          f"biotin reference {biotin:.3f}")
    print("R4 hit levels:", df["hit_level"].value_counts().to_dict())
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
