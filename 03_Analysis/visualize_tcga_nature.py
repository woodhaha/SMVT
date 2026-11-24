"""Fig1 — Pan-cancer SLC5A6 expression + independent protein confirmation.

Canonical Fig1 generator per npj_submission/FIGURE_PLAN.md (2026-11-24):
  a  tumour-vs-normal box plots, 21 TCGA types (real per-sample values)
  b  log2FC forest with 95% CI (Welch t on the same per-sample values)
  c  CPTAC mass-spec tumour vs adjacent normal, 10 cancer types (HPA bulk TSV)
  d  pan-cancer expression heatmap (top-60 samples per group)
The volcano panel was dropped: it plotted the same two quantities as the forest.

Sources (no hardcoded statistics):
  03_Analysis/outputs/pancan_de.csv        DE table (MW p, BH-FDR sig)
  03_Analysis/data/slc5a6_tn.json          per-sample log2(FPKM+1), TOIL TCGA
  02_Data/HPA/extract/cancer_cptac_axis.tsv  CPTAC protein logFC / p_adj
The script re-asserts that the cache reproduces the DE table before drawing.
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from fig_style import apply_style, PALETTE, CMAP, save_pub, add_panel_label, COLUMN

FIGDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")
apply_style()

# ---------------- data ----------------
de = pd.read_csv(os.path.join(HERE, "outputs", "pancan_de.csv"))
de = de.sort_values("log2FC", ascending=True).reset_index(drop=True)
n = len(de)
assert n == 21, f"expected 21 TCGA types, got {n}"

cache = os.path.join(HERE, "data", "slc5a6_tn.json")
if not os.path.exists(cache):
    sys.exit("missing 03_Analysis/data/slc5a6_tn.json (per-sample cache; "
             "built from TOIL TcgaTargetGtex RSEM FPKM — see git history of "
             "fig_pancan_de.py for the extraction)")
T = json.load(open(cache))

cptac = pd.read_csv(os.path.join(ROOT, "02_Data", "HPA", "extract",
                                 "cancer_cptac_axis.tsv"), sep="\t")
slc = cptac[cptac.Gene == "ENSG00000138074"].copy()
slc["p"] = pd.to_numeric(slc.pval_adj, errors="coerce")
slc["logFC"] = pd.to_numeric(slc.logFC, errors="coerce")
slc = slc.sort_values("logFC").reset_index(drop=True)

# ---------------- recompute + consistency checks ----------------
tumors = {c: np.asarray(T["tumors"][c]) for c in de.cancer}
normals = {c: np.asarray(T["normals"][c]) for c in de.cancer}
lo = np.empty(n); hi = np.empty(n)
for i, r in de.iterrows():
    t, nn = tumors[r.cancer], normals[r.cancer]
    assert len(t) == r.n_t and len(nn) == r.n_n, f"cache n mismatch {r.cancer}"
    d = t.mean() - nn.mean()
    assert abs(d - r.log2FC) < 0.0011, f"log2FC mismatch {r.cancer}"
    p_mw = stats.mannwhitneyu(t, nn, alternative="two-sided").pvalue
    assert np.isclose(p_mw, r.pval, rtol=1e-6), f"MW p mismatch {r.cancer}"
    vt, vn = t.var(ddof=1) / len(t), nn.var(ddof=1) / len(nn)
    se = np.sqrt(vt + vn)
    df = se**4 / (vt**2 / (len(t) - 1) + vn**2 / (len(nn) - 1))
    hw = stats.t.ppf(0.975, df) * se
    lo[i], hi[i] = d - hw, d + hw
# BH-FDR reproduces the sig column
p = de.pval.values; m = len(p)
bh = np.empty(m); prev = 1.0
for rank, idx in enumerate(np.argsort(p)[::-1]):
    prev = min(prev, p[idx] * m / (m - rank)); bh[idx] = prev
assert ((bh < 0.05) == (de.sig == "*")).all(), "sig column is not BH<0.05"
print(f"checks OK: 21 types, MW p + BH-FDR reproduced; Welch CI "
      f"[{lo.min():.3f}, {hi.max():.3f}]")

# Unicode sub/superscripts: mathtext $_2$ / $^{-17}$ render at ~0.7x font size
# and breach the 5 pt printed floor at 6-7 pt labels.
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(p):
    m_, e = f"{p:.1e}".split("e")
    return f"{m_}×10{str(int(e)).translate(SUP)}"


C_UP, C_DN, C_NS = PALETTE["red"], PALETTE["blue"], PALETTE["gray"]
sig_up = (de.log2FC > 0) & (de.sig == "*")
sig_dn = (de.log2FC < 0) & (de.sig == "*")
row_col = np.where(sig_up, C_UP, np.where(sig_dn, C_DN, C_NS))

# ---------------- figure ----------------
fig = plt.figure(figsize=(COLUMN, 196 / 25.4))
gs = fig.add_gridspec(3, 1, height_ratios=[0.92, 1.42, 1.0])
gs_ab = gs[1].subgridspec(1, 2, width_ratios=[0.46, 0.54])

# ---- a: box plots, 21 types ----
axa = fig.add_subplot(gs[0])
ymax = 0.0
for i, r in de.iterrows():
    pt, pn = 2.8 * i + 0.7, 2.8 * i + 1.7
    axa.boxplot(tumors[r.cancer], positions=[pt], widths=0.85,
                patch_artist=True, showfliers=False,
                boxprops=dict(facecolor=C_UP, alpha=0.75, linewidth=0.5),
                whiskerprops=dict(linewidth=0.5), capprops=dict(linewidth=0.5),
                medianprops=dict(color="black", linewidth=0.8))
    axa.boxplot(normals[r.cancer], positions=[pn], widths=0.85,
                patch_artist=True, showfliers=False,
                boxprops=dict(facecolor="#DEEBF7", edgecolor=C_DN,
                              hatch="///", linewidth=0.5),
                whiskerprops=dict(color=C_DN, linewidth=0.5),
                capprops=dict(color=C_DN, linewidth=0.5),
                medianprops=dict(color="black", linewidth=0.8))
    ymax = max(ymax, tumors[r.cancer].max(), normals[r.cancer].max())
    if r.sig == "*":
        ytop = max(tumors[r.cancer].max(), normals[r.cancer].max()) + 0.12
        axa.plot([pt, pt, pn, pn], [ytop, ytop + 0.08, ytop + 0.08, ytop],
                 color="k", linewidth=0.5)
        axa.text((pt + pn) / 2, ytop + 0.1, "*", ha="center", va="bottom",
                 fontsize=7, fontweight="bold")
axa.set_xticks([2.8 * i + 1.2 for i in range(n)])
axa.set_xticklabels(de.cancer, rotation=90, fontsize=6)
axa.set_ylabel("log₂(FPKM+1)", fontsize=7)
axa.set_ylim(0, ymax + 0.75)
axa.set_xlim(-0.4, 2.8 * (n - 1) + 2.6)
axa.legend(handles=[Patch(facecolor=C_UP, alpha=0.75, label="Tumour"),
                    Patch(facecolor="#DEEBF7", edgecolor=C_DN, hatch="///",
                          label="Adjacent normal")],
           fontsize=6.5, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2,
           handlelength=1.4)
axa.text(1.0, 1.0, "* BH-FDR < 0.05 (Mann–Whitney U)", transform=axa.transAxes,
         fontsize=6, va="bottom", ha="right", color="#444444")
add_panel_label(axa, "a", x=-0.045, y=1.06)

# ---- b: log2FC forest with 95% CI ----
axb = fig.add_subplot(gs_ab[0, 0])
y = np.arange(n)
for i in range(n):
    axb.plot([lo[i], hi[i]], [y[i], y[i]], color="k", linewidth=0.7, zorder=2)
    mk = "o" if sig_up.iloc[i] else "s" if sig_dn.iloc[i] else "D"
    fc = row_col[i] if de.sig.iloc[i] == "*" else "white"
    axb.scatter(de.log2FC.iloc[i], y[i], s=22, marker=mk, facecolor=fc,
                edgecolor=row_col[i], linewidth=0.8, zorder=3)
axb.axvline(0, color="k", linewidth=0.7)
axb.set_yticks(y)
axb.set_yticklabels([f"{r.cancer} ({r.n_t}/{r.n_n})" for r in de.itertuples()],
                    fontsize=6)
axb.set_ylim(-0.7, n - 0.3)
axb.set_xlim(lo.min() - 0.12, hi.max() + 0.12)
axb.set_xlabel("log₂FC (tumour − normal), 95% CI", fontsize=7)
axb.tick_params(axis="y", length=0)
axb.legend(handles=[
    plt.Line2D([], [], marker="o", ls="", mfc=C_UP, mec=C_UP, ms=4.5,
               label="up, FDR<0.05"),
    plt.Line2D([], [], marker="s", ls="", mfc=C_DN, mec=C_DN, ms=4.5,
               label="down, FDR<0.05"),
    plt.Line2D([], [], marker="D", ls="", mfc="white", mec=C_NS, ms=4.5,
               label="n.s.")], fontsize=6, loc="lower right", handlelength=1.0)
add_panel_label(axb, "b", x=-0.30, y=1.03)

# ---- c: CPTAC protein ----
axc = fig.add_subplot(gs_ab[0, 1])
yc = np.arange(len(slc))
sigc = slc.p < 0.05
axc.axvline(0, color="k", linewidth=0.7)
axc.scatter(slc.logFC[~sigc], yc[~sigc], s=24, facecolor="white",
            edgecolor=C_NS, linewidth=0.9, zorder=3, label="n.s.")
axc.scatter(slc.logFC[sigc], yc[sigc], s=32, color=C_UP, edgecolor="k",
            linewidth=0.5, zorder=4, label="FDR < 0.05")
for i, r in slc.iterrows():
    axc.text(r.logFC + (0.06 if r.logFC >= 0 else -0.06), i, f"{r.logFC:+.2f}",
             va="center", ha="left" if r.logFC >= 0 else "right", fontsize=6,
             color=C_UP if r.p < 0.05 else "#555555",
             fontweight="bold" if r.p < 0.05 else "normal")
axc.set_yticks(yc)
axc.set_yticklabels(slc.Cancer, fontsize=6)
axc.set_ylim(-0.8, len(slc) - 0.2)
axc.set_xlim(slc.logFC.min() - 0.42, slc.logFC.max() + 0.42)
axc.set_xlabel("protein log₂(tumour / adjacent normal), CPTAC", fontsize=7)
axc.tick_params(axis="y", length=0)
axc.legend(fontsize=6, loc="upper left", handlelength=1.0)
hits = slc[sigc].sort_values("logFC", ascending=False)
hit_txt = "\n".join(f"{r.Cancer}: {r.logFC:+.2f}, FDR {sci(r.p)}"
                    for r in hits.itertuples())
axc.text(0.98, 0.04, hit_txt, transform=axc.transAxes, fontsize=6,
         ha="right", va="bottom",
         bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", lw=0.4))
add_panel_label(axc, "c", x=-0.24, y=1.03)

# ---- d: pan-cancer expression heatmap ----
axd = fig.add_subplot(gs[2])
M, G = 60, 5
W = M + G + M
mat = np.full((n, W), np.nan)
tc, nc = [], []
for i, c in enumerate(de.cancer):
    tv = sorted(tumors[c], reverse=True)[:M]
    nv = sorted(normals[c], reverse=True)[:M]
    mat[i, :len(tv)] = tv
    mat[i, M + G:M + G + len(nv)] = nv
    tc.append(len(tv)); nc.append(len(nv))
for s0 in (0, M + G):
    b = mat[:, s0:s0 + M]
    mat[:, s0:s0 + M] = b[:, np.argsort(np.nanmedian(b, axis=0))]
cmp_ = matplotlib.colormaps[CMAP].copy(); cmp_.set_bad("#F0F0F0")
im = axd.imshow(mat, aspect="auto", cmap=cmp_, vmin=1.5, vmax=3.0)
axd.axvline(M - 0.5, color="#333333", linewidth=1.2)
axd.text(M / 2, -1.1, "Tumour", ha="center", fontsize=7, fontweight="bold")
axd.text(M + G + M / 2, -1.1, "Adjacent normal", ha="center", fontsize=7,
         fontweight="bold")
axd.set_yticks(np.arange(n))
axd.set_yticklabels(de.cancer, fontsize=6)
axd.set_xticks([])
axd.set_xlim(-0.5, W + 14)
axd.tick_params(axis="y", length=0)
for i in range(n):
    axd.text(W + 1.0, i, f"n={tc[i]}/{nc[i]}", va="center", fontsize=6,
             color="#555555")
cb = fig.colorbar(im, ax=axd, fraction=0.022, pad=0.012)
cb.set_label("log₂(FPKM+1)", fontsize=7)
cb.ax.tick_params(labelsize=6)
axd.set_xlabel("Top-60 samples per group, columns ordered by median. "
               "Data: TOIL TCGA RSEM FPKM; CPTAC: HPA v26 bulk TSV.",
               fontsize=6, labelpad=3)
add_panel_label(axd, "d", x=-0.045, y=1.09)

# ---------------- save ----------------
STEM = "Fig1_SMVT_TCGA_pan_cancer"
files = save_pub(fig, STEM, outdir=FIGDIR, panels=4)
os.makedirs(NPJDIR, exist_ok=True)
shutil.copy(os.path.join(FIGDIR, STEM + ".pdf"), NPJDIR)
print("wrote:", [os.path.basename(f) for f in files], "+ PDF copied to npj_submission/figures")
print(f"forest: {int(sig_up.sum())} up / {int(sig_dn.sum())} down / "
      f"{n - int(sig_up.sum()) - int(sig_dn.sum())} n.s.")
print("CPTAC significant:", hit_txt.replace("\n", " | "))
plt.close(fig)
