"""Fig2 — SLC5A6 overexpression is tumour-cell-intrinsic (main figure).

Promoted from FigS23+S25+S26 per npj_submission/FIGURE_PLAN.md: this is the
figure the title's "Tumor-Intrinsic" rests on.

  a  cell-type positivity, GSE178341 (370,115 cells): % SLC5A6+ per population,
     tumour vs normal epithelium Mann-Whitney.
  b  whole-atlas UMAP, SLC5A6 log1p(CPM); cached coordinates reused, NOT recomputed.
  c  Visium HCC: epithelial-spot positivity, tumour vs paired control, pooled Fisher.
  d  Visium PDAC: the NON-replication, drawn as a negative (neutral colours, open
     markers, explicit n.s.) — five tumours, no matched normal tissue.

Sources:
  03_Analysis/outputs/slc5a6_percell_gse178341.csv.gz
  03_Analysis/outputs/umap_gse178341/umap_coordinates.csv.gz  (cached embedding)
  03_Analysis/spatial_slc5a6/outputs/spatial_slc5a6_summary.csv
Every statistic is recomputed here and asserted against the manuscript values.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from fig_style import apply_style, PALETTE, save_pub, add_panel_label, COLUMN

FIGDIR = os.path.join(ROOT, "04_Manuscript", "figures")
NPJDIR = os.path.join(ROOT, "npj_submission", "figures")
apply_style()

per = pd.read_csv(os.path.join(HERE, "outputs", "slc5a6_percell_gse178341.csv.gz"))
um = pd.read_csv(os.path.join(HERE, "outputs", "umap_gse178341",
                              "umap_coordinates.csv.gz"))
sp = pd.read_csv(os.path.join(HERE, "spatial_slc5a6", "outputs",
                              "spatial_slc5a6_summary.csv"))

# ---------------- recompute statistics ----------------
assert len(per) == 370115 and len(um) == 370115, "cell counts changed"
g = per.groupby("group").agg(n=("slc5a6_pos", "size"),
                             pct=("slc5a6_pos", lambda s: 100.0 * s.mean()))
te_pct = g.loc["Tumor epithelial", "pct"]
ne_pct = g.loc["Normal epithelial", "pct"]
epi_pct = 100.0 * per.loc[per.clTopLevel == "Epi", "slc5a6_pos"].mean()
assert abs(te_pct - 28.25) < 0.05 and abs(ne_pct - 6.95) < 0.05
te = per.loc[(per.clTopLevel == "Epi") & (per.SPECIMEN_TYPE == "T"), "log1p_cpm"]
ne = per.loc[(per.clTopLevel == "Epi") & (per.SPECIMEN_TYPE == "N"), "log1p_cpm"]
mw = stats.mannwhitneyu(te, ne, alternative="two-sided", method="asymptotic")
n1, n2 = len(te), len(ne)
allv = np.concatenate([te.values, ne.values])
_, cnt = np.unique(allv, return_counts=True)
N = n1 + n2
sigma = np.sqrt(n1 * n2 / 12 * ((N + 1) - np.sum(cnt**3 - cnt) / (N * (N - 1))))
z = (mw.statistic - n1 * n2 / 2) / sigma
log10p = 2 * stats.norm.logsf(abs(z)) / np.log(10)   # exact p underflows to 0
p_txt = "p < 10⁻³⁰⁰" if log10p < -300 else f"p = {10**log10p:.1e}"
print(f"a: tumour epi {te_pct:.2f}% vs normal epi {ne_pct:.2f}%; MW z={z:.1f}, "
      f"log10(p)={log10p:.0f}")


def fisher_epi(sample_a, sample_b):
    out = []
    for s in (sample_a, sample_b):
        r = sp[(sp["sample"] == s) & (sp.compartment == "epithelial")].iloc[0]
        nn = int(r.n_spots)
        k = int(round(r.pct_spots_SLC5A6_pos / 100 * nn))
        out.append((k, nn - k, nn, r.pct_spots_SLC5A6_pos))
    (k1, f1, n1_, p1), (k2, f2, n2_, p2) = out
    or_, pv = stats.fisher_exact([[k1, f1], [k2, f2]])
    return dict(t_pct=p1, c_pct=p2, k_t=k1, n_t=n1_, k_c=k2, n_c=n2_,
                or_=or_, p=pv)


pairs = [("Tumor1", "Control1"), ("Tumor2", "Control2")]
res = [fisher_epi(a, b) for a, b in pairs]
kt = sum(v["k_t"] for v in res); nt = sum(v["n_t"] for v in res)
kc = sum(v["k_c"] for v in res); nc = sum(v["n_c"] for v in res)
or_pool, p_pool = stats.fisher_exact([[kt, nt - kt], [kc, nc - kc]])
pool_t, pool_c = 100 * kt / nt, 100 * kc / nc
assert abs(pool_t - 35.9) < 0.05 and abs(pool_c - 1.5) < 0.05
assert abs(or_pool - 36.8) < 0.05 and abs(p_pool - 1.75e-67) / 1.75e-67 < 0.01
print(f"c: pooled {pool_t:.2f}% vs {pool_c:.2f}%, OR {or_pool:.2f}, p={p_pool:.2e}")

pdac = sp[(sp.project == "PDAC") & (sp.compartment.isin(["epithelial", "stromal"]))]
w = pdac.pivot(index="sample", columns="compartment",
               values="pct_spots_SLC5A6_pos").sort_index()
_, p2s = stats.mannwhitneyu(w.epithelial, w.stromal, alternative="two-sided")
assert abs(w.epithelial.mean() - 6.21) < 0.05 and abs(p2s - 0.0556) < 0.001
print(f"d: PDAC epi {w.epithelial.mean():.2f}% vs stroma {w.stromal.mean():.2f}%, "
      f"two-sided p={p2s:.4f} (n.s.)")

# ---------------- figure ----------------
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(p):
    m_, e = f"{p:.1e}".split("e")
    return f"{m_}×10{str(int(e)).translate(SUP)}"


C_TE, C_NE = PALETTE["red"], PALETTE["orange"]
fig = plt.figure(figsize=(COLUMN, 168 / 25.4))
gs = fig.add_gridspec(2, 2)

# ---- a: cell-type positivity ----
axa = fig.add_subplot(gs[0, 0])
order = ["Tumor epithelial", "Normal epithelial", "Myeloid", "Strom",
         "TNKILC", "B", "Plasma", "Mast"]
short = {"Tumor epithelial": "Tumour epi.", "Normal epithelial": "Normal epi.",
         "Myeloid": "Myeloid", "Strom": "Stroma", "TNKILC": "T/NK/ILC",
         "B": "B cells", "Plasma": "Plasma", "Mast": "Mast"}
gg = g.loc[order]
cols = [C_TE, C_NE] + [PALETTE["gray"]] * 6
y = np.arange(len(order))
axa.barh(y, gg.pct, color=cols, edgecolor="k", linewidth=0.4, height=0.68,
         hatch=["", "///"] + [""] * 6)
axa.invert_yaxis()
axa.set_yticks(y)
axa.set_yticklabels([f"{short[o]}\nn={int(gg.loc[o, 'n']):,}" for o in order],
                    fontsize=6)
axa.tick_params(axis="y", length=0)
for i, o in enumerate(order):
    # 2 dp: 28.2495% must not print as 28.2% while the text says 28.3%
    axa.text(gg.loc[o, "pct"] + 0.5, i, f"{gg.loc[o, 'pct']:.2f}%",
             va="center", fontsize=6,
             fontweight="bold" if i < 2 else "normal")
axa.set_xlim(0, gg.pct.max() * 1.28)
axa.set_xlabel("% SLC5A6+ cells", fontsize=7)
axa.text(0.98, 0.05, f"tumour vs normal epi:\nMann–Whitney {p_txt}",
         transform=axa.transAxes, fontsize=6, ha="right", va="bottom",
         bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", lw=0.4))
axa.set_title("GSE178341 cell-type positivity", loc="left", fontsize=7)
add_panel_label(axa, "a", x=-0.30, y=1.06)

# ---- b: whole-atlas UMAP (cached coordinates) ----
axb = fig.add_subplot(gs[0, 1])
expr_cmap = LinearSegmentedColormap.from_list(
    "slc", ["#F7F7F7", "#C6DBEF", "#6BAED6", PALETTE["blue"], PALETTE["navy"]])
rng = np.random.default_rng(0)
order_b = rng.permutation(len(um))
sc = axb.scatter(um.UMAP_1[order_b], um.UMAP_2[order_b], s=0.3,
                 c=um.slc5a6_log1p[order_b], cmap=expr_cmap, linewidths=0,
                 vmin=0, vmax=0.6, rasterized=True)
cent = um.groupby("group")[["UMAP_1", "UMAP_2"]].mean()
for grp, row in cent.iterrows():
    axb.annotate(short[grp], (row.UMAP_1, row.UMAP_2), fontsize=6,
                 ha="center", va="center", color="black",
                 bbox=dict(boxstyle="round,pad=0.14", fc="white",
                           ec="#CCCCCC", lw=0.4), annotation_clip=False)
axb.set_xlabel("UMAP_1", fontsize=7)
axb.set_ylabel("UMAP_2", fontsize=7)
axb.tick_params(labelsize=6)
axb.locator_params(nbins=4)
axb.text(0.03, 0.03, f"370,115 cells; epithelial {epi_pct:.1f}% positive",
         transform=axb.transAxes, fontsize=6, va="bottom",
         bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCCCCC", lw=0.4))
cb = fig.colorbar(sc, ax=axb, fraction=0.046, pad=0.02)
cb.set_label("SLC5A6 log₁(CPM)", fontsize=6)
cb.set_ticks([0, 0.2, 0.4, 0.6])
cb.ax.tick_params(labelsize=6)
axb.set_title("SLC5A6 on the atlas embedding", loc="left", fontsize=7)
add_panel_label(axb, "b", x=-0.16, y=1.06)

# ---- c: Visium HCC, tumour vs paired control ----
axc = fig.add_subplot(gs[1, 0])
labels = ["Tumour 1\n(epi)", "Tumour 2\n(epi)", "Control 1\n(epi)", "Control 2\n(epi)"]
vals = [res[0]["t_pct"], res[1]["t_pct"], res[0]["c_pct"], res[1]["c_pct"]]
x = np.arange(4)
axc.bar(x, vals, color=[C_TE, C_TE, PALETTE["gray"], PALETTE["gray"]],
        edgecolor="k", linewidth=0.5, width=0.66,
        hatch=["", "", "///", "///"])
for xi, v in zip(x, vals):
    axc.text(xi, v + 1.0, f"{v:.1f}%", ha="center", fontsize=6)
axc.set_xticks(x)
axc.set_xticklabels(labels, fontsize=6)
axc.set_ylabel("% epithelial spots SLC5A6+", fontsize=7)
axc.set_ylim(0, max(vals) * 1.55)
axc.text(0.03, 0.95, f"pooled {pool_t:.1f}% vs {pool_c:.1f}%\n"
         f"OR {or_pool:.1f}, Fisher p = {sci(p_pool)}",
         transform=axc.transAxes, fontsize=6, va="top",
         bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", lw=0.4))
axc.set_title("Visium HCC: tumour vs paired control", loc="left", fontsize=7)
add_panel_label(axc, "c", x=-0.16, y=1.06)

# ---- d: Visium PDAC — the non-replication, drawn as a negative ----
axd = fig.add_subplot(gs[1, 1])
yd = np.arange(len(w))
for i, s in enumerate(w.index):
    axd.plot([w.loc[s, "epithelial"], w.loc[s, "stromal"]], [i, i],
             color=PALETTE["gray"], linewidth=0.7, linestyle="--", zorder=2)
axd.scatter(w.epithelial, yd, s=26, marker="o", color=PALETTE["gray"],
            edgecolor="k", linewidth=0.5, zorder=3, label="epithelial")
axd.scatter(w.stromal, yd, s=26, marker="s", facecolor="white",
            edgecolor=PALETTE["gray"], linewidth=0.9, zorder=3, label="stromal")
axd.invert_yaxis()
axd.set_yticks(yd)
axd.set_yticklabels([s.replace("GSM8443", "").replace("_PDAC-", " PDAC-")
                     for s in w.index], fontsize=6)
axd.tick_params(axis="y", length=0)
axd.set_xlim(0, 12.5)
# dead band below the five rows: the statistics box lives there, never over a
# data row (it previously covered PDAC-p1, the non-replication's first row)
axd.set_ylim(5.6, -0.5)
axd.set_xlabel("% spots SLC5A6+", fontsize=7)
axd.legend(fontsize=6, loc="upper right", handlelength=1.0)
axd.text(0.02, 0.015, f"epithelial {w.epithelial.mean():.1f}% vs stromal "
         f"{w.stromal.mean():.1f}%\ntwo-sided Mann–Whitney p = {p2s:.3f} (n.s.)\n"
         "no matched normal tissue",
         transform=axd.transAxes, fontsize=6, va="bottom",
         bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", lw=0.4))
axd.set_title("Visium PDAC: does not replicate", loc="left", fontsize=7)
add_panel_label(axd, "d", x=-0.22, y=1.06)

for ax in (axa, axb, axc, axd):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

# ---------------- save ----------------
STEM = "Fig2_SMVT_tumor_intrinsic"
files = save_pub(fig, STEM, outdir=FIGDIR, panels=4)
os.makedirs(NPJDIR, exist_ok=True)
import shutil
shutil.copy(os.path.join(FIGDIR, STEM + ".pdf"), NPJDIR)
print("wrote:", [os.path.basename(f) for f in files],
      "+ PDF copied to npj_submission/figures")
plt.close(fig)
