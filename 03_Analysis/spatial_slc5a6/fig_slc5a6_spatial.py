"""FigS26 + statistics: SLC5A6 spatial prevalence in liver (tumour vs paired control)
and pancreas (tumour only), computed by spatial_slc5a6_compute.py.

Conclusion this figure must defend:
  In oesophageal/liver-type tissue sections, SLC5A6-positive spots concentrate in the
  epithelial compartment and are far more prevalent in tumour than in adjacent control
  epithelium, extending the single colorectal atlas result to a second cancer type on an
  independent, spatially resolved platform - while a second tumour type (PDAC) does not
  replicate, which is reported rather than dropped.

Panels:
  a  LIHC epithelial spots: % SLC5A6-positive, tumour vs control, with Fisher exact.
  b  LIHC all nine compartment x section combinations (shows the compartment gradient).
  c  PDAC five tumours, prevalence by compartment (the non-replication).

Honesty notes carried into the caption: mean CPM does not track prevalence (rare
positives with high counts dominate the mean), the marker classifier leaves 54-67%
of spots unassigned, and KRT19 is absent from these panels.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
SUM = os.path.join(HERE, "outputs", "spatial_slc5a6_summary.csv")
META = os.path.join(HERE, "outputs", "spatial_slc5a6_spot_classes.csv")
sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
from fig_style import apply_style, PALETTE, save_pub, check_text_floor, DOUBLE

OUTDIR = r"D:\Researching\SMVT\04_Manuscript\figures"
apply_style()
df = pd.read_csv(SUM)
meta = pd.read_csv(META)


def fisher_epi(sample_a, sample_b):
    """Tumour vs control epithelial spot positivity, 2x2 Fisher on spot counts."""
    out = []
    for s in (sample_a, sample_b):
        r = df[(df["sample"] == s) & (df["compartment"] == "epithelial")].iloc[0]
        n = int(r["n_spots"])
        k = int(round(r["pct_spots_SLC5A6_pos"] / 100 * n))
        out.append((k, n - k, n, r["pct_spots_SLC5A6_pos"]))
    (k1, f1, n1, p1), (k2, f2, n2, p2) = out
    or_, pv = stats.fisher_exact([[k1, f1], [k2, f2]])
    return dict(tumour_pct=p1, control_pct=p2, n_tumour=n1, n_control=n2,
                odds_ratio=or_, p=pv, k_tumour=k1, k_control=k2)


pairs = [("Tumor1", "Control1"), ("Tumor2", "Control2")]
res = {f"{a}-{b}": fisher_epi(a, b) for a, b in pairs}
print("=== LIHC epithelial: tumour vs paired control ===")
for k, v in res.items():
    print(f"  {k:18s} {v['tumour_pct']:5.1f}% (n={v['n_tumour']}) vs "
          f"{v['control_pct']:4.1f}% (n={v['n_control']})  OR={v['odds_ratio']:.1f}  "
          f"p={v['p']:.2e}")

# pooled test across both tumour/control pairs
kt = sum(v["k_tumour"] for v in res.values()); nt = sum(v["n_tumour"] for v in res.values())
kc = sum(v["k_control"] for v in res.values()); nc = sum(v["n_control"] for v in res.values())
or_pool, p_pool = stats.fisher_exact([[kt, nt - kt], [kc, nc - kc]])
print(f"  pooled             {100*kt/nt:5.1f}% (n={nt}) vs {100*kc/nc:4.1f}% (n={nc})  "
      f"OR={or_pool:.1f}  p={p_pool:.2e}")

pdac = df[(df.project == "PDAC") & (df.compartment.isin(["epithelial", "stromal"]))]
w = pdac.pivot(index="sample", columns="compartment", values="pct_spots_SLC5A6_pos")
u, p_mw = stats.mannwhitneyu(w["epithelial"], w["stromal"], alternative="greater")
print(f"\n=== PDAC epithelial vs stromal across 5 tumours: p={p_mw:.3f} "
      f"(epithelial mean {w['epithelial'].mean():.1f}% vs stromal {w['stromal'].mean():.1f}%) ===")

fig = plt.figure(figsize=(DOUBLE, 78 / 25.4))
gs = fig.add_gridspec(1, 3, wspace=0.55, width_ratios=[1.0, 1.35, 1.25])

axa = fig.add_subplot(gs[0, 0])
labels, vals, errs = [], [], []
for a, b in pairs:
    v = res[f"{a}-{b}"]
    labels += [f"{a}\n(epi)", f"{b}\n(epi)"]
    vals += [v["tumour_pct"], v["control_pct"]]
    errs += [0, 0]
x = np.arange(len(labels))
cols = [PALETTE["red"], PALETTE["gray"], PALETTE["red"], PALETTE["gray"]]
axa.bar(x, vals, color=cols, edgecolor="k", linewidth=0.5, width=0.68)
axa.set_xticks(x); axa.set_xticklabels(labels, fontsize=6)
axa.set_ylabel("% epithelial spots SLC5A6-positive")
axa.set_title("a  LIHC tumour vs paired control", loc="left", fontsize=8)
for xi, v in zip(x, vals):
    axa.text(xi, v + 1.0, f"{v:.1f}%", ha="center", fontsize=6)
axa.set_ylim(0, max(vals) * 1.55)
axa.text(0.03, 0.93, f"pooled OR {or_pool:.0f}\np = {p_pool:.1e}", transform=axa.transAxes,
         fontsize=6, va="top",
         bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCCCCC", lw=0.4))

axb = fig.add_subplot(gs[0, 1])
li = df[(df.project == "LIHC") & (df.compartment.isin(["epithelial", "stromal"]))].copy()
order = ["epithelial", "stromal"]
li["compartment"] = pd.Categorical(li.compartment, order)
li = li.sort_values(["section_type", "sample", "compartment"], ascending=[False, True, False])
y = np.arange(len(li))
# marker cannot be vectorised per point in scatter, so one call per compartment
for comp, mkr, size in (("epithelial", "o", 30), ("stromal", "s", 16)):
    sel = li.compartment == comp
    axb.scatter(li.pct_spots_SLC5A6_pos[sel], y[sel], s=size, marker=mkr,
                c=[PALETTE["red"] if st == "tumour" else PALETTE["gray"]
                   for st in li.section_type[sel]],
                edgecolor="k", linewidth=0.4, zorder=3)
axb.set_yticks(y)
axb.set_yticklabels([f"{s} · {str(c)[:4]}" for s, c in zip(li["sample"], li["compartment"])],
                    fontsize=5.8)
axb.set_xlabel("% spots SLC5A6-positive")
axb.set_title("b  LIHC by compartment and section", loc="left", fontsize=8)
axb.text(0.98, 0.06, "red = tumour section\ngrey = control section\ncircle = epithelial  square = stromal",
         transform=axb.transAxes, fontsize=5.6, ha="right", va="bottom",
         bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCCCCC", lw=0.4))

axc = fig.add_subplot(gs[0, 2])
for i, comp in enumerate(["epithelial", "stromal"]):
    v = pdac[pdac.compartment == comp].sort_values("sample")
    axc.barh(np.arange(len(v)) + i * 0.34, v.pct_spots_SLC5A6_pos, height=0.32,
             color=PALETTE["blue"] if comp == "epithelial" else PALETTE["gray"],
             edgecolor="k", linewidth=0.4, label=comp)
axc.set_yticks(np.arange(len(v)) + 0.17)
axc.set_yticklabels([str(s).replace("GSM8443", "").replace("_PDAC-", " PDAC-")
                     for s in v["sample"]], fontsize=5.8)
axc.set_xlabel("% spots SLC5A6-positive")
axc.set_xlim(0, max(pdac.pct_spots_SLC5A6_pos) * 1.35)
axc.set_title("c  PDAC: no compartment gradient", loc="left", fontsize=8)
axc.legend(fontsize=5.8, loc="upper right", frameon=False)
axc.text(0.02, 0.06, f"epithelial vs stromal across 5 tumours\nMann-Whitney p = {p_mw:.2f}",
         transform=axc.transAxes, fontsize=5.6,
         bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCCCCC", lw=0.4))

for ax in fig.axes:
    ax.tick_params(labelsize=6)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

low = check_text_floor(fig, print_mm=183)
files = save_pub(fig, os.path.join(OUTDIR, "FigS26_SLC5A6_spatial"))
print("\nwrote:", [os.path.basename(f) for f in files])
print("sub-5pt text:", low if low else "none")

stats_out = pd.DataFrame([{"comparison": k, **v} for k, v in res.items()] +
                         [{"comparison": "pooled", "tumour_pct": round(100*kt/nt, 2),
                           "control_pct": round(100*kc/nc, 2), "n_tumour": nt, "n_control": nc,
                           "odds_ratio": or_pool, "p": p_pool, "k_tumour": kt, "k_control": kc}])
stats_out.to_csv(os.path.join(HERE, "outputs", "spatial_slc5a6_stats.csv"), index=False)
print("wrote outputs/spatial_slc5a6_stats.csv")
plt.close(fig)
