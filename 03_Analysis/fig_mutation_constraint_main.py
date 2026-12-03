"""Fig3 (new main set): SLC5A6 is not mutation-driven and not cell-autonomously essential.

Contract: npj_submission/FIGURE_PLAN.md (2026-11-24). Merges old Fig3
(fig_mutation_final.py) + old Fig4 (fig4_mutation_vs_expression.py) and adds the
two text-only results as panels:
  (a) somatic mutation frequency per TCGA cancer type (MC3 MAF, patient-level)
  (b) lollipop of non-silent mutation positions over the 635-aa protein
  (c) ESM-2 composite pathogenicity percentile vs distance from the biotin site
      (outputs/esm_mutations_structural.csv, PDB 26va; 71 mapped somatic variants)
  (d) DepMap Chronos gene-effect distribution vs the -0.5 common-essential cut
      (per-line cache: drug_sensitivity/outputs/slc5a6_crispr_per_line.csv,
       built once from CRISPRGeneEffect.csv column "SLC5A6 (8884)" + Model.csv)

All statistics are recomputed here from the source tables; nothing is copied
from the manuscript text. Run with the pythoncore-3.14 runtime, NOT smvt-md.
"""
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig_style import apply_style, PALETTE, MM, COLUMN, save_pub, add_panel_label

apply_style()

ROOT = r"D:\Researching\SMVT"
MAF = os.path.join(ROOT, r"02_Data\cleaned\slc5a6_mc3_maf.csv")
STRUCT = os.path.join(ROOT, r"03_Analysis\outputs\esm_mutations_structural.csv")
FINAL = os.path.join(ROOT, r"04_Manuscript\figures")
NPJ = os.path.join(ROOT, r"npj_submission\figures")
PER_LINE = os.path.join(ROOT, r"03_Analysis\drug_sensitivity\outputs\slc5a6_crispr_per_line.csv")
STEM = "Fig3_SMVT_mutation_constraint"

# MC3 PanCancer Atlas cohort denominator (predict_mutations.py: 10,967 samples).
MC3_SAMPLES = 10967
ESSENTIAL_CUT = -0.5

# ── (a/b) mutation data ──────────────────────────────────────────────────────
# code_map (barcode center code -> TCGA type, GDC-resolved) and samples_std
# (patient-level PanCancer Atlas denominators) live in fig_mutation_final.py;
# reuse them the same way fig4_mutation_vs_expression.py does, so the mapping
# has a single source of truth. That module draws on import, so extract literals.
_src = open(os.path.join(ROOT, r"03_Analysis\fig_mutation_final.py"), encoding="utf-8").read()
code_map = eval(re.search(r"code_map = (\{.*?\n\})", _src, re.S).group(1))
samples_std = eval(re.search(r"samples_std = (\{[^}]*\})", _src, re.S).group(1))

maf = pd.read_csv(MAF, sep="\t", dtype=str)
maf["Cancer"] = maf["Tumor_Sample_Barcode"].apply(lambda b: code_map.get(b.split("-")[1], "OTHER"))
assert (maf["Cancer"] == "OTHER").sum() == 0, "unmapped barcode center code"
maf["patient"] = maf["Tumor_Sample_Barcode"].str[:12]

n_mut, n_pat = len(maf), maf["patient"].nunique()
rates = {}
for c, n in samples_std.items():
    sub = maf[maf["Cancer"] == c]
    m = sub["patient"].nunique() if len(sub) else 0
    rates[c] = {"n_mut": m, "N": n, "rate": 100 * m / n}
rates = pd.DataFrame(rates).T.sort_values("rate", ascending=False)

# non-silent classes for the lollipop
CLS = {"Missense_Mutation": "Missense", "Nonsense_Mutation": "Truncating",
       "Frame_Shift_Del": "Truncating", "Splice_Site": "Splice", "In_Frame_Del": "In-frame"}
ns = maf[maf["Variant_Classification"].isin(CLS)].copy()
ns["Class"] = ns["Variant_Classification"].map(CLS)


def parse_pos(h):
    if not isinstance(h, str) or h == ".":
        return None
    m = re.search(r"p\.([A-Za-z]{3}|[A-Z])(\d+)", h.split("/")[0])
    return int(m.group(2)) if m else None


ns["pos"] = ns["HGVSp_Short"].apply(parse_pos)
ns = ns.dropna(subset=["pos"])
ns["pos"] = ns["pos"].astype(int)
counts = ns.groupby(["pos", "Class"]).size()

v120i = maf[maf["HGVSp_Short"] == "p.V120I"]["patient"].nunique()
pos120 = ns[ns["pos"] == 120]["patient"].nunique()
print(f"[a] {n_mut} mutations / {n_pat} patients; burden {100*n_pat/MC3_SAMPLES:.1f}% of {MC3_SAMPLES}")
print(f"[a] per-type rates (%): {rates['rate'].round(2).to_dict()}")
print(f"[a] types with >=1 mutation: {(rates['n_mut']>0).sum()}; below 2%: {((rates['rate']<2)&(rates['n_mut']>0)).sum()}")
print(f"[b] non-silent events plotted: {len(ns)} of {sum(maf['Variant_Classification'].isin(CLS))}")
print(f"[b] V120I patients: {v120i}; position-120 patients (V120I+V120F): {pos120}")

# ── (c) ESM-2 pathogenicity vs structure distance ────────────────────────────
esm = pd.read_csv(STRUCT)
som = esm[esm["hgvsp"] != "p.R123L"].copy()          # 71 mapped somatic variants
ctl = pd.read_csv(os.path.join(ROOT, r"03_Analysis\outputs\esm_pathogenicity_mc3.csv"))
ctl = ctl[ctl["patient"] == "Germline"].iloc[0]      # R123L, percentile from 87-variant ranking
top = som[som["composite_percentile"] <= 25]         # most pathogenic quartile (low = deleterious)
n_far = int((top["struct_dist"] > 10).sum())
rho, pval = stats.spearmanr(som["composite"], som["struct_dist"])
print(f"[c] mapped somatic variants: {len(som)} ({som['pos'].nunique()} residues); "
      f"top quartile n={len(top)}, {n_far}/{len(top)} >10 A ({100*n_far/len(top):.1f}%)")
print(f"[c] Spearman composite vs distance: rho={rho:.3f}, P={pval:.3f}")
print(f"[c] R123L control percentile: {ctl['composite_percentile']:.1f}")

# ── (d) DepMap Chronos, per-line cache ───────────────────────────────────────
if os.path.exists(PER_LINE):
    ess = pd.read_csv(PER_LINE)
else:
    sys.path.insert(0, os.path.join(ROOT, r"03_Analysis\drug_sensitivity"))
    from slc5a6_pharmaco import read_depmap_column, DEPMAP, GENE_COL
    model = pd.read_csv(os.path.join(DEPMAP, "Model.csv"),
                        usecols=["ModelID", "StrippedCellLineName", "OncotreeLineage"])
    ge = read_depmap_column(os.path.join(DEPMAP, "CRISPRGeneEffect.csv"), GENE_COL)
    ess = (model.set_index("ModelID")
           .join(ge.rename("gene_effect"), how="inner")
           .dropna(subset=["gene_effect"]).reset_index())
    ess.to_csv(PER_LINE, index=False)
    print(f"[d] dumped per-line cache -> {PER_LINE}")

by_lin = ess.groupby("OncotreeLineage")["gene_effect"].agg(n="size", mean="mean").sort_values("mean")
n_ess = int((ess["gene_effect"] <= ESSENTIAL_CUT).sum())
print(f"[d] n={len(ess)} lines, mean {ess['gene_effect'].mean():+.3f}, "
      f"median {ess['gene_effect'].median():+.3f}, {n_ess} line(s) <= {ESSENTIAL_CUT}")
print(f"[d] most-negative lineage means:\n{by_lin.head(3).round(3)}")
if n_ess:
    print(ess[ess["gene_effect"] <= ESSENTIAL_CUT][["StrippedCellLineName", "OncotreeLineage", "gene_effect"]].to_string(index=False))

# ── figure ───────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(COLUMN, 118 * MM))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.08])

# (a) mutation frequency per type
ax = fig.add_subplot(gs[0, 0])
c = list(rates.index)
v = rates["rate"].values
ax.bar(range(len(c)), v, color=PALETTE["blue"], width=0.68, edgecolor="white", linewidth=0.3)
ax.axhline(2, color=PALETTE["gray"], ls="--", lw=0.8)
ax.text(len(c) - 0.4, 2.12, "2% passenger threshold", ha="right", fontsize=7, color="#555555")
# label only the two clearly-separated top bars (ESCA 5.95, LUSC 3.77): the
# 3.6/3.4/3.3% cluster is too tight at adjacent positions to label without
# overlap, and its exact values are in the manuscript text + Table tab:mutation.
# Two decimals so the figure matches the manuscript's cited 5.95% / 3.77%.
for i in range(2):
    ax.text(i, v[i] + 0.45, f"{v[i]:.2f}", ha="center", fontsize=7)
ax.set_xticks(range(len(c)))
ax.set_xticklabels(c, rotation=90, fontsize=7)
ax.set_ylabel("Mutated patients (%)")
ax.set_ylim(0, max(v) + 1.1)
ax.text(0.98, 0.97, f"{n_mut} mutations / {n_pat} patients\n"
        f"{100*n_pat/MC3_SAMPLES:.1f}% of {MC3_SAMPLES:,} MC3 samples",
        transform=ax.transAxes, fontsize=6.5, ha="right", va="top")
ax.grid(axis="y", alpha=0.15)
ax.set_axisbelow(True)
add_panel_label(ax, "a")

# (b) lollipop over the 635-aa protein
ax = fig.add_subplot(gs[0, 1])
STYLE = {"Missense": (PALETTE["blue"], "o"), "Truncating": (PALETTE["red"], "v"),
         "Splice": (PALETTE["orange"], "s"), "In-frame": (PALETTE["purple"], "D")}
ymax = int(counts.max())
for cls, (col, mk) in STYLE.items():
    pts = [(p, n) for (p, t), n in counts.items() if t == cls]
    if not pts:
        continue
    ax.vlines([p for p, _ in pts], 0, [n for _, n in pts], color=col, lw=0.6, alpha=0.6)
    ax.scatter([p for p, _ in pts], [n for _, n in pts], color=col, marker=mk, s=14,
               zorder=3, label=cls, edgecolors="white", linewidths=0.3)
# protein schematic: TM helices annotated in esm_pathogenicity_mc3.py (UniProt Q9Y289)
ax.axhspan(-0.62, -0.28, color="#DDDDDD", zorder=1)
for s, e in [(81, 115), (120, 155), (165, 195), (200, 235), (245, 275), (280, 315), (325, 360)]:
    ax.add_patch(plt.Rectangle((s, -0.62), e - s, 0.34, color=PALETTE["gray"], alpha=0.55, zorder=2))
ax.text(2, -0.45, "N", fontsize=7, va="center", color="#333333")
ax.text(633, -0.45, "C", fontsize=7, va="center", ha="right", color="#333333")
ax.text(220, -1.4, "TM1–7", fontsize=7, ha="center", color="#555555")
# label recurrent positions (>=3 events). The 120/136/142 cluster needs three
# heights; 142/553 labels shift sideways so leader lines clear neighbouring text.
lab = ns.groupby("pos").size()
lab = lab[lab >= 3].sort_index()
# 120/136/142 stack vertically near their own positions (short, non-crossing
# leaders); 365 and 553 are vertical; 592 sits top-right clear of the legend.
height = {120: 3.4, 136: 2.0, 142: 0.6, 365: 0.6, 553: 2.0, 592: 3.4}
x_shift = {136: 140, 142: 160, 553: 520, 592: 580}
for i, p in enumerate(lab.index):
    hg = ns[ns["pos"] == p]["HGVSp_Short"].mode().iloc[0].replace("p.", "")
    if p == 120:
        hg = "V120I/F"
    ax.annotate(f"{hg} ({lab[p]})", (p, counts.xs(p, level="pos").sum()),
                xytext=(x_shift.get(p, p), ymax + height.get(p, 0.6 if i % 2 == 0 else 2.0)),
                fontsize=6.5, ha="center", va="bottom",
                arrowprops=dict(arrowstyle="-", lw=0.4, color="#888888"))
ax.set_xlim(0, 640)
ax.set_ylim(-1.9, ymax + 6.2)
ax.set_xlabel("SLC5A6 residue (635 aa)")
ax.set_ylabel("Non-silent events")
ax.legend(fontsize=7, loc="center right", ncol=2, handletextpad=0.3, columnspacing=0.6)
ax.text(0.02, 0.98, f"V120I: {v120i} patients\nposition 120: {pos120}",
        transform=ax.transAxes, fontsize=6.5, va="top", ha="left")
add_panel_label(ax, "b")

# (c) ESM-2 pathogenicity vs biotin-site distance
ax = fig.add_subplot(gs[1, 0])
ax.axhspan(0, 25, color=PALETTE["red"], alpha=0.06)
ax.axvline(10, color=PALETTE["gray"], ls="--", lw=0.8)
rest = som[som["composite_percentile"] > 25]
ax.scatter(rest["struct_dist"], rest["composite_percentile"], s=13, facecolors="white",
           edgecolors=PALETTE["gray"], linewidths=0.6, label="Other quartiles", zorder=3)
ax.scatter(top["struct_dist"], top["composite_percentile"], s=16, color=PALETTE["red"],
           marker="o", label="Top quartile", zorder=4, edgecolors="white", linewidths=0.3)
# stats live in headroom above the data (percentiles cap at 100) so no point
# and no guide line is ever overprinted
ax.text(9.7, 112, "10 Å", fontsize=7, color="#555555", ha="right")
ax.text(0.98, 0.985, f"{len(som)}/86 missense mapped\n"
        f"top quartile: {n_far}/{len(top)} >10 Å\n"
        f"({100*n_far/len(top):.0f}%); ρ = {rho:.3f}, P = {pval:.3f}",
        transform=ax.transAxes, fontsize=6.5, va="top", ha="right")
# R123L control has no structure distance (not in the mapped set): pin the star to
# the left margin at its percentile (marginal reference, not a point) and keep its
# label inside an empty pocket of the plot so it crowds neither ticks nor spine.
ax.plot([-0.02, 0], [ctl["composite_percentile"]] * 2, transform=ax.get_yaxis_transform(),
        color=PALETTE["green"], lw=1.2, clip_on=False, zorder=5)
ax.annotate("R123L control (24th pct)", (0, ctl["composite_percentile"]),
            xycoords=ax.get_yaxis_transform(), xytext=(1.2, 33), textcoords="data",
            fontsize=7, va="bottom", ha="left", color=PALETTE["green"],
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PALETTE["green"]))
ax.set_xlim(0, max(som["struct_dist"]) + 2)
ax.set_ylim(0, 140)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_xlabel("Distance from biotin site (Å, PDB 26va)")
ax.set_ylabel("Composite pathogenicity percentile\n(lower = more deleterious)")
# legend in the headroom above the data, one row: inside the pink band it read
# as part of the data
ax.legend(fontsize=7, loc="upper left", ncol=1, handletextpad=0.3, frameon=False)
add_panel_label(ax, "c")

# (d) DepMap Chronos distribution + lineage means, shared x
sub = gs[1, 1].subgridspec(2, 1, height_ratios=[2.1, 1], hspace=0.12)
axh = fig.add_subplot(sub[0])
lo = np.floor(ess["gene_effect"].min() * 20) / 20 - 0.05
hi = np.ceil(ess["gene_effect"].max() * 20) / 20 + 0.05
axh.hist(ess["gene_effect"], bins=np.arange(lo, hi, 0.05), color=PALETTE["blue"],
         edgecolor="white", linewidth=0.3)
ytop = axh.get_ylim()[1]
# threshold stops at the tallest bar so it never crosses the headroom labels
axh.plot([ESSENTIAL_CUT] * 2, [0, ytop], color=PALETTE["red"], ls="--", lw=0.9)
# headroom above the tallest bar: the stats block must not cover the mass at ~0
axh.set_ylim(0, ytop * 1.32)
axh.set_yticks([0, 100, 200])
axh.text(0.02, 0.97, "−0.5 common-essential cut", transform=axh.transAxes,
         fontsize=7, color=PALETTE["red"], ha="left", va="top")
axh.text(0.97, 0.97, f"n = {len(ess):,} lines\nmean {ess['gene_effect'].mean():+.3f}, "
         f"median {ess['gene_effect'].median():+.3f}\n{n_ess} line ({100*n_ess/len(ess):.1f}%) ≤ −0.5",
         transform=axh.transAxes, fontsize=6.5, ha="right", va="top")
axh.set_ylabel("Cell lines")
axh.set_xlim(lo, hi)
axh.grid(axis="y", alpha=0.15)
axh.set_axisbelow(True)
add_panel_label(axh, "d")
axl = fig.add_subplot(sub[1], sharex=axh)
axl.scatter(by_lin["mean"], range(len(by_lin)), s=11, color=PALETTE["navy"], zorder=3,
            edgecolors="white", linewidths=0.3)
axl.axvline(ESSENTIAL_CUT, color=PALETTE["red"], ls="--", lw=0.9)
worst = by_lin.index[0]
axl.annotate(f"most negative:\n{worst} {by_lin['mean'].iloc[0]:+.3f} (n={int(by_lin['n'].iloc[0])})",
             (by_lin["mean"].iloc[0], 0), xytext=(0.25, 1.5),
             fontsize=7, va="center", ha="left",
             arrowprops=dict(arrowstyle="-", lw=0.4, color="#888888"))
axl.set_yticks([])
axl.set_ylim(len(by_lin) - 0.5, -1.6)
axl.set_xlabel("DepMap Chronos gene effect (CRISPR)")
axl.set_ylabel(f"{len(by_lin)} lineage\nmeans", fontsize=7)
axl.grid(axis="x", alpha=0.15)
axl.set_axisbelow(True)
plt.setp(axh.get_xticklabels(), visible=False)

# ── export ───────────────────────────────────────────────────────────────────
written = save_pub(fig, STEM, outdir=FINAL, panels=4)
os.makedirs(NPJ, exist_ok=True)
shutil.copy(os.path.join(FINAL, STEM + ".pdf"), os.path.join(NPJ, STEM + ".pdf"))
plt.close(fig)
print("saved:", *written, sep="\n  ")
print("PDF copied to", NPJ)
