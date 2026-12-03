#!/usr/bin/env python3
"""S1_SMVT_survival — merged old S1 (KM) + S2 (HR forest), same six FDR types.

Panel a: real per-patient Kaplan-Meier curves (lifelines), median split.
Panel b: Cox HR forest with 95% CI. Numbers from pancan_survival_corrected.csv,
the same table the manuscript's Table 2 is built from.
"""
import shutil
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

ROOT = Path(r"D:\Researching\SMVT")
OUT_FIGS = ROOT / "04_Manuscript" / "figures"
OUT_NPJ = ROOT / "npj_submission" / "figures"
PHENO = r"D:\Researching\CRC_Data_Mining\CRC_GEGES\TcgaTargetGTEX_phenotype.txt"
SQLITE = r"C:\Users\woodh\Documents\databases\TCGA.survival.sqlite"

TYPES = {"KIRC": "Kidney Clear Cell Carcinoma", "LGG": "Brain Lower Grade Glioma",
         "ACC": "Adrenocortical Cancer", "UVM": "Uveal Melanoma",
         "MESO": "Mesothelioma", "SARC": "Sarcoma"}

surv = pd.read_csv(ROOT / "03_Analysis/outputs/pancan_survival_corrected.csv")
sig = surv[surv.cancer.isin(TYPES)].sort_values("q").reset_index(drop=True)

lines = open(ROOT / "03_Analysis/data/slc5a6_toil_row.tsv", encoding="utf-8").read().splitlines()
hdr = lines[0].split("\t")[1:]
vals = lines[1].split("\t")[1:]
expr = {}
for s, v in zip(hdr, vals):
    try:
        x = float(v)
        if x >= 0:
            expr[s] = np.log2(x + 1)
    except ValueError:
        pass

pheno = pd.read_csv(PHENO, sep="\t", usecols=["sample", "primary disease or tissue", "_sample_type"],
                    encoding="ISO-8859-1")
pheno["sample"] = pheno["sample"].astype(str)
conn = sqlite3.connect(SQLITE)

fig = plt.figure(figsize=(COLUMN, 118 * MM))
gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.05])

# ---- panel a: 2x3 grid of KM curves ----
kax = np.empty((2, 3), dtype=object)
for i, abbrev in enumerate(sig.cancer):
    r = sig.iloc[i]
    ax = kax[i // 3, i % 3] = fig.add_subplot(gs[i // 3, i % 3])
    tum = pheno[(pheno["primary disease or tissue"] == TYPES[abbrev]) &
                (pheno["_sample_type"].isin(["Primary Tumor", "Primary Solid Tumor"]))]
    df = pd.DataFrame({"sample": tum["sample"].tolist()})
    df["pat"] = df["sample"].str[:12]
    df["expr"] = df["sample"].map(expr)
    df = df.dropna(subset=["expr"])
    sdb = pd.read_sql_query(f'SELECT row_names AS sample, OS, OS_status FROM "survival.{abbrev}"', conn)
    sdb["pat"] = sdb["sample"].str[:12]
    sdb = sdb.drop_duplicates(subset="pat").set_index("pat")[["OS", "OS_status"]]
    m = df.join(sdb, on="pat").dropna(subset=["OS", "OS_status"]).copy()
    m["OS"] = m["OS"].astype(float)
    m["OS_status"] = m["OS_status"].astype(int)
    med = m["expr"].median()
    hi, lo = m[m["expr"] >= med], m[m["expr"] < med]
    # High solid / Low dashed: the KM pair was colour-only (verdict confirmed —
    # the dashed span found on the page was the HR=1 reference line, not a curve)
    KaplanMeierFitter().fit(hi["OS"], hi["OS_status"], label=f"High (n={len(hi)})").plot_survival_function(
        ax=ax, color=PALETTE["red"], lw=1.3, ls="-", ci_show=False)
    KaplanMeierFitter().fit(lo["OS"], lo["OS_status"], label=f"Low (n={len(lo)})").plot_survival_function(
        ax=ax, color=PALETTE["blue"], lw=1.3, ls="--", ci_show=False)
    lr = logrank_test(hi["OS"], lo["OS"], event_observed_A=hi["OS_status"], event_observed_B=lo["OS_status"])
    # keep the second title line inside the ~25 mm panel width
    # .1e, not .0e: panel b and Table 2 both print KIRC's q as 1.4e-04, and a 1 s.f.
    # title rounded it to 1e-04, so the same figure disagreed with itself.
    ax.set_title(f"{abbrev} (n={len(m)})\nHR {r.hr:.1f} · q {r.q:.1e}", fontsize=7.0)
    ax.set_xlabel("Months")
    ax.set_ylabel("Overall survival" if i % 3 == 0 else None)
    ax.set_ylim(0, 1.05)
    ax.legend(fontsize=7.0, loc="upper right")
add_panel_label(kax[0, 0], "a", x=-0.14)

# ---- panel b: forest ----
fax = fig.add_subplot(gs[:, 3])
ypos = np.arange(len(sig))[::-1]
hrs = sig.hr.to_numpy()
lo_ci, hi_ci = sig.hr_lo.to_numpy(), sig.hr_hi.to_numpy()
fax.errorbar(hrs, ypos, xerr=[hrs - lo_ci, hi_ci - hrs], fmt="D", ms=4.5,
             color=PALETTE["blue"], ecolor=PALETTE["blue"], capsize=2.5, lw=0.9)
fax.axvline(1, color="gray", ls="--", lw=0.8)
fax.set_yticks(ypos)
fax.set_yticklabels([f"{c} (q={q:.1e})" for c, q in zip(sig.cancer, sig.q)])
fax.set_xscale("log")
# log minors otherwise print 10^-style single digits at ~4.9 pt (seen on the
# first render); keep only the major ticks readable.
fax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
fax.set_xticks([1, 2, 5, 10])
fmt = matplotlib.ticker.ScalarFormatter()
fmt.set_scientific(False)
fax.xaxis.set_major_formatter(fmt)
# was "Cox HR, 95% CI (log)" — centered under the axis it reached x=147.3 mm
# on the 147.1 mm canvas; the last glyph clipped in print (audit: outside-canvas text).
fax.set_xlabel("HR (95% CI, log)")
fax.set_title("HR > 1 = worse OS", fontsize=7)
fax.grid(axis="x", alpha=0.2)
add_panel_label(fax, "b", x=-0.12)

files = save_pub(fig, "FigS1_SMVT_survival", outdir=str(OUT_FIGS), panels=2)
conn.close()
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, OUT_NPJ / Path(f).name)
plt.close(fig)
print("saved:", [Path(f).name for f in files])
