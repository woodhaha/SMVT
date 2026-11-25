#!/usr/bin/env python3
"""FigS16 — membrane MM-GBSA energy decomposition.

RETIRED 2026-11-26 by the orchestrator: the figure is withdrawn — its
decomposition terms have no source artefact on this machine (the values existed
only as constants in SMVT_membrane_MD/make_mmgbsa_figures.py), and the tex no
longer references it. The supplement is FigS1-FigS15. Kept for reference only,
this script must not write figures; do not resurrect the file via a fig_si_*.py
glob.
"""
import sys
sys.exit("fig_si_mmgbsa_decomp.py is retired: FigS16 withdrawn (no source "
         "artefact for the membrane MM-GBSA decomposition terms; SI is FigS1-15).")
"""S16_SMVT_MMGGBSA_decomposition — old FigS20, membrane MM-GBSA split terms.

Provenance: these are the ONLY numbers in the repo for the membrane-embedded
MM-GBSA run; SMVT_membrane_MD stores no per-frame energy file and the MD
trajectories (multi-GB dcd) were never re-decomposed after the original
computation. The values below are copied verbatim from
SMVT_membrane_MD/make_mmgbsa_figures.py (which generated the shipped FigS20)
and match the manuscript Results text (biotin -56.7 ... phenobarbital -22.8).
Flagged to the orchestrator as not independently re-computable.
"""
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"

DECOMP = {"Biotin (COO⁻)":       {"EEL": -206.1785, "VDWAALS": -29.5402, "EGB": 184.2337,  "dG": -56.6550},
          "BISCF3 (COO⁻)":       {"EEL": -137.4018, "VDWAALS": -31.3695, "EGB": 118.7044,  "dG": -54.6334},
          "5-HTP (zwitterion)":  {"EEL": -78.2909,  "VDWAALS": -25.9145, "EGB": 71.6545,   "dG": -36.8197},
          "Phenobarbital (neutral)": {"EEL": -14.6292, "VDWAALS": -31.0001, "EGB": 27.0580, "dG": -22.8419}}
ORDER = list(DECOMP)  # strongest -> weakest

fig, ax = plt.subplots(figsize=(COLUMN, 88 * MM))
x = np.arange(len(ORDER))
w = 0.27
clj = [DECOMP[n]["EEL"] + DECOMP[n]["VDWAALS"] for n in ORDER]
gb = [DECOMP[n]["EGB"] for n in ORDER]
dg = [DECOMP[n]["dG"] for n in ORDER]
ax.bar(x - w, dg, w, color="none", edgecolor=PALETTE["navy"], linewidth=1.1,
       hatch="//", label="ΔG total")
ax.bar(x, clj, w, color=PALETTE["blue"], edgecolor="white", lw=0.3,
       label="Coulomb + van der Waals")
ax.bar(x + w, gb, w, color=PALETTE["red"], hatch="..", edgecolor="white", lw=0.3,
       label="GB polar desolvation")
# minus signs as U+2212 to match the tick formatter (audit flags the mix)
def mn(s):
    return s.replace("-", "−")

for xi, v in zip(x - w, dg):
    ax.text(xi, v - 7, mn(f"{v:.1f}"), ha="center", fontsize=6, fontweight="bold")
for xi, v in zip(x, clj):
    ax.text(xi, v + 5, mn(f"{v:.0f}"), ha="center", fontsize=6, color="white", fontweight="bold")
for xi, v in zip(x + w, gb):
    ax.text(xi, v - 8, f"+{v:.0f}", ha="center", fontsize=6, color="white", fontweight="bold")
ax.axhline(0, color="k", lw=0.5)
ax.set_xticks(x)
ax.set_xticklabels([n.replace(" (", "\n(") for n in ORDER], fontsize=6)
ax.set_ylabel("Energy (kcal/mol)")
ax.set_ylim(min(clj) - 20, max(gb) * 1.15)
ax.legend(fontsize=6, loc="upper right", ncol=1)
ax.grid(axis="y", alpha=0.2)

files = save_pub(fig, "FigS16_SMVT_MMGGBSA_decomposition", outdir=OUT_FIGS, panels=1)
for f in files:
    if f.endswith(".pdf"):
        shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
plt.close(fig)
print("saved S16")
