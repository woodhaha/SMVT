#!/usr/bin/env python3
"""S4-S9 — water-box 100 ns MD diagnostics (renumbered old FigS6-S11).

  S4  per-residue energy decomposition   (old S6)   per_residue_decomp.json
  S5  H-bond occupancy / count           (old S7)   md_master_metrics.json
  S6  pocket contact-distance heatmap    (old S8)   pocket_contacts.json
  S7  docked binding modes               (old S9)   {c}_docked.pdb + vina logs
  S8  PC1xPC2 free-energy landscapes     (old S10)  {c}_pca.npz
  S9  DCCM domain-blocked matrices       (old S11)  SMVT-MD-Analysis/{c}_dccm.npy

All values re-read from the analysis outputs; nothing hard-coded except the
compound set and the 1.8 A bond-drawing heuristic inherited from the old figure.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, r"D:\Researching\SMVT\03_Analysis")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fig_style import apply_style, PALETTE, COLUMN, MM, save_pub, add_panel_label

apply_style()
ANALYSIS = Path(r"D:\Researching\SMVT\MM-GBSA Analysis")
SMVT_MD = Path(r"D:\Researching\SMVT\SMVT-MD-Analysis")
OUT_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
OUT_NPJ = r"D:\Researching\SMVT\npj_submission\figures"

COMPS = ["BIOTIN", "HYDROMORPHONE", "GABAPENTIN_ENACARBIL", "NAFTAZONE",
         "ESKETAMINE", "FUROSEMIDE", "PHENOBARBITAL", "RIBOFLAVIN"]
SHORT = {"NAFTAZONE": "NAF", "BIOTIN": "BIO", "ESKETAMINE": "ESK", "FUROSEMIDE": "FUR",
         "GABAPENTIN_ENACARBIL": "GAB", "HYDROMORPHONE": "HYD", "PHENOBARBITAL": "PHE",
         "RIBOFLAVIN": "RIB"}


def ship(fig, stem, panels):
    files = save_pub(fig, stem, outdir=OUT_FIGS, panels=panels)
    for f in files:
        if f.endswith(".pdf"):
            shutil.copy(f, Path(OUT_NPJ) / Path(f).name)
    plt.close(fig)
    print("saved:", stem, panels)


# ─────────────────────────────── S4 ────────────────────────────────
DECOMP = json.load(open(ANALYSIS / "per_residue_decomp.json"))
fig, axes = plt.subplots(1, 2, figsize=(COLUMN, 74 * MM))
STYLE = [("dE_elec", PALETTE["red"], "///", "Electrostatic"),
         ("dE_vdw", PALETTE["blue"], "...", "van der Waals"),
         ("dE_total", PALETTE["gray"], "", "Total")]
for ax, c in zip(axes, ["BIOTIN", "ESKETAMINE"]):
    res = DECOMP[c]["pocket_residues"][:12]
    names = [r["residue"] for r in res]
    x = np.arange(len(names))
    for k, color, hatch, lab in STYLE:
        ax.bar(x + (STYLE.index((k, color, hatch, lab)) - 1) * 0.26,
               [r[k] for r in res], 0.25, color=color, hatch=hatch,
               edgecolor="white", lw=0.3, label=lab)
    ax.set_xticks(x)
    ax.set_xticklabels(names, fontsize=5.5, rotation=90, ha="center")
    ax.set_ylabel("ΔE (kJ/mol)" if c == "BIOTIN" else None)
    ax.set_title(f"{c.title()} — top 12 pocket residues", fontsize=7)
    ax.axhline(0, color="k", lw=0.5)
    ax.grid(axis="y", alpha=0.2)
    # headroom above zero is genuine dead space; the old lower-left legend sat on
    # the GLU91/GLN277 bars in both panels
    ax.set_ylim(min(min(elec) for elec in ([r[k] for r in res] for k, _, _, _ in STYLE)) * 1.10, 140)
    ax.legend(fontsize=5.5, loc="upper right", ncol=3, frameon=False)
    add_panel_label(ax, "ab"[["BIOTIN", "ESKETAMINE"].index(c)], x=-0.10)
ship(fig, "FigS4_SMVT_per_residue_decomp", 2)

# ─────────────────────────────── S5 ────────────────────────────────
MET = json.load(open(ANALYSIS / "md_master_metrics.json"))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(COLUMN, 70 * MM))
x = np.arange(len(COMPS))
for ax, key, ylab, fmt in [(ax1, "hbond_occupancy_pct", "H-bond occupancy (%)", "{v:.0f}%"),
                           (ax2, "hbond_mean_count", "Mean H-bond count", "{v:.1f}")]:
    vals = [MET[c][key] for c in COMPS]
    colors = [PALETTE["blue"] if c == "BIOTIN" else PALETTE["gray"] for c in COMPS]
    hatches = ["xx" if c == "BIOTIN" else "" for c in COMPS]
    ax.bar(x, vals, 0.68, color=colors, hatch=hatches, edgecolor="white", lw=0.4)
    for xi, v in zip(x, vals):
        ax.text(xi, v + max(vals) * 0.02, fmt.format(v=v), ha="center", fontsize=6)
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[c] for c in COMPS], fontsize=6)
    ax.set_ylabel(ylab)
    ax.grid(axis="y", alpha=0.2)
    ax.set_ylim(0, max(vals) * 1.15)
ax1.set_title("Occupancy: fraction of frames with ≥1 contact", fontsize=7)
ax2.set_title("Mean concurrent H-bonds", fontsize=7)
ax1.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=PALETTE["blue"], hatch="xx"),
                    plt.Rectangle((0, 0), 1, 1, fc=PALETTE["gray"])],
           labels=["Biotin (substrate)", "Screened compounds"], fontsize=5.5, loc="upper right")
add_panel_label(ax1, "a", x=-0.10)
add_panel_label(ax2, "b", x=-0.03)
ship(fig, "FigS5_SMVT_hbond_occupancy", 2)

# ─────────────────────────────── S6 ────────────────────────────────
CONTACTS = json.load(open(ANALYSIS / "pocket_contacts.json"))
all_res = []
for c in COMPS:
    for r in CONTACTS[c]["pocket_residues"]:
        if r["residue"] not in all_res:
            all_res.append(r["residue"])
dist_mat = np.full((len(COMPS), len(all_res)), np.nan)
hb = np.zeros((len(COMPS), len(all_res)), bool)
for ci, c in enumerate(COMPS):
    for r in CONTACTS[c]["pocket_residues"]:
        ri = all_res.index(r["residue"])
        dist_mat[ci, ri] = r["dist_A"]
        hb[ci, ri] = bool(r.get("hbond"))
keep = np.sum(~np.isnan(dist_mat), axis=0) >= 4
dist_mat, hb = dist_mat[:, keep], hb[:, keep]
labels = [all_res[i] for i in range(len(all_res)) if keep[i]]
fig, ax = plt.subplots(figsize=(COLUMN, 78 * MM))
cm = matplotlib.colormaps["cividis"].copy()
cm.set_bad("#f0f0f0")
im = ax.imshow(dist_mat, cmap=cm, aspect="auto", vmin=1.5, vmax=6.0)
for ci in range(len(COMPS)):
    for ri in range(len(labels)):
        if hb[ci, ri]:
            ax.plot(ri, ci, marker="*", ls="none", ms=7, mfc="white", mec="k", mew=0.5)
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(labels, fontsize=5.5, rotation=90, ha="center")
ax.set_yticks(range(len(COMPS)))
ax.set_yticklabels([SHORT[c] for c in COMPS], fontsize=6)
ax.set_xlabel("Pocket residue")
ax.set_title("Minimum ligand–residue distance (Å) over 100 ns; ★ = hydrogen bond; "
             "grey cells = no contact recorded", fontsize=7)
fig.colorbar(im, ax=ax, shrink=0.75, label="Distance (Å)")
ship(fig, "FigS6_SMVT_contact_heatmap", 1)  # single plate: no panel letter

# ─────────────────────────────── S7 ────────────────────────────────
def ligand_atoms(name):
    xyz = []
    for l in open(ANALYSIS / f"{name}_docked.pdb"):
        if l.startswith(("ATOM", "HETATM")):
            p = l.split()
            xyz.append([float(p[-5]), float(p[-4]), float(p[-3])])
    return np.array(xyz)


def vina_mode1(name):
    for ln in open(ANALYSIS / f"{name}_vina_log.txt"):
        p = ln.split()
        if p and p[0] == "1" and len(p) > 1:
            try:
                return float(p[1])
            except ValueError:
                pass
    return None


fig, axes = plt.subplots(1, 2, figsize=(COLUMN, 78 * MM))
for ax, (name, color) in zip(axes, [("BIOTIN", PALETTE["blue"]),
                                    ("HYDROMORPHONE", PALETTE["purple"])]):
    xyz = ligand_atoms(name)
    for i in range(len(xyz)):
        for j in range(i + 1, len(xyz)):
            if np.linalg.norm(xyz[i] - xyz[j]) < 1.8:
                ax.plot(*xyz[[i, j], :2].T, "-", color=color, lw=1.0, alpha=0.7)
    ax.scatter(xyz[:, 0], xyz[:, 1], s=18, c=color, edgecolors="k", linewidths=0.3, zorder=5)
    v = vina_mode1(name)
    # paired Vina/MM-GBSA record (per-compound jsons were later overwritten by a
    # different water-box calc; docking_comparison.json keeps the original pairing)
    mg = json.load(open(ANALYSIS / "docking_comparison.json"))[name]["mmgbsa"]
    ax.set_title(f"{name.title()}: Vina {v:.2f}, MM-GBSA {mg:.1f} kcal/mol", fontsize=7)
    ax.set_xlabel("X (Å)")
    ax.set_ylabel("Y (Å)")
    ax.set_aspect("equal")
    ax.grid(alpha=0.15)
add_panel_label(axes[0], "a", x=-0.20)
add_panel_label(axes[1], "b", x=-0.13)
ship(fig, "FigS7_SMVT_binding_modes", 2)

# ─────────────────────────────── S8 ────────────────────────────────
KT = 0.596
fig, axes = plt.subplots(2, 4, figsize=(COLUMN, 104 * MM))
LITE = {"BIOTIN": "Biotin (REF)", "GABAPENTIN_ENACARBIL": "Gabapentin enacarbil",
        "HYDROMORPHONE": "Hydromorphone", "NAFTAZONE": "Naftazone",
        "ESKETAMINE": "Esketamine", "FUROSEMIDE": "Furosemide",
        "PHENOBARBITAL": "Phenobarbital", "RIBOFLAVIN": "Riboflavin"}
sm = None
for i, c in enumerate(COMPS):
    d = np.load(ANALYSIS / f"{c}_pca.npz")
    ax = axes[i // 4, i % 4]
    H, xe, ye = np.histogram2d(d["pc1"], d["pc2"], bins=(50, 50), density=True)
    H = gaussian_filter(H, sigma=1.0)
    H[H < 1e-12] = 1e-12
    FE = -KT * np.log(H)
    FE -= FE.min()
    X, Y = np.meshgrid((xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, indexing="ij")
    sm = ax.contourf(X, Y, FE.T, levels=np.arange(0, 7.5, 0.5), cmap="cividis", extend="max")
    ax.plot(d["pc1"][0], d["pc2"][0], marker="*", ls="none", ms=8, mfc="white",
            mec="k", mew=0.6, label="Start", clip_on=False)
    ax.plot(d["pc1"][-1], d["pc2"][-1], marker="D", ls="none", ms=5, mfc="none",
            mec="k", mew=0.8, label="End", clip_on=False)
    ax.set_xlabel(f"PC1 ({d['var_exp'][0] * 100:.0f}%)", fontsize=6)
    ax.set_ylabel(f"PC2 ({d['var_exp'][1] * 100:.0f}%)", fontsize=6)
    ax.set_title(LITE[c], fontsize=6.5)
    if i == 0:
        ax.legend(fontsize=5.5, loc="upper right")
fig.colorbar(sm, ax=axes, shrink=0.85, label="Free energy (kcal/mol)", pad=0.012)
ship(fig, "FigS8_SMVT_pc12_fel", 1)  # single plate: no panel letter

# ─────────────────────────────── S9 ────────────────────────────────
KEY = ["NAFTAZONE", "ESKETAMINE", "RIBOFLAVIN", "HYDROMORPHONE"]
fig, axes = plt.subplots(2, 2, figsize=(COLUMN, 130 * MM))
im = None
for ax, c in zip(axes.flat, KEY):
    corr = np.load(SMVT_MD / f"{c}_dccm.npy")
    block = 50
    nb = corr.shape[0] // block
    blocked = np.array([[corr[bi * block:(bi + 1) * block, bj * block:(bj + 1) * block].mean()
                         for bj in range(nb)] for bi in range(nb)])
    im = ax.imshow(blocked, cmap="RdBu_r", vmin=-0.4, vmax=0.4, aspect="equal")
    ax.set_xlabel("Residue block (×50 aa)", fontsize=6.5)
    ax.set_ylabel("Residue block (×50 aa)", fontsize=6.5)
    # shared colour scale is kept so panels are comparable; the annotated blocked
    # range says where each panel's structure actually sits on that scale
    lo, hi = float(blocked.min()), float(blocked.max())
    note = f"blocks {lo:+.2f}…{hi:+.2f}" + (", no anti-correlated blocks" if lo > 0 else "")
    # one line ran ~185 pt against a ~190 pt panel slot, so a title always touched
    # its row neighbour and the pair read as a single string; reflowed over two lines
    ax.set_title(f"{c.title()}\n{note}", fontsize=6.5)
fig.colorbar(im, ax=axes, shrink=0.8, label="Pearson correlation", pad=0.02)
ship(fig, "FigS9_SMVT_dccm", 1)  # single plate: no panel letter
