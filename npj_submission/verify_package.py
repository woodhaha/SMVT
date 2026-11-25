"""Machine verifier for the npj submission package: inventory, numbers, hygiene.

Deterministic checks only - each one recomputes from the source files rather than
trusting the manuscript text, so a stale number in the tex fails here instead of
being re-read by another human/LLM pass.

Run from npj_submission/:  python verify_package.py
"""
import hashlib
import os
import re
import sys

import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "npj_manuscript.tex")
FIGDIR = os.path.join(HERE, "figures")
MS_FIGDIR = os.path.join(HERE, os.pardir, "04_Manuscript", "figures")
ANALYSIS = os.path.join(HERE, os.pardir, "03_Analysis")
DATA = os.path.join(HERE, os.pardir, "02_Data", "HPA", "extract")

tex = open(TEX, encoding="utf-8").read()
fails, notes = [], []


def check(label, ok, detail=""):
    (notes if ok else fails).append(f"{'PASS' if ok else 'FAIL'}  {label}" + (f"  [{detail}]" if detail else ""))


# ---------- 1. figure inventory ----------
inc = re.findall(r"\\includegraphics\[[^\]]*\]\{([^}]+)\}", tex)
missing = [p for p in inc if not os.path.exists(os.path.join(HERE, p))]
check(f"includegraphics resolve ({len(inc)} refs)", not missing, "; ".join(missing))

# The reverse direction matters just as much: stage_snapp.py zips figures/*.pdf, so a
# superseded master left in the folder ships to the editor next to the live one.
on_disk = {f"figures/{f}" for f in os.listdir(FIGDIR) if f.endswith(".pdf")}
orphans = sorted(on_disk - set(inc))
check(f"no unreferenced PDFs in figures/ ({len(on_disk)} on disk, {len(inc)} cited)",
      not orphans, "; ".join(os.path.basename(o) for o in orphans))

env_captions = re.findall(r"\\caption\{", tex)
legend_main = sorted({int(m) for m in re.findall(r"\\textbf\{Fig\.~(\d+)\}", tex)})
legend_si = sorted({int(m) for m in re.findall(r"\\textbf\{Fig\.~S(\d+)\}", tex)})
cited_si = sorted({int(m) for m in re.findall(r"Fig\.~S(\d+)", tex)})
cited_main = sorted({int(m) for m in re.findall(r"Fig\.~(\d+)[^0-9]", tex)})
check(f"legend list covers Fig 1-{max(legend_main)} contiguously",
      legend_main == list(range(1, max(legend_main) + 1)), str(legend_main))
check(f"legend list covers Fig S1-S{max(legend_si)} contiguously",
      legend_si == list(range(1, max(legend_si) + 1)),
      f"missing {sorted(set(range(1, max(legend_si)+1)) - set(legend_si))}")
orphan = sorted(set(cited_si) - set(legend_si))
check("every SI figure cited in body has a legend", not orphan, f"orphans: {orphan}")
decl = re.search(r"Supplementary Figures S1--S(\d+)", tex)
check("declared SI range matches the legends",
      decl and int(decl.group(1)) == max(legend_si),
      f"declared S1--{decl.group(1) if decl else '?'}, legends to S{max(legend_si)}")

# ---------- 2. numbers recomputed from source ----------
lin = pd.read_csv(os.path.join(ANALYSIS, "drug_sensitivity", "outputs",
                               "slc5a6_crispr_by_lineage.csv"))
def stat(lineage):
    r = lin[lin.OncotreeLineage == lineage].iloc[0]
    return round(float(r["mean"]), 3), int(r["n"])

for lineage, want_mean, want_n in [("Testis", -0.134, 4), ("Bowel", -0.017, 61),
                                    ("Lung", -0.006, 125)]:
    got = stat(lineage)
    check(f"DepMap {lineage.lower()} mean {want_mean:+.3f} n={want_n}",
          got == (want_mean, want_n), f"got {got}")

scr = pd.read_csv(os.path.join(ANALYSIS, "drug_sensitivity", "outputs",
                               "slc5a6_drug_response_screen.csv"))
tested = scr[scr.rho.notna()]
sig = tested[tested.fdr < 0.05]
check("GDSC2 286 compounds tested", len(tested) == 286, f"{len(tested)}")
check("GDSC2 27 at FDR<0.05", len(sig) == 27, f"{len(sig)}")
check("all significant |rho| <= 0.32", sig.rho.abs().max() <= 0.32,
      f"max {sig.rho.abs().max():.3f}")
cpi = tested[tested.drug == "CPI-637"].iloc[0]
check("CPI-637 rho +0.018 p 0.66", round(cpi.rho, 3) == 0.018 and round(cpi.p, 2) == 0.66,
      f"rho {cpi.rho:.4f}, p {cpi.p:.3f}")
cov = pd.read_csv(os.path.join(ANALYSIS, "drug_sensitivity", "outputs",
                               "ligand_coverage_GDSC2.csv"))
unscreened = int((cov.gdsc2_match == "NOT SCREENED").sum())
check("coverage table = 11 ligands, all NOT SCREENED",
      len(cov) == 11 and unscreened == 11, f"{len(cov)} rows, {unscreened} NOT SCREENED")

# ---------- 2b. screening population ----------
# Fig. 5 is drawn on the R4 screening round only. This drifted twice: first as
# "440 successfully docked" (17 of them failures), then as a pooled 423 that mixed the
# zero-charge pilot round into a charged screening figure.
sm = pd.read_csv(os.path.join(ANALYSIS, "outputs", "screening_master_results.csv"))
r4 = sm[sm["round"] == "R4"]
r4v = r4[r4.best_affinity < 0]
check("screening round is R4-only in the tex (352 usable of 356)",
      len(r4) == 356 and len(r4v) == 352 and "352" in tex,
      f"R4 rows {len(r4)}, usable {len(r4v)}")
check("no '440 compounds ... docked' claim survives",
      not re.search(r"440 compounds (?:were|successfully)", tex),
      "the pooled count was wrong on two grounds")
check("pilot round not pooled into Fig. 5",
      "not pooled" in tex or "reported separately" in tex,
      "tex must say the 84 hand-picked compounds are separate")

# The figure's own self-documenting note went stale when the population changed: the
# panel printed "423 valid docks" while plotting 352. Read the artwork's text back and
# require its stated n to match the recomputed population.
try:
    import fitz
    _p = os.path.join(FIGDIR, "Fig5_SMVT_virtual_screening.pdf")
    _t = fitz.open(_p)[0].get_text() if os.path.exists(_p) else ""
    _stated = re.findall(r"(\d+)\s+valid docks", _t)
    check("Fig. 5's printed note matches the R4 population it plots",
          _stated == [str(len(r4v))] if _stated else False,
          f"panel says {_stated}, data says {len(r4v)}"
          + ("" if _stated else " (no note found - generate it from the frame)"))
except ImportError:
    check("Fig. 5 note cross-check ran", False, "pymupdf unavailable, NOT CHECKED")

# ---------- 2c. Table 2 survival cells ----------
# Every printed cell is recomputed from the two csvs that produced it. This table had
# three independent defects caught by hand on 2026-11-26 (an FDR denominator of 30 in one
# file versus 33 in the other, one row missing the BH step-up, and two cells rounded to
# 1 s.f. inside a 2 s.f. column), so it is no longer trusted by eye.
sv = pd.read_csv(os.path.join(ANALYSIS, "outputs", "pancan_survival_corrected.csv"))
mv = pd.read_csv(os.path.join(ANALYSIS, "data", "multivariate_survival_results.csv"))
check("survival FDR denominator equals the number of cancer types tested",
      len(sv) == 33 and "33 cancer types" in tex, f"{len(sv)} rows in the csv")
check("median-split screen has no continuous-expression residue",
      abs(float(sv[sv.cancer == "ACC"].hr.iloc[0]) - 4.02) < 0.01,
      f"ACC HR {sv[sv.cancer == 'ACC'].hr.iloc[0]}")

_tab = re.search(r"\\label\{tab:survival.*?\}(.*?)\\end\{tabular\}", tex, re.S)
# A row is "KIRC & 528 (173) & 2.07 [1.52--2.82] & $4.0\times10^{-6}$ & ... \\".
# Match the whole row up to the line-ending \\ ; an earlier version used [^\\]+ here,
# which stopped at the backslash inside \times and silently parsed zero rows.
_rows = re.findall(r"^\s*([A-Z]{3,4})\s*&\s*(.*?)\s*\\\\\s*$", _tab.group(1), re.M)


def _nums(cell):
    """Every number in a cell, with LaTeX scientific notation folded into float form."""
    s = (cell.replace("$", "").replace("\\times", "").replace("10^{", "e")
         .replace("}", "").replace("--", " to "))
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e-?\d+)?", s)]


def _sf(x, n):
    return float(f"{float(x):.{n}g}")


# expected: N, events, HR, CI lo, CI hi, Cox P, FDR q, Adj HR, Adj P
_SF = [None, None, 3, 3, 3, 2, 2, 3, 2]
bad_cells = []
for can, body in _rows:
    s = sv[sv.cancer == can].iloc[0]
    a = mv[mv.cancer == can].iloc[0]
    want = [int(s.n), int(s.ev), _sf(s.hr, 3), _sf(s.hr_lo, 3), _sf(s.hr_hi, 3),
            _sf(s.cox_p, 2), _sf(s.q, 2), _sf(a.hr_adj, 3), _sf(a.p_adj, 2)]
    got = _nums(body)
    if len(got) != len(want):
        bad_cells.append(f"{can}: parsed {len(got)} numbers, expected {len(want)}")
        continue
    for i, (g, w) in enumerate(zip(got, want)):
        tol = 0 if _SF[i] is None else max(abs(w) * 10 ** -_SF[i], 1e-12) * 0.51
        if abs(g - w) > tol:
            bad_cells.append(f"{can} col{i+1}: printed {g:g} vs recomputed {w:g}")
check(f"every Table 2 cell matches the deposited survival csvs ({len(_rows)} rows)",
      bool(_rows) and len(_rows) == 6 and not bad_cells, "; ".join(bad_cells[:8]))

# The survival figures read the csv at render time, so a regenerated csv with an
# unre-rendered master is invisible to every other check (this is the same class as the
# stale "423 valid docks" note above). Expectations are computed FROM the csv, never
# hardcoded, so the check cannot go stale the way the values it guards did.
try:
    import fitz as _fz
    _sigq = [f"{v:.1e}" for v in sv[sv.q < 0.05].sort_values("q").q]
    _t1 = _fz.open(os.path.join(FIGDIR, "FigS1_SMVT_survival.pdf"))[0].get_text()
    _miss = [q for q in _sigq if q not in _t1]
    check(f"Fig. S1 prints the csv's own q values ({len(_sigq)})", not _miss,
          f"missing {_miss} - re-run fig_si_survival.py")
    _t13 = _fz.open(os.path.join(FIGDIR, "FigS13_SMVT_survival_vs_expression.pdf"))[0].get_text()
    _nsig = int((sv.q >= 0.05).sum())
    check(f"Fig. S13 population matches the csv (6 significant / {_nsig} not)",
          f"(n={_nsig})" in _t13 and "(n=6)" in _t13 and "n=24" not in _t13,
          "re-run fig_si_survival_vs_expression.py")
except ImportError:
    check("survival figure render cross-check ran", False, "pymupdf unavailable, NOT CHECKED")

cp = pd.read_csv(os.path.join(DATA, "cancer_cptac_axis.tsv"), sep="\t")
cp["pval_adj"] = cp.pval_adj.astype(float); cp["logFC"] = cp.logFC.astype(float)
slc = cp[cp.Gene == "ENSG00000138074"]
col = slc[slc.Cancer == "Colon AC"].iloc[0]
lsc = slc[slc.Cancer == "Lung SQCC"].iloc[0]
check("CPTAC colon logFC +1.05 p 5.6e-17",
      round(col.logFC, 2) == 1.05 and abs(col.pval_adj - 5.64e-17) < 1e-18,
      f"{col.logFC:.4f}, {col.pval_adj:.2e}")
check("CPTAC lung squamous +0.50 p 8.4e-7",
      round(lsc.logFC, 2) == 0.50 and abs(lsc.pval_adj - 8.42e-7) < 1e-8,
      f"{lsc.logFC:.4f}, {lsc.pval_adj:.2e}")

ihc = pd.read_csv(os.path.join(DATA, "normal_ihc_data_axis.tsv"), sep="\t")
s = ihc[ihc.Gene == "ENSG00000138074"].copy()
rank = {"Not detected": 0, "Low": 1, "Medium": 2, "High": 3}
s["r"] = s.Level.map(rank)
best = s.loc[s.groupby("Tissue")["r"].idxmax(), "Level"].value_counts()
counts = {k: int(best.get(k, 0)) for k in ("High", "Medium", "Low", "Not detected")}
check("IHC 45 tissues: Medium 8 / Low 8 / ND 29 / High 0",
      s.Tissue.nunique() == 45 and counts["Medium"] == 8 and counts["Low"] == 8
      and counts["Not detected"] == 29 and counts["High"] == 0, str(counts))

ms = pd.read_csv(os.path.join(DATA, "ms_tissue_axis.tsv"), sep="\t")
ms["det"] = ms.Intensity.notna()
tab = ms.groupby("Gene name")["det"].agg(["sum", "size"])
check("MS SLC5A6 0/20 while axis enzymes 12-20/20",
      tab.loc["SLC5A6", "sum"] == 0 and tab.drop(index="SLC5A6")["sum"].min() >= 12,
      str(tab["sum"].to_dict()))

um = pd.read_csv(os.path.join(ANALYSIS, "outputs", "umap_gse178341",
                              "umap_coordinates.csv.gz"))
te = 100 * um.loc[um.group == "Tumor epithelial", "slc5a6_pos"].mean()
ne = 100 * um.loc[um.group == "Normal epithelial", "slc5a6_pos"].mean()
epi = 100 * um.loc[um.clTopLevel == "Epi", "slc5a6_pos"].mean()
check("UMAP 370,115 cells", len(um) == 370115, f"{len(um)}")
check("UMAP 28.2 / 6.9 / 21.3 percent",
      round(te, 1) == 28.2 and round(ne, 1) == 6.9 and round(epi, 1) == 21.3,
      f"{te:.2f} / {ne:.2f} / {epi:.2f}")

sp = pd.read_csv(os.path.join(ANALYSIS, "spatial_slc5a6", "outputs",
                              "spatial_slc5a6_summary.csv"))
sp_li = sp[(sp.project == "LIHC") & (sp.compartment == "epithelial")]
def _sk(sample):
    r = sp_li[sp_li["sample"] == sample].iloc[0]
    n = int(r["n_spots"])
    return int(round(r["pct_spots_SLC5A6_pos"] / 100 * n)), n
k1, n1 = _sk("Tumor1"); k2, n2 = _sk("Control1")
k3, n3 = _sk("Tumor2"); k4, n4 = _sk("Control2")
kt, nt = k1 + k3, n1 + n3
kc, nc = k2 + k4, n2 + n4
or_p, p_p = fisher_exact([[kt, nt - kt], [kc, nc - kc]])
check("LIHC spatial tumour vs control epithelial 35.9% vs 1.5%",
      round(100 * kt / nt, 1) == 35.9 and round(100 * kc / nc, 1) == 1.5,
      f"{100*kt/nt:.2f}% vs {100*kc/nc:.2f}%")
check("LIHC spatial pooled OR 36.8 p 1.75e-67",
      round(or_p, 1) == 36.8 and abs(p_p - 1.7496e-67) < 1e-69,
      f"OR {or_p:.2f}, p {p_p:.2e}")
sp_pd = sp[(sp.project == "PDAC") & (sp.compartment.isin(["epithelial", "stromal"]))]
sp_w = sp_pd.pivot(index="sample", columns="compartment", values="pct_spots_SLC5A6_pos")
_, p_mw = mannwhitneyu(sp_w["epithelial"], sp_w["stromal"], alternative="greater")
check("PDAC spatial epithelial-stromal MW p 0.028",
      abs(p_mw - 0.0277778) < 1e-6, f"{p_mw:.4f}")

# ---------- 3. packaging hygiene ----------
# Only live lines count: the tex carries an explanatory comment that names
# \bibliographystyle precisely so nobody re-adds it, and a naive substring test
# would report that as a defect.
live = "\n".join(ln for ln in tex.splitlines() if not ln.lstrip().startswith("%"))
for bad, why in [("\\begin{abstract}", "PLOS abstract env left over"),
                 ("authblk", "PLOS author package left over"),
                 ("Author Summary", "PLOS-only section left over"),
                 ("\\bibliographystyle", "doubles the class's \\bibstyle and breaks BibTeX")]:
    check(f"no {bad} ({why})", bad not in live)

m = re.search(r"\\abstract\{(.*?)\n\}", tex, re.S)
n_words = len(m.group(1).split()) if m else -1
check("abstract <= 150 words", 0 < n_words <= 150, f"{n_words} words")

for sec in ["Acknowledgements", "Author contributions", "Competing interests",
            "Data availability", "Code availability", "Ethics",
            "Use of Generative AI"]:
    check(f"Nature-required statement present: {sec}", sec in tex)

stale = []
for f in os.listdir(FIGDIR):
    if not f.endswith(".pdf"):
        continue
    p = os.path.join(FIGDIR, f)
    q = os.path.join(MS_FIGDIR, f)
    if os.path.exists(q):
        h1 = hashlib.md5(open(p, "rb").read()).hexdigest()
        h2 = hashlib.md5(open(q, "rb").read()).hexdigest()
        if h1 != h2:
            stale.append(f)
check("submission figures match the canonical renders (MD5)", not stale, ", ".join(stale))

orcid = re.findall(r"000[09]-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9Xx]", open(
    os.path.join(HERE, "authors.md"), encoding="utf-8").read())
check("corresponding ORCID is the Springer-bound 0009 id",
      "0009-0005-1818-4789" in orcid, str(sorted(set(orcid))))

# ---------- report ----------
print("\n".join(notes))
print("-" * 70)
if fails:
    print("\n".join(fails))
    print(f"\nVERDICT: {len(fails)} FAILURE(S) of {len(fails) + len(notes)} checks")
    sys.exit(1)
print(f"VERDICT: all {len(notes)} checks pass")
