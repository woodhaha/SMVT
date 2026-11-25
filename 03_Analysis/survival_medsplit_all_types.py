"""Median-split Cox for every TCGA cancer type that has a survival table, so the
Benjamini-Hochberg denominator equals the number of hypotheses actually tested.

Why this exists: Table 2's q column is BH over m=33, while
outputs/pancan_survival_corrected.csv's q is BH over m=30. Same Cox p-values, two
denominators, so the table and Fig. S1 disagreed by a uniform 1.1x. The three types
missing from the 30-row file (CESC, LAML, READ) had only a CONTINUOUS-expression p on
record, so m=33 was asserted but never computed for the median-split model. This script
computes it rather than picking a denominator to fit a file.

Self-check built in: the six types reported in Table 2 must reproduce
data/multivariate_survival_results.csv's hr_med/p exactly. If they do not, the cohort
construction has drifted and the extra three types are not comparable.
"""
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

HERE = Path(__file__).resolve().parent
SQLITE = Path(r"C:\Users\woodh\Documents\databases\TCGA.survival.sqlite")
PHENO = Path(r"D:\Researching\CRC_Data_Mining\CRC_GEGES\TcgaTargetGTEX_phenotype.txt")
TOIL = HERE / "data" / "slc5a6_toil_row.tsv"
REF = HERE / "data" / "multivariate_survival_results.csv"
OUT = HERE / "outputs" / "pancan_survival_corrected.csv"

# same disease->abbreviation map the original pan-cancer run used
T2A = {
    "Breast Invasive Carcinoma": "BRCA", "Kidney Clear Cell Carcinoma": "KIRC",
    "Kidney Papillary Cell Carcinoma": "KIRP", "Lung Adenocarcinoma": "LUAD",
    "Thyroid Carcinoma": "THCA", "Head & Neck Squamous Cell Carcinoma": "HNSC",
    "Prostate Adenocarcinoma": "PRAD", "Lung Squamous Cell Carcinoma": "LUSC",
    "Brain Lower Grade Glioma": "LGG", "Skin Cutaneous Melanoma": "SKCM",
    "Stomach Adenocarcinoma": "STAD", "Ovarian Serous Cystadenocarcinoma": "OV",
    "Bladder Urothelial Carcinoma": "BLCA", "Liver Hepatocellular Carcinoma": "LIHC",
    "Acute Myeloid Leukemia": "LAML", "Uterine Corpus Endometrioid Carcinoma": "UCEC",
    "Colon Adenocarcinoma": "COAD", "Sarcoma": "SARC", "Kidney Chromophobe": "KICH",
    "Cervical Squamous Cell Carcinoma": "CESC", "Pancreatic Adenocarcinoma": "PAAD",
    "Esophageal Carcinoma": "ESCA", "Pheochromocytoma & Paraganglioma": "PCPG",
    "Rectal Adenocarcinoma": "READ", "Uveal Melanoma": "UVM", "Thymoma": "THYM",
    "Testicular Germ Cell Tumor": "TGCT", "Cholangiocarcinoma": "CHOL",
    "Uterine Carcinosarcoma": "UCS", "Mesothelioma": "MESO",
    "Diffuse Large B-Cell Lymphoma": "DLBC", "Adrenocortical Carcinoma": "ACC",
    "Glioblastoma Multiforme": "GBM", "Rectum Adenocarcinoma": "READ",
    "Cervical & Endocervical Cancer": "CESC", "Adrenocortical Cancer": "ACC",
}


def bh(p):
    """Benjamini-Hochberg step-up q values."""
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def ci_from(cph, name):
    row = cph.summary.loc[name]
    lo, hi = cph.confidence_intervals_.loc[name]
    return float(np.exp(lo)), float(np.exp(hi)), float(row["p"])


# 1. SLC5A6 expression, TCGA tumour samples only
lines = TOIL.read_text(encoding="utf-8", errors="replace").splitlines()
hdr, vals = lines[0].split("\t")[1:], lines[1].split("\t")[1:]
expr = {}
for s, v in zip(hdr, vals):
    if not s.startswith("TCGA") or not s.endswith(("-01", "-03")):
        continue
    try:
        x = float(v)
    except ValueError:
        continue
    if x >= 0:
        expr[s] = np.log2(x + 1)

ph = pd.read_csv(PHENO, sep="\t", encoding="ISO-8859-1",
                 usecols=["sample", "primary disease or tissue"])
ph["abbrev"] = ph["primary disease or tissue"].map(T2A)
s2c = dict(zip(ph["sample"].astype(str), ph["abbrev"]))
pat = {c: [] for c in set(v for v in s2c.values() if isinstance(v, str))}
for s, v in expr.items():
    a = s2c.get(s)
    if isinstance(a, str):
        pat[a].append((s[:12], v))

conn = sqlite3.connect(SQLITE)
tables = sorted(t for (t,) in conn.execute(
    "SELECT name FROM sqlite_master WHERE type='table' AND name LIKE 'survival.%'"))

rows = []
for tbl in tables:
    abbr = tbl.split(".")[1]
    pairs = dict(pat.get(abbr, []))
    if not pairs:
        continue
    s = pd.read_sql(f'SELECT row_names AS pid, OS, OS_status FROM "{tbl}"', conn)
    s["pid"] = s["pid"].astype(str).str[:12]
    s = s.drop_duplicates("pid")
    m = s.assign(expr=s["pid"].map(pairs)).dropna(subset=["OS", "OS_status", "expr"])
    m = m[(m["OS"].astype(float) > 0)]
    m["ev"] = m["OS_status"].astype(int)
    n = len(m)
    if n < 30:
        continue
    med = m["expr"].median()
    m["hi"] = (m["expr"] >= med).astype(int)
    h, l = m[m.hi == 1], m[m.hi == 0]
    if len(h) < 10 or len(l) < 10:
        continue
    try:
        cph = CoxPHFitter().fit(m[["OS", "ev", "hi"]].rename(
            columns={"OS": "t", "ev": "e", "hi": "x"}), "t", "e")
        hr = float(np.exp(cph.params_["x"]))
        lo, hi, p = ci_from(cph, "x")
    except Exception as exc:                                  # convergence failure
        print(f"  !! {abbr}: {type(exc).__name__}: {exc}")
        continue
    lr = logrank_test(h["OS"], l["OS"], event_observed_A=h["ev"], event_observed_B=l["ev"])
    med_hi = KaplanMeierFitter().fit(h["OS"], h["ev"]).median_survival_time_
    med_lo = KaplanMeierFitter().fit(l["OS"], l["ev"]).median_survival_time_
    rows.append({"cancer": abbr, "n": n, "ev": int(m["ev"].sum()),
                 "med_hi": med_hi, "med_lo": med_lo, "logrank": lr.p_value,
                 "hr": hr, "hr_lo": lo, "hr_hi": hi, "cox_p": p})

df = pd.DataFrame(rows).sort_values("cox_p").reset_index(drop=True)
df["q"] = bh(df.cox_p.values)
m_tests = len(df)

# 2. the assertion that makes the extra three types comparable to the six reported
ref = pd.read_csv(REF).set_index("cancer")
print(f"\n{m_tests} types fitted (survival tables on disk: {len(tables)})")
print("reproducing Table 2 from data/multivariate_survival_results.csv:")
bad = []
for can, r in ref.iterrows():
    if can not in df.index.tolist() and can not in list(df.cancer):
        bad.append((can, "MISSING"))
        continue
    g = df[df.cancer == can].iloc[0]
    for field, want, got in (("hr_med", r.hr_med, g.hr), ("p", r.p, g.cox_p),
                             ("n", r.n, g.n), ("ev", r.ev, g.ev)):
        if abs(float(want) - float(got)) > max(1e-6, abs(float(want)) * 2e-4):
            bad.append((can, f"{field} {got!r} != {want!r}"))
    print(f"  {can:5s} HR {g.hr:8.4f} (ref {r.hr_med:8.4f})   "
          f"p {g.cox_p:.4e} (ref {r.p:.4e})   n {g.n}/{r.n}  ev {g.ev}/{r.ev}")
if bad:
    print("\nREFUSED - cohort construction does not reproduce the reported types:")
    for b in bad:
        print("   ", b)
    sys.exit(1)

# 3. what the three previously-unfitted types do to the correction
prev = pd.read_csv(HERE / "outputs" / "pancan_survival_corrected.csv").cancer.tolist()
extra = df[~df.cancer.isin(prev)]
print(f"\nnewly fitted (were only ever run with continuous expression):")
print(extra[["cancer", "n", "ev", "hr", "cox_p", "q"]].to_string(index=False))

q33 = df.set_index("cancer")["q"]
print("\nTable 2 vs BH over the full tested set:")
for can, r in ref.iterrows():
    print(f"  {can:5s} printed q {r.q:.4g}   recomputed m={m_tests} {q33[can]:.4g}"
          f"   delta {abs(q33[can]/r.q-1)*100:.1f}%")

sig = df[df.q < 0.05]
print(f"\nsignificant at FDR<0.05: {list(sig.cancer)} ({len(sig)})")
print(f"any change to Table 2's membership: "
      f"{sorted(set(sig.cancer)) != sorted(ref.index.tolist())}")

df.to_csv(OUT, index=False)
print(f"\nwrote {OUT}")
