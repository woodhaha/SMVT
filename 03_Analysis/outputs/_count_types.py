"""How many TCGA cancer types does each analysis actually cover?

The manuscript says "33 cancer types" in eight places, including the abstract and the
Data availability statement, and the figure lanes flagged that predict_mutations.py
counts 32 studies while the survival/expression joins come out at 30 and 21. Those are
different things (studies in MC3, types with survival data, types with matched normal),
so settle each from its own file rather than arguing about one number.
"""
import os

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")

for fname, kind in (("pancan_survival_corrected.csv", "survival"),
                    ("pancan_de.csv", "expression tumour-vs-normal")):
    p = os.path.join(OUT, fname)
    if not os.path.exists(p):
        print(f"{fname}: MISSING")
        continue
    d = pd.read_csv(p)
    tcol = next((c for c in d.columns
                 if c.lower() in ("cancer", "type", "cancer_type", "study",
                                  "cancer_type_code", "tumor_type")), None)
    if tcol is None:
        print(f"{fname}: columns {list(d.columns)[:8]} - no obvious type column")
        continue
    n = d[tcol].nunique()
    print(f"{fname:34s} {kind:26s} rows={len(d):4d} distinct {tcol}={n}")

# MC3 mutation side: how many studies contribute samples to the cohort
maf = pd.read_csv(os.path.join(ROOT, os.pardir, "02_Data", "cleaned",
                               "slc5a6_mc3_maf.csv"), sep="\t", dtype=str)
codes = maf["Tumor_Sample_Barcode"].str.split("-").str[1]
print(f"\nMC3 MAF: {len(maf)} mutations, {maf['Tumor_Sample_Barcode'].str[:12].nunique()} "
      f"patients, {codes.nunique()} distinct barcode centre codes")

# what the tex's own table reports
tex = open(os.path.join(ROOT, os.pardir, "npj_submission", "npj_manuscript.tex"),
           encoding="utf8").read()
import re
print(f'\n"33 cancer types" appears {len(re.findall(r"33 (?:TCGA )?cancer types", tex))} times in the tex')
print('"32" appears in:', sorted(set(re.findall(r"\b32 (?:cancer types|studies|TCGA)", tex))))
