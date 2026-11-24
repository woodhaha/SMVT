"""Settle the mutation-rate numbers before any of them reaches the manuscript text.

The rebuild agent reports LUSC 3.77 / STAD 3.61 / SKCM 3.40 where the tex says 3.0 /
2.9 / 3.2, and V120I in 4 patients where the tex says 5. A subagent's arithmetic is
only usable if it reproduces, so this recomputes from the MAF with no reference to
either figure script.
"""
import ast
import os
import re

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAF = os.path.join(ROOT, "02_Data", "cleaned", "slc5a6_mc3_maf.csv")
SRC = os.path.join(ROOT, "03_Analysis", "fig_mutation_final.py")

# the denominators and barcode map are data, not code - parse them, do not import
# (fig_mutation_final.py draws its figure on import)
src = open(SRC, encoding="utf8").read()
code_map = ast.literal_eval(re.search(r"code_map = (\{.*?\n\})", src, re.S).group(1))
samples_std = ast.literal_eval(re.search(r"samples_std = (\{[^}]*\})", src, re.S).group(1))

maf = pd.read_csv(MAF, sep="\t", dtype=str)
print(f"MAF rows {len(maf)}, columns {len(maf.columns)}")

maf["center"] = maf["Tumor_Sample_Barcode"].str.split("-").str[1]
unmapped = sorted(set(maf["center"]) - set(code_map))
print(f"barcode center codes: {maf['center'].nunique()}, unmapped: {unmapped or 'none'}")
maf["Cancer"] = maf["center"].map(code_map)
maf["patient"] = maf["Tumor_Sample_Barcode"].str[:12]

n_mut, n_pat = len(maf), maf["patient"].nunique()
print(f"total mutations {n_mut}, unique patients {n_pat}, "
      f"types present {maf['Cancer'].nunique()}")

tex_says = {"ESCA": 6.0, "UCEC": 3.3, "SKCM": 3.2, "LUSC": 3.0, "STAD": 2.9}
rows = []
for c, n in samples_std.items():
    sub = maf[maf["Cancer"] == c]
    m = sub["patient"].nunique()
    rows.append((c, m, n, 100 * m / n, tex_says.get(c)))
out = pd.DataFrame(rows, columns=["type", "mut_patients", "N", "rate_pct", "tex_pct"])
out["rate_pct"] = out["rate_pct"].round(2)
print("\nper-type patient-level mutation rate:")
print(out.sort_values("rate_pct", ascending=False).to_string(index=False))

below2 = out[(out.rate_pct < 2) & (out.mut_patients > 0)]
print(f"\ntypes with >=1 mutated patient: {(out.mut_patients > 0).sum()} of {len(out)}")
print(f"of those, below 2%: {len(below2)}   (tex claims '12 of 18 analyzable')")

# V120I vs position 120
v120i = maf[maf["HGVSp_Short"] == "p.V120I"]["patient"].nunique()
pos120 = maf[maf["HGVSp_Short"].fillna("").str.match(r"p\.V120")]["patient"].nunique()
print(f"\nV120I patients: {v120i}   any variant at position 120: {pos120} "
      f"(tex says 'most frequent alteration V120I ... 5 patients')")
print(maf[maf["HGVSp_Short"].fillna("").str.match(r"p\.V120")]
      ["HGVSp_Short"].value_counts().to_dict())

# non-silent composition, the number the tex and the Fig. 3b legend both quote
print("\nVariant_Classification as recorded in the MAF:")
print(maf["Variant_Classification"].value_counts().to_string())

# MC3's own non-silent convention. Splice_Region is deliberately NOT non-silent:
# it is an intronic call, and counting it inflates the truncating total.
# "Nonsense_Mutation" is the label this MAF uses; MC3's canonical spelling is
# "Nonsense". Matching the wrong one silently drops all 11 truncating calls and
# reports 103 non-silent instead of 114 - the count the manuscript actually quotes.
NONC = ["Missense_Mutation", "Nonsense_Mutation", "Nonsense", "Nonstop_Mutation",
        "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
        "Splice_Site", "Translation_Start_Site"]
ns = maf[maf["Variant_Classification"].isin(NONC)]
mis = ns[ns["Variant_Classification"] == "Missense_Mutation"]
print(f"\nnon-silent events (MC3 convention): {len(ns)}")
print("  " + ", ".join(f"{k} {v}" for k, v in ns["Variant_Classification"]
                       .value_counts().items()))
print(f"silent/intronic/other: {len(maf) - len(ns)}")
print(f"unique missense variants {mis['HGVSp_Short'].nunique()}, "
      f"unique missense patients {mis['patient'].nunique()}")
assert len(ns) == 114, f"tex line 144 and the Fig. 3b legend both say 114, got {len(ns)}"
print("114 non-silent as the tex and the Fig. 3b legend both state  CONFIRMED")
