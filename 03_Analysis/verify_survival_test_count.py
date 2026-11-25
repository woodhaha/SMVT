"""Which number of tests produced Table 2's q column: 30 or 33?

The manuscript says "33 cancer types" eight times, including the abstract and the Data
availability statement, but pancan_survival_corrected.csv has 30 rows. Benjamini-Hochberg
q depends on the number of tests, so this is not a wording question: if the table's q
column came from a different m than the one the text states, the stated method is wrong.

Recompute q for the six reported types under each candidate m and see which reproduces
the table.
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "outputs", "pancan_survival_corrected.csv")
if not os.path.exists(CSV):
    raise SystemExit(f"cannot find {CSV}")

# Table 2 as printed in the manuscript: (cancer, Cox P, q as printed)
TABLE = [("KIRC", 4.0e-6, 1.5e-4), ("LGG", 7.1e-5, 1.2e-3), ("ACC", 2.7e-3, 2.2e-2),
         ("MESO", 1.4e-3, 1.5e-2), ("SARC", 3.1e-3, 2.1e-2), ("UVM", 6.1e-3, 3.3e-2)]

d = pd.read_csv(CSV)
pcol = next(c for c in d.columns if c.lower() in ("p", "pvalue", "p_value", "cox_p", "pcox"))
qcol = next((c for c in d.columns if c.lower() in ("q", "fdr", "qval", "p_adjusted",
                                                   "padj", "bh_q")), None)
print(f"{os.path.basename(CSV)}: {len(d)} rows, p column {pcol!r}, q column {qcol!r}")
if qcol:
    print(d[[d.columns[0], pcol, qcol]].head(3).to_string(index=False))


def bh(pvals):
    """Benjamini-Hochberg step-up q values, ties handled by the standard monotone max."""
    p = list(pvals)
    m = len(p)
    order = sorted(range(m), key=lambda i: p[i])
    q = [0.0] * m
    prev = 1.0
    for k in range(m - 1, -1, -1):
        i = order[k]
        val = min(prev, p[i] * m / (k + 1))
        q[i] = val
        prev = val
    return q


print("\nreproducing Table 2's q under each candidate number of tests:")
print(f"{'cancer':8s} {'P (table)':>11s} {'q (table)':>11s} {'q m=30':>11s} "
      f"{'q m=33':>11s} {'q from csv':>12s}")
match30 = match33 = 0
for cancer, p_tab, q_tab in TABLE:
    row = d[d.iloc[:, 0].astype(str).str.upper() == cancer]
    p_use = float(row[pcol].iloc[0]) if len(row) else p_tab
    q_csv = float(row[qcol].iloc[0]) if (len(row) and qcol) else float("nan")
    # q under a given m, using the file's own p-value vector truncated/padded to m
    def q_at(m):
        sub = d[pcol].astype(float).tolist()[:m]
        if len(sub) < m:  # pad with the largest p so ranks stay conservative
            sub = sub + [max(sub)] * (m - len(sub))
        qs = bh(sub)
        i = d.index[d.iloc[:, 0].astype(str).str.upper() == cancer].tolist()
        return qs[i[0]] if i and i[0] < m else float("nan")
    q30, q33 = q_at(30), q_at(33)
    m30 = abs(q30 - q_tab) / max(q_tab, 1e-12) < 0.10
    m33 = abs(q33 - q_tab) / max(q_tab, 1e-12) < 0.10
    match30 += m30
    match33 += m33
    print(f"{cancer:8s} {p_tab:>11.2e} {q_tab:>11.2e} {q30:>11.2e} {q33:>11.2e} "
          f"{q_csv:>12.2e}  m30={'Y' if m30 else 'n'} m33={'Y' if m33 else 'n'}")

print(f"\nwithin 10% of the printed q:  m=30 -> {match30}/6   m=33 -> {match33}/6")
print(f"rows actually in the file: {len(d)}  (the text says 33)")
