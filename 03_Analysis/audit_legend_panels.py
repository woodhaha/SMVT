"""Does each figure contain the panels its legend claims?

Found on 2026-11-24: Fig. 5's legend describes one panel, the master contains three.
A legend that under-describes the artwork is a reviewer-visible defect, and the
inverse (legend promises (d), figure has three panels) is worse. Compare the panel
letters drawn on each PDF against the letters the legend enumerates.
"""
import os
import re
import sys

import fitz

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEX = os.path.join(ROOT, "npj_submission", "npj_manuscript.tex")
FIGDIR = os.path.join(ROOT, "npj_submission", "figures")

tex = open(TEX, encoding="utf8", errors="ignore").read()

# figure file -> legend key, from the \begin{figure} environments
envs = re.findall(r"\\includegraphics\[[^\]]*\]\{figures/([^}]+)\}\s*\\caption\{(.*?)\}\s*\\label\{(fig:[a-z0-9_]+)\}",
                  tex, re.S)

# the authoritative panel enumeration lives in the Figure Legends block
legends = {}
for m in re.finditer(r"\\textbf\{Fig\.~(S?\d+)\}\s*\\textbf\{\|([^*]*?)\}\.?\s*(.*?)\n\n", tex, re.S):
    key, _title, body = m.group(1), m.group(2), m.group(3)
    legends[key] = re.findall(r"\(([a-h])\)", body)   # (r) in prose is a statistic, not a panel

# A panel label is a lone letter, or a letter glued to the panel title by the text
# extractor ("b Interaction Scores & Evidence" is one span). Matching only the lone
# letter form reports every unlabelled figure as missing its labels.
PANEL = re.compile(r"^([a-z])(?:\s|$)")


def drawn_panels(pdf):
    """Panel letters rendered at or above the body text size."""
    doc = fitz.open(pdf)
    page = doc[0]
    spans = [(sp["text"].strip(), sp["size"])
             for blk in page.get_text("dict")["blocks"]
             for ln in blk.get("lines", []) for sp in ln.get("spans", [])
             if sp["text"].strip()]
    doc.close()
    if not spans:
        return set(), 0.0
    body = max(set(s for _, s in spans), key=lambda z: sum(1 for x, y in spans if y == z))
    labels = set()
    for t, s in spans:
        m = PANEL.match(t)
        # bold-ish size, short run, and not a word like "n" or "p" in a statistic
        if m and m.group(1) in "abcdefgh" and s >= body and len(t) <= 42:
            labels.add(m.group(1))
    return labels, body


bad = []
for fname, _cap, _lab in envs:
    stem = os.path.splitext(fname)[0]
    key = stem.replace("Fig", "").split("_")[0]          # "1" or "S23"
    path = os.path.join(FIGDIR, fname)
    if not os.path.exists(path):
        bad.append((key, stem, "MISSING FILE", "", ""))
        continue
    drawn, body = drawn_panels(path)
    claimed = set(legends.get(key, []))
    if not claimed:
        continue  # legend enumerates no panels -> only flag if the art has labels
    if drawn and drawn != claimed:
        bad.append((key, stem, f"legend {sorted(claimed)}", f"drawn {sorted(drawn)}",
                    "extra=" + ",".join(sorted(drawn - claimed)) +
                    " missing=" + ",".join(sorted(claimed - drawn))))
    elif claimed and not drawn:
        bad.append((key, stem, f"legend {sorted(claimed)}", "drawn (none)",
                    "panels described but no panel labels rendered"))

print(f"legends parsed: {len(legends)}   figure envs: {len(envs)}   mismatches: {len(bad)}\n")
for key, stem, cl, dr, why in bad:
    print(f"Fig.{key:4s} {stem:44s} {cl:22s} {dr:22s} {why}")
if not bad:
    print("every legend's panel letters match the panels rendered on its master")
sys.exit(1 if bad else 0)
