"""Rewire the 26 supplementary figure floats to the final 15.

Mechanical half of the SI pass: filenames, numbering, and removal of the floats whose
content moved into main figures or was withdrawn. The legend prose is a separate pass
and must be written from the panels actually drawn on each master, not copied from the
old legends - audit_legend_panels.py exists to check exactly that.

Dry-run by default; --apply writes, keeping a .bak.
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "npj_manuscript.tex")

# final SI set: new number -> (file stem, old SI numbers it replaces)
SI = [
    (1,  "FigS1_SMVT_survival",                 ["1", "2"]),
    (2,  "FigS2_SMVT_family_SAR",               ["3"]),
    (3,  "FigS3_SMVT_enrichment",               ["4", "5"]),
    (4,  "FigS4_SMVT_per_residue_decomp",       ["6"]),
    (5,  "FigS5_SMVT_hbond_occupancy",          ["7"]),
    (6,  "FigS6_SMVT_contact_heatmap",          ["8"]),
    (7,  "FigS7_SMVT_binding_modes",            ["9"]),
    (8,  "FigS8_SMVT_pc12_fel",                 ["10"]),
    (9,  "FigS9_SMVT_dccm",                     ["11"]),
    (10, "FigS10_SMVT_cross_structure_docking", ["12"]),
    (11, "FigS11_SMVT_mmgbsa_method_checks",    ["13", "14"]),
    (12, "FigS12_SMVT_5HTP_pose",               ["15"]),
    (13, "FigS13_SMVT_survival_vs_expression",  ["16"]),
    (14, "FigS14_SMVT_HPA_detection_floor",     ["24"]),
    (15, "FigS15_SMVT_membrane_MD_stability",   ["18"]),
]

# old SI numbers with no SI home: folded into main Fig. 6 (17, 19, 21, 22) or promoted
# into main Fig. 2 (23, 25, 26). 20 (membrane MM-GBSA decomposition) is withdrawn - it
# draws on the four transcribed constants that have no source artefact.
WITHDRAWN = {"20"}
MOVED_TO_MAIN = {"17": "6d", "19": "6c", "21": "6c", "22": "6c",
                 "23": "2a", "25": "2b", "26": "2c/2d"}

tex = open(TEX, encoding="utf8").read()

ENV = re.compile(
    r"\\begin\{figure\}\[t\]\n\\centering\n"
    r"\\includegraphics\[(width=[^\]]*)\]\{figures/FigS(\d+)_([^}]+)\.pdf\}\n"
    r"\\caption\{(.*?)\}\n\\label\{fig:s\2\}\n\\end\{figure\}\n",
    re.S)

found = {m.group(2): m for m in ENV.finditer(tex)}
print(f"SI floats parsed: {len(found)}  (expected 26)")
missing = [n for n in map(str, range(1, 27)) if n not in found]
if missing:
    print("  NOT matched (check the env shape):", ", ".join(missing))

# a fractional width shrinks an authored-at-column master below its type floor.
# old S15 was 0.8\textwidth because its canvas was 269 mm tall - taller than the page.
frac = {n: m.group(1) for n, m in found.items() if m.group(1) != "width=\\textwidth"}
if frac:
    print("  legacy floats not at \\textwidth (the rebuild must fix the canvas, not "
          "the width):")
    for n, w in sorted(frac.items(), key=lambda z: int(z[0])):
        print(f"    old S{n}: {w}")

# every new file must exist before anything is rewritten
absent = [stem for _, stem, _ in SI
          if not os.path.exists(os.path.join(HERE, "figures", stem + ".pdf"))]
if absent:
    raise SystemExit("FATAL, new masters missing: " + ", ".join(absent))

# old -> caption, so a merged figure keeps the surviving caption of its first member
captions = {n: found[n].group(4) for n in found}

blocks, report = [], []
for new, stem, olds in SI:
    src = next((o for o in olds if o in captions), None)
    if src is None:
        raise SystemExit(f"FATAL: no parsed float for {stem} (olds {olds})")
    cap = captions[src]
    if len(olds) > 1:
        cap += (" Merged into one figure: the panels report the same cohort and the "
                "same test, so they were two floats of one result.")
    blocks.append("\\begin{figure}[t]\n\\centering\n"
                  f"\\includegraphics[width=\\textwidth]{{figures/{stem}.pdf}}\n"
                  f"\\caption{{{cap}}}\n"
                  f"\\label{{fig:s{new}}}\n\\end{{figure}}\n")
    report.append(f"  S{'+'.join(olds):8s} -> Fig.~S{new:<3d} {stem}")

new_region = "\n".join(blocks)

# replace the whole old SI float run in one splice: from the first old env to the last
first = min(m.start() for m in found.values())
last = max(m.end() for m in found.values())
between = tex[first:last]
if len(ENV.findall(between)) != len(found):
    raise SystemExit("FATAL: the SI float run is not contiguous; refusing a blind splice")

out = tex[:first] + new_region + tex[last:]

# the SI range declaration
out, ndecl = re.subn(r"Supplementary Figures S1--S\d+",
                     f"Supplementary Figures S1--S{len(SI)}", out)
print(f"\nSI range declarations updated: {ndecl}")
for line in report:
    print(line)
print(f"\nfloats: {len(found)} -> {len(SI)}")
print("withdrawn (no source artefact):  " + ", ".join(f"old S{n}" for n in sorted(WITHDRAWN)))
print("folded into main figures:        " +
      ", ".join(f"old S{n}->Fig.{d}" for n, d in sorted(MOVED_TO_MAIN.items())))
print("\nNOT touched by this script, still to do in the prose pass:")
print("  - the Figure Legends block still enumerates 26 SI figures")
print("  - captions for merged figures need rewriting from the drawn panels")

if "--apply" not in sys.argv:
    print("\ndry run; pass --apply to write")
    sys.exit(0)
open(TEX + ".bak", "w", encoding="utf8").write(tex)
open(TEX, "w", encoding="utf8").write(out)
print(f"applied; previous tex kept at {os.path.basename(TEX)}.bak")
