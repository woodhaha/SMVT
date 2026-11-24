"""Stage the npj SBA submission files where SNAPP can actually take them.

Two constraints this exists to satisfy (both learned the hard way on prior SNAPP
submissions): the figure upload field accepts only .jpeg/.tiff/.eps - not the PDFs
the manuscript compiles against - and the browser automation can only read files
under the workspace root, so nothing under D:\\Researching can be uploaded directly.

Produces C:\\Users\\woodh\\Documents\\_snapp_npj\\ :
  manuscript_source.zip  tex + references.bib + .bbl + sn-jnl.cls + only the figure
                         PDFs the tex actually references
  main_figures/*.tiff    600 dpi LZW masters for the figure field, one per main
                         figure the tex references (no hardcoded figure list)
  cover_letter.txt       plain text (pandoc chokes on LaTeX math in .md -> .pdf)
  MANIFEST.txt           file list + sizes + MD5, so the upload can be verified
                         afterwards rather than eyeballed; also lists any PDF sitting
                         in figures/ that the tex never references
"""
import hashlib
import os
import re
import shutil
import zipfile

SRC = r"D:\Researching\SMVT\npj_submission"
FIGS = os.path.join(SRC, "figures")
MS_FIGS = r"D:\Researching\SMVT\04_Manuscript\figures"
CLS = r"C:\texlive\2026\texmf-dist\tex\latex\sn-jnl\sn-jnl.cls"
OUT = r"C:\Users\woodh\Documents\_snapp_npj"

# The manuscript is the inventory. Hardcoding the figure list here went stale the
# moment the set was renumbered, and shipping "every PDF in figures/" would have
# carried the superseded masters into the zip alongside the live ones.
tex = open(os.path.join(SRC, "npj_manuscript.tex"), encoding="utf8").read()
referenced = re.findall(r"\\includegraphics\[[^\]]*\]\{figures/([^}]+)\}", tex)
if not referenced:
    raise SystemExit("FATAL: no \\includegraphics found in npj_manuscript.tex")
absent = [f for f in referenced if not os.path.exists(os.path.join(FIGS, f))]
if absent:
    raise SystemExit(f"FATAL: tex references figures that are not on disk: {absent}")
main_figs = [f for f in referenced if not os.path.basename(f).startswith("FigS")]
si_figs = [f for f in referenced if os.path.basename(f).startswith("FigS")]
orphans = sorted(set(x for x in os.listdir(FIGS) if x.endswith(".pdf")) - set(referenced))

os.makedirs(OUT, exist_ok=True)
for sub in ("main_figures", "_tex"):
    d = os.path.join(OUT, sub)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d, exist_ok=True)

manifest = []


def note(path, label=""):
    h = hashlib.md5(open(path, "rb").read()).hexdigest()[:12]
    sz = os.path.getsize(path)
    manifest.append(f"{label or os.path.basename(path):44s} {sz:10,d} B  md5:{h}")


# 1. LaTeX source bundle - SNAPP compiles this, so it needs the class file and the
#    pre-built .bbl (the server does not run BibTeX).
tex_files = ["npj_manuscript.tex", "references.bib", "npj_manuscript.bbl"]
stage = os.path.join(OUT, "_tex")
for f in tex_files:
    shutil.copy2(os.path.join(SRC, f), stage)
shutil.copy2(CLS, os.path.join(stage, "sn-jnl.cls"))
pdfs = sorted(referenced)
fig_stage = os.path.join(stage, "figures")
os.makedirs(fig_stage, exist_ok=True)
for f in pdfs:
    shutil.copy2(os.path.join(FIGS, f), fig_stage)
if orphans:
    manifest.append("!! PDFs in figures/ that the tex does NOT reference (not staged, "
                    "delete or cite them): " + ", ".join(orphans))

zip_path = os.path.join(OUT, "manuscript_source.zip")
with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as z:
    for root, _, files in os.walk(stage):
        for f in files:
            full = os.path.join(root, f)
            z.write(full, os.path.relpath(full, stage))
note(zip_path, "manuscript_source.zip")
manifest.append(f"    -> contains {len(tex_files)+1} source files + {len(pdfs)} figure PDFs")

# 2. Main figures as 600 dpi LZW TIFF (the only raster formats the field accepts).
main_stems = [os.path.splitext(f)[0] for f in main_figs]
missing = []
for stem in main_stems:
    tiff = os.path.join(MS_FIGS, stem + ".tiff")
    if not os.path.exists(tiff):
        missing.append(stem)
        continue
    dst = os.path.join(OUT, "main_figures", stem + ".tiff")
    shutil.copy2(tiff, dst)
    note(dst)
if missing:
    manifest.append("!! NO TIFF FOR: " + ", ".join(missing))

# 3. Cover letter as plain text.
md = open(os.path.join(SRC, "cover_letter_npj.md"), encoding="utf-8").read()
lines = []
for l in md.splitlines():
    l = l.replace("**", "").replace("`", "")
    s = l.strip()
    if s and set(s) <= {"-", "="}:            # markdown rule -> plain divider
        l = "-" * 66
    elif s.startswith("#"):                   # heading marker must not reach the editor
        l = s.lstrip("#").strip()
    lines.append(l)
txt = "\n".join(lines)
cl = os.path.join(OUT, "cover_letter.txt")
open(cl, "w", encoding="utf-8").write(txt)
note(cl, "cover_letter.txt")

open(os.path.join(OUT, "MANIFEST.txt"), "w", encoding="utf-8").write(
    "SNAPP staging for npj Systems Biology and Applications - SMVT/SLC5A6\n"
    + "-" * 66 + "\n" + "\n".join(manifest) + "\n")
print("\n".join(manifest))
print(f"\nstaged at {OUT}")
print("TIFF coverage:", f"{len(main_stems)-len(missing)}/{len(main_stems)}",
      "| missing: " + (", ".join(missing) if missing else "none"))
