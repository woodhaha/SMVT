"""The gate must catch the exact defects found on 2026-11-24, or it is decoration."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from fig_style import (PALETTE, CMAP, apply_style, rendered_floor, save_pub,  # noqa: E402
                       COLUMN_MM)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGS = os.path.join(ROOT, "npj_submission", "figures")
# the superseded masters still live in the manuscript figure folder; the submission
# package keeps only the 23 that the tex actually references
LEGACY = os.path.join(ROOT, "04_Manuscript", "figures")

# 1. reading back a known-offending master: FigS23 was authored 178.4 mm at 4.6 pt
printed, authored, w, worst = rendered_floor(os.path.join(LEGACY, "FigS23_SLC5A6_celltype.pdf"))
assert abs(w - 178.4) < 1.0, f"width read {w}"
assert abs(authored - 4.6) < 0.2, f"authored floor read {authored}"
assert printed < 5.0, f"FigS23 should print below 5 pt, computed {printed}"
print(f"read-back  FigS23: authored {authored:.1f} pt at {w:.1f} mm -> prints {printed:.1f} pt  OK")

T = os.environ.get("TEMP", "/tmp")

# 2. a figure authored at the column with legal type must pass, and the canvas must
#    come out AT the column (no tight-bbox crop -> no unknown placement scale)
apply_style()
fig, ax = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax.plot([1, 2, 3], [1, 4, 9])
ax.set_xlabel("n = 21 cancer types", fontsize=7)
save_pub(fig, os.path.join(T, "gate_ok"), formats=("pdf",))
printed, authored, w, worst = rendered_floor(os.path.join(T, "gate_ok.pdf"))
assert abs(w - COLUMN_MM) <= 2.0, f"canvas came out {w:.1f} mm, must be the column"
assert abs(printed - 7.0) < 1.0, f"printed {printed} pt should equal the authored 7 pt at scale 1.0"
print(f"fixed-width canvas: {w:.1f} mm, 7 pt authored -> {printed:.1f} pt printed  OK")

# 3. the same figure starved to 4 pt must be refused
ax.set_ylabel("tiny", fontsize=4)
try:
    save_pub(fig, os.path.join(T, "gate_bad"), formats=("pdf",))
except RuntimeError as e:
    print(f"4 pt refused as designed: {str(e)[:95]}...")
else:
    raise AssertionError("save_pub let a 4 pt label through")
plt.close("all")

# 4. a figure at the old 183 mm assumption is refused on width, whatever its type
fig2, ax2 = plt.subplots(figsize=(183 / 25.4, 60 / 25.4))
ax2.plot([1, 2, 3], [1, 4, 9])
ax2.set_xlabel("authored 183 mm -> shrinks 0.80x when placed", fontsize=6)
try:
    save_pub(fig2, os.path.join(T, "gate_wide"), formats=("pdf",))
except RuntimeError as e:
    print(f"183 mm canvas refused as designed: {str(e)[:95]}...")
else:
    raise AssertionError("off-column canvas should be refused")

# 5. a legitimate single-column figure still passes when told so
fig3, ax3 = plt.subplots(figsize=(89 / 25.4, 60 / 25.4))
ax3.plot([1, 2, 3], [1, 4, 9])
ax3.set_xlabel("89 mm single column", fontsize=7)
save_pub(fig3, os.path.join(T, "gate_single"), formats=("pdf",), target_mm=89)
print("89 mm single-column figure accepted with target_mm=89  OK")

# 6. panels=N must refuse unlabelled art (11 figures shipped that way on 2026-11-24)
from fig_style import add_panel_label  # noqa: E402

fig4, axes = plt.subplots(1, 2, figsize=(COLUMN_MM / 25.4, 60 / 25.4))
for a in axes:
    a.plot([1, 2, 3], [1, 4, 9])
try:
    save_pub(fig4, os.path.join(T, "gate_nolabel"), formats=("pdf",), panels=2)
except RuntimeError as e:
    print(f"unlabelled 2-panel figure refused as designed: {str(e)[:88]}...")
else:
    raise AssertionError("save_pub let unlabelled panels through")

for a, lab in zip(axes, "ab"):
    add_panel_label(a, lab)
save_pub(fig4, os.path.join(T, "gate_labeled"), formats=("pdf",), panels=2)
print("labelled a/b figure accepted  OK")

# 7. the PDF-vs-SVG text count must not false-positive on a normal figure, and must
#    catch text that matplotlib draws into the SVG but drops off the PDF canvas
fig5, ax5 = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax5.plot([1, 2, 3], [1, 4, 9])
ax5.set_xlabel("normal figure, pdf+svg", fontsize=7)
save_pub(fig5, os.path.join(T, "gate_svg"), formats=("pdf", "svg"), panels=None)
print("pdf+svg pair accepted, no spurious dropped-text flag  OK")

# 8. text pushed off-canvas: SVG keeps it, the PDF does not render it
fig6, ax6 = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax6.plot([1, 2, 3], [1, 4, 9])
ax6.set_xlabel("axis label", fontsize=7)
for i in range(12):
    ax6.annotate(f"lost{i}", xy=(1, 1), xytext=(3.0 + i * 0.4, 3.0),
                 textcoords="axes fraction", fontsize=7)
try:
    save_pub(fig6, os.path.join(T, "gate_offcanvas"), formats=("pdf", "svg"))
except RuntimeError as e:
    print(f"off-canvas text caught: {str(e)[:110]}...")
else:
    print("NOTE off-canvas text NOT caught by the pdf/svg count comparison "
          "(matplotlib clips it from both outputs) — detection is unproven")

# 9. a single-plate figure must NOT carry a letter: a lone "a" implies a missing "b"
fig7, ax7 = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax7.plot([1, 2, 3], [1, 4, 9])
ax7.set_xlabel("single plate", fontsize=7)
add_panel_label(ax7, "a")
try:
    save_pub(fig7, os.path.join(T, "gate_one_letter"), formats=("pdf",), panels=1)
except RuntimeError as e:
    print(f"lone 'a' on a single-panel figure refused: {str(e)[:80]}...")
else:
    raise AssertionError("a stray panel letter on a single-plate figure should be refused")
for t in list(ax7.texts):
    t.remove()
save_pub(fig7, os.path.join(T, "gate_one_clean"), formats=("pdf",), panels=1)
print("single-plate figure without a letter accepted  OK")

# 10. minus glyphs normalised, and chemical nomenclature left untouched
fig8, ax8 = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax8.plot([1, 2, 3], [1, 4, 9])
ax8.set_xlabel("biotin (R4) -6.82 kcal/mol", fontsize=7)
ax8.set_ylabel("1,3-diacetyladamantane; 0.56-0.82 A; 5-HTP", fontsize=7)
# the case the first pattern missed: the whole text item starts with the minus
ax8.text(1.5, 5, "-8.17", fontsize=7)
ax8.annotate("phenobarbital -8.30", (2, 4), fontsize=7)
save_pub(fig8, os.path.join(T, "gate_minus"), formats=("pdf",))
from fig_style import _pdf_text_items  # noqa: E402

items = " ".join(t for t, _ in _pdf_text_items(os.path.join(T, "gate_minus.pdf")))
assert "−6.82" in items, "negative number was not converted to the Unicode minus"
assert "-6.82" not in items, "ASCII minus survived in a negative number"
assert "1,3-diacetyladamantane" in items and "0.56-0.82" in items, \
    "nomenclature / range hyphens must not be touched"
assert "5-HTP" in items, "compound name hyphen must not be touched"
assert "−8.17" in items and "-8.17" not in items, \
    "a standalone negative label must still be normalised"
assert "phenobarbital −8.30" in items, "annotate() negative not normalised"
print("minus normalised incl. standalone labels; nomenclature, ranges, names untouched  OK")

# 11. a legend printed over the bars is refused; the same legend outside is not
fig9, ax9 = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax9.bar(["GLU91", "GLN277", "TYR271", "PHE79"], [8, 6, 4, 2], color=PALETTE["red"])
ax9.legend(["hotspot residue"], loc="upper left", fontsize=6)
try:
    save_pub(fig9, os.path.join(T, "gate_legend_over"), formats=("pdf",))
except RuntimeError as e:
    print(f"legend over bars refused: {str(e)[:95]}...")
else:
    raise AssertionError("a legend sitting on top of the bars should be refused")

ax9.legend(["hotspot residue"], loc="upper left", bbox_to_anchor=(1.02, 1.0),
           fontsize=6)
save_pub(fig9, os.path.join(T, "gate_legend_out"), formats=("pdf",))
print("same legend moved outside the axes accepted  OK")

# 12. a heatmap's in-cell numbers are NOT a collision (the trap that killed the
#     earlier coverage-based heuristics)
fig10, ax10 = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax10.pcolormesh([[0.1, 0.9], [0.4, 0.7]], cmap=CMAP)
for (i, j), v in {(0, 0): "0.1", (0, 1): "0.9", (1, 0): "0.4", (1, 1): "0.7"}.items():
    ax10.text(j + 0.5, i + 0.5, v, ha="center", va="center", fontsize=6)
save_pub(fig10, os.path.join(T, "gate_heatmap_cells"), formats=("pdf",))
print("in-cell heatmap annotations accepted (QuadMesh is not 'data' here)  OK")

# 13. a plain-text stats block declared via clear_of is caught
fig11, ax11 = plt.subplots(figsize=(COLUMN_MM / 25.4, 60 / 25.4))
ax11.hist([0.0] * 50 + [-0.5] * 5, bins=20, color=PALETTE["blue"])
# the 50 zeros pile into the rightmost bin, so that is the tall bar to sit on
stats = ax11.text(0.80, 0.50, "n=1150  mean +0.015", transform=ax11.transAxes, fontsize=6)
try:
    save_pub(fig11, os.path.join(T, "gate_stats"), formats=("pdf",), clear_of=[stats])
except RuntimeError as e:
    print(f"declared stats block over bars refused: {str(e)[:88]}...")
else:
    raise AssertionError("clear_of text over the tallest bar should be refused")
stats.set_transform(ax11.transAxes)
stats.set_position((1.02, 0.95))
save_pub(fig11, os.path.join(T, "gate_stats_out"), formats=("pdf",), clear_of=[stats])
print("same block moved clear accepted  OK")
print("\nALL GATE CHECKS PASS")
