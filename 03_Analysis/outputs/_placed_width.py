"""Ground truth: how wide does a figure actually print?

Every figure enters as \\includegraphics[width=\\textwidth], so the widest vector
extent on a figure page IS \\textwidth. Measure it instead of guessing from the
class file.
"""
import fitz

d = fitz.open("D:/Researching/SMVT/npj_submission/npj_manuscript.pdf")
print(f"page size: {d[0].rect.width*25.4/72:.1f} x {d[0].rect.height*25.4/72:.1f} mm, {d.page_count} pages")

best = []
for i, p in enumerate(d):
    xs = []
    for dr in p.get_drawings():
        r = dr["rect"]
        xs += [r.x0, r.x1]
    for img in p.get_image_info():
        b = img["bbox"]
        xs += [b[0], b[2]]
    if not xs:
        continue
    w = (max(xs) - min(xs)) * 25.4 / 72
    best.append((w, i + 1, min(xs) * 25.4 / 72, max(xs) * 25.4 / 72))

best.sort(reverse=True)
print("\nwidest vector extents per page (mm):")
for w, pg, x0, x1 in best[:8]:
    print(f"  page {pg:3d}  {w:6.1f} mm span  ({x0:.1f} .. {x1:.1f})")
print(f"\n=> max drawn width in the compiled PDF = {best[0][0]:.1f} mm  (this is the printed figure width)")
print(f"=> a figure authored at 183 mm therefore prints at {best[0][0]/183:.3f}x scale")
