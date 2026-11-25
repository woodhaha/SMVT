"""Unified publication figure style for the SMVT manuscript.

Single source of truth for fonts, sizes, palette, and export. Import and call
apply_style() at the top of every figure script, then save with save_pub():

    from fig_style import apply_style, PALETTE, save_pub, add_panel_label
    apply_style()
    ...
    save_pub(fig, "Fig1_SMVT_TCGA_pan_cancer")

Target: npj Systems Biology and Applications (Nature Portfolio). Widths follow the
*compiled* page, not the published-page marketing spec — see COLUMN. Arial/Helvetica,
nothing below 5 pt as printed, line art >=600 dpi, TIFF compressed, vector PDF with
embedded TrueType text. Semantics (data, colours' meaning, chart types) are deliberately
unchanged; this module only governs presentation, and save_pub() enforces the floor so a
figure cannot silently ship unreadable type.
"""
import os
import re

import matplotlib
import matplotlib.pyplot as plt

MM = 1 / 25.4  # millimetre -> inch

# Nature Portfolio content widths (published page)
SINGLE = 89 * MM      # 89 mm
ONE_HALF = 127 * MM   # 127 mm
DOUBLE = 183 * MM     # 183 mm

# What this manuscript actually prints. The sn-jnl build of npj SBA has a
# 147.1 mm \\textwidth, measured off the compiled PDF (widest vector extent
# 147.1 mm; widest prose line 146.6 mm). Every figure enters as
# \\includegraphics[width=\\textwidth], so a figure authored wider than this is
# scaled down and loses point size with it: authored at 183 mm, a 5.0 pt label
# prints at 4.0 pt. Author at COLUMN and the placement scale is 1.0, so the
# size you set is the size a reviewer reads.
COLUMN_MM = 147.1
COLUMN = COLUMN_MM * MM

# Colorblind-safe semantic palette (Brewer-inspired, blue/red/green/neutral).
# Meanings are fixed manuscript-wide; do not re-assign per figure.
PALETTE = {
    "blue":   "#2166AC",   # main / high
    "red":    "#B2182B",   # contrast / low / negative control
    "green":  "#4DAF4A",   # positive / enrichment
    "purple": "#984EA3",
    "orange": "#FF7F00",
    "gray":   "#999999",
    "navy":   "#0F4D92",
    "crimson": "#B64342",
}

# Sequential gradient for heatmaps (colorblind-safe blue->gray->red)
CMAP = "RdBu_r"

# Redundant (non-colour) encodings so panels survive greyscale printing and
# colour-vision deficiency: pair hatch/markers with colour, never colour alone.
HATCH = ["", "///", "...", "xxx", "\\\\\\", "|||"]
MARKERS = ["o", "s", "^", "D", "v", "P"]

MIN_FONT = 5.0  # journal floor: no rendered text below this


def apply_style():
    """rcParams for a full-width-or-single Nature Portfolio figure page."""
    matplotlib.rcParams.update({
        "font.family": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.5,
        "legend.title_fontsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "lines.linewidth": 1.0,
        "patch.linewidth": 0.4,
        "legend.frameon": False,
        "figure.dpi": 110,
        "savefig.dpi": 600,
        # NOT bbox_inches="tight": tight crops the canvas to the drawn content, so a
        # figure requested at 147 mm comes out at ~118-140 mm depending on its labels.
        # \\includegraphics then scales that arbitrary width up to \\textwidth, and the
        # type inflates by the same unknown factor — that is where the measured 2.17x
        # printed-size spread across this manuscript's figures came from. Fixed canvas +
        # constrained_layout instead means authored pt == printed pt, exactly.
        "savefig.bbox": None,
        "figure.constrained_layout.use": True,
        "savefig.pad_inches": 0.0,
        "svg.fonttype": "none",   # editable text in SVG
        "pdf.fonttype": 42,       # embedded TrueType text in PDF
        "hatch.linewidth": 0.5,
        "axes.formatter.use_mathtext": True,
    })


def style_axis(ax, xlabel=None, ylabel=None):
    """Apply consistent spine/linewidth, remove top-right spines."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for s in ("bottom", "left"):
        ax.spines[s].set_linewidth(0.6)
    ax.tick_params(width=0.6, length=2.5)
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)


def add_panel_label(ax, label, x=-0.08, y=1.02, size=8):
    """Bold lowercase panel letter at the panel's upper-left (Nature style)."""
    ax.text(x, y, label.lower(), transform=ax.transAxes, fontsize=size,
            fontweight="bold", va="top", ha="right")


# A negative number written with the ASCII hyphen is a different glyph from the
# Unicode minus matplotlib uses for tick labels, so a single figure can end up with
# both (measured: 8 of 23 masters mix them, 3 are all-ASCII, 6 all-minus). One place
# fixes all of them and cannot be forgotten by the next script.
#
# The lookbehind rejects a preceding letter, digit or dot, which is what keeps
# chemical nomenclature (5,5-dimethyl-, 1,3-diacetyladamantane), DOIs
# (s12885-026-17266-7), residue ranges (0.56-0.82) and names (5-HTP, anti-2020) on the
# ASCII hyphen. It is "not preceded by a word character" rather than "preceded by
# whitespace" because a standalone annotation whose whole text is "-6.82" has no
# preceding character at all - the first version of this pattern missed exactly those.
_MINUS_RE = re.compile(r"(?<![\w.])-(?=\d)")


def normalize_minus(fig):
    """Replace ASCII-hyphen negative numbers with the Unicode minus, in place."""
    n = 0
    for obj in fig.findobj(matplotlib.text.Text):
        t = obj.get_text()
        if not t or "-" not in t or "$" in t:
            continue  # mathtext already renders its own minus
        fixed = _MINUS_RE.sub("−", t)
        if fixed != t:
            obj.set_text(fixed)
            n += 1
    return n


def _data_artists(ax):
    """Artists that carry the measurement: bars, curves, scatter markers.

    Deliberately excludes QuadMesh / contour collections and the axes background,
    because a heatmap's in-cell numbers and a landscape's title sit ON those by
    design - the two earlier attempts at this check failed by counting them.
    """
    from matplotlib.collections import Collection, QuadMesh
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    out = []
    for c in ax.collections:
        if isinstance(c, QuadMesh) or c.__class__.__name__ in ("ContourSet", "PolyCollection"):
            continue
        if isinstance(c, Collection):
            out.append(c)
    for ln in ax.lines:
        if isinstance(ln, Line2D) and len(getattr(ln, "_xdata", [])) > 1:
            out.append(ln)
    for pt in ax.patches:
        if pt is ax.patch or not isinstance(pt, Rectangle):
            continue
        if pt.get_width() <= 0 or pt.get_height() <= 0:
            continue
        out.append(pt)
    return out


def overlay_collisions(fig, threshold=0.15, clear_of=()):
    """[(what, where, fraction)] for legends/bbox annotations overlapping data artists.

    `clear_of` lets a script nominate plain-text blocks (a stats box drawn without a
    bbox patch is invisible to this otherwise, and those are exactly the blocks the
    2026-11-26 visual pass found printed over the tallest bars).
    """
    import matplotlib.text as mtext

    # constrained_layout only resolves at draw time; measuring before it means the
    # legend's extent is the pre-layout one and a legend that savefig will move outside
    # the axes gets reported as sitting on the bars.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    boxes = []
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is not None:
            boxes.append((f"legend on {ax.get_label() or 'axes'}", leg))
        for t in ax.texts:
            if not isinstance(t, mtext.Text) or not t.get_text().strip():
                continue
            has_bbox = t.get_bbox_patch() is not None
            is_annotation = t.__class__.__name__ == "Annotation"
            if has_bbox or is_annotation or any(t is c for c in clear_of):
                boxes.append((t.get_text()[:30], t))
        for a in getattr(ax, "annotations", []):
            if a.get_text().strip():
                boxes.append((a.get_text()[:30], a))

    hits = []
    for what, obj in boxes:
        try:
            ob = obj.get_window_extent(renderer=renderer)
        except Exception:
            continue
        for ax in fig.axes:
            for art in _data_artists(ax):
                try:
                    ab = art.get_window_extent(renderer=renderer)
                except Exception:
                    continue
                if ab is None or ab.width <= 0 or ab.height <= 0:
                    continue
                x0, x1 = max(ob.x0, ab.x0), min(ob.x1, ab.x1)
                y0, y1 = max(ob.y0, ab.y0), min(ob.y1, ab.y1)
                if x1 <= x0 or y1 <= y0:
                    continue
                # denominator is the OVERLAY's area, not the artist's. Measuring
                # against the artist made a legend sitting on the top of the tallest
                # bar read as 3% coverage and pass - which is precisely the case this
                # check exists to catch. The question is "how much of my legend is on
                # data", not "how much of the bar is covered".
                frac = (x1 - x0) * (y1 - y0) / max(ob.width * ob.height, 1e-9)
                if frac >= threshold:
                    hits.append((what, f"{type(art).__name__}", round(frac, 2)))
    return hits


def _pdf_page1(pdf_path):
    """(width_mm, [(text, size_pt), ...]) of the first page, from the written file."""
    import fitz  # pymupdf

    doc = fitz.open(pdf_path)
    page = doc[0]
    w_mm = page.rect.width * 25.4 / 72
    items = [(sp["text"].strip(), sp["size"])
             for blk in page.get_text("dict")["blocks"]
             for ln in blk.get("lines", []) for sp in ln.get("spans", [])
             if sp["text"].strip()]
    doc.close()
    return w_mm, items


def _pdf_text_items(pdf_path):
    return _pdf_page1(pdf_path)[1]


def rendered_floor(pdf_path, print_mm=COLUMN_MM):
    """(min_printed_pt, authored_min_pt, authored_width_mm, worst_text) from the PDF.

    Reads back what was actually written instead of trusting the in-memory figure:
    bbox_inches='tight' changes the final width, and a stray annotate(..., fontsize=4)
    is invisible in the source once someone has edited it three times.
    """
    w_mm, items = _pdf_page1(pdf_path)
    scale = print_mm / w_mm if w_mm else 1.0
    if not items:
        return float("nan"), float("nan"), w_mm, ""
    worst, mn_pt = min(items, key=lambda t: t[1])  # items are (text, size)
    return mn_pt * scale, mn_pt, w_mm, worst



def rendered_panels(pdf_path):
    """Panel letters actually drawn on the page, as a sorted list.

    A label is a lone letter or a letter the text extractor glued to its panel
    title ("b Interaction Scores" arrives as one span). Half this manuscript's
    figures described (a)/(b)/(c) in the legend with nothing marking them on the
    page, which a reader cannot recover from the artwork.
    """
    spans = _pdf_text_items(pdf_path)
    if not spans:
        return []
    body = max({s for _, s in spans}, key=lambda z: sum(1 for _, y in spans if y == z))
    found = set()
    for t, s in spans:
        m = re.match(r"^([a-h])(?:\s|$)", t)
        if m and s >= body and len(t) <= 42:
            found.add(m.group(1))
    return sorted(found)


def save_pub(fig, stem, outdir=None, formats=("pdf", "svg", "png", "tiff"),
             preview_dpi=300, line_art_dpi=600, floor=MIN_FONT,
             target_mm=COLUMN_MM, width_tol=2.0, strict=True, panels=None,
             clear_of=(), overlay_tol=0.15):
    """Write the vector masters + raster required by Nature Portfolio venues.

    pdf  : vector, embedded TrueType (text stays editable/selectable)
    svg  : vector, live text
    png  : 300 dpi preview for the manuscript draft
    tiff : 600 dpi, LZW-compressed (line-art requirement)

    After writing, the PDF is read back and judged on the *printed* numbers: a
    figure authored wider than target_mm is scaled down by \\includegraphics and
    loses type with it. Raises RuntimeError listing the offenders when anything
    prints below `floor`; warns (never raises) when the authored width drifts from
    the column, since an 89 mm single-column figure is legitimate.
    Returns the list of files written.
    """
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        stem = os.path.join(outdir, os.path.basename(stem))
    hits = overlay_collisions(fig, threshold=overlay_tol, clear_of=clear_of)
    if hits:
        detail = "; ".join(f"{w!r} over {k} ({f:.0%})" for w, k, f in hits[:4])
        msg = (f"save_pub refused {os.path.basename(stem)}: a legend or annotation "
               f"prints over the data - {detail}. Move it to dead space, place it "
               f"outside the axes, or pass clear_of=[the text artists] if a plain-text "
               f"block is meant to sit over the plot.")
        if strict:
            raise RuntimeError(msg)
        print("[fig_style] WARNING " + msg)

    normalize_minus(fig)
    written = []
    for ext in formats:
        path = f"{stem}.{ext}"
        # pdf.fonttype / svg.fonttype come from rcParams (set by apply_style);
        # savefig does not take rcParam keys as kwargs. No bbox_inches: the canvas
        # IS the figure, at the width the document prints it.
        if ext == "tiff":
            fig.savefig(path, dpi=line_art_dpi, pil_kwargs={"compression": "tiff_lzw"})
        elif ext == "svg":
            fig.savefig(path)
        else:
            fig.savefig(path, dpi=line_art_dpi if ext == "pdf" else preview_dpi)
        written.append(path)

    pdf = f"{stem}.pdf"
    if not os.path.exists(pdf) or target_mm is None:
        return written
    try:
        printed, authored, w_mm, worst = rendered_floor(pdf, target_mm)
    except ImportError:  # gate cannot run -> say so, loudly, never silently pass
        print(f"[fig_style] WARNING {stem}: pymupdf not installed, printed-type floor NOT checked")
        return written

    problems = []
    if printed == printed:  # not NaN
        if printed < floor:
            problems.append(
                f"prints {printed:.1f} pt (< {floor:.0f} pt floor); worst string {worst!r} "
                f"authored {authored:.1f} pt")
        if abs(w_mm - target_mm) > width_tol:
            problems.append(
                f"canvas is {w_mm:.1f} mm wide, not the {target_mm:.1f} mm requested "
                f"(figsize must be set from fig_style.COLUMN/ONE_HALF/SINGLE, and "
                f"figure.constrained_layout must stay on — a stray bbox_inches='tight' "
                f"or tight_layout() re-crops the page and re-introduces the scaling)")
        svg = f"{stem}.svg"
        if "svg" in formats and os.path.exists(svg):
            # In a manual-axes figure (fig.add_axes, layout="none") an ax.text at
            # transAxes or an ax.annotate can acquire a bbox-relative composite
            # transform and land off-canvas: the SVG keeps it, the PDF and PNG drop
            # it. Nothing else in the pipeline notices, and the figure ships with
            # labels missing. Same text, two counts -> compare them.
            n_pdf = len(_pdf_text_items(pdf))
            n_svg = len(re.findall(r"<text", open(svg, encoding="utf8", errors="ignore").read()))
            if n_svg and n_pdf < 0.8 * n_svg:
                problems.append(
                    f"PDF renders {n_pdf} text items but the SVG has {n_svg} — "
                    f"{n_svg - n_pdf} labels are drawn off-canvas and silently dropped "
                    f"from the raster/vector output (typical of transAxes text or "
                    f"annotate in a layout='none' figure; use fig.text in figure "
                    f"coordinates instead)")
        leftover = [t for t, _s in _pdf_text_items(pdf)
                    if "$" not in t and _MINUS_RE.search(t)]
        if leftover:
            problems.append(
                f"negative numbers still use the ASCII hyphen in {len(leftover)} "
                f"labels (e.g. {leftover[0][:40]!r}) - the canvas mixes minus glyphs "
                f"with the Unicode minus matplotlib draws for tick labels")
        if panels:
            got = rendered_panels(pdf)
            if panels == 1:
                # A lone "a" reads as a panel missing its siblings, and the legend has
                # nothing to attach it to. Single-plate figures carry no letter.
                if got:
                    problems.append(
                        f"declared a single panel but the page carries labels {got}; "
                        f"drop add_panel_label — a stray 'a' implies a 'b' that is not there")
            else:
                want = [chr(ord("a") + i) for i in range(panels)]
                if got != want:
                    problems.append(
                        f"declared {panels} panels but the page shows labels {got or 'none'}; "
                        f"every panel needs add_panel_label(ax, letter) — a legend that "
                        f"enumerates (a)/(b) over unlabelled art is unreadable")
    if problems and strict:
        raise RuntimeError("save_pub refused " + os.path.basename(stem) + ": "
                           + "; ".join(problems) + ".")
    elif problems:
        print(f"[fig_style] WARNING {stem}: " + "; ".join(problems))
    return written


def check_text_floor(fig, floor=MIN_FONT, print_mm=COLUMN_MM):
    """Return [(text, set_size, printed_size)] below the journal's 5 pt floor.

    A figure drawn wider than it will be printed shrinks its text by the same
    factor, so the printed size is what gets judged, not the one on screen.
    """
    width_in = fig.get_size_inches()[0]
    scale = (print_mm * MM) / width_in if width_in > 0 else 1.0
    bad = []
    for obj in fig.findobj(matplotlib.text.Text):
        txt = obj.get_text().strip()
        if not txt or not obj.get_visible():
            continue
        s = obj.get_fontsize() * scale
        if s < floor:
            bad.append((txt[:28], obj.get_fontsize(), round(s, 2)))
    return bad
