#!/usr/bin/env python3
"""Regenerate FigS16 (survival vs expression) from REAL data.
Scatter: per-cancer median SLC5A6 expression (33 types) vs Cox HR.
Box: median expression in FDR-significant (q<0.05, 6 types) vs non-significant (27).
"""
import csv, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_style import apply_style, PALETTE, MM, COLUMN, save_pub, add_panel_label
from matplotlib.ticker import FuncFormatter
from matplotlib.transforms import Bbox
apply_style()
# apply_style turns on mathtext tick labels; a small-value axis then emits
# "6×10⁻¹" whose 0.7x superscript breaches the 5 pt floor. Plain decimal ticks.
plt.rcParams['axes.formatter.use_mathtext'] = False
_plain = FuncFormatter(lambda v, p: f'{v:g}')
from scipy import stats

OUT = '04_Manuscript/figures'
expr = json.load(open('03_Analysis/data/slc5a6_by_cancer.json'))  # {cancer: [per-sample log2 expr]}
surv = list(csv.DictReader(open('03_Analysis/outputs/pancan_survival_corrected.csv')))

# per-cancer median expression + HR + FDR q
rows = []
for r in surv:
    c = r['cancer']
    if c not in expr:
        continue
    med = float(np.median(expr[c]))
    rows.append({'c': c, 'med_expr': med, 'hr': float(r['hr']), 'cox_p': float(r['cox_p'])})
rows.sort(key=lambda x: x['cox_p'])
n = len(rows)
ps = np.array([x['cox_p'] for x in rows])
order = np.argsort(ps); rank = np.empty(n); rank[order] = np.arange(1, n+1)
q = ps * n / rank; qs = q[order]
for i in range(n-2, -1, -1): qs[i] = min(qs[i], qs[i+1])
q[order] = qs
for i, x in enumerate(rows): x['q'] = q[i]

sig = [x for x in rows if x['q'] < 0.05]
nsig = [x for x in rows if x['q'] >= 0.05]
print(f'{len(sig)} significant, {len(nsig)} not (n={len(rows)})')

# panel a carries 30 text-labelled points, so it gets the wider share (was equal)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(COLUMN, 90 * MM),
                               gridspec_kw={'width_ratios': [1.3, 1.0]})

# (a) Scatter: HR (log) vs median expression
hrs = np.array([x['hr'] for x in rows]); mex = np.array([x['med_expr'] for x in rows])
sig_flag = np.array([x['q'] < 0.05 for x in rows])
ax1.scatter(mex[~sig_flag], hrs[~sig_flag], c='#9e9e9e', s=40, alpha=0.7, label='q≥0.05')
ax1.scatter(mex[sig_flag], hrs[sig_flag], c='#c62828', s=60, zorder=5, label='q<0.05')
texts = [ax1.text(x['med_expr'] + 0.02, x['hr'] * 1.02, x['c'],
                  fontsize=6, alpha=0.9, va='bottom', ha='left')
         for x in rows]
rho, p = stats.spearmanr(mex, hrs)
ax1.set_yscale('log'); ax1.set_xlabel('Median SLC5A6 expression (log2)')
ax1.set_ylabel('Cox HR (log scale)')
ax1.xaxis.set_major_formatter(_plain)
ax1.set_yticks([0.5, 1, 2, 4])
ax1.set_yticklabels(['0.5', '1', '2', '4'])
ax1.yaxis.set_minor_formatter(plt.NullFormatter())  # minor log ticks (0.6, 3) render "6×10⁻¹"
ax1.set_title(f'HR vs expression (ρ={rho:.2f}, P={p:.3g})')
add_panel_label(ax1, "a", x=-0.10)
ax1.axhline(1, color='gray', ls='--', lw=0.8)
ax1.legend(fontsize=7); ax1.grid(alpha=0.2)

# De-overlap the ~30 direct labels. A fixed +3 pt offset left the low-HR
# cluster (STAD/LGG/MESO/KIRP/…) stacked on each other and onto the tick
# labels. Nudge each label one at a time out of every obstacle by the least
# distance, clamped inside the axes (same algorithm as the FigS13 sibling).
fig.canvas.draw()
rend = fig.canvas.get_renderer()
axb = ax1.get_window_extent(rend)
GUTTER = 3.0
grow = lambda b: Bbox([[b.x0 - GUTTER, b.y0 - GUTTER], [b.x1 + GUTTER, b.y1 + GUTTER]])
obstacles = [Bbox([[x - 2, y - 2], [x + 2, y + 2]])
             for x, y in (ax1.transData.transform((m, h)) for m, h in zip(mex, hrs))]
if (leg := ax1.get_legend()) is not None:
    obstacles.append(grow(leg.get_window_extent(rend)))
boxes = [t.get_window_extent(rend) for t in texts]
for _ in range(120):
    moved = False
    for k, t in enumerate(texts):
        b = boxes[k]
        for _ in range(60):
            need = None
            for o in obstacles + [grow(x) for i, x in enumerate(boxes) if i != k]:
                ox, oy = min(b.x1, o.x1) - max(b.x0, o.x0), min(b.y1, o.y1) - max(b.y0, o.y0)
                if ox <= 0 or oy <= 0:
                    continue
                d = ((ox + 0.5, 0.0) if b.x0 >= o.x0 else (-(ox + 0.5), 0.0)) if ox <= oy \
                    else ((0.0, oy + 0.5) if b.y0 >= o.y0 else (0.0, -(oy + 0.5)))
                if need is None or abs(d[0]) + abs(d[1]) < abs(need[0]) + abs(need[1]):
                    need = d
            if need is None:
                break
            dx = min(max(need[0], axb.x0 - b.x0), axb.x1 - b.x1)
            dy = min(max(need[1], axb.y0 - b.y0), axb.y1 - b.y1)
            if not (dx or dy):
                break
            xy = ax1.transData.inverted().transform(
                ax1.transData.transform(t.get_position()) + (dx, dy))
            t.set_position(xy)
            b = boxes[k] = t.get_window_extent(rend)
            moved = True
    if not moved:
        break

# (b) Box plot: significant vs not
sig_med = np.array([x['med_expr'] for x in sig]); nsig_med = np.array([x['med_expr'] for x in nsig])
bp = ax2.boxplot([nsig_med, sig_med], tick_labels=[f'Not significant (n={len(nsig)})', f'q<0.05 (n={len(sig)})'],
                 patch_artist=True, widths=0.5)
for patch, col in zip(bp['boxes'], ['#e0e0e0', '#ef9a9a']):
    patch.set_facecolor(col)
for x, y in zip([1]*len(nsig_med), nsig_med):
    ax2.scatter(x + np.random.normal(0, 0.05, 1), y, c='#9e9e9e', s=30, alpha=0.6)
for x, y in zip([2]*len(sig_med), sig_med):
    ax2.scatter(x + np.random.normal(0, 0.05, 1), y, c='#c62828', s=30, alpha=0.6)
mw, mp = stats.mannwhitneyu(nsig_med, sig_med, alternative='two-sided')
ax2.set_ylabel('Median SLC5A6 expression (log2)')
ax2.set_title(f'Mann–Whitney P={mp:.3f}')
add_panel_label(ax2, "b", x=-0.14)
ax2.grid(alpha=0.2, axis='y')
ax2.yaxis.set_major_formatter(_plain)

save_pub(fig, "FigS13_SMVT_survival_vs_expression", outdir=OUT)
plt.close()
print('saved FigS16 (real data)')
