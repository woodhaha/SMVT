# Figure re-selection and layout contract — npj Systems Biology and Applications

Decided 2026-11-24. Scope authorised by the author: full re-selection of the figure
set, renumbering of the manuscript body, and a rebuild of every figure at the real
column width. This file is the contract; the scripts implement it.

## Why the set needed changing

Three problems, in descending order of consequence.

**1. The title's central word had no figure.** The title claims SLC5A6 is a
*Tumor-Intrinsic* vulnerability. The tumour-intrinsic evidence (GSE178341 epithelial
28.3% vs 6.95%; whole-embedding UMAP; Visium HCC 35.9% vs 1.5%, pooled OR 36.8; the
PDAC non-replication) lived entirely in Fig. S23/S25/S26, while Fig. 2 — a hand-drawn
matplotlib schematic carrying zero primary evidence — occupied the second slot. A
reviewer reads the title, then looks for the figure that earns it.

**2. The main figures argued against the title.** Fig. 8 put the *carboxyl-free*
barbiturate scaffold in a main slot, and the body text immediately undermines it twice:
carboxyl-free conjugates are not transported (tripathi2025) and the screen ran without
the Na⁺ co-substrate. The evidence that actually supports "Carboxyl-Bearing Ligands" is
the membrane MM-GBSA charge gradient (biotin −56.7, BISCF3 −54.6, 5-HTP −36.8,
phenobarbital −22.8 kcal/mol) plus the Na⁺ RDF showing allosteric rather than direct
coupling — all in the supplement (S17/S19/S21).

**3. Two database queries and one screen consumed five of nine slots.** Fig. 5 + Fig. 6
are one STRING call (10 nodes; Table 3 already lists all ten with scores). Fig. 3 +
Fig. 4 are one claim ("not mutation-driven") split in two. Fig. 9 is a 20-molecule
structure plate whose ΔG values repeat Table 6 line for line. Meanwhile the DepMap
essentiality result — the single strongest functional finding, and the reason every
claim in the paper was de-escalated this week — had no figure at all, nor did the
ESM-2 pathogenicity-versus-binding-site-distance result (ρ=0.05, 95% >10 Å).

## Printed typography was also wrong, and the old audit could not see it

`fig_style.py` targeted the *published* Nature double-column 183 mm. The compiled
sn-jnl build measures **147.1 mm** `\textwidth` (widest vector extent 147.1 mm, widest
prose line 146.6 mm — two independent measurements). Every figure enters as
`\includegraphics[width=\textwidth]`, so each one is scaled by 147.1 / authored width
(0.80–0.94×) and its type shrinks with it. Measured on the current package:

- **22 of 35 figures print below the 5 pt floor** (worst: FigS23 3.8 pt; Fig7, FigS16,
  FigS7 4.0 pt; Fig4, Fig5, FigS10, FigS2 4.1 pt).
- printed type spread **3.8 → 8.2 pt = 2.17×**, i.e. FigS21 labels render twice as
  large as FigS23's in the same document.
- **FigS15 prints 216 mm tall** — taller than the text block, so it cannot share a page.
- 33 of 35 were authored off the 147 mm column.

`audit_figures.py` read the font size written *inside* the PDF and never multiplied by
the placement scale, so it reported 0/35 flags. That is fixed in `fig_style.save_pub()`,
which now opens the PDF it just wrote and fails the build on the printed number.

## Export contract (unchanged policy, corrected numbers)

| item | value |
|---|---|
| authored width | **147.1 mm** = measured `\textwidth` → placement scale 1.00, authored pt = printed pt |
| type floor | printed ≥5 pt hard (build fails), ≥6 pt target for anything carrying a claim |
| panel labels | bold lowercase, 8 pt, upper-left, outside the axes |
| fonts | Arial/Helvetica, `pdf.fonttype=42` (editable TrueType), no Type-3 |
| colour | `PALETTE` semantics fixed manuscript-wide; colour never the only encoding (hatch/markers/direct labels) |
| main-figure raster | 600 dpi TIFF, LZW, `tag 259 = 5` (SNAPP takes only tiff/jpeg/eps) |
| SI | single combined PDF in the supplementary box |
| vector master | PDF, plus SVG for editing |

## Old → new map

Main figures, 9 → 8.

| new | content | from | change |
|---|---|---|---|
| Fig. 1 | Pan-cancer expression + independent protein confirmation: (a) tumour-vs-normal box plots, 21 TCGA types; (b) log₂FC forest with 95% CI; (c) CPTAC MS tumour vs adjacent (COAD +1.05, LUSC +0.50); (d) pan-cancer heatmap | Fig1 a–d + FigS24a | **drop the volcano** (same two quantities as the forest), **promote** the CPTAC protein arm from the supplement |
| **Fig. 2** | **SLC5A6 is tumour-intrinsic**: (a) cell-type positivity, GSE178341; (b) UMAP of 370,115 cells; (c) Visium HCC, 35.9% vs 1.5%, OR 36.8; (d) PDAC non-replication, reported as a negative | **S23 + S25 + S26** | **promoted to the main set — this is the figure the title names** |
| Fig. 3 | Not mutation-driven and not cell-autonomously essential: (a) mutation frequency per type; (b) lollipop over the 635 aa; (c) ESM-2 pathogenicity vs distance to the biotin site; (d) DepMap Chronos gene-effect distribution against the −0.5 threshold | Fig3 + Fig4 + text-only DepMap/ESM-2 | merged; **(c) and (d) are results the paper reported in prose with no figure** |
| Fig. 4 | PPI neighbourhood: (a) hub-and-spoke STRING ≥0.4 with direct labels; (b) **seven**-channel evidence matrix (fusion 0.003 on SLC23A1 is a real non-zero channel, so six was wrong); (c) PDZ-binding-motif callout, `QETSL` | Fig5 + Fig6 | merged, one STRING call = one figure; panel (c) added during the build as the unique mechanism evidence, and the combined-score bar ladder was dropped as a third rendering of Table 4 + (b) |
| Fig. 5 | Virtual screen: (a) volcano, 440 docked; (b) ECFP4 chemical-space PCA; (c) top-20 with clinical annotation | Fig7 | kept |
| **Fig. 6** | **Carboxyl recognition determines binding**: (a) biotin ureido vs barbituric malonylurea 2D; (b) docking ΔG ladder for all **12** barbiturates (R4, meeko-charged, same-round biotin −6.82 reference); (c) Na⁺–substrate RDF plus the functional-Na⁺ running coordination number; (d) membrane stability — ligand RMSD, drift, bilayer thickness | Fig8 + S17 + S18 + S19 + S21 + S22 | **the title's own evidence, promoted; docking-vs-MMGBSA discordance now sits in one panel instead of being argued across two figures** |
| Fig. 7 | Expanded-library chemotypes: 20 structures, grouped by chemotype, ΔG labelled | Fig9 | kept, tighter grid |
| Fig. 8 | Working model (schematic) | Fig2 | **moved last** — a model belongs where the reader has seen the evidence |

**Amended after the build, so the contract and the artwork agree (2026-11-25/26).** Two
panels this plan originally specified were deliberately removed, and a figure audit
comparing against the un-amended plan will (correctly) report them as missing:

- Fig. 6's membrane **MM-GBSA charge-gradient panel is withdrawn**, not forgotten. The
  four affinities, their SDs and the decomposition terms have no source artefact on this
  machine - they exist only as transcribed constants in `make_mmgbsa_figures.py` and in
  the text - and the paper's rule is that every number a figure draws must be
  recomputable from something a reviewer could request. The carboxyl argument now rests
  on the geometry in (a), the site separation in (c), the stability in (d), and the
  published transport literature.
- Fig. 1's **volcano panel is dropped** (it replotted the forest's two quantities) and
  the CPTAC protein arm was promoted into it from the supplement.

Supplement, 27 → 15. (Amended 2026-11-25: the plan said 16, but old S20 / new
FigS16, the membrane MM-GBSA per-residue decomposition, was withdrawn with the four
transcribed affinity constants it drew — no source artefact for them exists on this
machine. See `06_Logs/figure_rebuild_discrepancies.md`.)

| new | from | change |
|---|---|---|
| S1 | S1 + S2 | KM panels and the forest are the same six cancer types |
| S2 | S3 | chemical-family SAR |
| S3 | S4 + S5 | the text already calls this circular ("coherence rather than independent confirmation") |
| S4–S9 | S6–S11 | water-box MD diagnostics, renumbered only |
| S10 | S12 | AF2 vs cryo-EM cross-structure benchmark |
| S11 | S13 + S14 | two panels of one method check |
| S12 | S15 | 5-HTP pose overlap + RMSD |
| S13 | S16 | survival vs baseline expression (explains the dissociation — keep) |
| S14 | S24 (b,c only) | HPA detection floor: MS 0/20 tissues vs axis enzymes 12–20/20, IHC max Medium 8/45, zero High. S24a (CPTAC log2FC) moves to main Fig. 1 |
| S15 | S18 | membrane MD stability |
| ~~S16~~ | S20 | **withdrawn** — membrane MM-GBSA per-residue decomposition, drawn from the four transcribed constants with no source artefact |
| — | S17, S19, S21, S22 | folded into main Fig. 6 (Na⁺ RDF, charge gradient, rank discordance, BISCF3 stability) |
| — | S23, S25, S26 | promoted to main Fig. 2 |

Nothing is deleted for being inconvenient: every dropped panel either moves to the
main set, merges with its twin, or duplicates a table that already carries the numbers.

## Production ownership

Scripts live under `03_Analysis/`. Figures with **no producing script** must get one
before they are considered reproducible — FigS9 (binding modes) and FigS15 (5-HTP
overlap/RMSD) currently have none, and FigS10/S11 come from
`MM-GBSA Analysis/_pub_figures.py`, which writes 300 dpi `FIG_*_pub.pdf` and predates
the style module. That is the same failure mode that caught Fig9 on 2026-11-24.

## Downstream text that must follow the figure set

`\clearpage`-level coupling, all of it checked by `verify_package.py`:

1. every hard-coded `Fig.~N` / `Figs.~3, 4` in the body (they are text, not `\ref`)
2. the Figure Legends block (`\textbf{Fig.~N} \textbf{| title.}`)
3. the SI range declaration `S1--S25`
4. `cover_letter_npj.md` — it cites figure numbers and the protein-layer evidence
5. `stage_snapp.py` figure list (main TIFF count) and `SUBMISSION_OPS.md`
6. `verify_package.py` — SI-range tripwire, figure/table counts, MD5 sync against
   `04_Manuscript/figures`
7. `smvt_audit.py` tripwires
