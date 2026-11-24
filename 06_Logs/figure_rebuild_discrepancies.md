# Manuscript-text corrections surfaced by the figure rebuild (2026-11-24)

Each figure script recomputes its own statistics from the source data; where the
recomputed value disagrees with `npj_manuscript.tex`, the figure keeps the data and
the text is corrected in the renumbering pass. Nothing here is reconciled silently.

Status: `pending` = not yet applied to the tex; `verified` = I recomputed it myself;
`applied` = in the tex.

## From figB-constraint (Fig3 mutation/constraint, Fig4 interaction network)

Recomputed independently in `03_Analysis/verify_mutation_rates.py` (no reuse of the
agent's script — it parses the same literals but counts from the MAF itself).

1. **V120I is 4 patients, not 5.** VERIFIED: position 120 carries 5 patients
   (`p.V120I` 4, `p.V120F` 1). Tex line 144 says "the most frequent alteration, V120I,
   was observed in only 5 patients" → rewrite as position 120 in 5 patients, V120I in 4.
   [applies to tex]
2. **Per-type mutation rates.** VERIFIED against the MAF: ESCA 5.95, **LUSC 3.77**
   (tex 3.0), **STAD 3.61** (tex 2.9), **SKCM 3.40** (tex 3.2), UCEC 3.28. The tex's
   "STAD 2.9" is LUAD's number (2.91). "12 of 18 analyzable below 2%" → 19 of 21 types
   carry at least one mutated patient, 11 of those below 2% (LGG and LAML are zero).
   [applies to tex]
3. **"71 mutation-bearing residues" is 71 mapped variants at 66 unique residues**;
   15 of the 86 unique missense variants have no structure distance. Tex line 163.
   [applies to tex wording]
4. **114 non-silent is correct** — the tex and the Fig. 3b legend agree and the MAF
   confirms it: 96 missense + 11 nonsense + 5 splice-site + 1 frameshift + 1 in-frame.
   My own first pass reported 103 because MC3 labels this field `Nonsense_Mutation`,
   not `Nonsense`; the script now asserts 114 so the trap cannot recur. Silent/other
   is 79, matching the legend. No text change. [closed]
5. ESM-2 numbers agree within rounding (94.7→95%, ρ 0.046→0.05, P 0.705→0.71); the
   figure prints three decimals. R123L has no struct_dist and is drawn as a marginal
   star, explicitly not a scatter point. [no text change]
6. **STRING has seven non-zero evidence channels, not six** (fusion 0.003 on SLC23A1).
   Any "six-channel" wording in the tex/legend becomes seven. [applies to legend]
7. Per-type denominators sum to 8,954 over 21 mapped types; 10,967 is the full MC3
   cohort (predict_mutations.py says 32 studies, tex says 33 types). The 1.5% burden
   uses the full cohort. [applies to tex wording]

## From figA-expression (Fig1 expression, Fig2 tumour-intrinsic, Fig8 working model)

8. **28.3% is a double-rounding error.** VERIFIED myself from
   `outputs/umap_gse178341/umap_coordinates.csv.gz`: tumour-epithelial positivity =
   28.2495%, normal-epithelial 6.9482%, all-epithelial 21.2781% over 370,115 cells.
   One decimal place is **28.2%**, and `verify_package.py` already asserts 28.2. Tex
   line 102 is internally inconsistent — it says "28.3% vs. 6.95%" and, four sentences
   later for the same embedding, "28.2% of tumour-epithelial versus 6.9% of
   normal-epithelial". → both become 28.2%. [applies to tex]
9. Fig1's forest now carries 95% CI computed as Welch t on the per-sample cache
   (`data/slc5a6_tn.json`); the DE table `outputs/pancan_de.csv` has no CI column. Its
   `pval` is exactly two-sided Mann-Whitney U and `sig` exactly BH-FDR < 0.05. The
   legend must say the CI method instead of implying it came with the table.
   [applies to legend]
10. Fig1 panel (c) is now the CPTAC protein arm, not the volcano; the tex caption at
   line 107 still describes a volcano. Fig2's float still includes
   `Fig2_SMVT_mechanism.pdf`. [applies to tex — my sync pass]
11. `03_Analysis/fig_pancan_de.py` was a second, competing Fig1 generator at 183 mm;
    retired behind a `sys.exit` guard rather than deleted.
12. Fig2 panel (d) draws the PDAC result as the non-replication it is (neutral grey,
    open markers, "p = 0.056 (n.s.), no matched normal"). Tex line 102 already reports
    it honestly; keep that wording when renumbering.

## BLOCKER: Fig. 6c membrane MM-GBSA has no source data in this repo

Found while checking figC-pharmacology's own reproducibility flag. Verified by
searching all of `D:\Researching`:

| value in Fig. 6c / text | provenance found |
|---|---|
| BISCF3 −54.6334 | `autoresearch/experiments/rq9_mmpbsa/run_mmpbsa.sh` + `mmpbsa.in` (GB-OBC2, `igb=5`, `interval=10`, strip WAT/Na/Cl/PA/OL/PC) — driver exists, **output does not** |
| biotin −56.6550 | no driver, no output, no log |
| 5-HTP −36.8197 | no driver, no output, no log |
| phenobarbital −22.8419 | no driver, no output, no log |
| the four SDs (4.8474, 2.9956, …) | same status |
| decomposition terms (biotin −206 / +184, BISCF3 −137 / +119) in Fig. S16 | same status |

The only place these numbers exist on this machine is as literals in
`SMVT_membrane_MD/make_mmgbsa_figures.py` and in the manuscript text. No
`FINAL_RESULTS_MMPBSA.dat` anywhere under `D:\Researching`.

What is and is not on disk:
- membrane trajectories: **absent**. `SMVT_membrane_MD/<LIG>/` holds per-frame summary
  CSVs (`BIOTIN_100ns.csv`, `analysis/*.csv`) but no `.dcd`.
- water-box 100 ns trajectories: present, 8 compounds, ~2.7 GB each
  (`SMVT_MD/trajectories/`).
- `SMVT_MD/na_rebuild/traj/`: BIOTIN / 5HTP / PHENOBARBITAL / NAFTAZONE at **30 ns**,
  a different protocol from the 100 ns membrane runs the text describes.

Consequence: `verify_package.py` cannot check these numbers because there is nothing to
recompute from, so a green verifier would be silent on exactly the figure that carries
the title claim. Treat "all checks pass" as unproven for Fig. 6c until this is closed.

Recovery options, in order of cost:
1. The runs were done on an AutoDL pod and the pod retains its filesystem, so
   `FINAL_RESULTS_MMPBSA.dat` may still exist under `/root/md/build/<LIG>/`.
2. Re-run MM-GBSA on the pod against the retained membrane trajectories (needs the
   100 ns `.dcd`, which are not local).
3. Recompute locally from the 30 ns `na_rebuild` trajectories and restate the protocol
   honestly — the numbers will move and the text must follow.
4. Remove the charge-gradient panel from Fig. 6c and re-soften the title claim.

### Why option 3, as chosen, does not reproduce the described protocol

Checked after the decision was taken, and it changes the options:

- `SMVT_MD/na_rebuild/run_md_na.py` builds **AF-Q9Y289-F1 + 2 Na⁺ at cryo-EM-derived
  positions + ligand (RDKit/GAFF 2.11) in TIP3P with 0.15 M NaCl**. There is no POPC
  bilayer in that protocol, so it is a third system: water + Na⁺, 30 ns. The manuscript
  describes "POPC bilayer with two Na⁺ co-substrate ions ... 100 ns".
- The per-frame CSVs in both `SMVT_membrane_MD/<LIG>/` and `na_rebuild/traj/<LIG>/` carry
  only `Step, Time, Potential Energy, Temperature, Box Volume, Density` — no
  electrostatic/vdW/solvation terms. There is no reduced MM-GBSA data to average.
- No AmberTools locally: `cpptraj`, `MMPBSA.py`, `ante-MMPBSA.py`, `ambpdb` all absent,
  and no Amber topology (`.prmtop`/`.inpcrd`) exists for these runs — they were built by
  OpenMM `ForceField`, which cannot write a prmtop. Recomputing therefore means
  re-parameterising the ligands with antechamber/tleap first.

### What IS sourced in the membrane block (verified against the CSVs, 936 frames each)

| manuscript claim | recomputed | verdict |
|---|---|---|
| ligand heavy-atom RMSD 0.56--0.82 Å | biotin 0.823, 5-HTP 0.568, phenobarbital 0.561 | **exact** |
| drift 1.3--1.7 Å | 1.648, 1.307, 1.393 | **exact** |
| protein Cα RMSD 2.1--2.7 Å | 2.108, 2.263, 2.667 | **exact** |
| bilayer thickness ~40 Å | 40.20, 39.70, 39.71 | **exact** |
| BISCF3 RMSD 1.06 / drift 0.84 Å | 1.061 / 0.843 | **exact** |
| BISCF3 nearest Na⁺ 6.3 Å | Na0 mean 6.276, but frame minimum 5.18 | correct as a mean; must say "mean" |
| Na⁺--substrate minimum distance 6.4 Å | biotin 7.93, 5-HTP 7.26, phenobarbital **5.90** | **wrong**; 6.4 comes from `manual_analysis/`, a different fitting protocol |
| "octahedrally coordinated by ~6 protein O/N at 2.3 Å" | 5.44 / 5.60 / 5.64 within **3.2 Å**; first-shell peak 2.03--2.33 Å | **wrong**; conflates peak position with shell completion |
| membrane MM-GBSA −56.7 / −54.6 / −36.8 / −22.8 and all SDs | no data, no driver except BISCF3 (driver without output) | **unsourced** |
| decomposition biotin −206/+184, BISCF3 −137/+119 (Fig. S16) | same | **unsourced** |

So the membrane *stability* and *Na⁺ site-separation* story is solid and reproducible
from CSVs on disk; the membrane *affinity ranking* is not.

## Style-pipeline traps found while rebuilding (now enforced by save_pub)

- Mathtext sub/superscripts render at ~0.7x the requested size, so a 6 pt label
  containing `$p_{adj}$` prints ~4.2 pt. Use Unicode log₂ / 10⁻¹⁷ in figure text.
- In a manual-axes figure (`fig.add_axes` + `layout="none"`), `ax.text` at
  `transAxes` y>=1.0 and `ax.annotate` can acquire a bbox-relative composite transform
  and fall off-canvas: the SVG keeps the text, the PDF and PNG drop it silently.
  `save_pub` now compares PDF text items against SVG `<text>` elements and refuses the
  figure below 80%. Verified with 12 deliberately off-canvas annotations (PDF 22 /
  SVG 31).
- `savefig` re-enables constrained layout from rcParams even under `layout="none"`;
  manual-axes figures must set `figure.constrained_layout.use = False` after
  `apply_style()`.
