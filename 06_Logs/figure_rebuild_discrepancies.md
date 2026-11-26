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

## From figC-pharmacology (Fig5 screening, Fig6 carboxyl recognition, Fig7 chemotypes)

Applied to the tex:
- **Na⁺–substrate minimum distance.** The tex said 6.4 Å. C traced that to
  `manual_analysis/`, which is a **different trajectory** (biotin only, 138,663 atoms,
  ligand 32 atoms) from the `analysis/` set the Methods describes and Fig. 6d plots
  (139,087 atoms, ligand 31). Per-complex minima under the described protocol: biotin
  7.93, 5-HTP 7.26, phenobarbital **5.90** Å. Tex now quotes all three, and the RDF
  first resolved peak at 6.43 Å instead of "zero below ~6 Å".
- **Coordination shell.** Tex said "octahedrally coordinated by ~6 protein O/N at
  2.3 Å". Data: first-shell peak 2.27–2.33 Å, running count 5.44 / 5.60 / 5.64 reached
  by **3.2 Å**; n(r) at 2.3 Å is only ~1.8–1.9. The old sentence conflated peak position
  with shell completion. Fixed in the Results paragraph and in the old FigS18 caption.
- **Phenobarbital −8.30 / −8.17 / −7.90 are three legitimate contexts** (AF2 screen,
  expanded library, cryo-EM re-dock), each labelled in its panel. Not an error; do not
  reconcile them to one number.

Still open:
- **Table 6 InChIKey typo**: tricyclic amine is printed `UWARBRWXIXCVNO-UHFFFAOYSA-N`;
  both `docking_final/results.csv` and `data/combined_candidates.csv` carry
  `UWARBRXWIXCVNO-UHFFFAOYSA-N` (an I is transposed). That is also the entry whose
  SMILES was empty in `hits20_for_fig.json`; C recovered it from
  `combined_candidates.csv` via the corrected key, so Fig. 7 draws a real structure.
  [pending tex fix]
- **Fig. 6c / Fig. S16 MM-GBSA provenance** — see the blocker section above. C added git
  corroboration: the constants entered the repo in commit `8deffb0`, whose message
  states them as a summary; no `FINAL_RESULTS_MMPBSA.dat` or per-frame output was ever
  committed, and the membrane trajectories were never deposited. Recovery therefore
  depends on the pod still holding `/root/md/build/<LIG>/FINAL_RESULTS_MMPBSA.dat`.
  **This memory's own [smvt-membrane-md-reinforcement] note records all four ligands as
  run (94 frames, GB-OBC2, saltcon 0.15), so an `ls` on the pod is the first action.**
- C's verdict on Fig. 7: it earns the main slot because it adds scaffold geometry and
  carboxyl presence/placement (6/20 bear COOH, highlighted and counted) that Table 7
  cannot carry; the ΔG values do duplicate the table.

## From figD-supplement (SI S1–S16)

- **S1 defect, live**: the annotation `Cox HR, 95% CI (log)` at 8 pt ends at x 147.3 mm
  on a 147.1 mm canvas — last glyph clipped. Sent back with the exact fix. (The old
  FigS18 it supersedes has three panel titles at y = −0.5 mm, i.e. above its canvas;
  S15 is clean on that check.)
- **S10**: AF2 biotin Vina is **−6.385** per the logs, not the −6.82 the old figure
  hard-coded. The old script's cryo-EM values for BIO/FUR/GAB/RIB (−6.37/−6.91/−5.73/
  −6.47) match **no surviving 26va pose** (artefacts: −5.927/−4.323/−5.955/−1.546).
  And on the logs **naftazone is #1 in AF2**, against the manuscript's "hydromorphone
  ranked first in the AF2 screen (−8.58) and naftazone second (−8.34)" — this is a
  genuine conflict about a headline sentence, not a rounding difference: the −8.58/−8.34
  pair comes from the 440-compound screen while −6.385 comes from the cross-structure
  re-dock run, so both may be right in their own context. **Resolve before touching
  line 390 or the Fig. 5 caption.** [open]
- **S11**: ρ = 0.976 reproduces, but **R² = 0.975** (tex 0.990) and RMS model deviation
  **2.8 kcal/mol** (tex 2.1 — the old script quoted `np.std`, not an RMS). Also the
  per-compound `mmgbsa_results.json` were later overwritten by a different water-box run
  (biotin +47.71), so re-running the old script would silently change the figure; D now
  reads the paired record `docking_comparison.json`. [pending tex fix]
- **S12**: the −6.762 biotin pose behind the legend's "0.37 Å COM displacement" no
  longer exists on disk; only the R4 re-dock (−6.816) survives, giving **0.42 Å**. Min
  inter-ligand distance 0.15 Å and RMSD 0.49 ± 0.11 Å over 11.2 ns reproduce. [pending]
- **S13**: RESOLVED 2026-11-26. The 30-vs-33 join was a symptom of the same root cause as
  S1: the deposited survival csv held 30 rows. With `survival_medsplit_all_types.py` the
  join is 33 and the stats moved to **2.08 vs 2.36, MWU P = 0.024, ρ = −0.23 P = 0.21**;
  tex body, S13 legend and the old 04_Manuscript draft all synced. The MWU claim survived
  and strengthened; the Spearman stayed non-significant, so no claim was lost.
- **S1**: RESOLVED 2026-11-26. Same root cause as the FDR open item below: the csv's `q`
  was BH over m=30 while Table 2's was BH over m=33. Regenerating the csv over all 33
  tested types made them agree, and the Fig. S1 legend apology was deleted.
- Both figures recorded as scriptless in FIGURE_PLAN turned out recoverable: old S9 has a
  producer (`MM-GBSA Analysis/_viz_binding_mode.py`, writes a different stem), and old
  S15 panel a was rebuilt from surviving `5-Hydroxytryptophan_docked.pdbqt` /
  `Biotin_docked.pdbqt` coordinates. Nothing was traced off an image.

## From figB-constraint

- **PDZ motif sequence is wrong in the tex.** The human UniProt Q9Y289 sequence stored in
  `esm_pathogenicity_mc3.py` ends `...SSSTCILQETSL`, so the Class I motif is **QETSL**
  (Ser at −2, Leu at −1), not `SERTL`. I verified the sequence myself. Fixed in both
  places (Results §PDZD11 and the Discussion). Fig. 4c ships QETSL with the source line.
  [applied]
- Fig. 4 ships **three** panels, one beyond the plan: (a) network, (b) seven-channel
  evidence matrix, (c) PDZ-motif callout. The old combined-score bar ladder was dropped
  as a third rendering of Table 4 + panel (b). Legend must enumerate (a)(b)(c). [applied]

## Audit tooling defect found and fixed (mine, not the agents')

`audit_print_layout.py` derived `\textwidth` from the widest vector extent in the compiled
PDF. Two things corrupt that: overfull table rows inflate prose extents, and matplotlib
emits hatch/patch paths that run past their clip, which fitz reports unclipped — so one
figure with hatched boxes read 177.8 mm and the proxy jumped to 158 mm, misflagging every
correctly authored 147.1 mm figure as 1.07x off-column. The column is now a documented
constant (147.1 mm, corroborated by the widest non-overflowing figure page), overflowing
pages are reported as per-page notes that cannot redefine it, and the audit gained the
check that actually matters: **text spans outside their own canvas** (3 masters flagged:
live S1, plus the superseded FigS18 and old Fig2_mechanism).

## MAJOR: the AF2 ΔG values the manuscript quotes are largely from zero-charge PDBQTs

Found while resolving C/D's "is naftazone or hydromorphone #1 in AF2" conflict. I
re-docked five compounds locally with correct partial charges
(`03_Analysis/redock_correct_charge.py`; meeko 0.8.0 + Vina 1.2.7, receptor
`03_Analysis/docking/SMVT_receptor.pdbqt` (AF2), center (−2.5, 1.0, −1.0), box 22³,
exhaustiveness 16, num_modes 5, --cpu 1):

| compound | this run (correct charges) | archive correct-charge (`docking_final/results.csv`) | archive zero-charge (what the paper quotes) |
|---|---|---|---|
| FUROSEMIDE | **−7.145** | −7.131 (**Δ 0.01**) | −8.36 (Table 8, Results) |
| PHENOBARBITAL | −7.994 | −8.171 (Δ 0.18) | −8.30 (Table 2 rank 2, Table 8) |
| NAFTAZONE | −7.660 | −7.274 (Δ 0.39) | −8.34 (Results, Table 8, Fig. 5) |
| BIOTIN | −6.435 | −6.816 (Δ 0.38) | −6.76 (Results, Table 8) |
| HYDROMORPHONE | **−8.937** | absent from the corrected run | −8.58 (Results "highest-scoring compound", Table 8) |

Furosemide reproducing the archive to 0.01 is the control that makes the rest
meaningful: the pipeline is faithful, so the gaps to the quoted values are real.

Consequences, none of them cosmetic:

1. **Furosemide is inflated by 1.2 kcal/mol.** The documented bug
   (`dock_leftover_fda.py`, R5-FDA round, `obabel --gen3d` with no `--partialcharge`,
   all charges +0.000) over-rewards exactly sulfonamide/carboxylate chemistry. At the
   correct −7.14 it is still a hit but not a top hit, and Table 8's "Sulfonamide hit
   −8.36" is wrong.
2. **Hydromorphone is NOT inflated** — it gets *stronger* (−8.94 vs −8.58). The
   headline "highest-scoring compound, hydromorphone" survives the charge fix, and it
   is unambiguously #1 in AF2. That resolves the C/D conflict: the cross-structure
   re-dock that put naftazone first is a different run (its biotin is −6.385), so both
   statements are context-correct, but the manuscript never says which run each number
   comes from.
3. **The paper quotes two protocols side by side without disclosing it.** Table 6
   (expanded library, phenobarbital −8.17) is correct-charge; Table 2 and Table 8
   (phenobarbital −8.30) are zero-charge. C logged the three phenobarbital values as
   "legitimate contexts, each labelled" — but the labels distinguish receptor
   conformation, **not charge preparation**, which is the variable that actually moves
   the number.
4. Whether the R4 `chembl_ml_screen` rows are also zero-charge is unresolved; naftazone
   and phenobarbital sit 0.3–0.7 above their correct-charge values, which is the
   direction the bug predicts but also within run-to-run noise. Needs the prep command
   from that round's script.

What this does **not** change: the barbiturate scaffold enrichment (11 of 12 still
below −7.0 with correct charges on the two tested), the carboxyl-recognition argument,
or any MD/MM-GBSA conclusion.

## Author decisions taken (2026-11-25) and what is now applied

**AF2 charge-affected numbers: fix the demonstrably wrong rows, disclose the rest.**
Applied to the tex:
- Table 8 furosemide `$-$8.36` → `$-$7.14` with a footnote giving the reason, the
  1.2 kcal/mol inflation, and the honest caveat that **its 100 ns trajectory was built
  from the zero-charge pose and was not re-simulated**.
- Methods gained a paragraph stating that ligand charge preparation is not uniform
  across rounds, naming the `obabel --gen3d` without `--partialcharge` defect, giving
  the measured direction and size per compound (furosemide −8.36→−7.14, hydromorphone
  →−8.94, neutral barbiturates < 0.4), and stating that poses were not regenerated.
- The abstract's "MM-GBSA reveal a charge-driven carboxyl-recognition gradient" sentence
  is replaced by the sourced Na⁺ site-separation finding.

**Membrane MM-GBSA: panel withdrawn, not caveated.** Applied:
- Results: the four affinity values, their SDs and the decomposition terms are gone. The
  paragraph now says plainly that no membrane MM-GBSA ranking is reported, why (remote
  host, per-frame output and trajectories not deposited, only four transcribed
  summaries survive), and what the archived files *do* support — geometry and stability.
- Methods: the membrane MM-GBSA protocol is described and then explicitly marked as not
  reported, so the work does not hide that the calculation was attempted.
- BISCF3's "6.3 Å" is now "mean 6.3 Å (per-frame minimum 5.2 Å)".
- Fig. 6 rebuilt without the gradient panel (delegated to the pharmacology lane);
  old Fig. S19 and S16 come out of the supplement, taking it 16 → 15.

### Corrected 2026-11-25, second pass: the charge model is per-round, not per-"screen"

My first pass extended the R5-FDA zero-charge finding to the whole screen and labelled
the R4 archive values zero-charge in `redock_correct_charge.py`, which then propagated
into one manuscript sentence ("Both of these scores come from the round whose ligands
carried zero partial charges"). Verified from the producing scripts, that was wrong:

| round | producer | ligand preparation | charges |
|---|---|---|---|
| R1-R3 | `docking_expanded.py:138` | `obabel --gen3d`, no `--partialcharge` | **zero** |
| R4 | `docking_batch_screen.py:29` | meeko `mk_prepare_ligand.exe` | **charged** |
| R5-FDA | `dock_leftover_fda.py:48` | `obabel --gen3d`, no `--partialcharge` | **zero** |
| expanded / cross-structure | meeko | | charged |

Round membership from `screening_master_results_ALL.csv`: naftazone −8.339 and
phenobarbital −8.299 are **R4 (charged)**; hydromorphone −8.577 and furosemide −8.358 are
**R5-FDA (zero)**; biotin −6.762 is **R1-R3 (zero)** while −6.816 is **R4 (charged)**.

Consequences applied:
- The furosemide correction stands (−8.36 → −7.14; both its entries are zero-charge
  rounds) and hydromorphone's −8.58 stands as a zero-charge value that the charge fix
  makes *stronger* (−8.94).
- The R4 barbiturate ladder is **not** inflated; Fig. 6b's label now reads
  "R4 · meeko partial charges", and its biotin reference is the same-round −6.82 so the
  bars compare like with like.
- The manuscript's "biotin −6.76 versus −6.82 shows pose reproducibility across
  exhaustiveness levels" was a confounded claim: those two values also differ in charge
  preparation. Rewritten to say the agreement is not a clean test of exhaustiveness.
- Naftazone versus hydromorphone ordering is now stated as a cross-round comparison that
  is not used as a ranking, and the cross-structure paragraph states the paired ranking
  (naftazone first in both conformations).
- New measured quantity worth keeping: re-docking an already-charged compound moves it by
  up to 0.65 kcal/mol (naftazone −8.339 archived vs −7.689 re-docked), so sub-0.7
  differences between independent docking runs are noise. Methods now says so.

`redock_correct_charge.py` no longer carries a charged/zero binary column; each archive
value is tagged with its round and that round's preparation, so the same misreading
cannot be made from the script again.

Still carrying the withdrawn numbers, to be fixed in the caption/SI pass once the rebuilt
Fig. 6 panel map is final: tex line 355 (Fig. 6 float caption), line 567 (Fig. 6 legend),
line 609 (old Fig. S19 legend). These are known and deliberately not patched twice.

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

## Fig. 7 plate: artwork printed over its own captions (found by the visual pass, 2026-11-25)

Every machine gate passed it - canvas 147.1 mm, printed 6.0 pt, panels, off-canvas text,
minus glyphs all clean. Confirmed by rendering the PDF at 600 dpi and inspecting a cell:

1. In nearly every tile the RDKit structure extends down into the caption block; a bond
   from the adamantane cage crosses the compound-name line, and in the top-right tile a
   blue highlighted O atom marker sits directly on "-8.51 kcal/mol".
2. Compound names are truncated with an ellipsis ("5,7-dimethyladamantan...",
   "adamantane-1,3,..."). Identification is the only thing this plate adds over Table 7,
   so truncation removes its reason to exist.
3. A dead band sits above each structure while the caption collides below - the vertical
   allocation inside the cell is wrong, not the grid spacing.

Sent back to the pharmacology lane with a proof requirement: re-rasterise at 600 dpi and
show that no drawn bond or atom marker intersects a caption text box, and that no name
contains an ellipsis.

### Attempt to automate this class, and why it stayed a triage tool

`03_Analysis/audit_text_collision.py` now exists. Two geometric heuristics were tried and
both failed in instructive ways:

| attempt | result |
|---|---|
| fraction of a text box covered by filled vector paths | flagged 19/23 masters at 100% - labels inside their own bar, heatmap cell or axis background are filled ink over text and are normal design |
| vector segments crossing the interior of the text box | missed Fig 7 completely (its 20 structures are 20 embedded raster images; the page has exactly one vector path) and reported 6,144 "collisions" on FigS4, a free-energy landscape whose contours legitimately sit under its title |
| embedded image covering >= 20% of a text box | finds Fig 7 (94 spans, real defect) but also Fig 4 (25 spans) and Fig 2 (9 spans) |

By eye, Fig 4 and Fig 2 are benign: Fig 4's "image" is the evidence-matrix heatmap and the
numbers are in-cell annotations; Fig 2's is the UMAP with direct labels on it. The
distinction - text annotating an image versus an image intruding on text - is semantic,
not geometric, so the script reports candidates and exits 0, and the human pass decides.
That is a better outcome than a gate that either cries wolf or passes a broken figure.

## Open methodological item: how many tests does the survival FDR correction cover?

Raised while settling D's note that FigS1's recomputed BH q sit slightly below Table 2's
column. Measured, not argued:

| file | rows | has a `q` column |
|---|---|---|
| `03_Analysis/outputs/pancan_survival.csv` | 33 | no |
| `03_Analysis/outputs/pancan_survival_corrected.csv` | 30 | yes |
| `03_Analysis/outputs/pancan_survival_medsplit.csv` | 30 | - |

- The corrected file drops **CESC, LAML, READ** and adds `q`. No script documents the
  exclusion criterion; the four scripts that touch the corrected file only read it.
- All six cancer types reported in Table 2 are present in both files with identical `n`.
- Recomputing BH from the 30-row p-vector gives, for ACC, q = 1.88e-2 at m=30 and
  2.06e-2 at m=33; the csv's own q is 2.02e-2 and the printed table says 2.20e-2. So the
  csv's q was evidently produced over 33 tests despite the file holding 30 rows, and the
  printed column matches neither m exactly (it sits ~7% above the m=33 recomputation).

Consequence: **the denominator of the multiple-testing correction is not reproducible
from the deposited artefacts**, which is a legitimate reviewer question, and the three
dropped types all had P > 0.05 (0.053, 0.167, 0.239) so their removal cannot have changed
which types are significant - only the q values.

Deliberate non-action: the manuscript's "33 cancer types" is not being edited. It matches
the full run, and picking 30 to make the csv agree would be choosing a number to fit a
file rather than stating what was done. This needs an author decision: either re-derive
the correction over a documented set and regenerate Table 2 and FigS1, or state in
Methods the exact test count and why three types were excluded.

### RESOLVED 2026-11-26 — no author decision was needed; the denominator was computable

The bullet above had the diagnosis partly wrong, so it is corrected here rather than
appended to. Measured from `03_Analysis/data/multivariate_survival_results.csv` and
`outputs/pancan_survival_corrected.csv`:

1. **Both artefacts hold identical median-split Cox p-values** (max |Δp| = 0.0 over the six
   reported types). There was never a data conflict, only a denominator conflict.
2. The implied BH denominator is exact, not approximate: **Table 2's q = BH over m=33**
   (all six rows give 33.0), **the csv's q = BH over m=30** (all 30 rows give 30.0). My
   earlier "the printed column matches neither m exactly" was wrong - it matched m=33 to
   five decimal places for five of six rows.
3. **Where 33 comes from:** `TCGA.survival.sqlite` contains exactly 33 `survival.*` tables.
   That is the number of hypotheses tested, so m=33 is the defensible denominator and the
   csv's m=30 is the error - correcting over only the retained tests is exactly the subset-
   the-denominator mistake.
4. **Why m=33 had not actually been earned:** the 33-row `pancan_survival.csv` fits the Cox
   model on *continuous* expression (its HR is `np.exp(cph.params_[SLC])`), so its CESC/
   LAML/READ p-values belong to a different model from the median-split screen. Only the
   log-rank column there is median-split (0.053/0.167/0.239).
5. **Fix applied:** `03_Analysis/survival_medsplit_all_types.py` refits the median-split Cox
   for all 33 types from inputs still on disk, and refuses to write unless it reproduces
   Table 2's six HR/p/n/events first - which it does exactly. The three added types are
   CESC p=0.203, READ p=0.308, LAML p=0.731, all far from significance, so **Table 2's
   membership is unchanged** and FDR<0.05 still selects the same six. It then overwrites
   `pancan_survival_corrected.csv` with the 33-row, m=33 version under the same schema, so
   every consumer picks it up without a script edit.
6. **Three real printing defects surfaced on the way**, all in Table 2, none previously
   noticed: ACC's q omitted the BH step-up monotonicity (2.2e-2 -> **2.1e-2**, the printed
   value was `p*m/rank` while the other five rows carry the step-up minimum), and three
   cells were rounded to 1 s.f. inside a 2 s.f. column via double rounding - KIRC Cox P
   4.0e-6 -> **4.4e-6** (4.388 -> 4.4), LGG adj P 6.0e-6 -> **5.7e-6** (5.695 -> 5.7),
   UVM adj P 7.8e-4 -> **7.7e-4** (7.74569 -> 7.75 -> 7.8).
7. **Gate added, and it was a false green for two iterations.** `verify_package.py` now
   recomputes all nine numeric cells of Table 2 from the two csvs. My first version passed
   vacuously because `[^\\]+` stopped at the backslash of `\times` and parsed zero rows;
   the second parsed only 3 of 6 because `[A-Z]{4}` missed LGG/ACC/UVM. The check now
   asserts `len(rows) == 6`, so a parse failure fails the build instead of passing it.
   Lesson for the audits generally: **a check that extracts rows must assert it got the
   expected number**, or it reports success on the empty set.

## MAJOR: failed dockings were being carried as data

Surfaced by the visual pass noticing FigS2's y-axis reaching +15, and confirmed by
counting. Vina returns `0.000` when it finds no solution and a **positive** score when the
pose is repulsive; neither is a weak binder, both are failures.

| source | rows | `0.000` | positive | usable (negative) |
|---|---|---|---|---|
| `screening_master_results.csv` (Fig. 5, FigS2) | 440 | 4 | 13 | **423** |
| `docking_final/results.csv` (expanded library) | 9,659 | 2,646 | 1,011 | **6,002** |

Consequences, applied or dispatched:
- The manuscript said "440 compounds were successfully docked and analyzed". 17 of them
  were not successfully docked. Corrected to 423 usable with the failure counts stated.
- The expanded library's 11,823 figure never had a validity denominator attached: only
  6,002 produced a usable score, i.e. about half the assembled library carries no binding
  information. Methods and the Results paragraph now say so, and warn that chemotype
  enrichment must be read against 6,002 rather than 11,823.
- Fig. 5 and FigS2 were plotting the failures. Dispatched: filter to negative scores and
  report the dropped count.
- The reported hit counts (20 below -8.0, 349 below -7.0) are unaffected, since a failure
  cannot pass a negative threshold - the defect was in the *denominator and the figures*,
  not in the hit lists.

## FigS9's flat hydromorphone panel is real data, not a rendering bug

The visual pass flagged it as a dead panel and asked whether it was vmax clipping. It is
not: `HYDROMORPHONE_dccm.npy` is 1905x1905 with min -0.087, max 1.000, mean 0.413 and 644
distinct values - so it genuinely lacks the anti-correlated blocks the other seven
complexes show (their minima run -0.24 to -0.94). The fix is display-side (per-panel
normalisation or an annotated range) plus a legend sentence stating the absence of
negative correlation; the underlying result stands.

## Visual pass items under repair (FigS1-S10)

FigS1 colour-only High/Low (unresolved: the page contains both a dashed and a solid
stroke pattern, so the lane must determine which curves carry which), FigS2 failed-dock
contamination, FigS3 left-edge label clipping (my page-edge measurement found none, so it
is either an axes-level clip or a false positive - to be adjudicated by eye), FigS4 legend
over the tallest bars in both panels, FigS6 undefined white cells against a 2-6 A colorbar,
FigS7 unnamed y axis with units, FigS8 Start/End markers clipped by the spine, FigS10
caption ending at 147.2 mm on a 147.1 mm canvas.

FigS10's overflow also shows a hole in my own gate: it flags text outside the canvas with
a 0.5 pt tolerance, and this one overflows by 0.28 pt. Left as is deliberately - tightening
the tolerance would start failing figures for sub-pixel reasons; the fix belongs in the
text, not the gate.

## Visual pass complete (FigS1-S15) and a new machine check that beat it on some classes

The visual pass returned 13 FIX verdicts across the supplement (S1-S10 in pass 1,
S11-S15 in pass 2; FigS14 clean). Adjudicating them by measurement rather than
forwarding them produced three outcomes worth recording:

**Confirmed:** FigS13's central label cluster is real (3 colliding pairs, worst 72%).
**Not reproducible as stated:** FigS15's "colour is the only encoding" - the page carries
3 distinct stroke dash patterns, but that measurement cannot attribute a pattern to a
series, so the complaint stays open and must be settled by eye.
**Missed by the human, found by the machine:** text-over-text collisions in
FigS6 (18 pairs, worst 37%, residue labels), FigS4 (13 pairs), **Fig4 - a main figure**
(4 pairs, worst 57%, the legend entries "Text mining" and "Co-expression" printing on
each other), Fig5 (1), Fig6 (1), FigS3 (1 at 83%), FigS12 (1).

So the two channels are complementary, not redundant: the human sees axis-range waste,
markers clipped by a spine, and legends over bars; the machine sees label-on-label
overlap at a rate no one would count by eye. `03_Analysis/audit_text_overlaps.py` is now
the standing check for the second class, and the acceptance criterion for every figure
under repair is 0 colliding pairs.

Also flagged, not yet acted: 11/23 masters expose <= 1 stroke dash pattern. For single-
series or marker-encoded figures that is fine, so the tool reports it as a question
rather than a failure - deliberately, since a gate that flags legitimate design gets
ignored within a week.

## The visual pass's two ESCALATEs were my stale contract, not the figures

The reviewer compared the artwork against `FIGURE_PLAN.md` and correctly reported two
mismatches. Both were my failure to update the plan after decisions taken during the
build:

1. "Fig. 6 is missing the charge-gradient panel - the title's own evidence has no
   main-figure home." The panel was **withdrawn on purpose** when its four values turned
   out to have no source artefact. The plan still described it.
2. "Fig. 4 adds a panel and a seventh channel beyond the contract." Panel (c) (the PDZ
   motif callout) was added by the owning lane as unique mechanism evidence, and six
   channels was simply wrong - fusion 0.003 on SLC23A1 is a real seventh.

Both rows are now amended, with the reason recorded inline so the next audit does not
re-escalate a deliberate removal. Lesson kept: **a contract that is not updated when a
decision is made becomes a defect generator** - it produced two confident, wrong bug
reports against correct figures.

## Main-figure defects genuinely under repair (from the same pass)

Fig2d annotation box covering the PDAC-p1 row (the non-replication panel, worst place to
hide a row); Fig3d stats block over the tallest histogram bars; Fig3c R123L label crowding
the y-tick and its legend sitting inside the top-quartile band among the data points;
Fig4 legend entries overlapping each other; Fig5c an unexplained blue/green split with no
legend or direct label; Fig5a the biotin reference colliding with a legend row and quoting
the zero-charge pilot value against charged bars; Fig5b/Fig6b truncated or colliding
labels; Fig6c/d three series carried by hue alone, and Fig6d an x-axis with ticks but no
numbers. Fig1, Fig8, FigS5 and FigS14 clean; Fig7 fixed and re-verified.

Acceptance criterion for all of them: `audit_text_overlaps.py` reports 0 colliding pairs,
and no annotation or legend bbox intersects a data artist - measured, not eyeballed.

## Cleanup hazard the SI lane flagged, and it is correct

Legacy and new supplementary masters share the `FigS<n>_` prefix by design
(`FigS16_survival_vs_expression.pdf` is a superseded legacy file,
`FigS16_SMVT_MMGGBSA_decomposition.pdf` is a new-but-withdrawn one). Any cleanup that
globs `FigS16_*` or `FigS<n>_*` therefore cannot tell "remove the old" from "remove the
new", and it has already eaten a same-prefix new file once.

Rule adopted: removals match **full old filenames**, never a numbered prefix glob. The
FigS16 withdrawal was carried out that way and the legacy `FigS16_survival_vs_expression.*`
set is confirmed intact.

## FigS16 disposition, settled

The producer `fig_si_mmgbsa_decomp.py` is retired behind a `sys.exit` guard with the
reason inline, so a glob over `fig_si_*.py` cannot resurrect it. The four leftover
artefacts (written before the guard landed) were removed by exact name from both figure
directories. The tex references it zero times and the supplement is FigS1-FigS15.

One correction to my own report: I first told the SI lane the file had been deleted by
cleanup and asked for the script to be retired; the lane then read that as an accidental
deletion and regenerated it. The withdrawal was deliberate and is now stated where it
will be found - in the retired script's docstring and in FIGURE_PLAN.md - not only in a
chat message.

## Visual pass 2026-11-26 — every claim adjudicated against geometry, not accepted

An independent eye pass (18 figures, rendered at 150 dpi) reported 11 figures carrying at
least one defect. Measured rather than trusted, because the same session had already been
wrong in both directions. Outcome: **4 of 11 confirmed, 7 refuted, and the eye pass missed
the single worst figure in the set.**

Confirmed (fix dispatched):
- **FigS3_SMVT_enrichment — 52 colliding pairs, worst 21%.** The eye pass graded this
  figure "OK". Long pathway labels ("Sulfur compound metabolism", "Organic anion transport",
  "Organic acid transport", "Carboxylic acid transport") crowd the category axis. This was
  invisible to the shipped gate because its threshold was 0.30; lowered to 0.10 it is the
  worst figure in the package. **Both passes were necessary and neither was sufficient.**
- **FigS13_SMVT_survival_vs_expression — 3 pairs:** STAD on the "2.4" tick (22%), LGG on
  MESO (24%), LGG on KIRP (17%). Matches the reported cluster.
- **Fig5_SMVT_virtual_screening — 1 pair:** Naftazone on Esketamine (23%).
- **FigS9_SMVT_dccm — titles adjacent at 6%,** reported as "collide into one string". Real
  adjacency, exaggerated severity.

Refuted by measurement:
- **FigS6 colour-only — no.** Measured against cividis over the figure's own vmin=1.5/
  vmax=6.0: the `set_bad` grey #f0f0f0 has relative luminance 0.871 while the lightest
  plotted colour (6.0 A) is 0.790, and **0% of the scale lies within 0.04 luminance of it**.
  Separately, the page already carries a text key ("grey cells = no contact recorded") and
  H-bond cells carry a white/black star, so colour is not the sole encoding. (My first
  probe of this measured against the wrong colormap and reported the opposite; corrected.)
- **FigS8 missing panel letters — not a defect.** The legend opens "Single plate:" and
  references no letters; `rendered_panels()` returns none. Self-consistent, and it satisfies
  the rule that a single plate must not carry a stray "a".
- **Fig3 (V120I/F vs R142*), Fig6 (7.0 threshold vs biotin), FigS1 (letter a vs the 1.0
  tick), FigS11 (BIO), FigS12 (atom labels) — 0 overlapping pairs at a 5% threshold.**
  Consistent with the pass's own caveat that it judged fine detail at reduced resolution.

Known blind spot left open, deliberately: **text over 3D-rendered data** (FigS12's atom
labels over bonds) is not measurable by either audit — `audit_text_overlaps.py` sees only
text-vs-text, and `overlay_collisions` excludes the 3D collection classes. It needs an eye
at print zoom, not a gate. Do not record FigS12 as machine-verified.

## 300 dpi zoom check 2026-11-26 — the class no gate of mine can see

Rendered FigS11 and FigS12 at 300 dpi and looked at the pixels, because both were accused
of text-over-data defects that `audit_text_overlaps.py` (text-vs-text only) and
`overlay_collisions` (legends/annotations only) cannot measure.

- **FigS12 - REFUTED.** The charge was "3D pose atom labels overlap each other and bonds".
  There are no atom labels on that panel at all: it is spheres, bonds, X/Y/Z ticks and a
  two-entry legend. The pass read the axis tick labels as atom labels.
- **FigS11 - CONFIRMED.** "BIO" prints as "B" in the right-hand scatter's bottom-left
  cluster, its own marker sitting on the "IO", and a second label is clipped at the panel
  edge. This is plain `ax.text` over a PathCollection, which is precisely the gap: the
  overlay gate's artist list covers legends, bbox-annotations and annotations, not direct
  labels. Fix dispatched as label placement only.
- **FigS12 whitespace - deliberate, left alone.** ~40% of the canvas height is blank
  between panels a and b. Traced before touching: `hspace=0.55` is annotated in the source
  as the clearance that keeps the 3D pane's "X (Å)" label off panel b's title - a collision
  the overlap audit had already caught once. Reducing it trades dead space for a defect.
  Reclaiming the space properly means flattening the 3D box aspect, which re-tunes the
  pose rendering; not worth it for an SI figure while other lanes depend on the current
  geometry. Panel b's y range 0-3.4 A for a curve that peaks at 0.65 A is likewise
  deliberate (source comment: the mean/3.0 A labels live in the band above 0.7 A), and it
  carries the scientific point that RMSD stays far below the 3.0 A same-fold threshold.

Follow-up once the lanes land: add plain `ax.text` to `overlay_collisions`' overlay set so
this class is gated rather than eyeballed. Deferred deliberately - editing the shared style
module while three lanes are calling `save_pub` is the collision that blocked the SI lane
earlier in this project.

## Why "marker over label" is NOT being turned into a gate

FigS11's "ESK" printed as "K" because a neighbouring marker sat on the label's first two
glyphs. `audit_text_overlaps.py` reported 0 pairs for that figure, correctly - it measures
text against text only. The obvious next step is to widen `overlay_collisions` to plain
`ax.text` and switch its denominator to the smaller of the two areas, which is what would
catch a small marker inside a wide label.

That is deliberately NOT done. The smaller-area denominator is the same rule that made the
first two overlap heuristics fail earlier in this project: applied to markers, every direct
label sitting on a point cloud - Fig. 1's and Fig. 2's UMAP, where labelling points *on* the
cloud is the intent - becomes a violation. "Text annotating data" and "data intruding on
text" are not separable geometrically, so the gate would either cry wolf on correct figures
or need a semantic exception list that is really just the answer hard-coded.

Decision: the fix lives in the figure script as obstacle-aware placement (the pattern that
worked for FigS13: run after scales/ticks are final, move one label at a time by minimal
translation, demand a gutter, clamp inside the axes, and include markers in the obstacle
set), and acceptance is a 300 dpi pixel look, which is the only test that actually saw the
defect. Four hand-tuned offsets on FigS11 each moved the collision rather than removing it
- along-diagonal hits the next point, one perpendicular side stacks onto the point below,
and a white halo whitened the markers, which misrepresents the data.

## FigS11 closed, and two process faults worth keeping

FigS11's scatter labels now ship from a search that runs after the scales, limits and note
box are final, with labels at zorder 6 over markers at zorder 5. Verified independently:
`label_clashes=0` on three consecutive runs, all eight labels present in the shipped PDF
text, and the text+position fingerprint identical across runs (the byte-level md5 differs
only because matplotlib stamps a CreationDate). rho=0.976, R2=0.975, RMS 2.77 unchanged.

Fault 1 - **I created the lane collision I keep warning about.** I hand-edited
`fig_si_gb_model_checks.py` four times, then dispatched fix-s11 to the same file while
fix-labels was still alive and had also been given that file mid-flight. fix-s11 correctly
stopped and reported the concurrent writes instead of pushing through. Rule: never dispatch
a file that has uncommitted edits from your own hand in flight, and do not add scope to a
lane that is already running on a file another lane owns. Serialise by file, not by task.

Fault 2 - **my eye was wrong on a claim I had just made about the value of my eye.** At 600
dpi I read "seven labels, FUR missing" and treated it as a defect in the lane's work. The
PDF's own text contains all eight, and `valid` keeps all eight compounds - my crop simply
cut FUR off. Counting beats looking, including when the looking is the thing I argued for
two messages earlier. The 300/600 dpi look is still the right acceptance test for
marker-over-glyph, because no audit measures it; it is not a substitute for a count.

### Who actually shipped FigS11 - correcting the record above

Three writers hit `fig_si_gb_model_checks.py` in this window, not two: my four hand-tuned
offsets, then fix-labels' search block (on disk 10:05-10:11), then fix-s11's version
(written 10:16:58, run 10:22:24) which replaced it. **The shipped implementation is
fix-s11's.** I first told the main session it was fix-labels', and separately told fix-s11
there was no rival - both wrong, and both wrong in the same direction, which is the point:
my hand on the file is what made the authorship unreadable to everyone including me.

State verified after the fact, so the artefact is trustworthy regardless of who wrote it:
disk == HEAD with nothing uncommitted; HEAD carries the search (GUTTER / free-or-out /
label_clashes) and none of the old fixed-offset lines, so `git checkout` cannot resurrect
the "ESK" printed as "K" defect; no merge residue (no SLOTS, no ann.remove); shipped PDF
carries all 8 labels.

fix-s11's one addition beyond the FigS13 pattern is worth keeping in mind for any future
placement search: of the four escapes from an overlapping box, the ones the frame blocks
must be **dropped, not clamped** - clamping let FUR, three units under the top edge, park
half inside its own marker. A clamp is only safe when it cannot land back on an obstacle.
