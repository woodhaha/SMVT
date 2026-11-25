"""Replace the 26 SI figure legends with the final 15, written from what is drawn.

Panel letters were read off the masters with fig_style.rendered_panels() before this was
written, not copied from the old legends: four of the new figures are single plates with
no letters (S2, S6, S8, S9), three are two-panel, and S15 is four-panel. Numbers that the
figure lanes recomputed and found disagreeing with the text are quoted at the recomputed
value with the source named, per 06_Logs/figure_rebuild_discrepancies.md.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "npj_manuscript.tex")
START, END = 573, 623          # 1-based inclusive: Fig.~S1 .. Fig.~S26

LEGENDS = r'''\noindent\textbf{Fig.~S1} \textbf{| Prognostic association of SLC5A6 expression in the six FDR-significant cancer types.} (a) Kaplan--Meier overall survival by median-split SLC5A6 expression for LGG, KIRC, ACC, MESO, SARC and UVM. (b) Hazard ratios with 95\% confidence intervals from univariate Cox regression, same six types. Hazard ratios and $P$-values are those of Table~\ref{tab:survival}; the Benjamini--Hochberg $q$ column recomputed here from \texttt{pancan\_survival\_corrected.csv} runs marginally below the table's (KIRC $1.3\times10^{-4}$ versus $1.5\times10^{-4}$), a difference in the number of tests entering the correction rather than in the statistics themselves. Median split is a modelling choice, not an optimal cut-point.

\noindent\textbf{Fig.~S2} \textbf{| Docking affinity by chemical family.} Single plate: box plot of AutoDock Vina scores across families carrying at least three compounds, with the biotin reference and the $-$7.0~kcal/mol hit threshold as dashed lines. Scores come from the archived screening table and inherit its ligand charge preparation, which is not uniform across rounds (Methods); family membership is a classification of the docked library, not an independent measurement.

\noindent\textbf{Fig.~S3} \textbf{| Pathway enrichment of the SLC5A6 interaction network: coherence, not independent confirmation.} (a) Gene Ontology biological process terms. (b) KEGG pathways. (c) Reactome pathways. Bars are $-\log_{10} P$ (pathlinkR, $P < 0.05$). The network is seeded from SLC5A6 itself, so recovering vitamin-transport and carboxylate-metabolism terms is the expected outcome of asking a transporter about its own neighbourhood; the figure is retained because the fatty-acid-biosynthesis and SREBP terms connect the transporter to the proposed mechanism, not because it validates the network.

\noindent\textbf{Fig.~S4} \textbf{| Per-residue energy decomposition of the SMVT binding pocket (water-box trajectories).} (a) Biotin. (b) Esketamine. Electrostatic, van der Waals and total contributions for the dominant residues; GLU91 and GLN277 carry the electrostatic term. Single-trajectory MM-GBSA without an entropy term, so these are within-series comparisons only.

\noindent\textbf{Fig.~S5} \textbf{| Hydrogen bonding across the 100~ns water-box trajectories.} (a) H-bond occupancy, the fraction of frames sustaining each contact; biotin 85\% and phenobarbital 81\% are the highest. (b) Mean concurrent H-bond count, which separates the persistent contacts from riboflavin's non-specific multi-contact profile.

\noindent\textbf{Fig.~S6} \textbf{| Ligand--protein contact distance across the water-box series.} Single plate: colour encodes distance to each pocket residue in \AA{} and gold stars mark hydrogen-bond formation. All eight complexes engage the conserved GLN301/TYR271/PHE79 hotspot, which is the structural commonality the docking scores alone cannot show.

\noindent\textbf{Fig.~S7} \textbf{| Binding modes of the prioritised SMVT ligands.} (a) Biotin (reference), hydromorphone, gabapentin enacarbil, naftazone. (b) Esketamine, furosemide, phenobarbital, riboflavin. Pocket as grey cartoon with cyan stick residues, ligands as sticks, each labelled with its Vina and water-box MM-GBSA score. Reconstructed from the docked pose files and the Vina logs rather than from the previous rendering of this figure.

\noindent\textbf{Fig.~S8} \textbf{| Ligand free-energy landscape (PC1 $\times$ PC2) from the 100~ns water-box trajectories.} Single plate: contour surface per compound, green star marking the trajectory start and red diamond the end. The landscape is a projection of the bound-state basin, not a binding free energy.

\noindent\textbf{Fig.~S9} \textbf{| Dynamic cross-correlation maps of the eight water-box complexes.} Single plate per compound from the block-averaged covariance. Hydromorphone's map is near-uniformly positive ($+0.4$), which is a property of the underlying covariance array rather than a biological claim about that complex; it is shown for completeness and not interpreted.

\noindent\textbf{Fig.~S10} \textbf{| Cross-structure benchmark: the same eight compounds against the AlphaFold model and the cryo-EM occluded state.} (a) Paired Vina scores, identical docking box and ligand preparation in both. (b) Pocket-residue overlap. Scores recomputed from the pose logs and \texttt{docking\_comparison.json}: AF2 biotin $-$6.385~kcal/mol, cryo-EM biotin $-$5.93, furosemide $-$4.32, gabapentin enacarbil $-$5.96, riboflavin $-$1.55. Pocket agreement is 87\% precision, 95\% recall (F1 91\%), which is residue-level overlap and not pose accuracy. This figure supersedes the hard-coded values in the earlier version of it, which matched no surviving pose.

\noindent\textbf{Fig.~S11} \textbf{| Generalised-Born model robustness for the water-box MM-GBSA series.} (a) OBC1 versus OBC2 paired by compound. (b) Residuals. Recomputed from the paired record: Spearman $\rho = 0.976$, $R^2 = 0.975$, RMS model deviation 2.8~kcal/mol. The previous version of this figure reported $R^2 = 0.990$ and 2.1~kcal/mol; the latter was a standard deviation of the differences, not an RMS deviation, and the paired record gives the values shown here. Full Poisson--Boltzmann was not run because the APBS environment is no longer available, so this is a GB-versus-GB check and not a GB-versus-PB test.

\noindent\textbf{Fig.~S12} \textbf{| 5-HTP occupies the biotin substrate site.} (a) Docked poses of 5-HTP and biotin superposed, centre-of-mass displacement 0.42~\AA{} and minimum inter-ligand heavy-atom distance 0.15~\AA{}, recomputed from the surviving pose files. The 0.37~\AA{} quoted previously came from a biotin pose at $-$6.762~kcal/mol that has since been overwritten; the pose now on disk scores $-$6.816 and is the one measured here. (b) Protein backbone RMSD of the 5-HTP complex over the analysed 11.2~ns window, $0.49 \pm 0.11$~\AA{}, with more than five protein contacts retained in every frame. This is a shorter trajectory than the 100~ns series and is not cross-comparable with it.

\noindent\textbf{Fig.~S13} \textbf{| Prognostic discrimination is not the same as expression magnitude.} (a) Median SLC5A6 expression in cancer types with versus without a significant survival association (2.08 versus 2.34, Mann--Whitney $P = 0.038$). (b) Hazard ratio against baseline expression across types (Spearman $\rho = -0.16$, $P = 0.40$). Thirty cancer types enter the join, being those with both a survival result and an expression measurement; an earlier legend stated 33, which is the count of survival tests alone.

\noindent\textbf{Fig.~S14} \textbf{| Why the normal-tissue protein baseline is a detection floor rather than a refutation.} (a) Mass-spectrometry quantification across 20 normal tissues: SLC5A6 in none, against ACACB 12, HLCS 13, ACACA 17, FASN 20, BTD 20, on a resource that quantifies 32.4\% of its protein catalogue. (b) Immunohistochemistry across 45 tissues: eight Medium, eight Low, 29 Not detected, no High, antibody HPA036958 with IH and IF reliability both Approved. A low-abundance plasma-membrane transporter is exactly what this assay profile predicts, so normal-tissue negativity here constrains the baseline and does not argue against SLC5A6 expression. The tumour-versus-normal protein comparison is in Fig.~1c.

\noindent\textbf{Fig.~S15} \textbf{| Membrane-embedded, Na\textsuperscript{+}-bound trajectories: stability and site geometry.} (a--d) Ligand heavy-atom RMSD, ligand drift, protein C$\alpha$ RMSD and bilayer thickness for biotin, phenobarbital, 5-HTP and BISCF3 over 100~ns in a POPC bilayer with two coupling-site Na$^+$ ions. Mean ligand RMSD 0.56--0.82~\AA{} (BISCF3 1.06~\AA{}), mean drift 1.3--1.7~\AA{} (BISCF3 0.84~\AA{}), protein C$\alpha$ 2.1--2.7~\AA{}, thickness stable at 39.7--40.2~\AA{}. Computed from the archived per-frame files; these are the membrane results that recompute, as distinct from the affinity ranking withdrawn from Fig.~6.
'''

lines = open(TEX, encoding="utf8").read().splitlines(keepends=True)
assert lines[START - 1].startswith(r"\noindent\textbf{Fig.~S1}"), lines[START - 1][:60]
assert lines[END - 1].startswith(r"\noindent\textbf{Fig.~S26}"), lines[END - 1][:60]
assert lines[END].strip() == "", repr(lines[END][:40])
assert "SUPPLEMENTARY FIGURES" in "".join(lines[END:END + 4]), "region end is not the SI section"

out = "".join(lines[:START - 1]) + LEGENDS.rstrip("\n") + "\n" + "".join(lines[END:])
open(TEX, "w", encoding="utf8").write(out)
n_new = LEGENDS.count(r"\noindent\textbf{Fig.~S")
print(f"legends replaced: {END - START + 1} lines -> {n_new} SI legends")
print("first line still:", out.splitlines()[START - 1][:50])
print("tail after block:", out.splitlines()[START + n_new * 2][:50])
