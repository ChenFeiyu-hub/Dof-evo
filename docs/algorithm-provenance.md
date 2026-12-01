# Figure sources and analytical choices

RNA-seq F1–F3 below are repository figure identifiers for Figures 5–7 in the full manuscript. For manuscript Figure 2 and S8 see the [five-species stress analysis](ancestral-response.md). For manuscript S2–S6 see the [protein tree register](tree-models.md).

## Figure 1

WT and *Crdof* form the first experiment. The mean of normalized counts, replicate support, the WT time LRT and the maximum absolute shrunken temporal contrast define the WT trajectory screen. WT-based normalization and the WT-derived VST are projected onto the mutant. The final module population intersects the WT screen with genes detected in at least one of the five matched-time mutant-versus-WT tests. The fitted expression coordinates at the five sampling times are standardized separately for trajectory shape.

The fuzzy partition uses the e1071 fuzzy c-means engine also used by Mfuzz. The primary resolution is nine with fuzzifier 2 and a core cutoff of 0.4. Resolution diagnostics include gene splits, Kwon and Xie–Beni scores on C = 2…24, and the C6–C9 comparison. The Hungarian assignment against `data/annotations/module_label_centers.tsv` names freshly fitted centroids after the fit. It does not influence membership estimation. The suffix N denotes membership below 0.4 in the maximizing module. MO is a direct DEG outside the WT dynamic input.

The original project’s local fuzzy clustering and DDTW kernels are maintained in `analysis/lib/trajectory_math.R`. Within each WT core, mutant curves are grouped locally. Natural cubic splines through the five actual sampling times are evaluated on 100 positions. Central finite differences and an unconstrained derivative DTW path quantify shape distance. The normalized span difference and path displacement give separate amplitude and phase measures. The hierarchical rule checks shape > 0.15, amplitude > 0.15 and phase > 0.25 in that order. Evaluable genes inherit the label of their maximum-membership local subgroup. A local membership below 0.5 is carried into the confidence display. These comparisons describe the measured curves and their interpolants.

Figure 1E uses a five-coordinate *Crdof*-only mashr fit on coefficient-derived mutant effects with regular finite standard errors and expression in all ten cells. The model learns a mixture of covariance patterns across genes. Linear contrasts yield posterior means for baseline and baseline-adjusted effects at each time, and for the late window. The bars summarize the fraction of eligible core genes with directional posterior support of at least 0.95. The fixed-prior sensitivity and held-out folds evaluate the model on the same experiment.

## Figure 2

Each project is fitted separately. The *Crpsr1* primary model includes the FASTQ header class as a nuisance coefficient within a genotype-by-time cell-means design. The raw replicate labels are reused at each time and treated as independent cultures. Both projects use the same fragment and gene-filter rules. Benjamini–Hochberg adjustment pools finite p values across genes and times or windows within each project/entity/contrast-kind family.

Let G(t) be mutant minus own wild type on the log2 scale. B = G(0) and I(t) = G(t) − B. The early and late windows give equal weight to 3/6 h and 12/24 h, respectively, inside the fitted contrast. A gene must be testable in both experiments for a cross-project comparison. Figures display the signed intersections, module membership, jointly detected late I genes and four focal effect series. WT/C30 differences are assessed using the two projects’ controls and retain the experimental batch distinction.

## Figure 3

The expression network screens 45 phosphate-prior loci plus CrDOF against the common expression-eligible universe. CrPSR1 is already a member of the 45-locus set. Positive within-genotype covariation, 1,000 stratified resamples and leave-one-time-point-out stability determine passing pairs. The display subgraph uses an explicit neighbor budget after screening. In the adjacent signed response network, an edge represents the corresponding mutation-associated B, GL or IL effect with family-level q < 0.05. The four highlighted loci are CrPTC1, CrPTB7, CrPTB2 and CrPHO1.

Figure 3C uses a different mashr observation model from Figure 1E. It fits B and GL separately within each experiment, incorporating each gene’s sampling covariance recovered from the Wald standard errors. IL is a posterior projection GL − B. Templates are trained on the common eligible loci after excluding the two mutated regulators. Prior-gene posteriors are displayed with the exact sequence-site annotations. The lower strip reserved for experimental results is part of the supplied layout. Binding and reporter evidence require their respective experiments.

## Supplement map

`render.py` draws these pages from the corresponding numerical source tables. The computation entry points give refitted intermediates and the principal diagnostics. Some supplemental pages use curated orders, selections and display summaries from the manuscript. The archived figure tables permit a direct redraw of every page.

| Repository page | Manuscript supplement (v5 draft) | Data and purpose |
| --- | --- | --- |
| S1–S2 | S12–S13 | Resolution diagnostics and original WT fuzzy trajectories |
| S3–S4 | S14–S15 | Mutant local cluster selection, DDTW scores and worked warping paths |
| S5 | S16 | Threshold sensitivity at μ = 0.3, 0.4 and 0.5 across nine modules |
| S6 | S17 | Held-out evaluation, fixed versus adaptive priors and posterior window effects |
| S7 | No separate page listed | GO molecular function and cellular component |
| S8 | S18 | TF expression and module assignments |
| S9 | S20 | The complete phosphate prior |
| S10–S13 | S21–S24 | Wild-type background and sample QC, *Crpsr1* sensitivity, cross-project concordance and per-time module distributions |
| S14–S16 | No separate pages listed | Network stability, prior-gene scopes and candidate-model sensitivity |
| S17 | S25 | Extended P1BS mapping for the 21 genes shown in repository Figure 3C |

Manuscript S19 covers a separate high-light growth experiment. The repository renderer uses the stable page identifiers in the first column.

agriGO is the external enrichment service for the algal analysis. Its tables and submitted lists are retained together. The contributor’s Arabidopsis GO results use separate inputs, universes and multiple-testing families. The final algal figures use the declared two-project, nine-module workflow. Prior pCRE classifier experiments, SPX1 time-course comparisons and the exploratory GRN are outside this version.


