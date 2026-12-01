# Release verification

The deposited count matrices and a separate set of frozen plotting tables provide two checks on the manuscript. Both 30-library count matrices were refitted. Core analyses were run in stages and their figure tables compared by gene ID, module, contrast and edge endpoints. This document records the reference dataset for this release.

| Analysis | Reproduced result |
| --- | --- |
| Counts to differential expression | 17,693 input loci per experiment. 15,467 genes passed the model filter for *Crdof* and 15,944 for *Crpsr1*. The five same-time *Crdof* comparisons yielded 5,426 distinct DEGs. |
| WT modules | 3,868 DEGs entered the WT time-course analysis. C = 9 gave 2,234 core genes at μ ≥ 0.4 and 1,634 noncore genes. Another 1,558 DEGs were outside the WT temporal input (MO). Core totals at μ ≥ 0.3 and ≥ 0.5 were 3,098 and 1,409. |
| DDTW | Independent reconstruction matched the R classification in all 33 mutant subgroups representing 2,234 core genes. Maximum absolute score difference was 2.24 × 10⁻¹⁵. |
| GO | The IDs submitted to agriGO matched each of the nine rebuilt foregrounds. In M09, four of 87 mapped foreground genes had GO:0006817; 12 of 6,181 background genes had the term. The returned BY FDR was 0.018. |
| Two-project comparisons | B, late G and late I yielded 71, 699 and 10 jointly detected genes. Six late-I genes were negative in both projects and belonged to M09. |
| Empirical Bayes | The refit reproduced the main module posterior summaries and the candidate window posteriors. Gene-fold evaluation, fixed-prior comparisons and alternative early/late windows were also recalculated. |
| Expression network | 13,396 expression-eligible genes, 46 registered anchors, 39 eligible anchors, 521,664 pairs examined, 13,585 associations passing in at least one project. The display contained 355 nodes and 1,052 edges. |
| Motif coordinates | The extracted genome intervals reproduced the archived exact candidates. In the extended scan, 69 distinct genomic loci generated 77 gene-context observations. In the 21 main-figure genes, 42 genomic loci generated 46 observations. |
| Collaborator inputs | 632 proteins in 36 species. Rerooting preserved 199,396 pairwise patristic distances. The DAP-seq intersection gave 21,129 TF–gene pairs for 14 AtDof factors and 7,484 distinct targets. Numerical enrichment checks covered 36,924 term records in 24 groups. |
| Five-species independent reconstruction | Table S4 contributed 784 rows. The 69-tip tree has 68 internal nodes. The release reproduced all 408 primary marginal probabilities, six A/B joint distributions, 378 focal-node sensitivity records and 30 prevalence values from the contributor algorithms. |
| Evolutionary distance checks | Within each of the 4,999- and 9,999-permutation runs, the refactored implementation matched the contributor algorithm across 16 species and clade tests. Each run also matched the 2,400 random-observation sensitivity correlations. [Per-species results](ancestral-response.md) |

All three main and 17 supplementary figures rendered as single-page A4 PDFs. A same-font comparison of the archived-table and rebuilt-table renderings returned identical extracted figure text on all 20 pages. Small antialiasing differences were visible to a pixel comparison on Figure 3 and S6. S17 used the original server FIMO results together with independently checked exact coordinates.

The manuscript's count-model run used DESeq2 1.46.0. The independent release check used R 4.4.1, DESeq2 1.44.0, BiocParallel 1.38.0, SummarizedExperiment 1.34.0, S4Vectors 0.42.1, e1071 1.7.17, clue 0.3.68, ashr 2.2.63, mashr 0.2.79 and jsonlite 1.8.9. Python was 3.12.14 with NumPy 2.3.5, pandas 3.0.1, SciPy 1.18.1, Matplotlib 3.10.7, NetworkX 3.7, ReportLab 4.4.9 and threadpoolctl 3.7.0. Numerical comparisons use tolerances for cross-version floating-point differences.

## Run the checks

From the repository directory, the short tests exercise count import, model identities, phylogenetic pruning and rerooting, gene-label permutation, motif matching and strand/interval handling. The last command compares a completed main analysis against the manuscript source tables.

```bash
python tests/test_inputs.py
python tests/test_evolution.py
Rscript --vanilla tests/contrasts.R
python motifs/promoter_fimo/tests/test_core.py
python motifs/p1bs_context/tests/test_context.py
python tests/check_refit.py --run results/refit
```

For a completed `workflow.py all` run, append `--supplements` to check the independently selected TF cohort and the S10–S13 control, fit and module counts.

To check against newly prepared genome intervals as well, add `--promoter results/promoter --extended results/p1bs` to the last command. Sequence preparation was tested against the study genome and annotation. Native FIMO q values were checked from the server output. Raw FASTQ realignment, a new FIMO search and native HMMER/MAFFT/IQ-TREE inference require their external inputs and executables. The contributor's saved alignments, tree outputs, DAP, GO and expression data were verified separately.

