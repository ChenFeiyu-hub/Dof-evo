# Dof stress responses on the five-species protein tree

Manuscript Figure 2 uses Table S4 and the 69-tip, five-species protein phylogeny. The algal two-project analysis has its own figure identifiers in this repository. Its F1–F3 correspond to manuscript Figures 5–7.

```bash
python -m pip install -r requirements.txt
python evolution/stress_response.py all --out results/stress
python evolution/tree_models.py --out results/tree-models
python tests/test_evolution.py
```

The release includes the 784 original observation rows exported from Table S4, the six analytical Newick trees and a node registry. Any checkout location works. The optional flags `--observations`, `--tree` and `--nodes` accept explicit input files. The runner writes a new output directory atomically and records the versions, seeds, data scope and sampling settings. To verify the supplied CSV against the manuscript workbook, export to a new file with the command below. The field named “Dataset form PhytoStress” in the worksheet maps to `Dataset`. Source row order, including repeated observations and missing adjusted P values, is preserved.

```bash
python evolution/extract_stress_table.py --workbook external/manuscript-tables.xlsx --sheet "Table S4" --out results/table-S4.csv
```

| Manuscript content | Handoff code and release stage | Main result |
| --- | --- | --- |
| Figure 2A, Table S4 and S7 | Input processing shared across the three contributed scripts. `states` | Per-gene, per-stress effects and direction in `gene_stress_from_original_excel.csv`. The 69 tips, including completely unobserved genes, are retained in `tip_state_matrix.csv`. Observation-level effects are in the input CSV. |
| Figure 2B | `recompute_breadth_prevalence.py` → `breadth` | Complete-case breadth distribution, one-observation-per-stress sensitivity and stress-specific prevalence |
| Figure 2C | `validate_distance_analysis.py` → `distance` | Per-pair coordinates, species and clade tests, permutation distributions, leave-one-gene/stress and random-observation sensitivities |
| Figure 2D–E and S8 | `run_asr_mk.py` → `asr` | A/B sister-clade joint probabilities, all internal-node marginals, displayed Figure 2E matrix and sensitivity analyses |

## Measurements and missingness

Six treatments were retained. The Table S4 input also includes 202 salicylic-acid observations, available for audit. Of 582 observations under the six treatments, 568 had a finite log2 fold change and adjusted P value. Of 414 possible gene–stress pairs, 370 were evaluable. At least one eligible observation with adjusted P < 0.05 gives a responsive tip. All eligible observations nonsignificant gives a nonresponsive tip. With no eligible observations the state is unknown. AT4G21030 and AT4G21050 are present on the tree with all six traits missing. The Cr and Kn protein accessions in the expression table map to the sole Dof locus of their species. Other accessions map to gene keys after the transcript suffix is removed.

The original heat observation for AT4G00940 has both log2 fold change and adjusted P equal to zero. The primary binary call follows the contributor’s significance rule. Its direction is recorded as undefined by the sign, and an alternative analysis masks the heat state for this locus. The raw values are retained.

Breadth counts responsive stresses among genes measured for all six. The complete counts are 1, 1, 2, 31 and 21 for Cr, Kn, Mp, At and Os. Prevalence for a species and stress uses all evaluable genes in that cell. The 3,000-draw sensitivity chooses one eligible observation per gene and stress in stable gene-key order. Both the primary breadth and the sampling sensitivity derive from Table S4.

## Binary character models

The tree is rooted halfway along the terminal edge leading to CrDof. Rooting preserves all 2,346 original pairwise patristic distances. Node IDs map to exact descendant sets and survive child-order changes. Support labels follow their original unrooted bipartitions when the tree is reoriented. The Newick export preserves 12 significant digits of branch length. The separate 632-sequence PF02701 display tree with a shortened branch is documented in [Protein tree models](tree-models.md).

A separate binary continuous-time Markov model is fitted to each stress on the fixed gene tree. State 1 represents detectable transcriptional response. The equal-rates (ER) model has one gain/loss rate. The all-rates-different (ARD) model estimates a gain and a loss rate. The transition matrix is computed for the length of each edge. Missing tips contribute a likelihood vector of (1,1). Scaled pruning gives the whole-tree likelihood. A second pass incorporates information outside each clade to obtain marginal node probabilities.

The root prior is (0.5,0.5) in the primary analysis. Both models are fitted by maximum likelihood and weighted by exp[−0.5(AICc − minimum AICc)], normalized within stress. The effective sample size for the correction is the number of observed tips. The probability for a pair of sister states is integrated over the state of their common parent within each model before averaging across models. The sum of six marginal probabilities gives the expected number of responsive traits at a node. Masked Cr, absolute significant fold-change threshold of 1, stationary-root prior and the heat anomaly are separate sensitivity analyses.

## Phylogenetic and response distances

Within Arabidopsis and rice, the signed observation with the largest absolute log2 fold change is retained for each gene and stress, among observations with finite fold change and adjusted P. Ties use the order in Table S4. Each stress is standardized across the complete genes of its species. For each pair the functional distance is the root mean square of six standardized differences. A binary Hamming distance is also evaluated. Protein distances use the sums of branch lengths on the original unrooted 69-tip tree.

The continuous primary tests compare 465 pairs from 31 Arabidopsis genes and 210 pairs from 21 rice genes. Spearman correlation relates the two distances. Entire gene labels are permuted within species, and within the tested clade for subanalyses. The two-sided Monte Carlo P value counts permuted statistics at least as distant from the empirical null mean as the observed statistic, with a plus-one correction. The random streams follow the contributor’s ordering and seed 20261113. The four exploratory species-balanced clade tests are adjusted together by Benjamini–Hochberg. Random-observation sensitivity uses 400 draws per species. An optional historical comparison table can be supplied through `--reference-distances`.

| Distance setting | Arabidopsis ρ | Arabidopsis P | Rice ρ | Rice P |
| --- | ---: | ---: | ---: | ---: |
| Original handoff, 4,999 permutations | 0.375547 | 0.0010 | 0.246387 | 0.0608 |
| Manuscript count, 9,999 permutations | 0.375547 | 0.0006 | 0.246387 | 0.0599 |

Use `--permutations 4999` to reproduce the original handoff setting. The default is 9,999 to match the manuscript methods. The figure draft lists rice P = 0.0539. Reproduction of that exact P value requires the plotting run's permutation details. The rank correlation agrees and the inference at the 0.05 threshold is the same. The 12 primary ER/ARD fits converged. All 408 stress-by-internal-node marginal probabilities and the six A/B joint distributions agreed with an independent run of the contributed numerical code on these inputs.
