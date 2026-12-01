# Evolution of Dof transcription factors across green plants reveals an early role in phosphate homeostasis

This repository contains the analysis code and processed source data for the study. It covers Dof evolution across green plants, ancestral reconstruction of six stress responses, Arabidopsis DAP-seq targets, and two low-phosphate time courses in *Chlamydomonas reinhardtii*. Each algal experiment includes its own wild type and mutant, with three cultures per genotype at 0, 3, 6, 12 and 24 hours.

## Reproduce the five-species stress analysis

```bash
python -m pip install -r requirements.txt
python evolution/stress_response.py all --out results/stress
python evolution/tree_models.py --out results/tree-models
```

These commands use the included Table S4 observations and Newick trees. They produce the source tables for manuscript Figure 2 and the numerical reconstruction for S8. The protein-tree model register distinguishes native ModelFinder results from author-reported models. [Stress analysis guide](docs/ancestral-response.md) · [Protein tree model evidence](docs/tree-models.md)

## Reproduce the figures

Use Python 3.12 in a virtual environment. Run these commands in the repository directory. Paths containing spaces may be quoted.

```bash
python -m pip install -r requirements.txt
python render.py main --out results/artwork
python render.py supplement --out results/artwork
```

The first drawing command produces three algal A4 vector PDFs in `results/artwork/output/pdf/`. Repository F1–F3 correspond to manuscript Figures 5–7. The second draws S1 through S17 using the original algal analysis identifiers. Their manuscript numbers are listed in the [supplement map](docs/algorithm-provenance.md#supplement-map). For one figure, use e.g. `python render.py S4 --out results/artwork`. The renderer discovers an installed Arial font and falls back to DejaVu Sans. For an explicit font, use `--font Arial --font-dir fonts`.

## Refit the algal analysis

Two integer fragment count matrices and the corresponding 60-library manifest are included. Install the R dependencies once, then run the stage needed.

```bash
Rscript env/install_r.R
Rscript env/check_r.R
python workflow.py prepare --out results/refit
python workflow.py tables --out results/refit --workers 4
python render.py main --data results/refit/figures --out results/refit-artwork
```

`tables` runs the dependencies for all three main figures. `all` also rebuilds the tables for S1–S16, including 100 culture-deletion subsets, held-out gene folds and membership-cutoff analyses. S17 can be rebuilt from the reference genome and FIMO results as described in the execution guide. Supply `--workers 1` for a serial run. Repeating a completed stage skips it. Use a fresh output directory after changing the input data or computation code.

## Repository contents

| Location | Contents |
| --- | --- |
| `config/` | Study input paths, sample-to-count mapping and manuscript settings |
| `data/counts/`, `data/annotations/`, `data/agrigo/` | Counts, researcher-defined labels, fold assignments and original GO returns with their submitted foregrounds |
| `analysis/` | Count models, WT temporal modules, DDTW, cross-project contrasts, empirical Bayes and networks |
| `figures/`, `data/figures/` | Page renderers and numerical source tables for the 20 supplied figures |
| `raw_reads.py`, `motifs.py` | Optional raw-read counting and reference-sequence scans with user-supplied inputs |
| `evolution/` | Protein-tree and model provenance, five-species stress responses, Mk ancestral states, phylogenetic distances, Arabidopsis DAP-seq intersections, GO and expression |
| `tests/` | Input/model invariants and comparison of a new fit to the manuscript |

[Input and execution guide](docs/reproduction.md) · [Figure and method map](docs/algorithm-provenance.md) · [Verification record](docs/verification.md) · [中文运行说明](docs/中文运行说明.md)

## Availability

The two algal count matrices, their figure tables, the five-species expression observations and the analytical Newicks are included. The raw FASTQs, BAMs, genome files and contributor archive are supplied separately. Import instructions for the larger contributor inputs are in the execution guide. The authors will supply the repository license and manuscript citation for public deposit.

