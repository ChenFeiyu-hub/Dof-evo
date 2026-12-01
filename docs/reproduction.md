# Inputs, commands and output directories

## Counts and design

The two compressed TSVs in `data/counts` are the unfiltered gene counts used for the final fragment-based reanalysis. Each contains one gene column and 30 library columns. The 17,693 rows are v6.1 gene loci associated with the CC-4532 v6.0 assembly. The sample manifest includes the experiment, genotype, sampling hour, replicate label, recorded FASTQ header class and the explicit count-column key. Distinct cultures were treated as independent. The two wild-type groups share a parental strain and came from separate experiments. Zero hours denotes sampling immediately after transfer.

All paths in `config/study.json` are relative to that file. A custom config can point to another location. The importer also accepts native featureCounts output with its command comment, annotation columns and original BAM column labels. Explicit `count_column` values take precedence. Unambiguous sample basenames are accepted. Duplicate gene or library IDs, missing samples, fractional counts and invalid designs stop the run.

```bash
python workflow.py prepare --config config/study.json --out results/refit
python workflow.py bgi --out results/refit --workers 4
python workflow.py tables --out results/refit --workers 4
python workflow.py all --out results/refit --workers 4
```

Use the same config and output for successive stages. An output lock protects a running computation. Each completed stage writes a small status marker. After an unclean interruption, confirm the recorded PID is no longer active before clearing a leftover `.writer`. The workflow detects changes in the source file paths, sizes and modification times. A moved checkout can use the same inputs with a new results directory. The faster redraw route uses the figure tables and does not require the original computational working directory.

| Target stage | Main output under `--out` |
| --- | --- |
| `bgi` | `models/dof_fragments`, `models/psr1_source`. Normalized counts, sampled coefficients, Wald contrasts, LRTs, sample QC and their designs |
| `reference` | WT-only size factors, fitted VST, time-test and selection audit in `reference`. Cross-project wild-type QC in `controls_QC` |
| `clusters`, `fate` | Memberships, centers, C diagnostics and nine GO foregrounds. Local mutant subgroups, DDTW distances, classifications and resampling |
| `go`, `joint` | Checked agriGO terms, comparable gene universes, directional intersections, module counts and PHAG response edges |
| `mash-single`, `mash-window` | Five-coordinate *Crdof* mixture, and independent covariance-aware window mixtures for each project |
| `network` | All tested associations, passing edges, display-subgraph selection, coordinates and GraphML |
| `tables` | Fresh inputs for Figures 1–3 in `figures/` |
| `sampling-sensitivity`, `cluster-stability`, `mash-validation` | Alternate *Crpsr1* fits, culture-deletion stability, held-out folds |
| `ddtw-diagnostics`, `membership-sensitivity`, `single-windows` | Independent DDTW path reconstruction, μ = 0.3/0.4/0.5 sensitivity, posterior early/late window projections |
| `supplement-tables` or `all` | Reconstructed plotting tables for S1–S16. S10 also uses the supplied original per-library sequencing QC. |

The supplied agriGO returns used the suggested *Chlamydomonas* background, a one-sided Fisher test, Benjamini–Yekutieli adjustment, minimum 3 mapping entries and FDR < 0.05. The returned term tables include the original submitted member IDs. `go` checks exact foreground equality before building the BP display. For a changed foreground, `clusters` writes the new lists to `go_foregrounds`. Supply matching agriGO exports and their submitted lists for the new analysis.

## Start from aligned or raw reads

Use the included count matrices for a run without the raw libraries. For a raw-level run, fill the 60 rows of `config/raw_libraries.example.tsv` in a local copy. Path columns `bam`, `r1` and `r2` are resolved against that TSV. Existing sorted *Crdof* BAMs can be used with both mates if read QC is also wanted. For *Crpsr1*, the manuscript used both original mates. Provide the reference FASTA index (.fai), matching exon GTF and HISAT2 index prefix. FAI and GTF must refer to the same CC-4532 genome.

```bash
python raw_reads.py --libraries config/raw_libraries.local.tsv --gtf external/genes.v6.1.gtf --fai external/genome.v6.0.fa.fai --index external/index/CC4532 --threads 16 --out results/raw
```

FASTQC and fastp report on the original reads. HISAT2 aligns those reads with `--dta`. SAMtools verifies the entire BAM sequence dictionary against the supplied FAI. featureCounts uses `-p --countReadPairs -s 0 -t exon -g gene_id`, producing two fragment matrices under `results/raw/{dof,psr1}/fragments.tsv.gz`. The native featureCounts totals and assignment summaries remain in the same directories. To use these matrices, change the two `counts` entries in a local copy of the study config. The readable sample IDs in the cleaned matrices match the supplied manifest.

## Sequence analysis

Set `GENOME` and `GFF` to the study reference FASTA and matching v6.1 GFF3. `prepare` extracts the intervals, records the background and computes exact matches. `all` also runs MEME Suite FIMO 5.x and summarizes its native p and q values. On systems with multiple installations, pass the executable via `--fimo`.

```bash
python motifs.py promoter prepare --genome "$GENOME" --gff "$GFF" --out results/promoter
python motifs.py promoter all --genome "$GENOME" --gff "$GFF" --out results/promoter
python motifs.py extended all --genome "$GENOME" --gff "$GFF" --out results/p1bs
```

The proximal interval is [−1500, +200) relative to the annotated gene 5′ boundary in gene orientation. For the extended P1BS analysis, use 5 kb upstream of that boundary, the complete gene body, and 3 kb downstream of the 3′ boundary. Input coordinates, both strands, genome boundaries, CDS masking, shared loci and overlapping gene contexts are handled in the sequence modules. Synthetic consensus PWMs encode WAAAG and GNATATNC. A site tick on the main figure denotes an exact sequence candidate. Native FIMO significance and gene-level transcriptional effects are recorded separately. To use a new proximal scan when exporting figure tables, set `promoter_sites` in the study config to its `prepared/exact_sites.tsv`.

After both native scans and the count-based `all` stage, use these commands to build S17 with its genome checks and render the complete set from newly generated tables.

```bash
python analysis/sequence_figure.py --promoter results/promoter --extended results/p1bs --figure3 results/refit/figures/figure3 --out results/refit/figures/s17/data
python render.py all --data results/refit/figures --out results/refit-artwork
```

## Contributed analyses

The input importer selects the 52 documented data entries in `evolution/author_inputs.json` from the original author handoff. It verifies one entry per expected name. It is also possible to supply the same directory layout directly. The evolution code is independent of the algal counts.

```bash
python evolution/import_inputs.py "$AUTHOR_ARCHIVE" --out external/evolution-inputs
python evolution/reproduce.py all --inputs external/evolution-inputs --out results/evolution
```

Available single stages are `phylogeny`, `dap`, `go` and `expression`. `phylogeny` validates saved alignments, domain calls, edge support and rerooting. Fresh native inference is a separate operation which uses the contributed alignments by default. Add `--realign` to run MAFFT. The author specified HMMER 3.4, IQ-TREE 3.0.1 and MAFFT 7.525 for realignment.

```bash
python evolution/infer_trees.py --inputs external/evolution-inputs --out results/tree-inference --run --full-threads 16 --domain-threads 8
```

The 12 Arabidopsis phosphate DE comparisons in the DAP-seq integration have their own scope. The five-species analysis uses the separate Table S4 Dof gene observations. Its inputs, ancestral-state models and gene-label permutations are described in [Five-species analysis](ancestral-response.md). For the six trees and their selection reports see [Protein tree models](tree-models.md).

