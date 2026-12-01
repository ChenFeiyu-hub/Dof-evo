# Models for six protein phylogenies

Each row corresponds to a distinct protein alignment. The two native IQ-TREE reports for the 632-sequence Dof trees report both the model favored by BIC and the model used for tree inference. Clean excerpts, including the selected ModelFinder table rows, are stored next to the analytical trees. The contributor archive contains the original reports as `provenance/full_length_native.iqtree` and `provenance/domain_native.iqtree`.

| Tree in the manuscript | Newick tips | Selected or communicated model | Evidence |
| --- | ---: | --- | --- |
| Fig. 1B / S2, Dof full length | 632 | JTT+R9 | IQ-TREE 3.0.1 report. BIC selection and fitted model agree on 5,231 alignment sites. |
| Fig. S3, Dof domain PF02701 | 632 | Q.PLANT+I+R5 | IQ-TREE 3.0.1 report. BIC selection and fitted model agree on 58 alignment sites. |
| Fig. 2 / S8, five-species Dof | 69 | Unassigned | The supplied tree supports the character and distance analyses. The correspondence mentions PMB+F+R6 without identifying its input alignment. |
| Fig. S4, GI | 36 | Q.MAMMAL+G4 | Communicated model. The tree is available. The native selection report is outstanding. |
| Fig. S5, FKF1 | 109 | Q.PLANT+I+R5 | Communicated model. The tree is available. The native selection report is outstanding. |
| Fig. S6, TPL | 147 | Q.PLANT+R6 | Communicated model. The tree is available. The native selection report is outstanding. |

For 632 full-length and 632 domain sequences, the author’s native command requested protein data, ModelFinder and BIC, 1,000 SH-aLRT replicates and 1,000 ultrafast bootstrap replicates. The public native inference script requests the same settings and reads the selected and fitted model from the resulting report. The independent saved-tree validator reads the published report excerpts and verifies the associated analytical Newicks and alignment dimensions.

A protein substitution model describes exchangeabilities, amino-acid frequencies and variation of rates across sites. ModelFinder compares candidate models for the supplied alignment using an information criterion. IQ-TREE searches tree topologies and fits branch lengths by likelihood under the selected model. SH-aLRT and UFBoot address support for splits. In Q.MAMMAL and Q.PLANT the name identifies the source of the empirical matrix. The +F option uses frequencies from the current alignment, +I estimates a proportion of invariable sites, +G4 discretizes gamma rate variation into four classes and +Rk estimates k FreeRate classes. [IQ-TREE models](https://iqtree.github.io/doc/Substitution-Models) · [IQ-TREE command reference](https://iqtree.github.io/doc/Command-Reference)

The downstream Mk analysis uses a known protein-tree topology and its branch lengths to model gains and losses of binary transcriptional responsiveness. ER and ARD refer to this trait process. Their AICc weights are calculated independently of the BIC selection for protein sequences. [Five-species analysis](ancestral-response.md)

## Check or extend the register

```bash
python evolution/tree_models.py --out results/models
python evolution/tree_models.py --author-archive external/contributor.zip --out results/models-native
python evolution/tree_models.py --report gi=external/gi.iqtree --out results/models-updated
```

The second command reads the two full native reports and verifies their associated original trees. The last command associates a new report with an explicitly named tree. When available, the program checks the report sequence count and the tip labels in embedded Newicks. A native record with an identified criterion and selected model is required for adding a selection result. The summary retains separate fields for reported, selected and fitted model names. A tree file alone supplies topology and edge data in this handoff.

The GI tree has 36 unique terminal labels. The FKF1 tree has 109 labels under 31 species codes. Its incoming filename contains 97, and Table S3 lists 65 FKF1 proteins. The TPL tree has 147 labels under 32 species codes, compared with 145 in its filename and Table S3. Counts of loci, representatives, isoforms or comparison proteins can differ. The available records do not establish which selection accounts for either difference. Use the tip-by-species output to reconcile the final alignments and the Table S3 lists.

The incoming PF02701 display tree shares all 1,261 unrooted splits and support labels with the analytical tree. The single edited terminal branch, Arath_AT4G21030.1, has length 1.3298399835 in the analytical tree and 0.0298399835 in the display tree. The author's rendering notes identify the shortening as a graphical convention. `dof_632_domain.nwk` stores the analytical tree and `dof_632_domain_display.nwk` the separate drawing copy.
