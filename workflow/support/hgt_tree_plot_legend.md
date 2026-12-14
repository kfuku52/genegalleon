# Reading the HGT gene-tree plots

The **HGT evidence** columns describe individual genes at the tree tips.
The table below gives the underlying values. The standard heatmap divides each
column by its maximum among the displayed tips when that maximum is positive.
For example, a Cand cell at the top of the color scale can represent several
candidate branches. Use the candidate tables for exact values and comparisons
between figures.

| Label | Meaning | Values before heatmap scaling |
| --- | --- | --- |
| **Cand** | Number of distinct GeneRax HGT candidate branches in this gene family that include the gene among their descendants. | A nonnegative count. 0 means no candidate branch includes the gene. |
| **ContamOK** | Whether the gene's taxonomic assignment in contamination QC is compatible with its host lineage. | 1 = compatible, 0 = incompatible. A blank cell means that an interpretable QC result is unavailable. |
| **Expr** | Whether at least one numerical expression value is available for the gene. | 1 = a value is available, including a measured zero. 0 = no numerical measurement is available. |
| **Intron** | Whether the observed gene structure contains an intron. | 1 = at least one observed intron, 0 = an observed intronless model. Unmeasured or solely imputed states are blank. |
| **SameSK** | Whether the gene's host and the organism of its recorded protein best hit belong to the same superkingdom or domain. | 1 = same, 0 = different. A comparison based only on names leaves this value unresolved. |
| **Syn** | Fraction of the gene's recorded nonzero-offset synteny edges that belong to neighbor groups shared by at least two tree tips. | 0–1. A blank cell means that the fraction is unavailable. |
| **Hit LCA** (**HitLCA**) | Taxonomic relationship of the gene's host to the organism of its recorded protein best hit. With a taxonomy database, this is the rank of their last common ancestor (LCA). | Examples include species, genus and family. A name-based comparison can also give species, genus or genus_mismatch. A dash means no relationship is available. |

In the standard HGT output, raw values are recorded in
`hgt_gene_candidates.tsv` and in the annotated branch tables in
`tree_plot_input`. The heatmap and best-hit labels describe supporting
evidence. The transfer direction comes from GeneRax reconciliation or is
explicitly identified as a separate proposal in a subsequent analysis.
A compatible taxonomic assignment alone does not establish genome integration.
In focused plots, **UFB** is the ultrafast bootstrap support for the marked
gene-tree branch. The focused export's README.txt describes its markers and
the associated context page.
