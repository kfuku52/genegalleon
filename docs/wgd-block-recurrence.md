# Recurrence of family placements in self-synteny blocks

For one species on one branch, do placed orthogroups (OGs) share original
blocks more often than expected given the number placed on each chromosome
pair? This offline Python 3.12 diagnostic reports counts and conditional
moments. It makes no WGD calls and changes no pipeline settings or thresholds.

## Run

From the project root, choose a new output directory.

```sh
python -B workflow/support/wgd_block_recurrence.py \
  --panel panel --anchors self --gene-trees trees.zip --out recurrence
```

The program uses the standard library and the existing diagnostic readers.
Use the [family-edge input formats](wgd-family-edges.md#panel-and-physical-candidates).

* The panel contains `MCL_Orthogroups.tsv` (one owner per gene),
  `hierarchy_branches.tsv` (nested or disjoint clades, one tip per species,
  optional root) and `bed/SPECIES.bed` (chromosome, start, exclusive end, gene).
* Supply original uncompressed `SPECIES.anchors` files with `###` block
  delimiters and two genes plus a score on each link row. Repeating a block
  or swapping its two arms across all rows leaves all three reports unchanged,
  even for rejected blocks. Swapping only some rows can invalidate the arms.
  Missing BEDs, missing anchors and zero-byte anchors supply no pairs. Their
  species can still supply sequence evidence. At least one anchor file must
  contain links. A nonempty file with only headers or comments is invalid.
* Supply a ZIP of `OGID_root.nwk` entries. The shared index checks the entire
  inventory, including unknown, duplicate, empty or unsafe tree entries.
  An absent OG tree is a recorded sampling failure. Each requested tree
  must parse as one Newick with unique leaves from its own OG.
* Keep inputs fixed during both anchor scans. Validation failures leave no
  new report. The shared output writer stages three UTF-8 TSV files privately
  and refuses to overwrite an existing destination.

## Which pairs can corroborate one another?

1. Use `wgd_family_edges.read_candidates`. In a valid original block each arm
   lies on one chromosome. On a shared chromosome the two arm spans must be
   disjoint. Normalize direct same-OG links by the two BED spans. Count
   distinct physical pairs per species and OG before checking any tree.
   Keep only groups with `candidate_pairs == 1`, including groups with extra
   unlinked or unobserved copies. Two different links sharing a gene still
   count as two.
2. Rescan with the same `blocks` and `valid_arms` readers. Check the **whole**
   original block before selecting retained links, including rows involving
   genes outside the panel. Two different OGs in a species are neighbors
   exactly when both retained pairs occur as direct links in at least one
   common valid block. Repeated links, repeated blocks and multiple shared
   blocks give one undirected edge. For example, blocks containing U,V and
   V,W give two edges. U and W still need a block of their own together.
   Sharing a chromosome pair alone gives no edge.
3. For each linked species, test every nonroot clade F that contains it and
   has two immediate daughters. A is the daughter containing the
   lexicographically first species of F. Let P be the immediate parent of F.
   For eligibility require a tree, both linked genes, a binary P, an observed
   gene from F's sister, an observed gene outside P and at least two observed
   genes in the daughter opposite the linked species. Those two genes may
   come from one or several species. A child of the root has no possible
   outside gene.
4. Use the [full family split rule](wgd-family-edges.md#the-displayed-splits)
   via `wgd_family_edges.observe` on the unpruned tree. At the divergence of
   the linked genes viewed from the outside, the two arms must exhaust the
   split, contain only focal genes and each represent both daughters. Every
   extra observed gene constrains this test. Count provisional placements of
   the **same physical pair** across all containing binary branches first.
   Withhold every placement of a pair that qualifies more than once. A
   different pair or a different species placing the OG cannot supply a hit.
5. For each branch and species, build the graph induced by all eligible
   pairs (`all`). Repeat on the subset with exactly two **membership**
   copies in this species (`exact`). Recompute every degree, hit count,
   corroboration and moment on that subset. Filtering out an extra-copy
   neighbor can leave an otherwise placed OG isolated.

Each requested tree is read once. A temporary SQLite index holds the pair
outcomes between the tree pass and reporting by branch. The program retains
block incidence and forms one neighborhood at a time, without expanding
blocks into a global list of edges.

## Conditional reference

Within a branch, species and variant, stratify by the exact unordered pair
of chromosome IDs, including pairs of the form (c,c). Every edge stays
within one stratum because the original arms passed validation. In each
stratum fix the graph, its n vertices (including isolates), and the number
k placed. Give each k-subset equal weight, independently between strata of
that species. This is a descriptive exchangeability assumption.

A vertex is corroborated when it is placed and at least one neighbor is
placed. Given that a degree-d vertex is placed, there are C(n−1,k−1)
possible selections of the remaining labels. C(n−1−d,k−1) miss all its
neighbors. Sum the following quantity over vertices, grouping equal degrees.

```text
(k/n) * (1 - C(n-1-d,k-1) / C(n-1,k-1))
```

The expectation is zero for k = 0. Let m be the edge count, H the number
with both endpoints placed, t the sum of C(d,2) over vertices and
h(j) = C(k,j)/C(n,j) for j ≤ k, zero otherwise. Of the ordered pairs of
distinct edges, 2t share a vertex. The rest have four distinct endpoints.

```text
E[H]   = m h(2)
E[H²]  = m h(2) + 2t h(3) + (m(m-1) - 2t) h(4)
Var(H) = E[H²] - E[H]²
```

Sum observations, expectations and edge variances over the independent
strata of each species. Arithmetic uses integers and exact fractions through
aggregation. The numeric columns use decimal floating-point text for
nonintegral results only at output. A separate column preserves the exact
variance. A fixed H gives zero variance. Across species
only observations and expectations are added. There is no cross-species
variance, test statistic, p-value or significance threshold.

## TSV schema

Rows follow lexical branch ID, then species and OG ID where applicable.
Flags are 0 or 1. Counts are zero for empty sets. Taxon lists are sorted
and comma-separated, with an empty field for an empty list.

### `pairs.tsv`

One row per retained pair and containing binary nonroot branch, including
ineligible rows. Join to the family-edge pairs by `branch_id`, `og_id`,
`species`, `x`, `y` after selecting its `candidate_pairs == 1` rows.

| Columns | Meaning |
| --- | --- |
| `branch_id`, `og_id`, `species`, `daughter` | Focal branch, family, linked species and A or B |
| `x`, `y`, `chrom_x`, `chrom_y`, `copies` | Normalized genes, corresponding chromosomes and species membership count |
| `n_opposite_genes` | Observed genes in the opposite daughter, zero without a tree |
| `eligible`, `reason` | Sampling flag and `eligible` or first failed requirement in the order below |
| `state`, `placed` | Original family-edge outcome and indicator for `placed` |
| `all_degree`, `all_placed_neighbors`, `all_corroborated` | Number of distinct neighbors, number placed and corroboration flag |
| `exact_degree`, `exact_placed_neighbors`, `exact_corroborated` | Same fields after inducing the two-copy graph |

The ordered exclusions are `missing_tree`, `missing_copy`,
`unresolved_parent`, `missing_sister`, `no_outgroup` and
`insufficient_opposite`. The last can coexist with a family-edge state such
as `insufficient_daughters`. Eligible nonhits keep their topology state.
Graph fields are `NA` outside that variant, including both sets of fields
for every ineligible pair. An eligible isolate has degree zero.

### `species.tsv`

One row per `branch_id` and descendant `species`, including those with no
candidates. `status` follows the branch table. `daughter` is A, B or `NA`
without binary daughters. `missing_bed`, `missing_anchors`, `empty_anchors`
are inventory flags. `has_invalid_arms` is 1 if at least one original block
failed arm validation for this species and 0 otherwise. A missing BED
prevents arm validation, so check `missing_bed` alongside this flag.

* `nonunique_ogs` counts physical species/OG groups with multiple distinct
  candidate links. `unique_pairs` counts pair rows for this branch and
  species. `ineligible` is partitioned by the six reason columns above.
* `eligible_unresolved_split`, `eligible_external_gene`,
  `eligible_insufficient_daughters` and `eligible_ambiguous` partition the
  eligible nonhits. `eligible_extra_copies` counts eligible vertices excluded
  from the exact graph.
* Each of the following fields has both an `all_` and an `exact_` prefix.

| Suffix | Meaning, summed over chromosome pairs |
| --- | --- |
| `eligible`, `placed` | n and k |
| `with_neighbors`, `corroborated` | Positive-degree vertices and placed vertices with a placed neighbor |
| `edges`, `H` | Unique undirected edges and edges with two placed endpoints |
| `expected_H`, `expected_corroborated` | Conditional expected counts |
| `variance_H` | Conditional variance of H within this species |
| `variance_H_fraction` | The same variance as a reduced fraction or integer, for exact reuse |

### `branches.tsv`

One row per nonroot `branch_id`. The `status` is `tip`,
`unresolved_daughters`, `unresolved_parent` or `binary`. The first two have
no tests and zero graph totals. A binary focal clade with unresolved parent
retains its pair rows. `parent_id` is empty for an implicit root.
`descendant_taxa`, `daughter_a_taxa`, `daughter_b_taxa`, `sister_taxa`
and `outside_taxa` describe the hierarchy. `missing_beds`, `missing_anchors`
and `empty_anchors` list the panel-wide inventory. `species_with_invalid_arms`
counts descendant species with `has_invalid_arms` equal to 1. Exclusion
counts and variant metrics except variance sum over descendant species.

Each variant adds five distinct-family counts. `eligible_ogs`, `placed_ogs`
and `corroborated_ogs` count each OG once if any descendant species meets
that condition. `both_daughters_ogs` requires the same OG corroborated on
both daughters. Its partners may differ. For
`min_corroborated_ogs_after_chromosome`, drop any one (species, chromosome)
from the fixed corroborations and take the smallest remaining distinct
count. Every local edge touching that chromosome has both endpoints in its
stratum. A corroborated OG therefore loses its local support if either
chromosome is dropped, once for a same-chromosome pair. Support in any
other species survives. This deletion never refits trees or the reference.

## Interpretation

Well-preserved regions can retain more duplicate genes, better annotations
and more detectable blocks. Assembly gaps, annotation errors, biased family
membership and missing leaves can affect eligibility and placement together.
Local duplications and segmental events can also cluster qualifying pairs.
Conditioning on chromosome pair and prevalence leaves these biases in play.
Even uniform labels can give extensive corroboration when most pairs place.
Overlapping blocks share genes and edges can share a vertex. Related species
and nested branches reuse genes, history and family trees. Distinct OGs,
the two-copy subset and the deletion summary describe concentration under
those dependencies. None establishes an independent replication or a WGD.
