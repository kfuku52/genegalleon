# Directional enrichment of self-synteny pairs

This **exploratory, offline** diagnostic asks whether pairs linked by physical
self-synteny show a particular unrooted gene-tree pattern more often than
comparable unlinked pairs. It asks separately from each side of a species-tree
branch. The two daughters can supply evidence through **entirely different
orthogroups** (OGs). Even a single surviving opposite-daughter gene can
provide timing information.

The result describes a conditional association in the supplied data. It gives
neither a whole-genome duplication (WGD) call nor a probability of WGD. The
diagnostic runs only when invoked and changes no workflow defaults.

## Run

Use Python 3.12 with NumPy and SciPy. From the repository root, substitute
local input paths and an unused directory for each output.

~~~sh
python workflow/support/wgd_directional_enrichment.py \
  --panel panel --anchors self --gene-trees trees.zip --out directional
~~~

To specify a selection seed and a larger, prespecified testing family, for
example for a panel with at most 40 internal nonroot branches, run

~~~sh
python workflow/support/wgd_directional_enrichment.py \
  --panel panel --anchors self --gene-trees trees.zip \
  --seed 17 --tests 40 --out directional-40
~~~

The seed defaults to 17. The default and minimum for `--tests` are the
number of supplied internal nonroot branches, including unresolved and
untestable ones, with a minimum of one for a tips-only panel. An optional
full-set root row contributes nothing. Choose the testing family and seed
before looking at results.

### Files and validation

The [shared-quartet input conventions](wgd-shared-quartets.md#run) apply.
Use the original UTF-8 files with literal, case-sensitive identifiers.

* `panel/MCL_Orthogroups.tsv` begins with `Orthogroup` and the species
  columns. Supply full comma-separated gene lists, with one owner per gene.
* `panel/hierarchy_branches.tsv` needs `branch_id` and `descendant_taxa`.
  Include one tip per species and unique nested or disjoint clades. Other
  columns such as previous assessments have no effect.
* `panel/bed/SPECIES.bed` is headerless with chromosome, start, exclusive
  end and gene ID in the first four tab-separated columns.
* `self/SPECIES.anchors` contains uncompressed blocks starting with `###`
  and whitespace-separated gene, gene and score fields. Scores do not
  select links. Both input directories must exist. A missing BED, missing
  anchors or an exactly zero-byte anchor file precludes both cases and
  controls from that species. Such species can still supply tree tips.
  Nonzero anchor files must contain links, and at least one file must be
  nonempty. Whitespace, comments, block headers or a BOM alone are errors.
* `trees.zip` contains `OGID_root.nwk` files, optionally nested. The
  diagnostic checks the ZIP inventory and parses each supplied tree once,
  including families without candidates. Unknown or repeated tree IDs,
  empty trees, unsafe paths, malformed Newick, repeated tips and mismatched
  gene ownership are errors. Individual OGs or tips may be absent. No
  members are extracted.

The diagnostic keeps one species' BED at a time and processes trees by OG.
Cases that could compete within the same component wait in a temporary
file until all eligible candidates are known. Allow space beside the output
for the reports and these rows. Invalid input leaves no new report. Existing
outputs, including symlinks, are refused.

## What counts as an opportunity

For each species, require **exactly two** genes in the full OG membership,
both in the BED on different chromosomes and both observed in the tree.
Two observed genes from a larger membership do not qualify.

Check every link of a raw block. Each arm must occupy one chromosome,
and same-chromosome arms must have disjoint half-open spans. Every anchor
gene needs a locus when a BED is present. A **case** has a direct link
between its two genes in at least one valid block, in either order.
Repeated links give one case. A **control** has no direct link in any
block. A pair linked only on rejected arms is excluded.

Within a species, join all genes of each valid block. Merge blocks sharing
any gene on either arm, transitively. This includes links between OGs and
loci outside membership. The least gene ID in the component names it.
Sharing a component without a direct link does not turn a control into a
case.

For each nonroot branch with descendant set F, require two immediate
daughters and a resolved immediate sister S. O consists of the species
outside the parent of F. The daughter containing the lexicographically
first species is displayed on the left. For a pair in either daughter,
require at least one observed gene in each of the opposite daughter, S
and O in that OG. A parent at the root leaves no O. Sequence evidence
alone suffices for all three groups.

## Timing on the full unrooted tree

Orient the tree from an observed tip r in O. Prefer the species sharing
the fewest ancestor rows with F, breaking ties by species ID and then
gene ID in lexicographic order. This keeps the same reference across
nested opportunities without using the gene-tree topology. For the two genes
x and y, C is the smallest clade containing both in this orientation.
X and Y are the immediate child clades toward x and y. Keep **every**
real tip, including additional focal paralogs inside or outside C. Ignore
the serialization root, branch lengths, support labels and child order.

With one bit per edge, XOR each stored path with the path of r. Write
the reoriented paths as `p[g]` and the common path as `t = p[x] & p[y]`.
A gene g is in C exactly when `(p[g] & t) == t`. It must reach the end of
the common path. Every other tip shares at least the first edge from r,
including sister genes. For X, require any shared edge with
`p[x] & ~p[y]`, and exchange x and y for Y.

A **hit** requires all three conditions.

1. C is exactly the union of X and Y at the level of individual tips.
   A third arm at this fork scores zero, even if its species is already
   represented. Polytomies elsewhere need no resolution.
2. No gene from S or O occurs in C.
3. At least one opposite-daughter gene occurs in C. One arm is sufficient.

A **strict hit** also requires opposite-daughter genes on both arms. They
may come from different species. For example, with A and B as daughters,
the unrooted tree `((A1,B1),A2,(S1,O1));` gives a hit for A and a strict
score of zero. Replacing A2 by `(A2,B2)` gives a strict hit.

A pair may enter multiple branch comparisons as an opportunity. It can
hit at most one. Once a fork excludes all genes outside F, any more
distant outgroup still views it from the same side, and the fork lacks
the opposite daughter of every larger ancestral branch. A second hit
for the same species and OG stops the run.

## Conditional comparison

In each species and branch, keep one eligible case per connected component
and **all eligible controls**. Choose the minimum SHA-256 digest of the
UTF-8 decimal seed, species ID and OG ID separated by single NUL bytes.
Break ties by OG ID. Neither hit labels nor daughter direction enter the
rank. Eligibility can differ by branch.

Stratify within a species and branch by two exact counts over the whole
observed tree, including genes outside C.

* Count opposite-daughter species represented by at least one gene.
* Count how many of those species have two or more observed genes.

The null assumes hit labels are exchangeable within each stratum given
eligibility, retained pairs and margins, with independent permutations
across strata. With n pairs, a cases and h total hits in a stratum, the
number of hits among cases has a hypergeometric law with parameters
`(n, h, a)` and expectation `a*h/n`. Sum the expectations. Convolve the
laws with `wgd_block_hierarchy.exact_tail` and take the probability of at
least the observed total case hits. The calculation uses floating point,
so extremely small tails can underflow to zero.

A species is available exactly when at least one stratum contains both
cases and controls. Keep pure strata in the margins and totals. They
contribute a fixed number of case hits. An available species with constant
outcomes has p = 1 and still counts in the correction.

Within each daughter, multiply the smallest species p by the number of
available species in that daughter, capped at one. The branch p is the
**larger** of the two daughter values. If either side is unavailable,
the branch p and both corrected values are `NA`. For a tested branch,
`panel_p` multiplies p by the panel count and `adjusted_p` multiplies the
same p by `--tests`, each capped at one. Only `adjusted_p <= 0.05` gives
`supported=1`. Missing results always have `supported=0`.

The unprefixed fields are primary. Three separate sensitivity comparisons
each change one rule. No result is chosen or combined across comparisons.

| Prefix | Change from primary |
| --- | --- |
| `all_` | Retain every eligible case, even in repeated blocks. |
| `chrom_` | Add the exact unordered chromosome pair to the stratum key. |
| `strict_` | Score strict hits using the same retained pairs and strata. |

### Audit the four UTF-8 TSVs

Fields are literal, separated by tabs. Lists of IDs are comma-separated.
An empty field denotes an empty list or inapplicable identifier. A missing
p-value is `NA`. All comparisons use the same physical and tree evidence.

* **`branches.tsv`** includes every nonroot branch, with IDs, descendant,
  left, right, sister and outside taxa, `panel_tests`, `tests` and `seed`.
  The panel-wide lists `missing_beds`, `missing_anchors` and `empty_anchors`
  distinguish absence from zero bytes. Each comparison gives a status,
  available-species counts, both daughter p-values, p, both corrected
  values, support and totals across species. A family represented in two
  species can contribute twice to these totals.
* **`species.tsv`** contains each descendant species of branches with two
  daughters, including unavailable species. For each comparison inspect
  `status`, `available`, `p`, `cases`, `case_hits`, `controls`, `control_hits`,
  `expected` (case hits), `strata` and `mixed_strata`. Primary `cases`
  counts represented components. The primary and sensitivity totals
  include pure strata even if no test is available.
* **`strata.tsv`** gives every nonempty margin by branch, species and
  `comparison` (`primary`, `all`, `chrom`, `strict`). The keys are
  `opposite_species` and `opposite_multi`, plus sorted `chrom1`, `chrom2`
  only for `chrom`. Check `n`, `hits`, case and control counts and hits,
  `expected` and `mixed` (both physical classes present).
* **`pairs.tsv`** has one row per eligible `branch_id`, `species`, `og_id`.
  It includes the daughter, genes in lexicographic order, corresponding
  chromosomes, component, reference tip, both stratum counts, fork and
  clade flags, `hit` and `strict_hit`. X corresponds to gene 1 and Y to
  gene 2. A control has an empty component and `anchored=chosen=0`.
  Use all rows for `all`. For the other comparisons keep rows where
  `anchored=0` or `chosen=1`. Cases with potential competition appear
  after the other rows. Within both parts the order is OG, branch,
  daughter and species.

For each species or branch, `two_copy_ogs` counts species–OG pairs with
exactly two full members. It partitions into `no_physical_input` (missing
BED or missing or empty anchors), `missing_locus`, `same_chrom`,
`rejected_only` (direct links only on rejected arms), `physical_cases`
and `physical_controls`. The last two counts together partition into
`missing_tree`, `missing_copy` and `observed_pairs`. The separate
`invalid_arms` count measures blocks. For branches with two daughters,
`missing_opposite`, `missing_sister` and `missing_outgroup` count gaps among
observed pairs. These gaps can overlap. Inspect the counts alongside status.

Structural statuses include `tip`, `unresolved_daughters`, `unresolved_parent`
and `no_outgroup`. An eligible comparison can still lack cases, controls
or a mixed stratum. Branch statuses `missing_left`, `missing_right` and
`no_comparison` distinguish one unavailable daughter from two when rows
exist. Only `tested` has a branch p-value.

## Interpretation and limitations

Physical nonlinkage is an observation under the supplied annotation.
Incomplete annotations, missing assemblies, broken blocks and errors in
membership can affect eligibility and which pairs look unlinked. Gene
loss, local duplication and tree error can produce or remove the timing
pattern. The two stratum counts cannot correct for every difference in
detectability. Taking one case per component limits repetition within
overlapping blocks. Correlation across genes in different components,
correlated controls and common errors in trees or annotations can still
violate exchangeability or independence across strata. Shared errors can
affect both daughters. The multiplicity corrections cannot repair invalid
species-level nulls. Treat sensitivity results as diagnostics and do not
search seeds or variants for a small p-value.

## Generated benchmark

~~~sh
python workflow/tests/benchmark_wgd_directional_enrichment.py \
  --seed 17 --replicates 10 --tests 20 --out directional-check
~~~

Each scenario and one-based replicate gets a seeded random stream. The
benchmark writes a fresh membership table, hierarchy, BEDs, raw anchors
and tree ZIP in temporary storage. It runs the same diagnostic on those
files and reads branch F from `branches.tsv`. No biological data are used.
The panel is `(((A,B),S),O)`, with F spanning A and B. Its two internal
nonroot branches require `--tests` of at least two.

Each side starts with 24 linked and 24 unlinked pairs. Usually A and B
have separate sets of OGs. Each target has two copies and the opposite
species has three, so it can witness the fork without becoming a second
target. A focal placement splits the target copies across two arms with
opposite tips distributed between them. A private duplication groups the
target genes together. The generator shuffles assignments, copy order
and Newick children. Strong enrichment assigns 21–23 case hits and 1–3
control hits per affected side.

| Scenario | Construction and purpose |
| --- | --- |
| `different_families` | Strong enrichment in both daughters through disjoint families. |
| `singleton_opposite` | Same design with one opposite gene per family. Strict hits are impossible. |
| `replicated_both` | Both species retain two copies in the same 48 families with matching link status and placements. |
| `independent` | Independent fair draws of the hit label for cases and controls. |
| `one_side` | Strong enrichment only in A. B has 12 hits in each class. |
| `within_components` | A shared error moves a random group of 16–20 linked private duplications per side to focal forks. Affected cases share one block and unaffected cases share another. Counting every case repeats the error. |
| `across_components` | Identical random stream and errors, but each linked pair has its own block. Component selection cannot remove this correlation. |
| `systematic_error` | Every linked private duplication is spuriously placed on F. All comparisons can be misled. |
| `chromosome_error` | A particular chromosome pair induces spurious hits for all 22 cases and 2 controls on it. The other pair has 2 cases and 22 controls with no hits. Conditioning on chromosome pair removes the contrast. |
| `older` | Both arms of each linked family also retain a sister gene. The fork predates F. |
| `missing_controls` | Strong underlying enrichment, but one B tip is missing from every B control tree. The right side is unavailable. |
| `inaccessible_controls` | Opposite species have three tips for cases and one for controls. No stratum contains both classes. |

`replicates.tsv` gives one row per focal branch replicate, including
`seed`, `scenario`, `replicate`, `tests`, `truth` and the diagnostic
measurements for all four comparisons. Truth records which daughters
were assigned enrichment before observation errors (`both`, `left_only`
or `neither`). `true_case_hits` and `true_control_hits` count directional
pairs before errors or missing copies. Family counts describe shared
targets, older placements and erroneous placements. `summary.tsv` gives
tested and supported replicate counts by scenario and comparison, with
`support_rate` among tested replicates only (`NA` if none). These small
constructed controls illustrate behavior and failure modes. They do not
estimate error rates for biological panels.
