# Branch timing from replicated self-synteny

This standalone Python 3.12 diagnostic describes gene-tree patterns in
orthogroups (OGs) with a physically anchored pair in each of two species.
It asks whether the sampled copies are compatible with a duplication on a
focal species-tree branch or show retention across an older split. A count
is **not a WGD call**. The diagnostic supplies no decision threshold, test
of significance or change to the WGD workflow or its conclusions.

## Run

From the repository root, substitute the input paths and a new output directory.
The scorer and its two sibling modules use only the standard library.

~~~sh
python workflow/support/wgd_shared_quartets.py --panel panel --anchors self --gene-trees trees.zip --out quartets
~~~

Supply UTF-8 text, optionally with a leading BOM. Identifiers are exact,
case-sensitive strings. Use printable, nonempty IDs without whitespace,
commas, double quotes, slashes or backslashes. Single and double dots are
reserved. Input tables have unique, nonempty headers and fixed row widths.

* `panel/MCL_Orthogroups.tsv` starts with `Orthogroup` and one column per
  species. Each cell is empty or a comma-separated gene list. Each OG has
  one nonempty membership row and every gene ID has exactly one owner
  across the panel. Copy numbers come from this table, including genes
  missing from a BED or tree.
* `panel/hierarchy_branches.tsv` needs `branch_id` and comma-separated
  `descendant_taxa`. Include one tip per membership species. Clades must
  be unique and nested or disjoint. A row covering all species is optional.
  IDs are opaque. Other fields, including prior assessments, are ignored.
* `panel/bed/SPECIES.bed` is headerless, with tab-separated chromosome,
  nonnegative start, larger exclusive end and gene ID. Extra columns are
  ignored. Each supplied BED must contain at least one locus. Each gene
  occurs at most once in its BED.
* `self/SPECIES.anchors` contains raw self blocks beginning with `###` and
  whitespace-separated gene, gene and score fields. Blank lines and other
  comments are ignored. The score does not select links. Use uncompressed
  files. Both directories must exist. Individual BEDs and anchor files may
  be absent. At least one anchor file must contain a link. An individual
  file of exactly zero bytes supplies no links. Every nonzero file must
  contain a valid link, so whitespace, comments, a BOM or block headers
  alone are errors.
* `trees.zip` contains one Newick per `OGID_root.nwk`, optionally under
  subdirectories. The basename determines the OG. Absolute paths, parent
  traversal, backslashes, duplicate tree IDs anywhere in the ZIP, unknown
  OGs, zero-byte trees and an empty tree inventory are errors. Other file
  types are ignored.
  Members are read in memory without extraction. Each requested tree must
  have a terminating semicolon and unique tips belonging to that OG. This
  includes tips that will be pruned. Missing tips and missing individual
  trees are recorded. Root flags, internal labels, comments, finite lengths
  and child order supply no evidence. Quote special Newick labels with
  single quotes and double an embedded single quote. Polytomies remain intact.

The scorer validates all inventory IDs, parses at most one tree per requested
OG and streams the tables through temporary files. Invalid input leaves no
new report directory. An existing output path is refused.

## Candidate quartets

For a branch with descendant set `F`, take its maximal proper supplied
subclades. Exactly two must partition `F` to define daughters A and B.
The daughter containing the lexicographically first species is displayed
first. The immediate parent `P` is the smallest strict superset of `F`,
using the full panel as the implied root. Its maximal proper subclades
must be exactly `F` and its sister `S = P − F` to interpret timing. The
external outgroup `O` contains every species outside `P`. When `P` is the
root, `O` is empty.

Each arm of a block must lie on one chromosome. Use the half-open span
from the smallest start to the largest end on that arm. Arms on the same
chromosome must be disjoint. The check includes all links in the block.
Every linked gene needs a placement if that BED is present, and every
known gene must belong to the file's species. Genes outside membership
can affect arm validity but cannot supply a candidate.

Keep only directly linked genes in the same OG on valid arms. Repetition
of the same physical pair, even reversed in another block, counts once.
Multiple distinct valid pairs exclude that species and OG. Species without
a BED or self anchors cannot supply a focal pair. A species with a zero-byte
anchor file contributes no focal candidates, even to the `untested` count.
No neighbor, singleton, reference choice or prior branch selection enters
the calculation.

For each OG, take the Cartesian product of eligible species in A and B.
One row uses two genes from species `a` and two from `b`. Additional paralogs
are allowed. For example, two eligible species on each side give four
quartets and one family observation. Sister and outgroup taxa need only
sequence in the tree. A sister with a zero-byte anchor file can still
provide an inherited witness with `witness_anchored=0`.

## Root-free edge evidence

An edge defines an unordered split of the observed tips. To project it,
intersect each side with the retained gene set. Ignore empty sides. The
implementation assigns one bit per edge to each root-to-tip path. XOR of
two paths gives exactly the edges separating those genes. Changing the
serialization root can complement sides or repeat the same split without
changing these separation tests.

First retain only the four anchored genes `Q = {a1, a2, b1, b2}`.
A displayed `a1,a2 | b1,b2` edge gives `same_species`, compatible with
species-specific duplication. Either pairing with one gene of each species
on both sides gives `cross`. Without a 2-by-2 edge the quartet is `unresolved`.
No arbitrary resolution is added.

For a cross, retain `Q` plus **all observed genes** in S and O. Prune
every other focal gene. Let X be the cross pair containing a1, Y its
complement in Q, and E all retained external genes.

* **Inherited** requires a single edge separating X from Y that also
  separates two genes of the **same** species in S. Different sister
  species on opposite sides are insufficient. O can be absent. A direct
  sister anchor strengthens the description only if its two actual genes
  straddle a qualifying edge.
* **Focal-compatible** (`focal`) requires observed genes from both S and O,
  plus all three displayed splits `X | Y+E`, `Y | X+E` and `Q | E`. Thus the
  external genes attach together between the two pairs. An attachment on
  a pendant arm fails even if the four-gene topology is cross. A middle
  polytomy displaying both pairs can still lack the whole-quartet split.

The two patterns are mutually exclusive. A split putting all of Q opposite
all of E is incompatible with an edge dividing both Q and a sister species.
A cross with an unresolved parent receives `unresolved_parent`. Otherwise,
after looking for inheritance, unplaced crosses have state `missing_sister`
if S has no observed genes, `no_outgroup` if O is then absent, or `ambiguous`
if the edge conditions fail. The sampled-species fields show simultaneous
absence. Membership alone never supplies a tree witness.

## Reading the TSVs

Empty fields denote unavailable evidence or empty lists. Lists of IDs use
commas. The two detailed tables are grouped by OG, then branch.

* `pairs.tsv` has one row per candidate, keyed by `branch_id`, `og_id`,
  `species_a` and `species_b`. It records membership copy counts, gene IDs
  in physical order, chromosomes, observed `sister_species` and
  `outside_species`, `topology` and `state`. Missing trees and missing
  anchored tips are `untested` with states `missing_tree` and `missing_copy`.
  `missing_genes` lists missing copies in a present tree. For crosses,
  `b_with_a1` identifies X. The three split flags follow the order above.
  If E is empty the first two flags describe the same quartet edge,
  and the third is zero. The flags are blank for an unresolved parent.
  `witness_gene1` and `witness_gene2` are actual genes of `witness_species`
  on the a1 and a2 sides of one edge. One deterministic witness is shown,
  preferring a direct pair (`witness_anchored=1`) if any qualifies.
* `families.tsv` groups the candidate rows by branch and OG, including
  untested groups. Each gets one `category` based on whether each timing
  occurs at least once. `focal_only` and `inherited_only` have exactly one
  timing, `mixed` has both, `neither` has neither. The suffix `only` allows
  other, untimed states. `unanimous` gives the timing only if every candidate
  agrees, including the requirement that none went untested.
* `branches.tsv` includes every non-root branch, including `tip`,
  `unresolved_daughters`, `unresolved_parent` and `binary` rows with zero
  candidates. `parent_id` is blank for an implicit root. `missing_beds` and
  `missing_anchors` list species with absent files across the panel. The
  final column, `empty_anchors`, separately lists species with zero-byte
  anchor files in sorted order. The scorer does not infer why a file is
  empty. `invalid_arms` counts rejected blocks and `ambiguous_pairs` counts
  excluded species–OG combinations within F.
  `possible_pairs` is the product of daughter sizes. `species_a` and
  `species_b` list represented species, `n_species` counts their union and
  `species_pairs` counts distinct represented pairs. The timing-specific
  coverage columns count each pair once and list the contributing species.

The following identities separate candidate, topology and timing counts.

~~~text
quartets = tested + untested
untested = missing_tree + missing_copy
tested = same_species + unresolved + cross
cross = focal + inherited + unplaced_cross
unplaced_cross = unresolved_parent + missing_sister + no_outgroup + ambiguous
families = focal_only_ogs + inherited_only_ogs + mixed_ogs + neither_ogs
~~~

`inherited_anchored` is a subset of `inherited`. Presence counts such as
`same_species_ogs`, `ambiguous_ogs` and `untested_ogs` can overlap. The
`*_only_with_*_ogs` columns expose these conflicts within each single-timing
category. Compare with `unanimous_focal_ogs` and `unanimous_inherited_ogs`.
`exact_2x2` marks exactly two membership copies in each sampled species.
`exact_` summaries recompute counts and categories on just those rows.
An all-copy mixed family can have a single timing in this subset. An
empty subset has no category.

### Concentration

For each original single-timing category with N OGs, assign each supporting
quartet q the set K(q) of its A/B `(species, chromosome)` keys. Dropping a
key drops every incident quartet. A family g loses its vote only for keys in
the intersection I(g) of K(q) across all its supporting quartets. The minimum
surviving unique count is

~~~text
N − max over keys k of the number of g with k in I(g)
~~~

The maximum is zero for an empty set. Read this in
`min_focal_only_ogs_after_chromosome` and `min_inherited_only_ogs_after_chromosome`.
The `after_species` fields repeat the calculation with species keys. All
links of a species in one OG use its one fixed pair. Chromosome names are
species-local. A family supported by disjoint pairs can survive every
single deletion. Mixed families never become new single-timing votes.
These are descriptive sensitivity checks.

## Synthetic benchmark

~~~sh
python workflow/tests/benchmark_wgd_shared_quartets.py --seed 17 --replicates 3 --out synthetic
python -m unittest workflow.tests.test_wgd_shared_quartets
~~~

Each replicate writes temporary membership, clades, BEDs, blocks and a ZIP
for 24 OGs. It runs the file scorer, reads the focal branch `AC | BD` and
joins observed family categories to the generated histories. S is its
sister and O is outside their parent. The seed, scenario and one-based
replicate determine the stream. Copy phase, child order, placements and
availability of direct sister links vary. The paired chromosome layouts
share random draws.

| Scenario | Generated history and diagnostic expectation |
| --- | --- |
| `recent_shared` | Duplication after the sister split. All 96 quartets are focal-compatible. |
| `ancient_shared` | Duplication before the sister split, with dual retention in S. All 96 are inherited. |
| `sister_loss` | One ancient copy remains in S. The cross persists but timing is ambiguous. |
| `loss` | Equal recent and ancient histories, with independent 40% reduction to one copy in each duplicated focal or sister species. Some OGs lose all candidates. |
| `no_multiplication` | Single copies and a background cross-OG link. No candidates. |
| `independent` | Separate duplications in each focal species. The quartets group by species. |
| `topology_errors` | Recent histories with a random choice of intact, star, pendant outgroup or species-grouped topology. |
| `misplacement` | Recent histories with a separate sister duplication, and ancient histories. Swapping the inferred placement of sister copies can reverse timing in either direction. |
| `mixed_ages` | Eight recent, eight ancient and eight serial histories. In the serial OGs A and B retain a younger pair while C and D retain the older pair. |
| `dispersed` and `concentrated` | C has one copy. Move all A pairs to a single physical chromosome in the second layout. Both chromosome minima fall to zero. |
| `missing_outgroups` | Remove O for recent or ancient OGs, or S for ancient OGs. Only ancient OGs retaining S still have a timing witness. |

`replicates.tsv` records branch counts alongside `truth_*_ogs` before
ascertainment, `no_candidate_ogs`, `perturbed_ogs` and observed outcomes
by history, including both wrong directions. `summary.tsv` sums each
numeric measure across replicates per scenario, including the **sum of
per-replicate minima**. Divide by `replicates` for means. These examples
exercise the rules under controlled perturbations. Their frequencies are
not estimates of biological error rates.

## Limits

Requiring direct links and preferential double retention in both daughters
ascertains a nonrandom subset of families. Loss, assembly quality, annotation,
paralog assignment, collinearity and tree coverage affect the denominator.
No observed sister witness does not establish a younger origin. Root
invariance offers no immunity to topology error, gene conversion or an
incorrect species hierarchy. Serial events and differential loss can mix
ages within a family. Linked families, shared chromosomes and reused species
create correlated observations even after collapsing to one vote per OG.
Segmental duplication can also yield these patterns. Neither large counts
nor stable deletion minima identify the mechanism, date or number of events.
