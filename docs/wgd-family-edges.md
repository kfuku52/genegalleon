# Self-syntenic pairs on full family trees

This offline Python 3.12 diagnostic asks where a physical self-syntenic pair
spans **two displayed arms of a gene family**, each containing genes from
both daughters of a species branch. A single anchored species can supply the
pair. Every observed gene in the orthogroup (OG) constrains the placement.
There is no choice of a species pair, tree pruning, rooting assumption,
coverage threshold, score or WGD call.

Run from the project root with the standard library and a new output path.

```sh
python workflow/support/wgd_family_edges.py --panel panel --anchors self --gene-trees trees.zip --out edges
```

The command writes four UTF-8 TSVs. It reads the inputs in place, stages
results privately using `new_output` and refuses an existing destination.
Input validation errors leave no new report directory. This is a separate
diagnostic and changes no workflow settings or input files.

## Panel and physical candidates

The input formats and validation come from the
[shared quartet readers](wgd-shared-quartets.md#run).

* `panel/MCL_Orthogroups.tsv` starts with `Orthogroup`, then one column per
  species. Cells contain comma-separated gene IDs or are empty. Each gene
  must have one unique OG and species owner in the entire panel.
* `panel/hierarchy_branches.tsv` supplies `branch_id` and comma-separated
  `descendant_taxa`. Provide a tip per species and unique nested or disjoint
  clades. The all-species root is optional and never tested or reported as
  a branch. Extra columns carry no evidence.
* `panel/bed/SPECIES.bed` is headerless with chromosome, zero-based start,
  exclusive end and gene ID separated by tabs. Additional columns are
  ignored. A supplied BED must be nonempty and loci unique by gene.
* `self/SPECIES.anchors` has `###` before each block and three whitespace-
  separated fields per link (two genes and a score). Scores have no role in
  selection. Supply uncompressed files and at least one nonempty anchor file.
  Exactly zero bytes means no links. Whitespace, comments or headers alone
  in a nonzero file are invalid. The BED and anchor directories must exist.
* `trees.zip` contains `OGID_root.nwk` entries, optionally in subdirectories.
  The shared index checks the whole inventory, including unsafe paths,
  duplicate or unknown OGs, empty entries and an empty tree inventory. Members
  are read without extraction. Each requested tree must contain one terminated
  Newick with unique leaves from its own OG. Use single quotes around special
  labels and double any embedded single quote. Internal labels, finite branch
  lengths, comments and root flags supply no evidence.

Text inputs may have a UTF-8 BOM. IDs are opaque, printable, case-sensitive
strings. They must be nonempty and exclude whitespace, commas, double quotes,
slashes and backslashes. `.` and `..` are reserved. A species name is taken
from the membership column, never inferred from a gene ID.

For a species with a BED, every linked gene must have a locus. Check whole
blocks, including links outside the membership. Each arm must stay on one
chromosome, and the two half-open arm spans must be disjoint if they share a
chromosome. Only direct same-OG links in passing blocks supply candidates.
Normalize the two loci by chromosome, start and end. Repeated copies of the
same physical pair, including reversals in other valid blocks, count once.
Keep **each distinct valid pair** even if several occur in one OG and species
or share a gene. The quartet reader's final one-pair-per-species selection
would discard such links, so this diagnostic uses its block and locus checks
before that selection. Large families can offer many chances for a link to
span a split. The sensitivity flags show which splits also have support from
species meeting the shared quartet one-pair rule. All placements are retained.

Missing BEDs, missing anchors and zero-byte anchors supply no physical
candidates in that species. Supplied blocks still undergo syntax and species
checks. Every tree leaf from such a species remains available for sequence
evidence, including evidence against a placement. Missing genes never acquire
substitutes.

## The displayed splits

For each binary nonroot species branch F containing the anchored species, let
A and B be its two immediate daughters. A contains the first species in
lexicographic order. The smallest enclosing clade P must have exactly two
immediate children F and S. O contains **all** species outside P. At least
one observed S gene and one observed O gene are required. A branch immediately
below the root has no possible O. All binary F with candidates get rows even
when these conditions fail.

1. Use the first observed O species and its first gene in lexical order as a
   viewing tip r. At the node where the paths from r to x and y diverge, let
   C be the tip set beyond the incoming edge. Let X and Y be the sets beyond
   the outgoing edges toward x and y.
2. Require three displayed bipartitions of the **original tips**. Each of
   X, Y and C must form one side of an edge against its entire complement.
   Require disjoint X and Y with union C. A third child at the separating node
   fails, even if X and Y individually look persuasive. Multifurcations
   within an arm or elsewhere need no resolution.
3. Every gene in C must belong to F. Each arm must include at least one gene
   from A and one from B. Other focal genes may occur anywhere outside C.
   Record all qualifying splits spanned by direct pairs. A split with no
   physical witness contributes nothing.

For example, suppose A contains species a and B contains b and d. With
external genes together outside C, arms `{a1,b1}` and `{a2,d1}` qualify for
the link a1–a2. The B contribution is complementary. Replacing d1 by b2
gives the same species b on both arms. Only a direct b1–b2 link (or another
spanning pair from B) would also establish two-sided physical support.
Adding an extra focal gene as a third child beside these arms breaks the
two-arm split. Attaching it outside C preserves the placement and clears
the all-focal flag.

### Why orientation works

`FamilyTree` stores one bit per edge in each serialization-root path.
XOR with the path of r gives the unique unrooted path from r to each gene.
The bitwise intersection of the paths to x and y is their shared stem.
A gene belongs to C exactly when its path contains **every** stem edge.
Sharing just the first edge at r would also admit unrelated genes. Beyond
the stem, sharing any edge of the x suffix identifies X, since every such
path uses its first edge. The same holds for Y. A tip of C using neither
suffix witnesses an additional child. These operations use edge incidence
alone. The viewing tip supplies no biological root.

For a qualifying split, every external tip is on the same side of C.
Taking any more distant outgroup therefore gives the same separating node.
Every ancestor of F contains F within one daughter, so these arms cannot
cover both daughters there. The containing clades form a chain. If a pair
nevertheless qualifies at multiple branches, all its provisional placements
are withheld as `ambiguous`.

The scorer parses at most one tree per candidate OG, streams reports in OG
order, and keeps one family's comparisons at a time. Within a branch it
inspects the tips once per distinct separating node, reusing the result for
other pairs with the same stem. It canonicalizes events by the two sorted
gene sets, independent of edge numbering, child order, viewing direction,
or repeated edges in a degree-two serialization. Multiple nested or disjoint
splits in one family remain distinct.

## Reading the reports

Read literal tabs and newlines, with no CSV unquoting. Empty fields denote
unavailable values or empty lists. Simple lists use commas in lexical order.
Only the designated JSON fields need JSON parsing. Counts are integers,
flags are 0 or 1. Branches are sorted by ID. The other files use OG, then
branch order. `event_id` is a one-based ordinal within `(og_id, branch_id)`
assigned by the canonical arm sets. Use all three keys for joins.

The three detailed reports include the sampled `sister_species` and
`outside_species`, total observed `n_sister_genes` and `n_outside_genes`,
and the first observed `sister_gene` and `outside_gene` as witnesses. The
last is r when a split can be examined. Families and events also give
`membership_genes`, `observed_genes`, their difference `missing_gene_count`
and `observed_focal_genes`. These totals refer to the entire OG except for
the last column, which counts all observed genes from F.

### pairs.tsv

One row per candidate physical pair per containing binary branch includes
`species`, `daughter`, `copies` in membership, physical `x`, `y`, `chrom_x`,
`chrom_y` and `missing_genes` among those two. A `placed` row gives the
event ID and `x_arm` (1 or 2). The other gene is on the other arm.

`candidate_pairs` counts distinct valid physical pairs for this species in
this OG **before any tree checks**. Every row for that supplier carries the
same count. Pairs with missing copies, other abstentions and placements on
other splits or branches all count. Repeated and reversed links count once.

For abstentions, the first applicable state below gives the reason.

| State | Meaning |
| --- | --- |
| `missing_tree` | No indexed tree for this OG |
| `missing_copy` | At least one linked tip absent from the supplied tree |
| `unresolved_parent` | P has no unique sister for F |
| `missing_sister` | No observed S gene, possibly also no O |
| `no_outgroup` | No observed O gene |
| `unresolved_split` | C includes a third child at the separating node |
| `external_gene` | At least one observed gene of C is outside F |
| `insufficient_daughters` | At least one arm lacks a daughter of F |
| `ambiguous` | The cross-branch uniqueness check failed |

### events.tsv

One row per supported two-arm split combines all its physical witnesses.
`arm1` and `arm2` are compact JSON objects mapping each species to its
sorted gene IDs. Their union gives C. `arm1_genes` and `arm2_genes` count
genes, and `arm1_species_a` through `arm2_species_b` count distinct species
by arm and daughter. `extra_focal_genes` counts observed F tips outside C.
`shared_a`, `shared_b` and their `n_shared_*` counts give the species
represented on both arms in each daughter.

`spanning_pairs` is a JSON array of
`[species, arm1 gene, arm2 gene, arm1 chromosome, arm2 chromosome]` entries.
These can reverse the physical order in `pairs.tsv`. `pairs`, `pairs_a`,
`pairs_b` and `n_anchor_species` distinguish links from distinct species.

| Event flag | Required evidence on this one split |
| --- | --- |
| `all_focal` | C covers every observed F tip |
| `both_anchors` | A direct spanning link in each daughter |
| `one_side` | Direct spanning links in only one daughter |
| `single_pair` | Exactly one spanning link |
| `both_species` | At least one species per daughter with a gene on each arm |
| `complementary` | One daughter covers both arms with disjoint species sets |
| `complementary_singletons` | Additionally, every contributing species of that daughter has just one observed gene in the tree |
| `complete` | Every gene in full OG membership occurs in the tree |
| `incomplete` | At least one membership gene is missing |
| `unique` | A spanning pair from a species with `candidate_pairs = 1` |
| `unique_both` | At least one such supplier in each daughter |
| `exact` | A spanning pair from a species with exactly two genes in OG membership (`copies = 2`) |
| `exact_both` | At least one such two-gene supplier in each daughter |

Several species per daughter may qualify. Conversely, a `single_pair` event
can lack `unique` if the supplier has another valid pair with a missing copy.
With only two membership genes there is just one possible pair, so `exact`
implies `unique` and `exact_both` implies `unique_both`. A third membership
gene rules out `exact` for that supplier even if it is missing from the tree.

`both_all_focal` requires `both_anchors` and `all_focal` on the **same split**.
Likewise `unique_all_focal`, `unique_both_all_focal`, `exact_all_focal`,
`exact_both_all_focal` and `both_species_all_focal` each require the named
support and coverage of every observed focal gene on that split.

### families.tsv and branches.tsv

Each OG with candidates has one family row per tested branch, even when
`placed=0`. The family and branch tables count `pairs`, `placed_pairs`,
each abstention state, distinct `events` and `<flag>_events`. Each pair
has exactly one state per branch.

The branch table includes every nonroot ID, even tips, unresolved daughters
and branches with no candidates. It gives status, clade and parent (blank
for an implicit root), daughters, S, O, panel-wide `missing_beds`,
`missing_anchors` and `empty_anchors`, and `invalid_arms` counting rejected
blocks in F. `families` counts candidate OGs and partitions into
`complete_families` and `incomplete_families`, or `placed_ogs` and
`unplaced_ogs`. `multiple_ogs` counts OGs with several distinct events here.

Each `<flag>_ogs` counts distinct OGs with **at least one event** carrying
that flag. Two separately anchored splits on different daughters cannot
combine into `both_anchors_ogs`. Two partial events covering F together
cannot establish `all_focal_ogs`. If `unique_both` occurs only on an inner
split and `all_focal` only on an outer split, the OG contributes to both
individual counts. Its `unique_both_all_focal_events` count is zero.
The flags overlap, so their counts need not sum to the total.
`complete_ogs` and `incomplete_ogs` partition placed OGs. In particular,
an incomplete OG may still have an all-focal event.

For `min_placed_ogs_after_chromosome`, drop all pairs touching one
(species, chromosome) at a time. A placed family disappears only if the
key touches every spanning pair across all its events. Subtract the largest
such loss from `placed_ogs`, using zero loss for an empty set.
`min_placed_ogs_after_species` repeats this with species keys. Links within
one species may have disjoint chromosome sets. The trees and all original
assignments stay fixed. Neither deletion permits rematching.

## Generated benchmark and tests

```sh
python workflow/tests/benchmark_wgd_family_edges.py --seed 17 --replicates 3 --out synthetic
python -m pytest workflow/tests/test_wgd_family_edges.py
```

The benchmark needs only the standard library. Each replicate writes a
temporary panel, raw links, BEDs and compressed Newick archive for 24 OGs,
runs the file scorer, then joins the reports to the planted histories.
The focal split is AC versus BD, with sister S and external T and O.
The parent has sister T and external O, so older placements are testable.
The generator shuffles copy order, child order and chromosome assignments.
The seed, scenario and one-based replicate fix the draws. Matched BED and
chromosome comparisons share the same draws.

| Scenario | History and expected behavior at F |
| --- | --- |
| `full_retained` | A focal duplication with complete retention. Four pairs span one event per OG. |
| `missing_side_bed` | Same families without BEDs for B and D. Both daughters have shared species, only AC has physical evidence. |
| `complementary_singletons` | B and D each retain one copy on opposite arms. The split qualifies without same-species support in BD. |
| `single_other_copy` | Just one gene survives across BD. One arm lacks that daughter. |
| `younger_independent` | Independent duplications in AC and BD place at the daughters. |
| `older_retained` | An older duplication with both S copies places at the parent. |
| `serial` | A second focal duplication within one arm. Two nested events, one anchored from AC and the other from BD. |
| `local_extra_copies` | Extra A genes inside and outside the split. A local pair fails while five pairs support one partial event. |
| `missing_sister`, `no_outgroup`, `missing_both` | Lose S, both T and O, or all three. The focal placement is unavailable. |
| `incomplete_trees` | Membership stays full. Cycle through missing tree, missing A copy, absent S, absent O group, missing D copy and absent BD. |
| `multifurcation` | Collapse the edge isolating both focal arms. |
| `false_topology` | Swap the observed focal and independent histories in equal numbers, inducing both error directions. |
| `outgroup_control`, `outgroup_systematic_loss` | An older duplication has two sister copies plus a separate, more ancient S paralog. Losing both informative S copies leaves the other S witness and a misleading focal pattern. |
| `stochastic_loss` | Mix focal, older and younger histories with random reductions to one copy and a family without candidates. |
| `dispersed`, `concentrated` | Retain only A links, distributing their loci across chromosomes or placing them all on one. |

`replicates.tsv` reports focal branch counts, `scenario`, `seed`, `replicate`
and truth before ascertainment. `truth_focal_ogs`, `truth_younger_ogs` and
`truth_older_ogs` partition `generated_ogs`. `truth_focal_events` counts
planted focal duplications including both serial ones. `perturbed_ogs` counts
deliberately altered topologies. `no_candidate_ogs` counts missing physical
coverage. `observed_both_outgroups_ogs` and `missing_genes` count candidate
families with S and O present and missing membership tips among candidates,
respectively. `daughter_placed_ogs` is the union across both daughter branches
and `parent_placed_ogs` counts placements at the parent.

A positive is any focal placement. Compare it with the presence of a
planted focal duplication over **all generated OGs**. `errors` sums
`false_positive_ogs` and `false_negative_ogs`. The latter includes
abstentions and `missed_without_candidate_ogs`. `excess_events` and
`missed_events` sum per-OG differences in event multiplicity in each
direction. They do not measure recovery of exact historical copy identity.
`summary.tsv` replaces `replicate` with `replicates` and sums numeric
measures per scenario, including the sum of replicate minima. These
controlled differences do not estimate biological error rates.

The pytest suite includes an independent check that enumerates both sides
of every edge of generated undirected trees and searches for disjoint
qualifying sides whose union is also displayed. It checks the actual gene
sets and byte-for-byte reproducibility after reserialization.

## Interpretation limits

Pruning a third child or an embedded external paralog can manufacture a
clean split in a smaller tree. Keeping all observed leaves prevents that
particular omission. A tree can still be incomplete, and an entire paralog
can disappear from all informative outgroups before sampling. A surviving
outgroup gene from a different lineage can then satisfy coverage while the
event looks younger than it is. Even complete membership only describes
what entered the panel. A topology error can create or erase all three
required edges. Rerooting checks do not guard against it.

The candidate pool depends on copy survival, assembly, annotation, OG
assignment and physical linkage. Complementary losses, serial duplications,
segmental duplication and gene conversion can complicate these patterns.
Linked families and reused species are correlated. The deletion minima
describe concentration of physical support. No reported count establishes
duplication mechanism, event date, statistical significance or a WGD.
