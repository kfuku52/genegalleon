# Tracing a physical quartet to an older branch

This standalone Python 3.12 diagnostic asks a conditional question. Given
two directly anchored pairs across the daughters of a branch `b0`, which
supplied branch, if any, fits those **same four genes** and all qualifying
physical pairs farther up the hierarchy? It reports local compatibility,
support for an older placement, and reasons for withholding a placement.
It makes no independent WGD inference and changes no workflow, threshold
or input. All examples below are synthetic.

## Run

From the repository root, supply the panel, raw self anchors, tree archive
and a new output directory. Only the Python standard library and the
existing sibling quartet modules are needed.

~~~sh
python workflow/support/wgd_quartet_origins.py --panel panel --anchors self --gene-trees trees.zip --out origins
~~~

The [shared quartet input contract](wgd-shared-quartets.md#run) applies
unchanged. In particular, use the following UTF-8 inputs.

* `panel/MCL_Orthogroups.tsv` has `Orthogroup` and one column per species.
  Cells contain comma-separated gene IDs or are empty. Every gene has one
  owner. Copy counts include membership genes absent from the tree or BED.
* `panel/hierarchy_branches.tsv` has opaque `branch_id` values and
  comma-separated `descendant_taxa`. Supply unique nested or disjoint
  clades and every tip. The full-set row is optional. The smallest strict
  superset is the parent, including an implicit full set if needed.
  Neither form of root is an assignable branch. No node names, sister
  relationships or additional binary resolutions are guessed.
* `panel/bed/SPECIES.bed` gives chromosome, start, exclusive end and gene ID.
  `self/SPECIES.anchors` contains raw `###` blocks with two genes and a
  third field ignored for selection. Each complete arm must occupy one
  chromosome. Spans on the same chromosome must be disjoint.
  Retain direct within-OG links on valid blocks. Repeated physical pairs
  collapse, even in reverse order. Multiple distinct pairs exclude that
  species and OG.
* The two directories must exist. A missing BED, missing anchors or a
  zero-byte anchor file prevents that species supplying physical evidence.
  Its sequence can still contribute to the tree tests. With a BED present,
  an anchor absent from it is an error. Nonempty anchor files must contain
  links, and an entirely absent or empty anchor inventory is rejected.
* The ZIP contains `OGID_root.nwk` files, optionally in subdirectories.
  The inventory must be nonempty and unambiguous. Trees are never extracted.
  A requested tree must have unique leaves from its own OG, including
  leaves subsequently pruned. Missing individual trees and missing
  selected genes are recorded. Newick roots, lengths, internal labels
  and child order do not determine timing.

IDs are case sensitive. Use printable, nonempty IDs without spaces,
commas, double quotes, slashes or backslashes. The IDs `.` and `..` are
reserved. Use the sibling Newick quoting rules for special gene names.
Reports are staged privately. Input validation failures leave no report
and an existing output path is refused.

## From four genes to a placement

### Start with the shared quartet

The candidate set and the complete starting observation come from
[shared quartets](wgd-shared-quartets.md#candidate-quartets). For every
nonroot branch with two daughters, take the product of eligible species
on opposite sides in each orthogroup (OG). The daughter containing the
lexicographically first species comes first. Each unordered species pair
appears once. Keep the selected genes in physical order, including when
more paralogs exist.

For a cross split, call the arm containing `a1` and its partner from
species `b` **X**, and the arm containing `a2` and the other partner **Y**.
Project onto these four genes by ignoring every other descendant gene
of `b0`. Reuse the baseline state evaluated with all observed genes in
the immediate sister S and outside the parent O. A local placement
requires the original `focal` state, including sampled S and O, a binary
parent and all three focal splits. A cross alone leaves the age open.
Noncross and untested rows retain their original state and stop here.

### Keep every physical witness

Use `two_by_two` to collect **all** edges separating X from Y in the
four-gene projection. Denote this set by C. For every species `s` outside
`b0` with one eligible physical pair `x,y` and both tips observed, form

~~~text
W(s) = C intersect (path[x] XOR path[y])
~~~

Each path is a set of edges encoded as bits. XOR gives the path between
the two genes. A species qualifies exactly when `W(s)` is nonempty. This
includes species in distant sibling clades, even if closer clades lack
anchors. A split involving only an unlinked paralog cannot substitute for
the physical pair. Each comparison uses the original C.

Take the intersection of **all** nonempty `W(s)`. An empty intersection
among witnesses is a conflict. Keep their individual orientations and
withhold placement. Never discard a conflicting or distant witness to make
a nearer placement work. On any qualifying edge, orient that species'
two genes toward `a1` and `a2`. Along the central path the sides containing
`a1` are nested, so two edges separating the same physical pair cannot
reverse its orientation. Complementing an edge when rerooting has no effect.

If there are no physical witnesses, only a baseline `focal` seed can
be placed. In particular, a sister with two separated sequences can
provide baseline `inherited` evidence without localizing the quartet.

### Find the candidate and test it jointly

Number the successive parents of `b0` starting at 1. Each witness enters
at the first step containing its species. The largest entry step gives
the smallest clade `t` containing `b0` and all witnesses. On a binary path
the last step therefore has a physical witness in the other daughter of
`t`. A path is `continuous` if every step has a witness and `gapped` if
one or more intermediate sisters lack one. A gap does not move the
candidate. Withhold placement at a root or across a nonbinary step.

Extend X and Y with every witnessed pair according to the common edge.
Use only the selected genes inside `t`. For this new test let S be the
immediate sister **of t**, O all species outside **t's parent**, and E
**every observed gene** in S and O. Require a binary parent and at least
one observed leaf in each of S and O. On this projection require all
three unrooted splits, which may use different edges.

~~~text
X     | Y + E
Y     | X + E
X + Y | E
~~~

The first two must separate the entire arms, including the witnesses.
The third prevents an external attachment between the arms from passing
on the basis of the two arm splits alone. A failed test leaves the
physical evidence visible without assigning a location. There is no
fallback to a younger branch.

For example, let `A,B` form the seed, add S at step 1, T at step 2,
U at step 3 and O at the root. Suppose A, B, S and T have direct pairs.

~~~text
((((A1,B2),S2),T1),(((A2,B1),S1),T2),(U1,O1));
~~~

The first arm extends from `A1,B2` to include `S2,T1`. The second includes
`A2,B1,S1,T2`. The candidate at step 2 passes with U and O external.
Removing S's anchor alone leaves a step-1 gap and the same candidate.
Removing both S's and T's anchors leaves baseline inheritance with no
anchored location. In the next tree each species individually straddles
a central edge, but the S and T edges are disjoint.

~~~text
((((A1,B1),S1),S2),(((A2,B2),T1),T2),(U1,O1));
~~~

## Read the four TSVs

Rows use tab-separated fields. Blank cells indicate empty lists or
unavailable evidence. ID lists use commas. The two detailed tables are
ordered by OG and branch, then by species pair where applicable.

### `pairs.tsv`

The prefix through `witness_anchored` reproduces the original
[pair fields](wgd-shared-quartets.md#reading-the-tsvs). It includes
`branch_id` (the seed), `og_id`, `species_a`, `species_b`, membership
counts, `exact_2x2`, gene IDs, chromosomes, observed external species,
`missing_genes`, `topology`, `state`, `b_with_a1` and the original three
split flags. The singular `witness_species` and its genes describe the
baseline's one selected sister witness. That witness can be sequence-only.

| `outcome` | Meaning and `reason` |
| --- | --- |
| `local` | Baseline `focal`, assigned to the seed at distance 0. |
| `older` | All joint requirements pass at the candidate, with reason `joint`. |
| `inherited_unplaced` | A common physical split exists. The reason is `root`, `unresolved_path`, `unresolved_parent`, `missing_sister`, `no_outgroup` or `failed_splits`. |
| `conflict` | Physical witnesses lack a common edge. |
| `unresolved` | No usable physical extension or local placement. The reason is `sequence_only` or the original state, including `missing_tree` and `missing_copy`. |

* `candidate_branch_id` records the proposed clade, including when the
  placement fails. `candidate_root=1` leaves that ID blank for either kind
  of root. `origin_branch_id` is filled only for assignments. `distance`
  counts supplied parent steps to the candidate, including a root step.
* `continuity` describes path coverage, even if a later test fails.
  `gap_steps` and `gap_sister_ids` correspond in ascending step order.
  `unresolved_steps` identifies nonbinary steps where no unique sibling
  exists. Such paths have blank continuity.
* `candidate_sister_species` and `candidate_outside_species` give the
  observed species for the joint test. `arm1_split`, `arm2_split` and
  `arms_split` follow the three splits above and are blank when untested.
* `anchor_species` lists all qualifying external physical witnesses in
  species order. `anchor_gene1`, `anchor_gene2`, `anchor_chrom1`,
  `anchor_chrom2`, `anchor_copies` and `anchor_steps` are **parallel lists**
  in that order. Side 1 faces `a1`. `exact_all=1` requires exactly two
  membership copies for both seed species and every listed witness.

### `families.tsv` and `branches.tsv`

Every branch and OG with candidates has one family row. The set of
assigned IDs, `resolved_origins`, determines its `category`. A singleton
equal to the seed gives `local_only`, any other singleton gives
`older_only`. These rows also give the unique `origin_branch_id`.
Two or more distinct IDs give `mixed`, even if both are older. An empty
set gives `unresolved`. `unanimous` is `local` or `older` only if **every**
candidate is assigned to the same ID. Missing, conflicting and other
unassigned rows break unanimity.

Every nonroot branch appears, including tips, unresolved clades and
branches with no candidates. `missing_beds`, `missing_anchors` and
`empty_anchors` list panel-wide species separately. `invalid_arms` and
`ambiguous_pairs` cover descendants. `possible_pairs` is the product of
daughter sizes before checking physical links.

~~~text
quartets = tested + untested = local + older + unassigned
tested = cross + same_species + unresolved
older = continuous + gapped
families = local_only_ogs + older_only_ogs + mixed_ogs + unresolved_ogs
older_only_ogs = continuous_only_ogs + gapped_only_ogs + continuous_and_gapped_ogs
older_only_ogs = unanimous_older_ogs + older_only_with_unassigned_ogs
~~~

The original `unresolved` count describes four-gene topology. `unassigned`
includes every candidate lacking placement. Pair counts include rows in
mixed OGs. The exclusive older OG counts consider only families with a
single older origin. They distinguish all continuous support, all gapped
support and both kinds for that same origin. `direct_parent_ogs` is the
distance-1 subset of `continuous_only_ogs`. `conflict_ogs` records any
edge conflict and can overlap a single-origin category.

### `origins.tsv` and sensitivity

Each ordered `branch_id` to `origin_branch_id` row groups support for one
older destination. Only `older_only` families contribute, with their pair
counts, distance, unanimity and continuity breakdown. A mixed OG contributes
no vote to either destination. Counts sum to the corresponding unique
older OG counts for the seed branch.

`exact_` columns recompute the analysis on `exact_all=1` records. They
retain the original witnesses on each record. Filtering may leave a
mixed family with one origin or leave an empty subset with no category.
An origin present only in the exact subset has zero unfiltered support.

For each reported `min_*_ogs_after_chromosome`, start with the original
unique category in that analysis. A supporting pair uses a set of
`(species, chromosome)` keys from both seed links **and every physical
witness**, including both sides. Deleting a key drops every incident
supporting record. An OG disappears only if the key occurs in the
intersection of all its supporting records' key sets. Subtract the
largest number of such losses for any one key from the original count.
The maximum loss defaults to zero. No witnesses are removed to rescue a
record, and no mixed family is reassigned. Chromosome names are
species-local. Per-destination minima need not sum to the branch minimum.

## Generated benchmark and checks

~~~sh
python workflow/tests/benchmark_wgd_quartet_origins.py --seed 17 --replicates 3 --out synthetic
python -m unittest workflow.tests.test_wgd_quartet_origins
~~~

Each replicate writes a temporary eight-species panel, physical files and
a ZIP for 24 OGs, runs the file diagnostic and joins the output for
`AC | BD` to planted histories. The successive siblings are S, T, U and O.
Copy phase, chromosome placements and Newick child order vary with the
seed and one-based replicate. Matched interventions share random draws.

| Scenario | Planted design and effect to inspect |
| --- | --- |
| `local`, `parent`, `two_level` | Clean seed, one-step and two-step origins. Each gives 24 unanimous OGs at the planted branch. |
| `gap` | Withhold S's link from `two_level`. All 24 retain T and move to gapped support. |
| `deeper_unplaced` | S, T and U witness the split. No outgroup exists beyond the candidate's parent. |
| `sequence_only` | Withhold S's physical link from `parent`. All 96 seed quartets retain sequence evidence without a location. |
| `mixed`, `two_older` | Nested retention in A/B and C/D gives two distinct origins. In the second case both are older. |
| `independent` | Separate within-species duplicates group by species. |
| `loss` | Mixed planted depths with copy losses, including loss of all candidates in one OG and intact controls. |
| `conflict` | The S and T witness masks are disjoint. |
| `topology_errors` | Start local and vary the observed tree among intact, star, misplaced external and species-grouped shapes. |
| `misplacement` | Keep the copy inventory fixed and change the inferred sister attachments. Six OGs move in each direction between local and parent, and between parent and two-level. All 24 yield wrong origins. |
| `concentrated` | Put all S links of `parent` on one chromosome. The older minimum falls to zero. |

`replicates.tsv` records each scenario, seed, replicate, observed counts,
`truth_*_ogs` before ascertainment, losses, withheld links, perturbations,
`no_candidate_ogs`, observed categories by history and wrong placements.
`summary.tsv` sums numeric counts by scenario, including the sum of
per-replicate minima. These controlled changes exercise the rules.
Their frequencies do not estimate biological error rates.

## Scope and cost

The diagnostic reads each required gene tree once. It streams rows by OG,
precomputes branch paths, reuses projections and caches witness sets for
identical oriented central edges within a branch and OG. Each quartet
still tests its own enclosing split. With n anchored species an OG has at
most n(n−1)/2 seed pairs across the hierarchy. A distinct central pattern
can require checking every external anchor. On dense panels the detailed
TSV, including repeated lists of witnesses, can be large.

The assigned branch describes a compatible sampled pattern. Older origins
remain possible without a qualifying physical bridge. A missing link,
unresolved topology or unsampled external group leaves age unknown.
A conflicting split directly challenges the proposed joint placement.
Pruning other focal species and unselected paralogs deliberately asks
about the selected copies and can conceal additional events. Nested
duplications, differential loss, gene conversion, assembly or tree errors
can mimic or obscure a shared history. Physical retention selects a
nonrandom set of OGs. Shared species, chromosomes, linked genes and reused
branches make the counts dependent even after one vote per OG. These
observations cannot distinguish a segmental event from genome-wide
duplication or establish the number or dates of events.
