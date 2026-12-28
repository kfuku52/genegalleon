# Branch timing from full families and physical quartets

This offline report puts two dependent observations about an orthogroup
(OG) on the same branch row. [Family edges](wgd-family-edges.md) asks
whether a physical pair spans a split on the unpruned family tree.
[Quartet origins](wgd-quartet-origins.md) follows the same four seed genes
up the hierarchy with physical witnesses. A third table shows when several
descendant branches refer to the same older origin in one OG.

## Run

From the project root with Python 3.12 and its standard library, supply
four paths and choose a new destination.

```sh
python -B workflow/support/wgd_branch_timing.py --panel panel --anchors self --gene-trees trees.zip --out timing
```

The command reads inputs in place. It stages three UTF-8 TSV files privately
and refuses existing output paths, including symlinks. Validation failures
leave no report directory. No network, external programs, prior results or
integrated workflow settings are needed.

The [panel and candidate rules](wgd-family-edges.md#panel-and-physical-candidates)
apply throughout.

* `panel/MCL_Orthogroups.tsv` starts with `Orthogroup` and has one column
  per species. Gene IDs in a cell are comma-separated. Each gene has one
  owner. Keep species, branch, gene and OG IDs as opaque strings, including
  leading zeros. Membership determines species and copy counts.
* `panel/hierarchy_branches.tsv` supplies `branch_id` and comma-separated
  `descendant_taxa`. Include one tip per species. Clades must be distinct
  and nested or disjoint. The full-set root is optional and omitted from
  results. Clades are validated even when there are no usable pairs.
* `panel/bed/SPECIES.bed` starts with chromosome, zero-based start, exclusive
  end and gene ID in tab-separated columns, without a header.
  `self/SPECIES.anchors` contains uncompressed self blocks beginning with
  `###` and three fields per link (two genes and a score). Both directories
  and at least one nonempty anchor file are required. Missing files and
  zero-byte anchor files can remove physical evidence for individual species.
  Observed genes in those species still constrain the tree analyses.
* `trees.zip` contains one or more `OGID_root.nwk` files, optionally nested
  in directories. The ZIP inventory is validated before scoring. A requested
  member must contain one terminated Newick tree with distinct leaves from
  that OG. Use single quotes around special labels and double embedded
  single quotes. A missing member or missing genes can leave a candidate
  untested. No other gene replaces a missing copy.

## How the two analyses meet

One call to `read_candidates` reads the panel, BEDs and anchors. Passing
blocks have one chromosome per arm and disjoint spans on a shared chromosome.
Direct same-OG pairs are normalized by BED position. Repetitions and
reversals across valid blocks collapse to one pair. Count distinct pairs
per species and OG **before** inspecting trees or expanding to branches.
All pairs are eligible for family analysis. Exactly one pair makes a
species eligible as a quartet link, including as an external witness.
Even a second pair with a missing gene prevents that selection.

The script keeps the shared input indexes and processes OGs in sorted
order. It reads and parses each requested tree once, shares it between
the split and trace kernels, then releases it. It writes no pair, event
or intermediate scorer reports. Large families can still require many
cross-daughter comparisons.

### `families.tsv`

The key is `(branch_id, og_id)`. Rows sort by OG then branch. Each branch
with two daughters and at least one physical pair in its descendants gets
a row for that OG, including missing trees and failed placements. This
is the full family-edge candidate set. The columns `membership_genes`,
`observed_genes`, `missing_gene_count` and `observed_focal_genes` describe
coverage. Focal genes belong to species below the branch.

`pairs` counts candidate physical pairs. A placement requires sampled
sister and outside genes, a resolved parent and the
[full displayed split](wgd-family-edges.md#the-displayed-splits).
Each arm must contain genes from both daughters and only focal genes.
A pair matching several branches is withheld everywhere. `placed_pairs`
counts accepted pairs. Equal unordered pairs of complete arms define
one event, and `events` counts those distinct splits.

Each of these 0/1 flags requires **one event** meeting all listed
conditions. Several events can satisfy a flag and the OG still counts once.

| Flag | Required on that event |
| --- | --- |
| `placed` | Any accepted physical pair |
| `unique` | A spanning pair from a species with just one distinct valid pair in this OG |
| `unique_both` | Such a supplier in each daughter |
| `unique_all_focal` | Unique support and both arms together contain every observed focal gene |
| `unique_both_all_focal` | Unique support from both daughters and the same full focal coverage |
| `exact_all_focal` | A supplier with exactly two genes in OG membership and full focal coverage |
| `exact_both_all_focal` | Such two-gene suppliers in both daughters and full focal coverage |

For example, unique pairs on an inner event and complete focal coverage
on an outer event cannot establish `unique_all_focal`. An unobserved third
gene can disqualify a two-copy supplier while leaving focal coverage intact.

For quartets, each combination of one eligible link in each daughter
supplies a seed. The [origin trace](wgd-quartet-origins.md#from-four-genes-to-a-placement)
retains the four genes, checks external physical links against the same
central edges and jointly tests the extended arms at the enclosing
ancestor. It uses the full set of seeds. The distinct resolved IDs give
`quartet_category`.

| Category | Meaning |
| --- | --- |
| `unavailable` | No eligible cross-daughter combination |
| `unresolved` | At least one seed, no assigned origin |
| `local_only` | Only the focal branch is assigned |
| `older_only` | Exactly one assigned ancestor, no local assignment |
| `mixed` | Several resolved IDs, possibly all older |

`origin_branch_id` holds the sole resolved ID for either single-origin
category. `resolved_origins` lists all resolved IDs in sorted order.
An unassigned seed can coexist with a single resolved origin.
`quartets = local + older + unassigned` counts seed combinations.
`missing_tree` and `missing_copy` count untested quartets. All these counts
are zero for `unavailable`.

`focal` and `inherited` count the initial quartet states before origin
tracing. `inherited_only` requires at least one inherited quartet and zero
focal quartets. A sister sequence pair without a usable physical link can
show inheritance yet leave the origin unresolved. Conversely a distant
physical witness can establish an older origin across an unsampled sister.
`unique_and_inherited_only` and `unique_all_focal_and_inherited_only`
intersect the named event flag with that OG's initial quartet evidence on
this branch. They make no claim that the quartet identifies the split.

### `reuse.tsv`

Each `older_only` family reports once to its assigned ancestor. Group
reports by `(origin_branch_id, og_id)`, sorted by OG then origin.
`descendant_branch_ids` lists the sorted reporting branch IDs.
`descendant_reports` counts those IDs regardless of how many quartets
supported each assignment. Mixed, unresolved and sequence-only evidence
alone send no reports.

Read the target's own family row alongside this list. `target_placed`,
`target_unique` and `target_unique_all_focal` describe its full-family
events. `target_quartet_local` means at least one local trace. It can
be 1 even when `target_quartet_category` is mixed. `target_local_only`
requires the exclusive local category. A third child at a split can
prevent full-family placement even when the quartet projection supports
the target.

### `branches.tsv`

Every nonroot branch appears in branch ID order, including tips, unresolved
clades and branches with zero candidates. The row records hierarchy status,
descendants, parent, daughters, sister and outside taxa. The parent ID is
blank for an implicit root. `missing_beds`, `missing_anchors` and
`empty_anchors` are panel-wide lists. `invalid_arms` counts rejected
blocks and `ambiguous_pairs` counts species/OG combinations with multiple
distinct pairs among descendants.

* `candidate_ogs` counts family rows. Each family flag has a distinct
  `<flag>_ogs` total. The five `<category>_ogs` totals partition candidates.
  `quartet_candidate_ogs` excludes `unavailable_ogs`.
* `unique_and_<category>_ogs` partitions `unique_ogs`. The totals for
  `inherited_only` and its two intersections can overlap those categories.
* `incoming_ogs` counts reuse rows and `incoming_descendant_reports`
  sums their report counts. `incoming_placed_ogs`, `incoming_unique_ogs`,
  `incoming_unique_all_focal_ogs`, `incoming_quartet_local_ogs` and
  `incoming_local_only_ogs` count incoming OGs with each target flag.
  Incoming evidence never increments local totals.

If three descendant branches report one OG to the same origin, that
origin receives one incoming OG and three descendant reports. Its own
`placed_ogs` receives one only if a full-family event passed there.

## Interpretation limits

The analyses reuse genes, synteny blocks and tree edges. Linked families
and nested branches also share evidence. Missing taxa, copy loss, family
membership errors, polytomies and incorrect gene trees can change either
result. The tables describe displayed splits and projected origins under
the supplied sampling. They provide no independent votes, time estimates,
thresholds or WGD classifications.
