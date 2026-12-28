# Following self-syntenic pairs from species tips to ancestral branches

This standalone Python 3.12 audit complements the
[full family edge report](wgd-family-edges.md). Each row of evidence follows
the **same two physical copies** in one species and orthogroup (OG). Does an
edge isolate them from every other observed gene? Does one sister species
retain two genes that contradict this split? Where, if anywhere, do these
copies span a displayed ancestral split in the full family report?

## Run

From the project root, with the standard library and a new output path, run

```sh
python workflow/support/wgd_terminal_origins.py --panel panel --anchors self --gene-trees trees.zip --out origins
```

The command reads inputs in place and writes three UTF-8 TSVs. It is silent
on success. The shared `new_output` stages results privately, refuses an
existing output path and leaves no new report on input validation failure.
CLI errors go to standard error.

Use the [family report inputs](wgd-family-edges.md#panel-and-physical-candidates).

* `panel/MCL_Orthogroups.tsv` gives one species per column after
  `Orthogroup`. Genes belong to exactly one species and OG.
* `panel/hierarchy_branches.tsv` gives `branch_id` and comma-separated
  `descendant_taxa`. Supply every singleton and nested or disjoint clades.
  The optional all-species root has no report row.
* `panel/bed/SPECIES.bed` gives chromosome, start, exclusive end and gene
  ID. `self/SPECIES.anchors` gives raw three-column self links in blocks
  introduced by `###`. Both directories must exist. Use uncompressed files.
* `trees.zip` contains one or more `OGID_root.nwk` members, optionally in
  subdirectories. The shared index checks the entire inventory, including
  paths, unknown or repeated OGs and zero-length members. Only candidate
  trees are parsed. Each must be a single terminated Newick with distinct
  leaves belonging to that OG. A missing member is allowed. A leaf missing
  from a supplied tree stays missing.

IDs follow the [quartet readers](wgd-shared-quartets.md#run). Preserve case,
punctuation and leading zeros. Species come from membership. Quote special
Newick labels with single quotes and double embedded single quotes.

The audit accepts **zero anchor files** and inventories consisting entirely
of zero-byte files. The tip inventory and all input checks still apply.
A nonzero file containing only whitespace, comments or block headers is
invalid. Missing BEDs, missing anchors and empty anchor files supply no
pairs for that species. Supplied anchors still undergo syntax and species
checks. Sequence evidence from that species remains available.

For an inventory with data, `wgd_family_edges.read_candidates` supplies
the seeds. With a BED present, every linked gene must have a locus. Test
each entire block, including genes outside membership. Each arm must stay
on one chromosome and the arm spans must be disjoint on a shared
chromosome. Keep direct links in the same species and OG in passing blocks.
Order x and y by chromosome, start and end. Collapse repeated and reversed
links. Keep distinct pairs even when they share a gene. An OG can contain
additional unlinked genes. No step substitutes a different pair, drops
extra focal genes or resolves a multifurcation.

## Three questions about one pair

For a terminal branch let P be its immediate parent. If P has exactly
two children, S contains every species in the other child. O contains
every species outside P. An implicit root and an explicit root give the
same tests. A tip immediately below a binary root can have S and has no O.

### Terminal compatibility

Require observed x and y, a binary P, at least one observed gene from S
and at least one from O. Only then test whether the family tree displays
the bipartition `{x,y} | all other observed genes`. An apparent cherry
without both samples is ineligible. Extra focal genes must also lie on
the other side. For example, an edge isolating `{x,y,z}` is insufficient
if there is no edge isolating `{x,y}`, even when z belongs to the same
species. A terminal split can occur in a larger family. The exact-copy
subset separately requires two genes in focal **membership**.

Write D(a,b) for the edge set on the path between two leaves. The shared
`FamilyTree` stores paths from the serialization root as bit sets. XOR
of the two stored paths gives D(a,b). An edge isolates the pair precisely
when it is outside D(x,y) and belongs to D(x,z) for **every** other z.
The audit intersects these constraints across the full observed tree.
No choice of root, branch length or child ordering enters this test.

### Retained sister copies

With a binary P and observed x and y, consider two observed genes s,t
from **one** species in S. Project each onto the x-to-y path at the
vertex where it first meets that path. If the vertices differ, the segment
between them contains an edge in both D(x,y) and D(s,t). Such an edge
separates x from y and s from t, displaying either `xs | yt` or `xt | ys`.
Conversely, a displayed cross quartet supplies that shared edge and hence
distinct projections. Attachments to the same vertex give no witness,
including ties at a polytomy.

If two projections differ within a species, some projection differs from
that of its first gene. Compare that gene with each other observed gene
in the species. This takes a linear number of path comparisons per seed.
Separately inspect the supplied valid direct links with both endpoints
observed in S. A qualifying link can omit the first gene, occur in a
different sister species or be one of several links there. This search
does not construct all possible pairs.

Choose the first success in lexical species order, then lexical gene
order for the sequence test and lexical (physical x, physical y) ID order
for the link test. Orient both answers so gene 1 groups with the focal x.
A witness works without O. It contradicts terminal isolation but alone
cannot locate a duplication on a particular ancestor.

### Ancestral placement

Independently apply `wgd_family_edges.observe` to every containing binary
nonroot branch F, even if the tip is ineligible. F needs its **own**
resolved parent, sampled sister and sampled outgroup. From its selected
outgroup gene, look at the divergence of the paths to x and y. The two
displayed arms must exhaust the subtree beyond the incoming edge, include
only genes from F, and each contain genes from both immediate daughters
of F. See the [full split definition](wgd-family-edges.md#the-displayed-splits).

Count all qualifying branches first. Assign only a single hit. A tie
withholds every provisional placement. On the assigned event, compare
the size of the union of its arms with the number of observed genes of F.
This is the family report's `all_focal` test. Two partial splits cannot
pool their coverage. Missing membership genes do not enter this comparison.

An edge isolating x and y excludes both a cross quartet and a placement
with other-daughter genes on both arms. A sister witness and an ancestral
placement can describe the very same copies. Count the intersection once.
An assignment can also occur without a witness, for instance with different
species of a sister clade retained on the two arms.

The panel is read once. The audit indexes the ZIP without extraction,
parses at most one tree per candidate OG, streams pairs in OG order and
releases each family's paths and comparisons before processing the next.
Only panel data, inventory indexes and counters by tip and route persist.

## Reports

Read literal tabs and newlines. Empty cells indicate unavailable values,
empty lists or no exclusion reason. Lists use commas in lexical order.
Counts are integers. Flags are 0 or 1. Interpret every positive count
against the opportunities for its own test.

### pairs.tsv

One row per distinct seed, sorted by `og_id`, tip `branch_id`, `x`, `y`.

| Fields | Meaning |
| --- | --- |
| `branch_id`, `species`, `og_id`, `x`, `y`, `chrom_x`, `chrom_y` | Tip, family and normalized physical pair |
| `copies`, `candidate_pairs` | Focal membership count and number of distinct valid pairs for this species and OG before tree checks |
| `unique`, `exact` | One candidate pair, then the nested subset with exactly two focal membership genes |
| `membership_genes`, `observed_genes`, `missing_gene_count` | OG totals and their difference |
| `observed_focal_genes`, `missing_genes` | Observed genes of the tip species and missing IDs among x,y |
| `sister_species`, `outside_species`, `n_sister_genes`, `n_outside_genes` | Sampled species and observed gene totals in S and O |
| `sister_gene`, `outside_gene` | First observed gene of the first observed species in each sample |
| `eligible`, `reason`, `terminal` | Terminal opportunity, first exclusion if any, and terminal compatibility |
| `witness_testable`, `anchor_testable` | With x,y present and resolved P, some S species has two observed genes or, respectively, an observed direct pair |
| `witnessed`, `anchored`, `witness_no_outgroup` | Any sister cross quartet, any directly linked such quartet, and a witness with O absent |
| `witness_species`, `witness_gene1`, `witness_gene2` | Selected sequence witness |
| `anchored_species`, `anchored_gene1`, `anchored_gene2` | Independently selected directly linked witness |
| `tested_ancestors`, `ancestor_testable` | Number of containing binary branches with observed x,y and both required external samples, and whether this number exceeds zero |
| `ancestor_hits`, `ambiguous`, `assigned` | Provisional hits, more than one hit, exactly one hit |
| `ancestor_id`, `event_id` | Only for an assignment. Join with `og_id` to `branch_id`, `event_id`, `og_id` in the internal report's `events.tsv` |
| `all_focal`, `both_anchors` | Assigned event covers every observed gene in F, or has spanning physical pairs from both daughters, respectively |
| `unresolved` | Terminal eligible with no terminal split, sister witness or unique assignment |

The first applicable terminal exclusion is `missing_tree`, `missing_copy`,
`unresolved_parent`, `missing_sister` or `no_outgroup`, in that order.
For example, a pair lacking both samples has reason `missing_sister`.
The sample columns retain both gaps. A zero result with no opportunity
is an abstention. `anchored` refers to the immediate sister of the tip.
`both_anchors` refers to the two daughters of the assigned ancestor on
that specific event. These flags can differ.

### tips.tsv

One row per tip in branch ID order, including tips without candidates.
`branch_id`, `species`, `parent_id` (blank for an implicit root),
`parent_resolved`, `sister_taxa`, `outside_taxa` and `binary_ancestors`
describe the hierarchy before sampling. A multifurcating parent leaves
`sister_taxa` empty. The per-species flags `missing_bed`, `missing_anchor`
and `empty_anchor` describe the inventory. `invalid_arms` counts rejected
blocks. `candidate_ogs` partitions into `multiple_ogs` and `unique_ogs`.

Both summary files give three sets of counts.

| Total | Columns | Unit |
| --- | --- | --- |
| `pairs` | `<metric>_pairs` | Every physical seed, including multiple seeds per OG |
| `unique_ogs` | `unique_<metric>_ogs` | Distinct OGs with a single valid focal pair |
| `exact_ogs` | `exact_<metric>_ogs` | Subset of those OGs with two focal membership genes |

Tip metrics count each exclusion and every evidence flag from `eligible`
through `unresolved` in the pair file. `assigned_witnessed` and
`assigned_anchored` count intersections on the same seed. All assignments
and witnesses include those outside terminal eligibility. The prefix
`eligible_` restricts `witness_testable`, `anchor_testable`,
`ancestor_testable`, `witnessed`, `anchored`, `assigned`,
`assigned_witnessed`, `assigned_anchored` and `all_focal` to terminal
opportunities. Within any of the three sets of counts,

```text
total = eligible + sum of the five exclusion counts
eligible = terminal + eligible_witnessed + eligible_assigned
           - eligible_assigned_witnessed + unresolved
```

Use `eligible` for terminal compatibility, `witness_testable` for sister
evidence, `anchor_testable` for directly linked sister evidence and
`ancestor_testable` for assignment. For example, the exact-copy terminal
fraction has numerator `exact_terminal_ogs` and denominator
`exact_eligible_ogs`. A zero denominator leaves the fraction undefined.

### routes.tsv

One row per observed assignment route, sorted by `branch_id`, `species`,
`ancestor_id`. Totals include all assignments to this ancestor, even when
the terminal test was unavailable. The metrics are `eligible`, `all_focal`,
`both_anchors`, `all_focal_both_anchors`, `witness_testable`,
`anchor_testable`, `witnessed`, `anchored` and `all_focal_anchored`.
Use `all_focal_both_anchors` for a full event with physical support on
both daughters of the assigned ancestor. Use `all_focal_anchored` for
a full event whose seed also has a directly linked immediate sister
witness. Summing route totals over ancestors recovers the tip's assigned
counts. An OG with multiple physical pairs can appear on several routes
in pair counts only.

## A loss history that looks terminal

Let A and B be sisters, with C and O successively farther out. Suppose
a duplication predates their A/B split and B retains an additional,
older paralog B3. Consider the direct pair A1,A2 in these observed trees.

```text
retention    ((((A1,B1),(A2,B2)),B3),C1,O1)
loss         (((A1,A2),B3),C1,O1)
```

In the first tree B1 and B2 witness a cross quartet. The pair places at
the A/B ancestor, with B3 outside the two arms. Lose both informative B
copies before sampling and the remaining B3 supplies S. The pair now
passes even the exact-copy terminal test. A recent duplication in A can
give identical inputs. Repeating the loss across families can yield
uniform terminal compatibility even with complete observed membership.

Missing ancestral paralogs, gene conversion, tree artifacts, annotation
and assembly errors can create or erase these patterns. Local or tandem
duplications, segmental duplications and allele or haplotig retention can
also produce nearby copies in a tree. Linked families share history.
These are descriptive counts with no thresholds, mechanistic calls, WGD
scores or probabilities.

The synthetic tests compare assignments with the family reports, enumerate
edge sides on small trees, check whole files after rerooting and exercise
the loss example.

```sh
python -B -m pytest -q -p no:cacheprovider workflow/tests/test_wgd_terminal_origins.py workflow/tests/test_wgd_family_edges.py workflow/tests/test_wgd_shared_quartets.py
```
