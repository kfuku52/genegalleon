# Branch compatibility after single-copy retention

A duplication followed by loss of one copy in a daughter lineage can leave
two physically linked copies in one species and one member in another.
This optional companion to [shared quartets](wgd-shared-quartets.md)
describes the gene-tree shapes that survive that sampling. A family can
match a shape for several reasons. The output provides no WGD call, age
estimate, significance test or p-value. It changes no workflow, threshold
or previous classification.

## Run

Use Python 3.12 from the repository root. Substitute the same inputs as for
shared quartets and choose a **new** output directory.

~~~sh
python workflow/support/wgd_single_retention.py --panel panel --anchors self --gene-trees trees.zip --out single
~~~

The standard-library scorer uses the [shared input contracts](wgd-shared-quartets.md#run)
and readers directly. The panel contains `MCL_Orthogroups.tsv`,
`hierarchy_branches.tsv` and a `bed/` directory. Supply raw uncompressed
`SPECIES.anchors` blocks in the anchors directory and a ZIP of
`OGID_root.nwk` trees, optionally nested. Individual BEDs, anchor files
and trees may be absent. Each supplied BED must contain a locus. At least
one anchor file must contain a link. A zero-byte anchor file supplies no
links. Every nonzero anchor file must contain a valid link, so whitespace,
comments, a byte order mark or block headers alone are errors. The ZIP must
contain at least one tree and each tree file must be nonempty.
IDs are opaque, case-sensitive table values. Gene IDs must have unique
owners. Use Newick single quotes for special labels. No species name is
inferred from a gene.

ZIP inventory checks apply to the whole archive. Requested trees must parse
and all their tips must match membership, including tips later pruned.
Nothing is extracted. Reports stream to private staging files. An existing
output path is refused, and input validation failures leave no new report.

## Which comparisons enter

For each non-root clade F, use its two immediate daughters in the hierarchy.
The daughter containing the smallest species ID sorts first. The smallest
strict superset is the parent, with the full panel as the implied root.
Its other daughter is the sister S. O contains all species outside the
parent. A multifurcating F has no comparisons. A multifurcating parent
allows comparisons but defines no unique S. A root parent leaves O empty.

* For **a**, the species supplying the pair, require **exactly two** members
  of this OG in the full table and one unambiguous direct self link between
  them. The shared [physical arm checks](wgd-shared-quartets.md#candidate-quartets)
  apply to entire blocks. Each arm lies on one chromosome, and arms on the
  same chromosome must have disjoint spans. Repeated or reversed links
  count once. The physical order of the two loci defines x and y.
* For **b**, take **every** species across the daughter split with **exactly
  one** member z in the same OG. No BED or self link is needed for b.
  Reverse the daughter roles and repeat. At a branch with two eligible
  paired species on the left and three singletons on the right, this
  direction contributes six rows and one family.
* Copy counts precede tree sampling. A zero cell gives no candidate. One
  visible leaf of a two-member cell never creates a singleton. A missing
  tree or an absent x, y or z keeps the original candidate in the denominator.
  No copy is imputed and no species is substituted.

Retain x, y, z and **every observed gene** of S and O in the family tree.
Other focal genes, including genes used by another pair in the same OG,
do not constrain this comparison. Both S and O must have at least one
observed leaf to place a timing.

## Read the two edges

Treat edges as unordered splits after pruning. Root placement, branch
lengths, support labels and child order have no role. No resolution is
added to a polytomy. A cross requires an edge with exactly P = {x,z} or
P = {y,z} on one side. Q is the remaining paired-species gene. The next
table shows the **additional** required edge. A plus joins whole sets.
Each example uses P = {x,z}, Q = y and one external gene per group.

| State | Placement | Second edge | Example Newick |
| --- | --- | --- | --- |
| `focal` | `trio` | P + Q against S + O | `((x,z),y,(s,o));` |
| `older` | `p_with_s` | P + S against Q + O | `(((x,z),s),y,o);` |
| `older` | `q_with_s` | Q + S against P + O | `((x,z),(y,s),o);` |

With all four groups present the second edges are distinct alternatives.
Each older shape keeps **all** S on one side and **all** O on the other.
Copies within S need not form their own clade. A split separating just a
convenient subset cannot qualify. For example, `(((x,z),s1),(y,s2),o);`
displays P but splits the sister copies across the two attachments.
It stays `ambiguous`, as does the central polytomy `((x,z),y,s,o);`.

An exact {x,y} side gives `same_species`, compatible with a lineage-specific
duplication. Without any of the three exact pairs, `other` records an edge
that divides both the trio and the external sample. The remaining cases are
`unresolved`, including a star or a displayed trio with no internal pair.
An unsupported attachment never supplies a timing.

The implementation uses the shared tree's integer path masks. XOR with
one external path identifies edges where a gene lies opposite that reference.
At edges fixed across all external genes, x and z opposite the reference
and y agreeing with it give exactly the first pair. All three opposite
give the focal second edge. At edges separating all S from all O, testing
the three bits relative to S distinguishes the older placements. Flipping
either side of any split leaves these tests unchanged. Membership is indexed
once. Each requested OG tree is read at most once, and external masks are
shared across its comparisons at a branch. No tree walk or refit is needed
per natural pair or mask. Output size still grows with the number of
eligible species pairs.

## Natural reports

All four reports are UTF-8 TSVs with headers. Empty fields indicate
unavailable evidence or empty lists. Lists of IDs use commas.

### pairs.tsv

The key is `branch_id`, `og_id`, `species_a`, `species_b`. Here a always
supplies two copies, even when it is in the second daughter.
`a1_gene`, `a2_gene`, `b1_gene` give x, y, z. The two `a*_chrom` fields
identify the physical chromosomes. For a cross, `partner_gene` joins z
in P and `q_gene` is Q. `placement` names the second edge. Only a placed
cross has `informative=1`. The sister and outside species lists and leaf
counts describe actual tree coverage.

`topology` records the first-edge result. With no observed external leaf,
the three singleton-vs-pair edges alone cannot distinguish pairings.
That case and missing selected tips or trees give `untested`. With just
one external group present, the first edge can still be described.
`state` gives the result or the first applicable exclusion in the list below.

1. `missing_tree` for an absent family tree.
2. `missing_copy` for absent chosen leaves in a present tree, listed in
   `missing_genes`.
3. `unresolved_parent` for an undefined sister.
4. `missing_sister` for zero observed S genes.
5. `no_outgroup` for zero observed O genes.

The sampled fields expose simultaneous absences. With complete sampling,
`state` is the non-cross topology or `focal`, `older` or `ambiguous` for
a cross.

### families.tsv and branches.tsv

Each branch–OG with natural candidates has **one** family row. Its
`category` records which timings occur at least once. `focal_only` and
`older_only` allow untimed rows. `mixed` requires both timings. The two
older placements alone count as one timing. `neither` includes completely
unavailable families. `unanimous` is filled only if every candidate,
including both orientations, gives the same informative timing.

Branches include tips and zero-coverage rows. The explicit full-set root,
if supplied, has no parent branch and is omitted. `daughter_a_taxa` and
`daughter_b_taxa` are in hierarchy order. The coverage lists `species_a`
and `species_b` instead use the natural roles above. `n_species` counts
their union. `possible_pairs` is the product of daughter sizes.
`species_pairs` counts distinct unordered pairs represented and
`oriented_pairs` distinguishes role reversals across OGs. Timing-specific
lists and pair counts include all rows with that timing, including mixed OGs.

Every branch row, including each tip, repeats three panel-wide lists.
`missing_beds` and `missing_anchors` record absent files. `empty_anchors`
lists species with a zero-byte anchor file. A species on any of these
lists can supply a singleton but cannot supply a physical pair.
Within F, `invalid_arms` counts rejected blocks, `ambiguous_pairs` counts
species–OGs with multiple valid pairs and
`non_exact_links` counts otherwise eligible links outside the two-copy
requirement. The following identities hold for the natural counts.

~~~text
pairs = cross + same_species + other + unresolved + untested
cross = informative + unplaced_cross
informative = focal + older
older = p_with_s + q_with_s
unavailable = missing_tree + missing_copy + unresolved_parent + missing_sister + no_outgroup
families = focal_only_ogs + older_only_ogs + mixed_ogs + neither_ogs
~~~

An unplaced cross can be ambiguous or unavailable. The topology and
availability columns overlap. Compare `unanimous_focal_ogs` and
`unanimous_older_ogs` with the corresponding single-timing totals.
For example, a family with one focal cross, one same-species pair and
one missing tree tip contributes once to `focal_only_ogs`, once to
`focal_only_with_same_species_ogs` and once to
`focal_only_with_unavailable_ogs`. It contributes zero unanimous votes.

### Anchor side and partner switches

The two appended family fields are blank unless the OG is unanimous at
this branch. `unanimous_anchor_side` records where the physically linked
two-copy suppliers (`species_a`) occur. `left` means all are in
`daughter_a_taxa`, `right` means all are in `daughter_b_taxa`, and `both`
means the same OG has natural comparisons in both directions. Even many
unanimous comparisons can all depend on links from one daughter.

`partner_switch` is `1` if, for at least one supplier with linked genes x
and y, one opposite singleton selects x as `partner_gene` and a different
singleton selects y. Otherwise it is `0`, including when each supplier
has only one comparison. Different partners from different suppliers
alone do not count. A switch does not prove a shared duplication. Neither
outcome corrects the gene tree, changes the timing or introduces a cutoff
or a new call.

For each age (`focal` or `older`), `unanimous_{age}_left_ogs`,
`unanimous_{age}_right_ogs` and `unanimous_{age}_both_ogs` sum to
`unanimous_{age}_ogs`. The switch counts (`unanimous_focal_switch_ogs` and
`unanimous_older_switch_ogs`) are subsets of their respective totals. Each
OG counts once even if several suppliers switch.

### Deleting one contributor

For each original single-timing category, start with its N families.
Dropping a key removes every supporting row touching that key. A family
loses its timing only when the key is common to **all** its rows that
display that timing. Count those losses by key, then report N minus the
largest loss, using zero loss when there are no keys. No new pair is
chosen, no tree rescored and no mixed family promoted.

Read `min_focal_only_ogs_after_*` and `min_older_only_ogs_after_*` with
these suffixes.

* `chromosome` drops one (a species, chromosome) key touching either arm.
  Equal chromosome names in different species are independent keys.
* `species` drops one contributing species in either role across all OGs.
* `species_a` and `species_b` restrict the deletion to the paired or
  singleton role respectively. A species can change roles across OGs.

These are concentration checks. They do not estimate uncertainty.

## projected.tsv

This control uses the same OG tree and external sample. Both species must
have a unique eligible self pair and exactly two members in the full table.
Keep only quartets with all four distinct selected tips present. One row
represents one unordered species pair per branch and OG. Here a and b use
the **shared quartet daughter order**, independent of the later masks.
Join to the shared `pairs.tsv` on `branch_id`, `og_id`, `species_a`,
`species_b` and check the four physical gene IDs. The reference
`quartet_topology`, `quartet_state`, split flags, partner and witness
fields come from the shared `Projection.score` call.

Each `hide_*_` prefix repeats the natural topology, state, partner, Q and
placement fields. The suffix of the hidden tip refers to physical order.

| Hidden tip | Paired genes | Singleton |
| --- | --- | --- |
| a1 | b1, b2 | a2 |
| a2 | b1, b2 | a1 |
| b1 | a1, a2 | b2 |
| b2 | a1, a2 | b1 |

The hidden tip imposes no edge constraint. No tree is re-estimated, and
all four outcomes are retained, including disagreements. They supply
**zero** natural votes. An OG can also contribute genuine natural pairs
through other species. On each branch, `exact_2x2` equals `projected` plus
`projection_missing_tree` plus `projection_missing_copy`. `projected_ogs`
counts distinct OGs with at least one complete quartet.

Agreement can be mechanical. A reference focal quartet already displays
both cross pairs and the whole quartet against the external sample.
Each mask preserves one cross pair and the trio edge. Conversely, a shared
`inherited` witness can put two copies of the same sister species on
opposite sides. The 2x1 rule cannot move those copies together by choosing
one of them. For `(((a1,b1),s1),((a2,b2),s2),o);` all four masks are
ambiguous. With just s1 retained the full quartet can be ambiguous while
the masks are older-compatible. The reference is a second description of
the same tree. These dependent outcomes provide no independent truth labels.

## Synthetic checks

~~~sh
python workflow/tests/benchmark_wgd_single_retention.py --seed 17 --replicates 3 --out synthetic
python -m unittest workflow.tests.test_wgd_single_retention workflow.tests.test_wgd_shared_quartets
~~~

The benchmark writes new `replicates.tsv` and `summary.tsv` files.
Each scenario and one-based replicate uses its own seeded random stream.
It generates temporary membership, hierarchy, BEDs, raw self blocks and a
ZIP for 24 OGs and reads the scorer's reports for the split AC against BD,
with sister S and outside O. The paired daughter, copy phase, chromosomes
and child order vary. A complete natural OG has four comparisons. Each
summary value sums the corresponding replicate counts within one scenario.

| Scenario | Planted history and expected behavior per replicate |
| --- | --- |
| `young` | Duplication after the sister split, followed by loss in one daughter. All 24 families are unanimously focal-compatible. |
| `older_p`, `older_q` | Duplication before the sister split. S retains the copy corresponding to P or Q respectively. Each gives 96 older-compatible comparisons. |
| `independent` | Separate duplications in the paired species. All comparisons group the two genes of that species. |
| `discordant` | Either sister copies or outside copies straddle the two attachments. Crosses stay ambiguous. |
| `mixed_ages` | One older copy duplicates again. The two paired species retain different ages. All 24 OGs are mixed. |
| `missing` | Remove S, O, focal leaves or whole trees, remove singleton membership, or supply third members. Six OGs have no candidate. Three have focal evidence alongside unavailable pairs. |
| `topology_errors` | Split the histories evenly between focal and older. Force one reversal each way, then randomly keep, reverse, collapse or regroup the topology. |
| `systematic_loss` | Two ancestral lineages predate O. S and O retain only one lineage, lost throughout F. The other duplicated before S diverged but S lost both copies. All 24 older histories look focal. |
| `masked_2x2` | Equal numbers of focal, older with one sister copy, older with both sister copies and independent histories. The 96 complete quartets yield 384 masks and zero natural comparisons. |

`truth_*_ogs` counts planted histories before ascertainment. `perturbed_ogs`
counts imposed topology changes. In natural scenarios, `no_candidate_ogs`
counts absent family rows. `missed_timing_ogs` counts focal, older or mixed
histories with absent or neither outcomes. `timing_error_ogs` counts
families assigned a timing category different from the planted one,
including a timed independent history. Directional error columns distinguish
focal-as-older from older-as-focal. Masked controls have separate reference
and mask counts, including `mask_timing_errors` per informative mask.
For example, `ambiguous_from_inherited` counts ambiguous masks of inherited
quartets. No natural errors or misses are charged to masked controls.

## Limits

The clean and systematic-loss examples can generate identical observed
splits from different histories. Even perfect topology cannot distinguish
those ages from the retained leaves alone. Retention of both copies in S
can also remove the single-attachment signal of an older event. Unobserved
genes can reflect annotation, sampling or tree coverage. A singleton alone
does not establish a loss. Paralog assignment, serial or segmental
duplications, gene conversion and errors in either tree can change the
shape. Physical anchoring selects a subset of OGs. Reused species and
linked loci remain correlated after family aggregation. The benchmark
tests the rules under known constructions. Its error counts do not
estimate biological error rates or establish a genome-wide mechanism.
