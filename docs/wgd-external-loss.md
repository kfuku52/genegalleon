# Sensitivity of shared quartets to external loss

This opt-in Python 3.12 standard-library diagnostic asks how often an observed
quartet would keep or change its timing state if some of its **observed external
tips** disappeared. Every result is conditional on the observed gene tree and
survival of the selected four genes. There is no change to the workflow.

## Run

From the repository root, supply the same panel, raw self anchors and tree ZIP
as for [shared quartets](wgd-shared-quartets.md#run). Replace `NEW` with a
directory that does not exist.

~~~sh
python workflow/support/wgd_external_loss.py --panel DIR --anchors DIR --gene-trees ZIP --retentions 1,0.9,0.75,0.5 --out NEW
~~~

`--retentions` takes a nonempty comma-separated list of distinct finite
probabilities in [0,1]. The order is preserved. Bounds are checked before
conversion to Python floats. Uniqueness and calculations use those floats.
The shared readers validate the panel and ZIP inventory. Only trees needed
for a comparison are parsed, once per orthogroup (OG), across all branches,
units and probabilities. The shared `new_output` helper stages both TSVs
privately during validation and creates the output directory exclusively.
Existing paths, including symlinks, are refused. Use a filesystem supporting
hard links. The two file links are separate operations.

## What stays fixed

The [physical-pair rules](wgd-shared-quartets.md#candidate-quartets) select
one unique directly linked pair per eligible species and OG, including when
there are additional copies. For each branch with two daughters, compare
every eligible species in one daughter with every eligible species in the
other for that OG. Keep the selected quartet Q fixed. Ignore all other
genes descended from the focal branch. The original topology, state,
split flags and preferred witness come directly from the shared scorer.

Only a cross topology with a resolved species-tree parent supplies dropout
evidence. Missing trees or selected copies, same-species splits, unresolved
quartets and unresolved parents stay in the original counts. For an eligible
cross, take **all** observed tree tips belonging to the sister clade S and
all observed tips outside the parent O. They need no BED or anchor. Either
set may be empty, even both. Membership alone supplies no tips.

At each p, retain each external gene independently with probability p in
the `gene` design. In the separate `species` design, retain each external
species independently with probability p, keeping or dropping all its
observed genes together. Pruning preserves displayed splits, with no
resolution of polytomies, replacement copies, reselection of pairs or tree
re-estimation. The program evaluates probabilities analytically.

## Reading the files

### pairs.tsv

There is one row per original comparison, independent of the retention
grid. Rows sort by `og_id`, `branch_id`, `species_a`, `species_b`. Those
four fields also identify the corresponding shared-quartet row. The four
`*_gene` columns identify the fixed copies. `missing_genes` lists selected
copies missing from a present tree. `topology`, `state`, `b_with_a1`,
the three split indicators and the four witness fields describe the original
observation, including the shared preference for a physical sister witness.

The remaining fields are `NA` for ineligible comparisons. For eligible ones
the following counts suffice for any retention grid.

| Fields | Meaning |
| --- | --- |
| `n_sister_genes`, `n_outside_genes`, `n_sister_species`, `n_outside_species` | All sampled S and O units, including any that could never remain in a focal configuration. |
| `witness_species_count` | Number of S species occupying at least two central positions, including sequence-only witnesses. |
| `min_gene_removals`, `min_species_removals` | Fewest external units whose loss can give a focal configuration. Zero means already focal. `NA` means impossible in that design. |
| `components` | Sorted JSON array with one `[S genes,O genes,S species,O species]` per interior offshoot containing genes of both groups. A species contributes only if **all** its observed genes lie there. |
| `position_groups` | Sorted JSON array with one list of positive position sizes per witnessing S species. Sizes within each list are sorted. Single-position species contribute no witness probability and are omitted. |

Equal entries in either array represent separate components or species.
Keep multiplicities. An empty array means zero contributors.

### branches.tsv

Each nonroot branch has one row per `unit` and `p`, including tips, unresolved
branches and branches without candidates. Rows sort by branch ID, then
`gene` before `species`, then input p order. Join on `branch_id` to inspect
the contributing comparisons. Parent ID is blank for an implicit root.
The clade, status, possible-pair, sampled species, family and original
[quartet counts](wgd-shared-quartets.md#reading-the-tsvs) follow the shared
report. `missing_beds`, `missing_anchors` and `empty_anchors` list panel-wide
coverage gaps. `invalid_arms` and `ambiguous_pairs` count exclusions among
descendant species.

* `quartets` counts all original opportunities, including `untested`.
  `eligible` equals `cross - unresolved_parent`. Among these comparisons,
  `sister_present`, `outside_present` and `both_present` count original
  coverage. `focal_possible` counts finite minima for the row's unit.
* `expected_focal_retained`, `expected_new_focal_from_inherited` and
  `expected_new_focal_from_other` sum focal probabilities separately for
  originally focal, inherited and remaining eligible comparisons. Add
  the three columns for the total expected focal count.
* `expected_inherited_remaining` sums inherited probabilities. Deletion
  cannot create a new witness. `expected_so_coverage` sums probabilities
  of retaining at least one unit from each of S and O.

These are expected numbers of comparisons. The five expectations are
`NA` if there are no eligible comparisons. A numeric zero means the event
has zero calculated mass among eligible comparisons. At p = 0 all five
are zero where defined. At p = 1 they equal the original focal count,
zero, zero, inherited count and `both_present`. Both designs are checked
against each eligible original observation at p = 1 even if the requested
grid omits it.

## Derivation and recomputation

Let q = 1 − p, and let Ns and No be the total S and O counts for the
chosen unit. Use q^0 = 1 including when q = 0. Coverage has probability
`(1 - q^Ns) (1 - q^No)` by independence between groups.

### Inherited

Let X be the cross pair containing a1 and Y the other pair. The central
path C consists of all `two_by_two` edges separating X from Y. Each tip
g has position `(path[g] XOR path[a1]) & C`, including either endpoint.
Two tips have different positions exactly when some central edge separates
them. Thus a witness survives exactly when a single S species retains genes
at two or more positions. O may be absent.

For one list of position sizes n_k with sum n, no witness means no surviving
genes or genes surviving at exactly one position. The gene-design probability
of that event is

~~~text
D = q^n + sum_k q^(n - n_k) (1 - q^n_k)
P(inherited) = 1 - product_over_species D
~~~

For numerical stability the implementation sums the disjoint events in
which a species is the first to witness. Within that species, if the first
occupied position k has b genes before it and a after it, its term is
`q^b (1 - q^n_k) (1 - q^a)`. Multiply by the product of D for preceding
species. This preserves small probabilities even when D rounds to one.
In the species design use `1 - q^w` for w witnessing species. The code
uses `log1p` and `expm1` at small p and direct powers near one. As with
any binary floating-point calculation, extremely small products can
underflow.

### Focal

The [three required splits](wgd-shared-quartets.md#root-free-edge-evidence)
isolate X, Y and Q from their respective complements. Isolating Q requires
all surviving external tips to be in one offshoot of the quartet subtree.
Isolating X and Y places that offshoot strictly inside C, excluding both
endpoints. Distinct branches at the same polytomy share a position but
remain separate offshoots.

For each external gene g, intersect `path[g] XOR path[x]` over all four
quartet tips x. The common path runs between g and its attachment to the
quartet subtree. Group tips by the first edge from the attachment. Below
the quartet's most recent common ancestor, parent-first edge numbering
makes this the lowest set bit. For a rootward attachment, it is the deepest
edge common to the four quartet paths. The resulting grouping is invariant
to the Newick root.

Take s and o from a component's gene or whole-species counts. Only terms
with s and o both positive qualify. Every unit outside must disappear and
each group inside must retain at least one unit. These events are disjoint
across offshoots, giving

~~~text
P(focal) = sum_components q^(Ns + No - s - o) (1 - q^s) (1 - q^o)
minimum removals = min_components (Ns + No - s - o)
~~~

For example, suppose S has two genes of one species at distinct positions,
one in an interior offshoot with the only O gene and one at an endpoint.
The original state is inherited. The counts are `[[1,1,0,1]]` for components
and `[[1,1]]` for positions. Gene retention gives focal probability
`q p^2` and inherited probability `p^2`. With whole species the same
quartet can never be focal, and its inherited probability is p.

## Limits

Summing marginal probabilities requires no independence between comparisons.
Shared species, genes and OGs can create dependence. The report describes
sensitivity under the two specified masks only. It cannot reconstruct
historical missingness, estimate a WGD probability or error rate, or assign
significance. It applies no decision threshold.
