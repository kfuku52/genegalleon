# Does the sister retain the corresponding genes in the predicted copies?

The opt-in [phase inheritance reader](wgd-phase-inheritance.md) also
tests fine-scale retention order. A and B are the daughters of the focal
branch. S is its immediate sister clade. This comparison asks whether
held-out sister copy choices agree better with the frozen A/B phase at
the corresponding genes than after reversing the sister profile.

The inherited and residual contrasts link windows transitively through
all participating chromosomes. Rearrangements can leave just one such
component. The order test instead conditions on a local retention pattern,
couples its reversal along each **reference** chromosome and checks
sensitivity to every single physical chromosome. It requires a different
exchangeability assumption. It runs on every branch where possible,
regardless of the other results or the number of connected components.

## Run the reader

Use Python 3.10 or newer from the project root. Set `panel` to the
[original default, unshuffled linkage panel](wgd-phase-inheritance.md#run-from-the-project-root).
Use a fresh output directory.

```sh
work=$(mktemp -d)
python3 workflow/support/wgd_phase_inheritance.py --panel "$panel" --out "$work/phase" --seed 17 --permutations 199
```

There is no extra switch, input or upstream workflow step. The reader
validates and replays the linkage producer as before. The new fields
in `branches.tsv` and `regions.tsv` start with `order_`. Use the same
Python version, input files, code and arguments for replay.

## Freeze one comparison per window

1. Keep the producer's daughters, reference, training windows and the
   structural-history reader's scored A/B phases, including its exclusions
   for uncertain assignments. Use the existing binary-parent rule to
   identify S. Project **all** available sister taxa except the reference
   onto those same windows using only training placements.
2. Consider a pair of distinct scored phases present together in one
   species of A and one of B. Consider each pair of projected blocks in
   one species of S. All three pairs must independently pass the existing
   homolog check, with different physical chromosomes and either two
   shared training OGs or at least four alternating runs of exclusive
   training OGs in reference order. Never join pieces or pool single
   tracks across taxa. A third incompatible piece cannot veto a valid pair.
3. Intersect the six reference spans bounded by the start coordinates
   of each block's first and last training anchors. A gene in that span must
   also lie entirely inside its own projected block and belong to this
   reference window. Each block records binary OG presence. Repeated
   members in the same block add no votes.
4. In each pair, score retention only on the first copy as +1 and only
   on the second as −1. Absence on both or presence on both gives zero.
   Order A and B by the same frozen phase indices and S by physical copy
   ID. With signs `a, b, s` use `f = sign(a + b)`. Keep an OG only
   when `f` and `s` are both nonzero. A missing or uninformative
   daughter can abstain at an individual gene. Opposite A/B choices
   cancel and two agreeing daughters still supply one vote. Sort by
   reference start and omit tied starts.
5. For the resulting training list of length `n`, write `j = n + 1 − i`
   using one-based indices. Predict the orientation using the signed margin

   ```text
   M = sum_i f[i] × (s[i] + s[j]) / 2
   ```

   This averages the two training orders. Only positions having the
   same sister sign at both ends of a mirror pair contribute to M.
   Reversing that training profile cannot change the margin. This avoids
   selecting the direction from the same kind of order difference that
   will be tested. A copy preference can help predict the direction.
   It provides no held-out evidence by itself.
6. Require a nonzero sign from each daughter somewhere in the comparable
   training list and a nonzero M. Maximize, in sequence, `abs(M)`, `n` and the smallest
   number of distinct in-span training anchors on any of the six blocks.
   Withhold tied best comparisons. Use `d = sign(M)` for the unique
   winner. The chosen taxa may differ between windows. They can also
   differ from the original branch-wide `sister_taxon`. There is no
   retry when held-out evidence is missing or adverse.

The projection, choice, orientation and span never use test genes, branch
IDs, prior assessments, p-values or benchmark labels. The search across
species and phase pairs yields at most one comparison per window.

## Compare the held-out orders

Reapply step 4 to **held-out** OGs on the frozen blocks and span.
The single-copy reference assigns an OG to at most one window per branch.
The order is the reference order of comparable loci, with gaps omitted.
Keep the focal vector fixed. Reverse the complete sequence of sister
signs as one unit. Count agreements in each order.

```text
observed = count_i(d × f[i] = s[i])
reversed = count_i(d × f[i] = s[n + 1 − i])
score    = observed − reversed
```

This reversal preserves the two sister copy counts, adjacency in the
comparable list and run lengths up to reflection. It preserves neither
physical gap lengths nor the location of an asymmetric gradient.
Uniform preference on either side cancels. For example, with `d = +1`
and both profiles `++−++−`, the two counts are 6 and 2. Reversing S
changes +4 to −4 with the same four positive and two negative choices.
A and B can supply disjoint sets of these six observations.

Require both signs in each daughter's own comparable observations. This
excludes a pooled switch caused solely by alternating coverage of two
opposite constant preferences. Only mirror pairs where **both** focal
and sister signs change between ends can contribute a net difference.
Require each daughter to have an observation in at least one such pair.
Keep all nonzero eligible scores, including negative ones. These
eligibility checks are unchanged by reversal.

## Randomization and chromosome deletions

Sum the informative window differences on each reference chromosome.
Reverse all its windows together, giving one sign flip of that sum.
The null assumes that, conditional on the training choices, spans,
observable loci, frozen focal data and unordered alternatives for each
chromosome, all combinations of these joint reversals are equally likely.
No OG or individual window receives an independent shuffle.

Compute the inclusive upper tail of the observed total. Repeat after
deleting each distinct `[species, chromosome]` on the reference or
any of the six participating tracks. A deletion discards **every**
affected window, even if only one block touches the chromosome.
Recompute the reference sums from the remaining windows, without
rematching. A deletion can uncover a nonzero sum on a previously
cancelled reference chromosome. Shared chromosomes can connect many
windows transitively without forcing their deletion as a single group.

For each comparison, let `k` count the nonzero reference sums and
`G = 2^k`. Zero sums have no effect on the tail. When `k ≤ 16` or
`G ≤ permutations + 1`, count all assignments exactly by accumulating
subset-sum multiplicities. A flip set ties or beats the observed total
exactly when the original scores of the chromosomes chosen to flip
sum to zero or less. Otherwise
use independent seeded fair flips per reference chromosome and draw.
Reuse flips across deletions, including partial chromosome sums. The
sampled tail is `(1 + exceedances including ties) / (1 + permutations)`.

`order_p` is the **largest** tail over the full comparison and every
deletion. `order_p_floor` is the largest of their attainable lower
bounds, `1/G` for exact calculations or `1/(1 + permutations)` for
sampling. A panel floor above 0.05 precludes support at this resolution.
More draws cannot create additional reference chromosomes. Withhold
calibration if there is no informative contrast, all reference sums
cancel or one chromosome deletion removes all remaining variation.

Reserve **one test per internal branch in the supplied non-root
hierarchy**, counting every clade with more than one taxon even when
unresolved, untrained or missing data. Multiply the tail and floor by
`order_tests` and cap at one. `order_supported` requires a positive
full score, a positive score after every deletion and `order_panel_p ≤ 0.05`.
This Bonferroni family is separate from `phase_tests` and `claim_tests`.
The three families do not provide a joint error guarantee for picking
whichever analysis succeeds. Plan any additional panels or analyses
separately.

For example, with 12 internal branches an exact comparison left with
seven nonzero chromosome sums has an adjusted floor of 12/128 = 0.09375.
Eight give 12/256 = 0.046875. All omissions must have sufficient
resolution. A sampled comparison in that panel needs at least 239
draws even to attain 0.05. Set the draw count before seeing any results.

## Audit the result

Read tab-separated fields first, then parse the indicated JSON. `NA`
means unavailable. Join the two output tables on `branch_id`. To match
windows to the producer's region table, use both `branch_id` and `region_id`.

* In `regions.tsv`, `order_phases` and `order_span` give the frozen
  phase pair and reference bounds. `order_tracks` lists six
  `[daughter or sister index, species, chromosome, copy ID]` records
  in A, B, S order (indices 0, 1, 2). `order_train_ogs`, `order_margin`
  and `order_direction` give n, M and d. Empty choices have direction
  zero. `order_comparable` and `order_profile` give the held-out count
  and ordered `[OG, a, b, s]` records. `order_observed`, `order_reversed`
  and `order_score` give the two counts and their eligible difference.
  `order_og_count` and `order_ogs` count and list comparable OGs in
  informative windows only, including positions unchanged by reversal.
  `order_reason` identifies failed projection, homology, prediction,
  bilateral variation or reversal checks.
* In `branches.tsv`, `order_region_counts` counts each reason.
  `order_trained_regions` and `order_regions` distinguish predictions
  from informative comparisons. Among the latter, `order_ogs` is the
  union of `order_a_ogs` and `order_b_ogs` by count, subtracting their
  overlap `order_joint_ogs`. `order_chromosome_scores` maps reference
  chromosomes to their sums. `order_chromosomes` counts those keys,
  `order_effective_chromosomes` counts nonzero sums and
  `order_positive_chromosomes` counts positive sums.
* `order_score` gives the total. `order_deletions` counts distinct
  physical deletions. `order_min_chromosomes` and
  `order_min_remaining_score` report the fewest nonzero sums and the
  weakest total left after one deletion. `order_concentrated` flags
  variation lost to a single deletion. `order_full_p` is the untrimmed
  tail. `order_worst_drop` identifies one deletion attaining the largest
  tail, or `NA` when the full tail attains it or testing is unavailable.
  `order_eligible` requires a defined robust tail. Check `order_reason`,
  `order_calibration` (`exact`, `sampled` or `mixed`), `order_panel_floor`
  and `order_panel_p` before interpreting the support flag.
* `order_context` records `phase_and_order`, `order_only`, `phase_only`
  or `neither_supported` using the existing historical `phase_supported`
  and the separate `order_supported` flags. Read the historical `phase_p`,
  `phase_panel_p` and original `classification` alongside these results.
  They remain unchanged.

The test concerns correspondence in observable retention only. A
positive result can also arise from common positional selection, shared
segmental duplications, annotation artifacts or directional trends.
Interleaved training and test loci can share long runs of loss. Symmetric
training does not guarantee conditional reversal exchangeability.
Rearrangements can leave dependencies across reference chromosomes,
including several chromosomes acting together. Single deletions check
concentration and cannot restore independence. Sparse observations,
palindromic profiles, ties and lost copies can eliminate power. A negative
or unavailable result cannot establish independent origins or localize a
duplication. Never combine these p-values, count extra WGDs or use this
test to change an earlier call.

## Offline benchmark

```sh
work=$(mktemp -d)
python3 workflow/tests/benchmark_wgd_phase_order.py --out "$work/order" --seed 17 --replicates 3 --permutations 199
```

The benchmark generates a fresh hierarchy, OG table and sorted BED files
per replicate. It runs the real default linkage producer and the full
reader, then removes the temporary inputs. Only the generator and
subsequent summaries know the scenarios. The hierarchy `((a,b),(s,r))`
has two internal branches below the root. The single-copy genome `r`
is designed to serve as the producer's reference for the focal clade
`(a,b)`, leaving `s` as the sister witness. The producer makes its
usual reference choice. Check `outgroup` in the replicate table.

Each of twelve reference chromosomes has two 48-gene segments with
interleaved training and test IDs.
Both copies retain boundary anchors. Staggered joins of three segments
in A, B and S connect windows across the reference genome. The other
arms are chromosome-specific. Copy labels and orientations vary, with
occasional retention turnover and tandem genes.

| Scenario | Comparison |
| --- | --- |
| `shared_rearranged` | Shared ancestral choices with transitive chromosome links. Inspect `inherited_clusters` and `order_chromosomes` together. |
| `shared_fragments` | Add two incompatible sister edge pieces per window. |
| `shared_sparse` | Also omit a rotating member of A, B, S at interior loci so informative triple hits are absent. |
| `shared_runs` | Shared spatially correlated copy choices. |
| `independent_sister`, `independent_fragments` | Independent sister choices, without and with the extra pieces. |
| `independent_bias` | Independent choices with the same persistent preference for one copy in each lineage. |
| `independent_runs` | Separate spatial processes in the focal lineage and S. Each step keeps the previous state with probability 0.78 and otherwise redraws. |
| `concentrated_sister`, `single_sister` | A single fused sister chromosome participating throughout, or just one observable sister track. |

`replicates.tsv` records the scenario, replicate, data seed, separate
permutation seed, simulation parameters and complete focal branch metrics.
`summary.tsv` reports historical and new calls, single-cluster counts,
mean coverage, defined tests, resolution limits, joint support, false
positives for independent controls and order call rates with Wilson 95%
intervals over **all** replicates. Untestable panels contribute no calls.
Inspect the usable denominators before interpreting a low rate. The
simulations exercise specific assumptions and failure modes. They cannot
establish calibration for an empirical panel.
