# Is copy retention associated with the sister in both daughters?

This **experimental standalone diagnostic (version 2)** considers a focal
clade with daughters A and B and an immediate sister S. It tests whether
held-out copy choices in A and S, and separately in B and S, are more
strongly associated in reference order than after reflection. It also
requires the original A/B and parent evidence. It makes no WGD calls
and leaves the primary model, thresholds and outputs unchanged.

Nearby training and test genes can share a persistent copy preference.
Choosing a cross-lineage orientation on training genes can then induce
apparent agreement even between independent lineages. The new A/S and
B/S comparisons never align copies across species. Either species can
exchange the names of its two tracks without changing the score.

A/S and B/S can use different windows, sister species and orthogroups
(OGs). Unlike the [conditional order test](wgd-phase-order.md), they
need no joint A/B/S placement. Support concerns **association**. It
does not establish that the two comparisons involve the same ancestral
copies, that the copies are the same age, or that one event explains them.

## Run offline

Use Python 3.12 with the standard library from the project root. The
following example creates a small synthetic panel. For an existing panel,
set `panel` to its directory and omit the generation step. Use a fresh
output directory for each command.

```sh
work=$(mktemp -d)
panel="$work/panel"
python3 - "$panel" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, "workflow/tests")
from benchmark_wgd_phase_inheritance import generate
generate(Path(sys.argv[1]), "ancestor_only", 17)
PY
python3 workflow/support/wgd_sister_projections.py --panel "$panel" --out "$work/projections" --seed 17 --permutations 199
python3 workflow/tests/benchmark_wgd_sister_projections.py --out "$work/benchmark" --seed 17 --permutations 199 --replicates 3
python3 -m unittest discover -s workflow/tests -p 'test_wgd_sister_projections.py'
```

The defaults are seed 17, 199 draws and three benchmark panels per
scenario. Draw and replicate counts must be positive integers. Set them
before examining outcomes. Both scripts support `--help`.

Use the original [ancestral linkage panel](wgd-ancestral-linkage.md)
with `hierarchy_branches.tsv`, `MCL_Orthogroups.tsv`, `bed/SPECIES.bed`
where present, and the default, unshuffled producer's `branches.tsv`,
`regions.tsv` and `linkage.tsv`. No prior diagnostic output is needed.
The [phase-inheritance reader](wgd-phase-inheritance.md) replays the
producer, including missing BEDs and training-only reference selection.
The structural-history projection code checks the physical intervals,
anchor and hit counts and individual linkage records against the genes.
Inconsistent inputs fail before the output directory is created.

## Freeze the physical comparisons

1. Require an exact binary split of the focal branch and of its smallest
   enclosing **explicit non-root** clade P. An implicit root, unresolved
   split or unavailable reference cannot be replaced by a larger clade
   or another reference. The two new comparisons always use P's recorded
   outgroup outside P. The historical A/B test keeps its own reference,
   even if that species is in S.
2. Keep the producer's split of OGs. The first byte of the SHA-256 digest
   of the UTF-8 OG identifier is below 128 for training. Preserve the
   original training windows and projections (target 24 anchors, minimum
   three, gap eight). P's reference choice can depend on the whole
   focal clade's training coverage.
3. For A/S, group the parent window's physical blocks by species in A
   and S. Repeat with B and S. Use no historical labels, cross-species
   alignment, test memberships or other daughter in either fit. Within
   each species keep every pair passing `wgd_multiway.homologs`. This
   requires distinct chromosomes and either two shared training anchors
   or four alternating runs of exclusive anchors, at minimum.
4. Combine each daughter homolog pair with every sister homolog pair.
   For each of the four tracks take the range of reference starts of its
   actual training anchors. Require a positive-width intersection. The
   two species need no common training OG or directional match.

## Contrast the two orders

Within each four-track comparison take held-out, single-copy reference
OGs in that inclusive intersection, ordered by reference start. Exclude
tied starts. Each OG must be observed on **exactly one of the two tracks
in each species**. A tandem repeat on one track counts once. Absence
from both tracks, including unplaced genes, and presence on both tracks
abstain. Encode the first track as 1 and the second as 0 separately in
each species. Track order serves only to make the audit reproducible.

For the resulting binary profiles `x` and `y` of length `n`, require
variation on both sides on this same list. Let `a = sum(x)`, `b = sum(y)`
and `k = sum(x[i] * y[i])`. The association is `n` times squared Pearson
correlation.

```text
Q(x,y)   = n * (n*k - a*b)^2 / (a*(n-a)*b*(n-b))
contrast = Q(x,y) - Q(x,reverse(y))
```

Reverse the entire sister profile on the comparable OGs. Its marginal
counts, runs and autocorrelation in list order are preserved up to
reflection. Physical gaps and directional trends can change. For example,
`001001` on both sides gives 6 versus 1.5, a score of +4.5. Complementing
either profile leaves both numbers unchanged. Reversing the sister gives
−4.5. With two variable observations the two orders always tie.

For each order, average over **all** variable contrasts within a species
pair, then equally over informative species pairs in the window. Include
negative differences and ties. Extra homologs do not give a species pair
extra weight. Round each window mean to the nearest 10⁻¹⁰, subtract the
reversed mean from the observed mean and use integer units thereafter.
Count contributing OGs by union within the window. Repeated observations
of an OG across pairs are dependent.

## One trimmed statistic per assay

For each reference chromosome `c`, sum its signed scores into `F[c]`.
Give every contributing window a set of physical keys
`[species, chromosome]` containing its reference and all the participating
daughter and sister blocks. For every key `d`, let `L[d,c]` be the sum
on `c` from windows touching `d`. Count a window once per key, even when
several pairs touch it. Include an empty deletion with all losses zero.
There is no rematching or partial reweighting after a deletion.

```text
R(d,z) = sum_c z[c] (F[c] - L[d,c])
T(z)   = min_d R(d,z)
       = sum_c z[c] F[c] - max_d sum_c z[c] L[d,c].
```

The observed signs are all +1. Calibration requires **conditional joint
reversal symmetry**. Given training and ascertainment, the observable
OG lists, daughter profiles and each chromosome's pair of possible joint
sister orders, either order must be equally likely, independently across
reference chromosomes. One sign reverses every sister profile on that
reference chromosome together, across all windows, species and homologs.
Different OG lists can make this operation unlike any single physical
rearrangement. Each draw recomputes the entire minimum. A reference sum
can cancel to zero and still matter after a physical deletion.

Use all `k` reference chromosomes with a nonzero full or deletion term.
For `2^k <= max(65536, permutations + 1)`, enumerate all sign vectors
and count the fraction with `T(z) >= T(observed)`. Gray order allows
updating one column at a time. Otherwise take `M = permutations` draws
with replacement, seeded per reference species and chromosome. Reuse a
chromosome's sampled flips across omissions and both assays. The tail is
`(1 + number tying or exceeding the observed minimum) / (M + 1)`.
The respective resolution bounds are `1/2^k` and `1/(M+1)`. Ties can
raise the smallest attainable tail.

Withhold an assay if it has no variable profiles, every reference sum
cancels, or a single physical deletion leaves no nonzero chromosome sum.
Otherwise retain the calibrated tail even for negative outcomes.
Support requires a positive full total and **every** remaining total
positive in both assays. The empty deletion makes this equivalent to
both observed minima being strictly positive.

This tests a **global null using a trimmed statistic**. It does not
establish significance after every possible deletion. For instance,
six equal positive scores on six separate chromosomes with no other
shared keys have a unique maximum of the trimmed statistic, giving
1/64. A separate test on five chromosomes would have a floor of 1/32.

## Conjunction and interpretation

The historical components use `wgd_phase_inheritance.raw_phase` verbatim
at the requested seed and draw count. They are the unadjusted
[structural-history](wgd-structural-history.md) `robust_p` tails on the
focal and parent branches. Each needs at least two informative reference
chromosomes and must pass the existing physical concentration gate.
That gate rejects a species chromosome shared by all regions with a
likelihood ratio above one. The new comparisons are computed even when
a historical component cannot support the conjunction.

```text
p       = max(as_p, bs_p, focal_p, parent_p)
panel_p = min(1, tests × p)
```

This intersection-union test requires all four components. A missing or
concentrated component withholds the joint test. Bonferroni `tests`
counts **all** non-root branches with more than one taxon, including
unresolved branches and those without a usable parent. The floor follows
the same maximum and correction, with `1/(M+1)` for each historical
component. Support also requires `panel_p <= 0.05`. These corrections
allow dependence among valid component tests and between branches.
Other diagnostics and repeated analyses have separate multiplicity costs.

Label invariance removes the choice of orientation. It cannot guarantee
reversal symmetry. Spatial runs extending from training into test genes,
directional gradients, correlated loss or missingness, assembly errors
and linkage between reference chromosomes can violate it. Ascertainment
through reference selection, projected spans, training homology and
exclusive occupancy may itself favor one order. Deletion and multiplicity
correction cannot repair this. Parallel changes and serial events can
also produce association. Sparse or constant profiles can hide sharing.

## Audit the output

`branches.tsv` follows the input hierarchy, including tips and unavailable
branches. Missing numeric results are `NA`. `supported` is always 0 or 1.

| Columns | Reading |
| --- | --- |
| `branch_id`, `daughter_a`, `daughter_b`, `parent_id`, `sister_id` | The focal split and its immediate context |
| `focal_*`, `parent_*` | Original outgroup, status, distribution gate, region, chromosome and OG counts, concentration flag, signed score, tail and floor |
| `as_*`, `bs_*` | Separate results as described below |
| `status`, `reason` | Availability or positivity decision and blocking components. When calibrated, the reason identifies the largest tail, including ties |
| `eligible`, `p`, `panel_p`, `p_floor`, `panel_floor`, `tests` | Joint test availability, raw and adjusted tails, their resolution bounds and the family size |

Each assay reports `trained_regions`, `regions` with a variable profile
(including reversal ties), distinct `ogs`, `region_counts` by outcome,
and `chromosomes` with their signed `chromosome_scores`.
`effective_chromosomes` counts nonzero full sums, `min_chromosomes` the
fewest remaining nonzero sums, and `flip_chromosomes` the dimension of
the sign test. `deletions` counts distinct physical keys.
`score` is the full signed total, `min_remaining_score` the tested
statistic and `worst_drop` one minimizing key, or `NA` when no deletion
lowers the total. Check `reason`, `concentrated`, `eligible`,
`calibration`, `p` and `p_floor` before interpreting the result.
A tested branch can have insufficient resolution or no support.

`regions.tsv` has a row for each parent window in each attempted assay.
Branches without a usable split or reference have no such windows.
Join on `branch_id`, `assay` and `region_id`. Use `parent_id` and
`region_id` to find the source projection. Structured fields use JSON.

- `assignments` lists `[side, species, copy_id, chromosome, first, last]`
  for each projected track. Side 0 is the daughter, 1 the sister. The
  final two values bound the track's training starts on the reference.
- `profiles` records each comparison's two species, two ordered pairs of
  physical copy IDs (`tracks`), common `span`, `reason` and ordered
  `profile` rows `[OG, start, daughter_bit, sister_bit]`. Variable pairs
  include `observed`, `reversed` and their signed difference `score`.
- `mapping_status` and `reason` distinguish placement failures, inadequate
  observations, constants, ties and informative comparisons. The numeric
  `observed`, `reversed` and `score` columns are the window contributions.
  `physical` contains all deletion keys for a scored window. `ogs` and
  `og_count` give its ordered union of contributing families.

## Generated controls

The benchmark runs the real linkage producer, reader and diagnostic.
It uses every scenario from
[`benchmark_wgd_phase_inheritance.generate`](../workflow/tests/benchmark_wgd_phase_inheritance.py),
including older-only, serial, parallel, loss, independent, missing and
concentration controls. The simulation seed for zero-based replicate
`i` is `random.Random(repr((master_seed, scenario, i))).getrandbits(63)`.
The analysis seed uses the same operation on `(simulation_seed, "permutations")`.
Increasing the replicate count preserves earlier panels.

Six additional scenarios use the [spatial generator](../workflow/tests/benchmark_wgd_phase_order.py)
with an explicit parent and an outside reference. They include independent
biased preference (0.76), independent and shared runs (persistence 0.78),
and two panels with four sampled taxa on one daughter versus one on the
other. The three additional taxa inherit that daughter's records with
independent track loss (0.15) and further gene loss (0.20). The independent
unbalanced case also has biased retention. In `shared_disjoint`, entire
tracts cycle among A with one sister species, B with the other sister
species, and A with B. No training window can place all three clades.

`replicates.tsv` records the scenario, both seeds, planted history,
simulation parameters and complete focal metrics. `summary.tsv` gives
testable and supported counts, counts limited by resolution, average
coverage, statuses, and support rates with 95% Wilson intervals across
**all** replicates. False positives use scenarios without planted
sharing. Missing-data and concentration controls with an underlying
shared history are checks of abstention. These simulations describe
power and sensitivity to assumption violations under specific generators.

### Persistent runs

Replay just the two run controls with Python 3.12 from the project root.

```sh
python3 - <<'PY'
import sys
sys.path.insert(0, "workflow/tests")
from benchmark_wgd_sister_projections import replicate, summarize
for name in ("independent_runs", "shared_runs"):
    print(summarize([replicate(name, 23, i, 199) for i in range(20)]))
PY
```

With Python 3.12.15, master seed 23 and 199 draws, all 20 panels per
scenario were testable. The diagnostic supported **0/20** independent
runs and **20/20** shared runs. The respective 95% Wilson intervals
for support are 0–16.1% and 83.9–100%. This small synthetic check cannot
establish general error control or power.

For the same persistence with four species sampled in one daughter,
use `independent_runs_unbalanced` and `shared_runs_unbalanced` in the
loop. These optional controls leave the default benchmark grid unchanged.
