# Is focal copy phase shared with the sister clade?

The [structural-history test](wgd-structural-history.md) can detect the
same retained copy correspondence on a stem and again between its descendants.
This optional diagnostic asks two further questions for a focal branch with
daughters A and B and immediate sister S.

1. **Inherited phase.** Do held-out genes retained in the same A/B phase
   agree with the predicted sister copy? If so, a correspondence that predates
   the split from S is plausible.
2. **Residual phase.** Within one predicted sister copy, do two or more
   descendant phases still distinguish the same held-out genes in A and B?
   This can reveal a second level of shared organization, including when
   only one older copy multiplied.

Both signals can coexist. Either can be unobservable. Evidence concerns
copy-specific retention in the sampled tracts. The method cannot prove WGD,
place an event on a unique branch, count events, or date them. It leaves
GeneGalleon's existing inference, outputs and defaults unchanged.

The same command also reports a [conditional order test](wgd-phase-order.md).
It asks whether held-out sister retention agrees more closely with the
frozen daughter phases at the corresponding genes than in reverse order.
It can use different genes from the two daughters and a homologous pair
among additional sister fragments. Its `order_*` columns follow the existing
columns in each table. The original two contrasts, adjustment and branch
classification below keep their definitions.

## Run from the project root

Use Python 3.10 or newer with the standard library. Set `panel` to an existing
[ancestral linkage](wgd-ancestral-linkage.md) panel. Use fresh output paths.

```sh
work=$(mktemp -d)
python3 workflow/support/wgd_phase_inheritance.py --panel "$panel" --out "$work/phase" --seed 17 --permutations 199
python3 workflow/tests/benchmark_wgd_phase_inheritance.py --out "$work/benchmark" --seed 17 --replicates 3 --permutations 199
```

Both commands have `--help`. The examples show the defaults. Counts must be
positive integers. Preserve the inputs, code, arguments and Python version
for replay. The benchmark generates all its own inputs offline.

The panel contains the original non-root `hierarchy_branches.tsv`,
`MCL_Orthogroups.tsv`, sorted `bed/SPECIES.bed` files where available, and
the original producer's `branches.tsv`, `regions.tsv` and `linkage.tsv`.
Use default, unshuffled producer tables (24 training anchors per target
window, minimum three, gap eight). No prior structural-history output is
needed. The reader validates the hierarchy and joins, replays the producer
to check the reference choice, summary and region fields, and reconciles
every projection, anchor count, hit count and linkage record with the
original genes and roles. Missing BEDs must match the producer manifest.
Regenerate the tables after changing inputs. Agreement with the tables
cannot detect changes to unused data.

## Preserve the original comparison

The reader uses the original daughters, reference, windows, multi-species
assignment, margins and scored phases. An OG is assigned to training when
the first byte of the SHA-256 digest of its UTF-8 identifier is below 128.
Discovery and sister selection use only training OGs. Held-out assignments
never change the matches. Hierarchy labels, branch ages, producer p-values
and parent test results play no role in selecting or scoring contrasts.

Here **`phase_p` is the structural-history `robust_p`**, the chromosome-trimmed
mixture tail. The earlier reader also has a descriptive score tail named
`phase_p`. Use its `robust_p` for this comparison. With the same seed and
draw count, `phase_panel_p` reproduces its `panel_p`, including correction
over all branches with a defined robust test. The historical support gate
also requires two informative reference chromosomes and rejects concentration
on one species chromosome present in every positive-ratio window. Each new
test is computed independently of that gate.

## Establishing a comparison with S

Find the smallest enclosing hierarchy clade, using the full OG species list
as the implicit root for its immediate children. The maximal proper subclades
must partition this parent into exactly two children. An incomplete partition
or polytomy gives no unique sister. The focal split itself must satisfy the
producer's two-daughter rule. Tips and unavailable comparisons stay in the
branch table.

Exclude the focal reference from S. Its defining single-copy windows cannot
also serve as an independent observation of sister multiplicity. If there
are other sister taxa with training placements, project each with the
producer's training-only algorithm onto the **same focal reference**.
For inheritance and residual phase, choose one taxon for the whole
branch, maximizing in order

1. distinct reference chromosomes with comparable multi-track windows,
2. number of those windows,
3. distinct reference chromosomes with any projected tract,
4. number of projected windows, and
5. summed counts of distinct projected training OGs per window.

Break ties by ascending species ID. Never retry after looking at held-out
evidence. The representative can have its own duplications or losses.
The test measures sharing with that taxon, with no claim of consensus
across S.

Comparable blocks within a species must be pairwise on different physical
chromosomes with at least two shared training anchors or four alternating
runs of exclusive anchors in reference order. This reuses the structural
homology check. An incompatible set of sister tracts is withheld. Missing
tracts provide no retention vector. A single projected track may reflect
ancestral single copy, subsequent loss, fragmentation or missing placements.
It supplies neither test. Pooling single tracks from different species
cannot create a contrast.

### Map frozen phases using training retention

Use the physically comparable scored phases in each focal species. For any
set of compared blocks in one species, restrict OGs to the intersection of
the blocks' reference spans, from their leftmost to rightmost training anchor.
Only genes fully inside their projected interval and assigned to this
reference window can contribute. Use binary presence per block.

For a focal phase i retaining an OG in a species, let p be the fraction of
that species' observed focal phases retaining it. Let q be the corresponding
fraction across sister tracks. Add

```text
(1 - p) × (presence on sister track j - q)
```

to the score for i mapping to j. Sum over training OGs and average over
species observing i, separately in A and B. Constant retention and missing
families add zero. Accept only a unique positive winner that agrees between
daughters. Numerical ties within 1e-12 are withheld. Different phases may
map to the same track. There is no forced match for a missing copy.

For each comparison iteratively drop species lacking a physical contrast
and phases without representation on both sides. Require at least two
distinct mapped sister classes contrasted within species on both sides.
For residual testing require all projected sister tracks to have mapped
descendants, then apply the physical and bilateral rules again **within**
each candidate class. Require a private training anchor for each proposed
subphase. The same OG must occur on the assigned sister track and on that
subphase in both A and B, with no hit on another compared subphase of
that class in any eligible species. It can also occur on a different older
track. The between-track scores already determine the class.

This check addresses a specific ambiguity. If S lost a third older copy,
genes co-retained with one surviving copy can attract the unmatched focal
phase to that copy. Those shared genes alone cannot attest a second level
of phase. Remove subphases without private support and check bilateral
comparability again. The rule can lose sensitivity under rearrangement,
unequal coverage and extensive loss.

## Two held-out contrasts

**Inheritance.** In each focal species a test OG must occupy some but
not all observed sister classes. Split one unit equally among its occupied
classes, then equally among its hit phases in each class. Average the
resulting weights by daughter over the eligible species, with zero for
missing or constant information. For each frozen phase take the smaller
of the A and B weights. This requires positive agreement in the *same*
phase. Sum these minima by predicted sister track to form J.

For that OG let s be binary presence across the mapped sister tracks.
Add the dot product of J with s minus its mean, i.e.
`sum_j J[j] × (s[j] - mean(s))`. A missing or constant s contributes
nothing. The randomization permutes entire sister columns. Every A/B
agreement, disagreement, class size and proposed mapping stays fixed.
The null is exchangeability of the sister labels relative to that fixed
agreement, conditional on training and on the held-out profiles.

**Residual.** Keep S fixed. Within each class center a test OG's binary
presence over observed subphases in each focal species and scale to unit
length. Require the OG on the assigned sister tract and a variable profile
in at least one species per daughter. Require variation **across OGs** in
at least one species per daughter as well. A constant preference for one
surviving track cannot distinguish additional copies. This eligibility
rule is invariant to permuting the subphases. See `no_subphase_variation`
when joint observations cannot supply a variable comparison.

An OG eligible in m classes has weight 1/m in each. In each species take
the weighted mean vector over its observed, variable OG profiles in that
class. For each such profile use half its deviation from that mean to
remove copy preference and keep the norm at most one. Missing phases,
missing families and constant retention contribute zero throughout.
Average the deviations by daughter and sum weighted A/B dot products.
Permute B's columns together for all B species and OGs, only within each
predicted class. The null allows sharing of that older class and assumes
exchangeability of subphase labels within it.

The single-copy reference assigns each test OG to at most one window in a
branch. Multiple genes, additional species pairs, or simultaneous retention
in two ancestral classes cannot multiply its vote. Each test has its own
observable OG set. A family may inform both questions and several branches.
The two p-values are dependent. Neither is obtained by subtracting p-values
or selecting significant windows. A constant permutation score is uninformative.

### Linkage and multiplicity

For each test, link informative windows that share a reference chromosome
or a participating species chromosome, including transitive connections.
Each connected group is a cluster. This deliberately errs toward grouping
linked observations together. An assembly fusion can join many windows.
One cluster gives no calibrated test.

Use a uniform column permutation per cluster, stratum rank and matrix width
in each draw. Within a cluster, all windows with the same rank and width
share that permutation. For inheritance there is one stratum of mapped
sister copies, ordered by physical copy ID. For residuals, the stratum
rank is the sister track index and the columns follow frozen focal phase
order. Separate random streams use the seed, branch ID, test name, cluster
ID, rank and width. Within-window OGs never receive individual permutations.

Sum scores over windows. Calculate the upper tail for the full sum and
again after omitting each cluster in turn, dropping the same cluster in
the observed and randomized sums. For each sum the assignment count G
is the product of k! for every independent k-column permutation. Enumerate
the whole group if G is at most one plus the requested draw count, and
divide the number of scores at least as large as observed by G. Otherwise
use `(1 + exceedances) / (1 + permutations)`, including ties. Sampled
omissions reuse the full randomization. Report the **largest** tail
as `inherited_p` or `residual_p`. A supported result must have a positive
sum after any one omission. This protects against one chromosome driving
the call. No cluster is selected for a more favorable result.

For inheritance and residual phase, Bonferroni correction reserves **two tests per branch**
with a training opportunity for either contrast. This family includes
nested branches, branches failing the historical screen and branches with
uninformative test genes. It excludes branches without a training mapping.
Multiply each defined p by `claim_tests` and cap at one. The `*_p_floor`
is the largest of `1 / min(G, permutations + 1)` across the full sum and
omissions. Apply the same correction to get `*_panel_floor`. Ties can
make the true minimum larger. With five independent binary exchanges,
dropping one leaves at most 16 assignments, so even the raw tail cannot
fall below 1/16 regardless of the number of draws. Choose enough draws
before examining the results. The family for the
historical comparison remains separate. The order test reserves one
comparison per internal branch, including those without a training
opportunity. No order result enters `claim_tests` or `phase_tests`.
Additional panels, parameters
or exploratory analyses require their own multiplicity plan.

## Read the results

The two tab-separated files preserve the hierarchy order and the
producer's branch-local window IDs. `NA` means unavailable. Empty lists
contain no observations. Read JSON columns as JSON after splitting on
tabs. No test is run for a branch without reference windows.

* **branches.tsv** includes every branch, the original daughters, reference
  and producer status, the historical phase status and counts, missing
  focal BEDs, parent ID, root-child flag, sister ID, member taxa, missing
  sister BEDs, chosen taxon and training ranks. A root child has no explicit
  parent ID. The mapping counts describe the reference windows, including
  single-track and failed comparisons. For inheritance and residual phase inspect
  `*_trained_regions`, informative `*_regions`, `*_chromosomes`, `*_clusters`,
  `*_positive_clusters`, `*_ogs`, the full and minimum remaining scores,
  `*_eligible`, `*_reason`, `*_p` and `*_panel_p`. Eligibility requires
  a defined tail. Calibration can be `exact`, `sampled` or `mixed` across
  the full and omitted sums. The `*_supported` indicators require distributed evidence
  and adjusted p at most 0.05. They apply to each test separately.
* **regions.tsv** includes failed projections as well as informative windows.
  Join by `branch_id` and `region_id`. `focal_copies` lists
  `[daughter index, species, copy ID, frozen phase]` for each scored block.
  `sister_tracks`, `sister_train` and `sister_test` have parallel order.
  `weights` maps a phase to the two daughter score arrays in track order.
  `phase_to_track` gives the accepted map. `private_anchors` identifies
  subphase-specific witnesses in candidate multi-phase classes. Copy and
  phase indices start at zero and
  are local to that window. Inspect the mapping status, test reasons,
  strata, cluster ID (the first linked region ID), observed scores and
  contributing OGs. Inheritance strata list comparable track indices.
  Residual strata map each comparable track index to its subphases.

The branch `classification` is conditional on distributed historical support.
Read `order_context` alongside it. A positive `order_supported` flag does
not revise the classification, even when the stricter sister test has
only one linked cluster. The order test can use different taxa and tracks,
so check its own `order_tracks` and `order_reason` in the region table.

| Classification | Interpretation |
| --- | --- |
| `inherited_phase` | Shared with the sister. Additional within-copy structure remains open. |
| `inherited_and_residual` | Both levels supported somewhere on this branch. Inspect overlapping windows before relating the two signals to the same loci. |
| `conditional_residual` | Agreement within predicted classes. The older sharing hypothesis remains unconfirmed. |
| `phase_single_track` | Only single sister tracks observed where projected. Timing is unresolved. |
| `phase_timing_unresolved` | Historical phase supported, sister comparisons unavailable or inconclusive. |
| `unresolved`, `concentrated`, `no_distributed_phase_support` | The historical gate did not pass. See the reason and separate contrast results. |

Failure to reject older sharing's null cannot establish a focal origin.
Failure to detect residual phase cannot establish a single event. An
unobserved older copy can make two old descendants look like subphases
of one sister track. Parallel biased fractionation, shared segmental
duplications, assembly errors, gene conversion and unrecognized homology
can mimic sharing. Exchangeability can fail with phase-dependent loss or
placement. Local ranks are an approximation to chromosome correspondence
when orientation, copy number or taxon coverage changes. Conservatively
linked clusters, few chromosomes and severe losses can leave little power.

## Truth-known checks

The benchmark writes a fresh hierarchy, OG table and BEDs for every
replicate. It calls the real linkage producer and this reader, then removes
the temporary panel. A master seed and the scenario and replicate index
determine the data seed. A separate stream determines the permutation
seed. The generator varies chromosome length, local copy labels and
orientations, retention, independent misalignment of retention profiles,
gene loss and tandem multiplicity. It generates all families before
the producer applies its ordinary training split.

| Simulation | Planted history or observational limit |
| --- | --- |
| `ancestor_only` | Two copies predate the sister split and persist in A and B. Both stem and focal raw phase may pass. |
| `nested_one`, `nested_both` | One or both parental copies multiply again before the A/B split. |
| `parallel_within` | The older copies are shared. Subcopies arise independently after the A/B split. |
| `ancestor_loss`, `nested_loss` | Increased gene loss and turnover, with some whole tracks unobserved. |
| `focal_only`, `single_survivor` | Shared focal multiplication with a single-copy sister, or older sharing with only one surviving sister copy. The two histories can have the same observation. |
| `lost_parent` | Three older copies and complete loss of one in S. Test whether co-retention can mimic an extra level. |
| `independent_sister`, `separate` | Independent multiplicity in S with A/B sharing, or separate duplications in A, B and S. |
| `missing_sister`, `reference_only` | Missing sister BED, or the sister is also the only reference. |
| `no_multiplication` | Single-copy background throughout. |
| `concentrated_sister`, `concentrated_focal`, `concentrated_reference` | Reuse one physical chromosome in the indicated genome across ancestral windows. |

`replicates.tsv` includes the scenario, seeds, planted indicators, simulation
parameters, stem phase p-values when present and the complete focal report.
The focal report includes order results. This benchmark's `summary.tsv`
continues to summarize phase, inheritance and residual phase. For the
order controls and their summary use the [order benchmark](wgd-phase-order.md#offline-benchmark).
The original summary gives counts with defined tests, adjusted distributed calls,
false positives where the corresponding signal was not planted, call rates
over **all** replicates with Wilson 95% intervals, mean OG counts and a
classification histogram. For inheritance and residual phase `*_resolution_limited`
counts defined tests with adjusted floor above 0.05. An untestable replicate
contributes no call to the overall rate. Always check the tested counts.
The truth flags describe the history before loss or concentration. They
are used only for simulation and evaluation.

### Example with independent simulation seeds

For a larger check use the benchmark command above with a fresh `--out`,
`--seed 2027 --replicates 20 --permutations 199`. In this run with Python
3.14.7, all 20 ancestor-only panels supported inherited phase. No
within-track test was identifiable there. Both levels passed in 16 of 20
panels with one multiplied copy and 20 of 20 with both multiplied.
Three one-copy residual tests had insufficient resolution to pass.

The parallel-within control had zero residual calls in 19 defined tests,
18 of which had insufficient resolution to pass. With one of three older
copies lost in S, all 20 retained the sharing call and none had a defined
residual test. The independent-sister control
gave zero sharing calls in 16 defined tests. Separate duplications often
left no mapping at all.

All three concentration scenarios yielded no calibrated sister contrasts.
The producer still chooses its own reference. In three of the 20
`concentrated_reference` panels it selected S instead of the fused
reference genome. These gave `reference_only_sister`. The other 17
concentrated the comparison on one reference chromosome.

Severe loss substantially reduced sensitivity. Only two ancestor-loss
panels passed the sister test. In nested-loss panels all 18 defined
sharing tests and the one defined residual test were resolution-limited.
These small simulated counts illustrate observability and the behavior of
the diagnostic. They cannot establish real-world error rates.
