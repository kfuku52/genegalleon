# Structural evidence for ancient genome multiplication

This opt-in diagnostic asks whether two daughter clades retain the **same
copy phase** across ancestral neighborhoods. Phase means a correspondence
among local copies inferred from patterns of gene retention. A second question
is whether a chromosome junction appears to predate or follow multiplication.
Ordinary synteny can give strong
[ancestral linkage](wgd-ancestral-linkage.md) with no information about either
question. Even distributed phase can arise from shared segmental duplications,
ancestral structure or parallel biased loss. No result establishes WGD.

## Reproduce a run

Use Python 3.12 with the standard library. Set the absolute project and
panel paths below to run from any directory. The benchmark generates its
own panels. Both programs require fresh output directories.

```sh
project=/absolute/path/to/GeneGalleon
panels=/absolute/path/to/panels
work=$(mktemp -d)
python3 "$project/workflow/support/wgd_structural_history.py" --panel "$panels/P32" --out "$work/P32" --seed 17 --permutations 199
python3 "$project/workflow/support/wgd_structural_history.py" --panel "$panels/V20" --out "$work/V20" --seed 17 --permutations 199
python3 "$project/workflow/tests/benchmark_wgd_structural_history.py" --out "$work/benchmark" --seed 17 --replicates 3 --permutations 199
```

Both programs accept `--help`. The seed defaults to 17 and the positive
permutation count to 199. The simulation defaults to three replicates per
scenario. Preserve the inputs, code, Python version and arguments for replay.
A given seed fixes chromosome permutations and the uncertainty resamples.
The simulation writes its sub-seeds in `replicates.tsv`.

Each panel has the original `hierarchy_branches.tsv` (non-root clades),
`MCL_Orthogroups.tsv` and sorted, half-open `bed/SPECIES.bed` files, plus
`branches.tsv`, `regions.tsv` and `linkage.tsv` from an unshuffled run of the
linkage producer with default settings. Retain its original branch IDs, daughter
order, outgroups and species-local copy IDs. The reader checks the hierarchy
and joins, projects the recorded reference again with the producer's functions
(24 training anchors per target window, minimum 3, gap 8) and reconciles
intervals, gene membership, counts and training/test roles. Only bilateral
windows should have linkage records. Regenerate the producer tables after
editing BEDs or OGs. The producer and existing workflow remain unchanged.

## Read the four TSVs

Join on `branch_id`, then on the branch-local `region_id` where applicable.
`NA` means unavailable. Empty lists have no members.

* **branches.tsv** retains every hierarchy branch. `baseline_assessment` and
  `baseline_primary_assessment` copy the two hierarchy annotations. The original
  `producer_status` and `linkage_panel_p` are separate from the structural
  `status`, `panel_p` and `assessment`. Prior assessments, dates and linkage
  significance never enter fitting or selection. Tips, missing producer rows,
  missing daughters or BEDs, unresolved splits and unavailable outgroups
  remain explicit. A branch with projections but no variable held-out contrast
  is `unidentifiable`. Zero counts with missing tests do not establish absence.
* **matching.tsv** has one row per projection. Daughters 0 and 1 follow
  `daughter_a` and `daughter_b`. Inspect the species, physical `copy_id`,
  training and test OG lists, proposed `group_id`, conditional assignment
  `margin` and `scored_phase`. Both identifiers are local to a window.
  Only copies with a scored phase enter the joint contrast.
* **regions.tsv** includes failed contrasts, reference chromosome,
  phase count, reliability, the local comparison, contributing held-out OGs,
  phase score, conditional upper tail, likelihood ratio and fitted posterior
  membership. The posterior is conditional on the fitted mixture and model.
* **junctions.tsv** lists candidate oriented contacts by left and right region
  IDs in canonical ID order. It includes supporting and conflicting outgroups,
  daughter states, competing costs, timing, phase agreement, independence
  flag and JSON observations by species. Each physical join in the JSON has
  a corresponding pair of local phase labels, possibly missing. Use the
  original region coordinates and matching rows to inspect the tracts.

## Align copies before testing

The producer's SHA-256 split of OG IDs applies throughout. Only training
markers determine projections, copy matching, eligible species, contact
detection and polarity. Each nested branch has its own reference and
assignment. The same family may answer different branch questions.

In each window, the vertices are species-local blocks. For each informative
training OG subtract its occupancy fraction across the species' blocks from
its binary presence vector. Singleton species provide presence information
only. A cross-species edge is the dot product of the two block profiles
divided by the product of the two copy counts. Positive support requires a
shared informative anchor and at least one multi-block species.

Maximize the sum of within-group edges by iterating exact Hungarian
assignments of each species against **all** other current group members.
Zero-valued dummy assignments allow missing and extra copies. The resulting
partition makes correspondences transitive and admits at most one block per
species per group, with no diploidy constraint. The search uses forward,
reverse and largest-copy-first starts. This is a local optimizer. The margin
is the objective loss on prohibiting that match while refitting its species.
Ties, disagreements among equally scoring starts and unmatched blocks are
withheld. Numerical comparisons use a tolerance of 1e-12. Margins measure
conditional stability and can miss alternative joint solutions.

Iteratively remove phases without bilateral representation and species
without comparable homologs. A physical contrast requires two chromosomes
with at least two shared training anchors or interleaving exclusive anchors
(ABAB or BABA in ancestral order). Simply splitting an ordered tract into
pieces fails this check. The local ablation solves each cross-daughter pair
separately with the same edge weights, ties and physical safeguards. Its
`local_score` averages pair scores within a window. `local_ogs` counts the
union. Different methods can admit different sets of markers.

For each held-out family, center the block presence vector within each
species and scale it to unit length. Missing phases, missing families and
constant retention contribute zero. Average those vectors equally within
each daughter. Add their outer product once to a window matrix. Its trace
is the phase score, a sum of signed agreements each bounded by one.
Neither multiple genes in a block nor the number of species pairs supplies
additional independent votes. The single-copy reference assigns each test
OG to at most one window per branch. The branch score sums informative
windows. Training assignments stay fixed during testing.

## Regional mixture, uncertainty and calibration

Under the local independent background, all relative assignments of the
second daughter's phase columns are equally likely, conditional on the two
retention profiles. A permutation moves whole copy columns together,
including missing entries, for every OG and species of that daughter. It
preserves family sizes, linkage inside blocks and within-daughter associations.
For K phases, score assignment g by the trace T(g) after permutation.
Enumerate K! assignments through six phases. Above six use the observed
assignment and the requested Monte Carlo draws. A constant score supplies
no likelihood information.

The shared component tilts the uniform law toward higher agreement.
For reliability w and strength b, the density ratio at g is

```text
exp(b w T(g)) / mean_h exp(b w T(h)).
```

Here w is the geometric mean of the fractions of each daughter's taxa
with a usable training contrast. Incomplete observations also shrink the
species averages. Integrate over an exponential strength with mean one
using 32 midpoint evaluations of a uniform exp(-b). This fixes a scale
without fitting a separate effect to every weak window. Age is constant
within a branch, and age-dependent decay cannot be separated from retention
and sampling here. No clock or learned age penalty is assumed.

For regional ratios R, maximize the concave sum of log(1 - f + f R)
on [0,1]. The estimated `fraction` concerns **informative regions** under
this particular enrichment law. It does not estimate the fraction of the
genome duplicated. Missing regions are excluded. A flat likelihood gives
`NA` with profile range [0,1]. The fitted posterior is f R / (1 - f + f R).
The nominal 95% profile interval uses a log likelihood drop of 1.92.
It treats windows as independent and can be too narrow. A separate 95%
percentile bootstrap resamples reference chromosomes as units, with the
requested number of draws. Flat resamples allow either endpoint and a
single chromosome gives no bootstrap interval. Few chromosomes, boundary
fits and a misspecified strength law can give poor coverage.

For branch calibration, use the same random phase priorities across windows
of a reference chromosome in stable physical order, restricted to the local
phase count. Different chromosomes have separate streams. Each draw refits
the mixture. Report the upper tails of the raw score (`phase_p`), maximized
log likelihood ratio (`mixture_p`) and the primary statistic (`robust_p`).
The latter subtracts the strongest reference chromosome's log likelihood
contribution at the common fit and floors at zero, identically for observed
and permuted data. All three use (1 + exceedances)/(1 + draws), including
ties. Window tails and the first two branch tails are descriptive ablations.

Bonferroni correction of the primary test covers every permutation-informative
branch in the panel, including nested clades. With m such branches, the
smallest attainable adjusted p is min(1, m/(1 + draws)). Use enough draws
for the desired resolution and correct separately across panels or research
choices. Exchangeability can fail with systematic fractionation, recurrent
rearrangements or phase-dependent assembly errors. Chromosome grouping is
approximate when physical order, copy count or the sampled taxa change.

## Polarization and integration

Adjacent disjoint training tracts on one physical chromosome must come from
different reference chromosomes. The gap must fit within the longer flank
and the producer's intervening training gene allowance. Infer the facing
ancestral ends from monotone order of at least two nonrepeated markers per
arm, allowing reversal. The reference and at least one other outside genome
must support separation, with at least two single-copy anchors per observed
arm and two additional conserved anchors outside each window on its chromosome.
An outside genome putting both tracts on one chromosome vetoes polarization
when supported by two markers per tract. Shared assembly breaks, dependence
among outgroups and ancestral polymorphism remain possible.

A state of 2 requires repeated contacts on separate chromosomes **within
one species**, sharing at least two duplicated training OGs per arm.
State 1 requires one contact and both homologous alternatives physically
separated. State 0 requires two comparable separated pairs on four tracks.
Separated tracts need additional marker context. Missing observations cannot
establish separation. Within-daughter contradictions cause abstention.
Two species with one join each cannot manufacture a repeated copy.

For states a and b, compare unit-cost reconstructions. A shared join before
multiplication costs 1 + (2 - a) + (2 - b), allowing secondary breaks.
One after multiplication costs 1 + |a - 1| + |b - 1|. Separate histories
cost one joining event per positive daughter, allowing independent
multiplications. Ties, conflicting paired phases and missing sides give no
unique order. These are parsimony comparisons conditional on multiplicity,
with repeats capped at two. Timing describes the join relative to
multiplication, with no absolute dates or proof of a shared WGD.

Count each reference or participating species chromosome at most once
across dated contacts, greedily in canonical order. `junction_score` counts
shared orders minus lineage-specific contacts. `matched_joins` requires the
same pair of training phases physically joined in both daughters.

The integrated assessment requires primary panel p at most 0.05 and evidence
beyond a single chromosome. Flag concentration if a species chromosome is
present in every positive-ratio (R > 1) window or only one reference
chromosome is informative. Polarized, phase-linked contacts qualify
distributed support. Lineage-specific contacts flag discordance. Otherwise
timing stays unresolved. Junctions, producer p-values and local comparisons
add no likelihood terms or extra chances to pass the test.

## Simulation and limitations

The benchmark creates temporary members, BEDs and hierarchies for two
two-species daughters and two outgroups. It runs the actual producer and
diagnostic and saves only replicate metrics and a scenario summary. The
summary includes raw and integrated hits, Wilson 95% call-rate intervals,
negative-control false positives, phase coverage, profile width and
containment of the planted fraction among identifiable runs. The planted
fraction refers to the simulated sharing process. Observability can change
the sampled fraction. Simulation truth is used only in evaluation.

In the three-replicate example above, shared, lossy and triplicated panels
each gave distributed phase in 3/3 runs. When the only test-bearing species
lacked a direct training intersection, joint alignment reached about 324
test OGs per run versus zero locally. In lossy panels the averages were
328 joint and 332 local. The sparse case (one third shared chromosomes)
gave one nominal mixture hit and zero integrated hits, with mean fitted
fraction 0.58. Before, after and separate-daughter contacts were distinguished
in all three runs each. The independent-daughter control gave one nominal
mixture hit. The recurrent-chromosome example gave three, all flagged as
concentrated. There were zero integrated positives in 21 negative runs
covering local duplication, independent daughters with and without separate
joins, single-copy synteny, fragmentation, reference breaks and one-sided
multiplication. These small synthetic checks demonstrate behavior and
limited sparse sensitivity. They cannot establish an empirical error rate.
