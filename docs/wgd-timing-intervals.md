# Unrooted timing intervals for anchored quartets

This standalone profile estimates how often three gene-tree patterns occur in
two groups of physically anchored comparisons. Each estimate describes the
**eligible observations weighted by their realized matching frequencies**.
The tables retain missing data, discordant patterns and physical concentration.
There is no decision rule or change to the workflow.

## Run

Use Python 3.12 from the repository root. The two commands use only the
standard library. The tests also require pytest. Substitute input paths
and choose a new output directory for each run.

~~~sh
python workflow/support/wgd_timing_intervals.py --panel panel --anchors self --gene-trees trees.zip --seed 17 --draws 128 --out timing
python workflow/tests/benchmark_wgd_timing_intervals.py --seed 17 --tests 8 --draws 128 --replicates 1000 --out simulation
python -m pytest -q workflow/tests/test_wgd_timing_intervals.py workflow/tests/test_wgd_shared_quartets.py
~~~

The profile also runs as `python -m workflow.support.wgd_timing_intervals`.
Its integer seed defaults to 17 and its positive draw count to 128. The
default and minimum `--tests` is the number of nonroot internal branches,
including unresolved and unsampled branches, with a minimum of one. A larger
integer budgets for more branches. Specify the design and branch budget
before examining outcomes. Repeating the analysis to select a favorable
seed, cohort definition or panel changes the inference.

Use the [shared-quartet inputs](wgd-shared-quartets.md#run) unchanged.
The panel contains `MCL_Orthogroups.tsv`, `hierarchy_branches.tsv` and
`bed/SPECIES.bed`. Supply uncompressed self blocks in `SPECIES.anchors`
and a ZIP with `OGID_root.nwk` members. Identifiers are opaque and
case-sensitive. The common readers validate membership, nested clades,
coordinates, links, ZIP inventory and all leaves in each requested tree.
One missing tree or tip can be recorded. An invalid tree aborts the run.
Both commands use `new_output` to stage tables privately and refuse an
existing destination, including a dangling symlink.

## Observations and denominators

For every nonroot branch with two immediate daughters, form candidates
exactly as in [shared quartets](wgd-shared-quartets.md#candidate-quartets).
Within an orthogroup (OG), take every combination of a species in each
daughter with a unique valid direct self link. Repetitions and reversals
of the same pair count once. Distinct valid pairs make that species–OG
ambiguous. Physical block arms must be placed and disjoint. Extra genes
are allowed. `exact_2x2` records membership counts only.

Project the unrooted tree onto the four linked genes. A cross displays a
split into two pairs, each containing one gene from each species. Call the
pair containing a1 **X** and its complement **Y**. For timing, retain those
four genes and **all observed genes** from the immediate sister clade **S**
and beyond the parent **O**, including paralogs and species without anchors.
Remove all other focal genes. The parent must be binary and both S and O
must have observations. No outgroup, copy or topology is chosen to favor
a particular orientation.

| Indicator | Cohort | Positive observation |
| --- | --- | --- |
| `focal` | `cross` | Shared state `focal` |
| `inherited` | `cross` | Shared state `inherited`, including sequence-only witnesses |
| `resolved` | `resolved` | Strict result `local` |

### Cross cohort

Every cross satisfying those sampling conditions enters both
denominators. The original focal state requires displayed X and Y isolation
splits and an edge separating the quartet from S and O together. Inheritance
requires one edge separating X from Y that also divides two genes of the
same sister species. The witness need not be anchored. A raw inherited
state can occur with no O and then stays outside both cohorts. An eligible
`ambiguous` cross is a zero for both indicators. The two estimates need
not sum to one.

### Resolved cohort

Start with the cross cohort. Require a displayed edge
separating each of X, Y, S and O in turn from the other three arms. A
singleton has a pendant edge. Require a central split as well. XY|SO is
`local`, XS|YO is `alt1` and XO|YS is `alt2`. Both alternatives enter the
denominator. A central polytomy stays unresolved. A quartet can be focal
even when S or O fails isolation. A sister witness straddling the cross
can break S isolation.

The same edge checks apply to all three orientations. A tip path has one
bit per edge. XOR of two paths marks exactly the edges separating those
tips, independent of the serialization root. For each external arm, OR
the path XORs against one representative to mark every edge dividing
that arm. Mask these edges when checking isolation of S and O. For the
central alternatives, also mask edges dividing either focal pair before
testing the four representatives. The shared scorer already supplies
the X, Y and whole-quartet splits. Lengths, child order, internal labels
and root annotations carry no weight.

## Matching and estimation

For each branch and cohort independently initialize Python's
`Random(f"{seed}:{branch_id}")`. For each of $D$ draws shuffle a fresh
copy of the eligible rows sorted by `(og_id, species_a, species_b)`.
Scan in that order. Accept a row if its OG and **every** incident
`(species, chromosome)` key of the four focal genes are unused. Only
acceptance consumes resources. A later row of a rejected OG can qualify.
Two genes on one chromosome use one key. The same chromosome name in
different species gives different keys. Outcomes play no role in selection.

Each set $A_d$ is greedy and maximal. Set sizes may vary and maximal sets
need not be equally likely. The two cross indicators use the same sets.
For an eligible row $i$, let $Y_i$ be its indicator and let
$w_i = D^{-1}\sum_d \mathbf{1}\{i\in A_d\}$. Define

$$
M = \sum_i w_i = \frac{1}{D}\sum_d |A_d|,\qquad
S = \sum_i w_i Y_i,\qquad x = s/M,
$$

where $s$ is the observed value of $S$ (here $S$ denotes a statistic).
Thus the estimate is the ratio of two draw means. Every accepted
occurrence has the same weight. Averaging per-draw proportions would
give a different statistic when set sizes vary. Increasing $D$ refines
the realized weights without counting repeated outcomes as new samples.

## Conditional coverage proof

Condition on eligibility and the design, including the fixed matchings.
Write $p_i=E[Y_i\mid\text{design, eligibility}]$ and
$\mu=\sum_i w_i p_i/M$ for $M>0$. Assume mutual independence of the
bounded indicators **within each matching** under this conditioning.
The $p_i$ may differ. Across draws outcomes can overlap and be dependent,
including exact repetition of the same observation.

For any real $t$, put $Z_d=\sum_{i\in A_d}Y_i$. Applying Hölder with
all exponents equal to $D$ (equality for one draw), then within-matching
independence, gives the following conditional bound.

$$
\begin{aligned}
E[e^{tS}]
 &= E\!\left[\prod_{d=1}^D e^{t Z_d/D}\right]\\
 &\le \prod_{d=1}^D E[e^{t Z_d}]^{1/D}\\
 &= \left(\prod_{d=1}^D\prod_{i\in A_d}
          (1-p_i+p_i e^t)\right)^{1/D}.
\end{aligned}
$$

For general independent variables in $[0,1]$ the last equality becomes
an inequality by convexity of the exponential. Over the $DM$ accepted
occurrences, the arithmetic mean of these factors is
$1-\mu+\mu e^t$. AM–GM therefore bounds the product raised to $1/D$
by $(1-\mu+\mu e^t)^M$. This argument permits fractional $M$.
For related concentration results with dependency graphs, see
[arXiv:1511.07204](https://arxiv.org/abs/1511.07204).

Apply Markov's inequality to $e^{tS}$ with $t>0$ for $S/M\ge x>\mu$
and $t<0$ for $S/M\le x<\mu$. Minimizing
$e^{-t M x}(1-\mu+\mu e^t)^M$ at
$e^t=x(1-\mu)/[\mu(1-x)]$ gives $\exp[-M\,\mathrm{KL}(x\|\mu)]$
for the respective tail, taking limits at the boundaries. Here

$$
\mathrm{KL}(x\|p)=x\log(x/p)+(1-x)\log((1-x)/(1-p)).
$$

Use natural logs, zero contributions for zero coefficients and infinite
divergence for an impossible outcome. For fixed $\mu$ the divergence
increases away from $\mu$ on either side. Thus each tail of the event
that the interval excludes $\mu$ has probability at most $0.05/(6T)$
when $T$ is `--tests` and the reported closed interval is

$$
\{p\in[0,1] : M\,\mathrm{KL}(x\|p)\le c\},\qquad c=\log(6T/0.05).
$$

Bonferroni over two tails, three indicators and at most $T$ internal
branches gives at least 95% simultaneous coverage under the assumptions.
No independence across indicators or branches is needed. With separate
conditioning for each indicator, first average its tail bounds over its
design and then apply the union bound.

For $x=0$ the endpoints are $0,1-e^{-c/M}$ and for $x=1$ they are
$e^{-c/M},1$. The code uses `expm1` for a small upper endpoint.
Otherwise it bisects each side of $x$ on the probability scale, evaluates
nearby log ratios with `log1p` and keeps the outside end of each bracket.
The roundoff allowance is at the scale of the two terms before cancellation.

## One-chromosome sensitivity

For each incident focal key $k$, remove every selected occurrence touching
$k$ from all **fixed** sets. Never refill a set. Subtract the sums of
$w_i$ and $w_iY_i$ incident to $k$ from $M$ and $s$ respectively and
invert again with the same $T$. An empty deletion gives $[0,1]$. An
unselected key changes nothing. The envelope takes the smallest lower
and largest upper endpoint across the original and all such deletions.
It contains the original interval and so retains its coverage for the
original parameter. There is no simultaneous guarantee for all the
different deleted parameters.

The scorer parses at most one tree per requested OG, streams candidates,
and retains eligible row identities and outcomes. It counts selections
with integer numerators, accumulates losses by key and caches inversions
for repeated totals. It needs neither a chromosome-by-draw table nor a
second pass over the trees.

## Reading the four TSVs

* `observations.tsv` has one row per original candidate, even if untested.
  Global `row_id` starts at 1 in sorted OG, branch and species-pair order.
  All [original pair fields](wgd-shared-quartets.md#reading-the-tsvs) are
  preserved. `sister_copies` and `outside_copies` count observed genes.
  `cross_eligible` and `cross_reason` describe the first cohort.
  `resolved_eligible`, `result` and `reason` describe the second.
  A `withheld` result carries the cross exclusion or, after entry,
  `not_isolated` or `unresolved_central`. `sister_split`, `outside_split`
  and `central_edge` supplement the original split flags. A displayed
  central edge alone does not imply entry. Empty reason fields mean entry.
* `branches.tsv` includes tips, unresolved branches and branches with no
  candidates. Clade columns describe the hierarchy. `missing_beds`,
  `missing_anchors` and `empty_anchors` are separate panel-wide inventories.
  `invalid_arms` and `ambiguous_pairs` count exclusions within the clade.
  Species coverage, `families`, `quartets`, topology and state counts use
  original candidates. `cross` counts raw crosses. `cross_eligible` equals
  `cross_focal + cross_inherited + cross_ambiguous`. `excluded_no_outgroup`
  includes raw inherited witnesses without O. `resolved_eligible` equals
  `local + alt1 + alt2`. `cross_excluded` and `withheld` each count from
  all candidates. `exact_` counts repeat the audit on exact 2×2 rows.
* `draws.tsv` lists one row per nonempty branch/cohort and draw, numbered
  from 1. `row_ids` is the comma-separated acceptance order. `n` counts
  selected rows. Outcome counts outside that cohort are blank.
* `intervals.tsv` has exactly three rows per nonroot branch in indicator
  order `focal`, `inherited`, `resolved`. `eligible` and `positives` count
  unweighted rows. `n_min` and `n_max` describe matching sizes.
  `n_matched_` counts distinct rows, OGs or physical keys ever selected.
  `mass`, `successes` and `estimate` give $M,s,x$. `lower` and `upper` are
  the original bounds. `envelope_lower` and `envelope_upper` include
  deletions. An unavailable cohort has `available=0`, zero counts and
  mass, `NA` for the ratio and endpoints, and no draws.

To audit one estimate, restrict `draws.tsv` to its branch and cohort.
Sum the relevant count (`local` for the resolved indicator) and divide
by the sum of `n`. For a deletion, join `row_ids` to `observations.tsv`
and remove every occurrence whose a1, a2, b1 or b2 placement uses the
specified species and chromosome. Keep the original draw divisor even
when some sets become empty.

## Synthetic benchmark and limits

The benchmark fixes one design per scenario with the requested seed,
draws and branch budget. Each of the 96 eligible rows has a known
probability. Each replicate samples fresh latent uniforms using
`Random(f"{seed}:{scenario}:outcomes:{replicate}")`. The benchmark uses
the actual matching and interval engine. The tests above exercise the
separate file and tree processing path.

| Scenario | Data generating process |
| --- | --- |
| `iid` | Independent fair indicators on dispersed chromosomes |
| `heterogeneous` | 24 dispersed high-probability rows and eight groups of nine lower-probability competitors |
| `chromosome_repeats` | Eight independent chromosome outcomes, each repeated 12 times |
| `og_repeats` | Twelve independent OG outcomes, each shared across eight species pairs |
| `overlap` | Three competing edges per block with heterogeneous probabilities and variable set sizes |
| `concentrated` | All rows share one chromosome and outcome, so every set has size one |
| `biased_ascertainment` | A fair source with positive and negative retention probabilities 0.8 and 0.2, sampled conditionally at 0.8 |
| `common_shock` | One fair outcome shared across all 96 disjoint OGs and chromosome pairs, violating independence |

`replicates.tsv` reports replicate IDs 1 through N, scenario, seed, design,
`true_mean` from realized inclusion counts, the unweighted `row_mean`,
estimates, bounds, widths and binary coverage. The naive comparison uses
all eligible rows as independent with equal weight and the same KL formula.
All three coverage checks use `true_mean`. Naive errors can reflect both
dependence and a different target. `summary.tsv` gives coverage counts,
fractions, mean estimates and mean widths by scenario. In the common-shock
case the estimate is always zero or one despite a true mean of 0.5.

For the example command above on Python 3.12, the heterogeneous design
gave a row mean of 0.336 and an inclusion-weighted mean of 0.696. The
dispersed rows were much more likely to be selected. In the chromosome
repeat design the interval covered the target in 1,000 of 1,000 replicates
and the naive comparison in 688. Under the common shock both the interval
and its deletion envelope missed in all 1,000 replicates. These results
describe the specified synthetic designs.

Disjoint chromosomes cannot ensure independence. A common outgroup,
correlated reconstruction errors or a shared genome-wide history can
invalidate the bound. Ascertainment, missing genes, eligibility and
competition for physical keys all influence the target. The profile
estimates observed pattern frequencies only. It cannot establish WGD
probability, event multiplicity, biological calibration or prevalence
across all families.
