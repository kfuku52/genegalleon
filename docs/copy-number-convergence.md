# Directional copy-number convergence in a subset of foreground clades

Use `orthogroup_copy_number_convergence.py` when several lineages with the
same phenotype might have gained copies of a family, or several might have
lost copies. Supply the phenotype and choose a search. The program
chooses the supporting clades separately for every orthogroup (OG), size
and direction. It needs no preselected lineages, module fit or CAFE output.
It is a standalone companion to the [copy-number analyses](copy-number-trait-models.md).
All workflow defaults stay unchanged.

**Read the adjusted OG result first.** A small P value supports an unusual
alignment of the foreground with directional branch changes under the
specified null. A winning size of six describes a subset to inspect. It
does **not** establish that at least six lineages changed, that each selected
branch changed, or that changes were adaptive.

## Five or six out of ten

From the checkout root, with a GeneGalleon Docker or SIF runtime available,
use the prepared matrix and a complete binary column such as `status`.
Choose a new output directory for each analysis.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/support/orthogroup_copy_number_convergence.py \
  --copy-number workspace/output/genome_evolution/orthogroup_copy_number/orthogroup_copy_number.tsv \
  --tree workspace/output/species_tree/species_tree_summary/dated_species_tree.nwk \
  --traits workspace/input/species_trait/species_trait.tsv --trait status \
  --support-sizes 5,6 --replicates 49999 --seed 17 \
  --outdir workspace/output/copy_convergence/status_5_6
```

If the phenotype yields ten foreground clades, this tests increases in the
best five and six and decreases in the best five and six. The denominator
comes from the tree. Verify it in `foreground.tsv` and `randomization.tsv`.
Replace `--support-sizes 5,6` with `--min-support 5` to search 5 through 10,
or use `--support-sizes 10` for full support alone. With neither option the
search covers 2 through the number of clades. Sizes must be distinct and in
range. Both signs always enter the calibration. Defaults are 9,999 simulated
patterns and seed 986101.

### Prefer full support with automatic fallback

Use `--support-sizes auto` when you want the broadest supported pattern
for each family. With ten maximal foreground clades the program searches
both increases and decreases at every size from 2 through 10. It reports
10 if either direction passes there, even if a smaller subset has a lower
P value. Otherwise it reports the largest smaller size that passes, or
leaves the size blank. All comparisons enter a single calibration before
selection. There is no early stopping.

Choose the search before looking at the data. In the command above, change
the size options and use a fresh `--outdir` for each analysis.

| Question | Options for ten clades |
| --- | --- |
| How broad is the signal if two clades suffice? | `--support-sizes auto` |
| How broad is the signal if at least five clades are of interest? | `--support-sizes auto --min-support 5` |
| Which size and direction give the minimum marginal P among 5 through 10? | `--min-support 5` |
| Is there evidence in a prespecified full-only search? | `--support-sizes 10` |

The optional lower bound must be an integer from 2 through the number of
maximal foreground clades. It cannot accompany a numeric size list.
Only auto accepts `--auto-alpha` (finite, strictly between 0 and 1, default
0.05) and `--auto-adjustment bh` (default) or `--auto-adjustment by`.
These options control the [catalog cutoff](#how-auto-chooses-a-size).
Omitting `--support-sizes`, giving numeric sizes or using `--min-support`
alone retains the minimum-P report, including all ties, without a
significance requirement for reporting winners.

### Sensitivity to the support rule

The default `--support-rule wagner` counts a Brownian direction only if
at least one minimum-change reconstruction of integer copy counts permits
it on that edge. To check sensitivity to this assumption, rerun with
`--support-rule brownian` in a different output directory. This second run
allows ancestral smoothing alone to supply support. Choose the primary rule
in advance. The calibration does not cover choosing between runs by P value.

### Condition on data source

If foreground species are more often represented by transcriptomes, a
family with poor transcriptome detection can appear to have repeated
losses. Add `--quality quality.tsv` to ask whether the alignment is unusual
among foregrounds with **the same number of positive tips from each source**.
The total number of maximal positive clades also stays fixed. The tree,
copy counts, branch scores and observed clades stay the same. This option
works with numeric support sizes, `--min-support`, auto and either support rule.

Use a tab-separated table with species keys in the first column and a
separate `source_type` column. Each tree tip must have exactly one row with
the literal value `genome` or `transcriptome`. Keys must be nonempty and
unique after replacing spaces with underscores. Extra species are outside
the analysis. Row order does not matter. Other columns, including
`busco_complete_pct`, are optional and ignored. Use the source of the
copy-number data for each species.

This is a sensitivity analysis for source imbalance. It assumes that
within the fixed counts the trait follows the [conditional tree model](#conditional-comparison-and-multiplicity).
It does not adjust for BUSCO completeness, expression, tissue sampling or
differences in detection within a source. Choose the primary comparison
in advance and report sensitivity runs together. The P values do not
account for choosing a null model after inspecting the results.

### Try a synthetic panel

This self-contained example creates a fresh 40-tip panel without a project
workspace or downloads. The temporary files live inside the runtime session.

```bash
bash workflow/tests/run_in_runtime.sh bash -eu <<'SH'
demo=$(mktemp -d)
python - "$demo/panel" <<'PY'
import sys
from pathlib import Path
from workflow.demo.dataset import convergence_panel
convergence_panel(Path(sys.argv[1]))
PY
python workflow/support/orthogroup_copy_number_convergence.py \
  --copy-number "$demo/panel/orthogroup_copy_number.tsv" \
  --tree "$demo/panel/tree.nwk" --traits "$demo/panel/traits.tsv" --trait status \
  --support-sizes auto --replicates 9999 --seed 17 --outdir "$demo/results"
cat "$demo/results/results.tsv"
awk -F '\t' 'NR == 1 || $NF == 1' "$demo/results/components.tsv"
cat "$demo/results/foreground.tsv"
cat "$demo/results/randomization.tsv"
python workflow/support/orthogroup_copy_number_convergence.py \
  --copy-number "$demo/panel/orthogroup_copy_number.tsv" \
  --tree "$demo/panel/tree.nwk" --traits "$demo/panel/traits.tsv" --trait status \
  --quality "$demo/panel/quality.tsv" --support-sizes auto \
  --replicates 9999 --seed 17 --outdir "$demo/matched"
cat "$demo/matched/results.tsv"
cat "$demo/matched/randomization.tsv"
SH
```

In the first run, look for increases in OG `001` on F01, F03, F06, F07 and F10, and decreases
in OG `1` on F02, F03, F04, F06, F08 and F09. Their foreground counts change
from the panel baseline of 3 to 15 or 0 respectively. The panel also includes
ten increases (`full`), five changes in each direction (`mixed`), a constant
family (`NA`), a single extreme gain (`NULL`), background gains (`nan`) and
one ancestral shift shared by foreground and background tips (`neutral`).
Inspect the selected sizes of 5, 6 and 10 for `001`, `1` and `full`.
For `mixed`, inspect both directions at size 5. The constant should have
no selection. To restrict the search to sizes 5 through 10, add
`--min-support 5` alongside `--support-sizes auto`.

In the second run, all six transcriptomes are positive, along with four
of the 34 genomes. The transcriptomes are exactly the six tips with zero
copies of OG `1`. Every matched draw includes them, so the apparent losses
give `status=uninformative`, P = 1 and no selection. The four positive genome
tips can still move. Look for support at size 10 for `full` in both runs.

## Inputs and foreground units

- **Matrix** — Use the prepared TSV described in [input conventions](input-conventions.md#orthogroup-copy-number-tables).
  It needs literal, unique, nonempty `Orthogroup` IDs and one finite nonnegative
  integer count per tree tip. The maximum is 2^53 (9,007,199,254,740,992),
  the largest value through which the model's binary64 inputs represent every
  integer exactly. The optional `besthit_0.95` column is ignored.
  Supply the full planned set of OGs. Avoid filtering on the phenotype.
- **Tree** — Use a rooted, bifurcating Newick species tree with finite,
  strictly positive lengths on all non-root edges. Check rooting and branch
  lengths before analysis. A bifurcating top level can imply a root under
  automatic rooting. Tip names must be unique. Spaces in species labels are
  converted to underscores for matching across inputs.
- **Trait** — The first TSV column identifies species. Select one numeric or
  binary trait with both 0 and 1. Every tree tip needs one observed value.
  Extra trait species are outside the analysis. The shared trait reader checks
  headers, declared types and hash-bound schema and metadata sidecars.
  Missing values are never assigned to background. GBIF observation metrics
  cannot define a biological foreground.
- **Optional quality table** — Supply [species and source type](#condition-on-data-source)
  with `--quality PATH`. Omitting it retains the original two-count comparison.

Counts and binary labels are checked as exact decimals before conversion for the model.
For example, `4.0` and `2e0` are valid counts, and `0.0` and `10e-1` are valid
binary labels. Values such as `1e-400` and `1.0000000000000001` are rejected
even if floating-point conversion would round them to 0 or 1.

A foreground unit is a maximal subtree whose tips are all 1 and whose parent
also has at least one 0 descendant. Its **stem** is its single incoming edge.
A singleton has a terminal stem. Four positive sister tips forming one pure
clade contribute one stem, even if all four have high counts. At least two
such clades are required. These units are disjoint. Shared evolutionary
history, ancestral trait states and reversals can make the number of actual
origins different from the clade count.

## Branch changes and the search

For each OG, model `log(1 + copies)` by Brownian motion on the supplied
tree, using all tips without the trait. Each edge has an independent
increment with variance proportional to its length. The root has a flat
prior and the diffusion variance a log-uniform prior. Gaussian pruning
combines descendants and the rest of the tree. For an edge of length
`t`, let `d` be the child-side estimate minus the parent-side estimate and
`v` the sum of their error variances per unit diffusion, excluding that edge.
The posterior mean increment is `t d / (t + v)`. The posterior is Student t
with `n − 1` degrees of freedom for `n` species and squared scale
`[t v / (t + v)] × [sum of squared standardized independent contrasts / (n − 1)]`.

The raw signed score is `P(increment > 0) − P(increment < 0)`, rounded to 12
decimal places before **all** comparisons to preserve numerical ties.
Constant OGs receive zero effects and scores. These are continuous net
changes in log dosage. A positive score need not indicate a discrete
duplication event. For example, a few high counts confined to background
tips can raise the inferred ancestral dosage and give many unchanged
foreground clades negative scores.

### Directional support on an edge

The default consistency screen uses **unit-cost Wagner parsimony** on
the original counts. Over all nonnegative integer ancestral states,
including the root, minimize the sum of `|child − parent|` across the tree.
Each copy gained or lost costs one regardless of branch length. The
Brownian fit still uses branch lengths.

Cut an edge and find the optimal state interval for each endpoint on
its own side. A tip has interval `[count, count]`. Combining two intervals
gives their intersection if they overlap, otherwise the closed gap between
their nearest endpoints. A bottom-up pass finds the child intervals.
A top-down pass combines the sibling with the rest of the tree to find the
parent intervals. At the root the sibling alone supplies the interval.

For child interval `[a, b]` and parent interval `[c, d]`, the signed
`parsimony_gap` is `a − d` when `a > d`, `b − c` when `b < c`, and zero
otherwise. Overlap allows both sides to attain their minima with zero
edge cost, so every optimum leaves that edge unchanged. For separated
intervals the gap gives the largest change possible on that edge in a
globally optimal history, with the sign from parent to child.

Keep the raw Brownian score only when it and the gap have the same
nonzero sign. Otherwise set `score` to zero. The gap never weights the
score or reverses its sign. The program scores **all edges** once without
using labels, then looks up those scores for observed and simulated stems.
The Brownian sensitivity run keeps every raw score and still reports gaps.

Compatibility is an edge-by-edge possibility. Different edges may require
different optimal histories. For example, either edge leaving the root
can carry the full contrast between two constant sister clades, but both
cannot carry it simultaneously at minimum cost. The screen cannot establish
which changes happened. It can miss genuine changes when evolution involves
reversals, unequal gain and loss costs, or multiple changes on one branch.

### Choosing a subset

For each direction multiply stem scores by +1 for increases or −1 for
decreases. For size `k`, take the kth largest signed score, floored at zero.
Equivalently this maximizes the weakest positive score over all k-stem
subsets. One extreme stem cannot compensate for a weak kth stem. If fewer
than k scores are positive the component has statistic 0, P = 1 and no
selected IDs. Otherwise report every stem at or above the cutoff. With a
tie there can be more than k supported stems. Any k of the reported stems
achieve that cutoff. The program leaves the choice among them open.

## Conditional comparison and multiplicity

Hold the tree and OG scores fixed. Simulate binary tip labels under a
stationary two-state continuous-time Markov chain (CTMC), conditional on
**both** observed positive tip count and maximal positive clade count.
Alternative foregrounds can include observed background branches. Each
draw gets its own maximal clades and best subsets. The same draws serve all
OGs. Conditioning preserves neither individual clade sizes nor their exact
locations.

With `--quality`, keep the source labels fixed and additionally condition
on the observed number of **positive transcriptome tips**. Subtracting
this from the positive total gives the positive genome count. A clade
containing two transcriptomes and three genomes contributes two positive
transcriptome tips, three positive genome tips and one clade. No constraint
is placed on the source composition of each individual clade.

The grid follows the [conditional binary comparisons](copy-number-trait-models.md#binary-tests-and-adjustment).
Rates `r` are 0.25, 1, 4 and 16, crossed with stationary positive frequencies
`f` of 0.2, 0.5 and 0.8. For length `t` in units of mean root-to-tip distance,
the chance of a 0-to-1 transition is `f (1 − exp(−r t))`. The reverse uses
`1 − f`. The root prior is stationary. Each grid point starts with equal
weight and is reweighted by the probability of **all** the conditioning
counts. The sampler sums over hidden ancestral states and compatible
daughter counts in log space. Two pure positive daughters merge into one
clade while their positive tip counts still add. After drawing a grid
point, the sampler draws states and splits from the root down. This gives
the requested number of draws with replacement, without rejection.

With a single source the extra count is redundant and the same seed
reproduces the original draws. Strong source imbalance can leave few
possible foregrounds. If only the observation is possible, every draw
matches it, `p_floor` is 1 and no component wins.

1. Pool the observation and B draws. For **each** pattern and component
   (direction, k), recompute the kth score. Its marginal P is the fraction
   of all B + 1 scores in that component **greater than or equal to** its own.
2. For each pattern take the minimum of its component P values. The OG
   `p` is the fraction of all B + 1 minima **less than or equal to** the
   observed minimum. Ranks include the observation, all ties and all copies
   of repeated patterns. This inclusive min-P procedure calibrates the
   search over subsets, sizes and directions under the conditional null.
3. Adjust `p` across every input OG, including constants and zero-support
   results. `bh` uses Benjamini–Hochberg under independence or suitable
   positive dependence. `by` uses the more conservative Benjamini–Yekutieli
   adjustment for arbitrary dependence. Neither adjustment covers further
   trait, model, catalog or parameter searches.

The test relies on exchangeability of the observed and simulated labels
under this specified model. It tests the global alignment null for one OG.
The component P values, winning directions and memberships are exploratory.
The procedure does not test a partial-conjunction null allowing up to
`k − 1` real changes. Use independent validation for lineage-specific claims.

### How auto chooses a size

For each observed component (sign, k), compare its **own** marginal
`p_component` from step 1 to the **same pool of pattern minima** from
step 2. Its `p_component_calibrated` is the fraction of the B + 1 minima
less than or equal to that marginal P. Each distinct pattern contributes
its full multiplicity, including copies of the observation. This accounts
for searching both signs, all included sizes and the best subset in every
pattern. The smallest calibrated component P equals the global OG `p`.
With the same sizes, data, rule, seed and draws, auto leaves `min_p`, `p`,
`bh` and `by` identical to the corresponding manual scan.

1. Sort the global OG P values from smallest to largest across all M
   input OGs, including those with P = 1. Set H = 1 for BH or
   H = 1 + 1/2 + … + 1/M for BY.
2. Find the **largest** rank R with `p_(R) ≤ alpha × R / (M × H)`.
   Use the critical value `auto_cutoff = alpha × R / (M × H)` for every
   OG. If no rank passes, the cutoff is zero.
3. Keep components with `p_component_calibrated ≤ auto_cutoff`. For each
   OG choose the largest k among them and report every passing direction
   there, even if their P values differ. Keep all stem IDs tied at the
   score boundary. No passing component means no selection.

For example, if 4 of 8 OGs pass BH at 0.05, the cutoff is 0.025. A family
with a calibrated P of 0.007 at five clades and 0.020 at ten gets size 10.
If sizes 7 through 10 all exceed 0.025 but six passes, it gets size 6.
The OG's best evidence alone cannot qualify a larger size, and a marginal
P below 0.025 can exceed the cutoff after search calibration.

The catalog adjustment concerns discoveries under the **global OG null**.
The selected size, direction and clade memberships are exploratory. The
cutoff provides no separate false discovery guarantee for these components
or for individual branches. A stand-alone full-only test searches fewer
components, so its pattern minima and global P values can differ. Changing
the search across the catalog can also change R and the cutoff. A family
can therefore pass a prespecified full-only test yet miss full support
in auto. Choosing the better result after trying both adds another search
outside the calibration.

## Output tables

| File | How to read it |
| --- | --- |
| `results.tsv` | One row per literal OG in input order. `p` is search-calibrated, `bh` and `by` adjust across OGs. `min_p` is the smallest marginal P over the whole search. `n_increase` and `n_decrease` count signs of the scores used among `foreground_clades`. `direction`, `best_k` and `n_best` summarize winners. `winners` links each winning direction and k to its supporting IDs. Two winning signs give `both`. |
| `components.tsv` | One row per OG, sign and k. `statistic` is the score cutoff, `null_mean` averages the B simulated cutoffs, `tail_count` includes the observation and `p_component` divides that count by B + 1. `is_best=1` marks winners. `n_supported`, `supported_ids` and `boundary_ids` include all score cutoff ties. |
| `foreground.tsv` | Join the comma-separated IDs to `lineage_id` here. IDs start at 1 in lexicographic order of sorted descendant tip lists. Each row has a JSON list of tips, a tip count and the original stem length. IDs are local to this foreground. |
| `stem_changes.tsv` | Join on `Orthogroup` and `lineage_id` for every observed stem. `descendant_counts` is a JSON list in the same order as the tips. `delta_log1p` is the Brownian mean increment, `raw_score` its signed probability difference, and `parsimony_gap` the signed integer gap in copies. `score` is the value used in the search (−1 to 1). |
| `randomization.tsv` | Trait, dimensions, sizes, `support_rule`, seed, replicates, models, CTMC grid, score precision, mean tree height, trait file fingerprints, number of distinct simulated patterns and number matching the observation. |

Only `--quality` changes `null_model` from `conditional_binary_ctmc` to
`conditional_binary_ctmc_by_source` and adds five fields to `randomization.tsv`.
`quality_sha256` fingerprints the entire input file, including unused columns
and rows. `genome_tips`, `transcriptome_tips`, `positive_genome_tips` and
`positive_transcriptome_tips` count tree tips only. The other four tables
keep their usual columns.

Manual searches flag every component tied for the smallest marginal P
below 1. **Only auto** adds the following fields and uses the largest
passing size for the winner fields and `is_best`.

- `components.tsv` gives `p_component_calibrated` for every component,
  including smaller sizes that pass but are left unflagged.
- `results.tsv` gives `selected_p`, the smallest **calibrated** P among
  the reported directions at `best_k`. It can exceed the global `p`.
  Inspect the flagged component rows for each direction's evidence.
- `randomization.tsv` records `support_mode=auto`, `auto_alpha`,
  `auto_adjustment` and `auto_cutoff` alongside the actual `support_sizes`.

With no winner, `best_k` and any `selected_p` are blank, `direction` is
`none`, `n_best` is 0, `winners` is `[]` and every `is_best` is 0.
A `tested` OG can have this outcome in auto.

Parse `winners` as JSON after reading the TSV. For example,
`[{"direction":"increase","k":5,"supported_ids":[1,3,6,7,10]}]` identifies
the five supporting clades for OG `001` in the synthetic panel. Each winning
component gets its own entry, including all IDs tied at its cutoff.
An empty array `[]` means there is no winner.

The OG `status` is `no_support` if every requested cutoff is zero and
`uninformative` if there is positive support but every marginal P is 1.
Both retain P = 1 in the adjustment. A `tested` row has at least one
marginal P below 1. This alone says nothing about significance.

Read OG IDs as strings with automatic missing-value conversion disabled.
Preserve the inputs, runtime and seed to reproduce a run. The smallest
possible Monte Carlo P is 1 / (B + 1). With L simulated copies of the
observed pattern, the recorded `p_floor` is (L + 1) / (B + 1). Other ties
and the adaptive calibration may raise the attainable minimum further.
Few distinct patterns limit resolution. Choose B up front for the planned
multiple-testing threshold. For example a first BH cutoff of 0.05 / 10,000
requires at least 199,999 draws to be reachable. More draws reduce Monte
Carlo noise but cannot create new independent origins.

The search sorts stem scores once per distinct pattern and OG and weights
repeated patterns by frequency. It processes branch fits in batches and
streams the detailed tables. Auto temporarily stores component records
on disk until the catalog cutoff is known, then writes the flags without
repeating simulations or branch fits. Large numbers of clades and positive tips
increase the cost of the conditional sampler. Tracking source counts can
increase the number of subtree combinations. Check the size of the planned
component table (twice the number of OGs times the number of sizes).

Treat zeros as recorded non-detections. Assembly quality, transcriptome
sampling, source type, whole-genome duplication and shared environmental
history can confound apparent changes. This analysis assumes the tree and
labels are known, allows continuous ancestral log dosages and does not
adjust for detection quality or hidden multiple changes. Inspect the
underlying counts and run [quality sensitivity checks](copy-number-quality-diagnostics.md)
before interpreting a candidate.
