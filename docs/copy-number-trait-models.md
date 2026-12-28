# Copy-number associations and joint predictor selection

Genome evolution has two independently enabled stages. Both use the shared
orthogroup copy-number matrix and species traits; neither runs by default.

For a standalone search for increases or decreases in a subset of phenotype
lineages, see [directional copy-number convergence](copy-number-convergence.md).
It scores each OG on the stems of maximal foreground clades and calibrates
the choice of supporting clades, sizes and signs. Its optional
[`--quality` comparison](copy-number-convergence.md#condition-on-data-source)
also fixes the number of positive genome and transcriptome tips. This
standalone helper uses only the species key and `source_type` from the
quality table. It does not adjust branch scores for BUSCO or expression.

## Prespecified orthogroup-by-trait tests

```bash
run_orthogroup_copy_number_trait_pgls=1
orthogroup_copy_number_trait="height,present,other_copy_count"
orthogroup_copy_number_trait_response_families="height=gaussian,present=binomial,other_copy_count=negative-binomial"
```

The historical `trait_pgls` stage name and result paths are retained. The model
is `trait ~ log1p(orthogroup_copy_number) + intercept`, one orthogroup at a time, using
the dated species-tree Brownian covariance. The new mapping selects the
**response** distribution by trait column:

| Family | Trait | Estimation |
|---|---|---|
| `gaussian` | Continuous numeric | NWKIT PGLS, REML |
| `binomial` | Numeric 0/1 | NWKIT logit phylogenetic GLMM, Laplace ML; reference 0 |
| `poisson` | Non-negative integer | NWKIT log-link phylogenetic GLMM, Laplace ML |
| `negative-binomial` | Non-negative integer with dispersion | NWKIT log-link NB2 phylogenetic GLMM, Laplace ML |

Unspecified traits retain Gaussian behavior. Numeric coding never silently
selects a distribution. Invalid binary/count values and duplicate or unknown
mapping keys fail. Both association and selection stages use `log1p(copy_number)` (natural log)
before fitting; selection then standardizes within each training fold. The raw
copy-number matrix remains unchanged. Coefficients, PCC and OLS slopes refer
to the transformed predictor, not a one-copy increase. Output
`predictor_transform=log1p` records this convention. The transform compresses
large counts but does not eliminate extrapolation or guarantee better prediction.

Trait acquisition writes `<table>.schema.json` beside the TSV, containing the
declared value types and a SHA-256 fingerprint of the exact table bytes. Keep
these files together. Both association and selection use this schema: `all`
selects numeric/binary traits and excludes declared text/categorical traits,
including categories encoded as numbers. Each result bundle contains
`trait_selection.tsv` with the type, selection status and reason for every column.
An explicitly requested text/category trait fails with an encoding instruction;
create a meaningful numeric/binary column before analyzing it. The schema does
not choose response distributions or transform responses. Binary-source
aggregations such as `mean` or `sum` can produce fractions/counts; choose the
response family for the resulting values explicitly.

Legacy or manually supplied tables without a schema retain strict numeric
validation. For a mixed legacy table, explicitly select its numeric columns;
unparseable values are never silently classified as text or excluded. A stale
schema, duplicate/empty column names, malformed rows, and invalid predictor
counts fail before fitting. Predictor counts must be finite non-negative
integers; an invalid count is not treated as a missing species. After editing a
generated table, regenerate its schema with the declared types, rather than
reusing a fingerprint from another version of the table.

### Binary tests and adjustment

```bash
orthogroup_copy_number_trait_binomial_inference="wald"
orthogroup_copy_number_trait_binomial_replicates=999
orthogroup_copy_number_trait_binomial_seed=1
orthogroup_copy_number_trait_adjustment_scope="estimable"
```

These defaults use unpenalized Wald tests. With up to 500 observed tips,
the NWKIT Python `BinaryScan` interface shares the tree factorization across
separate slope fits. A variance estimate at a search bound or unreliable
curvature precludes a Wald P-value and interval. Inspect `status`,
`inference_status` and optimizer diagnostics. Larger cohorts use sparse
Wald fitting and reject other binary methods.

Optional methods need calibration for the study design, especially with few
independent transitions or variance estimates at a bound.

| Method | Statistic and reference distribution |
|---|---|
| `likelihood-ratio` | Twice the log-likelihood gain, asymptotic chi-square with one degree of freedom |
| `null-bootstrap` | Same gain with both models refitted to each simulated response |
| `score` | Squared slope score divided by efficient observed information, asymptotic chi-square |
| `score-bootstrap` | Signed raw score with a two-sided empirical test using shared refitted nulls |
| `conditional-ctmc` | Two phylogenetic correlations compared to simulated traits with matching positive tip and clade counts |
| `conditional-ctmc-multiple` | Same correlations, direct source conditioning when requested, additional finite-pool comparisons |

Score methods report the null fit and leave slope estimates empty. Only
Wald tests report slope intervals. Bootstrap P-values have a minimum of
`1 / (replicates + 1)`. Choose the count before analysis with the intended
multiple-testing threshold in mind. Failed simulations are never redrawn.
BUSCO sensitivity analyses use the same binary settings.

The experimental `conditional-ctmc` method uses NWKIT's
`ConditionalBinaryNull` on a rooted bifurcating tree. A stationary two-state
Markov model samples patterns with the observed number of positive tips and
maximal all-positive subtrees, including singletons. The latter count can
differ from the number of gains when ancestral states are uncertain or losses
occur. Rates per mean tree height are 0.25, 1, 4 and 16, crossed with state-1
frequencies 0.2, 0.5 and 0.8. Equal prior weights are updated by the probability
of the two counts.

With normalized Brownian shared history K, the two correlations use
`K + 0.1 I` and `K + I`. The test reports the larger two-sided Monte Carlo
P-value and the weaker signed correlation. On sign disagreement it returns
P = 1 and statistic = 0. It uses the binary replicate count and seed above.
The `optimizer_message` field records both counts and component results.
No logit model is fitted. Slope, interval and log-likelihood fields stay empty.
The [quality sensitivity stage](copy-number-quality-diagnostics.md#source-and-completeness-in-conditional-ctmc)
can adjust both correlations for BUSCO completeness and condition on the
positive count within each sequence source. Check `effective_replicates` in
the diagnostic field for the number of matching simulations. The primary
association table remains unadjusted for these quality covariates.

Global and per-trait BH adjustments count successful finite tests by default.
Use `planned` to count all selected tests, including skipped and unavailable
ones, in each family of tests. Missing P-values and adjusted values stay
missing. The significant table uses the global adjusted P-value cutoff.
Quality sensitivity analyses always count the planned tests per variant.

### Experimental multiple-testing comparisons

To request all comparisons, set the existing binary method option.
Choose the simulation count, family and alpha before viewing results.

```bash
orthogroup_copy_number_trait_response_families="carnivory=binomial"
orthogroup_copy_number_trait_binomial_inference="conditional-ctmc-multiple"
orthogroup_copy_number_trait_binomial_replicates=19999
orthogroup_copy_number_trait_binomial_seed=17
orthogroup_copy_number_trait_adjustment_scope="planned"
```

This requires NWKIT's `conditional_multiple.test_family`. The raw test
remains in `pval`. The original global, per-trait and quality adjustments
and the significant-file rule above continue to use that value.
The extra `ctmc_` comparisons each cover one binary trait and one variant.
They always count planned OGs, even when the primary adjustment scope is
`estimable`. Their adjusted values must not be adjusted again. Missing
estimates stay empty. No joint correction across variants is implied.

| Suffix after `ctmc_` | Meaning |
|---|---|
| `planned`, `alpha` | Family size including unavailable tests, and comparison level |
| `raw_bh`, `raw_by` | Ordinary BH and BY adjustments |
| `calibrated_p`, `calibrated_bh` | Inclusive within-OG consensus rank divided by pool size, then exploratory BH |
| `discrete_by` | BY step-up using the average conditional CDF at the raw P-value |
| `minimum_p` | Smallest observed or simulated raw P-value in this pool |
| `tarone_k`, `tarone_testable`, `tarone_reject` | Tarone divisor, number of attainable tests and 0/1 decision at P ≤ alpha/k |
| `discrete_bonferroni`, `minp` | Capped sum of conditional CDFs and shared-row minimum-P adjustment |

#### How recalibration works within one OG

Pool the observed trait with all simulated traits. Treat each row in turn
as the observation and compute its two inclusive tail ranks against the
same pool. Divide the larger rank by the pool size to get the row's raw
P-value. Use one if the signs disagree or either correlation is zero.
Keep repeated rows, including ties with the observation.

For example, suppose the two component P-values are 0.010 and 0.005 in a
pool of 1,000 rows and the signs agree. The observed `pval` is 0.010.
If just three rows, including the observation, have a combined raw value
at most 0.010, then `ctmc_calibrated_p` is 3/1,000 = 0.003. This counts
how often both components meet the cutoff with agreeing signs. It avoids
assuming independence between the two weightings. Only after repeating
this calculation for each OG does BH produce `ctmc_calibrated_bh`.

#### Choosing an error criterion

BH, BY and discrete BY target false discovery rate.
Tarone and discrete Bonferroni target familywise error. Treat minP as a
global-null comparison. The discrete BY bound allows dependent OGs given
valid conditional null CDFs. Shared phenotypes, mixed alternatives and
observation bias can violate that condition. Simulate those conditions
before interpreting hits. The finite-pool minimum changes with simulation
budget and seed. Never substitute the Tarone divisor into BH.

Ranking uses up to four workers within `GG_TASK_CPUS`. The two response
matrices alone require 16 × tips × (replicates + 1) bytes. Source-specific
pruning can require substantial additional memory. NWKIT rejects a dense
stratified root workspace above 512 MiB. See the NWKIT phylogenetic
regression guide for the model, resource limits and conditional bound.

### Result fields

The result adds `response_family`, `link_function` and `coefficient_penalty`.
`covariance_estimator` is Gaussian REML or Laplace ML as appropriate. The old
PCC and OLS slope remain descriptive summaries; they do not define the GLMM
test. Non-Gaussian fields such as R-squared follow NWKIT's definitions or may be
unavailable. Distributions, mapping and NWKIT source identity are part of the
artifact provenance contract.

## Exploratory joint selection

```bash
run_orthogroup_copy_number_trait_selection=1
orthogroup_copy_number_trait="height,present,other_copy_count"
orthogroup_copy_number_trait_response_families="height=gaussian,present=binomial,other_copy_count=negative-binomial"
orthogroup_copy_number_trait_selection_folds="input/species_trait/phylogenetic_folds.tsv"
orthogroup_copy_number_trait_selection_strengths="1,0.1,0.01"
orthogroup_copy_number_trait_selection_l1_ratios="1,0.5"
orthogroup_copy_number_trait_selection_prediction="conditional"
```

The folds file is workspace-relative or absolute and has `leaf_name` and `fold`
columns. Supply at least three phylogenetic groups. Each nested training split
must have at least four tips and a variable trait (both binary classes for
binomial). Grouping does not imply phylogenetic independence. Choose biologically
meaningful clades rather than grouping on the observed trait.

This stage calls `nwkit regress-select` and fits all selected orthogroups jointly.
It supports lasso (`l1_ratio=1`) and elastic net (`0<l1_ratio<1`), with an
unpenalized intercept. Scaling, exclusion of constant predictors and fitting
occur inside each training fold. Nested group CV tunes penalties internally,
then evaluates untouched outer groups. The full-data model is tuned separately.
The generic NWKIT command also supports prespecified unpenalized covariates;
the GeneGalleon adapter currently supplies only orthogroup predictors.

Both stages share `orthogroup_copy_number_trait_family_ids`,
`orthogroup_copy_number_trait_family_file` and
`orthogroup_copy_number_trait_max_families`. These are user-defined scope
restrictions, not a P-value filter. Do not feed in candidates selected using the
same trait data and then describe nested-CV performance as free of that screening
bias. The matrix-preparation stage runs when selection alone is enabled.

Missing response species are excluded per trait and counted in the manifest.
Both stages preserve the original tree root, shared ancestral branches and
double-precision branch lengths when excluding species, so subsetting does not
change the retained species' Brownian covariance. Selection input tables reject
empty/duplicate headers and rows with inconsistent field counts.
Predictor counts must be finite non-negative integers. All tree species must
have a fold assignment. The adapter uses a predictor-name file to support
large OG sets without command-line length limits. Current NWKIT selection uses
a dense covariance and accepts at most 500 analyzed species per trait; predictor
count can exceed species count. No job is launched by merely changing these
default-off settings.

`conditional` prediction includes the training random-effect mode projected
through the tree covariance; `fixed` uses only fixed effects. Both apply the
inverse link to a plug-in predictor rather than integrating latent uncertainty.
They evaluate different prediction tasks. Count scores are squared error and
binary scores are log loss. Outer-fold baseline predictions use the same tree
without the orthogroup predictors, allowing predictive improvement to be assessed.
The mean nested-CV loss is descriptive predictive
performance, not a coefficient hypothesis test.

Outputs are under
`workspace/output/genome_evolution/orthogroup_copy_number/trait_selection/`:

- `manifest.tsv`: traits, response families, analyzed/missing species counts
  and current result prefixes (`trait_0001`, etc.). This manifest is authoritative
  for the current run; files from older prefixes are not implicitly current.
- `predictors.tsv`: internal predictor names mapped to original orthogroup IDs.
- Per trait: `.coefficients.tsv`, `.path.tsv`, `.cv.tsv`, `.predictions.tsv`,
  `.stability.tsv` and `.metadata.json`. Coefficient/path/stability tables also
  include `Orthogroup` for direct interpretation.

Every trait must complete before the adapter publishes the bundle. Handled
fitting or write failures preserve previous outputs. The whole output directory
is covered by provenance so deleted or changed members invalidate the cache.
Unrelated and historical files are preserved.

No post-selection P-values, adjusted P-values or confidence intervals are
produced. Outer-fold selection frequency is descriptive, not formal FDR control.
In particular, refitting selected OGs and applying BH does not repair selection
bias. Selection-aware inference is reserved for a separately validated extension;
existing fixed-model bootstrap tests do not account for this selection process.

When joint selection is the only enabled workflow step (all other `run_*`
settings are zero), the entrypoint accepts existing dated-tree, selected
copy-number and trait inputs without requiring CDS/protein FASTA files. Mixed
runs retain their normal sequence-input validation.

## Confidence intervals and calibration

Result tables preserve `confidence_interval_lower`, `confidence_interval_upper`,
and `confidence_level=0.95` from NWKIT. Intervals are pointwise on the model's
coefficient/link scale, not simultaneous intervals adjusted by global BH.
Significance continues to use the global adjusted P value. See
[regression calibration](regression-calibration.md) for small-sample evidence and limitations.


GBIF observation responses require explicit trait selection and the generated
hash-bound metadata. `all` excludes them, including custom column aliases.
Both individual PGLS and nested-CV selection mask incomplete acquisitions and
publish `selected_species_traits.tsv`, its metadata, and `species_trait_input.json`.
Selection's per-trait metadata also records the input audit. See
[GBIF observation traits](gbif-observation-traits.md) for the interpretation and
acquisition rules; these associations concern retained records, not true ranges.

## Unsupervised discovery of co-changing orthogroups

For discovery without an upper limit on family size, start from the
**full** annotated count table and a rooted bifurcating tree with branch
lengths. Use a GeneGalleon runtime with NWKIT's extended `copy_modules` API.

```bash
python workflow/support/orthogroup_copy_number_modules.py \
  --annotated-counts Orthogroups.GeneCount.annotated.tsv \
  --tree dated_species_tree.nwk --outdir copy_modules
```

Use the original column order (`Orthogroup`, species counts, `Total`, then
representative `geneid_*` and `besthit_*` fields). The helper checks every
total and requires a hit in at least one representative (empty, `-` and
`NA` are missing). It applies `--min-genes 4`, `--min-species 2` and
`--min-percent-species-coverage 50` across the full catalog **before**
retaining the tree species. Set these to match the original analysis,
for example `--min-percent-species-coverage 25`. All tree species must
be present. The optional `--max-genes 1000` retains totals up to and
including 1,000. These options affect only this standalone analysis.
Selection by hit availability can bias the families under study.

- `selection.tsv` records input and retained sizes plus the selection
  settings. A missing upper bound means unlimited.
- `module_catalog.tsv` contains the selected IDs, counts for the tree
  species and all hit columns for functional annotation. Use a separate
  output directory for each run.

Alternatively, pass `--copy-number orthogroup_copy_number.tsv` for an
already prepared matrix with `Orthogroup` and one nonnegative integer
count per tree tip. The optional `besthit_0.95` column is ignored. This
mode cannot recover families previously removed from a selected table.
Resolve missing counts upstream. A zero records non-detection, which
can reflect sequencing or assembly quality.

NWKIT estimates the probability of an increase or decrease between branch
endpoints in two separate analyses. Presence distinguishes zero from a
positive count. Dosage uses bins 0, 1, 2–3, 4–7, 8–15, 16–31 and
successive doubling intervals ending in 1024–2047 and 2048+. The last
bin starts at `--dosage-top` (a power of two from 16 to `2**52`). Counts
above it are retained. All refits share this same boundary. Set
`--dosage-top 16` to reproduce the previous six-state model. Extending
the state space changes the root prior and endpoint transition rates,
so even families with low counts may change module membership. Discovery
removes the mean branch pattern across variable groups and uses average
linkage on cosine distances between signed residual profiles. Choose the
cut and minimum size before examining traits (defaults `--cut 0.35` and
`--minimum 5`). Distance storage is quadratic in variable group count.

- `membership.tsv` lists each orthogroup per channel with an empty module
  for unassigned groups. Module identifiers are local to a fit.
- `modules.tsv` gives sizes and the largest single edge's fraction of
  squared signed change. Check for concentration in one lineage.
- `edges.tsv` reports mean posterior probabilities per module and edge.
  These summarize net change. Multiple transitions can go undetected.
- `scores.tsv` averages member-wise standardized detections or log1p
  counts by species. `settings.tsv` records the analysis options.

### Comparing continuous and binned dosage

Repeat the same command in a separate output directory with
`--dosage-model brownian`. The default is `--dosage-model ctmc` (13 dosage
states). Both take raw integer counts. Omit `--dosage-top` with Brownian
motion. The chosen model applies to dosage during discovery, species
subsampling and source-specific refits. Presence retains the binary CTMC.
Check `settings.tsv` for `dosage_model` and the applicable bin limit.

The continuous fit models log(1 + count) on the supplied tree. NWKIT
integrates Gaussian branch increments over an unknown root and a separate
diffusion rate per variable OG. Its edge values are probabilities of a
positive or negative continuous change, summing to one. They cannot be
interpreted as probabilities of a discrete duplication or loss. Zero
counts are observations and the Gaussian model does not model detection
errors or constrain ancestral values to be nonnegative. Dosage scores
still average standardized log(1 + count) over members in both models.

Keep the same input catalog, tree, discovery thresholds and seeds when
comparing models. Match sets of OGs within each channel by Jaccard
similarity. Module numbers can change. Identical thresholds need not yield
the same number of groups or error rates. If selecting associations across
both runs, adjust across both dosage sets and the shared presence set.

### Optional association

For exploratory association append `--traits species_trait.tsv --trait present
--quality quality.tsv`. Both tables use species keys in their first column.
Supply one complete binary trait (0/1), `source_type` (genome or transcriptome)
and `busco_complete_pct` (0–100, variable within sources). NWKIT draws conditional
binary traits preserving the number of maximal positive clades and positive
tips by source. Both phylogenetic correlations adjust for source and BUSCO.
The null generator does not model a continuous BUSCO effect. With concordant
signs the weaker correlation and larger two-sided P value are reported.
Discordant signs give statistic zero and P equal to one. The defaults are
`--replicates 49999 --seed 986101`. BH includes every module across both
channels for this trait, counting non-estimable results as one in the
adjustment and reporting them as NA. `associations.tsv` has only the header
when no trait or no modules are available. Check sensitivity to sampling
and data quality before interpreting repeated evolutionary changes.

### Broader discovery and resampling

Append `--cut 0.72 --min-support 0.35` for an exploratory wider cut with
iterative pruning. At each step NWKIT compares each unit branch profile
with the sum of the others by cosine similarity and subtracts its largest
positive edge contribution. The weakest member is removed until all pass
or too few remain. The default `--min-support 0` disables pruning.
`support.tsv` contains final leave-one-out scores, with NA outside modules.

Use `--stability-replicates 10` to rerun **all** discovery steps on ten
90% species subsamples without replacement. `--seed` controls the draws.
`stability.tsv` records each full module's largest Jaccard index against
any refitted module of the same channel, using zero for no overlap. No
refits run by default. The scores describe sensitivity to taxon sampling.
Small clusters can also arise under independent histories. Neither a high
score nor cross-channel overlap establishes convergent evolution.

### Checking genome and transcriptome sampling

Add `--audit-sources --quality quality.tsv` to the discovery command.
This requires the two quality fields above and works without traits.
The audit runs **after** discovery. It keeps every module, the original
trait tests and their multiplicity correction intact. Use a separate
output directory for each run.

- `source_modules.tsv` reports the screen and its components. Positive
  `source_r` means higher module scores in transcriptomes. The conditional
  test uses the two phylogenetic weights above with BUSCO adjustment
  (omitted when constant), holding the transcriptome count and number
  of maximal transcriptome clades fixed. BH covers both channels together.
  When a binary trait is supplied, `conditioned_*` repeats the diagnostic
  holding transcriptome counts fixed within trait classes and adjusting
  for the trait. This separate BH family does not change the screen.
  Source labels reflect sampling decisions. The model is a sensitivity
  analysis and its P values depend on the assumed label distribution.
- `source_pairs.tsv` lists edge-disjoint comparisons selected without
  scores. Work up the tree, retaining the nearest unmatched descendant
  per subtree (ties by tip name). Pair opposite sources where they meet.
  `median_score_delta` is the median transcriptome minus genome score
  over these pairs. Inspect the list for distant comparisons.
- `source_ogs.tsv` gives detection counts and total copies by source.
  An unavailable source has NA values. With at least five species per
  source, `genome_only` counts OGs detected in at least five genomes
  and zero transcriptomes. `transcriptome_only` is the converse.
- `source_refits.tsv` repeats discovery on all OGs separately for each
  source with at least three tips when both sources occur. It preserves
  the root, branch lengths and discovery settings. `source_strata.tsv`
  reports the best same-channel Jaccard match, shared OG count and number
  still variable. Zero indicates no overlap. NA means no refit. Subsets
  have fewer species and may represent different clades.
- `source_strata.tsv` also describes each fixed module overall and by
  source. `positive_r` is the median Pearson correlation across estimable
  OG pairs, requiring at least ten jointly positive species. Each OG's
  log1p counts are residualized on positive tips against an intercept,
  BUSCO, sampling source when mixed and the species mean log1p count
  over positive OGs unassigned in both channels. Species without this
  background are omitted. Constant profiles and unestimable correlations
  contribute no pairs. `common_r` compares the same pairs estimable in
  both sources. Check pair counts before interpreting these descriptive
  correlations, which do not adjust for phylogeny.

The exploratory `screen` marks a `score` difference at source BH ≤ 0.05,
`coverage` when at least 20% of OGs are exclusive to one source in the
same direction, or `coverage_and_score` for both. Fewer than five contrasts
or an unavailable source test set `limited_comparison`. In the absence
of a flag these cases are `insufficient`, others are `no_flag`.
Check source-specific recovery even for flagged modules. Genuine lineage
differences, assembly redundancy, expression and OG assignment can all
affect these diagnostics. They cannot identify the mechanism.

### Functional annotation after discovery

```bash
python workflow/support/annotate_copy_number_modules.py \
  --membership copy_modules/membership.tsv \
  --copy-number copy_modules/module_catalog.tsv \
  --uniprot reviewed.tsv.gz --outdir copy_modules/functions
```

Supply the complete annotated catalog for the same OG IDs, including
unassigned groups. For prepared matrices, use the corresponding annotated
table (for example `Orthogroups.GeneCount.selected.tsv`). The helper reads all `besthit_*` fields. The reference
is a plain or gzipped [UniProtKB TSV export](https://www.uniprot.org/help/return_fields)
of reviewed proteins with fields `accession,id,go_p,go_f,go_c,xref_pfam`.
It matches `sp|accession|name` by primary accession and plain entry names
by exact identifier. It does not query external services.

- `catalog.tsv` and `member_annotations.tsv` include original hits,
  distinct accessions, unmatched identifiers, the union of Pfam IDs
  and consensus GO labels. A label needs support from at least half of
  the distinct proteins annotated in that GO aspect for the OG.
- `functions.tsv` gives coverage, example hits and up to three shared
  terms per aspect. These descriptions can include nonsignificant terms.
  `n_both_bh05` counts terms passing BH 5% in both counting schemes.
- `enrichment.tsv` reports one-sided hypergeometric tests for explicitly
  listed GO terms of background frequency at least three. No ancestor
  propagation is performed. For each channel and aspect the background
  uses all variable OGs with an annotated hit in that aspect. The OG test
  counts each such group once with its consensus terms. The protein test
  counts each distinct accession once in the background and once in a
  module containing it, using its own GO labels. BH covers both channels,
  all aspects, both units and all eligible module–term combinations in
  this run. Zero-overlap rows are omitted and counted as P equal to one.
  Use `both_units` for agreement across counting schemes.

Best hits provide tentative functional assignments. Shared paralogs,
database coverage and annotation dependence can bias enrichment. The
two counting schemes use the same evidence. Test trait associations
separately on the full prespecified module family.

### Joint detection and dosage sensitivity

For the module helper, `--dosage-model hurdle` uses NWKIT's joint presence
and positive log2 dosage model. Both channels change. Only dosage paths
without a loss contribute to the dosage event probabilities. The tip score
uses standardized positive log counts with zero contribution for nondetections.
Do not set `--dosage-top`. An optional `--false-negative FILE` takes a TSV
with species and false_negative columns (one probability in [0,1) per tip).
The default is zero. The helper saves observation.tsv and subsets the same
assumptions in source audits and stability refits. Specify these independently
of trait labels. Compare plausible assumptions when calibration is unavailable.
BUSCO completeness alone does not calibrate these probabilities.

### Evidence and expansion of frozen modules

Pass `--evidence-replicates 19` to the module helper to repeat discovery
after independent within-stratum edge shuffles. Supply `--quality` to use
source strata. The optional files are:

- `common.tsv` with average changes for variable families per channel
- `shuffle.tsv` with counts and maximum module strength on each reshuffle
- `evidence.tsv` with fixed-set matched tails (99 draws), channel-wide
  shuffle maximum tails, summed member support and the expansion cutoff
- `expansion.tsv` with held-out member scores and each unassigned variable
  family's best target. Proposals exceed the positive held-out cutoff and
  meet the support threshold. No proposal alters the frozen membership.

NWKIT's Copy Modules guide describes the matching bins and predictive
score. A matched set does not repeat selection. Edge shuffles do repeat it
but can break correlations of nearby branches. These diagnostics do not
supply calibrated P values for coevolution. Check recovery in independent
tip subsets and inspect source audits before expanding a module.

### Joint association of fixed runs

For individual families without a module fit, use the
[five or six out of ten recipe](copy-number-convergence.md#five-or-six-out-of-ten).

Supply one or more runs on the same tree and catalog. For example:

```bash
python workflow/support/copy_number_module_branches.py \
  --run discrete=ctmc_out --run continuous=brownian_out --run joint=hurdle_out \
  --tree species.nwk --traits traits.tsv --trait status --quality quality.tsv \
  --common --replicates 49999 --seed 986101 --outdir joint_tests
```

Use separate output directories. Each run needs scores.tsv and edges.tsv
with its ordered descendant-tip identifiers. Use the original tree including
branch lengths. The helper validates edge identities but cannot infer the
original lengths or OG catalog from those files. `--common` additionally
projects out variable-family directions from each run's common.tsv.
Omit it for older runs. Binary trait and quality requirements match the
discovery helper. Source-specific positive totals and the number of maximal
all-positive clades are fixed. In a separate sensitivity run, add
`--match-sizes` to fix their size histogram (1, 2, 3–4, 5–8, ...).
Continuous BUSCO enters the statistics, not the sampling law.

- `tests.tsv` gives simultaneous net change, sustained agreement of
  length-weighted root-to-midpoint changes, and tip concordance. Raw P
  values use two-sided deviations from the conditional mean. maxT compares
  against each draw's largest absolute standardized statistic across all
  supplied modules, runs and tests. BH includes all rows, even repeated
  presence profiles. Identical profiles do not enlarge the maximum.
  The new tip statistic ranks the signed weaker concordant correlation
  directly. Historical associations.tsv retains its two component tests.
- `contributions.tsv` contains the unadjusted simultaneous statistic,
  adjusted gain and loss contributions, the strongest edge and sensitivity
  to removing that edge or each positive clade's incoming edge in turn.
  This does not refit the ancestral states after deleting an edge.
- `randomization.tsv` records settings, distinct simulated tip patterns
  and draws with the observed size histogram. Neither the histogram nor
  the edge probabilities identify the number of actual evolutionary gains.

### Estimate the BUSCO Missing multiplier

Pass an aligned TSV with columns `species` and `busco_missing_pct` to
estimate a single alpha for this catalog. Use percentages (7.5 for 7.5%),
computed as 100 times Missing markers divided by total markers searched.
One minus completeness also includes fragmented markers. Require all tree
tips exactly once, with at least one positive Missing percentage.
Use a separate directory for each run so optional tables from earlier
analyses cannot be mistaken for new results.

```bash
python workflow/support/orthogroup_copy_number_modules.py \
  --tree species.nwk --copy-number counts.tsv --dosage-model hurdle \
  --fit-busco-alpha missing.tsv --calibration-folds 5 --seed 986101 \
  --minimum 5 --cut 0.72 --min-support 0.35 --outdir calibrated
```

NWKIT scores each candidate by holding out each tip's observed count
before predicting detection from the other tips. The three rate weights
exclude that count as well. The scale minimizes binary log loss, with no
trait or annotation information. The default five outer OG folds evaluate
scale selection on families outside the training set. Choose at least two
folds and at most the number of selected families. Calibration is optional
and mutually exclusive with `--false-negative`.

- `alpha_profile.tsv` lists the full-catalog objective and selected scale.
- `alpha_families.tsv` records each family's outer fold. `alpha_folds.tsv`
  gives training-only scales and test losses. Weight by test_ogs to combine
  unequal folds. Smaller log loss and Brier score are better.
- `alpha_species.tsv` reports each tip's original percentage, full-fit alpha
  and out-of-fold predictions and scores. Check the predicted and observed
  zero rates, especially by source type.
- `observation.tsv` records the fitted probabilities (alpha times the
  percentage divided by 100). To reproduce the fit, supply this file with
  `--false-negative` instead of re-estimating alpha. Source and stability
  refits subset the same full-fit probabilities without retuning.

Scores are conditional on the selected catalog. They measure prediction of
recorded zeros. Real gene loss, incomplete detection and sampling bias can
remain confounded. Inspect the objective around the selected scale and
report flat profiles or boundary estimates.

### Primary trait analysis with estimated detection errors

Fit the multiplier separately for each catalog, using the command above.
Keep the resulting species-specific probabilities fixed when testing the
discovered modules. For a primary analysis of this model alone, supply
only its output directory to the branch test:

```bash
python workflow/support/copy_number_module_branches.py \
  --run calibrated=calibrated --tree species.nwk \
  --traits traits.tsv --trait status --quality quality.tsv \
  --replicates 49999 --seed 986101 --outdir primary_branch
```

The maximum statistic then covers the tip, simultaneous and sustained
tests for every presence and positive-dosage module from this one fit.
The calibration grid and outer folds evaluate prediction and do not enter
the trait-test family. Choose this scope before examining associations.
