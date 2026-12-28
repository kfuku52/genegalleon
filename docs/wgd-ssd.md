# Native WGD Candidates and Duplication Origins

This experimental analysis infers species-branch candidates from gene counts;
known WGD events are not required inputs. It combines native NWKIT DL+genome
multiplication inference, LOCUSKIT unquota self-synteny, CDSKIT YN00 dS,
and NWKIT multiple-outgroup Ks correction. DupGen_finder, Whale, and ksrates
are not runtime dependencies.

See [optional WGD timing diagnostics](wgd-timing-diagnostics.md).

## Inputs and Execution

Use an updated GeneGalleon runtime containing the new `nwkit wgd-count`,
`nwkit ksrate`, and LOCUSKIT raw self-evidence commands. Local development
validation can mount the owned source repositories read-only using
`GENEGALLEON_DOCKER_EXTRA_BINDS` and set `PYTHONPATH`; this does not update an
existing image or establish SIF compatibility.

In the editable block of `workflow/gg_genome_evolution_entrypoint.sh`, set
`genome_evolution_mode="wgd"`, then run that entrypoint in the usual runtime.
This standalone mode leaves existing species-tree and OrthoFinder outputs
untouched. Alternatively set `run_wgd_ssd=1` in `all` mode.

Default inputs are:

- `output/species_tree/species_tree_summary/dated_species_tree.nwk`, otherwise
  the existing `undated_species_tree.nwk`. The tree must be rooted, have unique
  tip names, and have nonnegative branch lengths. Count-model rates use these
  branch units; an undated input does not produce absolute WGD ages.
  Rootedness is read automatically: `[&U]` and root NHX `nwkit_rooted=no` or
  `unknown` are rejected, even for a binary top-level node. An unmarked binary
  root retains NWKIT's legacy rooted interpretation; a root polytomy needs an
  explicit `[&R]` or root NHX `nwkit_rooted=yes` declaration. These declarations
  identify the supplied root; the stage does not reroot or arbitrarily orient a tree.
- `output/orthofinder/Orthogroups/Orthogroups.GeneCount.tsv` and matching
  `Orthogroups.tsv`. Override with `wgd_counts_file` and `wgd_members_file`.
  Species columns must match the full tree. Count-dependent prior filtering
  is not modeled: do not use copy-number-selected families for confirmatory
  inference. Counts and memberships must represent one copy per gene locus,
  not alternative transcript isoforms. A missing count is not zero.
- Optional `input/wgd_genomes.tsv`. Without this file, statistically
  supported candidates can be reported from gene-family counts alone.
  Individual gene duplication origins remain unresolved.

The genome manifest contains unique species-tree tips, with these columns:

```text
species                 mode      fasta   gff   cds   feature   attribute
Arabidopsis_thaliana     cds
Oryza_sativa            protein
```

Use actual tabs. Only `species` is mandatory; `mode` defaults to the configured
CDS/protein mode. Empty FASTA/GFF fields use the existing exact-species input
discovery in `input/species_cds`, `species_protein`, and `species_gff`.
Explicit paths are relative to the workspace, or absolute. An explicit `cds`
path can supply matching CDS for protein inputs. No CDS means no Ks for that
species, not a fabricated zero. The species genetic-code table and configured
default code apply, as in other sequence stages. Contrasts between different
genetic codes are not estimated in this initial integration.

GFF identifiers must map unambiguously to FASTA IDs. The longest annotated
locus isoform is used; discarded isoforms and unmapped gene-tree tips do not
receive confident origin labels. CDS translations must exactly match the
selected proteins. Gene membership IDs must be the canonical species-prefixed
IDs used by the workflow and belong to their declared species column. Duplicate
count families, malformed counts, and inconsistent `Total` columns are errors.
Before fitting counts, supplied annotations are checked for multiple membership
IDs from the same locus, even when they were split across families or lack a
supplied sequence. Correct representative-locus membership/count inputs are
required; synteny's isoform selection does not silently rewrite family counts.
Without a genome annotation this contract remains the input provider's responsibility.

## Candidate Inference

Set `wgd_gene_trees_file` to a rooted GeneGalleon family-tree ZIP (members
ending in `_root.nwk`) to select the alternative duplication-score mode.
This mode uses canonical species-prefixed tips and scores internal non-root
branches without fitting the count model. A family is eligible when its tree
includes every daughter lineage and at least one species from the immediate
sister lineage. It supports the branch when a binary duplication spans that
exact clade, with every daughter lineage represented in both copy groups.
Each family votes at most once per branch. `wgd_min_duplication_score`
(default `0.01`) is the minimum supporting / eligible fraction. This is
an exploratory score, not a P-value, and the result depends on family
selection, taxon coverage, and gene-tree rooting. The duplication score
alone does not classify terminal events. See the
[self-synteny screen](#primary-screen-combining-self-synteny-and-rooted-trees)
for all branches. At least one descendant species in every daughter
lineage must have observable synteny for a combined assessment.
With insufficient synteny opportunity, passing branches
are labeled `duplication-only-candidate`; with matching synteny, they are
`duplication-and-synteny-candidate`. Neither label assigns a gene origin.
This mode writes `duplication_candidates.tsv` instead of the count-model
outputs and cannot be used with the native per-gene tree likelihood.
Optionally provide a GeneRax UFBoot tree ZIP as `wgd_cross_tree_support_file`,
with or without cross-species synteny. `duplication_tree_support.tsv` counts
each voting family once per branch, separating absent trees, different leaf
sets, and missing exact split support. The last three columns count families
with at least one matching duplication whose own split and both copy splits
all have UFBoot support at or above 50, 70, or 95. These are descriptive
levels, not WGD significance thresholds or a test of the root position.

Set `wgd_duplication_taxon_holdout=1` to write
`duplication_taxon_holdout.tsv`. For each original branch and excluded species,
it reports eligible and voting families and gains and losses relative to the
full scan. A branch is unidentifiable if the excluded species was its only
representative in a daughter group or the immediate sister group. If no
families are eligible, the score is `NA`, not zero. The audit prunes the
archived topology in memory; it does not re-infer gene trees, change calls, or
provide a P-value.

Set `wgd_duplication_coverage_audit=1` to write
`duplication_coverage.tsv`. It splits eligible families by whether all
descendant species of the branch are present in their archived tree and
reports a complete-case score. For partially covered families, a separate
score counts duplications whose species set equals the branch's observed
descendants, with both copy groups still covering every daughter lineage.
The immediate sister lineage must still be represented. This sensitivity
check can recover votes lost to missing taxa, but presence-dependent
selection, gene-tree error, and sparse sampling can also change these
scores. It does not alter default calls or provide a P-value.

Set `wgd_duplication_root_audit=1` to write
`duplication_root_orientations.tsv`. For each family, examine which binary
duplications could appear by changing only the root direction on its
existing topology, without rearranging splits or resolving polytomies.
Report the number of extra eligible families and how many already vote on
a different branch under the archived root. The any-orientation score is a
descriptive upper bound on votes on one branch, not a preferred rooting,
a root confidence interval, or a replacement for the archived-root score.

Set `wgd_duplication_copy_split_audit=1` to write `duplication_copy_splits.tsv`.
It counts voting families with a node that retains at least one identical
species in both copies of every daughter lineage, identical species sets
in both copies, or the original species daughter split in both immediate
copy clades. The last criterion is exact, not a test of unresolved gene
nodes or deeper splits. The joint column requires both reciprocal retention
and both matching splits at the same duplication node. Families count once
per branch and criterion. True WGD with reciprocal gene loss, incomplete
sampling, or gene-tree discordance can fail these checks; no calls change.

`wgd_duplication_family_panels` optionally partitions the gene-tree archive
into 2 to 64 disjoint panels by a seeded hash of the family ID. This makes
the assignment independent of archive order and keeps all eligible and
supporting votes from a family together. The per-panel and summary tables
record sample sizes, branch scores, and how often the configured cutoff is
met. An untestable panel is not a negative. Panel agreement is not a
P-value, particularly for linked families, and does not change WGD calls.
The same setting writes `duplication_family_size_strata.tsv`: scores by
archived tree tip count (below 20, 20-34, 35-59, or at least 60) and by
tips per observed species (cut points 1, 1.25, 1.75, and 2.5). Each metric
partitions the same families and preserves the branch-specific eligibility
rule. Large or copy-rich families have more opportunities to generate a
vote; the strata describe sensitivity, not independent trees or P-values.

### Primary screen combining self-synteny and rooted trees

Set `wgd_gene_trees_file` and provide genome inputs or existing self
comparisons in `wgd_cross_synteny_file` (the format below accepts self
rows alone). With a dated species tree and sufficient marker evidence,
the default [genome-level screen](#hierarchical-age-and-genome-calibration)
tests each genome separately and requires enrichment in each daughter
lineage. The model learns the decline in gene-order conservation with
age and partially pools genome effects. Genome quality is reported
separately. Set `wgd_block_hierarchy=0` to restore the previous
[age-weighted score](#age-weighting) as the primary screen. The input archive still selects
rooted-tree mode. Omitting it keeps gene-count mode.

Use `primary_branch_evidence` and `primary_branch_assessment` in
`summary.json` to locate the table and decision column. Each non-root
branch has one row, including tips. `num_primary_supported` counts
the corresponding candidates. `wgd_self_tree.pdf` and `wgd_self_tree.png`
show the primary result. In the PDF, a diamond marks each branch with
a primary call of `supported`, independently of the estimated copy depth.
The marker position along the branch does not indicate timing.
The PDF uses a fixed 7.2-inch width, 8 pt
Helvetica and 9.25 pt per single-line row. The genome screen reports
clean OGs, the eligible count, the adjusted P value, the fewest block
components across daughters and the old age-based result. Score
columns are percentages. Adjusted P values are on the 0 to 1 scale.
The Ks column becomes a footnote when no pairs could be placed.
The PNG retains its wider layout. Replotting verifies the saved table hashes.
The basic `self_tree_branches.tsv` and `num_self_tree_supported` remain
available for comparison. Existing internal-branch, count-model and
gene-origin outputs retain their original definitions.

Use exact OrthoFinder membership and tree gene IDs. For a species provided
twice the native genome takes precedence, with annotation ranks and optional
Ks. Precomputed self rows use BED order and intervals. Within a genome,
discard self, same-locus, overlapping and immediately adjacent pairs.
Each eligible OG has a representative in a sister lineage and at least
one positioned gene in each daughter lineage, or in the focal tip.
`complete_families` counts the subset containing every descendant taxon.
Branches lacking genome coverage on a required side or any eligible
family have an unavailable score.

For each self pair, compare the species under its common ancestor with
the branch descendants **present anywhere in this rooted OG tree**.
Require exact agreement with that intersection. A species present elsewhere
in the OG cannot be discarded to rescue a match. The original sister and
each original daughter lineage must still be represented. Require two
copy groups, each covering every daughter lineage. `matched_families` counts OGs with such
pairs. A supporting OG also needs pairs from **every** daughter lineage
at the **same** duplication node. One pair can suffice at a tip.
`self_tree_pairs.tsv` records matched pairs, this replication flag and
whether every descendant was observed (`complete_family`). An OG
contributes at most one vote per branch.

The default matching rule is recorded as `observed_descendants` in
`summary.json`. The supporting count is the sum of
`complete_supporting_families` and `partial_supporting_families`.
For sensitivity analysis, divide the complete votes by the complete OG
count (`complete_case_score`) or by all eligible OGs (`strict_score`,
the prior score). Both are unavailable if there are no complete OGs.
The basic score remains estimable when only partial OGs are eligible.
Complete OGs may be enriched in conserved or copy-rich families.

`self_tree_score` is supporting OGs divided by eligible OGs. The basic
screen requires a score of at least `wgd_min_duplication_score` (default
0.01). The `wgd_min_blocks` setting (default 3) sets the minimum number
of supporting OGs and the minimum number of block components in each
daughter lineage or focal tip. Blocks sharing matched loci are joined
within a genome. `localized` denotes insufficient spread despite meeting
the OG criteria. `worst_one_component_score` removes the component losing
the most votes on one side, keeping the denominator fixed. These components
can still be linked. A passing score is a WGD candidate. Root errors,
segmental duplications and loss of older copies can mimic terminal events.
Deep branches with missing taxa or eroded synteny can have low sensitivity.

Ks is supplementary. For replicated pairs the Ks columns count same-branch,
other-branch and unavailable placements. Only positive, interval-supported
native Ks measurements contribute to the first two counts. BED-only pairs
have no native Ks. Neither the Ks results nor a count overlay changes the
primary screen.

#### Block concordance and ancestor competition

The basic assessment stays available. The accompanying block screen
asks how much evidence remains if neighbouring OGs must agree on a
branch. Neither screen uses Ks to accept or reject a pair.

- `self_tree_blocks.tsv` has a row per genome, self block and branch with
  replicated evidence. Each distinct OG votes once per branch and block.
  `family_ids` lists these OGs. `ancestor_families` is the union count
  across all strictly older branches in this block. A unique highest
  count of at least three gives a `leading_branch_id`. The placement is
  `concordant` for one represented branch, `mixed` if a leader has
  competition, `tie` for equal maxima and `sparse` if no count reaches
  three. A mixed block may contain more than one duplication.
- In `self_tree_branches.tsv`, `dense_block_families` counts OGs supported
  in blocks with at least three OGs for the focal branch.
  `block_supporting_families` adds a second requirement. No **other**
  OG may support an ancestral branch in that block. A pair can qualify
  through any one of its blocks. At either step an internal branch must
  retain pairs from every daughter at the same gene-tree duplication.
  The main denominator stays fixed. The surviving links determine
  `block_fewest_components`. `block_score` and `block_assessment` use
  the same score and spread cutoffs as the basic screen.
- A basic candidate failing this sensitivity check has
  `block_sensitive=1` and appears in orange in the basic plot. `block_review`
  distinguishes failure of the OG count or score under the density rule
  (`sparse_blocks`), subsequent loss under the ancestor rule
  (`ancestor_conflict`), and insufficient spread despite a passing count
  and score (`limited_spread`). Missing genomes remain unassessed.
  `SelfTreeScan.rows` accepts `min_block_families` and
  `max_ancestor_families` for sensitivity analyses. Both values are
  recorded in the branch table. The defaults of three and zero are
  exploratory. Erosion of ancient blocks, fragmentation and superimposed
  duplications can all reduce support. No OG or genome is removed.

#### Outgroup synteny depth

GeneGalleon estimates retained synteny depth on supported paths by default
when the rooted gene trees and self-screen genomes are available. The
weighted estimate appears in `depth_consensus.tsv` and the self-tree plot.
Depth leaves WGD calls, Ks, gene origins and count model parameters unchanged.

Set `wgd_depth_reference_mode` (planner option `--depth-reference-mode`)
to control the inputs and cost.

| Mode | Behavior |
| --- | --- |
| `if_available` (default) | Automatically select and weight references for native genomes with rooted trees or an explicit depth genome panel. A stand-alone depth anchor manifest keeps its supplied directions. Count-only runs and tree screens without usable inputs skip depth. |
| `auto` | Require automatic selection. With native genomes, use this to treat a stand-alone depth anchor manifest as a cache. |
| `manual` | Use only explicitly supplied directions. With no depth anchors, skip the depth analysis. |

**Automatic selection.** Native self screens use their generated BED and
protein files directly. For a precomputed self screen, supply
`wgd_depth_genomes_file` (`--depth-genomes`), with one row per
available genome. This explicit panel takes precedence over native sources.

```tsv
species	bed	protein	alignment_bed	risk
Ref_one	ref.placed.bed	ref.pep	ref.bed	0
Target_two	target.bed	target.pep		0
```

Use species-prefixed final locus IDs and plain protein FASTA. The optional
`alignment_bed` is the full self-screen BED matching the proteins. It defaults
to `bed`. Use `bed` to restrict depth to whole placed contigs from that BED.
Optional `risk` is 0 by default. Use 1 to deprioritize a genome with an
assembly warning such as suspected haplotigs. The selector does not diagnose
haplotigs from protein sequences.

1. Use the primary calls. For each supported event select one target per
   available daughter, or the focal tip, with no further supported event.
   Exclude references inside the clade, across a second supported event on
   the target path, or with fewer than two contigs supplying full windows.
2. `depth_genomes.tsv` records the fraction of alignment loci on retained
   contigs with at least 100 genes, multiplied by the fraction of conserved
   OGs represented in the BED. Conserved OGs have a single copy in a strict
   majority of panel genomes. Each contributes at most once per genome.
   With no such OGs use the contig fraction alone.
3. Prefer targets with fewer warnings, higher quality and shorter paths.
   Rank references by the number of intervening supported events plus
   warnings on the reference path. Warnings include `age_sensitive`,
   `tree_dominated` and the genome risk flag. Within a tier, prefer a new
   species split, then minimize reference-to-split distance divided by
   quality. Break ties by higher quality and species name. The input tree
   provides branch lengths. `depth_selection.tsv` records eligibility,
   ranks and exclusions before measuring any depth.
4. Compare the first two references with each selected target. If any
   comparison lacks a repeated depth, all show only depth one, or depths
   disagree, add the pre-ranked third reference if available. Keep the
   original comparisons. `depth_comparisons.tsv` records direction, round,
   trigger, source and anchor hash. Several references can share ancestry.
   A count of comparisons does not imply independent replicates.

Automatic mode uses matching directions from `wgd_depth_synteny_file` when
supplied. Unselected rows do not vote. Check that supplied anchors use
the same final proteins and alignment parameters. The workflow validates
BED agreement and hashes the inputs. For missing pairs it runs DIAMOND
blastp in ultra-sensitive mode and JCVI ortholog on the full alignment
set (cscore 0.7, minimum size 4, distance 20). It keeps direct anchors
under `depth_anchors/` and revisits only requested families in the validated
archive. Each round needs at most one comparison per reference and target.

Automatic selection can launch additional full-proteome alignments.
Within the allocated CPU budget (`GG_TASK_CPUS` or `run --cpus`), the depth
stage uses at most one process per genome for validation, track finding
and batched tree checks. Each phase runs separately. Missing alignments
share the CPU budget across up to four concurrent DIAMOND/JCVI jobs,
allowing at least eight threads per job when splitting. Each needs its
own working memory and scratch space. Lower the CPU allocation to reduce
concurrent memory use. Cached comparisons require no new alignments.

**Manual selection.** Set `wgd_depth_synteny_file` (`--depth-synteny`)
to supply directions. Manual analysis shares the primary gene-tree scan.
Automatic and manual selection accept the same five
columns as the cross manifest. Each pair has a direction. Put the reference in `species_a`
and the target in `species_b`. Use separate species, one BED per species,
one row per species pair, and direct unquotaed JCVI anchors in BED order
(a then b, original `###` blocks, plain or gzip). BED coordinates and gene
IDs must describe the same final representatives used in the OG table.
Inputs can be absolute or relative to the workspace.

```tsv
species_a	species_b	bed_a	bed_b	anchors
Ref_one	Target_two	ref.bed	target.bed	ref.target.anchors
```

Choose references that diverged before the candidate event, preferably
with few intervening events and chromosome-scale coordinates. Include
multiple references for a tip and targets on both sides of an internal
branch. Reference duplications and loss can create ambiguous comparisons.
Use placed chromosomes when possible. Separate fragments of a broken
chromosome can inflate depth and fusions can lower it.

- `depth_tracks.tsv` retains a single longest collinear track per target
  contig per complete 100-gene reference window. Within each JCVI block
  use same-OG pairs, select one pair per OG nearest to its median ranks,
  and require a forward or reverse chain of at least four OGs spanning
  at least eight rank steps on each genome and straddling reference gene
  50. Ranks are 1-based and the target endpoints preserve orientation.
  Ties between blocks favor the first in the file. For each selected pair,
  count tree support only if the two child clades of its gene-tree MRCA
  fall on opposite sides of the reference–target species split. Missing
  trees or copies contribute no votes. The table distinguishes tested and
  supporting OGs.
- `depth_windows.tsv` includes uncovered windows, raw depth and counts
  requiring one, two or three supporting OGs per track. Two is the
  exploratory primary cutoff. `depth_pairs.tsv` reports the full depth
  histogram, peak support and the highest depth reached on at least two
  distinct reference contigs (`repeated_depth`). A single peak cannot set
  this value. Zero qualifying windows yield `NA` for repeated depth.
- `depth_branches.tsv` joins by stable clade ID. Attribute a comparison
  only if exactly one supported branch lies strictly below the species
  split on the path to the target, including the terminal branch.
  Paths with no or multiple supported events remain in the pair table.
  The self-tree plot shows repeated depths of at least two and indicates
  replication by reference or daughter lineage. Disagreement between
  informative pairs is flagged as `discordant` and leaves the point
  estimate unset. In manual mode the plot reports the range and the fraction
  of informative comparisons at its upper end. `repeated_depth_histogram`
  gives all depth:pair-count bins. Depth one is unresolved.

#### Reliability weighting in automatic mode

Automatic depth analysis uses the weighted consensus for reporting. This step runs
after reserve selection and leaves all primary calls, paths, raw tables and
the manual mode unchanged. No published multiplicity or species identity is
used to set a weight.

* `depth_weights.tsv` gives one row per selected reference and target.
  The weight is `Q × C × (1 - 1/k) × S`. Q is the reference quality from
  `depth_genomes.tsv`, which includes the loss of usable sequence to short
  contigs. C is the fraction of reference windows with at least one target
  track at the two-OG cutoff. k counts distinct reference contigs reaching
  or exceeding the repeated depth. The bounded replication term discounts
  support limited to few contigs. S is the fraction of the one-, two- and
  three-OG cutoffs reproducing the two-OG repeated depth. A comparison
  without a repeated depth gets zero weight. A repeated depth of one still
  votes, so weak evidence can prevent a higher call.
* `target_share` normalizes weights separately for each target. The
  `weighted_distribution` in `depth_consensus.tsv` averages these shares
  equally over sampled targets. The same depth must exceed half of the
  weight in **each** target. An uninformative target, a tie or conflicting
  majorities leaves the branch unresolved. A majority of at least two
  copies needs support from two distinct references per sampled target
  for `weighted_depth` to be reported. Inspect the raw `daughters` count
  for internal events with only one sampled daughter.
* The tree shows observed depths and the majority with its weight share.
  `?` marks a leader supported by only one reference in at least one
  target. `split` marks different target majorities. The share describes
  agreement among the selected comparisons. Even 100% can come from
  poorly covered or related references. It is neither a calibrated
  probability nor a measure of assembly correctness. Older runs replot
  with their original unweighted columns.

A depth of five supports five retained homologous regions. It does not
establish a single fivefold event. Successive events, biased fractionation,
small-scale duplications and assembly artifacts can yield similar patterns.
Inspect track identities and sensitivity to support thresholds before
interpreting depth as ancestral multiplicity.

#### Age weighting

The genome-evolution entrypoint forwards `wgd_age_weighting` as
`--age-weighting` to the WGD planner.

- `auto` writes `age_assessment` in `age_branches.tsv` when calibration
  succeeds. This is the primary assessment when the genome screen is
  disabled or its age trend is unavailable. Only `supported` passes. A branch crossing the threshold
  within its age interval is `age_sensitive` even when the mean passes.
  In the age-only plot, both this and `tree_dominated` appear in orange. It reports the
  weighted score, its anchored portion, and the two endpoint scores.
- If the tree is undated or calibration is unavailable, `auto` reports
  the reason on stderr and in `summary.json` under `age_weighting`.
  It uses `assessment` in `self_tree_branches.tsv` when self evidence
  exists. Invalid inputs still fail validation. A custom ultrametric tree
  is assumed to have time-scaled branches. The workflow's
  `undated_species_tree.nwk` is excluded even if ultrametric.
- `required` fails if age weighting cannot run. Use `off` for the
  original screen. Archived plans without this setting retain that
  behavior. The default fits once per dataset. Repeated species
  exclusion, block masking and simulation are separate validation steps.

Native genomes use full annotation ranks and take precedence over self
BEDs. Cross-only comparisons do not supply self evidence. For a separate
BED-based sensitivity run with custom thresholds or neighbourhood width,
run the following in a GeneGalleon container. Supply the original OrthoFinder
tables for **all** species, a matching rooted gene-tree archive and a dated
binary ultrametric tree. The manifest uses the cross-synteny columns
`species_a`, `species_b`, `bed_a`, `bed_b`, `anchors`. Only self rows are
used. Paths are absolute or relative to the working directory. Supply a new
output directory.

```bash
python workflow/support/wgd_age_weight.py \
  --tree "$dated_tree" --archive "$rooted_tree_zip" \
  --members "$og/Orthogroups.tsv" --counts "$og/Orthogroups.GeneCount.tsv" \
  --pairs "$manifest" --output "$review_dir/age"
```

This separate analysis leaves the primary screen, count fit, Ks and haplotig
review unchanged. Compare by `species_event_id` using the same tree and
input genes. Match `--min-score` and `--min-blocks` to the primary run
(defaults 0.01 and 3).

**Calibrating the decline.** For each genome pair, use OGs with exactly
one gene in each genome and both genes in the supplied BEDs. A marker
has conserved context if at least two other shared markers are within
`--radius` gene ranks (default 10) on the same contig in each genome
and both preserve or both reverse their order relative to the focal
marker. Ranks include all BED genes. `age_pairs.tsv` gives the counts
and indicates which pairs meet `--min-shared` (default 100).

Fit the log of `(conserved + 0.5) / (shared + 1)` by least squares with
a separate additive effect per genome and a common slope `-b` on the
age of the pair's common ancestor. The genome effects absorb systematic
differences that can include assembly quality and lineage-specific change.
Only the relative decline `w(t) = exp(-b t)` sets the weights.
`age_fit.json` reports these effects, the rate, half-life in input time
units and number of rooted OGs. The tool requires at least four informative
genomes, residual degrees of freedom, distinguishable age and genome
effects and a declining trend. Species pairs share ancestry and are
statistically dependent. The fit is a proxy for WGD block erosion.

**Branch score.** `age_branches.tsv` retains the basic and strict
assessments. At event age `t`, divide the following sum by the original
number of eligible OGs.

- Give every strict OG one vote. The block must carry at least three OGs.
- Give each remaining clean OG a weight of `1 - w(t)`. Clean OGs satisfy
  the same ancestral-competition rule and replication requirements with
  no block-density requirement. The two classes together give
  `density_only_score` after averaging over age.
- For internal branches, weight each distinct tree-only OG by
  `(1 - w(t))²`, representing loss of context in both daughter lineages
  under a working independence assumption. Both copies of the same rooted
  split must share at least one positioned species in each daughter.
  The same sister and observed-taxon projection rules apply. Exclude every
  OG with any self match at that branch, even a partial or conflicted one.
  `age_tree_only.tsv` identifies these additional votes and the terminal
  observations, which have `replicated=0` and contribute zero.

`age_score` integrates over a uniform event age along the branch, with
the two endpoint scores shown separately. `density_weight` is the mean
of `w(t)` and `tree_weight` is the mean of the squared loss on internal
branches. At age zero the strict screen applies. At positive ages
the minimum OG and component counts must still be met by clean anchors
in each daughter or focal tip. A passing score with too little anchored
support is labelled `tree_dominated`. By default the anchored part must
reach one quarter of the score cutoff (0.0025 with the default cutoff).
This exploratory floor was chosen from 0, 0.1, 0.25, 0.5 and 1 in a
simulation with shared spurious duplications. Use `--min-anchor-fraction 0`
to assess sensitivity to this safeguard.

`mean_assessment` uses the integrated score. `age_assessment` flags
`age_sensitive` if support changes between endpoints. Check both fields,
vary the neighbourhood radius and review tree rooting and coverage before
interpreting candidates. The scores are screening statistics. A high
score cannot establish ploidy, and the anchor floor can miss events with
extreme erosion. Missing genomes remain unassessed where required.

#### Continuous block scores and conditional association

Set `wgd_block_permutations=9999` in the genome-evolution entrypoint
(or pass `--block-permutations 9999` to `wgd_ssd.py plan`) for an
experimental analysis alongside the age screen. Zero disables it.
It requires rooted gene trees, positioned self-synteny evidence and a
successful dated-tree calibration. The primary WGD screen, depth panel
selection, plots and gene classification stay unchanged. The additional
analysis reuses the same rooted-tree pass and writes four tables.

**Full score.** In `block_weights.tsv`, each row represents one genome,
self block and focal branch with supporting OGs. The length measure
`pairs` counts distinct syntelog pairs after coordinate filtering.
`rank` is the fraction of that genome's blocks with fewer pairs plus
half the fraction tied. For each block, `n` counts distinct rooted OGs
containing a self pair whose taxon set permits projection to that branch.
`k` counts distinct supporting OGs after the ancestral competition filter
and replication at the same split across daughters. Within a genome
and branch the background p is (sum of k + 0.5) / (sum of n + 1),
including blocks with zero hits.

Compare a binomial likelihood at p with the likelihood averaged over
p + (1 - p) × e for e uniform on [0, 1]. Multiply this likelihood ratio
by rank / (1 - rank) and convert the odds to a weight u. The final
weight is 1 - w × (1 - u), where w is mean context survival from the
age fit. This is a working model. The rank prior and the context proxy
are assumptions, and the weight has no calibrated WGD probability
interpretation. There is no minimum supporting OG count in this score.

For each OG, take the best eligible block within each daughter, then
the minimum across daughters at that split, then the maximum across
compatible splits. Each OG contributes at most one vote. Add the
existing age-weighted replicated tree-only votes and divide by the
original eligible OG count. `block_branches.tsv` reports both `score`
and `refit_score`. These descriptive scores have no decision cutoff.

**Separate association test.** Searching for the best supported match
can inflate apparent agreement. The test chooses one pair per daughter
before examining the split. It prefers the largest self block with a
pair in the OG and breaks ties by species, gene IDs and block ID.
Where self pairs are absent it samples a reproducible control pair from
positioned copies in the selected species. An OG needs an opportunity
in every daughter. A hit requires the selected pairs to straddle the
same binary duplication node projecting to the focal branch. This
test can miss older duplications obscured by later events. Its P and
adjusted P values test association in this restricted set. They do
not test the full score or distinguish a WGD from assembly artifacts.

Partition OG IDs into two folds by seeded hash. Filter competing ancestral
OGs within each fold. Within the fold and branch, condition on each tuple
of selected species and their exact positioned copy counts. Permute the
hit labels across OGs within each such group, keeping the same assignment
across daughters. The null assumes exchangeability within these groups.
Correlated gene-tree errors or biased genome coverage can violate it.
Only OGs with a selected block on every side contribute to the statistic.
`block_test_weights.tsv` uses their block counts and the mean of their
group-specific smoothed hit rates, including controls in the rates.
For each daughter sum k times the block weight and remove the strongest
component of blocks linked by shared loci. Take the minimum across daughters.
Repeat this calculation for every draw. One isolated region cannot suffice.

**One held-out update.** In the opposite OG fold, select branches with
disjoint descendant species and initial permutation P at most alpha
divided by the number of branches. Pool their anchored hits H, count M
and expected hits E under the conditional permutations. With H > E,
replace the uniform alternative by e = (H - E) / (M - E + 0.5). The
half count avoids a probability of one. Otherwise retain the initial
model. Do this once in both directions. Neither the focal clade nor the
test OGs supply donor outcomes. The age calibration and block catalogue
are shared. `block_folds.tsv` records the training branches, e, statistics
and P values. The two full-score weight columns use the fit for each
OG's held-out fold.

Each permutation P equals (1 + exceedances including ties) / (1 + draws).
Use twice the smaller fold P capped at one, then Benjamini–Yekutieli
adjustment across all branches, separately before and after refitting.
Unavailable branches enter the correction at one and display NA.
`assessment` and `refit_assessment` in `block_branches.tsv` flag
`enriched` at the configured alpha. Examine both analyses and preselect
the one for inference. Combining their discoveries has no joint FDR
guarantee. The minimum attainable branch P is 2 / (draws + 1).
Use more draws for large trees or marginal results. Settings and counts
are recorded under `block_calibration` in `summary.json`.

#### Hierarchical age and genome calibration

The default `wgd_block_hierarchy="auto"` (`--block-hierarchy auto`)
runs the genome-level association tests after age calibration. In
`hierarchy_branches.tsv`, `primary_assessment` is `supported` for
enrichment at the configured `wgd_alpha` (default 0.05). This column
drives the tree, the summary count and outgroup depth estimation.
No duplication score cutoff is used in this test. A branch without
enough information stays unassessed even if its age score is high.

- `auto` uses the age score if the genome model cannot estimate an age
  contrast or its fitted trend does not decline. The reason is recorded
  in `summary.json` under `block_hierarchy` and on stderr. If initial age
  calibration is unavailable the [age weighting](#age-weighting) settings
  govern whether to stop or use the basic screen.
- `0` disables the genome screen. `1` requires the genome model and
  successful age calibration. `quality` also requests a fixed quality
  effect, omitted if collinear. The two explicit fit modes require
  rooted trees, self-synteny and age weighting.
- The default uses exact conditional tests without permutations.
  Set `wgd_block_permutations=9999` to add the continuous scores,
  restricted permutation tests and held-out update for comparison.
  Saved plans without a hierarchy setting keep their original screen.

**Genome context.** `hierarchy_quality.tsv` reports the fraction of
marker OGs with a positioned copy times the fraction of flanking gene
ranks observable on the same sequence within the calibration radius.
A marker is single-copy in a strict majority of genomes with positions.
Count each marker once even if duplicated. If there are no markers, the
table reports zero markers and quality uses flanks alone. This proxy
can reflect biological loss or rearrangement as well as assembly and
annotation quality.

For the same eligible genome pairs as the age fit, regress
log((conserved + 0.5) / (shared - conserved + 0.5)) on divergence age
with an intercept, one Gaussian random intercept per genome and
independent pair error. Only the opt-in quality model adds the sum
of the two centered qualities as a predictor.
Estimate the variance components by restricted maximum likelihood.
`hierarchy_fit.json` records the slopes, quality center, variances,
and partially pooled genome effects. Collinear quality is flagged and
omitted. Missing genome effects use the population mean of zero.
To predict context for two copies in
one genome, use that genome for both terms and average the inverse
logit over the branch interval. This extrapolation from interspecies
conservation is a working assumption.

**Optional held-out update.** The same disjoint donor selection and OG folds
as above give log odds offsets for donors with H > E. Subtract the
logit of the donor's mean predicted context from
log((H - E + 0.5) / (M - H + 0.5)). Use the sum of reciprocal corrected
counts as an approximate variance. Pool offsets with inverse variance
weights including DerSimonian–Laird between-donor variance. Add this
offset to the logit of each target context to predict e. With no usable
donor retain the integrated alternative. `hierarchy_folds.tsv` records
the selected donors and fitted shifts. `hierarchy_branches.tsv` reports
the descriptive full scores before and after the update in
`context_score` and `score`. The replicated tree-only contribution is
unchanged. Neither score determines significance.

**Association tests.** With permutations enabled, the `restricted_`
columns repeat the original one-pair-per-daughter permutation test
with hierarchical weights. The default exact tests keep a
prespecified pair per genome per OG using
the same block preference and seeded controls. Each daughter needs
at least one species with two positioned copies. A hit requires that
the selected pair spans a binary split projecting to the branch and
that both halves share a positioned species in each daughter.
For each genome condition on exact positioned copy count, the number
of OGs, anchored pairs and hits. Convolve the hypergeometric laws to
test the total number of hits on anchored pairs. A single connected
block component cannot establish enrichment. `hierarchy_genomes.tsv`
reports counts, expectations, contexts, and one-sided P values.

Within each daughter take the smallest P divided by the genome's
normalized predicted context among genomes with anchored opportunities
(weighted Bonferroni). The `equal_` comparison uses equal weights.
Require support in every daughter by taking the largest daughter P,
capped at one. Also require at least two clean OGs and two components
in the replicated same-split screen. Genome tests can obtain support
from different OGs. The unprefixed `p`, `q`, and `assessment` columns
refer to this context-weighted test. Only the restricted permutation
test and full scores use the donor update. Apply Benjamini–Yekutieli
correction over all branches separately for each comparison. A
missing genome, no testable OGs or no anchored opportunities in a
daughter yields NA and contributes one to correction.

These are association diagnostics conditional on exchangeability
of OG hit labels within copy-count strata and fixed marker weights.
Linked OGs, tree errors, unmodeled species coverage and assembly
artifacts can violate these assumptions. The tests do not infer
multiplicity. The genome-level screen was developed using the TP24
dataset. Evaluate performance on independent data before interpreting
its adjusted P values as confirmation of a historical event.

#### Optional one-edge displacement test

After a completed hierarchy screen, ask whether **the same families**
support both daughters when one or both matches fall one edge below
the target. Attributing that overlap to the parent also requires direct
genome-level enrichment on the target branch. Run the standalone Python
3.9+ postprocessor from the repository root with matching inputs and a
new output path.

```bash
python workflow/support/wgd_dispersion.py \
  --tree species.nwk --evidence DIR \
  --counts MCL_Orthogroups.GeneCount.tsv --out OUTPUT.tsv
```

The command uses the standard library and writes only `OUTPUT.tsv`.
It leaves the workflow, plots and primary calls unchanged. `DIR` must
contain `hierarchy_branches.tsv`, `hierarchy_genomes.tsv`, `self_tree_pairs.tsv` and
`self_tree_blocks.tsv` from the same run. Use the full gene-count table
including families without hits. The rooted Newick tree must give exactly
the nonroot descendant sets in the hierarchy. The script preserves its
`species_event_id` and `branch_id` and checks both IDs and the species on
each evidence row. Internal node names and child order do not identify
branches. The count columns must match the tips, with literal unique
`Orthogroup` or `family_id` keys and an optional `Total`.

The [ancestral regions report](wgd-ancestral-regions.md) compares conserved
duplicate regions using self-synteny and gene trees. It shares evidence
with the displacement test, so do not count it as an independent vote
when combining results.

**Family panel.** For each binary internal branch, order the daughters by
their lexicographically first tip (`left_branch_id`, `right_branch_id`).
Require known counts throughout the target and its immediate sister
group, at least one copy in that outgroup,
and at least one species with two or more copies in each daughter. Within
each daughter, record the sorted copy counts separately for each of its
children (a tip gives one count). Stratify on these exact profiles,
including zeros, and the number of represented outgroup species. Missing
counts (`NA`, `nan`, a dot or an empty cell) exclude a family locally.

On each side, assign `P` for a parent-branch self pair in that daughter,
including a single-sided match with `replicated_node=0`. Otherwise assign
`D` for a replicated match on the immediate child branch, or `-` for neither.
Require replicated pair and block membership to agree. Direct matches take
precedence over nested ones. Two parent matches need a replicated parent
node to qualify as PP. Exclude conflicting unreplicated splits and count
them in `ambiguous_pp_families`. Each remaining OG contributes once.

**Conditional association model.** Within a stratum, let the independent background
weight of a pair of side states `x,y` be `u[x] v[y]`. Allow a latent
ancestral component with additional weight proportional to that background,
with multiplier `gamma` for PP, `lambda` for PD, DP or DD, and zero otherwise.
PP represents direct replication, PD and DP one displaced match, and DD
two displaced matches. Both multipliers are nonnegative. The null allows
direct replication and independent child bursts of arbitrary marginal
sizes, with `lambda = 0`. Condition on all P locations and both D totals per
stratum. PP drops out and the conditional likelihood relative to the null
is proportional to `(1 + lambda)^T` for a common displacement enrichment,
where `T = PD + DP + DD` summed across strata. This parameter is identifiable
when T can vary. The test does not estimate individual event histories.

Under the association null each daughter assigns its D labels uniformly among OGs
without P on that side, independently across sides and strata. With PP
removed, let `n` be the stratum size and `pL,pR,dL,dR` the four hit counts.
Writing `HG(population, marked, draws)` for a hypergeometric count,
`DP ~ HG(n - pL, pR, dL)`. Given `DP = k`, the remaining
`PD + DD ~ HG(n - pR, pL + dL - k, dR)`. Sum over k and convolve across
strata to obtain the exact upper tail `association_p`. This counts DD once
and uses no daughter P values.

**Attribution to the parent.** Even at identical copy counts, two separate
daughter SSDs can affect the same families. Shared ancestral placements,
correlated retention or survival of the same synteny anchors can align
the daughters' eligible OGs. This can produce a small DD association
tail even when a few families also have direct parent hits.

For each target branch take the minimum unprefixed genome `p` from
`hierarchy_genomes.tsv` on that branch alone. Each row must match the
`species_event_id` and `branch_id`, name a descendant species and give a
finite probability in [0, 1]. Duplicate species on the same branch are
invalid. Give each unobserved tip a P of one. Count all descendant tips
in `m` and report `direct_parent_p = min(1, m * min(genome p))`. A branch
with no rows, including when the required table has only a header, gets one.
This Bonferroni test asks whether any descendant genome shows direct
enrichment at the parent. It differs from the baseline requirement for
support in every daughter.

The joint null is that the conditional association null holds **or** no
descendant genome has direct enrichment on the target branch. After the
safeguards below, use the intersection-union test
`dispersion_p = max(association_p, direct_parent_p)`. Rejection at any
level requires both P values to pass that level. Under either null
component, the maximum is at least as large as the corresponding valid
P value. The tests may share data and need no independence assumption.

**Reading the output.** Compare `shared_families` with `expected_shared`,
the four path counts and `informative_strata`. The `status` column describes
the displacement test. Only `tested` rows supply `dispersion_p`. Tips and
multifurcations report the direct diagnostic but have no displacement test.
The `fixed_margins` status means no stratum permits T to vary. Require
direct support through PP, PD or DP. DD alone remains `ambiguous_dd` even
with a small association P. Require at least two independent regions on
each side or report `limited_spread`. Within each child branch, join blocks
identified by species and block ID if they share
any OG, transitively across genomes. Count distinct components touched by
shared D hits on that side in `left_components` and `right_components`.
Only strata where T can vary contribute to these component counts.
Single-sided P matches lack block assignments and cannot establish spread.
Failure of a safeguard can only suppress a result.

`baseline_status`, `baseline_p` and `baseline_q` preserve the original
hierarchy status and unprefixed probabilities. For every internal branch
use `combined_p = min(1, 2 * min(baseline_p, dispersion_p))`, even when
one test is unavailable. This Bonferroni bound allows dependence between
the two tests. Tips keep the original raw P. Missing tests
contribute one. Branches with neither test display NA and still count in
the full-panel Benjamini–Yekutieli correction. `assessment` uses
`combined_q` and `--alpha` (default 0.05). A supported row can derive
entirely from the baseline. Inspect the two tests separately.

**Simulation API.** Import `workflow.support.wgd_dispersion`. Pass
`{family_id: (stratum, left, right)}` to `association_test(families)`,
including nonhits with both states `-`. Stratum keys can be any hashable
values. This returns the raw association diagnostic. For the CLI test call
`dispersion_test(families, left_components, right_components, direct_parent_p)`
with two maps from child-hit OG to connected region ID and the required
Bonferroni-adjusted genome probability defined above. Both functions
return summary dictionaries and use Python `None` for unavailable probabilities.

Copy counts approximate opportunities. These files cannot establish rooted-tree
availability or anchor detectability for every nonhit. Differential
sampling, gene-tree errors, linkage and shared assembly biases can violate
exchangeability. Connected components only approximate independent regions.
Exact strata can lose power. Even when both tests reject, different OGs
can drive the direct and shared signals. Direct enrichment can coexist
with convergent retention after separate child events. The test cannot
establish a common cause or date a WGD. Seek independent evidence before
assigning an ancestral event.

#### Optional haplotig review

Use `workflow/support/wgd_haplotig_qc.py` on one species at a time
after the screen. For example, with the paths set to matching files
inside the container, run

```bash
python workflow/support/wgd_haplotig_qc.py \
  --pairs "$results/self_tree_pairs.tsv" --species "$species" \
  --bed "$bed" --genome "$genome" --depth "$relative_depth" \
  --output "$review_dir/$species.tsv"
```

Use the same genome FASTA (plain or gzipped) and BED coordinates as
the self anchors. BED columns 1–4 are contig, zero-based start, exclusive
end and the exact species-prefixed gene ID. Use a new output path.
Omit `--depth` for sequence-only review. If supplied, the depth TSV
needs `library`, `gene_id` and `relative_depth` for every tested locus
in every library of this species, one row per combination. Normalise
within library, for example by dividing depth around the gene by the
median around a set of single-copy controls from the same reference.
A value of one denotes ordinary depth. Record control selection, window
size and mapping quality with this input.

For each replicated pair, compare the two 5 kb flanks outside the gene
bodies in both orientations. The score on each side is the shared count
of distinct ACGT 21-mers divided by the smaller distinct count. Use the
orientation giving the larger minimum across sides. Overlapping windows
or fewer than 1,000 distinct words on any flank give `insufficient_flanks`.
Both sides must share at least 30% to flag a sequence match. This fraction
is a screening heuristic, not nucleotide identity. A `possible_haplotig`
also requires both copies to have relative depth 0.3–0.7 in **every**
library. Without depth, high similarity is labelled `sequence_only`.
`depth_discordant` indicates a match without consistent half depth.
Repeats, recent duplications, read mapping ambiguity and coverage bias
can mislead either diagnostic. Inspect flagged loci before curation.
This optional check does not modify branch evidence or sequences.

#### Three-copy diagnostics

`self_tree_copy_groups.tsv` reports one row per branch and supporting OG
with a three-group topology. At the replicated split, one child must
itself split into two groups, each containing every daughter lineage.
The other child supplies the third group. Branch-level OG counts are
in `self_tree_branches.tsv` (`three_group_families` and the following
flags with suffix `_families`).

- `nested_replicated` requires self pairs at the inner split in every
  daughter lineage. Species can differ from those at the outer split.
- `depth_three` requires one gene from each group in the same genome and
  two distinct blocks linking one focal gene to the other two. The outer
  loci must also be separate, nonoverlapping and nonadjacent.
- `triangle` requires all three pairs in three distinct blocks.
  `replicated_triangle` requires triangles in every daughter lineage for
  the same three-group split. At a tip both triangle counts coincide.

Each flag records whether any one split passed its own test. A single
representative triplet with gene and block IDs is retained per OG and
branch, preferring a closed triangle. An absent third block is `NA`.
The depth measure describes anchored loci within an OG, not a chromosome
depth ratio against an outgroup. Later duplications, loss and assembly
artifacts can affect all four diagnostics. These counts do not establish
genome triplication or change branch selection.

### Sparse Cross-Species Synteny

In duplication-score mode, set `wgd_cross_synteny_file` to a TSV with
columns `species_a`, `species_b`, `bed_a`, `bed_b`, and `anchors`.
Paths are absolute or workspace-relative. Provide each genome's self
comparison (same species on both sides) and one or more direct cross
comparisons spanning the daughter lineages at each internal split.
Species and BED gene IDs must match the input species and gene trees.
BED gene IDs must be globally unique, and each archive member must name
a family in the membership table and contain only its genes (subsets allowed).
For this mode the membership column supplies the species identity, including
when one species name is a prefix of another.

`duplication_synteny_family_overlap.tsv` reports how many distinct families
contribute both a duplication vote and a matched cross-synteny path. It also
shows the score with those families removed from the numerator and denominator.
The subtraction uses all matched paths even in the strict-phase sensitivity
run. Exclusion is conditioned on the evidence and is not an independent
test. The default scores and calls are unchanged.

`cross_synteny_node_paths.tsv` retains exact four-gene paths, including which
pass the selected phase/reference filter. Passing the filter does not imply
that the branch meets the window or duplication-score thresholds. Per-family
classification joins these records by the four literal gene IDs, two copy
groups, and reconciled species branch. `cross_synteny_node_evidence.tsv`
records exact matches and discrepancies. `cross_synteny_matched_paths` in
NHX counts exact matches that pass the configured filter; it is not a
WGD/SSD assignment or a probability. The gene-tree figure places an unfilled
diamond and the path count around each matched node; its original origin
color and classification are unchanged.
Use one BED per species and original `###`-delimited JCVI anchor files
(plain or gzip), not lifted anchors or preassigned branch scores. This
stage reads existing comparisons; it does not launch genome alignments.
The input tree assigns each cross pair to its MRCA; a root comparison
is validated but not scored because there is no root stem.

In 100-gene windows of the first species, an observable cross window
has at least five distinct genes on both sides of one direct block.
`wgd_cross_window_offset` shifts both reference grids by 0 to 99 genes
without crossing contigs (default 0). Use separate outputs to compare
shifted windows; they overlap and are not independent evidence.
With both self comparisons present, a pair needs at least
`wgd_min_cross_windows` (default 3) observable windows. If exact copy
support falls short, the same window floor must also be met by direct
anchors connecting genes in the same archived family tree. Otherwise the
pair is `insufficient_archive_anchors`, not observed negative evidence.
An empty self comparison is observed, not missing. The
correspondence search requires five distinct genes in each copy slot,
within the same original blocks. It retains one-copy paths separately,
without inferring a loss, and tests the exact linked genes against the
two daughter copies of a duplication in the input gene tree.

A pair supports a candidate when it has at least `wgd_min_cross_windows`
concordant windows and at least as many distinct matching families.
For combined assessment or support, every daughter lineage must have
an assessed or supporting pair, respectively. With this manifest,
cross-block correspondence determines branch synteny status instead of
the self-synteny/Ks rule; optional genome inputs can still supply the
separate Ks outputs. If correspondence can be assessed but falls short,
the branch stays unresolved. Only branches without sufficient
observability can use the duplication-only rule. The thresholds
are exploratory and are not calibrated WGD probabilities.

With `wgd_cross_orientation_audit=1`, `cross_synteny_orientation.tsv` repeats
the 100-gene window calculation in the second species using the same anchors
and the same family-tree pass. It reports differences in observability and
in per-pair support, with separate window and family counts. It is a
sensitivity audit: the supplied orientation still determines primary calls,
and two orientations do not count as independent evidence.
`cross_synteny_orientation_quartets.tsv` additionally counts exact
copy pairings and families recovered in both orientations, with separate
window counts for each reference. When unique-phase sensitivity is enabled,
it also reports pairings that are unique in both orientations.

Optionally set `wgd_cross_require_both_orientations=1` alongside the unique
phase and orientation options. A pair must meet the minimum family count
and the minimum window count in **each** reference using the same
uniquely concordant copy pairings. Cross-block dS and quartet selection use
only the common set in this mode. For observability, assessed pairs in either
reference count, even without matching support in the other. A branch whose
daughter groups are all observed cannot become a duplication-only call just
because one orientation has sparse windows or lacks corroboration. The tree
additionally shows `R`, the sum across species pairs of the smaller of their two shared
unique window counts. This is a sensitivity filter, not independent evidence.
The region audit adds a `both_orientations` mode. Regions sharing a window
in either reference are joined; after deleting one region the support rule
still enforces the window floor in both references. The window totals
shown in the region tables remain in the supplied reference orientation.
Existing region and replication modes retain their original scopes.
Set `wgd_cross_two_region_holdout=1` to additionally test every distinct
pair of original regions in each supported mode, retaining the family and
window floors. A family observed in both removed regions counts as lost
only if no other region retains it. The table reports how many deletions
remove support and an example of the regions involved. More than 10,000
combinations are explicitly marked untested. This is a sensitivity
diagnostic, not an independence test or a change to the call.
In strict both-reference mode, the same flag also writes
`cross_synteny_contig_holdout.tsv`. It removes every traced four-gene path
touching one or two species-qualified assembly contigs, then rechecks the
shared-family and both-reference window floors. It does not realign or
rephase the remaining anchors. Large searches are marked untested when
the number of exclusions times the number of paths exceeds five million.
The orientation audit also writes `cross_synteny_anchor_nonreuse.tsv`. It counts
reference windows that contain five gene-disjoint direct pairs within one
original block, both before and after requiring archive-family agreement.
This diagnostic does not require five disjoint four-copy paths or change
the primary definition of an observable window.

`cross_synteny_copy_phase.tsv` separates four-gene sets for the same species
pair and matched duplication node into concordant-only, discordant-only,
and ambiguous paths. Ambiguous means the original blocks admit both ways
of pairing the same four genes across species. Families and windows can
contain multiple quartets and can appear in more than one category. On the
species tree, `W` counts matched paired windows and `U` counts windows with
at least one concordant-only quartet. This audit does not change the primary
candidate decision or turn phase agreement into an age estimate.
With `wgd_cross_orientation_audit=1`, `cross_synteny_distinct_quartet_phase.tsv`
also merges repeats of the same four genes and family across windows. Both
phase labels on the same quartet count as ambiguous, and unassessed pairs
stay unavailable. It describes disagreement and leaves calls unchanged.

For a stricter sensitivity run, set `wgd_cross_require_unique_phase=1`.
Every supporting pair must meet the configured window and family floors
using concordant-only four-copy paths. Ambiguous paths and one-copy paths
do not count toward these floors. Observable pairs that fail the stricter
rule remain assessed, so they cannot trigger a duplication-only fallback.
The pair, window, and orientation audits still show the underlying paths
and baseline support. The downstream cross-block copy-pair dS analysis
also uses only concordant-only paths in this mode. The region holdout tables
add a `unique_phase` mode to report dependence on any one genomic region.

If a focal species has at least two assessed comparisons on the same branch,
`cross_synteny_copy_replication.tsv` shows whether their paired paths use the
same exact focal gene pairs in the same archived families. Strict mode also
reports the overlap using only concordant-only paths. Shared focal genes or
family trees make these checks dependent; they are not independent P-values.

To expand an existing manifest without all-vs-all comparisons, run the sparse
planner in the GeneGalleon runtime:

```bash
python workflow/support/wgd_synteny_plan.py \
  --workspace workspace --species-tree /path/to/species_tree.nwk \
  --cross-synteny /path/to/wgd_cross_synteny.tsv \
  --pair-evidence /path/to/wgd_ssd/cross_synteny_pairs.tsv \
  --pairs-out /path/to/next_pairs.tsv --audit-out /path/to/branch_coverage.tsv
```

The planner visits non-root splits from descendants toward the root, using
species with self-synteny in the input manifest. It proposes new pairs only
for daughter lineages that are not covered, preferring pairs that cover more
missing daughters, then shorter tree distance. With `--pair-evidence`, only
assessed comparisons count toward coverage; unassessed pairs are not repeated.
With `--pair-evidence`, an optional `--replication-budget N` proposes up to
`N` additional near-to-root comparisons on branches with one assessed pair.
It changes only one member of that pair, so the shared species' exact gene
pairs can be compared. It does not replace comparisons for missing coverage
or change any existing candidate calls.
Without it, coverage means only that a pair was supplied, not that it was
observable. The audit distinguishes missing self-synteny from exhausted
cross-pair choices. When the plan is nonempty, `next_pairs.tsv` uses the
`synteny_pairs_file` columns for the separate pairwise-synteny stage. The
planner does not create anchors or modify the existing WGD manifest. After
generating and validating the original anchors, add those comparisons to
the manifest before rerunning WGD. An empty plan leaves just the header.

### Relative Age From Cross-Block dS

With a cross-synteny manifest, optionally set `wgd_cross_ks_cds_file` to a
TSV with columns `species` and `cds` (absolute or workspace-relative FASTA
paths, optionally gzip-compressed). An empty `cds` cell uses the usual
`input/species_cds` discovery. Use the same representative gene IDs in the CDS.
A species with CDS but no BED can supply ortholog
distances for divergence calibration; it does not supply synteny evidence.

For combined candidates, GeneGalleon measures dS for exact within-species
copy pairs from paired cross-synteny windows that match the same duplication
in a gene tree. Partial paths are not aged. `wgd_max_pairs` caps the number
of distinct copy pairs selected per branch and focal species; the selection
spans windows, and an identical request is estimated only once. Ortholog
calibration uses archived members of single-copy families, up to
`wgd_max_ks_families` per comparison. For each nearby boundary, choose
one nearest-outgroup trio by the smallest shared-family count among its
three comparisons (larger is better), before measuring dS. Ties are
broken by input species IDs. It does not run an all-versus-all sequence search.
Cross-code pairs are not estimated. Low-information alignments (fewer than
60 retained codons, less than 70% coverage of the longer CDS, or fewer than
20 synonymous sites) and non-estimable dS values are audited and excluded.

`wgd_cross_ks_method` defaults to `yn00`. Use `gy94` or
`gy94-regularized` for a separate estimator sensitivity run across all
cross-block, ortholog and optional terminal/paralog distances in that run.
The procedure does not substitute YN00 estimates for failed likelihood
fits or treat GY94 parameter boundaries as measured dS. Pairs with
identical coding sequences have zero estimated distance but no fitted
synonymous-site count under GY94; they are recorded as `identical` and
excluded from the quality-filtered summaries. Alignment reuse is independent
of the subsequent estimator. This setting does not change self-synteny
distances outside the cross-block module.

On the species tree, inverted primary boundaries remain visible as dashed
intervals and crosses. When matched-family estimates are available for such a
row, open diamonds and dotted intervals show the alternative split estimates.
These are diagnostics and do not change the primary event-age decision.

Set `wgd_max_ks_outgroup_families` above zero to check the boundary ordering
with a common external species for both splits. Up to two outgroups outside
both splits are chosen by phylogenetic proximity and archived-family
coverage, before looking at dS. The same seeded family sample is measured for
both outgroups, and only families with all required distances contribute.
At the corresponding focal lane on the species tree, a separate signed
axis shows the median of the per-family older-minus-younger corrected dS,
its simultaneous order-statistic interval (when estimable), and the family
count. A negative gap reverses the expected order; an interval crossing zero
does not resolve it. The diagnostic assumes independent family observations
and is not used to call or date a WGD. The summaries and input pair results
are in `cross_ks_common_outgroups.tsv` and `cross_ks_common_outgroup_pairs.tsv`.
The companion `cross_ks_outgroup_topology.tsv` keeps only measured families
whose archived rooted gene tree supports both focal/sister splits against
every selected outgroup. It reports the family count before and after
filtering and the sensitivity of the signed interval. The main plot and
placement continue to use the unfiltered panel; this filter can select
against genuine discordance or gene-tree error.
`cross_ks_outgroup_sister_order.tsv` further requires the focal/younger MRCA
to be strictly within the focal/older MRCA. It reports sensitivity to the
full rooted branching order, without changing the figure or placement.
The default zero skips the extra alignments.

With common-outgroup dS enabled, `wgd_ks_sister_panels=1` adds comparisons
with up to one additional sister species at each split. Alternatives are
chosen before measuring dS, on the same genetic code and archived-family
coverage shared by the already selected species. All sisters and outgroups
in a focal panel use the intersection of complete families so changing
sisters does not also change the family sample. See
`cross_ks_sister_panels.tsv` and `cross_ks_sister_panel_pairs.tsv`. A focal
with no supported alternative adds no panel; the main outgroup plot and
WGD calls are unchanged.

To rerun with different WGD settings, `wgd_cross_ks_reuse_summary` accepts
one or more newline-separated `summary.json` paths in separate, completed
run directories with their original `cross_ks_aligned_pairs.code*.tsv`
files. The CLI accepts repeated `--cross-ks-reuse-summary` arguments. No source
bundle may be the destination. GeneGalleon checks the source hashes, MAFFT and backtranslation
identity, genetic code, ordered gene IDs, and the exact current CDS for each
reused row. Identical alignments can be shared by bundles; conflicting
verified alignments for the same pair and current CDS stop the run instead
of choosing one by input order. New or changed pairs are aligned normally.
For GY94, a completed bundle may also supply its two-sequence dS report when
the full ordered alignment table and estimator identity match exactly. Older
bundles without that identity, a different method or runtime, or any changed
alignment require recomputation. The reports are checked against their saved
hashes and the current requests. Other dS estimates and downstream tests are
recomputed. Summaries without alignment provenance or unsupported MAFFT
layouts cannot be used for reuse.

The NWKIT `ksrate` model puts the younger and older species divergence boundaries
on each focal species' dS scale, using conservative simultaneous
pair-median intervals. Copy-pair observations sharing either genomic
window or a family are grouped before taking the median across components.
Its 95% order-statistic interval needs at least six components (or
`wgd_min_cross_windows`, when larger); with fewer, only a point is shown.
This interval assumes independent identically distributed component medians;
grouping reduces dependence but does not establish that assumption. A focal
supports placement only when its whole interval lies between the two divergence intervals. Branch-level
support requires at least one supporting focal in every daughter lineage
and no focal with a clearly older or younger interval. Missing or overlapping
boundaries do not establish placement, but a usable boundary can still flag a
copy interval entirely outside the candidate. Divergent copy ages are flagged,
not used to reject or move a WGD automatically: dS dates copy divergence,
which can precede allopolyploidization. The diagnostic is not an independent
P-value and does not change the original branch or gene-node classification.

Set `wgd_ks_component_holdout=1` to display the minimum and maximum copy
median after excluding any one linked component. This range is shown just
below the focal dS point when the extrema differ, and written to
`cross_ks_component_holdout.tsv` along with the observation and component
counts. For zero or one component there is no holdout range. It measures
influence, not confidence, and does not change the primary interval.
The same setting writes `cross_ks_contig_holdout.tsv`, which rebuilds the
components after removing all copy pairs touching any one or two assembly
contigs. It records the median range, the smallest remaining sample, and how
often the component count falls below the interval floor. These ranges are
not confidence intervals and do not change the tree display or placement.
Large searches are reported as untested when exclusions times paired records
exceed one million.

With `wgd_max_ks_quartets` above zero, `cross_ks_quartets.tsv` adds a
within-family check for combined candidates with paired paths and same-code
CDS in both species. The limit is per branch and species pair; each selected
window/family contributes one quartet, sampled before looking at dS. The six
dS values compare the three possible pairs of opposing paths. A positive
`paired_margin` means the two synteny-matched copy paths have the smallest
sum; `other_sums_difference` records deviation from an additive tree.
Missing or saturated pairs yield an incomplete quartet. This is a check
of local copy correspondence, not a clock correction, age estimate, or test
of the branch or number of WGD events. The default zero skips additional
alignments; pairs already requested for the age analysis are reused.

With `wgd_ks_rooted_copies=1`, the same sampled quartets are also checked
with a fifth copy. It must be the only member of its species in the family
table, from the species-tree sister clade, and in the gene tree immediately
outside the copy split. This selection precedes dS estimation. One protein
alignment is backtranslated, and all ten distances are estimated on the
same unambiguous, gap-free codon columns. The reported residual compares
the expected rooted copy split against the other 14 five-tip topologies
with nonnegative branch lengths; a positive gap favors the expected split.
`cross_ks_rooted_copies.tsv` records incomplete measurements and ties;
`cross_ks_rooted_copy_summary.tsv` records measured quartets and distinct
families. This diagnostic depends on the original gene tree and synteny,
does not infer an absolute age, and does not change the WGD calls.
`cross_ks_rooted_rate_balance.tsv` compares the two copy-specific distances
across the same species split. It reports the absolute difference divided by
their mean, summarized across family medians, with a pointwise order-statistic
interval when there are enough families. Distances to the same outgroup
also separate the two signed internal copy stems under an additive tree;
a family passes only when all its usable paths give two positive stems.
These are diagnostics of copy-specific rate differences and tree fit, not
a conversion from dS to time or a correction applied to branch placement.

Set `wgd_max_terminal_ks_families` above zero to inspect terminal copy splits
in species with supplied self anchors and CDS. The analysis samples at most
one same-family self-anchor pair per family, in rounds across original anchor
blocks with the configured seed. A candidate quartet requires a binary
focal-only ancestor for that pair, a same-code relative from the immediate
species sister group at the adjacent gene node, and an external copy outside
both groups in both trees. It records which selections fail and whether the
six-pair dS comparison is consistent with the focal copies forming a clade.
Triangles on the terminal rows of the species tree show the median copy
dS across original-block medians, the 95% order-statistic interval when
estimable, and the numbers of measured families and blocks. Blocks need not
be independent, and quartet agreement does not distinguish terminal SSD
from WGD or establish multiplicity. This option adds diagnostics, not calls.
See `terminal_ks_quartets.tsv` and `terminal_ks_summary.tsv`.

Without a gene-tree ZIP, the default is the calibrated gene-count mode.

NWKIT models linear duplication/loss, positive-geometric ancestral counts,
terminal/internal background rate groups, and four fixed-shape gamma family
rate categories. At an event, each ancestral copy contributes its original
copy plus binomially retained extra copies. `wgd_multiplicity=2` tests doubling;
3 is a separate triplication alternative, not an estimated ploidy.

Optionally supply `wgd_count_detection_tsv` with `leaf_name` and
`detection_probability` columns, covering every tip exactly once with a
known probability in `(0, 1]`. It models independently missed copies;
it does not correct extra annotation copies or turn a missing value into
zero. With all detection options empty, the model uses `p=1` for every tip.
Supply `wgd_count_rate_groups_tsv` with `branch_id`
and `regime` columns to replace the terminal/internal background groups.
Include every non-root branch of the input tree once. Specify groups and
probabilities before inspecting candidate support; rerunning with a different
table is a sensitivity analysis with its own null fit and bootstrap.

### Estimate relative detection from conserved orthogroups

In count mode, set `wgd_count_og_detection="estimate"` to infer a relative
observation probability for every species. Leave the option empty to keep
the usual family set. For an uncorrected comparison with **identical fit
families**, run `wgd_count_og_detection="control"` in a separate result
workspace with the same inputs, `wgd_seed`, `wgd_count_og_panel_fraction`
(default 0.2) and family limit. Use different checkpoint paths. Either OG
mode excludes explicit detection tables, BUSCO proxies and gene-tree mode.

GeneGalleon uses the unfiltered OrthoFinder
`output/orthofinder/Orthogroups/Orthogroups.GeneCount.tsv` by default
and checks every cell against the corresponding `Orthogroups.tsv` membership.
Custom `wgd_counts_file` and `wgd_members_file` inputs must describe the same
unfiltered universe and exact species tree. Supply at least three species
and complete integer counts. A zero means observed absence. Missing cells
cannot be used for calibration.

NWKIT reserves a seeded fraction of sorted family IDs before the root-clade
filter and family subsampling. For each tip independently, a panel member
must occur in at least 90% of the **other** tips and be single-copy in at
least 80% of those other tips. All reserved families are excluded from
both count fits. The panel does not need a list of suspect species.
The estimator assumes the conserved families were truly present and
copies were independently detected. It accounts for multiple observed
copies, divides the estimated probabilities by the species median and
caps them at one. See the [NWKIT derivation and standalone command](https://github.com/kfuku52/nwkit/blob/master/docs/guides/WGD_COUNT.md#relative-detection-from-conserved-orthogroups).

Inspect `count_family_selection.tsv` for `held_out_for_detection` and
`count_og_detection.tsv` for per-species panel sizes, occupancy,
uncalibrated estimates and relative probabilities. Only `estimate`
writes and applies `count_detection.tsv`. The matched control applies
one everywhere. Compare panel sizes and repeat with other seeds when
few markers survive. Empty panels and unresolved estimates stop the run.

Treat these estimates as sensitivity proxies. Real losses, shared deficits,
misgrouping, isoforms and tissue-dependent expression can distort them.
Bootstrap draws condition on the supplied probabilities. They do not
include uncertainty from selecting the panel or estimating completeness.

### BUSCO detection

For a BUSCO sensitivity analysis, set `wgd_count_busco_detection` to `complete`
or `complete+fragmented` and set `wgd_count_busco_manifest` to a TSV with these
four required columns and one optional column.

| Column | Value |
| --- | --- |
| `leaf_name` | Exact tip and OG column name, once per species |
| `protein_fasta` | Final protein FASTA used both for orthogroup inference and for BUSCO |
| `protein_sha256` | SHA-256 of the FASTA file from the reviewed BUSCO run inputs |
| `short_summary` | Native BUSCO text short summary for that FASTA |
| `apply_busco` | Optional. Use `1` for the selected proxy and `0` to hold the tip at `p=1`. Omitting the column applies the proxy to all tips. |

Paths in the TSV are relative to the manifest directory unless absolute.
Set the manifest path relative to the workspace or use an absolute path.
The entrypoint also accepts `GG_GENOME_EVOLUTION_WGD_COUNT_BUSCO_DETECTION`
and `GG_GENOME_EVOLUTION_WGD_COUNT_BUSCO_MANIFEST`. Leave
`wgd_count_detection_tsv` empty when using these settings.

Reuse protein-mode BUSCO reports with documented links to the final FASTAs.
For OrthoFinder runs from CDS input, use the translated proteins that fed
OrthoFinder. Reports from a genome, a CDS-mode BUSCO run, or an earlier
annotation describe a different observation process. Verify each match before
creating the manifest. Keep the FASTA basename recorded in the BUSCO input
header. The directory can differ across container mounts. A matching filename
alone cannot establish that the sequence content is identical. GeneGalleon
checks this name, FASTA hashes, counted protein IDs, exact tip coverage, BUSCO
mode, and consistent lineage release and marker count for every tip, including
controls. It uses raw marker counts to calculate `C/n` (with `C = S + D`) or
`(C+F)/n`. The result bundle contains `count_detection.tsv` passed to NWKIT
and `count_busco_detection.tsv` with source paths, hashes, marker counts,
the raw `proxy_probability`, and the applied `detection_probability`.

To isolate the effect of one incomplete transcriptome, set `apply_busco` to
`1` for that tip and `0` for each genome control. Compare that run with the
all-tip proxy and the unadjusted run. Choose the controls by input provenance
before inspecting the fitted events. For a thinning check, retain the original
OG assignments, thin protein copies with a fixed seed, and rerun protein BUSCO
on the retained FASTA. Reapply the root-clade filter after thinning. Compare
the known probability and both proxies using the same rate and event model
as the unthinned reference. A change of model requires its own reference.

Treat these values as alternative proxies for the probability of observing a
copy. The binomial model assumes independent omissions and cannot account for
gene- or tissue-dependent expression, extra transcript isoforms, or biased
gene-family assignment. Compare against `p=1` with the same tree, counts and
fit settings. Give each probability table its own fit and bootstrap checkpoints.

The scan searches every positive-length non-root branch at fractions
0.25, 0.5, and 0.75 by default. Set `wgd_count_event_fractions` to a specific
comma-separated grid measured from each branch's parent, for example `0.5`
for a midpoint-only scan. `wgd_count_family_gamma_shape` changes the fixed
shape, or `none` disables family-rate heterogeneity. Changing either is a
different model/search and requires its own bootstrap and checkpoint.
It fits one event at a time. State doubling must meet a
per-family likelihood tolerance; optimization or convergence failures stop
the stage. A separately fitted branch-specific duplication/loss burst provides
an AIC diagnostic against coordinated genome multiplication.

To check a candidate in the presence of other events, set
`wgd_count_fixed_events_tsv` to a table with `branch_id`, `retention`,
`event_fraction`, and `multiplicity`. Use distinct positive-length branches
and positive retention. The fixed events are in every model, including the
simulated null, and their branches are excluded from the candidate search.
The bootstrap does not account for estimation or selection of the supplied
events. Treat fits based on events selected from the same families as
conditional sensitivity checks. Native gene-tree likelihood supports fixed
background doublings and scores only origin at the additional candidate;
it does not support fixed background triplications.

In gene-tree duplication mode, supply a completed NWKIT count scan's TSV and
JSON as `wgd_count_overlay_table` and `wgd_count_overlay_model` to add a
separate axis to the same species tree. The input tree and candidate search
must match the model and table; the point shows the search-wide P-value or,
for an uncalibrated scan, the likelihood ratio. Symbols distinguish count
support, branch-burst preference, and numerical bounds. The sample size is
the number of families in the count fit, not the number of gene trees or dS
pairs. Calibrated points include pointwise 95% Clopper-Pearson intervals for
the null exceedance rate, reflecting simulation error only, not uncertainty
in the fitted null or simultaneous coverage across branches. Branch IDs
identify threshold-passing count results and gene-tree candidates or
phase-limited branches shown on the left, even when their count P-value is
large. Absent candidate branches have no mark. This overlay neither changes
the branch colors nor combines the statistical evidence across analyses.

Gene-count mode writes `wgd_count_scan.pdf` and `wgd_count_scan.png` by default.
Circles on the tree mark branches where the genome pulse has the lowest AIC.
The legend counts marked branches. Relative to the
best pulse fit, the three AICs are zero for the pulse, `burst_minus_event_aic`
for the branch burst, and `likelihood_ratio_statistic - 2` for the background.
NWKIT fits one extra retention parameter at each fixed pulse position. The
position search carries no additional AIC penalty. At zero retention the
pulse has the background likelihood and an AIC two units higher.

The lower panel ranks up to ten branches by the pulse log-likelihood gain
over background (2Δℓ). Bar colors show the three-model comparison. The AIC
gap is the second-lowest AIC minus the lowest. Retention is the estimated
fraction of additional copies retained under the pulse model, including
on branches where another model fits better. Search-wide calibration is
reported separately.

Set `wgd_count_rate_model="relaxed"` and `wgd_count_bootstrap=0` with
an NWKIT runtime that supports `wgd-count --rate-model relaxed`. The scan fits
partially pooled branch-specific duplication and loss rates and compares
the background with one added genome pulse. The tree and ranking report the
two-model marginal comparison. Set `wgd_count_background_adequacy_draws` to
check simulated counts at the fitted background branch rates. The default
`wgd_count_rate_model=""` retains the existing count workflow's settings.

Relaxed fits write `count_terminal_rates.tsv` with the detection probability,
branch length, duplication rate and loss rate for each tip. The `background`
rows describe the fit before adding candidate pulses. A joint search also
writes `joint` rows for the selected model. Rates are per unit of input tree
length. Zero-length tips have `NA` rates. Compare the same fit and clade
across runs, and check whether joint selection changed the set of pulses.

To redraw a completed result without refitting or realigning, run in the
GeneGalleon runtime:

```bash
python workflow/support/wgd_ssd.py replot \
  --evidence workspace/output/genome_evolution/wgd_ssd \
  --output workspace/output/wgd_redraw
```

For a gene-tree result, pass both `--count-overlay-table` and
`--count-overlay-model` to replace the count panel. Replot reads the
original tree and the figure input tables with their recorded hashes;
it does not certify unrelated outputs or recreate a complete WGD bundle.
It writes the plots, the displayed count table (when applicable), and
`plot_provenance.json` together to a new directory after the inputs and
plotting implementation pass a final hash check.

`wgd_count_bootstrap=199` refits null simulations and calibrates the maximum
statistic over the searched branch/time grid. These are conditional plug-in
bootstrap P-values, not posterior probabilities or guaranteed error control
against arbitrary heterogeneous SSD histories. Zero bootstrap replicates are
an exploratory scan and cannot support a WGD origin. Inspect Monte Carlo
error, nuisance parameter boundaries, and the competing branch-burst fit.
With a runtime that supports `wgd-count --background-adequacy-draws`, set
`wgd_count_background_adequacy_draws` in count mode (default 0, or at least 4).
The diagnostic compares the fitted background to measured tip copy counts,
zero/multiple-copy frequencies, and within-family clade/complement contrasts.
It preserves original missingness and selection, and writes descriptive ranges
and joint discrepancies into `count_model.json`, without changing WGD calls.
Use `wgd_count_bootstrap_workers` with a NWKIT runtime that supports
`wgd-count --bootstrap-workers` to run more than one null refit at a time.
For the relaxed count model, `wgd_count_scan_workers` also bounds the
number of gamma-rate categories processed in parallel during the background
fit. Set `wgd_count_fit_checkpoint` outside the stage output to resume a fit.
Set `wgd_count_max_joint_events` above 1 with
`wgd_count_rate_model="relaxed"` and `wgd_count_bootstrap=0` to infer multiple
pulses together. NWKIT adds one pulse at a time and tests removing selected
pulses. Each fit re-estimates all inferred retentions together. The default
count plot marks only the retained branches in this mode, and the ranking uses
the effect of removing each pulse and refitting. The count TSV preserves the
single-pulse comparisons and adds joint selection, retention, position, and
removal scores. The count JSON reports the final fit and event limit. Use the
persistent fit checkpoint to resume completed joint fits. With a memory
target or a large species tree, keep the checkpoint's `.joint.sqlite3`
companion file alongside the JSON.

Two optional joint settings default to zero. Set `wgd_count_joint_refine=1` to
revisit positions, neighbouring branches and local two-to-one replacements
after joint fits. This can be expensive and can miss a global optimum.
Set `wgd_count_joint_null_draws` to a prespecified positive number to repeat
the entire search on simulated data under the fitted background. NWKIT
retains fixed pulses and refits each simulated dataset independently. The
`joint_selection.null_search` entry in `count_model.json` gives the maximum
removal cost for each replicate. The tail in `joint_evidence.tsv` uses
one plus the number of maxima at least as large as the observed removal cost,
divided by one plus the draw count. This complete-null diagnostic cannot
control false additions conditional on other inferred pulses. Draws do not
resume from the observed checkpoint.

**Checking the selected branches against synteny and rooted trees**

Joint count runs write `joint_evidence.tsv` for every selected pulse, including
terminal branches. Supply `wgd_genomes_file` to evaluate self blocks with Ks.
For an additional comparison, keep the completed count bundle separately and
run duplication-score mode with `wgd_gene_trees_file`, `wgd_count_overlay_table`
and `wgd_count_overlay_model` from the same fitted count scan. Use the same
species tree, matching gene identifiers and compatible genome coordinates.
Leave count fitting options at their defaults for this second run.
Include `wgd_cross_synteny_file` and set `wgd_cross_require_unique_phase=1`
to require unambiguous four-copy paths for cross-block support. Use
`wgd_cross_orientation_audit=1` to check the reverse direction. Set
`wgd_cross_require_both_orientations=1` to require shared paths in both.

The additional table checks tree identity, clades, fitted pulse parameters
and any simulated maxima. It assesses self blocks separately even when the
main evidence table uses cross blocks. Internal self support requires
coverage across daughter groups. The thresholds for coverage and block
count use `wgd_min_coverage` and `wgd_min_blocks`. Unsampled Ks pairs can
limit sensitivity, so a shortfall with subsampling is labelled
`sampling_limited`.

| Assessment | Interpretation |
| --- | --- |
| `supported` | Rooted duplication votes agree with unique cross paths or distributed branch-dated self blocks. Terminal branches can qualify through self blocks alone. |
| `conflicting` | Structural and tree evidence disagree, or a supported parent layer lacks separate branch-dated support for the child despite observable self data. |
| `candidate` | Further evidence is needed. Missing genomes and unscored tips can fall here. |
| `unresolved` | Fit diagnostics, nonpositive improvement or evidence below threshold prevent a firm interpretation. |

Read the specific `reason` and availability columns alongside the label.
These experimental concordance checks share genes and can lose sensitivity
after fractionation or assembly fragmentation. Conflicting evidence cannot
establish absence. The table leaves count selection, bootstrap support,
`wgd_events.tsv` and gene origin assignments unchanged.

For larger relaxed fits, set `wgd_count_memory_gb` to a job memory target in
GiB and use `wgd_count_scan_workers` as an upper bound on concurrent fits.
Set `wgd_count_family_batch_size` to cap families per likelihood block, or
leave it at zero for automatic sizing. Allow memory headroom in the scheduler
request for latent state expansion. Set `wgd_max_count_families=0` to retain
all families that satisfy ascertainment.

`wgd_count_joint_search=screened` ranks additions by the one-sided retention
score and by single-pulse marginal AIC. It fully refits all positions for the
top `wgd_count_joint_screen_branches` branches in each ranking. If none improves marginal AIC, the round fits the remaining branches
before stopping. A successful shortlist can change the sequence of selected
events. The default `exhaustive` compares all additions every round. Both modes
perform exhaustive single-pulse scans and removal tests.

Increase `wgd_count_relaxed_hyper_iterations` to resume an unfinished
background update sequence. Zero uses the NWKIT default.

Use `wgd_count_scan_workers` with `wgd-count --scan-workers` to parallelize
the preceding observed candidate fits. The two phases run in sequence and
each defaults to one worker. Do not exceed the allocated CPUs or memory
for concurrent fits. Set `wgd_count_fit_checkpoint` to a persistent file outside
managed outputs and scratch to reuse the observed background and completed
branches across retries with identical inputs, search settings, and runtime.
NWKIT 0.47.17 supports different hosts that use the same numerical build and
explicit numerical settings. GeneGalleon limits each WGD count worker to one
numerical-library thread and carries that setting across retries. NWKIT saves
each finished position and branch-burst fit within a branch. The checkpoint
remains separate from the output bundle and needs an existing parent directory.
With a runtime supporting `wgd-count --bootstrap-checkpoint`,
set `wgd_count_bootstrap_checkpoint` to a file in an existing directory outside
curated inputs, task scratch, and managed WGD outputs. Reusing the same path
with unchanged input, settings, and NWKIT runtime refits only unfinished
null draws. Recent NWKIT versions can also extend the target draw count
without discarding the seeded prefix. Choose an extension independently of
the interim result. An incompatible checkpoint is rejected rather than
overwritten.
Set `wgd_alpha` to change the search-wide conditional P-value cutoff
(default `0.05`). Both combined and count-only support require explicit
non-boundary diagnostics for the event,
background, and branch-burst fits. Missing diagnostics or a numerical bound in
any competing fit leave the event unresolved; an unbounded event fit alone
does not establish an adequate comparison.

Each branch records its synteny opportunity separately from its support.
A successful zero-block scan is assessed, not missing. For a nonempty
scan, a species is observable on a branch when it has a usable anchor Ks
estimate and a resolvable branch interval; qualifying positive evidence
also establishes observability. If fewer than two descendant species
(one for a terminal branch) are observable, a calibrated count-supported
branch is labeled `count-only-candidate`. When enough species are
observable but support falls short, the event remains `unresolved`.
Count-only candidates do not assign individual genes a WGD origin.

Only families observed in every root-child clade are retained; the likelihood
and simulations condition on this rule separately for each missingness mask.
This does not correct all OrthoFinder clustering, annotation, or other
selection errors. Use the explicit, conserved-OG or BUSCO detection options above
to assess sensitivity to independent omissions at the tips.

Counts, single-copy comparison families, and self-anchor pairs have explicit
uniform-sampling limits (`wgd_max_count_families`, `wgd_max_ks_families`,
`wgd_max_pairs`) and reproducible selection audits. Pairwise MAFFT protein
alignment and CDSKIT backalignment precede YN00 dS. Saturation, invalid sites,
unestimated pairs, and missing comparisons remain distinct. Calibration excludes
families with known multiple copies anywhere in the full membership/count tables;
each compared species must have an observed count of one and one selected CDS.
Unknown counts are not assumed single-copy. These family contrasts can still
contain hidden paralogy; they are not asserted to be gene-tree-validated orthologs.
Sampling lowers the observed branch-matched coverage; it is not extrapolated
to unsampled pairs. A sample of `N` pairs can cover at most `2*N` loci. For
large annotations, increase `wgd_max_pairs` if this upper bound cannot meet
the configured coverage rule; do not interpret a sampling-limited unresolved
result as evidence against WGD.

Unquota self-block arms, depth, and coverage are observed extant annotation
metrics, not ploidy or ancestral loss estimates. The initial combined evidence
rule requires calibrated count support, preference over the branch-burst AIC
alternative, and branch-matched anchor coverage of at least 0.2 in at least
three locus-disjoint block components per species. Blocks sharing anchor loci
are joined into one component so redundant block IDs cannot inflate replication.
Only positioned, different-locus, nonoverlapping, non-tandem anchors with a valid
positive Ks and supported branch placement count. Coverage counts unique anchor
loci over all annotated loci, including loci
without selected sequences; position ranks also include intervening annotated
loci, and coordinate bounds cover the full annotated locus, not just its selected
transcript. Missing annotated-locus totals cannot be replaced by sequence counts.
Internal candidates require two descendant species;
terminal candidates require one. These are configurable experimental evidence
rules, not probability thresholds. Local or redundant segmental blocks alone
are insufficient.

Ks placement must lie strictly between the primary `ci_lower`/`ci_upper`
intervals of neighboring focal-lineage-corrected speciation boundaries.
`ks_boundaries.tsv` records `ci_method`; the evidence summary reports all methods
present. Optional bootstrap diagnostic intervals never replace the primary bounds.
GeneGalleon explicitly requests `pair-median-bonferroni`: simultaneous
noninterpolated order-statistic intervals for all used pair population medians,
propagated through focal/sister/outgroup correction and the median across trios.
This assumes independent identically distributed families within each pair,
not independence between pairs. Small samples can have unbounded intervals and
therefore unresolved placement. Bootstrap percentile intervals remain diagnostics;
standalone NWKIT's default method is unchanged. Negative,
inconsistent, nonmonotone, missing, and boundary-overlapping corrections stay
unresolved. No external outgroup means the root boundary cannot be resolved;
this limits placement on the oldest branches. A pair's dS point estimate has
no substitution-model confidence interval in this initial implementation.

## Gene-Node Classification

After completing genome inference, set `run_wgd_ssd_classification=1` in the
gene-evolution entrypoint. `wgd_evidence_dir` defaults to
`output/genome_evolution/wgd_ssd`. The stage reconciles the chosen rooted gene
tree against the **full** matching species tree, not the family-pruned tree.
Both trees must satisfy the rootedness contract above before the classification
output directory is created or reconciliation runs.
NWKIT reconciliation additionally requires strictly bifurcating trees; a declared
root polytomy accepted for count inference is not arbitrarily resolved for classification.
GeneRax NHX events are respected when present; otherwise NWKIT LCA events are
used. Transfer/speciation events are not relabeled as duplication origins.
Relative `wgd_evidence_dir` paths are resolved from the workspace.

- `WGD-supported`: a cross-child anchor pair matches the reconciled species
  branch, and that event has combined count/synteny/Ks evidence support.
- `SSD-supported`: a fully mapped terminal two-tip duplication has direct
  different-locus, nonoverlapping tandem adjacency on the matching terminal
  species branch and no conflicting collinearity evidence.
- `unresolved`: everything else, including insufficient coordinates, same-locus
  annotation ambiguity, overlapping loci, parser/coordinate species conflicts,
  distant/dispersed copies without origin evidence,
  event/age mismatch, or tandem/collinearity conflict.

Proximal/distant/interchromosomal features are reported, but none is converted
to SSD simply because a synteny anchor is absent. Labels are conditional on one
input gene tree; input support is retained, but these labels are not bootstrap
stability estimates or posterior probabilities. They do not identify auto-
versus allopolyploid origin, donor lineages, or rediploidization histories.
The separate [native MUL-tree search](grampa-replacement.md) ranks
auto-/allopolyploid topology hypotheses by D+L parsimony; it does not add a
donor-network likelihood or posterior to these WGD-origin assignments.
Tandem adjacency supports an SSD hypothesis but cannot exclude WGD-derived copies
brought together by later rearrangement. Missing collinearity is not proof that
copies were never WGD-derived. Broad segmental duplication can also resemble WGD
evidence; this experimental combined rule is not a validated discriminator for
all such histories.

### Optional MUL Node Diagnostics

Set `wgd_mul_diagnostics=1` alongside `run_wgd_ssd_classification=1`, with an
explicit `wgd_mul_h1` selector in the **full, original-label** species tree.
`wgd_mul_h2` optionally restricts second parents; empty searches all admissible
placements. This runs a separate per-family `nwkit mul-reconcile --score-model
dl` search on the same unmodified rooted gene/species inputs. It does not join
the genome-stage GRAMPA bundle, change WGD/SSD rules, or infer DL+ILS node origins.

Every globally tied best candidate and every optimal assignment is retained in
`mul/nodes.tsv`, with `mul/scores.tsv` and `mul/results.json`. Rooted topology
IDs and descendant-tip clade IDs verify the join independently of child order
and branch lengths. Leaf species, candidate metadata, assignment completeness,
score totals and uniqueness must agree; mismatches fail the stage. Original
input/evidence hashes remain checked, and the entire family ZIP publishes
atomically, preserving previous results on failure.

`node_diagnostics.tsv` has one row per internal gene node, including
non-duplication events with classification `NA`. It retains the original
reconciliation event, classification/reason, and adds `mul_mapping_status`
(`consistent` or `ambiguous`), `mul_dl_duplication` (`all`, `none`, `ambiguous`),
candidate/mapping counts and all distinct mapped occurrence clades/cost states.
Consistency means that the mapped tip occurrences, species and local D+L costs
agree across all co-optimal assignments, not biological certainty or stability
under tree/model uncertainty. Counts are enumerations, not posterior weights.
Even `mul_dl_duplication=none` does not overwrite `SSD-supported` evidence.

The classified NHX additionally stores `mul_mapping_status`,
`mul_dl_duplication`, `mul_gene_node`, `mul_best_hypotheses` and
`mul_optimal_mappings`. `duplication_origins_mul.pdf` uses the original origin
colors and a circle for consistent MUL mappings or a triangle for ambiguous
ones. Its `N<number>` labels join to the run-local `gene_node`; clade IDs are
the child-order-independent identifiers. Existing origin TSV columns and the
original PDF are unchanged. Stage-owned MUL attributes are cleared on rerun,
including when diagnostics are disabled.

The default is off. `wgd_mul_max_candidates`, `wgd_mul_max_state_pairs` and
`wgd_mul_max_maps` default to NWKIT's 10,000 candidates, 10,000,000 state pairs
per gene/candidate and 100,000 optimal assignments per gene/candidate.
Exceeding a cap fails without filtering candidates or truncating assignments.
Settings support the normal `GG_GENE_EVOLUTION_` overrides and participate in
artifact invalidation. Disabling the option rebuilds the family bundle under
the existing stale-artifact policy; cached diagnostics are not treated as new
disabled-mode results.

Set `wgd_native_tree_likelihood=1` to additionally run `nwkit wgd-tree` using
the count-fit parameters and each single-event candidate. This optional model
uses a rooted binary species-colored gene topology, not observed gene branch
lengths or sequence likelihood. It integrates duplication/loss, sampling,
the positive-geometric root prior, family-rate categories and WGD retention.
Branch likelihood flow is an analytic positive polynomial, evaluated in log
space with double/extended-arithmetic agreement checks. These numerical
differences are diagnostics, not certified roundoff bounds.
Unsupported transfers, unmatched tips, nonbinary trees, triplication candidates, excessive topology
size, or numerical failures stop this optional stage explicitly.

`native_conditional_wgd_probability` is the latent origin probability for the
reconciled event/node pair **given the fixed topology, supplied parameters,
root prior, sampling and one candidate doubling**. It is not the probability
that WGD occurred, a parameter/tree posterior, or an independent significance
test. It does not change the evidence-rule classification. The complete
per-candidate table is retained even when its candidate differs from the
LCA-mapped branch. When fixed background doublings are supplied, they
contribute to both likelihoods, but only the additional candidate can
contribute to its node-origin probability. Events are not jointly inferred.

## Outputs and Validation

Genome results are in `output/genome_evolution/wgd_ssd/`:

- `count_candidates.tsv`, `count_model.json`, `counts.tsv`, and
  `count_family_selection.tsv`: model fits, conditional calibration, and inputs.
  With `wgd_count_copy_number_cap=100` the default mode `clip` fits counts
  above 100 as exactly 100. Set `wgd_count_copy_number_cap_mode=censored`
  to fit all counts ≥100 as a single right-censored category, including 100
  itself. This mode requires a positive cap and gene-count input. The same
  rule applies after detection in simulations. The selected counts in
  `counts.tsv` stay unchanged. Model JSON distinguishes cells above the
  cap from those at or above it. The scan plot reports the observation rule.
  A zero cap disables the cap in the default mode.
- `self_synteny/<species>/`: unquota raw/lifted anchors, block/depth tables,
  summary, selected-ID mapping, and tool logs. Valid zero-block outputs are
  distinct from failed alignment/scan commands.
- `pair_selection.tsv`, `ks_family_selection.tsv`, `aligned_pairs.code*.tsv`, `pair_ds.code*.tsv`, and
  `family_ks_contrasts.tsv`: sequence-selection and dS audit.
- `ks_boundaries.tsv`, `ks_trios.tsv`, `ks_model.json` when contrasts exist.
- `anchor_evidence.tsv`, `gene_positions.tsv`, `wgd_events.tsv`,
  `wgd_candidates.pdf`, and `summary.json`: integrated evidence and provenance.
- `wgd_species_tree.pdf` and `wgd_species_tree.png`: the full input species
  tree, with native branch IDs and scores or P-values for supported candidates.
  Teal branches indicate combined support; with cross synteny, dash-dot teal
  indicates a candidate whose support requires one-copy paths. `W` counts
  matched paired windows (not independent events or gene pairs). Dashed orange
  indicates duplication-only or count-only candidates. With a cross
  manifest, dotted purple marks indicate unobserved synteny and a
  duplication score below the cutoff. Labels use only the supplied
  tree and inference output. Gray does not mean WGD was ruled out.
- `cross_synteny_pairs.tsv` and `cross_synteny_windows.tsv` (with a cross
  manifest): per-pair coverage and exact matched-family evidence.
- `cross_synteny_archive_coverage.tsv`: counts direct anchor pairs and
  observable windows before and after requiring both ends of each link to
  be in the same archived gene tree. This diagnostic does not change the
  candidate rule or require any particular duplication topology.
- `cross_synteny_region_summary.tsv` and `cross_synteny_regions.tsv`: merge
  tree-matched windows that share a source block or a window on either copy.
  Report paired-only and all paths separately, with the effect of omitting
  each region on the synteny rule. These are sensitivity diagnostics; a
  region is not necessarily biologically independent, and the original
  candidate decision is unchanged.
- `cross_synteny_nested_copies.tsv`: compare paired hits on nested branches
  that pass the duplication-score cutoff. In species with paired paths on
  both branches, report overlaps of unordered copy-window pairs, exact
  gene pairs, and families separately. Overlap does not by itself establish
  a common duplication; missing comparisons do not imply independence.
- Optionally set `wgd_cross_tree_support_file` to GeneGalleon's GeneRax
  UFBoot ZIP (members named `*_generax.ufboot.nwk`) to write
  `cross_synteny_tree_support.tsv`. This compares the duplication and both
  copy splits for each paired hit by exact unrooted bipartition on the same
  gene set. Missing or unmatched values stay empty; no threshold is applied
  to the candidate decision. This does not test the root position.
- With cross-block CDS inputs, `cross_ks_paralogs.tsv`,
  `cross_ks_orthologs.tsv`, and `cross_ks_focals.tsv` audit genes, selection,
  and focal placement. `cross_ks_boundaries.tsv` and `cross_ks_trios.tsv`
  report corrected divergence when contrasts exist. The species-tree plot
  marks age support and conflicts without changing candidate colors.
  Inconclusive dS estimates have no branch marker. Dotted guides connect each annotated branch to its focal
  species' dS tracks in the same PNG and PDF. Dots show copy-pair medians;
  colored ticks show rate-corrected species divergences, and horizontal
  segments show their available intervals. Each focal label gives the number
  of copy pairs with usable dS (`n`) and the number of grouped components (`c`).
  Nonmonotone split estimates remain visible with crosses and dashed
  intervals, but are not treated as usable branch boundaries.
  The dS tracks use a separate axis
  and do not change the tree's branch units. `wgd_cross_ks.pdf` and
  `wgd_cross_ks.png` retain the standalone age diagnostics.
- `cross_ks_matched_boundaries.tsv` re-estimates the gap between the two
  boundary values on the same complete ortholog families, resampling each
  family jointly. It diagnoses boundary ordering, not WGD age or a rate
  difference between retained duplicates and single-copy genes. It does not
  replace the primary boundary estimates or the branch call.
- `cross_ks_matched_trios.tsv` reports the median of individual signed
  three-distance corrections in complete families, with simultaneous
  order-statistic intervals and counts of negative corrections. It targets
  the complete-family distribution, which may differ from the primary
  pair-median estimate if missingness or substitution rates vary by family.
  It does not replace the primary intervals or the figure's placement rule.

Each family has an additional `wgd_ssd/<family>_wgd_ssd.zip` archive containing
`duplication_origins.tsv`, `pair_evidence.tsv`, full-tree `reconciliation.tsv`,
`classified_gene_tree.nhx`, `duplication_origins.pdf`, and `summary.json`
under its `<family>/` directory. This file participates in normal gene-family
archive collection; the inner table schemas are the same in raw and ZIP storage.
Older uncollected `wgd_ssd/<family>/` directories are preserved. Rebuild their
stale classification stage to produce the managed family archive.
Input NHX annotations are retained, except that this stage's own origin and
conditional-probability properties are cleared and recomputed. The family PDF is topology-spaced, not a
branch-length or age plot. The candidate PDF displays up to 40 highest count
statistics; all candidates remain in the TSV.
Optional native results are `native_tree_origins.tsv` and
`native_tree_likelihood.json`. Evidence hashes reject edited/stale tables before
classification, and hashes are checked again before successful completion.
`gene_positions.tsv` coordinates are zero-based, half-open full-locus bounds.
Existing table columns are retained; `synteny_block_definition` records the
component-counting rule. Normal artifact
stop/rebuild/reuse policy applies.

Numerical transition/pruning references, seeded count simulations, negative
classification cases, and Docker integration tests provide separate kinds of
evidence. Full empirical false-positive-rate benchmarking and real-genome
validation are not supplied by a passing integration fixture. Fixed-topology
likelihood has independent small-case/count-likelihood checks, but is not
claimed equivalent to Whale. Tree ensembles, RR-family reference analysis,
and donor-network likelihood are not implemented by this stage.

Standard container builds verify native WGD dependency imports and commands,
complete annotation locus ordering, and raw self-block coverage exports. Missing
dependency capabilities fail the build before a workflow is started.
