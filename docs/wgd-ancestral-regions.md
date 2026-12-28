# Conserved duplicated regions and ancestral WGD

This optional postprocessor asks whether conserved gene content predicts
which two chromosomal copies group together across a species split. It
adds this evidence to the [native WGD hierarchy](wgd-ssd.md) in a separate
report. It leaves the workflow, original calls and thresholds unchanged.

## Run

From the repository root, with Python 3.9+ and Biopython available, run

```bash
python workflow/support/wgd_ancestral_regions.py \
  --tree species.nwk --evidence DIR \
  --members MCL_Orthogroups.tsv --self self.tsv \
  --gene-trees trees.zip --out NEW_DIR --cpus 1
```

Use one consistent set of inputs. The output directory must be new.
`--cpus` is an optional positive budget. Processing is serial. The program
indexes families and BED positions, matches blocks through shared families
and reads requested family trees one at a time from the ZIP.

* Supply a rooted Newick species tree and `DIR/hierarchy_branches.tsv` and
  `DIR/hierarchy_genomes.tsv` from the same analysis. The first table must
  cover every nonroot descendant set exactly once. Its unique
  `species_event_id` and numeric `branch_id` identify the clade throughout.
  Each genome row must match **both** IDs, name a descendant species,
  occur once per branch and species, and give a finite unprefixed `p` in
  [0, 1]. A header-only genome table provides no direct support.
* Use the full membership TSV with one `Orthogroup` or `family_id` column
  and one column per species-tree tip. Cells contain comma-separated
  species-prefixed gene IDs or are empty. Use unique literal IDs throughout.
  The membership column determines species, even for overlapping prefixes.
* The tab-separated self manifest has the five columns below. Supply one
  self comparison per available genome. Both BED paths must identify the
  same file. Relative paths resolve against the **manifest directory**.
  Omitted genomes stay in the multiple-testing panel.

```tsv
species_a	species_b	bed_a	bed_b	anchors
Alpha_one	Alpha_one	alpha/self.bed	alpha/self.bed	alpha/self.self.lifted.anchors
Beta_two	Beta_two	beta/self.bed	beta/self.bed	beta/self.self.lifted.anchors
```

* Use six-column BED files with contig, zero-based start, exclusive end,
  gene ID, score and strand. JCVI lifted self anchors (plain or gzip)
  have `###` groups and three fields per link. Both genes must occur in
  that BED. Scores and strand do not orient the copies.
* ZIP entries such as `rooted/OG0000001_root.nwk` supply one tree per
  available family. Basenames identify families. The requested trees
  may contain subsets of the family's genes. Duplicate or foreign leaves
  are errors. Supply rooted trees. Binary roots without a declaration
  are treated as rooted. A multifurcating root needs `[&R]` or NHX
  `nwkit_rooted=yes`. Unrooted or conflicting declarations cannot vote.

## Selecting regions before observing phase

For each binary nonroot target, compare **every** pair of species from
opposite daughters. Order daughters by their first lexicographic tip.
An arm spans the outermost BED endpoints of one column of a self block,
including intervening genes. Reject multiple contigs in either column
and overlapping arm spans on the same contig. Order the two arms by
contig and coordinates. Thus the copy order is independent of BED row
order, gene name and which arm JCVI put first.

In each block, collapse repeated links and keep a duplicate OG only if
it gives one distinct same-family pair there. Other family copies can
exist elsewhere. A candidate region pairs blocks sharing at least one
such OG. Take candidates in decreasing number of shared OGs, breaking
ties by the two one-based `###` block numbers. Within a species pair,
discard candidates that overlap **either** selected arm in the same
genome or reuse a retained duplicate OG from either selected block.
This also prevents reuse of a block or gene. Selection precedes inspection
of markers, tree coverage or tree topology. Missing or discordant evidence
never triggers rematching.

## Prediction and held-out families

A marker OG must have exactly one member in each species in the full
membership table. Each locus must lie entirely inside one arm delimited
by the flanking anchors. There is no distance padding. Exclude OGs
occurring in any self anchor in either species. Same-arm markers vote
diagonal (A1 with B1), opposite-arm markers vote swapped (A1 with B2).
The strict majority predicts the region's phase. Markers never score it.

For each shared duplicate OG, project the rooted gene tree onto the
four physical anchor genes. Require at least one gene from the target's
immediate sister group and **all** observed sister genes outside the
quartet's most recent common ancestor (MRCA). A distant outgroup alone
is insufficient. A sister inside the MRCA flags a potentially older
duplication. Examine the paths from that MRCA to the four genes. Other
descendants can be misplaced globally without changing the local split.

| Projected split | Use |
| --- | --- |
| (A1,B1) and (A2,B2) | Diagonal witness |
| (A1,B2) and (A2,B1) | Swapped witness |
| (A1,A2) and (B1,B2) | Species-specific non-support, no copy phase |
| Other, unresolved or incomplete | No phase vote |

With zero or tied marker votes, use the first diagonal or swapped
witness in lexicographic OG order as the prediction. Hold that family
out of scoring. With neither source the region stays unassigned.
Every remaining phase witness counts as an agreement or a discordance.
Each region contributes **one** sign according to the majority of those
votes. Ties and regions with no scored witnesses contribute no sign.

## Reading the three reports

* `regions.tsv` gives each selected block pair, its four half-open arm
  intervals, marker totals, `phase_source`, `seed_family`, `predicted_phase`
  and held-out `vote`. The count columns have corresponding comma-separated
  `*_ids` lists. These separate marker votes, agreements, discordances,
  species-specific splits, older placements, unresolved trees, missing
  copies, missing immediate outgroups and absent trees. The seed is listed
  separately. Empty lists have zero members.
* `pairs.tsv` includes comparisons without data. Check excluded blocks
  and ambiguous family counts per genome, candidate and selected region
  counts, seed usage, region signs and the raw pair `phase_p`. Ambiguity
  counts are per block and family. At least two non-tied regions in the
  **same** comparison are required. A large block cannot provide replication.
* `branches.tsv` preserves all nonroot hierarchy IDs, `descendant_taxa`,
  `baseline_status`, `baseline_p` and `baseline_q`. Counts sum over
  comparisons and can repeat an OG across species pairs. The best pair
  identifies the minimum tested tail. `status` describes the region test,
  independently of the combined assessment. `tip`, `nonbinary`,
  `missing_self`, `no_shared_blocks`, `no_informative_regions` and
  `limited_spread` give no region test. Unavailable probabilities use `NA`.

For a pair with `g` agreeing and `d` discordant regions, the exact
one-sided tail is `Pr[Binomial(g + d, 1/2) >= g]`. Condition on the
ascertained blocks, prediction source and orientation, witness eligibility,
and the unordered held-out phase counts per region (including ties).
Under the null, reversing the held-out orientation relative to its
prediction is equally likely in each informative region, independently
across regions. For a quartet seed this requires symmetry **given that
seed**. No independence of genes within a region is assumed.

The branch's exploratory `phase_p` multiplies the smallest tested pair
tail by **all** possible cross-daughter pairs. As in
[the dispersion test](wgd-ssd.md#optional-one-edge-displacement-test),
`direct_parent_p` multiplies the smallest genome P on this exact branch
by **all** descendant tips.
Missing comparisons and genomes count as one. Both adjustments cap at
one. A branch without any tested pair has no phase P. No direct genome
rows means the direct P is one.

Use `region_p = max(phase_p, direct_parent_p)` to require both predictable
phase and direct parent enrichment. This gate allows dependence between
the tests. Internal branches use
`combined_p = min(1, 2 * min(baseline_p, region_p))`. Tips keep their
original P. Missing tests contribute one. With neither test available
the displayed combined values are `NA`, and the branch still counts in
the full-panel Benjamini–Yekutieli adjustment. A `combined_q` at or below
0.05 gives `supported`, larger values give `not_significant`, and missing
values give `unassessed`. Support can come entirely from the baseline.

These are conditional tests of surviving, observable regions. Biased
loss or retention can make phase predictable even under separate events.
Linkage across blocks, duplicated assemblies, shared errors in tree
rooting or systematic copy assignment can violate sign symmetry or
independence. The gate cannot correct those violations. Inspect both
evidence sources and the family exclusions before attributing WGD.
Total loss of the relevant copies makes their ancestral history
unidentifiable. Missing evidence cannot establish absence of WGD.
