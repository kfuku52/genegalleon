# Held-out ancestral linkage

This standalone diagnostic requires Python 3.10+ and uses only the standard
library. It tests whether outgroup neighborhoods predict gene locations in
**both daughters**. Even single-copy orthogroups (OGs) can show significant
linkage conservation. The diagnostic makes no WGD or copy-phase calls.

Run once per panel from the repository root, using new output directories.
The second command is a reproducible negative control.

```sh
python3 workflow/support/wgd_ancestral_linkage.py --branches hierarchy_branches.tsv --members MCL_Orthogroups.tsv --bed-dir beds --out observed
python3 workflow/support/wgd_ancestral_linkage.py --branches hierarchy_branches.tsv --members MCL_Orthogroups.tsv --bed-dir beds --out control --shuffle-seed 17
```

## Inputs

- Supply one row per non-root branch and omit the root. Only `branch_id` and
  comma-separated `descendant_taxa` are used. Two maximal proper subsets must
  partition a clade for testing. Tips and unresolved splits stay in the report.
- The OrthoFinder TSV starts with `Orthogroup` then species columns containing
  comma-separated genes or empty cells.
- Headerless `beds/SPECIES.bed` files contain tab-separated chromosome, zero-based
  start, exclusive end and gene ID, grouped by chromosome and sorted by start.
  Extra fields, nonmember genes and missing placements supply no evidence.

Gene IDs must be unique within species in each input. Use nonempty identifiers
without whitespace, commas, double quotes or path separators.

## Discovery and testing

The first SHA-256 byte of the UTF-8 OG ID assigns training (<128) or test.
Only training anchors determine the following choices. Moving or renaming
held-out genes leaves discovery unchanged. When renaming OGs, preserve their
hash assignment to keep the training set fixed.

1. For each outgroup, exclude multi-gene OGs even if only one gene maps.
   Divide non-overlapping singletons per chromosome into balanced windows
   targeting `--window 24` anchors. Require `--min-anchors 3` distinct OGs
   per window and descendant segment.
2. In each descendant, join anchors of the same window across at most
   `--max-gap 8` intervening training genes. Select disjoint segments maximizing
   summed distinct anchor counts. Outer anchors fix the boundaries.
3. Select one outgroup per branch. Score each window by the smaller of the two
   daughters' largest segment anchor counts (zero if absent). Maximize total score,
   then sum of squared scores to favor less fragmentation, then use species ID.

For each window and daughter, count each mapped, single-copy outgroup test OG
once if it maps anywhere in a species with a prediction there. Under exchangeable
outgroup locations, the hit count follows a hypergeometric distribution.

| Daughter field prefix `a_` or `b_` | Meaning |
| --- | --- |
| `population`, `covered` | Eligible OGs N and those K with any gene in the predicted intervals |
| `draws`, `hits` | OGs m in the outgroup window and how many of them are covered |
| `expected`, `p` | Null mean mK/N and probability of at least the observed hits |
| `multi_species`, `split_species` | Species with multiple intervals, and those with at least two intervals each hit by an OG exclusive to that interval within the species |

Genes must fit fully inside intervals. Taking the larger exact daughter p-value
requires enrichment on both sides without assuming independence. Missing markers
or constant coverage give `NA`. The seeded control permutes test OGs among
single-copy outgroup slots including background, keeping descendant locations,
copy counts and training predictions fixed.

## Reading the TSVs

- `branches.tsv` lists every branch, daughter IDs, reference, missing BEDs and
  status. `shared_regions` counts all windows with predictions in both
  daughters. `tested_regions` counts informative tests. `split_regions` counts
  windows with split hits on both sides. `test_ogs` and `hit_ogs` count distinct
  OGs across shared windows and either daughter, including uninformative windows.
- `regions.tsv` includes rejected windows, reference coordinates, training
  anchor counts, daughter statistics, joint `p` and JSON `intervals` entries
  of `[species, copy_id, training OG count, test hit OG count]`. The last
  three columns describe held-out OGs hitting multiple intervals.
- `linkage.tsv` contains matching descendant genes for shared predictions,
  with `branch_id, region_id, species, copy_id, og_id, gene_id, role` as
  tab-separated columns. Region IDs are local to a branch. A copy ID is a
  species-local `chromosome:start-end`. Each gene appears at most once per branch.

## Split support and paired duplicates

In a window, `a_multi_interval_ogs` and `b_multi_interval_ogs` count distinct
test OGs from that outgroup window hitting at least two projected intervals
within **at least one species** of that daughter. Multiple genes in one interval
or one interval each in different species do not qualify. Each qualifying OG
counts once per daughter, even if several species qualify.

`paired_2x2_ogs` counts the intersection of those two OG sets. For example,
if OG1 hits two intervals only in A and OG2 does so only in B, both daughter
counts are one and the paired count is zero. A window with positive
`a_split_species` and `b_split_species` but zero `paired_2x2_ogs` has split
support without a paired marker. Different single-copy OGs can support the
two segments after differential loss. Conversely, a paired OG alone cannot
provide the interval-exclusive hits required for split support.

## Significance of linkage conservation

`best_region` identifies the window with the smallest informative joint
p-value. The branch `p` applies a Bonferroni correction by multiplying that
value by `shared_regions`, capped at one. The appended `panel_p` applies a
second Bonferroni correction, `min(1, p × number of input branches)`. Every
non-root branch counts, including tips, unresolved and untestable branches.
Both values are `NA` if no window is informative.

Neither split support nor paired counts enter these tests. Keep the full
window set for correction, including uninformative shared windows. Selecting
only windows with split or paired hits would inflate the evidence. Correct
externally across multiple panels or parameter searches.

Linked OGs and nonrandom missingness can violate exchangeability. Rearrangements,
contig breaks and gene density can split or obscure segments. Check placements
and OG membership for duplicate slippage, since a misplaced copy can change
the paired count. Assessing excess paired duplicates requires a separate
control for copy number and placement. These descriptive counts establish
neither a duplication mechanism nor its timing.
