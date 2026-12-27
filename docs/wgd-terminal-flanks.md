# Reviewing flanks of unique terminal-origin pairs

A pair of gene models can have similar sequence on both sides. This
optional review measures that similarity and, when available, checks
relative read depth. It keeps the physical pairs and tree observations in
[the terminal origins report](wgd-terminal-origins.md) unchanged. It makes
no haplotig or WGD calls. No score filters or reweights the original inference.

## Run for one species

```sh
python workflow/support/wgd_terminal_flanks.py \
  --pairs PREVIOUS/pairs.tsv --species S \
  --genome S.fa.gz --bed S.bed --out NEW
```

Add `--depth DEPTH.tsv` to include normalized depth. Use Python 3.12
with Biopython. Choose a new output directory. An existing path, including
a dangling symlink, is refused. The program stages two UTF-8, tab-separated
reports and creates the destination after validation and scoring.

* Supply the original, complete `wgd_terminal_origins.py` pairs table.
  Use the exact species label. Branch and OG identifiers are literal
  strings, including punctuation, leading zeros and values such as `NA`.
  An empty ancestor cell denotes no assignment.
* Use the BED from the same panel and the **same assembly version**.
  The first four BED columns give contig, zero-based start, exclusive end
  and gene ID. The existing QC reader requires distinct gene IDs beginning
  with `S_` for species `S`. Both genes and their reported chromosomes must
  match. Matching names alone cannot verify coordinates or assembly identity.
* Supply plain FASTA or gzip FASTA with a `.gz` suffix. The first word of
  each header identifies the contig. Each requested contig must occur
  once and contain every requested interval. When there are pairs to
  score, the review scans the FASTA once, retains just the requested
  flanks and computes k-mer sets per
  comparison. It makes no assembly edits.

The selected species must occur in the table under one tip ID. The review
checks the candidate counts before selecting exactly `unique=1`, one
physical pair per species and OG. An OG can have additional unlinked
copies. The nested `exact=1` subset has exactly two focal membership genes.
All tree outcomes are retained, including missing trees, missing copies
and unresolved pairs. An absent species is an error. A species with only
multiple-pair OGs gets a header-only pairs file and explicit empty summaries.

## Depth is optional

Use a TSV with columns `library`, `gene_id`, `relative_depth`. Provide
one finite, nonnegative value per tested gene per library. Library names
must be nonblank. Extra loci must belong to the species BED. Duplicate
library and gene combinations and incomplete libraries are errors.

Normalize **within each library** before running. For example, divide
each gene's depth by the typical depth of well-mapped single-copy loci
on the same assembly, using comparable regions and mapping filters.
A ratio of 1 then represents the reference depth for that library.
Review the baseline, ploidy, coverage variation, GC bias and read
mappability. Pooling libraries can conceal disagreement.

## Reading pairs.tsv

Rows are in lexical OG order. The original columns retain the lineage,
`x`, `y`, `chrom_x`, `chrom_y`, copy counts, eligibility, reason,
terminal split, witnesses, anchors and ancestral placement. Join an
assigned event using `ancestor_id`, `og_id` and `event_id`. The added
columns use the same comparison and classification as `wgd_haplotig_qc.py`.

Take up to 5,000 bases immediately outside each end of each BED interval,
clipped at contig ends. On one contig, a gap below 10,000 bases would
compare overlapping spans and gives no score. Exclude gene bodies and
any 21-mer containing a base outside ACGT. Each of the four flanks needs
at least 1,000 **distinct** 21-mers.

For each side, divide the number of shared distinct words by the smaller
set size. Compare the forward orientation with the swapped, reverse-
complemented flanks of `y`. Keep the orientation with the higher minimum
side score, taking forward on ties. Side names refer to `x` in assembly
coordinates. Word sharing does not estimate percent identity.

| Column | Reading |
| --- | --- |
| `orientation` | `+` forward or `-` reverse complement |
| `left_shared`, `right_shared`, `min_shared` | Two fractions and their minimum in the chosen orientation |
| `similar_flanks` | 1 when both scores are at least 0.30, otherwise 0 |
| `libraries`, `both_half_depth` | Library count and whether **both** genes are in [0.3, 0.7] in **every** library. With no libraries these are 0 and `NA` |
| `qc` | One of the five existing diagnostic codes below |

With unusable flanks the orientation, three scores and `similar_flanks`
are `NA`. Depth can still be reported but cannot rescue a missing score.

| Code | Meaning |
| --- | --- |
| `insufficient_flanks` | Shared reference span or insufficient usable words |
| `no_flank_signal` | Measured, with at least one side below the existing cutoff |
| `sequence_only` | Both sides pass and depth was omitted |
| `depth_discordant` | Both sides pass and at least one gene in one or more libraries misses the depth interval |
| `possible_haplotig` | Both sides pass and both genes meet the depth condition in every library. A prompt for review only |

## Reading summary.tsv

Each `subset` (`unique`, then `exact`) has seven `group` rows, even when
empty. `subset_pairs` is the whole subset size. `pairs` is the number of
physical pairs in the group. Each contributes one OG within that row.

| Group | Membership |
| --- | --- |
| `all` | All candidates in this subset |
| `eligible` | Terminal split could be checked |
| `terminal` | Terminal-compatible split observed |
| `witnessed` | Sister witness observed, including cases without an outgroup |
| `assigned` | A single ancestral placement, including terminal-ineligible cases |
| `unresolved` | Eligible with no terminal split, sister witness or assignment |
| `ineligible` | Terminal check unavailable, with the reason in the pair file |

Use `eligible`, `witness_testable` and `ancestor_testable` on the `all`
row as opportunity counts for terminal compatibility, sister witnesses
and assignments, respectively. The same columns on each group restrict
the counts to that group. `witnessed` and `assigned` can overlap each
other and the ineligible group. `assigned_witnessed` counts their
intersection. For example, on the `eligible` row, adding the terminal
and unresolved group sizes to `witnessed + assigned - assigned_witnessed`
recovers the eligible total. Never add the two subsets.

Within every row, `pairs = no_score + evaluable`. The four scored QC
columns sum to `evaluable`. Use that denominator for scored fractions.
`no_score` counts `insufficient_flanks` separately from measured negatives.
`median_min_shared` uses all evaluable numeric minima, including zeros.
An empty set gives `NA`. There is no cutoff on the median.

## Interpretation

**Sequence alone cannot prove haplotigs.** Recent tandem duplicates can
be too close to assess. Larger segmental duplications, gene conversion,
repeats or low-complexity sequence can mimic shared flanks. Contig breaks,
gaps and masking can erase a signal. Assembly artifacts, collapsed repeats
and ambiguous read placement can distort both similarity and relative
depth. Inspect alignments, local synteny, phasing and independent assembly
evidence before interpreting any individual pair.
