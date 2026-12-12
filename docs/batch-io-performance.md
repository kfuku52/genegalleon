# Batched verification, audited databases and PDF rendering

The single-family API, SQLite format, type promotion rules, plot arguments and
scheduler resources remain compatible. Content reuse lasts one operation only;
no saved hash or rendering receipt is accepted as scientific completion evidence.

## Indexed query ownership

Bulk query2family summary, storage conversion/materialization and provenance
audit now build one operation-scoped query-ID priority index. Only complete
filenames and underscore/dot boundaries are looked up; each file no longer scans
every query ID. The scalar matcher and catalog-list API remain available.
Overlapping IDs, arbitrary matcher priority, duplicates, Unicode and empty IDs
retain scalar behavior. The index snapshots its catalog and caches no filenames.

Linux arm64 Docker `local/genegalleon:dev`, Python 3.12.14, base `40b78b4`, one
warmup and three measured fresh processes: 3,003 IDs / 9,006 filename matches
took 1.929 s to 0.0102 s (190×); a complete three-directory, 3,003-row summary
took 1.502 s to 0.0619 s (24.2×). Result lists and complete TSV bytes match.
Peak RSS increased about 0.4 MiB (about 75 MiB matching / 77 MiB summary).
These are query-ownership workloads, not overall scientific-pipeline speedups.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_query_matching.py \
  --output /tmp/query-matching.json
```

Use `--support-root` with a complete baseline support tree for comparison.

## Family presence/absence tables

Long-table construction reads each unique matrix column once and reuses species
display names within one operation. Family-major order, requested species order,
missing values and column types remain unchanged. Ambiguous axes and missing
labels retain the original scalar lookup behavior and first error.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `a41fa93`, same immutable
image, one warmup and three measured fresh processes: 2,048 families × 64 species
produced 131,072 rows in 2.642 to 0.405 s (6.52×). Every seventh family lacks its
branch output and retains missing copy/presence values. Complete table values,
columns/types/order and source matrices match. Median process peak RSS fell
from 228.8 to 212.7 MiB (7.1% less). Timing excludes fixture construction and
fingerprinting; peak RSS includes both. This measures long-table construction,
not branch-file reading, plotting or the complete summary stage.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_presence_absence.py \
  --output presence-absence.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Alignment-derived MAPNH frequencies

For sequences of at least 128 codons, IQ-TREE-to-MAPNH conversion counts repeated
codons before accumulating the three nucleotide-position frequencies. Shorter
sequences retain the original loop. RNA/case normalization, whole-codon rejection
for ambiguity/gaps, incomplete terminal codons and leaf matching remain unchanged;
this dispatch affects runtime only.

Linux arm64 Docker, Python 3.12.14, base `46b00fc`, same immutable image, one
warmup and three measured fresh processes: reading and computing F3X4 frequencies
for a full 1,024-gene alignment and its two half-size subroots, with 512 codons
per gene, took 0.469 to 0.169 s (2.77×). The fixture has biased nucleotide
frequencies, all 64 valid codons, ambiguity/gaps, Unicode invalid bases,
RNA/lowercase sequences, incomplete tails and normalized leaf labels. Frequencies,
derived theta values and source bytes match. A 32-gene/32-codon control remained
about 1.11 ms on both versions. Process peak RSS stayed about 143 MiB (137.7 MiB
for the control), with no memory saving established. Timing includes three FASTA
reads, matching and frequency calculation, excluding fixture construction,
theta conversion and fingerprints; it does not measure IQ-TREE inference or
the full MAPNH conversion.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_alignment_frequencies.py \
  --output alignment-frequencies.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs. Add
`--genes 32 --codons 32` for the short-sequence control.

## CSUBST candidate identity and input-state annotation

Candidate input-state annotation reads compact tuples of its three needed
identifier columns, retaining the existing row behavior for non-string IDs or
ambiguous columns. Input signatures, missing-input text, analysis-key hashes and
cache names remain exact; verification and cache-completion rules are unchanged.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `545bcf0`, same immutable
image, one warmup and three measured fresh processes: 8,192 candidate rows across
256 families, 32 additional probability columns, 1,184 candidates with missing
inputs and nondefault source-row indexes:

| Input-state annotation | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| 8,192 candidates | 0.101 s | 0.0160 s | 6.32× |
| 32 candidates / 32 families | 0.936 ms | 0.928 ms | No material gain |

Candidate-ID assignment separately avoids per-row Series construction and named
cell lookups when columns are unique/flat and orthogroup IDs are strings. It uses
the same mixed array values as the original loop, preserving scalar precision,
nullable values, identity JSON, analysis/cache hashes and duplicate rejection.
Other inputs retain the original row coercion and error order. Compared with
`cb9c3f2` using the same environment/process sampling and full identity fields:

| Candidate-ID assignment | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| 8,192 candidates / 256 families | 0.278 s | 0.143 s | 1.94× |
| 32 candidates / 32 families | 1.79 ms | 1.24 ms | 1.44× |

Reusing the immutable column-name tuple once per assignment further avoids
repeated pandas string-array iteration. A separate comparison with `13c590c`,
using the same fixture and sampling, reduced 8,192-candidate assignment from
0.148 s to 0.0940 s (1.57×); the 32-candidate control changed from 1.20 ms to
1.02 ms (1.17×). Complete IDs, keys, cache names and tables remained identical;
process peak RSS stayed about 144 MiB for the large case.

Every output value, type, column and index/order matches; the input table remains
unchanged. Large-case peak RSS stayed about 139 MiB, without an established memory
saving (about 143–144 MiB with ID assignment). Timing includes copying and
annotation but excludes fixture construction and fingerprinting; peak RSS includes
both. This does not measure input discovery,
artifact hashing, scientific scans or site analysis; the first table excludes ID
assignment.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_candidate_input_state.py \
  --output candidate-input-state.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs. Add
`--candidates 32 --families 32` for the small control.
Add `--assign-ids` to measure ID assignment separately and fingerprint its complete
output through subsequent input-state annotation.

## GFF transcript statistics

Longest-transcript selection collects row positions and builds one result table,
preserving gene discovery order, annotation row order, tie handling and extra
column types. CDS phase validation indexes coordinates once per gene, retaining
every phase record at duplicate coordinates. Coordinate ordering, UTR validation,
strict/report policies, missing phases and trans-splicing behavior are unchanged.

Linux arm64 Docker `local/genegalleon:dev`, Python 3.12.14, pandas 3.0.6, base
`f6f68bf`, one warmup and three measured fresh processes: the live in-memory
selection → structure validation → statistics path for 2,000 genes took 2.607
to 0.686 s (3.80×). Selection took 0.495 to 0.0591 s; structure validation took
2.072 to 0.591 s. Median peak RSS was 129.5 to 98.8 MiB (23.7% less). The
fixture includes both strands, alternative isoforms, explicit UTRs and duplicate
CDS records. Intermediate/final tables, column types/order and warnings match.
Time excludes fixture construction and result fingerprinting; process peak RSS
includes both. This does not measure GFF download, file parsing or sequence
resolution.

A further pass (base `04dc6dd`, same workload/runtime/repetitions) iterates
coordinate columns directly rather than constructing a small coordinate frame
and tuple iterator for each gene. Missing/duplicate-column behavior and coordinate
casts remain unchanged. Complete selection → structure → summary time fell from
0.686 to 0.433 s (1.58×); structure validation alone fell from 0.592 to 0.336 s.
Selected/annotated/final table fingerprints and warnings match. Median process
peak RSS was 98.9 to 99.3 MiB, with no material memory saving established.

Gene-local phase validation also avoids casts for exact Python string values
and columns already using the native integer dtype. Other types retain the
original pandas conversion, and each gene is validated before advancing to the
next. A further comparison (base `b3272f5`, same image/runtime/repetitions) gives:

| Complete in-memory GFF workload | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| 2,000 genes, 3 exons each | 0.425 s | 0.321 s | 1.32× |
| 64 genes, 128 exons each | 0.118 s | 0.121 s | 0.97× |

Structure-validation medians were 0.327 to 0.226 s for the first case and about
0.0376 s on both versions for the second; no speedup is established for the
many-exon control. All intermediate/final tables, types/order and warnings match.
Process peak RSS remained about 99.1 / 96.9 MiB for the two workloads.
Add `--genes 64 --exons 128` to the command below to reproduce the control;
the existing three-exon default is unchanged.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_gff_summary.py \
  --output /tmp/gff-summary.json
```

Use `--support-root` with a complete baseline support tree for comparison.

## CDS coordinate-compatibility reporting

Sequence/coordinate compatibility reporting updates scalar cells directly,
retaining collection/MultiIndex selection behavior. Exact length and terminal-N
checks, mismatch reasons, cleared coordinates/structure fields, value types,
gene order and partial updates before a later error remain unchanged.
With unique columns and string gene IDs, iteration reads compact tuples of the
two needed columns; legacy inputs retain their original row/error behavior.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `efebae1`, same immutable
image, one warmup and three measured fresh processes:

| Complete compatibility reporting | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| 4,096 genes, 2,925 compatible / 1,171 mismatched | 1.056 s | 0.233 s | 4.53× |
| 4,096 genes, all compatible | 0.246 s | 0.0758 s | 3.25× |
| 32 genes, mixed lengths | 10.4 ms | 3.27 ms | 3.18× |

The subsequent tuple iteration change, compared separately with the scalar-cell
implementation in `d886351`, used the same image and process sampling:

| Further row-iteration improvement | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| 4,096 genes, 2,925 compatible / 1,171 mismatched | 0.244 s | 0.165 s | 1.48× |
| 4,096 genes, all compatible | 0.0743 s | 0.0224 s | 3.32× |
| 32 genes, mixed lengths | 3.19 ms | 2.61 ms | 1.22× |

Complete tables, columns/types, indexes/order and input sequence records match.
Process peak RSS stayed about 90 MiB (86 MiB for the small control), with no
material memory saving established. Timing excludes fixture construction and
fingerprinting; peak RSS includes both. This does not measure GFF parsing,
transcript selection, sequence resolution or the entire annotation stage.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_structure_compatibility.py \
  --output structure-compatibility.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs. Add
`--scenario compatible` for the all-compatible case or `--genes 32` for the
small mixed-length control.

## CDS validation and source selection

CDS admission checks ambiguous bases once over the exact existing internal
codon span. It still excludes the first incomplete codon and terminal codon;
empty stop/dual-coding codon sets avoid unnecessary membership scans. Genetic
codes, padding, phase constraints, stop counts, error precedence and selection
policy are unchanged. Source and selected-sequence hashes remain identical.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `a5bb48b`, same immutable
image, one warmup and three measured fresh processes: 1,024 genes with 500 body
codons (normally 1,506 bases), including whitespace/lowercase, internal stops,
ambiguity, missing supplied sequences, extensions, partial CDS and disagreeing
sources:

| CDS workload | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| Unconstrained admission, including CDSKit padding | 0.281 s | 0.214 s | 1.31× |
| Admission with explicit GFF phases | 0.127 s | 0.0590 s | 2.15× |
| Complete supplied/genomic two-source selection | 0.420 s | 0.301 s | 1.40× |

Every acceptance/rejection, selected source, reason, padded sequence and record
hash matches. Median process peak RSS stayed about 99 MiB. Timing excludes
fixture construction and JSON fingerprints; peak RSS includes both. These
measurements exclude GFF/genome parsing and artifact verification/publication.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_cds_evaluation.py \
  --output cds-evaluation.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Intron-ASR result validation

Native node-name/class/parent validation iterates compact tuples of the needed
columns instead of creating a pandas Series per node. Input row order and parent
index lookup remain unchanged, including inferred CSV indexes and rejection of
ambiguous duplicate indexes. Native-ID to clade-rank translation, probability,
observed-count and imputation checks, output columns/types and error precedence
are retained.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `3a4be10`, same immutable
image, one warmup and three measured fresh processes: a 2,048-tip balanced tree
and 4,095 native rows in reverse order, with missing leaf observations, internal
probabilities, literal identifier values and additional columns. Complete table
read, tree parse, validation and ID translation took 0.0821 to 0.0293 s (2.80×).
Every output value, column type, row/index order and source byte matches. Median
process peak RSS stayed about 151.5 MiB. Timing excludes fixture construction,
imports and fingerprints; this does not measure ancestral-state inference or
the full branch-statistics stage.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_asr_intron_loading.py \
  --output asr-intron-loading.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

GFF gene-trait IDs are read literally before joining observed intron counts to
branches: `001` and `1` remain distinct, and `NA`, `NULL` and `nan` are valid IDs.
Empty IDs and missing trait values retain their prior missingness; numeric trait
types are unchanged. Duplicate IDs, including repeated empty IDs, remain errors
and consistently raise ValueError rather than failing while formatting the
diagnostic. This is a parsing fix; no speedup is claimed.
UniProt gene IDs, RPS-BLAST query IDs and expression row IDs use the same literal
reading rule before branch joins. Only identifiers change: annotation missingness,
numeric expression values, e-value types and hit-filter thresholds are retained.
Expression files with sample-only headers retain pandas' inferred gene index;
the literal-ID fix for NA-like names uses an explicit first ID column.

## Wide-header validation

Database and scan-schema preflight count each column name once, preserving
sorted duplicate diagnostics and rejection before DB replacement. Duplicate
checking no longer scans the full header for every column. The header reader
now follows standard TSV quoting and UTF-8 BOM handling, matching the body
reader. Quoted tabs/newlines, quotes and literal spaces in names are preserved;
duplicates remain visible and fatal instead of being renamed by pandas.

Linux arm64 Docker `local/genegalleon:dev`, Python 3.12.14, base `f6f68bf`, one
warmup and three measured fresh processes: validating 128 scan headers with
2,048 columns took 3.780 to 0.0466 s (81.1×) for raw files and 3.862 to 0.1304 s
(29.6×) for ZIP-held files. Peak RSS stayed about 105 MiB raw / 107 MiB ZIP.
The fixture includes one deliberate duplicate-column error; the complete sorted
diagnostic matches. These measure strict schema preflight, not full DB creation.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_schema_validation.py \
  --output /tmp/schema-validation.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_schema_validation.py \
  --storage zip --output /tmp/schema-validation-zip.json
```

Use `--support-root` with a complete baseline support tree for comparison.

## Declaration, trait and species-tree validation

Provenance declaration keys, trait headers/selections and copy-number species
labels are counted once instead of rescanning each list for every value. Trait
selection also builds one available-name set. Sorted duplicate diagnostics,
selection order, error precedence and rejection before artifact reads remain
unchanged; file hashing and content/completion checks are retained.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `3013667`, same immutable
image, one warmup and three measured fresh processes:

| Synthetic validation workload | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| 4,096 input declarations, full contract plus cross-kind duplicate failure | 0.578 s | 0.132 s | 4.38× |
| Four-row / 4,096-column trait TSV, read and valid/duplicate selections | 0.404 s | 0.0292 s | 13.8× |
| 4,096-leaf species tree, valid and duplicate-label validation | 0.236 s | 0.0168 s | 14.1× |

Complete contract, trait TSV, selections, Newick/leaf order and diagnostics
match. Combined median process peak RSS was about 160.6 MiB before/after.
The declarations reference one small shared source, so this measures declaration
scaling rather than bulk content hashing. Fixture construction and fingerprints
are excluded from timing and included in peak RSS. These large validation
fixtures do not establish full analysis speedups or gains for small inputs.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_declaration_validation.py \
  --output declaration-validation.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Expression replicate preparation

Raw expression preparation compiles observation metadata and source-column
positions once, then reads tuple rows. Missingness checks also avoid creating
one pandas Series per gene. Gene/observation order, literal column names,
pairing, technical IDs, batches, skipped-response reasons and numeric validation
remain unchanged. Known-SE and unreplicated output formats remain compatible.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `49a966b`, same immutable
image, one warmup and three measured fresh processes: 3,000 genes, eight retained
responses and three replicates, plus constant/missing-leaf control responses:

| Preparation workload | Before median | After median | Ratio | Median peak RSS before/after |
| --- | ---: | ---: | ---: | ---: |
| Automatic independent replicates, 64,166 output rows | 0.429 s | 0.0904 s | 4.75× | 99.5 / 99.2 MiB |
| Explicit paired replicates with technical IDs/batches, 8,823 rows | 0.381 s | 0.0655 s | 5.82× | 81.5 / 81.4 MiB |

Complete TSV contents, column types/order and metadata match. Fixtures include
awkward literal headers, reversed sample metadata, partial missingness and
entirely missing observations. Timing includes input reads and expression
validation/conversion; it excludes fixture construction, result fingerprinting,
predictor preparation, output publication and model fitting. Process peak RSS
includes construction and fingerprinting. These are preparation measurements,
not whole-analysis speedups.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_expression_formatting.py \
  --case unpaired --output expression-unpaired.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_expression_formatting.py \
  --case paired --output expression-paired.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Query branch markers

Direct query matching indexes normalized exact IDs and the gene-list priority
once. Each tip checks suffixes at the existing underscore, hyphen and dot
boundaries. Exact sources retain priority, gene-list sources retain catalog
order, and FASTA IDs still require exact matching. Branch annotation reads the
node/tip columns directly rather than constructing Series for every branch.
Best-hit groups retain the existing global query order without sorting again
per node. BLAST filtering, best-hit selection and marker columns are unchanged.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `5f8cf15`, same immutable
image, one warmup and three measured fresh processes: 4,096 tips plus four edge
controls, 512 base query IDs plus overlapping suffixes and exact FASTA IDs,
internal branches and competing BLAST hits. Direct source matching took 1.704
to 0.0283 s (60.3×); complete 4,613-row branch annotation, including input/output
and BLAST processing, took 1.818 to 0.0506 s (35.9×). Complete direct-source
maps, output TSV bytes and reported marker count match. Median peak RSS was
about 78.8 / 78.6 MiB. Fixture construction/fingerprinting are excluded from
timing and included in peak RSS. Gains for smaller query catalogs will differ;
this does not measure the entire gene-evolution stage or plotting.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_query_markers.py \
  --output query-markers.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Seeded single-copy ortholog decay

Repeated decay calculations use cumulative Boolean intersections instead of
integer counters for all-present/all-single-copy metrics. When permutations
reuse more columns than a complete table pass, species-major presence and
single-copy masks are computed once. Small partial runs avoid that full-table
work. Species permutations, seed handling, requested count order, all/selected
metrics and summary/plot formats remain unchanged; input arrays are untouched.
Input tables require finite, non-negative integer counts within int64 range;
fractional values are rejected before conversion rather than silently truncated.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `dff3b95`, same immutable
image, one warmup and three measured fresh processes: 8,192 orthogroups, 64
species, 128 permutations, five requested subset sizes; selected mode also
includes 4,096 selected orthogroups. Calculation plus summary took 0.133 to
0.0216 s (6.13×) in all mode and 0.163 to 0.0265 s (6.17×) in selected mode.
Every seeded replicate value and complete summary TSV/type/order matches.
Median process peak RSS was 78.6 to 79.9 MiB (about 1.3 MiB more). Cached masks
use two Boolean bytes per all-table cell plus one per selected-table cell;
cumulative state uses less space than the previous integer counters.
Fixture construction/fingerprinting are excluded from timing and included in
peak RSS. These measurements exclude file parsing and figure rendering/export.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_ortholog_decay.py \
  --output ortholog-decay.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Unrooted branch-support mapping

Canonical split keys use the same smaller-side and lexicographic tie rules.
A cardinality bound avoids constructing a provably larger complement, and only
the selected side is sorted when sizes differ. Leaf uniqueness, topology/leaf
set agreement, complete support coverage, root-edge consistency and support
range checks are retained. Missing leaf names are rejected rather than converted
into the literal string `"None"`; a real leaf named `"None"` remains valid.

Linux arm64 Docker, Python 3.12.14, base `989e44b`, same immutable image, one
warmup and three measured fresh processes. Two trees have identical topology
with reversed child order, explicit support and deterministic branch IDs:

| Complete mapping workload | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| Balanced tree, 2,048 tips | 0.931 s | 0.0145 s | 64.3× |
| Comb tree, 1,024 tips | 0.208 s | 0.0681 s | 3.05× |

Every mapped branch value and diagnostic matches, and input trees are unchanged.
Median process peak RSS stayed about 148.5 MiB (balanced) / 167.7 MiB (comb).

A further pass (base `70b0185`, same workloads/runtime/repetitions) uses integer
bit masks over one sorted, operation-local tip catalog. It avoids descendant
name sets and sorted tuple keys during normal mapping. Equal-size complements
still select the lexicographically smaller side; errors decode the original
tuple previews, and the existing tuple-key helper APIs remain available.
All mapped values, diagnostics and input trees again match:

| Complete mapping workload | Before median | After median | Ratio | Process peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Balanced tree, 2,048 tips | 0.0145 s | 0.0103 s | 1.41× | 148.4 → 147.8 MiB |
| Comb tree, 1,024 tips | 0.0668 s | 0.00497 s | 13.4× | 167.7 → 145.3 MiB |

The comb workload uses 13.4% less total process peak memory. Masks still have
quadratic worst-case bit storage in tree size; this is a compact representation,
not a linear-memory guarantee. Timing includes both trees' validation, split construction, support
checks and final mapping; it excludes fixture construction/import, fingerprints,
tree inference, support estimation and the rest of branch-statistics generation.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_support_mapping.py \
  --output support-mapping-balanced.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_support_mapping.py \
  --shape comb --tips 1024 --output support-mapping-comb.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## HGT candidate branch summaries

Candidate summaries index the first retained leaf taxon once per branch instead
of filtering the leaf table for every candidate gene. Candidate order and
duplicates, missing/absent taxa, first-leaf selection, evidence counts, lineage
resolution and representative annotations remain unchanged.
Gene aggregation computes group counts once, converts branch IDs once, uses
tuple first rows and reuses taxonomy column names. Existing sort/tie policies,
ID formatting, categorical group order and optional-column defaults are retained.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `26a21cc`, same immutable
image, one warmup and three measured fresh processes: two overlapping candidate
branches over 2,048 genes, reversed candidate order, an absent gene, mixed
expression/intron/synteny evidence and contamination annotations. Branch and
raw-gene summarization took 0.778 to 0.143 s (5.44×). Complete raw/final branch,
gene and orthogroup tables, types and order match; median peak RSS stayed about
204.5 MiB. Further gene/orthogroup aggregation optimization (base `79dd19f`,
same workload/runtime/repetitions) took 0.912 to 0.137 s (6.65×), with complete
tables/types/order again matching. Corresponding median process peak RSS was
204.4 to 191.8 MiB (6.2% less). Timing excludes fixture construction, final fingerprints, SQLite reads,
scaffold context and plotting. The local taxonomy resolver has no database, so
this does not measure NCBI lookup cost or the entire HGT stage.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_hgt_summary.py \
  --output hgt-summary.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Focused HGT Pfam filtering

Qualifying query genes are indexed once per orthogroup instead of scanning
all event-gene links for every family. Saved-hit rows still receive structural
validation, but only requested queries are retained in memory. Exact event
pairs, scaffold eligibility, no-hit/missing distinctions, query coverage,
audit ordering and source revalidation remain unchanged.

Linux arm64 Docker, Python 3.12.15, baseline `b35f41e`, immutable image
`sha256:1cb47e896c475e3cba85e23729654de8dce6a7d5270bda89b3ca3ab0030ebe39`,
one warmup and three measured fresh processes: 2,048 families, 8,192 events,
65,536 links and 73,728 exact pair comparisons, including repeated local
gene names across families, excluded descendants, explicit no-hits and missing
search files. Median filtering time fell from 5.128 to 0.732 s (7.01×).
Median process peak RSS was 196.1 to 197.4 MiB, a 1.3 MiB increase for the index.
Complete selected events, event/pair/gene audits and source hashes match.

The existing Kanako cohort (34 events, 32 families, 764 links; 19 MiB of saved
RPS-BLAST tables) yielded the same complete outputs, including 14 passing
events and 74 passing pairs. Peak process RSS fell from 82.0 to 65.8 MiB
(19.8%). Its 0.238 to 0.230 s timings overlap between samples, so no speedup
claim is made for that small cohort. Timings include saved-hit parsing and
source verification, excluding fixture/input construction, imports,
fingerprinting and plotting; these are not whole-workflow speedups.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_focused_hgt_pfam.py \
  --output focused-hgt-pfam.json
```

Use `--support-root` for the baseline, with the same immutable Docker image.
To compare existing results, supply `--events`, `--links` and `--family-root`
together; saved `pfam_*` decision columns are removed before re-evaluation.
The JSON records configuration, input/output/source fingerprints, counts,
individual samples, Python/platform and the command. Benchmark inputs remain
unchanged and real project results are not overwritten.

## HGT host-scaffold classification

Isoform disagreement is determined with one grouped distinct-label count rather
than constructing a small table for each locus/rank. The same scaffold,
count-unit, locus and rank boundaries are retained, including agreement at one
rank and disagreement at another. Input filtering, taxonomy validation, locus
counting, missing-group behavior and scaffold composition are unchanged.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `5e07d5d`, same immutable
image, one warmup and three measured fresh processes: 2,048 input genes over
32 scaffolds and seven ranks, including shared isoforms, conflicts, missing
taxonomy, absent coordinates and trans-splicing. Complete classification and
aggregation took 0.441 to 0.0758 s (5.82×). All 14,161 gene/rank rows and 224
scaffold/rank rows, types, columns, order and index match; inputs remain unchanged.
Median process peak RSS was 84.3 to 82.7 MiB. The local rank resolver returns
fixed lineages; this excludes NCBI database lookup, file parsing, fixture
construction and fingerprints, and is not a full HGT-stage measurement.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_scaffold_construction.py \
  --output scaffold-construction.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## HGT host-scaffold context

Gene context is assigned by column rather than by individual cell. Shared
scaffold totals are referenced without copying each metric dictionary per gene.
Per-species input streaming, strict taxonomy-table validation, rank missingness,
union-of-candidate-loci background exclusion and recipient-only branch pooling
are unchanged. Output column types, row/index order and scalar duplicate-index
update behavior are retained.

Linux arm64 Docker, Python 3.12.14, pandas 3.0.6, base `1ce15e2`, same immutable
image, one warmup and three measured fresh processes: two species with 2,048
taxonomy genes each, seven ranks, 64 total scaffolds, 2,050 candidate gene rows
and 33 candidate branches. Complete attachment, including file reads, strict
validation, full/background composition and branch pooling, took 1.520 to
0.782 s (1.94×). Complete branch/gene TSV contents, types and index/order match.
Median process peak RSS was 102.7 to 103.0 MiB (about 0.3 MiB more). The fixture
includes shared isoform loci, reused IDs across species, missing mappings and
unresolved recipients. Timing excludes fixture construction and fingerprinting;
peak RSS includes both. No taxonomy database lookup, candidate discovery or
full HGT-stage speedup is measured.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_scaffold_context.py \
  --output scaffold-context.json
```

Use `--support-root` with a complete baseline support tree and keep the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Indexed FASTA output formatting

Plain alphabetic sequence strings are emitted in 60-character slices instead
of using a general paragraph wrapper. Headers and line endings are unchanged.
Empty, gapped, whitespace-containing and other nonalphabetic sequences retain
the original wrapping behavior, as do string subclasses. Index schema, search
options, source order, decompression, storage budgets and integrity checks are
unchanged.

Linux arm64 Docker, Python 3.12.14, baseline `5c17333`, the same immutable image,
one warmup and three measured fresh processes: 4,096 records of 1,536 characters
each, interleaving DNA/protein, lowercase, gap/stop and whitespace cases:

| Operation | Before | After | Speedup |
| --- | ---: | ---: | ---: |
| Record formatting to a text buffer | 0.417 s | 0.089 s | 4.69× |
| Indexed extraction API including search, decompression and file output | 0.456 s | 0.115 s | 3.97× |

Both complete output byte fingerprints match. Extraction uses reversed query
order, case-insensitive variants, species prefixes and `require_all`; the real
SQLite builder uses its default storage budgets. Source FASTA and database
bytes remain unchanged and database integrity verification succeeds before
and after extraction. Median process peak RSS was 46.9 to 47.7 MiB, including
fixtures; no memory reduction is claimed. The 32-record/90-character control's
extraction difference was only 0.590 to 0.401 ms. Timings exclude fixture/index
construction and fingerprints. These are formatting and extraction API
measurements, not complete CLI, store construction or scientific analysis runs.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_fasta_output.py \
  --output fasta-output.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_fasta_output.py \
  --records 32 --length 90 --output fasta-output-small.json
```

Use `--support-root` with a complete baseline support tree and the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## GRAMPA species-gene summary assignment

The parsing CLI fills a temporary row/species object array and writes the
species columns once. Gene-tree parsing and ordered process results, repeated
maps, gene order, missing-tree blanks and final merges are unchanged. Species
names that collide with detailed-table fields or duplicate names retain the
original labelled writes.

The ordered gene-tree filename list is read literally: names `NA`, `NULL`,
`nan`, and `001` remain filenames. Empty fields retain their missing-value
behavior.

Linux arm64 Docker, Python 3.12.14/pandas 3.0.6, baseline `3a05dd0`, the same
immutable image, one warmup and three measured fresh processes:

| Complete CLI fixture | Before | After | Speedup |
| --- | ---: | ---: | ---: |
| Modern format, 2,048 trees, 32 species, one process | 4.740 s | 1.335 s | 3.55× |
| Legacy format, 1,024 trees, 32 species, two processes | 2.910 s | 0.793 s | 3.67× |

Both fixtures contain two interleaved maps per tree, mixed prefix/suffix gene
labels and a detailed record without an input tree. Complete output bytes,
inferred column types, progress text (except start/end timestamps), stderr and
source fingerprints match. The largest child process peaked near 154 MiB for
the modern fixture and 147 MiB for the legacy fixture on both versions; no
memory reduction is claimed, and this is not summed process-tree memory.
A 32-tree/four-species fixture took 0.556 to 0.532 s, dominated by startup;
no reliable speedup is claimed for that small case.
Reusing the already extracted species label instead of extracting it again
when removing the gene prefix gives a further 1.12× on the modern fixture:
1.332 to 1.185 s against baseline `788aaf7`, with the same complete output
fingerprints and near 154 MiB largest-child RSS. Qualified labels, normalized
hybrid names and legacy suffix matching retain their original behavior.
Avoiding Path construction for plain basenames gives a further 1.12× against
baseline `21dc2e8`: 1.166 to 1.039 s on the modern fixture. Names with path
separators or drive syntax, empty names and `.` still use Path; taxonomic parsing
and suffix stripping are unchanged. The legacy/two-process fixture changed
0.741 to 0.709 s (1.05×), and the small fixture 0.529 to 0.531 s (no gain).
Complete fingerprints match in all three comparisons. Largest-child RSS was
154 to 152 MiB for the modern fixture and near 147 MiB for legacy; no memory
reduction is claimed. POSIX paths and Windows drive/UNC paths retain their
basename semantics.
Timing includes CLI startup, tree parsing, file reads, merges and writing the
summary; fixture creation and fingerprints are excluded. It does not measure
GRAMPA reconciliation or the full HGT workflow.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_grampa_summary.py \
  --output grampa-summary.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_grampa_summary.py \
  --trees 1024 --format legacy --cpus 2 --output grampa-summary-legacy.json
```

Use `--support-root` with a complete baseline support tree and the same
`GG_CONTAINER_DOCKER_IMAGE` immutable image ID for both runs.

## Alignment-statistics I/O

Both summary readers keep at most eight pending reads per configured worker,
consume completion notifications and discard completed futures. They retain
their original worker count, named-column mapping and failure behavior. Inventory
and output tables still require memory proportional to the number of families;
only queued/completed task retention is bounded. Queued work is cancelled on
failure or iterator close, and active I/O finishes before the executor exits.

Linux arm64 Docker `local/genegalleon:dev`, Python 3.12.14, base `e56c314`, four
workers, one warmup and three measured fresh processes: 10,000 raw statistics
TSVs took 7.01 s to 6.30 s (1.11×), with median peak RSS 110.2 to 98.7 MiB
(10.5% less). A 1,000-family query2family ZIP fixture took 1.05 to 1.04 s with
about 99 MiB RSS on both versions; no speedup is established for that smaller
workload. Complete result TSV bytes match for both fixtures. Fixture generation
is excluded from time, but included in process peak RSS.

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_alignment_summary.py \
  --output /tmp/alignment-summary.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_alignment_summary.py \
  --reader query2family --storage zip --families 1000 --output /tmp/alignment-summary-zip.json
```

Use `--support-root` with a complete baseline support tree for comparison.

### Parsing small statistics tables together

Both readers group up to 256 simple, single-record numeric TSVs per pandas
parse. The fast path checks the header and restores the requested column order.
Quoted fields, multiple records, larger files (over 8 KiB), unsupported numbers
and ambiguous headers go through the original individual reader. Concurrency
and the limit on outstanding reads are unchanged.

The commands above were repeated on 2026-12-12 with four workers in Linux
arm64 Docker (`local/genegalleon:dev`, image `6c5e96f77c8a`, Python 3.12.15).
The baseline used the pre-change local support tree at `3bb41ea4` with its
existing uncommitted changes. Each pair alternated order in fresh processes.
The medians exclude one warmup pair and include three measured pairs.

| Input | Previous time | Batched time | Previous peak RSS | Batched peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 10,000 orthogroup TSVs | 5.910 s | 1.145 s | 90,372 KiB | 89,016 KiB |
| 1,000 query2family ZIP members | 1.246 s | 0.754 s | 85,088 KiB | 85,560 KiB |

The complete output TSV hashes matched across all runs of each workload.
Timing covers the reader only. Peak RSS includes fixture generation. The ZIP
case used 472 KiB more median peak RSS. These fixtures do not establish
end-to-end or shared-filesystem performance.

### Reading a summary from one archive generation

The orthogroup and query2family commands now check the archive index at the
start and end of a summary. Workers share bounded ZIP directory caches. Both
alignment tables, file counts and any requested search settings use the same
snapshot. A standalone call to the alignment reader takes its own snapshot.
An archive update or interrupted index publication detected at the final
check stops the command before it replaces any summary tables. Retry after
the producer has finished. The snapshot covers archive metadata. Keep live
files stable while reading them.

The shared producer lock now spans the read phase. Archive maintenance that
requires exclusive access may wait until the workers finish. The lock is
released before output serialization.

## Verification

`workflow_api.py capabilities` advertises
`verify_batches=shared-source-verification-v1` and `verify_batch_limit=32`.
Use `verify --batch-file PLAN.json` instead of `--family-id`, keeping the existing
`--root`, `--workspace-root`, required steps and terminal profile. A plan is:

```json
{"schema":"genegalleon-verify-batch-v1","requests":[
  {"family_id":"OG0000001","attempt":"/workspace/output/observations/ATTEMPT",
   "recorded_workspace_root":"/workspace"}
]}
```

The `verify` envelope contains `batch_schema` and ordered `results`, each with
the unchanged single-family result schema. At most 32 distinct families are
allowed. Missing or stale artifacts stay family-local unverified results;
malformed evidence or a failed shared final content fence rejects the query.
Each exact attempt, receipt, family status and workspace mapping is rechecked.
Hashes of shared inputs are read once and rehashed before returning any results.
kfauto negotiates this capability, consumes each exact result in the current
32-record collector chunk and retains scalar queries for older runtimes.

## Audited database publication

The gene-summary core uses `gene_family_database_pipeline.py` to keep audit,
private DB build and provenance construction in one process. The pipeline accepts
repeated `--audit=TOKEN`, `--database=TOKEN`, and `--record=TOKEN` options carrying
the same argv tokens as the three standalone commands. It requires one matching
workspace/store and sole database output. Standalone commands remain available.

The audit checks all manifests, required inventories and CSUBST branch identity.
The DB remains private while its record is constructed from the private bytes at
the final declared output path. Unique source contents, collection membership,
manifests and archive generation are then revalidated before publication. The
existing namespace/manifest locks, atomic create/replace modes and exact attempt
record are retained. Audit progress shows `database_build` during SQL construction
and `source_revalidation` during the final fence; audit telemetry is never a
workflow completion proof.

Uniform large TSVs spool their original inferred pandas frames to private disk
and read them back without reparsing CSV. RAM stays chunk-bounded. Any dtype
promotion retains the original second CSV pass, preserving leading zeros,
nullable Boolean values, missingness, quoted tabs and multiline fields. Spools
are private temporary files and are removed on success, error or iterator close.
Spooling stops and cached chunks are discarded once a dtype change makes reuse
impossible. The extra disk writes are the main tradeoff; mixed-type files cannot
claim this parse saving.

## PDF worker

`Rscript workflow/support/tree_plot_batch.r PLAN.json` renders 1..32 jobs in one
R process, reusing loaded packages. The plan is a JSON array:

```json
[{"id":"OG0000001","cwd":"/workspace/scratch","output":"/workspace/result.pdf",
  "args":["--stat_branch=/workspace/stat.branch.tsv",
          "--max_delta_intron_present=-0.5","--panel_widths_mm=tree:60",
          "--panel1=tree,bl_rooted,no,no,L","--show_branch_id=no",
          "--event_method=species_overlap","--species_color_table=PLACEHOLDER",
          "--pie_chart_value_transformation=identity","--long_branch_display=no"]}]
```

Supply absolute input file paths. Each job uses a fresh environment, input cache
and scratch directory. Graphics devices, options and the optional species parser
are reset between jobs; garbage collection bounds retained family data. Input
file content/signatures (including comma-containing filenames) and the exact
cached renderer source bytes are fenced
before atomic PDF publication. An individual render failure preserves its prior
output and does not contaminate later jobs.
IDs and output paths must be unique. `PLAN.json.results.json` reports ordered
per-job exit codes, including 42 for unavailable optional ggimage, with
`completion_evidence=false`. The process exits nonzero if any job fails.

A caller must still record and verify each family's provenance and exact attempt
using the workflow's normal stage functions. This renderer does not submit jobs
or change single-family array scheduling; one-family jobs retain the existing R
CLI, and their startup is not amortized by this batch interface.

## Comparable synthetic measurements

Linux arm64 Docker `local/genegalleon:dev`, Python 3.12.14; same container and
inputs, fresh processes, one warmup plus three trials for API/PDF/pipeline.
Large-file DB measurements use three trials, after prior workload warmup.
The comparison base is `3aecee4`. Times exclude fixture generation. No scheduler
workload or production completion-rate claim is involved.

| Workload | Before median | After median | Ratio |
| --- | ---: | ---: | ---: |
| 16 families, five declarations each, shared 64 MiB source | 0.971 s | 0.125 s | 7.77× |
| Eight tree PDFs, separate R processes versus one worker | 9.188 s | 2.796 s | 3.29× |
| 128 audited families, 32 MiB alignments, complete DB/record pipeline | 1.164 s | 1.019 s | 1.14× |
| One 131,072-row TSV, 24 numeric metrics, complete DB build | 1.413 s | 1.390 s | 1.02× |

PDF and DB timings were rerun after adding the renderer source fence and early
spool disposal. The many-small-file DB control changed 2.128 to 2.236 s; an earlier
run changed 2.153 to 2.129 s. Large-file DB gains also varied from 1.10× to 1.02×,
so removing the second CSV parse does not establish a reliable overall DB gain.
API parent peak RSS was about 108 MiB before/after. PDF worker peak RSS increased
about 11 MiB (229 to 240 MiB); a warmed R namespace remains resident. Uniform
large-file DB peak RSS stayed about 134 MiB. The combined audited DB
child retained about 13 MiB more (118 to 131 MiB) because both audit and DB
modules remain loaded; the parent fixture process used less memory.
Verification decisions/contracts, sorted SQLite schema/rows, recorded input
fingerprints and audit rows match. PDF drawing bytes match after removing only
CreationDate/ModDate. SQLite binary hashes can differ because parallel insertion
order varies; each generated provenance record must match its own DB bytes.

Run comparable revisions through the existing runtime wrapper, without parallel
benchmarks or tests:

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_remaining_io.py \
  --case verify-batch --output /tmp/verify.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_remaining_io.py \
  --case pdf-batch --output /tmp/pdf.json
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_summary_pipeline.py \
  --output /tmp/pipeline.json
bash workflow/tests/run_in_runtime.sh python workflow/tests/benchmark_orthogroup_database.py \
  --output /tmp/database.json
```

The first three accept `--support-root` for a complete saved baseline support
tree; the DB benchmark accepts `--source` for the baseline generator. Compare
logical outputs and recorded inputs, validate each record's actual output hash,
and report RSS/disk tradeoffs alongside timing.

## Runtime and genome-index verification boundaries

ANNEVO's single-prediction and multi-species producers and OrionGeno's predictor
share runtime verification results only inside their current invocation.
First use retains ordinary model/Python hashes and exact tree membership checks.
Later boundaries check every known member's identity and link target, plus all
directory generations including the root, without enumerating the tree again.
Directory generations are checked again after members to reject additions during
verification. Receipts and inventories remain bound to fresh content hashes;
observed failures cannot refresh a proof. Parallel ANNEVO decoders serialize proof
updates. Each prediction checks its runtime after output hashing, and campaign
publication checks all used proofs. A later invocation starts fresh; these proofs
are never persisted.

The cached genome-index context similarly reads source bytes once and fences the
source before index publication and after use. Ordinary index-output receipt
verification remains independent. Source keys, index layout and scientific
outputs are unchanged.

The focused benchmark uses a 256 MiB model, 4,096 small runtime files in 256
nested directories, and a 256 MiB FASTA with a warm native pysam index. It repeats
seven verification boundaries/index contexts in each fresh worker, with one
warmup and three measured trials. Fixture creation and cold index construction
are outside timing; peak RSS includes them. Logical fingerprints cover model and
all runtime-member content hashes, fetched DNA, complete index-output hashes and
normalized index receipt keys. Only the temporary genome pathname is normalized.
This measures verification overhead, not GPU inference or a complete workflow.

On 2026-10-15, Docker Linux/arm64 with Python 3.12.15 compared a saved support
snapshot from before this change against the updated implementation. Trials
alternated baseline/current order after warmup; all logical fingerprints matched.

| Synthetic verification workload | Before median | After median | SHA-256 bytes before / after | Directory scans before / after |
| --- | ---: | ---: | ---: | ---: |
| Seven runtime/model verification boundaries | 1.825 s | 0.317 s | 1,792 / 256 MiB | 3,598 / 514 |
| Seven warm genome-index contexts | 2.532 s | 0.857 s | 5,384 / 1,800 MiB | 0 / 0 |

Runtime model hashing fell from seven full reads to one. Each index context still
reads its source afresh, but its repeated source guards now check identities;
output verification remains unchanged. Median process peak RSS was 90.4 / 79.1
MiB for the runtime workload and 79.6 / 80.5 MiB for indexing. Runtime proofs keep
one inventory and its member paths in memory for the invocation; this small
fixture does not establish peak memory for a full production environment.

Save the baseline support tree before changing code, then compare both versions
without concurrent builds or tests:

```bash
GENEGALLEON_DOCKER_EXTRA_BINDS=/tmp/gg-verification-baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_verification_boundaries.py \
  --baseline-support /tmp/gg-verification-baseline --output tmp/verification-comparison.json
```

The JSON records source hashes, environment, every trial, operation counts, peak
RSS and logical fingerprints; unequal outputs fail the comparison.

## Verification in other workflow stages

- Genome evolution's pairwise-synteny planner hashes the union of its inputs in
  one fresh batch. Repeated species, GFF-derived chromosome lengths and dS input
  aliases share physical-file reads. Pair tables, genetic-code tables and
  selected-view manifests/maps are fenced from their first read through the end
  of planning. Later stage verification still starts fresh.
- Gene evolution's CDS input-view builder uses the verified resolved-FASTA hash
  for its view identity. A reused view still checks its actual files, and source
  identities are fenced through that check. Reuse and concurrent publication
  require exactly the recorded regular files; extra members and redirected
  views are rejected. Creating hard links changes inode ctime, so a new view
  gets a separate full-byte proof after linking and before
  publication; the earlier proof is never refreshed from metadata alone.
- Input generation's BUSCO guide shares a matching sketch's first content proof
  with its immediate checksum lookup. A cache repair starts a new proof after
  its writes. The later complete pre-comparison cache read remains independent,
  as do final input/tool/cache and published-output checks.
- Shared provenance hashing computes a raw directory's member count during its
  digest traversal. Species-tree and other logical-directory consumers retain
  the same digests, sizes, member counts and raw/ZIP agreement checks. An audit
  still enumerates directory generations and rehashes content before acceptance,
  including when filesystem attributes remain unchanged.

The audit also inspected transcriptome FASTQ completion contracts, FASTA SQLite
freshness and gene-summary/database publication scopes. Their final content,
transport-copy and producer/consumer checks establish distinct boundaries and
remain in place. Scientific thresholds, sequence selection, stage ordering,
manifest formats and archive layouts are unchanged.

Additional benchmark cases use four 64 MiB FASTAs across fourteen synteny pairs;
two 64 MiB source/resolved FASTA pairs and seven warm CDS-view checks; seven
64 MiB matching BUSCO-cache payloads followed by their separate pre-comparison
read; and seven audited traversals of 4,096 small files in 256 nested directories.
The CDS fixture supplies synthetic resolution metadata to isolate verification,
and verifies the actual view identity and output bytes. Synteny fingerprints keep
all scientific inputs, pairs, parameters and real tool identities; only temporary
workspace path prefixes and GG helper-code identity fields are normalized or
excluded. Exact implementation hashes are recorded separately. Native tool
metadata lookup, fixture creation and final benchmark-only output inspection are
outside timing. Peak RSS includes setup and imports.

On 2026-10-15, the same Docker Linux/arm64 image and Python 3.12.15 compared a
support snapshot saved before these four changes against the updated code. One
warmup and three measured trials per version alternated baseline/current order;
all logical output fingerprints matched. No tests or builds ran concurrently.

| Synthetic verification workload | Before median | After median | SHA-256 bytes before / after | `os.scandir` calls before / after |
| --- | ---: | ---: | ---: | ---: |
| Four species reused in fourteen synteny pairs | 0.966 s | 0.138 s | 1,792 / 256 MiB | 0 / 0 |
| Seven warm CDS-view checks | 1.817 s | 1.361 s | 3,584 / 2,688 MiB | 0 / 0 |
| Seven matching BUSCO sketches and comparison check | 0.704 s | 0.472 s | 1,344 / 896 MiB | 0 / 0 |
| Seven audited logical-directory digests | 5.290 s | 5.148 s | 0.875 / 0.875 MiB | 25,186 / 21,588 |

Synteny hashes each unique physical input once per plan; warm CDS views remove
one resolved-target read per species. BUSCO removes one payload read but adds a
small metadata-file proof, so its total SHA-256 call count stays at 21. Directory
content reads stay unchanged: only the separate counting traversal is removed,
reducing `os.scandir` calls by 14.3%. Its timing difference is small and does not
establish a general workflow speedup. Byte totals above round small metadata and
helper files. These cases measure verification overhead, not complete analyses.

Median process peak RSS before/after was 69.7/69.7 MiB for synteny, 103.7/103.7
MiB for CDS views, 70.1/70.2 MiB for BUSCO and 93.0/81.7 MiB for directories.
Proofs and input unions retain paths and filesystem identities for their local
scope; these small fixtures do not establish production peak memory.

```bash
GENEGALLEON_DOCKER_EXTRA_BINDS=/tmp/gg-stage-verification-baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_verification_boundaries.py \
  --baseline-support /tmp/gg-stage-verification-baseline \
  --cases synteny-plan cds-view busco-cache logical-directory \
  --mib 64 --files 4096 --boundaries 7 --repeats 3 \
  --output tmp/stage-verification-comparison.json
```

## Stage preparation, family summaries and ordered alignment queues

Pairwise synteny prepares each distinct complete source description and mapping
threshold once within the analysis command. Private temporary generations hold
the existing BED, peptide, ID map, normalized coordinates and metadata. Each pair
gets independent copies, checked against the generation's content hashes, so
native tools cannot modify preparations used by later pairs. Source and generated
file identities remain fenced through the last native command. No raw sequence
cache persists in RAM across species, and generations are removed on success or
failure. Later stage verification still performs its independent full reads.

Ortholog summaries finish strict/weak-copy, displayed-duplication, synteny and
UFBoot evidence one family at a time. A family's parsed branch table, CDS IDs,
validated tree and ancestor chains are shared, then released. Species-tree
parsing and target-ancestry ranks are shared only within that command, including
the optional presence/absence table. Source generations, raw/ZIP archives,
query FASTAs, manifests and selection metadata remain observed until the complete
set of staged tables is ready. Output roles must be distinct and cannot replace
read inputs. Any failed read, verification, table write or installation rolls
back the table set; an earlier family's mutation still fails after its parsed
data has been released. Scalar helper APIs remain fresh outside these scopes.
Selection rules, support values, missingness, output columns and deterministic
row/lane order are unchanged.

Pairwise dS and WGD keep at most eight times the configured worker count in their
ordered alignment queue. The bound includes completed results waiting behind a
slow earlier pair. Closing or failure cancels queued work; active jobs finish
before the executor exits. Pair selection, alignment settings, genetic codes,
scientific sample limits and TSV order are unchanged. This bounds futures and
alignment-result retention, not all input pair/request collections. A slow first
job can still hold up ordered output and leave workers idle once the window is
exhausted; this is a memory/throughput tradeoff, not a claim that MAFFT itself is
faster. Alignment-helper provenance includes the queue implementation.

The synteny renderer uses one karyotype process per pair for multiple formats.
The existing `--format` CLI remains available; `--formats=pdf,png,svg` shares
imports while creating and closing a fresh figure for each format. Inputs are
fenced again inside each atomic plot/report publication. A later format's failure
preserves its previous output and does not run subsequent formats. The diagnostic
command log records the actual batch invocation; figure paths, style-report
schema and per-pair directories are unchanged. All requested plot/report paths
are checked together before rendering, including aliases of later formats.

ANNEVO and OrionGeno selected-runtime reads fence the complete verification,
including the model check and OrionGeno's package-inventory subprocess. Both
standalone calls and a shared invocation proof recheck known runtime members
before accepting a receipt. A shared proof still avoids repeated full hashes
and directory enumeration.

`benchmark_stage_efficiency.py` compares a saved support snapshot against the
current code in fresh processes. It checks complete outputs, normalizing only
temporary workspace prefixes and non-scientific plotting metadata. Preparation
uses four species with 4,000 900-nt CDSs each across fourteen pairs, substituting
only the native search/screen calls. Summary cases use 128 copies of the existing
45-node weak-duplication fixture, including query-based closest selection. The
queue case uses 20,000 ordered 4-KiB results, four workers and a slow first job;
it isolates scheduling/result memory rather than scientific alignment. Plotting
uses actual PDF/PNG/SVG rendering with a fixed metadata epoch and SVG hash salt.
Fixture creation and final fingerprints are outside timing; peak RSS includes
setup/imports and reports the larger of parent or largest child, not their sum.

```bash
GENEGALLEON_DOCKER_EXTRA_BINDS=/tmp/gg-stage-efficiency-baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_stage_efficiency.py \
  --baseline-support /tmp/gg-stage-efficiency-baseline/baseline-support \
  --output tmp/stage-efficiency-comparison.json
```

On 2026-10-15, Docker Linux/arm64, Python 3.12.15 and the same immutable image
compared a support snapshot from `fe8a23aa` with the updated implementation.
Each case used one warmup and three measured fresh processes, alternating
baseline/current order, without concurrent tests or builds. All logical output
fingerprints matched. Complete PDF/PNG/SVG output bytes also matched after the
documented metadata normalization; a regression test compares all three formats
with a fixed metadata epoch/hash salt.

| Synthetic workload | Before median | After median | Relevant operation counts before / after | Peak RSS before / after |
| --- | ---: | ---: | --- | ---: |
| Four-species preparation across fourteen pairs | 14.079 s | 2.786 s | FASTA parses 28 / 4; GFF parses 28 / 4 | 69.5 / 66.8 MiB |
| 128-family summary with weak-copy evidence | 0.454 s | 0.451 s | Branch reads/index builds 512 / 128; CDS-ID reads 256 / 128 | 104.4 / 101.0 MiB |
| Same summary with closest-query selection | 0.678 s | 0.610 s | Species-tree parses 256 / 1; family index builds 768 / 128 | 108.9 / 107.1 MiB |
| 20,000 ordered 4-KiB results, four workers | 0.284 s | 0.540 s | Submitted before first result 20,000 / 32 | 133.3 / 20.9 MiB |
| One karyotype in PDF, PNG and SVG | 6.979 s | 2.929 s | Python plot processes 3 / 1 | 205.0 / 209.2 MiB |

Preparation and plotting isolate the affected overhead; these results do not
establish whole-workflow speedups. Summary timings overlap between trials, so no
reliable time saving is claimed for those small families despite the reduction
in reads and parsing. The ordered queue reduces this fixture's peak RSS by
84.3%, but costs about 0.26 s more over 20,000 near-empty tasks. It is a memory
improvement, not a scheduler-throughput improvement. Actual MAFFT throughput was
not benchmarked. Plot workers retain imports between formats and used about
4.2 MiB more largest-process RSS in this fixture.

The queue row comes from a follow-up with the final eight-jobs-per-worker window:

```bash
GENEGALLEON_DOCKER_EXTRA_BINDS=/tmp/gg-stage-efficiency-baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_stage_efficiency.py \
  --baseline-support /tmp/gg-stage-efficiency-baseline/baseline-support \
  --cases ordered-queue --output tmp/stage-efficiency-queue-final.json
```

The initial all-case comparison used a smaller window. A separate 8/32/128-job
window sweep motivated increasing the four-worker limit to 32 to reduce waiting
overhead while keeping memory bounded. Both result files retain every trial,
operation count, source hash and logical fingerprint for their actual code.
