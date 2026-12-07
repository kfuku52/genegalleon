# HGT PDF rendering performance

The focused HGT renderer replays the saved gene-evolution plot settings for page
one and adds donor/recipient genomic context on page two. Rendering existing
results does not require rerunning tree inference or HGT detection.

Profiling large saved-input plots identified four expensive operations:

- Constructing a data frame for every gene-by-intron-site cell.
- Scanning every later gene row for each intron connection.
- Constructing a data frame for every alignment run and domain interval, and
  repeatedly ordering identical domain sets along a sequence.
- Scanning all compressed noncoding gaps for every plotted genomic coordinate.

The renderer now assembles cells and intervals in batches, indexes nearby intron
occurrences, reuses ordered domain sets, and uses prefix offsets plus binary
search for compressed coordinates. It preserves cell states, phase ambiguity,
reciprocal connection rules, interval ordering, coordinates and missing-data
diagnostics.

Alignment domain keys use an interval sweep over the existing monotone
trimmed-to-untrimmed mapping. Active counts retain repeated overlapping labels;
inclusive endpoints, missing mappings and the final stacking order are unchanged.
Intron event rows and cell columns are assembled in batches, and a nongap mask is
reused without removing nucleotide validation. Domain sweeps use indexed query
groups and parallel event vectors while retaining stable boundary ordering.
Context gap types use a sorted span index and prefix maximum ends to test exact
containment and overlap, preserving each locus rather than merging loci.

Focused exports now send up to eight OGs at a time to the existing
`tree_plot_batch.r` worker. Each job evaluates gene evolution's shared
`stat_branch2tree_plot.r` source with its own saved settings and inputs; there is
no separate tree renderer. The worker restores plot options, theme, species
parser and random state between jobs, releases each job's data, and preserves
input/source mutation checks and failed-output isolation. Context and annotation
caches remain shared across the export. Event-gene links are indexed by family.

Each context page verifies the exact annotation, classification, taxonomy and
neighbor-family inputs it uses, including cached dependencies. The final export
still hashes every accumulated input before completing. This removes repeated
reads of unrelated earlier pages without replacing content hashes with file
timestamps or treating a batch receipt as proof of workflow completion.

## Verification and measurement

Compare frozen and current helpers in the same dependency runtime, with the same
saved branch tables, alignments, domains, genomic models, annotations, event
selection and plot settings. Run timings serially, exclude warmups, and retain
individual wall times and peak RSS. Use profiling to locate expensive functions;
distinguish profiled measurements from ordinary throughput measurements.

Require exact equality of intermediate objects and complete audit tables. Compare
both PDF pages after removing only document creation/modification timestamps;
also compare the merged PDF bytes. Preserve input digests and renderer parameters
with the private benchmark outputs rather than committing research files.

Regression tests cover intron phase/gap states, sparse cell grids, first-row and
reciprocal-nearest ties, domain stacking and gap-separated alignment runs. An
independent point-membership oracle checks inclusive domain endpoints, repeated
overlaps, missing mappings and complete plot layers. Context tests check exact
floating-point results at gap boundaries, large coordinates, numeric-type
behavior, gap classification against individual loci, and PDF/audit equality
against the scalar transform. Batch tests retain failed-output isolation and
source-change rejection.

`workflow/benchmarks/benchmark_focused_hgt_render.py` compares complete saved-input
exports, including the native tree PDFs, merged two-page PDFs, ordered audit
tables, replayed settings and consumed-input hashes. It runs warmups and alternating
trials in one dependency runtime. Supply frozen support directories and a private
plan containing each family's `events.tsv` and `links.tsv`:

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_focused_hgt_render.py \
  --inputs /path/to/saved-inputs --event-plan /path/to/family-requests \
  --families OG0001 OG0002 --baseline-root /path/to/baseline/support \
  --candidate-root /path/to/candidate/support --trials 3 --output /path/to/comparison
```

Inputs must be available inside the selected runtime. Peak Python RSS and the
largest R child's RSS are reported separately; they are not summed. Regression
tests also check family/event isolation across batch boundaries and refusal of
missing, mismatched or failed worker receipts.

Use the existing check entrypoint and runtime freshness checks described in
[Development and Tests](development-and-tests.md#choose-checks-for-a-change).
An isolated package library in a pinned comparison image is useful for measuring
the change; fresh production-image validation is a separate requirement.

The 2026-10-08 saved-input benchmark and its raw trials are kept outside version
control. These measurements describe rendering kernels and representative PDFs;
they do not establish total runtime for a new cohort, remote acquisition speed,
or SIF compatibility.

## Per-family summary plots

The ordinary summary renderer also uses a source-bound private candidate index.
It reads each full candidate table once with the existing whole-table pandas
inference and indexes exact family frames, retaining row order and dtypes.
The majority-species prefix is computed once, including its existing lexical
tie-break and nonempty-taxonomy rule. Original candidate tables and family
artifacts remain the declared provenance inputs; the index is a disposable cache.
Changed sources invalidate it, and damaged frame payloads fail before use.
When either source timestamp has whole-second precision, readers also verify
the original content digest with the shared streaming hash helper. Metadata
cannot distinguish a same-size write with a restored mtime on these filesystems.
This requires reading bytes again, while avoiding repeated pandas parsing and
preserving whole-table types. Fine-precision inputs retain the metadata path.

`hgt_summary_plot_workers=auto` bounds parallel rendering by allocated CPUs and
one worker per 8 GiB of tool-memory budget. Workers use separate temporary
render directories and one BLAS/OpenMP thread each. Failed workers propagate
failure after all launched workers finish. Current completed family outputs
retain their bytes and timestamps on resume; stale inputs still require the
standard rebuild policy. No scientific score, family selection or plot setting
changes with the worker count.

The paired candidate-input benchmark includes cold index preparation and checks
identical annotated TSV bytes. Run both modes with the same baseline ref and
arguments, alternating their order for at least three trials:

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_hgt_plot_inputs.py \
  --baseline-ref BASELINE_COMMIT --mode baseline --families 32 --genes-per-family 1000
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_hgt_plot_inputs.py \
  --baseline-ref BASELINE_COMMIT --mode indexed --families 32 --genes-per-family 1000
```

Report the source bytes, output SHA256, individual wall times and peak RSS.
Add `--coarse-timestamps` to both modes to include strict content hashing in the
comparison; do not apply fine-precision timing claims to that case.
This measures candidate preparation/annotation, not total R rendering time or
whole-project speed. Integration tests compare serial and concurrent native
PDFs under the same RNG state after removing only creation/modification dates,
and verify unchanged
completed outputs on resume.

Focused native tree batches install the complete bundled `genegalleon.treevis`
package with `R CMD INSTALL` into a private temporary R library before rendering.
That child process places this library before the image's installed copy, so a
mounted workflow uses its own package revision even with a qualified older SIF.
The library is shared by the bounded batch and removed afterwards; the SIF,
global R libraries, scientific inputs and previous outputs remain unchanged.
Installation failure stops the batch instead of falling back to another package.
The package source directory remains a declared focus-provenance input.

### All-candidate HGT figures

A plot worker prepares up to four families, checking each figure's existing
provenance before scheduling a redraw. With one pending figure it launches
the standalone renderer. With two or more it sends the same arguments to the
existing R batch renderer. The worker keeps those families' materialized inputs
in private scratch until publication. The CPU and worker-memory limits still
apply per worker. The first worker that needs rendering installs treevis
directly in the run's private library and checks the installed package before
sharing it.

The R worker restores the attached packages and random state between figures.
This matters for seeded point panels because attaching ggtree consumes a random
draw. A redraw stages the annotated TSV and PDF together before replacing the
published files. After a batch with a mixture of successes and failures, the
core records each successful family's provenance and reports a failed job. An
invalid batch receipt stops publication for the batch.

On 2026-12-01, SHIROKANE jobs `133866380` and `133866383` compared `8ca34294`
with `810d1ef5`. Each used the project SIF, four allocated CPUs, four permitted
workers and a private ZIP-backed projection of the production family inputs.
Both variants started from the same prepared DB with external taxonomy and
trait-focused rendering disabled. Each had one warmup, then three fresh runs
in alternating order. The first sample reused the eight orthogroups in the
[scoped summary benchmark](benchmarks/scoped-summary-2026-12-01.md); seven produced
figures. The second took 16 evenly spaced orthogroups from the sorted candidate
families with 25–250 branch rows and a recorded H event or transfer.

| Median per job | 7 figures before | 7 figures after | 16 figures before | 16 figures after |
| --- | ---: | ---: | ---: | ---: |
| Fresh HGT stage | 43.62 s | 41.82 s | 70.04 s | 64.23 s |
| Time after the five HGT tables appeared | 34.41 s | 32.81 s | 57.83 s | 52.82 s |
| Peak child-process RSS | 304.7 MiB | 355.9 MiB | 303.5 MiB | 368.1 MiB |

All five scientific TSVs, all annotated branch TSVs and all PDFs matched across
revisions. PDF comparison fixed the R seed and normalized creation and
modification dates. One restart per variant preserved every PDF timestamp.
Restart times were 5.80 s for both variants on seven figures and 8.61 versus
8.41 s on 16. A separate trial of the private library installation measured
6.89 versus 5.41 s (three-pair medians, job `133865700`).

Job `133867737` ran the final `c49608d7` publication checks on the seven-figure
sample. Replacing one PDF with damaged bytes triggered a redraw of that family.
All seven PDFs matched the original comparison, the other six retained their
timestamps and the five scientific TSVs matched. Measurements cover these
samples; the full project has yet to be timed.

## Reusing the fitted legend during layout

On 2026-12-02, profiling the same seven- and 16-figure samples at 20 ms
intervals attributed 8.88 of 24.40 s and 19.38 of 48.78 s of sampled R time
to `treevis_layout_mm`, respectively. Legend fitting accounted for 2.58 s
and 5.30 s within those totals. The layout now tries the first six entries
(one legend column) and reuses the winning panel build and graphical table
when placing the figure. Domain and FIMO legends retain the same ranked keys
and width limits.

SHIROKANE jobs `133937302` and `133937303` compared `1e220c46` with the
new layout using the same read-only project inputs, project SIF, four CPUs,
four workers and fixed R seed. Each revision used one warmup followed by
three fresh runs in alternating order.

| Median per job | 7 figures before | 7 figures after | 16 figures before | 16 figures after |
| --- | ---: | ---: | ---: | ---: |
| Fresh HGT stage | 40.62 s | 40.82 s | 59.02 s | 54.03 s |
| Time after all five HGT tables appeared | 32.01 s | 32.21 s | 48.62 s | 45.02 s |
| Peak child-process RSS | 354.1 MiB | 364.8 MiB | 361.8 MiB | 357.7 MiB |

The seven-figure times were effectively unchanged. The 16-figure stage
took 52.82–74.04 s before and 53.42–54.45 s after. Two pairs finished
sooner with the new layout. The third pair took 44.02 s after the tables
appeared with both versions. All five scientific tables, annotated branch
tables, and date-normalized PDFs matched across revisions and repetitions.

A single-process arm64 Docker check timed only `treevis_layout_mm` using the
FIMO panel from `workflow/tests/test_treevis_layout.R`. With 1, 6 and 30
input keys, five-pair medians were 0.219→0.125 s, 0.290→0.107 s and
0.506→0.516 s respectively. Each pair returned identical visible keys,
panel widths, figure widths and heights.

Jobs `133938490` and `133938491` also compared a completed restart and
a restart after deliberately damaging one PDF. Each case ran once for
warmup, followed by three pairs in alternating revision order.

| Median per restart | 7 figures before | 7 figures after | 16 figures before | 16 figures after |
| --- | ---: | ---: | ---: | ---: |
| All PDFs complete | 6.20 s | 6.40 s | 6.80 s | 6.80 s |
| One damaged PDF | 22.81 s | 23.41 s | 22.01 s | 21.81 s |

Every complete restart preserved all PDF modification times. Each repair
replaced only the damaged PDF. All three rounds recovered the original PDF
content and preserved the scientific and annotated TSVs.
