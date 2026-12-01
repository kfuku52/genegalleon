# Scoped database and HGT verification on SHIROKANE

On 2026-12-01, the scoped statistics database and HGT scorer were compared
against `af85145b` using `9f5d0e96`, the same project SIF, four CPUs and the
same eight selected orthogroups. Two families represented the historical mixed
plot-producer versions. Six were chosen at evenly spaced positions in the
21,586-family selection. The archived production workspace was mounted
read-only. Database generation, HGT scoring and all publications ran in private
scratch. Each variant started in a new process with a fresh database.

## Database and first HGT table

| Median of two measured runs | Original | Scoped |
| --- | ---: | ---: |
| Start to first HGT table | 101.65 s | 106.45 s |
| Audited DB publication | 35.61 s | 38.90 s |
| Scorer start to first HGT table | 66.03 s | 67.56 s |
| Bytes read by the audit digest reader | 2,732.31 MB | 37.28 MB |
| Peak process RSS | 1,144.2 MiB | 735.0 MiB |

The measured pairs took 98.25 and 105.04 seconds to the first HGT table for the
original, and 107.06 and 105.84 seconds for the scoped build. The digest reader
read 98.64% fewer bytes, and peak process RSS fell 35.76%. Time to first table
increased 4.72% on this sample. In the scoped runs, final source revalidation
took 17.8–18.5 seconds, while the SQLite import itself took about 0.3 seconds.

The measurements use one SHIROKANE compute node. After a warmup pair, the two
measured pairs ran in opposite orders. Times include the native audit and
database builder followed by the candidate scorer with the project species
tree and scaffold-taxonomy input. The first table is the first nonempty scorer
TSV observed by a 20 ms polling loop. The database comparison includes every
table schema and every sorted row. The resulting logical SHA-256 was
`aa52c833561c4da4ca26a0bdfc34e4c3bb44fdb5bb5706b7e65fac2ae6dac065`
for both variants, covering 8 tree rows, 714 branch rows and the empty
PGLS table. All three scoring TSVs were byte-identical.

`digest_bytes_read` counts the audit digest reader. It excludes SQLite and
scorer I/O. Peak RSS is the largest parent or child process reading on Linux.
These timings describe the sampled families and this storage system.

## Rendering and restart

An independent run used a native ZIP store and database projection for the same
eight families. Both variants used the same SIF, species tree and four CPUs.
This fixture used local plot inputs and disabled external taxonomy and
contamination lookups. Seven families had candidate figures. Times are single
observations on one node.

| HGT work | Original | Scoped |
| --- | ---: | ---: |
| Start to five tables on a fresh run | 36.47 s | 36.65 s |
| Remaining work after the five tables, including figures | 36.02 s | 37.61 s |
| Whole fresh HGT run | 72.48 s | 74.27 s |
| Reopen completed figures | 16.41 s | 21.83 s |

All five TSVs were byte-identical between variants and on restart. All seven
existing family PDFs retained their original modification times on restart.
Docker integration also replaced one PDF and checked that only that family was
redrawn and all five scientific tables retained their bytes and timestamps.
Rendering was slower on this fixture. The scoped verification allows a database
build to finish when PDFs are missing or their producers cannot be verified.

The complete production selection was outside the benchmark. The primary
comparison used Grid Engine job `133855957`. The paired render runs used job
`133855462`. See [the scoped summary configuration](../gene-family-outputs-and-progress-monitoring.md#database-audit-scope-and-scale)
and [the checkpoint API](../workflow-inspection-api.md#scoped-summary-status).

## Follow-up on database publication, scoring and plot restart

With the same eight orthogroups, time from audit start to the first nonempty
HGT candidate TSV fell from 107.57 to 33.03 seconds. The baseline was
`6ab651b2` and the final combined run used `4147049a`. Both used the project
SIF, four CPUs, read-only production inputs and fresh outputs in private
scratch. The scorer read all 71 project scaffold taxonomy tables. After one
warmup per variant, the two measured pairs ran in opposite orders. The
original times were 107.39 and 107.76 seconds, and the new times were 31.59
and 34.48 seconds.

| Measured operation | Before | After | Reduction |
| --- | ---: | ---: | ---: |
| Audit start to first candidate TSV | 107.57 s | 33.03 s | 69.3% |
| Audited DB publication | 39.18 s | 7.86 s | 79.9% |
| Final source check within DB publication | 18.52 s | 2.61 s | 85.9% |
| DB publication to first candidate TSV | 67.74 s | 24.21 s | 64.3% |
| Restart with seven current family plots | 15.41 s | 5.80 s | 62.3% |

The isolated DB and restart measurements used three measured pairs after a
warmup. DB peak process RSS fell from 726.6 to 576.3 MiB. The packed
metadata reader validates each stored key directly and filters names before
constructing filesystem paths. Both DB variants performed 101 final content
reads and 113 logical source checks, with identical audit reports, inventory
digests and complete SQLite schema-and-row fingerprints.

The scorer reads repeated taxonomy strings as categories, validates the
complete table and computes context on scaffolds containing candidates.
Its three TSVs matched byte for byte. In the separate dense Docker control,
2,050 candidate gene rows and 33 branches took 0.661 versus 0.609 seconds
to attach context. The complete output, column types and index matched across
all three measured pairs. The control uses
`workflow/benchmarks/benchmark_scaffold_context.py --baseline-support <baseline-support> --output <result.json>`.

The first family requiring a redraw now initializes the plotting tools and
candidate index for the run. Across restart pairs all seven PDF timestamps
were preserved. On the separate fresh-render fixture the five scientific TSVs,
seven annotation TSVs and seven PDFs matched across revisions with a fixed R
seed and PDF creation/modification dates normalized. Fresh-run times overlapped
(64.03 and 44.04 seconds before, 51.83 and 50.43 seconds after). Rendering
preparation now occurs after table publication. The remaining interval after
the five tables increased from 30.71 to 37.41 seconds on this fixture.

Grid Engine jobs were `133862720` for the combined run, `133861185` for the
isolated DB, `133860748` for restarts and `133862444` for fresh figures.
The complete 21,586-family selection has yet to be timed with these changes.

## Presence matrices and terminal statistics

SHIROKANE job `133876824` compared `92615498` with `7848ab90` using the
project SIF and 128 evenly spaced orthogroups from the same selection. Each
revision used the 71-species project tree and the same 256 branch and tree
statistics tables (28,555,272 bytes). The job copied the tables into node
scratch and tested both ordinary files and native ZIP storage. Each median
covers five alternating pairs of fresh Python processes after one warmup pair.

| Timed operation | Ordinary files, before → after | ZIP, before → after |
| --- | ---: | ---: |
| Build and write the presence and copy-number tables | 0.335 → 0.278 s (−17.1%) | 0.511 → 0.463 s (−9.4%) |
| Verify the 256 statistics tables for database publication | 0.278 → 0.178 s (−35.7%) | 0.431 → 0.325 s (−24.6%) |

The matrix reader now determines completion from the same lookup used to
collect counts. All seven output TSVs matched byte for byte. The terminal
reader checks row width and branch identity directly in the parsed fields.
Every verification record, including content hashes and byte counts, matched
within each storage layout. Median worker peak RSS was 112.6 MiB for both
revisions and layouts. The timings exclude fixture preparation and cover only
these two operations.
