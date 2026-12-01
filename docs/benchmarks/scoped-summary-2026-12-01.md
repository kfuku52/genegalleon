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
