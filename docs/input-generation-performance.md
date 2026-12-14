# Input-generation performance

Native array preparation freezes the plan, verifies local inputs and shared
resources, and checks the donor's sealed plan/settings. Each worker imports only
its own species after acquiring its target task lock. Existing prepares that
already imported checkpoints remain usable. `input_generation_stage_resume.py
import` without `--task-index` still imports the whole cohort; `check-source`
checks the donor contract without copying species outputs.

To resume downloaded inputs in a new workspace, export native staging evidence:

```bash
python workflow/support/input_generation_array_state.py export-staged-manifest \
  --task-plan /data/source/output/input_generation/tmp/task_plan.json \
  --staged-donor-plan /data/corrected/output/input_generation/tmp/task_plan.json \
  --outfile /data/private/download_plan.tsv
```

The primary plan fixes species and order. Optional prepared donors replace only
matching species' input rows, preserving their curation and staging evidence.
The exporter checks prepared metadata in each donor's own namespace. Planning
reads the sealed metadata instead of rehashing raw inputs; staging still freshly
hashes every raw input and fences those files through receipt publication.
Missing, changed or mismatched evidence stops export/reuse. This does not reuse
incompatible formatter or validation contracts.

Existing BUSCO full/short results keep their verified two-output provenance
contract. New or rebuilt runs also preserve exact single-copy proteins. A
three-output contract with a missing protein archive remains invalid; legacy
table-only results cannot satisfy a guide-tree request requiring those proteins.

Imports use the workflow's shared-filesystem namespace locks: a shared donor
phase lock excludes prepare/finalize, and a shared donor task lock excludes
writers of that species. Different species can import concurrently. The target
has the same phase/task protection. Native workers pass their existing target
ownership token rather than reacquiring their own exclusive lock. Never mix
these locks with an older flock-only runtime in one workspace.

A current format checkpoint is sufficient without reading unrelated completion
receipt outputs. The worker resolves metadata and imports in one `start-worker` invocation.
Fresh hashes are shared only within separate pre-transfer and post-transfer
batches, including physical hard links; sources are fully rehashed after copying. Copies hash their stream, and destination
files are independently rehashed and compared before publishing the checkpoint.
Validation imports compare every destination file with the source validation
proof, including a hash of the exact newly serialized summary bytes. Aliased output
paths (including symlinks and hard links to donor or raw files) are rejected
before copying; unused directory settings do not block an import.
Summary rewriting parses a freshly hashed in-memory source, so changing and
restoring the source during parsing cannot introduce unverified paths.
Independent source-gene ownership and mapping QC remain required for validation
reuse. Formatting and validation contracts and BUSCO lineage settings are
unchanged.

For bound local staging, the binding step uses the current invocation's full
preflight read with file-identity fences. Gzip validation still runs, and
publication independently rehashes the inputs after intervening work. No
persistent size/mtime checksum cache certifies mutable research inputs.

Contained native arrays bind declared external sources as individual read-only
files. Within an explicitly bound project, native staged-cache generations and
flat raw `input` directories can use one read-only bind per directory. This
keeps large cohorts below Apptainer's engine-configuration and environment limits
without exposing additional paths. The writable target workspace, donor lock
namespaces and conflicting explicit mounts are excluded from grouping.

## Bounded genome reconstruction

FASTA-backed GFF/CDS reconstruction scans the compressed genome in bounded
fragments and copies only the union of declared CDS/exon intervals to private
task scratch. It retains reference names and lengths, not chromosome strings or
a full decompressed genome copy. Gene spans and introns are excluded. The same
reader serves CDS extraction and normalization within one formatter invocation;
reference mapping uses its already checked metadata. Scratch is closed on
success and failure and follows the formatter's scratch directory or `TMPDIR`.

Memory depends on annotation metadata, read buffers and the largest assembled
CDS, rather than chromosome length. Scratch space depends on selected intervals.
Sequence-ID aliases, duplicate/ambiguous names, declared lengths and coordinate
bounds remain checked. Source identity fences and fresh provenance hashes remain
required; there is no persistent index or checksum cache for mutable inputs.
The entire gzip still needs to be scanned, and independent hashing/validation
phases still read their inputs.

Assembly-only GBFF/EMBL inputs are checked for coding features before Biopython
constructs chromosome sequences. An absent nuclear annotation still fails with
the existing missing-CDS error; this optimization does not infer genes.
Genome FASTA formatting uses the same bounded parser while preserving sequence
case conversion, 80-column output, organelle filtering and compression settings.

## Timing records

Native input generation writes advisory JSONL under
`output/input_generation/tmp/performance/<core-pid>/`. Planning, staging,
checkpoint import and genome reconstruction/indexing record wall time, inclusive
SHA-256/copy byte counters, and process/child peak RSS, with timestamp/host/job tags.
RSS is the process-lifetime
high-water mark, not an isolated phase allocation. Each process has its own file;
these records never authorize completion or reuse. A telemetry write failure
warns without changing scientific results. Other support-script invocations can
opt in with `GG_PERFORMANCE_DIR`.
BUSCO/ETE dataset preparation also records wall time, including download/lock
waits; those shell phase records explicitly omit RSS and byte counters.

Version-image timing is recorded under `output/versions/performance/`. Version
inventory caches require a fresh image identity, repository version, inventory
script hash, inspect result, runtime command/bindings and environment digest.
Environment values are never written to cache metadata. Diagnostic job IDs are
excluded; tool-resolution environment changes invalidate the cache. Every call
also writes a dated host/job record under `output/versions/run.*.log`.

The default private inventory cache is `downloads/version_inventory`. Set
`GG_VERSIONS_CACHE_DIR` on the entrypoint host to share a cache; it must be owned
by the executing user with mode 700. Different bindings or relevant environments
collect separately. Only successful inventories are cached, their content hash
is checked on reuse, and collection failures still fail the entrypoint.
Cache initialization serializes concurrent creators and explicitly restricts
new directories when an NFS server overrides the requested creation mode.
Existing caches with unsafe permissions remain an error.
For the repository's reviewed inventory script, managed task scratch bindings
are identified by their storage role rather than the scheduler's temporary
directory name. Custom scripts, software paths or extra scratch overlays keep
their literal context. Host identity, software environment, other bindings and
runtime options still distinguish inventories. Verified cache hits read one
consistent metadata/payload snapshot without taking the publisher's singleton
lock. Misses coalesce in 64 fixed collection-lock stripes, so probing unrelated
contexts can proceed concurrently without creating one lock namespace per task.
Only successful publication and SQLite packing take the publisher guard.
Software paths and other differing contexts remain distinct. Output write failures
remain errors. The synthetic scheduler-context comparison is reproducible with
`workflow/benchmarks/benchmark_version_inventory_cache.py`; its fixed inventory
probe is not an estimate of scientific workflow runtime.
Its `--workers 8 --distinct-contexts --cache-limit 16` mode measures cold,
different-context collection separately from same-context reuse. An explicitly
prepared private cache can use the existing metadata-store cache-limit policy
for large arrays; configure it while writers are stopped. The full invocation
reports under `output/versions` are retained independently of cache eviction.
Docker inventories use the currently resolved immutable image ID and collect
with that ID, so replacing a tag invalidates its cached inventory.

Ordinary SIFs are fully SHA-256 hashed on every invocation with a reusable
buffer of at most 1 MiB. The same helper process computes the version context.
The cache reader checks its private directory before verifying a report.
Only a miss needs the collection lock path. An already-enabled
Linux fs-verity image can use its kernel-enforced content identity in constant
time. GeneGalleon only measures it and never enables fs-verity or changes an
image. The verity identity is explicitly labelled and is distinct from a normal
file SHA-256. See the [Linux fs-verity documentation](https://docs.kernel.org/filesystems/fsverity.html).

Before copying a shared SIF to node-local storage, measure the transfer and
verification time as well as the saving per subsequent full read. For example,
on one SHIROKANE node a 3.83 GB file took 2.75 s to copy and 2.56 s to verify.
Median SHA-256 times were 2.78 s on Lustre and 2.56 s on XFS. At those rates,
recovering the setup cost takes about 24 more reads of the same local copy.
These are file I/O timings, independent of container startup. The default
continues to use the configured image in place.

## Comparisons

Use the same qualified container and filesystem, without concurrent tests or
builds. Both harnesses alternate baseline/current runs, discard one warmup,
report three measured trials by default, and require identical output
fingerprints. These synthetic workloads measure staging and checkpoint transfer,
not whole-project elapsed time or BUSCO runtime.

```bash
GENEGALLEON_DOCKER_EXTRA_BINDS=/path/to/baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_input_staging.py \
  --baseline-support /path/to/baseline/workflow/support --genome-mib 256 \
  --output tmp/staging-comparison.json

GENEGALLEON_DOCKER_EXTRA_BINDS=/path/to/baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_stage_resume.py \
  --baseline-support /path/to/baseline/workflow/support --genome-mib 256 \
  --output tmp/resume-comparison.json
```

The resume harness includes streaming-copy hashes in SHA-256 counters and reports
copy bytes separately. A hashed copy contributes to both metrics; do not sum
them as disjoint I/O. Fingerprints exclude lock-owner diagnostics. Genome indexes
already live in task scratch and are reused within a normalizer. Broader index
sharing should follow measurements of the new indexing phase rather than
changing independent gene-selection parsers.

For an already prepared native donor, compare ordinary bound-local planning and
staging with `--compare-staged-reuse` in the staging harness. This includes native
manifest export in planning and checks equivalent staged inputs/settings; only
the additive staging-proof metadata differs. On 2026-10-08, the same qualified
Docker runtime (Linux arm64, Python 3.12.15), a 256 MiB nominal genome, warm
caches, one warmup and three alternating trials gave these medians:

| Operation | Ordinary bound local | Native staged reuse |
| --- | ---: | ---: |
| Manifest planning/export | 0.1165 s | 0.0019 s |
| Input staging | 0.2358 s | 0.1210 s |
| SHA-256 bytes, planning + staging | 807,926,147 | 269,316,994 |
| Process peak RSS | 69.37 MB | 69.33 MB |

The sum of phase medians fell by 65.1%, with two thirds fewer hashed bytes.
This measures prepared-input reuse on warm local storage, not NAS throughput or
whole-job elapsed time. Fresh content verification still reads all raw inputs.

For genome reconstruction and formatting, the revision comparison harness uses
one 256 MiB chromosome, 2,000 split CDS models on both strands, a reference alias
and mixed-case sequence. It compares output SHA-256 and record counts before
reporting results:

```bash
bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_genome_extraction.py \
  --revision 4b5dee6 --mib 256 --genes 2000 --repeats 3

bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_genome_extraction.py \
  --revision 4b5dee6 --mib 256 --genes 2000 --repeats 3 --mode format
```

Run in a checkout with the baseline Git revision available. On 2026-10-09, a
fresh qualified Docker runtime (Linux arm64, Python 3.12.15), one discarded
warmup and three alternating measured trials gave these medians:

| Operation | v0.8.210 (`4b5dee6`) | Bounded reader |
| --- | ---: | ---: |
| GFF-derived CDS extraction | 4.1268 s | 0.6642 s |
| Extraction process peak RSS | 841.14 MiB | 62.43 MiB |
| Genome FASTA formatting and output hashing | 1.7018 s | 1.4651 s |
| Formatting process peak RSS | 52.11 MiB | 60.75 MiB |

Extraction wall time fell by 83.9% and peak RSS by 92.6%, with identical 2,000
records and output hashes. Genome formatting fell by 13.9%, with identical
decompressed output; larger read buffers added about 8.6 MiB to its already
bounded memory use. These are isolated synthetic measurements, not a
whole-project completion estimate. Full source GFF syntax checks also passed
for the affected GWH and Fragaria annotations; a real 2 MiB Paris genome prefix
with two complete models passed extraction and normalization. A full Paris
genome regeneration was not run as part of this software verification.

On 2026-10-05, comparison with v0.8.132 in the same qualified Docker runtime
(Linux arm64, Python 3.12.14) used a 1,024 MiB nominal synthetic genome, warm
filesystem caches, one warmup and three alternating measured trials:

| Operation | Baseline median | Updated median | SHA-256 bytes, baseline → updated |
| --- | ---: | ---: | ---: |
| Initial local staging | 1.469 s | 1.014 s | 3,222,271,619 → 2,148,181,556 |
| Native checkpoint import | 7.602 s | 5.323 s | 12,876,516,732 → 8,584,346,448 |

Both comparisons produced identical fingerprints. Median peak process RSS
stayed about 66–67 MiB. Hash counters in the import comparison cover the parent
process, including copy-stream hashes; the unchanged metadata subprocess also
reads inputs. These results establish approximately 31%/30% lower times for
these isolated operations, not an HPC or whole-project speedup. Other staging
phases were similar within run-to-run variation. No production speedup is
claimed for inventory caching or fs-verity; the qualified test filesystem did
not provide enabled fs-verity images.

A subsequent audit compared the hardened importer with v0.8.134 using the same
runtime and 1,024 MiB method. Output fingerprints matched, with median times of
5.127 s before and 4.990 s after; this small difference is not a new speedup
claim. Hash reads increased by only the 124-byte summary shard, from
8,584,346,448 to 8,584,346,572 bytes. Copy bytes were unchanged and peak RSS
remained about 67 MiB.

## Scoped worker checks and streaming genomes

`check-prepared --task-index INDEX` verifies the sealed plan/settings, shared
resources, unknown marker entries and that worker's staging receipts. Other
workers' known staging receipts are deferred to the unchanged global
prepare/finalize checks. Default `prepared` and whole-cohort imports still check
all marker files. Worker imports select the corresponding donor index.
Metadata fields use one JSON read per group and NUL-delimited shell assignments,
with no `eval`; null/missing fields and error propagation retain their behavior.
The native worker's 18 individual field reads become four grouped reads.

FASTA genome formatting reads bounded sequence chunks, normalizes bases and
streams the formatted text directly to `pigz` (or Python gzip without `pigz`).
It no longer asks seqkit to read and buffer a complete chromosome before
compression. Header normalization, organelle exclusion, empty and duplicate
records, archive member selection, decoded line wrapping and atomic publishing
are preserved. The GenBank/EMBL parser still reads one record at a time. CDS
compression retains its existing backend.

Genome `pigz` compression defaults to level 4 and accepts an explicit
`GG_INPUT_GZIP_LEVEL`. In a comparison against `21468308` using the same
Linux arm64 Docker image with Python 3.12.15, a 262 MiB single-chromosome
fixture made from repeated *Nepenthes gracilis* reference excerpts had
identical decoded FASTA. With four threads, one warmup and three alternating
trials, median sampled process-tree peak RSS fell from 1,026 to 66 MiB.
Wall time went from 1.53 to 1.42 s and compressed size from 80.9 to 83.4 MiB.
Level 1 took 1.33 s but produced an 89.6 MiB file. On the separate 256 MiB
benchmark fixture made from a repeated 4 KiB sequence, single-threaded wall
time rose from 1.71 to 5.96 s and compressed size from 22.5 to 85.4 MiB, while
peak RSS fell from 1,022 to 66 MiB. Decoded FASTA again matched. These results
describe formatting only; throughput and compression ratio depend on the
sequence and thread count.

GFF formatting shares one contig-name and length index between reference
mapping and gene reference repair. It checks the genome's identity again
before writing the GFF. A `write_repaired_gff` comparison against `78b2dfe0`
used 12,000 gene models (including one parent-reference repair), a 262 MiB
genome from the same reference excerpts in a 90 MiB gzip file, and the arm64
Docker runtime with four threads. Across three alternating trials after one
warmup, genome scans fell from two to one and median wall time from 3.18 to
2.10 s. Sampled process-tree peak RSS stayed near 83 MiB. The decoded GFF and
audit content matched, excluding the output file's path and stat metadata.

A historical 2026-10-05 comparison against v0.8.139 (`1140bbd`) used a Linux
arm64 Docker image with Python 3.12.14, warm filesystem caches, one warmup and
three alternating fresh processes. No other tests/builds ran concurrently.
All compared outputs matched; worker fingerprints cover genome/CDS/GFF,
fx2tab/BUSCO outputs and complete worker QC results. The implementation identity
field deliberately changes with code and is excluded from scientific QC parity.

| Operation | Before median | After median | Scope |
| --- | ---: | ---: | --- |
| Checkpoint import, 256 MiB nominal genome | 1.632 s | 0.838 s | Full checkpoint/output fingerprint |
| Genome formatting, 64 MiB single chromosome | 1.343 s | 0.440 s | Real seqkit, one thread; decoded FASTA identical |
| Native BUSCO-lineage-change worker, 64 MiB genome | 2.224 s | 1.668 s | Real core/validators; fake BUSCO/seqkit/Rscript |
| Worker preparation check, 560 staged species | 0.0235 s | 0.0126 s | Two staging receipts per species |
| Worker preparation check, 639 staged species | 0.0273 s | 0.0198 s | Two staging receipts per species |

The genome benchmark's median sampled **whole process-tree** peak RSS fell from
484,184 to 354,700 KiB (about 473 to 346 MiB, 27%). Sampling at 10 ms can miss
short peaks; this does not establish a safe scheduler memory request. The
parent-only drop is not reported as a whole-worker saving.

Import parent SHA counters fell from 2,146,091,980 to 1,609,570,254 bytes, with
268,260,730 copy bytes unchanged. Baseline counters omit its metadata child;
the updated in-process metadata read is included. Neither parser reads nor
whole-worker subprocess I/O are represented by these counters.

In the staging fixture, per-worker full-file hashes fell from 1,122 to 4 for
560 species and from 1,280 to 4 for 639 species. Across all workers this is
628,320 to 2,240 and 817,920 to 2,556 reads respectively, plus any shared-resource
checks in real projects. Plan/settings still require full fresh reads. Timing
on production NAS, SIF and real BUSCO remains unmeasured; array concurrency,
lineages, scientific thresholds and scheduler resources were not changed.

Reproduce the genome/scoped-check/final-QC/native-worker comparisons with a
read-only baseline repository visible through the runtime wrapper:

```bash
GENEGALLEON_DOCKER_EXTRA_BINDS=/path/to/baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_native_efficiency.py \
  --baseline-repo /path/to/baseline --mode genome --genome-mib 64 \
  --output tmp/genome-efficiency.json
```

Other modes are `prepared --species 560` (or 639), `final --genome-mib 64`, and
`worker --genome-mib 64`. Each output path must be new. Use the existing resume
harness above with `--genome-mib 256` for the checkpoint comparison. Fixtures
are temporary; benchmark JSON is advisory and never authorizes reuse.

The optional GeMoMa refinement also loads a donor's protein FASTA once, lazily
when there is a model to align, rather than once per model. A six-model,
two-query comparison with v0.8.140 read the FASTA six times before and once
after, with identical full model/coverage/identity results. That bounded check
uses real FASTA parsing and Bio alignment with fake Java/model validation;
no full GeMoMa runtime or memory improvement is claimed.

### Unused rescue previews

When verified whole-genome prediction coverage includes every current query,
including empty results, rescue can omit the intermediate unresolved-model
preview if GeMoMa is disabled. The preview after a new whole-genome search is
also needed only by GeMoMa. Raw genomic validation, terminal completion,
cache/source checks and final placement and coding-path decisions still run.
Partial or local-only caches retain the initial preview.

A focused 2026-10-09 comparison used the qualified v0.8.210 SIF on Linux x86-64,
one CPU and one thread per library. Synthetic discovery/cache adapters supplied
two donor species per locus; real genomic QC, model consolidation and compact
publication ran. Each method had a discarded warmup, followed by alternating
fresh processes. Every output file, receipt and biological audit matched.

| Synthetic loci | Measured trials per method | Baseline median | Updated median |
| --- | ---: | ---: | ---: |
| 1,200 | 3 | 1.6718 s | 1.5743 s |
| 3,000 | 6 | 4.3980 s | 4.1870 s |

These observations do not establish a repeatable speedup: elapsed-time ranges
overlapped and both methods drifted. Process peak RSS, which includes imports
and fixture preparation, also overlapped. Timing covers the rescue call only;
it does not measure production cache eligibility or whole-pipeline scaling.

## Refinement catalog storage and lookups

Refinement catalogs and locus payloads use SQLite rowid tables. Their compact
unique primary-key indexes allow foreign-key probes to avoid repeatedly reading
large JSON payloads; both foreign-key constraints remain enabled. Candidate-owner
lookups keep their compact `WITHOUT ROWID` table. Logical catalog, locus and
candidate-owner rows retain the existing private schema and content.

Correspondence inference and prediction nomination reuse one verified read-only
SQLite connection per stage instead of reopening the same database for every
locus. Connections close before predictor subprocesses start. Source/content
verification, candidate ordering and scientific gates are unchanged.

Prediction classification indexes ambiguous target loci and trusted donor
species in one pass through the correspondence graph. It preserves the original
direction-independent predicates, including ambiguity when a locus has both
ambiguous and trusted edges. It avoids a cohort-wide graph scan for every model.

Three bounded real-data benchmarks on QNAP NFS used the same fresh amd64 SIF child
per run, three alternating before/after repetitions and identical logical output
hashes:

| Measured region | Before median | After median | Wall reduction |
| --- | ---: | ---: | ---: |
| Store 256 loci / 302 candidates with full FASTA-association metadata | 0.6765 s | 0.3107 s | 54.1% |
| Load and serialize 1,024 loci from one immutable catalog | 0.6386 s | 0.1168 s | 81.7% |
| Classify 32 annotated coding paths against 3,869,602 edges | 19.4136 s | 3.0720 s | 84.2% |

For the store benchmark, logical reads fell from 1,563,434,699 to 9,567,947 bytes
(99.4%); median child peak RSS was 90.3 versus 90.6 MiB. The lookup benchmark's
median child peak RSS was 38.4 versus 41.5 MiB. These are region timings and
parent Python RSS, not whole-refinement speedups or scheduler memory estimates.
The store fixture retained the full 21,716-locus source-association metadata but
inserted only 256 actual loci. Full-pipeline wall time also includes hashing,
catalog reconstruction, alignment, prediction and export.
The classification fixture constructs model records from 32 actual original
coding annotations and uses the complete 21,716-locus target catalog, annotation
ownership spans and frozen correspondence graph. Its returned candidate,
quality, support and problem records agree exactly. Median child lifetime RSS
was 5,099.5 versus 5,099.4 MiB, including graph/catalog loading before the timed
region; this is not a predictor benchmark or a whole-worker memory saving.
