# Input-aware resources

GeneGalleon describes the scientific input and divides the allocated CPU/memory
budget among its tools. kfauto selects a scheduler request before a new JobSpec
is sealed. This feature never enlarges a running allocation.

## Profile the intended work

Run the standard-library profiler once before planning, with the exact inputs
and scientific settings of the next execution. Do not glob all historical
workspace artifacts. For an array, describe one representative member and pass
the array size with `--task-count` (an integer from 1 to 75,000, default 1).
Heterogeneous members require separate profiles.

```bash
python workflow/support/resource_profile.py \
  --workflow gg_genome_evolution \
  --fasta workspace/input/species_protein/species_a.fa \
  --fasta workspace/input/species_protein/species_b.fa \
  --settings analysis-settings.json \
  > workspace/input/resource-profile.json
```

Supply at least one file with `--fasta` or `--fastq`. Repeat either option for
additional files. Each file must be distinct and contain at least one record.
Both formats support gzip (`.gz`), and FASTQ requires four-line records.

`--species` accepts a nonnegative integer, including zero. If omitted,
`gg_gene_evolution` uses the largest sequence count in any one FASTA or FASTQ
file. Every other workflow counts only FASTA files, so FASTQ-only input
defaults to zero species.

The profiler validates `--task-count`, explicit `--species` values, and
`--settings` JSON before scanning sequence contents. All numbers in the
settings must be finite. For invalid arguments or settings, missing or
unreadable files, malformed records, or corrupt or truncated gzip streams,
the CLI reports the error on stderr and exits with status 2. It writes
nothing to stdout and prints no traceback.

Record the unfinished execution scope with repeated `--stage` arguments.
Use the exact names printed by `gg_step_start`.
Without a nonempty explicit scope, timing is inspection-only. Automatic learning
requires the started stages to match that scope exactly and none of those stages
to be skipped. No-work and partial retries cannot replace comparable history.
The profiler records counts, total residues,
largest sequence, input content hashes, and settings identity. It does not
decide which scientific stages may be skipped. Refresh the profile when inputs,
settings, or remaining work change. kfauto checks file size/mtime without
rescanning sequence contents on each observation; this is an acceleration hint,
not a replacement for GeneGalleon's artifact provenance validation.

## Genome-evolution parallelism

The allocation is still `GG_TASK_CPUS` and `GG_MEM_TOOL_GB`; no process is granted
additional scheduler cores by changing an environment variable.

* `orthofinder_algorithm_threads=auto`: max(1, allocated cores / 8), additionally
  capped by tool memory divided by `orthofinder_memory_gb_per_thread` (default 4).
  Search parallelism continues to use the full allocated CPU budget.
* `genome_parallel_jobs=auto`: per-gene concurrency is bounded by both allocated
  cores and tool memory divided by `genome_parallel_memory_gb_per_job` (default 2).
  The per-worker IQ-TREE memory budget uses this concurrency.
* Explicit values remain available and cannot exceed the allocation or the
  corresponding estimated memory cap. BUSCO retains its existing independent
  concurrency/memory controls.

These memory estimates are initial policy values, not guaranteed peak usage.
Use larger per-worker estimates for large alignments. The normal registered
environment overrides expose the new settings under `GG_GENOME_EVOLUTION_`.

### Single-copy alignments and trees

Concatenation shares the CPU budget between SeqKit concat and sort. The
former gets the extra thread for odd allocations. On a single slot both
commands use one thread and share that slot. Sort and translation write
compressed output directly. Individual-tree workers process larger compressed
inputs first when multiple slots are available. Size is a scheduling hint.
Each IQ-TREE invocation still gets one thread and the original memory limit.

Interrupted individual-tree stages keep private records under
`output/species_tree/.gg-individual-{pep,dna}-v1/records/`. Allow one file
per completed tree, plus up to 256 shard directories per stage and room for
the assembled output. Each retry checks the input name and content, model,
mode, genetic code, resource arguments, producer scripts, tool binaries,
available runtime identifiers and tree checksum. Debug runs and explicit
rebuild policies bypass reuse. Inputs below the sequence threshold are checked
again. A change to any input during the stage blocks publication.

On a first attempt, the inventory can stage compressed inputs up to 1 MiB
from the same buffer used to hash them. This uses at most 64 MiB and 1,024
files in the private attempt directory, capped at a quarter of the available
space and inodes measured at startup. Workers copy other inputs on demand,
including on retries with a records directory. They check the SHA-256 of every
snapshot before use. The final inventory always reads the original inputs again.

The stage verifies the complete set before replacing the output directory.
It removes the private records after recording provenance. The public tree
names, ZIP layout and downstream ordering are unchanged. Keep the workspace
on persistent storage even when using [node-local scratch](temporary-storage.md).

## Execution evidence

The standard `exec` container bridge records each core attempt under
`workspace/output/resource_metrics/attempt-<id>.json`. It runs the real command
with inherited stdin/stdout/stderr and preserves failure and signal status.
Non-core helpers and legacy shell-only site adapters keep their existing path.
`GG_RESOURCE_METRICS=0` disables the wrapper for a controlled comparison.

The `attempt_id` identifies the corresponding `events-<id>.jsonl` file.
The fields `job_id`, `array_job_id` and `array_task_id` contain scheduler
identifiers when available. Records include wall time, child CPU time,
allocated CPU/total memory, exit code, and the OS-reported maximum
**per-process** RSS. This RSS excludes simultaneous usage across workers
and must not be used to reduce an array's total memory budget.

On Bash 5 the owning shell writes a temporary trace using shell builtins.
The monitor produces the event JSONL after the core exits. A truncated or
ill-ordered trace disqualifies the attempt from resource learning. Gene
summary and progress summary measure explicit start and end times for tasks
such as table creation and archive queue processing. Other steps and interrupted
tasks are timed until the next start or core exit, including intervening checks
and cleanup. The JSONL retains the original start and skip events.
Reaped child CPU deltas can include background work. Stage peak RSS is unavailable.

`execution_accepted` records whether the core returned zero or reached the
normal `gg_gene_evolution` completion marker and returned 8. An earlier tool
failure returning 8 does not qualify. The original status remains in `exit_code`
and is passed through to the entrypoint.

For comparable history, supply `GG_RESOURCE_PROFILE` (a container-visible path),
`GG_RESOURCE_RUNTIME_ID` (the exact runtime identity), and
`GG_RESOURCE_SERVER_ID`. kfauto's adaptive scalar adapter supplies these.
Successful classified attempts with verified execution scope atomically publish a latest-per-CPU index
under `resource_metrics/history/`, keyed by workflow/input/runtime/server/stage.
This enables the next resource selection without scanning all historical jobs.
Records include `expected_stages`, `skipped_stages`, and `learning_eligible`.
Older records without this eligibility evidence are excluded from learning.
Without the identity fields, timing remains useful for inspection but is not eligible for
automatic resource learning. Completed output equality and actual 8/16/32-core
scaling still require representative scientific benchmarks; no speedup is
asserted merely from a larger allocation or a synthetic test.

OrthoFinder's separate search/analysis parallelism is described in its
[official documentation](https://github.com/davidemms/OrthoFinder/blob/master/README.md#parallelising-orthofinder-algorithm).
