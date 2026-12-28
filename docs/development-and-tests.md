# Development and Tests

## Choose checks for a change

All commands below start at the repository root. `dev` is the existing entrypoint;
no separate CONTRIBUTING guide or standalone type-check command is configured.
Read the affected test before executing it: lane names describe selection, not a
guarantee of duration or lack of network activity.

Use `bash ./dev build --help` or `bash ./dev check --help` to see usage locally
without starting a build or selecting a runtime. Both accept `-h` as well.
The help flag must be the only argument after the command. Plain `bash ./dev build`
starts the full build. Any other arguments, including `--dry-run`, make `build`
print a usage error and exit with status 2 before starting work.

Run `lint`, `version` and `config-check` without arguments. `config-schema`
accepts one optional format, `json` (default) or `markdown`. All four accept
`-h` or `--help` alone. For example, `bash ./dev lint --help` and
`bash ./dev config-schema -h` print usage to stdout and exit 0 without
running tools or reading project inputs. Invalid or extra arguments, as in
`bash ./dev config-schema json extra`, print usage to stderr and exit 2.

| Changed surface | Minimum relevant verification |
| --- | --- |
| Documentation or agent instructions only | Check referenced paths and CLI help, run newly documented bounded commands, and `git diff --check`. No full scientific run is needed. |
| `dev`, test routing, validation wrappers | `bash ./dev lint`, then `bash ./dev check fast workflow/tests/test_validation_runner.py workflow/tests/test_development_tooling.py -x` |
| Entrypoints, config forwarding, shell helpers | `bash ./dev lint`, `bash ./dev config-check`, `bash ./dev check static`, plus focused behavior tests for the changed stage/helper |
| Python support helper or output format | `bash ./dev lint` and the matching pytest file plus affected reader/writer tests, through the runtime wrapper below |
| R helpers or treevis | Container R parse check and affected R tests; treevis also needs `check_treevis_package.sh` (commands below) |
| Container inputs or tool-dependent behavior | Read [runtime policy](agent-runtime-validation.md), use a matching runtime, and select the required manifest checks; `runtime`/`full` are substantial runs, not preflight |

Changes to refinement input verification should also preserve the
[command-local input proof contract](refinement-input-proof.md), including fresh
CLI boundaries, exact species scopes and publication races.

For a focused Python test without lane filtering, use:

```bash
bash workflow/tests/run_in_runtime.sh python -m pytest -q workflow/tests/test_validation_runner.py -x
```

Explicit paths and node IDs still respect lane membership. For example,
`dev check fast` deselects tests from a runtime file even when you name it
explicitly. To preview any suite without starting a container or running
commands, call `run_checks.py` directly with `--list`. It prints the command
list as JSON, including any R checks.

```bash
python3 workflow/tests/run_checks.py fast --list workflow/tests/test_validation_runner.py -x
python3 workflow/tests/run_checks.py runtime --list --collect-only
```

**`--collect-only` applies only to pytest.** Both `runtime` and `full` append
all declared R checks even with `--collect-only` or an explicit Python path.
Without `--list`, those checks run if pytest succeeds.

To see selected Python tests, use `--collect-only` with a Python-only lane
such as `fast`, `runtime-python` (main runtime tests), or `runtime-extra`
(manifest extras). This starts the runtime and imports test modules without
running the test functions.

```bash
bash ./dev check fast workflow/tests/test_validation_runner.py --collect-only
```

After lane and path selection, `--gg-shard INDEX/COUNT` assigns each node ID
to one shard by stable hash
(`1 <= INDEX <= COUNT`). An empty shard or a selection with no matching tests
makes pytest exit nonzero.

Verify that the intended tests ran and passed. Suite membership comes from
`conftest.py` and `validation_manifest.json`, not from this table.

Use `bash ./dev check smoke` for the existing small main-path preflight. Freshness
checks can query upstream Git repositories even for a small lane. `runtime` and
`full` enable real integrations and predictor downloads; builds, real datasets,
and `gg_all_entrypoints_debug.sh` are not substitutes for a small smoke test.
Inspect resource/network needs before running them. Pytest fixtures use temporary
outputs, but full predictor checks have persistent caches as described below.

## Container-first validation policy

For workflow validation, integration tests, R helper checks, and
toolchain-dependent behavior, use a GeneGalleon container instead of
host-local Python, R, or command-line tools.

```bash
bash ./dev check fast
bash ./dev check runtime
bash ./dev check r
bash ./dev check full
```

`workflow/tests/run_in_runtime.sh`, used by `dev`, prefers a usable SIF on
Linux/HPC and otherwise uses `local/genegalleon:dev` through Docker. Force the
selection with `GG_TEST_RUNTIME=sif` or `GG_TEST_RUNTIME=docker`. The command
reports an error rather than treating host-local behavior as runtime evidence.
Before dispatch, it also compares the runtime's
`io.genegalleon.runtime-input` label with the current container inputs and the
repository-owned moving upstream revisions. Upstream resolution is cached for one UTC day, so
normal focused checks do not repeatedly query every repository. A mismatch
fails with the rebuild command instead of silently using an old `nwkit`,
`csubst`, or other source snapshot.
Docker validation resolves the selected image to its immutable ID before
inspection and execution, so another build replacing its tag cannot change
the runtime being checked.

Use `GG_RUNTIME_FRESHNESS=always` to force a new upstream resolution or
`GG_RUNTIME_FRESHNESS=off` for an intentional offline check with a known older
runtime. The latter is an explicit escape hatch and is not compatibility
evidence. By default the check uses the embedded revisions for third-party
programs. Set `GG_RUNTIME_FRESHNESS_SCOPE=all` to compare their branch tips
as well. Scheduled publishing and CI runtime-cache keys always
resolve all sources exactly.

On Linux/HPC hosts with Apptainer or Singularity, the preferred wrapper is:

```bash
GG_TEST_RUNTIME=sif bash workflow/tests/run_in_runtime.sh python -m pytest -q workflow/tests/test_hgt_end_to_end.py
```

```bash
GG_TEST_RUNTIME=sif bash workflow/tests/run_in_runtime.sh Rscript workflow/tests/test_treevis_main.R
```

The tree visualization helpers are an installed internal R package. Validate
its package metadata, namespace, installability, and exported API before the R
behavior test:

```bash
bash workflow/tests/run_in_sif.sh bash workflow/tests/check_treevis_package.sh
```

`workflow/tests/run_in_sif.sh` expects `./genegalleon.sif` at the repository
root. Set `GENEGALLEON_SIF=/path/to/genegalleon.sif` when using a different SIF
path. Both validation wrappers and `dev` discover versioned
Apptainer/Singularity installations under `/opt/pkg` and the legacy NIG
package path, using the same discovery helper as workflow entrypoints.

The direct `run_in_sif.sh` commands in this guide are low-level SIF dispatch examples;
they do not perform the freshness check. For normal development, use
`run_in_runtime.sh` (optionally with `GG_TEST_RUNTIME=sif`) to check freshness first.

To expose an external read-only fixture or data directory at the same absolute
path inside the SIF, provide one absolute path per line:

```bash
GENEGALLEON_SIF_EXTRA_BINDS=$'/data/reference\n/shared/fixtures' \
bash workflow/tests/run_in_sif.sh python -m pytest -q workflow/tests/test_hgt_end_to_end.py
```

Relative paths, paths containing `:`, and nonexistent paths are rejected.

On macOS, build an image from the current checkout and run validation through
the same wrapper:

```bash
bash ./dev build
```

```bash
GG_TEST_RUNTIME=docker bash workflow/tests/run_in_runtime.sh \
  python -m pytest -q workflow/tests/test_hgt_end_to_end.py
```

`dev build` selects `BUILD_TARGET=development`, adding APT compilers and
headers to the distribution runtime. Direct container build wrappers and CI
default to `BUILD_TARGET=runtime`; either target can run these tests. Their
fingerprints include the target so switching profiles cannot silently reuse
the other image. Use separate tags when retaining both locally.
See [container development](container-development.md) for the independent
source stages and build-cache tradeoffs. Workflow-only edits continue to use
the mounted checkout and do not require an image rebuild.

Host-local checks are useful for quick syntax or narrow static feedback, but do
not use them as evidence of container runtime compatibility. Report validation
as SIF or Docker/container validation according to the runtime actually used.

## Optional ANNEVO clade GPU qualification

`workflow/tests/test_annevo_models_gpu.py` is an opt-in runtime test for all six
ANNEVO profiles. Run its six cases sequentially inside a GPU-enabled GeneGalleon
container provided by the site's registered allocation procedure, after verifying
the exact runtime's freshness. Ordinary CPU validation reports six documented
skips; these do not constitute GPU evidence. Do not pass pytest workers to this
qualification. The bounded qualification uses four CPUs, 32 GiB, one allocated
CUDA GPU and FASTA inputs of at most 1.1 MB each.

The executor supplies `GG_ANNEVO_GPU_FIXTURES` naming a sealed JSON document with
`taxonomy_db`, `taxonomy_sha256`, `runtime_locator` and a `fixtures` object keyed
by the six native profile names. Every fixture has `profile`, `species`, positive
`taxid`, `genome` and its input-byte `sha256`. Prepare these inputs from reviewed
public sequence records in a separate qualification directory, retain accession,
range, retrieval evidence and hashes, and bind them read-only. The test constructs
its own TaxID table and outputs in pytest temporary storage; it does not alter
curated inputs or previous jobs.

Inside that reserved container, the focused command is:

```bash
python -m pytest -q workflow/tests/test_annevo_models_gpu.py -x -p no:cacheprovider
```

Only this explicitly provisioned test enables external transport for cold asset
acquisition. It verifies one common environment, only selected model downloads,
actual CUDA prediction for each matched model/lineage, warm `--no-download` reuse,
identical cold/warm native GFFs, and standard formatter/CDS phase/ownership and
longest-CDS validation. It retains native and selection receipts and QC logs.
These small fixtures establish execution and integration, not whole-genome
annotation quality, BUSCO completeness or all-species compatibility. Configuration
and outputs are described in [ANNEVO genome prediction](annevo-genome-annotation.md).

For full wrapper integration, the registered allocated executor can call
`python3 -B workflow/tests/qualify_annevo_entrypoint_gpu.py --manifest <sealed-package>`
on the host. It uses the same six reviewed fixtures and bounded allocation, a
fresh workspace and cache, and runs the real genome annotation entrypoint twice
per species. It checks automatic selection, CUDA prediction, candidate export,
CDS resolution, GFF information, sequence statistics, required version reporting,
warm offline reuse and CDS/GFF/longest-CDS QC. Optional localization, taxonomy
search, BUSCO and multispecies plots are disabled in this small qualification;
the exact overrides, twelve exit records and artifacts remain in its new output
directory. Existing execution records and caches are never reused or overwritten.

For all eight real entrypoints, the registered executor can opt into
`workflow/tests/qualify_all_entrypoints_gpu.py` with a sealed snapshot containing
the checked-in seven-species inputs. In the same bounded GPU allocation it runs
local input formatting/validation, one local RNA-seq assembly with longest-CDS
extraction and quantification, the existing small fractionation fixture,
OrthoFinder and orthogroup selection, YABBY query retrieval/alignment/tree/summary,
gene summaries, progress summaries, and the six-profile annotation qualification.
Each enabled producer must emit its required output and each wrapper must finish
with its version report. Exact overrides and 19 entrypoint exit records stay in
a fresh qualification root. BUSCO, remote annotation databases, localization,
dating and other optional scientific analyses are outside this small execution
check; their absence does not establish scientific completion. The biological
seed files and prior execution records remain unchanged.

## Install test dependencies

Python-side test dependencies are listed in:

- `workflow/tests/requirements.txt`
- `workflow/tests/requirements-smoke.txt` (minimal fail-fast CI lane)
- `workflow/tests/requirements.lock.txt` (validated exact constraints for stable
  third-party dependencies; `csubst` intentionally follows its moving `master`
  branch to match the container runtime)

Typical setup:

```bash
python -m pip install \
  --constraint workflow/tests/requirements.lock.txt \
  --requirement workflow/tests/requirements.txt
```

To keep `.pyc` files out of the repository during direct local Python runs,
set a temporary pycache prefix first:

```bash
export PYTHONPYCACHEPREFIX="${TMPDIR:-/tmp}/genegalleon_pycache"
```

GeneGalleon entrypoints and core bootstraps now do this automatically for wrapper-driven runs.
The validation wrappers instead set `PYTHONDONTWRITEBYTECODE=1`, so their
imports do not write bytecode into the mounted checkout.

CI resolves the moving `cdskit`, `csubst`, `nwkit` and `LOCUSKIT` branches once
for its Python wheel preparation job. Fast and integration lanes install the shared artifact with
`--no-index`; they do not rebuild the same VCS dependency independently. The
wheel cache includes the resolved source, Python/platform identity, requirements,
constraints, and preparation script. Only trusted default-branch runs save this
cache, without fallback cache keys; run artifacts expire after one day. Resolved
commits remain temporary build metadata, never repository defaults.
The fast lane also installs Ubuntu's `seqkit` package for the real per-species
genetic-code translation regression; these tool-dependent assertions remain enabled.

Commit CI runs `fast`, `integration-download`, `integration-workflow` and SIF
`runtime-python` as separate jobs, each with four pytest-xdist workers
(`-n 4 --dist load`) and one complete shard (`1/1`). This avoids repeated
collection, dependency installation and SIF setup across smaller shards.
SIF `runtime-extra`, R and real 3Di checks run independently.

Default-branch and manual runs finish their active validation so a long runtime
build can populate the exact cache. GitHub keeps one pending run per ref and
replaces intermediate waiting first attempts with the latest. An explicit rerun
of a trusted workflow uses a run-specific concurrency group: later pushes do not
discard its exact-commit validation or displace another pending main-branch run.
PR retries retain branch coalescing. This does not automatically rerun cancelled
work or skip any checks. Superseded PR validation
still cancels. This avoids repeatedly discarding cold builds before they finish.
Main-branch runtime selection compares against the last ancestor whose complete
SIF check succeeded, so coalescing cannot hide an intermediate code change behind
a documentation-only push. If that proof is unavailable, all runtime checks run.

CI prepares the exact SIF once, then shares its runtime-input hash and either the
validated cache or a one-day artifact. Every consumer verifies that identity.
The aggregate SIF check fails if any partition fails or is incomplete, and only
a complete trusted run can save a newly validated SIF. Container and release
publication retain the complete validation command. Parallel CI targets short
elapsed time with a prepared runtime; new builds and model downloads can take longer.

For a one-off timing measurement or reproduction, manual `tests.yml` runs accept
`cached_runtime_input`: the runtime-input hash of an already validated SIF cache.
For example, with that hash in `RUNTIME_INPUT_HASH`, run
`gh workflow run tests.yml --ref main -f cached_runtime_input="${RUNTIME_INPUT_HASH}"`.
Every test still runs and verifies the selected SIF identity; an unavailable cache
fails the run. Leaving the input empty, including all push and PR runs, resolves
the current upstream branches as usual. Snapshot selections remain per-run metadata.

## Run all Python and R checks

```bash
bash ./dev check full
```

`workflow/tests/validation_manifest.json` declares the required runtime Python
files, extra runtime scenarios, integration environment, and all required R
commands. `run_checks.py` executes this same list for `dev`, Docker image
publication, release SIFs, and the CI SIF job. `dev check full` runs all Python
tests and every declared R check; `dev check r` runs the complete R list.
`dev check runtime` also enables the real LOCUSKIT JCVI/LAST integrations.
Required Python checks fail the validation if they are skipped unexpectedly.
Strict validation enables `GG_TEST_CSUBST_3DI=1`, so `dev check full` actually
runs the two real-predictor checks instead of failing on their opt-in skips.
The initial run downloads model resources; subsequent checks reuse
`workspace/downloads/validation/{csubst,huggingface}`. Set `CSUBST_CACHE_DIR`
and `HF_HOME` inside the runtime command to override these writable defaults.
The separate CI SIF predictor check retains its existing explicit cache paths.
Only skips explicitly declared by the manifest are permitted; other required
runtime skips fail validation. The image includes system `unzip` for archive
interoperability checks.

To inspect the commands without starting a container:

```bash
python3 workflow/tests/run_checks.py runtime --list
```

`runtime-python` and `runtime-extra` expose the Python portions for CI partitioning;
they retain strict integration/skip checks but do not append R commands. Use
`runtime`, `full`, or the complete CI result as evidence for all required checks.

Locally, `bash ./dev check` defaults to two workers for `fast`, both integration
lanes, `runtime-python` and `full`. `runtime` defaults to serial execution.
Set `GG_PYTEST_WORKERS` to a positive integer or `auto` to choose the worker
count for these suites. Standalone `runtime-extra` and R checks run serially.

In `run_checks.py`, an explicit `--workers` overrides `GG_PYTEST_WORKERS`.
The runner exits with status 2 for an invalid count, even with `--list`.
If a command cannot start, the runner reports the executable and OS error
and exits with status 1. If a command starts and exits nonzero, the runner
stops and returns that command's status.

Without extra pytest arguments, `runtime` runs the main Python files and the
manifest extras in separate passes. Parallel runs use `--dist load` and cap
the extras at two workers because each HGT case can use two CPUs.

Any forwarded pytest argument, including a path, node ID, `-k`, `-x` or
`--durations`, switches `runtime` to one `runtime-filtered` Python pass over
both sets. Parallel runs use `--dist loadfile` to keep the HGT cases on one
worker. The daily publisher uses this combined pass with four workers in
both Docker (`-x` and `--durations`) and SIF (`--durations`). The declared R
checks follow in either mode.

For just the full Python suite, with the same mandatory integration policy:

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q --gg-strict-runtime workflow/tests
```

This covers a mix of:

- support-script behavior,
- output summarizers,
- manifest generation,
- trait-generation helpers,
- container build entrypoint behavior,
- path/bootstrap helpers,
- shell static-safety invariants.

Tests set `GG_INPUT_GENERATION_OUTPUT_ROOT` to a per-test temporary directory,
so CLI defaults cannot leave generated summaries or downloads in the repository
working tree.

## Run focused test subsets

For heartbeat lifecycle, dropped-stop-signal regressions and publication
rollback, see [shared-lock heartbeat shutdown](shared-lock-heartbeats.md).

Useful targeted commands:

```bash
bash ./dev check fast workflow/tests/test_shared_namespace_lock.py -k release -x
```

Use `runtime-python` for a file in the main runtime Python lane. For example:

```bash
bash ./dev check runtime-python workflow/tests/test_iqtree_ml_outputs.py::test_summary_contract_invalidates_older_statistics
```

Use `runtime-extra` to focus on the extra cases in `validation_manifest.json`.
With no pytest arguments or only `--durations` and `--durations-min` timing
options, pytest receives every declared target explicitly. A missing file or
renamed node therefore fails validation, including in SIF CI. With other pytest
arguments, paths, node IDs and filters such as `--ignore` and `-k` narrow the
selection to matching manifest extras.

```bash
bash ./dev check runtime-extra --collect-only workflow/tests/test_format_species_inputs_provider_pages.py
```

Arguments after the suite are forwarded to pytest, including explicit paths,
`-k`, `-x`, and `--lf`; no extra test-directory argument expands an explicitly
selected file back to the full suite. Even with `--collect-only`, `runtime` and
`full` still run their declared R checks after successful Python collection.
Use a Python-only lane for collection or `run_checks.py SUITE --list` to inspect commands.

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q workflow/tests/test_shell_static_safety.py
```

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q workflow/tests/test_container_build_entrypoint.py
```

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q workflow/tests/test_format_species_inputs.py workflow/tests/test_build_download_manifest.py
```

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q workflow/tests/test_generate_species_trait.py workflow/tests/test_trait_input_templates.py
```

The Python suite is also divided into non-overlapping CI lanes. The same
selection works locally and in a GeneGalleon container:

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q --gg-suite fast workflow/tests
```

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q --gg-suite integration-download workflow/tests
bash workflow/tests/run_in_sif.sh python -m pytest -q --gg-suite integration-workflow workflow/tests
```

```bash
bash workflow/tests/run_in_sif.sh python -m pytest -q --gg-suite static workflow/tests
bash workflow/tests/run_in_sif.sh python -m pytest -q --gg-suite runtime workflow/tests
```

Use `--gg-suite smoke` for the minimal CI preflight. Suite membership is
defined in `workflow/tests/conftest.py`, with runtime files coming from the
shared validation manifest; pytest markers expose the same lane
metadata during full-suite collection. Strict marker and configuration checks
are enabled, so new marker names must be registered in `pyproject.toml`.
Adding `@pytest.mark.runtime` to a function does not change its file's lane.
Keep tests that execute container tools in a separate file registered under
`runtime_python_files`, leaving dependency-light unit tests in the fast lane.
The commit smoke lane and the GHCR publisher both run the tool-free input
generation refinement finisher tests. The publisher runs them before resolving
upstream sources or starting either architecture's build.

For timing feedback, append `--durations=25 --durations-min=0.5` to a focused
`dev check` command. Keep regression fixtures small while preserving the failure
condition: the deep GFF-parent test temporarily lowers Python's recursion limit
and still exceeds it. Suite-discovery tests use a small isolated test tree;
dedicated CLI tests replace matching generic help checks. Loopback HTTP fixtures
use a 0.01-second server shutdown poll interval. Retry, cooldown, response-timeout
and process-liveness assertions retain their real waits.

The runtime lane includes real integration contracts for repository-owned
upstreams. In particular, core-species selection executes the installed
`nwkit sample` command rather than a mock, and the test verifies that the
container records exact revisions for every moving source. The daily container
publisher runs this lane against each newly built architecture, so an
upstream-only change is checked without requiring a GeneGalleon commit.

CI caches a validated SIF by an exact runtime-content hash. The key includes
the platform, Singularity version, daily security epoch, all resolved upstream commits, and every
file copied into the container, but excludes GeneGalleon revision/version
metadata because the checkout is mounted at test time. A cache miss may reuse
the published daily image only when its runtime label matches exactly;
otherwise CI builds the current container before conversion. The cache is
saved only after all SIF validation checks succeed on the default branch.
BuildKit's Actions cache exports use `mode=min` for both commit validation and
container publishing. Observed `mode=max` exports exceeded the shared 10 GB
allowance, alongside missing build blobs and disappearing SIF cache entries;
one observed export alone took about 19.5 minutes. Keeping final-image layers
reduces that competition, at the cost of fewer intermediate-stage cache hits
when a new runtime must be built. Local disk cache policy is unchanged.
The daily publisher primes that same cache from its immutable multi-architecture
image, passing the already resolved runtime identity and security epoch. It
does not resolve moving branches a second time during SIF preparation. Each
commit still validates its mounted workflow source, even on a cache hit.
Version-only and documentation-only changes do not launch the heavy SIF job.
After the SIF's embedded identity is checked against that exact input, the
validation wrapper does not re-query branch tips; a branch moving midway
through the run cannot replace the snapshot being validated. A new security
epoch or different source revision still requires a different cache entry.

## Run R-side parse checks

```bash
bash workflow/tests/run_in_sif.sh Rscript workflow/tests/test_r_scripts_parse.R
```

This is the quickest way to catch syntax regressions in bundled R helpers without running the full scientific analyses.

## Static guardrails in the test suite

The repository includes tests that intentionally enforce shell hygiene, for example:

- `set -euo pipefail` in core and entrypoint scripts,
- safe `rm -rf --` usage,
- quoted path expansions,
- avoiding fragile `for ... in $(...)` shell patterns.

When editing shell code, `workflow/tests/test_shell_static_safety.py` is often the fastest high-signal check to run first.

For `gg_input_generation` format-contract changes, locate pinned expectations with
`rg -n format_contract_version workflow/tests`. Run
`test_gg_input_generation_core_validation.py` and
`test_gg_input_generation_end_to_end.py::test_provenance_rebuild_reuses_verified_download_cache`
through the runtime wrapper before publication. The latter checks that a stale
format contract rebuilds derived outputs while reusing the verified download cache.

The editable entrypoint blocks are also the source for a machine-readable
configuration schema. Validate the forwarding registry or render current
JSON/Markdown reference data with:

```bash
bash ./dev config-check
bash ./dev config-schema json
bash ./dev config-schema markdown
```

Use `bash ./dev bump patch` (or `minor`/`major`) to replace `VERSION` atomically
and preserve its permissions. Add `--dry-run` to print the next version without
writing. Both modes require an existing regular file containing ASCII
`MAJOR.MINOR.PATCH` with no leading zeros (for example, `1.2.3`). Missing or
invalid markers, including symlinks and FIFOs, are left untouched. The command
reports the path and reason on stderr and exits with status 2.

`gg_gene_evolution_core.sh`, `gg_genome_annotation_core.sh` and `gg_transcriptome_generation_core.sh`
support `GG_CORE_SOURCE_ONLY=1` when a
focused shell test needs to load its helper functions without starting a
workflow. Its functions and ordered stages remain in the self-contained core
file; the switch loads native helpers without starting a full analysis.
For per-species protein preparation, `translate_orthogroup_cds_to_protein_fasta`
accepts an optional fourth argument declaring the species. This avoids parsing
every header for its species, while the source/output record-count check still
rejects records outside that prefix.
FASTQ recovery tests load the real transcriptome helper this way and exercise
connection interruption, process restart, changed objects, and invalid HTTP
ranges against a loopback server.

For immediate host-only syntax, Ruff, and configuration checks:

```bash
bash ./dev lint
```

This needs Python 3, Git, and Ruff on the host and does not establish runtime
compatibility. Use the container checks above before publishing changes.
The syntax parser must be Bash 4+ because core scripts execute in the container.
`dev lint` discovers the current Bash or Homebrew's Bash; set
`GG_LINT_BASH=/path/to/bash` to select another executable. macOS `/bin/bash`
3.2 is rejected with an actionable message before parsing any scripts.
`GG_LINT_BASH` can also point to an executable wrapper that delegates Bash
arguments to a container with the checkout mounted at the same working path;
Git, Ruff and the configuration check still run on the host.

For a new host, use an activated Python 3.12 virtual environment
outside the checkout and install Ruff there (`python -m pip install ruff`).
Container test runs already include pytest and scientific dependencies; the full
host test dependency installation above is not required for `dev check`.
Ruff is not part of the scientific container, so moving all of `dev lint` inside
Docker is not a replacement for host setup. If host Bash 4+ is unavailable,
report that limitation and run host Ruff/config checks and container Bash syntax
checks separately; do not report `dev lint` as passed.

CI also runs `actionlint` against parsed GitHub Actions workflows and runs
ShellCheck at warning severity against every tracked shell script. Local
equivalents are:

```bash
actionlint
python3 workflow/tests/check_composite_actions.py
```

```bash
mapfile -d '' -t scripts < <(git ls-files -z '*.sh')
scripts+=(dev)
shellcheck -S warning -x -e SC1091,SC2034,SC2154,SC2317 "${scripts[@]}"
```

## Database memory and timing comparisons

The [2026-10-26 twelve-candidate review](performance-review-2026-10-26.md)
covers RSC status aggregation, BUSCO marker selection, binary foregrounds,
karyotype preparation, scaffold plots and FASTQ resource profiling, including
rejected proposals, complete-output checks and repeated measurements.

The [twelve-candidate speed review](performance-review-2026-10-25.md) records
accepted workflow-helper changes, rejected proposals, complete-output comparisons
and reproducible measurements across annotation, summaries and indexed FASTA I/O.

The [second twelve-candidate review](performance-review-round2-2026-10-25.md)
covers BUSCO aggregation, tree relations, GFF task planning, WGD evidence scans
and indexed CDS reconstruction, with repeated timings and complete-output checks.

For twelve RAM-reduction proposals, accepted FASTA/structural-tip/WGD changes,
rejected chunk readers, and reproducible comparisons, see the
[RAM requirements review](ram-requirements-review-2026-10-25.md).
The [second RAM review](ram-requirements-round2-2026-10-25.md) covers twelve more
proposals and measured BH-FDR, SQL-buffer, trait-index, constraint and promoter
memory reductions, with complete output comparisons and reproduction commands.

The [2026-10-23 workflow helper review](performance-review-2026-10-23.md)
records ten candidate optimizations, accepted and rejected measurements, exact
output comparisons, and reproducible benchmark commands.
The [follow-up review](performance-followup-2026-10-23.md) covers four further
ideas, including three accepted changes and a rejected memory/CPU tradeoff.

`benchmark_orthogroup_database.py` creates deterministic many-family and
single-large-file workloads (131,072 branch rows each), runs each build in a
fresh process, and records wall time, Linux peak RSS, row counts, and a digest
of sorted SQLite contents and schema. Run both revisions in the same container,
without concurrent builds or tests, and compare the logical digests before
interpreting performance differences:

```bash
bash workflow/tests/run_in_runtime.sh python workflow/tests/benchmark_orthogroup_database.py \
  --output /tmp/database-current.json
```

Use `--source /path/to/generate_orthogroup_database.py` to measure a saved
baseline script; ensure that path is mounted in the runtime. These synthetic
workloads exercise bounded input buffering, not the peak memory of the global
BH-FDR calculation or a production workload of arbitrary size.

For verification, store fingerprints, raw/ZIP database input and PDF comparisons,
see [remaining I/O performance](remaining-io-performance.md) and
[batch I/O performance](batch-io-performance.md). Its benchmark also
checks equivalent logical outputs and separates parent/child peak RSS.

For complete audited DB builds, including ZIP outputs, SQLite-packed provenance
and final content revalidation, use `benchmark_audited_database.py` with
`--baseline-support`, `--warmups 1` and `--samples 3`. See
[packed metadata audit comparisons](remaining-io-performance.md#complete-audited-builds-with-packed-metadata).

For native annotation import and 15-branch evidence summaries, use
`benchmark_annotation_summary.py`. It compares all output bytes, records peak
RSS, and includes a distinct-GO/empty-product control. See
[annotation and summary performance](annotation-summary-performance.md).

For profiling native two-page HGT PDFs and verifying exact drawing/audit
equivalence, see [HGT rendering performance](hgt-rendering-performance.md).

For bounded shell pools with uneven worker durations, output equivalence and
failure propagation, see [background worker scheduling](background-worker-scheduling.md).

## Rescue model-store admission comparisons

`benchmark_rescue_model_store_patch.py` generates synthetic candidates and
measures admission updates separately from input creation and candidate loading.
Each timed patch runs in a fresh process. With `--baseline`, the runner alternates
before/after order and requires an identical manifest digest, including every
output file's SHA-256. Use the same runtime with no concurrent tests or builds:

```bash
bash workflow/tests/run_in_runtime.sh python workflow/tests/benchmark_rescue_model_store_patch.py \
  --implementation workflow/support/rescue_model_store_patch.py \
  --baseline /mounted/baseline/rescue_model_store_patch.py \
  --records 20000 --repeats 3 --codec gzip
```

Mount a saved baseline module with `GENEGALLEON_DOCKER_EXTRA_BINDS` when it is
outside the checkout. Repeat with `--change-every 100` for sparse changes, or
`--codec zstd` in a runtime containing `zstandard`. The reported peak RSS includes
candidate loading; timed wall time covers only the patch. These results measure
synthetic storage updates, not whole-genome prediction or total cohort runtime.

For an append-heavy update, add `--records 8000 --change-every 8
--appended-records 20000 --body-group-size 8`. This keeps eight consecutive
donor-evidence records per distinct coding body and includes the original and
appended partial-reference streams. All original records and every appended
candidate remain in the output; the benchmark does not count them as genes.

For decoded-reader reuse, run `benchmark_rescue_model_store_read.py` with
`--implementation workflow/support/rescue_model_store.py --baseline /mounted/baseline/rescue_model_store.py`.
It alternates fresh processes, verifies the complete publication while reading,
retains all selected records, and compares every decoded field in original order.
Use `--body-group-size 8` for shared bodies and `--body-group-size 1` as a unique-body
control; `--scope partial` also exercises ordered partial references. Fixture
creation and result hashing are excluded from the timed read. RSS includes all
retained records and the bounded caches; it is not a whole-analysis memory claim.

## Archive index publication

`workflow/benchmarks/benchmark_archive_index.py` measures native index publication
for 2,500 synthetic families, 29 output subdirectories and 100 changed families.
Fixture creation is outside the timed section. After each run it verifies all
72,500 logical payloads through the native reader, hashes all index views and
checks that every ZIP body is unchanged. This measures index publication rather
than compression or a full workflow.

Run through the container wrapper, using a new process and fixture for each
repetition:

```bash
bash workflow/tests/run_in_runtime.sh python -B \
  workflow/benchmarks/benchmark_archive_index.py
```

Use `--module-root /mounted/baseline/workflow/support` for a saved baseline and
`--work-dir /mounted/scratch` to choose fixture storage. Alternate at least three
baseline/current pairs on the same runtime and storage. Compare both
`index_manifest_sha256` and `logical_payload_sha256`, then report median elapsed
time and peak RSS. The RSS includes fixture preparation. Filesystem and runtime
differences can substantially change the timings; do not extrapolate an index
comparison to whole-analysis speed.

The 0.8.495 comparison against `6ad798b3` used three fresh-process pairs with the
fixture above. All 286 index files and 72,500 logical payloads matched, and the
ZIP bodies stayed unchanged within each run:

| Runtime and fixture storage | Baseline median | Current median | Median process peak RSS, baseline/current |
| --- | ---: | ---: | ---: |
| Docker, container temporary filesystem | 5.25 s | 0.69 s | 170.2 / 129.4 MiB |
| SHIROKANE SIF, scheduler `TMPDIR` | 10.20 s | 0.95 s | 176.7 / 127.5 MiB |

The same candidate passed 307 affected archive, queue, integrity and database
tests in both runtimes. The SIF fixture used scheduler scratch; these timings do
not measure the production Lustre collector or predict its total runtime.

The same driver also measures full index publication (`--operation write-index`)
and native ZIP finalization (`--operation finalize`). For a metadata-heavy
comparison with 2,500 families, five subdirectories and 12,500 small members:

```bash
bash workflow/tests/run_in_runtime.sh python -B \
  workflow/benchmarks/benchmark_archive_index.py \
  --operation finalize --families 2500 --subdirs 5
```

Finalization includes per-family exclusion, the shared maintenance gate, ZIP
CRC/SHA verification, index publication, source retirement and the final status
table. Compare the index and logical payload digests above and, for finalization,
`zip_manifest_sha256`. This last digest covers every member, including the native
manifest with a fixed creation date; incidental ZIP-header creation dates are
excluded. Full index publication must leave existing ZIP bodies unchanged.
Peak RSS includes fixture preparation. These small-payload fixtures isolate
metadata overhead and do not estimate compression throughput on large results.

Full index publication shares ZIP-path mappings only within its existing
transaction and revalidates them before commit. Finalization/status/repair
resolve each distinct ZIP path afresh at every observation. Multi-family
operations hold one shared maintenance-gate owner for the batch and retain all
individual family locks, so unrelated families can still proceed and exclusive
maintenance remains blocked until the batch leaves.

Against `8b054aec`, three alternating fresh-process pairs gave:

| Operation and runtime | Baseline median | Current median | Median process peak RSS, baseline/current |
| --- | ---: | ---: | ---: |
| Full index, Docker temporary filesystem | 1.284 s | 0.098 s | 54.8 / 55.2 MiB |
| Finalize, Docker temporary filesystem | 5.855 s | 4.175 s | 61.2 / 59.7 MiB |
| Full index, SHIROKANE SIF scheduler `TMPDIR` | 2.338 s | 0.121 s | 55.5 / 54.0 MiB |
| Finalize, SHIROKANE SIF scheduler `TMPDIR` | 4.344 s | 2.823 s | 57.0 / 58.5 MiB |

All 12,500 logical payloads, 262 index views and final ZIP-member manifests
matched between implementations. The SIF comparison passed 462 affected cases.
The SIF finalization peak increased by 1.5 MiB; this change targets metadata
work, not a general memory reduction. Existing running jobs keep their pinned
source, and these scratch measurements are not production Lustre timings.

## Reference annotation comparisons

For representative BUSCO copy extraction, per-marker path caching, exact
FASTA/TSV equivalence, and repeated time/peak-RSS comparisons, see
[BUSCO copy-selection performance](busco-copy-selection-performance.md).

For WGD Ks-index reuse, species-grouped duplication pairs and bounded Swiss-Prot
metadata retention, see [reference annotation performance](reference-annotation-performance.md).
Its benchmark compares exact outputs across saved/current support directories,
reports time and process peak RSS, and includes a dense annotation control.

## Input staging comparisons

See [input-generation performance](input-generation-performance.md) for native
worker import timing, locking, version inventories, and checkpoint comparisons.

`workflow/benchmarks/benchmark_input_staging.py` generates a deterministic large
genome, CDS, and gzip GFF, then measures planning, initial staging, resumed staging,
and worker metadata preflight. It reports SHA-256 calls/bytes, wall time, peak RSS,
and an exact combined fingerprint of plans, staged receipts/manifests, and worker
metadata. It alternates baseline/current runs with one warmup and three measured
trials; comparison fails if any fingerprint differs. Run without concurrent builds
or tests. Provide a saved baseline support directory visible at the same path in
the runtime, for example via `GENEGALLEON_DOCKER_EXTRA_BINDS`:

```bash
GENEGALLEON_DOCKER_EXTRA_BINDS=/tmp/gg-baseline \
  bash workflow/tests/run_in_runtime.sh python workflow/benchmarks/benchmark_input_staging.py \
  --baseline-support /tmp/gg-baseline/workflow/support --genome-mib 1024 \
  --output tmp/input-staging-comparison.json
```

Add `--alias-roles` to exercise CDS/genome roles sharing a file. These warm-cache
synthetic comparisons do not establish production NAS throughput or whole-workflow
speedup. Source mutation/replacement, conflicting receipts, gzip rejection, and
formatted-output equivalence are covered by `test_input_generation_array_scripts.py`.

On 2026-10-02, Docker Linux/arm64 with Python 3.12.14 compared baseline
`0f9e3c9` against this change using 1.074 GB of raw fixtures and three alternating
trials after warmup. Complete plan/receipt/metadata fingerprints matched across
all measured runs. Median process peak RSS was 65.84 / 65.80 MiB before/after.

| Phase | Before seconds | After seconds | Before SHA-256 GB | After SHA-256 GB |
| --- | ---: | ---: | ---: | ---: |
| Initial staging | 2.264 | 1.618 | 4.30 | 3.22 |
| Resumed staging | 1.083 | 0.526 | 2.15 | 1.07 |
| Worker metadata preflight | 1.027 | 0.520 | 2.15 | 1.07 |

The initial-staging SHA-256 volume drops by 25%, and resumed staging/worker
preflight by 50%. Planning with distinct role paths keeps the same read volume.
These measurements exclude shared-resource downloads, formatting and BUSCO,
and do not establish a production NAS or SIF speedup.

## Dependency-aware debug harness

`workflow/gg_all_entrypoints_debug.sh` runs all major entrypoints in a dependency-aware order and records a summary TSV.

Useful modes:

```bash
GG_ENTRYPOINT_DRY_RUN=1 bash workflow/gg_all_entrypoints_debug.sh
```

```bash
GG_ENTRYPOINT_ONLY_STEPS=gg_genome_evolution,gg_progress_summary \
bash workflow/gg_all_entrypoints_debug.sh
```

```bash
GG_ENTRYPOINT_TIMEOUT_SEC=0 bash workflow/gg_all_entrypoints_debug.sh
```

Key environment variables:

- `GG_DEBUG_LOG_DIR`: override log directory
- `GG_ENTRYPOINT_TIMEOUT_SEC`: per-step timeout in seconds
- `GG_ENTRYPOINT_DRY_RUN=1`: print commands without executing them
- `GG_ENTRYPOINT_ONLY_STEPS`: comma-separated subset of step IDs
- `GG_BENCHMARK=1`: collect timing metrics
- `GG_BENCHMARK_RAW=1`: keep raw `/usr/bin/time` outputs

Artifacts are written under:

- `workspace/output/debug_entrypoint_logs/summary.tsv`

## Building a smaller development dataset

`workflow/support/build_minimal_test_dataset.py` extracts a compact analysis-ready subset from an existing workspace.
It does not add synthetic neighbors or overwrite an existing output directory.
For the checked-in AHA dataset, use the preservation-first real-neighborhood
builder described in [Test dataset provenance and regeneration](test-dataset.md).

Typical use:

```bash
python workflow/support/build_minimal_test_dataset.py --help
```

This is useful when:

- reproducing a bug with a smaller dataset,
- creating a local smoke-test workspace,
- trimming a large project down to a manageable debug case.

## Practical validation loop

A good local validation sequence after code changes is:

1. run the most relevant focused pytest file through `workflow/tests/run_in_runtime.sh`,
2. run `bash workflow/tests/run_in_runtime.sh Rscript workflow/tests/test_r_scripts_parse.R` if any R helper changed,
3. run `GG_ENTRYPOINT_DRY_RUN=1 bash workflow/gg_all_entrypoints_debug.sh` for wrapper-level sanity,
4. inspect `workspace/output/versions/` after a real stage run.

For offline metadata inode collection, reader cutover, recovery and the repeated
fixture benchmark, see [metadata inode maintenance](metadata-inode-maintenance.md).
