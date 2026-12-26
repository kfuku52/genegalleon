# Gene-Family Outputs and Progress Monitoring

This page expands the short stage references for
`gg_gene_evolution_entrypoint.sh`, especially for users familiar with the old
`gfe_geneFamilyPhylogeny` workflow.

HGT tables also report optional [host-scaffold taxonomy context](host-scaffold-taxonomy.md),
including rank-specific classification coverage and candidate-free background.

## Query2family input recap

In `mode_gene_evolution=query2family`:

- place one file per family under `workspace/input/query_gene/`,
- the file basename becomes the family/task ID,
- the scheduler array size is the number of files in that directory.

Each input file should contain query genes for one gene family only. If genes
from different families are combined in one file, GeneGalleon treats them as one
family-level task, which can artificially merge unrelated family phylogenies into
one unnatural tree and PDF output.

Accepted query-file forms are:

- plain gene ID list,
- in-frame CDS FASTA,
- protein FASTA.

See [Input Conventions](input-conventions.md) for concrete examples.

Family-scoped materialization checks a live filename's family before reading
its metadata or content. Other families' transient provenance files and shared
lockfiles cannot abort a selected family's restoration. Archived records retain
their explicit family identity; corruption or unreadability of a selected
artifact remains an error rather than being silently skipped.

## Resuming a large gene-tree search

For an initial gene-tree search above `iqtree_fast_mode_gt`, a normal run
keeps IQ-TREE's native checkpoint in `tmp/0_<family>/iqtree` under the active
gene-family output directory. Submit the same family through the usual entry
point after an interruption. GeneGalleon checks the prepared alignment,
IQ-TREE executable and search arguments before reusing the checkpoint. This
works across task indices and local scratch directories when the search inputs
and arguments match. The workflow removes the checkpoint after publishing the
ML tree and its provenance. Existing family temporary-file retention limits
also apply to interrupted searches.

## Main per-family outputs

If the input file is `workspace/input/query_gene/2_WOX`, the main outputs are
typically written under `workspace/output/query2family/` as:

- `query_gene/2_WOX`
- `query_aa_fasta/2_WOX_query.aa.fa.gz`
- `cds_fasta/2_WOX_cds.fa.gz`
- `mafft/` and optionally `maxalign/` hold the alignments before trimming.
- `run_cdskit_trim=1` writes one trimmed alignment to `clipkit/` and its
  site log to `clipkit_log/`. The accompanying `<family>_cds.columns.tsv`
  maps each one-based original position to its final position after all
  column filters. Removed positions have an empty second field. The output
  directories preserve compatibility with saved
  families. New gene-family runs do not produce a separate `trimal/` output.
- `mafft_backbone/` contains the per-candidate representative decisions and
  the one-based final-to-backbone amino-acid column map when
  `mafft_strategy=query_backbone` is enabled. An empty backbone column marks
  an insertion from the added sequences. In codon mode one mapped column
  corresponds to three alignment bases.
- With the protein backbone strategy, `clipkit_log/<family>_clipkit_empty_rows.tsv`
  lists sequences whose trimmed alignment contains only gaps or missing data.
  Those rows remain in the original MAFFT alignment and are excluded from the
  trimmed alignment used for tree inference.
- `iqtree_tree/2_WOX_iqtree.nwk`
- `rooted_tree/2_WOX_root.nwk`
- `dated_tree/2_WOX_dated.nwk` and `dated_tree_log/2_WOX_dated.log.txt` when `run_tree_dating=1`
- `stat_branch/2_WOX_stat.branch.tsv`
- `stat_tree/2_WOX_stat.tree.tsv`
- `tree_plot/2_WOX_tree_plot.pdf`

With `run_asr_intron=1`, NWKIT adds `asr_intron_summary/`,
`asr_intron_model/`, `asr_intron_tree/`, and `asr_intron_plot/` for intron
presence probabilities, model metadata, an annotated tree, and probability pies.
See [intron ancestral-state reconstruction](intron-ancestral-reconstruction.md)
for the output schema and migration from the retired SCM stage.

When `run_orthogroup_extraction=1`, GeneGalleon extracts the seed-containing
orthogroup from the rooted homolog tree before GeneRax. The extracted tree and
FASTA are written below `orthogroup_extraction_nwk/`,
`orthogroup_extraction_rooted_nwk/`, and `orthogroup_extraction_fasta/` and are
then used as the GeneRax inputs in the same run when `run_generax=1`. A missing
required extraction input is an error rather than a silently skipped
refinement.

### Optional Swiss-Prot/InterPro family screening

For `query2family` with DIAMOND against supplied species protein FASTAs, set
`query_family_filter=swissprot_interpro` to screen candidates before alignment.
The default `off` uses the usual coverage and hit cap. Set
`query_blast_coverage=0` to admit every discovery hit with valid coverage.
`query_blast_diamond_sensitivity=ultra-sensitive` selects DIAMOND's more
sensitive search mode independently of the coverage and E-value settings.
In the enabled screening mode, use container-visible absolute input paths.

| Setting | Input |
| --- | --- |
| `query_family_interpro_targets` | TSV with `query` and `interpro_family_id` columns, one `Family` ID or explicit `unmapped` value per query. Optional `broader_interpro_family_ids` lists semicolon-separated broader `Family` IDs missing from the explicit hierarchy. |
| `query_family_interpro_entries` | InterPro `entry.list` |
| `query_family_interpro_tree` | InterPro `ParentChildTreeFile.txt` from the same release |
| `query_family_swissprot_prefix` | Optional prefix of a prepared Swiss-Prot MMseqs2 database (`.mmseqs`) with its matching metadata (`.meta.tsv.gz`). |

The screen uses the existing Swiss-Prot MMseqs2 database and accession-to-InterPro
metadata. InterPro descendants of the target family are compatible.
Broader ancestors, domains and other entry types do not count as competing
families. It uses up to 200 prefilter hits, an E-value limit of `1e-5`, at
least 50% overlap with one discovery alignment segment on the candidate, and a
near-best window of 90% of the best comparable bit score. Competing hits on a
separate part of a protein do not decide the target-region assignment.

Candidates supported only as another family are excluded. The hit cap first
admits candidates supported as the target family, then candidates with
insufficient or conflicting evidence. Each tier uses the original discovery
rank. An explicitly unmapped query skips the secondary search and uses
discovery rank up to the cap; every candidate is marked `unmapped_query`.
The file
`query_family_filter/<query>_query_family_filter.tsv` records the decision,
matching accessions, IDs, coordinates and whether each candidate entered the
analysis. Retention in this file is a candidate selection result. Use the
rooted gene tree to assess orthology.

When `run_expression_trait_pgls=1`, the same family receives the methods named
by `pgls_methods` plus common comparison and audit files. RSC members are:

- `rsc_status/2_WOX_rsc.status.tsv`: `ok` or `not_estimable`, with the reason
  and counts used for screening,
- `rsc_regression/2_WOX_rsc.regression.tsv`: coefficients, uncertainty,
  inference status, evolutionary-model parameters, and event counts,
- `rsc_reconciliation/`, `rsc_gene_contrasts/`, and
  `rsc_species_contrasts/`: the event mapping and both sides of the contrast,
- `rsc_response_*` and `rsc_predictor_*`: replicate summaries and propagated
  sampling covariance,
- `rsc_random_effects/`, `rsc_sensitivity/`, and `rsc_trait_origins/`:
  hierarchical effects and optional lineage/origin diagnostics,
- `rsc_audit/` and `rsc_log/`: NWKIT provenance and execution diagnostics.

Species-tree comparison members are:

- `pgls_species_nwkit/`: NWKIT ordinary PGLS after within-sample paralog
  aggregation,
- `pgls_comparison/`: long-form coefficient rows from RSC and species-tree PGLS, with `analysis_method`, `aggregation`, `estimand`, and explicit
  comparability notes,
- `pgls_method_status/` and `pgls_method_audit/`: one place to distinguish
  successful, non-estimable, and unrequested methods and to record engine
  versions,
- `pgls_species_expression_summary/` and
  `pgls_species_expression_audit/`: the actual species/sample expression used,
  paralog coverage, aggregation rule, and number of declared cross-paralog
  sampling-covariance pairs used,
- `pgls_species_response_*` and `pgls_species_predictor_*`: species-tip
  replicate summaries and propagated sampling covariance.

Every combined bundle table carries `analysis_id`, so predictor-specific
shape-parameter estimates, contrasts, and sampling covariances remain
distinguishable when predictors are screened separately.

All members are written even when a family is not estimable; optional tables
then contain headers only. This makes family completion and ZIP-backed storage
unambiguous. The expression-trait bundle is staged completely and published as
a recoverable transaction; a failed move or caught interruption restores the
previous complete bundle before provenance is recorded. `stat_tree/*.tsv`
includes status and association counts under `rsc_*` and
`pgls_species_nwkit_*`. No minimum-p-value or best-row summary is produced.

During `gg_gene_summary` database generation, the `pgls_comparison` bundles
(including RSC) populate the long-form `pgls_association` table. For each
`response × source_term` pair, `p_value_global_bh` is BH-adjusted across all
represented families, methods, paralog aggregations, and coefficient/omnibus
tests for that predictor. Method, aggregation, term, test type and estimand
remain separate columns. Different pairs are corrected separately; pooling
their discoveries does not confer an overall FDR guarantee. BH assumes valid
input p-values and independence or suitable positive dependence.

`p_value_family_holm` and `p_value_family_bh` retain the former correction
across usable associations within each family/method, now for every row.
`p_value` is raw. Intercepts are excluded. Failed or invalid association rows
have NULL adjusted values and count internally as p=1 for global correction.
`global_n_associations`, `global_n_usable`, and `global_multiplicity_scope`
make this denominator explicit. Models absent from the input bundles cannot
be counted: complete the intended family jobs before interpreting the screen.
The database reads live and ZIP-backed bundles once, without also adding the
duplicated native RSC rows. Database rebuilds also remove retired best/minimum
fields from imported `stat_tree` data.

For example, inspect a single pair with:

```sql
SELECT tree_id, analysis_method, aggregation, term, term_test,
       coefficient, p_value, p_value_global_bh
FROM pgls_association
WHERE response = 'leaf' AND source_term = 'temperature'
ORDER BY p_value_global_bh;
```

In `mode_gene_evolution=orthogroup`, the same style of per-family outputs is
written under `workspace/output/orthogroup/`.

### Database audit scope and scale

Set `orthogroup_summary_selection` in `gg_gene_summary` to an explicit file
with one completed orthogroup ID per line. Use the orthogroup database and HGT
stages with the other summary stages disabled. The list must be a subset of
the selected catalog. For a new selection the database builder verifies the selected
families' tree and branch tables, their producer inputs, and the additional
tables imported by the configured database (including PGLS, CSUBST and optional
reconciliation). The two statistics tables must have valid structure and
matching producer outputs for every family. The analysis can proceed while
family PDFs are missing or their renderer has changed.

Set `orthogroup_summary_audit_scope=full` to require the historical complete
family audit, including tree plots and PDF framing. The default `auto`
preserves the verification scope of a database already published at the
destination. Set `database` explicitly for an analysis-input audit on a new
attempt. The database manifest records its input profile. Standalone audits
continue to verify the full store. GeneGalleon writes the database and HGT results under
`workspace/output/gene_summary/scoped_orthogroups/<selection-sha256>/`.
Leave the selection empty for the ordinary summary.

A scoped summary can verify historical producer implementations retained under
`workspace/output/.gg_producer_inputs/`. Store the original
bytes in regular files named by their recorded lowercase SHA-256. This only
resolves recorded inputs under `/script/support/` or
`/script/runtime_dependencies/`. The audit verifies the original size and
digest, retains the original provenance manifest, and records the archive in the
database's own inputs. The scientific input and output checks still apply.

To continue HGT scoring after the scoped database was published, set
`orthogroup_summary_database_source` to
`previous-attempt:audit-result-sha256:database-manifest-sha256`. Use the same
selection and a new `orthogroup_summary_attempt`, disable the database build,
and enable HGT candidate scoring. GeneGalleon verifies the previous audit,
catalog and database bytes before writing HGT outputs under the new attempt.
The initial selection directory has the source name `root`. To continue
interrupted plotting in the same output directory, enable
`orthogroup_summary_resume_hgt=1`, keep candidate scoring and plotting enabled,
and pass the recorded `database_source`. The scorer verifies its existing
outputs. Once the two transfer-context tables have been published, the renderer
verifies their sealed manifest, selection, other declared inputs and table
bytes before continuing. A fresh context calculation reads the selected
families' GeneRax XML and branch statistics. A resume explicitly uses the
historical context snapshot.

Read progress with the [scoped summary status command](workflow-inspection-api.md#scoped-summary-status).
It reads the small
`scoped_summary_progress.json` file. Its `resume_from` field is `database`,
`hgt_tables`, `hgt_plots`, or `finished`. The record includes the scheduler
job, selection, attempt, database receipts, timestamps and, during family
rendering, completed and total family counts. Completion includes the configured
output-packing step. Controllers can bind observations to an expected job,
selection and attempt using `--job-id`, `--selection-sha256` and `--attempt`.
The API returns a read-only `resume_candidate`. Supplying `--changed-inputs
database|hgt_tables|hgt_plots` selects the earliest affected stage, including on
a completed run. A plotting change can reuse the same attempt and the verified
HGT tables. Use the normal `artifact_stale_policy=rebuild` for an intended
change to the drawing itself. Earlier runs can use their existing verified database and
HGT manifests when they have no checkpoint.

When the selected orthogroup count table is present, `gg_gene_summary` binds it
as a database input and uses those exact, unique family IDs for both the audit
and database import. Both statistics tables must cover every selected family.
Older families remain in their original raw/ZIP storage; they are not deleted
or silently treated as current selected results. A standalone unscoped audit
continues to inspect the entire store. Changing the catalog during a build
prevents publication of the database and its provenance.

Full audits use the allocated CPU count. Above 4,096 source identity guards,
their identities spill into a private temporary SQLite index, with a bounded
page cache and two million readers. Digest inventories spill above 16,384
entries. Both indexes grow with the data within SQLite/filesystem limits;
the former 512 MiB guard and 1 GiB digest ceilings no longer apply. Every guard
is still rechecked before publication; no previous-run digest or guard is reused. Disk exhaustion,
identity changes and the remaining explicit capacity bounds stop the audit.
The index is removed on success and failure, and progress reports the total
guard count and whether spilling occurred.

Provide sufficient free space and quota in the runtime's temporary filesystem
(`TMPDIR`). Storage errors name the failing location and stop the whole audit,
preserving any previously published database. Existing outputs need no deletion
or conversion. See [capacity qualification and performance measurements](provenance-audit-performance.md#spill-capacity-and-write-amplification-2026-11-05).

The audit carries fixed runtime path mappings and read-only observation into
every manifest worker. ZIP readers are shared within a snapshot, with limits on
open readers, central-directory bytes and member counts. They close before the
independent final content pass, which opens current ZIP paths again even when
filesystem attributes are cached.

Database and provenance publication restores the previous pair on caught write
failures, including packed provenance. If filesystem recovery itself fails,
backups are retained and their paths reported. Database, provenance and audit
outputs must name distinct files, including hard-link aliases. This rollback
protects caught publication failures; it is not a crash-atomic multi-file commit.

Raw file listings use directory-entry file types without following symlinks,
avoiding two metadata requests per selected name on shared filesystems. Actual
artifact reads still validate source metadata and bytes; unreadable selected
sources and changes during a read snapshot remain errors.

## ZIP-backed storage

The workflow API's `verify --archive-verification tracked` accepts a member
digest recorded by the archive publisher when the resolved ZIP has the same
device, inode, size, modification time and change time. It still checks the
logical member, producing attempt and live overrides, and revalidates the
source identities before returning. Legacy ZIP indexes and a changed physical
ZIP take the full content-read path. `--archive-verification sha256` requests
full content reads and remains the standalone default.

A scoped orthogroup summary uses tracked archive verification. It reuses only
publisher-verified member digests for the same physical ZIP, retains its archive
snapshot and terminal artifact checks, and fully reads raw or untracked data.
Set `orthogroup_summary_archive_verification=sha256` to re-read all ZIP members
in the summary audit.

An external job controller can reserve exact, publisher-verified members with
`reserve-archive-versions --consumer ID --versions-jsonl FILE --max-bytes N`.
Each JSONL record contains `logical_path`, `generation` and `sha256` from the
published member. The command returns the digest of the selection. The
controller records this digest with its job and supplies it with the same
consumer ID to `read-archive-version` and `release-archive-versions`. Release
requires the controller to establish that every consuming task has terminated.

For frozen plot retries the managed launcher can reserve only the archived
dependencies declared in each retained summary provenance manifest. The action
identity owns those references until the consuming jobs end. Family validation
rechecks the exact source identities if another publication advances the
archive index. The full-project audit retains its global snapshot fence.

Registration stores references in the archive metadata and counts each active
version once against the limit on logical bytes. Compaction rebinds a reference
when it has moved the same member version. When compaction retires an archive
containing an older referenced member, it copies just that member into retained
storage. The last release removes unreferenced retained ZIPs. Destructive store
conversions and purges require active references to be released first.

`workflow/gg_common_params.sh` defaults
`GG_COMMON_GENE_FAMILY_OUTPUT_STORAGE` to `zip`. The alternative value
`files` preserves the historical one-file-per-artifact layout for newly
produced artifacts; `raw` is accepted as an alias for `files`. Existing ZIP
shards remain readable in either mode; a rerun in `files` mode restores the
selected family as needed and leaves it as normal files.

ZIP mode applies only below:

- `workspace/output/query2family/`
- `workspace/output/orthogroup/`

It does not archive `workspace/output/orthofinder/` or
`workspace/output/genome_evolution/busco_*`.

Routine batch archiving makes a family eligible when its gene-evolution task
reaches the end successfully and records a completion state. Current state is stored in at
most 256 bucketed JSON files instead of an ever-growing per-event log. This is
independent of optional outputs, so runs with `run_summary=0` or
`run_tree_plot=0` can still be archived. Outputs created before
completion-state tracking use the historical
`stat_branch` + `stat_tree` + `tree_plot` test as a one-time legacy fallback.
Starting a rerun immediately invalidates the previous completion state until
that rerun succeeds.

To generate a missing tree-plot PDF from an existing orthogroup analysis, set
`gene_evolution_plot_only=1` and `run_tree_plot=1` on the gene-evolution
entrypoint. This mode freezes all earlier stages, checks the summary-table
provenance with the strict `stop` policy, and then audits or renders the PDF.
It requires orthogroup mode and debug mode off. A missing or stale summary is
an error; regenerate that summary through the normal workflow before plotting.
The plot stage still honors `artifact_stale_policy`, so a deliberate `rebuild`
can replace a stale PDF without rerunning the earlier scientific analyses.
For retained statistics generated by an older workflow, set
`gene_evolution_plot_frozen_summary=1` with plot-only mode. It checks the
original statistics manifest and its inputs and outputs, including exact
historical producer files when they are needed, and retains that manifest.
Set `gene_evolution_plot_producer_support` to the producer's absolute support
directory on the host. The entrypoint mounts the historical workflow read-only,
and the recorded hashes verify its inputs.

Storage conversion and controlled failed-run cleanup may archive an incomplete
family without marking it complete. Before a rerun starts, GeneGalleon
materializes only that family's archived artifacts at their historical paths,
preserves their mtimes, and then applies the normal stage skip/staleness tests.
ZIP headers represent years 1980–2107; timestamps outside that range are clamped
only in the ZIP header. The manifest retains the original nanosecond mtime for
restoration. If the destination filesystem rejects or silently rounds that
time, materialization fails before publication and retains the archived member
and any previously published destination. Use a filesystem that supports the
recorded timestamp to restore it; the logical ZIP reader still exposes its bytes.
Publication stays inside the reader lock so maintenance cannot
commit a newer result before an older restored snapshot is published.
Consequently, a legacy run converted after MAFFT, for example, can resume from
the later stages instead of starting over. A controlled failure records
`failed`, removes unchanged materialized copies, and archives new or changed
partial artifacts. After an abrupt kill, any remaining live files override the
older ZIP members and are consumed on the next rerun.

Workspaces from releases that used dot-separated subdirectories and filenames
(for example `stat.branch/HOG0000010.stat.branch.tsv`) are exposed through
the current underscore-based logical names. On rerun, only the selected
family is materialized under the corresponding current directory, and the
workflow accepts the historical uncompressed FASTA names as valid stage
inputs. This allows a partially completed pre-ZIP family to continue after a
raw-to-ZIP conversion without rewriting every archive member first.

The other output subdirectories do not have to contain every expected family.
For example, files for completed families can be moved from a partially
complete `mafft/` directory into ZIP storage while incomplete-family files
remain live. Each array task records its own output inventory and queues a
storage request. The progress summary collects bounded batches; array-task exit
never scans the whole output tree or rewrites shared ZIPs. Live outputs remain
readable until collection succeeds. Run progress summaries regularly during large
arrays to reclaim space; no collector is started in the background.

See [large-array ZIP collection](gene-family-array-archive-queue.md) for commands,
batching limits, diagnostics, upgrade requirements and recovery procedures.
`GG_COMMON_GENE_FAMILY_ZIP_MIN_BATCH_FILES` remains a deprecated compatibility
setting and does not control collection.

Gene-family tasks use independent family locks, distributed across 256 directories,
and a shared gate for offline maintenance. Lock/inventory metadata grows with
family count; short state updates retain 16 lock stripes and 256 state-index files.
Family indexes retain 256 buckets. Stop all workspace jobs before upgrading from
the old striped family-lock layout; do not mix runtimes using the two protocols.

The collector creates immutable ZIP shards outside the store-wide exclusive lock,
then commits their indexes and removes verified sources under that lock. It does
not compact existing shards. Run explicit `compact` or `finalize` maintenance
after the array completes. A durable update marker makes readers
fail closed if a process stops between updates to the denormalized index
views; `repair` then rebuilds every view from the ZIP manifests. Family-bucket
and subdirectory indexes, plus an epoch used to invalidate long-lived reader
caches, avoid opening every ZIP manifest for normal listing, status, and
task-level materialization.
New family provenance manifests are registered in the workflow's explicitly
enabled output inventory before publication, including manifests created by a
provenance check. This lets queue collection include them with the other family
outputs. For an older workspace with unqueued live manifests, stop its writers
and run `archive-completed` with the original family catalog before finalization.
The native command preserves those live overrides and automatically finalizes a
fully completed orthogroup catalog. Direct `finalize` continues to reject
uncollected live outputs.
Repeated transparent reads use bounded ZIP reader pools to avoid reparsing a
central directory per member. Full read snapshots share readers between joined
workers; other reads retain up to eight readers per worker and check their
signatures. Index epoch changes close cached readers before refreshed artifacts
are used.

Temporary task data remains under the historical
`workspace/output/{query2family,orthogroup}/tmp/` roots, avoiding an
unbounded burst in a node-wide system temporary filesystem. When a rerun
temporarily restores archived inputs into the historical paths, it writes a
receipt before computation begins. A failed or killed run subsequently
removes only receipt-listed files whose size and SHA-256 still match the
restored member. Files modified by the failed run or by a person remain live;
stale-task maintenance applies the same receipt cleanup.

Successful jobs
still remove their own task directory immediately. In ZIP mode, opportunistic
and progress-summary maintenance removes failed-job task directories older
than `GG_COMMON_GENE_FAMILY_TMP_RETENTION_DAYS` (default `7`) only after it
can obtain the affected family lock. It also retains at most
`GG_COMMON_GENE_FAMILY_TMP_MAX_DIRS` recent failed-task directories (default
`100`), `GG_COMMON_GENE_FAMILY_TMP_MAX_BYTES` bytes (default 100 GiB), and
`GG_COMMON_GENE_FAMILY_TMP_MAX_FILES` files (default `100000`). Set an
individual limit to `0` to disable it. Cleanup recognizes only task directory
names beginning with a numeric array index and an underscore.

Archives are ordinary, visible ZIP files. While a run is active, immutable
parts are stored under
`<gene-family-root>/archives/<subdirectory>/<subdirectory>.part-NNNNNN.zip`.
Once an orthogroup catalog is fully complete and no family task holds a lock,
explicit `finalize` maintenance can consolidate each logical output set into
`<gene-family-root>/<subdirectory>.zip` and removes its parts. Raw-to-ZIP
conversion writes previously raw subdirectories directly to this finalized
layout, in parallel up to `--workers`, rather than creating parts and then
recompressing them. Each member keeps its logical
`<subdirectory>/<filename>` path. GeneGalleon summaries, database
generation, HGT plots, csubst site plots, and orthogroup-based GRAmPA read
these archives transparently or materialize only the family inputs required
by an external tool. HGT and csubst materialization directories carry
per-run locks; after SIGKILL, a later invocation reclaims only run directories
whose owner lock is no longer held.

`query2family` remains open for later inputs. A finalized
`<subdirectory>.zip` is an immutable base; newly completed queries go into
visible parts below `archives/`. The logical reader overlays the parts on the
base, and an explicit `finalize` safely rebuilds the single ZIP when desired.
GeneGalleon writes `README_GENE_FAMILY_OUTPUTS.txt` and `ARCHIVE_STATUS.tsv`
at the output root so a user browsing with Finder, FileZilla, or `ls` can see
where each logical output set is stored. Inventories, pending requests, indexes, tombstones, and
transaction markers remain hidden under `.gg_store/`; locks live in `.gg_store_locks/`.
Rows whose ZIP storage also has visible overrides or shared files use a
`+live` storage suffix (for example `finalized+live`) and report the live count
separately.

The default `adaptive` compression deflates ordinary text and sequence files
while storing already compressed `.gz`, `.zip`, image, and PDF members without
redundant recompression. Configure routine workflow archiving with:

- `GG_COMMON_GENE_FAMILY_ZIP_COMPRESSION=adaptive|deflate|store`
- `GG_COMMON_GENE_FAMILY_ZIP_COMPRESSION_LEVEL=0..9`
- `GG_COMMON_GENE_FAMILY_ZIP_WORKERS=1..4`
- `GG_COMMON_GENE_FAMILY_FINAL_ZIP_MAX_BYTES=0..` (`0` keeps the one-final-ZIP behavior)

`store` prioritizes packing files into a small number of inodes over reducing
bytes. Compression levels apply to each streamed DEFLATE member during both
initial archiving and compaction; level `0` uses uncompressed DEFLATE blocks.
Worker concurrency is deliberately capped at four to avoid an
unbounded burst of metadata and read traffic on a shared filesystem.

### Adding, replacing, and deleting files manually

Do not edit `*.zip` in place. The archive manifest intentionally detects
direct ZIP edits as an error.

To add or replace an artifact, put it at its historical path. A live file
always overrides the archived version when it and its output directory are
regular filesystem entries. Symlinked files and directories do not count as
live overrides. ZIP writers reject symlinked destinations and ancestors.
For example, replace a regular live file with:

```bash
cp replacement.tsv \
  workspace/output/query2family/stat_branch/2_WOX_stat.branch.tsv
```

`ARCHIVE_STATUS.tsv` is a snapshot rather than a filesystem watcher; its file
modification time is the snapshot publication time. Per-task `enqueue-family`
does not refresh it or scan the whole store. `drain-queue` refreshes it once
after its bounded batches. After individual task
completions or manual `cp`, `mv`, or `rm` operations, refresh its counts once with:

```bash
bash workflow/gg_gene_family_archive.sh refresh-status \
  --root workspace/output/query2family
```

Perform direct `cp` changes only when the affected gene-family task is idle.
The managed `delete`, `undelete`, and `restore` commands take the affected
family lock before changing logical state. For a query2family live file that
has never been archived, supply `--family-id` explicitly because its family
cannot be recovered from archive metadata. The command fails without changing
the logical store when a family ID cannot be inferred safely or when an
explicit ID disagrees with existing archive metadata or the logical filename.

A later archive pass stores the replacement as a new immutable ZIP shard. To
inspect the logical view and see whether each artifact is live or archived:

```bash
bash workflow/gg_gene_family_archive.sh list \
  --root workspace/output/query2family \
  --subdir stat_branch
```

For deletion, use the management command instead of `rm`. It records a
tombstone so an older archived version cannot reappear:

```bash
bash workflow/gg_gene_family_archive.sh delete \
  --root workspace/output/query2family \
  --family-id 2_WOX \
  --path stat_branch/2_WOX_stat.branch.tsv
```

For a large explicit retirement, use `delete-batch` rather than starting one
transaction per file. Its JSON manifest is a list of objects such as
`[{"path":"stat_tree/OG0000001_stat.tree.tsv","family_id":"OG0000001"}]`:

```bash
bash workflow/gg_gene_family_archive.sh delete-batch \
  --root workspace/output/orthogroup --manifest deletion.json
```

`GeneFamilyOutputStore.delete_many(paths, family_ids=...)` provides the same
operation in Python. It validates the complete plan and family ownership before
deleting payloads, fences producers only in that store, and appends one durable
generation for the batch. A partially completed earlier plan can be submitted
again without restoring deleted members. The operation does not create backups.
Physical ZIP retirement remains a separate scoped `purge --subdirs` operation.
Other subdirectories and their tombstones remain intact. The synthetic
`workflow/benchmarks/benchmark_family_delete_batch.py` compares both APIs and
checks the retained payload manifest; it does not use biological inputs.

The operation can be reversed, or the archived artifact can be restored as a
normal file:

```bash
bash workflow/gg_gene_family_archive.sh undelete \
  --root workspace/output/query2family \
  --family-id 2_WOX \
  --path stat_branch/2_WOX_stat.branch.tsv

bash workflow/gg_gene_family_archive.sh restore \
  --root workspace/output/query2family \
  --family-id 2_WOX \
  --path stat_branch/2_WOX_stat.branch.tsv
```

Deletion and restoration through historical dotted names and current underscore
names share one ordered history. The newest delete or undelete wins across both
names, including during purge. If restoration fails, the previous deletion stays
in effect even when it was recorded under the other name.

Consolidate the current base and parts into one ordinary ZIP per logical
subdirectory only while the affected gene-family jobs are stopped:

```bash
bash workflow/gg_gene_family_archive.sh finalize \
  --root workspace/output/query2family \
  --mode query2family \
  --query-dir workspace/input/query_gene
```

Finalization refuses to replace an unrelated pre-existing
`<subdirectory>.zip`; move or rename that file explicitly after inspecting it.
Raw-to-ZIP conversion checks every such collision during preflight, before it
creates a conversion marker or writes any managed ZIP. Dry-run and
`storage-status` report both `conflicting_final_zip_files` and each
`conflicting-final-zip` path.

Verify every archive member with CRC and SHA-256 checks after copying a run:

```bash
bash workflow/gg_gene_family_archive.sh verify \
  --root workspace/output/query2family \
  --progress-interval 30
```

This deep verification reads every payload byte. Use `--quick` to validate ZIP
inventories, manifests, recorded CRC/size values, and indexes without rereading
every member. ZIP creation itself always performs one complete CRC read before
raw sources are removed.
Add `--json` to `verify`, `convert-storage`, `storage-status`, or
`conversion-status` for one machine-readable result object; progress remains
on standard error.

`verify` also cross-checks the family and subdirectory index views and rejects
a missing authoritative index, an index reference to a missing shard, an
unfinished index-update marker, mixed query2family/orthogroup shard modes, and
unreferenced/orphan ZIP shards. If an
interrupted archive, compaction, repair, or manual operation left valid ZIP
manifests but incomplete or missing indexes, rebuild them explicitly:

```bash
bash workflow/gg_gene_family_archive.sh repair \
  --root workspace/output/query2family \
  --progress-interval 10
```

Use `repair --dry-run` first to run the same ZIP manifest and payload checks
without creating lock files, changing indexes, cleaning partial archives, or
removing orphan shards. `--dry-run --remove-orphans` reports
`would-remove-orphan` paths; it does not delete them. The preview is an
observation, not a reservation: after checking project job activity and keeping
the required recovery copies, a later `repair` scans again under maintenance
locks before writing. Keep `--remove-orphans` off unless the reported paths have
been reviewed separately.

Repair restores the generation counter from ZIP manifest generations and deletion
history, retaining a higher existing counter. Missing counters also account for
compaction generations, which may exceed every member's original generation.
This prevents later writes from reusing an existing ZIP generation. Empty, zero,
negative, or malformed counters stop normal writes; explicit repair rebuilds
them from verified ZIP manifests and deletion history.

Repair also checks finalized ZIP identities retained in readable family or
subdirectory indexes. If one of those ZIPs is missing or corrupt, repair stops
before replacing the indexes; restore the ZIP bytes before retrying. Repair
reconstructs metadata from valid ZIPs, not damaged ZIP contents.

Index publication shares physical ZIP path resolutions within one update and
rechecks those paths before the update can commit or remove live sources.
Logical records retain their own size, CRC, SHA-256, generation and timestamps.
Index decoding also reuses bounded, purely lexical ZIP path validation across
records; it does not cache filesystem identity or skip member validation.
See [the archive index benchmark](development-and-tests.md#archive-index-publication)
for a reproducible synthetic comparison.

Add `--remove-orphans` only after reviewing the reported orphan paths.
Both explicit `repair` and `finalize` commands emit the same periodic progress
fields as conversion. The orthogroup finalization triggered by explicit
`archive-completed` does so as well.

### Converting an existing workspace

Inspect a query2family root before changing its storage:

```bash
bash workflow/gg_gene_family_archive.sh convert-storage \
  --root workspace/output/query2family \
  --mode query2family \
  --query-dir workspace/input/query_gene \
  --to zip \
  --dry-run
```

Remove `--dry-run` to archive every recognized family-owned live artifact,
including outputs of incomplete families. Conversion does not create a
completion state. Intentional shared files such as common files below
`parameters/` remain live and are reported as `shared_raw_files`; they do not
trigger `--strict-unmatched`. Other unrecognized files remain live and are
reported as `unmatched_live_files`; `--strict-unmatched` aborts before
conversion when those files exist. A parameter filename that identifies an
orthogroup outside the supplied catalog is likewise unmatched, rather than
being hidden in the shared count. If query inputs were
removed after their outputs were created, list the missing family IDs one per
line and pass `--family-id-file`.

The command does not edit `gg_common_params.sh`. Set
`GG_COMMON_GENE_FAMILY_OUTPUT_STORAGE=zip` before resubmitting converted
families. A rerun in `files`/`raw` mode remains readable, but its new outputs
stay as ordinary files and GeneGalleon prints a mode-mismatch warning.

For orthogroup output, use the selected gene-count table as a read-only family
catalog:

```bash
bash workflow/gg_gene_family_archive.sh convert-storage \
  --root workspace/output/orthogroup \
  --mode orthogroup \
  --genecount workspace/output/orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.selected.tsv \
  --to zip
```

`--query-dir` unambiguously selects query2family mode and `--genecount`
selects orthogroup mode, so `--mode` can be omitted in these examples. The
first ZIP write records `store.json` with the mode, current catalog count and
family-ID digest, compression settings, and catalog source paths. Commands
against an existing ZIP store then infer the mode and reject an explicit
conflicting value. Adding query input files updates the catalog count and
digest without invalidating older shards.

Large conversions, repairs, and finalizations emit a flushed `progress` line
immediately, at each shard or subdirectory transition, and every 30 seconds
while a ZIP operation is still running. Direct final-ZIP writes report
`active_subdirs`, aggregate
`active_zip_bytes`, and the most recently updated `current_subdir` and
`current_zip_bytes`; completed ZIP writers waiting for index commit are not
counted as active. The mandatory post-write CRC read uses
`phase=verifying-final-zip` with completed/total member and logical-byte
counts, so a large final ZIP does not appear stalled after its size stops
growing. The final whole-store verification and the standalone `verify`
command report completed/total ZIP, member, and logical-byte counts under
`phase=verifying`. Finalization reports `finalized_subdirs` and
`total_subdirs`. Interrupted conversions use the explicit
`phase=repairing-index` phase with verified ZIP/member/byte counts instead of
remaining at `phase=starting`. Each line includes elapsed seconds and the
latest phase/counts. Use `--progress-interval 10` for more frequent heartbeats
or `0` for transition lines only. The interval must be finite and between
`0` and `threading.TIMEOUT_MAX - 1` seconds, inclusive. Fractional seconds
are allowed. The upper bound reserves one second for the heartbeat thread
to stop. Conversion writes its current phase, heartbeat, completed
subdirectories, and committed counts into the durable conversion marker.

Compression and bounded parallel writing can also be selected per conversion:

```bash
bash workflow/gg_gene_family_archive.sh convert-storage \
  --root workspace/output/orthogroup \
  --genecount workspace/output/orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.selected.tsv \
  --to zip \
  --compression adaptive \
  --compression-level 1 \
  --workers 2
```

The command reads but never modifies `workspace/output/orthofinder/`.
Progress-summary wrappers likewise write their alignment-statistics-augmented copy to the
summary output directory; `orthogroup_output_summary.py` accepts
`--updated-genecount-out` for callers that need an explicit destination and
otherwise writes beside `--out`, never beside the input gene-count table.

Stores created by the first experimental ZIP implementation can be moved out
of the hidden mixed `.gg_archives/` layout without changing their logical
contents. Stop every job using the output root, then run:

```bash
bash workflow/gg_gene_family_archive.sh migrate-layout \
  --root workspace/output/orthogroup

bash workflow/gg_gene_family_archive.sh finalize \
  --root workspace/output/orthogroup \
  --mode orthogroup \
  --genecount workspace/output/orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.selected.tsv
```

The migration moves ZIP payload into visible `archives/`, moves internal
metadata into `.gg_store/`, rebuilds indexes from verified manifests, and
writes the user-facing README and status table. `finalize` then creates the
single `<subdirectory>.zip` files.

To restore the current logical view to ordinary files, first inspect the
uncompressed byte and file counts and then run the conversion:

```bash
bash workflow/gg_gene_family_archive.sh convert-storage \
  --root workspace/output/query2family \
  --to raw \
  --dry-run

bash workflow/gg_gene_family_archive.sh convert-storage \
  --root workspace/output/query2family \
  --to raw
```

ZIP-to-raw conversion materializes and verifies every non-deleted logical
artifact before removing ZIP payload. Tombstones become absence and live
overrides remain authoritative. Bounded family-state and lock metadata remain
by default; add `--pure-raw` only when an exact pre-ZIP physical layout is
required and discarding that control metadata, `README_GENE_FAMILY_OUTPUTS.txt`,
and `ARCHIVE_STATUS.tsv` is acceptable. The preflight
estimate rounds each restored file to the filesystem allocation-block size and
includes missing output directories. Filesystem-wide free-space and inode
values can still exceed a Shirokane user or project quota, so compare the
reported `raw_materialize_allocated_bytes` and `raw_peak_new_files` with the
applicable quota before a large conversion. `--available-bytes` applies to
ZIP-to-raw as well as raw-to-ZIP conversion; a quota shortfall is rejected
before a resumable conversion marker or raw output is created.

Raw-to-ZIP dry-runs report `raw_zip_peak_new_bytes`, including concurrent
writer and possible compression-expansion overhead. Pass the applicable quota
remainder with `--available-bytes`; conversion then uses the smaller of that
value and filesystem free space.

Subdirectories above `--large-zip-warning-bytes` are identified before
conversion. `--max-final-zip-bytes` can retain meaningful
`archives/<subdir>/<subdir>.part-N.zip` files instead of consolidating an
oversized `<subdir>.zip`. The default limit is 0 (unlimited).
Applying a positive limit to an already ZIP-backed store also splits an older
oversized final ZIP into the readable part names.

For complete existing projects, use the workspace-level command documented in
`docs/workspace-storage-management.md`; it audits all gene-family and
species-tree targets before changing any of them and writes JSON/TSV receipts.

Both directions write `storage-conversion.pending`. A stopped conversion is
resumed automatically by running the same command again. Add `--resume` when
you want the command to require an existing matching interrupted conversion;
it fails instead of silently starting a new conversion when no marker exists.
Before resuming raw-to-ZIP, GeneGalleon removes partial shards and rebuilds the
authoritative indexes from committed manifests, verifying CRC and SHA-256 in
one read pass and making shard/index crash windows recoverable.
`gg_gene_evolution` and progress
summary refuse to start while the marker remains. Stop old array jobs before
conversion; writers from code predating this lock protocol cannot be prevented
from creating new live files, although signature checks keep such files from
being deleted.

To inspect the current physical/logical counts independently:

```bash
bash workflow/gg_gene_family_archive.sh storage-status \
  --root workspace/output/query2family \
  --query-dir workspace/input/query_gene
```

The status distinguishes `zip_files`, bounded GeneGalleon
`metadata_files`, and their managed total in `physical_store_files`.
Intentional common files are counted separately as `shared_raw_files` and
`shared_raw_bytes`, while `unmatched_live_files` is reserved for files that
need review.

To inspect only the resumable marker and archive format without reading the
family catalog:

```bash
bash workflow/gg_gene_family_archive.sh conversion-status \
  --root workspace/output/query2family
```

After upgrading a project and stopping all old/new gene-family jobs, remove
obsolete lock files created by the former 256-way layout:

```bash
bash workflow/gg_gene_family_archive.sh optimize-metadata \
  --root workspace/output/query2family
```

To compact existing shards explicitly:

```bash
bash workflow/gg_gene_family_archive.sh compact \
  --root workspace/output/query2family \
  --mode query2family
```

Logical deletion uses a tombstone log; it is automatically reduced to the
latest record per path after it reaches its rotation threshold. To physically
rewrite shards so tombstoned members and archived versions hidden by live
overrides no longer occupy space, use the irreversible maintenance command:

```bash
bash workflow/gg_gene_family_archive.sh purge \
  --root workspace/output/query2family \
  --mode query2family \
  --query-dir workspace/input/query_gene
```

`purge --drop-unlisted` additionally removes archived members and family-state
records for query inputs no longer present (or orthogroups absent from the
specified gene-count table). Run `verify` and keep a backup before purge.

To produce a normal directory containing only the current logical versions
(live overrides applied and tombstoned files omitted), use `export-current`.
This is the safe form to transfer for ordinary Finder/Archive Utility use when
the store has replacements or deletions:

```bash
bash workflow/gg_gene_family_archive.sh export-current \
  --root workspace/output/query2family \
  --destination-root ../query2family-current
```

The export destination must not exist or must be empty. This prevents files
deleted from the logical store from surviving in a reused export directory.

Directly deleting a live override with `rm` is ambiguous: GeneGalleon will
then expose an older archived version if one exists. Use the managed `delete`
command when logical deletion is intended.

## How to read `tree_plot`

Tip labels condense repeated species prefixes and remove a redundant 1KP
species suffix while retaining the scaffold and sample identifiers.
`stat_branch2tree_plot.r --tip_label_table=PATH` can also display explicit
labels for reference accessions. Supply a tab-separated table with the header
`tip_id	display_label` and one row per tip to override. Use the exact
analysis ID in `tip_id`. The tree, panel joins, and result tables continue
to use that ID. When display labels collide, the original IDs are printed.

Column widths are physical minima in millimetres. Each column reserves its data
panel plus axes, legends, and margins; the PDF width is their sum. At the
default figure height, adding or omitting a column does not resize the
remaining columns. Text columns follow
rendered glyph widths, expression heatmaps set their data-panel width from the
number of samples and tree tips so each tile is square, other heatmaps reserve
at least 4 mm per group, and selected
site columns reserve at least 3 mm per site. Trees default to a 60 mm data panel;
domain, alignment, and neighboring-gene panels default to 22.5 mm; structure
panels default to 23 mm, without intron-number labels. Promoter motif panels follow the protein-domain width
(22.5 mm even when the domain panel is absent). Full alignments reserve at least 0.15 mm per
aligned position. Very wide plots retain their size; select fewer panels when
a smaller page is needed.

For direct calls to `stat_branch2tree_plot.r`, use
`--panel_widths_mm=tree:80,domain:60` to increase minimum data-panel widths.
The workflow records the layout version so existing plots are regenerated on
the next enabled tree-plot run. Keys match column-name prefixes; absent optional columns add no width. A
requested width below the content minimum never shrinks it. A wider requested
expression-heatmap width increases the figure height to keep its tiles square.
For selected internal branches, append a posterior table to an amino-acid
site panel, for example:

```text
--panel12=site_state,aa_sites,78:176,protein_alignment.fa,Amino acid sites,posterior.tsv
--panel12=amino_acid_site,1,78:176,codon_alignment.fa,posterior.tsv
```

The tab-separated table has columns `branch_id`, `site`, `amino_acid`, and
`posterior`. Use the internal IDs from `stat_branch` after matching the
ancestral reconstruction nodes to the plotted topology. Site numbers are
one-based columns of the same amino-acid alignment as the panel. Include all
20 canonical states per displayed branch and site, including zeros. The
probabilities should sum to one apart from rounding. Pies render in the
panel's site order immediately to the right of the corresponding node. They
match the branching-event marker's diameter and share the residue palette of
the tip cells. Supply posterior rows for every inferred internal node to
annotate the full tree. Nodes without posterior rows retain their branching
event marker. Tree branch labels can show bootstrap support alongside the pies.

The former
`--width` (inches) and nonempty `--rel_widths` options are rejected with a
migration message. HGT uses `hgt_summary_tree_width_mm` (default 60), replacing
`hgt_summary_tree_plot_width`; direct HGT core calls use `hgt_tree_width_mm`.


`tree_plot` is generated from `stat_branch/*.tsv` and summarizes many
gene-family attributes around the inferred tree. In the current default
GeneGalleon configuration, the panel order is:

1. gene tree
2. expression heatmap
3. expression point plot
4. cluster-membership panel
5. local synteny panel
6. tip labels
7. combined cdskit localization (targeting and peroxisome probabilities)
8. transmembrane-domain summary
9. intron-count panel
10. CDS/UTR and intron structure panel
11. protein-domain panel from RPS-BLAST
12. alignment panel
13. promoter-motif panel from FIMO
14. MEME motif summary
15. ortholog-context panel
16. triangular syntenic-similarity heatmap (when neighborhood input is available)
17. triangular promoter cis-element similarity heatmap (when FIMO and promoter FASTA are available)
18. triangular amino-acid sequence-identity heatmap (when the analysis alignment is available)

Practical interpretation:

- the leftmost tree is the anchor and carries the branch length, support, and
  branch-color settings chosen by `treevis_*` parameters,
- expression, cluster, and synteny panels help interpret lineage-specific
  expansions or expression shifts,
- structural panels summarize domains, introns, signal peptides, and membrane
  predictions on the same row order as the tree tips,
- the alignment panel uses amino-acid columns in protein mode and nucleotide
  columns in CDS mode. Domain hits are projected through the retained columns
  in the CDSKIT keep/trim log. If an exact column map is unavailable for a changed
  alignment, for example after `cdskit hammer` removes additional CDS columns,
  the affected rows show alignment coverage without domain colors,
- if an upstream analysis was disabled, or the corresponding inputs were not
  available, the associated panel may be blank or minimally populated.

HGT-mode tree plots add an `HGT evidence` heatmap for the `hgt_` tip columns.
Those columns use column-relative display scaling: each column is divided by
its maximum measured leaf value, so the displayed colorbar is fixed to 0--1.
This is a visualization normalization, not a probability or composite HGT
score. In particular, `Cand` remains the candidate-branch count in the TSV;
only its PDF color is shown relative to that orthogroup's maximum.

Missing intron observations (including imputed-only states) remain blank in
`intron_supported` and the tip heatmap, not `False`/0. Missing best-hit annotations
are not counted as annotated genes. Domain comparisons require usable domain
assignments on both sides; an unresolved domain is NA, not a mismatch. Ambiguous
taxonomy-name matches are left unresolved rather than choosing the first taxid.
Serialized lineage fields retain repeated named ranks, including nested clades.

The HGT output directory also contains `README.md`, generated from the output
schema. It documents every column in `hgt_branch_candidates.tsv`,
`hgt_gene_candidates.tsv`, and `hgt_orthogroup_summary.tsv`, including the
meaning of blank values and the relationship between branch-, gene-, and
orthogroup-level rows.

The HGT candidate tables also expose taxonomy-flow filtering fields. The gene
table has one `recipient_<rank>` and `donor_<rank>` value for every standard
NCBI rank available in the output schema (for example `domain`, `kingdom`,
`phylum`, `class`, `order`, `family`, `genus`, and `species`). The branch and
orthogroup tables have semicolon-separated lists for the same ranks because one
row can contain multiple genes. `recipient_taxonomy` and `donor_taxonomy` also
retain every named rank returned by the taxonomy database, including
intermediate or database-specific ranks that do not have a dedicated stable
column. A blank means that the requested rank could not be resolved, not that
the candidate belongs to no such taxon. `donor_<rank>` is the best-hit lineage
used as a donor proxy and is not a confirmed donor assignment.

The branch table additionally contains `representative_*` columns. For each
candidate branch, GeneGalleon selects one gene annotation by the most frequent
exact best-hit combination (`accession`, `organism`, and `taxid`); ties are
resolved by annotation completeness and then by gene ID. These fields are a
traceable convenience summary for branch-level inspection, not a replacement
for the full per-gene annotation diversity in `hgt_gene_candidates.tsv`.

When `run_hgt_summary_plots=1`, the HGT `plots` directory also contains
`hgt_transfer_tree.pdf` and `hgt_transfer_edges.tsv`. The plot parses
GeneRax's `Y@donor@recipient` transfer annotation, aggregates candidate rows
into directed donor/source-to-recipient/target edges, and draws arrowheads
toward the recipient. Link width scales with the number of branch-level
HGT events in that pair; it is an event count, not a confidence score. The TSV
retains every parseable pair and marks whether it matched the selected species
tree and whether it was included in the PDF. Ordinary arrows use one blue color;
arrows entering trait-highlighted recipients use the trait color. Endpoint-node
distance does not determine arrow color, and no distance colorbar is shown.
Shallow curves connect endpoints directly; distant links are drawn last.
Connections attach to the midpoint of the incoming horizontal species branch,
not the labelled node. Midpoints are display conventions, not inferred event
times. Root endpoints use a dashed display-only stem; zero-length branches
coincide with their nodes. Ranking retains endpoint-node path distance
as a lineage-separation proxy, independent of these drawing positions.
Each direction has a complete arrow with constant shaft width; reciprocal
directions use separate curves. Each arrow's width encodes that direction's
event count from donor to recipient. Arrows use alpha `0.55` by default;
`hgt_summary_transfer_arrow_alpha` sets opacity from `0` to `1` for summary and
trait-focused figures. All available internal branch names appear directly above
their incoming branch midpoints, including branches without displayed HGT.
Species names appear to the right of terminal branches. Every text element in
the transfer-tree PDF, including titles and legends, uses 8 pt.
When `input/species_trait/species_trait.tsv` exists, numeric/binary traits are
shown as aligned tip-only columns. Binary values use orange (1) and gray (0);
numeric columns use a separate within-column color range and print their values.
Unknown or unmatched species are NA, not zero. No ancestral states are inferred.
The first column identifies species; space/underscore aliases are supported,
but duplicate identifiers are rejected. The shared trait schema and observation
metadata contract applies; declared text/category columns are not plotted.
Use `hgt_summary_species_trait=none` to disable, or specify an explicit TSV path.
After the initial ranked selection, existing reverse directions are included
with `selection_reason=reciprocal`; this can exceed the directional limit but
does not add connections. The TSV retains separate directional rows, and the
PDF footer distinguishes directional rows from drawn connections.
The default PDF selects up to 200 mapped edges by alternating count and distance
rankings; set `hgt_summary_transfer_tree_max_edges=0` to draw all mapped
edges (which may become visually dense). `hgt_summary_species_tree=auto`
searches the standard workspace species-tree outputs, while an explicit Newick
path can be supplied when a different tree should be used.

The edge TSV adds `phylogenetic_distance`, `distance_metric`, and
`selection_reason` (`count`, `distance`, `all`, `reciprocal`, or `not_displayed`). Distance
uses the sum of branch lengths between labelled nodes when every non-root
branch has a finite nonnegative length and at least one is positive. Otherwise
the entire tree uses the number of edges (`topology_edges`). This is a tree
distance, not elapsed transfer time or a biological importance score.
Unmapped pairs have missing distances. Selection alternates descending event
count and descending distance lists, skipping already selected pairs; ties use
the other quantity and then endpoint names. `display_rank` records selection
order (zero when hidden). Width is `max(0.35, 5 * count / maximum_count)` points,
using all parsed pairs for the maximum. The visibility floor keeps rare distant
events visible; counts below that floor share a width. The legend gives actual counts.

Numeric internal branch names are preserved exactly, including leading zeros;
duplicate species-tree labels (also space/underscore aliases) are errors.
Transfers with coincident branch anchors use a small display-only loop instead
of an invisible zero-length connection. Self-transfers retain one directional
arrow and one event count; no ancestor/descendant or self-transfer filtering is
applied. Plot provenance includes the plotting code and shared tree reader.

For an HGT output directory made by an older run, the same fields can be added
without rerunning candidate scoring with
`workflow/support/add_hgt_taxonomy_columns.py`. Supply the three TSV paths and
`--taxonomy_dbfile`; the utility prepares all three temporary files first,
then atomically replaces each individual file. The three replacements are not
a single filesystem transaction; retain a backup when migrating valuable outputs.

The `localization` panel shows current CDSKIT multilabel scores as a heatmap,
with one column per compartment and a common 0–1 color scale. Each score is
shown independently, and missing values are gray. The heatmap uses one raster
cell per tip and compartment while keeping text and tree branches in vector
form.

For legacy CDSKIT output, the panel combines two adjacent square bars per tip:
targeting probabilities on the left and independent peroxisome probability on
the right. The gap is 40% of one square's width. Both use a 0-1 scale; the
peroxisome probability is never added to the targeting stack. Colors and a
single graphical legend identify the predictions. Missing values remain blank;
if only one prediction type is available, the panel displays that type alone.
Legacy direct `signal_peptide` and `peroxisome` panels remain available.
The square bars follow physical tip-row height; the shared legend reserves
side space without separating the bars or stretching their data widths.
Narrow annotation columns (including `Intron number`, `TM`, `Peroxisome probability`, and categorical
markers) rotate their x-axis titles by 90 degrees. Multi-line titles become
a single vertical line; numerical tick labels remain horizontal.

Protein-domain and promoter-motif graphical legends use the same rule: rank
by plotted hit occurrence count, with alphabetical ties, and retain the largest
high-frequency prefix that fits the column in at most six rows. Domain counts
are taken before overlapping hits are split into rectangles; motif counts
are taken before links are expanded into polygons. Only graphical keys are
omitted: all hits, colors, and source tables remain unchanged. The log reports
how many keys were shown and omitted.

The closest-gene column stacks its axis label one word per line and italicizes
only the species name (for example, *Arabidopsis thaliana*).

The **Query** marker column uses black tiles for best hits and pale gray tiles
for other tips. Its axis label reads `Query best hit` vertically,
without a graphical legend. Each marker is square, with width computed from
the physical tip-row height, as for the localization bars.

The **Branching event** legend uses full event names: Duplication (D),
Speciation (S), Transfer (H), and Retrotransposition (R).

The **Neighboring genes** similarity search includes up to 20 genes on each
side of each focal gene (`synteny_search_window=20`), while the plot
displays only five on each side (`treevis_synteny_window=5`). The search window
controls the full synteny TSV and its downstream summary statistics; the display
window only limits the plot. Changing the search window invalidates the synteny
artifact so it is regenerated on the next enabled summary/tree-plot run.
Keep `run_summary=1` when changing the search window: the regenerated synteny
table also invalidates summary statistics, and a plot-only run refuses to use
the stale summary. Changing only the display window does not rerun the search.
Missing species sequences, gene-cache preparation errors, empty gene information,
and unmatched focal genes stop this stage. A successful empty synteny table then
means the located focal genes have no neighbors within the requested window.

The **Neighboring genes** column includes a graphical legend underneath:
black dots mark focal genes, pale gray dots mark other recorded neighbors,
colored dots mark selected members of similarity groups shared across tips,
and matching colored lines connect members on the same upstream/downstream
side. Colors identify groups within the plot; they do not encode E-values. These
similarity groups are connected components of accepted search hits, so two
members can be connected indirectly rather than by a qualifying pairwise hit.
Colors are allocated only to groups actually drawn after filtering to the
display window and plotted tips and retaining groups shared across tips.
Groups outside that selection do not consume palette colors.
Repeated members of a group on one side of a tip are represented by the nearest
member. Blank positions have no recorded neighbor.
The title-free legend labels the colored marker `Same gene family` and reports
the similarity search E-value cutoff in parentheses, using the value stored in the
synteny TSV's `evalue_cutoff` column, including the effective value when
`query_blast_evalue=auto`. Older tables without this metadata display
`E-value cutoff: unavailable`; regenerate the synteny input to record it.

Enable the **Syntenic similarity** triangle with `treevis_synteny_similarity=1`.
Its fixed width is 15 mm
(`treevis_synteny_similarity_width_mm`), added to the PDF width so existing
columns are not squeezed. It uses viridis on a fixed 0–1 scale without cell
numbers. Each cell compares a pair of tips; its vertical position is their
midpoint, and its horizontal position is proportional to their separation in
the displayed tip order, as in a rotated triangular distance matrix.

Similarity is the Jaccard index of the observed neighboring homology-group
sets: shared groups divided by their union. The calculation uses
`synteny_search_window` genes per side (default 20), independently of the
five-gene neighboring-gene display, and the axis label states this window.
Repeated copies of a group count once; gene order and orientation do not enter
this score. Missing neighbors at chromosome ends or without sequence data
contribute no observations, so incomplete annotations can affect comparability.
Pairs involving a tip with no usable neighborhood are gray, not zero.
The panel is omitted if the input is missing/empty or fewer than two plotted
tips have usable neighborhoods. Set `treevis_synteny_similarity=0` to hide it.

The **Sequence identity** triangle uses the trimmed analysis alignment, without
running an additional search or substituting unaligned sequences. It reports
the fraction of matching positions among sites where both sequences contain
one of the 20 standard amino acids. CDS input is translated codon by codon
using `genetic_code`; protein input is used directly. CDS alignment length must
be divisible by three. Gap-containing/ambiguous codons, gaps, ambiguous amino
acids, and stops are excluded pairwise. Missing sequences or
pairs with no comparable sites are gray. Very few comparable sites can still
produce a high identity; this is identity, not alignment coverage. Unequal
sequence lengths or duplicate FASTA IDs are rejected.

The **Promoter cis similarity** triangle compares unique FIMO `motif_id` sets
passing `fimo_qvalue` (inclusive), using their Jaccard index. Repeated hits,
position, strand, and motif order do not affect this score. Promoter FASTA
identifies which tips were scanned: an empty set versus a nonempty set scores
zero, whereas two empty sets or an unavailable promoter yield gray (undefined).
FIMO must provide q-values; p-values are not substituted. Missing either input
omits this column. The axis label states the q-value threshold.
Missing, nonnumeric, or out-of-range q-values in hit rows are errors, not
evidence of no hits. Motif and synteny-group IDs are retained as exact strings,
including numeric-looking IDs with leading zeroes.

Enable the sequence identity triangle with `treevis_sequence_similarity=1`.
Promoter cis similarity is enabled by default (`treevis_cis_similarity=1`).
Each adds 15 mm to the PDF, controlled by `treevis_sequence_similarity_width_mm`
and `treevis_cis_similarity_width_mm`. Like syntenic similarity, they use
viridis from 0 to 1 and no cell numbers. When enabled and available, the order
after ortholog is synteny, promoter cis similarity, then amino-acid sequence identity.
An 8 mm label column appears immediately before the first available triangle,
showing each tip as `...` plus the literal last three characters of its gene ID.
It appears only once, even when several triangles are shown, and follows the
same tip order as the tree. The triangles retain their individual 15 mm widths.
Suffixes can repeat (and may include transcript suffixes such as `0.1`); use
the full tip labels on the same rows to distinguish them.

`stat.branch.tsv` is the master table that collects per-branch and per-tip
annotations for plotting. `stat.tree.tsv` is the paired tree-level summary.
Its `original_num_site` and `cleaned_num_site` fields are the alignment-column
counts before and after site trimming, respectively. The corresponding
`original_num_seq`, `original_len_*`, `cleaned_num_seq`, and `cleaned_len_*`
fields likewise summarize the untrimmed and trimmed analysis alignments.
See [Example Plots](example-plots.md) for a compact generated tree-plot
example from the bundled quick-start data.

## Gene-family progress summaries

GeneGalleon provides a built-in summary wrapper for orthogroup and
query2family runs, plus transcriptome-scale runs:

```bash
cd workflow
bash gg_progress_summary_entrypoint.sh
```

When the corresponding inputs and output directories exist, this writes
(overwriting the previous aggregate tables):

- `workspace/orthogroup_summary.tsv`
- `workspace/query2family_summary.tsv`
- `workspace/transcriptome_assembly_summary.tsv`

The orthogroup run also writes
`workspace/orthogroup_genecount.alignment_stats.tsv`; it does not edit the
selected OrthoFinder input table. These paths are relative to the workspace
root, including when `gg_workspace_dir` relocates it.

This wrapper is not read-only: in the default ZIP storage mode it drains queued
family artifacts into archives and applies configured failed-task temporary
retention limits. Use [workflow inspection](workflow-inspection-api.md) for
read-only recorded status/contract verification, or the archive `status` command
below for storage status.

For orthogroup runs, `orthogroup_summary.tsv` is useful because:

- it adds `GG_ARRAY_TASK_ID`, which is the row index to resubmit,
- it appends cdskit-derived alignment statistics such as
  `Parsimony_informative_sites_clean`,
- it adds one `1/0` presence column per logical family-output subdirectory under
  `workspace/output/orthogroup/`.

Presence columns include live and ZIP-backed artifacts and exclude shared
folders such as `tmp` and `parameters`. A `1` means a matching filename exists;
it does not validate its contents, freshness, or scientific completion (even an
empty live file can count). A `0` can also mean the stage was disabled. Consult
logs and provenance before deciding to resubmit.

Practical reading tips:

- rows with `Parsimony_informative_sites_clean == 0` cannot produce normal
  IQ-TREE-based downstream outputs (this interpretation is
  [pending scientific review](reviews/2026-09-22-documentation-audit.md#c-scientific-interpretation-held-for-review)),
- rows with `0` in late-stage columns such as `stat_tree`, `stat_branch`, or
  `tree_plot` are the first candidates to inspect or rerun.

Transcriptome summary rows are species based rather than orthogroup based.
The wrapper also prints incomplete species IDs inferred from missing
`amalgkit_getfastq/<species>/*.safely_removed` markers.

## Query2family completion audit

For query2family runs, `query2family_summary.tsv` is generated when
`workspace/output/query2family` and `workspace/input/query_gene` exist.
Rows follow the same sorted input-file order used for query2family array
tasks, so `GG_ARRAY_TASK_ID` can be used directly for resubmission.

The summary adds one `1/0` presence column per logical family-output subdirectory
under `workspace/output/query2family/`. It also appends cdskit-derived alignment
statistics when `alignment_stats_original` or `alignment_stats_cleaned` outputs are present.
See [alignment statistics](alignment-statistics.md) for the cdskit migration,
updated output names, and DNA/protein semantics.

`gg gene summary` also writes
`workspace/output/gene_summary/query2family/query2family_search_settings.tsv`
with one row per query, in the same array order. It records the search method,
DIAMOND sensitivity, requested and effective E-value, maximum query length
used for automatic E-values, cutoff table, minimum joint query coverage and
hit cap. The settings come from the saved search and FASTA-generation
provenance. For older searches, the effective value is reconstructed only
when the recorded fixed value or the matching original query FASTA is
available. Unavailable settings are `NA`; `evalue_source` identifies how the
effective value was obtained. The report reads both raw and archived results.

For large query2family runs, inspect late-stage completion markers such as
`tree_plot`, `stat_branch`, or `stat_tree`.

Archive-aware manual status:

```bash
bash workflow/gg_gene_family_archive.sh status \
  --root workspace/output/query2family \
  --mode query2family \
  --query-dir workspace/input/query_gene
```

For task-level resubmission decisions, use `query2family_summary.tsv`; it
contains the archive-aware `tree_plot`, `stat_branch`, and `stat_tree`
completion columns together with `GG_ARRAY_TASK_ID`.

## Rerunning incomplete tasks

Once you know the task IDs:

Slurm:

```bash
sbatch --array=17,42,105 workflow/gg_gene_evolution_entrypoint.sh
```

UGE:

```bash
qsub -t 17,42,105 workflow/gg_gene_evolution_entrypoint.sh
```

Local rerun of one task:

```bash
GG_ARRAY_TASK_ID=17 GG_TASK_CPUS=4 bash workflow/gg_gene_evolution_entrypoint.sh
```

If your site prefers one submission per task rather than an explicit list-style
array, submit a short loop around the same wrapper.

See [CDS and intron structure](gene-structure-tree-plot.md) for the tree plot’s gene-structure column and coordinate modes.

Protein-domain panels (`Amino acid position (aa)`) hide intron marks by default.
Use `domain,INFILE,yes` to request them when the exon/intron panel is absent.
