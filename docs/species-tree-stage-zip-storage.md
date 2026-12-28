# Species-Tree Stage ZIP Storage

`gg_genome_evolution` can store its high-file-count species-tree intermediates
as ordinary, visible ZIP files. ZIP mode is the default and is controlled by:

```bash
GG_COMMON_SPECIES_TREE_OUTPUT_STORAGE=zip # zip|files|raw
GG_COMMON_SPECIES_TREE_ZIP_COMPRESSION=adaptive # adaptive|deflate|store
GG_COMMON_SPECIES_TREE_ZIP_COMPRESSION_LEVEL=6 # 0-9
```

`raw` is an alias for `files`. Project-specific values may instead be set as
`species_tree_output_storage`, `species_tree_zip_compression`, and
`species_tree_zip_compression_level` in
`workflow/gg_genome_evolution_entrypoint.sh`.

When `files`/`raw` mode is selected, all managed ZIPs are materialized near the
start of `gg_genome_evolution`, after stale-input invalidation but before later
workflow validation. Thus an early failure does not leave an only-partly
converted files-mode workspace. ZIP mode remains demand-driven and restores
only the directory needed by the current stage.

## Managed directories

Only these direct children of `workspace/output/species_tree` are managed:

- `single_copy_cds_fasta`
- `single_copy_mafft`
- `single_copy_trimal`
- `single_copy_iqtree_pep`
- `single_copy_iqtree_dna`

In ZIP mode, a stage that has reached its archive point is represented by a
neighboring file with the same name, for example:

```text
workspace/output/species_tree/
  single_copy_iqtree_dna.zip
```

The archive contains a top-level `single_copy_iqtree_dna/` directory, so normal
macOS extraction recreates the familiar directory name. GeneGalleon restores a
managed directory immediately before a stage needs it and archives it again
after its last consumer. This limits the number of simultaneously live stage
files. Completion checks count matching entries directly from the ZIP central
directory, so a rerun with no pending work does not expand and recompress
completed archives. If the workflow fails, the exit handler tries to archive
managed raw directories only when the species-tree root exists and no
background producers are still active. A non-catchable termination such as
`SIGKILL` can leave a raw or partial directory; the next managed operation
removes its own stale partial paths and resumes from the preserved raw files.
If a recoverable interrupted operation leaves both forms, workflow-controlled
packing materializes and merges them first; an existing live file wins.

Small, externally referenced directories such as `species_tree_summary`,
`single_copy_astral_*`, `concatenated_*`, `constrained_tree`, and `mcmctree_*`
remain raw. Archiving them would save few inodes while forcing unrelated
workflows to materialize common summary files.

## Existing workspace conversion

For every command, set `--root` to the existing `workspace/output/species_tree`
directory. Managed directories and ZIPs may be absent. If the root is missing
or is not a directory, the command reports the path on standard error and exits
with status 1. It writes nothing to standard output and makes no filesystem
changes. This also applies to `convert-storage --dry-run`.

Convert all managed directories to ZIP:

```bash
bash workflow/gg_species_tree_archive.sh convert-storage \
  --root workspace/output/species_tree \
  --to zip
```

Restore them to the historical raw layout:

```bash
bash workflow/gg_species_tree_archive.sh convert-storage \
  --root workspace/output/species_tree \
  --to raw
```

Inspect or CRC-check archives:

```bash
bash workflow/gg_species_tree_archive.sh status \
  --root workspace/output/species_tree

bash workflow/gg_species_tree_archive.sh verify \
  --root workspace/output/species_tree
```

`verify` is deep by default. `--quick` validates the GeneGalleon marker and ZIP
member inventory without reading payload bytes. `convert-storage --dry-run`
reports raw/ZIP byte counts and a conservative temporary-space estimate.
`--available-bytes` supplies the applicable user/project quota remainder for
both packing and materialization. ZIP-to-raw preflight includes
allocation-block-rounded file bytes, directory overhead, and required inodes.
The option can also be supplied directly to `materialize`. A failure leaves
the source ZIP unchanged. `--progress-interval` controls JSON progress records
written to standard error during packing, materialization, and deep
verification. Both the species-tree and OrthoFinder storage CLIs accept any
finite, non-negative number of seconds (default 30). Fractions are allowed,
and `0` reports every update. Validation also applies to `convert-storage --dry-run`.

`count` prints a single integer. The other commands emit JSON by default and
also accept the common `--json` flag for command-line symmetry with the
gene-family manager.

To audit or convert gene-family and species-tree storage together, use
`workflow/gg_workspace_storage.sh` as documented in
`docs/workspace-storage-management.md`.

Add one or more `--directory NAME` options to limit any command to selected
managed directories.

## Manual edits

Before manually adding, deleting, or replacing files, restore the directory:

```bash
bash workflow/gg_species_tree_archive.sh materialize \
  --root workspace/output/species_tree \
  --directory single_copy_iqtree_dna
```

Edit the restored directory and either rerun `gg_genome_evolution` or run the
conversion command with `--to zip`. Packing refuses an ambiguous state in which
both the raw directory and its ZIP exist.

When only the ZIP exists, `materialize` renames the whole staged directory
into place. When both forms exist, it installs missing files with atomic hard
links. This requires hard-link support and the same filesystem for staging
and the destination. A live regular file wins even if it appears at the
instant of installation. A symlink, directory or special file at that name
stops recovery and stays in place.

In both cases, GeneGalleon syncs the restored raw directory before deleting
the ZIP. If installation or that sync fails, the ZIP and any files already
restored remain. Resolve the conflict or I/O error and rerun `materialize`.

Do not run a manual conversion while `gg_genome_evolution` is actively writing
the same species-tree directory. Archive-manager commands serialize with each
other, and the workflow waits for all producers in a stage before packing, but
an unrelated writer can still change a name between a check and an unlink or
recreate a raw directory just after packing finishes.

Packing requires hard-link support in the output directory. Before publication,
GeneGalleon checks the temporary ZIP's CRCs and revalidates the source inventory
and contents. For hard links with identical source signatures, this pass reads
the shared file once. It still checks every path's metadata and compares the
fresh digest with the digest recorded for each archived copy.

GeneGalleon then syncs the ZIP and publishes it atomically with a hard link.
If the ZIP name is already taken, packing leaves that entry and the raw
directory intact. After removing the temporary name, GeneGalleon checks that
the published file is the verified regular file and stays unchanged through
the directory sync before removing the raw files.

If publication or that sync fails, the raw files remain. Inspect any ZIP left
beside them before retrying. Move an unrelated or damaged ZIP aside, or run
`materialize` to merge a verified interrupted conversion as described above.
The manager leaves ZIPs without GeneGalleon archive metadata untouched.

Cleanup visits only archived names and removes only empty directories. It
checks each directory's identity and rechecks each file's identity, size and
timestamps just before unlinking it. Removing a hard link can change the
inode's change time (ctime). For each remaining archived name of that inode,
cleanup checks the expected link count and compares the file's contents with
the archived digest before rechecking its metadata.

If a source has changed or an unexpected entry keeps a directory nonempty,
packing reports an error and leaves the ZIP and remaining live entries in
place. Once writers have stopped, inspect any conflicting paths and run
`materialize` to restore missing files while keeping live edits.

Standard ZIP stores regular files, directory entries, Unix permission bits,
and modification times (timestamps outside ZIP's 1980–2107 range are clamped).
File ownership, ACLs, hard-link identity, and extended attributes are not
portable ZIP metadata and are not retained. GeneGalleon-generated files do not
normally rely on those attributes.
