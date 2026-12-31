# Optional scientific backends

Select either backend in its entrypoint or with the environment overrides below.
Use a GeneGalleon runtime with the corresponding program on PATH. Neither
backend is selected by automatic detection. A project that retains an older
editable block can use the same scoped overrides. The entrypoints supply
defaults for the new settings before applying the block and overrides.

To add both tools to an existing GeneGalleon Docker image, run

```bash
BASE_IMAGE=local/genegalleon:dev IMAGE=local/genegalleon:engines bash container/build_optional_engines.sh
export GG_CONTAINER_RUNTIME=docker GG_CONTAINER_DOCKER_IMAGE=local/genegalleon:engines
```

## MinTx coassembly

Put one reviewed [native plan](https://github.com/kfuku52/mintx/blob/main/docs/coassemble.md)
per species in `workspace/input/mintx/`. Task 1 takes the first nonhidden
`*.json` in filename order. Assign one array index per plan. Keep the plan
and its absolute container location stable. The filename stem must match the
species with spaces replaced by underscores. Use genetic code 1.

For example, save the following as `Arabidopsis_thaliana.json`. Place the
flower FASTQs under `workspace/input/mintx/reads/` and the root archive
under `workspace/input/mintx/archives/`. Replace `ERR123456` with a verified
paired-end leaf accession for this species. The two flower pairs are
technical runs of one library. The single-end root library remains separate.
Give each library a distinct `library` ID and each run a distinct `id`.

```json
{
  "schema": 1,
  "species": "Arabidopsis thaliana",
  "taxid": 3702,
  "libraries": [
    {
      "sample": "f", "tissue": "flower", "library": "flower1",
      "library_type": "bulk-rna", "taxid": 3702, "layout": "PE",
      "orientation": "unstranded", "trim": "auto", "input_bases": 0,
      "runs": [
        {"id": "F1", "taxid": 3702, "source": "fastq", "left": "reads/f1_R1.fq.gz", "right": "reads/f1_R2.fq.gz"},
        {"id": "F2", "taxid": 3702, "source": "fastq", "left": "reads/f2_R1.fq.gz", "right": "reads/f2_R2.fq.gz"}
      ]
    },
    {
      "sample": "l", "tissue": "leaf", "library": "leaf1",
      "library_type": "bulk-rna", "taxid": 3702, "layout": "PE",
      "orientation": "unstranded", "trim": "auto", "input_bases": 0,
      "runs": [
        {"id": "ERR123456", "taxid": 3702, "source": "accession"}
      ]
    },
    {
      "sample": "r", "tissue": "root", "library": "root1",
      "library_type": "bulk-rna", "taxid": 3702, "layout": "SE",
      "orientation": "unstranded", "trim": "auto", "input_bases": 0,
      "runs": [
        {"id": "R1", "taxid": 3702, "source": "sra", "left": "archives/root.sra"}
      ]
    }
  ]
}
```

For a single-end FASTQ use `source` of `fastq` with only `left`. For an
interleaved pair, use `layout` of `PE`, `left` and `"interleaved": true`. Local
paths resolve from the plan. Absolute paths must be visible in the container.
Keep the plan, reads, VDB library and reference databases outside the MinTx
output, scratch and download directories, including through links. The marker
database directory must not contain any of those writable directories.
For accessions, MinTx uses the workspace downloads cache under `mintx/`.
Downloads default to off. Enable them explicitly for the example above.
Both local commands assume 12 GB available for the task, leaving 8 GB
after the default 4 GB assembly reserve. Adjust the total for your machine.
On a cluster, use the scheduler allocation and omit the local memory setting.

```bash
GG_MEM_TOTAL_GB=12 \
GG_TRANSCRIPTOME_ASSEMBLY_METHOD=mintx \
GG_TRANSCRIPTOME_MINTX_DOWNLOAD=1 \
bash workflow/gg_transcriptome_generation_entrypoint.sh
```

SRA decoding needs `libncbi-vdb.so.3`. Set `GG_TRANSCRIPTOME_MINTX_VDB_LIBRARY`
to its trusted absolute container path or use automatic discovery in
`/usr/lib/<arch>/` and `/opt/conda/lib/`. Only the decoding process gets
`MINTX_VDB_LIBRARY`. FASTQ-only jobs leave it unset.

For a draft from reviewed Illumina bulk RNA-seq accessions, run
`python workflow/support/gg_mintx_plan.py --one-library-per-run reviewed.tsv`.
The TSV must contain exactly `run`, `scientific_name`, `taxid`,
`library_strategy` (`RNA-Seq`), `library_layout` (`paired` or `single`),
`platform` (`ILLUMINA`), `tissue`, `exclusion` and `selected`.
Use `selected=1` and `exclusion=no` for approved rows and `selected=0` for
all others. Give a single named species, its verified positive taxid and
a known tissue for each selected run. Resolve duplicate accessions across
the entire table, including excluded rows. Review the unstranded orientation
in the JSON on stdout before saving it. Group technical runs manually.

### MinTx outputs and retries

MinTx receives the original plan and task scratch. It uses `GG_TASK_CPUS`
minus `assembly_cpu_offset`. From `GG_MEM_TOTAL_GB` it reserves the larger
of `assembly_ram_offset` and `GG_MEM_TOOL_RESERVE_GB`, then caps the result
at `GG_MEM_TOOL_GB`. Leave at least one CPU and 1 GB for assembly.
It bypasses legacy acquisition, read filtering, assembly, CDSKIT
selection, BUSCO and expression stages. It retains the reads. The example
writes under `workspace/output/transcriptome_assembly/mintx/Arabidopsis_thaliana/`.

| Path | Meaning |
| --- | --- |
| `catalog/assembly/full.fa[.gz]` | Joint reference. `gzip_final_outputs` controls compression. |
| `catalog/` | Native run, summary, receipts and `--quant` per-library QC. Keep the whole directory. |
| `models/representatives.cds.fa` | Initial representative CDS after complete fallback. |
| `models/representatives.cdna.fa` | Selected full transcripts including UTRs. |
| `models/inputs.tsv` | Pass directly to `gene_model_refinement.py plan --transcriptome-inputs`. Keep the neighboring files together. |
| `models/transcript_gene_map.tsv` | All complete coding products mapped to species-prefixed groups. `baseline=1` marks the selected product. |
| `assessment/` | Optional native marker completeness. Official BUSCO remains unmeasured. |
| `evidence/hits.tsv.gz` and `functions/` | Optional query-bound Swiss-Prot hits and mapped functions. |
| `complete.json` | Current successful stage set and receipt hashes. Ignore older directories for disabled stages. |

Native products stay plain, including both protein sets, `isoforms.*.fa`,
`mapping.tsv`, `groups.tsv` and `counts.json`. For cross-species expression
use the [final transcript quantification route](main-stages-and-what-they-do.md#quantify-selected-transcripts)
on verified refinement outputs. `quantification_only=1` keeps that separate route.

A normal retry resumes matching interrupted coassembly. GeneGalleon hashes
the exact plan bytes it validates and checks the file again before starting
MinTx and recording the catalog. Keep the plan unchanged throughout the run.
GeneGalleon verifies local read targets and digests and every technical run's
library assignment in both native provenance files. A failed or skipped
technical run invalidates the catalog. Nested records must keep each library
and its technical runs together. Reported library type, orientation, trimming,
planned input bases, layout, sources and mate paths must match the plan.
For an accession, MinTx can resolve ENA or DDBJ FASTQs in its verified
provider cache. GeneGalleon checks the run directory and the expected mate
filenames against the approved layout. Each accession resolved to local SRA needs a
distinct, nonempty archive in the recorded cache. A manifest can list
membership alone. When both receipts give an archive path for a run,
the paths must agree. Hard links to another run's archive do not count
as separate inputs. Each library needs a completed quantification fit
and transcript and group abundance tables under `catalog/quant/`. If
`run.json` repeats library results, GeneGalleon checks them by library ID
against the plan and `summary.json`. Order can differ. A pending fit or
conflicting counts or table assignments block publication and replay.
Measured zero abundance is valid. Input counts alone
and rows marked unmeasured are insufficient. GeneGalleon checks group
membership, fallback selections, coding intervals, translations and all
six FASTAs before publishing
refinement inputs. Groups without a complete member remain in the native
tables only. Restore a damaged catalog or start in a fresh workspace.

After a successful catalog, `mintx_mode=postprocess` forces new
products and any configured assessments without opening reads or downloading.
Allow space beside the catalog for one temporary recovery copy while native
postprocessing runs. If a command changes the catalog, GeneGalleon restores
the verified files, keeps the changed copy under `.damaged-*` and stops.
Both backends check native output hashes before and after validation.
If files change during a rebuild, the stage fails and restores the prior
generation. Keep personal files outside stage directories. Both backends
stop before replacing a directory containing untracked files. If an unrelated
`complete.json` is present, choose a clean output location. A completion
record is valid only together with its referenced receipts and files.

For example, place local MinTx databases and the native Swiss-Prot term
mapping in `workspace/input/reference/` and run the following with the
appropriate lineage and source.

```bash
GG_MEM_TOTAL_GB=12 \
GG_TRANSCRIPTOME_ASSEMBLY_METHOD=mintx \
GG_TRANSCRIPTOME_MINTX_MODE=postprocess \
GG_TRANSCRIPTOME_MINTX_DB_DIR=/workspace/input/reference/markers \
GG_TRANSCRIPTOME_MINTX_LINEAGE=embryophyta_odb12 \
GG_TRANSCRIPTOME_MINTX_SWISSPROT_FASTA=/workspace/input/reference/uniprot_sprot.fasta.gz \
GG_TRANSCRIPTOME_MINTX_MAPPING=/workspace/input/reference/terms.tsv \
GG_TRANSCRIPTOME_MINTX_SOURCE=Swiss-Prot \
bash workflow/gg_transcriptome_generation_entrypoint.sh
```

Omit both marker settings to leave completeness unmeasured. Omit the FASTA
and mapping to leave annotation unmeasured. Swiss-Prot auto-download is disabled.
Measured zero complete markers and zero hits are valid. Failed or partial
marker counts and unmeasured annotations cannot satisfy a configured stage.
GeneGalleon checks marker totals against the reported classes and the mapped
query count against distinct transcripts with terms in `functions/`.
Keep the marker database, Swiss-Prot FASTA and term mapping unchanged
while MinTx runs. GeneGalleon checks each reference again before recording
its stage and before declaring the species complete. Each receipt must match
the requested lineage, annotation source and reference files. If a reference
changes, restore it or finish the update, then retry with the verified catalog.
Progress reporting checks the configured references, receipts and outputs.
Every derived stage must refer to the active catalog. Products must match
its summary and every library must quantify all groups in `models/groups.tsv`,
including groups without a complete coding member. Functions must refer to
the current Swiss-Prot evidence. Restoring individual stages from different
runs can leave a species incomplete. Use `postprocess` to regenerate them.
If a reference is a symbolic link, keep it pointed at the recorded target.
Changing the target invalidates that stage. A pending native result cannot
count as complete even if the file hashes match.
Keep the plan and catalog at their recorded absolute locations. A relative
path to the same location works. Moving the catalog or copying the plan
to another directory makes the species incomplete until the original paths
are restored. With both legacy and MinTx input layouts, set
`GG_PROGRESS_SUMMARY_MODE_TRANSCRIPTOME_ASSEMBLY=mintx` to report the MinTx array.

## aioi reconciliation

Start with the normal gene-family inputs and a rooted binary species tree
under `workspace/output/species_tree/species_tree_summary/`. Use the default
profile and leave `run_generax=0`. Selecting aioi enables DTLX directly.

Use a clean output directory for the selected mode. On the first run,
`workspace/output/orthogroup/` or `workspace/output/query2family/` and the
corresponding `workspace/output/aioi/<mode>/` must be empty or absent.
Both backends check ownership under the same lock before writing family
outputs. An aioi run reserves the directory with `.gg_aioi.json`. Keep this
marker and the original paths for retries, including after a failed first run.
Use a separate workspace for GeneRax. Keep query files and species maps
outside both output directories.

```bash
GG_GENE_EVOLUTION_RECONCILIATION_BACKEND=aioi \
GG_GENE_EVOLUTION_AIOI_SUPPORT_DRAWS=256 \
GG_GENE_EVOLUTION_AIOI_SUPPORT_SEED=19 \
bash workflow/gg_gene_evolution_entrypoint.sh
```

In branch tables, unnamed internal nodes receive unique `gg_internal_<branch_id>`
labels for plotting. The observed tree and original gene IDs are unchanged.

The core uses the IQ-TREE ML tree and matching trimmed alignment after any
orthogroup extraction. The shared species parser, regular expression or
mapping TSV must map each alignment ID to an exact species tip. Keep these
source files outside the family’s native output directory. GeneGalleon
checks the source tree across pruning and copies the verified pruned tree
under the pruning lock. Reconciliation rooting also checks the species map
digest before and after NWKIT and again at inference. If either input changes
or another job replaces the shared tree, restore the intended selection and retry.

Defaults are DNA `GTR+R4` for CDS and amino acid `LG+R4` for protein. An amino acid
model on CDS uses translated sequences. GeneGalleon verifies the alignment
from MAFFT through any MaxAlign and trimming steps, including cached outputs.
IQ-TREE must receive the verified sequences. Before inference, GeneGalleon
checks the prepared alignment and initial tree against their producer digests.
If either changes, restore the intended inputs and retry. The requested model
goes directly to aioi. Native errors stop the task. Inference receives the task CPUs,
tool memory budget and a fixed inference seed of 0.

| `aioi_rooting` | Inference | Support |
| --- | --- | --- |
| `all`, or `auto` with the default `tree_rooting_method=mad` | Search all roots | Mixed roots |
| `fixed`, or `auto` with `reconciliation`, `midpoint` or `md` | Keep the NWKIT root | Fixed root |

Native aioi MAD is incompatible with the memory limit.
`aioi_gzip` follows `GG_COMMON_GZIP_FINAL_OUTPUTS` by default.
For `query2family` with `run_orthogroup_extraction=1`, keep `run_tree_root=1`
unless the initial root is already verified. Extraction uses that root or
the reconciliation candidates to select genes before any aioi root search.
GeneGalleon checks the candidate file against the rooting receipt, including
when it reuses a cached root. Keep the query, converted FASTA and BLAST table
unchanged from conversion through family completion. GeneGalleon checks their
digests for new searches and cached results. If a query changes, rerun
conversion and search with the intended input before selecting the clade.
Orthogroup mode and queries with extraction off keep the full family,
even when a previous extraction is on disk. The alignment panel uses the
active alignments for G. The aioi plot omits historical MEME XML because
the workflow cannot verify which genes produced those motif measurements.

Look under `workspace/output/aioi/<query2family-or-orthogroup>/<family>/`.
Keep these files at the same absolute paths outside the family ZIP store.
The fit and history manifest is `artifact_provenance/<family>.aioi.json`
under the usual family output root. The default `artifact_stale_policy=stop`
preserves the previous fit if inputs, rooting or compression change. Use
`artifact_stale_policy=rebuild` to authorize regeneration. A change to the
aioi workflow implementation or NWKIT identity also requires a new fit.
Keep the original inputs unchanged throughout replay. GeneGalleon records
the verified fit and history before sampling support. If sampling fails
or the worker stops, retry with the same fit settings. You can change
the support seed or draws without repeating the search.
The family remains incomplete until all requested stages succeed.

- `fit/` holds the replay inputs including `mapping.tsv` with header
  `gene<TAB>species`, `fit.run.json[.gz]` and `fit.gene_tree.nwk[.gz]`.
  The latter is the optimized observed rooted tree G with branch lengths.
  Downstream tree stages use G, decompressed as `observed.nwk` if needed,
  and the matching species tree in `fit/species.nwk`. They use the verified
  species map when supplied and the original alignment, including CDS
  when inference used translated protein. GeneGalleon checks each staged
  copy against its source digest on both new fits and replay.
  GeneGalleon verifies the inputs, fit, history and requested support
  against the same run before downstream use and at family completion.
  It then publishes the unpruned G under
  `rooted_tree/<family>_root.nwk` in the family output directory. Genome
  evolution reads this copy from files or the family ZIP store. Its separate
  `artifact_provenance/<family>.aioi_tree.json` lets you rebuild the copy
  without repeating inference. If analysis or rendering fails, genome
  evolution sees the previous successful copy, or no tree for a new family.
  The family stays incomplete until the tree and manifest are in place.
  If publication stops, keep `.gg_store`, `.aioi-<family>.pending` and
  the temporary `.gg_archives/.aioi-publication` directory intact. The last
  directory keeps GRAMPA from copying an unaccepted tree if the state
  directory disappears, even in files mode. Restore any missing state
  from the same run. After workspace lock recovery, retry the family.
  Readers verify the run token and the tree and manifest digests, including
  archived copies. An older archive cannot replace a missing committed tree.
  If recovery reports a mismatch, preserve the journal and files for inspection.
  If NWKIT rooting runs, its initial tree is
  kept under `aioi_initial_tree/<family>_root.nwk`.
- `history/history.reconciliation.json[.gz]` preserves the native histories
  and species tree S. Read `annotations.branch_correspondence.rows` to
  distinguish `exact_descendants`, `H_only_X1` and `G_only_X1`. Consult
  `history.latent_tree.nwk[.gz]` for H and `history.events.tsv[.gz]` for
  events and donor-to-recipient transfer direction. Keep `history.completed.json`.
  GeneGalleon checks rooting declarations in files and inline trees,
  native file hashes, observed branch lengths, H and G branch coverage
  and transfer direction. A failed inference, unavailable history or failed
  fit checksum check prevents publication even when the file hashes match.
- `support/calls.support.json[.gz]` contains [native event support](https://github.com/kfuku52/aioi/blob/main/docs/dtlx_support.md)
  for D, T2 and X. This requires constant undated DTLX and at most 2048
  species nodes. Set `aioi_support_draws=0` to omit support. Changing draws
  or support seed replays a digest-verified fit without topology search.
  Both replay products must identify the saved run by absolute path, file
  digest and reconciliation state digest. For gzip runs, `saved_run_sha256`
  covers the compressed file as stored.
  The separate `support.gg.json` receipt records draws, seed and root policy.
  Check `outputs.support_sampling` and `outputs.observable_event_support` in
  the native JSON for completed draws. Sampled event counts must match
  the request. When both projections report `analytical_empty`, zero
  histories were sampled. This does not estimate a frequency of zero.
  Loss support can also be analytical while events are sampled.
  Check `complete.json` for the active results. X1 and undetected boundaries
  stay distinct from duplication, transfer and loss.

Both files and ZIP storage preserve existing GeneRax outputs and pending
archive requests when a workspace conflict prevents startup. The HGT profile,
NHX event labels, GeneRax topology UFBoot, GeneRax starting estimates and
recPhyloXML database import require GeneRax. Plot-only, statistics-only,
debug and stale-reuse modes are incompatible with this route. To date G
with RADTE, also set `run_reconciliation=1` for a separate NWKIT LCA analysis.
Only that analysis contributes LCA counts to the existing summary.
The summary of G omits the initial NWKIT rooting log and legacy gene-tree
PGLS coefficients, which lack a verified link to G. For aioi plots,
`treevis_event_method=auto` uses `species_overlap`. G has no UFBoot
estimates. Leave `treevis_support_value=auto` to hide support labels or
choose `dup_conf_score` for duplication confidence. Regression uses LCA
when `rsc_event_source=auto`. Read DTLX events from the native history.

### Reusing family results with aioi

GeneGalleon checks the provenance of inputs to inference and statistics
even when their producers are disabled. Untracked outputs require
`artifact_legacy_policy=rebuild` and an enabled producer. A manifest created
by adopting legacy files cannot verify how they were generated. Use a clean
workspace for those families. Keep protein runs separate from previous
codon analyses. Rebuild policies cannot convert codon measurements to protein
results.

- Keep `run_extract_primary_fasta=1` and `run_mafft=1` until both sequence
  files have been verified. Matching gene IDs alone cannot establish this.
- To refresh alignment tables in the family summaries, enable
  `run_alignment_stats_original` and `run_alignment_stats_cleaned`.
  Either can stay off when its table is absent or verified.
- For mapdNdS, enable both `run_mapdnds_parameter_estimation` and `run_mapdnds`
  to regenerate the model and branch estimates.
- Intron ASR and expression regressions need current result bundles.
  Rebuild with `run_asr_intron=1` or `run_expression_trait_pgls=1` as needed.
  The summary includes OU shifts only with `run_native_ou=1`, when the
  expression matrix, dated tree and model settings are checked together.
- CSUBST statistics require both a verified ancestral archive for G and
  verified branch tables. Set `run_iqtree_anc=1` and `run_csubst=1` to
  regenerate them. Use `run_csubst_scan=1` to rebuild a separate scan.
  Incomplete results stop the analysis before summary.
- When reusing a synteny table, enable `treevis_synteny=1` and either
  `run_summary=1` or `run_tree_plot=1` so the workflow checks its inputs.
- Promoter extraction must produce at least one sequence. If it produces
  none, check genome labels and available upstream sequence. A FIMO scan
  must produce a fresh table. A header with no hits is valid.
- Expression pruning must retain at least three genes. Fewer genes stop
  the aioi task with a nonzero exit status.
- Family completion requires both statistics tables and a current PDF.
  Keep `run_summary=1` and `run_tree_plot=1` on the first run.
- With `run_tree_plot=0`, only a verified existing PDF can satisfy the
  family plot check. If the plot needs regeneration, set `run_tree_plot=1`.
  A skipped render leaves the previous PDF and its arguments intact.
  Both files and ZIP storage record the failed attempt, so completion
  checks and normal archive selection ignore the old PDF until a successful retry.
