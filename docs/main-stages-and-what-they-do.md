# Main Stages and What They Do

Subgenome retention and expression contrasts are available as an optional
standalone genome-evolution mode; see [Subgenome Dominance](subgenome-dominance.md).

### `gg_input_generation_entrypoint.sh`

Purpose:

- optional pre-stage to automate input preparation,
- optionally download provider files from a manifest and format into
  `workspace/output/input_generation/species_cds` and
  `workspace/output/input_generation/species_gff` and
  `workspace/output/input_generation/species_genome`,
- optionally generate `workspace/input/species_trait/species_trait.tsv` using
  target species from an auto-discovered `download_plan` manifest or `species_cds`.

Main scripts:

- `workflow/core/gg_input_generation_core.sh`
- `workflow/support/format_species_inputs.py`
- `workflow/support/generate_species_trait.py`

Notable defaults:

- when `GG_INPUT_DOWNLOAD_MANIFEST` is unset, exactly one non-empty CSV, TSV,
  or XLSX `download_plan*` file with `provider` and `id` columns is selected;
  multiple valid candidates stop the run and require an explicit manifest path,
- `run_validate_inputs=1` validates CDS naming rules, including the required
  `GENUS_SPECIES_GENEID` sequence-ID pattern, CDS/GFF species-set consistency,
  and CDS-to-GFF mapping compatibility, with species-level mapping checks
  parallelized via `validate_cds_gff_mapping.py --nthreads`,
- `run_species_busco=1` runs BUSCO on formatted CDS inputs by default,
- `run_gene_model_rescue=1` optionally adds [sparse multi-species/self-synteny gene-model rescue](gene-model-rescue.md), with five common references, nearest donors, augmented CDS/GFF and post-rescue BUSCO,
- `run_species_omark=auto` compares representative proteomes at refinement
  finalization when the runtime provides OMArk and OMAmer.
  For an existing publication use [the OMArk-only mode](gene-model-refinement.md#comparing-representative-proteomes-with-omark).
- `run_gene_model_refinement=1` optionally preserves all coding isoforms, selects conserved representatives, and adds supported existing-locus repairs/isoforms; see [refinement stages, arrays and downstream inputs](gene-model-refinement.md),
- `run_multispecies_summary=1` generates BUSCO plots and `annotation_summary.tsv` under `workspace/output/input_generation/annotation_summary/`,
- formatted outputs default to `workspace/output/input_generation/species_cds`, `workspace/output/input_generation/species_gff`, and `workspace/output/input_generation/species_genome`,
- when a species has both provided CDS and GFF inputs, CDS isoforms are grouped
  through the GFF parent/alias graph before the longest CDS per resolved gene is
  selected; `gene_grouping_mode=rescue_overlap` can rescue compatible fragmented
  models, while `strict` preserves the provider's model boundaries,
- GFF-backed grouping writes adjacent `*.gff-grouping.json` and
  `*.gff-grouping.tsv` audits and records mapped, unmapped, ambiguous, and
  coordinate-rescued counts in `gg_input_generation_species.tsv`,
- per-run metadata defaults to `workspace/output/input_generation/gg_input_generation_runs.tsv`,
  `workspace/output/input_generation/gg_input_generation_species.tsv`, and
  `workspace/output/input_generation/download_plan.resolved.tsv`,
- trait generation is opt-in (`run_generate_species_trait=0` by default),
  and writes `workspace/input/species_trait/species_trait.tsv` when enabled,
- `trait_profile=gift_starter` is available as a quick preset:
  sets `run_generate_species_trait=1` and uses `trait_databases=gift`
  when `trait_databases` is unset or `auto`,
- `trait_profile=gbif_distribution` is available as a no-login GBIF occurrence
  preset: sets `run_generate_species_trait=1`, uses `trait_databases=gbif`
  when `trait_databases` is unset or `auto`, and writes observed-record summaries
  with separate quality/provenance sidecars; see [GBIF observation traits](gbif-observation-traits.md),
- each run appends a TSV record to `workspace/output/input_generation/gg_input_generation_runs.tsv`
  (configurable via `summary_output` or `GG_INPUT_SUMMARY_OUTPUT`).

Wrapper-specific notes:

- the wrapper accepts dedicated host-side overrides such as `GG_INPUT_DOWNLOAD_MANIFEST`,
  `GG_INPUT_PROVIDER`, `GG_INPUT_TRAIT_PROFILE`, and `GG_INPUT_SPECIES_*`,
- `provider=refseq` and `provider=genbank` are accepted by the wrapper as aliases of `ncbi`.

`input_generation_mode` semantics:

- `single`: one process runs formatting, validation, per-species BUSCO, optional trait generation, and the final multi-species BUSCO summary.
- `array_prepare`: freezes manifest rows, downloads references together with database-specific parallel limits, hashes local inputs, and prepares shared taxonomy/BUSCO data. It writes `workspace/output/input_generation/tmp/task_plan.json` and staged task receipts before scheduler array workers run. Local input directories skip the reference download step.
- `array_worker`: each array task reads one row from `task_plan.json` using `GG_ARRAY_TASK_ID`, formats the staged local inputs, and optionally runs BUSCO for that species; outputs are written as shard files under `workspace/output/input_generation/tmp/`.
- `array_finalize`: a single follow-up run merges shard outputs, validates the merged species set, checks BUSCO counts, then runs the shared post-processing steps such as trait generation and `run_multispecies_summary`.

Practical rule:

- use `single` unless you explicitly want scheduler array parallelism across species.

Trait generation inputs:

- trait plan TSV (default: `workspace/input/input_generation/trait_plan.tsv`)
  - required columns: `database`, `source_column`, `output_trait`
  - optional columns: `value_type` (`numeric|binary|categorical|text`),
    `aggregation`, `positive_values` (comma-separated, for binary mapping),
    `trait_key`, `trait_key_column`
  - for `gift`, `trait_key` can be either a trait ID (`Lvl3`, e.g. `1.1.1`)
    or trait name (`Trait2`, e.g. `Woodiness_1`)
- database source map TSV (default: `workspace/input/input_generation/trait_database_sources.tsv`)
  - required column: `database`
  - optional columns: `acquisition_mode` (`bulk|species_api|gift_api`), `uri`,
    `species_column`, `delimiter`, `response_format`,
    `archive_member`, `trait_key_column`,
    `gift_version`, `gift_trait_ids`, `gift_page_size`,
    `gift_max_pages_per_trait`, `gift_bias_ref`, `gift_bias_deriv`,
    `gift_agreement_min`, `gift_versions_api`, `gift_cache_mode`, `gift_retries`,
    `gift_species_mapping_file`
- starter templates are bundled at:
  - `workspace/input/input_generation/trait_plan.tsv`
  - `workspace/input/input_generation/trait_database_sources.tsv`
  - bundled defaults are prewired for `austraits`, `eltontraits`, and
    `gift` (`gift_api` with official base endpoint), including starter
    trait names for `woodiness` (`Woodiness_1`, ID `1.1.1`),
    `plant_height_max_m` (`Plant_height_max`, ID `1.6.2`), and
    `seed_mass_mean_g` (`Seed_mass_mean`, ID `3.2.3`).

Trait DB retrieval policy in `generate_species_trait.py`:

- `bulk`: fetch/cache full dataset under `workspace/downloads/trait_datasets/<database>/`
  then subset target species.
  - `uri` may contain multiple comma-separated sources; all are merged.
  - ZIP sources are supported (`archive_member` to select file inside archive).
- `species_api`: query per target species and merge responses.
- `gift_api`: resolve target species `work_ID` via GIFT
  `names_matched_unique`, resolve trait tokens from `trait_key` /
  `gift_trait_ids` (ID or name via `traits_meta`), then query trait pages
  and filter to target species. Validated page caching supports interrupted-run
  recovery, and reviewed synonym mappings preserve taxonomic scope. See
  [GIFT retrieval](gift-trait-retrieval.md) for controls, reports and missing data.

Supported DB IDs can be listed with:

```bash
python workflow/support/generate_species_trait.py --print-supported-databases
```

GIFT traits catalog can be inspected with:

```bash
python workflow/support/generate_species_trait.py --print-gift-traits --gift-trait-search wood --gift-trait-limit 20
```

Quick summary of recent gg_input_generation runs:

```bash
python workflow/support/summarize_gg_input_generation_runs.py \
  --infile workspace/output/input_generation/gg_input_generation_runs.tsv \
  --last-n 10
```

Use `--last-n 0` to keep the totals and header without listing individual runs.
The CLI rejects negative counts and any `--outfile` that points to the input TSV,
even through a symbolic link or hard link.
Duplicate header names, extra or missing fields, and invalid UTF-8 are reported
before the output file is opened.

For a regular file, `--outfile` writes and closes a temporary file in the target
directory before atomically replacing the report. If writing, closing or replacing
fails, the previous report stays intact or the new report stays absent. The target
directory must allow file creation and replacement. Existing reports must be
writable and keep their ordinary permission bits. New reports follow the umask.
Output symlinks are followed. Other hard links still point to the previous report.
Standard output and special files such as named pipes are written directly.

### `gg_transcriptome_generation_entrypoint.sh`

[MinTx](optional-backends.md#mintx-coassembly) runs an approved coassembly
plan and exports all complete coding isoforms for refinement. The standard
route below uses automatic assembler selection by default.

- metadata retrieval (amalgkit),
- FASTQ retrieval/preprocessing,
- transcriptome assembly (`Trinity`, `rnaSPAdes` or `RNA-Bloom2`),
- longest CDS extraction with CDSKIT `--selection longest`, including partial ORFs,
- optional contamination filtering,
- BUSCO and expression quantification summaries.

The default `homology-orfs` ranks representatives within each assembly
group using DIAMOND hits against UniProtKB/Swiss-Prot. It also searches
CDSKIT's bounded set of alternative ORFs and considers alternatives with
qualifying hits. Set `GG_TRANSCRIPTOME_ORF_REPRESENTATIVE_MODE=homology`
to rank only the baseline ORFs or `length` to select by coding length
without the Swiss-Prot search.
The homology modes publish the baseline and selected candidates, replacement
reason, alignment scores, and query/target coverage in
`transcriptome_assembly/orf_representative_selection/`. The paired cDNA output
uses the selected ORF's original transcript ID.

The homology modes retain the longer CDS when the shorter CDS lies entirely
inside it in-frame and both map uniquely to their source transcripts in the
same orientation. They also retain a longer CDS when the shorter CDS has no
start codon and shares at least 98% of its coding sequence as an exact
codon-aligned suffix ending at the same stop codon. These checks use the
genetic code selected for ORF extraction.

Before replacing a length-based representative without a qualifying hit, the
workflow also checks local hits to the selected Swiss-Prot accession. It keeps
the longer ORF when its hit has at least as high a bit score and target coverage,
with a strict advantage in either metric. The selection report records the
retained hit and the reason `retain_dominant_baseline_hit`.

To run BUSCO or quantification on a previously selected reference, stage
verified copies of the isoform, representative CDS and matching transcript
FASTAs in their usual output paths in a separate workspace. Set
`GG_TRANSCRIPTOME_RUN_ASSEMBLY=0`, `GG_TRANSCRIPTOME_RUN_LONGESTCDS=0` and
`GG_TRANSCRIPTOME_ORF_REPRESENTATIVE_MODE=existing`. For expression against
full transcripts, use `GG_TRANSCRIPTOME_KALLISTO_REFERENCE=longest_transcript`.
Enable only the downstream steps you need.

This mode validates the three nucleotide FASTAs before downloading reads and
records their digests in `artifact_provenance/<species>.existing_representatives.json`.
It cannot infer the historical selection method or establish that unrelated
FASTAs came from the same run. Verify that association at the source.
It rejects mixed producer manifests, changed inputs and rebuild requests.
Normal selection still requires its configured reports.

For Trinity and rnaSPAdes with aggregation level `i` and `homology-orfs`,
`GG_TRANSCRIPTOME_ORF_CATALOG_RESCUE=auto` enables rescue by default
when the regular assembler groups are used. Rescue first checks that the
provisional representatives support distinct Swiss-Prot families. It then
compares their peptides to the complete representative catalogue and adds
supported candidates that lack a match with at least 90% identity and 90%
candidate coverage. Existing representatives are retained. Exact peptide
extensions and candidates from an already represented transcript are reviewed
in `transcriptome_assembly/orf_catalog_rescue/<species>.tsv`. Added CDS use
the provisional `.splitN` identifier and the paired cDNA retains its source
transcript ID, recorded in that table. Both FASTA outputs can feed quantification.

Use `GG_TRANSCRIPTOME_ORF_CATALOG_RESCUE=off` for ordinary representative
selection. For rnaSPAdes, the `auto` setting also respects explicit locus-table
grouping and `orf_homology_split=report` or `apply`. To use an rnaSPAdes locus
table as corroborating evidence during rescue, select `orf_catalog_rescue=on`
and `orf_homology_split=off`.

With rnaSPAdes, `orf_aggregation_level=i`, and `homology-orfs`, set
`GG_TRANSCRIPTOME_ORF_HOMOLOGY_SPLIT=report` to flag multi-transcript groups
that match different Swiss-Prot protein families. The review compares
near-best hits spanning at least 80% of both proteins and aligns the matched
Swiss-Prot proteins to recognize related accessions. `apply` splits a group
only when all its transcripts have trusted locus assignments and each locus
has support from a distinct set of protein families. Conflicting ORFs from
one transcript are reported for review. With either setting, the locus
table corroborates homology-based split candidates. Without a locus table,
`apply` publishes the review and retains the original groups.
The assignments and decisions are written under
`transcriptome_assembly/orf_homology_split/`. The default is `off`.

In `report` mode, the additional `*.preview.tsv` file shows the provisional
representatives of each proposed family split. The preview checks whether the
selected ORFs still match the expected distinct families over at least 80% of
both proteins. A shared locus, a shared hit family, or near-identical peptides
can flag a split for retention. Verified distinct loci provide independent
support. The preview includes the proposed transcript assignments and leaves the
published representatives intact. `apply` continues to use the locus-supported
split policy documented above.

New rnaSPAdes assemblies with the main `transcripts.fasta` archive their graph,
paths, and final k-mer size under `transcriptome_assembly/rnaspades_graph/`.
Set `GG_TRANSCRIPTOME_RNASPADES_GROUP_AUDIT=yes` to report weak connections
within original groups at aggregation level `i`. The optional
`GG_TRANSCRIPTOME_RNASPADES_JUNCTION_TABLE` adds externally measured
paired-read support. Set `GG_TRANSCRIPTOME_RNASPADES_LOCUS_TABLE` to an
absolute TSV path with original `transcript_id` and uniquely assigned
`locus_id` columns to split groups supported by complete locus evidence
when homology-based splitting is off.
Assignments and the audit are published under
`transcriptome_assembly/rnaspades_group_audit/`.
[CDSKIT input and output formats](https://github.com/kfuku52/cdskit/wiki/cdskit-regroup)

For SRA-derived inputs, schema-4 `getfastq_completion.json` binds every published FASTQ
and its per-run `getfastq_stats.tsv` to relative paths, byte sizes, and SHA-256
digests, and also requires a complete gzip/FASTQ integrity check. The statistics
contract must contain positive extracted spot and base counts so downstream
quantification can recover incomplete public SRA metadata without guessing.
GeneGalleon performs one full byte/integrity validation per invocation
that consumes the reads. Later consumers in the same invocation verify the
manifest index and file identity (device, inode, size, mtime, and ctime); any
identity change triggers another full byte/integrity validation.

AMALGKIT chooses the initial public read format and retries its eligible
sources per run. Legacy completion manifests with `read_source=public-original`
are still reusable and can be migrated offline to bind their read counts and
bases. The current workflow applies the normal getfastq filters after public
acquisition.

The default `GG_TRANSCRIPTOME_AMALGKIT_READ_SOURCE_FORMAT=auto` selects an
advertised SRA archive when available. Set it to `fastq` for original FASTQ
first, or to `sra` to request an archive. To explicitly allow a failed run to
switch between original FASTQ and SRA, set
`GG_TRANSCRIPTOME_AMALGKIT_ALLOW_READ_FORMAT_FALLBACK=yes`. Allowing this
switch can change stored read qualities or extraction details. The options also
apply when genome annotation invokes transcript quantification.

On NIG, assembly and transcript quantification automatically prefer local
full-quality SRA archives for public reads in `auto` and `sra` mode. Set
`GG_TRANSCRIPTOME_AMALGKIT_NIG_LOCAL_SRA=0` (or `amalgkit_nig_local_sra=0`
in the transcriptome entrypoint) to opt out. The NIG entrypoint chooses one
readable host directory per job, checking `/usr/local/shared_data/dra` first
and `/usr/local/resources/dra` second. It binds that directory read-only at
`/gg_nig_dra`. If a run is missing there, AMALGKIT handles it normally.
Other sites and hosts without a usable mount use normal acquisition.
The frozen read-preparation runner clears `GG_TRANSCRIPTOME_*` overrides, so
choose the entrypoint setting before freezing a package to opt out there.

For each selected, fresh run, GeneGalleon looks up the exact metadata
`experiment` and `run` under DRA's `sra/ByExp/sra/DRX` or
`sralite/ByExp/litesra/{SRX,ERX}` tree. A description after the experiment
accession (for example, `SRX654321, RNA-seq of leaves`) may repeat either ID.
A different run or experiment in the description makes the pair ambiguous.
Only `<run>.sra` qualifies, even under
`sralite/`. Lite files (`.sralite` and `.lite.sra`), ambiguous pairs and
missing archives leave acquisition to AMALGKIT. Explicit `fastq`, private
reads, GSA and prefetched processing skip local staging.

Allow task scratch for one independent copy of each hit before getfastq starts.
Partial copies stay outside the published `getfastq` tree even if the task is killed.
When I/O slots are enabled, copying and acquisition share one admission.
The initial getfastq log then reports hits, fallbacks and run directories
left intact for resume. Otherwise these counts appear in the job log. AMALGKIT handles decoding, sampling, cleanup and retries with the
usual settings. The workflow never restages an archive during those retries.

The multispecies summary preserves each species' BUSCO counts and lineage.
When lineages differ, the plots use separate count axes, and `busco_table.tsv`
qualifies marker IDs with their lineage. The accompanying
`busco_table.lineages.tsv` records the lineage of each species. Joint
BUSCO-linked expression summaries and ordination require a common marker set.

Main outputs:

- `workspace/output/transcriptome_assembly/assembled_transcripts_with_isoforms`
- `workspace/output/transcriptome_assembly/longest_cds`
- `workspace/output/transcriptome_assembly/amalgkit_quant`
- `workspace/output/transcriptome_assembly/amalgkit_merge`

Notable defaults:

- `assembly_method="auto"` (selects an available supported assembler; set `rnaSPAdes` or `Trinity` to force one)
- `kallisto_reference="longest_cds"`
- staged FASTA outputs are written as `.fa.gz`.

#### Quantify selected transcripts

Use the genome-annotation entrypoint as a CPU-only quantification job for
either genomic annotations or refined transcriptome assemblies:

```bash
GG_GENOME_ANNOTATION_RUN_TRANSCRIPT_QUANTIFICATION=1 \
GG_GENOME_ANNOTATION_REPRESENTATIVE_INPUTS=/path/to/refinement/effective/inputs.tsv \
  bash workflow/gg_genome_annotation_entrypoint.sh
```

Use `effective/sequence/inputs.tsv` for an assembly-only or mixed refinement
view. The array indices select species from the sorted per-species metadata
TSVs under `workspace/input/amalgkit_metadata` (or the configured metadata
subdirectory). A single-species refinement manifest therefore needs a
matching one-species metadata workspace or task selection.

This mode invokes the shared transcriptome quantification workflow with
`species_transcript` as the reference type. It verifies the selected
transcript FASTA and gene mapping before taking reads. The reference directory
is mounted read-only. Paths below are under
`${gg_workspace_dir}/output/transcriptome_quantification/`:

| Path | Contents |
| --- | --- |
| `amalgkit_quant/<species>/<run>/` | Per-run abundance and mapping statistics |
| `amalgkit_quant/<species>/transcript_gene.tsv` | Quantification target IDs and their gene IDs |
| `amalgkit_merge/<species>/` | `<species>_est_counts.tsv.gz`, `<species>_tpm.tsv.gz`, `<species>_eff_length.tsv.gz` and `<species>_metadata.tsv` |
| `amalgkit_getfastq/<species>/` | Read-acquisition receipt and diagnostics |
| `artifact_provenance/` | Per-species read-acquisition, quantification and merge provenance |

New matrices use [gzip by default](configuration-and-common-parameters.md#final-output-compression).
Existing plain matrices remain readable. Keep only one format per matrix.

Set `GG_TRANSCRIPTOME_AMALGKIT_QUANT_STORAGE=zip` to publish a ZIP per species
at `amalgkit_quant/<species>.zip`, containing the same `<species>/` directory
tree. Existing provenance and merge TSVs keep their paths. A successful retry
converts an existing directory after its archived bytes match the recorded
quantification. When merge needs to rerun, only selected abundance TSVs and
run-info JSON files are read from the archive. Runs with a published ZIP
continue to use ZIP storage.

Raw downloads use task scratch. Generated FASTQs live under
`amalgkit_getfastq/<species>/` until the job verifies quantification and merge.
Successful jobs remove their generated reads and retain the acquisition
records. When task scratch persists, a retry also keeps its reference index
and per-run abundance files. AMALGKIT checks the FASTQs, index and quantification
settings before reusing each run. GSA quantification and merge use the published
measured metadata when its source and snapshot hashes match. An unchanged
successful job reuses the quantification without acquiring reads again. Use
`artifact_stale_policy=rebuild` or a new output workspace to replace a reference
or quantification settings intentionally.
Persistent getfastq caches and assembly inputs stay separate.

The merge stage includes the verified per-run getfastq QC statistics in its
metadata output. It uses the retained statistics after FASTQ retirement, so an
existing quantification can be reused when rebuilding the merge. Quantification
jobs coordinate through a per-species lock under `.locks/` on shared storage.
They retire their own scratch on success and retain their scratch on failure for
retries. If a job is killed while holding a lock, reconcile its owner record
after confirming the scheduler has ended the job. Use the same lock protocol
for every quantification job that can write the same species.

If the runtime supports AMALGKIT's separate read stages, prepare the raw cache
in a download job using `amalgkit getfastq --read_stage prefetch --prefetch_dir
<workspace-downloads>/amalgkit_prefetch` with the same reviewed metadata. Use
`<workspace-downloads>/locks` for `--download_lock_dir` in the download job.
Then set `GG_TRANSCRIPTOME_AMALGKIT_USE_PREFETCHED_READS=1` for the regular
quantification job. Processing uses the existing cache and reports broken or
missing inputs so the relevant download can be retried independently. Retain
the raw cache until the matching work has passed verification. Pass
`--read_source_format` and `--allow_read_format_fallback` directly to
AMALGKIT in the download job to select the same acquisition policy.
GeneGalleon defaults to `auto` for both options. When a full-quality SRA
archive is definitively unavailable, AMALGKIT can use the matching ENA FASTQ
after checking the run layout, file sizes, and checksums. Verified runs remain
reusable on retry. Set `GG_TRANSCRIPTOME_AMALGKIT_ALLOW_READ_FORMAT_FALLBACK=no`
to retain the initial acquisition policy or `yes` to allow broader format
switching before processing.

When the failure summary lists only interrupted public downloads, GeneGalleon
retries once with the same settings. If fewer runs fail and every remaining
failure is a download failure from the original list, it makes one final
attempt. Prefetched reads are excluded from these retries.

GeneGalleon passes the verified digests to AMALGKIT after freshly binding its
getfastq outputs or revalidating them on a retry. If publishing the FASTQs
changes their file identities, GeneGalleon checks the published bytes before
handing off their digests. AMALGKIT rechecks file identities before and after
quantification.

The same profile is also available through
`GG_TRANSCRIPTOME_QUANTIFICATION_ONLY=1` on the transcriptome-generation
entrypoint.

#### Check the quantification runtime

Run `bash /script/support/gg_amalgkit_runtime.sh quantification` inside the
selected container with the same `/script` bind and package environment the
jobs will use. The check exercises the installed Amalgkit CLI and verifies the
short- and long-read backend executables without opening any study data. On
SHIROKANE, run it on a compute node before submitting the quantification array.

#### Plot compact quantification QC

The transcriptome multispecies summary writes `transcript_quantification_qc.pdf`
and a reusable `transcript_quantification_qc.tsv` under `annotation_summary/`
when merge results are available. For independent quantification jobs, generate
the same 7.2-inch figure from one or more completed species with the command
below. It only opens merged metadata and TPM tables.

```bash
python workflow/support/transcript_quantification_qc.py \
  --merge-dir /path/to/output/transcriptome_quantification/amalgkit_merge \
  --write-summary rna_qc.tsv --output rna_qc.pdf
```

Use `--summary rna_qc.tsv` in place of `--merge-dir` to regenerate the figure
without rereading the TPM matrices. Regenerate the summary when the merge
outputs change. The optional `--retained-runs` TSV takes a `run` column and
limits the library layout, sequencing QC and tissue counts to those RUNs.
Mean expression keeps the original quantified cohort for the displayed species
and uses the per-RUN mean over transcripts with TPM greater than zero.
Each library-layout pie uses the paired-end and single-end proportions for
that species. The percentage axes span 0–100% and insert size starts at zero.
Use `.svg` or `.png` for a vector or raster figure in place of PDF.

### `gg_genome_annotation_entrypoint.sh`

Purpose:

- per-species CDS/genome annotation and QC,
- optional [ANNEVO genome prediction](annevo-genome-annotation.md), with first-use runtime/model preparation and generated inputs kept under output,
- BUSCO (CDS/genome),
- UniProt annotation (`blastp` or `mmseqs2`),
- `cdskit localize` targeting-peptide and peroxisome localization prediction (enabled by default),
- optional MMseqs2 taxonomy and contamination removal,
- optional [paralog Ks distribution](#paralog-ks-distribution),
- optional genome analyses (SubPhaser, dotplot, [GenomeScope](genomescope.md) and [Smudgeplot](smudgeplot.md)).

Main outputs:

- `workspace/output/species_cds_annotation`
- `workspace/output/species_cds_cdskit_localize`
- `workspace/output/species_cds_busco_full`, `species_cds_busco_short`
- `workspace/output/species_genome_busco_full`, `species_genome_busco_short`
- `workspace/output/species_dnaseq_smudgeplot/<species>_smudgeplot.zip` (optional)

Annotation tables retain every original CDS ID. `cds_qc_*` columns preserve the
existing resolution decision, rejected-candidate reasons and selected source;
`functional_annotation_status=not_assessed_cds_qc_excluded` means no functional
prediction was assessed for that CDS, not gene absence or a demonstrated pseudogene.
Predictors continue to use only QC-accepted resolved CDS. The adjacent
`<species>_annotation.tsv.scope.json` binds the original catalogue and resolved
sequence hashes, policy, ID digests and accepted/excluded counts separately.
The native `merge_cds_annotation.py --existing_annotation_tsv` mode can reuse
accepted annotations exactly, with `--cds_fasta` (original),
`--resolved_cds_fasta`, `--cds_resolution_json` and `--scope_json`; the saved
table must contain exactly the accepted IDs. An optional `cds_scope` object per
annotation-DB manifest source records this contract in `gene_annotation_source`.
DB import checks exact reconciliation membership before staging the source DB
and independently checks complete coverage again during import.

Notable defaults:

- most heavy tasks default to `0`,
- `uniprot_annotation_method="mmseqs2"` (set `blastp` to use NCBI BLASTP for UniProt annotation),
- `run_cdskit_localize=1` (set `0` to disable localization prediction),
- `cdskit_localize_organism_group="auto"` infers plant/non-plant mode from `busco_lineage` where possible,
- `run_multispecies_summary=1` by default.

#### Paralog Ks distribution

Enable `run_paralog_ks=1` in genome annotation or set
`GG_GENOME_ANNOTATION_RUN_PARALOG_KS=1` in the environment. Update older
settings from `run_wgd_ksd` or `GG_GENOME_ANNOTATION_RUN_WGD_KSD` to the
corresponding new name. Existing TSVs and their provenance remain reusable.
The stage uses CDSKIT and NWKIT without calling wgd or CODEML.
Use a rebuilt container with `nwkit ksd`, DIAMOND, MCL and MAFFT.

CDSKIT prepares and translates resolved CDS under the species genetic code,
preserving the selected reading frame. It masks unresolved codons and
internal stops and removes a terminal stop. A protein self-search with
DIAMOND (E-value ≤ 1e-10) supplies bit scores to MCL (inflation 2).
Singletons and families with more than 1,000 unordered pairs are excluded
before alignment. The log reports oversized families. Families run in
parallel within `GG_TASK_CPUS`. Distinct proteins are aligned with MAFFT,
then CDSKIT projects the alignment onto codons. Identical protein sets
already have an exact alignment and retain synonymous differences.

The table at `workspace/output/species_cds_wgd_ksd/<species>_wgd_ksd.tsv`
contains one row per unordered pair with its family, original CDS IDs,
retained codon count, fit status, Ks, Ka, ω, κ and average-linkage weights.
Use `Ks` with `Weight` to give each merge one unit of mass. Inspect `status`
before filtering. A failed fit leaves distances empty and prevents weighting
the entire family. If no families qualify, the table has only its header.
See the [NWKIT model and fields](https://github.com/kfuku52/nwkit/blob/master/docs/guides/KSD.md)
for details. This distribution alone cannot establish whole-genome duplication.
The separate [WGD and SSD analysis](wgd-ssd.md) uses its own inputs.

### `gg_fractionation_bias_entrypoint.sh`

Runs fully local pairwise fractionation-bias and within-genome self-synteny
retention analyses with
[`LOCUSKIT`](https://github.com/kfuku52/locuskit). Each scheduler array
task selects one data row from
`workspace/input/fractionation_bias_pairs.tsv`, resolves that row's target and
query files from `workspace/input/species_cds` and
`workspace/input/species_gff`. Rows with `mode=compare` run `locuskit fractbias
compare`; rows with `mode=self` run `locuskit fractbias selfcompare`. The analysis
uses local JCVI MCscan, LAST (or BLAST), and QUOTA-ALIGN; it does not contact
CoGe or another analysis service at runtime.

Required TSV columns:

- `analysis_id`: unique output-safe identifier,
- `target_species` and `query_species`: GeneGalleon species labels matching
  the corresponding CDS and GFF filenames,
- `quota`: explicit target:query syntenic depth such as `1:2`.

`mode` is optional and defaults to `compare`. For `mode=self`, set the same
species in `target_species` and `query_species` and use a symmetric quota such
as `1:1` or `2:2`. Its common value is passed to `selfcompare --depth`. The
target GFF override and `target_seqids` are used for the shared genome;
`query_feature`, `query_attribute`, and `query_seqids` must be empty.

Optional columns and defaults are:
`mode=compare`, `window_size=100`, `step_size=1`, `denominator=all`, empty
`target_seqids`, empty `query_seqids`, empty `exclude_seqid_regex`,
`cscore=0.7`, `aligner=last`, empty target/query GFF feature and attribute
overrides, `minimum_mapping_fraction=0.5`, `self_hit_percent=98`, and
`diagonal_bound=300`. The last two values apply only to self mode and control
JCVI's near-self percent-identity filtering and minimum intrachromosomal
gene-rank distance from the self diagonal. Feature and attribute overrides must
be supplied as a pair. A complete template is available at
`workspace/input/fractionation_bias_pairs.example.tsv`.

For a row whose `analysis_id` is `sorghum_maize`, outputs are written below
`workspace/output/kffractbias/sorghum_maize/`:

- `sorghum_maize.genes.tsv`: one row per analyzed target gene and query
  sequence combination,
- `sorghum_maize.windows.tsv`: sliding-window retention statistics,
- `sorghum_maize.summary.json`: parameters, counts, hashes, and metadata,
- `sorghum_maize.plot.pdf` and `sorghum_maize.plot.png`,
- `sorghum_maize.synteny.zip`: the local JCVI working data needed to inspect
  or reproduce the retained synteny result.

Self rows publish the same six-file bundle below
`workspace/output/genome_evolution/self_fractionation_bias/<analysis_id>/`.
Their summaries label the result as `self_synteny_retention`: it is a
within-genome retention-asymmetry measurement conditional on extant annotated
genes, not an outgroup-based estimate of ancestral losses.

Set each scheduler's array range to the number of data rows in the TSV. For a
single local row, the default is sufficient:

```bash
cp workspace/input/fractionation_bias_pairs.example.tsv \
  workspace/input/fractionation_bias_pairs.tsv
bash workflow/gg_fractionation_bias_entrypoint.sh
```

`artifact_stale_policy` applies in the same way as other GeneGalleon stages;
the six published outputs are replaced as one recoverable transaction.

### `gg_genome_evolution_entrypoint.sh`

`genome_evolution_mode=species_tree` runs the standard species-tree, dating,
plotting and taxonomy stages, using their existing flags and provenance checks.
It stops before OrthoFinder and preserves orthogroup/genome-evolution outputs.
Use this mode to propagate a reviewed rooting change without changing the
selected orthogroup catalog; dependent gene analyses still require regeneration.

Opt-in JCVI/MCscan pairwise synteny produces chromosome ribbon plots and
dotplots from matched GFF and protein/CDS inputs. `genome_evolution_mode=synteny`
runs only this independent stage; `run_pairwise_synteny=1` adds it in normal
mode. See [pairwise genome synteny](pairwise-synteny.md) for inputs, plotting,
and provenance-aware resume.

Purpose:

- unified genome-evolution entrypoint that serially runs:
  - inlined species-tree stage (formerly `gg_speciesTree_core.sh`)
  - inlined orthofinder stage (formerly `gg_orthofinder_core.sh`)
  - inlined genome-evolution stage (formerly `gg_genomeEvolution_core.sh`)

The optional `run_self_fractionation_bias=1` stage incorporates and aggregates
completed `mode=self` array results. Heavy LAST/JCVI jobs remain scheduler-array tasks in
`gg_fractionation_bias_entrypoint.sh`; the unified genome-evolution job only
validates and summarizes them. The default configuration table is
`workspace/input/fractionation_bias_pairs.tsv` and can be overridden with
`self_fractionation_bias_table`.

The aggregation writes:

- `workspace/output/genome_evolution/self_fractionation_bias_summary/self_fractionation_bias_summary.tsv`,
- matching PDF and PNG summary plots.

The headline metric takes the best interchromosomal retention track for each
target window, then averages those window values. Intrachromosomal retention is
reported separately so a residual same-sequence track cannot inflate the main
within-genome cross-sequence summary.
- preserves output-exists skip behavior at step level and aborts on real failures.
- accepts either CDS-first input (`input_sequence_mode=cds`) or protein-only
  input (`input_sequence_mode=protein`); protein-only input can include
  correctly translated proteins from lineages with different genetic codes, but
  codon-sequence-based analyses are unavailable.

Main output roots:

- `workspace/output/species_tree`
- `workspace/output/orthofinder`
- `workspace/output/genome_evolution`

Additional optional QC outputs:

- `workspace/output/genome_evolution/omamer_search`
- `workspace/output/genome_evolution/omark`
- `workspace/output/genome_evolution/omark_summary_table/omark_summary.tsv`

### Inlined Stage: Orthofinder

Purpose:

- translate CDS to species proteins, or reuse `workspace/input/species_protein` in protein mode,
- run OrthoFinder,
- select orthogroups for downstream analysis,
- compare orthogroup methods,
- plot log10 rarefaction curves with SD for all, filter-selected, non-missing,
  and strictly single-copy orthogroups across random species subsamples.

Main outputs:

- `workspace/output/orthofinder`
- `workspace/output/orthofinder/single_copy_ortholog_decay/single_copy_ortholog_decay_plot.pdf`
- `workspace/output/orthofinder/single_copy_ortholog_decay/single_copy_ortholog_decay_summary.tsv`

Temporary protein FASTA files are created under `workspace/downloads/tmp/` and removed automatically after orthogroup-related steps finish.
When `workspace/input/species_genetic_code/species_genetic_code.tsv` is present, it overrides the global `genetic_code` on a per-species basis during CDS-to-protein translation; species missing from the table still use the default `genetic_code`.

After the complete OrthoFinder result is validated, published, and recorded,
GeneGalleon deletes `WorkingDirectory/` and `core/WorkingDirectory/` to reduce
filesystem inode use. In a two-round analysis, the core working directory remains
available until `--assign` completes. Failed runs retain their working data;
normal downstream analyses use the retained result tables and curated inputs.
This cleanup prevents later OrthoFinder restarts or species additions from reusing
the deleted internal data. Such analyses require a fresh OrthoFinder run from the
original inputs. Previously completed workspaces are not modified merely by
updating the workflow source. A later run with the OrthoFinder stage enabled
also finishes cleanup when it reuses validated, completed results.

Notable defaults:

- `orthogroup_table="HOG"`
- `orthogroup_annotation_method="mmseqs2"` (set `blastp` to use NCBI BLASTP for representative-gene UniProt annotation)
- `run_single_copy_ortholog_decay_plot=1`
- `orthogroup_decay_replicates=1000`
- species-tree-aware OrthoFinder is used when species tree exists.
- before OrthoFinder starts, protein-input species and species-tree leaves are
  parsed with the same configured species-label parser, regex, and mapping.
  Exact parsed labels are matched first; remaining labels may match by the
  parser's taxonomy query only when that mapping is one-to-one. True omissions,
  duplicate parsed labels, and ambiguous genus-level matches stop before
  OrthoFinder.
- the validated correspondence is applied to a staged
  `species_tree_inputs.nwk` copy for both core selection and OrthoFinder.
  Only terminal labels change to the protein FASTA basenames; topology,
  branch lengths, support labels, comments, and the original tree remain
  unchanged. `species_tree_inputs.mapping.json` records the label mapping and
  source/output hashes alongside the published OrthoFinder results. A unique
  taxonomy query is not evidence that two independently supplied samples are
  identical; review input provenance or provide an explicit species-label map
  when combining such data.
- when the species count exceeds `max_orthofinder_core_species`, the core
  species set is selected with size and BUSCO filters by default:
  `orthofinder_core_filters="busco_complete_pct:ge:80,num_seq:le:100000"`.
  If a species tree is available, GeneGalleon calls `nwkit sample` with
  `orthofinder_core_method="max-pd"` to keep phylogenetic diversity in the
  OrthoFinder core run; otherwise it falls back to ranked selection.
- OrthoFinder is reported as successful only after its whole-dataset output is
  validated. GeneGalleon accepts the current complete `Orthogroups.tsv` layout,
  falls back to the root-level `Phylogenetic_Hierarchical_Orthogroups/N0.tsv`
  when required by OrthoFinder 3.1+ output differences, and rejects clade-level
  `N*.tsv` files as substitutes for the root table.
- the complete validated OrthoFinder directory is published as one recoverable
  replacement. Failed runs leave the previous public directory intact, and
  outputs that disappeared in a newer OrthoFinder run cannot survive as stale
  top-level entries.
- core-species selection reports the selected, requested, candidate, and
  filter-passing counts when fewer species are retained. Ambiguous BUSCO summary
  matches stop selection instead of being treated as missing completeness data.

### Inlined Stage: Species Tree

Purpose:

- BUSCO-based single-copy extraction,
- optional OMArk proteome quality assessment using the effective protein set
  (provided `species_protein` inputs in protein mode, otherwise temporary
  proteins translated from `species_cds`),
- per-gene alignments and trees,
- concatenated and ASTRAL species trees,
- IQ2MC/mcmctree dating pipeline with [four parallel chains, retained evidence and advisory convergence diagnostics](species-dating-mcmc.md),
- constrained-tree plotting.

Main outputs:

- `workspace/output/species_tree/species_tree_summary/undated_species_tree.nwk`
- `workspace/output/species_tree/species_tree_summary/dated_species_tree.nwk`
- BUSCO and intermediate tree/alignment directories under `species_tree/`.

Notable defaults:

- species-tree substeps are enabled in the unified wrapper by default, including BUSCO extraction, ASTRAL tree inference, and the IQ2MC/mcmctree dating steps,
- the same multi-species BUSCO run also feeds the BUSCO-based genome-evolution branch; BUSCO-based genome-evolution steps reuse the BUSCO outputs driven by `run_species_busco` and `run_build_species_busco_summary`,
- OMArk is optional (`run_species_omark=0` by default) and runs after
  OrthoFinder on the current effective proteins. All species share the deepest
  common ancestor of their default OMArk clades and the same conserved HOG
  count. Matching OMAmer searches from the
  [input-generation OMArk comparison](gene-model-refinement.md#comparing-representative-proteomes-with-omark)
  are reused even when the reference changes. The summary stage reads the
  selected native results through the saved genome selection. Standalone
  summaries of existing local files retain their original clades.
- shared defaults such as `busco_lineage` and `genetic_code` are loaded from `workflow/gg_common_params.sh`,
- duplicated BUSCOs are excluded from each species by default;
  [`species_tree_busco_duplicate_policy=best_score`](configuration-and-common-parameters.md#busco-duplicate-representatives-for-species-trees)
  selects one complete copy and saves candidate decisions in
  `species_tree/busco_summary_table/busco_copy_selection.tsv.gz`,
- species-tree rooting is configured locally in `workflow/gg_genome_evolution_entrypoint.sh` via `species_tree_rooting`,
- `run_plot_species_trees=1` plots whichever concatenated/ASTRAL candidate trees
  are available and independently builds the selected-tree BUSCO summary plot
  when nonempty per-species BUSCO full tables are available; a missing candidate
  tree does not suppress the BUSCO plot,
- single-copy FASTA/alignment outputs are standardized to `.fa.gz`, and legacy
  plain `.fasta` files in species-tree intermediate directories are auto-migrated.

### `gg_gene_evolution_entrypoint.sh`

The optional [aioi backend](optional-backends.md#aioi-reconciliation)
passes its optimized observed tree to downstream analyses and saves native
DTLX histories and support separately under `workspace/output/aioi/`.

Purpose:

- per-family phylogeny inference and annotation,
- optional reconciliation/rooting/dating,
- expression and promoter analyses,
- OU/PGLS/convergence analyses,
- summary and tree plotting.

Main outputs:

- `workspace/output/query2family/*` in query2family mode,
- `workspace/output/orthogroup/*` in orthogroup mode.
- localization tables (enabled by default) under `workspace/output/query2family/cdskit_localize/`
  or `workspace/output/orthogroup/cdskit_localize/`.
- optional `csubst scan` outputs under `csubst_scan/`, `csubst_scan_units/`,
  `csubst_scan_foreground_branch/`, `csubst_scan_plot/`, and `csubst_scan_log/`.

Notable defaults:

- `mode_gene_evolution="query2family"`
- `run_rps_blast=1` (Pfam domain annotation is on by default),
- `run_tree_plot=1`
- `run_summary=1`
- `uniprot_annotation_method="mmseqs2"` (set `blastp` for NCBI BLASTP-based UniProt annotation),
- `run_cdskit_localize=1` (set `0` to disable localization prediction),
- `cdskit_localize_organism_group="auto"` infers plant/non-plant mode from `busco_lineage` where possible,
- many advanced analyses default to `0`.

Current behavior notes:

- `run_asr_intron=1` infers intron presence/absence probabilities with a fixed
  asymmetric Q and equal root prior in NWKIT. It writes probability/model tables,
  an annotated tree, and a PDF; the `hgt` profile enables it. See
  [intron ancestral-state reconstruction](intron-ancestral-reconstruction.md)
  for settings, outputs, and migration from SCM.
- if `run_generax=1`, initial IQ-TREE disables UFBOOT; after GeneRax,
  IQ-TREE performs an unconstrained UFBoot search and the resulting bootstrap
  split frequencies are mapped onto the GeneRax topology. The GeneRax tree is
  never supplied as a fully resolved bootstrap constraint. The rooted GeneRax
  topology is also the branch-table topology, and mapped percentages are stored
  explicitly as `support_generax_ufboot`,
- CDSKIT runs RPS-BLAST and reuses an existing Pfam profile database when
  available. A missing `Pfam_LE` is downloaded and validated once into the
  workspace Pfam cache (`cdskit/`), with shared locking for array jobs,
- expression-trait results are written to `rsc_regression`,
  `pgls_species_nwkit`, and `pgls_comparison`,
- `run_expression_trait_pgls=1` runs the methods selected by `pgls_methods`
  (`rsc`, `species-nwkit`, or `all`) with gene expression
  as the response and species traits as predictors; repeated paralog contrasts
  mapping to one species-tree event are handled by event weighting and the
  hierarchical model instead of being treated as independent species
  observations,
- species-tree methods aggregate paralogs within each biological sample before
  replicate modeling. `species_expression_aggregation` controls sum, mean,
  max, or all, and `species_paralog_missing=error` prevents incomplete copy
  coverage from being silently accepted,
- RSC uses a dated gene tree and dated species tree with the default
  `original` branch-length modes. Set the corresponding mode to `unit` only
  when the dated tree is intentionally unavailable. `rsc_event_source="auto"`
  uses preserved GeneRax NHX speciation/duplication annotations when present
  and otherwise performs LCA reconciliation,
- RSC records families with missing/empty expression and statistically
  non-estimable predictor fits with explicit reasons rather than aborting the
  family array. Its inspectable tables are written under the
  `rsc_*` output directories. Species-method statuses, aggregation audits, and
  side-by-side coefficients are written under `pgls_*`; compact `rsc_*` and
  `pgls_species_*` fields are copied into each
  family's `stat_tree` row. This summary contains status/count fields only;
  all fitted rows remain in `rsc_regression` and `pgls_comparison`,
- `gg_gene_summary` writes every association to the database's
  `pgls_association` table, with BH across families for each response/predictor
  pair. Methods and aggregations share that pair's correction; per-family
  Holm/BH remain available on individual rows. See the
  [output guide](gene-family-outputs-and-progress-monitoring.md) for scope and
  missing-model limitations,
- `run_csubst_scan=1` uses existing CSUBST ancestral-reconstruction inputs and
  writes candidate amino-acid/state changes; it is independent from
  `run_csubst`, which runs branch-combination search.
- `csubst scan` columns are matched by name rather than position or count;
  additional columns and per-file optional-column differences are retained,
  with unavailable values stored as `NULL`. Legacy outputs missing the current
  semantic marker columns are rejected during database preparation.

Wrapper-specific note:

- `gg_gene_evolution_entrypoint.sh` forwards registered top-block variables to
  the container runtime,
- persistent changes belong in the top config block,
- one-off changes can use the `GG_GENE_EVOLUTION_` prefix, for example
  `GG_GENE_EVOLUTION_MODE_GENE_EVOLUTION=orthogroup`.
- gene-tree rooting defaults to MAD; set
  `GG_GENE_EVOLUTION_TREE_ROOTING_METHOD=reconciliation` to select NWKIT's
  species-tree-assisted duplication/loss rooting without NOTUNG. If GeneRax is
  enabled, this selected root is passed as a rooted starting tree and enforced
  during GeneRax correction instead of being replaced by GeneRax MAD rooting.

#### Branch dN/dS

Enable both stages for a new analysis. They are off by default.

```bash
GG_GENE_EVOLUTION_RUN_MAPDNDS_PARAMETER_ESTIMATION=1 \
GG_GENE_EVOLUTION_RUN_MAPDNDS=1 \
bash workflow/gg_gene_evolution_entrypoint.sh
```

GeneGalleon uses `nwkit mapdnds` for both stages. A fresh run with both
flags set fits GY+F3X4+G4 and maps the branches in one invocation. It reads
the rooted tree and trimmed CDS FASTA (including `.fa.gz`) directly.
NWKIT receives the task CPU allocation through `--threads`. During fitting
and replay, each worker uses one BLAS/OpenMP thread to avoid oversubscription.
NWKIT collapses single-child nodes and requires a bifurcating result. When
a species genetic-code table is present, NWKIT resolves it against family
tips with the configured species parser and uses the default code for
unlisted species. Each family must use one supported genetic code.

Set only `run_mapdnds_parameter_estimation=1` to fit without mapping. Both
fit modes save `model.json` under the existing family prefix in
`mapdnds_parameter/<family>_parameter.zip`. To resume from an unchanged
fit, enable only `run_mapdnds=1`. Only a separate mapping run needs to
extract the saved model. Complete gaps and ambiguous observations
are integrated over the possible sense codons. Fix partial gaps and stop
codons in the input before fitting.

The two existing `mapdnds_dn_tree` and `mapdnds_ds_tree` paths now carry rates
per nucleotide normalized using neutral opportunities at omega one.
`mapdnds_branch/<family>_mapdNdS.tsv` also reports expected counts and status.
Branch statistics read `mapdnds_dn`, `mapdnds_ds` and `mapdnds_omega` directly
from that table. The root and any collapsed single-child nodes have no
mapped branch. The standalone summary helper takes `--mapdnds_table`
and `--rooted_tree` in place of the two tree input options.
A zero dS gives an undefined ratio. Branch ratios describe mapped changes
under a shared model and do not supply a selection test.

Earlier IQ-TREE and MapNH runs wrote expected counts to the same tree paths.
Their ratios have different units. Keep old results separate. Use a fresh
output workspace or set both `artifact_legacy_policy=rebuild` and
`artifact_stale_policy=rebuild` to recompute the fit, maps and dependent
summaries. These stages reject silent adoption or reuse of mismatched
artifacts. The former backend selector and count-tree converter have been
removed. Unset `GG_GENE_EVOLUTION_MAPDNDS_BACKEND` before running. Requests
for the old backend stop before launch to avoid changing units silently.
Historical counts require the corresponding historical software.

### Inlined Stage: Genome Evolution

Purpose:

- BUSCO-based and orthogroup-based native NWKIT MUL-tree workflows
  ([GRAMPA replacement](grampa-replacement.md)),
- optional CAFE, orthogroup copy-number trait PGLS, and GO enrichment analyses.

Main outputs:

- `workspace/output/genome_evolution/*`

Notable defaults:

- duplicate-aware BUSCO genome-evolution substeps default to `0`,
- `run_orthogroup_grampa=1`, but native MUL reconciliation is auto-disabled unless rooted
  orthogroup trees exist and `grampa_h1` is set,
- `run_cafe=0`, `run_orthogroup_copy_number_trait_pgls=0`, and
  `run_go_enrichment=0` by default,
- CAFE inference and rendering have separate content contracts, `cafe.inference.json`
  and `cafe.plots.json`. A rendering failure retains `cafe_output/`; rerun the
  normal entrypoint with the same scientific inputs and parameters to regenerate
  plots while reusing the verified fit. The existing `cafe.json` aggregate
  contract is retained. Complete older fits follow `artifact_legacy_policy`;
  changed inputs or incomplete fits still obey the normal strict stale policy.
  The default genome-evolution ZIP storage mode groups the family PDF and SVG
  plots in `cafe/each_family_plot.zip`. Summary plots and the inference tables
  remain directly accessible. Use the existing raw storage mode to work with
  individual files at their original paths.
- `orthogroup_copy_number/orthogroup_copy_number.tsv` is a shared
  species-by-orthogroup copy-number matrix used by CAFE and by trait PGLS,
- `run_orthogroup_copy_number_trait_selection=1` optionally runs exploratory joint
  lasso/elastic-net selection with nested phylogenetic-group cross-validation;
  it requires an explicit folds TSV and does not produce post-selection P-values.
  See [response families and selection](copy-number-trait-models.md).
- `run_orthogroup_copy_number_trait_pgls=1` tests associations between
  orthogroup copy numbers and `workspace/input/species_trait/species_trait.tsv`
  with species-tree PGLS; it does not use CAFE5 result files such as
  `Gamma_change.tab`,
- orthogroup copy-number trait-PGLS outputs are written under
  `workspace/output/genome_evolution/orthogroup_copy_number/trait_pgls/`,
- `run_copy_number_quality_diagnostics=1` adds BUSCO quality flags, descriptive
  trait correlations and optional PGLS sensitivity comparisons under
  `orthogroup_copy_number/quality_diagnostics/`; it defaults to `0` and never
  automatically excludes candidates. See [quality diagnostics](copy-number-quality-diagnostics.md),
- `grampa_h1` and `target_branch_go` default to empty strings; leaving them empty skips native MUL reconciliation or GO enrichment only,
- GO target can be specified by species name or branch ID.
- `go_enrichment_method="event"` retains the legacy analysis; the optional
  [CAFE branch-flag screen](go-enrichment.md) uses unmodified CAFE outputs
  to explore families flagged only on the target branch, separately for gains/losses.

### `gg_gene_summary_entrypoint.sh`

Purpose:

- run mode-aware cross-family summaries for `query2family` or `orthogroup` outputs,
- generate species-tree presence/absence and copy-number matrices for `query2family` or `orthogroup`,
- optionally build the selected source's `gg_orthogroup.db`,
- optionally run HGT and convergent-site summaries against the selected source.

HGT candidate summarization also writes `hgt_transfer_events.tsv` (individual
GeneRax events with bilateral scaffold context) and `hgt_transfer_event_genes.tsv`
(traceable donor/recipient gene links). These reuse existing reconciliations
and measurements without rerunning inference or applying filtering thresholds.
See [host-scaffold context](host-scaffold-taxonomy.md#event-resolved-donor-and-recipient-context)
for role mapping, missingness, and ancestral-branch proxy semantics.

Main Gene-Family Source:

- `gene_family_source="query2family"` or `gene_family_source="orthogroup"`

Main presence/absence outputs:

- `workspace/output/gene_summary/query2family/query2family_presence_absence.tsv`
- `workspace/output/gene_summary/query2family/query2family_copy_number.tsv`
- `workspace/output/gene_summary/query2family/query2family_presence_absence.pdf`
- `workspace/output/gene_summary/query2family/query2family_reference_gene_orthologs.pdf`
- `workspace/output/gene_summary/query2family/query2family_reference_gene_orthologs.columns.tsv`
- `workspace/output/gene_summary/query2family/query2family_reference_gene_orthologs.glyphs.tsv`
- `workspace/output/gene_summary/query2family/query2family_reference_gene_orthologs.tree.tsv`
- `workspace/output/gene_summary/query2family/query2family_reference_gene_orthologs.synteny.tsv`
- `workspace/output/gene_summary/query2family/query2family_reference_gene_orthologs.ufboot.tsv`
- `workspace/output/gene_summary/query2family/query2family_query_gene_orthologs.pdf`
- `workspace/output/gene_summary/query2family/query2family_query_gene_orthologs.columns.tsv`
- `workspace/output/gene_summary/query2family/query2family_query_gene_orthologs.glyphs.tsv`
- `workspace/output/gene_summary/query2family/query2family_query_gene_orthologs.tree.tsv`
- `workspace/output/gene_summary/query2family/query2family_query_gene_orthologs.synteny.tsv`
- `workspace/output/gene_summary/query2family/query2family_query_gene_orthologs.ufboot.tsv`
- `workspace/output/gene_summary/query2family/query2family_query_gene_orthologs.query_map.tsv`
- `workspace/output/gene_summary/*/*_presence_absence.plot_selection.tsv`
- `workspace/output/gene_summary/*/*_presence_absence.plot.long.tsv`

Notable defaults:

- `run_presence_absence_summary=1`
- `presence_absence_ortholog_basis=reference_species` preserves the existing
  reference-species view; use `query_gene` for query-anchor columns or `both`
  for both figures. Query records mapped to one gene-tree tip share one plotted
  anchor column, while `.query_map.tsv` retains every original query and marker
  source. Multi-anchor query glyphs display the minimum evaluable pairwise
  UFBoot value as a conservative glyph summary
- query-gene names in the presence/absence plot come from
  `workspace/input/query_gene` file basenames
- query2family also plots every gene from the species selected by
  `GG_COMMON_REFERENCE_SPECIES` (`auto` resolves a model species present in the
  dataset): dark cells show copies specific to one reference gene, light bars
  spanning adjacent reference genes show inferred
  pre-duplication copies, and the printed number is the copy count; plot labels
  are gene IDs verified against the family `cds_fasta` output, with the species
  prefix omitted for display and the exact CDS FASTA ID retained in the TSV;
  local-synteny evidence reports the maximum independent shared anchor count
  among copies represented by a cell;
  each candidate/reference-gene pair has its own anchor count, and the legend states
  how many upstream and downstream gene models are inspected per side;
  one anchor is single-anchor evidence and two or more are classified as supported;
  the evidence table retains the per-copy anchor
  count, normalized local-synteny score, flank coverage, and collinearity
  diagnostics; Gene tree UFBoot support (falling back to generic unrooted
  support when GeneRax values are unavailable) is taken from the single
  non-root speciation-MRCA branch that defines each plotted ortholog glyph.
  Every expanded candidate/reference pair in a glyph must resolve to the same
  branch, availability state, and support value; generation and plotting stop
  on inconsistent input. The lower evidence band displays that value once
  across the full glyph, while `.ufboot.tsv` retains exact pairwise provenance
  and reasons for unavailable support. This value measures gene-tree
  branch-topology support, not confidence in the reconciliation event label; a
  column-aligned reference-gene tree is drawn above the matrix. Duplication nodes in
  the compact query trees use family-colored filled circles, while mapped
  duplications on the species tree use family-colored bars; the input query
  filenames are written directly in the reference-gene tree titles and color
  key. Species-tree mapping includes every
  reconciled duplication in each complete family gene tree, including events
  outside the lineage containing the reference genes. Events from the same family
  on the same species-tree branch are collapsed into one bar whose height is
  proportional to the duplication count; bars for different families are
  distributed along that branch. If a dated species tree has different
  internal labels, reconciliation labels are transferred from the matching
  undated tree by clade before mapping. Multiple families remain separated into
  titled column blocks
- `presence_absence_max_families=auto` plots all query2family queries but only the first 100 orthogroups by default
- `presence_absence_family_ids` and `presence_absence_family_file` select an explicit plotted subset for either mode
- `presence_absence_species_tree=auto` prefers query2family-pruned dated species
  trees when available
- `presence_absence_species_tree_ci=auto` adds supplied MCMCtree 95% node-age interval bars for
  dated species trees when `mcmctree_95CI.nhx` is available
- `presence_absence_species_tree_support=auto` transfers numeric branch-support
  labels from matching species-tree support files
- `presence_absence_busco_table=auto` adds per-species BUSCO stacked bars when
  BUSCO full tables or `workspace/output/species_tree/busco_summary_table/busco_summary.tsv`
  are available; full tables include Fragmented counts
- `presence_absence_evidence_layout=band` uses thin upper local-synteny and
  lower Gene tree UFBoot bands so the center of multi-column pre-duplication
  glyphs remains continuous; both use viridis, map zero to the same darkest
  color, and map their maxima to the same lightest color; reference-self cells
  use white bands with a short horizontal state mark while retaining the
  central presence/copy-number glyph; use
  `rail` for the earlier right-edge layout, `glyph` for diamond/circle overlays,
  or `off` to hide evidence
- `presence_absence_plot_width=7.2` inches by default; increase it to keep large
  query sets readable in one plot, or use `auto` for column-aware width
- Optional closest-source query selection, saved OG/HOG manifests, display label
  maps and focus rows are described in [Presence/Absence Plots](presence-absence.md).
- `run_gene_family_database_build=0`, `run_csubst_scan_aa_change_summary=0`, `run_csubst_scan_candidate_sites=0`, `run_hgt_candidate_summary=0`, `run_hgt_summary_plots=0`, and `run_csubst_site_convergence_summary=0`
- database, CSUBST scan AA-change summary, HGT, and CSUBST site convergence flags are valid for both sources and use the selected source's gene-family output directory,
- `run_gene_family_database_build=1` assembles the selected source's SQLite DB from
  logical `stat_tree` and `stat_branch` inputs, whether they are live files or
  members of GeneGalleon ZIP shards; structural columns are required, while
  analysis-specific columns that are absent from individual families are stored
  as SQL `NULL`; before the DB is replaced, content-based provenance manifests
  and CSUBST/`stat_branch` descendant-tip branch identities are audited across
  the selected source, with results written to
  `gene_summary/<source>/<source>_artifact_provenance_audit.tsv`; legacy outputs
  without manifests are reported as `legacy_untracked` and remain usable,
- overwrite builds use a temporary SQLite file and replace the published database
  only after every input has been loaded and indexed successfully,
- `run_gene_annotation_database=1` with `gene_annotation_manifest` adds native
  per-gene product, GO and localisation columns, GO tuples and source provenance
  to `gg_orthogroup.annotated.db`. Existing tree/event tables are copied intact;
  later summaries use that DB without repeating searches or reconciliation.
- `gene_family_database_reconciliation=1` imports existing GeneRax XML events,
  species branches, exact gene membership and method provenance as separate
  tables. `run_reconciliation_summary=1` reads that DB without modifying it and
  compares configured branches with optional CAFE, expression and proteome
  evidence. Both options default to 0; see
  [Reconciliation Database and Downstream Evidence](gene-reconciliation-summary.md)
  for the input contracts, interpretation limits and fixed-size output layout,
- direct `generate_orthogroup_database.py` calls default to creating a new DB
  and refuse an existing destination. Use `--overwrite 1` (or `--mode replace`)
  for a full rebuild. Intentional incremental imports require `--mode append`
  and input directories containing only new families for each table; duplicate
  family imports are rejected. All modes build privately and serialize writes;
  append preserves existing PGLS rows and recomputes global corrections. Existing
  SQLite schemas remain readable. This replaces the old implicit append behavior
  of `--overwrite 0`, which could silently duplicate rows on retry,
- `--cutoff_stat` rejects malformed conditions, unknown columns and nonfinite
  thresholds. Use an explicit empty string (`--cutoff_stat ''`) for no filtering;
  typos no longer disable a requested filter silently. Failed imports preserve
  the published DB and failed first builds do not publish a partial DB,
- database input reads keep at most twice `--ncpu` file chunks in flight and
  release consumed results; each chunk has at most `min(--row_threshold, 50000)`
  rows. Large TSVs, including ZIP members, use a bounded type-discovery pass
  before insertion so later values cannot silently change a column's type.
  Small family files retain a single-read path. SQL buffers and the subsequent
  global BH-FDR calculation have their own memory costs; this is not a fixed
  cap on total process memory,
- when present, `csubst_scan/` is imported as DB table `aa_change`, and
  `csubst_scan_units/` is imported as `aa_change_unit`; `aa_change` receives
  global BH-FDR columns after all candidate substitutions are loaded,
- `run_csubst_scan_aa_change_summary=1` writes
  `*_csubst_aa_change_min_support_2_summary.tsv` ranked by the global FDR
  columns and, when `aa_change` candidates are available,
  CSUBST scan plots for foreground-support-binned significance rates and the
  substitution spectrum, plus a four-panel comparison of analytical,
  candidate-level empirical, and full-scan empirical maxT P values with their
  corresponding global BH-FDR q values; all primary filenames include
  `min_support_2`, matching the upstream default; the same directory also
  receives the integer support-threshold series from 3 to the observed maximum,
  with filtered TSVs, recalculated BH q values, P/q-distribution PDFs, and a
  manifest; orthogroup TSVs include the five representative `besthit_*`
  annotation columns from `Orthogroups.GeneCount.annotated.tsv` when available,
  and those columns are retained throughout the threshold series; use it with
  `run_gene_family_database_build=1` to refresh the DB and plots in one run,
- `run_csubst_scan_candidate_sites=1` selects candidates independently from each
  recalculated min-support summary (default: analytical global
  `q_rate_enrichment_global <= 0.05`, thresholds from the observed maximum down
  to 5), analyzes each unique candidate once, and writes a self-contained ZIP
  per threshold directly under `gene_summary/<source>`; every candidate entry
  contains its annotated row, raw `csubst sites` outputs, an exact-site tree
  PDF, and a combined report. CSUBST shortens long branch-list directory names
  with a SHA-256 digest and records the complete branch list in
  `csubst.outputs.tsv`. PDB search is disabled by default,
- `run_csubst_site_convergence_summary=1` runs site-level convergence screening with
  `csubst_site_wrapper.py`, combines orthogroup results with species traits,
  and writes convergence outputs under the selected source's `csubst_site`
  summary directory.

### `gg_progress_summary_entrypoint.sh`

Purpose:

- summarize stage outputs into TSV reports.

Main outputs in the workspace root (`workspace/`):

- `workspace/orthogroup_summary.tsv`
- `workspace/query2family_summary.tsv`
- `workspace/transcriptome_assembly_summary.tsv`

Note:

- this stage runs `workflow/core/gg_progress_summary_core.sh` inside the container.
- orthogroup summary generation is skipped when the selected gene-count table is absent; alignment-statistics inputs are optional and may be live or ZIP-backed.
- query2family summary generation is skipped when `workspace/output/query2family`
  or `workspace/input/query_gene` is absent.

### Utility wrappers

- Gene-family ZIP manager:
  - `workflow/gg_gene_family_archive.sh`
  - lists, verifies, deletes, undeletes, restores, and explicitly archives logical query2family/orthogroup artifacts
- Species-tree stage ZIP manager:
  - `workflow/gg_species_tree_archive.sh`
  - converts, verifies, and reports the high-file-count `species_tree/single_copy_*` stage directories
- Versions dump:
  - collector script: `workflow/support/gg_versions.sh`
  - auto-triggered at the end of each `gg_*_entrypoint.sh` on successful completion
  - outputs are written to `workspace/output/versions/*.log`
- Dependency-aware debug runner:
  - `workflow/gg_all_entrypoints_debug.sh`
  - can dry-run or benchmark the main entrypoint chain
  - writes `workspace/output/debug_entrypoint_logs/summary.tsv`
- Minimal dataset builder:
  - `workflow/support/build_minimal_test_dataset.py`
  - extracts a smaller development dataset from an existing workspace

### MCMCtree tree serialization

Dating uses `nwkit convert` to return branch lengths and explicit node-age
intervals to public time units and write `FigTree.tre` as NEXUS. Calibration
selection and control-file scaling remain GeneGalleon workflow policy. The CI
sidecar is `mcmctree_95CI.nhx`, with `age_ci_low`, `age_ci_high`, `age_ci_kind`
and `age_ci_level` attributes; `mcmctree_no95CI.nwk` explicitly omits intervals.
`nwkit label` assigns internal names beginning at `s1` in level order.

The container must include NWKIT's `convert` command and
`validate --require-all-lengths` option. Build the container from current sources
after updating NWKIT. Provenance records include the serializer and label policy,
so tracked outputs from the previous format are stale; use
`artifact_stale_policy=rebuild` to regenerate them from verified inputs.
Untracked public summaries can be recovered when the existing artifact contract
allows it. Supplied interval methods and levels are preserved; plots display
supplied 95% intervals. Numeric node labels are not interpreted as intervals.

The tested R runtime (`treeio` 1.30.0, `ape` 5.8.1) crashes when its NHX reader
receives certain quoted labels, for example `(A:1,B:1)"0.5,1.5";`. NWKIT retains
such labels correctly; this is an R dependency limitation, with no GeneGalleon
parser fallback. An upstream reader fix is needed for plotting those inputs.

For dated-tree plots, root selection, and the copy-number regression model, see
[NWKIT tree and regression integration](nwkit-tree-and-regression-integration.md).


### Reference-based fractionation reports

Set `kffractbias_report_config` in `gg_fractionation_bias_entrypoint.sh` to a JSON file and run task 1 once. Pairwise/self mode remains unchanged when unset. The report delegates numerical aggregation and plotting to `locuskit fractbias report` through its Python API. It requires the copy-aware report API in the current LOCUSKIT development version; rebuild the runtime after updating the dependency.

The JSON requires `manifest` (relative to the JSON file) and accepts `prefix`, `window_size`, `step_size`, `denominator`, `comparison_scope`, `minimum_callable_fraction`, `minimum_anchors`, `trim`, `raw`, `target_seqids`, and an inline `plot_config` object. Omit `plot_config` for tables only. Results are in `workspace/output/kffractbias_reports/`. See the [LOCUSKIT comparison format](https://github.com/kfuku52/locuskit/blob/main/docs/comparison.md) for assignment, missingness, fragment and plotting contracts. Copy labels are local and must be supplied independently of the outcome.

Set `comparison_scope` to `pairwise` to aggregate each reference/query pair independently. With `raw: true` and `denominator: "syntenic"`, each pair selects its own detected reference genes before building complete windows. Adding another species cannot change existing pairs. Scope defaults to `shared` for compatibility. Pairwise reports use schema 2, per-analysis counts, and `callable_genes` rather than common-mask columns; see the owning dependency's format guide. Coloured raw tracks use each local copy independently and break when native evidence segments change. A missing syntelog is a detection result, not a demonstrated ancestral loss.

The [publication-style configuration](examples/fractionation-report-publication.json)
uses a compact square page, a red total, pastel individual tracks, white boxes,
line-sample legends and raw summed percentages in the all-chromosome PDF.
Copy it beside your `comparisons.tsv`, replace `query_a` with an analysis ID
from that manifest and the colour keys with its native query sequence IDs
(or local `copy` labels when using a mapping file), then set
`kffractbias_report_config` to that JSON. Configure fonts through the existing
`font_family`/`font_files` keys if required. Colours stay fixed across reference
panels, raw/normalised figures and all-reference pages; explicit overrides also
work when a valid input label has no plotted evidence. The resolved colours and
scale are saved in the native report's `plot` metadata. `raw: true` controls
unmasked counting; `all_profiles_scale: "raw"` independently controls the
all-reference figure's displayed total. The latter defaults to `normalised`
for compatibility. Report window size, pair-specific denominator and total
normalisation in the manuscript caption. These settings require the updated
LOCUSKIT plotting API; rebuild the runtime after updating that dependency.

Optional `statistics` keys are `block_size` (100), `replicates` (2000), `permutations` (100000), and `seed` (1). Statistics use paired differences in fractions of expected copies at shared callable reference loci, with disjoint, chromosome-local reference-rank blocks, cluster bootstrap confidence intervals, block sign flips and BH correction across every species pair in the report. Overlapping plotting windows are never treated as independent observations. `.contrasts.json` records the table/configuration hashes and sampling parameters. Inference is conditional on the annotation, alignments and callable subset; it does not establish ancestral gene loss. Statistics require `comparison_scope: "shared"`, masked profiles and at least two species. A pairwise report with `statistics` is rejected before creating outputs. Sensitivity to window size, block size, denominator and reference must be assessed for scientific use.
