#!/usr/bin/env bash

# Scheduler header notes:
# - Keep sections ordered as SLURM -> UGE -> PBS across entrypoints.
# - Update job name, CPU count, memory, walltime, log paths, and array size together.
# - UGE resources default to SHIROKANE AGE; SLURM/PBS site-specific lines remain examples.

# SLURM
# Common parameters: job name, cores per task, memory per core, walltime, log files, and working directory.
#SBATCH -J gg_transcriptome_generation
#SBATCH -c 4
#SBATCH --mem-per-cpu=32G
#SBATCH -t 14-00:00:00
#SBATCH --output=gg_transcriptome_generation_entrypoint.sh_%A_%a.out
#SBATCH --error=gg_transcriptome_generation_entrypoint.sh_%A_%a.err
#SBATCH --chdir=.
#SBATCH --ignore-pbs
# Array example for array-aware entrypoints.
#SBATCH -a 1
# Site-specific partition example.
#SBATCH -p epyc,rome,medium
# Optional notifications and single-node examples.
##SBATCH --mail-type=ALL
##SBATCH --mail-user=<aaa@bbb.com>

## UGE
# SHIROKANE AGE defaults: shell, working directory, slot count, memory per slot, and ljob.
#$ -S /bin/bash
#$ -cwd
#$ -pe def_slot 4
#$ -l s_vmem=32G
#$ -l ljob
# Array example for array-aware entrypoints.
#$ -t 1

## PBS
# Common parameters: shell, CPU count, total memory, and exported environment.
#PBS -S /bin/bash
#PBS -l ncpus=4
#PBS -l mem=128G
# Array example for array-aware entrypoints.
#PBS -J 1
# Site-specific queue example.
#PBS -q small
#PBS -V

# Number of parallel batch jobs ("-t 1-N" in SGE or "--array 1-N" in SLURM):
# N = Number of directories in workspace/input/species_rnaseq for mode_transcriptome_assembly=fastq
# N = Number of files in workspace/input/query_sra_id for mode_transcriptome_assembly=sraid
# N = Number of files in workspace/input/amalgkit_metadata for mode_transcriptome_assembly=metadata
# N = Number of approved JSON plans in workspace/input/mintx for assembly_method=mintx
# In many cases, 4 cores and s_vmem=16G (=64G) worked well in per-SRA Trinity assembly.
# Increase per-core RAM to 32G if Trinity fails.

set -euo pipefail

echo "$(date): Starting"

# Resolve workflow paths for local and scheduler-spooled execution.
gg_bootstrap_script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
gg_bootstrap_checked_bases=""
if [[ -n "${KFAUTO_RUNTIME_RELEASE_ROOT:-}" ]]; then
  gg_bootstrap_bases=("${KFAUTO_RUNTIME_RELEASE_ROOT}")
else
  gg_bootstrap_bases=(
    "${SLURM_SUBMIT_DIR:-}"
    "${PBS_O_WORKDIR:-}"
    "${PWD:-}"
    "${gg_bootstrap_script_dir}"
  )
fi
for gg_bootstrap_base in "${gg_bootstrap_bases[@]}"
do
  [[ -n "${gg_bootstrap_base}" ]] || continue
  case ":${gg_bootstrap_checked_bases}:" in
    *":${gg_bootstrap_base}:"*) continue ;;
  esac
  gg_bootstrap_checked_bases="${gg_bootstrap_checked_bases:+${gg_bootstrap_checked_bases}:}${gg_bootstrap_base}"
  for bootstrap_path in \
    "${gg_bootstrap_base}/support/gg_entrypoint_bootstrap.sh" \
    "${gg_bootstrap_base}/workflow/support/gg_entrypoint_bootstrap.sh"
  do
    if [[ -s "${bootstrap_path}" ]]; then
      # shellcheck disable=SC1090
      source "${bootstrap_path}"
      break
    fi
  done
  if declare -F gg_entrypoint_initialize >/dev/null 2>&1; then
    break
  fi
done
unset gg_bootstrap_base gg_bootstrap_bases gg_bootstrap_checked_bases gg_bootstrap_script_dir bootstrap_path
if ! declare -F gg_entrypoint_initialize >/dev/null 2>&1; then
  echo "Failed to locate gg_entrypoint_bootstrap.sh from BASH_SOURCE[0]=${BASH_SOURCE[0]}" >&2
  exit 1
fi
transcriptome_launch_workflow=gg_transcriptome_generation
case "${1:-}" in
  --genome-annotation-quantification)
    transcriptome_launch_workflow=gg_genome_annotation
    ;;
  "") ;;
  *) echo "Unexpected transcriptome entrypoint argument: $1" >&2; exit 1 ;;
esac
if ! gg_entrypoint_initialize "${BASH_SOURCE[0]}" 1 "${transcriptome_launch_workflow}"; then
  exit 1
fi
gg_entrypoint_name="gg_transcriptome_generation_entrypoint.sh"

# Reset inherited settings even when a retained editable block predates this backend.
mintx_mode="full" # {full,postprocess} Reuse a verified catalog or require it and regenerate derived products.
mintx_download=0 # {0,1} Allow MinTx to download accessions in the selected plan.
mintx_vdb_library="" # Trusted absolute container path to libncbi-vdb.so.3 for SRA decoding.
mintx_db_dir="" # Local marker database directory for native completeness.
mintx_lineage="" # Explicit marker lineage paired with mintx_db_dir.
mintx_swissprot_fasta="" # Local Swiss-Prot FASTA for native annotation.
mintx_mapping="" # Swiss-Prot term table paired with mintx_swissprot_fasta.
mintx_source="Swiss-Prot" # Source label for native functional annotation.

### Start: Modify this block to tailor your analysis ###

representative_inputs="${GG_COMMON_REPRESENTATIVE_INPUTS:-}" # Optional verified refinement inputs for species_cds or species_transcript quantification.

# Mode
mode_transcriptome_assembly="${mode_transcriptome_assembly:-auto}" # {"auto", "sraid", "fastq", "metadata"}; input source for transcriptome assembly: sraid reads accession lists in workspace/input/query_sra_id, fastq reads local FASTQ directories in workspace/input/species_rnaseq, metadata reads amalgkit metadata TSVs, and auto selects the single available layout.

# Workflow flags
quantification_only=0 # Quantify against verified refinement transcripts with job-owned reads.
amalgkit_quant_storage="${amalgkit_quant_storage:-directory}" # {directory,zip}; retention for quantification-only results.
run_amalgkit_metadata_or_integrate=1 # Metadata retrieval.
run_amalgkit_getfastq=1 # fastq generation from NCBI SRA.
run_assembly=1 # Transcriptome assembly with Trinity, rnaSPAdes, or RNA-Bloom2.
run_longestcds=1 # Longest CDS extraction.
run_longestcds_fx2tab=1 # Sequence stats for longest CDS.
run_longestcds_mmseqs2taxonomy=0 # MMseqs2 taxonomy.
run_longestcds_contamination_removal=0 # Contamination removal.
run_busco_isoforms=1 # BUSCO for transcriptome assembly with isoforms.
run_busco_longest_cds=1 # BUSCO for longest CDS.
run_busco_contamination_removed_longest_cds=0 # BUSCO for contamination-removed longest CDS.
run_assembly_stat=1 # seqkit stat for assembly and CDS files.
run_amalgkit_quant=1 # Expression quantification with amalgkit auto-selected kallisto/oarfish backend.
gzip_final_outputs="${GG_COMMON_GZIP_FINAL_OUTPUTS:-1}" # 1: gzip new final data files, 0: write plain files.
run_amalgkit_merge=1 # Expression merge of per-run abundance outputs generated by amalgkit quant.
run_multispecies_summary=1 # Multi-species summary.

# Input-download parameters
amalgkit_rrna_filter="no" # Optional read-level rRNA removal in amalgkit getfastq. Not recommended for routine use because the MMseqs2/SILVA filtering step is very slow; set to yes only when it is specifically needed.
amalgkit_rrna_filter_jobs="${amalgkit_rrna_filter_jobs:-1}" # Maximum number of runs searched for rRNA concurrently. One run still uses all GG_TASK_CPUS internally.
amalgkit_rrna_filter_chunk_spots="${amalgkit_rrna_filter_chunk_spots:-5000000}" # Maximum spots per synchronized MMseqs rRNA query chunk.
amalgkit_rrna_filter_memory_limit="${amalgkit_rrna_filter_memory_limit:-32G}" # MMseqs --split-memory-limit used for SILVA index creation and rRNA searches.
amalgkit_contam_filter="no" # read-level contamination removal in amalgkit getfastq. Rank follows contamination_removal_rank below. Setting yes may require >350G RAM for large private FASTQ inputs (for example, ~4.2 Gbp total, ~14 million reads).
amalgkit_ncbi_metadata_max_concurrency="${amalgkit_ncbi_metadata_max_concurrency:-20}" # Maximum concurrent NCBI Entrez metadata requests across array tasks. Forwarded to amalgkit metadata/getfastq --ncbi_metadata_max_concurrency. Set 0 or auto to disable throttling.
amalgkit_ncbi_download_max_concurrency="${amalgkit_ncbi_download_max_concurrency:-20}" # Maximum concurrent NCBI cloud-object downloads across array tasks. Forwarded to amalgkit getfastq --ncbi_download_max_concurrency. Set 0 or auto to disable throttling.
amalgkit_aws_download_max_concurrency="${amalgkit_aws_download_max_concurrency:-20}" # Maximum concurrent AWS cloud-object downloads across array tasks. Forwarded to amalgkit getfastq --aws_download_max_concurrency. Set 0 or auto to disable throttling.
amalgkit_gcp_download_max_concurrency="${amalgkit_gcp_download_max_concurrency:-20}" # Maximum concurrent GCP cloud-object downloads across array tasks. Forwarded to amalgkit getfastq --gcp_download_max_concurrency. Set 0 or auto to disable throttling.
amalgkit_gsa_download_max_concurrency="${amalgkit_gsa_download_max_concurrency:-2}" # Concurrent GSA transfers sharing the workspace downloads lock directory. Set 0 or auto to disable throttling.
amalgkit_use_prefetched_reads=0 # Set 1 to process an existing amalgkit raw-read cache in the workspace downloads directory.
amalgkit_nig_local_sra=1 # {0,1} Prefer full-quality public SRA archives from the read-only DRA mount on NIG.
amalgkit_read_source_format="${amalgkit_read_source_format:-auto}" # {auto,fastq,sra}; initial public read format.
amalgkit_allow_read_format_fallback="${amalgkit_allow_read_format_fallback:-auto}" # {auto,yes,no}; auto uses verified ENA FASTQ when normal SRA is unavailable.
amalgkit_sra_strategy_query="${amalgkit_sra_strategy_query:-\"RNA-seq\"[Strategy] OR \"EST\"[Strategy] OR \"CLONE\"[Strategy]}" # Entrez strategy clause appended in mode_transcriptome_assembly=sraid; include CLONE so capillary/Sanger cDNA libraries are eligible. Explicit-accession fallback automatically retries without this clause when transcriptomic runs are missed. Set empty to disable strategy filtering.
remove_amalgkit_fastq_after_completion=1 # Delete per-species amalgkit FASTQ files after downstream completion.

# Optional admission for each foreground amalgkit getfastq command.
getfastq_io_slots=0 # 0 disables admission, 1-999 limits concurrent commands per user and pool.
getfastq_io_dir="" # Existing absolute host directory for coordination when enabled.
getfastq_io_psi=0 # Linux I/O PSI some avg10 threshold in percent, 0 disables pressure checks.
getfastq_io_wait_seconds=86400 # Positive admission timeout for each attempt.

# Persistent getfastq cache. When set, completed FASTQ sets are kept outside
# the per-run assembly workspace and are reused only after their metadata,
# parameters and completion manifest have been verified.
transcriptome_getfastq_cache_dir="${transcriptome_getfastq_cache_dir:-${GG_TRANSCRIPTOME_GETFASTQ_CACHE_DIR:-}}" # Absolute persistent getfastq cache directory; empty keeps outputs in the workspace.

# Failed transcriptome scratch is disposable. The limits are applied to idle
# task directories on workflow invocation and completion; active directories
# are protected by a per-task flock.
transcriptome_tmp_retention_days="${transcriptome_tmp_retention_days:-7}" # Days to retain idle failed transcriptome task scratch.
transcriptome_tmp_max_dirs="${transcriptome_tmp_max_dirs:-100}" # Maximum idle failed transcriptome scratch directories to retain.
transcriptome_tmp_max_bytes="${transcriptome_tmp_max_bytes:-1099511627776}" # Maximum bytes across retained idle failed transcriptome scratch.
transcriptome_tmp_max_files="${transcriptome_tmp_max_files:-200000}" # Maximum files across retained idle failed transcriptome scratch.

# Assembly and quantification parameters
max_assembly_input_fastq_size="30,000,000,000" # Maximum total FASTQ length in bp used for transcriptome assembly.
assembly_method="auto" # {auto,Trinity,rnaSPAdes,RNA-Bloom2,mintx} auto picks rnaSPAdes for short reads and RNA-Bloom2 for long reads. mintx uses approved plans only.
mintx_mode="full" # {full,postprocess} Reuse a verified catalog or require it and regenerate derived products.
mintx_download=0 # {0,1} Allow MinTx to download accessions in the selected plan.
mintx_vdb_library="" # Trusted absolute container path to libncbi-vdb.so.3 for SRA decoding.
mintx_db_dir="" # Local marker database directory for native completeness.
mintx_lineage="" # Explicit marker lineage paired with mintx_db_dir.
mintx_swissprot_fasta="" # Local Swiss-Prot FASTA for native annotation.
mintx_mapping="" # Swiss-Prot term table paired with mintx_swissprot_fasta.
mintx_source="Swiss-Prot" # Source label for native functional annotation.
protocol_rna_seq="mixed" # {same,mixed}; mixed preserves distinct libraries using a SPAdes dataset. Set same only when all reads use the same library protocol.
amalgkit_quant_backend="${amalgkit_quant_backend:-auto}" # {auto,kallisto,oarfish}; auto selects kallisto for short-read runs and oarfish for long-read runs.
amalgkit_oarfish_seq_tech="${amalgkit_oarfish_seq_tech:-auto}" # {auto,ont-cdna,ont-drna,pac-bio,pac-bio-hifi}; auto infers long-read subtype from metadata for oarfish.
amalgkit_oarfish_options="${amalgkit_oarfish_options:-}" # Optional extra shell-style option string forwarded to amalgkit quant --oarfish_options.
kallisto_reference="longest_cds" # {species_transcript,species_cds,longest_transcript,longest_cds,contamination_removed_longest_cds}; reference FASTA for expression quantification.
orf_aggregation_level="i" # {c,g,i,p}; Longest-CDS ORF aggregation level. The value selects how transcript/ORF IDs are trimmed before choosing one representative CDS per group: "p" groups ORFs within the same transcript, "i" groups isoforms within the same gene-level ID, and "g" or "c" use broader upstream ID levels when those levels exist in the assembler output. Lower levels are more aggressive and collapse more sequences; "i" is the default balance. For rnaSPAdes, "c" is not supported because rnaSPAdes transcript IDs do not include a Trinity-style component level.
orf_representative_mode="homology-orfs" # {length,homology,homology-orfs,existing}; Use existing only for a staged FASTA set with assembly and CDS selection disabled.
orf_catalog_rescue="auto" # {auto,on,off}; Add supported ORFs missing from the representative catalogue for Trinity and rnaSPAdes homology-orfs at level i.
orf_homology_split="off" # {off,report,apply}; Review different protein families within rnaSPAdes groups; apply only with independent locus support.
rnaspades_group_audit="no" # {no,yes}; Audit candidate bridges with the archived rnaSPAdes paths and graph.
rnaspades_locus_table="" # Optional absolute TSV path with original transcript_id and uniquely assigned locus_id for splitting rnaSPAdes groups.
rnaspades_junction_table="" # Optional absolute TSV path with paired-read counts for graph junctions in the rnaSPAdes audit.
assembly_cpu_offset=0 # Number of CPU cores reserved from GG_TASK_CPUS before launching the assembler.
assembly_ram_offset=4 # Amount of RAM in GB reserved from GG_MEM_TOTAL_GB before launching the assembler; GG_MEM_TOOL_RESERVE_GB is used if larger.

# Contamination-removal parameters
contamination_removal_rank="domain" # Taxonomic rank for contamination removal. Canonical value is domain; GeneGalleon normalizes tool-specific synonyms automatically.
contamination_removal_target_taxon="${contamination_removal_target_taxon:-}" # Optional NCBI taxon name used as the lineage anchor for contamination removal (for example, Eukaryota when the sample species name is unknown).

### End: Modify this block to tailor your analysis ###

delete_tmp_dir=1 # After this run, delete tmp directory created for each job. Set 0 when debugging.

source "${gg_support_dir}/gg_util.sh" # loading utility functions
gg_apply_registered_env_overrides "${gg_entrypoint_name}" "delete_tmp_dir" \
  "transcriptome_getfastq_cache_dir" \
  "transcriptome_tmp_retention_days" "transcriptome_tmp_max_dirs" \
  "transcriptome_tmp_max_bytes" "transcriptome_tmp_max_files"

# An installed runtime may retain an older project's editable block that has
# no cache assignment. Keep the external override usable in that case.
transcriptome_getfastq_cache_dir="${transcriptome_getfastq_cache_dir:-${GG_TRANSCRIPTOME_GETFASTQ_CACHE_DIR:-}}"

# Retained project config blocks can predate this setting.
amalgkit_quant_storage="${amalgkit_quant_storage:-${GG_TRANSCRIPTOME_AMALGKIT_QUANT_STORAGE:-directory}}"
if [[ "${transcriptome_launch_workflow}" == gg_genome_annotation ]]; then
  quantification_only=1
fi
case "${amalgkit_quant_storage}" in
  directory) ;;
  zip)
    if [[ "${quantification_only:-0}" != 1 ]]; then
      echo "amalgkit_quant_storage=zip requires quantification-only mode." >&2
      exit 1
    fi
    ;;
  *) echo "amalgkit_quant_storage must be directory or zip." >&2; exit 1 ;;
esac
if [[ "${quantification_only:-0}" == 1 ]]; then
  if [[ -z "${representative_inputs}" || -n "${transcriptome_getfastq_cache_dir}" ]]; then
    echo "Quantification-only jobs require verified representative_inputs and an empty persistent getfastq cache setting." >&2
    exit 1
  fi
  if [[ ! -f "${representative_inputs}" ]]; then
    echo "Quantification reference manifest does not exist: ${representative_inputs}" >&2
    exit 1
  fi
  representative_inputs="$(realpath -- "${representative_inputs}")" || exit 1
  quantification_reference_root="$(dirname -- "${representative_inputs}")"
  if [[ "${quantification_reference_root##*/}" == sequence ]]; then
    quantification_reference_root="$(dirname -- "${quantification_reference_root}")"
  fi
  if [[ "${quantification_reference_root}" == / || "${representative_inputs}" == *[:,]* || \
        "${representative_inputs}" == *$'\n'* ]]; then
    echo "Quantification reference requires a bindable manifest directory: ${representative_inputs}" >&2
    exit 1
  fi
  mode_transcriptome_assembly=metadata
  if [[ "${assembly_method:-auto}" == [Mm][Ii][Nn][Tt][Xx] ]]; then assembly_method=auto; fi
  kallisto_reference=species_transcript
  run_amalgkit_getfastq=1
  run_amalgkit_quant=1
  run_amalgkit_merge=1
  remove_amalgkit_fastq_after_completion=1
  delete_tmp_dir=1
  run_amalgkit_metadata_or_integrate=0
  run_assembly=0
  run_longestcds=0
  run_longestcds_fx2tab=0
  run_longestcds_mmseqs2taxonomy=0
  run_longestcds_contamination_removal=0
  run_busco_isoforms=0
  run_busco_longest_cds=0
  run_busco_contamination_removed_longest_cds=0
  run_assembly_stat=0
  run_multispecies_summary=0
elif [[ "${quantification_only:-0}" != 0 ]]; then
  echo "quantification_only must be 0 or 1." >&2
  exit 1
elif [[ "${assembly_method:-auto}" == [Mm][Ii][Nn][Tt][Xx] ]]; then
  # No AMALGKIT cache, admission pool or site-specific prefetch mounts.
  transcriptome_getfastq_cache_dir=""
  getfastq_io_slots=0
  run_amalgkit_getfastq=0
fi

# Keep a reviewed metadata cohort under workspace/input while writing all
# generated artifacts to the selected workspace/output. Existing project
# configuration blocks need no edit to use the registered environment override.
transcriptome_metadata_input_subdir="${transcriptome_metadata_input_subdir:-${GG_TRANSCRIPTOME_METADATA_INPUT_SUBDIR:-amalgkit_metadata}}" # Relative metadata cohort under workspace/input; outputs remain under this workspace/output.
if ! transcriptome_metadata_input_root "${gg_workspace_dir%/}/input" \
  "${transcriptome_metadata_input_subdir}" >/dev/null; then
  exit 1
fi

# Retained editable blocks may predate these settings. Only forward the
# container path, and bind the private directory returned by the helper.
getfastq_io_pool_host=""
if [[ "${getfastq_io_slots-0}" != 0 ]]; then
  getfastq_io_python="${GG_BOOTSTRAP_PYTHON:-$(gg_find_python_exec)}" || {
    echo "getfastq I/O admission requires Python on the host." >&2
    exit 1
  }
  if ! getfastq_io_pool_host=$("${getfastq_io_python}" "${gg_support_dir}/getfastq_io.py" \
    --slots="${getfastq_io_slots}" --psi="${getfastq_io_psi-0}" \
    --wait-seconds="${getfastq_io_wait_seconds-86400}" --prepare-pool="${getfastq_io_dir-}") || \
    [[ "${getfastq_io_pool_host}" != /* ]]; then
    echo "Cannot prepare the getfastq I/O pool. GG_TRANSCRIPTOME_GETFASTQ_IO_DIR must name an existing absolute host directory." >&2
    exit 1
  fi
  getfastq_io_dir=/gg_getfastq_io
else
  getfastq_io_dir=""
fi

# The container normally binds only the selected workspace. Bind an explicitly
# configured getfastq cache at a stable in-container path so a cache outside the
# workspace remains visible to Apptainer/Singularity/Docker jobs.
if [[ -n "${transcriptome_getfastq_cache_dir}" ]]; then
  if [[ "${transcriptome_getfastq_cache_dir}" != /* || \
    "${transcriptome_getfastq_cache_dir}" == *[:,]* || \
    "${transcriptome_getfastq_cache_dir}" == *$'\n'* || \
    "${transcriptome_getfastq_cache_dir}" == */.. || \
    "${transcriptome_getfastq_cache_dir}" == */../* ]]; then
    echo "transcriptome_getfastq_cache_dir must be an absolute path without colons, commas, newlines or parent traversal." >&2
    exit 1
  fi
  transcriptome_getfastq_cache_dir_host="${transcriptome_getfastq_cache_dir%/}"
  if [[ -z "${transcriptome_getfastq_cache_dir_host}" || \
    "${transcriptome_getfastq_cache_dir_host}" == "/" ]]; then
    echo "transcriptome_getfastq_cache_dir must not be the filesystem root." >&2
    exit 1
  fi
  transcriptome_assembly_output_host="${gg_workspace_dir%/}/output/transcriptome_assembly"
  case "${transcriptome_getfastq_cache_dir_host}" in
    "${transcriptome_assembly_output_host}"|"${transcriptome_assembly_output_host}"/*)
      echo "transcriptome_getfastq_cache_dir must be outside the host transcriptome_assembly output: ${transcriptome_getfastq_cache_dir_host}" >&2
      exit 1
      ;;
  esac
  if [[ -e "${transcriptome_getfastq_cache_dir_host}" && \
    ( ! -d "${transcriptome_getfastq_cache_dir_host}" || -L "${transcriptome_getfastq_cache_dir_host}" ) ]]; then
    echo "transcriptome_getfastq_cache_dir is not a real directory: ${transcriptome_getfastq_cache_dir_host}" >&2
    exit 1
  fi
  transcriptome_getfastq_cache_dir="/gg_transcriptome_getfastq_cache"
fi

# Forward config variables (including external overrides) into container environment.
forward_config_vars_to_container_env "${gg_entrypoint_name}" "delete_tmp_dir" \
  "transcriptome_getfastq_cache_dir" \
  "transcriptome_tmp_retention_days" "transcriptome_tmp_max_dirs" \
  "transcriptome_tmp_max_bytes" "transcriptome_tmp_max_files"
if ! gg_entrypoint_prepare_container_runtime 0; then
  exit 1
fi
# Detect the site on the host, after runtime preparation resets bind mounts.
# Always clear the internal path, including for a launch from another job.
export gg_nig_dra_root=""
case "${amalgkit_nig_local_sra:-1}" in
  0|1) ;;
  *) echo "amalgkit_nig_local_sra must be 0 or 1." >&2; exit 1 ;;
esac
if [[ "${amalgkit_nig_local_sra:-1}" == 1 && "${run_amalgkit_getfastq:-0}" == 1 && \
      "${amalgkit_use_prefetched_reads:-0}" == 0 && "${amalgkit_read_source_format:-auto}" != fastq && \
      "${mode_transcriptome_assembly:-auto}" != fastq && "$(gg_detect_site_profile)" == nig ]]; then
  for nig_dra_host in /usr/local/shared_data/dra /usr/local/resources/dra; do
    [[ -d "${nig_dra_host}" && ! -L "${nig_dra_host}" && -r "${nig_dra_host}" && -x "${nig_dra_host}" ]] || continue
    nig_dra_bind="${nig_dra_host}:/gg_nig_dra:ro"
    if ! gg_container_bind_destination_exists "${nig_dra_bind}"; then
      gg_add_container_bind_mount "${nig_dra_bind}"
      gg_nig_dra_root=/gg_nig_dra
    fi
    break
  done
  if [[ -z "${gg_nig_dra_root}" ]]; then
    echo "NIG DRA unavailable. Using normal AMALGKIT acquisition."
  fi
fi
gg_export_var_to_container_env_if_set gg_nig_dra_root
if [[ "${quantification_only:-0}" == 1 ]]; then
  gg_add_container_bind_mount "${quantification_reference_root}:${quantification_reference_root}:ro"
fi
if [[ -n "${getfastq_io_pool_host:-}" ]]; then
  if gg_container_bind_destination_exists "${getfastq_io_pool_host}:${getfastq_io_dir}"; then
    echo "Reserved getfastq I/O mount ${getfastq_io_dir} is already configured." >&2
    exit 1
  fi
  gg_add_container_bind_mount "${getfastq_io_pool_host}:${getfastq_io_dir}"
fi
if [[ -n "${transcriptome_getfastq_cache_dir_host:-}" ]]; then
  mkdir -p -- "${transcriptome_getfastq_cache_dir_host}"
  if [[ -L "${transcriptome_getfastq_cache_dir_host}" || ! -d "${transcriptome_getfastq_cache_dir_host}" ]]; then
    echo "Refusing an unsafe transcriptome getfastq cache directory: ${transcriptome_getfastq_cache_dir_host}" >&2
    exit 1
  fi
  gg_add_container_bind_mount "${transcriptome_getfastq_cache_dir_host}:/gg_transcriptome_getfastq_cache"
  echo "Persistent transcriptome getfastq cache bind: ${transcriptome_getfastq_cache_dir_host} -> ${transcriptome_getfastq_cache_dir}"
fi
gg_entrypoint_activate_container_runtime

gg_entrypoint_enter_workspace
gg_runtime_core_script="$(gg_prepare_entrypoint_runtime_snapshot "${gg_entrypoint_name}" "${gg_core_dir}/gg_transcriptome_generation_core.sh")"
gg_run_container_shell_script "${gg_container_image_path}" "${gg_runtime_core_script}"
gg_require_versions_dump "${gg_entrypoint_name}"

echo "$(date): Ending"
