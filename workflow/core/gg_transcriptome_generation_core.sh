#!/usr/bin/env bash
if [[ "${GG_CORE_SOURCE_ONLY:-0}" != "1" ]]; then
  set -euo pipefail
fi

gg_core_bootstrap="/script/support/gg_core_bootstrap.sh"
if [[ ! -s "${gg_core_bootstrap}" ]]; then
  gg_core_bootstrap="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)/../support/gg_core_bootstrap.sh"
fi
# shellcheck disable=SC1090
source "${gg_core_bootstrap}"
unset gg_core_bootstrap
# shellcheck disable=SC1090
source "$(gg_resolve_core_support_dir "${BASH_SOURCE[0]:-$0}")/gg_amalgkit_runtime.sh"
if [[ "${GG_CORE_SOURCE_ONLY:-0}" != "1" ]]; then
gg_source_common_params_from_core "${BASH_SOURCE[0]:-$0}"

### Start: Job-supplied configuration ###
# Configuration variables are provided by gg_transcriptome_generation_entrypoint.sh.
busco_lineage="${busco_lineage:-${GG_COMMON_BUSCO_LINEAGE:-auto}}"
representative_inputs="${representative_inputs:-${GG_COMMON_REPRESENTATIVE_INPUTS:-}}"
contamination_removal_rank="${contamination_removal_rank:-domain}"
contamination_removal_target_taxon="${contamination_removal_target_taxon:-}"
### End: Job-supplied configuration ###

### ----------------------------------------------------------------------- ###

### Modify below if you need to add a new analysis or need to fix some bugs ###

gg_bootstrap_core_runtime "${BASH_SOURCE[0]:-$0}" "base" 1 1
genetic_code="${genetic_code:-${GG_COMMON_GENETIC_CODE:-1}}"
# shellcheck disable=SC1090
source "${gg_support_dir}/gg_busco.sh"
delete_tmp_dir=${delete_tmp_dir:-1}
transcriptome_getfastq_cache_dir="${transcriptome_getfastq_cache_dir:-${GG_TRANSCRIPTOME_GETFASTQ_CACHE_DIR:-}}"
transcriptome_tmp_retention_days="${transcriptome_tmp_retention_days:-7}"
transcriptome_tmp_max_dirs="${transcriptome_tmp_max_dirs:-100}"
transcriptome_tmp_max_bytes="${transcriptome_tmp_max_bytes:-1099511627776}"
transcriptome_tmp_max_files="${transcriptome_tmp_max_files:-200000}"
mode_transcriptome_assembly=$(echo "${mode_transcriptome_assembly:-sraid}" | tr '[:upper:]' '[:lower:]')
requested_assembly_method=$(printf '%s' "${assembly_method:-auto}" | tr '[:upper:]' '[:lower:]' | tr '_' '-')
amalgkit_rrna_filter="${amalgkit_rrna_filter:-no}"
amalgkit_ncbi_metadata_max_concurrency="${amalgkit_ncbi_metadata_max_concurrency:-20}"
amalgkit_ncbi_download_max_concurrency="${amalgkit_ncbi_download_max_concurrency:-20}"
amalgkit_aws_download_max_concurrency="${amalgkit_aws_download_max_concurrency:-20}"
amalgkit_gcp_download_max_concurrency="${amalgkit_gcp_download_max_concurrency:-20}"
amalgkit_gsa_download_max_concurrency="${amalgkit_gsa_download_max_concurrency:-2}"
amalgkit_use_prefetched_reads="${amalgkit_use_prefetched_reads:-0}"
amalgkit_read_source_format="${amalgkit_read_source_format:-auto}"
amalgkit_allow_read_format_fallback="${amalgkit_allow_read_format_fallback:-auto}"
amalgkit_quant_backend="${amalgkit_quant_backend:-auto}"
amalgkit_oarfish_seq_tech="${amalgkit_oarfish_seq_tech:-auto}"
amalgkit_oarfish_options="${amalgkit_oarfish_options:-}"
amalgkit_sra_strategy_query="${amalgkit_sra_strategy_query:-\"RNA-seq\"[Strategy] OR \"EST\"[Strategy] OR \"CLONE\"[Strategy]}"
busco_lineage_resolved=""
contamination_removal_rank_for_remove_contaminated_sequences="$(
  gg_normalize_contamination_removal_rank_for_remove_contaminated_sequences "${contamination_removal_rank}"
)"
contamination_removal_rank_for_amalgkit="$(
  gg_normalize_contamination_removal_rank_for_amalgkit "${contamination_removal_rank}"
)"
effective_assembly_method=""
detected_metadata_run_count=0
detected_short_read_run_count=0
detected_pacbio_run_count=0
detected_ont_cdna_run_count=0
detected_ont_direct_rna_run_count=0
detected_long_read_unknown_run_count=0
detected_has_long_reads=0
detected_has_short_reads=0
detected_has_pacbio=0
detected_has_ont=0
detected_has_ont_cdna=0
detected_has_ont_direct_rna=0
detected_has_long_read_unknown=0
detected_input_class="unknown"
detected_metadata_instrument_field="none"
classified_short_single_fastq_files=()
classified_short_left_fastq_files=()
classified_short_right_fastq_files=()
classified_long_fastq_files=()
classified_pacbio_fastq_files=()
classified_ont_fastq_files=()
getfastq_content_validated=0
getfastq_content_validation_fingerprint=""
quant_fastq_proof=""
getfastq_cache_enabled=0
getfastq_cache_reused=0
transcriptome_tmp_lock_fd=""
transcriptome_species_lock_token=""
fi

# Named stage functions for gg_transcriptome_generation_core.sh.
# This file is sourced by workflow/core/gg_transcriptome_generation_core.sh.

discover_native_fastq_files() {
  # Shared by analysis and container-side launch qualification. Validate the
  # complete shallow inventory before publishing any paths to the caller.
  python - "$1" "${2:-files}" <<'PY'
import os
import stat
import sys
from pathlib import Path

root = Path(sys.argv[1])
try:
    mode = sys.argv[2]
    if mode not in {'files', 'paired', 'provenance'}:
        raise ValueError(f"Unknown FASTQ discovery output mode: {mode}")
    if root.is_symlink() or not root.is_dir():
        raise ValueError(f"FASTQ input directory must be a physical directory: {root}")
    selected = []
    provenance = []
    for path in sorted(root.iterdir()):
        if path.name.startswith('.') or not path.name.endswith(('.fq', '.fastq', '.fq.gz', '.fastq.gz')):
            continue
        if '\n' in str(path) or '\r' in str(path):
            raise ValueError(f"FASTQ input path contains a line break: {path!s}")
        info = path.stat()
        if not stat.S_ISREG(info.st_mode):
            if path.is_symlink():
                raise ValueError(f"FASTQ input symlink does not resolve to a regular file: {path}")
            continue
        if not os.access(path, os.R_OK):
            raise ValueError(f"FASTQ input is not readable in the current runtime: {path}")
        with path.open('rb') as handle:
            handle.read(1)
        selected.append(str(path))
        if mode == 'provenance':
            target = str(path.resolve(strict=True))
            if '\n' in target or '\r' in target:
                raise ValueError(f"FASTQ target path contains a line break: {target!s}")
            index = len(selected)
            provenance.extend(('--input', f'fastq_{index}={target}',
                               '--parameter', f'fastq_name_{index}={path.name}'))
    if mode == 'paired':
        from amalgkit.integrate import parse_fastq_basename, resolve_run_fastq_layout, validate_paired_fastq_structure

        runs = {}
        for path in selected:
            name = Path(path).name
            run, mate = parse_fastq_basename(name)
            runs.setdefault(run, []).append(dict(path=path, mate=mate, basename=name))
        for run, records in runs.items():
            layout, first, second = resolve_run_fastq_layout(run, records)
            if layout == 'paired' and not validate_paired_fastq_structure(first, second, run, max_records=4096):
                raise ValueError(f"Empty paired-end FASTQ input for {run}")
except (OSError, ValueError) as exc:
    print(f"Native FASTQ input discovery failed: {exc}", file=sys.stderr)
    raise SystemExit(1) from exc
for value in provenance if mode == 'provenance' else selected:
    print(value)
PY
}

discover_verified_native_fastq_files() {
  discover_native_fastq_files "$1" paired
}

validate_native_fastq_provenance_bindings() {
  local actual
  actual=$(discover_native_fastq_files "$1" provenance) || return $?
  if [[ "${actual}" != "$2" ]]; then
    echo "Native FASTQ input bindings changed during metadata generation; provenance was not published." >&2
    return 1
  fi
}

resolve_busco_lineage_for_current_species() {
  if [[ -n "${busco_lineage_resolved}" ]]; then
    return 0
  fi
  if ! busco_lineage_resolved=$(gg_resolve_busco_lineage "${gg_workspace_dir}" "${busco_lineage}" "${sp_ub}"); then
    echo "Failed to resolve BUSCO lineage for species ${sp_ub} from request: ${busco_lineage}" >&2
    return 1
  fi
  echo "Resolved BUSCO lineage for ${sp_ub}: ${busco_lineage_resolved}"
}

capture_busco_failure_context() {
  local stage_key=$1
  local input_fasta=$2
  local stderr_log=$3
  local repro_dir=""

  repro_dir="${dir_transcriptome_assembly_output}/busco_repro/${sp_ub}/${stage_key}"
  echo "Capturing BUSCO repro artifacts to: ${repro_dir}"
  # Keep a standalone, plain FASTA in the repro bundle, even for linked inputs.
  if [[ "${input_fasta}" == *.gz ]]; then
    seqkit seq --threads "${GG_TASK_CPUS}" "${input_fasta}" --out-file "${input_fasta%.gz}" || return 1
    input_fasta=${input_fasta%.gz}
  fi
  capture_busco_repro_artifacts \
    "${repro_dir}" \
    "${input_fasta}" \
    "./busco_tmp" \
    "${busco_lineage_resolved}" \
    "${stage_key}" \
    "${stderr_log}"
}

cleanup_busco_stage_temp_artifacts() {
  local input_fasta=$1
  rm -rf -- "./busco_tmp"
  rm -f -- "${input_fasta}" "${input_fasta%.gz}"
  rm -f -- "./busco_tmp.stderr.log"
}

run_busco_with_capture() {
  local stage_key=$1
  local input_fasta=$2
  local stderr_log="./busco_tmp.stderr.log"

  if [[ -e "./busco_tmp" ]]; then
    rm -rf -- "./busco_tmp"
  fi
  if [[ -e "${stderr_log}" ]]; then
    rm -f -- "${stderr_log}"
  fi

  if ! gg_run_busco_with_metaeuk_modified_fas_compat \
    --in "${input_fasta}" \
    --mode transcriptome \
    --out "busco_tmp" \
    --cpu "${GG_TASK_CPUS}" \
    --force \
    --evalue 1e-03 \
    --limit 20 \
    --lineage_dataset "${dir_busco_lineage}" \
    --download_path "${dir_busco_db}" \
    --offline \
    2> >(tee "${stderr_log}" >&2); then
    if gg_busco_stderr_matches_known_metaeuk_modified_fas_bug "${stderr_log}"; then
      echo "BUSCO hit the known MetaEuk transcriptome bug for ${stage_key}. Capturing repro artifacts and continuing without BUSCO outputs."
      capture_busco_failure_context "${stage_key}" "${input_fasta}" "${stderr_log}" || return 1
      return 10
    fi
    echo "BUSCO failed for ${stage_key}. Capturing repro artifacts."
    capture_busco_failure_context "${stage_key}" "${input_fasta}" "${stderr_log}" || return 1
    return 1
  fi

  return 0
}

invalidate_cached_query_table_if_prefix_mismatch() {
  local table_file=$1
  local expected_prefix=$2
  local label=$3
  local header_lines=${4:-0}
  local first_query=""
  local first_query_species=""
  local expected_species=""

  if [[ ! -s "${table_file}" ]]; then
    return 0
  fi
  first_query=$(awk -F '\t' -v skip="${header_lines}" 'NR > skip && $1 != "" { print $1; exit }' "${table_file}")
  if [[ -z "${first_query}" ]]; then
    return 0
  fi
  expected_species=${expected_prefix%_}
  first_query_species=$(gg_species_name_from_path_or_dot "${first_query}")
  if [[ "${first_query_species}" != "${expected_species}" ]]; then
    case "${artifact_stale_policy:-stop}" in
      stop)
        echo "Cached ${label} is inconsistent with the current species prefix ${expected_prefix}." >&2
        echo "First query ID: ${first_query}. No output files were modified." >&2
        echo "Use artifact_stale_policy=rebuild to regenerate or artifact_stale_policy=reuse to keep this output." >&2
        return 3
        ;;
      reuse)
        echo "Warning: reusing ${label} with a mismatched species prefix because artifact_stale_policy=reuse: ${table_file}" >&2
        ;;
      rebuild)
        echo "Regenerating ${label} because its first query (${first_query}) does not match ${expected_prefix}."
        rm -f -- "${table_file}"
        ;;
      *)
        echo "Invalid artifact_stale_policy=${artifact_stale_policy:-}; expected stop, reuse, or rebuild." >&2
        return 2
        ;;
    esac
  fi
}

get_total_fastq_len_from_files() {
  if [[ $# -eq 0 ]]; then
    echo 0
    return 0
  fi

  local sum_len
  sum_len=$(seqkit stats --tabular "$@" \
    | awk -F '\t' '
      NR == 1 {
        for (i = 1; i <= NF; i++) {
          if ($i == "sum_len") {
            col = i
          }
        }
        next
      }
      NR > 1 && col > 0 {
        gsub(/,/, "", $col)
        sum += $col
      }
      END {
        printf "%.0f\n", sum + 0
      }
    ')
  echo "${sum_len}"
}

fastq_num_seqs_from_file() {
  local fastq_path=$1
  local num_seqs=""

  if ! num_seqs=$(seqkit stats --tabular "${fastq_path}" \
    | awk -F '\t' '
      NR == 1 {
        for (i = 1; i <= NF; i++) {
          if ($i == "num_seqs") {
            col = i
          }
        }
        next
      }
      NR > 1 && col > 0 {
        gsub(/,/, "", $col)
        print $col
        exit
      }
    '); then
    echo "Failed to count FASTQ reads with seqkit stats: ${fastq_path}" >&2
    return 1
  fi

  if [[ -z "${num_seqs}" ]]; then
    echo "Failed to parse num_seqs from seqkit stats output: ${fastq_path}" >&2
    return 1
  fi

  printf '%s\n' "${num_seqs}"
}

filter_valid_paired_fastq_files() {
  local report_file=$1
  local left_file=""
  local right_file=""
  local expected_left=""
  local left_count=""
  local right_count=""
  local skipped_count=0
  local -a valid_left=()
  local -a valid_right=()

  printf 'left_fastq\tright_fastq\tleft_reads\tright_reads\treason\n' > "${report_file}"

  for left_file in "${files_left[@]}"; do
    right_file="${left_file%_1.amalgkit.fastq.gz}_2.amalgkit.fastq.gz"
    if [[ ! -f "${right_file}" ]]; then
      printf '%s\t%s\tNA\tNA\tmissing_right\n' "${left_file}" "${right_file}" >> "${report_file}"
      skipped_count=$((skipped_count + 1))
      continue
    fi

    if ! left_count=$(fastq_num_seqs_from_file "${left_file}"); then
      printf '%s\t%s\tNA\tNA\tleft_count_failed\n' "${left_file}" "${right_file}" >> "${report_file}"
      skipped_count=$((skipped_count + 1))
      continue
    fi
    if ! right_count=$(fastq_num_seqs_from_file "${right_file}"); then
      printf '%s\t%s\t%s\tNA\tright_count_failed\n' "${left_file}" "${right_file}" "${left_count}" >> "${report_file}"
      skipped_count=$((skipped_count + 1))
      continue
    fi
    if [[ "${left_count}" != "${right_count}" ]]; then
      printf '%s\t%s\t%s\t%s\tread_count_mismatch\n' "${left_file}" "${right_file}" "${left_count}" "${right_count}" >> "${report_file}"
      skipped_count=$((skipped_count + 1))
      continue
    fi

    valid_left+=("${left_file}")
    valid_right+=("${right_file}")
  done

  for right_file in "${files_right[@]}"; do
    expected_left="${right_file%_2.amalgkit.fastq.gz}_1.amalgkit.fastq.gz"
    if [[ ! -f "${expected_left}" ]]; then
      printf '%s\t%s\tNA\tNA\tmissing_left\n' "${expected_left}" "${right_file}" >> "${report_file}"
      skipped_count=$((skipped_count + 1))
    fi
  done

  files_left=("${valid_left[@]}")
  files_right=("${valid_right[@]}")

  if [[ ${skipped_count} -gt 0 ]]; then
    echo "Excluded ${skipped_count} invalid or orphan paired-end FASTQ file set(s) before transcriptome assembly."
    echo "Paired-end FASTQ validation report: ${report_file}"
  else
    echo "Paired-end FASTQ validation passed for ${#files_left[@]} pair(s)."
  fi

  if [[ ${#files_left[@]} -eq 0 ]]; then
    echo "No valid paired-end FASTQ pairs remain for transcriptome assembly. Exiting."
    return 1
  fi

  return 0
}

csv_join_from_array() {
  local out=""
  local item=""
  for item in "$@"; do
    if [[ -n "${out}" ]]; then
      out="${out},"
    fi
    out="${out}${item}"
  done
  printf '%s\n' "${out}"
}

normalize_amalgkit_download_limit_value() {
  local raw_value=$1
  local option_label=$2
  local normalized_value=""

  normalized_value=$(printf '%s' "${raw_value}" | tr '[:upper:]' '[:lower:]' | tr -d '[:space:]')
  if [[ -z "${normalized_value}" || "${normalized_value}" == "auto" ]]; then
    printf 'auto\n'
    return 0
  fi
  if [[ ! "${normalized_value}" =~ ^[0-9]+$ ]]; then
    echo "Invalid ${option_label}: ${raw_value}. Use a non-negative integer or auto. Exiting." >&2
    exit 1
  fi
  if (( 10#${normalized_value} == 0 )); then
    printf '0\n'
    return 0
  fi
  printf '%d\n' "$((10#${normalized_value}))"
}

build_entrez_or_search_string_from_file() {
  local input_file=$1
  local joined_terms=""

  joined_terms=$(awk '
    {
      line = $0
      gsub(/\r/, "", line)
      gsub(/^[[:space:]]+/, "", line)
      gsub(/[[:space:]]+$/, "", line)
      if (line != "") {
        if (!first) {
          printf " OR "
        }
        printf "%s", line
        first = 0
      }
    }
    END {
      if (first == 0) {
        printf "\n"
      } else {
        exit 1
      }
    }
  ' "${input_file}") || return 1

  printf '(%s)\n' "${joined_terms}"
}

metadata_table_has_data_rows() {
  local table_file=$1

  if [[ ! -s "${table_file}" ]]; then
    return 1
  fi
  [[ $(wc -l < "${table_file}") -gt 1 ]]
}

extract_sraid_metadata_rows_for_species() {
  local metadata_source=$1
  local species_name=$2
  local output_file=$3

  python "${gg_support_dir}/amalgkit_metadata_accessions.py" \
    extract-species "${metadata_source}" "${species_name}" "${output_file}" --qualify-unmarked
}

extract_requested_accessions_missing_from_metadata() {
  local metadata_table=$1
  local accession_file=$2

  python "${gg_support_dir}/amalgkit_metadata_accessions.py" \
    missing \
    "${metadata_table}" \
    "${accession_file}"
}

extract_transcriptomic_rows_for_requested_accessions() {
  local metadata_source=$1
  local accession_file=$2
  local output_file=$3
  local raw_output_file="${output_file}.raw.$$"
  local normalized_output_file="${output_file}.normalized.$$"

  python "${gg_support_dir}/amalgkit_metadata_accessions.py" \
    extract-transcriptomic \
    "${metadata_source}" \
    "${accession_file}" \
    "${raw_output_file}"

  if ! sed -e "s/\t\t\tno\t/\tyes\tyes\tno\t/g" "${raw_output_file}" > "${normalized_output_file}"; then
    rm -f -- "${normalized_output_file}"
    echo "Failed to normalize extracted transcriptomic metadata: ${raw_output_file}" >&2
    return 1
  fi
  if ! mv_out "${normalized_output_file}" "${output_file}"; then
    rm -f -- "${normalized_output_file}"
    echo "Failed to publish extracted transcriptomic metadata: ${output_file}" >&2
    return 1
  fi
  rm -f -- "${raw_output_file}"
}

merge_metadata_tables_by_run() {
  local primary_table=$1
  local extra_table=$2
  local output_file=$3

  python "${gg_support_dir}/amalgkit_metadata_accessions.py" \
    merge-by-run \
    "${primary_table}" \
    "${extra_table}" \
    "${output_file}"
}

repair_private_fastq_metadata_scientific_names() {
  local metadata_file=$1
  local species_label=$2
  local support_dir=$3
  local output_file="${metadata_file}.resolved.$$"

  python - "${metadata_file}" "${species_label}" "${support_dir}" "${output_file}" <<'PY'
import csv
import sys
from pathlib import Path

PLACEHOLDER = "Please add in format: Genus species"

metadata_path = Path(sys.argv[1])
species_label = str(sys.argv[2] or "").strip()
support_dir = Path(sys.argv[3])
output_path = Path(sys.argv[4])

if not metadata_path.exists():
    raise SystemExit("Metadata file was not found: {}".format(metadata_path))
if species_label == "":
    raise SystemExit("Species label is empty; cannot repair private fastq metadata scientific_name values.")
if not support_dir.exists():
    raise SystemExit("Support directory was not found: {}".format(support_dir))

sys.path.insert(0, str(support_dir))
from species_labeling import scientific_name_from_label

fallback_name = scientific_name_from_label(species_label)
fallback_name = str(fallback_name or "").strip()
if fallback_name == "":
    fallback_name = species_label.replace("_", " ").strip()
if fallback_name == "" or fallback_name.lower() == PLACEHOLDER.lower():
    raise SystemExit(
        "Could not derive a fallback scientific_name from species label: {}".format(species_label)
    )

with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    fieldnames = reader.fieldnames
    if not fieldnames:
        raise SystemExit("Metadata table is missing a header: {}".format(metadata_path))
    if "scientific_name" not in fieldnames:
        raise SystemExit("Metadata table is missing required 'scientific_name' column: {}".format(metadata_path))
    rows = list(reader)

replaced_rows = 0
for row in rows:
    scientific_name = str(row.get("scientific_name", "") or "").strip()
    if scientific_name == "" or scientific_name.lower() == PLACEHOLDER.lower():
        row["scientific_name"] = fallback_name
        replaced_rows += 1

output_path.parent.mkdir(parents=True, exist_ok=True)
with output_path.open("wt", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=fieldnames,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({name: row.get(name, "") or "" for name in fieldnames})

if replaced_rows > 0:
    print(
        "Filled {} private fastq metadata row(s) with fallback scientific_name: {}".format(
            replaced_rows,
            fallback_name,
        )
    )
else:
    print("Private fastq metadata already had non-placeholder scientific_name values.")
PY

  mv_out "${output_file}" "${metadata_file}"
}

stage_quant_reference_fasta_aliases() {
  local metadata_file=$1
  local reference_fasta=$2
  local output_dir=$3
  local canonical_prefix=$4
  local support_dir=${5:-${gg_support_dir:-}}
  local taxonomy_dbfile=${6:-${GG_TAXONOMY_DBFILE:-}}
  local audit_file=${7:-}

  python - "${metadata_file}" "${reference_fasta}" "${output_dir}" "${canonical_prefix}" "${support_dir}" "${taxonomy_dbfile}" "${audit_file}" <<'PY'
import csv
import errno
import hashlib
import os
import shutil
import sys
import tempfile
from pathlib import Path

metadata_path = Path(sys.argv[1])
reference_path = Path(sys.argv[2])
output_dir = Path(sys.argv[3])
canonical_prefix = sys.argv[4]
support_dir = Path(sys.argv[5])
taxonomy_dbfile = sys.argv[6] if len(sys.argv) > 6 else ""
audit_file = Path(sys.argv[7]) if len(sys.argv) > 7 and sys.argv[7] else None

if not reference_path.exists():
    raise SystemExit("Reference fasta file was not found: {}".format(reference_path))
if output_dir.exists() and (not output_dir.is_dir()):
    raise SystemExit("Quant fasta staging path is not a directory: {}".format(output_dir))
if not support_dir.exists():
    raise SystemExit("Support directory was not found: {}".format(support_dir))

reference_real_path = reference_path.resolve()
if not reference_real_path.is_file():
    raise SystemExit("Reference fasta path is not a regular file: {}".format(reference_path))
if reference_real_path.stat().st_size == 0:
    raise SystemExit("Reference fasta file is empty: {}".format(reference_path))

fasta_suffixes = (".fasta.gz", ".fa.gz", ".fasta", ".fa")
reference_name_lower = reference_path.name.lower()
reference_suffix = next(
    (suffix for suffix in fasta_suffixes if reference_name_lower.endswith(suffix)),
    "",
)
if reference_suffix == "":
    raise SystemExit(
        "Reference fasta filename has no supported quant suffix: {}".format(reference_path)
    )

sys.path.insert(0, str(support_dir))
from transcriptome_species_aliases import (
    SpeciesAliasError,
    amalgkit_species_prefixes,
    metadata_declared_species_taxid,
    normalize_species_prefix,
    validate_species_alias,
)

canonical_prefix_normalized = normalize_species_prefix(canonical_prefix)
metadata_rows = []

if metadata_path.exists() and metadata_path.stat().st_size > 0:
    with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        if "scientific_name" in fieldnames:
            metadata_rows = [row for row in reader if str(row.get("scientific_name", "") or "").strip()]

if not metadata_rows:
    metadata_rows = [{"scientific_name": canonical_prefix.replace("_", " ")}]

if canonical_prefix_normalized == "":
    raise SystemExit("Could not determine quant reference prefix for species_key: {}".format(canonical_prefix))

resolutions = []
resolution_by_prefix = {}
resolution_by_name_taxid = {}
declared_taxid_by_prefix = {}
try:
    # Species identity is validated with normalized labels/TaxIDs; AMALGKIT
    # discovers references using its separate, case-preserving metadata token.
    metadata_prefixes = amalgkit_species_prefixes(metadata_rows)
    for row in metadata_rows:
        declared_taxid = metadata_declared_species_taxid(row)
        metadata_name = str(row.get("scientific_name", "") or "").strip()
        resolution_key = (metadata_name, declared_taxid)
        resolution = resolution_by_name_taxid.get(resolution_key)
        if resolution is None:
            resolution = validate_species_alias(
                canonical_prefix,
                metadata_name,
                taxonomy_dbfile=taxonomy_dbfile,
                declared_taxid=declared_taxid,
            )
            resolution_by_name_taxid[resolution_key] = resolution
        metadata_prefix = metadata_prefixes[resolution.metadata_scientific_name]
        if declared_taxid:
            previous_taxid = declared_taxid_by_prefix.setdefault(metadata_prefix, declared_taxid)
            if previous_taxid != declared_taxid:
                raise SpeciesAliasError(
                    "Metadata has inconsistent species taxids for {!r}: {!r} and {!r}".format(
                        resolution.metadata_scientific_name,
                        previous_taxid,
                        declared_taxid,
                    )
                )
        if metadata_prefix in resolution_by_prefix:
            continue
        resolution_by_prefix[metadata_prefix] = resolution
        resolutions.append((metadata_prefix, resolution))
except SpeciesAliasError as exc:
    raise SystemExit(str(exc))

output_dir.mkdir(parents=True, exist_ok=True)


def file_digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


reference_digest = None


def verify_existing_alias(alias_path):
    global reference_digest
    if alias_path.is_symlink():
        raise SystemExit("Quant reference alias must not be a symlink: {}".format(alias_path))
    if not alias_path.is_file():
        raise SystemExit("Quant reference alias is not a regular file: {}".format(alias_path))
    if alias_path.stat().st_size == 0:
        raise SystemExit("Quant reference alias is empty: {}".format(alias_path))
    if os.path.samefile(reference_real_path, alias_path):
        return
    if alias_path.stat().st_size != reference_real_path.stat().st_size:
        raise SystemExit("Quant reference path already exists with different content: {}".format(alias_path))
    if reference_digest is None:
        reference_digest = file_digest(reference_real_path)
    if file_digest(alias_path) != reference_digest:
        raise SystemExit("Quant reference path already exists with different content: {}".format(alias_path))


def materialize_regular_alias(alias_path):
    global reference_digest
    if alias_path.exists() or alias_path.is_symlink():
        verify_existing_alias(alias_path)
        return
    try:
        os.link(reference_real_path, alias_path, follow_symlinks=False)
        return
    except FileExistsError:
        verify_existing_alias(alias_path)
        return
    except OSError as exc:
        if exc.errno != errno.EXDEV:
            raise SystemExit(
                "Could not create quant reference hard link {}: {}".format(alias_path, exc)
            )

    temporary_fd, temporary_name = tempfile.mkstemp(
        prefix=".{}.".format(alias_path.name),
        suffix=".tmp",
        dir=str(output_dir),
    )
    temporary_path = Path(temporary_name)
    try:
        with reference_real_path.open("rb") as source_handle:
            with os.fdopen(temporary_fd, "wb") as destination_handle:
                temporary_fd = -1
                shutil.copyfileobj(source_handle, destination_handle, 1024 * 1024)
                destination_handle.flush()
                os.fsync(destination_handle.fileno())
        os.chmod(temporary_path, reference_real_path.stat().st_mode & 0o777)
        if temporary_path.stat().st_size != reference_real_path.stat().st_size:
            raise SystemExit("Atomic quant reference copy has the wrong size: {}".format(alias_path))
        if reference_digest is None:
            reference_digest = file_digest(reference_real_path)
        if file_digest(temporary_path) != reference_digest:
            raise SystemExit("Atomic quant reference copy has different content: {}".format(alias_path))
        try:
            os.link(temporary_path, alias_path, follow_symlinks=False)
        except FileExistsError:
            verify_existing_alias(alias_path)
        except OSError as exc:
            raise SystemExit(
                "Could not atomically publish quant reference copy {}: {}".format(alias_path, exc)
            )
        else:
            try:
                verify_existing_alias(alias_path)
            except BaseException:
                if alias_path.exists() and os.path.samefile(temporary_path, alias_path):
                    alias_path.unlink()
                raise
    finally:
        if temporary_fd >= 0:
            os.close(temporary_fd)
        if temporary_path.exists():
            temporary_path.unlink()


audit_rows = []
for metadata_prefix, resolution in resolutions:
    alias_path = output_dir / "{}_for_kallisto_index{}".format(
        metadata_prefix,
        reference_suffix,
    )
    materialize_regular_alias(alias_path)
    audit_rows.append(
        {
            "canonical_species_key": resolution.canonical_prefix,
            "canonical_scientific_name": resolution.canonical_scientific_name,
            "metadata_scientific_name": resolution.metadata_scientific_name,
            "metadata_prefix": metadata_prefix,
            "declared_taxid": resolution.declared_taxid,
            "resolved_taxid": resolution.resolved_taxid,
            "resolution_method": resolution.method,
            "alias_path": str(alias_path),
            "reference_fasta": str(reference_path),
        }
    )
    print(alias_path.name)

if audit_file is not None:
    audit_file.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "canonical_species_key",
        "canonical_scientific_name",
        "metadata_scientific_name",
        "metadata_prefix",
        "declared_taxid",
        "resolved_taxid",
        "resolution_method",
        "alias_path",
        "reference_fasta",
    ]
    with audit_file.open("wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(audit_rows)
PY
}

prepare_transcriptome_quant_work_dirs() {
  local directory
  for directory in ./fasta ./index ./quant; do
    if [[ "${quantification_only:-0}" == 1 && "${artifact_stale_policy:-stop}" != rebuild ]]; then
      if [[ -L "${directory}" || ( -e "${directory}" && ! -d "${directory}" ) ]]; then
        echo "Unsafe transcriptome quantification work directory: ${directory}" >&2
        return 1
      fi
      ensure_dir "${directory}" || return $?
    else
      recreate_dir "${directory}" || return $?
    fi
  done
}

resolve_transcriptome_quant_metadata() {
  local source=$1
  local getfastq_dir=$2
  local state="${getfastq_dir}/gsa_metadata_state.json"
  if [[ ! -e "${state}" && ! -L "${state}" ]]; then
    printf '%s\n' "${source}"
    return 0
  fi
  python - "${source}" "${getfastq_dir}" <<'PY_METADATA'
import os
import sys

from amalgkit.gsa_snapshot import verified_gsa_snapshot

source, getfastq_dir = sys.argv[1:]
snapshot = verified_gsa_snapshot(getfastq_dir, source)
if snapshot == source:
    raise SystemExit("GSA measured metadata does not match the selected source: " + source)
print(os.path.abspath(snapshot))
PY_METADATA
}

stage_amalgkit_merge_metadata_for_species() {
  local metadata_file=$1
  local output_file=$2
  local canonical_prefix=$3
  local support_dir=${4:-${gg_support_dir:-}}
  local taxonomy_dbfile=${5:-${GG_TAXONOMY_DBFILE:-}}

  python - "${metadata_file}" "${output_file}" "${canonical_prefix}" "${support_dir}" "${taxonomy_dbfile}" <<'PY'
import csv
import sys
from pathlib import Path

metadata_path = Path(sys.argv[1])
output_path = Path(sys.argv[2])
canonical_prefix = sys.argv[3]
support_dir = Path(sys.argv[4])
taxonomy_dbfile = sys.argv[5]

if not metadata_path.exists():
    raise SystemExit("Metadata file was not found: {}".format(metadata_path))
if not support_dir.exists():
    raise SystemExit("Support directory was not found: {}".format(support_dir))

sys.path.insert(0, str(support_dir))
from transcriptome_species_aliases import (
    SpeciesAliasError,
    amalgkit_species_prefix,
    amalgkit_species_prefixes,
    metadata_declared_species_taxid,
    validate_species_alias,
)

with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    fieldnames = reader.fieldnames
    if not fieldnames:
        raise SystemExit("Metadata table is missing a header: {}".format(metadata_path))
    if "scientific_name" not in fieldnames:
        raise SystemExit("Metadata table is missing required 'scientific_name' column: {}".format(metadata_path))
    rows = list(reader)

try:
    amalgkit_species_prefixes(rows)
    resolution_by_name_taxid = {}
    for row in rows:
        metadata_name = str(row.get("scientific_name", "") or "").strip()
        declared_taxid = metadata_declared_species_taxid(row)
        resolution_key = (metadata_name, declared_taxid)
        resolution = resolution_by_name_taxid.get(resolution_key)
        if resolution is None:
            resolution = validate_species_alias(
                canonical_prefix,
                metadata_name,
                taxonomy_dbfile=taxonomy_dbfile,
                declared_taxid=declared_taxid,
            )
            resolution_by_name_taxid[resolution_key] = resolution
        row["scientific_name"] = resolution.canonical_scientific_name
        if "species_token" in fieldnames:
            # Merge intentionally collapses aliases onto one species; its token
            # must follow the staged name rather than each quant reference.
            row["species_token"] = amalgkit_species_prefix(resolution.canonical_scientific_name)
except SpeciesAliasError as exc:
    raise SystemExit(str(exc))

output_path.parent.mkdir(parents=True, exist_ok=True)
with output_path.open("wt", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=fieldnames,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({name: row.get(name, "") or "" for name in fieldnames})
PY
}

# A completed merge keeps its on-disk format when a workspace is resumed.
amalgkit_matrix_path() {
  local plain=$1
  case "${gzip_final_outputs:-1}" in
    0|1) ;;
    *) echo "gzip_final_outputs must be 0 or 1." >&2; return 1 ;;
  esac
  if [[ -e "${plain}" && -e "${plain}.gz" ]]; then
    echo "Ambiguous merge outputs: ${plain} and ${plain}.gz" >&2
    return 1
  fi
  if [[ -e "${plain}.gz" || ( ! -e "${plain}" && ${gzip_final_outputs:-1} == 1 ) ]]; then
    printf '%s.gz\n' "${plain}"
  else
    printf '%s\n' "${plain}"
  fi
}

# Check before each stage that needs work, reusing the cached merge help.
prepare_amalgkit_merge_options() {
  merge_root="./merge"
  merge_suffix=""
  merge_options=()
  # Resumed workspaces can contain a mix of existing plain and gzip matrices.
  if [[ ${run_amalgkit_merge} -eq 1 && "${file_amalgkit_merge_efflen}" == *.gz &&
        "${file_amalgkit_merge_count}" == *.gz && "${file_amalgkit_merge_tpm}" == *.gz ]]; then
    merge_root="./merge_gzip_matrices"
    merge_suffix=".gz"
    merge_options+=(--gzip-matrices)
    require_amalgkit_supported_options merge "${merge_options[@]}"
  fi
}

publish_amalgkit_matrix() {
  local src=$1 dest=$2 staged
  [[ -s "${src}" ]] || { echo "Missing or empty merge matrix: ${src}" >&2; return 1; }
  if [[ "${src}" == *.gz ]]; then
    [[ "${dest}" == *.gz ]] && gzip -t -- "${src}" || return 1
    mv_out "${src}" "${dest}"
    return $?
  fi
  if [[ "${dest}" != *.gz ]]; then
    mv_out "${src}" "${dest}"
    return $?
  fi
  ensure_parent_dir "${dest}" || return 1
  staged=$(mktemp "${dest}.tmp.XXXXXXXX") || return 1
  if ! gzip -n -1 -c -- "${src}" > "${staged}" || ! mv_out "${staged}" "${dest}"; then
    rm -f -- "${staged}"
    return 1
  fi
}

resolve_amalgkit_merge_output_prefix() {
  local metadata_file=$1
  local merge_dir=$2
  local canonical_prefix=$3
  local support_dir=${4:-${gg_support_dir:-}}

  python - "${metadata_file}" "${merge_dir}" "${canonical_prefix}" "${support_dir}" "${5:-}" <<'PY'
import csv
import sys
from pathlib import Path

metadata_path = Path(sys.argv[1])
merge_dir = Path(sys.argv[2])
canonical_prefix = sys.argv[3]
support_dir = Path(sys.argv[4])
sys.path.insert(0, str(support_dir))
from transcriptome_species_aliases import SpeciesAliasError, amalgkit_species_prefix, amalgkit_species_prefixes

metadata_rows = []

if metadata_path.exists() and metadata_path.stat().st_size > 0:
    with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        metadata_rows = list(reader)

try:
    canonical_prefix_normalized = amalgkit_species_prefix(canonical_prefix)
    metadata_prefixes = list(dict.fromkeys(amalgkit_species_prefixes(metadata_rows).values()))
except SpeciesAliasError as exc:
    raise SystemExit(str(exc))

if len(metadata_prefixes) > 1:
    raise SystemExit(
        "Metadata contains multiple scientific_name prefixes for one GeneGalleon species_key '{}': {}".format(
            canonical_prefix_normalized,
            ", ".join(metadata_prefixes),
        )
    )

prefix = metadata_prefixes[0] if metadata_prefixes else canonical_prefix_normalized
suffix = sys.argv[5] if len(sys.argv) > 5 else ""
candidate = merge_dir / prefix / f"{prefix}_eff_length.tsv{suffix}"
if candidate.is_file() and candidate.stat().st_size > 0:
    print(prefix)
    raise SystemExit(0)

raise SystemExit(1)
PY
}

run_amalgkit_metadata_query() {
  local search_string=$1
  local metadata_cmd=()

  echo "Entrez search string: ${search_string}"
  echo "amalgkit metadata NCBI metadata max concurrency: ${amalgkit_ncbi_metadata_max_concurrency}"
  require_amalgkit_supported_options "metadata" "--download_lock_dir" "--ncbi_metadata_max_concurrency"

  metadata_cmd=(
    amalgkit metadata
    --out_dir "./"
    --download_dir "${dir_amalgkit_download_dir}"
    --download_lock_dir "${dir_amalgkit_download_lock_dir}"
    --search_string "${search_string}"
    --ncbi_metadata_max_concurrency "${amalgkit_ncbi_metadata_max_concurrency}"
  )
  "${metadata_cmd[@]}"
}

validate_transcriptome_tmp_limits() {
  local variable_name=""
  local variable_value=""
  for variable_name in \
    transcriptome_tmp_retention_days \
    transcriptome_tmp_max_dirs \
    transcriptome_tmp_max_bytes \
    transcriptome_tmp_max_files
  do
    variable_value="${!variable_name:-}"
    if [[ ! "${variable_value}" =~ ^[0-9]+$ ]]; then
      echo "Invalid ${variable_name}=${variable_value}; expected a non-negative integer." >&2
      return 1
    fi
  done
}

cleanup_transcriptome_tmp() {
  local tmp_root=$1
  local current_tmp_name=${2:-}
  [[ -n "${tmp_root}" && "${tmp_root}" != "/" ]] || return 0
  [[ -d "${tmp_root}" && ! -L "${tmp_root}" ]] || return 0

  # Each task directory is protected by an active lock while its core runs.
  # An idle run is removable only when that lock can be acquired.
  python - "${tmp_root}" "${current_tmp_name}" \
    "${transcriptome_tmp_retention_days}" \
    "${transcriptome_tmp_max_dirs}" \
    "${transcriptome_tmp_max_bytes}" \
    "${transcriptome_tmp_max_files}" <<'PY'
import fcntl
import os
import pathlib
import re
import shutil
import sys
import tempfile
import time

root = pathlib.Path(sys.argv[1])
current_name = sys.argv[2]
retention_days, max_dirs, max_bytes, max_files = (int(value) for value in sys.argv[3:7])
if root.is_symlink() or not root.is_dir():
    raise SystemExit(0)

pattern = re.compile(r"^[0-9]+_.+$")
now = time.time()
cutoff = now - retention_days * 86400 if retention_days > 0 else None
entries = []

for candidate in sorted(root.iterdir()):
    if candidate.name == current_name or candidate.is_symlink() or not candidate.is_dir():
        continue
    if not pattern.fullmatch(candidate.name):
        continue
    lock_path = candidate / ".gg_active.lock"
    try:
        candidate_mtime = candidate.stat().st_mtime
    except (FileNotFoundError, OSError):
        continue
    fd = None
    try:
        fd = os.open(lock_path, os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW, 0o600)
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except (BlockingIOError, OSError):
        if fd is not None:
            os.close(fd)
        continue
    try:
        # Creating the lock can update the directory mtime. Use the timestamp
        # captured before locking so an old failed run does not become immortal.
        newest = candidate_mtime
        total_bytes = 0
        total_files = 0
        for path in candidate.rglob("*"):
            if path == lock_path:
                continue
            if path.is_symlink():
                continue
            stat_result = path.stat()
            newest = max(newest, stat_result.st_mtime)
            if path.is_file():
                total_files += 1
                total_bytes += stat_result.st_size
        entries.append((candidate, fd, newest, total_bytes, total_files))
    except (FileNotFoundError, OSError):
        if fd is not None:
            os.close(fd)

limited = max_dirs > 0 or max_bytes > 0 or max_files > 0
keep = set()
kept_bytes = 0
kept_files = 0
for candidate, _, _, size, files in sorted(entries, key=lambda item: (-item[2], item[0].name)):
    if max_dirs > 0 and len(keep) >= max_dirs:
        continue
    if max_bytes > 0 and kept_bytes + size > max_bytes:
        continue
    if max_files > 0 and kept_files + files > max_files:
        continue
    keep.add(candidate)
    kept_bytes += size
    kept_files += files

closed = set()
try:
    for candidate, fd, newest, _, _ in entries:
        expired = cutoff is not None and newest < cutoff
        excess = limited and candidate not in keep
        if expired or excess:
            # Unlinking our own open lock creates a .nfs file on NFS. Move the
            # exclusively held tree away first, then close before deleting it.
            retired = pathlib.Path(tempfile.mkdtemp(prefix=".gg-tmp-retire-", dir=root))
            retired.chmod(0o700)
            candidate.rename(retired / "scratch")
            os.close(fd)
            closed.add(fd)
            shutil.rmtree(retired)
            print("Removed expired transcriptome scratch: {}".format(candidate))
        else:
            os.close(fd)
            closed.add(fd)
finally:
    for _, fd, _, _, _ in entries:
        if fd in closed:
            continue
        try:
            os.close(fd)
        except OSError:
            pass
PY
}

acquire_transcriptome_tmp_lock() {
  local lock_path=${1:-"${dir_tmp}/.gg_active.lock"}
  if [[ -L "$(dirname "${lock_path}")" ]]; then
    echo "Unsafe transcriptome lock directory: ${lock_path}" >&2
    return 1
  fi
  if [[ -e "${lock_path}" && ! -f "${lock_path}" ]] || [[ -L "${lock_path}" ]]; then
    echo "Unsafe transcriptome scratch lock path: ${lock_path}" >&2
    return 1
  fi
  ensure_dir "$(dirname "${lock_path}")"
  exec {transcriptome_tmp_lock_fd}>"${lock_path}"
  if ! flock -n "${transcriptome_tmp_lock_fd}"; then
    echo "Transcriptome scratch directory is already active: ${dir_tmp}" >&2
    exec {transcriptome_tmp_lock_fd}>&-
    transcriptome_tmp_lock_fd=""
    return 1
  fi
}

release_transcriptome_tmp_lock() {
  if [[ "${transcriptome_tmp_lock_fd:-}" =~ ^[0-9]+$ ]]; then
    flock -u "${transcriptome_tmp_lock_fd}" 2>/dev/null || true
    eval "exec ${transcriptome_tmp_lock_fd}>&-" 2>/dev/null || true
    transcriptome_tmp_lock_fd=""
  fi
}

acquire_transcriptome_species_lock() {
  local lock_path=$1
  local owner_pid=${BASHPID:-$$}
  transcriptome_species_lock_path=${lock_path}
  transcriptome_species_lock_helper="$(gg_resolve_core_support_dir "${BASH_SOURCE[0]}")/shared_namespace_lock.py" || return $?
  transcriptome_species_lock_token=$(python "${transcriptome_species_lock_helper}" acquire-exclusive \
    "${lock_path}" --owner-pid "${owner_pid}" --nonblocking) || {
    echo "Could not acquire transcriptome quantification species lock: ${lock_path}" >&2
    return 1
  }
}

release_transcriptome_species_lock_on_exit() {
  local status=$?
  # A terminated core can still have subprocesses unwinding. Leave its owner
  # record available for reconciliation once the scheduler confirms it ended.
  if (( status < 128 )) && [[ -n "${transcriptome_species_lock_token:-}" ]]; then
    python "${transcriptome_species_lock_helper}" release-exclusive \
      "${transcriptome_species_lock_path}" --token "${transcriptome_species_lock_token}" || status=1
  fi
  exit "${status}"
}

retire_transcriptome_tmp() {
  python - "${dir_tmp}" "${transcriptome_tmp_root}" <<'PY'
import os
import pathlib
import re
import sys
import tempfile

source, root = (pathlib.Path(value) for value in sys.argv[1:])
if (not source.is_absolute() or source.is_symlink() or not source.is_dir()
        or source.parent != root or root.is_symlink() or not root.is_dir()
        or not re.fullmatch(r'[0-9]+_.+', source.name)
        or source.stat().st_uid != os.getuid()):
    raise SystemExit('Refusing an unsafe transcriptome scratch retirement')
retired = pathlib.Path(tempfile.mkdtemp(prefix='.gg-tmp-retire-', dir=root))
retired.chmod(0o700)
source.rename(retired / 'scratch')
print(retired)
PY
}

write_getfastq_cache_contract() {
  [[ ${getfastq_cache_enabled:-0} -eq 1 ]] || return 0
  python - "${dir_amalgkit_getfastq_sp}/.getfastq_cache_contract.json" \
    "${sp_ub}" "${file_amalgkit_metadata}" \
    "${getfastq_content_validation_fingerprint:-}" \
    "${amalgkit_rrna_filter}" "${amalgkit_rrna_filter_jobs}" \
    "${amalgkit_rrna_filter_chunk_spots}" "${amalgkit_rrna_filter_memory_limit}" \
    "${amalgkit_contam_filter}" "${contamination_removal_rank_for_amalgkit}" \
    "${amalgkit_read_source_format:-auto}" "${amalgkit_allow_read_format_fallback:-no}" <<'PY'
import hashlib
import json
import os
import pathlib
import sys

contract_path = pathlib.Path(sys.argv[1])
species = sys.argv[2]
metadata_path = pathlib.Path(sys.argv[3])
fingerprint = sys.argv[4]
if metadata_path.is_symlink() or not metadata_path.is_file():
    raise SystemExit("Cannot bind a cache contract to unsafe metadata: {}".format(metadata_path))
digest = hashlib.sha256()
with metadata_path.open("rb") as handle:
    for chunk in iter(lambda: handle.read(1024 * 1024), b""):
        digest.update(chunk)
parameters = {
    "rrna_filter": sys.argv[5],
    "rrna_filter_jobs": sys.argv[6],
    "rrna_filter_chunk_spots": sys.argv[7],
    "rrna_filter_memory_limit": sys.argv[8],
    "contam_filter": sys.argv[9],
    "contam_filter_rank": sys.argv[10],
    "read_name": "trinity",
    "remove_sra": "yes",
    "remove_tmp": "yes",
    "dump_print": "yes",
    "aws": "yes",
    "ncbi": "yes",
    "ena": "yes",
    "redo": "no",
}
if sys.argv[11] != "auto":
    parameters["read_source_format"], parameters["allow_read_format_fallback"] = sys.argv[11:13]
contract = {
    "schema_version": 1,
    "species": species,
    "metadata_sha256": digest.hexdigest(),
    "metadata_size_bytes": metadata_path.stat().st_size,
    "content_stat_fingerprint": fingerprint,
    "parameters": parameters,
    "completion_manifest": "getfastq_completion.json",
}
contract_path.parent.mkdir(parents=True, exist_ok=True)
if contract_path.is_symlink() or (contract_path.exists() and not contract_path.is_file()):
    raise SystemExit("Unsafe getfastq cache contract path: {}".format(contract_path))
temporary = contract_path.with_name("." + contract_path.name + ".part")
with temporary.open("w", encoding="utf-8") as handle:
    json.dump(contract, handle, indent=2, sort_keys=True)
    handle.write("\n")
    handle.flush()
    os.fsync(handle.fileno())
os.replace(temporary, contract_path)
PY
}

validate_getfastq_cache_contract() {
  [[ ${getfastq_cache_enabled:-0} -eq 1 ]] || return 1
  python - "${dir_amalgkit_getfastq_sp}/.getfastq_cache_contract.json" \
    "${sp_ub}" "${file_amalgkit_metadata}" \
    "${amalgkit_rrna_filter}" "${amalgkit_rrna_filter_jobs}" \
    "${amalgkit_rrna_filter_chunk_spots}" "${amalgkit_rrna_filter_memory_limit}" \
    "${amalgkit_contam_filter}" "${contamination_removal_rank_for_amalgkit}" \
    "${amalgkit_read_source_format:-auto}" "${amalgkit_allow_read_format_fallback:-no}" <<'PY'
import hashlib
import json
import pathlib
import sys

contract_path = pathlib.Path(sys.argv[1])
species = sys.argv[2]
metadata_path = pathlib.Path(sys.argv[3])
if contract_path.is_symlink() or not contract_path.is_file():
    raise SystemExit(1)
try:
    contract = json.loads(contract_path.read_text(encoding="utf-8"))
except (OSError, UnicodeError, json.JSONDecodeError):
    raise SystemExit(1)
if contract.get("schema_version") != 1 or contract.get("species") != species:
    raise SystemExit(1)
if metadata_path.is_symlink() or not metadata_path.is_file():
    raise SystemExit(1)
digest = hashlib.sha256()
with metadata_path.open("rb") as handle:
    for chunk in iter(lambda: handle.read(1024 * 1024), b""):
        digest.update(chunk)
if contract.get("metadata_sha256") != digest.hexdigest() or contract.get("metadata_size_bytes") != metadata_path.stat().st_size:
    raise SystemExit(1)
expected = {
    "rrna_filter": sys.argv[4],
    "rrna_filter_jobs": sys.argv[5],
    "rrna_filter_chunk_spots": sys.argv[6],
    "rrna_filter_memory_limit": sys.argv[7],
    "contam_filter": sys.argv[8],
    "contam_filter_rank": sys.argv[9],
    "read_name": "trinity",
    "remove_sra": "yes",
    "remove_tmp": "yes",
    "dump_print": "yes",
    "aws": "yes",
    "ncbi": "yes",
    "ena": "yes",
    "redo": "no",
}
if sys.argv[10] != "auto":
    expected["read_source_format"], expected["allow_read_format_fallback"] = sys.argv[10:12]
if contract.get("parameters") != expected or contract.get("completion_manifest") != "getfastq_completion.json":
    raise SystemExit(1)
manifest = contract_path.parent / "getfastq_completion.json"
if manifest.is_symlink() or not manifest.is_file() or manifest.stat().st_size <= 0:
    raise SystemExit(1)
PY
}

getfastq_cache_is_reusable() {
  local stat_fingerprint=""
  local stored_fingerprint=""
  [[ ${getfastq_cache_enabled:-0} -eq 1 ]] || return 1
  validate_getfastq_cache_contract || return 1
  if ! stat_fingerprint=$(validate_amalgkit_getfastq_completion_manifest_index \
    "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
    "${file_amalgkit_metadata}" yes)
  then
    return 1
  fi
  getfastq_content_validation_fingerprint=${stat_fingerprint}
  getfastq_content_validated=1
  stored_fingerprint=$(python - "${dir_amalgkit_getfastq_sp}/.getfastq_cache_contract.json" <<'PY'
import json
import pathlib
import sys
try:
    value = json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")).get("content_stat_fingerprint", "")
except (OSError, UnicodeError, json.JSONDecodeError):
    value = ""
print(value if isinstance(value, str) else "")
PY
  )
  if [[ -n "${stored_fingerprint}" && "${stored_fingerprint}" == "${stat_fingerprint}" ]]; then
    return 0
  fi
  if ! validate_amalgkit_getfastq_completion_manifest \
    "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
    "${file_amalgkit_metadata}"
  then
    return 1
  fi
  write_getfastq_cache_contract
}

stage_getfastq_outputs_for_resume() {
  local published_entries=()
  local published_entry=""
  local resume_entry=""

  # Admission can still time out after staging. Keep published reads and
  # recovery state in place, even when task scratch disappears at job exit.
  if [[ "${getfastq_io_slots-0}" != 0 ]]; then
    local directory first
    for directory in "${dir_amalgkit_getfastq_sp}" "${dir_tmp}/getfastq"; do
      if [[ -L "${directory}" || ( -e "${directory}" && ! -d "${directory}" ) ]]; then
        echo "Refusing unsafe getfastq staging path: ${directory}" >&2
        return 1
      fi
      [[ -d "${directory}" ]] || continue
      first=$(find "${directory}" -mindepth 1 -print -quit) || return 1
      if [[ -n "${first}" ]]; then
        echo "getfastq I/O admission requires fresh staging. Preserve ${directory} and use GG_TRANSCRIPTOME_GETFASTQ_IO_SLOTS=0 for recovery." >&2
        return 1
      fi
    done
    ensure_dir "${dir_tmp}/getfastq"
    return $?
  fi

  if [[ ${getfastq_cache_enabled:-0} -eq 1 ]]; then
    # Never move a shared cache into task scratch. Rebuild into scratch and
    # atomically replace the cache only after the new manifest validates.
    ensure_dir "${dir_tmp}/getfastq"
    return 0
  fi

  if [[ -L "${dir_tmp}/getfastq" ]]; then
    if ! python - "${dir_tmp}/getfastq" "${dir_amalgkit_getfastq_sp}" <<'PY'
import pathlib
import sys

resume_link = pathlib.Path(sys.argv[1])
published_dir = pathlib.Path(sys.argv[2])
if published_dir.is_symlink():
    raise SystemExit("The published getfastq output path must not be a symlink: {}".format(published_dir))
try:
    resolved_resume = resume_link.resolve(strict=True)
    resolved_published = published_dir.resolve(strict=True)
except (OSError, RuntimeError) as exc:
    raise SystemExit("Cannot safely resolve the getfastq resume symlink: {}".format(exc))
if not resolved_published.is_dir() or resolved_resume != resolved_published:
    raise SystemExit(
        "The getfastq resume symlink does not resolve to the exact published output directory: {} -> {}".format(
            resume_link,
            resolved_resume,
        )
    )
PY
    then
      return 1
    fi
    rm -f -- "${dir_tmp}/getfastq"
    ensure_dir "${dir_tmp}/getfastq"
    echo "Materialized the exact published getfastq symlink as a real resumable work directory."
  elif [[ -e "${dir_tmp}/getfastq" && ! -d "${dir_tmp}/getfastq" ]]; then
    echo "The getfastq resume path exists but is not a directory: ${dir_tmp}/getfastq" >&2
    return 1
  fi

  if [[ ! -d "${dir_tmp}/getfastq" ]]; then
    if [[ -d "${dir_amalgkit_getfastq_sp}" ]]; then
      shopt -s nullglob dotglob
      published_entries=("${dir_amalgkit_getfastq_sp}"/*)
      shopt -u nullglob dotglob
      if [[ ${#published_entries[@]} -gt 0 ]]; then
        ensure_parent_dir "${dir_tmp}/getfastq"
        mv -- "${dir_amalgkit_getfastq_sp}" "${dir_tmp}/getfastq"
        echo "Moved published amalgkit getfastq outputs into the resumable work directory."
        return 0
      fi
    fi
    ensure_dir "${dir_tmp}/getfastq"
  fi

  [[ -d "${dir_amalgkit_getfastq_sp}" ]] || return 0
  shopt -s nullglob dotglob
  published_entries=("${dir_amalgkit_getfastq_sp}"/*)
  shopt -u nullglob dotglob
  for published_entry in "${published_entries[@]}"; do
    resume_entry="${dir_tmp}/getfastq/$(basename "${published_entry}")"
    if [[ -e "${resume_entry}" || -L "${resume_entry}" ]]; then
      echo "Keeping newer resumable getfastq entry and leaving the published conflict in place: ${resume_entry}"
      continue
    fi
    mv -- "${published_entry}" "${resume_entry}"
  done
}

bind_amalgkit_getfastq_completion_manifest() {
  local completion_manifest=$1
  local metadata_tsv=$2
  local quant_proof=${3:-}
  local support_dir
  support_dir=$(gg_resolve_core_support_dir "${BASH_SOURCE[0]:-$0}") || return $?

  python - "${completion_manifest}" "${metadata_tsv}" "${support_dir}" "${GG_TASK_CPUS:-1}" "${quant_proof}" <<'PY'
import csv
import json
import os
import pathlib
import re
import sys

sys.path.insert(0, sys.argv[3])
from fastq_proof import FastqChanged, capture_fastq_identities, proof_fastqs, quant_stats_digest, write_quant_fastq_receipt

manifest_path = pathlib.Path(sys.argv[1])
metadata_path = pathlib.Path(sys.argv[2])
workers = int(sys.argv[4])
quant_proof = sys.argv[5]
if not manifest_path.is_file() or manifest_path.is_symlink() or manifest_path.stat().st_size == 0:
    raise SystemExit("Missing, empty, or symlinked amalgkit getfastq completion manifest: {}".format(manifest_path))
output_root = manifest_path.parent.resolve(strict=True)


def safe_fastq_path(raw_value):
    value = raw_value.get("path", "") if isinstance(raw_value, dict) else raw_value
    value = str(value or "").strip()
    relative = pathlib.PurePosixPath(value)
    if (
        value == ""
        or relative.is_absolute()
        or any(part in ("", ".", "..") for part in relative.parts)
        or not value.endswith(".amalgkit.fastq.gz")
    ):
        raise SystemExit("Completion manifest contains an unsafe FASTQ path: {}".format(value))
    path = output_root.joinpath(*relative.parts)
    resolved = path.resolve(strict=True)
    if os.path.commonpath((str(output_root), str(resolved))) != str(output_root):
        raise SystemExit("Completion manifest FASTQ escapes its output root: {}".format(value))
    if path.is_symlink() or resolved != path:
        raise SystemExit("Completion manifest FASTQ must be a regular non-symlink path: {}".format(value))
    return value, path


def stats_contract(run):
    value = "{}/getfastq_stats.tsv".format(run)
    relative = pathlib.PurePosixPath(value)
    path = output_root.joinpath(*relative.parts)
    try:
        resolved = path.resolve(strict=True)
    except (FileNotFoundError, OSError):
        raise SystemExit("Completed amalgkit run lacks getfastq statistics: {}".format(run))
    if (
        os.path.commonpath((str(output_root), str(resolved))) != str(output_root)
        or path.is_symlink()
        or resolved != path
        or not path.is_file()
        or path.stat().st_size == 0
    ):
        raise SystemExit("Completed amalgkit run has unsafe getfastq statistics: {}".format(run))
    try:
        size, checksum = quant_stats_digest(path, run)
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc))
    return {"path": value, "size": size, "sha256": checksum}


def quarantine_unbound_fastqs(bound_paths):
    for path in sorted(output_root.rglob("*.amalgkit.fastq.gz")):
        if not path.is_file() and not path.is_symlink():
            continue
        relative = path.relative_to(output_root).as_posix()
        if relative in bound_paths:
            continue
        counter = 0
        while True:
            suffix = ".not_in_completion_manifest"
            if counter:
                suffix += ".{}".format(counter)
            backup = path.with_name(path.name + suffix)
            if not backup.exists() and not backup.is_symlink():
                break
            counter += 1
        os.replace(path, backup)
        print("Quarantined FASTQ not referenced by current metadata: {}".format(backup))


with manifest_path.open("rt", encoding="utf-8") as handle:
    manifest = json.load(handle)
if (
    manifest.get("schema_version") != 3
    or manifest.get("status") != "complete"
    or manifest.get("read_source") is not None
    or not isinstance(manifest.get("runs"), list)
):
    raise SystemExit("amalgkit getfastq completion manifest is not complete: {}".format(manifest_path))
with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    if "run" not in (reader.fieldnames or []):
        raise SystemExit("Metadata lacks the run column: {}".format(metadata_path))
    expected_runs = [str(row.get("run", "") or "").strip() for row in reader]
expected_runs = [run for run in expected_runs if run]
if len(expected_runs) != len(set(expected_runs)):
    raise SystemExit("Metadata contains duplicate run IDs: {}".format(metadata_path))

bound_runs = []
pending_files = []
seen_runs = set()
seen_paths = set()
run_id_pattern = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}")
for entry in manifest["runs"]:
    if not isinstance(entry, dict):
        raise SystemExit("Completion manifest contains a non-object run entry: {}".format(manifest_path))
    run = str(entry.get("run", "") or "").strip()
    layout = str(entry.get("layout", "") or "").strip().lower()
    outputs = entry.get("outputs")
    fingerprint = str(entry.get("fingerprint", "") or "").strip()
    if (
        run == ""
        or run_id_pattern.fullmatch(run) is None
        or run in seen_runs
        or layout not in {"single", "paired"}
        or re.fullmatch(r"[0-9a-f]{64}", fingerprint) is None
        or not isinstance(outputs, list)
        or not outputs
    ):
        raise SystemExit("Completion manifest contains an incomplete or duplicate run: {}".format(run))
    expected_names = (
        ["{}.amalgkit.fastq.gz".format(run)]
        if layout == "single"
        else [
            "{}_1.amalgkit.fastq.gz".format(run),
            "{}_2.amalgkit.fastq.gz".format(run),
        ]
    )
    output_names = []
    for output in outputs:
        if not isinstance(output, dict):
            raise SystemExit("Completion manifest has an invalid output snapshot for run: {}".format(run))
        output_names.append(str(output.get("name", "") or "").strip())
    if sorted(output_names) != sorted(expected_names) or len(output_names) != len(set(output_names)):
        raise SystemExit("Completion manifest output set differs from the run layout: {}".format(run))
    paths_and_files = [safe_fastq_path("{}/{}".format(run, name)) for name in expected_names]
    paths = [value for value, _ in paths_and_files]
    contracts = [{"path": value} for value in paths]
    pending_files.extend((contract, path) for contract, (_, path) in zip(contracts, paths_and_files))
    if len(paths) != len(set(paths)) or any(path in seen_paths for path in paths):
        raise SystemExit("Completion manifest contains a duplicate FASTQ path for run: {}".format(run))
    seen_runs.add(run)
    seen_paths.update(paths)
    bound_runs.append({
        "run": run,
        "status": "complete",
        "files": contracts,
        "stats": stats_contract(run),
    })
if sorted(seen_runs) != sorted(expected_runs):
    raise SystemExit("Completion manifest run IDs differ from metadata.")
if manifest.get("run_count") != len(bound_runs):
    raise SystemExit("Completion manifest run_count does not match its runs list.")
try:
    identities = capture_fastq_identities(pending_files) if quant_proof else {}
    proofs = proof_fastqs([path for _, path in pending_files], workers)
except FastqChanged as exc:
    raise SystemExit("Completion manifest FASTQ changed while hashing: {}".format(exc))
except OSError as exc:
    raise SystemExit("Completion manifest FASTQ could not be read: {}".format(exc))
for (contract, _), (complete, size, checksum) in zip(pending_files, proofs):
    if not complete:
        raise SystemExit("Completion manifest FASTQ is not a complete gzip/FASTQ: {}".format(contract["path"]))
    contract.update(size=size, sha256=checksum)
quarantine_unbound_fastqs(seen_paths)
if quant_proof:
    try:
        write_quant_fastq_receipt(quant_proof, pending_files, identities)
    except OSError as exc:
        raise SystemExit("Could not retain the verified FASTQ receipt: {}".format(exc))

bound_manifest = {
    "schema_version": 4,
    "status": "complete",
    "read_source": "amalgkit",
    "run_count": len(bound_runs),
    "runs": bound_runs,
}
part = manifest_path.with_name(".getfastq_completion.binding.json.part")
if part.exists() or part.is_symlink():
    part.unlink()
try:
    with part.open("wt", encoding="utf-8") as handle:
        json.dump(bound_manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(part, manifest_path)
finally:
    if part.exists() or part.is_symlink():
        part.unlink()
PY
}

validate_amalgkit_getfastq_completion_manifest() {
  local completion_manifest=$1
  local metadata_tsv=$2
  local quant_proof=${3:-}

  local support_dir
  support_dir=$(gg_resolve_core_support_dir "${BASH_SOURCE[0]:-$0}") || return $?

  python - "${completion_manifest}" "${metadata_tsv}" "${support_dir}" "${GG_TASK_CPUS:-1}" "${quant_proof}" <<'PY'
import csv
import json
import os
import pathlib
import re
import sys

sys.path.insert(0, sys.argv[3])
from fastq_proof import FastqChanged, capture_fastq_identities, proof_fastqs, quant_stats_digest, write_quant_fastq_receipt

manifest_path = pathlib.Path(sys.argv[1])
metadata_path = pathlib.Path(sys.argv[2])
workers = int(sys.argv[4])
quant_proof = sys.argv[5]
if not manifest_path.is_file() or manifest_path.is_symlink() or manifest_path.stat().st_size == 0:
    raise SystemExit("Missing, empty, or symlinked amalgkit getfastq completion manifest: {}".format(manifest_path))
with manifest_path.open("rt", encoding="utf-8") as handle:
    manifest = json.load(handle)
schema_version = manifest.get("schema_version")
legacy_public_original = (
    schema_version == 3 and manifest.get("read_source") == "public-original"
)
if not (
    manifest.get("status") == "complete"
    and (
        legacy_public_original
        or (
            schema_version == 4
            and manifest.get("read_source") in {"amalgkit", "public-original"}
        )
    )
):
    raise SystemExit("amalgkit getfastq completion manifest is not complete: {}".format(manifest_path))
output_root = manifest_path.parent.resolve(strict=True)


def validate_file_contract(contract, run, seen_paths):
    if not isinstance(contract, dict) or set(contract) != {"path", "size", "sha256"}:
        raise SystemExit("Completion manifest has an invalid FASTQ contract for run: {}".format(run))
    value = str(contract.get("path", "") or "").strip()
    relative = pathlib.PurePosixPath(value)
    expected_size = contract.get("size")
    expected_sha256 = str(contract.get("sha256", "") or "")
    if (
        value == ""
        or relative.is_absolute()
        or any(part in ("", ".", "..") for part in relative.parts)
        or not value.endswith(".amalgkit.fastq.gz")
        or not isinstance(expected_size, int)
        or expected_size <= 0
        or re.fullmatch(r"[0-9a-f]{64}", expected_sha256) is None
        or value in seen_paths
    ):
        raise SystemExit("Completion manifest has an unsafe FASTQ contract for run: {}".format(run))
    path = output_root.joinpath(*relative.parts)
    try:
        resolved = path.resolve(strict=True)
    except (FileNotFoundError, OSError):
        raise SystemExit("Completion manifest FASTQ is missing: {}".format(value))
    if (
        os.path.commonpath((str(output_root), str(resolved))) != str(output_root)
        or path.is_symlink()
        or resolved != path
        or not path.is_file()
    ):
        raise SystemExit("Completion manifest FASTQ path changed: {}".format(value))
    if path.stat().st_size != expected_size:
        raise SystemExit("Completion manifest FASTQ content contract changed: {}".format(value))
    seen_paths.add(value)
    return path


def validate_stats_contract(contract, run, seen_paths):
    if not isinstance(contract, dict) or set(contract) != {"path", "size", "sha256"}:
        raise SystemExit("Completion manifest has an invalid stats contract for run: {}".format(run))
    value = str(contract.get("path", "") or "").strip()
    expected_value = "{}/getfastq_stats.tsv".format(run)
    expected_size = contract.get("size")
    expected_sha256 = str(contract.get("sha256", "") or "")
    if (
        value != expected_value
        or not isinstance(expected_size, int)
        or expected_size <= 0
        or re.fullmatch(r"[0-9a-f]{64}", expected_sha256) is None
        or value in seen_paths
    ):
        raise SystemExit("Completion manifest has an unsafe stats contract for run: {}".format(run))
    path = output_root.joinpath(*pathlib.PurePosixPath(value).parts)
    try:
        resolved = path.resolve(strict=True)
    except (FileNotFoundError, OSError):
        raise SystemExit("Completion manifest getfastq statistics are missing: {}".format(value))
    if (
        os.path.commonpath((str(output_root), str(resolved))) != str(output_root)
        or path.is_symlink()
        or resolved != path
        or not path.is_file()
    ):
        raise SystemExit("Completion manifest getfastq statistics path changed: {}".format(value))
    if path.stat().st_size != expected_size:
        raise SystemExit("Completion manifest getfastq statistics content contract changed: {}".format(value))
    try:
        size, checksum = quant_stats_digest(path, run)
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc))
    if size != expected_size or checksum != expected_sha256:
        raise SystemExit("Completion manifest getfastq statistics content contract changed: {}".format(value))
    seen_paths.add(value)


with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    if "run" not in (reader.fieldnames or []):
        raise SystemExit("Metadata lacks the run column: {}".format(metadata_path))
    expected_runs = [str(row.get("run", "") or "").strip() for row in reader]
expected_runs = [run for run in expected_runs if run]
if len(expected_runs) != len(set(expected_runs)):
    raise SystemExit("Metadata contains duplicate run IDs: {}".format(metadata_path))

manifest_entries = manifest.get("runs")
if not isinstance(manifest_entries, list):
    raise SystemExit("Completion manifest lacks a runs list: {}".format(manifest_path))
manifest_runs = []
pending_files = []
seen_paths = set()
seen_stats_paths = set()
for entry in manifest_entries:
    expected_entry_keys = (
        {"run", "status", "files"}
        if legacy_public_original
        else {"run", "status", "files", "stats"}
    )
    if not isinstance(entry, dict) or set(entry) != expected_entry_keys:
        raise SystemExit("Completion manifest contains an invalid run contract: {}".format(manifest_path))
    run = str(entry.get("run", "") or "").strip()
    files = entry.get("files")
    if run == "" or entry.get("status") != "complete" or not isinstance(files, list) or not files:
        raise SystemExit("Completion manifest contains an incomplete run contract: {}".format(run))
    for contract in files:
        path = validate_file_contract(contract, run, seen_paths)
        pending_files.append((contract, path))
    if not legacy_public_original:
        validate_stats_contract(entry.get("stats"), run, seen_stats_paths)
    manifest_runs.append(run)
if manifest.get("run_count") != len(manifest_runs):
    raise SystemExit("Completion manifest run_count does not match its runs list: {}".format(manifest_path))
if sorted(manifest_runs) != sorted(expected_runs):
    raise SystemExit(
        "Completion manifest run IDs differ from metadata. expected={} observed={}".format(
            ",".join(sorted(expected_runs)),
            ",".join(sorted(manifest_runs)),
        )
    )
if len(manifest_runs) != len(set(manifest_runs)):
    raise SystemExit("Completion manifest contains duplicate run IDs: {}".format(manifest_path))
actual_paths = {
    path.relative_to(output_root).as_posix()
    for path in output_root.rglob("*.amalgkit.fastq.gz")
    if path.is_file() or path.is_symlink()
}
if actual_paths != seen_paths:
    raise SystemExit(
        "Completion manifest FASTQ set differs from files on disk. extra={} missing={}".format(
            ",".join(sorted(actual_paths - seen_paths)),
            ",".join(sorted(seen_paths - actual_paths)),
        )
    )
if not legacy_public_original:
    actual_stats_paths = {
        path.relative_to(output_root).as_posix()
        for path in output_root.rglob("getfastq_stats.tsv")
        if path.is_file() or path.is_symlink()
    }
    if actual_stats_paths != seen_stats_paths:
        raise SystemExit(
            "Completion manifest stats set differs from files on disk. extra={} missing={}".format(
                ",".join(sorted(actual_stats_paths - seen_stats_paths)),
                ",".join(sorted(seen_stats_paths - actual_stats_paths)),
            )
        )

try:
    identities = capture_fastq_identities(pending_files) if quant_proof else {}
    proofs = proof_fastqs([path for _, path in pending_files], workers)
except FastqChanged as exc:
    raise SystemExit("Completion manifest FASTQ changed while validating: {}".format(exc))
except OSError as exc:
    raise SystemExit("Completion manifest FASTQ could not be read: {}".format(exc))
for (contract, _), (complete, size, checksum) in zip(pending_files, proofs):
    value = contract["path"]
    if not complete:
        raise SystemExit("Completion manifest FASTQ content contract changed or is not a complete gzip/FASTQ: {}".format(value))
    if size != contract["size"] or checksum != contract["sha256"]:
        raise SystemExit("Completion manifest FASTQ content contract changed: {}".format(value))
if quant_proof:
    try:
        write_quant_fastq_receipt(quant_proof, pending_files, identities)
    except OSError as exc:
        raise SystemExit("Could not retain the verified FASTQ receipt: {}".format(exc))

PY
}

validate_amalgkit_getfastq_completion_manifest_index() {
  local completion_manifest=$1
  local metadata_tsv=$2
  local print_stat_fingerprint=${3:-no}
  local scope=${4:-all}
  local quant_proof=${5:-}

  python - "${completion_manifest}" "${metadata_tsv}" "${print_stat_fingerprint}" "${scope}" "${quant_proof}" <<'PY'
import csv
import hashlib
import json
import os
import pathlib
import re
import sys

manifest_path = pathlib.Path(sys.argv[1])
metadata_path = pathlib.Path(sys.argv[2])
print_stat_fingerprint = sys.argv[3] == "yes"
stats_only = sys.argv[4] == "stats"
quant_proof = sys.argv[5]
if not manifest_path.is_file() or manifest_path.is_symlink() or manifest_path.stat().st_size == 0:
    raise SystemExit("Missing, empty, or symlinked amalgkit getfastq completion manifest: {}".format(manifest_path))
with manifest_path.open("rt", encoding="utf-8") as handle:
    manifest = json.load(handle)
schema_version = manifest.get("schema_version")
legacy_public_original = (
    schema_version == 3 and manifest.get("read_source") == "public-original"
)
if not (
    manifest.get("status") == "complete"
    and (
        legacy_public_original
        or (
            schema_version == 4
            and manifest.get("read_source") in {"amalgkit", "public-original"}
        )
    )
):
    raise SystemExit("amalgkit getfastq completion manifest is not content-bound: {}".format(manifest_path))
output_root = manifest_path.parent.resolve(strict=True)

with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    if "run" not in (reader.fieldnames or []):
        raise SystemExit("Metadata lacks the run column: {}".format(metadata_path))
    expected_runs = [str(row.get("run", "") or "").strip() for row in reader]
expected_runs = [run for run in expected_runs if run]
if len(expected_runs) != len(set(expected_runs)):
    raise SystemExit("Metadata contains duplicate run IDs: {}".format(metadata_path))
if stats_only and legacy_public_original:
    raise SystemExit("Legacy getfastq completion manifest does not bind run statistics.")

entries = manifest.get("runs")
if not isinstance(entries, list):
    raise SystemExit("Completion manifest lacks a runs list: {}".format(manifest_path))
manifest_runs = []
seen_paths = set()
seen_stats_paths = set()
stat_fingerprint = []
published_proof = []
for entry in entries:
    expected_entry_keys = (
        {"run", "status", "files"}
        if legacy_public_original
        else {"run", "status", "files", "stats"}
    )
    if not isinstance(entry, dict) or set(entry) != expected_entry_keys:
        raise SystemExit("Completion manifest contains an invalid run contract: {}".format(manifest_path))
    run = str(entry.get("run", "") or "").strip()
    files = entry.get("files")
    if run == "" or entry.get("status") != "complete" or not isinstance(files, list) or not files:
        raise SystemExit("Completion manifest contains an incomplete run contract: {}".format(run))
    for contract in (() if stats_only else files):
        if not isinstance(contract, dict) or set(contract) != {"path", "size", "sha256"}:
            raise SystemExit("Completion manifest has an invalid FASTQ contract for run: {}".format(run))
        value = str(contract.get("path", "") or "").strip()
        relative = pathlib.PurePosixPath(value)
        expected_size = contract.get("size")
        expected_sha256 = str(contract.get("sha256", "") or "")
        if (
            value == ""
            or relative.is_absolute()
            or any(part in ("", ".", "..") for part in relative.parts)
            or not value.endswith(".amalgkit.fastq.gz")
            or not isinstance(expected_size, int)
            or expected_size <= 0
            or re.fullmatch(r"[0-9a-f]{64}", expected_sha256) is None
            or value in seen_paths
        ):
            raise SystemExit("Completion manifest has an unsafe FASTQ contract for run: {}".format(run))
        path = output_root.joinpath(*relative.parts)
        try:
            resolved = path.resolve(strict=True)
        except (FileNotFoundError, OSError):
            raise SystemExit("Completion manifest FASTQ is missing: {}".format(value))
        if (
            os.path.commonpath((str(output_root), str(resolved))) != str(output_root)
            or path.is_symlink()
            or resolved != path
            or not path.is_file()
        ):
            raise SystemExit("Completion manifest FASTQ path changed: {}".format(value))
        stat_result = path.stat()
        if stat_result.st_size != expected_size:
            raise SystemExit("Completion manifest FASTQ size changed: {}".format(value))
        stat_fingerprint.append(
            [
                value,
                stat_result.st_dev,
                stat_result.st_ino,
                stat_result.st_size,
                stat_result.st_mtime_ns,
                stat_result.st_ctime_ns,
            ]
        )
        if quant_proof:
            published_proof.append({"path": value, "stat": stat_fingerprint[-1][1:], "sha256": expected_sha256})
        seen_paths.add(value)
    if not legacy_public_original:
        stats_contract = entry.get("stats")
        if not isinstance(stats_contract, dict) or set(stats_contract) != {"path", "size", "sha256"}:
            raise SystemExit("Completion manifest has an invalid stats contract for run: {}".format(run))
        stats_value = str(stats_contract.get("path", "") or "").strip()
        expected_stats_value = "{}/getfastq_stats.tsv".format(run)
        expected_stats_size = stats_contract.get("size")
        expected_stats_sha256 = str(stats_contract.get("sha256", "") or "")
        if (
            stats_value != expected_stats_value
            or not isinstance(expected_stats_size, int)
            or expected_stats_size <= 0
            or re.fullmatch(r"[0-9a-f]{64}", expected_stats_sha256) is None
            or stats_value in seen_stats_paths
        ):
            raise SystemExit("Completion manifest has an unsafe stats contract for run: {}".format(run))
        stats_path = output_root.joinpath(*pathlib.PurePosixPath(stats_value).parts)
        try:
            resolved_stats = stats_path.resolve(strict=True)
        except (FileNotFoundError, OSError):
            raise SystemExit("Completion manifest getfastq statistics are missing: {}".format(stats_value))
        if (
            os.path.commonpath((str(output_root), str(resolved_stats))) != str(output_root)
            or stats_path.is_symlink()
            or resolved_stats != stats_path
            or not stats_path.is_file()
        ):
            raise SystemExit("Completion manifest getfastq statistics path changed: {}".format(stats_value))
        stats_stat = stats_path.stat()
        if stats_stat.st_size != expected_stats_size:
            raise SystemExit("Completion manifest getfastq statistics size changed: {}".format(stats_value))
        if stats_only and hashlib.sha256(stats_path.read_bytes()).hexdigest() != expected_stats_sha256:
            raise SystemExit("Completion manifest getfastq statistics changed: {}".format(stats_value))
        stat_fingerprint.append(
            [
                stats_value,
                stats_stat.st_dev,
                stats_stat.st_ino,
                stats_stat.st_size,
                stats_stat.st_mtime_ns,
                stats_stat.st_ctime_ns,
            ]
        )
        seen_stats_paths.add(stats_value)
    manifest_runs.append(run)
if manifest.get("run_count") != len(manifest_runs):
    raise SystemExit("Completion manifest run_count does not match its runs list: {}".format(manifest_path))
if sorted(manifest_runs) != sorted(expected_runs):
    raise SystemExit("Completion manifest run IDs differ from metadata.")
if len(manifest_runs) != len(set(manifest_runs)):
    raise SystemExit("Completion manifest contains duplicate run IDs: {}".format(manifest_path))
if stats_only:
    for index, value in enumerate(sorted(seen_stats_paths), start=1):
        relative = pathlib.PurePosixPath(value)
        if relative.is_absolute() or len(relative.parts) != 2 or ".." in relative.parts or "\n" in str(output_root / relative):
            raise SystemExit("Unsafe getfastq statistics path: {}".format(value))
        print(f"getfastq_stats_{index}={output_root / relative}")
    raise SystemExit(0)
actual_paths = {
    path.relative_to(output_root).as_posix()
    for path in output_root.rglob("*.amalgkit.fastq.gz")
    if path.is_file() or path.is_symlink()
}
if actual_paths != seen_paths:
    raise SystemExit(
        "Completion manifest FASTQ set differs from files on disk. extra={} missing={}".format(
            ",".join(sorted(actual_paths - seen_paths)),
            ",".join(sorted(seen_paths - actual_paths)),
        )
    )
if not legacy_public_original:
    actual_stats_paths = {
        path.relative_to(output_root).as_posix()
        for path in output_root.rglob("getfastq_stats.tsv")
        if path.is_file() or path.is_symlink()
    }
    if actual_stats_paths != seen_stats_paths:
        raise SystemExit(
            "Completion manifest stats set differs from files on disk. extra={} missing={}".format(
                ",".join(sorted(actual_stats_paths - seen_stats_paths)),
                ",".join(sorted(seen_stats_paths - actual_stats_paths)),
            )
        )
if quant_proof:
    with pathlib.Path(quant_proof).open(encoding="utf-8") as handle:
        receipt = json.load(handle)
    if receipt != {"schema_version": 1, "files": published_proof}:
        raise SystemExit(3)
if print_stat_fingerprint:
    print(json.dumps(stat_fingerprint, separators=(",", ":")))
PY
}

mark_amalgkit_getfastq_content_validated() {
  local completion_manifest=$1
  local metadata_tsv=$2
  local quant_proof=${3:-}
  local stat_fingerprint=""
  local status=0

  stat_fingerprint=$(validate_amalgkit_getfastq_completion_manifest_index \
    "${completion_manifest}" \
    "${metadata_tsv}" \
    yes all "${quant_proof}") || status=$?
  if [[ ${status} -eq 3 && -n "${quant_proof}" ]]; then
    # Moving to another filesystem produces new file identities. Verify the
    # published bytes once before making them eligible for quantification.
    validate_amalgkit_getfastq_completion_manifest "${completion_manifest}" "${metadata_tsv}" "${quant_proof}" || return $?
    stat_fingerprint=$(validate_amalgkit_getfastq_completion_manifest_index \
      "${completion_manifest}" "${metadata_tsv}" yes all "${quant_proof}") || return $?
  elif [[ ${status} -ne 0 ]]; then
    return "${status}"
  fi
  if [[ -z "${stat_fingerprint}" ]]; then
    echo "Failed to capture the getfastq FASTQ filesystem identity." >&2
    return 1
  fi
  getfastq_content_validation_fingerprint=${stat_fingerprint}
  getfastq_content_validated=1
}

collect_transcriptome_merge_stats() {
  local getfastq_dir=$1 metadata=$2
  local manifest="${getfastq_dir}/getfastq_completion.json"
  if [[ ! -e "${manifest}" && ! -L "${manifest}" ]] || is_public_original_completion_manifest_v3 "${manifest}"; then
    return 0
  fi
  validate_amalgkit_getfastq_completion_manifest_index "${manifest}" "${metadata}" no stats
}

link_transcriptome_merge_getfastq() {
  if [[ -L ./getfastq ]]; then
    rm -f -- ./getfastq || return $?
  fi
  ln -sT -- "$1" ./getfastq
}

validate_amalgkit_getfastq_completion_manifest_once() {
  local completion_manifest=$1
  local metadata_tsv=$2
  local quant_proof=${3:-}
  local current_stat_fingerprint=""

  if [[ ${getfastq_content_validated:-0} -eq 1 && -n "${getfastq_content_validation_fingerprint:-}" ]]; then
    if ! current_stat_fingerprint=$(validate_amalgkit_getfastq_completion_manifest_index \
      "${completion_manifest}" \
      "${metadata_tsv}" \
      yes)
    then
      return 1
    fi
    if [[ "${current_stat_fingerprint}" == "${getfastq_content_validation_fingerprint}" ]]; then
      return 0
    fi
    echo "getfastq FASTQ filesystem identity changed; repeating the full content check." >&2
  fi

  if ! validate_amalgkit_getfastq_completion_manifest \
    "${completion_manifest}" \
    "${metadata_tsv}" \
    "${quant_proof}"
  then
    return 1
  fi
  mark_amalgkit_getfastq_content_validated "${completion_manifest}" "${metadata_tsv}"
}

prepare_amalgkit_getfastq_contract_recovery() {
  local completion_manifest=$1

  python - "${completion_manifest}" <<'PY'
import hashlib
import json
import os
import pathlib
import re
import sys

manifest_path = pathlib.Path(sys.argv[1])
if manifest_path.is_symlink() or not manifest_path.is_file():
    raise SystemExit("Cannot preserve a missing or symlinked getfastq completion manifest: {}".format(manifest_path))
output_root = manifest_path.parent.resolve(strict=True)


def next_backup(path, suffix):
    counter = 0
    while True:
        counter_suffix = "" if counter == 0 else "_{}".format(counter)
        candidate = path.with_name("{}{}{}".format(path.name, suffix, counter_suffix))
        if not candidate.exists() and not candidate.is_symlink():
            return candidate
        counter += 1


try:
    with manifest_path.open("rt", encoding="utf-8") as handle:
        manifest = json.load(handle)
except (json.JSONDecodeError, UnicodeDecodeError):
    manifest = {}

if manifest.get("schema_version") in {2, 3, 4} and isinstance(manifest.get("runs"), list):
    for entry in manifest["runs"]:
        files = entry.get("files", []) if isinstance(entry, dict) else []
        for contract in files:
            if not isinstance(contract, dict) or set(contract) != {"path", "size", "sha256"}:
                continue
            value = str(contract.get("path", "") or "").strip()
            relative = pathlib.PurePosixPath(value)
            expected_size = contract.get("size")
            expected_sha256 = str(contract.get("sha256", "") or "")
            if (
                value == ""
                or relative.is_absolute()
                or any(part in ("", ".", "..") for part in relative.parts)
                or not value.endswith(".amalgkit.fastq.gz")
                or not isinstance(expected_size, int)
                or expected_size <= 0
                or re.fullmatch(r"[0-9a-f]{64}", expected_sha256) is None
            ):
                continue
            path = output_root.joinpath(*relative.parts)
            if not path.exists() and not path.is_symlink():
                continue
            if path.is_symlink() or not path.is_file() or path.resolve(strict=True) != path:
                raise SystemExit("Refusing to preserve an unsafe drifted FASTQ path: {}".format(value))
            if path.stat().st_size == expected_size:
                digest = hashlib.sha256()
                with path.open("rb") as handle:
                    for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                        digest.update(chunk)
                if path.stat().st_size == expected_size and digest.hexdigest() == expected_sha256:
                    continue
            backup = next_backup(path, ".pre_integrity_recovery")
            os.replace(path, backup)
            print("Preserved drifted FASTQ before bounded recovery: {}".format(backup))

manifest_backup = next_backup(manifest_path, ".pre_integrity_recovery")
os.replace(manifest_path, manifest_backup)
print("Preserved invalid completion manifest before bounded recovery: {}".format(manifest_backup))
PY
}

clear_getfastq_safely_removed_markers() {
  local safely_removed_files=()
  local marker_root=""
  if [[ -e "${file_amalgkit_getfastq_legacy_safely_removed_flag}" ]]; then
    rm -f -- "${file_amalgkit_getfastq_legacy_safely_removed_flag}"
  fi
  for marker_root in "${dir_amalgkit_getfastq_sp}" "${dir_tmp}/getfastq"; do
    [[ -d "${marker_root}" ]] || continue
    mapfile -t safely_removed_files < <(find "${marker_root}" -type f -name "*.safely_removed" | sort)
    if [[ ${#safely_removed_files[@]} -gt 0 ]]; then
      rm -f -- "${safely_removed_files[@]}"
    fi
  done
}

safe_delete_getfastq_fastq_files() {
  local fastq_files=()
  local fastq_file
  if [[ ${getfastq_cache_enabled:-0} -eq 1 ]]; then
    echo "Persistent getfastq cache is enabled; preserving FASTQ files: ${dir_amalgkit_getfastq_sp}"
    return 0
  fi
  if [[ -e "${file_amalgkit_getfastq_legacy_safely_removed_flag}" ]]; then
    rm -f -- "${file_amalgkit_getfastq_legacy_safely_removed_flag}"
  fi
  if [[ ! -d "${dir_amalgkit_getfastq_sp}" ]]; then
    return 0
  fi
  mapfile -t fastq_files < <(find "${dir_amalgkit_getfastq_sp}" -type f -name "*.amalgkit.fastq.gz" | sort)
  if [[ ${#fastq_files[@]} -eq 0 ]]; then
    echo "No amalgkit getfastq FASTQ files were found to safe-delete in: ${dir_amalgkit_getfastq_sp}"
    return 0
  fi
  for fastq_file in "${fastq_files[@]}"; do
    rm -f -- "${fastq_file}"
    printf '%s\n' "This fastq file was safely removed after downstream completion in gg_transcriptome_generation." > "${fastq_file}.safely_removed"
  done
}

amalgkit_getfastq_log_has_fatal_message() {
  local log_file=$1
  [[ -s "${log_file}" ]] || return 1
  grep -Eq '^ERROR: ' "${log_file}"
}

# Only retry a complete, download-only failure summary. Keep acquisition,
# processing and validation in amalgkit, including per-run resume checks.
amalgkit_getfastq_download_interrupted() {
  [[ -s "$1" ]] || return 1
  if [[ $# -eq 2 && ! -s "$2" ]]; then return 1; fi
  python - "$@" <<'PY'
import re
import sys

summary = re.compile(r"ERROR: getfastq failed for ([1-9]\d*)/([1-9]\d*) SRA runs\. (.+)")
failure = re.compile(
    r"([SED]RR[0-9]+): (?:"
    r"(?:Original FASTQ download|ENA original FASTQ fallback) failed for \1\."
    r"|SRA file download failed for \1\. Expected PATH: [^;\r\n]+\. "
    r"Configured download sources were exhausted\.)"
)

def download_failures(path):
    result = None
    with open(path, encoding="utf-8", errors="replace") as log:
        for line in log:
            if not line.startswith("ERROR: "):
                continue
            match = summary.fullmatch(line.rstrip("\r\n"))
            if result is not None or not match:
                sys.exit(1)
            failed, total = map(int, match.group(1, 2))
            entries = match[3].split("; ")
            if len(entries) != failed or failed > total:
                sys.exit(1)
            runs = set()
            for entry in entries:
                item = failure.fullmatch(entry)
                if not item or item[1] in runs:
                    sys.exit(1)
                runs.add(item[1])
            result = (total, runs)
    if result is None:
        sys.exit(1)
    return result


total, runs = download_failures(sys.argv[1])
if len(sys.argv) == 3:
    next_total, remaining = download_failures(sys.argv[2])
    if next_total != total or not remaining < runs:
        sys.exit(1)
PY
}

run_amalgkit_getfastq_attempt() {
  local rrna_filter_value=$1
  local attempt_label=$2
  local log_file="${dir_tmp}/amalgkit_getfastq.${attempt_label}.log"
  local getfastq_cmd=()
  local status_amalgkit_attempt=0
  local bound_quant_proof=""

  rm -f -- "${log_file}"
  echo "Running amalgkit getfastq attempt '${attempt_label}' with --rrna_filter ${rrna_filter_value}"
  echo "amalgkit getfastq NCBI metadata max concurrency: ${amalgkit_ncbi_metadata_max_concurrency}"
  echo "amalgkit getfastq NCBI download max concurrency: ${amalgkit_ncbi_download_max_concurrency}"
  echo "amalgkit getfastq AWS download max concurrency: ${amalgkit_aws_download_max_concurrency}"
  echo "amalgkit getfastq GCP download max concurrency: ${amalgkit_gcp_download_max_concurrency}"
  echo "amalgkit getfastq rRNA jobs/chunk/memory: ${amalgkit_rrna_filter_jobs}/${amalgkit_rrna_filter_chunk_spots}/${amalgkit_rrna_filter_memory_limit}"
  local required_options=()
  gg_amalgkit_getfastq_options required_options

  getfastq_cmd=(
    amalgkit getfastq
    --out_dir "${dir_tmp}"
    --download_dir "${dir_amalgkit_download_dir}"
    --download_lock_dir "${dir_amalgkit_download_lock_dir}"
    --metadata "${file_amalgkit_metadata}"
    --threads "${GG_TASK_CPUS}"
    --ncbi_metadata_max_concurrency "${amalgkit_ncbi_metadata_max_concurrency}"
    --ncbi_download_max_concurrency "${amalgkit_ncbi_download_max_concurrency}"
    --aws_download_max_concurrency "${amalgkit_aws_download_max_concurrency}"
    --gcp_download_max_concurrency "${amalgkit_gcp_download_max_concurrency}"
    --rrna_filter "${rrna_filter_value}"
    --rrna_filter_jobs "${amalgkit_rrna_filter_jobs}"
    --rrna_filter_chunk_spots "${amalgkit_rrna_filter_chunk_spots}"
    --rrna_filter_memory_limit "${amalgkit_rrna_filter_memory_limit}"
    --contam_filter "${amalgkit_contam_filter}"
    --contam_filter_rank "${contamination_removal_rank_for_amalgkit}"
    --contam_filter_db "${dir_mmseqs2_db}/UniRef90_DB"
    --remove_sra yes
    --remove_tmp yes
    --dump_print yes
    --read_name 'trinity'
    --aws yes
    --ncbi yes
    --ena yes
    --read_source_format "${amalgkit_read_source_format:-auto}"
    --allow_read_format_fallback "${amalgkit_allow_read_format_fallback:-auto}"
    --redo no
  )
  if [[ -n "${amalgkit_gsa_download_max_concurrency:-}" ]]; then
    getfastq_cmd+=(--gsa_download_max_concurrency "${amalgkit_gsa_download_max_concurrency}")
  fi
  if [[ "${amalgkit_use_prefetched_reads:-0}" == 1 ]]; then
    getfastq_cmd+=(--read_stage process --prefetch_dir "${gg_workspace_downloads_dir}/amalgkit_prefetch")
  fi

  require_amalgkit_supported_options "getfastq" "${required_options[@]}" || return $?

  # Seed only fresh runs after resume staging. Never put back an archive that
  # AMALGKIT discarded during decoding or download recovery.
  if [[ "${attempt_label}" == initial && -n "${gg_nig_dra_root:-}" && \
        "${amalgkit_use_prefetched_reads:-0}" == 0 && "${selected_transcriptome_mode:-}" != fastq && \
        "${amalgkit_read_source_format:-auto}" != fastq ]]; then
    local -a nig_stage=(python "${gg_support_dir}/nig_local_sra.py" "${gg_nig_dra_root}"
      "${file_amalgkit_metadata}" "${dir_tmp}/getfastq")
    if [[ "${getfastq_io_slots-0}" != 0 ]]; then
      # Admit the large copy and getfastq together under the same slot.
      getfastq_cmd=("${nig_stage[@]}" --then "${getfastq_cmd[@]}")
    else
      "${nig_stage[@]}" || return $?
    fi
  fi
  if [[ "${getfastq_io_slots-0}" != 0 ]]; then
    getfastq_cmd=(python "${gg_support_dir}/getfastq_io.py" --pool "${getfastq_io_dir}"
      --slots="${getfastq_io_slots}" --psi="${getfastq_io_psi-0}" --wait-seconds="${getfastq_io_wait_seconds-86400}"
      -- "${getfastq_cmd[@]}")
  fi
  if "${getfastq_cmd[@]}" > "${log_file}" 2>&1; then
    if amalgkit_getfastq_log_has_fatal_message "${log_file}"; then
      echo "Detected fatal message in amalgkit getfastq log despite a zero exit code: ${log_file}"
      grep -E '^ERROR: ' "${log_file}" || true
      return 2
    fi
    echo "amalgkit getfastq safely finished."
    echo "amalgkit getfastq log: ${log_file}"
    if [[ ${run_amalgkit_quant:-0} -eq 1 ]]; then
      bound_quant_proof=$(mktemp -- "${dir_tmp}/quant_fastq_proof.XXXXXX") || return 3
    fi
    if ! bind_amalgkit_getfastq_completion_manifest \
      "${dir_tmp}/getfastq/getfastq_completion.json" \
      "${file_amalgkit_metadata}" "${bound_quant_proof}"
    then
      echo "amalgkit getfastq finished without a valid all-run completion manifest."
      return 3
    fi
    if ! validate_amalgkit_getfastq_completion_manifest_index \
      "${dir_tmp}/getfastq/getfastq_completion.json" \
      "${file_amalgkit_metadata}"
    then
      echo "amalgkit getfastq produced an invalid completion index." >&2
      return 3
    fi
    if ! mv_out_replace_dir "${dir_tmp}/getfastq" "${dir_amalgkit_getfastq_sp}"; then
      echo "Failed to atomically publish the completed amalgkit getfastq output." >&2
      return 3
    fi
    # Admission defers cleanup of this sibling marker until new reads replace it.
    if [[ "${getfastq_io_slots-0}" != 0 ]] && ! rm -f -- "${file_amalgkit_getfastq_legacy_safely_removed_flag}"; then
      echo "Failed to clear the legacy removal marker for the published FASTQs." >&2
      return 3
    fi
    if ! mark_amalgkit_getfastq_content_validated \
      "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
      "${file_amalgkit_metadata}" "${bound_quant_proof}"
    then
      echo "Published amalgkit getfastq output failed its completion-index check." >&2
      return 3
    fi
    if ! write_getfastq_cache_contract; then
      echo "Failed to write the persistent getfastq cache contract." >&2
      return 3
    fi
    quant_fastq_proof=${bound_quant_proof}
    rm -rf -- "${dir_tmp}/getfastq"
    return 0
  else
    status_amalgkit_attempt=$?
  fi

  echo "amalgkit getfastq exit code: ${status_amalgkit_attempt}"
  echo "amalgkit getfastq log: ${log_file}"
  if amalgkit_getfastq_log_has_fatal_message "${log_file}"; then
    echo "Detected fatal message in amalgkit getfastq log."
    grep -E '^ERROR: ' "${log_file}" || true
    return 2
  fi
  tail -n 50 "${log_file}" || true
  return 1
}

detect_transcriptome_read_technology_from_metadata() {
  local metadata_tsv="$1"
  local classification_tsv="$2"
  local summary_sh="$3"

  python "${gg_support_dir}/detect_amalgkit_read_technology.py" \
    --metadata "${metadata_tsv}" \
    --classification-out "${classification_tsv}" \
    --summary-sh "${summary_sh}"

  # shellcheck disable=SC1090
  source "${summary_sh}"
}

find_paired_companion_fastqs() {
  local left_fastq companion
  for left_fastq in "$@"; do
    companion="${left_fastq%_1.amalgkit.fastq.gz}.amalgkit.fastq.gz"
    if [[ -f "${companion}" && ! -L "${companion}" ]]; then
      printf '%s\n' "${companion}"
    fi
  done
}

load_classified_getfastq_files() {
  local classification_tsv="$1"
  local run=""
  local read_class=""
  local _platform_family=""
  local _long_read=""
  local _ont_direct_rna=""
  local _lib_layout=""
  local _instrument_value=""

  classified_short_single_fastq_files=()
  classified_short_left_fastq_files=()
  classified_short_right_fastq_files=()
  classified_long_fastq_files=()
  classified_pacbio_fastq_files=()
  classified_ont_fastq_files=()

  while IFS=$'\t' read -r run read_class _platform_family _long_read _ont_direct_rna _lib_layout _instrument_value; do
    local run_matches=()
    local match=""
    local single_fastq=""
    local left_fastq=""
    local right_fastq=""

    if [[ "${run}" == "run" || -z "${run}" ]]; then
      continue
    fi

    while IFS= read -r match; do
      run_matches+=( "${match}" )
    done < <(
      find "${dir_amalgkit_getfastq_sp}" -type f \
        \( -name "${run}.amalgkit.fastq.gz" -o -name "${run}_1.amalgkit.fastq.gz" -o -name "${run}_2.amalgkit.fastq.gz" \) \
        | sort
    )

    if [[ ${#run_matches[@]} -eq 0 ]]; then
      continue
    fi

    for match in "${run_matches[@]}"; do
      case "$(basename "${match}")" in
        "${run}.amalgkit.fastq.gz")
          single_fastq="${match}"
          ;;
        "${run}_1.amalgkit.fastq.gz")
          left_fastq="${match}"
          ;;
        "${run}_2.amalgkit.fastq.gz")
          right_fastq="${match}"
          ;;
      esac
    done

    case "${read_class}" in
      short_read)
        if [[ -n "${left_fastq}" && -n "${right_fastq}" ]]; then
          classified_short_left_fastq_files+=( "${left_fastq}" )
          classified_short_right_fastq_files+=( "${right_fastq}" )
        fi
        if [[ -n "${single_fastq}" ]]; then
          classified_short_single_fastq_files+=( "${single_fastq}" )
        fi
        ;;
      pacbio|ont_cdna|ont_direct_rna|long_read_unknown)
        if [[ -n "${single_fastq}" ]]; then
          classified_long_fastq_files+=( "${single_fastq}" )
          if [[ "${read_class}" == "pacbio" ]]; then
            classified_pacbio_fastq_files+=( "${single_fastq}" )
          elif [[ "${read_class}" == "ont_cdna" || "${read_class}" == "ont_direct_rna" ]]; then
            classified_ont_fastq_files+=( "${single_fastq}" )
          fi
        else
          echo "Warning: long-read run ${run} did not produce a single-end FASTQ. Passing all matching files through RNA-Bloom2/Corset."
          for match in "${run_matches[@]}"; do
            classified_long_fastq_files+=( "${match}" )
            if [[ "${read_class}" == "pacbio" ]]; then
              classified_pacbio_fastq_files+=( "${match}" )
            elif [[ "${read_class}" == "ont_cdna" || "${read_class}" == "ont_direct_rna" ]]; then
              classified_ont_fastq_files+=( "${match}" )
            fi
          done
        fi
        ;;
    esac
  done < "${classification_tsv}"
}

configure_transcriptome_runtime_from_detected_metadata() {
  case "${requested_assembly_method}" in
    auto)
      if [[ ${detected_has_long_reads} -eq 1 ]]; then
        effective_assembly_method="rna-bloom2"
      else
        effective_assembly_method="rnaspades"
      fi
      ;;
    trinity|rnaspades)
      effective_assembly_method="${requested_assembly_method}"
      ;;
    rna-bloom2|rnabloom2)
      effective_assembly_method="rna-bloom2"
      ;;
    *)
      echo "Invalid value for 'assembly_method'. Please specify one of auto, Trinity, rnaSPAdes, or RNA-Bloom2."
      exit 1
      ;;
  esac

  echo "Detected metadata instrument column: ${detected_metadata_instrument_field}"
  echo "Detected transcriptome input class: ${detected_input_class}"
  echo "Detected run counts: total=${detected_metadata_run_count} short=${detected_short_read_run_count} pacbio=${detected_pacbio_run_count} ont_cdna=${detected_ont_cdna_run_count} ont_direct_rna=${detected_ont_direct_rna_run_count} long_read_unknown=${detected_long_read_unknown_run_count}"

  if [[ ${detected_has_pacbio} -eq 1 && ${detected_has_ont} -eq 1 ]]; then
    echo "Mixed PacBio and ONT long-read runs were detected in metadata: ${file_amalgkit_metadata}. Split these technologies into separate transcriptome-generation tasks. Exiting."
    exit 1
  fi
  if [[ ${detected_has_ont_cdna} -eq 1 && ${detected_has_ont_direct_rna} -eq 1 ]]; then
    echo "Mixed ONT cDNA and direct-RNA runs were detected in metadata: ${file_amalgkit_metadata}. Split these protocols into separate transcriptome-generation tasks. Exiting."
    exit 1
  fi
  if [[ ${detected_long_read_unknown_run_count} -gt 0 && ( ${detected_has_pacbio} -eq 1 || ${detected_has_ont} -eq 1 ) ]]; then
    echo "Metadata contains long-read runs whose platform could not be resolved to PacBio or ONT alongside explicitly classified long-read runs: ${file_amalgkit_metadata}. Split or relabel these runs before continuing. Exiting."
    exit 1
  fi

  if [[ ${detected_has_long_reads} -eq 1 ]]; then
    if [[ "${effective_assembly_method}" != "rna-bloom2" ]]; then
      echo "Long-read platforms were detected from metadata, but assembly_method=${assembly_method:-auto} resolves to ${effective_assembly_method}."
      echo "Use assembly_method=auto or assembly_method=RNA-Bloom2 for PacBio/ONT transcriptome assembly. Exiting."
      exit 1
    fi
    if [[ ${detected_has_short_reads} -eq 1 ]]; then
      echo "Mixed short-read and long-read runs were detected. RNA-Bloom2 assembly will use the long-read FASTQ files only."
    fi
    if [[ ${detected_long_read_unknown_run_count} -gt 0 ]]; then
      echo "Long-read runs with unresolved PacBio/ONT platform were inferred from metadata length heuristics."
      if [[ ${run_amalgkit_quant} -eq 1 && "${amalgkit_oarfish_seq_tech}" == "auto" ]]; then
        echo "amalgkit quant cannot auto-resolve oarfish sequencing technology for these runs. Set amalgkit_oarfish_seq_tech explicitly or disable run_amalgkit_quant. Exiting."
        exit 1
      fi
    fi
    if [[ ${run_amalgkit_quant} -eq 1 ]]; then
      echo "Detected long-read platforms in metadata. run_amalgkit_quant remains enabled; amalgkit quant will use quant_backend=${amalgkit_quant_backend}."
    fi
    if [[ ${run_amalgkit_merge} -eq 1 ]]; then
      echo "Detected long-read platforms in metadata. run_amalgkit_merge remains enabled because amalgkit merge accepts normalized abundance tables from long-read quant."
    fi
  else
    if [[ "${effective_assembly_method}" == "rna-bloom2" ]]; then
      echo "assembly_method=RNA-Bloom2 is currently reserved for long-read metadata-detected inputs. The metadata for ${sp_ub} did not indicate PacBio/ONT runs. Exiting."
      exit 1
    fi
  fi

  echo "Effective assembly method: ${effective_assembly_method}"
}

cleanup_transcriptome_summary_transaction() {
  local cleanup_status=$?
  if [[ -n "${transcriptome_summary_stage_parent:-}" \
    && "${transcriptome_summary_stage_parent}" == "${dir_transcriptome_assembly_output%/}/.annotation_summary.gg-work."* \
    && -d "${transcriptome_summary_stage_parent}" ]]; then
    rm -rf -- "${transcriptome_summary_stage_parent}" || true
  fi
  transcriptome_summary_stage_parent=""
  if [[ ${transcriptome_summary_transaction_lock_acquired:-0} -eq 1 ]]; then
    gg_stage_transaction_lock_release || true
    transcriptome_summary_transaction_lock_acquired=0
  fi
  if [[ ${transcriptome_summary_finalizer_claimed:-0} -eq 1 ]]; then
    gg_array_finalizer_release || true
    transcriptome_summary_finalizer_claimed=0
  fi
  return "${cleanup_status}"
}

download_public_original_fastqs_for_metadata() {
  local metadata_tsv="$1"
  local output_dir="$2"
  local recovery_mode="${3:-network}"
  python - "${metadata_tsv}" "${output_dir}" "${recovery_mode}" <<'PY'
import csv
import gzip
import hashlib
import json
import os
import pathlib
import re
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

metadata_path = Path(sys.argv[1])
output_root = Path(sys.argv[2])
recovery_mode = sys.argv[3]
if recovery_mode not in {"network", "reuse-only"}:
    raise SystemExit("Unsupported public FASTQ recovery mode: {}".format(recovery_mode))
completion_manifest = output_root / "getfastq_completion.json"


DOWNLOAD_CHUNK_BYTES = 1024 * 1024
METADATA_MAX_BYTES = 16 * 1024 * 1024
FASTQ_METRICS_CACHE = {}
FASTQ_CONTRACT_CACHE = {}


def fetch_text(url: str) -> str:
    last_exc = None
    for attempt in range(1, 6):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                chunks = []
                total = 0
                while True:
                    chunk = response.read(
                        min(DOWNLOAD_CHUNK_BYTES, METADATA_MAX_BYTES + 1 - total)
                    )
                    if not chunk:
                        break
                    chunks.append(chunk)
                    total += len(chunk)
                    if total > METADATA_MAX_BYTES:
                        raise ValueError(
                            "Public FASTQ metadata response exceeded {} bytes: {}".format(
                                METADATA_MAX_BYTES, url
                            )
                        )
                return b"".join(chunks).decode("utf-8", "replace")
        except Exception as exc:  # pragma: no cover - exercised via shell integration
            last_exc = exc
            if attempt == 5:
                raise
            time.sleep(2)
    raise last_exc  # pragma: no cover


def sort_key(item):
    name = item[0].lower()
    if "forward" in name or "_1" in name or "r1" in name:
        return (0, name)
    if "reverse" in name or "_2" in name or "r2" in name:
        return (1, name)
    return (2, name)


def public_fastq_layout(run: str, files):
    """Return source/destination pairs without guessing roles in ENA triplets."""
    if len(files) == 3:
        by_name = {item[0]: item for item in files}
        names = [run + "_1.fastq.gz", run + "_2.fastq.gz", run + ".fastq.gz"]
        if len(by_name) != 3 or set(by_name) != set(names):
            raise SystemExit("Ambiguous public FASTQ triplet for run: {}".format(run))
        return [
            (by_name[name], name.replace(".fastq.gz", ".amalgkit.fastq.gz"))
            for name in names
        ]
    if len(files) not in {1, 2}:
        raise SystemExit("Unexpected number of public FASTQ files for run {}: {}".format(run, len(files)))
    return [
        (item, "{}.amalgkit.fastq.gz".format(run) if len(files) == 1
         else "{}_{}.amalgkit.fastq.gz".format(run, index))
        for index, item in enumerate(sorted(files, key=sort_key), start=1)
    ]


def fastq_metrics(path: Path) -> tuple[int, int]:
    if path.is_symlink() or not path.is_file() or path.stat().st_size == 0:
        raise ValueError("FASTQ is missing, empty, or a symbolic link: {}".format(path))
    path_stat = path.stat()
    cache_key = (
        path_stat.st_dev,
        path_stat.st_ino,
        path_stat.st_size,
        path_stat.st_mtime_ns,
        path_stat.st_ctime_ns,
    )
    cached = FASTQ_METRICS_CACHE.get(cache_key)
    if cached is not None:
        return cached
    record_count = 0
    total_bases = 0
    with gzip.open(path, "rb") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            if not header.startswith(b"@") or len(header.rstrip(b"\r\n")) < 2:
                raise ValueError("FASTQ has an invalid record header: {}".format(path))

            sequence_length = 0
            while True:
                line = handle.readline()
                if not line:
                    raise ValueError("FASTQ ended inside a sequence: {}".format(path))
                if line.startswith(b"+"):
                    break
                sequence_length += len(line.rstrip(b"\r\n"))
            if sequence_length == 0:
                raise ValueError("FASTQ contains an empty sequence: {}".format(path))

            quality_length = 0
            while quality_length < sequence_length:
                line = handle.readline()
                if not line:
                    raise ValueError("FASTQ ended inside a quality record: {}".format(path))
                quality_length += len(line.rstrip(b"\r\n"))
            if quality_length != sequence_length:
                raise ValueError("FASTQ sequence/quality lengths differ: {}".format(path))
            record_count += 1
            total_bases += sequence_length
    if record_count <= 0 or total_bases <= 0:
        raise ValueError("FASTQ contains no reads: {}".format(path))
    metrics = (record_count, total_bases)
    FASTQ_METRICS_CACHE[cache_key] = metrics
    return metrics


def is_valid_fastq_gzip(path: Path) -> bool:
    try:
        fastq_metrics(path)
    except (EOFError, OSError, ValueError):
        return False
    return True


def manifest_file_contract(path: Path) -> dict:
    if not is_valid_fastq_gzip(path):
        raise SystemExit("FASTQ is not complete enough to bind into the completion manifest: {}".format(path))
    before = path.stat()
    relative_path = str(path.relative_to(output_root))
    cache_key = (
        relative_path,
        before.st_dev,
        before.st_ino,
        before.st_size,
        before.st_mtime_ns,
        before.st_ctime_ns,
    )
    cached = FASTQ_CONTRACT_CACHE.get(cache_key)
    if cached is not None:
        return dict(cached)
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(DOWNLOAD_CHUNK_BYTES), b""):
            digest.update(chunk)
    after = path.stat()
    if before.st_size != after.st_size or before.st_mtime_ns != after.st_mtime_ns:
        raise SystemExit("FASTQ changed while binding its completion manifest: {}".format(path))
    contract = {
        "path": relative_path,
        "size": after.st_size,
        "sha256": digest.hexdigest(),
    }
    FASTQ_CONTRACT_CACHE[cache_key] = contract
    return dict(contract)


def write_quant_stats(run: str, fastq_paths: list[Path]) -> dict:
    # Amalgkit quant uses the mates for a paired run. Keep its statistics
    # aligned with that input; the companion singleton is retained for assembly.
    if len(fastq_paths) == 3:
        by_name = {path.name: path for path in fastq_paths}
        names = [run + "_1.amalgkit.fastq.gz", run + "_2.amalgkit.fastq.gz"]
        if set(by_name) != set(names + [run + ".amalgkit.fastq.gz"]):
            raise SystemExit("Fallback FASTQ layout is unsupported for run: {}".format(run))
        fastq_paths = [by_name[name] for name in names]
    metrics = [fastq_metrics(path) for path in fastq_paths]
    if len(metrics) not in {1, 2}:
        raise SystemExit("Fallback FASTQ layout is unsupported for run: {}".format(run))
    if len(metrics) == 2 and metrics[0][0] != metrics[1][0]:
        raise SystemExit("Fallback paired FASTQ record counts differ for run: {}".format(run))
    num_written = metrics[0][0]
    total_bases = sum(item[1] for item in metrics)
    run_dir = output_root / run
    stats_path = run_dir / "getfastq_stats.tsv"
    if stats_path.is_symlink() or (stats_path.exists() and not stats_path.is_file()):
        raise SystemExit("Fallback getfastq statistics path is unsafe: {}".format(stats_path))
    fd, temporary = tempfile.mkstemp(prefix=".getfastq_stats.", suffix=".tsv", dir=run_dir)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=["run", "num_written", "bp_written", "bp_fastp_in", "bp_fastp_out"],
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerow({
                "run": run,
                "num_written": num_written,
                "bp_written": total_bases,
                "bp_fastp_in": total_bases,
                "bp_fastp_out": total_bases,
            })
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, stats_path)
    finally:
        Path(temporary).unlink(missing_ok=True)
    before = stats_path.stat()
    digest = hashlib.sha256(stats_path.read_bytes())
    after = stats_path.stat()
    if before.st_size != after.st_size or before.st_mtime_ns != after.st_mtime_ns:
        raise SystemExit("Fallback getfastq statistics changed while binding: {}".format(run))
    return {
        "path": str(stats_path.relative_to(output_root)),
        "size": after.st_size,
        "sha256": digest.hexdigest(),
    }


def quarantine_unbound_fastqs(bound_paths) -> None:
    for path in sorted(output_root.rglob("*.amalgkit.fastq.gz")):
        if not path.is_file() and not path.is_symlink():
            continue
        relative = path.relative_to(output_root).as_posix()
        if relative in bound_paths:
            continue
        counter = 0
        while True:
            suffix = ".not_in_completion_manifest"
            if counter:
                suffix += ".{}".format(counter)
            backup = path.with_name(path.name + suffix)
            if not backup.exists() and not backup.is_symlink():
                break
            counter += 1
        os.replace(path, backup)
        print("Quarantined fallback FASTQ not referenced by current metadata: {}".format(backup))


def normalize_ena_fastq_url(value: str) -> str:
    value = str(value or "").strip()
    if not value:
        return ""
    if value.startswith("ftp://ftp.sra.ebi.ac.uk/"):
        value = "https://" + value[len("ftp://"):]
    elif value.startswith("ftp.sra.ebi.ac.uk/"):
        value = "https://" + value
    parsed = urllib.parse.urlparse(value)
    if parsed.scheme != "https" or parsed.hostname != "ftp.sra.ebi.ac.uk":
        return ""
    return urllib.parse.urlunparse(parsed)


def unique_source_files(files):
    unique = []
    seen_urls = set()
    for item in files:
        if item[1] in seen_urls:
            continue
        seen_urls.add(item[1])
        unique.append(item)
    return unique


def ena_fastq_files(run: str):
    report_url = "https://www.ebi.ac.uk/ena/portal/api/filereport?{}".format(
        urllib.parse.urlencode(
            {
                "accession": run,
                "result": "read_run",
                "fields": "run_accession,fastq_ftp,fastq_md5,submitted_ftp,submitted_md5,submitted_format",
                "format": "json",
            }
        )
    )
    try:
        report = json.loads(fetch_text(report_url))
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise SystemExit("ENA FASTQ report is invalid for run {}: {}".format(run, exc))
    rows = [
        row
        for row in report
        if isinstance(row, dict) and str(row.get("run_accession", "")).strip() == run
    ] if isinstance(report, list) else []
    if len(rows) > 1:
        raise SystemExit("ENA returned multiple FASTQ report rows for run: {}".format(run))
    if not rows:
        return []
    row = rows[0]
    urls = [normalize_ena_fastq_url(item) for item in str(row.get("fastq_ftp", "") or "").split(";")]
    urls = [item for item in urls if item]
    md5_values = [item.strip().lower() for item in str(row.get("fastq_md5", "") or "").split(";")]
    if md5_values == [""]:
        md5_values = []
    provider = "ena"
    require_md5 = False
    if not urls:
        submitted_values = [
            item.strip()
            for item in str(row.get("submitted_ftp", "") or "").split(";")
            if item.strip()
        ]
        submitted_formats = [
            item.strip().upper()
            for item in str(row.get("submitted_format", "") or "").split(";")
            if item.strip()
        ]
        submitted_urls = [normalize_ena_fastq_url(item) for item in submitted_values]
        if (
            not submitted_values
            or any(not item for item in submitted_urls)
            or len(submitted_formats) != len(submitted_urls)
            or any(item != "FASTQ" for item in submitted_formats)
            or any(
                not urllib.parse.urlparse(item).path.lower().endswith((".fastq.gz", ".fq.gz"))
                for item in submitted_urls
            )
        ):
            return []
        urls = submitted_urls
        md5_values = [
            item.strip().lower()
            for item in str(row.get("submitted_md5", "") or "").split(";")
            if item.strip()
        ]
        provider = "ena-submitted"
        require_md5 = True
    if md5_values and len(md5_values) != len(urls):
        raise SystemExit("ENA FASTQ URL/checksum count mismatch for run: {}".format(run))
    if require_md5 and len(md5_values) != len(urls):
        raise SystemExit("ENA submitted FASTQ URLs require matching checksums for run: {}".format(run))
    files = []
    for index, url in enumerate(urls):
        expected_md5 = md5_values[index] if md5_values else ""
        if expected_md5 and (len(expected_md5) != 32 or any(char not in "0123456789abcdef" for char in expected_md5)):
            raise SystemExit("ENA returned an invalid FASTQ checksum for run: {}".format(run))
        files.append((Path(urllib.parse.urlparse(url).path).name, url, expected_md5, provider))
    return unique_source_files(files)


def metadata_fastq_files(row):
    files = []
    for fieldname in ("fastq_ftp", "fastq_url", "ENA_FASTQ_URL"):
        for value in str(row.get(fieldname, "") or "").split(";"):
            url = normalize_ena_fastq_url(value)
            if url:
                files.append((Path(urllib.parse.urlparse(url).path).name, url, "", "metadata"))
    return unique_source_files(files)


def trace_fastq_files(run: str):
    xml_url = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc={}".format(
        urllib.parse.quote(run, safe="")
    )
    root = ET.fromstring(fetch_text(xml_url))
    files = []
    for node in root.iter("SRAFile"):
        if node.attrib.get("semantic_name") != "fastq":
            continue
        if node.attrib.get("supertype") != "Original":
            continue
        url = str(node.attrib.get("url", "") or "").strip()
        filename = str(node.attrib.get("filename", "") or "").strip()
        if not url.startswith("https://"):
            for alt in node.findall("Alternatives"):
                alt_url = str(alt.attrib.get("url", "") or "").strip()
                if alt_url.startswith("https://"):
                    url = alt_url
                    break
        if url.startswith("https://"):
            files.append((filename, url, "", "ncbi-trace"))
    return unique_source_files(files)


def preserve_previous_completion_manifest(copy_only: bool = False) -> None:
    if not completion_manifest.exists():
        return
    suffix = ""
    counter = 0
    while True:
        backup = output_root / "getfastq_completion.pre_public_fallback{}.json".format(suffix)
        if not backup.exists() and not backup.is_symlink():
            if copy_only:
                before = completion_manifest.stat()
                payload = completion_manifest.read_bytes()
                after = completion_manifest.stat()
                if (
                    before.st_size != after.st_size
                    or before.st_mtime_ns != after.st_mtime_ns
                ):
                    raise SystemExit(
                        "Completion manifest changed while preserving offline migration input."
                    )
                with backup.open("xb") as handle:
                    handle.write(payload)
                    handle.flush()
                    os.fsync(handle.fileno())
            else:
                os.replace(completion_manifest, backup)
            print("Preserved previous getfastq completion manifest: {}".format(backup))
            return
        counter += 1
        suffix = "_{}".format(counter)


def preserve_invalid_fastq(path: Path) -> None:
    if path.is_symlink() or not path.is_file():
        raise SystemExit("Existing fallback FASTQ path is unsafe: {}".format(path))
    counter = 0
    while True:
        suffix = "" if counter == 0 else "_{}".format(counter)
        backup = path.with_name("{}.pre_integrity_recovery{}".format(path.name, suffix))
        if not backup.exists() and not backup.is_symlink():
            os.replace(path, backup)
            print("Preserved invalid fallback FASTQ before recovery: {}".format(backup))
            return
        counter += 1


def file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(DOWNLOAD_CHUNK_BYTES), b""):
            digest.update(chunk)
    return digest.hexdigest()


def response_status(response):
    status = getattr(response, "status", None)
    if status is None and hasattr(response, "getcode"):
        status = response.getcode()
    return status


def response_header(response, name: str) -> str:
    headers = getattr(response, "headers", None)
    if headers is None:
        return ""
    try:
        return str(headers.get(name, "") or "").strip()
    except (AttributeError, TypeError):
        return ""


def content_range_contract(value: str):
    match = re.fullmatch(r"bytes\s+(\d+)-(\d+)/(\d+|\*)", value, re.I)
    if not match:
        return None
    start = int(match.group(1))
    end = int(match.group(2))
    total = None if match.group(3) == "*" else int(match.group(3))
    if end < start or (total is not None and (total <= end or total <= 0)):
        return None
    return start, end, total


def download_fastq_atomically(dest: Path, url: str, expected_md5: str = "") -> None:
    part = dest.with_name(".{}.download.part".format(dest.name))
    state_path = part.with_name(part.name + ".json")
    for path in (part, state_path):
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise SystemExit("Resumable FASTQ partial path is unsafe: {}".format(path))

    def discard_partial():
        part.unlink(missing_ok=True)
        state_path.unlink(missing_ok=True)

    def publish_partial():
        os.replace(part, dest)
        state_path.unlink(missing_ok=True)

    def save_state(state):
        fd, temporary = tempfile.mkstemp(prefix=state_path.name + ".", dir=state_path.parent)
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as handle:
                json.dump(state, handle, sort_keys=True)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary, state_path)
        finally:
            Path(temporary).unlink(missing_ok=True)

    resume_state = {}
    if state_path.exists():
        try:
            if state_path.stat().st_size <= 16384:
                resume_state = json.loads(state_path.read_text(encoding="utf-8"))
            if not isinstance(resume_state, dict):
                resume_state = {}
        except (ValueError, UnicodeError):
            resume_state = {}
    if part.exists() and part.stat().st_size > 0:
        with part.open("rb") as handle:
            resumable_gzip = handle.read(2) == b"\x1f\x8b"
        # A complete gzip member can still be a prefix of a larger FASTQ.
        # Only an externally supplied digest can prove offline completion.
        if resumable_gzip and expected_md5 and is_valid_fastq_gzip(part):
            if file_md5(part) == expected_md5:
                publish_partial()
                return
        total = resume_state.get("total_bytes")
        if (
            not resumable_gzip
            or resume_state.get("version") != 1
            or resume_state.get("url") != url
            or resume_state.get("expected_md5") != expected_md5
            or not isinstance(resume_state.get("validator", ""), str)
            or not (expected_md5 or resume_state.get("validator"))
            or (total is not None and (type(total) is not int or total <= 0 or part.stat().st_size > total))
        ):
            discard_partial()
            resume_state = {}
    else:
        discard_partial()
        resume_state = {}

    last_exc = None
    for attempt in range(1, 6):
        source_digest = hashlib.md5() if expected_md5 else None
        source_bytes = 0
        retain_resumable_part = False
        try:
            resume_offset = part.stat().st_size if part.exists() else 0
            retain_resumable_part = bool(resume_offset)
            request = url
            if resume_offset:
                headers = {"Accept-Encoding": "identity", "Range": "bytes={}-".format(resume_offset)}
                if resume_state.get("validator"):
                    headers["If-Range"] = resume_state["validator"]
                request = urllib.request.Request(
                    url,
                    headers=headers,
                )
            with urllib.request.urlopen(request, timeout=120) as response:
                status = response_status(response)
                content_range = content_range_contract(
                    response_header(response, "Content-Range")
                )
                content_length_text = response_header(response, "Content-Length")
                content_length = (
                    int(content_length_text)
                    if re.fullmatch(r"\d+", content_length_text)
                    else None
                )
                append_response = False
                expected_total = content_length
                expected_response_bytes = content_length
                etag = response_header(response, "ETag")
                validator = etag if etag and not etag.startswith("W/") else response_header(response, "Last-Modified")
                if resume_offset and status == 206:
                    if content_range is None or content_range[0] != resume_offset:
                        retain_resumable_part = False
                        raise ValueError(
                            "invalid resumed Content-Range for offset {}: {!r}".format(
                                resume_offset,
                                response_header(response, "Content-Range"),
                            )
                        )
                    append_response = True
                    expected_response_bytes = content_range[1] - content_range[0] + 1
                    expected_total = content_range[2]
                    if (
                        (resume_state.get("total_bytes") is not None and expected_total != resume_state["total_bytes"])
                        or (resume_state.get("validator") and validator and validator != resume_state["validator"])
                        or (expected_total is None and not expected_md5)
                    ):
                        retain_resumable_part = False
                        raise ValueError("Resumed FASTQ source identity or total size changed")
                    if content_length is not None and content_length != expected_response_bytes:
                        retain_resumable_part = False
                        raise ValueError(
                            "resumed Content-Length disagrees with Content-Range: {} != {}".format(
                                content_length,
                                expected_response_bytes,
                            )
                        )
                elif resume_offset:
                    if status not in (None, 200):
                        retain_resumable_part = False
                        raise ValueError(
                            "FASTQ server rejected byte-range resume with HTTP status {}".format(
                                status
                            )
                        )
                    discard_partial()
                    resume_offset = 0
                    retain_resumable_part = False
                elif status not in (None, 200):
                    raise ValueError("Expected a complete FASTQ response, received HTTP {}".format(status))

                first_chunk = response.read(DOWNLOAD_CHUNK_BYTES)
                if not first_chunk:
                    raise ValueError("Downloaded FASTQ response was empty: {}".format(url))
                source_is_gzip = append_response or first_chunk.startswith(b"\x1f\x8b")
                resume_state = {
                    "version": 1,
                    "url": url,
                    "expected_md5": expected_md5,
                    "validator": validator or (resume_state.get("validator", "") if append_response else ""),
                    "total_bytes": expected_total,
                }
                retain_resumable_part = source_is_gzip and bool(expected_md5 or resume_state["validator"])
                output_mode = "ab" if append_response else "wb"
                with part.open(output_mode) as raw_out:
                    # Truncate before assigning a new source identity. A crash
                    # must never associate old bytes with a new URL/validator.
                    if source_is_gzip:
                        save_state(resume_state)
                        chunk = first_chunk
                        while chunk:
                            source_bytes += len(chunk)
                            raw_out.write(chunk)
                            chunk = response.read(DOWNLOAD_CHUNK_BYTES)
                    else:
                        with gzip.GzipFile(fileobj=raw_out, mode="wb") as gzip_out:
                            chunk = first_chunk
                            while chunk:
                                if source_digest is not None:
                                    source_digest.update(chunk)
                                source_bytes += len(chunk)
                                gzip_out.write(chunk)
                                chunk = response.read(DOWNLOAD_CHUNK_BYTES)
                    raw_out.flush()
                    os.fsync(raw_out.fileno())

                if expected_response_bytes is not None and source_bytes != expected_response_bytes:
                    raise ValueError(
                        "truncated FASTQ response expected={} received={} total_part_bytes={}".format(
                            expected_response_bytes,
                            source_bytes,
                            part.stat().st_size,
                        )
                    )
                if source_is_gzip and expected_total is not None and part.stat().st_size != expected_total:
                    raise ValueError(
                        "incomplete resumed FASTQ expected_total={} actual={}".format(
                            expected_total,
                            part.stat().st_size,
                        )
                    )

            if source_is_gzip:
                source_bytes = part.stat().st_size
            if expected_md5:
                actual_md5 = file_md5(part) if source_is_gzip else source_digest.hexdigest()
                if actual_md5 != expected_md5:
                    retain_resumable_part = False
                    raise ValueError(
                        "checksum mismatch expected={} actual={} bytes={}".format(
                            expected_md5, actual_md5, source_bytes,
                        )
                    )
            if not is_valid_fastq_gzip(part):
                raise ValueError("incomplete FASTQ gzip bytes={}".format(source_bytes))
            publish_partial()
            return
        except Exception as exc:  # pragma: no cover - network retry integration
            last_exc = exc
            if isinstance(exc, urllib.error.HTTPError) and exc.code == 416:
                retain_resumable_part = False
            if part.exists() and not retain_resumable_part:
                discard_partial()
                resume_state = {}
            if attempt == 5:
                break
            time.sleep(2)
    partial_detail = ""
    if part.exists():
        partial_detail = "; resumable_part={} bytes={}".format(
            part,
            part.stat().st_size,
        )
    raise SystemExit(
        "Downloaded FASTQ failed bounded integrity retries: {} ({}{})".format(
            dest,
            last_exc,
            partial_detail,
        )
    )


with metadata_path.open("rt", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    fieldnames = list(reader.fieldnames or [])
    if "run" not in fieldnames:
        raise SystemExit("Metadata is missing required 'run' column: {}".format(metadata_path))
    runs = []
    rows_by_run = {}
    for row in reader:
        run = str(row.get("run", "") or "").strip()
        if not run or run in rows_by_run:
            continue
        if len(run) > 128 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", run):
            raise SystemExit("Metadata contains an unsafe run accession: {!r}".format(run))
        rows_by_run[run] = row
        runs.append(run)

if not runs:
    raise SystemExit("No run accessions were found in metadata: {}".format(metadata_path))

if output_root.is_symlink():
    raise SystemExit("Fallback output root must not be a symlink: {}".format(output_root))
output_root.mkdir(parents=True, exist_ok=True)

if recovery_mode == "reuse-only":
    if not completion_manifest.is_file() or completion_manifest.is_symlink():
        raise SystemExit("No regular public-original manifest is available for offline migration.")
    with completion_manifest.open("rt", encoding="utf-8") as handle:
        previous_manifest = json.load(handle)
    if (
        previous_manifest.get("schema_version") != 3
        or previous_manifest.get("status") != "complete"
        or previous_manifest.get("read_source") != "public-original"
        or not isinstance(previous_manifest.get("runs"), list)
    ):
        raise SystemExit("The existing manifest is not a migratable schema-3 public-original contract.")
    previous_runs = []
    previous_paths = set()
    for entry in previous_manifest["runs"]:
        if not isinstance(entry, dict) or set(entry) != {"run", "status", "files"}:
            raise SystemExit("The existing public-original manifest has an invalid run contract.")
        run = str(entry.get("run", "") or "").strip()
        files = entry.get("files")
        if run == "" or entry.get("status") != "complete" or not isinstance(files, list) or not files:
            raise SystemExit("The existing public-original manifest has an incomplete run: {}".format(run))
        names = []
        for contract in files:
            if not isinstance(contract, dict) or set(contract) != {"path", "size", "sha256"}:
                raise SystemExit("The existing public-original manifest has an invalid FASTQ contract: {}".format(run))
            value = str(contract.get("path", "") or "").strip()
            expected_size = contract.get("size")
            expected_sha256 = str(contract.get("sha256", "") or "")
            relative = pathlib.PurePosixPath(value)
            if (
                len(relative.parts) != 2
                or relative.parts[0] != run
                or not value.endswith(".amalgkit.fastq.gz")
                or not isinstance(expected_size, int)
                or expected_size <= 0
                or re.fullmatch(r"[0-9a-f]{64}", expected_sha256) is None
                or value in previous_paths
            ):
                raise SystemExit("The existing public-original manifest has an unsafe FASTQ contract: {}".format(run))
            path = output_root.joinpath(*relative.parts)
            if path.is_symlink() or not path.is_file() or path.resolve(strict=True) != path:
                raise SystemExit("A public-original FASTQ is unavailable for offline migration: {}".format(value))
            if path.stat().st_size != expected_size:
                raise SystemExit("A public-original FASTQ size changed before offline migration: {}".format(value))
            actual_contract = manifest_file_contract(path)
            if (
                actual_contract["size"] != expected_size
                or actual_contract["sha256"] != expected_sha256
            ):
                raise SystemExit("A public-original FASTQ failed offline migration validation: {}".format(value))
            names.append(relative.parts[1])
            previous_paths.add(value)
        expected_names = (
            ["{}.amalgkit.fastq.gz".format(run)]
            if len(names) == 1
            else [
                "{}_1.amalgkit.fastq.gz".format(run),
                "{}_2.amalgkit.fastq.gz".format(run),
            ]
        )
        if len(names) == 3:
            expected_names.append("{}.amalgkit.fastq.gz".format(run))
        if sorted(names) != sorted(expected_names):
            raise SystemExit("The public-original FASTQ layout is ambiguous for offline migration: {}".format(run))
        previous_runs.append(run)
    if (
        previous_manifest.get("run_count") != len(previous_runs)
        or sorted(previous_runs) != sorted(runs)
        or len(previous_runs) != len(set(previous_runs))
    ):
        raise SystemExit("The public-original manifest run set changed before offline migration.")
    actual_paths = {
        path.relative_to(output_root).as_posix()
        for path in output_root.rglob("*.amalgkit.fastq.gz")
        if path.is_file() or path.is_symlink()
    }
    if actual_paths != previous_paths:
        raise SystemExit("The public-original FASTQ set changed before offline migration.")
if recovery_mode != "reuse-only":
    preserve_previous_completion_manifest()
manifest_runs = []

for run in runs:
    run_dir = output_root / run
    if run_dir.is_symlink():
        raise SystemExit("Fallback run directory must not be a symlink: {}".format(run_dir))
    run_dir.mkdir(parents=True, exist_ok=True)
    existing_single = run_dir / "{}.amalgkit.fastq.gz".format(run)
    existing_paired = [
        run_dir / "{}_1.amalgkit.fastq.gz".format(run),
        run_dir / "{}_2.amalgkit.fastq.gz".format(run),
    ]
    present_paired = [path for path in existing_paired if path.exists() or path.is_symlink()]
    has_single = existing_single.exists() or existing_single.is_symlink()
    fastq_files = metadata_fastq_files(rows_by_run[run])
    if has_single and present_paired and fastq_files and len(fastq_files) != 3:
        raise SystemExit("Existing fallback FASTQ set conflicts with the public layout for run: {}".format(run))
    existing_fastqs = []
    if fastq_files:
        # Metadata may advertise a third file even when both mates are cached.
        expected_paths = [run_dir / name for _, name in public_fastq_layout(run, fastq_files)]
        if all(path.exists() or path.is_symlink() for path in expected_paths):
            existing_fastqs = expected_paths
    elif has_single and not present_paired:
        existing_fastqs = [existing_single]
    elif len(present_paired) == 2:
        existing_fastqs = existing_paired + ([existing_single] if has_single else [])
    if existing_fastqs:
        invalid_fastqs = [path for path in existing_fastqs if not is_valid_fastq_gzip(path)]
        if invalid_fastqs:
            for path in invalid_fastqs:
                preserve_invalid_fastq(path)
            existing_fastqs = []
        else:
            completed_files = [manifest_file_contract(path) for path in existing_fastqs]
            print(
                "Reusing validated fallback FASTQ set for {}: {}".format(
                    run, ",".join(item["path"] for item in completed_files)
                )
            )
            manifest_runs.append({
                "run": run,
                "status": "complete",
                "files": completed_files,
                "stats": write_quant_stats(run, existing_fastqs),
            })
            continue

    if not fastq_files:
        if recovery_mode == "reuse-only":
            raise SystemExit("Offline migration cannot retrieve a missing FASTQ for run: {}".format(run))
        fastq_files = trace_fastq_files(run)
    if not fastq_files:
        fastq_files = ena_fastq_files(run)
    if not fastq_files:
        raise SystemExit("No supported public FASTQ URLs were found for run: {}".format(run))
    source_layout = public_fastq_layout(run, fastq_files)
    if has_single and present_paired and len(source_layout) != 3:
        raise SystemExit("Existing fallback FASTQ set conflicts with the public layout for run: {}".format(run))
    completed_files = []

    for (filename, url, expected_md5, provider), destination_name in source_layout:
        dest = run_dir / destination_name
        if dest.exists() or dest.is_symlink():
            if not is_valid_fastq_gzip(dest):
                raise SystemExit("Existing fallback FASTQ is invalid; refusing to replace it: {}".format(dest))
            print("Reusing validated fallback FASTQ for {}: {}".format(run, dest))
            completed_files.append(manifest_file_contract(dest))
            continue
        download_fastq_atomically(dest, url, expected_md5)
        print("Recovered public FASTQ for {} via {}: {} -> {}".format(run, provider, filename or url, dest))
        completed_files.append(manifest_file_contract(dest))
    manifest_runs.append({
        "run": run,
        "status": "complete",
        "files": completed_files,
        "stats": write_quant_stats(
            run,
            [output_root / item["path"] for item in completed_files],
        ),
    })

bound_paths = {
    contract["path"]
    for entry in manifest_runs
    for contract in entry["files"]
}
quarantine_unbound_fastqs(bound_paths)
manifest = {
    "schema_version": 4,
    "status": "complete",
    "read_source": "public-original",
    "run_count": len(manifest_runs),
    "runs": manifest_runs,
}
manifest_part = completion_manifest.with_name(".getfastq_completion.json.part")
if manifest_part.exists() or manifest_part.is_symlink():
    manifest_part.unlink()
try:
    with manifest_part.open("wt", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    if recovery_mode == "reuse-only":
        preserve_previous_completion_manifest(copy_only=True)
    os.replace(manifest_part, completion_manifest)
finally:
    if manifest_part.exists() or manifest_part.is_symlink():
        manifest_part.unlink()
PY
}

is_public_original_completion_manifest_v3() {
  local completion_manifest=$1
  python - "${completion_manifest}" <<'PY'
import json
import pathlib
import sys

path = pathlib.Path(sys.argv[1])
if path.is_symlink() or not path.is_file() or path.stat().st_size == 0:
    raise SystemExit(1)
try:
    with path.open("rt", encoding="utf-8") as handle:
        manifest = json.load(handle)
except (json.JSONDecodeError, OSError, UnicodeError):
    raise SystemExit(1)
raise SystemExit(
    0
    if (
        manifest.get("schema_version") == 3
        and manifest.get("status") == "complete"
        and manifest.get("read_source") == "public-original"
        and isinstance(manifest.get("runs"), list)
    )
    else 1
)
PY
}

run_amalgkit_getfastq_or_fallback() {
  local status_amalgkit=0
  local initial_log="${dir_tmp}/amalgkit_getfastq.initial.log"

  if run_amalgkit_getfastq_attempt "${amalgkit_rrna_filter}" "initial"; then
    return 0
  else
    status_amalgkit=$?
  fi
  if [[ "${amalgkit_use_prefetched_reads:-0}" == 1 ]]; then
    echo "Prefetched getfastq processing failed. Inspect ${initial_log}; repair the affected cached reads before retrying." >&2
    return 1
  fi
  if [[ ${status_amalgkit} -eq 2 ]] && amalgkit_getfastq_download_interrupted "${initial_log}"; then
    echo "Retrying interrupted public read acquisition with unchanged getfastq settings."
    if run_amalgkit_getfastq_attempt "${amalgkit_rrna_filter}" retry_download; then
      return 0
    else
      status_amalgkit=$?
    fi
    # One final resume only if the failed RUNs form a strict subset.
    if [[ ${status_amalgkit} -eq 2 ]] && amalgkit_getfastq_download_interrupted \
      "${initial_log}" "${dir_tmp}/amalgkit_getfastq.retry_download.log"; then
      echo "Fewer public read downloads failed. Retrying the remaining downloads once."
      run_amalgkit_getfastq_attempt "${amalgkit_rrna_filter}" retry_remaining
      return $?
    fi
    return "${status_amalgkit}"
  fi
  if [[ ${status_amalgkit} -eq 2 && "${amalgkit_rrna_filter}" != no ]]; then
    echo "Retrying amalgkit getfastq once with --rrna_filter no because the previous attempt logged a fatal error."
    run_amalgkit_getfastq_attempt no retry_rrna_filter_no
    return $?
  fi
  echo "amalgkit getfastq failed. See ${initial_log}. Validated run-level outputs remain available for retry." >&2
  return "${status_amalgkit}"
}

































# Bind an explicitly supplied reference set before downloading reads. Its
# historical ORF selection settings cannot be inferred from the three FASTAs.
verify_existing_transcriptome_representatives() {
  local path needs_update
  local -a existing_args
  if [[ ${run_assembly} != 0 || ${run_longestcds} != 0 ||
        ${orf_homology_split:-off} != off || ${orf_catalog_rescue:-auto} == on ||
        ${rnaspades_group_audit:-no} != no || -n "${rnaspades_locus_table:-}${rnaspades_junction_table:-}" ||
        ${artifact_stale_policy:-stop} != stop || ${artifact_legacy_policy:-adopt} == rebuild ]]; then
    echo "orf_representative_mode=existing requires disabled assembly and ORF selection, no grouping overrides and no stale reuse or rebuild." >&2
    return 2
  fi
  for path in "${transcriptome_provenance_dir}/${sp_ub}."{assembly,corset,longest_cds}.json \
              "${dir_transcriptome_assembly_output}/orf_representative_selection/${sp_ub}_orf_selection.tsv" \
              "${dir_transcriptome_assembly_output}/orf_catalog_rescue/${sp_ub}.tsv"; do
    if [[ -e "${path}" || -L "${path}" ]]; then
      echo "Found producer artifacts (${path}). Use the original producer settings or stage a verified FASTA set in a separate workspace." >&2
      return 1
    fi
  done
  for path in "${file_isoform}" "${file_longestcds}" "${file_longestcds_transcript}"; do
    if [[ ! -f "${path}" || ! -s "${path}" || -L "${path}" ]]; then
      echo "Expected a regular, nonempty transcriptome FASTA: ${path}" >&2
      return 1
    fi
  done
  gg_artifact_contract_init existing_args transcriptome_existing_representatives "${sp_ub}" \
    "${transcriptome_provenance_dir}/${sp_ub}.existing_representatives.json" || return $?
  gg_artifact_set_needs_update needs_update "${existing_args[@]}" \
    --output "isoforms=${file_isoform}" --output-fasta-type isoforms=dna \
    --output "longest_cds=${file_longestcds}" --output-fasta-type longest_cds=dna \
    --output "longest_transcript=${file_longestcds_transcript}" --output-fasta-type longest_transcript=dna || return $?
  if [[ ${needs_update} != 0 ]]; then
    echo "Could not verify existing transcriptome representatives for ${sp_ub}." >&2
    return 1
  fi
}

require_rnaspades_memory_budget() {
  if [[ "${GG_SCHEDULER_KIND:-}" == slurm || -n "${SLURM_JOB_ID:-}" ]]; then
    case "${GG_MEM_TOTAL_SOURCE:-unknown}" in
      slurm-env|slurm-alloc-tres|explicit) ;;
      *)
        echo "rnaSPAdes: Slurm memory could not be verified. Use --mem/--mem-per-cpu or set GG_MEM_TOTAL_GB to the confirmed allocation. Refusing the estimated budget." >&2
        return 1
        ;;
    esac
  fi
  if [[ ! "${1:-}" =~ ^[1-9][0-9]*$ ]]; then
    echo "rnaSPAdes: no memory remains after the assembly reserve. Increase the allocation or correct the reserve." >&2
    return 1
  fi
}

run_mintx_species() {
  local scratch cpus memory value
  local cpu_offset=${assembly_cpu_offset-0} ram_offset=${assembly_ram_offset-0}
  local reserve=${GG_MEM_TOOL_RESERVE_GB:-0} total=${GG_MEM_TOTAL_GB:-${GG_MEM_TOOL_GB}}
  for value in "${cpu_offset}" "${ram_offset}" "${reserve}" "${total}" "${GG_MEM_TOOL_GB}" "${GG_TASK_CPUS}"; do
    if [[ ! "${value}" =~ ^(0|[1-9][0-9]{0,8})$ ]]; then
      echo "Invalid MinTx CPU or memory allocation or assembly offset: ${value}" >&2
      return 1
    fi
  done
  if (( ram_offset > reserve )); then reserve=${ram_offset}; fi
  cpus=$((GG_TASK_CPUS - cpu_offset))
  memory=$((total - reserve))
  if (( memory > GG_MEM_TOOL_GB )); then memory=${GG_MEM_TOOL_GB}; fi
  if (( cpus < 1 || memory < 1 )); then
    echo "No CPUs or RAM left for MinTx after assembly reservations." >&2
    return 1
  fi
  scratch=$(gg_task_tmp_path "${gg_workspace_output_dir}/transcriptome_assembly/.mintx_tmp/${GG_ARRAY_TASK_ID}") || return 1
  OMP_NUM_THREADS="${cpus}" OPENBLAS_NUM_THREADS="${cpus}" python "${gg_support_dir}/gg_mintx.py" \
    --plans "${gg_workspace_input_dir}/mintx" --index "${GG_ARRAY_TASK_ID}" \
    --output "${gg_workspace_output_dir}/transcriptome_assembly/mintx" \
    --scratch "${scratch}" --sra-cache "${gg_workspace_downloads_dir}/mintx" \
    --threads "${cpus}" --memory-gb "${memory}" \
    --genetic-code "${genetic_code}" --gzip "${gzip_final_outputs:-1}" \
    --mode "${mintx_mode:-full}" --download "${mintx_download:-0}" \
    --vdb-library "${mintx_vdb_library:-}" --db-dir "${mintx_db_dir:-}" --lineage "${mintx_lineage:-}" \
    --swissprot-fasta "${mintx_swissprot_fasta:-}" --mapping "${mintx_mapping:-}" --source "${mintx_source-Swiss-Prot}"
}

if [[ "${GG_CORE_SOURCE_ONLY:-0}" == "1" ]]; then
  return 0 2>/dev/null || exit 0
fi

if [[ "${requested_assembly_method}" == mintx ]]; then
  if [[ "${quantification_only:-0}" == 1 ]]; then
    requested_assembly_method=auto
  else
    run_mintx_species
    exit $?
  fi
fi

# Setting modes
if [[ ${gg_debug_mode:-0} -eq 1 && "${quantification_only:-0}" != 1 ]]; then
  enable_all_run_flags_for_debug_mode
  echo "gg debug mode: max_assembly_input_fastq_size is set to 30,000,000 bp."
  max_assembly_input_fastq_size="30,000,000"
fi

dir_transcriptome_assembly_output="${gg_workspace_output_dir}/transcriptome_assembly"
if [[ "${quantification_only:-0}" == 1 ]]; then
  dir_transcriptome_assembly_output="${gg_workspace_output_dir}/transcriptome_quantification"
  if [[ -L "${dir_transcriptome_assembly_output}" || -L "${dir_transcriptome_assembly_output}/amalgkit_getfastq" ]]; then
    echo "Refusing a redirected quantification output or reads directory." >&2
    exit 1
  fi
fi
dir_input_fastq="${gg_workspace_input_dir}/species_rnaseq"
dir_input_sra_list="${gg_workspace_input_dir}/query_sra_id"
dir_input_amalgkit_metadata="$(transcriptome_metadata_input_root "${gg_workspace_input_dir}" "${transcriptome_metadata_input_subdir:-amalgkit_metadata}")" || exit 1
dir_generated_amalgkit_metadata="${dir_transcriptome_assembly_output}/amalgkit_metadata"
dir_amalgkit_quant="${dir_transcriptome_assembly_output}/amalgkit_quant"

validate_transcriptome_tmp_limits || exit 1
if [[ -n "${transcriptome_getfastq_cache_dir}" ]]; then
  if [[ "${transcriptome_getfastq_cache_dir}" != /* || \
    "${transcriptome_getfastq_cache_dir}" == *[:,]* || \
    "${transcriptome_getfastq_cache_dir}" == *$'\n'* || \
    "${transcriptome_getfastq_cache_dir}" == */.. || \
    "${transcriptome_getfastq_cache_dir}" == */../* ]]; then
    echo "transcriptome_getfastq_cache_dir must be an absolute path without colons, commas, newlines or parent traversal." >&2
    exit 1
  fi
  if [[ "${transcriptome_getfastq_cache_dir%/}" == "" || \
    "${transcriptome_getfastq_cache_dir%/}" == "/" ]]; then
    echo "transcriptome_getfastq_cache_dir must not be the filesystem root." >&2
    exit 1
  fi
  if [[ -e "${transcriptome_getfastq_cache_dir}" && \
    ( ! -d "${transcriptome_getfastq_cache_dir}" || -L "${transcriptome_getfastq_cache_dir}" ) ]]; then
    echo "transcriptome_getfastq_cache_dir is not a real directory: ${transcriptome_getfastq_cache_dir}" >&2
    exit 1
  fi
  case "${transcriptome_getfastq_cache_dir%/}" in
    "${dir_transcriptome_assembly_output}"|"${dir_transcriptome_assembly_output}"/*)
      echo "transcriptome_getfastq_cache_dir must be outside transcriptome_assembly output: ${transcriptome_getfastq_cache_dir}" >&2
      exit 1
      ;;
  esac
  ensure_dir "${transcriptome_getfastq_cache_dir}"
  if [[ -L "${transcriptome_getfastq_cache_dir}" || ! -d "${transcriptome_getfastq_cache_dir}" ]]; then
    echo "Refusing an unsafe transcriptome getfastq cache directory: ${transcriptome_getfastq_cache_dir}" >&2
    exit 1
  fi
  getfastq_cache_enabled=1
fi

if [[ "${mode_transcriptome_assembly}" != "auto" && "${mode_transcriptome_assembly}" != "sraid" && "${mode_transcriptome_assembly}" != "fastq" && "${mode_transcriptome_assembly}" != "metadata" ]]; then
  echo "Invalid mode_transcriptome_assembly: ${mode_transcriptome_assembly}"
  echo 'mode_transcriptome_assembly must be one of "auto", "sraid", "fastq", or "metadata". Exiting.'
  exit 1
fi

fastq_mode_dirs=()
if [[ -d "${dir_input_fastq}" ]]; then
  mapfile -t fastq_mode_dirs < <(find "${dir_input_fastq}" -mindepth 1 -maxdepth 1 -type d ! -name '.*' | sort)
fi
sra_mode_files=()
if [[ -d "${dir_input_sra_list}" ]]; then
  mapfile -t sra_mode_files < <(find "${dir_input_sra_list}" -mindepth 1 -maxdepth 1 -type f ! -name '.*' | sort)
fi
metadata_mode_files=()
if [[ -d "${dir_input_amalgkit_metadata}" ]]; then
  mapfile -t metadata_mode_files < <(find "${dir_input_amalgkit_metadata}" -mindepth 1 -maxdepth 1 -type f ! -name '.*' | sort)
fi

available_transcriptome_modes=()
if [[ ${#fastq_mode_dirs[@]} -gt 0 ]]; then
  available_transcriptome_modes+=("fastq")
fi
if [[ ${#sra_mode_files[@]} -gt 0 ]]; then
  available_transcriptome_modes+=("sraid")
fi
if [[ ${#metadata_mode_files[@]} -gt 0 ]]; then
  available_transcriptome_modes+=("metadata")
fi

selected_transcriptome_mode="${mode_transcriptome_assembly}"
if [[ "${mode_transcriptome_assembly}" == "auto" ]]; then
  if [[ ${#available_transcriptome_modes[@]} -eq 0 ]]; then
    echo "No valid transcriptome input mode is available. Skipping transcriptome assembly workflow."
    exit 0
  fi
  if [[ ${#available_transcriptome_modes[@]} -gt 1 ]]; then
    echo "mode_transcriptome_assembly=auto is ambiguous. Multiple input layouts are available: ${available_transcriptome_modes[*]}"
    echo 'Set mode_transcriptome_assembly explicitly to one of "sraid", "fastq", or "metadata". Exiting.'
    exit 1
  fi
  selected_transcriptome_mode="${available_transcriptome_modes[0]}"
  echo "Auto-detected transcriptome input mode: ${selected_transcriptome_mode}"
else
  case "${selected_transcriptome_mode}" in
    "fastq")
      if [[ ! -d "${dir_input_fastq}" ]]; then
        echo "Missing mode_transcriptome_assembly=fastq input directory: ${dir_input_fastq}"
        exit 1
      fi
      if [[ ${#fastq_mode_dirs[@]} -eq 0 ]]; then
        echo "Input directory is empty for mode_transcriptome_assembly=fastq: ${dir_input_fastq}"
        exit 1
      fi
      ;;
    "sraid")
      if [[ ! -d "${dir_input_sra_list}" ]]; then
        echo "Missing mode_transcriptome_assembly=sraid input directory: ${dir_input_sra_list}"
        exit 1
      fi
      if [[ ${#sra_mode_files[@]} -eq 0 ]]; then
        echo "Input directory is empty for mode_transcriptome_assembly=sraid: ${dir_input_sra_list}"
        exit 1
      fi
      ;;
    "metadata")
      if [[ ! -d "${dir_input_amalgkit_metadata}" ]]; then
        echo "Missing mode_transcriptome_assembly=metadata input directory: ${dir_input_amalgkit_metadata}"
        exit 1
      fi
      if [[ ${#metadata_mode_files[@]} -eq 0 ]]; then
        echo "Input directory is empty for mode_transcriptome_assembly=metadata: ${dir_input_amalgkit_metadata}"
        exit 1
      fi
      ;;
  esac
fi
if [[ ! "${GG_ARRAY_TASK_ID}" =~ ^[0-9]+$ ]] || [[ ${GG_ARRAY_TASK_ID} -lt 1 ]]; then
  echo "Invalid GG_ARRAY_TASK_ID value (must be a positive integer): ${GG_ARRAY_TASK_ID}"
  exit 1
fi

if [[ "${selected_transcriptome_mode}" == "fastq" ]]; then
  echo 'Mode: fastq input'
  dirs=( "${fastq_mode_dirs[@]}" )
  id=$((GG_ARRAY_TASK_ID - 1))
  if [[ ${id} -ge ${#dirs[@]} ]]; then
    echo "Input fastq directory not found, probably due to the out-of-range specification of array jobs. Exiting."
    exit 1
  fi
  dir_species_fastq="${dirs[${id}]}"
  sp_ub="$(basename "${dir_species_fastq}")"
  files_fastq=()
  native_fastq_listing=$(discover_verified_native_fastq_files "${dir_species_fastq}") || exit 1
  if [[ -n "${native_fastq_listing}" ]]; then
    mapfile -t files_fastq <<< "${native_fastq_listing}"
  fi
  unset native_fastq_listing
  echo "Input fastq directory: ${dir_species_fastq}"
  echo "Species: ${sp_ub}"
  printf 'Input fastq files: %s\n' "${files_fastq[*]}"
  if [[ ! -d "${dir_species_fastq}" || ${#files_fastq[@]} -eq 0 ]]; then
    echo "No FASTQ files were found for species ${sp_ub} in: ${dir_species_fastq}. Exiting."
    exit 1
  fi
elif [[ "${selected_transcriptome_mode}" == "sraid" ]]; then
  echo 'Mode: sraid input'
  files=( "${sra_mode_files[@]}" )
  id=$((GG_ARRAY_TASK_ID - 1))
  if [[ ${id} -ge ${#files[@]} ]]; then
    echo "Input SRA list file not found, probably due to the out-of-range specification of array jobs. Exiting."
    exit 1
  fi
  file_input_sra_list="${files[${id}]}"
  if [[ ! -f "${file_input_sra_list}" ]]; then
    echo "Input SRA list file not found, probably due to the out-of-range specification of array jobs. Exiting."
    exit 1
  fi
  sra_ids=()
  mapfile -t sra_ids < "${file_input_sra_list}"
  sp_ub="$(gg_species_name_from_path_or_dot "${file_input_sra_list}")"
  echo "Input SRA list file: ${file_input_sra_list}"
  echo "Species: ${sp_ub}"
  echo "Number of input SRA IDs: ${#sra_ids[@]}"
  printf 'Input SRA IDs: %s\n' "${sra_ids[*]}"
  if [[ ${#sra_ids[@]} -eq 0 ]]; then
    echo "SRA IDs not found, probably due to the out-of-range specification of array jobs. Exiting."
    exit 1
  fi
elif [[ "${selected_transcriptome_mode}" == "metadata" ]]; then
  echo 'Mode: metadata input'
  files=( "${metadata_mode_files[@]}" )
  id=$((GG_ARRAY_TASK_ID - 1))
  if [[ ${id} -ge ${#files[@]} ]]; then
    echo "Input metadata file not found, probably due to the out-of-range specification of array jobs. Exiting."
    exit 1
  fi
  file_metadata="${files[${id}]}"
  sp_ub="$(gg_species_name_from_path_or_dot "${file_metadata}")"
  echo "Input metadata file: ${file_metadata}"
  echo "Species: ${sp_ub}"
  if [[ ! -f "${file_metadata}" ]]; then
    echo "Input metadata file not found, probably due to the out-of-range specification of array jobs. Exiting."
    exit 1
  fi
fi

transcriptome_task_key="${GG_ARRAY_TASK_ID}_${sp_ub}"
if [[ "${quantification_only:-0}" == 1 ]]; then
  transcriptome_task_key="0_${sp_ub}"
fi
dir_tmp=$(gg_task_tmp_path "${dir_transcriptome_assembly_output}/tmp/${transcriptome_task_key}") || exit 1
transcriptome_tmp_root=$(dirname "${dir_tmp}")
if [[ -L "${dir_tmp}" || ( -e "${dir_tmp}" && ! -d "${dir_tmp}" ) ]]; then
  echo "Refusing an unsafe transcriptome scratch path: ${dir_tmp}" >&2
  exit 1
fi
if [[ "${quantification_only:-0}" == 1 ]]; then
  # This lock stays outside the scratch tree that normal completion retires.
  acquire_transcriptome_species_lock "${dir_transcriptome_assembly_output}/.locks/${sp_ub}" || exit 1
  trap 'release_transcriptome_species_lock_on_exit' EXIT
  trap 'exit 129' HUP
  trap 'exit 130' INT
  trap 'exit 143' TERM
else
  cleanup_transcriptome_tmp "${transcriptome_tmp_root}" "$(basename "${dir_tmp}")" || exit 1
  acquire_transcriptome_tmp_lock "${dir_tmp}/.gg_active.lock" || exit 1
fi
if [[ ${getfastq_cache_enabled} -eq 1 ]]; then
  dir_amalgkit_getfastq_sp="${transcriptome_getfastq_cache_dir}/${sp_ub}"
  if [[ -e "${dir_amalgkit_getfastq_sp}" && \
    ( ! -d "${dir_amalgkit_getfastq_sp}" || -L "${dir_amalgkit_getfastq_sp}" ) ]]; then
    echo "Refusing an unsafe species getfastq cache path: ${dir_amalgkit_getfastq_sp}" >&2
    exit 1
  fi
  ensure_dir "${dir_amalgkit_getfastq_sp}"
else
  dir_amalgkit_getfastq_sp="${dir_transcriptome_assembly_output}/amalgkit_getfastq/${sp_ub}"
fi
dir_amalgkit_download_dir="${gg_workspace_downloads_dir}"
if [[ "${quantification_only:-0}" == 1 ]]; then
  if [[ -L "${dir_amalgkit_getfastq_sp}" || -L "${dir_tmp}/downloads" ]]; then
    echo "Refusing a redirected job-owned read directory." >&2
    exit 1
  fi
  dir_amalgkit_download_dir="${dir_tmp}/downloads"
fi
dir_amalgkit_download_lock_dir="${gg_workspace_downloads_dir}/locks"
amalgkit_rrna_filter_jobs="${amalgkit_rrna_filter_jobs:-1}"
amalgkit_rrna_filter_chunk_spots="${amalgkit_rrna_filter_chunk_spots:-5000000}"
amalgkit_rrna_filter_memory_limit="${amalgkit_rrna_filter_memory_limit:-32G}"
dir_mmseqs2_db="${gg_workspace_downloads_dir}/mmseqs2"
file_input_amalgkit_metadata="${dir_input_amalgkit_metadata}/${sp_ub}_metadata.tsv"
file_generated_amalgkit_metadata="${dir_generated_amalgkit_metadata}/${sp_ub}_metadata.tsv"
if [[ "${selected_transcriptome_mode}" == "metadata" ]]; then
  file_amalgkit_metadata="${file_input_amalgkit_metadata}"
else
  file_amalgkit_metadata="${file_generated_amalgkit_metadata}"
fi
file_amalgkit_read_technology="${dir_transcriptome_assembly_output}/amalgkit_read_technology/${sp_ub}_read_technology.tsv"
file_amalgkit_read_technology_summary_sh="${dir_tmp}/metadata/read_technology.summary.sh"
file_amalgkit_getfastq_legacy_safely_removed_flag="${dir_transcriptome_assembly_output}/amalgkit_getfastq/${sp_ub}_safely_removed.txt"
file_isoform="${dir_transcriptome_assembly_output}/assembled_transcripts_with_isoforms/${sp_ub}_isoform.fa.gz"
file_corset_clusters="${dir_transcriptome_assembly_output}/corset_clusters/${sp_ub}_corset.clusters.tsv"
file_corset_counts="${dir_transcriptome_assembly_output}/corset_counts/${sp_ub}_corset.counts.tsv"
file_longestcds="${dir_transcriptome_assembly_output}/longest_cds/${sp_ub}_longestCDS.fa.gz"
file_longestcds_transcript="${dir_transcriptome_assembly_output}/longest_cds_transcript/${sp_ub}_longestCDS.transcript.fa.gz"
file_longestcds_fx2tab="${dir_transcriptome_assembly_output}/longest_cds_fx2tab/${sp_ub}_longestCDS.fx2tab_cds.tsv"
file_longestcds_mmseqs2taxonomy="${dir_transcriptome_assembly_output}/longest_cds_mmseqs2taxonomy/${sp_ub}_longestCDS.mmseqs2taxonomy.tsv"
file_longestcds_contamination_removal_fasta="${dir_transcriptome_assembly_output}/longest_cds_contamination_removal_fasta/${sp_ub}_longestCDS_contamination_removal.fa.gz"
file_longestcds_contamination_removal_tsv="${dir_transcriptome_assembly_output}/longest_cds_contamination_removal_tsv/${sp_ub}_longestCDS_contamination_removal.tsv"
file_assembly_stat="${dir_transcriptome_assembly_output}/assembly_stat/${sp_ub}_assembly_stat.tsv"
file_busco_full_cdna_isoforms="${dir_transcriptome_assembly_output}/busco_full_cdna_isoforms/${sp_ub}_busco.full.tsv"
file_busco_short_cdna_isoforms="${dir_transcriptome_assembly_output}/busco_short_cdna_isoforms/${sp_ub}_busco.short.txt"
file_busco_full_longest_cds="${dir_transcriptome_assembly_output}/busco_full_longest_cds/${sp_ub}_busco.full.tsv"
file_busco_short_longest_cds="${dir_transcriptome_assembly_output}/busco_short_longest_cds/${sp_ub}_busco.short.txt"
file_busco_full_longest_cds_filtered="${dir_transcriptome_assembly_output}/busco_full_longest_cds_contamination_removal/${sp_ub}_busco.full.tsv"
file_busco_short_longest_cds_filtered="${dir_transcriptome_assembly_output}/busco_short_longest_cds_contamination_removal/${sp_ub}_busco.short.txt"
file_amalgkit_merge_efflen=$(amalgkit_matrix_path "${dir_transcriptome_assembly_output}/amalgkit_merge/${sp_ub}/${sp_ub}_eff_length.tsv") || exit $?
file_amalgkit_merge_count=$(amalgkit_matrix_path "${dir_transcriptome_assembly_output}/amalgkit_merge/${sp_ub}/${sp_ub}_est_counts.tsv") || exit $?
file_amalgkit_merge_tpm=$(amalgkit_matrix_path "${dir_transcriptome_assembly_output}/amalgkit_merge/${sp_ub}/${sp_ub}_tpm.tsv") || exit $?
file_amalgkit_merge_metadata="${dir_transcriptome_assembly_output}/amalgkit_merge/${sp_ub}/${sp_ub}_metadata.tsv"
file_multispecies_summary="${dir_transcriptome_assembly_output}/annotation_summary/assembly_stat_summary.pdf"
transcriptome_provenance_dir="${dir_transcriptome_assembly_output}/artifact_provenance"

ensure_dir "${dir_tmp}"
ensure_dir "${dir_amalgkit_download_dir}"
ensure_dir "${dir_amalgkit_download_lock_dir}"
cd "${dir_tmp}"
amalgkit_ncbi_metadata_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_ncbi_metadata_max_concurrency}" "amalgkit_ncbi_metadata_max_concurrency")"
amalgkit_ncbi_download_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_ncbi_download_max_concurrency}" "amalgkit_ncbi_download_max_concurrency")"
amalgkit_aws_download_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_aws_download_max_concurrency}" "amalgkit_aws_download_max_concurrency")"
amalgkit_gcp_download_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_gcp_download_max_concurrency}" "amalgkit_gcp_download_max_concurrency")"
amalgkit_gsa_download_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_gsa_download_max_concurrency}" "amalgkit_gsa_download_max_concurrency")"
case "${amalgkit_read_source_format}" in
  auto|fastq|sra) ;;
  *) echo "amalgkit_read_source_format must be auto, fastq, or sra." >&2; exit 1 ;;
esac
case "${amalgkit_allow_read_format_fallback}" in
  auto|yes|no) ;;
  *) echo "amalgkit_allow_read_format_fallback must be auto, yes, or no." >&2; exit 1 ;;
esac
if [[ "${amalgkit_read_source_format}" != auto && "${amalgkit_allow_read_format_fallback}" == auto ]]; then
  # Explicit format selections use the same acquisition and cache policy as no.
  amalgkit_allow_read_format_fallback=no
fi
if [[ "${amalgkit_use_prefetched_reads}" != 0 && "${amalgkit_use_prefetched_reads}" != 1 ]]; then
  echo "amalgkit_use_prefetched_reads must be 0 or 1." >&2
  exit 1
fi


# shellcheck shell=bash
# Sourced by gg_transcriptome_generation_core.sh.

task="amalgkit metadata/integrate"
metadata_needs_update=0
gg_artifact_contract_init metadata_provenance_args "transcriptome_metadata" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.metadata.json"
if [[ "${selected_transcriptome_mode}" == "sraid" ]]; then
  metadata_provenance_args+=(--input "sra_list=${file_input_sra_list}")
elif [[ "${selected_transcriptome_mode}" == "fastq" ]]; then
  native_fastq_metadata_bindings=$(discover_native_fastq_files "${dir_species_fastq}" provenance) || exit $?
  mapfile -t native_fastq_metadata_inputs <<< "${native_fastq_metadata_bindings}"
  metadata_provenance_args+=("${native_fastq_metadata_inputs[@]}")
fi
metadata_provenance_args+=(
  --output "metadata=${file_amalgkit_metadata}"
  --parameter "input_mode=${selected_transcriptome_mode}"
  --parameter "sra_strategy_query=${amalgkit_sra_strategy_query}"
)
if [[ "${selected_transcriptome_mode}" != "metadata" ]]; then
  gg_artifact_prepare_stage metadata_needs_update run_amalgkit_metadata_or_integrate "${metadata_provenance_args[@]}" || exit $?
fi
if [[ "${selected_transcriptome_mode}" != "metadata" && ${metadata_needs_update} -eq 1 && ${run_amalgkit_metadata_or_integrate} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ -e "./metadata" ]]; then
    rm -rf -- "./metadata"
  fi

  if [[ "${selected_transcriptome_mode}" == "sraid" ]]; then
    search_string=$(build_entrez_or_search_string_from_file "${file_input_sra_list}")
    if [[ -n "${amalgkit_sra_strategy_query}" ]]; then
      search_string="${search_string} AND (${amalgkit_sra_strategy_query})"
    fi
    echo "Entrez strategy filter: ${amalgkit_sra_strategy_query:-disabled}"
    if ! run_amalgkit_metadata_query "${search_string}"; then
      echo "amalgkit metadata did not safely finish. Exiting."
      exit 1
    fi

    sp_space="${sp_ub//_/ }"
    extract_sraid_metadata_rows_for_species "./metadata/metadata.tsv" "${sp_space}" "./metadata.tsv"
    if [[ -n "${amalgkit_sra_strategy_query}" ]]; then
      missing_requested_sra_ids=()
      mapfile -t missing_requested_sra_ids < <(extract_requested_accessions_missing_from_metadata "./metadata.tsv" "${file_input_sra_list}")
      if [[ ${#missing_requested_sra_ids[@]} -gt 0 ]]; then
        missing_accessions_csv=$(csv_join_from_array "${missing_requested_sra_ids[@]}")
        echo "Strategy-filtered metadata lookup is missing ${#missing_requested_sra_ids[@]} requested accession(s): ${missing_accessions_csv}"
        echo "Retrying the missing accessions without the Entrez strategy filter and keeping transcriptomic rows such as lib_source=TRANSCRIPTOMIC even when lib_strategy=OTHER."
        printf '%s\n' "${missing_requested_sra_ids[@]}" > "./metadata_missing_accessions.txt"
        relaxed_search_string=$(build_entrez_or_search_string_from_file "./metadata_missing_accessions.txt")
        rm -rf -- "./metadata"
        if ! run_amalgkit_metadata_query "${relaxed_search_string}"; then
          echo "Relaxed accession-driven amalgkit metadata retry did not safely finish. Exiting."
          exit 1
        fi
        extract_transcriptomic_rows_for_requested_accessions "./metadata/metadata.tsv" "./metadata_missing_accessions.txt" "./metadata.relaxed.tsv"
        if metadata_table_has_data_rows "./metadata.relaxed.tsv"; then
          merge_metadata_tables_by_run "./metadata.tsv" "./metadata.relaxed.tsv" "./metadata.merged.tsv"
          mv_out "./metadata.merged.tsv" "./metadata.tsv"
          echo "Relaxed accession-driven metadata fallback retained $(($(wc -l < "./metadata.relaxed.tsv") - 1)) transcriptomic run(s)."
        else
          echo "Relaxed accession-driven metadata fallback did not recover transcriptomic metadata for the missing accessions."
        fi
      fi
    fi
    if ! metadata_table_has_data_rows "./metadata.tsv"; then
      echo "No metadata rows matched species '${sp_space}' in ./metadata/metadata.tsv. Exiting."
      echo "If the accession exists in SRA but was excluded by the Entrez strategy clause, relax amalgkit_sra_strategy_query or set it empty to disable strategy filtering."
      echo 'If the run is small-RNA/miRNA rather than transcriptome assembly input, prefer a different accession or provide explicit metadata/FASTQ inputs instead of mode_transcriptome_assembly="sraid".'
      exit 1
    fi

  elif [[ "${selected_transcriptome_mode}" == "fastq" ]]; then
    amalgkit integrate \
      --out_dir "./" \
      --download_dir "${dir_amalgkit_download_dir}" \
      --fastq_dir "${dir_species_fastq}" \
      --threads "${GG_TASK_CPUS}" \
      --remove_tmp yes

    repair_private_fastq_metadata_scientific_names \
      "./metadata_private_fastq.tsv" \
      "${sp_ub}" \
      "${gg_support_dir}"
    mv_out "./metadata_private_fastq.tsv" "./metadata.tsv"
  fi

  if [[ -s "./metadata.tsv" ]]; then
    mv_out "./metadata.tsv" "${file_amalgkit_metadata}"
  else
    echo "metadata.tsv not found. Exiting."
    exit 1
  fi

  if [[ "${selected_transcriptome_mode}" == "fastq" ]]; then
    validate_native_fastq_provenance_bindings "${dir_species_fastq}" "${native_fastq_metadata_bindings}" || exit $?
  fi
  gg_artifact_record "${metadata_provenance_args[@]}"

  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

ensure_parent_dir "${file_amalgkit_read_technology}"
ensure_parent_dir "${file_amalgkit_read_technology_summary_sh}"
if [[ -e "${file_amalgkit_read_technology_summary_sh}" ]]; then
  rm -f -- "${file_amalgkit_read_technology_summary_sh}"
fi
detect_transcriptome_read_technology_from_metadata "${file_amalgkit_metadata}" "${file_amalgkit_read_technology}" "${file_amalgkit_read_technology_summary_sh}"
configure_transcriptome_runtime_from_detected_metadata

if [[ "${orf_representative_mode:-}" == existing ]]; then
  verify_existing_transcriptome_representatives || exit $?
fi

select_transcriptome_quant_reference() {
  file_kallisto_reference_fasta=""
  file_quant_transcript_map=""
  quant_transcript_map_sha256=""
  if [[ ${kallisto_reference} == 'species_transcript' ]]; then
    if [[ -z "${representative_inputs}" ]]; then
      echo "species_transcript quantification requires verified representative_inputs." >&2
      return 1
    fi
    file_quant_transcript_map="${dir_tmp}/transcript_gene.tsv"
    file_kallisto_reference_fasta=$(python "${gg_support_dir}/gene_model_refinement.py" verify-quant-transcripts \
      --inputs "${representative_inputs}" --species "${sp_ub}" --gene-map "${file_quant_transcript_map}") || return 1
    quant_transcript_map_sha256=$(sha256sum -- "${file_quant_transcript_map}") || return 1
    quant_transcript_map_sha256=${quant_transcript_map_sha256%% *}
  elif [[ ${kallisto_reference} == 'species_cds' ]]; then
    if [[ -n "${representative_inputs}" ]]; then
      # Existing outputs can still trigger a provenance check or automatic rebuild.
      if [[ ${run_amalgkit_quant} -eq 1 || -s "${transcriptome_provenance_dir}/${sp_ub}.quant.json" ||
            -e "${dir_amalgkit_quant}/${sp_ub}" || -e "${dir_amalgkit_quant}/${sp_ub}.zip" ]]; then
        file_kallisto_reference_fasta=$(python "${gg_support_dir}/gene_model_refinement.py" verify-inputs \
          --inputs "${representative_inputs}" --field cds --species "${sp_ub}") || return 1
      fi
    else
      dir_kallisto_species_cds="${gg_workspace_input_dir}/species_cds"
      kallisto_ref_candidates=()
      mapfile -t kallisto_ref_candidates < <(gg_find_species_files_by_label "${dir_kallisto_species_cds}" "${sp_ub}")
      if [[ ${#kallisto_ref_candidates[@]} -eq 1 ]]; then
        file_kallisto_reference_fasta="${kallisto_ref_candidates[0]}"
      elif [[ ${run_amalgkit_quant} -eq 1 ]]; then
        echo "Expected exactly one species_cds reference for ${sp_ub}; found ${#kallisto_ref_candidates[@]}. Exiting."
        return 1
      fi
    fi
  elif [[ ${kallisto_reference} == 'longest_transcript' ]]; then
    file_kallisto_reference_fasta=${file_longestcds_transcript}
  elif [[ ${kallisto_reference} == 'longest_cds' ]]; then
    file_kallisto_reference_fasta=${file_longestcds}
  elif [[ ${kallisto_reference} == 'contamination_removed_longest_cds' ]]; then
    file_kallisto_reference_fasta=${file_longestcds_contamination_removal_fasta}
  else
    echo "Unknown kallisto_reference: ${kallisto_reference}" >&2
    return 1
  fi
}

prepare_transcriptome_quantification() {
  file_amalgkit_quant_metadata=$(resolve_transcriptome_quant_metadata \
    "${file_amalgkit_metadata}" "${dir_amalgkit_getfastq_sp}") || return $?
  quant_needs_update=0
  gg_artifact_contract_init quant_provenance_args "transcriptome_quant" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.quant.json"
  quant_provenance_args+=(
    --input "metadata=${file_amalgkit_metadata}"
    --input "getfastq_completion=${dir_amalgkit_getfastq_sp}/getfastq_completion.json"
    --input "reference=${file_kallisto_reference_fasta}"
    --output "quant_directory=${dir_amalgkit_quant}/${sp_ub}"
    --parameter "reference_type=${kallisto_reference}"
    --parameter "quant_backend=${amalgkit_quant_backend}"
    --parameter "oarfish_seq_tech=${amalgkit_oarfish_seq_tech}"
    --parameter "oarfish_options=${amalgkit_oarfish_options}"
    --parameter "clean_fastq=no"
    --parameter "build_index=yes"
  )
  if [[ "${amalgkit_read_source_format:-auto}" != auto ]]; then
    quant_provenance_args+=(--parameter "read_source_format=${amalgkit_read_source_format:-auto}"
      --parameter "allow_read_format_fallback=${amalgkit_allow_read_format_fallback:-no}")
  fi
  if [[ "${file_amalgkit_quant_metadata}" != "${file_amalgkit_metadata}" ]]; then
    quant_provenance_args+=(
      --input "gsa_measured_metadata=${file_amalgkit_quant_metadata}"
      --input "gsa_metadata_state=${dir_amalgkit_getfastq_sp}/gsa_metadata_state.json"
    )
  fi
  if [[ "${kallisto_reference}" == "species_cds" && -n "${representative_inputs}" ]]; then
    quant_provenance_args+=(--input "representative_inputs=${representative_inputs}")
  fi
  if [[ -n "${file_quant_transcript_map}" ]]; then
    quant_provenance_args+=(--parameter "transcript_gene_map_sha256=${quant_transcript_map_sha256}")
  fi
  quant_output_validation=""
  # A published ZIP already passed the structured checks. Compare its
  # logical byte identity against the recorded result without reparsing TSVs.
  # gg-cache-guard: audited - the else branch proves output identity before reuse.
  if [[ ${run_amalgkit_quant} -eq 1 &&
      ( ! -s "${quant_manifest}" || ! -e "${quant_species_output_dir}.zip" ||
        "${artifact_stale_policy:-stop}" == reuse ) ]] && ! quant_output_validation=$(python \
    "${gg_support_dir}/validate_transcriptome_quant_outputs.py" \
    --metadata "${file_amalgkit_quant_metadata}" \
    --quant-root "${dir_amalgkit_quant}/${sp_ub}" 2>&1)
  then
    echo "Existing amalgkit quant output is unavailable or invalid; rebuilding: ${quant_output_validation}" >&2
    quant_needs_update=1
  else
    gg_artifact_prepare_stage quant_needs_update run_amalgkit_quant "${quant_provenance_args[@]}" || return $?
  fi
}

quant_species_output_dir="${dir_amalgkit_quant%/}/${sp_ub}"
quant_archive_script="${gg_support_dir}/archive_transcriptome_quant.py"
quant_manifest="${transcriptome_provenance_dir}/${sp_ub}.quant.json"
quantification_reused=0
if [[ "${quantification_only:-0}" == 1 ]]; then
  select_transcriptome_quant_reference || exit $?
  if [[ -e "${quant_species_output_dir}" && -e "${quant_species_output_dir}.zip" ]]; then
    # Resume a conversion interrupted after ZIP publication and before retirement.
    python "${quant_archive_script}" pack --raw "${quant_species_output_dir}" \
      --source "${quant_species_output_dir}" --manifest "${quant_manifest}" || exit $?
  fi
  if [[ -s "${transcriptome_provenance_dir}/${sp_ub}.quant.json" ]]; then
    prepare_transcriptome_quantification || exit $?
    if [[ ${quant_needs_update} -eq 0 ]]; then
      echo "Reusing existing quantification; skipping getfastq."
      run_amalgkit_getfastq=0
      quantification_reused=1
    fi
  fi
fi

task="amalgkit getfastq"
amalgkit_fastq_files=()
if [[ -d "${dir_amalgkit_getfastq_sp}" ]]; then
  mapfile -t amalgkit_fastq_files < <(find "${dir_amalgkit_getfastq_sp}" -type f -name "*.amalgkit.fastq.gz" | sort)
fi
echo "Number of amalgkit getfastq fastq files: ${#amalgkit_fastq_files[@]}"
echo "is_fastq_requiring_downstream_analysis_done: $(is_fastq_requiring_downstream_analysis_done)"
getfastq_needs_update=0
getfastq_cache_reused=0
gg_artifact_contract_init getfastq_provenance_args "transcriptome_getfastq" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.getfastq.json"
getfastq_provenance_args+=(
  --input "metadata=${file_amalgkit_metadata}"
  --output "completion_manifest=${dir_amalgkit_getfastq_sp}/getfastq_completion.json"
  --parameter "rrna_filter=${amalgkit_rrna_filter}"
  --parameter "rrna_filter_jobs=${amalgkit_rrna_filter_jobs}"
  --parameter "rrna_filter_chunk_spots=${amalgkit_rrna_filter_chunk_spots}"
  --parameter "rrna_filter_memory_limit=${amalgkit_rrna_filter_memory_limit}"
  --parameter "contam_filter=${amalgkit_contam_filter}"
  --parameter "contam_filter_rank=${contamination_removal_rank_for_amalgkit}"
  --parameter "read_name=trinity"
  --parameter "remove_sra=yes"
  --parameter "remove_tmp=yes"
  --parameter "dump_print=yes"
  --parameter "aws=yes"
  --parameter "ncbi=yes"
  --parameter "ena=yes"
  --parameter "redo=no"
)
gg_artifact_add_input_if_present getfastq_provenance_args "contam_filter_db" "${dir_mmseqs2_db}/UniRef90_DB"
if [[ "${amalgkit_read_source_format}" != auto ]]; then
  getfastq_provenance_args+=(--parameter "read_source_format=${amalgkit_read_source_format}"
    --parameter "allow_read_format_fallback=${amalgkit_allow_read_format_fallback}")
fi
if [[ ${getfastq_cache_enabled} -eq 1 ]]; then
  if getfastq_cache_is_reusable; then
    echo "Reusing validated persistent amalgkit getfastq cache: ${dir_amalgkit_getfastq_sp}"
    getfastq_cache_reused=1
    getfastq_needs_update=0
  elif [[ ${run_amalgkit_getfastq} -ne 1 ]]; then
    echo "Persistent getfastq cache is invalid and run_amalgkit_getfastq=0; refusing to consume unverified FASTQs." >&2
    exit 1
  else
    if [[ -s "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" ]]; then
      echo "Persistent getfastq cache failed its metadata/parameter/content contract; rebuilding it." >&2
    else
      echo "Persistent getfastq cache has no validated completion contract; building it." >&2
    fi
    getfastq_needs_update=1
  fi
fi
if [[ ${getfastq_cache_reused} -eq 1 ]]; then
  gg_artifact_record "${getfastq_provenance_args[@]}"
elif [[ ${getfastq_cache_enabled} -eq 0 ]]; then
  gg_artifact_prepare_stage getfastq_needs_update run_amalgkit_getfastq "${getfastq_provenance_args[@]}" || exit $?
fi
if [[ ${run_amalgkit_getfastq} -eq 1 && ${getfastq_needs_update} -eq 0 ]] && \
  ! validate_amalgkit_getfastq_completion_manifest_index \
    "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
    "${file_amalgkit_metadata}"
then
  echo "Published getfastq completion index changed; routing the exact run through bounded recovery." >&2
  getfastq_needs_update=1
fi
if [[ ${run_amalgkit_getfastq} -eq 1 && ${getfastq_needs_update} -eq 1 ]]; then
  gg_step_start "${task}"
  prepare_amalgkit_merge_options || exit $?
  # A getfastq run for quantification must also have a compatible downstream
  # executable before staging completed reads or starting remote transfers.
  if [[ ${quantification_only:-0} == 1 && ${run_amalgkit_quant} -eq 1 ]]; then
    gg_amalgkit_require_quant_options || exit $?
  fi
  getfastq_runtime_options=()
  gg_amalgkit_getfastq_options getfastq_runtime_options
  require_amalgkit_supported_options getfastq "${getfastq_runtime_options[@]}" || exit $?
  ensure_dir "${dir_amalgkit_getfastq_sp}"

  if [[ "${getfastq_io_slots-0}" == 0 ]]; then
    clear_getfastq_safely_removed_markers
    if [[ -s "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" ]] && \
      ! validate_amalgkit_getfastq_completion_manifest_once \
        "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
        "${file_amalgkit_metadata}"
    then
      echo "Published getfastq completion contract changed before resume staging; preserving drifted bytes for bounded recovery." >&2
      if ! prepare_amalgkit_getfastq_contract_recovery \
        "${dir_amalgkit_getfastq_sp}/getfastq_completion.json"
      then
        echo "Failed to preserve the invalid getfastq completion contract. Exiting." >&2
        exit 1
      fi
    fi
  fi
  if ! stage_getfastq_outputs_for_resume; then
    echo "Failed to stage getfastq outputs into a safe resumable work directory. Exiting." >&2
    exit 1
  fi

  if [[ "${amalgkit_contam_filter}" == "yes" ]]; then
    if ! awk -F '\t' 'NR==1 {found=0; for (i=1; i<=NF; i++) if ($i=="taxid") found=1; exit(found ? 0 : 1)}' "${file_amalgkit_metadata}"; then
      echo "amalgkit_contam_filter=yes requires a taxid column in metadata: ${file_amalgkit_metadata}. Exiting."
      exit 1
    fi
  fi
  if ! run_amalgkit_getfastq_or_fallback; then
    exit 1
  fi
  gg_artifact_add_input_if_present getfastq_provenance_args "contam_filter_db" "${dir_mmseqs2_db}/UniRef90_DB"
  gg_artifact_record "${getfastq_provenance_args[@]}"
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi
# shellcheck shell=bash
# Sourced by gg_transcriptome_generation_core.sh.

task='De novo transcriptome assembly'
assembly_needs_update=0
rnaspades_graph_prefix="${dir_transcriptome_assembly_output}/rnaspades_graph/${sp_ub}"
gg_artifact_contract_init assembly_provenance_args "transcriptome_assembly" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.assembly.json"
assembly_provenance_args+=(
  --input "getfastq_completion=${dir_amalgkit_getfastq_sp}/getfastq_completion.json"
  --input "read_technology=${file_amalgkit_read_technology}"
  --output "isoforms=${file_isoform}"
  --parameter "assembly_method=${effective_assembly_method}"
  --parameter "protocol_rna_seq=${protocol_rna_seq}"
  --parameter "max_input_fastq_size=${max_assembly_input_fastq_size//,/}"
  --parameter "subsample_seed=11"
  --parameter "trinity_min_contig_length=200"
)
if [[ "${effective_assembly_method}" == rnaspades && "${protocol_rna_seq}" == mixed ]]; then
  assembly_provenance_args+=(--parameter "mixed_library_selection=all")
fi
if [[ "${effective_assembly_method}" == rnaspades ]]; then
  assembly_provenance_args+=(
    --optional-output "paths=${rnaspades_graph_prefix}.paths.gz"
    --optional-output "graph=${rnaspades_graph_prefix}.fastg.gz"
    --optional-output "graph_kmer=${rnaspades_graph_prefix}.kmer.txt"
  )
fi
if [[ "${orf_representative_mode:-}" != existing ]]; then
  gg_artifact_prepare_stage assembly_needs_update run_assembly "${assembly_provenance_args[@]}" || exit $?
fi
if [[ ${assembly_needs_update} -eq 1 && ${run_assembly} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ "${selected_transcriptome_mode}" == "sraid" ]] && \
    ! validate_amalgkit_getfastq_completion_manifest_once \
      "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
      "${file_amalgkit_metadata}"
  then
    echo "getfastq completion contract changed before transcriptome assembly. Exiting." >&2
    exit 1
  fi
  ensure_parent_dir "${file_isoform}"
  if [[ ! -d "${dir_amalgkit_getfastq_sp}" ]]; then
    echo "amalgkit getfastq output directory not found: ${dir_amalgkit_getfastq_sp}. Exiting."
    exit 1
  fi
  if [[ -z "$(find "${dir_amalgkit_getfastq_sp}" -type f -name "*.amalgkit.fastq.gz" -print -quit 2> /dev/null)" ]]; then
    echo "No amalgkit getfastq FASTQ files were found in: ${dir_amalgkit_getfastq_sp}. Exiting."
    exit 1
  fi

  assembly_cpus=$((${GG_TASK_CPUS} - ${assembly_cpu_offset}))
  if ! gg_is_nonnegative_integer "${assembly_ram_offset:-0}"; then
    echo "Invalid assembly_ram_offset=${assembly_ram_offset:-unset}; using 0."
    assembly_ram_offset=0
  fi
  assembly_ram_reserved_gb=${assembly_ram_offset}
  if [[ "${assembly_ram_reserved_gb}" -lt "${GG_MEM_TOOL_RESERVE_GB}" ]]; then
    assembly_ram_reserved_gb=${GG_MEM_TOOL_RESERVE_GB}
  fi
  assembly_mem_gb=$((${GG_MEM_TOTAL_GB} - ${assembly_ram_reserved_gb}))
  if [[ "${effective_assembly_method}" == 'rnaspades' ]]; then
    require_rnaspades_memory_budget "${assembly_mem_gb}" || exit 1
  fi
  if [[ ${assembly_cpus} -lt 1 ]]; then
    echo "Adjusted assembly_cpus from ${assembly_cpus} to 1 because it must be >=1."
    assembly_cpus=1
  fi
  if [[ ${assembly_mem_gb} -lt 1 ]]; then
    echo "Adjusted assembly_mem_gb from ${assembly_mem_gb}G to 1G because it must be >=1G."
    assembly_mem_gb=1
  fi
  bflyHeapSpaceMax=$(gg_memory_fraction_gb "${assembly_mem_gb}" 1 "${assembly_cpus}") # GB
  echo "Number of offset CPUs for transcriptome assembly is ${assembly_cpu_offset}."
  echo "Number of reserved GB for transcriptome assembly is ${assembly_ram_reserved_gb}."
  echo "${GG_TASK_CPUS} CPUs and ${GG_MEM_TOTAL_GB}G RAM are allocated to this job."
  echo "${assembly_cpus} CPUs and ${assembly_mem_gb}G RAM are used for transcriptome assembly."

  if [[ "${effective_assembly_method}" == 'rna-bloom2' ]]; then
    files_long=()
    load_classified_getfastq_files "${file_amalgkit_read_technology}"
    files_long=("${classified_long_fastq_files[@]}")
    if [[ ${#files_long[@]} -eq 0 ]]; then
      echo "No long-read FASTQ files were detected for RNA-Bloom2 assembly. Exiting."
      exit 1
    fi

    total_fastq_len=$(get_total_fastq_len_from_files "${files_long[@]}")
    max_assembly_input_fastq_size="${max_assembly_input_fastq_size//,/}"
    if [[ ${total_fastq_len} -gt ${max_assembly_input_fastq_size} ]]; then
      echo "Total long-read fastq length is ${total_fastq_len} bp, which is greater than ${max_assembly_input_fastq_size} bp."
      echo "Only ${max_assembly_input_fastq_size} bp will be used."
      assembly_input_fastq_dir="./tmp_assembly_input_fastq"
      if [[ -e "${assembly_input_fastq_dir}" ]]; then
        rm -rf -- "${assembly_input_fastq_dir}"
      fi
      mkdir -p "${assembly_input_fastq_dir}"
      proportion=$(awk -v max="${max_assembly_input_fastq_size}" -v total="${total_fastq_len}" 'BEGIN {printf "%.3f\n", max/total}')
      echo "Proportion of long-read fastq reads to be used: ${proportion} (${max_assembly_input_fastq_size}/${total_fastq_len})"
      for file in "${files_long[@]}"; do
        seqkit sample --proportion "${proportion}" --rand-seed 11 --out-file "${assembly_input_fastq_dir}/$(basename "${file}")" "${file}"
      done
      mapfile -t files_long < <(find "${assembly_input_fastq_dir}" -type f -name "*.amalgkit.fastq.gz" | sort)
      echo "Total fastq length of the subsampled long-read fastq files: $(get_total_fastq_len_from_files "${files_long[@]}") bp"
    else
      echo "Total long-read fastq length is ${total_fastq_len} bp, which is less than ${max_assembly_input_fastq_size} bp. All long-read fastq reads will be used."
    fi

    rnabloom_input_args=(-long)
    rnabloom_input_args+=("${files_long[@]}")
    rnabloom_extra_args=()
    if [[ ${detected_has_pacbio} -eq 1 ]]; then
      rnabloom_extra_args+=(-lrpb)
    fi
    if [[ ${detected_has_ont_direct_rna} -eq 1 ]]; then
      rnabloom_extra_args+=(-stranded)
    fi
    if [[ -d "${dir_tmp}/rnabloom_output" ]]; then
      rm -rf -- "${dir_tmp}/rnabloom_output"
    fi
    rnabloom \
      "${rnabloom_extra_args[@]}" \
      "${rnabloom_input_args[@]}" \
      -t "${assembly_cpus}" \
      -mem "${assembly_mem_gb}" \
      -outdir rnabloom_output
    if [[ -s "${dir_tmp}/rnabloom_output/rnabloom.transcripts.fa" ]]; then
      seqkit seq --threads "${GG_TASK_CPUS}" "${dir_tmp}/rnabloom_output/rnabloom.transcripts.fa" --out-file "tmp.isoform.fa.gz"
      mv_out "tmp.isoform.fa.gz" "${file_isoform}"
    else
      echo "RNA-Bloom2 did not produce rnabloom.transcripts.fa in: ${dir_tmp}/rnabloom_output. Exiting."
      exit 1
    fi
  else
    mapfile -t files_right < <(find "${dir_amalgkit_getfastq_sp}" -type f -name "*_2.amalgkit.fastq.gz" | sort)
    if [[ ${#files_right[@]} -eq 0 ]]; then
      echo "Paired-end samples were not detected. SE reads will be used for transcriptome assembly."
      lib_layout='single'
    else
      echo "Paired-end samples were detected."
      lib_layout='paired'
    fi

    selected_fastq_dir=${dir_amalgkit_getfastq_sp}
    # A mixed rnaSPAdes dataset also supports independent SE libraries.
    include_independent_single=0
    if [[ "${effective_assembly_method}" == rnaspades && "${protocol_rna_seq}" == mixed ]]; then
      include_independent_single=1
    fi
    if [[ ${lib_layout} == single || ${include_independent_single} -eq 1 ]]; then
      total_fastq_len=$(get_total_fastq_len "${selected_fastq_dir}" "*.amalgkit.fastq.gz")
    else
      total_fastq_len1=$(get_total_fastq_len "${selected_fastq_dir}" "*_1.amalgkit.fastq.gz")
      total_fastq_len2=$(get_total_fastq_len "${selected_fastq_dir}" "*_2.amalgkit.fastq.gz")
      mapfile -t selected_left < <(find "${selected_fastq_dir}" -type f -name "*_1.amalgkit.fastq.gz" | sort)
      mapfile -t selected_companions < <(find_paired_companion_fastqs "${selected_left[@]}")
      total_fastq_len_unpaired=$(get_total_fastq_len_from_files "${selected_companions[@]}")
      total_fastq_len=$((total_fastq_len1 + total_fastq_len2 + total_fastq_len_unpaired))
    fi
    max_assembly_input_fastq_size="${max_assembly_input_fastq_size//,/}"
    if [[ ${total_fastq_len} -gt ${max_assembly_input_fastq_size} ]]; then
      echo "Total ${lib_layout} fastq length is ${total_fastq_len} bp, which is greater than ${max_assembly_input_fastq_size} bp."
      echo "Only ${max_assembly_input_fastq_size} bp will be used."
      assembly_input_fastq_dir="./tmp_assembly_input_fastq"
      if [[ -e "${assembly_input_fastq_dir}" ]]; then
        rm -rf -- "${assembly_input_fastq_dir}"
      fi
      mkdir -p "${assembly_input_fastq_dir}"
      proportion=$(awk -v max="${max_assembly_input_fastq_size}" -v total="${total_fastq_len}" 'BEGIN {printf "%.3f\n", max/total}')
      echo "Proportion of fastq reads to be used: ${proportion} (${max_assembly_input_fastq_size}/${total_fastq_len})"
      files=()
      if [[ ${lib_layout} == 'single' || ${include_independent_single} -eq 1 ]]; then
        mapfile -t files < <(find "${selected_fastq_dir}" -type f -name "*.amalgkit.fastq.gz" | sort)
      elif [[ ${lib_layout} == 'paired' ]]; then
        mapfile -t files1 < <(find "${selected_fastq_dir}" -type f -name "*_1.amalgkit.fastq.gz" | sort)
        mapfile -t files2 < <(find "${selected_fastq_dir}" -type f -name "*_2.amalgkit.fastq.gz" | sort)
        files=("${files1[@]}" "${files2[@]}" "${selected_companions[@]}")
      fi
      for file in "${files[@]}"; do
        seqkit sample --proportion "${proportion}" --rand-seed 11 --out-file "${assembly_input_fastq_dir}/$(basename "${file}")" "${file}"
      done
      echo "Total fastq length of the subsampled fastq files: $(get_total_fastq_len "${assembly_input_fastq_dir}" "*.amalgkit.fastq.gz") bp"
    else
      echo "Total fastq length is ${total_fastq_len} bp, which is less than ${max_assembly_input_fastq_size} bp. All fastq reads will be used."
      assembly_input_fastq_dir=${selected_fastq_dir}
    fi

    files_single=()
    files_left=()
    files_right=()
    mapfile -t files_single < <(find "${assembly_input_fastq_dir}" -type f -name "*.amalgkit.fastq.gz" | sort)
    mapfile -t files_left < <(find "${assembly_input_fastq_dir}" -type f -name "*_1.amalgkit.fastq.gz" | sort)
    mapfile -t files_right < <(find "${assembly_input_fastq_dir}" -type f -name "*_2.amalgkit.fastq.gz" | sort)

    if [[ ${lib_layout} == 'single' && ${#files_single[@]} -eq 0 ]]; then
      echo "No single-end fastq files were found for transcriptome assembly. Exiting."
      exit 1
    fi
    if [[ ${lib_layout} == 'paired' ]]; then
      if [[ ${#files_left[@]} -eq 0 || ${#files_right[@]} -eq 0 ]]; then
        echo "Paired-end input files were not detected correctly in ${assembly_input_fastq_dir}."
        echo "Detected left/right counts: ${#files_left[@]}/${#files_right[@]}. Exiting."
        exit 1
      fi
      expected_pair_count=${#files_left[@]}
      expected_right_count=${#files_right[@]}
      if ! filter_valid_paired_fastq_files "${dir_tmp}/paired_fastq_validation.tsv"; then
        exit 1
      fi
      if [[ ${include_independent_single} -eq 1 ]]; then
        if [[ ${#files_left[@]} -ne ${expected_pair_count} || ${#files_right[@]} -ne ${expected_right_count} ]]; then
          echo "Mixed-library rnaSPAdes requires every selected mate pair to pass validation." >&2
          exit 1
        fi
        mapfile -t files_unpaired < <(find "${assembly_input_fastq_dir}" -type f -name '*.amalgkit.fastq.gz' \
          ! -name '*_1.amalgkit.fastq.gz' ! -name '*_2.amalgkit.fastq.gz' | sort)
      else
        mapfile -t files_unpaired < <(find_paired_companion_fastqs "${files_left[@]}")
      fi
      files_single=()
      for file in "${files_unpaired[@]}"; do
        if ! companion_count=$(fastq_num_seqs_from_file "${file}"); then
          exit 1
        fi
        if [[ ${companion_count} -gt 0 ]]; then
          files_single+=("${file}")
        elif [[ ${include_independent_single} -eq 1 && ! -f "${file%.amalgkit.fastq.gz}_1.amalgkit.fastq.gz" ]]; then
          echo "Selected single-end library has no reads after sampling: ${file}" >&2
          exit 1
        else
          echo "Unpaired companion has no reads after sampling: ${file}"
        fi
      done
    fi

    if [[ "${effective_assembly_method}" == 'trinity' ]]; then
      if [[ ${lib_layout} == 'single' ]]; then
        in_single="$(
          IFS=","
          echo "${files_single[*]}"
        )"
      elif [[ ${lib_layout} == 'paired' ]]; then
        in_left="$(
          IFS=","
          # Trinity's non-stranded mixed-input contract puts unpaired reads
          # alongside the left reads; it does not accept --single with --left.
          trinity_left=("${files_left[@]}" "${files_single[@]}")
          echo "${trinity_left[*]}"
        )"
        in_right="$(
          IFS=","
          echo "${files_right[*]}"
        )"
      fi
      if [[ ${lib_layout} == 'single' ]]; then
        Trinity \
          --seqType fq \
          --CPU "${assembly_cpus}" \
          --max_memory "${assembly_mem_gb}G" \
          --min_contig_length 200 \
          --output trinity \
          --full_cleanup \
          --NO_SEQTK \
          --bflyHeapSpaceMax "${bflyHeapSpaceMax}G" \
          --bflyGCThreads 1 \
          --bflyCalculateCPU \
          --single "${in_single}"
      else
        Trinity \
          --seqType fq \
          --CPU "${assembly_cpus}" \
          --max_memory "${assembly_mem_gb}G" \
          --min_contig_length 200 \
          --output trinity \
          --full_cleanup \
          --NO_SEQTK \
          --bflyHeapSpaceMax "${bflyHeapSpaceMax}G" \
          --bflyGCThreads 1 \
          --bflyCalculateCPU \
          --left "${in_left}" \
          --right "${in_right}"
      fi
      # For --NO_SEQTK, see https://github.com/trinityrnaseq/trinityrnaseq/issues/787
      if [[ -s "${dir_tmp}/trinity.Trinity.fasta" ]]; then
        seqkit seq --threads "${GG_TASK_CPUS}" "${dir_tmp}/trinity.Trinity.fasta" --out-file "tmp.isoform.fa.gz"
        mv_out "tmp.isoform.fa.gz" "${file_isoform}"
      fi
    elif [[ "${effective_assembly_method}" == 'rnaspades' ]]; then
      rnaspades_transcript_fasta=""
      rnaspades_input_args=()
      if [[ ${protocol_rna_seq} == "same" ]]; then
        if [[ ${lib_layout} == 'single' ]]; then
          for i in "${!files_single[@]}"; do
            rnaspades_input_args+=(--s1 "${files_single[i]}")
          done
        elif [[ ${lib_layout} == 'paired' ]]; then
          for i in "${!files_left[@]}"; do
            rnaspades_input_args+=(--pe1-1 "${files_left[i]}" --pe1-2 "${files_right[i]}")
          done
          for file in "${files_single[@]}"; do
            rnaspades_input_args+=(--pe1-s "${file}")
          done
        fi
      elif [[ ${protocol_rna_seq} == "mixed" ]]; then
        rnaspades_dataset="${dir_tmp}/rnaspades-dataset.yaml"
        python "${gg_support_dir}/rnaspades_dataset.py" "${rnaspades_dataset}" \
          "${#files_left[@]}" "${#files_right[@]}" "${files_left[@]}" "${files_right[@]}" "${files_single[@]}" || exit 1
        rnaspades_input_args=(--dataset "${rnaspades_dataset}")
      else
        echo "Invalid value for 'protocol_rna_seq'. Please specify either 'same' or 'mixed'."
        echo "Exiting."
        exit 1
      fi
      if [[ -d "${dir_tmp}/rnaspades_output" ]]; then
        rm -rf -- "${dir_tmp}/rnaspades_output"
      fi
      OMP_NUM_THREADS="${assembly_cpus}" \
      OMP_THREAD_LIMIT="${assembly_cpus}" \
      rnaspades.py \
        --threads "${assembly_cpus}" \
        --memory "${assembly_mem_gb}" \
        -o rnaspades_output \
        "${rnaspades_input_args[@]}"
      if rnaspades_transcript_fasta=$(resolve_rnaspades_transcript_fasta "${dir_tmp}/rnaspades_output"); then
        echo "Using rnaSPAdes transcript fasta: ${rnaspades_transcript_fasta}"
        seqkit seq --threads "${GG_TASK_CPUS}" "${rnaspades_transcript_fasta}" --out-file "tmp.isoform.fa.gz"
        if [[ ! -s "tmp.isoform.fa.gz" ]]; then
          echo "Failed to generate tmp.isoform.fa.gz from rnaSPAdes output: ${rnaspades_transcript_fasta}. Exiting."
          exit 1
        fi
        if [[ "${rnaspades_transcript_fasta##*/}" == transcripts.fasta ]]; then
          rnaspades_final_k=0
          for kdir in "${dir_tmp}/rnaspades_output"/K*; do
            if [[ -d "${kdir}" && "${kdir##*/}" =~ ^K([1-9][0-9]*)$ && ${BASH_REMATCH[1]} -gt ${rnaspades_final_k} ]]; then
              rnaspades_final_k=${BASH_REMATCH[1]}
            fi
          done
          if [[ ${rnaspades_final_k} -eq 0 || ! -s rnaspades_output/transcripts.paths || ! -s rnaspades_output/assembly_graph.fastg ]]; then
            echo "Missing rnaSPAdes graph, transcript paths, or final k-mer directory." >&2
            exit 1
          fi
          gzip -c rnaspades_output/transcripts.paths > tmp.rnaspades.paths.gz
          gzip -c rnaspades_output/assembly_graph.fastg > tmp.rnaspades.fastg.gz
          printf '%s\n' "${rnaspades_final_k}" > tmp.rnaspades.kmer.txt
          mv_out_bundle "tmp.isoform.fa.gz" "${file_isoform}" \
            tmp.rnaspades.paths.gz "${rnaspades_graph_prefix}.paths.gz" \
            tmp.rnaspades.fastg.gz "${rnaspades_graph_prefix}.fastg.gz" \
            tmp.rnaspades.kmer.txt "${rnaspades_graph_prefix}.kmer.txt" || exit $?
        else
          printf 'none\n' > tmp.rnaspades.kmer.txt
          mv_out_bundle "tmp.isoform.fa.gz" "${file_isoform}" \
            tmp.rnaspades.kmer.txt "${rnaspades_graph_prefix}.kmer.txt" || exit $?
        fi
      else
        echo "rnaSPAdes did not produce a supported transcript fasta under: ${dir_tmp}/rnaspades_output."
        echo "Checked: transcripts.fasta, soft_filtered_transcripts.fasta, hard_filtered_transcripts.fasta"
        exit 1
      fi
    fi
  fi

  if [[ ! -s "${file_isoform}" ]]; then
    echo "Transcriptome assembly did not generate: ${file_isoform}. Exiting."
    exit 1
  fi

  gg_artifact_record "${assembly_provenance_args[@]}"

  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

task='Corset clustering of long-read transcripts'
corset_needs_update=0
gg_artifact_contract_init corset_provenance_args "transcriptome_corset" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.corset.json"
corset_provenance_args+=(
  --input "isoforms=${file_isoform}"
  --input "read_technology=${file_amalgkit_read_technology}"
  --input "getfastq_completion=${dir_amalgkit_getfastq_sp}/getfastq_completion.json"
  --output "clusters=${file_corset_clusters}"
  --optional-output "counts=${file_corset_counts}"
  --parameter "minimap2_preset=$([[ ${detected_has_pacbio} -eq 1 ]] && echo map-pb || echo map-ont)"
  --parameter "minimap2_secondary=yes"
  --parameter "minimap2_N=50"
  --parameter "corset_D=99999999999"
)
if [[ "${effective_assembly_method}" == 'rna-bloom2' && "${orf_representative_mode:-}" != existing ]]; then
  gg_artifact_prepare_stage corset_needs_update run_longestcds "${corset_provenance_args[@]}" || exit $?
fi
if [[ "${effective_assembly_method}" == 'rna-bloom2' && -s "${file_isoform}" && ${corset_needs_update} -eq 1 && ${run_longestcds} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ "${selected_transcriptome_mode}" == "sraid" ]] && \
    ! validate_amalgkit_getfastq_completion_manifest_once \
      "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
      "${file_amalgkit_metadata}"
  then
    echo "getfastq completion contract changed before Corset read reuse. Exiting." >&2
    exit 1
  fi
  rm -f -- "${file_corset_clusters}" "${file_corset_counts}"
  ensure_parent_dir "${file_corset_clusters}"
  ensure_parent_dir "${file_corset_counts}"
  load_classified_getfastq_files "${file_amalgkit_read_technology}"
  if [[ ${#classified_long_fastq_files[@]} -eq 0 ]]; then
    echo "No long-read FASTQ files were detected for Corset clustering. Exiting."
    exit 1
  fi

  recreate_dir "./corset_work"
  cd "./corset_work" || exit 1
  # minimap2 can accept truncated gzip streams without reporting an error.
  if [[ "${file_isoform}" == *.gz ]]; then
    gzip -t -- "${file_isoform}" || exit 1
  fi

  corset_bams=()
  corset_names=()
  corset_groups=()
  corset_minimap2_preset="map-ont"
  if [[ ${detected_has_pacbio} -eq 1 ]]; then
    corset_minimap2_preset="map-pb"
  fi
  for long_fastq in "${classified_long_fastq_files[@]}"; do
    sample_name="$(basename "${long_fastq}")"
    sample_name="${sample_name%.amalgkit.fastq.gz}"
    bam_file="${sample_name}.bam"
    minimap2 \
      -a \
      -x "${corset_minimap2_preset}" \
      -N 50 \
      --secondary=yes \
      -t "${GG_TASK_CPUS}" \
      "${file_isoform}" \
      "${long_fastq}" \
      | samtools view -S -@ "${GG_TASK_CPUS}" -b -o "${bam_file}" -
    corset_bams+=( "${bam_file}" )
    corset_names+=( "${sample_name}" )
    corset_groups+=( "1" )
  done

  if [[ ${#corset_bams[@]} -eq 0 ]]; then
    echo "No BAM files were generated for Corset clustering. Exiting."
    exit 1
  fi

  corset \
    -D 99999999999 \
    -g "$(csv_join_from_array "${corset_groups[@]}")" \
    -n "$(csv_join_from_array "${corset_names[@]}")" \
    "${corset_bams[@]}"

  if [[ -s "clusters.txt" ]]; then
    mv_out "clusters.txt" "${file_corset_clusters}"
  else
    echo "Corset did not produce clusters.txt. Exiting."
    exit 1
  fi
  if [[ -s "counts.txt" ]]; then
    mv_out "counts.txt" "${file_corset_counts}"
  fi
  gg_artifact_record "${corset_provenance_args[@]}"
  cd "${dir_tmp}" || exit 1
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi
# shellcheck shell=bash
# Sourced by gg_transcriptome_generation_core.sh.

task='Longest CDS extraction'
disable_if_no_input_file "run_longestcds" "${file_isoform}"
longestcds_selection="longest"
orf_representative_mode="${orf_representative_mode:-homology-orfs}"
orf_catalog_rescue="${orf_catalog_rescue:-auto}"
orf_homology_split="${orf_homology_split:-off}"
rnaspades_group_audit="${rnaspades_group_audit:-no}"
rnaspades_locus_table="${rnaspades_locus_table:-}"
rnaspades_junction_table="${rnaspades_junction_table:-}"
case "${orf_representative_mode}" in
  length|homology|homology-orfs|existing) ;;
  *)
    echo "Invalid orf_representative_mode=${orf_representative_mode}; expected length, homology, homology-orfs, or existing." >&2
    exit 2
    ;;
esac
case "${orf_homology_split}" in
  off) ;;
  report|apply)
    if [[ "${orf_representative_mode}" != homology-orfs ||
        "${effective_assembly_method}" != rnaspades || "${orf_aggregation_level}" != i ]]; then
      echo "orf_homology_split requires homology-orfs and rnaSPAdes aggregation level i." >&2
      exit 2
    fi
    ;;
  *)
    echo "Invalid orf_homology_split=${orf_homology_split}; expected off, report, or apply." >&2
    exit 2
    ;;
esac
orf_catalog_rescue_enabled=no
case "${orf_catalog_rescue}" in
  off) ;;
  auto|on)
    if [[ "${orf_representative_mode}" == homology-orfs &&
          ( "${effective_assembly_method}" == rnaspades || "${effective_assembly_method}" == trinity ) &&
          "${orf_aggregation_level}" == i && "${orf_homology_split}" == off ]]; then
      if [[ "${orf_catalog_rescue}" == on || -z "${rnaspades_locus_table}" ]]; then
        orf_catalog_rescue_enabled=yes
      fi
    elif [[ "${orf_catalog_rescue}" == on ]]; then
      echo "orf_catalog_rescue=on requires homology-orfs, Trinity or rnaSPAdes aggregation level i, and orf_homology_split=off." >&2
      exit 2
    fi
    ;;
  *)
    echo "Invalid orf_catalog_rescue=${orf_catalog_rescue}; expected auto, on, or off." >&2
    exit 2
    ;;
esac
longestcds_needs_update=0
gg_artifact_contract_init longestcds_provenance_args "transcriptome_longest_cds" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.longest_cds.json"
longestcds_provenance_args+=(
  --input "isoforms=${file_isoform}"
  --output "longest_cds=${file_longestcds}"
  --output "longest_transcript=${file_longestcds_transcript}"
  --parameter "assembly_method=${effective_assembly_method}"
  --parameter "orf_aggregation_level=${orf_aggregation_level}"
  --parameter "orf_selection=${longestcds_selection}"
  --parameter "genetic_code=${genetic_code}"
)
if [[ "${effective_assembly_method}" == 'rna-bloom2' ]]; then
  longestcds_provenance_args+=(--input "corset_clusters=${file_corset_clusters}")
fi
rnaspades_group_args=()
rnaspades_unconditional_loci=""
if [[ "${orf_homology_split}" == off && "${orf_catalog_rescue_enabled}" == no ]]; then
  rnaspades_unconditional_loci="${rnaspades_locus_table}"
fi
if [[ "${rnaspades_group_audit}" != no || -n "${rnaspades_unconditional_loci}${rnaspades_junction_table}" ]]; then
  if [[ "${rnaspades_group_audit}" != no && "${rnaspades_group_audit}" != yes ]] ||
    [[ "${effective_assembly_method}" != rnaspades || "${orf_aggregation_level}" != i ]]; then
    echo "rnaSPAdes group auditing requires assembly_method=rnaspades, orf_aggregation_level=i, and rnaspades_group_audit=yes or no." >&2
    exit 2
  fi
  rnaspades_group_prefix="${dir_transcriptome_assembly_output}/rnaspades_group_audit/${sp_ub}"
  longestcds_provenance_args+=(
    --parameter "rnaspades_grouping_policy=1"
    --output "rnaspades_groups=${rnaspades_group_prefix}.groups.tsv"
    --output "rnaspades_group_audit=${rnaspades_group_prefix}.audit.tsv"
  )
  rnaspades_final_k=""
  if [[ -s "${rnaspades_graph_prefix}.kmer.txt" ]]; then
    rnaspades_final_k=$(cat "${rnaspades_graph_prefix}.kmer.txt")
  fi
  if [[ "${rnaspades_final_k}" =~ ^[1-9][0-9]*$ && -s "${rnaspades_graph_prefix}.paths.gz" && -s "${rnaspades_graph_prefix}.fastg.gz" ]]; then
    rnaspades_group_args+=(
      --paths "${rnaspades_graph_prefix}.paths.gz"
      --fastg "${rnaspades_graph_prefix}.fastg.gz"
      --kmer_size "${rnaspades_final_k}"
    )
    longestcds_provenance_args+=(
      --input "paths=${rnaspades_graph_prefix}.paths.gz"
      --input "graph=${rnaspades_graph_prefix}.fastg.gz"
      --input "graph_kmer=${rnaspades_graph_prefix}.kmer.txt"
    )
  elif [[ "${rnaspades_group_audit}" == yes || -n "${rnaspades_junction_table}" ]]; then
    echo "The rnaSPAdes graph audit requires the archived FASTG, transcript paths, and final k-mer size." >&2
    exit 1
  fi
  if [[ -n "${rnaspades_unconditional_loci}" ]]; then
    rnaspades_group_args+=(--locus_table "${rnaspades_unconditional_loci}")
    longestcds_provenance_args+=(--input "rnaspades_loci=${rnaspades_unconditional_loci}")
  fi
  if [[ -n "${rnaspades_junction_table}" ]]; then
    rnaspades_group_args+=(--junction_table "${rnaspades_junction_table}")
    longestcds_provenance_args+=(--input "rnaspades_junctions=${rnaspades_junction_table}")
  fi
fi
if [[ "${orf_representative_mode}" != existing && "${orf_representative_mode}" != length && ( ${run_longestcds} -eq 1 || -e "${file_longestcds}" ) ]]; then
  orf_swissprot_db=$(ensure_uniprot_sprot_db "${gg_workspace_dir}") || exit $?
  orf_cdskit_version=$(cdskit --version) || exit $?
  orf_diamond_version=$(diamond version) || exit $?
  orf_selection_report="${dir_transcriptome_assembly_output}/orf_representative_selection/${sp_ub}_orf_selection.tsv"
  longestcds_provenance_args+=(
    --input "swissprot_db=${orf_swissprot_db}.dmnd"
    --output "orf_selection_report=${orf_selection_report}"
    --parameter "orf_representative_mode=${orf_representative_mode}"
    --parameter "orf_homology_policy=3"
    --parameter "orf_cdskit_version=${orf_cdskit_version}"
    --parameter "orf_diamond_version=${orf_diamond_version}"
  )
  if [[ "${orf_homology_split}" != off || "${orf_catalog_rescue_enabled}" == yes ]]; then
    longestcds_provenance_args+=(--input "swissprot_targets=${orf_swissprot_db}.pep")
    if [[ -n "${rnaspades_locus_table}" ]]; then
      longestcds_provenance_args+=(--input "rnaspades_loci=${rnaspades_locus_table}")
    fi
  fi
  if [[ "${orf_homology_split}" != off ]]; then
    orf_split_prefix="${dir_transcriptome_assembly_output}/orf_homology_split/${sp_ub}"
    longestcds_provenance_args+=(
      --output "orf_homology_split_groups=${orf_split_prefix}.groups.tsv"
      --output "orf_homology_split_audit=${orf_split_prefix}.audit.tsv"
      --parameter "orf_homology_split=${orf_homology_split}"
      --parameter "orf_homology_split_policy=1"
    )
    if [[ "${orf_homology_split}" == report ]]; then
      longestcds_provenance_args+=(
        --output "orf_homology_split_preview=${orf_split_prefix}.preview.tsv"
        --parameter "orf_homology_split_preview_policy=1"
      )
    fi
  fi
  if [[ "${orf_catalog_rescue_enabled}" == yes ]]; then
    orf_catalog_rescue_report="${dir_transcriptome_assembly_output}/orf_catalog_rescue/${sp_ub}.tsv"
    longestcds_provenance_args+=(
      --output "orf_catalog_rescue_report=${orf_catalog_rescue_report}"
      --parameter "orf_catalog_rescue_policy=1"
    )
  fi
fi
if [[ "${orf_representative_mode}" != existing ]]; then
  gg_artifact_prepare_stage longestcds_needs_update run_longestcds "${longestcds_provenance_args[@]}" || exit $?
fi
if [[ ${longestcds_needs_update} -eq 1 && ${run_longestcds} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_parent_dir "${file_longestcds}"
  ensure_parent_dir "${file_longestcds_transcript}"

  echo "scientific_name: ${sp_ub}"
  if [[ "${effective_assembly_method}" == 'rna-bloom2' ]]; then
    aggregate_expression="\-i[0-9].*"
    if [[ ! -s "${file_corset_clusters}" ]]; then
      echo "Corset cluster assignments were not found for long-read longest CDS extraction: ${file_corset_clusters}. Exiting."
      exit 1
    fi
    python "${gg_support_dir}/rename_rnabloom_transcripts.py" \
      --input-fasta "${file_isoform}" \
      --clusters "${file_corset_clusters}" \
      --species-prefix "${sp_ub}" \
      --output-fasta "${sp_ub}.tmp.renamed.fa"
  else
    if [[ ${orf_aggregation_level} = "p" ]]; then
      aggregate_expression="\.${orf_aggregation_level}[0-9].*"
    else
      aggregate_expression="\-${orf_aggregation_level}[0-9].*"
    fi
  fi
  if [[ ${orf_aggregation_level} == "c" && "${effective_assembly_method}" == "rnaspades" ]]; then
    echo "The aggregation level 'c' is not supported for rnaSPAdes assemblies. Please set 'orf_aggregation_level' to either 'i' or 'g'."
    echo "Exiting"
    exit 1
  fi

  if [[ "${effective_assembly_method}" == 'trinity' ]]; then
    seqkit sort --by-length --reverse --threads "${GG_TASK_CPUS}" "${file_isoform}" |
      sed -e "s/_/-/g" -e "s/^>[[:space:]]*/>${sp_ub}_/" -e "s/TRINITY-//" -e "s/[[:space:]].*//" \
        > "${sp_ub}.tmp.renamed.fa"
  elif [[ "${effective_assembly_method}" == 'rnaspades' ]]; then
    seqkit sort --by-length --reverse --threads "${GG_TASK_CPUS}" "${file_isoform}" |
      sed -e "s/^>.*_g\([0-9]\+\)_i\([0-9]\+\)$/>${sp_ub}_g\1-i\2/" \
        > "${sp_ub}.tmp.renamed.fa"
  elif [[ "${effective_assembly_method}" != 'rna-bloom2' ]]; then
    echo "Invalid value for 'assembly_method'. Please specify one of auto, Trinity, rnaSPAdes, or RNA-Bloom2."
    echo "Exiting."
    exit 1
  fi

  longestcds_tmp="${sp_ub}.tmp.longestcds.raw.fa"
  aggregate_args=(-x "${aggregate_expression}")
  homology_group_args=(--expression "${aggregate_expression}")
  rnaspades_split=no
  if (( ${#rnaspades_group_args[@]} )); then
    cdskit regroup --seq_file "${file_isoform}" "${rnaspades_group_args[@]}" \
      --out_file "${sp_ub}.tmp.groups.tsv" --report "${sp_ub}.tmp.group_audit.tsv" || exit $?
    if [[ -n "${rnaspades_unconditional_loci}" ]]; then
      rnaspades_split=$(python "${gg_support_dir}/rnaspades_group_ids.py" normalize \
        "${sp_ub}.tmp.groups.tsv" "${sp_ub}.tmp.group_audit.tsv" \
        "${sp_ub}" "${sp_ub}.tmp.normalized_groups.tsv") || exit $?
    fi
  fi
  if [[ "${rnaspades_split}" == yes ]]; then
    aggregate_args=(--group_table "${sp_ub}.tmp.normalized_groups.tsv")
    homology_group_args=(--group-table "${sp_ub}.tmp.normalized_groups.tsv")
  fi
  alternate_orf_args=()
  if [[ "${orf_representative_mode}" == homology-orfs ]]; then
    alternate_orf_args=(--alternate_orfs "${sp_ub}.tmp.alternate_orfs.fa")
  fi
  if ! cdskit longestorf \
    --seq_file "${sp_ub}.tmp.renamed.fa" \
    --out_file "${longestcds_tmp}" \
    --codon_table "${genetic_code}" \
    --selection "${longestcds_selection}" \
    "${alternate_orf_args[@]}" \
    --annotate_seq_name no \
    --threads "${GG_TASK_CPUS}"; then
    echo "Error: cdskit longestorf failed."
    echo "Please install a cdskit version that supports the 'longestorf' subcommand."
    exit 1
  fi
  if [[ ! -s "${longestcds_tmp}" ]]; then
    echo "Error: No CDS output generated by cdskit longestorf."
    exit 1
  fi

  if [[ "${rnaspades_split}" == yes ]]; then
    seqkit rmdup --by-seq "${longestcds_tmp}" |
      python "${gg_support_dir}/rnaspades_group_ids.py" restore-split-candidates \
        "${sp_ub}.tmp.normalized_groups.tsv" "${longestcds_tmp}"
  else
    seqkit rmdup --by-seq "${longestcds_tmp}"
  fi |
    cdskit pad --codon_table "${genetic_code}" |
    seqkit sort --by-name --threads "${GG_TASK_CPUS}" |
    if [[ "${orf_representative_mode}" == length ]]; then
      cdskit aggregate "${aggregate_args[@]}" > "${sp_ub}.tmp.aggregated.fa"
    else
      cat > "${sp_ub}.tmp.baseline_orfs.fa"
    fi
  if [[ "${orf_representative_mode}" != length ]]; then
    homology_args=()
    if [[ "${orf_representative_mode}" == homology-orfs ]]; then
      homology_args=(--alternates "${sp_ub}.tmp.alternate_orfs.fa")
    fi
    if [[ "${orf_homology_split}" != off || "${orf_catalog_rescue_enabled}" == yes ]]; then
      homology_args+=(
        --split-mode "${orf_homology_split}" --split-transcripts "${file_isoform}"
        --split-assembler "${effective_assembly_method}"
        --split-species "${sp_ub}" --split-extra-baseline "${longestcds_tmp}"
        --split-targets "${orf_swissprot_db}.pep"
      )
      if [[ -n "${rnaspades_locus_table}" ]]; then
        homology_args+=(--split-loci "${rnaspades_locus_table}")
      fi
    fi
    if [[ "${orf_homology_split}" != off ]]; then
      homology_args+=(
        --split-report "${sp_ub}.tmp.homology_split_audit.tsv"
        --split-groups "${sp_ub}.tmp.normalized_groups.tsv"
      )
      if [[ "${orf_homology_split}" == report ]]; then
        homology_args+=(--split-preview "${sp_ub}.tmp.homology_split_preview.tsv")
      fi
    fi
    if [[ "${orf_catalog_rescue_enabled}" == yes ]]; then
      homology_args+=(
        --rescue-report "${sp_ub}.tmp.catalog_rescue.tsv"
        --rescue-groups "${sp_ub}.tmp.normalized_groups.tsv"
      )
    fi
    python "${gg_support_dir}/transcriptome_homology.py" \
      --baseline "${sp_ub}.tmp.baseline_orfs.fa" "${homology_args[@]}" \
      --orf-transcripts "${sp_ub}.tmp.renamed.fa" \
      --database "${orf_swissprot_db}.dmnd" "${homology_group_args[@]}" \
      --genetic-code "${genetic_code}" --cpus "${GG_TASK_CPUS}" \
      --output "${sp_ub}.tmp.ranked_orfs.fa" --report "${sp_ub}.tmp.orf_selection.tsv" || exit $?
    # Preserve the source transcript ID in the published CDS and cDNA pair.
    sed -E '/^>/ {s/[[:space:]].*//; s/\.cdskit-orf-[0-9]+$//;}' \
      "${sp_ub}.tmp.ranked_orfs.fa" > "${sp_ub}.tmp.aggregated.fa"
  fi

  awk '/^>/ {sub(/^>/, "", $0); sub(/[[:space:]].*$/, "", $0); sub(/\.p[0-9].*$/, "", $0); print}' \
    "${sp_ub}.tmp.aggregated.fa" > "${sp_ub}.tmp.aggregated.transcript_id.txt"

  if [[ -s "${sp_ub}.tmp.aggregated.fa" && -s "${sp_ub}.tmp.aggregated.transcript_id.txt" ]]; then
    echo "Output file detected for the task: ${task}"
    seqkit grep \
      --threads "${GG_TASK_CPUS}" \
      --pattern-file "${sp_ub}.tmp.aggregated.transcript_id.txt" \
      "${sp_ub}.tmp.renamed.fa" \
      --out-file "${sp_ub}.tmp.longestcds.transcript.fa.gz"
    if [[ "${rnaspades_split}" == yes || "${orf_homology_split}" != off || "${orf_catalog_rescue_enabled}" == yes ]]; then
      python "${gg_support_dir}/rnaspades_group_ids.py" rename-selected \
        "${sp_ub}.tmp.normalized_groups.tsv" "${sp_ub}.tmp.aggregated.fa"
    else
      sed -e "s/[[:space:]].*//" -e "s/${aggregate_expression}//" "${sp_ub}.tmp.aggregated.fa"
    fi |
      seqkit seq --threads "${GG_TASK_CPUS}" --out-file "${sp_ub}.tmp.longestcds.fa.gz"
    if (( ${#rnaspades_group_args[@]} )) || [[ "${orf_homology_split}" != off || "${orf_catalog_rescue_enabled}" == yes ]]; then
      longestcds_bundle=(
        "${sp_ub}.tmp.longestcds.transcript.fa.gz" "${file_longestcds_transcript}"
        "${sp_ub}.tmp.longestcds.fa.gz" "${file_longestcds}"
      )
      if (( ${#rnaspades_group_args[@]} )); then
        longestcds_bundle+=(
          "${sp_ub}.tmp.groups.tsv" "${rnaspades_group_prefix}.groups.tsv"
          "${sp_ub}.tmp.group_audit.tsv" "${rnaspades_group_prefix}.audit.tsv"
        )
      fi
      if [[ "${orf_homology_split}" != off ]]; then
        longestcds_bundle+=(
          "${sp_ub}.tmp.normalized_groups.tsv" "${orf_split_prefix}.groups.tsv"
          "${sp_ub}.tmp.homology_split_audit.tsv" "${orf_split_prefix}.audit.tsv"
        )
      fi
      if [[ "${orf_homology_split}" == report ]]; then
        longestcds_bundle+=(
          "${sp_ub}.tmp.homology_split_preview.tsv" "${orf_split_prefix}.preview.tsv"
        )
      fi
      if [[ "${orf_catalog_rescue_enabled}" == yes ]]; then
        longestcds_bundle+=("${sp_ub}.tmp.catalog_rescue.tsv" "${orf_catalog_rescue_report}")
      fi
      if [[ "${orf_representative_mode}" != length ]]; then
        longestcds_bundle+=("${sp_ub}.tmp.orf_selection.tsv" "${orf_selection_report}")
      fi
      mv_out_bundle "${longestcds_bundle[@]}" || exit $?
    else
      mv_out "${sp_ub}.tmp.longestcds.transcript.fa.gz" "${file_longestcds_transcript}"
      mv_out "${sp_ub}.tmp.longestcds.fa.gz" "${file_longestcds}"
      if [[ "${orf_representative_mode}" != length ]]; then
        mv_out "${sp_ub}.tmp.orf_selection.tsv" "${orf_selection_report}"
      fi
    fi
  else
    echo "Output file not detected for the task: ${task}"
  fi
  gg_artifact_record "${longestcds_provenance_args[@]}"
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

task="seqkit fx2tab for the longest CDS sequences"
invalidate_cached_query_table_if_prefix_mismatch "${file_longestcds_fx2tab}" "${sp_ub}_" "${task}" 1 || exit $?
disable_if_no_input_file "run_longestcds_fx2tab" "${file_longestcds}"
longestcds_fx2tab_needs_update=0
gg_artifact_contract_init longestcds_fx2tab_provenance_args "transcriptome_longest_cds_fx2tab" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.longest_cds_fx2tab.json"
longestcds_fx2tab_provenance_args+=(
  --input "longest_cds=${file_longestcds}"
  --output "fx2tab=${file_longestcds_fx2tab}"
  --parameter "fields=length,name,gc,gc-skew,header-line,only-id"
)
gg_artifact_prepare_stage longestcds_fx2tab_needs_update run_longestcds_fx2tab "${longestcds_fx2tab_provenance_args[@]}" || exit $?
if [[ ${longestcds_fx2tab_needs_update} -eq 1 && ${run_longestcds_fx2tab} -eq 1 ]]; then
  gg_step_start "${task}"

  seqkit fx2tab \
    --threads "${GG_TASK_CPUS}" \
    --length \
    --name \
    --gc \
    --gc-skew \
    --header-line \
    --only-id \
    "${file_longestcds}" \
    > "tmp.cds_length.tsv"

  if [[ -s "tmp.cds_length.tsv" ]]; then
    echo "Output file detected for the task: ${task}"
    mv_out "tmp.cds_length.tsv" "${file_longestcds_fx2tab}"
  fi
  gg_artifact_record "${longestcds_fx2tab_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="MMseqs2 Taxonomy of the CDS sequences"
invalidate_cached_query_table_if_prefix_mismatch "${file_longestcds_mmseqs2taxonomy}" "${sp_ub}_" "${task}" 0 || exit $?
disable_if_no_input_file "run_longestcds_mmseqs2taxonomy" "${file_longestcds}"
longestcds_taxonomy_needs_update=0
gg_artifact_contract_init longestcds_taxonomy_provenance_args "transcriptome_longest_cds_taxonomy" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.longest_cds_taxonomy.json"
longestcds_taxonomy_provenance_args+=(
  --input "longest_cds=${file_longestcds}"
  --output "taxonomy=${file_longestcds_mmseqs2taxonomy}"
  --parameter "split_mode=2"
  --parameter "majority=0.5"
  --parameter "lca_mode=3"
  --parameter "vote_mode=1"
  --parameter "tax_lineage=2"
  --parameter "orf_filter=0"
)
gg_artifact_add_input_if_present longestcds_taxonomy_provenance_args "uniref90_db" "${dir_mmseqs2_db}/UniRef90_DB"
gg_artifact_prepare_stage longestcds_taxonomy_needs_update run_longestcds_mmseqs2taxonomy "${longestcds_taxonomy_provenance_args[@]}" || exit $?
if [[ ${longestcds_taxonomy_needs_update} -eq 1 && ${run_longestcds_mmseqs2taxonomy} -eq 1 ]]; then
  gg_step_start "${task}"

  if ! ensure_mmseqs_uniref90_db "${dir_mmseqs2_db}" "${GG_TASK_CPUS}"; then
    echo "Failed to prepare MMseqs2 UniRef90 DB. Exiting."
    exit 1
  fi

  if [[ ! -s "queryDB" ]]; then
    mmseqs createdb "${file_longestcds}" queryDB
  fi

  if [[ ! -e "tmp_mmseqs2" ]]; then
    mkdir -p "tmp_mmseqs2"
  fi

  mmseqs taxonomy "queryDB" "${dir_mmseqs2_db}/UniRef90_DB" "output_prefix" "tmp" \
    --split-mode 2 \
    --split-memory-limit "$(gg_memory_fraction_gb "${GG_MEM_TOOL_GB}" 3 4)G" \
    --majority 0.5 \
    --lca-mode 3 \
    --vote-mode 1 \
    --tax-lineage 2 \
    --orf-filter 0 \
    --threads "${GG_TASK_CPUS}"

  mmseqs createtsv "queryDB" "output_prefix" "result.tsv" --threads "${GG_TASK_CPUS}"

  if [[ -s "result.tsv" ]]; then
    echo "Output file detected for the task: ${task}"
    mv_out "result.tsv" "${file_longestcds_mmseqs2taxonomy}"
    rm -f -- queryDB*
    rm -f -- output_prefix.*
    rm -rf -- "tmp_mmseqs2"
  fi
  gg_artifact_add_input_if_present longestcds_taxonomy_provenance_args "uniref90_db" "${dir_mmseqs2_db}/UniRef90_DB"
  gg_artifact_record "${longestcds_taxonomy_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Contaminated sequence removal from the CDS sequences"
disable_if_no_input_file "run_longestcds_contamination_removal" "${file_longestcds}" "${file_longestcds_fx2tab}" "${file_longestcds_mmseqs2taxonomy}"
longestcds_contamination_needs_update=0
gg_artifact_contract_init longestcds_contamination_provenance_args "transcriptome_longest_cds_contamination_removal" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.longest_cds_contamination_removal.json"
longestcds_contamination_provenance_args+=(
  --input "longest_cds=${file_longestcds}"
  --input "taxonomy=${file_longestcds_mmseqs2taxonomy}"
  --input "fx2tab=${file_longestcds_fx2tab}"
  --output "filtered_fasta=${file_longestcds_contamination_removal_fasta}"
  --output "compatibility=${file_longestcds_contamination_removal_tsv}"
  --parameter "target_taxon=${contamination_removal_target_taxon:-${sp_ub}}"
  --parameter "rank=${contamination_removal_rank_for_remove_contaminated_sequences}"
  --parameter "rename_seq=no"
)
gg_artifact_prepare_stage longestcds_contamination_needs_update run_longestcds_contamination_removal "${longestcds_contamination_provenance_args[@]}" || exit $?
if [[ ${longestcds_contamination_needs_update} -eq 1 && ${run_longestcds_contamination_removal} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_parent_dir "${file_longestcds_contamination_removal_fasta}"

  if ! ensure_ete_taxonomy_db "${gg_workspace_dir}"; then
    echo "Failed to prepare ETE taxonomy DB. Exiting."
    exit 1
  fi

  python "${gg_support_dir}/remove_contaminated_sequences.py" \
    --out_file "tmp.longestcds.clean.fa.gz" --require-nonempty \
    --fasta_file "${file_longestcds}" \
    --mmseqs2taxonomy_tsv "${file_longestcds_mmseqs2taxonomy}" \
    --fx2tab_tsv "${file_longestcds_fx2tab}" \
    --species_name "${contamination_removal_target_taxon:-${sp_ub}}" \
    --rank "${contamination_removal_rank_for_remove_contaminated_sequences}" \
    --ncpu "${GG_TASK_CPUS}" \
    --rename_seq "no" \
    --verbose "no"

  if [[ -s "tmp.longestcds.clean.fa.gz" && -s "lineage_compatibility.tsv" ]]; then
    echo "Output file detected for the task: ${task}"
    mv_out "tmp.longestcds.clean.fa.gz" "${file_longestcds_contamination_removal_fasta}"
    mv_out "lineage_compatibility.tsv" "${file_longestcds_contamination_removal_tsv}"
  fi
  gg_artifact_record "${longestcds_contamination_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task='BUSCO for cDNA isoforms (isoform.fasta)'
disable_if_no_input_file "run_busco_isoforms" "${file_isoform}"
if [[ ${run_busco_isoforms} -eq 1 || -s "${file_busco_full_cdna_isoforms}" || -s "${file_busco_short_cdna_isoforms}" || -s "${transcriptome_provenance_dir}/${sp_ub}.busco_isoforms.json" ]]; then
  resolve_busco_lineage_for_current_species || exit 1
fi
busco_isoforms_needs_update=0
gg_artifact_contract_init busco_isoforms_provenance_args "transcriptome_busco_isoforms" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.busco_isoforms.json"
busco_isoforms_provenance_args+=(
  --input "isoforms=${file_isoform}"
  --optional-output "full_table=${file_busco_full_cdna_isoforms}"
  --optional-output "short_summary=${file_busco_short_cdna_isoforms}"
  --parameter "lineage=${busco_lineage_resolved:-${busco_lineage}}"
  --parameter "mode=transcriptome"
  --parameter "evalue=1e-03"
  --parameter "limit=20"
  --parameter "known_metaeuk_failure_outputs=optional_absence"
)
gg_artifact_prepare_stage busco_isoforms_needs_update run_busco_isoforms "${busco_isoforms_provenance_args[@]}" || exit $?
if [[ ${busco_isoforms_needs_update} -eq 1 && ${run_busco_isoforms} -eq 1 ]]; then
  gg_step_start "${task}"
  busco_stage_status=0
  rm -f -- "${file_busco_full_cdna_isoforms}" "${file_busco_short_cdna_isoforms}"

  busco_infile=$(gg_stage_busco_fasta "${file_isoform}" "busco_infile_cdna.fa" "${GG_TASK_CPUS}") || exit $?

  if ! dir_busco_db=$(ensure_busco_download_path "${gg_workspace_dir}" "${busco_lineage_resolved}"); then
    echo "Failed to prepare BUSCO dataset: ${busco_lineage_resolved}"
    exit 1
  fi
  dir_busco_lineage="${dir_busco_db}/lineages/${busco_lineage_resolved}"

  set +e
  run_busco_with_capture "cdna_isoforms" "${busco_infile}"
  busco_stage_status=$?
  set -e
  if [[ ${busco_stage_status} -eq 10 ]]; then
    echo "Skipping BUSCO outputs for cDNA isoforms because BUSCO hit the known MetaEuk transcriptome bug."
    cleanup_busco_stage_temp_artifacts "${busco_infile}"
    echo "$(date): End: ${task}"
  elif [[ ${busco_stage_status} -ne 0 ]]; then
    exit 1
  else
    if ! copy_busco_tables "./busco_tmp" "${busco_lineage_resolved}" "${file_busco_full_cdna_isoforms}" "${file_busco_short_cdna_isoforms}"; then
      echo "Failed to locate normalized BUSCO outputs for cDNA isoforms. Capturing repro artifacts."
      capture_busco_failure_context "cdna_isoforms" "${busco_infile}" "./busco_tmp.stderr.log" || true
      echo "Failed to locate normalized BUSCO outputs for cDNA isoforms. Exiting."
      exit 1
    fi
    cleanup_busco_stage_temp_artifacts "${busco_infile}"
    echo "$(date): End: ${task}"
  fi
  gg_artifact_record "${busco_isoforms_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task='BUSCO for longest CDS'
disable_if_no_input_file "run_busco_longest_cds" "${file_longestcds}"
if [[ ${run_busco_longest_cds} -eq 1 || -s "${file_busco_full_longest_cds}" || -s "${file_busco_short_longest_cds}" || -s "${transcriptome_provenance_dir}/${sp_ub}.busco_longest_cds.json" ]]; then
  resolve_busco_lineage_for_current_species || exit 1
fi
busco_longest_cds_needs_update=0
gg_artifact_contract_init busco_longest_cds_provenance_args "transcriptome_busco_longest_cds" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.busco_longest_cds.json"
busco_longest_cds_provenance_args+=(
  --input "longest_cds=${file_longestcds}"
  --optional-output "full_table=${file_busco_full_longest_cds}"
  --optional-output "short_summary=${file_busco_short_longest_cds}"
  --parameter "lineage=${busco_lineage_resolved:-${busco_lineage}}"
  --parameter "mode=transcriptome"
  --parameter "evalue=1e-03"
  --parameter "limit=20"
  --parameter "known_metaeuk_failure_outputs=optional_absence"
)
gg_artifact_prepare_stage busco_longest_cds_needs_update run_busco_longest_cds "${busco_longest_cds_provenance_args[@]}" || exit $?
if [[ ${busco_longest_cds_needs_update} -eq 1 && ${run_busco_longest_cds} -eq 1 ]]; then
  gg_step_start "${task}"
  busco_stage_status=0
  rm -f -- "${file_busco_full_longest_cds}" "${file_busco_short_longest_cds}"

  busco_infile=$(gg_stage_busco_fasta "${file_longestcds}" "busco_infile_cds.fa" "${GG_TASK_CPUS}") || exit $?

  if ! dir_busco_db=$(ensure_busco_download_path "${gg_workspace_dir}" "${busco_lineage_resolved}"); then
    echo "Failed to prepare BUSCO dataset: ${busco_lineage_resolved}"
    exit 1
  fi
  dir_busco_lineage="${dir_busco_db}/lineages/${busco_lineage_resolved}"

  set +e
  run_busco_with_capture "longest_cds" "${busco_infile}"
  busco_stage_status=$?
  set -e
  if [[ ${busco_stage_status} -eq 10 ]]; then
    echo "Skipping BUSCO outputs for longest CDS because BUSCO hit the known MetaEuk transcriptome bug."
    cleanup_busco_stage_temp_artifacts "${busco_infile}"
    echo "$(date): End: ${task}"
  elif [[ ${busco_stage_status} -ne 0 ]]; then
    exit 1
  else
    if ! copy_busco_tables "./busco_tmp" "${busco_lineage_resolved}" "${file_busco_full_longest_cds}" "${file_busco_short_longest_cds}"; then
      echo "Failed to locate normalized BUSCO outputs for longest CDS. Capturing repro artifacts."
      capture_busco_failure_context "longest_cds" "${busco_infile}" "./busco_tmp.stderr.log" || true
      echo "Failed to locate normalized BUSCO outputs for longest CDS. Exiting."
      exit 1
    fi
    cleanup_busco_stage_temp_artifacts "${busco_infile}"
    echo "$(date): End: ${task}"
  fi
  gg_artifact_record "${busco_longest_cds_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task='BUSCO for contamination-removed longest CDS'
disable_if_no_input_file "run_busco_contamination_removed_longest_cds" "${file_longestcds_contamination_removal_fasta}"
if [[ ${run_busco_contamination_removed_longest_cds} -eq 1 || -s "${file_busco_full_longest_cds_filtered}" || -s "${file_busco_short_longest_cds_filtered}" || -s "${transcriptome_provenance_dir}/${sp_ub}.busco_filtered_longest_cds.json" ]]; then
  resolve_busco_lineage_for_current_species || exit 1
fi
busco_filtered_needs_update=0
gg_artifact_contract_init busco_filtered_provenance_args "transcriptome_busco_filtered_longest_cds" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.busco_filtered_longest_cds.json"
busco_filtered_provenance_args+=(
  --input "filtered_longest_cds=${file_longestcds_contamination_removal_fasta}"
  --optional-output "full_table=${file_busco_full_longest_cds_filtered}"
  --optional-output "short_summary=${file_busco_short_longest_cds_filtered}"
  --parameter "lineage=${busco_lineage_resolved:-${busco_lineage}}"
  --parameter "mode=transcriptome"
  --parameter "evalue=1e-03"
  --parameter "limit=20"
  --parameter "known_metaeuk_failure_outputs=optional_absence"
)
gg_artifact_prepare_stage busco_filtered_needs_update run_busco_contamination_removed_longest_cds "${busco_filtered_provenance_args[@]}" || exit $?
if [[ ${busco_filtered_needs_update} -eq 1 && ${run_busco_contamination_removed_longest_cds} -eq 1 ]]; then
  gg_step_start "${task}"
  busco_stage_status=0
  rm -f -- "${file_busco_full_longest_cds_filtered}" "${file_busco_short_longest_cds_filtered}"

  busco_infile=$(gg_stage_busco_fasta "${file_longestcds_contamination_removal_fasta}" "busco_infile_cds.fa" "${GG_TASK_CPUS}") || exit $?

  if ! dir_busco_db=$(ensure_busco_download_path "${gg_workspace_dir}" "${busco_lineage_resolved}"); then
    echo "Failed to prepare BUSCO dataset: ${busco_lineage_resolved}"
    exit 1
  fi
  dir_busco_lineage="${dir_busco_db}/lineages/${busco_lineage_resolved}"

  set +e
  run_busco_with_capture "contamination_removed_longest_cds" "${busco_infile}"
  busco_stage_status=$?
  set -e
  if [[ ${busco_stage_status} -eq 10 ]]; then
    echo "Skipping BUSCO outputs for contamination-removed longest CDS because BUSCO hit the known MetaEuk transcriptome bug."
    cleanup_busco_stage_temp_artifacts "${busco_infile}"
    echo "$(date): End: ${task}"
  elif [[ ${busco_stage_status} -ne 0 ]]; then
    exit 1
  else
    if ! copy_busco_tables "./busco_tmp" "${busco_lineage_resolved}" "${file_busco_full_longest_cds_filtered}" "${file_busco_short_longest_cds_filtered}"; then
      echo "Failed to locate normalized BUSCO outputs for contamination-removed longest CDS. Capturing repro artifacts."
      capture_busco_failure_context "contamination_removed_longest_cds" "${busco_infile}" "./busco_tmp.stderr.log" || true
      echo "Failed to locate normalized BUSCO outputs for contamination-removed longest CDS. Exiting."
      exit 1
    fi
    cleanup_busco_stage_temp_artifacts "${busco_infile}"
    echo "$(date): End: ${task}"
  fi
  gg_artifact_record "${busco_filtered_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task='Assembly statistics'
disable_if_no_input_file "run_assembly_stat" "${file_isoform}"
if [[ "${run_longestcds}" -eq 1 ]]; then disable_if_no_input_file "run_assembly_stat" "${file_longestcds}"; fi
if [[ "${run_longestcds_contamination_removal}" -eq 1 ]]; then disable_if_no_input_file "run_assembly_stat" "${file_longestcds_contamination_removal_fasta}"; fi
assembly_stat_needs_update=0
gg_artifact_contract_init assembly_stat_provenance_args "transcriptome_assembly_statistics" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.assembly_statistics.json"
assembly_stat_provenance_args+=(
  --input "isoforms=${file_isoform}"
  --output "statistics=${file_assembly_stat}"
  --parameter "seqkit_stats=all,tabular"
)
gg_artifact_add_input_if_present assembly_stat_provenance_args "longest_cds" "${file_longestcds}"
gg_artifact_add_input_if_present assembly_stat_provenance_args "filtered_longest_cds" "${file_longestcds_contamination_removal_fasta}"
gg_artifact_prepare_stage assembly_stat_needs_update run_assembly_stat "${assembly_stat_provenance_args[@]}" || exit $?
if [[ ${assembly_stat_needs_update} -eq 1 && ${run_assembly_stat} -eq 1 ]]; then
  gg_step_start "${task}"

  input_files=("${file_isoform}")
  if [[ -s "${file_longestcds}" ]]; then
    input_files+=("${file_longestcds}")
  fi
  if [[ -s "${file_longestcds_contamination_removal_fasta}" ]]; then
    input_files+=("${file_longestcds_contamination_removal_fasta}")
  fi

  seqkit stats \
    --all \
    --tabular \
    --threads "${GG_TASK_CPUS}" \
    --out-file assembly_stat.tsv \
    "${input_files[@]}"

  if [[ -s assembly_stat.tsv ]]; then
    echo "The task ${task} was successful."
    mv_out assembly_stat.tsv "${file_assembly_stat}"
  fi
  gg_artifact_record "${assembly_stat_provenance_args[@]}"
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi
# shellcheck shell=bash
# Sourced by gg_transcriptome_generation_core.sh.

task='amalgkit quant'
disable_if_no_input_file "run_amalgkit_quant" "${file_amalgkit_metadata}"
if [[ "${quantification_only:-0}" != 1 ]]; then
  select_transcriptome_quant_reference || exit $?
fi
if [[ ${run_amalgkit_quant} -eq 1 ]] && \
  is_public_original_completion_manifest_v3 \
    "${dir_amalgkit_getfastq_sp}/getfastq_completion.json"
then
  echo "Migrating validated schema-3 public FASTQs to the quant-statistics-bound schema without network retrieval."
  if ! download_public_original_fastqs_for_metadata \
    "${file_amalgkit_metadata}" \
    "${dir_amalgkit_getfastq_sp}" \
    "reuse-only"
  then
    echo "The existing public FASTQs could not be migrated offline; refusing a redundant all-run download. Exiting." >&2
    exit 1
  fi
  if ! validate_amalgkit_getfastq_completion_manifest \
      "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
      "${file_amalgkit_metadata}" || \
    ! mark_amalgkit_getfastq_content_validated \
      "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
      "${file_amalgkit_metadata}"
  then
    echo "The migrated public FASTQ/statistics contract did not validate. Exiting." >&2
    exit 1
  fi
  gg_artifact_record "${getfastq_provenance_args[@]}"
  if [[ ${run_assembly} -eq 1 && -s "${file_isoform}" ]]; then
    # The migration proves that every FASTQ byte contract is unchanged; only
    # the quant statistics contract was added, so the existing assembly stays
    # derivationally current and can be rebound without recomputation.
    gg_artifact_record "${assembly_provenance_args[@]}"
  fi
  if [[ "${effective_assembly_method}" == "rna-bloom2" && \
    ${run_longestcds} -eq 1 && -s "${file_corset_clusters}" ]]; then
    gg_artifact_record "${corset_provenance_args[@]}"
  fi
  echo "Migrated public FASTQ completion metadata without re-downloading reads or rebuilding the assembly."
fi
if [[ ${quantification_reused} -eq 0 ]]; then
  prepare_transcriptome_quantification || exit $?
fi
quant_merge_scratch_ready=0
if [[ ${quant_needs_update} -eq 1 && ${run_amalgkit_quant} -eq 1 ]]; then
  gg_step_start "${task}"
  prepare_amalgkit_merge_options || exit $?
  if [[ -z "${quant_fastq_proof:-}" ]]; then
    quant_fastq_proof=$(mktemp -- "${dir_tmp}/quant_fastq_proof.XXXXXX") || exit $?
  fi
  if [[ "${selected_transcriptome_mode}" == "sraid" || "${quantification_only:-0}" == 1 ]] && \
    ! validate_amalgkit_getfastq_completion_manifest_once \
      "${dir_amalgkit_getfastq_sp}/getfastq_completion.json" \
      "${file_amalgkit_metadata}" "${quant_fastq_proof}"
  then
    echo "getfastq completion contract changed before quant FASTQ reuse. Exiting." >&2
    exit 1
  fi
  if ! ensure_ete_taxonomy_db "${gg_workspace_dir}"; then
    echo "Failed to prepare ETE taxonomy DB for quant reference alias validation. Exiting."
    exit 1
  fi
  if [[ -z "${dir_amalgkit_quant}" || "${dir_amalgkit_quant}" == "/" || -z "${sp_ub}" ]]; then
    echo "Refusing to clear an unsafe amalgkit quant output path." >&2
    exit 1
  fi
  if [[ "${quantification_only:-0}" != 1 ]]; then
    rm -rf -- "${quant_species_output_dir}"
    ensure_dir "${quant_species_output_dir}"
  fi
  if [[ ! -d "${dir_amalgkit_getfastq_sp}" ]]; then
    echo "amalgkit getfastq output directory not found: ${dir_amalgkit_getfastq_sp}. Exiting."
    exit 1
  fi
  if [[ -z "$(find "${dir_amalgkit_getfastq_sp}" -type f -name "*.amalgkit.fastq.gz" -print -quit 2> /dev/null)" ]]; then
    echo "No amalgkit getfastq FASTQ files were found in: ${dir_amalgkit_getfastq_sp}. Exiting."
    exit 1
  fi

  if [[ -e "./getfastq" ]]; then
    rm -rf -- "./getfastq"
  fi
  ln -s "${dir_amalgkit_getfastq_sp}" "./getfastq"
  prepare_transcriptome_quant_work_dirs || exit $?
  quant_reference_alias_audit="./quant_reference_aliases.tsv"
  rm -f -- "${quant_reference_alias_audit}"
  echo "kallisto reference = ${kallisto_reference}: ${file_kallisto_reference_fasta}"
  if [[ -e "${file_kallisto_reference_fasta}" ]]; then
    staged_quant_reference_aliases=""
    if ! staged_quant_reference_aliases=$(stage_quant_reference_fasta_aliases \
        "${file_amalgkit_quant_metadata}" \
        "${file_kallisto_reference_fasta}" \
        "./fasta" \
        "${sp_ub}" \
        "${gg_support_dir}" \
        "${GG_TAXONOMY_DBFILE}" \
        "${quant_reference_alias_audit}"); then
      echo "Failed to validate and stage the quant reference alias. Exiting."
      exit 1
    fi
    while IFS= read -r alias_name; do
      [[ -n "${alias_name}" ]] || continue
      echo "Staged exact quant reference from metadata scientific_name: ./fasta/${alias_name}"
    done <<< "${staged_quant_reference_aliases}"
  else
    echo "kallisto reference fasta file was not found in: ${file_kallisto_reference_fasta}"
    exit 1
  fi

  amalgkit_quant_cmd=(
    amalgkit quant
    --out_dir "./"
    --threads "${GG_TASK_CPUS}"
    --metadata "${file_amalgkit_quant_metadata}"
    --clean_fastq no
    --redo no
    --fasta_dir "./fasta"
    --build_index yes
    --quant_backend "${amalgkit_quant_backend}"
    --oarfish_seq_tech "${amalgkit_oarfish_seq_tech}"
  )
  if [[ -n "${amalgkit_oarfish_options}" ]]; then
    amalgkit_quant_cmd+=(--oarfish_options "${amalgkit_oarfish_options}")
  fi
  if [[ -s "${quant_fastq_proof}" ]]; then
    require_amalgkit_supported_options quant --verified_fastq_proof || exit 1
    amalgkit_quant_cmd+=(--verified_fastq_proof "${quant_fastq_proof}")
  fi

  if "${amalgkit_quant_cmd[@]}"; then
    exit_code_amalgkit_quant=0
  else
    exit_code_amalgkit_quant=$?
  fi
  rm -f -- "${quant_fastq_proof}"

  if [[ ${exit_code_amalgkit_quant} -ne 0 ]]; then
    echo "amalgkit quant failed with exit code ${exit_code_amalgkit_quant}"
    exit 1
  else
    echo "amalgkit quant finished successfully"
    if ! python "${gg_support_dir}/validate_transcriptome_quant_outputs.py" \
      --metadata "${file_amalgkit_quant_metadata}" \
      --quant-root "./quant"
    then
      echo "amalgkit quant finished but its per-run output contract is incomplete or invalid."
      exit 1
    fi
    if [[ -s "${quant_reference_alias_audit}" ]]; then
      mv -- "${quant_reference_alias_audit}" "./quant/reference_aliases.tsv"
    fi
    if [[ -n "${file_quant_transcript_map}" ]]; then
      mv -- "${file_quant_transcript_map}" "./quant/transcript_gene.tsv"
    fi
    if [[ "${quantification_only:-0}" == 1 && ! -e "${quant_species_output_dir}" &&
      ( "${amalgkit_quant_storage:-directory}" == zip || -e "${quant_species_output_dir}.zip" ) ]]; then
      python "${quant_archive_script}" pack --raw "${quant_species_output_dir}" --source "./quant" || exit $?
      # Reuse fresh local TSVs for merge, saving an archive read and extraction.
      quant_merge_scratch_ready=1
    else
      mv_out_replace_dir "./quant" "${quant_species_output_dir}"
      rm -rf -- "./quant"
    fi
    rm -f -- "./getfastq" # Do not put -r, otherwise the original getfastq files will be deleted.
  fi

  gg_artifact_record "${quant_provenance_args[@]}"

  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

task='amalgkit merge'
disable_if_no_input_file "run_amalgkit_merge" "${file_amalgkit_quant_metadata}"
merge_needs_update=0
gg_artifact_contract_init merge_provenance_args "transcriptome_merge" "${sp_ub}" "${transcriptome_provenance_dir}/${sp_ub}.merge.json"
merge_provenance_args+=(
  --input "metadata=${file_amalgkit_quant_metadata}"
  --input "quant_directory=${dir_amalgkit_quant}/${sp_ub}"
  --output "effective_length=${file_amalgkit_merge_efflen}"
  --output "estimated_counts=${file_amalgkit_merge_count}"
  --output "tpm=${file_amalgkit_merge_tpm}"
  --output "metadata_output=${file_amalgkit_merge_metadata}"
)
merge_getfastq_stats=""
if [[ ${run_amalgkit_merge} -eq 1 || -s "${transcriptome_provenance_dir}/${sp_ub}.merge.json" ]]; then
  merge_getfastq_stats=$(collect_transcriptome_merge_stats "${dir_amalgkit_getfastq_sp}" "${file_amalgkit_quant_metadata}") || exit $?
  if [[ -n "${merge_getfastq_stats}" ]]; then
    mapfile -t merge_getfastq_stats_inputs <<< "${merge_getfastq_stats}"
    for stats_input in "${merge_getfastq_stats_inputs[@]}"; do
      merge_provenance_args+=(--input "${stats_input}")
    done
  fi
fi
gg_artifact_prepare_stage merge_needs_update run_amalgkit_merge "${merge_provenance_args[@]}" || exit $?
if [[ ${merge_needs_update} -eq 1 && ${run_amalgkit_merge} -eq 1 ]]; then
  gg_step_start "${task}"
  prepare_amalgkit_merge_options || exit $?
  if ! ensure_ete_taxonomy_db "${gg_workspace_dir}"; then
    echo "Failed to prepare ETE taxonomy DB for merge metadata alias validation. Exiting."
    exit 1
  fi
  merge_output_prefix=""
  merge_output_dir=""
  merge_metadata_file="./metadata.merge_species_level.tsv"

  if [[ ${quant_merge_scratch_ready} -eq 0 ]]; then
    rm -rf -- ./quant
    if [[ -e "${quant_species_output_dir}.zip" ]]; then
      python "${quant_archive_script}" stage-merge --raw "${quant_species_output_dir}" \
        --metadata "${file_amalgkit_quant_metadata}" --destination ./quant || exit $?
    else
      ln -s "${quant_species_output_dir}" "./quant"
    fi
  fi
  if [[ -n "${merge_getfastq_stats}" ]]; then
    link_transcriptome_merge_getfastq "${dir_amalgkit_getfastq_sp}" || exit $?
  fi
  stage_amalgkit_merge_metadata_for_species \
    "${file_amalgkit_quant_metadata}" \
    "${merge_metadata_file}" \
    "${sp_ub}" \
    "${gg_support_dir}" \
    "${GG_TAXONOMY_DBFILE}"

  amalgkit merge "${merge_options[@]}" \
    --out_dir "./" \
    --threads "${GG_TASK_CPUS}" \
    --metadata "${merge_metadata_file}"

  if merge_output_prefix=$(resolve_amalgkit_merge_output_prefix \
    "${merge_metadata_file}" \
    "${merge_root}" \
    "${sp_ub}" \
    "${gg_support_dir}" "${merge_suffix}"); then
    merge_output_dir="${merge_root}/${merge_output_prefix}"
    echo "Copying amalgkit merge outputs from: ${merge_output_dir}"
    publish_amalgkit_matrix "${merge_output_dir}/${merge_output_prefix}_eff_length.tsv${merge_suffix}" "${file_amalgkit_merge_efflen}" || exit $?
    publish_amalgkit_matrix "${merge_output_dir}/${merge_output_prefix}_est_counts.tsv${merge_suffix}" "${file_amalgkit_merge_count}" || exit $?
    publish_amalgkit_matrix "${merge_output_dir}/${merge_output_prefix}_tpm.tsv${merge_suffix}" "${file_amalgkit_merge_tpm}" || exit $?
    mv_out "${merge_root}/metadata.tsv" "${file_amalgkit_merge_metadata}"
    rm -rf -- "${merge_root}"
    if [[ -L ./quant ]]; then
      rm -f -- ./quant
    elif [[ ${quant_merge_scratch_ready} -eq 0 ]]; then
      rm -rf -- ./quant # Only the temporary merge inputs.
    fi
    if [[ -n "${merge_getfastq_stats}" ]]; then
      rm -f -- ./getfastq
    fi
    rm -f -- "${merge_metadata_file}"
  else
    echo "amalgkit merge outputs were not found for the metadata scientific_name prefix under: ${merge_root}"
  fi
  gg_artifact_record "${merge_provenance_args[@]}"
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

if [[ "${quantification_only:-0}" == 1 && "${amalgkit_quant_storage:-directory}" == zip &&
  -d "${quant_species_output_dir}" ]]; then
  python "${quant_archive_script}" pack --raw "${quant_species_output_dir}" \
    --source "${quant_species_output_dir}" --manifest "${quant_manifest}" || exit $?
fi

task='Multispecies summary'
case "${selected_transcriptome_mode}" in
  fastq) transcriptome_expected_tasks=${#fastq_mode_dirs[@]} ;;
  sraid) transcriptome_expected_tasks=${#sra_mode_files[@]} ;;
  metadata) transcriptome_expected_tasks=${#metadata_mode_files[@]} ;;
  *) transcriptome_expected_tasks=1 ;;
esac
transcriptome_summary_finalizer_should_run=0
transcriptome_summary_finalizer_claimed=0
transcriptome_summary_transaction_lock_acquired=0
transcriptome_summary_stage_parent=""
if [[ "${quantification_only:-0}" == 1 ]]; then
  : # Independent species quantification has no multispecies finalizer.
elif gg_array_finalizer_claim \
  "${transcriptome_provenance_dir}/array_finalizers" \
  "multispecies_summary" \
  "${transcriptome_expected_tasks}"; then
  transcriptome_summary_finalizer_should_run=1
  transcriptome_summary_finalizer_claimed=1
  trap 'cleanup_transcriptome_summary_transaction' EXIT
else
  transcriptome_summary_finalizer_status=$?
  if [[ ${transcriptome_summary_finalizer_status} -ne 1 ]]; then
    exit "${transcriptome_summary_finalizer_status}"
  fi
fi
if [[ ${transcriptome_summary_finalizer_should_run} -eq 1 ]]; then
  if ! gg_stage_transaction_lock_acquire \
    "${transcriptome_provenance_dir}/array_finalizers" \
    "multispecies_summary"; then
    exit 1
  fi
  transcriptome_summary_transaction_lock_acquired=1
fi
transcriptome_summary_needs_update=0
gg_artifact_contract_init transcriptome_summary_provenance_args "transcriptome_multispecies_summary" "all_species" "${transcriptome_provenance_dir}/all_species.summary.json"
gg_artifact_add_input_if_present transcriptome_summary_provenance_args "assembly_statistics" "$(dirname "${file_assembly_stat}")"
gg_artifact_add_input_if_present transcriptome_summary_provenance_args "input_metadata" "${dir_input_amalgkit_metadata}"
gg_artifact_add_input_if_present transcriptome_summary_provenance_args "merge_outputs" "$(dirname "$(dirname "${file_amalgkit_merge_tpm}")")"
gg_artifact_add_input_if_present transcriptome_summary_provenance_args "busco_isoforms" "$(dirname "${file_busco_full_cdna_isoforms}")"
gg_artifact_add_input_if_present transcriptome_summary_provenance_args "busco_longest_cds" "$(dirname "${file_busco_full_longest_cds}")"
gg_artifact_add_input_if_present transcriptome_summary_provenance_args "busco_filtered_longest_cds" "$(dirname "${file_busco_full_longest_cds_filtered}")"
transcriptome_summary_provenance_args+=(
  --output "summary_pdf=${file_multispecies_summary}"
  --output "summary_directory=$(dirname "${file_multispecies_summary}")"
  --parameter "min_og_species=auto"
  --parameter "busco_lineage_policy=separate_v1"
)
if [[ ${transcriptome_summary_finalizer_should_run} -eq 1 ]]; then
  gg_artifact_prepare_stage transcriptome_summary_needs_update run_multispecies_summary "${transcriptome_summary_provenance_args[@]}" || exit $?
fi
if [[ ${transcriptome_summary_finalizer_should_run} -eq 1 && ${run_multispecies_summary} -eq 1 && ${transcriptome_summary_needs_update} -eq 1 ]]; then
  gg_step_start "${task}"
  transcriptome_summary_output_dir=$(dirname "${file_multispecies_summary}")
  if [[ -z "${dir_transcriptome_assembly_output}" || "${dir_transcriptome_assembly_output}" == "/" \
    || "${transcriptome_summary_output_dir}" != "${dir_transcriptome_assembly_output%/}/annotation_summary" ]]; then
    echo "Refusing to publish to an unsafe transcriptome summary output path: ${transcriptome_summary_output_dir}" >&2
    exit 1
  fi
  ensure_dir "${dir_transcriptome_assembly_output}"
  transcriptome_summary_stage_parent=$(mktemp -d \
    "${dir_transcriptome_assembly_output%/}/.annotation_summary.gg-work.XXXXXX")
  transcriptome_summary_stage_dir="${transcriptome_summary_stage_parent}/annotation_summary"
  ensure_dir "${transcriptome_summary_stage_dir}"
  cd "${transcriptome_summary_stage_dir}" || exit 1

  for dir_busco in \
    "$(dirname "${file_busco_full_cdna_isoforms}")" \
    "$(dirname "${file_busco_full_longest_cds}")" \
    "$(dirname "${file_busco_full_longest_cds_filtered}")"; do
    if [[ ! -d "${dir_busco}" || -z "$(find "${dir_busco}" -mindepth 1 -print -quit 2> /dev/null)" ]]; then
      echo "Skipping. No BUSCO output was found in: ${dir_busco}"
      continue
    fi
    Rscript "${gg_support_dir}/annotation_summary.r" \
      --dir_species_cds_busco="${dir_busco}" \
      --min_og_species='auto'
    mv_out "annotation_summary.tsv" "$(basename "${dir_busco}").tsv"
    mv_out "busco_cds.svg" "$(basename "${dir_busco}").svg"
    mv_out "busco_cds.pdf" "$(basename "${dir_busco}").pdf"
  done

  transcriptome_summary_merge_dir=$(dirname "$(dirname "${file_amalgkit_merge_tpm}")")
  Rscript "${gg_support_dir}/multispecies_transcriptome_summary.r" \
    --dir_assembly_stat="$(dirname "${file_assembly_stat}")" \
    --dir_amalgkit_metadata="${dir_input_amalgkit_metadata}" \
    --dir_amalgkit_merge="${transcriptome_summary_merge_dir}" \
    --dir_busco_isoform="$(dirname "${file_busco_full_cdna_isoforms}")" \
    --dir_busco_longest_cds="$(dirname "${file_busco_full_longest_cds}")" \
    --dir_myscript="${gg_support_dir}" \
    --ncpu="${GG_TASK_CPUS}"

  if [[ -d "${transcriptome_summary_merge_dir}" && -n $(find "${transcriptome_summary_merge_dir}" \
    -mindepth 2 -maxdepth 2 -type f \( -name '*_tpm.tsv' -o -name '*_tpm.tsv.gz' \) -print -quit) ]]; then
    python "${gg_support_dir}/transcript_quantification_qc.py" \
      --merge-dir "${transcriptome_summary_merge_dir}" \
      --write-summary transcript_quantification_qc.tsv --output transcript_quantification_qc.pdf
  fi

  if [[ -e "Rplots.pdf" ]]; then
    rm -f -- "Rplots.pdf"
  fi
  cd "${dir_tmp}" || exit 1
  if [[ ! -s "${transcriptome_summary_stage_dir}/$(basename "${file_multispecies_summary}")" ]]; then
    echo "Transcriptome multispecies summary did not create its required PDF in private staging." >&2
    exit 1
  fi
  mv_out_replace_dir \
    "${transcriptome_summary_stage_dir}" \
    "${transcriptome_summary_output_dir}"
  rmdir -- "${transcriptome_summary_stage_parent}"
  transcriptome_summary_stage_parent=""
  gg_artifact_record "${transcriptome_summary_provenance_args[@]}"

  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi
if [[ ${transcriptome_summary_finalizer_claimed} -eq 1 ]]; then
  gg_array_finalizer_complete
  transcriptome_summary_finalizer_claimed=0
fi
if [[ ${transcriptome_summary_transaction_lock_acquired} -eq 1 ]]; then
  gg_stage_transaction_lock_release
  transcriptome_summary_transaction_lock_acquired=0
fi
if [[ ${transcriptome_summary_finalizer_should_run} -eq 1 ]]; then
  trap - EXIT
fi

if [[ ${remove_amalgkit_fastq_after_completion} -eq 1 && $(is_fastq_requiring_downstream_analysis_done) -eq 1 ]]; then
  echo "remove_amalgkit_fastq_after_completion=1: All necessary output files were detected. amalgkit getfastq outputs will be removed."
  if [[ -e "${dir_amalgkit_getfastq_sp}" ]]; then
    safe_delete_getfastq_fastq_files
  fi
else
  echo "fastp fastq files will not be removed."
fi

if [[ ${delete_tmp_dir} -eq 1 ]]; then
  echo "delete_tmp_dir=1: Normal completion. Deleting ${dir_tmp}"
  if [[ -n "${dir_tmp:-}" && "${dir_tmp}" != "/" ]]; then
    cd "${transcriptome_tmp_root}"
    retired_transcriptome_tmp=$(retire_transcriptome_tmp) || exit 1
    release_transcriptome_tmp_lock
    rm -rf -- "${retired_transcriptome_tmp}"
  else
    echo "Refusing to delete unsafe tmp directory: '${dir_tmp:-}'"
  fi
else
  echo "Tmp directory will not be deleted: ${dir_tmp}"
fi

release_transcriptome_tmp_lock
if [[ "${quantification_only:-0}" != 1 ]]; then
  cleanup_transcriptome_tmp "${transcriptome_tmp_root}" "" || true
fi

echo "$(date): Exiting Singularity environment"
