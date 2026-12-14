#!/usr/bin/env bash
set -euo pipefail

gg_core_bootstrap="/script/support/gg_core_bootstrap.sh"
if [[ ! -s "${gg_core_bootstrap}" ]]; then
  gg_core_bootstrap="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)/../support/gg_core_bootstrap.sh"
fi
# shellcheck disable=SC1090
source "${gg_core_bootstrap}"
unset gg_core_bootstrap

gg_bootstrap_core_runtime "${BASH_SOURCE[0]:-$0}" "base" 1 1

mode_transcriptome_assembly="${mode_transcriptome_assembly:-auto}"
ncpu_progress_summary="${ncpu_progress_summary:-${GG_TASK_CPUS:-1}}"
gg_normalize_gene_family_storage_config

gg_workspace_output_dir=$(workspace_output_root "${gg_workspace_dir}")
gg_workspace_input_dir=$(workspace_input_root "${gg_workspace_dir}")
dir_orthogroup="${gg_workspace_output_dir}/orthogroup"
dir_query2family="${gg_workspace_output_dir}/query2family"
dir_species_tree="${gg_workspace_output_dir}/species_tree"
dir_transcriptome_assembly="${gg_workspace_output_dir}/transcriptome_assembly"
dir_query_gene="${gg_workspace_input_dir}/query_gene"
file_orthogroup_genecount_selected="${gg_workspace_output_dir}/orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.selected.tsv"

assert_gene_family_storage_ready() {
  local output_root=$1
  local conversion_marker
  for conversion_marker in \
    "${output_root}/.gg_store/storage-conversion.pending" \
    "${output_root}/.gg_archives/storage-conversion.pending"
  do
    if [[ -e "${conversion_marker}" || -L "${conversion_marker}" ]]; then
      echo "Gene-family storage conversion is in progress or needs to be resumed: ${conversion_marker}" >&2
      echo "Refusing to create a progress summary from a converting store." >&2
      exit 1
    fi
  done
}

cleanup_gene_family_tmp_if_enabled() {
  local output_root=$1
  if [[
    "${gene_family_output_storage}" != "zip"
    || (
      ${gene_family_tmp_retention_days} -eq 0
      && ${gene_family_tmp_max_dirs} -eq 0
      && ${gene_family_tmp_max_bytes} -eq 0
      && ${gene_family_tmp_max_files} -eq 0
    )
  ]]; then
    return 0
  fi
  gg_resource_event start "Temporary cleanup (${output_root##*/})"
  if ! python "${gg_support_dir}/gene_family_output_store.py" cleanup-tmp \
    --root "${output_root}" \
    --older-than-days "${gene_family_tmp_retention_days}" \
    --max-directories "${gene_family_tmp_max_dirs}" \
    --max-bytes "${gene_family_tmp_max_bytes}" \
    --max-files "${gene_family_tmp_max_files}" \
    --nonblocking
  then
    echo "Warning: Failed to clean stale gene-family temporary directories below ${output_root}." >&2
  fi
  gg_resource_event end "Temporary cleanup (${output_root##*/})"
}

if [[ -d "${dir_orthogroup}" ]]; then
  assert_gene_family_storage_ready "${dir_orthogroup}"
  echo ""
  echo "Checking directory: ${dir_orthogroup}"
  if [[ ! -s "${file_orthogroup_genecount_selected}" ]]; then
    echo "Skipping orthogroup summary because the gene-count table was not found: ${file_orthogroup_genecount_selected}"
  else
    gg_resource_event start "Orthogroup completion"
    python "${gg_support_dir}/orthogroup_output_summary.py" \
      --dir_og "${dir_orthogroup}" \
      --genecount "${file_orthogroup_genecount_selected}" \
      --ncpu "${ncpu_progress_summary}" \
      --updated-genecount-out "${gg_workspace_dir}/orthogroup_genecount.alignment_stats.tsv" \
      --out "${gg_workspace_dir}/orthogroup_summary.tsv"
    gg_resource_event end "Orthogroup completion"
    if [[ "${gene_family_output_storage}" == "zip" ]]; then
      gg_resource_event start "Archive queue (orthogroup)"
      python "${gg_support_dir}/gene_family_output_store.py" drain-queue \
        --root "${dir_orthogroup}" \
        --mode orthogroup \
        --genecount "${file_orthogroup_genecount_selected}" \
        "${gene_family_archive_write_args[@]}" \
        --max-batches 100 \
        --nonblocking
      gg_resource_event end "Archive queue (orthogroup)"
    fi
  fi
  cleanup_gene_family_tmp_if_enabled "${dir_orthogroup}"
fi

if [[ -d "${dir_query2family}" ]]; then
  assert_gene_family_storage_ready "${dir_query2family}"
  echo ""
  echo "Checking directory: ${dir_query2family}"
  if [[ ! -d "${dir_query_gene}" ]]; then
    echo "Skipping query2family summary because the query_gene input directory was not found: ${dir_query_gene}"
  elif [[ -z "$(find "${dir_query_gene}" -mindepth 1 -maxdepth 1 -type f ! -name '.*' -print -quit 2>/dev/null)" ]]; then
    echo "Skipping query2family summary because the query_gene input directory has no visible files: ${dir_query_gene}"
  else
    gg_resource_event start "Query family completion"
    python "${gg_support_dir}/query2family_output_summary.py" \
      --dir_query2family "${dir_query2family}" \
      --dir_query_gene "${dir_query_gene}" \
      --ncpu "${ncpu_progress_summary}" \
      --out "${gg_workspace_dir}/query2family_summary.tsv"
    gg_resource_event end "Query family completion"
    if [[ "${gene_family_output_storage}" == "zip" ]]; then
      gg_resource_event start "Archive queue (query2family)"
      python "${gg_support_dir}/gene_family_output_store.py" drain-queue \
        --root "${dir_query2family}" \
        --mode query2family \
        --query-dir "${dir_query_gene}" \
        "${gene_family_archive_write_args[@]}" \
        --max-batches 100 \
        --nonblocking
      gg_resource_event end "Archive queue (query2family)"
    fi
  fi
  cleanup_gene_family_tmp_if_enabled "${dir_query2family}"
fi

if [[ -d "${dir_species_tree}" ]]; then
  echo ""
  echo "Checking managed species-tree stage storage: ${dir_species_tree}"
  gg_resource_event start "Species tree storage status"
  python "${gg_support_dir}/species_tree_output_store.py" status \
    --root "${dir_species_tree}"
  gg_resource_event end "Species tree storage status"
fi

if [[ -d "${dir_transcriptome_assembly}" ]]; then
  echo ""
  echo "Checking directory: ${dir_transcriptome_assembly}"
  gg_resource_event start "Transcriptome completion"
  python "${gg_support_dir}/transcriptome_assembly_output_summary.py" \
    --dir_transcriptome_assembly "${dir_transcriptome_assembly}" \
    --gg_workspace_input_dir "${gg_workspace_input_dir}" \
    --mode "${mode_transcriptome_assembly}" \
    --ncpu "${ncpu_progress_summary}" \
    --out "${gg_workspace_dir}/transcriptome_assembly_summary.tsv"
  gg_resource_event end "Transcriptome completion"
fi
