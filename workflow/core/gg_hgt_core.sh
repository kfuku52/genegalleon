#!/usr/bin/env bash
set -euo pipefail

gg_core_bootstrap="/script/support/gg_core_bootstrap.sh"
if [[ ! -s "${gg_core_bootstrap}" ]]; then
  gg_core_bootstrap="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)/../support/gg_core_bootstrap.sh"
fi
# shellcheck disable=SC1090
source "${gg_core_bootstrap}"
unset gg_core_bootstrap

### Start: Job-supplied configuration ###
# Configuration variables are provided by gg_gene_summary_entrypoint.sh.
### End: Job-supplied configuration ###

gg_bootstrap_core_runtime "${BASH_SOURCE[0]:-$0}" "base" 1 1

hgt_gene_family_mode="${hgt_gene_family_mode:-orthogroup}"

run_hgt_eval="${run_hgt_eval:-1}"
run_hgt_plot="${run_hgt_plot:-1}"
run_hgt_focus="${run_hgt_focus:-1}"
hgt_use_taxonomy_db="${hgt_use_taxonomy_db:-1}"
hgt_contamination_dir="${hgt_contamination_dir:-}"
hgt_taxonomy_flow_rank="${hgt_taxonomy_flow_rank:-phylum}"
hgt_taxonomy_flow_max_categories="${hgt_taxonomy_flow_max_categories:-12}"
hgt_species_tree="${hgt_species_tree:-auto}"
hgt_species_trait="${hgt_species_trait:-auto}"
hgt_focus_event_tsv="${hgt_focus_event_tsv:-auto}"
hgt_focus_event_gene_tsv="${hgt_focus_event_gene_tsv:-auto}"
hgt_focus_filter_audit_tsv="${hgt_focus_filter_audit_tsv:-}"
hgt_focus_context_annotations_tsv="${hgt_focus_context_annotations_tsv:-}"
hgt_focus_nonself_taxonomy_tsv="${hgt_focus_nonself_taxonomy_tsv:-}"
hgt_focus_require_shared_pfam="${hgt_focus_require_shared_pfam:-1}"
hgt_focus_allow_both_no_pfam="${hgt_focus_allow_both_no_pfam:-0}"
hgt_focus_min_shared_pfam_coverage="${hgt_focus_min_shared_pfam_coverage:-0.5}"
hgt_focus_require_length_ratio="${hgt_focus_require_length_ratio:-1}"
hgt_focus_min_length_ratio="${hgt_focus_min_length_ratio:-0.5}"
hgt_focus_direction_filter="${hgt_focus_direction_filter:-off}"
hgt_focus_direction_rules="${hgt_focus_direction_rules:-}"
hgt_focus_species_taxonomy="${hgt_focus_species_taxonomy:-auto}"
case "${hgt_focus_direction_filter}" in
  off|any|custom|non_arthropoda_to_insecta|non_arthropoda_to_arthropoda) ;;
  *) echo "Invalid focused HGT direction filter: ${hgt_focus_direction_filter}" >&2; exit 1 ;;
esac
if [[ "${hgt_focus_direction_filter}" != "custom" && -n "${hgt_focus_direction_rules}" ]]; then
  echo "Direction rules require the explicit custom direction filter." >&2
  exit 1
fi
hgt_plot_scope="${hgt_plot_scope:-all}"
case "${hgt_plot_scope}" in
  all|focused) ;;
  *) echo "Invalid HGT plot scope: ${hgt_plot_scope}" >&2; exit 1 ;;
esac
if [[ "${hgt_plot_scope}" == "focused" && "${run_hgt_focus}" != "1" ]]; then
  echo "Focused plot scope requires trait-focused HGT outputs." >&2
  exit 1
fi
hgt_transfer_tree_max_edges="${hgt_transfer_tree_max_edges:-200}"
hgt_transfer_arrow_alpha="${hgt_transfer_arrow_alpha:-0.55}"
hgt_tree_width_mm="${hgt_tree_width_mm:-60}"
hgt_promoter_bp="${hgt_promoter_bp:-2000}"
hgt_fimo_qvalue="${hgt_fimo_qvalue:-0.05}"

dir_orthogroup="${hgt_gene_family_dir:-${gg_workspace_output_dir}/orthogroup}"
file_orthogroup_db="${hgt_db_path:-${dir_orthogroup}/gg_orthogroup.db}"
dir_hgt="${hgt_output_dir:-${gg_workspace_output_dir}/hgt}"
default_hgt_contamination_dir="${gg_workspace_output_dir}/species_cds_contamination_removal_tsv"
file_hgt_branch="${dir_hgt}/hgt_branch_candidates.tsv"
file_hgt_gene="${dir_hgt}/hgt_gene_candidates.tsv"
file_hgt_orthogroup="${dir_hgt}/hgt_orthogroup_summary.tsv"
file_hgt_events="${dir_hgt}/hgt_transfer_events.tsv"
file_hgt_event_genes="${dir_hgt}/hgt_transfer_event_genes.tsv"
file_hgt_readme="${dir_hgt}/README.md"
dir_hgt_plot="${dir_hgt}/plots"
dir_hgt_tree_plot="${dir_hgt}/tree_plot"
dir_hgt_tree_input="${dir_hgt}/tree_plot_input"
dir_hgt_tmp="${dir_hgt}/tmp"
dir_hgt_provenance="${dir_hgt}/artifact_provenance"
dir_hgt_trait_focus="${dir_hgt}/trait_focus"
file_hgt_overview_pdf="${dir_hgt_plot}/hgt_branch_overview.pdf"
file_hgt_taxonomy_flow_pdf="${dir_hgt_plot}/hgt_taxonomy_flow.pdf"
file_hgt_transfer_tree_pdf="${dir_hgt_plot}/hgt_transfer_tree.pdf"
file_hgt_transfer_edges="${dir_hgt_plot}/hgt_transfer_edges.tsv"

enable_all_run_flags_for_debug_mode

if [[ "${run_hgt_eval}" != "0" && "${run_hgt_eval}" != "1" ]]; then
  echo "Invalid binary flag value: run_hgt_eval=${run_hgt_eval} (expected 0 or 1)"
  exit 1
fi
if [[ "${run_hgt_plot}" != "0" && "${run_hgt_plot}" != "1" ]]; then
  echo "Invalid binary flag value: run_hgt_plot=${run_hgt_plot} (expected 0 or 1)"
  exit 1
fi
if [[ "${run_hgt_focus}" != "0" && "${run_hgt_focus}" != "1" ]]; then
  echo "Invalid binary flag value: run_hgt_focus=${run_hgt_focus} (expected 0 or 1)"
  exit 1
fi
if [[ "${hgt_use_taxonomy_db}" != "0" && "${hgt_use_taxonomy_db}" != "1" ]]; then
  echo "Invalid binary flag value: hgt_use_taxonomy_db=${hgt_use_taxonomy_db} (expected 0 or 1)"
  exit 1
fi
for hgt_focus_flag in hgt_focus_require_shared_pfam hgt_focus_allow_both_no_pfam hgt_focus_require_length_ratio; do
  if [[ "${!hgt_focus_flag}" != "0" && "${!hgt_focus_flag}" != "1" ]]; then
    echo "Invalid binary flag value: ${hgt_focus_flag}=${!hgt_focus_flag} (expected 0 or 1)" >&2
    exit 1
  fi
done
for hgt_focus_fraction in hgt_focus_min_shared_pfam_coverage hgt_focus_min_length_ratio; do
  if ! python -c 'import math, sys; c = float(sys.argv[1]); sys.exit(not (math.isfinite(c) and 0 <= c <= 1))' "${!hgt_focus_fraction}"; then
    echo "Invalid ${hgt_focus_fraction}: ${!hgt_focus_fraction} (expected a finite fraction from 0 to 1)" >&2
    exit 1
  fi
done
if ! [[ "${hgt_taxonomy_flow_max_categories}" =~ ^[0-9]+$ ]]; then
  echo "Invalid hgt_taxonomy_flow_max_categories: ${hgt_taxonomy_flow_max_categories}"
  exit 1
fi
if ! [[ "${hgt_transfer_tree_max_edges}" =~ ^[0-9]+$ ]]; then
  echo "Invalid hgt_transfer_tree_max_edges: ${hgt_transfer_tree_max_edges}"
  exit 1
fi
if ! python -c 'import math, sys; a = float(sys.argv[1]); sys.exit(not (math.isfinite(a) and 0 <= a <= 1))' "${hgt_transfer_arrow_alpha}"; then
  echo "Invalid hgt_transfer_arrow_alpha: ${hgt_transfer_arrow_alpha} (expected a finite value from 0 to 1)" >&2
  exit 1
fi
if ! [[ "${hgt_tree_width_mm}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
  echo "Invalid hgt_tree_width_mm: ${hgt_tree_width_mm}"
  exit 1
fi
if ! [[ "${hgt_promoter_bp}" =~ ^[0-9]+$ ]]; then
  echo "Invalid hgt_promoter_bp: ${hgt_promoter_bp}"
  exit 1
fi
if ! [[ "${hgt_fimo_qvalue}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
  echo "Invalid hgt_fimo_qvalue: ${hgt_fimo_qvalue}"
  exit 1
fi
mkdir -p "${dir_hgt}"

resolve_hgt_species_tree() {
  local candidate
  if [[ "${hgt_species_tree}" == "none" ]]; then
    return 1
  fi
  if [[ "${hgt_species_tree}" != "auto" ]]; then
    if [[ -s "${hgt_species_tree}" ]]; then
      printf '%s\n' "${hgt_species_tree}"
      return 0
    fi
    return 1
  fi
  local candidates=(
    "${dir_orthogroup}/parameters/dated_species_tree.pruned.nwk"
    "${dir_orthogroup}/parameters/undated_species_tree.pruned.nwk"
    "${dir_orthogroup}/parameters/dated_species_tree.nwk"
    "${dir_orthogroup}/parameters/undated_species_tree.nwk"
    "${dir_orthogroup}/species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/species_tree_summary/dated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/species_tree_summary/undated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/mcmctree_main/dated_species_tree.nwk"
  )
  for candidate in "${candidates[@]}"; do
    if [[ -s "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

hgt_species_tree_path=""
if ! hgt_species_tree_path=$(resolve_hgt_species_tree); then
  if [[ "${hgt_species_tree}" != "auto" && "${hgt_species_tree}" != "none" ]]; then
    echo "Warning: HGT transfer-tree species tree was not found: ${hgt_species_tree}" >&2
  elif [[ "${hgt_species_tree}" == "auto" ]]; then
    echo "Warning: No species tree was found for the HGT transfer-tree plot; the edge TSV will still be written." >&2
  fi
fi

hgt_majority_ortholog_prefix() {
  local orthogroup_id=$1
  local gene_tsv=$2
  if [[ ! -s "${gene_tsv}" ]]; then
    return 0
  fi
  awk -F $'\t' -v og="${orthogroup_id}" '
      NR==1 {
        for (i=1; i<=NF; i++) {
          if ($i=="orthogroup") og_col=i
          if ($i=="gene_taxon") tax_col=i
        }
        next
      }
      (og_col>0 && tax_col>0 && $og_col==og && $tax_col!="") {
        counts[$tax_col]++
      }
      END {
        max_count=0
        best=""
        for (taxon in counts) {
          if (counts[taxon] > max_count || (counts[taxon] == max_count && taxon < best)) {
            max_count=counts[taxon]
            best=taxon
          }
        }
        gsub(/ /, "_", best)
        if (best != "") {
          print best "_"
        }
      }
    ' "${gene_tsv}"
}

hgt_count_tree_tips() {
  local stat_branch=$1
  awk -F $'\t' '
      NR==1 {
        for (i=1; i<=NF; i++) {
          if ($i=="so_event") so_col=i
          if ($i=="num_leaf") leaf_col=i
        }
        next
      }
      ((so_col>0 && $so_col=="L") || (leaf_col>0 && $leaf_col=="1")) {n++}
      END {print n+0}
    ' "${stat_branch}"
}

hgt_select_alignment_input() {
  local num_tip=$1
  shift
  local candidate=""
  local candidate_n=0
  for candidate in "$@"; do
    candidate_n=$(gg_count_fasta_records "${candidate}")
    if [[ ${candidate_n} -ge ${num_tip} ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  printf '%s\n' "$1"
}

hgt_materialization_root="${dir_hgt_tmp}/materialized"
hgt_materialization_global_lock="${dir_hgt_tmp}/materialized.cleanup.lock"
hgt_materialization_run_dir=""
hgt_materialization_lock_held=0
hgt_materialization_locking_available=0
if command -v flock >/dev/null 2>&1; then
  hgt_materialization_locking_available=1
fi

hgt_cleanup_materialization_run() {
  local target="${hgt_materialization_run_dir:-}"
  if [[ -n "${target}" && ${hgt_materialization_locking_available} -eq 1 ]]; then
    mkdir -p -- "${dir_hgt_tmp}"
    exec 198> "${hgt_materialization_global_lock}"
    flock -x 198
  fi
  if [[ ${hgt_materialization_lock_held:-0} -eq 1 ]]; then
    flock -u 197 2>/dev/null || true
    exec 197>&-
    hgt_materialization_lock_held=0
  fi
  if [[ -z "${target}" ]]; then
    return 0
  fi
  case "${target}" in
    "${hgt_materialization_root}/"*)
      rm -rf -- "${target}"
      rmdir -- "${hgt_materialization_root}" 2>/dev/null || true
      ;;
    *)
      echo "Refusing to remove unexpected HGT materialization run: ${target}" >&2
      return 1
      ;;
  esac
  hgt_materialization_run_dir=""
  if [[ ${hgt_materialization_locking_available} -eq 1 ]]; then
    flock -u 198 2>/dev/null || true
    exec 198>&-
  fi
}

hgt_cleanup_stale_materialization_runs() {
  local candidate=""
  if [[ ! -d "${hgt_materialization_root}" || -L "${hgt_materialization_root}" ]]; then
    return 0
  fi
  for candidate in "${hgt_materialization_root}"/*; do
    [[ -d "${candidate}" && ! -L "${candidate}" ]] || continue
    exec 196> "${candidate}/.run.lock"
    if flock -n -x 196; then
      case "${candidate}" in
        "${hgt_materialization_root}/"*)
          rm -rf -- "${candidate}"
          ;;
      esac
      flock -u 196 2>/dev/null || true
    fi
    exec 196>&-
  done
  rmdir -- "${hgt_materialization_root}" 2>/dev/null || true
}

hgt_prepare_materialization_run() {
  mkdir -p -- "${dir_hgt_tmp}"
  if [[ ${hgt_materialization_locking_available} -eq 0 ]]; then
    mkdir -p "${hgt_materialization_root}"
    hgt_materialization_run_dir="${hgt_materialization_root}/${GG_JOB_ID:-local}_${GG_ARRAY_TASK_ID:-1}_$$"
    mkdir -p "${hgt_materialization_run_dir}"
    return 0
  fi
  exec 198> "${hgt_materialization_global_lock}"
  flock -x 198
  hgt_cleanup_stale_materialization_runs
  mkdir -p "${hgt_materialization_root}"
  hgt_materialization_run_dir="${hgt_materialization_root}/${GG_JOB_ID:-local}_${GG_ARRAY_TASK_ID:-1}_$$"
  mkdir -p "${hgt_materialization_run_dir}"
  exec 197> "${hgt_materialization_run_dir}/.run.lock"
  flock -x 197
  hgt_materialization_lock_held=1
  flock -u 198
  exec 198>&-
}

hgt_cleanup_family_materialization() {
  local target="${1:-}"
  [[ -n "${target}" ]] || return 0
  case "${target}" in
    "${hgt_materialization_run_dir}/"*)
      rm -rf -- "${target}"
      ;;
    *)
      echo "Refusing to remove unexpected HGT family materialization: ${target}" >&2
      return 1
      ;;
  esac
}

hgt_storage_lock_token=""
hgt_plot_runtime=""
hgt_storage_mode="${GG_COMMON_HGT_OUTPUT_STORAGE:-zip}"
case "${hgt_storage_mode}" in
  zip|files|raw) ;;
  *) echo "Invalid GG_COMMON_HGT_OUTPUT_STORAGE=${hgt_storage_mode}" >&2; exit 2 ;;
esac

hgt_cleanup_on_exit() {
  local exit_status=$?
  local cleanup_status=0
  local worker_pid=""
  trap - EXIT
  set +e
  # Every family producer must finish before its files can be verified and packed.
  for worker_pid in "${hgt_plot_pids[@]}"; do
    wait "${worker_pid}" || cleanup_status=1
  done
  hgt_cleanup_materialization_run || cleanup_status=1
  if [[ -n "${hgt_plot_runtime:-}" ]]; then
    rm -rf -- "${hgt_plot_runtime}" || cleanup_status=1
  fi
  if [[ -n "${hgt_storage_lock_token:-}" ]]; then
    if [[ "${hgt_storage_mode}" == zip ]]; then
      python "${gg_support_dir}/directory_output_store.py" pack --kind hgt --root "${dir_hgt}" \
        --producer-lock-token "${hgt_storage_lock_token}" || cleanup_status=1
    fi
    python "${gg_support_dir}/shared_namespace_lock.py" release-exclusive \
      "${hgt_storage_lock_file}" --token "${hgt_storage_lock_token}" || cleanup_status=1
  fi
  [[ ${exit_status} -ne 0 ]] || exit_status=${cleanup_status}
  if ((exit_status == 0)) && [[ -n "${hgt_summary_checkpoint_dir:-}" ]]; then
    hgt_checkpoint complete "${hgt_completion_counts[@]}" || exit_status=$?
  fi
  exit "${exit_status}"
}

hgt_plot_pids=()
hgt_completion_counts=()
trap hgt_cleanup_on_exit EXIT
hgt_storage_lock_file="$(dirname "${dir_hgt}")/.gg_$(basename "${dir_hgt}")_directory_storage.lock"
hgt_storage_lock_token=$(python "${gg_support_dir}/shared_namespace_lock.py" acquire-exclusive \
  "${hgt_storage_lock_file}" --owner-pid "$$") || exit $?
python "${gg_support_dir}/directory_output_store.py" materialize --kind hgt --root "${dir_hgt}" \
  --producer-lock-token "${hgt_storage_lock_token}" || exit $?


contamination_arg=""
if [[ -n "${hgt_contamination_dir}" ]]; then
  if [[ -d "${hgt_contamination_dir}" ]]; then
    contamination_arg="${hgt_contamination_dir}"
  else
    echo "HGT contamination directory was provided but not found: ${hgt_contamination_dir}" >&2
    exit 1
  fi
elif [[ -d "${default_hgt_contamination_dir}" ]]; then
  contamination_arg="${default_hgt_contamination_dir}"
fi

hgt_taxonomy_db_candidate=""
if [[ ${hgt_use_taxonomy_db} -eq 1 ]]; then
  hgt_taxonomy_db_candidate=$(workspace_taxonomy_dbfile "${gg_workspace_dir}")
fi

hgt_checkpoint() {
  [[ -n "${hgt_summary_checkpoint_dir:-}" ]] || return 0
  python "${gg_support_dir}/scoped_summary_progress.py" "${hgt_summary_checkpoint_dir}" "$@" --source "${hgt_summary_checkpoint_source}"
}

hgt_eval_provenance_args=()
gg_artifact_contract_init \
  hgt_eval_provenance_args \
  "hgt_evaluation" \
  "all_gene_families" \
  "${dir_hgt_provenance}/hgt_evaluation.json"
hgt_eval_provenance_args+=(
  --input "gene_family_database=${file_orthogroup_db}"
  --input "hgt_candidate_scorer=${gg_support_dir}/score_hgt_candidates.py"
  --input "scaffold_taxonomy_helper=${gg_support_dir}/scaffold_taxonomy.py"
  --input "species_tree_reader=${gg_support_dir}/hgt_species_tree.py"
  --output "branch_candidates=${file_hgt_branch}"
  --output "gene_candidates=${file_hgt_gene}"
  --output "gene_family_summary=${file_hgt_orthogroup}"
  --parameter "use_taxonomy_db=${hgt_use_taxonomy_db}"
  --parameter "schema_version=4"
)
gg_artifact_add_input_if_present hgt_eval_provenance_args "scaffold_taxonomy" "${gg_workspace_output_dir}/species_scaffold_taxonomy"
gg_artifact_add_input_if_present hgt_eval_provenance_args "species_tree" "${hgt_species_tree_path}"
gg_artifact_add_input_if_present hgt_eval_provenance_args "contamination_tables" "${contamination_arg}"
gg_artifact_add_input_if_present hgt_eval_provenance_args "taxonomy_database" "${hgt_taxonomy_db_candidate}"
gg_artifact_prepare_stage hgt_eval_needs_update run_hgt_eval "${hgt_eval_provenance_args[@]}" || exit $?

if [[ ${run_hgt_eval} -eq 1 && ${hgt_eval_needs_update} -eq 1 ]]; then
  if [[ ! -s "${file_orthogroup_db}" ]]; then
    echo "Skipping HGT evaluation because the orthogroup database was not found: ${file_orthogroup_db}"
  else
    hgt_taxonomy_dbfile=""
    if [[ ${hgt_use_taxonomy_db} -eq 1 ]]; then
      if ensure_ete_taxonomy_db "${gg_workspace_dir}"; then
        hgt_taxonomy_dbfile=$(workspace_taxonomy_dbfile "${gg_workspace_dir}")
        gg_artifact_add_input_if_present hgt_eval_provenance_args "taxonomy_database" "${hgt_taxonomy_dbfile}"
      else
        echo "Warning: Failed to prepare the ETE taxonomy DB. Continuing with best-hit name heuristics only." >&2
      fi
    fi

    python "${gg_support_dir}/score_hgt_candidates.py" \
      --dbpath "${file_orthogroup_db}" \
      --branch_out "${file_hgt_branch}" \
      --gene_out "${file_hgt_gene}" \
      --orthogroup_out "${file_hgt_orthogroup}" \
      --dir_contamination_tsv "${contamination_arg}" \
      --dir_scaffold_taxonomy "${gg_workspace_output_dir}/species_scaffold_taxonomy" \
      --species_tree "${hgt_species_tree_path}" \
      --taxonomy_dbfile "${hgt_taxonomy_dbfile}"
    gg_artifact_record "${hgt_eval_provenance_args[@]}"
  fi
fi

hgt_context_provenance_args=()
gg_artifact_contract_init \
  hgt_context_provenance_args \
  "hgt_transfer_context" \
  "all_gene_families" \
  "${dir_hgt_provenance}/hgt_transfer_context.json"
hgt_context_provenance_args+=(
  --input "branch_candidates=${file_hgt_branch}"
  --input "gene_candidates=${file_hgt_gene}"
  --input "context_summarizer=${gg_support_dir}/summarize_hgt_transfer_context.py"
  --input "scaffold_taxonomy_helper=${gg_support_dir}/scaffold_taxonomy.py"
  --input "species_tree_reader=${gg_support_dir}/hgt_species_tree.py"
  --input-gene-family-store "reconciliations=${dir_orthogroup}"
  --output "transfer_events=${file_hgt_events}"
  --output "transfer_event_genes=${file_hgt_event_genes}"
  --parameter "schema_version=1"
)
gg_artifact_add_input_if_present hgt_context_provenance_args "species_tree" "${hgt_species_tree_path}"
if [[ -n "${hgt_orthogroup_store_selection:-}" ]]; then
  hgt_context_provenance_args+=(--orthogroup-store-selection "${hgt_orthogroup_store_selection}")
  if [[ -n "${hgt_summary_checkpoint_dir:-}" ]]; then
    hgt_context_scope=$(python "${gg_support_dir}/scoped_summary_progress.py" "${hgt_summary_checkpoint_dir}" context_scope) || exit $?
    if [[ "${hgt_context_scope}" == scoped ]]; then hgt_context_provenance_args+=(--parameter hgt_context_inputs=v1); fi
  fi
fi
if [[ ${run_hgt_eval} -eq 1 && -s "${file_hgt_branch}" && -s "${file_hgt_gene}" ]]; then
  if [[ -n "${hgt_retained_context:-}" ]]; then
    python "${gg_support_dir}/scoped_summary_progress.py" verify-context "${hgt_retained_context}" "${hgt_context_provenance_args[@]}" || exit $?
    hgt_context_needs_update=0
  else
    gg_artifact_prepare_stage hgt_context_needs_update run_hgt_eval "${hgt_context_provenance_args[@]}" || exit $?
  fi
  if [[ ${hgt_context_needs_update} -eq 1 ]]; then
    python "${gg_support_dir}/summarize_hgt_transfer_context.py" \
      --branch_tsv "${file_hgt_branch}" \
      --gene_tsv "${file_hgt_gene}" \
      --dir_gene_family "${dir_orthogroup}" \
      --species_tree "${hgt_species_tree_path}" \
      --event_out "${file_hgt_events}" \
      --event_gene_out "${file_hgt_event_genes}"
    gg_artifact_record "${hgt_context_provenance_args[@]}"
  fi
fi

if [[ -n "${hgt_summary_checkpoint_dir:-}" && "${run_hgt_eval}" == 1 ]]; then
  for table in "${file_hgt_branch}" "${file_hgt_gene}" "${file_hgt_orthogroup}" "${file_hgt_events}" "${file_hgt_event_genes}"; do
    if [[ ! -s "${table}" ]]; then echo "Scoped HGT table was not published: ${table}" >&2; exit 1; fi
  done
  hgt_checkpoint tables_ready
fi
hgt_output_readme_run=1
hgt_output_readme_provenance_args=()
gg_artifact_contract_init \
  hgt_output_readme_provenance_args \
  "hgt_output_readme" \
  "all_candidates" \
  "${dir_hgt_provenance}/hgt_output_readme.json"
hgt_output_readme_provenance_args+=(
  --input "branch_candidates=${file_hgt_branch}"
  --input "gene_candidates=${file_hgt_gene}"
  --input "orthogroup_summary=${file_hgt_orthogroup}"
  --input "readme_generator=${gg_support_dir}/write_hgt_output_readme.py"
  --input "table_schema=${gg_support_dir}/score_hgt_candidates.py"
  --input "scaffold_schema=${gg_support_dir}/scaffold_taxonomy.py"
  --input "transfer_context_schema=${gg_support_dir}/summarize_hgt_transfer_context.py"
  --output "readme=${file_hgt_readme}"
  --parameter "schema_version=2"
)
gg_artifact_add_input_if_present hgt_output_readme_provenance_args "transfer_events" "${file_hgt_events}"
gg_artifact_add_input_if_present hgt_output_readme_provenance_args "transfer_event_genes" "${file_hgt_event_genes}"
gg_artifact_prepare_stage \
  hgt_output_readme_needs_update \
  hgt_output_readme_run \
  "${hgt_output_readme_provenance_args[@]}" || exit $?
if [[ ${hgt_output_readme_run} -eq 1 && ${hgt_output_readme_needs_update} -eq 1 ]]; then
  python "${gg_support_dir}/write_hgt_output_readme.py" \
    --output "${file_hgt_readme}" \
    --branch_tsv "${file_hgt_branch}" \
    --gene_tsv "${file_hgt_gene}" \
    --orthogroup_tsv "${file_hgt_orthogroup}" \
    --event_tsv "${file_hgt_events}" \
    --event_gene_tsv "${file_hgt_event_genes}"
  gg_artifact_record "${hgt_output_readme_provenance_args[@]}"
fi

hgt_summary_plot_provenance_args=()
hgt_species_trait_path=""
if [[ "${hgt_species_trait}" == "auto" ]]; then
  if [[ -s "${gg_workspace_input_dir}/species_trait/species_trait.tsv" ]]; then
    hgt_species_trait_path="${gg_workspace_input_dir}/species_trait/species_trait.tsv"
  fi
elif [[ "${hgt_species_trait}" != "none" ]]; then
  if [[ ! -s "${hgt_species_trait}" ]]; then
    echo "Species trait file not found: ${hgt_species_trait}" >&2
    exit 1
  fi
  hgt_species_trait_path="${hgt_species_trait}"
fi
if [[ "${hgt_plot_scope}" == "focused" && -z "${hgt_species_trait_path}" ]]; then
  echo "Focused plot scope requires an explicit or auto-detected species trait table." >&2
  exit 1
fi
gg_artifact_contract_init \
  hgt_summary_plot_provenance_args \
  "hgt_summary_plot" \
  "all_candidates" \
  "${dir_hgt_provenance}/hgt_summary_plot.json"
hgt_summary_plot_provenance_args+=(
  --input "plotter=${gg_support_dir}/plot_hgt_summary.py"
  --input "species_tree_reader=${gg_support_dir}/hgt_species_tree.py"
  --input "taxonomy_resolver=${gg_support_dir}/score_hgt_candidates.py"
  --input "branch_candidates=${file_hgt_branch}"
  --input "gene_candidates=${file_hgt_gene}"
  --output "branch_overview=${file_hgt_overview_pdf}"
  --output "taxonomy_flow=${file_hgt_taxonomy_flow_pdf}"
  --output "transfer_tree=${file_hgt_transfer_tree_pdf}"
  --output "transfer_edges=${file_hgt_transfer_edges}"
  --parameter "use_taxonomy_db=${hgt_use_taxonomy_db}"
  --parameter "taxonomy_flow_rank=${hgt_taxonomy_flow_rank}"
  --parameter "taxonomy_flow_max_categories=${hgt_taxonomy_flow_max_categories}"
  --parameter "transfer_tree_max_edges=${hgt_transfer_tree_max_edges}"
  --parameter "transfer_arrow_alpha=${hgt_transfer_arrow_alpha}"
)
gg_artifact_add_input_if_present hgt_summary_plot_provenance_args "taxonomy_database" "${hgt_taxonomy_db_candidate}"
gg_artifact_add_input_if_present hgt_summary_plot_provenance_args "species_tree" "${hgt_species_tree_path}"
gg_artifact_add_input_if_present hgt_summary_plot_provenance_args "species_trait" "${hgt_species_trait_path}"
gg_artifact_add_input_if_present hgt_summary_plot_provenance_args "transfer_events" "${file_hgt_events}"
if [[ -n "${hgt_species_trait_path}" ]]; then
  gg_artifact_add_input_if_present hgt_summary_plot_provenance_args "species_trait_schema" "${hgt_species_trait_path}.schema.json"
  gg_artifact_add_input_if_present hgt_summary_plot_provenance_args "species_trait_metadata" "${hgt_species_trait_path}.metadata.json"
  hgt_summary_plot_provenance_args+=(--input "trait_contract=${gg_support_dir}/species_trait_contract.py" --input "trait_schema=${gg_support_dir}/species_trait_schema.py")
fi
run_hgt_global_plot="${run_hgt_plot}"
[[ "${hgt_plot_scope}" != "focused" ]] || run_hgt_global_plot=0
gg_artifact_prepare_stage hgt_summary_plot_needs_update run_hgt_global_plot "${hgt_summary_plot_provenance_args[@]}" || exit $?

if [[ ${run_hgt_global_plot} -eq 1 && ${hgt_summary_plot_needs_update} -eq 1 ]]; then
  if [[ ! -s "${file_hgt_branch}" || ! -s "${file_hgt_gene}" ]]; then
    echo "Skipping HGT summary plotting because candidate tables were not found: ${file_hgt_branch}, ${file_hgt_gene}"
  else
    mkdir -p "${dir_hgt_plot}"
    hgt_taxonomy_dbfile=""
    if [[ ${hgt_use_taxonomy_db} -eq 1 ]] && ensure_ete_taxonomy_db "${gg_workspace_dir}"; then
      hgt_taxonomy_dbfile=$(workspace_taxonomy_dbfile "${gg_workspace_dir}")
      gg_artifact_add_input_if_present hgt_summary_plot_provenance_args "taxonomy_database" "${hgt_taxonomy_dbfile}"
    fi
    hgt_transfer_plot_args=()
    if [[ -s "${file_hgt_events}" ]]; then
      hgt_transfer_plot_args+=(--transfer_event_tsv "${file_hgt_events}")
    fi
    python "${gg_support_dir}/plot_hgt_summary.py" \
      --branch_tsv "${file_hgt_branch}" \
      --gene_tsv "${file_hgt_gene}" \
      --overview_pdf "${file_hgt_overview_pdf}" \
      --taxonomy_flow_pdf "${file_hgt_taxonomy_flow_pdf}" \
      --taxonomy_dbfile "${hgt_taxonomy_dbfile}" \
      --flow_rank "${hgt_taxonomy_flow_rank}" \
      --flow_max_categories "${hgt_taxonomy_flow_max_categories}" \
      --transfer_tree_pdf "${file_hgt_transfer_tree_pdf}" \
      --transfer_edges_tsv "${file_hgt_transfer_edges}" \
      --species_tree "${hgt_species_tree_path}" \
      --species_trait "${hgt_species_trait_path}" \
      --transfer_tree_max_edges "${hgt_transfer_tree_max_edges}" \
      --transfer_arrow_alpha "${hgt_transfer_arrow_alpha}" \
      "${hgt_transfer_plot_args[@]}"
    gg_artifact_record "${hgt_summary_plot_provenance_args[@]}"
  fi
fi

# Apply query-Pfam once to the shared input cohort before category-1 trait selection.
if [[ ${run_hgt_focus} -eq 1 && -n "${hgt_species_trait_path}" ]]; then
  hgt_focus_query_taxonomy_path=""
  if [[ -f "${hgt_taxonomy_db_candidate}" ]]; then
    hgt_focus_query_taxonomy_path="${hgt_taxonomy_db_candidate}"
  fi
  hgt_focus_events="${file_hgt_events}"
  hgt_focus_links="${file_hgt_event_genes}"
  [[ "${hgt_focus_event_tsv}" == "auto" ]] || hgt_focus_events="${hgt_focus_event_tsv}"
  [[ "${hgt_focus_event_gene_tsv}" == "auto" ]] || hgt_focus_links="${hgt_focus_event_gene_tsv}"
  if [[ ! -s "${hgt_focus_events}" || ! -s "${hgt_focus_links}" || -z "${hgt_species_tree_path}" ]]; then
    if [[ "${hgt_plot_scope}" == "focused" ]]; then
      echo "Focused plot scope requires event context tables and the analysis species tree." >&2
      exit 1
    fi
    if [[ "${hgt_focus_event_tsv}" != "auto" || "${hgt_focus_event_gene_tsv}" != "auto" ]]; then
      echo "Trait-focused HGT results require the supplied event tables and analysis species tree." >&2
      exit 1
    fi
    echo "Skipping trait-focused HGT results: event context tables or analysis species tree unavailable."
  else
    hgt_focus_uniprot_fasta=""
    for hgt_focus_reference in "${gg_workspace_downloads_dir}/uniprot_sprot/uniprot_sprot.pep" "/usr/local/db/uniprot_sprot.pep"; do
      if [[ -s "${hgt_focus_reference}" ]]; then
        hgt_focus_uniprot_fasta="${hgt_focus_reference}"
        break
      fi
    done
    hgt_focus_provenance_args=()
    hgt_focus_taxonomy_path="${hgt_focus_species_taxonomy}"
    if [[ "${hgt_focus_taxonomy_path}" == "auto" ]]; then
      hgt_focus_taxonomy_path="${gg_workspace_output_dir}/species_taxonomy/species_taxonomy.tsv"
    fi
    if [[ "${hgt_focus_direction_filter}" != "off" && "${hgt_focus_direction_filter}" != "any" && "${hgt_focus_direction_filter}" != "custom" && ! -s "${hgt_focus_taxonomy_path}" ]]; then
      echo "Focused species-branch direction filtering requires existing species taxonomy: ${hgt_focus_taxonomy_path}" >&2
      exit 1
    fi
    gg_artifact_contract_init hgt_focus_provenance_args "hgt_trait_focus" "all_category1_targets" \
      "${dir_hgt_provenance}/hgt_trait_focus.json"
    hgt_focus_provenance_args+=(
      --input "events=${hgt_focus_events}"
      --input "event_genes=${hgt_focus_links}"
      --input "species_tree=${hgt_species_tree_path}"
      --input "species_trait=${hgt_species_trait_path}"
      --input "focus_helper=${gg_support_dir}/focus_hgt_traits.py"
      --input "direction_helper=${gg_support_dir}/focus_hgt_direction.py"
      --input "origin_review_helper=${gg_support_dir}/focus_hgt_origin.py"
      --input "pfam_filter=${gg_support_dir}/focus_hgt_pfam.py"
      --input "pfam_background_profile=${gg_support_dir}/focus_hgt_gene_trees.py"
      --input "family_store=${gg_support_dir}/gene_family_output_store.py"
      --input "plotter=${gg_support_dir}/plot_hgt_summary.py"
      --input "species_tree_reader=${gg_support_dir}/hgt_species_tree.py"
      --input "trait_contract=${gg_support_dir}/species_trait_contract.py"
      --input "trait_schema=${gg_support_dir}/species_trait_schema.py"
      --output "result_bundle=${dir_hgt_trait_focus}"
      --parameter "schema_version=1"
      --parameter "plots=${run_hgt_plot}"
      --parameter "plot_scope=${hgt_plot_scope}"
      --parameter "transfer_arrow_alpha=${hgt_transfer_arrow_alpha}"
      --parameter "require_shared_pfam=${hgt_focus_require_shared_pfam}"
      --parameter "allow_both_no_pfam=${hgt_focus_allow_both_no_pfam}"
      --parameter "min_shared_pfam_coverage=${hgt_focus_min_shared_pfam_coverage}"
      --parameter "require_length_ratio=${hgt_focus_require_length_ratio}"
      --parameter "min_length_ratio=${hgt_focus_min_length_ratio}"
      --parameter "direction_filter=${hgt_focus_direction_filter}"
    )
    if [[ "${hgt_focus_direction_filter}" == "custom" ]]; then
      if [[ -z "${hgt_focus_direction_rules}" ]]; then
        echo "Custom direction filtering requires direction_rules." >&2
        exit 1
      fi
      hgt_focus_provenance_args+=(--input "direction_rules=${hgt_focus_direction_rules}")
    fi
    if [[ "${hgt_focus_direction_filter}" != "off" && "${hgt_focus_direction_filter}" != "any" && -s "${hgt_focus_taxonomy_path}" ]]; then
      hgt_focus_provenance_args+=(--input "direction_species_taxonomy=${hgt_focus_taxonomy_path}")
    else
      gg_artifact_add_input_if_present hgt_focus_provenance_args "origin_species_taxonomy" "${hgt_focus_taxonomy_path}"
    fi
    gg_artifact_add_input_if_present hgt_focus_provenance_args "context_mmseqs2_classifications" "${gg_workspace_output_dir}/species_cds_mmseqs2taxonomy"
    gg_artifact_add_input_if_present hgt_focus_provenance_args "context_gene_host_labels" "${gg_workspace_output_dir}/species_scaffold_taxonomy"
    if [[ ${hgt_focus_require_shared_pfam} -eq 1 || ${hgt_focus_require_length_ratio} -eq 1 ]]; then
      hgt_focus_provenance_args+=(
        --input-gene-family-subdir "pfam_query_hits=${dir_orthogroup}::rpsblast"
      )
    fi
    if [[ ${run_hgt_plot} -eq 1 ]]; then
      hgt_focus_provenance_args+=(
        --input "gene_tree_focus_helper=${gg_support_dir}/focus_hgt_gene_trees.py"
        --input "gene_tree_plot_legend=${gg_support_dir}/hgt_tree_plot_legend.md"
        --input "gene_tree_config=${gg_support_dir}/gene_tree_plot_config.py"
        --input "gene_context_annotations=${gg_support_dir}/focus_hgt_context_annotations.py"
        --input "uniprot_name_reader=${gg_support_dir}/reformat_uniprot_diamond.py"
        --input "gene_context_taxonomy_schema=${gg_support_dir}/scaffold_taxonomy.py"
        --input "gene_context=${gg_support_dir}/focus_hgt_context.py"
        --input "focused_figures=${gg_support_dir}/focus_hgt_figures.py"
        --input "gene_tree_plotter=${gg_support_dir}/stat_branch2tree_plot.r"
        --input "gene_tree_renderer=${gg_support_dir}/treevis"
        --input-gene-family-subdir "gene_tree_stats=${dir_orthogroup}::stat_branch"
      )
      for hgt_focus_subdir in artifact_provenance synteny rpsblast clipkit orthogroup_extraction_fasta maxalign mafft cds_fasta protein_fasta dated_tree fimo meme promoter_fasta; do
        hgt_focus_provenance_args+=(--input-gene-family-subdir "focus_${hgt_focus_subdir}=${dir_orthogroup}::${hgt_focus_subdir}")
      done
      gg_artifact_add_input_if_present hgt_focus_provenance_args "context_uniprot_fasta" "${hgt_focus_uniprot_fasta}"
      gg_artifact_add_input_if_present hgt_focus_provenance_args "gff_coordinates" "${gg_workspace_output_dir}/species_gff_info"
      gg_artifact_add_input_if_present hgt_focus_provenance_args "context_query_lineage_database" "${hgt_taxonomy_db_candidate}"
      if [[ -n "${hgt_focus_context_annotations_tsv}" ]]; then
        hgt_focus_provenance_args+=(--input "context_annotations=${hgt_focus_context_annotations_tsv}")
      fi
      gg_artifact_add_input_if_present hgt_focus_provenance_args "filtering_audit" "${hgt_focus_filter_audit_tsv}"
    fi
    if [[ -n "${hgt_focus_nonself_taxonomy_tsv}" ]]; then
      hgt_focus_provenance_args+=(
        --input "context_nonself_taxonomy=${hgt_focus_nonself_taxonomy_tsv}"
        --input "context_nonself_taxonomy_helper=${gg_support_dir}/focus_hgt_nonself_taxonomy.py"
      )
    fi
    gg_artifact_add_input_if_present hgt_focus_provenance_args "trait_schema_input" "${hgt_species_trait_path}.schema.json"
    gg_artifact_add_input_if_present hgt_focus_provenance_args "trait_metadata" "${hgt_species_trait_path}.metadata.json"
    gg_artifact_prepare_stage hgt_focus_needs_update run_hgt_focus "${hgt_focus_provenance_args[@]}" || exit $?
    if [[ ${hgt_focus_needs_update} -eq 1 ]]; then
      hgt_focus_existing_taxonomy="${hgt_focus_taxonomy_path}"
      [[ -f "${hgt_focus_existing_taxonomy}" ]] || hgt_focus_existing_taxonomy=""
      python "${gg_support_dir}/focus_hgt_traits.py" \
        --event_tsv "${hgt_focus_events}" --event_gene_tsv "${hgt_focus_links}" \
        --species_tree "${hgt_species_tree_path}" --species_trait "${hgt_species_trait_path}" \
        --output_dir "${dir_hgt_trait_focus}" --plots "${run_hgt_plot}" \
        --gene_family_root "${dir_orthogroup}" \
        --gff_info_root "${gg_workspace_output_dir}/species_gff_info" \
        --filter_audit_tsv "${hgt_focus_filter_audit_tsv}" \
        --context_annotations_tsv "${hgt_focus_context_annotations_tsv}" \
        --nonself_taxonomy_tsv "${hgt_focus_nonself_taxonomy_tsv}" \
        --uniprot_fasta "${hgt_focus_uniprot_fasta}" \
        --mmseqs2_taxonomy_dir "${gg_workspace_output_dir}/species_cds_mmseqs2taxonomy" \
        --scaffold_taxonomy_dir "${gg_workspace_output_dir}/species_scaffold_taxonomy" \
        --taxonomy_dbfile "${hgt_focus_query_taxonomy_path}" \
        --require_shared_pfam "${hgt_focus_require_shared_pfam}" \
        --allow_both_no_pfam "${hgt_focus_allow_both_no_pfam}" \
        --min_shared_pfam_coverage "${hgt_focus_min_shared_pfam_coverage}" \
        --require_length_ratio "${hgt_focus_require_length_ratio}" \
        --min_length_ratio "${hgt_focus_min_length_ratio}" \
        --direction_filter "${hgt_focus_direction_filter}" \
        --direction_rules "${hgt_focus_direction_rules}" \
        --species_taxonomy "${hgt_focus_existing_taxonomy}" \
        --transfer_arrow_alpha "${hgt_transfer_arrow_alpha}"
      gg_artifact_record "${hgt_focus_provenance_args[@]}"
    fi
  fi
fi

hgt_materialize_plot_inputs() {
  local -a materialize_args
  materialize_args=(
    materialize-family
    --root "${dir_orthogroup}"
    --mode "${hgt_gene_family_mode}"
    --family-id "${og_id}"
    --destination-root "${dir_hgt_materialized}"
    --subdirs "stat_branch,synteny,rpsblast,clipkit,orthogroup_extraction_fasta,maxalign,mafft,protein_fasta,cds_fasta,dated_tree,fimo,meme"
  )
  if [[ "${hgt_gene_family_mode}" == "query2family" ]]; then
    materialize_args+=(--query-dir "${gg_workspace_input_dir}/query_gene")
  fi
  python "${gg_support_dir}/gene_family_output_store.py" "${materialize_args[@]}"
}

# Stage only families whose provenance requests a new plot.
hgt_plot_family() (
  local og_id=$1
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  [[ -z "${og_id}" ]] && return 0
  file_hgt_stat_branch="${dir_hgt_tree_input}/${og_id}_hgt_stat.branch.tsv"
  file_hgt_tree_plot="${dir_hgt_tree_plot}/${og_id}_hgt_tree_plot.pdf"
  file_hgt_tree_manifest="${dir_hgt_provenance}/${og_id}.hgt_tree_plot.json"
  hgt_tree_plot_run="${run_hgt_plot}"
  if [[ ${hgt_tree_plot_run} -ne 1 \
    && ! -e "${file_hgt_stat_branch}" \
    && ! -e "${file_hgt_tree_plot}" \
    && ! -e "${file_hgt_tree_manifest}" ]]; then
    return 0
  fi

  if [[ -z "${hgt_materialization_run_dir}" ]]; then
    mkdir -p "${dir_hgt_tree_plot}" "${dir_hgt_tree_input}" "${dir_hgt_tmp}"
    hgt_prepare_materialization_run
  fi
  dir_og_input_root="${dir_orthogroup}"
  dir_hgt_materialized="${hgt_materialization_run_dir}/${og_id}"
  mkdir -p "${dir_hgt_materialized}/render"
  trap 'hgt_cleanup_family_materialization "${hgt_current_materialized:-}"' EXIT
  hgt_current_materialized="${dir_hgt_materialized}"
  hgt_uses_gene_family_store=0
  hgt_deferred_inputs=0
  if [[ -d "${dir_orthogroup}/.gg_store" || -d "${dir_orthogroup}/.gg_archives" ]]; then
    hgt_uses_gene_family_store=1
    hgt_current_materialized="${dir_hgt_materialized}"
    # A render resume can check a completed plot against the logical store first.
    if [[ -z "${hgt_retained_context:-}" || ! -s "${file_hgt_tree_manifest}" ]]; then
      if ! hgt_materialize_plot_inputs; then
        echo "Skipping HGT tree plot for ${og_id}: failed to materialize ZIP-backed inputs." >&2
        if [[ -n "${hgt_summary_checkpoint_dir:-}" && "${run_hgt_plot}" == 1 ]]; then return 1; fi
        return 0
      fi
    else
      hgt_deferred_inputs=1
    fi
    dir_og_input_root="${dir_hgt_materialized}"
  fi
  file_og_stat_branch="${dir_og_input_root}/stat_branch/${og_id}_stat.branch.tsv"
  file_og_synteny="${dir_og_input_root}/synteny/${og_id}_synteny.tsv"
  file_og_rpsblast="${dir_og_input_root}/rpsblast/${og_id}_rpsblast.tsv"
  file_og_clipkit="${dir_og_input_root}/clipkit/${og_id}_cds.clipkit.fa.gz"
  file_og_orthogroup_extraction_fasta="${dir_og_input_root}/orthogroup_extraction_fasta/${og_id}_orthogroup_extraction.fa.gz"
  file_og_maxalign="${dir_og_input_root}/maxalign/${og_id}_cds.maxalign.fa.gz"
  file_og_mafft="${dir_og_input_root}/mafft/${og_id}_cds.aln.fa.gz"
  file_og_pep_fasta="${dir_og_input_root}/protein_fasta/${og_id}_pep.fa.gz"
  file_og_cds_fasta="${dir_og_input_root}/cds_fasta/${og_id}_cds.fa.gz"
  file_og_dated_tree="${dir_og_input_root}/dated_tree/${og_id}_dated.nwk"
  file_og_fimo="${dir_og_input_root}/fimo/${og_id}_fimo.tsv"
  file_og_meme="${dir_og_input_root}/meme/${og_id}_meme.xml"
  if [[ "${hgt_deferred_inputs}" == 0 && ! -s "${file_og_stat_branch}" ]]; then
    echo "Skipping HGT tree plot for ${og_id}: stat_branch not found (${file_og_stat_branch})"
    hgt_cleanup_family_materialization "${hgt_current_materialized}"
    hgt_current_materialized=""
    if [[ -n "${hgt_summary_checkpoint_dir:-}" && "${run_hgt_plot}" == 1 ]]; then return 1; fi
    return 0
  fi

  hgt_tree_plot_provenance_args=()
  gg_artifact_contract_init \
    hgt_tree_plot_provenance_args \
    "hgt_tree_plot" \
    "${og_id}" \
    "${file_hgt_tree_manifest}"
  hgt_tree_plot_provenance_args+=(
    --input "branch_candidates=${file_hgt_branch}"
    --input "gene_candidates=${file_hgt_gene}"
    --output "annotated_stat_branch=${file_hgt_stat_branch}"
    --output "tree_plot=${file_hgt_tree_plot}"
    --input "tree_plot_driver=${gg_support_dir}/stat_branch2tree_plot.r"
    --input "tree_plot_package=${gg_support_dir}/treevis"
    --parameter "column_layout=physical-mm-v2-compact-legends"
    --parameter "tree_width_mm=${hgt_tree_width_mm}"
    --parameter "promoter_bp=${hgt_promoter_bp}"
    --parameter "fimo_qvalue=${hgt_fimo_qvalue}"
  )
  hgt_family_input_specs=(
    "stat_branch|stat_branch|${og_id}_stat.branch.tsv|${file_og_stat_branch}"
    "synteny|synteny|${og_id}_synteny.tsv|${file_og_synteny}"
    "rpsblast|rpsblast|${og_id}_rpsblast.tsv|${file_og_rpsblast}"
    "clipkit_alignment|clipkit|${og_id}_cds.clipkit.fa.gz|${file_og_clipkit}"
    "extracted_alignment|orthogroup_extraction_fasta|${og_id}_orthogroup_extraction.fa.gz|${file_og_orthogroup_extraction_fasta}"
    "maxalign_alignment|maxalign|${og_id}_cds.maxalign.fa.gz|${file_og_maxalign}"
    "mafft_alignment|mafft|${og_id}_cds.aln.fa.gz|${file_og_mafft}"
    "protein_fasta|protein_fasta|${og_id}_pep.fa.gz|${file_og_pep_fasta}"
    "cds_fasta|cds_fasta|${og_id}_cds.fa.gz|${file_og_cds_fasta}"
    "dated_tree|dated_tree|${og_id}_dated.nwk|${file_og_dated_tree}"
    "fimo|fimo|${og_id}_fimo.tsv|${file_og_fimo}"
    "meme|meme|${og_id}_meme.xml|${file_og_meme}"
  )
  if [[ ${hgt_deferred_inputs} == 1 ]]; then
    hgt_present_inputs=$(python "${gg_support_dir}/scoped_summary_progress.py" plot-members \
      "${dir_orthogroup}" "${og_id}" "${hgt_family_input_specs[@]}") || return $?
  fi
  for hgt_family_input_spec in "${hgt_family_input_specs[@]}"; do
    IFS='|' read -r hgt_input_label hgt_input_subdir hgt_input_name hgt_input_path <<< "${hgt_family_input_spec}"
    if [[ ${hgt_deferred_inputs} == 1 ]]; then
      [[ " ${hgt_present_inputs} " == *" ${hgt_input_label} "* ]] || continue
    else
      [[ -e "${hgt_input_path}" ]] || continue
    fi
    if [[ ${hgt_uses_gene_family_store} -eq 1 ]]; then
      hgt_tree_plot_provenance_args+=(
        --input-gene-family-artifact
        "${hgt_input_label}=${dir_orthogroup}::${hgt_input_subdir}::${hgt_input_name}"
      )
    else
      hgt_tree_plot_provenance_args+=(--input "${hgt_input_label}=${hgt_input_path}")
    fi
  done
  gg_artifact_prepare_stage \
    hgt_tree_plot_needs_update \
    hgt_tree_plot_run \
    "${hgt_tree_plot_provenance_args[@]}" || exit $?
  if [[ ${hgt_tree_plot_run} -ne 1 || ${hgt_tree_plot_needs_update} -ne 1 ]]; then
    if [[ ${hgt_deferred_inputs} == 1 ]]; then echo "Reused HGT plot for ${og_id} without extracting family inputs."; fi
    hgt_cleanup_family_materialization "${hgt_current_materialized}"
    hgt_current_materialized=""
    return 0
  fi

  if [[ ${hgt_deferred_inputs} == 1 ]]; then
    hgt_materialize_plot_inputs || return $?
    [[ -s "${file_og_stat_branch}" ]] || { echo "Missing branch statistics for ${og_id}" >&2; return 1; }
  fi
  if [[ ! -f "${hgt_plot_runtime}/ready" && ! -f "${hgt_plot_runtime}/missing-ggimage" ]]; then
    python "${gg_support_dir}/hgt_plot_inputs.py" --database "${hgt_candidate_index}" \
      --branch-tsv "${file_hgt_branch}" --gene-tsv "${file_hgt_gene}" \
      --render-runtime "${hgt_plot_runtime}" "${hgt_install_args[@]}"
  fi
  if [[ -f "${hgt_plot_runtime}/missing-ggimage" ]]; then
    hgt_cleanup_family_materialization "${hgt_current_materialized}"
    hgt_current_materialized=""
    if [[ -n "${hgt_summary_checkpoint_dir:-}" && "${run_hgt_plot}" == 1 ]]; then return 1; fi
    return 0
  fi

  staged_stat="${dir_hgt_materialized}/render/${og_id}_hgt_stat.branch.tsv"
  python "${gg_support_dir}/annotate_hgt_tree_plot.py" \
    --stat_branch "${file_og_stat_branch}" \
    --branch_tsv "${file_hgt_branch}" \
    --gene_tsv "${file_hgt_gene}" \
    --orthogroup "${og_id}" \
    --candidate_index "${hgt_candidate_index}" \
    --ortholog_prefix_out "${dir_hgt_materialized}/ortholog-prefix.txt" \
    --outfile "${staged_stat}"
  ortholog_prefix=$(cat "${dir_hgt_materialized}/ortholog-prefix.txt")
  [[ -n "${ortholog_prefix}" ]] || ortholog_prefix="HGT_UNRESOLVED_"

  num_tip_treeplot=$(hgt_count_tree_tips "${staged_stat}")
  panel_trimmed_aln=$(hgt_select_alignment_input "${num_tip_treeplot}" \
    "${file_og_clipkit}" \
    "${file_og_orthogroup_extraction_fasta}" \
    "${file_og_maxalign}" \
    "${file_og_mafft}" \
    "${file_og_pep_fasta}" \
    "${file_og_cds_fasta}")
  panel_untrimmed_aln=$(hgt_select_alignment_input "${num_tip_treeplot}" \
    "${file_og_orthogroup_extraction_fasta}" \
    "${file_og_mafft}" \
    "${file_og_pep_fasta}" \
    "${file_og_cds_fasta}")

  printf '%s\0' \
      --stat_branch="${staged_stat}" \
      --max_delta_intron_present="-0.5" \
      --panel_widths_mm="tree:${hgt_tree_width_mm}" \
      --panel1="tree,bl_rooted,support_unrooted,species,L" \
      --panel2="heatmap,no,abs,_,expression_,Expression" \
      --panel3="pointplot,no,rel,_,expression_" \
      --panel4="heatmap,no,colrel,_,hgt_,HGT evidence (column max=1)" \
      --panel5="cluster_membership,100000" \
      --panel6="synteny,${file_og_synteny},5" \
      --panel7="tiplabel" \
      --panel8="categorical,besthit_lca_rank_display,Hit LCA,-" \
      --panel9="signal_peptide" \
      --panel10="transmembrane_domain" \
      --panel11="intron_number" \
      --panel12="domain,${file_og_rpsblast}" \
      --panel13="alignment,${panel_trimmed_aln},${panel_untrimmed_aln}" \
      --panel14="fimo,${hgt_promoter_bp},${hgt_fimo_qvalue}" \
      --panel15="meme,${file_og_meme}" \
      --panel16="ortholog,${ortholog_prefix},${file_og_dated_tree}" \
      --show_branch_id="yes" \
      --event_method="generax" \
      --species_color_table="PLACEHOLDER" \
      --pie_chart_value_transformation="identity" \
      --long_branch_display="auto" \
      --long_branch_ref_quantile="0.95" \
      --long_branch_detect_ratio="5" \
      --long_branch_cap_ratio="2.5" \
      --long_branch_tail_shrink="0.02" \
      --long_branch_max_fraction="0.1" > "${dir_hgt_materialized}/render/args"
  printf '%s\0' "${hgt_tree_plot_provenance_args[@]}" > "${dir_hgt_materialized}/render/provenance"
  # Leave inputs in this private run until the worker publishes the family's PDF.
  hgt_current_materialized=""
)

hgt_plot_worker_limit() {
  local requested=${hgt_plot_workers:-auto}
  local cpus=${GG_TASK_CPUS:-1}
  local memory=${GG_MEM_TOOL_GB:-8}
  if ! [[ ${cpus} =~ ^[1-9][0-9]*$ && ${memory} =~ ^[1-9][0-9]*$ ]]; then
    echo "Invalid HGT CPU/memory allocation" >&2
    return 1
  fi
  local limit=$((memory / 8))
  ((limit > 0)) || limit=1
  ((limit <= cpus)) || limit=${cpus}
  if [[ ${requested} != auto ]]; then
    if ! [[ ${requested} =~ ^[1-9][0-9]*$ ]] || ((requested > limit)); then
      echo "hgt_plot_workers exceeds allocated CPUs or 8-GiB-per-worker budget: ${requested} > ${limit}" >&2
      return 1
    fi
    limit=${requested}
  fi
  printf '%s\n' "${limit}"
}

# Prepare at most four families per worker. A single pending redraw still uses
# its normal R command, including when the other families in the batch are current.
hgt_plot_batch() (
  set -e
  local family render_dir staged_stat arg completed=0 failed=0
  local -a pending=() args=() contract=()
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  trap 'printf "%s\n" "${completed}" > "${hgt_plot_runtime}/done.${hgt_offset}"' EXIT
  for family in "$@"; do
    hgt_plot_family "${family}"
    render_dir="${hgt_materialization_run_dir}/${family}/render"
    if [[ -s "${render_dir}/provenance" ]]; then
      pending+=("${render_dir}")
    else
      completed=$((completed + 1))
    fi
  done
  if ((${#pending[@]} == 0)); then return 0; fi
  if ((${#pending[@]} == 1)); then
    render_dir=${pending[0]}
    while IFS= read -r -d '' arg; do args+=("${arg}"); done < "${render_dir}/args"
    (cd "${render_dir}" && Rscript "${gg_support_dir}/stat_branch2tree_plot.r" "${args[@]}")
  else
    python "${gg_support_dir}/hgt_render_batch.py" "${pending[@]}"
  fi
  for render_dir in "${pending[@]}"; do
    family=${render_dir%/render}
    family=${family##*/}
    staged_stat="${render_dir}/${family}_hgt_stat.branch.tsv"
    if [[ -s "${staged_stat}" && -s "${render_dir}/stat_branch2tree_plot.pdf" ]]; then
      mv_out "${staged_stat}" "${dir_hgt_tree_input}/${family}_hgt_stat.branch.tsv"
      mv_out "${render_dir}/stat_branch2tree_plot.pdf" "${dir_hgt_tree_plot}/${family}_hgt_tree_plot.pdf"
      contract=()
      while IFS= read -r -d '' arg; do contract+=("${arg}"); done < "${render_dir}/provenance"
      gg_artifact_record "${contract[@]}"
      completed=$((completed + 1))
    else
      echo "Incomplete HGT plot or annotated table for ${family}." >&2
      failed=1
    fi
    hgt_cleanup_family_materialization "${render_dir%/render}"
  done
  return "${failed}"
)

hgt_finish_plot_worker() {
  local pid=$1 count
  local receipt="${hgt_plot_runtime}/done.${hgt_plot_offsets[pid]}"
  wait "${pid}" || hgt_plot_failed=1
  if [[ -f "${receipt}" ]] && read -r count < "${receipt}" && [[ ${count} =~ ^[0-9]+$ ]]; then
    hgt_plot_done=$((hgt_plot_done + count))
    rm -f -- "${receipt}"
  else
    hgt_plot_failed=1
  fi
  unset 'hgt_plot_offsets[pid]'
}

# Poll only owned workers; reap every launched child before cleanup or failure.
# Unlike FIFO waiting, a slow first family cannot leave other slots idle.
hgt_reap_plot_workers() {
  local pid
  local active=()
  for pid in "${hgt_plot_pids[@]}"; do
    if kill -0 "${pid}" 2>/dev/null; then
      active+=("${pid}")
    else
      hgt_finish_plot_worker "${pid}"
    fi
  done
  hgt_plot_pids=("${active[@]}")
  if [[ -n "${hgt_summary_checkpoint_dir:-}" && "${run_hgt_plot}" == 1 ]] && ((SECONDS - hgt_checkpoint_at >= 30)); then
    hgt_checkpoint rendering --total "${#hgt_orthogroups[@]}" --done "${hgt_plot_done}"
    hgt_checkpoint_at=${SECONDS}
  fi
}

if [[ "${hgt_plot_scope}" == "all" && -s "${file_hgt_branch}" && -s "${file_hgt_gene}" &&
      ( "${run_hgt_plot}" == 1 || -z "${hgt_summary_checkpoint_dir:-}" ) ]]; then
  hgt_orthogroups=()
  while IFS= read -r og_id; do
    [[ -z "${og_id}" ]] && continue
    hgt_orthogroups+=("${og_id}")
  done < <(
    awk -F $'\t' '
        NR==1 {
          for (i=1; i<=NF; i++) {
            if ($i=="orthogroup") col=i
          }
          next
        }
        (col>0 && $col!="") {seen[$col]=1}
        END {
          for (k in seen) print k
        }
      ' "${file_hgt_branch}" | sort
  )

  hgt_plot_limit=$(hgt_plot_worker_limit)
  echo "HGT tree plots: families=${#hgt_orthogroups[@]}, workers=${hgt_plot_limit}, memory_per_worker_gib=8"
  hgt_candidate_index="${dir_hgt_tmp}/candidate-inputs.sqlite3"
  mkdir -p "${dir_hgt_tree_plot}" "${dir_hgt_tree_input}" "${dir_hgt_tmp}"
  hgt_prepare_materialization_run
  hgt_plot_runtime=$(mktemp -d "${TMPDIR:-/tmp}/gg-hgt-plot.XXXXXXXX")
  hgt_install_args=()
  if [[ ${run_hgt_plot} -eq 1 ]]; then
    export GG_TREEVIS_LIBRARY="${hgt_plot_runtime}"
    hgt_install_args+=(--install-treevis)
  fi
  hgt_plot_pids=()
  hgt_plot_failed=0
  hgt_plot_done=0
  hgt_checkpoint_at=${SECONDS}
  if [[ "${run_hgt_plot}" == 1 ]]; then hgt_checkpoint rendering --total "${#hgt_orthogroups[@]}"; fi
  hgt_plot_offsets=()
  hgt_family_count=${#hgt_orthogroups[@]}
  hgt_batches=$(((hgt_family_count + 3) / 4))
  ((hgt_batches >= hgt_plot_limit)) || hgt_batches=${hgt_plot_limit}
  hgt_offset=0
  for ((i=0; hgt_offset<hgt_family_count; ++i)); do
    hgt_batch_size=$((hgt_family_count / hgt_batches + (i < hgt_family_count % hgt_batches)))
    while ((${#hgt_plot_pids[@]} >= hgt_plot_limit)); do
      hgt_reap_plot_workers
      ((hgt_plot_failed == 0)) || break
      ((${#hgt_plot_pids[@]} < hgt_plot_limit)) || sleep 0.1
    done
    ((hgt_plot_failed == 0)) || break
    hgt_plot_batch "${hgt_orthogroups[@]:hgt_offset:hgt_batch_size}" &
    hgt_pid=$!
    hgt_plot_pids+=("${hgt_pid}")
    hgt_plot_offsets[hgt_pid]=${hgt_offset}
    hgt_offset=$((hgt_offset + hgt_batch_size))
  done
  for hgt_plot_pid in "${hgt_plot_pids[@]}"; do
    hgt_finish_plot_worker "${hgt_plot_pid}"
  done
  hgt_plot_pids=()
  if [[ "${run_hgt_plot}" == 1 ]]; then
    hgt_checkpoint rendering --total "${#hgt_orthogroups[@]}" --done "${hgt_plot_done}"
  fi
  ((hgt_plot_failed == 0)) || exit 1
fi

hgt_cleanup_materialization_run
if [[ -n "${hgt_summary_checkpoint_dir:-}" && "${run_hgt_plot}" == 1 &&
      "${hgt_plot_scope}" == all && -z "${hgt_plot_done+x}" ]]; then
  echo "Scoped HGT plotting requires published candidate tables." >&2
  exit 1
fi
if [[ "${run_hgt_plot}" == 1 && -n "${hgt_plot_done+x}" ]]; then
  hgt_plot_legend="${gg_support_dir}/hgt_tree_plot_legend.md"
  if ! cmp -s "${hgt_plot_legend}" "${dir_hgt_tree_plot}/README.md"; then
    cp -- "${hgt_plot_legend}" "${dir_hgt_tree_plot}/README.md"
  fi
  hgt_completion_counts=(--total "${#hgt_orthogroups[@]}" --done "${hgt_plot_done}")
fi
echo "$(date): Exiting Singularity environment"
