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

gene_family_source=$(echo "${gene_family_source:-query2family}" | tr '[:upper:]' '[:lower:]')
run_family_completion_summary="${run_family_completion_summary:-1}"
run_presence_absence_summary="${run_presence_absence_summary:-1}"
run_gene_family_database_build="${run_gene_family_database_build:-0}"
gene_family_database_reconciliation="${gene_family_database_reconciliation:-0}"
reconciliation_species_tree="${reconciliation_species_tree:-}"
reconciliation_method_manifest="${reconciliation_method_manifest:-}"
run_reconciliation_summary="${run_reconciliation_summary:-0}"
reconciliation_summary_config="${reconciliation_summary_config:-}"
run_gene_annotation_database="${run_gene_annotation_database:-0}"
gene_annotation_manifest="${gene_annotation_manifest:-}"
# Preserve caller-relative paths before summary stages change directories.
for reconciliation_input in reconciliation_species_tree reconciliation_method_manifest reconciliation_summary_config gene_annotation_manifest; do
  case "${!reconciliation_input}" in ""|/*) ;; *) printf -v "${reconciliation_input}" '%s/%s' "${PWD}" "${!reconciliation_input}" ;; esac
done
unset reconciliation_input
run_csubst_scan_aa_change_summary="${run_csubst_scan_aa_change_summary:-0}"
run_csubst_scan_candidate_sites="${run_csubst_scan_candidate_sites:-0}"
run_hgt_candidate_summary="${run_hgt_candidate_summary:-0}"
run_hgt_summary_plots="${run_hgt_summary_plots:-0}"
run_hgt_trait_focus="${run_hgt_trait_focus:-1}"
run_csubst_site_convergence_summary="${run_csubst_site_convergence_summary:-0}"
csubst_site_nonsyn_recode=$(echo "${csubst_site_nonsyn_recode:-${GG_COMMON_CSUBST_NONSYN_RECODE:-no}}" | tr '[:upper:]' '[:lower:]')
csubst_scan_summary_min_unit_support="${csubst_scan_summary_min_unit_support:-2}"
csubst_scan_summary_min_lineage_support="${csubst_scan_summary_min_lineage_support:-0}"
csubst_scan_candidate_sites_min_support="${csubst_scan_candidate_sites_min_support:-5}"
csubst_scan_candidate_sites_min_lineage_support="${csubst_scan_candidate_sites_min_lineage_support:-0}"
csubst_scan_candidate_sites_probability_column="${csubst_scan_candidate_sites_probability_column:-q_rate_enrichment_asymptotic_support_filtered}"
csubst_scan_candidate_sites_probability_threshold="${csubst_scan_candidate_sites_probability_threshold:-0.05}"
csubst_scan_candidate_sites_max_candidates="${csubst_scan_candidate_sites_max_candidates:-0}"
csubst_scan_candidate_sites_pdb=$(echo "${csubst_scan_candidate_sites_pdb:-none}" | tr '[:upper:]' '[:lower:]')
presence_absence_include_incomplete="${presence_absence_include_incomplete:-0}"
presence_absence_heatmap_value=$(echo "${presence_absence_heatmap_value:-presence}" | tr '[:upper:]' '[:lower:]')
presence_absence_evidence_layout=$(echo "${presence_absence_evidence_layout:-band}" | tr '[:upper:]' '[:lower:]')
presence_absence_glyph_height="${presence_absence_glyph_height:-fill}"
presence_absence_ortholog_basis=$(echo "${presence_absence_ortholog_basis:-reference_species}" | tr '[:upper:]' '[:lower:]')
presence_absence_dup_conf_score_threshold="${presence_absence_dup_conf_score_threshold:-0}"
presence_absence_species_tree="${presence_absence_species_tree:-auto}"
presence_absence_species_tree_ci="${presence_absence_species_tree_ci:-auto}"
presence_absence_species_tree_support="${presence_absence_species_tree_support:-auto}"
presence_absence_busco_table="${presence_absence_busco_table:-auto}"
presence_absence_plot_width="${presence_absence_plot_width:-7.2}"
presence_absence_max_families="${presence_absence_max_families:-auto}"
presence_absence_family_ids="${presence_absence_family_ids:-}"
presence_absence_family_file="${presence_absence_family_file:-}"
presence_absence_family_manifest="${presence_absence_family_manifest:-}"
presence_absence_query_metadata="${presence_absence_query_metadata:-}"
presence_absence_mark_terminal_losses="${presence_absence_mark_terminal_losses:-1}"
presence_absence_loss_table="${presence_absence_loss_table:-}"
presence_absence_query_selection="${presence_absence_query_selection:-all}"
presence_absence_target_species="${presence_absence_target_species:-}"
presence_absence_selection_species="${presence_absence_selection_species:-}"
presence_absence_query_label="${presence_absence_query_label:-id}"
presence_absence_label_map="${presence_absence_label_map:-}"
presence_absence_taxonomy="${presence_absence_taxonomy:-off}"
presence_absence_taxonomy_groups="${presence_absence_taxonomy_groups:-}"
presence_absence_taxonomy_ranks="${presence_absence_taxonomy_ranks:-auto}"
presence_absence_focus_species="${presence_absence_focus_species:-}"
presence_absence_legend_columns="${presence_absence_legend_columns:-auto}"
# Preserve caller-relative paths before core helpers change directories.
for presence_input in presence_absence_family_manifest presence_absence_query_metadata presence_absence_label_map presence_absence_loss_table; do
  case "${!presence_input}" in ""|/*) ;; *) printf -v "${presence_input}" '%s/%s' "${PWD}" "${!presence_input}" ;; esac
done
unset presence_input
case "${presence_absence_taxonomy}" in
  off|auto|/*) ;;
  *) presence_absence_taxonomy="${PWD}/${presence_absence_taxonomy}" ;;
esac
if [[ -n "${presence_absence_family_manifest}" && "${presence_absence_ortholog_basis}" != "query_gene" ]]; then
  echo 'presence_absence_family_manifest requires presence_absence_ortholog_basis=query_gene' >&2
  exit 1
fi
case "${presence_absence_query_selection}" in all|closest) ;; *) echo 'Invalid presence_absence_query_selection (all|closest)' >&2; exit 1 ;; esac
case "${presence_absence_query_label}" in id|label) ;; *) echo 'Invalid presence_absence_query_label (id|label)' >&2; exit 1 ;; esac
case "${presence_absence_legend_columns}" in auto|1|2|3) ;; *) echo 'Invalid presence_absence_legend_columns (auto|1|2|3)' >&2; exit 1 ;; esac
case "${presence_absence_glyph_height}" in compact|fill) ;; *) echo 'Invalid presence_absence_glyph_height (compact|fill)' >&2; exit 1 ;; esac
case "${presence_absence_mark_terminal_losses}" in
  0) presence_absence_loss_table="" ;;
  1) ;;
  *) echo 'Invalid presence_absence_mark_terminal_losses (0|1)' >&2; exit 1 ;;
esac
if [[ -n "${presence_absence_loss_table}" ]]; then
  if [[ "${presence_absence_ortholog_basis}" == "reference_species" || ! -f "${presence_absence_loss_table}" || ! -r "${presence_absence_loss_table}" ]]; then
    echo 'presence_absence_loss_table requires a readable TSV and query_gene/both ortholog basis' >&2
    exit 1
  fi
  if [[ "${gene_family_source}" != "query2family" && -z "${presence_absence_family_manifest}" ]]; then
    echo 'presence_absence_loss_table requires query2family or a saved-family manifest' >&2
    exit 1
  fi
fi
if [[ "${presence_absence_query_selection}" == "closest" && ( -z "${presence_absence_target_species}" || "${presence_absence_ortholog_basis}" == "reference_species" ) ]]; then
  echo 'closest requires presence_absence_target_species and query_gene/both ortholog basis' >&2
  exit 1
fi
python - "${presence_absence_dup_conf_score_threshold}" <<'PY'
import math
import sys
try:
    value = float(sys.argv[1])
except ValueError:
    sys.exit("presence_absence_dup_conf_score_threshold must be a finite number between 0 and 1")
if not math.isfinite(value) or not 0 <= value <= 1:
    sys.exit("presence_absence_dup_conf_score_threshold must be a finite number between 0 and 1")
PY
summary_output_dir="${summary_output_dir:-auto}"
hgt_summary_output_dir="${hgt_summary_output_dir:-auto}"
csubst_site_output_dir="${csubst_site_output_dir:-auto}"
csubst_site_orthofinder_dir="${csubst_site_orthofinder_dir:-auto}"
csubst_site_trait_file="${csubst_site_trait_file:-auto}"
csubst_site_arity_range="${csubst_site_arity_range:-2-10}"
csubst_site_trait="${csubst_site_trait:-all}"
csubst_site_skip_lower_order="${csubst_site_skip_lower_order:-yes}"
csubst_site_min_fg_stem_ratio="${csubst_site_min_fg_stem_ratio:-0.5}"
csubst_site_min_ocn_any2spe="${csubst_site_min_ocn_any2spe:-1.8}"
csubst_site_min_omega_c_any2spe="${csubst_site_min_omega_c_any2spe:-3.0}"
csubst_site_min_ocn_cod="${csubst_site_min_ocn_cod:-0}"
csubst_site_max_candidates_per_arity="${csubst_site_max_candidates_per_arity:-100}"
csubst_site_max_candidates_per_orthogroup="${csubst_site_max_candidates_per_orthogroup:-0}"

run_species_taxonomy="${run_species_taxonomy:-1}"
taxonomy_species_tree="${taxonomy_species_tree:-auto}"
taxonomy_ranks="${taxonomy_ranks:-all}"
taxonomy_plot_clades="${taxonomy_plot_clades:-0}"
taxonomy_taxid_map="${taxonomy_taxid_map:-}"
taxonomy_taxid_override="${taxonomy_taxid_override:-}"
# Resolve explicit paths before downstream stages change the working directory.
case "${taxonomy_species_tree}" in auto|/*) ;; *) taxonomy_species_tree="${PWD}/${taxonomy_species_tree}" ;; esac
case "${taxonomy_taxid_map}" in ""|/*) ;; *) taxonomy_taxid_map="${PWD}/${taxonomy_taxid_map}" ;; esac
case "${run_species_taxonomy}" in
  0|1) ;;
  *) echo "run_species_taxonomy must be 0 or 1" >&2; exit 1 ;;
esac

enable_all_run_flags_for_debug_mode
if [[ "${gg_debug_mode:-0}" == "1" && -z "${reconciliation_summary_config}" ]]; then
  echo 'Skipping the optional reconciliation summary in debug mode: no evidence configuration supplied.'
  run_reconciliation_summary=0
fi
if [[ "${gg_debug_mode:-0}" == "1" && -z "${gene_annotation_manifest}" ]]; then
  echo 'Skipping the optional gene annotation database in debug mode: no annotation manifest supplied.'
  run_gene_annotation_database=0
fi

validate_binary_flag() {
  local name=$1
  local value=$2
  if [[ "${value}" != "0" && "${value}" != "1" ]]; then
    echo "Invalid binary flag value: ${name}=${value} (expected 0 or 1)"
    exit 1
  fi
}

validate_binary_flag "run_family_completion_summary" "${run_family_completion_summary}"
validate_binary_flag "run_presence_absence_summary" "${run_presence_absence_summary}"
validate_binary_flag "run_gene_family_database_build" "${run_gene_family_database_build}"
validate_binary_flag "gene_family_database_reconciliation" "${gene_family_database_reconciliation}"
validate_binary_flag "run_reconciliation_summary" "${run_reconciliation_summary}"
validate_binary_flag "run_gene_annotation_database" "${run_gene_annotation_database}"
if [[ "${run_gene_annotation_database}" == "1" && ! -s "${gene_annotation_manifest}" ]]; then
  echo 'run_gene_annotation_database=1 requires gene_annotation_manifest' >&2
  exit 1
fi
if [[ "${gene_family_database_reconciliation}" == "1" && ! -s "${reconciliation_species_tree}" ]]; then
  echo 'gene_family_database_reconciliation=1 requires reconciliation_species_tree' >&2
  exit 1
fi
if [[ "${run_reconciliation_summary}" == "1" && ! -s "${reconciliation_summary_config}" ]]; then
  echo 'run_reconciliation_summary=1 requires reconciliation_summary_config' >&2
  exit 1
fi
validate_binary_flag "run_csubst_scan_aa_change_summary" "${run_csubst_scan_aa_change_summary}"
validate_binary_flag "run_csubst_scan_candidate_sites" "${run_csubst_scan_candidate_sites}"
validate_binary_flag "run_hgt_candidate_summary" "${run_hgt_candidate_summary}"
validate_binary_flag "run_hgt_summary_plots" "${run_hgt_summary_plots}"
validate_binary_flag "run_hgt_trait_focus" "${run_hgt_trait_focus}"
validate_binary_flag "run_csubst_site_convergence_summary" "${run_csubst_site_convergence_summary}"
validate_binary_flag "presence_absence_include_incomplete" "${presence_absence_include_incomplete}"

for support_parameter in csubst_scan_summary_min_unit_support csubst_scan_summary_min_lineage_support \
  csubst_scan_candidate_sites_min_support csubst_scan_candidate_sites_min_lineage_support; do
  if [[ ! "${!support_parameter}" =~ ^[0-9]+$ ]]; then
    echo "${support_parameter} must be a nonnegative integer (0 disables the condition)." >&2
    exit 1
  fi
  support_value="${!support_parameter}"
  while [[ ${#support_value} -gt 1 && "${support_value}" == 0* ]]; do support_value="${support_value#0}"; done
  printf -v "${support_parameter}" '%s' "${support_value}"
done
unset support_parameter support_value

case "${csubst_scan_candidate_sites_pdb}" in
  none|besthit)
    ;;
  *)
    echo "Invalid csubst_scan_candidate_sites_pdb: ${csubst_scan_candidate_sites_pdb}"
    echo 'csubst_scan_candidate_sites_pdb must be either "none" or "besthit". Exiting.'
    exit 1
    ;;
esac

case "${gene_family_source}" in
  query2family)
    dir_gene_family="${gg_workspace_output_dir}/query2family"
    dir_query_gene="${gg_workspace_input_dir}/query_gene"
    default_summary_output_dir="${gg_workspace_output_dir}/gene_summary/query2family"
    default_dir_hgt="${gg_workspace_output_dir}/query2family_hgt"
    default_dir_convergent_sites="${gg_workspace_output_dir}/query2family_csubst_site"
    ;;
  orthogroup)
    dir_gene_family="${gg_workspace_output_dir}/orthogroup"
    default_summary_output_dir="${gg_workspace_output_dir}/gene_summary/orthogroup"
    default_dir_hgt="${gg_workspace_output_dir}/hgt"
    default_dir_convergent_sites="${gg_workspace_output_dir}/csubst_site"
    ;;
  *)
    echo "Invalid gene_family_source: ${gene_family_source}"
    echo 'gene_family_source must be either "query2family" or "orthogroup". Exiting.'
    exit 1
    ;;
esac

case "${presence_absence_heatmap_value}" in
  presence|copy_number)
    ;;
  *)
    echo "Invalid presence_absence_heatmap_value: ${presence_absence_heatmap_value}"
    echo 'presence_absence_heatmap_value must be either "presence" or "copy_number". Exiting.'
    exit 1
    ;;
esac

case "${presence_absence_evidence_layout}" in
  band|rail|glyph|off)
    ;;
  *)
    echo "Invalid presence_absence_evidence_layout: ${presence_absence_evidence_layout}"
    echo 'presence_absence_evidence_layout must be "band", "rail", "glyph", or "off". Exiting.'
    exit 1
    ;;
esac

case "${presence_absence_ortholog_basis}" in
  reference_species|query_gene|both)
    ;;
  *)
    echo "Invalid presence_absence_ortholog_basis: ${presence_absence_ortholog_basis}"
    echo 'presence_absence_ortholog_basis must be "reference_species", "query_gene", or "both". Exiting.'
    exit 1
    ;;
esac

if [[ "${summary_output_dir}" == "auto" ]]; then
  summary_output_dir="${default_summary_output_dir}"
fi
if [[ "${hgt_summary_output_dir}" == "auto" ]]; then
  hgt_summary_output_dir="${default_dir_hgt}"
fi
if [[ "${csubst_site_output_dir}" == "auto" ]]; then
  csubst_site_output_dir="${default_dir_convergent_sites}"
fi

file_gene_family_db="${dir_gene_family}/gg_orthogroup.db"
orthogroup_summary_selection="${orthogroup_summary_selection:-}"
orthogroup_summary_attempt="${orthogroup_summary_attempt:-}"
orthogroup_summary_producer_inputs="${orthogroup_summary_producer_inputs:-}"
orthogroup_summary_audit_scope="${orthogroup_summary_audit_scope:-auto}"
case "${orthogroup_summary_audit_scope}" in
  auto|full) ;;
  database) [[ -n "${orthogroup_summary_selection}" ]] || { echo "Database audit scope requires a family selection." >&2; exit 3; } ;;
  *) echo "Invalid orthogroup_summary_audit_scope: ${orthogroup_summary_audit_scope}" >&2; exit 3 ;;
esac
orthogroup_summary_database_source="${orthogroup_summary_database_source:-}"
orthogroup_summary_resume_hgt="${orthogroup_summary_resume_hgt:-0}"
case "${orthogroup_summary_resume_hgt}" in
  0|1) ;;
  *) echo "orthogroup_summary_resume_hgt must be 0 or 1." >&2; exit 3 ;;
esac
if [[ "${orthogroup_summary_resume_hgt}" == 1 &&
      ( -z "${orthogroup_summary_selection}" || -z "${orthogroup_summary_database_source}" || "${run_hgt_summary_plots}" != 1 ) ]]; then
  echo "HGT resume requires a scoped selection, an audited database and HGT plotting." >&2
  exit 3
fi
if [[ -n "${orthogroup_summary_attempt}${orthogroup_summary_producer_inputs}${orthogroup_summary_database_source}" && -z "${orthogroup_summary_selection}" ]]; then
  echo "A summary attempt, producer archive, or reusable database requires an explicit orthogroup selection." >&2
  exit 3
fi
if [[ -n "${orthogroup_summary_attempt}" && ! "${orthogroup_summary_attempt}" =~ ^[0-9a-f]{32}$ ]]; then
  echo "orthogroup_summary_attempt must be 32 lowercase hexadecimal digits." >&2
  exit 3
fi
if [[ -n "${orthogroup_summary_producer_inputs}" && ( "${orthogroup_summary_producer_inputs}" != /* ||
      ! -d "${orthogroup_summary_producer_inputs}" || -L "${orthogroup_summary_producer_inputs}" ) ]]; then
  echo "The summary producer archive must be an absolute regular directory." >&2
  exit 3
fi
if [[ -n "${orthogroup_summary_selection}" ]]; then
  scoped_database_build=1
  [[ -z "${orthogroup_summary_database_source}" ]] || scoped_database_build=0
  if [[ "${gene_family_source}" != orthogroup || "${run_gene_family_database_build}" != "${scoped_database_build}" ||
        "${run_family_completion_summary}" != 0 || "${run_presence_absence_summary}" != 0 ||
        "${run_species_taxonomy}" != 0 || "${run_gene_annotation_database}" != 0 ||
        "${run_reconciliation_summary}" != 0 || "${run_csubst_scan_aa_change_summary}" != 0 ||
        "${run_csubst_scan_candidate_sites}" != 0 || "${run_csubst_site_convergence_summary}" != 0 ||
        "${run_hgt_trait_focus}" != 0 || ! -f "${orthogroup_summary_selection}" ||
        -L "${orthogroup_summary_selection}" ]]; then
    echo "An orthogroup selection requires a regular list and the orthogroup database/HGT-only stages." >&2
    exit 3
  fi
  scope_hash=$(sha256sum < "${orthogroup_summary_selection}") || exit $?
  scoped_parent="${gg_workspace_output_dir}/gene_summary/scoped_orthogroups"
  scoped_selection_dir="${scoped_parent}/${scope_hash%% *}"
  summary_output_dir="${scoped_selection_dir}"
  if [[ -n "${orthogroup_summary_attempt}" ]]; then
    summary_output_dir="${scoped_selection_dir}/attempt-${orthogroup_summary_attempt}"
  fi
  hgt_summary_output_dir="${summary_output_dir}/hgt"
  file_gene_family_db="${summary_output_dir}/gg_orthogroup.db"
  for scoped_path in "${scoped_parent%/*}" "${scoped_parent}" "${scoped_selection_dir}" "${summary_output_dir}" "${hgt_summary_output_dir}"; do
    if [[ -L "${scoped_path}" ]]; then
      echo "Scoped summary output cannot use a symbolic link: ${scoped_path}" >&2
      exit 3
    fi
  done
  if [[ -n "${orthogroup_summary_database_source}" ]]; then
    if [[ "${run_hgt_candidate_summary}" != 1 || ( -z "${orthogroup_summary_attempt}" && "${orthogroup_summary_resume_hgt}" != 1 ) ]]; then
      echo "Database reuse requires HGT scoring and a scoped-summary attempt." >&2
      exit 3
    fi
    if [[ "${orthogroup_summary_resume_hgt}" == 1 ]]; then
      if [[ ! -d "${hgt_summary_output_dir}" ]]; then
        echo "HGT resume requires an existing HGT output directory for the scoped attempt." >&2
        exit 3
      fi
    elif [[ -e "${summary_output_dir}" ]]; then
      echo "Database reuse requires a new scoped-summary attempt or explicit HGT resume." >&2
      exit 3
    fi
    scoped_resume_args=()
    if [[ "${orthogroup_summary_resume_hgt}" == 1 ]]; then scoped_resume_args+=(--resume-hgt); fi
    file_gene_family_db=$(python "${gg_support_dir}/scoped_summary_database.py" "${scoped_resume_args[@]}" \
      "${gg_workspace_dir}" "${orthogroup_summary_selection}" "${orthogroup_summary_attempt}" \
      "${orthogroup_summary_database_source}") || exit $?
    echo "Reusing audited orthogroup database: ${file_gene_family_db}"
  fi
fi
mkdir -p "${summary_output_dir}"
resolve_orthogroup_genecount_selected() {
  local catalog
  catalog=$(gg_orthogroup_catalog_path) || return $?
  local candidates=("${catalog}/Orthogroups.GeneCount.selected.tsv")
  if [[ "${orthogroup_catalog_name:-Orthogroups_filtered}" == Orthogroups_filtered ]]; then
    candidates+=(
      "${gg_workspace_output_dir}/orthofinder/Orthogroups/Orthogroups.GeneCount.selected.tsv"
      "${gg_workspace_output_dir}/orthofinder/hog2og/Orthogroups.GeneCount.selected.tsv"
      "${gg_workspace_output_dir}/orthofinder/Orthogroups.GeneCount.selected.tsv")
  fi
  local candidate
  for candidate in "${candidates[@]}"; do
    if [[ -s "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

resolve_orthogroup_genecount_annotated() {
  local catalog
  catalog=$(gg_orthogroup_catalog_path) || return $?
  local candidates=("${catalog}/Orthogroups.GeneCount.annotated.tsv")
  if [[ "${orthogroup_catalog_name:-Orthogroups_filtered}" == Orthogroups_filtered ]]; then
    candidates+=(
      "${gg_workspace_output_dir}/orthofinder/Orthogroups/Orthogroups.GeneCount.annotated.tsv"
      "${gg_workspace_output_dir}/orthofinder/hog2og/Orthogroups.GeneCount.annotated.tsv"
      "${gg_workspace_output_dir}/orthofinder/Orthogroups.GeneCount.annotated.tsv")
  fi
  local candidate
  for candidate in "${candidates[@]}"; do
    if [[ -s "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

file_orthogroup_genecount_selected=""
if file_orthogroup_genecount_selected=$(resolve_orthogroup_genecount_selected); then
  :
else
  file_orthogroup_genecount_selected=""
fi

file_orthogroup_genecount_annotated=""
if [[ "${gene_family_source}" == "orthogroup" ]]; then
  if file_orthogroup_genecount_annotated=$(resolve_orthogroup_genecount_annotated); then
    :
  else
    file_orthogroup_genecount_annotated=""
  fi
fi
if [[ "${gene_family_source}" == orthogroup && "${orthogroup_catalog_name:-Orthogroups_filtered}" != Orthogroups_filtered && ( -z "${file_orthogroup_genecount_selected}" || -z "${file_orthogroup_genecount_annotated}" ) ]]; then
  echo "The explicitly selected orthogroup catalog is incomplete: ${orthogroup_catalog_name}" >&2
  exit 3
fi

resolve_presence_absence_species_tree() {
  if [[ "${presence_absence_species_tree}" != "auto" ]]; then
    if [[ -s "${presence_absence_species_tree}" ]]; then
      printf '%s\n' "${presence_absence_species_tree}"
      return 0
    fi
    echo "Configured presence_absence_species_tree was not found: ${presence_absence_species_tree}" >&2
    return 1
  fi

  local candidates=(
    "${dir_gene_family}/parameters/dated_species_tree.pruned.nwk"
    "${dir_gene_family}/parameters/undated_species_tree.pruned.nwk"
    "${dir_gene_family}/parameters/dated_species_tree.nwk"
    "${dir_gene_family}/parameters/undated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/species_tree_summary/dated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/species_tree_summary/undated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/dated_species_tree.pruned.nwk"
    "${gg_workspace_output_dir}/species_tree/undated_species_tree.pruned.nwk"
    "${gg_workspace_output_dir}/species_tree/dated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/undated_species_tree.nwk"
  )
  local candidate
  for candidate in "${candidates[@]}"; do
    if [[ -s "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

resolve_presence_absence_species_mapping_tree() {
  local plotted_tree=$1
  local -a candidates=()
  if [[ "${plotted_tree}" == *pruned* ]]; then
    candidates+=(
      "${dir_gene_family}/parameters/undated_species_tree.pruned.nwk"
      "${gg_workspace_output_dir}/species_tree/undated_species_tree.pruned.nwk"
    )
  else
    candidates+=(
      "${dir_gene_family}/parameters/undated_species_tree.nwk"
      "${gg_workspace_output_dir}/species_tree/species_tree_summary/undated_species_tree.nwk"
      "${gg_workspace_output_dir}/species_tree/undated_species_tree.nwk"
    )
  fi
  candidates+=("${plotted_tree}")

  local candidate
  for candidate in "${candidates[@]}"; do
    if [[ -s "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

tree_has_numeric_internal_labels() {
  local tree_file=$1
  grep -Eq '\)[[:space:]]*[-+]?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?[[:space:]]*:' "${tree_file}"
}

resolve_presence_absence_species_tree_ci() {
  local file_species_tree=$1
  if [[ "${presence_absence_species_tree_ci}" != "auto" ]]; then
    if [[ -s "${presence_absence_species_tree_ci}" ]]; then
      printf '%s\n' "${presence_absence_species_tree_ci}"
      return 0
    fi
    echo "Configured presence_absence_species_tree_ci was not found: ${presence_absence_species_tree_ci}" >&2
    return 1
  fi

  case "${file_species_tree}" in
    *dated*|*mcmctree*)
      ;;
    *)
      return 1
      ;;
  esac

  local candidates=(
    "${dir_gene_family}/parameters/mcmctree_95CI.nhx"
    "${gg_workspace_output_dir}/species_tree/mcmctree_main/mcmctree_95CI.nhx"
  )
  local candidate
  for candidate in "${candidates[@]}"; do
    if [[ -s "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

resolve_presence_absence_species_tree_support() {
  if [[ "${presence_absence_species_tree_support}" != "auto" ]]; then
    if [[ -s "${presence_absence_species_tree_support}" ]]; then
      printf '%s\n' "${presence_absence_species_tree_support}"
      return 0
    fi
    echo "Configured presence_absence_species_tree_support was not found: ${presence_absence_species_tree_support}" >&2
    return 1
  fi

  local candidates=(
    "${gg_workspace_output_dir}/species_tree/concatenated_iqtree_dna/concat.dna.rooted.nwk"
    "${gg_workspace_output_dir}/species_tree/concatenated_iqtree_dna/concat.dna.iqtree.nwk"
    "${gg_workspace_output_dir}/species_tree/concatenated_iqtree_pep/concat.pep.rooted.nwk"
    "${gg_workspace_output_dir}/species_tree/concatenated_iqtree_pep/concat.pep.iqtree.nwk"
    "${gg_workspace_output_dir}/species_tree/single_copy_astral_dna/single_copy.astral.dna.pp1.nwk"
    "${gg_workspace_output_dir}/species_tree/single_copy_astral_pep/single_copy.astral.pep.pp1.nwk"
    "${dir_gene_family}/parameters/undated_species_tree.pruned.nwk"
    "${dir_gene_family}/parameters/undated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/species_tree_summary/undated_species_tree.nwk"
    "${gg_workspace_output_dir}/species_tree/undated_species_tree.pruned.nwk"
    "${gg_workspace_output_dir}/species_tree/undated_species_tree.nwk"
  )
  local candidate
  for candidate in "${candidates[@]}"; do
    if [[ -s "${candidate}" ]] && tree_has_numeric_internal_labels "${candidate}"; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

resolve_presence_absence_busco_table() {
  busco_summary_input_exists() {
    local path=$1
    if [[ -s "${path}" ]]; then
      return 0
    fi
    if [[ -d "${path}" ]] && [[ -n "$(find "${path}" -maxdepth 1 -type f -name "*busco.full.tsv" -print -quit 2> /dev/null)" ]]; then
      return 0
    fi
    return 1
  }

  if [[ "${presence_absence_busco_table}" != "auto" ]]; then
    if busco_summary_input_exists "${presence_absence_busco_table}"; then
      printf '%s\n' "${presence_absence_busco_table}"
      return 0
    fi
    echo "Configured presence_absence_busco_table was not found or contains no BUSCO full tables: ${presence_absence_busco_table}" >&2
    return 1
  fi

  local candidates=(
    "${gg_workspace_output_dir}/input_generation/species_cds_busco_full"
    "${gg_workspace_output_dir}/species_cds_busco_full"
    "${gg_workspace_output_dir}/species_protein_busco_full"
    "${gg_workspace_output_dir}/species_genome_busco_full"
    "${gg_workspace_output_dir}/species_tree/busco_summary_table/busco_summary.tsv"
    "${gg_workspace_output_dir}/genome_evolution/busco_summary_table/busco_summary.tsv"
    "${gg_workspace_output_dir}/annotation_summary/busco_cds.tsv"
  )
  local candidate
  for candidate in "${candidates[@]}"; do
    if busco_summary_input_exists "${candidate}"; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

run_family_completion_summary_for_source() {
  if [[ ${run_family_completion_summary} -ne 1 ]]; then
    echo "Skipping gene completion summary because run_family_completion_summary=0."
    return 0
  fi
  if [[ "${gene_family_source}" == "query2family" ]]; then
    echo "Generating query2family completion summary."
    if [[ ! -d "${dir_gene_family}" ]]; then
      echo "Skipping query2family summary because directory was not found: ${dir_gene_family}"
      return 0
    fi
    if [[ ! -d "${dir_query_gene}" ]]; then
      echo "Skipping query2family summary because query_gene input directory was not found: ${dir_query_gene}"
      return 0
    fi
    gg_resource_event start "Query family completion"
    python "${gg_support_dir}/query2family_output_summary.py" \
      --dir_query2family "${dir_gene_family}" \
      --dir_query_gene "${dir_query_gene}" \
      --ncpu "${GG_TASK_CPUS:-1}" \
      --out_search_settings "${summary_output_dir}/query2family_search_settings.tsv" \
      --out "${summary_output_dir}/query2family_summary.tsv"
    gg_resource_event end "Query family completion"
  else
    echo "Generating orthogroup completion summary."
    if [[ ! -d "${dir_gene_family}" ]]; then
      echo "Skipping orthogroup summary because directory was not found: ${dir_gene_family}"
      return 0
    fi
    if [[ -z "${file_orthogroup_genecount_selected}" || ! -s "${file_orthogroup_genecount_selected}" ]]; then
      echo "Skipping orthogroup summary because no selected gene-count table was found under workspace/output/orthofinder."
      return 0
    fi
    gg_resource_event start "Orthogroup completion"
    python "${gg_support_dir}/orthogroup_output_summary.py" \
      --dir_og "${dir_gene_family}" \
      --genecount "${file_orthogroup_genecount_selected}" \
      --ncpu "${GG_TASK_CPUS:-1}" \
      --updated-genecount-out "${summary_output_dir}/orthogroup_genecount.alignment_stats.tsv" \
      --out "${summary_output_dir}/orthogroup_summary.tsv"
    gg_resource_event end "Orthogroup completion"
  fi
}

run_presence_absence_summary_for_source() {
  local store_status
  if [[ ${run_presence_absence_summary} -ne 1 ]]; then
    echo "Skipping gene-family presence/absence summary because run_presence_absence_summary=0."
    return 0
  fi
  if [[ -z "${presence_absence_family_manifest}" ]]; then
    if python "${gg_support_dir}/gene_family_output_store.py" has-files \
      --root "${dir_gene_family}" \
      --subdir stat_branch \
      --suffix "_stat.branch.tsv"
    then
      :
    else
      store_status=$?
      if [[ ${store_status} -eq 1 ]]; then
        echo "Skipping gene-family presence/absence summary because no live or ZIP-backed stat_branch files were found under: ${dir_gene_family}"
        return 0
      fi
      return "${store_status}"
    fi
    if [[ "${gene_family_source}" == "query2family" && ! -d "${dir_query_gene}" ]]; then
      echo "Skipping query2family presence/absence summary because query_gene input directory was not found: ${dir_query_gene}"
      return 0
    fi
  fi

  local file_species_tree
  if ! file_species_tree=$(resolve_presence_absence_species_tree); then
    echo "Skipping gene-family presence/absence summary because no species tree was found."
    return 0
  fi
  echo "Using species tree for ${gene_family_source} presence/absence summary: ${file_species_tree}"

  local file_species_tree_ci=""
  if file_species_tree_ci=$(resolve_presence_absence_species_tree_ci "${file_species_tree}"); then
    echo "Using dated species-tree CI annotations: ${file_species_tree_ci}"
  else
    file_species_tree_ci=""
  fi

  local file_species_tree_support=""
  if file_species_tree_support=$(resolve_presence_absence_species_tree_support); then
    echo "Using species-tree branch support labels: ${file_species_tree_support}"
  else
    file_species_tree_support=""
  fi

  local file_busco_table=""
  if file_busco_table=$(resolve_presence_absence_busco_table); then
    echo "Using BUSCO input for species stacked bars: ${file_busco_table}"
  else
    file_busco_table=""
  fi

  local -a ortholog_jobs=() presence_plot_jobs=()
  local render_reference=0 render_query=0 presence_plot_count=0
  local plot_common_args=(
    --species_tree="${file_species_tree}"
    --width="${presence_absence_plot_width}"
    --label_map="${presence_absence_label_map}"
    --focus_species="${presence_absence_focus_species}"
    --legend_columns="${presence_absence_legend_columns}"
  )
  if [[ "${presence_absence_taxonomy}" != off ]]; then
    local taxonomy_lineage="${presence_absence_taxonomy}"
    if [[ "${taxonomy_lineage}" == auto ]]; then
      taxonomy_lineage="${gg_workspace_output_dir}/species_taxonomy/species_lineage.tsv"
    fi
    if [[ ! -f "${taxonomy_lineage}" || ! -r "${taxonomy_lineage}" ]]; then
      echo "Cannot read presence/absence taxonomy lineage: ${taxonomy_lineage}. Enable run_species_taxonomy=1 or set presence_absence_taxonomy to a readable lineage TSV." >&2
      return 1
    fi
    plot_common_args+=(
      --taxonomy_lineage="${taxonomy_lineage}"
      --taxonomy_groups="${presence_absence_taxonomy_groups}"
      --taxonomy_ranks="${presence_absence_taxonomy_ranks}"
    )
  fi
  if [[ -n "${file_species_tree_ci}" ]]; then plot_common_args+=(--species_tree_ci="${file_species_tree_ci}"); fi
  if [[ -n "${file_species_tree_support}" ]]; then plot_common_args+=(--support_tree="${file_species_tree_support}"); fi
  if [[ -n "${file_busco_table}" ]]; then plot_common_args+=(--busco_table="${file_busco_table}"); fi

  local outbase="${gene_family_source}_presence_absence"
  local file_presence="${summary_output_dir}/${outbase}.tsv"
  local file_copy_number="${summary_output_dir}/${gene_family_source}_copy_number.tsv"
  local file_long="${summary_output_dir}/${outbase}.long.tsv"
  local file_plot_presence="${summary_output_dir}/${outbase}.plot.tsv"
  local file_plot_copy_number="${summary_output_dir}/${gene_family_source}_copy_number.plot.tsv"
  local file_plot_long="${summary_output_dir}/${outbase}.plot.long.tsv"
  local file_selection="${summary_output_dir}/${outbase}.plot_selection.tsv"
  local file_pdf="${summary_output_dir}/${outbase}.pdf"
  local file_svg="${summary_output_dir}/${outbase}.svg"

  if [[ -z "${presence_absence_family_manifest}" ]]; then
    local collect_args=(
      --mode "${gene_family_source}"
      --dir_gene_family "${dir_gene_family}"
      --species_tree "${file_species_tree}"
      --out_presence "${file_presence}"
      --out_copy_number "${file_copy_number}"
      --out_long "${file_long}"
      --out_plot_presence "${file_plot_presence}"
      --out_plot_copy_number "${file_plot_copy_number}"
      --out_plot_long "${file_plot_long}"
      --out_selection "${file_selection}"
      --include_incomplete "${presence_absence_include_incomplete}"
      --max_families "${presence_absence_max_families}"
    )
    if [[ "${gene_family_source}" == "query2family" ]]; then
      collect_args+=(--dir_query_gene "${dir_query_gene}")
    elif [[ -n "${file_orthogroup_genecount_selected}" ]]; then
      collect_args+=(--orthogroup_genecount "${file_orthogroup_genecount_selected}")
    fi
    if [[ -n "${presence_absence_family_ids}" ]]; then
      collect_args+=(--family_ids "${presence_absence_family_ids}")
    fi
    if [[ -n "${presence_absence_family_file}" ]]; then
      collect_args+=(--family_file "${presence_absence_family_file}")
    fi

    gg_resource_event start "Presence and copy number"
    python "${gg_support_dir}/gene_family_presence_absence.py" "${collect_args[@]}"
    gg_resource_event end "Presence and copy number"

    local plot_args=(
      "${plot_common_args[@]}"
      --long_table="${file_plot_long}" \
      --value="${presence_absence_heatmap_value}" \
      --out_pdf="${file_pdf}" \
      --out_svg="${file_svg}"
    )
    if [[ ${#presence_plot_jobs[@]} -gt 0 ]]; then presence_plot_jobs+=(--next-plot); fi
    presence_plot_jobs+=("${plot_args[@]}")
    presence_plot_count=$((presence_plot_count + 1))
  fi

  if [[ "${gene_family_source}" == "query2family" || -n "${presence_absence_family_manifest}" ]]; then
    local file_species_mapping_tree="${file_species_tree}"
    if file_species_mapping_tree=$(resolve_presence_absence_species_mapping_tree "${file_species_tree}"); then
      echo "Using species-node mapping tree for reconciled duplications: ${file_species_mapping_tree}"
    fi

    if [[ "${gene_family_source}" == "query2family" && ( "${presence_absence_ortholog_basis}" == "reference_species" || "${presence_absence_ortholog_basis}" == "both" ) ]]; then
      local reference_species_requested="${GG_COMMON_REFERENCE_SPECIES:-auto}"
      local reference_species_resolved=""
      local reference_species_candidate=""
      local reference_species_found=0
      local -a reference_species_candidates=()
      mapfile -t reference_species_candidates < <(
        awk -F '\t' 'NR > 1 && $1 != "" {print $1}' "${file_plot_long}" | sort -u
      )
      if ! reference_species_resolved=$(gg_resolve_annotation_species \
        "${reference_species_requested}" "${reference_species_candidates[@]}")
      then
        echo "Could not resolve a reference species for the reference-gene ortholog plot."
        return 1
      fi
      for reference_species_candidate in "${reference_species_candidates[@]}"; do
        if [[ "${reference_species_candidate}" == "${reference_species_resolved}" ]]; then
          reference_species_found=1
          break
        fi
      done
      if [[ ${reference_species_found} -ne 1 ]]; then
        echo "Selected reference species is absent from the plotted species set: ${reference_species_resolved}"
        return 1
      fi
      echo "Reference species for query2family gene orthology: ${reference_species_resolved}"

      local file_reference_columns="${summary_output_dir}/query2family_reference_gene_orthologs.columns.tsv"
      local file_reference_glyphs="${summary_output_dir}/query2family_reference_gene_orthologs.glyphs.tsv"
      local file_reference_tree="${summary_output_dir}/query2family_reference_gene_orthologs.tree.tsv"
      local file_reference_synteny="${summary_output_dir}/query2family_reference_gene_orthologs.synteny.tsv"
      local file_reference_ufboot="${summary_output_dir}/query2family_reference_gene_orthologs.ufboot.tsv"
      local file_reference_dup_conf="${summary_output_dir}/query2family_reference_gene_orthologs.dup_conf.tsv"
      local file_reference_pdf="${summary_output_dir}/query2family_reference_gene_orthologs.pdf"
      local file_reference_svg="${summary_output_dir}/query2family_reference_gene_orthologs.svg"
      local file_reference_losses=""

      if [[ ${#ortholog_jobs[@]} -gt 0 ]]; then ortholog_jobs+=(--next-job); fi
      ortholog_jobs+=(
        --basis reference_species
        --dir_gene_family "${dir_gene_family}"
        --species_mapping_tree "${file_species_mapping_tree}"
        --dir_query_gene "${dir_query_gene}"
        --family_file "${file_selection}"
        --reference_species "${reference_species_resolved}"
        --dup_conf_score_threshold "${presence_absence_dup_conf_score_threshold}"
        --out_dup_conf "${file_reference_dup_conf}"
        --out_columns "${file_reference_columns}"
        --out_glyphs "${file_reference_glyphs}"
        --out_tree "${file_reference_tree}"
        --out_synteny "${file_reference_synteny}"
        --out_ufboot "${file_reference_ufboot}"
      )
      if [[ "${presence_absence_mark_terminal_losses}" == 1 ]]; then
        file_reference_losses="${summary_output_dir}/query2family_reference_gene_orthologs.terminal_losses.tsv"
        ortholog_jobs+=(--species_tree "${file_species_tree}" --out_terminal_losses "${file_reference_losses}")
      fi

      render_reference=1

    fi

    if [[ "${presence_absence_ortholog_basis}" == "query_gene" || "${presence_absence_ortholog_basis}" == "both" ]]; then
      local file_query_columns="${summary_output_dir}/query2family_query_gene_orthologs.columns.tsv"
      local file_query_glyphs="${summary_output_dir}/query2family_query_gene_orthologs.glyphs.tsv"
      local file_query_tree="${summary_output_dir}/query2family_query_gene_orthologs.tree.tsv"
      local file_query_synteny="${summary_output_dir}/query2family_query_gene_orthologs.synteny.tsv"
      local file_query_ufboot="${summary_output_dir}/query2family_query_gene_orthologs.ufboot.tsv"
      local file_query_dup_conf="${summary_output_dir}/query2family_query_gene_orthologs.dup_conf.tsv"
      local file_query_map="${summary_output_dir}/query2family_query_gene_orthologs.query_map.tsv"
      local file_query_pdf="${summary_output_dir}/query2family_query_gene_orthologs.pdf"
      local file_query_svg="${summary_output_dir}/query2family_query_gene_orthologs.svg"
      local file_query_long="${summary_output_dir}/query2family_query_gene_orthologs.long.tsv"
      local file_query_losses="${presence_absence_loss_table}"
      local query_input_args=(
        --family_manifest "${presence_absence_family_manifest}"
        --query_metadata "${presence_absence_query_metadata}"
        --query_selection "${presence_absence_query_selection}"
        --species_tree "${file_species_tree}"
        --target_species "${presence_absence_target_species}"
        --selection_species "${presence_absence_selection_species}"
        --query_label "${presence_absence_query_label}"
        --out_selection "${summary_output_dir}/query2family_query_gene_orthologs.selection.tsv"
        --out_overlap "${summary_output_dir}/query2family_query_gene_orthologs.overlap.tsv"
        --out_long "${file_query_long}"
        --dup_conf_score_threshold "${presence_absence_dup_conf_score_threshold}"
        --out_dup_conf "${file_query_dup_conf}"
      )

      if [[ ${#ortholog_jobs[@]} -gt 0 ]]; then ortholog_jobs+=(--next-job); fi
      ortholog_jobs+=(
        --basis query_gene
        --dir_gene_family "${dir_gene_family}"
        --species_mapping_tree "${file_species_mapping_tree}"
        --dir_query_gene "${dir_query_gene:-}"
        --family_file "${file_selection}"
        --out_columns "${file_query_columns}"
        --out_glyphs "${file_query_glyphs}"
        --out_tree "${file_query_tree}"
        --out_synteny "${file_query_synteny}"
        --out_ufboot "${file_query_ufboot}"
        --out_query_map "${file_query_map}"
        "${query_input_args[@]}"
      )
      if [[ "${presence_absence_mark_terminal_losses}" == 1 && -z "${file_query_losses}" ]]; then
        file_query_losses="${summary_output_dir}/query2family_query_gene_orthologs.terminal_losses.tsv"
        ortholog_jobs+=(--out_terminal_losses "${file_query_losses}")
      fi

      render_query=1

    fi
    if [[ ${#ortholog_jobs[@]} -gt 0 ]]; then
      gg_resource_event start "Ortholog summary"
      python "${gg_support_dir}/query_gene_orthologs.py" --batch "${ortholog_jobs[@]}"
      local file_labelled_mapping_tree="${summary_output_dir}/query2family_species_mapping.nwk"
      python "${gg_support_dir}/presence_absence_mapping.py" \
        "${file_species_mapping_tree}" "${file_labelled_mapping_tree}"
      file_species_mapping_tree="${file_labelled_mapping_tree}"
      gg_resource_event end "Ortholog summary"
    fi
    if [[ ${render_reference} -eq 1 ]]; then
      if [[ $(wc -l < "${file_reference_columns}") -gt 1 && $(wc -l < "${file_reference_glyphs}") -gt 1 ]]; then
        local reference_plot_args=(
          "${plot_common_args[@]}"
          --long_table="${file_plot_long}"
          --ortholog_column_table="${file_reference_columns}"
          --ortholog_glyph_table="${file_reference_glyphs}"
          --ortholog_tree_table="${file_reference_tree}"
          --ortholog_synteny_table="${file_reference_synteny}"
          --ortholog_ufboot_table="${file_reference_ufboot}"
          --ortholog_dup_conf_table="${file_reference_dup_conf}"
          --species_mapping_tree="${file_species_mapping_tree}"
          --ortholog_basis=reference_species
          --reference_species="${reference_species_resolved}"
          --dup_conf_score_threshold="${presence_absence_dup_conf_score_threshold}"
          --evidence_layout="${presence_absence_evidence_layout}"
          --glyph_height="${presence_absence_glyph_height}"
          --loss_table="${file_reference_losses}"
          --value=presence
          --out_pdf="${file_reference_pdf}"
          --out_svg="${file_reference_svg}"
        )
        if [[ ${#presence_plot_jobs[@]} -gt 0 ]]; then presence_plot_jobs+=(--next-plot); fi
        presence_plot_jobs+=("${reference_plot_args[@]}")
        presence_plot_count=$((presence_plot_count + 1))
      else
        echo "Skipping reference-gene ortholog plot because no mapped reference-gene glyphs were found."
      fi
    fi
    if [[ ${render_query} -eq 1 ]]; then
      if [[ $(wc -l < "${file_query_columns}") -gt 1 && $(wc -l < "${file_query_glyphs}") -gt 1 ]]; then
        local query_gene_plot_args=(
          "${plot_common_args[@]}"
          --long_table="${file_query_long}"
          --ortholog_column_table="${file_query_columns}"
          --ortholog_glyph_table="${file_query_glyphs}"
          --ortholog_tree_table="${file_query_tree}"
          --dup_conf_score_threshold="${presence_absence_dup_conf_score_threshold}"
          --ortholog_synteny_table="${file_query_synteny}"
          --ortholog_ufboot_table="${file_query_ufboot}"
          --ortholog_dup_conf_table="${file_query_dup_conf}"
          --species_mapping_tree="${file_species_mapping_tree}"
          --ortholog_basis=query_gene
          --evidence_layout="${presence_absence_evidence_layout}"
          --glyph_height="${presence_absence_glyph_height}"
          --loss_table="${file_query_losses}"
          --value=presence
          --out_pdf="${file_query_pdf}"
          --out_svg="${file_query_svg}"
        )
        if [[ ${#presence_plot_jobs[@]} -gt 0 ]]; then presence_plot_jobs+=(--next-plot); fi
        presence_plot_jobs+=("${query_gene_plot_args[@]}")
        presence_plot_count=$((presence_plot_count + 1))
      else
        if [[ -n "${presence_absence_loss_table}" ]]; then
          echo 'presence_absence_loss_table requires mapped query-gene ortholog columns and glyphs' >&2
          return 1
        fi
        echo "Skipping query-gene ortholog plot because no mapped query-anchor glyphs were found."
      fi
    fi
  fi
  if [[ ${#presence_plot_jobs[@]} -gt 0 ]]; then
    gg_resource_event start "Presence plots"
    if [[ ${presence_plot_count} -gt 1 ]]; then
      Rscript "${gg_support_dir}/plot_query2family_presence_absence.R" --batch "${presence_plot_jobs[@]}"
    else
      Rscript "${gg_support_dir}/plot_query2family_presence_absence.R" "${presence_plot_jobs[@]}"
    fi
    gg_resource_event end "Presence plots"
  fi
}

run_gene_family_database_for_source() {
  local database_needs_update=0
  local database_provenance_args=(
    --manifest "${summary_output_dir}/artifact_provenance/${gene_family_source}.gene_family_database.json"
    --step "gene_family_database"
    --family-id "${gene_family_source}"
    --logical-root "${gg_workspace_output_dir}/.gg_global_artifacts"
    --workspace-root "${gg_workspace_dir}"
    --input-gene-family-store "gene_family_outputs=${dir_gene_family}"
    --output "database=${file_gene_family_db}"
    --parameter "pgls_multiplicity=by_response_predictor_v1"
    --parameter "scan_inference_contract=analytical_bh_global_v1"
    --parameter "row_threshold=8000"
    --parameter "cutoff_stat=OCNany2spe,0.8"
    --parameter "reconciliation_import=${gene_family_database_reconciliation}"
  )
  if [[ "${gene_family_database_reconciliation}" == "1" ]]; then
    database_provenance_args+=(--input "reconciliation_species_tree=${reconciliation_species_tree}"
      --parameter "reconciliation_schema=generax_recphyloxml_v1")
    if [[ -n "${reconciliation_method_manifest}" ]]; then
      database_provenance_args+=(--input "reconciliation_method_manifest=${reconciliation_method_manifest}")
    fi
  fi
  if [[ "${gene_family_source}" == "orthogroup" && -n "${file_orthogroup_genecount_selected}" ]]; then
    database_provenance_args+=(
      --input "family_catalog=${file_orthogroup_genecount_selected}"
      --parameter "family_scope=selected_orthogroups_v1"
    )
  fi
  if [[ -n "${orthogroup_summary_selection}" ]]; then
    database_provenance_args+=(--orthogroup-store-selection "${orthogroup_summary_selection}"
      --parameter "orthogroup_selection_sha256=${scope_hash%% *}")
    local scope=${orthogroup_summary_audit_scope} profile=statistics-v1
    if [[ "${scope}" == auto ]]; then
      scope=$(python "${gg_support_dir}/scoped_summary_database.py" --audit-scope \
        "${summary_output_dir}/artifact_provenance/orthogroup.gene_family_database.json") || return $?
    fi
    if [[ "${scope}" == database ]]; then
      [[ "${gene_family_database_reconciliation}" == 1 ]] && profile=reconciliation-v1
      database_provenance_args+=(--parameter "database_input_profile=${profile}")
    fi
    local producer_archive="${orthogroup_summary_producer_inputs:-${gg_workspace_output_dir}/.gg_producer_inputs}"
    if [[ -e "${producer_archive}" || -L "${producer_archive}" ]]; then
      database_provenance_args+=(--input "producer_input_archive=${producer_archive}")
    fi
  fi
  gg_artifact_prepare_stage database_needs_update run_gene_family_database_build "${database_provenance_args[@]}" || return $?
  if [[ ${run_gene_family_database_build} -ne 1 ]]; then
    echo "Skipping database prep because run_gene_family_database_build=0."
    return 0
  fi
  if [[ ${database_needs_update} -ne 1 ]]; then
    echo "Skipping database prep because its artifact provenance is current or stale reuse was requested."
    return 0
  fi
  local provenance_report="${summary_output_dir}/${gene_family_source}_artifact_provenance_audit.tsv"
  local provenance_audit_args=(
    --logical-root "${dir_gene_family}"
    --workspace-root "${gg_workspace_dir}"
    --output-tsv "${provenance_report}"
    --report-detail exceptions
    --mode "${gene_family_source}"
    --workers "${GG_TASK_CPUS:-1}"
    --check-csubst-branches
  )
  if [[ -n "${orthogroup_summary_selection}" ]]; then
    provenance_audit_args+=(--archive-verification "${orthogroup_summary_archive_verification:-tracked}")
  fi
  if [[ "${gene_family_source}" == "query2family" ]]; then
    provenance_audit_args+=(--query-dir "${dir_query_gene}")
  fi
  provenance_audit_args+=(--stale-policy "${artifact_stale_policy:-stop}")
  local database_args=(
    --overwrite 1
    --dbpath "${file_gene_family_db}"
    --dir_gene_family "${dir_gene_family}"
    --dir_stat_tree "${dir_gene_family}/stat_tree"
    --dir_stat_branch "${dir_gene_family}/stat_branch"
    --dir_csubst_cb_prefix "${dir_gene_family}/csubst_cb_"
    --dir_csubst_aa_change "${dir_gene_family}/csubst_scan"
    --dir_csubst_aa_change_unit "${dir_gene_family}/csubst_scan_units"
    --row_threshold 8000
    --cutoff_stat "OCNany2spe,0.8"
    --ncpu "${GG_TASK_CPUS:-1}"
  )
  local pipeline_args=()
  if [[ "${gene_family_database_reconciliation}" == "1" ]]; then
    database_args+=(--reconciliation_species_tree "${reconciliation_species_tree}")
    if [[ -n "${reconciliation_method_manifest}" ]]; then
      database_args+=(--reconciliation_method_manifest "${reconciliation_method_manifest}")
    fi
  fi
  local argument
  for argument in "${provenance_audit_args[@]}"; do pipeline_args+=("--audit=${argument}"); done
  for argument in "${database_args[@]}"; do pipeline_args+=("--database=${argument}"); done
  for argument in "${database_provenance_args[@]}"; do pipeline_args+=("--record=${argument}"); done
  echo "Auditing and generating gene-family database: ${file_gene_family_db}"
  gg_resource_event start "Audited family database"
  python "${gg_support_dir}/gene_family_database_pipeline.py" "${pipeline_args[@]}"
  gg_resource_event end "Audited family database"

}

run_gene_annotation_database_for_source() {
  if [[ "${run_gene_annotation_database}" != "1" ]]; then return 0; fi
  local target="${dir_gene_family}/gg_orthogroup.annotated.db"
  local needs_update=0 input_lines input argument
  input_lines=$(python "${gg_support_dir}/gene_annotation_database.py" --manifest "${gene_annotation_manifest}" --list-inputs) || return $?
  local args=(
    --manifest "${summary_output_dir}/artifact_provenance/${gene_family_source}.gene_annotation_database.json"
    --step "gene_annotation_database" --family-id "${gene_family_source}"
    --logical-root "${gg_workspace_output_dir}/.gg_global_artifacts" --workspace-root "${gg_workspace_dir}"
    --input "source_database=${file_gene_family_db}" --input "annotation_manifest=${gene_annotation_manifest}"
    --parameter "annotation_schema=gene_annotation_database_v1"
    --output "database=${target}"
  )
  while IFS= read -r input; do args+=(--input "${input}"); done <<< "${input_lines}"
  gg_artifact_prepare_stage needs_update run_gene_annotation_database "${args[@]}" || return $?
  if [[ "${needs_update}" == "1" ]]; then
    # Python tempfile uses the configured runtime TMPDIR; there is no shared
    # gg_tmp_dir variable in the core bootstrap.
    local annotation_args=(--source-db "${file_gene_family_db}" --manifest "${gene_annotation_manifest}" --output-db "${target}")
    for argument in "${args[@]}"; do annotation_args+=("--record=${argument}"); done
    gg_resource_event start "Gene annotation database"
    python "${gg_support_dir}/gene_annotation_database.py" "${annotation_args[@]}" || return $?
    gg_resource_event end "Gene annotation database"
  fi
  file_gene_family_db="${target}"
}

run_reconciliation_summary_for_source() {
  if [[ "${run_reconciliation_summary}" != "1" ]]; then return 0; fi
  local out_dir="${summary_output_dir}/reconciliation"
  local needs_update=0
  local input_lines input
  input_lines=$(python "${gg_support_dir}/reconciliation_summary.py" --config "${reconciliation_summary_config}" --list-inputs) || return $?
  local args=(
    --manifest "${summary_output_dir}/artifact_provenance/${gene_family_source}.reconciliation_summary.json"
    --step "reconciliation_summary" --family-id "${gene_family_source}"
    --logical-root "${gg_workspace_output_dir}/.gg_global_artifacts" --workspace-root "${gg_workspace_dir}"
    --input "database=${file_gene_family_db}" --input "config=${reconciliation_summary_config}"
    --parameter "reconciliation_schema=generax_recphyloxml_v1"
    --parameter "expression_bh=within_branch_lineage_extinction_candidates_v1"
    --output "database=${out_dir}/reconciliation_summary.db"
    --output "branch_family=${out_dir}/branch_family.tsv"
    --output "branch_summary=${out_dir}/branch_summary.tsv"
    --output "manifest=${out_dir}/manifest.json"
  )
  while IFS= read -r input; do args+=(--input "${input}"); done <<< "${input_lines}"
  gg_artifact_prepare_stage needs_update run_reconciliation_summary "${args[@]}" || return $?
  if [[ "${needs_update}" != "1" ]]; then return 0; fi
  local summary_args=(--dbpath "${file_gene_family_db}" --config "${reconciliation_summary_config}" --output-dir "${out_dir}")
  local argument
  for argument in "${args[@]}"; do summary_args+=("--record=${argument}"); done
  gg_resource_event start "Reconciliation summary"
  python "${gg_support_dir}/reconciliation_summary.py" "${summary_args[@]}"
  gg_resource_event end "Reconciliation summary"
}

run_csubst_scan_aa_change_summary_for_source() {
  local aa_summary_tsv="${summary_output_dir}/${gene_family_source}_csubst_aa_change_min_support_2_summary.tsv"
  local aa_summary_prefix="${summary_output_dir}/${gene_family_source}_csubst_aa_change"
  local aa_summary_needs_update=0
  local aa_support_prefix="${aa_summary_prefix}_min_unit_support_${csubst_scan_summary_min_unit_support}_min_lineage_support_${csubst_scan_summary_min_lineage_support}"
  local aa_summary_provenance_args=(
    --manifest "${summary_output_dir}/artifact_provenance/${gene_family_source}.csubst_aa_change_summary.json"
    --step "csubst_aa_change_summary"
    --family-id "${gene_family_source}"
    --logical-root "${gg_workspace_output_dir}/.gg_global_artifacts"
    --workspace-root "${gg_workspace_dir}"
    --input "database=${file_gene_family_db}"
    --output "summary_tsv=${aa_summary_tsv}"
    --output "all_candidates_tsv=${aa_summary_prefix}_all_candidates_summary.tsv"
    --output "support_plot=${aa_summary_prefix}_min_support_2_support_significance_rate.pdf"
    --output "spectrum_plot=${aa_summary_prefix}_min_support_2_substitution_spectrum.pdf"
    --output "pvalue_plot=${aa_summary_prefix}_min_support_2_pvalue_qvalue_distributions.pdf"
    --output "filtered_summary=${aa_support_prefix}_summary.tsv"
    --output "filtered_support_plot=${aa_support_prefix}_support_significance_rate.pdf"
    --output "filtered_spectrum_plot=${aa_support_prefix}_substitution_spectrum.pdf"
    --output "filtered_pvalue_plot=${aa_support_prefix}_pvalue_qvalue_distributions.pdf"
    --output "filtered_manifest=${aa_support_prefix}_manifest.tsv"
    --optional-output "sensitivity_manifest=${aa_summary_prefix}_min_support_manifest.tsv"
    --parameter "primary_min_support=2"
    --parameter "min_unit_support=${csubst_scan_summary_min_unit_support}"
    --parameter "min_lineage_support=${csubst_scan_summary_min_lineage_support}"
    --parameter "scan_inference_contract=analytical_bh_global_v1"
    --parameter "support_bh_policy=bh_after_unit_and_lineage_support_filter_v1"
  )
  if [[ "${gene_family_source}" == "orthogroup" && -n "${file_orthogroup_genecount_annotated}" ]]; then
    aa_summary_provenance_args+=(--input "orthogroup_annotations=${file_orthogroup_genecount_annotated}")
  fi
  gg_artifact_prepare_stage aa_summary_needs_update run_csubst_scan_aa_change_summary "${aa_summary_provenance_args[@]}" || return $?
  if [[ ${run_csubst_scan_aa_change_summary} -ne 1 ]]; then
    echo "Skipping CSUBST scan summary because run_csubst_scan_aa_change_summary=0."
    return 0
  fi
  if [[ ${aa_summary_needs_update} -ne 1 ]]; then
    echo "Skipping CSUBST scan summary because its artifact provenance is current or stale reuse was requested."
    return 0
  fi
  if [[ ! -s "${file_gene_family_db}" ]]; then
    echo "Skipping CSUBST scan summary because gene-family database was not found: ${file_gene_family_db}"
    echo "Set run_gene_family_database_build=1 with run_csubst_scan_aa_change_summary=1 to refresh the database and generate CSUBST scan summaries in one run."
    return 0
  fi
  echo "Generating CSUBST scan AA-change summary for gene_family_source=${gene_family_source}: ${file_gene_family_db}"
  local summary_args=(
    --dbpath "${file_gene_family_db}"
    --out_prefix "${aa_summary_prefix}"
    --out_tsv "${aa_summary_tsv}"
    --min_unit_support "${csubst_scan_summary_min_unit_support}"
    --min_lineage_support "${csubst_scan_summary_min_lineage_support}"
  )
  if [[ "${gene_family_source}" == "orthogroup" ]]; then
    if [[ -n "${file_orthogroup_genecount_annotated}" ]]; then
      echo "Adding representative best-hit annotations from: ${file_orthogroup_genecount_annotated}"
      summary_args+=(--orthogroup_annotation_tsv "${file_orthogroup_genecount_annotated}")
    else
      echo "Orthogroup annotated gene-count table was not found; writing CSUBST summaries without besthit columns."
    fi
  fi
  gg_resource_event start "CSUBST scan summary"
  python "${gg_support_dir}/plot_csubst_aa_change_summary.py" "${summary_args[@]}"
  gg_artifact_record "${aa_summary_provenance_args[@]}"
  gg_resource_event end "CSUBST scan summary"
}

run_csubst_scan_candidate_sites_for_source() {
  if [[ ${run_csubst_scan_candidate_sites} -ne 1 ]]; then
    echo "Skipping CSUBST scan candidate sites because run_csubst_scan_candidate_sites=0."
    return 0
  fi
  local candidate_trait_file="${csubst_site_trait_file}"
  if [[ "${candidate_trait_file}" == "auto" ]]; then
    candidate_trait_file="${gg_workspace_input_dir}/species_trait/species_trait.tsv"
  fi
  if [[ ! -s "${candidate_trait_file}" ]]; then
    echo "CSUBST scan candidate-site trait table was not found: ${candidate_trait_file}" >&2
    return 1
  fi
  echo "Packaging significant CSUBST scan candidates for gene_family_source=${gene_family_source}."
  gg_resource_event start "CSUBST candidate packaging"
  python "${gg_support_dir}/csubst_scan_candidate_sites.py" \
    --summary_prefix "${summary_output_dir}/${gene_family_source}_csubst_aa_change" \
    --dir_orthogroup "${dir_gene_family}" \
    --file_trait "${candidate_trait_file}" \
    --out_dir "${summary_output_dir}" \
    --min_support "${csubst_scan_candidate_sites_min_support}" \
    --min_lineage_support "${csubst_scan_candidate_sites_min_lineage_support}" \
    --probability_column "${csubst_scan_candidate_sites_probability_column}" \
    --probability_threshold "${csubst_scan_candidate_sites_probability_threshold}" \
    --max_candidates "${csubst_scan_candidate_sites_max_candidates}" \
    --ncpu "${GG_TASK_CPUS:-1}" \
    --csubst_nonsyn_recode "${csubst_site_nonsyn_recode}" \
    --pdb "${csubst_scan_candidate_sites_pdb}"
  gg_resource_event end "CSUBST candidate packaging"
}

run_hgt_summary_for_source() {
  if [[ ${run_hgt_candidate_summary} -ne 1 && ${run_hgt_summary_plots} -ne 1 ]]; then
    echo "Skipping HGT summary because run_hgt_candidate_summary=0 and run_hgt_summary_plots=0."
    return 0
  fi
  gg_resource_event start "HGT summary"
  echo "Running HGT summary for gene_family_source=${gene_family_source}."
  hgt_retained_context="${scoped_retained_context:-}" \
  hgt_summary_checkpoint_dir="${scoped_checkpoint_dir:-}" \
  hgt_summary_checkpoint_source="${scoped_checkpoint_source:-}" \
  hgt_gene_family_dir="${dir_gene_family}" \
  hgt_gene_family_mode="${gene_family_source}" \
  hgt_db_path="${file_gene_family_db}" \
  hgt_orthogroup_store_selection="${orthogroup_summary_selection}" \
  hgt_output_dir="${hgt_summary_output_dir}" \
  run_hgt_eval="${run_hgt_candidate_summary}" \
  run_hgt_plot="${run_hgt_summary_plots}" \
  run_hgt_focus="${run_hgt_trait_focus}" \
  hgt_use_taxonomy_db="${hgt_summary_use_taxonomy_db:-1}" \
  hgt_contamination_dir="${hgt_summary_contamination_dir:-}" \
  hgt_taxonomy_flow_rank="${hgt_summary_taxonomy_flow_rank:-phylum}" \
  hgt_taxonomy_flow_max_categories="${hgt_summary_taxonomy_flow_max_categories:-12}" \
  hgt_species_tree="${hgt_summary_species_tree:-auto}" \
  hgt_species_trait="${hgt_summary_species_trait:-auto}" \
  hgt_focus_event_tsv="${hgt_summary_focus_event_tsv:-auto}" \
  hgt_focus_event_gene_tsv="${hgt_summary_focus_event_gene_tsv:-auto}" \
  hgt_focus_filter_audit_tsv="${hgt_summary_focus_filter_audit_tsv:-}" \
  hgt_focus_context_annotations_tsv="${hgt_summary_focus_context_annotations_tsv:-}" \
  hgt_focus_nonself_taxonomy_tsv="${hgt_summary_focus_nonself_taxonomy_tsv:-}" \
  hgt_focus_require_shared_pfam="${hgt_summary_focus_require_shared_pfam:-1}" \
  hgt_focus_allow_both_no_pfam="${hgt_summary_focus_allow_both_no_pfam:-0}" \
  hgt_focus_min_shared_pfam_coverage="${hgt_summary_focus_min_shared_pfam_coverage:-0.5}" \
  hgt_focus_require_length_ratio="${hgt_summary_focus_require_length_ratio:-1}" \
  hgt_focus_min_length_ratio="${hgt_summary_focus_min_length_ratio:-0.5}" \
  hgt_focus_direction_filter="${hgt_summary_focus_direction_filter:-off}" \
  hgt_focus_direction_rules="${hgt_summary_focus_direction_rules:-}" \
  hgt_focus_species_taxonomy="${hgt_summary_focus_species_taxonomy:-auto}" \
  hgt_transfer_tree_max_edges="${hgt_summary_transfer_tree_max_edges:-200}" \
  hgt_transfer_arrow_alpha="${hgt_summary_transfer_arrow_alpha:-0.55}" \
  hgt_plot_scope="${hgt_summary_plot_scope:-all}" \
  hgt_plot_workers="${hgt_summary_plot_workers:-auto}" \
  hgt_tree_width_mm="${hgt_summary_tree_width_mm:-60}" \
  hgt_promoter_bp="${hgt_summary_promoter_bp:-2000}" \
  hgt_fimo_qvalue="${hgt_summary_fimo_qvalue:-0.05}" \
    bash "${gg_core_dir}/gg_hgt_core.sh"
  gg_resource_event end "HGT summary"
}

run_csubst_site_convergence_summary_for_source() {
  local resolved_trait_file="${csubst_site_trait_file}"
  local resolved_orthofinder_dir="${csubst_site_orthofinder_dir}"
  local csubst_site_needs_update=0
  if [[ "${resolved_trait_file}" == "auto" ]]; then
    resolved_trait_file="${gg_workspace_input_dir}/species_trait/species_trait.tsv"
  fi
  if [[ "${resolved_orthofinder_dir}" == "auto" ]]; then
    resolved_orthofinder_dir="${gg_workspace_output_dir}/orthofinder"
  fi
  local csubst_site_provenance_args=(
    --manifest "${summary_output_dir}/artifact_provenance/${gene_family_source}.csubst_site.json"
    --step "csubst_site"
    --family-id "${gene_family_source}"
    --logical-root "${gg_workspace_output_dir}/.gg_global_artifacts"
    --workspace-root "${gg_workspace_dir}"
    --input-gene-family-store "gene_family_outputs=${dir_gene_family}"
    --input "trait=${resolved_trait_file}"
    --input "orthofinder=${resolved_orthofinder_dir}"
    --input "csubst_site_wrapper=${gg_support_dir}/csubst_site_wrapper.py"
    --output "result_directory=${csubst_site_output_dir}"
    --parameter "arity_range=${csubst_site_arity_range}"
    --parameter "trait=${csubst_site_trait}"
    --parameter "skip_lower_order=${csubst_site_skip_lower_order}"
    --parameter "min_fg_stem_ratio=${csubst_site_min_fg_stem_ratio}"
    --parameter "min_OCNany2spe=${csubst_site_min_ocn_any2spe}"
    --parameter "min_omegaCany2spe=${csubst_site_min_omega_c_any2spe}"
    --parameter "min_OCNCoD=${csubst_site_min_ocn_cod}"
    --parameter "max_per_K=${csubst_site_max_candidates_per_arity}"
    --parameter "max_per_og=${csubst_site_max_candidates_per_orthogroup}"
    --parameter "nonsyn_recode=${csubst_site_nonsyn_recode}"
  )
  gg_artifact_add_input_if_present csubst_site_provenance_args "species_trait_metadata" "${resolved_trait_file}.metadata.json"
  csubst_site_provenance_args+=(--input "species_trait_contract=${gg_support_dir}/species_trait_contract.py" --input "gbif_contract=${gg_support_dir}/gbif_observations.py")
  gg_artifact_prepare_stage csubst_site_needs_update run_csubst_site_convergence_summary "${csubst_site_provenance_args[@]}" || return $?
  if [[ ${run_csubst_site_convergence_summary} -ne 1 ]]; then
    echo "Skipping convergent-site summary because run_csubst_site_convergence_summary=0."
    return 0
  fi
  if [[ ${csubst_site_needs_update} -ne 1 ]]; then
    echo "Skipping convergent-site summary because its artifact provenance is current or stale reuse was requested."
    return 0
  fi
  gg_resource_event start "Convergent site summary"
  echo "Running convergent-site summary for gene_family_source=${gene_family_source}."
  (
    local csubst_site_work_dir
    ensure_parent_dir "${csubst_site_output_dir}"
    csubst_site_work_dir=$(mktemp -d "${csubst_site_output_dir}.rebuild.XXXXXX") || exit $?
    trap 'rm -rf -- "${csubst_site_work_dir}"' EXIT
    mkdir "${csubst_site_work_dir}/results" || exit $?
    dir_orthogroup="${dir_gene_family}" \
    dir_orthofinder="${csubst_site_orthofinder_dir}" \
    dir_out="${csubst_site_work_dir}/results" \
    file_trait="${csubst_site_trait_file}" \
    arity_range="${csubst_site_arity_range}" \
    trait="${csubst_site_trait}" \
    skip_lower_order="${csubst_site_skip_lower_order}" \
    min_fg_stem_ratio="${csubst_site_min_fg_stem_ratio}" \
    min_OCNany2spe="${csubst_site_min_ocn_any2spe}" \
    min_omegaCany2spe="${csubst_site_min_omega_c_any2spe}" \
    min_OCNCoD="${csubst_site_min_ocn_cod}" \
    max_per_K="${csubst_site_max_candidates_per_arity}" \
    max_per_og="${csubst_site_max_candidates_per_orthogroup}" \
    csubst_nonsyn_recode="${csubst_site_nonsyn_recode}" \
      bash "${gg_core_dir}/gg_convergent_sites_core.sh" || exit $?
    mv_out_bundle "${csubst_site_work_dir}/results" "${csubst_site_output_dir}" || exit $?
  ) || return $?
  gg_artifact_record "${csubst_site_provenance_args[@]}"
  gg_resource_event end "Convergent site summary"
}

echo "gene_family_source=${gene_family_source}"
echo "dir_gene_family=${dir_gene_family}"
echo "summary_output_dir=${summary_output_dir}"

# Species taxonomy uses the current input set and preserves completed output on failure.
if [[ ${run_species_taxonomy} -eq 1 ]]; then
  gg_resource_event start "Species taxonomy"
  ensure_ete_taxonomy_db "${gg_workspace_dir}" || exit 1
  python "${gg_support_dir}/species_taxonomy.py" \
    --workspace "${gg_workspace_dir}" \
    --species-tree "${taxonomy_species_tree}" \
    --ranks "${taxonomy_ranks}" \
    --plot-clades "${taxonomy_plot_clades}" \
    --taxid-map "${taxonomy_taxid_map}" \
    --taxid-override "${taxonomy_taxid_override}" || exit $?
  gg_resource_event end "Species taxonomy"
fi

run_family_completion_summary_for_source
run_presence_absence_summary_for_source
scoped_checkpoint_dir=""
scoped_checkpoint_source="${orthogroup_summary_database_source}"
if [[ -n "${orthogroup_summary_selection}" ]]; then
  scoped_checkpoint_dir="${summary_output_dir}"
  GG_SCOPED_SUMMARY_RUN_ID=$(python -c 'import uuid; print(uuid.uuid4().hex)') || exit $?
  export GG_SCOPED_SUMMARY_RUN_ID
fi
if [[ -z "${orthogroup_summary_database_source}" ]]; then
  if [[ -n "${scoped_checkpoint_dir}" ]]; then
    python "${gg_support_dir}/scoped_summary_progress.py" "${scoped_checkpoint_dir}" building_database --start
  fi
  run_gene_family_database_for_source
  if [[ -n "${scoped_checkpoint_dir}" ]]; then
    scoped_checkpoint_source=$(python "${gg_support_dir}/scoped_summary_progress.py" "${scoped_checkpoint_dir}" database_source) || exit $?
  fi
fi
if [[ -n "${scoped_checkpoint_dir}" ]]; then
  scoped_checkpoint_options=()
  if [[ -n "${orthogroup_summary_database_source}" ]]; then
    scoped_checkpoint_options+=(--start)
    if [[ "${orthogroup_summary_resume_hgt}" == 1 ]]; then
      scoped_retained_context=$(python "${gg_support_dir}/scoped_summary_progress.py" "${scoped_checkpoint_dir}" retained_context --source "${scoped_checkpoint_source}") || exit $?
      if [[ -n "${scoped_retained_context}" ]]; then scoped_checkpoint_options+=(--retained "${scoped_retained_context}"); fi
    fi
  fi
  scoped_phase=database_ready
  if [[ "${run_hgt_candidate_summary}" == 0 && "${run_hgt_summary_plots}" == 0 ]]; then scoped_phase=complete; fi
  python "${gg_support_dir}/scoped_summary_progress.py" "${scoped_checkpoint_dir}" "${scoped_phase}" --source "${scoped_checkpoint_source}" "${scoped_checkpoint_options[@]}"
fi
run_gene_annotation_database_for_source
run_reconciliation_summary_for_source
run_csubst_scan_aa_change_summary_for_source
run_csubst_scan_candidate_sites_for_source
run_hgt_summary_for_source
run_csubst_site_convergence_summary_for_source

echo "$(date): Exiting Singularity environment"
