#!/usr/bin/env bash
set -euo pipefail

# Unified genome evolution pipeline (single-file form).
# Former inline stages are now written directly in this file.

gg_core_bootstrap="/script/support/gg_core_bootstrap.sh"
if [[ ! -s "${gg_core_bootstrap}" ]]; then
  gg_core_bootstrap="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)/../support/gg_core_bootstrap.sh"
fi
# shellcheck disable=SC1090
source "${gg_core_bootstrap}"
unset gg_core_bootstrap
gg_source_common_params_from_core "${BASH_SOURCE[0]:-$0}"

#run a busco analysis for all species in species_cds and extract shared complete BUSCO genes among all species.
#then make cds fasta files including all species' cds sequenes for each BUSCO genes and make alignment
#then concatenate all fasta files for further downstream analysis -> task = trimal in gg_species_tree.

### Start: Job-supplied configuration ###

# Configuration variables are provided by gg_genome_evolution_entrypoint.sh.
genome_evolution_mode="${genome_evolution_mode:-all}"
run_pairwise_synteny="${run_pairwise_synteny:-0}"
run_wgd_ssd="${run_wgd_ssd:-0}"
wgd_genomes_file="${wgd_genomes_file:-}"
wgd_species_tree="${wgd_species_tree:-}"
wgd_counts_file="${wgd_counts_file:-}"
wgd_members_file="${wgd_members_file:-}"
wgd_count_bootstrap="${wgd_count_bootstrap:-199}"
wgd_count_bootstrap_workers="${wgd_count_bootstrap_workers:-1}"
wgd_count_bootstrap_checkpoint="${wgd_count_bootstrap_checkpoint:-}"
wgd_count_fit_checkpoint="${wgd_count_fit_checkpoint:-}"
wgd_count_scan_workers="${wgd_count_scan_workers:-1}"
wgd_count_memory_gb="${wgd_count_memory_gb:-0}"
wgd_count_family_batch_size="${wgd_count_family_batch_size:-0}"
wgd_count_joint_refine="${wgd_count_joint_refine:-0}"
wgd_count_joint_null_draws="${wgd_count_joint_null_draws:-0}"
wgd_count_joint_search="${wgd_count_joint_search:-exhaustive}"
wgd_count_joint_screen_branches="${wgd_count_joint_screen_branches:-24}"
wgd_count_max_joint_events="${wgd_count_max_joint_events:-1}"
wgd_count_relaxed_hyper_iterations="${wgd_count_relaxed_hyper_iterations:-0}"
wgd_count_copy_number_cap="${wgd_count_copy_number_cap:-0}"
wgd_count_copy_number_cap_mode="${wgd_count_copy_number_cap_mode:-clip}"
wgd_count_background_adequacy_draws="${wgd_count_background_adequacy_draws:-0}"
wgd_count_detection_tsv="${wgd_count_detection_tsv:-}"
wgd_count_og_detection="${wgd_count_og_detection:-}"
wgd_count_og_panel_fraction="${wgd_count_og_panel_fraction:-0.2}"
wgd_count_busco_detection="${wgd_count_busco_detection:-}"
wgd_count_busco_manifest="${wgd_count_busco_manifest:-}"
wgd_count_rate_model="${wgd_count_rate_model:-}"
wgd_count_rate_groups_tsv="${wgd_count_rate_groups_tsv:-}"
wgd_count_fixed_events_tsv="${wgd_count_fixed_events_tsv:-}"
wgd_count_overlay_table="${wgd_count_overlay_table:-}"
wgd_count_overlay_model="${wgd_count_overlay_model:-}"
wgd_count_event_fractions="${wgd_count_event_fractions:-}"
wgd_count_family_gamma_shape="${wgd_count_family_gamma_shape:-}"
wgd_alpha="${wgd_alpha:-0.05}"
wgd_gene_trees_file="${wgd_gene_trees_file:-}"
wgd_age_weighting="${wgd_age_weighting:-auto}"
wgd_duplication_taxon_holdout="${wgd_duplication_taxon_holdout:-0}"
wgd_duplication_coverage_audit="${wgd_duplication_coverage_audit:-0}"
wgd_duplication_root_audit="${wgd_duplication_root_audit:-0}"
wgd_duplication_copy_split_audit="${wgd_duplication_copy_split_audit:-0}"
wgd_duplication_family_panels="${wgd_duplication_family_panels:-0}"
wgd_cross_synteny_file="${wgd_cross_synteny_file:-}"
wgd_depth_reference_mode="${wgd_depth_reference_mode:-if_available}"
wgd_depth_genomes_file="${wgd_depth_genomes_file:-}"
wgd_depth_synteny_file="${wgd_depth_synteny_file:-}"
wgd_cross_orientation_audit="${wgd_cross_orientation_audit:-0}"
wgd_cross_two_region_holdout="${wgd_cross_two_region_holdout:-0}"
wgd_cross_window_offset="${wgd_cross_window_offset:-0}"
wgd_cross_require_unique_phase="${wgd_cross_require_unique_phase:-0}"
wgd_cross_require_both_orientations="${wgd_cross_require_both_orientations:-0}"
wgd_cross_ks_cds_file="${wgd_cross_ks_cds_file:-}"
wgd_cross_ks_reuse_summary="${wgd_cross_ks_reuse_summary:-}"
wgd_max_ks_quartets="${wgd_max_ks_quartets:-0}"
wgd_max_ks_outgroup_families="${wgd_max_ks_outgroup_families:-0}"
wgd_max_terminal_ks_families="${wgd_max_terminal_ks_families:-0}"
wgd_ks_component_holdout="${wgd_ks_component_holdout:-0}"
wgd_ks_sister_panels="${wgd_ks_sister_panels:-0}"
wgd_ks_rooted_copies="${wgd_ks_rooted_copies:-0}"
wgd_cross_ks_method="${wgd_cross_ks_method:-yn00}"
wgd_cross_tree_support_file="${wgd_cross_tree_support_file:-}"
wgd_min_cross_windows="${wgd_min_cross_windows:-3}"
wgd_min_duplication_score="${wgd_min_duplication_score:-0.01}"
wgd_ks_bootstrap="${wgd_ks_bootstrap:-199}"
wgd_seed="${wgd_seed:-1}"
wgd_max_pairs="${wgd_max_pairs:-5000}"
wgd_max_ks_families="${wgd_max_ks_families:-500}"
wgd_max_count_families="${wgd_max_count_families:-10000}"
wgd_diagonal_bound="${wgd_diagonal_bound:-300}"
wgd_min_coverage="${wgd_min_coverage:-0.2}"
wgd_min_blocks="${wgd_min_blocks:-3}"
wgd_max_states="${wgd_max_states:-256}"
wgd_max_iterations="${wgd_max_iterations:-200}"
wgd_multiplicity="${wgd_multiplicity:-2}"
run_subgenome_dominance="${run_subgenome_dominance:-0}"
subgenome_manifest="${subgenome_manifest:-}"
subgenome_bootstrap_replicates="${subgenome_bootstrap_replicates:-2000}"
subgenome_permutation_replicates="${subgenome_permutation_replicates:-100000}"
subgenome_exact_max_states="${subgenome_exact_max_states:-262144}"
subgenome_seed="${subgenome_seed:-1}"
subgenome_plot_config="${subgenome_plot_config:-}"
synteny_plot_only="${synteny_plot_only:-0}"
synteny_pairs_file="${synteny_pairs_file:-}"
synteny_sequence_mode="${synteny_sequence_mode:-auto}"
synteny_cscore="${synteny_cscore:-0.7}"
synteny_min_anchors="${synteny_min_anchors:-4}"
synteny_search_distance="${synteny_search_distance:-20}"
synteny_minimum_mapping_fraction="${synteny_minimum_mapping_fraction:-1}"
synteny_plot_formats="${synteny_plot_formats:-pdf,svg,png}"
synteny_karyotype_sort="${synteny_karyotype_sort:-both_length}"
synteny_karyotype_panels_file="${synteny_karyotype_panels_file:-}"
synteny_karyotype_color="${synteny_karyotype_color:-chromosome}"
synteny_karyotype_scale="${synteny_karyotype_scale:-shared}"
synteny_karyotype_track_order="${synteny_karyotype_track_order:-target-query}"
synteny_dotplot_color="${synteny_dotplot_color:-orientation}"
synteny_dotplot_panels_file="${synteny_dotplot_panels_file:-}"
synteny_dotplot_min_length="${synteny_dotplot_min_length:-1000000}"
synteny_dotplot_sort="${synteny_dotplot_sort:-homoeolog}"
synteny_ds_color_max="${synteny_ds_color_max:-2}"
case "${genome_evolution_mode}" in
  all|species_tree|orthogroups|orthogroup_selection) ;;
  synteny) run_pairwise_synteny=1 ;;
  subgenome) run_subgenome_dominance=1 ;;
  wgd) run_wgd_ssd=1 ;;
  *) echo "genome_evolution_mode must be all, species_tree, orthogroups, orthogroup_selection, synteny, subgenome or wgd" >&2; exit 2 ;;
esac
for synteny_flag in run_pairwise_synteny synteny_plot_only run_subgenome_dominance run_wgd_ssd; do
  case "${!synteny_flag}" in
    0|1) ;;
    *) echo "${synteny_flag} must be 0 or 1" >&2; exit 2 ;;
  esac
done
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

representative_inputs="${representative_inputs:-${GG_COMMON_REPRESENTATIVE_INPUTS:-}}"
representative_map=""
representative_map_args=()
genetic_code="${genetic_code:-${GG_COMMON_GENETIC_CODE:-1}}"
input_sequence_mode="${input_sequence_mode:-${GG_COMMON_INPUT_SEQUENCE_MODE:-cds}}"
busco_lineage="${busco_lineage:-${GG_COMMON_BUSCO_LINEAGE:-auto}}"
species_busco_parallel_jobs="${species_busco_parallel_jobs:-auto}"
species_busco_memory_gb_per_job="${species_busco_memory_gb_per_job:-4}"
species_tree_busco_duplicate_policy="${species_tree_busco_duplicate_policy:-exclude}"
case "${species_tree_busco_duplicate_policy}" in
  exclude) ;;
  best_score)
    if [[ ${strictly_single_copy_only:-0} -eq 1 ]]; then
      echo "species_tree_busco_duplicate_policy=best_score conflicts with strictly_single_copy_only=1." >&2
      exit 2
    fi
    ;;
  *)
    echo "Invalid species_tree_busco_duplicate_policy=${species_tree_busco_duplicate_policy}; expected exclude or best_score." >&2
    exit 2
    ;;
esac
species_tree_rooting="${species_tree_rooting:-taxonomy}"
species_tree_topology_constraint="${species_tree_topology_constraint:-}"
species_tree_topology_constraint_scope="${species_tree_topology_constraint_scope:-complete}"
species_tree_iqtree_taxa="${species_tree_iqtree_taxa:-}"
for species_tree_path_variable in species_tree_topology_constraint species_tree_iqtree_taxa; do
  case "${!species_tree_path_variable}" in
    ""|/*) ;;
    *) printf -v "${species_tree_path_variable}" '%s' "${PWD}/${!species_tree_path_variable}" ;;
  esac
done
case "${species_tree_topology_constraint_scope}" in
  complete|partial) ;;
  *) echo "species_tree_topology_constraint_scope must be complete or partial" >&2; exit 2 ;;
esac
for species_tree_path_variable in species_tree_topology_constraint species_tree_iqtree_taxa; do
  if [[ -n "${!species_tree_path_variable}" && ! -s "${!species_tree_path_variable}" ]]; then
    echo "${species_tree_path_variable} must name an existing nonempty file" >&2; exit 2
  fi
done
annotation_species="${annotation_species:-${GG_COMMON_REFERENCE_SPECIES:-auto}}"
species_label_parser="${species_label_parser:-${GG_COMMON_SPECIES_LABEL_PARSER:-extended-taxonomic}}"
species_label_regex="${species_label_regex:-${GG_COMMON_SPECIES_LABEL_REGEX:-}}"
species_label_map_tsv="${species_label_map_tsv:-${GG_COMMON_SPECIES_LABEL_MAP_TSV:-}}"
reconciliation_duplication_cost="${reconciliation_duplication_cost:-1.5}"
reconciliation_loss_cost="${reconciliation_loss_cost:-1}"
omark_db_path="${omark_db_path:-auto}"
species_tree_output_storage=$(printf '%s' "${species_tree_output_storage:-${GG_COMMON_SPECIES_TREE_OUTPUT_STORAGE:-zip}}" | tr '[:upper:]' '[:lower:]')
species_tree_zip_compression=$(printf '%s' "${species_tree_zip_compression:-${GG_COMMON_SPECIES_TREE_ZIP_COMPRESSION:-adaptive}}" | tr '[:upper:]' '[:lower:]')
species_tree_zip_compression_level="${species_tree_zip_compression_level:-${GG_COMMON_SPECIES_TREE_ZIP_COMPRESSION_LEVEL:-6}}"
run_cds_translation="${run_cds_translation:-1}"
run_species_omark="${run_species_omark:-0}"
run_build_species_busco_summary="${run_build_species_busco_summary:-1}"
run_build_species_omark_summary="${run_build_species_omark_summary:-1}"
run_extract_species_tree_fasta="${run_extract_species_tree_fasta:-1}"
run_single_copy_ortholog_decay_plot="${run_single_copy_ortholog_decay_plot:-1}"
run_self_fractionation_bias="${run_self_fractionation_bias:-0}"
self_fractionation_bias_table="${self_fractionation_bias_table:-}"
orthogroup_decay_replicates="${orthogroup_decay_replicates:-1000}"
orthogroup_decay_species_counts="${orthogroup_decay_species_counts:-auto}"
orthogroup_decay_seed="${orthogroup_decay_seed:-1}"
orthofinder_core_filters="${orthofinder_core_filters:-busco_complete_pct:ge:80,num_seq:le:100000}"
orthofinder_core_rank="${orthofinder_core_rank:-num_seq:asc,busco_complete_pct:desc}"
orthofinder_core_method="${orthofinder_core_method:-max-pd}"
orthofinder_algorithm_threads="${orthofinder_algorithm_threads:-auto}"
orthofinder_memory_gb_per_thread="${orthofinder_memory_gb_per_thread:-4}"
orthofinder_binary="${orthofinder_binary:-orthofinder}"
orthofinder_source_manifest="${orthofinder_source_manifest:-}"
genome_parallel_jobs="${genome_parallel_jobs:-auto}"
species_tree_busco_copy_policy="${species_tree_busco_copy_policy:-single-copy}"
case "${species_tree_busco_copy_policy}" in
  single-copy) ;;
  best-score)
    if [[ ${strictly_single_copy_only:-0} -eq 1 ]]; then
      echo "best-score BUSCO representatives require strictly_single_copy_only=0" >&2
      exit 2
    fi
    ;;
  *) echo "species_tree_busco_copy_policy must be single-copy or best-score" >&2; exit 2 ;;
esac
if [[ "${species_tree_busco_duplicate_policy}" == "best_score" && "${species_tree_busco_copy_policy}" == "best-score" ]]; then
  echo "species_tree_busco_duplicate_policy=best_score conflicts with species_tree_busco_copy_policy=best-score." >&2
  exit 2
fi
genome_parallel_memory_gb_per_job="${genome_parallel_memory_gb_per_job:-2}"
run_busco_dupaware_extract_fasta="${run_busco_dupaware_extract_fasta:-0}"
run_busco_dupaware_mafft="${run_busco_dupaware_mafft:-0}"
run_busco_dupaware_trimal="${run_busco_dupaware_trimal:-0}"
run_busco_dupaware_iqtree_dna="${run_busco_dupaware_iqtree_dna:-0}"
run_busco_dupaware_iqtree_pep="${run_busco_dupaware_iqtree_pep:-0}"
run_busco_dupaware_reconciliation_root_dna="${run_busco_dupaware_reconciliation_root_dna:-0}"
run_busco_dupaware_reconciliation_root_pep="${run_busco_dupaware_reconciliation_root_pep:-0}"
run_busco_dupaware_root_dna="${run_busco_dupaware_root_dna:-0}"
run_busco_dupaware_root_pep="${run_busco_dupaware_root_pep:-0}"
run_busco_dupaware_grampa_dna="${run_busco_dupaware_grampa_dna:-0}"
run_busco_dupaware_grampa_pep="${run_busco_dupaware_grampa_pep:-0}"
mcmctree_divergence_time_constraints_str="${mcmctree_divergence_time_constraints_str:-}"
mcmctree_calibration_manifest="${mcmctree_calibration_manifest:-}"
run_mcmctree_calibration_diagnostics="${run_mcmctree_calibration_diagnostics:-0}"
mcmctree_calibration_diagnostic_chains="${mcmctree_calibration_diagnostic_chains:-4}"
mcmctree_calibration_diagnostic_seed="${mcmctree_calibration_diagnostic_seed:-1729}"
grampa_h1="${grampa_h1:-}"
grampa_locus_model="${grampa_locus_model:-}"
grampa_locus_species_tree="${grampa_locus_species_tree:-}"
grampa_locus_h2="${grampa_locus_h2:-}"
grampa_locus_bootstrap="${grampa_locus_bootstrap:-0}"
grampa_locus_null_calibration="${grampa_locus_null_calibration:-plug-in}"
target_branch_go="${target_branch_go:-}"
go_enrichment_method="${go_enrichment_method:-event}"
go_family_alpha="${go_family_alpha:-0.05}"
go_fixed_universe_file="${go_fixed_universe_file:-}"
case "${go_enrichment_method}" in
  event|event_all_go|cafe_branch_flags|cafe_branch_flags_all_go) ;;
  *) echo "Invalid go_enrichment_method: ${go_enrichment_method}" >&2; exit 1 ;;
esac
orthogroup_copy_number_max_size_differential="${orthogroup_copy_number_max_size_differential:-9999999}"
run_orthogroup_copy_number_trait_selection="${run_orthogroup_copy_number_trait_selection:-0}"
orthogroup_copy_number_trait_selection_folds="${orthogroup_copy_number_trait_selection_folds:-}"
orthogroup_copy_number_trait_selection_strengths="${orthogroup_copy_number_trait_selection_strengths:-1,0.1,0.01}"
orthogroup_copy_number_trait_selection_l1_ratios="${orthogroup_copy_number_trait_selection_l1_ratios:-1,0.5}"
orthogroup_copy_number_trait_selection_prediction="${orthogroup_copy_number_trait_selection_prediction:-conditional}"
run_orthogroup_copy_number_trait_pgls="${run_orthogroup_copy_number_trait_pgls:-0}"
orthogroup_copy_number_trait="${orthogroup_copy_number_trait:-all}"
orthogroup_copy_number_trait_response_families="${orthogroup_copy_number_trait_response_families:-}"
orthogroup_copy_number_trait_min_species="${orthogroup_copy_number_trait_min_species:-4}"
orthogroup_copy_number_trait_family_ids="${orthogroup_copy_number_trait_family_ids:-}"
orthogroup_copy_number_trait_family_file="${orthogroup_copy_number_trait_family_file:-}"
orthogroup_copy_number_trait_max_families="${orthogroup_copy_number_trait_max_families:-all}"
orthogroup_copy_number_trait_p_adjust_method="${orthogroup_copy_number_trait_p_adjust_method:-BH}"
orthogroup_copy_number_trait_alpha="${orthogroup_copy_number_trait_alpha:-0.05}"
orthogroup_copy_number_trait_plot_top_n="${orthogroup_copy_number_trait_plot_top_n:-50}"
run_copy_number_quality_diagnostics="${run_copy_number_quality_diagnostics:-0}"
copy_number_quality_busco_table="${copy_number_quality_busco_table:-auto}"
copy_number_quality_high_completeness="${copy_number_quality_high_completeness:-95}"
copy_number_quality_correlation_method="${copy_number_quality_correlation_method:-spearman}"
copy_number_quality_sensitivity="${copy_number_quality_sensitivity:-1}"
file_trait="${file_trait:-auto}"
mcmctree_divergence_time_constraints=()
if [[ -n "${mcmctree_divergence_time_constraints_str:-}" ]]; then
  IFS='|' read -r -a mcmctree_divergence_time_constraints <<< "${mcmctree_divergence_time_constraints_str}"
fi

### End: Job-supplied configuration ###

### ----------------------------------------------------------------------- ###

### Modify below if you need to add a new analysis or need to fix some bugs ###

gg_bootstrap_core_runtime "${BASH_SOURCE[0]:-$0}" "base" 1 1

# Orthogroup recovery audits existing sequence/tree contracts with stop policy.
# A rebuild request may rebuild only the two requested orthogroup producers.
orthogroup_requested_stale_policy="${artifact_stale_policy:-stop}"
orthogroup_requested_legacy_policy="${artifact_legacy_policy:-adopt}"
frozen_species_tree_plot_args=()
frozen_species_tree_iqtree_args=()
if [[ "${genome_evolution_mode}" == "orthogroups" || "${genome_evolution_mode}" == "orthogroup_selection" ]]; then
  case "${orthogroup_requested_stale_policy}" in
    stop|rebuild) ;;
    *) echo "orthogroups mode requires artifact_stale_policy=stop or rebuild" >&2; exit 2 ;;
  esac
  while IFS= read -r config_name; do
    # CDS translation prepares OrthoFinder input; it is not a separate producer.
    # Preserve its requested value so CDS mode and protein-mode fallback work.
    if [[ "${config_name}" == run_* && "${config_name}" != run_orthofinder && "${config_name}" != run_og_selection && "${config_name}" != run_cds_translation ]]; then
      printf -v "${config_name}" '%s' 0
    fi
  done < <(gg_print_entrypoint_config_vars gg_genome_evolution_entrypoint.sh)
  if [[ "${genome_evolution_mode}" == "orthogroup_selection" ]]; then
    run_orthofinder=0
  fi
  artifact_stale_policy=stop
  artifact_legacy_policy=stop
  # Plots are preserved inputs here, not requests to run today's renderer.
  # Audit their biological inputs and complete output hashes without rewriting
  # their original implementation/presentation provenance.
  frozen_species_tree_plot_args=(--frozen-plot)
  frozen_species_tree_iqtree_args=(--frozen-tree-output)
fi

# Synteny-only execution calls this independent stage before species-tree setup
# and never refreshes, clears or archives the existing tree/OrthoFinder outputs.
run_pairwise_synteny_stage() (
  local scratch_root work_dir plan_file phase argument needs_update effective_policy
  local -a contract_args=()
  local -a phases=(analysis)
  local -a execution_env=()
  gg_stage_transaction_lock_acquire "${gg_workspace_output_dir}/.gg_global_artifacts" pairwise_synteny || exit $?
  trap 'gg_stage_transaction_lock_release' EXIT
  [[ -n "${synteny_pairs_file}" ]] || synteny_pairs_file="${gg_workspace_input_dir}/synteny_pairs.tsv"
  scratch_root=$(gg_task_tmp_path "${gg_workspace_output_dir}/tmp/pairwise_synteny") || exit 1
  ensure_dir "${scratch_root}"
  work_dir=$(mktemp -d "${scratch_root}/run.XXXXXX")
  plan_file="${work_dir}/plan.json"
  local -a representative_synteny_args=()
  [[ -z "${representative_inputs}" ]] || representative_synteny_args+=(--representative-inputs "${representative_inputs}")
  [[ -z "${synteny_karyotype_panels_file}" ]] || representative_synteny_args+=(--karyotype-panels "${synteny_karyotype_panels_file}")
  [[ -z "${synteny_dotplot_panels_file}" ]] || representative_synteny_args+=(--dotplot-panels "${synteny_dotplot_panels_file}")
  python "${gg_support_dir}/pairwise_synteny.py" plan "${representative_synteny_args[@]}" \
    --workspace "${gg_workspace_dir}" --pairs "${synteny_pairs_file}" \
    --sequence-mode "${synteny_sequence_mode}" --genetic-code "${genetic_code}" \
    --cscore "${synteny_cscore}" --min-anchors "${synteny_min_anchors}" \
    --distance "${synteny_search_distance}" --minimum-mapping-fraction "${synteny_minimum_mapping_fraction}" \
    --formats "${synteny_plot_formats}" --karyotype-sort "${synteny_karyotype_sort}" \
    --karyotype-color "${synteny_karyotype_color}" \
    --karyotype-scale "${synteny_karyotype_scale}" \
    --karyotype-track-order "${synteny_karyotype_track_order}" \
    --dotplot-color "${synteny_dotplot_color}" --dotplot-min-length "${synteny_dotplot_min_length}" \
    --dotplot-sort "${synteny_dotplot_sort}" --ds-color-max "${synteny_ds_color_max}" --outfile "${plan_file}"
  if [[ "${synteny_dotplot_color}" == ds ]]; then phases+=(ds); fi
  phases+=(plots)
  for phase in "${phases[@]}"; do
    python "${gg_support_dir}/pairwise_synteny.py" contract --plan "${plan_file}" --phase "${phase}" > "${work_dir}/contract.args"
    contract_args=()
    while IFS= read -r -d '' argument; do contract_args+=("${argument}"); done < "${work_dir}/contract.args"
    needs_update=0
    effective_policy="${artifact_stale_policy:-stop}"
    if [[ "${phase}" != plots && ${synteny_plot_only} -eq 1 && "${effective_policy}" == reuse ]]; then
      effective_policy=stop
    fi
    artifact_stale_policy="${effective_policy}" gg_artifact_prepare_stage needs_update run_pairwise_synteny "${contract_args[@]}" || exit $?
    if [[ ${needs_update} -eq 1 ]]; then
      if [[ "${phase}" != plots && ${synteny_plot_only} -eq 1 ]]; then
        echo "Synteny plot-only requires a complete, current ${phase}; run with synteny_plot_only=0 first." >&2
        exit 3
      fi
      gg_step_start "Pairwise synteny ${phase}"
      execution_env=()
      if [[ "${phase}" == ds ]]; then
        # CDSKIT already distributes batches across GG_TASK_CPUS workers.
        # Keep each worker's BLAS/OpenMP work serial instead of multiplying
        # the scheduler allocation by the number of batch workers.
        execution_env=(env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1)
      fi
      "${execution_env[@]}" python "${gg_support_dir}/pairwise_synteny.py" "${phase}" --plan "${plan_file}" \
        --output "${work_dir}/${phase}" --cpus "${GG_TASK_CPUS}"
      python "${gg_support_dir}/pairwise_synteny.py" verify --plan "${plan_file}"
      mv_out_bundle "${work_dir}/${phase}" "${gg_workspace_output_dir}/genome_evolution/synteny/${phase}"
      gg_artifact_record "${contract_args[@]}"
    else
      gg_step_skip "Pairwise synteny ${phase} (current artifacts)"
    fi
  done
  if [[ ${delete_tmp_dir:-1} -eq 1 ]]; then rm -rf -- "${work_dir}"; fi
  echo "Pairwise synteny outputs: ${gg_workspace_output_dir}/genome_evolution/synteny"
)
run_subgenome_dominance_stage() (
  local scratch_root work_dir plan_file argument needs_update
  local -a contract_args=() plot_args=()
  gg_stage_transaction_lock_acquire "${gg_workspace_output_dir}/.gg_global_artifacts" subgenome_dominance || exit $?
  trap 'gg_stage_transaction_lock_release' EXIT
  [[ -n "${subgenome_manifest}" ]] || subgenome_manifest="${gg_workspace_input_dir}/subgenome_analyses.tsv"
  scratch_root=$(gg_task_tmp_path "${gg_workspace_output_dir}/tmp/subgenome_dominance") || exit 1
  ensure_dir "${scratch_root}"
  work_dir=$(mktemp -d "${scratch_root}/run.XXXXXX")
  plan_file="${work_dir}/plan.json"
  [[ -z "${subgenome_plot_config}" ]] || plot_args=(--plot-config "${subgenome_plot_config}")
  python "${gg_support_dir}/subgenome_dominance.py" plan \
    --workspace "${gg_workspace_dir}" --manifest "${subgenome_manifest}" \
    --replicates "${subgenome_bootstrap_replicates}" --seed "${subgenome_seed}" \
    --permutation-replicates "${subgenome_permutation_replicates}" --exact-max-states "${subgenome_exact_max_states}" \
    "${plot_args[@]}" --outfile "${plan_file}"
  python "${gg_support_dir}/subgenome_dominance.py" contract --plan "${plan_file}" > "${work_dir}/contract.args"
  while IFS= read -r -d '' argument; do contract_args+=("${argument}"); done < "${work_dir}/contract.args"
  needs_update=0
  gg_artifact_prepare_stage needs_update run_subgenome_dominance "${contract_args[@]}" || exit $?
  if [[ ${needs_update} -eq 1 ]]; then
    gg_step_start "Subgenome retention and expression contrasts"
    python "${gg_support_dir}/subgenome_dominance.py" run --plan "${plan_file}" --output "${work_dir}/results"
    python "${gg_support_dir}/subgenome_dominance.py" verify --plan "${plan_file}"
    mv_out_bundle "${work_dir}/results" "${gg_workspace_output_dir}/genome_evolution/subgenome_dominance"
    gg_artifact_record "${contract_args[@]}"
  else
    gg_step_skip "Subgenome contrasts (current artifacts)"
  fi
  if [[ ${delete_tmp_dir:-1} -eq 1 ]]; then rm -rf -- "${work_dir}"; fi
  echo "Subgenome outputs: ${gg_workspace_output_dir}/genome_evolution/subgenome_dominance"
)
run_wgd_ssd_stage() (
  local scratch_root work_dir plan_file argument needs_update prior_summary
  local -a contract_args=() reuse_args=()
  local -a numeric_env=(env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1)
  gg_stage_transaction_lock_acquire "${gg_workspace_output_dir}/.gg_global_artifacts" wgd_ssd || exit $?
  trap 'gg_stage_transaction_lock_release' EXIT
  scratch_root=$(gg_task_tmp_path "${gg_workspace_output_dir}/tmp/wgd_ssd") || exit 1
  ensure_dir "${scratch_root}"
  work_dir=$(mktemp -d "${scratch_root}/run.XXXXXX")
  plan_file="${work_dir}/plan.json"
  while IFS= read -r prior_summary; do
    if [[ -n ${prior_summary} ]]; then reuse_args+=(--cross-ks-reuse-summary "${prior_summary}"); fi
  done <<< "${wgd_cross_ks_reuse_summary}"
  if [[ -z ${reuse_args[0]:-} ]]; then reuse_args=(--cross-ks-reuse-summary ""); fi
  "${numeric_env[@]}" python "${gg_support_dir}/wgd_ssd.py" plan --workspace "${gg_workspace_dir}" \
    --genomes "${wgd_genomes_file}" --species-tree "${wgd_species_tree}" \
    --counts "${wgd_counts_file}" --members "${wgd_members_file}" \
    --gene-trees "${wgd_gene_trees_file}" --min-duplication-score "${wgd_min_duplication_score}" \
    --age-weighting "${wgd_age_weighting}" \
    --duplication-taxon-holdout "${wgd_duplication_taxon_holdout}" \
    --duplication-coverage-audit "${wgd_duplication_coverage_audit}" \
    --duplication-root-audit "${wgd_duplication_root_audit}" \
    --duplication-copy-split-audit "${wgd_duplication_copy_split_audit}" \
    --duplication-family-panels "${wgd_duplication_family_panels}" \
    --depth-reference-mode "${wgd_depth_reference_mode}" --depth-genomes "${wgd_depth_genomes_file}" \
    --depth-synteny "${wgd_depth_synteny_file}" \
    --cross-synteny "${wgd_cross_synteny_file}" --min-cross-windows "${wgd_min_cross_windows}" \
    --cross-orientation-audit "${wgd_cross_orientation_audit}" \
    --cross-two-region-holdout "${wgd_cross_two_region_holdout}" \
    --cross-window-offset "${wgd_cross_window_offset}" \
    --cross-require-unique-phase "${wgd_cross_require_unique_phase}" \
    --cross-require-both-orientations "${wgd_cross_require_both_orientations}" \
    --cross-ks-cds "${wgd_cross_ks_cds_file}" \
    "${reuse_args[@]}" \
    --max-ks-quartets "${wgd_max_ks_quartets}" \
    --max-ks-outgroup-families "${wgd_max_ks_outgroup_families}" \
    --max-terminal-ks-families "${wgd_max_terminal_ks_families}" \
    --ks-component-holdout "${wgd_ks_component_holdout}" \
    --ks-sister-panels "${wgd_ks_sister_panels}" \
    --ks-rooted-copies "${wgd_ks_rooted_copies}" \
    --cross-ks-method "${wgd_cross_ks_method}" \
    --cross-tree-support "${wgd_cross_tree_support_file}" \
    --sequence-mode "${input_sequence_mode}" --genetic-code "${genetic_code}" \
    --count-bootstrap "${wgd_count_bootstrap}" --alpha "${wgd_alpha}" --ks-bootstrap "${wgd_ks_bootstrap}" --seed "${wgd_seed}" \
    --count-bootstrap-workers "${wgd_count_bootstrap_workers}" \
    --count-bootstrap-checkpoint "${wgd_count_bootstrap_checkpoint}" \
    --count-fit-checkpoint "${wgd_count_fit_checkpoint}" \
    --count-scan-workers "${wgd_count_scan_workers}" \
    --count-memory-gb "${wgd_count_memory_gb}" \
    --count-family-batch-size "${wgd_count_family_batch_size}" \
    --count-joint-refine "${wgd_count_joint_refine}" \
    --count-joint-null-draws "${wgd_count_joint_null_draws}" \
    --count-joint-search "${wgd_count_joint_search}" \
    --count-joint-screen-branches "${wgd_count_joint_screen_branches}" \
    --count-max-joint-events "${wgd_count_max_joint_events}" \
    --count-relaxed-hyper-iterations "${wgd_count_relaxed_hyper_iterations}" \
    --count-copy-number-cap "${wgd_count_copy_number_cap}" \
    --count-copy-number-cap-mode "${wgd_count_copy_number_cap_mode}" \
    --count-background-adequacy-draws "${wgd_count_background_adequacy_draws}" \
    --count-rate-model "${wgd_count_rate_model}" \
    --count-og-detection "${wgd_count_og_detection}" --count-og-panel-fraction "${wgd_count_og_panel_fraction}" \
    --count-busco-detection "${wgd_count_busco_detection}" --count-busco-manifest "${wgd_count_busco_manifest}" \
    --count-detection-tsv "${wgd_count_detection_tsv}" --count-rate-groups-tsv "${wgd_count_rate_groups_tsv}" \
    --count-fixed-events-tsv "${wgd_count_fixed_events_tsv}" \
    --count-overlay-table "${wgd_count_overlay_table}" --count-overlay-model "${wgd_count_overlay_model}" \
    --count-event-fractions "${wgd_count_event_fractions}" --count-family-gamma-shape "${wgd_count_family_gamma_shape}" \
    --max-pairs "${wgd_max_pairs}" --max-ks-families "${wgd_max_ks_families}" \
    --max-count-families "${wgd_max_count_families}" --diagonal-bound "${wgd_diagonal_bound}" \
    --min-coverage "${wgd_min_coverage}" --min-blocks "${wgd_min_blocks}" \
    --max-states "${wgd_max_states}" --max-iterations "${wgd_max_iterations}" \
    --multiplicity "${wgd_multiplicity}" --outfile "${plan_file}"
  python "${gg_support_dir}/wgd_ssd.py" contract --plan "${plan_file}" > "${work_dir}/contract.args"
  while IFS= read -r -d '' argument; do contract_args+=("${argument}"); done < "${work_dir}/contract.args"
  needs_update=0
  gg_artifact_prepare_stage needs_update run_wgd_ssd "${contract_args[@]}" || exit $?
  if [[ ${needs_update} -eq 1 ]]; then
    gg_step_start "Native WGD candidates and duplication-origin evidence"
    "${numeric_env[@]}" python "${gg_support_dir}/wgd_ssd.py" run --plan "${plan_file}" --output "${work_dir}/results" --cpus "${GG_TASK_CPUS}"
    "${numeric_env[@]}" python "${gg_support_dir}/wgd_ssd.py" verify --plan "${plan_file}"
    mv_out_bundle "${work_dir}/results" "${gg_workspace_output_dir}/genome_evolution/wgd_ssd"
    gg_artifact_record "${contract_args[@]}"
  else
    gg_step_skip "Native WGD candidates (current artifacts)"
  fi
  if [[ ${delete_tmp_dir:-1} -eq 1 ]]; then rm -rf -- "${work_dir}"; fi
)
if [[ "${genome_evolution_mode}" == wgd ]]; then
  run_wgd_ssd_stage
  exit 0
fi
if [[ "${genome_evolution_mode}" == subgenome ]]; then
  run_subgenome_dominance_stage
  exit 0
fi
if [[ "${genome_evolution_mode}" == synteny ]]; then
  run_pairwise_synteny_stage
  exit 0
fi
if [[ ${synteny_plot_only} -eq 1 && ${run_pairwise_synteny} -eq 0 ]]; then
  echo "synteny_plot_only requires genome_evolution_mode=synteny or run_pairwise_synteny=1" >&2
  exit 2
fi
# shellcheck disable=SC1090
source "${gg_support_dir}/gg_busco.sh"
if [[ ${run_subgenome_dominance} -eq 1 ]]; then
  run_subgenome_dominance_stage
fi
delete_tmp_dir=${delete_tmp_dir:-1}
if [[ -z "${self_fractionation_bias_table}" ]]; then
  self_fractionation_bias_table="${gg_workspace_input_dir}/fractionation_bias_pairs.tsv"
fi
busco_lineage_resolved=""
omark_db_resolved=""

case "${species_tree_output_storage}" in
  zip|files)
    ;;
  raw)
    species_tree_output_storage="files"
    ;;
  *)
    echo "Invalid species_tree_output_storage: ${species_tree_output_storage}; expected zip, files, or raw." >&2
    exit 1
    ;;
esac
case "${species_tree_zip_compression}" in
  adaptive|deflate|store)
    ;;
  *)
    echo "Invalid species_tree_zip_compression: ${species_tree_zip_compression}; expected adaptive, deflate, or store." >&2
    exit 1
    ;;
esac
if [[ ! "${species_tree_zip_compression_level}" =~ ^[0-9]+$ || ${species_tree_zip_compression_level} -gt 9 ]]; then
  echo "Invalid species_tree_zip_compression_level: ${species_tree_zip_compression_level}; expected an integer from 0 through 9." >&2
  exit 1
fi

# Named stage functions for gg_genome_evolution_core.sh.
# This file is sourced by workflow/core/gg_genome_evolution_core.sh.

resolve_busco_lineage_for_species_set() {
  if [[ -n "${busco_lineage_resolved}" ]]; then
    return 0
  fi
  if [[ $# -eq 0 ]]; then
    echo "No species names were provided for BUSCO lineage resolution." >&2
    return 1
  fi
  if ! busco_lineage_resolved=$(gg_resolve_busco_lineage "${gg_workspace_dir}" "${busco_lineage}" "$@"); then
    echo "Failed to resolve BUSCO lineage from request: ${busco_lineage}" >&2
    return 1
  fi
  echo "Resolved BUSCO lineage for species set (${#} species): ${busco_lineage_resolved}"
}

trim_ascii_whitespace() {
  gg_trim_ascii_whitespace "$1"
}

species_tree_rooting_looks_like_label_list() {
  local token=""
  if [[ $# -eq 0 ]]; then
    return 1
  fi
  for token in "$@"; do
    if [[ -z "${token}" ]]; then
      continue
    fi
    if [[ ! "${token}" =~ ^[[:alnum:].-]+_[[:alnum:]_.-]+$ ]]; then
      return 1
    fi
  done
  return 0
}

species_genetic_code_table_path() {
  gg_species_genetic_code_table_path "${gg_workspace_input_dir}"
}

species_protein_input_dir_path() {
  gg_species_protein_input_dir_path "${gg_workspace_input_dir}"
}

prepare_species_genetic_code_table() {
  gg_prepare_species_genetic_code_table "$1" "$2" "$3" "${4:-$(species_genetic_code_table_path)}"
}

lookup_species_genetic_code() {
  gg_lookup_species_genetic_code "$1" "$2" "${genetic_code}"
}

parse_species_tree_rooting() {
  local raw_config=$1
  local -n method_ref=$2
  local -n value_ref=$3
  local -a fields=()
  local -a normalized_fields=()
  local idx
  local method=""

  IFS=',' read -r -a fields <<< "${raw_config}"
  if [[ ${#fields[@]} -eq 0 ]]; then
    echo "species_tree_rooting is empty."
    echo 'Expected one of: "outgroup,GENUS_SPECIES[,GENUS_SPECIES...]", "midpoint", "mad", "mv", "taxonomy[,ncbi[,opentree,timetree...]]".'
    return 1
  fi

  for idx in "${!fields[@]}"; do
    normalized_fields[idx]=$(trim_ascii_whitespace "${fields[idx]}")
  done
  method=$(printf '%s' "${normalized_fields[0]}" | tr '[:upper:]' '[:lower:]')
  if [[ -z "${method}" ]]; then
    echo "species_tree_rooting is missing a rooting method: ${raw_config}"
    return 1
  fi

  case "${method}" in
    outgroup)
      if [[ ${#normalized_fields[@]} -lt 2 ]]; then
        echo "species_tree_rooting=${raw_config} is invalid."
        echo 'Outgroup rooting requires at least one species label after "outgroup,".'
        return 1
      fi
      value_ref=""
      for ((idx = 1; idx < ${#normalized_fields[@]}; idx++)); do
        if [[ -z "${normalized_fields[idx]}" ]]; then
          continue
        fi
        if [[ -n "${value_ref}" ]]; then
          value_ref+=","
        fi
        value_ref+="${normalized_fields[idx]}"
      done
      if [[ -z "${value_ref}" ]]; then
        echo "species_tree_rooting=${raw_config} is invalid."
        echo 'Outgroup rooting requires one or more non-empty species labels after "outgroup,".'
        return 1
      fi
      ;;
    midpoint | mad | mv)
      if [[ ${#normalized_fields[@]} -gt 1 ]]; then
        echo "species_tree_rooting=${raw_config} is invalid."
        echo "Method ${method} does not accept additional comma-separated fields."
        return 1
      fi
      value_ref=""
      ;;
    md)
      if [[ ${#normalized_fields[@]} -gt 1 ]]; then
        echo "species_tree_rooting=${raw_config} is invalid."
        echo 'Method md does not accept additional comma-separated fields.'
        return 1
      fi
      method="mv"
      value_ref=""
      ;;
    taxonomy)
      value_ref=""
      for ((idx = 1; idx < ${#normalized_fields[@]}; idx++)); do
        if [[ -z "${normalized_fields[idx]}" ]]; then
          continue
        fi
        if [[ -n "${value_ref}" ]]; then
          value_ref+=","
        fi
        value_ref+="${normalized_fields[idx]}"
      done
      ;;
    *)
      if species_tree_rooting_looks_like_label_list "${normalized_fields[@]}"; then
        method="outgroup"
        value_ref=""
        for ((idx = 0; idx < ${#normalized_fields[@]}; idx++)); do
          if [[ -z "${normalized_fields[idx]}" ]]; then
            continue
          fi
          if [[ -n "${value_ref}" ]]; then
            value_ref+=","
          fi
          value_ref+="${normalized_fields[idx]}"
        done
        echo "species_tree_rooting=${raw_config} uses legacy outgroup-label syntax; interpreting it as outgroup,${value_ref}."
      else
        echo "Invalid species_tree_rooting: ${raw_config}"
        echo 'species_tree_rooting must be one of "outgroup,GENUS_SPECIES[,GENUS_SPECIES...]", "midpoint", "mad", "mv", or "taxonomy[,ncbi[,opentree,timetree...]]".'
        return 1
      fi
      ;;
  esac

  method_ref="${method}"
  return 0
}

parse_mcmctree_constraint_record() {
  local raw_record=$1
  local __out_name=$2
  local -n __out_ref="${__out_name}"
  local idx

  IFS=',' read -r -a __out_ref <<< "${raw_record}"
  if [[ ${#__out_ref[@]} -ne 4 ]]; then
    echo "Invalid mcmctree divergence-time constraint: ${raw_record}"
    echo "Expected exactly 4 comma-separated fields: left_species,right_species,lower_bound,upper_bound"
    return 1
  fi

  for idx in 0 1 2 3; do
    __out_ref[${idx}]=$(trim_ascii_whitespace "${__out_ref[${idx}]}")
  done

  if [[ -z "${__out_ref[0]}" || -z "${__out_ref[1]}" || -z "${__out_ref[2]}" || -z "${__out_ref[3]}" ]]; then
    echo "Invalid mcmctree divergence-time constraint (empty field): ${raw_record}"
    echo "Expected non-empty fields: left_species,right_species,lower_bound,upper_bound"
    return 1
  fi

  return 0
}

clear_directory_contents_safe() {
  local target_dir=$1
  local target_real
  local entries=()

  if [[ -z "${target_dir}" || ! -d "${target_dir}" ]]; then
    echo "Refusing to clear missing directory: ${target_dir}" >&2
    return 1
  fi

  target_real=$(cd "${target_dir}" && pwd -P)
  if [[ -z "${target_real}" || "${target_real}" == "/" ]]; then
    echo "Refusing to clear unsafe directory: ${target_dir}" >&2
    return 1
  fi

  shopt -s dotglob nullglob
  entries=("${target_real}"/*)
  shopt -u dotglob nullglob
  if [[ ${#entries[@]} -gt 0 ]]; then
    rm -rf -- "${entries[@]}"
  fi
}

sync_genome_busco_summary_table_from_shared() {
  local sync_needs_update=0
  local run_sync=1
  local -a sync_provenance_args=()
  if [[ "${file_genome_busco_summary_table}" == "${file_species_busco_summary_table}" ]]; then
    return 0
  fi
  if [[ ! -s "${file_species_busco_summary_table}" ]]; then
    return 1
  fi
  gg_artifact_contract_init sync_provenance_args "genome_evolution_busco_summary_sync" "all_species" "${genome_evolution_provenance_dir}/busco.summary_sync.json"
  sync_provenance_args+=(
    --input "species_tree_summary=${file_species_busco_summary_table}"
    --output "genome_evolution_summary=${file_genome_busco_summary_table}"
  )
  gg_artifact_prepare_stage sync_needs_update run_sync "${sync_provenance_args[@]}" || return $?
  if [[ ${sync_needs_update} -ne 1 ]]; then
    return 0
  fi
  ensure_parent_dir "${file_genome_busco_summary_table}"
  cp_out "${file_species_busco_summary_table}" "${file_genome_busco_summary_table}"
  gg_artifact_record "${sync_provenance_args[@]}"
}

run_one_genome_species_busco() {
  local seq_full=$1
  local sp_ub=$2
  local file_sp_busco_full=$3
  local file_sp_busco_short=$4
  local busco_threads=$5
  local busco_tmp_root=$6
  local busco_mode=$7
  local busco_lineage_dir=$8
  local busco_download_dir=$9
  local busco_lineage_name=${10}
  local busco_work_root=""
  busco_work_root=$(mktemp -d "${busco_tmp_root}/busco.${sp_ub}.XXXXXX")
  seqkit seq --threads "${busco_threads}" "${seq_full}" --out-file "${busco_work_root}/input.fasta"
  if ! (
    cd "${busco_work_root}"
    gg_run_busco_with_metaeuk_modified_fas_compat \
      --in "input.fasta" \
      --mode "${busco_mode}" \
      --out "busco_tmp" \
      --cpu "${busco_threads}" \
      --force \
      --evalue 1e-03 \
      --limit 20 \
      --lineage_dataset "${busco_lineage_dir}" \
      --download_path "${busco_download_dir}" \
      --offline
  ); then
    rm -rf -- "${busco_work_root}"
    return 1
  fi
  if copy_busco_tables "${busco_work_root}/busco_tmp" "${busco_lineage_name}" "${file_sp_busco_full}" "${file_sp_busco_short}"; then
    rm -rf -- "${busco_work_root}"
  else
    echo "Failed to locate normalized BUSCO outputs for ${sp_ub}." >&2
    rm -rf -- "${busco_work_root}"
    return 1
  fi
}

run_shared_species_busco_stage() {
  local task="BUSCO analysis of species-wise input files"
  local source_species_input_dir=""
  local -a source_species_input_fasta=()
  local -a species_input_fasta=()
  local -a input_species_set=()
  local -a busco_output_files=()
  local seq_full seq_file sp_ub file_sp_busco_full file_sp_busco_short
  local input_species busco_file busco_base busco_species busco_species_found
  local dir_busco_db="" dir_busco_lineage=""
  local full_found=0 short_found=0
  local missing_busco_outputs=0
  local busco_needs_update=0
  local -a busco_provenance_args=()

  if [[ ${shared_species_busco_stage_done} -eq 1 ]]; then
    return 0
  fi
  shared_species_busco_stage_done=1

  if [[ ${run_species_busco} -ne 1 ]]; then
    gg_step_skip "${task}"
    return 0
  fi

  source_species_input_dir=$(effective_species_input_source_dir_path)
  mapfile -t source_species_input_fasta < <(gg_find_fasta_files "${source_species_input_dir}" 1)
  echo "Number of ${input_sequence_mode} files for BUSCO: ${#source_species_input_fasta[@]}"
  if [[ ${#source_species_input_fasta[@]} -eq 0 ]]; then
    echo "No ${input_sequence_mode} file found. Exiting."
    exit 1
  fi
  mapfile -t input_species_set < <(gg_species_names_from_fasta_dir "${source_species_input_dir}")
  gg_artifact_contract_init busco_provenance_args "genome_evolution_species_busco" "all_species" "${genome_evolution_provenance_dir}/busco.species.json"
  busco_provenance_args+=(
    --input "species_sequences=${source_species_input_dir}"
    --parameter "input_sequence_mode=${input_sequence_mode}"
    --parameter "genetic_code=${genetic_code}"
    --parameter "busco_mode=${species_tree_busco_mode}"
    --parameter "busco_lineage=${busco_lineage}"
    --parameter "evalue=1e-03"
    --parameter "limit=20"
  )
  gg_artifact_add_input_if_present busco_provenance_args "species_genetic_code" "${file_species_genetic_code}"
  for input_species in "${input_species_set[@]}"; do
    busco_provenance_args+=(
      --output "full_${input_species}=${dir_species_busco_full}/${input_species}.busco.full.tsv"
      --output "short_${input_species}=${dir_species_busco_short}/${input_species}.busco.short.txt"
    )
  done
  gg_artifact_prepare_stage busco_needs_update run_species_busco "${busco_provenance_args[@]}" || return $?
  if [[ ${busco_needs_update} -ne 1 ]]; then
    for seq_full in "${source_species_input_fasta[@]}"; do
      echo "Skipped BUSCO: $(basename "${seq_full}")"
    done
    echo "$(date): End: ${task}"
    return 0
  fi
  if [[ -d "${dir_species_busco_full}" ]]; then
    clear_directory_contents_safe "${dir_species_busco_full}" || return 1
  fi
  if [[ -d "${dir_species_busco_short}" ]]; then
    clear_directory_contents_safe "${dir_species_busco_short}" || return 1
  fi
  ensure_dir "${dir_species_busco_full}"
  ensure_dir "${dir_species_busco_short}"
  mapfile -t busco_output_files < <(
    find "${dir_species_busco_full}" "${dir_species_busco_short}" -maxdepth 1 -type f \
      \( -name "*busco.full.tsv" -o -name "*busco.short.txt" \) \
      2> /dev/null | sort
  )
  for busco_file in "${busco_output_files[@]}"; do
    busco_base=$(basename "${busco_file}")
    busco_species=$(gg_species_name_from_path_or_dot "${busco_base}")
    busco_species_found=0
    for input_species in "${input_species_set[@]}"; do
      if [[ "${input_species}" == "${busco_species}" ]]; then
        busco_species_found=1
        break
      fi
    done
    if [[ ${busco_species_found} -eq 0 ]]; then
      echo "Removing stale BUSCO output for species not in current input: ${busco_file}"
      rm -f -- "${busco_file}"
    fi
  done
  for input_species in "${input_species_set[@]}"; do
    if busco_output_exists_for_species "${dir_species_busco_full}" "${input_species}" "*busco.full.tsv"; then
      full_found=1
    else
      full_found=0
    fi
    if busco_output_exists_for_species "${dir_species_busco_short}" "${input_species}" "*busco.short.txt"; then
      short_found=1
    else
      short_found=0
    fi
    if [[ ${full_found} -ne 1 || ${short_found} -ne 1 ]]; then
      missing_busco_outputs=1
      break
    fi
  done
  if [[ ${missing_busco_outputs} -ne 1 ]]; then
    for seq_full in "${source_species_input_fasta[@]}"; do
      echo "Skipped BUSCO: $(basename "${seq_full}")"
    done
    echo "$(date): End: ${task}"
    return 0
  fi
  if ! resolve_busco_lineage_for_species_set "${input_species_set[@]}"; then
    exit 1
  fi

  prepare_species_tree_input_dir
  mapfile -t species_input_fasta < <(gg_find_fasta_files "${species_tree_input_dir}" 1)
  local busco_jobs=1
  local busco_memory_job_cap=1
  if [[ "${species_busco_parallel_jobs}" == "auto" ]]; then
    busco_jobs=${GG_TASK_CPUS}
    [[ ${busco_jobs} -gt 4 ]] && busco_jobs=4
    [[ ${busco_jobs} -gt ${#species_input_fasta[@]} ]] && busco_jobs=${#species_input_fasta[@]}
  elif [[ "${species_busco_parallel_jobs}" =~ ^[0-9]+$ && ${species_busco_parallel_jobs} -ge 1 ]]; then
    busco_jobs=${species_busco_parallel_jobs}
    [[ ${busco_jobs} -gt ${GG_TASK_CPUS} ]] && busco_jobs=${GG_TASK_CPUS}
    [[ ${busco_jobs} -gt ${#species_input_fasta[@]} ]] && busco_jobs=${#species_input_fasta[@]}
  else
    echo "Invalid species_busco_parallel_jobs=${species_busco_parallel_jobs}; expected auto or a positive integer." >&2
    return 2
  fi
  busco_memory_job_cap=$(gg_memory_parallel_job_cap "${GG_MEM_TOOL_GB}" "${species_busco_memory_gb_per_job}") || return 2
  if [[ ${busco_jobs} -gt ${busco_memory_job_cap} ]]; then
    echo "Capping BUSCO species parallelism at ${busco_memory_job_cap} job(s) for ${GG_MEM_TOOL_GB}G tool memory (${species_busco_memory_gb_per_job}G/job)."
    busco_jobs=${busco_memory_job_cap}
  fi
  [[ ${busco_jobs} -lt 1 ]] && busco_jobs=1
  local busco_threads_per_job=$((GG_TASK_CPUS / busco_jobs))
  [[ ${busco_threads_per_job} -lt 1 ]] && busco_threads_per_job=1
  echo "BUSCO species parallelism: jobs=${busco_jobs}, threads_per_job=${busco_threads_per_job}"

  for seq_full in "${species_input_fasta[@]}"; do
    seq_file=$(basename "${seq_full}")
    sp_ub=$(gg_species_name_from_path_or_dot "${seq_file}")
    file_sp_busco_full="${dir_species_busco_full}/${sp_ub}.busco.full.tsv"
    file_sp_busco_short="${dir_species_busco_short}/${sp_ub}.busco.short.txt"
    if busco_output_exists_for_species "${dir_species_busco_full}" "${sp_ub}" "*busco.full.tsv" &&
      busco_output_exists_for_species "${dir_species_busco_short}" "${sp_ub}" "*busco.short.txt"
    then
      echo "Skipped BUSCO: ${seq_file}"
      continue
    fi
    remove_busco_outputs_for_species "${dir_species_busco_full}" "${sp_ub}" "*busco.full.tsv"
    remove_busco_outputs_for_species "${dir_species_busco_short}" "${sp_ub}" "*busco.short.txt"

    if [[ "${input_sequence_mode}" == "cds" ]]; then
      local original_cds=""
      local candidate=""
      for candidate in "${source_species_input_fasta[@]}"; do
        if [[ "$(gg_species_name_from_path_or_dot "$(basename "${candidate}")")" == "${sp_ub}" ]]; then
          original_cds=${candidate}
          break
        fi
      done
      if [[ -n "${original_cds}" ]] && python "${gg_support_dir}/reuse_busco_outputs.py" \
        --manifest "${gg_workspace_output_dir}/input_generation/artifact_provenance/busco.${sp_ub}.json" \
        --species "${sp_ub}" \
        --input "${original_cds}" \
        --lineage "${busco_lineage_resolved}" \
        --full-source "${gg_workspace_output_dir}/input_generation/species_cds_busco_full/${sp_ub}.busco.full.tsv" \
        --short-source "${gg_workspace_output_dir}/input_generation/species_cds_busco_short/${sp_ub}.busco.short.txt" \
        --full-destination "${file_sp_busco_full}" \
        --short-destination "${file_sp_busco_short}" \
        --digest-cache "${gg_workspace_dir}/.gg_cache/content_digests.sqlite3" \
        2> /dev/null
      then
        continue
      fi
    fi
    if [[ -z "${dir_busco_db}" ]]; then
      if ! dir_busco_db=$(ensure_busco_download_path "${gg_workspace_dir}" "${busco_lineage_resolved}"); then
        echo "Failed to prepare BUSCO dataset: ${busco_lineage_resolved}"
        exit 1
      fi
      dir_busco_lineage="${dir_busco_db}/lineages/${busco_lineage_resolved}"
    fi
    gg_step_start "${task}: ${seq_file}"
    if [[ ${busco_jobs} -eq 1 ]]; then
      run_one_genome_species_busco "${seq_full}" "${sp_ub}" "${file_sp_busco_full}" "${file_sp_busco_short}" "${busco_threads_per_job}" "${dir_tmp}" "${species_tree_busco_mode}" "${dir_busco_lineage}" "${dir_busco_db}" "${busco_lineage_resolved}"
    else
      wait_until_jobn_le "${busco_jobs}"
      run_one_genome_species_busco "${seq_full}" "${sp_ub}" "${file_sp_busco_full}" "${file_sp_busco_short}" "${busco_threads_per_job}" "${dir_tmp}" "${species_tree_busco_mode}" "${dir_busco_lineage}" "${dir_busco_db}" "${busco_lineage_resolved}" &
      gg_background_register "$!"
    fi
  done
  if [[ ${busco_jobs} -gt 1 ]]; then
    wait_for_background_jobs
  fi
  gg_artifact_record "${busco_provenance_args[@]}"
  echo "$(date): End: ${task}"
}

run_shared_busco_summary_stage() {
  local task="Collecting IDs of common BUSCO genes"
  local num_busco_ids=0
  local source_species_input_dir=""
  local busco_summary_needs_update=0
  local -a busco_summary_provenance_args=()

  if [[ ${shared_busco_summary_stage_done} -eq 1 ]]; then
    sync_genome_busco_summary_table_from_shared
    return $?
  fi
  shared_busco_summary_stage_done=1

  if [[ ${run_build_species_busco_summary} -ne 1 ]]; then
    gg_step_skip "${task}"
    return 0
  fi

  source_species_input_dir=$(effective_species_input_source_dir_path)
  gg_artifact_contract_init busco_summary_provenance_args "genome_evolution_busco_summary" "all_species" "${genome_evolution_provenance_dir}/busco.summary.json"
  busco_summary_provenance_args+=(
    --input "busco_full_directory=${dir_species_busco_full}"
    --output "summary=${file_species_busco_summary_table}"
    --parameter "input_sequence_mode=${input_sequence_mode}"
  )
  gg_artifact_prepare_stage busco_summary_needs_update run_build_species_busco_summary "${busco_summary_provenance_args[@]}" || return $?
  if [[ ${busco_summary_needs_update} -ne 1 ]]; then
    gg_step_skip "${task}"
    sync_genome_busco_summary_table_from_shared || return $?
    return 0
  fi
  normalize_busco_table_naming "${dir_species_busco_full}" "${dir_species_busco_short}"
  if ! is_species_set_identical "${source_species_input_dir}" "${dir_species_busco_full}"; then
    echo "Exiting due to species-set mismatch between ${source_species_input_dir} and ${dir_species_busco_full}"
    exit 1
  fi
  gg_step_start "${task}"
  ensure_parent_dir "${file_species_busco_summary_table}"

  python "${gg_support_dir}/collect_common_BUSCO_genes.py" \
    --busco_outdir "${dir_species_busco_full}" \
    --ncpu "${GG_TASK_CPUS}" \
    --outfile "tmp.busco_summary_table.tsv"
  mv_out "tmp.busco_summary_table.tsv" "${file_species_busco_summary_table}"

  num_busco_ids=$(get_busco_summary_gene_count "${file_species_busco_summary_table}")
  echo "Number of BUSCO genes: ${num_busco_ids}"
  gg_artifact_record "${busco_summary_provenance_args[@]}"
  echo "$(date): End: ${task}"
  sync_genome_busco_summary_table_from_shared || return $?
}

run_shared_species_omark_stage() {
  local task="OMArk analysis of species-wise protein input files"
  local source_species_input_dir=""
  local -a source_species_input_fasta=()
  local -a omark_args=() legacy_args=()
  local source species status=0 legacy=0 needs_update=0
  if [[ ${shared_species_omark_stage_done} -eq 1 ]]; then
    return 0
  fi
  shared_species_omark_stage_done=1

  if [[ ${run_species_omark} -ne 1 ]]; then
    gg_step_skip "${task}"
    return 0
  fi

  ensure_dir "${dir_species_omamer}"
  ensure_dir "${dir_species_omark}"
  source_species_input_dir=$(effective_species_input_source_dir_path)
  mapfile -t source_species_input_fasta < <(gg_find_fasta_files "${source_species_input_dir}" 1)
  echo "Number of protein files for OMArk: ${#source_species_input_fasta[@]}"
  if [[ ${#source_species_input_fasta[@]} -eq 0 ]]; then
    echo "No protein file found for OMArk. Exiting."
    exit 1
  fi

  for source in "${source_species_input_fasta[@]}"; do
    species=$(gg_species_name_from_path "$(basename "${source}")") || return $?
    omark_args+=(--input "${species}" "${source}")
    if [[ -d "${dir_species_omark}/${species}" && ! -L "${dir_species_omark}/${species}" ]]; then legacy=1; fi
    legacy_args+=(
      --output "omamer_${species}=${dir_species_omamer}/${species}.omamer"
      --output "summary_${species}=${dir_species_omark}/${species}/${species}.sum"
    )
  done
  # Honour the existing reuse policy for pre-cache, local results. They
  # cannot seed the shared store: their tool and DB identities are unknown.
  if [[ ${legacy} -eq 1 ]]; then
    local -a contract=()
    gg_artifact_contract_init contract "genome_evolution_species_omark" "all_species" "${genome_evolution_provenance_dir}/omark.species.json"
    contract+=(--input "species_sequences=${source_species_input_dir}"
      --parameter "input_sequence_mode=${input_sequence_mode}" --parameter "genetic_code=${genetic_code}"
      --parameter "omark_db_path=${omark_db_path}")
    gg_artifact_add_input_if_present contract "species_genetic_code" "${file_species_genetic_code}"
    gg_artifact_prepare_stage needs_update run_species_omark "${contract[@]}" "${legacy_args[@]}" || return $?
    if [[ ${needs_update} -eq 0 ]]; then
      for source in "${source_species_input_fasta[@]}"; do echo "Skipped OMArk: $(basename "${source}")"; done
      return 0
    fi
    clear_directory_contents_safe "${dir_species_omark}" || return $?
    clear_directory_contents_safe "${dir_species_omamer}" || return $?
  fi
  omark_db_resolved=$(ensure_omark_database "${gg_workspace_dir}" "${omark_db_path}") || return $?
  omark_args+=(--genome "${dir_genome_evolution}" --db "${omark_db_resolved}"
    --cache "${omark_cache_dir:-${gg_workspace_output_dir}/species_omark_cache}"
    --scratch "${dir_tmp}/omamer_queries" --threads "${GG_TASK_CPUS}")
  [[ ${delete_tmp_dir} -eq 1 ]] || omark_args+=(--keep-query)
  if [[ "${source_species_input_dir}" == "${dir_sp_cds}" ]]; then
    omark_args+=(--cds-signature "${shared_protein_input_signature}")
    [[ ${species_protein_ready} -eq 0 ]] || omark_args+=(--translated "${dir_sp_protein}")
  fi
  python "${gg_support_dir}/species_omark.py" "${omark_args[@]}" || status=$?
  if [[ ${status} -eq 75 && "${source_species_input_dir}" == "${dir_sp_cds}" && ${species_protein_ready} -eq 0 ]]; then
    prepare_species_protein_tmp || return $?
    python "${gg_support_dir}/species_omark.py" "${omark_args[@]}" --translated "${dir_sp_protein}" || return $?
  elif [[ ${status} -ne 0 ]]; then
    return "${status}"
  fi
  echo "$(date): End: ${task}"
}

run_shared_omark_summary_stage() {
  local task="Summarizing OMArk species quality results"
  local omark_summary_needs_update=0
  local -a omark_summary_provenance_args=()

  if [[ ${shared_omark_summary_stage_done} -eq 1 ]]; then
    return 0
  fi
  shared_omark_summary_stage_done=1

  if [[ ${run_build_species_omark_summary} -ne 1 ]]; then
    gg_step_skip "${task}"
    return 0
  fi

  ensure_dir "${dir_species_omark}"
  if [[ -f "${dir_genome_evolution}/.omark-inputs.json" ]]; then
    # The shared result directories are immutable. Only the small summaries
    # are needed here, including in a later summary-only invocation.
    ensure_parent_dir "${file_species_omark_summary_table}"
    python "${gg_support_dir}/summarize_omark.py" --omark_outdir "${dir_species_omark}" \
      --selection "${dir_genome_evolution}/.omark-inputs.json" --outfile "${file_species_omark_summary_table}"
    return $?
  fi
  gg_artifact_contract_init omark_summary_provenance_args "genome_evolution_omark_summary" "all_species" "${genome_evolution_provenance_dir}/omark.summary.json"
  omark_summary_provenance_args+=(
    --output "summary=${file_species_omark_summary_table}"
    --parameter "absence_when_no_omark_outputs=valid"
  )
  gg_artifact_add_input_if_present omark_summary_provenance_args "omark_directory" "${dir_species_omark}"
  gg_artifact_prepare_stage omark_summary_needs_update run_build_species_omark_summary "${omark_summary_provenance_args[@]}" || return $?
  if [[ ${omark_summary_needs_update} -ne 1 ]]; then
    gg_step_skip "${task}"
    return 0
  fi
  gg_step_start "${task}"
  ensure_parent_dir "${file_species_omark_summary_table}"

  python "${gg_support_dir}/summarize_omark.py" \
    --omark_outdir "${dir_species_omark}" \
    --outfile "tmp.omark_summary.tsv"
  mv_out "tmp.omark_summary.tsv" "${file_species_omark_summary_table}"
  gg_artifact_record "${omark_summary_provenance_args[@]}"
  echo "$(date): End: ${task}"
}

species_protein_input_has_files() {
  local protein_files=()
  mapfile -t protein_files < <(gg_find_fasta_files "${dir_sp_protein_input}" 1)
  [[ ${#protein_files[@]} -gt 0 ]]
}

species_cds_input_has_files() {
  local cds_files=()
  mapfile -t cds_files < <(gg_find_fasta_files "${dir_sp_cds}" 1)
  [[ ${#cds_files[@]} -gt 0 ]]
}

effective_species_input_source_dir_path() {
  if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    echo "${dir_sp_protein_input}"
  else
    echo "${dir_sp_cds}"
  fi
}

compute_shared_protein_input_signature() {
  local input_file
  local -a input_files=()
  local metadata_source="species_cds"
  if [[ -s "${file_species_genetic_code}" ]]; then
    input_files+=( "${file_species_genetic_code}" )
  fi
  if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    metadata_source="species_protein"
    while IFS= read -r input_file; do
      input_files+=( "${input_file}" )
    done < <(gg_find_fasta_files "${dir_sp_protein_input}" 1)
  else
    while IFS= read -r input_file; do
      input_files+=( "${input_file}" )
    done < <(gg_find_fasta_files "${dir_sp_cds}" 1)
  fi

  python - \
    "${input_sequence_mode}" \
    "${genetic_code}" \
    "${metadata_source}" \
    "${species_tree_busco_mode}" \
    "${file_species_genetic_code}" \
    "${input_files[@]}" <<'PY'
import hashlib
import sys
from pathlib import Path

input_sequence_mode, genetic_code, metadata_source, busco_mode, genetic_code_path = sys.argv[1:6]
paths = [Path(value) for value in sys.argv[6:]]
genetic_code_resolved = Path(genetic_code_path).resolve()
digest = hashlib.sha256()
for key, value in (
    ("input_sequence_mode", input_sequence_mode),
    ("genetic_code", genetic_code),
    ("metadata_source", metadata_source),
    ("species_tree_busco_mode", busco_mode),
):
    digest.update(f"{key}={value}\0".encode("utf-8"))
entries = []
for path in paths:
    resolved = path.resolve()
    prefix = "species_genetic_code" if resolved == genetic_code_resolved else metadata_source
    entries.append((f"{prefix}/{path.name}", path))
for logical_name, path in sorted(entries):
    digest.update(logical_name.encode("utf-8"))
    digest.update(b"\0")
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
print("v3:" + digest.hexdigest())
PY
}

shared_protein_input_signature_is_current_schema() {
  local signature=${1:-}
  [[ "${signature}" == v3:* ]]
}

print_effective_genome_evolution_config_summary() {
  local species_protein_input_available=0
  local species_cds_input_available=0
  local species_genetic_code_table_present=0

  if species_protein_input_has_files; then
    species_protein_input_available=1
  fi
  if species_cds_input_has_files; then
    species_cds_input_available=1
  fi
  if [[ -s "${file_species_genetic_code}" ]]; then
    species_genetic_code_table_present=1
  fi

  gg_print_registered_config_summary \
    "gg_genome_evolution_entrypoint.sh" \
    "effective config summary (gg_genome_evolution_core.sh)" \
    genetic_code \
    busco_lineage \
    annotation_species \
    annotation_species_resolved \
    omark_db_path \
    omark_db_resolved \
    species_tree_output_storage \
    species_tree_zip_compression \
    species_tree_zip_compression_level \
    species_tree_rooting_method \
    species_tree_rooting_value \
    species_tree_busco_mode \
    species_tree_sequence_label \
    species_protein_input_available \
    species_cds_input_available \
    species_genetic_code_table_present \
    run_self_fractionation_bias \
    self_fractionation_bias_table
}

refresh_dir_for_shared_protein_input_signature() {
  local target_dir=$1
  local description=$2
  local signature=$3
  local stamp_file="${target_dir}/.shared_protein_input_signature"
  local previous_signature=""

  ensure_dir "${target_dir}"
  if [[ -s "${stamp_file}" ]]; then
    previous_signature=$(< "${stamp_file}")
  fi
  if [[ -n "${previous_signature}" && "${previous_signature}" != "${signature}" ]]; then
    if shared_protein_input_signature_is_current_schema "${previous_signature}"; then
      case "${artifact_stale_policy:-stop}" in
        stop)
          echo "Existing ${description} outputs do not match the current shared protein inputs." >&2
          echo "No output files were modified. Review the changed inputs, then rerun with artifact_stale_policy=rebuild to regenerate or artifact_stale_policy=reuse to keep the existing outputs." >&2
          return 3
          ;;
        reuse)
          echo "Warning: reusing stale ${description} outputs because artifact_stale_policy=reuse: ${target_dir}" >&2
          return 0
          ;;
        rebuild)
          echo "Shared protein input signature changed for ${description}. Clearing derived outputs in ${target_dir}"
          if ! clear_directory_contents_safe "${target_dir}"; then
            echo "Failed to clear ${description} directory after input signature change: ${target_dir}"
            return 1
          fi
          ;;
        *)
          echo "Invalid artifact_stale_policy=${artifact_stale_policy:-}; expected stop, reuse, or rebuild." >&2
          return 2
          ;;
      esac
    else
      echo "Legacy shared protein input signature found for ${description}."
      echo "Preserving existing outputs and upgrading the signature stamp in place: ${target_dir}"
    fi
  fi
  ensure_dir "${target_dir}"
  printf '%s\n' "${signature}" > "${stamp_file}"
}

species_tree_summary_generation_requested() {
  [[ ${run_concat_iqtree_protein} -eq 1 ||
    ${run_concat_iqtree_dna} -eq 1 ||
    ${run_astral_pep} -eq 1 ||
    ${run_astral_dna} -eq 1 ||
    ${run_convert_tree_format} -eq 1 ]]
}

refresh_species_tree_for_shared_protein_input_signature() {
  local signature=$1
  local stamp_file="${dir_species_tree}/.shared_protein_input_signature"
  local previous_signature=""

  ensure_dir "${dir_species_tree}"
  if [[ -s "${stamp_file}" ]]; then
    previous_signature=$(< "${stamp_file}")
  fi
  if [[ "${genome_evolution_mode}" == "orthogroup_selection" ]]; then
    if [[ "${previous_signature}" != "${signature}" ]]; then
      echo "Frozen species_tree signature is missing or differs from the inference inputs." >&2
      return 3
    fi
    return 0
  fi
  if [[ -n "${previous_signature}" && "${previous_signature}" != "${signature}" ]]; then
    if ! shared_protein_input_signature_is_current_schema "${previous_signature}"; then
      echo "Legacy shared protein input signature found for species_tree."
      echo "Preserving existing outputs and upgrading the signature stamp in place: ${dir_species_tree}"
    else
      case "${artifact_stale_policy:-stop}" in
        stop)
          echo "Existing species_tree outputs do not match the current shared protein inputs." >&2
          echo "No output files were modified. Review the changed inputs, then rerun with artifact_stale_policy=rebuild to regenerate or artifact_stale_policy=reuse to keep the existing outputs." >&2
          return 3
          ;;
        reuse)
          echo "Warning: reusing stale species_tree outputs because artifact_stale_policy=reuse: ${dir_species_tree}" >&2
          return 0
          ;;
        rebuild)
          if [[ ${species_tree_requested_for_orthofinder} -eq 0 ]]; then
            echo "Shared protein input signature changed for species_tree, but species-tree generation flags are disabled."
            echo "Keeping existing species_tree outputs until a species-tree stage is requested: ${dir_species_tree}"
            return 0
          fi
          echo "Shared protein input signature changed for species_tree. Clearing derived outputs in ${dir_species_tree}"
          if ! clear_directory_contents_safe "${dir_species_tree}"; then
            echo "Failed to clear species_tree directory after input signature change: ${dir_species_tree}"
            return 1
          fi
          ;;
        *)
          echo "Invalid artifact_stale_policy=${artifact_stale_policy:-}; expected stop, reuse, or rebuild." >&2
          return 2
          ;;
      esac
    fi
  fi
  ensure_dir "${dir_species_tree}"
  printf '%s\n' "${signature}" > "${stamp_file}"
}

cleanup_species_protein_tmp() {
  local cleanup_target
  for cleanup_target in "${dir_sp_protein}" "${dir_sp_protein}_orthofinder" "${dir_sp_protein}_core" "${dir_sp_protein}_additional"; do
    if [[ -d "${cleanup_target}" ]]; then
      echo "Removing temporary species_protein directory: ${cleanup_target}"
      rm -rf -- "${cleanup_target}"
    fi
  done
  species_protein_ready=0
}

stage_species_protein_fasta() {
  local source_fasta=$1
  local staged_fasta=$2
  ensure_parent_dir "${staged_fasta}"
  seqkit seq --threads "${GG_TASK_CPUS}" "${source_fasta}" --out-file "${staged_fasta}"
  if [[ ! -s "${staged_fasta}" ]]; then
    echo "Temporary species_protein FASTA was not created: ${staged_fasta}"
    exit 1
  fi
}

prepare_species_protein_orthofinder_dir() {
  local source_dir=$1
  local target_dir=$2
  local source_fasta source_name source_stem staged_fasta
  if [[ -e "${target_dir}" ]]; then
    rm -rf -- "${target_dir}"
  fi
  ensure_dir "${target_dir}"
  while IFS= read -r source_fasta; do
    source_name=$(basename "${source_fasta}")
    source_stem=${source_name%.gz}
    source_stem=${source_stem%.*}
    staged_fasta="${target_dir}/${source_stem}.fa"
    stage_species_protein_fasta "${source_fasta}" "${staged_fasta}"
  done < <(gg_find_fasta_files "${source_dir}" 1)
}

prepare_species_protein_tmp() {
  local cds_path cds sp_ub translated_file species_code protein_path
  local -a cds_files=()
  local -a protein_files=()

  if [[ ${species_protein_ready} -eq 1 ]]; then
    return 0
  fi

  gg_step_start "Prepare temporary species_protein FASTA files"
  cleanup_species_protein_tmp
  ensure_dir "${dir_sp_protein}"

  if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    check_species_protein_dir "${dir_sp_protein_input}"
    check_if_species_files_unique "${dir_sp_protein_input}" fasta
    mapfile -t protein_files < <(gg_find_fasta_files "${dir_sp_protein_input}" 1)
    for protein_path in "${protein_files[@]}"; do
      sp_ub=$(gg_species_name_from_path "$(basename "${protein_path}")")
      translated_file="${sp_ub}.fa.gz"
      echo "Copying protein FASTA: $(basename "${protein_path}") -> ${translated_file}"
      seqkit seq --threads "${GG_TASK_CPUS}" "${protein_path}" --out-file "${dir_sp_protein}/${translated_file}"
    done
    if [[ -s "${file_species_genetic_code}" ]]; then
      echo "species_genetic_code.tsv is ignored because species_protein inputs are provided: ${file_species_genetic_code}"
    fi
    species_protein_source="species_protein"
    species_protein_ready=1
    return 0
  fi
  if [[ "${input_sequence_mode}" != "protein" ]] && species_protein_input_has_files; then
    echo "Ignoring species_protein inputs in cds mode: ${dir_sp_protein_input}"
    echo "cds mode always generates temporary species_protein FASTA files from species_cds."
  fi

  if ! species_cds_input_has_files; then
    echo "protein mode requires either species_protein inputs or species_cds inputs for fallback translation."
    echo "Checked: ${dir_sp_protein_input} and ${dir_sp_cds}"
    exit 1
  fi
  if [[ ${run_cds_translation} -ne 1 ]]; then
    echo "run_cds_translation must be 1 when species proteins need to be generated from species_cds."
    exit 1
  fi

  check_species_cds_dir "${dir_sp_cds}"
  check_if_species_files_unique "${dir_sp_cds}" fasta
  prepare_species_genetic_code_table "${dir_sp_cds}" "${genetic_code}" "${file_species_genetic_code_resolved}" "${file_species_genetic_code}"
  mapfile -t cds_files < <(gg_find_fasta_files "${dir_sp_cds}" 1)
  for cds_path in "${cds_files[@]}"; do
    cds=$(basename "${cds_path}")
    if zgrep -q -e "^>.*[[:blank:]]" "${cds_path}"; then
      echo "Space (\" \") is detected. Please remove all annotation info after spaces in sequence names. Exiting: ${cds}"
      exit 1
    fi
    sp_ub=$(gg_species_name_from_path "${cds}")
    translated_file="${sp_ub}.fa.gz"
    species_code=$(lookup_species_genetic_code "${sp_ub}" "${file_species_genetic_code_resolved}")
    echo "Translation started: ${cds} (genetic_code=${species_code}) -> ${translated_file}"

    seqkit seq --remove-gaps --threads "${GG_TASK_CPUS}" "${cds_path}" |
      gg_prepare_cds_fasta_stream "${GG_TASK_CPUS}" "${species_code}" preserve-frame |
      seqkit translate --transl-table "${species_code}" --threads "${GG_TASK_CPUS}" |
      GG_FASTA_SPECIES="${sp_ub}" awk '
        BEGIN { species = ENVIRON["GG_FASTA_SPECIES"]; prefix = ">" species }
        /^>/ {
          if (index($0, prefix) == 1 && substr($0, length(prefix) + 1, 1) ~ /^[-_.]$/)
            $0 = ">" substr($0, length(prefix) + 2)
          $0 = ">" species "_" substr($0, 2)
        }
        { print }
      ' |
      sed -e '/^1 1$/d' -e 's/_frame=1[[:space:]]*//' |
      seqkit seq --threads "${GG_TASK_CPUS}" --out-file "${dir_sp_protein}/${translated_file}"
  done
  species_protein_source="species_cds"
  species_protein_ready=1
}

prepare_species_tree_input_dir() {
  if [[ "${input_sequence_mode}" == "protein" ]]; then
    prepare_species_protein_tmp
    species_tree_input_dir="${dir_sp_protein}"
  else
    species_tree_input_dir="${dir_sp_cds}"
  fi
}

root_species_tree() {
  local infile=$1
  local outfile=$2
  local tree_description=$3
  local root_log="${dir_tmp}/tmp.nwkit.root.$$.log"
  local outgroup_label_list=()
  local root_method="${species_tree_rooting_method}"
  local root_value="${species_tree_rooting_value}"
  local missing_outgroup=0
  local root_exit_code=0
  local -a nwkit_root_args=()
  ensure_parent_dir "${outfile}"
  rm -f -- "${outfile}" "${root_log}"

  nwkit_root_args=(--method "${root_method}" --infile "${infile}" --outfile "${outfile}")
  if [[ "${root_method}" == "outgroup" ]]; then
    mapfile -t outgroup_label_list < <(printf '%s' "${root_value}" | tr ',' '\n' | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//' -e '/^$/d')
    for outgroup_label in "${outgroup_label_list[@]}"; do
      if ! grep -q -F -- "${outgroup_label}" "${infile}"; then
        missing_outgroup=1
        break
      fi
    done
    if [[ ${missing_outgroup} -eq 1 ]]; then
      echo "Error: Outgroup labels (${root_value}) are not present in ${tree_description}."
      return 1
    fi
    nwkit_root_args+=(--outgroup "${root_value}")
  elif [[ "${root_method}" == "taxonomy" ]]; then
    ensure_dir "${dir_nwkit_download_dir}"
    nwkit_root_args+=(--download-dir "${dir_nwkit_download_dir}")
    nwkit_root_args+=(--species-parser "${species_label_parser}")
    if [[ -n "${species_label_regex}" ]]; then
      nwkit_root_args+=(--species-regex "${species_label_regex}")
    fi
    if [[ -n "${species_label_map_tsv}" ]]; then
      nwkit_root_args+=(--species-map-tsv "${species_label_map_tsv}")
    fi
    if [[ -n "${root_value}" ]]; then
      nwkit_root_args+=(--taxonomy-source "${root_value}")
    fi
  fi

  if nwkit root "${nwkit_root_args[@]}" 2> "${root_log}"; then
    root_exit_code=0
  else
    root_exit_code=$?
  fi

  if [[ ${root_exit_code} -eq 0 && -s "${outfile}" ]]; then
    rm -f -- "${root_log}"
    return 0
  fi

  echo "Error: Failed to root ${tree_description}."
  [[ -s "${root_log}" ]] && cat "${root_log}"
  rm -f -- "${root_log}"
  return 1
}

restore_rooted_tree_internal_support() {
  local rooted_tree=$1
  local support_source_tree=$2
  local tree_description=$3
  local tmp_with_support="${dir_tmp}/tmp.nwkit.transfer_support.$$.nwk"
  local transfer_log="${dir_tmp}/tmp.nwkit.transfer_support.$$.log"
  local transfer_exit_code=0

  if [[ ! -s "${rooted_tree}" ]]; then
    echo "Warning: Cannot restore ${tree_description} support values. Missing rooted tree: ${rooted_tree}"
    return 1
  fi
  if [[ ! -s "${support_source_tree}" ]]; then
    echo "Warning: Cannot restore ${tree_description} support values. Missing support source tree: ${support_source_tree}"
    return 1
  fi

  rm -f -- "${tmp_with_support}" "${transfer_log}"
  if nwkit transfer \
    --infile "${rooted_tree}" \
    --infile2 "${support_source_tree}" \
    --target intnode \
    --support yes \
    --name no \
    --length no \
    --outfile "${tmp_with_support}" \
    2> "${transfer_log}"; then
    transfer_exit_code=0
  else
    transfer_exit_code=$?
  fi

  if [[ ${transfer_exit_code} -eq 0 && -s "${tmp_with_support}" ]]; then
    echo "Restored internal support values for ${tree_description} with nwkit transfer."
    cp_out "${tmp_with_support}" "${rooted_tree}"
    rm -f -- "${tmp_with_support}" "${transfer_log}"
    return 0
  fi

  echo "Warning: Failed to restore internal support values for ${tree_description}. Keeping rooted tree as-is."
  [[ -s "${transfer_log}" ]] && cat "${transfer_log}"
  rm -f -- "${tmp_with_support}" "${transfer_log}"
  return 1
}

save_astral_label_tree() {
  local infile=$1
  local outfile=$2
  local tree_description=$3

  if [[ "${species_tree_rooting_method}" == "mad" || "${species_tree_rooting_method}" == "mv" ]]; then
    echo "Saving unrooted ${tree_description}; ${species_tree_rooting_method} rooting will be applied after IQ-TREE branch-length optimization."
    cp_out "${infile}" "${outfile}"
  else
    root_species_tree "${infile}" "${outfile}" "${tree_description}"
  fi
}

astral_label_tree_rooting_is_deferred() {
  [[ "${species_tree_rooting_method}" == "mad" || "${species_tree_rooting_method}" == "mv" ]]
}

transfer_deferred_astral_label_tree_roots() {
  local rooted_reference_tree=$1
  local tree_dir=$2
  local file_prefix=$3
  local tree_description=$4
  local label_tree=""
  local tmp_transfer_tree=""
  local -a label_trees=()

  if ! astral_label_tree_rooting_is_deferred; then
    return 0
  fi
  if [[ ! -s "${rooted_reference_tree}" ]]; then
    echo "Warning: Cannot transfer ${species_tree_rooting_method} root to ${tree_description}. Missing rooted reference tree: ${rooted_reference_tree}"
    return 1
  fi

  shopt -s nullglob
  label_trees=("${tree_dir}/${file_prefix}".*.nwk)
  shopt -u nullglob
  for label_tree in "${label_trees[@]}"; do
    if [[ "$(basename "${label_tree}")" == "${file_prefix}.optimized.nwk" ]]; then
      continue
    fi
    tmp_transfer_tree="${tree_dir}/tmp.$(basename "${label_tree}").transfer.$$"
    rm -f -- "${tmp_transfer_tree}"
    if nwkit root \
      --method transfer \
      --infile "${label_tree}" \
      --infile2 "${rooted_reference_tree}" \
      --outfile "${tmp_transfer_tree}"; then
      mv_out "${tmp_transfer_tree}" "${label_tree}"
      Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="${label_tree}"
    else
      echo "Warning: Failed to transfer ${species_tree_rooting_method} root to ${label_tree}."
      rm -f -- "${tmp_transfer_tree}"
    fi
  done
}

normalize_iq2mc_constraint_tree() {
  local infile=$1
  local tmpfile

  if [[ ! -s "${infile}" ]]; then
    echo "Error: Constraint tree file is missing or empty: ${infile}"
    return 1
  fi

  tmpfile=$(mktemp "${dir_tmp}/tmp.iq2mc.constraint.XXXXXX")
  # IQ-TREE's dated-tree parser rejects spaces after commas inside B(...) labels.
  tr -d '\r' < "${infile}" | sed -E 's/,[[:space:]]+/,/g; s/[[:space:]]+$//' > "${tmpfile}"

  if [[ ! -s "${tmpfile}" ]]; then
    echo "Error: Failed to normalize IQ2MC constraint tree: ${infile}"
    rm -f -- "${tmpfile}"
    return 1
  fi

  mv_out "${tmpfile}" "${infile}"
  return 0
}

resolve_mcmctree_time_scale_factor() {
  local scale_source=""
  if [[ -n "${mcmctree_time_scale_factor_cache}" ]]; then
    printf '%s\n' "${mcmctree_time_scale_factor_cache}"
    return 0
  fi
  if [[ -s "${file_constrained_tree}" ]]; then
    scale_source="${file_constrained_tree}"
  elif [[ -s "${file_iq2mc_rooted_tree:-}" ]]; then
    scale_source="${file_iq2mc_rooted_tree}"
  fi
  if [[ -z "${scale_source}" ]]; then
    mcmctree_time_scale_factor_cache="1"
    printf '%s\n' "${mcmctree_time_scale_factor_cache}"
    return 0
  fi
  mcmctree_time_scale_factor_cache=$(python "${gg_support_dir}/mcmctree_time_scale.py" \
    factor \
    --infile "${scale_source}" \
    --target-max "10")
  if [[ -z "${mcmctree_time_scale_factor_cache}" ]]; then
    echo "Error: Failed to resolve MCMCTree time scale factor." >&2
    return 1
  fi
  printf '%s\n' "${mcmctree_time_scale_factor_cache}"
}

scale_mcmctree_calibrations_file() {
  local infile=$1
  local outfile=$2
  local scale_factor=$3
  local direction=$4
  python "${gg_support_dir}/mcmctree_time_scale.py" \
    scale-calibrations \
    --infile "${infile}" \
    --outfile "${outfile}" \
    --scale "${scale_factor}" \
    --direction "${direction}"
}

scale_mcmctree_ctl_rootage_file() {
  local infile=$1
  local outfile=$2
  local scale_factor=$3
  local direction=$4
  python "${gg_support_dir}/mcmctree_time_scale.py" \
    scale-ctl-rootage \
    --infile "${infile}" \
    --outfile "${outfile}" \
    --scale "${scale_factor}" \
    --direction "${direction}"
}

extract_scaled_mcmctree_figtree() {
  local infile=$1
  local outfile=$2
  local scale_factor=$3
  nwkit convert --infile "${infile}" --outfile "${outfile}" \
    --from auto --to figtree --time-factor "${scale_factor}"
}

validate_mcmctree_figtree() {
  nwkit validate --infile "$1" --require-all-lengths yes --fail-on-issue yes > /dev/null
}

extract_mcmctree_conversion_inputs() {
  nwkit convert --infile "$1" --outfile "$2/mcmctree_95CI.nhx" --to nhx || return $?
  nwkit convert --infile "$1" --outfile "$2/mcmctree_no95CI.nwk" --to newick --age-ci drop
}

iq2mc_option_supported() {
  local candidate=$1
  local resolved_candidate
  local probe_prefix
  local probe_aln
  local probe_tree
  local probe_rc=1
  local probe_hessian=""
  resolved_candidate=$(command -v "${candidate}" 2> /dev/null || true)

  # Avoid pipefail+SIGPIPE false negatives from `... | grep -q`.
  if grep -q -- "--mcmc-bds" < <("${candidate}" -h 2>&1 || true); then
    return 0
  fi
  if command -v strings > /dev/null 2>&1 && [[ -n "${resolved_candidate}" ]]; then
    if grep -q -- "--mcmc-bds" < <(strings "${resolved_candidate}" 2> /dev/null || true); then
      return 0
    fi
  fi

  # Fallback: run a tiny dating job to detect support reliably.
  probe_prefix="${dir_tmp}/tmp.iq2mc_probe.$$"
  probe_aln="${probe_prefix}.fa"
  probe_tree="${probe_prefix}.nwk"
  probe_hessian="${probe_prefix}.mcmctree.hessian"
  cat > "${probe_aln}" << 'EOF'
>a
ACGT
>b
ACGT
>c
ACGT
EOF
  cat > "${probe_tree}" << 'EOF'
((a:0.1,b:0.1):0.1,c:0.1);
EOF
  if [[ -s "${probe_aln}" && -s "${probe_tree}" ]]; then
    if "${candidate}" \
      -s "${probe_aln}" \
      -te "${probe_tree}" \
      -m JC \
      -n 0 \
      -T 1 \
      --dating mcmctree \
      --mcmc-bds 1,1,0.5 \
      --prefix "${probe_prefix}" \
      --redo > /dev/null 2>&1; then
      probe_rc=0
    else
      probe_rc=$?
    fi
  fi
  if [[ ${probe_rc} -eq 0 && -s "${probe_hessian}" ]]; then
    rm -f -- "${probe_aln}" "${probe_tree}" "${probe_prefix}".* 2> /dev/null || true
    return 0
  fi
  rm -f -- "${probe_aln}" "${probe_tree}" "${probe_prefix}".* 2> /dev/null || true

  return 1
}

resolve_iq2mc_binary() {
  local candidate
  for candidate in iqtree3 iqtree; do
    if ! command -v "${candidate}" > /dev/null 2>&1; then
      continue
    fi
    if iq2mc_option_supported "${candidate}"; then
      echo "${candidate}"
      return 0
    fi
  done
  return 1
}

count_newick_tips() {
  local tree_file=$1
  python - "${tree_file}" << 'PY'
import sys
from Bio import Phylo
try:
    tree = Phylo.read(sys.argv[1], "newick")
    print(len(tree.get_terminals()))
except Exception:
    print(0)
PY
}

build_astral_input() {
  local tree_dir=$1
  local merged_file=$2
  local min_tips=$3
  local kept skipped ntips tree_file
  local -a tree_files

  kept=0
  skipped=0
  : > "${merged_file}"

  mapfile -t tree_files < <(find "${tree_dir}" -maxdepth 1 -type f -name "*.nwk" | sort)
  if [[ ${#tree_files[@]} -eq 0 ]]; then
    echo "No gene-tree files were found for ASTRAL in: ${tree_dir}"
    rm -f -- "${merged_file}"
    return 1
  fi

  for tree_file in "${tree_files[@]}"; do
    ntips=$(count_newick_tips "${tree_file}")
    if [[ "${ntips}" -ge "${min_tips}" ]]; then
      cat "${tree_file}" >> "${merged_file}"
      echo "" >> "${merged_file}"
      kept=$((kept + 1))
    else
      skipped=$((skipped + 1))
      echo "Skipped for ASTRAL (tips=${ntips} < ${min_tips}): $(basename "${tree_file}")"
    fi
  done

  echo "ASTRAL input tree filtering summary: kept=${kept}, skipped=${skipped}, min_tips=${min_tips}"
  if [[ ${kept} -eq 0 ]]; then
    rm -f -- "${merged_file}"
    return 1
  fi
  return 0
}

optimize_astral_tree_branch_lengths() {
  local astral_support_tree=$1
  local concat_alignment=$2
  local model=$3
  local optimized_outfile=$4
  local tag=$5
  local tmp_topology="tmp.astral.${tag}.topology.nwk"
  local iqtree_prefix="tmp.astral.${tag}.optimized"
  local tmp_concat_alignment="tmp.astral.${tag}.concat.fasta"
  local tmp_rooted_optimized_tree="tmp.astral.${tag}.optimized.rooted.nwk"
  local tmp_optimized_tree_with_support="tmp.astral.${tag}.optimized.with_support.nwk"

  if [[ ! -s "${astral_support_tree}" ]]; then
    echo "Warning: Cannot optimize ASTRAL tree branch lengths. Missing tree: ${astral_support_tree}"
    return 1
  fi
  if [[ ! -s "${concat_alignment}" ]]; then
    echo "Warning: Cannot optimize ASTRAL tree branch lengths. Missing alignment: ${concat_alignment}"
    return 1
  fi

  rm -f -- "${tmp_topology}" "${iqtree_prefix}".* "${tmp_concat_alignment}" "${tmp_rooted_optimized_tree}" "${tmp_optimized_tree_with_support}"
  if ! python "${gg_support_dir}/write_newick_topology.py" \
    --infile "${astral_support_tree}" \
    --outfile "${tmp_topology}" \
    --parser 0; then
    echo "Warning: Failed to sanitize ASTRAL topology for IQ-TREE branch-length optimization."
    rm -f -- "${tmp_topology}" "${iqtree_prefix}".* "${tmp_concat_alignment}" "${tmp_rooted_optimized_tree}" "${tmp_optimized_tree_with_support}"
    return 1
  fi
  seqkit seq --threads 1 "${concat_alignment}" --out-file "${tmp_concat_alignment}"
  if [[ ! -s "${tmp_concat_alignment}" ]]; then
    echo "Warning: Failed to prepare alignment for IQ-TREE branch-length optimization: ${concat_alignment}"
    rm -f -- "${tmp_topology}" "${iqtree_prefix}".* "${tmp_concat_alignment}" "${tmp_rooted_optimized_tree}" "${tmp_optimized_tree_with_support}"
    return 1
  fi

  iqtree \
    -s "${tmp_concat_alignment}" \
    -te "${tmp_topology}" \
    -m "${model}" \
    -n 0 \
    -T "${GG_TASK_CPUS}" \
    "${iqtree_full_mem_args[@]}" \
    --prefix "${iqtree_prefix}" \
    --seed 12345 \
    --redo

  if [[ ! -s "${iqtree_prefix}.treefile" ]]; then
    echo "Warning: IQ-TREE optimization did not produce a tree for ${tag}."
    rm -f -- "${tmp_topology}" "${iqtree_prefix}".* "${tmp_concat_alignment}" "${tmp_rooted_optimized_tree}" "${tmp_optimized_tree_with_support}"
    return 1
  fi

  local root_exit_code=0
  if root_species_tree \
    "${iqtree_prefix}.treefile" \
    "${tmp_rooted_optimized_tree}" \
    "optimized ASTRAL ${tag} tree"; then
    root_exit_code=0
  else
    root_exit_code=$?
  fi
  if [[ ${root_exit_code} -ne 0 || ! -s "${tmp_rooted_optimized_tree}" ]]; then
    echo "Warning: Failed to save optimized ASTRAL ${tag} tree."
    rm -f -- "${tmp_topology}" "${iqtree_prefix}".* "${tmp_concat_alignment}" "${tmp_rooted_optimized_tree}" "${tmp_optimized_tree_with_support}"
    return 1
  fi

  local transfer_exit_code=0
  if nwkit transfer \
    --infile "${tmp_rooted_optimized_tree}" \
    --infile2 "${astral_support_tree}" \
    --target intnode \
    --support yes \
    --name no \
    --length no \
    --outfile "${tmp_optimized_tree_with_support}"; then
    transfer_exit_code=0
  else
    transfer_exit_code=$?
  fi
  local copy_exit_code=0
  if [[ ${transfer_exit_code} -eq 0 && -s "${tmp_optimized_tree_with_support}" ]]; then
    if cp_out "${tmp_optimized_tree_with_support}" "${optimized_outfile}"; then
      copy_exit_code=0
    else
      copy_exit_code=$?
    fi
  else
    echo "Warning: Failed to transfer ASTRAL support values to optimized ${tag} tree. Keeping branch-length-optimized tree without support transfer."
    if cp_out "${tmp_rooted_optimized_tree}" "${optimized_outfile}"; then
      copy_exit_code=0
    else
      copy_exit_code=$?
    fi
  fi
  rm -f -- "${tmp_topology}" "${iqtree_prefix}".* "${tmp_concat_alignment}" "${tmp_rooted_optimized_tree}" "${tmp_optimized_tree_with_support}"

  if [[ ${copy_exit_code} -ne 0 || ! -s "${optimized_outfile}" ]]; then
    echo "Warning: Failed to write optimized ASTRAL ${tag} tree."
    return 1
  fi
  return 0
}

orthofinder_output_directory_cleanup() {
  local target_dir=$1
  local _threads=${2:-1}
  local working_dir="${target_dir}/WorkingDirectory"
  # Call only after the complete all-species result has been validated,
  # published, and recorded. The core run still needs this data for --assign.
  if [[ -L "${target_dir}" || -L "${working_dir}" ]]; then
    echo "Refusing to remove a symlinked OrthoFinder WorkingDirectory: ${working_dir}" >&2
    return 1
  fi
  if [[ -d "${working_dir}" ]]; then
    echo "Removing OrthoFinder WorkingDirectory after validated completion: ${working_dir}"
    if ! rm -rf -- "${working_dir}"; then
      return 1
    fi
  fi
  if [[ -d "${target_dir}" ]]; then
    remove_empty_subdirs "${target_dir}"
  fi
}

detect_orthofinder_version() {
  local version_output version
  version_output=$("${orthofinder_binary}" -v 2>&1 || true)
  version_output=$(printf '%s\n' "${version_output}" | sed -E $'s/\x1B\\[[0-9;?]*[ -/]*[@-~]//g')
  version=$(printf '%s\n' "${version_output}" | awk '
    match($0, /[Oo]rtho[Ff]inder:?v?[[:space:]]*[0-9]+([.][0-9]+)*/) {
      version = substr($0, RSTART, RLENGTH)
      sub(/^.*[Oo]rtho[Ff]inder:?v?[[:space:]]*/, "", version)
      print version
      exit
    }
    match($0, /[Vv]ersion[[:space:]:]*v?[0-9]+([.][0-9]+)*/) {
      version = substr($0, RSTART, RLENGTH)
      sub(/^.*[Vv]ersion[[:space:]:]*v?/, "", version)
      print version
      exit
    }
  ')
  printf '%s\n' "${version}"
}

validate_orthofinder_run_completion() {
  local result_dir=$1
  local native_log="${result_dir}/Log.txt"
  if [[ ! -f "${native_log}" || ! -s "${native_log}" || -L "${native_log}" ]] ||
     ! awk '/(^| : )OrthoFinder run completed$/ { complete = 1 } END { exit !complete }' "${native_log}"; then
    echo "OrthoFinder did not record native run completion: ${native_log}" >&2
    echo "Retaining staged results and WorkingDirectory; incomplete results will not be published." >&2
    return 1
  fi
}

orthofinder_supports_root_hog_equivalent() {
  local version=$1
  local major minor
  if [[ ! "${version}" =~ ^([0-9]+)(\.([0-9]+))? ]]; then
    return 1
  fi

  major=${BASH_REMATCH[1]}
  minor=${BASH_REMATCH[3]:-0}
  [[ ${major} -gt 3 || ( ${major} -eq 3 && ${minor} -ge 1 ) ]]
}

copy_root_hog_equivalent_from_orthogroups() {
  local source_dir=$1
  local target_dir=$2
  local orthofinder_version=$3
  local source_og="${source_dir}/Orthogroups/Orthogroups.tsv"
  local source_genecount="${source_dir}/Orthogroups/Orthogroups.GeneCount.tsv"
  local target_readme="${target_dir}/README.txt"

  if [[ ! -s "${source_og}" || ! -s "${source_genecount}" ]]; then
    echo "OrthoFinder v3.1+ root-HOG-equivalent source files were not found."
    echo "Expected: ${source_og}"
    echo "Expected: ${source_genecount}"
    return 1
  fi

  ensure_dir "${target_dir}"
  echo "Treating OrthoFinder Orthogroups.tsv as the root-level HOG equivalent for OrthoFinder ${orthofinder_version}."
  cp_out "${source_og}" "${target_dir}/Orthogroups.tsv" || return 1
  cp_out "${source_genecount}" "${target_dir}/Orthogroups.GeneCount.tsv" || return 1
  {
    printf 'The files in this directory were created by gg_genome_evolution_core.sh.\n'
    printf 'Detected OrthoFinder version: %s\n' "${orthofinder_version}"
    printf 'For OrthoFinder version >= 3.1, Orthogroups/Orthogroups.tsv is treated as the root-level HOG equivalent.\n'
    printf 'OrthoFinder v3.1+ writes root-level HOG content into Orthogroups/Orthogroups.tsv and may omit Phylogenetic_Hierarchical_Orthogroups/N0.tsv from the final output.\n'
    printf 'Source Orthogroups.tsv: %s\n' "${source_og}"
    printf 'Source Orthogroups.GeneCount.tsv: %s\n' "${source_genecount}"
  } > "${target_readme}" || return 1
}

busco_reconciliation() {
  local infile=$1 indir=$2 outdir=$3
  local busco_id=${infile%%.*}
  local work
  work=$(mktemp -d "./${busco_id}.reconciliation.XXXXXX") || return $?
  local args=(root --method reconciliation --infile "${indir}/${infile}"
    --species-tree "${file_dated_species_tree}" --species-parser "${species_label_parser}"
    --duplication-cost "${reconciliation_duplication_cost}" --loss-cost "${reconciliation_loss_cost}"
    --outfile "${work}/selected.nwk" --candidates-out "${work}/roots.nwk")
  if [[ -n "${species_label_regex}" ]]; then
    args+=(--species-regex "${species_label_regex}")
  fi
  if [[ -n "${species_label_map_tsv}" ]]; then
    args+=(--species-map-tsv "${species_label_map_tsv}")
  fi
  nwkit "${args[@]}" || return $?
  mv_out "${work}/roots.nwk" "${outdir}/${busco_id}.busco.roots.nwk" || return $?
  rm -rf -- "${work}"
}

busco_species_tree_assisted_gene_tree_rooting() {
  infile=$1
  indir=$2
  intreedir=$3
  outdir_txt=$4
  outdir_nwk=$5
  busco_id=${infile%%.*}
  intree="${intreedir}/${busco_id}.busco.nwk"
  outfile_txt="${outdir_txt}/${busco_id}.busco.root.txt"
  outfile_nwk="${outdir_nwk}/${busco_id}.busco.root.nwk"
  local outfile_comparison="${outdir_txt}/${busco_id}.busco.root.tsv"
  local outfile_plot="${outdir_txt}/${busco_id}.busco.root.pdf"
  if [[ -s "${outfile_txt}" && -s "${outfile_nwk}" && -s "${outfile_comparison}" && -s "${outfile_plot}" ]]; then
    return 0
  fi
  echo "Start NWKIT root selection against reconciliation candidates: ${busco_id}"

  python "${gg_support_dir}/species_tree_guided_gene_tree_rooting.py" \
    --candidate-trees "${indir}/${infile}" \
    --in-tree "${intree}" \
    --out-tree "${busco_id}.root.nwk" \
    --comparison-table "${busco_id}.root.tsv" \
    --comparison-plot "${busco_id}.root.pdf" \
    --species-parser "${species_label_parser}" \
    2>&1 | tee "${busco_id}.root.txt" || return $?

  if [[ -s "${busco_id}.root.nwk" ]]; then
    mv_out_bundle \
      "${busco_id}.root.txt" "${outfile_txt}" \
      "${busco_id}.root.nwk" "${outfile_nwk}" \
      "${busco_id}.root.tsv" "${outfile_comparison}" \
      "${busco_id}.root.pdf" "${outfile_plot}" || return $?
  fi
}

busco_grampa() {
  (
    local indir outdir outfile support_dir species_tree map_file="" work_dir prior_file locus_model="" locus_species=""
    indir=$(gg_resolve_physical_path "$1") || return $?
    outdir=$(gg_resolve_physical_path "$2") || return $?
    ensure_dir "${outdir}" || return $?
    outfile=$(gg_resolve_physical_path "$3") || return $?
    support_dir=$(gg_resolve_physical_path "${gg_support_dir}") || return $?
    species_tree=$(gg_resolve_physical_path "${file_dated_species_tree}") || return $?
    if [[ -n "${grampa_locus_model:-}" ]]; then
      locus_model=$(gg_resolve_physical_path "${grampa_locus_model}") || return $?
      if [[ -z "${grampa_locus_species_tree:-}" ]]; then
        echo "Set grampa_locus_species_tree explicitly in generations; workflow dating units are not assumed." >&2
        return 1
      fi
      locus_species=$(gg_resolve_physical_path "${grampa_locus_species_tree}") || return $?
      case "${locus_model}" in
        "${outdir}"|"${outdir}/"*)
          echo "The locus model must be outside the result directory to preserve research inputs." >&2
          return 1
          ;;
      esac
      case "${locus_species}" in
        "${outdir}"|"${outdir}/"*)
          echo "The locus species tree must be outside the result directory." >&2
          return 1
          ;;
      esac
      if [[ -z "${grampa_h1}" ]]; then
        echo "Experimental locus reconciliation requires an explicit grampa_h1." >&2
        return 1
      fi
      if [[ ! "${grampa_locus_bootstrap:-0}" =~ ^(0|[1-9][0-9]*)$ ]]; then
        echo "grampa_locus_bootstrap must be a nonnegative integer." >&2
        return 1
      fi
      case "${grampa_locus_null_calibration:-plug-in}" in
        plug-in) ;;
        grid-supremum)
          if [[ "${grampa_locus_bootstrap:-0}" == 0 ]]; then
            echo "grid-supremum requires positive grampa_locus_bootstrap." >&2
            return 1
          fi
          ;;
        *) echo "Unknown grampa_locus_null_calibration." >&2; return 1 ;;
      esac
    fi
    if [[ -n "${species_label_map_tsv}" ]]; then
      map_file=$(gg_resolve_physical_path "${species_label_map_tsv}") || return $?
    fi
    local nwk_files=()
    shopt -s nullglob
    shopt -u dotglob
    nwk_files=("${indir}"/*.nwk)
    if [[ ${#nwk_files[@]} -eq 0 ]]; then
      for prior_file in "${outfile}" "${outdir}/best_mul_tree.nwk" \
        "${outdir}/grampa_checknums.txt" "${outdir}/grampa_det.txt" "${outdir}/grampa_out.txt" \
        "${outdir}/nwkit_mul_reconcile.json" "${outdir}/grampa_input_species_tree.nwk" \
        "${outdir}/grampa_input_gene_trees.nwk" "${outdir}/busco_genetree_filenames.txt" \
        "${outdir}/locus"; do
        if [[ -e "${prior_file}" || -L "${prior_file}" ]]; then
          echo "No rooted gene trees in ${indir}; preserving prior MUL results without recording them as current." >&2
          return 1
        fi
      done
      echo "Skipping NWKIT MUL reconciliation because no rooted gene trees were found in: ${indir}"
      return 0
    fi
    ensure_dir "${dir_tmp:-.}" || return $?
    work_dir=$(mktemp -d "${dir_tmp:-.}/tmp.mul-reconcile.XXXXXX") || return $?
    work_dir=$(gg_resolve_physical_path "${work_dir}") || return $?
    trap 'rm -rf -- "${work_dir}"' EXIT
    cd "${work_dir}" || return $?
    ensure_dir "./grampa_out" || return $?
    local prepare_args=(--species-tree "${species_tree}"
      --gene-tree-dir "${indir}"
      --species-parser "${species_label_parser}"
      --species-out "grampa_input_species_tree.nwk"
      --genes-out "grampa_input_gene_trees.nwk"
      --names-out "busco_genetree_filenames.txt")
    if [[ -n "${species_label_regex}" ]]; then
      prepare_args+=(--species-regex "${species_label_regex}")
    fi
    if [[ -n "${map_file}" ]]; then
      prepare_args+=(--species-map-tsv "${map_file}")
    fi
    if [[ -n "${locus_model}" ]]; then
      ensure_dir "./locus" || return $?
      prepare_args+=(--locus-model "${locus_model}" --locus-model-out "./locus/input_model.json"
        --locus-species-tree "${locus_species}" --locus-species-out "./locus/species_tree.nwk")
    fi
    python "${support_dir}/prepare_mul_reconcile.py" "${prepare_args[@]}" || return $?
    echo "Number of rooted gene trees passed to NWKIT MUL reconciliation: ${#nwk_files[@]}"

    local grampa_args=(mul-reconcile
      --species-tree "grampa_input_species_tree.nwk"
      --infile "grampa_input_gene_trees.nwk"
      --species-regex '^.*_([^_]+)$'
      --outfile "./grampa_out/grampa-scores.txt"
      --report "./grampa_out/grampa-detailed.txt"
      --check-out "./grampa_out/grampa-checknums.txt"
      --tree-out "./grampa_out/best_mul_tree.nwk"
      --model-out "./grampa_out/nwkit_mul_reconcile.json"
      --cpus "${GG_TASK_CPUS}"
    )
    if [[ -n "${grampa_h1}" ]]; then
      local grampa_h1_normalized=${grampa_h1//_/-}
      grampa_args+=(--h1 "${grampa_h1_normalized}")
    fi

    nwkit "${grampa_args[@]}" || return $?
    local grampa_det_file="./grampa_out/grampa-detailed.txt"
    local grampa_out_file="./grampa_out/grampa-scores.txt"
    local grampa_checknums_file="./grampa_out/grampa-checknums.txt"

    python "${support_dir}/parse_grampa.py" \
      --grampa_det "${grampa_det_file}" \
      --grampa_out "${grampa_out_file}" \
      --gene_trees "./grampa_input_gene_trees.nwk" \
      --species_tree "./grampa_input_species_tree.nwk" \
      --ncpu "${GG_TASK_CPUS}" \
      --sorted_gene_tree_file_names "./busco_genetree_filenames.txt" || return $?

    local locus_output_pairs=()
    if [[ -n "${locus_model}" ]]; then
      echo "Experimental DL+ILS comparison: workflow curation and gene-tree inference errors are not calibrated; no automatic WGD decision." >&2
      local locus_args=(mul-reconcile --score-model locus-mc
        --species-tree "./locus/species_tree.nwk" --infile "grampa_input_gene_trees.nwk"
        --species-regex '^.*_([^_]+)$' --h1 "${grampa_h1_normalized}"
        --locus-model "./locus/input_model.json" --locus-bootstrap "${grampa_locus_bootstrap:-0}"
        --outfile "./locus/scores.tsv" --report "./locus/families.tsv"
        --check-out "./locus/checks.tsv" --model-out "./locus/results.json" --cpus "${GG_TASK_CPUS}")
      if [[ -n "${grampa_locus_h2:-}" ]]; then
        locus_args+=(--h2 "${grampa_locus_h2//_/-}")
      fi
      if [[ "${grampa_locus_bootstrap:-0}" != 0 ]]; then
        locus_args+=(--locus-null-calibration "${grampa_locus_null_calibration:-plug-in}"
          --locus-calibration-out "./locus/null_search.tsv")
      fi
      nwkit "${locus_args[@]}" || return $?
      locus_output_pairs=("./locus" "${outdir}/locus")
    elif [[ -e "${outdir}/locus" ]]; then
      echo "Retaining previous experimental locus results; they are not part of this D+L-only analysis." >&2
    fi

    if [[ -s "${grampa_checknums_file}" && -s "${grampa_det_file}" && -s "${grampa_out_file}" && -s "grampa_summary.tsv" ]]; then
      mv_out_bundle \
        "./grampa_out/best_mul_tree.nwk" "${outdir}/best_mul_tree.nwk" \
        "${grampa_checknums_file}" "${outdir}/grampa_checknums.txt" \
        "${grampa_det_file}" "${outdir}/grampa_det.txt" \
        "${grampa_out_file}" "${outdir}/grampa_out.txt" \
        "./grampa_out/nwkit_mul_reconcile.json" "${outdir}/nwkit_mul_reconcile.json" \
        "./grampa_input_species_tree.nwk" "${outdir}/grampa_input_species_tree.nwk" \
        "./grampa_input_gene_trees.nwk" "${outdir}/grampa_input_gene_trees.nwk" \
        "./busco_genetree_filenames.txt" "${outdir}/busco_genetree_filenames.txt" \
        "./grampa_summary.tsv" "${outfile}" "${locus_output_pairs[@]}" || return $?
    else
      echo "NWKIT MUL reconciliation output files are missing." >&2
      return 1
    fi
  )
}

grampa_locus_provenance() {
  local -n locus_provenance_args=$1
  local output_root=$2
  locus_provenance_args+=(--parameter "locus_model=${grampa_locus_model}"
    --parameter "locus_species_tree=${grampa_locus_species_tree}"
    --parameter "locus_h2=${grampa_locus_h2}"
    --parameter "locus_bootstrap=${grampa_locus_bootstrap}"
    --parameter "locus_null_calibration=${grampa_locus_null_calibration}")
  if [[ -n "${grampa_locus_model}" ]]; then
    locus_provenance_args+=(--input "locus_config=${grampa_locus_model}"
      --input "locus_species=${grampa_locus_species_tree}"
      --optional-output "locus_bundle=${output_root}/locus")
  fi
}



input_sequence_mode=$(gg_normalize_input_sequence_mode "${input_sequence_mode}")

species_protein_ready=0
species_protein_source=""
species_tree_sequence_label="cds"
species_tree_busco_mode="transcriptome"
single_copy_fasta_glob="*.cds.fa.gz"
single_copy_aln_glob="*.cds.aln.fa.gz"
single_copy_trimal_glob="*.trimal.fa.gz"
single_copy_fasta_suffix=".cds.fa.gz"
single_copy_aln_suffix=".cds.aln.fa.gz"
single_copy_trimal_suffix=".trimal.fa.gz"
genome_busco_fasta_glob="*.busco.cds.fa.gz"
genome_busco_aln_glob="*.busco.cds.aln.fa.gz"
genome_busco_trimal_glob="*.busco.trimal.fa.gz"
genome_busco_fasta_suffix=".busco.cds.fa.gz"
genome_busco_aln_suffix=".busco.cds.aln.fa.gz"
genome_busco_trimal_suffix=".busco.trimal.fa.gz"
if [[ "${input_sequence_mode}" == "protein" ]]; then
  species_tree_sequence_label="pep"
  species_tree_busco_mode="proteins"
  single_copy_fasta_glob="*.pep.fa.gz"
  single_copy_aln_glob="*.pep.aln.fa.gz"
  single_copy_trimal_glob="*.pep.trimal.fa.gz"
  single_copy_fasta_suffix=".pep.fa.gz"
  single_copy_aln_suffix=".pep.aln.fa.gz"
  single_copy_trimal_suffix=".pep.trimal.fa.gz"
  genome_busco_fasta_glob="*.busco.pep.fa.gz"
  genome_busco_aln_glob="*.busco.pep.aln.fa.gz"
  genome_busco_trimal_glob="*.busco.pep.trimal.fa.gz"
  genome_busco_fasta_suffix=".busco.pep.fa.gz"
  genome_busco_aln_suffix=".busco.pep.aln.fa.gz"
  genome_busco_trimal_suffix=".busco.pep.trimal.fa.gz"
fi





species_tree_rooting_method=""
species_tree_rooting_value=""



# Directories
# Selection consumes the completed inference, not a newly resolved CDS view.
# Its original byte-identical inputs remain authoritative even if a later
# annotation run republishes equivalent compressed FASTA files.
frozen_orthogroup_sequence_input_dir() {
  python - "${gg_support_dir}" "${gg_workspace_dir}" "${gg_workspace_output_dir}" \
    "${input_sequence_mode}" "${genetic_code}" <<'PY_FROZEN'
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
from artifact_provenance import SCHEMA_VERSION, ProvenanceError, load_manifest, resolve_reference, sha256_path

workspace = Path(sys.argv[2])
output = Path(sys.argv[3])
manifest = output / "artifact_provenance/genome_evolution/orthofinder.json"
try:
    payload = load_manifest(manifest)
    if (payload.get("schema_version") != SCHEMA_VERSION or payload.get("step") != "orthofinder"
            or payload.get("family_id") != "all_species"):
        raise ValueError("not a completed all-species OrthoFinder contract")
    for key, value in zip(("input_sequence_mode", "genetic_code"), sys.argv[4:6], strict=True):
        if payload.get("parameters", {}).get(key) != value:
            raise ValueError(f"frozen inference parameter changed: {key}")
    entries = [entry for entry in payload["inputs"] if entry.get("label") == "species_sequences"]
    if len(entries) != 1 or entries[0].get("artifact_type") != "directory":
        raise ValueError("expected exactly one species_sequences directory")
    entry = entries[0]
    if entry.get("scope") not in {"workspace", "absolute"}:
        raise ValueError("unsupported species_sequences path scope")
    path = resolve_reference(entry, output / ".gg_global_artifacts", workspace)
    digest, size, kind = sha256_path(path)
    if kind != "directory" or digest != entry.get("sha256") or size != entry.get("size_bytes"):
        raise ValueError("frozen inference species_sequences changed")
except (OSError, ValueError, KeyError, TypeError, ProvenanceError) as exc:
    print(f"Cannot select from frozen OrthoFinder inputs: {exc}", file=sys.stderr)
    raise SystemExit(3) from exc
print(path)
PY_FROZEN
}

dir_sp_cds="${gg_workspace_input_dir}/species_cds"
if [[ "${genome_evolution_mode}" != "orthogroup_selection" && -z "${representative_inputs}" && -d "${gg_workspace_output_dir}/species_cds_resolved" ]]; then
  dir_sp_cds=$(python "${gg_support_dir}/cds_resolution.py" \
    --source-dir "${dir_sp_cds}" \
    --output-dir "${gg_workspace_output_dir}/species_cds_resolved" \
    --view-dir "${gg_workspace_output_dir}/species_cds_resolved_views")
fi
dir_sp_protein_input="$(species_protein_input_dir_path)"
if [[ -n "${representative_inputs}" ]]; then
  representative_layout_field=layout
  [[ "${input_sequence_mode}" != cds ]] || representative_layout_field=coding_layout
  representative_layout=$(python "${gg_support_dir}/gene_model_refinement.py" verify-inputs --inputs "${representative_inputs}" --field "${representative_layout_field}") || exit $?
  IFS=$'\t' read -r dir_sp_cds dir_sp_protein_input representative_gff_dir representative_genome_dir representative_map representative_genetic_codes representative_codon_code <<< "${representative_layout}"
  [[ -z "${representative_codon_code}" ]] || genetic_code="${representative_codon_code}"
  representative_map_args=(--representative-map "${representative_map}")
fi

file_species_genetic_code="$(species_genetic_code_table_path)"
[[ -z "${representative_genetic_codes:-}" ]] || file_species_genetic_code="${representative_genetic_codes}"
if [[ "${genome_evolution_mode}" == "orthogroup_selection" ]]; then
  frozen_sequence_input=$(frozen_orthogroup_sequence_input_dir) || exit $?
  if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    dir_sp_protein_input="${frozen_sequence_input}"
  else
    dir_sp_cds="${frozen_sequence_input}"
  fi
fi
dir_og_rooted_tree="${gg_workspace_output_dir}/orthogroup/rooted_tree"
annotation_species_resolved=""
annotation_species_candidates=()
file_go_annotation=""
mapfile -t annotation_species_candidates < <(gg_species_names_from_annotation_dir "${gg_workspace_output_dir}/species_cds_annotation")
if [[ ${#annotation_species_candidates[@]} -eq 0 && "${input_sequence_mode}" == "protein" ]]; then
  mapfile -t annotation_species_candidates < <(gg_species_names_from_fasta_dir "${dir_sp_protein_input}")
fi
if [[ ${#annotation_species_candidates[@]} -eq 0 ]]; then
  mapfile -t annotation_species_candidates < <(gg_species_names_from_fasta_dir "${dir_sp_cds}")
fi
if annotation_species_resolved=$(gg_resolve_annotation_species "${annotation_species}" "${annotation_species_candidates[@]}"); then
  if [[ -n "${annotation_species_resolved}" ]]; then
    file_go_annotation="${gg_workspace_output_dir}/species_cds_annotation/${annotation_species_resolved}_annotation.tsv"
  fi
fi
if [[ -n "${go_annotation_file:-}" ]]; then
  if [[ "${go_annotation_file}" != /* ]]; then
    echo "go_annotation_file must be an absolute annotation-table path." >&2
    exit 1
  fi
  file_go_annotation="${go_annotation_file}"
fi

# Species tree
dir_species_tree="${gg_workspace_output_dir}/species_tree"
if [[ "${input_sequence_mode}" == "protein" ]]; then
  dir_species_busco_full="${gg_workspace_output_dir}/species_protein_busco_full"
  dir_species_busco_short="${gg_workspace_output_dir}/species_protein_busco_short"
else
  dir_species_busco_full="${gg_workspace_output_dir}/species_cds_busco_full"
  dir_species_busco_short="${gg_workspace_output_dir}/species_cds_busco_short"
fi
dir_single_copy_fasta="${dir_species_tree}/single_copy_cds_fasta"
dir_single_copy_mafft="${dir_species_tree}/single_copy_mafft"
dir_single_copy_trimal="${dir_species_tree}/single_copy_trimal"
dir_single_copy_iqtree_dna="${dir_species_tree}/single_copy_iqtree_dna"
dir_single_copy_iqtree_pep="${dir_species_tree}/single_copy_iqtree_pep"
dir_astral_dna="${dir_species_tree}/single_copy_astral_dna"
dir_astral_pep="${dir_species_tree}/single_copy_astral_pep"
dir_species_tree_summary="${dir_species_tree}/species_tree_summary"
dir_concat_fasta="${dir_species_tree}/concatenated_alignment"
dir_concat_iqtree_dna="${dir_species_tree}/concatenated_iqtree_dna"
dir_concat_iqtree_pep="${dir_species_tree}/concatenated_iqtree_pep"
dir_mcmctree2="${dir_species_tree}/mcmctree_main"
dir_tmp=$(gg_task_tmp_path "${dir_species_tree}/tmp") || exit 1
file_species_genetic_code_resolved="${dir_tmp}/species_genetic_code.resolved.tsv"
dir_nwkit_download_dir="${gg_workspace_downloads_dir}/nwkit_downloads"

species_tree_managed_directory_paths=(
  "${dir_single_copy_fasta}"
  "${dir_single_copy_mafft}"
  "${dir_single_copy_trimal}"
  "${dir_single_copy_iqtree_pep}"
  "${dir_single_copy_iqtree_dna}"
)

species_tree_archive_write_args=(
  --compression "${species_tree_zip_compression}"
  --compression-level "${species_tree_zip_compression_level}"
)

species_tree_materialize_directory() {
  local directory_path=$1
  local directory_name
  directory_name=$(basename "${directory_path}")
  python "${gg_support_dir}/species_tree_output_store.py" materialize \
    --root "${dir_species_tree}" \
    --directory "${directory_name}"
}

species_tree_materialize_managed_directories_for_files_mode() {
  if [[ "${species_tree_output_storage}" != "files" ]]; then
    return 0
  fi
  python "${gg_support_dir}/species_tree_output_store.py" materialize \
    --root "${dir_species_tree}"
}

species_tree_recover_mixed_managed_directories() {
  if [[ "${species_tree_output_storage}" != "zip" ]]; then
    return 0
  fi
  local directory_path
  for directory_path in "${species_tree_managed_directory_paths[@]}"; do
    if [[ -d "${directory_path}" && -f "${directory_path}.zip" ]]; then
      species_tree_archive_directory "${directory_path}"
    fi
  done
}

species_tree_clear_managed_directory() {
  local directory_path=$1
  local allowed_path=""
  local is_allowed=0
  for allowed_path in "${species_tree_managed_directory_paths[@]}"; do
    if [[ "${directory_path}" == "${allowed_path}" ]]; then
      is_allowed=1
      break
    fi
  done
  if [[ ${is_allowed} -ne 1 ]]; then
    echo "Refusing to clear unmanaged species-tree directory: ${directory_path}" >&2
    return 1
  fi
  rm -rf -- "${directory_path}" "${directory_path}.zip"
}

tree_attempt=""
species_tree_prepare_individual() {
  local kind=$1 model=$2 pattern=$3
  tree_cache="${dir_species_tree}/.gg-individual-${kind}-v1"
  (umask 077; mkdir -p -- "${tree_cache}") || return 1
  [[ ! -L "${tree_cache}" ]] || { echo "Symlinked checkpoint root: ${tree_cache}" >&2; exit 1; }
  # Keep the descriptor in the parent and in-flight workers across signals.
  exec {tree_lock_fd}<"${tree_cache}"
  flock -x "${tree_lock_fd}"
  tree_attempt=$(mktemp -d "${dir_tmp}/.individual-${kind}.XXXXXXXX")
  tree_checkpoint_args=(
    --kind "${kind}" --inputs "${dir_single_copy_trimal}" --pattern "${pattern}"
    --attempt "${tree_attempt}" --cache "${tree_cache}" --workers "${GG_GENOME_PARALLEL_JOBS}"
    --core "${gg_support_dir}/../core/gg_genome_evolution_core.sh"
  )
  if [[ "${artifact_stale_policy:-stop}" == rebuild || "${artifact_legacy_policy:-adopt}" == rebuild || ${gg_debug_mode:-0} == 1 ]]; then
    tree_checkpoint_args+=(--rebuild)
  fi
  tree_checkpoint_args+=(-- "${model}" "${input_sequence_mode}" "${genetic_code}" "${iqtree_parallel_mem_args[@]}")
  python "${gg_support_dir}/individual_tree_checkpoints.py" prepare "${tree_checkpoint_args[@]}"
}

species_tree_checkpoint_result() {
  local tree=$1 key=$2 checksum record
  [[ -s "${tree}" ]] || { echo "Missing individual tree: ${tree}" >&2; return 1; }
  checksum=$(sha256sum < "${tree}") || return 1
  record="${tree_cache}/records/${key:0:2}/${key}"
  # The record and its checksum travel together in one atomic rename.
  local temporary
  temporary=$(mktemp "${record}.tmp.XXXXXXXX") || return 1
  if ! { printf '%s %s\n' "${key}" "${checksum%% *}" && cat -- "${tree}"; } > "${temporary}" ||
     ! mv -fT -- "${temporary}" "${record}"; then
    rm -f -- "${temporary}"
    return 1
  fi
}

species_tree_publish_individual() {
  local directory=$1
  shift
  wait_for_background_jobs || return 1
  python "${gg_support_dir}/individual_tree_checkpoints.py" assemble "${tree_checkpoint_args[@]}" || return 1
  if [[ -e "${directory}.zip" ]]; then
    species_tree_materialize_directory "${directory}" || return 1
  fi
  mv_out_bundle "${tree_attempt}/trees" "${directory}" || return 1
  gg_artifact_record "$@" || return 1
  rm -rf -- "${tree_cache}/records" "${tree_attempt}"
  tree_attempt=""
  exec {tree_lock_fd}<&-
}

species_tree_check_directory() {
  # Keep this guard even for disabled stages and dangling symlinks. A cached
  # artifact digest cannot establish that the current directory is safe.
  gg_artifact_server_request "${gg_support_dir}/artifact_provenance.py" check-species-directory \
    --root "${dir_species_tree}" --directory "${1##*/}"
}

species_tree_archive_directory() {
  local directory_path=$1
  if [[ "${species_tree_output_storage}" != "zip" ]]; then
    return 0
  fi
  local directory_name
  directory_name=$(basename "${directory_path}")
  if [[ -d "${directory_path}" && -f "${directory_path}.zip" ]]; then
    echo "Recovering mixed raw/ZIP species-tree state before packing: ${directory_path}"
    species_tree_materialize_directory "${directory_path}"
  fi
  python "${gg_support_dir}/species_tree_output_store.py" pack \
    --root "${dir_species_tree}" \
    --directory "${directory_name}" \
    "${species_tree_archive_write_args[@]}"
}

species_tree_archive_managed_directories() {
  if [[ "${species_tree_output_storage}" != "zip" ]]; then
    return 0
  fi
  local directory_path
  for directory_path in "${species_tree_managed_directory_paths[@]}"; do
    if [[ -d "${directory_path}" && -f "${directory_path}.zip" ]]; then
      echo "Recovering mixed raw/ZIP species-tree state before packing: ${directory_path}"
      species_tree_materialize_directory "${directory_path}"
    fi
  done
  python "${gg_support_dir}/species_tree_output_store.py" pack \
    --root "${dir_species_tree}" \
    "${species_tree_archive_write_args[@]}"
}

# Orthogroup
dir_sp_protein=$(gg_task_tmp_path "${gg_workspace_downloads_dir}/tmp/species_protein") || exit 1
dir_orthofinder="${gg_workspace_output_dir}/orthofinder"
dir_orthofinder_og="${dir_orthofinder}/Orthogroups"
dir_orthofinder_filtered=$(gg_orthogroup_catalog_path) || exit $?
dir_orthofinder_hog2og="${dir_orthofinder}/hog2og"
dir_orthogroup_decay="${dir_orthofinder}/single_copy_ortholog_decay"

# Genome evolution
dir_genome_evolution="${gg_workspace_output_dir}/genome_evolution"
dir_self_fractionation_bias="${dir_genome_evolution}/self_fractionation_bias"
dir_self_fractionation_bias_summary="${dir_genome_evolution}/self_fractionation_bias_summary"
dir_species_omamer="${dir_genome_evolution}/omamer_search"
dir_species_omark="${dir_genome_evolution}/omark"
dir_busco_fasta="${dir_genome_evolution}/busco_cds_fasta"
dir_busco_mafft="${dir_genome_evolution}/busco_mafft"
dir_busco_trimal="${dir_genome_evolution}/busco_trimal"
dir_busco_iqtree_dna="${dir_genome_evolution}/busco_iqtree_dna"
dir_busco_iqtree_pep="${dir_genome_evolution}/busco_iqtree_pep"
dir_busco_reconciliation_dna="${dir_genome_evolution}/busco_reconciliation_dna"
dir_busco_reconciliation_pep="${dir_genome_evolution}/busco_reconciliation_pep"
dir_busco_rooted_txt_dna="${dir_genome_evolution}/busco_rooted_txt_dna"
dir_busco_rooted_txt_pep="${dir_genome_evolution}/busco_rooted_txt_pep"
dir_busco_rooted_nwk_dna="${dir_genome_evolution}/busco_rooted_nwk_dna"
dir_busco_rooted_nwk_pep="${dir_genome_evolution}/busco_rooted_nwk_pep"
dir_cafe="${dir_genome_evolution}/cafe"
dir_orthogroup_copy_number="${dir_genome_evolution}/orthogroup_copy_number"
dir_cafe_output="${dir_cafe}/cafe_output"
dir_orthogroup_copy_number_trait_pgls="${dir_orthogroup_copy_number}/trait_pgls"
if [[ "${file_trait}" == "auto" ]]; then
  file_trait="${gg_workspace_input_dir}/species_trait/species_trait.tsv"
fi

# Output files
# Species tree
file_species_busco_summary_table="${dir_species_tree}/busco_summary_table/busco_summary.tsv"
file_species_busco_copy_selection="${dir_species_tree}/busco_summary_table/busco_copy_selection.tsv.gz"
file_species_busco_representative_selection="${dir_species_tree}/busco_representative_selection.tsv.gz"
file_astral_tree_dna_q1="${dir_astral_dna}/single_copy.astral.dna.q1.nwk"     # Quartet supports for the main topology; The lengths of terminal branches are not computed.
file_astral_tree_dna="${dir_astral_dna}/single_copy.astral.dna.optimized.nwk" # ASTRAL topology with branch lengths optimized by IQ-TREE.
file_astral_log_dna="${dir_astral_dna}/single_copy.astral.dna.log"
file_astral_tree_pep_q1="${dir_astral_pep}/single_copy.astral.pep.q1.nwk"     # Quartet supports for the main topology; The lengths of terminal branches are not computed.
file_astral_tree_pep="${dir_astral_pep}/single_copy.astral.pep.optimized.nwk" # ASTRAL topology with branch lengths optimized by IQ-TREE.
file_astral_log_pep="${dir_astral_pep}/single_copy.astral.pep.log"
file_concat_cds="${dir_concat_fasta}/concat.cds.trimal.fa.gz"
file_concat_pep="${dir_concat_fasta}/concat.pep.trimal.fa.gz"
file_concat_iqtree_dna="${dir_concat_iqtree_dna}/concat.dna.iqtree.nwk"
file_concat_iqtree_pep="${dir_concat_iqtree_pep}/concat.pep.iqtree.nwk"
file_concat_iqtree_dna_root="${dir_concat_iqtree_dna}/concat.dna.rooted.nwk"
file_concat_iqtree_pep_root="${dir_concat_iqtree_pep}/concat.pep.rooted.nwk"
file_constrained_tree="${dir_species_tree}/constrained_tree/constrained.nwk"
file_plot_constrained_tree="${dir_species_tree}/constrained_tree/constrained_tree_constraints.pdf"
file_iq2mc_prefix="${dir_species_tree}/mcmctree_parameter_estimation/iq2mc"
file_iq2mc_ctl="${file_iq2mc_prefix}.mcmctree.ctl"
file_iq2mc_hessian="${file_iq2mc_prefix}.mcmctree.hessian"
file_iq2mc_rooted_tree="${file_iq2mc_prefix}.rooted.nwk"
file_iq2mc_dummy_phy="${file_iq2mc_prefix}.dummy.phy"
file_mcmctree_raw_output="${dir_mcmctree2}/iq2mc.mcmctree.out"
file_mcmctree_figtree_tre="${dir_mcmctree2}/FigTree.tre"
file_mcmctree_dated_nwk="${dir_mcmctree2}/dated_species_tree.nwk"
file_plot_species_trees="${dir_species_tree_summary}/species_trees.pdf"
file_species_tree_busco_cds_pdf="${dir_species_tree_summary}/busco_cds.pdf"
file_species_tree_busco_cds_svg="${dir_species_tree_summary}/busco_cds.svg"
file_species_tree_busco_summary="${dir_species_tree_summary}/annotation_summary.tsv"
file_plot_mcmctree_pdf="${file_mcmctree_dated_nwk%.*}.pdf"
file_dated_species_tree="${dir_species_tree_summary}/dated_species_tree.nwk"
file_dated_species_tree_pdf="${dir_species_tree_summary}/dated_species_tree.pdf"
file_undated_species_tree="${dir_species_tree_summary}/undated_species_tree.nwk"

# Orthogroup
file_orthofinder_done_marker="${dir_orthofinder_hog2og}/README.txt"
file_orthofinder_core_candidates="${dir_orthofinder}/orthofinder_core_species.candidates.tsv"
file_orthofinder_core_selected="${dir_orthofinder}/orthofinder_core_species.selected.tsv"
file_orthofinder_core_selected_list="${dir_orthofinder}/orthofinder_core_species.selected_files.txt"
file_orthofinder_core_species_tree="${dir_orthofinder}/species_tree_core.nwk"
file_orthogroup_selection="${dir_orthofinder_filtered}/Orthogroups.selected.tsv"
file_orthogroup_method_comparison="${dir_orthofinder}/orthogroup_method_comparison/orthogroup_method_comparison.pdf"
file_single_copy_ortholog_decay_plot="${dir_orthogroup_decay}/single_copy_ortholog_decay_plot.pdf"
file_single_copy_ortholog_decay_summary="${dir_orthogroup_decay}/single_copy_ortholog_decay_summary.tsv"

# Genome evolution
file_orthogroup_genecount_selected="${dir_orthofinder_filtered}/Orthogroups.GeneCount.selected.tsv"
file_genome_busco_summary_table="${dir_genome_evolution}/busco_summary_table/busco_summary.tsv"
file_self_fractionation_bias_summary="${dir_self_fractionation_bias_summary}/self_fractionation_bias_summary.tsv"
file_self_fractionation_bias_summary_pdf="${dir_self_fractionation_bias_summary}/self_fractionation_bias_summary.pdf"
file_self_fractionation_bias_summary_png="${dir_self_fractionation_bias_summary}/self_fractionation_bias_summary.png"
file_species_omark_summary_table="${dir_genome_evolution}/omark_summary_table/omark_summary.tsv"
file_busco_grampa_dna="${dir_genome_evolution}/grampa_busco_dna/grampa_summary.tsv"
file_busco_grampa_pep="${dir_genome_evolution}/grampa_busco_pep/grampa_summary.tsv"
file_orthogroup_grampa="${dir_genome_evolution}/grampa_orthogroup/grampa_summary.tsv"
file_gene_id="${dir_orthofinder_filtered}/Orthogroups.selected.tsv"
file_cafe_summary_all_pdf="${dir_cafe}/summary_plot/summary_all.pdf"
file_cafe_summary_significant_pdf="${dir_cafe}/summary_plot/summary_significant.pdf"
file_orthogroup_copy_number="${dir_orthogroup_copy_number}/orthogroup_copy_number.tsv"
file_orthogroup_copy_number_matrix="${dir_orthogroup_copy_number_trait_pgls}/orthogroup_copy_number_matrix.tsv"
file_orthogroup_copy_number_trait_pgls="${dir_orthogroup_copy_number_trait_pgls}/orthogroup_copy_number_trait_pgls.tsv"
file_orthogroup_copy_number_trait_pgls_significant="${dir_orthogroup_copy_number_trait_pgls}/orthogroup_copy_number_trait_pgls.significant.tsv"
file_orthogroup_copy_number_trait_pgls_summary_pdf="${dir_orthogroup_copy_number_trait_pgls}/orthogroup_copy_number_trait_pgls.summary.pdf"
dir_go_enrichment="${dir_cafe}/go_enrichment"
if [[ "${go_enrichment_method}" != event ]]; then
  dir_go_enrichment="${dir_go_enrichment}/${go_enrichment_method}"
fi
file_go_enrichment_significant="${dir_go_enrichment}/enrichment_significant_${change_direction_go}_${target_branch_go}_significant_go.tsv"
genome_evolution_provenance_dir="${gg_workspace_output_dir}/artifact_provenance/genome_evolution"
# Moving dependency revisions are part of the artifact contract, never defaults.
genome_nwkit_identity=$(python "${gg_support_dir}/python_source_identity.py" nwkit /opt/pg/logs/source_revisions.tsv) || exit $?



# Runtime helpers
shared_species_busco_stage_done=0
shared_busco_summary_stage_done=0
shared_species_omark_stage_done=0
shared_omark_summary_stage_done=0

orthofinder_storage_lock_acquire() {
  orthofinder_storage_lock_file="${gg_workspace_output_dir}/.gg_orthofinder_storage.lock"
  orthofinder_storage_lock_token=$(python "${gg_support_dir}/shared_namespace_lock.py" acquire-exclusive \
    "${orthofinder_storage_lock_file}" --owner-pid "$$") || return $?
}

orthofinder_storage_lock_release() {
  if [[ -n "${orthofinder_storage_lock_token:-}" ]]; then
    python "${gg_support_dir}/shared_namespace_lock.py" release-exclusive \
      "${orthofinder_storage_lock_file}" --token "${orthofinder_storage_lock_token}" || return $?
    orthofinder_storage_lock_token=""
  fi
}

# Keep the native BUSCO consumers on their historical paths while this workflow owns them.
genome_evolution_storage_lock_token=""
genome_evolution_storage_mode="${GG_COMMON_GENOME_EVOLUTION_OUTPUT_STORAGE:-zip}"
case "${genome_evolution_storage_mode}" in
  zip|files|raw) ;;
  *) echo "Invalid GG_COMMON_GENOME_EVOLUTION_OUTPUT_STORAGE=${genome_evolution_storage_mode}" >&2; exit 2 ;;
esac

genome_evolution_storage_require_native_paths() {
  [[ "${genome_evolution_storage_materialized:-0}" == 0 ]] || return 0
  python "${gg_support_dir}/directory_output_store.py" materialize --kind genome_evolution \
    --root "${dir_genome_evolution}" --producer-lock-token "${genome_evolution_storage_lock_token}" || return $?
  genome_evolution_storage_materialized=1
}

genome_evolution_storage_prepare() {
  genome_evolution_storage_lock_file="${gg_workspace_output_dir}/.gg_genome_evolution_directory_storage.lock"
  genome_evolution_storage_lock_token=$(python "${gg_support_dir}/shared_namespace_lock.py" acquire-exclusive \
    "${genome_evolution_storage_lock_file}" --owner-pid "$$") || return $?
  genome_evolution_storage_materialized=0
  local stage=""
  local needs_native_paths=0
  if [[ "${genome_evolution_storage_mode}" != zip ]]; then
    needs_native_paths=1
  else
    while IFS= read -r stage; do
      if [[ "${!stage:-0}" == 1 ]]; then
        needs_native_paths=1
        break
      fi
    done < <(compgen -A variable run_busco_dupaware_)
  fi
  # Disabled BUSCO stages can audit their declared logical ZIP directories.
  # Keep completed archives intact when no native consumer needs real paths.
  if [[ ${needs_native_paths} -eq 1 ]]; then
    genome_evolution_storage_require_native_paths
  fi
}

genome_evolution_storage_finish() {
  local archive_status=0
  [[ -n "${genome_evolution_storage_lock_token:-}" ]] || return 0
  if [[ "${genome_evolution_storage_mode}" == zip && -z "$(jobs -pr)" ]]; then
    python "${gg_support_dir}/directory_output_store.py" pack --kind genome_evolution \
      --root "${dir_genome_evolution}" --producer-lock-token "${genome_evolution_storage_lock_token}" || archive_status=$?
  fi
  python "${gg_support_dir}/shared_namespace_lock.py" release-exclusive \
    "${genome_evolution_storage_lock_file}" --token "${genome_evolution_storage_lock_token}" || return $?
  genome_evolution_storage_lock_token=""
  return "${archive_status}"
}

cleanup_genome_evolution_on_exit() {
  local exit_status=$?
  local cleanup_status=0
  local archive_status=0
  local orthofinder_lock_status=0
  local grampa_cleanup_status=0
  local active_background_jobs=""
  trap - EXIT
  set +e
  if declare -F cleanup_orthogroup_grampa_tmp >/dev/null; then
    cleanup_orthogroup_grampa_tmp
    grampa_cleanup_status=$?
  fi
  orthofinder_storage_lock_release
  orthofinder_lock_status=$?
  cleanup_species_protein_tmp
  cleanup_status=$(($? + grampa_cleanup_status))
  active_background_jobs=$(jobs -pr)
  if [[ -n "${active_background_jobs}" ]]; then
    echo "Warning: Background jobs are still active; leaving managed species-tree directories raw to avoid archiving files that may still be changing." >&2
  else
    if [[ -n "${tree_attempt}" ]]; then
      rm -rf -- "${tree_attempt}" || cleanup_status=1
    fi
    species_tree_archive_managed_directories
    archive_status=$?
  fi
  genome_evolution_storage_finish
  cleanup_status=$((cleanup_status + $?))
  if [[ ${exit_status} -eq 0 ]]; then
    if [[ ${cleanup_status} -ne 0 ]]; then
      exit_status=${cleanup_status}
    elif [[ ${orthofinder_lock_status} -ne 0 ]]; then
      exit_status=${orthofinder_lock_status}
    elif [[ ${archive_status} -ne 0 ]]; then
      exit_status=${archive_status}
    fi
  fi
  exit "${exit_status}"
}



















run_species_tree_plots() {
  task="Species tree plotting"
  run_species_tree_comparison_plot=${run_plot_species_trees}
  if [[ ${run_species_tree_comparison_plot} -eq 1 ]]; then
    if [[ "${input_sequence_mode}" == "protein" ]]; then
      disable_if_no_nonempty_input_file "run_species_tree_comparison_plot" "${file_concat_iqtree_pep_root}" "${file_astral_tree_pep}"
    else
      disable_if_no_nonempty_input_file "run_species_tree_comparison_plot" "${file_concat_iqtree_dna_root}" "${file_concat_iqtree_pep_root}" "${file_astral_tree_dna}" "${file_astral_tree_pep}"
    fi
  fi
  species_tree_plot_needs_update=0
  gg_artifact_contract_init species_tree_plot_provenance_args "species_tree_comparison_plot" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.comparison_plot.json"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "iqtree_dna" "${file_concat_iqtree_dna_root}"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "iqtree_pep" "${file_concat_iqtree_pep_root}"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "iqtree_dna_log" "${dir_concat_iqtree_dna}/tmp.concat.cds.input.fasta.log"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "iqtree_pep_log" "${dir_concat_iqtree_pep}/tmp.concat.pep.input.fasta.log"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "astral_dna" "${file_astral_tree_dna}"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "astral_pep" "${file_astral_tree_pep}"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "astral_dna_log" "${file_astral_log_dna}"
  gg_artifact_add_input_if_present species_tree_plot_provenance_args "astral_pep_log" "${file_astral_log_pep}"
  species_tree_plot_provenance_args+=(--output "plot=${file_plot_species_trees}")
  gg_artifact_prepare_stage species_tree_plot_needs_update run_species_tree_comparison_plot "${species_tree_plot_provenance_args[@]}" || exit $?
  if [[ ${species_tree_plot_needs_update} -eq 1 && ${run_species_tree_comparison_plot} -eq 1 ]]; then
    gg_step_start "${task}"

    Rscript "${gg_support_dir}/plot_species_trees.r" \
      --iqtree_dna_nwk="${file_concat_iqtree_dna_root}" \
      --iqtree_pep_nwk="${file_concat_iqtree_pep_root}" \
      --iqtree_dna_log="${dir_concat_iqtree_dna}/tmp.concat.cds.input.fasta.log" \
      --iqtree_pep_log="${dir_concat_iqtree_pep}/tmp.concat.pep.input.fasta.log" \
      --astral_dna_nwk="${file_astral_tree_dna}" \
      --astral_pep_nwk="${file_astral_tree_pep}" \
      --astral_dna_log="${file_astral_log_dna}" \
      --astral_pep_log="${file_astral_log_pep}"

    if [[ -s "species_trees.pdf" ]]; then
      echo "Output file found for the task: ${task}"
      mv_out "species_trees.pdf" "${file_plot_species_trees}"
    fi
    gg_artifact_record "${species_tree_plot_provenance_args[@]}"
  else
    gg_step_skip "${task}"
  fi

  task="BUSCO stacked bar species tree plotting"
  run_species_tree_busco_plot=${run_plot_species_trees}
  disable_if_no_input_file "run_species_tree_busco_plot" "${file_undated_species_tree}"
  disable_if_no_matching_input_file "run_species_tree_busco_plot" "${dir_species_busco_full}" "*busco.full.tsv"
  species_tree_busco_plot_needs_update=0
  gg_artifact_contract_init species_tree_busco_plot_provenance_args "species_tree_busco_plot" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.busco_plot.json"
  species_tree_busco_plot_provenance_args+=(
    --input "undated_tree=${file_undated_species_tree}"
    --input "busco_directory=${dir_species_busco_full}"
    --input "adapter=${gg_support_dir}/annotation_summary.r"
    --input "busco_plot_metadata=${gg_support_dir}/busco_plot_metadata.r"
    --output "pdf=${file_species_tree_busco_cds_pdf}"
    --output "svg=${file_species_tree_busco_cds_svg}"
    --output "summary=${file_species_tree_busco_summary}"
    --parameter "min_og_species=auto"
  )
  gg_artifact_prepare_stage species_tree_busco_plot_needs_update run_species_tree_busco_plot "${species_tree_busco_plot_provenance_args[@]}" "${frozen_species_tree_plot_args[@]}" || exit $?
  if [[ ${species_tree_busco_plot_needs_update} -eq 1 && ${run_species_tree_busco_plot} -eq 1 ]]; then
    gg_step_start "${task}"
    ensure_dir "${dir_species_tree_summary}"
    cd "${dir_species_tree_summary}" || exit 1

    Rscript "${gg_support_dir}/annotation_summary.r" \
      --dir_species_tree="${dir_species_tree}" \
      --dir_species_cds_busco="${dir_species_busco_full}" \
      --dir_species_genome_busco="" \
      --dir_species_annotation="" \
      --dir_species_cds_fx2tab="" \
      --dir_species_genome_fx2tab="" \
      --file_species_trait="" \
      --file_orthogroup_gene_count="" \
      --min_og_species='auto'

    if [[ -e "Rplots.pdf" ]]; then
      rm -f -- "Rplots.pdf"
    fi
    cd "${dir_tmp}" || exit 1

    if [[ -s "${file_species_tree_busco_cds_pdf}" && -s "${file_species_tree_busco_cds_svg}" ]]; then
      echo "Output file found for the task: ${task}"
    fi
    gg_artifact_record "${species_tree_busco_plot_provenance_args[@]}"
  else
    gg_step_skip "${task}"
  fi
}

verify_species_tree_plot_inputs() {
  python - "${gg_support_dir}" "${gg_workspace_dir}" "${input_sequence_mode}" <<'PY_PLOT'
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
from artifact_provenance import ProvenanceError, SCHEMA_VERSION, load_manifest, sha256_path

workspace = Path(sys.argv[2])
provenance = workspace / "output/artifact_provenance/genome_evolution"
tree = Path("output/species_tree")
candidates = {
    "concat_iqtree_pep_root": ("species_tree_root_concat_iqtree_pep", tree / "concatenated_iqtree_pep/concat.pep.rooted.nwk"),
    "astral_pep": ("species_tree_astral_pep", tree / "single_copy_astral_pep/single_copy.astral.pep.optimized.nwk"),
}
if sys.argv[3] != "protein":
    candidates.update({
        "concat_iqtree_dna_root": ("species_tree_root_concat_iqtree_dna", tree / "concatenated_iqtree_dna/concat.dna.rooted.nwk"),
        "astral_dna": ("species_tree_astral_dna", tree / "single_copy_astral_dna/single_copy.astral.dna.optimized.nwk"),
    })
try:
    candidates = {k: v for k, v in candidates.items() if (workspace / v[1]).is_file()
                  and (workspace / v[1]).stat().st_size > 0}
    if not candidates:
        raise ValueError("no candidate species trees to plot")
    candidates["undated_summary"] = ("species_tree_select_undated_summary", tree / "species_tree_summary/undated_species_tree.nwk")
    for name, (step, relative) in candidates.items():
        manifest = load_manifest(provenance / ("species_tree." + name + ".json"))
        if (manifest.get("schema_version"), manifest.get("step"), manifest.get("family_id")) != (
                SCHEMA_VERSION, step, "all_buscos"):
            raise ValueError(f"unexpected producer identity: {name}")
        entries = [entry for entry in manifest["outputs"] + manifest.get("optional_outputs", [])
                   if entry.get("scope") == "workspace" and entry.get("path") == relative.as_posix()]
        if len(entries) != 1:
            raise ValueError(f"expected one recorded output for {relative}")
        entry = entries[0]
        digest, size, kind = sha256_path(workspace / relative)
        if kind != "file" or size <= 0 or (kind, size, digest) != (
                entry.get("artifact_type"), entry.get("size_bytes"), entry.get("sha256")):
            raise ValueError(f"recorded tree changed: {relative}")
except (OSError, ValueError, KeyError, TypeError, ProvenanceError) as exc:
    print(f"Cannot plot from existing species trees: {exc}", file=sys.stderr)
    raise SystemExit(3) from exc
print(f"Verified {len(candidates)} stored species-tree artifacts for plotting.")
PY_PLOT
}

case "${species_tree_plot_only:-0}" in
  0) ;;
  1)
    if [[ "${genome_evolution_mode}" != species_tree || ${run_plot_species_trees} -ne 1 ]]; then
      echo "species_tree_plot_only requires genome_evolution_mode=species_tree and run_plot_species_trees=1." >&2
      exit 2
    fi
    verify_species_tree_plot_inputs || exit $?
    ensure_dir "${dir_species_tree_summary}"
    ensure_dir "${dir_tmp}"
    cd "${dir_tmp}" || exit 1
    run_species_tree_plots
    echo "$(date): end"
    exit 0
    ;;
  *) echo "species_tree_plot_only must be 0 or 1." >&2; exit 2 ;;
esac

trap cleanup_genome_evolution_on_exit EXIT

# Runtime setup
copy_number_selection_only=0
if [[ ${run_orthogroup_copy_number_trait_selection} -eq 1 ]]; then
  copy_number_selection_only=1
  while IFS= read -r config_name; do
    if [[ "${config_name}" == run_* && "${config_name}" != run_orthogroup_copy_number_trait_selection && "${!config_name:-0}" != 0 ]]; then
      copy_number_selection_only=0
      break
    fi
  done < <(gg_print_entrypoint_config_vars gg_genome_evolution_entrypoint.sh)
fi
if [[ ${copy_number_selection_only} -eq 1 ]]; then
  echo "Copy-number selection only: using existing tree, copy-number and trait inputs."
elif [[ "${input_sequence_mode}" == "protein" ]]; then
  if ! species_protein_input_has_files && ! species_cds_input_has_files; then
    echo "protein mode requires either species_protein inputs or species_cds inputs."
    echo "Checked: ${dir_sp_protein_input} and ${dir_sp_cds}"
    exit 1
  fi
  if [[ "${undated_species_tree}" == "iqtree_dna" || "${undated_species_tree}" == "astral_dna" ]]; then
    echo "protein mode does not support undated_species_tree=${undated_species_tree}."
    echo 'Use iqtree_pep or astral_pep instead.'
    exit 1
  fi
  if [[ ${run_concat_iqtree_dna} -eq 1 || ${run_individual_iqtree_dna} -eq 1 || ${run_astral_dna} -eq 1 ]]; then
    echo "Disabling DNA-only species-tree steps in protein mode: run_concat_iqtree_dna, run_individual_iqtree_dna, run_astral_dna"
    run_concat_iqtree_dna=0
    run_individual_iqtree_dna=0
    run_astral_dna=0
  fi
  if [[ ${run_constrained_tree} -eq 1 || ${run_plot_constrained_tree} -eq 1 || ${run_mcmctree1} -eq 1 || ${run_mcmctree2} -eq 1 || ${run_convert_tree_format} -eq 1 || ${run_plot_mcmctreer} -eq 1 ]]; then
    echo "Disabling CDS-only dating steps in protein mode: run_constrained_tree, run_plot_constrained_tree, run_mcmctree1, run_mcmctree2, run_convert_tree_format, run_plot_mcmctreer"
    run_constrained_tree=0
    run_plot_constrained_tree=0
    run_mcmctree1=0
    run_mcmctree2=0
    run_convert_tree_format=0
    run_plot_mcmctreer=0
  fi
  if [[ ${run_busco_dupaware_iqtree_dna} -eq 1 || ${run_busco_dupaware_reconciliation_root_dna} -eq 1 || ${run_busco_dupaware_root_dna} -eq 1 || ${run_busco_dupaware_grampa_dna} -eq 1 ]]; then
    echo "Disabling DNA-only duplicate-aware BUSCO genome-evolution steps in protein mode: run_busco_dupaware_iqtree_dna, run_busco_dupaware_reconciliation_root_dna, run_busco_dupaware_root_dna, run_busco_dupaware_grampa_dna"
    run_busco_dupaware_iqtree_dna=0
    run_busco_dupaware_reconciliation_root_dna=0
    run_busco_dupaware_root_dna=0
    run_busco_dupaware_grampa_dna=0
  fi
else
  check_species_cds_dir "${dir_sp_cds}"
  check_if_species_files_unique "${dir_sp_cds}" fasta
fi
if [[ -n "${species_tree_topology_constraint}" || -n "${species_tree_iqtree_taxa}" ]]; then
  if [[ ${run_astral_pep} -eq 1 || ${run_astral_dna} -eq 1 || "${undated_species_tree}" == astral_* ]]; then
    echo "Species-tree topology constraints/taxon selection apply to concatenated IQ-TREE only. Disable ASTRAL and select iqtree_pep or iqtree_dna." >&2
    exit 2
  fi
fi
# Imported analysis inputs in selection-only runs are validated and hashed by
# the copy-number stages below; disabled sequence/tree producers do not own them.
if [[ ${copy_number_selection_only} -ne 1 ]]; then
if [[ "${genome_evolution_mode}" == all ]]; then
  genome_evolution_storage_prepare || exit $?
fi
shared_protein_input_signature=$(compute_shared_protein_input_signature)
species_tree_requested_for_orthofinder=0
if species_tree_summary_generation_requested; then
  species_tree_requested_for_orthofinder=1
fi
species_tree_recover_mixed_managed_directories
refresh_species_tree_for_shared_protein_input_signature "${shared_protein_input_signature}" || exit $?
if [[ ( "${genome_evolution_mode}" == "orthogroups" || "${genome_evolution_mode}" == "orthogroup_selection" ) && ! -s "${file_undated_species_tree}" ]]; then
  echo "orthogroups mode requires an existing audited undated species tree; run species_tree first." >&2
  exit 3
fi
species_tree_materialize_managed_directories_for_files_mode
if [[ "${species_tree_output_storage}" == "zip" ]]; then
  species_tree_archive_managed_directories
fi
if [[ "${genome_evolution_mode}" == "all" ]]; then
  orthofinder_storage_lock_acquire || exit $?
  refresh_dir_for_shared_protein_input_signature "${dir_orthofinder}" "orthofinder" "${shared_protein_input_signature}" || exit $?
  orthofinder_storage_lock_release || exit $?
  refresh_dir_for_shared_protein_input_signature "${dir_genome_evolution}" "genome_evolution" "${shared_protein_input_signature}" || exit $?
fi
GG_GENOME_PARALLEL_JOBS=${GG_TASK_CPUS}
if [[ "${genome_parallel_jobs}" != "auto" ]]; then
  if [[ ! "${genome_parallel_jobs}" =~ ^[0-9]+$ || ${genome_parallel_jobs} -lt 1 ]]; then
    echo "genome_parallel_jobs must be auto or a positive integer." >&2
    exit 2
  fi
  [[ ${genome_parallel_jobs} -lt ${GG_GENOME_PARALLEL_JOBS} ]] && GG_GENOME_PARALLEL_JOBS=${genome_parallel_jobs}
fi
genome_parallel_memory_cap=$(gg_memory_parallel_job_cap "${GG_MEM_TOOL_GB}" "${genome_parallel_memory_gb_per_job}") || exit 2
[[ ${genome_parallel_memory_cap} -lt ${GG_GENOME_PARALLEL_JOBS} ]] && GG_GENOME_PARALLEL_JOBS=${genome_parallel_memory_cap}
echo "Genome per-gene parallelism: jobs=${GG_GENOME_PARALLEL_JOBS}, tool_memory=${GG_MEM_TOOL_GB}G"
memory_iqtree_parallel=$(gg_memory_fraction_gb "${GG_MEM_TOOL_GB}" 1 "${GG_GENOME_PARALLEL_JOBS}")
iqtree_full_mem_args=(-mem "${GG_MEM_TOOL_GB}G")
iqtree_parallel_mem_args=(-mem "${memory_iqtree_parallel}G")

ensure_dir "${dir_species_tree_summary}"
ensure_dir "${dir_tmp}"
cd "${dir_tmp}"

enable_all_run_flags_for_debug_mode
if [[ "${genome_evolution_mode}" == "orthogroup_selection" ]]; then
  while IFS= read -r config_name; do
    if [[ "${config_name}" == run_* && "${config_name}" != run_og_selection && "${config_name}" != run_cds_translation ]]; then
      printf -v "${config_name}" '%s' 0
    fi
  done < <(gg_print_entrypoint_config_vars gg_genome_evolution_entrypoint.sh)
fi
remove_unannotated_orthogroups="${remove_unannotated_orthogroups:-yes}"
case "${remove_unannotated_orthogroups}" in
  yes|no) ;;
  *) echo "remove_unannotated_orthogroups must be yes or no" >&2; exit 2 ;;
esac
orthogroup_annotation_method=$(echo "${orthogroup_annotation_method:-mmseqs2}" | tr '[:upper:]' '[:lower:]')
if [[ "${orthogroup_annotation_method}" != "blastp" && "${orthogroup_annotation_method}" != "mmseqs2" ]]; then
  echo "Invalid orthogroup_annotation_method: ${orthogroup_annotation_method}"
  echo 'orthogroup_annotation_method must be either "blastp" or "mmseqs2". Exiting.'
  exit 1
fi

if ! parse_species_tree_rooting "${species_tree_rooting}" species_tree_rooting_method species_tree_rooting_value; then
  exit 1
fi
echo "Resolved species_tree_rooting method: ${species_tree_rooting_method}"
if [[ -n "${species_tree_rooting_value}" ]]; then
  echo "Resolved species_tree_rooting value: ${species_tree_rooting_value}"
fi
print_effective_genome_evolution_config_summary







mcmctree_time_scale_factor_cache=""












iq2mc_binary=""
if [[ ${run_mcmctree1} -eq 1 || ${run_mcmctree2} -eq 1 ]]; then
  echo "IQ2MC dating will run. Checking tools and calibration species."
  if ! iq2mc_binary=$(resolve_iq2mc_binary); then
    echo "Error: IQ2MC-capable IQ-TREE was not found."
    echo "Please install an IQ-TREE build that supports --dating mcmctree (and --mcmc-bds)."
    exit 1
  fi
  if ! iq2mc_option_supported "${iq2mc_binary}"; then
    echo "Warning: Could not verify --mcmc-bds support in ${iq2mc_binary} by help/strings checks."
    echo "Warning: Proceeding with ${iq2mc_binary}; IQ2MC step 2 will fail if this binary is incompatible."
  fi
  if ! command -v mcmctree > /dev/null 2>&1; then
    echo "Error: mcmctree command was not found."
    echo "Please install upstream PAML's mcmctree binary."
    exit 1
  fi
  echo "Using IQ2MC binary: ${iq2mc_binary}"
  outgroup_label_list=()
  if [[ "${species_tree_rooting_method}" == "outgroup" ]]; then
    mapfile -t outgroup_label_list < <(printf '%s' "${species_tree_rooting_value}" | tr ',' '\n' | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//' -e '/^$/d')
    for outgroup_label in "${outgroup_label_list[@]}"; do
      stop_if_species_not_found_in "${dir_sp_cds}" "${outgroup_label}"
    done
  fi
  if [[ ${timetree_constraint} -eq 0 ]]; then
    if [[ ${#mcmctree_divergence_time_constraints[@]} -eq 0 ]]; then
      echo "timetree_constraint=0 requires mcmctree_divergence_time_constraints_str with one or more records."
      echo "Example: Arabidopsis_thaliana,Oryza_sativa,130,-|Arabidopsis_thaliana,Amborella_trichopoda,150,200"
      exit 1
    fi
    mcmctree_params=()
    if ! parse_mcmctree_constraint_record "${mcmctree_divergence_time_constraints[0]}" mcmctree_params; then
      exit 1
    fi
    stop_if_species_not_found_in "${dir_sp_cds}" "${mcmctree_params[0]}"
    stop_if_species_not_found_in "${dir_sp_cds}" "${mcmctree_params[1]}"
  fi
  echo ""
fi


# shellcheck shell=bash
# Sourced by gg_genome_evolution_core.sh.

if [[ "${genome_evolution_mode}" == "all" && ${run_pairwise_synteny} -eq 1 ]]; then run_pairwise_synteny_stage; fi

task="BUSCO analysis of species-wise input files"
run_shared_species_busco_stage

task="Collecting IDs of common BUSCO genes"
run_shared_busco_summary_stage

task="Generating FASTA files for species-tree BUSCO genes"
species_tree_check_directory "${dir_single_copy_fasta}" || exit $?
extract_species_tree_fasta_needs_update=0
gg_artifact_contract_init extract_species_tree_fasta_provenance_args "species_tree_extract_fasta" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.extract_fasta.json"
extract_species_tree_fasta_provenance_args+=(
  --input "busco_summary=${file_species_busco_summary_table}"
  --output-logical-directory "fasta_directory=${dir_single_copy_fasta}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "strictly_single_copy_only=${strictly_single_copy_only}"
  --parameter "copy_policy=${species_tree_busco_copy_policy}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "sequence_label=${species_tree_sequence_label}"
)
busco_selection_output_label=""
busco_selection_output_path=""
if [[ "${species_tree_busco_duplicate_policy}" == "best_score" ]]; then
  busco_selection_output_label="copy_selection"
  busco_selection_output_path="${file_species_busco_copy_selection}"
  extract_species_tree_fasta_provenance_args+=(
    --parameter "duplicate_policy=${species_tree_busco_duplicate_policy}"
    --input "busco_full_directory=${dir_species_busco_full}"
    --input "species_sequences=$(effective_species_input_source_dir_path)"
    --parameter "copy_selection_rule=prefer_no_internal_stop;score_desc;ambiguous_fraction_asc;gene_id_asc"
    --parameter "sequence_header_policy=explicit_source_species"
  )
  if [[ "${input_sequence_mode}" == "cds" ]] || ! species_protein_input_has_files; then
    gg_artifact_add_input_if_present extract_species_tree_fasta_provenance_args "species_genetic_codes" "${file_species_genetic_code}"
  fi
elif [[ "${species_tree_busco_copy_policy}" == "best-score" ]]; then
  busco_selection_output_label="representative_selection"
  busco_selection_output_path="${file_species_busco_representative_selection}"
  extract_species_tree_fasta_provenance_args+=(--input "busco_full_tables=${dir_species_busco_full}")
fi
extract_species_tree_fasta_check_args=("${extract_species_tree_fasta_provenance_args[@]}")
if [[ -n "${busco_selection_output_path}" ]]; then
  busco_selection_check_path="${busco_selection_output_path}"
  if [[ ! -e "${busco_selection_check_path}" && -f "${busco_selection_check_path%.gz}" ]]; then
    busco_selection_check_path="${busco_selection_check_path%.gz}"
  fi
  extract_species_tree_fasta_check_args+=(--output "${busco_selection_output_label}=${busco_selection_check_path}")
  extract_species_tree_fasta_provenance_args+=(--output "${busco_selection_output_label}=${busco_selection_output_path}")
fi
gg_artifact_prepare_stage extract_species_tree_fasta_needs_update run_extract_species_tree_fasta "${extract_species_tree_fasta_check_args[@]}" || exit $?
if [[ ${extract_species_tree_fasta_needs_update} -eq 1 && ${run_extract_species_tree_fasta} -eq 1 ]]; then
  prepare_species_tree_input_dir
  gg_step_start "${task}"

  gg_find_fasta_files "${species_tree_input_dir}" 1 > species_tree_input_fasta_list.txt
  busco_batch_raw_dir="${dir_tmp}/species_tree_busco_batch_raw"
  busco_copy_selection_report="${dir_tmp}/species_tree_busco_copy_selection.tsv.gz"
  busco_batch_final_dir="${dir_tmp}/species_tree_busco_batch_final"
  rm -rf -- "${busco_batch_raw_dir}"
  ensure_dir "${busco_batch_raw_dir}"
  rm -rf -- "${busco_batch_final_dir}"
  ensure_dir "${busco_batch_final_dir}"
  busco_batch_args=(
    --summary "${file_species_busco_summary_table}"
    --fasta-list "species_tree_input_fasta_list.txt"
    --output-dir "${busco_batch_raw_dir}"
    --suffix ".raw.fa"
    --mode single-copy
    --duplicate-policy "${species_tree_busco_duplicate_policy}"
  )
  if [[ -n "${busco_selection_output_path}" ]]; then
    busco_batch_args+=(--selection-report "${busco_copy_selection_report}")
  fi
  if [[ "${species_tree_busco_duplicate_policy}" == "best_score" ]]; then
    busco_fasta_species_map="${dir_tmp}/species_tree_busco_fasta_species.tsv"
    printf 'species\tfasta\n' > "${busco_fasta_species_map}"
    while IFS= read -r busco_input_fasta; do
      printf '%s\t%s\n' "$(gg_species_name_from_path "$(basename "${busco_input_fasta}")")" "${busco_input_fasta}" >> "${busco_fasta_species_map}"
    done < species_tree_input_fasta_list.txt
    busco_batch_args+=(
      --busco-full-dir "${dir_species_busco_full}"
      --species-fasta-map "${busco_fasta_species_map}"
      --sequence-mode "${input_sequence_mode}"
      --genetic-code "${genetic_code}"
      --species-headers
      --require-complete
    )
    if [[ "${input_sequence_mode}" == "cds" && -s "${file_species_genetic_code}" ]]; then
      busco_batch_args+=(--species-genetic-codes "${file_species_genetic_code}")
    fi
  elif [[ "${species_tree_busco_copy_policy}" == "best-score" ]]; then
    busco_batch_args+=(--copy-policy best-score --busco-full-dir "${dir_species_busco_full}"
      --require-complete)
  fi
  if [[ ${strictly_single_copy_only} -eq 1 ]]; then
    busco_batch_args+=(--strict --require-complete)
  fi
  python "${gg_support_dir}/batch_extract_busco_fasta.py" "${busco_batch_args[@]}"

  finalize_species_tree_busco_fasta() {
    local raw_fasta=$1
    local busco_id
    local outfile1
    busco_id=$(basename "${raw_fasta}" .raw.fa)
    local -a header_command=(gg_fasta_relabel_headers_to_species)
    if [[ "${species_tree_busco_duplicate_policy}" == "best_score" ]]; then header_command=(cat); fi
    outfile1="${busco_batch_final_dir}/${busco_id}${single_copy_fasta_suffix}"
    if [[ "${input_sequence_mode}" == "protein" ]]; then
      seqkit replace --pattern " .*" --replacement "" --ignore-case --threads 1 "${raw_fasta}" |
        "${header_command[@]}" |
        seqkit seq --threads 1 --out-file "${outfile1}"
    else
      seqkit replace --pattern X --replacement N --by-seq --ignore-case --threads 1 "${raw_fasta}" |
        seqkit replace --pattern " .*" --replacement "" --ignore-case --threads 1 |
        cdskit pad |
        "${header_command[@]}" |
        seqkit seq --threads 1 --out-file "${outfile1}"
    fi
  }
  mapfile -t busco_batch_raw_files < <(find "${busco_batch_raw_dir}" -maxdepth 1 -type f -name '*.raw.fa' | sort)
  for busco_batch_raw_file in "${busco_batch_raw_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    finalize_species_tree_busco_fasta "${busco_batch_raw_file}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  species_tree_clear_managed_directory "${dir_single_copy_fasta}"
  ensure_dir "${dir_single_copy_fasta}"
  for busco_batch_raw_file in "${busco_batch_raw_files[@]}"; do
    busco_id=$(basename "${busco_batch_raw_file}" .raw.fa)
    mv_out "${busco_batch_final_dir}/${busco_id}${single_copy_fasta_suffix}" "${dir_single_copy_fasta}/${busco_id}${single_copy_fasta_suffix}"
  done
  if [[ -n "${busco_selection_output_path}" ]]; then
    mv_out "${busco_copy_selection_report}" "${busco_selection_output_path}"
  fi
  for previous_busco_selection in "${file_species_busco_copy_selection}" "${file_species_busco_representative_selection}"; do
    if [[ "${previous_busco_selection}" != "${busco_selection_output_path}" ]]; then
      rm -f -- "${previous_busco_selection}"
    fi
  done
  rm -rf -- "${busco_batch_raw_dir}"
  rm -rf -- "${busco_batch_final_dir}"
  rm -f -- species_tree_input_fasta_list.txt
  gg_artifact_record "${extract_species_tree_fasta_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="MAFFT alignment"
species_tree_check_directory "${dir_single_copy_mafft}" || exit $?
individual_mafft_needs_update=0
gg_artifact_contract_init individual_mafft_provenance_args "species_tree_mafft" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.mafft.json"
individual_mafft_provenance_args+=(
  --input-logical-directory "fasta_directory=${dir_single_copy_fasta}"
  --output-logical-directory "alignment_directory=${dir_single_copy_mafft}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "mafft_mode=auto"
  --parameter "cds_mask=cdskit_mask"
)
gg_artifact_prepare_stage individual_mafft_needs_update run_individual_mafft "${individual_mafft_provenance_args[@]}" || exit $?
if [[ ${individual_mafft_needs_update} -eq 1 && ${run_individual_mafft} -eq 1 ]]; then
  species_tree_clear_managed_directory "${dir_single_copy_mafft}"
  species_tree_materialize_directory "${dir_single_copy_fasta}"
  ensure_dir "${dir_single_copy_mafft}"
  ensure_dir "${dir_single_copy_fasta}"
  gg_step_start "${task}"

  run_mafft() {
    local infile=$1
    local infile_base=${infile%%.*}
    local outfile="${dir_single_copy_mafft}/${infile_base}${single_copy_aln_suffix}"
    local infile_path="${dir_single_copy_fasta}/${infile}"
    local num_seq
    num_seq=$(gg_count_fasta_records "${infile_path}")
    if [[ ${num_seq} -lt 2 ]]; then
      echo "Skipped. At least 2 sequences are necessary for MAFFT: ${infile}"
      return 0
    fi
    echo "$(date): start mafft: ${infile_base}"
    if [[ "${input_sequence_mode}" == "protein" ]]; then
      seqkit seq --threads 1 "${infile_path}" --out-file "tmp.${infile_base}.input.pep.fasta"
      mafft \
        --auto \
        --amino \
        --thread 1 \
        "tmp.${infile_base}.input.pep.fasta" \
        > "tmp.${infile_base}.pep.aln.fasta"
      if [[ -s "tmp.${infile_base}.pep.aln.fasta" ]]; then
        seqkit seq --threads 1 "tmp.${infile_base}.pep.aln.fasta" --out-file "tmp.${infile_base}.pep.aln.out.fa.gz"
        mv_out "tmp.${infile_base}.pep.aln.out.fa.gz" "${outfile}"
      fi
    else
      seqkit seq --threads 1 "${infile_path}" --out-file "tmp.${infile_base}.input.cds.fasta"
      cdskit mask \
        --seq_file "tmp.${infile_base}.input.cds.fasta" \
        --out_file "tmp.${infile_base}.cds.fasta"
      seqkit translate \
        --allow-unknown-codon \
        --transl-table "${genetic_code}" \
        --threads 1 \
        "tmp.${infile_base}.cds.fasta" \
        > "tmp.${infile_base}.pep.fasta"
      mafft \
        --auto \
        --thread 1 \
        "tmp.${infile_base}.pep.fasta" \
        > "tmp.${infile_base}.pep.aln.fasta"
      cdskit backalign \
        --seq_file "tmp.${infile_base}.cds.fasta" \
        --aa_aln "tmp.${infile_base}.pep.aln.fasta" \
        --codon_table "${genetic_code}" \
        --out_file "tmp.${infile_base}.cds.aln.fasta"
      if [[ -s "tmp.${infile_base}.cds.aln.fasta" ]]; then
        seqkit seq --threads 1 "tmp.${infile_base}.cds.aln.fasta" --out-file "tmp.${infile_base}.cds.aln.out.fa.gz"
        mv_out "tmp.${infile_base}.cds.aln.out.fa.gz" "${outfile}"
      fi
    fi
    rm -f -- "tmp.${infile_base}"*
  }

  input_alignment_files=()
  mapfile -t input_alignment_files < <(gg_find_file_basenames "${dir_single_copy_fasta}" "${single_copy_fasta_glob}")
  echo "Number of input alignments: ${#input_alignment_files[@]}"
  for input_alignment_file in "${input_alignment_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    run_mafft "${input_alignment_file}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  gg_artifact_record "${individual_mafft_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

species_tree_archive_directory "${dir_single_copy_fasta}"

task="TrimAl"
species_tree_check_directory "${dir_single_copy_trimal}" || exit $?
individual_trimal_needs_update=0
gg_artifact_contract_init individual_trimal_provenance_args "species_tree_trimal" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.trimal.json"
individual_trimal_provenance_args+=(
  --input-logical-directory "alignment_directory=${dir_single_copy_mafft}"
  --output-logical-directory "trimmed_directory=${dir_single_copy_trimal}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "trimal_mode=automated1"
  --parameter "ignore_stop_codon=1"
)
gg_artifact_prepare_stage individual_trimal_needs_update run_individual_trimal "${individual_trimal_provenance_args[@]}" || exit $?
if [[ ${individual_trimal_needs_update} -eq 1 && ${run_individual_trimal} -eq 1 ]]; then
  species_tree_clear_managed_directory "${dir_single_copy_trimal}"
  species_tree_materialize_directory "${dir_single_copy_mafft}"
  ensure_dir "${dir_single_copy_trimal}"
  ensure_dir "${dir_single_copy_mafft}"
  gg_step_start "${task}"

  run_trimal() {
    local infile=$1
    local infile_base=${infile%%.*}
    local outfile="${dir_single_copy_trimal}/${infile_base}${single_copy_trimal_suffix}"
    if [[ ! -s "${outfile}" ]]; then
      if [[ "${input_sequence_mode}" == "protein" ]]; then
        seqkit seq --threads 1 "${dir_single_copy_mafft}/${infile}" --out-file "tmp.${infile_base}.pep.aln.fasta"
        trimal \
          -in "tmp.${infile_base}.pep.aln.fasta" \
          -out "tmp.${infile_base}.trimal.fasta" \
          -automated1
      else
        seqkit seq --remove-gaps --threads 1 "${dir_single_copy_mafft}/${infile}" > "tmp.${infile_base}.degap.fasta"
        seqkit translate --transl-table "${genetic_code}" --threads 1 "${dir_single_copy_mafft}/${infile}" > "tmp.${infile_base}.pep.fasta"
        trimal \
          -in tmp.${infile_base}.pep.fasta \
          -backtrans tmp.${infile_base}.degap.fasta \
          -out tmp.${infile_base}.trimal.fasta \
          -ignorestopcodon \
          -automated1
      fi
      if [[ -s "tmp.${infile_base}.trimal.fasta" ]]; then
        seqkit seq --threads 1 "tmp.${infile_base}.trimal.fasta" --out-file "tmp.${infile_base}.trimal.out.fa.gz"
        mv_out "tmp.${infile_base}.trimal.out.fa.gz" "${outfile}"
      fi
      rm -f -- "tmp.${infile_base}."*
    fi
  }

  input_alignment_files=()
  mapfile -t input_alignment_files < <(gg_find_file_basenames "${dir_single_copy_mafft}" "${single_copy_aln_glob}")
  echo "Number of input alignments: ${#input_alignment_files[@]}"
  for input_alignment_file in "${input_alignment_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    run_trimal "${input_alignment_file}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  gg_artifact_record "${individual_trimal_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi
species_tree_archive_directory "${dir_single_copy_mafft}"
# shellcheck shell=bash
# Sourced by gg_genome_evolution_core.sh.

task="Concatenating single-copy CDS fasta files"
concat_alignment_ready=0
if [[ "${input_sequence_mode}" == "protein" ]]; then
  if [[ -s "${file_concat_pep}" ]]; then
    concat_alignment_ready=1
  fi
else
  if [[ -s "${file_concat_cds}" && -s "${file_concat_pep}" ]]; then
    concat_alignment_ready=1
  fi
fi
concat_alignment_needs_update=0
gg_artifact_contract_init concat_alignment_provenance_args "species_tree_concatenate_alignment" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.concat_alignment.json"
concat_alignment_provenance_args+=(
  --input-logical-directory "trimmed_directory=${dir_single_copy_trimal}"
  --output "concat_peptide=${file_concat_pep}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
)
if [[ "${input_sequence_mode}" != "protein" ]]; then
  concat_alignment_provenance_args+=(--output "concat_cds=${file_concat_cds}")
fi
gg_artifact_prepare_stage concat_alignment_needs_update run_concat_alignment "${concat_alignment_provenance_args[@]}" || exit $?
if [[ ${concat_alignment_needs_update} -eq 1 && ${run_concat_alignment} -eq 1 ]]; then
  species_tree_materialize_directory "${dir_single_copy_trimal}"
  ensure_dir "${dir_single_copy_trimal}"
  gg_step_start "${task}"
  ensure_parent_dir "${file_concat_pep}"
  ensure_dir "${dir_concat_fasta}"
  if [[ "${input_sequence_mode}" != "protein" ]]; then
    ensure_parent_dir "${file_concat_cds}"
  fi
  mapfile -t trimal_files < <(find "${dir_single_copy_trimal}" -maxdepth 1 -type f -name "${single_copy_trimal_glob}" | sort)
  if [[ ${#trimal_files[@]} -eq 0 ]]; then
    echo "No trimmed single-copy FASTA files were found in: ${dir_single_copy_trimal}"
    exit 1
  fi

  # Split the budget between concatenation and sorted output. Each side
  # of the pipe needs at least one thread even on single-slot allocations.
  concat_threads=$(( (GG_TASK_CPUS + 1) / 2 ))
  sort_threads=$(( GG_TASK_CPUS > 1 ? GG_TASK_CPUS / 2 : 1 ))
  concat_options=()
  if [[ ${strictly_single_copy_only} -eq 0 ]]; then
    concat_options=(--full --fill "-")
  fi
  if [[ "${input_sequence_mode}" == "protein" ]]; then
    concat_tmp="tmp.concat.pep.fa.gz"
  else
    concat_tmp="tmp.concat.cds.fa.gz"
  fi
  seqkit concat "${concat_options[@]}" --threads "${concat_threads}" "${trimal_files[@]}" |
    seqkit sort --threads "${sort_threads}" --out-file "${concat_tmp}"
  if [[ "${input_sequence_mode}" == "protein" ]]; then
    mv_out "${concat_tmp}" "${file_concat_pep}"
  else
    mv_out "${concat_tmp}" "${file_concat_cds}"
    seqkit translate --transl-table "${genetic_code}" --threads "${GG_TASK_CPUS}" \
      "${file_concat_cds}" --out-file "tmp.concat.pep.fa.gz"
    mv_out "tmp.concat.pep.fa.gz" "${file_concat_pep}"
  fi
  gg_artifact_record "${concat_alignment_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="IQ-TREE of the concatenated alignment with a Protein evolution model"
concat_iqtree_pep_needs_update=0
gg_artifact_contract_init concat_iqtree_pep_provenance_args "species_tree_concat_iqtree_pep" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.concat_iqtree_pep.json"
concat_iqtree_pep_provenance_args+=(
  --input "concat_peptide=${file_concat_pep}"
  --output "tree=${file_concat_iqtree_pep}"
  --parameter "sequence_type=AA"
  --parameter "model=${protein_model}"
  --parameter "tree_output=treefile"
  --parameter "seed=12345"
  --parameter "bootstrap=ufboot1000,bnni_if_ntaxa_ge4"
)
concat_iqtree_pep_constraint_args=()
if [[ -n "${species_tree_topology_constraint}" ]]; then
  concat_iqtree_pep_provenance_args+=(--input "topology_constraint=${species_tree_topology_constraint}"
    --parameter "constraint_scope=${species_tree_topology_constraint_scope}" --parameter "constraint_contract=1")
  concat_iqtree_pep_constraint_args=(-g "${species_tree_topology_constraint}")
fi
if [[ -n "${species_tree_iqtree_taxa}" ]]; then
  concat_iqtree_pep_provenance_args+=(--input "selected_taxa=${species_tree_iqtree_taxa}")
fi
concat_iqtree_pep_legacy_policy="${artifact_legacy_policy:-adopt}"
# Untracked trees may be historical bootstrap consensus outputs.
if [[ "${concat_iqtree_pep_legacy_policy}" == "adopt" ]]; then concat_iqtree_pep_legacy_policy=rebuild; fi
if [[ -n "${species_tree_topology_constraint}" || -n "${species_tree_iqtree_taxa}" ]]; then
  concat_iqtree_pep_provenance_args+=(--output "constraint_report=${dir_concat_iqtree_pep}/topology_constraint.result.json")
fi
artifact_legacy_policy="${concat_iqtree_pep_legacy_policy}" gg_artifact_prepare_stage concat_iqtree_pep_needs_update run_concat_iqtree_protein "${concat_iqtree_pep_provenance_args[@]}" "${frozen_species_tree_iqtree_args[@]}" || exit $?
if [[ ${concat_iqtree_pep_needs_update} -eq 1 && ${run_concat_iqtree_protein} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_dir "${dir_concat_iqtree_pep}"

  ntaxa=$(gg_count_fasta_records "${file_concat_pep}")
  bootstrap_params=(--ufboot 1000 --bnni)
  if [[ ${ntaxa} -lt 4 ]]; then
    bootstrap_params=()
  fi
  iqtree_mem_args=()
  if [[ -n "${GG_MEM_TOOL_GB:-}" ]]; then
    iqtree_mem_args=(-mem "${GG_MEM_TOOL_GB}G")
  fi

  cd "${dir_concat_iqtree_pep}" || exit 1
  concat_pep_local="tmp.concat.pep.input.fasta"
  if [[ -n "${species_tree_topology_constraint}" || -n "${species_tree_iqtree_taxa}" ]]; then
    python "${gg_support_dir}/species_tree_constraint.py" \
      --alignment "${file_concat_pep}" --taxa-list "${species_tree_iqtree_taxa}" \
      --constraint "${species_tree_topology_constraint}" --scope "${species_tree_topology_constraint_scope}" \
      --output "./${concat_pep_local}" > topology_constraint.json
    ntaxa=$(gg_count_fasta_records "./${concat_pep_local}")
    bootstrap_params=()
    if [[ ${ntaxa} -ge 4 ]]; then bootstrap_params=(--ufboot 1000 --bnni); fi
  else
    seqkit seq --threads 1 "${file_concat_pep}" --out-file "./${concat_pep_local}"
  fi
  if iqtree \
    -s "${concat_pep_local}" \
    -st AA \
    -m "${protein_model}" \
    -pre "${concat_pep_local}" \
    -nt "${GG_TASK_CPUS}" \
    "${iqtree_mem_args[@]}" \
    -seed 12345 \
    -redo \
    "${concat_iqtree_pep_constraint_args[@]}" \
    "${bootstrap_params[@]}"; then
    iqtree_exit_status=0
  else
    iqtree_exit_status=$?
  fi

  if [[ ${iqtree_exit_status} -ne 0 ]]; then
    echo "Error. IQ-TREE exited with non-zero status: ${iqtree_exit_status}"
    exit "${iqtree_exit_status}"
  else
    echo "IQ-TREE successfully exited with zero status: ${iqtree_exit_status}"
    out_nwk="${concat_pep_local}.treefile"
    if [[ -n "${species_tree_topology_constraint}" || -n "${species_tree_iqtree_taxa}" ]]; then
      python "${gg_support_dir}/species_tree_constraint.py" \
        --alignment "${file_concat_pep}" --taxa-list "${species_tree_iqtree_taxa}" \
        --constraint "${species_tree_topology_constraint}" --scope "${species_tree_topology_constraint_scope}" \
        --tree "${out_nwk}" > topology_constraint.result.json
    fi
    cp_out "${out_nwk}" "${file_concat_iqtree_pep}"
    rm -f -- "./${concat_pep_local}"
  fi
  cd "${dir_tmp}" || exit 1
  gg_artifact_record "${concat_iqtree_pep_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Rooting of IQ-TREE's protein tree"
concat_iqtree_pep_root_needs_update=0
gg_artifact_contract_init concat_iqtree_pep_root_provenance_args "species_tree_root_concat_iqtree_pep" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.concat_iqtree_pep_root.json"
concat_iqtree_pep_root_provenance_args+=(
  --input "tree=${file_concat_iqtree_pep}"
  --output "rooted_tree=${file_concat_iqtree_pep_root}"
  --parameter "rooting_method=${species_tree_rooting_method}"
  --parameter "rooting_value=${species_tree_rooting_value}"
  --parameter "restore_internal_support=1"
)
gg_artifact_prepare_stage concat_iqtree_pep_root_needs_update run_concat_iqtree_protein "${concat_iqtree_pep_root_provenance_args[@]}" || exit $?
if [[ ${concat_iqtree_pep_root_needs_update} -eq 1 && ${run_concat_iqtree_protein} -eq 1 ]]; then
  gg_step_start "${task}"

  root_species_tree \
    "${file_concat_iqtree_pep}" \
    "${file_concat_iqtree_pep_root}" \
    "concatenated protein tree"
  restore_rooted_tree_internal_support \
    "${file_concat_iqtree_pep_root}" \
    "${file_concat_iqtree_pep}" \
    "concatenated protein tree"

  if [[ -s "${file_concat_iqtree_pep_root}" ]]; then
    Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="${file_concat_iqtree_pep_root}"
  fi

  gg_artifact_record "${concat_iqtree_pep_root_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="IQ-TREE of the concatenated alignment with a DNA evolution model"
concat_iqtree_dna_needs_update=0
gg_artifact_contract_init concat_iqtree_dna_provenance_args "species_tree_concat_iqtree_dna" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.concat_iqtree_dna.json"
concat_iqtree_dna_provenance_args+=(
  --input "concat_cds=${file_concat_cds}"
  --output "tree=${file_concat_iqtree_dna}"
  --parameter "sequence_type=DNA"
  --parameter "model=${nucleotide_model}"
  --parameter "tree_output=treefile"
  --parameter "seed=12345"
  --parameter "bootstrap=ufboot1000,bnni_if_ntaxa_ge4"
)
concat_iqtree_dna_constraint_args=()
if [[ -n "${species_tree_topology_constraint}" ]]; then
  concat_iqtree_dna_provenance_args+=(--input "topology_constraint=${species_tree_topology_constraint}"
    --parameter "constraint_scope=${species_tree_topology_constraint_scope}" --parameter "constraint_contract=1")
  concat_iqtree_dna_constraint_args=(-g "${species_tree_topology_constraint}")
fi
if [[ -n "${species_tree_iqtree_taxa}" ]]; then
  concat_iqtree_dna_provenance_args+=(--input "selected_taxa=${species_tree_iqtree_taxa}")
fi
concat_iqtree_dna_legacy_policy="${artifact_legacy_policy:-adopt}"
# Untracked trees may be historical bootstrap consensus outputs.
if [[ "${concat_iqtree_dna_legacy_policy}" == "adopt" ]]; then concat_iqtree_dna_legacy_policy=rebuild; fi
if [[ -n "${species_tree_topology_constraint}" || -n "${species_tree_iqtree_taxa}" ]]; then
  concat_iqtree_dna_provenance_args+=(--output "constraint_report=${dir_concat_iqtree_dna}/topology_constraint.result.json")
fi
artifact_legacy_policy="${concat_iqtree_dna_legacy_policy}" gg_artifact_prepare_stage concat_iqtree_dna_needs_update run_concat_iqtree_dna "${concat_iqtree_dna_provenance_args[@]}" "${frozen_species_tree_iqtree_args[@]}" || exit $?
if [[ ${concat_iqtree_dna_needs_update} -eq 1 && ${run_concat_iqtree_dna} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_dir "${dir_concat_iqtree_dna}"

  ntaxa=$(gg_count_fasta_records "${file_concat_cds}")
  bootstrap_params=(--ufboot 1000 --bnni)
  if [[ ${ntaxa} -lt 4 ]]; then
    bootstrap_params=()
  fi
  iqtree_mem_args=()
  if [[ -n "${GG_MEM_TOOL_GB:-}" ]]; then
    iqtree_mem_args=(-mem "${GG_MEM_TOOL_GB}G")
  fi

  cd "${dir_concat_iqtree_dna}" || exit 1
  concat_cds_local="tmp.concat.cds.input.fasta"
  if [[ -n "${species_tree_topology_constraint}" || -n "${species_tree_iqtree_taxa}" ]]; then
    python "${gg_support_dir}/species_tree_constraint.py" \
      --alignment "${file_concat_cds}" --taxa-list "${species_tree_iqtree_taxa}" \
      --constraint "${species_tree_topology_constraint}" --scope "${species_tree_topology_constraint_scope}" \
      --output "./${concat_cds_local}" > topology_constraint.json
    ntaxa=$(gg_count_fasta_records "./${concat_cds_local}")
    bootstrap_params=()
    if [[ ${ntaxa} -ge 4 ]]; then bootstrap_params=(--ufboot 1000 --bnni); fi
  else
    seqkit seq --threads 1 "${file_concat_cds}" --out-file "./${concat_cds_local}"
  fi
  if iqtree \
    -s "${concat_cds_local}" \
    -st DNA \
    -m "${nucleotide_model}" \
    -pre "${concat_cds_local}" \
    -nt "${GG_TASK_CPUS}" \
    "${iqtree_mem_args[@]}" \
    -seed 12345 \
    -redo \
    "${concat_iqtree_dna_constraint_args[@]}" \
    "${bootstrap_params[@]}"; then
    iqtree_exit_status=0
  else
    iqtree_exit_status=$?
  fi

  if [[ ${iqtree_exit_status} -ne 0 ]]; then
    echo "Error. IQ-TREE exited with non-zero status: ${iqtree_exit_status}"
    exit "${iqtree_exit_status}"
  else
    echo "IQ-TREE successfully exited with zero status: ${iqtree_exit_status}"
    out_nwk="${concat_cds_local}.treefile"
    if [[ -n "${species_tree_topology_constraint}" || -n "${species_tree_iqtree_taxa}" ]]; then
      python "${gg_support_dir}/species_tree_constraint.py" \
        --alignment "${file_concat_cds}" --taxa-list "${species_tree_iqtree_taxa}" \
        --constraint "${species_tree_topology_constraint}" --scope "${species_tree_topology_constraint_scope}" \
        --tree "${out_nwk}" > topology_constraint.result.json
    fi
    cp_out "${out_nwk}" "${file_concat_iqtree_dna}"
    rm -f -- "./${concat_cds_local}"
  fi
  cd "${dir_tmp}" || exit 1
  gg_artifact_record "${concat_iqtree_dna_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Rooting of IQ-TREE's DNA tree"
concat_iqtree_dna_root_needs_update=0
gg_artifact_contract_init concat_iqtree_dna_root_provenance_args "species_tree_root_concat_iqtree_dna" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.concat_iqtree_dna_root.json"
concat_iqtree_dna_root_provenance_args+=(
  --input "tree=${file_concat_iqtree_dna}"
  --output "rooted_tree=${file_concat_iqtree_dna_root}"
  --parameter "rooting_method=${species_tree_rooting_method}"
  --parameter "rooting_value=${species_tree_rooting_value}"
  --parameter "restore_internal_support=1"
)
gg_artifact_prepare_stage concat_iqtree_dna_root_needs_update run_concat_iqtree_dna "${concat_iqtree_dna_root_provenance_args[@]}" || exit $?
if [[ ${concat_iqtree_dna_root_needs_update} -eq 1 && ${run_concat_iqtree_dna} -eq 1 ]]; then
  gg_step_start "${task}"

  root_species_tree \
    "${file_concat_iqtree_dna}" \
    "${file_concat_iqtree_dna_root}" \
    "concatenated DNA tree"
  restore_rooted_tree_internal_support \
    "${file_concat_iqtree_dna_root}" \
    "${file_concat_iqtree_dna}" \
    "concatenated DNA tree"

  if [[ -s "${file_concat_iqtree_dna_root}" ]]; then
    Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="${file_concat_iqtree_dna_root}"
  fi

  gg_artifact_record "${concat_iqtree_dna_root_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="IQ-TREE for individual single-copy protein trees"
species_tree_check_directory "${dir_single_copy_iqtree_pep}" || exit $?
individual_iqtree_pep_needs_update=0
gg_artifact_contract_init individual_iqtree_pep_provenance_args "species_tree_individual_iqtree_pep" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.individual_iqtree_pep.json"
individual_iqtree_pep_provenance_args+=(
  --input-logical-directory "trimmed_directory=${dir_single_copy_trimal}"
  --output-logical-directory "tree_directory=${dir_single_copy_iqtree_pep}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "model=${protein_model}"
  --parameter "seed=12345"
  --parameter "minimum_sequences=3"
)
gg_artifact_prepare_stage individual_iqtree_pep_needs_update run_individual_iqtree_pep "${individual_iqtree_pep_provenance_args[@]}" || exit $?
if [[ ${individual_iqtree_pep_needs_update} -eq 1 && ${run_individual_iqtree_pep} -eq 1 ]]; then
  species_tree_materialize_directory "${dir_single_copy_trimal}"
  ensure_dir "${dir_single_copy_trimal}"
  gg_step_start "${task}"
  species_tree_prepare_individual pep "${protein_model}" "${single_copy_trimal_glob}"

  run_iqtree_pep() {
    local infile=$1 checksum=$2 key=$3
    local infile_base=${infile%%.*}
    local snapshot="${tree_attempt}/${key}.fa.gz" actual num_seq
    if [[ ! -e "${snapshot}" ]]; then
      cp -- "${dir_single_copy_trimal}/${infile}" "${snapshot}"
    fi
    actual=$(sha256sum < "${snapshot}")
    [[ "${actual%% *}" == "${checksum}" ]] || { echo "Changed alignment: ${infile}" >&2; return 1; }
    if [[ "${input_sequence_mode}" == "protein" ]]; then
      # Count the normalized output we already need, avoiding a second
      # SeqKit process and another decompression of the same alignment.
      seqkit seq --threads 1 "${snapshot}" > "tmp.${infile_base}.pep.fasta"
      num_seq=$(awk '/^>/{n++} END{print n+0}' "tmp.${infile_base}.pep.fasta")
    else
      num_seq=$(gg_count_fasta_records "${snapshot}")
    fi
    if [[ ${num_seq} -lt 3 ]]; then
      echo "Skipped. At least 3 sequences are necessary for IQ-TREE: ${infile}"
      : > "${tree_attempt}/${key}.skipped"
      rm -f -- "${snapshot}"
      if [[ "${input_sequence_mode}" == "protein" ]]; then
        rm -f -- "tmp.${infile_base}.pep.fasta"
      fi
      return 0
    fi
    if [[ "${input_sequence_mode}" != "protein" ]]; then
      seqkit translate --transl-table "${genetic_code}" --threads 1 "${snapshot}" \
        > "tmp.${infile_base}.pep.fasta"
    fi
    iqtree \
      -s "tmp.${infile_base}.pep.fasta" \
      -m "${protein_model}" \
      -T 1 \
      "${iqtree_parallel_mem_args[@]}" \
      --prefix "tmp.${infile_base}" \
      --seed 12345 \
      --redo
    species_tree_checkpoint_result "tmp.${infile_base}.treefile" "${key}"
    rm -f -- "${snapshot}" "tmp.${infile_base}."*
  }

  while IFS=$'\t' read -r input_alignment_file input_checksum tree_key; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    run_iqtree_pep "${input_alignment_file}" "${input_checksum}" "${tree_key}" &
    gg_background_register "$!"
  done < "${tree_attempt}/pending.tsv"
  species_tree_publish_individual "${dir_single_copy_iqtree_pep}" "${individual_iqtree_pep_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="ASTRAL of individual single-copy protein trees"
astral_pep_needs_update=0
if [[ ${run_astral_pep} -eq 1 ]]; then
  species_tree_materialize_directory "${dir_single_copy_iqtree_pep}"
  ensure_dir "${dir_single_copy_iqtree_pep}"
fi
gg_artifact_contract_init astral_pep_provenance_args "species_tree_astral_pep" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.astral_pep.json"
astral_pep_provenance_args+=(
  --input-logical-directory "gene_trees=${dir_single_copy_iqtree_pep}"
  --optional-output "result_directory=${dir_astral_pep}"
  --optional-output "optimized_tree=${file_astral_tree_pep}"
  --optional-output "log=${file_astral_log_pep}"
  --parameter "minimum_tips=${astral_min_tips}"
  --parameter "mode=3"
  --parameter "support=2"
  --parameter "branch_length_model=${protein_model}"
  --parameter "rooting_method=${species_tree_rooting_method}"
  --parameter "rooting_value=${species_tree_rooting_value}"
  --parameter "absence_when_no_eligible_gene_trees=valid"
)
gg_artifact_add_input_if_present astral_pep_provenance_args "concat_peptide" "${file_concat_pep}"
# Explicit IQ-TREE-only selection must also prevent stale-artifact auto-enabling.
if [[ -z "${species_tree_topology_constraint}" && -z "${species_tree_iqtree_taxa}" ]]; then
  gg_artifact_prepare_stage astral_pep_needs_update run_astral_pep "${astral_pep_provenance_args[@]}" || exit $?
fi
if [[ ${astral_pep_needs_update} -eq 1 && ${run_astral_pep} -eq 1 ]]; then
  species_tree_materialize_directory "${dir_single_copy_iqtree_pep}"
  ensure_dir "${dir_single_copy_iqtree_pep}"
  gg_step_start "${task}"
  rm -rf -- "${dir_astral_pep}"
  ensure_dir "${dir_astral_pep}"

  if compgen -G "tmp.astral.*" > /dev/null; then
    rm -f -- tmp.astral.*
  fi

  if ! build_astral_input "${dir_single_copy_iqtree_pep}" "tmp.astral.merged.iqtree.nwk" "${astral_min_tips}"; then
    echo "Skipped. No eligible protein gene trees for ASTRAL after filtering."
  else
    astral-hybrid \
      --input "tmp.astral.merged.iqtree.nwk" \
      --output "tmp.astral.out.tree" \
      --mode 3 \
      --support 2 \
      --thread "${GG_TASK_CPUS}" \
      2> "tmp.astral.log.txt"

    labels=("pp1" "pp2" "pp3" "f1" "f2" "f3" "q1" "q2" "q3") # https://github.com/smirarab/ASTRAL/blob/master/astral-tutorial.md
    for i in "${!labels[@]}"; do
      tmp_label_tree="tmp.astral.pep.${labels[i]}.tmp.nwk"
      python "${gg_support_dir}/extract_astral_support_label.py" \
        --infile "tmp.astral.out.tree" \
        --outfile "${tmp_label_tree}" \
        --label_key "${labels[i]}"
      save_astral_label_tree \
        "${tmp_label_tree}" \
        "single_copy.astral.pep.${labels[i]}.nwk" \
        "ASTRAL protein tree (${labels[i]})"
      if [[ -s "single_copy.astral.pep.${labels[i]}.nwk" ]] && ! astral_label_tree_rooting_is_deferred; then
        Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="single_copy.astral.pep.${labels[i]}.nwk"
      fi
      rm -f -- "${tmp_label_tree}"
    done

    if [[ -s "single_copy.astral.pep.q1.nwk" ]]; then
      shopt -s nullglob
      astral_pep_outputs=(single_copy.astral.pep.*)
      shopt -u nullglob
      if [[ ${#astral_pep_outputs[@]} -eq 0 ]]; then
        echo "ASTRAL protein outputs were expected but not found."
        exit 1
      fi
      mv_out "${astral_pep_outputs[@]}" "${dir_astral_pep}"
      mv_out "tmp.astral.log.txt" "${file_astral_log_pep}"
      echo "For more information on support values (e.g., f1, f2, pp1, q1, ...), please refer to: https://github.com/smirarab/ASTRAL/blob/master/astral-tutorial.md" > "${dir_astral_pep}/README.txt"
    fi

    if [[ -s "${file_astral_tree_pep_q1}" ]]; then
      if optimize_astral_tree_branch_lengths "${file_astral_tree_pep_q1}" "${file_concat_pep}" "${protein_model}" "${file_astral_tree_pep}" "pep"; then
        transfer_deferred_astral_label_tree_roots "${file_astral_tree_pep}" "${dir_astral_pep}" "single_copy.astral.pep" "ASTRAL protein support trees"
        Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="${file_astral_tree_pep}"
      else
        echo "Warning: Falling back to unoptimized ASTRAL protein tree."
        cp_out "${file_astral_tree_pep_q1}" "${file_astral_tree_pep}"
      fi
    fi
  fi
  rm -f -- tmp.astral.*

  gg_artifact_record "${astral_pep_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

species_tree_archive_directory "${dir_single_copy_iqtree_pep}"

task="IQ-TREE for individual single-copy DNA trees"
species_tree_check_directory "${dir_single_copy_iqtree_dna}" || exit $?
individual_iqtree_dna_needs_update=0
gg_artifact_contract_init individual_iqtree_dna_provenance_args "species_tree_individual_iqtree_dna" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.individual_iqtree_dna.json"
individual_iqtree_dna_provenance_args+=(
  --input-logical-directory "trimmed_directory=${dir_single_copy_trimal}"
  --output-logical-directory "tree_directory=${dir_single_copy_iqtree_dna}"
  --parameter "model=${nucleotide_model}"
  --parameter "seed=12345"
  --parameter "minimum_sequences=3"
)
gg_artifact_prepare_stage individual_iqtree_dna_needs_update run_individual_iqtree_dna "${individual_iqtree_dna_provenance_args[@]}" || exit $?
if [[ ${individual_iqtree_dna_needs_update} -eq 1 && ${run_individual_iqtree_dna} -eq 1 ]]; then
  species_tree_materialize_directory "${dir_single_copy_trimal}"
  ensure_dir "${dir_single_copy_trimal}"
  gg_step_start "${task}"
  species_tree_prepare_individual dna "${nucleotide_model}" "*.trimal.fa.gz"

  run_iqtree_dna() {
    local infile=$1 checksum=$2 key=$3
    local infile_base=${infile%%.*}
    local snapshot="${tree_attempt}/${key}.fa.gz" actual num_seq
    if [[ ! -e "${snapshot}" ]]; then
      cp -- "${dir_single_copy_trimal}/${infile}" "${snapshot}"
    fi
    actual=$(sha256sum < "${snapshot}")
    [[ "${actual%% *}" == "${checksum}" ]] || { echo "Changed alignment: ${infile}" >&2; return 1; }
    num_seq=$(gg_count_fasta_records "${snapshot}")
    if [[ ${num_seq} -lt 3 ]]; then
      echo "Skipped. At least 3 sequences are necessary for IQ-TREE: ${infile}"
      : > "${tree_attempt}/${key}.skipped"
      rm -f -- "${snapshot}"
      return 0
    fi
    mv -- "${snapshot}" "./tmp.${infile_base}.input.fasta"
    iqtree \
      -s "./tmp.${infile_base}.input.fasta" \
      -m "${nucleotide_model}" \
      -T 1 \
      "${iqtree_parallel_mem_args[@]}" \
      --prefix "tmp.${infile_base}" \
      --seed 12345 \
      --redo
    species_tree_checkpoint_result "tmp.${infile_base}.treefile" "${key}"
    rm -f -- "${snapshot}" "tmp.${infile_base}."*
  }

  while IFS=$'\t' read -r input_alignment_file input_checksum tree_key; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    run_iqtree_dna "${input_alignment_file}" "${input_checksum}" "${tree_key}" &
    gg_background_register "$!"
  done < "${tree_attempt}/pending.tsv"
  species_tree_publish_individual "${dir_single_copy_iqtree_dna}" "${individual_iqtree_dna_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="ASTRAL of individual single-copy DNA trees"
astral_dna_needs_update=0
if [[ ${run_astral_dna} -eq 1 ]]; then
  species_tree_materialize_directory "${dir_single_copy_iqtree_dna}"
  ensure_dir "${dir_single_copy_iqtree_dna}"
fi
gg_artifact_contract_init astral_dna_provenance_args "species_tree_astral_dna" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.astral_dna.json"
astral_dna_provenance_args+=(
  --input-logical-directory "gene_trees=${dir_single_copy_iqtree_dna}"
  --optional-output "result_directory=${dir_astral_dna}"
  --optional-output "optimized_tree=${file_astral_tree_dna}"
  --optional-output "log=${file_astral_log_dna}"
  --parameter "minimum_tips=${astral_min_tips}"
  --parameter "mode=3"
  --parameter "support=2"
  --parameter "branch_length_model=${nucleotide_model}"
  --parameter "rooting_method=${species_tree_rooting_method}"
  --parameter "rooting_value=${species_tree_rooting_value}"
  --parameter "absence_when_no_eligible_gene_trees=valid"
)
gg_artifact_add_input_if_present astral_dna_provenance_args "concat_cds" "${file_concat_cds}"
# Explicit IQ-TREE-only selection must also prevent stale-artifact auto-enabling.
if [[ -z "${species_tree_topology_constraint}" && -z "${species_tree_iqtree_taxa}" ]]; then
  gg_artifact_prepare_stage astral_dna_needs_update run_astral_dna "${astral_dna_provenance_args[@]}" || exit $?
fi
if [[ ${astral_dna_needs_update} -eq 1 && ${run_astral_dna} -eq 1 ]]; then
  species_tree_materialize_directory "${dir_single_copy_iqtree_dna}"
  ensure_dir "${dir_single_copy_iqtree_dna}"
  gg_step_start "${task}"
  rm -rf -- "${dir_astral_dna}"
  ensure_dir "${dir_astral_dna}"

  if compgen -G "tmp.astral.*" > /dev/null; then
    rm -f -- tmp.astral.*
  fi

  if ! build_astral_input "${dir_single_copy_iqtree_dna}" "tmp.astral.merged.iqtree.nwk" "${astral_min_tips}"; then
    echo "Skipped. No eligible DNA gene trees for ASTRAL after filtering."
  else
    astral-hybrid \
      --input "tmp.astral.merged.iqtree.nwk" \
      --output "tmp.astral.out.tree" \
      --mode 3 \
      --support 2 \
      --thread "${GG_TASK_CPUS}" \
      2> "tmp.astral.log.txt"

    labels=("pp1" "pp2" "pp3" "f1" "f2" "f3" "q1" "q2" "q3") # https://github.com/smirarab/ASTRAL/blob/master/astral-tutorial.md
    for i in "${!labels[@]}"; do
      tmp_label_tree="tmp.astral.dna.${labels[i]}.tmp.nwk"
      python "${gg_support_dir}/extract_astral_support_label.py" \
        --infile "tmp.astral.out.tree" \
        --outfile "${tmp_label_tree}" \
        --label_key "${labels[i]}"
      save_astral_label_tree \
        "${tmp_label_tree}" \
        "single_copy.astral.dna.${labels[i]}.nwk" \
        "ASTRAL DNA tree (${labels[i]})"
      if [[ -s "single_copy.astral.dna.${labels[i]}.nwk" ]] && ! astral_label_tree_rooting_is_deferred; then
        Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="single_copy.astral.dna.${labels[i]}.nwk"
      fi
      rm -f -- "${tmp_label_tree}"
    done

    if [[ -s "single_copy.astral.dna.q1.nwk" ]]; then
      shopt -s nullglob
      astral_dna_outputs=(single_copy.astral.dna.*)
      shopt -u nullglob
      if [[ ${#astral_dna_outputs[@]} -eq 0 ]]; then
        echo "ASTRAL DNA outputs were expected but not found."
        exit 1
      fi
      mv_out "${astral_dna_outputs[@]}" "${dir_astral_dna}"
      mv_out "tmp.astral.log.txt" "${file_astral_log_dna}"
      echo "For more information on support values (e.g., f1, f2, pp1, q1, ...), please refer to: https://github.com/smirarab/ASTRAL/blob/master/astral-tutorial.md" > "${dir_astral_dna}/README.txt"
    fi

    if [[ -s "${file_astral_tree_dna_q1}" ]]; then
      if optimize_astral_tree_branch_lengths "${file_astral_tree_dna_q1}" "${file_concat_cds}" "${nucleotide_model}" "${file_astral_tree_dna}" "dna"; then
        transfer_deferred_astral_label_tree_roots "${file_astral_tree_dna}" "${dir_astral_dna}" "single_copy.astral.dna" "ASTRAL DNA support trees"
        Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="${file_astral_tree_dna}"
      else
        echo "Warning: Falling back to unoptimized ASTRAL DNA tree."
        cp_out "${file_astral_tree_dna_q1}" "${file_astral_tree_dna}"
      fi
    fi
  fi
  rm -f -- tmp.astral.*

  gg_artifact_record "${astral_dna_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi
species_tree_archive_directory "${dir_single_copy_iqtree_dna}"
species_tree_archive_directory "${dir_single_copy_trimal}"
# shellcheck shell=bash
# Sourced by gg_genome_evolution_core.sh.

task="Materialize selected undated species tree summary"
selected_undated_species_tree_source=""
selected_undated_species_tree_is_astral=0
case "${undated_species_tree}" in
  iqtree_pep)
    selected_undated_species_tree_source="${file_concat_iqtree_pep_root}"
    ;;
  iqtree_dna)
    selected_undated_species_tree_source="${file_concat_iqtree_dna_root}"
    ;;
  astral_pep)
    selected_undated_species_tree_source="${file_astral_tree_pep}"
    selected_undated_species_tree_is_astral=1
    ;;
  astral_dna)
    selected_undated_species_tree_source="${file_astral_tree_dna}"
    selected_undated_species_tree_is_astral=1
    ;;
esac
undated_summary_needs_update=0
gg_artifact_contract_init undated_summary_provenance_args "species_tree_select_undated_summary" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.undated_summary.json"
gg_artifact_add_input_if_present undated_summary_provenance_args "selected_source" "${selected_undated_species_tree_source}"
undated_summary_provenance_args+=(
  --output "undated_tree=${file_undated_species_tree}"
  --parameter "source=${undated_species_tree}"
  --parameter "normalize_astral_internal_labels=${selected_undated_species_tree_is_astral}"
)
gg_artifact_prepare_stage undated_summary_needs_update species_tree_requested_for_orthofinder "${undated_summary_provenance_args[@]}" || exit $?
if [[ ${undated_summary_needs_update} -eq 1 && ${species_tree_requested_for_orthofinder} -eq 1 ]]; then

  if [[ -s "${selected_undated_species_tree_source}" ]]; then
    gg_step_start "${task}"
    echo "Rebuilding missing undated species tree summary from cached source:"
    echo "from: ${selected_undated_species_tree_source}"
    echo "to: ${file_undated_species_tree}"
    if [[ ${selected_undated_species_tree_is_astral} -eq 1 ]]; then
      rm -f -- "tmp.undated_species_tree.nwk"
      if ! nwkit drop --name yes --target intnode --infile "${selected_undated_species_tree_source}" |
        nwkit label --target intnode --force yes --outfile "tmp.undated_species_tree.nwk"; then
        echo "Warning: Failed to convert cached ASTRAL tree with nwkit drop|label. Copying cached tree instead."
      fi
      if [[ -s "tmp.undated_species_tree.nwk" ]]; then
        mv_out "tmp.undated_species_tree.nwk" "${file_undated_species_tree}"
      else
        cp_out "${selected_undated_species_tree_source}" "${file_undated_species_tree}"
      fi
    else
      cp_out "${selected_undated_species_tree_source}" "${file_undated_species_tree}"
    fi
    if [[ -s "${file_undated_species_tree}" ]]; then
      Rscript "${gg_support_dir}/nwk2pdf.r" --underbar2space=yes --italic=yes --infile="${file_undated_species_tree}"
    fi
    gg_artifact_record "${undated_summary_provenance_args[@]}"
  else
    echo "Selected undated species tree source is not available: ${selected_undated_species_tree_source}"
  fi
else
  gg_step_skip "${task}"
fi

run_species_tree_plots

task="Time-constrained tree preparation"
if [[ "${run_mcmctree_calibration_diagnostics}" != "0" && "${run_mcmctree_calibration_diagnostics}" != "1" ]]; then
  echo "Error: run_mcmctree_calibration_diagnostics must be 0 or 1." >&2
  exit 2
fi
if [[ ( -n "${mcmctree_calibration_manifest}" || "${run_mcmctree_calibration_diagnostics}" == "1" ) && "${artifact_stale_policy:-stop}" == "reuse" ]]; then
  echo "Error: Reviewed calibrations and calibration diagnostics require artifact_stale_policy=stop or rebuild; stale dating inputs cannot be mixed with the requested analysis." >&2
  exit 2
fi
disable_if_no_input_file "run_constrained_tree" "${file_undated_species_tree}"
constrained_tree_needs_update=0
gg_artifact_contract_init constrained_tree_provenance_args "species_tree_time_constraints" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.constrained_tree.json"
constrained_tree_provenance_args+=(
  --input "undated_tree=${file_undated_species_tree}"
  --output "constrained_tree=${file_constrained_tree}"
  --parameter "timetree_constraint=${timetree_constraint}"
  --parameter "divergence_time_constraints=${mcmctree_divergence_time_constraints_str}"
  --parameter "timetree_statistic=ci"
  --parameter "min_clade_proportion=0.2"
  --parameter "species_label_parser=${species_label_parser}"
  --parameter "species_label_regex=${species_label_regex}"
)
gg_artifact_add_input_if_present constrained_tree_provenance_args "species_label_map" "${species_label_map_tsv}"
# The legacy contract is deliberately unchanged when no reviewed manifest is supplied.
# Validate reviewed input before any existing dating artifact can be replaced.
reviewed_calibration_work=""
if [[ -n "${mcmctree_calibration_manifest}" ]]; then
  reviewed_calibration_work=$(mktemp -d "${dir_tmp}/calibration-review.XXXXXX")
  python "${gg_support_dir}/mcmctree_calibration_audit.py" apply \
    --tree "${file_undated_species_tree}" --manifest "${mcmctree_calibration_manifest}" \
    --outfile "${reviewed_calibration_work}/constrained.nwk" \
    --audit-out "${reviewed_calibration_work}/reviewed_calibrations.json" || exit $?
  constrained_tree_provenance_args+=(
    --input "reviewed_manifest=${mcmctree_calibration_manifest}"
    --input "calibration_adapter=${gg_support_dir}/mcmctree_calibration_audit.py"
    --parameter "calibration_selection=reviewed_manifest_v1"
    --output "reviewed_calibrations=$(dirname "${file_constrained_tree}")/reviewed_calibrations.json"
  )
fi
gg_artifact_prepare_stage constrained_tree_needs_update run_constrained_tree "${constrained_tree_provenance_args[@]}" || exit $?
if [[ ${constrained_tree_needs_update} -eq 1 && ${run_constrained_tree} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_parent_dir "${file_constrained_tree}"
  ensure_dir "${dir_nwkit_download_dir}"
  if [[ -s "${file_constrained_tree}" ]]; then
    python "${gg_support_dir}/mcmctree_calibration_audit.py" archive \
      --species-dir "${dir_species_tree}" --provenance-dir "${genome_evolution_provenance_dir}" || exit $?
  fi
  if [[ -n "${mcmctree_calibration_manifest}" ]]; then
    cp_out "${reviewed_calibration_work}/constrained.nwk" "${file_constrained_tree}"
    cp_out "${reviewed_calibration_work}/reviewed_calibrations.json" "$(dirname "${file_constrained_tree}")/reviewed_calibrations.json"
  elif [[ ${timetree_constraint} -eq 1 ]]; then
    nwkit_args=(
      --download-dir "${dir_nwkit_download_dir}"
      --infile "${file_undated_species_tree}"
      --timetree "ci"
      --min-clade-prop 0.2
      --outfile "tmp.constrained.tree.nwk"
      --species-parser "${species_label_parser}"
    )
    if [[ -n "${species_label_regex}" ]]; then
      nwkit_args+=(--species-regex "${species_label_regex}")
    fi
    if [[ -n "${species_label_map_tsv}" ]]; then
      nwkit_args+=(--species-map-tsv "${species_label_map_tsv}")
    fi
    nwkit mcmctree-tree "${nwkit_args[@]}"
    if [[ -s "tmp.constrained.tree.nwk" ]]; then
      mv_out "tmp.constrained.tree.nwk" "${file_constrained_tree}"
    fi
  else
    if [[ ${#mcmctree_divergence_time_constraints[@]} -eq 0 ]]; then
      echo "timetree_constraint=0 requires mcmctree_divergence_time_constraints_str with one or more records."
      echo "Example: Arabidopsis_thaliana,Oryza_sativa,130,-|Arabidopsis_thaliana,Amborella_trichopoda,150,200"
      exit 1
    fi
    tree_string=$(< "${file_undated_species_tree}")
    for mdtc in "${mcmctree_divergence_time_constraints[@]}"; do
      echo "applying ${mdtc}"
      mcmctree_params=()
      if ! parse_mcmctree_constraint_record "${mdtc}" mcmctree_params; then
        exit 1
      fi
      nwkit_args=(
        --download-dir "${dir_nwkit_download_dir}"
        --left-species "${mcmctree_params[0]}"
        --right-species "${mcmctree_params[1]}"
        --species-parser "${species_label_parser}"
      )
      if [[ -n "${species_label_regex}" ]]; then
        nwkit_args+=(--species-regex "${species_label_regex}")
      fi
      if [[ -n "${species_label_map_tsv}" ]]; then
        nwkit_args+=(--species-map-tsv "${species_label_map_tsv}")
      fi
      if [[ "${mcmctree_params[2]}" != "-" ]]; then
        nwkit_args+=(--lower-bound "${mcmctree_params[2]}")
      fi
      if [[ "${mcmctree_params[3]}" != "-" ]]; then
        nwkit_args+=(--upper-bound "${mcmctree_params[3]}")
      fi
      echo "nwkit mcmctree-tree params: ${nwkit_args[*]}"
      tree_string=$(printf '%s\n' "${tree_string}" | nwkit mcmctree-tree "${nwkit_args[@]}")
    done
    printf '%s\n' "${tree_string}" > "tmp.constrained.tree.nwk"
    if [[ -s "tmp.constrained.tree.nwk" ]]; then
      mv_out "tmp.constrained.tree.nwk" "${file_constrained_tree}"
    fi
  fi
  if [[ -s "${file_constrained_tree}" ]]; then
    if ! normalize_iq2mc_constraint_tree "${file_constrained_tree}"; then
      echo "Error: Failed to normalize the constrained tree for IQ2MC."
      exit 1
    fi
  fi
  gg_artifact_record "${constrained_tree_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi
if [[ -n "${reviewed_calibration_work}" ]]; then
  rm -rf -- "${reviewed_calibration_work}"
fi
# Additive, immutable observations do not invalidate legacy dating results or
# infer that a historical run used today's TimeTree data or passed diagnostics.
if [[ -s "${file_constrained_tree}" ]]; then
  calibration_inventory_args=(
    --tree "${file_constrained_tree}"
    --outdir "$(dirname "${file_constrained_tree}")/calibration_audit"
  )
  if [[ -n "${mcmctree_calibration_manifest}" ]]; then
    calibration_inventory_args+=(--manifest "${mcmctree_calibration_manifest}")
  fi
  python "${gg_support_dir}/mcmctree_calibration_audit.py" inventory "${calibration_inventory_args[@]}" || exit $?
fi

task="Constrained range plotting"
disable_if_no_input_file "run_plot_constrained_tree" "${file_constrained_tree}"
constrained_tree_plot_needs_update=0
gg_artifact_contract_init constrained_tree_plot_provenance_args "species_tree_constraint_plot" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.constrained_tree_plot.json"
constrained_tree_plot_provenance_args+=(
  --input "constrained_tree=${file_constrained_tree}"
  --output "plot=${file_plot_constrained_tree}"
)
gg_artifact_prepare_stage constrained_tree_plot_needs_update run_plot_constrained_tree "${constrained_tree_plot_provenance_args[@]}" || exit $?
if [[ ${constrained_tree_plot_needs_update} -eq 1 && ${run_plot_constrained_tree} -eq 1 ]]; then
  gg_step_start "${task}"
  Rscript "${gg_support_dir}/plot_constrained_tree.r" \
    --infile="${file_constrained_tree}" \
    --outfile="tmp.constrained_tree_plot.pdf"
  if [[ -s "tmp.constrained_tree_plot.pdf" ]]; then
    mv_out "tmp.constrained_tree_plot.pdf" "${file_plot_constrained_tree}"
  fi
  if [[ -s "${file_plot_constrained_tree}" ]]; then
    echo "Output file found for the task: ${task}"
  fi
  gg_artifact_record "${constrained_tree_plot_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="IQ2MC step 2 (IQ-TREE Hessian/control generation)"
disable_if_no_input_file "run_mcmctree1" "${file_constrained_tree}" "${file_concat_cds}"
iq2mc_needs_update=0
gg_artifact_contract_init iq2mc_provenance_args "species_tree_iq2mc_parameters" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.iq2mc.json"
iq2mc_provenance_args+=(
  --input "constrained_tree=${file_constrained_tree}"
  --input "concat_cds=${file_concat_cds}"
  --output "control=${file_iq2mc_ctl}"
  --output "hessian=${file_iq2mc_hessian}"
  --output "rooted_tree=${file_iq2mc_rooted_tree}"
  --output "dummy_alignment=${file_iq2mc_dummy_phy}"
  --parameter "nucleotide_model=${nucleotide_model}"
  --parameter "birth_death_sampling=${mcmc_birth_death_sampling}"
  --parameter "clock_model=${mcmc_clock_model}"
  --parameter "iterations=${mcmc_burnin},${mcmc_sampfreq},${mcmc_nsample}"
  --parameter "time_scale=automatic_safe_iq2mc_unit"
)
gg_artifact_prepare_stage iq2mc_needs_update run_mcmctree1 "${iq2mc_provenance_args[@]}" || exit $?
if [[ ${iq2mc_needs_update} -eq 1 && ${run_mcmctree1} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_dir "$(dirname "${file_iq2mc_ctl}")"

  if ! normalize_iq2mc_constraint_tree "${file_constrained_tree}"; then
    echo "Error: Failed to normalize the constrained tree for IQ2MC."
    exit 1
  fi
  if ! clear_directory_contents_safe "$(dirname "${file_iq2mc_ctl}")"; then
    echo "Error: Failed to clear IQ2MC working directory safely."
    exit 1
  fi
  mcmctree_time_scale_factor=$(resolve_mcmctree_time_scale_factor)
  if [[ "${mcmctree_time_scale_factor}" != "1" ]]; then
    echo "MCMCTree calibration ages will be divided by ${mcmctree_time_scale_factor} for internal IQ2MC/MCMCTree execution."
    echo "Public GeneGalleon tree outputs remain in the original time unit."
  fi

  iq2mc_work_dir=$(mktemp -d "${dir_tmp}/tmp.iq2mc.work.XXXXXX")
  iq2mc_scaled_constraint_tree="${iq2mc_work_dir}/iq2mc.scaled.constraint.nwk"
  scale_mcmctree_calibrations_file "${file_constrained_tree}" "${iq2mc_scaled_constraint_tree}" "${mcmctree_time_scale_factor}" "down"

  cd "${iq2mc_work_dir}" || exit 1
  seqkit seq --threads 1 "${file_concat_cds}" --out-file "./tmp.iq2mc.concat.cds.fasta"

  if ! "${iq2mc_binary}" \
    -s "./tmp.iq2mc.concat.cds.fasta" \
    -m "${nucleotide_model}" \
    -te "${iq2mc_scaled_constraint_tree}" \
    --dating mcmctree \
    --mcmc-bds "${mcmc_birth_death_sampling}" \
    --mcmc-clock "${mcmc_clock_model}" \
    --mcmc-iter "${mcmc_burnin},${mcmc_sampfreq},${mcmc_nsample}" \
    -T "${GG_TASK_CPUS}" \
    --prefix iq2mc; then
    echo "Error: IQ2MC step 2 failed. Deleting generated files."
    rm -f -- "${file_iq2mc_prefix}".*
  elif [[ ! -s "${iq2mc_work_dir}/iq2mc.mcmctree.ctl" || ! -s "${iq2mc_work_dir}/iq2mc.mcmctree.hessian" || ! -s "${iq2mc_work_dir}/iq2mc.rooted.nwk" || ! -s "${iq2mc_work_dir}/iq2mc.dummy.phy" ]]; then
    echo "Error: IQ2MC step 2 did not generate all expected files."
  else
    scale_mcmctree_ctl_rootage_file "${iq2mc_work_dir}/iq2mc.mcmctree.ctl" "${file_iq2mc_ctl}" "${mcmctree_time_scale_factor}" "up"
    cp_out "${iq2mc_work_dir}/iq2mc.mcmctree.hessian" "${file_iq2mc_hessian}"
    cp_out "${iq2mc_work_dir}/iq2mc.dummy.phy" "${file_iq2mc_dummy_phy}"
    scale_mcmctree_calibrations_file "${iq2mc_work_dir}/iq2mc.rooted.nwk" "${file_iq2mc_rooted_tree}" "${mcmctree_time_scale_factor}" "up"
  fi
  if [[ ! -s "${file_iq2mc_ctl}" || ! -s "${file_iq2mc_hessian}" || ! -s "${file_iq2mc_rooted_tree}" || ! -s "${file_iq2mc_dummy_phy}" ]]; then
    rm -f -- "${file_iq2mc_prefix}".*
  fi
  rm -f -- "./tmp.iq2mc.concat.cds.fasta"
  cd "${dir_tmp}" || exit 1
  if [[ "${GG_KEEP_MCMCTREE_RAW_DEBUG:-0}" == "1" ]]; then
    echo "Keeping internal scaled IQ2MC debug directory until tmp cleanup: ${iq2mc_work_dir}"
    echo "Set delete_tmp_dir=0 to preserve it after the workflow."
  else
    rm -rf -- "${iq2mc_work_dir}"
  fi
  gg_artifact_record "${iq2mc_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="IQ2MC step 3 (MCMCtree dating run)"
mcmctree_parallel_jobs_effective="${mcmc_parallel_jobs:-4}"
mcmctree_max_generations="${mcmc_max_generations:-auto}"
mcmctree_burnin_percentages="${mcmc_burnin_percentages:-}"
if [[ "${mcmctree_max_generations}" != "auto" && ! "${mcmctree_max_generations}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Invalid mcmc_max_generations; expected auto or a positive integer." >&2
  exit 2
fi
if [[ ! "${mcmctree_parallel_jobs_effective}" =~ ^[1-9][0-9]{0,9}$ ]] || (( mcmctree_parallel_jobs_effective > 2147483647 )); then
  echo "Invalid mcmc_parallel_jobs; expected a positive integer worker budget." >&2
  exit 2
fi
if [[ ! "${mcmc_seed:-1729}" =~ ^[1-9][0-9]{0,9}$ ]] || (( ${mcmc_seed:-1729} < 1 || ${mcmc_seed:-1729} > 2147483642 )); then
  echo "Invalid mcmc_seed; expected an integer from 1 to 2147483642." >&2
  exit 2
fi
if [[ "${GG_TASK_CPUS:-}" =~ ^[1-9][0-9]*$ ]] && (( mcmctree_parallel_jobs_effective > GG_TASK_CPUS )); then
  mcmctree_parallel_jobs_effective=${GG_TASK_CPUS}
fi
disable_if_no_input_file "run_mcmctree2" "${file_iq2mc_ctl}" "${file_iq2mc_hessian}" "${file_iq2mc_rooted_tree}" "${file_iq2mc_dummy_phy}"
# Check the dependency before classifying cached artifacts or rebuilding them.
if [[ ${run_mcmctree2} -eq 1 || -e "${file_mcmctree_figtree_tre}" || -e "${file_mcmctree_raw_output}" ]]; then
  nwkit_validate_help=$(nwkit validate --help 2>/dev/null) || nwkit_validate_help=""
  if [[ "${nwkit_validate_help}" != *"--require-all-lengths"* ]] || ! nwkit convert --help >/dev/null 2>&1; then
    echo "Error: MCMCtree processing requires NWKIT convert and validate --require-all-lengths. Rebuild the GeneGalleon container with current NWKIT sources." >&2
    exit 1
  fi
fi
mcmctree_needs_update=0
mcmctree_cached_tree_contract_invalid=0
for mcmctree_cached_tree in "${file_mcmctree_figtree_tre}" "${file_mcmctree_raw_output}"; do
  if [[ -e "${mcmctree_cached_tree}" ]] && ! validate_mcmctree_figtree "${mcmctree_cached_tree}" >/dev/null 2>&1; then
    echo "Cached MCMCtree output contains no FigTree Newick tree: ${mcmctree_cached_tree}" >&2
    mcmctree_cached_tree_contract_invalid=1
  fi
done
if [[ ${mcmctree_cached_tree_contract_invalid} -eq 1 ]]; then
  case "${artifact_stale_policy:-stop}" in
    rebuild)
      echo "Regenerating only the invalid MCMCtree stage and its dependent outputs because artifact_stale_policy=rebuild."
      ;;
    stop|reuse)
      echo "Invalid cached MCMCtree output cannot be reused. No artifact files were modified." >&2
      echo "Set artifact_stale_policy=rebuild to regenerate the MCMCtree stage from its verified inputs." >&2
      exit 3
      ;;
    *)
      echo "Invalid artifact_stale_policy=${artifact_stale_policy:-}; expected stop, reuse, or rebuild." >&2
      exit 2
      ;;
  esac
fi
gg_artifact_contract_init mcmctree_provenance_args "species_tree_mcmctree" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.mcmctree.json"
mcmctree_provenance_args+=(
  --input "control=${file_iq2mc_ctl}"
  --input "hessian=${file_iq2mc_hessian}"
  --input "rooted_tree=${file_iq2mc_rooted_tree}"
  --input "dummy_alignment=${file_iq2mc_dummy_phy}"
  --output "figtree=${file_mcmctree_figtree_tre}"
  --output "public_raw_summary=${file_mcmctree_raw_output}"
  --parameter "print=1"
  --parameter "time_scale=automatic_safe_iq2mc_unit"
  --parameter "tree_serialization=nwkit_convert_nexus_v1"
  --parameter "chains=4"
  --parameter "seed=${mcmc_seed:-1729}"
  --parameter "diagnostics=rank_rhat_1.01_bulk_tail_400_warn"
  --parameter "chain_runner=nwkit_adaptive_mcmctree_v1"
  --parameter "max_generations=${mcmctree_max_generations}"
)
if [[ -n "${mcmctree_burnin_percentages}" ]]; then
  mcmctree_provenance_args+=(--parameter "burnin_percentages=${mcmctree_burnin_percentages}")
fi
mcmctree_executable=$(command -v mcmctree || true)
if [[ -n "${mcmctree_executable}" ]]; then
  gg_artifact_add_input_if_present mcmctree_provenance_args executable "$(realpath "${mcmctree_executable}")"
fi
# Only public-unit artifacts are recovery sources. Never use the internal
# scaled working directory, or overwrite a present (possibly corrupt) output.
mcmctree_recovery_dir=""
if [[ ${mcmctree_cached_tree_contract_invalid} -eq 0 ]]; then
  if [[ -s "${file_mcmctree_raw_output}" ]]; then
    mcmctree_recovery_dir=$(mktemp -d "${dir_tmp%/}/mcmctree-recovery.XXXXXX")
    if ! extract_scaled_mcmctree_figtree "${file_mcmctree_raw_output}" "${mcmctree_recovery_dir}/FigTree.tre" 1; then
      rm -rf -- "${mcmctree_recovery_dir}"
      exit 1
    fi
    mcmctree_provenance_args+=(--recover-output "figtree=${mcmctree_recovery_dir}/FigTree.tre")
  elif [[ ! -e "${file_mcmctree_raw_output}" && ! -L "${file_mcmctree_raw_output}" && -s "${file_mcmctree_figtree_tre}" && ! -e "${genome_evolution_provenance_dir}/species_tree.mcmctree.json" ]]; then
    mcmctree_recovery_dir=$(mktemp -d "${dir_tmp%/}/mcmctree-recovery.XXXXXX")
    {
      echo "GeneGalleon recovered this public summary from the existing FigTree artifact."
      echo "Historical execution parameters and raw MCMCTree output are unknown."
      cat "${file_mcmctree_figtree_tre}"
    } > "${mcmctree_recovery_dir}/summary.out"
    mcmctree_provenance_args+=(--recover-output "public_raw_summary=${mcmctree_recovery_dir}/summary.out")
  fi
fi
mcmctree_prepare_status=0
gg_artifact_prepare_stage mcmctree_needs_update run_mcmctree2 "${mcmctree_provenance_args[@]}" || mcmctree_prepare_status=$?
if [[ -n "${mcmctree_recovery_dir}" ]]; then
  rm -rf -- "${mcmctree_recovery_dir}"
fi
[[ ${mcmctree_prepare_status} -eq 0 ]] || exit "${mcmctree_prepare_status}"
if [[ ${mcmctree_cached_tree_contract_invalid} -eq 1 ]]; then
  mcmctree_needs_update=1
  run_mcmctree2=1
fi
if [[ ${mcmctree_needs_update} -eq 1 && ${run_mcmctree2} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_dir "${dir_mcmctree2}"

  # Keep prior run evidence and completed chains across rebuilds/interruption.
  mcmctree_time_scale_factor=$(resolve_mcmctree_time_scale_factor)
  cd "${dir_mcmctree2}" || exit 1
  cp_out "${file_iq2mc_ctl}" ./
  cp_out "${file_iq2mc_hessian}" ./
  cp_out "${file_iq2mc_rooted_tree}" ./
  cp_out "${file_iq2mc_dummy_phy}" ./

  mcmctree_work_dir=$(mktemp -d "${dir_tmp}/tmp.mcmctree.work.XXXXXX")
  scale_mcmctree_ctl_rootage_file "${file_iq2mc_ctl}" "${mcmctree_work_dir}/$(basename "${file_iq2mc_ctl}")" "${mcmctree_time_scale_factor}" "down"
  cp_out "${file_iq2mc_hessian}" "${mcmctree_work_dir}/"
  cp_out "${file_iq2mc_dummy_phy}" "${mcmctree_work_dir}/"
  scale_mcmctree_calibrations_file "${file_iq2mc_rooted_tree}" "${mcmctree_work_dir}/$(basename "${file_iq2mc_rooted_tree}")" "${mcmctree_time_scale_factor}" "down"
  cd "${mcmctree_work_dir}" || exit 1

  mcmctree_run_output="${mcmctree_work_dir}/nwkit"
  mcmctree_run_args=(
    --control "${mcmctree_work_dir}/$(basename "${file_iq2mc_ctl}")"
    --out-dir "${mcmctree_run_output}"
    --run-store "${dir_mcmctree2}/runs"
    --seed "${mcmc_seed:-1729}"
    --jobs "${mcmctree_parallel_jobs_effective}"
  )
  if [[ "${mcmctree_max_generations}" != "auto" ]]; then
    mcmctree_run_args+=(--max-generations "${mcmctree_max_generations}")
  fi
  if [[ -n "${mcmctree_burnin_percentages}" ]]; then
    mcmctree_run_args+=(--burnin-percentages "${mcmctree_burnin_percentages}")
  fi
  if ! nwkit mcmctree-run "${mcmctree_run_args[@]}"; then
    echo "Error: IQ2MC step 3 failed."
    exit 1
  elif extract_scaled_mcmctree_figtree "${mcmctree_run_output}/FigTree.tre" "${mcmctree_work_dir}/FigTree.tre" "${mcmctree_time_scale_factor}"; then
    validate_mcmctree_figtree "${mcmctree_work_dir}/FigTree.tre" || exit $?
    {
      echo "GeneGalleon ran MCMCTree in an internal scaled time unit."
      echo "Raw chains, executed controls and logs are retained in mcmctree_main/runs."
      echo "Convergence diagnostics are advisory; see mcmctree_main/convergence.json."
      echo "The FigTree block below is converted back to the original public time unit."
      cat "${mcmctree_work_dir}/FigTree.tre"
    } > "${mcmctree_work_dir}/public-summary.out"
    python "${gg_support_dir}/mcmctree_status.py" bind --tree "${mcmctree_work_dir}/FigTree.tre" \
      --status "${mcmctree_run_output}/convergence.json" --time-factor "${mcmctree_time_scale_factor}" || exit $?
    mv_out_bundle "${mcmctree_work_dir}/FigTree.tre" "${file_mcmctree_figtree_tre}" \
      "${mcmctree_work_dir}/public-summary.out" "${file_mcmctree_raw_output}" \
      "${mcmctree_run_output}/convergence.json" "${dir_mcmctree2}/convergence.json" || exit $?
  else
    echo "Error: Failed to extract an original-unit FigTree tree block from MCMCTree output."
    exit 1
  fi
  cd "${dir_tmp}" || exit 1
  if [[ "${GG_KEEP_MCMCTREE_RAW_DEBUG:-0}" == "1" ]]; then
    echo "Keeping internal scaled MCMCTree debug directory until tmp cleanup: ${mcmctree_work_dir}"
    echo "Set delete_tmp_dir=0 to preserve it after the workflow."
  else
    rm -rf -- "${mcmctree_work_dir}"
  fi
  gg_artifact_record "${mcmctree_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="MCMCtree calibration diagnostics"
if [[ "${run_mcmctree_calibration_diagnostics}" == "1" ]]; then
  gg_step_start "${task}"
  calibration_diagnostic_args=(
    --control "${file_iq2mc_ctl}"
    --tree "${file_iq2mc_rooted_tree}"
    --alignment "${file_iq2mc_dummy_phy}"
    --hessian "${file_iq2mc_hessian}"
    --outdir "${dir_species_tree}/mcmctree_calibration_diagnostics"
    --chains "${mcmctree_calibration_diagnostic_chains}"
    --seed "${mcmctree_calibration_diagnostic_seed}"
    --time-scale "$(resolve_mcmctree_time_scale_factor)"
  )
  if [[ -n "${mcmctree_calibration_manifest}" ]]; then
    calibration_diagnostic_args+=(--manifest "${mcmctree_calibration_manifest}")
  fi
  python "${gg_support_dir}/mcmctree_calibration_experiments.py" "${calibration_diagnostic_args[@]}" || exit $?
else
  gg_step_skip "${task}"
fi
if [[ -s "${file_mcmctree_figtree_tre}" ]]; then
  python "${gg_support_dir}/mcmctree_status.py" warn --tree "${file_mcmctree_figtree_tre}" --status "${dir_mcmctree2}/convergence.json"
fi

task="Convert tree format"
disable_if_no_input_file "run_convert_tree_format" "${file_mcmctree_figtree_tre}"
convert_tree_needs_update=0
gg_artifact_contract_init convert_tree_provenance_args "species_tree_convert_mcmctree" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.convert_mcmctree.json"
convert_tree_provenance_args+=(
  --input "figtree=${file_mcmctree_figtree_tre}"
  --output "dated_tree=${file_mcmctree_dated_nwk}"
  --output "dated_tree_summary=${file_dated_species_tree}"
  --output "tree_with_ci=${dir_mcmctree2}/mcmctree_95CI.nhx"
  --output "tree_without_ci=${dir_mcmctree2}/mcmctree_no95CI.nwk"
  --parameter "internal_node_labels=nwkit_levelorder_s1"
  --parameter "ci_serialization=nhx_age_ci_v1"
)
convert_tree_recovery_dir=""
if [[ -s "${file_mcmctree_dated_nwk}" ]]; then
  convert_tree_recovery_dir=$(mktemp -d "${dir_tmp%/}/mcmctree-conversion-recovery.XXXXXX")
  if [[ -s "${file_mcmctree_figtree_tre}" ]]; then
    if ! extract_mcmctree_conversion_inputs "${file_mcmctree_figtree_tre}" "${convert_tree_recovery_dir}"; then
      rm -rf -- "${convert_tree_recovery_dir}"
      exit 1
    fi
    convert_tree_provenance_args+=(
      --recover-output "tree_with_ci=${convert_tree_recovery_dir}/mcmctree_95CI.nhx"
      --recover-output "tree_without_ci=${convert_tree_recovery_dir}/mcmctree_no95CI.nwk"
    )
  fi
  convert_tree_provenance_args+=(--recover-output "dated_tree_summary=${file_mcmctree_dated_nwk}")
fi
convert_tree_prepare_status=0
gg_artifact_prepare_stage convert_tree_needs_update run_convert_tree_format "${convert_tree_provenance_args[@]}" || convert_tree_prepare_status=$?
if [[ -n "${convert_tree_recovery_dir}" ]]; then
  rm -rf -- "${convert_tree_recovery_dir}"
fi
[[ ${convert_tree_prepare_status} -eq 0 ]] || exit "${convert_tree_prepare_status}"
if [[ ${convert_tree_needs_update} -eq 1 && ${run_convert_tree_format} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_parent_dir "${file_mcmctree_dated_nwk}"

  extract_mcmctree_conversion_inputs "${file_mcmctree_figtree_tre}" "${dir_mcmctree2}" || exit $?

  if [[ -s "${dir_mcmctree2}/mcmctree_no95CI.nwk" ]]; then
    nwkit label --infile "${dir_mcmctree2}/mcmctree_no95CI.nwk" \
      --outfile "${file_mcmctree_dated_nwk}" --target intnode --prefix s --start 1 --force yes \
      --outformat 1 || exit $?
  else
    echo "Error: Missing mcmctree_no95CI.nwk. Skipping tree conversion."
  fi

  if [[ -s "${file_mcmctree_dated_nwk}" ]]; then
    echo "Copying converted dated tree to the canonical GeneGalleon summary: ${file_dated_species_tree}"
    cp_out "${file_mcmctree_dated_nwk}" "${file_dated_species_tree}"
    for mcmctree_status_target in "${file_mcmctree_dated_nwk}" "${file_dated_species_tree}"; do
      python "${gg_support_dir}/mcmctree_status.py" copy --tree "${file_mcmctree_figtree_tre}" \
        --status "${dir_mcmctree2}/convergence.json" --target "${mcmctree_status_target}" || exit $?
    done
  fi
  gg_artifact_record "${convert_tree_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

# Refresh advisory metadata even when unchanged tree bytes allow conversion reuse.
if [[ -s "${file_mcmctree_figtree_tre}" ]]; then
  for mcmctree_status_target in "${file_mcmctree_dated_nwk}" "${file_dated_species_tree}"; do
    if [[ -s "${mcmctree_status_target}" ]]; then
      python "${gg_support_dir}/mcmctree_status.py" copy --cached --tree "${file_mcmctree_figtree_tre}" \
        --status "${dir_mcmctree2}/convergence.json" --target "${mcmctree_status_target}" || exit $?
    fi
  done
fi

task="Dated species tree plotting"
dated_tree_plot_input="${dir_mcmctree2}/mcmctree_95CI.nhx"
if [[ ! -s "${dated_tree_plot_input}" ]]; then
  dated_tree_plot_input="${file_mcmctree_dated_nwk}"
fi
disable_if_no_input_file "run_plot_mcmctreer" "${dated_tree_plot_input}"
dated_tree_plot_needs_update=0
gg_artifact_contract_init dated_tree_plot_provenance_args "species_tree_dated_plot" "all_buscos" "${genome_evolution_provenance_dir}/species_tree.dated_plot.json"
dated_tree_plot_provenance_args+=(
  --input "dated_tree=${dated_tree_plot_input}"
  --input "adapter=${gg_support_dir}/plot_dated_tree.py"
  --input "presentation=${gg_support_dir}/dated_tree_presentation.py"
  --input "geological_periods=${gg_support_dir}/geological_periods.tsv"
  --parameter "engine=genegalleon_dated_tree_presentation"
  --parameter "geological_background=period"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --parameter "branch_length_unit=Ma"
  --output "plot=${file_plot_mcmctree_pdf}"
)
if [[ -s "${file_dated_species_tree}" ]]; then
  dated_tree_plot_provenance_args+=(--output "summary_plot=${file_dated_species_tree_pdf}")
fi
gg_artifact_prepare_stage dated_tree_plot_needs_update run_plot_mcmctreer "${dated_tree_plot_provenance_args[@]}" "${frozen_species_tree_plot_args[@]}" || exit $?
if [[ ${dated_tree_plot_needs_update} -eq 1 && ${run_plot_mcmctreer} -eq 1 ]]; then
  gg_step_start "${task}"

  python "${gg_support_dir}/plot_dated_tree.py" \
    --infile "${dated_tree_plot_input}" \
    --outfile "tmp.plot_mcmctreer.pdf" \
    --geological-background period || exit $?
  dated_tree_plot_publish_args=("tmp.plot_mcmctreer.pdf" "${file_plot_mcmctree_pdf}")
  if [[ -s "${file_dated_species_tree}" ]]; then
    cp -- "tmp.plot_mcmctreer.pdf" "tmp.dated_species_tree.summary.pdf" || exit $?
    dated_tree_plot_publish_args+=("tmp.dated_species_tree.summary.pdf" "${file_dated_species_tree_pdf}")
  fi
  mv_out_bundle "${dated_tree_plot_publish_args[@]}" || exit $?
  gg_artifact_record "${dated_tree_plot_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

# Species taxonomy uses the current input set and preserves completed output on failure.
if [[ ${run_species_taxonomy} -eq 1 ]]; then
  ensure_ete_taxonomy_db "${gg_workspace_dir}" || exit 1
  python "${gg_support_dir}/species_taxonomy.py" \
    --workspace "${gg_workspace_dir}" \
    --species-tree "${taxonomy_species_tree}" \
    --ranks "${taxonomy_ranks}" \
    --plot-clades "${taxonomy_plot_clades}" \
    --taxid-map "${taxonomy_taxid_map}" \
    --taxid-override "${taxonomy_taxid_override}" \
    --species-dir "$(effective_species_input_source_dir_path)" || exit $?
fi

remove_empty_subdirs "${dir_species_tree}"
if [[ ${delete_tmp_dir} -eq 1 ]]; then
  if [[ -d "${dir_tmp}" ]]; then
    echo "Removing tmp directory: ${dir_tmp}"
    rm -rf -- "${dir_tmp}"
  fi
fi

if [[ "${genome_evolution_mode}" == "species_tree" ]]; then
  echo "Species-tree stages finished; orthogroup and genome-evolution stages were not requested."
  exit 0
fi

# Orthogroup inference

# One project-local native producer/conversion fence; no cross-project lock.
if [[ ${run_orthofinder} -eq 1 || "${genome_evolution_mode}" == "orthogroups" ]]; then
  orthofinder_storage_lock_acquire || exit $?
fi

if [[ "${genome_evolution_mode}" == "orthogroups" ]]; then
  artifact_stale_policy="${orthogroup_requested_stale_policy}"
  artifact_legacy_policy="${orthogroup_requested_legacy_policy}"
  refresh_dir_for_shared_protein_input_signature "${dir_orthofinder}" "orthofinder" "${shared_protein_input_signature}" || exit $?
fi





ensure_dir "${dir_tmp}"
cd "${dir_tmp}" || exit 1
# shellcheck shell=bash
# Sourced by gg_genome_evolution_core.sh.

task="OrthoFinder"
orthofinder_needs_update=0
gg_artifact_contract_init orthofinder_provenance_args "orthofinder" "all_species" "${genome_evolution_provenance_dir}/orthofinder.json"
if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
  orthofinder_provenance_args+=(--input "species_sequences=${dir_sp_protein_input}")
else
  orthofinder_provenance_args+=(--input "species_sequences=${dir_sp_cds}")
  gg_artifact_add_input_if_present orthofinder_provenance_args "species_genetic_code" "${file_species_genetic_code}"
fi
if [[ -s "${dir_species_tree_summary}/dated_species_tree.nwk" ]]; then
  orthofinder_provenance_args+=(--input "species_tree=${dir_species_tree_summary}/dated_species_tree.nwk")
elif [[ -s "${dir_species_tree_summary}/undated_species_tree.nwk" ]]; then
  orthofinder_provenance_args+=(--input "species_tree=${dir_species_tree_summary}/undated_species_tree.nwk")
fi
gg_artifact_add_input_if_present orthofinder_provenance_args "busco_short_summaries" "${dir_species_busco_short}"
orthofinder_executable=$(command -v -- "${orthofinder_binary}" || true)
gg_artifact_add_input_if_present orthofinder_provenance_args "orthofinder_executable" "${orthofinder_executable}"
if [[ -n "${orthofinder_source_manifest}" ]]; then
  if [[ ! -s "${orthofinder_source_manifest}" ]]; then
    echo "Missing OrthoFinder source manifest: ${orthofinder_source_manifest}" >&2
    exit 1
  fi
  orthofinder_provenance_args+=(--input "orthofinder_source_manifest=${orthofinder_source_manifest}")
fi
orthofinder_provenance_args+=(
  --output "orthogroups=${dir_orthofinder_og}"
  --output "root_hog_equivalent=${dir_orthofinder_hog2og}"
  --output "completion_marker=${file_orthofinder_done_marker}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "msa_method=msa"
  --parameter "search_method=diamond"
  --parameter "orthofinder_binary=${orthofinder_binary}"
  --parameter "max_core_species=${max_orthofinder_core_species}"
  --parameter "core_filters=${orthofinder_core_filters}"
  --parameter "core_rank=${orthofinder_core_rank}"
  --parameter "core_method=${orthofinder_core_method}"
)
gg_artifact_prepare_stage orthofinder_needs_update run_orthofinder "${orthofinder_provenance_args[@]}" || exit $?
if [[ ${orthofinder_needs_update} -eq 1 && ${run_orthofinder} -eq 1 ]]; then
  orthofinder_public_dir="${dir_orthofinder}"
  orthofinder_stage_parent=$(mktemp -d "${dir_tmp}/orthofinder.publish.XXXXXX")
  dir_orthofinder="${orthofinder_stage_parent}/orthofinder"
  dir_orthofinder_og="${dir_orthofinder}/Orthogroups"
  dir_orthofinder_hog2og="${dir_orthofinder}/hog2og"
  file_orthofinder_done_marker="${dir_orthofinder_hog2og}/README.txt"
  file_orthofinder_core_candidates="${dir_orthofinder}/orthofinder_core_species.candidates.tsv"
  file_orthofinder_core_selected="${dir_orthofinder}/orthofinder_core_species.selected.tsv"
  file_orthofinder_core_selected_list="${dir_orthofinder}/orthofinder_core_species.selected_files.txt"
  file_orthofinder_core_species_tree="${dir_orthofinder}/species_tree_core.nwk"
  dir_sp_protein_orthofinder="${dir_sp_protein}_orthofinder"
  gg_step_start "${task}"
  prepare_species_protein_tmp
  prepare_species_protein_orthofinder_dir "${dir_sp_protein}" "${dir_sp_protein_orthofinder}"
  ensure_dir "${dir_orthofinder}"
  ensure_dir "${dir_orthofinder_hog2og}"

  if [[ "${orthofinder_algorithm_threads}" == "auto" ]]; then
    orthofinder_algorithm_threads=$((GG_TASK_CPUS / 8))
    [[ ${orthofinder_algorithm_threads} -lt 1 ]] && orthofinder_algorithm_threads=1
  elif [[ ! "${orthofinder_algorithm_threads}" =~ ^[0-9]+$ || ${orthofinder_algorithm_threads} -lt 1 ]]; then
    echo "Invalid orthofinder_algorithm_threads=${orthofinder_algorithm_threads}; expected auto or a positive integer." >&2
    exit 1
  fi
  if [[ ${orthofinder_algorithm_threads} -gt ${GG_TASK_CPUS} ]]; then
    echo "Capping orthofinder_algorithm_threads=${orthofinder_algorithm_threads} at GG_TASK_CPUS=${GG_TASK_CPUS}."
    orthofinder_algorithm_threads=${GG_TASK_CPUS}
  fi
  orthofinder_memory_cap=$(gg_memory_parallel_job_cap "${GG_MEM_TOOL_GB}" "${orthofinder_memory_gb_per_thread}") || exit 2
  if [[ ${orthofinder_algorithm_threads} -gt ${orthofinder_memory_cap} ]]; then
    echo "Capping OrthoFinder analysis threads at ${orthofinder_memory_cap} for ${GG_MEM_TOOL_GB}G tool memory."
    orthofinder_algorithm_threads=${orthofinder_memory_cap}
  fi
  param_species_tree=()
  species_tree=""
  if [[ -s "${dir_species_tree_summary}/dated_species_tree.nwk" ]]; then
    species_tree="${dir_species_tree_summary}/dated_species_tree.nwk"
  elif [[ -s "${dir_species_tree_summary}/undated_species_tree.nwk" ]]; then
    species_tree="${dir_species_tree_summary}/undated_species_tree.nwk"
  fi
  if [[ -n "${species_tree}" && -s "${species_tree}" ]]; then
    echo "OrthoFinder will use the species tree: ${species_tree}"
    param_species_tree=(-s "${species_tree}")
  elif [[ ${species_tree_requested_for_orthofinder} -eq 1 ]]; then
    echo "Refusing to run OrthoFinder without a species tree."
    echo "Species-tree generation was requested, but no summary tree is available."
    echo "Expected one of:"
    echo "  ${dir_species_tree_summary}/dated_species_tree.nwk"
    echo "  ${dir_species_tree_summary}/undated_species_tree.nwk"
    echo "Please check the species-tree stage logs or disable species-tree generation flags intentionally before running OrthoFinder without a species tree."
    exit 1
  else
    echo "No species tree summary was found. Species-tree generation flags are disabled, so OrthoFinder will run without species tree constraints."
  fi
  echo "OrthoFinder will use ${GG_TASK_CPUS} threads for diamond search."
  echo "OrthoFinder will use ${orthofinder_algorithm_threads} threads for the OrthoFinder algorithm."

  protein_files=()
  mapfile -t protein_files < <(find "${dir_sp_protein_orthofinder}" -maxdepth 1 -type f ! -name '.*' \( -name "*.fa" -o -name "*.fa.gz" -o -name "*.fas" -o -name "*.fas.gz" -o -name "*.fasta" -o -name "*.fasta.gz" -o -name "*.fna" -o -name "*.fna.gz" \) | sort)
  num_sp=${#protein_files[@]}
  if [[ ${num_sp} -eq 0 ]]; then
    echo "No protein FASTA files were found in: ${dir_sp_protein_orthofinder}. Exiting."
    exit 1
  fi
  if [[ ${#param_species_tree[@]} -gt 0 ]]; then
    species_ids=()
    for protein_file in "${protein_files[@]}"; do
      species_base=$(basename "${protein_file}")
      species_base=${species_base%.gz}
      species_base=${species_base%.*}
      species_ids+=("${species_base}")
    done
    orthofinder_species_tree="${dir_orthofinder}/species_tree_inputs.nwk"
    if ! python - "${species_tree}" "${orthofinder_species_tree}" "${species_label_parser}" "${species_label_regex}" "${species_label_map_tsv}" "${species_ids[@]}" << 'PY'
import hashlib
import io
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from Bio import Phylo
from nwkit.species_parser import get_species_parser

tree_file = sys.argv[1]
output_tree = Path(sys.argv[2])
species_parser_name = sys.argv[3]
species_regex = sys.argv[4] or None
species_map_tsv = sys.argv[5] or None
protein_species = sys.argv[6:]


def fail(message):
    print("OrthoFinder species-tree validation failed: {}".format(message), file=sys.stderr)
    raise SystemExit(1)


try:
    parser = get_species_parser(
        species_parser=species_parser_name,
        species_regex=species_regex,
        species_map_tsv=species_map_tsv,
    )
except Exception as exc:
    fail("could not initialize the configured species parser: {}".format(exc))


def parse_records(raw_labels, source_name):
    records = []
    seen_raw = set()
    for raw_label in raw_labels:
        raw_label = str(raw_label or "").strip()
        if raw_label == "":
            fail("{} contains an empty label".format(source_name))
        if raw_label in seen_raw:
            fail("{} contains a duplicate raw label: {}".format(source_name, raw_label))
        seen_raw.add(raw_label)
        try:
            parsed = parser.parse(raw_label)
        except Exception as exc:
            fail("could not parse {} label {}: {}".format(source_name, raw_label, exc))
        species_label = str(parsed.species_label or "").strip()
        taxonomy_query = str(parsed.taxonomy_query or "").strip()
        if species_label == "":
            fail("the configured species parser returned no species label for {}: {}".format(source_name, raw_label))
        records.append((raw_label, species_label, taxonomy_query))
    return records


try:
    source_bytes = Path(tree_file).read_bytes()
    source_text = source_bytes.decode("utf-8")
    tree = Phylo.read(io.StringIO(source_text), "newick")
except Exception as exc:
    fail("could not parse species tree {}: {}".format(tree_file, exc))
tree_leaves = [terminal.name for terminal in tree.get_terminals()]
if not tree_leaves:
    fail("species tree contains no leaves")

protein_records = parse_records(protein_species, "protein inputs")
tree_records = parse_records(tree_leaves, "species tree")


def index_by_species_label(records, source_name):
    indexed = defaultdict(list)
    for record in records:
        indexed[record[1]].append(record)
    collisions = {label: rows for label, rows in indexed.items() if len(rows) > 1}
    if collisions:
        details = "; ".join(
            "{} <- {}".format(label, ", ".join(row[0] for row in rows))
            for label, rows in sorted(collisions.items())
        )
        fail("{} has non-unique parsed species labels: {}".format(source_name, details))
    return {label: rows[0] for label, rows in indexed.items()}


protein_by_label = index_by_species_label(protein_records, "protein inputs")
tree_by_label = index_by_species_label(tree_records, "species tree")
exact_labels = set(protein_by_label).intersection(tree_by_label)
protein_unmatched = [record for label, record in protein_by_label.items() if label not in exact_labels]
tree_unmatched = [record for label, record in tree_by_label.items() if label not in exact_labels]


def index_unmatched_by_taxonomy_query(records, source_name):
    indexed = defaultdict(list)
    for record in records:
        taxonomy_query = record[2]
        if taxonomy_query == "":
            fail("{} label {} has no taxonomy query for safe fallback matching".format(source_name, record[0]))
        indexed[taxonomy_query].append(record)
    collisions = {query: rows for query, rows in indexed.items() if len(rows) > 1}
    if collisions:
        details = "; ".join(
            "{} <- {}".format(query, ", ".join(row[0] for row in rows))
            for query, rows in sorted(collisions.items())
        )
        fail("{} has ambiguous unmatched taxonomy queries: {}".format(source_name, details))
    return {query: rows[0] for query, rows in indexed.items()}


protein_by_query = index_unmatched_by_taxonomy_query(protein_unmatched, "protein inputs")
tree_by_query = index_unmatched_by_taxonomy_query(tree_unmatched, "species tree")
missing_queries = sorted(set(protein_by_query).difference(tree_by_query))
unexpected_queries = sorted(set(tree_by_query).difference(protein_by_query))
if missing_queries or unexpected_queries:
    messages = []
    if missing_queries:
        messages.append("tree is missing parsed protein taxa: {}".format(", ".join(missing_queries)))
    if unexpected_queries:
        messages.append("tree has unmatched parsed taxa: {}".format(", ".join(unexpected_queries)))
    fail("; ".join(messages))

matched_count = len(exact_labels) + len(protein_by_query)
if matched_count != len(protein_records) or matched_count != len(tree_records):
    fail("species mapping is not one-to-one")
raw_mapping = {tree_by_label[label][0]: protein_by_label[label][0] for label in exact_labels}
raw_mapping.update({tree_by_query[query][0]: protein_by_query[query][0] for query in protein_by_query})
# OrthoFinder and core-species selection consume raw FASTA basenames, not
# NWKit taxonomy queries. Adapt only this staged copy, retaining the source
# tree and a hash-bound record of the existing validated correspondence.
# Replace terminal-label tokens only: a Newick reserialization can introduce
# absent zero-length branches or round lengths/supports. Keep all other bytes.
tokens = re.finditer(r"'(?:[^']|'')*'|\[(?:\\.|[^\]])*\]|[(),:;]|[^\s'()[\],:;]+|\s+", source_text)
parts, seen, end, expect_leaf = [], set(), 0, True
for match in tokens:
    if match.start() != end:
        fail("unsupported Newick token in species tree")
    token = match.group()
    end = match.end()
    if token.isspace() or token.startswith("["):
        pass
    elif token in ("(", ","):
        expect_leaf = True
    elif token in (")", ":", ";"):
        expect_leaf = False
    elif expect_leaf:
        label = token[1:-1].replace("''", "'") if token.startswith("'") else token
        if label not in raw_mapping or label in seen:
            fail("terminal token does not match the validated species mapping")
        seen.add(label)
        replacement = raw_mapping[label]
        if replacement != label:
            token = replacement if re.fullmatch(r"[^\s'()[\],:;]+", replacement) else "'" + replacement.replace("'", "''") + "'"
        expect_leaf = False
    parts.append(token)
if end != len(source_text) or seen != set(raw_mapping):
    fail("species-tree terminal token mapping is incomplete")
adapted_text = "".join(parts)
adapted_tree = Phylo.read(io.StringIO(adapted_text), "newick")
def structure(clade, rename=False):
    return (raw_mapping[clade.name] if rename and clade.is_terminal() else clade.name,
            clade.branch_length, clade.confidence, clade.comment,
            tuple(structure(child, rename) for child in clade.clades))
if structure(tree.root, True) != structure(adapted_tree.root):
    fail("species-tree adaptation changed more than terminal labels")
output_tree.write_bytes(adapted_text.encode("utf-8"))
output_tree.with_suffix(".mapping.json").write_text(json.dumps({
    "schema_version": 1,
    "source_sha256": hashlib.sha256(source_bytes).hexdigest(),
    "output_sha256": hashlib.sha256(output_tree.read_bytes()).hexdigest(),
    "tree_to_protein_labels": dict(sorted(raw_mapping.items())),
}, indent=2, sort_keys=True) + "\n", encoding="utf-8")
print("Validated one-to-one OrthoFinder species-tree mapping for {} species.".format(matched_count))
PY
    then
      echo "Refusing to run OrthoFinder without species tree constraints because a species tree was found but does not match the current OrthoFinder species set."
      echo "Please regenerate workspace/output/species_tree, update the species inputs, or provide an unambiguous species-label map for the current inputs."
      exit 1
    fi
    species_tree="${orthofinder_species_tree}"
    param_species_tree=(-s "${species_tree}")
  fi
  if [[ ${num_sp} -gt ${max_orthofinder_core_species} ]]; then
    echo "The number of species (${num_sp}) is greater than the maximum number of core species (${max_orthofinder_core_species}) for OrthoFinder."
    echo "OrthoFinder will be run for 2 rounds (using --assign): For details, see https://github.com/davidemms/OrthoFinder"
    echo "OrthoFinder core-species filters: ${orthofinder_core_filters}"
    echo "OrthoFinder core-species rank keys: ${orthofinder_core_rank}"
    echo "OrthoFinder core-species sampling method: ${orthofinder_core_method}"

    species_cds_core=()
    select_orthofinder_core_args=(
      --protein-dir "${dir_sp_protein_orthofinder}"
      --busco-short-dir "${dir_species_busco_short}"
      --max-core-species "${max_orthofinder_core_species}"
      --filters "${orthofinder_core_filters}"
      --rank "${orthofinder_core_rank}"
      --method "${orthofinder_core_method}"
      --candidates-table "${file_orthofinder_core_candidates}"
      --selected-table "${file_orthofinder_core_selected}"
      --selected-list "${file_orthofinder_core_selected_list}"
      --core-tree "${file_orthofinder_core_species_tree}"
    )
    if [[ ${#param_species_tree[@]} -gt 0 ]]; then
      select_orthofinder_core_args+=(--species-tree "${species_tree}")
    fi
    if ! python "${gg_support_dir}/select_orthofinder_core_species.py" "${select_orthofinder_core_args[@]}"; then
      echo "Failed to select OrthoFinder core species. Exiting."
      exit 1
    fi
    mapfile -t species_cds_core < "${file_orthofinder_core_selected_list}"
    printf 'Core CDS files: %s\n' "${species_cds_core[*]}"
    if [[ ${#species_cds_core[@]} -eq 0 ]]; then
      echo "No OrthoFinder core species were selected. Exiting."
      exit 1
    fi
    if [[ -e "${dir_sp_protein}_core" ]]; then
      rm -rf -- "${dir_sp_protein}_core"
    fi
    mkdir -p "${dir_sp_protein}_core"
    for sp_cds_core in "${species_cds_core[@]}"; do
      cp_out "${dir_sp_protein_orthofinder}"/"${sp_cds_core}" "${dir_sp_protein}"_core
    done

    species_cds_additional=()
    mapfile -t species_cds_additional < <(comm -23 <(printf "%s\n" "${protein_files[@]##*/}" | sort) <(printf "%s\n" "${species_cds_core[@]}" | sort))
    printf 'Additional CDS files: %s\n' "${species_cds_additional[*]}"
    if [[ -e "${dir_sp_protein}_additional" ]]; then
      rm -rf -- "${dir_sp_protein}_additional"
    fi
    mkdir -p "${dir_sp_protein}_additional"
    for sp_cds_additional in "${species_cds_additional[@]}"; do
      cp_out "${dir_sp_protein_orthofinder}"/"${sp_cds_additional}" "${dir_sp_protein}"_additional
    done

    if [[ -e "${dir_orthofinder}"/core ]]; then
      rm -rf -- "${dir_orthofinder}/core"
    fi

    orthofinder_core_species_tree_args=()
    if [[ ${#param_species_tree[@]} -gt 0 ]]; then
      if [[ ! -s "${file_orthofinder_core_species_tree}" ]]; then
        echo "Core-species tree was not created: ${file_orthofinder_core_species_tree}"
        exit 1
      fi
      orthofinder_core_species_tree_args=(-s "${file_orthofinder_core_species_tree}")
    fi

    if "${orthofinder_binary}" \
      -t "${GG_TASK_CPUS}" \
      -a "${orthofinder_algorithm_threads}" \
      -M "msa" \
      -S "diamond" \
      -f "${dir_sp_protein}_core" \
      -n "core" \
      -o "${dir_orthofinder}/core" \
      "${orthofinder_core_species_tree_args[@]}"; then
      orthofinder_core_exit_code=0
    else
      orthofinder_core_exit_code=$?
    fi

    if [[ ${orthofinder_core_exit_code} -ne 0 ]]; then
      echo "OrthoFinder failed in the core-species run. Exiting."
      exit 1
    fi
    validate_orthofinder_run_completion "${dir_orthofinder}/core/Results_core" || exit $?
    shopt -s nullglob
    orthofinder_core_clusters=("${dir_orthofinder}"/core/Results_core/WorkingDirectory/clusters_OrthoFinder*id_pairs.txt)
    shopt -u nullglob
    if [[ ${#orthofinder_core_clusters[@]} -ne 1 || ! -s "${orthofinder_core_clusters[0]:-}" ]]; then
      echo "OrthoFinder core run did not publish its required cluster-pairs file. Exiting." >&2
      exit 1
    fi

    if "${orthofinder_binary}" \
      -t "${GG_TASK_CPUS}" \
      -a "${orthofinder_algorithm_threads}" \
      -M "msa" \
      -S "diamond" \
      -n "all" \
      --core "${dir_orthofinder}/core/Results_core" \
      --assign "${dir_sp_protein}_additional" \
      "${param_species_tree[@]}"; then
      orthofinder_main_exit_code=0
    else
      orthofinder_main_exit_code=$?
    fi

    if [[ ${orthofinder_main_exit_code} -ne 0 ]]; then
      echo "OrthoFinder failed in the all-species run. Exiting."
      exit 1
    fi
    validate_orthofinder_run_completion "${dir_orthofinder}/core/Results_all" || exit $?
    shopt -s nullglob
    orthofinder_all_outputs=("${dir_orthofinder}"/core/Results_all/*)
    orthofinder_core_outputs=("${dir_orthofinder}"/core/Results_core/*)
    shopt -u nullglob
    if [[ ${#orthofinder_all_outputs[@]} -eq 0 || ${#orthofinder_core_outputs[@]} -eq 0 ]]; then
      echo "OrthoFinder core/main output files were expected but not found after completion."
      exit 1
    fi
    orthofinder_publication_pairs=()
    for orthofinder_output in "${orthofinder_all_outputs[@]}"; do
      orthofinder_publication_pairs+=(
        "${orthofinder_output}"
        "${dir_orthofinder}/${orthofinder_output##*/}"
      )
    done
    for orthofinder_output in "${orthofinder_core_outputs[@]}"; do
      orthofinder_publication_pairs+=(
        "${orthofinder_output}"
        "${dir_orthofinder}/core/${orthofinder_output##*/}"
      )
    done
    mv_out_bundle "${orthofinder_publication_pairs[@]}"
    shopt -s nullglob
    orthofinder_result_dirs=("${dir_orthofinder}/core/Results_"*)
    shopt -u nullglob
    if [[ ${#orthofinder_result_dirs[@]} -gt 0 ]]; then
      rm -rf -- "${orthofinder_result_dirs[@]}"
    fi
  else
    echo "The number of species (${num_sp}) is less than or equal to the maximum number of core species (${max_orthofinder_core_species}) for OrthoFinder."
    echo "OrthoFinder will be run for 1 round."

    if "${orthofinder_binary}" \
      -t "${GG_TASK_CPUS}" \
      -a "${orthofinder_algorithm_threads}" \
      -M "msa" \
      -S "diamond" \
      -f "${dir_sp_protein_orthofinder}" \
      -n "main" \
      -o "${dir_orthofinder}/main" \
      "${param_species_tree[@]}"; then
      orthofinder_main_exit_code=0
    else
      orthofinder_main_exit_code=$?
    fi

    if [[ ${orthofinder_main_exit_code} -ne 0 ]]; then
      echo "OrthoFinder failed in the all-species run. Exiting."
      exit 1
    fi
    validate_orthofinder_run_completion "${dir_orthofinder}/main/Results_main" || exit $?
    shopt -s nullglob
    orthofinder_main_outputs=("${dir_orthofinder}"/main/Results_main/*)
    shopt -u nullglob
    if [[ ${#orthofinder_main_outputs[@]} -eq 0 ]]; then
      echo "OrthoFinder main output files were expected but not found after completion."
      exit 1
    fi
    orthofinder_publication_pairs=()
    for orthofinder_output in "${orthofinder_main_outputs[@]}"; do
      orthofinder_publication_pairs+=(
        "${orthofinder_output}"
        "${dir_orthofinder}/${orthofinder_output##*/}"
      )
    done
    mv_out_bundle "${orthofinder_publication_pairs[@]}"
    rm -rf -- "${dir_orthofinder}/main"
  fi

  orthofinder_version=$(detect_orthofinder_version)
  if [[ -n "${orthofinder_version}" ]]; then
    echo "Detected OrthoFinder version: ${orthofinder_version}"
  else
    echo "Could not detect OrthoFinder version from orthofinder -v."
  fi

  hog_table="${dir_orthofinder}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
  if orthofinder_supports_root_hog_equivalent "${orthofinder_version}"; then
    if ! copy_root_hog_equivalent_from_orthogroups "${dir_orthofinder}" "${dir_orthofinder_hog2og}" "${orthofinder_version}"; then
      if [[ -s "${hog_table}" ]]; then
        echo "Using detected N0.tsv because OrthoFinder v3.1+ Orthogroups.tsv files were incomplete: ${hog_table}"
        python "${gg_support_dir}/orthogroup_table_formatter.py" \
          --file_orthogroup_table "${hog_table}" \
          --dir_out "${dir_orthofinder_hog2og}" \
          --mode "hog2og"
      else
        echo "OrthoFinder failed output validation: neither v3.1+ Orthogroups.tsv nor root-level HOG table N0.tsv was available. Exiting."
        exit 1
      fi
    fi
  elif [[ -s "${hog_table}" ]]; then
    python "${gg_support_dir}/orthogroup_table_formatter.py" \
      --file_orthogroup_table "${hog_table}" \
      --dir_out "${dir_orthofinder_hog2og}" \
      --mode "hog2og"
  else
    hog_candidates=()
    mapfile -t hog_candidates < <(find "${dir_orthofinder}/Phylogenetic_Hierarchical_Orthogroups" -maxdepth 1 -type f -name 'N*.tsv' | sort -V)
    echo "OrthoFinder failed output validation: Required root-level HOG table was not found: ${hog_table}"
    echo "For OrthoFinder versions earlier than v3.1, genegalleon requires Phylogenetic_Hierarchical_Orthogroups/N0.tsv for whole-dataset HOG selection."
    if [[ ${#hog_candidates[@]} -gt 0 ]]; then
      echo "Other HOG tables were found, but they correspond to individual species-tree clades and will not be selected automatically:"
      printf '  %s\n' "${hog_candidates[@]}"
      printf '%s\n' 'Use OrthoFinder species-tree node labels to choose a clade-specific N*.tsv manually, upgrade to OrthoFinder v3.1-compatible root-HOG handling, or set orthogroup_table="OG" to use standard OrthoFinder orthogroups.'
    else
      echo "No N*.tsv HOG tables were found in ${dir_orthofinder}/Phylogenetic_Hierarchical_Orthogroups."
    fi
    exit 1
  fi
  mv_out_bundle "${dir_orthofinder}" "${orthofinder_public_dir}"
  rmdir -- "${orthofinder_stage_parent}" 2>/dev/null || true
  dir_orthofinder="${orthofinder_public_dir}"
  dir_orthofinder_og="${dir_orthofinder}/Orthogroups"
  dir_orthofinder_hog2og="${dir_orthofinder}/hog2og"
  file_orthofinder_done_marker="${dir_orthofinder_hog2og}/README.txt"
  file_orthofinder_core_candidates="${dir_orthofinder}/orthofinder_core_species.candidates.tsv"
  file_orthofinder_core_selected="${dir_orthofinder}/orthofinder_core_species.selected.tsv"
  file_orthofinder_core_selected_list="${dir_orthofinder}/orthofinder_core_species.selected_files.txt"
  file_orthofinder_core_species_tree="${dir_orthofinder}/species_tree_core.nwk"
  gg_artifact_record "${orthofinder_provenance_args[@]}" || exit $?
  orthofinder_output_directory_cleanup "${dir_orthofinder}/core" "${GG_TASK_CPUS}" || exit $?
  orthofinder_output_directory_cleanup "${dir_orthofinder}" "${GG_TASK_CPUS}" || exit $?
  echo "OrthoFinder finished successfully."
else
  # A previous process may have stopped after recording completion but before
  # removing all working data. Retry cleanup only for an enabled, audited stage.
  if [[ ${run_orthofinder} -eq 1 && ${orthofinder_needs_update} -eq 0 && -s "${file_orthofinder_done_marker}" ]]; then
    orthofinder_output_directory_cleanup "${dir_orthofinder}/core" "${GG_TASK_CPUS}" || exit $?
    orthofinder_output_directory_cleanup "${dir_orthofinder}" "${GG_TASK_CPUS}" || exit $?
  fi
  gg_step_skip "${task}"
fi

if [[ ${run_orthofinder} -eq 1 && -s "${file_orthofinder_done_marker}" ]]; then
  # The all-species result is published and audited; core --assign has finished.
  # Do not archive from EXIT cleanup or while native inference is still running.
  python "${gg_support_dir}/orthofinder_output_store.py" pack --root "${dir_orthofinder}" \
    --producer-lock-token "${orthofinder_storage_lock_token}" || exit $?
fi
orthofinder_storage_lock_release || exit $?

task="OMArk analysis of species-wise protein input files"
run_shared_species_omark_stage

task="Summarizing OMArk species quality results"
run_shared_omark_summary_stage

# Selection-only must audit frozen inference with stop policy before restoring
# rebuild solely for the selected-table producer below.
if [[ "${genome_evolution_mode}" == "orthogroup_selection" ]]; then
  artifact_stale_policy="${orthogroup_requested_stale_policy}"
  artifact_legacy_policy="${orthogroup_requested_legacy_policy}"
fi
task="Selecting orthogroups based on gene and species numbers"
if [[ ${orthogroup_table} == "OG" ]]; then
  dir_orthogroup_selection_input="${dir_orthofinder_og}"
elif [[ ${orthogroup_table} == "HOG" ]]; then
  dir_orthogroup_selection_input="${dir_orthofinder_hog2og}"
else
  echo "Unsupported orthogroup_table: ${orthogroup_table}. Allowed values are OG or HOG."
  exit 1
fi
og_selection_prefix_args=()
orthogroup_selection_prefix_sha256="${orthogroup_selection_prefix_sha256:-}"
if [[ -n "${orthogroup_selection_prefix_sha256}" ]]; then
  if [[ ! "${orthogroup_selection_prefix_sha256}" =~ ^[0-9a-f]{64}$ ]]; then
    echo "orthogroup_selection_prefix_sha256 must be a SHA256 digest" >&2; exit 2
  fi
  selection_prefix_dir="${genome_evolution_provenance_dir}/orthogroup_selection_prefix"
  selection_prefix="${selection_prefix_dir}/${orthogroup_selection_prefix_sha256}.tsv"
  if [[ -L "${selection_prefix_dir}" || -L "${selection_prefix}" ]]; then
    echo "Orthogroup selection prefix cannot be a symbolic link" >&2; exit 2
  fi
  if [[ ! -e "${selection_prefix}" ]]; then
    prefix_catalog="${dir_orthofinder_filtered}"
    if [[ -n "${orthogroup_selection_prefix_name:-}" ]]; then
      prefix_catalog=$(gg_orthogroup_catalog_path "${orthogroup_selection_prefix_name}") || exit $?
    fi
    previous_counts="${prefix_catalog}/Orthogroups.GeneCount.selected.tsv"
    if [[ ! -f "${previous_counts}" || -L "${previous_counts}" || "$(sha256sum -- "${previous_counts}" | cut -d' ' -f1)" != "${orthogroup_selection_prefix_sha256}" ]]; then
      echo "Previous selected count table does not match the frozen prefix" >&2; exit 3
    fi
    ensure_dir "${selection_prefix_dir}"
    cp_out "${previous_counts}" "${selection_prefix}"
  fi
  if [[ "$(sha256sum -- "${selection_prefix}" | cut -d' ' -f1)" != "${orthogroup_selection_prefix_sha256}" ]]; then
    echo "Preserved orthogroup selection prefix changed" >&2; exit 3
  fi
  og_selection_prefix_args=(--selection_prefix "${selection_prefix}")
fi
og_annotation_cache_args=()
og_exclusion_args=()
orthogroup_exclude_gene_ids="${orthogroup_exclude_gene_ids:-}"
orthogroup_selection_scope_name="${orthogroup_selection_scope_name:-}"
if [[ -n "${orthogroup_exclude_gene_ids}" ]]; then
  [[ "${orthogroup_exclude_gene_ids}" == /* ]] || orthogroup_exclude_gene_ids="${gg_workspace_dir}/${orthogroup_exclude_gene_ids}"
  [[ -s "${orthogroup_exclude_gene_ids}" && ! -L "${orthogroup_exclude_gene_ids}" ]] || { echo "Missing regular gene exclusion file" >&2; exit 2; }
  og_exclusion_args+=(--exclude_gene_ids "${orthogroup_exclude_gene_ids}")
fi
if [[ -n "${orthogroup_selection_scope_name}" ]]; then
  selection_scope_dir=$(gg_orthogroup_catalog_path "${orthogroup_selection_scope_name}") || exit $?
  [[ "${selection_scope_dir}" != "${dir_orthofinder_filtered}" ]] || { echo "Selection scope must belong to a preserved different catalog" >&2; exit 2; }
  selection_scope="${selection_scope_dir}/Orthogroups.GeneCount.selected.tsv"
  [[ -s "${selection_scope}" ]] || { echo "Missing selection scope catalog" >&2; exit 2; }
  og_exclusion_args+=(--selection_scope "${selection_scope}")
fi
orthogroup_annotation_cache_name="${orthogroup_annotation_cache_name:-}"
if [[ -n "${orthogroup_annotation_cache_name}" ]]; then
  annotation_cache_dir=$(gg_orthogroup_catalog_path "${orthogroup_annotation_cache_name}") || exit $?
  if [[ "${annotation_cache_dir}" == "${dir_orthofinder_filtered}" ]]; then
    echo "Annotation cache must belong to a different preserved catalog" >&2; exit 2
  fi
  annotation_cache="${annotation_cache_dir}/Orthogroups.GeneCount.annotated.tsv"
  [[ -s "${annotation_cache}" ]] || { echo "Missing declared orthogroup annotation cache" >&2; exit 3; }
  if [[ "${genome_evolution_mode}" != orthogroup_selection ]]; then
    echo "Annotation cache reuse requires audited orthogroup_selection mode" >&2; exit 2
  fi
  annotation_cache_manifest="${genome_evolution_provenance_dir}/orthogroup_selection.json"
  if [[ "${orthogroup_annotation_cache_name}" != Orthogroups_filtered ]]; then
    annotation_cache_manifest="${genome_evolution_provenance_dir}/orthogroup_selection.${orthogroup_annotation_cache_name}.json"
  fi
  og_annotation_cache_args=(--annotation_cache "${annotation_cache}"
    --annotation_cache_manifest "${annotation_cache_manifest}"
    --annotation_cache_workspace "${gg_workspace_dir}"
    --annotation_cache_logical_root "${gg_workspace_output_dir}/.gg_global_artifacts")
fi
og_selection_family=all_species
og_selection_manifest="${genome_evolution_provenance_dir}/orthogroup_selection.json"
if [[ "${orthogroup_catalog_name:-Orthogroups_filtered}" != Orthogroups_filtered ]]; then
  og_selection_family="all_species.${orthogroup_catalog_name}"
  og_selection_manifest="${genome_evolution_provenance_dir}/orthogroup_selection.${orthogroup_catalog_name}.json"
fi
# A cache covers unchanged families; excluded members need new representatives
# and a real annotation search for the changed families.
og_selection_needs_annotation=1
if [[ -n "${orthogroup_annotation_cache_name}" && -z "${orthogroup_exclude_gene_ids}" ]]; then
  og_selection_needs_annotation=0
fi
og_selection_needs_update=0
gg_artifact_contract_init og_selection_provenance_args "orthogroup_selection" "${og_selection_family}" "${og_selection_manifest}"
og_selection_provenance_args+=(
  --input "orthogroups=${dir_orthogroup_selection_input}/Orthogroups.tsv"
  --input "gene_counts=${dir_orthogroup_selection_input}/Orthogroups.GeneCount.tsv"
  --output "selected_directory=${dir_orthofinder_filtered}"
  --output "selected_table=${file_orthogroup_selection}"
  --parameter "orthogroup_table=${orthogroup_table}"
  --parameter "min_gene_num=${min_num_gene}"
  --parameter "max_gene_num=${max_num_gene}"
  --parameter "min_species_num=${min_num_species}"
  --parameter "min_percent_species_coverage=${min_percent_species_coverage}"
  --parameter "remove_unannotated=${remove_unannotated_orthogroups}"
  --parameter "gene_size_quantiles=0.05,0.25,0.5,0.75,0.95"
  --parameter "annotation_search_method=${orthogroup_annotation_method}"
  --parameter "evalue=1e-2"
)
if [[ -n "${orthogroup_annotation_cache_name}" ]]; then
  og_selection_provenance_args+=(--input "annotation_cache=${annotation_cache}"
    --input "annotation_cache_manifest=${annotation_cache_manifest}")
fi
if [[ -n "${orthogroup_selection_prefix_sha256}" ]]; then
  og_selection_provenance_args+=(--input "selection_prefix=${selection_prefix}")
fi
if [[ -n "${orthogroup_exclude_gene_ids}" ]]; then
  og_selection_provenance_args+=(--input "excluded_gene_ids=${orthogroup_exclude_gene_ids}")
fi
if [[ -n "${orthogroup_selection_scope_name}" ]]; then
  og_selection_provenance_args+=(--input "selection_scope=${selection_scope}")
fi
if [[ -s "/usr/local/db/uniprot_sprot.pep" ]]; then
  og_selection_provenance_args+=(--input "uniprot_sprot=/usr/local/db/uniprot_sprot.pep")
else
  gg_artifact_add_input_if_present og_selection_provenance_args "uniprot_sprot" "${gg_workspace_downloads_dir}/uniprot_sprot/uniprot_sprot.pep"
fi
gg_artifact_prepare_stage og_selection_needs_update run_og_selection "${og_selection_provenance_args[@]}" || exit $?
if [[ ${og_selection_needs_update} -eq 1 && ${run_og_selection} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ ${og_selection_needs_annotation} -eq 1 ]]; then prepare_species_protein_tmp; fi
  rm -rf -- "${dir_orthofinder_filtered}"
  ensure_dir "${dir_orthofinder_filtered}"
  if [[ ${og_selection_needs_annotation} -eq 0 ]]; then
    uniprot_db_prefix=/dev/null # Native provenance verifies the original reference; no new search is requested.
  elif [[ "${orthogroup_annotation_method}" == "blastp" ]]; then
    if ! uniprot_db_prefix=$(ensure_uniprot_sprot_blast_db "${gg_workspace_dir}"); then
      echo "Failed to prepare UniProt Swiss-Prot BLASTP DB. Exiting."
      exit 1
    fi
    if ! validate_uniprot_sprot_db_prefix "${uniprot_db_prefix}" "blastp"; then
      echo "Invalid UniProt Swiss-Prot BLASTP DB prefix. Exiting."
      exit 1
    fi
  else
    if ! uniprot_db_prefix=$(ensure_uniprot_sprot_mmseqs_db "${gg_workspace_dir}"); then
      echo "Failed to prepare UniProt Swiss-Prot MMseqs2 DB. Exiting."
      exit 1
    fi
    if ! validate_uniprot_sprot_db_prefix "${uniprot_db_prefix}" "mmseqs2"; then
      echo "Invalid UniProt Swiss-Prot MMseqs2 DB prefix. Exiting."
      exit 1
    fi
  fi

  if [[ ! -s "${dir_orthogroup_selection_input}/Orthogroups.tsv" || ! -s "${dir_orthogroup_selection_input}/Orthogroups.GeneCount.tsv" ]]; then
    echo "Orthogroup source files were not found in ${dir_orthogroup_selection_input}. Exiting."
    exit 1
  fi
  cp_out "${dir_orthogroup_selection_input}/Orthogroups.tsv" "${dir_orthofinder_filtered}/Orthogroups.tsv"
  cp_out "${dir_orthogroup_selection_input}/Orthogroups.GeneCount.tsv" "${dir_orthofinder_filtered}/Orthogroups.GeneCount.tsv"

  if python "${gg_support_dir}/orthogroup_selection.py" \
    --dir_orthofinder_og "${dir_orthofinder_filtered}" \
    --dir_species_protein "${dir_sp_protein}" \
    --min_gene_num "${min_num_gene}" \
    --max_gene_num "${max_num_gene}" \
    --min_species_num "${min_num_species}" \
    --min_percent_species_coverage "${min_percent_species_coverage}" \
    --remove_unannotated "${remove_unannotated_orthogroups}" \
    "${og_selection_prefix_args[@]}" \
    "${og_annotation_cache_args[@]}" \
    "${og_exclusion_args[@]}" \
    --gene_size_quantiles '0.05,0.25,0.5,0.75,0.95' \
    --annotation_search_method "${orthogroup_annotation_method}" \
    --path_search_db "${uniprot_db_prefix}" \
    --evalue '1e-2' \
    --mmseqs_split_memory_limit "$(gg_memory_fraction_gb "${GG_MEM_TOOL_GB}" 3 4)G" \
    --ncpu "${GG_TASK_CPUS}"; then
    exit_code=0
  else
    exit_code=$?
  fi

  if [[ ${exit_code} -eq 0 ]]; then
    echo "Orthogroup selection finished successfully."
  else
    echo "Orthogroup selection failed. Exiting."
    exit 1
  fi
  if [[ -s "/usr/local/db/uniprot_sprot.pep" ]]; then
    :
  else
    gg_artifact_add_input_if_present og_selection_provenance_args "uniprot_sprot" "${gg_workspace_downloads_dir}/uniprot_sprot/uniprot_sprot.pep"
  fi
  gg_artifact_record "${og_selection_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

if [[ "${genome_evolution_mode}" == "orthogroups" || "${genome_evolution_mode}" == "orthogroup_selection" ]]; then
  echo "Orthogroup inference and selection stages finished; later genome-evolution stages were not requested."
  exit 0
fi
if [[ ${run_wgd_ssd} -eq 1 ]]; then run_wgd_ssd_stage; fi

task="Orthogroup method comparison"
disable_if_no_input_file "run_orthogroup_method_comparison" "${file_orthofinder_done_marker}"
# OrthoFinder 3 writes the flat clustering memberships in Orthogroups.txt;
# the comparison needs their totals, not a replacement HOG count table.
file_orthogroup_comparison_input="${dir_orthofinder_og}/Orthogroups.GeneCount.tsv"
if [[ ! -s "${file_orthogroup_comparison_input}" && -s "${dir_orthofinder_og}/Orthogroups.txt" ]]; then
  file_orthogroup_comparison_input="${dir_orthofinder_og}/Orthogroups.txt"
fi
orthogroup_comparison_needs_update=0
gg_artifact_contract_init orthogroup_comparison_provenance_args "orthogroup_method_comparison" "all_species" "${genome_evolution_provenance_dir}/orthogroup_method_comparison.json"
orthogroup_comparison_provenance_args+=(
  --input "orthogroup_counts=${file_orthogroup_comparison_input}"
  --input "hog_counts=${dir_orthofinder_hog2og}/Orthogroups.GeneCount.tsv"
  --output "plot=${file_orthogroup_method_comparison}"
)
gg_artifact_prepare_stage orthogroup_comparison_needs_update run_orthogroup_method_comparison "${orthogroup_comparison_provenance_args[@]}" || exit $?
if [[ ${orthogroup_comparison_needs_update} -eq 1 && ${run_orthogroup_method_comparison} -eq 1 ]]; then
  gg_step_start "${task}"

  if python "${gg_support_dir}/orthogroup_method_comparison.py" \
    --orthofinder_og_genecount "${file_orthogroup_comparison_input}" \
    --orthofinder_hog_genecount "${dir_orthofinder_hog2og}/Orthogroups.GeneCount.tsv"; then
    exit_code=0
  else
    exit_code=$?
  fi
  if [[ ${exit_code} -eq 0 ]]; then
    echo "Orthogroup method comparison finished successfully."
    mv_out orthogroup_histogram.pdf "${file_orthogroup_method_comparison}"
  else
    echo "Orthogroup method comparison failed. Exiting."
    exit 1
  fi
  gg_artifact_record "${orthogroup_comparison_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Orthogroup rarefaction plot"
orthogroup_decay_genecount=""
if [[ "${orthogroup_table}" == "OG" ]]; then
  orthogroup_decay_genecount="${dir_orthofinder_og}/Orthogroups.GeneCount.tsv"
elif [[ "${orthogroup_table}" == "HOG" ]]; then
  orthogroup_decay_genecount="${dir_orthofinder_hog2og}/Orthogroups.GeneCount.tsv"
elif [[ ${run_single_copy_ortholog_decay_plot} -eq 1 ]]; then
  echo "Unsupported orthogroup_table for orthogroup rarefaction plot: ${orthogroup_table}. Allowed values are OG or HOG."
  exit 1
fi
disable_if_no_input_file "run_single_copy_ortholog_decay_plot" "${orthogroup_decay_genecount}"
disable_if_no_input_file "run_single_copy_ortholog_decay_plot" "${file_orthogroup_genecount_selected}"
orthogroup_decay_needs_update=0
gg_artifact_contract_init orthogroup_decay_provenance_args "single_copy_ortholog_decay" "all_species" "${genome_evolution_provenance_dir}/single_copy_ortholog_decay.json"
orthogroup_decay_provenance_args+=(
  --input "gene_counts=${orthogroup_decay_genecount}"
  --input "selected_gene_counts=${file_orthogroup_genecount_selected}"
  --output "plot=${file_single_copy_ortholog_decay_plot}"
  --output "summary=${file_single_copy_ortholog_decay_summary}"
  --parameter "orthogroup_table=${orthogroup_table}"
  --parameter "replicates=${orthogroup_decay_replicates}"
  --parameter "species_counts=${orthogroup_decay_species_counts}"
  --parameter "seed=${orthogroup_decay_seed}"
  --parameter "formats=pdf,svg"
)
gg_artifact_prepare_stage orthogroup_decay_needs_update run_single_copy_ortholog_decay_plot "${orthogroup_decay_provenance_args[@]}" || exit $?
if [[ ${orthogroup_decay_needs_update} -eq 1 && ${run_single_copy_ortholog_decay_plot} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_dir "${dir_orthogroup_decay}"

  if python "${gg_support_dir}/single_copy_ortholog_decay_plot.py" \
    --orthogroup-genecount "${orthogroup_decay_genecount}" \
    --selected-orthogroup-genecount "${file_orthogroup_genecount_selected}" \
    --outdir "${dir_orthogroup_decay}" \
    --replicates "${orthogroup_decay_replicates}" \
    --species-counts "${orthogroup_decay_species_counts}" \
    --seed "${orthogroup_decay_seed}" \
    --formats "pdf,svg"; then
    exit_code=0
  else
    exit_code=$?
  fi
  if [[ ${exit_code} -eq 0 ]]; then
    echo "Orthogroup rarefaction plot finished successfully."
  else
    echo "Orthogroup rarefaction plot failed. Exiting."
    exit 1
  fi
  gg_artifact_record "${orthogroup_decay_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

cleanup_species_protein_tmp
species_tree_archive_managed_directories
# Keep the workflow cleanup active through all genome-evolution consumers.
# It also owns the retained-directory producer lock acquired during startup.

# Genome evolution

if [[ ${run_orthogroup_grampa} -eq 1 ]]; then
  if [[ ! -s "${file_orthogroup_genecount_selected}" ]]; then
    echo "Disabling run_orthogroup_grampa because required file is missing: ${file_orthogroup_genecount_selected}"
    run_orthogroup_grampa=0
  elif [[ -d "${gg_workspace_output_dir}/orthogroup/.gg_store" || -d "${gg_workspace_output_dir}/orthogroup/.gg_archives" ]]; then
    if python "${gg_support_dir}/gene_family_output_store.py" has-files \
      --root "${gg_workspace_output_dir}/orthogroup" \
      --subdir rooted_tree
    then
      :
    else
      rooted_tree_store_status=$?
      if [[ ${rooted_tree_store_status} -eq 1 ]]; then
        echo "Disabling run_orthogroup_grampa because logical rooted_tree output is empty: ${dir_og_rooted_tree}"
        run_orthogroup_grampa=0
      else
        exit "${rooted_tree_store_status}"
      fi
    fi
  elif [[ ! -d "${dir_og_rooted_tree}" ]]; then
    echo "Disabling run_orthogroup_grampa because required directory is missing: ${dir_og_rooted_tree}"
    run_orthogroup_grampa=0
  fi
fi

if [[ -z "${grampa_h1}" ]]; then
  if [[ ${run_busco_dupaware_grampa_dna} -eq 1 || ${run_busco_dupaware_grampa_pep} -eq 1 || ${run_orthogroup_grampa} -eq 1 ]]; then
    echo "Disabling GRAMPA tasks because grampa_h1 is empty. Set grampa_h1 in gg_genome_evolution_entrypoint.sh to enable them."
  fi
  run_busco_dupaware_grampa_dna=0
  run_busco_dupaware_grampa_pep=0
  run_orthogroup_grampa=0
fi

if [[ -z "${target_branch_go}" && ${run_go_enrichment} -eq 1 ]]; then
  echo "Disabling run_go_enrichment because target_branch_go is empty. Set target_branch_go in gg_genome_evolution_entrypoint.sh to enable it."
  run_go_enrichment=0
fi

ensure_dir "${dir_tmp}"
cd "${dir_tmp}" || exit 1

task="Summarizing LOCUSKIT self-synteny retention across species"
if [[ ${run_self_fractionation_bias} -eq 1 ]]; then
  if [[ ! -s "${self_fractionation_bias_table}" ]]; then
    echo "Self-fractionation configuration table not found or empty: ${self_fractionation_bias_table}" >&2
    exit 1
  fi
  if [[ ! -d "${dir_self_fractionation_bias}" ]]; then
    echo "Self-fractionation result directory not found: ${dir_self_fractionation_bias}" >&2
    echo "Run mode=self rows with gg_fractionation_bias_entrypoint.sh before requesting this summary." >&2
    exit 1
  fi
  self_fractionation_summary_needs_update=0
  gg_artifact_contract_init self_fractionation_summary_provenance_args \
    "genome_evolution_self_fractionation_bias_summary" "all_self_comparisons" \
    "${genome_evolution_provenance_dir}/self_fractionation_bias.summary.json"
  self_fractionation_summary_provenance_args+=(
    --input "configuration=${self_fractionation_bias_table}"
    --input "self_results=${dir_self_fractionation_bias}"
    --output "summary=${file_self_fractionation_bias_summary}"
    --output "plot_pdf=${file_self_fractionation_bias_summary_pdf}"
    --output "plot_png=${file_self_fractionation_bias_summary_png}"
    --parameter "metric=best_interchromosomal_retention_per_target_window"
    --parameter "intrachromosomal_tracks=reported_separately"
  )
  gg_artifact_prepare_stage self_fractionation_summary_needs_update run_self_fractionation_bias \
    "${self_fractionation_summary_provenance_args[@]}" || exit $?
  if [[ ${self_fractionation_summary_needs_update} -eq 1 ]]; then
    gg_step_start "${task}"
    self_fractionation_summary_tmp=$(mktemp -d "${dir_tmp}/self_fractionation_summary.XXXXXX")
    python "${gg_support_dir}/summarize_self_fractionation_bias.py" \
      --table "${self_fractionation_bias_table}" \
      --results-dir "${dir_self_fractionation_bias}" \
      --output-tsv "${self_fractionation_summary_tmp}/summary.tsv" \
      --output-pdf "${self_fractionation_summary_tmp}/summary.pdf" \
      --output-png "${self_fractionation_summary_tmp}/summary.png"
    mv_out_bundle \
      "${self_fractionation_summary_tmp}/summary.tsv" "${file_self_fractionation_bias_summary}" \
      "${self_fractionation_summary_tmp}/summary.pdf" "${file_self_fractionation_bias_summary_pdf}" \
      "${self_fractionation_summary_tmp}/summary.png" "${file_self_fractionation_bias_summary_png}"
    rm -rf -- "${self_fractionation_summary_tmp}"
    gg_artifact_record "${self_fractionation_summary_provenance_args[@]}"
  else
    gg_step_skip "${task}"
  fi
else
  gg_step_skip "${task}"
fi

# shellcheck shell=bash
# Sourced by gg_genome_evolution_core.sh.

task="Generating FASTA files for duplicate-aware BUSCO genes"
sync_genome_busco_summary_table_from_shared || true
disable_if_no_input_file "run_busco_dupaware_extract_fasta" "${file_genome_busco_summary_table}"
busco_extract_needs_update=0
gg_artifact_contract_init busco_extract_provenance_args "genome_evolution_busco_extract_fasta" "all_buscos" "${genome_evolution_provenance_dir}/busco.extract_fasta.json"
busco_extract_provenance_args+=(
  --input "busco_summary=${file_genome_busco_summary_table}"
  --output "fasta_directory=${dir_busco_fasta}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "duplicate_handling=split_duplicated"
)
gg_artifact_prepare_stage busco_extract_needs_update run_busco_dupaware_extract_fasta "${busco_extract_provenance_args[@]}" || exit $?
if [[ ${busco_extract_needs_update} -eq 1 && ${run_busco_dupaware_extract_fasta} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  prepare_species_tree_input_dir
  gg_step_start "${task}"
  rm -rf -- "${dir_busco_fasta}"
  ensure_dir "${dir_busco_fasta}"
  gg_find_fasta_files "${species_tree_input_dir}" 1 > species_tree_input_fasta_list.txt
  genome_busco_batch_raw_dir="${dir_tmp}/genome_busco_batch_raw"
  rm -rf -- "${genome_busco_batch_raw_dir}"
  ensure_dir "${genome_busco_batch_raw_dir}"
  python "${gg_support_dir}/batch_extract_busco_fasta.py" \
    --summary "${file_genome_busco_summary_table}" \
    --fasta-list "species_tree_input_fasta_list.txt" \
    --output-dir "${genome_busco_batch_raw_dir}" \
    --suffix ".raw.fa" \
    --mode duplicate-aware

  finalize_genome_busco_fasta() {
    local raw_fasta=$1
    local busco_id
    local outfile2
    busco_id=$(basename "${raw_fasta}" .raw.fa)
    outfile2="${dir_busco_fasta}/${busco_id}${genome_busco_fasta_suffix}"
    if [[ "${input_sequence_mode}" == "protein" ]]; then
      seqkit replace --pattern " .*" --replacement "" --ignore-case --threads 1 "${raw_fasta}" |
        seqkit seq --threads 1 --out-file "${outfile2}"
    else
      gg_prepare_cds_fasta_stream 1 < "${raw_fasta}" |
        seqkit seq --threads 1 --out-file "${outfile2}"
    fi
  }
  mapfile -t genome_busco_batch_raw_files < <(find "${genome_busco_batch_raw_dir}" -maxdepth 1 -type f -name '*.raw.fa' | sort)
  for genome_busco_batch_raw_file in "${genome_busco_batch_raw_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    finalize_genome_busco_fasta "${genome_busco_batch_raw_file}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  rm -rf -- "${genome_busco_batch_raw_dir}"
  rm -f -- species_tree_input_fasta_list.txt
  gg_artifact_record "${busco_extract_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="In-frame mafft alignment of duplicate-containing BUSCO genes"
busco_mafft_needs_update=0
gg_artifact_contract_init busco_mafft_provenance_args "genome_evolution_busco_mafft" "all_buscos" "${genome_evolution_provenance_dir}/busco.mafft.json"
busco_mafft_provenance_args+=(
  --input "fasta_directory=${dir_busco_fasta}"
  --output "alignment_directory=${dir_busco_mafft}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "mafft_mode=auto,amino"
  --parameter "minimum_sequences=2_with_identity_fallback"
)
gg_artifact_prepare_stage busco_mafft_needs_update run_busco_dupaware_mafft "${busco_mafft_provenance_args[@]}" || exit $?
if [[ ${busco_mafft_needs_update} -eq 1 && ${run_busco_dupaware_mafft} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  rm -rf -- "${dir_busco_mafft}"
  ensure_dir "${dir_busco_mafft}"

  run_mafft() {
    infile=$1
    infile_base=${infile%%.*}
    outfile=${dir_busco_mafft}/${infile_base}${genome_busco_aln_suffix}
    echo "$(date): start mafft: ${infile_base}"

    if [[ "${input_sequence_mode}" == "protein" ]]; then
      seqkit seq --threads 1 "${dir_busco_fasta}/${infile}" --out-file "tmp.${infile_base}.input.pep.fasta"
      num_seq=$(gg_count_fasta_records "tmp.${infile_base}.input.pep.fasta")
      if [[ ${num_seq} -lt 2 ]]; then
        echo "Skipped MAFFT because fewer than 2 sequences were found: ${infile}"
        seqkit seq --threads 1 "tmp.${infile_base}.input.pep.fasta" --out-file "tmp.${infile_base}.pep.out.fa.gz"
        mv_out "tmp.${infile_base}.pep.out.fa.gz" "${outfile}"
        rm -f -- "tmp.${infile_base}"*
        return 0
      fi
      mafft \
        --auto \
        --amino \
        --thread 1 \
        "tmp.${infile_base}.input.pep.fasta" \
        > "tmp.${infile_base}.pep.aln.fasta"
      if [[ -s "tmp.${infile_base}.pep.aln.fasta" ]]; then
        seqkit seq --threads 1 "tmp.${infile_base}.pep.aln.fasta" --out-file "tmp.${infile_base}.pep.aln.out.fa.gz"
        mv_out "tmp.${infile_base}.pep.aln.out.fa.gz" "${outfile}"
      fi
    else
      seqkit seq --threads 1 "${dir_busco_fasta}/${infile}" --out-file "tmp.${infile_base}.input.cds.fasta"
      cdskit mask \
        --seq_file "tmp.${infile_base}.input.cds.fasta" \
        --out_file "tmp.${infile_base}.cds.fasta"

      num_seq=$(gg_count_fasta_records "tmp.${infile_base}.cds.fasta")
      if [[ ${num_seq} -lt 2 ]]; then
        echo "Skipped MAFFT/backalign because fewer than 2 sequences were found: ${infile}"
        seqkit seq --threads 1 "tmp.${infile_base}.cds.fasta" --out-file "tmp.${infile_base}.cds.out.fa.gz"
        mv_out "tmp.${infile_base}.cds.out.fa.gz" "${outfile}"
        rm -f -- "tmp.${infile_base}"*
        return 0
      fi

      seqkit translate \
        --allow-unknown-codon \
        --transl-table "${genetic_code}" \
        --threads 1 \
        "tmp.${infile_base}.cds.fasta" \
        > "tmp.${infile_base}.pep.fasta"

      mafft \
        --auto \
        --amino \
        --thread 1 \
        "tmp.${infile_base}.pep.fasta" \
        > "tmp.${infile_base}.pep.aln.fasta"

      cdskit backalign \
        --seq_file "tmp.${infile_base}.cds.fasta" \
        --aa_aln "tmp.${infile_base}.pep.aln.fasta" \
        --codon_table "${genetic_code}" \
        --out_file "tmp.${infile_base}.cds.aln.fasta"

      if [[ -s "tmp.${infile_base}.cds.aln.fasta" ]]; then
        seqkit seq --threads 1 "tmp.${infile_base}.cds.aln.fasta" --out-file "tmp.${infile_base}.cds.aln.out.fa.gz"
        mv_out "tmp.${infile_base}.cds.aln.out.fa.gz" "${outfile}"
      fi
    fi
    rm -f -- "tmp.${infile_base}"*
  }

  input_alignment_files=()
  mapfile -t input_alignment_files < <(gg_find_file_basenames "${dir_busco_fasta}" "${genome_busco_fasta_glob}")
  echo "Number of input alignments: ${#input_alignment_files[@]}"
  for input_alignment_file in "${input_alignment_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    run_mafft "${input_alignment_file}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  gg_artifact_record "${busco_mafft_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="TrimAl of duplicate-containing BUSCO genes"
busco_trimal_needs_update=0
gg_artifact_contract_init busco_trimal_provenance_args "genome_evolution_busco_trimal" "all_buscos" "${genome_evolution_provenance_dir}/busco.trimal.json"
busco_trimal_provenance_args+=(
  --input "alignment_directory=${dir_busco_mafft}"
  --output "trimmed_directory=${dir_busco_trimal}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "trimal_mode=automated1"
  --parameter "ignore_stop_codon=1"
)
gg_artifact_prepare_stage busco_trimal_needs_update run_busco_dupaware_trimal "${busco_trimal_provenance_args[@]}" || exit $?
if [[ ${busco_trimal_needs_update} -eq 1 && ${run_busco_dupaware_trimal} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  rm -rf -- "${dir_busco_trimal}"
  ensure_dir "${dir_busco_trimal}"

  run_trimal() {
    infile=$1
    infile_base=${infile%%.*}
    outfile="${dir_busco_trimal}/${infile_base}${genome_busco_trimal_suffix}"
    if [[ "${input_sequence_mode}" == "protein" ]]; then
      seqkit seq --threads 1 "${dir_busco_mafft}/${infile}" --out-file "tmp.${infile_base}.pep.aln.fasta"
      trimal \
        -in "tmp.${infile_base}.pep.aln.fasta" \
        -out "tmp.${infile_base}.trimal.fasta" \
        -automated1
    else
      seqkit seq --remove-gaps --threads 1 "${dir_busco_mafft}/${infile}" > "tmp.${infile_base}.degap.fasta"
      seqkit translate --transl-table "${genetic_code}" --threads 1 "${dir_busco_mafft}/${infile}" > "tmp.${infile_base}.pep.fasta"

      trimal \
        -in "tmp.${infile_base}.pep.fasta" \
        -backtrans "tmp.${infile_base}.degap.fasta" \
        -out "tmp.${infile_base}.trimal.fasta" \
        -ignorestopcodon \
        -automated1
    fi

    if [[ -s "tmp.${infile_base}.trimal.fasta" ]]; then
      seqkit seq --threads 1 "tmp.${infile_base}.trimal.fasta" --out-file "tmp.${infile_base}.trimal.out.fa.gz"
      mv_out "tmp.${infile_base}.trimal.out.fa.gz" "${outfile}"
    fi
    rm -f -- "tmp.${infile_base}."*
  }

  input_alignment_files=()
  mapfile -t input_alignment_files < <(gg_find_file_basenames "${dir_busco_mafft}" "${genome_busco_aln_glob}")
  echo "Number of input alignments: ${#input_alignment_files[@]}"
  for input_alignment_file in "${input_alignment_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    run_trimal "${input_alignment_file}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  gg_artifact_record "${busco_trimal_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="IQ-TREE for duplicate-containing BUSCO DNA trees"
busco_iqtree_dna_needs_update=0
gg_artifact_contract_init busco_iqtree_dna_provenance_args "genome_evolution_busco_iqtree_dna" "all_buscos" "${genome_evolution_provenance_dir}/busco.iqtree_dna.json"
busco_iqtree_dna_provenance_args+=(
  --input "trimmed_directory=${dir_busco_trimal}"
  --output "tree_directory=${dir_busco_iqtree_dna}"
  --parameter "model=${nucleotide_model}"
  --parameter "seed=12345"
  --parameter "minimum_sequences=3"
)
gg_artifact_prepare_stage busco_iqtree_dna_needs_update run_busco_dupaware_iqtree_dna "${busco_iqtree_dna_provenance_args[@]}" || exit $?
if [[ ${busco_iqtree_dna_needs_update} -eq 1 && ${run_busco_dupaware_iqtree_dna} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  rm -rf -- "${dir_busco_iqtree_dna}"
  ensure_dir "${dir_busco_iqtree_dna}"

  busco_iqtree_dna() {
    infile=$1
    indir=$2
    outdir=$3
    infile_base=${infile%%.*}
    outfile="${outdir}/${infile_base}.busco.nwk"
    num_seq=$(gg_count_fasta_records "${dir_busco_trimal}/${infile}")
    if [[ ${num_seq} -lt 3 ]]; then
      echo "Skipped. At least 3 sequences are necessary for IQ-TREE: ${infile}"
      return 0
    fi

    seqkit seq --threads 1 "${indir}/${infile}" --out-file "./tmp.${infile_base}.input.fasta"

    iqtree \
      -s "./tmp.${infile_base}.input.fasta" \
      -m "${nucleotide_model}" \
      -T 1 \
      "${iqtree_parallel_mem_args[@]}" \
      --prefix "tmp.${infile_base}" \
      --seed 12345 \
      --redo

    mv_out tmp."${infile_base}".treefile "${outfile}"
    rm -f -- "tmp.${infile_base}."*
  }

  input_alignment_files=()
  mapfile -t input_alignment_files < <(gg_find_file_basenames "${dir_busco_trimal}" "*.busco.trimal.fa.gz")
  echo "Number of input alignments: ${#input_alignment_files[@]}"
  for input_alignment_file in "${input_alignment_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    busco_iqtree_dna "${input_alignment_file}" "${dir_busco_trimal}" "${dir_busco_iqtree_dna}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  gg_artifact_record "${busco_iqtree_dna_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="IQ-TREE for duplicate-containing BUSCO protein trees"
busco_iqtree_pep_needs_update=0
gg_artifact_contract_init busco_iqtree_pep_provenance_args "genome_evolution_busco_iqtree_pep" "all_buscos" "${genome_evolution_provenance_dir}/busco.iqtree_pep.json"
busco_iqtree_pep_provenance_args+=(
  --input "trimmed_directory=${dir_busco_trimal}"
  --output "tree_directory=${dir_busco_iqtree_pep}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "model=${protein_model}"
  --parameter "seed=12345"
  --parameter "minimum_sequences=3"
)
gg_artifact_prepare_stage busco_iqtree_pep_needs_update run_busco_dupaware_iqtree_pep "${busco_iqtree_pep_provenance_args[@]}" || exit $?
if [[ ${busco_iqtree_pep_needs_update} -eq 1 && ${run_busco_dupaware_iqtree_pep} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  rm -rf -- "${dir_busco_iqtree_pep}"
  ensure_dir "${dir_busco_iqtree_pep}"

  busco_iqtree_pep() {
    infile=$1
    indir=$2
    outdir=$3
    infile_base=${infile%%.*}
    outfile="${outdir}/${infile_base}.busco.nwk"
    num_seq=$(gg_count_fasta_records "${dir_busco_trimal}/${infile}")
    if [[ ${num_seq} -lt 3 ]]; then
      echo "Skipped. At least 3 sequences are necessary for IQ-TREE: ${infile}"
      return 0
    fi

    if [[ "${input_sequence_mode}" == "protein" ]]; then
      seqkit seq --threads 1 "${indir}/${infile}" > "./tmp.${infile_base}.input.fasta"
    else
      seqkit translate --transl-table "${genetic_code}" --threads 1 "${indir}/${infile}" > "./tmp.${infile_base}.input.fasta"
    fi

    iqtree \
      -s "./tmp.${infile_base}.input.fasta" \
      -m "${protein_model}" \
      -st AA \
      -T 1 \
      "${iqtree_parallel_mem_args[@]}" \
      --prefix "tmp.${infile_base}" \
      --seed 12345 \
      --redo

    mv_out tmp."${infile_base}".treefile "${outfile}"
    rm -f -- "tmp.${infile_base}."*
  }

  input_alignment_files=()
  mapfile -t input_alignment_files < <(gg_find_file_basenames "${dir_busco_trimal}" "${genome_busco_trimal_glob}")
  echo "Number of input alignments: ${#input_alignment_files[@]}"
  for input_alignment_file in "${input_alignment_files[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    busco_iqtree_pep "${input_alignment_file}" "${dir_busco_trimal}" "${dir_busco_iqtree_pep}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs
  gg_artifact_record "${busco_iqtree_pep_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi


task="NWKIT reconciliation rooting of duplicate-containing BUSCO DNA trees"
disable_if_no_input_file "run_busco_dupaware_reconciliation_root_dna" "${file_dated_species_tree}"
busco_reconciliation_dna_needs_update=0
gg_artifact_contract_init busco_reconciliation_dna_provenance_args "genome_evolution_busco_reconciliation_dna" "all_buscos" "${genome_evolution_provenance_dir}/busco.reconciliation_dna.json"
busco_reconciliation_dna_provenance_args+=(
  --input "gene_tree_directory=${dir_busco_iqtree_dna}"
  --input "species_tree=${file_dated_species_tree}"
  --output "reconciliation_directory=${dir_busco_reconciliation_dna}"
  --parameter "engine=nwkit-lca-all-optimal-roots-v1"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
  --parameter "duplication_cost=${reconciliation_duplication_cost}"
  --parameter "loss_cost=${reconciliation_loss_cost}"
)
if [[ -n "${species_label_map_tsv}" ]]; then
  busco_reconciliation_dna_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
gg_artifact_prepare_stage busco_reconciliation_dna_needs_update run_busco_dupaware_reconciliation_root_dna "${busco_reconciliation_dna_provenance_args[@]}" || exit $?
if [[ ${busco_reconciliation_dna_needs_update} -eq 1 && ${run_busco_dupaware_reconciliation_root_dna} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  busco_candidates_stage_dir=$(mktemp -d "./tmp.busco-candidates-dna.XXXXXX") || exit $?

  infiles=()
  mapfile -t infiles < <(gg_find_file_basenames "${dir_busco_iqtree_dna}")
  for infile in "${infiles[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    busco_reconciliation "${infile}" "${dir_busco_iqtree_dna}" "${busco_candidates_stage_dir}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs || exit $?
  mv_out_bundle "${busco_candidates_stage_dir}" "${dir_busco_reconciliation_dna}" || exit $?
  gg_artifact_record "${busco_reconciliation_dna_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="NWKIT reconciliation rooting of duplicate-containing BUSCO protein trees"
disable_if_no_input_file "run_busco_dupaware_reconciliation_root_pep" "${file_dated_species_tree}"
busco_reconciliation_pep_needs_update=0
gg_artifact_contract_init busco_reconciliation_pep_provenance_args "genome_evolution_busco_reconciliation_pep" "all_buscos" "${genome_evolution_provenance_dir}/busco.reconciliation_pep.json"
busco_reconciliation_pep_provenance_args+=(
  --input "gene_tree_directory=${dir_busco_iqtree_pep}"
  --input "species_tree=${file_dated_species_tree}"
  --output "reconciliation_directory=${dir_busco_reconciliation_pep}"
  --parameter "engine=nwkit-lca-all-optimal-roots-v1"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
  --parameter "duplication_cost=${reconciliation_duplication_cost}"
  --parameter "loss_cost=${reconciliation_loss_cost}"
)
if [[ -n "${species_label_map_tsv}" ]]; then
  busco_reconciliation_pep_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
gg_artifact_prepare_stage busco_reconciliation_pep_needs_update run_busco_dupaware_reconciliation_root_pep "${busco_reconciliation_pep_provenance_args[@]}" || exit $?
if [[ ${busco_reconciliation_pep_needs_update} -eq 1 && ${run_busco_dupaware_reconciliation_root_pep} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  busco_candidates_stage_dir=$(mktemp -d "./tmp.busco-candidates-pep.XXXXXX") || exit $?

  infiles=()
  mapfile -t infiles < <(gg_find_file_basenames "${dir_busco_iqtree_pep}")
  for infile in "${infiles[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    busco_reconciliation "${infile}" "${dir_busco_iqtree_pep}" "${busco_candidates_stage_dir}" &
    gg_background_register "$!"
  done
  wait_for_background_jobs || exit $?
  mv_out_bundle "${busco_candidates_stage_dir}" "${dir_busco_reconciliation_pep}" || exit $?
  gg_artifact_record "${busco_reconciliation_pep_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi


task="Species-tree-guided gene tree rooting of duplicate-containing BUSCO DNA trees"
disable_if_no_input_file "run_busco_dupaware_root_dna" "${file_dated_species_tree}"
busco_root_dna_needs_update=0
gg_artifact_contract_init busco_root_dna_provenance_args "genome_evolution_busco_root_dna" "all_buscos" "${genome_evolution_provenance_dir}/busco.root_dna.json"
busco_root_dna_provenance_args+=(
  --input "adapter=${gg_support_dir}/species_tree_guided_gene_tree_rooting.py"
  --parameter "engine=nwkit_root_rootcompare"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --input "reconciliation_directory=${dir_busco_reconciliation_dna}"
  --input "unrooted_tree_directory=${dir_busco_iqtree_dna}"
  --input "species_tree=${file_dated_species_tree}"
  --output "rooting_report_directory=${dir_busco_rooted_txt_dna}"
  --output "rooted_tree_directory=${dir_busco_rooted_nwk_dna}"
  --parameter "species_parser=${species_label_parser}"
)
gg_artifact_prepare_stage busco_root_dna_needs_update run_busco_dupaware_root_dna "${busco_root_dna_provenance_args[@]}" || exit $?
if [[ ${busco_root_dna_needs_update} -eq 1 && ${run_busco_dupaware_root_dna} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  busco_root_stage_dir=$(mktemp -d "./tmp.busco-root-dna.XXXXXX")
  ensure_dir "${busco_root_stage_dir}/reports"
  ensure_dir "${busco_root_stage_dir}/trees"

  infiles=()
  mapfile -t infiles < <(gg_find_file_basenames "${dir_busco_reconciliation_dna}" "*.roots.nwk")
  for infile in "${infiles[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    busco_species_tree_assisted_gene_tree_rooting "${infile}" "${dir_busco_reconciliation_dna}" "${dir_busco_iqtree_dna}" "${busco_root_stage_dir}/reports" "${busco_root_stage_dir}/trees" &
    gg_background_register "$!"
  done
  wait_for_background_jobs || exit $?
  mv_out_bundle \
    "${busco_root_stage_dir}/reports" "${dir_busco_rooted_txt_dna}" \
    "${busco_root_stage_dir}/trees" "${dir_busco_rooted_nwk_dna}" || exit $?
  rmdir "${busco_root_stage_dir}"
  gg_artifact_record "${busco_root_dna_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Species-tree-guided gene tree rooting of duplicate-containing BUSCO protein trees"
disable_if_no_input_file "run_busco_dupaware_root_pep" "${file_dated_species_tree}"
busco_root_pep_needs_update=0
gg_artifact_contract_init busco_root_pep_provenance_args "genome_evolution_busco_root_pep" "all_buscos" "${genome_evolution_provenance_dir}/busco.root_pep.json"
busco_root_pep_provenance_args+=(
  --input "adapter=${gg_support_dir}/species_tree_guided_gene_tree_rooting.py"
  --parameter "engine=nwkit_root_rootcompare"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --input "reconciliation_directory=${dir_busco_reconciliation_pep}"
  --input "unrooted_tree_directory=${dir_busco_iqtree_pep}"
  --input "species_tree=${file_dated_species_tree}"
  --output "rooting_report_directory=${dir_busco_rooted_txt_pep}"
  --output "rooted_tree_directory=${dir_busco_rooted_nwk_pep}"
  --parameter "species_parser=${species_label_parser}"
)
gg_artifact_prepare_stage busco_root_pep_needs_update run_busco_dupaware_root_pep "${busco_root_pep_provenance_args[@]}" || exit $?
if [[ ${busco_root_pep_needs_update} -eq 1 && ${run_busco_dupaware_root_pep} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  busco_root_stage_dir=$(mktemp -d "./tmp.busco-root-pep.XXXXXX")
  ensure_dir "${busco_root_stage_dir}/reports"
  ensure_dir "${busco_root_stage_dir}/trees"

  infiles=()
  mapfile -t infiles < <(gg_find_file_basenames "${dir_busco_reconciliation_pep}" "*.roots.nwk")
  for infile in "${infiles[@]}"; do
    wait_until_jobn_le "${GG_GENOME_PARALLEL_JOBS}"
    busco_species_tree_assisted_gene_tree_rooting "${infile}" "${dir_busco_reconciliation_pep}" "${dir_busco_iqtree_pep}" "${busco_root_stage_dir}/reports" "${busco_root_stage_dir}/trees" &
    gg_background_register "$!"
  done
  wait_for_background_jobs || exit $?
  mv_out_bundle \
    "${busco_root_stage_dir}/reports" "${dir_busco_rooted_txt_pep}" \
    "${busco_root_stage_dir}/trees" "${dir_busco_rooted_nwk_pep}" || exit $?
  rmdir "${busco_root_stage_dir}"
  gg_artifact_record "${busco_root_pep_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi


task="BUSCO-based Grampa analysis for the polyploidization history with BUSCO DNA trees"
disable_if_no_input_file "run_busco_dupaware_grampa_dna" "${file_dated_species_tree}"
busco_grampa_dna_needs_update=0
gg_artifact_contract_init busco_grampa_dna_provenance_args "genome_evolution_busco_grampa_dna" "all_buscos" "${genome_evolution_provenance_dir}/busco.grampa_dna.json"
busco_grampa_dna_provenance_args+=(
  --input "rooted_tree_directory=${dir_busco_rooted_nwk_dna}"
  --input "species_tree=${file_dated_species_tree}"
  --optional-output "summary=${file_busco_grampa_dna}"
  --optional-output "best_tree=${file_busco_grampa_dna%/*}/best_mul_tree.nwk"
  --optional-output "checks=${file_busco_grampa_dna%/*}/grampa_checknums.txt"
  --optional-output "detail=${file_busco_grampa_dna%/*}/grampa_det.txt"
  --optional-output "scores=${file_busco_grampa_dna%/*}/grampa_out.txt"
  --optional-output "model=${file_busco_grampa_dna%/*}/nwkit_mul_reconcile.json"
  --optional-output "prepared_species=${file_busco_grampa_dna%/*}/grampa_input_species_tree.nwk"
  --optional-output "prepared_genes=${file_busco_grampa_dna%/*}/grampa_input_gene_trees.nwk"
  --optional-output "gene_names=${file_busco_grampa_dna%/*}/busco_genetree_filenames.txt"
  --parameter "h1=${grampa_h1}"
  --parameter "engine=nwkit-mul-reconcile-v1" --parameter "nwkit_identity=${genome_nwkit_identity}"
  --input "input_adapter=${gg_support_dir}/prepare_mul_reconcile.py"
  --input "summary_adapter=${gg_support_dir}/parse_grampa.py"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
  --parameter "maps=1"
  --parameter "absence_when_no_valid_gene_trees=valid"
)
if [[ -n "${species_label_map_tsv}" ]]; then
  busco_grampa_dna_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
grampa_locus_provenance busco_grampa_dna_provenance_args "${file_busco_grampa_dna%/*}"
gg_artifact_prepare_stage busco_grampa_dna_needs_update run_busco_dupaware_grampa_dna "${busco_grampa_dna_provenance_args[@]}" || exit $?
if [[ ${busco_grampa_dna_needs_update} -eq 1 && ${run_busco_dupaware_grampa_dna} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  busco_grampa "${dir_busco_rooted_nwk_dna}" "$(dirname "${file_busco_grampa_dna}")" "${file_busco_grampa_dna}" || exit $?
  gg_artifact_record "${busco_grampa_dna_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="BUSCO-based Grampa analysis for the polyploidization history with BUSCO protein trees"
disable_if_no_input_file "run_busco_dupaware_grampa_pep" "${file_dated_species_tree}"
busco_grampa_pep_needs_update=0
gg_artifact_contract_init busco_grampa_pep_provenance_args "genome_evolution_busco_grampa_pep" "all_buscos" "${genome_evolution_provenance_dir}/busco.grampa_pep.json"
busco_grampa_pep_provenance_args+=(
  --input "rooted_tree_directory=${dir_busco_rooted_nwk_pep}"
  --input "species_tree=${file_dated_species_tree}"
  --optional-output "summary=${file_busco_grampa_pep}"
  --optional-output "best_tree=${file_busco_grampa_pep%/*}/best_mul_tree.nwk"
  --optional-output "checks=${file_busco_grampa_pep%/*}/grampa_checknums.txt"
  --optional-output "detail=${file_busco_grampa_pep%/*}/grampa_det.txt"
  --optional-output "scores=${file_busco_grampa_pep%/*}/grampa_out.txt"
  --optional-output "model=${file_busco_grampa_pep%/*}/nwkit_mul_reconcile.json"
  --optional-output "prepared_species=${file_busco_grampa_pep%/*}/grampa_input_species_tree.nwk"
  --optional-output "prepared_genes=${file_busco_grampa_pep%/*}/grampa_input_gene_trees.nwk"
  --optional-output "gene_names=${file_busco_grampa_pep%/*}/busco_genetree_filenames.txt"
  --parameter "h1=${grampa_h1}"
  --parameter "engine=nwkit-mul-reconcile-v1" --parameter "nwkit_identity=${genome_nwkit_identity}"
  --input "input_adapter=${gg_support_dir}/prepare_mul_reconcile.py"
  --input "summary_adapter=${gg_support_dir}/parse_grampa.py"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
  --parameter "maps=1"
  --parameter "absence_when_no_valid_gene_trees=valid"
)
if [[ -n "${species_label_map_tsv}" ]]; then
  busco_grampa_pep_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
grampa_locus_provenance busco_grampa_pep_provenance_args "${file_busco_grampa_pep%/*}"
gg_artifact_prepare_stage busco_grampa_pep_needs_update run_busco_dupaware_grampa_pep "${busco_grampa_pep_provenance_args[@]}" || exit $?
if [[ ${busco_grampa_pep_needs_update} -eq 1 && ${run_busco_dupaware_grampa_pep} -eq 1 ]]; then
  genome_evolution_storage_require_native_paths || exit $?
  gg_step_start "${task}"
  busco_grampa "${dir_busco_rooted_nwk_pep}" "$(dirname "${file_busco_grampa_pep}")" "${file_busco_grampa_pep}" || exit $?
  gg_artifact_record "${busco_grampa_pep_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi
# shellcheck shell=bash
# Sourced by gg_genome_evolution_core.sh.

task="Orthogroup-based Grampa analysis for polyploidization history"
orthogroup_grampa_needs_update=0
gg_artifact_contract_init orthogroup_grampa_provenance_args "genome_evolution_orthogroup_grampa" "selected_orthogroups" "${genome_evolution_provenance_dir}/orthogroup.grampa.json"
orthogroup_grampa_provenance_args+=(
  --input "selected_gene_counts=${file_orthogroup_genecount_selected}"
  --input "species_tree=${file_dated_species_tree}"
  --input-gene-family-subdir "rooted_trees=${gg_workspace_output_dir}/orthogroup::rooted_tree"
  --optional-output "summary=${file_orthogroup_grampa}"
  --optional-output "best_tree=${file_orthogroup_grampa%/*}/best_mul_tree.nwk"
  --optional-output "checks=${file_orthogroup_grampa%/*}/grampa_checknums.txt"
  --optional-output "detail=${file_orthogroup_grampa%/*}/grampa_det.txt"
  --optional-output "scores=${file_orthogroup_grampa%/*}/grampa_out.txt"
  --optional-output "model=${file_orthogroup_grampa%/*}/nwkit_mul_reconcile.json"
  --optional-output "prepared_species=${file_orthogroup_grampa%/*}/grampa_input_species_tree.nwk"
  --optional-output "prepared_genes=${file_orthogroup_grampa%/*}/grampa_input_gene_trees.nwk"
  --optional-output "gene_names=${file_orthogroup_grampa%/*}/busco_genetree_filenames.txt"
  --parameter "min_gene_count=${min_gene_orthogroup_grampa}"
  --parameter "max_gene_count=${max_gene_orthogroup_grampa}"
  --parameter "h1=${grampa_h1}"
  --parameter "engine=nwkit-mul-reconcile-v1" --parameter "nwkit_identity=${genome_nwkit_identity}"
  --input "input_adapter=${gg_support_dir}/prepare_mul_reconcile.py"
  --input "summary_adapter=${gg_support_dir}/parse_grampa.py"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
  --parameter "maps=1"
  --parameter "absence_when_no_valid_gene_trees=valid"
)
if [[ -n "${species_label_map_tsv}" ]]; then
  orthogroup_grampa_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
grampa_locus_provenance orthogroup_grampa_provenance_args "${file_orthogroup_grampa%/*}"
gg_artifact_prepare_stage orthogroup_grampa_needs_update run_orthogroup_grampa "${orthogroup_grampa_provenance_args[@]}" || exit $?
if [[ ${orthogroup_grampa_needs_update} -eq 1 && ${run_orthogroup_grampa} -eq 1 ]]; then
  gg_step_start "${task}"

  og_ids=()
  mapfile -t og_ids < <(
    python -c 'import pandas,sys; d=pandas.read_csv(sys.argv[1],sep="\t",header=0); ids=d.loc[(d["Total"]>=int(sys.argv[2]))&(d["Total"]<=int(sys.argv[3])),"Orthogroup"].astype(str).tolist(); print("\n".join(ids))' \
      "${file_orthogroup_genecount_selected}" "${min_gene_orthogroup_grampa}" "${max_gene_orthogroup_grampa}"
  )
  dir_og_rooted_tree_effective="${dir_og_rooted_tree}"
  orthogroup_grampa_work_dir=$(mktemp -d "${dir_tmp}/tmp.orthogroup_grampa.XXXXXX")
  orthogroup_grampa_family_ids="${orthogroup_grampa_work_dir}/family_ids.txt"
  orthogroup_grampa_materialized="${orthogroup_grampa_work_dir}/materialized"
  orthogroup_grampa_indir="${orthogroup_grampa_work_dir}/input"
  cleanup_orthogroup_grampa_tmp() {
    local target="${orthogroup_grampa_work_dir:-}"
    case "${target}" in
      "${dir_tmp}/tmp.orthogroup_grampa."*)
        rm -rf -- "${target}"
        ;;
      "")
        ;;
      *)
        echo "Refusing to remove unexpected orthogroup GRAMPA temporary directory: ${target}" >&2
        ;;
    esac
    orthogroup_grampa_work_dir=""
  }
  if [[ -d "${gg_workspace_output_dir}/orthogroup/.gg_store" || -d "${gg_workspace_output_dir}/orthogroup/.gg_archives" ]]; then
    printf "%s\n" "${og_ids[@]}" > "${orthogroup_grampa_family_ids}"
    python "${gg_support_dir}/gene_family_output_store.py" materialize-families \
      --root "${gg_workspace_output_dir}/orthogroup" \
      --mode orthogroup \
      --family-id-file "${orthogroup_grampa_family_ids}" \
      --destination-root "${orthogroup_grampa_materialized}" \
      --subdirs rooted_tree
    dir_og_rooted_tree_effective="${orthogroup_grampa_materialized}/rooted_tree"
    orthogroup_grampa_indir="${dir_og_rooted_tree_effective}"
  else
    file_names=()
    mapfile -t file_names < <(gg_find_file_basenames "${dir_og_rooted_tree_effective}")
    mkdir -p "${orthogroup_grampa_indir}"
    for file_name in "${file_names[@]}"; do
      for og_id in "${og_ids[@]}"; do
        if gg_orthogroup_file_matches_id "${file_name}" "${og_id}"; then
          cp_out "${dir_og_rooted_tree_effective}"/"${file_name}" "${orthogroup_grampa_indir}"
          mapfile -t og_ids < <(printf "%s\n" "${og_ids[@]}" | grep -v -Fx -- "${og_id}" || true)
          break
        fi
      done
    done
  fi
  echo "Number of selected rooted trees: $(gg_find_file_basenames "${orthogroup_grampa_indir}" | wc -l)"
  busco_grampa "${orthogroup_grampa_indir}" "$(dirname "${file_orthogroup_grampa}")" "${file_orthogroup_grampa}" || exit $?
  cleanup_orthogroup_grampa_tmp
  gg_artifact_record "${orthogroup_grampa_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

fi # sequence/tree producer stages
if [[ -s "${file_dated_species_tree}" ]]; then
  python "${gg_support_dir}/mcmctree_status.py" warn --tree "${file_dated_species_tree}" \
    --status "${file_dated_species_tree}.convergence.json"
fi

if [[ ${run_cafe} -eq 1 ]]; then
  if [[ -s "${file_orthogroup_copy_number}" ]]; then
    disable_if_no_input_file "run_cafe" "${file_orthogroup_copy_number}" "${file_dated_species_tree}"
  else
    disable_if_no_input_file "run_cafe" "${file_orthogroup_genecount_selected}" "${file_dated_species_tree}"
  fi
fi
if [[ ${run_orthogroup_copy_number_trait_pgls} -eq 1 ]]; then
  if [[ -s "${file_orthogroup_copy_number}" ]]; then
    disable_if_no_input_file "run_orthogroup_copy_number_trait_pgls" "${file_orthogroup_copy_number}" "${file_dated_species_tree}" "${file_trait}"
  else
    disable_if_no_input_file "run_orthogroup_copy_number_trait_pgls" "${file_orthogroup_genecount_selected}" "${file_dated_species_tree}" "${file_trait}"
  fi
fi

if [[ ${run_orthogroup_copy_number_trait_selection} -eq 1 ]]; then
  if [[ -z "${orthogroup_copy_number_trait_selection_folds}" ]]; then
    echo "orthogroup_copy_number_trait_selection_folds is required for nested group CV. Exiting."
    exit 1
  fi
  if [[ "${orthogroup_copy_number_trait_selection_folds}" != /* ]]; then
    orthogroup_copy_number_trait_selection_folds="${gg_workspace_dir}/${orthogroup_copy_number_trait_selection_folds}"
  fi
  disable_if_no_input_file "run_orthogroup_copy_number_trait_selection" "${file_dated_species_tree}" "${file_trait}" "${orthogroup_copy_number_trait_selection_folds}"
fi

task="Orthogroup copy-number matrix preparation"
run_orthogroup_copy_number_stage=0
if [[ ${run_cafe} -eq 1 || ${run_orthogroup_copy_number_trait_pgls} -eq 1 || ${run_orthogroup_copy_number_trait_selection} -eq 1 || ${run_copy_number_quality_diagnostics} -eq 1 ]]; then
  run_orthogroup_copy_number_stage=1
fi
copy_number_manifest="${genome_evolution_provenance_dir}/orthogroup.copy_number.json"
copy_number_needs_update=0
gg_artifact_contract_init copy_number_provenance_args "orthogroup_copy_number" "all_orthogroups" "${copy_number_manifest}"
copy_number_provenance_args+=(
  --input "selected_gene_counts=${file_orthogroup_genecount_selected}"
  --input "dated_species_tree=${file_dated_species_tree}"
  --output "copy_number=${file_orthogroup_copy_number}"
  --parameter "max_size_differential=${orthogroup_copy_number_max_size_differential}"
)
if [[ ${run_orthogroup_copy_number_stage} -eq 1 || -e "${copy_number_manifest}" ||
  "${artifact_stale_policy:-stop}" == rebuild || "${artifact_legacy_policy:-adopt}" != adopt ]]; then
  # gg-cache-guard: audited - preflight for adoption or explicit stale reuse; provenance decides reuse below.
  if [[ -e "${file_orthogroup_copy_number}" && (
    ( ! -e "${copy_number_manifest}" && "${artifact_legacy_policy:-adopt}" == adopt ) ||
    ( ${run_orthogroup_copy_number_stage} -eq 1 && -e "${copy_number_manifest}" && "${artifact_stale_policy:-stop}" == reuse )
  ) ]]; then
    python "${gg_support_dir}/prepare_orthogroup_copy_number.py" \
      --genecount "${file_orthogroup_genecount_selected}" \
      --dated_species_tree "${file_dated_species_tree}" \
      --validate-only || exit $?
  fi
  gg_artifact_prepare_stage copy_number_needs_update run_orthogroup_copy_number_stage "${copy_number_provenance_args[@]}" || exit $?
fi
if [[ ${copy_number_needs_update} -eq 1 && ${run_orthogroup_copy_number_stage} -eq 1 ]]; then
  gg_step_start "${task}"
  (
    ensure_parent_dir "${dir_orthogroup_copy_number}" || exit $?
    copy_number_work_dir=$(mktemp -d "${dir_orthogroup_copy_number}.work.XXXXXX") || exit $?
    trap 'rm -rf -- "${copy_number_work_dir}"' EXIT
    python "${gg_support_dir}/prepare_orthogroup_copy_number.py" \
      --genecount "${file_orthogroup_genecount_selected}" \
      --dated_species_tree "${file_dated_species_tree}" \
      --output_dir "${copy_number_work_dir}/results" \
      --max_size_differential "${orthogroup_copy_number_max_size_differential}" || exit $?
    mv_out_replace_dir "${copy_number_work_dir}/results" "${dir_orthogroup_copy_number}"
  ) || exit $?
  gg_artifact_record "${copy_number_provenance_args[@]}"
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

task='CAFE analysis'
cafe_needs_update=0
gg_artifact_contract_init cafe_provenance_args "cafe" "all_orthogroups" "${genome_evolution_provenance_dir}/cafe.json"
cafe_provenance_args+=(
  --input "copy_number=${file_orthogroup_copy_number}"
  --input "dated_species_tree=${file_dated_species_tree}"
  --output "ancestral_tree=${dir_cafe_output}/Gamma_asr.tre"
  --output "ancestral_counts=${dir_cafe_output}/Gamma_count.tab"
  --output "branch_changes=${dir_cafe_output}/Gamma_change.tab"
  --output "branch_probabilities=${dir_cafe_output}/Gamma_branch_probabilities.tab"
  --output "family_results=${dir_cafe_output}/Gamma_family_results.txt"
  --output "summary_all=${file_cafe_summary_all_pdf}"
  --output "summary_significant=${file_cafe_summary_significant_pdf}"
  --parameter "gamma_categories=${n_gamma_cats_cafe}"
  --parameter "pvalue=0.05"
)
# Keep the native inference contract separate from rendering. A failed plot
# must not delete a completed CAFE fit or force the optimizer to run again.
# Existing aggregate manifests are still checked before adopting a substage.
if [[ -s "${genome_evolution_provenance_dir}/cafe.json" ]]; then
  gg_artifact_prepare_stage cafe_needs_update run_cafe "${cafe_provenance_args[@]}" || exit $?
fi
cafe_inference_manifest="${genome_evolution_provenance_dir}/cafe.inference.json"
cafe_inference_needs_update=0
gg_artifact_contract_init cafe_inference_provenance_args "cafe_inference" "all_orthogroups" "${cafe_inference_manifest}"
cafe_inference_provenance_args+=(
  --input "copy_number=${file_orthogroup_copy_number}"
  --input "dated_species_tree=${file_dated_species_tree}"
  --output "ancestral_tree=${dir_cafe_output}/Gamma_asr.tre"
  --output "ancestral_counts=${dir_cafe_output}/Gamma_count.tab"
  --output "branch_changes=${dir_cafe_output}/Gamma_change.tab"
  --output "branch_probabilities=${dir_cafe_output}/Gamma_branch_probabilities.tab"
  --output "family_results=${dir_cafe_output}/Gamma_family_results.txt"
  --parameter "gamma_categories=${n_gamma_cats_cafe}"
  --parameter "pvalue=0.05"
)
if [[ ${run_cafe} -eq 1 || -e "${cafe_inference_manifest}" ||
  "${artifact_stale_policy:-stop}" == rebuild || "${artifact_legacy_policy:-adopt}" != adopt ]]; then
  # A manifest-free native fit must also match this input before it can be
  # adopted. Generic artifact adoption alone establishes no scientific identity.
  # gg-cache-guard: audited - validation-only preflight; file presence never establishes reuse here.
  if [[ (
    ( ! -e "${cafe_inference_manifest}" && "${artifact_legacy_policy:-adopt}" == adopt ) ||
    ( ${run_cafe} -eq 1 && -e "${cafe_inference_manifest}" && "${artifact_stale_policy:-stop}" == reuse )
  ) && -e "${dir_cafe_output}/Gamma_asr.tre" && -e "${dir_cafe_output}/Gamma_count.tab" && -e "${dir_cafe_output}/Gamma_change.tab" && -e "${dir_cafe_output}/Gamma_branch_probabilities.tab" && -e "${dir_cafe_output}/Gamma_family_results.txt" ]]; then
    python "${gg_support_dir}/validate_cafe_outputs.py" \
      --copy-number "${file_orthogroup_copy_number}" \
      --tree "${file_dated_species_tree}" \
      --output-dir "${dir_cafe_output}" || exit $?
  fi
  gg_artifact_prepare_stage cafe_inference_needs_update run_cafe "${cafe_inference_provenance_args[@]}" || exit $?
fi
if [[ ${run_cafe} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_dir "${dir_cafe}"
  if [[ ${cafe_inference_needs_update} -eq 1 ]]; then
    (
      cafe_work_dir=$(mktemp -d "${dir_cafe}/.inference.XXXXXXXX") || exit $?
      trap 'rm -rf -- "${cafe_work_dir}"' EXIT
      cafe5 \
        --infile "${file_orthogroup_copy_number}" \
        --tree "${file_dated_species_tree}" \
        --n_gamma_cats "${n_gamma_cats_cafe}" \
        --pvalue 0.05 \
        --cores "${GG_TASK_CPUS}" \
        --output_prefix "${cafe_work_dir}/results" || exit $?
      python "${gg_support_dir}/validate_cafe_outputs.py" \
        --copy-number "${file_orthogroup_copy_number}" \
        --tree "${file_dated_species_tree}" \
        --output-dir "${cafe_work_dir}/results" || exit $?
      mv_out_replace_dir "${cafe_work_dir}/results" "${dir_cafe_output}"
    ) || exit $?
    gg_artifact_record "${cafe_inference_provenance_args[@]}"
  else
    echo "Reusing saved CAFE inference. Skipping CAFE run."
  fi

  cafe_plots_needs_update=0
  gg_artifact_contract_init cafe_plot_provenance_args "cafe_plots" "all_orthogroups" "${genome_evolution_provenance_dir}/cafe.plots.json"
  cafe_plot_provenance_args+=(
    --input "ancestral_tree=${dir_cafe_output}/Gamma_asr.tre"
    --input "ancestral_counts=${dir_cafe_output}/Gamma_count.tab"
    --input "branch_changes=${dir_cafe_output}/Gamma_change.tab"
    --input "family_renderer=${gg_support_dir}/cafe_plot_each_family.r"
    --input "summary_renderer=${gg_support_dir}/cafe_plot_summary.r"
    --input "branch_renderer=${gg_support_dir}/cafe_plot_branch_id.r"
    --input "cafe_labels=${gg_support_dir}/cafe_plot_labels.R"
    --input "species_labels=${gg_support_dir}/tree_label_formatting.R"
    --output "summary_all=${file_cafe_summary_all_pdf}"
    --output "summary_significant=${file_cafe_summary_significant_pdf}"
    --optional-output "family_plots=${dir_cafe}/each_family_plot"
    --optional-output "summary_plots=$(dirname "${file_cafe_summary_all_pdf}")"
  )
  cafe_family_plot_dir="${dir_cafe}/each_family_plot"
  cafe_plot_storage_args=(--kind cafe_plots --root "${dir_cafe}"
    --producer-lock-token "${genome_evolution_storage_lock_token}")
  if [[ -d "${cafe_family_plot_dir}" && -e "${cafe_family_plot_dir}.zip" ]]; then
    # Finish a conversion interrupted after publication of its recovery form.
    cafe_plot_conversion=pack
    if [[ "${genome_evolution_storage_mode}" != zip ]]; then
      cafe_plot_conversion=materialize
    fi
    python "${gg_support_dir}/directory_output_store.py" "${cafe_plot_conversion}" "${cafe_plot_storage_args[@]}" || exit $?
  fi
  gg_artifact_prepare_stage cafe_plots_needs_update run_cafe "${cafe_plot_provenance_args[@]}" || exit $?
  # Resolve the previous ZIP before replacing a stale publication or requesting raw output.
  if [[ -e "${cafe_family_plot_dir}.zip" || -L "${cafe_family_plot_dir}.zip" ]] && \
      [[ ${cafe_plots_needs_update} -eq 1 || "${genome_evolution_storage_mode}" != zip ]]; then
    python "${gg_support_dir}/directory_output_store.py" materialize "${cafe_plot_storage_args[@]}" || exit $?
  fi
  if [[ ${cafe_plots_needs_update} -eq 1 ]]; then
    if [[ -d "${cafe_family_plot_dir}" ]]; then
      rm -rf -- "${cafe_family_plot_dir}"
    fi
    if ! Rscript "${gg_support_dir}/cafe_plot_each_family.r" \
      "${dir_cafe_output}/Gamma_asr.tre" \
      "${dir_cafe_output}/Gamma_count.tab" \
      "${dir_cafe_output}/Gamma_change.tab" \
      "${cafe_family_plot_dir}" \
      "${GG_TASK_CPUS}"; then
      echo "Error in Rscript cafe_plot_each_family.r. Exiting."
      exit 1
    fi
    if [[ -d "$(dirname "${file_cafe_summary_all_pdf}")" ]]; then
      rm -rf -- "$(dirname "${file_cafe_summary_all_pdf}")"
    fi
    Rscript "${gg_support_dir}/cafe_plot_summary.r" \
      "${dir_cafe_output}/Gamma_asr.tre" \
      "${dir_cafe_output}/Gamma_change.tab" \
      "$(dirname "${file_cafe_summary_all_pdf}")"
    Rscript "${gg_support_dir}/cafe_plot_branch_id.r" \
      "${dir_cafe_output}/Gamma_asr.tre" \
      "$(dirname "${file_cafe_summary_all_pdf}")"
  else
    echo "CAFE plots verified. Skipping rendering."
  fi
  if [[ "${genome_evolution_storage_mode}" == zip ]]; then
    python "${gg_support_dir}/directory_output_store.py" pack "${cafe_plot_storage_args[@]}" || exit $?
  fi
  if [[ ${cafe_plots_needs_update} -eq 1 ]]; then
    gg_artifact_record "${cafe_plot_provenance_args[@]}"
  fi
  if [[ ${cafe_needs_update} -eq 1 || ${cafe_inference_needs_update} -eq 1 || ${cafe_plots_needs_update} -eq 1 || ! -s "${genome_evolution_provenance_dir}/cafe.json" ]]; then
    gg_artifact_record "${cafe_provenance_args[@]}"
  fi
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

task="Orthogroup copy-number trait PGLS"
disable_if_no_input_file "run_orthogroup_copy_number_trait_pgls" "${file_orthogroup_copy_number}" "${file_dated_species_tree}" "${file_trait}"
copy_number_pgls_needs_update=0
gg_artifact_contract_init copy_number_pgls_provenance_args "orthogroup_copy_number_trait_pgls" "all_orthogroups" "${genome_evolution_provenance_dir}/orthogroup.copy_number_trait_pgls.json"
copy_number_pgls_provenance_args+=(
  --input "copy_number=${file_orthogroup_copy_number}"
  --input "dated_species_tree=${file_dated_species_tree}"
  --input "trait_table=${file_trait}"
  --input "adapter=${gg_support_dir}/orthogroup_copy_number_trait_pgls.r"
  --parameter "engine=nwkit_regress"
  --parameter "predictor_transform=log1p"
  --parameter "trait_schema_present=$([[ -f "${file_trait}.schema.json" ]] && echo 1 || echo 0)"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --parameter "model=brownian"
  --parameter "covariance_estimator=family-specific-REML-or-ML"
  --parameter "measurement_error_model=none"
  --output "matrix=${file_orthogroup_copy_number_matrix}"
  --output "pgls=${file_orthogroup_copy_number_trait_pgls}"
  --output "trait_selection=${dir_orthogroup_copy_number_trait_pgls}/trait_selection.tsv"
  --output "summary_plot=${file_orthogroup_copy_number_trait_pgls_summary_pdf}"
  --output "significant=${file_orthogroup_copy_number_trait_pgls_significant}"
  --output "summary_svg=${file_orthogroup_copy_number_trait_pgls_summary_pdf%.pdf}.svg"
  --parameter "response_families=${orthogroup_copy_number_trait_response_families}"
  --parameter "trait=${orthogroup_copy_number_trait}"
  --parameter "min_species=${orthogroup_copy_number_trait_min_species}"
  --parameter "family_ids=${orthogroup_copy_number_trait_family_ids}"
  --parameter "max_families=${orthogroup_copy_number_trait_max_families}"
  --parameter "p_adjust_method=${orthogroup_copy_number_trait_p_adjust_method}"
  --parameter "alpha=${orthogroup_copy_number_trait_alpha}"
  --parameter "plot_top_n=${orthogroup_copy_number_trait_plot_top_n}"
)
gg_artifact_add_input_if_present copy_number_pgls_provenance_args "trait_schema" "${file_trait}.schema.json"
copy_number_pgls_provenance_args+=(--input "trait_schema_adapter=${gg_support_dir}/species_trait_schema.py")
gg_artifact_add_input_if_present copy_number_pgls_provenance_args "family_file" "${orthogroup_copy_number_trait_family_file}"
gg_artifact_add_input_if_present copy_number_pgls_provenance_args "trait_metadata" "${file_trait}.metadata.json"
copy_number_pgls_provenance_args+=(--input "trait_contract=${gg_support_dir}/species_trait_contract.py"
  --input "gbif_contract=${gg_support_dir}/gbif_observations.py"
  --output "selected_traits=${dir_orthogroup_copy_number_trait_pgls}/selected_species_traits.tsv"
  --output "selected_trait_metadata=${dir_orthogroup_copy_number_trait_pgls}/selected_species_traits.tsv.metadata.json"
  --output "selected_trait_schema=${dir_orthogroup_copy_number_trait_pgls}/selected_species_traits.tsv.schema.json"
  --output "trait_input_audit=${dir_orthogroup_copy_number_trait_pgls}/species_trait_input.json")
gg_artifact_prepare_stage copy_number_pgls_needs_update run_orthogroup_copy_number_trait_pgls "${copy_number_pgls_provenance_args[@]}" || exit $?
if [[ ${copy_number_pgls_needs_update} -eq 1 && ${run_orthogroup_copy_number_trait_pgls} -eq 1 ]]; then
  gg_step_start "${task}"
  ensure_dir "${dir_orthogroup_copy_number_trait_pgls}"
  if ! Rscript "${gg_support_dir}/orthogroup_copy_number_trait_pgls.r" \
    --file_orthogroup_copy_number="${file_orthogroup_copy_number}" \
    --file_sptree="${file_dated_species_tree}" \
    --file_trait="${file_trait}" \
    --outdir="${dir_orthogroup_copy_number_trait_pgls}" \
    --response_families="${orthogroup_copy_number_trait_response_families}" \
    --trait="${orthogroup_copy_number_trait}" \
    --min_species="${orthogroup_copy_number_trait_min_species}" \
    --family_ids="${orthogroup_copy_number_trait_family_ids}" \
    --family_file="${orthogroup_copy_number_trait_family_file}" \
    --max_families="${orthogroup_copy_number_trait_max_families}" \
    --p_adjust_method="${orthogroup_copy_number_trait_p_adjust_method}" \
    --alpha="${orthogroup_copy_number_trait_alpha}" \
    --plot_top_n="${orthogroup_copy_number_trait_plot_top_n}" \
    --verbose=0; then
    echo "Error in Rscript orthogroup_copy_number_trait_pgls.r. Exiting."
    exit 1
  fi
  gg_artifact_record "${copy_number_pgls_provenance_args[@]}"
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi


task="Orthogroup copy-number trait selection"
dir_orthogroup_copy_number_trait_selection="${dir_orthogroup_copy_number}/trait_selection"
disable_if_no_input_file "run_orthogroup_copy_number_trait_selection" "${file_orthogroup_copy_number}" "${file_dated_species_tree}" "${file_trait}" "${orthogroup_copy_number_trait_selection_folds}"
copy_number_selection_needs_update=0
gg_artifact_contract_init copy_number_selection_provenance_args "orthogroup_copy_number_trait_selection" "all_orthogroups" "${genome_evolution_provenance_dir}/orthogroup.copy_number_trait_selection.json"
copy_number_selection_provenance_args+=(
  --input "copy_number=${file_orthogroup_copy_number}"
  --input "dated_species_tree=${file_dated_species_tree}"
  --input "trait_table=${file_trait}"
  --input "adapter=${gg_support_dir}/orthogroup_copy_number_trait_selection.py"
  --output-logical-directory "selection_bundle=${dir_orthogroup_copy_number_trait_selection}"
  --parameter "predictor_transform=log1p"
  --parameter "trait_schema_present=$([[ -f "${file_trait}.schema.json" ]] && echo 1 || echo 0)"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --parameter "response_families=${orthogroup_copy_number_trait_response_families}"
  --parameter "trait=${orthogroup_copy_number_trait}"
  --parameter "family_ids=${orthogroup_copy_number_trait_family_ids}"
  --parameter "max_families=${orthogroup_copy_number_trait_max_families}"
  --parameter "strengths=${orthogroup_copy_number_trait_selection_strengths}"
  --parameter "l1_ratios=${orthogroup_copy_number_trait_selection_l1_ratios}"
  --parameter "prediction=${orthogroup_copy_number_trait_selection_prediction}"
)
gg_artifact_add_input_if_present copy_number_selection_provenance_args "folds" "${orthogroup_copy_number_trait_selection_folds}"
gg_artifact_add_input_if_present copy_number_selection_provenance_args "trait_schema" "${file_trait}.schema.json"
copy_number_selection_provenance_args+=(--input "trait_schema_adapter=${gg_support_dir}/species_trait_schema.py")
gg_artifact_add_input_if_present copy_number_selection_provenance_args "family_file" "${orthogroup_copy_number_trait_family_file}"
gg_artifact_add_input_if_present copy_number_selection_provenance_args "trait_metadata" "${file_trait}.metadata.json"
copy_number_selection_provenance_args+=(--input "trait_contract=${gg_support_dir}/species_trait_contract.py" --input "gbif_contract=${gg_support_dir}/gbif_observations.py")
gg_artifact_prepare_stage copy_number_selection_needs_update run_orthogroup_copy_number_trait_selection "${copy_number_selection_provenance_args[@]}" || exit $?
if [[ ${copy_number_selection_needs_update} -eq 1 && ${run_orthogroup_copy_number_trait_selection} -eq 1 ]]; then
  gg_step_start "${task}"
  python "${gg_support_dir}/orthogroup_copy_number_trait_selection.py" \
    --copy-number "${file_orthogroup_copy_number}" \
    --tree "${file_dated_species_tree}" \
    --traits "${file_trait}" \
    --folds "${orthogroup_copy_number_trait_selection_folds}" \
    --trait "${orthogroup_copy_number_trait}" \
    --response-families "${orthogroup_copy_number_trait_response_families}" \
    --family-ids "${orthogroup_copy_number_trait_family_ids}" \
    --family-file "${orthogroup_copy_number_trait_family_file}" \
    --max-families "${orthogroup_copy_number_trait_max_families}" \
    --strengths "${orthogroup_copy_number_trait_selection_strengths}" \
    --l1-ratios "${orthogroup_copy_number_trait_selection_l1_ratios}" \
    --prediction "${orthogroup_copy_number_trait_selection_prediction}" \
    --outdir "${dir_orthogroup_copy_number_trait_selection}" || exit $?
  gg_artifact_record "${copy_number_selection_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Copy-number BUSCO quality diagnostics and trait correlations"
quality_needs_update=0
dir_copy_number_quality="${dir_orthogroup_copy_number}/quality_diagnostics"
quality_busco_args=()
quality_cafe_args=()
quality_pgls_args=()
quality_trait_args=()
gg_artifact_contract_init quality_provenance_args "copy_number_quality_diagnostics" "all_orthogroups" "${genome_evolution_provenance_dir}/orthogroup.quality_diagnostics.json"
quality_provenance_args+=(
  --input "copy_number=${file_orthogroup_copy_number}"
  --input "dated_species_tree=${file_dated_species_tree}"
  --input "adapter=${gg_support_dir}/copy_number_quality_diagnostics.r"
  --input "pgls_adapter=${gg_support_dir}/orthogroup_copy_number_trait_pgls.r"
  --input "busco_parser=${gg_support_dir}/busco_quality_metadata.py"
  --input "species_labeling=${gg_support_dir}/species_labeling.py"
  --input "trait_schema_adapter=${gg_support_dir}/species_trait_schema.py"
  --input "trait_contract=${gg_support_dir}/species_trait_contract.py"
  --input "gbif_contract=${gg_support_dir}/gbif_observations.py"
  --output-logical-directory "quality_bundle=${dir_copy_number_quality}"
  --parameter "nwkit_identity=${genome_nwkit_identity}"
  --parameter "busco_table=${copy_number_quality_busco_table}"
  --parameter "trait=${orthogroup_copy_number_trait}"
  --parameter "response_families=${orthogroup_copy_number_trait_response_families}"
  --parameter "trait_schema_present=$([[ -f "${file_trait}.schema.json" ]] && echo 1 || echo 0)"
  --parameter "trait_metadata_present=$([[ -f "${file_trait}.metadata.json" ]] && echo 1 || echo 0)"
  --parameter "min_species=${orthogroup_copy_number_trait_min_species}"
  --parameter "family_ids=${orthogroup_copy_number_trait_family_ids}"
  --parameter "max_families=${orthogroup_copy_number_trait_max_families}"
  --parameter "alpha=${orthogroup_copy_number_trait_alpha}"
  --parameter "high_completeness=${copy_number_quality_high_completeness}"
  --parameter "correlation_method=${copy_number_quality_correlation_method}"
  --parameter "sensitivity=${copy_number_quality_sensitivity}"
  --parameter "p_adjust=BH_all_planned_per_analysis_variant"
  --parameter "predictor_transform=log1p"
)
if [[ "${copy_number_quality_busco_table}" == "auto" ]]; then
  quality_busco_args+=(--busco_short_dir="${dir_species_busco_short}")
  gg_artifact_add_input_if_present quality_provenance_args "busco_short_directory" "${dir_species_busco_short}"
else
  if [[ "${copy_number_quality_busco_table}" != /* ]]; then
    copy_number_quality_busco_table="${gg_workspace_dir}/${copy_number_quality_busco_table}"
  fi
  quality_busco_args+=(--file_busco="${copy_number_quality_busco_table}")
  quality_provenance_args+=(--input "busco_table=${copy_number_quality_busco_table}")
fi
if [[ -s "${file_trait}" ]]; then
  quality_trait_args+=(--file_trait="${file_trait}")
  quality_provenance_args+=(--input "trait_table=${file_trait}")
  gg_artifact_add_input_if_present quality_provenance_args "trait_schema" "${file_trait}.schema.json"
  gg_artifact_add_input_if_present quality_provenance_args "trait_metadata" "${file_trait}.metadata.json"
fi
if [[ ${run_cafe} -eq 1 ]]; then
  quality_cafe_args+=(--file_cafe_results="${dir_cafe_output}/Gamma_family_results.txt")
  quality_provenance_args+=(--input "cafe_family_results=${dir_cafe_output}/Gamma_family_results.txt")
fi
if [[ ${run_orthogroup_copy_number_trait_pgls} -eq 1 ]]; then
  quality_pgls_args+=(--file_pgls_results="${file_orthogroup_copy_number_trait_pgls}")
  quality_provenance_args+=(--input "pgls_results=${file_orthogroup_copy_number_trait_pgls}")
fi
gg_artifact_add_input_if_present quality_provenance_args "family_file" "${orthogroup_copy_number_trait_family_file}"
gg_artifact_prepare_stage quality_needs_update run_copy_number_quality_diagnostics "${quality_provenance_args[@]}" || exit $?
if [[ ${quality_needs_update} -eq 1 && ${run_copy_number_quality_diagnostics} -eq 1 ]]; then
  gg_step_start "${task}"
  Rscript "${gg_support_dir}/copy_number_quality_diagnostics.r" \
    --file_sptree="${file_dated_species_tree}" \
    --file_copy_number="${file_orthogroup_copy_number}" \
    --outdir="${dir_copy_number_quality}" \
    --trait="${orthogroup_copy_number_trait}" \
    --response_families="${orthogroup_copy_number_trait_response_families}" \
    --family_ids="${orthogroup_copy_number_trait_family_ids}" \
    --family_file="${orthogroup_copy_number_trait_family_file}" \
    --max_families="${orthogroup_copy_number_trait_max_families}" \
    --min_species="${orthogroup_copy_number_trait_min_species}" \
    --alpha="${orthogroup_copy_number_trait_alpha}" \
    --high_threshold="${copy_number_quality_high_completeness}" \
    --correlation_method="${copy_number_quality_correlation_method}" \
    --sensitivity="${copy_number_quality_sensitivity}" \
    "${quality_busco_args[@]}" "${quality_trait_args[@]}" "${quality_cafe_args[@]}" "${quality_pgls_args[@]}" || exit $?
  gg_artifact_record "${quality_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="GO enrichment analysis"
go_enrichment_extra_args=()
if [[ "${go_enrichment_method}" == event_all_go ]]; then
  # gg-cache-guard: audited - required frozen input validation, not an output reuse decision.
  if [[ ${run_go_enrichment} -eq 1 && ( -z "${go_fixed_universe_file}" || "${go_fixed_universe_file}" != /* || ! -s "${go_fixed_universe_file}" ) ]]; then
    echo "event_all_go requires an existing absolute go_fixed_universe_file created by --freeze-event-go-universe." >&2
    exit 1
  fi
  go_enrichment_extra_args+=("${go_fixed_universe_file}")
fi
disable_if_no_input_file "run_go_enrichment" "${dir_cafe_output}/Gamma_change.tab" "${dir_cafe_output}/Gamma_branch_probabilities.tab" "${file_gene_id}" "${file_go_annotation}"
go_enrichment_needs_update=0
gg_artifact_contract_init go_enrichment_provenance_args "cafe_go_enrichment" "${target_branch_go:-unset}" "${genome_evolution_provenance_dir}/cafe.go_enrichment.json"
go_enrichment_provenance_args+=(
  --input "branch_changes=${dir_cafe_output}/Gamma_change.tab"
  --input "branch_probabilities=${dir_cafe_output}/Gamma_branch_probabilities.tab"
  --input "gene_ids=${file_gene_id}"
  --optional-output "significant_enrichment=${file_go_enrichment_significant}"
  --parameter "target_branch=${target_branch_go}"
  --parameter "change_direction=${change_direction_go}"
  --parameter "go_category=${go_category}"
  --parameter "absence_when_no_significant_terms=valid"
)
go_enrichment_provenance_args+=(
  --input "adapter=${gg_support_dir}/cafe_go_enrichment.r"
  --parameter "method=${go_enrichment_method}"
  --parameter "annotation_species=${annotation_species_resolved}"
)
if [[ "${go_enrichment_method}" == cafe_branch_flags* ]]; then
  go_enrichment_provenance_args+=(
    --parameter "family_alpha=${go_family_alpha}"
    --parameter "go_hypothesis_scope=${go_enrichment_method}"
    --parameter "branch_flags_contract=native_cafe_output_flags_v1"
    --parameter "branch_probability_cutoff=0.05"
    --parameter "other_branch_rule=no_flagged_change_of_either_sign"
    --input "family_results=${dir_cafe_output}/Gamma_family_results.txt"
    --input "ancestral_tree=${dir_cafe_output}/Gamma_asr.tre"
    --output "family_branch_flags=${dir_go_enrichment}/family_branch_flags.tsv"
    --output "branch_flags_metadata=${dir_go_enrichment}/branch_flags_metadata.tsv"
    --output "all_enrichment=${file_go_enrichment_significant%_significant_go.tsv}_all_go.tsv"
  )
fi
if [[ "${go_enrichment_method}" == event_all_go ]]; then
  go_enrichment_provenance_args+=(
    --parameter "go_hypothesis_scope=all_annotated_cafe_eligible_background_go"
    --parameter "event_GO_adjustment=BH_within_requested_branch_and_direction"
    --parameter "tarone_alpha=0.05"
    --parameter "tarone_variant=Tarone_1990_min_k_with_M(k)_le_k_strict_pmin_and_P"
    --output "all_enrichment=${file_go_enrichment_significant%_significant_go.tsv}_all_go.tsv"
    --output "tarone_significant=${file_go_enrichment_significant%_significant_go.tsv}_tarone_significant_go.tsv"
    --output "event_all_go_metadata=${dir_go_enrichment}/event_all_go_metadata.tsv"
  )
  gg_artifact_add_input_if_present go_enrichment_provenance_args "fixed_event_go_universe" "${go_fixed_universe_file}"
fi
gg_artifact_add_input_if_present go_enrichment_provenance_args "go_annotation" "${file_go_annotation}"
gg_artifact_prepare_stage go_enrichment_needs_update run_go_enrichment "${go_enrichment_provenance_args[@]}" || exit $?
if [[ ${go_enrichment_needs_update} -eq 1 && ${run_go_enrichment} -eq 1 ]]; then
  gg_step_start "${task}"
  rm -f -- "${file_go_enrichment_significant}"
  ensure_dir "$(dirname "${file_go_enrichment_significant}")"
  if ! Rscript "${gg_support_dir}/cafe_go_enrichment.r" \
    "${dir_cafe_output}/Gamma_change.tab" \
    "${dir_cafe_output}/Gamma_branch_probabilities.tab" \
    "${file_gene_id}" \
    "${file_go_annotation}" \
    "$(dirname "${file_go_enrichment_significant}")" \
    "${target_branch_go}" \
    "${change_direction_go}" \
    "${go_category}" \
    "${go_enrichment_method}" \
    "${go_family_alpha}" \
    "${annotation_species_resolved}" \
    "${go_enrichment_extra_args[@]}"; then
    echo "Error in Rscript cafe_go_enrichment.r. Exiting."
    exit 1
  fi
  gg_artifact_record "${go_enrichment_provenance_args[@]}"
  echo "$(date): End: ${task}"
else
  gg_step_skip "${task}"
fi

if [[ ${delete_tmp_dir} -eq 1 ]]; then
  if [[ -d "${dir_tmp}" && -n "${dir_tmp:-}" && "${dir_tmp}" != "/" ]]; then
    echo "Removing tmp directory: ${dir_tmp}"
    rm -rf -- "${dir_tmp}"
  elif [[ -n "${dir_tmp:-}" && "${dir_tmp}" == "/" ]]; then
    echo "Refusing to delete unsafe tmp directory: '${dir_tmp}'"
  fi
fi

echo "$(date): end"
