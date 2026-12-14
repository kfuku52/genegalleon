#!/usr/bin/env bash

# Scheduler header notes:
# - Keep sections ordered as SLURM -> UGE -> PBS across entrypoints.
# - Update job name, CPU count, memory, walltime, log paths, and working directory together.
# - UGE resources default to SHIROKANE AGE; SLURM/PBS site-specific lines remain examples.

# SLURM
# Common parameters: job name, cores per task, memory per core, walltime, log files, and working directory.
#SBATCH -J gg_gene_summary
#SBATCH -c 4
#SBATCH --mem-per-cpu=16G
#SBATCH -t 1-00:00:00
#SBATCH --output=gg_gene_summary_entrypoint.sh_%j.out
#SBATCH --error=gg_gene_summary_entrypoint.sh_%j.err
#SBATCH --chdir=.
#SBATCH --ignore-pbs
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
#$ -l s_vmem=16G
#$ -l ljob

## PBS
# Common parameters: shell, CPU count, total memory, and exported environment.
#PBS -S /bin/bash
#PBS -l ncpus=4
#PBS -l mem=64G
# Site-specific queue example.
#PBS -q small
#PBS -V

# Number of parallel batch jobs ("-t 1-N" in SGE or "--array 1-N" in SLURM):
# Fixed to 1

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
if ! gg_entrypoint_initialize "${BASH_SOURCE[0]}" 0 "gg_gene_summary"; then
  exit 1
fi
gg_entrypoint_name="gg_gene_summary_entrypoint.sh"

### Start: Modify this block to tailor your analysis ###

# Gene-family source
orthogroup_catalog_name="Orthogroups_filtered" # Named selected-catalog directory below output/orthofinder; keep the original name to retain legacy behavior.
orthogroup_summary_selection="" # Optional file with one completed orthogroup ID per line. A scoped run writes its own database and HGT outputs.
orthogroup_summary_attempt="" # Optional 32-digit lowercase hexadecimal identity for a separate scoped attempt.
orthogroup_summary_producer_inputs="" # Optional immutable historical producer input archive for a scoped summary.
orthogroup_summary_audit_scope="auto" # New scoped DBs verify their analysis inputs. Set full for complete family delivery.
orthogroup_summary_archive_verification="tracked" # Scoped summary ZIP verification. Set sha256 to re-read all member bytes.
orthogroup_summary_database_source="" # Audited database as previous-attempt:audit-result-sha256:database-manifest-sha256.
orthogroup_summary_resume_hgt="0" # Reopen this scoped HGT attempt and reuse outputs that pass native provenance checks.
gene_family_source="${gene_family_source:-query2family}" # query2family|orthogroup; selects which gene-family output source to summarize.

# Workflow flags
run_species_taxonomy="${run_species_taxonomy:-1}" # Resolve NCBI taxonomic ranks and plot them on the available species tree or an NCBI taxonomy tree.
run_family_completion_summary="${run_family_completion_summary:-1}" # Generate per-family completion/alignment summary tables.
run_presence_absence_summary="${run_presence_absence_summary:-1}" # Generate species x gene-family presence/absence and copy-number matrices.
run_gene_family_database_build="${run_gene_family_database_build:-0}" # Prepare or refresh gg_orthogroup.db for the selected source.
gene_family_database_reconciliation="${gene_family_database_reconciliation:-0}" # Import GeneRax XML separately from LCA statistics.
run_reconciliation_summary="${run_reconciliation_summary:-0}" # Read-only downstream branch loss/retention and evidence integration.
run_gene_annotation_database="${run_gene_annotation_database:-0}" # Preserve native per-gene annotation columns and GO tuples in a versioned copy of the family DB.
gene_annotation_manifest="" # SHA-bound per-species annotation sources, model and family contracts.
reconciliation_species_tree="" # Complete rooted Newick tree required for XML import.
reconciliation_method_manifest="" # Optional method/family provenance and gene-model contract JSON.
reconciliation_summary_config="" # SHA-bound targets/evidence JSON; docs/gene-reconciliation-summary.md.
run_csubst_scan_aa_change_summary="${run_csubst_scan_aa_change_summary:-0}" # Generate CSUBST scan AA-change summary tables and plots from gg_orthogroup.db.
run_csubst_scan_candidate_sites="${run_csubst_scan_candidate_sites:-0}" # Package scan candidates and focused csubst sites reports by min_support.
run_hgt_candidate_summary="${run_hgt_candidate_summary:-0}" # Summarize GeneRax-first HGT candidate evidence from gg_orthogroup.db.
run_hgt_summary_plots="${run_hgt_summary_plots:-0}" # Generate HGT overview, taxonomy-flow, transfer-tree, and per-family HGT tree plots.
run_hgt_trait_focus="${run_hgt_trait_focus:-1}" # With HGT summaries enabled, return category-1 results per trait, tip and homogeneous internal recipient branch.
run_csubst_site_convergence_summary="${run_csubst_site_convergence_summary:-0}" # Run site-level convergence screening for the selected source.

# Taxonomic annotation parameters
taxonomy_species_tree="auto" # Species-tree Newick path, or auto to discover a selected tree before using NCBI taxonomy.
taxonomy_ranks="all" # all includes every available NCBI lineage rank; alternatively use a comma-separated list. Per-species missing ranks remain blank.
taxonomy_plot_clades=0 # Set to 1 to draw clade columns; tables and NHX retain clades either way.
taxonomy_taxid_map="" # Optional TSV with species and taxid columns for explicit taxonomy corrections.
taxonomy_taxid_override="" # One explicit species:TaxID correction for a scheduled run.

# Output and shared summary parameters
summary_output_dir="${summary_output_dir:-auto}" # Output directory for source-specific gene summaries.

# CSUBST scan summary support parameters
csubst_scan_summary_min_unit_support="${csubst_scan_summary_min_unit_support:-2}" # Inclusive support_unit_count bound for filtered summary views; 0 disables the condition.
csubst_scan_summary_min_lineage_support="${csubst_scan_summary_min_lineage_support:-0}" # Inclusive support_lineage_count bound (foreground IDs); 0 disables the condition.

# CSUBST scan candidate-site parameters
csubst_scan_candidate_sites_min_support="${csubst_scan_candidate_sites_min_support:-5}" # Lowest post-hoc unit threshold; 0 generates one ZIP without the unit condition.
csubst_scan_candidate_sites_min_lineage_support="${csubst_scan_candidate_sites_min_lineage_support:-0}" # Independent foreground-lineage support bound for candidate ZIPs; 0 disables the condition.
csubst_scan_candidate_sites_probability_column="${csubst_scan_candidate_sites_probability_column:-q_rate_enrichment_asymptotic_support_filtered}" # BH-FDR from analytical P after both unit and foreground-lineage support bounds.
csubst_scan_candidate_sites_probability_threshold="${csubst_scan_candidate_sites_probability_threshold:-0.05}" # Inclusive cutoff applied after support-filtered BH correction.
csubst_scan_candidate_sites_max_candidates="${csubst_scan_candidate_sites_max_candidates:-0}" # Maximum candidates per threshold ZIP; 0 keeps all selected candidates.
csubst_scan_candidate_sites_pdb="${csubst_scan_candidate_sites_pdb:-none}" # none|besthit; optional csubst protein-structure search for unique candidates.

# Gene-family species-tree presence/absence parameters
presence_absence_species_tree="${presence_absence_species_tree:-auto}" # Species tree path, or auto to use query2family/species_tree outputs.
presence_absence_species_tree_ci="${presence_absence_species_tree_ci:-auto}" # Dated species-tree CI path, or auto to use mcmctree_95CI.nhx when available.
presence_absence_species_tree_support="${presence_absence_species_tree_support:-auto}" # Species tree with numeric branch-support labels, or auto to use species_tree outputs.
presence_absence_busco_table="${presence_absence_busco_table:-auto}" # BUSCO full-table directory or species summary table for the right-side stacked bars, or auto to use workspace outputs.
presence_absence_include_incomplete="${presence_absence_include_incomplete:-0}" # Include query files without stat_branch as NA columns.
presence_absence_heatmap_value="${presence_absence_heatmap_value:-presence}" # presence|copy_number for the PDF/SVG heatmap fill.
presence_absence_evidence_layout="${presence_absence_evidence_layout:-band}" # band|rail|glyph|off; band preserves the continuous center of pre-duplication glyphs.
presence_absence_glyph_height="${presence_absence_glyph_height:-fill}" # compact|fill; fill divides each species row among the lanes of each family.
presence_absence_ortholog_basis="${presence_absence_ortholog_basis:-reference_species}" # reference_species|query_gene|both; choose the anchor unit for query2family ortholog plots.
presence_absence_dup_conf_score_threshold="${presence_absence_dup_conf_score_threshold:-0}" # 0 disables extra candidates; flag cross-species D-MRCA pairs with duplication confidence score <= a positive threshold in orange.
presence_absence_plot_width="${presence_absence_plot_width:-7.2}" # Width in inches for the presence/absence summary plot.
presence_absence_max_families="${presence_absence_max_families:-auto}" # Maximum plotted families; auto means all query2family queries and first 100 orthogroups. Use 0/all for no cap.
presence_absence_family_ids="${presence_absence_family_ids:-}" # Optional comma/space-separated family IDs to plot, overriding the default subset.
presence_absence_family_file="${presence_absence_family_file:-}" # Optional file listing family IDs to plot, one ID per line or first column.
presence_absence_family_manifest="${presence_absence_family_manifest:-}" # Ordered saved-family sources, query files or anchor species, and optional HOG membership; see docs/presence-absence.md.
presence_absence_query_metadata="${presence_absence_query_metadata:-}" # TSV with family_id, query_id, source_species, and optional tree_species.
presence_absence_mark_terminal_losses="${presence_absence_mark_terminal_losses:-1}" # 1 marks GeneRax-inferred terminal losses in ortholog plots.
presence_absence_loss_table="${presence_absence_loss_table:-}" # Optional query-gene loss TSV override with family_id, species, and anchor_cds_fasta_id.
presence_absence_query_selection="${presence_absence_query_selection:-all}" # all|closest; closest conservatively replaces redundant farther-source queries.
presence_absence_target_species="${presence_absence_target_species:-}" # Species-tree tip used to rank original query source species in closest mode.
presence_absence_selection_species="${presence_absence_selection_species:-}" # Comma-separated species whose exact ortholog union is preserved; empty means all family species.
presence_absence_query_label="${presence_absence_query_label:-id}" # id|label for query-anchor column labels; identifiers remain unchanged.
presence_absence_label_map="${presence_absence_label_map:-}" # Display-only TSV with kind (family|column), id, label.
presence_absence_taxonomy="${presence_absence_taxonomy:-off}" # off, auto, or a species_lineage.tsv path.
presence_absence_taxonomy_groups="${presence_absence_taxonomy_groups:-}" # Comma-separated NCBI ancestor TaxIDs for the group column.
presence_absence_taxonomy_ranks="${presence_absence_taxonomy_ranks:-auto}" # auto or comma-separated NCBI ranks.
presence_absence_focus_species="${presence_absence_focus_species:-}" # Comma-separated plotted species to outline.
presence_absence_legend_columns="${presence_absence_legend_columns:-auto}" # auto|1|2|3 for the ortholog glyph legend.

# HGT parameters
hgt_summary_use_taxonomy_db="${hgt_summary_use_taxonomy_db:-1}" # Resolve UniProt best-hit taxonomic distances with the local ETE taxonomy DB when available.
hgt_summary_contamination_dir="${hgt_summary_contamination_dir:-}" # Optional directory containing species_cds_contamination_removal_tsv files; empty auto-detects the workspace default. An explicit missing directory or malformed TSV stops HGT scoring.
hgt_summary_taxonomy_flow_rank="${hgt_summary_taxonomy_flow_rank:-phylum}" # Taxonomic rank used to collapse recipient/best-hit lineages in the flow plot.
hgt_summary_taxonomy_flow_max_categories="${hgt_summary_taxonomy_flow_max_categories:-12}" # Maximum recipient and best-hit categories retained before collapsing to Other.
hgt_summary_species_tree="${hgt_summary_species_tree:-auto}" # Species-tree Newick path for the directed HGT transfer plot; auto searches standard workspace outputs.
hgt_summary_species_trait="${hgt_summary_species_trait:-auto}" # auto uses input/species_trait/species_trait.tsv; none disables tip traits.
hgt_summary_focus_event_tsv="${hgt_summary_focus_event_tsv:-auto}" # auto uses native event rows; a project-filtered event TSV preserves that cohort for trait focus.
hgt_summary_focus_event_gene_tsv="${hgt_summary_focus_event_gene_tsv:-auto}" # auto uses native event-gene links; an enriched TSV retains project annotations and quality flags.
hgt_summary_focus_filter_audit_tsv="${hgt_summary_focus_filter_audit_tsv:-}" # Optional event-level direction/support audit (TSV or TSV.gz) for upstream filtering-flow counts.
hgt_summary_focus_context_annotations_tsv="${hgt_summary_focus_context_annotations_tsv:-}" # Optional exact per-gene best-hit names, organisms and kingdom-to-genus ranks.
hgt_summary_focus_nonself_taxonomy_tsv="${hgt_summary_focus_nonself_taxonomy_tsv:-}" # Optional precomputed MMseqs2 taxonomy TSV with the query species excluded. Empty uses the original classification.
hgt_summary_focus_require_shared_pfam="${hgt_summary_focus_require_shared_pfam:-1}" # Require a shared query Pfam in a bilateral scaffold-supported event-gene pair.
hgt_summary_focus_allow_both_no_pfam="${hgt_summary_focus_allow_both_no_pfam:-0}" # Allow two explicitly searched/no-hit genes; missing records never qualify.
hgt_summary_focus_min_shared_pfam_coverage="${hgt_summary_focus_min_shared_pfam_coverage:-0.5}" # Shared-domain query coverage on both proteins of the same pair, inclusive fraction.
hgt_summary_focus_require_length_ratio="${hgt_summary_focus_require_length_ratio:-1}" # Require measured shorter/longer protein length ratio in the same bilateral event-gene pair, independently of Pfam.
hgt_summary_focus_min_length_ratio="${hgt_summary_focus_min_length_ratio:-0.5}" # Inclusive minimum shorter/longer protein length ratio; missing/nonpositive lengths cannot pass.
hgt_summary_focus_direction_filter="${hgt_summary_focus_direction_filter:-off}" # off|custom; any and the two legacy Arthropoda presets remain supported. Opt-in after pair filters, before trait selection.
hgt_summary_focus_direction_rules="${hgt_summary_focus_direction_rules:-}" # JSON donor/recipient selectors; used only with direction_filter=custom.
hgt_summary_focus_species_taxonomy="${hgt_summary_focus_species_taxonomy:-auto}" # auto uses output/species_taxonomy/species_taxonomy.tsv for direction and focal donor-origin review.
hgt_summary_transfer_tree_max_edges="${hgt_summary_transfer_tree_max_edges:-200}" # Maximum mapped donor-recipient edges drawn in the transfer plot; 0 draws all.
hgt_summary_transfer_arrow_alpha="${hgt_summary_transfer_arrow_alpha:-0.55}" # Transfer-arrow opacity (0 transparent; 1 opaque).
hgt_summary_plot_scope="${hgt_summary_plot_scope:-all}" # all|focused; focused renders only trait-focused reports and preserves global candidate tables.
hgt_summary_plot_workers="${hgt_summary_plot_workers:-auto}" # Bounded by allocated CPUs and 8 GiB per concurrent family plot.
hgt_summary_tree_width_mm="${hgt_summary_tree_width_mm:-60}" # Minimum tree data-panel width in mm; PDF width is automatic.
hgt_summary_promoter_bp="${hgt_summary_promoter_bp:-2000}" # Promoter length used when re-rendering FIMO panels in HGT tree plots.
hgt_summary_fimo_qvalue="${hgt_summary_fimo_qvalue:-0.05}" # FIMO q-value threshold used when re-rendering HGT tree plots.
hgt_summary_output_dir="${hgt_summary_output_dir:-auto}" # HGT output directory; auto is source-specific.

# CSUBST site convergence parameters
csubst_site_arity_range="${csubst_site_arity_range:-2-10}" # Branch-combination arity range to scan.
csubst_site_trait="${csubst_site_trait:-all}" # Trait column name(s) to analyze, or "all".
csubst_site_skip_lower_order="${csubst_site_skip_lower_order:-yes}" # Skip lower-order combinations once higher-order hits are retained.
csubst_site_min_fg_stem_ratio="${csubst_site_min_fg_stem_ratio:-0.5}" # Minimum fraction of foreground branches that must be stem branches.
csubst_site_min_ocn_any2spe="${csubst_site_min_ocn_any2spe:-1.8}" # Minimum OCNany2spe cutoff for candidate combinations.
csubst_site_min_omega_c_any2spe="${csubst_site_min_omega_c_any2spe:-3.0}" # Minimum omegaCany2spe cutoff for candidate combinations.
csubst_site_min_ocn_cod="${csubst_site_min_ocn_cod:-0}" # Minimum OCNCoD cutoff for candidate combinations.
csubst_site_max_candidates_per_arity="${csubst_site_max_candidates_per_arity:-100}" # Maximum number of combinations retained per arity K.
csubst_site_max_candidates_per_orthogroup="${csubst_site_max_candidates_per_orthogroup:-0}" # Top OCNany2spe combinations per orthogroup per K; 0 is unlimited.
csubst_site_nonsyn_recode="${csubst_site_nonsyn_recode:-}" # Optional CSUBST recoding override; empty uses GG_COMMON_CSUBST_NONSYN_RECODE.
csubst_site_trait_file="${csubst_site_trait_file:-auto}" # Trait table path, or auto to use the workspace default.
csubst_site_orthofinder_dir="${csubst_site_orthofinder_dir:-auto}" # OrthoFinder result directory, or auto to detect it from the workspace.
csubst_site_output_dir="${csubst_site_output_dir:-auto}" # Output directory for convergence results; auto is source-specific.

### End: Modify this block to tailor your analysis ###

source "${gg_support_dir}/gg_util.sh"
gg_apply_registered_env_overrides "${gg_entrypoint_name}"
forward_config_vars_to_container_env "${gg_entrypoint_name}"
gg_export_var_to_container_env_if_set "PYMOL_HEADLESS"
gg_export_var_to_container_env_if_set "QT_QPA_PLATFORM"
if ! gg_entrypoint_prepare_container_runtime 0; then
  exit 1
fi
gg_entrypoint_activate_container_runtime

gg_entrypoint_enter_workspace
gg_runtime_core_script="$(gg_prepare_entrypoint_runtime_snapshot "${gg_entrypoint_name}" "${gg_core_dir}/gg_gene_summary_core.sh")"
gg_run_container_shell_script "${gg_container_image_path}" "${gg_runtime_core_script}"
gg_require_versions_dump "${gg_entrypoint_name}"

echo "$(date): Ending"
