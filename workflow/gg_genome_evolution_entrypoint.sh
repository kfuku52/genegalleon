#!/usr/bin/env bash

# Scheduler header notes:
# - Keep sections ordered as SLURM -> UGE -> PBS across entrypoints.
# - Update job name, CPU count, memory, walltime, log paths, and array size together.
# - UGE resources default to SHIROKANE AGE; SLURM/PBS site-specific lines remain examples.

# SLURM
# Common parameters: job name, cores per task, memory per core, walltime, log files, and working directory.
#SBATCH -J gg_genome_evolution
#SBATCH -c 16
#SBATCH --mem-per-cpu=4G
#SBATCH -t 14-00:00:00
#SBATCH --output=gg_genome_evolution_entrypoint.sh_%j.out
#SBATCH --error=gg_genome_evolution_entrypoint.sh_%j.err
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
#$ -pe def_slot 16
#$ -l s_vmem=4G
#$ -l ljob

## PBS
# Common parameters: shell, CPU count, total memory, and exported environment.
#PBS -S /bin/bash
#PBS -l ncpus=4
#PBS -l mem=32G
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
if ! gg_entrypoint_initialize "${BASH_SOURCE[0]}" 1 "gg_genome_evolution"; then
  exit 1
fi
gg_entrypoint_name="gg_genome_evolution_entrypoint.sh"

### Start: Modify this block to tailor your analysis ###

# Input-preparation workflow flags
run_species_taxonomy=1 # Resolve NCBI taxonomic ranks and plot them on the available species tree or an NCBI taxonomy tree.
run_cds_translation=1 # Internal helper for temporary protein FASTA generation when protein mode falls back to species_cds.

# Species-tree workflow flags
run_species_busco=1 # Run the shared multi-species BUSCO stage used for species-tree marker discovery and BUSCO-based genome-evolution analyses.
run_build_species_busco_summary=1 # Build the shared BUSCO summary table used by species-tree and BUSCO-based genome-evolution stages.
run_extract_species_tree_fasta=1 # Extract per-ortholog FASTA files for species-tree reconstruction.
run_individual_mafft=1 # Align individual species-tree ortholog sets with MAFFT.
run_individual_trimal=1 # Trim individual species-tree ortholog alignments.
run_concat_alignment=1 # Concatenate selected species-tree ortholog alignments.
run_concat_iqtree_protein=1 # Build a concatenated protein species tree with IQ-TREE.
run_concat_iqtree_dna=1 # Build a concatenated DNA species tree with IQ-TREE.
run_individual_iqtree_pep=1 # Build per-ortholog protein trees for ASTRAL input.
run_individual_iqtree_dna=1 # Build per-ortholog DNA trees for ASTRAL input.
run_astral_pep=1 # Infer a protein species tree with ASTRAL.
run_astral_dna=1 # Infer a DNA species tree with ASTRAL.
run_plot_species_trees=1 # Plot the available candidate species trees and, independently, the selected tree with per-species BUSCO bars when those inputs exist.
species_tree_plot_only=0 # Verify the existing tree artifacts and run only the species-tree plots in species_tree mode.
run_constrained_tree=1 # Add divergence-time calibration constraints to the selected undated species tree for IQ2MC/MCMCTree.
run_plot_constrained_tree=1 # Plot node-wise divergence-time constraint ranges in constrained.nwk.
run_mcmctree1=1 # Run IQ2MC parameter-estimation/MCMCTree preparation step.
run_mcmctree2=1 # Run the main MCMCTree dating step and export dated species-tree outputs.
run_convert_tree_format=1 # Convert dated species trees into downstream exchange formats.
run_plot_mcmctreer=1 # Plot the MCMCTree dated species tree as a publication-style summary figure.

# Orthogroup and species-protein QC workflow flags
run_orthofinder=1 # Run OrthoFinder to infer orthogroups from the configured species CDS/protein inputs.
run_species_omark=0 # Run OMArk proteome quality assessment for each species using shared protein inputs.
run_build_species_omark_summary=1 # Build the shared OMArk summary table for species-wise proteome quality assessment.
run_og_selection=1 # Select orthogroups that pass gene-count, alignment, and annotation filters for downstream analyses.
run_orthogroup_method_comparison=1 # Plot comparison among orthogroup/species-tree inference methods.
run_single_copy_ortholog_decay_plot=1 # Log10 rarefaction curves with SD for all, selected, non-missing, and strictly single-copy orthogroups.

# Genome-evolution workflow flags
genome_evolution_mode="all" # all|species_tree|orthogroups|orthogroup_selection|synteny|subgenome|wgd; orthogroups audits existing tree contracts and stops after inference/selection; orthogroup_selection audits frozen inference before reselection; synteny/subgenome/wgd leave tree/orthogroup stages untouched.
run_pairwise_synteny=0 # Opt in to pairwise JCVI/MCscan in all mode; always enabled in synteny mode.
run_wgd_ssd=0 # Experimental native count scan plus unquota synteny/Ks evidence; enabled in wgd mode.
wgd_genomes_file="" # Optional workspace/input/wgd_genomes.tsv; no known WGD events are required.
wgd_species_tree="" # Default: existing dated species tree, otherwise the undated tree.
wgd_counts_file="" # Default: unfiltered OrthoFinder GeneCount table; count-dependent prefilters are not modeled.
wgd_members_file="" # Default: matching unfiltered OrthoFinder membership table.
wgd_count_bootstrap=199 # Refit null simulations and calibrate the maximum over searched branches/times.
wgd_count_bootstrap_workers=1 # Optional NWKIT parallel null refits; each worker needs fit memory and one CPU.
wgd_count_bootstrap_checkpoint="" # Optional file outside stage outputs to resume interrupted null refits.
wgd_count_fit_checkpoint="" # Optional persistent file to resume the observed background and branch fits.
wgd_count_scan_workers=1 # NWKIT parallel candidate fits and relaxed-background gamma categories.
wgd_count_memory_gb=0 # Job-wide memory target in GiB for NWKIT relaxed fits. Zero uses automatic batching.
wgd_count_family_batch_size=0 # Maximum families per relaxed likelihood block. Zero chooses automatically.
wgd_count_joint_refine=0 # Reconsider pulse positions and adjacent branches during joint selection.
wgd_count_joint_null_draws=0 # Repeat complete relaxed searches under a no-additional-WGD null.
wgd_count_joint_search=exhaustive # Set screened to rank joint additions before full marginal AIC refits.
wgd_count_joint_screen_branches=24 # Number of branches fully refitted first per screened search round.
wgd_count_max_joint_events=1 # Values above 1 enable joint WGD selection with relaxed rates.
wgd_count_relaxed_hyper_iterations=0 # Relaxed background update limit. Zero uses the NWKIT default.
wgd_count_copy_number_cap=0 # Cap each observed and simulated species-by-family count. Zero disables the cap.
wgd_count_copy_number_cap_mode="clip" # clip: exact at the cap. censored: at least the cap (positive cap required).
wgd_count_background_adequacy_draws=0 # Optional count-mode model checks, 0 or >=4; independent of WGD P-values.
wgd_count_detection_tsv="" # Optional known per-species copy detection probabilities for count mode.
wgd_count_og_detection="" # Empty disables the split. Use estimate or control on the same held-out OG panel.
wgd_count_og_panel_fraction=0.2 # Fraction of unfiltered families reserved before root filtering in either OG mode.
wgd_count_busco_detection="" # Set complete or complete+fragmented for BUSCO sensitivity analysis.
wgd_count_busco_manifest="" # Reviewed leaf-to-final-proteome and BUSCO short-summary TSV.
wgd_count_rate_model="" # Set relaxed for partially pooled branch rates with wgd_count_bootstrap=0.
wgd_count_rate_groups_tsv="" # Optional complete branch-to-background-rate-group table for count mode.
wgd_count_fixed_events_tsv="" # Optional fixed background genome events in count mode; scan the other branches.
wgd_count_overlay_table="" # Prior NWKIT count candidates to draw alongside duplication-score evidence.
wgd_count_overlay_model="" # Model JSON from the same count scan; required with its candidate table.
wgd_count_event_fractions="" # Optional comma-separated fractions from the branch parent; NWKIT default otherwise.
wgd_count_family_gamma_shape="" # Gamma shape (initial value in relaxed mode), or none for equal rates.
wgd_alpha=0.05 # Cutoff for conditional bootstrap P or branch-adjusted genome association P.
wgd_gene_trees_file="" # Optional rooted *_root.nwk ZIP; selects duplication-score mode.
wgd_age_weighting="auto" # Prefer calibrated ages for self-synteny with rooted trees. Use off for legacy or required to insist.
wgd_block_hierarchy="auto" # Genome-wise primary screen. 0 for age score, 1 to require the fit, quality to add the quality slope.
wgd_block_permutations=0 # Experimental block association and held-out refit. Draws per OG fold, 0 disables.
wgd_duplication_taxon_holdout=0 # Audit branch scores after excluding each species; requires rooted gene trees.
wgd_duplication_coverage_audit=0 # Audit duplication scores after projecting away taxa missing from each family.
wgd_duplication_root_audit=0 # Audit votes possible with a different root on the same topology.
wgd_duplication_copy_split_audit=0 # Audit reciprocal species retention and both copy-tree daughter splits.
wgd_duplication_family_panels=0 # Number of disjoint panels for a family-score sensitivity audit; 0 disables.
wgd_depth_reference_mode="if_available" # Weighted automatic depth with rooted trees and genomes. auto requires it, manual uses supplied anchors only.
wgd_depth_genomes_file="" # Optional auto-mode species/BED/protein TSV for precomputed self screens.
wgd_depth_synteny_file="" # Directed anchor manifest. In auto mode, reuse only comparisons selected by the screen.
wgd_cross_synteny_file="" # Optional sparse self/cross BED and direct-anchor manifest (duplication-score mode).
wgd_cross_orientation_audit=0 # Audit coverage/support after reversing the cross-anchor window reference.
wgd_cross_two_region_holdout=0 # Audit all two-region deletions when there are at most 10,000 combinations.
wgd_cross_window_offset=0 # Optional shift in the 100-gene window grid for boundary sensitivity (0-99).
wgd_cross_require_unique_phase=0 # Require concordant-only four-copy paths to support synteny.
wgd_cross_require_both_orientations=0 # Require identical unique paths in both references; needs both orientation and unique-phase audits.
wgd_cross_ks_cds_file="" # Optional species/CDS manifest for rate-corrected cross-block age checks.
wgd_cross_ks_reuse_summary="" # Optional newline-separated summary.json paths from completed runs for exact alignment reuse.
wgd_max_ks_quartets=0 # Optional maximum four-copy dS comparisons per branch and species pair; 0 disables.
wgd_max_ks_outgroup_families=0 # Optional common-outgroup dS sensitivity family cap per branch and species.
wgd_max_terminal_ks_families=0 # Optional block-balanced family cap per species for terminal self-anchor dS.
wgd_ks_component_holdout=0 # Show the point-median range after excluding any one linked copy component.
wgd_ks_sister_panels=0 # Compare alternative sister species on one family set; needs common-outgroup dS enabled.
wgd_ks_rooted_copies=0 # Compare rooted copy topologies on a shared five-sequence alignment; needs dS quartets.
wgd_cross_ks_method="yn00" # Alternate dS sensitivity: gy94 or gy94-regularized; do not mix methods.
wgd_cross_tree_support_file="" # Optional GeneRax UFBoot tree ZIP for duplication and paired cross-block support diagnostics.
wgd_min_cross_windows=3 # Minimum observable windows and, for support, concordant windows and distinct families per pair.
wgd_min_duplication_score=0.01 # Minimum supporting / eligible families in duplication-score mode.
wgd_ks_bootstrap=199 # Shared-family bootstrap draws for dS diagnostics; primary intervals use order statistics.
wgd_seed=1 # Reproducible random seed for sampling and model calibration.
wgd_max_pairs=5000 # Self-anchor cap per species; cross-block cap per branch and focal species.
wgd_max_ks_families=500 # Single-copy family cap (per species pair for cross-block age checks).
wgd_max_count_families=10000 # Uniform root-clade-present count family sample (0 keeps all eligible families).
wgd_diagonal_bound=300 # Same-chromosome self-scan exclusion in gene ranks.
wgd_min_coverage=0.2 # Experimental minimum branch-matched anchor gene coverage, not a WGD probability.
wgd_min_blocks=3 # Minimum branch-matched self blocks per supporting species.
wgd_max_states=256 # State doubling must converge; exceeding this ceiling fails the model fit.
wgd_max_iterations=200 # Optimizer iterations per numerical start.
wgd_multiplicity=2 # Run a separate analysis with 3 for a triplication alternative.
run_subgenome_dominance=0 # Analyse independently assigned homoeologs and callable outgroup retention loci.
subgenome_manifest="" # Default: workspace/input/subgenome_analyses.tsv; see docs/subgenome-dominance.md.
subgenome_bootstrap_replicates=2000 # Nonoverlapping block bootstrap replicates for confidence intervals.
subgenome_permutation_replicates=100000 # Null draws when exact block sign flips exceed the state ceiling.
subgenome_exact_max_states=262144 # Maximum integer-DP states or entries per meet-in-the-middle half.
subgenome_seed=1 # Reproducible random seed for subgenome statistics.
subgenome_plot_config="" # Optional JSON styling and multi-species display filters; see docs/subgenome-dominance.md.
synteny_plot_only=0 # Verify and reuse completed synteny analysis, then regenerate changed plots.
run_self_fractionation_bias=0 # Incorporate completed mode=self LOCUSKIT array results by validating and building a multi-species summary.
run_busco_dupaware_extract_fasta=0 # Extract duplicate-aware BUSCO ortholog FASTA files from genome annotations.
run_busco_dupaware_mafft=0 # Align duplicate-aware BUSCO ortholog FASTA files with MAFFT.
run_busco_dupaware_trimal=0 # Trim duplicate-aware BUSCO ortholog alignments.
run_busco_dupaware_iqtree_dna=0 # Build duplicate-aware BUSCO DNA gene trees with IQ-TREE.
run_busco_dupaware_iqtree_pep=0 # Build duplicate-aware BUSCO protein gene trees with IQ-TREE.
reconciliation_duplication_cost=1.5 # Duplication weight for species-tree-assisted rooting.
reconciliation_loss_cost=1 # Implied-loss weight for species-tree-assisted rooting.
run_busco_dupaware_reconciliation_root_dna=0 # Root duplicate-aware BUSCO DNA trees with NWKIT LCA reconciliation.
run_busco_dupaware_reconciliation_root_pep=0 # Root duplicate-aware BUSCO protein trees with NWKIT LCA reconciliation.
run_busco_dupaware_root_dna=0 # Run standard rooting on duplicate-aware BUSCO DNA trees.
run_busco_dupaware_root_pep=0 # Run standard rooting on duplicate-aware BUSCO protein trees.
run_busco_dupaware_grampa_dna=0 # Native NWKIT MUL-tree parsimony on rooted BUSCO DNA trees; legacy flag name.
run_busco_dupaware_grampa_pep=0 # Native NWKIT MUL-tree parsimony on rooted BUSCO protein trees; legacy flag name.
run_orthogroup_grampa=1 # Native NWKIT MUL-tree parsimony; requires rooted orthogroup trees.
run_cafe=0 # Run CAFE family-size evolution analysis on selected orthogroup gene-count tables and the dated species tree.
run_orthogroup_copy_number_trait_selection=0 # Exploratory joint elastic-net selection with nested phylogenetic-group CV; no post-selection P-values.
run_orthogroup_copy_number_trait_pgls=0 # Test associations between orthogroup copy numbers and species traits with species-tree PGLS.
run_copy_number_quality_diagnostics=0 # Plot traits with BUSCO and flag quality-associated families; never automatically exclude candidates.
run_go_enrichment=0 # Run GO enrichment for branches or orthogroups selected by family-size change tests.

# Taxonomic annotation parameters
taxonomy_species_tree="auto" # Species-tree Newick path, or auto to discover a selected tree before using NCBI taxonomy.
taxonomy_ranks="all" # all includes every available NCBI lineage rank; alternatively use a comma-separated list. Per-species missing ranks remain blank.
taxonomy_plot_clades=0 # Set to 1 to draw clade columns; tables and NHX retain clades either way.
taxonomy_taxid_map="" # Optional TSV with species and taxid columns for explicit taxonomy corrections.
taxonomy_taxid_override="" # One explicit species:TaxID correction for a scheduled run.

# Shared parameters
representative_inputs="${GG_COMMON_REPRESENTATIVE_INPUTS:-}" # Optional verified refinement effective/inputs.tsv; routes CDS/protein/GFF/genome together.
input_sequence_mode="${input_sequence_mode:-${GG_COMMON_INPUT_SEQUENCE_MODE:-cds}}" # {cds,protein}; protein mode uses species_protein inputs or per-species CDS->protein translation with optional species_genetic_code/species_genetic_code.tsv overrides.
strictly_single_copy_only=0 # Restrict marker selection to strictly single-copy orthologs only.
species_tree_busco_copy_policy="single-copy" # single-copy excludes duplicated species/BUSCO cells; best-score selects one HMM-ranked representative and records its candidates (not proof of orthology).
bootstrap_params="-bb 1000 -bnni" # Extra IQ-TREE bootstrap parameters.
nucleotide_model="GTR+R4" # IQ-TREE nucleotide substitution model.
protein_model="LG+R4" # IQ-TREE protein substitution model.

# Species-tree parameters
species_tree_busco_duplicate_policy="exclude" # exclude|best_score; best_score selects one complete duplicate and records candidate decisions in busco_copy_selection.tsv.gz.
species_tree_output_storage="${species_tree_output_storage:-${GG_COMMON_SPECIES_TREE_OUTPUT_STORAGE:-zip}}" # zip|files|raw; ZIP mode archives high-file-count single-copy stage directories between uses.
species_tree_zip_compression="${species_tree_zip_compression:-${GG_COMMON_SPECIES_TREE_ZIP_COMPRESSION:-adaptive}}" # adaptive|deflate|store.
species_tree_zip_compression_level="${species_tree_zip_compression_level:-${GG_COMMON_SPECIES_TREE_ZIP_COMPRESSION_LEVEL:-6}}" # Deflate level 0-9.
undated_species_tree="astral_pep" # {iqtree_dna,iqtree_pep,astral_dna,astral_pep}; species-tree source copied to undated_species_tree.nwk for dating and downstream summaries.
species_tree_rooting="taxonomy" # taxonomy[,ncbi[,opentree,timetree...]] | outgroup,GENUS_SPECIES[,GENUS_SPECIES...] | midpoint | mad | mv; selects how species trees are rooted before dating, using taxonomy providers, explicit outgroups, or topology/branch-length rooting methods.
species_tree_topology_constraint="" # Optional Newick constraint for concatenated IQ-TREE only; empty disables constraints. Prepare with nwkit constrain or provide a reviewed tree.
species_tree_topology_constraint_scope="complete" # {complete,partial}; require all selected alignment taxa, or explicitly allow a partial backbone.
species_tree_iqtree_taxa="" # Optional text file of exact alignment IDs, one per line; select IQ-TREE rows without realigning or filtering columns.
species_busco_parallel_jobs="auto" # auto uses up to four concurrent species BUSCO jobs within GG_TASK_CPUS; set a positive integer to cap memory use.
species_busco_memory_gb_per_job=4 # Minimum tool-memory budget per concurrent BUSCO species job; parallelism is capped by GG_MEM_TOOL_GB / this value.
astral_min_tips=4 # Minimum tip count required for per-gene trees used by ASTRAL.
timetree_constraint=1 # Use TimeTree confidence intervals for species-tree dating when set to 1.
mcmctree_divergence_time_constraints_str="" # Used only when timetree_constraint=0. Example: "Arabidopsis_thaliana,Oryza_sativa,130,-|Arabidopsis_thaliana,Amborella_trichopoda,150,200"
mcmctree_calibration_manifest="" # Optional reviewed calibration TSV; overrides legacy automatic/manual selection. See docs/species-tree-calibrations.md.
run_mcmctree_calibration_diagnostics=0 # Opt in to separate prior-only/posterior and leave-calibration-out runs; never replaces the main dated tree.
mcmctree_calibration_diagnostic_chains=4 # Independent chains per calibration scenario and target distribution.
mcmctree_calibration_diagnostic_seed=1729 # Positive base seed for reproducible diagnostic chains.
mcmc_parallel_jobs=4 # Worker budget for sampling and diagnostics, capped by GG_TASK_CPUS. Sampling uses at most four workers.
mcmc_seed=1729 # First of four distinct positive seeds; recorded with each chain.
mcmc_burnin=20000 # Burn-in iterations for MCMCTree.
mcmc_burnin_percentages="" # Optional comma-separated percentages of total generations for NWKIT to test, e.g. 2.5,5,10,20,40.
mcmc_sampfreq=100 # Sampling frequency for MCMCTree.
mcmc_nsample=20000 # Minimum number of posterior samples retained per MCMCtree chain.
mcmc_max_generations="auto" # Total generation ceiling per chain including burn-in. auto uses the NWKIT ceiling.
mcmc_birth_death_sampling="1,1,0.5" # MCMCTree birth-death-sampling prior as birth,death,sampling_fraction.
mcmc_clock_model="IND" # {EQUAL, IND, CORR}; MCMCTree clock model, where EQUAL is strict-clock, IND uses independent rates, and CORR uses autocorrelated rates.

# Orthogroup and species-protein QC parameters
omark_cache_dir="" # Shared by both workflows; blank uses output/species_omark_cache.
omark_db_path="auto" # Path to the OMArk OMAmer LUCA.h5 database, or "auto" to download it under workspace/downloads/omark/.
orthogroup_catalog_name="Orthogroups_filtered" # Named selected-catalog directory below output/orthofinder; keep the original name to retain legacy behavior.
orthogroup_table="HOG" # "OG" or "HOG"; choose whether orthogroup selection starts from OrthoFinder orthogroups or hierarchical orthogroups.
orthogroup_annotation_method="mmseqs2" # blastp|mmseqs2 for representative-gene UniProt annotation in orthogroup selection.
min_num_gene=4 # Minimum total gene count required for an orthogroup.
min_num_species=2 # Minimum number of species required for an orthogroup.
max_orthofinder_core_species=50 # Maximum number of species retained in the core OrthoFinder set.
orthofinder_core_filters="busco_complete_pct:ge:80,num_seq:le:100000" # Comma-separated nwkit sample filters for two-round OrthoFinder core selection.
orthofinder_core_rank="num_seq:asc,busco_complete_pct:desc" # Comma-separated nwkit sample rank keys used after filtering.
orthofinder_core_method="max-pd" # nwkit sample method for tree-aware OrthoFinder core selection.
orthofinder_algorithm_threads="auto" # auto uses up to one eighth of GG_TASK_CPUS for memory-intensive analysis phases.
orthofinder_memory_gb_per_thread=4 # Estimated memory per OrthoFinder analysis thread; also caps explicit thread requests.
orthofinder_binary="orthofinder" # Command or executable path for the complete native OrthoFinder runtime.
orthofinder_source_manifest="" # Optional immutable source inventory for an external native runtime; recorded as a hashed inference input.
genome_parallel_jobs="auto" # Concurrent per-gene jobs; auto is capped by both CPU and tool memory.
genome_parallel_memory_gb_per_job=2 # Estimated memory per concurrent per-gene job; increase for large alignments.
min_percent_species_coverage=50 # Minimum percent species coverage required for orthogroup selection.
max_num_gene=1000 # Maximum total gene count allowed for an orthogroup.
remove_unannotated_orthogroups="yes" # {yes,no}; require a representative UniProt hit during orthogroup selection.
orthogroup_selection_prefix_sha256="" # Optional SHA256 of the previous selected count table; retain its exact family order before new families.
orthogroup_selection_prefix_name="" # Optional existing catalog name providing the SHA-bound selected-order prefix; empty uses orthogroup_catalog_name.
orthogroup_annotation_cache_name="" # Optional existing catalog name providing a full annotation table; validate native counts/membership before reuse.
orthogroup_exclude_gene_ids="" # Optional file with one exact excluded gene ID per line; preserve originals and regenerate affected annotations.
orthogroup_selection_scope_name="" # Optional existing selected catalog limiting selection to its family IDs/order; reapply all selection criteria.
orthogroup_decay_replicates=1000 # Random species subsets per species-count value for single-copy ortholog decay plotting.
orthogroup_decay_species_counts="auto" # Species-count values for single-copy ortholog decay plotting: auto, comma list, or ranges such as 1-50:5.
orthogroup_decay_seed=1 # Random seed for single-copy ortholog decay plotting.

# Genome-evolution parameters
synteny_pairs_file="" # Empty uses workspace/input/synteny_pairs.tsv; required columns: analysis_id,target_species,query_species.
synteny_sequence_mode="auto" # auto prefers species_protein, otherwise translates species_cds; protein|cds select explicitly.
synteny_cscore=0.7 # JCVI relative similarity filter, independently of existing analyses.
synteny_min_anchors=4 # Minimum anchor count in a JCVI syntenic block.
synteny_search_distance=20 # JCVI gene-rank distance used to join anchors.
synteny_minimum_mapping_fraction=1 # Required FASTA identifier mapping fraction before isoform selection.
synteny_plot_formats="pdf,svg,png" # Comma-separated output formats.
synteny_karyotype_sort="both_length" # both_length moves both tracks; order_orientation also permits display reversal; target_length|query_length fix the opposite track; target|query use dominant partners; none preserves input order.
synteny_karyotype_panels_file="" # Optional JSON combining completed comparisons into constrained multi-track diagrams; see docs/pairwise-synteny.md.
synteny_karyotype_color="chromosome" # chromosome|homoeolog; optional homoeolog gives supported 2x2 groups the same soft color.
synteny_karyotype_scale="shared" # shared uses the same width per gene and one scale bar for both species; independent normalizes each track separately.
synteny_karyotype_track_order="target-query" # Top-to-bottom display order: target-query or query-target. Analysis roles remain unchanged.
synteny_dotplot_color="orientation" # orientation|ds; ds requires matching CDS and the CDSKIT dnds estimator.
synteny_dotplot_panels_file="" # Optional JSON combining dS dotplots into a shared-scale figure; see docs/pairwise-synteny.md.
synteny_dotplot_min_length=1000000 # Dotplot includes only scaffold/chromosome assembly lengths >= this many bp; 0 disables filtering.
synteny_dotplot_sort="homoeolog" # homoeolog places supported 2x2 chromosome groups together; karyotype follows ribbon order; none preserves BED order.
synteny_ds_color_max=2 # Upper dS color limit only; values are clipped for display, never filtered.
self_fractionation_bias_table="" # Empty uses workspace/input/fractionation_bias_pairs.tsv; self analyses must first be run as gg_fractionation_bias array tasks.
min_gene_orthogroup_grampa=5 # Minimum gene count required for GRAMPA-ready orthogroups.
max_gene_orthogroup_grampa=50 # Maximum gene count allowed for GRAMPA-ready orthogroups.
grampa_h1="" # H1 for native MUL-tree search; legacy name/numbering. Empty skips these steps. Example: "2" or "x,y,z".
grampa_locus_model="" # Optional experimental DL+ILS JSON; empty keeps D+L only. Species times must be generations.
grampa_locus_species_tree="" # Required with locus model: same rooted topology, branch lengths explicitly in generations.
grampa_locus_h2="" # Optional donor scope for DL+ILS only; empty searches all supported parents.
grampa_locus_bootstrap=0 # Null replicates per point for optional DL+ILS calibration; 0 disables calibration.
grampa_locus_null_calibration="plug-in" # plug-in or grid-supremum; grid-supremum requires positive replicates.
orthogroup_copy_number_max_size_differential=9999999 # Maximum family-size difference retained in the shared orthogroup copy-number matrix.
n_gamma_cats_cafe=4 # Number of gamma categories used by CAFE.
orthogroup_copy_number_trait="all" # Ordinary traits automatically; explicitly name GBIF observed columns with metadata, or other trait column name(s).
orthogroup_copy_number_trait_selection_folds="" # Required TSV with leaf_name and fold, at least three phylogenetic groups; workspace-relative or absolute.
orthogroup_copy_number_trait_selection_strengths="1,0.1,0.01" # Positive regularization strengths explored inside nested CV.
orthogroup_copy_number_trait_selection_l1_ratios="1,0.5" # 1=lasso; values in (0,1) use elastic net.
orthogroup_copy_number_trait_selection_prediction="conditional" # conditional|fixed; plug-in predictions with training random modes or fixed effects only.
orthogroup_copy_number_trait_response_families="" # Comma-separated trait=gaussian|binomial|poisson|negative-binomial; unspecified traits use Gaussian.
orthogroup_copy_number_trait_binomial_inference="wald" # Binary test: wald|likelihood-ratio|score|null-bootstrap|score-bootstrap|conditional-ctmc|conditional-ctmc-multiple.
orthogroup_copy_number_trait_binomial_replicates=999 # Number of bootstrap samples or conditional simulations per binary trait.
orthogroup_copy_number_trait_binomial_seed=1 # Random seed shared across binary families of each trait.
orthogroup_copy_number_trait_adjustment_scope="estimable" # Use estimable or planned tests as the multiple-testing denominator.
orthogroup_copy_number_trait_min_species=4 # Minimum number of tree-matched species required for each orthogroup copy-number trait PGLS fit.
orthogroup_copy_number_trait_family_ids="" # Optional comma/space-separated orthogroup IDs to test; empty means use max_families.
orthogroup_copy_number_trait_family_file="" # Optional file listing orthogroup IDs to test.
orthogroup_copy_number_trait_max_families="all" # Maximum orthogroups tested: all|auto|0 for unlimited, or a non-negative integer.
orthogroup_copy_number_trait_p_adjust_method="BH" # P-value adjustment method passed to p.adjust for orthogroup copy-number trait PGLS.
orthogroup_copy_number_trait_alpha=0.05 # Adjusted P-value cutoff used for orthogroup_copy_number_trait_pgls.significant.tsv and summary plot guide line.
orthogroup_copy_number_trait_plot_top_n=50 # Number of strongest orthogroup copy-number trait associations shown in the summary plot.
copy_number_quality_busco_table="auto" # auto reads shared species BUSCO short summaries; otherwise a workspace-relative TSV with species and busco_complete_pct (0–100).
copy_number_quality_high_completeness=95 # Prespecified percent cutoff for the high-completeness sensitivity cohort; not a universal quality guarantee.
copy_number_quality_correlation_method="spearman" # spearman|pearson; descriptive pairwise trait correlations, without phylogenetic correction.
copy_number_quality_sensitivity=1 # Also fit log1p-count PGLS baselines, BUSCO-adjusted models, and a high-completeness cohort.
file_trait="auto" # Species trait table path for orthogroup copy-number trait PGLS, or auto for workspace/input/species_trait/species_trait.tsv.
target_branch_go="" # Optional GO-enrichment target branch. Leave empty to skip GO enrichment. Example: "<1>" or "Arabidopsis_thaliana".
change_direction_go="increase" # increase|decrease (also both with cafe_branch_flags); reconstructed change direction for GO enrichment.
go_category="BP,MF,CC" # GO aspects included in enrichment: BP biological process, MF molecular function, CC cellular component.
go_enrichment_method="event" # event (legacy default) | event_all_go (fixed GO event/BH/Tarone sensitivity) | cafe_branch_flags | cafe_branch_flags_all_go; see docs/go-enrichment.md.
go_family_alpha=0.05 # BH-adjusted native family-wide P-value cutoff; used only by cafe_branch_flags.
go_annotation_file="" # Optional absolute path to a completed annotation table outside this workspace; annotation_species selects its exact species column.
go_fixed_universe_file="" # Required absolute frozen event GO universe for event_all_go; create with cafe_go_enrichment.r --freeze-event-go-universe.

### End: Modify this block to tailor your analysis ###

# Misc
delete_tmp_dir=1 # After normal completion, delete tmp directories. Set 0 when debugging.

source "${gg_support_dir}/gg_util.sh" # loading utility functions
# Forward config variables (including external overrides) into container environment.
gg_apply_registered_env_overrides "${gg_entrypoint_name}"
forward_config_vars_to_container_env "${gg_entrypoint_name}"
if ! gg_entrypoint_prepare_container_runtime 0; then
  exit 1
fi
gg_entrypoint_activate_container_runtime

gg_entrypoint_enter_workspace
gg_runtime_core_script="$(gg_prepare_entrypoint_runtime_snapshot "${gg_entrypoint_name}" "${gg_core_dir}/gg_genome_evolution_core.sh")"
gg_run_container_shell_script "${gg_container_image_path}" "${gg_runtime_core_script}"
gg_require_versions_dump "${gg_entrypoint_name}"

echo "$(date): Ending"
