#!/usr/bin/env bash
set -euo pipefail

gg_core_bootstrap="/script/support/gg_core_bootstrap.sh"
if [[ ! -s "${gg_core_bootstrap}" ]]; then
  gg_core_bootstrap="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)/../support/gg_core_bootstrap.sh"
fi
# shellcheck disable=SC1090
source "${gg_core_bootstrap}"
unset gg_core_bootstrap
gg_source_common_params_from_core "${BASH_SOURCE[0]:-$0}"

### Start: Job-supplied configuration ###
# Configuration variables are provided by gg_gene_evolution_entrypoint.sh.
busco_lineage="${busco_lineage:-${GG_COMMON_BUSCO_LINEAGE:-auto}}"
representative_inputs="${representative_inputs:-${GG_COMMON_REPRESENTATIVE_INPUTS:-}}"
representative_map=""
representative_map_args=()
genetic_code="${genetic_code:-${GG_COMMON_GENETIC_CODE:-1}}"
annotation_species="${annotation_species:-${GG_COMMON_REFERENCE_SPECIES:-auto}}"
input_sequence_mode="${input_sequence_mode:-${GG_COMMON_INPUT_SEQUENCE_MODE:-cds}}"
species_label_parser="${species_label_parser:-${GG_COMMON_SPECIES_LABEL_PARSER:-extended-taxonomic}}"
species_label_regex="${species_label_regex:-${GG_COMMON_SPECIES_LABEL_REGEX:-}}"
species_label_map_tsv="${species_label_map_tsv:-${GG_COMMON_SPECIES_LABEL_MAP_TSV:-}}"
reconciliation_duplication_cost="${reconciliation_duplication_cost:-1.5}"
reconciliation_loss_cost="${reconciliation_loss_cost:-1}"
run_reconciliation="${run_reconciliation:-0}"
reconciliation_backend="${reconciliation_backend-generax}"
run_wgd_ssd_classification="${run_wgd_ssd_classification:-0}"
wgd_evidence_dir="${wgd_evidence_dir:-}"
wgd_proximal_distance="${wgd_proximal_distance:-10}"
wgd_native_tree_likelihood="${wgd_native_tree_likelihood:-0}"
wgd_mul_diagnostics="${wgd_mul_diagnostics:-0}"
wgd_mul_h1="${wgd_mul_h1:-}"
wgd_mul_h2="${wgd_mul_h2:-}"
wgd_mul_max_candidates="${wgd_mul_max_candidates:-10000}"
wgd_mul_max_state_pairs="${wgd_mul_max_state_pairs:-10000000}"
wgd_mul_max_maps="${wgd_mul_max_maps:-100000}"
cdskit_localize_model="${cdskit_localize_model:-latest}"
cdskit_localize_organism_group="${cdskit_localize_organism_group:-auto}"
cdskit_localize_include_features="${cdskit_localize_include_features:-0}"
cdskit_localize_no_model_download="${cdskit_localize_no_model_download:-0}"
run_cdskit_trim="${run_cdskit_trim:-1}"
cdskit_trim_mode="${cdskit_trim_mode:-gappy}"
cdskit_trim_gaps="${cdskit_trim_gaps:-0.90}"
run_extract_query_fasta="${run_extract_query_fasta:-1}"
run_extract_primary_fasta="${run_extract_primary_fasta:-1}"
run_generate_expression_matrix="${run_generate_expression_matrix:-0}"
run_collect_gff_info="${run_collect_gff_info:-0}"
run_extract_promoter_fasta="${run_extract_promoter_fasta:-0}"
run_expression_trait_pgls="${run_expression_trait_pgls:-0}"
run_native_ou="${run_native_ou:-0}"
native_ou_criterion="${native_ou_criterion:-AICc}"
native_ou_max_shifts="${native_ou_max_shifts:-auto}"
native_ou_calibration_replicates="${native_ou_calibration_replicates:-199}"
native_ou_calibration_level="${native_ou_calibration_level:-0.05}"
native_ou_bootstrap="${native_ou_bootstrap:-0}"
native_ou_bootstrap_workers="${native_ou_bootstrap_workers:-1}"
native_ou_seed="${native_ou_seed:-1}"
native_ou_bootstrap_seed="${native_ou_bootstrap_seed:-2}"
native_ou_convergence="${native_ou_convergence:-1}"
native_ou_root_model="${native_ou_root_model:-OUfixedRoot}"
native_ou_trait_covariance="${native_ou_trait_covariance:-diagonal}"
native_ou_alpha_model="${native_ou_alpha_model:-trait-specific}"
native_ou_estimate_measurement_error="${native_ou_estimate_measurement_error:-yes}"
native_ou_search_strategy="${native_ou_search_strategy:-auto}"
native_ou_replicate_separator="${native_ou_replicate_separator-_}"
treevis_query_marker="${treevis_query_marker:-1}"
# Older project entrypoint blocks can predate the pairwise tree panels. Match
# current entrypoint defaults without overriding explicit disabled/custom values.
treevis_sequence_similarity="${treevis_sequence_similarity:-0}"
treevis_sequence_similarity_width_mm="${treevis_sequence_similarity_width_mm:-15}"
treevis_cis_similarity="${treevis_cis_similarity:-1}"
treevis_cis_similarity_width_mm="${treevis_cis_similarity_width_mm:-15}"
treevis_synteny_similarity="${treevis_synteny_similarity:-0}"
treevis_synteny_similarity_width_mm="${treevis_synteny_similarity_width_mm:-15}"
synteny_search_window="${synteny_search_window:-20}"
synteny_nonlocal_gene_policy="${synteny_nonlocal_gene_policy:-error}"
case "${synteny_nonlocal_gene_policy}" in
  error|missing) ;;
  *) echo "synteny_nonlocal_gene_policy must be error or missing" >&2; exit 2 ;;
esac
query_blast_evalue="${query_blast_evalue:-auto}"
query_blast_auto_evalue_maxlen_cutoffs="${query_blast_auto_evalue_maxlen_cutoffs:-40:1000,80:100,150:10,300:1,inf:0.01}"


# Native sequence dating; species ages remain fixed.
radte_model="${radte_model:-auto}" # Complete NWKIT -m model. auto follows the gene tree model for compatible alignments.
radte_sequence_threads="${radte_sequence_threads:-auto}" # Threads per fit, auto or a positive integer capped by the task and bootstrap allocation.
radte_sequence_engine="${radte_sequence_engine:-native}" # native|iqtree; NWKIT handles dates for both.
radte_iqtree_interface="${radte_iqtree_interface:-auto}" # auto|cli|library; library worker is an optional external installation.
radte_iqtree_worker="${radte_iqtree_worker:-}" # Optional external worker executable.
radte_iqtree_model="${radte_iqtree_model:-}" # Deprecated. Use radte_model.
radte_substitution_model="${radte_substitution_model:-}" # Deprecated. Use radte_model.
radte_codon_frequencies="${radte_codon_frequencies:-}" # Deprecated. Use radte_model.
radte_kappa="${radte_kappa:-}"
radte_omega="${radte_omega:-}"
radte_gamma_shape="${radte_gamma_shape:-}"
radte_gamma_categories="${radte_gamma_categories:-}" # Deprecated. Use radte_model.
radte_inference="${radte_inference:-auto}"
radte_likelihood="${radte_likelihood:-auto}"
radte_uncertainty="${radte_uncertainty:-profile}"
radte_bootstrap_workers="${radte_bootstrap_workers:-1}"
radte_interval_level="${radte_interval_level:-0.95}"
radte_rate_sd="${radte_rate_sd:-}"
radte_maxiter="${radte_maxiter:-1000}"
radte_seed="${radte_seed:-1}"
radte_species_intervals_tsv="${radte_species_intervals_tsv:-auto}"

# Unified RSC/species-tree expression-trait PGLS. Defaults are repeated here so
# direct core-script invocations remain safe under set -u.
pgls_methods="${pgls_methods:-rsc}"
species_expression_aggregation="${species_expression_aggregation:-sum}"
species_paralog_missing="${species_paralog_missing:-error}"
species_paralog_sampling_covariance="${species_paralog_sampling_covariance:-}"
rsc_responses="${rsc_responses:-all}"
rsc_predictors="${rsc_predictors:-all}"
rsc_predictor_mode="${rsc_predictor_mode:-separate}"
rsc_event_source="${rsc_event_source:-auto}"
rsc_speciation_coverage="${rsc_speciation_coverage:-complete}"
rsc_event_weighting="${rsc_event_weighting:-event}"
rsc_model="${rsc_model:-hierarchical}"
rsc_gene_branch_length="${rsc_gene_branch_length:-original}"
rsc_gene_evolution_model="${rsc_gene_evolution_model:-brownian}"
rsc_gene_evolution_parameter="${rsc_gene_evolution_parameter:-auto}"
rsc_species_branch_length="${rsc_species_branch_length:-original}"
rsc_species_evolution_model="${rsc_species_evolution_model:-brownian}"
rsc_species_evolution_parameter="${rsc_species_evolution_parameter:-auto}"
rsc_inference="${rsc_inference:-wald}"
rsc_bootstrap_replicates="${rsc_bootstrap_replicates:-1000}"
rsc_bootstrap_workers="${rsc_bootstrap_workers:-1}"
rsc_seed="${rsc_seed:-1}"
rsc_confidence_level="${rsc_confidence_level:-0.95}"
rsc_reml="${rsc_reml:-yes}"
rsc_min_species_events="${rsc_min_species_events:-2}"
rsc_unmatched="${rsc_unmatched:-error}"
rsc_replicate_separator="${rsc_replicate_separator:-_}"
rsc_expression_sample_metadata="${rsc_expression_sample_metadata:-}"
rsc_within_variance="${rsc_within_variance:-pooled}"
rsc_technical_aggregation="${rsc_technical_aggregation:-error}"
rsc_predictor_biological_id="${rsc_predictor_biological_id:-}"
rsc_predictor_technical_id="${rsc_predictor_technical_id:-}"
rsc_predictor_batch="${rsc_predictor_batch:-}"
rsc_predictor_within_variance="${rsc_predictor_within_variance:-pooled}"
rsc_predictor_technical_aggregation="${rsc_predictor_technical_aggregation:-error}"
rsc_predictor_standard_error_columns="${rsc_predictor_standard_error_columns:-}"
rsc_predictor_sample_size_columns="${rsc_predictor_sample_size_columns:-}"
rsc_categorical_predictors="${rsc_categorical_predictors:-}"
rsc_ordered_predictors="${rsc_ordered_predictors:-}"
rsc_factor_reference="${rsc_factor_reference:-}"
rsc_factor_coding="${rsc_factor_coding:-treatment}"
rsc_categorical_replicate_policy="${rsc_categorical_replicate_policy:-latent}"
rsc_event_random_effect="${rsc_event_random_effect:-auto}"
rsc_lineage_random_slope="${rsc_lineage_random_slope:-auto}"
rsc_lineage_inference="${rsc_lineage_inference:-none}"
rsc_lineage_leave_one_out="${rsc_lineage_leave_one_out:-no}"
rsc_categorical_origin_diagnostics="${rsc_categorical_origin_diagnostics:-none}"
rsc_origin_map_replicates="${rsc_origin_map_replicates:-200}"
rsc_origin_map_threads="${rsc_origin_map_threads:-1}"
rsc_origin_min_posterior="${rsc_origin_min_posterior:-0.5}"
rsc_origin_leave_one_out="${rsc_origin_leave_one_out:-no}"
rsc_allow_large_dense="${rsc_allow_large_dense:-no}"

# Codon substitution model for the IQ-TREE fit used by CSUBST
if [[ ${genetic_code} -eq 1 ]]; then
  codon_model="ECMK07_GY0K+F+R4" # Standard genetic code
else
  codon_model="GY+F+R4" # Non-standard genetic code
fi
### End: Job-supplied configuration ###

### ----------------------------------------------------------------------- ###

### Modify below if you need to add a new analysis or need to fix some bugs ###

gg_bootstrap_core_runtime "${BASH_SOURCE[0]:-$0}" "base" 1 1
gg_extract_expected_zip_prefix() {
  local archive_path=$1
  local expected_prefix=$2
  python "${gg_support_dir}/safe_zip_extract.py" \
    --archive "${archive_path}" \
    --destination-root . \
    --expected-prefix "${expected_prefix}" >/dev/null
}

delete_preexisting_tmp_dir=${delete_preexisting_tmp_dir:-1}
delete_tmp_dir=${delete_tmp_dir:-1}
gene_family_run_token=""
gene_family_state_finalized=1
gene_family_run_succeeded=0
gene_family_materialization_receipt=""
gene_family_run_lock_path=""
gene_family_run_lock_heartbeat_pid=""
gene_family_zip_min_batch_files="${gene_family_zip_min_batch_files:-${GG_COMMON_GENE_FAMILY_ZIP_MIN_BATCH_FILES:-100}}"
gg_normalize_gene_family_storage_config "${gene_family_zip_min_batch_files}"

# Named stage functions for gg_gene_evolution_core.sh.
# This file is sourced by workflow/core/gg_gene_evolution_core.sh.

build_iqtree_mem_args() {
  IQTREE_MEM_ARGS=()
  if [[ -n "${GG_MEM_TOOL_GB:-}" ]]; then
    IQTREE_MEM_ARGS=(--mem "${GG_MEM_TOOL_GB}G")
  fi
}

resolve_query_blast_evalue() {
  local requested_evalue="$1"
  local query_fasta="$2"
  local cutoffs="$3"
  local requested_lower=""
  local query_blast_stats=""

  requested_lower=$(printf '%s' "${requested_evalue}" | tr '[:upper:]' '[:lower:]')
  effective_query_blast_evalue="${requested_evalue}"
  query_blast_query_num_seqs="NA"
  query_blast_query_min_aa_len="NA"
  query_blast_query_avg_aa_len="NA"
  query_blast_query_max_aa_len="NA"

  if [[ "${requested_lower}" != "auto" ]]; then
    return 0
  fi
  if [[ ! -s "${query_fasta}" ]]; then
    echo "query_blast_evalue=auto requires a non-empty query FASTA: ${query_fasta}"
    return 1
  fi
  # Read the numeric columns from the right so whitespace in the path is harmless.
  # SeqKit can exit successfully with just a header for a damaged gzip stream.
  if ! query_blast_stats=$(seqkit stats --tabular "${query_fasta}" | awk -F '\t' '
    NR == 2 && NF >= 8 {
      stats = $(NF - 4) " " $(NF - 2) " " $(NF - 1) " " $NF
      gsub(/,/, "", stats)
      print stats
    }'); then
    echo "Failed to calculate query FASTA length statistics for query_blast_evalue=auto: ${query_fasta}"
    return 1
  fi
  read -r query_blast_query_num_seqs query_blast_query_min_aa_len query_blast_query_avg_aa_len query_blast_query_max_aa_len <<< "${query_blast_stats}"
  if [[ ! "${query_blast_query_max_aa_len}" =~ ^[0-9]+$ ]]; then
    echo "Failed to parse max query amino-acid length for query_blast_evalue=auto: ${query_fasta}"
    return 1
  fi
  if [[ ! "${query_blast_query_num_seqs}" =~ ^[1-9][0-9]*$ ]]; then
    echo "query_blast_evalue=auto requires a positive sequence count: ${query_fasta}"
    return 1
  fi
  if ! effective_query_blast_evalue=$(awk -v max_len="${query_blast_query_max_aa_len}" -v cutoffs="${cutoffs}" '
    function trim(x) {
      gsub(/^[[:space:]]+|[[:space:]]+$/, "", x)
      return x
    }
    BEGIN {
      n = split(cutoffs, rules, ",")
      for (i = 1; i <= n; i++) {
        rule = trim(rules[i])
        if (rule == "") {
          continue
        }
        n_parts = split(rule, parts, ":")
        if (n_parts != 2) {
          exit 2
        }
        cutoff = trim(parts[1])
        evalue = trim(parts[2])
        if (evalue == "") {
          exit 2
        }
        if (tolower(cutoff) == "inf") {
          print evalue
          exit 0
        }
        if (cutoff !~ /^[0-9]+$/) {
          exit 2
        }
        if (max_len <= cutoff + 0) {
          print evalue
          exit 0
        }
      }
      exit 3
    }
  '); then
    echo "Invalid query_blast_auto_evalue_maxlen_cutoffs: ${cutoffs}"
    return 1
  fi
  if [[ -z "${effective_query_blast_evalue}" ]]; then
    echo "Failed to resolve query_blast_evalue=auto using cutoffs: ${cutoffs}"
    return 1
  fi
}

prepare_synteny_evalue_fasta() {
  synteny_evalue_tmp_fasta=""
  if [[ -s "${file_og_query_aa_fasta}" ]]; then
    synteny_evalue_query_fasta="${file_og_query_aa_fasta}"
  elif [[ "${input_sequence_mode}" == "protein" ]]; then
    synteny_evalue_query_fasta="${file_og_primary_fasta}"
  else
    synteny_evalue_query_fasta=$(mktemp "${dir_tmp}/synteny.evalue.aa.XXXXXXXX") || return 1
    synteny_evalue_tmp_fasta="${synteny_evalue_query_fasta}"
    seqkit translate \
      --allow-unknown-codon \
      --transl-table "${genetic_code}" \
      --threads "${GG_TASK_CPUS}" \
      "${file_og_primary_fasta}" \
      --out-file "${synteny_evalue_tmp_fasta}"
  fi
}

binarize_species_trait() {
  local file_in="$1"
  local file_out="$2"
  PYTHONPATH="${gg_support_dir}${PYTHONPATH:+:${PYTHONPATH}}" python - "${file_in}" "${file_out}" << 'PY'
import sys
import numpy
import pandas

file_in, file_out = sys.argv[1], sys.argv[2]
from species_trait_contract import select_foreground_traits
df, trait_audit = select_foreground_traits(file_in, allow_empty=True)

species_col = df.columns[0]
out = pandas.DataFrame()
out[species_col] = df[species_col].astype(str)

na_tokens = {"", "NA", "NaN", "nan", "."}
truthy = {"1", "true", "yes", "y", "t"}
falsey = {"0", "false", "no", "n", "f"}

for col in df.columns[1:]:
    raw = df[col].astype(str).str.strip()
    raw = raw.where(~raw.isin(na_tokens), numpy.nan)
    numeric = pandas.to_numeric(raw, errors="coerce")
    valid = numeric.dropna()

    if valid.size > 0:
        uniq = set(valid.astype(float).tolist())
        if uniq.issubset({0.0, 1.0}):
            binary = numeric.astype("Int64")
        else:
            threshold = float(valid.median())
            binary = (numeric > threshold).astype("Int64")
            # Keep the split informative when many values are tied at median.
            if int(binary.loc[numeric.notna()].sum()) in {0, int(valid.size)}:
                threshold = float(valid.mean())
                binary = (numeric > threshold).astype("Int64")
            binary.loc[numeric.isna()] = pandas.NA
    else:
        lowered = raw.fillna("").str.lower()
        mapped = lowered.map(lambda x: 1 if x in truthy else (0 if x in falsey else pandas.NA))
        binary = mapped.astype("Int64")

    out[col] = binary

out.to_csv(file_out, sep="\t", index=False)
PY
}

assert_strictly_bifurcating_tree() {
  local file_tree="$1"
  local context="${2:-tree}"
  python - "${file_tree}" "${context}" << 'PY'
import sys
from Bio import Phylo

tree_file = sys.argv[1]
context = sys.argv[2]

try:
    tree = Phylo.read(tree_file, "newick")
except Exception as exc:  # pragma: no cover
    print(f"{context}: failed to parse Newick: {tree_file}")
    print(f"{exc}")
    sys.exit(1)

violations = []
for clade in tree.get_nonterminals(order="level"):
    n_children = len(clade.clades)
    if n_children != 2:
        label = clade.name if clade.name else "<unnamed>"
        violations.append((label, n_children))

if violations:
    print(f"{context}: non-bifurcating tree detected: {tree_file}")
    print("Resolve polytomies upstream before running downstream analyses.")
    for label, n_children in violations[:10]:
        print(f"  node={label}, children={n_children}")
    sys.exit(1)
PY
}

set_profile_default_override() {
  local var_name=$1
  local default_value=$2
  local new_value=$3
  local current_value="${!var_name:-}"
  if [[ "${current_value}" == "${default_value}" ]]; then
    printf -v "${var_name}" '%s' "${new_value}"
    echo "gene_evolution_profile=${gene_evolution_profile}: ${var_name}=${new_value}"
  fi
}

apply_gene_evolution_profile() {
  case "${gene_evolution_profile}" in
    ""|default)
      gene_evolution_profile="default"
      ;;
    hgt)
      mode_gene_evolution="orthogroup"
      echo "gene_evolution_profile=hgt: mode_gene_evolution=${mode_gene_evolution}"
      set_profile_default_override run_uniprot_annotation "0" "1"
      set_profile_default_override run_generax "0" "1"
      set_profile_default_override generax_rec_model "UndatedDL" "UndatedDTL"
      set_profile_default_override run_collect_gff_info "0" "1"
      set_profile_default_override run_generate_expression_matrix "0" "1"
      set_profile_default_override run_asr_intron "0" "1"
      set_profile_default_override treevis_event_method "species_overlap" "auto"
      ;;
    *)
      echo "Invalid gene_evolution_profile: ${gene_evolution_profile}"
      echo 'gene_evolution_profile must be either "default" or "hgt". Exiting.'
      exit 1
      ;;
  esac
}

gene_evolution_model_is_aa() {
  local model_name=${1:-}
  local base_model=${model_name%%+*}
  case "${base_model}" in
    Blosum62|cpREV|Dayhoff|DCMut|DEN|FLU|HIVb|HIVw|JTT|JTT-DCMut|LG|mtART|mtMAM|mtREV|mtZOA|PMB|rtREV|stmtREV|VT|WAG|LG4M|LG4X|PROTGTR)
      return 0
      ;;
  esac
  return 1
}

assert_gene_evolution_aa_model_for_protein_mode() {
  local task_name=${1:-task}
  if [[ "${input_sequence_mode}" != "protein" ]]; then
    return 0
  fi
  if ! gene_evolution_model_is_aa "${gene_tree_model}"; then
    echo "input_sequence_mode=protein requires an amino-acid substitution model for ${task_name}: ${gene_tree_model}"
    echo 'Set gene_tree_model to an amino-acid model such as LG+R4.'
    exit 1
  fi
}

resolve_gene_tree_model() {
  gene_tree_model="${gene_tree_model:-auto}"
  gene_tree_default=GTR+R4
  if [[ "${input_sequence_mode}" == protein ]]; then gene_tree_default=LG+R4; fi
  if [[ -n "${generax_model:-}" ]]; then
    echo "Deprecation warning: generax_model is now gene_tree_model (GG_GENE_EVOLUTION_GENE_TREE_MODEL)." >&2
    local legacy_model="${generax_model}"
    # Older entrypoints unconditionally set a CDS default even in protein mode.
    if [[ "${input_sequence_mode}" == protein && "${legacy_model}" =~ ^GTR\+[RG]4$ ]]; then
      legacy_model=LG+R4
    fi
    if [[ "${gene_tree_model}" != auto && "${gene_tree_model^^}" != "${legacy_model^^}" ]]; then
      echo "Conflicting gene_tree_model and deprecated generax_model. Set only gene_tree_model." >&2
      exit 1
    fi
    gene_tree_model="${legacy_model}"
  fi
  if [[ "${gene_tree_model}" == auto ]]; then
    gene_tree_model="${gene_tree_default}"
  elif [[ "${gene_tree_model^^}" =~ ^(GTR(\+F)?|LG)\+[RG][0-9]*$ ]]; then
    gene_tree_model="${gene_tree_model^^}"
    if [[ "${gene_tree_model}" =~ \+[RG]$ ]]; then gene_tree_model="${gene_tree_model}4"; fi
  fi
  tree_fit_model=""
  if [[ "${input_sequence_mode}:${gene_tree_model}" =~ ^(cds:GTR(\+F)?|protein:LG)\+[RG]([2-9]|[1-9][0-9]+)$ ]]; then
    tree_fit_model="${gene_tree_model}"
  fi
}

apply_gene_evolution_input_sequence_mode() {
  resolve_gene_tree_model
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    assert_gene_evolution_aa_model_for_protein_mode aioi
  fi
  if [[ "${input_sequence_mode}" != "protein" ]]; then
    return 0
  fi

  echo "input_sequence_mode=protein: gg_gene_evolution will keep only protein-compatible or output-only stages."

  if [[ "${mode_gene_evolution}" == "query2family" && "${query_blast_method}" != "diamond" ]]; then
    echo 'query2family protein mode requires query_blast_method=diamond and species_protein inputs.' >&2
    exit 1
  fi

  disable_flag_with_reason "run_maxalign" "input_sequence_mode=protein: the current MaxAlign path expects codon alignments."
  disable_flag_with_reason "run_mapdnds_parameter_estimation" "input_sequence_mode=protein: mapdNdS parameter estimation requires codon alignments."
  disable_flag_with_reason "run_mapdnds" "input_sequence_mode=protein: mapdNdS requires codon alignments."
  disable_flag_with_reason "run_codeml_two_ratio" "input_sequence_mode=protein: codeml two-ratio requires codon alignments."
  disable_flag_with_reason "run_iqtree_anc" "input_sequence_mode=protein: ancestral reconstruction for CSUBST runs in codon mode."
  disable_flag_with_reason "run_csubst" "input_sequence_mode=protein: CSUBST currently depends on codon-mode ancestral reconstruction."
  disable_flag_with_reason "run_csubst_scan" "input_sequence_mode=protein: CSUBST scan currently depends on codon-mode ancestral reconstruction."
}

# gg_artifact_prepare_stage can request regeneration of an untracked
# output without enabling its producer. Check the final flag before the
# first consumer can bind an old file to a new aioi analysis.
require_aioi_producer() {
  local needs_update=$1 producer=$2
  if [[ "${needs_update}" == 1 && "${!producer}" != 1 ]]; then
    echo "aioi cannot use unverified results for ${task:-${producer}}. Enable ${producer}=1." >&2
    exit 1
  fi
}

# Connect each selected producer (including a cache hit) to the next
# alignment stage. For a new result, check the bytes before and after mv_out.
accept_aioi_alignment() {
  local label=$1 path=$2 publish=$3 input=$4
  shift 4
  local -a checks=()
  if [[ ${publish} == 1 ]]; then checks+=(--expect "${label}=${aioi_new_alignment}"); fi
  if [[ -n "${aioi_previous_sequence:-}" ]]; then checks+=(--expect "${input}=${aioi_previous_sequence}"); fi
  aioi_previous_sequence=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${publish}" \
    "${checks[@]}" --take "${label}" --contract "$@") || return $?
  if [[ "$(gg_runtime_file_sha256 "${path}")" != "${aioi_previous_sequence}" ]]; then
    echo "Changed ${label} alignment at producer handoff. Retry the family." >&2
    return 1
  fi
}

validate_reconciliation_backend() {
  case "${reconciliation_backend}" in
    generax) return 0 ;;
    aioi) ;;
    *) echo "reconciliation_backend must be generax or aioi." >&2; return 1 ;;
  esac
  if [[ "${gene_evolution_profile}" != default || "${run_generax}" != 0 ||
        "${generax_rec_model}" != UndatedDL || -n "${generax_model:-}" ||
        "${gene_evolution_plot_only:-0}" != 0 || "${gene_evolution_statistics_only:-0}" != 0 ||
        "${gg_debug_mode:-0}" != 0 ]]; then
    echo "aioi requires the default profile, run_generax=0 and a normal analysis. Remove GeneRax overrides." >&2
    return 1
  fi
  if [[ ! "${treevis_event_method}" =~ ^(auto|species_overlap)$ || "${treevis_support_value}" == support_generax_ufboot ||
        "${radte_initial_model:-auto}" == generax || "${rsc_event_source}" == nhx ]]; then
    echo "GeneRax events, NHX, UFBoot and starting models are unavailable with aioi." >&2
    return 1
  fi
  # G has neither IQ-TREE bootstrap labels nor GeneRax NHX events.
  # Resolve automatic choices once, before building any recipes.
  case "${treevis_support_value}" in
    auto) treevis_support_value=no ;;
    no|dup_conf_score) ;;
    *) echo "aioi does not compute UFBoot on G. Use treevis_support_value=auto, no or dup_conf_score." >&2; return 1 ;;
  esac
  if [[ "${treevis_event_method}" == auto ]]; then treevis_event_method=species_overlap; fi
  if [[ "${rsc_event_source}" == auto ]]; then rsc_event_source=lca; fi
  if [[ "${run_tree_dating}" == 1 && "${run_reconciliation}" != 1 ]]; then
    echo "RADTE with aioi requires run_reconciliation=1 for independent NWKIT LCA reconciliation." >&2
    return 1
  fi
  if [[ "${artifact_stale_policy:-stop}" == reuse || "${gg_skip_disabled_artifact_checks:-0}" != 0 ]]; then
    echo "aioi requires verified upstream and downstream artifacts. Use stop or rebuild." >&2
    return 1
  fi
  # Untracked trees or event tables could belong to a different backend.
  if [[ "${artifact_legacy_policy:-adopt}" == adopt ]]; then artifact_legacy_policy=stop; fi
  case "${aioi_rooting:-auto}" in
    auto)
      aioi_rooting=fixed
      if [[ "${tree_rooting_method}" == mad ]]; then aioi_rooting=all; fi
      ;;
    fixed|all) ;;
    mad) echo "aioi MAD is incompatible with the task memory limit. Choose all or fixed." >&2; return 1 ;;
    *) echo "aioi_rooting must be auto, fixed or all." >&2; return 1 ;;
  esac
  if [[ ! "${aioi_support_draws-256}" =~ ^(0|[1-9][0-9]*)$ || ! "${aioi_support_seed-19}" =~ ^[0-9]+$ ||
        ! "${aioi_gzip-1}" =~ ^[01]$ ]]; then
    echo "Invalid aioi support or compression settings." >&2
    return 1
  fi
}

# One scratch file per active alignment. Extraction can change the input between
# the initial search and reconciliation. Only reuse within this family invocation.
gene_tree_alignment_source=""
aioi_alignment_source_path=""
aioi_alignment_source_sha256=""
aioi_alignment_sha256=""
aioi_ml_sha256=""
aioi_rooted_sha256=""
aioi_root_map_sha256=""
aioi_query_sha256=""
aioi_query_fasta_sha256=""
aioi_blast_sha256=""
shared_species_tree_pruned=""
aioi_species_snapshot=""
capture_aioi_alignment_source() {
  # A cached IQ-TREE search may not need a conversion until dispatch.
  # Keep its input digest even then. Only extraction switches the source.
  if [[ "${aioi_alignment_source_path}" == "$1" ]]; then return 0; fi
  if [[ -n "${aioi_alignment_source_path}" &&
        "$(gg_runtime_file_sha256 "${aioi_alignment_source_path}")" != "${aioi_alignment_source_sha256}" ]]; then
    echo "IQ-TREE alignment changed during extraction. Retry the family." >&2
    return 1
  fi
  aioi_alignment_source_sha256=$(gg_runtime_file_sha256 "$1") || return $?
  aioi_alignment_source_path=$1
}

prepare_gene_tree_alignment() {
  local source="${file_og_trimmed_aln_analysis}"
  local key="${source}|${input_sequence_mode}|${gene_tree_model}|${genetic_code}"
  if [[ "${gene_tree_alignment_source}" == "${key}" ]]; then
    if [[ -s generax_input_alignment.fas ]]; then return 0; fi
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      echo "Prepared IQ-TREE alignment disappeared. Retry the family." >&2
      return 1
    fi
  fi
  # On a cache hit keep the original pair for the aioi producer to verify.
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    capture_aioi_alignment_source "${source}" || return $?
  fi
  if [[ "${input_sequence_mode}" == protein ]]; then
    assert_gene_evolution_aa_model_for_protein_mode "${task}" || return $?
  fi
  if [[ "${input_sequence_mode}" == cds ]] && gene_evolution_model_is_aa "${gene_tree_model}"; then
    seqkit translate --allow-unknown-codon --transl-table "${genetic_code}" "${source}" |
      sed -e '/^1 1$/d' -e 's/_frame=1[[:space:]]*//' > generax_input_alignment.fas || return $?
  else
    seqkit seq --threads "${GG_TASK_CPUS}" "${source}" --out-file generax_input_alignment.fas || return $?
  fi
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    aioi_alignment_sha256=$(gg_runtime_file_sha256 generax_input_alignment.fas) || return $?
  fi
  gene_tree_alignment_source="${key}"
}

run_aioi_family() {
  local initial="${file_og_unrooted_tree_analysis}" initial_digest="${aioi_ml_sha256}" datatype=dna
  local native="${gg_workspace_output_dir}/aioi/${mode_gene_evolution}/${og_id}"
  local observed="${native}/fit/fit.gene_tree.nwk"
  if [[ "${aioi_gzip:-1}" == 1 ]]; then observed="${native}/fit/observed.nwk"; fi
  if [[ "${aioi_rooting}" == fixed ]]; then
    initial="${file_og_rooted_tree_analysis}"
    initial_digest="${aioi_rooted_sha256}"
  fi
  if [[ -z "${initial_digest}" || ! -s "${initial}" || ! -s "${file_og_trimmed_aln_analysis}" || ! -s "${species_tree_pruned}" ]]; then
    echo "aioi requires the initial gene tree, trimmed alignment and rooted binary species tree." >&2
    return 1
  fi
  if gene_evolution_model_is_aa "${gene_tree_model}"; then datatype=aa; fi
  prepare_gene_tree_alignment || return $?
  local -a args=(
    --species-tree "${aioi_species_snapshot:-${species_tree_pruned}}" --gene-tree "${initial}"
    --alignment generax_input_alignment.fas --source-alignment "${file_og_trimmed_aln_analysis}" --output "${native}"
    --initial-tree-digest "${initial_digest}"
    --alignment-digests "${aioi_alignment_source_sha256}" "${aioi_alignment_sha256}"
    --datatype "${datatype}" --model "${gene_tree_model}" --rooting "${aioi_rooting}"
    --threads "${GG_TASK_CPUS}" --memory-gb "${GG_MEM_TOOL_GB}"
    --support-draws "${aioi_support_draws:-256}" --support-seed "${aioi_support_seed:-19}"
    --gzip "${aioi_gzip:-1}" --species-parser "${species_label_parser}"
    --nwkit-identity "${gene_nwkit_identity}"
    --stale-policy "${artifact_stale_policy:-stop}"
  )
  local -a provenance=(
    --manifest "${dir_output_active}/artifact_provenance/${og_id}.aioi.json"
    --step aioi --family-id "${og_id}" --logical-root "${dir_output_active}" --workspace-root "${gg_workspace_dir}"
    --input "species_tree=${species_tree_pruned}" --input "initial_tree=${initial}"
    --input "alignment=${file_og_trimmed_aln_analysis}"
    --input "implementation=${gg_support_dir}/gg_aioi.py"
    --parameter "model=${gene_tree_model}" --parameter "datatype=${datatype}" --parameter "genetic_code=${genetic_code}"
    --parameter "rooting=${aioi_rooting}" --parameter "reconciliation=DTLX" --parameter "nwkit_identity=${gene_nwkit_identity}"
    --parameter "species_parser=${species_label_parser}" --parameter "species_regex=${species_label_regex}"
    --parameter "gzip=${aioi_gzip:-1}"
    --output "fit=${native}/fit" --output "history=${native}/history"
  )
  if [[ -n "${species_label_regex}" ]]; then args+=(--species-regex "${species_label_regex}"); fi
  if [[ -n "${species_label_map_tsv}" ]]; then
    args+=(--species-map-tsv "${species_label_map_tsv}")
    if [[ -n "${aioi_root_map_sha256}" ]]; then args+=(--species-map-digest "${aioi_root_map_sha256}"); fi
    provenance+=(--input "species_map=${species_label_map_tsv}")
  fi
  if [[ -n "${aioi_query_sha256}" ]]; then
    provenance+=(--input "query=${file_query_gene}")
    args+=(--query-digest "${aioi_query_sha256}")
    if [[ -n "${aioi_query_fasta_sha256}" ]]; then
      provenance+=(--input "query_fasta=${file_og_query_aa_fasta}")
      args+=(--query-fasta-digest "${aioi_query_fasta_sha256}")
    fi
    if [[ -n "${aioi_blast_sha256}" ]]; then
      provenance+=(--input "query_blast=${file_og_query_blast}")
      args+=(--blast-digest "${aioi_blast_sha256}")
    elif [[ -n "${file_og_query_blast}" ]]; then
      args+=(--absent-blast "${file_og_query_blast}")
    fi
  fi
  # Support has an independent receipt. Check the fit and history before any
  # producer can replace them, even when support is also being changed.
  local needs_update
  if [[ -e "${dir_output_active}/artifact_provenance/${og_id}.aioi.json" ]]; then
    gg_artifact_set_needs_update needs_update "${provenance[@]}" || return $?
    if [[ "${needs_update}" == 1 ]]; then args+=(--force-fit); fi
  fi
  # Publish only verified fit/history provenance under the producer lock.
  # A support failure must still stop the family before any downstream work.
  aioi_generation_sha256=$(python "${gg_support_dir}/gg_aioi.py" "${args[@]}" --record-fit "${provenance[@]}") || return $?
  python "${gg_support_dir}/gg_aioi.py" verify "${observed}" "${aioi_support_draws:-256}" \
    "${aioi_support_seed:-19}" "${aioi_generation_sha256}" >/dev/null || return $?
  aioi_observed_tree=${observed}
  # Another family may replace the shared pruned tree after verification.
  # Pair G with its exact S, keeping shared caches outside the immutable fit.
  shared_species_tree_pruned="${species_tree_pruned}"
  species_tree_pruned="${native}/fit/species.nwk"
  local alignment="${native}/fit/alignment.fa" map="${native}/fit/species_map.tsv"
  if [[ "${aioi_alignment_source_sha256}" != "${aioi_alignment_sha256}" ]]; then
    alignment="${native}/fit/source.fa"
    if [[ "${aioi_alignment_source_path}" == *.gz ]]; then alignment+=.gz; fi
  fi
  # Retain aliases used to choose the trimming log and gene structure panel.
  if [[ "${file_og_cdskit_trim:-}" == "${aioi_alignment_source_path}" ]]; then file_og_cdskit_trim=${alignment}; fi
  if [[ "${file_og_mafft:-}" == "${aioi_alignment_source_path}" ]]; then file_og_mafft=${alignment}; fi
  if [[ "${file_og_untrimmed_aln_analysis:-}" == "${aioi_alignment_source_path}" ]]; then
    set_analysis_file untrimmed_aln "${alignment}"
  fi
  set_analysis_file trimmed_aln "${alignment}"
  if [[ -n "${species_label_map_tsv}" ]]; then
    if [[ "${species_label_map_tsv}" == *.gz ]]; then map+=.gz; fi
    export species_label_map_tsv="${map}" GG_COMMON_SPECIES_LABEL_MAP_TSV="${map}"
  fi
  set_analysis_file rooted_tree "${observed}"
  set_analysis_file unrooted_tree "${observed}"
}

# Genome evolution consumes rooted_tree directly, even for failed families.
# Commit that copy with the family state after all downstream steps succeed.
publish_aioi_tree() {
  local needs_update outcome status=0
  local tree="${dir_output_active}/rooted_tree/${og_id}_root.nwk"
  local manifest="${dir_output_active}/artifact_provenance/${og_id}.aioi_tree.json"
  local -a tree_provenance=(
    --manifest "${manifest}"
    --step aioi_tree --family-id "${og_id}" --logical-root "${dir_output_active}" --workspace-root "${gg_workspace_dir}"
    --input "observed_tree=${aioi_observed_tree}"
    --output "rooted_tree=${tree}"
  )
  gg_artifact_set_needs_update needs_update "${tree_provenance[@]}" || return $?
  python "${gg_support_dir}/gg_aioi.py" publish-tree --expected "${aioi_generation_sha256}" \
    --draws "${aioi_support_draws:-256}" --seed "${aioi_support_seed:-19}" \
    --update "${needs_update}" --run-token "${gene_family_run_token}" \
    --contract "${tree_provenance[@]}" || status=$?
  if [[ -d "${dir_output_active}/.aioi-${og_id}.pending" ]]; then
    outcome=$(python "${gg_support_dir}/gg_aioi.py" recover-tree "${dir_output_active}" "${og_id}") || return 1
    if [[ "${outcome}" == complete ]]; then return 0; fi
    return 1
  fi
  return "${status}"
}

write_species_trait_foreground_regex_table() {
  local input_tsv=$1
  local output_tsv=$2
  PYTHONPATH="${gg_support_dir}${PYTHONPATH:+:${PYTHONPATH}}" python - "${input_tsv}" "${output_tsv}" <<'PY'
import csv
import re
import sys

from species_labeling import extract_species_label
from species_trait_contract import select_foreground_traits

RANK_OR_QUALIFIER_TOKENS = (
    "cf", "aff", "nr", "sp", "spp",
    "subsp", "ssp", "subspecies", "var", "variety", "forma", "form", "f",
    "strain", "substrain", "serovar", "serotype", "serogroup",
    "pathovar", "pv", "biovar", "biotype", "chemovar", "morphovar",
    "cultivar", "cv", "isolate", "group", "subgroup", "complex",
    "clade", "lineage", "section", "series", "ecotype", "breed",
)


def species_foreground_regex(value):
    species_label = extract_species_label(value) or str(value or "").strip()
    if species_label == "":
        return ""
    token_pattern = "|".join(re.escape(token) for token in RANK_OR_QUALIFIER_TOKENS)
    return r"^{}_(?!(?:{})(?:\.|_)).*".format(re.escape(species_label), token_pattern)


infile, outfile = sys.argv[1:3]
frame, trait_audit = select_foreground_traits(infile)
with open(outfile, "w", encoding="utf-8", newline="") as dst:
    writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
    for row_index, row in enumerate([frame.columns.tolist(), *frame.values.tolist()]):
        if row_index > 0 and row:
            row[0] = species_foreground_regex(row[0])
        writer.writerow(row)
PY
}

write_csubst_foreground_table() {
  local input_tsv=$1
  local output_tsv=$2
  local resolved_tsv="${output_tsv}.binary-resolved.tsv"

  if [[ "${csubst_resolve_binary_foreground}" != "yes" ]]; then
    write_species_trait_foreground_regex_table "${input_tsv}" "${output_tsv}"
    return 0
  fi
  if [[ ! -s "${species_tree_pruned}" ]]; then
    echo "csubst_resolve_binary_foreground=yes requires the pruned species tree: ${species_tree_pruned}"
    exit 1
  fi

  python "${gg_support_dir}/resolve_binary_trait_foregrounds.py" \
    --input "${input_tsv}" \
    --species-tree "${species_tree_pruned}" \
    --output "${resolved_tsv}"
  write_species_trait_foreground_regex_table "${resolved_tsv}" "${output_tsv}"
  rm -f -- "${resolved_tsv}"
}

set_analysis_file() {
  local slot=$1
  local path=$2
  case "${slot}" in
    untrimmed_aln) file_og_untrimmed_aln_analysis=${path} ;;
    trimmed_aln) file_og_trimmed_aln_analysis=${path} ;;
    unrooted_tree) file_og_unrooted_tree_analysis=${path} ;;
    rooted_tree) file_og_rooted_tree_analysis=${path} ;;
    dated_tree) file_og_dated_tree_analysis=${path} ;;
    *)
      echo "Error: Unknown analysis file slot: ${slot}"
      exit 1
      ;;
  esac
}

set_default_analysis_files() {
  set_analysis_file untrimmed_aln "${file_og_mafft}"
  set_analysis_file trimmed_aln "${file_og_mafft}"
  set_analysis_file unrooted_tree "${file_og_iqtree_tree}"
  set_analysis_file rooted_tree "${file_og_rooted_tree}"
  set_analysis_file dated_tree "${file_og_dated_tree}"
  if [[ ${run_generax} -eq 1 ]]; then
    if [[ -s "${species_tree_pruned}" ]]; then
      set_analysis_file rooted_tree "${file_og_generax_nhx}"
    else
      echo "run_generax is deactivated: missing species tree for GeneRax (${species_tree_pruned})"
      run_generax=0
    fi
  fi
}

adopt_existing_output_path() {
  local variable_name=$1
  shift
  local configured_path=${!variable_name}
  local candidate
  if [[ -s "${configured_path}" ]]; then
    return 0
  fi
  for candidate in "$@"; do
    if [[ -s "${candidate}" ]]; then
      printf -v "${variable_name}" '%s' "${candidate}"
      echo "Using historical output path for ${variable_name}: ${candidate}"
      return 0
    fi
  done
}

adopt_historical_gene_family_outputs() {
  adopt_existing_output_path file_og_cds_fasta \
    "${dir_output_active}/cds_fasta/${og_id}_cds.fasta" \
    "${dir_output_active}/cds.fasta/${og_id}.cds.fasta"
  adopt_existing_output_path file_og_rpsblast \
    "${dir_output_active}/rpsblast/${og_id}_rpsblast.tsv" \
    "${dir_output_active}/rpsblast/${og_id}.rpsblast.tsv"
  adopt_existing_output_path file_og_mafft \
    "${dir_output_active}/mafft/${og_id}_cds.aln.fasta" \
    "${dir_output_active}/mafft/${og_id}.cds.aln.fasta"
  adopt_existing_output_path file_og_cdskit_trim \
    "${dir_output_active}/clipkit/${og_id}_cds.clipkit.fasta" \
    "${dir_output_active}/clipkit/${og_id}.cds.clipkit.fasta"
  adopt_existing_output_path file_og_cdskit_trim_log \
    "${dir_output_active}/clipkit_log/${og_id}_cds.clipkit.log" \
    "${dir_output_active}/clipkit.log/${og_id}.cds.clipkit.log"
  adopt_existing_output_path file_og_iqtree_tree \
    "${dir_output_active}/iqtree_tree/${og_id}_iqtree.nwk" \
    "${dir_output_active}/iqtree.tree/${og_id}.iqtree.nwk"
  adopt_existing_output_path file_og_generax_nhx \
    "${dir_output_active}/generax_tree/${og_id}_generax.nhx" \
    "${dir_output_active}/generax.tree/${og_id}.generax.nhx"
  adopt_existing_output_path file_og_generax_nwk \
    "${dir_output_active}/generax_nwk/${og_id}_generax.nwk" \
    "${dir_output_active}/generax.nwk/${og_id}.generax.nwk"
  adopt_existing_output_path file_og_generax_xml \
    "${dir_output_active}/generax_xml/${og_id}_generax.xml" \
    "${dir_output_active}/generax.xml/${og_id}.generax.xml"
  adopt_existing_output_path file_og_mapdnds_dn \
    "${dir_output_active}/mapdnds_dn_tree/${og_id}_mapdNdS.dN.nwk" \
    "${dir_output_active}/mapdNdS.dN.tree/${og_id}.mapdNdS.dN.nwk"
  adopt_existing_output_path file_og_mapdnds_ds \
    "${dir_output_active}/mapdnds_ds_tree/${og_id}_mapdNdS.dS.nwk" \
    "${dir_output_active}/mapdNdS.dS.tree/${og_id}.mapdNdS.dS.nwk"
  adopt_existing_output_path file_og_gff_info \
    "${dir_output_active}/character_gff_info/${og_id}_gff.tsv" \
    "${dir_output_active}/character.gff/${og_id}.gff.tsv"
  adopt_existing_output_path file_og_stat_branch \
    "${dir_output_active}/stat_branch/${og_id}_stat.branch.tsv" \
    "${dir_output_active}/stat.branch/${og_id}.stat.branch.tsv"
  adopt_existing_output_path file_og_stat_tree \
    "${dir_output_active}/stat_tree/${og_id}_stat.tree.tsv" \
    "${dir_output_active}/stat.tree/${og_id}.stat.tree.tsv"
  adopt_existing_output_path file_og_tree_plot \
    "${dir_output_active}/tree_plot/${og_id}_tree_plot.pdf" \
    "${dir_output_active}/tree_plot/${og_id}.tree_plot.pdf"

  file_og_primary_fasta=${file_og_cds_fasta}
  if [[ "${input_sequence_mode}" == "protein" ]]; then
    file_og_primary_fasta=${file_og_pep_fasta}
  fi
  set_default_analysis_files
}

switch_alignment_analysis_source() {
  local infile=$1
  set_analysis_file untrimmed_aln "${infile}"
  set_analysis_file trimmed_aln "${infile}"
}

species_protein_input_has_files() {
  local protein_files=()
  mapfile -t protein_files < <(gg_find_fasta_files "${dir_sp_protein_input}" 1)
  [[ ${#protein_files[@]} -gt 0 ]]
}

translate_orthogroup_cds_to_protein_fasta() {
  local cds_fasta=$1
  local protein_out=$2
  local table_path=$3
  local declared_species=${4:-}
  local protein_part="${protein_out}.partial.$$"
  if [[ "${protein_out}" == *.gz ]]; then
    protein_part="${protein_out}.partial.$$.gz"
  fi
  local -a translation=(cdskit translate --seq_file "${cds_fasta}" --out_file "${protein_part}"
    --codon_table "${genetic_code}" --codon_table_tsv "${table_path}" --prepare_cds --ambiguous_aa_as_x)
  if [[ -n "${declared_species}" ]]; then
    translation+=(--species "${declared_species}")
  fi
  ensure_parent_dir "${protein_out}"
  if ! "${translation[@]}"; then
    rm -f -- "${protein_part}"
    echo "Failed to write translated protein FASTA: ${protein_out}" >&2
    return 1
  fi
  if [[ ! -s "${protein_part}" ]]; then
    rm -f -- "${protein_part}"
    echo "Translated protein FASTA is empty: ${protein_out}" >&2
    return 1
  fi
  if ! mv_out "${protein_part}" "${protein_out}"; then
    rm -f -- "${protein_part}"
    echo "Failed to publish translated protein FASTA: ${protein_out}" >&2
    return 1
  fi
}

prepare_species_tree_pruned() (
  if [[ -n "${frozen_plot_runtime:-}" ]]; then
    if [[ ! -f "${species_tree_pruned}" || ! -s "${species_tree_pruned}" ]]; then
      echo "Prepared species tree is missing: ${species_tree_pruned}" >&2
      return 2
    fi
    return 0
  fi

  local task_local="Species tree pruning"
  local species_sequence_dir="${dir_sp_cds}"
  if [[ ! -s "${species_tree}" ]]; then
    echo "$(date): Warning: ${task_local}: source species tree was not found."
    echo "Missing: ${species_tree}"
    if [[ -s "${species_tree_pruned}" ]]; then
      echo "Cannot verify the cached pruned species tree without its source." >&2
      return 2
    fi
    return 0
  fi

  if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    species_sequence_dir="${dir_sp_protein_input}"
  fi

  selected_tip_pattern() {
    local sequence_files=()
    local sequence_file
    mapfile -t sequence_files < <(gg_find_fasta_files "${species_sequence_dir}" 1)
    for sequence_file in "${sequence_files[@]}"; do
      gg_species_name_from_path "${sequence_file}" || return $?
    done | sed -e '/^[[:space:]]*$/d' | sort -u |
      sed -e 's/[][(){}.^$+*?|\\-]/\\&/g' | paste -sd'|' -
  }

  # Sequence contents do not affect pruning; the selected tip labels do.
  # Never adopt a legacy cache whose source root/tip selection is unknown.
  local keep_pattern
  local artifact_legacy_policy=rebuild
  local pruned_needs_update=0
  local pruned_provenance_args=(
    --manifest "${species_tree_pruned}.provenance.json"
    --step "species_tree_pruned"
    --family-id "shared_species_tree"
    --logical-root "${dir_output_active}"
    --workspace-root "${gg_workspace_dir}"
    --input "source_tree=${species_tree}"
    --output "pruned_tree=${species_tree_pruned}"
    --parameter "input_sequence_mode=${input_sequence_mode}"
  )
  # A matching source, tip selection and output can be read concurrently.
  # Dry-run forbids provenance writes, and the probe must never accept stale
  # artifacts even when the caller's write-path policy is reuse.
  case "${artifact_stale_policy:-stop}" in
    stop|rebuild|reuse)
      if [[ -z "${aioi_species_snapshot:-}" && -s "${species_tree_pruned}" && -s "${species_tree_pruned}.provenance.json" ]] &&
        keep_pattern=$(selected_tip_pattern) &&
        artifact_stale_policy=rebuild gg_artifact_set_needs_update pruned_needs_update \
          --dry-run "${pruned_provenance_args[@]}" \
          --parameter "keep_pattern=${keep_pattern}" >/dev/null 2>&1 &&
        [[ ${pruned_needs_update} -eq 0 ]]; then
        return 0
      fi
      ;;
  esac

  ensure_parent_dir "${species_tree_pruned}" || return $?
  local lock_file="${species_tree_pruned}.lock"
  gg_shared_lock_acquire "${lock_file}" "Species tree pruning" || return $?
  trap 'gg_shared_lock_release "${lock_file}"' EXIT

  # A writer may have refreshed the cache while this process waited.
  keep_pattern=$(selected_tip_pattern) || return $?
  pruned_provenance_args+=(--parameter "keep_pattern=${keep_pattern}")
  local source_digest pruned_digest
  local -a prune_checks=()
  if [[ -n "${aioi_species_snapshot:-}" ]]; then
    source_digest=$(gg_runtime_file_sha256 "${species_tree}") || return 1
    prune_checks+=(--expect "source_tree=${source_digest}")
  fi
  gg_artifact_set_needs_update pruned_needs_update "${pruned_provenance_args[@]}" || return $?
  if [[ ${pruned_needs_update} -eq 1 ]]; then
    local tmp_pruned="${species_tree_pruned}.tmp.$$"
    if [[ -z "${keep_pattern}" ]]; then
      echo "$(date): ${task_local}: no species sequence labels detected in ${species_sequence_dir}. Copying source species tree as-is."
      cp_out "${species_tree}" "${tmp_pruned}" || return $?
    else
      if ! nwkit prune \
        --infile "${species_tree}" \
        --pattern "^(${keep_pattern})$" \
        --invert-match yes \
        --outfile "${tmp_pruned}"; then
        echo "${task_local}: pruning failed; refusing to reuse or publish an unverified tree." >&2
        rm -f -- "${tmp_pruned}"
        return 2
      fi
    fi
    if [[ ! -s "${tmp_pruned}" ]]; then
      echo "${task_local}: pruned tree is empty." >&2
      rm -f -- "${tmp_pruned}"
      return 2
    fi
    if [[ -n "${aioi_species_snapshot:-}" ]]; then
      if [[ "$(gg_runtime_file_sha256 "${species_tree}")" != "${source_digest}" ]]; then
        echo "Species tree changed during pruning. Retry the family." >&2
        rm -f -- "${tmp_pruned}"
        return 1
      fi
      pruned_digest=$(gg_runtime_file_sha256 "${tmp_pruned}") || return 1
      prune_checks+=(--expect "pruned_tree=${pruned_digest}")
    fi
    mv_out "${tmp_pruned}" "${species_tree_pruned}" || return $?
    if [[ -z "${aioi_species_snapshot:-}" ]]; then
      gg_artifact_record "${pruned_provenance_args[@]}" || return $?
    fi
  fi
  if [[ -n "${aioi_species_snapshot:-}" ]]; then
    pruned_digest=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${pruned_needs_update}" \
      "${prune_checks[@]}" --take pruned_tree --contract "${pruned_provenance_args[@]}") || return $?
    cp -- "${species_tree_pruned}" "${aioi_species_snapshot}" || return $?
    if [[ "$(gg_runtime_file_sha256 "${aioi_species_snapshot}")" != "${pruned_digest}" ]]; then
      echo "Pruned species tree changed during snapshot. Retry the family." >&2
      return 1
    fi
  fi
)

# The producer waits for its child and keeps the family protected from archival.
# Only this producer's own reader can participate in the exclusive deletion.
delete_family_output() {
  local -a args=(delete --root "${dir_output_active}" --path "$1" --family-id "${og_id}")
  if [[ -n "${GG_ADVISORY_SHARED_LOCK_TOKEN:-}" ]]; then
    args+=(--parent-reader-token "${GG_ADVISORY_SHARED_LOCK_TOKEN}")
  fi
  python "${gene_family_store_script}" "${args[@]}"
}

cleanup_tmp_dir_on_normal_exit() {
  local exit_code=$?
  # The entrypoint accepts 0 and 8. Neither an early exit (including
  # insufficient genes after pruning) nor a tool's own 8 completes aioi.
  local incomplete_aioi=0
  if [[ "${reconciliation_backend:-generax}" == aioi && ${gene_family_run_succeeded:-0} != 1 &&
        ( ${exit_code} == 0 || ${exit_code} == 8 ) ]]; then
    echo "Incomplete aioi family ${og_id}. No successful family commit." >&2
    incomplete_aioi=1
    exit_code=1
  fi
  # A failed recovery leaves a durable request and a running token. Keep
  # both intact so collection skips the physical candidate until rollback.
  if [[ "${reconciliation_backend:-generax}" == aioi && -d "${dir_output_active}/.aioi-${og_id}.pending" ]]; then
    gene_family_state_finalized=1
    gene_family_run_token=""
    gene_family_materialization_receipt=""
  fi
  if [[ -n "${gene_family_run_token:-}" && ${gene_family_state_finalized:-1} -eq 0 ]]; then
    if ! python "${gene_family_store_script}" mark-failed \
      --root "${dir_output_active}" \
      --family-id "${og_id}" \
      --run-token "${gene_family_run_token}"
    then
      echo "Warning: Failed to record failed gene-family state for ${og_id}." >&2
    fi
    gene_family_state_finalized=1
  fi
  gg_advisory_shared_lock_release 2>/dev/null || true
  if [[
    ${gene_family_run_succeeded:-0} -eq 0
    && -n "${gene_family_materialization_receipt:-}"
    && -s "${gene_family_materialization_receipt}"
  ]]; then
    if ! python "${gene_family_store_script}" cleanup-materialized \
      --receipt "${gene_family_materialization_receipt}" \
      --nonblocking
    then
      echo "Warning: Failed to remove unchanged materialized artifacts for ${og_id}." >&2
    fi
  fi
  if [[
    ${gene_family_run_succeeded:-0} -eq 0
    && "${gene_family_output_storage}" == "zip"
    && ${gg_debug_mode:-0} -eq 0
    && -n "${gene_family_store_script:-}"
    && -n "${dir_output_active:-}"
    && -n "${og_id:-}"
    && -n "${gene_family_run_token:-}"
  ]]; then
    if ! python "${gene_family_store_script}" enqueue-family \
      --root "${dir_output_active}" --mode "${mode_gene_evolution}" \
      "${gene_family_archive_write_args[@]}" \
      --family-id "${og_id}" --run-token "${gene_family_run_token}"
    then
      echo "Warning: Failed to queue partial outputs for ${og_id}; live files were preserved." >&2
    fi
  fi
  if [[ ${delete_tmp_dir} -eq 1 && (${exit_code} -eq 0 || ${exit_code} -eq 8) ]]; then
    if [[
      -n "${gene_family_materialization_receipt:-}"
      && -s "${gene_family_materialization_receipt}"
    ]]; then
      echo "Retaining ${dir_tmp}: materialization receipt still requires cleanup." >&2
    elif [[ -n "${dir_tmp:-}" && -d "${dir_tmp}" && "${dir_tmp}" != "/" ]]; then
      echo "Deleting ${dir_tmp}"
      rm -rf -- "${dir_tmp}"
    elif [[ -n "${dir_tmp:-}" ]]; then
      echo "Refusing to delete unsafe tmp directory: ${dir_tmp}"
    fi
  fi
  if [[
    "${gene_family_output_storage}" == "zip"
    && "${reconciliation_backend:-generax}" != aioi
    && (
      ${gene_family_tmp_retention_days} -gt 0
      || ${gene_family_tmp_max_dirs} -gt 0
      || ${gene_family_tmp_max_bytes} -gt 0
      || ${gene_family_tmp_max_files} -gt 0
    )
  ]]; then
    if ! python "${gene_family_store_script}" cleanup-tmp \
      --root "${dir_output_active}" \
      --older-than-days "${gene_family_tmp_retention_days}" \
      --max-directories "${gene_family_tmp_max_dirs}" \
      --max-bytes "${gene_family_tmp_max_bytes}" \
      --max-files "${gene_family_tmp_max_files}" \
      --nonblocking
    then
      echo "Warning: Failed to clean stale or excess gene-family temporary directories." >&2
    fi
  fi
  gg_shared_lock_stop_heartbeat "${gene_family_run_lock_heartbeat_pid:-}"
  if [[ -n "${gene_family_run_lock_path:-}" ]]; then
    gg_shared_lock_release "${gene_family_run_lock_path}" 2>/dev/null || true
    gene_family_run_lock_path=""
  fi
  # Returning from an EXIT trap preserves the original status.
  if [[ ${incomplete_aioi} == 1 ]]; then exit 1; fi
  return ${exit_code}
}

finalize_gene_family_run_success() {
  if [[ -n "${gene_family_run_token:-}" && ${gene_family_state_finalized:-1} -eq 0 ]]; then
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      publish_aioi_tree || return $?
    elif ! python "${gene_family_store_script}" mark-complete \
      --root "${dir_output_active}" \
      --family-id "${og_id}" \
      --run-token "${gene_family_run_token}"
    then
      return 1
    fi
    gene_family_state_finalized=1
  fi
  if ! gg_advisory_shared_lock_release; then
    return 1
  fi
  gene_family_run_succeeded=1
}

rsc_validate_choice() {
  local variable_name=$1
  local value=$2
  shift 2
  local choice
  for choice in "$@"; do
    if [[ "${value}" == "${choice}" ]]; then
      return 0
    fi
  done
  echo "Invalid ${variable_name}: ${value}; expected one of: $*." >&2
  exit 1
}

rsc_validate_nonnegative_integer() {
  local variable_name=$1
  local value=$2
  if [[ ! "${value}" =~ ^[0-9]+$ ]]; then
    echo "Invalid ${variable_name}: ${value}; expected a non-negative integer." >&2
    exit 1
  fi
}

rsc_validate_positive_integer() {
  local variable_name=$1
  local value=$2
  rsc_validate_nonnegative_integer "${variable_name}" "${value}"
  if [[ ${value} -lt 1 ]]; then
    echo "Invalid ${variable_name}: ${value}; expected a positive integer." >&2
    exit 1
  fi
}

rsc_validate_probability() {
  local variable_name=$1
  local value=$2
  if [[ ! "${value}" =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$ ]] ||
    ! awk -v value="${value}" 'BEGIN { exit !(value > 0 && value < 1) }'
  then
    echo "Invalid ${variable_name}: ${value}; expected a number strictly between 0 and 1." >&2
    exit 1
  fi
}

rsc_validate_evolution_parameter() {
  local variable_name=$1
  local value=$2
  if [[ "${value}" == "auto" ]]; then
    return 0
  fi
  if [[ ! "${value}" =~ ^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$ ]]; then
    echo "Invalid ${variable_name}: ${value}; expected auto or a finite numeric value." >&2
    exit 1
  fi
}

rsc_read_metadata_value() {
  local metadata_path=$1
  local requested_key=$2
  awk -F '\t' -v key="${requested_key}" '$1 == key { print $2; exit }' "${metadata_path}"
}












# Setting modes
if [[ ${gg_debug_mode:-0} -eq 1 ]]; then
  enable_all_run_flags_for_debug_mode "gg debug mode: All run_* variables are forced to set 1, except for too-time-consuming tasks."
  #run_orthogroup_extraction=0; echo "gg debug mode: run_orthogroup_extraction=${run_orthogroup_extraction}"
  run_codeml_two_ratio=0
  echo "gg debug mode: run_codeml_two_ratio=${run_codeml_two_ratio}"
  run_expression_trait_pgls=0
  echo "gg debug mode: run_expression_trait_pgls=${run_expression_trait_pgls}"
  csubst_cutoff_stat="OCNany2spe,0|omegaCany2spe,1"
  echo "gg debug mode: csubst_cutoff_stat=${csubst_cutoff_stat}"
fi
# Allow the native sequence-preparation helpers to be called without starting
# a gene-family analysis, as with the annotation and transcriptome cores.
if [[ "${GG_CORE_SOURCE_ONLY:-0}" == 1 ]]; then
  return 0 2>/dev/null || exit 0
fi

query_blast_method=$(echo "${query_blast_method}" | tr '[:upper:]' '[:lower:]')
mode_gene_evolution=$(echo "${mode_gene_evolution:-query2family}" | tr '[:upper:]' '[:lower:]')
gene_evolution_profile=$(echo "${gene_evolution_profile:-default}" | tr '[:upper:]' '[:lower:]')
input_sequence_mode=$(gg_normalize_input_sequence_mode "${input_sequence_mode}")
csubst_nonsyn_recode=$(echo "${csubst_nonsyn_recode:-${GG_COMMON_CSUBST_NONSYN_RECODE:-no}}" | tr '[:upper:]' '[:lower:]')
csubst_resolve_binary_foreground=$(echo "${csubst_resolve_binary_foreground:-no}" | tr '[:upper:]' '[:lower:]')
csubst_scan_unit_mode=$(echo "${csubst_scan_unit_mode:-clade}" | tr '[:upper:]' '[:lower:]')
csubst_scan_match=$(echo "${csubst_scan_match:-any2spe}" | tr '[:upper:]' '[:lower:]')
csubst_scan_min_event_pp="${csubst_scan_min_event_pp:-0.5}"
csubst_scan_min_support="${csubst_scan_min_support:-2}"
csubst_scan_other_scope=$(echo "${csubst_scan_other_scope:-all}" | tr '[:upper:]' '[:lower:]')
csubst_scan_site_plot=$(echo "${csubst_scan_site_plot:-yes}" | tr '[:upper:]' '[:lower:]')
csubst_scan_tree_site_plot_format=$(echo "${csubst_scan_tree_site_plot_format:-pdf}" | tr '[:upper:]' '[:lower:]')
csubst_scan_tree_site_plot_max_sites="${csubst_scan_tree_site_plot_max_sites:-30}"
uniprot_annotation_method=$(echo "${uniprot_annotation_method:-mmseqs2}" | tr '[:upper:]' '[:lower:]')
tree_rooting_method=$(echo "${tree_rooting_method}" | tr '[:upper:]' '[:lower:]')
pgls_methods=$(printf '%s' "${pgls_methods}" | tr '[:upper:]' '[:lower:]' | tr -d '[:space:]')
species_expression_aggregation=$(printf '%s' "${species_expression_aggregation}" | tr '[:upper:]' '[:lower:]')
species_paralog_missing=$(printf '%s' "${species_paralog_missing}" | tr '[:upper:]' '[:lower:]')
rsc_predictor_mode=$(printf '%s' "${rsc_predictor_mode}" | tr '[:upper:]' '[:lower:]')
rsc_event_source=$(printf '%s' "${rsc_event_source}" | tr '[:upper:]' '[:lower:]')
rsc_speciation_coverage=$(printf '%s' "${rsc_speciation_coverage}" | tr '[:upper:]' '[:lower:]')
rsc_event_weighting=$(printf '%s' "${rsc_event_weighting}" | tr '[:upper:]' '[:lower:]')
rsc_model=$(printf '%s' "${rsc_model}" | tr '[:upper:]' '[:lower:]')
rsc_gene_branch_length=$(printf '%s' "${rsc_gene_branch_length}" | tr '[:upper:]' '[:lower:]')
rsc_gene_evolution_model=$(printf '%s' "${rsc_gene_evolution_model}" | tr '[:upper:]' '[:lower:]')
rsc_gene_evolution_parameter=$(printf '%s' "${rsc_gene_evolution_parameter}" | tr '[:upper:]' '[:lower:]')
rsc_species_branch_length=$(printf '%s' "${rsc_species_branch_length}" | tr '[:upper:]' '[:lower:]')
rsc_species_evolution_model=$(printf '%s' "${rsc_species_evolution_model}" | tr '[:upper:]' '[:lower:]')
rsc_species_evolution_parameter=$(printf '%s' "${rsc_species_evolution_parameter}" | tr '[:upper:]' '[:lower:]')
rsc_inference=$(printf '%s' "${rsc_inference}" | tr '[:upper:]' '[:lower:]')
rsc_reml=$(printf '%s' "${rsc_reml}" | tr '[:upper:]' '[:lower:]')
rsc_unmatched=$(printf '%s' "${rsc_unmatched}" | tr '[:upper:]' '[:lower:]')
rsc_within_variance=$(printf '%s' "${rsc_within_variance}" | tr '[:upper:]' '[:lower:]')
rsc_technical_aggregation=$(printf '%s' "${rsc_technical_aggregation}" | tr '[:upper:]' '[:lower:]')
rsc_predictor_within_variance=$(printf '%s' "${rsc_predictor_within_variance}" | tr '[:upper:]' '[:lower:]')
rsc_predictor_technical_aggregation=$(printf '%s' "${rsc_predictor_technical_aggregation}" | tr '[:upper:]' '[:lower:]')
rsc_factor_coding=$(printf '%s' "${rsc_factor_coding}" | tr '[:upper:]' '[:lower:]')
rsc_categorical_replicate_policy=$(printf '%s' "${rsc_categorical_replicate_policy}" | tr '[:upper:]' '[:lower:]')
rsc_event_random_effect=$(printf '%s' "${rsc_event_random_effect}" | tr '[:upper:]' '[:lower:]')
rsc_lineage_random_slope=$(printf '%s' "${rsc_lineage_random_slope}" | tr '[:upper:]' '[:lower:]')
rsc_lineage_inference=$(printf '%s' "${rsc_lineage_inference}" | tr '[:upper:]' '[:lower:]')
rsc_lineage_leave_one_out=$(printf '%s' "${rsc_lineage_leave_one_out}" | tr '[:upper:]' '[:lower:]')
rsc_categorical_origin_diagnostics=$(printf '%s' "${rsc_categorical_origin_diagnostics}" | tr '[:upper:]' '[:lower:]')
rsc_origin_leave_one_out=$(printf '%s' "${rsc_origin_leave_one_out}" | tr '[:upper:]' '[:lower:]')
rsc_allow_large_dense=$(printf '%s' "${rsc_allow_large_dense}" | tr '[:upper:]' '[:lower:]')
apply_gene_evolution_profile
validate_reconciliation_backend || exit $?
gene_evolution_plot_only=${gene_evolution_plot_only:-0}
gene_evolution_plot_frozen_summary=${gene_evolution_plot_frozen_summary:-0}
gene_evolution_plot_producer_support=${gene_evolution_plot_producer_support:-}
if [[ -n "${gene_evolution_plot_producer_support}" && "${gene_evolution_plot_frozen_summary}" != 1 ]]; then
  echo "gene_evolution_plot_producer_support requires frozen-summary plotting." >&2
  exit 3
fi
case "${gene_evolution_plot_frozen_summary}" in
  0) ;;
  1)
    if [[ "${gene_evolution_plot_only}" != 1 ]]; then
      echo "gene_evolution_plot_frozen_summary requires gene_evolution_plot_only=1." >&2
      exit 3
    fi
    ;;
  *) echo "gene_evolution_plot_frozen_summary must be 0 or 1." >&2; exit 3 ;;
esac
frozen_plot_runtime=${GG_FROZEN_PLOT_RUNTIME:-}
if [[ -n "${frozen_plot_runtime}" ]]; then
  if [[ "${gene_evolution_plot_frozen_summary}" != 1 ||
        "${frozen_plot_runtime}" != /* ||
        ! "${frozen_plot_runtime##*/}" =~ ^[0-9a-f]{64}$ ]]; then
    echo "GG_FROZEN_PLOT_RUNTIME requires frozen-summary plotting and an absolute, content-addressed runtime." >&2
    exit 3
  fi
fi
gene_evolution_statistics_only=${gene_evolution_statistics_only:-0}
statistics_reuse_generax=0
case "${gene_evolution_statistics_only}" in
  0) ;;
  1)
    if [[ "${mode_gene_evolution}" != "orthogroup" || ${gg_debug_mode:-0} -ne 0 || ${gene_evolution_plot_only} -ne 0 ]]; then
      echo "gene_evolution_statistics_only=1 requires orthogroup mode, debug mode off and plot-only mode off." >&2
      exit 1
    fi
    statistics_reuse_generax=${run_generax}
    while IFS= read -r statistics_only_flag; do
      if [[ ${statistics_only_flag} == run_* ]]; then printf -v "${statistics_only_flag}" '%s' 0; fi
    done < <(gg_print_entrypoint_config_vars gg_gene_evolution_entrypoint.sh)
    unset statistics_only_flag
    run_reconciliation=1
    run_summary=1
    gg_skip_disabled_artifact_checks=1
    echo "gene_evolution_statistics_only=1: reusing existing gene trees for LCA and method-separated statistics."
    ;;
  *) echo "Invalid gene_evolution_statistics_only=${gene_evolution_statistics_only}; expected 0 or 1." >&2; exit 1 ;;
esac
case "${gene_evolution_plot_only}" in
  0) ;;
  1)
    if [[ "${mode_gene_evolution}" != "orthogroup" || ${gg_debug_mode:-0} -ne 0 || ${run_tree_plot} -ne 1 ]]; then
      echo "gene_evolution_plot_only=1 requires orthogroup mode, run_tree_plot=1 and debug mode off." >&2
      exit 1
    fi
    if ! declare -F gg_print_entrypoint_config_vars >/dev/null 2>&1; then
      echo "The registered gene-evolution stage flags are unavailable." >&2
      exit 1
    fi
    while IFS= read -r gene_plot_only_flag; do
      if [[ ${gene_plot_only_flag} == run_* && ${gene_plot_only_flag} != run_tree_plot ]]; then
        printf -v "${gene_plot_only_flag}" '%s' 0
      fi
    done < <(gg_print_entrypoint_config_vars gg_gene_evolution_entrypoint.sh)
    unset gene_plot_only_flag
    gg_skip_disabled_artifact_checks=1
    echo "gene_evolution_plot_only=1: retaining existing upstream outputs for verified summary and tree plotting."
    ;;
  *)
    echo "Invalid gene_evolution_plot_only=${gene_evolution_plot_only}; expected 0 or 1." >&2
    exit 1
    ;;
esac
pgls_run_rsc=0
if [[ "${pgls_methods}" == "all" ]]; then
  pgls_methods="rsc,species-nwkit"
fi
if [[ -z "${pgls_methods}" ]]; then
  echo "pgls_methods must select at least one method." >&2
  exit 1
fi
pgls_seen_methods=","
IFS=',' read -r -a pgls_method_items <<< "${pgls_methods}"
for pgls_method in "${pgls_method_items[@]}"; do
  if [[ "${pgls_seen_methods}" == *",${pgls_method},"* ]]; then
    echo "pgls_methods contains a duplicate method: ${pgls_method}" >&2
    exit 1
  fi
  pgls_seen_methods+="${pgls_method},"
  case "${pgls_method}" in
    rsc) pgls_run_rsc=1 ;;
    species-nwkit) : ;;
    *)
      echo "Invalid pgls_methods entry: ${pgls_method}. Use rsc, species-nwkit, or all." >&2
      exit 1
      ;;
  esac
done
unset pgls_method pgls_method_items pgls_seen_methods
if [[ ${run_expression_trait_pgls} -eq 1 ]]; then
  rsc_validate_choice species_expression_aggregation "${species_expression_aggregation}" sum mean max all
  rsc_validate_choice species_paralog_missing "${species_paralog_missing}" error ignore
  rsc_validate_choice rsc_predictor_mode "${rsc_predictor_mode}" separate joint
  rsc_validate_choice rsc_event_source "${rsc_event_source}" auto nhx lca species-overlap
  rsc_validate_choice rsc_speciation_coverage "${rsc_speciation_coverage}" complete any
  rsc_validate_choice rsc_event_weighting "${rsc_event_weighting}" event contrast
  rsc_validate_choice rsc_model "${rsc_model}" hierarchical replicate-reml cluster-hc1
  rsc_validate_choice rsc_gene_branch_length "${rsc_gene_branch_length}" original unit
  rsc_validate_choice rsc_species_branch_length "${rsc_species_branch_length}" original unit
  rsc_validate_choice rsc_gene_evolution_model "${rsc_gene_evolution_model}" brownian lambda ou kappa delta eb acdc independent
  rsc_validate_choice rsc_species_evolution_model "${rsc_species_evolution_model}" brownian lambda ou kappa delta eb acdc independent
  rsc_validate_choice rsc_inference "${rsc_inference}" wald parametric-bootstrap
  rsc_validate_choice rsc_reml "${rsc_reml}" yes no
  rsc_validate_choice rsc_unmatched "${rsc_unmatched}" error warn ignore
  rsc_validate_choice rsc_within_variance "${rsc_within_variance}" pooled leaf known-se
  rsc_validate_choice rsc_technical_aggregation "${rsc_technical_aggregation}" error mean
  rsc_validate_choice rsc_predictor_within_variance "${rsc_predictor_within_variance}" pooled leaf known-se
  rsc_validate_choice rsc_predictor_technical_aggregation "${rsc_predictor_technical_aggregation}" error mean
  rsc_validate_choice rsc_factor_coding "${rsc_factor_coding}" treatment sum
  rsc_validate_choice rsc_categorical_replicate_policy "${rsc_categorical_replicate_policy}" error latent
  rsc_validate_choice rsc_event_random_effect "${rsc_event_random_effect}" auto yes no
  rsc_validate_choice rsc_lineage_random_slope "${rsc_lineage_random_slope}" auto yes no
  rsc_validate_choice rsc_lineage_inference "${rsc_lineage_inference}" none likelihood-ratio parametric-bootstrap
  rsc_validate_choice rsc_lineage_leave_one_out "${rsc_lineage_leave_one_out}" yes no
  rsc_validate_choice rsc_categorical_origin_diagnostics "${rsc_categorical_origin_diagnostics}" none stochastic-map
  rsc_validate_choice rsc_origin_leave_one_out "${rsc_origin_leave_one_out}" yes no
  rsc_validate_choice rsc_allow_large_dense "${rsc_allow_large_dense}" yes no
  rsc_validate_evolution_parameter rsc_gene_evolution_parameter "${rsc_gene_evolution_parameter}"
  rsc_validate_evolution_parameter rsc_species_evolution_parameter "${rsc_species_evolution_parameter}"
  if [[ "${rsc_gene_evolution_model}" =~ ^(brownian|independent)$ && "${rsc_gene_evolution_parameter}" != "auto" ]]; then
    echo "${rsc_gene_evolution_model} has no gene-evolution shape parameter; set rsc_gene_evolution_parameter=auto." >&2
    exit 1
  fi
  if [[ "${rsc_species_evolution_model}" =~ ^(brownian|independent)$ && "${rsc_species_evolution_parameter}" != "auto" ]]; then
    echo "${rsc_species_evolution_model} has no species-evolution shape parameter; set rsc_species_evolution_parameter=auto." >&2
    exit 1
  fi
  rsc_validate_positive_integer rsc_bootstrap_replicates "${rsc_bootstrap_replicates}"
  if (( rsc_bootstrap_replicates < 2 )); then
    echo "rsc_bootstrap_replicates must be at least 2." >&2
    exit 1
  fi
  rsc_validate_nonnegative_integer rsc_seed "${rsc_seed}"
  rsc_validate_positive_integer rsc_min_species_events "${rsc_min_species_events}"
  rsc_validate_positive_integer rsc_origin_map_replicates "${rsc_origin_map_replicates}"
  rsc_validate_positive_integer rsc_origin_map_threads "${rsc_origin_map_threads}"
  rsc_validate_probability rsc_confidence_level "${rsc_confidence_level}"
  rsc_validate_probability rsc_origin_min_posterior "${rsc_origin_min_posterior}"
  if [[ -z "${rsc_responses//[[:space:]]/}" || -z "${rsc_predictors//[[:space:]]/}" ]]; then
    echo "rsc_responses and rsc_predictors must not be empty when run_expression_trait_pgls=1." >&2
    exit 1
  fi
  if [[ "${rsc_within_variance}" == "known-se" && -z "${rsc_expression_sample_metadata}" ]]; then
    echo "rsc_within_variance=known-se requires rsc_expression_sample_metadata." >&2
    exit 1
  fi
  if [[ -n "${species_paralog_sampling_covariance}" && "${rsc_within_variance}" != "known-se" ]]; then
    echo "species_paralog_sampling_covariance requires rsc_within_variance=known-se; raw paired biological replicates already preserve cross-paralog covariance after aggregation." >&2
    exit 1
  fi
  if [[ "${rsc_within_variance}" == "known-se" && "${rsc_technical_aggregation}" != "error" ]]; then
    echo "rsc_within_variance=known-se cannot use rsc_technical_aggregation; provide one summarized mean and SE per gene/response." >&2
    exit 1
  fi
  if [[ -n "${rsc_predictor_technical_id}${rsc_predictor_batch}" && -z "${rsc_predictor_biological_id}" ]]; then
    echo "RSC predictor technical-replicate and batch columns require rsc_predictor_biological_id." >&2
    exit 1
  fi
  if [[ "${rsc_predictor_within_variance}" == "known-se" && -z "${rsc_predictor_standard_error_columns}" ]]; then
    echo "rsc_predictor_within_variance=known-se requires rsc_predictor_standard_error_columns." >&2
    exit 1
  fi
  if [[ "${rsc_predictor_within_variance}" == "known-se" && -n "${rsc_predictor_biological_id}${rsc_predictor_technical_id}${rsc_predictor_batch}" ]]; then
    echo "rsc_predictor_within_variance=known-se requires one summarized row per species and cannot use predictor replicate IDs or batch." >&2
    exit 1
  fi
  if [[ "${rsc_predictor_within_variance}" == "known-se" && "${rsc_predictor_technical_aggregation}" != "error" ]]; then
    echo "rsc_predictor_within_variance=known-se cannot use rsc_predictor_technical_aggregation." >&2
    exit 1
  fi
  if [[ -n "${rsc_predictor_standard_error_columns}${rsc_predictor_sample_size_columns}" && "${rsc_predictor_within_variance}" != "known-se" ]]; then
    echo "RSC predictor standard-error/sample-size columns require rsc_predictor_within_variance=known-se." >&2
    exit 1
  fi
  if [[ "${rsc_origin_leave_one_out}" == "yes" && "${rsc_categorical_origin_diagnostics}" != "stochastic-map" ]]; then
    echo "rsc_origin_leave_one_out=yes requires rsc_categorical_origin_diagnostics=stochastic-map." >&2
    exit 1
  fi
  if [[ "${rsc_model}" == "cluster-hc1" && "${rsc_inference}" != "wald" ]]; then
    echo "rsc_model=cluster-hc1 supports only rsc_inference=wald." >&2
    exit 1
  fi
  if [[ "${rsc_model}" == "cluster-hc1" && ! "${rsc_gene_evolution_model}" =~ ^(brownian|independent)$ && "${rsc_gene_evolution_parameter}" == "auto" ]]; then
    echo "Automatic gene evolution-parameter estimation requires a likelihood-based RSC model." >&2
    exit 1
  fi
  if [[ "${rsc_model}" != "hierarchical" && ( "${rsc_event_random_effect}" == "yes" || "${rsc_lineage_random_slope}" == "yes" ) ]]; then
    echo "Explicit RSC random effects require rsc_model=hierarchical." >&2
    exit 1
  fi
  if [[ "${rsc_model}" != "hierarchical" && "${rsc_lineage_inference}" != "none" ]]; then
    echo "rsc_lineage_inference requires rsc_model=hierarchical." >&2
    exit 1
  fi
  if [[ "${rsc_lineage_random_slope}" == "no" && "${rsc_lineage_inference}" != "none" ]]; then
    echo "rsc_lineage_inference requires lineage random slopes." >&2
    exit 1
  fi
  if [[ "${rsc_model}" == "cluster-hc1" && "${rsc_lineage_leave_one_out}" == "yes" ]]; then
    echo "rsc_lineage_leave_one_out requires a likelihood-based RSC model." >&2
    exit 1
  fi
  if [[ "${rsc_model}" == "cluster-hc1" && ( "${rsc_within_variance}" == "known-se" || "${rsc_predictor_within_variance}" == "known-se" || -n "${rsc_predictor_biological_id}" ) ]]; then
    echo "rsc_model=cluster-hc1 cannot use response or predictor sampling uncertainty." >&2
    exit 1
  fi
fi
if [[ "${mode_gene_evolution}" != "orthogroup" && "${mode_gene_evolution}" != "query2family" ]]; then
  echo "Invalid mode_gene_evolution: ${mode_gene_evolution}"
  echo 'mode_gene_evolution must be either "orthogroup" or "query2family". Exiting.'
  exit 1
fi
if [[ "${tree_rooting_method}" != "midpoint" && "${tree_rooting_method}" != "mad" && "${tree_rooting_method}" != "md" && "${tree_rooting_method}" != "reconciliation" ]]; then
  echo "Invalid tree_rooting_method: ${tree_rooting_method}"
  echo "tree_rooting_method must be one of mad, reconciliation, midpoint, md. Exiting."
  exit 1
fi
if [[ "${uniprot_annotation_method}" != "blastp" && "${uniprot_annotation_method}" != "mmseqs2" ]]; then
  echo "Invalid uniprot_annotation_method: ${uniprot_annotation_method}"
  echo 'uniprot_annotation_method must be either "blastp" or "mmseqs2". Exiting.'
  exit 1
fi
if [[ "${csubst_nonsyn_recode}" == "3di20" && "${input_sequence_mode}" == "protein" ]]; then
  echo 'csubst_nonsyn_recode=3di20 requires full CDS input; protein-only input is unsupported.' >&2
  exit 1
fi
case "${csubst_nonsyn_recode}" in
  no|3di20|dayhoff6|sr6|kgb6|sr4|dayhoff9|dayhoff12|dayhoff15|dayhoff18|srchisq6|kgbauto6)
    ;;
  *)
    echo "Invalid csubst_nonsyn_recode: ${csubst_nonsyn_recode}"
    echo 'csubst_nonsyn_recode must be one of no, 3di20, dayhoff6, sr6, kgb6, sr4, dayhoff9, dayhoff12, dayhoff15, dayhoff18, srchisq6, kgbauto6. Exiting.'
    exit 1
    ;;
esac
case "${csubst_resolve_binary_foreground}" in
  yes|no)
    ;;
  *)
    echo "Invalid csubst_resolve_binary_foreground: ${csubst_resolve_binary_foreground}"
    echo 'csubst_resolve_binary_foreground must be either "yes" or "no". Exiting.'
    exit 1
    ;;
esac
case "${csubst_scan_unit_mode}" in
  lineage|stem|clade)
    ;;
  *)
    echo "Invalid csubst_scan_unit_mode: ${csubst_scan_unit_mode}"
    echo 'csubst_scan_unit_mode must be one of lineage, stem, clade. Exiting.'
    exit 1
    ;;
esac
case "${csubst_scan_other_scope}" in
  all|sister)
    ;;
  *)
    echo "Invalid csubst_scan_other_scope: ${csubst_scan_other_scope}"
    echo 'csubst_scan_other_scope must be either "all" or "sister". Exiting.'
    exit 1
    ;;
esac
case "${csubst_scan_site_plot}" in
  yes|no)
    ;;
  *)
    echo "Invalid csubst_scan_site_plot: ${csubst_scan_site_plot}"
    echo 'csubst_scan_site_plot must be either "yes" or "no". Exiting.'
    exit 1
    ;;
esac
case "${csubst_scan_tree_site_plot_format}" in
  pdf|png|svg)
    ;;
  *)
    echo "Invalid csubst_scan_tree_site_plot_format: ${csubst_scan_tree_site_plot_format}"
    echo 'csubst_scan_tree_site_plot_format must be one of pdf, png, svg. Exiting.'
    exit 1
    ;;
esac
apply_gene_evolution_input_sequence_mode
if [[ "${mode_gene_evolution}" == "query2family" && ${run_query_blast} -eq 1 ]]; then
  if [[ "${query_blast_method}" != "tblastn" && "${query_blast_method}" != "diamond" ]]; then
    echo "Invalid query_blast_method: ${query_blast_method}"
    echo 'query_blast_method must be either "tblastn" or "diamond". Exiting.'
    exit 1
  fi
fi
case "${mode_gene_evolution}" in
  "orthogroup")
    dir_output_active="${gg_workspace_output_dir}/orthogroup"
    orthogroup_catalog_dir=$(gg_orthogroup_catalog_path "${orthogroup_catalog_name:-Orthogroups_filtered}") || exit $?
    file_orthogroup_genecount_selected="${orthogroup_catalog_dir}/Orthogroups.GeneCount.selected.tsv"
    if [[ ! -s "${file_orthogroup_genecount_selected}" ]]; then
      echo "Orthogroup gene-count table not found: ${file_orthogroup_genecount_selected}"
      exit 1
    fi
    if [[ ! "${GG_ARRAY_TASK_ID}" =~ ^[0-9]+$ ]] || [[ ${GG_ARRAY_TASK_ID} -lt 1 ]]; then
      echo "Invalid GG_ARRAY_TASK_ID value (must be a positive integer): ${GG_ARRAY_TASK_ID}"
      exit 1
    fi
    # Remember the selected ID, but validate the entire catalog before using it.
    # Match IDs byte-for-byte. Only the tab-delimited first field is needed.
    if ! catalog_selection=$(LC_ALL=C awk -F'\t' -v row="${GG_ARRAY_TASK_ID}" '
      NR > 1 {
        id = $1
        if (index(id, "\r")) sub(/\r$/, "", id)
        if (id == "" || id in seen) {
          print "Invalid or duplicate orthogroup family identity at row " (NR - 1) ": " id > "/dev/stderr"
          bad = 1
          exit 1
        }
        seen[id] = 1
        if (NR == row + 1) selected = id
      }
      END { if (!bad) printf "%d\t%s\n", (NR > 0 ? NR - 1 : 0), selected }
    ' "${file_orthogroup_genecount_selected}"); then
      echo "Refusing to start gg_gene_evolution with an ambiguous orthogroup catalog." >&2
      exit 1
    fi
    IFS=$'\t' read -r num_orthogroups og_id <<< "${catalog_selection}"
    if [[ ${num_orthogroups} -le 0 ]]; then
      echo "No orthogroup rows were found in: ${file_orthogroup_genecount_selected}"
      exit 1
    fi
    if [[ ${GG_ARRAY_TASK_ID} -gt ${num_orthogroups} ]]; then
      echo "GG_ARRAY_TASK_ID=${GG_ARRAY_TASK_ID} is out of range for ${num_orthogroups} orthogroups in: ${file_orthogroup_genecount_selected}"
      exit 1
    fi
    if [[ -z "${og_id}" ]]; then
      echo "Failed to read OrthoGroup ID at row ${GG_ARRAY_TASK_ID} from: ${file_orthogroup_genecount_selected}"
      exit 1
    fi
    echo "OrthoGroup ID: ${og_id}"
    run_extract_query_fasta=0
    run_query_blast=0
    run_orthogroup_extraction=0
    ;;
  "query2family")
    dir_output_active="${gg_workspace_output_dir}/query2family"
    dir_genelist="${gg_workspace_input_dir}/query_gene"
    if [[ ! -d "${dir_genelist}" ]]; then
      echo "Input directory does not exist: ${dir_genelist}"
      exit 1
    fi
    files=()
    mapfile -t files < <(find "${dir_genelist}" -mindepth 1 -maxdepth 1 -type f ! -name '.*' | sort)
    if [[ ${#files[@]} -eq 0 ]]; then
      echo "Input directory is empty: ${dir_genelist}"
      exit 1
    fi
    if [[ ! "${GG_ARRAY_TASK_ID}" =~ ^[0-9]+$ ]] || [[ ${GG_ARRAY_TASK_ID} -lt 1 ]]; then
      echo "Invalid GG_ARRAY_TASK_ID value (must be a positive integer): ${GG_ARRAY_TASK_ID}"
      exit 1
    fi
    idx=$((GG_ARRAY_TASK_ID - 1))
    if [[ ${idx} -ge ${#files[@]} ]]; then
      echo "Input genelist file not found, probably due to out-of-range GG_ARRAY_TASK_ID=${GG_ARRAY_TASK_ID}. Number of files: ${#files[@]}"
      exit 1
    fi
    file_query_gene="${files[${idx}]}"
    og_id="$(basename "${file_query_gene}")"
    echo "mode_gene_evolution=query2family: ${#files[@]} input genelist file(s) were detected in ${dir_genelist}/"
    echo "mode_gene_evolution=query2family: Input genelist file = ${file_query_gene}"
    echo "output file prefix: ${og_id}"
    if [[ ! -f "${file_query_gene}" ]]; then
      echo "Input genelist file not found, probably due to out-of-range GG_ARRAY_TASK_ID=${GG_ARRAY_TASK_ID}: ${file_query_gene}"
      exit 1
    fi
    ;;
  *)
    echo "Invalid mode_gene_evolution: ${mode_gene_evolution}. Exiting."
    exit 1
    ;;
esac
if [[ -z "$og_id" ]]; then
  echo "og_id is empty. Exiting."
  exit 1
fi

gene_family_store_script="${gg_support_dir}/gene_family_output_store.py"
# A backend mismatch must stop before locks, recovery, scratch cleanup,
# parameter copies, ZIP materialization or any other family writes.
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  python "${gg_support_dir}/gg_aioi.py" prepare-workspace "${dir_output_active}" "${og_id}" \
    "${file_query_gene:-}" "${species_label_map_tsv:-}" "${representative_inputs:-}" || exit 1
fi
gene_family_store_context_args=(
  --root "${dir_output_active}"
  --mode "${mode_gene_evolution}"
)
if [[ "${mode_gene_evolution}" == "query2family" ]]; then
  gene_family_store_context_args+=(--query-dir "${dir_genelist}")
else
  gene_family_store_context_args+=(--genecount "${file_orthogroup_genecount_selected}")
fi
for gene_family_storage_conversion_marker in \
  "${dir_output_active}/.gg_store/storage-conversion.pending" \
  "${dir_output_active}/.gg_archives/storage-conversion.pending"
do
  if [[ -e "${gene_family_storage_conversion_marker}" || -L "${gene_family_storage_conversion_marker}" ]]; then
    echo "Gene-family storage conversion is in progress or needs to be resumed: ${gene_family_storage_conversion_marker}" >&2
    echo "Refusing to start gg_gene_evolution until convert-storage finishes." >&2
    exit 1
  fi
done
if [[
  "${gene_family_output_storage}" == "files"
  && (
    -d "${dir_output_active}/.gg_store/index"
    || -f "${dir_output_active}/.gg_store/index.json"
    || ( -d "${dir_output_active}/.gg_archives" && ! -d "${dir_output_active}/.gg_archives/.aioi-publication" )
  )
]]; then
  echo "Warning: ZIP-backed artifacts exist below ${dir_output_active}, but gene_family_output_storage=${gene_family_output_storage}." >&2
  echo "The family can resume, but new outputs will remain raw; use storage mode zip to return them to ZIP." >&2
fi
gene_family_lock_path=$(python "${gene_family_store_script}" lock-path \
  --root "${dir_output_active}" --family-id "${og_id}") || exit 1
if [[ "${reconciliation_backend:-generax}" == generax ]]; then
  python "${gg_support_dir}/gg_aioi.py" reserve-legacy "${dir_output_active}" "${og_id}" || exit 1
fi
gene_family_run_lock_path="${dir_output_active}/.gg_run_locks/family.$(basename "${gene_family_lock_path}")"
if ! gg_shared_lock_acquire \
  "${gene_family_run_lock_path}" \
  "gene-family producer (${og_id})"
then
  echo "Failed to acquire the exclusive gene-family producer lock." >&2
  exit 1
fi
trap cleanup_tmp_dir_on_normal_exit EXIT
gg_shared_lock_start_heartbeat "${gene_family_run_lock_path}"
gene_family_run_lock_heartbeat_pid=${GG_SHARED_LOCK_HEARTBEAT_PID:-}
# A whole-job interruption can leave a prepared tree and materialized ZIP
# inputs. Restore the last committed pair before inspecting either backend.
if [[ -d "${dir_output_active}/.aioi-${og_id}.pending" ]]; then
  python "${gg_support_dir}/gg_aioi.py" recover-tree "${dir_output_active}" "${og_id}" || exit 1
fi
gene_family_task_tmp_dir="${dir_output_active}/tmp/${GG_ARRAY_TASK_ID}_${og_id}"
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  # Never process a stale materialization receipt or delete another task's files.
  mkdir -p -- "${dir_output_active}/.aioi-tmp" || exit 1
  gene_family_task_tmp_dir=$(mktemp -d "${dir_output_active}/.aioi-tmp/${GG_ARRAY_TASK_ID}.XXXXXXXX") || exit 1
elif [[ -e "${gene_family_task_tmp_dir}" && ${delete_preexisting_tmp_dir} -eq 1 ]]; then
  echo "$(date): Deleting preexisting ${gene_family_task_tmp_dir}"
  stale_receipt="${gene_family_task_tmp_dir}/.gg_materialized.jsonl"
  if [[ -s "${stale_receipt}" ]]; then
    if ! python "${gene_family_store_script}" cleanup-materialized \
      --receipt "${stale_receipt}"
    then
      echo "Failed to clean the preexisting materialization receipt: ${stale_receipt}" >&2
      exit 1
    fi
    if [[ -s "${stale_receipt}" ]]; then
      echo "Refusing to remove tmp directory while its materialization receipt remains: ${stale_receipt}" >&2
      exit 1
    fi
  fi
  rm -rf -- "${gene_family_task_tmp_dir}"
fi
if [[
  "${gene_family_output_storage}" == "zip"
  || "${reconciliation_backend:-generax}" == aioi
  || -d "${dir_output_active}/.gg_store"
  || -d "${dir_output_active}/.gg_archives"
]]; then
  gene_family_gate_path=$(python "${gene_family_store_script}" lock-path \
    --root "${dir_output_active}" --family-id "${og_id}" --gate)
  if ! gg_advisory_shared_lock_acquire \
    "${gene_family_lock_path}" "${gene_family_gate_path}"
  then
    echo "Failed to acquire the gene-family lock." >&2
    exit 1
  fi
fi
# The run lock and shared family lock prevent collection while cancelling an
# earlier ZIP request. Files/debug runs must preserve their live outputs.
if [[ "${reconciliation_backend:-generax}" == generax &&
      ( "${gene_family_output_storage}" != "zip" || ${gg_debug_mode:-0} -ne 0 ) ]]; then
  python "${gene_family_store_script}" cancel-family-archive \
    --root "${dir_output_active}" --family-id "${og_id}" || exit 1
fi
if [[ "${gene_family_output_storage}" == "zip" ]]; then
  GG_FAMILY_OUTPUT_INVENTORY=$(python "${gene_family_store_script}" inventory-path \
    --root "${dir_output_active}" --family-id "${og_id}") || exit 1
  mkdir -p -- "${GG_FAMILY_OUTPUT_INVENTORY}" || exit 1
  export GG_FAMILY_OUTPUT_INVENTORY GG_FAMILY_OUTPUT_ROOT="${dir_output_active}"
  GG_FAMILY_OUTPUT_CANONICAL_ROOT=$(cd "${dir_output_active}" && pwd -P) || exit 1
  export GG_FAMILY_OUTPUT_CANONICAL_ROOT
fi
# Materialization needs a receipt ID, but it must not claim the family
# or replace the pending archive request until backend preflight succeeds.
gene_family_attempt="${GG_JOB_ID:-local}_${GG_ARRAY_TASK_ID:-1}_$$_$(date +%s)"
begin_gene_family_run() {
  gene_family_run_token="${gene_family_attempt}"
  gene_family_state_finalized=0
  if ! python "${gene_family_store_script}" mark-running \
    --root "${dir_output_active}" \
    --family-id "${og_id}" \
    --run-token "${gene_family_run_token}"
  then
    echo "Failed to record running gene-family state for ${og_id}." >&2
    exit 1
  fi
  # Publish a durable request before computation, so a scheduler kill cannot
  # leave a completed family absent from the collection queue.
  if [[ "${gene_family_output_storage}" == zip && ${gg_debug_mode:-0} -eq 0 ]]; then
    python "${gene_family_store_script}" enqueue-family \
      --root "${dir_output_active}" --mode "${mode_gene_evolution}" \
      "${gene_family_archive_write_args[@]}" \
      --family-id "${og_id}" --run-token "${gene_family_run_token}" || exit 1
  fi
}
if [[ "${reconciliation_backend:-generax}" == generax && "${gene_family_output_storage}" == zip ]]; then
  begin_gene_family_run
elif [[ "${reconciliation_backend:-generax}" == generax && ${gg_debug_mode:-0} -eq 0 &&
        ( -d "${dir_output_active}/.gg_store" || -d "${dir_output_active}/.gg_archives" ) ]]; then
  # Earlier attempts can leave a failed state over valid files. Continue
  # tracking failed retries only. Preserve a prior complete token on failure.
  tracked_family=$(PYTHONPATH="${gg_support_dir}${PYTHONPATH:+:${PYTHONPATH}}" python - "${dir_output_active}" "${og_id}" <<'PY'
import sys
from gene_family_output_store import GeneFamilyOutputStore

root, family = sys.argv[1:]
print(int(GeneFamilyOutputStore(root, family_filter=family).family_state(family) == "failed"))
PY
  ) || exit 1
  if [[ ${tracked_family} -eq 1 ]]; then begin_gene_family_run; fi
fi

dir_sp_genome="${gg_workspace_input_dir}/species_genome"
dir_sp_gff="${gg_workspace_input_dir}/species_gff"
dir_sp_expression="${gg_workspace_input_dir}/species_expression"
dir_sp_cds="${gg_workspace_input_dir}/species_cds"
if [[ -z "${representative_inputs}" && -d "${gg_workspace_output_dir}/species_cds_resolved" ]]; then
  dir_sp_cds=$(python "${gg_support_dir}/cds_resolution.py" \
    --source-dir "${dir_sp_cds}" \
    --output-dir "${gg_workspace_output_dir}/species_cds_resolved" \
    --view-dir "${gg_workspace_output_dir}/species_cds_resolved_views")
fi
dir_sp_protein_input="$(gg_species_protein_input_dir_path "${gg_workspace_input_dir}")"
if [[ -n "${representative_inputs}" ]]; then
  representative_layout_field=layout
  [[ "${input_sequence_mode}" != cds ]] || representative_layout_field=coding_layout
  representative_layout=$(python "${gg_support_dir}/gene_model_refinement.py" verify-inputs --inputs "${representative_inputs}" --field "${representative_layout_field}") || exit $?
  IFS=$'\t' read -r dir_sp_cds dir_sp_protein_input dir_sp_gff dir_sp_genome representative_map representative_genetic_codes representative_codon_code <<< "${representative_layout}"
  [[ -z "${representative_codon_code}" ]] || genetic_code="${representative_codon_code}"
  representative_map_args=(--representative-map "${representative_map}")
fi

dir_sp_blastdb="${gg_workspace_output_dir}/species_cds_blastdb"
dir_fasta_sequence_store="${gg_workspace_output_dir}/.gg_cache/fasta_sequence_store"
dir_synteny_gene_cache="${gg_workspace_output_dir}/species_gff_info"
if [[ -n "${representative_inputs}" ]]; then
  dir_fasta_sequence_store=$(python "${gg_support_dir}/fasta_sequence_store.py" namespace \
    --root "${dir_fasta_sequence_store}" --representative-inputs "${representative_inputs}" \
    --view "${input_sequence_mode}") || exit $?
  dir_synteny_gene_cache="${dir_fasta_sequence_store}/synteny_gene_info"
  dir_sp_blastdb="${dir_fasta_sequence_store}/species_cds_blastdb"
fi
file_species_cds_store_db="${dir_fasta_sequence_store}/species_cds.sqlite3"
file_species_cds_store_manifest="${dir_fasta_sequence_store}/species_cds.json"
file_species_analysis_cds_store_db="${dir_fasta_sequence_store}/analysis_cds.sqlite3"
file_species_analysis_cds_store_manifest="${dir_fasta_sequence_store}/analysis_cds.json"
file_species_protein_store_db="${dir_fasta_sequence_store}/species_protein.sqlite3"
file_species_protein_store_manifest="${dir_fasta_sequence_store}/species_protein.json"
file_species_genetic_code="$(gg_species_genetic_code_table_path "${gg_workspace_input_dir}")"
[[ -z "${representative_genetic_codes:-}" ]] || file_species_genetic_code="${representative_genetic_codes}"
file_species_genetic_code_resolved="${dir_output_active}/parameters/${og_id}_species_genetic_code.resolved.tsv"
if [[ "${mode_gene_evolution}" == "query2family" && "${input_sequence_mode}" == "protein" ]]; then
  if ! species_protein_input_has_files; then
    echo 'query2family protein mode requires species_protein inputs. Translate CDS with the per-species genetic codes before running.' >&2
    exit 1
  fi
  check_species_protein_dir "${dir_sp_protein_input}"
  check_if_species_files_unique "${dir_sp_protein_input}" fasta
fi
annotation_species_resolved=""
treevis_clade_ortholog_prefix=""
annotation_species_candidates=()
if [[ "${input_sequence_mode}" == "protein" ]]; then
  mapfile -t annotation_species_candidates < <(gg_species_names_from_fasta_dir "${dir_sp_protein_input}")
fi
if [[ ${#annotation_species_candidates[@]} -eq 0 ]]; then
  mapfile -t annotation_species_candidates < <(gg_species_names_from_fasta_dir "${dir_sp_cds}")
fi
if annotation_species_resolved=$(gg_resolve_annotation_species "${annotation_species}" "${annotation_species_candidates[@]}"); then
  if [[ -n "${annotation_species_resolved}" ]]; then
    treevis_clade_ortholog_prefix="${annotation_species_resolved}_"
  fi
fi
file_sp_trait="${gg_workspace_input_dir}/species_trait/species_trait.tsv"
if [[ -n "${rsc_expression_sample_metadata}" && "${rsc_expression_sample_metadata}" != /* ]]; then
  rsc_expression_sample_metadata="${gg_workspace_dir}/${rsc_expression_sample_metadata}"
fi
if [[ -n "${species_paralog_sampling_covariance}" && "${species_paralog_sampling_covariance}" != /* ]]; then
  species_paralog_sampling_covariance="${gg_workspace_dir}/${species_paralog_sampling_covariance}"
fi
orthogroup_catalog_dir=$(gg_orthogroup_catalog_path "${orthogroup_catalog_name:-Orthogroups_filtered}") || exit $?
file_og="${orthogroup_catalog_dir}/Orthogroups.selected.tsv"
file_og_parameters_dir="${dir_output_active}/parameters"
dir_species_tree="${gg_workspace_output_dir}/species_tree"
dir_species_tree_summary="${dir_species_tree}/species_tree_summary"
if [[ -s "${dir_species_tree_summary}/dated_species_tree.nwk" ]]; then
  species_tree_basename="dated_species_tree"
  species_tree="${dir_species_tree_summary}/${species_tree_basename}.nwk"
  python "${gg_support_dir}/mcmctree_status.py" warn --tree "${species_tree}" \
    --status "${species_tree}.convergence.json"
elif [[ -s "${dir_species_tree_summary}/undated_species_tree.nwk" ]]; then
  species_tree_basename="undated_species_tree"
  species_tree="${dir_species_tree_summary}/${species_tree_basename}.nwk"
else
  species_tree_basename="undated_species_tree"
  species_tree="${dir_species_tree_summary}/${species_tree_basename}.nwk"
fi
species_tree_generax="${file_og_parameters_dir}/${species_tree_basename}.generax.nwk" # generated later
species_tree_pruned="${file_og_parameters_dir}/${species_tree_basename}.pruned.nwk"
if [[ -n "${frozen_plot_runtime}" ]]; then
  species_tree_pruned="${frozen_plot_runtime}/${species_tree_basename}.pruned.nwk"
fi
ensure_dir "${file_og_parameters_dir}"
if [[ "${radte_species_intervals_tsv}" != auto && "${radte_species_intervals_tsv}" != none && "${radte_species_intervals_tsv}" != /* ]]; then
  radte_species_intervals_tsv="${gg_workspace_dir}/${radte_species_intervals_tsv}"
fi
dir_rpsblastdb="/usr/local/db/Pfam_LE"

# Directory PATHs
# Directories for temporary files
dir_tmp=$(gg_task_tmp_path "${gene_family_task_tmp_dir}") || exit 1
gene_family_materialization_receipt="${gene_family_task_tmp_dir}/.gg_materialized.jsonl"
ensure_dir "${gene_family_task_tmp_dir}"

# File PATHs
# Alignment and gene tree preparation and others
file_og_query_aa_fasta="${dir_output_active}/query_aa_fasta/${og_id}_query.aa.fa.gz"
file_og_query_blast="${dir_output_active}/query_blast/${og_id}_query_blast.tsv"
file_og_cds_fasta="${dir_output_active}/cds_fasta/${og_id}_cds.fa.gz"
file_og_pep_fasta="${dir_output_active}/protein_fasta/${og_id}_pep.fa.gz"
file_og_rpsblast="${dir_output_active}/rpsblast/${og_id}_rpsblast.tsv"
file_og_uniprot_annotation="${dir_output_active}/uniprot_annotation/${og_id}_uniprot.tsv"
file_og_cdskit_localize="${dir_output_active}/cdskit_localize/${og_id}_cdskit_localize.tsv"
file_og_mafft="${dir_output_active}/mafft/${og_id}_cds.aln.fa.gz"
file_og_maxalign="${dir_output_active}/maxalign/${og_id}_cds.maxalign.fa.gz"
# Keep the archived alignment, site log and manifest keys used by HGT and tree plots.
file_og_cdskit_trim="${dir_output_active}/clipkit/${og_id}_cds.clipkit.fa.gz"
file_og_cdskit_trim_log="${dir_output_active}/clipkit_log/${og_id}_cds.clipkit.log"
file_og_cdskit_trim_map="${dir_output_active}/clipkit_log/${og_id}_cds.columns.tsv"
file_og_iqtree_tree="${dir_output_active}/iqtree_tree/${og_id}_iqtree.nwk"
file_og_iqtree_generax_ufboot="${dir_output_active}/generax_ufboot_tree/${og_id}_generax.ufboot.nwk"
file_og_orthogroup_extraction_nwk="${dir_output_active}/orthogroup_extraction_nwk/${og_id}_orthogroup_extraction.nwk"
file_og_orthogroup_extraction_rooted_nwk="${dir_output_active}/orthogroup_extraction_rooted_nwk/${og_id}_orthogroup_extraction.rooted.nwk"
file_og_orthogroup_extraction_fasta="${dir_output_active}/orthogroup_extraction_fasta/${og_id}_orthogroup_extraction.fa.gz"
file_og_generax_nhx="${dir_output_active}/generax_tree/${og_id}_generax.nhx"
file_og_generax_nwk="${dir_output_active}/generax_nwk/${og_id}_generax.nwk"
file_og_generax_xml="${dir_output_active}/generax_xml/${og_id}_generax.xml"
file_og_rooted_tree="${dir_output_active}/rooted_tree/${og_id}_root.nwk"
if [[ "${reconciliation_backend}" == aioi ]]; then
  file_og_rooted_tree="${dir_output_active}/aioi_initial_tree/${og_id}_root.nwk"
fi
file_og_rooted_log="${dir_output_active}/rooted_tree_log/${og_id}_root.txt"
file_og_reconciliation="${dir_output_active}/reconciliation/${og_id}_reconciliation.tsv"
file_og_reconciliation_events="${dir_output_active}/reconciliation_events/${og_id}_reconciliation.json"
file_og_stat_species_branch="${dir_output_active}/stat_species_branch/${og_id}_stat.species_branch.tsv"
file_og_wgd_ssd="${dir_output_active}/wgd_ssd/${og_id}_wgd_ssd.zip"
file_og_root_candidates="${dir_output_active}/root_candidates/${og_id}_roots.nwk"
file_og_dated_tree="${dir_output_active}/dated_tree/${og_id}_dated.nwk"
file_og_radte_prefix="${dir_output_active}/dated_tree_native/${og_id}_radte"
file_og_dated_tree_log="${dir_output_active}/dated_tree_log/${og_id}_dated.log.txt"
file_og_mapdnds_table="${dir_output_active}/mapdnds_branch/${og_id}_mapdNdS.tsv"
file_og_mapdnds_parameter="${dir_output_active}/mapdnds_parameter/${og_id}_parameter.zip"
file_og_mapdnds_dn="${dir_output_active}/mapdnds_dn_tree/${og_id}_mapdNdS.dN.nwk"
file_og_mapdnds_ds="${dir_output_active}/mapdnds_ds_tree/${og_id}_mapdNdS.dS.nwk"
file_og_codeml_two_ratio="${dir_output_active}/codeml_two_ratio/${og_id}_codeml.two_ratio.tsv"
file_og_expression="${dir_output_active}/character_expression/${og_id}_expression.tsv"
file_og_gff_info="${dir_output_active}/character_gff_info/${og_id}_gff.tsv"
file_og_asr_intron_summary="${dir_output_active}/asr_intron_summary/${og_id}_asr.intron.tsv"
file_og_asr_intron_plot="${dir_output_active}/asr_intron_plot/${og_id}_asr.intron.pdf"
file_og_asr_intron_model="${dir_output_active}/asr_intron_model/${og_id}_asr.intron.model.tsv"
file_og_asr_intron_tree="${dir_output_active}/asr_intron_tree/${og_id}_asr.intron.nhx"
# Cis-regulatory motif
file_og_promoter_fasta="${dir_output_active}/promoter_fasta/${og_id}_promoter.fa.gz"
file_og_meme="${dir_output_active}/meme/${og_id}_meme.xml"
file_og_fimo="${dir_output_active}/fimo/${og_id}_fimo.tsv"
file_og_fimo_collapsed="${dir_output_active}/fimo_collapsed/${og_id}_fimo.collapsed.tsv"
file_og_native_ou_prefix="${dir_output_active}/ou_native/${og_id}_ou_native"
# Protein convergence analysis
file_og_iqtree_anc="${dir_output_active}/iqtree_anc/${og_id}_iqtree.anc.zip"
file_og_csubst_b="${dir_output_active}/csubst_b/${og_id}_csubst_b.tsv"
file_og_csubst_cb_2="${dir_output_active}/csubst_cb_2/${og_id}_csubst_cb_2.tsv"
file_og_csubst_cb_stats="${dir_output_active}/csubst_cb_stats/${og_id}_csubst_cb_stats.tsv"
file_og_csubst_scan="${dir_output_active}/csubst_scan/${og_id}_csubst_scan.tsv"
file_og_csubst_scan_audit="${dir_output_active}/csubst_scan_audit/${og_id}_csubst_scan_audit.zip"
file_og_csubst_scan_units="${dir_output_active}/csubst_scan_units/${og_id}_csubst_scan_units.tsv"
file_og_csubst_scan_foreground_branch="${dir_output_active}/csubst_scan_foreground_branch/${og_id}_csubst_foreground_branch.txt"
file_og_csubst_scan_plot="${dir_output_active}/csubst_scan_plot/${og_id}_csubst_scan.tree_site.${csubst_scan_tree_site_plot_format}"
file_og_csubst_scan_log="${dir_output_active}/csubst_scan_log/${og_id}_csubst_scan.log"
file_og_iqtree_anc_provenance="${dir_output_active}/artifact_provenance/${og_id}.iqtree_anc.json"
file_og_csubst_provenance="${dir_output_active}/artifact_provenance/${og_id}.csubst.json"
file_og_csubst_scan_provenance="${dir_output_active}/artifact_provenance/${og_id}.csubst_scan.json"
file_og_summary_provenance="${dir_output_active}/artifact_provenance/${og_id}.summary_statistics.json"
file_og_tree_plot_provenance="${dir_output_active}/artifact_provenance/${og_id}.tree_plot.json"
if [[ ${csubst_max_arity} -gt 2 ]]; then
  for ((i = 3; i <= csubst_max_arity; i++)); do
    declare file_og_csubst_cb_${i}="${dir_output_active}/csubst_cb_${i}/${og_id}.csubst_cb_${i}.tsv"
  done
fi
# PGLS output
file_og_gene_pgls="${dir_output_active}/pgls_gene_tree/${og_id}_gene_tree_PGLS.tsv"
file_og_gene_pgls_plot="${dir_output_active}/pgls_gene_tree_plot/${og_id}_gene_PGLS.barplot.pdf"
file_og_species_nwkit_pgls="${dir_output_active}/pgls_species_nwkit/${og_id}_species_nwkit.pgls.tsv"
file_og_pgls_comparison="${dir_output_active}/pgls_comparison/${og_id}_pgls.comparison.tsv"
file_og_pgls_method_status="${dir_output_active}/pgls_method_status/${og_id}_pgls.method-status.tsv"
file_og_expression_trait_audit="${dir_output_active}/expression_trait_audit/${og_id}_expression_trait_audit.zip"
file_og_species_expression_summary="${dir_output_active}/pgls_species_expression_summary/${og_id}_species_expression.tsv"
file_og_species_response_tip_summary="${dir_output_active}/pgls_species_response_tip_summary/${og_id}_response-tip-summary.tsv"
file_og_species_response_sampling_covariance="${dir_output_active}/pgls_species_response_sampling_covariance/${og_id}_response-sampling-covariance.tsv"
file_og_species_predictor_tip_summary="${dir_output_active}/pgls_species_predictor_tip_summary/${og_id}_predictor-tip-summary.tsv"
file_og_species_predictor_sampling_covariance="${dir_output_active}/pgls_species_predictor_sampling_covariance/${og_id}_predictor-sampling-covariance.tsv"
file_og_rsc_status="${dir_output_active}/rsc_status/${og_id}_rsc.status.tsv"
file_og_rsc_regression="${dir_output_active}/rsc_regression/${og_id}_rsc.regression.tsv"
file_og_rsc_reconciliation="${dir_output_active}/rsc_reconciliation/${og_id}_rsc.reconciliation.tsv"
file_og_rsc_gene_contrasts="${dir_output_active}/rsc_gene_contrasts/${og_id}_rsc.gene-contrasts.tsv"
file_og_rsc_species_contrasts="${dir_output_active}/rsc_species_contrasts/${og_id}_rsc.species-contrasts.tsv"
file_og_rsc_response_sampling_covariance="${dir_output_active}/rsc_response_sampling_covariance/${og_id}_rsc.response-sampling-covariance.tsv"
file_og_rsc_response_tip_summary="${dir_output_active}/rsc_response_tip_summary/${og_id}_rsc.response-tip-summary.tsv"
file_og_rsc_predictor_sampling_covariance="${dir_output_active}/rsc_predictor_sampling_covariance/${og_id}_rsc.predictor-sampling-covariance.tsv"
file_og_rsc_predictor_tip_summary="${dir_output_active}/rsc_predictor_tip_summary/${og_id}_rsc.predictor-tip-summary.tsv"
file_og_rsc_random_effects="${dir_output_active}/rsc_random_effects/${og_id}_rsc.random-effects.tsv"
file_og_rsc_sensitivity="${dir_output_active}/rsc_sensitivity/${og_id}_rsc.sensitivity.tsv"
file_og_rsc_trait_origins="${dir_output_active}/rsc_trait_origins/${og_id}_rsc.trait-origins.tsv"
file_og_rsc_log="${dir_output_active}/rsc_log/${og_id}_rsc.log"
file_og_expression_trait_pgls_log="${dir_output_active}/pgls_log/${og_id}_expression_trait_pgls.log"
file_og_expression_trait_pgls_provenance="${dir_output_active}/artifact_provenance/${og_id}.expression_trait_pgls.json"
# Summary
file_og_stat_branch="${dir_output_active}/stat_branch/${og_id}_stat.branch.tsv"
file_og_stat_tree="${dir_output_active}/stat_tree/${og_id}_stat.tree.tsv"
file_og_alignment_stats_original="${dir_output_active}/alignment_stats_original/${og_id}_alignment_stats.original.tsv"
file_og_alignment_stats_cleaned="${dir_output_active}/alignment_stats_cleaned/${og_id}_alignment_stats.cleaned.tsv"
file_og_tree_plot="${dir_output_active}/tree_plot/${og_id}_tree_plot.pdf"
file_og_tree_plot_args="${dir_output_active}/artifact_provenance/${og_id}.tree_plot.args.json"
file_og_synteny="${dir_output_active}/synteny/${og_id}_synteny.tsv"
# Pruned datasets
file_og_untrimmed_aln_pruned="${dir_output_active}/pruned_untrimmed_alignment/${og_id}_cds.untrimmed.pruned.fa.gz"
file_og_trimmed_aln_pruned="${dir_output_active}/pruned_trimmed_alignment/${og_id}_cds.trimmed.pruned.fa.gz"
file_og_unrooted_tree_pruned="${dir_output_active}/pruned_unrooted_tree/${og_id}_unrooted.pruned.nwk"
file_og_rooted_tree_pruned="${dir_output_active}/pruned_rooted_tree/${og_id}_rooted.pruned.nwk"
file_og_dated_tree_pruned="${dir_output_active}/pruned_dated_tree/${og_id}_dated.pruned.nwk"
file_og_primary_fasta="${file_og_cds_fasta}"
alignment_stats_data_type="dna"
if [[ "${input_sequence_mode}" == "protein" ]]; then
  file_og_primary_fasta="${file_og_pep_fasta}"
  alignment_stats_data_type="aa"
fi

# Include declared destinations even when a tool publishes directly (for
# example atomic_zip_publish.py), without scanning other families' files.
if [[ "${gene_family_output_storage}" == "zip" ]]; then
  for gene_family_output_variable in "${!file_og_@}"; do
    _gg_record_family_output "${!gene_family_output_variable}" || exit 1
  done
fi

# Define intermediate files for downstream analysis.
# These variables are updated via helper functions to keep routing logic explicit.
if [[ "${reconciliation_backend}" == aioi ]]; then
  # Capture the verified tip selection under the shared pruning lock. Another
  # family can legitimately replace the cache while alignment and IQ-TREE run.
  ensure_dir "${dir_tmp}"
  aioi_species_snapshot=$(mktemp "${dir_tmp}/aioi.species.XXXXXXXX") || exit 1
fi
prepare_species_tree_pruned || exit $?
set_default_analysis_files


echo "Checking parameter conflicts..."
if [[ ! -d "${dir_sp_gff}" ]] || [[ -z "$(find "${dir_sp_gff}" -mindepth 1 -maxdepth 1 -print -quit 2> /dev/null)" ]]; then
  if [[ ${run_collect_gff_info} -eq 1 ]]; then
    echo "\${run_collect_gff_info} is deactivated. Empty input: ${dir_sp_gff}"
    run_collect_gff_info=0
  fi
  if [[ ${run_asr_intron} -eq 1 ]]; then
    echo "\${run_asr_intron} is deactivated. Empty input: ${dir_sp_gff}"
    run_asr_intron=0
  fi
fi
if [[ -d "${dir_sp_expression}" ]] && [[ -n "$(find "${dir_sp_expression}" -mindepth 1 -maxdepth 1 -print -quit 2> /dev/null)" ]]; then
  echo "\${dir_sp_expression} is not empty. Continued: ${dir_sp_expression}"
else
  echo "\${dir_sp_expression} is empty: ${dir_sp_expression}"
  echo '${run_generate_expression_matrix}, ${run_tree_pruning}, and other options are deactivated.'
  run_tree_pruning=0
  run_generate_expression_matrix=0
  run_native_ou=0
fi
if [[ -d "${dir_sp_genome}" ]] && [[ -n "$(find "${dir_sp_genome}" -mindepth 1 -maxdepth 1 -print -quit 2> /dev/null)" ]]; then
  echo "\${dir_sp_genome} is not empty. Continued: ${dir_sp_genome}"
else
  echo "\${dir_sp_genome} is empty: ${dir_sp_genome}"
  echo '${run_extract_promoter_fasta} and ${run_fimo} are deactivated.'
  run_extract_promoter_fasta=0
  run_fimo=0
fi
echo "Checking preexisting tmp directory."
if [[ ! -e "${dir_tmp}" ]]; then
  echo "Making ${dir_tmp}"
  mkdir -p "${dir_tmp}"
fi
if [[ -d "${dir_output_active}/.gg_store" || -d "${dir_output_active}/.gg_archives" ]]; then
  materialize_args=(
    materialize-family
    "${gene_family_store_context_args[@]}"
    --family-id "${og_id}"
  )
  if [[ "${gene_family_output_storage}" == "zip" || "${reconciliation_backend}" == aioi ]]; then
    materialize_args+=(
      --receipt "${gene_family_materialization_receipt}"
      --run-token "${gene_family_attempt}"
    )
  fi
  if ! python "${gene_family_store_script}" "${materialize_args[@]}"; then
    echo "Failed to materialize archived artifacts for ${og_id}." >&2
    exit 1
  fi
fi
adopt_historical_gene_family_outputs
if [[ "${reconciliation_backend}" == aioi ]]; then
  if [[ ! -s "${species_tree_pruned}" ]]; then
    echo "aioi requires a rooted binary species tree: ${species_tree_pruned}" >&2
    exit 1
  fi
  # Check materialized ZIP members and historical names before any disabled
  # GeneRax producer can be re-enabled by the artifact rebuild policy.
  for legacy_result in "${file_og_generax_nhx}" "${file_og_generax_nhx}.model" "${file_og_generax_nwk}" \
    "${file_og_generax_xml}" "${file_og_iqtree_generax_ufboot}" \
    "${dir_output_active}/artifact_provenance/${og_id}".{generax,generax_ufboot}.json; do
    if [[ -e "${legacy_result}" || -L "${legacy_result}" ]]; then
      echo "Use a separate workspace for aioi. Found GeneRax evidence: ${legacy_result}" >&2
      exit 1
    fi
  done
  # Rebuild can enable any disabled stage whose outputs or manifest exist.
  # Reject incompatible inputs before that decision or any downstream reads.
  if [[ "${input_sequence_mode}" == protein ]]; then
    for codon_variable in file_og_maxalign file_og_codeml_two_ratio "${!file_og_mapdnds_@}" \
      "${!file_og_iqtree_anc@}" "${!file_og_csubst_@}"; do
      codon_path=${!codon_variable}
      if [[ -e "${codon_path}" || -L "${codon_path}" ]]; then
        echo "Use a separate workspace for protein aioi. Found codon output: ${codon_path}" >&2
        exit 1
      fi
    done
  fi
  # Adoption records current bytes but cannot establish how they were made.
  # The shared checker deliberately ignores these diagnostics for legacy runs.
  PYTHONPATH="${gg_support_dir}${PYTHONPATH:+:${PYTHONPATH}}" python - "${dir_output_active}/artifact_provenance" "${og_id}" "${input_sequence_mode}" <<'PY' || exit $?
import json
import os
import sys
from pathlib import Path

from gg_aioi import check_tree_owner

directory, family, mode = sys.argv[1:]
try:
    check_tree_owner(Path(directory).parent, family)
except (ValueError, OSError) as error:
    raise SystemExit(str(error)) from error
if Path(directory).is_dir():
    with os.scandir(directory) as entries:
        for entry in entries:
            if not entry.name.startswith(family + ".") or not entry.name.endswith(".json"):
                continue
            stage = entry.name[len(family) + 1:-5]
            if "." in stage:  # Argument snapshots and other families with a shared prefix.
                continue
            if mode == "protein" and stage in {"maxalign", "mapdnds_parameter", "mapdnds", "codeml_two_ratio",
                                               "iqtree_anc", "csubst", "csubst_scan"}:
                raise SystemExit(f"Use a separate workspace for protein aioi. Found codon manifest: {entry.path}")
            with open(entry.path) as stream:
                manifest = json.load(stream)
            # The legacy checker also backfills new optional outputs even under stop.
            if "optional_outputs" not in manifest and stage in {
                "expression_matrix", "tree_pruning", "csubst", "csubst_scan", "synteny", "summary_statistics"
            }:
                raise SystemExit(f"aioi cannot adopt untracked optional outputs. Regenerate in a clean workspace: {entry.path}")
            diagnostics = manifest.get("diagnostics", {})
            if any(diagnostics.get(key, "").startswith("adopted_legacy_")
                   for key in ("provenance_state", "optional_output_provenance_state")):
                raise SystemExit(f"aioi cannot verify adopted outputs. Regenerate in a clean workspace: {entry.path}")
PY
  if [[ "${gene_family_output_storage}" == files ]]; then
    python "${gene_family_store_script}" cancel-family-archive \
      --root "${dir_output_active}" --family-id "${og_id}" || exit 1
  fi
  begin_gene_family_run
fi
cd "${dir_tmp}"
echo "Working at: $(pwd)"

trap cleanup_tmp_dir_on_normal_exit EXIT


ensure_species_fasta_sequence_store() {
  local sequence_kind=$1
  local source_dir=""
  local database=""
  local manifest=""
  local source_list="${dir_tmp}/.${sequence_kind}.sequence_store.sources.$$.tsv"
  local source_path=""
  local species=""
  case "${sequence_kind}" in
    cds)
      source_dir="${dir_sp_cds}"
      database="${file_species_cds_store_db}"
      manifest="${file_species_cds_store_manifest}"
      ;;
    analysis_cds)
      source_dir="${dir_sp_analysis_cds}"
      database="${file_species_analysis_cds_store_db}"
      manifest="${file_species_analysis_cds_store_manifest}"
      ;;
    protein)
      source_dir="${dir_sp_protein_input}"
      database="${file_species_protein_store_db}"
      manifest="${file_species_protein_store_manifest}"
      ;;
    *)
      echo "Invalid FASTA sequence-store kind: ${sequence_kind}" >&2
      return 1
      ;;
  esac
  : > "${source_list}"
  while IFS= read -r source_path; do
    species=$(gg_species_name_from_path "${source_path}")
    printf '%s\t%s\n' "${source_path}" "${species}" >> "${source_list}"
  done < <(gg_find_fasta_files "${source_dir}" 1)
  if [[ ! -s "${source_list}" ]]; then
    echo "No FASTA inputs were found for the ${sequence_kind} sequence store: ${source_dir}" >&2
    return 1
  fi
  ensure_dir "${dir_fasta_sequence_store}"
  if ! python "${gg_support_dir}/fasta_sequence_store.py" ensure \
    --database "${database}" \
    --manifest "${manifest}" \
    --source-list "${source_list}" \
    --digest-cache "${gg_workspace_dir}/.gg_cache/content_digests.sqlite3"
  then
    return 1
  fi
  rm -f -- "${source_list}"
}


# shellcheck shell=bash
# Sourced by gg_gene_evolution_core.sh.

task="Species tree availability check"
if [[ ! -s "${species_tree_pruned}" ]]; then
  echo "$(date): Warning: ${task}: species tree file was not found."
  echo "Missing: ${species_tree_pruned}"
else
  gg_step_skip "${task}"
fi

task="Query fasta generation"
if [[ "${mode_gene_evolution}" == "query2family" ]]; then
query_fasta_needs_update=0
query_fasta_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.query_fasta.json"
  --step "query_fasta"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "query=${file_query_gene}"
  --output "query_fasta=${file_og_query_aa_fasta}"
  --parameter "genetic_code=${genetic_code}"
)
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  # Capture the source before even choosing between IDs and FASTA. Earlier
  # receipts could pair a replacement query with a previous translation.
  aioi_query_sha256=$(gg_runtime_file_sha256 "${file_query_gene}") || exit 1
  query_fasta_provenance_args+=(--parameter "reconciliation_backend=aioi")
  aioi_query_checks=(--expect "query=${aioi_query_sha256}")
fi
publish_query_fasta() {
  local prepared="${og_id}.query.aa.out.fa.gz" checksum
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    if [[ "$(gg_runtime_file_sha256 "${file_query_gene}")" != "${aioi_query_sha256}" ]]; then
      echo "Query changed during conversion. Retry the family." >&2
      exit 1
    fi
    checksum=$(gg_runtime_file_sha256 "${prepared}") || exit 1
    aioi_query_checks+=(--expect "query_fasta=${checksum}")
  fi
  mv_out "${prepared}" "${file_og_query_aa_fasta}"
}
if [[ "$(head -c 1 "${file_query_gene}")" != ">" ]]; then
  query_fasta_sequence_kind=cds
  if [[ -n "${representative_inputs:-}" || "${input_sequence_mode:-cds}" == "protein" ]]; then
    query_fasta_sequence_kind=protein
    query_fasta_store_db="${file_species_protein_store_db}"
    query_fasta_provenance_args+=(--input "species_protein_index=${file_species_protein_store_manifest}")
  else
    query_fasta_store_db="${file_species_cds_store_db}"
    query_fasta_provenance_args+=(--input "species_cds_index=${file_species_cds_store_manifest}")
  fi
  ensure_species_fasta_sequence_store "${query_fasta_sequence_kind}" || exit 1
  query_fasta_provenance_args+=(--parameter "query_sequence_kind=${query_fasta_sequence_kind}")
  query_fasta_provenance_args+=(--parameter "fasta_sequence_store_schema=2")
fi
gg_artifact_prepare_stage query_fasta_needs_update run_extract_query_fasta "${query_fasta_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${query_fasta_needs_update}" run_extract_query_fasta
if [[ ${query_fasta_needs_update} -eq 1 && ${run_extract_query_fasta} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ "$(head -c 1 "${file_query_gene}")" == ">" ]]; then
    seqtype=$(seqkit stats --tabular "${file_query_gene}" | awk 'NR>1 {print $3}')
    if [[ ${seqtype} == "DNA" ]]; then
      echo "DNA sequences were detected. The file will be treated as in-frame CDS sequences, translated into amino acids, and used as a ${query_blast_method} query: ${file_query_gene}"
      seqkit translate --allow-unknown-codon --transl-table "${genetic_code}" --threads "${GG_TASK_CPUS}" "${file_query_gene}" --out-file "${og_id}.query.aa.out.fa.gz"
      publish_query_fasta
    elif [[ ${seqtype} == "Protein" ]]; then
      echo "Amino acid sequences were detected. The file will be used as a ${query_blast_method} query: ${file_query_gene}"
      seqkit seq --threads "${GG_TASK_CPUS}" "${file_query_gene}" --out-file "${og_id}.query.aa.out.fa.gz"
      publish_query_fasta
    else
      echo "Unsupported sequence type '${seqtype}' in '${file_query_gene}'. Only \"DNA\" or \"Protein\" are allowed. Exiting."
      exit 1
    fi
  else
    echo "Gene IDs were detected. Extracting ${query_fasta_sequence_kind} sequences: ${file_query_gene}"
    cp_out "${file_query_gene}" "${dir_output_active}/query_gene/$(basename "${file_query_gene}")"
    mapfile -t genes < <(sed -e '/^[[:space:]]*$/d' "${file_query_gene}")
    if [[ -e pattern.txt ]]; then
      rm -f -- pattern.txt
    fi
    touch pattern.txt
    for gene in "${genes[@]}"; do
      echo "${gene}" >> pattern.txt
      if [[ "${gene}" == *"−"* ]]; then
        echo "Query sequence name contains minus sign. Searching the sequence name with hyphen as well: ${gene}"
        echo "${gene//−/-}" >> pattern.txt # Replace minus signs ("−") with hyphens ("-") and add to pattern.txt
      fi
    done
    if [[ -e "${og_id}.query.cds.fasta" ]]; then
      rm -f -- "${og_id}.query.cds.fasta"
    fi
    if [[ -e "${og_id}.query.cds.2.fasta" ]]; then
      rm -f -- "${og_id}.query.cds.2.fasta"
    fi
    python "${gg_support_dir}/fasta_sequence_store.py" extract \
      --database "${query_fasta_store_db}" \
      --pattern-file pattern.txt \
      --output "${og_id}.query.cds.fasta" \
      --ignore-case \
      --query-variants \
      --prefix-species
    if [[ "${query_fasta_sequence_kind}" == "protein" ]]; then
      mv -- "${og_id}.query.cds.fasta" "${og_id}.query.cds.2.fasta"
    else
      cdskit pad --normalize_unknown --codon_table "${genetic_code}" --seq_file "${og_id}.query.cds.fasta" \
        --out_file "${og_id}.query.cds.2.fasta"
      rm -f -- "${og_id}.query.cds.fasta"
    fi
    num_query=${#genes[@]}
    num_result=$(grep -c -e "^>" "${og_id}.query.cds.2.fasta" || true)
    echo "Number of gene names in query: ${num_query}"
    echo "Number of gene names in extracted fasta: ${num_result}"
    if [[ ${num_query} -ne ${num_result} ]]; then
      echo "Some gene names were not found in the ${query_fasta_sequence_kind} inventory."
      for gene_name in "${genes[@]}"; do
        if ! awk -v gene="${gene_name}" '
	                  /^>/ {
	                    header=$0
	                    sub(/^>/, "", header)
	                    sub(/[[:space:]].*$/, "", header)
	                    if (header == gene) {
	                      found=1
	                      exit
	                    }
	                  }
	                  END { exit(found ? 0 : 1) }
	                ' "${og_id}.query.cds.2.fasta"; then
          echo "Query gene not found in the ${query_fasta_sequence_kind} inventory: ${gene_name}"
        fi
      done
      echo "Exiting."
      exit 1
    fi
    if [[ -s "${og_id}.query.cds.2.fasta" ]]; then
      if [[ "${query_fasta_sequence_kind}" == "protein" ]]; then
        seqkit seq --threads "${GG_TASK_CPUS}" "${og_id}.query.cds.2.fasta" --out-file "${og_id}.query.aa.out.fa.gz"
      else
        echo "Translating in-frame CDS sequences to amino acid sequences: ${og_id}.query.cds.2.fasta"
        seqkit translate --allow-unknown-codon --transl-table "${genetic_code}" --threads "${GG_TASK_CPUS}" "${og_id}.query.cds.2.fasta" --out-file "${og_id}.query.aa.out.fa.gz"
      fi
      publish_query_fasta
      rm -f -- "${og_id}.query.cds.2.fasta"
    fi
  fi
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${query_fasta_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  query_digests=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${query_fasta_needs_update}" \
    "${aioi_query_checks[@]}" --take query_fasta query --contract "${query_fasta_provenance_args[@]}") || exit $?
  read -r aioi_query_fasta_sha256 aioi_query_sha256 <<< "${query_digests}"
fi
else
  gg_step_skip "${task}"
fi

task="In-frame query BLAST (${query_blast_method})"
query_diamond_sensitivity="${query_blast_diamond_sensitivity:-default}"
query_diamond_sensitivity_args=()
case "${query_diamond_sensitivity}" in
  default) ;;
  ultra-sensitive)
    if [[ "${query_blast_method}" != diamond ]]; then
      echo 'query_blast_diamond_sensitivity=ultra-sensitive requires DIAMOND.' >&2
      exit 1
    fi
    query_diamond_sensitivity_args+=(--ultra-sensitive)
    ;;
  *)
    echo 'query_blast_diamond_sensitivity must be default or ultra-sensitive.' >&2
    exit 1
    ;;
esac
query_blast_needs_update=0
query_blast_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.query_blast.json"
  --step "query_blast"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "query_fasta=${file_og_query_aa_fasta}"
  --output "query_blast=${file_og_query_blast}"
  --parameter "method=${query_blast_method}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "evalue=${query_blast_evalue}"
  --parameter "auto_evalue_cutoffs=${query_blast_auto_evalue_maxlen_cutoffs}"
)
if [[ "${query_diamond_sensitivity}" != default ]]; then
  query_blast_provenance_args+=(--parameter "diamond_sensitivity=${query_diamond_sensitivity}")
fi
if [[ "${mode_gene_evolution}" == "query2family" ]]; then
  query_reference_kind=cds
  query_reference_dir="${dir_sp_cds}"
  query_reference_manifest="${file_species_cds_store_manifest}"
  query_reference_codes=""
  if [[ ( -n "${representative_inputs:-}" || "${input_sequence_mode}" == "protein" ) && "${query_blast_method}" == "diamond" ]]; then
    query_reference_kind=protein
    query_reference_dir="${dir_sp_protein_input}"
    query_reference_manifest="${file_species_protein_store_manifest}"
  elif [[ -n "${representative_inputs:-}" && "${query_blast_method}" == "tblastn" ]]; then
    dir_sp_analysis_cds=$(python "${gg_support_dir}/gene_model_refinement.py" verify-inputs \
      --inputs "${representative_inputs}" --field analysis_cds) || exit $?
    query_reference_kind=analysis_cds
    query_reference_dir="${dir_sp_analysis_cds}"
    query_reference_manifest="${file_species_analysis_cds_store_manifest}"
    query_reference_codes="${file_species_genetic_code}"
    query_blast_provenance_args+=(--input "species_genetic_code=${file_species_genetic_code}")
  fi
  ensure_species_fasta_sequence_store "${query_reference_kind}" || exit 1
  if [[ "${query_reference_kind}" == "analysis_cds" ]]; then
    query_reference_total_nt=$(python "${gg_support_dir}/fasta_sequence_store.py" total-bytes \
      --database "${file_species_analysis_cds_store_db}" \
      --manifest "${file_species_analysis_cds_store_manifest}") || exit 1
    if [[ ! "${query_reference_total_nt}" =~ ^[1-9][0-9]*$ ]]; then
      echo "Selected TBLASTN reference has no admitted coding bases." >&2
      exit 1
    fi
    query_blast_provenance_args+=(--parameter "tblastn_database_size=${query_reference_total_nt}")
  fi
  query_blast_provenance_args+=(--input "species_${query_reference_kind}_index=${query_reference_manifest}")
  query_blast_provenance_args+=(--parameter "reference_sequence_kind=${query_reference_kind}")
  query_blast_provenance_args+=(--parameter "fasta_sequence_store_schema=2")
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    query_blast_provenance_args+=(--input "query=${file_query_gene}" --parameter "reconciliation_backend=aioi")
    aioi_blast_checks=(--expect "query=${aioi_query_sha256}" --expect "query_fasta=${aioi_query_fasta_sha256}")
  fi
  gg_artifact_prepare_stage query_blast_needs_update run_query_blast "${query_blast_provenance_args[@]}" || exit $?
  [[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${query_blast_needs_update}" run_query_blast
fi
if [[ ${query_blast_needs_update} -eq 1 && ${run_query_blast} -eq 1 && "${mode_gene_evolution}" == "query2family" ]]; then
  gg_step_start "${task}"

  if [[ ${query_blast_method} == "tblastn" ]]; then
    if ! type makeblastdb > /dev/null 2>&1; then
      echo "makeblastdb was not found but query_blast_method=tblastn. Exiting."
      exit 1
    fi
    if ! type tblastn > /dev/null 2>&1; then
      echo "tblastn was not found but query_blast_method=tblastn. Exiting."
      exit 1
    fi
  elif [[ ${query_blast_method} == "diamond" ]]; then
    if ! type diamond > /dev/null 2>&1; then
      echo "diamond was not found but query_blast_method=diamond. Exiting."
      exit 1
    fi
    if [[ "${query_reference_kind}" == "protein" ]]; then
      echo "DIAMOND mode selected: using admitted species proteins from the selected bundle."
    else
      echo "DIAMOND mode selected: species CDS will be translated to proteins because diamond makedb/blastp use protein reference databases."
    fi
  fi

  export BLASTDB_LMDB_MAP_SIZE=100000000
  check_species_cds_dir "${query_reference_dir}"
  check_if_species_files_unique "${query_reference_dir}" fasta

  if [[ -e "${og_id}".blastQuery.fasta ]]; then
    rm -f -- "${og_id}.blastQuery.fasta"
  fi
  touch "${og_id}.blastQuery.fasta"

  db_files=()
  db_genetic_codes=()
  ensure_dir "${dir_sp_blastdb}"
  cds_files=()
  mapfile -t cds_files < <(gg_find_fasta_files "${query_reference_dir}" 1)
  declare -A query_species_fasta=()
  cds_spp=()
  for cds_file in "${cds_files[@]}"; do
    gg_species_name_from_path "${cds_file}" sp
    if [[ -z "${sp}" ]]; then
      echo "No species label was found for query reference: ${cds_file}. Exiting." >&2
      exit 1
    fi
    if [[ -n "${query_species_fasta[${sp}]+present}" ]]; then
      echo "Multiple query reference files were found for species: ${sp}. Exiting." >&2
      exit 1
    fi
    query_species_fasta["${sp}"]="${cds_file}"
    cds_spp+=("${sp}")
  done
  mapfile -t cds_spp < <(printf "%s\n" "${cds_spp[@]}" | sort -u)
  db_build_jobs=${GG_TASK_CPUS}
  [[ ${db_build_jobs} -gt ${#cds_spp[@]} ]] && db_build_jobs=${#cds_spp[@]}
  [[ ${db_build_jobs} -lt 1 ]] && db_build_jobs=1
  db_threads_per_job=$((GG_TASK_CPUS / db_build_jobs))
  [[ ${db_threads_per_job} -lt 1 ]] && db_threads_per_job=1
  species_cds_digest_table="${dir_tmp}/species_cds.sequence_digests.$$.tsv"
  python - "${query_reference_manifest}" "${query_reference_codes}" > "${species_cds_digest_table}" <<'PY'
import csv
import json
import pathlib
import sys

payload = json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8"))
codes = {}
if sys.argv[2]:
    with open(sys.argv[2], newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["species"] in codes:
                raise SystemExit("Duplicate selected genetic-code species: " + row["species"])
            codes[row["species"]] = int(row["genetic_code"])
for entry in payload.get("sources", []):
    if sys.argv[2] and entry["species"] not in codes:
        raise SystemExit("Missing selected genetic code: " + entry["species"])
    code = str(codes[entry["species"]]) if sys.argv[2] else ""
    print(f"{entry['species']}\t{entry['sha256']}\t{code}")
PY
  filter_translated_fasta_for_diamond() {
    awk '
      BEGIN {
        seen = 0
        dropped = 0
        header = ""
        seq = ""
      }
      /^>/ {
        if (seen) {
          if (seq != "") {
            print header
            print seq
          } else {
            dropped++
          }
        }
        header = $0
        seq = ""
        seen = 1
        next
      }
      {
        gsub(/\*/, "", $0)
        if ($0 != "") {
          seq = seq $0
        }
      }
      END {
        if (seen) {
          if (seq != "") {
            print header
            print seq
          } else {
            dropped++
          }
        }
        if (dropped > 0) {
          printf("Dropped %d translated protein records with empty sequence after stop-codon removal.\n", dropped) > "/dev/stderr"
        }
      }
    '
  }
  for sp in "${cds_spp[@]}"; do
    wait_until_jobn_le "${db_build_jobs}"
    echo "sp: ${sp}"
    sp_cds=${query_species_fasta["${sp}"]}
    sp_cds_blastdb="${dir_sp_blastdb}/$(basename "${sp_cds}")"
    sp_cds_source_digest=$(awk -F '\t' -v species="${sp}" '$1 == species {print $2; exit}' "${species_cds_digest_table}")
    if [[ ! "${sp_cds_source_digest}" =~ ^[0-9a-f]{64}$ ]]; then
      echo "No indexed content digest was found for species CDS: ${sp_cds}. Exiting." >&2
      exit 1
    fi
    db_source_signature="source_sha256=${sp_cds_source_digest};method=${query_blast_method}"
    if [[ ${query_blast_method} == "diamond" ]]; then
      if [[ "${query_reference_kind}" == "protein" ]]; then
        db_source_signature="${db_source_signature};reference=admitted_protein"
      else
        db_source_signature="${db_source_signature};genetic_code=${genetic_code};translation_filter=1"
      fi
    elif [[ "${query_reference_kind}" == "analysis_cds" ]]; then
      db_source_signature="${db_source_signature};reference=admitted_analysis_cds"
    fi
    db_signature_file="${sp_cds_blastdb}.${query_blast_method}.build.signature"
    db_files+=("${sp_cds_blastdb}")
    if [[ "${query_reference_kind}" == "analysis_cds" ]]; then
      db_genetic_codes+=("$(awk -F '\t' -v species="${sp}" '$1 == species {print $3; exit}' "${species_cds_digest_table}")")
    fi
    if [[ ${query_blast_method} == "tblastn" ]]; then
      echo "makeblastdb input CDS file: ${sp_cds}"
      echo "makeblastdb output database file: ${sp_cds_blastdb}"
      if [[ ! -e "${sp_cds_blastdb}".nhr || ! -e "${sp_cds_blastdb}".nin || ! -e "${sp_cds_blastdb}".nsq || ! -e "${sp_cds_blastdb}".ndb || ! -s "${db_signature_file}" || "$(< "${db_signature_file}")" != "${db_source_signature}" ]]; then
        db_lock_file="${sp_cds_blastdb}.tblastn.build.lock"
        (
          if ! gg_shared_lock_acquire "${db_lock_file}" "TBLASTN database build (${sp})"; then
            exit 1
          fi
          gg_shared_lock_start_heartbeat "${db_lock_file}"
          heartbeat_pid=${GG_SHARED_LOCK_HEARTBEAT_PID:-}
          cleanup_tblastn_db_lock() {
            gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
            gg_shared_lock_release "${db_lock_file}"
          }
          trap cleanup_tblastn_db_lock EXIT
          if [[ ! -e "${sp_cds_blastdb}".nhr || ! -e "${sp_cds_blastdb}".nin || ! -e "${sp_cds_blastdb}".nsq || ! -e "${sp_cds_blastdb}".ndb || ! -s "${db_signature_file}" || "$(< "${db_signature_file}")" != "${db_source_signature}" ]]; then
            if zgrep -q -e "^>.*[[:blank:]]" "${sp_cds}"; then
              echo "Space is detected. Please remove all annotation info after spaces in sequence names. Exiting: ${sp_cds}"
              exit 1
            fi
            if zgrep -q -e "^>.*[|]" "${sp_cds}"; then
              echo "Bar (|) is detected. Bars in sequence names will be replaced with underlines (_): ${sp_cds}"
            fi
            echo "Generating BLAST database: ${sp_cds}"
            echo "Generating BLAST database: ${sp_cds}" >&2
            if [[ ${sp_cds} == *.gz ]]; then
              seqkit seq --threads "${db_threads_per_job}" "${sp_cds}" | makeblastdb -dbtype nucl -title "${sp_cds}" -out "${sp_cds_blastdb}"
            else
              makeblastdb -dbtype nucl -in "${sp_cds}" -out "${sp_cds_blastdb}"
            fi
            printf '%s\n' "${db_source_signature}" > "${db_signature_file}"
          fi
        ) &
        gg_background_register "$!"
      fi
    elif [[ ${query_blast_method} == "diamond" ]]; then
      echo "diamond input sequence file: ${sp_cds}"
      echo "diamond database file: ${sp_cds_blastdb}.dmnd"
      if [[ ! -e "${sp_cds_blastdb}".dmnd || ! -s "${db_signature_file}" || "$(< "${db_signature_file}")" != "${db_source_signature}" ]]; then
        db_lock_file="${sp_cds_blastdb}.diamond.build.lock"
        (
          if ! gg_shared_lock_acquire "${db_lock_file}" "DIAMOND database build (${sp})"; then
            exit 1
          fi
          gg_shared_lock_start_heartbeat "${db_lock_file}"
          heartbeat_pid=${GG_SHARED_LOCK_HEARTBEAT_PID:-}
          cleanup_diamond_db_lock() {
            gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
            gg_shared_lock_release "${db_lock_file}"
          }
          trap cleanup_diamond_db_lock EXIT
          if [[ ! -e "${sp_cds_blastdb}".dmnd || ! -s "${db_signature_file}" || "$(< "${db_signature_file}")" != "${db_source_signature}" ]]; then
            if zgrep -q -e "^>.*[[:blank:]]" "${sp_cds}"; then
              echo "Space is detected. Please remove all annotation info after spaces in sequence names. Exiting: ${sp_cds}"
              exit 1
            fi
            if zgrep -q -e "^>.*[|]" "${sp_cds}"; then
              echo "Bar (|) is detected. Bars in sequence names will be replaced with underlines (_): ${sp_cds}"
            fi
            echo "Generating DIAMOND database: ${sp_cds}"
            echo "Generating DIAMOND database: ${sp_cds}" >&2
            # Keep any generated FASTA separate from the read-only source.
            diamond_tmp=""
            if [[ "${query_reference_kind}" == protein && "${sp_cds}" == *.gz ]]; then
              gzip -t -- "${sp_cds}" || exit 1
              sp_cds_diamond_fasta="${sp_cds}"
            else
              diamond_tmp="${sp_cds_blastdb}.diamond.fasta"
              sp_cds_diamond_fasta="${diamond_tmp}"
              if [[ "${query_reference_kind}" == "protein" ]]; then
                seqkit seq --threads "${db_threads_per_job}" "${sp_cds}" > "${sp_cds_diamond_fasta}"
              else
                seqkit seq --remove-gaps --threads 1 "${sp_cds}" |
                  seqkit translate --allow-unknown-codon --transl-table "${genetic_code}" --threads "${db_threads_per_job}" |
                  filter_translated_fasta_for_diamond \
                    > "${sp_cds_diamond_fasta}"
              fi
              if [[ "$(head -c 1 "${sp_cds_diamond_fasta}")" != '>' ]]; then
                sed -e "1d" "${sp_cds_diamond_fasta}" > "${sp_cds_diamond_fasta}.tmp"
                mv_out "${sp_cds_diamond_fasta}.tmp" "${sp_cds_diamond_fasta}"
              fi
              if [[ ! -s "${sp_cds_diamond_fasta}" ]]; then
                echo "Translated FASTA for DIAMOND is empty: ${sp_cds_diamond_fasta}. Exiting."
                exit 1
              fi
            fi
            if ! diamond makedb --in "${sp_cds_diamond_fasta}" --db "${sp_cds_blastdb}" --threads "${db_threads_per_job}"; then
              echo "diamond makedb failed for ${sp_cds}. Exiting."
              exit 1
            fi
            if [[ -n "${diamond_tmp}" ]]; then rm -f -- "${diamond_tmp}"; fi
            printf '%s\n' "${db_source_signature}" > "${db_signature_file}"
          fi
        ) &
        gg_background_register "$!"
      fi
    fi
  done
  wait_for_background_jobs
  rm -f -- "${species_cds_digest_table}"
  echo "db_files: ${db_files[*]}"
  if [[ "${query_blast_method}" == diamond ]]; then
    # DIAMOND may return partial hits on a truncated gzip stream.
    gzip -t -- "${file_og_query_aa_fasta}" || exit 1
    query_aa_local="${file_og_query_aa_fasta}"
  else
    query_aa_local="${og_id}.query.aa.tmp.for_blast.fasta"
    seqkit seq --threads "${GG_TASK_CPUS}" "${file_og_query_aa_fasta}" --out-file "${query_aa_local}"
  fi
  resolve_query_blast_evalue "${query_blast_evalue}" "${query_aa_local}" "${query_blast_auto_evalue_maxlen_cutoffs}"
  if [[ "$(printf '%s' "${query_blast_evalue}" | tr '[:upper:]' '[:lower:]')" == "auto" ]]; then
    echo "query BLAST auto E-value: query_count=${query_blast_query_num_seqs} min_aa_len=${query_blast_query_min_aa_len} avg_aa_len=${query_blast_query_avg_aa_len} max_aa_len=${query_blast_query_max_aa_len}"
    echo "query BLAST auto E-value: cutoffs=${query_blast_auto_evalue_maxlen_cutoffs} effective_query_blast_evalue=${effective_query_blast_evalue}"
  else
    echo "query BLAST E-value: effective_query_blast_evalue=${effective_query_blast_evalue}"
  fi

  outfmt="qacc sacc pident length mismatch gapopen qstart qend sstart send evalue bitscore frames qlen slen"
  if [[ ${query_blast_method} == "tblastn" ]]; then
    echo "Running tblastn."
    if [[ "${query_reference_kind}" == "analysis_cds" ]]; then
      tblastn_search_jobs=${GG_TASK_CPUS}
      [[ ${tblastn_search_jobs} -le ${#db_files[@]} ]] || tblastn_search_jobs=${#db_files[@]}
      [[ ${tblastn_search_jobs} -ge 1 ]] || tblastn_search_jobs=1
      tblastn_threads_per_job=$((GG_TASK_CPUS / tblastn_search_jobs))
      [[ ${tblastn_threads_per_job} -ge 1 ]] || tblastn_threads_per_job=1
      for db_index in "${!db_files[@]}"; do
        db_file="${db_files[${db_index}]}"
        db_genetic_code="${db_genetic_codes[${db_index}]}"
        tmp_tblastn_out="$(basename "${db_file}").tblastn.out.tsv"
        wait_until_jobn_le "${tblastn_search_jobs}"
        (
          if ! tblastn \
            -query "${query_aa_local}" -db "${db_file}" -out "${tmp_tblastn_out}" \
            -db_gencode "${db_genetic_code}" -dbsize "${query_reference_total_nt}" -evalue "${effective_query_blast_evalue}" \
            -max_target_seqs 50000 -outfmt "6 ${outfmt}" -num_threads "${tblastn_threads_per_job}"; then
            echo "tblastn failed for ${db_file} (genetic code ${db_genetic_code})." >&2
            exit 1
          fi
        ) &
        gg_background_register "$!"
      done
      wait_for_background_jobs
      : > blast_out.tsv
      for db_file in "${db_files[@]}"; do
        tmp_tblastn_out="$(basename "${db_file}").tblastn.out.tsv"
        cat -- "${tmp_tblastn_out}" >> blast_out.tsv
        rm -f -- "${tmp_tblastn_out}"
      done
    else
      db_files_str=$(printf " %s" "${db_files[@]}")
      db_files_str="${db_files_str# }"
      if ! tblastn \
        -query "${query_aa_local}" \
        -db "${db_files_str}" \
        -out blast_out.tsv \
        -db_gencode "${genetic_code}" \
        -evalue "${effective_query_blast_evalue}" \
        -max_target_seqs 50000 \
        -outfmt "6 ${outfmt}" \
        -num_threads "${GG_TASK_CPUS}"; then
        echo "tblastn failed. Exiting."
        exit 1
      fi
    fi
  elif [[ ${query_blast_method} == "diamond" ]]; then
    echo "Running diamond blastp."
    rm -f -- blast_out.tsv
    touch blast_out.tsv
    diamond_search_jobs=${GG_TASK_CPUS}
    [[ ${diamond_search_jobs} -gt ${#db_files[@]} ]] && diamond_search_jobs=${#db_files[@]}
    [[ ${diamond_search_jobs} -lt 1 ]] && diamond_search_jobs=1
    diamond_threads_per_job=$((GG_TASK_CPUS / diamond_search_jobs))
    [[ ${diamond_threads_per_job} -lt 1 ]] && diamond_threads_per_job=1
    for db_file in "${db_files[@]}"; do
      if [[ ! -e "${db_file}".dmnd ]]; then
        echo "DIAMOND database file is missing: ${db_file}.dmnd. Exiting."
        exit 1
      fi
      tmp_diamond_out="$(basename "${db_file}").diamond.out.tsv"
      wait_until_jobn_le "${diamond_search_jobs}"
      (
        if ! diamond blastp "${query_diamond_sensitivity_args[@]}" \
          --query "${query_aa_local}" \
          --db "${db_file}" \
          --out "${tmp_diamond_out}" \
          --evalue "${effective_query_blast_evalue}" \
          --max-target-seqs 50000 \
          --threads "${diamond_threads_per_job}" \
          --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen
        then
          echo "diamond blastp failed for database: ${db_file}." >&2
          exit 1
        fi
      ) &
      gg_background_register "$!"
    done
    wait_for_background_jobs
    for db_file in "${db_files[@]}"; do
      tmp_diamond_out="$(basename "${db_file}").diamond.out.tsv"
      if [[ -s "${tmp_diamond_out}" ]]; then
        awk -F '\t' 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,"0/1",$13,$14}' "${tmp_diamond_out}" >> blast_out.tsv
      fi
      rm -f -- "${tmp_diamond_out}"
    done
  fi
  if [[ "${query_blast_method}" == tblastn ]]; then rm -f -- "${query_aa_local}"; fi

  python "${gg_support_dir}/annotate_blast_coverage.py" \
    --in blast_out.tsv \
    --ncpu "${GG_TASK_CPUS}" \
    --outfmt-columns "${outfmt}" \
    --frame-filter "0/1" \
    --out blast_out_inframe.tmp3.tsv

  if [[ -s blast_out_inframe.tmp3.tsv ]]; then
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      if [[ "$(gg_runtime_file_sha256 "${file_og_query_aa_fasta}")" != "${aioi_query_fasta_sha256}" ||
            "$(gg_runtime_file_sha256 "${file_query_gene}")" != "${aioi_query_sha256}" ]]; then
        echo "Query changed during BLAST. Retry the family." >&2
        exit 1
      fi
      hits_digest=$(gg_runtime_file_sha256 blast_out_inframe.tmp3.tsv) || exit 1
      aioi_blast_checks+=(--expect "query_blast=${hits_digest}")
    fi
    mv_out blast_out_inframe.tmp3.tsv "${file_og_query_blast}"
  else
    echo "No query BLAST hits were detected after in-frame filtering. Exiting."
    exit 1
  fi
  query_blast_provenance_args+=(--diagnostic "effective_evalue=${effective_query_blast_evalue}"
    --diagnostic "max_query_aa_length=${query_blast_query_max_aa_len}")
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${query_blast_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ "${reconciliation_backend:-generax}" == aioi && "${mode_gene_evolution}" == query2family ]]; then
  blast_digests=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${query_blast_needs_update}" \
    "${aioi_blast_checks[@]}" --take query_blast query_fasta query --contract "${query_blast_provenance_args[@]}") || exit $?
  read -r aioi_blast_sha256 aioi_query_fasta_sha256 aioi_query_sha256 <<< "${blast_digests}"
fi

task="Fasta generation"
primary_fasta_needs_update=0
query_family_filter="${query_family_filter:-off}"
query_family_filter_report="${dir_output_active}/query_family_filter/${og_id}_query_family_filter.tsv"
primary_fasta_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.primary_fasta.json"
  --step "primary_fasta"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --output "primary_fasta=${file_og_primary_fasta}"
  --parameter "mode=${mode_gene_evolution}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "query_blast_coverage=${query_blast_coverage}"
  --parameter "max_query_hits=${max_num_gene_blast_hit_retrieval}"
)
if [[ "${mode_gene_evolution}" == "orthogroup" ]]; then
  primary_fasta_provenance_args+=(--input "orthogroups=${file_og}")
  # Invalidate receipts only for IDs subject to awk numeric or escape conversion.
  if [[ "${og_id}" =~ ^[+0-9.-] || "${og_id}" == *\\* ]]; then
    primary_fasta_provenance_args+=(--parameter "orthogroup_id_matching=literal")
  fi
else
  primary_fasta_provenance_args+=(--input "query_blast=${file_og_query_blast}")
  primary_fasta_provenance_args+=(--parameter "query_subject_ids=literal")
fi
case "${query_family_filter}" in
  off) ;;
  swissprot_interpro)
    if [[ "${mode_gene_evolution}" != query2family || "${input_sequence_mode}" != protein ||
          "${query_blast_method}" != diamond ]] || ! species_protein_input_has_files; then
      echo 'Swiss-Prot family screening requires query2family DIAMOND blastp against species protein FASTAs.' >&2
      exit 1
    fi
    for interpro_input in "${query_family_interpro_entries:-}" "${query_family_interpro_tree:-}" "${query_family_interpro_targets:-}"; do
      if [[ ! -s "${interpro_input}" ]]; then
        echo "Missing InterPro family screening input: ${interpro_input}" >&2
        exit 1
      fi
    done
    family_swissprot_prefix="${query_family_swissprot_prefix:-}"
    if [[ -n "${family_swissprot_prefix}" ]]; then
      family_swissprot_meta="${family_swissprot_prefix}.meta.tsv.gz"
    else
      family_swissprot_prefix=$(ensure_uniprot_sprot_mmseqs_db "${gg_workspace_dir}") || exit $?
      family_swissprot_meta=$(ensure_uniprot_sprot_metadata_tsv "${gg_workspace_dir}" "${family_swissprot_prefix}") || exit $?
    fi
    primary_fasta_provenance_args+=(
      --parameter "query_family_filter=swissprot_interpro"
      --input "query_family_filter_implementation=${gg_support_dir}/query_family_filter.py"
      --input "query_family_swissprot_metadata=${family_swissprot_meta}"
      --input "query_family_interpro_entries=${query_family_interpro_entries}"
      --input "query_family_interpro_tree=${query_family_interpro_tree}"
      --input "query_family_interpro_targets=${query_family_interpro_targets}"
      --output "query_family_filter=${query_family_filter_report}"
    )
    for mmseqs_suffix in .mmseqs .mmseqs.dbtype .mmseqs.index .mmseqs_h .mmseqs_h.dbtype .mmseqs_h.index; do
      primary_fasta_provenance_args+=(--input "query_family_swissprot${mmseqs_suffix}=${family_swissprot_prefix}${mmseqs_suffix}")
    done
    ;;
  *)
    echo 'query_family_filter must be off or swissprot_interpro.' >&2
    exit 1
    ;;
esac
if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
  ensure_species_fasta_sequence_store protein || exit 1
  primary_fasta_provenance_args+=(--input "species_protein_index=${file_species_protein_store_manifest}")
else
  ensure_species_fasta_sequence_store cds || exit 1
  primary_fasta_provenance_args+=(--input "species_cds_index=${file_species_cds_store_manifest}")
  if [[ -s "${file_species_genetic_code}" ]]; then
    primary_fasta_provenance_args+=(--input "species_genetic_code=${file_species_genetic_code}")
  fi
fi
primary_fasta_provenance_args+=(--parameter "fasta_sequence_store_schema=2")
# Older producers could re-stamp an existing CDS FASTA after its inputs changed.
# Invalidate those manifests once, then reuse only the corrected producer contract.
primary_fasta_provenance_args+=(--parameter "primary_fasta_generation_schema=2")
gg_artifact_prepare_stage primary_fasta_needs_update run_extract_primary_fasta "${primary_fasta_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${primary_fasta_needs_update}" run_extract_primary_fasta
aioi_primary_checks=()
bind_aioi_primary_file() {
  local checksum
  checksum=$(gg_runtime_file_sha256 "$2") || return $?
  aioi_primary_checks+=(--expect "$1=${checksum}")
}
if [[ ${primary_fasta_needs_update} -eq 1 && ${run_extract_primary_fasta} -eq 1 ]]; then
  gg_step_start "${task}"

  if [[ "${mode_gene_evolution}" == "orthogroup" ]]; then
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      bind_aioi_primary_file orthogroups "${file_og}" || exit $?
    fi
    genes=()
    # The membership table may be in a different order from GeneCount.
    # Only interpolate plain IDs in a regex. Compare all others literally,
    # including backslashes, without awk's -v escape processing.
    if [[ "${og_id}" =~ ^[a-zA-Z0-9_]+$ ]]; then
      membership_reader=(grep -m 1 -E "^[[:blank:]]*${og_id}([[:space:]]|$)" --)
    else
      membership_reader=(awk '("x" $1) == ("x" ENVIRON["GG_OG_ID"]) {print; exit}')
    fi
    if ! gene_list=$(LC_ALL=C GG_OG_ID="${og_id}" "${membership_reader[@]}" "${file_og}" | awk '
      { $1=""; sub(/^[[:space:]]+/, ""); gsub(/,/, ""); sub(/[[:space:]]*$/, ""); gsub(/\047|"/, ""); print }
      END { if (!NR) exit 1 }
    '); then
      echo "Cannot read orthogroup ${og_id} from ${file_og}" >&2
      exit 1
    fi
    read -r -a genes <<< "${gene_list}"
    unset membership_reader gene_list
  elif [[ "${mode_gene_evolution}" == "query2family" ]]; then
    query_family_hit_args=(--max_num_gene_blast_hit_retrieval "${max_num_gene_blast_hit_retrieval}")
    if [[ "${query_family_filter}" == swissprot_interpro ]]; then
      query_family_hit_args=(--all-hits)
    fi
    python "${gg_support_dir}/extract_gene_id_from_blast_table.py" \
      --infile "${file_og_query_blast}" \
      --outfile gene_id_list.txt \
      --min_query_blast_coverage "${query_blast_coverage}" \
      "${query_family_hit_args[@]}"
    if [[ "${query_family_filter}" == swissprot_interpro ]]; then
      python "${gg_support_dir}/query_family_filter.py" \
        --entries "${query_family_interpro_entries}" --tree "${query_family_interpro_tree}" \
        --mapping "${query_family_interpro_targets}" --query "${og_id}" \
        --metadata "${family_swissprot_meta}" --swissprot-db "${family_swissprot_prefix}.mmseqs" \
        --genes gene_id_list.txt --discovery "${file_og_query_blast}" --sequence-store "${file_species_protein_store_db}" \
        --min-coverage "${query_blast_coverage}" --cap "${max_num_gene_blast_hit_retrieval}" \
        --memory-limit "$(gg_memory_fraction_gb "${GG_MEM_TOOL_GB:-3}" 3 4)G" \
        --threads "${GG_TASK_CPUS}" --audit query_family_filter.tsv --selected query_family_selected.txt
      if [[ ! -s query_family_selected.txt ]]; then
        cp_out query_family_filter.tsv "${query_family_filter_report}"
        echo "No candidates remain after Swiss-Prot/InterPro screening for ${og_id}. See the screening report." >&2
        exit 1
      fi
      mv -- query_family_selected.txt gene_id_list.txt
    fi
    mapfile -t genes < gene_id_list.txt
  fi
  printf '%s\n' "${genes[@]}" > pattern.txt
  num_gene=${#genes[@]}
  if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    check_species_protein_dir "${dir_sp_protein_input}"
    check_if_species_files_unique "${dir_sp_protein_input}" fasta
    if [[ -s "${file_species_genetic_code}" ]]; then
      echo "species_genetic_code.tsv is ignored because species_protein inputs are provided: ${file_species_genetic_code}"
    fi
    python "${gg_support_dir}/fasta_sequence_store.py" extract \
      --database "${file_species_protein_store_db}" --pattern-file pattern.txt \
      --family-ids --require-all --expected-count "${num_gene}" --output "${og_id}.pep.out.fa.gz" || exit $?
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      bind_aioi_primary_file primary_fasta "${og_id}.pep.out.fa.gz" || exit $?
    fi
    mv_out "${og_id}.pep.out.fa.gz" "${file_og_pep_fasta}" || exit $?
  else
    python "${gg_support_dir}/fasta_sequence_store.py" extract \
      --database "${file_species_cds_store_db}" --pattern-file pattern.txt \
      --family-ids --require-all --expected-count "${num_gene}" --output "${og_id}.cds.fasta" || exit $?
    cdskit pad --seq_file "${og_id}.cds.fasta" --normalize_unknown \
      --codon_table "${genetic_code}" --out_file "${og_id}.cds.out.fa.gz" || exit $?
    rm -f -- "${og_id}.cds.fasta"
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      # Translate while the padded sequence is still private. Bind the output
      # before its public path could be replaced by another producer.
      if [[ "${input_sequence_mode}" == protein ]]; then
        gg_prepare_species_genetic_code_table "${dir_sp_cds}" "${genetic_code}" "${file_species_genetic_code_resolved}" "${file_species_genetic_code}"
        translate_orthogroup_cds_to_protein_fasta "${og_id}.cds.out.fa.gz" "${og_id}.pep.out.fa.gz" "${file_species_genetic_code_resolved}" || exit $?
        bind_aioi_primary_file primary_fasta "${og_id}.pep.out.fa.gz" || exit $?
        mv_out "${og_id}.pep.out.fa.gz" "${file_og_pep_fasta}" || exit $?
      else
        bind_aioi_primary_file primary_fasta "${og_id}.cds.out.fa.gz" || exit $?
      fi
    fi
    mv_out "${og_id}.cds.out.fa.gz" "${file_og_cds_fasta}" || exit $?
    if [[ "${input_sequence_mode}" == "protein" && "${reconciliation_backend:-generax}" != aioi ]]; then
      gg_prepare_species_genetic_code_table "${dir_sp_cds}" "${genetic_code}" "${file_species_genetic_code_resolved}" "${file_species_genetic_code}"
      translate_orthogroup_cds_to_protein_fasta "${file_og_cds_fasta}" "${file_og_pep_fasta}" "${file_species_genetic_code_resolved}"
    fi
  fi
  if [[ "${query_family_filter}" == swissprot_interpro ]]; then
    cp_out query_family_filter.tsv "${query_family_filter_report}"
  fi
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${primary_fasta_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  if [[ "${mode_gene_evolution}" == query2family ]]; then
    aioi_primary_checks+=(--expect "query_blast=${aioi_blast_sha256}")
  fi
  aioi_previous_sequence=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${primary_fasta_needs_update}" \
    "${aioi_primary_checks[@]}" --take primary_fasta --contract "${primary_fasta_provenance_args[@]}") || exit $?
fi
# shellcheck shell=bash
# Sourced by gg_gene_evolution_core.sh.

prepare_gene_family_rpsblast_options() {
  local cache_dir
  cache_dir=$(workspace_pfam_root "${gg_workspace_dir}") || return $?
  rpsblast_database_args=(--db_cache "${cache_dir}/cdskit"
    --db_preferred "$(workspace_pfam_le_dir "${gg_workspace_dir}")/Pfam")
  if [[ -n "${GG_PFAM_LE_URL:-}" ]]; then
    rpsblast_database_args+=(--db_url "${GG_PFAM_LE_URL}")
  fi
}

task="Protein RPS-BLAST"
disable_if_no_input_file "run_rps_blast" "${file_og_primary_fasta}"
rpsblast_needs_update=0
rpsblast_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.rpsblast.json"
  --step "rpsblast"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "primary_fasta=${file_og_primary_fasta}"
  --output "rpsblast=${file_og_rpsblast}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "evalue=0.01"
)
gg_artifact_prepare_stage rpsblast_needs_update run_rps_blast "${rpsblast_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${rpsblast_needs_update}" run_rps_blast
if [[ ${rpsblast_needs_update} -eq 1 && ${run_rps_blast} -eq 1 ]]; then
  gg_step_start "${task}"
  prepare_gene_family_rpsblast_options || exit $?
  rpsblast_type=(--seq_type aa)
  if [[ "${input_sequence_mode}" == cds ]]; then rpsblast_type=(--seq_type codon --ambiguous_aa_as_x); fi
  cdskit rpsblast --seq_file "${file_og_primary_fasta}" "${rpsblast_type[@]}" \
    --codon_table "${genetic_code}" --threads "${GG_TASK_CPUS}" --evalue 0.01 \
    "${rpsblast_database_args[@]}" --out_file "${og_id}.rpsblast.tsv" \
    --manifest "${og_id}.rpsblast.search.json"
  mv_out "${og_id}.rpsblast.tsv" "${file_og_rpsblast}"
  mv_out "${og_id}.rpsblast.search.json" "${dir_output_active}/rpsblast/${og_id}_rpsblast.search.json"
  gg_artifact_record "${rpsblast_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Gene trait extraction from gff files"
disable_if_no_input_file "run_collect_gff_info" "${file_og_primary_fasta}"
gff_info_needs_update=0
gff_info_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.gff_info.json"
  --step "gff_info"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "primary_fasta=${file_og_primary_fasta}"
  --input "species_gff=${dir_sp_gff}"
  --input "gff_reader_implementation=${gg_support_dir}/gff2genestat.py"
  --input "representative_selection_implementation=${gg_support_dir}/representative_selection.py"
  --input "gff_feature_structure_implementation=${gg_support_dir}/gff_feature_structure.py"
  --output "gff_info=${file_og_gff_info}"
  --parameter "feature=CDS"
  --parameter "multiple_hits=longest"
  --parameter "gff_annotation_schema=5"
)
gff_info_sequence_store="${file_species_cds_store_db}"
gff_info_sequence_manifest="${file_species_cds_store_manifest}"
if [[ "${input_sequence_mode}" == "protein" ]]; then
  gff_info_sequence_store="${file_species_protein_store_db}"
  gff_info_sequence_manifest="${file_species_protein_store_manifest}"
fi
gff_info_provenance_args+=(--input "sequence_source_index=${gff_info_sequence_manifest}")
[[ -z "${representative_inputs}" ]] || gff_info_provenance_args+=(--input "representative_inputs=${representative_inputs}" --input "representative_map=${representative_map}")
gg_artifact_prepare_stage gff_info_needs_update run_collect_gff_info "${gff_info_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${gff_info_needs_update}" run_collect_gff_info
if [[ ${gff_info_needs_update} -eq 1 && ${run_collect_gff_info} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ -e gff2genestat.tsv ]]; then
    rm -f -- gff2genestat.tsv
  fi

  gff_cds_validation_args=()
  if [[ "${input_sequence_mode}" == "cds" ]]; then
    gff_cds_validation_args+=(--validate-cds-length --structure-policy report --phase-policy report)
    if [[ -z "${representative_inputs}" ]]; then
      gff_cds_validation_args+=(--cds-resolution-dir "${gg_workspace_output_dir}/species_cds_resolved"
        --table-cache "${gg_workspace_dir}/.gg_cache/trait_tables")
    fi
  fi
  python "${gg_support_dir}/gff2genestat.py" \
    "${gff_cds_validation_args[@]}" "${representative_map_args[@]}" \
    --dir_gff "${dir_sp_gff}" \
    --feature "CDS" \
    --multiple_hits "longest" \
    --seqfile "${file_og_primary_fasta}" \
    --sequence-store "${gff_info_sequence_store}" \
    --ncpu "${GG_TASK_CPUS}" \
    --outfile gff2genestat.tsv

  if [[ -s gff2genestat.tsv ]]; then
    mv_out gff2genestat.tsv "${file_og_gff_info}"
  fi
  gg_artifact_record "${gff_info_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="UniProt annotation (${uniprot_annotation_method})"
disable_if_no_input_file "run_uniprot_annotation" "${file_og_primary_fasta}"
uniprot_annotation_needs_update=0
uniprot_annotation_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.uniprot_annotation.json"
  --step "uniprot_annotation"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "primary_fasta=${file_og_primary_fasta}"
  --output "uniprot_annotation=${file_og_uniprot_annotation}"
  --parameter "method=${uniprot_annotation_method}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "evalue=1e-2"
)
gg_artifact_prepare_stage uniprot_annotation_needs_update run_uniprot_annotation "${uniprot_annotation_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${uniprot_annotation_needs_update}" run_uniprot_annotation
if [[ ${uniprot_annotation_needs_update} -eq 1 && ${run_uniprot_annotation} -eq 1 ]]; then
  gg_step_start "${task}"

  if [[ "${input_sequence_mode}" == "protein" ]]; then
    seqkit seq --remove-gaps --only-id --threads "${GG_TASK_CPUS}" "${file_og_pep_fasta}" > uniprot.query.pep.fas
  else
    seqkit seq --remove-gaps --only-id --threads "${GG_TASK_CPUS}" "${file_og_cds_fasta}" |
      seqkit translate --allow-unknown-codon --transl-table "${genetic_code}" --threads "${GG_TASK_CPUS}" \
        > uniprot.query.pep.fas
  fi

  gg_annotate_uniprot_proteins uniprot.query.pep.fas "${gg_workspace_dir}" \
    "${uniprot_annotation_method}" "${GG_TASK_CPUS}" "${GG_MEM_TOOL_GB}" uniprot.annotation.tsv

  cp_out uniprot.annotation.tsv "${file_og_uniprot_annotation}"
  gg_artifact_record "${uniprot_annotation_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="cdskit localize"
disable_if_no_input_file "run_cdskit_localize" "${file_og_primary_fasta}"
cdskit_localize_needs_update=0
cdskit_localize_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.cdskit_localize.json"
  --step "cdskit_localize"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "primary_fasta=${file_og_primary_fasta}"
  --output "cdskit_localize=${file_og_cdskit_localize}"
  --parameter "model=${cdskit_localize_model}"
  --parameter "organism_group=${cdskit_localize_organism_group}"
  --parameter "include_features=${cdskit_localize_include_features}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "busco_lineage=${busco_lineage}"
)
if [[ "${input_sequence_mode}" == "cds" ]]; then
  cdskit_localize_provenance_args+=(--parameter "cds_mask_policy=internal-stop-only")
fi
gg_artifact_prepare_stage cdskit_localize_needs_update run_cdskit_localize "${cdskit_localize_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${cdskit_localize_needs_update}" run_cdskit_localize
if [[ ${cdskit_localize_needs_update} -eq 1 && ${run_cdskit_localize} -eq 1 ]]; then
  gg_step_start "${task}"

  cdskit_localize_species_dir="${dir_sp_cds}"
  if [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    cdskit_localize_species_dir="${dir_sp_protein_input}"
  fi
  cdskit_localize_species_names=()
  mapfile -t cdskit_localize_species_names < <(gg_species_names_from_fasta_dir "${cdskit_localize_species_dir}")
  cdskit_localize_group_resolved=$(
    gg_resolve_cdskit_localize_organism_group \
      "${cdskit_localize_organism_group}" \
      "${gg_workspace_dir}" \
      "${busco_lineage}" \
      "${cdskit_localize_species_names[@]}"
  )

  cdskit_localize_seqtype=dna
  if [[ "${input_sequence_mode}" == protein ]]; then cdskit_localize_seqtype=protein; fi
  gg_run_cdskit_localize \
    "${file_og_primary_fasta}" \
    "${cdskit_localize_seqtype}" \
    "cdskit_localize.tsv" \
    "${cdskit_localize_model}" \
    "${cdskit_localize_group_resolved}" \
    "${cdskit_localize_include_features}" \
    "${cdskit_localize_no_model_download}" \
    "${GG_TASK_CPUS}" \
    "${genetic_code}"
  if [[ -s "cdskit_localize.tsv" ]]; then
    mv_out "cdskit_localize.tsv" "${file_og_cdskit_localize}"
  fi
  gg_artifact_record "${cdskit_localize_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="In-frame mafft alignment"
disable_if_no_input_file "run_mafft" "${file_og_primary_fasta}"
mafft_needs_update=0
# MAFFT iterative refinement is non-deterministic when multithreaded. Keep the
# other alignment stages parallel while running iterative refinement serially.
mafft_threadit=0
mafft_strategy="${mafft_strategy:-standard}"
mafft_backbone_size="${mafft_backbone_size:-100}"
mafft_legacy_policy="${artifact_legacy_policy:-adopt}"
mafft_provenance_args=(
  --parameter "alignment_engine=cdskit-align-mask-v1"
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.mafft.json"
  --step "mafft"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "primary_fasta=${file_og_primary_fasta}"
  --output "mafft=${file_og_mafft}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "mafft_threads=${GG_TASK_CPUS}"
  --parameter "mafft_threadit=${mafft_threadit}"
)
case "${mafft_strategy}" in
  standard) ;;
  query_backbone)
    if [[ "${mode_gene_evolution}" != query2family ||
          ! "${mafft_backbone_size}" =~ ^([2-9]|[1-9][0-9]+)$ ]]; then
      echo 'mafft_strategy=query_backbone requires query2family and mafft_backbone_size >= 2.' >&2
      exit 1
    fi
    if [[ ${run_mafft} -eq 1 || -e "${file_og_mafft}" || -e "${file_og_mafft}.zip" ||
          -s "${dir_output_active}/artifact_provenance/${og_id}.mafft.json" ]]; then
      if [[ ! -s "${file_og_query_aa_fasta}" || ! -s "${file_og_rpsblast}" ]]; then
        echo 'mafft_strategy=query_backbone requires the query protein FASTA and family RPS-BLAST results.' >&2
        exit 1
      fi
      backbone_report="${dir_output_active}/mafft_backbone/${og_id}_mafft_backbone.tsv"
      backbone_columns="${dir_output_active}/mafft_backbone/${og_id}_mafft_backbone_columns.tsv"
      backbone_metadata_args=(--species-parser "${species_label_parser}")
      mafft_provenance_args+=(
        --parameter "mafft_strategy=${mafft_strategy}"
        --parameter "mafft_backbone_size=${mafft_backbone_size}"
        --parameter "backbone_species_parser=${species_label_parser}"
        --parameter "backbone_species_regex=${species_label_regex}"
        --parameter "backbone_engine=cdskit"
        --input "backbone_query=${file_og_query_aa_fasta}"
        --input "backbone_domains=${file_og_rpsblast}"
        --input "backbone_metadata_implementation=${gg_support_dir}/gene_backbone_metadata.py"
        --output "backbone_selection=${backbone_report}"
        --output "backbone_columns=${backbone_columns}"
      )
      backbone_search_manifest="${dir_output_active}/rpsblast/${og_id}_rpsblast.search.json"
      backbone_manifest_args=()
      # CDS search and alignment can use different ambiguity/stop masking.
      if [[ "${input_sequence_mode}" == protein && -s "${backbone_search_manifest}" ]]; then
        backbone_manifest_args=(--domain_manifest "${backbone_search_manifest}")
        mafft_provenance_args+=(--input "backbone_search_manifest=${backbone_search_manifest}")
      fi
      if [[ -n "${species_label_regex}" ]]; then
        backbone_metadata_args+=(--species-regex "${species_label_regex}")
      fi
      if [[ -n "${species_label_map_tsv}" ]]; then
        backbone_metadata_args+=(--species-map-tsv "${species_label_map_tsv}")
        mafft_provenance_args+=(--input "backbone_species_map=${species_label_map_tsv}")
      fi
      if [[ "${query_family_filter}" == swissprot_interpro ]]; then
        backbone_metadata_args+=(--family-screen "${query_family_filter_report}")
        mafft_provenance_args+=(--input "backbone_family_screen=${query_family_filter_report}")
      fi
      if [[ "${mafft_legacy_policy}" == adopt ]]; then mafft_legacy_policy=stop; fi
    fi
    ;;
  *)
    echo 'mafft_strategy must be standard or query_backbone.' >&2
    exit 1
    ;;
esac
mafft_output_fasta_type="codon"
if [[ "${input_sequence_mode}" == "protein" ]]; then
  mafft_output_fasta_type="protein"
fi
mafft_provenance_args+=(--output-fasta-type "mafft=${mafft_output_fasta_type}")
artifact_legacy_policy="${mafft_legacy_policy}" gg_artifact_prepare_stage mafft_needs_update run_mafft "${mafft_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${mafft_needs_update}" run_mafft
if [[ ${mafft_needs_update} -eq 1 && ${run_mafft} -eq 1 ]]; then
  gg_step_start "${task}"

  mafft_output_gzip="${og_id}.cds.aln.out.fa.gz"
  align_cmd=(cdskit align --strategy "${mafft_strategy}" --seq_file "${file_og_primary_fasta}"
    --codon_table "${genetic_code}" --threads "${GG_TASK_CPUS}" --out_file "${mafft_output_gzip}")
  if [[ "${input_sequence_mode}" == cds ]]; then
    align_cmd+=(--seq_type codon --mask_codons)
  else
    align_cmd+=(--seq_type aa)
  fi
  if [[ "${mafft_strategy}" == query_backbone ]]; then
    prepare_gene_family_rpsblast_options || exit $?
    python "${gg_support_dir}/gene_backbone_metadata.py" prepare \
      --fasta "${file_og_primary_fasta}" --output tmp.backbone_metadata.tsv "${backbone_metadata_args[@]}"
    align_cmd+=(--query_type aa --query_file "${file_og_query_aa_fasta}"
      --rpsblast_tsv "${file_og_rpsblast}" --search_missing_domains
      "${backbone_manifest_args[@]}" "${rpsblast_database_args[@]}" --backbone_size "${mafft_backbone_size}"
      --priority_tsv tmp.backbone_metadata.tsv --species_tsv tmp.backbone_metadata.tsv
      --backbone_report tmp.cdskit_backbone.tsv --column_map tmp.mafft_backbone_columns.tsv)
  fi
  "${align_cmd[@]}" || exit $?
  if [[ "${mafft_strategy}" == query_backbone ]]; then
    python "${gg_support_dir}/gene_backbone_metadata.py" report \
      --metadata tmp.backbone_metadata.tsv --report tmp.cdskit_backbone.tsv --output tmp.mafft_backbone.tsv
    mv_out tmp.mafft_backbone.tsv "${backbone_report}"
    mv_out tmp.mafft_backbone_columns.tsv "${backbone_columns}"
    rm -f -- tmp.backbone_metadata.tsv tmp.cdskit_backbone.tsv
  fi
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    aioi_new_alignment=$(gg_runtime_file_sha256 "${mafft_output_gzip}") || exit $?
  fi
  mv_out "${mafft_output_gzip}" "${file_og_mafft}"
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${mafft_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  accept_aioi_alignment mafft "${file_og_mafft}" "${mafft_needs_update}" primary_fasta \
    "${mafft_provenance_args[@]}" || exit $?
fi

task="cdskit stats for original alignment"
disable_if_no_input_file "run_alignment_stats_original" "${file_og_untrimmed_aln_analysis}"
alignment_stats_original_needs_update=0
alignment_stats_original_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.alignment_stats_original.json"
  --step "alignment_stats_original"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "alignment=${file_og_untrimmed_aln_analysis}"
  --output "alignment_stats=${file_og_alignment_stats_original}"
  --parameter "data_type=${alignment_stats_data_type}"
  --parameter "statistics_engine=cdskit-stats-alignment"
)
gg_artifact_prepare_stage alignment_stats_original_needs_update run_alignment_stats_original "${alignment_stats_original_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${alignment_stats_original_needs_update}" run_alignment_stats_original
if [[ ${alignment_stats_original_needs_update} -eq 1 && ${run_alignment_stats_original} -eq 1 ]]; then
  gg_step_start "${task}"

  cdskit stats \
    --mode alignment \
    --seq_type "${alignment_stats_data_type}" \
    --seq_file "${file_og_untrimmed_aln_analysis}" \
    --alignment_name "${og_id}.alignment_stats.original.input.fasta" \
    --out_file "${og_id}.alignment_stats.original.output.tsv"

  mv_out "${og_id}.alignment_stats.original.output.tsv" "${file_og_alignment_stats_original}"
  gg_artifact_record "${alignment_stats_original_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="MaxAlign"
disable_if_no_input_file "run_maxalign" "${file_og_untrimmed_aln_analysis}"
maxalign_needs_update=0
maxalign_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.maxalign.json"
  --step "maxalign"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "untrimmed_alignment=${file_og_untrimmed_aln_analysis}"
  --output "maxalign=${file_og_maxalign}"
  --parameter "mode=${mode_gene_evolution}"
  --parameter "retain_query=${retain_query_in_maxalign}"
)
if [[ "${mode_gene_evolution}" == "query2family" ]]; then
  maxalign_provenance_args+=(--input "query=${file_query_gene}")
fi
gg_artifact_prepare_stage maxalign_needs_update run_maxalign "${maxalign_provenance_args[@]}" || exit $?
if [[ ${maxalign_needs_update} -eq 1 && ${run_maxalign} -eq 1 ]]; then
  gg_step_start "${task}"

  maxalign_keep_regex=""
  if [[ "${mode_gene_evolution}" == "query2family" && ${retain_query_in_maxalign} -eq 0 ]]; then
    echo "Query sequence(s) is NOT necessarily retained in MaxAlign."
  elif [[ "${mode_gene_evolution}" == "query2family" && ${retain_query_in_maxalign} -eq 1 ]]; then
    echo "Query sequence(s) is retained in MaxAlign."
    maxalign_keep_regex=$(
      python - "${file_query_gene}" << 'PY'
import re
import sys

infile = sys.argv[1]
gene_ids = []
with open(infile, 'r', encoding='utf-8', errors='replace') as handle:
    first_char = handle.read(1)
    handle.seek(0)
    if first_char == '>':
        for line in handle:
            if not line.startswith('>'):
                continue
            gene = line[1:].strip().split()[0]
            if gene:
                gene_ids.append(gene)
    else:
        for line in handle:
            gene = line.strip()
            if gene:
                gene_ids.append(gene)

normalized_ids = []
seen = set()
for gene in gene_ids:
    for candidate in (gene, gene.replace('−', '-')):
        if candidate and candidate not in seen:
            seen.add(candidate)
            normalized_ids.append(candidate)

patterns = [f"(?i:^{re.escape(gene)}$)" for gene in normalized_ids]
print(','.join(patterns))
PY
    )
    if [[ -z "${maxalign_keep_regex}" ]]; then
      echo "Warning: No query IDs were parsed for MaxAlign --keep_seq_name_regex. Running without keep constraints."
    fi
  else
    maxalign_keep_regex=""
  fi

  maxalign_cmd=(
    cdskit maxalign
    --seq_file "${file_og_untrimmed_aln_analysis}"
    --out_file "${og_id}.maxalign.out.fa.gz"
  )
  if [[ -n "${maxalign_keep_regex}" ]]; then
    maxalign_cmd+=(--keep_seq_name_regex "${maxalign_keep_regex}")
  fi
  "${maxalign_cmd[@]}"

  echo "Number of sequences before MaxAlign: $(gg_count_fasta_records "${file_og_untrimmed_aln_analysis}")"
  echo "Number of sequences after MaxAlign: $(gg_count_fasta_records "${og_id}.maxalign.out.fa.gz")"

  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    aioi_new_alignment=$(gg_runtime_file_sha256 "${og_id}.maxalign.out.fa.gz") || exit $?
  fi
  mv_out "${og_id}.maxalign.out.fa.gz" "${file_og_maxalign}"
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${maxalign_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ ${run_maxalign} -eq 1 ]]; then
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    accept_aioi_alignment maxalign "${file_og_maxalign}" "${maxalign_needs_update}" untrimmed_alignment \
      "${maxalign_provenance_args[@]}" || exit $?
  fi
  switch_alignment_analysis_source "${file_og_maxalign}"
fi

task="CDSKIT alignment trimming"
disable_if_no_input_file "run_cdskit_trim" "${file_og_untrimmed_aln_analysis}"
trim_needs_update=0
trim_legacy_policy="${artifact_legacy_policy:-adopt}"
trim_excluded_rows=""
trim_cmd=(cdskit trim --mode "${cdskit_trim_mode}" --seq_file "${file_og_untrimmed_aln_analysis}"
  --threads "${GG_TASK_CPUS}" --log "${og_id}.sites.log"
  --column_map "${og_id}.columns.tsv" --out_file "${og_id}.trimmed.fa.gz")
trim_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.clipkit.json"
  --step "clipkit"
  --parameter "trimmer=cdskit"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "untrimmed_alignment=${file_og_untrimmed_aln_analysis}"
  --output "clipkit=${file_og_cdskit_trim}"
  --output "clipkit_log=${file_og_cdskit_trim_log}"
  --output "trim_columns=${file_og_cdskit_trim_map}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "mode=${cdskit_trim_mode}"
)
if [[ "${input_sequence_mode}" == protein && "${mafft_strategy}" == query_backbone ]]; then
  trim_excluded_rows="${dir_output_active}/clipkit_log/${og_id}_clipkit_empty_rows.tsv"
  trim_provenance_args+=(
    --output "clipkit_empty_rows=${trim_excluded_rows}"
  )
fi
# Include the cutoff in the contract even if a stale artifact re-enables this stage.
if [[ "${cdskit_trim_mode}" == gappy ]]; then
  if [[ ! "${cdskit_trim_gaps}" =~ ^(0|0?\.[0-9]+|1(\.0+)?)$ ]]; then
    echo "cdskit_trim_gaps must be a decimal fraction between 0 and 1: ${cdskit_trim_gaps}" >&2
    exit 1
  fi
  trim_cmd+=(--gaps "${cdskit_trim_gaps}")
  trim_provenance_args+=(--parameter "gaps=${cdskit_trim_gaps}")
  # An untracked alignment cannot establish which fixed cutoff generated it.
  if [[ "${trim_legacy_policy}" == adopt ]]; then trim_legacy_policy=stop; fi
elif [[ "${cdskit_trim_mode}" != smart-gap ]]; then
  echo "cdskit_trim_mode must be gappy or smart-gap: ${cdskit_trim_mode}" >&2
  exit 1
fi
artifact_legacy_policy="${trim_legacy_policy}" gg_artifact_prepare_stage trim_needs_update run_cdskit_trim "${trim_provenance_args[@]}" || exit $?
if [[ ${trim_needs_update} -eq 1 && ${run_cdskit_trim} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ "${input_sequence_mode}" == cds ]]; then
    trim_cmd+=(--seq_type codon --codon_table "${genetic_code}" --min_codon_count 4 --drop_empty_rows)
  else
    trim_cmd+=(--seq_type aa)
    if [[ -n "${trim_excluded_rows}" ]]; then
      trim_cmd+=(--drop_empty_rows --excluded_rows "${og_id}.empty_rows.tsv")
    fi
  fi
  "${trim_cmd[@]}" || exit $?
  trim_outputs=("${og_id}.trimmed.fa.gz" "${file_og_cdskit_trim}"
    "${og_id}.sites.log" "${file_og_cdskit_trim_log}"
    "${og_id}.columns.tsv" "${file_og_cdskit_trim_map}")
  if [[ -n "${trim_excluded_rows}" ]]; then
    trim_outputs+=("${og_id}.empty_rows.tsv" "${trim_excluded_rows}")
  fi
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    aioi_new_alignment=$(gg_runtime_file_sha256 "${og_id}.trimmed.fa.gz") || exit $?
  fi
  mv_out_bundle "${trim_outputs[@]}" || exit $?
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${trim_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ ${run_cdskit_trim} -eq 1 ]]; then
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    accept_aioi_alignment clipkit "${file_og_cdskit_trim}" "${trim_needs_update}" untrimmed_alignment \
      "${trim_provenance_args[@]}" || exit $?
  fi
  set_analysis_file trimmed_aln "${file_og_cdskit_trim}"
fi

task="cdskit stats for cleaned alignment"
disable_if_no_input_file "run_alignment_stats_cleaned" "${file_og_trimmed_aln_analysis}"
alignment_stats_cleaned_needs_update=0
alignment_stats_cleaned_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.alignment_stats_cleaned.json"
  --step "alignment_stats_cleaned"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "alignment=${file_og_trimmed_aln_analysis}"
  --output "alignment_stats=${file_og_alignment_stats_cleaned}"
  --parameter "data_type=${alignment_stats_data_type}"
  --parameter "statistics_engine=cdskit-stats-alignment"
)
gg_artifact_prepare_stage alignment_stats_cleaned_needs_update run_alignment_stats_cleaned "${alignment_stats_cleaned_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${alignment_stats_cleaned_needs_update}" run_alignment_stats_cleaned
if [[ ${alignment_stats_cleaned_needs_update} -eq 1 && ${run_alignment_stats_cleaned} -eq 1 ]]; then
  gg_step_start "${task}"

  cdskit stats \
    --mode alignment \
    --seq_type "${alignment_stats_data_type}" \
    --seq_file "${file_og_trimmed_aln_analysis}" \
    --alignment_name "${og_id}.alignment_stats.cleaned.input.fasta" \
    --out_file "${og_id}.alignment_stats.cleaned.output.tsv"

  mv_out "${og_id}.alignment_stats.cleaned.output.tsv" "${file_og_alignment_stats_cleaned}"
  gg_artifact_record "${alignment_stats_cleaned_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi
if [[ ${run_maxalign} -eq 1 ]]; then
  # This code block should be placed immediately after "cdskit stats for cleaned alignment".
  # orthogroup_summary.tsv will not include necessary info otherwise.
  num_gene_before_maxalign=$(gg_count_fasta_records "${file_og_mafft}")
  num_gene_after_maxalign=$(gg_count_fasta_records "${file_og_maxalign}")
  echo "Number of genes before MaxAlign: ${num_gene_before_maxalign}"
  echo "Number of genes after MaxAlign: ${num_gene_after_maxalign}"
  if [[ ${num_gene_after_maxalign} -lt 3 ]]; then
    echo "This is not sufficient for tree-based analysis (<3). Exiting."
    exit 1
  fi
fi
# shellcheck shell=bash
# Sourced by gg_gene_evolution_core.sh.

task="IQ-TREE"
disable_if_no_input_file "run_iqtree" "${file_og_trimmed_aln_analysis}"
iqtree_needs_update=0
iqtree_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.iqtree.json"
  --step "iqtree"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --output "iqtree=${file_og_iqtree_tree}"
  --parameter "model=${gene_tree_model}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "generax_enabled=${run_generax}"
  --parameter "fast_mode_threshold=${iqtree_fast_mode_gt}"
  --parameter "tree_output=treefile"
)
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  capture_aioi_alignment_source "${file_og_trimmed_aln_analysis}" || exit $?
  if [[ -n "${aioi_previous_sequence:-}" && "${aioi_alignment_source_sha256}" != "${aioi_previous_sequence}" ]]; then
    echo "Selected alignment changed after its producer verified it. Retry the family." >&2
    exit 1
  fi
  iqtree_provenance_args+=(--parameter "reconciliation_backend=aioi")
  aioi_iqtree_checks=(--expect "trimmed_alignment=${aioi_alignment_source_sha256}")
fi
if [[ ${run_iqtree} -eq 1 && "${iqtree_search_threads:-auto}" != auto ]]; then
  if [[ ! "${iqtree_search_threads}" =~ ^[1-9][0-9]*$ || ${iqtree_search_threads} -gt ${GG_TASK_CPUS} ]]; then
    echo "iqtree_search_threads must be auto or a positive integer up to GG_TASK_CPUS (${GG_TASK_CPUS})." >&2
    exit 1
  fi
  iqtree_provenance_args+=(--parameter "search_threads=${iqtree_search_threads}")
fi
iqtree_ufboot_reuse_model="${iqtree_ufboot_reuse_model:-1}"
case "${iqtree_ufboot_reuse_model}" in
  0|1) ;;
  *) echo "iqtree_ufboot_reuse_model must be 0 or 1." >&2; exit 1 ;;
esac
iqtree_model_file=""
iqtree_start_model=""
iqtree_start_alignment="${file_og_trimmed_aln_analysis}"
iqtree_model_needed=0
if [[ ( ${run_generax} -eq 1 && "${iqtree_ufboot_reuse_model}" == 1 ) ||
      ( ${run_tree_dating:-0} -eq 1 && "${radte_initial_model:-auto}" =~ ^(auto|iqtree)$ ) ]]; then
  iqtree_model_needed=1
fi
if [[ -n "${tree_fit_model}" &&
      ( ( ${run_iqtree} -eq 1 && ${iqtree_model_needed} -eq 1 ) || -s "${file_og_iqtree_tree}.model" ) ]]; then
  iqtree_model_file="${file_og_iqtree_tree}.model"
  iqtree_provenance_args+=(--output "fitted_model=${iqtree_model_file}")
fi
iqtree_legacy_policy=${artifact_legacy_policy:-adopt}
# Untracked trees may have come from the bootstrap consensus, not the ML tree.
if [[ "${iqtree_legacy_policy}" == "adopt" ]]; then iqtree_legacy_policy=rebuild; fi
artifact_legacy_policy="${iqtree_legacy_policy}" gg_artifact_prepare_stage iqtree_needs_update run_iqtree "${iqtree_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${iqtree_needs_update}" run_iqtree
if [[ ${iqtree_needs_update} -eq 1 && ${run_iqtree} -eq 1 ]]; then
  if [[ -n "${iqtree_model_file}" ]]; then
    python "${gg_support_dir}/sequence_model_start.py" --check-runtime || exit $?
  fi
  gg_step_start "${task}"
  num_seq=$(gg_count_fasta_records "${file_og_trimmed_aln_analysis}")
  if [[ ${num_seq} -lt 3 ]]; then
    echo "Insufficient data for IQ-TREE: family=${og_id}, sequences=${num_seq}; at least 3 sequences are required. Preserve the alignment and review the query/search evidence." >&2
    exit 1
  fi
  # UFBoot annotates the ML tree too; do not substitute its consensus topology.
  file_tree="${og_id}.treefile"
  if [[ ${num_seq} -ge 4 ]]; then
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      other_iqtree_params=()
      use_ufboot=0
    elif [[ ${run_generax} -eq 1 ]]; then
      other_iqtree_params=()
      use_ufboot=0
      echo "run_generax=1: disabling UFBOOT in the initial IQ-TREE run. Support will be computed on the GeneRax topology."
    else
      other_iqtree_params=(--ufboot 1000 --bnni)
      use_ufboot=1
    fi
  else
    other_iqtree_params=()
    use_ufboot=0
  fi
  if [[ ${num_seq} -gt ${iqtree_fast_mode_gt} ]]; then
    if [[ ${use_ufboot} -eq 1 ]]; then
      echo "Disabling IQ-TREE UFBOOT because fast mode is enabled for large alignments (${num_seq} > ${iqtree_fast_mode_gt})."
      other_iqtree_params=()
      use_ufboot=0
    fi
    other_iqtree_params+=(--fast)
  fi

  iqtree_alignment="${file_og_trimmed_aln_analysis}"
  if [[ "${input_sequence_mode}" == protein ]]; then
    assert_gene_evolution_aa_model_for_protein_mode "${task}"
  elif [[ ${run_generax} -eq 1 || "${reconciliation_backend:-generax}" == aioi ]] && gene_evolution_model_is_aa "${gene_tree_model}"; then
    prepare_gene_tree_alignment || exit $?
    iqtree_alignment=generax_input_alignment.fas
  fi
  echo "IQ-TREE starting..."

  build_iqtree_mem_args
  iqtree_thread_args=(-T AUTO --threads-max "${GG_TASK_CPUS}")
  if [[ "${iqtree_search_threads:-auto}" != auto ]]; then
    iqtree_thread_args=(-T "${iqtree_search_threads}")
  fi
  iqtree_search_args=(
    -m "${gene_tree_model}" "${iqtree_thread_args[@]}"
    "${IQTREE_MEM_ARGS[@]}" --seed 12345 "${other_iqtree_params[@]}"
  )

  iqtree_checkpoint_dir=""
  if [[ ${num_seq} -gt ${iqtree_fast_mode_gt} && ${gg_debug_mode:-0} -eq 0 ]]; then
    # Task indices and node-local scratch may change on a retry. Index 0 is
    # reserved here so the existing family tmp retention applies by family ID.
    iqtree_checkpoint_dir="${dir_output_active}/tmp/0_${og_id}/iqtree"
    iqtree_checkpoint_args=()
    if [[ -n "${iqtree_model_file}" ]]; then
      iqtree_checkpoint_args+=(--require-report)
    fi
    python "${gg_support_dir}/resume_iqtree_search.py" "${iqtree_checkpoint_args[@]}" \
      --state "${iqtree_checkpoint_dir}" --alignment "${iqtree_alignment}" \
      -- "${iqtree_search_args[@]}" || exit $?
    file_tree="${iqtree_checkpoint_dir}/search.treefile"
  else
    iqtree -s "${iqtree_alignment}" --prefix "${og_id}" --redo "${iqtree_search_args[@]}" || exit $?
  fi

  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    if [[ "$(gg_runtime_file_sha256 "${file_og_trimmed_aln_analysis}")" != "${aioi_alignment_source_sha256}" ||
          ( -n "${aioi_alignment_sha256}" && "$(gg_runtime_file_sha256 "${iqtree_alignment}")" != "${aioi_alignment_sha256}" ) ]]; then
      echo "Source or prepared alignment changed during IQ-TREE. Retry the family." >&2
      exit 1
    fi
    searched_tree_digest=$(gg_runtime_file_sha256 "${file_tree}") || exit 1
    aioi_iqtree_checks+=(--expect "iqtree=${searched_tree_digest}")
  fi
  if [[ -n "${iqtree_model_file}" ]]; then
    python "${gg_support_dir}/sequence_model_start.py" --model "${tree_fit_model}" iqtree "${file_tree%.treefile}.iqtree" > iqtree-start.model || exit $?
    cp_out iqtree-start.model "${iqtree_model_file}" || exit $?
  fi
  cp_out "${file_tree}" "${file_og_iqtree_tree}" || exit $?
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${iqtree_provenance_args[@]}" || exit $?
  fi
else
  gg_step_skip "${task}"
fi
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  aioi_ml_sha256=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${iqtree_needs_update}" \
    "${aioi_iqtree_checks[@]}" --take iqtree --contract "${iqtree_provenance_args[@]}") || exit $?
fi
if [[ ${iqtree_needs_update} -eq 1 && ${run_iqtree} -eq 1 && -n "${iqtree_checkpoint_dir:-}" ]]; then
  rm -rf -- "${iqtree_checkpoint_dir}"
  rmdir -- "${iqtree_checkpoint_dir%/*}" 2>/dev/null || true
fi

if [[ ${run_iqtree} -eq 1 && -n "${iqtree_model_file}" && -s "${iqtree_model_file}" ]]; then
  iqtree_start_model=$(<"${iqtree_model_file}")
fi

gene_nwkit_identity=$(python "${gg_support_dir}/python_source_identity.py" nwkit /opt/pg/logs/source_revisions.tsv) || exit $?


task="Gene tree rooting"
disable_if_no_input_file "run_tree_root" "${file_og_unrooted_tree_analysis}"
# gg-cache-guard: audited - required input validation, not artifact reuse.
if [[ ${run_tree_root} -eq 1 && "${tree_rooting_method}" == "reconciliation" && ! -s "${species_tree_pruned}" ]]; then
  echo "tree_rooting_method=reconciliation requires species tree: ${species_tree_pruned}"
  exit 1
fi
tree_root_needs_update=0
tree_root_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.tree_root.json"
  --step "tree_root"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "unrooted_tree=${file_og_unrooted_tree_analysis}"
  --output "rooted_tree=${file_og_rooted_tree}"
  --output "rooting_log=${file_og_rooted_log}"
  --parameter "method=${tree_rooting_method}"
  --parameter "nwkit_identity=${gene_nwkit_identity}"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
  --parameter "species_map_present=$([[ -n "${species_label_map_tsv}" ]] && echo 1 || echo 0)"
)
if [[ "${tree_rooting_method}" == "reconciliation" ]]; then
  if [[ -n "${aioi_species_snapshot:-}" ]]; then
    # The private path changes between tasks. Bind rooting to its contents.
    root_species_digest=$(gg_runtime_file_sha256 "${aioi_species_snapshot}") || exit 1
    tree_root_provenance_args+=(--parameter "species_tree_sha256=${root_species_digest}")
  else
    tree_root_provenance_args+=(--input "species_tree=${species_tree_pruned}")
  fi
  tree_root_provenance_args+=(
    --output "root_candidates=${file_og_root_candidates}"
    --parameter "duplication_cost=${reconciliation_duplication_cost}"
    --parameter "loss_cost=${reconciliation_loss_cost}"
  )
fi
aioi_root_checks=()
if [[ -n "${species_label_map_tsv}" ]]; then
  tree_root_provenance_args+=(--input "species_map=${species_label_map_tsv}")
  if [[ "${reconciliation_backend:-generax}" == aioi && ( "${tree_rooting_method}" == reconciliation || "${tree_rooting_method}" == taxonomy ) ]]; then
    aioi_root_map_sha256=$(gg_runtime_file_sha256 "${species_label_map_tsv}") || exit 1
    aioi_root_checks+=(--expect "species_map=${aioi_root_map_sha256}")
  fi
fi
gg_artifact_prepare_stage tree_root_needs_update run_tree_root "${tree_root_provenance_args[@]}" || exit $?
# Query extraction chooses the seed clade before aioi searches any roots.
if [[ "${reconciliation_backend:-generax}" == aioi && ${tree_root_needs_update} == 1 && ${run_tree_root} != 1 &&
      ( "${aioi_rooting}" == fixed || ( "${mode_gene_evolution}" == query2family && ${run_orthogroup_extraction} == 1 ) ) ]]; then
  echo "Fixed aioi rooting and query extraction require a verified initial root. Enable run_tree_root." >&2
  exit 1
fi
if [[ ${tree_root_needs_update} -eq 1 && ${run_tree_root} -eq 1 ]]; then
  gg_step_start "${task}"

  nwkit_root_method="${tree_rooting_method}"
  if [[ "${nwkit_root_method}" == "md" ]]; then
    nwkit_root_method="mv"
  fi
  nwkit_root_args=(root --method "${nwkit_root_method}" --infile "${file_og_unrooted_tree_analysis}")
  if [[ "${nwkit_root_method}" == "reconciliation" ]]; then
    nwkit_root_args+=(--species-tree "${aioi_species_snapshot:-${species_tree_pruned}}"
      --duplication-cost "${reconciliation_duplication_cost}" --loss-cost "${reconciliation_loss_cost}"
      --candidates-out "${og_id}.root_candidates.nwk")
  fi
  if [[ "${nwkit_root_method}" == "taxonomy" || "${nwkit_root_method}" == "reconciliation" ]]; then
    nwkit_root_args+=(--species-parser "${species_label_parser}")
    if [[ -n "${species_label_regex}" ]]; then
      nwkit_root_args+=(--species-regex "${species_label_regex}")
    fi
    if [[ -n "${species_label_map_tsv}" ]]; then
      nwkit_root_args+=(--species-map-tsv "${species_label_map_tsv}")
    fi
  fi
  nwkit "${nwkit_root_args[@]}" --label-internal yes --outfile "${og_id}.root.tmp.nwk" || exit $?
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    if [[ -n "${aioi_root_map_sha256:-}" && "$(gg_runtime_file_sha256 "${species_label_map_tsv}")" != "${aioi_root_map_sha256}" ]]; then
      echo "Species map changed during NWKIT rooting. Retry the family." >&2
      exit 1
    fi
    rooted_digest=$(gg_runtime_file_sha256 "${og_id}.root.tmp.nwk") || exit 1
    aioi_root_checks+=(--expect "rooted_tree=${rooted_digest}")
    if [[ "${tree_rooting_method}" == reconciliation ]]; then
      candidates_digest=$(gg_runtime_file_sha256 "${og_id}.root_candidates.nwk") || exit 1
      aioi_root_checks+=(--expect "root_candidates=${candidates_digest}")
    fi
  fi
  if [[ "${tree_rooting_method}" == "reconciliation" ]]; then
    mv_out_bundle "${og_id}.root.tmp.nwk" "${file_og_rooted_tree}" \
      "${og_id}.root_candidates.nwk" "${file_og_root_candidates}" || exit $?
  else
    mv_out "${og_id}.root.tmp.nwk" "${file_og_rooted_tree}"
  fi
  {
    echo "tree_rooting_method=${tree_rooting_method}"
    echo "nwkit_method=${nwkit_root_method}"
  } > "${og_id}.root.txt"
  mv_out "${og_id}.root.txt" "${file_og_rooted_log}"
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${tree_root_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ "${reconciliation_backend:-generax}" == aioi &&
      ( ${run_tree_root} == 1 || "${aioi_rooting}" == fixed ||
        ( "${mode_gene_evolution}" == query2family && ${run_orthogroup_extraction} == 1 ) ) ]]; then
  root_outputs=(rooted_tree)
  if [[ "${tree_rooting_method}" == reconciliation ]]; then root_outputs+=(root_candidates); fi
  root_digests=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${tree_root_needs_update}" \
    --expect "unrooted_tree=${aioi_ml_sha256}" "${aioi_root_checks[@]}" \
    --take "${root_outputs[@]}" --contract "${tree_root_provenance_args[@]}") || exit $?
  read -r aioi_rooted_sha256 aioi_candidates_sha256 <<< "${root_digests}"
fi

task="Orthogroup extraction with NWKIT"
verify_aioi_root_candidates() {
  if [[ "$(gg_runtime_file_sha256 "${file_og_root_candidates}")" != "${aioi_candidates_sha256}" ]]; then
    echo "root_candidates changed during query extraction. Retry the family." >&2
    return 1
  fi
}
run_orthogroup_extraction_original="${run_orthogroup_extraction}" # This variable may be disabled by disable_if_no_input_file but the original value is necessary to properly update file_og_*_analysis
orthogroup_extraction_input_rooted_tree="${file_og_rooted_tree}"
disable_if_no_input_file "run_orthogroup_extraction" "${file_query_gene:-}" "${file_og_trimmed_aln_analysis}" "${file_og_iqtree_tree}" "${orthogroup_extraction_input_rooted_tree}"
if [[ "${mode_gene_evolution}" == "query2family" && ${run_orthogroup_extraction_original} -eq 1 && ${run_orthogroup_extraction} -eq 0 ]]; then
  echo "Orthogroup extraction was requested but its required inputs are unavailable. Refusing to continue without extraction." >&2
  exit 1
fi
orthogroup_extraction_needs_update=0
aioi_extraction_checks=()
orthogroup_extraction_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.orthogroup_extraction.json"
  --step "orthogroup_extraction"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "query=${file_query_gene:-}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --input "unrooted_tree=${file_og_iqtree_tree}"
  --input "rooted_tree=${orthogroup_extraction_input_rooted_tree}"
  --output "extracted_unrooted_tree=${file_og_orthogroup_extraction_nwk}"
  --output "extracted_rooted_tree=${file_og_orthogroup_extraction_rooted_nwk}"
  --output "extracted_fasta=${file_og_orthogroup_extraction_fasta}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "rooting_method=${tree_rooting_method}"
)
if [[ "${reconciliation_backend:-generax}" == aioi && "${mode_gene_evolution}" == query2family &&
      ${run_orthogroup_extraction_original} == 1 ]]; then
  # Older extraction receipts did not bind the seed resolution to the query.
  orthogroup_extraction_provenance_args+=(--parameter "reconciliation_backend=aioi")
  aioi_seed_inputs=(query)
  if [[ -n "${aioi_query_sha256:-}" ]]; then
    # Fresh extraction and cache reuse must agree with the upstream search.
    if [[ "$(gg_runtime_file_sha256 "${file_query_gene}")" != "${aioi_query_sha256}" ||
          "$(gg_runtime_file_sha256 "${file_og_query_aa_fasta}")" != "${aioi_query_fasta_sha256}" ||
          "$(gg_runtime_file_sha256 "${file_og_query_blast}")" != "${aioi_blast_sha256}" ]]; then
      echo "Query or BLAST changed after homolog selection. Retry the family." >&2
      exit 1
    fi
    aioi_extraction_checks+=(--expect "query=${aioi_query_sha256}" --expect "query_blast=${aioi_blast_sha256}")
  fi
  if [[ -e "${file_og_query_blast}" ]]; then
    orthogroup_extraction_provenance_args+=(--input "query_blast=${file_og_query_blast}")
    aioi_seed_inputs+=(query_blast)
  elif [[ -n "${file_og_query_blast}" ]]; then
    aioi_extraction_checks+=(--absent "${file_og_query_blast}")
  fi
elif [[ -s "${file_og_query_blast}" ]]; then
  orthogroup_extraction_provenance_args+=(--input "query_blast=${file_og_query_blast}")
fi
if [[ "${tree_rooting_method}" == "reconciliation" ]]; then
  orthogroup_extraction_provenance_args+=(--input "root_candidates=${file_og_root_candidates}")
  if [[ "${reconciliation_backend:-generax}" == aioi && "${mode_gene_evolution}" == query2family &&
        ${run_orthogroup_extraction_original} == 1 ]]; then
    verify_aioi_root_candidates || exit 1
    aioi_extraction_checks+=(--expect "root_candidates=${aioi_candidates_sha256}")
  fi
fi
# Only an explicitly requested query extraction may narrow the aioi family.
# A rebuild of an unrelated old subset must not enable extraction.
if [[ "${reconciliation_backend:-generax}" != aioi ||
      ( "${mode_gene_evolution}" == query2family && ${run_orthogroup_extraction_original} -eq 1 ) ]]; then
  gg_artifact_prepare_stage orthogroup_extraction_needs_update run_orthogroup_extraction "${orthogroup_extraction_provenance_args[@]}" || exit $?
  if [[ ${run_orthogroup_extraction} -eq 1 ]]; then
    run_orthogroup_extraction_original=1
  fi
else
  run_orthogroup_extraction_original=0
fi
if [[ "${mode_gene_evolution}" == "query2family" && ${orthogroup_extraction_needs_update} -eq 1 && ${run_orthogroup_extraction} -eq 1 ]]; then
  gg_step_start "${task}"

  if [[ "$(head -c 1 "${file_query_gene}")" == ">" ]]; then
    echo "Fasta format was detected. Query IDs absent from the tree will be replaced by their best tree-backed query BLAST hit."
  else
    echo "Gene IDs were detected."
    cp_out "${file_query_gene}" "${dir_output_active}/query_gene/$(basename "${file_query_gene}")"
  fi

  subtree_input="${orthogroup_extraction_input_rooted_tree}"
  if [[ "${tree_rooting_method}" == "reconciliation" ]]; then
    subtree_input="${file_og_root_candidates}"
    if [[ ! -s "${subtree_input}" ]]; then
      echo "Reconciliation root candidates are required for query2family extraction: ${subtree_input}" >&2
      exit 1
    fi
  elif [[ ! -s "${subtree_input}" ]]; then
    echo "No rooted tree is available for orthogroup extraction." >&2
    exit 1
  fi
  comma_separated_genes=$(
    python - "${file_query_gene}" "${file_og_query_blast:-}" "${subtree_input}" "${reconciliation_backend:-generax}" << 'PY'
import csv
import hashlib
import math
import os
import sys
from contextlib import contextmanager

query_gene_path = sys.argv[1]
query_blast_path = sys.argv[2]
tree_path = sys.argv[3]
verify_seeds = sys.argv[4] == "aioi"
digests = {}


@contextmanager
def seed_input(path, *, newline=None):
    # Hash the same descriptor used by the parser, even if the pathname
    # is replaced and restored before subtree selection finishes.
    with open(path, encoding="utf-8", errors="replace", newline=newline) as handle:
        if verify_seeds:
            before = os.fstat(handle.fileno())
            digests[path] = hashlib.file_digest(handle.buffer, "sha256").hexdigest()
            handle.seek(0)
        yield handle
        if verify_seeds:
            after = os.fstat(handle.fileno())
            if (before.st_size, before.st_ctime_ns) != (after.st_size, after.st_ctime_ns):
                raise ValueError(f"Seed input changed while resolving genes: {path}")


def normalize_id(value):
    return value.strip().replace("−", "-")


def parse_query_ids(path):
    query_ids = []
    with seed_input(path) as handle:
        first_char = handle.read(1)
        handle.seek(0)
        if first_char == ">":
            for line in handle:
                if not line.startswith(">"):
                    continue
                query_id = normalize_id(line[1:].split()[0])
                if query_id:
                    query_ids.append(query_id)
        else:
            for line in handle:
                query_id = normalize_id(line)
                if query_id:
                    query_ids.append(query_id)
    return query_ids


def parse_newick_leaves(path):
    from nwkit.util import read_tree, read_tree_strings
    trees = read_tree_strings(path)
    if not trees:
        raise ValueError("Root candidate collection is empty.")
    tree = read_tree(trees[0], "auto", True, quiet=True)
    return {normalize_id(leaf.name) for leaf in tree.leaves()}


def to_float(value, default):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def best_tree_backed_hits(path, leaves):
    best = {}
    if not path or not os.path.exists(path):
        return best
    with seed_input(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row_index, row in enumerate(reader):
            qacc = normalize_id(row.get("qacc", ""))
            sacc = normalize_id(row.get("sacc", ""))
            if not qacc or not sacc or sacc not in leaves:
                continue
            evalue = to_float(row.get("min_evalue") or row.get("evalue"), math.inf)
            bitscore = to_float(row.get("max_bitscore") or row.get("bitscore"), -math.inf)
            rank = (evalue, -bitscore, row_index)
            current = best.get(qacc)
            if current is None or rank < current["rank"]:
                best[qacc] = {
                    "sacc": sacc,
                    "evalue": evalue,
                    "bitscore": bitscore,
                    "rank": rank,
                }
    return best


query_ids = parse_query_ids(query_gene_path)
tree_leaves = parse_newick_leaves(tree_path)
best_hits = best_tree_backed_hits(query_blast_path, tree_leaves)
resolved = []
seen = set()

for query_id in query_ids:
    if query_id in tree_leaves:
        seed = query_id
    elif query_id in best_hits:
        hit = best_hits[query_id]
        seed = hit["sacc"]
        print(
            "Orthogroup extraction seed fallback: "
            f"query {query_id} was not found in the tree; using best tree-backed "
            f"query BLAST hit {seed} (evalue={hit['evalue']}, bitscore={hit['bitscore']}).",
            file=sys.stderr,
        )
    else:
        print(
            "Warning: Orthogroup extraction seed skipped because neither the query "
            f"nor a tree-backed query BLAST hit was found: {query_id}",
            file=sys.stderr,
        )
        continue
    if seed in seen:
        print(
            f"Orthogroup extraction seed duplicate skipped: {seed} "
            f"(from query {query_id}).",
            file=sys.stderr,
        )
        continue
    seen.add(seed)
    resolved.append(seed)

if not resolved:
    print(
        "No orthogroup extraction seed genes were found in the rooted tree. Exiting.",
        file=sys.stderr,
    )
    sys.exit(1)

if verify_seeds:
    print(digests[query_gene_path], digests.get(query_blast_path, "-"), end=" ")
print(",".join(resolved))
PY
  ) || exit $?
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    read -r seed_query_sha256 seed_blast_sha256 comma_separated_genes <<< "${comma_separated_genes}"
    aioi_extraction_checks+=(--expect "query=${seed_query_sha256}")
    if [[ "${seed_blast_sha256}" != - ]]; then
      aioi_extraction_checks+=(--expect "query_blast=${seed_blast_sha256}")
    fi
  fi
  echo "Seed genes for orthogroup extraction: ${comma_separated_genes}"

  intersection_output="${og_id}.orthogroup_extraction.out.fa.gz"
  if [[ "${input_sequence_mode}" == cds ]]; then
    intersection_output="${og_id}.orthogroup_extraction.intersected.tmp.fasta"
  fi
  # Select once and preserve the original IQ-TREE support on the companion tree.
  nwkit subtree --infile "${subtree_input}" --smallest yes --leaves "${comma_separated_genes}" \
    --orthogroup yes --dup-conf-score-threshold 0 \
    --outfile "${og_id}.orthogroup_extraction.rooted.tmp.nwk" \
    --infile2 "${file_og_iqtree_tree}" \
    --tree-out "${og_id}.orthogroup_extraction.tmp.nwk" \
    --seqin "${file_og_trimmed_aln_analysis}" --seqout "${intersection_output}" || exit $?

  if [[ "${input_sequence_mode}" == cds ]]; then
    cdskit hammer --nail 4 --codon_table "${genetic_code}" --seq_file "${intersection_output}" \
      --out_file "${og_id}.orthogroup_extraction.out.fa.gz" || exit $?
    rm -f -- "${intersection_output}"
  fi
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    # Leave the previous extraction intact if NWKIT read a changed seed set.
    current_blast_sha256=-
    if [[ -e "${file_og_query_blast}" ]]; then
      current_blast_sha256=$(gg_runtime_file_sha256 "${file_og_query_blast}") || exit 1
    fi
    if [[ "$(gg_runtime_file_sha256 "${file_query_gene}")" != "${seed_query_sha256}" ||
          "${current_blast_sha256}" != "${seed_blast_sha256}" ]]; then
      echo "Query or BLAST input changed during orthogroup extraction. Retry the family." >&2
      exit 1
    fi
    if [[ "${tree_rooting_method}" == reconciliation ]]; then verify_aioi_root_candidates || exit 1; fi
    extracted_ml=$(gg_runtime_file_sha256 "${og_id}.orthogroup_extraction.tmp.nwk") || exit 1
    extracted_root=$(gg_runtime_file_sha256 "${og_id}.orthogroup_extraction.rooted.tmp.nwk") || exit 1
    extracted_aln=$(gg_runtime_file_sha256 "${og_id}.orthogroup_extraction.out.fa.gz") || exit 1
    aioi_extraction_checks+=(--expect "extracted_unrooted_tree=${extracted_ml}" --expect "extracted_rooted_tree=${extracted_root}"
      --expect "extracted_fasta=${extracted_aln}")
  fi
  mv_out_bundle "${og_id}.orthogroup_extraction.out.fa.gz" "${file_og_orthogroup_extraction_fasta}" \
    "${og_id}.orthogroup_extraction.tmp.nwk" "${file_og_orthogroup_extraction_nwk}" \
    "${og_id}.orthogroup_extraction.rooted.tmp.nwk" "${file_og_orthogroup_extraction_rooted_nwk}" || exit $?
  if [[ "${reconciliation_backend:-generax}" != aioi ]]; then
    gg_artifact_record "${orthogroup_extraction_provenance_args[@]}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ "${reconciliation_backend:-generax}" == aioi && ${run_orthogroup_extraction_original} == 1 ]]; then
  extracted_digests=$(python "${gg_support_dir}/gg_aioi.py" tree-stage --publish "${orthogroup_extraction_needs_update}" \
    --expect "trimmed_alignment=${aioi_alignment_source_sha256}" --expect "unrooted_tree=${aioi_ml_sha256}" \
    --expect "rooted_tree=${aioi_rooted_sha256}" "${aioi_extraction_checks[@]}" \
    --take extracted_unrooted_tree extracted_rooted_tree extracted_fasta "${aioi_seed_inputs[@]}" \
    --contract "${orthogroup_extraction_provenance_args[@]}") || exit $?
  read -r aioi_ml_sha256 aioi_rooted_sha256 extracted_aln aioi_query_sha256 aioi_blast_sha256 <<< "${extracted_digests}"
  capture_aioi_alignment_source "${file_og_orthogroup_extraction_fasta}" || exit $?
  if [[ "${extracted_aln}" != "${aioi_alignment_source_sha256}" ]]; then
    echo "Extracted alignment changed before aioi." >&2
    exit 1
  fi
fi
if [[ ${run_orthogroup_extraction_original} -eq 1 && -s "${file_og_orthogroup_extraction_nwk}" && -s "${file_og_orthogroup_extraction_rooted_nwk}" && -s "${file_og_orthogroup_extraction_fasta}" ]]; then
  set_analysis_file unrooted_tree "${file_og_orthogroup_extraction_nwk}"
  set_analysis_file rooted_tree "${file_og_orthogroup_extraction_rooted_nwk}"
  set_analysis_file trimmed_aln "${file_og_orthogroup_extraction_fasta}"
fi

task="GeneRax"
# RADTE and ancestral reconstruction also use these IQ-TREE settings.
# Orthogroup extraction can replace both the tree and its alignment.
if [[ "${iqtree_start_alignment:-}" != "${file_og_trimmed_aln_analysis}" ]]; then
  iqtree_start_model=""
fi
iqtree_followup_args=(-T AUTO --threads-max "${GG_TASK_CPUS}")
iqtree_followup_contract=()
if [[ "${iqtree_followup_threads:-auto}" != auto ]]; then
  if [[ ! "${iqtree_followup_threads}" =~ ^[1-9][0-9]*$ || ${iqtree_followup_threads} -gt ${GG_TASK_CPUS} ]]; then
    echo "iqtree_followup_threads must be auto or a positive integer up to GG_TASK_CPUS (${GG_TASK_CPUS})." >&2
    exit 1
  fi
  iqtree_followup_args=(-T "${iqtree_followup_threads}")
  iqtree_followup_contract=(--parameter "followup_threads=${iqtree_followup_threads}")
fi
generax_ufboot_needs_update=0
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  task="aioi DTLX"
  gg_step_start "${task}"
  run_aioi_family || exit $?
else
generax_starting_tree="${file_og_unrooted_tree_analysis}"
generax_rooting_mode="mad"
generax_rooting_args=(--mad-rooting)
if [[ "${tree_rooting_method}" == "reconciliation" ]]; then
  generax_starting_tree="${file_og_rooted_tree}"
  if [[ ${run_orthogroup_extraction_original} -eq 1 && -s "${file_og_orthogroup_extraction_rooted_nwk}" ]]; then
    generax_starting_tree="${file_og_orthogroup_extraction_rooted_nwk}"
  fi
  generax_rooting_mode="enforced_reconciliation"
  generax_rooting_args=(--enforce-gene-tree-root)
fi
disable_if_no_input_file "run_generax" "${file_og_trimmed_aln_analysis}" "${generax_starting_tree}" "${species_tree_pruned}"
generax_needs_update=0
generax_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.generax.json"
  --step "generax"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --input "starting_tree=${generax_starting_tree}"
  --input "species_tree=${species_tree_pruned}"
  --parameter "species_tree_serializer=${gene_nwkit_identity}"
  --output "generax_nwk=${file_og_generax_nwk}"
  --output "generax_xml=${file_og_generax_xml}"
  --output "generax_nhx=${file_og_generax_nhx}"
  --parameter "model=${gene_tree_model}"
  --parameter "reconciliation_model=${generax_rec_model}"
  --parameter "rooting_mode=${generax_rooting_mode}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "species_tree_format=plain_rooted_newick"
)
# Numeric parameters in the GeneRax family file would fix the model.
# Export its own estimates only when requested as the RADTE starting point.
generax_model_file=""
if [[ -n "${tree_fit_model:-}" &&
      ( "${radte_initial_model:-auto}" == generax || -s "${file_og_generax_nhx}.model" ) ]]; then
  generax_model_file="${file_og_generax_nhx}.model"
  generax_provenance_args+=(--output "fitted_model=${generax_model_file}")
fi
gg_artifact_prepare_stage generax_needs_update run_generax "${generax_provenance_args[@]}" || exit $?
if [[ ${generax_needs_update} -eq 1 && ${run_generax} -eq 1 ]]; then
  if [[ -n "${generax_model_file}" ]]; then
    python "${gg_support_dir}/sequence_model_start.py" --check-runtime || exit $?
  fi
  generax_input_fasta_type="codon"
  if [[ "${input_sequence_mode}" == "protein" ]]; then
    generax_input_fasta_type="protein"
  fi
  if ! python "${gg_support_dir}/fasta_sequence_contract.py" \
    --input "${file_og_trimmed_aln_analysis}" \
    --expected "${generax_input_fasta_type}"; then
    echo "GeneRax input contract failed before launching GeneRax."
    exit 1
  fi
  gg_step_start "${task}"

  python -m nwkit.tool_trees generax-species \
    --input "${species_tree_pruned}" \
    --output generax_input_species_tree.nwk

  prepare_gene_tree_alignment || exit $?

  nwkit drop --target intnode --support yes --name yes \
    --infile "${generax_starting_tree}" \
    --outfile generax_input_gene_tree.nwk

  #avoid multifurcating tree
  R -q -e "library(ape); t=read.tree(\"generax_input_gene_tree.nwk\"); t=multi2di(t,random=FALSE); write.tree(t, \"generax_input_gene_tree_bi.nwk\")"

  generate_generax_mapfile() {
    # https://github.com/BenoitMorel/GeneRax/wiki/Gene-to-species-mapping
    local gene_name species
    awk '/^>/ {print substr($0, 2)}' "$1" |
      while IFS= read -r gene_name; do
        gg_species_name_from_path "${gene_name}" species || return $?
        printf '%s\t%s\n' "${gene_name}" "${species}" || return $?
      done > generax_map.txt
  }
  generate_generax_mapfile generax_input_alignment.fas || exit $?

  if [[ "${gene_tree_model}" == GTR+F+* ]]; then
    echo "Warning: GeneRax 2.1.3 can abort on ${gene_tree_model}. Use gene_tree_model=${gene_tree_model/GTR+F+/GTR+} for its default frequency fit." >&2
  fi
  printf '%s\n' \
    '[FAMILIES]' \
    '- family_1' \
    'starting_gene_tree = generax_input_gene_tree_bi.nwk' \
    'alignment = generax_input_alignment.fas' \
    'mapping = generax_map.txt' \
    "subst_model = ${gene_tree_model}" \
    > generax_families.txt

  # GeneRax runs within one scheduler task; ignore host Grid Engine discovery and use local launch inside containers.
  mpiexec_args=(mpiexec -oversubscribe -np "${GG_TASK_CPUS}")
  mpi_env_args=(env OMPI_MCA_ras=^gridengine OMPI_MCA_plm=isolated OMPI_MCA_plm_rsh_agent=/bin/false OMPI_MCA_btl=^openib)
  if [[ "$(id -u)" -eq 0 ]]; then
    mpiexec_args+=(--allow-run-as-root)
  fi
  "${mpi_env_args[@]}" "${mpiexec_args[@]}" generax \
    --species-tree generax_input_species_tree.nwk \
    --families generax_families.txt \
    --strategy "SPR" \
    --rec-model "${generax_rec_model}" \
    --prefix "generax_${og_id}" \
    --per-family-rates \
    --skip-family-filtering \
    "${generax_rooting_args[@]}" \
    --seed 12345 < /dev/null

  echo "GeneRax exit code = $?"

  generax_out_sptree="./generax_${og_id}/species_trees/starting_species_tree.newick" # generax v2.0
  if [[ -s "${generax_out_sptree}" ]]; then
    lock_file="${species_tree_generax}.lock"
    (
      if ! gg_shared_lock_acquire "${lock_file}" "GeneRax species tree copy"; then
        exit 1
      fi
      gg_shared_lock_start_heartbeat "${lock_file}"
      heartbeat_pid=${GG_SHARED_LOCK_HEARTBEAT_PID:-}
      cleanup_generax_tree_lock() {
        gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
        gg_shared_lock_release "${lock_file}"
      }
      trap cleanup_generax_tree_lock EXIT
      artifact_legacy_policy=rebuild
      generax_species_needs_update=0
      generax_species_provenance_args=(
        --manifest "${species_tree_generax}.provenance.json"
        --step "generax_species_tree"
        --family-id "shared_species_tree"
        --logical-root "${dir_output_active}"
        --workspace-root "${gg_workspace_dir}"
        --input "source_tree=${species_tree_pruned}"
        --output "generax_species_tree=${species_tree_generax}"
        --parameter "format=generax_v2"
      )
      gg_artifact_set_needs_update generax_species_needs_update "${generax_species_provenance_args[@]}" || exit $?
      if [[ ${generax_species_needs_update} -eq 1 ]]; then
        echo "copying GeneRax output species tree for the current source tree."
        cp_out "${generax_out_sptree}" "${species_tree_generax}"
        gg_artifact_record "${generax_species_provenance_args[@]}" || exit $?
      fi
    ) || exit 1
  else
    echo "GeneRax output species tree was not found: ${generax_out_sptree}" >&2
    exit 1
  fi
  echo "copying GeneRax output gene tree."
  reconciled_base="./generax_${og_id}/reconciliations/family_1_reconciliated"
  reconciled_xml="${reconciled_base}.xml"
  reconciled_nhx="${reconciled_base}.nhx"
  if [[ -e "${reconciled_nhx}" ]]; then
    echo "GeneRax outfile was found. Copying."
    nwkit nhx2nwk --infile "${reconciled_nhx}" --outfile "${og_id}.generax.tmp.nwk"
    mv_out "${og_id}.generax.tmp.nwk" "${file_og_generax_nwk}"
    cp_out "${reconciled_xml}" "${file_og_generax_xml}"
    cp_out "${reconciled_nhx}" "${file_og_generax_nhx}"
  else
    echo "GeneRax outfile was not found. Exiting."
    exit 1
  fi
  if [[ -n "${generax_model_file}" ]]; then
    python "${gg_support_dir}/sequence_model_start.py" --model "${tree_fit_model}" generax "generax_${og_id}" > generax-start.model || exit $?
    cp_out generax-start.model "${generax_model_file}" || exit $?
  fi
  gg_artifact_record "${generax_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Unconstrained IQ-TREE UFBOOT mapped onto GeneRax topology"
generax_ufboot_provenance_args=(
  "${iqtree_followup_contract[@]}"
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.generax_ufboot.json"
  --step "generax_ufboot"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "generax_tree=${file_og_generax_nwk}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --output "ufboot_tree=${file_og_iqtree_generax_ufboot}"
  --parameter "model=${gene_tree_model}"
  --parameter "input_sequence_mode=${input_sequence_mode}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "ufboot=1000"
  --parameter "bnni=yes"
  --parameter "bootstrap_topology_search=unconstrained"
  --parameter "bootstrap_identical_sequences=keep"
  --parameter "support_mapping_target=generax_topology"
  --parameter "support_mapping_target_rooting=unrooted"
  --parameter "seed=12345"
)
ufboot_model_args=(-m "${gene_tree_model}")
if [[ "${iqtree_ufboot_reuse_model:-1}" == 1 && -n "${iqtree_start_model:-}" ]]; then
  ufboot_model_args=(-m "${iqtree_start_model}" -optfromgiven)
  generax_ufboot_provenance_args+=(--parameter "optfromgiven=${iqtree_start_model}")
fi
if [[ ${run_generax} -eq 1 ]]; then
  if [[ ! -s "${file_og_generax_nwk}" ]]; then
    echo "Skipped: ${task}. Missing GeneRax output tree: ${file_og_generax_nwk}"
  elif [[ ! -s "${file_og_trimmed_aln_analysis}" ]]; then
    echo "Skipped: ${task}. Missing alignment: ${file_og_trimmed_aln_analysis}"
  else
    gg_artifact_prepare_stage generax_ufboot_needs_update run_generax "${generax_ufboot_provenance_args[@]}" || exit $?
  fi
  if [[ ${generax_ufboot_needs_update} -eq 1 && ${run_generax} -eq 1 ]]; then
    gg_step_start "${task}"
    num_seq=$(gg_count_fasta_records "${file_og_trimmed_aln_analysis}")
    if [[ ${num_seq} -lt 4 ]]; then
      echo "UFBOOT requires >=4 sequences. Using the GeneRax topology without bootstrap support."
      nwkit drop --target intnode --support yes --name yes \
        --infile "${file_og_generax_nwk}" \
        --outfile "${og_id}.generax_ufboot.target.nwk"
      mv_out "${og_id}.generax_ufboot.target.nwk" "${file_og_iqtree_generax_ufboot}"
    else
      prepare_gene_tree_alignment || exit $?

      python -m nwkit.tool_trees ufboot-target \
        --input "${file_og_generax_nwk}" \
        --output "${og_id}.generax_ufboot.target.nwk"

      # Support mapping requires the bootstrap trees and GeneRax target to have
      # identical tip sets.  Keep identical sequences in every replicate.
      other_iqtree_params=(--ufboot 1000 --bnni --boot-trees --keep-ident)
      if [[ ${num_seq} -gt ${iqtree_fast_mode_gt} ]]; then
        echo "Skipping IQ-TREE --fast because this stage must generate UFBoot replicate trees."
      fi

      build_iqtree_mem_args
      iqtree \
        -s generax_input_alignment.fas \
        "${ufboot_model_args[@]}" \
        "${iqtree_followup_args[@]}" \
        --prefix "${og_id}.generax_ufboot.unconstrained" \
        "${IQTREE_MEM_ARGS[@]}" \
        --seed 12345 \
        --redo \
        "${other_iqtree_params[@]}"

      if [[ ! -s "${og_id}.generax_ufboot.unconstrained.ufboot" ]]; then
        echo "Unconstrained IQ-TREE UFBOOT failed to generate bootstrap replicate trees."
        exit 1
      fi

      # IQ-TREE's support-mapping mode counts the unconstrained bootstrap
      # bipartitions on the supplied GeneRax target.  The target topology is
      # not used to constrain any bootstrap replicate.
      iqtree \
        -t "${og_id}.generax_ufboot.unconstrained.ufboot" \
        --support "${og_id}.generax_ufboot.target.nwk" \
        --prefix "${og_id}.generax_ufboot.mapped" \
        --redo

      if [[ -s "${og_id}.generax_ufboot.mapped.suptree" ]]; then
        cp_out "${og_id}.generax_ufboot.mapped.suptree" "${file_og_iqtree_generax_ufboot}"
      else
        echo "IQ-TREE failed to map UFBoot split frequencies onto the GeneRax topology."
        exit 1
      fi
      rm -f -- "${og_id}.generax_ufboot.target.nwk"
    fi
    gg_artifact_record "${generax_ufboot_provenance_args[@]}"
  else
    gg_step_skip "${task}"
  fi
else
  gg_step_skip "${task}"
fi
if [[ ${statistics_reuse_generax} -eq 1 && ! -s "${file_og_generax_nhx}" ]]; then
  echo "Statistics-only resume requires the existing GeneRax rooted tree: ${file_og_generax_nhx}" >&2
  exit 1
fi
if { [[ ${run_generax} -eq 1 ]] || [[ ${statistics_reuse_generax} -eq 1 ]]; } && [[ -s "${file_og_generax_nhx}" ]]; then
  # GeneRax may change both topology and root.  All post-reconciliation branch
  # tables must therefore use its rooted topology, rather than the earlier
  # orthogroup-extraction/rooting result.
  set_analysis_file rooted_tree "${file_og_generax_nhx}"
fi
if { [[ ${run_generax} -eq 1 ]] || [[ ${statistics_reuse_generax} -eq 1 ]]; } && [[ -s "${file_og_iqtree_generax_ufboot}" ]]; then
  set_analysis_file unrooted_tree "${file_og_iqtree_generax_ufboot}"
fi
fi

# LCA event IDs and the producer digest refer to this exact tree. Later
# expression pruning may change the analysis tree even when all tips remain.
lca_input_rooted_tree="${file_og_rooted_tree_analysis}"
task="NWKIT reconciliation"
disable_if_no_input_file "run_reconciliation" "${lca_input_rooted_tree}" "${species_tree_pruned}"
reconciliation_needs_update=0
reconciliation_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.reconciliation.json"
  --step "reconciliation"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "rooted_tree=${lca_input_rooted_tree}"
  --input "species_tree=${species_tree_pruned}"
  --output "reconciliation=${file_og_reconciliation}"
  --parameter "engine=nwkit-lca-losses-v2-species-edges"
  --parameter "nwkit_identity=${gene_nwkit_identity}"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
)
if [[ -n "${species_label_map_tsv}" ]]; then
  reconciliation_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
gg_artifact_prepare_stage reconciliation_needs_update run_reconciliation "${reconciliation_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${reconciliation_needs_update}" run_reconciliation
if [[ ${reconciliation_needs_update} -eq 1 && ${run_reconciliation} -eq 1 ]]; then
  gg_step_start "${task}"
  reconciliation_args=(--infile "${lca_input_rooted_tree}" --species-tree "${species_tree_pruned}"
    --event-source lca --unmatched error --tree-id "${og_id}" --species-parser "${species_label_parser}"
    --outfile "${og_id}.reconciliation.tsv")
  if [[ -n "${species_label_regex}" ]]; then
    reconciliation_args+=(--species-regex "${species_label_regex}")
  fi
  if [[ -n "${species_label_map_tsv}" ]]; then
    reconciliation_args+=(--species-map-tsv "${species_label_map_tsv}")
  fi
  nwkit reconcile "${reconciliation_args[@]}" || exit $?
  mv_out "${og_id}.reconciliation.tsv" "${file_og_reconciliation}"
  gg_artifact_record "${reconciliation_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Duplication-origin evidence"
case "${run_wgd_ssd_classification}" in
  0|1) ;;
  *) echo "run_wgd_ssd_classification must be 0 or 1" >&2; exit 2 ;;
esac
case "${wgd_mul_diagnostics:-0}" in
  0|1) ;;
  *) echo "wgd_mul_diagnostics must be 0 or 1" >&2; exit 2 ;;
esac
if [[ ${wgd_mul_diagnostics:-0} -eq 1 && ${run_wgd_ssd_classification} -ne 1 ]]; then
  echo "wgd_mul_diagnostics requires run_wgd_ssd_classification=1" >&2
  exit 2
fi
if [[ ${run_wgd_ssd_classification} -eq 1 ]]; then
  case "${wgd_native_tree_likelihood:-0}" in
    0|1) ;;
    *) echo "wgd_native_tree_likelihood must be 0 or 1" >&2; exit 2 ;;
  esac
  [[ -n "${wgd_evidence_dir}" ]] || wgd_evidence_dir="${gg_workspace_output_dir}/genome_evolution/wgd_ssd"
  if [[ "${wgd_evidence_dir}" != /* ]]; then wgd_evidence_dir="${gg_workspace_dir}/${wgd_evidence_dir}"; fi
  wgd_ssd_needs_update=0
  wgd_ssd_provenance_args=(
    --manifest "${dir_output_active}/artifact_provenance/${og_id}.wgd_ssd.json"
    --step wgd_ssd_classification --family-id "${og_id}"
    --logical-root "${dir_output_active}" --workspace-root "${gg_workspace_dir}"
    --input "rooted_tree=${file_og_rooted_tree_analysis}" --input "full_species_tree=${species_tree}"
    --input "genome_evidence=${wgd_evidence_dir}" --input "implementation=${gg_support_dir}/wgd_ssd.py"
    --input "evidence_rules=${gg_support_dir}/wgd_evidence.py"
    --input "cross_node_evidence=${gg_support_dir}/wgd_cross_node.py"
    --output "classification=${file_og_wgd_ssd}"
    --parameter "species_parser=${species_label_parser}" --parameter "species_regex=${species_label_regex}"
    --parameter "proximal_distance=${wgd_proximal_distance}" --parameter "nwkit_identity=${gene_nwkit_identity}"
    --parameter "native_tree_likelihood=${wgd_native_tree_likelihood:-0}"
  )
  if [[ -n "${species_label_map_tsv}" ]]; then
    wgd_ssd_provenance_args+=(--input "species_map=${species_label_map_tsv}")
  fi
  if [[ ${wgd_mul_diagnostics:-0} -eq 1 ]]; then
    wgd_ssd_provenance_args+=(
      --input "mul_diagnostics_implementation=${gg_support_dir}/wgd_mul_diagnostics.py"
      --parameter "mul_diagnostics=1" --parameter "mul_h1=${wgd_mul_h1:-}" --parameter "mul_h2=${wgd_mul_h2:-}"
      --parameter "mul_max_candidates=${wgd_mul_max_candidates:-10000}"
      --parameter "mul_max_state_pairs=${wgd_mul_max_state_pairs:-10000000}"
      --parameter "mul_max_maps=${wgd_mul_max_maps:-100000}"
    )
  fi
  gg_artifact_prepare_stage wgd_ssd_needs_update run_wgd_ssd_classification "${wgd_ssd_provenance_args[@]}" || exit $?
  if [[ ${wgd_ssd_needs_update} -eq 1 ]]; then
    gg_step_start "Duplication-origin evidence"
    wgd_work_dir=$(mktemp -d "${dir_tmp}/wgd_ssd.XXXXXX")
    wgd_classify_args=(--gene-tree "${file_og_rooted_tree_analysis}" --species-tree "${species_tree}"
      --evidence "${wgd_evidence_dir}" --family-id "${og_id}" --output "${wgd_work_dir}/${og_id}"
      --species-parser "${species_label_parser}" --proximal-distance "${wgd_proximal_distance}"
      --native-tree-likelihood "${wgd_native_tree_likelihood:-0}")
    if [[ ${wgd_mul_diagnostics:-0} -eq 1 ]]; then
      wgd_classify_args+=(--mul-diagnostics 1 --mul-h1 "${wgd_mul_h1:-}" --mul-h2 "${wgd_mul_h2:-}"
        --mul-max-candidates "${wgd_mul_max_candidates:-10000}"
        --mul-max-state-pairs "${wgd_mul_max_state_pairs:-10000000}" --mul-max-maps "${wgd_mul_max_maps:-100000}")
    fi
    if [[ -n "${species_label_regex}" ]]; then wgd_classify_args+=(--species-regex "${species_label_regex}"); fi
    if [[ -n "${species_label_map_tsv}" ]]; then wgd_classify_args+=(--species-map "${species_label_map_tsv}"); fi
    python "${gg_support_dir}/wgd_ssd.py" classify "${wgd_classify_args[@]}"
    (cd "${wgd_work_dir}" && python -m zipfile -c results.zip "./${og_id}") || exit $?
    python "${gg_support_dir}/atomic_zip_publish.py" \
      --source "${wgd_work_dir}/results.zip" \
      --destination "${file_og_wgd_ssd}" \
      --expected-prefix "${og_id}" --remove-source || exit $?
    gg_artifact_record "${wgd_ssd_provenance_args[@]}"
    if [[ ${delete_tmp_dir:-1} -eq 1 ]]; then rm -rf -- "${wgd_work_dir}"; fi
  else
    gg_step_skip "Duplication-origin evidence (current artifacts)"
  fi
fi

task="Species-tree-guided divergence time estimation"
disable_if_no_input_file "run_tree_dating" "${species_tree_pruned}" "${file_og_unrooted_tree_analysis}" "${file_og_trimmed_aln_analysis}"
tree_dating_needs_update=0
radte_sequence_engine="${radte_sequence_engine:-native}"
radte_iqtree_interface="${radte_iqtree_interface:-auto}"
radte_iqtree_worker="${radte_iqtree_worker:-}"
radte_iqtree_model="${radte_iqtree_model:-}"
radte_iqtree_identity="unused"
radte_iqtree_library_identity="unused"
if [[ "${radte_sequence_engine}" == "iqtree" && "${run_tree_dating}" -eq 1 ]]; then
  radte_iqtree_identity=$(iqtree3 --version 2>&1) || exit $?
  radte_iqtree_binary=$(command -v iqtree3) || exit $?
  radte_iqtree_digest=$(sha256sum "${radte_iqtree_binary}") || exit $?
  radte_iqtree_identity+=" ${radte_iqtree_digest%% *}"
  radte_iqtree_check_args=(check --interface "${radte_iqtree_interface}")
  if [[ -n "${radte_iqtree_worker}" ]]; then
    radte_iqtree_check_args+=(--worker "${radte_iqtree_worker}")
  fi
  radte_iqtree_library_identity=$(python -m nwkit.iqtree_library "${radte_iqtree_check_args[@]}") || exit $?
fi
# A complete model has homogeneous rates unless a site-rate suffix is present.
# Keep the old split options on their original four-category default.
radte_model_resolved="${radte_model:-auto}"
radte_model_interface=complete
radte_default_base=gy94
if [[ "${input_sequence_mode}" == "protein" ]]; then
  radte_default_base=lg
fi
if [[ -n "${radte_iqtree_model}" || -n "${radte_codon_frequencies}" ||
      -n "${radte_gamma_categories}" || -n "${radte_substitution_model}" ]]; then
  if [[ "${run_tree_dating}" -eq 1 ]]; then
    if [[ "${radte_model_resolved}" != auto ]]; then
      echo "Do not combine radte_model with deprecated radte_substitution_model, radte_iqtree_model, radte_codon_frequencies or radte_gamma_categories." >&2
      exit 1
    fi
    echo "Deprecation warning: use radte_model with a complete model string instead of separate RADTE model settings." >&2
  fi
  radte_model_interface=legacy
elif [[ "${radte_model_resolved}" == auto && "${radte_sequence_engine}" == iqtree &&
        -n "${radte_kappa}${radte_omega}${radte_gamma_shape}" ]]; then
  # Preserve the IQ-TREE adapter's translation of fixed numerical parameters.
  radte_model_interface=legacy
fi
if [[ "${radte_model_interface}" == legacy ]]; then
  radte_model_resolved="${radte_substitution_model:-auto}"
  if [[ "${radte_model_resolved}" == auto ]]; then
    radte_model_resolved="${radte_default_base}"
  fi
elif [[ "${radte_model_resolved}" == auto ]]; then
  if [[ -n "${radte_kappa}${radte_omega}" && "${input_sequence_mode}" == cds ]]; then
    radte_model_resolved="GY+F3X4+G4"
  elif [[ -n "${radte_gamma_shape}" && ! "${gene_tree_model}" =~ \+G[0-9]+$ ]]; then
    # Preserve the old fixed-shape configuration with a FreeRate tree default.
    radte_model_resolved="GY+F3X4+G4"
    if [[ "${input_sequence_mode}" == protein ]]; then radte_model_resolved="LG+G4"; fi
  elif [[ "${input_sequence_mode}:${gene_tree_model^^}" =~ ^(cds:(GTR|HKY|JC|JC69|F81)|protein:(LG|POISSON))(\+|$) ]]; then
    radte_model_resolved="${gene_tree_model}"
  else
    # RADTE reads the original alignment, even when IQ-TREE translated CDS.
    radte_model_resolved="${gene_tree_default}"
    if [[ "${run_tree_dating}" -eq 1 ]]; then
      echo "gene_tree_model=${gene_tree_model} is not shared for ${input_sequence_mode} dating. Using radte_model=${radte_model_resolved}." >&2
    fi
  fi
fi
radte_start_model=""
radte_start_source="${radte_initial_model:-auto}"
radte_can_initialize=0
radte_fit_model="${radte_model_resolved^^}"
if [[ "${radte_sequence_engine}" == native && "${radte_model_interface}" == complete &&
      -z "${radte_gamma_shape}" && -n "${tree_fit_model}" &&
      "${radte_fit_model/GTR+F+/GTR+}" == "${tree_fit_model/GTR+F+/GTR+}" ]]; then
  radte_can_initialize=1
fi
if [[ "${radte_start_source}" == auto ]]; then
  radte_start_source=none
  if [[ ${radte_can_initialize} -eq 1 && -n "${iqtree_start_model:-}" ]]; then
    radte_start_source=iqtree
  fi
fi
case "${radte_start_source}" in
  none) ;;
  iqtree) radte_start_model="${iqtree_start_model:-}" ;;
  generax)
    if [[ ${run_generax} -eq 1 && -s "${generax_model_file:-}" ]]; then
      radte_start_model=$(<"${generax_model_file}")
    fi ;;
  *) echo "radte_initial_model must be auto, none, iqtree or generax." >&2; exit 1 ;;
esac
radte_nwkit_identity="unavailable"
if command -v nwkit >/dev/null 2>&1; then
  radte_nwkit_identity=$(nwkit --version 2>&1) || exit $?
fi
if [[ -s /opt/pg/logs/source_revisions.tsv ]]; then
  radte_nwkit_identity+=" $(awk -F '\t' '$1 == "nwkit" {print $2; exit}' /opt/pg/logs/source_revisions.tsv)"
fi
radte_bundle_suffixes=(dated.nwk nodes.tsv species.tsv events.tsv shared-ages.tsv age-samples.tsv conditional-intervals.tsv uncertainty-components.tsv likelihood.json mcmctree-trace.tsv manifest.json pdf)
tree_dating_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.tree_dating.json"
  --step "tree_dating"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "species_tree=${species_tree_pruned}"
  --input "alignment=${file_og_trimmed_aln_analysis}"
  --input "unrooted_tree=${file_og_unrooted_tree_analysis}"
  --output "dated_tree=${file_og_dated_tree}"
  --output "dating_log=${file_og_dated_tree_log}"
  --parameter "engine=nwkit-${radte_sequence_engine}-sequence-v1"
  --parameter "iqtree_model=${radte_iqtree_model}"
  --parameter "iqtree_identity=${radte_iqtree_identity}"
  --parameter "iqtree_interface=${radte_iqtree_interface}"
  --parameter "iqtree_library_identity=${radte_iqtree_library_identity}"
  --parameter "nwkit_identity=${radte_nwkit_identity}"
  --parameter "generax_enabled=${run_generax}"
  --parameter "max_age=${radte_max_age}"
  --parameter "model_interface=${radte_model_interface}"
  --parameter "substitution_model=${radte_model_resolved}"
  --parameter "codon_frequencies=${radte_codon_frequencies}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "kappa=${radte_kappa}"
  --parameter "omega=${radte_omega}"
  --parameter "gamma_shape=${radte_gamma_shape}"
  --parameter "gamma_categories=${radte_gamma_categories}"
  --parameter "inference=${radte_inference}"
  --parameter "likelihood=${radte_likelihood}"
  --parameter "uncertainty=${radte_uncertainty}"
  --parameter "interval_level=${radte_interval_level}"
  --parameter "rate_sd=${radte_rate_sd}"
  --parameter "maxiter=${radte_maxiter}"
  --parameter "seed=${radte_seed}"
  --parameter "species_age_policy=fixed-external-intervals-display-only"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
)
if [[ -n "${radte_start_model}" ]]; then
  tree_dating_provenance_args+=(--parameter "initial_model_source=${radte_start_source}" --parameter "initial_model=${radte_start_model}")
fi
for radte_suffix in "${radte_bundle_suffixes[@]}"; do
  tree_dating_provenance_args+=(--output "native_${radte_suffix}=${file_og_radte_prefix}.${radte_suffix}")
done
if [[ ${run_generax} -eq 1 ]]; then
  tree_dating_provenance_args+=(
    --input "generax_species_tree=${species_tree_generax}"
    --input "generax_nhx=${file_og_generax_nhx}"
  )
else
  tree_dating_provenance_args+=(--input "reconciliation=${file_og_reconciliation}"
    --input "rooted_gene_tree=${file_og_rooted_tree_analysis}")
fi
if [[ -n "${species_label_map_tsv}" ]]; then
  tree_dating_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
# All families sharing this pruned species tree can use the same projected
# intervals. Check the shared inputs before locking, then recheck as writer.
radte_species_intervals_current() {
  local pending=1
  gg_artifact_set_needs_update pending --dry-run "$@" && [[ ${pending} -eq 0 ]]
}

prepare_radte_species_intervals() {
  local source=$1 output=$2 needs_update=0
  local artifact_legacy_policy=rebuild artifact_stale_policy=rebuild
  local args=(
    --manifest "${output}.provenance.json"
    --step "radte_species_intervals" --family-id "shared_species_tree"
    --logical-root "${dir_output_active}" --workspace-root "${gg_workspace_dir}"
    --input "interval_tree=${source}" --input "pruned_tree=${species_tree_pruned}"
    --output "intervals=${output}" --parameter "projection=retained-splits-v1"
  )
  if radte_species_intervals_current "${args[@]}"; then
    return 0
  fi
  (
    local lock_file="${output}.lock" status
    local GG_LOCK_POLL_SECONDS=${GG_LOCK_POLL_SECONDS:-1}
    gg_shared_lock_acquire "${lock_file}" "RADTE species intervals" \
      --ready radte_species_intervals_current "${args[@]}" || {
      status=$?
      if [[ ${status} -eq 3 ]]; then exit 0; fi
      exit "${status}"
    }
    trap 'gg_shared_lock_release "${lock_file}"' EXIT
    gg_artifact_set_needs_update needs_update "${args[@]}" || exit $?
    if [[ ${needs_update} -eq 1 ]]; then
      python "${gg_support_dir}/radte_species_intervals.py" \
        --source "${source}" --pruned "${species_tree_pruned}" --output "${output}" || exit $?
      gg_artifact_record "${args[@]}" || exit $?
    fi
  )
}

case "${radte_species_intervals_tsv}" in
  auto)
    radte_species_intervals_tsv=""
    # Use the same source order as gene-summary presence/absence plots.
    radte_shared_tree="${shared_species_tree_pruned:-${species_tree_pruned}}"
    radte_interval_tree="${radte_shared_tree%/*}/mcmctree_95CI.nhx"
    if [[ ! -s "${radte_interval_tree}" ]]; then
      radte_interval_tree="${dir_species_tree}/mcmctree_main/mcmctree_95CI.nhx"
    fi
    if [[ "${species_tree_basename}" == dated_species_tree && -s "${radte_interval_tree}" ]]; then
      radte_species_intervals_tsv="${radte_shared_tree%.nwk}.intervals.tsv"
      if [[ ${run_tree_dating} -eq 1 ]]; then
        prepare_radte_species_intervals "${radte_interval_tree}" "${radte_species_intervals_tsv}" || exit $?
      fi
    fi ;;
  none) radte_species_intervals_tsv="" ;;
esac
if [[ -n "${radte_species_intervals_tsv}" ]]; then
  tree_dating_provenance_args+=(--input "species_intervals=${radte_species_intervals_tsv}")
fi
if [[ -s "${file_species_genetic_code}" ]]; then
  tree_dating_provenance_args+=(--input "species_genetic_code=${file_species_genetic_code}")
fi
gg_artifact_prepare_stage tree_dating_needs_update run_tree_dating "${tree_dating_provenance_args[@]}" || exit $?
if [[ "${reconciliation_backend:-generax}" == aioi && ${tree_dating_needs_update} == 1 &&
      ( ${run_tree_dating} != 1 || ! -s "${file_og_reconciliation}" ) ]]; then
  echo "Unverified dating cannot be used with aioi. Enable run_tree_dating and run_reconciliation." >&2
  exit 1
fi
if [[ ${tree_dating_needs_update} -eq 1 && ${run_tree_dating} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ "${species_tree_basename}" != "dated_species_tree" ]]; then
    echo "Tree dating requires dated_species_tree.nwk with time branch lengths." >&2
    exit 1
  fi
  if [[ "${radte_start_source}" != none && ( -z "${radte_start_model}" || ${radte_can_initialize} -ne 1 ) ]]; then
    echo "radte_initial_model=${radte_start_source} requires a matching native GTR (CDS) or LG (protein) fit with estimated +Rk or +Gk on the current alignment." >&2
    exit 1
  fi
  radte_args=("--species-tree=${species_tree_pruned}")
  radte_workers=1
  if [[ "${radte_uncertainty}" == "bootstrap" ]]; then
    radte_workers=$(gg_resolve_bootstrap_workers radte_bootstrap_workers "${radte_bootstrap_workers:-1}") || exit $?
    if (( radte_workers > 1 )); then
      radte_args+=("--bootstrap-workers=${radte_workers}")
    fi
  fi
  if [[ ${run_generax} -eq 1 ]]; then
    radte_args+=("--reconciliation-species-tree=${species_tree_generax}")
    radte_args+=("--generax-nhx=${file_og_generax_nhx}")
  else
    radte_args+=("--gene-tree=${file_og_rooted_tree_analysis}")
    radte_args+=("--reconciliation=${file_og_reconciliation}")
  fi
  radte_args+=("--species-parser=${species_label_parser}")
  if [[ -n "${species_label_regex}" ]]; then
    radte_args+=("--species-regex=${species_label_regex}")
  fi
  if [[ -n "${species_label_map_tsv}" ]]; then
    radte_args+=("--species-map-tsv=${species_label_map_tsv}")
  fi
  if [[ -n "${radte_species_intervals_tsv}" ]]; then
    radte_args+=("--species-node-intervals-tsv=${radte_species_intervals_tsv}")
  fi
  for radte_option in kappa omega gamma_shape rate_sd codon_frequencies; do
    radte_variable="radte_${radte_option}"
    if [[ -n "${!radte_variable}" ]]; then
      radte_args+=("--${radte_option//_/-}=${!radte_variable}")
    fi
  done
  # Check the actual base, including IQ-TREE parameter braces and + modifiers.
  radte_base="${radte_iqtree_model:-${radte_model_resolved}}"
  radte_base="${radte_base%%+*}"
  radte_base="${radte_base%%\{*}"
  case "${radte_base,,}" in
    gy|gy94|mg|ecmk07|ecmrest)
      # Every species represented in this family must use the supported code.
      python - "${species_tree_pruned}" "${file_species_genetic_code}" "${genetic_code}" <<'PY'
import csv
import os
import sys
from nwkit.util import read_tree
species_path, code_path, default_code = sys.argv[1:]
codes = {}
if os.path.isfile(code_path):
    with open(code_path, encoding="utf-8") as handle:
        codes = {row["species"]: int(row["genetic_code"]) for row in csv.DictReader(handle, delimiter="\t")}
tree = read_tree(species_path, "auto", True)
unsupported = {str(n.name): codes.get(str(n.name), int(default_code)) for n in tree.leaves() if codes.get(str(n.name), int(default_code)) != 1}
if unsupported:
    raise ValueError(f"Native codon dating currently requires genetic code 1 for all family species: {unsupported}")
PY
      radte_args+=("--genetic-code=1")
      ;;
  esac
  radte_args+=("--sequence-engine=${radte_sequence_engine}")
  radte_threads=$(gg_resolve_bootstrap_workers radte_sequence_threads "${radte_sequence_threads:-auto}") || exit $?
  if (( radte_threads > GG_TASK_CPUS / radte_workers )); then
    radte_threads=$((GG_TASK_CPUS / radte_workers))
  fi
  if [[ "${radte_sequence_engine}" == "iqtree" ]]; then
    radte_args+=("--iqtree-threads=${radte_threads}" "--iqtree-interface=${radte_iqtree_interface}")
    if [[ -n "${radte_iqtree_worker}" ]]; then
      radte_args+=("--iqtree-worker=${radte_iqtree_worker}")
    fi
  else
    radte_args+=("--sequence-threads=${radte_threads}")
  fi
  if [[ "${radte_model_interface}" == complete ]]; then
    radte_args+=("--model=${radte_model_resolved}")
    if [[ -n "${radte_start_model}" ]]; then
      radte_args+=("--initial-model=${radte_start_model}")
    fi
  else
    radte_args+=("--substitution-model=${radte_model_resolved}")
    if [[ -n "${radte_iqtree_model}" ]]; then
      radte_args+=("--iqtree-model=${radte_iqtree_model}")
    else
      radte_args+=("--gamma-categories=${radte_gamma_categories:-4}")
    fi
  fi
  gg_run_with_bootstrap_threads "$((radte_workers * radte_threads))" nwkit radte \
    "${radte_args[@]}" \
    --backend native \
    --alignment "${file_og_trimmed_aln_analysis}" \
    --max-age "${radte_max_age}" \
    --inference "${radte_inference}" \
    --likelihood "${radte_likelihood}" \
    --uncertainty "${radte_uncertainty}" \
    --interval-level "${radte_interval_level}" \
    --maxiter "${radte_maxiter}" \
    --seed "${radte_seed}" \
    --out-prefix radte \
    --figure-out radte.pdf \
    2>&1 | tee radte.log

  # NWKIT validates the chronology and reports failed intervals explicitly.
  # Publish the complete result with the established downstream filenames.
  cp radte.dated.nwk radte.compat.nwk
  cp radte.manifest.json radte.compat.log.txt
  radte_publish_args=(radte.compat.nwk "${file_og_dated_tree}" radte.compat.log.txt "${file_og_dated_tree_log}")
  for radte_suffix in "${radte_bundle_suffixes[@]}"; do
    radte_publish_args+=("radte.${radte_suffix}" "${file_og_radte_prefix}.${radte_suffix}")
  done
  mv_out_bundle "${radte_publish_args[@]}" || exit $?
  gg_artifact_record "${tree_dating_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi
# shellcheck shell=bash
# Sourced by gg_gene_evolution_core.sh.

task="Expression matrix preparation"
disable_if_no_input_file "run_generate_expression_matrix" "${file_og_trimmed_aln_analysis}"
expression_needs_update=0
expression_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.expression_matrix.json"
  --step "expression_matrix"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --input "species_expression=${dir_sp_expression}"
  --optional-output "expression_matrix=${file_og_expression}"
  --parameter "expression_value_type=${exp_value_type}"
)
gg_artifact_prepare_stage expression_needs_update run_generate_expression_matrix "${expression_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${expression_needs_update}" run_generate_expression_matrix
if [[ ${expression_needs_update} -eq 1 && ${run_generate_expression_matrix} -eq 1 ]]; then
  gg_step_start "${task}"
  rm -f -- "${file_og_expression}" expression_matrix.tsv

  python "${gg_support_dir}/get_trait_matrix.py" \
    --dir_trait "${dir_sp_expression}" \
    --table-cache "${gg_workspace_dir}/.gg_cache/trait_tables" \
    --seqfile "${file_og_trimmed_aln_analysis}" \
    --ncpu "${GG_TASK_CPUS}" \
    --outfile expression_matrix.tsv
  if [[ -s expression_matrix.tsv ]]; then
    mv_out expression_matrix.tsv "${file_og_expression}"
  fi
  gg_artifact_record "${expression_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Promoter fasta generation"
disable_if_no_input_file "run_extract_promoter_fasta" "${file_og_gff_info}"
promoter_fasta_needs_update=0
promoter_fasta_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.promoter_fasta.json"
  --step "promoter_fasta"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "gff_info=${file_og_gff_info}"
  --input "species_genome=${dir_sp_genome}"
  --output "promoter_fasta=${file_og_promoter_fasta}"
  --parameter "promoter_bp=${promoter_bp}"
)
gg_artifact_prepare_stage promoter_fasta_needs_update run_extract_promoter_fasta "${promoter_fasta_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${promoter_fasta_needs_update}" run_extract_promoter_fasta
if [[ ${promoter_fasta_needs_update} -eq 1 && ${run_extract_promoter_fasta} -eq 1 ]]; then
  gg_step_start "${task}"

  promoter_prefix="${og_id}.promoter"
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    promoter_prefix=$(mktemp -d ./aioi.promoter.XXXXXXXX) || exit 1
    promoter_prefix="${promoter_prefix}/promoter"
  fi
  python "${gg_support_dir}/get_promoter_fasta.py" \
    --dir_genome "${dir_sp_genome}" \
    --geneinfo_tsv "${file_og_gff_info}" \
    --seqkit_exe "seqkit" \
    --outfile "${promoter_prefix}.tmp.fasta" \
    --promoter_bp "${promoter_bp}" \
    --ncpu "${GG_TASK_CPUS}"
  if [[ -s "${promoter_prefix}.tmp.fasta" ]]; then
    seqkit seq --threads "${GG_TASK_CPUS}" "${promoter_prefix}.tmp.fasta" --out-file "${promoter_prefix}.out.fa.gz"
    mv_out "${promoter_prefix}.out.fa.gz" "${file_og_promoter_fasta}" || exit $?
    rm -f -- "${promoter_prefix}.tmp.fasta"
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then rmdir -- "${promoter_prefix%/*}"; fi
  elif [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    echo "No promoters extracted for aioi family ${og_id}. Check genome labels and upstream sequence availability." >&2
    exit 1
  fi
  gg_artifact_record "${promoter_fasta_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="fimo"
jaspar_path=""
fimo_manifest="${dir_output_active}/artifact_provenance/${og_id}.fimo.json"
if [[ ${run_fimo} -eq 1 || -s "${file_og_fimo}" || -s "${fimo_manifest}" ]]; then
  if ! jaspar_path=$(ensure_jaspar_file "${gg_workspace_dir}" "${jaspar_file}") || [[ -z "${jaspar_path}" ]]; then
    echo "Failed to prepare JASPAR motif file (${jaspar_file}). Exiting."
    exit 1
  fi
fi
disable_if_no_input_file "run_fimo" "${file_og_promoter_fasta}" "${jaspar_path}"
fimo_needs_update=0
fimo_provenance_args=(
  --manifest "${fimo_manifest}"
  --step "fimo"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "promoter_fasta=${file_og_promoter_fasta}"
  --input "jaspar=${jaspar_path}"
  --output "fimo=${file_og_fimo}"
  --parameter "jaspar_selector=${jaspar_file}"
)
gg_artifact_prepare_stage fimo_needs_update run_fimo "${fimo_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${fimo_needs_update}" run_fimo
if [[ ${fimo_needs_update} -eq 1 && ${run_fimo} -eq 1 ]]; then
  gg_step_start "${task}"
  seqkit seq --threads "${GG_TASK_CPUS}" "${file_og_promoter_fasta}" --out-file "${og_id}.fimo.input.fasta"

  fimo_dir=fimo_out
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    fimo_dir=$(mktemp -d ./aioi.fimo.XXXXXXXX) || exit 1
  fi
  fimo \
    --oc "${fimo_dir}" \
    "${jaspar_path}" \
    "${og_id}.fimo.input.fasta"
  rm -f -- "${og_id}.fimo.input.fasta"

  fimo_result_table=""
  if [[ -s "${fimo_dir}/fimo.tsv" ]]; then
    fimo_result_table="${fimo_dir}/fimo.tsv"
  elif [[ -s "${fimo_dir}/fimo.txt" ]]; then
    fimo_result_table="${fimo_dir}/fimo.txt"
  fi

  if [[ -n "${fimo_result_table}" ]]; then
    mv_out "${fimo_result_table}" "${file_og_fimo}"
    rm -rf -- "${fimo_dir}"
  elif [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    echo "Missing FIMO results for aioi family ${og_id}. See ${fimo_dir}." >&2
    exit 1
  else
    echo "FIMO result table was not detected (expected fimo.tsv or fimo.txt). Keeping fimo_out for inspection."
  fi
  gg_artifact_record "${fimo_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Tree pruning"
disable_if_no_input_file "run_tree_pruning" "${file_og_expression}" "${file_og_untrimmed_aln_analysis}" "${file_og_trimmed_aln_analysis}" "${file_og_unrooted_tree_analysis}" "${file_og_rooted_tree_analysis}"
tree_pruning_needs_update=0
tree_pruning_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.tree_pruning.json"
  --step "tree_pruning"
  --parameter "nwkit_identity=${gene_nwkit_identity}"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "expression=${file_og_expression}"
  --input "untrimmed_alignment=${file_og_untrimmed_aln_analysis}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --input "unrooted_tree=${file_og_unrooted_tree_analysis}"
  --input "rooted_tree=${file_og_rooted_tree_analysis}"
  --output "untrimmed_alignment_pruned=${file_og_untrimmed_aln_pruned}"
  --output "trimmed_alignment_pruned=${file_og_trimmed_aln_pruned}"
  --output "unrooted_tree_pruned=${file_og_unrooted_tree_pruned}"
  --output "rooted_tree_pruned=${file_og_rooted_tree_pruned}"
  --optional-output "dated_tree_pruned=${file_og_dated_tree_pruned}"
  --parameter "dated_tree_present=$([[ -s "${file_og_dated_tree_analysis}" ]] && echo 1 || echo 0)"
)
if [[ -s "${file_og_dated_tree_analysis}" ]]; then
  tree_pruning_provenance_args+=(--input "dated_tree=${file_og_dated_tree_analysis}")
fi
gg_artifact_prepare_stage tree_pruning_needs_update run_tree_pruning "${tree_pruning_provenance_args[@]}" || exit $?
if [[ ${tree_pruning_needs_update} -eq 1 && ${run_tree_pruning} -eq 1 ]]; then
  gg_step_start "${task}"
  pruning_outputs=()
  awk 'NR>1 && NF { print $1 }' "${file_og_expression}" > target_genes.txt
  for stage in untrimmed trimmed; do
    input_name="file_og_${stage}_aln_analysis"
    output_name="file_og_${stage}_aln_pruned"
    if [[ -s "${!input_name}" ]]; then
      seqkit grep --threads "${GG_TASK_CPUS}" --pattern-file target_genes.txt "${!input_name}" \
        --out-file "${og_id}.${stage}.pruned.out.fa.gz" || exit $?
      pruning_outputs+=("${og_id}.${stage}.pruned.out.fa.gz" "${!output_name}")
    fi
  done
  prune_selection=(--keep-file target_genes.txt)
  # With no expression IDs the historical tree stage only cleaned the tree.
  if [[ ! -s target_genes.txt ]]; then prune_selection=(--pattern '(?!)'); fi
  for stage in unrooted rooted dated; do
    input_name="file_og_${stage}_tree_analysis"
    output_name="file_og_${stage}_tree_pruned"
    if [[ -s "${!input_name}" ]]; then
      preserve=no
      if [[ "${stage}" == rooted ]]; then preserve=yes; fi
      nwkit prune --infile "${!input_name}" "${prune_selection[@]}" --clean-root yes \
        --preserve-properties "${preserve}" --outfile "${og_id}.${stage}.pruned.tmp.nwk" || exit $?
      pruning_outputs+=("${og_id}.${stage}.pruned.tmp.nwk" "${!output_name}")
    fi
  done
  mv_out_bundle "${pruning_outputs[@]}" || exit $?
  if [[ ! -s "${file_og_dated_tree_analysis}" ]]; then rm -f -- "${file_og_dated_tree_pruned}"; fi
  gg_artifact_record "${tree_pruning_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi
if [[ ${run_tree_pruning} -eq 1 ]]; then
  num_gene_before_pruning=$(gg_count_fasta_records "${file_og_trimmed_aln_analysis}")
  num_gene_after_pruning=$(gg_count_fasta_records "${file_og_trimmed_aln_pruned}")
  echo "Number of genes before pruning: ${num_gene_before_pruning}"
  echo "Number of genes after pruning: ${num_gene_after_pruning}"
  if [[ ${num_gene_after_pruning} -lt 3 ]]; then
    echo 'This is not sufficient for tree-based analysis (<3). Exiting.'
    exit 0
  fi
  set_analysis_file untrimmed_aln "${file_og_untrimmed_aln_pruned}"
  set_analysis_file trimmed_aln "${file_og_trimmed_aln_pruned}"
  set_analysis_file unrooted_tree "${file_og_unrooted_tree_pruned}"
  set_analysis_file rooted_tree "${file_og_rooted_tree_pruned}"
  set_analysis_file dated_tree "${file_og_dated_tree_pruned}"
  if [[ -s "${file_og_rooted_tree_analysis}" ]]; then
    assert_strictly_bifurcating_tree "${file_og_rooted_tree_analysis}" "Rooted analysis tree"
  fi
  if [[ -s "${file_og_dated_tree_analysis}" ]]; then
    assert_strictly_bifurcating_tree "${file_og_dated_tree_analysis}" "Dated analysis tree"
  fi
fi
if [[ -s "${file_og_expression}" && ${run_native_ou} -eq 1 ]]; then
  # This block should be run after tree pruning.
  num_gene_trait=$(($(wc -l < "${file_og_expression}") - 1)) # -1 for header
  num_gene_tree=$(gg_count_fasta_records "${file_og_trimmed_aln_analysis}")
  if [[ ${num_gene_trait} -eq ${num_gene_tree} ]]; then
    echo "num_gene_trait (${num_gene_trait}) and num_gene_tree (${num_gene_tree}) matched."
  else
    echo "num_gene_trait (${num_gene_trait}) and num_gene_tree (${num_gene_tree}) did not match."
    if [[ ${run_tree_pruning} -ne 1 ]]; then
      echo "Set run_tree_pruning=1 to run phylogenetic comparative analysis. Exiting."
      exit 1
    fi
  fi
fi

task="Checking whether downstream output files are correctly unpruned/pruned."
if [[ ${check_pruned} -eq 1 ]]; then
  gg_step_start "${task}"
  file_to_remove=(
    "${file_og_mapdnds_dn}"
    "${file_og_mapdnds_ds}"
    "${file_og_mapdnds_table}"
    "${file_og_gff_info}"
    "${file_og_asr_intron_summary}"
    "${file_og_asr_intron_plot}"
    "${file_og_asr_intron_model}"
    "${file_og_asr_intron_tree}"
    "${file_og_iqtree_anc}"
    "${file_og_csubst_b}"
    "${file_og_csubst_cb_stats}"
    "${file_og_csubst_scan}"
    "${file_og_csubst_scan_units}"
    "${file_og_csubst_scan_audit}"
    "${file_og_csubst_scan_foreground_branch}"
    "${file_og_csubst_scan_plot}"
    "${file_og_csubst_scan_log}"
    "${file_og_gene_pgls}"
    "${file_og_gene_pgls_plot}"
    "${file_og_species_nwkit_pgls}"
    "${file_og_pgls_comparison}"
    "${file_og_pgls_method_status}"
    "${file_og_expression_trait_audit}"
    "${file_og_species_expression_summary}"
    "${file_og_species_response_tip_summary}"
    "${file_og_species_response_sampling_covariance}"
    "${file_og_species_predictor_tip_summary}"
    "${file_og_species_predictor_sampling_covariance}"
    "${file_og_rsc_status}"
    "${file_og_rsc_regression}"
    "${file_og_rsc_reconciliation}"
    "${file_og_rsc_gene_contrasts}"
    "${file_og_rsc_species_contrasts}"
    "${file_og_rsc_response_sampling_covariance}"
    "${file_og_rsc_response_tip_summary}"
    "${file_og_rsc_predictor_sampling_covariance}"
    "${file_og_rsc_predictor_tip_summary}"
    "${file_og_rsc_random_effects}"
    "${file_og_rsc_sensitivity}"
    "${file_og_rsc_trait_origins}"
    "${file_og_rsc_log}"
    "${file_og_expression_trait_pgls_log}"
  )
  for ((i = 2; i <= csubst_max_arity; i++)); do
    varname="file_og_csubst_cb_${i}"
    if [[ -n "${!varname:-}" ]]; then
      file_to_remove+=("${!varname}")
    fi
  done
  remove_flag=0
  if [[ ${run_tree_pruning} -eq 0 ]]; then
    if [[ -s "${file_og_untrimmed_aln_pruned}" ]]; then
      remove_flag=1
    fi
  fi
  if [[ ${run_tree_pruning} -eq 1 ]]; then
    if [[ -s "${file_og_stat_tree}" ]]; then
      num_gene_pruned=$(gg_count_fasta_records "${file_og_trimmed_aln_pruned}")
      num_stat_branch_row=$(wc -l < "${file_og_stat_branch}")
      if [[ $((${num_gene_pruned} * 2)) -lt ${num_stat_branch_row} ]]; then
        remove_flag=1
      fi
    fi
  fi
  if [[ ${remove_flag} -eq 1 ]]; then
    echo "Downstream output files are inconsistent with the run_tree_pruning setting."
    for file in "${file_to_remove[@]}"; do
      echo "Not found: ${file}"
      if [[ -e "${file}" ]]; then
        echo "Deleting: ${file}"
        rm -f -- "${file}"
      fi
    done
    echo "Completed the deletion of inconsistent files."
  else
    echo "Downstream output files are consistent with the run_tree_pruning setting."
  fi
else
  gg_step_skip "${task}"
fi
# shellcheck shell=bash
# Sourced by gg_gene_evolution_core.sh.

task="Parameter estimation for mapdNdS"
disable_if_no_input_file "run_mapdnds_parameter_estimation" "${file_og_rooted_tree_analysis}" "${file_og_trimmed_aln_analysis}"
mapdnds_contract=(
  --parameter "backend=nwkit" --parameter "genetic_code=${genetic_code}"
  --parameter "nwkit_identity=${gene_nwkit_identity}"
  --parameter "normalization=neutral-omega-1-per-nucleotide"
  --parameter "sites=all"
)
# Historical count trees share the normalized output names. Never silently adopt them.
mapdnds_legacy_policy="${artifact_legacy_policy:-adopt}"
mapdnds_stale_policy="${artifact_stale_policy:-stop}"
if [[ ${mapdnds_legacy_policy} == adopt ]]; then
  mapdnds_legacy_policy=stop
fi
if [[ ${mapdnds_stale_policy} == reuse ]]; then
  mapdnds_stale_policy=stop
fi
mapdnds_parameter_needs_update=0
mapdnds_parameter_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.mapdnds_parameter.json"
  --step "mapdnds_parameter"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "rooted_tree=${file_og_rooted_tree_analysis}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --output "mapdnds_parameter=${file_og_mapdnds_parameter}"
  --parameter "model=GY+F3X4+G4"
  "${mapdnds_contract[@]}"
)
# NWKIT parallelizes rate categories and subtrees. Avoid starting another
# BLAS/OpenMP team per worker. Keep these limits local to the two invocations.
mapdnds_args=(--alignment "${file_og_trimmed_aln_analysis}" --threads "${GG_TASK_CPUS}")
mapdnds_outputs=(--dn-tree-out dn.nwk --ds-tree-out ds.nwk --outfile branches.tsv)
mapdnds_fit_args=(
  --infile "${file_og_rooted_tree_analysis}" --remove-singleton yes
  --genetic-code "${genetic_code}" --model GY+F3X4+G4 --sites all
  --model-out "${og_id}.mapdnds_parameter/model.json"
)
if [[ -s "${file_species_genetic_code}" ]]; then
  mapdnds_fit_args+=(--genetic-code-tsv "${file_species_genetic_code}" --species-parser "${species_label_parser}")
  mapdnds_parameter_provenance_args+=(
    --input "species_genetic_code=${file_species_genetic_code}"
    --parameter "species_parser=${species_label_parser}" --parameter "species_regex=${species_label_regex}"
  )
  if [[ -n "${species_label_regex}" ]]; then
    mapdnds_fit_args+=("--species-regex=${species_label_regex}")
  fi
  if [[ -n "${species_label_map_tsv}" ]]; then
    mapdnds_fit_args+=(--species-map-tsv "${species_label_map_tsv}")
    mapdnds_parameter_provenance_args+=(--input "species_map=${species_label_map_tsv}")
  fi
fi
mapdnds_mapped_with_fit=0
artifact_legacy_policy="${mapdnds_legacy_policy}" artifact_stale_policy="${mapdnds_stale_policy}" \
  gg_artifact_prepare_stage mapdnds_parameter_needs_update run_mapdnds_parameter_estimation "${mapdnds_parameter_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${mapdnds_parameter_needs_update}" run_mapdnds_parameter_estimation
if [[ ${mapdnds_parameter_needs_update} -eq 1 && ${run_mapdnds_parameter_estimation} -eq 1 ]]; then
  gg_step_start "${task}"
  mapdnds_work=$(mktemp -d "${dir_tmp}/mapdnds.XXXXXXXX")
  # A joint run shares the input and fitted likelihood. Keep the map private
  # until its own publication and provenance checks below.
  if [[ ${run_mapdnds} -eq 1 ]]; then
    mapdnds_fit_args+=("${mapdnds_outputs[@]}")
    mapdnds_mapped_with_fit=1
  else
    mapdnds_fit_args+=(--fit-only yes)
  fi
  (
    cd "${mapdnds_work}" || exit 1
    mkdir "${og_id}.mapdnds_parameter"
    OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 nwkit mapdnds "${mapdnds_args[@]}" "${mapdnds_fit_args[@]}"
    zip -q parameter.zip "${og_id}.mapdnds_parameter/model.json"
    python "${gg_support_dir}/atomic_zip_publish.py" \
      --source parameter.zip --destination "${file_og_mapdnds_parameter}" \
      --expected-prefix "${og_id}.mapdnds_parameter" --remove-source
  )
  gg_artifact_record "${mapdnds_parameter_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="mapdNdS main run"
disable_if_no_input_file "run_mapdnds" "${file_og_mapdnds_parameter}" "${file_og_trimmed_aln_analysis}"
mapdnds_needs_update=0
mapdnds_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.mapdnds.json"
  --step "mapdnds"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "mapdnds_parameter=${file_og_mapdnds_parameter}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --output "dN_tree=${file_og_mapdnds_dn}"
  --output "dS_tree=${file_og_mapdnds_ds}"
  --output "branch_table=${file_og_mapdnds_table}"
  "${mapdnds_contract[@]}"
)
artifact_legacy_policy="${mapdnds_legacy_policy}" artifact_stale_policy="${mapdnds_stale_policy}" \
  gg_artifact_prepare_stage mapdnds_needs_update run_mapdnds "${mapdnds_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${mapdnds_needs_update}" run_mapdnds
if [[ ${mapdnds_needs_update} -eq 1 && ${run_mapdnds} -eq 1 ]]; then
  gg_step_start "${task}"
  if [[ ${mapdnds_mapped_with_fit} -eq 0 ]]; then
    mapdnds_work=$(mktemp -d "${dir_tmp}/mapdnds.XXXXXXXX")
    (
      cd "${mapdnds_work}" || exit 1
      gg_extract_expected_zip_prefix "${file_og_mapdnds_parameter}" "${og_id}.mapdnds_parameter"
      OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 nwkit mapdnds "${mapdnds_args[@]}" --model-in "${og_id}.mapdnds_parameter/model.json" "${mapdnds_outputs[@]}"
    )
  fi
  mv_out_bundle "${mapdnds_work}/dn.nwk" "${file_og_mapdnds_dn}" \
    "${mapdnds_work}/ds.nwk" "${file_og_mapdnds_ds}" "${mapdnds_work}/branches.tsv" "${file_og_mapdnds_table}"
  gg_artifact_record "${mapdnds_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="CodeML two-ratio model"
disable_if_no_input_file "run_codeml_two_ratio" "${file_og_rooted_tree_analysis}" "${file_og_trimmed_aln_analysis}" "${file_sp_trait}"
codeml_two_ratio_needs_update=0
codeml_two_ratio_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.codeml_two_ratio.json"
  --step "codeml_two_ratio"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "rooted_tree=${file_og_rooted_tree_analysis}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --input "foreground_trait=${file_sp_trait}"
  --input "codeml_names=${gg_support_dir}/shorten_fasta_newick_names.py"
  --input "codeml_template=${gg_support_dir}/codeml/codeml_two_ratio.ctl.template"
  --output "codeml_two_ratio=${file_og_codeml_two_ratio}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "model=two_ratio"
)
gg_artifact_add_input_if_present codeml_two_ratio_provenance_args "species_trait_metadata" "${file_sp_trait}.metadata.json"
codeml_two_ratio_provenance_args+=(--input "species_trait_contract=${gg_support_dir}/species_trait_contract.py" --input "gbif_contract=${gg_support_dir}/gbif_observations.py")
gg_artifact_prepare_stage codeml_two_ratio_needs_update run_codeml_two_ratio "${codeml_two_ratio_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${codeml_two_ratio_needs_update}" run_codeml_two_ratio
if [[ ${codeml_two_ratio_needs_update} -eq 1 && ${run_codeml_two_ratio} -eq 1 ]]; then
  gg_step_start "${task}"
  codeml_two_ratio_written=0

  binarize_species_trait "${file_sp_trait}" species_trait_binary.tsv
  write_species_trait_foreground_regex_table species_trait_binary.tsv foreground.tsv
  IFS=$'\t' read -r -a colname_array < foreground.tsv

  if [[ ${#colname_array[@]} -le 1 ]]; then
    echo "No trait columns were detected in ${file_sp_trait}. Skipping ${task}."
  else
    for ((i = 1; i < ${#colname_array[@]}; i++)); do
      trait="${colname_array[$i]}"
      echo "Processing trait: ${trait}"
      awk -F'\t' -v trait_col="$((i + 1))" 'NR>1 && $trait_col == 1 { print $1 }' foreground.tsv > "foreground_${trait}.txt"

      target_spnode=$(paste -sd'|' "foreground_${trait}.txt") # Bar-separated list of target species nodes
      echo "Regular expression for CodeML foreground node search: ${target_spnode}"

      nwkit mark --clear-internal yes --infile "${file_og_rooted_tree_analysis}" \
          --pattern "${target_spnode}" \
          --insert-text "#1" \
          --insert-separator "" \
          --target "mrca" \
          --target-only-clade "yes" \
          --outfile "codeml_input_${trait}.nwk"
      echo "CodeML input tree: $(< "codeml_input_${trait}.nwk")"

      python "${gg_support_dir}/shorten_fasta_newick_names.py" --paml \
        "${file_og_trimmed_aln_analysis}" "codeml_input2_${trait}.fasta" "codeml_input_${trait}.nwk" "codeml_input2_${trait}.nwk" 90

      if grep -q "#1:0;$" "codeml_input_${trait}.nwk"; then
        exit_code1=0
      else
        exit_code1=1
      fi
      if grep -q "#1" "codeml_input_${trait}.nwk"; then
        exit_code2=0
      else
        exit_code2=1
      fi
      flag_unanalyzable=0
      if [[ ${exit_code1} -eq 0 || ${exit_code2} -eq 1 ]]; then
        flag_unanalyzable=1
      fi
      if [[ ${flag_unanalyzable} -eq 1 ]]; then
        echo "Target species tree node (${target_spnode}) is the gene tree root node. Generating an empty output file."
        codeml_out_treelength="NA"
        codeml_out_treelength_dn="NA"
        codeml_out_treelength_ds="NA"
        codeml_out_kappa="NA"
        codeml_out_background_omega="NA"
        codeml_out_foreground_omega="NA"
        codeml_out_time="NA"
      else
        python -c 'from pathlib import Path; import sys; template = Path(sys.argv[1]).read_text(encoding="utf-8"); rendered = template.replace("__SEQFILE__", sys.argv[2]).replace("__TREEFILE__", sys.argv[3]).replace("__ICODE__", sys.argv[4]); Path(sys.argv[5]).write_text(rendered, encoding="utf-8")' \
          "${gg_support_dir}/codeml/codeml_two_ratio.ctl.template" \
          "codeml_input2_${trait}.fasta" \
          "codeml_input2_${trait}.nwk" \
          "$((genetic_code - 1))" \
          "my_codeml_${trait}.ctl"

        codeml "my_codeml_${trait}.ctl"
        codeml_out_treelength=$(awk '/^tree length =/ {sub(/^tree length =[[:space:]]*/, "", $0); print; exit}' mlc)
        codeml_out_treelength_dn=$(awk '/^tree length for dN:/ {sub(/^tree length for dN:[[:space:]]*/, "", $0); print; exit}' mlc)
        codeml_out_treelength_ds=$(awk '/^tree length for dS:/ {sub(/^tree length for dS:[[:space:]]*/, "", $0); print; exit}' mlc)
        codeml_out_kappa=$(awk '/^kappa \(ts\/tv\) =/ {sub(/^kappa \(ts\/tv\) =[[:space:]]*/, "", $0); print; exit}' mlc)
        read -r -a codeml_out_omegas <<< "$(awk '/^w \(dN\/dS\) for branches:/ {sub(/^w \(dN\/dS\) for branches:[[:space:]]*/, "", $0); print; exit}' mlc)"
        codeml_out_background_omega=${codeml_out_omegas[0]:-}
        codeml_out_foreground_omega=${codeml_out_omegas[1]:-}
        codeml_out_time=$(awk '/^Time used:/ {sub(/^Time used:[[:space:]]*/, "", $0); print; exit}' mlc)
      fi
      if [[ -n "${codeml_out_background_omega}" && -n "${codeml_out_foreground_omega}" ]]; then
        echo "The task '${task}' has completed successfully for trait '${trait}'."
        printf 'tree_length_%s\ttree_length_dn_%s\ttree_length_ds_%s\tkappa_%s\tbackground_omega_%s\tforeground_omega_%s\tcodeml_time_%s\n' \
          "${trait}" "${trait}" "${trait}" "${trait}" "${trait}" "${trait}" "${trait}" > "file_og_codeml_two_ratio_${trait}.tsv"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
          "${codeml_out_treelength}" "${codeml_out_treelength_dn}" "${codeml_out_treelength_ds}" "${codeml_out_kappa}" "${codeml_out_background_omega}" "${codeml_out_foreground_omega}" "${codeml_out_time}" >> "file_og_codeml_two_ratio_${trait}.tsv"
      else
        echo "The task '${task}' failed for trait '${trait}'."
      fi
    done

    # Combine all codeml output files
    missing_files=()
    codeml_output_files=()
    for ((i = 1; i < ${#colname_array[@]}; i++)); do
      trait="${colname_array[$i]}"
      codeml_output_file="file_og_codeml_two_ratio_${trait}.tsv"
      if [[ -s "${codeml_output_file}" ]]; then
        codeml_output_files+=("${codeml_output_file}")
      else
        missing_files+=("${codeml_output_file}")
      fi
    done
    if [[ ${#missing_files[@]} -gt 0 ]]; then
      echo "The following codeml output files are missing:"
      for f in "${missing_files[@]}"; do
        echo "${f}"
      done
      echo "The task has failed: ${task}"
    else
      echo "All codeml two-ratio model output files are generated. Combining them into a single tsv file: ${file_og_codeml_two_ratio}"
      header_files=()
      data_files=()
      for f in "${codeml_output_files[@]}"; do
        base=$(basename "$f")
        head -n1 "$f" > "header_${base}"
        tail -n1 "$f" > "data_${base}"
        header_files+=("header_${base}")
        data_files+=("data_${base}")
      done
      paste -d$'\t' "${header_files[@]}" > combined_header.tsv
      paste -d$'\t' "${data_files[@]}" > combined_data.tsv
      cat combined_header.tsv combined_data.tsv > "${og_id}.codeml.two_ratio.tmp.tsv"
      mv_out "${og_id}.codeml.two_ratio.tmp.tsv" "${file_og_codeml_two_ratio}"
      codeml_two_ratio_written=1
      echo "The task has completed successfully: ${task}"
    fi
  fi
  if [[ "${reconciliation_backend:-generax}" == aioi && ${codeml_two_ratio_written} != 1 ]]; then
    echo "CodeML did not produce a new two-ratio table for aioi." >&2
    exit 1
  fi
  gg_artifact_record "${codeml_two_ratio_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="Ancestral reconstruction of intron presence with NWKIT"
disable_if_no_input_file "run_asr_intron" "${file_og_gff_info}" "${file_og_dated_tree_analysis}"
asr_intron_needs_update=0
asr_intron_nwkit_identity="unavailable"
if command -v nwkit >/dev/null 2>&1; then
  asr_intron_nwkit_identity=$(nwkit --version 2>&1) || exit $?
fi
if [[ -s /opt/pg/logs/source_revisions.tsv ]]; then
  asr_intron_nwkit_revision=$(awk -F '\t' '$1 == "nwkit" { print $2; exit }' /opt/pg/logs/source_revisions.tsv)
  asr_intron_nwkit_identity+=" ${asr_intron_nwkit_revision}"
fi
asr_intron_provenance_args=(
  --manifest "${dir_output_active}/artifact_provenance/${og_id}.asr_intron.json"
  --step "asr_intron"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "gff_info=${file_og_gff_info}"
  --input "dated_tree=${file_og_dated_tree_analysis}"
  --input "adapter=${gg_support_dir}/asr_intron_evolution.py"
  --output "asr_summary=${file_og_asr_intron_summary}"
  --output "asr_plot=${file_og_asr_intron_plot}"
  --output "asr_model=${file_og_asr_intron_model}"
  --output "asr_tree=${file_og_asr_intron_tree}"
  --parameter "intron_gain_rate=${intron_gain_rate}"
  --parameter "retrotransposition_rate=${retrotransposition_rate}"
  --parameter "model=CUSTOM"
  --parameter "states=intron_absent,intron_present"
  --parameter "root_prior=equal"
  --parameter "branch_lengths=original"
  --parameter "nwkit_identity=${asr_intron_nwkit_identity}"
)
gg_artifact_prepare_stage asr_intron_needs_update run_asr_intron "${asr_intron_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${asr_intron_needs_update}" run_asr_intron
if [[ ${asr_intron_needs_update} -eq 1 && ${run_asr_intron} -eq 1 ]]; then
  gg_step_start "${task}"
  python "${gg_support_dir}/asr_intron_evolution.py" \
    --tree-file "${file_og_dated_tree_analysis}" \
    --trait-file "${file_og_gff_info}" \
    --intron-gain-rate "${intron_gain_rate}" \
    --retrotransposition-rate "${retrotransposition_rate}" \
    --output-prefix intron_asr || exit $?

  mv_out_bundle \
    intron_asr.model.tsv "${file_og_asr_intron_model}" \
    intron_asr.nhx "${file_og_asr_intron_tree}" \
    intron_asr.pdf "${file_og_asr_intron_plot}" \
    intron_asr.tsv "${file_og_asr_intron_summary}" || exit $?
  gg_artifact_record "${asr_intron_provenance_args[@]}"
else
  gg_step_skip "${task}"
fi

task="NWKIT OU shift detection"
disable_if_no_input_file "run_native_ou" "${file_og_expression}" "${file_og_dated_tree_analysis}"
if [[ ${run_native_ou} -eq 1 ]]; then
  native_ou_workers=1
  if [[ "${native_ou_criterion}" == "bootstrap" || "${native_ou_bootstrap}" =~ ^[+]?0*[1-9][0-9]*$ ]]; then
    native_ou_workers=$(gg_resolve_bootstrap_workers native_ou_bootstrap_workers "${native_ou_bootstrap_workers:-1}") || exit $?
  fi
  native_ou_identity=$(gg_run_with_bootstrap_threads "${native_ou_workers}" python -c 'from nwkit.shift_native_provenance import native_implementation_sha256; print(native_implementation_sha256())') || exit $?
  native_ou_provenance_args=(
    --manifest "${dir_output_active}/artifact_provenance/${og_id}.ou_native.json"
    --step "ou_native" --family-id "${og_id}"
    --logical-root "${dir_output_active}" --workspace-root "${gg_workspace_dir}"
    --input "expression=${file_og_expression}" --input "dated_tree=${file_og_dated_tree_analysis}"
    --input "adapter=${gg_support_dir}/detect_ou_shift_native.py"
    --parameter "nwkit_implementation=${native_ou_identity}"
  )
  native_ou_cmd=(python "${gg_support_dir}/detect_ou_shift_native.py"
    --tree "${file_og_dated_tree_analysis}" --traits "${file_og_expression}"
    --output-prefix "native_ou"
  )
  if (( native_ou_workers > 1 )); then
    native_ou_cmd+=(--bootstrap-workers "${native_ou_workers}")
  fi
  for native_ou_option in criterion max_shifts calibration_replicates calibration_level bootstrap seed bootstrap_seed root_model trait_covariance alpha_model estimate_measurement_error search_strategy replicate_separator; do
    native_ou_variable="native_ou_${native_ou_option}"
    native_ou_cmd+=("--${native_ou_option//_/-}" "${!native_ou_variable}")
    native_ou_provenance_args+=(--parameter "${native_ou_option}=${!native_ou_variable}")
  done
  native_ou_provenance_args+=(--parameter "convergence=${native_ou_convergence}")
  if [[ ${native_ou_convergence} -eq 1 ]]; then
    native_ou_cmd+=(--convergence)
  fi
  native_ou_outputs=(model.json regime-map.tsv effects.tsv regimes.tsv tips.tsv replicates.tsv branch-summary.tsv pdf)
  for native_ou_suffix in "${native_ou_outputs[@]}"; do
    native_ou_provenance_args+=(--output "${native_ou_suffix}=${file_og_native_ou_prefix}.${native_ou_suffix}")
  done
  native_ou_needs_update=0
  gg_artifact_prepare_stage native_ou_needs_update run_native_ou "${native_ou_provenance_args[@]}" || exit $?
  if [[ ${native_ou_needs_update} -eq 1 && ${run_native_ou} -eq 1 ]]; then
    gg_step_start "${task}"
    gg_run_with_bootstrap_threads "${native_ou_workers}" "${native_ou_cmd[@]}" || exit $?
    native_ou_bundle=()
    for native_ou_suffix in "${native_ou_outputs[@]}"; do
      native_ou_bundle+=("native_ou.${native_ou_suffix}" "${file_og_native_ou_prefix}.${native_ou_suffix}")
    done
    mv_out_bundle "${native_ou_bundle[@]}" || exit $?
    gg_artifact_record "${native_ou_provenance_args[@]}"
  else
    gg_step_skip "${task}"
  fi
else
  gg_step_skip "${task}"
fi

task="Expression-trait phylogenetic regression"
rsc_gene_tree="${file_og_dated_tree_analysis}"
if [[ "${rsc_gene_branch_length}" == "unit" && ! -s "${rsc_gene_tree}" ]]; then
  rsc_gene_tree="${file_og_rooted_tree_analysis}"
fi
rsc_reconciliation_tree="${file_og_rooted_tree_analysis}"
if [[ ! -s "${rsc_reconciliation_tree}" ]]; then
  rsc_reconciliation_tree="${rsc_gene_tree}"
fi
rsc_effective_event_source="${rsc_event_source}"
if [[ "${rsc_effective_event_source}" == "auto" ]]; then
  rsc_effective_event_source="lca"
  if [[ ${run_expression_trait_pgls} -eq 1 || -s "${file_og_rsc_status}" || -s "${file_og_expression_trait_pgls_provenance}" ]] &&
    [[ -s "${rsc_reconciliation_tree}" ]] &&
    python "${gg_support_dir}/reconciled_speciation_contrast.py" has-nhx \
      --tree "${rsc_reconciliation_tree}"
  then
    rsc_effective_event_source="nhx"
  fi
fi

if [[ ${run_expression_trait_pgls} -eq 1 ]]; then
  if ! command -v nwkit >/dev/null 2>&1; then
    echo "run_expression_trait_pgls=1 requires nwkit with the regress and reconcile commands." >&2
    exit 1
  fi
  if [[ -s "${file_og_expression}" ]]; then
    if [[ ! -s "${file_sp_trait}" ]]; then
      echo "run_expression_trait_pgls=1 requires the species-trait table: ${file_sp_trait}" >&2
      exit 1
    fi
    if [[ ! -s "${species_tree_pruned}" ]]; then
      echo "run_expression_trait_pgls=1 requires the pruned species tree: ${species_tree_pruned}" >&2
      exit 1
    fi
    if [[ ${pgls_run_rsc} -eq 1 && ! -s "${rsc_gene_tree}" ]]; then
      echo "The RSC method requires a rooted gene tree: ${rsc_gene_tree}" >&2
      if [[ "${rsc_gene_branch_length}" == "original" ]]; then
        echo "rsc_gene_branch_length=original requires run_tree_dating=1 or an existing dated gene tree." >&2
      fi
      exit 1
    fi
    if [[ ! -s "${rsc_reconciliation_tree}" ]]; then
      echo "Expression-trait PGLS requires a rooted reconciliation tree to map genes to species: ${rsc_reconciliation_tree}" >&2
      exit 1
    fi
    if [[ "${rsc_species_branch_length}" == "original" && "${species_tree_basename}" != "dated_species_tree" ]]; then
      echo "rsc_species_branch_length=original requires output/species_tree/species_tree_summary/dated_species_tree.nwk." >&2
      echo "Use rsc_species_branch_length=unit only when a dated species tree is unavailable." >&2
      exit 1
    fi
    if [[ -n "${rsc_expression_sample_metadata}" && ! -s "${rsc_expression_sample_metadata}" ]]; then
      echo "RSC expression-sample metadata was not found: ${rsc_expression_sample_metadata}" >&2
      exit 1
    fi
    if [[ -n "${species_paralog_sampling_covariance}" && ! -s "${species_paralog_sampling_covariance}" ]]; then
      echo "Species-PGLS paralog sampling covariance was not found: ${species_paralog_sampling_covariance}" >&2
      exit 1
    fi
    if [[ "${rsc_effective_event_source}" == "nhx" ]] &&
      ! python "${gg_support_dir}/reconciled_speciation_contrast.py" has-nhx \
        --tree "${rsc_reconciliation_tree}"
    then
      echo "rsc_event_source=nhx requires GeneRax-style NHX D annotations: ${rsc_reconciliation_tree}" >&2
      exit 1
    fi
  fi
fi

rsc_nwkit_identity=""
if [[ -r /opt/pg/logs/source_revisions.tsv ]]; then
  rsc_nwkit_identity=$(awk -F '\t' '$1 == "nwkit" { print $2; exit }' /opt/pg/logs/source_revisions.tsv)
fi
if [[ -z "${rsc_nwkit_identity}" ]] && command -v nwkit >/dev/null 2>&1; then
  rsc_nwkit_identity=$(nwkit --version 2>&1 | tail -n 1 || true)
fi
rsc_nwkit_identity="${rsc_nwkit_identity:-unavailable}"

rsc_needs_update=0
rsc_provenance_args=(
  --manifest "${file_og_expression_trait_pgls_provenance}"
  --step "expression_trait_pgls"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "adapter=${gg_support_dir}/reconciled_speciation_contrast.py"
  --input "species_comparator=${gg_support_dir}/species_tree_pgls.py"
  --output "status=${file_og_rsc_status}"
  --output "regression=${file_og_rsc_regression}"
  --output "reconciliation=${file_og_rsc_reconciliation}"
  --output "gene_contrasts=${file_og_rsc_gene_contrasts}"
  --output "species_contrasts=${file_og_rsc_species_contrasts}"
  --output "response_sampling_covariance=${file_og_rsc_response_sampling_covariance}"
  --output "response_tip_summary=${file_og_rsc_response_tip_summary}"
  --output "predictor_sampling_covariance=${file_og_rsc_predictor_sampling_covariance}"
  --output "predictor_tip_summary=${file_og_rsc_predictor_tip_summary}"
  --output "random_effects=${file_og_rsc_random_effects}"
  --output "sensitivity=${file_og_rsc_sensitivity}"
  --output "trait_origins=${file_og_rsc_trait_origins}"
  --output "log=${file_og_rsc_log}"
  --output "species_nwkit=${file_og_species_nwkit_pgls}"
  --output "comparison=${file_og_pgls_comparison}"
  --output "method_status=${file_og_pgls_method_status}"
  --output "species_expression_summary=${file_og_species_expression_summary}"
  --output "species_response_tip_summary=${file_og_species_response_tip_summary}"
  --output "species_response_sampling_covariance=${file_og_species_response_sampling_covariance}"
  --output "species_predictor_tip_summary=${file_og_species_predictor_tip_summary}"
  --output "species_predictor_sampling_covariance=${file_og_species_predictor_sampling_covariance}"
  --output "combined_log=${file_og_expression_trait_pgls_log}"
  --parameter "association_summary=status_counts_v2"
  --parameter "methods=${pgls_methods}"
  --parameter "species_expression_aggregation=${species_expression_aggregation}"
  --parameter "species_paralog_missing=${species_paralog_missing}"
  --parameter "responses=${rsc_responses}"
  --parameter "predictors=${rsc_predictors}"
  --parameter "predictor_mode=${rsc_predictor_mode}"
  --parameter "requested_event_source=${rsc_event_source}"
  --parameter "effective_event_source=${rsc_effective_event_source}"
  --parameter "speciation_coverage=${rsc_speciation_coverage}"
  --parameter "event_weighting=${rsc_event_weighting}"
  --parameter "reconciled_model=${rsc_model}"
  --parameter "gene_branch_length=${rsc_gene_branch_length}"
  --parameter "gene_evolution_model=${rsc_gene_evolution_model}"
  --parameter "gene_evolution_parameter=${rsc_gene_evolution_parameter}"
  --parameter "species_branch_length=${rsc_species_branch_length}"
  --parameter "species_evolution_model=${rsc_species_evolution_model}"
  --parameter "species_evolution_parameter=${rsc_species_evolution_parameter}"
  --parameter "inference=${rsc_inference}"
  --parameter "bootstrap_replicates=${rsc_bootstrap_replicates}"
  --parameter "seed=${rsc_seed}"
  --parameter "confidence_level=${rsc_confidence_level}"
  --parameter "reml=${rsc_reml}"
  --parameter "min_species_events=${rsc_min_species_events}"
  --parameter "unmatched=${rsc_unmatched}"
  --parameter "replicate_separator=${rsc_replicate_separator}"
  --parameter "within_variance=${rsc_within_variance}"
  --parameter "technical_aggregation=${rsc_technical_aggregation}"
  --parameter "predictor_biological_id=${rsc_predictor_biological_id}"
  --parameter "predictor_technical_id=${rsc_predictor_technical_id}"
  --parameter "predictor_batch=${rsc_predictor_batch}"
  --parameter "predictor_within_variance=${rsc_predictor_within_variance}"
  --parameter "predictor_technical_aggregation=${rsc_predictor_technical_aggregation}"
  --parameter "predictor_standard_error_columns=${rsc_predictor_standard_error_columns}"
  --parameter "predictor_sample_size_columns=${rsc_predictor_sample_size_columns}"
  --parameter "categorical_predictors=${rsc_categorical_predictors}"
  --parameter "ordered_predictors=${rsc_ordered_predictors}"
  --parameter "factor_reference=${rsc_factor_reference}"
  --parameter "factor_coding=${rsc_factor_coding}"
  --parameter "categorical_replicate_policy=${rsc_categorical_replicate_policy}"
  --parameter "event_random_effect=${rsc_event_random_effect}"
  --parameter "lineage_random_slope=${rsc_lineage_random_slope}"
  --parameter "lineage_inference=${rsc_lineage_inference}"
  --parameter "lineage_leave_one_out=${rsc_lineage_leave_one_out}"
  --parameter "categorical_origin_diagnostics=${rsc_categorical_origin_diagnostics}"
  --parameter "origin_map_replicates=${rsc_origin_map_replicates}"
  --parameter "origin_map_threads=${rsc_origin_map_threads}"
  --parameter "origin_min_posterior=${rsc_origin_min_posterior}"
  --parameter "origin_leave_one_out=${rsc_origin_leave_one_out}"
  --parameter "allow_large_dense=${rsc_allow_large_dense}"
  --parameter "species_parser=${species_label_parser}"
  --parameter "species_regex=${species_label_regex}"
  --parameter "nwkit_identity=${rsc_nwkit_identity}"
)
if [[ -s "${file_og_expression}" ]]; then
  rsc_provenance_args+=(
    --input "reconciliation_tree=${rsc_reconciliation_tree}"
    --input "species_tree=${species_tree_pruned}"
    --input "expression=${file_og_expression}"
    --input "species_traits=${file_sp_trait}"
  )
  if [[ ${pgls_run_rsc} -eq 1 ]]; then
    rsc_provenance_args+=(--input "gene_tree=${rsc_gene_tree}")
  fi
else
  rsc_provenance_args+=(--parameter "expression_input=unavailable")
fi
if [[ -s "${file_og_expression}" && -n "${rsc_expression_sample_metadata}" ]]; then
  rsc_provenance_args+=(--input "expression_sample_metadata=${rsc_expression_sample_metadata}")
fi
if [[ -s "${file_og_expression}" && -n "${species_paralog_sampling_covariance}" ]]; then
  rsc_provenance_args+=(--input "paralog_sampling_covariance=${species_paralog_sampling_covariance}")
fi
if [[ -s "${file_og_expression}" && -n "${species_label_map_tsv}" ]]; then
  rsc_provenance_args+=(--input "species_map=${species_label_map_tsv}")
fi
gg_artifact_add_input_if_present rsc_provenance_args "species_trait_metadata" "${file_sp_trait}.metadata.json"
rsc_provenance_args+=(--input "species_trait_contract=${gg_support_dir}/species_trait_contract.py" --input "gbif_contract=${gg_support_dir}/gbif_observations.py")
rsc_audit_output="diagnostic_archive=${file_og_expression_trait_audit}"
legacy_rsc_audit="${dir_output_active}/rsc_audit/${og_id}_rsc.audit.jsonl"
if [[ ! -e "${file_og_expression_trait_audit}" && -e "${legacy_rsc_audit}" ]]; then
  # Provenance compares output lists in declaration order.
  rsc_check_args=()
  for rsc_contract_arg in "${rsc_provenance_args[@]}"; do
    rsc_check_args+=("${rsc_contract_arg}")
    case "${rsc_contract_arg}" in
      trait_origins=*) rsc_check_args+=(--output "audit=${legacy_rsc_audit}") ;;
      method_status=*) rsc_check_args+=(--output "method_audit=${dir_output_active}/pgls_method_audit/${og_id}_pgls.method-audit.jsonl") ;;
      species_expression_summary=*) rsc_check_args+=(--output "species_expression_audit=${dir_output_active}/pgls_species_expression_audit/${og_id}_species_expression.audit.tsv") ;;
    esac
  done
else
  rsc_check_args=("${rsc_provenance_args[@]}" --output "${rsc_audit_output}")
fi
gg_artifact_prepare_stage rsc_needs_update run_expression_trait_pgls "${rsc_check_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${rsc_needs_update}" run_expression_trait_pgls
if [[ ${rsc_needs_update} -eq 1 && ${run_expression_trait_pgls} -eq 1 ]]; then
  gg_step_start "${task}"
  rsc_workers=1
  species_pgls_workers=1
  if [[ "${rsc_inference}" == "parametric-bootstrap" || ( ${pgls_run_rsc} -eq 1 && "${rsc_lineage_inference}" == "parametric-bootstrap" ) ]]; then
    rsc_workers=$(gg_resolve_bootstrap_workers rsc_bootstrap_workers "${rsc_bootstrap_workers:-1}") || exit $?
    if [[ "${rsc_inference}" == "parametric-bootstrap" && ",${pgls_methods}," == *,species-nwkit,* ]]; then
      species_pgls_workers=${rsc_workers}
    fi
  fi
  rsc_work_dir="${og_id}.rsc"
  expression_trait_audit_tmp="${og_id}.expression_trait_audit.zip"
  rsc_prepared_expression="${rsc_work_dir}/expression.tsv"
  rsc_prepared_traits="${rsc_work_dir}/species_traits.tsv"
  rsc_analysis_plan="${rsc_work_dir}/analysis_plan.tsv"
  rsc_metadata="${rsc_work_dir}/metadata.tsv"
  rsc_preflight_reconciliation="${rsc_work_dir}/preflight.reconciliation.tsv"
  rsc_preflight_audit="${rsc_work_dir}/preflight.audit.jsonl"
  rsc_preflight_metadata="${rsc_work_dir}/preflight.metadata.tsv"
  rsc_bundle_list="${rsc_work_dir}/bundle_list.tsv"
  rsc_combined_prefix="${rsc_work_dir}/${og_id}_rsc"
  rsc_combined_status="${rsc_work_dir}/${og_id}_rsc.status.tsv"
  rsc_combined_audit="${rsc_work_dir}/${og_id}_rsc.audit.jsonl"
  rsc_log_tmp="${rsc_work_dir}/${og_id}_rsc.log"
  pgls_log_tmp="${rsc_work_dir}/${og_id}_expression_trait_pgls.log"
  species_nwkit_tmp="${rsc_work_dir}/${og_id}_species_nwkit.pgls.tsv"
  pgls_comparison_tmp="${rsc_work_dir}/${og_id}_pgls.comparison.tsv"
  pgls_method_status_tmp="${rsc_work_dir}/${og_id}_pgls.method-status.tsv"
  pgls_method_audit_tmp="${rsc_work_dir}/${og_id}_pgls.method-audit.jsonl"
  species_expression_summary_tmp="${rsc_work_dir}/${og_id}_species_expression.tsv"
  species_expression_audit_tmp="${rsc_work_dir}/${og_id}_species_expression.audit.tsv"
  species_response_tip_summary_tmp="${rsc_work_dir}/${og_id}_species.response-tip-summary.tsv"
  species_response_sampling_covariance_tmp="${rsc_work_dir}/${og_id}_species.response-sampling-covariance.tsv"
  species_predictor_tip_summary_tmp="${rsc_work_dir}/${og_id}_species.predictor-tip-summary.tsv"
  species_predictor_sampling_covariance_tmp="${rsc_work_dir}/${og_id}_species.predictor-sampling-covariance.tsv"
  rm -rf -- "${rsc_work_dir}"
  mkdir -p "${rsc_work_dir}/bundles"
  : > "${rsc_log_tmp}"
  : > "${pgls_log_tmp}"

  rsc_preparation_status="not_estimable"
  rsc_preparation_reason="expression_input_unavailable"
  rsc_effective_responses=""
  rsc_response_biological_id=""
  rsc_response_technical_id=""
  rsc_response_batch=""
  rsc_response_standard_error_columns=""
  rsc_response_sample_size_columns=""
  if [[ -s "${file_og_expression}" ]]; then
    rsc_prepare_args=(
      prepare
      --expression "${file_og_expression}"
      --species-traits "${file_sp_trait}"
      --responses "${rsc_responses}"
      --predictors "${rsc_predictors}"
      --predictor-mode "${rsc_predictor_mode}"
      --replicate-separator "${rsc_replicate_separator}"
      --within-variance "${rsc_within_variance}"
      --predictor-biological-id "${rsc_predictor_biological_id}"
      --predictor-technical-id "${rsc_predictor_technical_id}"
      --predictor-batch "${rsc_predictor_batch}"
      --predictor-within-variance "${rsc_predictor_within_variance}"
      --predictor-standard-error-columns "${rsc_predictor_standard_error_columns}"
      --predictor-sample-size-columns "${rsc_predictor_sample_size_columns}"
      --categorical-predictors "${rsc_categorical_predictors}"
      --ordered-predictors "${rsc_ordered_predictors}"
      --factor-reference "${rsc_factor_reference}"
      --expression-output "${rsc_prepared_expression}"
      --species-traits-output "${rsc_prepared_traits}"
      --analysis-plan-output "${rsc_analysis_plan}"
      --metadata-output "${rsc_metadata}"
    )
    if [[ -n "${rsc_expression_sample_metadata}" ]]; then
      rsc_prepare_args+=(--sample-metadata "${rsc_expression_sample_metadata}")
    fi
    python "${gg_support_dir}/reconciled_speciation_contrast.py" "${rsc_prepare_args[@]}" \
      2>&1 | tee -a "${rsc_log_tmp}"

    rsc_preparation_status=$(rsc_read_metadata_value "${rsc_metadata}" status)
    rsc_preparation_reason=$(rsc_read_metadata_value "${rsc_metadata}" reason)
    rsc_effective_responses=$(rsc_read_metadata_value "${rsc_metadata}" responses)
    rsc_response_biological_id=$(rsc_read_metadata_value "${rsc_metadata}" response_biological_id)
    rsc_response_technical_id=$(rsc_read_metadata_value "${rsc_metadata}" response_technical_id)
    rsc_response_batch=$(rsc_read_metadata_value "${rsc_metadata}" response_batch)
    rsc_response_standard_error_columns=$(rsc_read_metadata_value "${rsc_metadata}" standard_error_columns)
    rsc_response_sample_size_columns=$(rsc_read_metadata_value "${rsc_metadata}" sample_size_columns)
    rsc_response_sampling_uncertainty=$(rsc_read_metadata_value "${rsc_metadata}" response_sampling_uncertainty)
    rsc_predictor_sampling_uncertainty=$(rsc_read_metadata_value "${rsc_metadata}" predictor_sampling_uncertainty)
    if [[ ${pgls_run_rsc} -eq 1 && "${rsc_model}" == "cluster-hc1" && ( "${rsc_response_sampling_uncertainty}" == "yes" || "${rsc_predictor_sampling_uncertainty}" == "yes" ) ]]; then
      echo "rsc_model=cluster-hc1 cannot use response or predictor sampling uncertainty after input preparation." >&2
      exit 1
    fi
  else
    echo "Expression-trait PGLS not estimable for ${og_id}: ${rsc_preparation_reason}" | tee -a "${rsc_log_tmp}"
  fi

  rsc_not_estimable_reason="${rsc_preparation_reason}"

  if [[ "${rsc_preparation_status}" == "ready" ]]; then
    rsc_reconcile_args=(
      reconcile
      --infile "${rsc_reconciliation_tree}"
      --species-tree "${species_tree_pruned}"
      --tree-id "${og_id}"
      --event-source "${rsc_effective_event_source}"
      --species-parser "${species_label_parser}"
      --unmatched "${rsc_unmatched}"
      --outfile "${rsc_preflight_reconciliation}"
      --audit "${rsc_preflight_audit}"
    )
    if [[ -n "${species_label_regex}" ]]; then
      rsc_reconcile_args+=(--species-regex "${species_label_regex}")
    fi
    if [[ -n "${species_label_map_tsv}" ]]; then
      rsc_reconcile_args+=(--species-map-tsv "${species_label_map_tsv}")
    fi
    nwkit "${rsc_reconcile_args[@]}" 2>&1 | tee -a "${rsc_log_tmp}"
    if [[ ${pgls_run_rsc} -eq 1 ]]; then
      python "${gg_support_dir}/reconciled_speciation_contrast.py" inspect-reconciliation \
        --reconciliation "${rsc_preflight_reconciliation}" \
        --coverage "${rsc_speciation_coverage}" \
        --min-species-events "${rsc_min_species_events}" \
        --output "${rsc_preflight_metadata}" \
        2>&1 | tee -a "${rsc_log_tmp}"
      rsc_preflight_status=$(rsc_read_metadata_value "${rsc_preflight_metadata}" status)
      rsc_preflight_reason=$(rsc_read_metadata_value "${rsc_preflight_metadata}" reason)
      if [[ -n "${rsc_preflight_reason}" ]]; then
        if [[ -n "${rsc_not_estimable_reason}" ]]; then
          rsc_not_estimable_reason+=";${rsc_preflight_reason}"
        else
          rsc_not_estimable_reason="${rsc_preflight_reason}"
        fi
      fi
    else
      rsc_preflight_status="not_requested"
      rsc_not_estimable_reason="method_not_requested"
    fi
  else
    rsc_preflight_status="not_estimable"
  fi

  if [[ ${pgls_run_rsc} -eq 0 || "${rsc_preflight_status}" != "ready" ]]; then
    if [[ -z "${rsc_not_estimable_reason}" ]]; then
      rsc_not_estimable_reason="rsc_preflight_not_estimable"
    fi
    rsc_empty_args=(
      empty-bundle
      --output-prefix "${rsc_combined_prefix}"
      --status-output "${rsc_combined_status}"
      --audit-output "${rsc_combined_audit}"
      --tree-id "${og_id}"
      --reason "${rsc_not_estimable_reason}"
    )
    if [[ -s "${rsc_preflight_reconciliation}" ]]; then
      rsc_empty_args+=(--reconciliation "${rsc_preflight_reconciliation}")
    fi
    if [[ -s "${rsc_preflight_audit}" ]]; then
      rsc_empty_args+=(--source-audit "${rsc_preflight_audit}")
    fi
    python "${gg_support_dir}/reconciled_speciation_contrast.py" "${rsc_empty_args[@]}" \
      2>&1 | tee -a "${rsc_log_tmp}"
    echo "RSC not estimable for ${og_id}: ${rsc_not_estimable_reason}" | tee -a "${rsc_log_tmp}"
  else
    printf 'analysis_id\tprefix\taudit\n' > "${rsc_bundle_list}"
    while IFS=$'\t' read -r \
      rsc_analysis_id \
      rsc_analysis_predictors \
      rsc_analysis_categorical \
      rsc_analysis_ordered \
      rsc_analysis_reference \
      rsc_analysis_predictor_se \
      rsc_analysis_predictor_n \
      rsc_origin_applicable
    do
      [[ -n "${rsc_analysis_id}" ]] || continue
      rsc_analysis_prefix="${rsc_work_dir}/bundles/${rsc_analysis_id}"
      rsc_analysis_audit="${rsc_analysis_prefix}.audit.jsonl"
      rsc_regress_args=(
        regress
        --gene-tree "${rsc_gene_tree}"
        --reconciliation-tree "${rsc_reconciliation_tree}"
        --species-tree "${species_tree_pruned}"
        --expression "${rsc_prepared_expression}"
        --species-traits "${rsc_prepared_traits}"
        --responses "${rsc_effective_responses}"
        --predictors "${rsc_analysis_predictors}"
        --tree-id "${og_id}"
        --out-prefix "${rsc_analysis_prefix}"
        --audit "${rsc_analysis_audit}"
        --event-source "${rsc_effective_event_source}"
        --species-parser "${species_label_parser}"
        --unmatched "${rsc_unmatched}"
        --gene-branch-length "${rsc_gene_branch_length}"
        --gene-evolution-model "${rsc_gene_evolution_model}"
        --species-branch-length "${rsc_species_branch_length}"
        --species-evolution-model "${rsc_species_evolution_model}"
        --event-weighting "${rsc_event_weighting}"
        --speciation-coverage "${rsc_speciation_coverage}"
        --confidence-level "${rsc_confidence_level}"
        --reconciled-model "${rsc_model}"
        --inference "${rsc_inference}"
        --bootstrap-replicates "${rsc_bootstrap_replicates}"
        --seed "${rsc_seed}"
        --reml "${rsc_reml}"
        --predictor-factor-coding "${rsc_factor_coding}"
        --predictor-categorical-replicate-policy "${rsc_categorical_replicate_policy}"
        --event-random-effect "${rsc_event_random_effect}"
        --lineage-random-slope "${rsc_lineage_random_slope}"
        --lineage-inference "${rsc_lineage_inference}"
        --lineage-leave-one-out "${rsc_lineage_leave_one_out}"
        --allow-large-dense "${rsc_allow_large_dense}"
      )
      if (( rsc_workers > 1 )); then
        rsc_regress_args+=(--bootstrap-workers "${rsc_workers}")
      fi
      if [[ ! "${rsc_gene_evolution_model}" =~ ^(brownian|independent)$ ]]; then
        rsc_regress_args+=(--gene-evolution-parameter "${rsc_gene_evolution_parameter}")
      fi
      if [[ ! "${rsc_species_evolution_model}" =~ ^(brownian|independent)$ ]]; then
        rsc_regress_args+=(--species-evolution-parameter "${rsc_species_evolution_parameter}")
      fi
      if [[ -n "${species_label_regex}" ]]; then
        rsc_regress_args+=(--species-regex "${species_label_regex}")
      fi
      if [[ -n "${species_label_map_tsv}" ]]; then
        rsc_regress_args+=(--species-map-tsv "${species_label_map_tsv}")
      fi
      if [[ -n "${rsc_response_biological_id}" ]]; then
        rsc_regress_args+=(
          --response-biological-id "${rsc_response_biological_id}"
          --response-technical-aggregation "${rsc_technical_aggregation}"
          --response-within-variance "${rsc_within_variance}"
        )
      elif [[ "${rsc_within_variance}" == "known-se" ]]; then
        rsc_regress_args+=(--response-within-variance known-se)
      fi
      if [[ -n "${rsc_response_technical_id}" ]]; then
        rsc_regress_args+=(--response-technical-id "${rsc_response_technical_id}")
      fi
      if [[ -n "${rsc_response_batch}" ]]; then
        rsc_regress_args+=(--response-batch "${rsc_response_batch}")
      fi
      if [[ -n "${rsc_response_standard_error_columns}" ]]; then
        rsc_regress_args+=(--response-standard-error-columns "${rsc_response_standard_error_columns}")
      fi
      if [[ -n "${rsc_response_sample_size_columns}" ]]; then
        rsc_regress_args+=(--response-sample-size-columns "${rsc_response_sample_size_columns}")
      fi
      if [[ -n "${rsc_predictor_biological_id}" ]]; then
        rsc_regress_args+=(
          --predictor-biological-id "${rsc_predictor_biological_id}"
          --predictor-technical-aggregation "${rsc_predictor_technical_aggregation}"
          --predictor-within-variance "${rsc_predictor_within_variance}"
        )
      elif [[ "${rsc_predictor_within_variance}" == "known-se" ]]; then
        rsc_regress_args+=(--predictor-within-variance known-se)
      fi
      if [[ -n "${rsc_predictor_technical_id}" ]]; then
        rsc_regress_args+=(--predictor-technical-id "${rsc_predictor_technical_id}")
      fi
      if [[ -n "${rsc_predictor_batch}" ]]; then
        rsc_regress_args+=(--predictor-batch "${rsc_predictor_batch}")
      fi
      if [[ "${rsc_analysis_predictor_se}" != "." ]]; then
        rsc_regress_args+=(--predictor-standard-error-columns "${rsc_analysis_predictor_se}")
      fi
      if [[ "${rsc_analysis_predictor_n}" != "." ]]; then
        rsc_regress_args+=(--predictor-sample-size-columns "${rsc_analysis_predictor_n}")
      fi
      if [[ "${rsc_analysis_categorical}" != "." ]]; then
        rsc_regress_args+=(--categorical-predictors "${rsc_analysis_categorical}")
      fi
      if [[ "${rsc_analysis_ordered}" != "." ]]; then
        rsc_regress_args+=(--ordered-predictors "${rsc_analysis_ordered}")
      fi
      if [[ "${rsc_analysis_reference}" != "." ]]; then
        rsc_regress_args+=(--predictor-reference "${rsc_analysis_reference}")
      fi
      if [[ "${rsc_origin_applicable}" == "yes" && "${rsc_categorical_origin_diagnostics}" == "stochastic-map" ]]; then
        rsc_regress_args+=(
          --categorical-origin-diagnostics stochastic-map
          --origin-map-replicates "${rsc_origin_map_replicates}"
          --origin-map-threads "${rsc_origin_map_threads}"
          --origin-min-posterior "${rsc_origin_min_posterior}"
          --origin-leave-one-out "${rsc_origin_leave_one_out}"
        )
      else
        rsc_regress_args+=(--categorical-origin-diagnostics none)
      fi
      if gg_run_with_bootstrap_threads "${rsc_workers}" nwkit "${rsc_regress_args[@]}" 2>&1 | tee -a "${rsc_log_tmp}"; then
        rsc_analysis_result="ready"
      else
        rsc_nwkit_status=${PIPESTATUS[0]}
        rsc_error_metadata="${rsc_analysis_prefix}.error.tsv"
        python "${gg_support_dir}/reconciled_speciation_contrast.py" inspect-audit-error \
          --audit "${rsc_analysis_audit}" \
          --output "${rsc_error_metadata}"
        rsc_analysis_result=$(rsc_read_metadata_value "${rsc_error_metadata}" status)
        rsc_analysis_reason=$(rsc_read_metadata_value "${rsc_error_metadata}" reason)
        if [[ "${rsc_analysis_result}" != "not_estimable" ]]; then
          echo "Fatal NWKIT failure in RSC analysis ${rsc_analysis_id}: ${rsc_analysis_reason}" >&2
          exit "${rsc_nwkit_status}"
        fi
        echo "RSC analysis ${rsc_analysis_id} is not estimable: ${rsc_analysis_reason}" | tee -a "${rsc_log_tmp}"
        python "${gg_support_dir}/reconciled_speciation_contrast.py" empty-bundle \
          --output-prefix "${rsc_analysis_prefix}" \
          --status-output "${rsc_analysis_prefix}.status.tsv" \
          --audit-output "${rsc_analysis_prefix}.empty.audit.jsonl" \
          --tree-id "${og_id}" \
          --reason "analysis_not_estimable:${rsc_analysis_reason}"
      fi
      printf '%s\t%s\t%s\n' \
        "${rsc_analysis_id}" \
        "${rsc_analysis_prefix}" \
        "${rsc_analysis_audit}" \
        >> "${rsc_bundle_list}"
    done < <(tail -n +2 "${rsc_analysis_plan}")

    python "${gg_support_dir}/reconciled_speciation_contrast.py" aggregate \
      --bundle-list "${rsc_bundle_list}" \
      --output-prefix "${rsc_combined_prefix}" \
      --status-output "${rsc_combined_status}" \
      --audit-output "${rsc_combined_audit}" \
      --source-audit "${rsc_preflight_audit}" \
      --tree-id "${og_id}" \
      --reason "${rsc_preparation_reason}" \
      2>&1 | tee -a "${rsc_log_tmp}"
  fi

  species_pgls_args=(
    --methods "${pgls_methods}"
    --tree-id "${og_id}"
    --species-tree "${species_tree_pruned}"
    --reconciliation "${rsc_preflight_reconciliation}"
    --expression "${rsc_prepared_expression}"
    --species-traits "${rsc_prepared_traits}"
    --analysis-plan "${rsc_analysis_plan}"
    --metadata "${rsc_metadata}"
    --aggregation "${species_expression_aggregation}"
    --expression-value-type "${exp_value_type}"
    --paralog-missing "${species_paralog_missing}"
    --within-variance "${rsc_within_variance}"
    --technical-aggregation "${rsc_technical_aggregation}"
    --predictor-biological-id "${rsc_predictor_biological_id}"
    --predictor-technical-id "${rsc_predictor_technical_id}"
    --predictor-batch "${rsc_predictor_batch}"
    --predictor-within-variance "${rsc_predictor_within_variance}"
    --predictor-technical-aggregation "${rsc_predictor_technical_aggregation}"
    --categorical-replicate-policy "${rsc_categorical_replicate_policy}"
    --factor-coding "${rsc_factor_coding}"
    --branch-length "${rsc_species_branch_length}"
    --response-evolution-model "${rsc_gene_evolution_model}"
    --response-evolution-parameter "${rsc_gene_evolution_parameter}"
    --predictor-evolution-model "${rsc_species_evolution_model}"
    --predictor-evolution-parameter "${rsc_species_evolution_parameter}"
    --predictor-branch-length "${rsc_species_branch_length}"
    --inference "${rsc_inference}"
    --bootstrap-replicates "${rsc_bootstrap_replicates}"
    --seed "${rsc_seed}"
    --confidence-level "${rsc_confidence_level}"
    --reml "${rsc_reml}"
    --allow-large-dense "${rsc_allow_large_dense}"
    --rsc-results "${rsc_combined_prefix}.regression.tsv"
    --rsc-status "${rsc_combined_status}"
    --native-out "${species_nwkit_tmp}"
    --comparison-out "${pgls_comparison_tmp}"
    --status-out "${pgls_method_status_tmp}"
    --audit-out "${pgls_method_audit_tmp}"
    --expression-summary-out "${species_expression_summary_tmp}"
    --expression-audit-out "${species_expression_audit_tmp}"
    --response-tip-summary-out "${species_response_tip_summary_tmp}"
    --response-sampling-covariance-out "${species_response_sampling_covariance_tmp}"
    --predictor-tip-summary-out "${species_predictor_tip_summary_tmp}"
    --predictor-sampling-covariance-out "${species_predictor_sampling_covariance_tmp}"
  )
  if [[ -n "${species_paralog_sampling_covariance}" ]]; then
    species_pgls_args+=(--paralog-sampling-covariance "${species_paralog_sampling_covariance}")
  fi
  if [[ "${rsc_preparation_status}" != "ready" || ! -s "${rsc_preflight_reconciliation}" ]]; then
    species_pgls_args+=(--empty-reason "${rsc_not_estimable_reason:-expression_trait_inputs_not_estimable}")
  fi
  if (( species_pgls_workers > 1 )); then
    species_pgls_args+=(--bootstrap-workers "${species_pgls_workers}")
  fi
  gg_run_with_bootstrap_threads "${species_pgls_workers}" python "${gg_support_dir}/species_tree_pgls.py" "${species_pgls_args[@]}" \
    2>&1 | tee -a "${pgls_log_tmp}"

  python "${gg_support_dir}/diagnostic_archive.py" pack \
    --root "${rsc_work_dir}" --destination "${expression_trait_audit_tmp}" \
    --member "${rsc_combined_audit##*/}" \
    --member "${pgls_method_audit_tmp##*/}" \
    --member "${species_expression_audit_tmp##*/}" || exit $?

  mv_out_bundle \
    "${expression_trait_audit_tmp}" "${file_og_expression_trait_audit}" \
    "${rsc_combined_status}" "${file_og_rsc_status}" \
    "${rsc_combined_prefix}.regression.tsv" "${file_og_rsc_regression}" \
    "${rsc_combined_prefix}.reconciliation.tsv" "${file_og_rsc_reconciliation}" \
    "${rsc_combined_prefix}.gene-contrasts.tsv" "${file_og_rsc_gene_contrasts}" \
    "${rsc_combined_prefix}.species-contrasts.tsv" "${file_og_rsc_species_contrasts}" \
    "${rsc_combined_prefix}.response-sampling-covariance.tsv" "${file_og_rsc_response_sampling_covariance}" \
    "${rsc_combined_prefix}.response-tip-summary.tsv" "${file_og_rsc_response_tip_summary}" \
    "${rsc_combined_prefix}.predictor-sampling-covariance.tsv" "${file_og_rsc_predictor_sampling_covariance}" \
    "${rsc_combined_prefix}.predictor-tip-summary.tsv" "${file_og_rsc_predictor_tip_summary}" \
    "${rsc_combined_prefix}.random-effects.tsv" "${file_og_rsc_random_effects}" \
    "${rsc_combined_prefix}.sensitivity.tsv" "${file_og_rsc_sensitivity}" \
    "${rsc_combined_prefix}.trait-origins.tsv" "${file_og_rsc_trait_origins}" \
    "${rsc_log_tmp}" "${file_og_rsc_log}" \
    "${species_nwkit_tmp}" "${file_og_species_nwkit_pgls}" \
    "${pgls_comparison_tmp}" "${file_og_pgls_comparison}" \
    "${pgls_method_status_tmp}" "${file_og_pgls_method_status}" \
    "${species_expression_summary_tmp}" "${file_og_species_expression_summary}" \
    "${species_response_tip_summary_tmp}" "${file_og_species_response_tip_summary}" \
    "${species_response_sampling_covariance_tmp}" "${file_og_species_response_sampling_covariance}" \
    "${species_predictor_tip_summary_tmp}" "${file_og_species_predictor_tip_summary}" \
    "${species_predictor_sampling_covariance_tmp}" "${file_og_species_predictor_sampling_covariance}" \
    "${pgls_log_tmp}" "${file_og_expression_trait_pgls_log}" || exit $?
  nwkit_version_text=$(nwkit --version 2>&1 | tail -n 1 || true)
  gg_artifact_record \
    "${rsc_provenance_args[@]}" \
    --output "${rsc_audit_output}" \
    --diagnostic "nwkit_version=${nwkit_version_text:-unknown}"
  rm -rf -- "${rsc_work_dir}"
else
  gg_step_skip "${task}"
fi

task="IQ-TREE ancestral codon sequence reconstruction for CSUBST"
disable_if_no_input_file "run_iqtree_anc" "${file_og_trimmed_aln_analysis}" "${file_og_rooted_tree_analysis}"
iqtree_anc_needs_update=0
iqtree_anc_provenance_args=(
  "${iqtree_followup_contract[@]}"
  --manifest "${file_og_iqtree_anc_provenance}"
  --step "iqtree_anc"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "trimmed_alignment=${file_og_trimmed_aln_analysis}"
  --input "rooted_tree=${file_og_rooted_tree_analysis}"
  --output "iqtree_anc=${file_og_iqtree_anc}"
  --parameter "codon_model=${codon_model}"
  --parameter "genetic_code=${genetic_code}"
)
if [[ "${csubst_nonsyn_recode}" == "3di20" ]]; then
  iqtree_anc_provenance_args+=(
    --input "full_cds_alignment=${file_og_untrimmed_aln_analysis}"
    --parameter "structural_input=full_cds_3di20_v1"
  )
fi
gg_artifact_prepare_stage iqtree_anc_needs_update run_iqtree_anc "${iqtree_anc_provenance_args[@]}" || exit $?
if [[ ${iqtree_anc_needs_update} -eq 1 && ${run_iqtree_anc} -eq 1 ]]; then
  gg_step_start "${task}"

  shopt -s nullglob
  csubst_cleanup_paths=(csubst.* csubst_search csubst_scan)
  shopt -u nullglob
  if [[ ${#csubst_cleanup_paths[@]} -gt 0 ]]; then
    rm -rf -- "${csubst_cleanup_paths[@]}"
  fi
  nwkit intersection --infile "${file_og_rooted_tree_analysis}" --drop-internal-support yes \
    --seqin "${file_og_trimmed_aln_analysis}" --seqout csubst.fasta > csubst.nwk || exit $?

  build_iqtree_mem_args
  iqtree \
    -s csubst.fasta \
    -te csubst.nwk \
    -m "${codon_model}" \
    "${iqtree_followup_args[@]}" \
    --seqtype "CODON${genetic_code}" \
    --prefix csubst \
    --ancestral \
    --rate -v \
    "${IQTREE_MEM_ARGS[@]}" \
    --seed 12345 \
    --redo

  if [[ -s csubst.rate && -s csubst.state && -s csubst.treefile ]]; then
    printf '{"schema":"genegalleon-csubst-input-v1","genetic_code":%s}\n' "${genetic_code}" > csubst.input.json
    if [[ "${csubst_nonsyn_recode}" == "3di20" ]]; then
      python "${gg_support_dir}/csubst_input_bundle.py" prepare \
        --source "${file_og_untrimmed_aln_analysis}" --tree csubst.nwk \
        --destination csubst.3di/csubst.fasta
      cp csubst.nwk csubst.3di/csubst.nwk
      iqtree -s csubst.3di/csubst.fasta -te csubst.3di/csubst.nwk \
        -m "${codon_model}" "${iqtree_followup_args[@]}" \
        --seqtype "CODON${genetic_code}" --prefix csubst.3di/csubst \
        --ancestral --rate -v "${IQTREE_MEM_ARGS[@]}" --seed 12345 --redo
      (
        cd csubst.3di
        csubst inspect --full_cds_alignment_file csubst.fasta --rooted_tree_file csubst.nwk \
          --iqtree_treefile csubst.treefile --iqtree_state csubst.state --iqtree_rate csubst.rate \
          --iqtree_iqtree csubst.iqtree --iqtree_log csubst.log --iqtree_model "${codon_model}" \
          --genetic_code "${genetic_code}" --nonsyn_recode 3di20 --threads "${GG_TASK_CPUS}" \
          --sa_state_cache auto --sa_state_cache_file csubst_3di_state_cache.npz --outdir inspect
      )
      python "${gg_support_dir}/csubst_input_bundle.py" finalize --bundle . --genetic-code "${genetic_code}"
    fi
    if [[ -e "${og_id}.iqtree.anc" ]]; then
      rm -rf -- "${og_id}.iqtree.anc"
    fi
    mkdir -p "${og_id}.iqtree.anc"
    shopt -s nullglob
    csubst_outputs=(csubst.*)
    shopt -u nullglob
    if [[ ${#csubst_outputs[@]} -eq 0 ]]; then
      echo "Expected csubst output files were not found."
      exit 1
    fi
    mv_out "${csubst_outputs[@]}" "${og_id}.iqtree.anc"
    rm -f -- "${og_id}.iqtree.anc.zip"
    zip -rq "${og_id}.iqtree.anc.zip" "${og_id}.iqtree.anc"
    python "${gg_support_dir}/atomic_zip_publish.py" \
      --source "${og_id}.iqtree.anc.zip" \
      --destination "${file_og_iqtree_anc}" \
      --expected-prefix "${og_id}.iqtree.anc" \
      --remove-source
    rm -rf -- "${og_id}.iqtree.anc"
    iqtree_version_text=$(iqtree --version 2>&1 || true)
    iqtree_version_text=${iqtree_version_text%%$'\n'*}
    gg_artifact_record \
      "${iqtree_anc_provenance_args[@]}" \
      --diagnostic "genegalleon_version=${GG_VERSION:-${SINGULARITYENV_GG_VERSION:-${APPTAINERENV_GG_VERSION:-unknown}}}" \
      --diagnostic "container_image=${gg_container_image_path:-unknown}" \
      --diagnostic "iqtree_version=${iqtree_version_text:-unknown}"
    iqtree_anc_needs_update=0
  fi
else
  gg_step_skip "${task}"
fi

# A current CSUBST table only attests to its archive. The archive must
# independently match G, even when both CSUBST producers are disabled.
if [[ "${reconciliation_backend:-generax}" == aioi &&
      ( ${run_csubst} -eq 1 || ${run_csubst_scan} -eq 1 || -s "${file_og_csubst_b}" || -s "${file_og_csubst_scan}" ) ]]; then
  if [[ ! -f "${file_og_iqtree_anc}" || ! -s "${file_og_iqtree_anc}" ]]; then
    echo "CSUBST requires an ancestral archive for G. Enable run_iqtree_anc=1." >&2
    exit 1
  fi
fi
if [[ ${iqtree_anc_needs_update} -eq 1 &&
      ( "${reconciliation_backend:-generax}" == aioi || ${run_csubst} -eq 1 || ${run_csubst_scan} -eq 1 ) ]]; then
  echo "Refusing to consume stale or unverified IQ-TREE ancestral output for CSUBST: ${file_og_iqtree_anc}" >&2
  echo "Set run_iqtree_anc=1 so it can be regenerated from the declared alignment and rooted tree." >&2
  exit 1
fi

task="CSUBST"
disable_if_no_input_file "run_csubst" "${file_og_iqtree_anc}"
csubst_needs_update=0
csubst_provenance_args=(
  --manifest "${file_og_csubst_provenance}"
  --step "csubst"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "iqtree_anc=${file_og_iqtree_anc}"
  --output "csubst_b=${file_og_csubst_b}"
  --output "csubst_cb_stats=${file_og_csubst_cb_stats}"
  --parameter "codon_model=${codon_model}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "max_arity=${csubst_max_arity}"
  --parameter "exhaustive_until=${csubst_exhaustive_until}"
  --parameter "cutoff_stat=${csubst_cutoff_stat}"
  --parameter "max_combination=${csubst_max_combination}"
  --parameter "fg_exclude_wg=${csubst_fg_exclude_wg}"
  --parameter "fg_stem_only=${csubst_fg_stem_only}"
  --parameter "nonsyn_recode=${csubst_nonsyn_recode}"
)
if [[ ${csubst_max_arity} -ge 2 ]]; then
  for ((i = 2; i <= csubst_max_arity; i++)); do
    csubst_cb_varname="file_og_csubst_cb_${i}"
    csubst_provenance_args+=(
      --optional-output "csubst_cb_${i}=${!csubst_cb_varname}"
    )
  done
fi
if [[ -s "${file_sp_trait}" ]]; then
  csubst_provenance_args+=(--input "foreground_trait=${file_sp_trait}")
  csubst_provenance_args+=(--parameter "foreground_present=1")
else
  csubst_provenance_args+=(--parameter "foreground_present=0")
fi
gg_artifact_add_input_if_present csubst_provenance_args "species_trait_metadata" "${file_sp_trait}.metadata.json"
csubst_provenance_args+=(--input "species_trait_contract=${gg_support_dir}/species_trait_contract.py" --input "gbif_contract=${gg_support_dir}/gbif_observations.py")
gg_artifact_prepare_stage csubst_needs_update run_csubst "${csubst_provenance_args[@]}" || exit $?
if [[ ${csubst_needs_update} -eq 1 && ${run_csubst} -eq 1 ]]; then
  gg_step_start "${task}"

  # csubst_cb_K files are managed optional outputs: a missing arity can be a
  # valid result, but a file from an older generation must never survive and
  # be imported into the gene-family database as if it were current.
  shopt -s nullglob
  old_csubst_cb_files=(
    "${dir_output_active}"/csubst_cb_[0-9]*/"${og_id}"_csubst_cb_*.tsv
    "${dir_output_active}"/csubst_cb_[0-9]*/"${og_id}".csubst_cb_*.tsv
  )
  shopt -u nullglob
  for old_csubst_cb_file in "${old_csubst_cb_files[@]}"; do
    old_csubst_cb_logical_path=${old_csubst_cb_file#"${dir_output_active}"/}
    if ! delete_family_output "${old_csubst_cb_logical_path}"; then
      echo "Failed to remove stale managed CSUBST output: ${old_csubst_cb_file}" >&2
      exit 1
    fi
  done

  if [[ -s "${file_sp_trait}" ]]; then
    echo "CSUBST foreground specification file: ${file_sp_trait}"
    first_trait_header=""
    IFS= read -r first_trait_header < "${file_sp_trait}" || true
    if [[ "${first_trait_header}" == *" "* ]]; then
      echo "Column names should not contain spaces: ${file_sp_trait}"
      echo "Exiting."
      exit 1
    fi
    write_csubst_foreground_table "${file_sp_trait}" "foreground.tsv"
    foreground_params=(--foreground foreground.tsv --fg_format 2)
  else
    echo 'Foreground specification file was not found. CSUBST will run without it.'
    foreground_params=()
  fi
  shopt -s nullglob
  csubst_cleanup_paths=(csubst.*)
  shopt -u nullglob
  if [[ ${#csubst_cleanup_paths[@]} -gt 0 ]]; then
    rm -rf -- "${csubst_cleanup_paths[@]}"
  fi
  if [[ -z "${og_id:-}" ]]; then
    echo "og_id is empty. Refusing to run cleanup pattern."
    exit 1
  fi
  shopt -s nullglob
  og_cleanup_paths=("${og_id}".*)
  shopt -u nullglob
  if [[ ${#og_cleanup_paths[@]} -gt 0 ]]; then
    rm -rf -- "${og_cleanup_paths[@]}"
  fi
  gg_extract_expected_zip_prefix \
    "${file_og_iqtree_anc}" \
    "${og_id}.iqtree.anc"
  csubst_input_base="./${og_id}.iqtree.anc/csubst"
  csubst_alignment_option="--alignment_file"
  csubst_3di_params=()
  if [[ "${csubst_nonsyn_recode}" == "3di20" ]]; then
    python "${gg_support_dir}/csubst_input_bundle.py" validate --bundle "./${og_id}.iqtree.anc"
    csubst_input_base="./${og_id}.iqtree.anc/csubst.3di/csubst"
    csubst_alignment_option="--full_cds_alignment_file"
    csubst_3di_params=(--sa_state_cache yes --sa_state_cache_file "./${og_id}.iqtree.anc/csubst.3di/csubst_3di_state_cache.npz")
  fi
  csubst_search_dir="csubst_search"

  csubst search \
    --genetic_code "${genetic_code}" \
    "${csubst_alignment_option}" "${csubst_input_base}.fasta" \
    "${csubst_3di_params[@]}" \
    --rooted_tree_file "${csubst_input_base}.nwk" \
    --iqtree_treefile "${csubst_input_base}.treefile" \
    --iqtree_state "${csubst_input_base}.state" \
    --iqtree_rate "${csubst_input_base}.rate" \
    --iqtree_iqtree "${csubst_input_base}.iqtree" \
    --iqtree_log "${csubst_input_base}.log" \
    --iqtree_model "${codon_model}" \
    --max_arity "${csubst_max_arity}" \
    --exhaustive_until "${csubst_exhaustive_until}" \
    --cutoff_stat "${csubst_cutoff_stat}" \
    --max_combination "${csubst_max_combination}" \
    --fg_exclude_wg "${csubst_fg_exclude_wg}" \
    --fg_stem_only "${csubst_fg_stem_only}" \
    --nonsyn_recode "${csubst_nonsyn_recode}" \
    --expectation_method "codon_model" \
    --threads "${GG_TASK_CPUS}" \
    "${foreground_params[@]}"

  csubst_b_src=""
  csubst_cb_stats_src=""
  for candidate in "${csubst_search_dir}/csubst_b.tsv" "csubst_b.tsv"; do
    if [[ -s "${candidate}" ]]; then
      csubst_b_src="${candidate}"
      break
    fi
  done
  for candidate in "${csubst_search_dir}/csubst_cb_stats.tsv" "csubst_cb_stats.tsv"; do
    if [[ -s "${candidate}" ]]; then
      csubst_cb_stats_src="${candidate}"
      break
    fi
  done

  if [[ -n "${csubst_b_src}" && -n "${csubst_cb_stats_src}" ]]; then
    echo "CSUBST was successful."
    mv_out "${csubst_b_src}" "${file_og_csubst_b}"
    mv_out "${csubst_cb_stats_src}" "${file_og_csubst_cb_stats}"
    if [[ ${csubst_max_arity} -ge 2 ]]; then
      for ((i = 2; i <= csubst_max_arity; i++)); do
        csubst_cb_src=""
        for candidate in "${csubst_search_dir}/csubst_cb_${i}.tsv" "csubst_cb_${i}.tsv"; do
          if [[ -e "${candidate}" ]]; then
            csubst_cb_src="${candidate}"
            break
          fi
        done
        if [[ -n "${csubst_cb_src}" ]]; then
          my_csubst_file=file_og_csubst_cb_${i}
          mv_out "${csubst_cb_src}" "${!my_csubst_file}"
        fi
      done
    fi
    csubst_version_text=$(csubst --version 2>&1 || true)
    csubst_version_text=${csubst_version_text%%$'\n'*}
    gg_artifact_record \
      "${csubst_provenance_args[@]}" \
      --diagnostic "genegalleon_version=${GG_VERSION:-${SINGULARITYENV_GG_VERSION:-${APPTAINERENV_GG_VERSION:-unknown}}}" \
      --diagnostic "container_image=${gg_container_image_path:-unknown}" \
      --diagnostic "csubst_version=${csubst_version_text:-unknown}"
    csubst_needs_update=0
  else
    echo "CSUBST failed."
  fi
else
  gg_step_skip "${task}"
fi

if [[ ${csubst_needs_update} -eq 1 && ( "${reconciliation_backend:-generax}" == aioi ||
      ( ${run_csubst} -ne 1 && ${run_summary} -eq 1 && -s "${file_og_csubst_b}" ) ) ]]; then
  echo "Refusing to include stale or unverified CSUBST output in stat_branch: ${file_og_csubst_b}" >&2
  echo "Set run_csubst=1 so it can be regenerated from the declared IQ-TREE archive and parameters." >&2
  exit 1
fi

task="CSUBST scan"
disable_if_no_input_file "run_csubst_scan" "${file_og_iqtree_anc}" "${file_sp_trait}"
csubst_scan_needs_update=0
csubst_scan_provenance_args=(
  --manifest "${file_og_csubst_scan_provenance}"
  --step "csubst_scan"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --input "iqtree_anc=${file_og_iqtree_anc}"
  --input "foreground_trait=${file_sp_trait}"
  --output "csubst_scan=${file_og_csubst_scan}"
  --output "csubst_scan_units=${file_og_csubst_scan_units}"
  --output "csubst_scan_audit=${file_og_csubst_scan_audit}"
  --parameter "scan_inference_contract=analytical_bh_global_v1"
  --parameter "codon_model=${codon_model}"
  --parameter "genetic_code=${genetic_code}"
  --parameter "scan_unit_mode=${csubst_scan_unit_mode}"
  --parameter "scan_match=${csubst_scan_match}"
  --parameter "scan_min_event_pp=${csubst_scan_min_event_pp}"
  --parameter "scan_min_support=${csubst_scan_min_support}"
  --parameter "scan_other_scope=${csubst_scan_other_scope}"
  --parameter "scan_pvalue_calibration=none"
  --parameter "scan_n_permutations=0"
  --parameter "scan_site_plot=${csubst_scan_site_plot}"
  --parameter "tree_site_plot_format=${csubst_scan_tree_site_plot_format}"
  --parameter "tree_site_plot_max_sites=${csubst_scan_tree_site_plot_max_sites}"
  --parameter "nonsyn_recode=${csubst_nonsyn_recode}"
)
if [[ "${csubst_scan_site_plot}" == "yes" ]]; then
  csubst_scan_provenance_args+=(--optional-output "csubst_scan_plot=${file_og_csubst_scan_plot}")
fi
gg_artifact_add_input_if_present csubst_scan_provenance_args "species_trait_metadata" "${file_sp_trait}.metadata.json"
csubst_scan_provenance_args+=(--input "species_trait_contract=${gg_support_dir}/species_trait_contract.py" --input "gbif_contract=${gg_support_dir}/gbif_observations.py")
gg_artifact_prepare_stage csubst_scan_needs_update run_csubst_scan "${csubst_scan_provenance_args[@]}" || exit $?
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${csubst_scan_needs_update}" run_csubst_scan
if [[ ${csubst_scan_needs_update} -eq 1 && ${run_csubst_scan} -eq 1 ]]; then
  gg_step_start "${task}"

  echo "CSUBST scan foreground specification file: ${file_sp_trait}"
  first_trait_header=""
  IFS= read -r first_trait_header < "${file_sp_trait}" || true
  if [[ "${first_trait_header}" == *" "* ]]; then
    echo "Column names should not contain spaces: ${file_sp_trait}"
    echo "Exiting."
    exit 1
  fi
  write_csubst_foreground_table "${file_sp_trait}" "foreground.tsv"

  if ! csubst scan -h >/dev/null 2>&1; then
    echo "csubst scan is unavailable in this runtime. Rebuild the GeneGalleon container with a csubst version that provides the scan subcommand."
    exit 1
  fi

  shopt -s nullglob
  csubst_cleanup_paths=(csubst.* csubst_scan)
  shopt -u nullglob
  if [[ ${#csubst_cleanup_paths[@]} -gt 0 ]]; then
    rm -rf -- "${csubst_cleanup_paths[@]}"
  fi
  if [[ -e "${og_id}.iqtree.anc" ]]; then
    rm -rf -- "${og_id}.iqtree.anc"
  fi
  gg_extract_expected_zip_prefix \
    "${file_og_iqtree_anc}" \
    "${og_id}.iqtree.anc"
  csubst_input_base="./${og_id}.iqtree.anc/csubst"
  csubst_alignment_option="--alignment_file"
  csubst_3di_params=()
  if [[ "${csubst_nonsyn_recode}" == "3di20" ]]; then
    python "${gg_support_dir}/csubst_input_bundle.py" validate --bundle "./${og_id}.iqtree.anc"
    csubst_input_base="./${og_id}.iqtree.anc/csubst.3di/csubst"
    csubst_alignment_option="--full_cds_alignment_file"
    csubst_3di_params=(--sa_state_cache yes --sa_state_cache_file "./${og_id}.iqtree.anc/csubst.3di/csubst_3di_state_cache.npz")
  fi
  csubst_scan_dir="csubst_scan"

  csubst scan \
    --genetic_code "${genetic_code}" \
    "${csubst_alignment_option}" "${csubst_input_base}.fasta" \
    "${csubst_3di_params[@]}" \
    --rooted_tree_file "${csubst_input_base}.nwk" \
    --iqtree_treefile "${csubst_input_base}.treefile" \
    --iqtree_state "${csubst_input_base}.state" \
    --iqtree_rate "${csubst_input_base}.rate" \
    --iqtree_iqtree "${csubst_input_base}.iqtree" \
    --iqtree_log "${csubst_input_base}.log" \
    --iqtree_model "${codon_model}" \
    --iqtree_outdir "${csubst_scan_dir}/iqtree" \
    --foreground foreground.tsv \
    --fg_format 2 \
    --scan_unit_mode "${csubst_scan_unit_mode}" \
    --scan_match "${csubst_scan_match}" \
    --scan_min_event_pp "${csubst_scan_min_event_pp}" \
    --scan_min_support "${csubst_scan_min_support}" \
    --scan_other_scope "${csubst_scan_other_scope}" \
    --scan_pvalue_calibration none \
    --scan_n_permutations 0 \
    --scan_site_plot "${csubst_scan_site_plot}" \
    --tree_site_plot_format "${csubst_scan_tree_site_plot_format}" \
    --tree_site_plot_max_sites "${csubst_scan_tree_site_plot_max_sites}" \
    --nonsyn_recode "${csubst_nonsyn_recode}" \
    --threads "${GG_TASK_CPUS}" \
    --outdir "${csubst_scan_dir}" \
    --output_prefix csubst || exit $?

  if [[ -s "${csubst_scan_dir}/csubst_scan.tsv" && -s "${csubst_scan_dir}/csubst_scan_units.tsv" ]]; then
    if [[ ! -s "${csubst_scan_dir}/csubst_scan_calibration.json" || ! -s "${csubst_scan_dir}/csubst_scan_inference.json" ]]; then
      echo "CSUBST scan inference records are missing. Rebuild the runtime with current CSUBST and rerun scan." >&2
      exit 1
    fi
    # The two public tables are already kept with their own provenance.
    python "${gg_support_dir}/diagnostic_archive.py" pack \
      --root "${csubst_scan_dir}" \
      --input inputs/alignment.fasta "${csubst_input_base}.fasta" \
      --input inputs/rooted_tree.nwk "${csubst_input_base}.nwk" \
      --input inputs/foreground.tsv foreground.tsv \
      --external csubst_scan.tsv "${file_og_csubst_scan#"${dir_output_active}"/}" \
      --external csubst_scan_units.tsv "${file_og_csubst_scan_units#"${dir_output_active}"/}" \
      --destination "${og_id}.csubst_scan_audit.zip" || exit $?
    echo "CSUBST scan was successful."
    mv_out_bundle \
      "${csubst_scan_dir}/csubst_scan.tsv" "${file_og_csubst_scan}" \
      "${csubst_scan_dir}/csubst_scan_units.tsv" "${file_og_csubst_scan_units}" \
      "${og_id}.csubst_scan_audit.zip" "${file_og_csubst_scan_audit}" || exit $?
    shopt -s nullglob
    csubst_scan_foreground_branch_files=("${csubst_scan_dir}"/csubst_foreground_branch*.txt)
    shopt -u nullglob
    for csubst_scan_foreground_branch_file in "${csubst_scan_foreground_branch_files[@]}"; do
      csubst_scan_foreground_branch_name=$(basename "${csubst_scan_foreground_branch_file}")
      csubst_scan_foreground_branch_suffix="${csubst_scan_foreground_branch_name#csubst_foreground_branch}"
      mv_out \
        "${csubst_scan_foreground_branch_file}" \
        "${dir_output_active}/csubst_scan_foreground_branch/${og_id}_csubst_foreground_branch${csubst_scan_foreground_branch_suffix}"
    done
    if [[ -e "${csubst_scan_dir}/csubst_scan.tree_site.${csubst_scan_tree_site_plot_format}" ]]; then
      mv_out "${csubst_scan_dir}/csubst_scan.tree_site.${csubst_scan_tree_site_plot_format}" "${file_og_csubst_scan_plot}"
    fi
    if [[ -e "${csubst_scan_dir}/csubst.log" ]]; then
      mv_out "${csubst_scan_dir}/csubst.log" "${file_og_csubst_scan_log}"
    fi
    csubst_version_text=$(csubst --version 2>&1 || true)
    csubst_version_text=${csubst_version_text%%$'\n'*}
    gg_artifact_record \
      "${csubst_scan_provenance_args[@]}" \
      --diagnostic "genegalleon_version=${GG_VERSION:-${SINGULARITYENV_GG_VERSION:-${APPTAINERENV_GG_VERSION:-unknown}}}" \
      --diagnostic "container_image=${gg_container_image_path:-unknown}" \
      --diagnostic "csubst_version=${csubst_version_text:-unknown}"
    csubst_scan_needs_update=0
  else
    echo "CSUBST scan failed."
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      echo "CSUBST scan did not produce the required tables for G." >&2
      exit 1
    fi
  fi
  rm -rf -- "${og_id}.iqtree.anc" "${csubst_scan_dir}"
else
  gg_step_skip "${task}"
fi
# shellcheck shell=bash
# Sourced by gg_gene_evolution_core.sh.

if [[ ${gene_evolution_plot_only} -eq 1 ]]; then
  # Run flags select analysis files as well as stages. Recover the exact files
  # recorded by the summary before auditing it, while leaving execution off.
  recorded_summary_paths=$(python "${gg_support_dir}/summary_analysis_paths.py" \
    --manifest "${file_og_summary_provenance}" \
    --logical-root "${dir_output_active}") || exit 1
  while IFS=$'\t' read -r analysis_slot analysis_path; do
    [[ -n ${analysis_slot} ]] || continue
    set_analysis_file "${analysis_slot}" "${analysis_path}"
  done <<< "${recorded_summary_paths}"
  unset recorded_summary_paths analysis_slot analysis_path
fi

task="summary statistics"
# NWKIT logged the initial tree. The legacy gene-tree PGLS table also
# has no producer that binds it to the optimized G.
summary_rooting_log="${file_og_rooted_log}"
summary_gene_pgls="${file_og_gene_pgls}"
summary_native_ou_model="${file_og_native_ou_prefix}.model.json"
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  summary_rooting_log=""
  summary_gene_pgls=""
  # Only the enabled OU stage verifies the expression data and fit settings.
  if [[ ${run_native_ou} != 1 ]]; then summary_native_ou_model=""; fi
  # Either consumer may be re-enabled by its provenance check after the synteny stage.
  if [[ -s "${file_og_synteny}" &&
        ( ( ${treevis_synteny} != 1 && ${treevis_synteny_similarity} != 1 ) ||
          ( ${run_summary:-0} != 1 && ${run_tree_plot:-0} != 1 ) ) ]]; then
    echo "Enable treevis_synteny=1 and either run_summary=1 or run_tree_plot=1 to verify the existing synteny table before use with aioi." >&2
    exit 1
  fi
fi
summary_input_files=(
  "${summary_native_ou_model}"
  "${species_tree_pruned}"
  "${file_og_untrimmed_aln_analysis}"
  "${file_og_trimmed_aln_analysis}"
  "${file_og_unrooted_tree_analysis}"
  "${file_og_rooted_tree_analysis}"
  "${summary_rooting_log}"
  "${file_og_reconciliation}"
  "${dir_output_active}/artifact_provenance/${og_id}.reconciliation.json"
  "${file_og_generax_xml}"
  "${dir_output_active}/artifact_provenance/${og_id}.generax.json"
  "${file_og_root_candidates}"
  "${file_og_dated_tree_analysis}"
  "${file_og_dated_tree_log}"
  "${file_og_generax_nhx}"
  "${file_og_expression}"
  "${file_og_mapdnds_table}"
  "${file_og_codeml_two_ratio}"
  "${file_og_gff_info}"
  "${file_og_fimo}"
  "${file_og_promoter_fasta}"
  "${file_og_asr_intron_summary}"
  "${file_og_csubst_b}"
  "${summary_gene_pgls}"
  "${file_og_pgls_comparison}"
  "${file_og_pgls_method_status}"
  "${file_og_rsc_status}"
  "${file_og_rsc_regression}"
  "${file_og_rpsblast}"
  "${file_og_uniprot_annotation}"
  "${file_og_cdskit_localize}"
  "${file_og_synteny}"
)
task="Synteny neighborhood grouping"
if [[ ${gene_evolution_plot_only} -ne 1 ]] && [[ ${treevis_synteny} -eq 1 || ${treevis_synteny_similarity} -eq 1 ]] && { [[ ${run_summary} -eq 1 ]] || [[ ${run_tree_plot} -eq 1 ]]; }; then
  synteny_source_dir="${dir_sp_cds}"
  synteny_sequence_mode="cds"
  synteny_lock_dir="${file_og_parameters_dir}/synteny_locks"
  if [[ -n "${representative_inputs}" ]]; then
    synteny_source_dir="${dir_sp_protein_input}"
    synteny_sequence_mode="protein"
    synteny_lock_dir="${dir_synteny_gene_cache}/.locks"
  elif [[ "${input_sequence_mode}" == "protein" ]] && species_protein_input_has_files; then
    synteny_source_dir="${dir_sp_protein_input}"
    synteny_sequence_mode="protein"
    synteny_lock_dir="${dir_synteny_gene_cache}/.locks"
  fi
  run_synteny_generation=1
  synteny_needs_update=0
  synteny_provenance_args=(
    --manifest "${dir_output_active}/artifact_provenance/${og_id}.synteny.json"
    --step "synteny"
    --family-id "${og_id}"
    --logical-root "${dir_output_active}"
    --workspace-root "${gg_workspace_dir}"
    --input "primary_fasta=${file_og_primary_fasta}"
    --input "synteny_implementation=${gg_support_dir}/synteny_neighbors.py"
    --input "gff_reader_implementation=${gg_support_dir}/gff2genestat.py"
    --input "representative_implementation=${gg_support_dir}/representative_selection.py"
    --input "feature_structure_implementation=${gg_support_dir}/gff_feature_structure.py"
    --optional-output "synteny=${file_og_synteny}"
    --parameter "input_sequence_mode=${synteny_sequence_mode}"
    --parameter "window=${synteny_search_window}"
    --parameter "missing_annotation=skip"
    --parameter "nonlocal_gene_policy=${synteny_nonlocal_gene_policy}"
    --parameter "query_blast_evalue=${query_blast_evalue}"
    --parameter "auto_evalue_cutoffs=${query_blast_auto_evalue_maxlen_cutoffs}"
    --parameter "genetic_code=${genetic_code}"
    --parameter "sequence_dir_present=$([[ -d "${synteny_source_dir}" ]] && echo 1 || echo 0)"
    --parameter "gff_dir_present=$([[ -d "${dir_sp_gff}" ]] && echo 1 || echo 0)"
  )
  if [[ -d "${synteny_source_dir}" ]]; then
    synteny_provenance_args+=(--input "species_sequences=${synteny_source_dir}")
  fi
  if [[ -d "${dir_sp_gff}" ]]; then
    synteny_provenance_args+=(--input "species_gff=${dir_sp_gff}")
  fi
  synteny_genetic_code_args=()
  if [[ -s "${file_species_genetic_code}" ]]; then
    synteny_provenance_args+=(--input "species_genetic_code=${file_species_genetic_code}")
    synteny_genetic_code_args=(--genetic-codes "${file_species_genetic_code}")
  fi
  if [[ -n "${representative_map}" ]]; then
    synteny_provenance_args+=(--input "representative_map=${representative_map}")
  fi
  gg_artifact_prepare_stage synteny_needs_update run_synteny_generation "${synteny_provenance_args[@]}" || exit $?
  if [[ ${synteny_needs_update} -eq 1 ]]; then
    gg_step_start "${task}"
    rm -f -- "${file_og_synteny}"
    if [[ ! -d "${synteny_source_dir}" ]]; then
      echo "Sequence directory not found. Skipping synteny panel input generation: ${synteny_source_dir}"
    elif [[ ! -d "${dir_sp_gff}" ]]; then
      echo "species_gff directory not found. Skipping synteny panel input generation: ${dir_sp_gff}"
    elif [[ ! -s "${file_og_primary_fasta}" ]]; then
      echo "Focal sequence fasta file not found. Skipping synteny panel input generation: ${file_og_primary_fasta}"
    else
      synteny_evalue="${query_blast_evalue}"
      if [[ "$(printf '%s' "${query_blast_evalue}" | tr '[:upper:]' '[:lower:]')" == "auto" ]]; then
        synteny_evalue_status=0
        if ! prepare_synteny_evalue_fasta; then
          echo "Failed to prepare amino-acid FASTA for synteny query_blast_evalue=auto: ${file_og_primary_fasta}"
          synteny_evalue_status=1
        elif ! resolve_query_blast_evalue "${query_blast_evalue}" "${synteny_evalue_query_fasta}" "${query_blast_auto_evalue_maxlen_cutoffs}"; then
          synteny_evalue_status=1
        fi
        if [[ -n "${synteny_evalue_tmp_fasta}" ]]; then
          rm -f -- "${synteny_evalue_tmp_fasta}"
        fi
        [[ ${synteny_evalue_status} -eq 0 ]] || exit 1
        synteny_evalue="${effective_query_blast_evalue}"
        echo "synteny auto E-value: query_count=${query_blast_query_num_seqs} min_aa_len=${query_blast_query_min_aa_len} avg_aa_len=${query_blast_query_avg_aa_len} max_aa_len=${query_blast_query_max_aa_len}"
        echo "synteny auto E-value: cutoffs=${query_blast_auto_evalue_maxlen_cutoffs} effective_synteny_evalue=${synteny_evalue}"
      fi
      python "${gg_support_dir}/synteny_neighbors.py" "${representative_map_args[@]}" "${synteny_genetic_code_args[@]}" \
        --focal_cds_fasta "${file_og_primary_fasta}" \
        --dir_sp_cds "${synteny_source_dir}" \
        --dir_sp_gff "${dir_sp_gff}" \
        --cache_dir "${dir_synteny_gene_cache}" \
        --lock_dir "${synteny_lock_dir}" \
        --gff2genestat_script "${gg_support_dir}/gff2genestat.py" \
        --input_sequence_mode "${synteny_sequence_mode}" \
        --missing-annotation skip \
        --nonlocal-gene-policy "${synteny_nonlocal_gene_policy}" \
        --window "${synteny_search_window}" \
        --evalue "${synteny_evalue}" \
        --genetic_code "${genetic_code}" \
        --threads "${GG_TASK_CPUS}" \
        --outfile "${file_og_synteny}"
      if [[ ! -s "${file_og_synteny}" ]]; then
        echo "No synteny links were generated: ${file_og_synteny}"
      fi
    fi
    gg_artifact_record "${synteny_provenance_args[@]}"
  else
    gg_step_skip "${task}"
  fi
else
  gg_step_skip "${task}"
fi
task="summary statistics"
if [[ ${gene_evolution_plot_only} -eq 1 ]]; then
  gg_skip_disabled_artifact_checks=0
  gene_plot_only_stale_policy=${artifact_stale_policy:-stop}
  artifact_stale_policy=stop
fi
summary_needs_update=0
summary_outputs_changed=0
summary_provenance_args=(
  --manifest "${file_og_summary_provenance}"
  --step "summary_statistics"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --output "stat_branch=${file_og_stat_branch}"
  --output "stat_tree=${file_og_stat_tree}"
  --optional-output "stat_species_branch=${file_og_stat_species_branch}"
  --optional-output "reconciliation_events=${file_og_reconciliation_events}"
  --input "orthogroup_statistics_script=${gg_support_dir}/orthogroup_statistics.py"
  --input "species_branch_statistics_script=${gg_support_dir}/species_branch_statistics.py"
  --input "reconciliation_parser_script=${gg_support_dir}/reconciliation_database.py"
  --parameter "species_branch_statistics_contract=species_reconciliation_v1"
  --parameter "association_summary=status_counts_v2"
  --parameter "sister_semantics=unique_or_sentinel"
  --parameter "clade_ortholog_prefix=${treevis_clade_ortholog_prefix}"
  --parameter "mode_gene_evolution=${mode_gene_evolution}"
  --parameter "treevis_query_marker=${treevis_query_marker}"
  --parameter "query_blast_coverage=${query_blast_coverage}"
)
for summary_input_index in "${!summary_input_files[@]}"; do
  summary_input=${summary_input_files[${summary_input_index}]}
  if [[ -e "${summary_input}" ]]; then
    summary_provenance_args+=(--input "input_${summary_input_index}=${summary_input}")
  fi
done
if [[ "${mode_gene_evolution}" == "query2family" ]]; then
  for query_summary_input_spec in \
    "query_gene=${file_query_gene:-}" \
    "query_aa_fasta=${file_og_query_aa_fasta}" \
    "query_blast=${file_og_query_blast}"
  do
    query_summary_input_path=${query_summary_input_spec#*=}
    if [[ -e "${query_summary_input_path}" ]]; then
      summary_provenance_args+=(--input "${query_summary_input_spec}")
    fi
  done
fi
summary_legacy_policy=${artifact_legacy_policy:-adopt}
# Legacy tables may assign an arbitrary sister at a multifurcation.
if [[ "${summary_legacy_policy}" == "adopt" ]]; then summary_legacy_policy=rebuild; fi
if [[ "${gene_evolution_plot_frozen_summary:-0}" == 1 ]]; then
  summary_legacy_policy=stop
  summary_provenance_args+=(--frozen-family-summary)
  if [[ -n "${gene_evolution_plot_producer_support}" ]]; then
    summary_provenance_args+=(--producer-support-dir "${gene_evolution_plot_producer_support}")
  fi
  artifact_legacy_policy="${summary_legacy_policy}" gg_artifact_set_needs_update summary_needs_update "${summary_provenance_args[@]}" || exit $?
else
  artifact_legacy_policy="${summary_legacy_policy}" gg_artifact_prepare_stage summary_needs_update run_summary "${summary_provenance_args[@]}" || exit $?
fi
disable_if_no_input_file "run_summary" "${file_og_rooted_tree_analysis}"
[[ "${reconciliation_backend:-generax}" != aioi ]] || require_aioi_producer "${summary_needs_update}" run_summary
if [[ ${summary_needs_update} -eq 1 && ${run_summary} -eq 1 ]]; then
  gg_step_start "${task}"

  if [[ ${run_tree_pruning} -eq 1 || "${reconciliation_backend}" == aioi ]]; then
    generax2orthogroup_statistics="PLACEHOLDER" # generax nhx should be pruned to get used here.
  else
    generax2orthogroup_statistics=${file_og_generax_nhx}
  fi
  generax_ufboot_for_summary="PLACEHOLDER"
  if { [[ ${run_generax} -eq 1 ]] || [[ ${statistics_reuse_generax} -eq 1 ]]; } &&
    [[ -s "${file_og_iqtree_generax_ufboot}" && -s "${file_og_unrooted_tree_analysis}" ]]; then
    # After optional pruning this slot is the matching pruned descendant of
    # the GeneRax-topology support tree.
    generax_ufboot_for_summary=${file_og_unrooted_tree_analysis}
  fi
  summary_untrimmed_fasta="PLACEHOLDER"
  summary_trimmed_fasta="PLACEHOLDER"
  summary_promoter_fasta="PLACEHOLDER"
  if [[ -s "${file_og_untrimmed_aln_analysis}" ]]; then
    summary_untrimmed_fasta="${file_og_untrimmed_aln_analysis}"
  fi
  if [[ -s "${file_og_trimmed_aln_analysis}" ]]; then
    summary_trimmed_fasta="${file_og_trimmed_aln_analysis}"
  fi
  if [[ -s "${file_og_promoter_fasta}" ]]; then
    summary_promoter_fasta="${file_og_promoter_fasta}"
  fi

  species_branch_for_summary="PLACEHOLDER"
  if [[ -s "${species_tree_pruned}" ]]; then
    summary_generax_args=()
    if [[ "${reconciliation_backend}" == generax ]]; then
      summary_generax_args=(--generax-tree "${file_og_generax_nhx}"
        --generax-xml "${file_og_generax_xml}" --generax-model "${generax_rec_model}"
        --generax-manifest "${dir_output_active}/artifact_provenance/${og_id}.generax.json")
    fi
    python "${gg_support_dir}/species_branch_statistics.py" \
      --family-id "${og_id}" --species-tree "${species_tree_pruned}" \
      --gene-tree "${lca_input_rooted_tree}" --lca "${file_og_reconciliation}" \
      --lca-manifest "${dir_output_active}/artifact_provenance/${og_id}.reconciliation.json" \
      "${summary_generax_args[@]}" \
      --bundle-out orthogroup.reconciliation.json --stats-out orthogroup.species_branch.tsv
    species_branch_for_summary=orthogroup.species_branch.tsv
  fi

  python "${gg_support_dir}/orthogroup_statistics.py" \
    --species_tree "${species_tree_pruned}" \
    --untrimmed_aln "${summary_untrimmed_fasta}" \
    --trimmed_aln "${summary_trimmed_fasta}" \
    --unrooted_tree "${file_og_unrooted_tree_analysis}" \
    --generax_ufboot_tree "${generax_ufboot_for_summary}" \
    --rooted_tree "${file_og_rooted_tree_analysis}" \
    --rooting_log "${summary_rooting_log}" \
    --reconciliation "${file_og_reconciliation}" \
    --species_branch_stats "${species_branch_for_summary}" \
    --dated_tree "${file_og_dated_tree_analysis}" \
    --dated_log "${file_og_dated_tree_log}" \
    --generax_nhx "${generax2orthogroup_statistics}" \
    --native_ou_model "${summary_native_ou_model}" \
    --expression "${file_og_expression}" \
    --mapdnds_table "${file_og_mapdnds_table}" \
    --codeml_tsv "${file_og_codeml_two_ratio}" \
    --character_gff "${file_og_gff_info}" \
    --fimo "${file_og_fimo}" \
    --promoter_fasta "${summary_promoter_fasta}" \
    --asr_intron "${file_og_asr_intron_summary}" \
    --csubst_b "${file_og_csubst_b}" \
    --gene_pgls_stats "${summary_gene_pgls}" \
    --pgls_comparison "${file_og_pgls_comparison}" \
    --pgls_method_status "${file_og_pgls_method_status}" \
    --rsc_status "${file_og_rsc_status}" \
    --rsc_regression "${file_og_rsc_regression}" \
    --rpsblast "${file_og_rpsblast}" \
    --uniprot "${file_og_uniprot_annotation}" \
    --cdskit_localize "${file_og_cdskit_localize}" \
    --synteny "${file_og_synteny}" \
    --clade_ortholog_prefix "${treevis_clade_ortholog_prefix}"

  #--csubst_cb_stats ${file_og_csubst_cb_stats} \ # Does not support --arity 3 or larger

  cp_out orthogroup.branch.tsv "${file_og_stat_branch}"
  cp_out orthogroup.tree.tsv "${file_og_stat_tree}"
  if [[ -s "${species_tree_pruned}" ]]; then
    cp_out orthogroup.species_branch.tsv "${file_og_stat_species_branch}"
    cp_out orthogroup.reconciliation.json "${file_og_reconciliation_events}"
  else
    delete_family_output "stat_species_branch/${og_id}_stat.species_branch.tsv" || exit $?
    delete_family_output "reconciliation_events/${og_id}_reconciliation.json" || exit $?
  fi
  summary_outputs_changed=1

else
  gg_step_skip "${task}"
fi

if [[ ${summary_needs_update} -eq 1 && ${run_summary} -ne 1 ]] && { [[ ${run_tree_plot} -eq 1 ]] || [[ "${mode_gene_evolution}" == "query2family" && ${treevis_query_marker} -eq 1 ]]; }; then
  echo "Refusing to consume stale or unverified summary outputs: ${file_og_stat_branch}, ${file_og_stat_tree}" >&2
  echo "Set run_summary=1 so they can be regenerated from the declared inputs and parameters." >&2
  exit 1
fi
if [[ ${gene_evolution_plot_only} -eq 1 ]]; then
  artifact_stale_policy=${gene_plot_only_stale_policy}
fi

task="Query marker annotation"
if [[ "${mode_gene_evolution}" == "query2family" && ${treevis_query_marker} -eq 1 && -s "${file_og_stat_branch}" ]]; then
  query_marker_needs_update=0
  if ! awk -F $'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "query_marker") found = 1; exit(found ? 0 : 1) }' "${file_og_stat_branch}"; then
    query_marker_needs_update=1
  fi
  if [[ ${query_marker_needs_update} -eq 1 ]]; then
    gg_step_start "${task}"
    python "${gg_support_dir}/annotate_stat_branch_query_markers.py" \
      --stat_branch "${file_og_stat_branch}" \
      --query_gene "${file_query_gene}" \
      --query_aa_fasta "${file_og_query_aa_fasta}" \
      --query_blast "${file_og_query_blast}" \
      --min_query_blast_coverage "${query_blast_coverage}" \
      --outfile "orthogroup.branch.query_marker.tsv"
    cp_out "orthogroup.branch.query_marker.tsv" "${file_og_stat_branch}"
    summary_needs_update=1
    summary_outputs_changed=1
  else
    gg_step_skip "${task}"
  fi
else
  gg_step_skip "${task}"
fi

if [[ ${summary_outputs_changed} -eq 1 ]]; then
  gg_artifact_record \
    "${summary_provenance_args[@]}" \
    --diagnostic "genegalleon_version=${GG_VERSION:-${SINGULARITYENV_GG_VERSION:-${APPTAINERENV_GG_VERSION:-unknown}}}" \
    --diagnostic "container_image=${gg_container_image_path:-unknown}"
fi

if [[ -s "${file_og_iqtree_anc}" && -s "${file_og_stat_branch}" ]]; then
  python "${gg_support_dir}/validate_csubst_branch_identity.py" \
    --iqtree-anc "${file_og_iqtree_anc}" \
    --stat-branch "${file_og_stat_branch}"
fi

task="stat_branch2tree_plot"
disable_if_no_input_file "run_tree_plot" "${file_og_stat_branch}" "${file_og_stat_tree}"
stat_branch_column_has_value() {
  local column_name=$1
  local table_path=$2
  awk -F $'\t' -v target="${column_name}" '
    NR == 1 {
      column = 0
      for (i = 1; i <= NF; i++) {
        if ($i == target) {
          column = i
          break
        }
      }
      next
    }
    column > 0 {
      value = $column
      gsub(/^[[:space:]]+|[[:space:]]+$/, "", value)
      lowered = tolower(value)
      if (value != "" && lowered != "na" && lowered != "nan") {
        has_value = 1
        exit
      }
    }
    END { exit(has_value ? 0 : 1) }
  ' "${table_path}"
}
treevis_support_value_resolved=${treevis_support_value}
if [[ "${treevis_support_value_resolved}" == "auto" ]]; then
  if stat_branch_column_has_value support_generax_ufboot "${file_og_stat_branch}"; then
    treevis_support_value_resolved="support_generax_ufboot"
  elif stat_branch_column_has_value support_unrooted "${file_og_stat_branch}"; then
    treevis_support_value_resolved="support_unrooted"
  else
    treevis_support_value_resolved="no"
  fi
fi
echo "Tree plot support annotation: requested=${treevis_support_value}, resolved=${treevis_support_value_resolved}"
tree_plot_needs_update=0
tree_plot_provenance_args=(
  --manifest "${file_og_tree_plot_provenance}"
  --step "tree_plot"
  --family-id "${og_id}"
  --logical-root "${dir_output_active}"
  --workspace-root "${gg_workspace_dir}"
  --output "tree_plot=${file_og_tree_plot}"
  --output "tree_plot_arguments=${file_og_tree_plot_args}"
  --input "tree_plot_argument_recorder=${gg_support_dir}/gene_tree_plot_config.py"
  --parameter "renderer_argument_contract=1"
  --parameter "alignment_panel_coordinates=typed-clipkit-v1"
  --parameter "column_layout=physical-mm-v3-square-expression"
  --parameter "tip_label_layout=compact-species-v1"
  --parameter "localization_layout=multilabel-vector-heatmap-v5-legacy-squares"
  --parameter "domain_intron_marks=no"
  --parameter "branch_length=${treevis_branch_length}"
  --parameter "support_value_requested=${treevis_support_value}"
  --parameter "support_value_resolved=${treevis_support_value_resolved}"
  --parameter "branch_color=${treevis_branch_color}"
  --parameter "heatmap_transform=${treevis_heatmap_transform}"
  --parameter "max_intergenic_dist=${treevis_max_intergenic_dist}"
  --parameter "synteny_window=${treevis_synteny_window}"
  --parameter "sequence_similarity=${treevis_sequence_similarity}"
  --parameter "pairwise_tip_suffix=last3"
  --parameter "pairwise_layout_version=3"
  --parameter "gene_structure=compressed,23,utr-v1"
  --parameter "intron_correspondence=inline-confidence-bands-v5-no-labels,nearby_nt=3"
  --parameter "pairwise_input_validation_version=2"
  --parameter "sequence_similarity_width_mm=${treevis_sequence_similarity_width_mm}"
  --parameter "sequence_similarity_mode=${input_sequence_mode}"
  --parameter "sequence_similarity_metric=amino_acid_identity"
  --parameter "sequence_similarity_genetic_code=${genetic_code}"
  --parameter "pairwise_panel_order=synteny,cis,sequence"
  --parameter "cis_similarity=${treevis_cis_similarity}"
  --parameter "cis_similarity_width_mm=${treevis_cis_similarity_width_mm}"
  --parameter "synteny_similarity=${treevis_synteny_similarity}"
  --parameter "synteny_search_window=${synteny_search_window}"
  --parameter "synteny_similarity_width_mm=${treevis_synteny_similarity_width_mm}"
  --parameter "query_marker=${treevis_query_marker}"
  --parameter "retrotransposition_delta_intron=${treevis_retrotransposition_delta_intron}"
  --parameter "clade_ortholog=${treevis_clade_ortholog}"
  --parameter "clade_ortholog_prefix=${treevis_clade_ortholog_prefix}"
  --parameter "event_method=${treevis_event_method}"
  --parameter "pie_chart_value_transformation=${treevis_pie_chart_value_transformation}"
  --parameter "long_branch_display=${treevis_long_branch_display}"
  --parameter "long_branch_ref_quantile=${treevis_long_branch_ref_quantile}"
  --parameter "long_branch_detect_ratio=${treevis_long_branch_detect_ratio}"
  --parameter "long_branch_cap_ratio=${treevis_long_branch_cap_ratio}"
  --parameter "long_branch_tail_shrink=${treevis_long_branch_tail_shrink}"
  --parameter "long_branch_max_fraction=${treevis_long_branch_max_fraction}"
  --parameter "csubst_max_arity=${csubst_max_arity}"
  --parameter "csubst_cutoff_stat=${csubst_cutoff_stat}"
  --parameter "promoter_bp=${promoter_bp}"
  --parameter "fimo_qvalue=${fimo_qvalue}"
  --parameter "promoter_motif_axis_unit=kb"
  --parameter "species_label_parser=${species_label_parser}"
)
tree_plot_r_library=""
if [[ -n "${frozen_plot_runtime}" ]]; then
  tree_plot_r_library="${frozen_plot_runtime}/library"
  tree_plot_provenance_args+=(--parameter "prepared_plot_runtime=${frozen_plot_runtime##*/}")
fi
plot_alignment_candidates=(
  "${file_og_cdskit_trim}"
  "${file_og_orthogroup_extraction_fasta}"
  "${file_og_maxalign}"
  "${file_og_mafft}"
  "${file_og_primary_fasta}"
)
plot_meme="${file_og_meme}"
if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
  # Only the active alignments describe G. A tip count cannot verify a
  # historical subset. The gene structure panel also reads full MAFFT.
  plot_alignment_candidates=()
  # No producer binds historical MEME measurements to the tips of G.
  plot_meme=""
  tree_plot_provenance_args+=(--parameter "meme_panel=disabled")
  gg_artifact_add_input_if_present tree_plot_provenance_args "gene_structure_alignment" "${file_og_mafft}"
fi
tree_plot_input_files=(
  "${file_og_stat_branch}"
  "${file_og_stat_tree}"
  "${file_og_synteny}"
  "${file_og_trimmed_aln_analysis}"
  "${file_og_untrimmed_aln_analysis}"
  "${plot_alignment_candidates[@]}"
  "${file_og_rpsblast}"
  "${plot_meme}"
  "${file_og_dated_tree}"
  "${file_og_fimo}"
  "${file_og_promoter_fasta}"
)
if [[ "${reconciliation_backend:-generax}" != aioi || "${file_og_trimmed_aln_analysis}" == "${file_og_cdskit_trim}" ]]; then
  gg_artifact_add_input_if_present tree_plot_provenance_args "alignment_trim_columns" "${file_og_cdskit_trim_map}"
  gg_artifact_add_input_if_present tree_plot_provenance_args "alignment_clipkit_log" "${file_og_cdskit_trim_log}"
fi
for ((i = 2; i <= csubst_max_arity; i++)); do
  csubst_cb_varname="file_og_csubst_cb_${i}"
  if [[ -n "${!csubst_cb_varname:-}" ]]; then
    tree_plot_input_files+=("${!csubst_cb_varname}")
  fi
done
for tree_plot_input_index in "${!tree_plot_input_files[@]}"; do
  tree_plot_input=${tree_plot_input_files[${tree_plot_input_index}]}
  if [[ -e "${tree_plot_input}" ]]; then
    tree_plot_provenance_args+=(--input "input_${tree_plot_input_index}=${tree_plot_input}")
  fi
done
gg_artifact_prepare_stage tree_plot_needs_update run_tree_plot "${tree_plot_provenance_args[@]}" || exit $?
if [[ ${tree_plot_needs_update} -eq 1 && ${run_tree_plot} -eq 1 ]]; then
  gg_step_start "${task}"

  num_tip_treeplot=$(
    awk -F $'\t' '
        NR==1 {
          col=0
          for (i=1; i<=NF; i++) {
            if ($i=="so_event") {
              col=i
              break
            }
          }
          next
        }
        (col>0 && $col=="L") {n++}
        END {print n+0}
      ' "${file_og_stat_branch}"
  )
  panel11_trimmed_aln="${file_og_trimmed_aln_analysis}"
  panel11_trimmed_n=$(gg_count_fasta_records "${panel11_trimmed_aln}")
  if [[ ${panel11_trimmed_n} -lt ${num_tip_treeplot} ]]; then
    for candidate in "${plot_alignment_candidates[@]}"; do
      candidate_n=$(gg_count_fasta_records "${candidate}")
      if [[ ${candidate_n} -ge ${num_tip_treeplot} ]]; then
        panel11_trimmed_aln="${candidate}"
        panel11_trimmed_n=${candidate_n}
        break
      fi
    done
  fi
  panel11_untrimmed_aln="${file_og_untrimmed_aln_analysis}"
  panel11_untrimmed_n=$(gg_count_fasta_records "${panel11_untrimmed_aln}")
  if [[ "${reconciliation_backend:-generax}" != aioi && ${panel11_untrimmed_n} -lt ${num_tip_treeplot} ]]; then
    for candidate in \
      "${file_og_orthogroup_extraction_fasta}" \
      "${file_og_mafft}" \
      "${file_og_primary_fasta}"; do
      candidate_n=$(gg_count_fasta_records "${candidate}")
      if [[ ${candidate_n} -ge ${num_tip_treeplot} ]]; then
        panel11_untrimmed_aln="${candidate}"
        panel11_untrimmed_n=${candidate_n}
        break
      fi
    done
  fi
  echo "Tree plot alignment inputs: tips=${num_tip_treeplot}, trimmed=${panel11_trimmed_n} (${panel11_trimmed_aln}), untrimmed=${panel11_untrimmed_n} (${panel11_untrimmed_aln})"

  if [[ ${treevis_clade_ortholog} -eq 1 ]]; then
    ortholog_prefix=${treevis_clade_ortholog_prefix}
  else
    ortholog_prefix=""
  fi
  cb_path=${file_og_csubst_cb_2/cb_2/cb_ARITY}

  tree_plot_panel_args=(
    "--panel1=tree,${treevis_branch_length},${treevis_support_value_resolved},${treevis_branch_color},L"
    "--panel2=heatmap,${treevis_heatmap_transform},abs,_,expression_"
    "--panel3=pointplot,no,rel,_,expression_"
    "--panel4=cluster_membership,${treevis_max_intergenic_dist}"
    "--panel5=synteny,${file_og_synteny},${treevis_synteny_window}"
    "--panel6=tiplabel"
  )
  panel_index=7
  if [[ "${mode_gene_evolution}" == "query2family" && ${treevis_query_marker} -eq 1 ]]; then
    tree_plot_panel_args+=("--panel${panel_index}=categorical,query_marker,Query,-")
    panel_index=$((panel_index + 1))
  fi
  tree_plot_panel_args+=(
    "--panel${panel_index}=localization"
  )
  panel_index=$((panel_index + 1))
  tree_plot_panel_args+=(
    "--panel${panel_index}=transmembrane_domain"
  )
  panel_index=$((panel_index + 1))
  tree_plot_panel_args+=(
    "--panel${panel_index}=intron_number"
  )
  panel_index=$((panel_index + 1))
  gene_structure_alignment=""
  if [[ "${input_sequence_mode}" == "cds" ]]; then
    # MaxAlign can discard columns before trimming. Intron positions refer to
    # the complete CDS. CDSKIT selects only the plotted tips from MAFFT.
    if [[ -s "${file_og_mafft}" ]]; then
      gene_structure_alignment="${file_og_mafft}"
    else
      gene_structure_alignment="${panel11_untrimmed_aln}"
    fi
  fi
  tree_plot_panel_args+=(
    "--panel${panel_index}=gene_structure,compressed,23,${gene_structure_alignment}"
  )
  panel_index=$((panel_index + 1))
  tree_plot_panel_args+=(
    "--panel${panel_index}=domain,${file_og_rpsblast}"
  )
  panel_index=$((panel_index + 1))
  alignment_clipkit_log=""
  if [[ "${panel11_trimmed_aln}" == "${file_og_cdskit_trim}" &&
        "${panel11_untrimmed_aln}" == "${file_og_untrimmed_aln_analysis}" &&
        -s "${file_og_cdskit_trim_log}" ]]; then
    alignment_clipkit_log="${file_og_cdskit_trim_log}"
    if [[ -s "${file_og_cdskit_trim_map}" ]]; then alignment_clipkit_log="${file_og_cdskit_trim_map}"; fi
  fi
  tree_plot_panel_args+=(
    "--panel${panel_index}=alignment,${panel11_trimmed_aln},${panel11_untrimmed_aln},${input_sequence_mode},${alignment_clipkit_log}"
  )
  panel_index=$((panel_index + 1))
  tree_plot_panel_args+=(
    "--panel${panel_index}=fimo,${promoter_bp},${fimo_qvalue}"
  )
  panel_index=$((panel_index + 1))
  if [[ -n "${plot_meme}" ]]; then
    tree_plot_panel_args+=("--panel${panel_index}=meme,${plot_meme}")
    panel_index=$((panel_index + 1))
  fi
  tree_plot_panel_args+=(
    "--panel${panel_index}=ortholog,${ortholog_prefix},${file_og_dated_tree}"
  )
  if [[ ${treevis_synteny_similarity} -eq 1 ]]; then
    panel_index=$((panel_index + 1))
    tree_plot_panel_args+=("--panel${panel_index}=synteny_similarity,${file_og_synteny},${synteny_search_window},${treevis_synteny_similarity_width_mm}")
  fi
  if [[ ${treevis_cis_similarity} -eq 1 ]]; then
    panel_index=$((panel_index + 1))
    tree_plot_panel_args+=("--panel${panel_index}=cis_similarity,${file_og_fimo},${file_og_promoter_fasta},${fimo_qvalue},${treevis_cis_similarity_width_mm}")
  fi
  if [[ ${treevis_sequence_similarity} -eq 1 ]]; then
    panel_index=$((panel_index + 1))
    tree_plot_panel_args+=("--panel${panel_index}=sequence_similarity,${file_og_trimmed_aln_analysis},${input_sequence_mode},${treevis_sequence_similarity_width_mm},${genetic_code}")
  fi

  tree_plot_render_args=(
    --stat_branch="${file_og_stat_branch}" \
    --max_delta_intron_present="${treevis_retrotransposition_delta_intron}" \
    --panel_widths_mm="tree:60" \
    "${tree_plot_panel_args[@]}" \
    --show_branch_id="yes" \
    --event_method="${treevis_event_method}" \
    --species_color_table="PLACEHOLDER" \
    --pie_chart_value_transformation="${treevis_pie_chart_value_transformation}" \
    --long_branch_display="${treevis_long_branch_display}" \
    --long_branch_ref_quantile="${treevis_long_branch_ref_quantile}" \
    --long_branch_detect_ratio="${treevis_long_branch_detect_ratio}" \
    --long_branch_cap_ratio="${treevis_long_branch_cap_ratio}" \
    --long_branch_tail_shrink="${treevis_long_branch_tail_shrink}" \
    --long_branch_max_fraction="${treevis_long_branch_max_fraction}" \
    --protein_convergence="100,100,yes,3-${csubst_max_arity},${cb_path},${csubst_cutoff_stat}"
  )
  plot_args_output="${file_og_tree_plot_args}"
  if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
    # Keep the prior PDF and its argument snapshot together if rendering fails.
    if [[ -e stat_branch2tree_plot.pdf || -L stat_branch2tree_plot.pdf ]]; then
      echo "run_tree_plot requires clean scratch. Found an existing stat_branch2tree_plot.pdf." >&2
      exit 1
    fi
    plot_args_output=$(mktemp "stat_branch2tree_plot.args.XXXXXXXX") || exit 1
  fi
  python "${gg_support_dir}/gene_tree_plot_config.py" \
    --output "${plot_args_output}" --family-root "${dir_output_active}" \
    --species-parser "${species_label_parser}" -- "${tree_plot_render_args[@]}"
  if GG_TREEVIS_LIBRARY="${tree_plot_r_library}" GG_TREE_PLOT_CHECK_GGIMAGE=1 TREEVIS_SPECIES_PARSER="${species_label_parser}" \
  Rscript "${gg_support_dir}/stat_branch2tree_plot.r" "${tree_plot_render_args[@]}"; then

    if [[ -e "df_fimo.tsv" ]]; then
      mv_out "df_fimo.tsv" "${file_og_fimo_collapsed}"
    fi
    if [[ "${reconciliation_backend:-generax}" == aioi ]]; then
      if [[ ! -s stat_branch2tree_plot.pdf ]]; then
        echo "aioi tree renderer produced no PDF." >&2
        exit 1
      fi
      mv_out_bundle stat_branch2tree_plot.pdf "${file_og_tree_plot}" \
        "${plot_args_output}" "${file_og_tree_plot_args}" || exit $?
    else
      mv_out stat_branch2tree_plot.pdf "${file_og_tree_plot}"
    fi
    gg_artifact_record \
      "${tree_plot_provenance_args[@]}" \
      --diagnostic "genegalleon_version=${GG_VERSION:-${SINGULARITYENV_GG_VERSION:-${APPTAINERENV_GG_VERSION:-unknown}}}" \
      --diagnostic "container_image=${gg_container_image_path:-unknown}" || exit $?
    tree_plot_needs_update=0
  else
    tree_plot_status=$?
    if [[ ${tree_plot_status} -eq 42 ]]; then
      run_tree_plot=0
      gg_step_skip "${task}"
    else
      exit "${tree_plot_status}"
    fi
  fi
else
  gg_step_skip "${task}"
fi

# Only a current contract or a successful publication clears the update.
# Check after the renderer, since exit 42 also disables the producer.
if [[ "${reconciliation_backend:-generax}" == aioi && ${tree_plot_needs_update} == 1 ]]; then
  echo "aioi tree plot still needs regeneration. Check the renderer and retry with run_tree_plot=1." >&2
  exit 1
fi

# Copy parameter files and codes to ${file_og_parameters_dir} for record
mkdir -p "${file_og_parameters_dir}"
file_params=("${file_sp_trait}")
if [[ -z "${frozen_plot_runtime:-}" ]]; then
  file_params+=("${species_tree}" "${shared_species_tree_pruned:-${species_tree_pruned}}")
fi
for file_from in "${file_params[@]}"; do
  file_to="${file_og_parameters_dir}/${file_from##*/}"
  if [[ ! -e "${file_from}" || "${file_from}" -ef "${file_to}" ]]; then
    continue
  fi
  lock_file="${file_to}.lock"
  # Identical published copies may be read concurrently. Fence the byte
  # comparison against replacement or a writer, and recheck under the original
  # lock whenever the observation is inconclusive.
  if [[ -f "${file_from}" && ! -L "${file_from}" && -f "${file_to}" && ! -L "${file_to}" &&
        ! -e "${lock_file}" && ! -L "${lock_file}" ]] &&
     before_copy=$(stat -c '%d:%i:%s:%y:%z' -- "${file_from}" "${file_to}") &&
     cmp -s -- "${file_from}" "${file_to}" &&
     after_copy=$(stat -c '%d:%i:%s:%y:%z' -- "${file_from}" "${file_to}") &&
     [[ "${before_copy}" == "${after_copy}" && ! -e "${lock_file}" && ! -L "${lock_file}" ]]; then
    continue
  fi
  (
    if ! gg_shared_lock_acquire "${lock_file}" "parameter artifact copy (${file_to})"; then
      exit 1
    fi
    gg_shared_lock_start_heartbeat "${lock_file}"
    heartbeat_pid=${GG_SHARED_LOCK_HEARTBEAT_PID:-}
    cleanup_parameter_copy_lock() {
      gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
      gg_shared_lock_release "${lock_file}"
    }
    trap cleanup_parameter_copy_lock EXIT
    if ! cmp -s -- "${file_from}" "${file_to}"; then
      echo "Storing important files for record: ${file_to}"
      cp_out "${file_from}" "${file_to}"
    fi
  ) || exit 1
done

cd "${gg_workspace_dir}" || exit 1

gene_family_outputs_complete=0
if [[ -s "${file_og_stat_branch}" && -s "${file_og_stat_tree}" && -s "${file_og_tree_plot}" ]]; then
  gene_family_outputs_complete=1
fi
# An entirely absent, disabled stage has no contract to check. The ZIP
# store trusts an explicit completion token even when those files are missing.
if [[ "${reconciliation_backend:-generax}" == aioi && ${gene_family_outputs_complete} != 1 ]]; then
  echo "Incomplete aioi family ${og_id}. Verify the statistics and plot with run_summary=1 and run_tree_plot=1." >&2
  exit 1
fi
if [[ -n "${gene_family_run_token:-}" && ${gg_debug_mode:-0} -eq 0 &&
      ( "${gene_family_output_storage}" == "zip" || ${gene_family_outputs_complete} -eq 1 ) ]]; then
  if ! finalize_gene_family_run_success; then
    echo "Failed to record completed gene-family state for ${og_id}." >&2
    exit 1
  fi
fi
if [[ ${gene_family_run_succeeded:-0} -eq 1 && -n "${gene_family_materialization_receipt:-}" ]]; then
  rm -f -- "${gene_family_materialization_receipt}"
fi
if [[ "${gene_family_output_storage}" == "zip" && ${gg_debug_mode:-0} -eq 0 ]]; then
  if ! python "${gene_family_store_script}" enqueue-family \
    --root "${dir_output_active}" --mode "${mode_gene_evolution}" \
    "${gene_family_archive_write_args[@]}" \
    --family-id "${og_id}" --run-token "${gene_family_run_token}"
  then
    echo "Warning: Failed to queue completed outputs for ${og_id}; live files were preserved." >&2
  fi
fi

if [[ ${gene_family_outputs_complete} -eq 1 && ${gg_debug_mode:-0} -eq 0 ]]; then
  echo "Output files detected."
  echo "${file_og_stat_branch}"
  echo "${file_og_stat_tree}"
  echo "${file_og_tree_plot}"
  echo "$(date): Exiting Singularity environment"
  gg_resource_event complete gg_gene_evolution
  exit 8
elif [[ ${gene_family_outputs_complete} -eq 1 && ${gg_debug_mode:-0} -eq 1 ]]; then
  echo "Output files detected & debug mode."
else
  echo "Output files not found."
fi

###################
echo "$(date): Exiting Singularity environment"
