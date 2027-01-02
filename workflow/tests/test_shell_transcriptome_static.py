# ruff: noqa: E501

import os
import re
import subprocess

import pytest
from shell_static_helpers import CORE_DIR, WORKFLOW_DIR
from shell_static_helpers import function_body as _function_body
from shell_static_helpers import read_text as _read_text


def test_transcriptome_core_sraid_metadata_filter_handles_zero_match_explicitly():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    extract_body = _function_body(text, "extract_sraid_metadata_rows_for_species")
    assert 'amalgkit_metadata_accessions.py' in extract_body
    assert 'extract-species "${metadata_source}" "${species_name}" "${output_file}" --qualify-unmarked' in extract_body
    assert 'grep -F' not in extract_body
    assert 'if ! metadata_table_has_data_rows "./metadata.tsv"; then' in text
    assert "No metadata rows matched species" in text


def test_transcriptome_core_sraid_metadata_search_accepts_non_illumina_short_reads():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    assert (
        'amalgkit_sra_strategy_query="${amalgkit_sra_strategy_query:-\\"RNA-seq\\"[Strategy] OR \\"EST\\"[Strategy] OR \\"CLONE\\"[Strategy]}"'
        in text
    )
    assert 'search_string="${search_string} AND (${amalgkit_sra_strategy_query})"' in text
    assert '\\"Illumina\\"[Platform]' not in text
    assert '\\"CLONE\\"[Strategy]' in text


def test_transcriptome_core_relaxes_sraid_strategy_filter_for_missing_explicit_accessions():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    helper = _read_text(WORKFLOW_DIR / "support" / "amalgkit_metadata_accessions.py")
    build_body = _function_body(text, "build_entrez_or_search_string_from_file")
    missing_body = _function_body(text, "extract_requested_accessions_missing_from_metadata")
    relaxed_body = _function_body(text, "extract_transcriptomic_rows_for_requested_accessions")
    merge_body = _function_body(text, "merge_metadata_tables_by_run")

    assert "printf '(%s)\\n' \"${joined_terms}\"" in build_body
    assert (
        'mapfile -t missing_requested_sra_ids < <(extract_requested_accessions_missing_from_metadata "./metadata.tsv" "${file_input_sra_list}")'
        in text
    )
    assert "Retrying the missing accessions without the Entrez strategy filter" in text
    assert 'python "${gg_support_dir}/amalgkit_metadata_accessions.py" \\' in missing_body
    assert "missing \\" in missing_body
    assert 'python "${gg_support_dir}/amalgkit_metadata_accessions.py" \\' in relaxed_body
    assert "extract-transcriptomic \\" in relaxed_body
    assert 'lib_source == "transcriptomic"' in helper
    assert 'lib_strategy in {"rna-seq", "est", "clone"}' in helper
    assert (
        'extract_transcriptomic_rows_for_requested_accessions "./metadata/metadata.tsv" "./metadata_missing_accessions.txt" "./metadata.relaxed.tsv"'
        in text
    )
    assert 'merge_metadata_tables_by_run "./metadata.tsv" "./metadata.relaxed.tsv" "./metadata.merged.tsv"' in text
    assert "Relaxed accession-driven metadata fallback retained" in text
    assert 'python "${gg_support_dir}/amalgkit_metadata_accessions.py" \\' in merge_body
    assert "merge-by-run \\" in merge_body
    assert "Could not determine metadata header" in helper
    assert 'if "run" not in fieldnames:' in helper


def test_transcriptome_core_detects_long_read_platforms_from_metadata():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    body = _function_body(text, "detect_transcriptome_read_technology_from_metadata")
    configure_body = _function_body(text, "configure_transcriptome_runtime_from_detected_metadata")

    assert (
        'file_amalgkit_read_technology="${dir_transcriptome_assembly_output}/amalgkit_read_technology/${sp_ub}_read_technology.tsv"'
        in text
    )
    assert 'file_amalgkit_read_technology_summary_sh="${dir_tmp}/metadata/read_technology.summary.sh"' in text
    assert 'python "${gg_support_dir}/detect_amalgkit_read_technology.py" \\' in body
    assert '--metadata "${metadata_tsv}"' in body
    assert '--classification-out "${classification_tsv}"' in body
    assert '--summary-sh "${summary_sh}"' in body
    assert (
        'detect_transcriptome_read_technology_from_metadata "${file_amalgkit_metadata}" "${file_amalgkit_read_technology}" "${file_amalgkit_read_technology_summary_sh}"'
        in text
    )
    assert 'source "${summary_sh}"' in body
    assert 'effective_assembly_method="rna-bloom2"' in configure_body
    assert 'effective_assembly_method="rnaspades"' in configure_body
    assert "Mixed PacBio and ONT long-read runs were detected in metadata" in configure_body
    assert "Mixed ONT cDNA and direct-RNA runs were detected in metadata" in configure_body
    assert (
        "run_amalgkit_quant remains enabled; amalgkit quant will use quant_backend=${amalgkit_quant_backend}."
        in configure_body
    )
    assert (
        "run_amalgkit_merge remains enabled because amalgkit merge accepts normalized abundance tables from long-read quant."
        in configure_body
    )
    assert "amalgkit quant cannot auto-resolve oarfish sequencing technology for these runs." in configure_body


def test_transcriptome_entrypoint_exposes_auto_assembly_and_metadata_detection():
    entrypoint = _read_text(WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh")
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    config_vars = _read_text(WORKFLOW_DIR / "support" / "gg_entrypoint_config_vars.sh")

    assert (
        'amalgkit_sra_strategy_query="${amalgkit_sra_strategy_query:-\\"RNA-seq\\"[Strategy] OR \\"EST\\"[Strategy] OR \\"CLONE\\"[Strategy]}" # Entrez strategy clause appended in mode_transcriptome_assembly=sraid; include CLONE so capillary/Sanger cDNA libraries are eligible. Explicit-accession fallback automatically retries without this clause when transcriptomic runs are missed. Set empty to disable strategy filtering.'
        in entrypoint
    )
    assert (
        'amalgkit_sra_strategy_query="${amalgkit_sra_strategy_query:-\\"RNA-seq\\"[Strategy] OR \\"EST\\"[Strategy] OR \\"CLONE\\"[Strategy]}"'
        in core
    )
    assert "amalgkit_sra_strategy_query" in config_vars
    assert (
        'assembly_method="auto" # {auto,Trinity,rnaSPAdes,RNA-Bloom2,mintx} auto picks rnaSPAdes for short reads and RNA-Bloom2 for long reads. mintx uses approved plans only.'
        in entrypoint
    )
    assert (
        "requested_assembly_method=$(printf '%s' \"${assembly_method:-auto}\" | tr '[:upper:]' '[:lower:]' | tr '_' '-')"
        in core
    )
    assert "assembly_method" in config_vars
    assert (
        'amalgkit_quant_backend="${amalgkit_quant_backend:-auto}" # {auto,kallisto,oarfish}; auto selects kallisto for short-read runs and oarfish for long-read runs.'
        in entrypoint
    )
    assert (
        'amalgkit_oarfish_seq_tech="${amalgkit_oarfish_seq_tech:-auto}" # {auto,ont-cdna,ont-drna,pac-bio,pac-bio-hifi}; auto infers long-read subtype from metadata for oarfish.'
        in entrypoint
    )
    assert (
        'amalgkit_oarfish_options="${amalgkit_oarfish_options:-}" # Optional extra shell-style option string forwarded to amalgkit quant --oarfish_options.'
        in entrypoint
    )
    assert 'amalgkit_quant_backend="${amalgkit_quant_backend:-auto}"' in core
    assert 'amalgkit_oarfish_seq_tech="${amalgkit_oarfish_seq_tech:-auto}"' in core
    assert 'amalgkit_oarfish_options="${amalgkit_oarfish_options:-}"' in core
    assert "amalgkit_quant_backend" in config_vars
    assert "amalgkit_oarfish_seq_tech" in config_vars
    assert "amalgkit_oarfish_options" in config_vars
    assert "amalgkit_long_read_instrument_pattern" not in entrypoint
    assert "amalgkit_long_read_instrument_pattern" not in core
    assert "amalgkit_long_read_instrument_pattern" not in config_vars


def test_transcriptome_core_long_read_branch_uses_rnabloom2_and_corset():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)

    assert "if [[ \"${effective_assembly_method}\" == 'rna-bloom2' ]]; then" in text
    assert "rnabloom_input_args=(-long)" in text
    assert "rnabloom_extra_args+=(-lrpb)" in text
    assert "rnabloom_extra_args+=(-stranded)" in text
    assert '-mem "${assembly_mem_gb}"' in text
    assert "rnabloom.transcripts.fa" in text
    assert "task='Corset clustering of long-read transcripts'" in text
    assert 'corset_minimap2_preset="map-pb"' in text
    assert 'corset_minimap2_preset="map-ont"' in text
    assert "corset \\" in text
    assert (
        'file_corset_clusters="${dir_transcriptome_assembly_output}/corset_clusters/${sp_ub}_corset.clusters.tsv"'
        in text
    )
    assert 'python "${gg_support_dir}/rename_rnabloom_transcripts.py" \\' in text
    assert 'aggregate_expression="\\-i[0-9].*"' in text


def test_transcriptome_entrypoint_exposes_amalgkit_ncbi_concurrency_limits():
    entrypoint = _read_text(WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh")
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    config_vars = _read_text(WORKFLOW_DIR / "support" / "gg_entrypoint_config_vars.sh")

    assert (
        'amalgkit_ncbi_metadata_max_concurrency="${amalgkit_ncbi_metadata_max_concurrency:-20}" # Maximum concurrent NCBI Entrez metadata requests across array tasks. Forwarded to amalgkit metadata/getfastq --ncbi_metadata_max_concurrency. Set 0 or auto to disable throttling.'
        in entrypoint
    )
    assert (
        'amalgkit_ncbi_download_max_concurrency="${amalgkit_ncbi_download_max_concurrency:-20}" # Maximum concurrent NCBI cloud-object downloads across array tasks. Forwarded to amalgkit getfastq --ncbi_download_max_concurrency. Set 0 or auto to disable throttling.'
        in entrypoint
    )
    assert (
        'amalgkit_aws_download_max_concurrency="${amalgkit_aws_download_max_concurrency:-20}" # Maximum concurrent AWS cloud-object downloads across array tasks. Forwarded to amalgkit getfastq --aws_download_max_concurrency. Set 0 or auto to disable throttling.'
        in entrypoint
    )
    assert (
        'amalgkit_gcp_download_max_concurrency="${amalgkit_gcp_download_max_concurrency:-20}" # Maximum concurrent GCP cloud-object downloads across array tasks. Forwarded to amalgkit getfastq --gcp_download_max_concurrency. Set 0 or auto to disable throttling.'
        in entrypoint
    )
    assert 'amalgkit_ncbi_metadata_max_concurrency="${amalgkit_ncbi_metadata_max_concurrency:-20}"' in core
    assert 'amalgkit_ncbi_download_max_concurrency="${amalgkit_ncbi_download_max_concurrency:-20}"' in core
    assert 'amalgkit_aws_download_max_concurrency="${amalgkit_aws_download_max_concurrency:-20}"' in core
    assert 'amalgkit_gcp_download_max_concurrency="${amalgkit_gcp_download_max_concurrency:-20}"' in core
    assert "amalgkit_ncbi_metadata_max_concurrency" in config_vars
    assert "amalgkit_ncbi_download_max_concurrency" in config_vars
    assert "amalgkit_aws_download_max_concurrency" in config_vars
    assert "amalgkit_gcp_download_max_concurrency" in config_vars
    assert "amalgkit_metadata_max_concurrent_jobs" not in config_vars
    assert "amalgkit_getfastq_max_concurrent_jobs" not in config_vars


def test_transcriptome_entrypoint_exposes_amalgkit_rrna_resource_limits():
    entrypoint = _read_text(WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh")
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    config_vars = _read_text(WORKFLOW_DIR / "support" / "gg_entrypoint_config_vars.sh")

    assert 'amalgkit_rrna_filter="no"' in entrypoint
    assert 'amalgkit_rrna_filter="${amalgkit_rrna_filter:-no}"' in core
    assert 'amalgkit_rrna_filter_jobs="${amalgkit_rrna_filter_jobs:-1}"' in entrypoint
    assert 'amalgkit_rrna_filter_chunk_spots="${amalgkit_rrna_filter_chunk_spots:-5000000}"' in entrypoint
    assert 'amalgkit_rrna_filter_memory_limit="${amalgkit_rrna_filter_memory_limit:-32G}"' in entrypoint
    assert '--rrna_filter_jobs "${amalgkit_rrna_filter_jobs}"' in core
    assert '--rrna_filter_chunk_spots "${amalgkit_rrna_filter_chunk_spots}"' in core
    assert '--rrna_filter_memory_limit "${amalgkit_rrna_filter_memory_limit}"' in core
    assert "amalgkit_rrna_filter_jobs" in config_vars
    assert "amalgkit_rrna_filter_chunk_spots" in config_vars
    assert "amalgkit_rrna_filter_memory_limit" in config_vars


def test_transcriptome_core_requires_taxid_for_contam_filter():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    assert "effective_amalgkit_contam_filter=" not in text
    assert "Continuing with effective_amalgkit_contam_filter=no." not in text
    assert "amalgkit_contam_filter=yes requires a taxid column in metadata: ${file_amalgkit_metadata}. Exiting." in text


def test_transcriptome_core_passes_download_dir_to_amalgkit_integrate():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    integrate_start = text.index("    amalgkit integrate \\")
    integrate_end = text.index('    mv_out "./metadata_private_fastq.tsv" "./metadata.tsv"', integrate_start)
    integrate_block = text[integrate_start:integrate_end]
    assert '--download_dir "${dir_amalgkit_download_dir}"' in integrate_block
    assert "repair_private_fastq_metadata_scientific_names \\" in integrate_block
    assert '      "./metadata_private_fastq.tsv" \\' in integrate_block
    assert '      "${sp_ub}" \\' in integrate_block
    assert '      "${gg_support_dir}"' in integrate_block


def test_transcriptome_core_passes_shared_mmseqs_db_to_amalgkit_getfastq():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    getfastq_block = _function_body(text, "run_amalgkit_getfastq_attempt")
    assert 'dir_mmseqs2_db="${gg_workspace_downloads_dir}/mmseqs2"' in text
    assert '--contam_filter_db "${dir_mmseqs2_db}/UniRef90_DB"' in getfastq_block
    assert "else\n    status_amalgkit_attempt=$?\n  fi" in getfastq_block
    assert "local status_amalgkit_attempt=$?" not in getfastq_block


def test_transcriptome_core_delegates_ncbi_parallelism_to_amalgkit():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    normalize_body = _function_body(text, "normalize_amalgkit_download_limit_value")
    runtime = _read_text(WORKFLOW_DIR / "support" / "gg_amalgkit_runtime.sh")
    require_body = _function_body(runtime, "require_amalgkit_supported_options")
    metadata_body = _function_body(text, "run_amalgkit_metadata_query")
    getfastq_body = _function_body(text, "run_amalgkit_getfastq_attempt")

    assert "gg_run_with_shared_semaphore" not in text
    assert "dir_amalgkit_metadata_semaphore=" not in text
    assert "dir_amalgkit_getfastq_semaphore=" not in text
    assert 'dir_amalgkit_download_lock_dir="${gg_workspace_downloads_dir}/locks"' in text
    assert (
        'amalgkit_ncbi_metadata_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_ncbi_metadata_max_concurrency}" "amalgkit_ncbi_metadata_max_concurrency")"'
        in text
    )
    assert (
        'amalgkit_ncbi_download_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_ncbi_download_max_concurrency}" "amalgkit_ncbi_download_max_concurrency")"'
        in text
    )
    assert (
        'amalgkit_aws_download_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_aws_download_max_concurrency}" "amalgkit_aws_download_max_concurrency")"'
        in text
    )
    assert (
        'amalgkit_gcp_download_max_concurrency="$(normalize_amalgkit_download_limit_value "${amalgkit_gcp_download_max_concurrency}" "amalgkit_gcp_download_max_concurrency")"'
        in text
    )
    assert "if (( 10#${normalized_value} == 0 )); then" in normalize_body
    assert "printf '0\\n'" in normalize_body
    assert "Use a non-negative integer or auto" in normalize_body
    assert (
        "Installed amalgkit ${subcommand} does not support ${option_name}."
        in require_body
    )
    assert (
        'require_amalgkit_supported_options "metadata" "--download_lock_dir" "--ncbi_metadata_max_concurrency"'
        in metadata_body
    )
    assert '--download_lock_dir "${dir_amalgkit_download_lock_dir}"' in metadata_body
    assert '--ncbi_metadata_max_concurrency "${amalgkit_ncbi_metadata_max_concurrency}"' in metadata_body
    assert 'require_amalgkit_supported_options "getfastq" "${required_options[@]}"' in getfastq_body
    assert getfastq_body.count('require_amalgkit_supported_options') == 1
    assert '--ncbi_download_max_concurrency "${amalgkit_ncbi_download_max_concurrency}"' in getfastq_body
    assert '--aws_download_max_concurrency "${amalgkit_aws_download_max_concurrency}"' in getfastq_body
    assert '--gcp_download_max_concurrency "${amalgkit_gcp_download_max_concurrency}"' in getfastq_body
    assert '--gsa_download_max_concurrency "${amalgkit_gsa_download_max_concurrency}"' in getfastq_body


def test_transcriptome_checks_merge_before_work_but_not_on_completed_reuse():
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    check = "prepare_amalgkit_merge_options || exit $?"
    assert core.count(check) == 3
    for guard in (
        'if [[ ${run_amalgkit_getfastq} -eq 1 && ${getfastq_needs_update} -eq 1 ]]; then',
        'if [[ ${quant_needs_update} -eq 1 && ${run_amalgkit_quant} -eq 1 ]]; then',
        'if [[ ${merge_needs_update} -eq 1 && ${run_amalgkit_merge} -eq 1 ]]; then',
    ):
        assert f'{guard}\n  gg_step_start "${{task}}"\n  {check}' in core
    assert 'amalgkit merge "${merge_options[@]}"' in core


@pytest.fixture
def stubbed_amalgkit_runtime(tmp_path, monkeypatch):
    version = subprocess.check_output(["bash", "-c", 'echo "${BASH_VERSINFO[0]} ${BASH_VERSINFO[1]}"'], text=True)
    if tuple(map(int, version.split())) < (4, 3):
        pytest.skip("The amalgkit runtime probe requires Bash 4.3+ for namerefs")

    stub = tmp_path / "amalgkit"
    stub.write_text("""#!/bin/sh
echo "$*" >> calls
case "$*" in
  "getfastq --help")
    echo '--download_lock_dir --ncbi_metadata_max_concurrency --ncbi_download_max_concurrency'
    echo '--aws_download_max_concurrency --gcp_download_max_concurrency --gsa_download_max_concurrency --ena'
    echo '--rrna_filter_jobs --rrna_filter_chunk_spots --rrna_filter_memory_limit'
    echo '--read_source_format --allow_read_format_fallback auto|yes|no --read_stage --prefetch_dir' ;;
  "quant --help") echo '--quant_backend --oarfish_seq_tech --verified_fastq_proof --oarfish_options' ;;
  "merge --help") echo "$MERGE_HELP"; exit "$MERGE_STATUS" ;;
  *) exit 2 ;;
esac
""")
    stub.chmod(0o700)
    for program in ("kallisto", "oarfish", "fastp"):
        binary = tmp_path / program
        binary.write_text("#!/bin/sh\nexit 2\n")
        binary.chmod(0o700)
    monkeypatch.setenv("PATH", f"{tmp_path}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("MERGE_STATUS", "0")
    return WORKFLOW_DIR / "support" / "gg_amalgkit_runtime.sh"


@pytest.mark.parametrize(("help_text", "status", "error"), [
    ("usage: amalgkit merge [--gzip-matrices]", 0, ""),
    ("", 0, "does not support --gzip-matrices"),
    ("--gzip-matrices-old --no-gzip-matrices", 0, "does not support --gzip-matrices"),
    ("--gzip-matrices", 2, "Could not read installed amalgkit merge help"),
])
def test_quantification_runtime_requires_gzip_merge(
    stubbed_amalgkit_runtime, tmp_path, monkeypatch, help_text, status, error,
):
    monkeypatch.setenv("MERGE_HELP", help_text)
    monkeypatch.setenv("MERGE_STATUS", str(status))
    result = subprocess.run(
        ["bash", stubbed_amalgkit_runtime, "quantification"], cwd=tmp_path, check=False, text=True, capture_output=True,
    )
    assert (tmp_path / "calls").read_text().splitlines() == ["getfastq --help", "quant --help", "merge --help"]
    assert result.returncode == (1 if error else 0), result.stderr
    if error:
        assert error in result.stderr
    assert ("quantification runtime verified" in result.stdout) == (not error)


@pytest.mark.parametrize(("gzip_default", "existing", "enabled", "help_text", "expected"), [
    (1, (), 1, "--gzip-matrices", "gzip"),
    (1, (), 1, "--out_dir --metadata", "fail"),
    (0, ("eff.gz", "count.gz", "tpm.gz"), 1, "--gzip-matrices-old", "fail"),
    (0, (), 1, "", "plain"),
    (1, ("eff",), 1, "", "plain"),
    (1, ("count",), 1, "", "plain"),
    (1, ("tpm",), 1, "", "plain"),
    (1, (), 0, "", "plain"),
])
def test_transcriptome_merge_uses_resolved_paths(
    stubbed_amalgkit_runtime, tmp_path, monkeypatch, gzip_default, existing, enabled, help_text, expected,
):
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    for name in existing:
        (tmp_path / name).write_bytes(b"existing")
    monkeypatch.setenv("MERGE_HELP", help_text)
    script = _function_body(core, "amalgkit_matrix_path") + _function_body(core, "prepare_amalgkit_merge_options") + """
set -euo pipefail
source "$1"
gzip_final_outputs=$2
run_amalgkit_merge=$3
file_amalgkit_merge_efflen=$(amalgkit_matrix_path eff)
file_amalgkit_merge_count=$(amalgkit_matrix_path count)
file_amalgkit_merge_tpm=$(amalgkit_matrix_path tpm)
prepare_amalgkit_merge_options || exit $?
prepare_amalgkit_merge_options || exit $?
echo "$merge_root:$merge_suffix:${merge_options[*]}"
"""
    result = subprocess.run(
        ["bash", "-c", script, "merge", stubbed_amalgkit_runtime, str(gzip_default), str(enabled)],
        cwd=tmp_path, check=False, text=True, capture_output=True,
    )
    calls = tmp_path / "calls"
    if expected == "plain":
        assert not calls.exists()
    else:
        assert calls.read_text().splitlines() == ["merge --help"]
    if expected == "fail":
        assert result.returncode == 1
        assert "does not support --gzip-matrices" in result.stderr
    else:
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == ("./merge_gzip_matrices:.gz:--gzip-matrices" if expected == "gzip" else "./merge::")


def test_transcriptome_core_applies_artifact_policy_to_mismatched_query_tables():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    body = _function_body(text, "invalidate_cached_query_table_if_prefix_mismatch")

    assert (
        'first_query=$(awk -F \'\\t\' -v skip="${header_lines}" \'NR > skip && $1 != "" { print $1; exit }\' "${table_file}")'
        in body
    )
    assert "expected_species=${expected_prefix%_}" in body
    assert 'first_query_species=$(gg_species_name_from_path_or_dot "${first_query}")' in body
    assert 'if [[ "${first_query_species}" != "${expected_species}" ]]; then' in body
    assert 'case "${artifact_stale_policy:-stop}" in' in body
    assert "No output files were modified." in body
    assert 'rm -f -- "${table_file}"' in body
    assert "mv -f" not in body
    assert (
        'invalidate_cached_query_table_if_prefix_mismatch "${file_longestcds_fx2tab}" "${sp_ub}_" "${task}" 1 || exit $?' in text
    )
    assert (
        'invalidate_cached_query_table_if_prefix_mismatch "${file_longestcds_mmseqs2taxonomy}" "${sp_ub}_" "${task}" 0 || exit $?'
        in text
    )


def test_annotation_and_transcriptome_use_local_contamination_removal_rank_parameter():
    annotation_entrypoint = _read_text(WORKFLOW_DIR / "gg_genome_annotation_entrypoint.sh")
    transcriptome_entrypoint = _read_text(WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh")
    annotation_core = _read_text(CORE_DIR / "gg_genome_annotation_core.sh")
    transcriptome_core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    config_vars = _read_text(WORKFLOW_DIR / "support" / "gg_entrypoint_config_vars.sh")
    common = _read_text(WORKFLOW_DIR / "gg_common_params.sh")

    assert (
        'contamination_removal_rank="domain" # Taxonomic rank for contamination removal. Canonical value is domain; GeneGalleon normalizes tool-specific synonyms automatically.'
        in annotation_entrypoint
    )
    assert (
        'contamination_removal_rank="domain" # Taxonomic rank for contamination removal. Canonical value is domain; GeneGalleon normalizes tool-specific synonyms automatically.'
        in transcriptome_entrypoint
    )
    assert (
        'contamination_removal_target_taxon="${contamination_removal_target_taxon:-}" # Optional NCBI taxon name used as the lineage anchor for contamination removal (for example, Eukaryota when the sample species name is unknown).'
        in annotation_entrypoint
    )
    assert (
        'contamination_removal_target_taxon="${contamination_removal_target_taxon:-}" # Optional NCBI taxon name used as the lineage anchor for contamination removal (for example, Eukaryota when the sample species name is unknown).'
        in transcriptome_entrypoint
    )
    assert "GG_COMMON_CONTAMINATION_REMOVAL_RANK" not in common
    assert 'contamination_removal_rank="${contamination_removal_rank:-domain}"' in annotation_core
    assert 'contamination_removal_rank="${contamination_removal_rank:-domain}"' in transcriptome_core
    assert 'contamination_removal_target_taxon="${contamination_removal_target_taxon:-}"' in annotation_core
    assert 'contamination_removal_target_taxon="${contamination_removal_target_taxon:-}"' in transcriptome_core
    assert '--species_name "${contamination_removal_target_taxon:-${sp_ub}}"' in annotation_core
    assert '--species_name "${contamination_removal_target_taxon:-${sp_ub}}"' in transcriptome_core
    assert "GG_COMMON_CONTAMINATION_REMOVAL_RANK" not in annotation_core
    assert "GG_COMMON_CONTAMINATION_REMOVAL_RANK" not in transcriptome_core
    assert "contamination_removal_rank" in config_vars
    assert "contamination_removal_target_taxon" in config_vars


def test_transcriptome_entrypoint_uses_descriptive_busco_flag_names():
    entrypoint = _read_text(WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh")
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    config_vars = _read_text(WORKFLOW_DIR / "support" / "gg_entrypoint_config_vars.sh")

    assert "run_busco_isoforms=1 # BUSCO for transcriptome assembly with isoforms." in entrypoint
    assert "run_busco_longest_cds=1 # BUSCO for longest CDS." in entrypoint
    assert "run_busco_contamination_removed_longest_cds=0 # BUSCO for contamination-removed longest CDS." in entrypoint
    assert 'disable_if_no_input_file "run_busco_isoforms" "${file_isoform}"' in core
    assert 'disable_if_no_input_file "run_busco_longest_cds" "${file_longestcds}"' in core
    assert (
        'disable_if_no_input_file "run_busco_contamination_removed_longest_cds" "${file_longestcds_contamination_removal_fasta}"'
        in core
    )
    assert "run_busco1" not in entrypoint
    assert "run_busco2" not in entrypoint
    assert "run_busco3" not in entrypoint
    assert "run_busco1" not in core
    assert "run_busco2" not in core
    assert "run_busco3" not in core
    assert "run_busco1" not in config_vars
    assert "run_busco2" not in config_vars
    assert "run_busco3" not in config_vars


def test_transcriptome_wrapper_uses_amalgkit_default_filter_order():
    entrypoint = _read_text(WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh")
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    config_vars = _read_text(WORKFLOW_DIR / "support" / "gg_entrypoint_config_vars.sh")

    assert "amalgkit_filter_order=" not in entrypoint
    assert "--filter_order" not in core
    assert "amalgkit_filter_order" not in config_vars


def test_transcriptome_core_uses_current_cdskit_longestorf_interface():
    text = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")

    assert "if ! cdskit longestorf \\" in text
    assert '--seq_file "${sp_ub}.tmp.renamed.fa"' in text
    assert '--out_file "${longestcds_tmp}"' in text
    assert '--codon_table "${genetic_code}"' in text
    assert 'longestcds_selection="longest"' in text
    assert '--selection "${longestcds_selection}"' in text
    assert '--parameter "orf_selection=${longestcds_selection}"' in text
    assert "--annotate_seq_name no" in text
    assert "cdskit longestcds" not in text


def test_transcriptome_representative_selection_defaults_match_core():
    entrypoint = _read_text(WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh")
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")

    assert 'orf_representative_mode="homology-orfs"' in entrypoint
    assert 'orf_representative_mode="${orf_representative_mode:-homology-orfs}"' in core
    assert 'orf_catalog_rescue="auto"' in entrypoint
    assert 'orf_catalog_rescue="${orf_catalog_rescue:-auto}"' in core


@pytest.mark.parametrize(("assembler", "policy", "level", "mode", "locus_table", "expected"), [
    ("trinity", "auto", "i", "homology-orfs", "", "yes"),
    ("trinity", "on", "i", "homology-orfs", "", "yes"),
    ("trinity", "off", "i", "homology-orfs", "", "no"),
    ("trinity", "auto", "g", "homology-orfs", "", "no"),
    ("trinity", "auto", "i", "length", "", "no"),
    ("rnaspades", "auto", "i", "homology-orfs", "", "yes"),
    ("rnaspades", "auto", "i", "homology-orfs", "loci.tsv", "no"),
    ("rna-bloom2", "auto", "i", "homology-orfs", "", "no"),
])
def test_transcriptome_catalog_rescue_policy(assembler, policy, level, mode, locus_table, expected):
    core = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    policy_block = core[core.index("orf_catalog_rescue_enabled=no\n"):core.index("longestcds_needs_update=0\n")]
    setup = """
effective_assembly_method=$1
orf_catalog_rescue=$2
orf_aggregation_level=$3
orf_representative_mode=$4
rnaspades_locus_table=$5
orf_homology_split=off
"""
    result = subprocess.run(
        ["bash", "-c", setup + policy_block + 'printf "%s" "$orf_catalog_rescue_enabled"',
         "catalog-rescue", assembler, policy, level, mode, locus_table],
        check=True, text=True, capture_output=True,
    )
    assert result.stdout == expected
    assert '--split-assembler "${effective_assembly_method}"' in core


def test_transcriptome_core_uses_array_args_for_trinity_and_rnaspades_inputs():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    assert "trinity_input=" not in text
    assert "${trinity_input}" not in text
    assert '--single "${in_single}"' in text
    assert '--left "${in_left}"' in text
    assert '--right "${in_right}"' in text

    assert "rnaspades_input=$(for i in" not in text
    assert "rnaspades_input_args=()" in text
    assert '"${rnaspades_input_args[@]}"' in text
    assert 'OMP_NUM_THREADS="${assembly_cpus}" \\' in text
    assert 'OMP_THREAD_LIMIT="${assembly_cpus}" \\' in text
    assert 'rnaspades_transcript_fasta=$(resolve_rnaspades_transcript_fasta "${dir_tmp}/rnaspades_output")' in text
    assert 'echo "Using rnaSPAdes transcript fasta: ${rnaspades_transcript_fasta}"' in text
    assert "Checked: transcripts.fasta, soft_filtered_transcripts.fasta, hard_filtered_transcripts.fasta" in text


def test_transcriptome_core_captures_busco_repro_artifacts_on_failure_paths():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    assert "capture_busco_failure_context() {" in text
    assert "cleanup_busco_stage_temp_artifacts() {" in text
    assert "run_busco_with_capture() {" in text
    assert "capture_busco_repro_artifacts \\" in text
    assert '2> >(tee "${stderr_log}" >&2)' in text
    assert "if ! gg_run_busco_with_metaeuk_modified_fas_compat \\" in text
    assert 'if gg_busco_stderr_matches_known_metaeuk_modified_fas_bug "${stderr_log}"; then' in text
    assert "return 10" in text
    assert "Skipping BUSCO outputs for longest CDS because BUSCO hit the known MetaEuk transcriptome bug." in text
    assert 'run_busco_with_capture "cdna_isoforms" "${busco_infile}"' in text
    assert 'run_busco_with_capture "longest_cds" "${busco_infile}"' in text
    assert 'run_busco_with_capture "contamination_removed_longest_cds" "${busco_infile}"' in text
    assert 'capture_busco_failure_context "cdna_isoforms" "${busco_infile}" "./busco_tmp.stderr.log"' in text


def test_transcriptome_core_uses_array_for_assembly_stat_input_files():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    assert "input_files=${file_isoform}" not in text
    assert 'input_files="${input_files} ${file_longestcds}"' not in text
    assert 'input_files="${input_files} ${file_longestcds_contamination_removal_fasta}"' not in text
    assert "${input_files}" not in text
    assert 'input_files=("${file_isoform}")' in text
    assert 'input_files+=("${file_longestcds}")' in text
    assert 'input_files+=("${file_longestcds_contamination_removal_fasta}")' in text
    assert '"${input_files[@]}"' in text


def test_transcriptome_core_guards_non_positive_assembly_resources():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    expected_tokens = [
        "if [[ ${assembly_cpus} -lt 1 ]]; then",
        "assembly_cpus=1",
        "if [[ ${assembly_mem_gb} -lt 1 ]]; then",
        "assembly_mem_gb=1",
    ]
    for token in expected_tokens:
        assert token in text, f"Missing assembly resource guard token: {token}"


def test_transcriptome_gene_and_genome_evolution_core_guard_tmp_delete_against_root_path():
    transcriptome = _read_text(CORE_DIR / "gg_transcriptome_generation_core.sh")
    gene_evolution = _read_text(CORE_DIR / "gg_gene_evolution_core.sh")
    genome_evolution = _read_text(CORE_DIR / "gg_genome_evolution_core.sh")

    assert 'if [[ -n "${dir_tmp:-}" && "${dir_tmp}" != "/" ]]; then' in transcriptome
    assert "Refusing to delete unsafe tmp directory" in transcriptome

    assert 'if [[ -n "${dir_tmp:-}" && -d "${dir_tmp}" && "${dir_tmp}" != "/" ]]; then' in gene_evolution
    assert "Refusing to delete unsafe tmp directory" in gene_evolution

    assert 'if [[ -d "${dir_tmp}" && -n "${dir_tmp:-}" && "${dir_tmp}" != "/" ]]; then' in genome_evolution
    assert "Refusing to delete unsafe tmp directory" in genome_evolution
    assert 'echo "$(date): end"' in genome_evolution


def test_transcriptome_core_busco_summary_loop_guards_missing_dir_before_find():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    assert 'if [[ -z "$(find "${dir_busco}" -mindepth 1 -print -quit)" ]]; then' not in text
    assert (
        'if [[ ! -d "${dir_busco}" || -z "$(find "${dir_busco}" -mindepth 1 -print -quit 2> /dev/null)" ]]; then'
        in text
    )


def test_transcriptome_core_guards_array_task_id_range_before_array_indexing():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)

    assert 'dir_input_fastq="${dir_transcriptome_assembly_input}/input_fastq"' not in text
    assert 'dir_input_sra_list="${dir_transcriptome_assembly_input}/input_sra_list"' not in text
    assert "Backward compatibility for legacy input layout" not in text
    assert (
        "mapfile -t fastq_mode_dirs < <(find \"${dir_input_fastq}\" -mindepth 1 -maxdepth 1 -type d ! -name '.*' | sort)"
        in text
    )
    assert (
        'native_fastq_listing=$(discover_verified_native_fastq_files "${dir_species_fastq}") || exit 1'
        in text
    )
    assert 'mapfile -t files_fastq <<< "${native_fastq_listing}"' in text
    assert (
        "mapfile -t sra_mode_files < <(find \"${dir_input_sra_list}\" -mindepth 1 -maxdepth 1 -type f ! -name '.*' | sort)"
        in text
    )
    assert (
        "mapfile -t metadata_mode_files < <(find \"${dir_input_amalgkit_metadata}\" -mindepth 1 -maxdepth 1 -type f ! -name '.*' | sort)"
        in text
    )
    assert 'dirs=( "${fastq_mode_dirs[@]}" )' in text
    assert 'files=( "${sra_mode_files[@]}" )' in text
    assert 'files=( "${metadata_mode_files[@]}" )' in text
    assert re.search(r'^[ \t]*dirs=\( "\$\{dir_input_fastq\}"/\* \)', text, re.MULTILINE) is None
    assert re.search(r'^[ \t]*files=\( "\$\{dir_input_sra_list\}"/\* \)', text, re.MULTILINE) is None
    assert re.search(r'^[ \t]*files=\( "\$\{dir_input_amalgkit_metadata\}"/\* \)', text, re.MULTILINE) is None
    assert 'files_fastq=( "${dir_species_fastq}"/* )' not in text
    assert 'if [[ ! "${GG_ARRAY_TASK_ID}" =~ ^[0-9]+$ ]] || [[ ${GG_ARRAY_TASK_ID} -lt 1 ]]; then' in text
    assert "if [[ ${#fastq_mode_dirs[@]} -eq 0 ]]; then" in text
    assert "if [[ ${#sra_mode_files[@]} -eq 0 ]]; then" in text
    assert "if [[ ${#metadata_mode_files[@]} -eq 0 ]]; then" in text

    fastq_guard = "if [[ ${id} -ge ${#dirs[@]} ]]; then"
    fastq_use = 'dir_species_fastq="${dirs[${id}]}"'
    assert fastq_guard in text
    assert fastq_use in text
    assert text.index(fastq_guard) < text.index(fastq_use)

    sraid_guard = "if [[ ${id} -ge ${#files[@]} ]]; then"
    sraid_use = 'file_input_sra_list="${files[${id}]}"'
    assert sraid_guard in text
    assert sraid_use in text
    assert text.index(sraid_guard) < text.index(sraid_use)

    metadata_guard = "if [[ ${id} -ge ${#files[@]} ]]; then"
    metadata_use = 'file_metadata="${files[${id}]}"'
    assert metadata_use in text
    assert text.rindex(metadata_guard) < text.index(metadata_use)


def test_transcriptome_core_stores_generated_metadata_under_output_dir():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)

    assert 'dir_input_amalgkit_metadata="$(transcriptome_metadata_input_root "${gg_workspace_input_dir}" "${transcriptome_metadata_input_subdir:-amalgkit_metadata}")" || exit 1' in text
    assert 'dir_generated_amalgkit_metadata="${dir_transcriptome_assembly_output}/amalgkit_metadata"' in text
    assert 'file_input_amalgkit_metadata="${dir_input_amalgkit_metadata}/${sp_ub}_metadata.tsv"' in text
    assert 'file_generated_amalgkit_metadata="${dir_generated_amalgkit_metadata}/${sp_ub}_metadata.tsv"' in text
    assert 'if [[ "${selected_transcriptome_mode}" == "metadata" ]]; then' in text
    assert 'file_amalgkit_metadata="${file_input_amalgkit_metadata}"' in text
    assert 'file_amalgkit_metadata="${file_generated_amalgkit_metadata}"' in text
    assert 'file_amalgkit_metadata="${dir_amalgkit_metadata}/${sp_ub}_metadata.tsv"' not in text


def test_transcriptome_core_uses_type_f_for_fastq_find_patterns():
    script = CORE_DIR / "gg_transcriptome_generation_core.sh"
    text = _read_text(script)
    expected_tokens = [
        'find "${dir_amalgkit_getfastq_sp}" -type f -name "*_2.amalgkit.fastq.gz"',
        'find "${dir_amalgkit_getfastq_sp}" -type f -name "*.amalgkit.fastq.gz"',
        'find "${selected_fastq_dir}" -type f -name "*.amalgkit.fastq.gz"',
        'find "${selected_fastq_dir}" -type f -name "*_1.amalgkit.fastq.gz"',
        'find "${selected_fastq_dir}" -type f -name "*_2.amalgkit.fastq.gz"',
        'find "${assembly_input_fastq_dir}" -type f -name "*.amalgkit.fastq.gz"',
        'find "${assembly_input_fastq_dir}" -type f -name "*_1.amalgkit.fastq.gz"',
        'find "${assembly_input_fastq_dir}" -type f -name "*_2.amalgkit.fastq.gz"',
    ]
    for token in expected_tokens:
        assert token in text

    banned_tokens = [
        'find "${dir_amalgkit_getfastq_sp}" -name "*_2.amalgkit.fastq.gz"',
        'find "${dir_amalgkit_getfastq_sp}" -name "*.amalgkit.fastq.gz"',
        'find "${selected_fastq_dir}" -name "*.amalgkit.fastq.gz"',
        'find "${selected_fastq_dir}" -name "*_1.amalgkit.fastq.gz"',
        'find "${selected_fastq_dir}" -name "*_2.amalgkit.fastq.gz"',
        'find "${assembly_input_fastq_dir}" -name "*.amalgkit.fastq.gz"',
        'find "${assembly_input_fastq_dir}" -name "*_1.amalgkit.fastq.gz"',
        'find "${assembly_input_fastq_dir}" -name "*_2.amalgkit.fastq.gz"',
    ]
    for token in banned_tokens:
        assert token not in text
