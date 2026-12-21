import os
import re
import subprocess
from pathlib import Path
from typing import Optional

import pytest

CORE_PATH = Path(__file__).resolve().parents[1] / "core" / "gg_gene_evolution_core.sh"


def _query_fasta_stage_source() -> str:
    text = CORE_PATH.read_text(encoding="utf-8")
    start = text.index('task="Query fasta generation"')
    end = text.index('task="In-frame query BLAST', start)
    return text[start:end]


def _run_query_fasta_stage(
    mode: str,
    query_path: Optional[Path],
    capture_path: Path,
    input_sequence_mode: str = "cds",
):
    script = "\n".join(
        [
            "set -eu",
            r'''
mode_gene_evolution=$1
query_path=$2
capture_path=$3
input_sequence_mode=$4
dir_output_active=/output
og_id=OG0001
gg_workspace_dir=/workspace
file_og_query_aa_fasta=/output/OG0001.query.aa.fasta
file_species_cds_store_manifest=/workspace/species_cds.json
file_species_protein_store_manifest=/workspace/species_protein.json
file_species_protein_store_db=/workspace/species_protein.sqlite3
genetic_code=1
run_extract_query_fasta=0
query_blast_method=diamond
GG_TASK_CPUS=1
if [[ -n "${query_path}" ]]; then
  file_query_gene=${query_path}
fi
gg_step_skip() {
  printf 'skipped=%s\n' "$1"
}
ensure_species_fasta_sequence_store() {
  return 0
}
gg_artifact_prepare_stage() {
  local needs_update_variable=$1
  shift 2
  printf -v "${needs_update_variable}" '%s' 0
  printf '%s\n' "$@" > "${capture_path}"
}
gg_artifact_record() {
  return 99
}
''',
            _query_fasta_stage_source(),
            "printf '%s\\n' later-orthogroup-stage-reached",
        ]
    )
    return subprocess.run(
        [
            "bash",
            "-s",
            "--",
            mode,
            "" if query_path is None else str(query_path),
            str(capture_path),
            input_sequence_mode,
        ],
        input=script,
        text=True,
        capture_output=True,
        check=False,
    )


def test_orthogroup_mode_reaches_later_stage_without_query_variable(tmp_path):
    capture = tmp_path / "captured.txt"
    completed = _run_query_fasta_stage("orthogroup", None, capture)

    assert completed.returncode == 0, completed.stderr + completed.stdout
    assert "skipped=Query fasta generation" in completed.stdout
    assert "later-orthogroup-stage-reached" in completed.stdout
    assert not capture.exists()


def test_query2family_mode_binds_real_query_file_to_provenance(tmp_path):
    query = tmp_path / "query.faa"
    query.write_text(">query\nMPEPTIDE\n", encoding="utf-8")

    capture = tmp_path / "captured.txt"
    completed = _run_query_fasta_stage("query2family", query, capture)

    assert completed.returncode == 0, completed.stderr + completed.stdout
    captured = capture.read_text(encoding="utf-8")
    assert f"query={query}" in captured
    assert "later-orthogroup-stage-reached" in completed.stdout


def test_query2family_mode_keeps_query_file_required(tmp_path):
    completed = _run_query_fasta_stage(
        "query2family",
        None,
        tmp_path / "captured.txt",
    )

    assert completed.returncode != 0
    assert "file_query_gene" in completed.stderr


def test_protein_query_ids_bind_the_protein_inventory(tmp_path):
    query = tmp_path / "family"
    query.write_text("Ciliate_species_gene1\n", encoding="utf-8")
    capture = tmp_path / "captured.txt"
    completed = _run_query_fasta_stage("query2family", query, capture, "protein")
    assert completed.returncode == 0, completed.stdout + completed.stderr
    text = capture.read_text()
    assert "query_sequence_kind=protein" in text
    assert "species_protein_index=/workspace/species_protein.json" in text
    assert "species_cds_index=" not in text


@pytest.mark.parametrize("model,expected", [("GTR+R4", "LG+R4"), ("GTR+G4", "LG+R4"), ("LG+G4", "LG+G4"), ("WAG+G4", "WAG+G4")])
def test_protein_query2family_accepts_diamond_and_rejects_tblastn(model, expected):
    source = CORE_PATH.read_text()
    function = re.search(r"^apply_gene_evolution_input_sequence_mode\(\) \{\n.*?^\}", source, re.M | re.S)
    assert function is not None
    script = "\n".join([
        "set -eu", source[source.index("resolve_gene_tree_model() {"):function.start()], function.group(),
        f"input_sequence_mode=protein; mode_gene_evolution=query2family; generax_model={model}",
        'query_blast_method=$1',
        'disable_flag_with_reason() { printf -v "$1" 0; }',
        'apply_gene_evolution_input_sequence_mode',
        f'[[ "$gene_tree_model" == {expected} && "$run_csubst" == 0 ]]',
    ])
    for method in ("diamond", "tblastn"):
        completed = subprocess.run(["bash", "-s", "--", method], input=script, text=True, capture_output=True)
        assert "Deprecation warning: generax_model" in completed.stderr
        if method == "diamond":
            assert completed.returncode == 0, completed.stdout + completed.stderr
        else:
            assert completed.returncode != 0
            assert "requires query_blast_method=diamond" in completed.stderr


@pytest.mark.parametrize("current,legacy,expected", [
    ("", "", "GTR+R4"),
    ("gtr+r6", "", "GTR+R6"),
    ("GTR+G", "", "GTR+G4"),
    ("", "GTR+G5", "GTR+G5"),
    ("GTR+R5", "GTR+R5", "GTR+R5"),
    ("GTR+R6", "GTR+R5", None),
])
def test_shared_model_environment_overrides(current, legacy, expected):
    workflow = CORE_PATH.parents[1]
    entry = (workflow / "gg_gene_evolution_entrypoint.sh").read_text().splitlines()
    source = CORE_PATH.read_text()
    resolver = source[source.index("resolve_gene_tree_model() {"):source.index("apply_gene_evolution_input_sequence_mode() {")]
    script = "\n".join([
        "set -eu",
        'source workflow/support/gg_util.sh',
        'gg_entrypoint_name=gg_gene_evolution_entrypoint.sh',
        'input_sequence_mode=cds',
        'unset gene_tree_model generax_model GG_GENE_EVOLUTION_GENE_TREE_MODEL GG_GENE_EVOLUTION_GENERAX_MODEL',
        'if [[ -n "$1" ]]; then GG_GENE_EVOLUTION_GENE_TREE_MODEL=$1; fi',
        'if [[ -n "$2" ]]; then GG_GENE_EVOLUTION_GENERAX_MODEL=$2; fi',
        *(line for line in entry if line.startswith(("gene_tree_model=", "gg_apply_registered_env_overrides ",
                                                     "forward_config_vars_to_container_env "))),
        'gene_tree_model="$SINGULARITYENV_gene_tree_model"',
        'generax_model="${SINGULARITYENV_generax_model:-}"',
        resolver, 'resolve_gene_tree_model', 'echo "$gene_tree_model"',
    ])
    result = subprocess.run(["bash", "-s", "--", current, legacy], input=script,
                            text=True, cwd=workflow.parent, capture_output=True)
    if expected is None:
        assert result.returncode != 0 and "Conflicting gene_tree_model" in result.stderr
    else:
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == expected
    assert ("Deprecation warning: generax_model" in result.stderr) == bool(legacy)


def test_query_references_resolve_each_file_once_in_species_order(tmp_path):
    references = tmp_path / "reference data"
    references.mkdir()
    filenames = ["Genus_species_more.cds.fa", "Genus_species2.fasta.gz", "Genus_other.fna"]
    for filename in filenames:
        (references / filename).touch()
    core = CORE_PATH.read_text()
    start = core.index('  mapfile -t cds_files < <(gg_find_fasta_files "${query_reference_dir}"')
    selection = core[start:core.index("  db_build_jobs=", start)]
    lookup = core[core.index('  for sp in "${cds_spp[@]}"', start):core.index("    sp_cds_blastdb=", start)]
    script = r"""
set -eu
source "$1"
query_reference_dir=$2
db_build_jobs=1
wait_until_jobn_le() { :; }
gg_species_name_from_path() {
    printf '%s\n' "$1" >&2
    gg_species_name_from_path_or_dot "$@"
}
""" + selection + lookup + r"""
    printf '%s\n' "$sp_cds"
done
"""
    util = CORE_PATH.parents[1] / "support" / "gg_util.sh"
    run = subprocess.run(["bash", "-c", script, "lookup", str(util), str(references)],
                         capture_output=True, text=True, check=True, env={**os.environ, "LC_ALL": "C"})
    assert sorted(run.stderr.splitlines()) == sorted(str(references / name) for name in filenames)
    assert run.stdout.splitlines() == [
        "sp: Genus_other", str(references / filenames[2]),
        "sp: Genus_species", str(references / filenames[0]),
        "sp: Genus_species2", str(references / filenames[1]),
    ]
