import subprocess
from pathlib import Path

import pytest

WORKFLOW_DIR = Path(__file__).resolve().parents[1]
CORE_PATH = WORKFLOW_DIR / "core" / "gg_gene_evolution_core.sh"
EXECUTION_RUNTIME_PATH = WORKFLOW_DIR / "support" / "gg_util" / "07_execution_runtime.sh"


@pytest.mark.parametrize("count", [0, 1, 2, 3, 4])
def test_iqtree_reports_insufficient_sequences_before_tool_dispatch(tmp_path, count):
    text = CORE_PATH.read_text()
    start = text.index('  num_seq=$(gg_count_fasta_records', text.index('task="IQ-TREE"'))
    end = text.index('  if [[ ${num_seq} -ge 4 ]]', start)
    alignment = tmp_path / 'alignment.fa'
    alignment.write_text(''.join(f'>Species_a_g{i}\nMAAA\n' for i in range(count)))
    script = ('set -e\nog_id=family1\nfile_og_trimmed_aln_analysis=$1\n'
              'gg_count_fasta_records() { awk \'/^>/ {n++} END {print n+0}\' "$1"; }\n' +
              text[start:end] + '\nprintf "tool-dispatch\\n"\n')
    result = subprocess.run(['bash', '-c', script, 'preflight', str(alignment)], capture_output=True, text=True)
    if count < 3:
        assert result.returncode == 1 and 'tool-dispatch' not in result.stdout
        assert f'family=family1, sequences={count}; at least 3 sequences' in result.stderr
    else:
        assert result.returncode == 0 and result.stdout == 'tool-dispatch\n'


@pytest.mark.parametrize("rows,task,expected", [
    ("HOG0000004\t1\nHOG0000005\t20\n", "1", "HOG0000004"),
    ("HOG0000004\t1\r\nHOG0000005\t20\r\n", "2", "HOG0000005"),
    ("HOG0000004\t1\nHOG0000005\t20", "2", "HOG0000005"),
    ("00001\t1\n00002\t1\n", "2", "00002"),
    ("1\t1\n001\t1\n", "2", "001"),
    ("1\n001\r\n", "2", "001"),
    ("HOG0000004\t1\nHOG0000004\r\n", "1", None),
    ("HOG0000004\t1\n\r\n", "1", None),
    ("Aα\t1\nAβ\t1\n", "1", "Aα"),
    ("HOG0000004\t1\nHOG0000004\t20\n", "1", None),
    ("HOG0000004\t1\nHOG0000004\t1\n", "1", None),
    ("\t1\nHOG0000004\t20\n", "2", None),
    ("HOG0000004\t20\n\t1\n", "1", None),
    ("HOG0000004\t20\n\n", "1", None),
])
def test_orthogroup_array_catalog_is_unambiguous_before_production(tmp_path, rows, task, expected):
    result = _select_orthogroup(tmp_path, rows, task)
    if expected:
        assert result.returncode == 0, result.stderr
        assert result.stdout == f"OrthoGroup ID: {expected}\n"
    else:
        assert result.returncode != 0
        assert "Refusing to start gg_gene_evolution with an ambiguous orthogroup catalog" in result.stderr
        assert "OrthoGroup ID:" not in result.stdout


def _select_orthogroup(tmp_path, rows, task):
    catalog = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    catalog.write_bytes(("Orthogroup\tTotal\n" + rows).encode())
    text = CORE_PATH.read_text(encoding="utf-8")
    start = text.index('    if [[ ! -s "${file_orthogroup_genecount_selected}"')
    end = text.index('    run_extract_query_fasta=0', start)
    script = 'set -eu\nfile_orthogroup_genecount_selected="$1"\nGG_ARRAY_TASK_ID="$2"\n' + text[start:end]
    return subprocess.run(["bash", "-c", script, "catalog-preflight", str(catalog), task],
                          text=True, capture_output=True, check=False)


@pytest.mark.parametrize("rows,task,message", [
    ("", "1", "No orthogroup rows"),
    ("OG1\t1\n", "0", "positive integer"),
    ("OG1\t1\n", "x", "positive integer"),
    ("OG1\t1\n", "2", "out of range for 1 orthogroups"),
])
def test_catalog_bounds_before_selection(tmp_path, rows, task, message):
    result = _select_orthogroup(tmp_path, rows, task)
    assert result.returncode != 0
    assert message in result.stdout
    assert "OrthoGroup ID:" not in result.stdout


def _orthogroup_extraction_preflight_source() -> str:
    text = CORE_PATH.read_text(encoding="utf-8")
    start = text.index('task="Orthogroup extraction with NWKIT"')
    end = text.index(
        'if [[ "${mode_gene_evolution}" == "query2family" && ${orthogroup_extraction_needs_update}',
        start,
    )
    return text[start:end]


def _run_orthogroup_extraction_preflight(
    tmp_path: Path,
    *,
    create_rooted_tree: bool,
) -> subprocess.CompletedProcess[str]:
    query = tmp_path / "query.txt"
    query.write_text("Species_one_gene1\n", encoding="utf-8")
    alignment = tmp_path / "trimmed.fa"
    alignment.write_text(">Species_one_gene1\nATG\n", encoding="utf-8")
    unrooted_tree = tmp_path / "unrooted.nwk"
    unrooted_tree.write_text("(Species_one_gene1);\n", encoding="utf-8")
    rooted_tree = tmp_path / "rooted.nwk"
    if create_rooted_tree:
        rooted_tree.write_text("(Species_one_gene1);\n", encoding="utf-8")
    missing_generax_tree = tmp_path / "generax.nhx"
    capture = tmp_path / "provenance-args.txt"

    script = "\n".join(
        [
            "set -eu",
            r'''
execution_runtime_path=$1
file_query_gene=$2
file_og_trimmed_aln_analysis=$3
file_og_iqtree_tree=$4
file_og_rooted_tree=$5
file_og_rooted_tree_analysis=$6
capture_path=$7
source "${execution_runtime_path}"

mode_gene_evolution=query2family
run_orthogroup_extraction=1
dir_output_active=/output/query2family
og_id=OG0001
gg_workspace_dir=/workspace
file_og_query_blast=/output/query2family/query_blast/OG0001.tsv
file_og_orthogroup_extraction_nwk=/output/query2family/orthogroup_extraction_nwk/OG0001.nwk
file_og_orthogroup_extraction_rooted_nwk=/output/query2family/orthogroup_extraction_rooted_nwk/OG0001.nwk
file_og_orthogroup_extraction_fasta=/output/query2family/orthogroup_extraction_fasta/OG0001.fa.gz
input_sequence_mode=cds
genetic_code=1
tree_rooting_method=mv

gg_artifact_prepare_stage() {
  local needs_update_variable=$1
  shift 2
  printf -v "${needs_update_variable}" '%s' 0
  printf '%s\n' "$@" > "${capture_path}"
}
''',
            _orthogroup_extraction_preflight_source(),
            "printf 'run=%s original=%s\\n' \"${run_orthogroup_extraction}\" \"${run_orthogroup_extraction_original}\"",
        ]
    )
    return subprocess.run(
        [
            "bash",
            "-s",
            "--",
            str(EXECUTION_RUNTIME_PATH),
            str(query),
            str(alignment),
            str(unrooted_tree),
            str(rooted_tree),
            str(missing_generax_tree),
            str(capture),
        ],
        input=script,
        text=True,
        capture_output=True,
        check=False,
    )


def test_fresh_run_uses_pre_generax_rooted_tree_for_extraction(tmp_path: Path):
    completed = _run_orthogroup_extraction_preflight(
        tmp_path,
        create_rooted_tree=True,
    )

    assert completed.returncode == 0, completed.stderr + completed.stdout
    assert "run=1 original=1" in completed.stdout
    captured = (tmp_path / "provenance-args.txt").read_text(encoding="utf-8")
    assert f"rooted_tree={tmp_path / 'rooted.nwk'}" in captured
    assert str(tmp_path / "generax.nhx") not in captured


def test_requested_extraction_fails_instead_of_silently_skipping_missing_root(
    tmp_path: Path,
):
    completed = _run_orthogroup_extraction_preflight(
        tmp_path,
        create_rooted_tree=False,
    )

    assert completed.returncode != 0
    assert "Disabled run_orthogroup_extraction" in completed.stdout
    assert (
        "Orthogroup extraction was requested but its required inputs are unavailable. "
        "Refusing to continue without extraction."
    ) in completed.stderr
    assert not (tmp_path / "provenance-args.txt").exists()


@pytest.mark.parametrize("family,expected", [
    ("001", ["zero_a", "zero_b"]),
    ("1", ["one"]),
    ("OG.1", ["dot"]),
    ("OG+1", ["plus"]),
    ("OG", ["short"]),
    ("NA", ["label"]),
    ("Aα", ["unicode"]),
    ("absent", None),
    ("absent.1", None),
])
def test_orthogroup_membership_reads_only_the_exact_family(tmp_path, family, expected):
    catalog = tmp_path / "Orthogroups.selected.tsv"
    catalog.write_bytes(("Orthogroup\tSpecies_a\tSpecies_b\n"
                         "1\tone\n001\tzero_a, zero_b\nOG10\tprefix\nOGx1\twildcard\n"
                         "OG.1\tdot\nOG+1\tplus\nOG\tshort\nNA\tlabel\nAα\tunicode\n").encode())
    core = CORE_PATH.read_text()
    start = core.index('    genes=()', core.index('gg_artifact_prepare_stage primary_fasta_needs_update'))
    body = core[start:core.index('  elif ', start)]
    result = subprocess.run(["bash", "-c", 'set -eu\nfile_og=$1\nog_id=$2\n' + body
                             + '\nfor gene in "${genes[@]}"; do echo "$gene"; done', 'test', str(catalog), family],
                            text=True, capture_output=True)
    if expected is None:
        assert result.returncode != 0
        assert "Cannot read orthogroup" in result.stderr
        return
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines() == expected
