"""Exercise the CDSKIT stages that publish legacy trimming paths."""
import gzip
import os
import subprocess
from pathlib import Path

import pytest

CORE = Path(__file__).resolve().parents[1] / "core/gg_gene_evolution_core.sh"


def stage_script():
    source = CORE.read_text()
    start = source.index('task="CDSKIT gap trimming"')
    end = source.index('\ntask="cdskit stats for cleaned alignment"', start)
    return """set -euo pipefail
og_id=OG
dir_output_active="$PWD/result"
gg_workspace_dir="$PWD"
file_og_untrimmed_aln_analysis="$PWD/input.fa"
file_og_clipkit="$PWD/result/alignment.fa.gz"
file_og_clipkit_log="$PWD/result/alignment.log"
genetic_code=1
GG_TASK_CPUS=1
artifact_legacy_policy=adopt
run_clipkit=${TEST_RUN_CLIPKIT:-1}
input_sequence_mode="$TEST_MODE"
mafft_strategy=standard
clipkit_binary="${TEST_BINARY:-cdskit}"
clipkit_source_manifest="${TEST_MANIFEST:-}"
disable_if_no_input_file() { :; }
gg_artifact_prepare_stage() {
  local variable=$1
  shift 2
  printf '%s\\0' "$@" > "$PWD/provenance.args"
  printf '%s' "$artifact_legacy_policy" > "$PWD/legacy-policy.txt"
  printf -v "$variable" '%s' 1
}
gg_artifact_record() { :; }
gg_step_start() { :; }
gg_step_skip() { :; }
mv_out() { mv -- "$1" "$2"; }
cp_out() { cp -- "$1" "$2"; }
set_analysis_file() { :; }
""" + source[start:end]


def run_stage(tmp_path, mode="protein", binary=None, manifest=None, enabled=True,
              clipkit_mode=None, gaps=None, alignment=None):
    (tmp_path / "result").mkdir(exist_ok=True)
    (tmp_path / "input.fa").write_text(alignment or ">first full description\nATGACGACG\n>second\nATGACGACT\n")
    env = dict(os.environ, TEST_MODE=mode, TEST_RUN_CLIPKIT=str(int(enabled)))
    if binary is not None:
        env["TEST_BINARY"] = str(binary)
    if manifest is not None:
        env["TEST_MANIFEST"] = str(manifest)
    if clipkit_mode is not None:
        env["clipkit_mode"] = clipkit_mode
    if gaps is not None:
        env["clipkit_gaps"] = gaps
    return subprocess.run(["bash", "-c", stage_script()], cwd=tmp_path, env=env,
                          text=True, capture_output=True)


@pytest.mark.parametrize("mode", ["protein", "cds"])
def test_gap_stage_publishes_compatible_mask(tmp_path, mode):
    result = run_stage(tmp_path, mode=mode)
    assert result.returncode == 0, result.stderr
    provenance = (tmp_path / "provenance.args").read_bytes().split(b"\0")
    assert b"trimmer=cdskit" in provenance
    assert b"mode=gappy" in provenance
    assert b"gaps=0.90" in provenance
    with gzip.open(tmp_path / "result/alignment.fa.gz", "rt") as handle:
        assert handle.read().splitlines()[1::2] == ["ATGACGACG", "ATGACGACT"]
    mask = (tmp_path / "result/alignment.log").read_text().splitlines()
    assert len(mask) == 9
    assert mask[0] == "1 keep constant 0.0"


def test_default_gap_stage_has_no_external_runtime_inputs(tmp_path):
    result = run_stage(tmp_path)
    assert result.returncode == 0, result.stderr
    provenance = (tmp_path / "provenance.args").read_bytes()
    assert b"clipkit_executable=" not in provenance
    assert b"clipkit_source_manifest=" not in provenance
    assert b"clipkit_empty_rows=" not in provenance
    assert (tmp_path / "legacy-policy.txt").read_text() == "stop"


@pytest.mark.parametrize(("gaps", "expected_sequence"), [(None, "AAAC"), ("0.95", "AAAGC")])
def test_fixed_cutoff_trims_sites_at_or_above_threshold(tmp_path, gaps, expected_sequence):
    alignment = ">first\nAAATGC\n>second\nAAA-GC\n>third\nAAA--C\n"
    alignment += "".join(f">sequence{i}\nAAA---\n" for i in range(4, 21))
    result = run_stage(tmp_path, gaps=gaps, alignment=alignment)
    assert result.returncode == 0, result.stdout + result.stderr
    with gzip.open(tmp_path / "result/alignment.fa.gz", "rt") as fasta:
        assert fasta.readline().strip() == ">first"
        assert fasta.readline().strip() == expected_sequence


def test_smart_gap_retains_previous_provenance_contract(tmp_path):
    result = run_stage(tmp_path, clipkit_mode="smart-gap", gaps="0.80")
    assert result.returncode == 0, result.stdout + result.stderr
    provenance = (tmp_path / "provenance.args").read_bytes().split(b"\0")
    assert b"mode=smart-gap" in provenance
    assert not any(arg.startswith(b"gaps=") for arg in provenance)
    assert (tmp_path / "legacy-policy.txt").read_text() == "adopt"


@pytest.mark.parametrize(("clipkit_mode", "gaps", "parameter"), [
    ("gappy", "1.01", "clipkit_gaps"),
    ("unknown", "0.90", "clipkit_mode"),
])
def test_invalid_clipkit_settings_stop_before_outputs_change(tmp_path, clipkit_mode, gaps, parameter):
    output = tmp_path / "result"
    output.mkdir()
    sentinel = output / "alignment.fa.gz"
    sentinel.write_bytes(b"preserved prior artifact")
    result = run_stage(tmp_path, clipkit_mode=clipkit_mode, gaps=gaps)
    assert result.returncode != 0
    assert parameter in result.stderr
    assert sentinel.read_bytes() == b"preserved prior artifact"
    assert not (tmp_path / "provenance.args").exists()


@pytest.mark.parametrize("missing", ["executable", "manifest"])
def test_missing_selected_runtime_stops_before_existing_outputs_change(tmp_path, missing):
    output = tmp_path / "result"
    output.mkdir()
    sentinel = output / "alignment.fa.gz"
    sentinel.write_bytes(b"preserved prior artifact")
    result = run_stage(tmp_path, binary=tmp_path / "absent" if missing == "executable" else "cdskit",
                       manifest=tmp_path / "absent-manifest")
    assert result.returncode != 0
    assert "External ClipKIT was retired" in result.stderr
    assert sentinel.read_bytes() == b"preserved prior artifact"
    assert not (tmp_path / "provenance.args").exists()


def test_disabled_clipkit_does_not_require_unused_external_runtime(tmp_path):
    result = run_stage(tmp_path, binary=tmp_path / "absent", enabled=False)
    assert result.returncode == 0, result.stderr
    assert not (tmp_path / "result/alignment.fa.gz").exists()


@pytest.mark.parametrize("mode", ["protein", "cds"])
def test_gene_family_automated1_pipeline(tmp_path, mode):
    source = CORE.read_text()
    setup = stage_script().split('task="CDSKIT gap trimming"')[0]
    stage = source[source.index('task="CDSKIT automated1"'):source.index('task="CDSKIT gap trimming"')]
    (tmp_path / "result").mkdir()
    (tmp_path / "input.fa").write_text(">A\nATG---TTTAAAGTT\n>B\nATGGGCTTCAAGGTG\n>C\nATG---TTCAAAGTC\n")
    args = setup + '\nrun_trimal=1\nfile_og_trimal="$PWD/result/trim.fa.gz"\n' + stage
    result = subprocess.run(["bash", "-c", args], cwd=tmp_path, text=True, capture_output=True,
                            env=dict(os.environ, TEST_MODE=mode))
    assert result.returncode == 0, result.stderr
    with gzip.open(tmp_path / "result/trim.fa.gz", "rt") as handle:
        assert handle.read().splitlines()[1::2] == ["ATGTTTAAAGTT", "ATGTTCAAGGTG", "ATGTTCAAAGTC"]


@pytest.mark.parametrize("mode", ["protein", "cds"])
def test_species_tree_automated1_gzip_batches(tmp_path, mode):
    source = (CORE.parent / "gg_genome_evolution_core.sh").read_text()
    function = source[source.index("trim_species_alignments() {"):source.index('task="CDSKIT automated1"')]
    assert source.count('trim_species_alignments "${dir_') == 2
    for index in range(35):
        with gzip.open(tmp_path / f"{index}.mafft.fa.gz", "wt") as handle:
            handle.write(">A\nATG---TTTAAAGTT\n>B\nATGGGCTTCAAGGTG\n>C\nATG---TTCAAAGTC\n")
    env = dict(os.environ, genetic_code="1", input_sequence_mode=mode, GG_GENOME_PARALLEL_JOBS="1")
    script = """
gg_find_file_basenames() { printf '%s\\n' *.mafft.fa.gz; }
wait_until_jobn_le() { :; }
gg_background_register() { wait "$1"; }
wait_for_background_jobs() { :; }
""" + function + "trim_species_alignments . '*.mafft.fa.gz' . .trim.gz"
    subprocess.run(["bash", "-euc", script], cwd=tmp_path, env=env, check=True)
    for index in range(35):
        with gzip.open(tmp_path / f"{index}.trim.gz", "rt") as handle:
            assert handle.read().splitlines()[1::2] == ["ATGTTTAAAGTT", "ATGTTCAAGGTG", "ATGTTCAAAGTC"]
