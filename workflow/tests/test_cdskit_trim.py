"""Run the single family trimming stage and species-tree batches with CDSKIT."""
import gzip
import os
import subprocess
from pathlib import Path

import pytest

CORE = Path(__file__).resolve().parents[1] / "core/gg_gene_evolution_core.sh"
ENTRY = CORE.parent.parent / "gg_gene_evolution_entrypoint.sh"


def stage_script():
    source = CORE.read_text()
    start = source.index('task="CDSKIT alignment trimming"')
    end = source.index('\ntask="cdskit stats for cleaned alignment"', start)
    defaults = "\n".join(line for line in ENTRY.read_text().splitlines()
                         if line.startswith(("run_cdskit_trim=", "cdskit_trim_mode=", "cdskit_trim_gaps=")))
    return "set -euo pipefail\n" + defaults + """
source "$gg_support_dir/gg_util.sh"
gg_apply_registered_env_overrides gg_gene_evolution_entrypoint.sh
og_id=OG
dir_output_active="$PWD/result"
gg_workspace_dir="$PWD"
file_og_untrimmed_aln_analysis="$PWD/input.fa"
file_og_cdskit_trim="$PWD/result/alignment.fa.gz"
file_og_cdskit_trim_log="$PWD/result/alignment.log"
file_og_cdskit_trim_map="$PWD/result/alignment.columns.tsv"
genetic_code=1
GG_TASK_CPUS=1
artifact_legacy_policy=adopt
input_sequence_mode="$TEST_MODE"
mafft_strategy="$TEST_STRATEGY"
disable_if_no_input_file() { :; }
gg_artifact_prepare_stage() {
  [[ $2 == run_cdskit_trim ]] || exit 1
  local variable=$1
  shift 2
  printf '%s\\0' "$@" > "$PWD/provenance.args"
  printf '%s' "$artifact_legacy_policy" > "$PWD/legacy-policy.txt"
  printf -v "$variable" '%s' "$TEST_UPDATE"
}
gg_artifact_record() { :; }
gg_step_start() { :; }
gg_step_skip() { :; }
mv_out() { mv -- "$1" "$2"; }
cp_out() { cp -- "$1" "$2"; }
set_analysis_file() { echo "$1=$2" >> "$PWD/selected"; }
""" + source[start:end]


def run_stage(tmp_path, mode="protein", enabled=None, trim_mode=None, gaps=None, alignment=None,
              strategy="standard", update=True):
    (tmp_path / "result/clipkit_log").mkdir(parents=True, exist_ok=True)
    (tmp_path / "input.fa").write_text(alignment or ">first full description\nATGACGACG\n>second\nATGACGACT\n")
    env = dict(os.environ, TEST_MODE=mode, TEST_STRATEGY=strategy, TEST_UPDATE=str(int(update)),
               gg_support_dir=str(CORE.parent.parent / "support"))
    if enabled is not None:
        env["GG_GENE_EVOLUTION_RUN_CDSKIT_TRIM"] = str(int(enabled))
    if trim_mode is not None:
        env["GG_GENE_EVOLUTION_CDSKIT_TRIM_MODE"] = trim_mode
    if gaps is not None:
        env["GG_GENE_EVOLUTION_CDSKIT_TRIM_GAPS"] = gaps
    return subprocess.run(["bash", "-c", stage_script()], cwd=tmp_path, env=env,
                          text=True, capture_output=True)


@pytest.mark.parametrize("mode", ["protein", "cds"])
def test_gap_stage_publishes_compatible_mask(tmp_path, mode):
    result = run_stage(tmp_path, mode=mode)
    assert result.returncode == 0, result.stderr
    provenance = (tmp_path / "provenance.args").read_bytes().split(b"\0")
    assert (tmp_path / "selected").read_text().splitlines() == [f"trimmed_aln={tmp_path}/result/alignment.fa.gz"]
    assert b"clipkit" in provenance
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
    result = run_stage(tmp_path, trim_mode="smart-gap", gaps="0.80")
    assert result.returncode == 0, result.stdout + result.stderr
    provenance = (tmp_path / "provenance.args").read_bytes().split(b"\0")
    assert b"mode=smart-gap" in provenance
    assert not any(arg.startswith(b"gaps=") for arg in provenance)
    assert (tmp_path / "legacy-policy.txt").read_text() == "adopt"


@pytest.mark.parametrize(("trim_mode", "gaps", "parameter"), [
    ("gappy", "1.01", "cdskit_trim_gaps"),
    ("automated1", "0.90", "cdskit_trim_mode"),
])
def test_invalid_trim_settings_stop_before_outputs_change(tmp_path, trim_mode, gaps, parameter):
    output = tmp_path / "result"
    output.mkdir()
    sentinel = output / "alignment.fa.gz"
    sentinel.write_bytes(b"preserved prior artifact")
    result = run_stage(tmp_path, trim_mode=trim_mode, gaps=gaps)
    assert result.returncode != 0
    assert parameter in result.stderr
    assert sentinel.read_bytes() == b"preserved prior artifact"
    assert not (tmp_path / "provenance.args").exists()


@pytest.mark.parametrize("name", [
    "run_trimal", "GG_GENE_EVOLUTION_RUN_CLIPKIT", "GG_GENE_EVOLUTION_RUN_TRIMAL",
    "GG_GENE_EVOLUTION_CLIPKIT_BINARY", "GG_GENE_EVOLUTION_CLIPKIT_SOURCE_MANIFEST",
    "GG_GENE_EVOLUTION_CLIPKIT_GAPS", "GG_GENE_EVOLUTION_CLIPKIT_MODE",
])
def test_retired_overrides_fail_before_starting_workflow(tmp_path, name):
    result = subprocess.run(["bash", str(ENTRY)], cwd=ENTRY.parent.parent, text=True, capture_output=True,
                            env=dict(os.environ, GG_COMMON_TMP_ROOT=str(tmp_path), **{name: "0"}))
    assert result.returncode != 0
    assert name in result.stderr and "run_cdskit_trim" in result.stderr


def test_only_one_family_trimming_stage_is_configurable():
    flags = subprocess.check_output(
        ["bash", "-c", 'source "$1"; gg_print_entrypoint_config_vars "$2"', "_",
         str(ENTRY.parent / "support/gg_entrypoint_config_vars.sh"), ENTRY.name], text=True).splitlines()
    assert {flag for flag in flags if "trim" in flag or "clipkit" in flag} == {
        "run_cdskit_trim", "cdskit_trim_mode", "cdskit_trim_gaps"}
    source = CORE.read_text()
    assert "run_trimal" not in source and "run_clipkit" not in source
    assert source.count("cdskit trim ") == 1


@pytest.mark.parametrize("mode", ["protein", "cds"])
def test_disabled_trim_keeps_upstream_alignment(tmp_path, mode):
    result = run_stage(tmp_path, mode=mode, enabled=False)
    assert result.returncode == 0, result.stderr
    assert not (tmp_path / "result/alignment.fa.gz").exists()
    assert not (tmp_path / "result/alignment.log").exists()
    assert not (tmp_path / "selected").exists()


@pytest.mark.parametrize("mode", ["protein", "cds"])
def test_cached_trim_is_selected_without_rewriting(tmp_path, mode):
    output = tmp_path / "result/alignment.fa.gz"
    output.parent.mkdir()
    output.write_bytes(b"previous output")
    result = run_stage(tmp_path, mode=mode, update=False)
    assert result.returncode == 0, result.stderr
    assert output.read_bytes() == b"previous output"
    assert (tmp_path / "selected").read_text().splitlines() == [f"trimmed_aln={output}"]


def test_protein_backbone_reports_empty_rows_after_trimming(tmp_path):
    result = run_stage(tmp_path, strategy="query_backbone", alignment=">A\nACD\n>B\n-X-\n>C\nCDA\n")
    assert result.returncode == 0, result.stderr
    with gzip.open(tmp_path / "result/alignment.fa.gz", "rt") as stream:
        assert stream.read().splitlines() == [">A", "ACD", ">C", "CDA"]
    excluded = tmp_path / "result/clipkit_log/OG_clipkit_empty_rows.tsv"
    assert excluded.read_text().splitlines()[-1] == "B\tno_usable_residues_after_trimming"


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


def test_cds_final_columns_follow_occupancy_filter(tmp_path):
    data = ">A\nATGGGCAAA\n>B\nATG---AAA\n>C\nATG---ACC\n>D\nATG---CTG\n"
    result = run_stage(tmp_path, mode="cds", alignment=data)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "result/alignment.log").read_text().count(" keep ") == 9
    assert (tmp_path / "result/alignment.columns.tsv").read_text().splitlines()[1:] == [
        "1\t1", "2\t2", "3\t3", "4\t", "5\t", "6\t", "7\t4", "8\t5", "9\t6"]
    with gzip.open(tmp_path / "result/alignment.fa.gz", "rt") as handle:
        assert handle.read().splitlines()[1::2] == ["ATGAAA", "ATGAAA", "ATGACC", "ATGCTG"]


@pytest.mark.parametrize("mode", ["protein", "cds"])
def test_species_alignment_uses_selected_translation_table(tmp_path, mode):
    core = (CORE.parent / "gg_genome_evolution_core.sh").read_text()
    helper = core[core.index("align_species_families() {"):core.index('task="MAFFT alignment"')]
    sequence = "ATGTGA" if mode == "cds" else "MW"
    data = f">A\n{sequence}\n>B\n{sequence}\n"
    (tmp_path / "raw.fa").write_text(data)
    marker = core[core.index("write_busco_marker() {"):core.index('task="Generating FASTA files for species-tree BUSCO genes"')]
    script = marker + helper + '''
write_busco_marker raw.fa source.fa.gz none
GG_GENOME_PARALLEL_JOBS=1
gg_find_file_basenames() { printf '%s\\n' source.fa.gz small.fa; }
wait_until_jobn_le() { :; }
gg_background_register() { wait "$1"; }
wait_for_background_jobs() { :; }
head -2 raw.fa > small.fa
align_species_families . '*' . .aln.gz skip
test ! -e small.aln.gz
align_species_families . '*' . .keep.gz keep
test -s small.keep.gz
'''
    subprocess.run(["bash", "-euc", script], cwd=tmp_path, check=True,
                   env=dict(os.environ, input_sequence_mode=mode, genetic_code="2"))
    assert gzip.decompress((tmp_path / "source.fa.gz").read_bytes()).decode() == data
    assert gzip.decompress((tmp_path / "source.aln.gz").read_bytes()).decode() == data
    assert gzip.decompress((tmp_path / "small.keep.gz").read_bytes()).decode() == f">A\n{sequence}\n"


@pytest.mark.parametrize("bad_tree", [False, True])
def test_pruning_publishes_literal_id_alignments_and_nhx_together(tmp_path, bad_tree):
    core = CORE.read_text()
    start = core.index('  pruning_outputs=()')
    end = core.index('  gg_artifact_record "${tree_pruning_provenance_args[@]}"', start)
    script = '''set -euo pipefail
source "$gg_support_dir/gg_util.sh"
og_id=OG
GG_TASK_CPUS=1
file_og_expression=expression
''' + core[start:end]
    (tmp_path / "expression").write_text("id\tlevel\na.b\t1\nc\t2\nd\t3\n")
    data = ">a.b description\nATG\n>axb\nGCC\n>c\nACC\n>d\nGGT\n"
    tree = "((a.b:1,c:1)n:1[&&NHX:D=N],axb:1,d:1);"
    env = dict(os.environ, gg_support_dir=str(CORE.parent.parent / "support"))
    outputs = []
    for stage in ("trimmed_aln", "untrimmed_aln", "unrooted_tree", "rooted_tree", "dated_tree"):
        source = tmp_path / (stage + (".fa.gz" if stage.endswith("aln") else ".nwk"))
        out = tmp_path / ("new." + source.name)
        outputs.append(out)
        if stage.endswith("aln"):
            source.write_bytes(gzip.compress(data.encode()))
        else:
            source.write_text("malformed(" if bad_tree and stage == "dated_tree" else tree)
        out.write_bytes(b"previous")
        env["file_og_" + stage + "_analysis"] = str(source)
        env["file_og_" + stage + "_pruned"] = str(out)
    result = subprocess.run(["bash", "-c", script], cwd=tmp_path, env=env, text=True, capture_output=True)
    if bad_tree:
        assert result.returncode != 0
        assert all(path.read_bytes() == b"previous" for path in outputs)
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        for out in outputs[:2]:
            assert gzip.decompress(out.read_bytes()).decode() == data.replace(">axb\nGCC\n", "")
        for out in outputs[2:]:
            assert "axb" not in out.read_text() and "a.b" in out.read_text()
        assert "D=N" in outputs[3].read_text()
