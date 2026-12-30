"""Exercise FASTQ discovery with the runtime's real amalgkit mate and metadata checks."""

import gzip
import hashlib
import json
import subprocess
from pathlib import Path

import pytest
from test_transcriptome_fastq_discovery import discover


@pytest.mark.parametrize("problem", [None, "swapped", "different", "empty"])
def test_submission_preflight_checks_mates_at_published_paths(tmp_path, problem):
    reads = tmp_path / "inputs"
    reads.mkdir()
    for mate in (1, 2):
        read_id = "different" if mate == 2 and problem == "different" else "same"
        header_mate = 3 - mate if problem == "swapped" else mate
        payload = b"" if problem == "empty" else f"@{read_id}/{header_mate}\nAC\n+\nII\n".encode()
        source = tmp_path / f"raw{mate}.fq.gz"
        source.write_bytes(gzip.compress(payload))
        (reads / f"run_{mate}.fq.gz").symlink_to(source)
    result = discover(reads, "paired")
    if problem is None:
        assert result.returncode == 0, result.stderr
        assert len(result.stdout.splitlines()) == 2
    else:
        assert result.returncode != 0
        assert result.stdout == ""
        assert {"swapped": "mate annotation", "different": "IDs/order", "empty": "Empty paired-end"}[problem] in result.stderr


def test_quant_resolves_published_gsa_metadata_against_original_digest(tmp_path):
    source = tmp_path / "selected.tsv"
    source.write_text("run\tdata_source\tgsa_selection_status\nCRR1\tgsa\tpending_input_counts\n")
    reads = tmp_path / "finished_reads" / "Species_one"
    reads.mkdir(parents=True)
    measured = reads / "metadata.tsv"
    measured.write_text("run\tdata_source\tread_count_status\ttotal_spots\nCRR1\tgsa\tmeasured\t12\n")
    (reads / "gsa_metadata_state.json").write_text(json.dumps({
        "source_digest": hashlib.sha256(source.read_bytes()).hexdigest(),
        "snapshot_digest": hashlib.sha256(measured.read_bytes()).hexdigest(),
    }))
    argv = [
        "bash", "-c", 'set -euo pipefail; GG_CORE_SOURCE_ONLY=1 source "$1"; '
        'resolve_transcriptome_quant_metadata "$2" "$3"', "_", str(Path(__file__).resolve().parents[1] / 'core/gg_transcriptome_generation_core.sh'), str(source), str(reads),
    ]
    result = subprocess.run(argv, text=True, capture_output=True, check=False)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == str(measured)
    with source.open("a") as handle:
        handle.write("CRR2\tgsa\tpending_input_counts\n")
    changed = subprocess.run(argv, text=True, capture_output=True, check=False)
    assert changed.returncode != 0
    assert "does not match the selected source" in changed.stderr


@pytest.mark.parametrize("damaged", [False, True])
def test_corset_minimap2_reads_all_reference_members_without_plain_copy(tmp_path, damaged):
    import random

    core = (Path(__file__).resolve().parents[1] / "core/gg_transcriptome_generation_core.sh").read_text()
    start = core.index('  cd "./corset_work"')
    stop = core.index('  if [[ ${#corset_bams[@]}', start)
    script = '''set -euo pipefail
GG_TASK_CPUS=1
detected_has_pacbio=0
file_isoform=$1
classified_long_fastq_files=("$2")
''' + core[start:stop]
    rng = random.Random(210)
    seqs = ["".join(rng.choices("ACGT", k=1500)) for _ in range(2)]
    data = b"".join(gzip.compress(f">ref{i}\n{seq}\n".encode()) for i, seq in enumerate(seqs))
    source = tmp_path / "my isoforms.fa.gz"
    original = data[:-5] if damaged else data
    source.write_bytes(original)
    reads = tmp_path / "run.amalgkit.fastq.gz"
    reads.write_bytes(gzip.compress(f"@read\n{seqs[1]}\n+\n{'I' * len(seqs[1])}\n".encode()))
    work = tmp_path / "corset_work"
    work.mkdir()
    result = subprocess.run(["bash", "-c", script, "test", source, reads], cwd=tmp_path,
                            capture_output=True, text=True, timeout=30)
    assert source.read_bytes() == original
    assert not (work / "assembly.fa").exists()
    bam = work / "run.bam"
    if damaged:
        assert result.returncode != 0 and "gzip" in result.stderr
        assert not bam.exists()
    else:
        assert result.returncode == 0, result.stderr
        records = subprocess.check_output(["samtools", "view", bam], text=True)
        assert records.split("\t")[2] == "ref1"


def test_busco_failure_bundle_has_standalone_plain_fasta_after_cleanup(tmp_path):
    workflow = Path(__file__).resolve().parents[1]
    core = (workflow / "core/gg_transcriptome_generation_core.sh").read_text()
    functions = core[core.index("capture_busco_failure_context() {"):core.index("run_busco_with_capture() {")]
    script = '''set -euo pipefail
source "$1/gg_util.sh"
source "$1/gg_busco.sh"
dir_transcriptome_assembly_output=$PWD
sp_ub=Species_A
busco_lineage_resolved=demo_odb12
GG_TASK_CPUS=1
''' + functions + '''
input=$(gg_stage_busco_fasta "$2" busco_infile_cds.fa 1)
test ! -e busco_infile_cds.fa
echo failure > busco_tmp.stderr.log
capture_busco_failure_context longest_cds "$input" busco_tmp.stderr.log
cleanup_busco_stage_temp_artifacts "$input"
'''
    source = tmp_path / "final CDS.fa.gz"
    data = gzip.compress(b">one\nATGGTT\n") + gzip.compress(b">two\nATGTGC\n")
    source.write_bytes(data)
    subprocess.run(["bash", "-c", script, "test", workflow / "support", source], cwd=tmp_path, check=True)
    assert source.read_bytes() == data
    assert not list(tmp_path.glob("busco_infile*"))
    bundle = tmp_path / "busco_repro/Species_A/longest_cds"
    assert (bundle / "busco_infile_cds.fa").read_bytes() == gzip.decompress(data)
    assert (bundle / "busco.stderr.log").read_text() == "failure\n"
