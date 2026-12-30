"""Exercise the native getfastq wrapper and publication gates without downloading reads."""

import gzip
import json
import subprocess

import pytest
from test_nig_local_sra import DRR, DRX, WORKFLOW, metadata, source

MISSING = "SRR00345678"

# Probe installed AMALGKIT options normally. Stand in for the acquisition
# command only, recording its input and returning small offline outputs.
WRAPPER = r'''
set -euo pipefail
gg_support_dir=$1/support
source "$gg_support_dir/gg_util.sh"
GG_CORE_SOURCE_ONLY=1 source "$1/core/gg_transcriptome_generation_core.sh"
selected_transcriptome_mode=$2
quantification_only=$3
run_amalgkit_quant=$quantification_only
amalgkit_read_source_format=$4
amalgkit_allow_read_format_fallback=$5
amalgkit_use_prefetched_reads=$6
gg_nig_dra_root=$7
dir_tmp=$PWD/work
dir_amalgkit_getfastq_sp=$PWD/published
file_amalgkit_metadata=$PWD/metadata.tsv
gg_workspace_downloads_dir=$PWD/downloads
dir_amalgkit_download_dir=$gg_workspace_downloads_dir
if [[ $quantification_only == 1 ]]; then dir_amalgkit_download_dir=$dir_tmp/downloads; fi
dir_amalgkit_download_lock_dir=$gg_workspace_downloads_dir/locks
GG_TASK_CPUS=2
amalgkit_ncbi_metadata_max_concurrency=3
amalgkit_ncbi_download_max_concurrency=4
amalgkit_aws_download_max_concurrency=5
amalgkit_gcp_download_max_concurrency=6
amalgkit_gsa_download_max_concurrency=2
amalgkit_rrna_filter=no
amalgkit_rrna_filter_jobs=1
amalgkit_rrna_filter_chunk_spots=5000000
amalgkit_rrna_filter_memory_limit=auto
amalgkit_contam_filter=no
contamination_removal_rank_for_amalgkit=domain
dir_mmseqs2_db=$PWD/db
amalgkit() {
  if [[ $2 == --help ]]; then
    command amalgkit "$@"
    return
  fi
  printf '%s\n' "$@" > "$attempt_label.args"
  local archive="$dir_tmp/getfastq/DRR1234567/DRR1234567.sra"
  if [[ -f "$archive" ]]; then
    [[ ! -L "$archive" ]] || return 1
    mv -- "$archive" "$attempt_label.input" || return 1
  fi
  if [[ -e retry && "$attempt_label" == initial ]]; then
    echo 'ERROR: getfastq failed for 1/2 SRA runs. SRR00345678: Original FASTQ download failed for SRR00345678.'
    return 1
  fi
  cp -R -- completed/. "$dir_tmp/getfastq/"
}
stage_getfastq_outputs_for_resume
run_amalgkit_getfastq_or_fallback
[[ "$getfastq_content_validated" == 1 ]]
if [[ "$quantification_only" == 1 ]]; then [[ -s "$quant_fastq_proof" ]]; fi
'''


@pytest.mark.parametrize("mode,quant,fmt,fallback,prefetch,case,hit", [
    ("sraid", 0, "auto", "auto", 0, "retry", True),
    ("metadata", 1, "sra", "no", 0, "normal", True),
    ("metadata", 1, "fastq", "yes", 0, "normal", False),
    ("metadata", 1, "auto", "auto", 1, "normal", False),
    ("fastq", 0, "auto", "auto", 0, "normal", False),
    ("metadata", 0, "auto", "auto", 0, "disabled", False),
    ("metadata", 0, "auto", "auto", 0, "resume", False),
])
def test_local_sra_at_getfastq_boundary(tmp_path, mode, quant, fmt, fallback, prefetch, case, hit):
    root = tmp_path / "dra"
    archive = source(root)
    table = metadata(tmp_path / "metadata.tsv",
                     dict(run=DRR, experiment=DRX, scientific_name="Plant one"),
                     dict(run=MISSING, experiment="SRX00122233", scientific_name="Plant one"))
    runs = []
    for run in (DRR, MISSING):
        folder = tmp_path / "completed" / run
        folder.mkdir(parents=True)
        reads = folder / f"{run}.amalgkit.fastq.gz"
        reads.write_bytes(gzip.compress(b"@read\nACGT\n+\nIIII\n"))
        (folder / "getfastq_stats.tsv").write_text(f"run\tnum_written\tbp_fastp_in\n{run}\t1\t4\n")
        runs.append(dict(run=run, layout="single", fingerprint="a" * 64, outputs=[{"name": reads.name}]))
    (tmp_path / "completed/getfastq_completion.json").write_text(json.dumps(
        dict(schema_version=3, status="complete", fingerprint="b" * 64, run_count=2, runs=runs)))
    if case == "retry":
        (tmp_path / "retry").touch()
    if case == "resume":
        retained = tmp_path / "published" / DRR
        retained.mkdir(parents=True)
        (retained / ".processing").write_text("preserve")

    result = subprocess.run(
        ["bash", "-c", WRAPPER, "_", WORKFLOW, mode, str(quant), fmt, fallback, str(prefetch),
         "" if case == "disabled" else root], cwd=tmp_path, text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert (tmp_path / "initial.input").exists() == hit
    if hit:
        assert (tmp_path / "initial.input").read_bytes() == archive.read_bytes()
        assert not (tmp_path / "initial.input").samefile(archive)
        assert result.stdout.count("hits=1 fallback=1") == 1
    if case == "retry":
        assert (tmp_path / "retry_download.args").read_bytes() == (tmp_path / "initial.args").read_bytes()
        assert not (tmp_path / "retry_download.input").exists()
    if case == "resume":
        assert (tmp_path / "published" / DRR / ".processing").read_text() == "preserve"
    args = (tmp_path / "initial.args").read_text().splitlines()
    assert args[0] == "getfastq"
    options = dict(zip(args[1::2], args[2::2], strict=True))
    assert options["--metadata"] == str(table)
    assert options["--out_dir"] == str(tmp_path / "work")
    assert options["--read_source_format"] == fmt and options["--allow_read_format_fallback"] == fallback
    assert options["--remove_sra"] == "yes" and options["--redo"] == "no"
    assert options["--threads"] == "2" and options["--ncbi_download_max_concurrency"] == "4"
    assert options["--download_lock_dir"] == str(tmp_path / "downloads/locks")
    assert options.get("--read_stage") == ("process" if prefetch else None)
    if prefetch:
        assert options["--prefetch_dir"] == str(tmp_path / "downloads/amalgkit_prefetch")
    manifest = json.loads((tmp_path / "published/getfastq_completion.json").read_text())
    assert manifest["schema_version"] == 4 and manifest["read_source"] == "amalgkit"
    assert [entry["run"] for entry in manifest["runs"]] == [DRR, MISSING]
