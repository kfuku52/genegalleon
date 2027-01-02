"""Offline shell checks at the native transcriptome launch and command boundaries."""
import fcntl
import json
import os
import runpy
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

WORKFLOW = Path(__file__).resolve().parents[1]
CORE = WORKFLOW / "core/gg_transcriptome_generation_core.sh"
POOL = f".genegalleon-getfastq-{os.getuid()}"
PUBLISHED = "output/amalgkit_getfastq/Plant_one"
LEGACY = PUBLISHED + "_safely_removed.txt"


def launch(tmp_path, job="assembly", **settings):
    # Keep bootstrap, overrides, runtime reset and bind handling. Stop at activation.
    (tmp_path / "gg_util.sh").write_text(r'''
source "$gg_workflow_dir/support/gg_util.sh"
gg_scheduler_runtime_prelude() { :; }
gg_normalize_scheduler_env() { :; }
set_singularity_command() { singularity_command=(singularity exec); }
gg_entrypoint_activate_container_runtime() {
  echo "bind=${SINGULARITY_BINDPATH:-}"
  echo "mode=$APPTAINERENV_quantification_only/$SINGULARITYENV_run_assembly"
  for prefix in APPTAINERENV SINGULARITYENV; do
    for key in slots dir psi wait_seconds; do
      name=${prefix}_getfastq_io_$key
      echo "$name=${!name}"
    done
  done
  exit 0
}
''')
    (tmp_path / "getfastq_io.py").symlink_to(WORKFLOW / "support/getfastq_io.py")
    env = {k: v for k, v in os.environ.items() if not k.startswith(("GG_", "KFAUTO_", "gg_"))}
    env.update(gg_workspace_dir=str(tmp_path / "workspace"), gg_support_dir=str(tmp_path),
               GG_COMMON_TMP_ROOT="workspace")
    env.update({"GG_TRANSCRIPTOME_GETFASTQ_IO_" + k: v for k, v in settings.items()})
    script = WORKFLOW / "gg_transcriptome_generation_entrypoint.sh"
    if job != "assembly":
        env["GG_BOOTSTRAP_PYTHON"] = sys.executable
        manifest = tmp_path / "refs/inputs.tsv"
        manifest.parent.mkdir()
        manifest.touch()
        env["GG_COMMON_REPRESENTATIVE_INPUTS"] = str(manifest)
        if job == "annotation":
            # The annotation config sources a container build input even for a handoff.
            workflow = tmp_path / "workflow"
            workflow.mkdir()
            for path in ("support", "gg_common_params.sh", "gg_path_defaults.sh", script.name, "gg_genome_annotation_entrypoint.sh"):
                (workflow / path).symlink_to(WORKFLOW / path)
            (tmp_path / "container").mkdir()
            (tmp_path / "container/source_branches.env").write_text("GG_SOURCE_ORIONGENO_REPO_REF=fixture\n")
            script = workflow / "gg_genome_annotation_entrypoint.sh"
            env["GG_GENOME_ANNOTATION_RUN_TRANSCRIPT_QUANTIFICATION"] = "1"
        else:
            env["GG_TRANSCRIPTOME_QUANTIFICATION_ONLY"] = "1"
    return subprocess.run(["bash", script], env=env, cwd=tmp_path, capture_output=True, text=True)


@pytest.mark.parametrize("job", ["assembly", "quantification", "annotation"])
def test_native_forwarding_and_private_bind(tmp_path, job):
    base = tmp_path / "shared coordination"
    base.mkdir()
    result = launch(tmp_path, job, SLOTS="2", DIR=str(base), PSI="41", WAIT_SECONDS="9")
    assert result.returncode == 0, result.stderr
    pool = base / POOL
    assert pool.stat().st_mode & 0o777 == 0o700
    assert not list(pool.iterdir())
    binds = next(line[5:] for line in result.stdout.splitlines() if line.startswith("bind=")).split(",")
    assert [b for b in binds if "/gg_getfastq_io" in b] == [f"{pool}:/gg_getfastq_io"]
    assert not any(b.startswith(f"{base}:") for b in binds)
    if job != "assembly":
        assert f"{tmp_path}/refs:{tmp_path}/refs:ro" in binds
    assert ("mode=0/1" if job == "assembly" else "mode=1/0") in result.stdout
    for prefix in ("APPTAINERENV", "SINGULARITYENV"):
        for setting in ("slots=2", "dir=/gg_getfastq_io", "psi=41", "wait_seconds=9"):
            assert f"{prefix}_getfastq_io_{setting}" in result.stdout.splitlines()


def test_default_does_not_prepare_or_bind_a_pool(tmp_path):
    result = launch(tmp_path, DIR=str(tmp_path))
    assert result.returncode == 0, result.stderr
    assert not (tmp_path / POOL).exists()
    assert "/gg_getfastq_io" not in result.stdout
    for setting in ("slots=0", "dir=", "psi=0", "wait_seconds=86400"):
        assert f"APPTAINERENV_getfastq_io_{setting}" in result.stdout.splitlines()


@pytest.mark.parametrize("override,error", [
    ({"SLOTS": "1000"}, "--slots"), ({"SLOTS": ""}, "--slots"), ({"SLOTS": "01"}, "--slots"),
    ({"PSI": "101"}, "--psi"), ({"WAIT_SECONDS": "0"}, "--wait-seconds"),
    ({"DIR": ""}, "absolute"), ({"DIR": "relative"}, "absolute"), ({"DIR": "/"}, "unsafe"),
])
def test_invalid_admission_settings_stop_before_launch(tmp_path, override, error):
    result = launch(tmp_path, **{"SLOTS": "1", "DIR": str(tmp_path), **override})
    assert result.returncode != 0 and "GG_TRANSCRIPTOME_GETFASTQ_IO" in result.stderr
    assert error in result.stderr
    assert "bind=" not in result.stdout and not (tmp_path / POOL).exists()


@pytest.fixture
def stage(tmp_path):
    # A child of the executable can observe its parent's POSIX record lock.
    (tmp_path / "probe.py").write_text('''
import fcntl, json, os, sys
from pathlib import Path
policy = Path(os.environ["getfastq_io_dir"]) / "slots.v1"
locked = False
if policy.exists():
    with policy.open("r+b") as handle:
        try:
            fcntl.lockf(handle, fcntl.LOCK_EX | fcntl.LOCK_NB, 1, 1)
        except BlockingIOError:
            locked = True
with open("trace", "a") as trace:
    print(json.dumps([locked, *sys.argv[1:]]), file=trace)
''')
    program = tmp_path / "amalgkit"
    program.write_text(r'''#!/bin/bash
set -eu
python probe.py "$@"
if [[ -n "$failure" && ! -e retried ]]; then
  touch retried
  echo "ERROR: $failure"
  exit 1
fi
echo reads > scratch/getfastq/SRR1.amalgkit.fastq.gz
''')
    program.chmod(0o755)
    (tmp_path / "scratch").mkdir()
    (tmp_path / PUBLISHED).parent.mkdir(parents=True)
    (tmp_path / POOL).mkdir(mode=0o700)
    (tmp_path / "trace").touch()
    (tmp_path / "meta data.tsv").write_text("run\nSRR1\n")
    core = CORE.read_text()
    block = core[core.index("quant_species_output_dir="):core.index("task='De novo transcriptome assembly'")]
    setup = r'''
set -euo pipefail
gg_support_dir=$1/support
source "$gg_support_dir/gg_util.sh"
GG_CORE_SOURCE_ONLY=1 source "$1/core/gg_transcriptome_generation_core.sh"
gg_workspace_dir=$PWD gg_workspace_output_dir=$PWD gg_workspace_downloads_dir=$PWD
dir_tmp=$PWD/scratch
dir_amalgkit_download_dir=$PWD/downloads dir_amalgkit_download_lock_dir=$PWD/locks
dir_amalgkit_quant=$PWD/quant dir_mmseqs2_db=$PWD/db GG_TASK_CPUS=2
file_amalgkit_metadata="$PWD/meta data.tsv"
file_amalgkit_getfastq_legacy_safely_removed_flag=${dir_amalgkit_getfastq_sp}_safely_removed.txt
transcriptome_provenance_dir=$PWD sp_ub=Plant_one
amalgkit_rrna_filter_jobs=1 amalgkit_rrna_filter_chunk_spots=5000000 amalgkit_rrna_filter_memory_limit=32G
amalgkit_ncbi_metadata_max_concurrency=20 amalgkit_ncbi_download_max_concurrency=20
amalgkit_aws_download_max_concurrency=20 amalgkit_gcp_download_max_concurrency=20
amalgkit_contam_filter=no contamination_removal_rank_for_amalgkit=domain amalgkit_read_source_format=auto
run_amalgkit_quant=$quantification_only run_amalgkit_getfastq=1 run_amalgkit_merge=0
gg_artifact_prepare_stage() { getfastq_needs_update=$run_amalgkit_getfastq; }
gg_artifact_record() { python probe.py record "$@"; }
getfastq_cache_is_reusable() { [[ -f verified ]]; }
select_transcriptome_quant_reference() { :; }
prepare_transcriptome_quantification() { quant_needs_update=0; }
require_amalgkit_supported_options() { python probe.py "$1-help"; }
amalgkit() { python probe.py direct; command amalgkit "$@"; }
bind_amalgkit_getfastq_completion_manifest() { python probe.py bind; }
validate_amalgkit_getfastq_completion_manifest_index() { :; }
mark_amalgkit_getfastq_content_validated() { python probe.py publish; }
'''
    def run(after_getfastq="", **values):
        env = dict(os.environ, PATH=f"{tmp_path}:{os.environ['PATH']}", getfastq_io_dir=str(tmp_path / POOL),
                   dir_amalgkit_getfastq_sp=str(tmp_path / PUBLISHED),
                   getfastq_io_slots="1", getfastq_io_wait_seconds="1", getfastq_io_psi="0",
                   getfastq_cache_enabled="0", quantification_only="0", failure="", amalgkit_rrna_filter="no")
        env.update(values)
        result = subprocess.run(["bash", "-s", "--", WORKFLOW], input=setup + block + after_getfastq, cwd=tmp_path,
                                env=env, capture_output=True, text=True)
        trace = [json.loads(line) for line in (tmp_path / "trace").read_text().splitlines()]
        return result, trace
    return run


@pytest.mark.parametrize("failure,retry", [
    ("getfastq failed for 1/1 SRA runs. SRR1: Original FASTQ download failed for SRR1.", "retry_download"),
    ("filter failed", "retry_rrna_filter_no"),
])
def test_retries_reacquire_only_for_each_command(tmp_path, stage, failure, retry):
    result, trace = stage(failure=failure, amalgkit_rrna_filter="yes",
                          quantification_only="1" if retry == "retry_download" else "0")
    assert result.returncode == 0, result.stderr + result.stdout
    assert [event for locked, event, *_ in trace if locked] == ["getfastq", "getfastq"]
    assert [row[1] for row in trace][-3:] == ["bind", "publish", "record"]
    commands = [row[1:] for row in trace if row[1] == "getfastq"]
    first, second = commands
    assert first[first.index("--metadata") + 1] == str(tmp_path / "meta data.tsv")
    assert first[first.index("--rrna_filter") + 1] == "yes"
    if retry == "retry_rrna_filter_no":
        first[first.index("--rrna_filter") + 1] = "no"
    assert second == first
    for label in ("initial", retry):
        assert "acquired slot 1/1" in (tmp_path / f"scratch/amalgkit_getfastq.{label}.log").read_text()
    assert "getfastq_io" not in str(trace[-1])


def test_disabled_command_ignores_pool(tmp_path, stage):
    result, trace = stage(getfastq_io_slots="0")
    assert result.returncode == 0, result.stderr
    assert [False, "direct"] in trace
    assert [row[:2] for row in trace if row[1] == "getfastq"] == [[False, "getfastq"]]
    assert not (tmp_path / POOL / "slots.v1").exists()


@pytest.mark.parametrize("quant", ["0", "1"])
def test_validated_cache_or_quantification_reuse_needs_no_admission(tmp_path, stage, quant):
    (tmp_path / "verified").touch()
    (tmp_path / "Plant_one.quant.json").write_text("verified")
    (tmp_path / PUBLISHED).mkdir()
    prior = tmp_path / PUBLISHED / "getfastq_completion.json"
    prior.write_text("existing")
    result, trace = stage(quantification_only=quant, getfastq_cache_enabled="0" if quant == "1" else "1")
    assert result.returncode == 0, result.stderr
    assert "Skipped: amalgkit getfastq" in result.stdout
    assert all(row[1] == "record" for row in trace)
    assert not (tmp_path / POOL / "slots.v1").exists()
    assert prior.read_text() == "existing"


def test_publication_retires_legacy_marker_before_downstream_failure(tmp_path, stage, monkeypatch, capsys):
    (tmp_path / LEGACY).write_text("old")
    result, trace = stage(after_getfastq="python probe.py assembly\nexit 42\n")
    assert result.returncode == 42, result.stderr + result.stdout
    assert trace[-1] == [False, "assembly"]
    assert (tmp_path / PUBLISHED / "SRR1.amalgkit.fastq.gz").read_text() == "reads\n"
    assert not (tmp_path / LEGACY).exists()
    # The summary reads the species directory directly. Any remaining legacy
    # filename would require the external taxonomic label parser.
    monkeypatch.setitem(sys.modules, "species_labeling", SimpleNamespace(extract_species_label=pytest.fail))
    summary = WORKFLOW / "support/transcriptome_assembly_output_summary.py"
    monkeypatch.setattr(sys, "argv", [str(summary), "--dir_transcriptome_assembly", str(tmp_path / "output"),
                                     "--mode", "auto", "--out", str(tmp_path / "summary.tsv")])
    runpy.run_path(str(summary), run_name="__main__")
    assert "Incomplete job IDs (based on amalgkit_getfastq/<species>/*.safely_removed): 1" in capsys.readouterr().out


def test_timeout_starts_no_command_and_publishes_nothing(tmp_path, stage):
    (tmp_path / LEGACY).write_text("keep")
    policy = tmp_path / POOL / "slots.v1"
    policy.write_bytes(b"001")
    policy.chmod(0o600)
    with policy.open("r+b") as handle:
        fcntl.lockf(handle, fcntl.LOCK_EX, 1, 1)
        result, trace = stage()
    assert result.returncode != 0 and "timed out" in result.stdout
    assert all(row[1] == "getfastq-help" for row in trace)
    assert not list((tmp_path / PUBLISHED).iterdir())
    assert (tmp_path / LEGACY).read_text() == "keep"


@pytest.mark.parametrize("directory,cache", [(PUBLISHED, "0"), ("scratch/getfastq", "0"), (PUBLISHED, "1")])
def test_rebuild_refuses_nonempty_recovery_before_mutation(tmp_path, stage, directory, cache):
    root = tmp_path / directory
    root.mkdir()
    expected = {"getfastq_completion.json": "old", ".hidden": "proof", "run.safely_removed": "marker",
                "run.amalgkit.fastq.gz": "published bytes"}
    for name, content in expected.items():
        (root / name).write_text(content)
    (tmp_path / LEGACY).write_text("keep")
    result, trace = stage(getfastq_cache_enabled=cache)
    assert result.returncode != 0 and "fresh staging" in result.stderr
    assert all(row[1] == "getfastq-help" for row in trace)
    assert {p.name: p.read_text() for p in root.iterdir()} == expected
    assert (tmp_path / LEGACY).read_text() == "keep"


@pytest.mark.parametrize("busy", [True, False])
def test_nig_copy_and_acquisition_share_one_slot(tmp_path, stage, busy):
    dra = tmp_path / "local dra"
    archive = dra / "sra/ByExp/sra/DRX/DRX123/DRX123456/DRR123456/DRR123456.sra"
    archive.parent.mkdir(parents=True)
    archive.write_bytes(b"full SRA")
    (tmp_path / "meta data.tsv").write_text("run\texperiment\nDRR123456\tDRX123456\n")
    policy = tmp_path / POOL / "slots.v1"
    policy.write_bytes(b"001")
    policy.chmod(0o600)
    with policy.open("r+b") as handle:
        if busy:
            fcntl.lockf(handle, fcntl.LOCK_EX, 1, 1)
        result, trace = stage(gg_nig_dra_root=str(dra))
    copied = "DRR123456/DRR123456.sra"
    assert archive.read_bytes() == b"full SRA"
    if busy:
        assert result.returncode != 0 and "timed out" in result.stdout
        assert not (tmp_path / "scratch/getfastq" / copied).exists()
        assert all(row[1] != "getfastq" for row in trace)
    else:
        assert result.returncode == 0, result.stderr + result.stdout
        log = (tmp_path / "scratch/amalgkit_getfastq.initial.log").read_text()
        assert log.index("acquired slot 1/1") < log.index("hits=1")
        assert [row[0] for row in trace if row[1] == "getfastq"] == [True]
        staged = tmp_path / PUBLISHED / copied
        assert staged.read_bytes() == archive.read_bytes() and not staged.samefile(archive)
