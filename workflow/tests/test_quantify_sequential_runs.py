"""Offline CLI exercise with a mock replacing only the native child entrypoint."""

import csv
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest
from sequential_run_fixtures import (
    CONTAINER_VIEW,
    HEADER,
    OUTPUT,
    ROWS,
    RUNS,
    SPECIES,
    SUPPORT,
    expand,
    publish_view,
    quantify,
    sha,
)


@pytest.fixture(scope="session")
def native_python():
    # The CLI can run on macOS system Python 3.9. The mocked container also
    # executes fastq_proof and task_tmp, which need Python 3.10 or newer.
    if sys.version_info >= (3, 10):
        return sys.executable
    candidates = [shutil.which("python"), shutil.which("python3")]
    candidates.extend(Path(os.environ[key]) / "bin/python" for key in ("VIRTUAL_ENV", "CONDA_PREFIX") if os.environ.get(key))
    if sys.platform == "darwin":
        # A non-login shell may have only /usr/bin/python3 on PATH.
        candidates.extend([Path("/opt/homebrew/bin/python3"), Path.home() / f"miniforge3-{os.uname().machine}/bin/python",
                           Path.home() / "miniforge3/bin/python"])
    for candidate in filter(None, candidates):
        try:
            probe = subprocess.run([candidate, "-I", "-B", "-c", "import sys; sys.exit(sys.version_info < (3, 10))"])
        except OSError:  # Missing or built for a different CPU.
            continue
        if probe.returncode == 0:
            return str(candidate)
    pytest.fail("Activate Python 3.10+ for native getfastq proof and task scratch tests")


@pytest.fixture
def launch(tmp_path, native_python):
    tmp_path = tmp_path.resolve()
    workflow = tmp_path / "workflow"
    (workflow / "support").mkdir(parents=True)
    script = workflow / "support/quantify_sequential_runs.py"
    shutil.copyfile(SUPPORT / script.name, script)
    shutil.copyfile(SUPPORT / "gg_tmp_storage.sh", script.parent / "gg_tmp_storage.sh")
    child = Path(__file__).resolve().with_name("sequential_run_fixtures.py")
    (workflow / "gg_transcriptome_generation_entrypoint.sh").write_text(
        f"exec {shlex.quote(native_python)} -B {shlex.quote(str(child))}\n"
    )
    metadata = tmp_path / "workspace/input/amalgkit_metadata/Plant_one_metadata.tsv"
    metadata.parent.mkdir(parents=True)
    metadata.write_text(HEADER + "".join(ROWS))
    inputs = publish_view(tmp_path / "effective")
    root = tmp_path / "generation"
    (tmp_path / "pool").mkdir()
    env = dict(os.environ, PYTHONPATH=str(SUPPORT), PYTHONDONTWRITEBYTECODE="1", GG_COMMON_TMP_ROOT="workspace",
               TMPDIR=str(tmp_path / "outside"),
               GG_CONTENT_DIGEST_CACHE=str(tmp_path / "outside/cache.sqlite"),
               GG_TRANSCRIPTOME_GETFASTQ_IO_SLOTS="2", GG_TRANSCRIPTOME_GETFASTQ_IO_DIR=str(tmp_path / "pool"),
               GG_TRANSCRIPTOME_GETFASTQ_IO_PSI="12", GG_TRANSCRIPTOME_GETFASTQ_IO_WAIT_SECONDS="34")
    for name in ("gg_workspace_dir", "GG_COMMON_DOWNLOADS_ROOT", "GG_ARRAY_TASK_ID", "GG_TRANSCRIPTOME_GETFASTQ_CACHE_DIR",
                 "GG_TRANSCRIPTOME_METADATA_INPUT_SUBDIR", "APPTAINERENV_gg_workspace_dir", "SINGULARITY_BINDPATH",
                 "GG_CONTAINER_BIND_MOUNTS", "GG_CONTAINER_PROJECT_ROOT_BIND", "gg_support_dir", "BASH_ENV", "GG_TMP_TASK_ROOT",
                 "GG_COMMON_REPRESENTATIVE_INPUTS", "TMP", "TEMP", "GG_TMP_MOUNT", "APPTAINERENV_TMPDIR",
                 "GG_TRANSCRIPTOME_AMALGKIT_QUANT_STORAGE", "GG_TRANSCRIPTOME_AMALGKIT_USE_PREFETCHED_READS"):
        env[name] = str(tmp_path / "outside")

    def invoke(fault="", budget=True, manifest=inputs, output=root, source=metadata, merged=None, reuse=None, **settings):
        (workflow / "fault").write_text(json.dumps([fault, merged or {}]))
        cmd = [sys.executable, script, "--metadata", source, "--representative-inputs", manifest, "--output-root", output]
        if reuse:
            cmd.extend(["--reuse-from", reuse])
        if budget:
            cmd.append("--independent-run-budget")
        return subprocess.run(cmd, cwd=tmp_path, env={**env, **settings}, capture_output=True, text=True, timeout=60)

    return invoke, root, metadata, inputs


def index(root):
    with (root / "completed.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_verified_reuse_without_read_acquisition(launch):
    invoke, root, _, _ = launch
    initial = invoke()
    assert not initial.returncode, initial.stderr
    second = root.with_name("second")
    result = invoke(output=second, reuse=root)
    assert not result.returncode, result.stderr
    assert result.stdout.count("Reused verified Run") == len(RUNS)
    assert index(root) == index(second)
    assert (root.parent / "calls").read_text().splitlines() == list(RUNS)
    original = root / RUNS[0] / OUTPUT / "amalgkit_quant" / SPECIES / RUNS[0] / f"{RUNS[0]}_abundance.tsv"
    duplicate = second / original.relative_to(root)
    assert original.read_bytes() == duplicate.read_bytes() and not original.samefile(duplicate)
    original.write_text("broken")
    assert invoke(output=root.with_name("third"), reuse=root).returncode
    assert (root.parent / "calls").read_text().splitlines() == list(RUNS)


def test_peak_generated_reads(launch):
    invoke, root, metadata, inputs = launch
    original = {path: path.read_bytes() for path in [metadata, inputs, inputs.parent / "species_transcript/Plant_one.fa"]}
    with tempfile.TemporaryDirectory(dir=root.parent) as cohort:
        baseline = {run: expand(Path(cohort) / run, run) for run in RUNS}
        peak = sum(path.stat().st_size for path in Path(cohort).rglob("*.fastq.gz"))
        expected = {run: quantify(files) for run, files in baseline.items()}
    result = invoke()
    assert result.returncode == 0, result.stderr
    peaks = [int(line.split()[1]) for line in result.stdout.splitlines() if line.startswith("peak ")]
    assert len(peaks) == len(RUNS) and max(peaks) * len(RUNS) == peak > 0
    assert (root.parent / "calls").read_text().splitlines() == list(RUNS)
    assert index(root) == [dict(run=r, workspace=r, output=f"{r}/{OUTPUT}") for r in RUNS]
    for run in RUNS:
        for stage in ("amalgkit_getfastq", "amalgkit_quant"):
            assert (root / run / OUTPUT / stage / ".gg_publish_lock_stripes-v1").is_dir()
        abundance = root / run / OUTPUT / "amalgkit_quant" / SPECIES / run / f"{run}_abundance.tsv"
        assert abundance.read_text() == expected[run]
    assert not list(root.rglob("*.fastq.gz"))
    assert all(path.read_bytes() == data for path, data in original.items())
    assert not (root.parent / "outside").exists()
    print(f"peak generated FASTQ bytes across {len(RUNS)} equal Runs: cohort={peak}, sequential={max(peaks)}")


@pytest.mark.parametrize("kind", ["transcriptome_assembly", "genome_annotation"])
def test_paired_sequence_view(launch, kind):
    invoke, root, metadata, _ = launch
    metadata.write_text(HEADER.rstrip() + "\tAWS_Link\ttaxid\tlib_source\tlib_strategy\tread_count_status\n"
                        + ROWS[0].rstrip().replace("single", "paired")
                        + "\ts3://sra-pub-run-odp/sra/SRR3/SRR3\t1\tTRANSCRIPTOMIC\tRNA-Seq\treported\n")
    result = invoke("offline", manifest=publish_view(root.parent / "mixed/sequence", kind=kind),
                    GG_CONTAINER_RUNTIME="docker", GG_DOCKER_OFFLINE="1")
    assert result.returncode == 0, result.stderr
    assert len(index(root)) == 1 and len(list(root.rglob("*.safely_removed"))) == 2
    assert (root / RUNS[0] / "input/amalgkit_metadata" / metadata.name).read_bytes() == metadata.read_bytes()


def test_no_digest_cache_even_on_argument_error(launch):
    invoke, root, _, _ = launch
    outside = root.parent / "outside"
    result = invoke(budget=False)
    assert result.returncode != 0 and "--independent-run-budget" in result.stderr
    assert not outside.exists() and not root.exists()


def test_receipted_reference_requires_gene_before_first_run(launch):
    invoke, root, _, inputs = launch
    publish_view(inputs.parent, gene="")
    result = invoke()
    assert result.returncode != 0 and "representative gene" in result.stderr
    assert not root.exists()


def test_container_workspace_is_never_rebound_to_a_foreign_publication(launch):
    invoke, root, _, inputs = launch
    publish_view(inputs.parent, location=CONTAINER_VIEW)
    before = {p: sha(p) for p in inputs.parent.rglob("*") if p.is_file()}
    result = invoke(GG_CONTAINER_RUNTIME="docker", GG_DOCKER_OFFLINE="1")
    assert result.returncode != 0 and "/workspace belongs to the new Run" in result.stderr
    assert not root.exists() and all(sha(p) == value for p, value in before.items())


@pytest.mark.parametrize("column", ["cds", "transcript", "representative_map"])
def test_receipted_path_alias_fails_before_launch(launch, column):
    invoke, root, _, inputs = launch
    with inputs.open(newline="") as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    row[column] = row[column].replace(str(inputs.parent), str(inputs.parent) + "/../effective")
    with inputs.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows([row.keys(), row.values()])
    receipt = inputs.parent / "receipt.json"
    publication = json.loads(receipt.read_bytes())
    publication["files"]["inputs.tsv"] = sha(inputs)
    receipt.write_text(json.dumps(publication))
    assert invoke().returncode != 0 and not root.exists()


@pytest.mark.parametrize("name", ["species_cds/Plant_one.fa", "representative_map.tsv", "receipt.json"])
def test_redirected_reference_member_is_never_accepted(launch, name):
    invoke, root, _, inputs = launch
    member = inputs.parent / name
    outside = member.rename(root.parent / member.name)
    member.symlink_to(outside)
    assert invoke().returncode != 0 and not root.exists()


@pytest.mark.parametrize("mode", ["external", "env", "auto"])
def test_separate_scratch_uses_native_selection(launch, mode):
    invoke, root, metadata, _ = launch
    metadata.write_text(HEADER + ROWS[0])
    scratch = root.parent / "scratch"
    unrelated = scratch / f"genegalleon-{os.getuid()}" / "unrelated" / "reads.fastq.gz"
    unrelated.parent.mkdir(parents=True, mode=0o700)
    unrelated.parent.parent.chmod(0o700)
    unrelated.write_bytes(b"unrelated")
    settings = {
        "external": dict(GG_COMMON_TMP_ROOT=str(scratch)),
        "env": dict(GG_COMMON_TMP_ROOT="env", TMPDIR=str(scratch)),
        "auto": dict(GG_COMMON_TMP_ROOT="auto", GG_SITE_PROFILE="local"),
    }[mode]
    result = invoke(mode, **settings)
    assert result.returncode == 0, result.stderr
    assert len(index(root)) == 1
    assert unrelated.read_bytes() == b"unrelated"
    assert len(list(scratch.rglob("scope.lock"))) == int(mode != "auto")


@pytest.mark.parametrize("tree", ["metadata", "reference"])
def test_nig_auto_rejects_writable_alias_before_bootstrap(launch, tree):
    invoke, root, metadata, inputs = launch
    data1 = metadata.parent.parent.parent if tree == "metadata" else inputs.parent
    # Use the real site selection and path resolution with a synthetic
    # qualified node-local filesystem in place of the host /data1 mount.
    helper = root.parent / "workflow/support/gg_tmp_storage.sh"
    helper.write_text(helper.read_text().replace("requested=/data1", f"requested={shlex.quote(str(data1))}")
                      + '\ngg_tmp_validate_nig_data1() { [[ "$1" == /data1 ]]; }\n')
    result = invoke(GG_COMMON_TMP_ROOT="auto", GG_SITE_PROFILE="nig")
    assert result.returncode != 0 and "input trees" in result.stderr
    assert not root.exists()


def test_nig_auto_requalifies_mount_before_second_run(launch):
    invoke, root, _, _ = launch
    scratch = root.parent / "scratch"
    scratch.mkdir()
    helper = root.parent / "workflow/support/gg_tmp_storage.sh"
    helper.write_text(helper.read_text().replace("requested=/data1", f"requested={shlex.quote(str(scratch))}")
                      + '\ngg_tmp_validate_nig_data1() {\n'
                      + f'  [[ ! -f {shlex.quote(str(root.parent / "calls"))} ]] || '
                      + '{ echo "lost scratch mount" >&2; return 1; }\n}\n')
    result = invoke("nig", GG_COMMON_TMP_ROOT="auto", GG_SITE_PROFILE="nig")
    assert result.returncode != 0 and "lost scratch mount" in result.stderr, result.stderr
    assert (root.parent / "calls").read_text().splitlines() == [RUNS[0]]
    assert [item["run"] for item in index(root)] == [RUNS[0]]
    assert not (root / RUNS[1]).exists() and list(scratch.rglob("scope.lock"))


def test_auto_scratch_cannot_switch_to_another_valid_root(launch):
    invoke, root, _, _ = launch
    scratch = root.parent / "scratch"
    scratch.mkdir()
    helper = root.parent / "workflow/support/gg_tmp_storage.sh"
    helper.write_text(helper.read_text().replace("requested=/data1", f"requested={shlex.quote(str(scratch))}")
                      + '\ngg_tmp_validate_nig_data1() { return 0; }\n'
                      + f'gg_tmp_is_nig() {{ [[ ! -f {shlex.quote(str(root.parent / "calls"))} ]]; }}\n')
    result = invoke("nig", GG_COMMON_TMP_ROOT="auto", GG_SITE_PROFILE="nig")
    assert result.returncode != 0 and "scratch selection changed" in result.stderr, result.stderr
    assert (root.parent / "calls").read_text().splitlines() == [RUNS[0]]
    assert [item["run"] for item in index(root)] == [RUNS[0]]
    assert not (root / RUNS[1]).exists()


@pytest.mark.parametrize("key", [
    "GG_TASK_CPUS", "GG_MEM_PER_CPU_GB", "GG_MEM_TOTAL_GB", "NSLOTS",
    "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_CPU", "SLURM_MEM_PER_NODE",
])
def test_no_scheduler_arithmetic_before_generation(launch, key):
    invoke, root, _, _ = launch
    settings = {"GG_TASK_CPUS": "8", "GG_MEM_PER_CPU_GB": "3"}
    settings[key] = "gg_workspace_dir=2"
    result = invoke(**settings)
    assert result.returncode != 0 and key in result.stderr
    assert not root.exists() and not (root.parent / "2").exists()


@pytest.mark.parametrize(("key", "value"), [
    ("GG_TASK_CPUS", "08"), ("GG_MEM_PER_CPU_GB", "3.0"), ("GG_MEM_TOTAL_GB", "0"),
    ("GG_CONTAINER_RUNTIME", "unknown"), ("GG_DOCKER_OFFLINE", "yes"), ("GG_COMMON_TMP_ROOT", "age:bad"),
    ("GG_TRANSCRIPTOME_GETFASTQ_IO_SLOTS", "1+1"), ("GG_TRANSCRIPTOME_GETFASTQ_IO_PSI", "101"),
    ("GG_TRANSCRIPTOME_GETFASTQ_IO_WAIT_SECONDS", "0"),
])
def test_unsupported_settings_refused_before_generation(launch, key, value):
    invoke, root, _, _ = launch
    assert invoke(**{key: value}).returncode != 0
    assert not root.exists()


def test_decimal_resources_normalized_metadata_and_unrelated_same_size_file(launch):
    invoke, root, _, _ = launch
    result = invoke("resources", GG_TASK_CPUS="8", GG_MEM_PER_CPU_GB="3", GG_MEM_TOTAL_GB="24", NSLOTS="8",
                    SLURM_CPUS_PER_TASK="8", SLURM_MEM_PER_CPU="3072", SLURM_MEM_PER_NODE="24576")
    assert result.returncode == 0, result.stderr
    assert [row["run"] for row in index(root)] == list(RUNS)
    assert len(list(root.rglob("unrelated.tmp"))) == len(RUNS)


@pytest.mark.parametrize("key", ["GG_CONTAINER_DOCKER_IMAGE", "gg_container_image_path"])
def test_image_cannot_add_writable_mounts(launch, key):
    invoke, root, _, inputs = launch
    result = invoke(**{key: f"--volume={inputs.parent}:/workspace"})
    assert result.returncode != 0 and key in result.stderr
    assert not root.exists()


def test_reference_must_not_be_visible_through_script_mount(launch):
    invoke, root, _, _ = launch
    result = invoke(manifest=publish_view(root.parent / "workflow/effective"))
    assert result.returncode != 0 and "Workflow directory" in result.stderr
    assert not root.exists()


def test_existing_external_workspace_scratch_is_not_adopted(launch):
    invoke, root, _, _ = launch
    scratch = root.parent / "scratch"
    key = hashlib.sha256(str(root / RUNS[0]).encode()).hexdigest()[:24]
    previous = scratch / f"genegalleon-{os.getuid()}" / key / "previous.fastq"
    previous.parent.mkdir(parents=True)
    previous.write_bytes(b"previous")
    result = invoke("external", GG_COMMON_TMP_ROOT=str(scratch))
    assert result.returncode != 0 and "pre-existing task scratch" in result.stderr
    assert previous.read_bytes() == b"previous" and not (root.parent / "calls").exists()


@pytest.mark.parametrize("mode", ["scratch", "env", "age", "pool", "output"])
@pytest.mark.parametrize("tree", ["metadata", "input", "reference"])
def test_writable_locations_never_overlap_curated_inputs(launch, mode, tree):
    invoke, root, metadata, inputs = launch
    path = {"metadata": metadata.parent, "input": metadata.parent.parent, "reference": inputs.parent}[tree]
    location = str(path)
    settings = {
        "scratch": dict(GG_COMMON_TMP_ROOT=location),
        "env": dict(GG_COMMON_TMP_ROOT="env", TMPDIR=location),
        "age": dict(GG_COMMON_TMP_ROOT="age:1", TMPDIR=location),
        "pool": dict(GG_TRANSCRIPTOME_GETFASTQ_IO_DIR=location),
        "output": dict(output=path / "generation"),
    }

    def snapshot():
        return {p: (p.stat().st_mode, sha(p) if p.is_file() else None) for p in (path, *path.rglob("*"))}

    before = snapshot()
    result = invoke(**settings[mode])
    assert result.returncode != 0 and "input trees" in result.stderr
    assert not root.exists() and snapshot() == before


@pytest.mark.parametrize(("old", "new"), [
    ("ERR2", "../ERR2"), ("ERR2", "SRR3"), ("ERR2", "SRX1"), ("ERR2", "ERR2\tbad"), ("Plant one", "Plant two"),
    ("Plant_one", "../../escape"), ("Plant_one", "Other_species"), ("yes", "no"), ("yes", ""), ("no", "yes"),
    ("Illumina HiSeq", "PacBio"), ("Illumina HiSeq", "unknown"), ("single", "unknown"), ("\tno\t\"", "\tyes\t\""),
    ("sra", "private"), ("sra", "gsa"), ("2000", "-1"), ("2000", "0"), ("2000", "0.25"),
    ("400000", "invalid"), ("400000", "NaN"), ("400000", "40000000"), ("\t200\t", "\t-10\t"),
    ("2000\t400000", "-5\tinvalid"),
])
def test_all_rows_preflighted(launch, old, new):
    invoke, root, metadata, _ = launch
    metadata.write_text(HEADER + ROWS[0] + ROWS[1].replace(old, new))
    assert invoke().returncode != 0 and not root.exists()


@pytest.mark.parametrize(("source", "field"), [
    ("gsa", "gsa_selection_status"), ("sra", "gsa_selection_status"), ("sra", "read_count_status"),
])
def test_pending_counts_before_acquisition(launch, source, field):
    invoke, root, metadata, _ = launch
    metadata.write_text(HEADER.rstrip() + f"\t{field}\n" + ROWS[0].rstrip() + "\t\n"
                        + ROWS[1].rstrip().replace("sra", source) + "\tpending_input_counts\n")
    result = invoke()
    assert result.returncode != 0 and RUNS[1] in result.stderr
    assert not root.exists()


def test_eligibility_and_staging_use_same_snapshot(launch, monkeypatch):
    _, root, metadata, _ = launch
    monkeypatch.syspath_prepend(str(SUPPORT))
    monkeypatch.delenv("GG_CONTENT_DIGEST_CACHE", raising=False)
    import quantify_sequential_runs as driver

    metadata.write_text(HEADER + ROWS[0] + ROWS[1].replace("yes", ""))
    replacement = root.parent / "replacement.tsv"
    replacement.write_text(HEADER + ROWS[0] + ROWS[1])
    original = driver.table

    def replace_after_parse(path):
        yield from original(path)
        replacement.replace(metadata)

    monkeypatch.setattr(driver, "table", replace_after_parse)
    with pytest.raises(ValueError, match="eligible"):
        driver.read_metadata(metadata)
    assert not replacement.exists() and not root.exists()


def test_unsafe_inputs_or_implicit_sampling_never_launch(launch):
    invoke, root, metadata, inputs = launch
    assert invoke(budget=False).returncode != 0
    alias = root.parent / "redirect"
    alias.symlink_to(root.parent, target_is_directory=True)
    assert invoke(output=alias / root.name).returncode != 0
    assert invoke(source=alias / metadata.name).returncode != 0
    assert invoke(output=inputs.parent / "nested").returncode != 0
    assert invoke(GG_COMMON_TMP_ROOT=str(inputs.parent)).returncode != 0
    assert invoke(GG_TRANSCRIPTOME_GETFASTQ_IO_DIR=str(inputs.parent)).returncode != 0
    assert not (inputs.parent / "nested").exists()
    for text in (HEADER, HEADER.replace("note", "run") + ROWS[0],
                 HEADER.replace("note", "AWS_Link") + ROWS[0].replace('"leaf\t0"', "s3://sra-pub-run-odp/sra/SRR9/SRR9"),
                 HEADER.replace("note", "taxid") + ROWS[0].replace('"leaf\t0"', "1") + ROWS[1].replace('"leaf\t1"', "2"),
                 HEADER.replace("note", "read1_path") + ROWS[0].replace('"leaf\t0"', "/curated/read.fastq")):
        metadata.write_text(text)
        assert invoke().returncode != 0
    metadata.write_text(HEADER + ROWS[0])
    transcript = inputs.parent / "species_transcript/Plant_one.fa"
    saved = transcript.rename(root.parent / "other.fa")
    transcript.symlink_to(saved)
    assert invoke().returncode != 0
    assert not root.exists()


def test_never_adopt_existing_empty_or_symlinked_root(launch):
    invoke, root, _, _ = launch
    root.mkdir()
    assert invoke().returncode != 0 and not list(root.iterdir())
    alias = root.parent / "alias"
    alias.symlink_to(root, target_is_directory=True)
    assert invoke(output=alias).returncode != 0 and not list(root.iterdir())
