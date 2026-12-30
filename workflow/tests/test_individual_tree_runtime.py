"""Exercise tree checkpoints and concatenation with the container's sequence tools."""
import gzip
import hashlib
import os
import shutil
import subprocess
from pathlib import Path

import pytest

WORKFLOW_DIR = Path(__file__).resolve().parents[1]
CORE_PATH = WORKFLOW_DIR / "core" / "gg_genome_evolution_core.sh"
BASH_FOR_TESTS = shutil.which("bash") or "/bin/bash"


@pytest.mark.parametrize("kind", ["pep", "dna"])
def test_individual_tree_interruption_preserves_previous_output_and_reuses_verified_results(tmp_path, kind):
    core = CORE_PATH.read_text()
    functions = core[core.index("species_tree_materialize_directory() {"):
                     core.index("species_tree_materialize_managed_directories_for_files_mode() {")]
    functions += core[core.index("remove_iqtree_scratch() {"):core.index("optimize_astral_tree_branch_lengths() {")]
    functions += core[core.index("species_tree_prepare_individual() {"):core.index("species_tree_check_directory() {")]
    label = "protein" if kind == "pep" else "DNA"
    start = core.index(f'task="IQ-TREE for individual single-copy {label} trees"')
    stage = core[start:core.index('task="ASTRAL', start)]
    inputs = tmp_path / "single_copy_trimal"
    inputs.mkdir()
    for name in ("a", "b", "c", "d", "fail", "short"):
        with gzip.open(inputs / f"{name}.trimal.fa.gz", "wt") as stream:
            for i in range(2 if name == "short" else 4):
                stream.write(f">s{i}\nACGTACGT\n")
    previous = tmp_path / f"single_copy_iqtree_{kind}"
    archive = previous.with_suffix(".zip")
    previous.mkdir()
    (previous / "previous.nwk").write_text("complete\n")
    if kind == "dna":
        from workflow.support.species_tree_output_store import pack_directory

        pack_directory(tmp_path, previous.name)
        archive_digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    tool = tmp_path / "iqtree"
    tool.write_text('''#!/bin/bash
set -eu
while [[ $# -gt 0 ]]; do
  if [[ "$1" == -s ]]; then alignment=$2; fi
  if [[ "$1" == --prefix ]]; then name=$2; break; fi
  shift
done
[[ "$alignment" == "$TEST_ROOT"/.individual-*/[0-9a-f]*.fa.gz ]]
cmp "$alignment" "$TEST_ROOT/single_copy_trimal/${name#tmp.}.trimal.fa.gz"
echo "$name" >> "$TEST_ROOT/calls"
if [[ "$name" == tmp.fail && "$FAIL" == 1 ]]; then exit 11; fi
printf '(A,B,C);\\n' > "$name.treefile"
''')
    tool.chmod(0o755)
    script = '''set -euo pipefail
gg_support_dir=$1
source "$gg_support_dir/gg_util.sh"
dir_species_tree=$PWD
dir_tmp=$PWD
dir_single_copy_trimal="$PWD/single_copy_trimal"
dir_single_copy_iqtree_pep="$PWD/single_copy_iqtree_pep"
dir_single_copy_iqtree_dna="$PWD/single_copy_iqtree_dna"
genome_evolution_provenance_dir="$PWD/audit"
input_sequence_mode=$TEST_MODE
genetic_code=1
protein_model=$MODEL
nucleotide_model=$MODEL
GG_GENOME_PARALLEL_JOBS=2
iqtree_parallel_mem_args=(-mem 1G)
run_individual_iqtree_pep=1
run_individual_iqtree_dna=1
single_copy_trimal_glob='*.trimal.fa.gz'
gg_artifact_contract_init() { :; }
gg_artifact_prepare_stage() { printf -v "$1" "%s" 1; }
gg_artifact_record() { echo published >> "$TEST_ROOT/publications"; }
species_tree_check_directory() { :; }
''' + functions + stage

    def execute(fail=True, model="A", policy="stop", empty_locus=False):
        calls = tmp_path / "calls"
        calls.unlink(missing_ok=True)
        env = {**os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}", "TEST_ROOT": str(tmp_path),
               "TEST_MODE": "protein" if kind == "pep" else "cds",
               "FAIL": str(int(fail)), "MODEL": model, "artifact_stale_policy": policy,
               "artifact_legacy_policy": "adopt", "gg_debug_mode": "0"}
        proc = subprocess.run([BASH_FOR_TESTS, "-c", script, "stage", str(WORKFLOW_DIR / "support")],
                              cwd=tmp_path, text=True, capture_output=True, timeout=40, env=env)
        if fail or empty_locus:
            assert proc.returncode != 0, proc.stdout
            if empty_locus:
                assert "Empty alignment: empty.trimal.fa.gz" in proc.stderr
            assert not (tmp_path / "publications").exists()
            if kind == "pep":
                assert (previous / "previous.nwk").read_text() == "complete\n"
            else:
                assert not previous.exists()
                assert hashlib.sha256(archive.read_bytes()).hexdigest() == archive_digest
        else:
            assert proc.returncode == 0, proc.stdout + proc.stderr
        assert calls.exists(), proc.stdout + proc.stderr
        return sorted(calls.read_text().splitlines())

    all_jobs = ["tmp.a", "tmp.b", "tmp.c", "tmp.d", "tmp.fail"]
    assert execute() == all_jobs
    assert execute() == ["tmp.fail"]
    records = tmp_path / f".gg-individual-{kind}-v1" / "records"
    record = next(records.glob("*/*"))
    record.write_bytes(record.read_bytes()[:-1] + b"!")
    assert len(execute()) == 2
    original = inputs / "a.trimal.fa.gz"
    stamp = original.stat()
    with gzip.open(original, "wt") as stream:
        stream.write(">s1\nACTG\n>s2\nAGGG\n>s3\nATTT\n")
    os.utime(original, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    assert execute() == ["tmp.a", "tmp.fail"]
    assert execute(model="B") == all_jobs
    tool.write_text(tool.read_text() + "# different executable\n")
    assert execute(model="B") == all_jobs
    assert execute(model="B", policy="rebuild") == all_jobs
    # A zero-byte gzip must stop publication even when every other locus
    # succeeds. The genuine two-sequence alignment remains a normal skip.
    empty = inputs / "empty.trimal.fa.gz"
    empty.write_bytes(b"")
    assert execute(fail=False, model="C", empty_locus=True) == all_jobs
    assert empty.read_bytes() == b""
    empty.unlink()
    assert execute(fail=False, model="B") == ["tmp.fail"]
    assert (tmp_path / "publications").read_text() == "published\n"
    assert not archive.exists()
    assert sorted(p.name for p in previous.iterdir()) == [f"{n}.{kind}.nwk" for n in ("a", "b", "c", "d", "fail")]
    assert not records.exists()


@pytest.mark.parametrize("mode,strict,cpus", [("protein", 0, 4), ("protein", 1, 1), ("cds", 0, 3), ("cds", 1, 2)])
@pytest.mark.parametrize("count", [1, 2])
def test_single_copy_concatenation_keeps_sorted_sequences_and_thread_budget(tmp_path, mode, strict, cpus, count):
    core = CORE_PATH.read_text()
    start = core.index("  concat_threads=$(")
    block = core[start:core.index('  gg_artifact_record "${concat_alignment_provenance_args', start)]
    for i, seq in enumerate(("GCT", "GGT")):
        with gzip.open(tmp_path / f"{i}.gz", "wt") as stream:
            stream.write(f">b\n{seq}\n>a\n{seq}\n")
    script = '''set -euo pipefail
input_sequence_mode=$1
strictly_single_copy_only=$2
GG_TASK_CPUS=$3
genetic_code=1
trimal_files=(0.gz)
if [[ $4 == 2 ]]; then trimal_files+=(1.gz); fi
file_concat_cds=cds.fa.gz
file_concat_pep=pep.fa.gz
mv_out() { mv -- "$1" "$2"; }
''' + block + '\nprintf "%s %s\\n" "$concat_threads" "$sort_threads"\n'
    proc = subprocess.run([BASH_FOR_TESTS, "-c", script, "concat", mode, str(strict), str(cpus), str(count)],
                          cwd=tmp_path, capture_output=True, text=True, timeout=30)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert proc.stdout.strip().splitlines()[-1] == f"{(cpus + 1) // 2} {max(1, cpus // 2)}"
    dna = "GCTGGT"[:3 * count]
    expected = dna if mode == "protein" else "AG"[:count]
    with gzip.open(tmp_path / "pep.fa.gz", "rt") as stream:
        assert stream.read() == f">a\n{expected}\n>b\n{expected}\n"
    if mode == "cds":
        with gzip.open(tmp_path / "cds.fa.gz", "rt") as stream:
            assert stream.read() == f">a\n{dna}\n>b\n{dna}\n"


def test_individual_tree_inventory_rejects_changed_inputs_and_collisions(tmp_path):
    from types import SimpleNamespace

    from workflow.support import individual_tree_checkpoints as checkpoints

    inputs = tmp_path / "inputs"
    inputs.mkdir()
    source = inputs / "sample.trimal.fa.gz"
    source.write_bytes(b"original")
    attempt, cache = tmp_path / "attempt", tmp_path / "cache"
    attempt.mkdir()
    cache.mkdir()
    options = SimpleNamespace(inputs=inputs, pattern="*.trimal.fa.gz", workers=2, kind="pep",
                              attempt=attempt, cache=cache, core=CORE_PATH, parameters=["LG"], rebuild=False)
    before = checkpoints.inventory(options)
    checkpoints.prepare(options, before)
    stamp = source.stat()
    source.write_bytes(b"modified")
    os.utime(source, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    with pytest.raises(ValueError, match="changed during execution"):
        checkpoints.assemble(options, checkpoints.inventory(options))
    assert not (attempt / "trees").exists()
    (inputs / "sample.other.trimal.fa.gz").write_bytes(b"duplicate prefix")
    with pytest.raises(ValueError, match="Ambiguous"):
        checkpoints.inventory(options)


def test_individual_tree_stages_only_bounded_first_attempt_inputs(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from workflow.support import individual_tree_checkpoints as checkpoints

    inputs, cache, attempt = (tmp_path / name for name in ("inputs", "cache", "attempt"))
    for folder in (inputs, cache, attempt):
        folder.mkdir()
    options = SimpleNamespace(inputs=inputs, pattern="*.trimal.fa.gz", workers=2, kind="pep",
                              attempt=attempt, cache=cache, core=CORE_PATH, parameters=["LG"], rebuild=False)
    samples = {"a": b"\x00abc", "b": b"\x00def", "big": b"x" * (2**20 + 1)}
    for name, data in samples.items():
        (inputs / f"{name}.trimal.fa.gz").write_bytes(data)
    expected = checkpoints.inventory(options)
    assert not list(attempt.iterdir())
    assert checkpoints.inventory(options, stage=True) == expected
    for name, data in samples.items():
        _, _, checksum, key = expected[name]
        assert checksum == hashlib.sha256(data).hexdigest()
        staged = attempt / f"{key}.fa.gz"
        if name == "big":
            assert not staged.exists()
        else:
            assert staged.read_bytes() == data
            staged.unlink()
    # Space for just one snapshot. Selection order depends on the filesystem.
    space = SimpleNamespace(f_bavail=16, f_frsize=1, f_favail=100)
    monkeypatch.setattr(os, "statvfs", lambda path: space)
    assert checkpoints.inventory(options, stage=True) == expected
    only, = attempt.glob("*.fa.gz")
    only.unlink()
    space.f_favail = 0
    assert checkpoints.inventory(options, stage=True) == expected
    assert not list(attempt.iterdir())
    space.f_favail = 100
    checkpoints.prepare(options, expected)
    assert checkpoints.inventory(options, stage=True) == expected
    assert not list(attempt.glob("*.fa.gz"))
