from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import time
import zlib
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SUPPORT = REPO_ROOT / "workflow" / "support"


def run_helper(script: str, *args: object) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SUPPORT / script), *(str(arg) for arg in args)],
        check=False,
        capture_output=True,
        text=True,
    )


def run_bash(script: str, *args: object, timeout: float = 10) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["bash", "-c", script, "bash", *(str(arg) for arg in args)],
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def test_background_job_limiter_is_event_driven_and_respects_the_cap():
    script = r"""
source "$1"
max_seen=0
for _index in $(seq 1 18); do
  wait_until_jobn_le 3
  (sleep 0.05) &
  gg_background_register "$!"
  current=$(jobs -pr | wc -l | tr -d '[:space:]')
  if [[ ${current} -gt ${max_seen} ]]; then
    max_seen=${current}
  fi
done
wait_for_background_jobs
printf '%s\n' "${max_seen}"
"""
    started = time.monotonic()
    result = run_bash(script, SUPPORT / "gg_util.sh")
    elapsed = time.monotonic() - started
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "3"
    # The old one-second polling loop takes several seconds for this workload.
    assert elapsed < 2.0


def test_background_job_limiter_reports_an_already_finished_failure():
    script = r"""
source "$1"
(exit 7) &
gg_background_register "$!"
sleep 0.1
if wait_for_background_jobs; then
  exit 1
fi
printf '%s\n' caught
"""
    result = run_bash(script, SUPPORT / "gg_util" / "06_workspace_validation.sh")
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "caught"


@pytest.mark.parametrize("fast_status", [0, 7, 127])
def test_background_pool_refills_before_the_oldest_worker_finishes(tmp_path: Path, fast_status: int):
    # The oldest child cannot finish until the newly admitted task releases it.
    # FIFO waiting reaches the bounded child's expiry instead of refilling.
    script = r"""
set -euo pipefail
source "$1"
root=$2
(
  for ((attempt=0; attempt<100; attempt++)); do
    [[ ! -f "${root}/release" ]] || exit 0
    sleep 0.01
  done
  printf 'expired\n' > "${root}/expired"
  exit 31
) &
gg_background_register "$!"
(exit "$3") &
gg_background_register "$!"
wait_until_jobn_le 2
[[ ! -f "${root}/expired" ]]
printf 'released\n' > "${root}/release"
if wait_for_background_jobs; then status=0; else status=$?; fi
printf '%s %s %s\n' "${status}" "${#GG_BACKGROUND_PIDS[@]}" "${GG_BACKGROUND_FAILURE}"
"""
    result = run_bash(script, SUPPORT / "gg_util/06_workspace_validation.sh", tmp_path, fast_status, timeout=5)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == f"{int(fast_status != 0)} 0 0"


def test_background_pool_preserves_unregistered_children_and_resets_failures(tmp_path: Path):
    script = r"""
set -euo pipefail
source "$1"
(sleep 0.02; exit 23) &
unregistered=$!
(sleep 0.04; exit 7) &
gg_background_register "$!"
(sleep 0.06; exit 0) &
gg_background_register "$!"
wait_until_jobn_le 2
if wait_for_background_jobs; then exit 1; fi
if wait "${unregistered}"; then exit 2; else [[ $? -eq 23 ]]; fi
(exit 0) &
gg_background_register "$!"
sleep 0.02
wait_until_jobn_le 1
wait_for_background_jobs
printf '%s %s\n' "${#GG_BACKGROUND_PIDS[@]}" "${GG_BACKGROUND_FAILURE}"
"""
    result = run_bash(script, SUPPORT / "gg_util/06_workspace_validation.sh", tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "0 0"


def test_background_pool_reports_a_signalled_worker():
    script = r"""
set -euo pipefail
source "$1"
(sleep 10) &
child=$!
gg_background_register "${child}"
kill -TERM "${child}"
wait_until_jobn_le 1
if wait_for_background_jobs; then exit 1; fi
wait_for_background_jobs
printf '%s\n' caught
"""
    result = run_bash(script, SUPPORT / "gg_util/06_workspace_validation.sh")
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "caught"


@pytest.mark.parametrize("status", [0, 7, 127])
def test_background_pool_reaps_workers_that_finish_during_the_jobs_snapshot(status: int):
    script = r"""
set -euo pipefail
source "$1"
jobs() { builtin jobs "$@"; sleep 0.05; }
(sleep 0.01; exit "$2") &
gg_background_register "$!"
wait_until_jobn_le 1
if wait_for_background_jobs; then status=0; else status=$?; fi
printf '%s %s\n' "${status}" "${#GG_BACKGROUND_PIDS[@]}"
"""
    result = run_bash(script, SUPPORT / "gg_util/06_workspace_validation.sh", status)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == f"{int(status != 0)} 0"


def test_memory_parallel_job_cap_has_a_one_job_floor():
    script = r"""
source "$1"
printf '%s %s\n' "$(gg_memory_parallel_job_cap 16 4)" "$(gg_memory_parallel_job_cap 3 4)"
"""
    result = run_bash(script, SUPPORT / "gg_util.sh")
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "4 1"


def test_artifact_provenance_shell_server_handles_repeated_requests(tmp_path: Path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_file = logical_root / "rooted_tree" / "input.txt"
    output_file = logical_root / "stat_branch" / "output.txt"
    manifest = logical_root / "artifact_provenance" / "manifest.json"
    input_file.parent.mkdir(parents=True)
    output_file.parent.mkdir(parents=True)
    input_file.write_text("input\n")
    output_file.write_text("output\n")
    script = r"""
source "$1"
gg_support_dir=$2
args=(
  --manifest "$3"
  --step server_test
  --family-id family
  --logical-root "$4"
  --workspace-root "$5"
  --input "source=$6"
  --output "result=$7"
)
gg_artifact_record "${args[@]}"
if gg_artifact_needs_run "${args[@]}"; then
  exit 10
else
  status=$?
fi
[[ ${status} -eq 1 ]]
"""
    result = run_bash(
        script,
        SUPPORT / "gg_util" / "06_workspace_validation.sh",
        SUPPORT,
        manifest,
        logical_root,
        workspace,
        input_file,
        output_file,
        timeout=5,
    )
    assert result.returncode == 0, result.stderr


def sequence_store_module():
    spec = spec_from_file_location("sequence_store_formatting", SUPPORT / "fasta_sequence_store.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("length", [1, 59, 60, 61, 119, 120, 121, 1536])
@pytest.mark.parametrize("motif", ["ACGTNacgtn", "MKWVTFISLLFLFSSAYS", "αβγδ"])
def test_sequence_store_formatter_retains_header_sequence_and_sixty_character_lines(length, motif):
    mod = sequence_store_module()
    sequence = (motif * (length // len(motif) + 1))[:length]
    handle = io.StringIO()
    mod.write_record(handle, "Genus_species_gene1 description", sequence)
    content = handle.getvalue()
    lines = content.splitlines()
    assert lines[0] == ">Genus_species_gene1 description"
    assert "".join(lines[1:]) == sequence
    assert all(len(line) == 60 for line in lines[1:-1])
    assert 1 <= len(lines[-1]) <= 60
    assert content.endswith("\n")


@pytest.mark.parametrize(("sequence", "body"), [
    ("", "\n"), ("    ", "\n"),
    ("A" * 48 + "-" + "B" * 30, "A" * 48 + "-\n" + "B" * 30 + "\n"),
    ("AC GT\t NN\nAA", "AC GT    NN AA\n"),
    ("A" * 59 + "*" + "B" * 61, "A" * 59 + "*\n" + "B" * 60 + "\nB\n"),
    ("A" * 59 + "1" + "B" * 61, "A" * 59 + "1\n" + "B" * 60 + "\nB\n"),
])
def test_sequence_store_formatter_retains_legacy_empty_gap_and_whitespace_bytes(sequence, body):
    handle = io.StringIO()
    sequence_store_module().write_record(handle, "header description", sequence)
    assert handle.getvalue() == ">header description\n" + body


def test_fasta_sequence_store_reuses_index_and_extracts_query_variants(tmp_path: Path):
    source_a = tmp_path / "Species_a.fa"
    source_a.write_text(">Species_a_gene1 description\nACGT\n>Species_a_gene2\nTTTT\n")
    source_b = tmp_path / "Species_b.fa.gz"
    with gzip.open(source_b, "wt") as handle:
        handle.write(">gene3\nCCCC\n")
    source_list = tmp_path / "sources.tsv"
    source_list.write_text(f"{source_a}\tSpecies_a\n{source_b}\tSpecies_b\n")
    database = tmp_path / "sequences.sqlite3"
    manifest = tmp_path / "sequences.json"
    digest_cache = tmp_path / "digests.sqlite3"

    first = run_helper(
        "fasta_sequence_store.py",
        "ensure",
        "--database",
        database,
        "--manifest",
        manifest,
        "--source-list",
        source_list,
        "--digest-cache",
        digest_cache,
    )
    assert first.returncode == 0, first.stderr
    first_inode = database.stat().st_ino
    first_digests = {entry["species"]: entry["sha256"] for entry in json.loads(manifest.read_text())["sources"]}
    assert str(tmp_path) not in manifest.read_text()
    second = run_helper(
        "fasta_sequence_store.py",
        "ensure",
        "--database",
        database,
        "--manifest",
        manifest,
        "--source-list",
        source_list,
        "--digest-cache",
        digest_cache,
    )
    assert second.returncode == 0, second.stderr
    assert database.stat().st_ino == first_inode

    os.utime(source_a, None)
    touched = run_helper(
        "fasta_sequence_store.py",
        "ensure",
        "--database",
        database,
        "--manifest",
        manifest,
        "--source-list",
        source_list,
        "--digest-cache",
        digest_cache,
    )
    assert touched.returncode == 0, touched.stderr
    assert database.stat().st_ino == first_inode

    patterns = tmp_path / "patterns.txt"
    patterns.write_text("gene1\ngene3\n")
    output = tmp_path / "query.fa"
    extracted = run_helper(
        "fasta_sequence_store.py",
        "extract",
        "--database",
        database,
        "--pattern-file",
        patterns,
        "--output",
        output,
        "--ignore-case",
        "--query-variants",
        "--prefix-species",
    )
    assert extracted.returncode == 0, extracted.stderr
    assert output.read_text() == ">Species_a_gene1\nACGT\n>Species_b_gene3\nCCCC\n"

    original_stat = source_a.stat()
    source_a.write_text(">Species_a_gene1 description\nTGCA\n>Species_a_gene2\nTTTT\n")
    os.utime(source_a, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    rebuilt = run_helper(
        "fasta_sequence_store.py",
        "ensure",
        "--database",
        database,
        "--manifest",
        manifest,
        "--source-list",
        source_list,
        "--digest-cache",
        digest_cache,
    )
    assert rebuilt.returncode == 0, rebuilt.stderr
    rebuilt_digests = {entry["species"]: entry["sha256"] for entry in json.loads(manifest.read_text())["sources"]}
    assert rebuilt_digests["Species_a"] != first_digests["Species_a"]
    assert rebuilt_digests["Species_b"] == first_digests["Species_b"]


@pytest.mark.parametrize("patterns,flags,expected,code", [
    ("Species_b_gene1\nSpecies_a_gene1\nSpecies_a_Gene2\nSpecies_a_gene1\n", ["--require-all"],
     ">Species_a_Gene2 second header\nCCCC\n>Species_a_gene1 first header\nAAAA\n>Species_b_gene1\nTATA\n", 0),
    ("GENE1\ngene3\nGENE1\n", ["--ignore-case", "--query-variants", "--prefix-species"],
     ">Species_a_gene1\nAAAA\n>Species_b_Gene3\nACAC\n>Species_b_gene1\nTATA\n", 0),
    ("SPECIES_A_CASE\n", ["--ignore-case"],
     ">Species_a_case lower\nGGGG\n>Species_a_CASE upper\nTTTT\n", 0),
    ("absent\nSpecies_b_gene1\nSpecies_a_Gene2\n", ["--require-all"],
     ">Species_a_Gene2 second header\nCCCC\n>Species_b_gene1\nTATA\n", 3),
    ("Species_a_NA\nSpecies_a_001\n", ["--require-all"],
     ">Species_a_001 numeric\nCACA\n>Species_a_NA literal\nGAGA\n", 0),
])
def test_sequence_store_sparse_requests_preserve_source_order_and_identifier_semantics(
        tmp_path, patterns, flags, expected, code):
    module = sequence_store_module()
    source_a, source_b = tmp_path / "a.fa", tmp_path / "b.fa"
    source_a.write_text(
        ">Species_a_Gene2 second header\nCCCC\n>Species_a_gene1 first header\nAAAA\n"
        ">Species_a_case lower\nGGGG\n>Species_a_CASE upper\nTTTT\n"
        ">Species_a_001 numeric\nCACA\n>Species_a_NA literal\nGAGA\n")
    source_b.write_text(">Gene3 third header\nACAC\n>Species_b_gene1\nTATA\n")
    database, manifest = tmp_path / "sequences.sqlite3", tmp_path / "manifest.json"
    module.build_store(database, manifest, [(source_a, "Species_a"), (source_b, "Species_b")], 0, 0)
    inputs = [database, manifest, source_a, source_b]
    before = {path: path.read_bytes() for path in inputs}
    pattern_file, output = tmp_path / "patterns.txt", tmp_path / "query.fa"
    pattern_file.write_text(patterns)
    result = run_helper("fasta_sequence_store.py", "extract", "--database", database,
                        "--pattern-file", pattern_file, "--output", output, *flags)
    assert result.returncode == code, result.stderr
    assert output.read_text() == expected
    if code:
        assert result.stdout == ""
        assert result.stderr == "Expected 3 indexed FASTA records but extracted 2; missing: absent\n"
    else:
        count = expected.count(">")
        assert result.stdout == f"Extracted {count} indexed FASTA record(s) to {output}\n"
        assert result.stderr == ""
    assert {path: path.read_bytes() for path in inputs} == before


@pytest.mark.parametrize("requested_count,case_pairs", [(1024, False), (1025, False), (1024, True)])
def test_sequence_store_large_requests_keep_source_order_and_case_count_contract(tmp_path, requested_count, case_pairs):
    module = sequence_store_module()
    source = tmp_path / "source.fa"
    source_order = [*range(0, 1026, 2), *range(1, 1026, 2)]

    def record(index):
        return f">Species_a_gene{index:04d} original {index}\nACGT\n"

    source.write_text("".join(record(index) for index in source_order))
    database, manifest = tmp_path / "sequences.sqlite3", tmp_path / "manifest.json"
    module.build_store(database, manifest, [(source, "Species_a")], 0, 0)
    identifiers = [f"Species_a_gene{index:04d}" for index in reversed(range(requested_count))]
    patterns, output = tmp_path / "patterns.txt", tmp_path / "query.fa"
    patterns.write_text("".join(identifier + "\n" + (identifier.upper() + "\n" if case_pairs else "")
                                for identifier in identifiers))
    flags = ["--ignore-case"] if case_pairs else []
    result = run_helper("fasta_sequence_store.py", "extract", "--database", database,
                        "--pattern-file", patterns, "--output", output, "--require-all", *flags)
    # Case-folded requests produce each record once. require-all retains its
    # existing comparison against the distinct original pattern count.
    assert result.returncode == (3 if case_pairs else 0), result.stderr
    assert output.read_text() == "".join(record(index) for index in source_order if index < requested_count)


@pytest.mark.parametrize('kind,change', [('cds', 'bundle'), ('protein', 'bundle'), ('cds', 'view')])
def test_selected_sequence_stores_survive_interleaved_ensure_and_extract(tmp_path: Path, kind, change):
    """Replay A.ensure -> B.ensure -> A.extract with overlapping gene IDs."""
    manifest_a = tmp_path / 'A.inputs.tsv'
    manifest_b = tmp_path / 'B.inputs.tsv'
    manifest_a.write_text('species\tgenetic_code\nSpecies_a\t1\n')
    manifest_b.write_text('species\tgenetic_code\nSpecies_a\t4\n')
    inputs = [manifest_a, manifest_b if change == 'bundle' else manifest_a]
    views = ['cds', 'protein' if change == 'view' else 'cds']
    expected = ['ATGAAATAA', 'TATGAAATAA'] if kind == 'cds' else ['MK', 'MP']
    roots, databases = [], []
    for index, (manifest, view, sequence) in enumerate(zip(inputs, views, expected, strict=True)):
        namespace = run_helper('fasta_sequence_store.py', 'namespace', '--root', tmp_path / 'cache',
                               '--representative-inputs', manifest, '--view', view)
        assert namespace.returncode == 0, namespace.stderr
        root = Path(namespace.stdout.strip())
        roots.append(root)
        database, store_manifest = root / (kind + '.sqlite3'), root / (kind + '.json')
        databases.append(database)
        source = tmp_path / (str(index) + '.fa')
        source.write_text('>Species_a_g\n' + sequence + '\n')
        source_list = tmp_path / (str(index) + '.sources.tsv')
        source_list.write_text(str(source) + '\tSpecies_a\n')
        ensured = run_helper('fasta_sequence_store.py', 'ensure', '--database', database,
                             '--manifest', store_manifest, '--source-list', source_list,
                             '--minimum-free-bytes', 0)
        assert ensured.returncode == 0, ensured.stderr
    assert roots[0] != roots[1]
    pattern = tmp_path / 'patterns.txt'
    pattern.write_text('Species_a_g\n')
    for index, (database, sequence) in enumerate(zip(databases, expected, strict=True)):
        output = tmp_path / (str(index) + '.query.fa')
        extracted = run_helper('fasta_sequence_store.py', 'extract', '--database', database,
                               '--pattern-file', pattern, '--output', output, '--require-all')
        assert extracted.returncode == 0, extracted.stderr
        assert output.read_text() == '>Species_a_g\n' + sequence + '\n'
    copied = tmp_path / 'copied.inputs.tsv'
    copied.write_bytes(manifest_a.read_bytes())
    reused = run_helper('fasta_sequence_store.py', 'namespace', '--root', tmp_path / 'cache',
                        '--representative-inputs', copied, '--view', views[0])
    assert reused.returncode == 0 and reused.stdout.strip() == str(roots[0])


def test_selected_namespace_preserves_legacy_paths_and_rejects_mid_hash_changes(tmp_path: Path, monkeypatch):
    spec = spec_from_file_location('sequence_store_namespace', SUPPORT / 'fasta_sequence_store.py')
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    root = tmp_path / 'cache'
    assert module.selected_input_namespace(root, None) == root
    manifest = tmp_path / 'inputs.tsv'
    manifest.write_text('original\n')
    original = module.sha256_file_uncached

    def changed(path):
        digest = original(path)
        path.write_text('changed\n')
        return digest

    monkeypatch.setattr(module, 'sha256_file_uncached', changed)
    with pytest.raises(module.SequenceStoreError, match='manifest changed'):
        module.selected_input_namespace(root, manifest)


def test_fasta_sequence_store_rebuilds_a_valid_but_modified_database(tmp_path: Path):
    source = tmp_path / "Species_a.fa"
    source.write_text(">Species_a_gene1\nACGT\n")
    source_list = tmp_path / "sources.tsv"
    source_list.write_text(f"{source}\tSpecies_a\n")
    database = tmp_path / "sequences.sqlite3"
    manifest = tmp_path / "sequences.json"
    ensure_args = (
        "ensure",
        "--database",
        database,
        "--manifest",
        manifest,
        "--source-list",
        source_list,
        "--minimum-free-bytes",
        0,
    )
    first = run_helper("fasta_sequence_store.py", *ensure_args)
    assert first.returncode == 0, first.stderr
    assert database.with_suffix(database.suffix + ".state.json").is_file()
    with sqlite3.connect(database) as connection:
        connection.execute(
            "UPDATE sequences SET sequence=? WHERE identifier=?",
            (sqlite3.Binary(zlib.compress(b"TTTT")), "Species_a_gene1"),
        )

    repaired = run_helper("fasta_sequence_store.py", *ensure_args)
    assert repaired.returncode == 0, repaired.stderr
    patterns = tmp_path / "patterns.txt"
    patterns.write_text("Species_a_gene1\n")
    output = tmp_path / "output.fa"
    extracted = run_helper(
        "fasta_sequence_store.py",
        "extract",
        "--database",
        database,
        "--pattern-file",
        patterns,
        "--output",
        output,
        "--require-all",
    )
    assert extracted.returncode == 0, extracted.stderr
    assert output.read_text() == ">Species_a_gene1\nACGT\n"


def test_fasta_sequence_store_hashes_changed_stat_only_under_shared_lock(tmp_path, monkeypatch):
    spec = spec_from_file_location("sequence_store_locking", SUPPORT / "fasta_sequence_store.py")
    store = module_from_spec(spec)
    spec.loader.exec_module(store)
    from shared_namespace_lock import inspect_lock

    source = tmp_path / "Species_a.fa"
    source.write_text(">Species_a_gene1\nACGT\n")
    args = argparse.Namespace(
        database=tmp_path / "sequences.sqlite3", manifest=tmp_path / "sequences.json",
        source_list=tmp_path / "sources.tsv", max_database_bytes=0, minimum_free_bytes=0,
    )
    args.source_list.write_text(f"{source}\tSpecies_a\n")
    assert store.ensure(args) == 0
    database_stat = args.database.stat()
    os.utime(args.database, ns=(database_stat.st_atime_ns, database_stat.st_mtime_ns + 2_000_000_000))
    lock_path = args.database.with_suffix(".sqlite3.lock")
    original_hash = store.sha256_file_uncached
    verified = []

    def hash_under_lock(path):
        assert inspect_lock(lock_path)["exclusive"]["pid"] == os.getpid()
        verified.append(path)
        return original_hash(path)

    monkeypatch.setattr(store, "sha256_file_uncached", hash_under_lock)
    assert store.ensure(args) == store.ensure(args) == 0
    assert verified == [args.database]
    assert args.database.stat().st_ino == database_stat.st_ino


def test_fasta_sequence_store_compresses_sequences_and_enforces_a_size_cap(tmp_path: Path):
    source = tmp_path / "Species_a.fa.gz"
    with gzip.open(source, "wt") as handle:
        handle.write(">Species_a_gene1\n" + ("ACGT" * 250_000) + "\n")
    source_list = tmp_path / "sources.tsv"
    source_list.write_text(f"{source}\tSpecies_a\n")
    database = tmp_path / "sequences.sqlite3"
    manifest = tmp_path / "sequences.json"
    built = run_helper(
        "fasta_sequence_store.py",
        "ensure",
        "--database",
        database,
        "--manifest",
        manifest,
        "--source-list",
        source_list,
        "--minimum-free-bytes",
        0,
    )
    assert built.returncode == 0, built.stderr
    assert database.stat().st_size < 100_000

    capped = run_helper(
        "fasta_sequence_store.py",
        "ensure",
        "--database",
        tmp_path / "capped.sqlite3",
        "--manifest",
        tmp_path / "capped.json",
        "--source-list",
        source_list,
        "--max-database-bytes",
        1_000,
        "--minimum-free-bytes",
        0,
    )
    assert capped.returncode == 2
    assert "size limit" in capped.stderr


@pytest.fixture
def sequence_totals_store(tmp_path):
    module = sequence_store_module()
    plain = tmp_path / "Species_a.fa"
    plain.write_text(">Species_a_gene1 description\nACGTαβ\n>Species_a_empty\n\n", encoding="utf-8")
    compressed = tmp_path / "Species_b.fa.gz"
    with gzip.open(compressed, "wt", encoding="utf-8") as handle:
        handle.write(">Species_b_gene2\nTTTt\n")
    source_list = tmp_path / "sources.tsv"
    source_list.write_text(f"{plain}\tSpecies_a\n{compressed}\tSpecies_b\n")
    database, manifest = tmp_path / "store.sqlite3", tmp_path / "store.json"
    sources = module.read_sources(source_list)
    module.build_store(database, manifest, sources, 0, 0)
    args = argparse.Namespace(database=database, manifest=manifest, source_list=source_list,
                              max_database_bytes=0, minimum_free_bytes=0)
    return module, args, sources


def test_sequence_total_retains_legacy_utf8_bytes_and_does_not_decompress(sequence_totals_store, monkeypatch):
    module, args, _sources = sequence_totals_store
    with sqlite3.connect(args.database) as connection:
        expected = sum(len(zlib.decompress(row[0])) for row in connection.execute("SELECT sequence FROM sequences"))
    assert expected == 12  # Four ASCII bases + two two-byte letters + four gzip bases.
    paths = [args.database, args.manifest, module.database_state_path(args.database)]
    before = [(module.file_signature(path), path.read_bytes()) for path in paths]

    def no_decompression(_value):
        raise AssertionError("Aggregate reader must not scan/decompress sequence blobs")

    monkeypatch.setattr(module.zlib, "decompress", no_decompression)
    assert module.total_sequence_bytes(args.database, args.manifest) == expected
    assert [(module.file_signature(path), path.read_bytes()) for path in paths] == before
    cli = run_helper("fasta_sequence_store.py", "total-bytes", "--database", args.database,
                     "--manifest", args.manifest)
    assert cli.returncode == 0 and cli.stdout == "12\n", cli.stderr
    assert json.loads(args.manifest.read_text())["schema_version"] == module.SCHEMA_VERSION == 2
    assert "sequence_totals" not in json.loads(args.manifest.read_text())


def test_sequence_total_accepts_a_zero_record_index(tmp_path):
    module = sequence_store_module()
    source = tmp_path / "empty.fa"
    source.write_text("")
    database, manifest = tmp_path / "empty.sqlite3", tmp_path / "empty.json"
    module.build_store(database, manifest, [(source, "Empty_species")], 0, 0)
    assert module.total_sequence_bytes(database, manifest) == 0


def test_sequence_total_legacy_migration_is_atomic_and_warm_reuses_index(sequence_totals_store):
    module, args, sources = sequence_totals_store
    public_before = args.manifest.read_bytes()
    # A schema-2 store made by the previous producer has these exact tables and
    # public manifest, but lacks only the new private metadata entry.
    with sqlite3.connect(args.database) as connection:
        connection.execute("DELETE FROM metadata WHERE key='sequence_totals'")
    module.record_database_state(args.database)
    old_inode = args.database.stat().st_ino
    with pytest.raises(module.SequenceStoreError, match="missing or invalid"):
        module.total_sequence_bytes(args.database, args.manifest)
    assert not module.manifest_current(args.database, args.manifest, sources)
    assert not module.refresh_signatures_if_content_current(args.database, args.manifest, sources)
    assert args.database.stat().st_ino == old_inode
    # Hold a reader on the old inode throughout migration.  Lazy in-place SQL
    # updates would either block on this transaction or mutate its shared file.
    with sqlite3.connect(args.database) as old_reader:
        old_reader.execute("BEGIN")
        old_keys = list(old_reader.execute("SELECT key FROM metadata ORDER BY key"))
        assert module.ensure(args) == 0
        assert list(old_reader.execute("SELECT key FROM metadata ORDER BY key")) == old_keys
        assert old_reader.execute("SELECT COUNT(*) FROM sequences").fetchone()[0] == 3
    assert args.database.stat().st_ino != old_inode
    assert args.manifest.read_bytes() == public_before
    assert module.total_sequence_bytes(args.database, args.manifest) == 12
    paths = [args.database, args.manifest, module.database_state_path(args.database)]
    warm_before = [(module.file_signature(path), path.read_bytes()) for path in paths]
    assert module.ensure(args) == 0
    assert [(module.file_signature(path), path.read_bytes()) for path in paths] == warm_before
    patterns = args.database.parent / "patterns.txt"
    patterns.write_text("Species_a_gene1\nSpecies_a_empty\nSpecies_b_gene2\n")
    output = args.database.parent / "extracted.fa"
    assert module.extract(argparse.Namespace(database=args.database, pattern_file=patterns, output=output,
        ignore_case=False, query_variants=False, prefix_species=False, require_all=True)) == 0
    assert output.read_text(encoding="utf-8") == (
        ">Species_a_gene1 description\nACGTαβ\n>Species_a_empty\n\n>Species_b_gene2\nTTTt\n")


@pytest.mark.parametrize("bad_totals", ["not-json", "null", '{"schema":1,"total_sequence_bytes":-1,"record_count":3}',
    '{"schema":1,"total_sequence_bytes":true,"record_count":3}',
    '{"schema":1,"total_sequence_bytes":12,"record_count":2}',
    '{"schema":2,"total_sequence_bytes":12,"record_count":3}'])
def test_sequence_total_rejects_invalid_private_metadata_and_ensure_repairs(sequence_totals_store, bad_totals):
    module, args, sources = sequence_totals_store
    public_before = args.manifest.read_bytes()
    with sqlite3.connect(args.database) as connection:
        connection.execute("UPDATE metadata SET value=? WHERE key='sequence_totals'", (bad_totals,))
    module.record_database_state(args.database)
    old_inode = args.database.stat().st_ino
    with pytest.raises(module.SequenceStoreError):
        module.total_sequence_bytes(args.database, args.manifest)
    assert not module.manifest_current(args.database, args.manifest, sources)
    assert not module.refresh_signatures_if_content_current(args.database, args.manifest, sources)
    assert module.ensure(args) == 0
    assert args.database.stat().st_ino != old_inode
    assert module.total_sequence_bytes(args.database, args.manifest) == 12
    assert args.manifest.read_bytes() == public_before


def test_sequence_total_rejects_changed_source_until_ensure_refreshes_it(sequence_totals_store):
    module, args, sources = sequence_totals_store
    old_inode = args.database.stat().st_ino
    os.utime(sources[0][0], None)
    with pytest.raises(module.SequenceStoreError, match="FASTA source changed"):
        module.total_sequence_bytes(args.database, args.manifest)
    assert module.ensure(args) == 0
    assert args.database.stat().st_ino == old_inode
    assert module.total_sequence_bytes(args.database, args.manifest) == 12
    sources[0][0].write_text(">Species_a_gene1\nAACCGGTT\n", encoding="utf-8")
    with pytest.raises(module.SequenceStoreError, match="FASTA source changed"):
        module.total_sequence_bytes(args.database, args.manifest)
    assert module.ensure(args) == 0
    assert args.database.stat().st_ino != old_inode
    assert module.total_sequence_bytes(args.database, args.manifest) == 12


@pytest.mark.parametrize("changed", ["database", "manifest", "state", "source"])
def test_sequence_total_rejects_mutation_during_read(sequence_totals_store, monkeypatch, changed):
    module, args, sources = sequence_totals_store
    original = module.source_signature
    mutated = False

    def mutate_after_signature(path, species):
        nonlocal mutated
        signature = original(path, species)
        if not mutated:
            mutated = True
            if changed == "database":
                replacement = args.database.with_suffix(".replacement")
                shutil.copy2(args.database, replacement)
                os.replace(replacement, args.database)
            elif changed == "source":
                sources[0][0].write_text(">changed\nTTTT\n", encoding="utf-8")
            else:
                target = args.manifest if changed == "manifest" else module.database_state_path(args.database)
                target.write_bytes(target.read_bytes() + b"\n")
        return signature

    monkeypatch.setattr(module, "source_signature", mutate_after_signature)
    with pytest.raises(module.SequenceStoreError, match="changed while they were read"):
        module.total_sequence_bytes(args.database, args.manifest)


def test_sequence_total_rejects_tampered_database_and_public_identity(sequence_totals_store):
    module, args, _sources = sequence_totals_store
    public_before = args.manifest.read_bytes()
    with sqlite3.connect(args.database) as connection:
        connection.execute("UPDATE sequences SET sequence=? WHERE identifier='Species_a_gene1'",
                           (sqlite3.Binary(zlib.compress(b"TTTT")),))
    with pytest.raises(module.SequenceStoreError, match="database identity changed"):
        module.total_sequence_bytes(args.database, args.manifest)
    assert module.ensure(args) == 0
    assert module.total_sequence_bytes(args.database, args.manifest) == 12
    assert args.manifest.read_bytes() == public_before
    payload = json.loads(args.manifest.read_text())
    payload["sources"][0]["sha256"] = "0" * 64
    args.manifest.write_text(json.dumps(payload))
    with pytest.raises(module.SequenceStoreError, match="source identity differs"):
        module.total_sequence_bytes(args.database, args.manifest)


def test_sequence_total_on_a_portable_copy_does_not_refresh_private_state(sequence_totals_store):
    module, args, _sources = sequence_totals_store
    copied = args.database.parent / "copied.sqlite3"
    shutil.copy2(args.database, copied)
    copied_state = module.database_state_path(copied)
    shutil.copy2(module.database_state_path(args.database), copied_state)
    before = (module.file_signature(copied_state), copied_state.read_bytes())
    assert module.total_sequence_bytes(copied, args.manifest) == 12
    assert (module.file_signature(copied_state), copied_state.read_bytes()) == before


def test_selected_tblastn_total_uses_verified_aggregate_without_blob_scan():
    core = (REPO_ROOT / "workflow/core/gg_gene_evolution_core.sh").read_text()
    start = core.index('if [[ "${query_reference_kind}" == "analysis_cds" ]]; then')
    end = core.index('gg_artifact_prepare_stage query_blast_needs_update', start)
    section = core[start:end]
    assert 'fasta_sequence_store.py" total-bytes' in section
    assert '--database "${file_species_analysis_cds_store_db}"' in section
    assert '--manifest "${file_species_analysis_cds_store_manifest}"' in section
    assert "zlib.decompress" not in section and "SELECT sequence" not in section
    assert 'tblastn_database_size=${query_reference_total_nt}' in section


@pytest.mark.parametrize("field", range(5))
@pytest.mark.parametrize("value", [2**63, 2**64 - 1, -(2**63) - 1])
def test_content_digest_cache_preserves_stat_integers_outside_sqlite_range(tmp_path, monkeypatch, field, value):
    spec = spec_from_file_location("digest_cache_integer_audit", SUPPORT / "content_digest_cache.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    source = tmp_path / "input.txt"
    source.write_text("content\n")
    signature = list(module.ContentDigestCache.signature(source))
    signature[3:] = [1_700_000_000_000_000_001, 1_700_000_000_000_000_002]
    signature[field] = value
    monkeypatch.setattr(module.ContentDigestCache, "signature", staticmethod(lambda path: tuple(signature)))
    database = tmp_path / "digests.sqlite3"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    cache = module.ContentDigestCache(database)
    try:
        cache.put("file_sha256", source, digest, source.stat().st_size)
        assert cache.get("file_sha256", source) == (digest, source.stat().st_size, None)
    finally:
        cache.close()
    reopened = module.ContentDigestCache(database)
    try:
        assert reopened.get("file_sha256", source) == (digest, source.stat().st_size, None)
        signature[field] += 1
        assert reopened.get("file_sha256", source) is None
    finally:
        reopened.close()


@pytest.mark.parametrize("coarse_field", [3, 4])
def test_coarse_timestamp_same_size_rewrite_is_rehashed(tmp_path, monkeypatch, coarse_field):
    spec = spec_from_file_location("digest_cache_coarse_rewrite", SUPPORT / "content_digest_cache.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    source = tmp_path / "input.txt"
    source.write_bytes(b"alpha")
    signature = list(module.ContentDigestCache.signature(source))
    signature[3:] = [1_700_000_000_000_000_001, 1_700_000_000_000_000_002]
    signature[coarse_field] = 1_700_000_000_000_000_000
    monkeypatch.setattr(module.ContentDigestCache, "signature", staticmethod(lambda path: tuple(signature)))
    module.configure(tmp_path / "digests.sqlite3")
    try:
        assert module.cached_sha256_file(source) == (hashlib.sha256(b"alpha").hexdigest(), 5)
        source.write_bytes(b"bravo")
        assert module.cached_sha256_file(source) == (hashlib.sha256(b"bravo").hexdigest(), 5)
    finally:
        module.configure(None)


@pytest.mark.parametrize("coarse_field", [3, 4])
def test_existing_cache_row_with_coarse_timestamp_is_not_adopted(tmp_path, monkeypatch, coarse_field):
    spec = spec_from_file_location("digest_cache_coarse_legacy", SUPPORT / "content_digest_cache.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    source = tmp_path / "input.txt"
    source.write_bytes(b"alpha")
    signature = list(module.ContentDigestCache.signature(source))
    signature[3:] = [1_700_000_000_000_000_001, 1_700_000_000_000_000_002]
    monkeypatch.setattr(module.ContentDigestCache, "signature", staticmethod(lambda path: tuple(signature)))
    cache = module.ContentDigestCache(tmp_path / "digests.sqlite3")
    try:
        cache.put("file_sha256", source, hashlib.sha256(b"alpha").hexdigest(), 5)
        signature[coarse_field] = 1_700_000_000_000_000_000
        column = "mtime_ns" if coarse_field == 3 else "ctime_ns"
        with cache._connect() as connection:
            connection.execute(f"UPDATE digest_cache SET {column}=?", (signature[coarse_field],))
        source.write_bytes(b"bravo")
        assert cache.get("file_sha256", source) is None
    finally:
        cache.close()


def test_content_digest_cache_is_shared_safely_across_threads(tmp_path: Path):
    files = []
    for index in range(32):
        path = tmp_path / f"input-{index}.txt"
        path.write_text(f"record {index}\n")
        files.append(path)
    script = r"""
import sqlite3
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, sys.argv[1])
from content_digest_cache import ContentDigestCache, cached_sha256_file, configure

# This test isolates concurrent cache transactions from the host filesystem's
# timestamp precision. Coarse timestamps have separate invalidation coverage.
original_signature = ContentDigestCache.signature
def precise_signature(path):
    values = list(original_signature(path))
    values[3:] = [value + (1 if value % 1_000_000_000 == 0 else 0) for value in values[3:]]
    return tuple(values)
ContentDigestCache.signature = staticmethod(precise_signature)

database = Path(sys.argv[2])
paths = [Path(value) for value in sys.argv[3:]]
configure(database)
with ThreadPoolExecutor(max_workers=8) as executor:
    list(executor.map(cached_sha256_file, paths))
with sqlite3.connect(database) as connection:
    print(connection.execute("SELECT COUNT(*) FROM digest_cache").fetchone()[0])
"""
    result = subprocess.run(
        [sys.executable, "-c", script, str(SUPPORT), str(tmp_path / "digests.sqlite3"), *(str(path) for path in files)],
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "32"


@pytest.mark.parametrize("size", [7, 2**64 - 1])
def test_content_digest_cache_preserves_integer_rows_and_large_logical_sizes(tmp_path, monkeypatch, size):
    spec = spec_from_file_location("digest_cache_size_audit", SUPPORT / "content_digest_cache.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    source = tmp_path / "input.txt"
    source.write_text("content\n")
    signature = list(module.ContentDigestCache.signature(source))
    signature[3:] = [1_700_000_000_000_000_001, 1_700_000_000_000_000_002]
    monkeypatch.setattr(module.ContentDigestCache, "signature", staticmethod(lambda path: tuple(signature)))
    database = tmp_path / "digests.sqlite3"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    cache = module.ContentDigestCache(database)
    try:
        cache.put("archive", source, digest, size, size)
        assert cache.get("archive", source) == (digest, size, size)
        with sqlite3.connect(database) as connection:
            row = connection.execute("SELECT typeof(logical_size), typeof(member_count) FROM digest_cache").fetchone()
        assert row == (("integer", "integer") if size == 7 else ("blob", "blob"))
    finally:
        cache.close()
    reopened = module.ContentDigestCache(database)
    try:
        assert reopened.get("archive", source) == (digest, size, size)
    finally:
        reopened.close()


def test_batch_busco_extraction_streams_inputs_once_for_both_modes(tmp_path: Path):
    fasta_a = tmp_path / "a.fa"
    fasta_b = tmp_path / "b.fa"
    fasta_a.write_text(">A_single desc\nAAAA\n>A_dup1 annotation\nCCCC\n")
    fasta_b.write_text(">B_single\nTTTT\n>B_dup1\nGGGG\n>B_dup2\nACAC\n")
    fasta_list = tmp_path / "fastas.txt"
    fasta_list.write_text(f"{fasta_a}\n{fasta_b}\n")
    summary = tmp_path / "summary.tsv"
    summary.write_text(
        "busco_id\tnum_present\tnum_single\tA\tB\n"
        "BUSCO1\t2\t2\tA_single\tB_single\n"
        "BUSCO2\t2\t0\tA_dup1\tB_dup1,B_dup2\n"
    )

    strict_dir = tmp_path / "strict"
    strict = run_helper(
        "batch_extract_busco_fasta.py",
        "--summary",
        summary,
        "--fasta-list",
        fasta_list,
        "--output-dir",
        strict_dir,
        "--suffix",
        ".fa",
        "--report",
        tmp_path / "strict.tsv",
        "--mode",
        "single-copy",
        "--strict",
        "--require-complete",
    )
    assert strict.returncode == 0, strict.stderr
    assert (strict_dir / "BUSCO1.fa").read_text() == ">A_single desc\nAAAA\n>B_single\nTTTT\n"
    assert not (strict_dir / "BUSCO2.fa").exists()

    duplicate_dir = tmp_path / "duplicate"
    duplicate = run_helper(
        "batch_extract_busco_fasta.py",
        "--summary",
        summary,
        "--fasta-list",
        fasta_list,
        "--output-dir",
        duplicate_dir,
        "--suffix",
        ".fa",
        "--report",
        tmp_path / "duplicate.tsv",
        "--id-only",
        "--mode",
        "duplicate-aware",
        "--require-complete",
    )
    assert duplicate.returncode == 0, duplicate.stderr
    duplicate_text = (duplicate_dir / "BUSCO2.fa").read_text()
    assert duplicate_text.count(">") == 3
    assert ">A_dup1\nCCCC\n" in duplicate_text
    assert "annotation" not in duplicate_text
    assert ">B_dup2" in duplicate_text


@pytest.mark.parametrize("case,winner", [
    ("score", "A_high"), ("length_tie_break", "A_high"), ("id_tie_break", "A_first"),
    ("missing", None), ("nan", None), ("duplicate_score", None), ("strict", None),
])
def test_busco_representatives_use_scored_candidates_and_fail_closed(tmp_path, case, winner):
    fasta = tmp_path / "a.fa"
    fasta.write_text(">A_high\nAAAA\n>A_first\nCCCC\n")
    fasta_list = tmp_path / "fastas.txt"
    fasta_list.write_text(str(fasta) + "\n")
    summary = tmp_path / "summary.tsv"
    summary.write_text("busco_id\turl\tdescription\tA\nBUSCO1\tu\td\tA_high,A_first\n")
    full = tmp_path / "full"
    full.mkdir()
    high = "BUSCO1\tDuplicated\tA_high\t11\t100\n"
    first = "BUSCO1\tDuplicated\tA_first\t10\t200\n"
    if case == "length_tie_break":
        first = "BUSCO1\tDuplicated\tA_first\t11\t90\n"
    if case == "id_tie_break":
        first = "BUSCO1\tDuplicated\tA_first\t11\t100\n"
    if case == "missing":
        high = ""
    if case == "nan":
        high = high.replace("\t11\t", "\tnan\t")
    if case == "duplicate_score":
        high += high
    (full / "A.busco.full.tsv").write_text(high + first)
    audit = tmp_path / "selection.tsv"
    args = ["--summary", summary, "--fasta-list", fasta_list, "--output-dir", tmp_path / "out",
            "--suffix", ".fa", "--report", tmp_path / "report.tsv", "--mode", "single-copy",
            "--copy-policy", "best-score", "--busco-full-dir", full, "--selection-report", audit,
            "--require-complete"]
    if case == "strict":
        args += ["--strict"]
    result = run_helper("batch_extract_busco_fasta.py", *args)
    if winner is None:
        assert result.returncode == 2, result.stderr
        assert not audit.exists()
        assert not (tmp_path / "out").exists()
    else:
        assert result.returncode == 0, result.stderr
        text = (tmp_path / "out/BUSCO1.fa").read_text()
        assert text.count(">") == 1 and text.startswith(">" + winner + "\n")
        rows = list(csv.DictReader(audit.open(), delimiter="\t"))
        assert len(rows) == 2
        assert [row["gene_id"] for row in rows if row["selected"] == "1"] == [winner]
        assert fasta.read_text() == ">A_high\nAAAA\n>A_first\nCCCC\n"


def test_batch_busco_extraction_rejects_traversal_identifiers(tmp_path: Path):
    fasta = tmp_path / "species.fa"
    fasta.write_text(">gene1\nAAAA\n")
    fasta_list = tmp_path / "fastas.txt"
    fasta_list.write_text(f"{fasta}\n")
    summary = tmp_path / "summary.tsv"
    summary.write_text("busco_id\tnum_present\tnum_single\tA\n../escaped\t1\t1\tgene1\n")
    result = run_helper(
        "batch_extract_busco_fasta.py",
        "--summary",
        summary,
        "--fasta-list",
        fasta_list,
        "--output-dir",
        tmp_path / "outputs",
        "--suffix",
        ".fa",
        "--report",
        tmp_path / "report.tsv",
        "--mode",
        "single-copy",
    )
    assert result.returncode == 2
    assert "Invalid BUSCO identifier" in result.stderr
    assert not (tmp_path / "escaped.fa").exists()


def test_batch_busco_extraction_refuses_existing_output_symlinks(tmp_path: Path):
    fasta = tmp_path / "species.fa"
    fasta.write_text(">gene1\nAAAA\n")
    fasta_list = tmp_path / "fastas.txt"
    fasta_list.write_text(f"{fasta}\n")
    summary = tmp_path / "summary.tsv"
    summary.write_text("busco_id\tnum_present\tnum_single\tA\nBUSCO1\t1\t1\tgene1\n")
    output_dir = tmp_path / "outputs"
    output_dir.mkdir()
    victim = tmp_path / "victim.fa"
    victim.write_text("do not replace\n")
    (output_dir / "BUSCO1.fa").symlink_to(victim)
    result = run_helper(
        "batch_extract_busco_fasta.py",
        "--summary",
        summary,
        "--fasta-list",
        fasta_list,
        "--output-dir",
        output_dir,
        "--suffix",
        ".fa",
        "--report",
        tmp_path / "report.tsv",
        "--mode",
        "single-copy",
    )
    assert result.returncode == 2
    assert "symlink" in result.stderr
    assert victim.read_text() == "do not replace\n"


def test_busco_reuse_requires_matching_content_and_resolved_lineage(tmp_path: Path):
    species_input = tmp_path / "Species_a.fa"
    full_source = tmp_path / "Species_a.busco.full.tsv"
    short_source = tmp_path / "Species_a.busco.short.txt"
    species_input.write_text(">Species_a_gene1\nATG\n")
    full_source.write_text("BUSCO1\tComplete\tSpecies_a_gene1\n")
    short_source.write_text("C:100.0%\n")

    def entry(label: str, path: Path) -> dict[str, object]:
        data = path.read_bytes()
        return {
            "label": label,
            "sha256": hashlib.sha256(data).hexdigest(),
            "size_bytes": len(data),
        }

    manifest = tmp_path / "busco.json"
    manifest.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "step": "input_generation_species_busco",
                "family_id": "Species_a",
                "inputs": [entry("species_cds", species_input)],
                "outputs": [entry("busco_full", full_source), entry("busco_short", short_source)],
                "parameters": {
                    "busco_mode": "transcriptome",
                    "busco_lineage_resolved": "eukaryota_odb12",
                    "evalue": "1e-03",
                    "limit": "20",
                },
            }
        )
    )
    full_destination = tmp_path / "promoted" / "full.tsv"
    short_destination = tmp_path / "promoted" / "short.txt"
    reused = run_helper(
        "reuse_busco_outputs.py",
        "--manifest",
        manifest,
        "--species",
        "Species_a",
        "--input",
        species_input,
        "--lineage",
        "eukaryota_odb12",
        "--full-source",
        full_source,
        "--short-source",
        short_source,
        "--full-destination",
        full_destination,
        "--short-destination",
        short_destination,
        "--digest-cache",
        tmp_path / "digests.sqlite3",
    )
    assert reused.returncode == 0, reused.stderr
    assert full_destination.read_bytes() == full_source.read_bytes()
    assert short_destination.read_bytes() == short_source.read_bytes()

    wrong_lineage = run_helper(
        "reuse_busco_outputs.py",
        "--manifest",
        manifest,
        "--species",
        "Species_a",
        "--input",
        species_input,
        "--lineage",
        "metazoa_odb12",
        "--full-source",
        full_source,
        "--short-source",
        short_source,
        "--full-destination",
        full_destination,
        "--short-destination",
        short_destination,
    )
    assert wrong_lineage.returncode == 1

    original_stat = full_source.stat()
    full_source.write_text("BUSCO2\tComplete\tSpecies_a_gene1\n")
    os.utime(full_source, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    changed_content = run_helper(
        "reuse_busco_outputs.py",
        "--manifest",
        manifest,
        "--species",
        "Species_a",
        "--input",
        species_input,
        "--lineage",
        "eukaryota_odb12",
        "--full-source",
        full_source,
        "--short-source",
        short_source,
        "--full-destination",
        full_destination,
        "--short-destination",
        short_destination,
        "--digest-cache",
        tmp_path / "digests.sqlite3",
    )
    assert changed_content.returncode == 1


def test_digest_lookup_rechecks_only_candidate_hits(tmp_path, monkeypatch):
    spec = spec_from_file_location("digest_lookup_test", SUPPORT / "content_digest_cache.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    path = tmp_path / "file"
    path.write_bytes(b"abc")
    signature = (1, 2, 3, 4, 5)
    changed = (1, 2, 3, 4, 6)
    digest = hashlib.sha256(b"abc").hexdigest()
    cache = module.ContentDigestCache(tmp_path / "digests.sqlite3")
    try:
        monkeypatch.setattr(cache, "signature", lambda p: signature)
        cache.put("file_sha256", path, digest, 3)

        def lookup(key, sequence):
            observations = iter(sequence)
            monkeypatch.setattr(cache, "signature", lambda p: next(observations))
            result = cache.get(key, path)
            assert not list(observations)
            return result

        assert lookup("absent", [signature]) is None
        assert lookup("file_sha256", [changed]) is None
        assert lookup("file_sha256", [signature, changed]) is None
        assert lookup("file_sha256", [signature, signature]) == (digest, 3, None)
    finally:
        cache.close()


def test_family_fasta_normalizes_ids_and_rejects_collisions(tmp_path):
    import gzip
    source = tmp_path / "input.fa"
    source.write_text(">A_g+1 description\nATG\n>A_g_1\nNNN\n")
    database, index = tmp_path / "store.db", tmp_path / "index.json"
    sequence_store_module().build_store(database, index, [(source, "A")], 0, 0)
    patterns, output = tmp_path / "genes", tmp_path / "out.fa.gz"
    patterns.write_text("A_g+1\n")
    args = ["fasta_sequence_store.py", "extract", "--database", database, "--pattern-file", patterns,
            "--family-ids", "--require-all", "--output", output, "--expected-count"]
    assert run_helper(*args, "1").returncode == 0
    assert gzip.decompress(output.read_bytes()) == b">A_g_1\nATG\n"
    assert run_helper(*args, "2").returncode != 0
    patterns.write_text("A_g+1\nA_g_1\n")
    failure = run_helper(*args, "2")
    assert failure.returncode != 0 and "duplicate normalized FASTA ID" in failure.stderr
