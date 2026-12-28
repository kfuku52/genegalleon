import hashlib
import json
import multiprocessing
import os
import shutil
import stat
import subprocess
import sys
import time
import zipfile
from pathlib import Path

import pytest

from workflow.support import artifact_provenance as PROVENANCE
from workflow.support import orthofinder_output_store as STORE
from workflow.support import species_tree_output_store as SPECIES
from workflow.support import workspace_output_storage as WORKSPACE
from workflow.support.shared_namespace_lock import namespace_lock


def result(tmp_path):
    root = tmp_path / "workspace/output/orthofinder"
    root.mkdir(parents=True)
    (root / "Log.txt").write_text("2026-08-03: OrthoFinder run completed\n")
    for name in STORE.MANAGED_DIRECTORIES:
        raw = root / name
        (raw / "empty").mkdir(parents=True)
        for og in ("OG0000001", "OG9999999"):
            (raw / (og + ".fa")).write_text(">Species_gene\nACGT--ACGT\n")
        os.chmod(raw / "OG9999999.fa", 0o640)
        os.utime(raw / "OG9999999.fa", ns=(1700000000123456789, 1700000000123456789))
    tables = root / "Orthogroups_filtered/Orthogroups.GeneCount.selected.tsv"
    tables.parent.mkdir()
    tables.write_text("Orthogroup\tTotal\nOG0000001\t1\n")
    return root


def _run_cli(root, operation, *options):
    return subprocess.run(
        [sys.executable, STORE.__file__, operation, "--root", str(root), *options],
        capture_output=True, text=True, timeout=15,
    )


def _assert_cli_error(completed, message):
    assert completed.returncode == 1, completed.stderr
    assert not completed.stdout
    assert len(completed.stderr.splitlines()) == 1, completed.stderr
    assert "Traceback" not in completed.stderr
    assert message in completed.stderr


@pytest.mark.parametrize("operation", ["pack", "materialize", "verify", "status"])
@pytest.mark.parametrize("kind", ["missing", "file"])
def test_cli_rejects_invalid_root_without_creating_lock_paths(tmp_path, operation, kind):
    root = tmp_path / "output" / "orthofinder"
    if kind == "file":
        root.parent.mkdir()
        root.write_bytes(b"unchanged")

    completed = _run_cli(root, operation)
    _assert_cli_error(completed, str(root))
    assert "--root" in completed.stderr and "directory" in completed.stderr
    if kind == "file":
        assert root.read_bytes() == b"unchanged"
        assert list(root.parent.iterdir()) == [root]
    else:
        assert not root.parent.exists()


@pytest.mark.parametrize("operation", ["pack", "materialize", "verify", "status"])
def test_cli_allows_absent_managed_directories_in_existing_root(tmp_path, operation):
    root = tmp_path / "orthofinder"
    root.mkdir()
    completed = _run_cli(root, operation)
    assert completed.returncode == 0, completed.stderr
    report = json.loads(completed.stdout)
    assert report["elapsed_seconds"] >= 0
    if operation == "verify":
        assert report["directories"] == []
    else:
        assert [(row["directory"], row["state"]) for row in report["directories"]] == [
            (name, "absent") for name in STORE.MANAGED_DIRECTORIES
        ]
    assert not list(root.iterdir())


@pytest.mark.parametrize(("log", "message"), [(b"still running\n", "completed"), (b"\xff", "decode")])
def test_cli_pack_reports_unusable_log_without_packing(tmp_path, log, message):
    root = result(tmp_path)
    (root / "Log.txt").write_bytes(log)
    raw = root / "Orthogroup_Sequences/OG0000001.fa"
    original = raw.read_bytes()
    completed = _run_cli(root, "pack")
    _assert_cli_error(completed, message)
    assert str(root / "Log.txt") in completed.stderr
    assert raw.read_bytes() == original
    assert not list(root.rglob("*.zip"))


@pytest.mark.parametrize(("operation", "workers"), [("pack", "0"), ("materialize", "5")])
def test_cli_rejects_invalid_worker_count_before_locking(tmp_path, operation, workers):
    root = result(tmp_path)
    _assert_cli_error(_run_cli(root, operation, "--workers", workers), "--workers")
    assert list(root.parent.iterdir()) == [root]


@pytest.mark.parametrize("operation", ["pack", "materialize", "verify", "status"])
def test_cli_reports_corrupt_archive(tmp_path, operation):
    root = tmp_path / "orthofinder"
    root.mkdir()
    archive = root / "Orthogroup_Sequences.zip"
    archive.write_bytes(b"broken")
    _assert_cli_error(_run_cli(root, operation), str(archive))
    assert archive.read_bytes() == b"broken"
    assert list(root.iterdir()) == [archive]


@pytest.mark.parametrize("problem", ["gate", "marker"])
def test_cli_reports_lock_and_filesystem_errors(tmp_path, problem):
    root = result(tmp_path)
    lock = STORE.lock_path(root)
    if problem == "gate":
        path = Path(str(lock) + ".namespace-v1") / "gate"
        path.parent.mkdir()
        path.touch()
    else:
        path = lock
        path.mkdir()
    _assert_cli_error(_run_cli(root, "pack"), str(path))
    assert path.exists()
    assert not list(root.rglob("*.zip"))


def _run_with_interval(root, operation, interval):
    return _run_cli(root, operation, "--directory", "Orthogroup_Sequences", f"--progress-interval={interval}")


@pytest.mark.parametrize(
    ("operation", "interval"),
    [
        ("pack", "nan"), ("pack", "inf"), ("pack", "-inf"), ("pack", "-0.5"),
        ("materialize", "nan"), ("verify", "inf"), ("status", "-0.5"),
    ],
)
def test_cli_rejects_invalid_progress_interval(tmp_path, operation, interval):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences/OG0000001.fa"
    original = raw.read_bytes()
    completed = _run_with_interval(root, operation, interval)

    assert completed.returncode == 2
    assert not completed.stdout
    assert len(completed.stderr.splitlines()) == 1 and "--progress-interval" in completed.stderr
    assert raw.read_bytes() == original
    assert not (root / "Orthogroup_Sequences.zip").exists()
    assert list(root.parent.iterdir()) == [root]


@pytest.mark.parametrize("interval", ["0", "0.25", "1e300"])
def test_pack_accepts_valid_progress_interval(tmp_path, interval):
    root = result(tmp_path)
    completed = _run_with_interval(root, "pack", interval)
    assert completed.returncode == 0, completed.stderr
    assert (root / "Orthogroup_Sequences.zip").is_file()


@pytest.mark.parametrize("workers", [1, 2, 4])
def test_lossless_all_og_roundtrip_and_logical_provenance(tmp_path, workers):
    root = result(tmp_path)
    with STORE.storage_lock(root):
        pass
    before = PROVENANCE.sha256_path(root)
    core_before = PROVENANCE.sha256_path(root / "core")
    output_before = PROVENANCE.sha256_path(root.parent)
    original = {
        str(p.relative_to(root)): (p.read_bytes(), p.stat().st_mode & 0o777, p.stat().st_mtime_ns)
        for p in root.rglob("*")
        if p.is_file()
    }
    STORE.convert(root, workers=workers)
    assert PROVENANCE.sha256_path(root) == before
    assert PROVENANCE.sha256_path(root / "core") == core_before
    assert PROVENANCE.sha256_path(root.parent) == output_before
    for name in STORE.MANAGED_DIRECTORIES:
        assert not (root / name).exists()
        with STORE.open_binary(root, name + "/OG9999999.fa") as handle:
            assert handle.read() == b">Species_gene\nACGT--ACGT\n"
        data = STORE.archive_records(root, name, deep=True)
        assert len(data["files"]) == 2
    with STORE.materialized_directory(root, "core/Orthogroup_Sequences", tmp_path) as native:
        member = native / "OG9999999.fa"
        assert (member.read_bytes(), stat.S_IMODE(member.stat().st_mode), member.stat().st_mtime_ns) == original[
            "core/Orthogroup_Sequences/OG9999999.fa"
        ]
        assert (native / "empty").is_dir()
    assert not native.exists()
    STORE.convert(root, to="raw", workers=workers)
    assert PROVENANCE.sha256_path(root) == before
    for relative, metadata in original.items():
        p = root / relative
        assert (p.read_bytes(), p.stat().st_mode & 0o777, p.stat().st_mtime_ns) == metadata
    assert not list(root.rglob("*.zip"))


def test_workspace_staged_conversion_dry_run_and_deep_audit(tmp_path):
    root = result(tmp_path)
    base = [
        "convert",
        "--workspace",
        str(root.parents[1]),
        "--target",
        "orthofinder",
        "--to",
        "zip",
        "--orthofinder-directory",
        "Orthogroup_Sequences",
        "--workers",
        "2",
    ]
    code, report, _, _ = WORKSPACE.run(WORKSPACE.build_parser().parse_args(base + ["--dry-run"]))
    assert code == 0 and report["targets"][0]["status"] == "dry-run"
    assert not list(root.rglob("*.zip"))
    code, report, _, _ = WORKSPACE.run(WORKSPACE.build_parser().parse_args(base))
    assert code == 0 and report["totals"]["file_reduction"] == 1
    assert (root / "MultipleSequenceAlignments/OG9999999.fa").is_file()
    code, report, _, _ = WORKSPACE.run(
        WORKSPACE.build_parser().parse_args(
            ["audit", "--workspace", str(root.parents[1]), "--target", "orthofinder", "--verification", "deep"]
        )
    )
    assert code == 0 and report["targets"][0]["verification"]["zip_files"] == 1


def test_interrupted_deletion_resumes_only_verified_remaining_members(tmp_path, monkeypatch):
    root = result(tmp_path)
    before = PROVENANCE.sha256_path(root)
    unlink = Path.unlink

    def interrupt(path, *args, **kwargs):
        if path.name == "OG9999999.fa":
            raise OSError("interrupted deletion")
        return unlink(path, *args, **kwargs)

    with monkeypatch.context() as scoped:
        scoped.setattr(Path, "unlink", interrupt)
        with pytest.raises(OSError, match="interrupted"):
            STORE.convert(root, directories=["Orthogroup_Sequences"])
    assert (root / "Orthogroup_Sequences.zip").is_file()
    assert not (root / "Orthogroup_Sequences/OG0000001.fa").exists()
    with pytest.raises(STORE.OrthoFinderStorageError, match="Incomplete conversion"):
        STORE.logical_records(root)
    STORE.convert(root)
    assert PROVENANCE.sha256_path(root) == before


@pytest.fixture(params=["orthofinder", "species_tree"])
def pack_target(request, tmp_path):
    if request.param == "orthofinder":
        root = result(tmp_path)
        raw = root / "Orthogroup_Sequences"

        def pack():
            STORE.convert(root, directories=[raw.name])

        return raw, pack, STORE.OrthoFinderStorageError

    root = tmp_path / "species_tree"
    raw = root / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    (raw / "one.nwk").write_bytes(b"(A,B);")
    (raw / "two.nwk").write_bytes(b"(C,D);")

    def pack():
        SPECIES.pack_directory(root, raw.name)

    return raw, pack, SPECIES.SpeciesTreeArchiveError


def test_pack_rejects_replaced_partial_at_file_sync(pack_target, monkeypatch):
    raw, pack, error = pack_target
    archive = raw.with_suffix(".zip")
    fsync = os.fsync
    competing = raw.parent / "competing.zip"
    competing.write_bytes(b"unrelated")
    inode = competing.stat().st_ino

    def replace_partial(fd):
        fsync(fd)
        if stat.S_ISREG(os.fstat(fd).st_mode):
            partial, = raw.parent.glob(f".{archive.name}.partial.*")
            competing.replace(partial)

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "fsync", replace_partial)
        with pytest.raises(error, match="changed during publication"):
            pack()

    partial, = raw.parent.glob(f".{archive.name}.partial.*")
    assert partial.lstat().st_ino == inode and partial.read_bytes() == b"unrelated"
    assert raw.is_dir() and not archive.exists()
    partial.rename(competing)
    pack()
    assert archive.is_file() and not raw.exists()


@pytest.mark.parametrize("conflict", ["before_link", "after_link", "replace_at_sync", "rewrite_at_sync"])
def test_pack_preserves_raw_and_competing_archive(pack_target, monkeypatch, conflict):
    raw, pack, error = pack_target
    archive = raw.with_suffix(".zip")
    originals = {p: (STORE._signature(p.lstat()), p.read_bytes()) for p in raw.iterdir() if p.is_file()}
    competing = raw.parent / "competing.zip"
    with zipfile.ZipFile(competing, "x") as other:
        other.writestr("unrelated", b"keep me")
    expected = competing.read_bytes()
    inode = competing.stat().st_ino
    link, fsync = os.link, os.fsync

    def race_link(source, destination, **kwargs):
        nonlocal expected, inode
        if Path(destination) == archive and conflict == "before_link":
            competing.rename(archive)
        link(source, destination, **kwargs)
        if Path(destination) == archive and conflict == "after_link":
            # Even a copy with matching mode, size and mtime is a different inode.
            shutil.copy2(archive, competing)
            expected = competing.read_bytes()
            inode = competing.stat().st_ino
            competing.replace(archive)

    def race_sync(fd):
        nonlocal expected, inode
        fsync(fd)
        if not stat.S_ISDIR(os.fstat(fd).st_mode) or not archive.exists() or not raw.exists():
            return
        if conflict == "replace_at_sync":
            competing.replace(archive)
        elif conflict == "rewrite_at_sync":
            before = archive.stat()
            inode = before.st_ino
            expected = b"!" * before.st_size
            archive.write_bytes(expected)
            # Advance ctime even on filesystems with coarse clock ticks.
            for _ in range(200):
                os.utime(archive, ns=(before.st_atime_ns, before.st_mtime_ns))
                if archive.stat().st_ctime_ns != before.st_ctime_ns:
                    break
                time.sleep(0.01)
            else:
                pytest.fail("filesystem did not advance ctime")

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "link", race_link)
        scoped.setattr(os, "fsync", race_sync)
        with pytest.raises(error):
            pack()

    assert archive.lstat().st_ino == inode and archive.read_bytes() == expected
    assert not list(raw.parent.glob(f".{archive.name}.partial.*"))
    for path, (signature, content) in originals.items():
        assert STORE._signature(path.lstat()) == signature and path.read_bytes() == content

    saved = archive.rename(raw.parent / "saved.zip")
    pack()
    assert saved.read_bytes() == expected and not raw.exists()
    with zipfile.ZipFile(archive) as packed:
        for path, (_, content) in originals.items():
            assert packed.read(f"{raw.name}/{path.name}") == content


def test_changed_source_after_zip_publication_preserves_raw_and_zip(tmp_path, monkeypatch):
    root = result(tmp_path)
    retire = STORE._retire

    def changed(raw, data, **kwargs):
        source = raw / "OG9999999.fa"
        before = source.stat()
        source.write_bytes(b"x" * before.st_size)
        os.utime(source, ns=(before.st_atime_ns, before.st_mtime_ns))
        return retire(raw, data, **kwargs)

    with monkeypatch.context() as scoped:
        scoped.setattr(STORE, "_retire", changed)
        with pytest.raises(STORE.OrthoFinderStorageError, match="differs"):
            STORE.convert(root, directories=["Orthogroup_Sequences"])
    assert (root / "Orthogroup_Sequences/OG0000001.fa").exists()
    with pytest.raises(STORE.OrthoFinderStorageError, match="differs"):
        STORE.convert(root, directories=["Orthogroup_Sequences"])


@pytest.mark.parametrize("problem", ["incomplete", "symlink", "unmarked", "extra-directory"])
def test_unsafe_sources_and_conflicts_never_delete_input(tmp_path, problem):
    root = result(tmp_path)
    source = root / "Orthogroup_Sequences/OG9999999.fa"
    if problem == "incomplete":
        (root / "Log.txt").write_text("OrthoFinder running\n")
    elif problem == "symlink":
        source.unlink()
        source.symlink_to(root / "Log.txt")
    elif problem == "extra-directory":
        STORE.convert(root, directories=["Orthogroup_Sequences"])
        source.parent.mkdir()
        (source.parent / "new-empty-directory").mkdir()
    else:
        with zipfile.ZipFile(root / "Orthogroup_Sequences.zip", "w") as archive:
            archive.writestr("foo", "bar")
    with pytest.raises(STORE.OrthoFinderStorageError):
        STORE.convert(root, directories=["Orthogroup_Sequences"])
    assert source.exists() or source.is_symlink() or (source.parent / "new-empty-directory").exists()


@pytest.mark.parametrize("problem", ["sha", "traversal", "duplicate", "noncanonical", "missing-parent", "collision"])
def test_zip_payload_and_manifest_validation(tmp_path, problem):
    root = result(tmp_path)
    STORE.convert(root, directories=["Orthogroup_Sequences"])
    path = root / "Orthogroup_Sequences.zip"
    with zipfile.ZipFile(path) as archive:
        values = {info.filename: archive.read(info) for info in archive.infolist()}
    data = json.loads(values[STORE.MANIFEST])
    if problem == "sha":
        data["files"][0]["sha256"] = "0" * 64
    elif problem == "traversal":
        data["files"][0]["path"] = "../escape"
    elif problem == "duplicate":
        data["files"].append(data["files"][0])
    elif problem == "collision":
        row = data["files"][0]
        data["directories"].append({key: row[key] for key in ("path", "mode", "mtime_ns")})
    else:
        row = data["files"][0]
        original = row["path"]
        row["path"] = ("empty//" if problem == "noncanonical" else "empty/missing/") + original
        values["Orthogroup_Sequences/" + row["path"]] = values.pop("Orthogroup_Sequences/" + original)
    values[STORE.MANIFEST] = json.dumps(data).encode()
    with zipfile.ZipFile(path, "w") as archive:
        for name, value in values.items():
            archive.writestr(name, value)
        archive.comment = STORE.MARKER + b"Orthogroup_Sequences"
    with pytest.raises(STORE.OrthoFinderStorageError):
        STORE.archive_records(root, "Orthogroup_Sequences", deep=True)
    with pytest.raises(STORE.OrthoFinderStorageError):
        with STORE.materialized_directory(root, "Orthogroup_Sequences", tmp_path):
            pytest.fail("invalid archive was exposed to the caller")
    assert not list(tmp_path.glob("gg-orthofinder-*"))
    with pytest.raises(STORE.OrthoFinderStorageError):
        STORE.convert(root, to="raw", directories=["Orthogroup_Sequences"])
    assert path.exists() and not (root / "Orthogroup_Sequences").exists()


def test_lock_is_project_local_and_blocks_a_second_writer(tmp_path):
    root = result(tmp_path)
    other = result(tmp_path / "other")
    with STORE.storage_lock(root):
        with namespace_lock(STORE.lock_path(root), exclusive=True, nonblocking=True) as acquired:
            assert not acquired
        STORE.convert(other, directories=["Orthogroup_Sequences"])


def test_quota_preflight_includes_concurrent_directories(tmp_path):
    root = result(tmp_path)
    args = WORKSPACE.build_parser().parse_args(
        [
            "convert",
            "--workspace",
            str(root.parents[1]),
            "--target",
            "orthofinder",
            "--to",
            "zip",
            "--workers",
            "4",
            "--available-bytes",
            "2000000",
            "--dry-run",
        ]
    )
    code, report, _, _ = WORKSPACE.run(args)
    assert code == 1 and not report["quota_plan"]["sufficient"]
    assert not list(root.rglob("*.zip"))


def test_existing_directory_provenance_remains_current_after_conversion(tmp_path):
    root = result(tmp_path)
    workspace = root.parents[1]
    output = workspace / "summary.tsv"
    output.write_text("unchanged summary\n")
    args = [
        "--manifest",
        str(workspace / "summary.json"),
        "--step",
        "csubst_site",
        "--family-id",
        "orthogroup",
        "--logical-root",
        str(workspace / "output/.gg_global_artifacts"),
        "--workspace-root",
        str(workspace),
        "--input",
        f"orthofinder={root}",
        "--output",
        f"summary={output}",
    ]
    cli = Path(PROVENANCE.__file__)
    record = subprocess.run([sys.executable, str(cli), "record", *args], capture_output=True, text=True)
    assert record.returncode == 0, record.stderr
    manifest = (workspace / "summary.json").read_bytes()
    STORE.convert(root)
    current = subprocess.run([sys.executable, str(cli), "needs-run", *args], capture_output=True, text=True)
    assert current.returncode == 1, current.stdout + current.stderr
    assert (workspace / "summary.json").read_bytes() == manifest


def test_zip64_member_count_above_classic_zip_limit(tmp_path):
    root = tmp_path / "orthofinder"
    raw = root / "Orthogroup_Sequences"
    raw.mkdir(parents=True)
    (root / "Log.txt").write_text("OrthoFinder run completed\n")
    for index in range(65536):
        (raw / f"OG{index:07d}.fa").touch()
    STORE.convert(root, directories=["Orthogroup_Sequences"])
    data = STORE.archive_records(root, "Orthogroup_Sequences", deep=True)
    assert len(data["files"]) == 65536 and not raw.exists()
    with zipfile.ZipFile(root / "Orthogroup_Sequences.zip") as archive:
        assert len(archive.infolist()) == 65537


def test_logical_digest_keeps_path_component_order_for_prefix_collisions(tmp_path):
    root = result(tmp_path)
    (root / "Orthogroups").mkdir()
    (root / "Orthogroups/table.tsv").write_text("table\n")
    (root / "Orthogroups.tsv").write_text("sibling with shared prefix\n")
    before = PROVENANCE.sha256_path(root)
    STORE.convert(root)
    assert PROVENANCE.sha256_path(root) == before


def test_logical_records_scan_once_or_reuse_supplied_children(tmp_path, monkeypatch):
    root = result(tmp_path)
    STORE.convert(root, directories=["Orthogroup_Sequences"])
    children = sorted(root.rglob("*"))
    directories = [root, *(path for path in children if path.is_dir())]
    scandir = os.scandir
    scans = []

    def count_scan(path):
        scans.append(Path(path))
        return scandir(path)

    monkeypatch.setattr(os, "scandir", count_scan)
    records = STORE.logical_records(root)
    assert any(name == "Orthogroup_Sequences/OG0000001.fa" for name, _, _ in records)
    assert sorted(scans) == directories
    scans.clear()
    assert STORE.logical_records(root, children=children) == records
    assert STORE.logical_records(root, children=[]) is None
    assert scans == []


def _mixed_result(tmp_path):
    root = result(tmp_path)
    STORE.convert(root, directories=["Orthogroup_Sequences"])
    return root


@pytest.mark.parametrize("error", [FileNotFoundError, PermissionError])
def test_logical_records_propagates_ordinary_stat_failure(tmp_path, monkeypatch, error):
    root = _mixed_result(tmp_path)
    children = STORE.strict_descendants(root)
    ordinary = root / "Log.txt"
    if error is FileNotFoundError:
        ordinary.unlink()
    else:
        original_lstat = Path.lstat

        def denied(path):
            if path == ordinary:
                raise PermissionError(str(path))
            return original_lstat(path)

        monkeypatch.setattr(Path, "lstat", denied)

    with pytest.raises(error, match="Log.txt"):
        STORE.logical_records(root, children=children)


def test_logical_records_checks_ordinary_members_once_after_observation(tmp_path, monkeypatch):
    root = _mixed_result(tmp_path)
    archive = root / "Orthogroup_Sequences.zip"
    ordinary = root / "Log.txt"
    directory = root / "core"
    children = [ordinary, directory, archive]
    visits, stats, opens = [], [], []
    original_open = os.open

    def observe(path):
        visits.append(path)
        if path == ordinary:
            path.write_bytes(b"fresh")

    def count_stat(operation, *, follows_links):
        def tracked(path, *args, **kwargs):
            if path in (ordinary, directory):
                stats.append((path, kwargs.get("follow_symlinks", follows_links)))
            return operation(path, *args, **kwargs)

        return tracked

    def record_open(path, flags, *args, **kwargs):
        if path in (ordinary, archive):
            opens.append((path, flags))
        return original_open(path, flags, *args, **kwargs)

    # Path.lstat uses either os.lstat or os.stat(follow_symlinks=False) across Python versions.
    monkeypatch.setattr(os, "lstat", count_stat(os.lstat, follows_links=False))
    monkeypatch.setattr(os, "stat", count_stat(os.stat, follows_links=True))
    monkeypatch.setattr(os, "open", record_open)
    rows = STORE.logical_records(root, children=children, observe=observe)
    assert visits == [archive, *children]
    assert stats == [(ordinary, False), (directory, False)]
    assert [path for path, _ in opens] == [archive, ordinary, archive]
    assert all(flags & os.O_NONBLOCK and flags & os.O_NOFOLLOW for _, flags in opens)
    assert rows[0] == ("Log.txt", hashlib.sha256(b"fresh").hexdigest(), 5)
    assert len(rows) == 3


def test_logical_records_preserves_unmarked_zips_and_rejects_symlinks(tmp_path):
    root = _mixed_result(tmp_path)
    invalid = root / "Gene_Trees.zip"
    invalid.write_bytes(b"not a zip")
    unmarked = root / "Orthologues.zip"
    with zipfile.ZipFile(unmarked, "w") as archive:
        archive.writestr("ordinary", b"contents")
    rows = STORE.logical_records(root)
    for path in (invalid, unmarked):
        payload = path.read_bytes()
        assert (path.name, hashlib.sha256(payload).hexdigest(), len(payload)) in rows
    (root / "link").symlink_to(invalid)
    with pytest.raises(STORE.OrthoFinderStorageError, match="Symlinked provenance member"):
        STORE.logical_records(root)


def test_logical_records_rejects_archive_replaced_during_read(tmp_path, monkeypatch):
    root = _mixed_result(tmp_path)
    read_members = STORE._logical_members

    def replace_after_read(archive, path, name):
        rows = read_members(archive, path, name)
        (root / "Log.txt").replace(path)
        return rows

    monkeypatch.setattr(STORE, "_logical_members", replace_after_read)
    with pytest.raises(STORE.OrthoFinderStorageError, match="changed"):
        STORE.logical_records(root, children=[root / "Orthogroup_Sequences.zip"])


def _check_fifo_replacement(root, case):
    archive = root / "Orthogroup_Sequences.zip"
    ordinary = root / "Log.txt"
    if case == "archive":
        visits = []

        def replace_on_second_visit(path):
            visits.append(path)
            if visits == [archive, archive]:
                path.unlink()
                os.mkfifo(path)

        with pytest.raises(STORE.OrthoFinderStorageError):
            STORE.logical_records(root, children=[archive, ordinary], observe=replace_on_second_visit)
        assert visits == [archive, archive]
        with pytest.raises(STORE.OrthoFinderStorageError):
            with STORE.open_binary(root, "Orthogroup_Sequences/OG0000001.fa"):
                pytest.fail("opened an archive replaced by a FIFO")
    else:
        before = ordinary.lstat()
        ordinary.unlink()
        os.mkfifo(ordinary)
        with pytest.raises(STORE.OrthoFinderStorageError):
            with STORE._source(ordinary, before):
                pytest.fail("exposed a FIFO replacing a regular source")
        with pytest.raises(STORE.OrthoFinderStorageError):
            with STORE._source(ordinary, ordinary.lstat()):
                pytest.fail("accepted a nonregular expected source")
        rows = STORE.logical_records(root, children=[ordinary, archive])
        assert len(rows) == 2 and all(name.startswith("Orthogroup_Sequences/") for name, _, _ in rows)


def _run_bounded(target, *args):
    # A FIFO open can block even a worker thread that convert waits for on exit.
    process = multiprocessing.get_context("spawn").Process(target=target, args=args)
    process.start()
    process.join(timeout=10)
    if process.is_alive():
        process.kill()
        process.join()
        pytest.fail(f"Blocked opening a FIFO in {target.__name__}")
    assert process.exitcode == 0


@pytest.mark.parametrize("case", ["source", "archive"])
def test_fifo_replacement_cannot_block_inspection(tmp_path, case):
    _run_bounded(_check_fifo_replacement, _mixed_result(tmp_path), case)


def test_orthofinder_conversion_does_not_require_an_unrelated_selected_catalog(tmp_path):
    root = result(tmp_path)
    (root / "Orthogroups.GeneCount.selected.tsv").write_text("a different selected catalog\n")
    args = WORKSPACE.build_parser().parse_args([
        "convert", "--workspace", str(root.parents[1]), "--target", "orthofinder", "--to", "zip", "--dry-run",
    ])
    code, report, _, _ = WORKSPACE.run(args)
    assert code == 0 and report["targets"][0]["status"] == "dry-run"


@pytest.mark.parametrize("to", ["zip", "raw"])
def test_directory_sync_failure_preserves_recovery_data(tmp_path, monkeypatch, to):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences"
    archive = raw.with_suffix(".zip")
    if to == "raw":
        STORE.convert(root, directories=[raw.name])
    fsync = os.fsync

    def fail_directory_sync(fd):
        if stat.S_ISDIR(os.fstat(fd).st_mode):
            raise OSError("directory sync failed")
        return fsync(fd)

    monkeypatch.setattr(os, "fsync", fail_directory_sync)
    with pytest.raises(OSError, match="directory sync failed"):
        STORE.convert(root, to=to, directories=[raw.name])
    assert archive.is_file() and (raw / "OG9999999.fa").is_file()


def test_restore_syncs_nested_directory_entries_before_removing_zip(tmp_path, monkeypatch):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences"
    (raw / "nested").mkdir()
    (raw / "nested/member.fa").write_text(">gene\nACGT\n")
    STORE.convert(root, directories=[raw.name])
    synced = set()
    fsync, unlink = os.fsync, Path.unlink

    def record_sync(fd):
        if stat.S_ISDIR(os.fstat(fd).st_mode):
            synced.add(os.fstat(fd).st_ino)
        return fsync(fd)

    def check_commit(path, *args, **kwargs):
        if path == raw.with_suffix(".zip"):
            assert {p.stat().st_ino for p in [raw, raw / "nested", raw / "empty", raw.parent]} <= synced
        return unlink(path, *args, **kwargs)

    monkeypatch.setattr(os, "fsync", record_sync)
    monkeypatch.setattr(Path, "unlink", check_commit)
    STORE.convert(root, to="raw", directories=[raw.name])


def test_changed_directory_mode_is_not_discarded_by_retirement(tmp_path, monkeypatch):
    root = result(tmp_path)
    retire = STORE._retire

    def changed(raw, data, **kwargs):
        (raw / "empty").chmod(0o750)
        return retire(raw, data, **kwargs)

    monkeypatch.setattr(STORE, "_retire", changed)
    with pytest.raises(STORE.OrthoFinderStorageError, match="metadata"):
        STORE.convert(root, directories=["Orthogroup_Sequences"])
    assert (root / "Orthogroup_Sequences/empty").stat().st_mode & 0o777 == 0o750
    assert (root / "Orthogroup_Sequences/OG9999999.fa").is_file()


@pytest.mark.parametrize("name", STORE.MANAGED_DIRECTORIES)
def test_managed_logical_directory_digest_accepts_versioned_manifest(tmp_path, name):
    root = result(tmp_path)
    before = PROVENANCE.raw_or_zip_directory_digest(root / name)
    STORE.convert(root, directories=[name])
    assert PROVENANCE.raw_or_zip_directory_digest(root / name) == before


@pytest.mark.parametrize("bad_data", [[], {"schema_version": 1, "directory": "Orthogroup_Sequences", "files": None}])
def test_invalid_manifest_types_fail_with_storage_error(tmp_path, bad_data):
    root = result(tmp_path)
    path = root / "Orthogroup_Sequences.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(STORE.MANIFEST, json.dumps(bad_data))
        archive.comment = STORE.MARKER + b"Orthogroup_Sequences"
    with pytest.raises(STORE.OrthoFinderStorageError, match="Invalid"):
        STORE.archive_records(root, "Orthogroup_Sequences")
    assert (root / "Orthogroup_Sequences/OG9999999.fa").is_file()


def test_parallel_backend_checks_combined_temporary_space(tmp_path):
    root = result(tmp_path)
    with pytest.raises(STORE.OrthoFinderStorageError, match="Insufficient temporary space"):
        STORE.convert(root, workers=4, available_bytes=2_000_000)
    assert not list(root.rglob("*.zip"))


def test_empty_raw_directory_still_requires_completed_run_in_dry_run(tmp_path):
    root = tmp_path / "workspace/output/orthofinder"
    (root / "Orthogroup_Sequences").mkdir(parents=True)
    args = WORKSPACE.build_parser().parse_args([
        "convert", "--workspace", str(root.parents[1]), "--target", "orthofinder", "--to", "zip", "--dry-run",
    ])
    code, report, _, _ = WORKSPACE.run(args)
    assert code == 1 and "completed" in report["targets"][0]["error"]


@pytest.mark.parametrize("directory", [None, "Orthogroup_Sequences"])
def test_native_child_can_convert_without_releasing_its_parent_fence(tmp_path, directory):
    root = result(tmp_path)
    options = ("--directory", directory) if directory else ()
    expected = (directory,) if directory else STORE.MANAGED_DIRECTORIES
    with STORE.storage_lock(root):
        owner = STORE.inspect_lock(STORE.lock_path(root))["exclusive"]
        child = _run_cli(root, "pack", *options, "--producer-lock-token", owner["token"])
        assert child.returncode == 0, child.stderr
        rows = json.loads(child.stdout)["directories"]
        assert [(row["directory"], row["state"]) for row in rows] == [(name, "archived") for name in expected]
        assert STORE.inspect_lock(STORE.lock_path(root))["exclusive"] == owner
        child = _run_cli(root, "pack", *options, "--producer-lock-token", "f" * 32)
        _assert_cli_error(child, "ownership")
        assert STORE.inspect_lock(STORE.lock_path(root))["exclusive"] == owner
        with pytest.raises(STORE.OrthoFinderStorageError, match="ownership"):
            STORE.convert(root, producer_lock_token=owner["token"])


def test_interrupted_restore_resumes_and_keeps_zip_until_full_verification(tmp_path, monkeypatch):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences"
    STORE.convert(root, directories=[raw.name])
    link = os.link

    def interrupt(source, target, **kwargs):
        if Path(target).name == "OG9999999.fa":
            raise OSError("restore interrupted")
        return link(source, target, **kwargs)

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "link", interrupt)
        with pytest.raises(OSError, match="restore interrupted"):
            STORE.convert(root, to="raw", directories=[raw.name])
    assert (raw / "OG0000001.fa").is_file() and raw.with_suffix(".zip").is_file()
    STORE.convert(root, to="raw", directories=[raw.name])
    assert (raw / "OG9999999.fa").is_file() and not raw.with_suffix(".zip").exists()


def _check_restore_reopen(raw, replacement):
    space = STORE._space

    def replace_after_validation(*args):
        space(*args)
        replacement.replace(raw.with_suffix(".zip"))

    def unexpected_extraction(*args, **kwargs):
        pytest.fail("started extraction after the recovery ZIP was replaced")

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(STORE, "_space", replace_after_validation)
        patch.setattr(STORE, "_extract_tree", unexpected_extraction)
        with pytest.raises((STORE.OrthoFinderStorageError, OSError)):
            STORE.convert(raw.parent, to="raw", directories=[raw.name])


@pytest.mark.parametrize("kind", ["copy", "symlink", "fifo"])
@pytest.mark.parametrize("partial", [False, True], ids=["absent", "partial"])
def test_restore_rejects_replacement_before_extraction_and_retries(tmp_path, kind, partial):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences"
    first, second = raw / "OG0000001.fa", raw / "OG9999999.fa"
    expected = {path: path.read_bytes() for path in (first, second)}
    if partial:
        shutil.copy2(first, tmp_path / first.name)
    STORE.convert(root, directories=[raw.name])
    if partial:
        raw.mkdir()
        (tmp_path / first.name).rename(first)
        existing = STORE._signature(first.lstat())

    archive = raw.with_suffix(".zip")
    original = tmp_path / "original.zip"
    original.hardlink_to(archive)
    payload = archive.read_bytes()
    replacement = tmp_path / "replacement"
    if kind == "copy":
        shutil.copy2(archive, replacement)
    elif kind == "symlink":
        replacement.symlink_to(original)
    else:
        os.mkfifo(replacement)
    before = replacement.lstat()

    _run_bounded(_check_restore_reopen, raw, replacement)
    assert os.path.samestat(before, archive.lstat())
    if kind == "copy":
        assert archive.read_bytes() == payload
    elif kind == "symlink":
        assert archive.readlink() == original
    assert original.read_bytes() == payload
    assert not list(root.glob(f".{raw.name}.restore.*"))
    if partial:
        assert list(raw.iterdir()) == [first]
        assert STORE._signature(first.lstat()) == existing and first.read_bytes() == expected[first]
    else:
        assert not raw.exists()

    archive.rename(replacement)
    original.rename(archive)
    STORE.convert(root, to="raw", directories=[raw.name])
    assert {path: path.read_bytes() for path in expected} == expected
    if partial:
        assert STORE._signature(first.lstat()) == existing
    assert (raw / "empty").is_dir() and not archive.exists()


def test_recovery_zip_replacement_during_retirement_never_deletes_source(tmp_path, monkeypatch):
    root = result(tmp_path)
    retire = STORE._retire

    def replaced(raw, data, **kwargs):
        path = raw.with_suffix(".zip")
        replacement = path.with_suffix(".replacement")
        replacement.write_bytes(path.read_bytes())
        os.replace(replacement, path)
        return retire(raw, data, **kwargs)

    monkeypatch.setattr(STORE, "_retire", replaced)
    with pytest.raises(STORE.OrthoFinderStorageError, match="Recovery archive changed"):
        STORE.convert(root, directories=["Orthogroup_Sequences"])
    assert (root / "Orthogroup_Sequences/OG0000001.fa").is_file()


def test_raw_change_during_restore_commit_preserves_recovery_zip(tmp_path, monkeypatch):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences"
    STORE.convert(root, directories=[raw.name])
    sync = STORE._sync_directory

    def changed(directory):
        if directory == raw:
            (raw / "OG9999999.fa").write_bytes(b"concurrent writer")
        return sync(directory)

    monkeypatch.setattr(STORE, "_sync_directory", changed)
    with pytest.raises(STORE.OrthoFinderStorageError, match="inventory changed"):
        STORE.convert(root, to="raw", directories=[raw.name])
    assert raw.with_suffix(".zip").is_file()


def test_audit_reports_leftover_restore_files(tmp_path):
    root = result(tmp_path)
    partial = root / ".Orthogroup_Sequences.restore.interrupted"
    partial.write_bytes(b"partial restored member")
    args = WORKSPACE.build_parser().parse_args([
        "audit", "--workspace", str(root.parents[1]), "--target", "orthofinder",
    ])
    code, report, _, _ = WORKSPACE.run(args)
    assert code == 1 and str(partial) in report["targets"][0]["preflight"]["partial_paths"]


def test_resumed_retirement_requires_a_durable_recovery_zip(tmp_path, monkeypatch):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences"
    with monkeypatch.context() as scoped:
        def interrupt(*args, **kwargs):
            raise OSError("retirement interrupted")
        scoped.setattr(STORE, "_retire", interrupt)
        with pytest.raises(OSError, match="retirement interrupted"):
            STORE.convert(root, directories=[raw.name])

    def fail_sync(path):
        raise OSError("recovery publication not synced")

    monkeypatch.setattr(STORE, "_sync_directory", fail_sync)
    with pytest.raises(OSError, match="not synced"):
        STORE.convert(root, directories=[raw.name])
    assert (raw / "OG9999999.fa").is_file() and raw.with_suffix(".zip").is_file()


@pytest.mark.parametrize("member", ["OG0000001.fa", "OG9999999.fa"])
def test_member_reader_rejects_mixed_raw_and_zip_sources(tmp_path, member):
    root = result(tmp_path)
    STORE.convert(root, directories=["Orthogroup_Sequences"])
    raw = root / "Orthogroup_Sequences"
    raw.mkdir()
    (raw / "OG9999999.fa").write_bytes(b"unverified raw member")
    with pytest.raises(STORE.OrthoFinderStorageError, match="Incomplete conversion"):
        with STORE.open_binary(root, raw.name + "/" + member):
            pytest.fail("mixed member was exposed")


def test_unmarked_zip_named_directory_remains_an_ordinary_provenance_tree(tmp_path):
    root = result(tmp_path)
    unrelated = root / "unrelated/Orthogroup_Sequences.zip"
    unrelated.mkdir(parents=True)
    (unrelated / "ordinary.txt").write_bytes(b"ordinary directory contents")
    before = PROVENANCE.sha256_path(root)
    STORE.convert(root)
    assert PROVENANCE.sha256_path(root) == before


def test_cached_logical_zip_digest_cannot_hide_a_new_raw_zip_conflict(tmp_path):
    root = result(tmp_path)
    raw = root / "Orthogroup_Sequences"
    contents = {p.name: p.read_bytes() for p in raw.glob("*.fa")}
    PROVENANCE.configure_digest_cache(tmp_path / "digests.sqlite")
    try:
        before = PROVENANCE.raw_or_zip_directory_digest(raw)
        STORE.convert(root, directories=[raw.name])
        assert PROVENANCE.raw_or_zip_directory_digest(raw) == before  # Populate the archive cache.
        raw.mkdir()
        for name, value in contents.items():
            (raw / name).write_bytes(value)
        with pytest.raises(PROVENANCE.ProvenanceError, match="Incomplete conversion"):
            PROVENANCE.raw_or_zip_directory_digest(raw)
    finally:
        PROVENANCE.configure_digest_cache(None)
