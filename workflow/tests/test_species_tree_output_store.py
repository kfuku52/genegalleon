from __future__ import annotations

import importlib.util
import json
import os
import re
import stat
import struct
import subprocess
import sys
import time
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
MODULE_PATH = REPO_ROOT / "workflow" / "support" / "species_tree_output_store.py"
WRAPPER_PATH = REPO_ROOT / "workflow" / "gg_species_tree_archive.sh"
CORE_PATH = REPO_ROOT / "workflow" / "core" / "gg_genome_evolution_core.sh"
PROGRESS_CORE_PATH = REPO_ROOT / "workflow" / "core" / "gg_progress_summary_core.sh"

SPEC = importlib.util.spec_from_file_location("species_tree_output_store", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
STORE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(STORE)


def _write_marked_archive(
    root: Path,
    name: str,
    members: list[tuple[zipfile.ZipInfo | str, bytes]],
) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    archive_path = root / f"{name}.zip"
    file_count = sum(
        not item.is_dir() if isinstance(item, zipfile.ZipInfo) else not item.endswith("/")
        for item, _ in members
    )
    directory_count = len(members) - file_count
    with zipfile.ZipFile(archive_path, "w") as archive:
        for member, data in members:
            archive.writestr(member, data)
        archive.comment = STORE._archive_comment(name, file_count, directory_count)
    return archive_path


def test_pack_and_materialize_visible_named_archive(tmp_path: Path, monkeypatch):
    root = tmp_path / "species_tree"
    raw = root / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")
    (raw / "nested").mkdir()
    (raw / "nested" / "BUSCO2.dna.nwk").write_text("(A,C);\n", encoding="utf-8")

    result = STORE.pack_directory(root, "single_copy_iqtree_dna")

    archive_path = root / "single_copy_iqtree_dna.zip"
    assert result == {
        "directory": "single_copy_iqtree_dna",
        "state": "archived",
        "files": 2,
    }
    assert archive_path.is_file()
    assert not raw.exists()
    with zipfile.ZipFile(archive_path) as archive:
        assert sorted(archive.namelist()) == [
            "single_copy_iqtree_dna/",
            "single_copy_iqtree_dna/BUSCO1.dna.nwk",
            "single_copy_iqtree_dna/nested/",
            "single_copy_iqtree_dna/nested/BUSCO2.dna.nwk",
        ]
        assert archive.comment.startswith(STORE.COMMENT_PREFIX)

    inventories = []
    validate = STORE._validated_members

    def count_inventory(archive, path, name):
        inventories.append(path)
        return validate(archive, path, name)

    monkeypatch.setattr(STORE, "_validated_members", count_inventory)
    restored = STORE.materialize_directory(root, "single_copy_iqtree_dna")
    assert inventories == [archive_path]

    assert restored["state"] == "raw"
    assert not archive_path.exists()
    assert (raw / "BUSCO1.dna.nwk").read_text(encoding="utf-8") == "(A,B);\n"
    assert (raw / "nested" / "BUSCO2.dna.nwk").read_text(encoding="utf-8") == "(A,C);\n"


@pytest.mark.parametrize("outside_link", [False, True])
def test_pack_and_materialize_hardlinks_across_directories(tmp_path: Path, outside_link: bool):
    raw = tmp_path / "single_copy_mafft"
    nested = raw / "sub"
    nested.mkdir(parents=True)
    paths = [raw / "a", nested / "first", nested / "second"]
    paths[0].write_bytes(b"original")
    for path in paths[1:]:
        path.hardlink_to(paths[0])
    outside = tmp_path / "outside"
    if outside_link:
        outside.hardlink_to(paths[0])
    original = paths[0].stat()

    result = STORE.pack_directory(tmp_path, raw.name)
    assert result == {"directory": raw.name, "state": "archived", "files": 3}
    assert not raw.exists()
    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 3
    STORE.materialize_directory(tmp_path, raw.name)
    assert not (tmp_path / f"{raw.name}.zip").exists()
    for path in paths:
        assert path.read_bytes() == b"original"
    if outside_link:
        assert os.path.samestat(outside.stat(), original)
        assert outside.stat().st_nlink == 1
        assert outside.read_bytes() == b"original"


def test_pack_hashes_twice_the_logical_bytes_with_hardlinks(tmp_path, monkeypatch):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    paths = [raw / name for name in ("a", "b", "c")]
    payload = b"before"
    paths[0].write_bytes(payload)
    for path in paths[1:]:
        path.hardlink_to(paths[0])

    sha256 = STORE.hashlib.sha256
    hashed_bytes = 0

    def counted_sha256():
        digest = sha256()

        def update(chunk):
            nonlocal hashed_bytes
            hashed_bytes += len(chunk)
            digest.update(chunk)

        return SimpleNamespace(update=update, hexdigest=digest.hexdigest)

    monkeypatch.setattr(STORE, "hashlib", SimpleNamespace(sha256=counted_sha256))
    STORE.pack_directory(tmp_path, raw.name)
    assert hashed_bytes == 2 * len(paths) * len(payload)


def test_pack_compares_each_hardlink_archive_digest(tmp_path, monkeypatch):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    first, second = raw / "a", raw / "b"
    first.write_bytes(b"before")
    second.hardlink_to(first)
    copy = STORE.shutil.copyfileobj

    def copy_different_bytes_for_second(source, destination, length):
        if source.name == str(second):
            destination.write(b"edited")
        else:
            copy(source, destination, length)

    monkeypatch.setattr(STORE.shutil, "copyfileobj", copy_different_bytes_for_second)
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed"):
        STORE.pack_directory(tmp_path, raw.name)

    assert first.read_bytes() == second.read_bytes() == b"before"
    assert not (tmp_path / f"{raw.name}.zip").exists()
    assert not list(tmp_path.glob(f".{raw.name}.zip.partial.*"))


def test_pack_and_materialize_through_root_symlink(tmp_path: Path):
    root = tmp_path / "species_tree"
    raw = root / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    source = raw / "BUSCO1.dna.nwk"
    source.write_bytes(b"(A,B);\n")
    alias = tmp_path / "alias"
    alias.symlink_to(root, target_is_directory=True)
    archive = root / f"{raw.name}.zip"

    assert STORE.pack_directory(alias, raw.name)["state"] == "archived"
    assert archive.is_file()
    assert not raw.exists()

    assert STORE.materialize_directory(alias, raw.name)["state"] == "raw"
    assert source.read_bytes() == b"(A,B);\n"
    assert not archive.exists()
    assert alias.is_symlink()
    assert alias.samefile(root)


def test_materialize_resolves_staging_root_once_and_checks_every_member(tmp_path, monkeypatch):
    name = "single_copy_mafft"
    members = [(f"{name}/", b""), (f"{name}/nested/", b"")]
    members.extend((f"{name}/nested/{index}", b"payload") for index in range(60))
    _write_marked_archive(tmp_path, name, members)
    calls = []
    resolve = Path.resolve

    def track_resolve(path, *args, **kwargs):
        calls.append(path)
        return resolve(path, *args, **kwargs)

    monkeypatch.setattr(Path, "resolve", track_resolve)
    assert STORE.materialize_directory(tmp_path, name)["files"] == 60
    roots = [path for path in calls if path.name.startswith(f".{name}.materialize.partial.")]
    assert len(roots) == 1
    assert {roots[0] / member for member, _ in members} <= set(calls)


def test_extract_rejects_staging_root_redirected_by_initial_progress(tmp_path):
    name = "single_copy_mafft"
    archive = _write_marked_archive(tmp_path, name, [(f"{name}/nested/", b"")])
    staging = tmp_path / "staging"
    staging.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()

    def redirect_root(**progress):
        assert progress["files_completed"] == progress["bytes_completed"] == 0
        staging.rmdir()
        staging.symlink_to(outside, target_is_directory=True)

    with zipfile.ZipFile(archive) as source:
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="escapes its extraction root"):
            STORE._extract_members(source, name, staging, [], source.infolist(), progress_callback=redirect_root)
    assert not list(outside.iterdir())


@pytest.mark.parametrize("redirect", ["directory", "file"])
def test_materialize_rechecks_destination_after_progress_and_retries(tmp_path, redirect):
    name = "single_copy_mafft"
    root = tmp_path / "species_tree"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "first").write_bytes(b"live")
    nested = zipfile.ZipInfo(f"{name}/nested/", (2022, 5, 6, 12, 30, 0))
    nested.external_attr = (stat.S_IFDIR | 0o750) << 16
    archive = _write_marked_archive(
        root, name, [(nested, b""), (f"{name}/first", b"one"), (f"{name}/nested/second", b"two")]
    )
    original = archive.read_bytes()
    outside = tmp_path / "outside"
    outside.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(root, target_is_directory=True)

    def redirect_second(**progress):
        if progress["bytes_completed"] == len(b"one"):
            (staging,) = root.glob(f".{name}.materialize.partial.*")
            target = staging / name / "nested"
            if redirect == "directory":
                target.rmdir()
                target.symlink_to(outside, target_is_directory=True)
            else:
                (target / "second").symlink_to(outside / "second")

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="escapes its extraction root"):
        STORE.materialize_directory(alias, name, progress_callback=redirect_second)
    assert not list(outside.iterdir())
    assert archive.read_bytes() == original
    assert not list(root.glob(f".{name}.materialize.partial.*"))
    assert (raw / "first").read_bytes() == b"live"
    assert not (raw / "nested").exists()

    assert STORE.materialize_directory(alias, name)["files"] == 2
    assert (raw / "first").read_bytes() == b"live"
    assert (raw / "nested" / "second").read_bytes() == b"two"
    restored = (raw / "nested").stat()
    assert stat.S_IMODE(restored.st_mode) == 0o750
    assert time.localtime(restored.st_mtime)[:6] == nested.date_time
    assert not archive.exists()
    assert not list(root.glob(f".{name}.materialize.partial.*"))


def test_materialize_quota_preflight_preserves_archive(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")
    STORE.pack_directory(root, name)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="ZIP-to-raw"):
        STORE.materialize_directory(root, name, available_bytes=0)

    assert not raw.exists()
    assert (root / f"{name}.zip").is_file()
    assert STORE.verify_archive(root, name)["state"] == "archived"


def test_archive_replaced_during_extraction_is_preserved(tmp_path, monkeypatch):
    name = "single_copy_iqtree_dna"
    root = tmp_path / "species_tree"
    archive = _write_marked_archive(root, name, [(f"{name}/one.nwk", b"(A,B);")])
    replacement = _write_marked_archive(tmp_path / "other", name, [(f"{name}/two.nwk", b"(C,D);")])
    extract = STORE._extract_members

    def replace_after_read(*args, **kwargs):
        result = extract(*args, **kwargs)
        replacement.replace(archive)
        return result

    monkeypatch.setattr(STORE, "_extract_members", replace_after_read)
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="changed during materialization"):
        STORE.materialize_directory(root, name)
    with zipfile.ZipFile(archive) as stored:
        assert stored.read(f"{name}/two.nwk") == b"(C,D);"
    assert not (root / name).exists()
    assert not list(root.glob(f".{name}.materialize.partial.*"))


def test_materialize_inode_preflight_treats_zero_as_exhausted(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")
    STORE.pack_directory(root, name)
    real_stats = os.statvfs(root)
    exhausted = SimpleNamespace(
        **{
            field: (0 if field == "f_favail" else getattr(real_stats, field))
            for field in dir(real_stats)
            if field.startswith("f_")
        }
    )
    monkeypatch.setattr(STORE.os, "statvfs", lambda _path: exhausted)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="available=0"):
        STORE.materialize_directory(root, name)

    assert not raw.exists()
    assert (root / f"{name}.zip").is_file()


def test_materialize_accepts_filesystem_without_inode_accounting(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    expected = raw / "BUSCO1.dna.nwk"
    expected.write_text("(A,B);\n", encoding="utf-8")
    STORE.pack_directory(root, name)
    real_stats = os.statvfs(root)
    unavailable = SimpleNamespace(
        **{
            field: (
                0
                if field in {"f_files", "f_favail"}
                else getattr(real_stats, field)
            )
            for field in dir(real_stats)
            if field.startswith("f_")
        }
    )
    monkeypatch.setattr(STORE.os, "statvfs", lambda _path: unavailable)

    STORE.materialize_directory(root, name)

    assert expected.read_text(encoding="utf-8") == "(A,B);\n"


def test_manual_delete_and_add_are_preserved_after_unpack_and_repack(tmp_path: Path):
    root = tmp_path / "species_tree"
    raw = root / "single_copy_trimal"
    raw.mkdir(parents=True)
    removed = raw / "BUSCO1.trimal.fa.gz"
    removed.write_bytes(b"old")
    STORE.pack_directory(root, "single_copy_trimal")
    STORE.materialize_directory(root, "single_copy_trimal")

    removed.unlink()
    added = raw / "BUSCO2.trimal.fa.gz"
    added.write_bytes(b"new")
    STORE.pack_directory(root, "single_copy_trimal")

    with zipfile.ZipFile(root / "single_copy_trimal.zip") as archive:
        files = [info.filename for info in archive.infolist() if not info.is_dir()]
        assert files == ["single_copy_trimal/BUSCO2.trimal.fa.gz"]
        assert archive.read(files[0]) == b"new"


def test_empty_directories_and_directory_modes_survive_round_trip(tmp_path: Path):
    root = tmp_path / "species_tree"
    raw = root / "single_copy_mafft"
    empty = raw / "nested" / "empty"
    empty.mkdir(parents=True)
    raw.chmod(0o750)
    empty.chmod(0o700)

    STORE.pack_directory(root, "single_copy_mafft")
    STORE.materialize_directory(root, "single_copy_mafft")

    assert empty.is_dir()
    assert raw.stat().st_mode & 0o777 == 0o750
    assert empty.stat().st_mode & 0o777 == 0o700


def test_pack_refuses_ambiguous_raw_and_zip_forms(tmp_path: Path):
    root = tmp_path / "species_tree"
    raw = root / "single_copy_mafft"
    raw.mkdir(parents=True)
    (raw / "BUSCO1.aln.fa.gz").write_bytes(b"one")
    STORE.pack_directory(root, "single_copy_mafft")
    raw.mkdir()
    (raw / "BUSCO2.aln.fa.gz").write_bytes(b"two")

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Both raw and ZIP forms exist"):
        STORE.pack_directory(root, "single_copy_mafft")

    STORE.materialize_directory(root, "single_copy_mafft")
    assert (raw / "BUSCO1.aln.fa.gz").read_bytes() == b"one"
    assert (raw / "BUSCO2.aln.fa.gz").read_bytes() == b"two"


def test_materialize_keeps_live_file_when_recovering_mixed_state(tmp_path: Path):
    root = tmp_path / "species_tree"
    raw = root / "single_copy_cds_fasta"
    raw.mkdir(parents=True)
    path = raw / "BUSCO1.fa.gz"
    path.write_bytes(b"archived")
    STORE.pack_directory(root, "single_copy_cds_fasta")
    raw.mkdir()
    path.write_bytes(b"newer-live")

    STORE.materialize_directory(root, "single_copy_cds_fasta")

    assert path.read_bytes() == b"newer-live"
    assert not (root / "single_copy_cds_fasta.zip").exists()


@pytest.mark.parametrize("kind", ["regular", "symlink", "fifo", "directory"])
def test_materialize_preserves_leaf_created_at_install(tmp_path, monkeypatch, kind):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    leaf = raw / "nested" / "file"
    archive = _write_marked_archive(tmp_path, raw.name, [(f"{raw.name}/nested/file", b"archived")])
    arrival = tmp_path / "arrival"
    outside = tmp_path / "outside"
    outside.write_bytes(b"outside")
    if kind == "regular":
        arrival.write_bytes(b"live")
    elif kind == "symlink":
        arrival.symlink_to(outside)
    elif kind == "fifo":
        os.mkfifo(arrival)
    else:
        arrival.mkdir()
    original = arrival.lstat()

    def race(install):
        def install_after_arrival(source, destination, **kwargs):
            if destination == leaf:
                arrival.rename(leaf)
            return install(source, destination, **kwargs)

        return install_after_arrival

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "replace", race(os.replace))
        scoped.setattr(os, "link", race(os.link))
        if kind == "regular":
            STORE.materialize_directory(tmp_path, raw.name)
        else:
            with pytest.raises(STORE.SpeciesTreeArchiveError, match="conflicts with an archived file"):
                STORE.materialize_directory(tmp_path, raw.name)

    assert os.path.samestat(leaf.lstat(), original)
    assert outside.read_bytes() == b"outside"
    assert not list(tmp_path.glob(f".{raw.name}.materialize.partial.*"))
    if kind == "regular":
        assert leaf.read_bytes() == b"live"
    else:
        assert STORE.verify_archive(tmp_path, raw.name)["files"] == 1
        leaf.rename(arrival)
        STORE.materialize_directory(tmp_path, raw.name)
        assert leaf.read_bytes() == b"archived"
    assert not archive.exists()


def test_materialize_mixed_preserves_metadata_under_read_only_directory(tmp_path):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    timestamp = (2022, 5, 6, 12, 30, 0)
    directory = zipfile.ZipInfo(f"{raw.name}/nested/", timestamp)
    directory.external_attr = (stat.S_IFDIR | 0o550) << 16
    member = zipfile.ZipInfo(f"{raw.name}/nested/file", timestamp)
    member.external_attr = (stat.S_IFREG | 0o640) << 16
    _write_marked_archive(tmp_path, raw.name, [(directory, b""), (member, b"payload")])

    STORE.materialize_directory(tmp_path, raw.name)

    nested = raw / "nested"
    try:
        for path, mode in [(nested, 0o550), (nested / "file", 0o640)]:
            entry = path.stat()
            assert stat.S_IMODE(entry.st_mode) == mode
            assert time.localtime(entry.st_mtime)[:6] == timestamp
    finally:
        nested.chmod(0o700)


def test_materialize_retries_partial_merge_after_link_failure(tmp_path, monkeypatch):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    archive = _write_marked_archive(tmp_path, raw.name, [(f"{raw.name}/a", b"first"), (f"{raw.name}/b", b"second")])
    link = os.link

    def fail_second_link(source, destination, **kwargs):
        if destination == raw / "b":
            raise OSError("injected link failure")
        return link(source, destination, **kwargs)

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "link", fail_second_link)
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="injected link failure"):
            STORE.materialize_directory(tmp_path, raw.name)

    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 2
    assert (raw / "a").read_bytes() == b"first"
    assert (raw / "a").stat().st_nlink == 1
    assert not (raw / "b").exists()
    assert not list(tmp_path.glob(f".{raw.name}.materialize.partial.*"))

    (raw / "a").write_bytes(b"edited")
    STORE.materialize_directory(tmp_path, raw.name)
    assert (raw / "a").read_bytes() == b"edited"
    assert (raw / "b").read_bytes() == b"second"
    assert not archive.exists()
    assert not list(tmp_path.glob(f".{raw.name}.materialize.partial.*"))


@pytest.mark.parametrize("mixed", [False, True])
def test_materialize_keeps_zip_when_raw_directory_sync_fails(tmp_path, monkeypatch, mixed):
    raw = tmp_path / "single_copy_mafft"
    if mixed:
        raw.mkdir()
    archive = _write_marked_archive(tmp_path, raw.name, [(f"{raw.name}/file", b"archived")])
    fsync = os.fsync

    def fail_raw_sync(fd):
        entry = os.fstat(fd)
        if stat.S_ISDIR(entry.st_mode) and os.path.samestat(entry, raw.stat()):
            raise OSError("injected raw directory sync failure")
        fsync(fd)

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "fsync", fail_raw_sync)
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="injected raw directory sync failure"):
            STORE.materialize_directory(tmp_path, raw.name)

    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 1
    assert (raw / "file").read_bytes() == b"archived"
    assert not list(tmp_path.glob(f".{raw.name}.materialize.partial.*"))

    (raw / "file").write_bytes(b"edited")
    STORE.materialize_directory(tmp_path, raw.name)
    assert (raw / "file").read_bytes() == b"edited"
    assert not archive.exists()
    assert not list(tmp_path.glob(f".{raw.name}.materialize.partial.*"))


def test_verify_rejects_unmarked_zip(tmp_path: Path):
    root = tmp_path / "species_tree"
    root.mkdir()
    archive_path = root / "single_copy_iqtree_pep.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("single_copy_iqtree_pep/BUSCO1.pep.nwk", "(A,B);\n")

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="without a GeneGalleon"):
        STORE.verify_archive(root, "single_copy_iqtree_pep")


def test_verify_rejects_non_object_archive_metadata(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    root.mkdir()
    archive_path = root / f"{name}.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.comment = STORE.COMMENT_PREFIX + b"[]"

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="JSON object"):
        STORE.verify_archive(root, name)


@pytest.mark.parametrize(
    "member_name",
    [
        "single_copy_iqtree_pep/../../escaped.txt",
        "/single_copy_iqtree_pep/absolute.txt",
        "single_copy_iqtree_pep//noncanonical.txt",
        "single_copy_iqtree_pep/..\\escaped.txt",
        "different_directory/file.txt",
    ],
)
def test_materialize_rejects_unsafe_member_paths(tmp_path: Path, member_name: str):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    archive_path = _write_marked_archive(
        root,
        name,
        [(member_name, b"unsafe")],
    )

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Unsafe ZIP member"):
        STORE.materialize_directory(root, name)

    assert archive_path.is_file()
    assert not (tmp_path / "escaped.txt").exists()
    assert not (root / name).exists()


def test_materialize_rejects_symlink_member(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    member = zipfile.ZipInfo(f"{name}/link")
    member.create_system = 3
    member.external_attr = (stat.S_IFLNK | 0o777) << 16
    archive_path = _write_marked_archive(root, name, [(member, b"../../outside")])

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Symlinked ZIP members"):
        STORE.materialize_directory(root, name)

    assert archive_path.is_file()
    assert not (root / name).exists()


def test_materialize_rejects_member_nested_below_file(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    archive_path = _write_marked_archive(
        root,
        name,
        [
            (f"{name}/parent", b"file"),
            (f"{name}/parent/child", b"nested"),
        ],
    )

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="nested below a file"):
        STORE.materialize_directory(root, name)

    assert archive_path.is_file()
    assert not (root / name).exists()


def test_verify_rejects_duplicate_member_names(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    archive_path = root / f"{name}.zip"
    root.mkdir()
    with pytest.warns(UserWarning, match="Duplicate name"):
        with zipfile.ZipFile(archive_path, "w") as archive:
            archive.writestr(f"{name}/duplicate", b"first")
            archive.writestr(f"{name}/duplicate", b"second")
            archive.comment = STORE._archive_comment(name, 2, 0)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Unsafe ZIP member"):
        STORE.verify_archive(root, name)


def test_verify_rejects_directory_count_mismatch(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    archive_path = _write_marked_archive(
        root,
        name,
        [(f"{name}/", b""), (f"{name}/empty/", b"")],
    )
    with zipfile.ZipFile(archive_path, "a") as archive:
        archive.comment = STORE._archive_comment(name, 0, 1)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="directory count"):
        STORE.verify_archive(root, name)


def test_verify_rejects_archive_directory_path(tmp_path: Path):
    root = tmp_path / "species_tree"
    (root / "single_copy_iqtree_pep.zip").mkdir(parents=True)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Archive path is not a file"):
        STORE.verify_archive(root, "single_copy_iqtree_pep")


def test_corrupt_archive_is_preserved_when_verify_and_materialize_fail(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "BUSCO1.pep.nwk").write_bytes(b"0123456789" * 100)
    STORE.pack_directory(root, name, compression="store")
    archive_path = root / f"{name}.zip"
    with zipfile.ZipFile(archive_path) as archive:
        info = archive.getinfo(f"{name}/BUSCO1.pep.nwk")
    with archive_path.open("r+b") as handle:
        handle.seek(info.header_offset + 26)
        name_length, extra_length = struct.unpack("<HH", handle.read(4))
        data_offset = info.header_offset + 30 + name_length + extra_length
        handle.seek(data_offset + 10)
        original = handle.read(1)
        handle.seek(data_offset + 10)
        handle.write(bytes([original[0] ^ 0xFF]))

    status = STORE.status(root, [name])
    assert status[0]["state"] == "archived"
    assert STORE.verify_archive(root, name, check_crc=False)["verification_mode"] == "quick"
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="CRC|Bad CRC"):
        STORE.verify_archive(root, name)
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="extract|CRC|Bad CRC"):
        STORE.materialize_directory(root, name)

    assert archive_path.is_file()
    assert not raw.exists()
    assert not list(root.glob(f".{name}.materialize.partial.*"))


@pytest.mark.parametrize("root_kind", ["missing", "file"])
@pytest.mark.parametrize(
    "command",
    [
        ("status",),
        ("count", "--pattern", "*.nwk"),
        ("verify",),
        ("pack",),
        ("materialize",),
        ("convert-storage", "--to", "zip"),
        ("convert-storage", "--to", "raw", "--dry-run"),
    ],
)
def test_cli_rejects_invalid_root_without_writing(tmp_path: Path, capsys, command, root_kind):
    root = tmp_path / "output" / "species_tree"
    if root_kind == "file":
        root.parent.mkdir()
        root.write_bytes(b"preserved")

    assert STORE.main([*command, "--root", str(root), "--directory", "single_copy_iqtree_dna"]) == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "--root" in captured.err and str(root) in captured.err
    if root_kind == "file":
        assert root.read_bytes() == b"preserved"
        assert list(root.parent.iterdir()) == [root]
    else:
        assert not root.parent.exists()


def test_cli_accepts_empty_root(tmp_path: Path, capsys):
    args = ["--root", str(tmp_path), "--directory", "single_copy_iqtree_dna"]
    for command in ("status", "verify"):
        assert STORE.main([command, *args]) == 0
        assert json.loads(capsys.readouterr().out)[0]["state"] == "absent"
    assert STORE.main(["count", *args, "--pattern", "*.nwk"]) == 0
    assert capsys.readouterr().out == "0\n"
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("interval", ["nan", "inf", "-inf", "-0.5"])
@pytest.mark.parametrize(
    "command",
    [("pack",), ("materialize",), ("verify", "--quick"), ("convert-storage", "--to", "zip", "--dry-run")],
)
def test_cli_rejects_invalid_progress_interval(tmp_path: Path, capsys, command, interval):
    name = "single_copy_mafft"
    raw = tmp_path / name / "marker.txt"
    raw.parent.mkdir()
    raw.write_bytes(b"original")
    args = [*command, "--root", str(tmp_path), "--directory", name, f"--progress-interval={interval}"]

    assert STORE.main(args) == 1
    captured = capsys.readouterr()
    assert not captured.out
    assert len(captured.err.splitlines()) == 1 and "--progress-interval" in captured.err
    assert raw.read_bytes() == b"original"
    assert not (tmp_path / f"{name}.zip").exists()


@pytest.mark.parametrize("interval", ["0", "0.25", "1e300"])
def test_pack_accepts_valid_progress_interval(tmp_path: Path, interval):
    name = "single_copy_mafft"
    (tmp_path / name).mkdir()
    (tmp_path / name / "marker.txt").write_bytes(b"original")
    assert STORE.main(["pack", "--root", str(tmp_path), "--directory", name, f"--progress-interval={interval}"]) == 0
    assert (tmp_path / f"{name}.zip").is_file()


def test_convert_storage_dry_run_reports_space_without_writing(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")
    args = STORE.build_parser().parse_args(
        [
            "convert-storage",
            "--root",
            str(root),
            "--directory",
            name,
            "--to",
            "zip",
            "--dry-run",
            "--available-bytes",
            "0",
        ]
    )

    assert STORE.run_cli(args) == 0
    assert raw.is_dir()
    assert not (root / f"{name}.zip").exists()


def test_pack_rejects_source_symlinks_without_deleting_raw(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_trimal"
    raw = root / name
    raw.mkdir(parents=True)
    target = tmp_path / "outside.txt"
    target.write_text("outside", encoding="utf-8")
    (raw / "link").symlink_to(target)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Symlinked source file"):
        STORE.pack_directory(root, name)

    assert raw.is_dir()
    assert target.read_text(encoding="utf-8") == "outside"
    assert not (root / f"{name}.zip").exists()


def test_materialize_rejects_live_symlink_in_mixed_state(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_trimal"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "BUSCO1.fa.gz").write_bytes(b"archived")
    STORE.pack_directory(root, name)
    raw.mkdir()
    target = tmp_path / "outside.txt"
    target.write_text("outside", encoding="utf-8")
    (raw / "BUSCO1.fa.gz").symlink_to(target)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Symlinked source file"):
        STORE.materialize_directory(root, name)

    assert (root / f"{name}.zip").is_file()
    assert (raw / "BUSCO1.fa.gz").is_symlink()
    assert target.read_text(encoding="utf-8") == "outside"


def test_next_operation_removes_stale_same_directory_partials(tmp_path: Path):
    root = tmp_path / "species_tree"
    raw = root / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")
    stale_zip = root / ".single_copy_iqtree_dna.zip.partial.100.dead"
    stale_zip.write_bytes(b"partial")
    stale_extract = root / ".single_copy_iqtree_dna.materialize.partial.100.dead"
    stale_extract.mkdir()
    (stale_extract / "leftover").write_text("partial", encoding="utf-8")

    STORE.pack_directory(root, "single_copy_iqtree_dna")

    assert not stale_zip.exists()
    assert not stale_extract.exists()
    assert not (root / ".gg_species_tree_archive.lock").exists()


def test_pack_keeps_raw_when_atomic_link_fails(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    source = raw / "BUSCO1.dna.nwk"
    source.write_text("(A,B);\n", encoding="utf-8")
    archive_path = root / f"{name}.zip"
    real_link = STORE.os.link

    def fail_archive_link(source_path, destination_path, **kwargs):
        if Path(destination_path) == archive_path:
            raise OSError("injected link failure")
        return real_link(source_path, destination_path, **kwargs)

    monkeypatch.setattr(STORE.os, "link", fail_archive_link)

    with pytest.raises(OSError, match="injected link failure"):
        STORE.pack_directory(root, name)

    assert source.read_text(encoding="utf-8") == "(A,B);\n"
    assert not archive_path.exists()
    assert not list(root.glob(f".{name}.zip.partial.*"))


def test_pack_keeps_raw_when_directory_sync_fails(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    raw = tmp_path / "single_copy_iqtree_dna"
    raw.mkdir()
    source = raw / "BUSCO1.dna.nwk"
    source.write_bytes(b"(A,B);")
    fsync = os.fsync

    def fail_directory_sync(fd):
        if stat.S_ISDIR(os.fstat(fd).st_mode):
            raise OSError("injected directory sync failure")
        fsync(fd)

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "fsync", fail_directory_sync)
        with pytest.raises(OSError, match="injected directory sync failure"):
            STORE.pack_directory(tmp_path, raw.name)

    assert source.read_bytes() == b"(A,B);"
    assert not list(tmp_path.glob(f".{raw.name}.zip.partial.*"))
    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 1
    STORE.materialize_directory(tmp_path, raw.name)
    assert source.read_bytes() == b"(A,B);"


def _replace_with_same_size_and_mtime(source: Path, replacement: Path, content: bytes):
    original = source.stat()
    assert len(content) == original.st_size
    replacement.write_bytes(content)
    os.utime(replacement, ns=(original.st_atime_ns, original.st_mtime_ns))
    replacement.replace(source)


@pytest.mark.parametrize("attempt", [1, 2], ids=["packing", "revalidation"])
@pytest.mark.parametrize("change", ["fifo", "symlink", "replace", "rewrite"])
def test_pack_rejects_source_change_at_open_before_reading(tmp_path, monkeypatch, attempt, change):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    source = raw / "marker"
    source.write_bytes(b"original")
    edited = b"new data"
    outside = tmp_path / "outside"
    archive = tmp_path / f"{raw.name}.zip"
    real_open = os.open
    opens = 0
    changed = None

    def change_at_open(path, flags, *args, **kwargs):
        nonlocal opens, changed
        if Path(path) == source:
            opens += 1
            if opens == attempt:
                if change == "fifo":
                    # Never install a writerless FIFO in front of a blocking open.
                    assert flags & os.O_NONBLOCK
                    source.unlink()
                    os.mkfifo(source)
                elif change == "symlink":
                    assert flags & os.O_NOFOLLOW
                    source.rename(outside)
                    source.symlink_to(outside)
                elif change == "replace":
                    _replace_with_same_size_and_mtime(source, outside, edited)
                else:
                    source.write_bytes(edited)
                    os.utime(source, (1, 1))
                changed = source.lstat()
        return real_open(path, flags, *args, **kwargs)

    def unexpected_read(*args, **kwargs):
        pytest.fail("Changed source reached the content reader")

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "open", change_at_open)
        if attempt == 1:
            scoped.setattr(STORE.shutil, "copyfileobj", unexpected_read)
        else:
            scoped.setattr(STORE, "_source_digest", unexpected_read)
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed"):
            STORE.pack_directory(tmp_path, raw.name)

    assert opens == attempt
    assert changed is not None and os.path.samestat(source.lstat(), changed)
    assert not archive.exists()
    assert not list(tmp_path.glob(f".{raw.name}.zip.partial.*"))
    if change == "symlink":
        assert source.readlink() == outside
        assert outside.read_bytes() == b"original"
    if change in {"fifo", "symlink"}:
        source.unlink()
        source.write_bytes(edited)
    assert source.read_bytes() == edited
    assert STORE.pack_directory(tmp_path, raw.name)["state"] == "archived"
    assert not raw.exists()
    with zipfile.ZipFile(archive) as packed:
        assert packed.read(f"{raw.name}/marker") == edited


@pytest.mark.parametrize("change", ["file", "directory"])
def test_pack_rechecks_earlier_sources_after_hashing_later_file(tmp_path, monkeypatch, change):
    raw = tmp_path / "single_copy_mafft"
    nested = raw / "sub"
    nested.mkdir(parents=True)
    first, last = nested / "a", raw / "z"
    first.write_bytes(b"original")
    last.write_bytes(b"last")
    digest = STORE._source_digest

    def change_during_hash(source):
        if source.name == str(last):
            if change == "file":
                first.write_bytes(b"updated in place")
            else:
                os.utime(nested, (1, 1))
        return digest(source)

    monkeypatch.setattr(STORE, "_source_digest", change_during_hash)
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed while archiving") as error:
        STORE.pack_directory(tmp_path, raw.name)

    assert str(first if change == "file" else nested) in str(error.value)
    assert first.read_bytes() == (b"updated in place" if change == "file" else b"original")
    assert last.read_bytes() == b"last"
    assert not (tmp_path / f"{raw.name}.zip").exists()
    assert not list(tmp_path.glob(f".{raw.name}.zip.partial.*"))


def test_pack_limits_source_path_stats_before_publication(tmp_path, monkeypatch):
    raw = tmp_path / "single_copy_mafft"
    nested = raw / "sub"
    nested.mkdir(parents=True)
    paths = [raw / "a", nested / "b", nested / "c"]
    paths[0].write_bytes(b"original")
    paths[1].hardlink_to(paths[0])
    paths[2].write_bytes(b"other")
    calls = dict.fromkeys(paths, 0)
    lstat = Path.lstat
    publish = STORE.publish_verified_file

    def count_lstat(path):
        if path in calls:
            calls[path] += 1
        return lstat(path)

    def check_and_publish(*args, **kwargs):
        assert all(0 < count <= 3 for count in calls.values()), calls
        return publish(*args, **kwargs)

    monkeypatch.setattr(Path, "lstat", count_lstat)
    monkeypatch.setattr(STORE, "publish_verified_file", check_and_publish)
    assert STORE.pack_directory(tmp_path, raw.name)["files"] == len(paths)


@pytest.mark.parametrize("change", ["new-file", "new-directory", "rewrite", "replace"])
def test_pack_preserves_changes_during_publication_sync(tmp_path, monkeypatch, change):
    raw = tmp_path / "single_copy_mafft"
    nested = raw / "nested"
    nested.mkdir(parents=True)
    source = nested / "marker"
    source.write_bytes(b"original")
    late = nested / "late"
    archive_path = tmp_path / f"{raw.name}.zip"
    sync = STORE._fsync_directory

    def change_during_sync(root):
        sync(root)
        if not raw.exists():  # The final sync follows successful removal.
            return
        assert archive_path.is_file()
        if change == "new-directory":
            late.mkdir()
        elif change == "new-file":
            late.write_bytes(b"new")
        elif change == "rewrite":
            source.write_bytes(b"updated in place")
        else:
            _replace_with_same_size_and_mtime(source, root / "replacement", b"replaced")

    with monkeypatch.context() as scoped:
        scoped.setattr(STORE, "_fsync_directory", change_during_sync)
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed.*ZIP retained") as error:
            STORE.pack_directory(tmp_path, raw.name)
        assert str(archive_path.resolve()) in str(error.value)

    def check_live_change():
        if change == "new-directory":
            assert late.is_dir()
        elif change == "new-file":
            assert late.read_bytes() == b"new"
        else:
            assert source.read_bytes() == (b"replaced" if change == "replace" else b"updated in place")

    check_live_change()
    assert not list(tmp_path.glob(f".{raw.name}.zip.partial.*"))
    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 1
    with zipfile.ZipFile(archive_path) as archive:
        assert archive.read(f"{raw.name}/nested/marker") == b"original"
    STORE.materialize_directory(tmp_path, raw.name)
    check_live_change()
    assert source.is_file()
    assert not archive_path.exists()


def test_pack_rejects_managed_directory_symlink_after_publication(tmp_path, monkeypatch):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    (raw / "marker").write_bytes(b"original")
    moved = tmp_path / "moved"
    sync = STORE._fsync_directory

    def substitute_directory(root):
        sync(root)
        raw.rename(moved)
        raw.symlink_to(moved, target_is_directory=True)

    monkeypatch.setattr(STORE, "_fsync_directory", substitute_directory)
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed"):
        STORE.pack_directory(tmp_path, raw.name)
    assert raw.is_symlink()
    assert (moved / "marker").read_bytes() == b"original"
    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 1


@pytest.mark.parametrize("change", ["new-file", "new-in-sibling", "rewrite", "replace"])
def test_pack_preserves_changes_during_raw_removal(tmp_path, monkeypatch, change):
    raw = tmp_path / "single_copy_mafft"
    nested = raw / "nested"
    nested.mkdir(parents=True)
    first = nested / "a"
    second = nested / "b"
    first.write_bytes(b"first")
    second.write_bytes(b"second")
    late = nested / "late"
    if change == "new-in-sibling":
        late = raw / "pending" / "late"
        late.parent.mkdir()
    unlink = os.unlink

    def change_after_unlink(path, *, dir_fd=None):
        unlink(path, dir_fd=dir_fd)
        if path != first.name:
            return
        if change == "rewrite":
            second.write_bytes(b"edited")
            os.utime(second, (1, 1))
        elif change == "replace":
            _replace_with_same_size_and_mtime(second, tmp_path / "replacement", b"edited")
        else:
            late.write_bytes(b"live")

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "unlink", change_after_unlink)
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed.*ZIP retained"):
            STORE.pack_directory(tmp_path, raw.name)

    assert not first.exists()
    changed_file = change in {"rewrite", "replace"}
    if changed_file:
        assert second.read_bytes() == b"edited"
    else:
        assert late.read_bytes() == b"live"
    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 2
    STORE.materialize_directory(tmp_path, raw.name)
    assert first.read_bytes() == b"first"
    assert second.read_bytes() == (b"edited" if changed_file else b"second")
    if not changed_file:
        assert late.read_bytes() == b"live"
    assert not (tmp_path / f"{raw.name}.zip").exists()


@pytest.mark.parametrize("hardlinked", [False, True])
def test_pack_keeps_same_size_edit_with_restored_mtime_during_cleanup(tmp_path, monkeypatch, hardlinked):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    first = raw / "a"
    remaining = raw / "b"
    first.write_bytes(b"before")
    if hardlinked:
        remaining.hardlink_to(first)
    else:
        remaining.write_bytes(b"before")
    original = remaining.stat()
    unlink = os.unlink

    def edit_after_unlink(path, *, dir_fd=None):
        unlink(path, dir_fd=dir_fd)
        if path == first.name:
            remaining.write_bytes(b"edited")
            # Some filesystems reuse ctime within one clock tick.
            if remaining.stat().st_ctime_ns == original.st_ctime_ns:
                time.sleep(0.02)
            os.utime(remaining, ns=(original.st_atime_ns, original.st_mtime_ns))

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "unlink", edit_after_unlink)
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed.*ZIP retained"):
            STORE.pack_directory(tmp_path, raw.name)

    assert not first.exists()
    assert remaining.stat().st_mtime_ns == original.st_mtime_ns
    assert remaining.read_bytes() == b"edited"
    archive_path = tmp_path / f"{raw.name}.zip"
    with zipfile.ZipFile(archive_path) as archive:
        assert archive.read(f"{raw.name}/b") == b"before"
    STORE.materialize_directory(tmp_path, raw.name)
    assert first.read_bytes() == b"before"
    assert remaining.read_bytes() == b"edited"
    assert not archive_path.exists()


def test_pack_rechecks_empty_directory_before_rmdir(tmp_path, monkeypatch):
    raw = tmp_path / "single_copy_mafft"
    nested = raw / "nested"
    nested.mkdir(parents=True)
    source = nested / "marker"
    source.write_bytes(b"original")
    moved = tmp_path / "moved"
    unlink = os.unlink

    def substitute_after_unlink(path, *, dir_fd=None):
        unlink(path, dir_fd=dir_fd)
        if path == source.name:
            nested.rename(moved)
            nested.mkdir()

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "unlink", substitute_after_unlink)
        with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed.*ZIP retained"):
            STORE.pack_directory(tmp_path, raw.name)

    assert nested.is_dir() and moved.is_dir()
    assert STORE.verify_archive(tmp_path, raw.name)["files"] == 1
    STORE.materialize_directory(tmp_path, raw.name)
    assert source.read_bytes() == b"original"
    assert not (tmp_path / f"{raw.name}.zip").exists()


def test_pack_keeps_raw_and_removes_partial_when_archive_write_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    source = raw / "BUSCO1.dna.nwk"
    content = b"(A,B);\n" * 1000
    source.write_bytes(content)
    real_copyfileobj = STORE.shutil.copyfileobj

    def fail_after_first_chunk(source_handle, destination_handle, length=0):
        destination_handle.write(source_handle.read(128))
        raise OSError("injected archive write failure")

    monkeypatch.setattr(STORE.shutil, "copyfileobj", fail_after_first_chunk)

    with pytest.raises(OSError, match="injected archive write failure"):
        STORE.pack_directory(root, name)

    monkeypatch.setattr(STORE.shutil, "copyfileobj", real_copyfileobj)
    assert source.read_bytes() == content
    assert not (root / f"{name}.zip").exists()
    assert not list(root.glob(f".{name}.zip.partial.*"))


def test_materialize_keeps_zip_and_removes_partial_when_extraction_write_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    content = b"(A,B);\n" * 1000
    (raw / "BUSCO1.dna.nwk").write_bytes(content)
    STORE.pack_directory(root, name)
    archive_path = root / f"{name}.zip"

    def fail_after_first_chunk(source_handle, destination_handle, length=0):
        destination_handle.write(source_handle.read(128))
        raise OSError("injected extraction write failure")

    monkeypatch.setattr(STORE.shutil, "copyfileobj", fail_after_first_chunk)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="extraction write failure"):
        STORE.materialize_directory(root, name)

    assert archive_path.is_file()
    assert not raw.exists()
    assert not list(root.glob(f".{name}.materialize.partial.*"))


def test_failed_raw_removal_leaves_recoverable_mixed_state(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    source = raw / "BUSCO1.dna.nwk"
    source.write_text("(A,B);\n", encoding="utf-8")
    real_unlink = os.unlink

    def fail_raw_removal(path, *, dir_fd=None):
        if path == source.name and os.path.samestat(os.fstat(dir_fd), raw.stat()):
            raise OSError("injected removal failure")
        return real_unlink(path, dir_fd=dir_fd)

    with monkeypatch.context() as scoped:
        scoped.setattr(os, "unlink", fail_raw_removal)
        with pytest.raises(OSError, match="injected removal failure"):
            STORE.pack_directory(root, name)

    archive_path = root / f"{name}.zip"
    assert archive_path.is_file()
    assert source.is_file()
    assert source.read_text(encoding="utf-8") == "(A,B);\n"
    assert STORE.verify_archive(root, name)["files"] == 1
    assert not list(root.glob(f".{name}.zip.partial.*"))

    STORE.materialize_directory(root, name)
    assert source.read_text(encoding="utf-8") == "(A,B);\n"
    assert not archive_path.exists()


def test_failed_archive_unlink_leaves_recoverable_mixed_state(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_pep"
    raw = root / name
    raw.mkdir(parents=True)
    source = raw / "BUSCO1.pep.nwk"
    source.write_text("(A,B);\n", encoding="utf-8")
    STORE.pack_directory(root, name)
    archive_path = root / f"{name}.zip"
    real_unlink = Path.unlink

    def fail_archive_unlink(path: Path, *args, **kwargs):
        if path == archive_path:
            raise OSError("injected unlink failure")
        return real_unlink(path, *args, **kwargs)

    monkeypatch.setattr(Path, "unlink", fail_archive_unlink)
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="injected unlink failure"):
        STORE.materialize_directory(root, name)

    assert archive_path.is_file()
    assert source.read_text(encoding="utf-8") == "(A,B);\n"

    monkeypatch.setattr(Path, "unlink", real_unlink)
    STORE.materialize_directory(root, name)
    assert source.is_file()
    assert not archive_path.exists()


def test_source_change_during_pack_never_replaces_raw(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    source = raw / "BUSCO1.dna.nwk"
    source.write_text("before\n", encoding="utf-8")
    real_validate = STORE._validated_members
    mutated = False

    def mutate_after_zip_validation(*args, **kwargs):
        nonlocal mutated
        result = real_validate(*args, **kwargs)
        archive_path = Path(args[1])
        if ".zip.partial." in archive_path.name and not mutated:
            source.write_text("after\n", encoding="utf-8")
            mutated = True
        return result

    monkeypatch.setattr(STORE, "_validated_members", mutate_after_zip_validation)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed"):
        STORE.pack_directory(root, name)

    assert source.read_text(encoding="utf-8") == "after\n"
    assert not (root / f"{name}.zip").exists()
    assert not list(root.glob(f".{name}.zip.partial.*"))


def test_same_size_source_change_with_restored_mtime_is_detected_during_pack(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    source = raw / "BUSCO1.dna.nwk"
    source.write_bytes(b"before\n")
    real_validate = STORE._validated_members
    mutated = False

    def mutate_after_zip_validation(*args, **kwargs):
        nonlocal mutated
        result = real_validate(*args, **kwargs)
        archive_path = Path(args[1])
        if ".zip.partial." in archive_path.name and not mutated:
            original_mtime_ns = source.stat().st_mtime_ns
            source.write_bytes(b"AFTER!\n")
            os.utime(source, ns=(original_mtime_ns, original_mtime_ns))
            mutated = True
        return result

    monkeypatch.setattr(STORE, "_validated_members", mutate_after_zip_validation)

    with pytest.raises(STORE.SpeciesTreeArchiveError, match="Source changed"):
        STORE.pack_directory(root, name)

    assert source.read_bytes() == b"AFTER!\n"
    assert not (root / f"{name}.zip").exists()
    assert not list(root.glob(f".{name}.zip.partial.*"))


@pytest.mark.parametrize(
    ("compression", "expected_text_type", "expected_gzip_type"),
    [
        ("adaptive", zipfile.ZIP_DEFLATED, zipfile.ZIP_STORED),
        ("deflate", zipfile.ZIP_DEFLATED, zipfile.ZIP_DEFLATED),
        ("store", zipfile.ZIP_STORED, zipfile.ZIP_STORED),
    ],
)
def test_compression_modes(
    tmp_path: Path,
    compression: str,
    expected_text_type: int,
    expected_gzip_type: int,
):
    root = tmp_path / compression
    name = "single_copy_cds_fasta"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "marker.nwk").write_text("(A,B);\n" * 100, encoding="utf-8")
    (raw / "marker.fa.gz").write_bytes(os.urandom(1024))

    STORE.pack_directory(root, name, compression=compression)

    with zipfile.ZipFile(root / f"{name}.zip") as archive:
        assert archive.getinfo(f"{name}/marker.nwk").compress_type == expected_text_type
        assert archive.getinfo(f"{name}/marker.fa.gz").compress_type == expected_gzip_type


def test_unicode_binary_and_file_mode_round_trip(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_cds_fasta"
    raw = root / name
    raw.mkdir(parents=True)
    path = raw / "遺伝子 α.bin"
    content = bytes(range(256)) * 4
    path.write_bytes(content)
    path.chmod(0o640)

    STORE.pack_directory(root, name)
    STORE.materialize_directory(root, name)

    assert path.read_bytes() == content
    assert path.stat().st_mode & 0o777 == 0o640


def test_pre_1980_timestamp_is_clamped_to_standard_zip_range(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_cds_fasta"
    raw = root / name
    raw.mkdir(parents=True)
    path = raw / "old.pep.fa.gz"
    path.write_bytes(b"old")
    os.utime(path, (0, 0))

    STORE.pack_directory(root, name)
    STORE.materialize_directory(root, name)

    assert path.read_bytes() == b"old"
    assert time.localtime(path.stat().st_mtime).tm_year == 1980


def test_pack_matches_zipfile_metadata_for_files_and_directories(tmp_path):
    raw = tmp_path / "single_copy_mafft"
    raw.mkdir()
    source = raw / "marker"
    source.write_bytes(b"data")
    os.utime(source, (1_700_000_001, 1_700_000_001))
    os.utime(raw, (4_500_000_000, 4_500_000_000))  # Beyond ZIP's upper limit.
    expected = [
        zipfile.ZipInfo.from_file(path, path.relative_to(tmp_path), strict_timestamps=False)
        for path in (raw, source)
    ]

    STORE.pack_directory(tmp_path, raw.name)

    with zipfile.ZipFile(tmp_path / f"{raw.name}.zip") as archive:
        for original in expected:
            packed = archive.getinfo(original.filename)
            assert packed.external_attr == original.external_attr
            assert packed.file_size == original.file_size
            # DOS timestamps store whole pairs of seconds.
            assert packed.date_time == (*original.date_time[:5], original.date_time[5] & ~1)


def test_concurrent_pack_and_materialize_are_serialized(tmp_path: Path):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    for index in range(200):
        (raw / f"BUSCO{index:04d}.dna.nwk").write_text(
            f"(A:{index},B:{index});\n", encoding="utf-8"
        )
    base_command = [
        sys.executable,
        str(MODULE_PATH),
        "pack",
        "--root",
        str(root),
        "--directory",
        name,
    ]
    processes = [
        subprocess.Popen(base_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        for _ in range(2)
    ]
    results = [process.communicate(timeout=30) + (process.returncode,) for process in processes]
    assert all(returncode == 0 for _, _, returncode in results), results
    assert not raw.exists()
    assert STORE.verify_archive(root, name)["files"] == 200

    materialize_command = base_command.copy()
    materialize_command[2] = "materialize"
    processes = [
        subprocess.Popen(
            materialize_command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        for _ in range(2)
    ]
    results = [process.communicate(timeout=30) + (process.returncode,) for process in processes]
    assert all(returncode == 0 for _, _, returncode in results), results
    assert len(list(raw.glob("*.nwk"))) == 200
    assert not (root / f"{name}.zip").exists()


def test_standard_unzip_accepts_archive(tmp_path: Path):
    unzip = "/usr/bin/unzip"
    if not Path(unzip).is_file():
        pytest.skip("system unzip is unavailable")
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    raw.mkdir(parents=True)
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")
    STORE.pack_directory(root, name)

    completed = subprocess.run(
        [unzip, "-t", str(root / f"{name}.zip")],
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "No errors detected" in completed.stdout


def test_count_reads_raw_zip_and_mixed_top_level_files_without_materializing(
    tmp_path: Path,
):
    root = tmp_path / "species_tree"
    name = "single_copy_iqtree_dna"
    raw = root / name
    (raw / "nested").mkdir(parents=True)
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")
    (raw / ".hidden.nwk").write_text("hidden\n", encoding="utf-8")
    (raw / "nested" / "BUSCO2.dna.nwk").write_text("(A,C);\n", encoding="utf-8")

    assert STORE.count_matching_files(root, name, "*.nwk") == 1
    STORE.pack_directory(root, name)
    archive_path = root / f"{name}.zip"
    archive_stat = archive_path.stat()

    completed = subprocess.run(
        [
            sys.executable,
            str(MODULE_PATH),
            "count",
            "--root",
            str(root),
            "--directory",
            name,
            "--pattern",
            "*.nwk",
        ],
        check=True,
        capture_output=True,
        text=True,
    )

    assert completed.stdout.strip() == "1"
    assert not raw.exists()
    assert archive_path.stat().st_ino == archive_stat.st_ino
    assert archive_path.stat().st_mtime_ns == archive_stat.st_mtime_ns

    raw.mkdir()
    (raw / "BUSCO1.dna.nwk").write_text("live override\n", encoding="utf-8")
    (raw / "BUSCO3.dna.nwk").write_text("(B,C);\n", encoding="utf-8")
    assert STORE.count_matching_files(root, name, "*.nwk") == 2


def test_cli_converts_all_managed_directories_both_ways(tmp_path: Path):
    root = tmp_path / "species_tree"
    for name in ("single_copy_iqtree_dna", "single_copy_trimal"):
        directory = root / name
        directory.mkdir(parents=True)
        (directory / "marker.txt").write_text(name, encoding="utf-8")

    packed = subprocess.run(
        [
            "bash",
            str(WRAPPER_PATH),
            "convert-storage",
            "--root",
            str(root),
            "--to",
            "zip",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    packed_records = json.loads(packed.stdout)
    assert {record["directory"] for record in packed_records} == set(
        STORE.MANAGED_DIRECTORIES
    )
    assert (root / "single_copy_iqtree_dna.zip").is_file()
    assert (root / "single_copy_trimal.zip").is_file()

    subprocess.run(
        [
            "bash",
            str(WRAPPER_PATH),
            "convert-storage",
            "--root",
            str(root),
            "--to",
            "raw",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert (root / "single_copy_iqtree_dna" / "marker.txt").is_file()
    assert (root / "single_copy_trimal" / "marker.txt").is_file()
    assert not (root / "single_copy_iqtree_dna.zip").exists()


def test_multi_directory_pack_continues_after_one_directory_error(tmp_path: Path):
    root = tmp_path / "species_tree"
    root.mkdir()
    with zipfile.ZipFile(root / "single_copy_cds_fasta.zip", "w") as archive:
        archive.writestr("single_copy_cds_fasta/unmanaged.txt", "unmarked")
    raw = root / "single_copy_iqtree_dna"
    raw.mkdir()
    (raw / "BUSCO1.dna.nwk").write_text("(A,B);\n", encoding="utf-8")

    completed = subprocess.run(
        [
            sys.executable,
            str(MODULE_PATH),
            "pack",
            "--root",
            str(root),
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 1
    assert "single_copy_cds_fasta" in completed.stderr
    assert (root / "single_copy_iqtree_dna.zip").is_file()
    assert not raw.exists()


def test_genome_evolution_archives_each_high_count_stage_after_last_use():
    text = CORE_PATH.read_text(encoding="utf-8")
    for name in STORE.MANAGED_DIRECTORIES:
        variable = "dir_" + name.replace("_cds_fasta", "_fasta")
        assert f'species_tree_materialize_directory "${{{variable}}}"' in text
        assert f'species_tree_archive_directory "${{{variable}}}"' in text
    assert "trap cleanup_genome_evolution_on_exit EXIT" in text
    assert "species_tree_archive_managed_directories" in text
    assert "species_tree_materialize_managed_directories_for_files_mode" in text

    for name in STORE.MANAGED_DIRECTORIES:
        variable = "dir_" + name.replace("_cds_fasta", "_fasta")
        archive_call = f'species_tree_archive_directory "${{{variable}}}"'
        archive_index = text.index(archive_call)
        remaining_references = [
            match.start()
            for match in re.finditer(rf"\$\{{{re.escape(variable)}\}}", text)
            if match.start() >= archive_index + len(archive_call)
        ]
        assert not remaining_references, f"{variable} is referenced after its archive point"


def test_progress_summary_reports_managed_species_tree_storage():
    text = PROGRESS_CORE_PATH.read_text(encoding="utf-8")
    assert 'dir_species_tree="${gg_workspace_output_dir}/species_tree"' in text
    assert 'species_tree_output_store.py" status' in text


def test_invalid_compression_level_is_rejected():
    with pytest.raises(STORE.SpeciesTreeArchiveError, match="from 0 through 9"):
        STORE._validate_options("adaptive", 10)


def test_species_directory_guard_reuses_server_and_keeps_checks(tmp_path):
    root = tmp_path / "species_tree"
    root.mkdir()
    raw = root / "single_copy_cds_fasta"
    raw.mkdir()
    (raw / "file").write_text("payload")
    _write_marked_archive(root, raw.name, [(f"{raw.name}/other", b"archive")])
    linked = root / "single_copy_mafft"
    linked.mkdir()
    (linked / "broken").symlink_to(tmp_path / "absent")
    _write_marked_archive(root, "single_copy_trimal", [("single_copy_trimal/../unexpected", b"unsafe")])
    (root / "single_copy_iqtree_pep.zip").symlink_to(tmp_path / "absent")
    (root / "single_copy_iqtree_dna.zip").write_bytes(b"broken")

    # Exercise the exact core guard in the owning shell, including after errors.
    core = CORE_PATH.read_text()
    guard = core[core.index("species_tree_check_directory() {"):core.index("species_tree_archive_directory() {")]
    program = r'''set -euo pipefail
gg_support_dir=$1
dir_species_tree=$2
source "$gg_support_dir/gg_util.sh"
''' + guard + r'''
species_tree_check_directory "$dir_species_tree/single_copy_cds_fasta"
pid=$GG_ARTIFACT_SERVER_PROCESS_PID
for name in single_copy_mafft single_copy_trimal single_copy_iqtree_pep single_copy_iqtree_dna; do
    if species_tree_check_directory "$dir_species_tree/$name"; then exit 9; fi
    test "$pid" = "$GG_ARTIFACT_SERVER_PROCESS_PID"
done
species_tree_check_directory "$dir_species_tree/single_copy_cds_fasta"
'''
    proc = subprocess.run(["bash", "-c", program, "guard", str(MODULE_PATH.parent), str(root)],
                          text=True, capture_output=True, timeout=30)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "Symlinked source file" in proc.stderr
    assert "Unsafe ZIP member" in proc.stderr
    assert "Symlinked ZIP archive" in proc.stderr
    assert "Failed to inspect" in proc.stderr
    assert (raw / "file").read_text() == "payload"
    assert STORE.count_matching_files(root, raw.name, "*") == 2
