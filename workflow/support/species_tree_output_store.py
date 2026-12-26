#!/usr/bin/env python3
"""Manage high-file-count species-tree stage directories as visible ZIP files."""

from __future__ import annotations

import argparse
import contextlib
import errno
import fcntl
import fnmatch
import hashlib
import json
import math
import os
import shutil
import stat
import sys
import tempfile
import time
import uuid
import zipfile
from pathlib import Path, PurePosixPath
from typing import BinaryIO, Callable, Iterable, Iterator, NamedTuple, Sequence

SUPPORT_DIR = Path(__file__).resolve().parent
if str(SUPPORT_DIR) not in sys.path:
    sys.path.insert(0, str(SUPPORT_DIR))

try:
    from .filesystem_io import exclusive_partial, fsync_directory, publish_verified_file
    from .filesystem_io import strict_fsync_directory as _fsync_directory
except ImportError:  # direct script execution
    from filesystem_io import exclusive_partial, fsync_directory, publish_verified_file
    from filesystem_io import strict_fsync_directory as _fsync_directory


SCHEMA_VERSION = 1
COMMENT_PREFIX = b"GeneGalleon species-tree directory archive\n"
MANAGED_DIRECTORIES = (
    "single_copy_cds_fasta",
    "single_copy_mafft",
    "single_copy_trimal",
    "single_copy_iqtree_pep",
    "single_copy_iqtree_dna",
)
ALREADY_COMPRESSED_SUFFIXES = {
    ".7z",
    ".bz2",
    ".gz",
    ".jpeg",
    ".jpg",
    ".pdf",
    ".png",
    ".rar",
    ".tgz",
    ".xz",
    ".zip",
    ".zst",
}


class SpeciesTreeArchiveError(RuntimeError):
    """Raised when a managed species-tree archive is unsafe or inconsistent."""


def validate_progress_interval(interval: float) -> None:
    if not math.isfinite(interval) or interval < 0:
        raise SpeciesTreeArchiveError("--progress-interval must be finite and non-negative")


class ProgressReporter:
    def __init__(self, interval: float) -> None:
        self.interval = max(0.0, float(interval))
        self.last = 0.0

    def update(self, *, force: bool = False, **fields: object) -> None:
        now = time.monotonic()
        if not force and self.interval > 0 and now - self.last < self.interval:
            return
        self.last = now
        print(
            "progress\t" + json.dumps(fields, sort_keys=True),
            file=sys.stderr,
            flush=True,
        )


def _directory_name(value: str) -> str:
    if value not in MANAGED_DIRECTORIES:
        expected = ", ".join(MANAGED_DIRECTORIES)
        raise SpeciesTreeArchiveError(f"Unsupported species-tree directory {value!r}; expected one of: {expected}")
    return value


def _selected_directories(values: Sequence[str] | None) -> tuple[str, ...]:
    if not values:
        return MANAGED_DIRECTORIES
    selected: list[str] = []
    for value in values:
        name = _directory_name(value)
        if name not in selected:
            selected.append(name)
    return tuple(selected)


def _archive_path(root: Path, name: str) -> Path:
    return root / f"{name}.zip"


def _raw_path(root: Path, name: str) -> Path:
    return root / name


def _assert_regular_path(path: Path, description: str) -> None:
    if path.is_symlink():
        raise SpeciesTreeArchiveError(f"Symlinked {description} is not supported: {path}")


@contextlib.contextmanager
def _store_lock(root: Path) -> Iterator[int]:
    root.mkdir(parents=True, exist_ok=True)
    directory_fd = os.open(root, os.O_RDONLY)
    fcntl.flock(directory_fd, fcntl.LOCK_EX)
    try:
        yield directory_fd
    finally:
        fcntl.flock(directory_fd, fcntl.LOCK_UN)
        os.close(directory_fd)


def _cleanup_stale_partials(root: Path, name: str) -> None:
    patterns = (
        f".{name}.zip.partial.*",
        f".{name}.materialize.partial.*",
    )
    for pattern in patterns:
        for path in root.glob(pattern):
            _assert_regular_path(path, "partial archive path")
            if path.is_dir():
                shutil.rmtree(path)
            elif path.exists():
                path.unlink()


def _compression_for(path: Path, compression: str) -> int:
    if compression == "store":
        return zipfile.ZIP_STORED
    if compression == "deflate":
        return zipfile.ZIP_DEFLATED
    if path.suffix.lower() in ALREADY_COMPRESSED_SUFFIXES:
        return zipfile.ZIP_STORED
    return zipfile.ZIP_DEFLATED


class _Signature(NamedTuple):
    device: int
    inode: int
    size: int
    mtime_ns: int
    ctime_ns: int
    mode: int
    nlink: int


def _stat_signature(value: os.stat_result) -> _Signature:
    return _Signature(
        value.st_dev,
        value.st_ino,
        value.st_size,
        value.st_mtime_ns,
        value.st_ctime_ns,
        value.st_mode,
        value.st_nlink,
    )


def _signature(path: Path) -> _Signature:
    return _stat_signature(path.stat())


def _source_inventory(
    raw_path: Path,
    *,
    validate_only: bool = False,
    signatures: dict[Path, _Signature] | None = None,
    expected_signatures: dict[Path, _Signature] | None = None,
) -> tuple[list[Path], list[Path]]:
    directories: list[Path] = [raw_path]
    files: list[Path] = []
    remaining = expected_signatures.copy() if expected_signatures is not None else None
    shape_changed = False
    changed_path: Path | None = None

    def check_entry(path: Path, description: str) -> int:
        nonlocal shape_changed, changed_path
        try:
            entry = path.lstat()
        except (FileNotFoundError, NotADirectoryError) as exc:
            raise SpeciesTreeArchiveError(f"Source changed during inventory: {path}") from exc
        if stat.S_ISLNK(entry.st_mode):
            raise SpeciesTreeArchiveError(f"Symlinked {description} is not supported: {path}")
        if signatures is not None:
            signatures[path] = _stat_signature(entry)
        if remaining is not None:
            original = remaining.pop(path, None)
            if _stat_signature(entry) != original:
                if original is None or stat.S_IFMT(entry.st_mode) != stat.S_IFMT(original.mode):
                    shape_changed = True
                elif changed_path is None:
                    changed_path = path
        return entry.st_mode

    def raise_walk_error(exc: OSError) -> None:
        raise SpeciesTreeArchiveError(f"Failed to scan {raw_path}: {exc}") from exc

    if not stat.S_ISDIR(check_entry(raw_path, "managed directory")):
        raise SpeciesTreeArchiveError(f"Managed path is not a directory: {raw_path}")
    for current_root, directory_names, file_names in os.walk(raw_path, onerror=raise_walk_error):
        current = Path(current_root)
        for directory_name in directory_names:
            directory = current / directory_name
            if not stat.S_ISDIR(check_entry(directory, "source directory")):
                raise SpeciesTreeArchiveError(f"Source directory changed: {directory}")
            if not validate_only:
                directories.append(directory)
        for file_name in file_names:
            path = current / file_name
            if not stat.S_ISREG(check_entry(path, "source file")):
                raise SpeciesTreeArchiveError(f"Non-regular source file is not supported: {path}")
            if not validate_only:
                files.append(path)
    # Report added or missing names before their parent directory's timestamp change.
    if remaining or shape_changed:
        raise SpeciesTreeArchiveError(f"Source inventory changed while {raw_path.name} was being archived")
    if changed_path is not None:
        raise SpeciesTreeArchiveError(f"Source changed while archiving: {changed_path}")
    if validate_only:
        return directories, files
    return (
        sorted(
            directories,
            key=lambda path: (
                len(path.relative_to(raw_path).parts),
                path.relative_to(raw_path).as_posix(),
            ),
        ),
        sorted(files, key=lambda path: path.relative_to(raw_path).as_posix()),
    )


def _iter_source_files(raw_path: Path) -> list[Path]:
    return _source_inventory(raw_path)[1]


def _raw_to_zip_peak_bytes(logical_bytes: int, file_count: int) -> int:
    return logical_bytes + max(64 * 1024, (logical_bytes + 99) // 100) + file_count * 512 + 1024 * 1024


def _zip_to_raw_requirements(
    filesystem_stats: os.statvfs_result,
    file_members: Sequence[zipfile.ZipInfo],
    directory_members: Sequence[zipfile.ZipInfo],
) -> tuple[int, int]:
    block_size = int(filesystem_stats.f_frsize or filesystem_stats.f_bsize or 4096)
    allocated_file_bytes = sum(
        ((int(info.file_size) + block_size - 1) // block_size) * block_size for info in file_members
    )
    directory_names = {PurePosixPath(info.filename).as_posix().rstrip("/") for info in directory_members}
    for info in file_members:
        parent = PurePosixPath(info.filename).parent
        while parent.as_posix() != ".":
            directory_names.add(parent.as_posix())
            parent = parent.parent
    # The temporary extraction root and every explicit or implicit archived
    # directory can consume a block and an inode while the source ZIP exists.
    directory_count = len(directory_names) + 1
    return (
        allocated_file_bytes + directory_count * block_size,
        len(file_members) + directory_count,
    )


def _check_source(path: Path, original: _Signature, *, dir_fd: int | None = None) -> None:
    try:
        current = os.lstat(path.name, dir_fd=dir_fd) if dir_fd is not None else path.lstat()
    except (FileNotFoundError, NotADirectoryError) as exc:
        raise SpeciesTreeArchiveError(f"Source changed while archiving: {path}") from exc
    if _stat_signature(current) != original:
        raise SpeciesTreeArchiveError(f"Source changed while archiving: {path}")


def _open_source(path: Path, original: _Signature) -> BinaryIO:
    def checked_opener(name: str, flags: int) -> int:
        # Don't wait for a FIFO writer before fstat can reject a replacement.
        fd = os.open(name, flags | os.O_NOFOLLOW | os.O_NONBLOCK)
        try:
            if _stat_signature(os.fstat(fd)) != original:
                raise SpeciesTreeArchiveError(f"Source changed while archiving: {path}")
        except BaseException:
            os.close(fd)
            raise
        return fd

    try:
        return open(path, "rb", opener=checked_opener)
    except OSError as exc:
        raise SpeciesTreeArchiveError(f"Source changed or inaccessible while archiving: {path}: {exc}") from exc


def _source_digest(source: BinaryIO) -> str:
    digest = hashlib.sha256()
    for chunk in iter(lambda: source.read(1024 * 1024), b""):
        digest.update(chunk)
    return digest.hexdigest()


def _revalidate_sources(
    name: str, signatures: dict[Path, _Signature], archived_digests: dict[Path, str]
) -> None:
    for path, signature in signatures.items():
        _check_source(path, signature)

    # Share only a freshly verified digest for identical hardlink signatures.
    # Cleanup must read remaining links again after each unlink changes ctime.
    shared_digests: dict[_Signature, str] = {}
    for path, archived_digest in archived_digests.items():
        original = signatures[path]
        current_digest = shared_digests.get(original) if original.nlink > 1 else None
        if current_digest is None:
            with _open_source(path, original) as source:
                current_digest = _source_digest(source)
        if current_digest != archived_digest:
            raise SpeciesTreeArchiveError(f"Source changed while {name} was being archived: {path}")
        if original.nlink > 1:
            shared_digests[original] = current_digest


def _verify_remaining_hardlink(
    path: Path, dir_fd: int, expected: _Signature, archived_digest: str
) -> _Signature:
    # Our earlier unlink changed ctime. Verify the expected link count and
    # archived bytes before trusting the new ctime for the final name check.
    def open_link(name: str, flags: int) -> int:
        return os.open(name, flags | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=dir_fd)

    try:
        with open(path.name, "rb", opener=open_link) as source:
            current = _stat_signature(os.fstat(source.fileno()))
            if current != expected._replace(ctime_ns=current.ctime_ns) or _source_digest(source) != archived_digest:
                raise SpeciesTreeArchiveError(f"Source changed during cleanup: {path}")
            return current
    except OSError as exc:
        raise SpeciesTreeArchiveError(f"Source changed or inaccessible during cleanup: {path}: {exc}") from exc


def _remove_archived_sources(
    root_fd: int,
    directories: Sequence[Path],
    files: Sequence[Path],
    signatures: dict[Path, _Signature],
    archived_digests: dict[Path, str],
) -> None:
    # Traverse only the archived names. Pin each directory before operating on
    # its children so a replacement cannot redirect an unlink through a symlink.
    children: dict[Path, list[Path]] = {directory: [] for directory in directories}
    for directory in directories[1:]:
        children[directory.parent].append(directory)
    for path in files:
        children[path.parent].append(path)

    remaining_links: dict[_Signature, int] = {}

    def remove_file(path: Path, dir_fd: int) -> None:
        original = signatures[path]
        expected = original
        if original.nlink > 1 and original in remaining_links:
            expected = _verify_remaining_hardlink(
                path, dir_fd, original._replace(nlink=remaining_links[original]), archived_digests[path]
            )
        _check_source(path, expected, dir_fd=dir_fd)
        os.unlink(path.name, dir_fd=dir_fd)
        if expected.nlink > 1:
            remaining_links[original] = expected.nlink - 1

    def remove_directory(directory: Path, parent_fd: int) -> None:
        original = signatures[directory]
        try:
            fd = os.open(directory.name, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=parent_fd)
        except OSError as exc:
            raise SpeciesTreeArchiveError(f"Source changed or inaccessible during cleanup: {directory}: {exc}") from exc
        try:
            if _stat_signature(os.fstat(fd)) != original:
                raise SpeciesTreeArchiveError(f"Source changed during cleanup: {directory}")
            for child in children[directory]:
                if child in children:
                    remove_directory(child, fd)
                else:
                    remove_file(child, fd)

            # Our own unlinks can change size and timestamps. Check identity
            # while the inode is still pinned and let rmdir reject new entries.
            current = os.lstat(directory.name, dir_fd=parent_fd)
            if (
                current.st_dev != original.device
                or current.st_ino != original.inode
                or current.st_mode != original.mode
            ):
                raise SpeciesTreeArchiveError(f"Source changed during cleanup: {directory}")
            os.rmdir(directory.name, dir_fd=parent_fd)
        except OSError as exc:
            if exc.errno not in {errno.ENOTEMPTY, errno.EEXIST, errno.ENOENT, errno.ENOTDIR}:
                raise
            raise SpeciesTreeArchiveError(f"Source changed during cleanup: {directory}: {exc}") from exc
        finally:
            os.close(fd)

    remove_directory(directories[0], root_fd)


def _archive_comment(name: str, file_count: int, directory_count: int) -> bytes:
    payload = {
        "schema_version": SCHEMA_VERSION,
        "directory": name,
        "file_count": file_count,
        "directory_count": directory_count,
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    return COMMENT_PREFIX + json.dumps(payload, sort_keys=True).encode("utf-8")


def _read_archive_metadata(archive: zipfile.ZipFile, path: Path) -> dict:
    if not archive.comment.startswith(COMMENT_PREFIX):
        raise SpeciesTreeArchiveError(f"Refusing to manage a ZIP without a GeneGalleon species-tree marker: {path}")
    try:
        payload = json.loads(archive.comment[len(COMMENT_PREFIX) :].decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SpeciesTreeArchiveError(f"Invalid archive metadata in {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise SpeciesTreeArchiveError(f"Archive metadata must be a JSON object in {path}")
    if type(payload.get("schema_version")) is not int or payload.get("schema_version") != SCHEMA_VERSION:
        raise SpeciesTreeArchiveError(
            f"Unsupported species-tree archive schema in {path}: {payload.get('schema_version')!r}"
        )
    return payload


def _validated_members(
    archive: zipfile.ZipFile,
    path: Path,
    expected_name: str,
) -> tuple[list[zipfile.ZipInfo], list[zipfile.ZipInfo]]:
    payload = _read_archive_metadata(archive, path)
    if payload.get("directory") != expected_name:
        raise SpeciesTreeArchiveError(f"Archive directory mismatch in {path}: {payload.get('directory')!r}")
    file_members: list[zipfile.ZipInfo] = []
    directory_members: list[zipfile.ZipInfo] = []
    seen: set[str] = set()
    file_names: set[str] = set()
    prefix = f"{expected_name}/"
    for info in archive.infolist():
        member = PurePosixPath(info.filename)
        canonical_name = member.as_posix()
        canonical_archive_name = f"{canonical_name}/" if info.is_dir() else canonical_name
        root_directory_member = info.is_dir() and canonical_name == expected_name
        if (
            canonical_name in seen
            or info.filename.startswith("/")
            or "\\" in info.filename
            or canonical_archive_name != info.filename
            or ".." in member.parts
            or (not root_directory_member and (not info.filename.startswith(prefix) or len(member.parts) < 2))
        ):
            raise SpeciesTreeArchiveError(f"Unsafe ZIP member in {path}: {info.filename!r}")
        seen.add(canonical_name)
        mode = info.external_attr >> 16
        if stat.S_ISLNK(mode):
            raise SpeciesTreeArchiveError(f"Symlinked ZIP members are not supported in {path}: {info.filename}")
        if info.is_dir():
            directory_members.append(info)
        else:
            file_members.append(info)
            file_names.add(canonical_name)
    for canonical_name in seen:
        parent = PurePosixPath(canonical_name).parent
        while parent.as_posix() not in {".", expected_name}:
            if parent.as_posix() in file_names:
                raise SpeciesTreeArchiveError(f"ZIP member is nested below a file in {path}: {canonical_name!r}")
            parent = parent.parent
    expected_count = payload.get("file_count")
    if type(expected_count) is not int or expected_count != len(file_members):
        raise SpeciesTreeArchiveError(
            f"Archive file count differs from its metadata in {path}: "
            f"metadata={expected_count!r}, actual={len(file_members)}"
        )
    expected_directory_count = payload.get("directory_count")
    if expected_directory_count is not None and (
        type(expected_directory_count) is not int or expected_directory_count != len(directory_members)
    ):
        raise SpeciesTreeArchiveError(
            f"Archive directory count differs from its metadata in {path}: "
            f"metadata={expected_directory_count!r}, actual={len(directory_members)}"
        )
    return file_members, directory_members


def _verify_member_payloads(
    archive: zipfile.ZipFile,
    path: Path,
    members: Sequence[zipfile.ZipInfo],
    *,
    progress_callback: Callable[..., None] | None = None,
) -> int:
    total_bytes = sum(int(info.file_size) for info in members)
    completed_bytes = 0
    completed_files = 0
    if progress_callback is not None:
        progress_callback(
            force=True,
            phase="verifying",
            current_zip=path.name,
            verify_files_completed=0,
            verify_files_total=len(members),
            verify_bytes_completed=0,
            verify_bytes_total=total_bytes,
        )
    for info in members:
        try:
            with archive.open(info, "r") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    completed_bytes += len(chunk)
                    if progress_callback is not None:
                        progress_callback(
                            phase="verifying",
                            current_zip=path.name,
                            verify_files_completed=completed_files,
                            verify_files_total=len(members),
                            verify_bytes_completed=completed_bytes,
                            verify_bytes_total=total_bytes,
                        )
        except zipfile.BadZipFile as exc:
            raise SpeciesTreeArchiveError(f"CRC verification failed in {path}: {info.filename}") from exc
        completed_files += 1
    if progress_callback is not None:
        progress_callback(
            force=True,
            phase="verifying",
            current_zip=path.name,
            verify_files_completed=completed_files,
            verify_files_total=len(members),
            verify_bytes_completed=completed_bytes,
            verify_bytes_total=total_bytes,
        )
    return completed_bytes


def verify_archive(
    root: Path,
    name: str,
    *,
    check_crc: bool = True,
    progress_callback: Callable[..., None] | None = None,
) -> dict:
    path = _archive_path(root, name)
    _assert_regular_path(path, "ZIP archive")
    if not path.exists():
        return {
            "directory": name,
            "state": "absent",
            "files": 0,
            "verification_mode": "deep" if check_crc else "quick",
            "verified_payload_bytes": 0,
        }
    if not path.is_file():
        raise SpeciesTreeArchiveError(f"Archive path is not a file: {path}")
    try:
        with zipfile.ZipFile(path, "r") as archive:
            members, directory_members = _validated_members(
                archive,
                path,
                name,
            )
            verified_payload_bytes = (
                _verify_member_payloads(
                    archive,
                    path,
                    members,
                    progress_callback=progress_callback,
                )
                if check_crc
                else 0
            )
    except (OSError, RuntimeError, zipfile.BadZipFile) as exc:
        raise SpeciesTreeArchiveError(f"Failed to verify {path}: {exc}") from exc
    required_bytes, required_inodes = _zip_to_raw_requirements(
        os.statvfs(root),
        members,
        directory_members,
    )
    return {
        "directory": name,
        "state": "archived",
        "files": len(members),
        "logical_bytes": sum(int(info.file_size) for info in members),
        "zip_bytes": path.stat().st_size,
        "raw_materialize_allocated_bytes": required_bytes,
        "raw_materialize_required_inodes": required_inodes,
        "verification_mode": "deep" if check_crc else "quick",
        "verified_payload_bytes": verified_payload_bytes,
    }


def _source_zip_info(archive_name: str, original: _Signature) -> zipfile.ZipInfo:
    # Match ZipInfo.from_file(strict_timestamps=False) without following the path again.
    date_time = time.localtime(original.mtime_ns / 1_000_000_000)[:6]
    if date_time[0] < 1980:
        date_time = (1980, 1, 1, 0, 0, 0)
    elif date_time[0] > 2107:
        date_time = (2107, 12, 31, 23, 59, 59)
    info = zipfile.ZipInfo(archive_name, date_time)
    info.external_attr = (original.mode & 0xFFFF) << 16
    if info.is_dir():
        info.external_attr |= 0x10
    else:
        info.file_size = original.size
    return info


def pack_directory(
    root: Path,
    name: str,
    *,
    compression: str = "adaptive",
    compression_level: int = 6,
    available_bytes: int | None = None,
    progress_callback: Callable[..., None] | None = None,
    include_metrics: bool = False,
) -> dict:
    name = _directory_name(name)
    _validate_options(compression, compression_level)
    root = root.resolve()
    raw_path = _raw_path(root, name)
    archive_path = _archive_path(root, name)
    with _store_lock(root) as root_fd:
        _cleanup_stale_partials(root, name)
        _assert_regular_path(archive_path, "ZIP archive")
        if not raw_path.exists():
            if archive_path.exists():
                return verify_archive(root, name, check_crc=False)
            return {"directory": name, "state": "absent", "files": 0}
        if not raw_path.is_dir():
            raise SpeciesTreeArchiveError(f"Managed path is not a directory: {raw_path}")
        if archive_path.exists():
            verify_archive(root, name, check_crc=False)
            raise SpeciesTreeArchiveError(
                f"Both raw and ZIP forms exist for {name}. Run materialize first to "
                "merge them safely before packing again."
            )

        signatures: dict[Path, _Signature] = {}
        directories, files = _source_inventory(raw_path, signatures=signatures)
        total_source_bytes = sum(signatures[path].size for path in files)
        estimated_peak_new_bytes = _raw_to_zip_peak_bytes(total_source_bytes, len(files))
        filesystem_free_bytes = int(shutil.disk_usage(root).free)
        effective_available_bytes = filesystem_free_bytes
        if available_bytes is not None:
            if available_bytes < 0:
                raise SpeciesTreeArchiveError("available_bytes must be non-negative")
            effective_available_bytes = min(
                effective_available_bytes,
                int(available_bytes),
            )
        if estimated_peak_new_bytes > effective_available_bytes:
            raise SpeciesTreeArchiveError(
                "Insufficient temporary space for raw-to-ZIP conversion: "
                f"estimated_peak_new_bytes={estimated_peak_new_bytes}, "
                f"effective_available_bytes={effective_available_bytes}. "
                "Pass quota remaining as --available-bytes for a quota-aware preflight."
            )
        archived_digests: dict[Path, str] = {}
        partial_path = root / f".{name}.zip.partial.{os.getpid()}.{uuid.uuid4().hex}"
        completed_source_bytes = 0
        completed_files = 0
        if progress_callback is not None:
            progress_callback(
                force=True,
                phase="packing",
                directory=name,
                files_completed=0,
                files_total=len(files),
                bytes_completed=0,
                bytes_total=total_source_bytes,
            )
        with exclusive_partial(partial_path) as output:
            with zipfile.ZipFile(
                output,
                "w",
                compression=zipfile.ZIP_DEFLATED,
                compresslevel=compression_level,
                allowZip64=True,
            ) as archive:
                for path in directories:
                    relative = path.relative_to(raw_path).as_posix()
                    archive_name = f"{name}/" if relative == "." else f"{name}/{relative}/"
                    info = _source_zip_info(archive_name, signatures[path])
                    info.compress_type = zipfile.ZIP_STORED
                    archive.writestr(info, b"")
                for path in files:
                    digest = hashlib.sha256()
                    relative = path.relative_to(raw_path).as_posix()
                    original = signatures[path]
                    info = _source_zip_info(f"{name}/{relative}", original)
                    info.compress_type = _compression_for(path, compression)
                    with _open_source(path, original) as source, archive.open(info, "w", force_zip64=True) as destination:

                        class ProgressDestination:
                            def write(
                                self,
                                chunk: bytes,
                                *,
                                _digest: "hashlib._Hash" = digest,
                                _completed_files: int = completed_files,
                            ) -> int:
                                nonlocal completed_source_bytes
                                written = destination.write(chunk)
                                _digest.update(memoryview(chunk)[:written])
                                completed_source_bytes += int(written)
                                if progress_callback is not None:
                                    progress_callback(
                                        phase="packing",
                                        directory=name,
                                        files_completed=_completed_files,
                                        files_total=len(files),
                                        bytes_completed=completed_source_bytes,
                                        bytes_total=total_source_bytes,
                                    )
                                return int(written)

                        shutil.copyfileobj(
                            source,
                            ProgressDestination(),
                            length=1024 * 1024,
                        )
                    archived_digests[path] = digest.hexdigest()
                    completed_files += 1
                archive.comment = _archive_comment(name, len(files), len(directories))

            output.flush()
            verified = os.fstat(output.fileno())
            with zipfile.ZipFile(output, "r") as archive:
                members, _ = _validated_members(
                    archive,
                    partial_path,
                    name,
                )
                _verify_member_payloads(
                    archive,
                    partial_path,
                    members,
                    progress_callback=progress_callback,
                )
            _revalidate_sources(name, signatures, archived_digests)
            # Check every name again after all hashing, including earlier files and shared hardlinks.
            _source_inventory(raw_path, validate_only=True, expected_signatures=signatures)

            publish_verified_file(
                output, archive_path, verified, sync_directory=_fsync_directory, error_type=SpeciesTreeArchiveError
            )
            try:
                _remove_archived_sources(root_fd, directories, files, signatures, archived_digests)
            except SpeciesTreeArchiveError as exc:
                raise SpeciesTreeArchiveError(f"{exc}. ZIP retained for recovery: {archive_path}") from exc
            _fsync_directory(root)
    result = {
        "directory": name,
        "state": "archived",
        "files": len(files),
    }
    if include_metrics:
        result.update(
            {
                "zip_bytes": archive_path.stat().st_size,
                "estimated_peak_new_bytes": estimated_peak_new_bytes,
                "filesystem_free_bytes": filesystem_free_bytes,
                "effective_available_bytes": effective_available_bytes,
            }
        )
    return result


def _safe_destination(base: Path, member_name: str, *, resolved_base: Path | None = None) -> Path:
    destination = base.joinpath(*PurePosixPath(member_name).parts)
    try:
        if resolved_base is None:
            resolved_base = base.resolve()
        destination.resolve().relative_to(resolved_base)
    except ValueError as exc:
        raise SpeciesTreeArchiveError(f"ZIP member escapes its extraction root: {member_name!r}") from exc
    return destination


def _check_materialization_space(
    root: Path,
    members: Sequence[zipfile.ZipInfo],
    directory_members: Sequence[zipfile.ZipInfo],
    available_bytes: int | None,
) -> dict[str, int]:
    filesystem_stats = os.statvfs(root)
    required_bytes, required_inodes = _zip_to_raw_requirements(
        filesystem_stats,
        members,
        directory_members,
    )
    filesystem_free_bytes = filesystem_stats.f_bavail * filesystem_stats.f_frsize
    effective_available_bytes = filesystem_free_bytes
    if available_bytes is not None:
        if int(available_bytes) < 0:
            raise SpeciesTreeArchiveError("available_bytes must be non-negative")
        effective_available_bytes = min(
            effective_available_bytes,
            int(available_bytes),
        )
    if required_bytes > effective_available_bytes:
        raise SpeciesTreeArchiveError(
            "Insufficient temporary space for ZIP-to-raw conversion: "
            f"allocated_required={required_bytes}, "
            f"effective_available_bytes={effective_available_bytes}. "
            "Pass quota remaining as --available-bytes for a quota-aware "
            "preflight."
        )
    total_inodes = int(filesystem_stats.f_files)
    available_inodes = int(filesystem_stats.f_favail)
    if (
        total_inodes > 0
        and available_inodes >= 0
        and required_inodes > available_inodes
    ):
        raise SpeciesTreeArchiveError(
            "Insufficient filesystem inodes for ZIP-to-raw conversion: "
            f"required={required_inodes}, available={available_inodes}"
        )
    return {
        "required_peak_new_bytes": required_bytes,
        "required_inodes": required_inodes,
        "filesystem_free_bytes": filesystem_free_bytes,
        "effective_available_bytes": effective_available_bytes,
    }


def _restore_member_metadata(target: Path, info: zipfile.ZipInfo) -> None:
    mode = info.external_attr >> 16
    if mode:
        target.chmod(stat.S_IMODE(mode))
    modified = time.mktime((*info.date_time, 0, 0, -1))
    os.utime(target, (modified, modified))


def _extract_members(
    archive: zipfile.ZipFile,
    name: str,
    destination: Path,
    members: Sequence[zipfile.ZipInfo],
    directory_members: Sequence[zipfile.ZipInfo],
    *,
    progress_callback: Callable[..., None] | None = None,
) -> dict[Path, zipfile.ZipInfo]:
    # Fix the containment boundary before callbacks can redirect the staging path.
    # Keep lexical paths for writes and directory metadata lookups.
    resolved_base = destination.resolve()

    # Keep staging directories writable. TemporaryDirectory may otherwise chmod
    # a staged file during cleanup, changing its live hard link as well.
    directory_metadata: dict[Path, zipfile.ZipInfo] = {}
    total_bytes = sum(int(info.file_size) for info in members)
    completed_bytes = 0
    completed_files = 0
    if progress_callback is not None:
        progress_callback(
            force=True,
            phase="materializing",
            directory=name,
            files_completed=0,
            files_total=len(members),
            bytes_completed=0,
            bytes_total=total_bytes,
        )
    for info in sorted(
        directory_members,
        key=lambda item: len(PurePosixPath(item.filename).parts),
    ):
        target = _safe_destination(destination, info.filename, resolved_base=resolved_base)
        target.mkdir(parents=True, exist_ok=True)
        directory_metadata[target] = info
    for info in members:
        target = _safe_destination(destination, info.filename, resolved_base=resolved_base)
        target.parent.mkdir(parents=True, exist_ok=True)
        with archive.open(info, "r") as source, target.open("wb") as output:

            class ProgressOutput:
                def write(
                    self,
                    chunk: bytes,
                    *,
                    _completed_files: int = completed_files,
                ) -> int:
                    nonlocal completed_bytes
                    written = output.write(chunk)
                    completed_bytes += int(written)
                    if progress_callback is not None:
                        progress_callback(
                            phase="materializing",
                            directory=name,
                            files_completed=_completed_files,
                            files_total=len(members),
                            bytes_completed=completed_bytes,
                            bytes_total=total_bytes,
                        )
                    return int(written)

            shutil.copyfileobj(
                source,
                ProgressOutput(),
                length=1024 * 1024,
            )
            output.flush()
            os.fsync(output.fileno())
        _restore_member_metadata(target, info)
        completed_files += 1
    return directory_metadata


def materialize_directory(
    root: Path,
    name: str,
    *,
    available_bytes: int | None = None,
    progress_callback: Callable[..., None] | None = None,
    include_metrics: bool = False,
) -> dict:
    name = _directory_name(name)
    raw_path = _raw_path(root, name)
    archive_path = _archive_path(root, name)
    with _store_lock(root), contextlib.ExitStack() as cleanup:
        _cleanup_stale_partials(root, name)
        _assert_regular_path(raw_path, "managed directory")
        _assert_regular_path(archive_path, "ZIP archive")
        if not archive_path.exists():
            if not raw_path.exists():
                return {"directory": name, "state": "absent", "files": 0}
            if not raw_path.is_dir():
                raise SpeciesTreeArchiveError(f"Managed path is not a directory: {raw_path}")
            return {
                "directory": name,
                "state": "raw",
                "files": len(_iter_source_files(raw_path)),
            }
        if not archive_path.is_file():
            raise SpeciesTreeArchiveError(f"Archive path is not a file: {archive_path}")

        archive_signature = _signature(archive_path)
        try:
            with zipfile.ZipFile(archive_path, "r") as archive:
                members, directory_members = _validated_members(archive, archive_path, name)
                space = _check_materialization_space(root, members, directory_members, available_bytes)
                staging = tempfile.TemporaryDirectory(
                    prefix=f".{name}.materialize.partial.", dir=root, ignore_cleanup_errors=True,
                )
                temporary = Path(cleanup.enter_context(staging))
                extracted = temporary / name
                extracted.mkdir()
                directory_metadata = _extract_members(
                    archive, name, temporary, members, directory_members, progress_callback=progress_callback
                )
            if _signature(archive_path) != archive_signature:
                raise SpeciesTreeArchiveError(f"Archive changed during materialization: {archive_path}")
            if raw_path.exists():
                if not raw_path.is_dir():
                    raise SpeciesTreeArchiveError(f"Managed path is not a directory: {raw_path}")
                _source_inventory(raw_path)
                extracted_directories, extracted_files = _source_inventory(extracted)
                new_directories: list[tuple[Path, Path]] = []
                for source_directory in extracted_directories[1:]:
                    relative = source_directory.relative_to(extracted)
                    destination_directory = raw_path / relative
                    if destination_directory.exists():
                        if destination_directory.is_symlink() or not destination_directory.is_dir():
                            raise SpeciesTreeArchiveError(
                                f"Live path conflicts with an archived directory: {destination_directory}"
                            )
                    else:
                        destination_directory.mkdir(parents=True)
                        new_directories.append((source_directory, destination_directory))
                for source in extracted_files:
                    relative = source.relative_to(extracted)
                    destination = raw_path / relative
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    try:
                        # Claim only a missing name. Staging cleanup drops the temporary link.
                        os.link(source, destination, follow_symlinks=False)
                    except FileExistsError as exc:
                        if not stat.S_ISREG(destination.lstat().st_mode):
                            raise SpeciesTreeArchiveError(
                                f"Live path conflicts with an archived file: {destination}"
                            ) from exc
                for source_directory, destination_directory in reversed(new_directories):
                    info = directory_metadata.get(source_directory)
                    if info is None:
                        shutil.copystat(source_directory, destination_directory)
                    else:
                        _restore_member_metadata(destination_directory, info)
            else:
                for target, info in reversed(directory_metadata.items()):
                    _restore_member_metadata(target, info)
                os.replace(extracted, raw_path)
            _fsync_directory(raw_path)
            if _signature(archive_path) != archive_signature:
                raise SpeciesTreeArchiveError(f"Archive changed during materialization: {archive_path}")
            archive_path.unlink()
            fsync_directory(root)
        except (OSError, RuntimeError, zipfile.BadZipFile) as exc:
            raise SpeciesTreeArchiveError(f"Failed to materialize {archive_path}: {exc}") from exc
    result = {"directory": name, "state": "raw", "files": len(members)}
    if include_metrics:
        result.update(space)
    return result


def status(root: Path, names: Iterable[str]) -> list[dict]:
    records: list[dict] = []
    with _store_lock(root):
        for name in names:
            raw_path = _raw_path(root, name)
            archive_path = _archive_path(root, name)
            _assert_regular_path(raw_path, "managed directory")
            _assert_regular_path(archive_path, "ZIP archive")
            if raw_path.exists() and not raw_path.is_dir():
                raise SpeciesTreeArchiveError(f"Managed path is not a directory: {raw_path}")
            if raw_path.is_dir():
                raw_inventory = _iter_source_files(raw_path)
                raw_files = len(raw_inventory)
                raw_bytes = sum(int(path.stat().st_size) for path in raw_inventory)
                estimated_peak_new_bytes = _raw_to_zip_peak_bytes(raw_bytes, raw_files)
            else:
                raw_files = 0
                raw_bytes = 0
                estimated_peak_new_bytes = 0
            archived_files = 0
            archived_logical_bytes = 0
            zip_bytes = 0
            raw_materialize_allocated_bytes = 0
            raw_materialize_required_inodes = 0
            if archive_path.exists():
                archive_status = verify_archive(root, name, check_crc=False)
                archived_files = int(archive_status["files"])
                archived_logical_bytes = int(archive_status.get("logical_bytes", 0))
                zip_bytes = int(archive_status.get("zip_bytes", 0))
                raw_materialize_allocated_bytes = int(archive_status.get("raw_materialize_allocated_bytes", 0))
                raw_materialize_required_inodes = int(archive_status.get("raw_materialize_required_inodes", 0))
            state = (
                "mixed"
                if raw_path.exists() and archive_path.exists()
                else "raw"
                if raw_path.exists()
                else "archived"
                if archive_path.exists()
                else "absent"
            )
            records.append(
                {
                    "directory": name,
                    "state": state,
                    "raw_files": raw_files,
                    "raw_bytes": raw_bytes,
                    "archived_files": archived_files,
                    "archived_logical_bytes": archived_logical_bytes,
                    "zip_bytes": zip_bytes,
                    "estimated_peak_new_bytes": estimated_peak_new_bytes,
                    "raw_materialize_allocated_bytes": raw_materialize_allocated_bytes,
                    "raw_materialize_required_inodes": raw_materialize_required_inodes,
                }
            )
    return records


def count_matching_files(root: Path, name: str, pattern: str) -> int:
    """Count non-hidden, top-level files across raw and archived forms."""
    return _inspect_directory(root, name, pattern)


def validate_directory(root: Path, name: str) -> None:
    """Check both forms under the store lock without collecting matching names."""
    _inspect_directory(root, name, None)


def _inspect_directory(root: Path, name: str, pattern: str | None) -> int:
    name = _directory_name(name)
    raw_path = _raw_path(root, name)
    archive_path = _archive_path(root, name)
    matching_names: set[str] = set()
    with _store_lock(root):
        _assert_regular_path(raw_path, "managed directory")
        _assert_regular_path(archive_path, "ZIP archive")
        if raw_path.exists():
            if not raw_path.is_dir():
                raise SpeciesTreeArchiveError(f"Managed path is not a directory: {raw_path}")
            _, raw_files = _source_inventory(raw_path, validate_only=pattern is None)
            for path in raw_files:
                relative = path.relative_to(raw_path)
                if (
                    len(relative.parts) == 1
                    and not relative.name.startswith(".")
                    and fnmatch.fnmatchcase(relative.name, pattern)
                ):
                    matching_names.add(relative.name)
        if archive_path.exists():
            if not archive_path.is_file():
                raise SpeciesTreeArchiveError(f"Archive path is not a file: {archive_path}")
            try:
                with zipfile.ZipFile(archive_path, "r") as archive:
                    members, _ = _validated_members(archive, archive_path, name)
                    if pattern is None:
                        return 0
                    for info in members:
                        relative = PurePosixPath(info.filename).relative_to(name)
                        if (
                            len(relative.parts) == 1
                            and not relative.name.startswith(".")
                            and fnmatch.fnmatchcase(relative.name, pattern)
                        ):
                            matching_names.add(relative.name)
            except (OSError, RuntimeError, zipfile.BadZipFile) as exc:
                raise SpeciesTreeArchiveError(f"Failed to inspect {archive_path}: {exc}") from exc
    return len(matching_names)


def _validate_options(compression: str, compression_level: int) -> None:
    if compression not in {"adaptive", "deflate", "store"}:
        raise SpeciesTreeArchiveError(f"Invalid compression {compression!r}; expected adaptive, deflate, or store")
    if compression_level < 0 or compression_level > 9:
        raise SpeciesTreeArchiveError("Compression level must be from 0 through 9")


def _emit(records: object) -> None:
    print(json.dumps(records, indent=2, sort_keys=True))


def _run_each(names: Iterable[str], operation: Callable[[str], dict]) -> tuple[list[dict], list[str]]:
    records: list[dict] = []
    errors: list[str] = []
    for name in names:
        try:
            records.append(operation(name))
        except SpeciesTreeArchiveError as exc:
            errors.append(f"{name}: {exc}")
    return records, errors


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    root_help = "Existing species_tree directory. Managed directories and ZIPs may be absent."

    def add_common(subparser: argparse.ArgumentParser) -> None:
        subparser.add_argument("--root", required=True, type=Path, help=root_help)
        subparser.add_argument("--directory", action="append", choices=MANAGED_DIRECTORIES)
        subparser.add_argument(
            "--json",
            action="store_true",
            help="Emit JSON (species-tree manager output is JSON by default).",
        )

    pack = subparsers.add_parser("pack", help="Atomically replace raw directories with ZIPs")
    add_common(pack)
    pack.add_argument("--compression", choices=("adaptive", "deflate", "store"), default="adaptive")
    pack.add_argument("--compression-level", type=int, default=6)
    pack.add_argument(
        "--available-bytes",
        type=int,
        help="Known quota headroom, combined with filesystem free space",
    )
    pack.add_argument("--progress-interval", type=float, default=30.0)

    materialize = subparsers.add_parser("materialize", help="Restore ZIPs as raw directories and consume the ZIPs")
    add_common(materialize)
    materialize.add_argument(
        "--available-bytes",
        type=int,
        help="Known quota headroom, combined with filesystem free space",
    )
    materialize.add_argument("--progress-interval", type=float, default=30.0)

    convert = subparsers.add_parser("convert-storage", help="Convert managed directories")
    add_common(convert)
    convert.add_argument("--to", required=True, choices=("zip", "raw", "files"))
    convert.add_argument("--compression", choices=("adaptive", "deflate", "store"), default="adaptive")
    convert.add_argument("--compression-level", type=int, default=6)
    convert.add_argument(
        "--available-bytes",
        type=int,
        help="Known quota headroom, combined with filesystem free space",
    )
    convert.add_argument("--dry-run", action="store_true")
    convert.add_argument("--progress-interval", type=float, default=30.0)

    verify = subparsers.add_parser("verify", help="Validate managed archives")
    add_common(verify)
    verify.add_argument("--progress-interval", type=float, default=30.0)
    verify_depth = verify.add_mutually_exclusive_group()
    verify_depth.add_argument(
        "--quick",
        action="store_true",
        help="Validate metadata and ZIP member inventories without reading payload bytes.",
    )
    verify_depth.add_argument(
        "--deep",
        action="store_true",
        help="Read every member and validate CRC (the default).",
    )

    status_parser = subparsers.add_parser("status", help="Show raw/ZIP state")
    add_common(status_parser)
    count = subparsers.add_parser("count", help="Count matching top-level files without materializing a ZIP")
    count.add_argument("--root", required=True, type=Path, help=root_help)
    count.add_argument("--directory", required=True, choices=MANAGED_DIRECTORIES)
    count.add_argument("--pattern", required=True)
    return parser


def run_cli(args: argparse.Namespace) -> int:
    if not args.root.is_dir():
        raise SpeciesTreeArchiveError(f"--root must be an existing directory: {args.root}")
    if hasattr(args, "progress_interval"):
        validate_progress_interval(args.progress_interval)
    root = args.root.resolve()
    if args.command == "count":
        print(count_matching_files(root, args.directory, args.pattern))
        return 0
    names = _selected_directories(args.directory)
    if args.command in {"pack", "convert-storage", "materialize"}:
        if args.command != "materialize":
            _validate_options(args.compression, args.compression_level)
        if args.available_bytes is not None and args.available_bytes < 0:
            raise SpeciesTreeArchiveError("--available-bytes must be non-negative")
    if args.command == "convert-storage" and args.dry_run:
        records = status(root, names)
        filesystem_free_bytes = int(shutil.disk_usage(root).free)
        effective_available_bytes = filesystem_free_bytes
        if args.available_bytes is not None:
            effective_available_bytes = min(
                effective_available_bytes,
                int(args.available_bytes),
            )
        for record in records:
            requested_target = "raw" if args.to == "files" else args.to
            record["requested_target"] = requested_target
            record["filesystem_free_bytes"] = filesystem_free_bytes
            record["effective_available_bytes"] = effective_available_bytes
            required_peak_new_bytes = int(
                record["estimated_peak_new_bytes" if requested_target == "zip" else "raw_materialize_allocated_bytes"]
            )
            record["required_peak_new_bytes"] = required_peak_new_bytes
            record["temporary_space_sufficient"] = required_peak_new_bytes <= effective_available_bytes
        _emit(records)
        return 0
    if args.command == "pack" or (args.command == "convert-storage" and args.to == "zip"):
        reporter = ProgressReporter(args.progress_interval)
        records, errors = _run_each(
            names,
            lambda name: pack_directory(
                root,
                name,
                compression=args.compression,
                compression_level=args.compression_level,
                available_bytes=args.available_bytes,
                progress_callback=reporter.update,
                include_metrics=True,
            ),
        )
        _emit(records)
        for error in errors:
            print(f"Error: {error}", file=sys.stderr)
        return 1 if errors else 0
    if args.command == "materialize" or (args.command == "convert-storage" and args.to in {"raw", "files"}):
        reporter = ProgressReporter(args.progress_interval)
        records, errors = _run_each(
            names,
            lambda name: materialize_directory(
                root,
                name,
                available_bytes=args.available_bytes,
                progress_callback=reporter.update,
                include_metrics=True,
            ),
        )
        _emit(records)
        for error in errors:
            print(f"Error: {error}", file=sys.stderr)
        return 1 if errors else 0
    if args.command == "verify":
        reporter = ProgressReporter(args.progress_interval)
        records, errors = _run_each(
            names,
            lambda name: verify_archive(
                root,
                name,
                check_crc=not args.quick,
                progress_callback=(None if args.quick else reporter.update),
            ),
        )
        _emit(records)
        for error in errors:
            print(f"Error: {error}", file=sys.stderr)
        return 1 if errors else 0
    if args.command == "status":
        _emit(status(root, names))
        return 0
    raise SpeciesTreeArchiveError(f"Unsupported command: {args.command}")


def main(argv: Sequence[str] | None = None) -> int:
    try:
        return run_cli(build_parser().parse_args(argv))
    except SpeciesTreeArchiveError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    except (OSError, RuntimeError, zipfile.BadZipFile) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
