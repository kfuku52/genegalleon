#!/usr/bin/env python3
"""Seed AMALGKIT's disposable run archives from NIG's read-only DRA mount."""

import argparse
import csv
import errno
import os
import re
import shutil
import signal
import stat
import sys
import uuid
from collections import Counter
from contextlib import ExitStack, contextmanager, suppress
from pathlib import Path

# DDBJ stores full .sra files alongside Lite files under sralite/.
FAMILIES = {
    "DRX": Path("sra/ByExp/sra/DRX"),
    "ERX": Path("sralite/ByExp/litesra/ERX"),
    "SRX": Path("sralite/ByExp/litesra/SRX"),
}
COPY_BUFFER = 1024 * 1024
SENDFILE_CHUNK = 16 * COPY_BUFFER
USE_SENDFILE = sys.platform == "linux" and hasattr(os, "sendfile")
SENDFILE_UNSUPPORTED = (
    errno.EINVAL, errno.ENOSYS, errno.ENOTSUP, errno.EOPNOTSUPP, errno.EXDEV, errno.ENOTSOCK,
)


def public_pairs(metadata):
    """Read the selected table once. Never infer one accession from another."""
    with metadata.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not {"run", "experiment"}.issubset(fields):
            raise ValueError("missing or ambiguous metadata columns")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError("inconsistent metadata columns")

    # As in validate_transcriptome_quant_outputs.selected_runs, a completely
    # blank selection column is inactive. A blank in an active column is not.
    sampled = any(row.get("is_sampled", "").strip() for row in rows)
    excluded = any(row.get("exclusion", "").strip() for row in rows)
    counts = Counter(row["run"].strip() for row in rows)
    for row in rows:
        run = row["run"].strip()
        if not re.fullmatch(r"[DES]RR[0-9]+", run) or counts[run] != 1:
            continue
        if sampled and row["is_sampled"].strip().lower() != "yes":
            continue
        if excluded and row["exclusion"].strip().lower() != "no":
            continue
        if row.get("is_qualified", "").strip().lower() not in {"", "yes"}:
            continue
        if row.get("private_file", "").strip().lower() not in {"", "no"}:
            continue
        if any(row.get(key, "").strip() for key in ("read1_path", "read2_path", "gsa_selection_status")):
            continue
        if row.get("data_source", "").strip().lower() not in {
            "", "public", "sra", "ncbi", "ncbi_sra", "ena", "ddbj", "dra", "insdc",
        }:
            continue

        value = row["experiment"].strip()
        match = re.fullmatch(r"([DES]RX[0-9]{3,})(?:[ ,:;](.*))?", value)
        if not match or match[1][0] != run[0]:
            continue
        # Only the leading accession enters the path. A title can repeat the pair.
        experiment = match[1]
        title = match[2] or ""
        accessions = re.findall(r"\b[DES]R[RX][0-9]+\b", title, re.IGNORECASE)
        if any(accession.upper() not in (run, experiment) for accession in accessions):
            continue
        if re.search(r"[\\\x00-\x1f]", title):
            continue
        if re.search(r"^\s*/|\.\./|(?:^|[\s/])\.\.(?:\s|$)", title):
            continue
        yield run, experiment


@contextmanager
def directory(path, parent=None):
    """Anchor each component, including the run directory, without following links."""
    with ExitStack() as stack:
        for part in path.parts:
            if part == "..":
                raise ValueError("parent traversal")
            parent = os.open(part, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=parent)
            stack.callback(os.close, parent)
        yield parent


@contextmanager
def archive_prefixes(root):
    """Keep only the three read-only family directories and the last six-character prefix."""
    families = {}
    last = {}
    with ExitStack() as held, ExitStack() as current:
        def resolve(prefix):
            if prefix not in last:
                last.clear()
                current.close()
                family = FAMILIES[prefix[:3]]
                if family not in families:
                    with directory(family.parent, root) as parent:
                        families[family] = held.enter_context(directory(Path(family.name), parent))
                last[prefix] = current.enter_context(directory(Path(prefix), families[family]))
            return last[prefix]

        yield resolve


def fresh(output, run):
    try:
        with directory(Path(run), output) as existing, os.scandir(existing) as entries:
            return next(entries, None) is None
    except FileNotFoundError:
        return True


def archive_stat(folder, name):
    info = os.stat(name, dir_fd=folder, follow_symlinks=False)
    if not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError("empty or unsafe archive")
    for suffix in (".lock", ".tmp", ".part", ".partial", ".incomplete"):
        try:
            os.stat(name + suffix, dir_fd=folder, follow_symlinks=False)
        except FileNotFoundError:
            continue
        raise ValueError("incomplete archive")
    return info


def copy_archive(source, dest, size):
    """Copy between freshly opened files, leaving verification to scratch_copy."""
    remaining = size
    if USE_SENDFILE and size >= COPY_BUFFER:
        # On Linux a None offset advances both descriptors. A buffered fallback
        # can continue at the next byte even after a short kernel transfer.
        while remaining:
            try:
                sent = os.sendfile(dest.fileno(), source.fileno(), None, min(remaining, SENDFILE_CHUNK))
            except OSError as exc:
                if exc.errno not in SENDFILE_UNSUPPORTED:
                    raise
                break
            if not sent:
                break
            remaining -= sent
    if remaining:
        shutil.copyfileobj(source, dest, length=COPY_BUFFER)


@contextmanager
def scratch_copy(scratch, source, expected_size):
    """Keep the private copy open and clean up only the inode we created."""
    partial = f".nig-sra-{uuid.uuid4().hex}.part"
    fd = os.open(partial, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600, dir_fd=scratch)
    with os.fdopen(fd, "wb") as dest:
        try:
            copy_archive(source, dest, expected_size)
            dest.flush()
            os.fsync(fd)
            copied = os.fstat(fd)
            if copied.st_size != expected_size or copied.st_nlink != 1:
                raise ValueError("incomplete or redirected scratch copy")
            if not os.path.samestat(copied, os.stat(partial, dir_fd=scratch, follow_symlinks=False)):
                raise ValueError("scratch copy changed")
            # Pin publication to the open inode even if the temporary name is
            # replaced. macOS exposes it by volume and file ID instead of procfs.
            if sys.platform == "darwin":
                yield f"/.vol/{copied.st_dev}/{copied.st_ino}"
            else:
                yield f"/proc/self/fd/{fd}"
        finally:
            with suppress(FileNotFoundError):
                if os.path.samestat(os.fstat(fd), os.stat(partial, dir_fd=scratch, follow_symlinks=False)):
                    os.unlink(partial, dir_fd=scratch)


def stage_run(root, scratch, output, run, experiment, *, prefix_for=None):
    if not fresh(output, run):
        return "resume"
    relative = Path(experiment) / run
    if prefix_for is None:
        relative = FAMILIES[experiment[:3]] / experiment[:6] / relative
    else:
        root = prefix_for(experiment[:6])
    name = run + ".sra"
    with directory(relative, root) as folder:
        before = archive_stat(folder, name)
        space = os.fstatvfs(scratch)
        if before.st_size > space.f_bavail * space.f_frsize:
            return "fallback"
        flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK
        with os.fdopen(os.open(name, flags, dir_fd=folder), "rb") as source:
            if not os.path.samestat(before, os.fstat(source.fileno())):
                return "fallback"
            with scratch_copy(scratch, source, before.st_size) as pinned:
                after = archive_stat(folder, name)
                if (
                    not os.path.samestat(before, after)
                    or before.st_mtime_ns != after.st_mtime_ns
                    or before.st_ctime_ns != after.st_ctime_ns
                    or before.st_size != after.st_size
                ):
                    return "fallback"
                try:
                    os.mkdir(run, dir_fd=output)
                except FileExistsError:
                    pass
                with directory(Path(run), output) as target, os.scandir(target) as entries:
                    if next(entries, None) is not None:
                        return "resume"
                    # linkat follows the kernel's descriptor link at the source
                    # and fails atomically if the destination already exists.
                    os.link(pinned, name, dst_dir_fd=target, follow_symlinks=True)
                return "hit"


def stage_archives(root, metadata, output):
    counts = Counter()
    try:
        # The wrapper publishes all of getfastq. Keep partials in its task
        # scratch parent so even a SIGKILL cannot send one into the cache.
        output = output.absolute()
        if not output.name:
            raise ValueError("missing getfastq directory name")
        with (
            directory(root) as dra,
            directory(output.parent) as scratch,
            directory(Path(output.name), scratch) as getfastq,
            archive_prefixes(dra) as prefix_for,
        ):
            if os.fstat(scratch).st_dev != os.fstat(getfastq).st_dev:
                raise ValueError("cannot link across filesystems")
            for run, experiment in public_pairs(metadata):
                try:
                    result = stage_run(dra, scratch, getfastq, run, experiment, prefix_for=prefix_for)
                except (OSError, ValueError):
                    result = "fallback"
                counts[result] += 1
    except (OSError, ValueError, csv.Error):
        print("NIG DRA unavailable or metadata unsuitable. Using normal AMALGKIT acquisition.")
        return
    print(f"NIG DRA: hits={counts['hit']} fallback={counts['fallback']} resume={counts['resume']}")


def interrupted(signum, _frame):
    raise SystemExit(128 + signum)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Read-only DRA mount")
    parser.add_argument("metadata", type=Path, help="Selected AMALGKIT metadata TSV")
    parser.add_argument("output", type=Path, help="Existing getfastq work directory")
    parser.add_argument("--then", nargs=argparse.REMAINDER,
                        help="Replace this process with the acquisition command, retaining its I/O slot")
    args = parser.parse_args()
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, interrupted)
    stage_archives(args.root, args.metadata, args.output)
    if args.then:
        from getfastq_io import execute

        sys.stdout.flush()
        sys.exit(execute(args.then))
