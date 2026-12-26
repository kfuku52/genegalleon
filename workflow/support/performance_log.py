"""Bounded live JSONL stripes and lossless archived performance readers.

The immutable metadata database changes only during an offline collection.
Its generation gives the next live stripes distinct names, preserving history.
"""

from __future__ import annotations

import json
import os
import re
import stat
from contextlib import suppress
from pathlib import Path

if __package__:
    from . import metadata_store as metadata
    from .shared_namespace_lock import namespace_lock
else:
    import metadata_store as metadata
    from shared_namespace_lock import namespace_lock

STRIPES = 64
# A FIFO must not block open before we can check the descriptor.
_APPEND_FLAGS = os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK


def _rollback_stripe(descriptor, path, before, prefix):
    """Remove only our verified partial row while the stripe is still locked."""
    end = before.st_size + len(prefix)

    def matches(info):
        return (
            os.path.samestat(info, before)
            and info.st_mode == before.st_mode
            and info.st_uid == before.st_uid
            and info.st_nlink == 1
            and info.st_size == end
        )

    if not matches(os.fstat(descriptor)) or os.lseek(descriptor, 0, os.SEEK_CUR) != end:
        return
    # The append fd is write-only. Verify the bytes through a read-only fd
    # for the same inode, then recheck the original fd before truncating it.
    reader = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    try:
        tail = os.fstat(reader)
        if not matches(tail):
            return
        # Bound scratch space even for a row near the stripe size limit.
        block = 64 * 1024
        for offset in range(0, len(prefix), block):
            expected = prefix[offset:offset + block]
            if os.pread(reader, len(expected), before.st_size + offset) != expected:
                return
    finally:
        os.close(reader)
    current = os.fstat(descriptor)
    if matches(current) and current.st_mtime_ns == tail.st_mtime_ns and current.st_ctime_ns == tail.st_ctime_ns:
        os.ftruncate(descriptor, before.st_size)


def _write_stripe(descriptor, path, before, raw):
    written = 0
    remaining = raw
    try:
        while True:
            count = os.write(descriptor, remaining)
            if count == len(remaining):
                return
            if count <= 0:
                raise OSError("Incomplete performance log write")
            written += count
            remaining = memoryview(raw)[written:]
    except OSError:
        if written:
            # A failed verification or rollback must preserve the write error.
            with suppress(OSError):
                _rollback_stripe(descriptor, path, before, memoryview(raw)[:written])
        raise


def append(directory, pid, raw):
    if type(pid) is not int or pid < 1 or not isinstance(raw, bytes) or not raw.endswith(b"\n"):
        raise ValueError("Invalid performance log record")
    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    if root.name != "performance" or root.parent.name != "versions":
        # Preserve the documented override's historical per-process layout.
        descriptor = os.open(root / f"{pid}.jsonl", _APPEND_FLAGS, 0o666)
        try:
            info = os.fstat(descriptor)
            if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
                raise ValueError("Unsafe performance log file")
            if os.write(descriptor, raw) != len(raw):
                raise OSError("Incomplete performance log write")
        finally:
            os.close(descriptor)
        return
    info = root.lstat()
    if not stat.S_ISDIR(info.st_mode) or info.st_uid != os.getuid() or info.st_mode & 0o022:
        raise ValueError("Unsafe performance log directory")
    with metadata.writer(root / "performance.jsonl"):
        rows = metadata._query(root, "SELECT value FROM metadata WHERE key='generation'")
        generation = rows[0][0] if rows else "initial"
        if generation != "initial" and (
            not isinstance(generation, str) or re.fullmatch("[a-f0-9]{32}", generation) is None
        ):
            raise ValueError("Invalid performance log generation")
        stripe = pid % STRIPES
        name = f"trace-{generation}-{stripe:02x}.jsonl"
        with namespace_lock(root / f".gg-performance-{stripe:02x}.lock", exclusive=True):
            path = root / name
            descriptor = os.open(path, _APPEND_FLAGS, 0o600)
            try:
                before = os.fstat(descriptor)
                if (
                    not stat.S_ISREG(before.st_mode)
                    or before.st_uid != os.getuid()
                    or before.st_nlink != 1
                    or before.st_mode & 0o022
                    or before.st_size + len(raw) > metadata.body_limit(root)
                ):
                    raise ValueError("Unsafe or oversized performance stripe")
                _write_stripe(descriptor, path, before, raw)
            except BaseException:
                # A delayed I/O error on close must not mask the first failure.
                with suppress(OSError):
                    os.close(descriptor)
                raise
            else:
                os.close(descriptor)


def records(directory):
    """Yield every original JSONL record across collected and live generations."""
    root = Path(directory)
    with metadata.read_snapshot():
        paths = set(root.glob("*.jsonl")) | set(metadata.archived_children(root))
        for path in sorted(paths):
            if path.suffix != ".jsonl":
                continue
            raw = metadata.read_bytes(path)
            if raw is None:
                raise ValueError("Performance source disappeared")
            for line in raw.splitlines():
                if line.strip():
                    value = json.loads(line)
                    if not isinstance(value, dict):
                        raise ValueError("Performance record must be an object")
                    yield value
