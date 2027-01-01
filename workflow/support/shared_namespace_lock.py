#!/usr/bin/env python3
"""Shared/exclusive locks using atomic shared-filesystem namespace operations.

Unlike flock, mkdir/O_EXCL are coordinated across Lustre localflock clients.
No age-based stealing: a crashed owner leaves a fail-closed lock for explicit
reconciliation after all users of the workspace have stopped. Never mix this
protocol with an older flock-only runtime in the same workspace.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import math
import os
import random
import re
import socket
import stat
import tempfile
import time
import uuid
from numbers import Real
from pathlib import Path


class NamespaceLockError(RuntimeError):
    pass


def _directory(path: Path, *, private: bool = False) -> None:
    if path.is_symlink():
        raise NamespaceLockError(f"Symlinked lock directory: {path}")
    path.mkdir(parents=True, exist_ok=True, mode=0o700)
    if not path.is_dir() or path.is_symlink():
        raise NamespaceLockError(f"Invalid lock directory: {path}")
    if private:
        # NFS default ACLs can override mkdir's mode. Restrict only protocol
        # directories, never the user's enclosing scientific workspace.
        fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        try:
            before = os.fstat(fd)
            if before.st_uid != os.getuid():
                raise NamespaceLockError(f"Foreign lock directory: {path}")
            if before.st_mode & 0o077:
                os.fchmod(fd, 0o700)
            after = path.lstat()
            if (after.st_dev, after.st_ino) != (before.st_dev, before.st_ino) or after.st_mode & 0o077:
                raise NamespaceLockError(f"Lock directory privacy did not hold: {path}")
        finally:
            os.close(fd)


def _root(path: Path) -> Path:
    _directory(path.parent)
    # Keep the old regular marker for metadata tooling, not for synchronization.
    fd = os.open(path, os.O_CREAT | os.O_WRONLY | os.O_NOFOLLOW | os.O_NONBLOCK, 0o600)
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise NamespaceLockError(f"Invalid lock marker: {path}")
    finally:
        os.close(fd)
    root = Path(str(path) + ".namespace-v1")
    _directory(root, private=True)
    _directory(root / "readers", private=True)
    return root


def _write_owner(root: Path, path: Path, token: str, owner_pid: int) -> None:
    owner = {
        "token": token,
        "pid": owner_pid,
        "host": socket.gethostname(),
        "created_ns": time.time_ns(),
        "job_id": os.environ.get("GG_JOB_ID", os.environ.get("SLURM_JOB_ID", os.environ.get("JOB_ID", ""))),
        "array_task_id": os.environ.get("GG_ARRAY_TASK_ID",
                                        os.environ.get("SLURM_ARRAY_TASK_ID", os.environ.get("SGE_TASK_ID", ""))),
    }
    # Stage outside gate and readers so a failed write never creates an owner.
    # Linking publishes the complete record without replacing another owner.
    fd, pending = tempfile.mkstemp(prefix=".owner-", dir=root)
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(owner, handle)
        os.link(pending, path, follow_symlinks=False)
    finally:
        os.unlink(pending)


def _remove_owned(path: Path, token: str) -> None:
    if path.is_symlink() or json.loads(path.read_text())["token"] != token:
        raise NamespaceLockError(f"Lock ownership changed: {path}")
    path.unlink()


def _only_parent_reader(root: Path, token: str) -> bool:
    """Under the gate, retain the waiting producer's read lease during a child write."""
    if not re.fullmatch(r"[a-f0-9]{32}", token):
        raise NamespaceLockError("Invalid parent reader token")
    reader = root / "readers" / token
    if reader.is_symlink() or not reader.is_file():
        raise NamespaceLockError(f"Missing parent reader: {reader}")
    owner = json.loads(reader.read_text())
    if (not isinstance(owner, dict) or owner.get("token") != token or owner.get("host") != socket.gethostname()
            or owner.get("pid") != os.getppid()):
        raise NamespaceLockError(f"Reader is not owned by the parent process: {reader}")
    return all(entry == reader for entry in reader.parent.iterdir())


def _timeout_seconds(timeout: float) -> float:
    message = "Lock timeout must be finite and nonnegative"
    if not isinstance(timeout, Real) or timeout < 0:
        raise ValueError(message)
    try:
        seconds = float(timeout)
    except OverflowError as exc:
        raise ValueError(message) from exc
    if not math.isfinite(seconds):
        raise ValueError(message)
    return seconds


def acquire(path: Path, *, exclusive: bool, nonblocking: bool = False,
            timeout: float = 300, owner_pid: int | None = None,
            parent_reader_token: str | None = None) -> str | None:
    if parent_reader_token is not None and not exclusive:
        raise ValueError("Parent reader requires an exclusive lock")
    timeout = _timeout_seconds(timeout)
    root = _root(Path(path))
    gate = root / "gate"
    token = uuid.uuid4().hex
    deadline = time.monotonic() + timeout
    delay = 0.01
    while True:
        try:
            gate.mkdir(mode=0o700)
        except FileExistsError as exc:
            # The owner can release the gate after mkdir observes EEXIST.
            # Inspect once without following symlinks; disappearance is normal
            # contention, while an existing non-directory remains unsafe.
            try:
                gate_mode = gate.lstat().st_mode
            except FileNotFoundError:
                gate_mode = None
            if gate_mode is not None and not stat.S_ISDIR(gate_mode):
                raise NamespaceLockError(f"Invalid lock gate: {gate}") from exc
        else:
            keep_gate = False
            owner_written = False
            try:
                _write_owner(root, gate / "owner.json", token, owner_pid or os.getpid())
                owner_written = True
                if exclusive:
                    # Do not wait while holding the gate: an existing reader
                    # may need a nested shared lock before it can finish.
                    if parent_reader_token is None:
                        available = not any((root / "readers").iterdir())
                    else:
                        available = _only_parent_reader(root, parent_reader_token)
                    if available:
                        keep_gate = True
                        return token
                else:
                    _write_owner(root, root / "readers" / token, token, owner_pid or os.getpid())
                    return token
            finally:
                if not keep_gate:
                    if owner_written:
                        _remove_owned(gate / "owner.json", token)
                    gate.rmdir()
        if nonblocking:
            return None
        if time.monotonic() >= deadline:
            raise NamespaceLockError(
                f"Timed out waiting for shared-filesystem lock: {path}; "
                "do not remove owner records until all workspace users are stopped")
        time.sleep(min(random.uniform(delay / 2, delay), max(0, deadline - time.monotonic())))
        delay = min(2.0, delay * 1.7)


def release(path: Path, token: str, *, exclusive: bool) -> None:
    if not re.fullmatch(r"[a-f0-9]{32}", token):
        raise NamespaceLockError("Invalid lock ownership token")
    root = Path(str(path) + ".namespace-v1")
    if root.is_symlink() or (root / "readers").is_symlink():
        raise NamespaceLockError(f"Symlinked lock root: {root}")
    if exclusive:
        gate = root / "gate"
        if gate.is_symlink():
            raise NamespaceLockError(f"Symlinked lock gate: {gate}")
        _remove_owned(gate / "owner.json", token)
        gate.rmdir()
    else:
        _remove_owned(root / "readers" / token, token)


@contextlib.contextmanager
def namespace_lock(path: Path, *, exclusive: bool, nonblocking: bool = False,
                   timeout: float = 300, parent_reader_token: str | None = None):
    token = acquire(path, exclusive=exclusive, nonblocking=nonblocking, timeout=timeout,
                    parent_reader_token=parent_reader_token)
    try:
        yield token is not None
    finally:
        if token is not None:
            release(path, token, exclusive=exclusive)


def parent_exclusive_owner(path: Path) -> dict | None:
    """Recognize the live input-generation launcher, not an unrelated gate."""
    state = inspect_lock(path)
    owner = state["exclusive"]
    if (not state["shared"] and isinstance(owner, dict) and owner.get("pid") == os.getppid()
            and owner.get("host") == socket.gethostname() and owner.get("token")):
        return owner
    return None


def inspect_lock(path: Path) -> dict:
    """Read owner evidence for explicit recovery; never steal or remove locks."""
    root = Path(str(path) + ".namespace-v1")
    for directory in (root, root / "gate", root / "readers"):
        if directory.is_symlink():
            raise NamespaceLockError(f"Symlinked lock directory: {directory}")
    def read_owner(owner: Path):
        if owner.is_symlink():
            raise NamespaceLockError(f"Symlinked lock owner: {owner}")
        try:
            return json.loads(owner.read_text())
        except FileNotFoundError:
            return None
    return {"path": str(path), "exclusive": read_owner(root / "gate" / "owner.json"),
            "gate_exists": (root / "gate").is_dir(),
            "shared": [record for entry in sorted((root / "readers").glob("*"))
                       if (record := read_owner(entry)) is not None]}


def _parse_timeout(value: str) -> float:
    try:
        return _timeout_seconds(float(value))
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["acquire-shared", "acquire-exclusive", "release-shared", "release-exclusive", "inspect"])
    parser.add_argument("path", type=Path)
    parser.add_argument("--owner-pid", type=int)
    parser.add_argument("--token")
    parser.add_argument("--timeout", type=_parse_timeout, default=300)
    parser.add_argument("--nonblocking", action="store_true")
    args = parser.parse_args()
    if args.operation.startswith("acquire-"):
        token = acquire(args.path, exclusive=args.operation == "acquire-exclusive", owner_pid=args.owner_pid,
                        timeout=args.timeout, nonblocking=args.nonblocking)
        if token is None:
            raise SystemExit(1)
        print(token)
    elif args.operation == "inspect":
        print(json.dumps(inspect_lock(args.path), indent=2, sort_keys=True))
    else:
        release(args.path, args.token or "", exclusive=args.operation == "release-exclusive")


if __name__ == "__main__":
    main()
