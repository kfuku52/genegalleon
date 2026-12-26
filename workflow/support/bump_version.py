#!/usr/bin/env python3
"""Read or update GeneGalleon's semantic VERSION marker."""

from __future__ import annotations

import argparse
import os
import re
import stat
import tempfile
from pathlib import Path

SEMVER_RE = re.compile(r"\s*(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)\s*", re.ASCII)
DEFAULT_VERSION_FILE = Path(__file__).resolve().parents[2] / "VERSION"


def parse_version(value: str) -> tuple[int, int, int]:
    match = SEMVER_RE.fullmatch(value)
    if match is None:
        raise ValueError("expected ASCII MAJOR.MINOR.PATCH with no leading zeros")
    return tuple(int(part) for part in match.groups())


def next_version(current: tuple[int, int, int], component: str) -> tuple[int, int, int]:
    major, minor, patch = current
    if component == "major":
        return major + 1, 0, 0
    if component == "minor":
        return major, minor + 1, 0
    return major, minor, patch + 1


def _marker_stat(path: Path) -> os.stat_result:
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode):
        raise ValueError("expected a regular file (symlinks are not allowed)")
    return info


def _open_marker(path: str, flags: int) -> int:
    # A FIFO or symlink could appear between lstat and open.
    return os.open(path, flags | os.O_NONBLOCK | os.O_NOFOLLOW)


def write_atomic(path: Path, value: str, *, original: os.stat_result | None = None) -> None:
    if original is None:
        original = _marker_stat(path)
    descriptor, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            handle.write(value + "\n")
            handle.flush()
            os.fchmod(handle.fileno(), stat.S_IMODE(original.st_mode))
        current = _marker_stat(path)
        if (
            not os.path.samestat(original, current)
            or original.st_size != current.st_size
            or original.st_mode != current.st_mode
            or original.st_mtime_ns != current.st_mtime_ns
            or original.st_ctime_ns != current.st_ctime_ns
        ):
            raise ValueError("version file changed during update")
        os.replace(temporary, path)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("component", choices=("major", "minor", "patch"))
    parser.add_argument("--dry-run", action="store_true", help="Print the next version without changing VERSION.")
    parser.add_argument("--version-file", type=Path, default=DEFAULT_VERSION_FILE, help=argparse.SUPPRESS)
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    path = args.version_file
    action = "read"
    try:
        original = _marker_stat(path)
        with open(path, encoding="utf-8", opener=_open_marker) as handle:
            if not os.path.samestat(original, os.fstat(handle.fileno())):
                raise ValueError("version file changed before reading")
            current = parse_version(handle.read())
        updated = ".".join(str(part) for part in next_version(current, args.component))
        if not args.dry_run:
            action = "update"
            write_atomic(path, updated, original=original)
    except OSError as exc:
        parser.error(f"cannot {action} {path}: {exc.strerror or exc}")
    except UnicodeDecodeError:
        parser.error(f"{path}: expected UTF-8 text containing ASCII MAJOR.MINOR.PATCH")
    except ValueError as exc:
        parser.error(f"{path}: {exc}")
    print(updated)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
