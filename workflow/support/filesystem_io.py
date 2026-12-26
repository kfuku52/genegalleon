"""Small filesystem primitives shared by otherwise independent publication protocols."""

import gzip
import io
import os
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import Path


def strict_descendants(root: Path) -> list[Path]:
    """List all descendants in Path order without suppressing directory scan errors."""
    children = []
    pending = [root]
    while pending:
        directory = pending.pop()
        with os.scandir(directory) as entries:
            for entry in entries:
                child = directory / entry.name
                children.append(child)
                if entry.is_dir(follow_symlinks=False):
                    pending.append(child)
    children.sort()
    return children


def final_path(path):
    """Choose the storage format only when creating a new publication."""
    flag = os.environ.get("gzip_final_outputs", os.environ.get("GG_COMMON_GZIP_FINAL_OUTPUTS", "1"))
    if flag not in ("0", "1"):
        raise ValueError("gzip_final_outputs must be 0 or 1")
    return path.with_name(path.name + ".gz") if flag == "1" and path.suffix != ".gz" else path


def text_writer(path):
    return gzip_text_writer(path) if path.suffix == ".gz" else path.open("w", encoding="utf-8", newline="")


@contextmanager
def _gzip_writer(path):
    # Receipts hash stored bytes. Exclude the temporary path and wall clock.
    with Path(path).open("wb") as raw, gzip.GzipFile(
            fileobj=raw, filename="", mode="wb", compresslevel=1, mtime=0) as stream:
        yield stream


def copy_final_file(source, destination):
    """Stream conversions and preserve identical storage formats byte-for-byte."""
    compressed = Path(source).suffix.lower() == ".gz"
    if compressed == (destination.suffix == ".gz"):
        shutil.copyfile(source, destination)
    else:
        reader = gzip.open if compressed else open
        with reader(source, "rb") as src, (destination.open("wb") if compressed else _gzip_writer(destination)) as dst:
            shutil.copyfileobj(src, dst, 1024 * 1024)


@contextmanager
def gzip_text_writer(path):
    with _gzip_writer(path) as compressed:
        with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text:
            yield text


def receipted_compressed_member(files, name):
    compressed = name + '.gz'
    return compressed if compressed in files else name


@contextmanager
def scratch_build_directory(staging: Path):
    """Build on temporary storage when it is on a different filesystem."""
    scratch = Path(tempfile.gettempdir())
    if scratch.stat().st_dev == staging.stat().st_dev:
        yield staging
        return
    with tempfile.TemporaryDirectory(prefix="gg-build-", dir=scratch) as directory:
        yield Path(directory)


def fsync_directory(path: Path) -> None:
    try:
        descriptor = os.open(path, os.O_RDONLY)
    except OSError:
        return
    try:
        os.fsync(descriptor)
    except OSError:
        pass
    finally:
        os.close(descriptor)
