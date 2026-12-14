"""Plan and verify private individual-tree results for a single locked stage."""
from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

if __package__:
    from .input_generation_array_state import digest, digest_with_small_content
else:
    from input_generation_array_state import digest, digest_with_small_content


def _fingerprint(values):
    return hashlib.sha256(json.dumps(values, sort_keys=True).encode()).hexdigest()


def _contract(args):
    tools = {}
    for tool in ("iqtree", "seqkit"):
        executable = shutil.which(tool)
        if not executable:
            raise FileNotFoundError(tool)
        tools[tool] = digest(executable)
    # Include the producer itself so changes to fixed flags, preprocessing or
    # the interpretation of a result cannot silently reuse a previous receipt.
    model = Path(args.parameters[0])
    model_digest = digest(model) if model.is_file() else None
    return _fingerprint([tools, digest(args.core), digest(__file__), args.kind, args.parameters, model_digest,
                         os.environ.get("GG_RESOURCE_RUNTIME_ID"), os.environ.get("GG_VERSION")])


def inventory(args, *, stage=False):
    contract = _contract(args)
    # Reuse the first read on a clean attempt only. Avoid filling scratch
    # with snapshots of completed work on retries or during final validation.
    remaining_bytes = remaining_files = 0
    if stage and not (args.cache / "records").exists():
        space = os.statvfs(args.attempt)
        remaining_bytes = min(64 << 20, space.f_bavail * space.f_frsize // 4)
        remaining_files = min(1024, space.f_favail // 4)
    rows = {}
    with os.scandir(args.inputs) as entries:
        for entry in entries:
            name = entry.name
            if (name.startswith(".") or not fnmatch.fnmatchcase(name, args.pattern)
                    or not entry.is_file(follow_symlinks=False)):
                continue
            base = name.split(".", 1)[0]
            if any(c in name for c in "\t\r\n") or base in rows:
                raise ValueError(f"Ambiguous individual-tree input: {name!r}")
            checksum, content = digest_with_small_content(entry.path)
            key = _fingerprint([contract, name, checksum])
            if remaining_files > 0 and content is not None and len(content) <= remaining_bytes:
                with (args.attempt / f"{key}.fa.gz").open("xb") as snapshot:
                    snapshot.write(content)
                remaining_bytes -= len(content)
                remaining_files -= 1
            rows[base] = (name, entry.stat().st_size, checksum, key)
    return rows


def _record(cache, key):
    return cache / "records" / key[:2] / key


def _verified_tree(record, key):
    if record.parent.is_symlink() or record.is_symlink():
        raise ValueError(f"Symlinked tree checkpoint: {record}")
    try:
        with record.open("rb") as handle:
            header = handle.readline(131)
            data = handle.read()
    except FileNotFoundError:
        return None
    expected = f"{key} {hashlib.sha256(data).hexdigest()}\n".encode()
    return data if data and header == expected else None


def _directory(path):
    path.mkdir(mode=0o700, exist_ok=True)
    if path.is_symlink() or not path.is_dir():
        raise ValueError(f"Invalid checkpoint directory: {path}")


def prepare(args, rows):
    _directory(args.cache / "records")
    pending = []
    shards = set()
    # File sizes are already available from the input inventory. Preserve the
    # original deterministic name order for ties and for single-worker runs.
    for name, size, checksum, key in sorted(rows.values(), key=lambda row: (
            -row[1] if args.workers > 1 else 0, row[0])):
        record = _record(args.cache, key)
        if record.parent not in shards:
            _directory(record.parent)
            shards.add(record.parent)
        if not args.rebuild and _verified_tree(record, key) is not None:
            continue
        pending.append(f"{name}\t{checksum}\t{key}\n")
    (args.attempt / "inventory.json").write_text(json.dumps(rows, sort_keys=True))
    (args.attempt / "pending.tsv").write_text("".join(pending))
    print(f"Number of input alignments: {len(rows)}")
    print(f"Verified individual trees reused: {len(rows) - len(pending)}")


def assemble(args, rows):
    if (args.attempt / "inventory.json").read_text() != json.dumps(rows, sort_keys=True):
        raise ValueError("Individual-tree inputs or producer changed during execution")
    destination = args.attempt / "trees"
    destination.mkdir()
    for base, (_, _, _, key) in sorted(rows.items()):
        if (args.attempt / (key + ".skipped")).is_file():
            continue
        tree = _verified_tree(_record(args.cache, key), key)
        if tree is None:
            raise ValueError(f"Missing or damaged individual tree: {base}")
        (destination / f"{base}.{args.kind}.nwk").write_bytes(tree)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "assemble"))
    for path in ("inputs", "attempt", "cache", "core"):
        parser.add_argument("--" + path, type=Path, required=True)
    parser.add_argument("--kind", choices=("pep", "dna"), required=True)
    parser.add_argument("--pattern", required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("parameters", nargs="+")
    args = parser.parse_args()
    if args.cache.is_symlink() or args.attempt.is_symlink():
        raise ValueError("Unsafe checkpoint or attempt directory")
    rows = inventory(args, stage=args.action == "prepare")
    if args.action == "prepare":
        prepare(args, rows)
    else:
        assemble(args, rows)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(f"Individual-tree checkpoint error: {exc}")
