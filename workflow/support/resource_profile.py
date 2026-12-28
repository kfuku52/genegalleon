#!/usr/bin/env python3
"""Build reusable, content-bound input-size evidence before scheduler submission.

Inputs are explicit: a profiler must not silently select scientific inputs or
count every historical workspace file as unfinished work. Only the Python
standard library is needed; gzip FASTA and FASTQ are streamed.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import zlib
from pathlib import Path

WORKFLOWS = {
    "gg_genome_evolution", "gg_gene_evolution", "gg_genome_annotation",
    "gg_transcriptome_generation", "gg_input_generation",
    "gg_fractionation_bias", "gg_gene_summary", "gg_progress_summary",
}


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def scan(path: Path, kind: str) -> dict:
    before = path.stat()
    checksum = hashlib.sha256()
    sequences = residues = longest = current = 0
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        if kind == "fastq":
            while True:
                header = handle.readline()
                if not header:
                    break
                seq = handle.readline()
                plus = handle.readline()
                quality = handle.readline()
                length = len(seq.rstrip(b"\r\n"))
                if (not header.startswith(b"@") or not plus.startswith(b"+")
                        or not seq.strip() or length != len(quality.rstrip(b"\r\n"))):
                    raise ValueError(f"invalid four-line FASTQ: {path}")
                for line in (header, seq, plus, quality):
                    checksum.update(line)
                sequences += 1
                residues += length
                longest = max(longest, length)
        else:
            for line in handle:
                checksum.update(line)
                if line.startswith(b">"):
                    longest = max(longest, current)
                    current = 0
                    sequences += 1
                elif line.strip():
                    if not sequences:
                        raise ValueError(f"FASTA sequence before header: {path}")
                    length = len(b"".join(line.split()))
                    residues += length
                    current += length
            longest = max(longest, current)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError(f"input changed during profiling: {path}")
    if not sequences:
        raise ValueError(f"empty sequence input: {path}")
    return {"path": str(path.resolve()), "kind": kind, "bytes": after.st_size,
            "mtime_ns": after.st_mtime_ns, "sha256": checksum.hexdigest(),
            "sequences": sequences, "residues": residues, "max_length": longest}


def _resolve_input(path: Path) -> Path:
    try:
        return path.resolve(strict=True)
    except RuntimeError as exc:  # Symlink loops before Python 3.13.
        raise ValueError(f"cannot resolve input {path}: {exc}") from exc


def profile(workflow, fasta=(), fastq=(), *, species=None, settings=None,
            stages=(), task_count=1):
    if workflow not in WORKFLOWS:
        raise ValueError("unsupported workflow")
    if type(task_count) is not int or not 1 <= task_count <= 75000:
        raise ValueError("task count must be an integer from 1 to 75000")
    if species is not None and (type(species) is not int or species < 0):
        raise ValueError("species must be a nonnegative integer")
    settings = settings or {}
    try:
        settings_sha256 = digest(settings)
    except ValueError as exc:
        raise ValueError(f"invalid settings: {exc}") from exc

    paths = [(_resolve_input(Path(p)), kind)
             for kind, values in (("fasta", fasta), ("fastq", fastq)) for p in values]
    if not paths or len({p for p, _ in paths}) != len(paths):
        raise ValueError("provide nonempty, distinct input files")
    files = []
    for path, kind in sorted(paths):
        try:
            files.append(scan(path, kind))
        except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
            raise type(exc)(f"invalid gzip input {path}: {exc}") from exc
    if species is None:
        species = (max(f["sequences"] for f in files) if workflow == "gg_gene_evolution"
                   else len(fasta))
    features = {"species": species, "files": len(files),
                "sequences": sum(f["sequences"] for f in files),
                "residues": sum(f["residues"] for f in files),
                "max_sequences": max(f["sequences"] for f in files),
                "max_length": max(f["max_length"] for f in files),
                "bytes": sum(f["bytes"] for f in files)}
    # Order/path/mtime are not scientific identity; contents and settings are.
    identity = {"workflow": workflow, "inputs": sorted((f["kind"], f["sha256"]) for f in files),
                "settings": settings, "stages": sorted(set(stages)),
                "species": species, "task_count": task_count}
    return {"schema_version": 1, "workflow": workflow, "input_sha256": digest(identity),
            "features": features, "task_count": task_count,
            "stages": identity["stages"], "files": files,
            "settings_sha256": settings_sha256}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workflow", required=True, choices=sorted(WORKFLOWS))
    parser.add_argument("--fasta", action="append", default=[])
    parser.add_argument("--fastq", action="append", default=[])
    parser.add_argument("--species", type=int)
    parser.add_argument("--task-count", type=int, default=1,
                        help="array members; supplied FASTA/FASTQ describe ONE representative member")
    parser.add_argument("--stage", action="append", default=[])
    parser.add_argument("--settings", type=Path, help="JSON scientific settings for comparable history")
    args = parser.parse_args()
    try:
        settings = json.loads(args.settings.read_text()) if args.settings else None
    except (OSError, ValueError, RecursionError) as exc:
        parser.error(f"invalid --settings {args.settings}: {exc}")
    try:
        value = profile(args.workflow, args.fasta, args.fastq, species=args.species,
                        settings=settings, stages=args.stage, task_count=args.task_count)
    except (OSError, ValueError, RecursionError, EOFError, zlib.error) as exc:
        parser.error(str(exc))
    print(json.dumps(value, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
