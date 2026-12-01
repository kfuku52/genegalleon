#!/usr/bin/env python3
"""Time candidate input preparation using a real CSUBST IQ-TREE ZIP."""

import argparse
import hashlib
import json
import statistics
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from csubst_site_wrapper import prepare_candidate_anc


def content_hashes(root):
    files = {}
    for path in sorted(root.rglob("*")):
        if path.is_file():
            with path.open("rb") as stream:
                files[str(path.relative_to(root))] = hashlib.file_digest(stream, "sha256").hexdigest()
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Path to <orthogroup>_iqtree.anc.zip")
    parser.add_argument("--candidates", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=3, help="Measured pairs following one warmup pair")
    parser.add_argument("--tmp-dir", type=Path, help="Filesystem to benchmark")
    args = parser.parse_args()
    suffix = "_iqtree.anc.zip"
    if not args.archive.name.endswith(suffix) or min(args.candidates, args.repeats) < 1:
        parser.error("provide an ancestral ZIP and positive candidate and repeat counts")
    prefix = args.archive.name.removesuffix(suffix) + ".iqtree.anc"
    times = {"extract_each": [], "reuse": []}
    reference = None
    for trial in range(args.repeats + 1):
        for mode in (times if trial % 2 == 0 else reversed(times)):
            with tempfile.TemporaryDirectory(dir=args.tmp_dir) as tmp:
                stage = Path(tmp)
                shared = stage / "shared" if mode == "reuse" and args.candidates > 1 else None
                elapsed = 0
                for index in range(args.candidates):
                    output = stage / str(index)
                    output.mkdir()
                    start = time.perf_counter()
                    tree = prepare_candidate_anc(args.archive, output, prefix, shared)
                    elapsed += time.perf_counter() - start
                    hashes = content_hashes(tree)
                    if reference is None:
                        reference = hashes
                    elif hashes != reference:
                        raise RuntimeError(f"Candidate {index} differs in {mode}, trial {trial}")
                if trial:
                    times[mode].append(elapsed)
    print(json.dumps({"candidates": args.candidates, "seconds": times,
                      "median_seconds": {k: statistics.median(v) for k, v in times.items()}}, indent=2))


if __name__ == "__main__":
    main()
