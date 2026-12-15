"""Run a large IQ-TREE ML search using a content-bound native checkpoint."""

import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import zlib
from pathlib import Path

from runtime_asset_io import atomic_json, file_sha


def read_receipt(path):
    try:
        return json.loads(path.read_text())
    except (FileNotFoundError, UnicodeError, json.JSONDecodeError):
        return None


def checkpoint_is_running(path):
    if not path.is_file():
        return False
    try:
        with gzip.open(path, "rb") as stream:
            if not stream.readline().startswith(b"--- # IQ-TREE Checkpoint"):
                return False
            # IQ-TREE refuses to rerun a completed search. Consume the stream
            # to validate its gzip trailer before handing it back to IQ-TREE.
            finished = False
            for line in stream:
                if line.startswith(b"finished:"):
                    finished = line.strip() != b"finished: false"
            return not finished
    except (EOFError, gzip.BadGzipFile, zlib.error):
        return False


def alignment_digest(path, prior):
    """Read compressed input directly and accept prior SeqKit wrapping only on exact match."""
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
    else:
        digest = file_sha(path)
    previous = prior.get("alignment") if isinstance(prior, dict) else None
    if previous and previous != digest and prior.get("schema") == 1:
        # The previous pipeline always ran seqkit seq before checkpointing.
        # Do not invalidate a running search just because line wrapping changed.
        with subprocess.Popen(["seqkit", "seq", "--threads", "1", str(path)], stdout=subprocess.PIPE) as proc:
            wrapped = hashlib.file_digest(proc.stdout, "sha256").hexdigest()
            if proc.wait() != 0:
                raise ValueError(f"Failed to check legacy alignment for {path}")
        if wrapped == previous:
            return previous
    return digest


def run_search(state, alignment, executable, options, *, require_report=False):
    state = state.absolute()
    alignment = alignment.resolve(strict=True)
    binary = Path(shutil.which(executable) or executable).resolve(strict=True)
    command = [str(binary), "-s", "alignment.fa", "--prefix", "search", *options]
    if state.is_symlink():
        raise ValueError(f"IQ-TREE checkpoint directory must not be a symlink: {state}")
    request_path = state / "request.json"
    prior = read_receipt(request_path)
    request = {"schema": 1, "alignment": alignment_digest(alignment, prior),
               "iqtree": file_sha(binary), "argv": command}
    complete_path = state / "complete.json"
    tree = state / "search.treefile"
    report = state / "search.iqtree"

    def receipt():
        if not tree.is_file() or not tree.stat().st_size:
            return None
        if not require_report:
            return file_sha(tree)
        if not report.is_file() or not report.stat().st_size:
            return None
        return {"tree": file_sha(tree), "report": file_sha(report)}

    if prior == request:
        completed = read_receipt(complete_path)
        if completed is not None and completed == receipt():
            print("IQ-TREE: reusing the completed matching search after interrupted publication.", flush=True)
            return 0
        if checkpoint_is_running(state / "search.ckp.gz"):
            print("IQ-TREE: resuming the matching native checkpoint.", flush=True)
        else:
            shutil.rmtree(state)
    elif state.exists():
        shutil.rmtree(state)

    if not state.exists():
        state.mkdir(parents=True, mode=0o700)
        atomic_json(request_path, request)
    alignment_link = state / "alignment.fa"
    alignment_link.unlink(missing_ok=True)
    alignment_link.symlink_to(alignment)
    complete_path.unlink(missing_ok=True)
    tree.unlink(missing_ok=True)
    if require_report:
        report.unlink(missing_ok=True)
    returncode = subprocess.run(command, cwd=state, check=False).returncode
    if returncode != 0:
        return returncode if returncode > 0 else 128 - returncode
    completed = receipt()
    if completed is None:
        raise ValueError("IQ-TREE succeeded without a required ML tree or model report")
    atomic_json(complete_path, completed)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state", type=Path, required=True)
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--executable", default="iqtree")
    parser.add_argument("--require-report", action="store_true")
    parser.add_argument("options", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if not args.options or args.options[0] != "--":
        parser.error("pass native IQ-TREE options after --")
    try:
        return run_search(args.state, args.alignment, args.executable, args.options[1:],
                          require_report=args.require_report)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"IQ-TREE checkpoint error: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
