"""Compare BUSCO wrapper overhead with equal arguments and a no-op search.

Use the same runtime and filesystem for both wrapper paths. This measures
dispatch overhead, not HMMER or whole-BUSCO throughput. Each trial runs in a
fresh process; one warmup precedes five alternating paired repetitions.
"""
import argparse
import hashlib
import json
import os
import platform
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def trial(wrapper, calls):
    with tempfile.TemporaryDirectory(prefix="gg-wrapper-bench-") as temporary:
        real = Path(temporary) / "real search"
        real.write_text('#!/bin/sh\nprintf "%s\\n" "$@"\n')
        real.chmod(0o700)
        argv = ["--domtblout", "output with spaces", "--cpu", "1", "marker.hmm", "input.faa"]
        expected = ("\n".join(argv) + "\n").encode()
        env = dict(os.environ, GG_REAL_HMMSEARCH=str(real), GG_BUSCO_METAEUK_MODIFIED_FAS_COMPAT="1")
        digest = hashlib.sha256()
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        started = time.perf_counter()
        for _ in range(calls):
            run = subprocess.run(["bash", str(wrapper), *argv], env=env, capture_output=True, check=True)
            if run.stdout != expected or run.stderr:
                raise ValueError("Wrapper changed arguments or diagnostics")
            digest.update(run.stdout)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        return {"seconds": time.perf_counter() - started, "calls": calls,
                "child_cpu_seconds": after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime,
                "child_maxrss_kib": after.ru_maxrss, "output_sha256": digest.hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--result", type=Path)
    parser.add_argument("--calls", type=int, default=128)
    parser.add_argument("--worker", action="store_true")
    args = parser.parse_args()
    if args.calls < 1:
        parser.error("--calls must be positive")
    if args.worker:
        print(json.dumps(trial(args.baseline.resolve(), args.calls)))
        return
    if args.candidate is None or args.result is None:
        parser.error("--candidate and --result are required for paired trials")
    wrappers = {"baseline": args.baseline.resolve(), "candidate": args.candidate.resolve()}
    runs = {name: [] for name in wrappers}
    proof = None
    for index in range(6):
        for name in (list(wrappers) if index % 2 == 0 else list(reversed(wrappers))):
            row = json.loads(subprocess.check_output([
                sys.executable, "-B", str(Path(__file__).resolve()), "--worker",
                "--baseline", str(wrappers[name]), "--calls", str(args.calls)], text=True))
            identity = (row["calls"], row["output_sha256"])
            if proof is not None and identity != proof:
                raise ValueError("Paired wrapper output differs")
            proof = identity
            if index:
                runs[name].append(row)
    result = {"scope": "Wrapper dispatch with no-op search; excludes HMMER and BUSCO computation",
              "platform": platform.platform(), "python": sys.version, "warmups": 1, "repeats": 5,
              "wrapper_sha256": {n: hashlib.sha256(p.read_bytes()).hexdigest() for n, p in wrappers.items()},
              "cases": {n: {"runs": rows, "median_seconds": statistics.median(r["seconds"] for r in rows),
                             "median_child_cpu_seconds": statistics.median(r["child_cpu_seconds"] for r in rows),
                             "median_child_maxrss_kib": statistics.median(r["child_maxrss_kib"] for r in rows)}
                        for n, rows in runs.items()}, "equal_outputs": True, "calls_per_trial": args.calls}
    with args.result.open("x") as stream:
        json.dump(result, stream, indent=2)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
