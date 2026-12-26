"""Optional process-local timing and I/O counters; never workflow authority."""

import argparse
import atexit
import contextlib
import json
import math
import os
import resource
import socket
import sqlite3
import sys
import threading
import time
import zlib
from pathlib import Path

# The first write can run at shutdown, after registration of new thread
# finalizers is closed. Load the logging stack while Python is still active.
if __package__:
    from .performance_log import append, records
    from .shared_namespace_lock import NamespaceLockError
else:
    from performance_log import append, records
    from shared_namespace_lock import NamespaceLockError

_started = time.perf_counter()
_counters = {}
_lock = threading.Lock()


def count(name, amount=1):
    if os.environ.get("GG_PERFORMANCE_DIR"):
        with _lock:
            _counters[name] = _counters.get(name, 0) + amount


def emit(phase, started, counters, status):
    scale = 1 if sys.platform == "darwin" else 1024
    record = {"schema_version": 1, "phase": phase, "pid": os.getpid(),
              "seconds": time.perf_counter() - started, "status": status,
              "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * scale,
              "children_peak_rss_bytes": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * scale,
              "counters": counters, "counters_are_inclusive": True}
    write_row(record)


def write_row(record):
    directory = os.environ.get("GG_PERFORMANCE_DIR")
    if not directory:
        return
    record = {**record, "recorded_at_epoch": time.time(), "host": socket.gethostname(),
              "job_id": os.environ.get("GG_JOB_ID", os.environ.get("SLURM_JOB_ID", os.environ.get("JOB_ID", ""))),
              "array_task_id": os.environ.get("GG_ARRAY_TASK_ID", os.environ.get("SLURM_ARRAY_TASK_ID", ""))}
    try:
        append(Path(directory), os.getpid(), (json.dumps(record, sort_keys=True, allow_nan=False) + "\n").encode())
    except (OSError, ValueError, NamespaceLockError, sqlite3.Error) as exc:
        # Diagnostics cannot invalidate scientific outputs or certify success.
        print(f"Warning: performance telemetry unavailable: {exc}", file=sys.stderr)


@contextlib.contextmanager
def measure(phase):
    started = time.perf_counter()
    with _lock:
        before = dict(_counters)
    status = "failed"
    try:
        yield
        status = "ok"
    finally:
        with _lock:
            delta = {key: value - before.get(key, 0) for key, value in _counters.items()}
            emit(phase, started, delta, status)


def _finish():
    emit("process", _started, dict(_counters), "exit")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("start", "elapsed", "read"))
    parser.add_argument("--directory")
    parser.add_argument("--phase")
    parser.add_argument("--started", type=float)
    parser.add_argument("--status", choices=("ok", "failed"), default="ok")
    args = parser.parse_args()
    if args.action == "read":
        if not args.directory:
            parser.error("--directory is required")
        try:
            directory = Path(args.directory).absolute()
            # Path.glob can silently treat inaccessible directories as empty.
            if not directory.is_dir() or not os.access(directory, os.R_OK | os.X_OK):
                parser.error(f"--directory must name an existing readable directory: {directory}")
            for record in records(directory):
                print(json.dumps(record, sort_keys=True))
        except (OSError, ValueError, RecursionError, sqlite3.Error, zlib.error) as exc:
            parser.exit(1, f"{parser.prog}: cannot read performance logs in {args.directory}: {exc}\n")
        return

    if args.action == "start":
        print(time.perf_counter())
    else:
        if args.phase is None or args.started is None:
            parser.error("Elapsed requires --phase and --started")
        seconds = time.perf_counter() - args.started
        if not math.isfinite(seconds) or seconds < 0:
            parser.error("--started must yield a finite, non-negative elapsed time")
        write_row({"schema_version": 1, "phase": args.phase, "pid": os.getppid(),
                   "seconds": seconds, "status": args.status, "wall_only": True})

    # Only successful timing commands opt into process telemetry.
    if __name__ == "__main__":
        atexit.register(_finish)


if __name__ == "__main__":
    main()
else:
    atexit.register(_finish)
