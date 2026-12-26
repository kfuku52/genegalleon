"""Original performance bodies remain readable with bounded live file counts."""

import errno
import json
import os
import sqlite3
import subprocess
import sys
from contextlib import closing
from pathlib import Path
from unittest.mock import ANY, Mock

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
if str(SUPPORT) not in sys.path:
    sys.path.insert(0, str(SUPPORT))
import metadata_store as metadata  # noqa: E402
import performance_log as log  # noqa: E402


def frame(pid):
    return {
        "schema_version": 1,
        "phase": "fixture",
        "pid": pid,
        "host": "fixture",
        "job_id": "12345",
        "array_task_id": "1",
        "seconds": 1.25,
        "status": "ok",
    }


def emit(root, pid):
    raw = (json.dumps(frame(pid), sort_keys=True) + "\n").encode()
    log.append(root, pid, raw)
    return raw


def test_live_stripes_collection_generations_and_restore_preserve_all_records(tmp_path):
    root = tmp_path / "versions/performance"
    for pid in range(1, 257):
        emit(root, pid)
    assert len(list(root.glob("*.jsonl"))) == 64
    before = list(log.records(root))
    source = {p.name: (p.read_bytes(), p.stat().st_mode & 0o777, p.stat().st_mtime_ns) for p in root.glob("*.jsonl")}
    first = metadata.pack(root, writers_stopped=True, delete_originals=True, operation_id="first")
    assert first["removed_files"] == 64 and not list(root.glob("*.jsonl"))
    assert list(log.records(root)) == before
    for pid in range(257, 513):
        emit(root, pid)
    assert len(list(root.glob("*.jsonl"))) == 64
    assert all(not p.name.startswith("trace-initial-") for p in root.glob("*.jsonl"))
    combined = list(log.records(root))
    assert sorted(combined, key=lambda r: r["pid"]) == [frame(i) for i in range(1, 513)]
    metadata.pack(root, writers_stopped=True, delete_originals=True, operation_id="second")
    assert list(log.records(root)) == combined
    metadata.restore(root, writers_stopped=True)
    for name, (raw, mode, mtime) in source.items():
        assert (root / name).read_bytes() == raw
        assert (root / name).stat().st_mode & 0o777 == mode
        assert (root / name).stat().st_mtime_ns == mtime
    assert list(log.records(root)) == combined


def test_legacy_pid_jsonl_and_custom_directories_keep_their_layout_and_bytes(tmp_path):
    root = tmp_path / "versions/performance"
    root.mkdir(parents=True)
    old = root / "123.jsonl"
    raw = b'{"pid":123,"phase":"old","status":"exit"}\n'
    old.write_bytes(raw)
    (root / "notes.tsv").write_text("keep\tstatistics\n")
    metadata.pack(root, writers_stopped=True, delete_originals=True)
    assert metadata.archived_bytes(old) == raw and (root / "notes.tsv").read_text() == "keep\tstatistics\n"
    assert list(log.records(root)) == [json.loads(raw)]
    custom = tmp_path / "custom"
    assert emit(custom, 123) == (custom / "123.jsonl").read_bytes()
    with pytest.raises(ValueError, match="registered"):
        metadata.pack(custom, writers_stopped=True)


def test_custom_log_appends_with_normal_creation_permissions(tmp_path):
    root = tmp_path / "custom"
    previous = os.umask(0o002)
    try:
        raw = emit(root, 1)
    finally:
        os.umask(previous)
    path = root / "1.jsonl"
    emit(root, 1)
    assert path.stat().st_mode & 0o777 == 0o664
    assert path.read_bytes() == raw + raw


def test_complete_stripe_write_uses_one_write_and_the_existing_safety_check(tmp_path, monkeypatch):
    root = tmp_path / "versions/performance"
    path = root / "trace-initial-01.jsonl"
    calls = Mock(wraps=os)
    monkeypatch.setattr(log, "os", calls)
    raw = emit(root, 1)
    flags = os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK
    calls.open.assert_called_once_with(path, flags, 0o600)
    calls.write.assert_called_once_with(ANY, raw)
    calls.fstat.assert_called_once_with(calls.write.call_args.args[0])
    calls.read.assert_not_called()
    calls.pread.assert_not_called()
    calls.ftruncate.assert_not_called()
    assert path.read_bytes() == raw


def test_stripe_completes_repeated_short_writes_under_the_same_guard(tmp_path, monkeypatch):
    root = tmp_path / "versions/performance"
    first = emit(root, 1)
    raw = '{"phase":"測定"}\n'.encode()
    write = os.write
    calls = []

    def short_write(fd, data):
        assert (root / ".gg-performance-01.lock.namespace-v1/gate").is_dir()
        calls.append((fd, bytes(data)))
        return write(fd, data[:3])

    with monkeypatch.context() as patch:
        patch.setattr(os, "write", short_write)
        log.append(root, 65, raw)
    assert calls == [(calls[0][0], raw[i:]) for i in range(0, len(raw), 3)]
    last = emit(root, 129)
    assert (root / "trace-initial-01.jsonl").read_bytes() == first + raw + last
    assert list(log.records(root)) == [frame(1), json.loads(raw), frame(129)]


def interrupt_stripe_write(patch, fail):
    """Write five real bytes in two pieces, then fail. Any retry is a test error."""
    write = os.write
    chunks = iter((2, 3, None))

    def interrupted(fd, data):
        size = next(chunks)
        if size is None:
            return fail(fd)
        return write(fd, data[:size])

    patch.setattr(os, "write", interrupted)


@pytest.mark.parametrize("zero", [False, True], ids=["enospc", "zero-progress"])
def test_failed_stripe_append_preserves_earlier_and_later_rows(tmp_path, monkeypatch, zero):
    root = tmp_path / "versions/performance"
    first = emit(root, 1)
    error = OSError(errno.ENOSPC, "stripe full")
    truncate = os.ftruncate
    fail = Mock(return_value=0) if zero else Mock(side_effect=error)

    def rollback(fd, size):
        assert (root / ".gg-performance-01.lock.namespace-v1/gate").is_dir()
        fail.assert_called_once_with(fd)
        assert size == len(first)
        truncate(fd, size)

    with monkeypatch.context() as patch:
        interrupt_stripe_write(patch, fail)
        patch.setattr(os, "ftruncate", rollback)
        with pytest.raises(OSError) as caught:
            emit(root, 65)
    if zero:
        assert "Incomplete performance log write" in str(caught.value)
    else:
        assert caught.value is error
    last = emit(root, 129)
    assert (root / "trace-initial-01.jsonl").read_bytes() == first + last
    assert list(log.records(root)) == [frame(1), frame(129)]


@pytest.mark.parametrize("change", ["growth", "growth-during-read", "overwrite", "replace", "link"])
def test_failed_stripe_append_never_truncates_an_unexpected_tail(tmp_path, monkeypatch, change):
    root = tmp_path / "versions/performance"
    path = root / "trace-initial-01.jsonl"
    first = emit(root, 1)
    raw = b'{"pid":65}\n'
    other = tmp_path / "other"
    error = OSError(errno.EIO, "stripe write failed")
    foreign = b'{"foreign":true}\n'
    pread = os.pread

    def grow():
        with path.open("ab") as handle:
            handle.write(foreign)

    def grow_after_read(*args):
        data = pread(*args)
        grow()
        return data

    def fail(fd):
        if change == "growth":
            grow()
        elif change == "growth-during-read":
            monkeypatch.setattr(os, "pread", grow_after_read)
        elif change == "overwrite":
            with path.open("r+b") as handle:
                handle.seek(len(first))
                handle.write(b"other")
        elif change == "replace":
            path.rename(other)
            path.write_bytes(first + raw[:5])
        else:
            os.link(path, other)
        raise error

    interrupt_stripe_write(monkeypatch, fail)
    monkeypatch.setattr(os, "ftruncate", lambda *_: pytest.fail("unsafe rollback"))
    with pytest.raises(OSError) as caught:
        log.append(root, 65, raw)
    assert caught.value is error
    tail = b"other" if change == "overwrite" else raw[:5]
    if change.startswith("growth"):
        tail += foreign
        with pytest.raises(json.JSONDecodeError):
            list(log.records(root))
    assert path.read_bytes() == first + tail
    if change in ("replace", "link"):
        assert other.read_bytes() == first + raw[:5]


@pytest.mark.parametrize("operation", ["pread", "ftruncate", "close"])
def test_stripe_cleanup_error_does_not_mask_write_failure(tmp_path, monkeypatch, operation):
    root = tmp_path / "versions/performance"
    error = OSError(errno.ENOSPC, "stripe full")
    fail = Mock(side_effect=error)
    interrupt_stripe_write(monkeypatch, fail)
    cleanup = Mock(side_effect=OSError(errno.EIO, "cleanup failed"))
    if operation == "close":
        close = os.close

        def fail_close(fd):
            close(fd)
            if fail.called and fail.call_args.args == (fd,):
                cleanup(fd)

        monkeypatch.setattr(os, "close", fail_close)
    else:
        monkeypatch.setattr(os, operation, cleanup)
    with pytest.raises(OSError) as caught:
        emit(root, 1)
    assert caught.value is error
    cleanup.assert_called_once()


def test_partial_telemetry_write_warns_and_preserves_workload_error(tmp_path, monkeypatch, capsys):
    import performance_metrics as metrics

    root = tmp_path / "versions/performance"
    emit(root, os.getpid())
    monkeypatch.setenv("GG_PERFORMANCE_DIR", str(root))
    interrupt_stripe_write(monkeypatch, Mock(side_effect=OSError(errno.ENOSPC, "stripe full")))
    with pytest.raises(RuntimeError, match="workload failed"):
        with metrics.measure("failure"):
            raise RuntimeError("workload failed")
    warning = capsys.readouterr().err
    assert "Warning: performance telemetry unavailable" in warning and "stripe full" in warning
    assert list(log.records(root)) == [frame(os.getpid())]


def test_nonfinite_telemetry_warns_and_preserves_workload_and_log(tmp_path, monkeypatch, capsys):
    import performance_metrics as metrics

    root = tmp_path / "custom"
    pid = os.getpid()
    first = emit(root, pid)
    monkeypatch.setenv("GG_PERFORMANCE_DIR", str(root))
    monkeypatch.setattr(metrics, "_counters", {})

    metrics.write_row({**frame(pid), "seconds": float("nan")})
    metrics.write_row({"counters": {"samples": [float("inf")]}})
    with pytest.raises(RuntimeError, match="workload failed"):
        with metrics.measure("failure"):
            metrics.count("invalid", float("-inf"))
            raise RuntimeError("workload failed")

    assert capsys.readouterr().err.count("Warning: performance telemetry unavailable:") == 3
    assert (root / f"{pid}.jsonl").read_bytes() == first


@pytest.mark.parametrize(("directory", "size"), [("versions/performance", 0), ("custom", 3)])
def test_zero_progress_and_unguarded_short_writes_fail_without_retry_or_truncate(tmp_path, monkeypatch, directory, size):
    root = tmp_path / directory
    write = os.write
    sizes = iter([size])
    fault = Mock(side_effect=lambda fd, data: write(fd, data[:next(sizes)]))
    monkeypatch.setattr(os, "write", fault)
    monkeypatch.setattr(os, "ftruncate", lambda *_: pytest.fail("unsafe rollback"))
    with pytest.raises(OSError, match="Incomplete performance log write"):
        log.append(root, 1, b'{"pid":1}\n')
    fault.assert_called_once()
    if directory == "custom":
        assert (root / "1.jsonl").read_bytes() == b'{"p'


@pytest.mark.parametrize("relative", ["versions/performance/trace-initial-01.jsonl", "custom/1.jsonl"])
def test_readers_reject_changed_or_invalid_bodies_and_stripe_redirection(tmp_path, relative):
    target = tmp_path / relative
    root = target.parent
    emit(root, 1)
    outside = tmp_path / "keep"
    outside.write_bytes(b"keep")
    target.unlink()
    target.symlink_to(outside)
    with pytest.raises(OSError):
        emit(root, 1)
    assert outside.read_bytes() == b"keep"
    target.unlink()
    os.link(outside, target)
    with pytest.raises(ValueError, match="Unsafe"):
        emit(root, 1)
    assert outside.read_bytes() == b"keep"


@pytest.mark.parametrize(("relative", "error"), [
    ("versions/performance/trace-initial-01.jsonl", "ValueError: Unsafe"),
    ("custom/1.jsonl", "ValueError: Unsafe"),
    ("versions/performance/.gg-performance-01.lock", "NamespaceLockError: Invalid lock marker"),
])
@pytest.mark.parametrize("with_reader", [False, True])
def test_append_rejects_fifo_without_writing_or_leaving_ownership(tmp_path, relative, error, with_reader):
    target = tmp_path / relative
    root = target.parent
    root.mkdir(parents=True, mode=0o700)
    os.mkfifo(target)
    reader = os.open(target, os.O_RDONLY | os.O_NONBLOCK) if with_reader else None
    try:
        code = "import sys, performance_log; performance_log.append(sys.argv[1], 1, b'{}\\n')"
        result = subprocess.run(
            [sys.executable, "-c", code, root], cwd=SUPPORT, capture_output=True, text=True, timeout=5,
        )
        if reader is not None:
            assert os.read(reader, 1) == b""
    finally:
        if reader is not None:
            os.close(reader)
    assert result.returncode == 1, result.stderr
    assert (error if with_reader else "OSError:") in result.stderr, result.stderr
    assert target.is_fifo()
    if target.suffix == ".lock":
        assert not (root / "trace-initial-01.jsonl").exists()
    assert not list(root.glob("*.namespace-v1/gate"))
    assert not list(root.glob("*.namespace-v1/readers/*"))


def test_unrelated_performance_directory_is_not_a_registered_metadata_root(tmp_path):
    root = tmp_path / "performance"
    root.mkdir()
    (root / "1.jsonl").write_text("{}\n")
    with pytest.raises(ValueError, match="registered"):
        metadata.pack(root, writers_stopped=True)


def test_same_stripe_concurrent_writers_preserve_complete_json_records(tmp_path):
    from concurrent.futures import ThreadPoolExecutor

    root = tmp_path / "versions/performance"
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(lambda i: emit(root, 64 * i + 1), range(1, 81)))
    assert len(list(root.glob("*.jsonl"))) == 1
    assert sorted(record["pid"] for record in log.records(root)) == [64 * i + 1 for i in range(1, 81)]


def test_package_import_and_enabled_telemetry_preserve_the_public_import_boundary(tmp_path):
    root = tmp_path / "versions" / "performance"
    code = (
        "from workflow.support.performance_metrics import write_row;"
        "from workflow.support.performance_log import records;"
        "write_row({'phase':'package-import','elapsed':1});"
        "import os,json;print(json.dumps(list(records(os.environ['GG_PERFORMANCE_DIR']))))"
    )
    environment = {key: value for key, value in os.environ.items() if key != "PYTHONPATH"}
    environment["GG_PERFORMANCE_DIR"] = str(root)
    result = subprocess.run(
        [sys.executable, "-c", code], cwd=SUPPORT.parents[1], env=environment, capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    rows = json.loads(result.stdout)
    assert len(rows) == 1 and rows[0]["phase"] == "package-import" and rows[0]["elapsed"] == 1


def test_first_telemetry_write_can_happen_at_process_exit(tmp_path):
    root = tmp_path / "versions" / "performance"
    result = subprocess.run(
        [sys.executable, "-c", "from workflow.support import performance_metrics"],
        env={**os.environ, "GG_PERFORMANCE_DIR": str(root)},
        cwd=SUPPORT.parents[1], capture_output=True, text=True,
    )
    assert result.returncode == 0 and not result.stderr, result.stderr
    assert [row["phase"] for row in log.records(root)] == ["process"]


def run_metrics(ambient, *args):
    return subprocess.run(
        [sys.executable, SUPPORT / "performance_metrics.py", *args],
        env={**os.environ, "GG_PERFORMANCE_DIR": str(ambient)},
        capture_output=True, text=True,
    )


def test_read_cli_leaves_target_and_inherited_directory_untouched(tmp_path):
    root = tmp_path / "versions/performance"
    root.mkdir(parents=True)
    other = tmp_path / "other/versions/performance"
    empty = run_metrics(other, "read", "--directory", root)
    assert empty.returncode == 0 and not empty.stdout and not empty.stderr
    assert not other.parent.exists()

    source = root / "1.jsonl"
    raw = json.dumps(frame(1)) + "\n"
    source.write_text(raw)
    result = run_metrics(root, "read", "--directory", root)
    assert result.returncode == 0 and not result.stderr, result.stderr
    assert json.loads(result.stdout) == frame(1)
    assert list(root.iterdir()) == [source] and source.read_text() == raw


@pytest.mark.parametrize("args", [("--help",), ("read",), ("elapsed",), ("invalid",)])
def test_cli_usage_never_writes_telemetry(tmp_path, args):
    ambient = tmp_path / "versions/performance"
    result = run_metrics(ambient, *args)
    assert result.returncode == (0 if args == ("--help",) else 2)
    assert not ambient.parent.exists()


@pytest.mark.parametrize("started", ["nan", "+inf", "-Infinity", "1e500", "1e300"])
def test_invalid_elapsed_never_writes_wall_or_exit_rows(tmp_path, started):
    root = tmp_path / "versions/performance"
    result = run_metrics(root, "elapsed", "--phase", "fixture", f"--started={started}")
    assert result.returncode == 2 and not result.stdout, result.stderr
    assert "error: --started" in result.stderr and "Traceback" not in result.stderr
    assert not root.parent.exists()


@pytest.mark.parametrize(("now", "started", "expected"), [
    (-2.0, -2.0, 0.0),
    (-2.0, -3.5, 1.5),
    (1e308, -1e308, None),  # Both readings are finite, but their difference overflows.
])
def test_elapsed_checks_the_clock_difference(tmp_path, monkeypatch, capsys, now, started, expected):
    import performance_metrics as metrics

    root = tmp_path / "custom"
    monkeypatch.setenv("GG_PERFORMANCE_DIR", str(root))
    clock = Mock(wraps=metrics.time)
    clock.perf_counter.return_value = now
    monkeypatch.setattr(metrics, "time", clock)
    monkeypatch.setattr(sys, "argv", ["metrics", "elapsed", "--phase", "fixture", f"--started={started}"])
    if expected is None:
        with pytest.raises(SystemExit) as error:
            metrics.main()
        assert error.value.code == 2 and "error: --started" in capsys.readouterr().err
        assert not root.exists()
    else:
        metrics.main()
        (row,) = log.records(root)
        assert row["seconds"] == expected and row["status"] == "ok" and row["wall_only"]
    clock.perf_counter.assert_called_once_with()


@pytest.mark.parametrize("exists", [False, True])
def test_read_cli_rejects_missing_or_regular_file_targets(tmp_path, exists):
    target = tmp_path / "target"
    if exists:
        target.touch()
    result = run_metrics(tmp_path / "ambient", "read", "--directory", target)
    assert result.returncode != 0 and not result.stdout
    assert "directory" in result.stderr and str(target) in result.stderr and "Traceback" not in result.stderr
    assert not (tmp_path / "ambient").exists()


@pytest.mark.parametrize("invalid", ["[]", "{", "[" * 2000], ids=["non-object", "malformed", "deeply-nested"])
def test_read_cli_streams_until_invalid_record_then_fails(tmp_path, invalid):
    (tmp_path / "1.jsonl").write_text('{"pid": 1}\n' + invalid + "\n")
    with pytest.raises((ValueError, RecursionError)) as error:
        list(log.records(tmp_path))
    result = run_metrics(tmp_path / "ambient", "read", "--directory", tmp_path)
    assert result.returncode != 0 and json.loads(result.stdout) == {"pid": 1}
    assert str(error.value) in result.stderr and "Traceback" not in result.stderr
    assert not (tmp_path / "ambient").exists()


def test_start_and_elapsed_still_log_process_exit_and_wall_time(tmp_path):
    start = run_metrics(tmp_path, "start")
    assert start.returncode == 0 and not start.stderr and float(start.stdout) >= 0
    assert [row["phase"] for row in log.records(tmp_path)] == ["process"]
    # Older macOS Python versions use a process-local perf_counter origin.
    started = start.stdout.strip() if sys.platform == "linux" else "0"
    elapsed = run_metrics(tmp_path, "elapsed", "--phase", "work", "--started", started, "--status", "failed")
    assert elapsed.returncode == 0 and not elapsed.stderr
    rows = list(log.records(tmp_path))
    assert sorted(row["phase"] for row in rows) == ["process", "process", "work"]
    wall = next(row for row in rows if row["phase"] == "work")
    assert wall["status"] == "failed" and wall["wall_only"] and wall["seconds"] >= 0
    assert wall["pid"] == os.getpid()


def test_sqlite_failure_is_advisory_only_for_telemetry_writes(tmp_path, monkeypatch, capsys):
    import performance_metrics as metrics

    root = tmp_path / "versions/performance"
    root.mkdir(parents=True)
    with closing(sqlite3.connect(root / metadata.DATABASE)) as db:
        db.execute(f"PRAGMA application_id={metadata.APPLICATION_ID}")
        db.execute(f"PRAGMA user_version={metadata.SCHEMA_VERSION}")

    monkeypatch.setenv("GG_PERFORMANCE_DIR", str(root))
    with metrics.measure("success"):
        pass
    with pytest.raises(RuntimeError, match="workload failed"):
        with metrics.measure("failure"):
            raise RuntimeError("workload failed")
    assert capsys.readouterr().err.count("Warning: performance telemetry unavailable: no such table: metadata") == 2
    with pytest.raises(sqlite3.OperationalError, match="no such table"):
        list(log.records(root))
    result = run_metrics(tmp_path / "ambient", "read", "--directory", root)
    assert result.returncode != 0 and "no such table" in result.stderr and "Traceback" not in result.stderr
    assert not (tmp_path / "ambient").exists()
