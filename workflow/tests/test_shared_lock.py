import errno
import os
import subprocess
import sys
import threading
from pathlib import Path
from unittest.mock import Mock, call

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
sys.path.insert(0, str(SUPPORT))

import shared_lock  # noqa: E402


@pytest.fixture
def fifo_path(tmp_path, monkeypatch):
    fifo = tmp_path / "pipe"
    real_open = os.open

    def checked_open(path, flags, *args, **kwargs):
        if Path(path) == fifo:
            assert flags & os.O_NONBLOCK
            # Create the pipe here so a regression to Path.open cannot block pytest.
            if not fifo.exists():
                os.mkfifo(fifo, 0o600)
        return real_open(path, flags, *args, **kwargs)

    monkeypatch.setattr(os, "open", checked_open)
    return fifo


def test_rejects_fifo_lease(fifo_path):
    with pytest.raises(OSError, match="not a regular file"):
        shared_lock.read_lock_metadata(fifo_path)
    assert fifo_path.is_fifo()


def test_heartbeat_rejects_peerless_fifo(tmp_path, fifo_path):
    with pytest.raises(OSError) as error:
        shared_lock.run_lock_heartbeat(tmp_path / "lease", None, 1, fifo_path)
    assert error.value.errno == errno.ENXIO
    assert fifo_path.is_fifo()


def test_heartbeat_rejects_fifo_before_writing(tmp_path, fifo_path):
    with os.fdopen(os.open(fifo_path, os.O_RDONLY | os.O_NONBLOCK), "rb") as reader:
        with pytest.raises(OSError, match="not a regular file"):
            shared_lock.run_lock_heartbeat(tmp_path / "lease", None, 1, fifo_path)
        assert reader.read(1) == b""
    assert fifo_path.is_fifo()


@pytest.mark.parametrize("command", ["read-metadata", "reclaim-if-stale"])
@pytest.mark.parametrize("symlink", [False, True], ids=["direct", "symlink"])
def test_cli_rejects_peerless_fifo_lease(tmp_path, command, symlink):
    lock = tmp_path / "lease"
    fifo = tmp_path / "pipe" if symlink else lock
    os.mkfifo(fifo, 0o600)
    if symlink:
        lock.symlink_to(fifo)
    args = ("--stale-seconds", "0") if command == "reclaim-if-stale" else ()
    result = subprocess.run(
        [sys.executable, str(SUPPORT / "shared_lock.py"), command, lock, *args],
        capture_output=True, text=True, timeout=5,
    )
    assert result.returncode == 2, result.stderr
    assert result.stdout == ""
    assert "Shared lock operation failed" in result.stderr
    assert "Traceback" not in result.stderr
    assert fifo.is_fifo()
    assert lock.is_symlink() == symlink


def test_permission_denied_does_not_reclaim_live_owner(tmp_path, monkeypatch):
    lock = tmp_path / "shared.lock"
    token = shared_lock.write_lock_file(lock)

    def denied(pid, signum):
        raise PermissionError(errno.EPERM, "Operation not permitted")

    monkeypatch.setattr(shared_lock.os, "kill", denied)

    assert shared_lock.reclaim_if_stale(lock, 86400) is None
    assert shared_lock.read_lock_metadata(lock)["token"] == token


@pytest.mark.parametrize("parameter", ["timeout_seconds", "poll_seconds"])
@pytest.mark.parametrize("invalid", [
    None, "invalid", -1, "nan", float("inf"), float("-inf"), threading.TIMEOUT_MAX + 1,
    pytest.param(10**400, id="float-overflow"),
])
def test_invalid_wait_fails_before_creating_directory(tmp_path, parameter, invalid):
    lock = tmp_path / "new" / "lease"
    waits = {"timeout_seconds": 0, "poll_seconds": 0}
    waits[parameter] = invalid
    with pytest.raises(ValueError):
        shared_lock.acquire_lock(lock, 60, context="test", **waits)
    assert not lock.parent.exists()


@pytest.fixture
def lock_clock(monkeypatch):
    clock = Mock(time=shared_lock.time.time)
    clock.monotonic.return_value = 100.0
    monkeypatch.setattr(shared_lock, "time", clock)
    return clock


@pytest.mark.parametrize("poll, waits, overshoot", [
    ("50", [2], 0),
    ("1.5", [1.5, 0.5], 0),
    ("0.5", [0.5], 2),
])
def test_acquire_does_not_claim_lock_at_or_after_deadline(tmp_path, lock_clock, poll, waits, overshoot):
    lock = tmp_path / "lease"
    owner = shared_lock.acquire_lock(lock, 60, 0, 0, "owner")
    warnings = []

    def wait(seconds):
        lock_clock.monotonic.return_value += seconds
        if lock_clock.sleep.call_count == len(waits):
            lock_clock.monotonic.return_value += overshoot
            assert shared_lock.release_lock(lock, owner)

    lock_clock.sleep.side_effect = wait
    with pytest.raises(RuntimeError, match=r"\[test\] timed out waiting for shared lock for reader") as error:
        shared_lock.acquire_lock(lock, 60, "2", poll, "reader", warnings.append, message_label="[test]")
    assert lock_clock.sleep.call_args_list == [call(seconds) for seconds in waits]
    assert len(warnings) == 1
    assert warnings[0].startswith("[test] waiting for shared lock for reader")
    for message in (warnings[0], str(error.value)):
        assert f"pid={os.getpid()}," in message
        assert f"lock={lock}" in message
    assert not lock.exists()


def test_zero_poll_can_acquire_before_deadline(tmp_path, lock_clock):
    lock = tmp_path / "lease"
    owner = shared_lock.acquire_lock(lock, 60, 0, 0, "owner")
    lock_clock.sleep.side_effect = lambda seconds: shared_lock.release_lock(lock, owner)
    successor = shared_lock.acquire_lock(lock, 60, "2", "0", "reader")
    lock_clock.sleep.assert_called_once_with(0)
    assert shared_lock.release_lock(lock, successor)


def test_zero_timeout_allows_stale_recovery_without_waiting(tmp_path, lock_clock):
    lock = tmp_path / "lease"
    lock_clock.sleep.side_effect = AssertionError("unexpected wait")
    owner = shared_lock.acquire_lock(lock, 60, 0, 0, "owner")
    with pytest.raises(RuntimeError, match="timed out waiting for shared lock"):
        shared_lock.acquire_lock(lock, 60, 0, 50, "reader")
    os.utime(lock, (0, 0))
    warnings = []
    successor = shared_lock.acquire_lock(lock, 60, "0", "0", "reader", warnings.append)
    assert len(warnings) == 1
    assert "recovered stale lock for reader" in warnings[0]
    assert not shared_lock.release_lock(lock, owner)
    assert shared_lock.release_lock(lock, successor)


@pytest.mark.parametrize("target", ["threading.Thread", "threading.Thread.start"])
@pytest.mark.parametrize("error", [RuntimeError, KeyboardInterrupt])
def test_heartbeat_startup_failure_releases_lease(tmp_path, monkeypatch, target, error):
    lock = tmp_path / "lease"
    failure = error("startup failed")

    def fail(*args, **kwargs):
        assert lock.exists()
        raise failure

    monkeypatch.setattr(target, fail)
    with pytest.raises(error) as caught:
        shared_lock.acquire_lock(lock, 60, 0, 0, "test", heartbeat_interval_seconds=1)
    assert caught.value is failure
    assert not lock.exists()


def test_heartbeat_startup_failure_preserves_successor(tmp_path, monkeypatch):
    lock = tmp_path / "lease"
    replacement = tmp_path / "replacement"
    successor = shared_lock.acquire_lock(replacement, 60, 0, 0, "successor")

    def replace_and_fail(thread):
        replacement.replace(lock)
        raise RuntimeError("startup failed")

    monkeypatch.setattr(threading.Thread, "start", replace_and_fail)
    with pytest.raises(RuntimeError, match="startup failed"):
        shared_lock.acquire_lock(lock, 60, 0, 0, "test", heartbeat_interval_seconds=1)
    assert shared_lock.release_lock(lock, successor)


@pytest.mark.parametrize("cleanup", [OSError, SystemExit])
def test_heartbeat_rollback_failure_is_visible(tmp_path, monkeypatch, cleanup):
    lock = tmp_path / "lease"
    startup = KeyboardInterrupt()
    rollback = cleanup("rollback failed")
    unlink = Path.unlink

    def fail_release(path, **kwargs):
        if path == lock:
            raise rollback
        return unlink(path, **kwargs)

    monkeypatch.setattr(Path, "unlink", fail_release)
    monkeypatch.setattr(threading.Thread, "start", Mock(side_effect=startup))
    with pytest.raises((KeyboardInterrupt, SystemExit)) as caught:
        shared_lock.acquire_lock(lock, 60, 0, 0, "test", heartbeat_interval_seconds=1)
    if cleanup is OSError:
        assert caught.value is startup
        assert startup.__cause__ is rollback
    else:
        assert caught.value is rollback


@pytest.mark.parametrize("interval", [
    None, 0, -1, "nan", float("inf"), float("-inf"), threading.TIMEOUT_MAX + 1,
    pytest.param(10**400, id="float-overflow"), "invalid",
])
def test_invalid_heartbeat_interval_fails_before_start(tmp_path, monkeypatch, interval):
    lock = tmp_path / "new" / "lease"
    monkeypatch.setattr(threading, "Thread", Mock(side_effect=AssertionError("unexpected heartbeat")))
    with pytest.raises(ValueError):
        shared_lock.start_lock_heartbeat(lock, interval, None)
    if interval is not None:
        with pytest.raises(ValueError):
            shared_lock.acquire_lock(lock, 60, 0, 0, "test", heartbeat_interval_seconds=interval)
    assert not lock.parent.exists()


@pytest.mark.parametrize("interval", [None, "60", threading.TIMEOUT_MAX])
def test_acquire_with_supported_heartbeat_interval(tmp_path, interval):
    lock = tmp_path / "lease"
    owner = shared_lock.acquire_lock(lock, 60, 0, 0, "test", heartbeat_interval_seconds=interval)
    assert (owner.heartbeat_state is None) == (interval is None)
    assert shared_lock.release_lock(lock, owner)
    assert not lock.exists()


@pytest.mark.parametrize("interval", [0, -1, float("nan"), float("inf")])
def test_heartbeat_loop_rejects_invalid_interval_without_touching_control(tmp_path, interval):
    control = tmp_path / "control"
    control.write_text("preserve")
    with pytest.raises(ValueError, match="positive"):
        shared_lock.run_lock_heartbeat(tmp_path / "lock", "token", interval, control)
    assert control.read_text() == "preserve"


@pytest.mark.parametrize("unsafe", ["public", "hardlink", "symlink"])
def test_heartbeat_loop_rejects_unsafe_control_without_removing_it(tmp_path, unsafe):
    control = tmp_path / "control"
    control.write_text("preserve")
    control.chmod(0o600)
    if unsafe == "public":
        control.chmod(0o644)
    elif unsafe == "hardlink":
        os.link(control, tmp_path / "alias")
    else:
        control.rename(tmp_path / "target")
        control.symlink_to(tmp_path / "target")
    with pytest.raises((ValueError, OSError)):
        shared_lock.run_lock_heartbeat(tmp_path / "lock", "token", 1, control)
    assert control.read_text() == "preserve"


def test_heartbeat_control_replacement_is_preserved(tmp_path):
    control = tmp_path / "control"
    control.touch(mode=0o600)
    lock = tmp_path / "lease"
    token = shared_lock.write_lock_file(lock)
    process = subprocess.Popen([
        sys.executable, str(SUPPORT / "shared_lock.py"), "heartbeat-loop", str(lock),
        "--token", token, "--interval", "60", "--control-file", str(control),
    ], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try:
        import time
        deadline = time.monotonic() + 3
        while control.stat().st_size == 0:
            assert time.monotonic() < deadline
            time.sleep(0.01)
        control.unlink()
        control.write_text("replacement")
        process.communicate(timeout=3)
        assert process.returncode == 0
        assert control.read_text() == "replacement"
        assert shared_lock.read_lock_metadata(lock)["token"] == token
    finally:
        if process.poll() is None:
            process.kill()
        process.wait()


def test_unexpected_pid_probe_error_preserves_lock(tmp_path, monkeypatch):
    lock = tmp_path / "shared.lock"
    token = shared_lock.write_lock_file(lock)

    def failed(pid, signum):
        raise OSError(errno.EIO, "Input/output error")

    monkeypatch.setattr(shared_lock.os, "kill", failed)

    with pytest.raises(OSError, match="Input/output error"):
        shared_lock.reclaim_if_stale(lock, 86400)
    assert shared_lock.read_lock_metadata(lock)["token"] == token


def test_snapshot_cannot_mix_metadata_and_inode_during_owner_handoff(tmp_path, monkeypatch):
    lock = tmp_path / "shared.lock"
    old_token = shared_lock.write_lock_file(lock, pid=99999999)
    old_stat = lock.stat()
    original_fstat = os.fstat
    replaced = False

    def replace_before_fstat(fd):
        nonlocal replaced
        if not replaced:
            replaced = True
            lock.unlink()
            shared_lock.write_lock_file(lock)
        return original_fstat(fd)

    monkeypatch.setattr(os, "fstat", replace_before_fstat)
    metadata, stat_result = shared_lock.read_lock_snapshot(lock)
    assert metadata["token"] == old_token
    assert (stat_result.st_dev, stat_result.st_ino) == (old_stat.st_dev, old_stat.st_ino)
    assert shared_lock.read_lock_metadata(lock)["token"] != old_token
    assert shared_lock.reclaim_if_stale(lock, 86400) is None
    assert lock.exists()


def test_previous_owner_cannot_release_or_heartbeat_replacement(tmp_path):
    lock = tmp_path / "shared.lock"
    previous = shared_lock.acquire_lock(lock, 1, 1, 0.01, "previous")
    os.utime(lock, (0, 0))
    replacement = shared_lock.acquire_lock(lock, 1, 1, 0.01, "replacement")
    before = lock.stat().st_mtime_ns
    assert previous.token != replacement.token
    assert not shared_lock.update_owned_lock(lock, previous.token)
    assert lock.stat().st_mtime_ns == before
    assert not shared_lock.release_lock(lock, previous)
    assert shared_lock.read_lock_metadata(lock)["token"] == replacement.token
    assert shared_lock.release_lock(lock, replacement)
    assert not lock.exists()


def test_mutation_guard_blocks_other_process_until_handoff_finishes(tmp_path):
    lock = tmp_path / "shared.lock"
    script = """
import sys
from shared_lock import try_create_lock
print('attempting', flush=True)
assert try_create_lock(sys.argv[1])
print('acquired', flush=True)
"""
    with shared_lock.lock_mutation_guard(lock):
        child = subprocess.Popen(
            [sys.executable, "-c", script, str(lock)],
            env={**os.environ, "PYTHONPATH": str(SUPPORT)},
            text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        assert child.stdout.readline().strip() == "attempting"
        with pytest.raises(subprocess.TimeoutExpired):
            child.communicate(timeout=0.2)
        assert not lock.exists()
    stdout, stderr = child.communicate(timeout=5)
    assert child.returncode == 0, stderr
    assert "acquired" in stdout
    assert lock.exists()


def test_shell_old_owner_preserves_replacement_and_stops_heartbeat(tmp_path):
    lock = tmp_path / "shared.lock"
    script = r'''
set -euo pipefail
source "$1/gg_shared_lock.sh"
gg_shared_lock_acquire "$2" audit
gg_shared_lock_start_heartbeat "$2"
heartbeat_pid=$GG_SHARED_LOCK_HEARTBEAT_PID
python - "$1" "$2" "$$" <<'PY'
import os
import sys
sys.path.insert(0, sys.argv[1])
from shared_lock import reclaim_if_stale, write_lock_file
os.utime(sys.argv[2], (0, 0))
assert reclaim_if_stale(sys.argv[2], 1)
write_lock_file(sys.argv[2], pid=int(sys.argv[3]), token='replacement')
os.utime(sys.argv[2], (1, 1))
PY
sleep 1.2
gg_shared_lock_stop_heartbeat "$heartbeat_pid"
gg_shared_lock_release "$2"
'''
    result = subprocess.run(
        ["bash", "-c", script, "audit", str(SUPPORT), str(lock)],
        env={**os.environ, "GG_LOCK_HEARTBEAT_SECONDS": "1"},
        capture_output=True, text=True, timeout=15,
    )
    assert result.returncode == 0, result.stderr
    assert shared_lock.read_lock_metadata(lock)["token"] == "replacement"
    assert lock.stat().st_mtime == 1


def test_shell_reports_guard_errors_without_retrying_as_contention(tmp_path):
    lock = tmp_path / "shared.lock"
    unrelated = tmp_path / "unrelated"
    unrelated.write_text("preserve")
    (tmp_path / ".shared.lock.guard").symlink_to(unrelated)
    result = subprocess.run(
        ["bash", "-c", 'source "$1/gg_shared_lock.sh"; gg_shared_lock_acquire "$2" audit',
         "audit", str(SUPPORT), str(lock)],
        capture_output=True, text=True, timeout=5,
    )
    assert result.returncode == 2, result.stderr
    assert "Shared lock operation failed" in result.stderr
    assert not lock.exists()
    assert unrelated.read_text() == "preserve"
