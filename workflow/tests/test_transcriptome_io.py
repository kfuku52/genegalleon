"""Offline multi-process admission and command lifetime tests."""

import fcntl
import gzip
import os
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager
from pathlib import Path

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
LIMITER = SUPPORT / "getfastq_io.py"
CLI = [sys.executable, LIMITER]
POOL_NAME = f".genegalleon-getfastq-{os.getuid()}"


@pytest.fixture
def io(monkeypatch):
    monkeypatch.syspath_prepend(str(SUPPORT))
    import getfastq_io
    return getfastq_io


@pytest.fixture
def pool(tmp_path):
    return tmp_path / POOL_NAME


@pytest.fixture
def env(pool):
    return environment(pool)


def environment(pool, slots=1, **kwargs):
    if slots:
        pool.mkdir(exist_ok=True, mode=0o700)
    return {**os.environ, "getfastq_io_dir": str(pool), "getfastq_io_slots": str(slots),
            "getfastq_io_wait_seconds": "10", "getfastq_io_psi": "0", **kwargs}


def command(script, *options):
    return [*CLI, *options, "--", sys.executable, "-c", script]


def run(argv, timeout=5, **kwargs):
    return subprocess.run(argv, timeout=timeout, text=True, capture_output=True, **kwargs)


def wait_until(ready):
    deadline = time.monotonic() + 15
    while not ready():
        if time.monotonic() > deadline:
            pytest.fail("I/O fixture did not reach barrier")
        time.sleep(0.025)


@contextmanager
def worker(argv, **kwargs):
    with subprocess.Popen(argv, stderr=subprocess.PIPE, text=True, **kwargs) as process:
        try:
            yield process
        finally:
            if process.poll() is None:
                process.kill()
                process.wait(timeout=10)


def run_workers(jobs, argv, env, goal):
    with ExitStack() as cleanup:
        processes = [cleanup.enter_context(worker(argv, env=env, cwd=job)) for job in jobs]
        wait_until(lambda: sum((job / "ready").exists() for job in jobs) >= goal)
        (jobs[0].parent / "go").touch()
        for process in processes:
            _, error = process.communicate(timeout=20)
            assert process.returncode == 0, error


def test_partial_launch_reaps_workers(tmp_path, monkeypatch, pool):
    started = []
    launch = subprocess.Popen

    def fail_third(*args, **kwargs):
        if len(started) == 2:
            wait_until(lambda: len(list(tmp_path.glob("ready*"))) == 2)
            raise OSError("third launch failed")
        started.append(launch(*args, **kwargs))
        return started[-1]

    monkeypatch.setattr(subprocess, "Popen", fail_third)
    argv = command("import os,time; open('ready%d' % os.getpid(),'w').close(); time.sleep(30)")
    with pytest.raises(OSError, match="third launch failed"):
        run_workers([tmp_path] * 4, argv, environment(pool, 2), 2)
    assert len(started) == 2 and all(p.returncode is not None for p in started)


def test_same_input_io_workers(tmp_path):
    source = tmp_path / "fixture"
    source.write_bytes(b"@read\nACGT\n+\n!!!!\n" * 2048)
    # A single append per event gives a common order even on systems where
    # monotonic clocks use a different origin for each process.
    script = """
import gzip, time
from pathlib import Path
events = open('../events', 'ab', buffering=0)
events.write(b'+')
Path('ready').touch()
deadline = time.monotonic() + 20
while not Path('../go').exists():
    if time.monotonic() >= deadline:
        raise SystemExit("fixture barrier timed out")
    time.sleep(.01)
Path('reads.gz').write_bytes(gzip.compress(Path('../../fixture').read_bytes(), mtime=0))
time.sleep(.15)
events.write(b'-')
events.close()
"""
    results = []
    peaks = []
    for limit in (0, 2):
        root = tmp_path / str(limit)
        jobs = [root / str(i) for i in range(4)]
        for job in jobs:
            job.mkdir(parents=True)
        env = environment(tmp_path / "unused", slots=0)
        if limit:
            base = tmp_path / "shared pool"
            base.mkdir()
            prepare = run([*CLI, "--slots", str(limit), "--prepare-pool", base], env=env, check=True)
            pool = Path(prepare.stdout.strip())
            assert pool == base.resolve() / POOL_NAME
            argv = command(script, "--slots", str(limit), "--pool", pool, "--wait-seconds", "10")
        else:
            argv = [sys.executable, "-c", script]
        run_workers(jobs, argv, env, limit or len(jobs))
        events = (root / "events").read_text()
        assert events.count("+") == events.count("-") == len(jobs)
        active = peak = 0
        for event in events:
            active += 1 if event == "+" else -1
            assert active >= 0
            peak = max(peak, active)
        assert active == 0
        peaks.append(peak)
        results.append([(job / "reads.gz").read_bytes() for job in jobs])
        assert all(gzip.decompress(data) == source.read_bytes() for data in results[-1])
    print(f"max simultaneous I/O workers baseline={peaks[0]} limited={peaks[1]}, "
          f"byte-identical={results[0] == results[1]}")
    assert peaks == [4, 2]
    assert results[0] == results[1]


def test_worker_failure_timeout_signals_and_policy(tmp_path, env):
    argv = command("import pathlib,time; pathlib.Path('ready').touch(); time.sleep(60)")
    with worker(argv, env=env, cwd=tmp_path) as owner:
        wait_until(lambda: (tmp_path / "ready").exists())
        for change, message in [({"getfastq_io_slots": "2"}, "conflicts"),
                                ({"getfastq_io_wait_seconds": "1"}, "timed out")]:
            failed = run(command("raise AssertionError"), env={**env, **change}, timeout=10)
            assert failed.returncode != 0 and message in failed.stderr
        with worker(command("raise AssertionError"), env=env) as waiter:
            assert "waiting" in waiter.stderr.readline()
            waiter.terminate()
            assert waiter.wait(timeout=5) == -signal.SIGTERM
        owner.terminate()
        assert owner.wait(timeout=10) == -signal.SIGTERM
    assert run(command("raise SystemExit(7)"), env=env).returncode == 7
    run(command("pass"), env=env, check=True)


def test_preflight_checks_policy_without_waiting_for_a_worker_or_changing_the_limit(pool):
    env = environment(pool, getfastq_io_wait_seconds="1")
    check = [*CLI, "--check-pool"]
    marker = pool / "slots.v1"
    marker.write_bytes(b"002")
    marker.chmod(0o600)
    with marker.open("r+") as lock:
        fcntl.lockf(lock, fcntl.LOCK_EX, 0, 1)
        full = run(check, env={**env, "getfastq_io_slots": "2"})
        assert full.returncode == 0 and "acquired slot" not in full.stderr, full.stderr
        conflict = run(check, env=env)
        assert conflict.returncode != 0 and "conflicts" in conflict.stderr
        fcntl.lockf(lock, fcntl.LOCK_UN, 0, 1)
        fcntl.lockf(lock, fcntl.LOCK_EX, 1, 0)
        blocked = run(check, env=env)
        assert blocked.returncode != 0 and "timed out" in blocked.stderr
    run(check, env=env, check=True)
    assert marker.read_bytes() == b"002"
    run(command("pass"), env=env, check=True)
    assert marker.read_bytes() == b"001"


def test_preflight_under_restrictive_umask_allows_next_worker(pool, env):
    run([*CLI, "--check-pool"], env=env, umask=0o277, check=True)
    marker = pool / "slots.v1"
    assert marker.stat().st_mode & 0o777 == 0o600
    with marker.open("r+") as owner:
        fcntl.lockf(owner, fcntl.LOCK_EX, 1, 1)
        for args in ([*CLI, "--check-pool"], command("raise AssertionError")):
            result = run(args, env=env)
            assert result.returncode == 1 and "conflicts" in result.stderr
    assert marker.read_bytes() == b""
    run(command("import os; assert os.umask(0) == 0o277"), env=env, umask=0o277, check=True)


def test_concurrent_first_use(tmp_path):
    def prepare(mask):
        args = [*CLI, "--slots", "2", "--psi", "0", "--wait-seconds", "3"]
        pool = Path(run([*args, "--prepare-pool", tmp_path], umask=mask, check=True).stdout.strip())
        run([*args, "--pool", pool, "--check-pool"], umask=mask, check=True)
        return pool, (pool / "slots.v1").stat().st_ino

    root = tmp_path.resolve() / POOL_NAME
    with ThreadPoolExecutor(4) as workers:
        pools = set(workers.map(prepare, [0, 0o077, 0o277, 0o777]))
    assert pools == {(root, (root / "slots.v1").stat().st_ino)}
    assert root.stat().st_mode & 0o777 == 0o700
    assert (root / "slots.v1").stat().st_mode & 0o777 == 0o600


def test_explicit_options_block_a_second_workspace_before_command_writes(tmp_path, pool):
    # Keep shell assignments local. Only the CLI arguments carry the policy.
    env = {k: v for k, v in os.environ.items() if not k.startswith("getfastq_io_")}
    pool.mkdir(mode=0o700)
    policy = pool / "slots.v1"
    policy.write_bytes(b"001")
    policy.chmod(0o600)
    destination = tmp_path / "workspace" / "output"
    destination.parent.mkdir()
    destination.write_bytes(b"existing")
    script = '''
getfastq_io_slots=1
getfastq_io_dir=$3
exec "$1" "$2" --pool "$getfastq_io_dir" --slots "$getfastq_io_slots" --wait-seconds 1 \
  -- "$1" -c 'from pathlib import Path; Path("output").write_bytes(b"new")'
'''
    args = ["bash", "-c", script, "test", sys.executable, LIMITER, pool]
    with policy.open("r+") as owner:
        fcntl.lockf(owner, fcntl.LOCK_EX, 1, 1)
        result = run(args, cwd=destination.parent, env=env)
        assert result.returncode == 1 and "timed out" in result.stderr
        assert destination.read_bytes() == b"existing"
    run(args, cwd=destination.parent, env=env, check=True)
    assert destination.read_bytes() == b"new"


@pytest.mark.parametrize("delayed", ["open_pool", "try_slot"])
def test_admission_deadline_covers_pool_access_and_late_success(monkeypatch, capsys, delayed, io, pool):
    env = environment(pool, getfastq_io_wait_seconds="1")
    for key in ("getfastq_io_dir", "getfastq_io_slots", "getfastq_io_wait_seconds", "getfastq_io_psi"):
        monkeypatch.setenv(key, env[key])
    operation = getattr(io, delayed)
    now = 0

    def slow_success(*args):
        nonlocal now
        result = operation(*args)
        assert result is not None
        now += 1
        return result

    monkeypatch.setattr(io.time, "monotonic", lambda: now)
    monkeypatch.setattr(io, delayed, slow_success)
    monkeypatch.setattr(sys, "argv", ["getfastq_io", "--", "getfastq"])
    monkeypatch.setattr(os, "execvp", lambda *_: pytest.fail("executed after the admission deadline"))
    with pytest.raises(TimeoutError, match="timed out after 1s"):
        io.main()
    assert "acquired slot" not in capsys.readouterr().err
    # Probe from a different process while this (timed-out) process is still alive.
    run(command("pass"), env=env, check=True)


def test_io_pressure_and_invalid_paths(tmp_path, monkeypatch, io, pool, env):
    psi = tmp_path / "psi"
    psi.write_text("some avg10=31.25 avg60=3.00 total=123\n")
    assert io.pressure(psi) == 31.25
    for invalid in ("some avg10=nan", "some avg10=0_1", "some avg10=120", "some avg60=0", "full avg10=1"):
        psi.write_text(invalid + "\n")
        assert io.pressure(psi) is None
    assert io.pressure(tmp_path / "absent") is None
    for samples in ([50, 5], [None]):
        values = iter(samples)
        monkeypatch.setattr(io, "pressure", lambda values=values: next(values))
        with (tmp_path / "dummy").open("w+") as handle:
            assert io.admit(handle.fileno(), 1, 2, 30) == 1
        assert list(values) == []
    monkeypatch.setattr(io, "pressure", lambda: 99)
    with pytest.raises(TimeoutError):
        io.admit(-1, 1, .05, 50)
    for key, value in [("getfastq_io_slots", "-1"), ("getfastq_io_psi", "101"),
                       ("getfastq_io_psi", "0_0"), ("getfastq_io_wait_seconds", "0"), ("getfastq_io_dir", "/")]:
        assert run(command("pass"), env={**env, key: value}).returncode != 0
    foreign = tmp_path / "foreign"
    foreign.write_text("keep")
    (pool / "slots.v1").symlink_to(foreign)
    assert run(command("pass"), env=env).returncode != 0
    assert foreign.read_text() == "keep" and (pool / "slots.v1").is_symlink()


@pytest.mark.parametrize("unsafe", ["hardlink", "permissions", "malformed", "read-only"])
def test_unsafe_lock_file_is_never_replaced(tmp_path, unsafe, pool, env):
    lock = pool / "slots.v1"
    original = b"abc" if unsafe == "malformed" else b"002"
    lock.write_bytes(original)
    lock.chmod({"permissions": 0o660, "read-only": 0o400}.get(unsafe, 0o600))
    if unsafe == "hardlink":
        os.link(lock, tmp_path / "foreign")
    inode = lock.stat().st_ino
    result = run(command("pass"), env=env)
    assert result.returncode and "getfastq I/O" in result.stderr
    assert lock.read_bytes() == original and lock.stat().st_ino == inode


def test_pool_creation_verifies_inherited_permissions(tmp_path, monkeypatch, io):
    root = tmp_path / POOL_NAME
    mkdir = Path.mkdir

    def inherited_acl(path, *args, **kwargs):
        mkdir(path, *args, **kwargs)
        if path == root:
            path.chmod(0o770)

    monkeypatch.setattr(Path, "mkdir", inherited_acl)
    monkeypatch.setenv("getfastq_io_slots", "2")
    monkeypatch.setattr(sys, "argv", ["getfastq_io", "--prepare-pool", str(tmp_path)])
    assert io.main() == 0
    assert root.stat().st_mode & 0o777 == 0o700
    # If the server fails to apply the restriction, preparation must fail.
    monkeypatch.setattr(os, "fchmod", lambda fd, mode: None)
    with pytest.raises(io.NamespaceLockError, match="privacy"):
        io.main()
    root.rmdir()
    foreign = tmp_path / "foreign"
    foreign.mkdir()
    foreign.chmod(0o750)
    root.symlink_to(foreign)
    with pytest.raises(io.NamespaceLockError, match="Symlinked"):
        io.main()
    assert foreign.stat().st_mode & 0o777 == 0o750


@pytest.mark.parametrize("effective", [True, False])
def test_new_policy_inherits_permissions(monkeypatch, io, pool, env, effective):
    original, chmod = os.open, os.fchmod

    def inherited(path, flags, *args, **kwargs):
        fd = original(path, flags, *args, **kwargs)
        if path == "slots.v1" and flags & os.O_CREAT:
            chmod(fd, 0o660)
        return fd

    monkeypatch.setattr(os, "open", inherited)
    if not effective:
        monkeypatch.setattr(os, "fchmod", lambda *_: None)
        with pytest.raises(ValueError, match="0600"):
            io.acquire(pool, 1, 1, 0)
        assert (pool / "slots.v1").read_bytes() == b""
        return
    io.acquire(pool, 1, 1, 0, check_only=True)
    assert (pool / "slots.v1").stat().st_mode & 0o777 == 0o600
    run(command("pass"), env=env, check=True)


@pytest.mark.parametrize("inherited", [0o660, 0o400])
@pytest.mark.parametrize(("scenario", "error"), [
    ("visible", None), ("unknown", "cannot identify"), ("local", "distributed POSIX"), ("replaced", "replaced"),
])
def test_first_pool_check_verifies_reopened_policy(monkeypatch, io, pool, scenario, error, inherited):
    pool.mkdir(mode=0o700)
    policy = pool / "slots.v1"
    original = os.open
    files = []
    creator = None

    def track_open(path, flags, *args, **kwargs):
        nonlocal creator
        if path == "slots.v1" and flags & os.O_RDWR and not flags & os.O_CREAT:
            if not policy.stat().st_mode & 0o200:
                raise PermissionError("owner cannot reopen for writing")
        fd = original(path, flags, *args, **kwargs)
        if path == "slots.v1":
            files.append(fd)
            if flags & os.O_CREAT:
                creator = fd
                policy.chmod(inherited)
                if scenario == "replaced":
                    policy.rename(pool / "original")
                    policy.write_bytes(b"002")
                    policy.chmod(inherited)
        return fd

    def mounts(path):
        if path.name == "mountinfo":
            return ("307 0 1:2 / / rw - fakeowner dev rw\n"
                    "308 307 3:4 / /slots.v1 rw - nfs server rw,local_lock=posix\n")
        fd = int(path.name)
        if os.path.isdir(fd):
            return "mnt_id:\t307"
        if fd == creator or scenario == "unknown":
            return "mnt_id:\t53"  # Docker Desktop's creator mount is outside the namespace.
        return "mnt_id:\t308" if scenario == "local" else "mnt_id:\t307"

    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(os, "open", track_open)
    monkeypatch.setattr(Path, "read_text", mounts)
    monkeypatch.setattr(sys, "argv", ["getfastq_io", "--pool", str(pool), "--slots", "1", "--check-pool"])
    if error:
        with pytest.raises(ValueError, match=error):
            io.main()
    else:
        assert io.main() == 0
    assert len(files) == (3 if inherited == 0o400 and not error else 2)
    for fd in files:
        with pytest.raises(OSError):
            os.fstat(fd)
    assert policy.read_bytes() == (b"002" if scenario == "replaced" else b"")
    assert policy.stat().st_mode & 0o777 == (inherited if error else 0o600)
    if scenario == "replaced":
        assert (pool / "original").stat().st_mode & 0o777 == inherited
    if not error:
        creator = None  # The second check may reuse the creator's descriptor number.
        assert io.main() == 0


def test_policy_mount_uses_distributed_locks(monkeypatch, io, pool):
    pool.mkdir(mode=0o700)
    policy = pool / "slots.v1"
    policy.touch(mode=0o600)

    def mounts(path):
        if path.name == "mountinfo":
            return ("91 0 1:2 / / rw - nfs server rw,local_lock=none\n"
                    "92 91 3:4 / /slots.v1 rw - nfs server rw,local_lock=posix\n")
        return "mnt_id:\t91" if os.path.isdir(int(path.name)) else "mnt_id:\t92"

    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(Path, "read_text", mounts)
    with pytest.raises(ValueError, match="distributed POSIX"):
        os.close(io.acquire(pool, 1, 1, 0))
    assert policy.read_bytes() == b""


@pytest.mark.parametrize("root", [Path("/gg_getfastq_io"), Path("//gg_getfastq_io")])
def test_linux_bind_uses_backing_mount_lock_policy(monkeypatch, root, io):
    mounts = {
        "/proc/self/fdinfo/4": "pos:\t0\nmnt_id:\t92\n",
        "/proc/self/mountinfo": "91 0 1:2 / / rw - ext4 dev rw\n"
                                "92 91 3:4 /pool /gg_getfastq_io rw - nfs server rw,local_lock=posix\n",
    }
    monkeypatch.setattr(io.sys, "platform", "linux")
    monkeypatch.setattr(Path, "read_text", lambda self: mounts[str(self)])
    with pytest.raises(ValueError, match="distributed POSIX"):
        io.check_mount(4, root)
    mounts["/proc/self/mountinfo"] = mounts["/proc/self/mountinfo"].replace("local_lock=posix", "local_lock=none")
    io.check_mount(4, root)
    mounts["/proc/self/fdinfo/4"] = "mnt_id:\t91\n"
    with pytest.raises(ValueError, match="missing /gg_getfastq_io container bind"):
        io.check_mount(4, root)


def test_zero_slots_ignore_pressure_and_pool_settings(tmp_path):
    pool = tmp_path / "absent"
    env = environment(pool, slots=0, getfastq_io_wait_seconds="invalid", getfastq_io_psi="invalid")
    result = run(command("pass"), env=env, timeout=10)
    assert result.returncode == 0
    assert "PSI" not in result.stderr and not pool.exists()
    run([*CLI, "--prepare-pool", "/"], check=True, env=env)
    run([*CLI, "--check-pool"], check=True, env=env)
    assert not list(tmp_path.iterdir())


def test_no_pool_defaults_and_explicit_zero_preserve_command_arguments(tmp_path):
    script = "import sys; print(sys.argv[1:], sys.stdin.read()); sys.exit(12)"
    clean = {k: v for k, v in os.environ.items() if not k.startswith("getfastq_io_")}
    for options, env in [
        ([], clean),
        (["--slots", "0", "--pool", tmp_path, "--psi", "invalid"], {**clean, "getfastq_io_slots": "2"}),
    ]:
        result = run([*command(script, *options), "--slots", "5"], input="stdin", env=env, cwd=tmp_path)
        assert result.returncode == 12
        assert result.stdout == "['--slots', '5'] stdin\n"
        assert result.stderr == ""
        assert not list(tmp_path.iterdir())


def test_closed_standard_streams_cannot_redirect_output_into_the_policy(pool, env):
    script = """
import os
try:
    os.write(1, b"command output")
except OSError:
    pass
"""
    run(["bash", "-c", 'exec "$@" <&- >&-', "test", *command(script)], env=env, check=True)
    assert (pool / "slots.v1").read_bytes() == b"001"
    result = run(["bash", "-c", 'exec "$@" 2>&-', "test", *command("print('output')")], env=env, check=True)
    assert result.stdout == "output\n"
    run(command("pass"), env=env, check=True)


@pytest.mark.parametrize("sig", [signal.SIGPIPE, signal.SIGXFSZ])
def test_native_signal_status_in_both_modes(tmp_path, sig, pool):
    native = ["/bin/sh", "-c", f"ulimit -c 0; kill -s {sig.name[3:]} $$; exit 79"]
    direct = run(native, cwd=tmp_path)
    assert direct.returncode == -sig
    for slots in (0, 1):
        env = environment(pool, slots=slots)
        result = run([*CLI, "--", *native], cwd=tmp_path, env=env)
        assert result.returncode == direct.returncode
    run(command("pass"), env=env, check=True)


def test_ambiguous_arguments_and_unrelated_private_directory(tmp_path, pool, env):
    foreign = tmp_path / "other"
    foreign.mkdir(mode=0o700)
    marker = foreign / "slots.v1"
    marker.write_bytes(b"083")
    marker.chmod(0o600)
    for options in (["--pool", foreign, "--check-pool"], ["--pool", foreign, "--", "true"],
                    ["--pool", pool, "--prepare-pool", foreign], ["--check-pool", "--"],
                    ["true", "--slots", "0"], ["--", ""]):
        result = run([*CLI, *options], env=env)
        assert result.returncode and result.stderr and "Traceback" not in result.stderr
        assert not list(pool.iterdir()) and list(foreign.iterdir()) == [marker]
        assert marker.read_bytes() == b"083"


@pytest.mark.parametrize("options", [
    ["--slots", "01"], ["--slots", "1000"], ["--psi", "0_0"], ["--psi", "101"],
    ["--wait-seconds", "0"], ["--wait-seconds", "100000000"],
    ["--pool", ""], ["--pool", "relative"], ["--pool", "/"], ["--check-pool"],
    ["--slots", "1", "--slots=0"], ["--psi=101", "--psi", "0"], ["--slo", "0"],
])
def test_invalid_options_never_start_the_command(tmp_path, options, pool, env):
    result = run(command("open('unexpected', 'w')", *options), env=env, cwd=tmp_path)
    assert result.returncode != 0 and "Traceback" not in result.stderr
    assert not (tmp_path / "unexpected").exists()
    assert not list(pool.iterdir())


def test_prepare_requires_existing_safe_base(tmp_path):
    alias = tmp_path / "alias"
    alias.symlink_to(tmp_path, target_is_directory=True)
    for invalid in ("/", "", "relative", alias, tmp_path / "missing", tmp_path / "missing/.."):
        result = run([*CLI, "--slots", "1", "--prepare-pool", invalid], cwd=tmp_path)
        assert result.returncode != 0 and not result.stdout
        assert "Traceback" not in result.stderr
        assert list(tmp_path.iterdir()) == [alias]


@pytest.mark.parametrize("sample", ["some avg10=20.00", "some avg10=bad", "some avg10=5 avg10=80", "absent", "denied"])
def test_pressure_cli_waits_without_a_slot_or_falls_back(tmp_path, sample, pool):
    (tmp_path / "sitecustomize.py").write_text("""
import os
from pathlib import Path
original = Path.read_text
def read_text(path, *args, **kwargs):
    if str(path) == "/proc/pressure/io":
        if os.environ["SAMPLE"] == "absent":
            raise FileNotFoundError()
        if os.environ["SAMPLE"] == "denied":
            raise PermissionError()
        return os.environ["SAMPLE"]
    return original(path, *args, **kwargs)
Path.read_text = read_text
""")
    env = environment(pool, SAMPLE=sample, PYTHONPATH=str(tmp_path))
    result = run(command("print('ran')", "--psi", "20", "--wait-seconds", "1"), env=env)
    if sample == "some avg10=20.00":
        assert result.returncode == 1 and not result.stdout
        assert "waiting for PSI" in result.stderr and "timed out" in result.stderr
        assert (pool / "slots.v1").read_bytes() == b""
        run(command("pass"), env=env, check=True)
    else:
        assert result.returncode == 0 and result.stdout == "ran\n"
        assert "PSI unavailable" in result.stderr and "acquired slot" in result.stderr


@pytest.mark.parametrize("sig", [signal.SIGKILL, signal.SIGTERM])
def test_exec_preserves_native_pid_group_streams_and_releases_on_death(sig, env):
    script = """
import os, sys, time
print("native error", file=sys.stderr, flush=True)
print(os.getpid(), os.getpgrp(), sys.argv[1], flush=True)
time.sleep(60)
"""
    with worker([*command(script), "two words"], env=env, stdout=subprocess.PIPE) as process:
        assert process.stdout.readline().strip() == f"{process.pid} {os.getpgrp()} two words"
        process.send_signal(sig)
        _, error = process.communicate(timeout=10)
        assert process.returncode == -sig and "native error" in error
    run(command("pass"), env=env, check=True)


def test_exec_failure_releases_slot_and_idle_limit_can_change(tmp_path, pool, env):
    failed = run([*CLI, "--", tmp_path / "missing"], env=env)
    assert failed.returncode == 127 and "acquired slot" in failed.stderr and "missing" in failed.stderr
    denied = run([*CLI, "--", tmp_path], env=env)
    assert denied.returncode == 126 and "cannot execute" in denied.stderr
    marker = pool / "slots.v1"
    inode = marker.stat().st_ino
    run(command("pass"), env=environment(pool, slots=2), check=True)
    assert marker.stat().st_ino == inode and marker.read_bytes() == b"002"
