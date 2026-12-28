import errno
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

import pytest

from workflow.support.shared_namespace_lock import (
    NamespaceLockError,
    acquire,
    namespace_lock,
    release,
)

HELPER = Path(__file__).resolve().parents[1] / "support" / "shared_namespace_lock.py"
SHELL = HELPER.with_name("gg_shared_lock.sh")


@pytest.mark.parametrize(
    "timeout", [-1, float("nan"), float("inf"), float("-inf"), pytest.param(10**400, id="oversized-int"), None, "bad"]
)
@pytest.mark.parametrize("nonblocking", [False, True])
def test_invalid_timeout_has_no_filesystem_effects(tmp_path, timeout, nonblocking):
    path = tmp_path / "new" / "family.lock"
    with pytest.raises(ValueError, match="timeout"):
        acquire(path, exclusive=True, timeout=timeout, nonblocking=nonblocking)
    assert not path.parent.exists()


def _assert_cli_timeout_error(operation, path, *args):
    result = subprocess.run(
        [sys.executable, HELPER, operation, path, *args],
        capture_output=True, text=True, timeout=5,
    )
    assert result.returncode == 2, result.stderr
    assert result.stdout == ""
    assert "--timeout" in result.stderr
    assert "Traceback" not in result.stderr


@pytest.mark.parametrize("timeout", ["nan", "inf", "1e999", "-inf", "-1", "bad"])
def test_cli_rejects_invalid_timeout_with_gate_held(tmp_path, timeout):
    path = tmp_path / "family.lock"
    with namespace_lock(path, exclusive=True, timeout=0) as held:
        assert held
        _assert_cli_timeout_error("acquire-shared", path, f"--timeout={timeout}")


def test_cli_rejects_invalid_nonblocking_timeout_before_creation(tmp_path):
    path = tmp_path / "new" / "family.lock"
    _assert_cli_timeout_error("acquire-exclusive", path, "--nonblocking", "--timeout=nan")
    assert not path.parent.exists()


@pytest.mark.parametrize("timeout", ["0", "0.125", "2"])
def test_cli_accepts_finite_timeout(tmp_path, timeout):
    path = tmp_path / "family.lock"
    result = subprocess.run(
        [sys.executable, HELPER, "acquire-shared", path, "--timeout", timeout],
        capture_output=True, text=True, timeout=5, check=True,
    )
    release(path, result.stdout.strip(), exclusive=False)


def test_zero_timeout_distinguishes_busy_from_timed_out(tmp_path, monkeypatch):
    path = tmp_path / "family.lock"
    with namespace_lock(path, exclusive=True, timeout=0) as held:
        assert held
        monkeypatch.setattr("time.sleep", lambda _: pytest.fail("zero timeout must not sleep"))
        assert acquire(path, exclusive=False, nonblocking=True, timeout=0) is None
        with pytest.raises(NamespaceLockError, match="Timed out"):
            acquire(path, exclusive=False, timeout=0)


@pytest.mark.parametrize("operation", ["acquire-shared", "acquire-exclusive"])
@pytest.mark.parametrize("with_reader", [False, True])
def test_fifo_marker_is_rejected_before_ownership(tmp_path, operation, with_reader):
    path = tmp_path / "family.lock"
    os.mkfifo(path)
    reader = os.open(path, os.O_RDONLY | os.O_NONBLOCK) if with_reader else None
    try:
        result = subprocess.run(
            [sys.executable, HELPER, operation, path, "--timeout", "0"],
            capture_output=True, text=True, timeout=5,
        )
        if reader is not None:
            assert os.read(reader, 1) == b""
    finally:
        if reader is not None:
            os.close(reader)
    assert result.returncode == 1 and not result.stdout, result.stderr
    assert ("Invalid lock marker" if with_reader else "OSError:") in result.stderr, result.stderr
    assert path.is_fifo()
    assert not (tmp_path / "family.lock.namespace-v1").exists()


def test_regular_marker_contents_are_preserved(tmp_path):
    path = tmp_path / "family.lock"
    path.write_bytes(b"keep")
    with namespace_lock(path, exclusive=True, timeout=0) as held:
        assert held
    assert path.read_bytes() == b"keep"


@pytest.mark.parametrize(("exclusive", "failed_write"), [(True, 1), (False, 2)])
def test_quota_error_does_not_create_an_owner(tmp_path, monkeypatch, exclusive, failed_write):
    path = tmp_path / "family.lock"
    root = tmp_path / "family.lock.namespace-v1"
    original = json.dump
    writes = 0

    def quota_error(owner, stream):
        nonlocal writes
        writes += 1
        if writes == failed_write:
            stream.write('{"token":')
            stream.flush()
            raise OSError(errno.EDQUOT, "Disk quota exceeded")
        original(owner, stream)

    with monkeypatch.context() as patch:
        patch.setattr(json, "dump", quota_error)
        with pytest.raises(OSError) as caught:
            acquire(path, exclusive=exclusive)
    assert caught.value.errno == errno.EDQUOT
    assert list(root.iterdir()) == [root / "readers"]
    assert list((root / "readers").iterdir()) == []
    with namespace_lock(path, exclusive=True, nonblocking=True) as acquired:
        assert acquired


def test_namespace_privacy_survives_inherited_nfs_modes_without_changing_workspace(tmp_path, monkeypatch):
    original = Path.mkdir
    def inherited(self, *args, **kwargs):
        result = original(self, *args, **kwargs)
        if self.name.endswith('.namespace-v1') or self.name == 'readers':
            self.chmod(0o777)
        return result
    monkeypatch.setattr(Path, 'mkdir', inherited)
    path = tmp_path / 'family.lock'
    mode = tmp_path.stat().st_mode
    with namespace_lock(path, exclusive=True):
        root = Path(str(path) + '.namespace-v1')
        assert root.stat().st_mode & 0o077 == 0
        assert (root / 'readers').stat().st_mode & 0o077 == 0
    assert tmp_path.stat().st_mode == mode


def test_ineffective_namespace_permission_tightening_fails_before_ownership(tmp_path, monkeypatch):
    root = tmp_path / 'family.lock.namespace-v1'
    root.mkdir()
    root.chmod(0o777)
    monkeypatch.setattr(os, 'fchmod', lambda *_: None)
    with pytest.raises(NamespaceLockError, match='privacy did not hold'):
        acquire(tmp_path / 'family.lock', exclusive=True)
    assert not (root / 'gate').exists()


@pytest.mark.parametrize("ending,retained", [("exit 0", False), ("exit 7", False), ("exit 137", True), ("kill -TERM $$", True)])
def test_input_core_lock_cleanup_retains_interrupted_ownership(tmp_path, ending, retained):
    core = HELPER.parents[1] / "core" / "gg_input_generation_core.sh"
    text = core.read_text()
    # Exercise the actual lifecycle definitions, without unrelated workflow stages.
    lifecycle = text[text.index("array_lock_paths=()"):text.index("prepare_input_generation_tmp_dirs()")]
    path = tmp_path / "worker.lock"
    script = f"""
set -euo pipefail
gg_support_dir={shlex.quote(str(HELPER.parent))}
write_gg_input_generation_summary_on_exit() {{ return 0; }}
{lifecycle}
input_generation_lock {shlex.quote(str(path))} exclusive
{ending}
"""
    result = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    if retained:
        assert result.returncode >= 128, result.stderr
        assert acquire(path, exclusive=True, nonblocking=True) is None
    else:
        with namespace_lock(path, exclusive=True, nonblocking=True) as held:
            assert held, result.stderr


def test_readers_share_but_exclude_writer_across_processes(tmp_path):
    path = tmp_path / "family.lock"
    tokens = []
    for _ in range(2):
        result = subprocess.run([sys.executable, str(HELPER), "acquire-shared", str(path)],
                                capture_output=True, text=True, check=True)
        tokens.append(result.stdout.strip())
    assert acquire(path, exclusive=True, nonblocking=True) is None
    release(path, tokens[0], exclusive=False)
    assert acquire(path, exclusive=True, nonblocking=True) is None
    release(path, tokens[1], exclusive=False)
    with namespace_lock(path, exclusive=True) as writer:
        assert writer
        assert acquire(path, exclusive=False, nonblocking=True) is None
        assert acquire(path, exclusive=True, nonblocking=True) is None


def test_abandoned_remote_owner_is_not_stolen_by_age(tmp_path):
    path = tmp_path / "family.lock"
    token = acquire(path, exclusive=False)
    owner = Path(str(path) + ".namespace-v1/readers") / token
    payload = json.loads(owner.read_text())
    payload.update(pid=99999999, host="another-node", created_ns=1)
    owner.write_text(json.dumps(payload))
    os.utime(owner, (1, 1))
    with pytest.raises(NamespaceLockError, match="Timed out"):
        acquire(path, exclusive=True, timeout=0.01)
    assert owner.exists()
    release(path, token, exclusive=False)


def test_abandoned_gate_is_fail_closed(tmp_path):
    path = tmp_path / "family.lock"
    token = acquire(path, exclusive=True)
    with pytest.raises(NamespaceLockError, match="Timed out"):
        acquire(path, exclusive=False, timeout=0.01)
    with pytest.raises(NamespaceLockError, match="ownership changed"):
        release(path, "0" * 32, exclusive=True)
    release(path, token, exclusive=True)


def test_nested_readers_and_exception_release(tmp_path):
    path = tmp_path / "family.lock"
    with pytest.raises(ValueError):
        with namespace_lock(path, exclusive=False):
            with namespace_lock(path, exclusive=False):
                raise ValueError("body failure")
    with namespace_lock(path, exclusive=True, nonblocking=True) as acquired:
        assert acquired


@pytest.mark.parametrize("nonblocking", [False, True])
def test_owner_releases_gate_between_mkdir_and_inspection(tmp_path, monkeypatch, nonblocking):
    path = tmp_path / "family.lock"
    owner = acquire(path, exclusive=True)
    gate = Path(str(path) + ".namespace-v1/gate")
    original_mkdir = Path.mkdir
    released = False

    def release_after_collision(directory, *args, **kwargs):
        nonlocal released
        try:
            return original_mkdir(directory, *args, **kwargs)
        except FileExistsError:
            if directory == gate and not released:
                release(path, owner, exclusive=True)
                released = True
            raise

    monkeypatch.setattr(Path, "mkdir", release_after_collision)
    contender = acquire(path, exclusive=True, nonblocking=nonblocking, timeout=1)
    assert released
    if nonblocking:
        assert contender is None
        contender = acquire(path, exclusive=True, nonblocking=True)
    assert contender is not None
    release(path, contender, exclusive=True)


def test_regular_file_at_gate_remains_an_error(tmp_path):
    path = tmp_path / "family.lock"
    with namespace_lock(path, exclusive=True):
        pass
    gate = Path(str(path) + ".namespace-v1/gate")
    gate.write_text("not a lock directory")
    with pytest.raises(NamespaceLockError, match="Invalid lock gate"):
        acquire(path, exclusive=True, nonblocking=True)
    assert gate.read_text() == "not a lock directory"


@pytest.mark.parametrize("part", ["marker", "root", "readers", "gate"])
def test_symlinked_coordination_state_is_rejected(tmp_path, part):
    path = tmp_path / "family.lock"
    target = tmp_path / "elsewhere"
    target.mkdir()
    root = Path(str(path) + ".namespace-v1")
    if part == "marker":
        path.symlink_to(target)
    elif part == "root":
        root.symlink_to(target)
    else:
        root.mkdir()
        (root / part).symlink_to(target)
    with pytest.raises((NamespaceLockError, OSError)):
        acquire(path, exclusive=True, nonblocking=True)
    assert not list(target.iterdir())


def test_shell_holds_same_protocol_until_explicit_release(tmp_path):
    path = tmp_path / "family.lock"
    script = f'''set -euo pipefail
source "{SHELL}"
gg_advisory_shared_lock_acquire "$1"
printf 'ready\\n'
read -r reply
gg_advisory_shared_lock_release
'''
    process = subprocess.Popen(["bash", "-c", script, "test", str(path)],
                               stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, text=True)
    try:
        assert process.stdout.readline() == "ready\n"
        assert acquire(path, exclusive=True, nonblocking=True) is None
        _, stderr = process.communicate("release\n", timeout=10)
        assert process.returncode == 0, stderr
        with namespace_lock(path, exclusive=True, nonblocking=True) as writer:
            assert writer
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()


def test_input_core_shared_lock_retries_registration_contention(tmp_path):
    core = HELPER.parents[1] / "core" / "gg_input_generation_core.sh"
    text = core.read_text()
    lifecycle = text[text.index("array_lock_paths=()"):text.index("prepare_input_generation_tmp_dirs()")]
    path = tmp_path / "phase.lock"
    holder = acquire(path, exclusive=True)
    script = f"""
set -euo pipefail
gg_support_dir={shlex.quote(str(HELPER.parent))}
write_gg_input_generation_summary_on_exit() {{ return 0; }}
{lifecycle}
printf 'starting\\n'
input_generation_lock "$1" shared
printf 'acquired\\n'
"""
    process = subprocess.Popen(["bash", "-c", script, "test", str(path)],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try:
        assert process.stdout.readline() == "starting\n"
        # The old nonblocking reader exits while the registration gate is held.
        with pytest.raises(subprocess.TimeoutExpired):
            process.wait(timeout=0.5)
    finally:
        release(path, holder, exclusive=True)
        stdout, stderr = process.communicate(timeout=10)
    assert process.returncode == 0, stdout + stderr
    assert stdout == "acquired\n"
    with namespace_lock(path, exclusive=True, nonblocking=True) as available:
        assert available


def test_child_write_retains_parent_lease_and_excludes_other_readers(tmp_path):
    path = tmp_path / "family.lock"
    token = acquire(path, exclusive=False, owner_pid=os.getppid())
    other = acquire(path, exclusive=False)
    try:
        with pytest.raises(NamespaceLockError, match="parent process"):
            acquire(path, exclusive=True, parent_reader_token=other, nonblocking=True)
        with pytest.raises(NamespaceLockError, match="Missing parent"):
            acquire(path, exclusive=True, parent_reader_token="0" * 32, nonblocking=True)
        assert acquire(path, exclusive=True, parent_reader_token=token, nonblocking=True) is None
    finally:
        release(path, other, exclusive=False)

    with namespace_lock(path, exclusive=True, parent_reader_token=token, nonblocking=True) as acquired:
        assert acquired
        assert acquire(path, exclusive=False, nonblocking=True) is None
        assert acquire(path, exclusive=True, nonblocking=True) is None
    assert acquire(path, exclusive=True, nonblocking=True) is None
    release(path, token, exclusive=False)
    with namespace_lock(path, exclusive=True, nonblocking=True) as acquired:
        assert acquired


@pytest.mark.parametrize("stale", [False, True])
def test_no_species_tree_summary_cleanup_under_live_producer_lock(tmp_path, stale):
    support = HELPER.parent
    core = (support.parent / "core/gg_gene_evolution_core.sh").read_text()
    helper = core[core.index("delete_family_output() {"):core.index("cleanup_tmp_dir_on_normal_exit() {")]
    summary = core[core.index('  cp_out orthogroup.tree.tsv'):]
    cleanup = summary[summary.index('  if [[ -s "${species_tree_pruned}" ]]'):summary.index("  summary_outputs_changed=1")]
    root = tmp_path / "query2family"
    root.mkdir()
    paths = [root / "stat_species_branch/TPS_stat.species_branch.tsv",
             root / "reconciliation_events/TPS_reconciliation.json"]
    if stale:
        for path in paths:
            path.parent.mkdir()
            path.write_text("old output")
    script = """
set -euo pipefail
source "$gg_support_dir/gg_shared_lock.sh"
gene_family_store_script="$gg_support_dir/gene_family_output_store.py"
og_id=TPS
species_tree_pruned="$dir_output_active/absent.nwk"
args=(lock-path --root "$dir_output_active" --family-id "$og_id")
family=$(python "$gene_family_store_script" "${args[@]}")
gate=$(python "$gene_family_store_script" "${args[@]}" --gate)
gg_advisory_shared_lock_acquire "$family" "$gate"
trap gg_advisory_shared_lock_release EXIT
""" + helper + cleanup + """
test -s "$family.namespace-v1/readers/$GG_ADVISORY_SHARED_LOCK_TOKEN"
"""
    subprocess.run(["bash", "-c", script], cwd=tmp_path, check=True, timeout=25,
                   env=dict(os.environ, gg_support_dir=str(support), dir_output_active=str(root)))
    assert not any(path.exists() for path in paths)
    assert not list(root.rglob("*.namespace-v1/readers/*"))
