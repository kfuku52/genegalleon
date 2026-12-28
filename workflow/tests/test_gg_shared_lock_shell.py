import json
import os
import signal
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
GG_UTIL = REPO_ROOT / "workflow" / "support" / "gg_util.sh"
SUPPORT_DIR = REPO_ROOT / "workflow" / "support"
if str(SUPPORT_DIR) not in sys.path:
    sys.path.insert(0, str(SUPPORT_DIR))

from shared_lock import FIELD_SEPARATOR, read_lock_metadata, try_create_lock  # noqa: E402


@pytest.mark.parametrize("drop_signal", [False, True])
def test_heartbeat_stop_immediately_after_start_reaps_child(tmp_path, drop_signal):
    lock_path = tmp_path / "heartbeat.lock"
    script = f'''
set -euo pipefail
source "{SUPPORT_DIR / 'gg_shared_lock.sh'}"
gg_shared_lock_try_create "{lock_path}"
gg_shared_lock_start_heartbeat "{lock_path}"
heartbeat_pid=$GG_SHARED_LOCK_HEARTBEAT_PID
'''
    if drop_signal:
        # The publisher must also finish if its one-shot TERM is lost.
        script += 'kill() { if [[ "${1:-}" == -0 ]]; then builtin kill "$@"; fi; }; '
    script += f'''
gg_shared_lock_stop_heartbeat "$heartbeat_pid"
gg_shared_lock_release "{lock_path}"
echo stopped
'''
    process = subprocess.Popen(
        ["bash", "-c", script], text=True, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, start_new_session=True,
        env={**os.environ, "TMPDIR": str(tmp_path)},
    )
    try:
        stdout, stderr = process.communicate(timeout=3)
        assert process.returncode == 0, (stdout, stderr)
        assert stdout.strip() == "stopped"
        assert not lock_path.exists()
        assert not list(tmp_path.glob("gg-lock-heartbeat.*"))
    finally:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.wait()


def test_heartbeat_stops_when_workflow_parent_dies(tmp_path):
    lock_path = tmp_path / "heartbeat.lock"
    script = f'''
set -euo pipefail
source "{SUPPORT_DIR / 'gg_shared_lock.sh'}"
gg_shared_lock_try_create "{lock_path}"
gg_shared_lock_start_heartbeat "{lock_path}"
echo ready
read -r response
'''
    process = subprocess.Popen(
        ["bash", "-c", script], text=True, stdin=subprocess.PIPE,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True,
        env={**os.environ, "TMPDIR": str(tmp_path)},
    )
    try:
        assert process.stdout.readline().strip() == "ready"
        os.kill(process.pid, signal.SIGKILL)
        process.communicate(timeout=3)
        assert lock_path.exists(), "Parent loss does not authorize deleting its publication lease"
        assert not list(tmp_path.glob("gg-lock-heartbeat.*"))
    finally:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.wait()


def test_python_and_shell_shared_lock_helpers_use_same_metadata_format(tmp_path):
    lock_path = tmp_path / "shared.lock"
    assert try_create_lock(lock_path, pid=12345, hostname="lock-host", boot_id="boot-1")

    script = textwrap.dedent(
        f"""
        set -euo pipefail
        source "{GG_UTIL}"
        gg_shared_lock_read_metadata "{lock_path}"
        """
    )
    completed = subprocess.run(
        ["bash", "-lc", script],
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
    fields = completed.stdout.strip().split(FIELD_SEPARATOR)
    assert fields[:4] == ["shared-lock-v3", "12345", "lock-host", "boot-1"]
    assert fields[5] != ""
    assert fields[6] != ""
    assert fields[7] != ""

    metadata = read_lock_metadata(lock_path)
    assert metadata["format"] == "shared-lock-v3"
    assert metadata["token"] == fields[8]
    assert metadata["pid"] == 12345
    assert metadata["hostname"] == "lock-host"
    assert metadata["boot_id"] == "boot-1"


def test_shell_shared_lock_try_create_writes_python_readable_metadata(tmp_path):
    lock_path = tmp_path / "created-by-shell.lock"
    script = textwrap.dedent(
        f"""
        set -euo pipefail
        source "{GG_UTIL}"
        gg_shared_lock_try_create "{lock_path}" 4242
        """
    )
    completed = subprocess.run(
        ["bash", "-lc", script],
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
    payload = json.loads(lock_path.read_text(encoding="utf-8"))
    assert payload["format"] == "shared-lock-v3"
    assert payload["token"]
    assert payload["pid"] == 4242
    assert payload["hostname"]
    assert "created_at" in payload


def test_malformed_shared_lock_still_uses_stat_fields_for_stale_recovery(tmp_path):
    lock_path = tmp_path / "uniref90.lock"
    script = textwrap.dedent(
        f"""
        set -euo pipefail
        source "{GG_UTIL}"
        lock_path="{lock_path}"
        python - "$lock_path" <<'PY'
import os
import sys
import time

path = sys.argv[1]
with open(path, "w", encoding="utf-8") as handle:
    handle.write("legacy-lock-format\\n")
old = time.time() - 10
os.utime(path, (old, old))
PY
        summary="$(gg_shared_lock_owner_summary "$lock_path")"
        printf '%s\\n' "$summary"
        gg_shared_lock_reclaim_if_stale "$lock_path" "MMseqs2 UniRef90 taxonomy DB"
        [[ ! -e "$lock_path" ]]
        """
    )
    completed = subprocess.run(
        ["bash", "-lc", script],
        cwd=REPO_ROOT,
        env={**os.environ, "GG_LOCK_STALE_SECONDS": "1"},
        text=True,
        capture_output=True,
    )
    assert completed.returncode == 0, completed.stderr + "\n" + completed.stdout
    assert "pid=unknown" in completed.stdout
    assert "host=unknown" in completed.stdout
    assert "heartbeat_age=" in completed.stdout
    assert "heartbeat_age=unknown" not in completed.stdout
    assert "Recovered stale shared lock" in completed.stderr


def test_shared_semaphore_limits_concurrency_and_releases_slots(tmp_path):
    semaphore_dir = tmp_path / "ncbi_semaphore"
    script = textwrap.dedent(
        f"""
        set -euo pipefail
        source "{GG_UTIL}"
        semaphore_dir="{semaphore_dir}"

        gg_shared_semaphore_acquire "$semaphore_dir" 2 "NCBI test"
        slot1="$GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE"
        idx1="$GG_SHARED_SEMAPHORE_SLOT_INDEX"

        gg_shared_semaphore_acquire "$semaphore_dir" 2 "NCBI test"
        slot2="$GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE"
        idx2="$GG_SHARED_SEMAPHORE_SLOT_INDEX"

        [[ -n "$slot1" ]]
        [[ -n "$slot2" ]]
        [[ "$slot1" != "$slot2" ]]
        [[ "$idx1" != "$idx2" ]]

        if gg_shared_semaphore_acquire "$semaphore_dir" 2 "NCBI test"; then
          echo "expected semaphore acquisition to time out" >&2
          exit 1
        fi

        gg_shared_semaphore_release "$slot1"
        gg_shared_semaphore_release "$slot2"

        gg_shared_semaphore_acquire "$semaphore_dir" 2 "NCBI test"
        slot3="$GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE"
        [[ -n "$slot3" ]]
        gg_shared_semaphore_release "$slot3"
        """
    )
    completed = subprocess.run(
        ["bash", "-lc", script],
        cwd=REPO_ROOT,
        env={
            **os.environ,
            "GG_LOCK_ACQUIRE_TIMEOUT_SECONDS": "1",
            "GG_LOCK_POLL_SECONDS": "1",
        },
        text=True,
        capture_output=True,
    )
    assert completed.returncode == 0, completed.stderr + "\n" + completed.stdout
    assert "timed out waiting for shared semaphore slot" in completed.stderr


def test_shared_semaphore_releases_slot_immediately_on_term(tmp_path):
    semaphore_dir = tmp_path / "ncbi_semaphore_term"
    script = textwrap.dedent(
        f"""
        set -euo pipefail
        source "{GG_UTIL}"
        gg_run_with_shared_semaphore "{semaphore_dir}" 1 "NCBI test" bash -lc "sleep 30"
        """
    )
    completed = subprocess.Popen(
        ["bash", "-c", script],
        cwd=REPO_ROOT,
        env={**os.environ, "GG_LOCK_STALE_SECONDS": "900"},
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        start_new_session=True,
    )
    lock_path = semaphore_dir / "slot.1.lock"
    try:
        for _ in range(50):
            if lock_path.exists():
                break
            time.sleep(0.1)
        assert lock_path.exists()

        os.killpg(completed.pid, signal.SIGTERM)
        completed.wait(timeout=5)

        for _ in range(50):
            if not lock_path.exists():
                break
            time.sleep(0.1)
        assert not lock_path.exists()
    finally:
        if completed.poll() is None:
            os.killpg(completed.pid, signal.SIGKILL)
            completed.wait(timeout=5)


def test_shared_semaphore_releases_slot_when_term_arrives_during_acquire_return(
    tmp_path,
):
    semaphore_dir = tmp_path / "ncbi_semaphore_acquire_term"
    acquired_marker = tmp_path / "acquired.marker"
    script = textwrap.dedent(
        f"""
        set -euo pipefail
        source "{GG_UTIL}"
        eval "$(declare -f gg_shared_semaphore_acquire | sed '1s/gg_shared_semaphore_acquire/gg_shared_semaphore_acquire_original/')"
        gg_shared_semaphore_acquire() {{
          gg_shared_semaphore_acquire_original "$@"
          # Publish the marker after the blocker has forked. A foreground
          # sleep started after killpg can otherwise escape the test's signal
          # and defer Bash's trap until that unrelated 30-second sleep ends.
          sleep 30 &
          acquire_sleep_pid=$!
          : > "{acquired_marker}"
          wait "${{acquire_sleep_pid}}"
        }}
        gg_run_with_shared_semaphore "{semaphore_dir}" 1 "NCBI acquire test" true
        """
    )
    completed = subprocess.Popen(
        ["bash", "-c", script],
        cwd=REPO_ROOT,
        env={**os.environ, "GG_LOCK_STALE_SECONDS": "900"},
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        start_new_session=True,
    )
    lock_path = semaphore_dir / "slot.1.lock"
    try:
        for _ in range(50):
            if acquired_marker.exists():
                break
            time.sleep(0.1)
        assert acquired_marker.exists()
        assert lock_path.exists()

        os.killpg(completed.pid, signal.SIGTERM)
        completed.wait(timeout=5)

        for _ in range(50):
            if not lock_path.exists():
                break
            time.sleep(0.1)
        assert not lock_path.exists()
    finally:
        if completed.poll() is None:
            os.killpg(completed.pid, signal.SIGKILL)
            completed.wait(timeout=5)


def test_shared_semaphore_term_during_heartbeat_owner_lookup(tmp_path):
    script = r'''
set -euo pipefail
source "$1/gg_shared_lock.sh"
eval "$(declare -f gg_shared_lock_owner_index | sed '1s/gg_shared_lock_owner_index/original_owner_index/')"
gg_shared_lock_owner_index() {
  if [[ "${FUNCNAME[1]}" == gg_shared_lock_start_heartbeat ]]; then
    # The slot exists, but startup hasn't spawned the helper or assigned its PID.
    [[ -s "$1" ]] || exit 1
    echo startup
    kill -TERM "$$"
  fi
  original_owner_index "$@"
}
gg_run_with_shared_semaphore "$TMPDIR" 1 test echo unexpected
'''
    result = subprocess.run(
        ["bash", "-c", script, "test", str(SUPPORT_DIR)],
        env={**os.environ, "TMPDIR": str(tmp_path)},
        capture_output=True, text=True, timeout=5,
    )
    assert result.stdout.strip() == "startup", result.stderr
    assert "unbound variable" not in result.stderr
    assert result.returncode == -signal.SIGTERM, result.stderr
    assert not (tmp_path / "slot.1.lock").exists()


@pytest.mark.parametrize("phase", ["before_acquire", "busy_slot", "heartbeat_started", "command", "exit"])
def test_shared_semaphore_cleanup_preserves_previous_slot_and_heartbeat(tmp_path, phase):
    script = r'''
set -euo pipefail
source "$1/gg_shared_lock.sh"
gg_shared_semaphore_acquire "$TMPDIR" 1 previous
gg_shared_lock_start_heartbeat "$GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE"
previous_pid=$GG_SHARED_LOCK_HEARTBEAT_PID
started_pid=""
phase=$2
on_term() {
  kill -0 "$previous_pid" || exit 1
  if [[ -n "$started_pid" ]] && kill -0 "$started_pid" 2>/dev/null; then
    echo "semaphore heartbeat still running" >&2
    exit 1
  fi
  gg_shared_lock_stop_heartbeat "$previous_pid"
  exit 42
}
trap on_term TERM
interrupt_command() {
  [[ "$phase" == command || "$phase" == exit ]] || exit 1
  started_pid=$GG_SHARED_LOCK_HEARTBEAT_PID
  local heartbeat_pid=$previous_pid slot_lock="$TMPDIR/slot.1.lock"
  GG_SHARED_LOCK_HEARTBEAT_PID=$heartbeat_pid
  GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE=$slot_lock
  if [[ "$phase" == exit ]]; then exit 29; fi
  kill -TERM "$$"
}
case "$phase" in
  before_acquire) gg_shared_semaphore_acquire() { kill -TERM "$$"; } ;;
  busy_slot) gg_shared_lock_try_create() { kill -TERM "$$"; } ;;
  heartbeat_started)
    eval "$(declare -f gg_shared_lock_start_heartbeat | sed '1s/gg_shared_lock_start_heartbeat/original_start/')"
    gg_shared_lock_start_heartbeat() {
      original_start "$@" || exit 1
      started_pid=$GG_SHARED_LOCK_HEARTBEAT_PID
      kill -TERM "$$"
    } ;;
esac
gg_run_with_shared_semaphore "$TMPDIR" 2 test interrupt_command
'''
    result = subprocess.run(
        ["bash", "-c", script, "test", str(SUPPORT_DIR), phase],
        env={**os.environ, "TMPDIR": str(tmp_path)},
        capture_output=True, text=True, timeout=5,
    )
    assert result.returncode == (29 if phase == "exit" else 42), result.stderr
    assert "unbound variable" not in result.stderr
    assert (tmp_path / "slot.1.lock").exists()
    assert not (tmp_path / "slot.2.lock").exists()
    assert not list(tmp_path.glob("gg-lock-heartbeat.*"))


def test_waiting_reader_can_finish_without_claiming_or_releasing_writer_lock(tmp_path):
    lock = tmp_path / "projection.lock"
    ready = tmp_path / "cache ready"
    script = f'''
set -euo pipefail
source "{SUPPORT_DIR / 'gg_shared_lock.sh'}"
gg_shared_lock_try_create "{lock}"
trap 'gg_shared_lock_release "{lock}"' EXIT
# Simulate publication during the first polling delay while the writer
# still owns the lock. A waiting reader must not run the writer section.
sleep() {{ touch "{ready}"; }}
status=0
gg_shared_lock_acquire "{lock}" projection --ready test -f "{ready}" || status=$?
[[ "$status" == 3 && -e "{lock}" ]]
'''
    result = subprocess.run(["bash", "-c", script], timeout=10, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert ready.is_file() and not lock.exists()
