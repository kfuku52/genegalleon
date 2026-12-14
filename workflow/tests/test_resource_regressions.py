"""Resource contracts across planning, runtime, and optional telemetry."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'support'))
from resource_metrics import run  # noqa: E402 - support directory is added above


@pytest.mark.parametrize('slots,per_slot,expected', [(32, '1056M', 33), (32, '128M', 4), (3, '1366M', 4)])
def test_gridengine_exact_total_budget(slots, per_slot, expected):
    code = f'''source "{ROOT}/support/gg_util.sh"
qstat() {{ echo 'hard_resource_list: s_vmem={per_slot}'; }}
NSLOTS={slots}
JOB_ID=123
gg_normalize_scheduler_env >/dev/null
echo "$GG_MEM_TOTAL_GB"
'''
    env = {k: v for k, v in os.environ.items() if not k.startswith(('GG_', 'MEM_', 'SLURM_', 'PBS_'))}
    result = subprocess.run(['bash', '-c', code], env=env, text=True, capture_output=True, check=True)
    assert int(result.stdout.strip()) == expected


def test_genome_workers_respect_the_parallel_limit():
    core = (ROOT / 'core/gg_genome_evolution_core.sh').read_text()
    for line in core.splitlines():
        if 'wait_until_jobn_le' in line:
            assert 'GG_TASK_CPUS' not in line
    start = core.index('GG_GENOME_PARALLEL_JOBS=${GG_TASK_CPUS}')
    block = core[start:core.index('iqtree_full_mem_args=', start)]
    result = subprocess.run(['bash', '-c', f'''source "{ROOT}/support/gg_util.sh"
GG_TASK_CPUS=32; GG_MEM_TOOL_GB=28; genome_parallel_jobs=2; genome_parallel_memory_gb_per_job=2
{block}
echo "jobs=${{GG_GENOME_PARALLEL_JOBS}}"
'''], text=True, capture_output=True, check=True)
    assert 'jobs=2' in result.stdout


@pytest.mark.parametrize('profile', [{}, [], {'workflow': 'gg_genome_evolution'}, None])
def test_optional_bad_profile_preserves_command_status(tmp_path, profile):
    path = tmp_path / 'profile.json'
    path.write_text(json.dumps(profile))
    result = subprocess.run([sys.executable, str(ROOT / 'support/resource_metrics.py'),
        '--directory', str(tmp_path / 'metrics'), '--workflow', 'gg_genome_evolution',
        '--runtime-id', 'test', '--server-id', 'test', '--', sys.executable, '-c',
        "print('science-started'); raise SystemExit(7)"],
        env={**os.environ, 'GG_RESOURCE_PROFILE': str(path)}, text=True, capture_output=True)
    assert result.returncode == 7
    assert 'science-started' in result.stdout


@pytest.mark.parametrize('event', ['{}', '[]', '{"stage":"x","kind":"start","at":"bad","cpu":0}'])
def test_bad_event_does_not_fail_successful_command(tmp_path, event):
    command = [sys.executable, '-c', f"import os; open(os.environ['GG_RESOURCE_EVENT_FILE'],'w').write({event!r}+'\\n')"]
    assert run(command, tmp_path, workflow='gg_genome_evolution', input_sha256='a'*64,
               cpus=4, memory_gb=32, runtime_id='test', server_id='test', expected_stages=['x']) == 0
    record = json.loads(next(tmp_path.glob('attempt-*.json')).read_text())
    assert record['learning_eligible'] is False
    assert not list(tmp_path.glob('history/*/*.json'))


@pytest.mark.parametrize("workflow,status,marker,skip,expected", [
    ("gg_gene_evolution", 8, True, False, True),
    ("gg_gene_evolution", 8, False, False, False),
    ("gg_gene_evolution", 8, True, True, False),
    ("gg_gene_evolution", 7, True, False, False),
    ("gg_genome_evolution", 8, True, False, False),
    ("gg_gene_evolution", 0, False, False, True),
])
def test_resource_history_requires_complete_execution(tmp_path, monkeypatch, workflow, status, marker, skip, expected):
    monkeypatch.setenv("GG_JOB_ID", "job.5")
    monkeypatch.setenv("GG_ARRAY_JOB_ID", "batch")
    monkeypatch.setenv("GG_ARRAY_TASK_ID", "5")
    core = (ROOT / "core/gg_gene_evolution_core.sh").read_text()
    completion = core[core.index("  gg_resource_event complete"):core.index("  exit 8")]
    step = 'first\t"quoted"\nnext line'
    skipped_name = '"$2"' if skip else 'other'
    script = f'''set -eu
source "$1/gg_util/07_execution_runtime.sh"
export GG_RESOURCE_OWNER_PID=$BASHPID
(gg_step_start "ignored subshell")
gg_step_start "$2"
gg_step_skip {skipped_name}
{completion if marker else ""}
exit {status}
'''
    result = run(["bash", "-c", script, "metrics", str(ROOT / "support"), step], tmp_path,
                 workflow=workflow, input_sha256="b"*64, cpus=2, memory_gb=4, runtime_id="test",
                 server_id="test-server", expected_stages=[step])
    assert result == status
    path, = tmp_path.glob("attempt-*.json")
    record = json.loads(path.read_text())
    assert record["exit_code"] == status
    assert record["learning_eligible"] is expected
    assert record["execution_accepted"] is (expected or (marker and skip))
    assert (record["job_id"], record["array_job_id"], record["array_task_id"]) == ("job.5", "batch", "5")
    assert path.stem == "attempt-" + record["attempt_id"]
    events = tmp_path / f"events-{record['attempt_id']}.jsonl"
    assert [json.loads(line)["stage"] for line in events.read_text().splitlines()] == [step, step if skip else "other"]
    assert not list(tmp_path.glob("*.trace"))
    saved = list(tmp_path.glob("history/*/cpus-2.json"))
    assert bool(saved) is expected
    if expected:
        assert json.loads(saved[0].read_text()) == record


def test_explicit_stage_end_excludes_postprocessing(tmp_path):
    script = '''set -eu
source "$1/gg_util/07_execution_runtime.sh"
export GG_RESOURCE_OWNER_PID=$BASHPID
gg_resource_event start table
gg_resource_event end table
sleep 0.1
gg_resource_event start queue
gg_resource_event end queue
'''
    assert run(["bash", "-c", script, "metrics", str(ROOT / "support")], tmp_path,
               workflow="gg_progress_summary", input_sha256=None, cpus=1, memory_gb=1,
               runtime_id="test", expected_stages=["table", "queue"]) == 0
    record = json.loads(next(tmp_path.glob("attempt-*.json")).read_text())
    assert record["learning_eligible"]
    stages = record["stage_boundaries"]
    assert [stage["stage"] for stage in stages] == ["table", "queue"]
    assert record["wall_seconds"] - sum(stage["wall_seconds"] for stage in stages) >= 0.09
    lines = next(tmp_path.glob("events-*.jsonl")).read_text().splitlines()
    assert [json.loads(line)["kind"] for line in lines] == ["start", "start"]


@pytest.mark.parametrize("raw", [b"broken", b"\xff\0", b"nan\0start\0x\0missing\0"])
def test_incomplete_shell_trace_is_advisory(tmp_path, raw):
    command = [sys.executable, "-c", f"import os; open(os.environ['GG_RESOURCE_TRACE_FILE'],'wb').write({raw!r})"]
    assert run(command, tmp_path, workflow="gg_gene_evolution", input_sha256="a"*64,
               cpus=1, memory_gb=1, runtime_id="test", expected_stages=["x"]) == 0
    record = json.loads(next(tmp_path.glob("attempt-*.json")).read_text())
    assert not record["learning_eligible"]
    assert not record["stage_boundaries"]
