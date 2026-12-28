"""Resource contracts across planning, runtime, and optional telemetry."""
import json
import os
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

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


BUDGET_CHILD = [sys.executable, '-c', 'import sys; print(*sys.argv[1:]); sys.exit(7)',
                '--cpus', 'child', '--memory-gb', 'nan']


def _monitor_cli(tmp_path, flags, defaults, command=BUDGET_CHILD):
    env = {key: value for key, value in os.environ.items() if not key.startswith('GG_')}
    return subprocess.run([sys.executable, str(ROOT / 'support/resource_metrics.py'),
                           '--directory', str(tmp_path / 'metrics'), '--runtime-id', 'test',
                           '--server-id', 'test', *flags, '--', *command],
                          env={**env, **defaults}, text=True, capture_output=True)


@pytest.mark.parametrize('source', ['cli', 'env'])
@pytest.mark.parametrize('option,value', [
    ('--cpus', '0'), ('--cpus', '-1'), ('--cpus', '1.5'), ('--cpus', 'bad'),
    pytest.param('--cpus', str(10**510), id='huge-cpus'),
    ('--memory-gb', '0'), ('--memory-gb', '-0.5'), ('--memory-gb', 'bad'),
    ('--memory-gb', 'nan'), ('--memory-gb', 'inf'), ('--memory-gb', '1e400'),
])
def test_invalid_monitor_budget_fails_before_execution(tmp_path, source, option, value):
    variable = {'--cpus': 'GG_TASK_CPUS', '--memory-gb': 'GG_MEM_TOTAL_GB'}[option]
    flags = [option, value] if source == 'cli' else []
    defaults = {variable: value} if source == 'env' else {}
    result = _monitor_cli(tmp_path, flags, defaults)
    assert result.returncode == 2, result.stderr
    assert option in result.stderr.partition('error:')[2]
    assert 'Traceback' not in result.stderr
    assert result.stdout == ''
    assert not (tmp_path / 'metrics').exists()


@pytest.mark.parametrize('cpus,memory_gb', [
    (0, 1), (-1, 1), (1.5, 1), (True, 1), ('2', 1), (float('inf'), 1),
    pytest.param(10**510, 1, id='huge-cpus'),
    (1, 0), (1, -0.5), (1, True), (1, '2'), (1, float('nan')), (1, float('inf')),
    pytest.param(1, 10**510, id='huge-memory'),
])
def test_run_rejects_invalid_budget_before_execution(tmp_path, capfd, cpus, memory_gb):
    directory = tmp_path / 'metrics'
    with pytest.raises(ValueError):
        run(BUDGET_CHILD, directory, workflow='test', input_sha256=None,
            cpus=cpus, memory_gb=memory_gb, runtime_id='test')
    assert capfd.readouterr().out == ''
    assert not directory.exists()


def test_run_avoids_overflow_in_cpu_efficiency(tmp_path):
    cpus = int(sys.float_info.max)
    with patch('resource_metrics.time') as clock:
        clock.time.return_value = 1000.0
        clock.monotonic.side_effect = [0.0, 2.0]
        status = run(BUDGET_CHILD, tmp_path, workflow='test', input_sha256=None,
                     cpus=cpus, memory_gb=0.5, runtime_id='test')
    assert status == 7
    record = json.loads(next(tmp_path.glob('attempt-*.json')).read_text())
    assert record['cpu_seconds'] > 0
    assert record['cpu_efficiency'] * cpus == pytest.approx(record['cpu_seconds'] / 2)


@pytest.mark.parametrize('flags,defaults,cpus,memory_gb', [
    ([], {}, 1, 1.0),
    ([], {'GG_TASK_CPUS': '3', 'GG_MEM_TOTAL_GB': '0.5'}, 3, 0.5),
    (['--cpus', '2', '--memory-gb', '1.25'], {'GG_TASK_CPUS': 'bad', 'GG_MEM_TOTAL_GB': 'bad'}, 2, 1.25),
    (['--cpus', '4'], {'GG_TASK_CPUS': 'bad', 'GG_MEM_TOTAL_GB': '2.5'}, 4, 2.5),
])
def test_valid_monitor_budget_preserves_child_arguments_and_status(tmp_path, flags, defaults, cpus, memory_gb):
    result = _monitor_cli(tmp_path, flags, defaults)
    assert result.returncode == 7, result.stderr
    assert result.stdout == '--cpus child --memory-gb nan\n'
    directory = tmp_path / 'metrics'
    attempt, = directory.glob('attempt-*.json')
    record = json.loads(attempt.read_text())
    assert (record['cpus'], record['memory_gb'], record['exit_code']) == (cpus, memory_gb, 7)
    assert not list(directory.glob('*.tmp'))


# JSON decoder recursion limits vary with Python version and stack size.
DEEP_JSON = pytest.param('[' * 200_000 + ']' * 200_000, id='deeply-nested')


@pytest.mark.parametrize('profile', ['{}', '[]', '{"workflow":"gg_genome_evolution"}', 'null', DEEP_JSON])
@pytest.mark.parametrize('explicit', [False, True])
def test_bad_profile_is_fatal_only_when_explicit(tmp_path, profile, explicit):
    path = tmp_path / 'profile.json'
    path.write_text(profile)
    profile_args = ['--profile', str(path)] if explicit else []
    result = subprocess.run([sys.executable, str(ROOT / 'support/resource_metrics.py'),
        '--directory', str(tmp_path / 'metrics'), '--workflow', 'gg_genome_evolution',
        '--runtime-id', 'test', '--server-id', 'test', *profile_args, '--', sys.executable, '-c',
        "print('science-started'); raise SystemExit(7)"],
        env={**os.environ, 'GG_RESOURCE_PROFILE': str(path)}, text=True, capture_output=True)
    attempts = list((tmp_path / 'metrics').glob('attempt-*.json'))
    if explicit:
        assert result.returncode != 0
        assert 'science-started' not in result.stdout
        assert not attempts
        return
    assert result.returncode == 7
    assert 'science-started' in result.stdout
    attempt, = attempts
    record = json.loads(attempt.read_text())
    assert record['exit_code'] == 7
    assert record['input_sha256'] is None
    assert not record['learning_eligible']


@pytest.mark.parametrize('event', [
    '{}', '[]', '{"stage":"x","kind":"start","at":"bad","cpu":0}',
    '{"stage":"x","kind":[],"at":1,"cpu":0}',
    '{"stage":"x","kind":{},"at":1,"cpu":0}',
    pytest.param(json.dumps(dict(stage='x', kind='start', at=10**510, cpu=0)), id='huge-at'),
    pytest.param(json.dumps(dict(stage='x', kind='start', at=1, cpu=10**510)), id='huge-cpu'),
    DEEP_JSON,
])
@pytest.mark.parametrize('status', [0, 7])
def test_bad_event_discards_batch_and_preserves_status(tmp_path, event, status):
    batch = tmp_path / 'batch.jsonl'
    batch.write_text('{"stage":"x","kind":"start","at":1,"cpu":0}\n'
                     '{"stage":"other","kind":"skip","at":2,"cpu":0}\n'
                     f'{event}\n')
    command = [sys.executable, '-c', "import os, sys; os.rename(sys.argv[1], os.environ['GG_RESOURCE_EVENT_FILE']); "
               f"sys.exit({status})", str(batch)]
    assert run(command, tmp_path, workflow='gg_genome_evolution', input_sha256='a'*64,
               cpus=4, memory_gb=32, runtime_id='test', server_id='test', expected_stages=['x']) == status
    attempt, = tmp_path.glob('attempt-*.json')
    record = json.loads(attempt.read_text())
    assert record['exit_code'] == status
    assert record['execution_accepted'] is (status == 0)
    assert record['stage_boundaries'] == []
    assert record['skipped_stages'] == []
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


SHELL_TIMES = "0m0.001s 0m0.002s\n0m0.003s 0m0.004s\n"
INFINITE_TIMES = SHELL_TIMES.replace("0m0.001s", "0m" + "9" * 400 + ".000s")


def _monitor_shell_trace(tmp_path, status, **timings):
    profile = tmp_path / "profile.json"
    profile.write_text(json.dumps(dict(workflow="gg_gene_evolution", input_sha256="a" * 64, stages=["x"])))
    rows = [("start", "x"), ("end", "x"), ("skip", "other"), ("complete", "gg_gene_evolution")]
    trace = [(kind, name, timings.get(kind, SHELL_TIMES)) for kind, name in rows]
    child = r'''
import json, os, sys, time
with open(os.environ["GG_RESOURCE_TRACE_FILE"], "w") as stream:
    for kind, name, times in json.loads(sys.argv[1]):
        stream.write("\0".join([str(time.time()), kind, name, times, ""]))
print("child-output")
sys.exit(int(sys.argv[2]))
'''
    result = _monitor_cli(tmp_path, ["--profile", str(profile)], {},
                          [sys.executable, "-c", child, json.dumps(trace), str(status)])
    assert result.returncode == status, result.stderr
    assert result.stdout == "child-output\n"
    assert "Traceback" not in result.stderr
    directory = tmp_path / "metrics"
    attempt, = directory.glob("attempt-*.json")
    record = json.loads(attempt.read_text())
    assert record["exit_code"] == status
    assert not list(directory.rglob("*.tmp"))
    assert not list(directory.glob("*.trace"))
    return record


@pytest.mark.parametrize("status", [0, 7, 8])
@pytest.mark.parametrize("kind,times", [
    pytest.param("start", "-" + SHELL_TIMES, id="signed-start"),
    pytest.param("end", INFINITE_TIMES, id="infinite-end"),
    pytest.param("end", f"0m{10**308}.000s " * 4, id="overflowing-sum"),
    pytest.param("skip", INFINITE_TIMES, id="infinite-skip-after-start"),
    pytest.param("skip", SHELL_TIMES.replace(" ", ""), id="joined-fields"),
    pytest.param("complete", INFINITE_TIMES, id="infinite-completion"),
    pytest.param("complete", SHELL_TIMES + "0m0.000s", id="extra-field"),
    pytest.param("complete", SHELL_TIMES + "junk", id="trailing-junk"),
])
def test_bad_shell_times_discard_batch_and_preserve_status(tmp_path, status, kind, times):
    record = _monitor_shell_trace(tmp_path, status, **{kind: times})
    assert record["execution_accepted"] is (status == 0)
    assert record["learning_eligible"] is False
    assert record["stage_boundaries"] == []
    assert record["skipped_stages"] == []
    directory = tmp_path / "metrics"
    assert not list(directory.glob("events-*.jsonl"))
    assert not (directory / "history").exists()


def test_valid_shell_times_preserve_explicit_end_and_completion(tmp_path):
    later = "1m0.010s 0m0.020s\n0m0.030s 0m0.040s\n"
    record = _monitor_shell_trace(tmp_path, 8, end=later, skip=later, complete=later)
    assert record["execution_accepted"] is True
    assert record["learning_eligible"] is True
    assert record["skipped_stages"] == ["other"]
    boundary, = record["stage_boundaries"]
    assert boundary["stage"] == "x"
    assert boundary["cpu_seconds_reaped"] == pytest.approx(60.09)
    directory = tmp_path / "metrics"
    events = directory / f"events-{record['attempt_id']}.jsonl"
    rows = [json.loads(line) for line in events.read_text().splitlines()]
    assert [row["kind"] for row in rows] == ["start", "skip"]
    assert [row["cpu"] for row in rows] == pytest.approx([0.01, 60.1])
    saved, = directory.glob("history/*/cpus-1.json")
    assert json.loads(saved.read_text()) == record
