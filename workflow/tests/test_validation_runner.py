import errno
import json
import os
import shutil
import signal
import subprocess
import sys
from pathlib import Path
from unittest.mock import MagicMock, call

import prepare_test_wheels
import pytest
import run_checks
import subprocess_helpers

REPO_ROOT = Path(__file__).resolve().parents[2]


def _run_validation_cli(tmp_path, *args, **overrides):
    # Only commands installed by the test can be found, even on a host with R.
    env = os.environ.copy()
    env.pop("GG_PYTEST_WORKERS", None)
    return subprocess.run(
        [sys.executable, run_checks.__file__, *args], cwd=tmp_path,
        env=env | {"PATH": str(tmp_path)} | overrides,
        capture_output=True, text=True, check=False,
    )


@pytest.mark.parametrize("workers", ["0", "-1", "1_0", "²", pytest.param("9" * 641, id="over-int-limit")])
@pytest.mark.parametrize("source", ["cli", "environment"])
def test_invalid_workers_fail_before_listing_or_running_commands(tmp_path, workers, source):
    args = ["--workers", workers] if source == "cli" else []
    env = {"GG_PYTEST_WORKERS": workers} if source == "environment" else {}
    for action in (["fast", "--list"], ["r"]):
        result = _run_validation_cli(tmp_path, *action, *args, PYTHONINTMAXSTRDIGITS="640", **env)
        assert result.returncode == 2, result.stderr
        assert result.stdout == ""
        assert "usage:" in result.stderr
        assert "--workers must be a positive integer or auto" in result.stderr
        assert "Traceback" not in result.stderr


@pytest.mark.parametrize("env, args, expected", [
    ({}, [], "2"),
    ({"GG_PYTEST_WORKERS": ""}, [], "2"),
    ({"GG_PYTEST_WORKERS": "03"}, [], "03"),
    ({"GG_PYTEST_WORKERS": "auto"}, [], "auto"),
    ({"GG_PYTEST_WORKERS": "²"}, ["--workers", "4"], "4"),
    ({"GG_PYTEST_WORKERS": "0"}, ["--workers", "auto"], "auto"),
])
def test_worker_defaults_and_explicit_override(tmp_path, env, args, expected):
    result = _run_validation_cli(tmp_path, "fast", "--list", *args, **env)
    assert result.returncode == 0, result.stderr
    command, = json.loads(result.stdout)
    assert command[command.index("-n") + 1] == expected


@pytest.mark.parametrize("suite", ["runtime", "full"])
def test_list_previews_r_checks_even_with_collect_only(tmp_path, suite):
    result = _run_validation_cli(tmp_path, suite, "--list", "--collect-only")
    assert result.returncode == 0, result.stderr
    python, *remaining = json.loads(result.stdout)
    assert "--gg-strict-runtime" in python
    assert python[-1] == "--collect-only"
    assert remaining == run_checks.load_manifest()["r_commands"]


@pytest.mark.parametrize("error", [errno.ENOENT, errno.EACCES])
def test_rscript_launch_error_stops_validation(tmp_path, error):
    if error == errno.EACCES:
        script = tmp_path / "Rscript"
        script.write_text("#!/bin/sh\nexit 0\n")
        script.chmod(0o644)
    result = _run_validation_cli(tmp_path, "r")
    assert result.returncode == 1
    assert result.stdout.count("[validation]") == 1
    assert "Rscript" in result.stderr
    assert os.strerror(error) in result.stderr
    assert "Traceback" not in result.stderr


def test_child_failure_preserves_status_and_stops_validation(tmp_path):
    script = tmp_path / "Rscript"
    script.write_text("#!/bin/sh\necho 'child failed' >&2\nexit 37\n")
    script.chmod(0o755)
    result = _run_validation_cli(tmp_path, "r")
    assert result.returncode == 37
    assert result.stdout.count("[validation]") == 1
    assert result.stderr == "child failed\n"


def test_focused_validation_keeps_explicit_file_and_pytest_arguments():
    target = "workflow/tests/test_shared_namespace_lock.py"
    result = subprocess.run(
        [sys.executable, str(Path(run_checks.__file__)), "fast", "--list",
         "--workers", "3", "--", target, "-k", "release and not timeout", "-x"],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stderr
    commands = json.loads(result.stdout)
    assert len(commands) == 1
    assert commands[0][-4:] == [target, "-k", "release and not timeout", "-x"]
    assert "workflow/tests" not in commands[0]
    assert commands[0][commands[0].index("-n") + 1] == "3"


@pytest.mark.parametrize("suite", ["static", "fast"])
@pytest.mark.parametrize("shard", [None, "1/1"])
def test_validation_loads_suite_options_without_an_explicit_test_path(tmp_path, suite, shard):
    # Exercise real testpaths/conftest discovery without importing the entire
    # scientific suite a second time inside this test.
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    for name in ("conftest.py", "validation_manifest.json", "run_checks.py"):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / name, test_dir / name)
    shutil.copyfile(REPO_ROOT / "pyproject.toml", tmp_path / "pyproject.toml")
    for lane in ("static", "fast"):
        (test_dir / f"test_sentinel_{lane}.py").write_text("def test_sentinel(): pass\n")
    command = [sys.executable, str(test_dir / "run_checks.py"), suite, "--collect-only", "-p", "no:cacheprovider"]
    if shard:
        command += ["--gg-shard", shard]
    result = subprocess.run(
        command,
        cwd=tmp_path, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for lane in ("static", "fast"):
        assert (f"workflow/tests/test_sentinel_{lane}.py::" in result.stdout) == (suite == lane)
    assert "1 test collected" in result.stdout


@pytest.mark.parametrize("suite", ["fast", "smoke"])
@pytest.mark.parametrize("option", ["--ignore", "--ignore-glob"])
def test_suite_selection_honors_pytest_ignore_options(tmp_path, suite, option):
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    for name in ("conftest.py", "validation_manifest.json"):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / name, test_dir / name)
    if suite == "smoke":
        keep_name = "test_busco_hmmsearch_wrapper.py"
        keep_test = "test_hmmsearch_wrapper_creates_modified_fas_symlink_when_missing"
        ignore_name = "test_gg_input_generation_end_to_end.py"
    else:
        keep_name, keep_test, ignore_name = "test_keep.py", "test_keep", "test_ignore.py"
    (test_dir / keep_name).write_text(f"def {keep_test}(): pass\n")
    # An ignored module must not even be imported during collection.
    (test_dir / ignore_name).write_text('raise RuntimeError("ignored module was imported")\n')
    ignored = str(test_dir / ignore_name) if option == "--ignore" else f"*{ignore_name}"
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "--collect-only", f"--gg-suite={suite}",
         option, ignored, "-c", str(REPO_ROOT / "pyproject.toml"),
         "--rootdir", str(tmp_path), "--confcutdir", str(tmp_path), str(test_dir)],
        cwd=tmp_path, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert keep_test in result.stdout
    assert "1 test collected" in result.stdout


@pytest.mark.parametrize("suite, expected_count", [("fast", 4), ("runtime", 11)])
@pytest.mark.parametrize("explicit", [False, True], ids=["directory", "files"])
def test_promoter_unit_and_tool_checks_are_collected_in_separate_lanes(tmp_path, suite, expected_count, explicit):
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    files = ("test_get_promoter_fasta.py", "test_get_promoter_fasta_runtime.py")
    for name in ("conftest.py", "validation_manifest.json", *files):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / name, test_dir / name)
    targets = [test_dir / name for name in files] if explicit else [test_dir]
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "--collect-only", f"--gg-suite={suite}",
         "-c", str(REPO_ROOT / "pyproject.toml"), "--rootdir", str(tmp_path),
         "--confcutdir", str(tmp_path), *targets],
        cwd=tmp_path, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert ("test_normalize_ncpu_clamps_non_positive_values" in result.stdout) == (suite == "fast")
    assert ("test_promoter_cli_preserves_chromosome_identifiers" in result.stdout) == (suite == "runtime")
    for name in ("test_batched_promoters_match_legacy_bytes_and_use_custom_seqkit_once",
                 "test_batched_promoters_reject_source_replacement_before_accepting_output"):
        assert (name in result.stdout) == (suite == "runtime")
    assert sum("::" in line for line in result.stdout.splitlines()) == expected_count, result.stdout


def test_fast_deselects_explicit_runtime_node():
    node = "workflow/tests/test_get_promoter_fasta_runtime.py::test_promoter_cli_preserves_chromosome_identifiers"
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "--collect-only", "--gg-suite=fast", "-p", "no:cacheprovider", node],
        cwd=REPO_ROOT, capture_output=True, text=True, check=False,
    )
    assert result.returncode == pytest.ExitCode.NO_TESTS_COLLECTED, result.stdout + result.stderr


@pytest.mark.parametrize("suite", ["fast", "runtime"])
def test_ortholog_r_rendering_is_collected_once_in_runtime(tmp_path, suite):
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    for name in ("conftest.py", "validation_manifest.json", "test_query_gene_orthologs.py",
                 "test_query_gene_orthologs_runtime.py"):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / name, test_dir / name)
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "--collect-only", f"--gg-suite={suite}",
         "-c", str(REPO_ROOT / "pyproject.toml"), "--rootdir", str(tmp_path),
         "--confcutdir", str(tmp_path), str(test_dir)],
        cwd=tmp_path, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    rendering = [line for line in result.stdout.splitlines() if any(name in line for name in (
        "::test_strict_ortholog_copy_numbers_fit_between_evidence_bands",
        "::test_duplication_bars_follow_displayed_gene_membership[",
    ))]
    assert len(rendering) == (7 if suite == "runtime" else 0), result.stdout
    assert all("test_query_gene_orthologs_runtime.py::" in line for line in rendering)
    assert ("::test_invalid_duplication_cutoff_fails_before_reading_inputs[" in result.stdout) == (suite == "fast")


@pytest.mark.parametrize('suite', ['fast', 'runtime'])
def test_rescue_admission_real_tool_fixtures_are_only_in_runtime(tmp_path, suite):
    test_dir = tmp_path / 'workflow/tests'
    test_dir.mkdir(parents=True)
    for name in ('conftest.py', 'validation_manifest.json'):
        shutil.copyfile(REPO_ROOT / 'workflow/tests' / name, test_dir / name)
    for name, sentinel in (('test_rescue_admission_replay.py', 'requires_native_tool_identity'),
                           ('test_rescue_model_store_patch.py', 'pure_store_update')):
        (test_dir / name).write_text(f'def test_{sentinel}(): pass\n')
    result = subprocess.run([sys.executable, '-m', 'pytest', '-q', '--collect-only', f'--gg-suite={suite}',
                             '-c', str(REPO_ROOT / 'pyproject.toml'), '--rootdir', str(tmp_path),
                             '--confcutdir', str(tmp_path), str(test_dir)],
                            cwd=tmp_path, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    assert ('::test_requires_native_tool_identity' in result.stdout) == (suite == 'runtime')
    assert ('::test_pure_store_update' in result.stdout) == (suite == 'fast')


def test_dev_forwards_focused_arguments_through_the_container(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake_docker = bin_dir / "docker"
    fake_docker.write_text('#!/bin/bash\nif [[ "$1" == run ]]; then printf "%s\\n" "$@"; '
                           'elif [[ "$1" == image ]]; then printf "sha256:%064d\\n" 0; fi\n')
    fake_docker.chmod(0o755)
    env = os.environ | {
        "PATH": f"{bin_dir}:/usr/bin:/bin", "GG_TEST_RUNTIME": "docker",
        "GG_CONTAINER_DOCKER_IMAGE": "local/genegalleon:test", "GG_RUNTIME_FRESHNESS": "off",
    }
    extra = ["workflow/tests/test_shared_namespace_lock.py", "-k", "release and not timeout", "-x"]
    result = subprocess.run(["bash", str(REPO_ROOT / "dev"), "check", "fast", *extra],
                            env=env, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    arguments = result.stdout.splitlines()
    assert arguments[-len(extra):] == extra
    assert str(REPO_ROOT / "workflow/tests/run_checks.py") in arguments
    assert "PYTHONDONTWRITEBYTECODE=1" in arguments


def test_full_runtime_and_r_checks_include_every_r_test():
    manifest = run_checks.load_manifest()
    declared = manifest["r_commands"]
    r_files = {str(path.relative_to(REPO_ROOT)) for path in (REPO_ROOT / "workflow/tests").glob("test_*.R")}
    assert {command[1] for command in declared if command[0] == "Rscript"} == r_files
    assert ["bash", "workflow/tests/check_treevis_package.sh"] in declared
    for suite in ("full", "runtime", "r"):
        commands = run_checks.commands_for(suite, "2", [])
        assert all(command in commands for command in declared)
    assert "test_fractionation_bias_integration.py" in manifest["runtime_python_files"]
    assert manifest["environment"]["KFFRACTBIAS_RUN_INTEGRATION"] == "1"


def test_split_runtime_commands_preserve_the_complete_validation_contract():
    complete = run_checks.commands_for("runtime", "2", [])
    python = run_checks.commands_for("runtime-python", "2", [])
    extra = run_checks.commands_for("runtime-extra", "2", [])
    r = run_checks.commands_for("r", "2", [])
    assert extra == [[sys.executable, "-m", "pytest", "-q", "--gg-strict-runtime",
                      *run_checks.load_manifest()["runtime_extra_python"]]]
    worker_index = python[0].index("-n")
    assert python[0][worker_index:worker_index + 4] == ["-n", "2", "--dist", "load"]
    extra_parallel = extra[0][:5] + ["-n", "2", "--dist", "load"] + extra[0][5:]
    assert python + [extra_parallel] + r == complete
    assert run_checks.commands_for("runtime", "4", [])[1] == extra_parallel
    assert run_checks.commands_for("runtime", "1", [])[1] == extra[0]
    serial_python = python[0][:worker_index] + python[0][worker_index + 4:]
    assert [serial_python] + extra + r == run_checks.commands_for("runtime", None, [])
    assert run_checks.commands_for("runtime-python", "2", ["--gg-shard", "3/8"])[0] == (
        python[0] + ["--gg-shard", "3/8"]
    )


@pytest.fixture
def runtime_targets(tmp_path):
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    for filename in ("conftest.py", "validation_manifest.json"):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / filename, test_dir / filename)
    shutil.copyfile(REPO_ROOT / "pyproject.toml", tmp_path / "pyproject.toml")
    main = "workflow/tests/test_iqtree_ml_outputs.py"
    extra_file, extra_node = run_checks.load_manifest()["runtime_extra_python"]
    extra_path, function = extra_node.split("::")
    (tmp_path / main).write_text("def test_main(): pass\n")
    (tmp_path / extra_file).write_text("def test_hgt(): pass\n")
    (tmp_path / extra_path).write_text(
        f"import pytest\n@pytest.mark.parametrize('x', [1, 2])\ndef {function}(x): pass\n"
        "def test_other(): pass\n"
    )
    unrelated = "workflow/tests/test_unrelated.py"
    (tmp_path / unrelated).write_text("def test_unrelated(): pass\n")
    return main, extra_file, extra_node, unrelated


@pytest.mark.parametrize("focused", [False, True])
def test_filtered_runtime_collects_only_declared_python_cases_once(tmp_path, runtime_targets, focused):
    main, extra_file, extra_node, unrelated = runtime_targets
    extra_path = extra_node.partition("::")[0]
    args = ["--collect-only"]
    if focused:
        args += [main + "::test_main"]
    else:
        args += [main, extra_file, extra_path, unrelated]
    command, *remaining = run_checks.commands_for("runtime", None, args)
    assert remaining == run_checks.commands_for("r", None, [])
    assert "--gg-strict-runtime" in command
    parallel = run_checks.commands_for("runtime", "4", args)[0]
    assert parallel[parallel.index("-n"):parallel.index("--dist") + 2] == ["-n", "4", "--dist", "loadfile"]
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    expected = [main + "::test_main"]
    if not focused:
        expected.extend([extra_file + "::test_hgt", extra_node + "[1]", extra_node + "[2]"])
    assert sorted(line for line in result.stdout.splitlines() if "::" in line) == sorted(expected)


def _check_runtime_extra_collection(tmp_path, args, expected):
    extra = [*args, "--collect-only"]
    command, = run_checks.commands_for("runtime-extra", "4", extra)
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True, check=False)
    code = pytest.ExitCode.OK if expected else pytest.ExitCode.NO_TESTS_COLLECTED
    assert result.returncode == code, result.stdout + result.stderr
    assert sorted(line for line in result.stdout.splitlines() if "::" in line) == sorted(expected)
    assert command == [sys.executable, "-m", "pytest", "-q", "--gg-suite=runtime-extra", "--gg-strict-runtime", *extra]


def test_runtime_extra_limits_explicit_files_to_manifest_cases(tmp_path, runtime_targets):
    main, extra_file, extra_node, unrelated = runtime_targets
    extra_path = extra_node.partition("::")[0]
    _check_runtime_extra_collection(tmp_path, [extra_file], [extra_file + "::test_hgt"])
    _check_runtime_extra_collection(tmp_path, [main, extra_path, unrelated], [extra_node + "[1]", extra_node + "[2]"])


def test_runtime_extra_respects_explicit_parameterized_nodes(tmp_path, runtime_targets):
    _, _, extra_node, _ = runtime_targets
    _check_runtime_extra_collection(tmp_path, [extra_node], [extra_node + "[1]", extra_node + "[2]"])
    _check_runtime_extra_collection(tmp_path, [extra_node + "[2]"], [extra_node + "[2]"])
    _check_runtime_extra_collection(tmp_path, ["--durations=25", extra_node + "[2]"], [extra_node + "[2]"])


def test_runtime_extra_deselects_unrelated_nodes(tmp_path, runtime_targets):
    main, _, extra_node, unrelated = runtime_targets
    other = extra_node.partition("::")[0] + "::test_other"
    _check_runtime_extra_collection(tmp_path, [main + "::test_main", other, unrelated + "::test_unrelated"], [])


def test_runtime_extra_flags_only_select_manifest_cases(tmp_path, runtime_targets):
    main, extra_file, extra_node, unrelated = runtime_targets
    for path in (main, unrelated):
        (tmp_path / path).write_text('raise RuntimeError("wrong lane imported")\n')
    cases = [extra_node + "[1]", extra_node + "[2]"]
    _check_runtime_extra_collection(tmp_path, [], [extra_file + "::test_hgt", *cases])
    _check_runtime_extra_collection(tmp_path, ["-k", "test_hgt"], [extra_file + "::test_hgt"])
    (tmp_path / extra_file).write_text('raise RuntimeError("ignored module imported")\n')
    _check_runtime_extra_collection(tmp_path, ["--ignore", extra_file], cases)


@pytest.mark.parametrize("args", [
    [],
    ["--durations=25", "--durations-min=0.5"],
    ["--durations", "25", "--durations-min", "0.5"],
])
@pytest.mark.parametrize("missing", ["file", "node"])
def test_runtime_extra_requires_every_manifest_target(tmp_path, runtime_targets, args, missing):
    _, extra_file, extra_node, _ = runtime_targets
    if missing == "file":
        (tmp_path / extra_file).unlink()
        expected = extra_file
    else:
        extra_path, expected = extra_node.split("::")
        (tmp_path / extra_path).write_text("def test_other(): pass\n")
    command, = run_checks.commands_for("runtime-extra", None, args)
    assert command == [sys.executable, "-m", "pytest", "-q", "--gg-strict-runtime", extra_file, extra_node, *args]
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True, check=False)
    assert result.returncode == pytest.ExitCode.USAGE_ERROR, result.stdout + result.stderr
    assert expected in result.stderr


def test_shards_partition_the_selected_lane_without_missing_or_repeating_cases(tmp_path):
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    for name in ("conftest.py", "validation_manifest.json"):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / name, test_dir / name)
    (test_dir / "test_gift_retrieval.py").write_text(
        'import pytest\n@pytest.mark.parametrize("case", range(64))\ndef test_case(case): pass\n'
    )
    (test_dir / "test_other.py").write_text('raise RuntimeError("wrong lane imported")\n')
    command = [sys.executable, "-m", "pytest", "-q", "--collect-only", "--gg-suite=runtime",
               "-c", str(REPO_ROOT / "pyproject.toml"), "--rootdir", str(tmp_path),
               "--confcutdir", str(tmp_path), str(test_dir)]

    def collect(extra):
        result = subprocess.run(command + extra, cwd=tmp_path, capture_output=True, text=True, check=False)
        assert result.returncode == 0, result.stdout + result.stderr
        return {line for line in result.stdout.splitlines() if "::test_case[" in line}

    complete = collect([])
    partitions = [collect(["--gg-shard", f"{index}/4"]) for index in range(1, 5)]
    assert len(complete) == 64
    assert set.union(*partitions) == complete
    assert sum(map(len, partitions)) == len(complete)
    assert collect(["--gg-shard", "2/4"]) == partitions[1]


@pytest.mark.parametrize("shard", ["3/8", ""])
def test_validation_runner_forwards_explicit_shard_to_pytest(shard):
    result = subprocess.run(
        [sys.executable, run_checks.__file__, "fast", "--list", "--gg-shard", shard],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stderr
    command, = json.loads(result.stdout)
    assert f"--gg-shard={shard}" in command


@pytest.mark.parametrize("shard", ["", "0/8", "9/8", "1/0", "bad"])
def test_invalid_shard_cannot_silently_run_partial_validation(tmp_path, shard):
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    for name in ("conftest.py", "validation_manifest.json"):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / name, test_dir / name)
    (test_dir / "test_sentinel.py").write_text("def test_sentinel(): pass\n")
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", f"--gg-shard={shard}",
         "-c", str(REPO_ROOT / "pyproject.toml"), "--rootdir", str(tmp_path),
         "--confcutdir", str(tmp_path), str(test_dir)],
        cwd=tmp_path, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 4
    assert "--gg-shard must be INDEX/COUNT" in result.stderr


@pytest.mark.parametrize("workers", [None, "2"])
@pytest.mark.parametrize("behavior", ["skip", "skip_collection", "check_environment", "failure"])
def test_strict_runtime_reports_outcomes_and_enables_required_integrations(tmp_path, workers, behavior):
    test_dir = tmp_path / "workflow/tests"
    test_dir.mkdir(parents=True)
    for name in ("conftest.py", "validation_manifest.json"):
        shutil.copyfile(REPO_ROOT / "workflow/tests" / name, test_dir / name)
    body = {
        "skip": 'import pytest\ndef test_runtime(): pytest.skip("missing required executable")\n',
        "skip_collection": 'import pytest\npytest.skip("missing dependency", allow_module_level=True)\n',
        "failure": 'def test_runtime(): assert False\n',
        "check_environment": 'import os\ndef test_runtime(): assert os.environ["KFFRACTBIAS_RUN_INTEGRATION"] == "1"; assert os.environ["GG_TEST_CSUBST_3DI"] == "1"\n',
    }[behavior]
    (test_dir / "test_required.py").write_text(body)
    env = os.environ.copy()
    env.pop("KFFRACTBIAS_RUN_INTEGRATION", None)
    env.pop("GG_TEST_CSUBST_3DI", None)
    command = [sys.executable, "-m", "pytest", "-q", "--gg-strict-runtime",
               "-c", str(REPO_ROOT / "pyproject.toml"), "--rootdir", str(tmp_path),
               "--confcutdir", str(tmp_path), str(test_dir)]
    if workers:
        command += ["-n", workers]
    result = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True, text=True, check=False)
    if behavior == "check_environment":
        assert result.returncode == 0, result.stdout + result.stderr
    elif behavior == "failure":
        assert result.returncode == 1, result.stdout + result.stderr
        line = "[validation] test failed (call) workflow/tests/test_required.py::test_runtime"
        assert result.stdout.splitlines().count(line) == 1
        assert result.stdout.index(line) < result.stdout.index("short test summary info")
    else:
        assert result.returncode != 0
        assert "Required runtime checks were skipped" in result.stdout


def test_workflow_command_timeout_signals_group_and_keeps_original_diagnostics(tmp_path, monkeypatch):
    command = ["bash", "fixture.sh"]
    timeout = subprocess.TimeoutExpired(command, 90, output=b"running\n", stderr=b"diagnostic\n")
    child = MagicMock()
    child.pid = 12345
    child.__enter__.return_value = child
    child.communicate.side_effect = [timeout, subprocess.TimeoutExpired(command, 2)]
    popen = MagicMock(return_value=child)
    killpg = MagicMock()
    monkeypatch.setattr(subprocess_helpers.subprocess, "Popen", popen)
    monkeypatch.setattr(subprocess_helpers.os, "killpg", killpg)

    with pytest.raises(subprocess.TimeoutExpired) as failure:
        subprocess_helpers.run_workflow_command(command, cwd=tmp_path, env={}, timeout=90)

    assert failure.value is timeout
    assert popen.call_args.kwargs["start_new_session"] is True
    assert child.communicate.call_args_list == [call(timeout=90), call(timeout=2)]
    assert killpg.call_args_list == [call(child.pid, signal.SIGTERM), call(child.pid, signal.SIGKILL)]


def test_wheel_inputs_resolve_only_the_temporary_build_and_install_offline(tmp_path):
    requirements = REPO_ROOT / "workflow/tests/requirements.txt"
    before = requirements.read_bytes()
    source = "b" * 40
    nwkit_source = "c" * 40
    cdskit_source = "d" * 40
    locuskit_source = "e" * 40
    prepare_test_wheels.prepare(tmp_path, source, nwkit_source, cdskit_source, locuskit_source)
    assert requirements.read_bytes() == before
    build = (tmp_path / "build-requirements.txt").read_text()
    install = (tmp_path / "install-requirements.txt").read_text()
    assert f"csubst.git@{source}" in build
    assert f"nwkit.git@{nwkit_source}" in build
    assert f"cdskit.git@{cdskit_source}" in build
    assert f"locuskit.git@{locuskit_source}" in build
    assert "cdskit" in install.splitlines()
    assert "nwkit" in install.splitlines()
    assert "git+" not in install
    assert "csubst" in install.splitlines()
    assert "locuskit" in install.splitlines()
    assert json.loads((tmp_path / "source-identity.json").read_text())["csubst_sha"] == source
    assert json.loads((tmp_path / "source-identity.json").read_text())["nwkit_sha"] == nwkit_source
    assert json.loads((tmp_path / "source-identity.json").read_text())["locuskit_sha"] == locuskit_source
    with pytest.raises(ValueError, match="resolved"):
        prepare_test_wheels.prepare(tmp_path, "master", nwkit_source, cdskit_source, locuskit_source)
    with pytest.raises(ValueError, match="resolved"):
        prepare_test_wheels.prepare(tmp_path, source, "master", cdskit_source, locuskit_source)
    with pytest.raises(ValueError, match="resolved"):
        prepare_test_wheels.prepare(tmp_path, source, nwkit_source, cdskit_source, "master")
