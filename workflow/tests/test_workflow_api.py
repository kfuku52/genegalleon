"""Compatibility and read-only contracts for the scheduler-neutral public API."""
import base64
import concurrent.futures
import contextlib
import errno
import hashlib
import importlib.util
import json
import os
import runpy
import shlex
import shutil
import signal
import subprocess
import sys
import threading
import time
import zipfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
API = SUPPORT / "workflow_api.py"
OBSERVER = SUPPORT / "workflow_observation.py"
PROVENANCE = SUPPORT / "artifact_provenance.py"


@pytest.fixture
def observer_module(monkeypatch):
    monkeypatch.syspath_prepend(str(SUPPORT))
    spec = importlib.util.spec_from_file_location('observation_under_test', OBSERVER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("kind, expected", [
    ("directory", pytest.raises(IsADirectoryError)),
    ("fdopen_error", pytest.raises(OSError, match="fdopen failed")),
    ("read_error", pytest.raises(OSError, match="read failed")),
    ("would_block", pytest.raises(BlockingIOError)),
    ("fifo", pytest.raises(ValueError, match="must be a regular file")),
    ("file", contextlib.nullcontext()),
])
def test_read_regular_bytes_closes_descriptor(tmp_path, observer_module, monkeypatch, kind, expected):
    path = tmp_path / "error-test.json"
    if kind == "directory":
        path.mkdir()
    elif kind == "fifo":
        os.mkfifo(path)
    else:
        path.write_bytes(b"{}")

    fdopen = os.fdopen
    descriptor = stream = None

    def track_fdopen(fd, *args, **kwargs):
        nonlocal descriptor, stream
        descriptor = fd
        if kind == "fdopen_error":
            raise OSError("fdopen failed")
        stream = fdopen(fd, *args, **kwargs)  # Keep it alive so GC cannot mask a leak.
        if kind in ("read_error", "would_block"):
            # A short read before a failure must never become a successful result.
            stream.read = Mock(side_effect=[b"{", OSError("read failed") if kind == "read_error" else None])
        return stream

    monkeypatch.setattr(os, "fdopen", track_fdopen)
    with expected:
        assert observer_module.read_regular_bytes(path, limit=2) == b"{}"
    assert stream is None or stream.closed
    with pytest.raises(OSError) as closed:
        os.fstat(descriptor)
    assert closed.value.errno == errno.EBADF


@pytest.mark.parametrize("reported, actual, limit", [
    (0, 0, 8 * 1024 * 1024), (512, 512, 8 * 1024 * 1024),
    (128 * 1024, 128 * 1024, 8 * 1024 * 1024), (0, 512, 8 * 1024 * 1024),
    (3, 128 * 1024, 8 * 1024 * 1024), (0, 0, 0), (0, 1, 0),
    (512, 7, 7), (3, 7, 7), (3, 9, 7), (7, 7, 7), (9, 9, 7),
])
def test_read_regular_bytes_bounded_reads(tmp_path, observer_module, monkeypatch, reported, actual, limit):
    import io

    path = tmp_path / "receipt"
    path.write_bytes(b"x" * reported)  # Keep both real signatures stable while varying the readable bytes.
    source = io.BytesIO(bytes(i % 251 for i in range(actual)))
    requests = []
    fdopen = os.fdopen

    def read(size):
        assert 0 < size <= limit + 1 - source.tell()
        requests.append(size)
        return source.read(size)

    def tracked(fd, *args, **kwargs):
        stream = fdopen(fd, *args, **kwargs)
        stream.read = read
        return stream

    monkeypatch.setattr(os, "fdopen", tracked)
    if actual > limit:
        with pytest.raises(ValueError, match=f"Input exceeds {limit} bytes"):
            observer_module.read_regular_bytes(path, limit)
    else:
        assert observer_module.read_regular_bytes(path, limit) == source.getvalue()
    assert source.tell() == min(actual, limit + 1)
    assert requests[0] <= reported + 1
    assert max(requests[1:], default=0) <= 64 * 1024
    assert len(requests) <= (2 if reported == actual else 8)


@pytest.mark.parametrize("change", ["grow", "replace"])
def test_read_regular_bytes_change_precedes_limit(tmp_path, observer_module, monkeypatch, change):
    path = tmp_path / "receipt"
    path.write_bytes(b"ab" if change == "grow" else b"abc")
    fstat = os.fstat
    calls = 0

    def change_after_stat(fd):
        nonlocal calls
        result = fstat(fd)
        calls += 1
        if change == "grow" and calls == 1:
            path.write_bytes(b"abc")
        if change == "replace" and calls == 2:
            replacement = tmp_path / "replacement"
            replacement.write_bytes(b"xyz")
            replacement.replace(path)
        return result

    monkeypatch.setattr(os, "fstat", change_after_stat)
    with pytest.raises(ValueError, match="Input changed during observation"):
        observer_module.read_regular_bytes(path, limit=2)


@pytest.mark.parametrize(('budget', 'count', 'limit'), [(None, 96, 1), ('1', 96, 1), ('4', 32, 1),
                                                    ('4', 96, 4), ('100', 96, 4), ('bad', 96, 1), ('0', 96, 1)])
def test_metadata_fence_checks_every_path_with_bounded_IO(tmp_path, monkeypatch, observer_module, budget, count, limit):
    if budget is None:
        monkeypatch.delenv('GG_TASK_CPUS', raising=False)
    else:
        monkeypatch.setenv('GG_TASK_CPUS', budget)
    module = observer_module
    paths = [tmp_path / str(index) for index in range(count)]
    for path in paths:
        path.write_bytes(b'unchanged')
    original = module.path_signature
    final = False
    active = peak = 0
    seen = []
    lock = threading.Lock()
    def read(path):
        nonlocal active, peak
        if not final:
            return original(path)
        with lock:
            active += 1
            peak = max(peak, active)
            seen.append(path)
        try:
            time.sleep(0.003)
            return original(path)
        finally:
            with lock:
                active -= 1
    monkeypatch.setattr(module, 'path_signature', read)
    with module.observe_files():
        for path in paths:
            module.observe_path(path)
        final = True
    assert len(seen) == len(paths) and set(seen) == set(paths)
    assert active == 0 and 1 <= peak <= limit
    assert peak > 1 if limit > 1 else peak == 1
    assert module._OBSERVED_PATHS.get() is None


def test_metadata_fence_inside_existing_worker_stays_serial(tmp_path, monkeypatch, observer_module):
    monkeypatch.setenv('GG_TASK_CPUS', '100')
    paths = [tmp_path / str(index) for index in range(96)]
    for path in paths:
        path.write_bytes(b'stable')
    original = observer_module.path_signature
    threads = []
    def read(source):
        threads.append(threading.get_ident())
        return original(source)
    monkeypatch.setattr(observer_module, 'path_signature', read)
    def check():
        with observer_module.observe_files():
            for path in paths:
                observer_module.observe_path(path)
        return threading.get_ident()
    with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
        worker = pool.submit(check).result()
    assert len(threads) == len(paths) * 2 and set(threads) == {worker}


def test_fast_metadata_fence_does_not_dispatch_threads(tmp_path, monkeypatch, observer_module):
    from types import SimpleNamespace
    monkeypatch.setenv('GG_TASK_CPUS', '4')
    monkeypatch.setattr(observer_module, 'time', SimpleNamespace(perf_counter=lambda: 0))
    def forbidden(*args, **kwargs):
        raise AssertionError('fast signatures must stay serial')
    monkeypatch.setattr(concurrent.futures, 'ThreadPoolExecutor', forbidden)
    original = observer_module.path_signature
    seen = []
    def read(path):
        seen.append(path)
        return original(path)
    monkeypatch.setattr(observer_module, 'path_signature', read)
    paths = [tmp_path / str(index) for index in range(96)]
    with observer_module.observe_files():
        for path in paths:
            observer_module.observe_path(path)
    assert seen == paths * 2


@pytest.mark.parametrize('change', ['replace', 'remove', 'create', 'symlink'])
def test_parallel_metadata_fence_preserves_first_error_and_joins_workers(tmp_path, monkeypatch, observer_module, change):
    monkeypatch.setenv('GG_TASK_CPUS', '4')
    paths = [tmp_path / str(index) for index in range(96)]
    for path in paths:
        if path != paths[40] or change != 'create':
            path.write_bytes(b'x')
    original = observer_module.path_signature
    final = False
    def read(path):
        if final:
            time.sleep(0.001)
            if path == paths[40]:
                time.sleep(0.02)
        return original(path)
    monkeypatch.setattr(observer_module, 'path_signature', read)
    with pytest.raises(ValueError, match='Path changed during observation; retry:') as error:
        with observer_module.observe_files():
            for path in paths:
                observer_module.observe_path(path)
            if change == 'replace':
                replacement = tmp_path / 'replacement'
                replacement.write_bytes(b'changed')
                os.replace(replacement, paths[40])
            elif change == 'remove':
                paths[40].unlink()
            elif change == 'create':
                paths[40].write_bytes(b'created')
            else:
                paths[40].unlink()
                paths[40].symlink_to(paths[42])
            paths[41].write_bytes(b'also changed')
            final = True
    assert str(paths[40]) in str(error.value)
    assert observer_module._OBSERVED_PATHS.get() is None
    assert not any(thread.name.startswith('gg-metadata-fence') for thread in threading.enumerate())


def cli(script, *args, env=None, input=None):
    return subprocess.run([sys.executable, str(script), *map(str, args)], text=True,
                          capture_output=True, env=env, input=input, check=False)


def query(*args, env=None):
    result = cli(API, *args, env=env)
    assert result.returncode == 0, result.stdout + result.stderr
    return json.loads(result.stdout)


def snapshot(root):
    return {str(path.relative_to(root)): (path.stat().st_mtime_ns, path.read_bytes() if path.is_file() else None)
            for path in root.rglob("*")}


@pytest.fixture
def project(tmp_path):
    workspace = tmp_path / "workspace"
    root = workspace / "output" / "orthogroup"
    source = root / "rooted_tree" / "OG0001_root.nwk"
    output = root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = root / "artifact_provenance" / "OG0001.summary_statistics.json"
    source.parent.mkdir(parents=True)
    output.parent.mkdir(parents=True)
    source.write_text("(A,B);\n")
    output.write_text("branch_id\tnode_name\n0\tA\n")
    argv = ["--workspace-root", str(workspace), "--logical-root", str(root), "--manifest", str(manifest),
            "--step", "summary_statistics", "--family-id", "OG0001", "--input", f"tree={source}",
            "--output", f"table={output}", "--parameter", "mode=a"]
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [argv]}))
    return workspace, root, source, output, manifest, argv, plan


def verify(project, *extra):
    workspace, root, *_ = project
    return query("verify", "--root", root, "--workspace-root", workspace,
                 "--family-id", "OG0001", "--require-step", "summary_statistics", *extra)


def test_verify_resolves_container_support_inputs_against_its_own_runtime(project):
    workspace, _root, _source, _output, manifest, argv, _plan = project
    helper = SUPPORT / "workflow_api.py"
    assert cli(PROVENANCE, "record", *argv, "--input", f"helper={helper}").returncode == 0
    payload = json.loads(manifest.read_text())
    source = next(entry for entry in payload["inputs"] if entry["label"] == "helper")
    source["scope"] = "absolute"
    source["path"] = "/script/support/workflow_api.py"
    manifest.write_text(json.dumps(payload))
    before = snapshot(workspace)
    assert verify(project)["completion_state"] == "verified_declared_steps"
    assert snapshot(workspace) == before

    source["sha256"] = "0" * 64
    manifest.write_text(json.dumps(payload))
    result = verify(project)
    assert result["completion_state"] == "unverified"
    assert result["contracts"][0]["error_code"] == "changed_input"


@pytest.mark.parametrize("mutation", ["current", "changed_executable", "changed_manifest",
                                     "missing_executable", "missing_manifest",
                                     "unmapped_prefix", "parent_traversal"])
@pytest.mark.parametrize("operation", ["verify", "preflight"])
def test_owned_runtime_dependencies_keep_verify_and_preflight_strict(project, tmp_path, mutation, operation):
    workspace, root, _source, _output, manifest, argv, plan = project
    runtime = tmp_path / "runtime"
    shutil.copytree(SUPPORT, runtime / "support", ignore=shutil.ignore_patterns("__pycache__"))
    dependency = runtime / "runtime_dependencies" / "clipkit"
    dependency.mkdir(parents=True)
    executable = dependency / "clipkit"
    executable.write_text("#!/usr/bin/env python\nprint('native tool')\n")
    executable.chmod(0o755)
    source_manifest = dependency / "source-manifest.json"
    source_manifest.write_text(json.dumps({"source": "complete-owning-source"}))
    declared = {"clipkit_executable": executable, "clipkit_source_manifest": source_manifest}
    inputs = [value for label, path in declared.items() for value in ("--input", f"{label}={path}")]
    assert cli(PROVENANCE, "record", *argv, *inputs).returncode == 0
    payload = json.loads(manifest.read_text())
    for entry in payload["inputs"]:
        if entry["label"] in declared:
            entry.update(scope="absolute", path="/script/runtime_dependencies/clipkit/" + declared[entry["label"]].name)
    if mutation == "unmapped_prefix":
        entry = next(item for item in payload["inputs"] if item["label"] == "clipkit_executable")
        entry["path"] = "/script/runtime_dependencies_untrusted/clipkit"
    elif mutation == "parent_traversal":
        outside = runtime / ("outside_" + tmp_path.name)
        outside.write_bytes(executable.read_bytes())
        entry = next(item for item in payload["inputs"] if item["label"] == "clipkit_executable")
        entry["path"] = "/script/runtime_dependencies/clipkit/../../" + outside.name
    manifest.write_text(json.dumps(payload))
    if mutation.startswith("changed_"):
        (executable if mutation.endswith("executable") else source_manifest).write_text("changed\n")
    elif mutation.startswith("missing_"):
        (executable if mutation.endswith("executable") else source_manifest).unlink()
    if operation == "verify":
        arguments = ["verify", "--root", root, "--workspace-root", workspace,
                     "--family-id", "OG0001", "--require-step", "summary_statistics"]
    else:
        replacements = {f"{label}={path}": f"{label}=" + next(
            entry["path"] for entry in payload["inputs"] if entry["label"] == label)
            for label, path in declared.items()}
        container_argv = [replacements.get(value, value) for value in [*argv, *inputs]]
        plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [container_argv]}))
        arguments = ["preflight", "--plan", plan]
    before = snapshot(workspace), snapshot(runtime)
    response = cli(runtime / "support/workflow_api.py", *arguments,
                   env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    assert response.returncode == 0, response.stdout + response.stderr
    result = json.loads(response.stdout)
    row = result["contracts"][0]
    if mutation == "current":
        assert row["state"] == "verified_current"
        if operation == "verify":
            assert result["completion_state"] == "verified_declared_steps"
        else:
            assert not result["blocked"]
    else:
        assert row["state"] != "verified_current"
        if operation == "verify":
            assert result["completion_state"] == "unverified"
            assert row["error_code"] == ("changed_input" if mutation.startswith("changed_") else "missing_input")
        else:
            assert result["blocked"] and row["runtime_exit_code"] in {2, 3}
    assert (snapshot(workspace), snapshot(runtime)) == before


def test_capabilities_requires_no_project_or_controller():
    response = query("capabilities")
    assert response["schema"] == "genegalleon-api-v1"
    assert response["requires_kfauto"] is False
    assert response["capabilities"]["producers"] == "declared-recorded-producers-v1"


def test_producers_trace_missing_derived_inputs_without_mutating_workspace(project, tmp_path):
    workspace, root, source, intermediate, manifest, first_argv, _ = project
    final = root / "stat_tree" / "OG0001_stat.tree.tsv"
    final.parent.mkdir()
    final.write_text("tree\n")
    second_manifest = root / "artifact_provenance" / "OG0001.tree_statistics.json"
    second_argv = ["--workspace-root", str(workspace), "--logical-root", str(root),
                   "--manifest", str(second_manifest), "--step", "tree_statistics",
                   "--family-id", "OG0001", "--input", f"table={intermediate}",
                   "--output", f"tree={final}", "--parameter", "mode=a"]
    assert cli(PROVENANCE, "record", *first_argv).returncode == 0
    assert cli(PROVENANCE, "record", *second_argv).returncode == 0
    intermediate.unlink()
    final.unlink()
    plan = tmp_path / "producer-plan.json"
    first_argv = [*first_argv, "--stale-policy", "rebuild"]
    second_argv = [*second_argv, "--stale-policy", "rebuild"]
    payload = {"schema": "genegalleon-producer-plan-v1", "targets": [str(final)],
               "contracts": [{"argv": first_argv, "enabled": True},
                             {"argv": second_argv, "enabled": True}]}
    plan.write_text(json.dumps(payload))
    before = snapshot(workspace)
    response = query("producers", "--plan", plan)
    assert response["read_only"] is True
    assert response["execution_authorized"] is False
    assert response["requires_runtime_revalidation"] is True
    target = response["targets"][0]
    assert target["state"] == "producer_candidate"
    assert target["dependencies"][0]["state"] == "producer_candidate"
    assert target["dependencies"][0]["dependencies"] == [
        {"path": str(source), "state": "verified_input"}]
    assert snapshot(workspace) == before

    source.write_text("changed\n")
    assert query("producers", "--plan", plan)["targets"][0]["state"] == "blocked"
    source.unlink()
    assert query("producers", "--plan", plan)["targets"][0]["state"] == "blocked"
    source.write_text("(A,B);\n")
    payload["contracts"][0]["enabled"] = False
    plan.write_text(json.dumps(payload))
    assert query("producers", "--plan", plan)["targets"][0]["dependencies"][0]["state"] == "producer_disabled"


def test_producers_reject_ambiguous_or_changed_recorded_declarations(project, tmp_path):
    workspace, root, _, output, manifest, argv, _ = project
    recorded = cli(PROVENANCE, "record", *argv)
    assert recorded.returncode == 0, recorded.stdout + recorded.stderr
    output.unlink()
    plan = tmp_path / "producer-plan.json"
    argv = [*argv, "--stale-policy", "rebuild"]
    payload = {"schema": "genegalleon-producer-plan-v1", "targets": [str(output)],
               "contracts": [{"argv": argv, "enabled": True}]}
    plan.write_text(json.dumps(payload))
    assert query("producers", "--plan", plan)["targets"][0]["state"] == "producer_candidate"
    payload["contracts"][0]["argv"] = ["mode=b" if token == "mode=a" else token for token in argv]
    plan.write_text(json.dumps(payload))
    result = cli(API, "producers", "--plan", plan)
    assert result.returncode == 2
    assert json.loads(result.stdout)["error_code"] == "query_unavailable"
    payload["contracts"][0]["argv"] = argv
    payload["contracts"].append({"argv": ["second" if token == "summary_statistics" else token for token in argv],
                                  "enabled": True})
    second_manifest = root / "artifact_provenance" / "OG0001.second.json"
    payload["contracts"][1]["argv"] = [str(second_manifest) if token == str(manifest) else token
                                          for token in payload["contracts"][1]["argv"]]
    second_manifest.write_text(manifest.read_text().replace("summary_statistics", "second"))
    plan.write_text(json.dumps(payload))
    assert query("producers", "--plan", plan)["targets"][0]["state"] == "ambiguous_producer"


def test_producers_preserve_optional_absence_and_logical_zip_inputs(tmp_path):
    workspace = tmp_path / "workspace"
    root = workspace / "output" / "species_tree"
    logical_root = workspace / "output" / "orthogroup"
    raw = root / "gene_trees"
    raw.mkdir(parents=True)
    (raw / "one.nwk").write_text("(A,B);\n")
    output = root / "astral" / "tree.nwk"
    output.parent.mkdir()
    output.write_text("(A,B);\n")
    manifest = root / "artifact_provenance" / "astral.json"
    argv = ["--workspace-root", str(workspace), "--logical-root", str(logical_root),
            "--manifest", str(manifest), "--step", "astral", "--family-id", "trees",
            "--input-logical-directory", f"genes={raw}", "--optional-output", f"tree={output}"]
    recorded = cli(PROVENANCE, "record", *argv)
    assert recorded.returncode == 0, recorded.stdout + recorded.stderr
    downstream = root / "summary" / "result.tsv"
    downstream.parent.mkdir()
    downstream.write_text("present\n")
    downstream_argv = ["--workspace-root", str(workspace), "--logical-root", str(logical_root),
                       "--manifest", str(root / "artifact_provenance" / "summary.json"),
                       "--step", "summary", "--family-id", "trees",
                       "--input", f"tree={output}", "--output", f"summary={downstream}"]
    assert cli(PROVENANCE, "record", *downstream_argv).returncode == 0
    with zipfile.ZipFile(raw.with_suffix(".zip"), "w") as archive:
        archive.write(raw / "one.nwk", "gene_trees/one.nwk")
    (raw / "one.nwk").unlink()
    raw.rmdir()
    output.unlink()
    plan = tmp_path / "producer-plan.json"
    plan.write_text(json.dumps({"schema": "genegalleon-producer-plan-v1", "targets": [str(output)],
                                "contracts": [{"argv": [*argv, "--stale-policy", "rebuild"],
                                               "enabled": True}]}))
    target = query("producers", "--plan", plan)["targets"][0]
    assert target["state"] == "optional_producer_candidate"
    assert target["dependencies"] == [{"path": str(raw), "state": "verified_input"}]
    downstream.unlink()
    payload = json.loads(plan.read_text())
    payload["targets"] = [str(downstream)]
    payload["contracts"].append({"argv": [*downstream_argv, "--stale-policy", "rebuild"],
                                 "enabled": True})
    plan.write_text(json.dumps(payload))
    result = query("producers", "--plan", plan)["targets"][0]
    assert result["state"] == "blocked"
    assert result["dependencies"][0]["state"] == "optional_producer_candidate"


def test_old_outputs_remain_reusable_without_adoption_or_cache_writes(project, tmp_path):
    workspace, _, _, _, manifest, _, plan = project
    before = snapshot(workspace)
    env = {**os.environ, "GG_CONTENT_DIGEST_CACHE": str(tmp_path / "forbidden.sqlite3")}
    response = query("preflight", "--plan", plan, env=env)
    assert response["contracts"][0]["state"] == "legacy_reusable"
    assert not response["contracts"][0]["historical_generation_verified"]
    assert not response["blocked"]
    assert snapshot(workspace) == before
    assert not manifest.exists()
    assert not (tmp_path / "forbidden.sqlite3").exists()
    result = verify(project)
    assert result["completion_state"] == "unverified"
    assert result["contracts"][0]["error_code"] == "evidence_missing"
    assert snapshot(workspace) == before


def test_runtime_and_preflight_agree_and_do_not_hide_changed_inputs(project):
    workspace, _, source, _, _, argv, plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    assert query("preflight", "--plan", plan)["contracts"][0]["state"] == "verified_current"
    source.write_text("((A,B),C);\n")
    before = snapshot(workspace)
    response = query("preflight", "--plan", plan)
    assert response["blocked"]
    assert response["contracts"][0]["runtime_exit_code"] == 3
    assert response["contracts"][0]["error_code"] == "inputs_changed"
    assert snapshot(workspace) == before
    assert cli(PROVENANCE, "needs-run", *argv).returncode == 3
    assert verify(project)["contracts"][0]["error_code"] == "changed_input"


def test_proposed_parameter_changes_and_explicit_rebuild_policy(project):
    _, _, _, _, _, argv, plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    changed = ["mode=b" if value == "mode=a" else value for value in argv]
    for policy, expected in [("stop", "blocked"), ("rebuild", "needs_run"), ("reuse", "policy_reuse_or_adoption")]:
        plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1",
                                    "contracts": [changed + ["--stale-policy", policy]]}))
        row = query("preflight", "--plan", plan)["contracts"][0]
        assert row["state"] == expected
        assert not row["historical_generation_verified"]
        assert cli(PROVENANCE, "needs-run", *changed, "--stale-policy", policy).returncode == row["runtime_exit_code"]


def test_preflight_maps_container_support_inputs_to_the_active_runtime(tmp_path):
    workspace = tmp_path / "workspace"
    root = workspace / "output" / "orthogroup"
    source = root / "rooted_tree" / "OG0001_root.nwk"
    output = root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = root / "artifact_provenance" / "OG0001.summary_statistics.json"
    source.parent.mkdir(parents=True)
    output.parent.mkdir(parents=True)
    source.write_text("(A,B);\n")
    output.write_text("branch_id\tnode_name\n0\tA\n")
    parser = SUPPORT / "gff2genestat.py"
    argv = ["--workspace-root", str(workspace), "--logical-root", str(root),
            "--manifest", str(manifest), "--step", "summary_statistics",
            "--family-id", "OG0001", "--input", f"tree={source}",
            "--input", f"parser={parser}", "--output", f"table={output}",
            "--parameter", "mode=a"]
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    payload = json.loads(manifest.read_text())
    parser_entry = next(item for item in payload["inputs"] if item["label"] == "parser")
    parser_entry["path"] = "/script/support/gff2genestat.py"
    manifest.write_text(json.dumps(payload))
    container_argv = [value.replace(str(parser), "/script/support/gff2genestat.py") for value in argv]
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [container_argv]}))
    row = query("preflight", "--plan", plan)["contracts"][0]
    assert row["state"] == "verified_current"
    assert not query("preflight", "--plan", plan)["blocked"]


def test_adoption_is_not_relabelled_as_historical_generation_proof(project):
    _, _, _, _, _, argv, plan = project
    assert cli(PROVENANCE, "needs-run", *argv).returncode == 1
    assert query("preflight", "--plan", plan)["contracts"][0]["state"] == "legacy_reusable"
    assert verify(project)["contracts"][0]["state"] == "legacy_reusable"


def test_verify_survives_archive_and_workspace_relocation(project, tmp_path):
    workspace, root, _, output, _, argv, plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    assert verify(project)["completion_state"] == "verified_declared_steps"
    count = workspace / "genecount.tsv"
    count.write_text("Orthogroup\tsp1\tTotal\nOG0001\t1\t1\n")
    archived = cli(SUPPORT / "gene_family_output_store.py", "archive-family", "--root", root,
                   "--mode", "orthogroup", "--genecount", count, "--family-id", "OG0001")
    assert archived.returncode == 0, archived.stderr
    assert not output.exists()
    before = snapshot(workspace)
    assert verify(project)["completion_state"] == "verified_declared_steps"
    assert query("preflight", "--plan", plan)["contracts"][0]["state"] == "verified_current"
    assert snapshot(workspace) == before
    moved = tmp_path / "moved"
    shutil.move(str(workspace), moved)
    result = query("verify", "--root", moved / "output/orthogroup", "--workspace-root", moved,
                   "--family-id", "OG0001", "--require-step", "summary_statistics")
    assert result["completion_state"] == "verified_declared_steps"
    before = snapshot(moved)
    assert query("preflight", "--plan", plan, "--workspace-root", moved)["contracts"][0]["state"] == "verified_current"
    assert snapshot(moved) == before


def test_unknown_schema_and_partial_legacy_outputs_are_not_success(project):
    _, _, _, output, manifest, argv, plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    payload = json.loads(manifest.read_text())
    payload["schema_version"] = 9000
    manifest.write_text(json.dumps(payload))
    assert verify(project)["contracts"][0]["error_code"] == "invalid_manifest"
    manifest.unlink()
    second = output.with_name("second.tsv")
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1",
                               "contracts": [argv + ["--output", f"second={second}"]]}))
    assert query("preflight", "--plan", plan)["blocked"]


def test_invalid_plan_returns_one_json_error(tmp_path):
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [["--unknown"]]}))
    result = cli(API, "preflight", "--plan", plan)
    assert result.returncode == 2
    assert json.loads(result.stdout)["error_code"] == "query_unavailable"


def test_status_detects_receipt_declaration_changes(project, tmp_path):
    *_, argv, _plan = project
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--",
               sys.executable, PROVENANCE, "record", *argv).returncode == 0
    first = query("status", "--directory", directory)
    receipt = next(directory.glob("*/contract-*.json"))
    payload = json.loads(receipt.read_text())
    payload["argv"] = ["mode=b" if value == "mode=a" else value for value in payload["argv"]]
    receipt.write_text(json.dumps(payload))
    second = query("status", "--directory", directory, "--since", first["next_cursor"])
    assert len(second["records"]) == 1


def test_audit_progress_and_result_are_read_only_exact_attempt_deltas(project, tmp_path):
    workspace, root, *_rest, argv, _plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    directory = tmp_path / "observations"
    report = tmp_path / "audit.tsv"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_summary", "--",
               sys.executable, PROVENANCE, "audit", "--logical-root", root, "--workspace-root", workspace,
               "--mode", "orthogroup", "--output-tsv", report).returncode == 0
    before = snapshot(directory)
    response = query("status", "--directory", directory)
    record = response["records"][0]
    assert record["progress_evidence"][0]["state"] == "completed"
    assert record["audit_result_evidence"][0]["exit_code"] == 0
    assert snapshot(directory) == before
    path = next(directory.glob("*/progress-*.json"))
    progress = json.loads(path.read_text())
    progress["attempt_id"] = "f" * 32
    path.write_text(json.dumps(progress))
    unavailable = query("status", "--directory", directory, "--since", response["next_cursor"])
    assert unavailable["complete"] is False and unavailable["next_cursor"] is None


def test_boolean_receipt_exit_code_cannot_bind_attempt(project, tmp_path):
    *_, argv, _plan = project
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--",
               sys.executable, PROVENANCE, "record", *argv).returncode == 0
    receipt = next(directory.glob("*/contract-*.json"))
    payload = json.loads(receipt.read_text())
    payload["exit_code"] = False
    receipt.write_text(json.dumps(payload))
    result = cli(API, "verify", "--root", project[1], "--workspace-root", project[0],
                 "--family-id", "OG0001", "--require-step", "summary_statistics",
                 "--attempt", receipt.parent)
    assert json.loads(result.stdout).get("completion_state") != "verified_declared_steps"


@pytest.mark.parametrize("changed_file", ["input", "output", "manifest"])
def test_verify_rejects_input_changed_after_it_was_hashed(project, changed_file):
    workspace, root, source, output, manifest, argv, _plan = project
    target = {"input": source, "output": output, "manifest": manifest}[changed_file]
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    code = f'''import sys
from pathlib import Path
sys.path.insert(0, {str(SUPPORT)!r})
import workflow_api as api
original = api.provenance.audit_entry_digest
def raced(entry, *args):
    result = original(entry, *args)
    if entry.get("label") == "table":
        Path({str(target)!r}).write_text("changed after input inspection")
    return result
api.provenance.audit_entry_digest = raced
sys.exit(api.main(["verify", "--root", {str(root)!r}, "--workspace-root", {str(workspace)!r},
                   "--family-id", "OG0001", "--require-step", "summary_statistics"]))
'''
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.returncode == 2
    assert json.loads(result.stdout)["error_code"] == "query_unavailable"


def test_archived_input_verification_reads_bytes_not_only_index(project):
    workspace, root, source, _output, _manifest, argv, plan = project
    archive_root = workspace / "source_store"
    (archive_root / "rooted_tree").mkdir(parents=True)
    shutil.copy2(source, archive_root / "rooted_tree" / source.name)
    index = argv.index("--input")
    argv[index:index + 2] = ["--input-gene-family-artifact", f"tree={archive_root}::rooted_tree::{source.name}"]
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    count = workspace / "genecount.tsv"
    count.write_text("Orthogroup\tsp1\tTotal\nOG0001\t1\t1\n")
    assert cli(SUPPORT / "gene_family_output_store.py", "archive-family", "--root", archive_root,
               "--mode", "orthogroup", "--genecount", count, "--family-id", "OG0001").returncode == 0
    changed = False
    for path in archive_root.rglob("*.zip"):
        with zipfile.ZipFile(path) as archive:
            contents = {name: archive.read(name) for name in archive.namelist()}
        members = [name for name in contents if name.endswith(source.name)]
        if members:
            for name in members:
                contents[name] = b"unexpected replacement bytes\n"
            with zipfile.ZipFile(path, "w") as archive:
                for name, data in contents.items():
                    archive.writestr(name, data)
            changed = True
    assert changed
    assert verify(project)["completion_state"] == "unverified"
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [argv]}))
    assert query("preflight", "--plan", plan)["contracts"][0]["state"] != "verified_current"


def test_optional_fifo_cannot_be_classified_as_absent(project):
    *_, output, _manifest, argv, _plan = project
    optional = output.with_name("optional.tsv")
    assert cli(PROVENANCE, "record", *argv, "--optional-output", f"optional={optional}").returncode == 0
    os.mkfifo(optional)
    assert verify(project)["completion_state"] == "unverified"


def test_reversed_attempt_interval_is_unavailable(tmp_path):
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_test", "--", "true").returncode == 0
    path = next(directory.glob("*/run.json"))
    record = json.loads(path.read_text())
    record["finished_at_ns"] = record["started_at_ns"] - 1
    path.write_text(json.dumps(record))
    response = query("status", "--directory", directory)
    assert response["complete"] is False
    assert response["next_cursor"] is None


def test_explicit_workspace_mapping_preserves_exact_attempt_validation(project, tmp_path):
    workspace, _root, _source, _output, _manifest, argv, _plan = project
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--",
               sys.executable, PROVENANCE, "record", *argv).returncode == 0
    target = tmp_path / "relocated"
    shutil.copytree(workspace, target)
    base = ["verify", "--root", target / "output/orthogroup", "--workspace-root", target,
            "--family-id", "OG0001", "--require-step", "summary_statistics",
            "--attempt", next(directory.iterdir())]
    assert query(*base)["completion_state"] == "unverified"
    assert query(*base, "--recorded-workspace-root", workspace)["completion_state"] == "verified_declared_steps"
    assert query(*base, "--recorded-workspace-root", tmp_path / "wrong")["completion_state"] == "unverified"
    (target / "output/orthogroup/rooted_tree/OG0001_root.nwk").write_text("changed")
    assert query(*base, "--recorded-workspace-root", workspace)["completion_state"] == "unverified"


def test_explicit_preflight_policy_uses_proposed_policy_without_writes(project):
    workspace, _, source, _, _, argv, plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    source.write_text("changed")
    before = snapshot(workspace)
    result = query("preflight", "--plan", plan, "--stale-policy", "rebuild")
    assert result["contracts"][0]["state"] == "needs_run"
    assert result["contracts"][0]["stale_policy"] == "rebuild"
    assert snapshot(workspace) == before


@pytest.mark.parametrize("pdf", [b"%PDF-1.7\nfixture\n%%EOF\n", b"broken PDF"])
def test_terminal_profile_validates_even_manifest_matching_content(project, pdf):
    workspace, root, _source, output, _manifest, argv, _plan = project
    tree = root / "stat_tree/OG0001_stat.tree.tsv"
    tree.parent.mkdir()
    tree.write_text("num_leaf\ttotal_branch_length\n2\t0.1\n")
    plot = root / "tree_plot/OG0001_tree_plot.pdf"
    plot.parent.mkdir()
    plot.write_bytes(pdf)
    assert cli(PROVENANCE, "record", *argv, "--output", f"stat_tree={tree}").returncode == 0
    assert cli(PROVENANCE, "record", "--logical-root", root, "--workspace-root", workspace,
               "--manifest", root / "artifact_provenance/OG0001.tree_plot.json", "--step", "tree_plot",
               "--family-id", "OG0001", "--input", f"branch={output}", "--output", f"tree_plot={plot}").returncode == 0
    result = verify(project, "--require-step", "tree_plot", "--profile", "gene-evolution-terminal-v1")
    assert (result["completion_state"] == "verified_declared_steps") is pdf.startswith(b"%PDF-")
    assert (result["terminal_validation"]["state"] == "verified") is pdf.startswith(b"%PDF-")


@pytest.fixture
def terminal_module():
    spec = importlib.util.spec_from_file_location("terminal_under_test", SUPPORT / "terminal_artifact_validation.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_terminal_profile_streams_large_statistics_and_pdf(tmp_path, terminal_module):
    from types import SimpleNamespace
    family = "large"
    branch = tmp_path / "branch.tsv"
    with branch.open("w") as handle:
        handle.write("branch_id\tnode_name\tvalue\n")
        for index in range(19000):
            handle.write(f"{index}\tnode\t{'x' * 1000}\n")
    tree = tmp_path / "tree.tsv"
    tree.write_text('tree\n"' + "x" * 300000 + '\tquoted\nnewline"\n')
    pdf = tmp_path / "plot.pdf"
    with pdf.open("wb") as handle:
        handle.write(b"%PDF-1.7\n")
        for _ in range(18):
            handle.write(b"x" * 1024 * 1024)
        handle.write(b"\n%%EOF\n")
    paths = {"stat_branch": branch, "stat_tree": tree, "tree_plot": pdf}

    class Store:
        def source_artifact(self, subdir, name):
            return SimpleNamespace(logical_path=f"{subdir}/{name}", mtime_ns=paths[subdir].stat().st_mtime_ns)

        def open_binary(self, subdir, name):
            return paths[subdir].open("rb")

    result = terminal_module.verify_terminal_profile(Store(), family)
    assert result["state"] == "verified"
    for member, path in zip(result["members"], paths.values(), strict=True):
        assert member["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
        assert member["size_bytes"] == path.stat().st_size
    with branch.open("a") as handle:
        handle.write("0\tlate duplicate\tvalue\n")
    assert terminal_module.verify_terminal_profile(Store(), family)["state"] == "unverified"


@pytest.mark.parametrize(("branch", "table"), [
    (True, b"branch_id\tnode_name\n1\tA\n1\tB\n"),
    (True, b"branch_id\tnode_name\n\tA\n"),
    (True, b"branch_id\tbranch_id\n1\tA\n"),
    (True, b"branch_id\n1\n"),
    (True, b"branch_id\tnode_name\n1\n"),
    (True, b"branch_id\tnode_name\n1\tA\textra\n"),
    (True, b"branch_id\tnode_name\n1\t\xff\n"),
    (True, b'branch_id\tnode_name\n1\t"unfinished\n'),
    (False, b"value\n1\n2\n"),
    (False, b"value\n"),
    (False, b""),
])
def test_terminal_statistics_rejects_bad_content_and_restores_csv_limit(terminal_module, branch, table):
    import csv
    import io
    previous = csv.field_size_limit()
    with pytest.raises((ValueError, csv.Error)):
        terminal_module.verify_statistics(io.BytesIO(table), branch)
    assert csv.field_size_limit() == previous


def test_terminal_statistics_bounds_whole_quoted_record(terminal_module, monkeypatch):
    import csv
    import io
    monkeypatch.setattr(terminal_module, "MAX_RECORD_BYTES", 128)
    raw = b'value\n"' + b"a\n" * 100 + b'"\n'
    previous = csv.field_size_limit()
    with pytest.raises(ValueError, match="record or artifact bounds"):
        terminal_module.verify_statistics(io.BytesIO(raw), False)
    assert csv.field_size_limit() == previous


def test_terminal_statistics_preserves_exact_bytes_and_restores_limit(terminal_module):
    import csv
    import io
    raw = b'node_name\tbranch_id\n\r\n"A\tB\nC"\t1\n\n"A\tB\nC"\t2\r\n\n'
    previous = csv.field_size_limit()
    assert terminal_module.verify_statistics(io.BytesIO(raw), True) == (hashlib.sha256(raw).hexdigest(), len(raw))
    assert csv.field_size_limit() == previous


def test_terminal_stream_reads_are_bounded_including_zip_members(tmp_path, terminal_module):
    import io
    raw = b"branch_id\tnode_name\n1\tA\n2\tB\n"
    archive = tmp_path / "table.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as handle:
        handle.writestr("branch.tsv", raw)
    with zipfile.ZipFile(archive) as handle, handle.open("branch.tsv") as member:
        assert terminal_module.verify_statistics(member, True) == (hashlib.sha256(raw).hexdigest(), len(raw))

    class BoundedPDF(io.BytesIO):
        def read(self, size=-1):
            assert 0 < size <= terminal_module.CHUNK_BYTES
            return super().read(size)

    pdf = b"%PDF-1.7\nfixture\n%%EOF\n"
    assert terminal_module.verify_pdf(BoundedPDF(pdf)) == (hashlib.sha256(pdf).hexdigest(), len(pdf))


def test_observer_preserves_streams_status_and_records_only_selected_config(tmp_path):
    directory = tmp_path / "observations"
    script = "echo scientific-output; echo diagnostics >&2; exit 7\n"
    env = {**os.environ, "mode_gene_evolution": "orthogroup", "UNRELATED_SECRET": "never-record-me"}
    result = cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution",
                 "--config-key", "mode_gene_evolution", "--stdin-script", "--", "bash", "-s", input=script, env=env)
    assert result.returncode == 7
    assert result.stdout == "scientific-output\n"
    assert result.stderr == "diagnostics\n"
    records = query("status", "--directory", directory)
    record = records["records"][0]
    assert record["error_code"] == "unknown"
    assert record["completion_state"] == "unverified"
    runtime = query("runtime", "--attempt", directory / record["attempt_id"])["runtime"]
    assert runtime["effective_config"] == {"mode_gene_evolution": "orthogroup"}
    assert runtime["executed_core_sha256"] == hashlib.sha256(script.encode()).hexdigest()
    assert "never-record-me" not in json.dumps(record)
    before = snapshot(directory)
    response = query("status", "--directory", directory, "--since", records["next_cursor"])
    assert response["records"] == []
    assert snapshot(directory) == before


def test_attempts_are_distinct_and_completion_cannot_cross_attempts(project, tmp_path):
    _, _, _, _, _, argv, _ = project
    directory = tmp_path / "observations"
    first = cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--",
                sys.executable, PROVENANCE, "record", *argv)
    assert first.returncode == 0, first.stderr
    one = next(directory.iterdir())
    assert verify(project, "--attempt", one)["completion_state"] == "verified_declared_steps"
    assert not query("preflight", "--attempt", one)["blocked"]
    second = cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--",
                 sys.executable, "-c", "pass")
    assert second.returncode == 0
    two = next(path for path in directory.iterdir() if path != one)
    assert verify(project, "--attempt", two)["completion_state"] == "unverified"


def test_owned_error_boundary_publishes_stable_code(project, tmp_path):
    _, _, source, _, _, argv, _ = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    source.write_text("(C,D);\n")
    directory = tmp_path / "observations"
    result = cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--",
                 sys.executable, PROVENANCE, "needs-run", *argv)
    assert result.returncode == 3
    errors = query("status", "--directory", directory)["records"][0]["error_evidence"]
    assert errors[0]["error_code"] == "inputs_changed"
    assert errors[0]["step"] == "summary_statistics"


def test_status_cursor_detects_same_timestamp_content_changes_and_bad_records(tmp_path):
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_test", "--", "true").returncode == 0
    first = query("status", "--directory", directory)
    cursor_file = tmp_path / "cursor.json"
    cursor_file.write_text(json.dumps(first["next_cursor"]))
    assert query("status", "--directory", directory, "--since-file", cursor_file)["records"] == []
    path = next(directory.glob("*/run.json"))
    original_times = path.stat()
    record = json.loads(path.read_text())
    record["exit_code"] = 8
    record["execution_accepted"] = False
    path.write_text(json.dumps(record))
    os.utime(path, ns=(original_times.st_atime_ns, original_times.st_mtime_ns))
    assert len(query("status", "--directory", directory, "--since", first["next_cursor"])["records"]) == 1
    path.write_text("invalid")
    response = query("status", "--directory", directory, "--since", first["next_cursor"])
    assert not response["complete"]
    assert response["next_cursor"] is None
    assert response["removed"] == []


def test_unwritable_observation_does_not_change_child_result(tmp_path):
    directory = tmp_path / "not-directory"
    directory.write_text("preserve")
    result = cli(OBSERVER, "--directory", directory, "--workflow", "gg_test", "--", "bash", "-c", "exit 9")
    assert result.returncode == 9
    assert "observation unavailable" in result.stderr
    assert directory.read_text() == "preserve"


def test_termination_is_forwarded_to_child_subtree(tmp_path):
    directory = tmp_path / "observations"
    ready = tmp_path / "ready"
    child_code = f"from pathlib import Path; import time; Path({str(ready)!r}).write_text('ready'); time.sleep(60)"
    process = subprocess.Popen([sys.executable, str(OBSERVER), "--directory", str(directory),
                                "--workflow", "gg_test", "--", sys.executable, "-c", child_code])
    try:
        deadline = time.monotonic() + 10
        while not ready.exists() and time.monotonic() < deadline:
            time.sleep(0.02)
        assert ready.exists()
        process.send_signal(signal.SIGTERM)
        assert process.wait(timeout=10) == 143
        assert query("status", "--directory", directory)["records"][0]["exit_code"] == 143
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()


def test_shell_bridge_opt_in_and_resolved_setting_capture(tmp_path):
    core = tmp_path / "gg_gene_evolution_core.sh"
    core.write_text("echo scientific-output; exit 7\n")
    directory = tmp_path / "observations"
    adapter = tmp_path / "adapter.py"
    adapter.write_text('''import os,sys
args=sys.argv[3:]
args=[sys.argv[1] if x=="/script/support/workflow_observation.py" else sys.argv[2] if x=="/workspace/output/observations" else x for x in args]
os.execvp(args[0],args)
''')
    code = f'''source {shlex.quote(str(SUPPORT / 'gg_util.sh'))}
container_adapter() {{ shift 2; python {shlex.quote(str(adapter))} {shlex.quote(str(OBSERVER))} {shlex.quote(str(directory))} "$@"; }}
singularity_command=(container_adapter exec)
GG_RESOURCE_METRICS=0
export mode_gene_evolution=orthogroup
GG_OBSERVABILITY=0
gg_run_container_shell_script image.sif {shlex.quote(str(core))}
'''
    assert subprocess.run(["bash", "-c", code], capture_output=True).returncode == 7
    assert not directory.exists()
    result = subprocess.run(["bash", "-c", code.replace("GG_OBSERVABILITY=0", "GG_OBSERVABILITY=1")],
                            text=True, capture_output=True)
    assert result.returncode == 7, result.stderr
    assert result.stdout == "scientific-output\n"
    record = query("status", "--directory", directory)["records"][0]
    assert record["runtime"]["effective_config"]["mode_gene_evolution"] == "orthogroup"


def test_archive_fasta_checks_use_the_runtime_sequence_validator(project):
    workspace, root, _, output, _, argv, plan = project
    output.write_text(">A\nMELK\n")
    argv += ["--output-fasta-type", "table=protein"]
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    count = workspace / "genecount.tsv"
    count.write_text("Orthogroup\tsp1\tTotal\nOG0001\t1\t1\n")
    assert cli(SUPPORT / "gene_family_output_store.py", "archive-family", "--root", root,
               "--mode", "orthogroup", "--genecount", count, "--family-id", "OG0001").returncode == 0
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [argv]}))
    assert query("preflight", "--plan", plan)["contracts"][0]["state"] == "verified_current"
    argv[-1] = "table=codon"
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [argv]}))
    response = query("preflight", "--plan", plan)
    assert response["blocked"]
    assert not response["contracts"][0]["historical_generation_verified"]


def test_observation_fences_reject_concurrent_archive_changes_without_lock_writes(project):
    _, root, *_ = project
    code = f'''import sys
from pathlib import Path
sys.path.insert(0, {str(SUPPORT)!r})
from gene_family_output_store import GeneFamilyOutputStore, read_only_observation, ArchiveStoreError
root = Path({str(root)!r})
try:
    with read_only_observation():
        store = GeneFamilyOutputStore(root)
        store.artifacts("stat_branch")
        store.archive_root.mkdir()
        (store.archive_root / "index.epoch").write_text("changed")
except ArchiveStoreError:
    sys.exit(0)
sys.exit(1)
'''
    result = subprocess.run([sys.executable, "-c", code], text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert not (root / ".gg_store_locks").exists()


def test_directory_contract_verification_matches_execution(project):
    _, _, _, output, _, argv, plan = project
    output.unlink()
    output.mkdir()
    (output / "nested.tsv").write_text("nested output\n")
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    assert verify(project)["completion_state"] == "verified_declared_steps"
    assert query("preflight", "--plan", plan)["contracts"][0]["state"] == "verified_current"


def test_success_skip_exit_code_remains_unchanged(tmp_path):
    directory = tmp_path / "observations"
    result = cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution",
                 "--accept-exit-code", "8", "--", "bash", "-c", "exit 8")
    assert result.returncode == 8
    record = query("status", "--directory", directory)["records"][0]
    assert record["execution_accepted"]
    assert record["error_code"] is None
    assert record["completion_state"] == "unverified"


def test_unrelated_malformed_manifest_does_not_block_exact_family_verification(project):
    _, _, _, _, manifest, argv, _ = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    manifest.with_name("OG9999.summary_statistics.json").write_text("malformed unrelated record")
    assert verify(project)["completion_state"] == "verified_declared_steps"


def test_running_family_cannot_inherit_old_completed_outputs(project):
    _, root, _, _, _, argv, _ = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    code = f'''import sys
sys.path.insert(0, {str(SUPPORT)!r})
from gene_family_output_store import GeneFamilyOutputStore
GeneFamilyOutputStore({str(root)!r}).mark_family_state("OG0001", "running", "new-attempt")
'''
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0
    response = verify(project)
    assert response["analytical_state"] == "running"
    assert response["completion_state"] == "unverified"


def test_status_reports_new_contract_receipt_without_a_run_record_change(project, tmp_path):
    _, _, _, _, _, argv, _ = project
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--", "true").returncode == 0
    first = query("status", "--directory", directory)
    attempt = directory / first["records"][0]["attempt_id"]
    run_bytes = (attempt / "run.json").read_bytes()
    result = cli(PROVENANCE, "record", *argv, env={**os.environ, "GG_OBSERVATION_ATTEMPT_DIR": str(attempt)})
    assert result.returncode == 0
    assert (attempt / "run.json").read_bytes() == run_bytes
    response = query("status", "--directory", directory, "--since", first["next_cursor"])
    assert response["records"][0]["contract_evidence"][0]["step"] == "summary_statistics"


def test_archived_optional_only_legacy_artifact_is_reusable(project):
    workspace, root, _, output, manifest, argv, plan = project
    index = argv.index("--output")
    argv[index] = "--optional-output"
    count = workspace / "genecount.tsv"
    count.write_text("Orthogroup\tsp1\tTotal\nOG0001\t1\t1\n")
    assert cli(SUPPORT / "gene_family_output_store.py", "archive-family", "--root", root,
               "--mode", "orthogroup", "--genecount", count, "--family-id", "OG0001").returncode == 0
    assert not output.exists() and not manifest.exists()
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [argv]}))
    before = snapshot(workspace)
    assert query("preflight", "--plan", plan)["contracts"][0]["state"] == "legacy_reusable"
    assert snapshot(workspace) == before


def test_audit_stale_policy_reuse_is_not_exact_attempt_verification(project, tmp_path):
    _, _, _, _, _, argv, _ = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    changed = ["mode=b" if value == "mode=a" else value for value in argv]
    directory = tmp_path / "observations"
    result = cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution",
                 "--accept-exit-code", "1", "--", sys.executable, PROVENANCE,
                 "needs-run", *changed, "--stale-policy", "reuse")
    assert result.returncode == 1
    attempt = next(directory.iterdir())
    assert verify(project, "--attempt", attempt)["completion_state"] == "unverified"


def test_audit_identical_other_project_is_not_bound_to_attempt(project, tmp_path):
    workspace, _, _, _, _, argv, _ = project
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_gene_evolution", "--",
               sys.executable, PROVENANCE, "record", *argv).returncode == 0
    other = tmp_path / "other-workspace"
    shutil.copytree(workspace, other)
    result = query("verify", "--root", other / "output/orthogroup", "--workspace-root", other,
                   "--family-id", "OG0001", "--require-step", "summary_statistics",
                   "--attempt", next(directory.iterdir()))
    assert result["completion_state"] == "unverified"


def test_audit_optional_adoption_is_not_historical_proof(project):
    _, _, _, output, manifest, argv, plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    payload = json.loads(manifest.read_text())
    payload.pop("optional_outputs")
    manifest.write_text(json.dumps(payload))
    argv += ["--optional-output", "optional=" + str(output.with_name("optional.tsv"))]
    assert cli(PROVENANCE, "needs-run", *argv).returncode == 1
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [argv]}))
    assert query("preflight", "--plan", plan)["contracts"][0]["historical_generation_verified"] is False
    assert verify(project)["completion_state"] == "unverified"


def test_audit_absent_optional_directory_appearing_is_a_change(project):
    _, _, _, output, _, argv, _ = project
    optional = output.with_name("optional-directory")
    assert cli(PROVENANCE, "record", *argv, "--optional-output", f"optional={optional}").returncode == 0
    optional.mkdir()
    (optional / "data").write_text("new output")
    response = verify(project)
    assert response["completion_state"] == "unverified"
    assert response["contracts"][0]["error_code"] == "unexpected_optional_output"


def test_audit_missing_run_file_does_not_advance_cursor(tmp_path):
    directory = tmp_path / "observations"
    assert cli(OBSERVER, "--directory", directory, "--workflow", "gg_test", "--", "true").returncode == 0
    first = query("status", "--directory", directory)
    next(directory.glob("*/run.json")).unlink()
    response = query("status", "--directory", directory, "--since", first["next_cursor"])
    assert response["complete"] is False
    assert response["next_cursor"] is None
    assert response["removed"] == []


def test_audit_help_abbreviation_cannot_pollute_json(tmp_path):
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"schema": "genegalleon-preflight-plan-v1", "contracts": [["--he"]]}))
    result = cli(API, "preflight", "--plan", plan)
    assert result.returncode == 2
    assert json.loads(result.stdout)["error_code"] == "query_unavailable"


def test_audit_named_pipe_json_does_not_hang(tmp_path):
    fifo = tmp_path / "plan.json"
    os.mkfifo(fifo)
    result = subprocess.run([sys.executable, str(API), "preflight", "--plan", str(fifo)],
                            capture_output=True, text=True, timeout=3)
    assert result.returncode == 2
    assert json.loads(result.stdout)["error_code"] == "query_unavailable"


def test_audit_relative_contracts_can_be_inspected_from_another_cwd(project, tmp_path):
    workspace, _, _, _, _, argv, _ = project
    relative = [value.replace(str(workspace), "workspace") for value in argv]
    directory = tmp_path / "observations"
    result = subprocess.run([sys.executable, str(OBSERVER), "--directory", str(directory),
                             "--workflow", "gg_gene_evolution", "--", sys.executable,
                             str(PROVENANCE), "record", *relative], cwd=tmp_path, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert query("preflight", "--attempt", next(directory.iterdir()))["contracts"][0]["state"] == "verified_current"


def test_audit_failed_later_validation_replaces_success_receipt(project, tmp_path):
    _, _, _, _, manifest, argv, _ = project
    attempt = tmp_path / "observations" / ("a" * 32)
    env = {**os.environ, "GG_OBSERVATION_ATTEMPT_DIR": str(attempt)}
    assert cli(PROVENANCE, "record", *argv, env=env).returncode == 0
    manifest.write_text("malformed")
    assert cli(PROVENANCE, "needs-run", *argv, env=env).returncode == 2
    receipt = json.loads(next(attempt.glob("contract-*.json")).read_text())
    assert receipt["exit_code"] == 2


def test_audit_named_pipe_manifest_does_not_hang(project):
    _, _, _, _, manifest, _, plan = project
    manifest.parent.mkdir(parents=True)
    os.mkfifo(manifest)
    result = subprocess.run([sys.executable, str(API), "preflight", "--plan", str(plan)],
                            capture_output=True, text=True, timeout=3)
    response = json.loads(result.stdout)
    assert response.get("error_code") == "query_unavailable" or response["contracts"][0]["state"] == "unavailable"


@pytest.mark.parametrize("extra", ['"schema":"wrong",', '"extra":NaN,'])
def test_audit_ambiguous_json_is_rejected(project, extra):
    *_, plan = project
    plan.write_text("{" + extra + plan.read_text()[1:])
    result = cli(API, "preflight", "--plan", plan)
    assert result.returncode == 2
    assert json.loads(result.stdout)["error_code"] == "query_unavailable"


def test_audit_boolean_manifest_schema_cannot_verify(project):
    *_, manifest, argv, plan = project
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    payload = json.loads(manifest.read_text())
    payload["schema_version"] = True
    manifest.write_text(json.dumps(payload))
    assert verify(project)["completion_state"] == "unverified"
    result = cli(API, "preflight", "--plan", plan)
    assert result.returncode == 2
    assert json.loads(result.stdout)["error_code"] == "query_unavailable"


def paged_observations(tmp_path, count=3):
    directory = tmp_path / "observations"
    directory.mkdir()
    for index in range(count):
        identity = f"{index + 1:032x}"
        attempt = directory / identity
        attempt.mkdir()
        (attempt / "run.json").write_text(json.dumps({
            "schema": "genegalleon-observation-v1", "attempt_id": identity, "workflow": "gg_gene_evolution",
            "started_at_ns": 10, "finished_at_ns": 20, "accepted_exit_codes": [0],
            "execution_state": "exited", "execution_accepted": True, "exit_code": 0,
            "runtime": {"schema": "genegalleon-runtime-v1", "workflow": "gg_gene_evolution", "scheduler": {
                "GG_JOB_ID": "123", "GG_ARRAY_JOB_ID": "123", "GG_ARRAY_TASK_ID": str(index + 1)}}}))
    return directory


@pytest.mark.parametrize("count,options", [(0, []), (1, ["--page-size", "1"])], ids=["empty", "tiny-page"])
def test_status_startup_skips_unused_artifact_imports(tmp_path, count, options):
    root = paged_observations(tmp_path, count)
    before = snapshot(root)
    # Measure work, not elapsed time. A fresh interpreter must actually serve the query.
    result = subprocess.run([sys.executable, "-B", "-X", "importtime", str(API),
                             "status", "--directory", str(root), *options], text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    response = json.loads(result.stdout)
    assert response["complete"] and response["read_only"]
    assert response["inventory_count"] == len(response["records"]) == count
    assert snapshot(root) == before
    modules = {line.rsplit("|", 1)[-1].strip() for line in result.stderr.splitlines()
               if line.startswith("import time:")}
    assert {"metadata_store", "workflow_observation"} <= modules
    unused = {"artifact_provenance", "gene_family_output_store", "orthofinder_output_store",
              "producer_graph", "terminal_artifact_validation", "artifact_audit_runtime"}
    assert not (modules & unused)


def test_status_startup_library_import_ignores_callers_argv():
    code = """import sys
import workflow_api as api
assert api.provenance is sys.modules["artifact_provenance"]
assert api.read_only_observation is sys.modules["gene_family_output_store"].read_only_observation
assert api.validate_observation is sys.modules["artifact_audit_runtime"].validate_observation
"""
    result = subprocess.run([sys.executable, "-B", "-c", code, "status"], cwd=SUPPORT,
                            text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize("packed", [False, True])
def test_status_cli_fences_sources_after_read(tmp_path, monkeypatch, capsys, packed):
    monkeypatch.syspath_prepend(str(SUPPORT))
    import metadata_store
    import workflow_observation

    root = paged_observations(tmp_path, 1)
    run = next(root.glob("*/run.json"))
    if packed:
        metadata_store.pack(root, writers_stopped=True, delete_originals=True)
    read = workflow_observation.read_regular_json

    def read_then_change(path, limit):
        value = read(path, limit)
        if path == run:
            if packed:
                (root / (metadata_store.DATABASE + "-journal")).touch()
            else:
                path.write_text("{}")
        return value

    monkeypatch.setattr(workflow_observation, "read_regular_json", read_then_change)
    monkeypatch.setattr(sys, "argv", [str(API), "status", "--directory", str(root)])
    monkeypatch.setenv("GG_CONTENT_DIGEST_CACHE", str(tmp_path / "forbidden.sqlite3"))
    monkeypatch.setattr(sys, "dont_write_bytecode", False)
    with pytest.raises(SystemExit) as exit_status:
        runpy.run_path(str(API), run_name="__main__")
    assert exit_status.value.code == 2
    assert sys.dont_write_bytecode and "GG_CONTENT_DIGEST_CACHE" not in os.environ
    error = json.loads(capsys.readouterr().out)
    assert error["error_code"] == "query_unavailable"
    assert error["detail"] == ("Published metadata must be a closed, standalone SQLite database" if packed else
                               f"Path changed during observation; retry: {run}")


def test_status_cli_optimization_keeps_verify_archive_guard(project):
    workspace, root, *_ = project
    # A normal producer read against an existing archive would create namespace locks.
    (root / ".gg_store").mkdir()
    before = snapshot(workspace)
    response = verify(project, "--require-step", "status")
    assert [row["step"] for row in response["contracts"]] == ["summary_statistics", "status"]
    assert response["completion_state"] == "unverified"
    assert snapshot(workspace) == before


@pytest.fixture
def status_api(monkeypatch):
    monkeypatch.syspath_prepend(str(SUPPORT))
    import workflow_api
    return workflow_api


@pytest.mark.parametrize("paged", [False, True])
def test_attempt_inventory_scans_once_and_merges_live_and_packed(tmp_path, status_api, monkeypatch, capsys, paged):
    import metadata_store

    root = paged_observations(tmp_path, 2)
    mixed, packed = sorted(root.iterdir())
    error = {"schema": "genegalleon-observation-v1", "error_code": "archived"}
    (mixed / "error-z.json").write_text(json.dumps(error))
    (mixed / "error-a.json").write_text(json.dumps(error))
    (mixed / "unrelated.json").write_text("{}")
    metadata_store.pack(root, writers_stopped=True, delete_originals=True)
    packed.rmdir()
    (mixed / "error-a.json").write_text(json.dumps(dict(error, error_code="live")))
    (mixed / "error-m.json").write_text(json.dumps(dict(error, error_code="middle")))
    for name in (".error-hidden.json", "contract.json", "progress-x.json.tmp", "result-x.JSON", "error-no-extension"):
        (mixed / name).write_text("invalid")

    scans, lookups = [], []
    scandir, archived_children = os.scandir, status_api.archived_children

    def scan(directory):
        if directory in (root, mixed, packed):
            scans.append(directory)
        return scandir(directory)

    def children(directory, **kwargs):
        lookups.append(directory)
        assert kwargs["observe"] is status_api.provenance.observe_path
        return archived_children(directory, **kwargs)

    monkeypatch.setattr(os, "scandir", scan)
    monkeypatch.setattr(status_api, "archived_children", children)
    options = ["--page-size", "2"] if paged else []
    assert status_api.main(["status", "--directory", str(root), *options]) == 0
    response = json.loads(capsys.readouterr().out)
    assert scans == lookups == [root, mixed, packed] + ([root] if paged else [])
    assert response["complete"] and response["inventory_count"] == 2
    first, second = response["records"]
    assert [item["error_code"] for item in first["error_evidence"]] == ["live", "middle", "archived"]
    assert second["error_evidence"] == []


def test_attempt_inventory_defers_archived_paths_until_requested(tmp_path, status_api, monkeypatch):
    import metadata_store

    root = paged_observations(tmp_path, 1)
    attempt = next(root.iterdir())
    names = ["error-z.json", "contract-b.json", "contract-a-1.json", "error-a.json", "contract.json"]
    for name in names:
        (attempt / name).write_text("{}")
    metadata_store.pack(root, writers_stopped=True, delete_originals=True)
    attempt.rmdir()
    built = []
    join = type(attempt).__truediv__

    def track(parent, name):
        if parent == attempt and name in names:
            built.append(name)
        return join(parent, name)

    monkeypatch.setattr(type(attempt), "__truediv__", track)
    paths = status_api._attempt_inventory(attempt)
    assert not built
    errors = paths("error-")
    assert next(errors).name == "error-a.json"
    assert built == ["error-a.json"]
    assert [path.name for path in paths("contract-")] == ["contract-a-1.json", "contract-b.json"]
    assert built == ["error-a.json", "contract-a-1.json", "contract-b.json"]


def test_attempt_inventory_checks_late_keys_before_reporting_archive_overflow(tmp_path, status_api, monkeypatch):
    attempt = next(paged_observations(tmp_path, 1).iterdir())

    def children(directory, *, include_name, **kwargs):
        for index in range(10001):
            include_name(f"error-{index}.json")
        raise ValueError("Unsafe metadata key")

    monkeypatch.setattr(status_api, "archived_children", children)
    with pytest.raises(ValueError, match="Unsafe metadata key"):
        status_api.attempt_observation(attempt)


@pytest.mark.parametrize("prefix,limit,invalid", [
    ("error-", 10000, "invalid error observation"),
    ("contract-", 10000, "invalid contract observation"),
    ("progress-", 64, "unsupported step observation filename"),
    ("result-", 64, "unsupported step observation filename"),
])
@pytest.mark.parametrize("source", ["live", "packed", "mixed"])
def test_attempt_inventory_limits_and_duplicates(tmp_path, status_api, monkeypatch, prefix, limit, invalid, source):
    attempt = next(paged_observations(tmp_path, 1).iterdir())
    (attempt / f"{prefix}00000.json").write_text("{}")

    def entries():
        for index in range(live_count):
            name = f"{prefix}{index:05d}.json"
            yield SimpleNamespace(name=name, path=attempt / name)

    def children(directory, *, include_name=None, **kwargs):
        # Repeat the last live path in the archive, then supply the rest.
        for index in range(live_count - 1, count):
            name = f"{prefix}{index:05d}.json"
            if include_name is None or include_name(name):
                yield directory / name
                yield directory / name  # Repeated archive paths also count only once.

    monkeypatch.setattr(os, "scandir", lambda directory: contextlib.nullcontext(entries()))
    monkeypatch.setattr(status_api, "archived_children", children)
    # Exactly at the limit, validation must reach the malformed first file.
    for count, reason in [(limit, invalid), (limit + 1, "observation inventory exceeds configured bound")]:
        live_count = {"live": count, "packed": 1, "mixed": count // 2}[source]
        with pytest.raises(ValueError, match=reason):
            status_api.attempt_observation(attempt)


def test_attempt_inventory_validates_earlier_evidence_before_later_overflow(tmp_path, status_api, monkeypatch):
    attempt = next(paged_observations(tmp_path, 1).iterdir())
    (attempt / "error-bad.json").write_text("{}")
    (attempt / "contract-bad.json").write_text("{}")
    (attempt / "progress-live.json").write_text("{}")

    def children(directory, *, include_name=None, **kwargs):
        included = 0
        for index in range(1000):
            for name in (f"other-{index}.json", f"error-{index}.json.bak", f"progress-{index}.json"):
                if include_name is None or include_name(name):
                    included += 1
                    assert included <= 64  # 63 remaining slots and one extra to detect overflow.
                    yield directory / name

    monkeypatch.setattr(status_api, "archived_children", children)
    with pytest.raises(ValueError, match="invalid error observation"):
        status_api.attempt_observation(attempt)
    (attempt / "error-bad.json").unlink()
    with pytest.raises(ValueError, match="invalid contract observation"):
        status_api.attempt_observation(attempt)
    (attempt / "contract-bad.json").unlink()
    with pytest.raises(ValueError, match="observation inventory exceeds configured bound"):
        status_api.attempt_observation(attempt)


def test_inventory_names_counts_live_entries_before_merging_paths(tmp_path, status_api, monkeypatch):
    entries = [SimpleNamespace(name=name, path=tmp_path / name) for name in (
        "contract-b.json", "contract-b.json", ".contract-x.json", "contract-a.json.tmp", "other.json")]
    monkeypatch.setattr(os, "scandir", lambda directory: contextlib.nullcontext(entries))
    seen = []

    def children(directory, *, include_name=None, **kwargs):
        for name in ("other.json", "contract-a.json", "contract-a.json", "contract-b.json", "contract-c.txt"):
            seen.append(name)
            if include_name is None or include_name(name):
                yield directory / name

    monkeypatch.setattr(status_api, "archived_children", children)
    with pytest.raises(ValueError, match="observation inventory exceeds configured bound"):
        status_api.inventory(tmp_path, pattern="contract-", limit=1)
    assert not seen
    assert status_api.inventory(tmp_path, pattern="contract-", limit=2) == [
        tmp_path / "contract-a.json", tmp_path / "contract-b.json"]


def test_inventory_names_limits_archive_paths_but_validates_late_keys(tmp_path, status_api, monkeypatch):
    import metadata_store

    root = paged_observations(tmp_path, 12)
    attempts = sorted(root.iterdir())
    metadata_store.pack(root, writers_stopped=True, delete_originals=True)
    for path in attempts:
        path.rmdir()

    def children(directory, **kwargs):
        paths = metadata_store.archived_children(directory, **kwargs)
        assert len(paths) <= 6  # Allow at most one extra name to signal overflow.
        return paths

    monkeypatch.setattr(status_api, "archived_children", children)
    with pytest.raises(ValueError, match="observation inventory exceeds configured bound"):
        status_api.inventory(root, directories=True, limit=5)

    validate = metadata_store._validate_key

    def unsafe_last(key):
        return validate("../unsafe" if key == attempts[-1].name + "/run.json" else key)

    monkeypatch.setattr(metadata_store, "_validate_key", unsafe_last)
    with pytest.raises(ValueError, match="Unsafe metadata key"):
        status_api.inventory(root, directories=True, limit=5)


def test_paged_status_builds_only_selected_attempt_paths(tmp_path, status_api, monkeypatch, capsys):
    import metadata_store

    root = paged_observations(tmp_path, 24)
    attempts = sorted(root.iterdir())
    names = [path.name for path in attempts]
    metadata_store.pack(root, writers_stopped=True, delete_originals=True)
    for path in attempts[::2]:
        path.rmdir()
    (root / ".hidden").mkdir()
    (root / "unrelated").touch()
    argv = ["status", "--directory", str(root), "--page-size", "2", "--max-records", "24"]
    assert status_api.main(argv) == 0
    cursor = json.loads(capsys.readouterr().out)["next_cursor"]
    built = set()
    join = type(root).__truediv__

    def track(path):
        if path.parent == root and path.name in names:
            built.add(path.name)
        return path

    monkeypatch.setattr(status_api, "Path", lambda value: track(Path(value)))
    monkeypatch.setattr(type(root), "__truediv__", lambda parent, name: track(join(parent, name)))
    assert status_api.main([*argv, "--page-cursor", cursor]) == 0
    page = json.loads(capsys.readouterr().out)
    assert built == set(names[2:4])
    assert [row["attempt_id"] for row in page["records"]] == names[2:4]
    assert page["inventory_sha256"] == hashlib.sha256(json.dumps(names, separators=(",", ":")).encode()).hexdigest()

    cursor_payload = json.loads(base64.b64decode(cursor))
    cursor_payload["after"] = "f" * 32
    absent = base64.b64encode(json.dumps(cursor_payload).encode()).decode()
    assert status_api.main([*argv, "--page-cursor", absent]) == 2
    assert json.loads(capsys.readouterr().out)["error_code"] == "cursor_invalid"


def test_paged_status_preserves_inventory_and_bounds_cursors(tmp_path):
    directory = paged_observations(tmp_path)
    before = snapshot(directory)
    first = query("status", "--directory", directory, "--page-size", 2)
    assert len(first["records"]) == 2
    assert first["snapshot_complete"] is False
    assert len(first["next_cursor"]) < 1024
    second = query("status", "--directory", directory, "--page-size", 2, "--page-cursor", first["next_cursor"])
    assert second["inventory_sha256"] == first["inventory_sha256"]
    assert second["page_after"] == first["page_last"]
    assert second["inventory_count"] == 3
    assert second["snapshot_complete"] is True and second["next_cursor"] is None
    assert len(second["records"]) == 1
    assert snapshot(directory) == before


def test_paged_status_deltas_include_fingerprints_for_unchanged_records(tmp_path):
    directory = paged_observations(tmp_path)
    first = query("status", "--directory", directory, "--page-size", 512)
    known = tmp_path / "known.json"
    known.write_text(json.dumps({"schema": "genegalleon-status-known-v1", "root_identity": first["root_identity"],
                                 "records": dict(first["fingerprints"])}))
    unchanged = query("status", "--directory", directory, "--page-size", 512, "--known-records-file", known)
    assert unchanged["records"] == [] and unchanged["fingerprints"] == first["fingerprints"]
    target = directory / first["fingerprints"][0][0] / "run.json"
    record = json.loads(target.read_text())
    record["runtime"]["genegalleon_version"] = "changed"
    target.write_text(json.dumps(record))
    changed = query("status", "--directory", directory, "--page-size", 512, "--known-records-file", known)
    assert len(changed["records"]) == 1
    assert changed["records"][0]["attempt_id"] == record["attempt_id"]


def test_paged_cursor_reports_invalidation_for_changed_membership_and_root(tmp_path):
    directory = paged_observations(tmp_path)
    first = query("status", "--directory", directory, "--page-size", 1)
    other = tmp_path / "other"
    shutil.copytree(directory, other)
    for root, cursor in ((other, first["next_cursor"]), (directory, "broken")):
        result = cli(API, "status", "--directory", root, "--page-size", 1, "--page-cursor", cursor)
        assert result.returncode == 2 and json.loads(result.stdout)["error_code"] == "cursor_invalid"
    shutil.rmtree(directory / first["fingerprints"][0][0])
    result = cli(API, "status", "--directory", directory, "--page-size", 1, "--page-cursor", first["next_cursor"])
    assert json.loads(result.stdout)["error_code"] == "cursor_invalid"


def test_paged_status_does_not_treat_evidence_errors_as_cursor_errors(tmp_path):
    directory = paged_observations(tmp_path)
    target = next(directory.glob("*/run.json"))
    target.write_text("invalid evidence")
    result = cli(API, "status", "--directory", directory, "--page-size", 512)
    value = json.loads(result.stdout)
    assert result.returncode == 2 and value["complete"] is False
    assert value["error_code"] == "query_unavailable"


@pytest.mark.parametrize("mutation,code", [("membership", "cursor_invalid"), ("evidence", "query_unavailable")])
def test_paged_status_detects_mutations_during_read(tmp_path, status_api, monkeypatch, capsys, mutation, code):
    root = paged_observations(tmp_path, 1)
    target = next(root.iterdir()) / "error-live.json"
    target.write_text(json.dumps({"schema": "genegalleon-observation-v1", "error_code": "original"}))
    read_json = status_api.read_json

    def read_then_change(path):
        value = read_json(path)
        if path == target:
            if mutation == "membership":
                (root / ("f" * 32)).mkdir()
            else:
                target.write_text("{}")
        return value

    monkeypatch.setattr(status_api, "read_json", read_then_change)
    assert status_api.main(["status", "--directory", str(root), "--page-size", "1"]) == 2
    assert json.loads(capsys.readouterr().out)["error_code"] == code


def test_paged_status_measures_each_row_once_and_keeps_compact_fingerprints(tmp_path, status_api, monkeypatch, capsys):
    root = paged_observations(tmp_path, 2)
    dumps = json.dumps
    measurements = []

    def counted(value, **kwargs):
        if isinstance(value, dict) and "error_evidence" in value and "separators" not in kwargs:
            measurements.append(value["attempt_id"])
        return dumps(value, **kwargs)

    monkeypatch.setattr(json, "dumps", counted)
    assert status_api.main(["status", "--directory", str(root), "--page-size", "2"]) == 0
    page = json.loads(capsys.readouterr().out)
    assert measurements == [path.name for path in sorted(root.iterdir())]
    expected = []
    for row in page["records"]:
        compact = dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
        expected.append([row["attempt_id"], hashlib.sha256(compact).hexdigest()])
    assert page["fingerprints"] == expected


def test_paged_status_charges_exact_row_bytes_and_each_fingerprint(tmp_path, status_api, monkeypatch, capsys):
    root = paged_observations(tmp_path, 2)
    for attempt in root.iterdir():
        (attempt / "error-unicode.json").write_text('{"schema":"genegalleon-observation-v1","error_code":"é"}')
    command = ["status", "--directory", str(root)]
    argv = [*command, "--page-size", "2"]
    assert status_api.main(argv) == 0
    first = json.loads(capsys.readouterr().out)
    known = tmp_path / "known.json"
    known.write_text(json.dumps({"schema": "genegalleon-status-known-v1", "root_identity": first["root_identity"],
                                 "records": dict(first["fingerprints"][:1])}))
    argv += ["--known-records-file", str(known)]
    row = first["records"][1]
    size = len(json.dumps(row, sort_keys=True, allow_nan=False).encode())
    assert (status_api.MAX_JSON_BYTES, status_api.STATUS_PAGE_BYTES) == (8 * 1024**2, 12 * 1024**2)
    monkeypatch.setattr(status_api, "MAX_JSON_BYTES", size)
    monkeypatch.setattr(status_api, "STATUS_PAGE_BYTES", size + 2 * 256)
    assert status_api.main(argv) == 0
    exact = json.loads(capsys.readouterr().out)
    assert exact["records"] == [row] and exact["fingerprints"] == first["fingerprints"]
    assert exact["snapshot_complete"] and exact["next_cursor"] is None

    monkeypatch.setattr(status_api, "STATUS_PAGE_BYTES", size + 2 * 256 - 1)
    assert status_api.main(argv) == 0
    split = json.loads(capsys.readouterr().out)
    assert split["records"] == [] and split["fingerprints"] == first["fingerprints"][:1]
    assert status_api.main([*argv, "--page-cursor", split["next_cursor"]]) == 0
    assert json.loads(capsys.readouterr().out)["records"] == [row]

    # The unchanged first row must still pass validation even though only its fingerprint is charged.
    monkeypatch.setattr(status_api, "MAX_JSON_BYTES", size - 1)
    assert status_api.main([*command, "--page-size", "1", "--known-records-file", str(known)]) == 2
    error = json.loads(capsys.readouterr().out)
    assert error["error_code"] == "query_unavailable" and error["detail"] == "one attempt observation exceeds size bound"


def test_paged_status_has_a_payload_bound_independent_of_page_count(tmp_path):
    directory = paged_observations(tmp_path, 4)
    for path in directory.glob("*/run.json"):
        row = json.loads(path.read_text())
        row["runtime"]["fixture_setting"] = "x" * (4 * 1024 * 1024)
        path.write_text(json.dumps(row))
    first = query("status", "--directory", directory, "--page-size", 512)
    assert 0 < len(first["records"]) < 4
    assert len(json.dumps(first).encode()) < 16 * 1024 * 1024
    assert first["snapshot_complete"] is False
    second = query("status", "--directory", directory, "--page-size", 512, "--page-cursor", first["next_cursor"])
    assert len(first["records"]) + len(second["records"]) == 4
    assert second["snapshot_complete"] is True


def test_bounded_batch_matches_individual_verification_and_preserves_local_failures(project, tmp_path):
    workspace, root, _, output, _, argv, _ = project
    assert cli(PROVENANCE, 'record', *argv).returncode == 0
    other = [token.replace('OG0001', 'OG0002') if 'OG0001' in token else token for token in argv]
    second_output = Path(str(output).replace('OG0001', 'OG0002'))
    second_source = root / 'rooted_tree/OG0002_root.nwk'
    second_source.write_text('(A,B);\n')
    second_output.write_text(output.read_text())
    assert cli(PROVENANCE, 'record', *other).returncode == 0
    plan = tmp_path / 'batch.json'
    plan.write_text(json.dumps({'schema':'genegalleon-verify-batch-v1', 'requests':[
        {'family_id':'OG0001'}, {'family_id':'OG0002'}]}))
    before = snapshot(workspace)
    result = query('verify', '--root', root, '--workspace-root', workspace,
                   '--require-step', 'summary_statistics', '--batch-file', plan)
    assert [row['completion_state'] for row in result['results']] == ['verified_declared_steps'] * 2
    individual = verify(project)
    for row in (individual, result['results'][0]):
        row.pop('observed_at_ns')
    assert individual == result['results'][0]
    assert snapshot(workspace) == before
    second_output.write_text('changed\n')
    result = query('verify', '--root', root, '--workspace-root', workspace,
                   '--require-step', 'summary_statistics', '--batch-file', plan)
    assert [row['completion_state'] for row in result['results']] == ['verified_declared_steps', 'unverified']
    plan.write_text(json.dumps({'schema':'genegalleon-verify-batch-v1', 'requests':[{'family_id':'OG0001'}]*33}))
    assert cli(API, 'verify', '--root', root, '--workspace-root', workspace,
               '--require-step', 'summary_statistics', '--batch-file', plan).returncode == 2


def test_batch_final_fence_rejects_earlier_family_state_change(tmp_path, monkeypatch):
    import argparse
    sys.path.insert(0, str(SUPPORT))
    import workflow_api as api
    root = tmp_path / 'root'
    root.mkdir()
    states = {'OG0001':None, 'OG0002':None}
    def check(args):
        if args.family_id == 'OG0002':
            states['OG0001'] = {'status':'failed'}
        return {'family_observation':states[args.family_id]}
    monkeypatch.setattr(api, 'verify', check)
    monkeypatch.setattr(api.GeneFamilyOutputStore, 'family_observation', lambda self, family: states[family])
    with pytest.raises(ValueError, match='Logical audit source changed'):
        api.verify_many([argparse.Namespace(root=root, family_id=family) for family in states])


@pytest.mark.parametrize("change", ["none", "input", "output", "missing_manifest"])
def test_frozen_plot_observation_roundtrip_and_preflight_keep_strict_data_checks(tmp_path, observer_module, change):
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    tree, renderer, plot, manifest = [workspace / name for name in ("tree", "renderer", "plot", "manifest.json")]
    tree.write_text("(A:1,B:1);\n")
    renderer.write_text("old implementation")
    plot.write_text("old PDF")
    argv = ["--workspace-root", str(workspace), "--logical-root", str(workspace / "output"),
            "--manifest", str(manifest), "--step", "species_tree_dated_plot", "--family-id", "all_buscos",
            "--input", f"dated_tree={tree}", "--input", f"adapter={renderer}", "--output", f"plot={plot}",
            "--parameter", "engine=old", "--parameter", "branch_length_unit=Ma"]
    assert cli(PROVENANCE, "record", *argv).returncode == 0
    renderer.unlink()
    argv[argv.index("engine=old")] = "engine=new"
    argv += ["--frozen-plot", "--legacy-policy", "stop"]
    # Export the actual observation arguments, then replay through the public API.
    import importlib.util
    spec = importlib.util.spec_from_file_location("frozen_plot_provenance", PROVENANCE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    args = module.build_parser().parse_args(["needs-run", *argv])
    exported = observer_module.contract_arguments(args)
    assert "--frozen-plot" in exported
    if change == "input":
        tree.write_text("(A:2,B:2);\n")
    elif change == "output":
        plot.write_text("changed PDF")
    elif change == "missing_manifest":
        manifest.unlink()
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps(dict(schema="genegalleon-preflight-plan-v1", contracts=[exported])))
    before = snapshot(workspace)
    result = query("preflight", "--plan", plan)["contracts"][0]
    assert result["state"] == ("verified_current" if change == "none" else "blocked")
    assert result["runtime_exit_code"] == (1 if change == "none" else 3)
    if change in {"input", "output"}:
        assert result["error_code"] == ("inputs_changed" if change == "input" else "outputs_changed")
    assert cli(PROVENANCE, "needs-run", *exported, "--dry-run").returncode == result["runtime_exit_code"]
    assert snapshot(workspace) == before


@pytest.mark.parametrize('mutation', ['none', 'parser', 'output', 'missing_manifest'])
def test_reuse_plan_checks_recorded_inputs_even_when_output_is_unchanged(project, tmp_path, mutation):
    workspace, root, _, output, manifest, argv, _ = project
    parser = tmp_path / 'reconciliation_parser.py'
    parser.write_text('original parser\n')
    assert cli(PROVENANCE, 'record', *argv, '--input', f'reconciliation_parser_script={parser}').returncode == 0
    original_output = output.read_bytes()
    if mutation == 'parser':
        parser.write_text('updated parser\n')
    elif mutation == 'output':
        output.write_bytes(b'changed output\n')
    elif mutation == 'missing_manifest':
        manifest.unlink()
    before = snapshot(workspace)
    result = query('reuse-plan', '--root', root, '--workspace-root', workspace,
                   '--family-id', 'OG0001', '--require-step', 'summary_statistics')
    assert result['plan_schema'] == 'verified-family-reuse-v1'
    assert result['execution_authorized'] is False
    assert result['reusable_families'] == (['OG0001'] if mutation == 'none' else [])
    assert len(result['unverified_families']) == int(mutation != 'none')
    if mutation == 'parser':
        assert output.read_bytes() == original_output
        assert result['unverified_families'][0]['contracts'][0] == {
            'step': 'summary_statistics', 'state': 'unverified',
            'error_code': 'changed_input', 'detail': 'reconciliation_parser_script'}
    assert snapshot(workspace) == before


def test_batch_reuse_plan_keeps_current_families_and_is_bounded(project, tmp_path):
    workspace, root, _, output, _, argv, _ = project
    assert cli(PROVENANCE, 'record', *argv).returncode == 0
    plan = tmp_path / 'batch.json'
    requests = [{'family_id': 'OG0001'}, {'family_id': 'OG_missing'}]
    plan.write_text(json.dumps({'schema': 'genegalleon-verify-batch-v1', 'requests': requests}))
    result = query('reuse-plan', '--root', root, '--workspace-root', workspace,
                   '--batch-file', plan, '--require-step', 'summary_statistics')
    assert result['reusable_families'] == ['OG0001']
    assert [r['family_id'] for r in result['unverified_families']] == ['OG_missing']
    assert output.exists()
    plan.write_text(json.dumps({'schema': 'genegalleon-verify-batch-v1', 'requests': requests * 17}))
    assert cli(API, 'reuse-plan', '--root', root, '--workspace-root', workspace,
               '--batch-file', plan, '--require-step', 'summary_statistics').returncode == 2
