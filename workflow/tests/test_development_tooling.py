import json
import os
import re
import runpy
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest
from shell_static_helpers import REPO_ROOT

RUN_IN_RUNTIME = REPO_ROOT / "workflow" / "tests" / "run_in_runtime.sh"
SCHEMA_TOOL = REPO_ROOT / "workflow" / "support" / "entrypoint_config_schema.py"
VERSION_TOOL = REPO_ROOT / "workflow" / "support" / "bump_version.py"
BUILD_HASH_TOOL = REPO_ROOT / "container" / "scripts" / "compute_build_input_hash.sh"
RUNTIME_FRESHNESS_TOOL = REPO_ROOT / "container" / "scripts" / "check_runtime_freshness.sh"
FETCH_GIT_TOOL = REPO_ROOT / "container" / "scripts" / "fetch_git_repo.sh"
DOCKER_TO_SIF_TOOL = REPO_ROOT / "container" / "apptainer_from_docker.sh"
DOWNLOAD_URL_TOOL = REPO_ROOT / "container" / "scripts" / "download_url.sh"
SOURCE_SHA_VARS = (
    "KFU52_AMALGKIT_REPO_SHA",
    "KFU52_CDSKIT_REPO_SHA",
    "KFU52_CSUBST_REPO_SHA",
    "KFU52_NWKIT_REPO_SHA",
    "BUSCO_REPO_SHA",
    "PAML_REPO_SHA",
    "IQTREE_REPO_SHA",
    "ASTER_REPO_SHA",
    "LOCUSKIT_REPO_SHA",
    "KFTOOLS_REPO_SHA",
    "RKFTOOLS_REPO_SHA",
    "FASTK_REPO_SHA",
    "SMUDGEPLOT_REPO_SHA",
    "KMC_REPO_SHA",
    "GENOMESCOPE_REPO_SHA",
)


def _run(*args: str, env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        list(args),
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def test_generated_config_schema_matches_registry_and_effective_defaults():
    checked = _run("python", str(SCHEMA_TOOL), "--check")
    assert checked.returncode == 0, checked.stderr

    rendered = _run("python", str(SCHEMA_TOOL), "--format", "json")
    assert rendered.returncode == 0, rendered.stderr
    schema = json.loads(rendered.stdout)
    common = {item["name"]: item for item in schema["common_parameters"]}
    transcriptome = {
        item["name"]: item for item in schema["entrypoints"]["gg_transcriptome_generation_entrypoint.sh"]["parameters"]
    }

    assert common["GG_COMMON_BUSCO_LINEAGE"]["default"] == "eukaryota_odb12"
    assert transcriptome["assembly_method"]["default"] == "auto"
    assert transcriptome["assembly_method"]["environment"] == "GG_TRANSCRIPTOME_ASSEMBLY_METHOD"
    summary = {item["name"]: item for item in schema["entrypoints"]["gg_gene_summary_entrypoint.sh"]["parameters"]}
    assert summary["csubst_scan_candidate_sites_probability_column"]["default"] == "q_rate_enrichment_asymptotic_support_filtered"
    for parameter, default in [("csubst_scan_summary_min_unit_support", "2"),
                               ("csubst_scan_summary_min_lineage_support", "0"),
                               ("csubst_scan_candidate_sites_min_lineage_support", "0")]:
        assert summary[parameter]["default"] == default
        assert summary[parameter]["environment"] == "GG_GENE_SUMMARY_" + parameter.upper()


@pytest.fixture
def bump_repo(tmp_path: Path):
    shutil.copy2(REPO_ROOT / "dev", tmp_path / "dev")
    support = tmp_path / "workflow/support"
    support.mkdir(parents=True)
    shutil.copy2(VERSION_TOOL, support)
    return tmp_path


def _run_bump(repo: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["bash", "./dev", "bump", *args], cwd=repo, capture_output=True, text=True, timeout=5, check=False
    )


@pytest.mark.parametrize(("component", "expected"), [("major", "2.0.0"), ("minor", "1.3.0"), ("patch", "1.2.4")])
def test_dev_bump_previews_and_preserves_version_permissions(bump_repo, component, expected):
    version_file = bump_repo / "VERSION"
    version_file.write_text("1.2.3\n", encoding="utf-8")
    version_file.chmod(0o640)
    original = version_file.stat()

    preview = _run_bump(bump_repo, component, "--dry-run")
    assert preview.returncode == 0, preview.stderr
    assert preview.stdout == expected + "\n"
    assert version_file.read_text(encoding="utf-8") == "1.2.3\n"
    assert os.path.samestat(original, version_file.stat())

    updated = _run_bump(bump_repo, component)
    assert updated.returncode == 0, updated.stderr
    assert updated.stdout == expected + "\n"
    assert version_file.read_text(encoding="utf-8") == expected + "\n"
    assert not os.path.samestat(original, version_file.stat())
    assert stat.S_IMODE(version_file.stat().st_mode) == 0o640


def test_dev_bump_hidden_version_file(bump_repo):
    help_result = _run_bump(bump_repo, "--help")
    assert help_result.returncode == 0, help_result.stderr
    assert "--version-file" not in help_result.stdout
    marker = bump_repo / "custom version"
    marker.write_bytes(b"0.10.99\n")
    result = _run_bump(bump_repo, "patch", "--version-file", str(marker))
    assert result.returncode == 0, result.stderr
    assert result.stdout == "0.10.100\n"
    assert marker.read_bytes() == b"0.10.100\n"
    assert not (bump_repo / "VERSION").exists()


def _assert_bump_error(result, marker, reason):
    assert result.returncode == 2, result.stderr
    assert result.stdout == ""
    assert "Traceback" not in result.stderr
    assert str(marker) in result.stderr
    assert reason in result.stderr.lower()


@pytest.mark.parametrize("options", [(), ("--dry-run",)], ids=["update", "preview"])
@pytest.mark.parametrize("data", [
    b"", b"1.2", b"1.02.3\n", b"1.2.3-rc1\n", b"1.2.3\n4.5.6\n", b"1.2.\xff\n",
    "1\u0662.2.3".encode(), "1.2\uff13.3".encode(), "1.2.3\u0664".encode(),
])
def test_dev_bump_rejects_invalid_contents(bump_repo, data, options):
    marker = bump_repo / "VERSION"
    marker.write_bytes(data)
    original = marker.stat()
    result = _run_bump(bump_repo, "patch", *options)
    _assert_bump_error(result, marker, "utf-8" if b"\xff" in data else "major.minor.patch")
    assert os.path.samestat(original, marker.lstat())
    assert marker.read_bytes() == data
    assert not list(bump_repo.glob(".VERSION.*"))


@pytest.mark.parametrize("options", [(), ("--dry-run",)], ids=["update", "preview"])
@pytest.mark.parametrize("kind", ["missing", "directory", "fifo", "symlink", "dangling"])
def test_dev_bump_requires_regular_file(bump_repo, kind, options):
    marker = bump_repo / "custom version"
    target = bump_repo / "target"
    if kind == "directory":
        marker.mkdir()
    elif kind == "fifo":
        os.mkfifo(marker)
    elif kind in {"symlink", "dangling"}:
        if kind == "symlink":
            target.write_bytes(b"1.2.3\n")
        marker.symlink_to(target)
    original = marker.lstat() if kind != "missing" else None

    result = _run_bump(bump_repo, "patch", "--version-file", str(marker), *options)
    _assert_bump_error(result, marker, "no such file" if kind == "missing" else "regular file")
    if original is None:
        assert not os.path.lexists(marker)
    else:
        assert os.path.samestat(original, marker.lstat())
    if kind in {"symlink", "dangling"}:
        assert marker.readlink() == target
        if kind == "symlink":
            assert target.read_bytes() == b"1.2.3\n"
        else:
            assert not target.exists()


@pytest.mark.parametrize("failure", ["replace", "symlink", "rewrite", "chmod"])
def test_dev_bump_reports_failed_replacement_and_cleans_up(bump_repo, monkeypatch, capsys, failure):
    marker = bump_repo / "VERSION"
    marker.write_bytes(b"1.2.3\n")
    marker.chmod(0o640)
    # Make a same-size rewrite visible even on filesystems with coarse timestamps.
    os.utime(marker, (1_600_000_000, 1_600_000_000))
    original = marker.stat()
    target = bump_repo / "original"
    fchmod = os.fchmod

    def fail_replace(source, destination):
        raise PermissionError("replacement denied")

    def change_marker(fd, mode):
        fchmod(fd, mode)
        if failure == "symlink":
            marker.rename(target)
            marker.symlink_to(target)
        elif failure == "rewrite":
            marker.write_bytes(b"1.2.9\n")
        elif failure == "chmod":
            marker.chmod(0o600)

    if failure == "replace":
        monkeypatch.setattr(os, "replace", fail_replace)
    else:
        monkeypatch.setattr(os, "fchmod", change_marker)
    monkeypatch.setattr(sys, "argv", ["bump_version.py", "patch"])
    with pytest.raises(SystemExit) as exc:
        runpy.run_path(str(bump_repo / "workflow/support/bump_version.py"), run_name="__main__")
    captured = capsys.readouterr()
    assert exc.value.code == 2
    assert captured.out == ""
    assert "Traceback" not in captured.err
    assert str(marker) in captured.err
    if failure == "replace":
        assert "replacement denied" in captured.err
    elif failure == "symlink":
        assert "regular file" in captured.err
        assert marker.readlink() == target
    else:
        assert "version file changed during update" in captured.err
        current = marker.lstat()
        assert os.path.samestat(original, current)
        assert stat.S_IMODE(current.st_mode) == (0o600 if failure == "chmod" else 0o640)
    assert marker.read_bytes() == (b"1.2.9\n" if failure == "rewrite" else b"1.2.3\n")
    assert not list(bump_repo.glob(".VERSION.*"))


@pytest.mark.parametrize("image_id", ["sha256:" + "a" * 64, "", "invalid-id"])
def test_runtime_runner_dispatches_to_requested_docker_image(tmp_path: Path, image_id):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    docker_log = tmp_path / "docker.log"
    docker = bin_dir / "docker"
    docker.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        f"printf '%s\\n' \"$*\" >> {docker_log!s}\n"
        'case "${1:-}" in\n'
        "  info) exit 0 ;;\n"
        f'  image) [[ "${{2:-}}" == inspect ]] && printf "%s\\n" "{image_id}" && exit 0 ;;\n'
        "  run) exit 0 ;;\n"
        "esac\n"
        "exit 1\n",
        encoding="utf-8",
    )
    docker.chmod(docker.stat().st_mode | stat.S_IXUSR)
    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:/usr/bin:/bin",
            "GG_TEST_RUNTIME": "docker",
            "GG_CONTAINER_DOCKER_IMAGE": "local/genegalleon:test",
            "GG_RUNTIME_FRESHNESS": "off",
        }
    )

    completed = _run("bash", str(RUN_IN_RUNTIME), "python", "--version", env=env)

    calls = docker_log.read_text(encoding="utf-8")
    assert "image inspect --format {{.Id}} local/genegalleon:test" in calls
    if not image_id.startswith("sha256:"):
        assert completed.returncode != 0
        assert "invalid image identity" in completed.stderr
        assert "run " not in calls
        return
    assert completed.returncode == 0, completed.stderr
    assert f"--user {os.getuid()}:{os.getgid()}" in calls
    assert f"--volume {REPO_ROOT}:{REPO_ROOT}" in calls
    assert f"--workdir {REPO_ROOT} {image_id} python --version" in calls


@pytest.mark.parametrize("replace_at", ["freshness", "execution"])
def test_runtime_runner_executes_the_image_checked_before_a_tag_replacement(tmp_path, replace_at):
    root = tmp_path / "repo"
    runner = root / "workflow/tests/run_in_runtime.sh"
    runner.parent.mkdir(parents=True)
    shutil.copy2(RUN_IN_RUNTIME, runner)
    checker = root / "container/scripts/check_runtime_freshness.sh"
    checker.parent.mkdir(parents=True)
    checker.write_text(
        '#!/bin/bash\nset -euo pipefail\n'
        'case "$2" in\n'
        '  local/genegalleon:test) cat "$TAG_STATE" > "$CHECKED_IMAGE" ;;\n'
        '  "$ORIGINAL_IMAGE") printf "%s\\n" "$2" > "$CHECKED_IMAGE" ;;\n'
        '  *) exit 1 ;;\n'
        'esac\n'
        'if [[ "$REPLACE_AT" == freshness ]]; then printf "%s\\n" "$REPLACEMENT_IMAGE" > "$TAG_STATE"; fi\n'
    )
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    docker = bin_dir / "docker"
    docker.write_text(
        '#!/bin/bash\nset -euo pipefail\n'
        'case "$1" in\n'
        '  info) exit 0 ;;\n'
        '  image) [[ "$2" == inspect ]] || exit 1\n'
        '    if [[ "${3:-}" == --format ]]; then cat "$TAG_STATE"; fi\n'
        '    exit 0 ;;\n'
        '  run)\n'
        '    if [[ "$REPLACE_AT" == execution ]]; then printf "%s\\n" "$REPLACEMENT_IMAGE" > "$TAG_STATE"; fi\n'
        '    for arg in "$@"; do\n'
        '      case "$arg" in\n'
        '        local/genegalleon:test) cat "$TAG_STATE" > "$EXECUTED_IMAGE"; exit 0 ;;\n'
        '        "$ORIGINAL_IMAGE") printf "%s\\n" "$arg" > "$EXECUTED_IMAGE"; exit 0 ;;\n'
        '      esac\n'
        '    done\n'
        'esac\nexit 1\n'
    )
    docker.chmod(0o755)
    original = "sha256:" + "a" * 64
    state = tmp_path / "tag"
    state.write_text(original + "\n")
    checked, executed = tmp_path / "checked", tmp_path / "executed"
    env = os.environ | {
        "PATH": f"{bin_dir}:/usr/bin:/bin", "GG_TEST_RUNTIME": "docker",
        "GG_CONTAINER_DOCKER_IMAGE": "local/genegalleon:test", "GG_RUNTIME_FRESHNESS": "daily",
        "ORIGINAL_IMAGE": original, "REPLACEMENT_IMAGE": "sha256:" + "b" * 64,
        "TAG_STATE": str(state), "CHECKED_IMAGE": str(checked), "EXECUTED_IMAGE": str(executed),
        "REPLACE_AT": replace_at,
    }
    result = _run("bash", str(runner), "python", "--version", env=env)
    assert result.returncode == 0, result.stderr
    assert checked.read_text().strip() == original
    assert executed.read_text().strip() == original


@pytest.fixture
def dev_with_stubs(tmp_path, monkeypatch):
    dev = tmp_path / "dev"
    shutil.copy2(REPO_ROOT / "dev", dev)
    runner = tmp_path / "workflow" / "tests" / "run_in_runtime.sh"
    runner.parent.mkdir(parents=True)
    log = tmp_path / "dispatch"
    monkeypatch.setenv("DEV_DISPATCH_LOG", str(log))
    for script in (tmp_path / "gg_container_build_entrypoint.sh", runner):
        script.write_text('printf "%s\\n" "$0" "$@" > "$DEV_DISPATCH_LOG"\n')
    return dev, log


@pytest.mark.parametrize("command", ["build", "check"])
@pytest.mark.parametrize("flag", ["-h", "--help"])
def test_dev_local_help_does_not_dispatch(dev_with_stubs, command, flag):
    dev, log = dev_with_stubs
    result = _run("bash", str(dev), command, flag)
    assert not log.exists()
    assert result.returncode == 0, result.stderr
    assert f"Usage: bash ./dev {command}" in result.stdout


@pytest.mark.parametrize("command", ["lint", "version", "config-check", "config-schema"])
@pytest.mark.parametrize("args", [
    ("-h",), ("--help",), ("",), ("typo",), ("--help", "extra"), ("-h", "--help"),
    ("json", "extra"), ("markdown", "-h"), ("json", "markdown"),
])
def test_dev_local_usage_before_tools(dev_with_stubs, tmp_path, command, args):
    dev, log = dev_with_stubs
    for name in ("dirname", "lint-bash", "git", "ruff", "python3", "sed"):
        tool = tmp_path / name
        tool.write_text('#!/bin/sh\nprintf "%s\\n" "$0" "$@" >> "$DEV_DISPATCH_LOG"\nexit 1\n')
        tool.chmod(0o755)
    env = os.environ | {"PATH": str(tmp_path), "GG_LINT_BASH": str(tmp_path / "lint-bash")}
    result = _run(shutil.which("bash"), str(dev), command, *args, env=env)
    assert not log.exists(), log.read_text()
    usage = f"Usage: bash ./dev {command}"
    if command == "config-schema":
        usage += " [json|markdown]"
    if args in (("-h",), ("--help",)):
        assert result.returncode == 0, result.stderr
        assert result.stdout.startswith(usage)
        assert result.stderr == ""
    else:
        assert result.returncode == 2
        assert result.stdout == ""
        assert result.stderr.startswith(usage)


@pytest.mark.parametrize(("args", "expected"), [
    (("config-check",), ["--check"]),
    (("config-schema",), ["--format", "json"]),
    (("config-schema", "json"), ["--format", "json"]),
    (("config-schema", "markdown"), ["--format", "markdown"]),
])
def test_dev_config_dispatch(dev_with_stubs, tmp_path, monkeypatch, args, expected):
    dev, _ = dev_with_stubs
    python = tmp_path / "python3"
    python.write_text('#!/bin/sh\nprintf "%s\\n" "$@"\n')
    python.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    result = _run("bash", str(dev), *args)
    assert result.returncode == 0, result.stderr
    assert result.stderr == ""
    assert result.stdout.splitlines() == [str(tmp_path / "workflow/support/entrypoint_config_schema.py"), *expected]


def test_dev_version_prints_only_first_line(dev_with_stubs, tmp_path):
    dev, _ = dev_with_stubs
    (tmp_path / "VERSION").write_text("1.2.3\nsecond line\n")
    result = _run("bash", str(dev), "version")
    assert result.returncode == 0, result.stderr
    assert result.stderr == ""
    assert result.stdout == "1.2.3\n"


@pytest.mark.parametrize("args", [("--dry-run",), ("extra",), ("",), ("--help", "extra")])
def test_dev_build_rejects_arguments_before_dispatch(dev_with_stubs, args):
    dev, log = dev_with_stubs
    result = _run("bash", str(dev), "build", *args)
    assert not log.exists()
    assert result.returncode == 2
    assert "Usage: bash ./dev build" in result.stderr


@pytest.mark.parametrize(("args", "workers", "expected"), [
    ([], "", ["fast"]),
    (["--help", "extra"], "", ["--help", "extra"]),
    (["static", "-k", "one or two", "--help"], "3", ["static", "--workers", "3", "-k", "one or two", "--help"]),
])
def test_dev_check_forwards_suite_and_pytest_args(dev_with_stubs, args, workers, expected):
    dev, log = dev_with_stubs
    result = _run("bash", str(dev), "check", *args, env=os.environ | {"GG_PYTEST_WORKERS": workers})
    assert result.returncode == 0, result.stderr
    tests = dev.parent / "workflow" / "tests"
    assert log.read_text().splitlines() == [
        str(tests / "run_in_runtime.sh"), "python", str(tests / "run_checks.py"), *expected
    ]


@pytest.mark.parametrize("target", [None, "runtime"])
def test_dev_build_selects_development_unless_overridden(tmp_path, target):
    shutil.copy2(REPO_ROOT / "dev", tmp_path / "dev")
    (tmp_path / "gg_container_build_entrypoint.sh").write_text(
        'printf "%s %s %s %s\\n" "$BUILD_TARGET" "$IMAGE_SOURCE" "$IMAGE:$TAG" "$BUILD_SIF"\n'
    )
    env = os.environ.copy()
    env.pop("BUILD_TARGET", None)
    if target:
        env["BUILD_TARGET"] = target
    completed = _run("bash", str(tmp_path / "dev"), "build", env=env)
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == f"{target or 'development'} local local/genegalleon:dev 0"


@pytest.mark.parametrize("runtime", ["auto", "sif"])
@pytest.mark.parametrize("entrypoint", ["sif", "runtime", "dev"])
def test_validation_entrypoints_discover_versioned_hpc_runtime(tmp_path, runtime, entrypoint):
    package_root = tmp_path / "packages"
    engine = package_root / "apptainer" / "1.4.5" / "bin" / "apptainer"
    engine.parent.mkdir(parents=True)
    engine.write_text('#!/bin/bash\nprintf "%s\\n" "$@"\n')
    engine.chmod(0o755)
    sif = tmp_path / "genegalleon.sif"
    sif.touch()
    env = os.environ.copy()
    env.update({"PATH": "/usr/bin:/bin", "GENEGALLEON_SIF": str(sif), "GG_TEST_RUNTIME": runtime,
                "GG_CONTAINER_RUNTIME_PACKAGE_ROOT": str(package_root), "GG_CONTAINER_RUNTIME_LEGACY_DIR": str(tmp_path / "none"),
                "GG_RUNTIME_FRESHNESS": "off"})
    if entrypoint == "dev":
        command = ["bash", str(REPO_ROOT / "dev"), "check", "fast"]
    else:
        script = RUN_IN_RUNTIME if entrypoint == "runtime" else RUN_IN_RUNTIME.with_name("run_in_sif.sh")
        command = ["bash", str(script), "python", "--version"]
    completed = _run(*command, env=env)
    assert completed.returncode == 0, completed.stderr
    assert "--cleanenv\n" in completed.stdout
    assert str(sif) in completed.stdout
    assert "PYTHONDONTWRITEBYTECODE=1" in completed.stdout


def test_build_hash_ignores_import_and_editor_artifacts_but_tracks_copied_inputs(tmp_path):
    root = tmp_path / "repo"
    shutil.copytree(REPO_ROOT / "container", root / "container", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(REPO_ROOT / "workflow/support/treevis", root / "workflow/support/treevis")
    kernels = ("busco_kmer_distance.cpp", "rescue_protein_alignment.cpp")
    for name in kernels:
        relative = Path("workflow/support") / name
        shutil.copy2(REPO_ROOT / relative, root / relative)
    shutil.copy2(REPO_ROOT / ".dockerignore", root / ".dockerignore")
    tool = root / "container/scripts/compute_build_input_hash.sh"

    def compute():
        completed = _run("bash", str(tool), "--runtime", "2026-08-30")
        assert completed.returncode == 0, completed.stderr
        return completed.stdout

    before = compute()
    imported = _run("python3", "-c", "import importlib.util, sys; sys.dont_write_bytecode=False; sys.pycache_prefix=None; "
                    "s=importlib.util.spec_from_file_location('extract',sys.argv[1]); "
                    "s.loader.exec_module(importlib.util.module_from_spec(s))",
                    str(root / "container/scripts/list_build_inputs.py"))
    assert imported.returncode == 0, imported.stderr
    assert list((root / "container/scripts/__pycache__").glob("*.pyc"))
    (root / "container/env/.DS_Store").write_text("finder metadata")
    (root / "container/env/base.required.txt~").write_text("editor backup")
    editor_cache = root / "container/env/editor.swp/content.txt"
    editor_cache.parent.mkdir()
    editor_cache.write_text("ignored directory contents")
    (root / "container/scripts/not-copied-into-image.sh").write_text("not a Docker input")
    assert compute() == before
    (root / "container/env/new-untracked-input.txt").write_text("new runtime input")
    added = compute()
    assert added != before
    with (root / "container/env/base.required.txt").open("a") as handle:
        handle.write("\n# actual copied source edit\n")
    assert compute() != added
    staging = tmp_path / "native-context"
    staged = _run("python3", str(root / "container/scripts/list_build_inputs.py"),
                  "--stage-native-context", str(staging))
    assert staged.returncode == 0, staged.stderr
    assert (staging / "env/new-untracked-input.txt").is_file()
    assert (staging / "treevis/DESCRIPTION").is_file()
    for name in kernels:
        assert (staging / name).read_bytes() == (root / "workflow/support" / name).read_bytes()
    assert (staging / "source_branches.env").read_bytes() == (root / "container/source_branches.env").read_bytes()
    assert (staging / "pip-compatibility.requirements.txt").read_bytes() == (
        root / "container/pip-compatibility.requirements.txt"
    ).read_bytes()
    assert not list(staging.rglob("*.pyc"))
    assert not list(staging.rglob(".DS_Store"))
    assert not (staging / "scripts/not-copied-into-image.sh").exists()
    for name in kernels:
        before_kernel_edit = compute()
        with (root / "workflow/support" / name).open("a") as handle:
            handle.write("\n// copied kernel source edit\n")
        assert compute() != before_kernel_edit


def test_docker_context_excludes_the_same_generated_files_as_build_hash():
    patterns = set((REPO_ROOT / ".dockerignore").read_text().splitlines())
    assert {"**/__pycache__", "**/.pytest_cache", "**/.ruff_cache", "**/*.pyc", "**/*.pyo",
            "**/.DS_Store", "**/*.swp", "**/*.swo", "**/*~"} <= patterns


def test_build_input_hash_is_deterministic_and_tracks_version():
    env = os.environ.copy()
    env["GG_BUILD_VERSION"] = "1.2.3"
    first = _run("bash", str(BUILD_HASH_TOOL), "2026-08-26", env=env)
    second = _run("bash", str(BUILD_HASH_TOOL), "2026-08-26", env=env)
    assert first.returncode == second.returncode == 0
    assert re.fullmatch(r"[0-9a-f]{64}", first.stdout.strip())
    assert first.stdout == second.stdout

    env["GG_BUILD_VERSION"] = "1.2.4"
    changed = _run("bash", str(BUILD_HASH_TOOL), "2026-08-26", env=env)
    assert changed.returncode == 0
    assert changed.stdout != first.stdout

    env["GG_BUILD_VERSION"] = "1.2.3"
    next_security_epoch = _run("bash", str(BUILD_HASH_TOOL), "2026-08-27", env=env)
    assert next_security_epoch.returncode == 0
    assert next_security_epoch.stdout != first.stdout


def test_runtime_input_hash_tracks_runtime_content_but_not_release_metadata():
    env = os.environ.copy()
    env.update(
        {
            "GG_BUILD_VERSION": "1.2.3",
            "GG_BUILD_VCS_REF": "a" * 40,
            "KFU52_NWKIT_REPO_SHA": "b" * 40,
        }
    )
    first = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=env)
    assert first.returncode == 0, first.stderr
    assert re.fullmatch(r"[0-9a-f]{64}", first.stdout.strip())

    env["GG_BUILD_VERSION"] = "9.9.9"
    env["GG_BUILD_VCS_REF"] = "c" * 40
    metadata_changed = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=env)
    assert metadata_changed.returncode == 0, metadata_changed.stderr
    assert metadata_changed.stdout == first.stdout

    env["KFU52_NWKIT_REPO_SHA"] = "d" * 40
    upstream_changed = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=env)
    assert upstream_changed.returncode == 0, upstream_changed.stderr
    assert upstream_changed.stdout != first.stdout

    env["KFU52_NWKIT_REPO_SHA"] = "b" * 40
    next_security_epoch = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-28", env=env)
    assert next_security_epoch.returncode == 0, next_security_epoch.stderr
    assert next_security_epoch.stdout != first.stdout


def test_runtime_input_hash_is_platform_agnostic():
    env = os.environ.copy()
    env["GG_BUILD_PLATFORMS"] = "linux/amd64"
    amd64 = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=env)
    assert amd64.returncode == 0, amd64.stderr

    env["GG_BUILD_PLATFORMS"] = "linux/amd64,linux/arm64"
    multi_arch = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=env)

    assert multi_arch.returncode == 0, multi_arch.stderr
    assert multi_arch.stdout == amd64.stdout


@pytest.mark.parametrize("hash_args", [[], ["--runtime"]])
def test_build_hash_distinguishes_targets_but_ignores_build_parallelism(hash_args):
    env = os.environ.copy()
    env.pop("GG_BUILD_TARGET", None)
    env["BUILD_TARGET"] = "runtime"
    runtime = _run("bash", str(BUILD_HASH_TOOL), *hash_args, "2026-08-27", env=env)
    env["BUILD_TARGET"] = "development"
    development = _run("bash", str(BUILD_HASH_TOOL), *hash_args, "2026-08-27", env=env)
    assert runtime.returncode == development.returncode == 0
    assert development.stdout != runtime.stdout
    env["GG_BUILD_JOBS"] = "7"
    more_jobs = _run("bash", str(BUILD_HASH_TOOL), *hash_args, "2026-08-27", env=env)
    assert more_jobs.returncode == 0, more_jobs.stderr
    assert more_jobs.stdout == development.stdout


@pytest.mark.parametrize("target", ["runtime", "development"])
def test_docker_runtime_freshness_uses_exact_runtime_hash_and_fails_closed(tmp_path: Path, target: str):
    env = os.environ.copy()
    for index, variable in enumerate(SOURCE_SHA_VARS, start=1):
        env[variable] = f"{index:040x}"
    env.update(
        {
            "GG_BUILD_PLATFORMS": "linux/amd64",
            "GG_BUILD_VCS_REF": "runtime-test",
            "GG_BUILD_VERSION": "runtime-test",
            "GG_BUILD_TARGET": target,
        }
    )
    expected = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=env)
    assert expected.returncode == 0, expected.stderr
    busco_sha = env.pop("BUSCO_REPO_SHA")
    paml_sha = env.pop("PAML_REPO_SHA")
    iqtree_sha = env.pop("IQTREE_REPO_SHA")
    fastk_sha = env.pop("FASTK_REPO_SHA")
    smudgeplot_sha = env.pop("SMUDGEPLOT_REPO_SHA")
    kmc_sha = env.pop("KMC_REPO_SHA")
    genomescope_sha = env.pop("GENOMESCOPE_REPO_SHA")
    aster_sha = env.pop("ASTER_REPO_SHA")

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    docker = bin_dir / "docker"
    docker.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        'case "${1:-}" in\n'
        f"  image) printf '%s\\n' 'amd64|{expected.stdout.strip()}|2026-08-27|{target}' ;;\n"
        "  run)\n"
        "    printf 'source\\trevision\\n'\n"
        f"    printf 'BUSCO\\t%s\\n' '{busco_sha}'\n"
        f"    printf 'paml\\t%s\\n' '{paml_sha}'\n"
        f"    printf 'iqtree\\t%s\\n' '{iqtree_sha}'\n"
        f"    printf 'fastk\\t%s\\n' '{fastk_sha}'\n"
        f"    printf 'smudgeplot\\t%s\\n' '{smudgeplot_sha}'\n"
        f"    printf 'kmc\\t%s\\n' '{kmc_sha}'\n"
        f"    printf 'genomescope\\t%s\\n' '{genomescope_sha}'\n"
        f"    printf 'ASTER\\t%s\\n' '{aster_sha}'\n"
        "    ;;\n"
        "  *) exit 1 ;;\n"
        "esac\n",
        encoding="utf-8",
    )
    docker.chmod(docker.stat().st_mode | stat.S_IXUSR)
    env.update(
        {
            "PATH": f"{bin_dir}:/usr/bin:/bin",
            "GG_RUNTIME_FRESHNESS": "always",
            "GG_RUNTIME_FRESHNESS_CACHE_DIR": str(tmp_path / "cache"),
            # Freshness must use the image's target even if the caller requests
            # a different target for their next build.
            "GG_BUILD_TARGET": "development" if target == "runtime" else "runtime",
        }
    )

    current = _run("bash", str(RUNTIME_FRESHNESS_TOOL), "--docker", "local/test:dev", env=env)
    assert current.returncode == 0, current.stderr
    assert "matches the daily owned upstream snapshot" in current.stdout

    env["KFU52_NWKIT_REPO_SHA"] = "f" * 40
    stale = _run("bash", str(RUNTIME_FRESHNESS_TOOL), "--docker", "local/test:dev", env=env)
    assert stale.returncode == 1
    assert "runtime is stale" in stale.stderr
    assert expected.stdout.strip() in stale.stderr


@pytest.mark.parametrize(
    "scope,problem,key",
    [
        ("owned", "missing", "KFU52_NWKIT_REPO_SHA"),
        ("all", "missing", "BUSCO_REPO_SHA"),
        ("owned", "duplicate", "LOCUSKIT_REPO_SHA"),
        ("all", "duplicate", "KMC_REPO_SHA"),
        ("owned", "out-of-scope", "BUSCO_REPO_SHA"),
        ("all", "unknown", "UNKNOWN_REPO_SHA"),
        ("owned", "malformed", "KFU52_NWKIT_REPO_SHA"),
    ],
)
def test_docker_runtime_freshness_rejects_corrupt_daily_cache(tmp_path, scope, problem, key):
    # Exercise the resolver and runtime hash with a small, offline build context.
    scripts = tmp_path / "container/scripts"
    scripts.mkdir(parents=True)
    resolver = RUNTIME_FRESHNESS_TOOL.with_name("resolve_source_revisions.sh")
    for tool in (RUNTIME_FRESHNESS_TOOL, resolver, BUILD_HASH_TOOL):
        shutil.copy2(tool, scripts)
    shutil.copy2(REPO_ROOT / "container/source_branches.env", scripts.parent)
    (scripts / "list_build_inputs.py").write_text("print('container/source_branches.env')\n")
    (scripts / "python3").symlink_to(sys.executable)
    cache_dir = tmp_path / "cache"
    manifest_read = tmp_path / "manifest-read"
    revisions = {name: f"{i:040x}" for i, name in enumerate(SOURCE_SHA_VARS, start=1)}
    env = os.environ | revisions | {
        "PATH": f"{scripts}:/usr/bin:/bin",
        "GG_BUILD_TARGET": "runtime",
        "GG_RUNTIME_FRESHNESS": "daily",
        "GG_RUNTIME_FRESHNESS_SCOPE": scope,
        "GG_RUNTIME_FRESHNESS_CACHE_DIR": str(cache_dir),
        "MANIFEST_READ": str(manifest_read),
    }
    expected = _run("bash", str(scripts / BUILD_HASH_TOOL.name), "--runtime", "2026-08-27", env=env)
    assert expected.returncode == 0, expected.stderr
    # Include every source so a mistaken fallback could make the runtime look fresh.
    manifest = _run("bash", str(scripts / resolver.name), "--format", "tsv", env=env)
    assert manifest.returncode == 0, manifest.stderr
    env["MOCK_MANIFEST"] = manifest.stdout
    docker = scripts / "docker"
    docker.write_text(
        "#!/bin/bash\n"
        'case "$1" in\n'
        f"  image) echo 'amd64|{expected.stdout.strip()}|2026-08-27|runtime' ;;\n"
        '  run) touch "$MANIFEST_READ"; printf "%s" "$MOCK_MANIFEST" ;;\n'
        "  *) exit 1 ;;\n"
        "esac\n"
    )
    docker.chmod(0o755)
    if scope == "owned":
        env["BUSCO_REPO_SHA"] = "f" * 40  # Only the manifest should supply this revision.
    command = ("bash", str(scripts / RUNTIME_FRESHNESS_TOOL.name), "--docker", "local/test:dev")
    cold = _run(*command, env=env)
    assert cold.returncode == 0, cold.stderr
    assert manifest_read.exists() == (scope == "owned")
    manifest_read.unlink(missing_ok=True)

    (cache_file,) = cache_dir.glob("*.env")
    original = cache_file.read_text()
    row = f"{key}={revisions.get(key, 'a' * 40)}\n"
    if problem == "malformed":
        row = f"{key}=abc"  # Interrupted final record with no newline.
    assert (row in original) == (problem in {"missing", "duplicate"})
    cache_file.write_text(original.replace(row, "") if problem == "missing" else original + row)

    checked = _run(*command, env=env)
    assert checked.returncode == 1, checked.stdout + checked.stderr
    assert "runtime freshness cache" in checked.stderr
    assert problem in checked.stderr and key in checked.stderr
    assert str(cache_file) in checked.stderr
    assert "GG_RUNTIME_FRESHNESS=always" in checked.stderr
    assert not manifest_read.exists()


def test_docker_runtime_freshness_daily_cache_honors_one_off_revision_overrides(
    tmp_path: Path,
):
    base_env = os.environ.copy()
    for index, variable in enumerate(SOURCE_SHA_VARS, start=1):
        base_env[variable] = f"{index:040x}"
    base_env.update(
        {
            "GG_BUILD_PLATFORMS": "linux/amd64",
            "GG_BUILD_VCS_REF": "runtime-test",
            "GG_BUILD_VERSION": "runtime-test",
        }
    )
    base_hash = _run(
        "bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=base_env
    )
    assert base_hash.returncode == 0, base_hash.stderr

    override_env = base_env.copy()
    override_env["KFU52_NWKIT_REPO_SHA"] = "f" * 40
    override_hash = _run(
        "bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=override_env
    )
    assert override_hash.returncode == 0, override_hash.stderr
    assert override_hash.stdout != base_hash.stdout

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    docker = bin_dir / "docker"
    docker.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        '[[ "${1:-}" == image && "${2:-}" == inspect ]]\n'
        "printf 'amd64|%s|2026-08-27|runtime\\n' \"${MOCK_RUNTIME_HASH}\"\n",
        encoding="utf-8",
    )
    docker.chmod(docker.stat().st_mode | stat.S_IXUSR)
    shared = {
        "PATH": f"{bin_dir}:/usr/bin:/bin",
        "GG_RUNTIME_FRESHNESS": "daily",
        "GG_RUNTIME_FRESHNESS_SCOPE": "all",
        "GG_RUNTIME_FRESHNESS_CACHE_DIR": str(tmp_path / "cache"),
    }

    first_env = base_env.copy()
    first_env.update(shared)
    first_env["MOCK_RUNTIME_HASH"] = base_hash.stdout.strip()
    first = _run(
        "bash", str(RUNTIME_FRESHNESS_TOOL), "--docker", "local/test:dev", env=first_env
    )
    assert first.returncode == 0, first.stderr

    second_env = override_env.copy()
    second_env.update(shared)
    second_env["MOCK_RUNTIME_HASH"] = override_hash.stdout.strip()
    second = _run(
        "bash", str(RUNTIME_FRESHNESS_TOOL), "--docker", "local/test:dev", env=second_env
    )
    assert second.returncode == 0, second.stderr


def test_docker_runtime_freshness_daily_cache_honors_source_ref_overrides(
    tmp_path: Path,
):
    unresolved_env = os.environ.copy()
    for index, variable in enumerate(SOURCE_SHA_VARS, start=1):
        unresolved_env[variable] = f"{index:040x}"
    unresolved_env.pop("KFU52_NWKIT_REPO_SHA")
    unresolved_env.update(
        {
            "GG_BUILD_PLATFORMS": "linux/amd64",
            "GG_BUILD_VCS_REF": "runtime-test",
            "GG_BUILD_VERSION": "runtime-test",
            "KFU52_NWKIT_REPO_REF": "base",
        }
    )

    base_env = unresolved_env.copy()
    base_env["KFU52_NWKIT_REPO_SHA"] = "a" * 40
    base_hash = _run(
        "bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=base_env
    )
    assert base_hash.returncode == 0, base_hash.stderr

    override_unresolved_env = unresolved_env.copy()
    override_unresolved_env["KFU52_NWKIT_REPO_REF"] = "override"
    override_env = override_unresolved_env.copy()
    override_env["KFU52_NWKIT_REPO_SHA"] = "b" * 40
    override_hash = _run(
        "bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=override_env
    )
    assert override_hash.returncode == 0, override_hash.stderr
    assert override_hash.stdout != base_hash.stdout

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    git = bin_dir / "git"
    git.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        'if [[ "${1:-}" == "-C" && "${3:-}" == "rev-parse" ]]; then\n'
        "  printf '.git\\n'\n"
        "  exit 0\n"
        "fi\n"
        '[[ "${1:-}" == "ls-remote" && "${2:-}" == "--exit-code" ]]\n'
        'case "${4:-}" in\n'
        "  refs/heads/base) revision='" + "a" * 40 + "' ;;\n"
        "  refs/heads/override) revision='" + "b" * 40 + "' ;;\n"
        "  *) exit 1 ;;\n"
        "esac\n"
        "printf '%s\\t%s\\n' \"${revision}\" \"${4}\"\n",
        encoding="utf-8",
    )
    git.chmod(git.stat().st_mode | stat.S_IXUSR)
    docker = bin_dir / "docker"
    docker.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        '[[ "${1:-}" == image && "${2:-}" == inspect ]]\n'
        "printf 'amd64|%s|2026-08-27|runtime\\n' \"${MOCK_RUNTIME_HASH}\"\n",
        encoding="utf-8",
    )
    docker.chmod(docker.stat().st_mode | stat.S_IXUSR)
    shared = {
        "PATH": f"{bin_dir}:/usr/bin:/bin",
        "GG_RUNTIME_FRESHNESS": "daily",
        "GG_RUNTIME_FRESHNESS_SCOPE": "all",
        "GG_RUNTIME_FRESHNESS_CACHE_DIR": str(tmp_path / "cache"),
    }

    first_env = unresolved_env.copy()
    first_env.update(shared)
    first_env["MOCK_RUNTIME_HASH"] = base_hash.stdout.strip()
    first = _run(
        "bash", str(RUNTIME_FRESHNESS_TOOL), "--docker", "local/test:dev", env=first_env
    )
    assert first.returncode == 0, first.stderr

    second_env = override_unresolved_env.copy()
    second_env.update(shared)
    second_env["MOCK_RUNTIME_HASH"] = override_hash.stdout.strip()
    second = _run(
        "bash", str(RUNTIME_FRESHNESS_TOOL), "--docker", "local/test:dev", env=second_env
    )
    assert second.returncode == 0, second.stderr


def test_runtime_freshness_fallback_cache_is_private_and_scoped_by_uid(tmp_path: Path):
    env = os.environ.copy()
    for index, variable in enumerate(SOURCE_SHA_VARS, start=1):
        env[variable] = f"{index:040x}"
    env.update(
        {
            "GG_BUILD_VCS_REF": "runtime-test",
            "GG_BUILD_VERSION": "runtime-test",
            "GG_RUNTIME_FRESHNESS": "always",
            "GG_RUNTIME_FRESHNESS_SCOPE": "all",
        }
    )
    env.pop("GG_RUNTIME_FRESHNESS_CACHE_DIR", None)
    expected = _run("bash", str(BUILD_HASH_TOOL), "--runtime", "2026-08-27", env=env)
    assert expected.returncode == 0, expected.stderr

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    git = bin_dir / "git"
    git.write_text("#!/usr/bin/env bash\nexit 1\n", encoding="utf-8")
    git.chmod(git.stat().st_mode | stat.S_IXUSR)
    docker = bin_dir / "docker"
    docker.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        '[[ "${1:-}" == image && "${2:-}" == inspect ]]\n'
        f"printf 'amd64|{expected.stdout.strip()}|2026-08-27|runtime\\n'\n",
        encoding="utf-8",
    )
    docker.chmod(docker.stat().st_mode | stat.S_IXUSR)
    tmp_root = tmp_path / "shared-tmp"
    tmp_root.mkdir()
    env.update(
        {
            "PATH": f"{bin_dir}:/usr/bin:/bin",
            "TMPDIR": str(tmp_root),
        }
    )

    completed = _run(
        "bash", str(RUNTIME_FRESHNESS_TOOL), "--docker", "local/test:dev", env=env
    )

    assert completed.returncode == 0, completed.stderr
    private_parent = tmp_root / f"genegalleon_{os.getuid()}"
    assert private_parent.is_dir()
    assert stat.S_IMODE(private_parent.stat().st_mode) == 0o700
    assert any((private_parent / "gg-runtime-freshness").glob("*.env"))


def test_sif_runtime_identity_check_uses_embedded_exact_hash(tmp_path: Path):
    runtime_hash = "a" * 64
    engine = tmp_path / "singularity"
    engine.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        "[[ \"${1:-}\" == inspect && \"${2:-}\" == --json ]]\n"
        "printf '%s\\n' "
        f"'{{\"data\":{{\"attributes\":{{\"labels\":{{\"io.genegalleon.runtime-input\":\"{runtime_hash}\",\"io.genegalleon.security-refresh-epoch\":\"2026-08-27\",\"io.genegalleon.build-target\":\"runtime\"}}}}}}}}'\n",
        encoding="utf-8",
    )
    engine.chmod(engine.stat().st_mode | stat.S_IXUSR)
    env = os.environ.copy()
    env["GG_RUNTIME_FRESHNESS"] = "off"

    current = _run(
        "bash",
        str(RUNTIME_FRESHNESS_TOOL),
        "--sif",
        str(tmp_path / "runtime.sif"),
        "--engine",
        str(engine),
        "--expected-hash",
        runtime_hash,
        env=env,
    )
    assert current.returncode == 0, current.stderr
    assert f"has exact runtime input {runtime_hash}" in current.stdout

    stale = _run(
        "bash",
        str(RUNTIME_FRESHNESS_TOOL),
        "--sif",
        str(tmp_path / "runtime.sif"),
        "--engine",
        str(engine),
        "--expected-hash",
        "b" * 64,
        env=env,
    )
    assert stale.returncode == 1
    assert "runtime identity mismatch" in stale.stderr


def test_genome_annotation_core_can_load_helpers_without_running_the_workflow():
    core = REPO_ROOT / "workflow" / "core" / "gg_genome_annotation_core.sh"
    completed = _run(
        "bash",
        "-c",
        f'GG_CORE_SOURCE_ONLY=1 source "{core}"; '
        "declare -F resolve_species_file >/dev/null; "
        "declare -F gg_genome_annotation_main >/dev/null",
    )
    assert completed.returncode == 0, completed.stderr


def test_container_removes_notung_and_keeps_license_metadata():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    definition = (REPO_ROOT / "container" / "apptainer_local_build.def.template").read_text(encoding="utf-8")
    assert "notung" not in dockerfile.lower()
    assert "notung" not in definition.lower()
    assert 'org.opencontainers.image.licenses="MIT"' in dockerfile
    assert "org.opencontainers.image.licenses MIT" in definition


def test_container_image_rejects_invalid_input_hash_labels():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")

    assert '[[ "${BUILD_INPUT_HASH}" =~ ^[0-9a-f]{64}$ ]]' in dockerfile
    assert '[[ "${RUNTIME_INPUT_HASH}" =~ ^[0-9a-f]{64}$ ]]' in dockerfile


def test_fetch_git_repo_propagates_clone_failures_with_or_without_a_ref(tmp_path: Path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    git = bin_dir / "git"
    git.write_text("#!/usr/bin/env bash\nexit 1\n", encoding="utf-8")
    git.chmod(git.stat().st_mode | stat.S_IXUSR)
    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:/usr/bin:/bin",
            "FETCH_GIT_MAX_ATTEMPTS": "1",
            "FETCH_GIT_RETRY_SLEEP_SEC": "0",
        }
    )

    for suffix, repo_ref in (("default", ""), ("explicit", "main")):
        destination = tmp_path / suffix
        completed = _run(
            "bash",
            str(FETCH_GIT_TOOL),
            "invalid://repository",
            repo_ref,
            str(destination),
            env=env,
        )

        assert completed.returncode != 0
        assert "failed to fetch" in completed.stderr
        assert not destination.exists()


def test_source_archive_with_submodules_uses_complete_recursive_checkout(tmp_path: Path):
    real_git = shutil.which("git")
    assert real_git

    def git(directory, *arguments):
        return subprocess.check_output(
            [real_git, "-c", "protocol.file.allow=always", "-C", str(directory), *arguments],
            text=True, stderr=subprocess.PIPE,
        ).strip()

    dependency = tmp_path / "dependency"
    parent = tmp_path / "parent"
    for directory in (dependency, parent):
        directory.mkdir()
        git(directory, "init")
        git(directory, "config", "user.name", "Test")
        git(directory, "config", "user.email", "test@example.invalid")
    (dependency / "header.h").write_text("native submodule source\n")
    git(dependency, "add", ".")
    git(dependency, "commit", "-m", "dependency")
    git(parent, "submodule", "add", str(dependency), "3rd_party/dependency")
    git(parent, "commit", "-m", "parent")
    revision = git(parent, "rev-parse", "HEAD")
    archive = tmp_path / "source.tar.gz"
    git(parent, "archive", "--format=tar.gz", "--prefix=source/", "-o", str(archive), revision)
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    shutil.copy2(FETCH_GIT_TOOL, scripts / FETCH_GIT_TOOL.name)
    (scripts / "download_url.sh").write_text('#!/bin/bash\ncp "$TEST_SOURCE_ARCHIVE" "$2"\n')
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    shim = bin_dir / "git"
    shim.write_text(
        '#!/bin/bash\n'
        'if [[ "$1" == -C && "$3" == remote && "$4" == add ]]; then\n'
        '  exec "$TEST_REAL_GIT" -C "$2" remote add origin "$TEST_SOURCE_PARENT"\n'
        'fi\nexec "$TEST_REAL_GIT" "$@"\n'
    )
    shim.chmod(0o755)
    destination = tmp_path / "checkout"
    env = dict(os.environ, PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
               TEST_REAL_GIT=real_git, TEST_SOURCE_PARENT=str(parent), TEST_SOURCE_ARCHIVE=str(archive),
               GIT_ALLOW_PROTOCOL="file", FETCH_GIT_MAX_ATTEMPTS="1")
    result = _run("bash", str(scripts / FETCH_GIT_TOOL.name),
                  "https://github.com/example/source.git", revision, str(destination), env=env)
    assert result.returncode == 0, result.stderr
    assert "recursive git checkout required" in result.stderr
    assert git(destination, "rev-parse", "HEAD") == revision
    assert (destination / "3rd_party/dependency/header.h").read_text() == "native submodule source\n"


def test_docker_to_sif_conversion_preserves_existing_output_on_failure(tmp_path: Path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    engine = bin_dir / "apptainer"
    engine.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        '[[ "${1:-}" == build ]]\n'
        "printf 'partial\\n' > \"${2}\"\n"
        "exit 1\n",
        encoding="utf-8",
    )
    engine.chmod(engine.stat().st_mode | stat.S_IXUSR)
    output = tmp_path / "genegalleon.sif"
    output.write_text("known-good\n", encoding="utf-8")
    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:/usr/bin:/bin",
            "ENGINE": "apptainer",
            "OUT": str(output),
        }
    )

    completed = _run("bash", str(DOCKER_TO_SIF_TOOL), env=env)

    assert completed.returncode != 0
    assert output.read_text(encoding="utf-8") == "known-good\n"
    assert list(tmp_path.glob(".gg-sif-build.*")) == []


def test_sif_build_wrappers_publish_from_an_adjacent_staging_path():
    for relative_path in (
        "container/apptainer_from_docker.sh",
        "container/apptainer_local_build.sh",
    ):
        text = (REPO_ROOT / relative_path).read_text(encoding="utf-8")
        assert ".gg-sif-build.XXXXXX" in text
        assert '"${staged_out}"' in text
        assert 'mv -f -- "${staged_out}" "${OUT}"' in text
        assert 'build "${OUT}"' not in text


def test_download_url_preserves_existing_destination_when_transfers_fail(tmp_path: Path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "python3").symlink_to(sys.executable)
    for command_name in ("curl", "wget"):
        command = bin_dir / command_name
        command.write_text(
            "#!/usr/bin/env bash\n"
            "set -euo pipefail\n"
            "output=''\n"
            "previous=''\n"
            "for argument in \"$@\"; do\n"
            "  if [[ \"${previous}\" == -o || \"${previous}\" == -O ]]; then output=${argument}; fi\n"
            "  previous=${argument}\n"
            "done\n"
            "[[ -n \"${output}\" ]] && printf 'partial\\n' > \"${output}\"\n"
            "exit 1\n",
            encoding="utf-8",
        )
        command.chmod(command.stat().st_mode | stat.S_IXUSR)
    destination = tmp_path / "archive.tar.gz"
    destination.write_text("known-good\n", encoding="utf-8")
    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:/usr/bin:/bin",
            "DOWNLOAD_URL_MAX_ATTEMPTS": "1",
            "DOWNLOAD_URL_RETRY_DELAY_SEC": "0",
        }
    )

    completed = _run(
        "bash", str(DOWNLOAD_URL_TOOL), "https://invalid.example/archive", str(destination), env=env
    )

    assert completed.returncode != 0
    assert destination.read_text(encoding="utf-8") == "known-good\n"
    assert list(tmp_path.glob("archive.tar.gz.tmp.*")) == []


def test_host_lint_rejects_old_parser_before_parsing_scripts(tmp_path):
    old_bash = tmp_path / "bash-old"
    old_bash.write_text("#!/bin/sh\nexit 1\n")
    old_bash.chmod(0o755)
    result = _run("bash", str(REPO_ROOT / "dev"), "lint",
                  env=os.environ | {"GG_LINT_BASH": str(old_bash)})
    assert result.returncode == 2
    assert "requires Bash 4+" in result.stderr
    assert "unexpected EOF" not in result.stderr


def test_host_lint_checks_every_script_even_when_parser_reads_stdin(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    shutil.copyfile(REPO_ROOT / "dev", repo / "dev")
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    for name in ("a.sh", "b.sh"):
        (repo / name).write_text("echo ok\n")
    subprocess.run(["git", "-C", str(repo), "add", "a.sh", "b.sh"], check=True)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "parsed"
    parser = bin_dir / "parser"
    parser.write_text('#!/bin/sh\nif [ "$1" = -c ]; then exit 0; fi\ncat >/dev/null\nprintf "%s\n" "$2" >> "$LINT_LOG"\n')
    for name in ("ruff", "python3"):
        (bin_dir / name).write_text("#!/bin/sh\nexit 0\n")
    for path in bin_dir.iterdir():
        path.chmod(0o755)
    env = os.environ | {"GG_LINT_BASH": str(parser), "LINT_LOG": str(log),
                        "PATH": str(bin_dir) + os.pathsep + os.environ["PATH"]}
    result = subprocess.run(["bash", str(repo / "dev"), "lint"], env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert log.read_text().splitlines() == ["a.sh", "b.sh", "dev"]
    shutil.rmtree(repo / ".git")
    log.unlink()
    result = subprocess.run(["bash", str(repo / "dev"), "lint"], env=env, capture_output=True, text=True)
    assert result.returncode != 0
    assert not log.exists()
