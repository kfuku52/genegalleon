import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml
from shell_static_helpers import GITHUB_WORKFLOWS_DIR

REVIEWED_ACTIONS = {
    "actions/cache/restore",
    "actions/cache/save",
    "actions/checkout",
    "actions/create-github-app-token",
    "actions/download-artifact",
    "actions/setup-python",
    "actions/upload-artifact",
    "crazy-max/ghaction-github-runtime",
    "docker/build-push-action",
    "docker/login-action",
    "docker/setup-buildx-action",
    "oras-project/setup-oras",
    "r-lib/actions/setup-r",
}

SINGULARITY_CE_VERSION = "4.5.0"
SINGULARITY_CE_DEB_SHA256 = "85e6f7af5e7aad5b1bf28183ce333998bd37eb8f4769af352c47a5153f3373fb"
LOCAL_ACTIONS = {"./.github/actions/validate-sif"}


def validation_manifest():
    return json.loads(Path(__file__).with_name("validation_manifest.json").read_text())


def load_workflow(name: str) -> dict:
    path = GITHUB_WORKFLOWS_DIR / name
    workflow = yaml.load(path.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    for job in workflow.get("jobs", {}).values():
        expanded = []
        for step in job.get("steps", []):
            expanded.append(step)
            if step.get("uses") in LOCAL_ACTIONS:
                action_path = GITHUB_WORKFLOWS_DIR.parent.parent / step["uses"] / "action.yml"
                action = yaml.load(action_path.read_text(), Loader=yaml.BaseLoader)
                assert action["runs"]["using"] == "composite"
                expanded.extend(action["runs"]["steps"])
        job["steps"] = expanded
    return workflow


def workflow_steps(workflow: dict):
    for job in workflow.get("jobs", {}).values():
        yield from job.get("steps", [])


def named_step(job: dict, name: str) -> dict:
    matches = [step for step in job.get("steps", []) if step.get("name") == name]
    assert len(matches) == 1, f"Expected exactly one CI step named {name!r}"
    return matches[0]


def step_run(job: dict, name: str) -> str:
    return str(named_step(job, name).get("run", ""))


@pytest.mark.parametrize("workflow_name,job_name,step_name", [
    ("container-ghcr.yml", "prepare-build", "Resolve image tags"),
    ("release-sif.yml", "prepare-release", "Resolve release, image tags, and source revisions"),
])
@pytest.mark.parametrize("resolution_fails", [False, True])
def test_publish_preparation_forwards_one_complete_source_snapshot(
    tmp_path, workflow_name, job_name, step_name, resolution_fails,
):
    variables = (
        "KFU52_AMALGKIT_REPO_SHA", "KFU52_CDSKIT_REPO_SHA", "KFU52_CSUBST_REPO_SHA",
        "KFU52_NWKIT_REPO_SHA", "BUSCO_REPO_SHA", "PAML_REPO_SHA", "IQTREE_REPO_SHA", "ASTER_REPO_SHA",
        "LOCUSKIT_REPO_SHA", "KFTOOLS_REPO_SHA", "RKFTOOLS_REPO_SHA", "FASTK_REPO_SHA", "SMUDGEPLOT_REPO_SHA", "KMC_REPO_SHA", "GENOMESCOPE_REPO_SHA",
    )
    values = {variable: f"{index:040x}" for index, variable in enumerate(variables, start=1)}
    scripts = tmp_path / "container/scripts"
    scripts.mkdir(parents=True)
    resolver = scripts / "resolve_source_revisions.sh"
    resolver.write_text(
        "printf '%s\\n' " + " ".join(f"'{variable}={value}'" for variable, value in values.items())
        + f"\nexit {int(resolution_fails)}\n"
    )
    coverage = scripts / "check_env_coverage.sh"
    coverage.write_text("#!/bin/bash\nexit 0\n")
    coverage.chmod(0o755)
    (tmp_path / "VERSION").write_text("1.2.3\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    git = bin_dir / "git"
    git.write_text('#!/bin/bash\nif [[ "$1" == rev-list ]]; then printf "%040d\\n" 1; fi\nexit 0\n')
    git.chmod(0o755)
    output = tmp_path / "outputs"
    env = os.environ.copy()
    env.update({
        "PATH": f"{bin_dir}{os.pathsep}{env['PATH']}",
        "GITHUB_OUTPUT": str(output), "GITHUB_REPOSITORY_OWNER": "example",
        "GITHUB_REPOSITORY": "example/genegalleon", "GITHUB_SHA": "a" * 40,
        "GITHUB_EVENT_NAME": "release", "RELEASE_EVENT_TAG": "v1.2.3",
        "SECURITY_REFRESH_EPOCH": "2026-08-31",
    })
    job = load_workflow(workflow_name)["jobs"][job_name]
    if workflow_name == "container-ghcr.yml":
        github_env = tmp_path / "github_env"
        env["GITHUB_ENV"] = str(github_env)
        step = step_run(job, "Resolve moving source revisions")
        resolved = subprocess.run(["bash", "-c", step], cwd=tmp_path, env=env, capture_output=True, text=True)
        if resolution_fails:
            assert resolved.returncode != 0
            assert not github_env.exists()
            return
        assert resolved.returncode == 0, resolved.stderr
        exported = dict(line.split("=", 1) for line in github_env.read_text().splitlines())
        assert exported == values
        env.update(exported)
        resolver.unlink()  # Tag calculation must use the preflight snapshot.

    step = step_run(job, step_name)
    completed = subprocess.run(["bash", "-c", step], cwd=tmp_path, env=env, capture_output=True, text=True)
    if resolution_fails:
        assert completed.returncode != 0
        assert not output.exists()
    else:
        assert completed.returncode == 0, completed.stderr
        actual = dict(line.split("=", 1) for line in output.read_text().splitlines())
        for variable, value in values.items():
            assert actual[variable.removeprefix("KFU52_").lower()] == value


def assert_pinned_singularity_runtime(step: dict) -> None:
    run = str(step.get("run", ""))
    env = step.get("env", {})

    assert env["SINGULARITY_CE_VERSION"] == SINGULARITY_CE_VERSION
    assert env["SINGULARITY_CE_DEB_SHA256"] == SINGULARITY_CE_DEB_SHA256
    assert "releases/download/v${SINGULARITY_CE_VERSION}" in run
    assert 'deb_name="singularity-ce_${SINGULARITY_CE_VERSION}-noble_amd64.deb"' in run
    assert "sha256sum --check --strict" in run
    assert 'apt-get install -y "${deb_path}"' in run
    assert "apt-get install -y singularity-container" not in run
    assert 'installed_version="$(singularity version)"' in run
    assert 'expected_version="${SINGULARITY_CE_VERSION}-noble"' in run
    assert '"${installed_version}" != "${expected_version}"' in run


def test_workflows_pin_all_actions_to_reviewed_full_commit_shas():
    uses = {
        step["uses"]
        for path in sorted(GITHUB_WORKFLOWS_DIR.glob("*.yml"))
        for step in workflow_steps(load_workflow(path.name))
        if "uses" in step
    }

    assert uses
    for value in uses:
        if value in LOCAL_ACTIONS:
            continue
        action, separator, revision = value.rpartition("@")
        assert separator == "@", f"Action reference lacks a revision: {value}"
        assert action in REVIEWED_ACTIONS, f"Unreviewed action reference: {value}"
        assert re.fullmatch(r"[0-9a-f]{40}", revision), f"Action is not pinned to a full SHA: {value}"
    for action in REVIEWED_ACTIONS:
        assert any(value.startswith(f"{action}@") for value in uses)


def test_workflows_pin_x64_jobs_to_ubuntu_2404():
    workflow_text = "\n".join(path.read_text(encoding="utf-8") for path in sorted(GITHUB_WORKFLOWS_DIR.glob("*.yml")))

    assert "ubuntu-latest" not in workflow_text
    assert "runs-on: ubuntu-24.04" in workflow_text


def test_workflows_limit_github_token_permissions_by_default():
    tests = load_workflow("tests.yml")
    container = load_workflow("container-ghcr.yml")
    release = load_workflow("release-sif.yml")

    assert tests["permissions"] == {"contents": "read"}
    assert container["permissions"] == {"contents": "read"}
    assert release["permissions"] == {"contents": "read"}
    assert container["jobs"]["prepare-build"]["permissions"] == {
        "contents": "read",
        "packages": "read",
    }
    assert container["jobs"]["build-and-push"]["permissions"] == {
        "contents": "read",
        "packages": "write",
    }
    assert container["jobs"]["publish-manifest"]["permissions"] == {
        "contents": "read",
        "packages": "write",
    }
    assert release["jobs"]["build-platform"]["permissions"] == {
        "contents": "read",
        "packages": "write",
    }
    assert release["jobs"]["publish-manifest-and-sif"]["permissions"] == {
        "contents": "write",
        "packages": "write",
    }


def test_tests_workflow_avoids_duplicate_branch_push_and_pull_request_runs():
    workflow = load_workflow("tests.yml")
    triggers = workflow["on"]

    assert triggers["push"]["branches"] == ["main"]
    assert "pull_request" in triggers
    assert "workflow_dispatch" in triggers
    # Default-branch/manual builds retain progress through repeated pushes.
    # First attempts and PR retries retain repository/ref coalescing. Trusted
    # exact-run retries must be independent of both later pushes and each other.
    concurrency = workflow["concurrency"]
    assert concurrency["cancel-in-progress"] == "${{ github.event_name == 'pull_request' }}"
    assert "github.event.pull_request.head.repo.full_name || github.repository" in concurrency["group"]
    assert "github.event.pull_request.head.ref || github.ref_name" in concurrency["group"]
    assert "github.event_name != 'pull_request' && github.run_attempt > 1" in concurrency["group"]
    assert "format('retry-{0}', github.run_id)" in concurrency["group"]
    assert workflow["permissions"] == {"contents": "read"}


def test_workflow_run_blocks_do_not_interpolate_untrusted_event_data():
    unsafe_expression = re.compile(r"\$\{\{\s*(?:github\.event\.|github\.head_ref\b|inputs\.)")
    offenders = []
    for path in sorted(GITHUB_WORKFLOWS_DIR.glob("*.yml")):
        for step in workflow_steps(load_workflow(path.name)):
            run = str(step.get("run", ""))
            if unsafe_expression.search(run):
                offenders.append(f"{path.name}: {step.get('name', '<unnamed>')}")

    assert offenders == []


def test_dependabot_updates_pinned_github_actions():
    dependabot_path = GITHUB_WORKFLOWS_DIR.parent / "dependabot.yml"
    config = yaml.load(dependabot_path.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)

    github_actions = [update for update in config["updates"] if update.get("package-ecosystem") == "github-actions"]
    assert len(github_actions) == 1
    assert github_actions[0]["directory"] == "/"
    assert github_actions[0]["schedule"]["interval"] == "weekly"

    pip_updates = [update for update in config["updates"] if update.get("package-ecosystem") == "pip"]
    assert len(pip_updates) == 1
    assert pip_updates[0]["directory"] == "/workflow/tests"
    assert pip_updates[0]["ignore"] == [
        {"dependency-name": "numpy", "versions": [">=2"]},
        {"dependency-name": "matplotlib", "versions": [">=3.11"]},
    ]


def test_immutable_image_tags_fingerprint_resolved_upstream_sources():
    workflow_steps_by_name = {
        "container-ghcr.yml": (
            "prepare-build",
            "Resolve image tags",
            "publish-manifest",
            "Create and push multi-arch manifest",
        ),
        "release-sif.yml": (
            "prepare-release",
            "Resolve release, image tags, and source revisions",
            "publish-manifest-and-sif",
            "Create and push multi-arch release manifest",
        ),
    }
    for workflow_name, (metadata_job, metadata_step, publish_job, publish_step) in workflow_steps_by_name.items():
        jobs = load_workflow(workflow_name)["jobs"]
        metadata_run = step_run(jobs[metadata_job], metadata_step)
        publish_run = step_run(jobs[publish_job], publish_step)

        assert 'repo_name="$(basename "${GITHUB_REPOSITORY}" | tr \'[:upper:]\' \'[:lower:]\')"' in metadata_run
        assert 'source_revision_hash="$(' in metadata_run
        assert "| sha256sum | cut -c1-12" in metadata_run
        assert 'immutable_tag="${date_tag}-${short_sha}-${source_revision_hash}"' in metadata_run
        assert 'imagetools inspect --raw "${IMAGE}:${IMMUTABLE_TAG}"' in publish_run
        assert "imagetools create --dry-run --progress=none" in publish_run
        assert "planned_fingerprint" in publish_run
        assert "existing_fingerprint" in publish_run
        assert "already matches the planned manifest; reusing it" in publish_run
        assert "Refusing to overwrite immutable image tag with different content" in publish_run


def test_published_build_cache_excludes_intermediate_layers():
    jobs = load_workflow("container-ghcr.yml")["jobs"]
    build = named_step(jobs["build-and-push"], "Build and push platform image by digest")["with"]
    assert build["cache-to"] == "type=inline"
    assert build["cache-from"].splitlines() == [
        "type=registry,ref=${{ needs.prepare-build.outputs.image }}:latest",
        "type=gha,scope=container-${{ steps.platform.outputs.pair }}",
    ]


@pytest.mark.parametrize(
    ("event", "last_full", "api_mode", "expected"),
    [
        ("push", "initial", "ok", "1"),
        ("push", "code", "ok", "0"),
        ("push", "code", "skipped", "1"),
        ("push", "code", "newest_skipped", "1"),
        ("push", "code", "unavailable", "1"),
        ("push", "code", "jobs_unavailable", "1"),
        ("pull_request", "initial", "unavailable", "1"),
        ("pull_request", "code", "unavailable", "0"),
        ("workflow_dispatch", "code", "unavailable", "1"),
    ],
)
def test_runtime_selection_preserves_coalesced_code_changes(
    tmp_path, event, last_full, api_mode, expected
):
    job = load_workflow("tests.yml")["jobs"]["runtime-change-filter"]
    assert job["permissions"] == {"contents": "read", "actions": "read"}
    script = step_run(job, "Detect container-runtime changes")
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    for key, value in (("user.name", "Test"), ("user.email", "test@example.invalid")):
        subprocess.run(["git", "-C", str(repo), "config", key, value], check=True)
    commits = {}
    for label, path in (
        ("initial", ".dockerignore"), ("code", "workflow/changed.sh"), ("docs", "README.md")
    ):
        target = repo / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(label + "\n")
        subprocess.run(["git", "-C", str(repo), "add", path], check=True)
        subprocess.run(["git", "-C", str(repo), "commit", "-qm", label], check=True)
        commits[label] = subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True
        ).strip()
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    gh = fake_bin / "gh"
    gh.write_text("""#!/usr/bin/env python3
import os
import sys
mode = os.environ['FAKE_API_MODE']
endpoint = sys.argv[2]
if mode == 'unavailable' or (mode == 'jobs_unavailable' and '/jobs?' in endpoint):
    sys.exit(1)
if '/workflows/' in endpoint:
    print('7\\t' + os.environ['FAKE_LAST_FULL'])
    if mode == 'newest_skipped':
        print('6\\t' + os.environ['FAKE_INITIAL'])
else:
    skipped = mode == 'skipped' or (mode == 'newest_skipped' and '/7/' in endpoint)
    print('false' if skipped else 'true')
""")
    gh.chmod(0o755)
    output = tmp_path / "output"
    env = dict(os.environ, PATH=f"{fake_bin}:{os.environ['PATH']}", EVENT_NAME=event,
               BASE_SHA=commits[last_full] if event == "pull_request" else commits["code"],
               GITHUB_REPOSITORY="example/project", GITHUB_REF_NAME="main",
               GITHUB_SHA=commits["docs"], GITHUB_OUTPUT=str(output),
               FAKE_API_MODE=api_mode, FAKE_LAST_FULL=commits[last_full],
               FAKE_INITIAL=commits["initial"])
    subprocess.run(["bash", "-c", script], cwd=repo, env=env, check=True,
                   capture_output=True, text=True)
    assert output.read_text().strip() == f"should_run={expected}"


def test_sif_runtime_validation_reuses_only_an_exact_runtime_image_or_builds_current():
    jobs = load_workflow("tests.yml")["jobs"]
    sif_job = jobs["prepare-sif"]
    runtime_input = step_run(sif_job, "Resolve exact validation runtime input")
    restore_step = named_step(sif_job, "Restore exact validation SIF")
    selection_step = named_step(sif_job, "Select published or local validation image")
    build_run = step_run(sif_job, "Build current GeneGalleon image")
    build_step = named_step(sif_job, "Build current GeneGalleon image")
    conversion_run = step_run(sif_job, "Build validation SIF from current image")
    identity_run = step_run(sif_job, "Verify exact validation SIF identity")
    save_step = named_step(sif_job, "Save validated SIF by exact runtime input")

    assert "resolve_source_revisions.sh" in runtime_input
    assert "--scope all" in runtime_input
    assert "compute_build_input_hash.sh" in runtime_input
    assert "--runtime" in runtime_input
    assert restore_step["uses"].startswith("actions/cache/restore@")
    assert "steps.runtime-input.outputs.value" in restore_step["with"]["key"]
    assert "io.genegalleon.runtime-input" in selection_step["run"]
    assert "io.genegalleon.build-target" in selection_step["run"]
    assert "io.genegalleon.security-refresh-epoch" in selection_step["run"]
    assert "--expected-value" in selection_step["run"]
    assert "check_published_build_input.py" in selection_step["run"]
    assert "IMAGE_SOURCE=local" in build_run
    assert "IMAGE=local/genegalleon" in build_run
    assert "TAG=ci" in build_run
    assert "MODE=load" in build_run
    assert "bash ./gg_container_build_entrypoint.sh" in build_run
    assert "validation-image.outputs.source == 'local'" in build_step["if"]
    assert build_step["env"]["CACHE_FROM"].splitlines() == [
        "type=registry,ref=${{ steps.runtime-input.outputs.published_image }}:latest",
        "type=gha,scope=container-linux-amd64",
    ]
    assert "type=gha,mode=min,scope=container-linux-amd64" in build_step["env"]["CACHE_TO"]
    assert "event_name != 'pull_request'" in build_step["env"]["CACHE_TO"]
    assert named_step(sif_job, "Expose GitHub runtime for BuildKit cache")["uses"].startswith(
        "crazy-max/ghaction-github-runtime@"
    )
    assert "source_type=docker-daemon" in conversion_run
    assert "source_type=docker" in conversion_run
    assert 'SOURCE="${source_type}"' in conversion_run
    assert "steps.validation-image.outputs.source" in conversion_run
    assert "check_runtime_freshness.sh" in identity_run
    assert "--expected-hash" in identity_run
    assert "steps.runtime-input.outputs.value" in identity_run
    assert save_step["uses"].startswith("actions/cache/save@")
    assert save_step["with"]["key"] == "${{ steps.sif-cache.outputs.cache-primary-key }}"
    assert "github.event_name != 'pull_request'" in save_step["if"]


def test_sif_runtime_validation_starts_after_fast_preflight_guards():
    sif_job = load_workflow("tests.yml")["jobs"]["prepare-sif"]

    assert set(sif_job["needs"]) == {
        "python-smoke",
        "runtime-change-filter",
        "shell-static",
    }
    assert "runtime-change-filter.outputs.should_run == '1'" in sif_job["if"]


def test_sif_runtime_validation_builds_current_dependency_corrected_runtime():
    workflow = load_workflow("tests.yml")
    sif_job = workflow["jobs"]["prepare-sif"]
    validation = named_step(sif_job, "Prepare exact SIF once")

    assert validation["with"] == {
        "validation-suite": "prepare",
        "prepared-runtime-input": (
            "${{ github.event_name == 'workflow_dispatch' && inputs.cached_runtime_input || '' }}"
        ),
    }
    snapshot = workflow["on"]["workflow_dispatch"]["inputs"]["cached_runtime_input"]
    assert snapshot["default"] == ""
    assert snapshot["required"] == "false"
    assert snapshot["type"] == "string"


def test_ci_partitions_preserve_coverage_and_share_one_exact_sif():
    jobs = load_workflow("tests.yml")["jobs"]
    prepare = jobs["prepare-sif"]
    assert named_step(prepare, "Prepare exact SIF once")["with"]["validation-suite"] == "prepare"
    share = named_step(prepare, "Share uncached SIF with validation partitions")
    export = load_workflow("tests.yml")["on"]["workflow_dispatch"]["inputs"]["export_validation_sif"]
    assert export["type"] == "boolean"
    assert export["default"] == "false"
    assert " ".join(share["if"].split()) == (
        "steps.sif.outputs.cache-hit != 'true' || "
        "(github.event_name == 'workflow_dispatch' && inputs.export_validation_sif && "
        "github.ref == format('refs/heads/{0}', github.event.repository.default_branch))"
    )
    assert share["with"]["if-no-files-found"] == "error"
    assert share["with"]["retention-days"] == "1"
    assert "strategy" not in jobs["sif-python"]
    assert set(jobs["sif-other"]["strategy"]["matrix"]["suite"]) == {"runtime-extra", "r", "3di"}
    partition = named_step(jobs["sif-python"], "Validate SIF Python partition")["with"]
    assert partition["shard"] == "1/1"
    assert partition["workers"] == "4"
    for lane, step in (("python-fast-shards", "Run fast Python tests"),
                       ("python-heavy", "Run heavy Python tests")):
        assert "-n 4" in step_run(jobs[lane], step)
    for name, step in (("sif-python", "Validate SIF Python partition"),
                       ("sif-other", "Validate independent SIF checks")):
        job = jobs[name]
        assert job["needs"] == ["prepare-sif"]
        if "strategy" in job:
            assert job["strategy"]["fail-fast"] == "false"
        assert named_step(job, step)["with"]["prepared-runtime-input"] == (
            "${{ needs.prepare-sif.outputs.runtime-input }}"
        )
        for build in ("Build current GeneGalleon image", "Build validation SIF from current image"):
            assert "inputs.prepared-runtime-input == ''" in named_step(job, build)["if"]
        assert named_step(job, "Download SIF prepared in this run")["with"]["name"] == share["with"]["name"]
    aggregate = jobs["sif-runtime-validation"]
    assert set(aggregate["needs"]) == {"prepare-sif", "sif-python", "sif-other"}
    save = named_step(aggregate, "Save validated SIF by exact runtime input")
    assert save["with"]["key"] == "${{ needs.prepare-sif.outputs.cache-key }}"
    assert "github.event_name != 'pull_request'" in save["if"]
    assert "github.event.repository.default_branch" in save["if"]
    assert not any(status in save["if"] for status in ("always()", "failure()", "cancelled()"))
    assert "inputs.validation-suite == 'runtime'" in named_step(
        prepare, "Save validated SIF by exact runtime input"
    )["if"]
    fast = jobs["python-fast-shards"]
    assert "strategy" not in fast
    assert named_step(fast, "Run fast Python tests")["env"]["TEST_SHARD"] == "1/1"
    assert jobs["python-fast"]["needs"] == ["python-fast-shards"]
    workflow = [entry["partition"] for entry in jobs["python-heavy"]["strategy"]["matrix"]["shard"]
                if entry["suite"] == "integration-workflow"]
    assert workflow == ["1/1"]


@pytest.mark.parametrize("failed", [None, "PREPARE_RESULT", "PYTHON_RESULT", "OTHER_RESULT"])
def test_sif_aggregate_rejects_failed_or_incomplete_partitions(tmp_path, failed):
    job = load_workflow("tests.yml")["jobs"]["sif-runtime-validation"]
    env = os.environ | {name: "success" for name in ("PREPARE_RESULT", "PYTHON_RESULT", "OTHER_RESULT")}
    if failed:
        env[failed] = "failure" if failed != "OTHER_RESULT" else "skipped"
    result = subprocess.run(["bash", "-e", "-c", step_run(job, "Require every SIF validation partition")],
                            cwd=tmp_path, env=env, capture_output=True, text=True, check=False)
    assert (result.returncode == 0) == (failed is None)


@pytest.mark.parametrize("workflow,job_name", [
    ("tests.yml", "prepare-sif"),
    ("container-ghcr.yml", "prime-sif-cache"),
])
def test_sif_runtime_install_precedes_cache_transfer_and_build(workflow, job_name):
    job = load_workflow(workflow)["jobs"][job_name]
    steps = job["steps"]
    install = steps.index(named_step(job, "Install Singularity runtime"))
    assert steps.index(named_step(job, "Resolve exact validation runtime input")) < install
    for later in ("Restore exact validation SIF", "Download SIF prepared in this run",
                  "Build current GeneGalleon image", "Build validation SIF from current image"):
        assert install < steps.index(named_step(job, later))


def test_sif_runtime_validation_preserves_disk_headroom_for_conversion():
    sif_job = load_workflow("tests.yml")["jobs"]["prepare-sif"]
    runner_cleanup = step_run(sif_job, "Reclaim runner disk space for SIF conversion")
    buildkit_cleanup = step_run(sif_job, "Reclaim BuildKit cache before SIF conversion")
    runtime_install = named_step(sif_job, "Install Singularity runtime")
    conversion = named_step(sif_job, "Build validation SIF from current image")
    disk_report = named_step(sif_job, "Report SIF conversion disk usage")

    assert "docker system prune --all --force --volumes" in runner_cleanup
    for path in ("/opt/ghc", "/usr/local/lib/android", "/usr/share/dotnet"):
        assert path in runner_cleanup
    assert "docker buildx prune --all --force" in buildkit_cleanup
    assert named_step(sif_job, "Reclaim BuildKit cache before SIF conversion")["if"] == (
        "steps.validation-image.outputs.source == 'local'"
    )
    assert "docker image inspect --format '{{.Size}}' local/genegalleon:ci" in buildkit_cleanup
    assert "Insufficient disk space for SIF conversion" in buildkit_cleanup
    assert_pinned_singularity_runtime(runtime_install)
    assert "apt-get install -y apptainer" not in runtime_install["run"]
    assert conversion["env"]["APPTAINER_DISABLE_CACHE"] == "1"
    assert conversion["env"]["SINGULARITY_DISABLE_CACHE"] == "1"
    assert "runner.temp" in conversion["env"]["APPTAINER_TMPDIR"]
    assert "runner.temp" in conversion["env"]["SINGULARITY_TMPDIR"]
    assert "runner.temp" in conversion["env"]["TMPDIR"]
    assert "2 * image_bytes + reserve_bytes" in buildkit_cleanup
    assert "always()" in disk_report["if"]
    assert "sif-cache.outputs.cache-hit != 'true'" in disk_report["if"]
    assert "df -h /" in disk_report["run"]
    assert "singularity-transport-tmp" in disk_report["run"]


@pytest.mark.parametrize("prepared, available_gib, should_clean", [
    (True, 86, False),
    (True, 32, False),
    (True, 31, True),
    (False, 86, True),
])
def test_prepared_registry_sif_skips_cleanup_only_with_disk_headroom(tmp_path, prepared, available_gib, should_clean):
    job = load_workflow("container-ghcr.yml")["jobs"]["prime-sif-cache"]
    calls = tmp_path / "calls"
    for name, script in {
        "df": 'printf "Available\\n%s\\n" "$FREE_BYTES"',
        "sudo": 'printf "sudo %s\\n" "$*" >> "$CALLS"',
        "docker": 'printf "docker %s\\n" "$*" >> "$CALLS"',
    }.items():
        path = tmp_path / name
        path.write_text("#!/bin/sh\n" + script + "\n")
        path.chmod(0o755)
    result = subprocess.run(
        ["bash", "-c", step_run(job, "Reclaim runner disk space for SIF conversion")],
        cwd=tmp_path, env=os.environ | {
            "PATH": f"{tmp_path}:{os.environ['PATH']}", "CALLS": str(calls),
            "RUNNER_TEMP": str(tmp_path), "FREE_BYTES": str(available_gib * 1024**3),
            "PREPARED_IMAGE_REF": "ghcr.io/example/genegalleon:20261106-a7c6893-0123456789ab" if prepared else "",
        }, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stderr
    assert calls.exists() == should_clean
    if should_clean:
        assert "docker system prune --all --force --volumes" in calls.read_text()


def test_release_sif_conversion_has_matching_disk_safeguards():
    release_job = load_workflow("release-sif.yml")["jobs"]["build-platform"]
    runner_cleanup = step_run(release_job, "Reclaim amd64 runner disk space for SIF conversion")
    runtime_install = named_step(release_job, "Install Singularity runtime for amd64 SIF")
    conversion = named_step(release_job, "Build amd64 SIF from exact platform digest")
    disk_report = named_step(release_job, "Report amd64 SIF conversion disk usage")

    assert "docker system prune --all --force --volumes" in runner_cleanup
    for path in ("/opt/ghc", "/usr/local/lib/android", "/usr/share/dotnet"):
        assert path in runner_cleanup
    assert conversion["env"]["APPTAINER_DISABLE_CACHE"] == "1"
    assert conversion["env"]["SINGULARITY_DISABLE_CACHE"] == "1"
    assert "required_bytes" in conversion["run"]
    assert "Insufficient disk space for SIF conversion" in conversion["run"]
    assert_pinned_singularity_runtime(runtime_install)
    assert "apt-get install -y apptainer" not in runtime_install["run"]
    assert "runner.temp" in conversion["env"]["TMPDIR"]
    assert "always()" in disk_report["if"]
    assert "matrix.platform == 'linux/amd64'" in conversion["if"]
    assert '"docker://${IMAGE}@${DIGEST}"' in conversion["run"]
    assert "singularity-transport-tmp" in disk_report["run"]


def test_release_images_and_sif_are_validated_before_publication():
    jobs = load_workflow("release-sif.yml")["jobs"]
    release_resolution = step_run(
        jobs["prepare-release"],
        "Resolve release, image tags, and source revisions",
    )
    image_validation = named_step(jobs["build-platform"], "Validate release runtime contracts")
    conversion = named_step(jobs["build-platform"], "Build amd64 SIF from exact platform digest")
    identity = named_step(jobs["build-platform"], "Verify exact amd64 SIF identity")
    sif_validation = named_step(jobs["build-platform"], "Validate amd64 SIF runtime contracts")
    handoff = named_step(jobs["publish-manifest-and-sif"], "Verify qualified amd64 SIF handoff")

    assert '"${IMAGE}@${DIGEST}"' in image_validation["run"]
    assert '--user "$(id -u):$(id -g)"' in image_validation["run"]
    assert 'git show-ref --verify --quiet "refs/tags/${release_tag}"' in release_resolution
    assert 'git rev-list -n 1 "refs/tags/${release_tag}"' in release_resolution
    assert "workflow/tests/run_checks.py runtime" in image_validation["run"]
    assert conversion["env"]["DIGEST"] == "${{ steps.build.outputs.digest }}"
    assert "@${DIGEST}" in conversion["run"]
    assert "check_runtime_freshness.sh" in identity["run"]
    assert "--expected-hash" in identity["run"]
    assert "steps.build-input.outputs.runtime_value" in identity["env"]["EXPECTED_RUNTIME_INPUT"]
    assert "run_in_sif.sh" in sif_validation["run"]
    assert "workflow/tests/run_checks.py runtime" in sif_validation["run"]
    assert "sha256sum --check --strict" in handoff["run"]


def test_release_sif_is_published_early_as_durable_content_addressed_oci():
    jobs = load_workflow("release-sif.yml")["jobs"]
    build = jobs["build-platform"]
    publish = named_step(build, "Publish content-addressed amd64 SIF artifact")
    handoff = named_step(build, "Upload qualified SIF handoff")
    docker_build = next(
        step for step in build["steps"]
        if str(step.get("uses", "")).startswith("docker/build-push-action@")
    )

    assert "cache-to" not in docker_build["with"]
    assert "matrix.platform == 'linux/amd64'" in publish["if"]
    assert "oras push" in publish["run"]
    assert "sif-sha256-${sif_sha256}" in publish["run"]
    assert "oras resolve" in publish["run"]
    assert "@${manifest_digest}" in publish["run"]
    assert handoff["with"]["retention-days"] == "1"
    publish_job_text = json.dumps(jobs["publish-manifest-and-sif"], sort_keys=True)
    assert "singularity build" not in publish_job_text
    assert "Upload large SIF as workflow artifact" not in publish_job_text


def test_toolchain_dependent_r_integration_test_runs_in_sif_job():
    jobs = load_workflow("tests.yml")["jobs"]
    r_job = jobs["r-script-parse"]
    sif_job = jobs["sif-other"]
    assert "r" in sif_job["strategy"]["matrix"]["suite"]
    r_commands = "\n".join(str(step.get("run", "")) for step in r_job["steps"])
    sif_commands = "\n".join(str(step.get("run", "")) for step in sif_job["steps"])
    integration_test = "workflow/tests/test_orthogroup_copy_number_trait_pgls.R"

    assert not any(str(step.get("uses", "")).startswith("actions/setup-python@") for step in r_job["steps"])
    assert integration_test not in r_commands
    assert "run_in_sif.sh python workflow/tests/run_checks.py" in sif_commands
    assert ["Rscript", integration_test] in validation_manifest()["r_commands"]


def test_runtime_python_suite_runs_in_authoritative_sif_job():
    sif_job = load_workflow("tests.yml")["jobs"]["sif-python"]
    assert named_step(sif_job, "Validate SIF Python partition")["with"]["validation-suite"] == "runtime-python"
    commands = "\n".join(str(step.get("run", "")) for step in sif_job["steps"])

    assert "run_in_sif.sh python workflow/tests/run_checks.py" in commands


def test_runtime_suite_contains_real_owned_upstream_contracts():
    contracts = (Path(__file__).parent / "test_owned_runtime_contracts.py").read_text(encoding="utf-8")

    assert "test_owned_runtime_contracts.py" in validation_manifest()["runtime_python_files"]
    assert "select_orthofinder_core_species.py" in contracts
    assert "SOURCE_REVISIONS" in contracts


def test_runtime_suite_guards_aster_and_ortools_loader_compatibility():
    assert "test_aster_ortools_runtime.py" in validation_manifest()["runtime_python_files"]


def test_treevis_package_validation_runs_only_in_the_container_job():
    jobs = load_workflow("tests.yml")["jobs"]
    r_commands = "\n".join(str(step.get("run", "")) for step in jobs["r-script-parse"]["steps"])
    sif_commands = "\n".join(str(step.get("run", "")) for step in jobs["sif-other"]["steps"])
    assert "r" in jobs["sif-other"]["strategy"]["matrix"]["suite"]

    assert "test_treevis_main.R" not in r_commands
    assert "workflow/tests/run_checks.py" in sif_commands
    assert ["bash", "workflow/tests/check_treevis_package.sh"] in validation_manifest()["r_commands"]
    assert ["Rscript", "workflow/tests/test_treevis_main.R"] in validation_manifest()["r_commands"]


def test_workflow_files_parse_to_job_mappings():
    for path in sorted(Path(GITHUB_WORKFLOWS_DIR).glob("*.yml")):
        workflow = load_workflow(path.name)
        assert isinstance(workflow.get("jobs"), dict)
        assert workflow["jobs"], f"No jobs defined in {path.name}"


def test_shell_job_uses_structural_workflow_and_shell_linters():
    shell_job = load_workflow("tests.yml")["jobs"]["shell-static"]
    install_run = step_run(shell_job, "Install shell and workflow linters")
    actionlint_run = step_run(shell_job, "Validate GitHub Actions workflows")
    shellcheck_run = step_run(shell_job, "ShellCheck all tracked shell scripts")

    assert "github.com/rhysd/actionlint/cmd/actionlint@v1.7.12" in install_run
    assert "actionlint" in actionlint_run
    assert "check_composite_actions.py" in actionlint_run
    assert "shellcheck -S warning" in shellcheck_run
    assert "git ls-files -z '*.sh'" in shellcheck_run
    assert "scripts+=(dev)" in shellcheck_run


def test_container_workflows_embed_version_and_shared_build_input_hash():
    cases = (
        ("container-ghcr.yml", "build-and-push", "prepare-build"),
        ("release-sif.yml", "build-platform", "prepare-release"),
    )
    for workflow_name, build_job_name, prepare_job_name in cases:
        jobs = load_workflow(workflow_name)["jobs"]
        build_job = jobs[build_job_name]
        hash_job = jobs[prepare_job_name] if workflow_name == "container-ghcr.yml" else build_job
        hash_step = named_step(hash_job, "Compute build input hash")
        build_step = next(
            step for step in build_job["steps"] if str(step.get("uses", "")).startswith("docker/build-push-action@")
        )
        build_args = str(build_step["with"]["build-args"])

        assert "container/scripts/compute_build_input_hash.sh" in hash_step["run"]
        assert "GG_BUILD_VERSION" in hash_step["env"]
        assert "GG_BUILD_SECURITY_REFRESH_EPOCH" in hash_step["env"]
        assert 'build_input_hash="$(bash container/scripts/compute_build_input_hash.sh ' in hash_step["run"]
        assert 'runtime_input_hash="$(bash container/scripts/compute_build_input_hash.sh --runtime ' in hash_step["run"]
        assert "^[0-9a-f]{64}$" in hash_step["run"]
        assert 'echo "value=$(' not in hash_step["run"]
        assert 'echo "runtime_value=$(' not in hash_step["run"]
        assert "GG_VERSION=${{ needs." + prepare_job_name + ".outputs.gg_version }}" in build_args
        if workflow_name == "container-ghcr.yml":
            assert "GG_BUILD_PLATFORMS" not in hash_step["env"]
            assert hash_job["outputs"]["build_input"] == "${{ steps.build-input.outputs.value }}"
            assert hash_job["outputs"]["runtime_input"] == "${{ steps.build-input.outputs.runtime_value }}"
            assert "BUILD_INPUT_HASH=${{ needs.prepare-build.outputs.build_input }}" in build_args
            assert "RUNTIME_INPUT_HASH=${{ needs.prepare-build.outputs.runtime_input }}" in build_args
        else:
            assert "BUILD_INPUT_HASH=${{ steps.build-input.outputs.value }}" in build_args
            assert "RUNTIME_INPUT_HASH=${{ steps.build-input.outputs.runtime_value }}" in build_args
        assert (
            "SECURITY_REFRESH_EPOCH=${{ needs."
            + prepare_job_name
            + ".outputs.security_refresh_epoch }}"
        ) in build_args


def test_scheduled_container_build_compares_resolved_inputs_with_published_image():
    workflow = load_workflow("container-ghcr.yml")
    jobs = workflow["jobs"]
    prepare = jobs["prepare-build"]
    decision = step_run(prepare, "Decide whether a scheduled build is needed")

    assert set(workflow["on"]) == {"schedule", "workflow_dispatch"}
    assert workflow["on"]["schedule"] == [{"cron": "0 19 * * *"}]
    assert prepare["if"] == "github.ref == format('refs/heads/{0}', github.event.repository.default_branch)"
    for name in ("Set up Docker Buildx", "Login to GHCR"):
        assert named_step(prepare, name)["if"] == "github.event_name == 'schedule'"
    for name in ("Preflight env coverage check", "Resolve image tags", "Compute build input hash"):
        assert named_step(prepare, name)["if"] == "steps.decision.outputs.should_build == '1'"
    assert decision.count("--print-common-revision") == 2
    assert 'GG_BUILD_VCS_REF="${published_revision}"' in decision
    assert 'security_refresh_epoch="$(date -u +%F)"' in decision
    assert 'compute_build_input_hash.sh "${security_refresh_epoch}"' in decision
    assert (
        prepare["outputs"]["security_refresh_epoch"]
        == "${{ steps.decision.outputs.security_refresh_epoch }}"
    )
    assert "container/scripts/compute_build_input_hash.sh" in decision
    assert "docker buildx imagetools inspect --format '{{json .Image}}'" in decision
    assert "container/scripts/check_published_build_input.py" in decision
    assert jobs["build-and-push"]["if"] == "needs.prepare-build.outputs.should_build == '1'"
    assert jobs["build-and-push"]["strategy"]["fail-fast"] == "true"
    assert "build-input hash calculation failed during preflight" in decision
    assert "/actions/workflows/container-ghcr.yml/runs" not in decision


def test_daily_publisher_runs_finisher_smoke_before_build_preparation():
    jobs = load_workflow("container-ghcr.yml")["jobs"]
    prepare = jobs["prepare-build"]
    smoke = named_step(prepare, "Smoke-test input generation refinement")
    resolve = named_step(prepare, "Resolve moving source revisions")
    assert prepare["steps"].index(smoke) < prepare["steps"].index(resolve)
    assert "if" not in smoke and "continue-on-error" not in smoke
    assert "run_checks.py smoke workflow/tests/test_input_generation_refinement_finisher.py" in smoke["run"]
    assert jobs["build-and-push"]["needs"] == "prepare-build"
    assert jobs["build-and-push"]["if"] == "needs.prepare-build.outputs.should_build == '1'"


def test_daily_publish_waits_for_both_platform_runtime_checks():
    jobs = load_workflow("container-ghcr.yml")["jobs"]
    build = jobs["build-and-push"]
    validation = jobs["validate-platform"]
    publish = jobs["publish-manifest"]
    assert set(validation["needs"]) == {"prepare-build", "build-and-push"}
    assert validation["permissions"] == {"contents": "read", "packages": "read"}
    assert validation["strategy"]["fail-fast"] == "false"
    assert validation["strategy"]["matrix"] == build["strategy"]["matrix"]
    assert {entry["platform"] for entry in validation["strategy"]["matrix"]["include"]} == {
        "linux/amd64", "linux/arm64",
    }
    export = named_step(build, "Export platform digest")
    assert export["env"]["DIGEST_OUTPUT"] == "${{ matrix.digest_output }}"
    for entry in build["strategy"]["matrix"]["include"]:
        output = entry["digest_output"]
        assert build["outputs"][output] == f"${{{{ steps.{export['id']}.outputs.{output} }}}}"
    validate_step = named_step(validation, "Validate repository-owned runtime contracts")
    assert validate_step["env"]["DIGEST"] == "${{ needs.build-and-push.outputs[matrix.digest_output] }}"
    assert set(publish["needs"]) == {"prepare-build", "build-and-push", "validate-platform"}
    assert "needs.validate-platform.result == 'success'" in publish["if"]
    assert "needs.publish-manifest.result == 'success'" in jobs["prime-sif-cache"]["if"]


@pytest.mark.parametrize("digest", ["", "bad-digest", "sha256:" + "a" * 64])
def test_daily_runtime_validation_requires_an_exact_digest(tmp_path, digest):
    jobs = load_workflow("container-ghcr.yml")["jobs"]
    command = step_run(jobs["validate-platform"], "Validate repository-owned runtime contracts")
    fake_docker = 'docker() { printf "%s\\n" "$@"; }\n'
    result = subprocess.run(["bash", "-c", fake_docker + command], capture_output=True, text=True, env={
        **os.environ,
        "GITHUB_WORKSPACE": str(tmp_path),
        "IMAGE": "ghcr.io/example/genegalleon",
        "PLATFORM": "linux/arm64",
        "DIGEST": digest,
    })
    if digest.startswith("sha256:"):
        assert result.returncode == 0, result.stderr
        assert result.stdout.splitlines()[-8:] == [
            "ghcr.io/example/genegalleon@" + digest,
            "python", "workflow/tests/run_checks.py", "runtime", "--workers=4", "-x",
            "--durations=25", "--durations-min=0.5",
        ]
        assert "--platform\nlinux/arm64\n" in result.stdout
    else:
        assert result.returncode != 0
        assert "digest" in result.stdout
        assert "ghcr.io/" not in result.stdout


@pytest.mark.parametrize("arm64_digest", ["", "sha256:" + "b" * 64, "sha256:" + "a" * 64])
def test_daily_manifest_uses_two_distinct_validated_digests(arm64_digest):
    jobs = load_workflow("container-ghcr.yml")["jobs"]
    step = named_step(jobs["publish-manifest"], "Create and push multi-arch manifest")
    amd64_digest = "sha256:" + "b" * 64
    image = "ghcr.io/example/genegalleon"
    fake_docker = """
docker() {
    if [[ "$3" == inspect ]]; then return 1; fi
    printf '%s\\n' "$@"
}
"""
    assert step["env"]["AMD64_DIGEST"] == "${{ needs.build-and-push.outputs.amd64_digest }}"
    assert step["env"]["ARM64_DIGEST"] == "${{ needs.build-and-push.outputs.arm64_digest }}"
    result = subprocess.run(["bash", "-c", fake_docker + step["run"]], capture_output=True, text=True, env={
        **os.environ,
        "IMAGE": image,
        "SHA_TAG": "sha-abcdef0",
        "IMMUTABLE_TAG": "20261117-abcdef0-fedcba987654",
        "AMD64_DIGEST": amd64_digest,
        "ARM64_DIGEST": arm64_digest,
    })
    if arm64_digest and arm64_digest != amd64_digest:
        assert result.returncode == 0, result.stderr
        assert result.stdout.splitlines()[-2:] == [f"{image}@{arm64_digest}", f"{image}@{amd64_digest}"]
    else:
        assert result.returncode != 0
        assert result.stdout.splitlines() == ["Expected two distinct platform digests."]


@pytest.mark.parametrize(("event", "published", "should_build"), [
    ("schedule", "matching", "0"),
    ("schedule", "outdated", "1"),
    ("schedule", "unavailable", "1"),
    ("workflow_dispatch", "matching", "1"),
])
def test_container_build_decision_uses_resolved_inputs(tmp_path, event, published, should_build):
    prepare = load_workflow("container-ghcr.yml")["jobs"]["prepare-build"]
    decision = step_run(prepare, "Decide whether a scheduled build is needed")
    scripts = tmp_path / "container/scripts"
    scripts.mkdir(parents=True)
    repo = GITHUB_WORKFLOWS_DIR.parent.parent
    shutil.copyfile(repo / "container/scripts/check_published_build_input.py",
                    scripts / "check_published_build_input.py")
    snapshot = "a" * 40
    revision = "b" * 40
    expected_hash = "1" * 64
    (scripts / "compute_build_input_hash.sh").write_text(
        '[[ "$KFU52_NWKIT_REPO_SHA" == "$SNAPSHOT_REVISION" ]] || exit 1\n'
        '[[ "$GG_BUILD_VCS_REF" == "$PUBLISHED_REVISION" ]] || exit 1\n'
        'echo "$GG_BUILD_VCS_REF" >> "$HASH_CALLS"\n'
        f'echo "{expected_hash}"\n'
    )
    (tmp_path / "VERSION").write_text("1.2.3\n")
    metadata = {
        platform: {"config": {"Labels": {
            "org.opencontainers.image.revision": revision,
            "io.genegalleon.build-input": expected_hash,
        }}}
        for platform in ("linux/amd64", "linux/arm64")
    }
    if published == "outdated":
        metadata["linux/arm64"]["config"]["Labels"]["io.genegalleon.build-input"] = "old"
    output = tmp_path / "outputs"
    docker_calls = tmp_path / "docker_calls"
    hash_calls = tmp_path / "hash_calls"
    env = {
        **os.environ,
        "EVENT_NAME": event, "REPOSITORY": "example/genegalleon",
        "GITHUB_OUTPUT": str(output), "GITHUB_STEP_SUMMARY": str(tmp_path / "summary"),
        "DOCKER_CALLS": str(docker_calls), "HASH_CALLS": str(hash_calls), "IMAGE_METADATA": json.dumps(metadata),
        "IMAGE_AVAILABLE": str(int(published != "unavailable")),
        "SNAPSHOT_REVISION": snapshot, "KFU52_NWKIT_REPO_SHA": snapshot, "PUBLISHED_REVISION": revision,
    }
    fake_docker = """
docker() {
    printf '%s\\n' "$*" >> "$DOCKER_CALLS"
    [[ "$IMAGE_AVAILABLE" == 1 ]] || return 1
    printf '%s\\n' "$IMAGE_METADATA"
}
"""
    result = subprocess.run(["bash", "-c", fake_docker + decision], cwd=tmp_path, env=env,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    outputs = dict(line.split("=", 1) for line in output.read_text().splitlines())
    assert outputs["should_build"] == should_build, result.stderr
    assert docker_calls.exists() == (event == "schedule")
    if event == "schedule" and published != "unavailable":
        assert hash_calls.read_text().splitlines() == [revision]
    else:
        assert not hash_calls.exists()


def test_daily_publisher_primes_the_same_exact_sif_cache_used_by_commit_checks():
    daily = load_workflow("container-ghcr.yml")["jobs"]
    prime = daily["prime-sif-cache"]
    commit = load_workflow("tests.yml")["jobs"]["prepare-sif"]
    prepared = named_step(prime, "Prepare validated SIF for subsequent commit checks")
    assert prepared["uses"] == "./.github/actions/validate-sif"
    assert "immutable_tag" in prepared["with"]["image-ref"]
    assert prepared["with"]["runtime-input"] == "${{ needs.prepare-build.outputs.runtime_input }}"
    assert prepared["with"]["workers"] == "4"
    assert "steps.build-input.outputs.runtime_value" in daily["prepare-build"]["outputs"]["runtime_input"]
    assert named_step(prime, "Restore exact validation SIF")["with"] == named_step(
        commit, "Restore exact validation SIF"
    )["with"]
    assert "resolve_source_revisions.sh" not in step_run(prime, "Select published or local validation image")
    for job in (prime, commit):
        save = named_step(job, "Save validated SIF by exact runtime input")
        assert "github.event_name != 'pull_request'" in save["if"]
        assert "github.event.repository.default_branch" in save["if"]
        assert "restore-keys" not in named_step(job, "Restore exact validation SIF")["with"]


def test_parallel_python_lanes_install_the_same_prebuilt_offline_wheels():
    jobs = load_workflow("tests.yml")["jobs"]
    wheel_job = jobs["python-wheels"]
    artifact = named_step(wheel_job, "Share exact wheels with parallel test lanes")["with"]
    assert artifact["retention-days"] == "1"
    key = named_step(wheel_job, "Restore test wheels by resolved source and constraints")["with"]
    assert "steps.source.outputs.csubst_sha" in key["key"]
    assert "steps.source.outputs.nwkit_sha" in key["key"]
    assert "steps.source.outputs.locuskit_sha" in key["key"]
    assert "requirements.lock.txt" in key["key"]
    assert "restore-keys" not in key
    save = named_step(wheel_job, "Save trusted test wheels")
    assert save["with"]["key"] == "${{ steps.wheels-cache.outputs.cache-primary-key }}"
    assert "event_name != 'pull_request'" in save["if"]
    assert "github.event.repository.default_branch" in save["if"]
    for lane in ("python-fast-shards", "python-heavy"):
        assert "python-wheels" in jobs[lane]["needs"]
        download = named_step(jobs[lane], "Download exact test wheels")["with"]
        assert download["name"] == artifact["name"]
        install = step_run(jobs[lane], "Install test dependencies")
        assert "--no-index" in install
        assert "--find-links" in install
        assert "install-requirements.txt" in install
        assert "git+" not in install
    assert "GG_SOURCE_LOCUSKIT_REPO_REF" in step_run(wheel_job, "Resolve moving test dependencies once")
    assert "--locuskit-sha" in step_run(wheel_job, "Build missing test wheels")
    sequence_tools = step_run(jobs["python-fast-shards"], "Install required sequence tools")
    assert "apt-get install -y seqkit paml" in sequence_tools
    assert "seqkit version" in sequence_tools
    assert "command -v codeml" in sequence_tools


@pytest.mark.parametrize("invalid", [None, "mutable_tag", "sha_alias", "missing_hash", "missing_image", "unsafe_image"])
def test_prepared_sif_metadata_is_validated_without_resolving_new_upstream_tips(tmp_path, invalid):
    job = load_workflow("container-ghcr.yml")["jobs"]["prime-sif-cache"]
    run = step_run(job, "Resolve exact validation runtime input")
    output = tmp_path / "github-output"
    env = os.environ | {
        "PREPARED_IMAGE_REF": "ghcr.io/example/genegalleon:20260831-abcdef0-fedcba987654",
        "PREPARED_RUNTIME_INPUT": "a" * 64,
        "PREPARED_SECURITY_EPOCH": "2026-08-31",
        "GITHUB_OUTPUT": str(output),
    }
    if invalid == "mutable_tag":
        env["PREPARED_IMAGE_REF"] = "ghcr.io/example/genegalleon:latest"
    elif invalid == "sha_alias":
        env["PREPARED_IMAGE_REF"] = "ghcr.io/example/genegalleon:sha-abcdef0"
    elif invalid == "missing_hash":
        env["PREPARED_RUNTIME_INPUT"] = ""
    elif invalid == "missing_image":
        env["PREPARED_IMAGE_REF"] = ""
    elif invalid == "unsafe_image":
        env["PREPARED_IMAGE_REF"] += "\nsource=local"
    # This empty cwd has no resolver scripts: a valid prepared snapshot must
    # succeed without querying a potentially newer branch or rebuilding.
    result = subprocess.run(["bash", "-c", run], cwd=tmp_path, env=env,
                            capture_output=True, text=True, check=False)
    if invalid:
        assert result.returncode != 0
        assert not output.exists()
    else:
        assert result.returncode == 0, result.stderr
        assert "value=" + "a" * 64 in output.read_text()
        assert "published_tag=20260831-abcdef0-fedcba987654" in output.read_text()


@pytest.mark.parametrize("invalid", [None, "hash", "mixed_metadata", "suite"])
def test_shared_sif_snapshot_is_verified_without_resolving_new_sources(tmp_path, invalid):
    job = load_workflow("tests.yml")["jobs"]["sif-python"]
    output = tmp_path / "github-output"
    env = os.environ | {
        "SHARED_RUNTIME_INPUT": "a" * 64, "VALIDATION_SUITE": "runtime-python",
        "PREPARED_IMAGE_REF": "", "PREPARED_RUNTIME_INPUT": "", "PREPARED_SECURITY_EPOCH": "",
        "GITHUB_OUTPUT": str(output),
    }
    if invalid == "hash":
        env["SHARED_RUNTIME_INPUT"] = "latest"
    elif invalid == "mixed_metadata":
        env["PREPARED_RUNTIME_INPUT"] = "b" * 64
    elif invalid == "suite":
        env["VALIDATION_SUITE"] = "unknown"
    result = subprocess.run(["bash", "-c", step_run(job, "Resolve exact validation runtime input")],
                            cwd=tmp_path, env=env, capture_output=True, text=True, check=False)
    assert (result.returncode == 0) == (invalid is None)
    if invalid:
        assert not output.exists()
    else:
        assert output.read_text() == "value=" + "a" * 64 + "\n"


@pytest.mark.parametrize("workflow, job_name, suite, shard", [
    ("tests.yml", "sif-python", "runtime-python", "2/4"),
    ("container-ghcr.yml", "prime-sif-cache", "runtime", ""),
])
def test_sif_python_worker_budget_reaches_the_existing_validation_runner(tmp_path, workflow, job_name, suite, shard):
    job = load_workflow(workflow)["jobs"][job_name]
    wrapper = tmp_path / "workflow/tests/run_in_sif.sh"
    wrapper.parent.mkdir(parents=True)
    wrapper.write_text('printf "%s\\n" "$@" > "$CAPTURE"\n')
    output = tmp_path / "command"
    result = subprocess.run(
        ["bash", "-e", "-c", step_run(job, "Run SIF validation checks")],
        cwd=tmp_path, env=os.environ | {
            "VALIDATION_SUITE": suite, "VALIDATION_SHARD": shard,
            "VALIDATION_WORKERS": "4", "CAPTURE": str(output),
        }, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stderr
    command = output.read_text().splitlines()
    assert command[:3] == ["python", "workflow/tests/run_checks.py", suite]
    assert "--workers=4" in command
    assert [arg for arg in command if arg.startswith("--gg-shard=")] == ([f"--gg-shard={shard}"] if shard else [])


def test_sif_checks_skip_re_resolution_only_after_verifying_exact_identity():
    job = load_workflow("tests.yml")["jobs"]["sif-python"]
    steps = job["steps"]
    identity = named_step(job, "Verify exact validation SIF identity")
    validate = named_step(job, "Run SIF validation checks")
    assert steps.index(identity) < steps.index(validate)
    assert "--expected-hash" in identity["run"]
    assert validate["env"]["GG_RUNTIME_FRESHNESS"] == "off"


def test_real_3di_sif_check_remains_independent_of_other_runtime_failures():
    job = load_workflow("tests.yml")["jobs"]["sif-other"]
    assert "3di" in job["strategy"]["matrix"]["suite"]
    identity = named_step(job, "Verify exact validation SIF identity")
    runtime = named_step(job, "Run SIF validation checks")
    integration = named_step(job, "Run real 3Di integration in SIF")
    save = named_step(job, "Save validated SIF by exact runtime input")
    assert identity["id"] == "sif-identity"
    assert integration["if"] == (
        "${{ !cancelled() && (inputs.validate-3di == 'true' || inputs.validation-suite == '3di') "
        "&& inputs.validation-suite != 'prepare' && steps.sif-identity.outcome == 'success' }}"
    )
    assert "GG_TEST_CSUBST_3DI=1" in integration["run"]
    assert "--gg-strict-runtime" in integration["run"]
    # Independent execution must not make a failed suite or unvalidated cache green.
    assert "continue-on-error" not in runtime
    assert "continue-on-error" not in integration
    assert not any(status in save["if"] for status in ("always()", "failure()", "cancelled()"))
