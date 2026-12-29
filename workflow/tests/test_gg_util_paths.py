import gzip
import hashlib
import json
import os
import shlex
import shutil
import stat
import subprocess
import sys
import time
from pathlib import Path
from typing import Optional

import pytest

GG_UTIL_PATH = Path(__file__).resolve().parents[1] / "support" / "gg_util.sh"
GG_ENTRYPOINT_CONFIG_VARS_PATH = Path(__file__).resolve().parents[1] / "support" / "gg_entrypoint_config_vars.sh"
GG_ENTRYPOINT_BOOTSTRAP_PATH = Path(__file__).resolve().parents[1] / "support" / "gg_entrypoint_bootstrap.sh"
WORKFLOW_DIR = GG_ENTRYPOINT_BOOTSTRAP_PATH.parents[1]
REPO_ROOT = WORKFLOW_DIR.parent
RUNTIME_SUPPORT_PATHS = {
    "workflow/gg_common_params.sh",
    "workflow/gg_path_defaults.sh",
    "workflow/support/gg_core_bootstrap.sh",
    "workflow/support/gg_entrypoint_config_vars.sh",
    "workflow/support/resource_metrics.py",
    "workflow/support/gg_shared_lock.sh",
    "workflow/support/gg_site_runtime.sh",
    "workflow/support/gg_tmp_storage.sh",
    *{
        f"workflow/support/gg_util/{number:02d}_{name}.sh"
        for number, name in enumerate(
            (
                "runtime_config",
                "container_scheduler",
                "species_helpers",
                "busco_runtime",
                "workspace_io",
                "workspace_validation",
                "execution_runtime",
                "execution_reporting",
                "sequence_databases",
                "reference_databases",
                "fasta",
            ),
            start=1,
        )
    },
}


def run_bash(cmd: str, cwd: Path):
    return subprocess.run(
        ["bash", "-lc", cmd],
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )


def test_shared_download_cache_is_explicit_and_rejects_aliases(tmp_path):
    cache = tmp_path / "assets"
    cache.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(cache, target_is_directory=True)
    source = f"source {shlex.quote(str(GG_UTIL_PATH))}; "
    default = run_bash(source + 'workspace_downloads_root /workspace', tmp_path)
    assert default.returncode == 0
    assert default.stdout.strip() == "/workspace/downloads"
    shared = run_bash(source + f"GG_COMMON_DOWNLOADS_ROOT={shlex.quote(str(cache))}; "
                      'workspace_downloads_root /workspace/one; workspace_downloads_root /workspace/two', tmp_path)
    assert shared.returncode == 0, shared.stderr
    assert shared.stdout.splitlines() == [str(cache), str(cache)]
    for path in ("relative", "/", str(tmp_path / "missing"), str(alias), str(alias / ".." / "alias"), str(cache) + "/"):
        result = run_bash(source + f"GG_COMMON_DOWNLOADS_ROOT={shlex.quote(path)}; workspace_downloads_root /workspace", tmp_path)
        assert result.returncode != 0, path
        assert result.stdout == ""


def test_shared_download_cache_is_forwarded_to_both_container_engines(tmp_path):
    cache = tmp_path / "assets"
    cache.mkdir()
    # Exercise the common-variable forwarding path used by real entrypoints.
    command = (f"source {shlex.quote(str(GG_UTIL_PATH))}; "
               f"GG_COMMON_DOWNLOADS_ROOT={shlex.quote(str(cache))}; "
               f'gg_workspace_dir={shlex.quote(str(tmp_path))}; gg_workflow_dir={shlex.quote(str(WORKFLOW_DIR))}; gg_container_image_path={shlex.quote(str(GG_UTIL_PATH))}; '
               'gg_configure_task_tmp_mount() { :; }; set_singularityenv; '
               'printf "%s\\n" "${APPTAINERENV_GG_COMMON_DOWNLOADS_ROOT}" "${SINGULARITYENV_GG_COMMON_DOWNLOADS_ROOT}"')
    result = run_bash(command, tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines()[-2:] == [str(cache), str(cache)]


@pytest.mark.parametrize("cache_enabled", [True, False])
def test_transcriptome_cache_bind_survives_container_runtime_reset(tmp_path, cache_enabled):
    entrypoint = (WORKFLOW_DIR / "gg_transcriptome_generation_entrypoint.sh").read_text()
    start = entrypoint.index('if [[ -n "${transcriptome_getfastq_cache_dir}" ]]; then')
    end = entrypoint.index("gg_entrypoint_enter_workspace", start)
    cache = tmp_path / "persistent cache"
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    script = f"""
set -euo pipefail
source {shlex.quote(str(GG_UTIL_PATH))}
gg_scheduler_runtime_prelude() {{ :; }}
gg_normalize_scheduler_env() {{ :; }}
set_singularity_command() {{ singularity_command=(singularity exec); }}
gg_entrypoint_activate_container_runtime() {{
  gg_add_container_bind_mount "${{gg_workspace_dir}}:/workspace"
  printf 'observed_bind=%s\\n' "${{SINGULARITY_BINDPATH:-}}"
}}
gg_entrypoint_name=gg_transcriptome_generation_entrypoint.sh
gg_workspace_dir={shlex.quote(str(workspace))}
transcriptome_getfastq_cache_dir={shlex.quote(str(cache) if cache_enabled else '')}
{entrypoint[start:end]}
"""
    result = run_bash(script, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    observed = next(line.removeprefix("observed_bind=") for line in result.stdout.splitlines()
                    if line.startswith("observed_bind="))
    assert f"{workspace}:/workspace" in observed
    if cache_enabled:
        assert f"{cache}:/gg_transcriptome_getfastq_cache" in observed
        assert cache.is_dir()
    else:
        assert "/gg_transcriptome_getfastq_cache" not in observed
        assert not cache.exists()


def test_transcriptome_metadata_cohort_uses_main_output_without_changing_task_member(tmp_path):
    workspace = tmp_path / "workspace"
    main_input = workspace / "input" / "amalgkit_metadata"
    route_input = workspace / "input" / "transcriptome_route" / "amalgkit_metadata"
    main_input.mkdir(parents=True)
    route_input.mkdir(parents=True)
    for index in range(1, 47):
        (route_input / f"Species_{index:02d}_metadata.tsv").write_text(str(index))
    for index in range(1, 137):
        (main_input / f"Other_{index:03d}_metadata.tsv").write_text(str(index))
    script = f"""
set -euo pipefail
source {shlex.quote(str(GG_UTIL_PATH))}
input_dir=$(transcriptome_metadata_input_root {shlex.quote(str(workspace / 'input'))} transcriptome_route/amalgkit_metadata)
find "${{input_dir}}" -mindepth 1 -maxdepth 1 -type f ! -name '.*' | sort | sed -n '44p'
workspace_output_root {shlex.quote(str(workspace))}
"""
    result = run_bash(script, REPO_ROOT)
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines() == [
        str(route_input / "Species_44_metadata.tsv"), str(workspace / "output")
    ]
    for bad in ("../amalgkit_metadata", "transcriptome_route/../amalgkit_metadata"):
        rejection = run_bash(
            f"source {shlex.quote(str(GG_UTIL_PATH))}; "
            f"transcriptome_metadata_input_root {shlex.quote(str(workspace / 'input'))} "
            f"{shlex.quote(bad)}", REPO_ROOT,
        )
        assert rejection.returncode != 0
    (workspace / "input" / "outside").symlink_to(tmp_path, target_is_directory=True)
    rejection = run_bash(
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"transcriptome_metadata_input_root {shlex.quote(str(workspace / 'input'))} "
        "outside/amalgkit_metadata", REPO_ROOT,
    )
    assert rejection.returncode != 0


def test_transcriptome_metadata_cohort_override_reaches_container():
    script = f"""
set -euo pipefail
source {shlex.quote(str(GG_UTIL_PATH))}
transcriptome_metadata_input_subdir=transcriptome_route/amalgkit_metadata
forward_config_vars_to_container_env gg_transcriptome_generation_entrypoint.sh
printf '%s\\n' "${{APPTAINERENV_transcriptome_metadata_input_subdir}}" "${{SINGULARITYENV_transcriptome_metadata_input_subdir}}"
"""
    result = run_bash(script, REPO_ROOT)
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines() == [
        "transcriptome_route/amalgkit_metadata",
        "transcriptome_route/amalgkit_metadata",
    ]


@pytest.mark.parametrize("sqlite_cache", [False, True])
def test_version_report_namespace_lock_releases_after_failure_and_reuses_success(tmp_path, sqlite_cache):
    image = tmp_path / "fixture.sif"
    image.write_text("fixture runtime identity")
    workspace = tmp_path / "workspace"
    script = f"""
set -euo pipefail
source {shlex.quote(str(GG_UTIL_PATH))}
gg_support_dir={shlex.quote(str(GG_UTIL_PATH.parent))}
gg_workflow_dir={shlex.quote(str(WORKFLOW_DIR))}
gg_workspace_dir={shlex.quote(str(workspace))}
gg_container_image_path={shlex.quote(str(image))}
gg_container_shell_command_is_set() {{ return 0; }}
gg_container_shell_command_runtime_bin() {{ command -v true; }}
gg_container_bind_destination_exists() {{ return 0; }}
gg_print_version_summary() {{ :; }}
gg_run_container_shell_script() {{ echo called >> "$GG_TEST_CALLS"; echo 'fixture versions'; return "$GG_TEST_VERSION_RC"; }}
gg_require_versions_dump fixture
[[ -n "${{SINGULARITYENV_GG_VERSION:-}}" && "${{SINGULARITYENV_GG_VERSION}}" == "${{APPTAINERENV_GG_VERSION}}" ]]
"""
    # Use an executable, not the shell builtin returned by command -v true.
    runtime = tmp_path / "runtime"
    runtime.write_text("#!/bin/sh\nexit 0\n")
    runtime.chmod(0o755)
    script = script.replace("command -v true;", f"echo {shlex.quote(str(runtime))};")
    for code, expected in ((37, 37), (0, 0), (0, 0)):
        result = subprocess.run(["bash", "-c", script], cwd=REPO_ROOT,
                                env={**os.environ, "GG_TEST_VERSION_RC": str(code), "GG_TEST_CALLS": str(tmp_path / "calls")}, capture_output=True, text=True)
        assert result.returncode == expected, result.stdout + result.stderr
        assert not list(workspace.rglob("gate/owner.json"))
        if sqlite_cache and code == 0:
            sys.path.insert(0, str(GG_UTIL_PATH.parent))
            import metadata_store
            metadata_store.pack(workspace / "downloads/version_inventory", writers_stopped=True, delete_originals=True)

    assert len(list(workspace.rglob("*.versions.log"))) == 1
    assert len(list(workspace.rglob("*.versions.failed.*.log"))) == 1
    assert (tmp_path / "calls").read_text().splitlines() == ["called", "called"]
    # A changed image must collect again, even with restored mtime and size.
    info = image.stat()
    image.write_text("changed runtime identity")
    os.utime(image, ns=(info.st_atime_ns, info.st_mtime_ns))
    result = subprocess.run(["bash", "-c", script], cwd=REPO_ROOT,
                            env={**os.environ, "GG_TEST_VERSION_RC": "0", "GG_TEST_CALLS": str(tmp_path / "calls")},
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (tmp_path / "calls").read_text().splitlines() == ["called", "called", "called"]


def test_version_cache_hit_preserves_live_publisher_and_cold_publication_waits(tmp_path):
    sys.path.insert(0, str(GG_UTIL_PATH.parent))
    import metadata_store
    import shared_namespace_lock
    image = tmp_path / "fixture.sif"
    image.write_text("fixture identity")
    runtime = tmp_path / "runtime"
    runtime.write_text("#!/bin/sh\nexit 0\n")
    runtime.chmod(0o755)
    workspace = tmp_path / "workspace"
    calls = tmp_path / "calls"
    script = f"""
set -euo pipefail
source {shlex.quote(str(GG_UTIL_PATH))}
gg_support_dir={shlex.quote(str(GG_UTIL_PATH.parent))}
gg_workflow_dir={shlex.quote(str(WORKFLOW_DIR))}
gg_workspace_dir={shlex.quote(str(workspace))}
gg_container_image_path={shlex.quote(str(image))}
gg_container_shell_command_is_set() {{ return 0; }}
gg_container_shell_command_runtime_bin() {{ echo {shlex.quote(str(runtime))}; }}
gg_container_bind_destination_exists() {{ return 0; }}
gg_print_version_summary() {{ :; }}
gg_run_container_shell_script() {{ echo called >> {shlex.quote(str(calls))}; echo 'fixture versions'; }}
gg_require_versions_dump fixture
"""
    def run():
        return subprocess.run(["bash", "-c", script], cwd=REPO_ROOT,
                              env={**os.environ, "GG_LOCK_ACQUIRE_TIMEOUT_SECONDS": "1"},
                              capture_output=True, text=True, timeout=20)
    first = run()
    assert first.returncode == 0, first.stdout + first.stderr
    cache = workspace / "downloads/version_inventory"
    metadata_store.pack(cache, writers_stopped=True, delete_originals=True)
    lock = cache / ".versions-cache.lock"
    with shared_namespace_lock.namespace_lock(lock, exclusive=True):
        owner = Path(str(lock) + ".namespace-v1/gate/owner.json")
        before = owner.read_bytes()
        hit = run()
        assert hit.returncode == 0 and "reused verified" in hit.stdout, hit.stdout + hit.stderr
        assert owner.read_bytes() == before
        image.write_text("new fixture identity")
        cold = run()
        assert cold.returncode != 0 and "Timed out" in cold.stderr, cold.stdout + cold.stderr
        assert owner.read_bytes() == before
    assert calls.read_text().splitlines() == ["called", "called"]
    assert len(list((workspace / "output/versions").glob("run.*.log"))) == 3

    # Slow inventory probing must leave the publisher guard available to other
    # contexts. Its successful payload is still published under that guard.
    collecting, release = tmp_path / "collecting", tmp_path / "release-collection"
    pause = (f"touch {shlex.quote(str(collecting))}; "
             f"while [[ ! -e {shlex.quote(str(release))} ]]; do sleep 0.02; done; ")
    delayed = script.replace("echo 'fixture versions';", pause + "echo 'fixture versions';")
    process = subprocess.Popen(["bash", "-c", delayed], cwd=REPO_ROOT,
                               env={**os.environ, "GG_LOCK_ACQUIRE_TIMEOUT_SECONDS": "1"},
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try:
        deadline = time.monotonic() + 15
        while not collecting.exists() and process.poll() is None and time.monotonic() < deadline:
            time.sleep(0.02)
        assert collecting.exists(), "inventory collector did not start"
        with shared_namespace_lock.namespace_lock(lock, exclusive=True, nonblocking=True) as acquired:
            assert acquired, "slow inventory probing holds the publisher guard"
            owner = Path(str(lock) + ".namespace-v1/gate/owner.json")
            before = owner.read_bytes()
            release.touch()
            time.sleep(0.2)
            assert process.poll() is None and owner.read_bytes() == before
    finally:
        release.touch(exist_ok=True)
        try:
            stdout, stderr = process.communicate(timeout=20)
        except subprocess.TimeoutExpired:
            process.kill()
            process.communicate()
            raise
    assert process.returncode == 0, stdout + stderr
    assert calls.read_text().splitlines() == ["called"] * 3
    assert not list(cache.rglob("gate/owner.json"))


@pytest.mark.parametrize("copied_shim", [False, True])
def test_version_inventory_follows_docker_content_when_tag_is_replaced(tmp_path, copied_shim):
    workspace = tmp_path / "workspace"
    docker = tmp_path / "bin/docker"
    docker.parent.mkdir()
    image_id = tmp_path / "image-id"
    image_id.write_text("sha256:" + "a" * 64 + "\n")
    docker.write_text("#!/bin/sh\ncat " + shlex.quote(str(image_id)) + "\n")
    docker.chmod(0o755)
    calls = tmp_path / "calls"
    runtime = GG_UTIL_PATH.parent / "gg_wrapper_bin/singularity"
    if copied_shim:
        installed = tmp_path / "custom-runtime/singularity"
        installed.parent.mkdir()
        installed.write_bytes(runtime.read_bytes())
        installed.chmod(0o755)
        runtime = installed
    script = f"""
set -euo pipefail
source {shlex.quote(str(GG_UTIL_PATH))}
gg_support_dir={shlex.quote(str(GG_UTIL_PATH.parent))}
gg_workflow_dir={shlex.quote(str(WORKFLOW_DIR))}
gg_workspace_dir={shlex.quote(str(workspace))}
gg_container_image_path={shlex.quote(str(tmp_path / 'missing.sif'))}
export GG_CONTAINER_DOCKER_IMAGE=fixture:latest GG_WRAPPER_IMAGE=fixture:latest
gg_container_shell_command_is_set() {{ return 0; }}
gg_container_shell_command_runtime_bin() {{ echo {shlex.quote(str(runtime))}; }}
gg_container_bind_destination_exists() {{ return 0; }}
gg_print_version_summary() {{ :; }}
gg_run_container_shell_script() {{ echo "$GG_CONTAINER_DOCKER_IMAGE" >> {shlex.quote(str(calls))}; echo "image=$GG_CONTAINER_DOCKER_IMAGE"; }}
gg_require_versions_dump fixture
"""
    env = {**os.environ, "PATH": str(docker.parent) + os.pathsep + os.environ["PATH"]}
    for value in ("a", "a", "b"):
        image_id.write_text("sha256:" + value * 64 + "\n")
        result = subprocess.run(["bash", "-c", script], cwd=REPO_ROOT, env=env,
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
    assert calls.read_text().splitlines() == ["sha256:" + "a" * 64, "sha256:" + "b" * 64]


def _canonical_sha256(payload):
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _write_runtime_release_contract(
    release_root: Path,
    workflow: str,
    *,
    manifest_release_root: Optional[Path] = None,
    additional_files: Optional[dict] = None,
    launch_storage: str = "",
) -> str:
    required_paths = {
        "VERSION",
        f"workflow/{workflow}_entrypoint.sh",
        f"workflow/core/{workflow}_core.sh",
        "workflow/support/artifact_provenance.py",
        "workflow/support/gg_entrypoint_bootstrap.sh",
        "workflow/support/gg_util.sh",
    }
    runtime_paths = required_paths.union(
        RUNTIME_SUPPORT_PATHS,
        {"workflow/support/format_species_constants.py"},
    )
    runtime_paths.update(additional_files or {})
    installed_files = []
    for relative in sorted(runtime_paths):
        source = REPO_ROOT / relative
        target = release_root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if additional_files and relative in additional_files:
            target.write_bytes(additional_files[relative])
        else:
            shutil.copyfile(source, target)
            os.chmod(target, stat.S_IMODE(source.stat().st_mode))
        if launch_storage == "readonly-hardlinks-v1":
            target.chmod(stat.S_IMODE(target.stat().st_mode) & ~0o222)
        installed_files.append(
            {
                "path": relative,
                "mode": stat.S_IMODE(target.stat().st_mode),
                "sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
            }
        )
    physical_release_root = release_root.resolve()
    declared_release_root = (
        manifest_release_root
        if manifest_release_root is not None
        else physical_release_root
    )
    contract = {
        "schema_version": 1,
        "kind": "immutable-genegalleon-runtime-release-v1",
        "workflow": workflow,
        "project_root": str(declared_release_root.parent / "project"),
        "release_root": str(declared_release_root),
        "target_ref": "a" * 40,
        "installed_files": installed_files,
    }
    if launch_storage:
        contract["launch_storage"] = launch_storage
    contract["contract_sha256"] = _canonical_sha256(contract)
    (release_root / ".kfauto-release.json").write_text(
        json.dumps(contract, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    inventory = {item["path"]: item["sha256"] for item in installed_files}
    snapshot = {
        "schema_version": 1,
        "kind": "gridengine-runtime-release-snapshot-v1",
        "project_root": contract["project_root"],
        "workflow": workflow,
        "release_root": str(declared_release_root),
        "target_ref": contract["target_ref"],
        "release_contract_sha256": contract["contract_sha256"],
        "file_sha256": {path: inventory[path] for path in sorted(required_paths)},
    }
    return _canonical_sha256(snapshot)


def test_forward_config_vars_trims_registry_whitespace_for_genome_evolution_entrypoint(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "astral_min_tips=7; "
        "run_species_busco=1; "
        "forward_config_vars_to_container_env gg_genome_evolution_entrypoint.sh; "
        'printf "astral=%s\\nrun_species_busco=%s\\n" '
        '"${SINGULARITYENV_astral_min_tips:-}" "${SINGULARITYENV_run_species_busco:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "astral=7",
        "run_species_busco=1",
    ]


def test_forward_config_vars_includes_species_tree_zip_options(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "species_tree_output_storage=files; "
        "species_tree_zip_compression=store; "
        "species_tree_zip_compression_level=0; "
        "forward_config_vars_to_container_env gg_genome_evolution_entrypoint.sh; "
        'printf "storage=%s\\ncompression=%s\\nlevel=%s\\n" '
        '"${SINGULARITYENV_species_tree_output_storage:-}" '
        '"${SINGULARITYENV_species_tree_zip_compression:-}" '
        '"${SINGULARITYENV_species_tree_zip_compression_level:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "storage=files",
        "compression=store",
        "level=0",
    ]


def test_forward_config_vars_includes_gene_evolution_csubst_nonsyn_recode(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "csubst_nonsyn_recode=dayhoff6; "
        "forward_config_vars_to_container_env gg_gene_evolution_entrypoint.sh; "
        'printf "csubst_nonsyn_recode=%s\\n" '
        '"${SINGULARITYENV_csubst_nonsyn_recode:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "csubst_nonsyn_recode=dayhoff6"


def test_forward_config_vars_includes_binary_foreground_resolver_option(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "csubst_resolve_binary_foreground=yes; "
        "forward_config_vars_to_container_env gg_gene_evolution_entrypoint.sh; "
        'printf "resolver=%s\\n" '
        '"${SINGULARITYENV_csubst_resolve_binary_foreground:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "resolver=yes"


def test_forward_config_vars_includes_gene_evolution_csubst_scan_options(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "run_csubst_scan=1; "
        "csubst_scan_match=all; "
        "csubst_scan_n_permutations=25; "
        "forward_config_vars_to_container_env gg_gene_evolution_entrypoint.sh; "
        'printf "run=%s\\nmatch=%s\\nperm=%s\\n" '
        '"${SINGULARITYENV_run_csubst_scan:-}" '
        '"${SINGULARITYENV_csubst_scan_match:-}" '
        '"${SINGULARITYENV_csubst_scan_n_permutations:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "run=1",
        "match=all",
        "perm=",
    ]


def test_forward_config_vars_includes_gene_summary_csubst_site_nonsyn_recode(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "csubst_site_nonsyn_recode=dayhoff9; "
        "forward_config_vars_to_container_env gg_gene_summary_entrypoint.sh; "
        'printf "csubst_site_nonsyn_recode=%s\\n" '
        '"${SINGULARITYENV_csubst_site_nonsyn_recode:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "csubst_site_nonsyn_recode=dayhoff9"


def test_gene_summary_run_csubst_scan_aa_change_summary_env_override_and_forwarding(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_CONFIG_VARS_PATH))}; "
        "run_csubst_scan_aa_change_summary=0; "
        "GG_GENE_SUMMARY_RUN_CSUBST_SCAN_AA_CHANGE_SUMMARY=1; "
        "gg_apply_registered_env_overrides gg_gene_summary_entrypoint.sh; "
        "forward_config_vars_to_container_env gg_gene_summary_entrypoint.sh; "
        'printf "local=%s\\nforwarded=%s\\n" '
        '"${run_csubst_scan_aa_change_summary}" "${SINGULARITYENV_run_csubst_scan_aa_change_summary:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "local=1",
        "forwarded=1",
    ]


@pytest.mark.parametrize("threshold", ["0.05", "0.1", "0.2"])
def test_gene_summary_duplication_confidence_scoped_override_reaches_container(tmp_path, threshold):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_CONFIG_VARS_PATH))}; "
        "presence_absence_dup_conf_score_threshold=0; "
        f"GG_GENE_SUMMARY_PRESENCE_ABSENCE_DUP_CONF_SCORE_THRESHOLD={threshold}; "
        "gg_apply_registered_env_overrides gg_gene_summary_entrypoint.sh; "
        "forward_config_vars_to_container_env gg_gene_summary_entrypoint.sh; "
        'printf "%s\\n%s\\n%s\\n" "${presence_absence_dup_conf_score_threshold}" '
        '"${SINGULARITYENV_presence_absence_dup_conf_score_threshold:-}" '
        '"${APPTAINERENV_presence_absence_dup_conf_score_threshold:-}"'
    )
    result = run_bash(command, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines() == [threshold] * 3


def test_gene_summary_candidate_site_options_are_forwarded(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "run_csubst_scan_candidate_sites=1; "
        "csubst_scan_candidate_sites_min_support=5; "
        "csubst_scan_candidate_sites_probability_threshold=0.01; "
        "forward_config_vars_to_container_env gg_gene_summary_entrypoint.sh; "
        'printf "run=%s\\nmin=%s\\nq=%s\\n" '
        '"${SINGULARITYENV_run_csubst_scan_candidate_sites:-}" '
        '"${SINGULARITYENV_csubst_scan_candidate_sites_min_support:-}" '
        '"${SINGULARITYENV_csubst_scan_candidate_sites_probability_threshold:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "run=1",
        "min=5",
        "q=0.01",
    ]


def test_gene_summary_candidate_site_scoped_env_override_is_applied(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_CONFIG_VARS_PATH))}; "
        "run_csubst_scan_candidate_sites=0; "
        "csubst_scan_candidate_sites_min_support=5; "
        "GG_GENE_SUMMARY_RUN_CSUBST_SCAN_CANDIDATE_SITES=1; "
        "GG_GENE_SUMMARY_CSUBST_SCAN_CANDIDATE_SITES_MIN_SUPPORT=7; "
        "gg_apply_registered_env_overrides gg_gene_summary_entrypoint.sh; "
        "forward_config_vars_to_container_env gg_gene_summary_entrypoint.sh; "
        'printf "run=%s\\nmin=%s\\nforwarded=%s\\n" '
        '"${run_csubst_scan_candidate_sites}" '
        '"${csubst_scan_candidate_sites_min_support}" '
        '"${SINGULARITYENV_run_csubst_scan_candidate_sites:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "run=1",
        "min=7",
        "forwarded=1",
    ]


def test_export_var_to_container_env_ignores_invalid_variable_name(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "gg_export_var_to_container_env_if_set ' invalid variable'; "
        'printf "%s\\n" ok'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "ok"
    assert "ignoring invalid variable name" in completed.stderr


def test_scheduler_defaults_derives_tool_memory_budget(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TASK_CPUS=4; "
        "GG_MEM_PER_CPU_GB=8; "
        "ensure_gg_scheduler_defaults >/dev/null; "
        'printf "total=%s\\nreserve=%s\\ntool=%s\\n" '
        '"${GG_MEM_TOTAL_GB}" "${GG_MEM_TOOL_RESERVE_GB}" "${GG_MEM_TOOL_GB}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.splitlines() == [
        "total=32",
        "reserve=4",
        "tool=28",
    ]


def test_scheduler_defaults_clamps_manual_tool_memory_to_reserved_budget(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TASK_CPUS=4; "
        "GG_MEM_PER_CPU_GB=8; "
        "GG_MEM_TOTAL_GB=32; "
        "GG_MEM_TOOL_RESERVE_GB=4; "
        "GG_MEM_TOOL_GB=32; "
        "ensure_gg_scheduler_defaults >/dev/null; "
        'printf "tool=%s\\n" "${GG_MEM_TOOL_GB}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "tool=28"


def test_scheduler_defaults_uses_constant_like_reserve_for_large_jobs(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TASK_CPUS=8; "
        "GG_MEM_PER_CPU_GB=32; "
        "ensure_gg_scheduler_defaults >/dev/null; "
        'printf "total=%s\\nreserve=%s\\ntool=%s\\n" '
        '"${GG_MEM_TOTAL_GB}" "${GG_MEM_TOOL_RESERVE_GB}" "${GG_MEM_TOOL_GB}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.splitlines() == [
        "total=256",
        "reserve=4",
        "tool=252",
    ]


def test_apply_registered_env_overrides_uses_entrypoint_prefixes_and_empty_values(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_CONFIG_VARS_PATH))}; "
        "run_assembly=1; "
        "delete_tmp_dir=1; "
        "amalgkit_sra_strategy_query=default; "
        "GG_TRANSCRIPTOME_RUN_ASSEMBLY=0; "
        "GG_TRANSCRIPTOME_DELETE_TMP_DIR=0; "
        "GG_TRANSCRIPTOME_AMALGKIT_SRA_STRATEGY_QUERY=; "
        "gg_apply_registered_env_overrides gg_transcriptome_generation_entrypoint.sh delete_tmp_dir; "
        'printf "run_assembly=%s\\ndelete_tmp_dir=%s\\nstrategy=%s\\n" '
        '"${run_assembly}" "${delete_tmp_dir}" "${amalgkit_sra_strategy_query}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.splitlines() == [
        "run_assembly=0",
        "delete_tmp_dir=0",
        "strategy=",
    ]


def test_apply_registered_env_overrides_keeps_gg_input_prefix(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_CONFIG_VARS_PATH))}; "
        "provider=NCBI; "
        "trait_profile=none; "
        "require_cds=0; "
        "require_gff=0; "
        "require_genome=0; "
        "GG_INPUT_PROVIDER=direct; "
        "GG_INPUT_TRAIT_PROFILE=gift_starter; "
        "GG_INPUT_REQUIRE_CDS=1; "
        "GG_INPUT_REQUIRE_GFF=1; "
        "GG_INPUT_REQUIRE_GENOME=1; "
        "gg_apply_registered_env_overrides gg_input_generation_entrypoint.sh; "
        'printf "provider=%s\\ntrait_profile=%s\\nrequire_cds=%s\\nrequire_gff=%s\\nrequire_genome=%s\\n" '
        '"${provider}" "${trait_profile}" "${require_cds}" "${require_gff}" "${require_genome}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.splitlines() == [
        "provider=direct",
        "trait_profile=gift_starter",
        "require_cds=1",
        "require_gff=1",
        "require_genome=1",
    ]


def test_prepare_entrypoint_runtime_snapshot_copies_core_script_to_job_task_dir(tmp_path):
    workflow_dir = tmp_path / "workflow"
    workspace_dir = tmp_path / "workspace"
    workflow_dir.mkdir()
    (workspace_dir / "output").mkdir(parents=True)
    core_script = workflow_dir / "gg_test_core.sh"
    entrypoint_script = workflow_dir / "gg_test_entrypoint.sh"
    core_script.write_text("echo core\\n", encoding="utf-8")
    entrypoint_script.write_text("echo entrypoint\\n", encoding="utf-8")
    (tmp_path / "VERSION").write_text("0.0.0\\n", encoding="utf-8")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_workflow_dir={shlex.quote(str(workflow_dir))}; "
        f"gg_workspace_dir={shlex.quote(str(workspace_dir))}; "
        f"gg_workspace_output_dir={shlex.quote(str(workspace_dir / 'output'))}; "
        "GG_SCHEDULER_KIND='sge'; "
        "GG_JOB_ID='job:42'; "
        "GG_ARRAY_TASK_ID='task/7'; "
        f"snapshot=$(gg_prepare_entrypoint_runtime_snapshot gg_test_entrypoint.sh {shlex.quote(str(core_script))}); "
        'snapshot_dir="$(dirname "${snapshot}")"; '
        'printf "snapshot=%s\\n" "${snapshot}"; '
        'printf "core=%s\\n" "$([[ -s "${snapshot}" ]] && echo 1 || echo 0)"; '
        'printf "entrypoint=%s\\n" "$([[ -s "${snapshot_dir}/gg_test_entrypoint.sh" ]] && echo 1 || echo 0)"; '
        'printf "version=%s\\n" "$([[ -s "${snapshot_dir}/VERSION" ]] && echo 1 || echo 0)"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    lines = completed.stdout.splitlines()
    assert lines[0].endswith("/runtime/gg_test_entrypoint/job_42_task_7/gg_test_core.sh")
    assert lines[1:] == [
        "core=1",
        "entrypoint=1",
        "version=1",
    ]


def test_local_entrypoint_runtime_snapshot_dirs_are_process_unique(tmp_path):
    workspace_dir = tmp_path / "workspace"
    (workspace_dir / "output").mkdir(parents=True)
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_workspace_dir={shlex.quote(str(workspace_dir))}; "
        f"gg_workspace_output_dir={shlex.quote(str(workspace_dir / 'output'))}; "
        "GG_SCHEDULER_KIND=local; GG_JOB_ID=1; GG_ARRAY_TASK_ID=1; "
        "gg_entrypoint_runtime_snapshot_dir gg_test_entrypoint.sh"
    )

    first_completed = run_bash(command, cwd=tmp_path)
    second_completed = run_bash(command, cwd=tmp_path)

    assert first_completed.returncode == 0, first_completed.stderr
    assert second_completed.returncode == 0, second_completed.stderr
    first = first_completed.stdout.strip()
    second = second_completed.stdout.strip()
    assert first != second
    assert first.endswith("_1")
    assert second.endswith("_1")


@pytest.mark.parametrize("root", ["/", "//", "/./", "/usr/..", "alias", "env"])
def test_scratch_rejects_filesystem_root_before_creating_runtime_dirs(tmp_path, root):
    alias = tmp_path / "root"
    alias.symlink_to("/", target_is_directory=True)
    result = subprocess.run(
        ["bash", "-c", '''
source "$1/gg_tmp_storage.sh"
GG_COMMON_TMP_ROOT=$2
TMPDIR=$3
unset PYTHONPYCACHEPREFIX
gg_private_runtime_tmp() { echo "unexpected creation" >&2; return 1; }
gg_set_python_pycacheprefix
''', "scratch", str(GG_UTIL_PATH.parent), str(alias) if root == "alias" else root, str(alias)],
        text=True, capture_output=True,
    )
    assert result.returncode != 0
    assert "filesystem root" in result.stderr
    assert "unexpected creation" not in result.stderr


def test_entrypoint_pycache_rejects_a_precreated_symlink(tmp_path):
    tmp_root = tmp_path / "tmp"
    attacker_dir = tmp_path / "attacker"
    tmp_root.mkdir()
    attacker_dir.mkdir()
    runtime = tmp_root / f".genegalleon-runtime-{os.getuid()}"
    runtime.mkdir(mode=0o700)
    cache_path = runtime / "pycache"
    cache_path.symlink_to(attacker_dir, target_is_directory=True)
    command = (
        "unset PYTHONPYCACHEPREFIX; "
        f"GG_COMMON_TMP_ROOT=workspace; gg_workspace_dir={shlex.quote(str(tmp_root))}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_BOOTSTRAP_PATH))}; "
        "gg_configure_python_pycacheprefix"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert "Refusing unsafe runtime temporary child" in completed.stderr


def test_entrypoint_pycache_creates_an_owned_private_directory(tmp_path):
    tmp_root = tmp_path / "tmp"
    tmp_root.mkdir()
    command = (
        "unset PYTHONPYCACHEPREFIX; "
        f"GG_COMMON_TMP_ROOT=workspace; gg_workspace_dir={shlex.quote(str(tmp_root))}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_BOOTSTRAP_PATH))}; "
        "gg_configure_python_pycacheprefix; "
        "printf '%s\\n' \"${PYTHONPYCACHEPREFIX}\""
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    cache_path = Path(completed.stdout.strip())
    assert cache_path == tmp_root / f".genegalleon-runtime-{os.getuid()}" / "pycache"
    assert stat.S_IMODE(cache_path.stat().st_mode) == 0o700


def test_resolve_physical_path_fails_when_the_parent_does_not_exist(tmp_path):
    missing_path = tmp_path / "missing" / "result.txt"
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_resolve_physical_path {shlex.quote(str(missing_path))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert completed.stdout == ""


def test_workspace_pfam_le_dir_is_under_downloads_dedicated_folder(tmp_path):
    project_dir = tmp_path / "project"
    project_dir.mkdir()
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; workspace_pfam_le_dir {shlex.quote(str(project_dir))}"

    completed = run_bash(command, cwd=tmp_path)
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(project_dir / "downloads" / "pfam" / "Pfam_LE")


def test_ensure_uniprot_sprot_metadata_tsv_builds_runtime_meta_from_runtime_dat(tmp_path):
    workspace_dir = tmp_path / "workspace"
    runtime_prefix = workspace_dir / "downloads" / "uniprot_sprot" / "uniprot_sprot"
    runtime_dat = runtime_prefix.with_suffix(".dat.gz")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"workspace_dir={shlex.quote(str(workspace_dir))}; "
        f"runtime_prefix={shlex.quote(str(runtime_prefix))}; "
        f"runtime_dat={shlex.quote(str(runtime_dat))}; "
        'mkdir -p "$(dirname "${runtime_prefix}")" "$(dirname "${workspace_dir}/downloads/locks/.x")"; '
        "printf 'ID   TEST1_HUMAN              Reviewed;         100 AA.\\nAC   P12345;\\nOS   Homo sapiens (Human).\\nOX   NCBI_TaxID=9606;\\n//\\n' "
        '| gzip -c > "${runtime_dat}"; '
        'gzip() { touch standalone-gzip-called; command gzip "$@"; }; '
        'meta_path=$(ensure_uniprot_sprot_metadata_tsv "${workspace_dir}" "${runtime_prefix}"); '
        'printf "meta=%s\\n" "${meta_path}"; '
        'test -s "${meta_path}"; printf "size=%s\\n" "$?"; '
        "python -c \"import gzip,sys; t=gzip.open(sys.argv[1],'rt',encoding='utf-8').read(); "
        "print('has_taxid=' + ('1' if 'taxid' in t else '0')); "
        "print('has_accession=' + ('1' if 'P12345' in t else '0'))\" \"${meta_path}\""
    )

    completed = run_bash(command, cwd=tmp_path)
    assert completed.returncode == 0, completed.stderr
    assert not (tmp_path / "standalone-gzip-called").exists()
    lines = completed.stdout.strip().splitlines()
    assert lines[0] == f"meta={runtime_prefix}.meta.tsv.gz"
    assert lines[1] == "size=0"
    assert lines[2] == "has_taxid=1"
    assert lines[3] == "has_accession=1"


def test_ensure_uniprot_sprot_metadata_tsv_falls_back_to_runtime_path_for_sys_prefix(tmp_path):
    workspace_dir = tmp_path / "workspace"
    runtime_prefix = workspace_dir / "downloads" / "uniprot_sprot" / "uniprot_sprot"
    runtime_dat = runtime_prefix.with_suffix(".dat.gz")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"workspace_dir={shlex.quote(str(workspace_dir))}; "
        f"runtime_prefix={shlex.quote(str(runtime_prefix))}; "
        f"runtime_dat={shlex.quote(str(runtime_dat))}; "
        'mkdir -p "$(dirname "${runtime_prefix}")" "$(dirname "${workspace_dir}/downloads/locks/.x")"; '
        "printf 'ID   TEST2_HUMAN              Reviewed;         100 AA.\\nAC   Q99999;\\nOS   Homo sapiens (Human).\\nOX   NCBI_TaxID=9606;\\n//\\n' "
        '| gzip -c > "${runtime_dat}"; '
        'meta_path=$(ensure_uniprot_sprot_metadata_tsv "${workspace_dir}" "/usr/local/db/uniprot_sprot"); '
        'printf "meta=%s\\n" "${meta_path}"; '
        'test -s "${meta_path}"; printf "size=%s\\n" "$?"'
    )

    completed = run_bash(command, cwd=tmp_path)
    assert completed.returncode == 0, completed.stderr
    lines = completed.stdout.strip().splitlines()
    assert lines[0] == f"meta={runtime_prefix}.meta.tsv.gz"
    assert lines[1] == "size=0"


def test_uniprot_metadata_replaces_a_truncated_runtime_dat_cache(tmp_path):
    workspace_dir = tmp_path / "workspace"
    runtime_prefix = workspace_dir / "downloads" / "uniprot_sprot" / "uniprot_sprot"
    runtime_dat = runtime_prefix.with_suffix(".dat.gz")
    runtime_dat.parent.mkdir(parents=True)
    runtime_dat.write_bytes(b"truncated gzip cache")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"workspace_dir={shlex.quote(str(workspace_dir))}; "
        f"runtime_prefix={shlex.quote(str(runtime_prefix))}; "
        f"runtime_dat={shlex.quote(str(runtime_dat))}; "
        "curl() { "
        "printf 'ID   REPLACED_HUMAN           Reviewed;         100 AA.\\nAC   R12345;\\n//\\n' "
        '| gzip -c > "${!#}"; }; '
        'meta_path=$(ensure_uniprot_sprot_metadata_tsv "${workspace_dir}" "${runtime_prefix}"); '
        'gzip -t "${runtime_dat}"; '
        "python -c \"import gzip,sys; t=gzip.open(sys.argv[1],'rt',encoding='utf-8').read(); "
        "print('has_replacement=' + ('1' if 'R12345' in t else '0'))\" \"${meta_path}\""
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "has_replacement=1"


def test_uniprot_dat_download_rejects_truncated_gzip_without_publishing(tmp_path):
    cached = tmp_path / "runtime.dat.gz"
    cached.write_bytes(b"previous cache")
    download = tmp_path / "download.gz"
    download.write_bytes(gzip.compress(b"ID   TEST1_HUMAN\nAC   P12345;\n//\n")[:-4])
    completed = run_bash(
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        'curl() { cp download.gz "${!#}"; }; '
        '_prepare_uniprot_sprot_meta_to_file meta.tsv.gz system runtime',
        cwd=tmp_path,
    )
    assert completed.returncode != 0
    assert cached.read_bytes() == b"previous cache"
    assert set(tmp_path.iterdir()) == {cached, download}


def test_uniprot_metadata_preserves_parse_error_for_intact_gzip(tmp_path):
    cached = tmp_path / "runtime.dat.gz"
    cached.write_bytes(gzip.compress(b"ID   TEST1_HUMAN\nAC   P12345;\nDR   GO; invalid\n//\n"))
    (tmp_path / "system.dat.gz").write_bytes(gzip.compress(b"ID   TEST2_HUMAN\nAC   Q12345;\n//\n"))
    completed = run_bash(
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        'curl() { touch unexpected-download; return 1; }; '
        '_prepare_uniprot_sprot_meta_to_file meta.tsv.gz system runtime',
        cwd=tmp_path,
    )
    assert completed.returncode != 0
    assert "Malformed UniProt GO" in completed.stderr
    assert not (tmp_path / "meta.tsv.gz").exists()
    assert not (tmp_path / "unexpected-download").exists()


def test_gg_array_download_once_accepts_nonempty_ready_marker(tmp_path):
    lock_file = tmp_path / "locks" / "artifact.lock"
    marker_file = tmp_path / "runtime" / ".artifact.ready"
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"marker_file={shlex.quote(str(marker_file))}; "
        "SECONDS=0; "
        f'gg_array_download_once {shlex.quote(str(lock_file))} "$marker_file" "marker artifact" '
        'gg_write_ready_marker "$marker_file"; '
        "status=$?; "
        "heartbeat_elapsed=$SECONDS; "
        'printf "%s\\n%s\\n" "$status" "$heartbeat_elapsed"; '
        'wc -c < "$marker_file"; '
        'cat "$marker_file"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    lines = completed.stdout.strip().splitlines()
    assert lines[0] == "0"
    assert int(lines[1]) < 5, f"heartbeat shutdown took {lines[1]}s"
    assert int(lines[2]) > 0
    assert lines[3] == "ready"


def test_download_busco_lineage_to_runtime_merges_into_existing_runtime_db(tmp_path):
    runtime_db = tmp_path / "workspace" / "downloads" / "busco_downloads"
    existing_lineage = runtime_db / "lineages" / "existing_odb12"
    existing_lineage.mkdir(parents=True)
    (existing_lineage / "dataset.cfg").write_text("existing\n", encoding="utf-8")
    placement_dir = runtime_db / "placement_files"
    placement_dir.mkdir(parents=True)
    (placement_dir / "mapping.txt").write_text("mapping\n", encoding="utf-8")
    ready_marker = runtime_db / "lineages" / "eukaryota_odb12" / ".download.ready"
    runtime_lineage = runtime_db / "lineages" / "eukaryota_odb12"

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "busco() { "
        'test "$1" = --download_path && test "$3" = --download && test "$4" = eukaryota_odb12 || return 2; '
        'case "$2" in */busco_downloads/.download.eukaryota_odb12.*) ;; *) return 3 ;; esac; '
        'mkdir -p "$2/lineages/eukaryota_odb12/info" "$2/placement_files"; '
        'printf "new\\n" > "$2/lineages/eukaryota_odb12/dataset.cfg"; '
        'printf "placement\\n" > "$2/placement_files/new_mapping.txt"; '
        'printf "versions\\n" > "$2/file_versions.tsv"; '
        "}; "
        f'_download_busco_lineage_to_runtime "eukaryota_odb12" '
        f"{shlex.quote(str(runtime_db))} "
        f"{shlex.quote(str(runtime_lineage))} "
        f"{shlex.quote(str(ready_marker))}; "
        "status=$?; "
        'printf "%s\\n" "$status"; '
        f'test -s {shlex.quote(str(runtime_lineage / "dataset.cfg"))}; printf "new=%s\\n" "$?"; '
        f'test -s {shlex.quote(str(existing_lineage / "dataset.cfg"))}; printf "existing=%s\\n" "$?"; '
        f'test -s {shlex.quote(str(placement_dir / "mapping.txt"))}; printf "mapping=%s\\n" "$?"; '
        f'test -s {shlex.quote(str(placement_dir / "new_mapping.txt"))}; printf "new_mapping=%s\\n" "$?"; '
        f'test -s {shlex.quote(str(ready_marker))}; printf "ready=%s\\n" "$?"; '
        f'test "$(find {shlex.quote(str(runtime_db))} -maxdepth 1 -name ".download.*" | wc -l)" -eq 0; '
        'printf "staging_removed=%s\\n" "$?"; '
        'test ! -e busco_downloads; printf "home_cache_untouched=%s\\n" "$?"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "0",
        "new=0",
        "existing=0",
        "mapping=0",
        "new_mapping=0",
        "ready=0",
        "staging_removed=0",
        "home_cache_untouched=0",
    ]


def test_failed_busco_download_keeps_partial_data_out_of_runtime(tmp_path):
    runtime_db = tmp_path / "workspace" / "downloads" / "busco_downloads"
    lineage = runtime_db / "lineages" / "eukaryota_odb12"
    runtime_db.mkdir(parents=True)
    ready_marker = lineage / ".download.ready"
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "busco() { "
        'test "$1" = --download_path && test "$3" = --download || return 2; '
        'mkdir -p "$2/lineages/eukaryota_odb12"; '
        'printf "incomplete\\n" > "$2/lineages/eukaryota_odb12/dataset.cfg"; '
        "return 1; "
        "}; "
        f'if _download_busco_lineage_to_runtime eukaryota_odb12 {shlex.quote(str(runtime_db))} '
        f'{shlex.quote(str(lineage))} {shlex.quote(str(ready_marker))}; then exit 91; fi; '
        f'test ! -e {shlex.quote(str(lineage))}; printf "published=%s\\n" "$?"; '
        f'test ! -e {shlex.quote(str(ready_marker))}; printf "ready=%s\\n" "$?"; '
        f'test "$(find {shlex.quote(str(runtime_db))} -maxdepth 1 -name ".download.*" | wc -l)" -eq 1; '
        'printf "partial_retained=%s\\n" "$?"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "published=0",
        "ready=0",
        "partial_retained=0",
    ]


def test_ete_taxonomy_build_writes_intermediates_beside_workspace_db(tmp_path):
    fake = tmp_path / "fake" / "ete4"
    (fake / "ncbi_taxonomy").mkdir(parents=True)
    (fake / "__init__.py").write_text(
        "from pathlib import Path\n"
        "import os\n"
        "class NCBITaxa:\n"
        "    def __init__(self, dbfile, taxdump_file, update):\n"
        "        Path(dbfile).write_text(os.getcwd())\n"
        "        Path('taxa.tab').write_text('intermediate')\n",
        encoding="utf-8",
    )
    (fake / "ncbi_taxonomy" / "__init__.py").write_text("", encoding="utf-8")
    (fake / "ncbi_taxonomy" / "ncbiquery.py").write_text(
        "def is_taxadb_up_to_date(_dbfile):\n    return False\n", encoding="utf-8",
    )
    db_dir = tmp_path / "workspace" / "downloads" / "ete_taxonomy"
    db_dir.mkdir(parents=True)
    db_file = db_dir / "taxa.sqlite"
    taxdump = db_dir / "taxdump.tar.gz"
    taxdump.write_bytes(b"test fixture")
    home = tmp_path / "home"
    home.mkdir()

    completed = run_bash(
        f"export HOME={shlex.quote(str(home))} PYTHONPATH={shlex.quote(str(fake.parent))}; "
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"_ensure_ete_taxonomy_db_locked {shlex.quote(str(db_file))} {shlex.quote(str(taxdump))}",
        cwd=tmp_path,
    )

    assert completed.returncode == 0, completed.stderr
    assert db_file.read_text() == str(db_dir)
    assert (db_dir / "taxa.tab").read_text() == "intermediate"
    assert not (tmp_path / "taxa.tab").exists()


def test_contamination_rank_normalizes_superkingdom_for_amalgkit(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; gg_normalize_contamination_removal_rank_for_amalgkit superkingdom"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "domain"


def test_contamination_rank_normalizes_domain_for_remove_contaminated_sequences(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "gg_normalize_contamination_removal_rank_for_remove_contaminated_sequences domain"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "superkingdom"


def test_entrypoint_bootstrap_resolves_workflow_dir_from_sourced_bootstrap_when_entrypoint_is_spooled(tmp_path):
    unrelated_submit_dir = tmp_path / "submit"
    unrelated_submit_dir.mkdir()
    expected_workflow_dir = GG_ENTRYPOINT_BOOTSTRAP_PATH.parents[1]

    command = (
        f"source {shlex.quote(str(GG_ENTRYPOINT_BOOTSTRAP_PATH))}; "
        f"export SLURM_SUBMIT_DIR={shlex.quote(str(unrelated_submit_dir))}; "
        f"export PBS_O_WORKDIR={shlex.quote(str(unrelated_submit_dir))}; "
        f"cd {shlex.quote(str(unrelated_submit_dir))}; "
        "gg_set_workflow_dir /var/spool/slurm/d/job15582515/slurm_script; "
        'printf "%s\\n" "${gg_workflow_dir}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(expected_workflow_dir)


def test_all_entrypoint_locators_try_later_project_directory_for_spooled_scripts(tmp_path, monkeypatch):
    monkeypatch.setenv("gg_workspace_dir", str(tmp_path / "workspace"))
    workflow_dir = GG_ENTRYPOINT_BOOTSTRAP_PATH.parents[1]
    repo_root = workflow_dir.parent
    unrelated_submit_dir = tmp_path / "submit"
    unrelated_submit_dir.mkdir()

    for entrypoint in sorted(workflow_dir.glob("gg_*_entrypoint.sh")):
        text = entrypoint.read_text(encoding="utf-8")
        start = text.index("# Resolve workflow paths for local and scheduler-spooled execution.")
        end = text.index("gg_entrypoint_name=", start)
        spooled_script = tmp_path / f"{entrypoint.stem}-slurm_script"
        spooled_script.write_text(
            "#!/usr/bin/env bash\n"
            "set -euo pipefail\n" + text[start:end] + 'printf "resolved=%s\\n" "${gg_workflow_dir}"\n',
            encoding="utf-8",
        )
        command = (
            f"export SLURM_SUBMIT_DIR={shlex.quote(str(unrelated_submit_dir))}; "
            f"export PBS_O_WORKDIR={shlex.quote(str(repo_root))}; "
            f"cd {shlex.quote(str(repo_root))}; "
            f"bash {shlex.quote(str(spooled_script))}"
        )

        completed = run_bash(command, cwd=tmp_path)

        assert completed.returncode == 0, f"{entrypoint.name}: {completed.stderr}"
        assert completed.stdout.strip() == f"resolved={workflow_dir}"


def test_spooled_entrypoint_binds_to_verified_explicit_runtime_release(tmp_path):
    release_root = tmp_path / "release-a"
    snapshot = _write_runtime_release_contract(release_root, "gg_genome_evolution")
    shadow_workflow = tmp_path / "project-b" / "workflow"
    (shadow_workflow / "support").mkdir(parents=True)
    for relative in (
        "support/gg_entrypoint_bootstrap.sh",
        "support/gg_util.sh",
        "gg_path_defaults.sh",
        "gg_common_params.sh",
    ):
        source = WORKFLOW_DIR / relative
        target = shadow_workflow / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)

    entrypoint = WORKFLOW_DIR / "gg_genome_evolution_entrypoint.sh"
    text = entrypoint.read_text(encoding="utf-8")
    start = text.index("# Resolve workflow paths for local and scheduler-spooled execution.")
    end = text.index("gg_entrypoint_name=", start)
    spooled_script = tmp_path / "spool" / "job_script"
    spooled_script.parent.mkdir()
    spooled_script.write_text(
        "#!/usr/bin/env bash\nset -euo pipefail\n"
        + text[start:end]
        + 'printf "resolved=%s\\n" "${gg_workflow_dir}"\n',
        encoding="utf-8",
    )
    command = (
        f"export KFAUTO_RUNTIME_RELEASE_ROOT={shlex.quote(str(release_root))}; "
        f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
        f"cd {shlex.quote(str(shadow_workflow.parent))}; "
        f"bash {shlex.quote(str(spooled_script))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == f"resolved={release_root.resolve() / 'workflow'}"

    provenance = release_root / "workflow/support/artifact_provenance.py"
    provenance.write_text(provenance.read_text(encoding="utf-8") + "# tampered\n", encoding="utf-8")
    tampered = run_bash(command, cwd=tmp_path)
    assert tampered.returncode != 0
    assert "Explicit runtime release file changed" in tampered.stderr


def test_explicit_runtime_bootstrap_can_bind_a_host_python_without_changing_default(tmp_path):
    release = tmp_path / "release"
    snapshot = _write_runtime_release_contract(release, "gg_genome_evolution")
    tools = tmp_path / "bin"
    tools.mkdir()
    called = tmp_path / "default-called"
    python = tools / "python"
    python.write_text(f"#!/bin/sh\nprintf called > {shlex.quote(str(called))}\nexit 39\n")
    python.chmod(0o755)
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (f"source {shlex.quote(str(bootstrap))}; "
               f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
               f"export PATH={shlex.quote(str(tools))}:/usr/bin:/bin; "
               "unset GG_BOOTSTRAP_PYTHON; "
               f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_genome_evolution")
    default = run_bash(command, cwd=tmp_path)
    assert default.returncode == 39 and called.exists()
    called.unlink()
    explicit = run_bash(command.replace("unset GG_BOOTSTRAP_PYTHON;",
                        f"export GG_BOOTSTRAP_PYTHON={shlex.quote(sys.executable)};"), cwd=tmp_path)
    assert explicit.returncode == 0, explicit.stderr
    assert not called.exists()
    invalid = str(tmp_path / "missing-python; touch unexpected")
    rejected = run_bash(command.replace("unset GG_BOOTSTRAP_PYTHON;",
                        f"export GG_BOOTSTRAP_PYTHON={shlex.quote(invalid)};"), cwd=tmp_path)
    assert rejected.returncode != 0 and not called.exists()
    assert not (tmp_path / "unexpected").exists()


@pytest.mark.parametrize(
    "relative",
    (
        "workflow/gg_path_defaults.sh",
        "workflow/gg_common_params.sh",
        "workflow/support/gg_core_bootstrap.sh",
        "workflow/support/gg_site_runtime.sh",
        "workflow/support/gg_tmp_storage.sh",
        "workflow/support/gg_entrypoint_config_vars.sh",
        "workflow/support/resource_metrics.py",
        "workflow/support/gg_shared_lock.sh",
        "workflow/support/gg_util/01_runtime_config.sh",
        "workflow/support/gg_util/11_fasta.sh",
    ),
)
def test_explicit_runtime_release_rejects_tampered_shell_execution_closure(tmp_path, relative):
    release_root = tmp_path / "release-a"
    snapshot = _write_runtime_release_contract(release_root, "gg_genome_evolution")
    marker = tmp_path / "tampered-code-executed"
    tampered_path = release_root / relative
    tampered_path.write_text(
        tampered_path.read_text(encoding="utf-8")
        + f"\nprintf tampered > {shlex.quote(str(marker))}\n",
        encoding="utf-8",
    )
    bootstrap = release_root / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (
        f"export KFAUTO_RUNTIME_RELEASE_ROOT={shlex.quote(str(release_root))}; "
        f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
        f"source {shlex.quote(str(bootstrap))} && "
        "gg_entrypoint_initialize /var/spool/ge/job 1 gg_genome_evolution && "
        'source "${gg_workflow_dir}/support/gg_util.sh"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert f"Explicit runtime release file changed: {relative}" in completed.stderr
    assert not marker.exists()


def test_explicit_runtime_release_rejects_tampered_nonclosure_inventory_file(tmp_path):
    release_root = tmp_path / "release-a"
    snapshot = _write_runtime_release_contract(release_root, "gg_genome_evolution")
    relative = "workflow/support/format_species_constants.py"
    tampered_path = release_root / relative
    tampered_path.write_text(
        tampered_path.read_text(encoding="utf-8") + "# tampered\n",
        encoding="utf-8",
    )
    bootstrap = release_root / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (
        f"export KFAUTO_RUNTIME_RELEASE_ROOT={shlex.quote(str(release_root))}; "
        f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
        f"source {shlex.quote(str(bootstrap))}; "
        "gg_set_workflow_dir /var/spool/ge/job "
        f"{shlex.quote(str(bootstrap))} gg_genome_evolution"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert f"Explicit runtime release file changed: {relative}" in completed.stderr


@pytest.mark.parametrize("replacement", ["symlink_leaf", "symlink_parent", "fifo"])
def test_explicit_runtime_release_rejects_redirected_or_nonregular_inventory(tmp_path, replacement):
    release = tmp_path / "release"
    snapshot = _write_runtime_release_contract(release, "gg_input_generation")
    leaf = release / "workflow/support/format_species_constants.py"
    if replacement == "symlink_parent":
        parent = release / "workflow/support/gg_util"
        outside = tmp_path / "retained_helpers"
        parent.rename(outside)
        parent.symlink_to(outside, target_is_directory=True)
    else:
        outside = tmp_path / "retained_file"
        leaf.rename(outside)
        if replacement == "fifo":
            os.mkfifo(leaf)
        else:
            leaf.symlink_to(outside)
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (f"source {shlex.quote(str(bootstrap))}; "
               f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
               f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation")
    result = subprocess.run(["bash", "-lc", command], cwd=tmp_path,
                            capture_output=True, text=True, timeout=15)
    assert result.returncode != 0
    assert "Explicit runtime release file" in result.stderr


@pytest.mark.parametrize("mutation", ["file", "directory", "manifest"])
def test_explicit_runtime_release_fences_changes_after_earlier_reads(tmp_path, mutation):
    release = tmp_path / "release"
    marker = b"late inventory read triggers a concurrent fixture mutation\n"
    snapshot = _write_runtime_release_contract(release, "gg_input_generation",
                                               additional_files={"zz-last-read.txt": marker})
    # The mutation is triggered by a late content read, independent of whether
    # the validator uses Path.read_bytes or a descriptor-backed stream.
    wrapper = tmp_path / "python-proof"
    wrapper.write_text(
        f"#!{sys.executable}\n"
        "import hashlib,os,shutil,sys\nfrom pathlib import Path\n"
        "code=sys.stdin.read(); sys.argv=sys.argv[1:]; original=hashlib.sha256; fired=False\n"
        f"root=Path({str(release)!r}); marker={marker!r}\n"
        "def mutate(data):\n"
        " global fired\n"
        " if fired or data != marker:return\n"
        " fired=True\n"
        + (" (root/'VERSION').write_bytes(b'changed after verification\\n')\n" if mutation == "file" else
           " parent=root/'workflow/support'; retained=root/'retained-support'; parent.rename(retained); shutil.copytree(retained,parent)\n" if mutation == "directory" else
           " path=root/'.kfauto-release.json'; path.write_text(path.read_text()+'\\n')\n")
        + "class Hasher:\n"
        " def __init__(self,data=b''):mutate(data);self.inner=original(data)\n"
        " def update(self,data):mutate(data);self.inner.update(data)\n"
        " def hexdigest(self):return self.inner.hexdigest()\n"
        "hashlib.sha256=Hasher\nexec(compile(code,'<native-bootstrap>','exec'))\n",
        encoding="utf-8",
    )
    wrapper.chmod(0o755)
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (f"source {shlex.quote(str(bootstrap))}; "
               f"export GG_BOOTSTRAP_PYTHON={shlex.quote(str(wrapper))}; "
               f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
               f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation")
    result = run_bash(command, tmp_path)
    assert result.returncode != 0, result.stdout
    assert ("file changed: VERSION" if mutation == "file" else
            "directory changed:" if mutation == "directory" else
            "manifest changed during verification") in result.stderr


@pytest.mark.parametrize("cpus", [1, 2, 16])
def test_explicit_runtime_release_overlaps_slow_reads_within_cpu_limit(tmp_path, cpus):
    release = tmp_path / "release"
    snapshot = _write_runtime_release_contract(
        release, "gg_input_generation",
        additional_files={f"workflow/support/slow/file{index:02d}.txt": b"fixture\n" for index in range(32)},
    )
    wrapper = tmp_path / "python-latency"
    wrapper.write_text(
        f"#!{sys.executable}\n"
        "import hashlib,json,sys,threading,time\n"
        "code=sys.stdin.read();sys.argv=sys.argv[1:];original=hashlib.sha256;threads=set();deliveries=0\n"
        "def delay(data):\n"
        " global deliveries\n"
        " if data:\n"
        "  deliveries+=1\n"
        "  if deliveries>16:time.sleep(.02)\n"
        "  threads.add(threading.current_thread().name)\n"
        "class Hasher:\n"
        " def __init__(self,data=b''):delay(data);self.inner=original(data)\n"
        " def update(self,data):delay(data);self.inner.update(data)\n"
        " def hexdigest(self):return self.inner.hexdigest()\n"
        "hashlib.sha256=Hasher\nexec(compile(code,'<slow-input-fixture>','exec'))\n"
        "print('WORKERS='+json.dumps(sorted(threads-{'MainThread'})),file=sys.stderr)\n",
        encoding="utf-8",
    )
    wrapper.chmod(0o755)
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (f"source {shlex.quote(str(bootstrap))}; "
               "unset SLURM_CPUS_PER_TASK NSLOTS PBS_NP; "
               f"export GG_TASK_CPUS={cpus} GG_BOOTSTRAP_PYTHON={shlex.quote(str(wrapper))}; "
               f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
               f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation")
    result = run_bash(command, tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == str(release.resolve() / "workflow")
    workers = json.loads(next(line[8:] for line in result.stderr.splitlines() if line.startswith("WORKERS=")))
    assert len(workers) <= min(4, cpus)
    assert bool(workers) is (cpus > 1)


def test_explicit_runtime_release_ignores_spooled_bootstrap_hint(tmp_path):
    release_root = tmp_path / "release-a"
    snapshot = _write_runtime_release_contract(release_root, "gg_genome_evolution")
    bootstrap = release_root / "workflow/support/gg_entrypoint_bootstrap.sh"
    spooled_path = "/var/spool/ge/kf52/job_scripts/125396259"
    command = (
        f"export KFAUTO_RUNTIME_RELEASE_ROOT={shlex.quote(str(release_root))}; "
        f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
        f"source {shlex.quote(str(bootstrap))}; "
        f"gg_set_workflow_dir {shlex.quote(spooled_path)} "
        f"{shlex.quote(spooled_path)} gg_genome_evolution; "
        'printf "resolved=%s\\n" "${gg_workflow_dir}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == f"resolved={release_root.resolve() / 'workflow'}"

    shadowed_command = (
        f"export KFAUTO_RUNTIME_RELEASE_ROOT={shlex.quote(str(release_root))}; "
        f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
        f"source {shlex.quote(str(GG_ENTRYPOINT_BOOTSTRAP_PATH))}; "
        f"gg_set_workflow_dir {shlex.quote(spooled_path)} "
        f"{shlex.quote(spooled_path)} gg_genome_evolution"
    )
    shadowed = run_bash(shadowed_command, cwd=tmp_path)
    assert shadowed.returncode != 0
    assert "Explicit runtime release bootstrap was shadowed" in shadowed.stderr


def test_explicit_runtime_snapshot_uses_manifest_logical_release_root(tmp_path):
    physical_parent = tmp_path / "physical"
    physical_parent.mkdir()
    logical_parent = tmp_path / "logical"
    logical_parent.symlink_to(physical_parent, target_is_directory=True)
    logical_release_root = logical_parent / "release-a"
    snapshot = _write_runtime_release_contract(
        logical_release_root,
        "gg_gene_evolution",
        manifest_release_root=logical_release_root,
    )
    bootstrap = logical_release_root / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (
        f"export KFAUTO_RUNTIME_RELEASE_ROOT={shlex.quote(str(logical_release_root))}; "
        f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
        f"source {shlex.quote(str(bootstrap))}; "
        "gg_set_workflow_dir /var/spool/ge/kf52/job_scripts/125992353 "
        f"{shlex.quote(str(bootstrap))} gg_gene_evolution; "
        'printf "resolved=%s\\n" "${gg_workflow_dir}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == (
        f"resolved={logical_release_root.resolve() / 'workflow'}"
    )

    mismatched = run_bash(
        command.replace(snapshot, "0" * 64),
        cwd=tmp_path,
    )
    assert mismatched.returncode != 0
    assert f"expected={'0' * 64}" in mismatched.stderr
    assert f"observed={snapshot}" in mismatched.stderr


def test_all_entrypoints_fail_closed_to_explicit_runtime_release_locator():
    for entrypoint in sorted(WORKFLOW_DIR.glob("gg_*_entrypoint.sh")):
        text = entrypoint.read_text(encoding="utf-8")
        locator = text[
            text.index("# Resolve workflow paths for local and scheduler-spooled execution.") :
            text.index("gg_entrypoint_name=", text.index("# Resolve workflow paths"))
        ]
        assert 'if [[ -n "${KFAUTO_RUNTIME_RELEASE_ROOT:-}" ]]; then' in locator
        assert 'gg_bootstrap_bases=("${KFAUTO_RUNTIME_RELEASE_ROOT}")' in locator
        assert "gg_entrypoint_initialize" in locator


def test_add_container_bind_mount_uses_only_singularity_bindpath_for_singularity_runtime(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "singularity_command='singularity exec'; "
        "gg_add_container_bind_mount '/host/workspace:/workspace'; "
        "gg_add_container_bind_mount '/host/workflow:/script'; "
        'printf "GG=%s\\nSB=%s\\nSBP=%s\\nAB=%s\\nABP=%s\\n" '
        '"${GG_CONTAINER_BIND_MOUNTS:-}" "${SINGULARITY_BIND:-}" "${SINGULARITY_BINDPATH:-}" '
        '"${APPTAINER_BIND:-}" "${APPTAINER_BINDPATH:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "GG=/host/workflow:/script,/host/workspace:/workspace",
        "SB=",
        "SBP=/host/workflow:/script,/host/workspace:/workspace",
        "AB=",
        "ABP=",
    ]


def test_add_container_bind_mount_uses_only_apptainer_bindpath_for_apptainer_runtime(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "singularity_command='apptainer exec'; "
        "gg_add_container_bind_mount '/host/workspace:/workspace'; "
        "gg_add_container_bind_mount '/host/workflow:/script'; "
        'printf "GG=%s\\nSB=%s\\nSBP=%s\\nAB=%s\\nABP=%s\\n" '
        '"${GG_CONTAINER_BIND_MOUNTS:-}" "${SINGULARITY_BIND:-}" "${SINGULARITY_BINDPATH:-}" '
        '"${APPTAINER_BIND:-}" "${APPTAINER_BINDPATH:-}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "GG=/host/workflow:/script,/host/workspace:/workspace",
        "SB=",
        "SBP=",
        "AB=",
        "ABP=/host/workflow:/script,/host/workspace:/workspace",
    ]


def test_resolve_annotation_species_prefers_known_model_species(tmp_path):
    species_dir = tmp_path / "species_cds"
    species_dir.mkdir()
    (species_dir / "Cephalotus_follicularis.fa").write_text(">a\nATG\n")
    (species_dir / "Arabidopsis_thaliana.fa").write_text(">a\nATG\n")
    (species_dir / "Oryza_sativa.fa").write_text(">a\nATG\n")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"set -- $(gg_species_names_from_fasta_dir {shlex.quote(str(species_dir))}); "
        'gg_resolve_annotation_species auto "$@"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "Arabidopsis_thaliana"


def test_resolve_annotation_species_uses_first_available_when_no_model_species_exists(tmp_path):
    species_dir = tmp_path / "species_cds"
    species_dir.mkdir()
    (species_dir / "Cephalotus_follicularis.fa").write_text(">a\nATG\n")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"set -- $(gg_species_names_from_fasta_dir {shlex.quote(str(species_dir))}); "
        'gg_resolve_annotation_species auto "$@"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "Cephalotus_follicularis"


def test_resolve_annotation_species_prefers_cross_clade_model_species(tmp_path):
    species_dir = tmp_path / "species_cds"
    species_dir.mkdir()
    (species_dir / "Cephalotus_follicularis.fa").write_text(">a\nATG\n")
    (species_dir / "Danio_rerio.fa").write_text(">a\nATG\n")
    (species_dir / "Escherichia_coli.fa").write_text(">a\nATG\n")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"set -- $(gg_species_names_from_fasta_dir {shlex.quote(str(species_dir))}); "
        'gg_resolve_annotation_species auto "$@"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "Danio_rerio"


def test_resolve_annotation_species_normalizes_legacy_trailing_underscore(tmp_path):
    command = f'source {shlex.quote(str(GG_UTIL_PATH))}; gg_resolve_annotation_species "Arabidopsis_thaliana_"'

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "Arabidopsis_thaliana"


def test_species_name_from_path_or_dot_preserves_taxonomic_qualifiers(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        'printf "%s\\n%s\\n%s\\n%s\\n%s\\n%s\\n%s\\n%s\\n%s\\n%s\\n%s\\n" '
        '"$(gg_species_name_from_path_or_dot "Dictyostelium_cf_discoideum_GCA_054859205.1.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "Bacillus_subtilis_subsp._subtilis_demo.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "Amoeba_sp._JDS-Ruffled.tsv")" '
        '"$(gg_species_name_from_path_or_dot "Arisaema_sp._aooni_longestCDS.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "Asimitellaria_furusei_var._subramosa_busco.full.tsv")" '
        '"$(gg_species_name_from_path_or_dot "Asimitellaria_furusei_var._furusei.cds.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "homo_sapiens.GRCh38.cds.all.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "Amphizonella_sp_longestCDS.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "Cunea_sp_longestCDS_contamination_removal.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "Vannella_sp_longestCDS.transcript.fa.gz")" '
        '"$(gg_species_name_from_path_or_dot "Vexillifera_sp_longestCDS.busco.full.tsv")"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "Dictyostelium_cf_discoideum",
        "Bacillus_subtilis_subsp._subtilis",
        "Amoeba_sp._JDS-Ruffled",
        "Arisaema_sp._aooni",
        "Asimitellaria_furusei_var._subramosa",
        "Asimitellaria_furusei_var._furusei",
        "homo_sapiens",
        "Amphizonella_sp",
        "Cunea_sp",
        "Vannella_sp",
        "Vexillifera_sp",
    ]


def test_check_species_sequences_accept_transcriptome_longest_cds_for_genus_sp(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    seqkit = bin_dir / "seqkit"
    seqkit.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        "[[ ${1:-} == seq ]]\n"
        "shift\n"
        "[[ ${1:-} == --name ]] && shift\n"
        "if [[ ${1:-} == --threads ]]; then shift 2; fi\n"
        'gzip -cd -- ${1:?} | awk \'/^>/ {sub(/^>/, ""); sub(/[[:space:]].*$/, ""); print}\'\n',
        encoding="utf-8",
    )
    seqkit.chmod(0o755)

    cases = (
        ("species_cds", "check_species_cds_dir", "ATG", "All per-species CDS files are valid."),
        (
            "species_protein",
            "check_species_protein_dir",
            "MPEP",
            "All per-species protein files are valid.",
        ),
    )
    for directory_name, validator, sequence, success_message in cases:
        species_dir = tmp_path / directory_name
        species_dir.mkdir()
        fasta_path = species_dir / "Amphizonella_sp_longestCDS.fa.gz"
        with gzip.open(fasta_path, "wt", encoding="utf-8") as handle:
            handle.write(f">Amphizonella_sp_g0\n{sequence}\n>Amphizonella_sp_g1\n{sequence}\n")

        command = (
            f"export PATH={shlex.quote(str(bin_dir))}:$PATH; "
            f"source {shlex.quote(str(GG_UTIL_PATH))}; "
            "GG_TASK_CPUS=1; "
            f"{validator} {shlex.quote(str(species_dir))}"
        )
        completed = run_bash(command, cwd=tmp_path)

        assert completed.returncode == 0, completed.stderr + completed.stdout
        assert success_message in completed.stdout


@pytest.mark.parametrize(
    "headers, expected_error",
    [
        (["external1", "external2"], None),
        (["Species_name_gene1", "external2"], None),
        (["external2", "Species_name_gene1"], None),
        (["Species_name_gene1", "Species_name_gene2"], None),
        ([], "No protein sequence names"),
        (["external1", "external1"], "Sequence names are not unique"),
        (["Species_name_gene1", "bad|id"], "Sequence names contain"),
        (["bad|id", "Species_name_gene1"], "Sequence names contain"),
    ],
)
def test_protein_validation_accepts_external_ids_without_weakening_id_checks(
    tmp_path, headers, expected_error
):
    species_dir = tmp_path / "species_protein"
    species_dir.mkdir()
    fasta = species_dir / "Species_name.fa"
    contents = "".join(f">{header}\nMPEPTIDE\n" for header in headers)
    fasta.write_text(contents)
    # Keep this fast-lane test independent of installed scientific tools.
    # Real seqkit behavior is also exercised in container validation.
    command = f"""
source {shlex.quote(str(GG_UTIL_PATH))}
seqkit() {{ awk '/^>/ {{sub(/^>/, ""); print}}' {shlex.quote(str(fasta))}; }}
export -f seqkit
GG_TASK_CPUS=1
check_species_protein_dir {shlex.quote(str(species_dir))}
"""
    completed = run_bash(command, cwd=tmp_path)
    if expected_error is None:
        assert completed.returncode == 0, completed.stdout + completed.stderr
        assert "All per-species protein files are valid." in completed.stdout
    else:
        assert completed.returncode != 0
        assert expected_error in completed.stdout
    assert fasta.read_text() == contents


def test_fasta_relabel_headers_to_species_preserves_taxonomic_qualifiers(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "printf '>Dictyostelium_cf_discoideum_gene1\\nATG\\n>Bacillus_subtilis_subsp_subtilis_gene2\\nATG\\n>Asimitellaria_furusei_var._subramosa_gene3\\nATG\\n>Arisaema_sp._aooni_gene4\\nATG\\n' "
        "| gg_fasta_relabel_headers_to_species"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        ">Dictyostelium_cf_discoideum",
        "ATG",
        ">Bacillus_subtilis_subsp_subtilis",
        "ATG",
        ">Asimitellaria_furusei_var._subramosa",
        "ATG",
        ">Arisaema_sp._aooni",
        "ATG",
    ]


def test_resolve_busco_lineage_from_lineages_prefers_deepest_mapped_taxon(tmp_path):
    mapping_dir = tmp_path / "busco_mappings"
    mapping_dir.mkdir()
    (mapping_dir / "mapping_taxids-busco_dataset_name.eukaryota_odb12.test.txt").write_text(
        "2759\teukaryota_odb12\n33090\tviridiplantae_odb12\n3193\tembryophyta_odb12\n3744\trosales_odb12\n"
    )

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_resolve_busco_lineage_from_lineages auto {shlex.quote(str(mapping_dir))} "
        '"1,131567,2759,33090,3193,3744"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "rosales_odb12"


def test_resolve_busco_lineage_from_lineages_uses_deepest_common_taxon(tmp_path):
    mapping_dir = tmp_path / "busco_mappings"
    mapping_dir.mkdir()
    (mapping_dir / "mapping_taxids-busco_dataset_name.eukaryota_odb12.test.txt").write_text(
        "2759\teukaryota_odb12\n"
        "33090\tviridiplantae_odb12\n"
        "3193\tembryophyta_odb12\n"
        "3700\tbrassicales_odb12\n"
        "4530\tpoales_odb12\n"
    )

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_resolve_busco_lineage_from_lineages auto {shlex.quote(str(mapping_dir))} "
        '"1,131567,2759,33090,3193,3700" '
        '"1,131567,2759,33090,3193,4530"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "embryophyta_odb12"


def test_resolve_busco_lineage_from_lineages_passes_through_explicit_value(tmp_path):
    mapping_dir = tmp_path / "busco_mappings"
    mapping_dir.mkdir()

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_resolve_busco_lineage_from_lineages metazoa_odb13 {shlex.quote(str(mapping_dir))} "
        '"1,131567,2759,33208"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "metazoa_odb13"


def test_resolve_busco_lineage_from_lineages_prefers_latest_common_odb_version(tmp_path):
    mapping_dir = tmp_path / "busco_mappings"
    mapping_dir.mkdir()
    (mapping_dir / "mapping_taxids-busco_dataset_name.archaea_odb13.test.txt").write_text("2157\tarchaea_odb13\n")
    (mapping_dir / "mapping_taxids-busco_dataset_name.bacteria_odb13.test.txt").write_text("2\tbacteria_odb13\n")
    (mapping_dir / "mapping_taxids-busco_dataset_name.eukaryota_odb12.test.txt").write_text(
        "2759\teukaryota_odb12\n33090\tviridiplantae_odb12\n3193\tembryophyta_odb12\n"
    )
    (mapping_dir / "mapping_taxids-busco_dataset_name.eukaryota_odb13.test.txt").write_text(
        "2759\teukaryota_odb13\n33090\tviridiplantae_odb13\n3193\tembryophyta_odb13\n3744\trosales_odb13\n"
    )

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_resolve_busco_lineage_from_lineages auto {shlex.quote(str(mapping_dir))} "
        '"1,131567,2759,33090,3193,3744"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "rosales_odb13"


def test_finalize_auto_busco_lineage_name_appends_requested_odb_suffix(tmp_path):
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; gg_finalize_auto_busco_lineage_name brassicales 13"

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "brassicales_odb13"


def test_finalize_auto_busco_lineage_name_preserves_existing_suffix(tmp_path):
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; gg_finalize_auto_busco_lineage_name embryophyta_odb12"

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "embryophyta_odb12"


def test_cdskit_localize_organism_group_infers_from_busco_lineage(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "printf '%s\\n%s\\n%s\\n' "
        '"$(gg_cdskit_localize_organism_group_from_busco_lineage embryophyta_odb12)" '
        '"$(gg_cdskit_localize_organism_group_from_busco_lineage metazoa_odb12)" '
        '"$(gg_cdskit_localize_organism_group_from_busco_lineage eukaryota_odb12)"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == ["plant", "non_plant", "unknown"]


def test_cdskit_localize_organism_group_resolver_uses_explicit_group_or_lineage(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "printf '%s\\n%s\\n' "
        '"$(gg_resolve_cdskit_localize_organism_group nonplant '
        f'{shlex.quote(str(tmp_path))} auto)" '
        '"$(gg_resolve_cdskit_localize_organism_group auto '
        f'{shlex.quote(str(tmp_path))} viridiplantae_odb12)"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == ["non_plant", "plant"]


def test_workspace_layout_defaults_to_split_for_empty_workspace(tmp_path):
    project_dir = tmp_path / "project"
    project_dir.mkdir()
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f'gg_prepare_cmd_runtime {shlex.quote(str(project_dir))} "" 0 0; '
        "printf '%s\\n%s\\n%s\\n%s\\n' "
        '"${gg_workspace_layout_resolved}" '
        '"${gg_workspace_input_dir}" '
        '"${gg_workspace_output_dir}" '
        '"${gg_workspace_downloads_dir}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    lines = completed.stdout.strip().splitlines()
    assert lines == [
        "split",
        str(project_dir / "input"),
        str(project_dir / "output"),
        str(project_dir / "downloads"),
    ]
    assert (project_dir / "input").is_dir()
    assert (project_dir / "output").is_dir()
    assert (project_dir / "downloads").is_dir()


def test_workspace_layout_ignores_root_level_entries_and_stays_split(tmp_path):
    project_dir = tmp_path / "project"
    (project_dir / "species_cds").mkdir(parents=True)
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "printf '%s\\n%s\\n%s\\n' "
        f'"$(gg_resolve_workspace_layout {shlex.quote(str(project_dir))})" '
        f'"$(workspace_input_root {shlex.quote(str(project_dir))})" '
        f'"$(workspace_output_root {shlex.quote(str(project_dir))})"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "split",
        str(project_dir / "input"),
        str(project_dir / "output"),
    ]


def test_workspace_layout_no_longer_honors_legacy_override(tmp_path):
    project_dir = tmp_path / "project"
    project_dir.mkdir()
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f'gg_prepare_cmd_runtime {shlex.quote(str(project_dir))} "" 0 0; '
        "printf '%s\\n%s\\n%s\\n%s\\n' "
        '"${gg_workspace_layout_resolved}" '
        '"${gg_workspace_input_dir}" '
        '"${gg_workspace_output_dir}" '
        '"${gg_workspace_downloads_dir}"'
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "split",
        str(project_dir / "input"),
        str(project_dir / "output"),
        str(project_dir / "downloads"),
    ]
    assert (project_dir / "input").is_dir()
    assert (project_dir / "output").is_dir()
    assert (project_dir / "downloads").is_dir()


def test_mv_out_accepts_pipe_input(tmp_path):
    outfile = tmp_path / "nested" / "out.txt"
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; printf 'hello\\n' | mv_out {shlex.quote(str(outfile))}"

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert outfile.read_text() == "hello\n"


def test_cp_out_accepts_pipe_input(tmp_path):
    outfile = tmp_path / "nested" / "out.txt"
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; printf 'world\\n' | cp_out {shlex.quote(str(outfile))}"

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert outfile.read_text() == "world\n"


def test_cp_out_single_argument_without_pipe_fails(tmp_path):
    outfile = tmp_path / "out.txt"
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; cp_out {shlex.quote(str(outfile))}"

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert "at least 2 arguments are required unless stdin is piped" in completed.stdout


def test_cp_out_creates_destination_dir_when_target_has_trailing_slash(tmp_path):
    src = tmp_path / "src.txt"
    src.write_text("abc\n")
    dest_dir = tmp_path / "nested" / "dest_dir"
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; cp_out {shlex.quote(str(src))} {shlex.quote(str(dest_dir) + '/')}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    copied = dest_dir / src.name
    assert copied.read_text() == "abc\n"


def test_cp_out_preserves_existing_destination_when_copy_fails(tmp_path):
    src = tmp_path / "src.txt"
    destination = tmp_path / "out" / "result.txt"
    src.write_text("new\n")
    destination.parent.mkdir()
    destination.write_text("old\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        'cp() { local destination="${!#}"; printf "partial\\n" > "${destination}"; return 9; }; '
        f"cp_out {shlex.quote(str(src))} {shlex.quote(str(destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert destination.read_text() == "old\n"
    assert not list(destination.parent.glob("*.gg-copy.*"))


def test_mv_out_creates_destination_dir_for_multi_source_move(tmp_path):
    src1 = tmp_path / "a.txt"
    src2 = tmp_path / "b.txt"
    src1.write_text("a\n")
    src2.write_text("b\n")
    dest_dir = tmp_path / "nested" / "mv_dest"
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"mv_out {shlex.quote(str(src1))} {shlex.quote(str(src2))} {shlex.quote(str(dest_dir))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert not src1.exists()
    assert not src2.exists()
    assert (dest_dir / "a.txt").read_text() == "a\n"
    assert (dest_dir / "b.txt").read_text() == "b\n"


def test_mv_out_bundle_publishes_all_pairs_after_complete_staging(tmp_path):
    first_source = tmp_path / "stage" / "first.txt"
    second_source = tmp_path / "stage" / "second.txt"
    first_destination = tmp_path / "out-a" / "first.txt"
    second_destination = tmp_path / "out-b" / "second.txt"
    first_source.parent.mkdir()
    first_destination.parent.mkdir()
    second_destination.parent.mkdir()
    first_source.write_text("new-first\n")
    second_source.write_text("new-second\n")
    first_destination.write_text("old-first\n")
    second_destination.write_text("old-second\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "mv_out_bundle "
        f"{shlex.quote(str(first_source))} {shlex.quote(str(first_destination))} "
        f"{shlex.quote(str(second_source))} {shlex.quote(str(second_destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert first_destination.read_text() == "new-first\n"
    assert second_destination.read_text() == "new-second\n"
    assert not first_source.exists()
    assert not second_source.exists()
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


def test_mv_out_bundle_replaces_nonempty_orthofinder_working_directories(tmp_path):
    orthofinder = tmp_path / "orthofinder"
    all_source = orthofinder / "core" / "Results_all" / "WorkingDirectory"
    core_source = orthofinder / "core" / "Results_core" / "WorkingDirectory"
    all_destination = orthofinder / "WorkingDirectory"
    core_destination = orthofinder / "core" / "WorkingDirectory"
    for directory, marker in (
        (all_source, "new-all\n"),
        (core_source, "new-core\n"),
        (all_destination, "old-all\n"),
        (core_destination, "old-core\n"),
    ):
        directory.mkdir(parents=True)
        (directory / "marker.txt").write_text(marker)
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "mv_out_bundle "
        f"{shlex.quote(str(all_source))} {shlex.quote(str(all_destination))} "
        f"{shlex.quote(str(core_source))} {shlex.quote(str(core_destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert (all_destination / "marker.txt").read_text() == "new-all\n"
    assert (core_destination / "marker.txt").read_text() == "new-core\n"
    assert not all_source.exists()
    assert not core_source.exists()
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


def test_mv_out_bundle_rolls_back_every_pair_after_publish_failure(tmp_path):
    first_source = tmp_path / "stage" / "first.txt"
    second_source = tmp_path / "stage" / "second.txt"
    first_destination = tmp_path / "out-a" / "first.txt"
    second_destination = tmp_path / "out-b" / "second.txt"
    first_source.parent.mkdir()
    first_destination.parent.mkdir()
    second_destination.parent.mkdir()
    first_source.write_text("new-first\n")
    second_source.write_text("new-second\n")
    first_destination.write_text("old-first\n")
    second_destination.write_text("old-second\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TEST_MV_COUNT=0; "
        "mv() { GG_TEST_MV_COUNT=$((GG_TEST_MV_COUNT + 1)); "
        'if [[ ${GG_TEST_MV_COUNT} -eq 6 ]]; then return 1; fi; command mv "$@"; }; '
        "mv_out_bundle "
        f"{shlex.quote(str(first_source))} {shlex.quote(str(first_destination))} "
        f"{shlex.quote(str(second_source))} {shlex.quote(str(second_destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert first_source.read_text() == "new-first\n"
    assert second_source.read_text() == "new-second\n"
    assert first_destination.read_text() == "old-first\n"
    assert second_destination.read_text() == "old-second\n"
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


@pytest.mark.parametrize("failed_move", range(1, 7))
def test_mv_out_bundle_recovers_when_mv_changes_state_then_fails(tmp_path, failed_move):
    first_source = tmp_path / "stage" / "first.txt"
    second_source = tmp_path / "stage" / "second.txt"
    first_destination = tmp_path / "out-a" / "first.txt"
    second_destination = tmp_path / "out-b" / "second.txt"
    first_source.parent.mkdir()
    first_destination.parent.mkdir()
    second_destination.parent.mkdir()
    first_source.write_text("new-first\n")
    second_source.write_text("new-second\n")
    first_destination.write_text("old-first\n")
    second_destination.write_text("old-second\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TEST_MV_COUNT=0; "
        "mv() { GG_TEST_MV_COUNT=$((GG_TEST_MV_COUNT + 1)); "
        'command mv "$@" || return $?; '
        f"if [[ ${{GG_TEST_MV_COUNT}} -eq {failed_move} ]]; then return 1; fi; }}; "
        "mv_out_bundle "
        f"{shlex.quote(str(first_source))} {shlex.quote(str(first_destination))} "
        f"{shlex.quote(str(second_source))} {shlex.quote(str(second_destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert first_source.read_text() == "new-first\n"
    assert second_source.read_text() == "new-second\n"
    assert first_destination.read_text() == "old-first\n"
    assert second_destination.read_text() == "old-second\n"
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


def test_mv_out_bundle_removes_partial_cross_filesystem_stage(tmp_path):
    source = tmp_path / "source.txt"
    destination = tmp_path / "out" / "result.txt"
    source.write_text("new\n")
    destination.parent.mkdir()
    destination.write_text("old\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        'mv() { command cp -- "$1" "$2"; return 1; }; '
        "mv_out_bundle "
        f"{shlex.quote(str(source))} {shlex.quote(str(destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert source.read_text() == "new\n"
    assert destination.read_text() == "old\n"
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


@pytest.mark.parametrize("interrupted_move", [1, 3, 5, 6])
def test_mv_out_bundle_recovers_from_signal_after_completed_move(tmp_path, interrupted_move):
    bashpid = subprocess.run(
        ["bash", "-lc", 'printf "%s" "${BASHPID:-}"'],
        capture_output=True,
        text=True,
        check=False,
    )
    if not bashpid.stdout:
        pytest.skip("BASHPID is required to target the mv_out_bundle subshell")
    first_source = tmp_path / "stage" / "first.txt"
    second_source = tmp_path / "stage" / "second.txt"
    first_destination = tmp_path / "out-a" / "first.txt"
    second_destination = tmp_path / "out-b" / "second.txt"
    first_source.parent.mkdir()
    first_destination.parent.mkdir()
    second_destination.parent.mkdir()
    first_source.write_text("new-first\n")
    second_source.write_text("new-second\n")
    first_destination.write_text("old-first\n")
    second_destination.write_text("old-second\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TEST_MV_COUNT=0; "
        "mv() { GG_TEST_MV_COUNT=$((GG_TEST_MV_COUNT + 1)); "
        'command mv "$@" || return $?; '
        f"if [[ ${{GG_TEST_MV_COUNT}} -eq {interrupted_move} ]]; then "
        'kill -TERM "${BASHPID}"; fi; }; '
        "mv_out_bundle "
        f"{shlex.quote(str(first_source))} {shlex.quote(str(first_destination))} "
        f"{shlex.quote(str(second_source))} {shlex.quote(str(second_destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 130
    assert first_source.read_text() == "new-first\n"
    assert second_source.read_text() == "new-second\n"
    assert first_destination.read_text() == "old-first\n"
    assert second_destination.read_text() == "old-second\n"
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


def test_mv_out_bundle_rejects_canonical_destination_aliases(tmp_path):
    first_source = tmp_path / "first.txt"
    second_source = tmp_path / "second.txt"
    first_source.write_text("first\n")
    second_source.write_text("second\n")
    destination = tmp_path / "out" / "result.txt"
    alias = tmp_path / "out" / "." / "result.txt"
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "mv_out_bundle "
        f"{shlex.quote(str(first_source))} {shlex.quote(str(destination))} "
        f"{shlex.quote(str(second_source))} {shlex.quote(str(alias))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert "duplicate destination" in completed.stdout
    assert first_source.read_text() == "first\n"
    assert second_source.read_text() == "second\n"
    assert not destination.exists()


def test_mv_out_bundle_rejects_hardlinked_destination_aliases(tmp_path):
    first_source = tmp_path / "first.txt"
    second_source = tmp_path / "second.txt"
    first_source.write_text("first\n")
    second_source.write_text("second\n")
    first_destination = tmp_path / "first-destination.txt"
    second_destination = tmp_path / "second-destination.txt"
    first_destination.write_text("old\n")
    second_destination.hardlink_to(first_destination)
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "mv_out_bundle "
        f"{shlex.quote(str(first_source))} {shlex.quote(str(first_destination))} "
        f"{shlex.quote(str(second_source))} {shlex.quote(str(second_destination))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert "duplicate destination" in completed.stdout
    assert first_source.read_text() == "first\n"
    assert second_source.read_text() == "second\n"


def test_mv_out_bundle_heartbeat_start_failure_restores_sources_and_outputs(tmp_path):
    source = tmp_path / "source"
    source.write_text("new\n")
    destination = tmp_path / "out" / "result.tsv"
    destination.parent.mkdir()
    destination.write_text("old\n")
    completed = run_bash(
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "gg_shared_lock_start_heartbeat() { return 1; }; "
        f"mv_out_bundle {shlex.quote(str(source))} {shlex.quote(str(destination))}",
        tmp_path,
    )
    assert completed.returncode != 0
    assert source.read_text() == "new\n"
    assert destination.read_text() == "old\n"
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))
    assert not list((destination.parent / ".gg_publish_lock_stripes-v1").glob("*.lock"))


def test_mv_out_bundle_stripe_collision_acquires_once_and_publishes_both(tmp_path):
    buckets = {}
    for index in range(512):
        name = f"result-{index}.txt"
        bucket = hashlib.sha256(os.fsencode(name)).hexdigest()[:2]
        if bucket in buckets:
            names = [buckets[bucket], name]
            break
        buckets[bucket] = name
    else:
        pytest.fail("expected a collision among 512 names and 256 buckets")
    output = tmp_path / "out"
    output.mkdir()
    arguments = []
    expected = {}
    for index, name in enumerate(names):
        source = tmp_path / f"source-{index}"
        source.write_text(f"new-{index}\n")
        destination = output / name
        destination.write_text(f"old-{index}\n")
        arguments.extend([str(source), str(destination)])
        expected[destination] = source.read_bytes()
    completed = subprocess.run(
        ["bash", "-lc", f"source {shlex.quote(str(GG_UTIL_PATH))}; "
         "GG_LOCK_POLL_SECONDS=1; GG_LOCK_ACQUIRE_TIMEOUT_SECONDS=2; "
         "mv_out_bundle " + shlex.join(arguments)],
        cwd=tmp_path, capture_output=True, text=True, timeout=15,
    )
    assert completed.returncode == 0, completed.stderr + completed.stdout
    assert {path: path.read_bytes() for path in expected} == expected
    stripes = output / ".gg_publish_lock_stripes-v1"
    assert len(list(stripes.glob("*.lock.guard"))) == 1
    assert not list(output.glob(".*.gg-bundle.lock*"))
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


def test_mv_out_bundle_lock_paths_are_bounded_and_match_physical_aliases(tmp_path):
    output = tmp_path / "out"
    output.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(output, target_is_directory=True)
    completed = subprocess.run(
        ["bash", "-lc", f"source {shlex.quote(str(GG_UTIL_PATH))}; "
         'for ((i=0; i<768; i++)); do '
         '_gg_bundle_lock_path "$(gg_resolve_physical_path "out/result-$i.txt")" || exit; done; '
         '_gg_bundle_lock_path "$(gg_resolve_physical_path "alias/result-0.txt")"'],
        cwd=tmp_path, capture_output=True, text=True, timeout=40,
    )
    assert completed.returncode == 0, completed.stderr + completed.stdout
    paths = completed.stdout.splitlines()
    assert len(paths) == 769
    assert paths[-1] == paths[0]
    assert 200 <= len(set(paths)) <= 256
    assert all(Path(path).parent == output / ".gg_publish_lock_stripes-v1" for path in paths)
    assert not list(output.iterdir())


def test_mv_out_bundle_serializes_concurrent_publishers(tmp_path):
    destination = tmp_path / "out" / "result.txt"
    destination.parent.mkdir()
    destination.write_text("old\n")
    first_source = tmp_path / "first.txt"
    second_source = tmp_path / "second.txt"
    first_source.write_text("first\n")
    second_source.write_text("second\n")
    acquired_marker = tmp_path / "first-entered.txt"
    release_marker = tmp_path / "release-first.txt"
    first_command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_LOCK_POLL_SECONDS=1; GG_LOCK_ACQUIRE_TIMEOUT_SECONDS=10; "
        "_gg_publish_lock_acquire() { gg_shared_lock_acquire \"$@\" || return $?; "
        f"touch {shlex.quote(str(acquired_marker))}; "
        f"while [[ ! -e {shlex.quote(str(release_marker))} ]]; do sleep 0.05; done; "
        "}; "
        f"mv_out_bundle {shlex.quote(str(first_source))} {shlex.quote(str(destination))}"
    )
    second_command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_LOCK_POLL_SECONDS=1; GG_LOCK_ACQUIRE_TIMEOUT_SECONDS=10; "
        f"mv_out_bundle {shlex.quote(str(second_source))} {shlex.quote(str(destination))}"
    )
    first = subprocess.Popen(
        ["bash", "-lc", first_command],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    deadline = time.monotonic() + 20
    while not acquired_marker.exists() and time.monotonic() < deadline:
        time.sleep(0.05)
    if not acquired_marker.exists():
        release_marker.touch()
        first_stdout, first_stderr = first.communicate(timeout=10)
        pytest.fail("first publisher did not acquire lock: " + first_stderr + first_stdout)
    second = subprocess.Popen(
        ["bash", "-lc", second_command],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    time.sleep(0.2)
    assert second.poll() is None
    release_marker.touch()
    first_stdout, first_stderr = first.communicate(timeout=10)
    second_stdout, second_stderr = second.communicate(timeout=10)

    assert first.returncode == 0, first_stderr + first_stdout
    assert second.returncode == 0, second_stderr + second_stdout
    assert destination.read_text() == "second\n"
    assert not first_source.exists()
    assert not second_source.exists()


def test_mv_out_bundle_lock_order_is_locale_independent(tmp_path):
    observed_orders = []
    for locale_name in ("C", "en_US.UTF-8"):
        run_dir = tmp_path / locale_name.replace(".", "_")
        run_dir.mkdir()
        underscore_source = run_dir / "underscore.txt"
        hyphen_source = run_dir / "hyphen.txt"
        underscore_source.write_text("underscore\n")
        hyphen_source.write_text("hyphen\n")
        underscore_destination = run_dir / "_result"
        hyphen_destination = run_dir / "-result"
        lock_log = run_dir / "locks.txt"
        command = (
            f"source {shlex.quote(str(GG_UTIL_PATH))}; "
            f"export LC_ALL={shlex.quote(locale_name)}; "
            f"lock_log={shlex.quote(str(lock_log))}; "
            "_gg_publish_lock_acquire() { printf '%s\\n' \"$1\" >> \"${lock_log}\"; gg_shared_lock_acquire \"$@\"; }; "
            "mv_out_bundle "
            f"{shlex.quote(str(underscore_source))} {shlex.quote(str(underscore_destination))} "
            f"{shlex.quote(str(hyphen_source))} {shlex.quote(str(hyphen_destination))}"
        )

        completed = run_bash(command, cwd=run_dir)

        assert completed.returncode == 0, completed.stderr + completed.stdout
        observed_orders.append([Path(line).name for line in lock_log.read_text().splitlines()])

    assert observed_orders[0] == observed_orders[1]
    assert observed_orders[0] == sorted(observed_orders[0])


def test_mv_out_bundle_heartbeat_prevents_reclaiming_a_live_publisher(tmp_path):
    destination = tmp_path / "out" / "result.txt"
    destination.parent.mkdir()
    destination.write_text("old\n")
    first_source = tmp_path / "first.txt"
    second_source = tmp_path / "second.txt"
    first_source.write_text("first\n")
    second_source.write_text("second\n")
    publish_marker = tmp_path / "first-published.txt"
    release_marker = tmp_path / "release-first.txt"
    shared_settings = (
        "GG_LOCK_POLL_SECONDS=1; GG_LOCK_ACQUIRE_TIMEOUT_SECONDS=10; "
        "GG_LOCK_STALE_SECONDS=2; GG_LOCK_HEARTBEAT_SECONDS=1; "
    )
    first_command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        + shared_settings
        + f"target_destination={shlex.quote(str(destination))}; "
        + "mv() { command mv \"$@\"; local status=$?; "
        + 'if [[ "${2:-}" == *.gg-stage.* && "${3:-}" == "${target_destination}" ]]; then '
        + f"touch {shlex.quote(str(publish_marker))}; "
        + f"while [[ ! -e {shlex.quote(str(release_marker))} ]]; do sleep 0.05; done; fi; "
        + "return ${status}; }; "
        + f"mv_out_bundle {shlex.quote(str(first_source))} {shlex.quote(str(destination))}"
    )
    second_command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        + shared_settings
        + f"mv_out_bundle {shlex.quote(str(second_source))} {shlex.quote(str(destination))}"
    )
    first = subprocess.Popen(
        ["bash", "-lc", first_command],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    deadline = time.monotonic() + 20
    while not publish_marker.exists() and time.monotonic() < deadline:
        time.sleep(0.05)
    if not publish_marker.exists():
        release_marker.touch()
        first_stdout, first_stderr = first.communicate(timeout=10)
        pytest.fail("first publisher did not enter the critical section: " + first_stderr + first_stdout)
    second = subprocess.Popen(
        ["bash", "-lc", second_command],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    time.sleep(3.2)
    assert second.poll() is None
    release_marker.touch()
    first_stdout, first_stderr = first.communicate(timeout=10)
    second_stdout, second_stderr = second.communicate(timeout=10)

    assert first.returncode == 0, first_stderr + first_stdout
    assert second.returncode == 0, second_stderr + second_stdout
    assert "Recovered stale publication lock" not in second_stderr
    assert destination.read_text() == "second\n"
    assert not list(destination.parent.glob("*.gg-bundle.lock"))
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


def test_mv_out_replace_dir_replaces_existing_nonempty_directory(tmp_path):
    staged_dir = tmp_path / "staged" / "SRR000001"
    dest_dir = tmp_path / "runtime" / "SRR000001"
    (staged_dir / "nested").mkdir(parents=True)
    (staged_dir / "nested" / "new.tsv").write_text("new\n")
    (dest_dir / "nested").mkdir(parents=True)
    (dest_dir / "nested" / "old.tsv").write_text("old\n")
    (dest_dir / "stale.txt").write_text("stale\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"mv_out_replace_dir {shlex.quote(str(staged_dir))} {shlex.quote(str(dest_dir))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert not staged_dir.exists()
    assert not (dest_dir / "stale.txt").exists()
    assert not (dest_dir / "nested" / "old.tsv").exists()
    assert (dest_dir / "nested" / "new.tsv").read_text() == "new\n"


def test_mv_out_replace_dir_restores_existing_directory_when_publish_fails(tmp_path):
    staged_dir = tmp_path / "staged" / "RUN1"
    dest_dir = tmp_path / "runtime" / "RUN1"
    staged_dir.mkdir(parents=True)
    dest_dir.mkdir(parents=True)
    (staged_dir / "new.txt").write_text("new\n")
    (dest_dir / "old.txt").write_text("old\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TEST_MV_COUNT=0; "
        "mv() { GG_TEST_MV_COUNT=$((GG_TEST_MV_COUNT + 1)); "
        'if [[ ${GG_TEST_MV_COUNT} -eq 3 ]]; then return 9; fi; command mv "$@"; }; '
        f"mv_out_replace_dir {shlex.quote(str(staged_dir))} {shlex.quote(str(dest_dir))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert (dest_dir / "old.txt").read_text() == "old\n"
    assert not (dest_dir / "new.txt").exists()
    assert (staged_dir / "new.txt").read_text() == "new\n"
    assert not list(tmp_path.rglob("*.gg-stage.*"))
    assert not list(tmp_path.rglob("*.gg-backup.*"))


def test_resolve_rnaspades_transcript_fasta_prefers_primary_output(tmp_path):
    output_dir = tmp_path / "rnaspades_output"
    output_dir.mkdir()
    (output_dir / "transcripts.fasta").write_text(">primary\nAAAA\n")
    (output_dir / "soft_filtered_transcripts.fasta").write_text(">soft\nCCCC\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; resolve_rnaspades_transcript_fasta {shlex.quote(str(output_dir))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(output_dir / "transcripts.fasta")


def test_resolve_rnaspades_transcript_fasta_falls_back_to_soft_then_hard(tmp_path):
    output_dir = tmp_path / "rnaspades_output"
    output_dir.mkdir()
    (output_dir / "soft_filtered_transcripts.fasta").write_text(">soft\nCCCC\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; resolve_rnaspades_transcript_fasta {shlex.quote(str(output_dir))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(output_dir / "soft_filtered_transcripts.fasta")

    (output_dir / "soft_filtered_transcripts.fasta").unlink()
    (output_dir / "hard_filtered_transcripts.fasta").write_text(">hard\nGGGG\n")
    completed = run_bash(command, cwd=tmp_path)
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(output_dir / "hard_filtered_transcripts.fasta")


def test_capture_busco_repro_artifacts_saves_input_workdir_and_stderr(tmp_path):
    repro_dir = tmp_path / "repro"
    input_fasta = tmp_path / "busco_infile_cdna.fa"
    busco_tmp = tmp_path / "busco_tmp" / "run_eukaryota_odb12"
    stderr_log = tmp_path / "busco.stderr.log"
    input_fasta.write_text(">seq1\nAAAA\n")
    busco_tmp.mkdir(parents=True)
    (busco_tmp / "marker.txt").write_text("marker\n")
    stderr_log.write_text("Failed to open sequence file\n")
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"capture_busco_repro_artifacts "
        f"{shlex.quote(str(repro_dir))} "
        f"{shlex.quote(str(input_fasta))} "
        f"{shlex.quote(str(tmp_path / 'busco_tmp'))} "
        f"eukaryota_odb12 cdna_isoforms "
        f"{shlex.quote(str(stderr_log))}"
    )

    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert (repro_dir / "busco_infile_cdna.fa").read_text() == ">seq1\nAAAA\n"
    assert (repro_dir / "busco_tmp" / "run_eukaryota_odb12" / "marker.txt").read_text() == "marker\n"
    assert (repro_dir / "busco.stderr.log").read_text() == "Failed to open sequence file\n"
    info = (repro_dir / "capture_info.tsv").read_text()
    assert "stage_key\tcdna_isoforms\n" in info
    assert "lineage\teukaryota_odb12\n" in info


def test_ensure_jaspar_file_latest_prefers_highest_local_release(tmp_path):
    project_dir = tmp_path / "project"
    jaspar_dir = project_dir / "downloads" / "jaspar"
    jaspar_dir.mkdir(parents=True)
    old_file = jaspar_dir / "JASPAR2022_CORE_plants_non-redundant_pfms_meme.txt"
    new_file = jaspar_dir / "JASPAR2024_CORE_plants_non-redundant_pfms_meme.txt"
    old_file.write_text("old\n")
    new_file.write_text("new\n")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"GG_JASPAR_SKIP_REMOTE_LOOKUP=1; "
        f"ensure_jaspar_file {shlex.quote(str(project_dir))} latest"
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(new_file)
    marker = jaspar_dir / "latest_core_plants_non-redundant_pfms_meme.filename"
    assert marker.read_text().strip() == new_file.name


def test_ensure_jaspar_file_latest_uses_cached_marker_without_remote_lookup(tmp_path):
    project_dir = tmp_path / "project"
    jaspar_dir = project_dir / "downloads" / "jaspar"
    jaspar_dir.mkdir(parents=True)
    filename = "JASPAR2024_CORE_plants_non-redundant_pfms_meme.txt"
    target_file = jaspar_dir / filename
    marker = jaspar_dir / "latest_core_plants_non-redundant_pfms_meme.filename"
    target_file.write_text("cached\n")
    marker.write_text(f"{filename}\n")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"GG_JASPAR_SKIP_REMOTE_LOOKUP=1; "
        f"ensure_jaspar_file {shlex.quote(str(project_dir))} auto"
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(target_file)


def test_recreate_dir_rejects_root_path(tmp_path):
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; recreate_dir /"
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert "Refusing to recreate unsafe directory path: /" in completed.stdout


def test_is_species_set_identical_ignores_hidden_files(tmp_path):
    dir1 = tmp_path / "d1"
    dir2 = tmp_path / "d2"
    dir1.mkdir()
    dir2.mkdir()
    (dir1 / "Arabidopsis_thaliana.fa").write_text(">a\nATG\n")
    (dir2 / "Arabidopsis_thaliana.fa").write_text(">a\nATG\n")
    (dir1 / ".DS_Store").write_text("x\n")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"if is_species_set_identical {shlex.quote(str(dir1))} {shlex.quote(str(dir2))}; then echo OK; else echo NG; fi"
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert "OK" in completed.stdout
    assert "NG" not in completed.stdout


def test_gg_species_name_from_path_strips_terminal_extensions(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        'printf "%s\\n" '
        '"$(gg_species_name_from_path Acanthamoeba_castellanii.fa)" '
        '"$(gg_species_name_from_path Arabidopsis_thaliana.fa.gz)" '
        '"$(gg_species_name_from_path Arabidopsis_thaliana_Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa)"'
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == [
        "Acanthamoeba_castellanii",
        "Arabidopsis_thaliana",
        "Arabidopsis_thaliana",
    ]


def test_is_species_set_identical_ignores_duplicate_busco_name_variants(tmp_path):
    dir1 = tmp_path / "inputs"
    dir2 = tmp_path / "busco"
    dir1.mkdir()
    dir2.mkdir()
    (dir1 / "Acanthamoeba_castellanii.fa").write_text(">a\nATG\n")
    (dir2 / "Acanthamoeba_castellanii_busco.full.tsv").write_text("BUSCO1\tComplete\n")
    (dir2 / "Acanthamoeba_castellanii.fa.busco.full.tsv").write_text("BUSCO1\tComplete\n")

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"if is_species_set_identical {shlex.quote(str(dir1))} {shlex.quote(str(dir2))}; then echo OK; else echo NG; fi"
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert "OK" in completed.stdout
    assert "NG" not in completed.stdout


def test_is_species_set_identical_returns_nonzero_when_directory_is_missing(tmp_path):
    dir1 = tmp_path / "d1"
    dir2 = tmp_path / "d2"
    dir1.mkdir()

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"is_species_set_identical {shlex.quote(str(dir1))} {shlex.quote(str(dir2))}"
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode != 0
    assert "Directory not found for species-set comparison" in completed.stdout


def test_check_if_species_files_unique_ignores_hidden_files(tmp_path):
    species_dir = tmp_path / "species"
    species_dir.mkdir()
    (species_dir / "Arabidopsis_thaliana.fa").write_text(">a\nATG\n")
    (species_dir / ".DS_Store").write_text("x\n")

    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; check_if_species_files_unique {shlex.quote(str(species_dir))}"
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert "Species files are unique in" in completed.stdout


@pytest.mark.parametrize("suffix", [".fa", ".fa.gz", ".fna"])
def test_species_fasta_uniqueness_keeps_audits_and_rejects_real_duplicates(tmp_path, suffix):
    directory = tmp_path / "species_cds"
    directory.mkdir()
    data = b">Arabidopsis_thaliana_gene1\nATGAAATAA\n"
    fasta = directory / ("Arabidopsis_thaliana" + suffix)
    fasta.write_bytes(gzip.compress(data) if suffix.endswith(".gz") else data)
    audit = directory / (fasta.name + ".cds-normalisation.json")
    audit.write_text('{"source_sha256":"retained"}\n')
    grouping = directory / "Arabidopsis_thaliana.grouping.tsv"
    grouping.write_text("source_gene\toutput_gene\ngene1\tgene1\n")
    before = {p.name: p.read_bytes() for p in directory.iterdir()}
    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; check_if_species_files_unique {shlex.quote(str(directory))} fasta"
    passed = run_bash(command, cwd=tmp_path)
    assert passed.returncode == 0, passed.stdout + passed.stderr
    assert "scientific name unique: 1 and 1" in passed.stdout
    assert {p.name: p.read_bytes() for p in directory.iterdir()} == before
    legacy = run_bash(command.removesuffix(" fasta"), cwd=tmp_path)
    assert legacy.returncode != 0 and "not unique" in legacy.stdout
    duplicate = directory / "Arabidopsis_thaliana_duplicate.fasta"
    duplicate.write_bytes(data)
    failed = run_bash(command, cwd=tmp_path)
    assert failed.returncode != 0 and "not unique" in failed.stdout


def test_gg_find_fasta_files_excludes_hidden_files(tmp_path):
    fasta_dir = tmp_path / "fasta"
    fasta_dir.mkdir()
    visible = fasta_dir / "Arabidopsis_thaliana.fa"
    hidden = fasta_dir / ".Arabidopsis_thaliana.fa"
    visible.write_text(">a\nATG\n")
    hidden.write_text(">h\nATG\n")

    command = f"source {shlex.quote(str(GG_UTIL_PATH))}; gg_find_fasta_files {shlex.quote(str(fasta_dir))} 1"
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    out_lines = [line for line in completed.stdout.splitlines() if line.strip()]
    assert str(visible) in out_lines
    assert str(hidden) not in out_lines


def test_gg_find_helpers_follow_symlinked_search_root(tmp_path):
    fasta_dir = tmp_path / "fasta"
    fasta_dir.mkdir()
    visible = fasta_dir / "Arabidopsis_thaliana.fa"
    visible.write_text(">a\nATG\n")
    linked_dir = tmp_path / "linked_fasta"
    linked_dir.symlink_to(fasta_dir, target_is_directory=True)

    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"gg_find_fasta_files {shlex.quote(str(linked_dir))} 1; "
        f"gg_find_file_basenames {shlex.quote(str(linked_dir))} '*.fa' 1"
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    out_lines = [line for line in completed.stdout.splitlines() if line.strip()]
    assert str(linked_dir / visible.name) in out_lines
    assert visible.name in out_lines


def test_genome_annotation_species_cds_contract_accepts_symlinked_search_root(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    seqkit = bin_dir / "seqkit"
    seqkit.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        "[[ ${1:-} == seq ]]\n"
        "shift\n"
        "[[ ${1:-} == --name ]] && shift\n"
        "if [[ ${1:-} == --threads ]]; then shift 2; fi\n"
        'awk \'/^>/ {sub(/^>/, ""); sub(/[[:space:]].*$/, ""); print}\' ${1:?}\n',
        encoding="utf-8",
    )
    seqkit.chmod(0o755)

    species_dir = tmp_path / "species_cds"
    species_dir.mkdir()
    (species_dir / "Arabidopsis_thaliana.fa").write_text(">Arabidopsis_thaliana_gene1\nATG\n")
    (species_dir / "Oryza_sativa.fa").write_text(">Oryza_sativa_gene1\nATG\n")
    linked_dir = tmp_path / "linked_species_cds"
    linked_dir.symlink_to(species_dir, target_is_directory=True)

    find_expression = (
        f"find -H {shlex.quote(str(linked_dir))} -maxdepth 1 -type f ! -name '.*' "
        "\\( -name '*.fa' -o -name '*.fa.gz' -o -name '*.fas' -o -name '*.fas.gz' "
        "-o -name '*.fasta' -o -name '*.fasta.gz' -o -name '*.fna' -o -name '*.fna.gz' \\) | sort"
    )
    command = (
        f"export PATH={shlex.quote(str(bin_dir))}:$PATH; "
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "GG_TASK_CPUS=1; "
        f"{find_expression}; "
        f"check_species_cds_dir {shlex.quote(str(linked_dir) + '/.')}; "
        f"check_if_species_files_unique {shlex.quote(str(linked_dir) + '/.')}"
    )
    completed = run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr + completed.stdout
    assert str(linked_dir / "Arabidopsis_thaliana.fa") in completed.stdout
    assert str(linked_dir / "Oryza_sativa.fa") in completed.stdout
    assert "All per-species CDS files are valid." in completed.stdout
    assert "Species files are unique in" in completed.stdout


def test_forward_config_vars_includes_go_branch_flag_options(tmp_path):
    command = (
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        "go_enrichment_method=cafe_branch_flags; go_family_alpha=0.025; "
        "forward_config_vars_to_container_env gg_genome_evolution_entrypoint.sh; "
        'printf "%s\\n" "$SINGULARITYENV_go_enrichment_method" "$SINGULARITYENV_go_family_alpha"'
    )
    completed = run_bash(command, cwd=tmp_path)
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip().splitlines() == ["cafe_branch_flags", "0.025"]


@pytest.mark.parametrize("explicit", [False, True])
def test_runtime_shares_csubst_and_huggingface_resources(tmp_path, explicit):
    project = tmp_path / "project"
    project.mkdir()
    prefix = "unset CSUBST_CACHE_DIR HF_HOME; "
    if explicit:
        prefix = "export CSUBST_CACHE_DIR=/custom/csubst HF_HOME=/custom/hf; "
    command = (
        prefix + f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f'gg_prepare_cmd_runtime {shlex.quote(str(project))} "" 0 0; '
        'bash -c \'printf "%s\\n%s\\n" "$CSUBST_CACHE_DIR" "$HF_HOME"\''
    )
    result = run_bash(command, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    expected = ["/custom/csubst", "/custom/hf"] if explicit else [
        str(project / "downloads/csubst"), str(project / "downloads/huggingface")]
    assert result.stdout.strip().splitlines() == expected


def test_bind_csv_normalization_keeps_first_destination_and_path_text(tmp_path):
    command = (f"source {shlex.quote(str(GG_UTIL_PATH))}; "
               "gg_container_bind_csv_normalize 'bad,/first path:/target:ro,/other:/other,:,' "
               "'/duplicate:/target:rw,/literal$(no-command):/literal$(no-command):ro,/last:/last'")
    result = run_bash(command, tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == (
        "/first path:/target:ro,/other:/other,/literal$(no-command):/literal$(no-command):ro,/last:/last")


@pytest.mark.parametrize("policy", ["", "readonly-hardlinks-v1"])
@pytest.mark.parametrize("timing", ["during", "late"])
def test_explicit_runtime_readonly_links_preserve_legacy_fences(tmp_path, policy, timing):
    release = tmp_path / "release"
    marker = b"late-link-fixture-body\n"
    snapshot = _write_runtime_release_contract(release, "gg_input_generation", launch_storage=policy,
                                               additional_files={"zz-last-read.txt": marker})
    first_body = (release / "VERSION").read_bytes()
    wrapper = tmp_path / "python-link-proof"
    wrapper.write_text(
        f"#!{sys.executable}\n"
        "import hashlib,os,sys\nfrom pathlib import Path\n"
        "code=sys.stdin.read();sys.argv=sys.argv[1:];original=hashlib.sha256;fired=False\n"
        f"root=Path({str(release)!r});trigger={marker if timing == 'late' else first_body!r}\n"
        "def mutate(data):\n"
        " global fired\n"
        " if fired or data != trigger:return\n"
        " fired=True;os.link(root/'VERSION',root.parent/'concurrent-link')\n"
        "class Hasher:\n"
        " def __init__(self,data=b''):mutate(data);self.inner=original(data)\n"
        " def update(self,data):mutate(data);self.inner.update(data)\n"
        " def hexdigest(self):return self.inner.hexdigest()\n"
        "hashlib.sha256=Hasher;exec(compile(code,'<linked-bootstrap>','exec'))\n")
    wrapper.chmod(0o755)
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (f"source {shlex.quote(str(bootstrap))}; "
               f"export GG_BOOTSTRAP_PYTHON={shlex.quote(str(wrapper))}; "
               f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
               f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation")
    result = run_bash(command, tmp_path)
    assert (result.returncode == 0) is bool(policy), result.stderr
    assert (tmp_path / "concurrent-link").samefile(release / "VERSION")
    if policy:
        assert result.stdout.strip() == str(release / "workflow")
    else:
        assert "file changed: VERSION" in result.stderr


@pytest.mark.parametrize("mutation", ["body", "mode", "replacement", "symlink"])
def test_readonly_launch_rejects_late_tampering_even_with_a_new_hardlink(tmp_path, mutation):
    release = tmp_path / "release"
    marker = b"late-tamper-fixture-body\n"
    snapshot = _write_runtime_release_contract(release, "gg_input_generation", launch_storage="readonly-hardlinks-v1",
                                               additional_files={"zz-last-read.txt": marker})
    wrapper = tmp_path / "python-tamper-proof"
    effect = {
        "body": "leaf.chmod(0o644);leaf.write_bytes(b'X'*before.st_size);leaf.chmod(0o444);os.utime(leaf,ns=(before.st_atime_ns,before.st_mtime_ns))",
        "mode": "leaf.chmod(0o644)",
        "replacement": "leaf.unlink();leaf.write_bytes(b'changed');leaf.chmod(0o444)",
        "symlink": "leaf.unlink();leaf.symlink_to(root.parent/'concurrent-link')",
    }[mutation]
    wrapper.write_text(
        f"#!{sys.executable}\nimport hashlib,os,sys\nfrom pathlib import Path\n"
        "code=sys.stdin.read();sys.argv=sys.argv[1:];original=hashlib.sha256;fired=False\n"
        f"root=Path({str(release)!r});trigger={marker!r}\n"
        "def mutate(data):\n global fired\n if fired or data != trigger:return\n fired=True\n"
        " leaf=root/'VERSION';before=leaf.stat();os.link(leaf,root.parent/'concurrent-link')\n"
        f" {effect}\n"
        "class Hasher:\n def __init__(self,data=b''):mutate(data);self.inner=original(data)\n"
        " def update(self,data):mutate(data);self.inner.update(data)\n def hexdigest(self):return self.inner.hexdigest()\n"
        "hashlib.sha256=Hasher;exec(compile(code,'<tampered-bootstrap>','exec'))\n")
    wrapper.chmod(0o755)
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    result = run_bash(f"source {shlex.quote(str(bootstrap))}; export GG_BOOTSTRAP_PYTHON={shlex.quote(str(wrapper))}; "
                      f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
                      f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation", tmp_path)
    assert result.returncode != 0
    assert "file changed: VERSION" in result.stderr or "unsafe or unreadable" in result.stderr


@pytest.mark.parametrize("policy", ["unknown", "readonly-hardlinks-v1"])
def test_explicit_launch_storage_rejects_unknown_policy_and_writable_members(tmp_path, policy):
    release = tmp_path / "release"
    snapshot = _write_runtime_release_contract(release, "gg_input_generation", launch_storage=policy)
    if policy == "readonly-hardlinks-v1":
        (release / "VERSION").chmod(0o644)
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    result = run_bash(f"source {shlex.quote(str(bootstrap))}; export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
                      f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation", tmp_path)
    assert result.returncode != 0
    assert "storage policy" in result.stderr or "file changed: VERSION" in result.stderr


@pytest.mark.parametrize('policy', ['', 'readonly-hardlinks-v1'])
@pytest.mark.parametrize('mutation', ['link', 'inode', 'body', 'mtime'])
def test_runtime_open_race_retains_policy_and_reports_identity_changes(tmp_path, policy, mutation):
    release = tmp_path / 'release'
    snapshot = _write_runtime_release_contract(release, 'gg_input_generation', launch_storage=policy)
    original_mtime_ns = (release / 'VERSION').stat().st_mtime_ns
    wrapper = tmp_path / 'python-open-race'
    wrapper.write_text(
        f'#!{sys.executable}\n'
        'import os,sys\nfrom pathlib import Path\n'
        'code=sys.stdin.read();sys.argv=sys.argv[1:];_race_open=os.open;_race_fired=False\n'
        f'_race_root=Path({str(release)!r})\n'
        'def racing_open(path,*args,**kwargs):\n'
        ' global _race_fired\n'
        ' if str(path)=="VERSION" and kwargs.get("dir_fd") is not None and not _race_fired:\n'
        '  _race_fired=True;p=_race_root/"VERSION";info=p.stat();body=p.read_bytes()\n'
        + ('  os.link(p,_race_root.parent/"peer-link")\n' if mutation == 'link' else
           ('  os.utime(p,ns=(info.st_atime_ns,info.st_mtime_ns+1000000000))\n' if mutation == 'mtime' else
            ('  p.rename(_race_root.parent/"retained-VERSION");p.write_bytes(body)\n'
            '  assert p.stat().st_ino != info.st_ino\n' if mutation == 'inode' else
            '  p.chmod(0o600);p.write_bytes(b"X"*len(body))\n')
            + '  p.chmod(info.st_mode & 0o777);os.utime(p,ns=(info.st_atime_ns,info.st_mtime_ns))\n'))
        + ' return _race_open(path,*args,**kwargs)\n'
        'os.open=racing_open;exec(compile(code,"<runtime-open-race>","exec"))\n'
    )
    wrapper.chmod(0o755)
    bootstrap = release / 'workflow/support/gg_entrypoint_bootstrap.sh'
    command = (f'source {shlex.quote(str(bootstrap))}; '
               f'export GG_BOOTSTRAP_PYTHON={shlex.quote(str(wrapper))}; '
               f'export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; '
               f'gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation')
    result = run_bash(command, tmp_path)
    assert (result.returncode == 0) is (mutation == 'link' and bool(policy)), result.stderr
    if mutation == 'link' and not policy:
        assert 'identity changed between stat and open: VERSION' in result.stderr
        assert 'links' in result.stderr
    elif mutation != 'link':
        assert 'Explicit runtime release file' in result.stderr
    if mutation == 'mtime':
        assert f'mtime_ns={original_mtime_ns}->{original_mtime_ns + 1000000000}' in result.stderr


@pytest.mark.parametrize('policy', ['', 'readonly-hardlinks-v1'])
@pytest.mark.parametrize('persistent', [False, True])
@pytest.mark.parametrize('timing', ['open', 'final'])
def test_runtime_mtime_cache_disagreement_restarts_complete_observation(tmp_path, policy, persistent, timing):
    release = tmp_path / 'release'
    snapshot = _write_runtime_release_contract(release, 'gg_input_generation', launch_storage=policy)
    wrapper = tmp_path / 'python-stale-metadata'
    wrapper.write_text(
        f'#!{sys.executable}\n'
        'import os,sys,types,hashlib\n'
        'code=sys.stdin.read();sys.argv=sys.argv[1:];real_stat=os.stat;real_hash=hashlib.sha256;seen=0;hashed=False\n'
        f'root={str(release)!r};persistent={persistent!r};timing={timing!r}\n'
        'def stale_stat(path,*args,**kwargs):\n'
        ' global seen,hashed\n'
        ' value=real_stat(path,*args,**kwargs)\n'
        ' match=(str(path)=="VERSION" and kwargs.get("dir_fd")is not None)if timing=="open"else(str(path)==root+"/VERSION" and hashed)\n'
        ' if match and (persistent or seen==0):\n'
        '  seen+=1;hashed=False\n'
        '  fields={name:getattr(value,name)for name in dir(value)if name.startswith("st_")}\n'
        '  fields["st_mtime_ns"]+=1000000000\n'
        '  return types.SimpleNamespace(**fields)\n'
        ' return value\n'
        'class Hasher:\n'
        ' def __init__(self,data=b""):self.inner=real_hash(data)\n'
        ' def update(self,data):\n'
        '  global hashed\n'
        '  hashed=True;self.inner.update(data)\n'
        ' def hexdigest(self):return self.inner.hexdigest()\n'
        'os.stat=stale_stat;hashlib.sha256=Hasher;exec(compile(code,"<stale-metadata>","exec"))\n'
    )
    wrapper.chmod(0o755)
    bootstrap = release / 'workflow/support/gg_entrypoint_bootstrap.sh'
    result = run_bash(f'source {shlex.quote(str(bootstrap))}; export GG_BOOTSTRAP_PYTHON={shlex.quote(str(wrapper))}; '
                      f'export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; '
                      f'gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation', tmp_path)
    expected = bool(policy) and not persistent
    assert (result.returncode == 0) is expected, result.stderr
    if policy:
        assert result.stderr.count('restarting complete verification') == (2 if persistent else 1)
    else:
        assert 'restarting complete verification' not in result.stderr
    if expected:
        assert result.stdout.strip() == str(release / 'workflow')

@pytest.mark.skipif(sys.platform != "linux", reason="node cache filesystem probe uses Linux stat")
def test_explicit_node_runtime_cache_freezes_the_verified_copy(tmp_path):
    release = tmp_path / "release"
    snapshot = _write_runtime_release_contract(release, "gg_input_generation",
                                               launch_storage="readonly-hardlinks-v1",
                                               additional_files={"fixture.txt": b"approved"})
    bootstrap = release / "workflow/support/gg_entrypoint_bootstrap.sh"
    command = (f"source {shlex.quote(str(bootstrap))}; "
               f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={snapshot}; "
               "export KFAUTO_RUNTIME_NODE_CACHE=verified-local-v1; "
               f"gg_validate_explicit_runtime_release {shlex.quote(str(release))} gg_input_generation")
    first = run_bash(command, tmp_path)
    assert first.returncode == 0, first.stderr
    cached = Path(first.stdout.strip()).parent
    assert cached != release and cached.parent.name == f".genegalleon-runtime-cache-{os.getuid()}"
    try:
        target = cached / "fixture.txt"
        initial = target.stat()
        original = release / "fixture.txt"
        original.chmod(0o644)
        original.write_bytes(b"changed!")
        original.chmod(0o444)
        second = run_bash(command, tmp_path)
        assert second.returncode == 0 and second.stdout == first.stdout, second.stderr
        assert target.read_bytes() == b"approved" and target.stat().st_ino == initial.st_ino
        target.chmod(0o644)
        target.write_bytes(b"changed!")
        target.chmod(0o444)
        blocked = run_bash(command, tmp_path)
        assert blocked.returncode != 0 and "file changed: fixture.txt" in blocked.stderr
    finally:
        shutil.rmtree(cached)
        cached.with_name(cached.name + ".lock").unlink()


def test_bootstrap_and_runtime_snapshot_use_python3_when_python_absent(tmp_path):
    release = tmp_path / "release"
    digest = _write_runtime_release_contract(release, "gg_genome_evolution")
    tools = tmp_path / "bin"
    tools.mkdir()
    (tools / "python3").symlink_to(sys.executable)
    for name in ("dirname", "basename", "stat", "sha256sum", "shasum", "awk", "mktemp",
                 "mkdir", "chmod", "cmp", "cp", "ln", "rm", "mv"):
        executable = shutil.which(name)
        if executable:
            (tools / name).symlink_to(executable)
    command = (
        f"source {shlex.quote(str(release / 'workflow/support/gg_entrypoint_bootstrap.sh'))}; "
        f"source {shlex.quote(str(GG_UTIL_PATH))}; "
        f"export KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256={digest} PATH={shlex.quote(str(tools))}; "
        "unset GG_BOOTSTRAP_PYTHON; "
        "gg_validate_explicit_runtime_release release gg_genome_evolution && "
        "gg_share_runtime_file release/VERSION snapshot pool"
    )
    result = run_bash(command, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "snapshot").read_bytes() == (release / "VERSION").read_bytes()
