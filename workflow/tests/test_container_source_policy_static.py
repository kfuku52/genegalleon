import os
import re
import subprocess
import sys
from pathlib import Path

import pytest
from test_owned_runtime_contracts import EXPECTED_SOURCES

REPO_ROOT = Path(__file__).resolve().parents[2]
PROGRAM_SHA_VARS = (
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


def declared_context_inputs():
    return subprocess.check_output(
        [sys.executable, str(REPO_ROOT / "container/scripts/list_build_inputs.py")], text=True
    ).splitlines()


def test_installed_source_manifest_matches_runtime_revision_contract():
    installer = (REPO_ROOT / "container/scripts/install_source_artifacts.sh").read_text(encoding="utf-8")
    declared_sources = re.search(r"^sources=\(([^)]+)\)$", installer, re.MULTILINE)
    assert declared_sources is not None
    sources = declared_sources.group(1).split()
    assert len(sources) == len(set(sources)), "Source manifest must not contain duplicate entries"
    assert set(sources) == EXPECTED_SOURCES


def test_native_mul_reconciliation_replaces_grampa_container_requirements():
    for name in ("base.required.txt", "base.arm64.required.txt"):
        required = (REPO_ROOT / "container/env" / name).read_text().splitlines()
        assert "grampa" not in required
    for name in ("required_commands.tsv", "required_commands.arm64.tsv"):
        required = (REPO_ROOT / "container/spec" / name).read_text().splitlines()
        assert "base\tgrampa.py" not in required
        assert "base\tnwkit" in required
    probe = (REPO_ROOT / "container/scripts/check_nwkit_reconciliation.py").read_text()
    assert '"nwkit", "mul-reconcile"' in probe
    assert 'check_mul_reconciliation(work)' in probe


def test_program_source_defaults_are_moving_branches_not_commit_pins():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    buildx = (REPO_ROOT / "container" / "buildx.sh").read_text(encoding="utf-8")
    apptainer = (REPO_ROOT / "container" / "apptainer_local_build.sh").read_text(encoding="utf-8")
    branches_path = REPO_ROOT / "container" / "source_branches.env"
    branches = branches_path.read_text(encoding="utf-8")

    assert not (REPO_ROOT / "container" / "source_pins.env").exists()
    assert 'source "${script_dir}/source_branches.env"' in buildx
    assert 'source "${script_dir}/source_branches.env"' in apptainer
    assert "GG_PIN_" not in branches
    assert "_REPO_SHA=" not in branches
    branch_assignments = re.findall(r"^GG_SOURCE_([A-Z0-9_]+)_REPO_REF=(\S+)$", branches, re.MULTILINE)
    # Keep the optional sources separate from the ordinary image inventory.
    base_sources = {var.removeprefix("KFU52_").removesuffix("_REPO_SHA") for var in PROGRAM_SHA_VARS}
    optional_sources = {"ORIONGENO", "MINTX", "AIOI"}
    assert base_sources.isdisjoint(optional_sources)
    expected = {name: "master" for name in base_sources}
    expected.update(dict.fromkeys(optional_sources | {"LOCUSKIT"}, "main"))
    assert sorted(branch_assignments) == sorted(expected.items())
    optional_runtime = (REPO_ROOT / 'workflow/support/oriongeno_runtime.py').read_text()
    assert "['GG_SOURCE_ORIONGENO_REPO_REF']" in optional_runtime

    build_common = (REPO_ROOT / "container/build_common.sh").read_text()
    assert 'source "${script_dir}/build_common.sh"' in buildx
    assert 'source "${script_dir}/build_common.sh"' in apptainer
    for sha_var in PROGRAM_SHA_VARS:
        assert f'ARG {sha_var}=""' in dockerfile
        assert f"{sha_var}=${{{sha_var}:-}}" in build_common

    policy_files = [
        REPO_ROOT / "container" / "Dockerfile",
        REPO_ROOT / "container" / "Dockerfile.optional_engines",
        REPO_ROOT / "container" / "build_optional_engines.sh",
        REPO_ROOT / "container" / "buildx.sh",
        REPO_ROOT / "container" / "build_common.sh",
        REPO_ROOT / "container" / "apptainer_local_build.sh",
        REPO_ROOT / "container" / "scripts" / "compute_build_input_hash.sh",
        REPO_ROOT / ".github" / "workflows" / "container-ghcr.yml",
        REPO_ROOT / ".github" / "workflows" / "release-sif.yml",
    ]
    for path in policy_files:
        text = path.read_text(encoding="utf-8")
        assert "source_pins" not in text
        assert "GG_PIN_" not in text
        assert not re.search(r'(?:ARG\s+)?[A-Z0-9_]+_REPO_SHA=(?:"?)[0-9a-f]{40}(?:"?)', text)


def test_all_container_build_paths_resolve_one_snapshot_per_build():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    buildx = (REPO_ROOT / "container" / "buildx.sh").read_text(encoding="utf-8")
    apptainer = (REPO_ROOT / "container" / "apptainer_local_build.sh").read_text(encoding="utf-8")

    assert 'ARG KFU52_REPO_REF=""' in dockerfile
    assert 'ARG KFU52_AMALGKIT_REPO_REF=""' in dockerfile
    assert 'ARG KFU52_CSUBST_REPO_REF=""' in dockerfile
    for wrapper in (buildx, apptainer):
        assert 'resolve_source_revisions.sh" --format env --scope all' in wrapper
        assert "resolve_source_sha " not in wrapper
    installer = (REPO_ROOT / "container/scripts/install_source_artifacts.sh").read_text()
    assert "> /opt/pg/logs/source_revisions.tsv" in installer
    assert "install_source_artifacts.sh" in dockerfile


@pytest.mark.parametrize("mode", ["load", "push"])
def test_buildx_honors_output_mode_and_external_cache_importers_in_ci(tmp_path, mode):
    docker = tmp_path / "docker"
    docker.write_text('''#!/bin/sh
case "$1:$2" in
    buildx:ls) exit 0 ;;
    buildx:inspect) printf 'Driver: docker-container\\n' ;;
    buildx:build) printf '%s\\n' "$@" > "$BUILD_ARGS" ;;
    *) exit 1 ;;
esac
''')
    docker.chmod(0o755)
    args_path = tmp_path / "build-args"
    cache_sources = ["type=registry,ref=ghcr.io/example/genegalleon:latest", "type=gha,scope=container-linux-amd64"]
    result = subprocess.run(
        ["bash", "container/buildx.sh"], cwd=REPO_ROOT,
        env=os.environ | {var: f"{index:040x}" for index, var in enumerate(PROGRAM_SHA_VARS, start=1)} | {
            "PATH": f"{tmp_path}:{os.environ['PATH']}", "CI": "1", "MODE": mode, "PLATFORMS": "linux/amd64", "BUILD_ARGS": str(args_path),
            "CACHE_FROM": "\n\n".join(cache_sources) + "\n", "CACHE_TO": "type=inline",
            "PRINT_BUILD_INPUT_HASH": "0",
        }, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    args = args_path.read_text().splitlines()
    assert [arg for arg in args if arg in ("--load", "--push")] == [f"--{mode}"]
    assert [args[index + 1] for index, arg in enumerate(args) if arg == "--cache-from"] == cache_sources
    assert args[args.index("--cache-to") + 1] == "type=inline"


def test_container_build_paths_share_python_compatibility_constraints():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    apptainer_template = (REPO_ROOT / "container" / "apptainer_local_build.def.template").read_text(encoding="utf-8")
    apptainer_build = (REPO_ROOT / "container" / "apptainer_local_build.sh").read_text(encoding="utf-8")
    requirements_path = REPO_ROOT / "container" / "pip-compatibility.requirements.txt"
    requirements = requirements_path.read_text(encoding="utf-8")

    assert "-r /opt/pg/pip-compatibility.requirements.txt" in dockerfile
    assert "-r /opt/pg/pip-compatibility.requirements.txt" in apptainer_template
    assert (
        "@@STAGING_ROOT@@/pip-compatibility.requirements.txt /opt/pg/pip-compatibility.requirements.txt"
    ) in apptainer_template
    assert "--stage-native-context" in apptainer_build
    assert "container/pip-compatibility.requirements.txt" in declared_context_inputs()
    assert "python -m pip check" in dockerfile
    assert "python -m pip check" in apptainer_template
    for package in (
        "lxml",
        "ete4",
        "genomepy",
        "mysql-connector-python",
        "ortools",
        "protobuf",
        "defusedxml",
    ):
        assert f"{package}==" in requirements
    assert "reportlab" in requirements.splitlines()
    assert "pillow>=13.0.0" in requirements
    assert "pypdf>=6.19.0" in requirements
    assert "setuptools<82" in requirements


def test_container_build_paths_refresh_system_security_packages_daily():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    buildx = (REPO_ROOT / "container" / "buildx.sh").read_text(encoding="utf-8")
    build_hash = (REPO_ROOT / "container" / "scripts" / "compute_build_input_hash.sh").read_text(encoding="utf-8")
    apptainer_template = (REPO_ROOT / "container" / "apptainer_local_build.def.template").read_text(encoding="utf-8")
    apptainer_build = (REPO_ROOT / "container" / "apptainer_local_build.sh").read_text(encoding="utf-8")

    assert 'ARG SECURITY_REFRESH_EPOCH=""' in dockerfile
    assert "apt-get upgrade --with-new-pkgs -y" in dockerfile
    assert "apt-get --simulate dist-upgrade" in dockerfile
    assert "Upgradeable system packages remain after the security refresh" in dockerfile
    assert 'io.genegalleon.security-refresh-epoch="${SECURITY_REFRESH_EPOCH}"' in dockerfile
    assert '"security_refresh_epoch=${security_refresh_epoch}"' in build_hash
    assert 'hash_mode="runtime"' in build_hash
    build_common = (REPO_ROOT / "container/build_common.sh").read_text()
    assert 'SECURITY_REFRESH_EPOCH="$(date -u +%F)"' in build_common
    assert '--build-arg SECURITY_REFRESH_EPOCH="${SECURITY_REFRESH_EPOCH}"' in buildx
    assert 'source "${script_dir}/build_common.sh"' in apptainer_build
    assert "s|@@SECURITY_REFRESH_EPOCH@@|" in apptainer_build
    assert "io.genegalleon.security-refresh-epoch @@SECURITY_REFRESH_EPOCH@@" in apptainer_template
    assert "security_refresh_epoch.txt" in dockerfile
    assert "security_refresh_epoch.txt" in apptainer_template


def test_python_ci_follows_current_csubst_branch_without_a_commit_pin():
    requirements = (REPO_ROOT / "workflow/tests/requirements.txt").read_text(encoding="utf-8")
    lock = (REPO_ROOT / "workflow/tests/requirements.lock.txt").read_text(encoding="utf-8")

    assert "csubst @ git+https://github.com/kfuku52/csubst.git@master" in requirements
    assert not re.search(r"csubst[^\n]*@[0-9a-f]{40}", requirements)
    assert not re.search(r"csubst[^\n]*@[0-9a-f]{40}", lock)


def test_native_apptainer_build_records_source_revisions():
    apptainer_template = (REPO_ROOT / "container" / "apptainer_local_build.def.template").read_text(encoding="utf-8")

    assert "install_source_artifacts.sh" in apptainer_template
    for source in (
        "amalgkit",
        "cdskit",
        "csubst",
        "nwkit",
        "BUSCO",
        "paml",
        "iqtree",
        "ASTER",
        "locuskit",
        "kftools",
        "rkftools",
    ):
        assert source in apptainer_template


def test_shared_source_resolver_preserves_exact_overrides_and_owned_scope():
    resolver = REPO_ROOT / "container" / "scripts" / "resolve_source_revisions.sh"
    env = os.environ.copy()
    for index, variable in enumerate(PROGRAM_SHA_VARS, start=1):
        env[variable] = f"{index:040x}"

    all_sources = subprocess.run(
        ["bash", str(resolver), "--format", "env", "--scope", "all"],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert all_sources.returncode == 0, all_sources.stderr
    assert all_sources.stdout.splitlines() == [f"{variable}={env[variable]}" for variable in PROGRAM_SHA_VARS]

    owned_sources = subprocess.run(
        ["bash", str(resolver), "--format", "tsv", "--scope", "owned"],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert owned_sources.returncode == 0, owned_sources.stderr
    assert owned_sources.stdout.splitlines()[0] == "source\trevision"
    assert "BUSCO\t" not in owned_sources.stdout
    assert "paml\t" not in owned_sources.stdout
    assert "iqtree\t" not in owned_sources.stdout
    assert "ASTER\t" not in owned_sources.stdout
    assert "nwkit\t" in owned_sources.stdout
    assert "csubst\t" in owned_sources.stdout


@pytest.mark.parametrize("fail_source", ["", "csubst"])
def test_source_resolution_runs_concurrently_and_publishes_only_complete_snapshots(tmp_path, fail_source):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    barrier = tmp_path / "barrier"
    barrier.mkdir()
    git = bin_dir / "git"
    # Every lookup waits for all configured sources to start. A serial implementation fails
    # at this barrier instead of relying on a timing-sensitive speed assertion.
    git.write_text(f"""#!{sys.executable}
import hashlib
import os
from pathlib import Path
import sys
import time

assert sys.argv[1:3] == ["ls-remote", "--exit-code"]
name = sys.argv[3].rsplit("/", 1)[-1].removesuffix(".git")
barrier = Path(os.environ["MOCK_GIT_BARRIER"])
(barrier / name).touch()
deadline = time.monotonic() + 10
while len(list(barrier.iterdir())) != {len(PROGRAM_SHA_VARS)}:
    if time.monotonic() >= deadline:
        sys.exit("source lookups did not start concurrently")
    time.sleep(0.01)
if name == os.environ["MOCK_GIT_FAIL_SOURCE"]:
    sys.exit(1)
print(hashlib.sha1(name.encode()).hexdigest(), sys.argv[4], sep="\\t")
""")
    git.chmod(0o755)
    env = os.environ.copy()
    for variable in PROGRAM_SHA_VARS:
        env.pop(variable, None)
    env.update(
        {
            "PATH": f"{bin_dir}{os.pathsep}{env['PATH']}",
            "MOCK_GIT_BARRIER": str(barrier),
            "MOCK_GIT_FAIL_SOURCE": fail_source,
        }
    )
    completed = subprocess.run(
        ["bash", str(REPO_ROOT / "container/scripts/resolve_source_revisions.sh")],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert len(list(barrier.iterdir())) == len(PROGRAM_SHA_VARS)
    if fail_source:
        assert completed.returncode != 0
        assert completed.stdout == ""
        assert "One or more upstream source revisions could not be resolved" in completed.stderr
    else:
        assert completed.returncode == 0, completed.stderr
        records = dict(line.split("=", 1) for line in completed.stdout.splitlines())
        assert list(records) == list(PROGRAM_SHA_VARS)
        assert all(re.fullmatch("[0-9a-f]{40}", sha) for sha in records.values())


def test_source_stages_have_independent_revision_inputs_and_no_runtime_ancestry():
    dockerfile = (REPO_ROOT / "container/Dockerfile").read_text()
    declarations = list(re.finditer(r"^FROM (\S+) AS (\S+)$", dockerfile, re.MULTILINE))
    stages = {}
    for index, declaration in enumerate(declarations):
        end = declarations[index + 1].start() if index + 1 < len(declarations) else len(dockerfile)
        stages[declaration[2]] = (declaration[1], dockerfile[declaration.end() : end])

    def ancestry(name, target="runtime"):
        while name in stages:
            yield name
            name = stages[name][0].replace("${BUILD_TARGET}", target)

    source_stages = {
        name: set(re.findall(r"^ARG ([A-Z0-9_]+_REPO_SHA)=", body, re.MULTILINE))
        for name, (_, body) in stages.items()
        if re.search(r"^ARG [A-Z0-9_]+_REPO_SHA=", body, re.MULTILINE)
    }
    assert len(source_stages) == len(PROGRAM_SHA_VARS)
    assert set.union(*source_stages.values()) == set(PROGRAM_SHA_VARS)
    for name, revisions in source_stages.items():
        assert len(revisions) == 1
        assert set(ancestry(name)) & source_stages.keys() == {name}
    for target in ("runtime", "development"):
        parents = set(ancestry(target, target))
        assert not parents.intersection(source_stages)
        assert not parents.intersection({"dependencies", "source-builder"})
        assert f"{target}-system" in parents
        if target == "runtime":
            assert "system" not in parents
        else:
            assert "system" in parents
        assert f'[[ "${{BUILD_TARGET}}" == "{target}" ]]' in stages[target][1]
    assert dockerfile.count("COPY --from=dependencies /opt/conda /opt/conda") == 1


def test_treevis_package_is_part_of_every_repository_owned_image_context():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    buildx = (REPO_ROOT / "container" / "buildx.sh").read_text(encoding="utf-8")
    apptainer_template = (REPO_ROOT / "container" / "apptainer_local_build.def.template").read_text(encoding="utf-8")
    apptainer_build = (REPO_ROOT / "container" / "apptainer_local_build.sh").read_text(encoding="utf-8")
    publish_workflow = (REPO_ROOT / ".github" / "workflows" / "container-ghcr.yml").read_text(encoding="utf-8")

    assert "COPY workflow/support/treevis /opt/pg/src/genegalleon.treevis" in dockerfile
    assert "R CMD INSTALL /opt/pg/src/genegalleon.treevis" in dockerfile
    build_hash = (REPO_ROOT / "container" / "scripts" / "compute_build_input_hash.sh").read_text(encoding="utf-8")
    assert "compute_build_input_hash.sh" in buildx
    assert "list_build_inputs.py" in build_hash
    inputs = declared_context_inputs()
    assert "workflow/support/treevis/DESCRIPTION" in inputs
    assert "workflow/support/treevis/NAMESPACE" in inputs
    assert "--stage-native-context" in apptainer_build
    assert "@@STAGING_ROOT@@/treevis /opt/pg/src/genegalleon.treevis" in apptainer_template
    assert "container/scripts/compute_build_input_hash.sh" in publish_workflow


def test_container_build_paths_pin_the_same_base_image_digest():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    apptainer_template = (REPO_ROOT / "container" / "apptainer_local_build.def.template").read_text(encoding="utf-8")
    base_pattern = re.compile(r"mambaorg/micromamba(?::noble)?@(sha256:[0-9a-f]{64})")

    docker_base = base_pattern.search(dockerfile)
    apptainer_base = base_pattern.search(apptainer_template)
    assert docker_base is not None
    assert apptainer_base is not None
    assert docker_base.group(1) == apptainer_base.group(1)
    # containers/image rejects references containing both a tag and a digest.
    assert apptainer_base.group(0) == "mambaorg/micromamba@" + apptainer_base.group(1)


def test_container_build_paths_include_archive_interoperability_commands():
    dockerfile = (REPO_ROOT / "container" / "Dockerfile").read_text(encoding="utf-8")
    apptainer_template = (REPO_ROOT / "container" / "apptainer_local_build.def.template").read_text(encoding="utf-8")
    required_commands = (REPO_ROOT / "container" / "spec" / "required_commands.tsv").read_text(encoding="utf-8")
    arm64_required_commands = (REPO_ROOT / "container" / "spec" / "required_commands.arm64.tsv").read_text(
        encoding="utf-8"
    )

    apt_runtime = (REPO_ROOT / "container/apt/runtime.txt").read_text().splitlines()
    assert "libarchive-tools" in apt_runtime
    assert "install_system_packages.sh runtime" in dockerfile
    assert "install_system_packages.sh development" in apptainer_template
    assert "base\tbsdtar" in required_commands
    assert "base\tbsdtar" in arm64_required_commands
    assert "apt-get install -y --no-install-recommends unzip" in dockerfile
    assert "unzip" in apt_runtime
    assert "base\tunzip" in required_commands
    assert "base\tunzip" in arm64_required_commands


def test_iqtree3_overlay_uses_unmodified_official_source():
    wrapper = (REPO_ROOT / "container/build_iqtree3_overlay.sh").read_text()
    dockerfile = (REPO_ROOT / "container/Dockerfile.iqtree3").read_text()
    assert "https://github.com/iqtree/iqtree3.git" in wrapper
    assert 'source "${script_dir}/source_branches.env"' in wrapper
    assert "${GG_SOURCE_IQTREE_REPO_REF}" in wrapper
    assert "submodule update --init --recursive" in wrapper
    assert 'git -C "${build_directory}/iqtree" rev-parse HEAD' in wrapper
    assert "IQTREE_SOURCE_REVISION=${revision}" in wrapper
    assert "likelihood-session" not in wrapper + dockerfile
    assert "radte_iqtree_session" not in dockerfile
    assert "COPY --from=build /iqtree-build/iqtree3" in dockerfile
    assert "-DBUILD_LIB=ON" in dockerfile
    assert "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON" in dockerfile
    assert "COPY --from=build /worker/bin/nwkit-iqtree-worker /usr/local/bin/" in dockerfile


def test_standard_container_builds_iqtree_cli_library_and_matching_nwkit_worker():
    dockerfile = (REPO_ROOT / "container/Dockerfile").read_text()
    native = (REPO_ROOT / "container/apptainer_local_build.def.template").read_text()
    builder = (REPO_ROOT / "container/scripts/build_iqtree_artifact.sh").read_text()
    installer = (REPO_ROOT / "container/scripts/install_source_artifacts.sh").read_text()
    validator = (REPO_ROOT / "container/scripts/validate_runtime.sh").read_text()
    assert "FROM system AS iqtree-build" in dockerfile
    assert "FROM iqtree-build AS iqtree-worker-build" in dockerfile
    assert "--mount=from=nwkit-build,source=/opt/pg/artifact,target=/tmp/nwkit-artifact" in dockerfile
    assert "--mount=from=nwkit-build,source=/opt/conda,target=/opt/conda,rw" in dockerfile
    assert "--mount=from=iqtree-worker-build" in dockerfile
    for path in (dockerfile, native):
        assert "build_iqtree_artifact.sh library" in path
        assert "build_iqtree_artifact.sh worker" in path
    assert "submodule update --init --recursive" in builder
    assert "-DBUILD_LIB=ON" in builder
    assert "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON" in builder
    assert "nwkit/data_iqtree/worker.cpp" in builder
    for action in ("build", "check"):
        assert f'PYTHONPATH="${{wheel_path}}" micromamba run -n base python "${{adapter}}/iqtree_library.py" {action}' in builder
    assert "source.tar.gz" in builder
    assert "LICENSE.nwkit" in builder
    assert "iqtree3_library_worker.json" in installer
    assert "check_iqtree_library.py" in validator
    for filename in ("required_commands.tsv", "required_commands.arm64.tsv"):
        required = (REPO_ROOT / "container/spec" / filename).read_text()
        assert "base\tnwkit-iqtree-worker\n" in required
        assert "base\tmcmctree\n" in required
        assert "base\tcodeml\n" in required


def test_standard_environment_omits_superseded_explicit_dependencies():
    for filename in ("base.required.txt", "base.arm64.required.txt"):
        requirements = (REPO_ROOT / "container/env" / filename).read_text().splitlines()
        assert not any(re.match(r"iqtree(?:[=<>!]|$)", line) for line in requirements)
        assert "paml" in requirements
    requirements = (REPO_ROOT / "container/env/base.r.required.txt").read_text().splitlines()
    assert "r-magic" not in requirements
    assert "r-grplasso" not in requirements
    assert "r-ape" in requirements
    assert "r-phytools" in requirements


def test_smudgeplot_runtime_requires_its_complete_native_toolchain():
    expected = {"FastK", "Histex", "Logex", "Symmex", "Fastrm", "smudgeplot"}
    for filename in ("required_commands.tsv", "required_commands.arm64.tsv"):
        entries = (REPO_ROOT / "container/spec" / filename).read_text().splitlines()
        commands = {line.split("\t")[1] for line in entries if line.startswith("base\t")}
        assert expected <= commands
    installer = (REPO_ROOT / "container/scripts/build_source_artifact.sh").read_text()
    assert "python -m venv /opt/smudgeplot" in installer
    assert "pip install 'numpy>=2.0'" in installer
    assert 'exec /opt/smudgeplot/bin/smudgeplot "$@"' in installer


def test_branch_mapping_uses_standard_nwkit_installation():
    container = REPO_ROOT / "container"
    for path in ("spec/required_commands.tsv", "spec/required_commands.arm64.tsv"):
        commands = (container / path).read_text().splitlines()
        assert "base\tnwkit" in commands
        assert "base\tmapnh" not in commands
    for path in ("apt/runtime.txt", "apt/development.txt", "Dockerfile",
                 "apptainer_local_build.def.template", "scripts/install_nonconda_fallbacks.sh"):
        assert not re.search(r"libbpp|mapnh|testnh", (container / path).read_text(), re.IGNORECASE)
