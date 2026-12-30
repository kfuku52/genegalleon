"""Offline contracts for the private optional image. No Docker daemon or checkout needed."""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

CONTAINER = Path(__file__).resolve().parents[2] / "container"
DOCKERFILE = "Dockerfile.optional_engines"
WRAPPER = "build_optional_engines.sh"


def test_optional_build_stages_and_runtime_contract():
    recipe = (CONTAINER / DOCKERFILE).read_text()
    mintx, rest = recipe.split("FROM ubuntu:noble AS aioi-build")
    aioi, runtime = rest.split("FROM ${BASE_IMAGE}")
    assert "FROM rust:slim-bookworm" in mintx
    assert 'cargo build --release --locked --jobs "${GG_BUILD_JOBS}"' in mintx
    for requirement in (
        "cmake", "zlib1g-dev", "-DCMAKE_CXX_STANDARD=20", "-DCMAKE_BUILD_TYPE=Release",
        "-DBUILD_TESTING=OFF", "-DAIOI_ENABLE_REFERENCE_TESTS=OFF",
        'cmake --build build --parallel "${GG_BUILD_JOBS}"', "DESTDIR=/stage cmake --install build",
    ):
        assert requirement in aioi
    for name, stage in (("mintx", mintx), ("aioi", aioi)):
        revision = "${" + name.upper() + "_REPO_SHA}"
        assert f'https://github.com/kfuku52/{name}.git "{revision}"' in stage
        assert 'git checkout -q --detach FETCH_HEAD' in stage
        assert f'test "$(git rev-parse HEAD)" = "{revision}"' in stage
        assert f"/share/licenses/{name}" in stage
        assert f"COPY --from={name}-build /stage/usr/local/ /usr/local/" in runtime
        assert f'io.genegalleon.{name}-revision="{revision}"' in runtime
    assert not re.search(r"^(ENTRYPOINT|CMD|ENV|ADD|COPY (?!--from=))", recipe, re.MULTILINE)
    assert not re.search(r"io\.genegalleon\.(runtime-input|build-input|security-refresh-epoch|build-target)", recipe)
    assert "source_revisions.tsv" not in recipe
    assert not re.search(r"apt-get|rustc|cargo|cmake", runtime)
    for probe in (
        "mintx workflow coassemble --help", "--plan", "mintx workflow products --help", "--complete-fallback",
        "mintx workflow postprocess --help", "mintx workflow annotate --help", "aioi support --help", "aioi resources",
        "/usr/local/share/aioi", "/opt/conda/lib/libncbi-vdb.so.3", "VDBManagerMakeRead",
        "optional_engines.tsv", "sha256sum /usr/local/bin/mintx /usr/local/bin/aioi",
    ):
        assert probe in runtime
    for name in (
        "Dockerfile", "buildx.sh", "scripts/resolve_source_revisions.sh", "apptainer_local_build.sh",
        "scripts/check_runtime_freshness.sh", "scripts/compute_build_input_hash.sh",
    ):
        assert not re.search(r"mintx|aioi|optional_engines", (CONTAINER / name).read_text(), re.IGNORECASE)


@pytest.mark.parametrize("failure", [
    "", "plan", "complete-fallback", "workflow coassemble --help", "workflow products --help",
    "workflow postprocess --help", "workflow annotate --help", "support --help", "missing-support",
    "resources", "missing-data",
])
def test_installed_cli_probes(tmp_path, failure):
    # Exercise the recipe against a Clap-style CLI with options scoped to each subcommand.
    recipe = (CONTAINER / DOCKERFILE).read_text()
    probes, boundary, _ = recipe.split("ldconfig -X\n", 1)[1].partition("\npython -c ")
    assert boundary
    probes = probes.replace("/opt/pg/logs", ".").replace("/usr/local/", '"$PWD"/')
    data = tmp_path / "share/aioi"
    data.mkdir(parents=True)
    (data / "LICENSE").write_text("license")
    if failure != "missing-data":
        (data / "resource").write_text("data")
    binaries = tmp_path / "bin"
    binaries.mkdir()
    for name in ("mintx", "aioi"):
        command = binaries / name
        command.write_text("""#!/bin/bash
case "${0##*/} $*" in
    "mintx workflow --help") echo "coassemble products postprocess annotate" ;;
    "mintx workflow coassemble --help") echo "  --plan-only"; [[ "$FAIL" == plan ]] || echo "  --plan <FILE>" ;;
    "mintx workflow products --help") echo "  --complete-fallback-extra"
        [[ "$FAIL" == complete-fallback ]] || echo "  --complete-fallback" ;;
    "mintx workflow postprocess --help"|"mintx workflow annotate --help") echo "$*" ;;
    "aioi --help") echo "support" ;;
    "aioi support --help") [[ "$FAIL" == missing-support ]] || echo "support" ;;
    "aioi resources") echo "resource" ;;
    *) exit 2 ;;
esac
[[ "$FAIL" != "$*" ]]
""")
        command.chmod(0o700)
    result = subprocess.run(
        ["bash", "-euo", "pipefail", "-c", probes], cwd=tmp_path, text=True, capture_output=True, timeout=10,
        env={"PATH": f"{binaries}{os.pathsep}{os.environ['PATH']}", "FAIL": failure},
    )
    assert (result.returncode == 0) == (not failure), result.stderr


def test_installed_checksums_require_complete_matching_provenance(tmp_path):
    # Run the verifier from the image recipe against a disposable install tree.
    recipe = (CONTAINER / DOCKERFILE).read_text()
    script = recipe.split("<<'VERIFY'\n", 1)[1].split("\nVERIFY\n", 1)[0]
    script = script.replace("/usr/local/", "usr/local/").replace("/opt/pg/", "opt/pg/")

    def verify(*args):
        return subprocess.run(
            ["bash", "-c", script, "check_optional_engines.sh", *args],
            cwd=tmp_path, text=True, capture_output=True, timeout=10,
        )

    revisions = ("a" * 40, "b" * 40)
    logs = tmp_path / "opt/pg/logs"
    logs.mkdir(parents=True)
    (logs / "optional_engines.tsv").write_text(f"source\trevision\nmintx\t{revisions[0]}\naioi\t{revisions[1]}\n")
    files = ["bin/mintx", "bin/aioi", "share/aioi/data file", "share/licenses/mintx/LICENSE", "share/licenses/aioi/LICENSE"]
    for name in files:
        path = tmp_path / "usr/local" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(name)
        if name.startswith("bin/"):
            path.chmod(0o755)
    manifest = logs / "optional_engines.sha256"
    checksums = verify("--print")
    assert checksums.returncode == 0, checksums.stderr
    assert len(checksums.stdout.splitlines()) == len(files) + 1
    manifest.write_text(checksums.stdout)
    assert verify().returncode == verify(*revisions).returncode == 0
    assert verify(*reversed(revisions)).returncode != 0
    manifest.write_text(checksums.stdout.splitlines(keepends=True)[0])
    assert verify().returncode != 0
    manifest.write_text(checksums.stdout)
    for name in files:
        path = tmp_path / "usr/local" / name
        path.write_text("damaged")
        assert verify().returncode != 0, name
        path.write_text(name)
        if name.startswith("bin/"):
            path.chmod(0o644)
            assert verify().returncode != 0, name
            path.chmod(0o755)
    assert verify(*revisions).returncode == 0


@pytest.fixture
def overlay(tmp_path):
    (tmp_path / "scripts").mkdir()
    for name in (WRAPPER, DOCKERFILE, "source_branches.env", "scripts/resolve_git_branch_sha.sh"):
        shutil.copyfile(CONTAINER / name, tmp_path / name)
    (tmp_path / "scripts/check_runtime_freshness.sh").write_text(
        'echo "preflight $*" >> calls\n[[ "$*" == "--docker base" ]] && exit "${STALE:-0}"\n'
    )
    (tmp_path / "git").write_text("""#!/bin/sh
echo "git $*" >> calls
case "$*" in
    "ls-remote --exit-code https://github.com/kfuku52/mintx.git refs/heads/main") echo "$MINTX_TIP" ;;
    "ls-remote --exit-code https://github.com/kfuku52/aioi.git refs/heads/main") echo "$AIOI_TIP" ;;
    *) exit 1 ;;
esac
""")
    (tmp_path / "docker").write_text("""#!/bin/bash
set -eu
echo "docker $*" >> calls
base='build|runtime|epoch|["tini","--"]|["bash"]|sha256:base'
case "$1 $2" in
    "image inspect")
        case "$4" in
            '{{.Id}}') echo "${BASE_NOW:-base}" ;;
            *mintx-revision*RootFS.Layers*) echo "$(cat metadata)|${INHERITED:-$base}|sha256:overlay" ;;
            *runtime-input*RootFS.Layers*) echo "base|linux/$ARCH|$RUNTIME||$base" ;;
            *)
                if [[ -n "${INSPECT_ERROR:-}" ]]; then echo "daemon unavailable" >&2; exit 1
                elif [[ -f metadata && -n "${COLLISION:-}" ]]; then echo ""
                elif [[ -n "${EXISTING+x}" ]]; then echo "$EXISTING"
                else echo "Error: No such image: $5" >&2; exit 1; fi ;;
        esac ;;
    "build --load")
        cat > context
        while [[ $# -gt 0 ]]; do
            case "$1" in
                --iidfile) echo result > "$2" ;;
                --build-arg) export "$2" ;;
            esac
            shift
        done
        echo "result|linux/$ARCH|$RUNTIME|$OPTIONAL_ENGINES_INPUT|$MINTX_REPO_SHA|$AIOI_REPO_SHA" > metadata
        exit "${BUILD_EXIT:-0}" ;;
    "run --rm") exit "${CHECK_EXIT:-0}" ;;
    "image tag") echo "$*" > tagged ;;
    *) exit 1 ;;
esac
""")
    for name in ("git", "docker"):
        (tmp_path / name).chmod(0o700)

    def invoke(*args, **overrides):
        return subprocess.run(
            ["bash", WRAPPER, *args], cwd=tmp_path, text=True, capture_output=True, timeout=15,
            env={
                "PATH": f"{tmp_path}{os.pathsep}{os.environ['PATH']}", "TMPDIR": str(tmp_path),
                "BASE_IMAGE": "local/genegalleon:dev", "ARCH": "arm64", "RUNTIME": "c" * 64,
                "MINTX_TIP": "a" * 40, "AIOI_TIP": "b" * 40, **overrides,
            },
        )
    return invoke


def test_private_build_and_freshness(overlay, tmp_path):
    build = overlay()
    assert build.returncode == 0, build.stderr
    log = tmp_path / "calls"
    calls = log.read_text()
    assert calls.count("git ls-remote") == 2
    assert calls.index("preflight --docker base") < calls.index("docker build")
    assert "docker build --load --platform linux/arm64" in calls
    assert "--push" not in calls and "--build-arg GG_BUILD_JOBS=2" in calls
    assert "--build-arg BASE_IMAGE=local/genegalleon:dev" in calls
    assert "--build-arg MINTX_REPO_SHA=" + "a" * 40 in calls
    assert "--build-arg AIOI_REPO_SHA=" + "b" * 40 in calls
    assert (tmp_path / "context").read_bytes() == (CONTAINER / DOCKERFILE).read_bytes()
    check = f"bash result /opt/pg/scripts/check_optional_engines.sh {'a' * 40} {'b' * 40}"
    assert calls.index(check) < calls.index("image tag result local/genegalleon:optional-engines")
    for field in (".Config.Entrypoint", ".Config.Cmd", "build-target", "security-refresh-epoch", "build-input"):
        assert calls.count(field) == 2
    assert overlay("--check").returncode == 0
    assert overlay("--check", MINTX_TIP="d" * 40).returncode != 0
    assert overlay("--check", AIOI_TIP="e" * 40).returncode != 0
    assert overlay("--check", CHECK_EXIT="7").returncode == 7
    assert overlay("--check", ARCH="amd64").returncode != 0
    (tmp_path / DOCKERFILE).write_text("# changed recipe\n")
    assert overlay("--check").returncode != 0
    assert log.read_text().count("docker build ") == log.read_text().count("image tag ") == 1


def test_exact_overrides_do_not_resolve_heads(overlay, tmp_path):
    options = dict(MINTX_REPO_SHA="D" * 40, AIOI_REPO_SHA="f" * 40, IMAGE="private:engines",
                   EXISTING="e" * 64, ARCH="amd64", GG_BUILD_JOBS="5")
    result = overlay(**options)
    assert result.returncode == 0, result.stderr
    assert overlay("--check", **options).returncode == 0
    calls = (tmp_path / "calls").read_text()
    assert "git " not in calls
    assert "--platform linux/amd64" in calls and "--build-arg GG_BUILD_JOBS=5" in calls
    assert "--build-arg MINTX_REPO_SHA=" + "d" * 40 in calls
    assert "--build-arg AIOI_REPO_SHA=" + "f" * 40 in calls
    assert "image tag result private:engines" in calls


@pytest.mark.parametrize(("base", "output"), [
    ("local/genegalleon", "local/genegalleon:latest"),
    ("local/genegalleon:dev", "docker.io/local/genegalleon:dev"),
    ("index.docker.io/library/genegalleon:dev", "genegalleon:dev"),
    ("genegalleon", "docker.io/library/genegalleon:latest"),
    ("localhost:5000/lab/genegalleon", "localhost:5000/lab/genegalleon:latest"),
])
def test_base_tag_aliases_rejected_before_inspect(overlay, tmp_path, base, output):
    result = overlay(BASE_IMAGE=base, IMAGE=output)
    assert result.returncode != 0 and "distinct output tag" in result.stderr
    assert not (tmp_path / "calls").exists()


def test_distinct_registry_and_tag_are_preserved(overlay, tmp_path):
    result = overlay(BASE_IMAGE="lab/genegalleon:dev", IMAGE="localhost:5000/lab/genegalleon:dev")
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "tagged").read_text().strip() == "image tag result localhost:5000/lab/genegalleon:dev"


@pytest.mark.parametrize("inherited", [
    'build|runtime|epoch|["tini","--"]|["bash"]|sha256:other',
    'build|runtime|epoch|["tini","--"]|["other"]|sha256:base',
    'build|runtime|epoch|["other"]|["bash"]|sha256:base',
    'build|development|epoch|["tini","--"]|["bash"]|sha256:base',
])
def test_rejects_wrong_parent_or_changed_base_config(overlay, tmp_path, inherited):
    result = overlay(INHERITED=inherited)
    assert result.returncode != 0 and "Stale" in result.stderr
    assert not (tmp_path / "tagged").exists()
    assert overlay().returncode == 0
    assert overlay("--check", INHERITED=inherited).returncode != 0


@pytest.mark.parametrize("options", [
    {"BASE_IMAGE": ""}, {"IMAGE": "local/genegalleon:dev"}, {"EXISTING": "ordinary"}, {"EXISTING": ""},
    {"GG_BUILD_JOBS": "0"}, {"MINTX_REPO_SHA": "main"}, {"AIOI_REPO_SHA": "a" * 39},
    {"STALE": "1"}, {"AIOI_TIP": "malformed"}, {"ARCH": "unsupported"},
    {"GG_RUNTIME_FRESHNESS": "off"}, {"INSPECT_ERROR": "1"},
    {"BUILD_EXIT": "4"}, {"CHECK_EXIT": "8"}, {"BASE_NOW": "changed"},
])
def test_failed_build_leaves_tag_alone(overlay, tmp_path, options):
    assert overlay(**options).returncode != 0
    assert not (tmp_path / "tagged").exists()
    assert not list(tmp_path.glob("tmp.*"))
    if not options.keys() & {"BUILD_EXIT", "CHECK_EXIT", "BASE_NOW"}:
        assert not (tmp_path / "context").exists()


def test_retry_rechecks_destination_before_tagging(overlay, tmp_path):
    options = {"MINTX_REPO_SHA": "1" * 40}
    collision = overlay(COLLISION="1", **options)
    assert collision.returncode != 0 and "Refusing to replace" in collision.stderr
    assert not (tmp_path / "tagged").exists()
    retry = overlay(**options)
    assert retry.returncode == 0, retry.stderr
    calls = (tmp_path / "calls").read_text()
    assert "mintx.git" not in calls and calls.count("aioi.git") == 2
    assert calls.count("image tag ") == 1
