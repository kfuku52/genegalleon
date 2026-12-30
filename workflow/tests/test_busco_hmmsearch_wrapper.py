import gzip
import os
import shlex
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
WORKFLOW_DIR = REPO_ROOT / "workflow"
SUPPORT_DIR = WORKFLOW_DIR / "support"
GG_BUSCO_PATH = SUPPORT_DIR / "gg_busco.sh"
HMMSEARCH_WRAPPER_PATH = SUPPORT_DIR / "gg_wrapper_bin" / "hmmsearch"


def _write_executable(path: Path, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def _run_bash(command: str, cwd: Path, env: dict[str, str] | None = None):
    run_env = os.environ.copy()
    if env:
        run_env.update(env)
    return subprocess.run(
        ["bash", "-c", command],
        cwd=cwd,
        capture_output=True,
        text=True,
        env=run_env,
        check=False,
    )


def test_busco_output_exists_uses_canonical_path_without_directory_rescan(tmp_path: Path):
    busco_dir = tmp_path / "busco"
    busco_dir.mkdir()
    (busco_dir / "Amphizonella_sp.busco.full.tsv").write_text(
        "Busco id\\tStatus\\n", encoding="utf-8"
    )
    command = (
        f"source {shlex.quote(str(WORKFLOW_DIR / 'support' / 'gg_util.sh'))}; "
        f"source {shlex.quote(str(GG_BUSCO_PATH))}; "
        "find() { echo unexpected-find >&2; return 91; }; "
        f"busco_output_exists_for_species {shlex.quote(str(busco_dir))} "
        "Amphizonella_sp '*busco.full.tsv'"
    )

    completed = _run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr
    assert "unexpected-find" not in completed.stderr


def test_hmmsearch_wrapper_creates_modified_fas_symlink_when_missing(tmp_path: Path):
    real_hmmsearch = tmp_path / "bin" / "hmmsearch-real"
    observed_args = tmp_path / "observed.args"
    _write_executable(
        real_hmmsearch,
        f"""#!/usr/bin/env bash
set -euo pipefail
printf '%s\\n' "$@" > {shlex.quote(str(observed_args))}
[[ -e "${{!#}}" ]]
""",
    )

    metaeuk_dir = tmp_path / "metaeuk_output" / "initial_results"
    metaeuk_dir.mkdir(parents=True)
    fallback_input = metaeuk_dir / "busco_infile_cds.fa.fas"
    expected_input = metaeuk_dir / "busco_infile_cds.fa.modified.fas"
    fallback_input.write_text(">seq1\nAAAA\n", encoding="utf-8")

    completed = subprocess.run(
        [
            "bash",
            str(HMMSEARCH_WRAPPER_PATH),
            "--domtblout",
            str(tmp_path / "domtblout.tsv"),
            "--cpu",
            "1",
            str(tmp_path / "marker.hmm"),
            str(expected_input),
        ],
        capture_output=True,
        text=True,
        env={
            **os.environ,
            "GG_REAL_HMMSEARCH": str(real_hmmsearch),
            "GG_BUSCO_METAEUK_MODIFIED_FAS_COMPAT": "1",
        },
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
    assert expected_input.is_symlink()
    assert expected_input.resolve() == fallback_input.resolve()
    assert observed_args.read_text(encoding="utf-8").splitlines()[-1] == str(expected_input)
    assert "GeneGalleon BUSCO compatibility: created" in completed.stderr


@pytest.mark.parametrize("alias", ["same_path", "symlink", "hardlink"])
def test_hmmsearch_wrapper_rejects_recursive_file_aliases(tmp_path: Path, alias: str):
    wrapper = tmp_path / "wrapper"
    shutil.copyfile(HMMSEARCH_WRAPPER_PATH, wrapper)
    wrapper.chmod(0o700)
    real = wrapper
    if alias != "same_path":
        real = tmp_path / "real search"
        if alias == "symlink":
            real.symlink_to(wrapper)
        else:
            os.link(wrapper, real)
    completed = subprocess.run(
        ["bash", str(wrapper), "--help"], capture_output=True, text=True, timeout=5,
        env={**os.environ, "GG_REAL_HMMSEARCH": str(real)}, check=False,
    )
    assert completed.returncode == 1
    assert "resolves to the GeneGalleon wrapper itself" in completed.stderr


@pytest.mark.parametrize("exit_code", [0, 37])
def test_hmmsearch_wrapper_forwards_without_readlink_processes(tmp_path: Path, exit_code: int):
    bin_dir = tmp_path / "bin"
    marker = tmp_path / "unexpected-readlink"
    _write_executable(bin_dir / "readlink", f"#!/bin/sh\ntouch {shlex.quote(str(marker))}\nexit 97\n")
    real = tmp_path / "real search"
    _write_executable(real, '#!/bin/sh\nprintf "%s\\0" "$@"\nexit ' + str(exit_code) + '\n')
    link = tmp_path / "linked search"
    link.symlink_to(real)
    argv = ["--cpu", "1", "marker with spaces.hmm", "input[*].faa"]
    completed = subprocess.run(
        ["bash", str(HMMSEARCH_WRAPPER_PATH), *argv], capture_output=True, timeout=5,
        env={**os.environ, "GG_REAL_HMMSEARCH": str(link), "PATH": str(bin_dir) + os.pathsep + os.environ["PATH"]},
        check=False,
    )
    assert completed.returncode == exit_code
    assert completed.stdout == b"\0".join(x.encode() for x in argv) + b"\0"
    assert not completed.stderr
    assert not marker.exists()


def test_hmmsearch_wrapper_preserves_real_hmmer_help(tmp_path: Path):
    real = shutil.which("hmmsearch")
    if real is None:
        pytest.skip("HMMER is not installed")
    expected = subprocess.run([real, "-h"], capture_output=True, check=True)
    completed = subprocess.run(
        ["bash", str(HMMSEARCH_WRAPPER_PATH), "-h"], capture_output=True, timeout=10,
        env={**os.environ, "GG_REAL_HMMSEARCH": real}, check=False,
    )
    assert completed.returncode == expected.returncode
    assert completed.stdout == expected.stdout
    assert completed.stderr == expected.stderr


def test_gg_run_busco_with_metaeuk_modified_fas_compat_wraps_busco_env(tmp_path: Path):
    bin_dir = tmp_path / "bin"
    real_hmmsearch = bin_dir / "hmmsearch"
    busco = bin_dir / "busco"
    observed_wrapper = tmp_path / "observed.wrapper"
    observed_real = tmp_path / "observed.real"
    observed_compat = tmp_path / "observed.compat"
    _write_executable(
        real_hmmsearch,
        """#!/usr/bin/env bash
set -euo pipefail
exit 0
""",
    )
    _write_executable(
        busco,
        f"""#!/usr/bin/env bash
set -euo pipefail
command -v hmmsearch > {shlex.quote(str(observed_wrapper))}
printf '%s\\n' "${{GG_REAL_HMMSEARCH:-}}" > {shlex.quote(str(observed_real))}
printf '%s\\n' "${{GG_BUSCO_METAEUK_MODIFIED_FAS_COMPAT:-}}" > {shlex.quote(str(observed_compat))}
""",
    )

    command = (
        f"source {shlex.quote(str(GG_BUSCO_PATH))}; "
        f"gg_support_dir={shlex.quote(str(SUPPORT_DIR))}; "
        "gg_run_busco_with_metaeuk_modified_fas_compat "
        "--in input.fasta --mode transcriptome --out busco_tmp"
    )

    completed = _run_bash(
        command,
        cwd=tmp_path,
        env={
            "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        },
    )

    assert completed.returncode == 0, completed.stderr
    assert observed_wrapper.read_text(encoding="utf-8").strip() == str(HMMSEARCH_WRAPPER_PATH)
    assert observed_real.read_text(encoding="utf-8").strip() == str(real_hmmsearch)
    assert observed_compat.read_text(encoding="utf-8").strip() == "1"


def test_gg_run_busco_with_metaeuk_modified_fas_compat_enforces_opt_in_timeout(tmp_path: Path):
    if shutil.which("timeout") is None:
        pytest.skip("GNU timeout is unavailable on this host")
    bin_dir = tmp_path / "bin"
    _write_executable(bin_dir / "hmmsearch", "#!/usr/bin/env bash\nexit 0\n")
    _write_executable(bin_dir / "busco", "#!/usr/bin/env bash\nsleep 5\n")
    command = (
        f"source {shlex.quote(str(GG_BUSCO_PATH))}; "
        f"gg_support_dir={shlex.quote(str(SUPPORT_DIR))}; "
        "GG_BUSCO_TIMEOUT_SECONDS=1 gg_run_busco_with_metaeuk_modified_fas_compat --in input.fasta"
    )

    completed = _run_bash(
        command,
        cwd=tmp_path,
        env={"PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}"},
    )

    assert completed.returncode == 124


def test_gg_busco_stderr_matches_known_metaeuk_modified_fas_bug(tmp_path: Path):
    stderr_log = tmp_path / "busco.stderr.log"
    stderr_log.write_text(
        "Error: Failed to open sequence file "
        "/tmp/run_eukaryota_odb12/metaeuk_output/initial_results/busco_infile_cds.fa.modified.fas for reading\n",
        encoding="utf-8",
    )

    command = (
        f"source {shlex.quote(str(GG_BUSCO_PATH))}; "
        f"gg_busco_stderr_matches_known_metaeuk_modified_fas_bug {shlex.quote(str(stderr_log))}"
    )

    completed = _run_bash(command, cwd=tmp_path)

    assert completed.returncode == 0, completed.stderr


@pytest.mark.parametrize(
    ("arguments", "inherited", "expected"),
    [
        ([], None, "1"),
        (["--cpu", "4"], None, "4"),
        (["--cpu=4"], None, "4"),
        (["-c", "4"], None, "4"),
        (["-c4"], None, "4"),
        (["-c=4"], None, "4"),
        (["--cpu", "+0004"], None, "4"),
        (["--cpu", "8", "-c", "3"], None, "3"),
        (["--cpu", "4"], "1", "1"),
        (["--cpu", "4"], "2", "2"),
        (["--cpu", "4"], "32", "4"),
        (["--cpu", "4"], "+0002", "2"),
        (["--cpu", "4"], "0", "4"),
        (["--cpu", "4"], "not-a-number", "4"),
        ([], "32", "1"),
        (["--cpu", "4"], "999999999999999999999999999", "4"),
        (["--cpu", "bad"], "2", "1"),
        (["--cpu", "0"], "2", "1"),
        (["--cpu", "-4"], "2", "1"),
    ],
)
def test_busco_metaeuk_default_threads_obey_cpu_and_preserve_parent(
    tmp_path: Path, arguments: list[str], inherited: str | None, expected: str
):
    bin_dir = tmp_path / "bin"
    observed = tmp_path / "child"
    parent = tmp_path / "parent"
    observed_args = tmp_path / "arguments"
    _write_executable(bin_dir / "hmmsearch", "#!/usr/bin/env bash\nexit 0\n")
    _write_executable(
        bin_dir / "busco",
        "#!/usr/bin/env bash\nset -euo pipefail\n"
        f"printf '%s\\n' \"$MMSEQS_NUM_THREADS\" \"$OMP_NUM_THREADS\" "
        f"> {shlex.quote(str(observed))}\n"
        f"printf '%s\\n' \"$@\" > {shlex.quote(str(observed_args))}\n",
    )
    setting = (
        "unset MMSEQS_NUM_THREADS"
        if inherited is None
        else f"export MMSEQS_NUM_THREADS={shlex.quote(inherited)}"
    )
    argv = ["--in", "input with spaces.fasta", "--mode", "transcriptome", *arguments]
    command = (
        f"source {shlex.quote(str(GG_BUSCO_PATH))}; "
        f"gg_support_dir={shlex.quote(str(SUPPORT_DIR))}; "
        f"{setting}; "
        f"printf '%s\\n' \"${{MMSEQS_NUM_THREADS-__unset__}}\" > {shlex.quote(str(parent))}; "
        f"gg_run_busco_with_metaeuk_modified_fas_compat {shlex.join(argv)}; "
        f"printf '%s\\n' \"${{MMSEQS_NUM_THREADS-__unset__}}\" >> {shlex.quote(str(parent))}"
    )
    completed = _run_bash(
        command,
        cwd=tmp_path,
        env={"PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}", "OMP_NUM_THREADS": "1"},
    )

    assert completed.returncode == 0, completed.stderr
    assert observed.read_text(encoding="utf-8").splitlines() == [expected, "1"]
    assert observed_args.read_text(encoding="utf-8").splitlines() == argv
    assert parent.read_text(encoding="utf-8").splitlines() == [
        inherited if inherited is not None else "__unset__"
    ] * 2


def test_busco_timeout_child_inherits_thread_limit_and_exit_status(tmp_path: Path):
    if shutil.which("timeout") is None:
        pytest.skip("GNU timeout is unavailable on this host")
    bin_dir = tmp_path / "bin"
    observed = tmp_path / "child"
    _write_executable(bin_dir / "hmmsearch", "#!/usr/bin/env bash\nexit 0\n")
    _write_executable(
        bin_dir / "busco",
        "#!/usr/bin/env bash\nset -euo pipefail\n"
        f"printf '%s\\n' \"$MMSEQS_NUM_THREADS\" > {shlex.quote(str(observed))}\n"
        "exit 23\n",
    )
    command = (
        f"source {shlex.quote(str(GG_BUSCO_PATH))}; "
        f"gg_support_dir={shlex.quote(str(SUPPORT_DIR))}; "
        "GG_BUSCO_TIMEOUT_SECONDS=30 "
        "gg_run_busco_with_metaeuk_modified_fas_compat --cpu 4"
    )
    completed = _run_bash(
        command,
        cwd=tmp_path,
        env={
            "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
            "MMSEQS_NUM_THREADS": "32",
        },
    )

    assert completed.returncode == 23, completed.stderr
    assert observed.read_text(encoding="utf-8").splitlines() == ["4"]


@pytest.mark.parametrize("damaged", [False, True])
def test_busco_staging_preserves_source_and_checks_all_members(tmp_path, damaged):
    source = tmp_path / "sample with space.fa.gz"
    data = gzip.compress(b">one\nATGC\n") + gzip.compress(b">two\nCTAG\n")
    source.write_bytes(data[:-4] if damaged else data)
    work = tmp_path / "work"
    work.mkdir()
    script = r'''source "$1"
stage=$(gg_stage_busco_fasta "$2" work/input.fasta 1) || exit 42
cd work
test "${stage##*/}" = input.fasta.gz
test -L input.fasta.gz
test input.fasta.gz -ef "../$2"
rm input.fasta.gz
'''
    result = subprocess.run(["bash", "-c", script, "test", GG_BUSCO_PATH, source.name], cwd=tmp_path)
    assert result.returncode == (42 if damaged else 0)
    assert not list(work.iterdir())
    assert source.read_bytes() == (data[:-4] if damaged else data)


def test_busco_retry_replaces_only_scratch_links(tmp_path):
    source = tmp_path / "current.fa.gz"
    source.write_bytes(gzip.compress(b">new\nATG\n"))
    previous = tmp_path / "previous.fa.gz"
    previous.write_bytes(gzip.compress(b">old\nAAT\n"))
    old_data = previous.read_bytes()
    staged = tmp_path / "input.fasta.gz"
    staged.symlink_to(previous)
    command = ["bash", "-c", 'source "$1"; gg_stage_busco_fasta "$2" input.fasta 1',
               "test", GG_BUSCO_PATH, source]
    subprocess.run(command, cwd=tmp_path, check=True)
    assert staged.is_symlink() and staged.samefile(source)
    assert previous.read_bytes() == old_data
    staged.unlink()
    staged.write_bytes(old_data)
    assert subprocess.run(command, cwd=tmp_path).returncode != 0
    assert staged.read_bytes() == old_data
