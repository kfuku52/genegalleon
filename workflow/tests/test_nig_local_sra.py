"""Offline DRA selection, publication and host bind checks."""

import csv
import errno
import os
import signal
import stat
import subprocess
import sys
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pytest

from workflow.support import nig_local_sra as dra

WORKFLOW = Path(__file__).resolve().parents[1]
DRR = "DRR1234567"
DRX = "DRX7654321"


def source(root, run=DRR, experiment=DRX, suffix=".sra"):
    base = "sra/ByExp/sra" if experiment.startswith("D") else "sralite/ByExp/litesra"
    path = root / base / experiment[:3] / experiment[:6] / experiment / run / (run + suffix)
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_bytes((run + suffix).encode())
    return path


def metadata(path, *rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=sorted(set().union(*rows)), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


@pytest.fixture
def tree(tmp_path):
    root, table, output = tmp_path / "fake dra", tmp_path / "runs.tsv", tmp_path / "getfastq"
    output.mkdir()
    metadata(table, dict(run=DRR, experiment=DRX))
    return root, table, output


def test_mixed_exact_matches_in_both_trees_and_independent_disposable_copies(tree, capsys):
    root, table, output = tree
    full = [
        source(root),
        source(root, "SRR00345678", "SRX00122233"),
        source(root, "ERR444555", "ERX111999"),
    ]
    source(root, "SRR00345678", "SRX00122233", ".lite.sra")
    source(root, "SRR00345679", "SRX00122233", ".sralite")
    source(root, "ERR444556", "ERX111999", ".lite.sra")
    source(root, "DRR111222", "DRX333444")  # right run, wrong experiment
    source(root, "DRR111223", DRX)  # unselected sibling
    metadata(table, dict(run=DRR, experiment=DRX + " RNA-Seq sample"),
             dict(run="SRR00345678", experiment="SRX00122233: title"),
             dict(run="ERR444555", experiment="ERX111999"),
             dict(run="SRR00345679", experiment="SRX00122233"),
             dict(run="ERR444556", experiment="ERX111999"),
             dict(run="DRR111222", experiment=DRX))
    original = table.read_bytes()
    dra.stage_archives(*tree)
    assert "hits=3 fallback=3 resume=0" in capsys.readouterr().out
    assert not list(output.parent.glob(".nig-sra-*.part"))
    assert sorted(p.name for p in output.iterdir()) == sorted(p.stem for p in full)
    for archive in full:
        staged = output / archive.stem / archive.name
        assert stat.S_ISREG(staged.lstat().st_mode) and staged.stat().st_nlink == 1
        assert not staged.samefile(archive)
        assert staged.read_bytes() == archive.read_bytes()
        staged.write_bytes(b"changed")
        staged.unlink()
        assert archive.read_bytes() == archive.name.encode()
    assert table.read_bytes() == original


def test_prefix_reuse_bounds_directory_opens_and_closes_on_interrupt(tree, monkeypatch, capsys):
    root, table, output = tree
    rows = []
    for i, family in enumerate("DES" * 6):
        for j in range(3):
            run, experiment = f"{family}RR{i:03}{j}", f"{family}RX{i:03}{j}"
            rows.append({"run": run, "experiment": experiment})
            source(root, run, experiment)
    metadata(table, *rows)
    real_open, real_close = os.open, os.close
    active = {}
    opens = Counter()

    def track_open(name, flags, *args, dir_fd=None, **kwargs):
        fd = real_open(name, flags, *args, dir_fd=dir_fd, **kwargs)
        if name == root.name or (dir_fd in active and flags & os.O_DIRECTORY):
            assert flags & os.O_NOFOLLOW and flags & os.O_DIRECTORY
            assert flags & os.O_ACCMODE == os.O_RDONLY
            depth = active.get(dir_fd, -1) + 1
            active[fd] = depth
            opens[depth] += 1
            assert len(active) <= 8
        return fd

    def track_close(fd):
        active.pop(fd, None)
        real_close(fd)

    monkeypatch.setattr(dra.os, "open", track_open)
    monkeypatch.setattr(dra.os, "close", track_close)
    dra.stage_archives(*tree)
    assert not active
    assert "hits=54 fallback=0 resume=0" in capsys.readouterr().out
    # Three family walks, 18 six-character prefixes, fresh experiment/run pairs.
    assert [opens[i] for i in range(1, 8)] == [3, 3, 3, 3, 18, 54, 54]
    for row in rows:
        run = row["run"]
        assert (output / run / (run + ".sra")).read_bytes() == (run + ".sra").encode()

    def interrupt(folder, name):
        raise KeyboardInterrupt

    monkeypatch.setattr(dra, "archive_stat", interrupt)
    source(root)
    metadata(table, {"run": DRR, "experiment": DRX})
    with pytest.raises(KeyboardInterrupt):
        dra.stage_archives(*tree)
    assert opens[4] == 4
    assert not active


@pytest.mark.parametrize("component,error", [("DRX", PermissionError), (DRX[:6], FileNotFoundError)])
def test_unavailable_prefix_is_retried_for_the_next_run(tree, monkeypatch, capsys, component, error):
    root, table, output = tree
    second = "DRR1234568"
    source(root)
    archive = source(root, second)
    metadata(table, {"run": DRR, "experiment": DRX}, {"run": second, "experiment": DRX})
    real_open = os.open
    attempts = 0

    def transient_failure(name, *args, **kwargs):
        nonlocal attempts
        if name == component:
            attempts += 1
            if attempts == 1:
                raise error
        return real_open(name, *args, **kwargs)

    monkeypatch.setattr(dra.os, "open", transient_failure)
    dra.stage_archives(*tree)
    assert attempts == 2
    assert "hits=1 fallback=1 resume=0" in capsys.readouterr().out
    assert not (output / DRR).exists()
    assert (output / second / archive.name).read_bytes() == archive.read_bytes()


@pytest.mark.parametrize("experiment", [
    "SRX654321, RNA-seq of leaves",
    "SRX654321: RNA-seq of root/shoot tissue",
    "SRX654321: RNA-seq (12 h light/12 h dark)",
    "SRX654321: RNA-seq of line OsRR10",
    "SRX654321: RNA-seq of maize (run SRR123456)",
    "SRX654321: SRX654321, run SRR123456 (SRX654321)",
])
def test_unambiguous_experiment_title_preserves_the_exact_lookup(tree, experiment):
    root, table, output = tree
    archive = source(root, "SRR123456", "SRX654321")
    metadata(table, dict(run="SRR123456", experiment=experiment))
    dra.stage_archives(*tree)
    assert (output / "SRR123456" / archive.name).read_bytes() == archive.read_bytes()


@pytest.mark.parametrize("change", [
    {"private_file": "yes"}, {"read1_path": "/private/reads"}, {"read2_path": "local"},
    {"data_source": "GSA"}, {"gsa_selection_status": "pending_input_counts"},
    {"is_sampled": "no"}, {"is_qualified": "no"}, {"exclusion": "excluded"},
    {"run": "../" + DRR}, {"run": DRR + ".1"}, {"run": "CRR1234567"}, {"run": DRR.lower()},
    {"experiment": ""}, {"experiment": DRX.lower()}, {"experiment": DRX + "/../other"},
    {"experiment": DRX + ": ../other"}, {"experiment": DRX + ": tissue/../../other"},
    {"experiment": DRX + ": tissue/.."}, {"experiment": DRX + ": root/DRX444555"},
    {"experiment": f"{DRX}: runs {DRR} and DRR1234568"},
    {"experiment": f"{DRX}: {DRX} vs DRX7654322 (run {DRR})"},
    {"experiment": DRX + ".1"}, {"experiment": DRX + ",DRX444555"},
    {"run": "SRR123456", "experiment": "SRX654321, SRX333444"},
    {"experiment": DRX + " vs SRX111222"}, {"experiment": "SRX7654321"},
])
def test_unsuitable_rows_are_never_probed(tree, change):
    root, table, output = tree
    source(root)
    metadata(table, {"run": DRR, "experiment": DRX, **change})
    assert list(dra.public_pairs(table)) == []
    dra.stage_archives(*tree)
    assert not list(output.iterdir())


def test_sampling_and_ambiguous_runs(tree):
    root, table, output = tree
    rows = [dict(run=f"DRR10000{i}", experiment=DRX, exclusion="no", is_sampled="yes") for i in range(5)]
    for row in rows:
        source(root, row["run"])
    rows[1]["is_sampled"] = ""
    rows[2]["exclusion"] = ""
    rows[3]["private_file"] = "yes"
    metadata(table, *rows, dict(rows[4], experiment="DRX666666"))
    dra.stage_archives(*tree)
    assert [p.name for p in output.iterdir()] == ["DRR100000"]


@pytest.mark.parametrize("args,status", [(["--help"], 0), (["dra", "runs.tsv"], 2)])
def test_cli_usage_without_staging(tmp_path, args, status):
    result = subprocess.run([sys.executable, "-IBS", dra.__file__, *args], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == status, result.stderr
    usage = result.stdout if status == 0 else result.stderr
    assert "usage:" in usage.lower()
    assert "root metadata output" in " ".join(usage.split())
    assert not list(tmp_path.iterdir())


def test_cli_reuses_an_empty_directory_and_preserves_the_first_copy_on_restart(tree):
    root, table, output = tree
    archive = source(root)
    metadata(table, dict(run=DRR, experiment=DRX, data_source="sra", private_file="no", is_sampled="", exclusion=""))
    (output / DRR).mkdir()
    command = [sys.executable, dra.__file__, *tree]
    first = subprocess.run(command, capture_output=True, text=True, check=True)
    assert "hits=1 fallback=0 resume=0" in first.stdout
    copy = output / DRR / archive.name
    copy.write_bytes(b"existing archive")
    second = subprocess.run(command, capture_output=True, text=True, check=True)
    assert "hits=0 fallback=0 resume=1" in second.stdout
    assert copy.read_bytes() == b"existing archive"


@pytest.mark.parametrize("problem", [
    "missing", "empty", "directory", "fifo", "link", "parent-link", "root-link",
    "part", "incomplete", "lock", "broken-metadata", "duplicate-header",
])
def test_bad_inputs_fall_back_without_partial_files(tree, problem, tmp_path):
    root, table, output = tree
    archive = source(root)
    if problem == "missing":
        root.rename(tmp_path / "unmounted")
    elif problem == "empty":
        archive.write_bytes(b"")
    elif problem == "directory":
        archive.unlink()
        archive.mkdir()
    elif problem == "fifo":
        archive.unlink()
        os.mkfifo(archive)
    elif problem.endswith("link"):
        node = {"link": archive, "parent-link": archive.parents[2], "root-link": root}[problem]
        node.symlink_to(node.rename(tmp_path / "real"))
    elif problem == "broken-metadata":
        table.write_text(f"run\texperiment\n{DRR}\t{DRX}\n{DRR}\n")
    elif problem == "duplicate-header":
        table.write_text(f"run\texperiment\texperiment\n{DRR}\t{DRX}\t{DRX}\n")
    else:
        archive.with_suffix(".sra." + problem).touch()
    dra.stage_archives(*tree)
    assert not list(output.iterdir())


@pytest.mark.parametrize("entry", [
    DRR + ".sra", DRR + ".amalgkit.fastq.gz", "getfastq_stats.tsv", ".state",
    "dangling", "redirect-run", "redirect-output",
])
def test_never_overwrite_or_follow_resume_state(tree, entry, tmp_path):
    root, _, output = tree
    source(root)
    other = tmp_path / "other"
    other.mkdir()
    run_dir = output / DRR
    if entry == "redirect-output":
        output.rmdir()
        output.symlink_to(other)
    elif entry == "redirect-run":
        run_dir.symlink_to(other)
    else:
        run_dir.mkdir()
        if entry == "dangling":
            (run_dir / (DRR + ".sra")).symlink_to(other / "missing")
        else:
            (run_dir / entry).write_bytes(b"retained")
    before = {p: (p.lstat().st_ino, p.lstat().st_size) for p in output.rglob("*")}
    dra.stage_archives(*tree)
    assert not list(other.iterdir())
    assert {p: (p.lstat().st_ino, p.lstat().st_size) for p in output.rglob("*")} == before


@pytest.mark.parametrize("problem", ["short", "changed", "io-error", "interrupt"])
def test_copy_failure_never_publishes_a_partial_archive(tree, monkeypatch, problem):
    root, _, output = tree
    archive = source(root)

    def copy(src, dest, length):
        dest.write(src.read(2) if problem == "short" else src.read())
        assert not (output / DRR / archive.name).exists()
        if problem == "changed":
            modified = archive.stat().st_mtime_ns + 2_000_000_000
            archive.write_bytes(b"x" * archive.stat().st_size)
            os.utime(archive, ns=(modified, modified))
        if problem == "io-error":
            raise OSError("interrupted read")
        if problem == "interrupt":
            raise KeyboardInterrupt

    monkeypatch.setattr(dra.shutil, "copyfileobj", copy)
    if problem == "interrupt":
        with pytest.raises(KeyboardInterrupt):
            dra.stage_archives(*tree)
    else:
        dra.stage_archives(*tree)
    assert not list(output.iterdir())
    assert not list(output.parent.glob(".nig-sra-*.part"))


def test_large_archive_native_copy(tree, monkeypatch, capsys):
    root, _, output = tree
    archive = source(root)
    payload = bytes(range(256)) * 65536 + b"end"
    archive.write_bytes(payload)
    requests = []
    sendfile = getattr(os, "sendfile", None)

    def record(out_fd, in_fd, offset, count):
        requests.append(count)
        return sendfile(out_fd, in_fd, offset, count)

    if sendfile is not None:
        monkeypatch.setattr(dra.os, "sendfile", record)
    dra.stage_archives(*tree)
    if sys.platform == "linux" and sendfile is not None:
        assert requests and max(requests) <= dra.SENDFILE_CHUNK < len(payload)
    else:
        assert not requests
    assert "hits=1 fallback=0 resume=0" in capsys.readouterr().out
    staged = output / DRR / archive.name
    assert not staged.samefile(archive)
    assert staged.read_bytes() == archive.read_bytes() == payload


@pytest.mark.parametrize("mode", ["short", "unsupported", "partial-unsupported", "partial-zero"])
def test_sendfile_progress_and_buffered_fallback(tree, monkeypatch, capsys, mode):
    root, _, output = tree
    archive = source(root)
    payload = bytes(range(251)) * 9000 + b"end"
    archive.write_bytes(payload)
    requests, buffered = [], []
    copyfileobj = dra.shutil.copyfileobj

    def sendfile(out_fd, in_fd, offset, count):
        assert offset is None
        requests.append(count)
        if mode == "unsupported":
            raise OSError(errno.EOPNOTSUPP, "unsupported")
        if len(requests) == 1:
            count = 12345
        elif mode == "partial-unsupported":
            raise OSError(errno.EINVAL, "unsupported")
        elif mode == "partial-zero":
            return 0
        return os.write(out_fd, os.read(in_fd, count))

    def copy(src, dest, length):
        buffered.append((src.tell(), dest.tell()))
        copyfileobj(src, dest, length)

    monkeypatch.setattr(dra, "USE_SENDFILE", True)
    monkeypatch.setattr(dra.os, "sendfile", sendfile, raising=False)
    monkeypatch.setattr(dra.shutil, "copyfileobj", copy)
    dra.stage_archives(*tree)
    assert requests == ([len(payload)] if mode == "unsupported" else [len(payload), len(payload) - 12345])
    if mode == "short":
        assert not buffered
    else:
        start = 0 if mode == "unsupported" else 12345
        assert buffered == [(start, start)]
    assert "hits=1 fallback=0 resume=0" in capsys.readouterr().out
    assert (output / DRR / archive.name).read_bytes() == payload
    assert not list(output.parent.glob(".nig-sra-*.part"))


@pytest.mark.parametrize("problem", ["io-error", "interrupt", "truncated"])
def test_failed_kernel_copy_is_never_published(tree, monkeypatch, problem):
    root, _, output = tree
    archive = source(root)
    archive.write_bytes(b"x" * 1024 * 1024)

    def sendfile(out_fd, in_fd, offset, count):
        if not os.fstat(out_fd).st_size:
            return os.write(out_fd, os.read(in_fd, 10))
        if problem == "interrupt":
            raise KeyboardInterrupt
        if problem == "io-error":
            raise OSError(errno.EIO, "read failed")
        archive.write_bytes(b"short")
        return 0

    monkeypatch.setattr(dra, "USE_SENDFILE", True)
    monkeypatch.setattr(dra.os, "sendfile", sendfile, raising=False)
    if problem == "interrupt":
        with pytest.raises(KeyboardInterrupt):
            dra.stage_archives(*tree)
    else:
        dra.stage_archives(*tree)
    assert not list(output.iterdir())
    assert not list(output.parent.glob(".nig-sra-*.part"))


def test_killed_copy_cannot_enter_published_getfastq_after_restart(tree):
    root, _, output = tree
    archive = source(root)
    kill_during_copy = """
import os, signal, sys
from pathlib import Path
from workflow.support import nig_local_sra as dra

def interrupt(src, dest, length):
    dest.write(src.read(2))
    dest.flush()
    os.kill(os.getpid(), signal.SIGKILL)

dra.shutil.copyfileobj = interrupt
dra.stage_archives(*map(Path, sys.argv[1:]))
"""
    killed = subprocess.run([sys.executable, "-c", kill_during_copy, *tree], cwd=WORKFLOW.parent)
    assert killed.returncode == -signal.SIGKILL
    subprocess.run([sys.executable, dra.__file__, *tree], check=True)
    # The wrapper publishes the whole tree, including hidden files.
    published = output.rename(output.with_name("published"))
    target = published / DRR / archive.name
    assert target.read_bytes() == archive.read_bytes()
    assert set(published.rglob("*")) == {target.parent, target}


def test_low_space_and_replaced_scratch_file(tree, monkeypatch):
    root, _, output = tree
    archive = source(root)
    with monkeypatch.context() as patch:
        patch.setattr(dra.os, "fstatvfs", lambda fd: SimpleNamespace(f_bavail=0, f_frsize=4096))
        dra.stage_archives(*tree)
        assert not list(output.iterdir())

    def replace(src, dest, length):
        dest.write(src.read())
        partial, = output.parent.glob(".nig-sra-*.part")
        partial.unlink()
        partial.symlink_to(archive)

    monkeypatch.setattr(dra.shutil, "copyfileobj", replace)
    dra.stage_archives(*tree)
    assert not list(output.iterdir())
    replacement, = output.parent.glob(".nig-sra-*.part")
    assert replacement.is_symlink() and replacement.readlink() == archive


@pytest.mark.parametrize("replacement", ["regular", "symlink"])
@pytest.mark.parametrize("timing", ["source_recheck", "link"])
def test_replaced_scratch_name_cannot_publish_after_identity_check(tree, monkeypatch, capsys, replacement, timing):
    root, _, output = tree
    archive = source(root)
    target = output / DRR / archive.name
    archive_stat = dra.archive_stat
    link = os.link

    def replace_copy():
        partial, = output.parent.glob(".nig-sra-*.part")
        partial.unlink()
        if replacement == "symlink":
            partial.symlink_to(archive)
        else:
            partial.write_bytes(b"wrong archive")

    def recheck(folder, name):
        if any(output.parent.glob(".nig-sra-*.part")):
            replace_copy()
        return archive_stat(folder, name)

    def race(*args, **kwargs):
        replace_copy()
        link(*args, **kwargs)

    if timing == "source_recheck":
        monkeypatch.setattr(dra, "archive_stat", recheck)
    else:
        monkeypatch.setattr(dra.os, "link", race)
    dra.stage_archives(*tree)
    assert not os.path.lexists(target)
    assert "hits=0 fallback=1" in capsys.readouterr().out
    retained, = output.parent.glob(".nig-sra-*.part")
    if replacement == "symlink":
        assert retained.readlink() == archive
    else:
        assert retained.read_bytes() == b"wrong archive"


def test_late_competing_file_wins(tree, monkeypatch):
    root, _, output = tree
    archive = source(root)
    target = output / DRR / archive.name
    link = os.link

    def race(*args, **kwargs):
        target.write_bytes(b"other writer")
        link(*args, **kwargs)

    monkeypatch.setattr(dra.os, "link", race)
    dra.stage_archives(*tree)
    assert target.read_bytes() == b"other writer"
    assert list(output.rglob("*")) == [target.parent, target]
    assert not list(output.parent.glob(".nig-sra-*.part"))


BOTH_MOUNTS = ("shared_data", "resources")


@pytest.mark.parametrize("host,setting,mounts,selected", [
    ("a123", "", BOTH_MOUNTS, "shared_data"),
    ("a123", "", ("shared_data",), "shared_data"),
    ("a123", "unsafe-shared", BOTH_MOUNTS, "resources"),
    ("a123", "", ("resources",), "resources"),
    ("a123", "", (), None),
    ("a123", "opt-out", BOTH_MOUNTS, None),
    ("audrey1", "", BOTH_MOUNTS, None),
    ("a123", "fastq", BOTH_MOUNTS, None),
    ("a123", "process", BOTH_MOUNTS, None),
    ("a123", "conflict", BOTH_MOUNTS, None),
])
def test_host_binding_after_runtime_reset(tmp_path, host, setting, mounts, selected):
    for mount in mounts:
        path = tmp_path / mount / "dra"
        if mount == "shared_data" and setting == "unsafe-shared":
            path.parent.mkdir()
            path.symlink_to(tmp_path / "resources/dra")
        else:
            path.mkdir(parents=True)
    if "resources" in mounts:
        source(tmp_path / "resources/dra")
    script = (WORKFLOW / "gg_transcriptome_generation_entrypoint.sh").read_text()
    start = script.index("if ! gg_entrypoint_prepare_container_runtime 0; then")
    end = script.index("gg_entrypoint_activate_container_runtime", start)
    block = script[start:end].replace("/usr/local/", '"$mount_root"/')
    default = next(line for line in script.splitlines() if line.startswith("amalgkit_nig_local_sra="))
    shell = default + r'''
source "$1/support/gg_util.sh"
mount_root=$2
hostname() { echo "$test_host"; }
test_host=$3
setting=$4
unset SGE_ROOT GG_SITE_PROFILE GG_TRANSCRIPTOME_AMALGKIT_NIG_LOCAL_SRA
case "$4" in
  opt-out) GG_TRANSCRIPTOME_AMALGKIT_NIG_LOCAL_SRA=0 ;;
  fastq) GG_TRANSCRIPTOME_AMALGKIT_READ_SOURCE_FORMAT=fastq ;;
  process) GG_TRANSCRIPTOME_AMALGKIT_USE_PREFETCHED_READS=1 ;;
esac
gg_apply_registered_env_overrides gg_transcriptome_generation_entrypoint.sh
gg_scheduler_runtime_prelude() { :; }
gg_normalize_scheduler_env() { :; }
set_singularity_command() {
  singularity_command=(apptainer exec)
  if [[ $setting == conflict ]]; then gg_add_container_bind_mount "/other:/gg_nig_dra"; fi
}
run_amalgkit_getfastq=1
gg_nig_dra_root=/inherited
''' + block + r'''
printf '%s\n' "bind=${GG_CONTAINER_BIND_MOUNTS:-}" "apptainer=$APPTAINERENV_gg_nig_dra_root" \
  "singularity=$SINGULARITYENV_gg_nig_dra_root"
'''
    result = subprocess.run(["bash", "-c", shell, "_", WORKFLOW, tmp_path, host, setting],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    path = "/gg_nig_dra" if selected else ""
    bind = f"{tmp_path}/{selected}/dra:{path}:ro" if selected else ""
    if setting == "conflict":
        bind = "/other:/gg_nig_dra"
    assert result.stdout.splitlines()[-3:] == [f"bind={bind}", f"apptainer={path}", f"singularity={path}"]
