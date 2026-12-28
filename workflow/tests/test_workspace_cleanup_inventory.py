import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[1] / "support/workspace_cleanup_inventory.py"
spec = importlib.util.spec_from_file_location("cleanup_inventory", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def run_inventory_cli(cwd, workspace, legacy):
    command = [sys.executable, SCRIPT, "--workspace", workspace]
    if legacy:
        command.append("--legacy-output-root")
    return subprocess.run(command, cwd=cwd, capture_output=True, text=True)


@pytest.mark.parametrize("legacy", [False, True])
@pytest.mark.parametrize("workspace", ["", "file", "missing", "loop"])
def test_cli_rejects_invalid_workspace(tmp_path, workspace, legacy):
    (tmp_path / "file").touch()
    (tmp_path / "loop").symlink_to("loop")
    result = run_inventory_cli(tmp_path, workspace, legacy)
    assert result.returncode == 2
    assert result.stdout == ""
    assert "Traceback" not in result.stderr
    assert any("error:" in line and "--workspace" in line for line in result.stderr.splitlines())


@pytest.mark.parametrize("legacy", [False, True])
def test_cli_accepts_explicit_current_directory_when_empty(tmp_path, legacy):
    result = run_inventory_cli(tmp_path, ".", legacy)
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout)
    assert report["workspace"] == str(tmp_path.resolve())
    assert report["records"] == report["errors"] == []


@pytest.mark.parametrize("legacy", [False, True])
def test_cli_resolves_selected_root_link(tmp_path, legacy):
    workspace = tmp_path / "workspace"
    output = workspace if legacy else workspace / "output"
    scratch = output / "species_tree/tmp"
    scratch.mkdir(parents=True)
    (tmp_path / "alias").symlink_to(workspace, target_is_directory=True)
    result = run_inventory_cli(tmp_path, "alias", legacy)
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout)
    assert report["workspace"] == str(workspace.resolve())
    assert [row["path"] for row in report["records"]] == [str(scratch.resolve())]
    assert report["errors"] == []


def test_inventory_distinguishes_scratch_from_durable_state_and_keeps_every_byte(tmp_path):
    files = {
        "output/genome_evolution/omark/Species_a/Species_a.query.fa": b">a\nMP\n",
        "output/genome_evolution/omark/Species_a/Species_a.sum": b"complete\n",
        "downloads/tmp/species_genetic_code.resolved.tsv": b"code\n",
        "output/species_tree/tmp/failed/input.fa": b"scratch\n",
        "output/query2family/tmp/1_AHA/failed.txt": b"failed\n",
        "output/input_generation/tmp/task_plan.json": b"immutable plan\n",
        "output/input_generation/tmp/task_plan.json.completed/1.json": b"receipt\n",
        "output/species_tree/mcmctree_main/runs/chain-01/mcmc.txt": b"draws\n",
        "downloads/example/x.gz.corrupt.20261001123456.42": b"bad\n",
        "downloads/example/x.gz.part": b"resumable\n",
        "downloads/example/.archive_cache/a.zip": b"cached\n",
        "output/orthofinder/core/Orthogroups/Orthogroups.tsv": b"scientific result\n",
    }
    for relative, data in files.items():
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in tmp_path.rglob("*") if p.is_file()}
    report = module.inventory(tmp_path)
    records = {row["path"]: row for row in report["records"]}
    assert report["read_only"]
    assert len(records) == 7
    assert records[str(tmp_path / "output/species_tree/tmp")]["files"] == 1
    assert records[str(tmp_path / "output/orthofinder/core")]["policy"] == "retain_unless_explicitly_retired"
    assert all("task_plan" not in path and "mcmctree_main" not in path and not path.endswith(".part")
               for path in records)
    assert all((p.read_bytes(), p.stat().st_mtime_ns) == value for p, value in before.items())


def test_inventory_never_follows_symlinked_scratch(tmp_path):
    workspace, foreign = tmp_path / "workspace", tmp_path / "foreign"
    foreign.mkdir()
    (foreign / "large.fa").write_bytes(b"external data\n")
    root = workspace / "output/species_tree"
    root.mkdir(parents=True)
    (root / "tmp").symlink_to(foreign, target_is_directory=True)
    record = module.inventory(workspace)["records"][0]
    assert record["files"] == 0
    assert record["symlinks"] == 1
    assert record["identity"]["uid"] == os.getuid()
    assert (foreign / "large.fa").read_bytes() == b"external data\n"


def test_inventory_keeps_entry_errors_in_the_record(tmp_path, monkeypatch):
    scratch = tmp_path / "output/species_tree/tmp"
    blocked = scratch / "blocked"
    blocked.mkdir(parents=True)
    (scratch / "readable").touch()
    original = os.scandir

    def scandir(path):
        if path == blocked:
            raise PermissionError("access denied")
        return original(path)

    monkeypatch.setattr(os, "scandir", scandir)
    report = module.inventory(str(tmp_path))
    assert report["errors"] == []
    record, = report["records"]
    assert record["files"] == 1
    assert record["errors"] == [{"path": str(blocked), "error": "access denied"}]


def test_legacy_output_layout(tmp_path):
    scratch = tmp_path / "gfe_data/species_tree/tmp/job"
    scratch.mkdir(parents=True)
    (scratch / "keep").write_bytes(b"failed\n")
    report = module.inventory(tmp_path / "gfe_data", legacy=True)
    assert report["records"][0]["files"] == 1


def test_inventory_does_not_probe_below_linked_output(tmp_path, monkeypatch):
    workspace, foreign = tmp_path / "workspace", tmp_path / "foreign"
    workspace.mkdir()
    (foreign / "input_generation/tmp/input_download_cache").mkdir(parents=True)
    output = workspace / "output"
    output.symlink_to(foreign, target_is_directory=True)

    def guard(probe):
        def checked(path, *args, **kwargs):
            if isinstance(path, (str, os.PathLike)):
                assert output not in Path(path).parents, f"probed through linked output: {path}"
            return probe(path, *args, **kwargs)

        return checked

    # Path.is_symlink uses different stat implementations across Python versions.
    monkeypatch.setattr(Path, "is_symlink", guard(Path.is_symlink))
    monkeypatch.setattr(os, "stat", guard(os.stat))
    monkeypatch.setattr(os, "lstat", guard(os.lstat))
    monkeypatch.setattr(os, "scandir", guard(os.scandir))
    report = module.inventory(workspace)
    assert report["records"] == []
    assert {row["path"] for row in report["errors"] if row["error"] == "symlinked parent: not traversed"} == {
        str(output / relative) for relative in (
            "species_tree/tmp", "tmp", "transcriptome_assembly/tmp", "query2family/tmp",
            "orthogroup/tmp", "orthofinder/core", "input_generation/tmp/input_download_cache",
        )
    }


def test_inventory_does_not_list_scratch_through_symlinked_parent(tmp_path, monkeypatch):
    workspace, foreign = tmp_path / "workspace", tmp_path / "foreign"
    (foreign / "tmp/1_task").mkdir(parents=True)
    (foreign / "tmp/1_task/input.fa").write_bytes(b"external data\n")
    (workspace / "output").mkdir(parents=True)
    alias = workspace / "output/orthogroup"
    alias.symlink_to(foreign, target_is_directory=True)
    original = Path.iterdir

    def guarded_iterdir(path):
        assert not path.is_relative_to(alias), "traversed a symlinked parent"
        return original(path)

    monkeypatch.setattr(Path, "iterdir", guarded_iterdir)
    report = module.inventory(workspace)
    assert not report["records"]
    assert any(row["error"] == "symlinked parent: not traversed" for row in report["errors"])
    assert (foreign / "tmp/1_task/input.fa").read_bytes() == b"external data\n"
