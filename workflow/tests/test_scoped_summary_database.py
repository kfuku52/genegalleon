import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from scoped_summary_database import resume_database  # noqa: E402


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.mark.parametrize("previous", ["root", "a" * 32])
def test_scoped_resume_requires_audit_and_unchanged_database(tmp_path, previous):
    selection = tmp_path / "selection.txt"
    selection.write_text("OG0001\nOG0002\n")
    catalog = tmp_path / "output/orthofinder/Curated/Orthogroups.GeneCount.selected.tsv"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("Orthogroup\nOG0001\nOG0002\n")
    attempt = "b" * 32
    root = tmp_path / "output/gene_summary/scoped_orthogroups" / sha(selection)
    if previous != "root":
        root /= f"attempt-{previous}"
    (root / "artifact_provenance").mkdir(parents=True)
    db = root / "gg_orthogroup.db"
    db.write_bytes(b"database")
    report = root / "orthogroup_artifact_provenance_audit.tsv"
    report.write_text("report")
    audit = report.with_suffix(".tsv.result.json")
    audit.write_text(json.dumps(dict(schema="genegalleon-audit-result-v1", exit_code=0, checked=4,
                                     report_sha256=sha(report), status_counts={"current": 4})))
    manifest = root / "artifact_provenance/orthogroup.gene_family_database.json"
    manifest.write_text(json.dumps({
        "schema_version": 1, "step": "gene_family_database", "family_id": "orthogroup",
        "parameters": {"family_scope": "selected_orthogroups_v1", "orthogroup_selection_sha256": sha(selection)},
        "inputs": [{"label": "family_catalog", "scope": "workspace",
                    "path": catalog.relative_to(tmp_path).as_posix(), "sha256": sha(catalog)}],
        "outputs": [{"label": "database", "scope": "workspace", "artifact_type": "file",
                     "path": db.relative_to(tmp_path).as_posix(), "sha256": sha(db), "size_bytes": 8}],
    }))
    from scoped_summary_progress import database_source

    source = f"{previous}:{sha(audit)}:{sha(manifest)}"
    assert database_source(root, previous) == source
    assert resume_database(tmp_path, selection, attempt, source) == db
    with pytest.raises(ValueError, match="distinct"):
        resume_database(tmp_path, selection, previous, source)
    assert resume_database(tmp_path, selection, "" if previous == "root" else previous, source, resume_hgt=True) == db
    db.write_bytes(b"databaze")
    with pytest.raises(ValueError, match="differs from its provenance"):
        resume_database(tmp_path, selection, attempt, source)


def test_progress_uses_checkpoint_without_reading_family_store(tmp_path, monkeypatch):
    import scoped_summary_progress as progress

    scope = "a" * 64
    directory = tmp_path / scope / ("attempt-" + "b" * 32)
    directory.mkdir(parents=True)
    source = ":".join(("root", "c" * 64, "d" * 64))
    monkeypatch.setenv("GG_SCOPED_SUMMARY_RUN_ID", "e" * 32)
    progress.publish(directory, "building_database", None, None, 0, start=True)
    assert progress.read_progress(directory)["resume_from"] == "database"
    progress.publish(directory, "database_ready", source, None, 0)
    assert progress.read_progress(directory)["resume_from"] == "hgt_tables"
    progress.publish(directory, "rendering", source, 12, 5)
    record = progress.read_progress(directory)
    assert (record["resume_from"], record["plots_done"], record["plots_total"]) == ("hgt_plots", 5, 12)
    with pytest.raises(ValueError, match="render progress"):
        progress.publish(directory, "complete", source, 12, 5)
    progress.publish(directory, "complete", source, 12, 12)
    assert progress.read_progress(directory)["resume_from"] == "finished"
    monkeypatch.setenv("GG_SCOPED_SUMMARY_RUN_ID", "d" * 32)
    progress.publish(directory, "database_ready", source, None, 0, start=True)
    monkeypatch.setenv("GG_SCOPED_SUMMARY_RUN_ID", "e" * 32)
    progress.publish(directory, "complete", source, 12, 12)
    assert progress.read_progress(directory)["phase"] == "database_ready"
    directory.rename(new_path := directory.parent / ("attempt-" + "f" * 32))
    with pytest.raises(ValueError, match="another selection or attempt"):
        progress.read_progress(new_path)


@pytest.mark.parametrize("scoped", [True, False])
def test_render_resume_verifies_published_tables_without_enumerating_family_store(tmp_path, monkeypatch, scoped):
    import artifact_provenance as provenance
    import scoped_summary_progress as progress

    store = tmp_path / "families"
    family = "OG0001"
    for subdir in ("generax_xml", "stat_branch", "tree_plot"):
        (store / subdir).mkdir(parents=True)
        (store / subdir / f"{family}.test").write_text(subdir)
    selection = tmp_path / "selection"
    selection.write_text(family + "\n")
    infile = tmp_path / "branch.tsv"
    outfile = tmp_path / "events.tsv"
    infile.write_text("candidate\n")
    outfile.write_text("event\n")
    manifest = tmp_path / "context.json"
    args = ["--workspace-root", str(tmp_path), "--logical-root", str(tmp_path / "global"),
            "--manifest", str(manifest), "--family-id", "all_gene_families", "--step", "hgt_transfer_context",
            "--input", f"branch_candidates={infile}", "--output", f"transfer_events={outfile}",
            "--input-gene-family-store", f"reconciliations={store}", "--orthogroup-store-selection", str(selection)]
    if scoped:
        args += ["--parameter", "hgt_context_inputs=v1"]
    assert provenance.dispatch(["record", *args]) == 0
    token = sha(manifest)
    payload = json.loads(manifest.read_bytes())
    saved_store = provenance.entries_by_label(payload, "inputs")["reconciliations"]
    assert saved_store["member_count"] == (2 if scoped else 3)
    monkeypatch.setattr(provenance, "gene_family_store_digest",
                        lambda *_args, **_kw: pytest.fail("render resume scanned the family store"))
    progress.verify_context(token, args)
    selection.write_text("OG0002\n")
    with pytest.raises(ValueError, match="selection"):
        progress.verify_context(token, args)
    selection.write_text(family + "\n")
    outfile.write_text("modified\n")
    with pytest.raises(ValueError, match="tables or their declared inputs"):
        progress.verify_context(token, args)
    manifest.write_text("{}")
    with pytest.raises(ValueError, match="manifest changed"):
        progress.verify_context(token, args)


def test_historical_statistics_paths_match_native_database_inputs(tmp_path):
    import artifact_provenance as provenance
    from database_input_scope import DatabaseInputScope
    from gene_family_database_pipeline import CatalogStore

    root = tmp_path / "families"
    branch = root / "stat.branch/OG0001.stat.branch.tsv"
    branch.parent.mkdir(parents=True)
    branch.write_text("branch_id\tnode_name\n1\tA\n")
    manifest = root / "artifact_provenance/OG0001.summary_statistics.json"
    assert provenance.dispatch(["record", "--workspace-root", str(tmp_path), "--logical-root", str(root),
        "--manifest", str(manifest), "--family-id", "OG0001", "--step", "summary_statistics",
        "--output", f"branch={branch}"]) == 0
    scope = DatabaseInputScope("statistics-v1")
    payload = scope.producer_contract(provenance.load_manifest(manifest))
    store = CatalogStore(root, {"OG0001"})
    with store.read_snapshot(), provenance.digest_observation() as memo:
        required = scope.required_outputs(store, memo, provenance.scoped_digest_reader)
        assert required["OG0001", "summary_statistics"] == {scope.logical_output(payload["outputs"][0])}
        assert provenance.audit_manifest(payload, store, root, tmp_path, memo)[0] == "current"


def test_resume_candidate_binds_job_selection_and_changed_inputs(tmp_path, monkeypatch, capsys):
    import scoped_summary_progress as progress
    import workflow_api

    directory = tmp_path / ("a" * 64)
    directory.mkdir()
    source = ":".join(("root", "b" * 64, "c" * 64))
    monkeypatch.setenv("GG_SCOPED_SUMMARY_RUN_ID", "d" * 32)
    monkeypatch.setenv("GG_JOB_ID", "17")
    progress.publish(directory, "database_ready", source, None, 0, start=True)
    def status(*argv, expected_code=0):
        assert workflow_api.main(["scoped-summary-status", "--directory", str(directory), *argv]) == expected_code
        return json.loads(capsys.readouterr().out)
    result = status("--job-id", "17", "--selection-sha256", directory.name, "--attempt", "root")
    assert result["execution_authorized"] is False
    assert result["resume_candidate"] == dict(stage="hgt_tables", output="new_attempt",
                                             database_source=source, resume_hgt_attempt=None)
    for flag in ("--job-id", "--selection-sha256", "--attempt"):
        assert "different" in status(flag, "other", expected_code=2)["detail"]
    manifest = directory / "hgt/artifact_provenance/hgt_transfer_context.json"
    manifest.parent.mkdir(parents=True)
    manifest.write_text("{}")
    progress.publish(directory, "tables_ready", source, None, 0)
    assert status()["resume_candidate"]["resume_hgt_attempt"] == "root"
    progress.publish(directory, "complete", source, 1, 1)
    assert status()["resume_candidate"]["stage"] == "finished"
    for stage, output, database in (("database", "new_attempt", None), ("hgt_tables", "new_attempt", source),
                                    ("hgt_plots", "same_attempt", source)):
        plan = status("--changed-inputs", stage)["resume_candidate"]
        assert (plan["stage"], plan["output"], plan["database_source"]) == (stage, output, database)


def test_summary_core_builds_database_with_no_family_pdf(tmp_path):
    import os
    import shutil
    import subprocess

    import artifact_provenance as provenance
    import scoped_summary_progress as progress

    if not shutil.which("seqkit"):
        pytest.skip("GeneGalleon runtime required")
    support = Path(provenance.__file__).parent
    root = tmp_path / "output/orthogroup"
    tree = root / "stat_tree/OG0001_stat.tree.tsv"
    branch = root / "stat_branch/OG0001_stat.branch.tsv"
    for path, body in ((tree, "num_branch\tnum_spe\tnum_dup\tnum_sp\n1\t2\t0\t1\n"),
                       (branch, "branch_id\tnode_name\tnum_sp\tso_event\n0\tg1\t1\tL\n")):
        path.parent.mkdir(parents=True)
        path.write_text(body)
    assert provenance.dispatch(["record", "--workspace-root", str(tmp_path), "--logical-root", str(root),
                                "--manifest", str(root / "artifact_provenance/OG0001.summary_statistics.json"),
                                "--family-id", "OG0001", "--step", "summary_statistics",
                                "--output", f"tree={tree}", "--output", f"branch={branch}"]) == 0
    selection = tmp_path / "selection.txt"
    selection.write_text("OG0001\n")
    catalog = tmp_path / "output/orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.selected.tsv"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("Orthogroup\tsp\nOG0001\t2\n")
    env = dict(os.environ, gg_support_dir=str(support), gg_workspace_dir=str(tmp_path),
               gene_family_source="orthogroup", run_gene_family_database_build="1",
               run_family_completion_summary="0", run_presence_absence_summary="0", run_species_taxonomy="0",
               run_hgt_trait_focus="0", orthogroup_summary_selection=str(selection), GG_TASK_CPUS="1",
               GG_MEM_TOTAL_GB="8", GG_MEM_TOOL_GB="7", GG_JOB_ID="77")
    # Exercise the core with the test interpreter and its installed dependencies.
    # Runner-owned Conda base activation would replace this interpreter.
    bash_env = tmp_path / "bash_env"
    bash_env.write_text('conda() { [[ "$*" == "activate base" || "$*" == "deactivate" ]]; }\n')
    env["BASH_ENV"] = str(bash_env)
    env["PATH"] = os.pathsep.join((str(Path(sys.executable).parent), env["PATH"]))
    result = subprocess.run(["bash", str(support.parent / "core/gg_gene_summary_core.sh")],
                            env=env, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-3000:]
    out = tmp_path / "output/gene_summary/scoped_orthogroups" / sha(selection)
    record = progress.read_progress(out)
    assert (record["phase"], record["job_id"], record["attempt"]) == ("complete", "77", "root")
    assert resume_database(tmp_path, selection, "a" * 32, record["database_source"]) == out / "gg_orthogroup.db"
