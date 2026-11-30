import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from scoped_summary_database import resume_database  # noqa: E402


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_scoped_resume_requires_audit_and_unchanged_database(tmp_path):
    selection = tmp_path / "selection.txt"
    selection.write_text("OG0001\nOG0002\n")
    catalog = tmp_path / "output/orthofinder/Curated/Orthogroups.GeneCount.selected.tsv"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("Orthogroup\nOG0001\nOG0002\n")
    previous, attempt = "a" * 32, "b" * 32
    root = tmp_path / "output/gene_summary/scoped_orthogroups" / sha(selection) / f"attempt-{previous}"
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
    source = f"{previous}:{sha(audit)}:{sha(manifest)}"
    assert resume_database(tmp_path, selection, attempt, source) == db
    with pytest.raises(ValueError, match="distinct"):
        resume_database(tmp_path, selection, previous, source)
    db.write_bytes(b"databaze")
    with pytest.raises(ValueError, match="differs from its provenance"):
        resume_database(tmp_path, selection, attempt, source)
