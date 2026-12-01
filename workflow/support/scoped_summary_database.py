"""Resolve the DB from a completed audit of the same scoped family selection."""

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

from gene_family_output_store import read_orthogroup_selection
from workflow_observation import read_regular_bytes


def fingerprint(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def digest(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular scoped-summary artifact: {path}")
    before = fingerprint(path)
    with path.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if fingerprint(path) != before:
        raise ValueError(f"Scoped-summary artifact changed during verification: {path}")
    return sha, before[2]


def verified_json(path, sha):
    body = read_regular_bytes(path, 1024 * 1024)
    if hashlib.sha256(body).hexdigest() != sha:
        raise ValueError(f"Scoped-summary receipt changed: {path}")
    return json.loads(body)


def resume_database(workspace, selection, current_attempt, source, *, resume_hgt=False):
    if not re.fullmatch(r"(?:root|[a-f0-9]{32}):[a-f0-9]{64}:[a-f0-9]{64}", source):
        raise ValueError("Database source must bind an earlier attempt, audit result and DB manifest")
    previous, audit_sha, manifest_sha = source.split(":")
    if resume_hgt and not current_attempt:
        current_attempt = "root"
    if not (re.fullmatch(r"[a-f0-9]{32}", current_attempt) or resume_hgt and current_attempt == "root") or (
            previous == current_attempt and not resume_hgt):
        raise ValueError("Database reuse requires a distinct scoped-summary attempt")
    selection_sha, _ = digest(selection)
    families = read_orthogroup_selection(selection)
    if digest(selection)[0] != selection_sha:
        raise ValueError("Scoped summary selection changed")
    parts = ("output", "gene_summary", "scoped_orthogroups", selection_sha)
    if previous != "root":
        parts += (f"attempt-{previous}",)
    directory = workspace
    for part in parts:
        directory = directory / part
        if directory.is_symlink() or not directory.is_dir():
            raise ValueError(f"Invalid previous scoped-summary directory: {directory}")

    report = directory / "orthogroup_artifact_provenance_audit.tsv"
    audit = verified_json(report.with_suffix(".tsv.result.json"), audit_sha)
    checked = audit.get("checked")
    if (audit.get("schema") != "genegalleon-audit-result-v1" or audit.get("exit_code") != 0
            or type(checked) is not int or checked < 2 * len(families)
            or audit.get("status_counts") != {"current": checked}
            or digest(report)[0] != audit.get("report_sha256")):
        raise ValueError("Previous scoped summary has no complete successful artifact audit")

    provenance = directory / "artifact_provenance"
    if provenance.is_symlink() or not provenance.is_dir():
        raise ValueError("Invalid scoped database provenance directory")
    manifest = verified_json(provenance / "orthogroup.gene_family_database.json", manifest_sha)
    parameters = manifest.get("parameters", {})
    if (manifest.get("schema_version") != 1 or manifest.get("step") != "gene_family_database"
            or manifest.get("family_id") != "orthogroup"
            or parameters.get("family_scope") != "selected_orthogroups_v1"
            or parameters.get("orthogroup_selection_sha256") != selection_sha):
        raise ValueError("Previous database used a different family scope")
    catalog = next((item for item in manifest.get("inputs", []) if item.get("label") == "family_catalog"), {})
    relative = Path(catalog.get("path", ""))
    if (catalog.get("scope") != "workspace" or relative.parts[:2] != ("output", "orthofinder")
            or ".." in relative.parts or relative.name != "Orthogroups.GeneCount.selected.tsv"
            or digest(workspace / relative)[0] != catalog.get("sha256")):
        raise ValueError("Previous scoped database catalog changed")
    database = directory / "gg_orthogroup.db"
    body_sha, size = digest(database)
    if manifest.get("outputs") != [{
        "label": "database", "path": database.relative_to(workspace).as_posix(),
        "scope": "workspace", "artifact_type": "file", "sha256": body_sha, "size_bytes": size,
    }]:
        raise ValueError("Previous scoped database differs from its provenance")
    return database


def existing_audit_scope(manifest):
    from metadata_store import read_bytes

    raw = read_bytes(manifest)
    if raw is None:
        return "database"
    payload = json.loads(raw)
    return "database" if "database_input_profile" in payload["parameters"] else "full"


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--audit-scope":
        print(existing_audit_scope(Path(sys.argv[2])))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume-hgt", action="store_true")
    parser.add_argument("workspace", type=Path)
    parser.add_argument("selection", type=Path)
    parser.add_argument("attempt")
    parser.add_argument("source")
    args = parser.parse_args()
    print(resume_database(args.workspace, args.selection, args.attempt, args.source, resume_hgt=args.resume_hgt))


if __name__ == "__main__":
    main()
