"""Bounded publication and progress records for scoped database and HGT attempts."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

from metadata_store import read_bytes
from shared_namespace_lock import namespace_lock
from workflow_observation import atomic_json, read_regular_bytes, read_regular_json

SCHEMA = "genegalleon-scoped-summary-progress-v1"
FILENAME = "scoped_summary_progress.json"
ATTEMPT = r"(?:root|[0-9a-f]{32})"
SHA = r"[0-9a-f]{64}"
SOURCE = f"{ATTEMPT}:{SHA}:{SHA}"
NEXT = {"building_database": "database", "database_ready": "hgt_tables", "tables_ready": "hgt_plots",
        "rendering": "hgt_plots", "complete": "finished"}


def read_progress(directory):
    record = read_regular_json(directory / FILENAME, 8192)
    validate(record)
    scope = directory if record["attempt"] == "root" else directory.parent
    if scope.name != record["selection_sha256"] or (
            directory != scope and directory.name != "attempt-" + record["attempt"]):
        raise ValueError("Summary progress belongs to another selection or attempt")
    return record


def resume_candidate(record, *, job_id=None, selection=None, attempt=None, changed_inputs=None):
    """Select the earliest required stage. Scheduling and ownership stay with the caller."""
    for key, expected in (("job_id", job_id), ("selection_sha256", selection), ("attempt", attempt)):
        if expected is not None and expected != record[key]:
            raise ValueError(f"Scoped summary checkpoint has a different {key}")
    stages = ("database", "hgt_tables", "hgt_plots", "finished")
    stage = record["resume_from"]
    if changed_inputs:
        stage = stages[min(stages.index(stage), stages.index(changed_inputs))]
    if stage == "hgt_plots" and not record["context_manifest_sha256"]:
        stage = "hgt_tables"
    return {
        "stage": stage,
        "output": {"database": "new_attempt", "hgt_tables": "new_attempt",
                   "hgt_plots": "same_attempt", "finished": None}[stage],
        "database_source": record["database_source"] if stage in ("hgt_tables", "hgt_plots") else None,
        "resume_hgt_attempt": record["attempt"] if stage == "hgt_plots" else None,
    }


def validate(record):
    phase = record["phase"]
    if (record["schema"] != SCHEMA or phase not in NEXT or record["resume_from"] != NEXT[phase]
            or not re.fullmatch(SHA, record["selection_sha256"]) or not re.fullmatch(ATTEMPT, record["attempt"])):
        raise ValueError("Invalid scoped summary progress")
    source = record["database_source"]
    if phase == "building_database" and source is not None:
        raise ValueError("An unpublished database cannot supply a resume source")
    if phase != "building_database" and (not isinstance(source, str) or not re.fullmatch(SOURCE, source)):
        raise ValueError("Invalid scoped summary database source")
    token = record["context_manifest_sha256"]
    milestones = record["milestones_ns"]
    if (not isinstance(record["invocation"], str) or not re.fullmatch(r"[0-9a-f]{32}", record["invocation"])
            or token is not None and (not isinstance(token, str) or not re.fullmatch(SHA, token))
            or type(record["updated_at_ns"]) is not int or record["updated_at_ns"] <= 0
            or record["job_id"] is not None and (not isinstance(record["job_id"], str)
                                                  or not 1 <= len(record["job_id"]) <= 128)
            or not isinstance(milestones, dict) or "started" not in milestones or phase not in milestones
            or any(k not in {"started", *NEXT} or type(v) is not int or not 0 < v <= record["updated_at_ns"]
                   for k, v in milestones.items())):
        raise ValueError("Invalid scoped summary checkpoint metadata")
    total, done = record["plots_total"], record["plots_done"]
    if type(done) is not int or done < 0 or (total is None and done) or (
            total is not None and (type(total) is not int or total < done)):
        raise ValueError("Invalid scoped summary plot counts")
    if (phase == "rendering" and total is None) or (phase == "complete" and total is not None and done != total):
        raise ValueError("Inconsistent scoped summary render progress")


def database_source(directory, attempt):
    report = directory / "orthogroup_artifact_provenance_audit.tsv.result.json"
    manifest = directory / "artifact_provenance/orthogroup.gene_family_database.json"
    def receipt_sha(path):
        body = read_regular_bytes(path, 1024 * 1024)
        return hashlib.sha256(body).hexdigest()
    return ":".join((attempt, receipt_sha(report), receipt_sha(manifest)))


def retained_context(directory, source):
    try:
        record = read_progress(directory)
    except FileNotFoundError:
        return ""
    if record["phase"] == "building_database":
        return ""
    if record["database_source"] != source:
        raise ValueError("HGT checkpoint has a different database source")
    return record.get("context_manifest_sha256") or ""


def verify_context(expected_sha, arguments):
    """Reopen completed transfer tables from the explicitly selected DB snapshot."""
    import artifact_provenance as provenance

    args = provenance.build_parser().parse_args(["record", *arguments])
    stores = provenance.parse_unique_pairs(args.input_gene_family_store, "--input-gene-family-store")
    if (args.step != "hgt_transfer_context" or args.family_id != "all_gene_families" or len(stores) != 1
            or stores[0][0] != "reconciliations" or args.orthogroup_store_selection is None):
        raise ValueError("Frozen HGT context requires the selected reconciliation store")
    raw = read_bytes(args.manifest)
    if raw is None or hashlib.sha256(raw).hexdigest() != expected_sha:
        raise ValueError("Published HGT context manifest changed")
    previous = provenance.contract_comparison_payload(json.loads(raw))
    saved = provenance.entries_by_label(previous, "inputs")["reconciliations"]
    reference = provenance.path_reference(Path(stores[0][1]), args.logical_root, args.workspace_root)
    selection = provenance.describe_orthogroup_selection(args.orthogroup_store_selection, args.logical_root,
                                                         args.workspace_root)
    if (saved.get("artifact_type") != "gene_family_store" or saved.get("orthogroup_selection") != selection
            or any(saved.get(k) != v for k, v in reference.items())):
        raise ValueError("Published HGT context has a different store or selection")
    # The explicitly resumed historical store is identified by the sealed manifest.
    # Recheck every other declared input, parameter and table against today's request.
    previous["inputs"] = [e for e in previous["inputs"] if e["label"] != "reconciliations"]
    args.input_gene_family_store = []
    args.orthogroup_store_selection = None
    parameters = provenance.normalized_parameters(args.parameter)
    args.parameter = [p for p in args.parameter if not p.startswith("hgt_context_inputs=")]
    current = provenance.contract_comparison_payload(provenance.build_contract(args, False))
    current["parameters"] = parameters
    if previous != current:
        raise ValueError("Published HGT transfer tables or their declared inputs changed")


def publish(directory, phase, source, total, done, *, start=False, retained=None):
    attempt = directory.name.removeprefix("attempt-") if directory.name.startswith("attempt-") else "root"
    selection = directory.name if attempt == "root" else directory.parent.name
    now = time.time_ns()
    run = os.environ.get("GG_SCOPED_SUMMARY_RUN_ID")
    if not run or not re.fullmatch(r"[0-9a-f]{32}", run):
        raise ValueError("Missing scoped invocation identity")
    record = dict(schema=SCHEMA, phase=phase, resume_from=NEXT[phase], selection_sha256=selection,
                  attempt=attempt, database_source=source, plots_total=total, plots_done=done,
                  job_id=os.environ.get("GG_JOB_ID") or None, invocation=run, updated_at_ns=now)
    with namespace_lock(directory / ".scoped-summary-progress.lock", exclusive=True):
        milestones = {"started": now}
        if not start:
            previous = read_progress(directory)
            if previous["invocation"] != run:
                return  # A newer invocation owns the visible progress record.
            milestones = previous["milestones_ns"]
            retained = previous.get("context_manifest_sha256")
        if phase == "tables_ready":
            manifest = directory / "hgt/artifact_provenance/hgt_transfer_context.json"
            body = read_bytes(manifest)
            if body is None:
                raise ValueError("Missing published HGT transfer context")
            retained = hashlib.sha256(body).hexdigest()
        record["context_manifest_sha256"] = retained
        milestones.setdefault(phase, now)
        record["milestones_ns"] = milestones
        validate(record)
        atomic_json(directory / FILENAME, record)


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "plot-members":
        from gene_family_output_store import GeneFamilyOutputStore, read_only_observation

        store = GeneFamilyOutputStore(Path(sys.argv[2]), family_filter=sys.argv[3])
        labels = []
        with read_only_observation(), store.read_snapshot():
            for spec in sys.argv[4:]:
                label, subdir, name, _ = spec.split("|", 3)
                if store.source_artifact(subdir, name) is not None:
                    labels.append(label)
        print(" ".join(labels))
        return
    if len(sys.argv) >= 3 and sys.argv[1] == "verify-context":
        verify_context(sys.argv[2], sys.argv[3:])
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("phase", choices=[*NEXT, "database_source", "retained_context", "context_scope"])
    parser.add_argument("--source")
    parser.add_argument("--retained")
    parser.add_argument("--start", action="store_true")
    parser.add_argument("--total", type=int)
    parser.add_argument("--done", type=int, default=0)
    args = parser.parse_args()
    if args.phase == "database_source":
        print(database_source(args.directory, args.directory.name.removeprefix("attempt-")
                              if args.directory.name.startswith("attempt-") else "root"))
    elif args.phase == "retained_context":
        print(retained_context(args.directory, args.source))
    elif args.phase == "context_scope":
        raw = read_bytes(args.directory / "hgt/artifact_provenance/hgt_transfer_context.json")
        print("scoped" if raw is None or json.loads(raw)["parameters"].get("hgt_context_inputs") == "v1" else "full")
    else:
        publish(args.directory, args.phase, args.source, args.total, args.done, start=args.start, retained=args.retained)


if __name__ == "__main__":
    main()
