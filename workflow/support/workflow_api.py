#!/usr/bin/env python3
"""Read-only GeneGalleon API. JSON on stdout; no scheduler or repair actions."""
from __future__ import annotations

import argparse
import base64
import contextlib
import hashlib
import io
import json
import os
import re
import sys
import time
from bisect import bisect_right
from pathlib import Path

# Disable bytecode and the optional persistent digest cache before importing
# workflow libraries: even a query against a read-only workspace must work.
sys.dont_write_bytecode = True
os.environ.pop("GG_CONTENT_DIGEST_CACHE", None)
from metadata_store import archived_children, archived_exists
from metadata_store import scope as metadata_scope
from workflow_observation import contract_arguments, read_regular_json, strict_json_loads

ARCHIVED_OBSERVATION_DIRECTORIES_V1 = True
SCHEMA = "genegalleon-api-v1"
MAX_JSON_BYTES = 8 * 1024 * 1024
STATUS_PAGE_BYTES = 12 * 1024 * 1024
STATUS_PAGE_SIZE = 512


class InvalidCursor(ValueError):
    """Only this error permits a client to discard a cursor and start again."""


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def read_json(path):
    return read_regular_json(path, MAX_JSON_BYTES)


def legacy_baseline(payload):
    diagnostics = payload.get("diagnostics", {})
    return any(str(diagnostics.get(key, "")).startswith("adopted_legacy") for key in (
        "provenance_state", "optional_output_provenance_state"))


def _physical_entries(directory):
    try:
        return os.scandir(directory)
    except FileNotFoundError:
        root = metadata_scope(directory)
        if (Path(directory).is_symlink() or root is None or root.name != "observations"
                or Path(directory).parent != root or re.fullmatch('[a-f0-9]{32}', Path(directory).name) is None
                or not archived_exists(Path(directory) / "run.json", observe=_metadata_observer.observe_path)):
            raise
        return contextlib.nullcontext(())


def _inventory_names(directory, *, pattern=None, directories=False, limit):
    """List sorted basenames, counting live entries before deduplicating the union."""
    # Preserve the archive's ordered runs so sorted() can merge them cheaply.
    names = {}
    live_count = 0
    with _physical_entries(directory) as entries:
        for entry in entries:
            if entry.name.startswith("."):
                continue
            if directories and not (entry.is_dir(follow_symlinks=False) or entry.is_symlink()):
                continue
            if pattern is not None and not (entry.name.startswith(pattern) and entry.name.endswith(".json")):
                continue
            live_count += 1
            if live_count > limit:
                raise ValueError("observation inventory exceeds configured bound")
            names[entry.name] = None

    overflow = False

    def collect_name(name):
        nonlocal overflow
        if not overflow and not name.startswith("."):
            if pattern is None or (name.startswith(pattern) and name.endswith(".json")):
                names[name] = None
                overflow = len(names) > limit
        return False  # Keep the basename without asking archived_children to construct a Path.

    # Finish validating every archive key before reporting an inventory overflow.
    for _ in archived_children(directory, directories=directories, observe=_metadata_observer.observe_path,
                               include_name=collect_name):
        pass
    if overflow:
        raise ValueError("observation inventory exceeds configured bound")
    return sorted(names)


def inventory(directory, *, pattern=None, directories=False, limit=10000):
    """Bound allocation and propagate I/O errors that pathlib glob suppresses."""
    names = _inventory_names(directory, pattern=pattern, directories=directories, limit=limit)
    parent = Path(directory)
    return [parent / name for name in names]


def _attempt_inventory(directory):
    """Collect evidence once, reporting each bound at its original validation step."""
    limits = {"error-": 10000, "contract-": 10000, "progress-": 64, "result-": 64}
    names = {prefix: set() for prefix in limits}

    def prefix_for(name):
        if name.endswith(".json"):
            for prefix in limits:
                if name.startswith(prefix):
                    return prefix
        return None

    def collect(entries, *, live):
        counts = dict.fromkeys(limits, 0)
        for entry in entries:
            prefix = prefix_for(entry.name)
            if prefix is None or names[prefix] is None:
                continue
            names[prefix].add(entry.name)
            # inventory() counts live entries before deduplication, then the merged set.
            counts[prefix] = counts[prefix] + 1 if live else len(names[prefix])
            if counts[prefix] > limits[prefix]:
                if prefix == "error-":
                    raise ValueError("observation inventory exceeds configured bound")
                # An invalid earlier receipt must take precedence over a later overflow.
                names[prefix] = None

    with _physical_entries(directory) as entries:
        collect(entries, live=True)

    # archived_children validates every key but builds its list before returning.
    # Admit only new names up to the combined limit plus one to signal overflow.
    admitted = {prefix: group.copy() for prefix, group in names.items() if group is not None}

    def include_name(name):
        prefix = prefix_for(name)
        if prefix not in admitted:
            return False
        group = admitted[prefix]
        if len(group) > limits[prefix] or name in group:
            return False
        group.add(name)
        return True

    collect(archived_children(directory, observe=_metadata_observer.observe_path, include_name=include_name), live=False)

    def paths(prefix):
        if names[prefix] is None:
            raise ValueError("observation inventory exceeds configured bound")
        return (directory / name for name in sorted(names[prefix]))

    return paths


def read_run(path):
    if Path(path).parent.is_symlink():
        raise ValueError("symlinked attempt directory")
    record = read_json(path)
    if not isinstance(record, dict) or record.get("schema") != "genegalleon-observation-v1":
        raise ValueError("unsupported run observation")
    attempt = record.get("attempt_id")
    codes = record.get("accepted_exit_codes")
    if (not isinstance(attempt, str) or re.fullmatch(r"[0-9a-f]{32}", attempt) is None
            or attempt != Path(path).parent.name or not isinstance(record.get("workflow"), str)
            or type(record.get("started_at_ns")) is not int
            or record["started_at_ns"] < 0
            or not isinstance(codes, list) or 0 not in codes
            or any(type(code) is not int or not 0 <= code <= 255 for code in codes)):
        raise ValueError("invalid run identity or execution contract")
    if record.get("execution_state") == "started":
        if (record.get("exit_code") is not None or "finished_at_ns" in record
                or record.get("execution_accepted") not in (None, False)):
            raise ValueError("started observation has contradictory completion fields")
    elif record.get("execution_state") == "exited":
        code = record.get("exit_code")
        if (type(code) is not int or not 0 <= code <= 255 or type(record.get("finished_at_ns")) is not int
                or record["finished_at_ns"] < record["started_at_ns"]
                or record.get("execution_accepted") is not (code in codes)):
            raise ValueError("invalid final execution observation")
    else:
        raise ValueError("unknown execution state")
    return record


def read_contract(path, attempt_id):
    row = read_json(path)
    if (not isinstance(row, dict) or row.get("schema") != "genegalleon-contract-observation-v1"
            or row.get("attempt_id") != attempt_id
            or any(not isinstance(row.get(key), str) or not row[key] for key in ("family_id", "step"))
            or row.get("operation") not in ("record", "needs-run")
            or type(row.get("exit_code")) is not int or not 0 <= row["exit_code"] <= 255
            or type(row.get("observed_at_ns")) is not int or row["observed_at_ns"] < 0
            or not isinstance(row.get("argv"), list) or any(not isinstance(value, str) for value in row["argv"])
            or (row.get("manifest_sha256") is not None and
                (not isinstance(row["manifest_sha256"], str) or re.fullmatch(r"[0-9a-f]{64}", row["manifest_sha256"]) is None))):
        raise ValueError("invalid contract observation")
    if Path(path).name != "contract-" + digest([row["family_id"], row["step"]]) + ".json":
        raise ValueError("contract filename does not match family/step identity")
    return row


def envelope(command, **values):
    return {"schema": SCHEMA, "command": command, "observed_at_ns": time.time_ns(),
            "read_only": True, **values}


def capabilities(_args):
    return envelope("capabilities", capabilities={
        "status": "attempt-delta-v1", "preflight": "declared-artifact-contracts-v1",
        "producers": "declared-recorded-producers-v1",
        "status_pages": "attempt-pages-v1",
        "scoped_summary_status": "genegalleon-scoped-summary-progress-v1",
        "verify": "family-provenance-v1", "runtime": "registered-config-v1",
        "errors": "owned-boundary-codes-v1",
        "progress": "step-progress-v1",
        "input_inventory": "input-generation-receipt-inventory-v1",
        "metadata_storage": "sqlite-lossless-v1",
    }, provenance_schema_versions=[provenance.SCHEMA_VERSION],
        verify_workspace_relocation="explicit-recorded-workspace-root-v1",
        verify_profiles=["gene-evolution-terminal-v1"],
        verify_batches="shared-source-verification-v1", verify_batch_limit=32,
        reuse_plans="verified-family-reuse-v1",
        preflight_stale_policy_override=True,
        requires_kfauto=False, observations_opt_in="GG_OBSERVABILITY=1")


def status(args):
    if args.page_size is not None:
        return status_page(args)
    if args.page_cursor or args.known_records_file:
        raise ValueError("paged status options require --page-size")
    root = args.directory.absolute()
    if not root.is_dir():
        raise ValueError(f"observation directory does not exist: {root}")
    identity = str(root.resolve())
    previous = {}
    since = read_json(args.since_file) if args.since_file else args.since
    if since:
        if not isinstance(since, str) or len(since) > MAX_JSON_BYTES:
            raise ValueError("cursor exceeds size bound")
        cursor = json.loads(base64.b64decode(since.encode(), validate=True))
        if cursor.get("schema") != SCHEMA or cursor.get("root") != identity:
            raise ValueError("cursor belongs to another API version or directory")
        previous = cursor["records"]
        if not isinstance(previous, dict) or any(not isinstance(k, str) or not isinstance(v, str)
                                                for k, v in previous.items()):
            raise ValueError("invalid cursor records")
    records = {}
    changed = []
    errors = []
    # Per-attempt files avoid a shared NFS SQLite writer. A cursor records content
    # fingerprints, not wall-clock order, so late writes and clock skew are safe.
    for count, attempt_dir in enumerate(inventory(root, directories=True, limit=args.max_records), 1):
        path = attempt_dir / "run.json"
        if count > args.max_records:
            raise ValueError("observation inventory exceeds --max-records; narrow the directory")
        key = path.parent.name
        try:
            if path.parent.is_symlink():
                raise ValueError("symlinked attempt directory")
            record = attempt_observation(path.parent)
            records[key] = digest(record)
            if previous.get(key) != records[key]:
                changed.append(record)
        except (OSError, ValueError, TypeError, AttributeError, KeyError) as exc:
            errors.append({"attempt_id": key, "error_code": "observation_unavailable", "detail": str(exc)})
    cursor = base64.b64encode(json.dumps({"schema": SCHEMA, "root": identity, "records": records},
                                        separators=(",", ":")).encode()).decode()
    if len(cursor) > MAX_JSON_BYTES:
        raise ValueError("next cursor exceeds size bound")
    return envelope("status", records=changed, removed=sorted(previous.keys() - records.keys()
                    - {item["attempt_id"] for item in errors}), errors=errors,
                    next_cursor=cursor if not errors else None, coverage="recorded-attempts-only",
                    complete=not errors, snapshot_consistency="per-file atomic; not a global transaction",
                    inventory_count=len(records), missing_history="legacy runs have no observations")


def attempt_observation(directory):
    """One bounded attempt, with the same receipts and errors as legacy status."""
    record, _ = _attempt_observation_with_size(directory)
    return record


def _attempt_observation_with_size(directory):
    record = read_run(directory / "run.json")
    paths = _attempt_inventory(directory)
    errors, contracts = [], []
    for path in paths("error-"):
        error = read_json(path)
        if (not isinstance(error, dict) or error.get("schema") != "genegalleon-observation-v1"
                or not isinstance(error.get("error_code"), str)):
            raise ValueError("invalid error observation")
        errors.append(error)
    for path in paths("contract-"):
        receipt = read_contract(path, record["attempt_id"])
        contracts.append({**{name: receipt[name] for name in (
            "family_id", "step", "operation", "exit_code", "observed_at_ns", "manifest_sha256")},
            "receipt_sha256": digest(receipt), "workspace_root": receipt.get("workspace_root")})
    record.update(error_evidence=errors, contract_evidence=contracts)
    for prefix, field, result in (("progress-", "progress_evidence", False),
                                  ("result-", "audit_result_evidence", True)):
        evidence = []
        for path in paths(prefix):
            if path.name != prefix + "artifact_audit.json":
                raise ValueError("unsupported step observation filename")
            evidence.append(validate_observation(read_regular_json(path, 65536), record["attempt_id"],
                            result=result, started_at_ns=record["started_at_ns"]))
        if evidence:
            record[field] = evidence
    # Page accounting uses the validated JSON size. Fingerprints use compact JSON.
    size = len(json.dumps(record, sort_keys=True, allow_nan=False).encode())
    if size > MAX_JSON_BYTES:
        raise ValueError("one attempt observation exceeds size bound")
    return record, size


def status_page(args):
    """Bounded pages and per-record deltas; cursors never contain the full inventory."""
    if (not 1 <= args.page_size <= STATUS_PAGE_SIZE or args.since or args.since_file
            or not 1 <= args.max_records <= 100000):
        raise ValueError("invalid paged status bounds or incompatible legacy cursor")
    root = args.directory.absolute()
    physical = root.resolve(strict=True)
    st = physical.stat()
    identity = digest([str(physical), st.st_dev, st.st_ino])
    names = _inventory_names(root, directories=True, limit=args.max_records)
    attempt_pattern = re.compile(r"[0-9a-f]{32}")
    if not all(map(attempt_pattern.fullmatch, names)):
        raise ValueError("invalid attempt directory identity")
    membership = digest(names)
    after = ""
    start = 0
    if args.page_cursor:
        try:
            if len(args.page_cursor) > 4096:
                raise ValueError("oversized cursor")
            token = strict_json_loads(base64.b64decode(args.page_cursor, validate=True))
            if (not isinstance(token, dict) or token.get("schema") != "genegalleon-status-page-v1"
                    or token.get("root_identity") != identity or token.get("inventory_sha256") != membership
                    or token.get("page_size") != args.page_size
                    or not isinstance(token.get("after"), str)):
                raise ValueError("cursor identity or inventory changed")
            after = token["after"]
            start = bisect_right(names, after)
            if not start or names[start - 1] != after:
                raise ValueError("cursor identity or inventory changed")
        except (ValueError, TypeError, KeyError, RecursionError) as exc:
            raise InvalidCursor("status cursor is invalid or its inventory changed") from exc
    known = {}
    if args.known_records_file:
        try:
            value = read_json(args.known_records_file)
            if (not isinstance(value, dict) or value.get("schema") != "genegalleon-status-known-v1"
                    or value.get("root_identity") != identity or not isinstance(value.get("records"), dict)
                    or len(value["records"]) > STATUS_PAGE_SIZE
                    or any(attempt_pattern.fullmatch(key) is None or not isinstance(sha, str)
                           or re.fullmatch(r"[0-9a-f]{64}", sha) is None for key, sha in value["records"].items())):
                raise ValueError("invalid known-record cursor")
            known = value["records"]
        except (ValueError, TypeError, KeyError, RecursionError) as exc:
            raise InvalidCursor("known-record cursor is invalid or belongs to another directory") from exc
    records, fingerprints = [], []
    size = 0
    for name in names[start:start + args.page_size]:
        row, row_size = _attempt_observation_with_size(root / name)
        sha = digest(row)
        changed = known.get(name) != sha
        charge = 256 + (row_size if changed else 0)
        if fingerprints and size + charge > STATUS_PAGE_BYTES:
            break
        size += charge
        fingerprints.append([name, sha])
        if changed:
            records.append(row)
    last = fingerprints[-1][0] if fingerprints else after
    more = bool(names and last != names[-1])
    token = {"schema": "genegalleon-status-page-v1", "root_identity": identity,
             "inventory_sha256": membership, "page_size": args.page_size, "after": last}
    cursor = base64.b64encode(json.dumps(token, separators=(",", ":")).encode()).decode() if more else None
    # Membership must remain unchanged while this page's records were read.
    if _inventory_names(root, directories=True, limit=args.max_records) != names:
        raise InvalidCursor("status inventory changed during the page read")
    return envelope("status", status_protocol="attempt-pages-v1", complete=True, errors=[],
                    root_identity=identity, inventory_sha256=membership, inventory_count=len(names),
                    page_after=after, page_last=last, fingerprints=fingerprints, records=records,
                    next_cursor=cursor, snapshot_complete=not more,
                    snapshot_consistency="stable membership; per-file atomic, not a global content transaction")


def relocate_contract(args, workspace_root):
    old = args.workspace_root.absolute()
    new = workspace_root.absolute()
    if not new.is_dir():
        raise ValueError("replacement workspace root must exist")

    def moved(path):
        path = Path(path)
        return str(new / path.relative_to(old)) if path.is_absolute() and path.is_relative_to(old) else str(path)

    for name in ("manifest", "logical_root", "workspace_root"):
        setattr(args, name, Path(moved(getattr(args, name))))
    for name in ("input", "input_gene_family_store", "input_gene_family_subdir", "input_gene_family_artifact",
                 "input_logical_directory", "output", "output_logical_directory", "optional_output", "recover_output"):
        values = []
        for raw in getattr(args, name):
            label, value = provenance.parse_key_value(raw, "--" + name.replace("_", "-"))
            components = value.split("::") if name in {"input_gene_family_subdir", "input_gene_family_artifact"} else [value]
            components[0] = moved(components[0])
            values.append(label + "=" + "::".join(components))
        setattr(args, name, values)


def preflight_step(argv, workspace_root=None, stale_policy=None, *, store=None, producer_support_root=None):
    with provenance.runtime_support_root(producer_support_root or Path(__file__).resolve().parent):
        return _preflight_step(argv, workspace_root, stale_policy, store=store)


def _preflight_step(argv, workspace_root=None, stale_policy=None, *, store=None):
    if not isinstance(argv, list) or not all(isinstance(value, str) for value in argv):
        raise ValueError("each contract must be a list of provenance needs-run arguments")
    if any(value.split("=", 1)[0] in {"--dry-run", "--help", "-h"} for value in argv):
        raise ValueError("API controls dry-run; help is not a contract argument")
    parser = provenance.build_parser()
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            args = parser.parse_args(["needs-run", *argv, "--dry-run"])
    except SystemExit as exc:
        raise ValueError("invalid provenance contract arguments") from exc
    if workspace_root:
        relocate_contract(args, workspace_root)
    if stale_policy is not None:
        args.stale_policy = stale_policy
    if workspace_root or stale_policy is not None:
        argv = contract_arguments(args)
    with provenance.logical_observation(args, store), provenance.digest_observation():
        return inspect_preflight_step(args, argv)


def inspect_preflight_step(args, argv):
    before = None
    if provenance.declared_path_exists(args.manifest):
        before = provenance.load_manifest(args.manifest)
        if not isinstance(before, dict) or not isinstance(before.get("diagnostics", {}), dict):
            raise ValueError("invalid manifest object or diagnostics")
    capture = io.StringIO()
    with contextlib.redirect_stdout(capture), contextlib.redirect_stderr(capture):
        result = provenance.dispatch(["needs-run", *argv, "--dry-run"])
    current = None
    comparison_before = before
    matched = False
    try:
        if getattr(args, "frozen_plot", False):
            comparison_before, current = provenance.frozen_plot_contracts(args)
            matched = comparison_before == current
        else:
            current = provenance.build_contract(args, include_diagnostics=False)
            matched = before is not None and (
                provenance.contract_comparison_payload(before) == provenance.contract_comparison_payload(current))
    except (OSError, ValueError, provenance.ProvenanceError):
        pass
    adopted = before is not None and legacy_baseline(before)
    if result == provenance.CURRENT:
        state = "verified_current" if matched and not adopted else (
            "legacy_reusable" if before is None or adopted else "policy_reuse_or_adoption")
        action = "reuse"
    elif result == provenance.NEEDS_RUN:
        state, action = "needs_run", "run_or_restore"
    elif result == provenance.STALE_STOP:
        state, action = "blocked", "resolve_stale_contract"
    else:
        state, action = "unavailable", "inspect_inputs_or_contract"
    # Bind the preview to exactly the declarations and observed contents. This
    # digest is evidence, not permission to skip the runtime validator later.
    after = provenance.load_manifest(args.manifest) if provenance.declared_path_exists(args.manifest) else None
    if before != after:
        state, action = "unavailable", "retry_observation"
    code = {provenance.STALE_STOP: "artifact_stale", provenance.ERROR: "provenance_error"}.get(result)
    if result == provenance.STALE_STOP and before is not None and current is not None:
        code = provenance.contract_difference_code(comparison_before, current)
    return {"family_id": args.family_id, "step": args.step, "state": state,
            "action": action, "runtime_exit_code": result, "stale_policy": args.stale_policy,
            "error_code": code,
            "binding_sha256": digest({"argv": argv, "recorded": before, "current": current}),
            "historical_generation_verified": state == "verified_current",
            "diagnostics": capture.getvalue().splitlines()}


def preflight(args):
    if args.attempt:
        run = read_run(args.attempt / "run.json")
        observed = []
        for count, path in enumerate(inventory(args.attempt, pattern="contract-"), 1):
            if count > 10000:
                raise ValueError("contract inventory exceeds bound")
            row = read_contract(path, run["attempt_id"])
            observed.append(row)
        plan = {"schema": "genegalleon-preflight-plan-v1",
                "contracts": [row["argv"] for row in sorted(observed, key=lambda row: row["observed_at_ns"])]}
    else:
        plan = read_json(args.plan)
    if not isinstance(plan, dict) or plan.get("schema") != "genegalleon-preflight-plan-v1":
        raise ValueError("unsupported preflight plan schema")
    contracts = plan.get("contracts")
    if not isinstance(contracts, list) or not 1 <= len(contracts) <= 10000:
        raise ValueError("plan requires 1..10000 declared contracts")
    results = [preflight_step(argv, args.workspace_root, args.stale_policy) for argv in contracts]
    keys = [(row["family_id"], row["step"]) for row in results]
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate family/step contracts are ambiguous")
    return envelope("preflight", contracts=results, plan_sha256=digest(plan),
                    blocked=any(row["state"] in {"blocked", "unavailable"} for row in results),
                    coverage="declared-contracts-only", execution_authorized=False,
                    requires_runtime_revalidation=True,
                    stale_policy_override=args.stale_policy,
                    workspace_root_override=str(args.workspace_root) if args.workspace_root else None)


def producer_contract_args(argv):
    if not isinstance(argv, list) or not all(isinstance(value, str) for value in argv):
        raise ValueError("producer argv must be a list of provenance arguments")
    if any(value.split("=", 1)[0] in {"--dry-run", "--help", "-h"} for value in argv):
        raise ValueError("producer query controls dry-run")
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            return provenance.build_parser().parse_args(["needs-run", *argv, "--dry-run"])
    except SystemExit as exc:
        raise ValueError("invalid producer contract arguments") from exc


def producers(args):
    plan = read_json(args.plan)
    result = producer_graph.inspect(plan, producer_contract_args)
    return envelope("producers", **result, plan_sha256=digest(plan))


def verify_many(requests, *, producer_support_root=None):
    """Fence one bounded batch, optionally using an archived producer runtime for bound attempts."""
    if not 1 <= len(requests) <= 32:
        raise ValueError("verification batch must contain 1..32 requests")
    identities = [(str(item.root.resolve()), item.family_id) for item in requests]
    if len(set(identities)) != len(identities):
        raise ValueError("duplicate family in verification batch")
    verify_modes = {_archive_verification(item) for item in requests}
    if len(verify_modes) != 1:
        raise ValueError("verification batch must use one archive verification mode")
    with provenance.digest_observation(trust_published_zip=verify_modes == {"tracked"}) as memo:
        results = []
        options = {"producer_support_root": producer_support_root} if producer_support_root is not None else {}
        for item in requests:
            result = verify(item, **options)
            memo.guard((str(item.root.absolute()), item.family_id, "family_observation"),
                       result["family_observation"], provenance.scoped_digest_reader(
                           lambda item=item: GeneFamilyOutputStore(item.root, family_filter=item.family_id).family_observation(item.family_id)))
            results.append(result)
        return results


def verify_batch(args):
    if args.attempt or args.recorded_workspace_root:
        raise ValueError("batch attempts and workspace mappings belong in each request")
    plan = read_json(args.batch_file)
    if (not isinstance(plan, dict) or set(plan) != {"schema", "requests"}
            or plan["schema"] != "genegalleon-verify-batch-v1" or not isinstance(plan["requests"], list)
            or not 1 <= len(plan["requests"]) <= 32):
        raise ValueError("invalid verification batch plan")
    requests = []
    for row in plan["requests"]:
        if (not isinstance(row, dict) or set(row) - {"family_id", "attempt", "recorded_workspace_root"}
                or not isinstance(row.get("family_id"), str) or not row["family_id"]):
            raise ValueError("invalid verification batch request")
        request = argparse.Namespace(**vars(args))
        request.batch_file = None
        request.family_id = row["family_id"]
        for key in ("attempt", "recorded_workspace_root"):
            value = row.get(key)
            if value is not None and (not isinstance(value, str) or not Path(value).is_absolute()):
                raise ValueError("batch workspace and attempt paths must be absolute")
            setattr(request, key, Path(value) if value else None)
        requests.append(request)
    results = verify_many(requests)
    return envelope("verify", batch_schema="genegalleon-verify-batch-v1", results=results)


def reuse_plan(args):
    """Classify reuse with the same input/output audit used by verification.

    Successful execution, equal output bytes or a narrower code comparison do
    not replace the recorded-input checks. Unverified is not permission to run.
    """
    observed = verify(args)
    results = observed.get("results", [observed])
    reusable, unverified = [], []
    for result in results:
        if result["completion_state"] == "verified_declared_steps":
            reusable.append(result["family_id"])
        else:
            unverified.append({
                "family_id": result["family_id"],
                "analytical_state": result["analytical_state"],
                "contracts": [
                    {key: row.get(key) for key in ("step", "state", "error_code", "detail")}
                    for row in result["contracts"] if row["state"] != "verified_current"
                ],
            })
    return envelope("reuse-plan", plan_schema="verified-family-reuse-v1",
                    reusable_families=reusable, unverified_families=unverified,
                    verification_sha256=digest(observed), verification=observed,
                    execution_authorized=False,
                    coverage="required-steps-only; unverified requires investigation, not automatic regeneration")


ARCHIVE_VERIFICATION_MODES = ("tracked", "sha256")


def _archive_verification(args):
    mode = getattr(args, "archive_verification", "sha256")
    if mode not in ARCHIVE_VERIFICATION_MODES:
        raise ValueError("invalid archive verification mode")
    return mode


def verify(args, *, producer_support_root=None):
    if producer_support_root is not None and not args.attempt:
        raise ValueError("Historical producer support requires an exact recorded attempt")
    if getattr(args, "batch_file", None):
        return verify_batch(args)
    root, workspace = args.root.absolute(), args.workspace_root.absolute()
    if not root.is_dir() or not workspace.is_dir():
        raise ValueError("logical root and workspace must exist")
    if args.recorded_workspace_root and not args.attempt:
        raise ValueError("recorded workspace mapping requires --attempt")
    if args.profile and not {"summary_statistics", "tree_plot"}.issubset(args.require_step):
        raise ValueError("terminal profile requires summary_statistics and tree_plot contracts")
    store = GeneFamilyOutputStore(root, family_filter=args.family_id)
    observation = argparse.Namespace(logical_root=root, family_id=args.family_id)
    with (provenance.runtime_support_root(producer_support_root or Path(__file__).resolve().parent),
          store.read_snapshot(), provenance.logical_observation(observation, store),
          provenance.digest_observation(trust_published_zip=_archive_verification(args) == "tracked") as memo):
        return _verify(args, store, memo, producer_support_root=producer_support_root)


def _verify(args, store, memo, *, producer_support_root=None):
    root, workspace = args.root.absolute(), args.workspace_root.absolute()
    family_before = store.family_observation(args.family_id)
    rows = []
    if len(set(args.require_step)) != len(args.require_step):
        raise ValueError("duplicate required steps")
    manifest_names = dict(provenance.parse_unique_pairs(args.manifest, "--manifest"))
    if manifest_names.keys() - set(args.require_step):
        raise ValueError("manifest overrides must name a required step")
    for step in args.require_step:
        name = manifest_names.get(step, f"{args.family_id}.{step}.json")
        artifact = store.source_artifact(provenance.MANIFEST_SUBDIR, name)
        if artifact is None:
            rows.append({"step": step, "state": "unverified", "error_code": "evidence_missing",
                         "detail": "no matching manifest; this does not imply failure or require a rerun"})
            continue
        payload = provenance.read_manifest_from_store(store, artifact.name, artifact)
        identity = provenance._audit_artifact_identity(artifact), hashlib.sha256(
            json.dumps(payload, sort_keys=True).encode()).hexdigest()
        memo.guard((str(root), provenance.MANIFEST_SUBDIR, name), identity,
                   provenance.scoped_digest_reader(lambda name=name: provenance._audit_manifest_identity(store, name)))
        if payload.get("family_id") != args.family_id or payload.get("step") != step:
            raise ValueError("manifest identity does not match the requested family/step")
        if not payload.get("outputs") and not payload.get("optional_outputs"):
            outcome, reason = "invalid_manifest", "no declared outputs"
        else:
            outcome, reason = provenance.audit_manifest(payload, store, root, workspace, memo)
        diagnostics = payload.get("diagnostics", {})
        if not isinstance(diagnostics, dict):
            raise ValueError("invalid manifest diagnostics")
        adopted = legacy_baseline(payload)
        rows.append({"step": payload.get("step"), "state": (
            "legacy_reusable" if outcome == "current" and adopted else
            "verified_current" if outcome == "current" else "unverified"),
            "error_code": None if outcome == "current" else outcome, "detail": reason,
            "manifest": artifact.logical_path, "manifest_sha256": digest(payload),
            "parameters": payload.get("parameters"), "producer_diagnostics": payload.get("diagnostics", {})})
    family_after = GeneFamilyOutputStore(root, family_filter=args.family_id).family_observation(args.family_id)
    analytical_state = None if family_after is None else family_after["status"]
    all_current = all(row["state"] == "verified_current" for row in rows)
    # A family marked running/failed must not inherit completion from older files.
    completion = "verified_declared_steps" if all_current and family_before == family_after and analytical_state not in {"running", "failed"} else "unverified"
    attempt_id = None
    if args.attempt:
        run = read_run(args.attempt / "run.json")
        memo.guard((str(args.attempt), "run"), (provenance.audit_signature(args.attempt / "run.json"), digest(run)),
                   lambda: (provenance.audit_signature(args.attempt / "run.json"), digest(read_run(args.attempt / "run.json"))))
        attempt_id = run["attempt_id"]
        if run.get("execution_state") != "exited" or run.get("execution_accepted") is not True:
            completion = "unverified"
        for row in rows:
            path = args.attempt / ("contract-" + digest([args.family_id, row["step"]]) + ".json")
            receipt = read_contract(path, attempt_id) if (path.exists() or archived_exists(path, observe=provenance.observe_path)) else {}
            if receipt:
                memo.guard((str(path), "receipt"), (provenance.audit_signature(path), digest(receipt)),
                           lambda path=path: (provenance.audit_signature(path), digest(read_contract(path, attempt_id))))
            valid = receipt.get("schema") == "genegalleon-contract-observation-v1" and (
                receipt.get("attempt_id") == attempt_id and receipt.get("family_id") == args.family_id
                and receipt.get("step") == row["step"] and receipt.get("manifest_sha256") is not None
                and receipt.get("manifest_sha256") == row.get("manifest_sha256")
                and (receipt.get("operation"), receipt.get("exit_code")) in {("record", 0), ("needs-run", 1)})
            if valid:
                try:
                    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                        declared = provenance.build_parser().parse_args(["needs-run", *receipt["argv"], "--dry-run"])
                    if args.recorded_workspace_root:
                        if declared.workspace_root.absolute() != args.recorded_workspace_root.absolute():
                            raise ValueError("receipt does not belong to the explicitly mapped workspace")
                        relocate_contract(declared, workspace)
                    valid = (declared.logical_root.resolve() == root.resolve()
                             and declared.workspace_root.resolve() == workspace.resolve()
                             and declared.manifest.absolute() == (root / row["manifest"]).absolute()
                             and declared.family_id == args.family_id and declared.step == row["step"]
                             and type(receipt.get("observed_at_ns")) is int
                             and run["started_at_ns"] <= receipt["observed_at_ns"] <= run.get("finished_at_ns", -1))
                    if valid:
                        options = {"producer_support_root": producer_support_root} if producer_support_root is not None else {}
                        valid = preflight_step(contract_arguments(declared), store=store, **options)["state"] == "verified_current"
                except (SystemExit, KeyError, OSError, ValueError, TypeError):
                    valid = False
            row["attempt_bound"] = valid
            if not valid:
                completion = "unverified"
    terminal = verify_terminal_profile(store, args.family_id) if args.profile else None
    if terminal is not None and terminal["state"] != "verified":
        completion = "unverified"
    final_family = GeneFamilyOutputStore(root, family_filter=args.family_id).family_observation(args.family_id)
    if final_family != family_after:
        completion = "unverified"
    family_after = final_family
    analytical_state = None if family_after is None else family_after["status"]
    return envelope("verify", family_id=args.family_id, completion_state=completion,
                    analytical_state=analytical_state, family_observation=family_after, contracts=rows,
                    coverage="required-steps-only; no inference about disabled or unlisted steps",
                    queue=archive_queue_status(root) if args.include_queue else None,
                    verification_scope="recorded inputs/outputs; use preflight for proposed settings",
                    attempt_id=attempt_id, historical_attempt_binding="requires --attempt with matching contract receipts",
                    terminal_validation=terminal,
                    recorded_workspace_root=str(args.recorded_workspace_root) if args.recorded_workspace_root else None,
                    validator_sha256=hashlib.sha256(Path(provenance.__file__).read_bytes()).hexdigest())


def runtime(args):
    record = read_run(args.attempt / "run.json")
    return envelope("runtime", attempt_id=record["attempt_id"], runtime=record.get("runtime"),
                    coverage="recorded-attempt-only")


def _parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("capabilities").set_defaults(handler=capabilities)
    input_parser = commands.add_parser("input-inventory")
    input_parser.add_argument("--request-json", required=True)
    def input_inventory(args):
        from input_generation_inventory import inspect
        return envelope("input-inventory", complete=True, execution_authorized=False,
                        inventory=inspect(strict_json_loads(args.request_json)))
    input_parser.set_defaults(handler=input_inventory)
    summary_parser = commands.add_parser("scoped-summary-status")
    summary_parser.add_argument("--directory", type=Path, required=True)
    summary_parser.add_argument("--job-id")
    summary_parser.add_argument("--selection-sha256")
    summary_parser.add_argument("--attempt")
    summary_parser.add_argument("--changed-inputs", choices=["database", "hgt_tables", "hgt_plots"])
    def summary_status(args):
        from scoped_summary_progress import read_progress, resume_candidate

        record = read_progress(args.directory)
        candidate = resume_candidate(record, job_id=args.job_id, selection=args.selection_sha256,
                                     attempt=args.attempt, changed_inputs=args.changed_inputs)
        return envelope("scoped-summary-status", progress=record, resume_candidate=candidate,
                        execution_authorized=False)
    summary_parser.set_defaults(handler=summary_status)
    status_parser = commands.add_parser("status")
    status_parser.add_argument("--directory", type=Path, required=True)
    cursor_source = status_parser.add_mutually_exclusive_group()
    cursor_source.add_argument("--since", help="opaque next_cursor from the last complete response")
    cursor_source.add_argument("--since-file", type=Path, help="JSON string containing next_cursor, for large inventories")
    status_parser.add_argument("--max-records", type=int, default=100000)
    status_parser.add_argument("--page-size", type=int, help="bounded status pages, at most 512 attempts per page")
    status_parser.add_argument("--page-cursor", help="opaque continuation from a previous page")
    status_parser.add_argument("--known-records-file", type=Path, help="bounded known-record fingerprints for this page")
    status_parser.set_defaults(handler=status)
    preflight_parser = commands.add_parser("preflight")
    preflight_source = preflight_parser.add_mutually_exclusive_group(required=True)
    preflight_source.add_argument("--plan", type=Path)
    preflight_source.add_argument("--attempt", type=Path)
    preflight_parser.add_argument("--workspace-root", type=Path, help="explicitly relocate workspace-owned declared paths")
    preflight_parser.add_argument("--stale-policy", choices=("stop", "rebuild", "reuse"),
                                  help="explicitly preview a proposed policy instead of the recorded policy")
    preflight_parser.set_defaults(handler=preflight)
    producers_parser = commands.add_parser("producers")
    producers_parser.add_argument("--plan", type=Path, required=True)
    producers_parser.set_defaults(handler=producers)
    for command, handler in (("verify", verify), ("reuse-plan", reuse_plan)):
        verify_parser = commands.add_parser(command)
        verify_parser.add_argument("--root", type=Path, required=True)
        verify_parser.add_argument("--workspace-root", type=Path, required=True)
        verify_source = verify_parser.add_mutually_exclusive_group(required=True)
        verify_source.add_argument("--family-id")
        verify_source.add_argument("--batch-file", type=Path, help="bounded genegalleon-verify-batch-v1 JSON plan")
        verify_parser.add_argument("--require-step", action="append", required=True)
        verify_parser.add_argument("--manifest", action="append", default=[], metavar="STEP=FILENAME",
                                   help="override a required step's FAMILY.STEP.json name within artifact_provenance")
        verify_parser.add_argument("--archive-verification", choices=ARCHIVE_VERIFICATION_MODES, default="sha256",
                                   help="reuse publisher-verified ZIP digests for unchanged shards or read every member")
        verify_parser.add_argument("--include-queue", action="store_true", help="also inventory the root-wide archive queue")
        verify_parser.add_argument("--attempt", type=Path, help="require matching successful-attempt contract receipts")
        verify_parser.add_argument("--recorded-workspace-root", type=Path,
                                   help="explicit original workspace mapping for --attempt; relocate only its declared paths")
        verify_parser.add_argument("--profile", choices=("gene-evolution-terminal-v1",),
                                   help="also validate the owned terminal statistics and PDF structure")
        verify_parser.set_defaults(handler=handler)
    runtime_parser = commands.add_parser("runtime")
    runtime_parser.add_argument("--attempt", type=Path, required=True)
    runtime_parser.set_defaults(handler=runtime)
    return parser.parse_args(argv)


def _run(args):
    try:
        with read_only_observation():
            result = args.handler(args)
        encoded = json.dumps(result, sort_keys=True, allow_nan=False)
    except Exception as exc:
        print(json.dumps(envelope(args.command, complete=False,
                                  error_code="cursor_invalid" if isinstance(exc, InvalidCursor) else "query_unavailable",
                                  detail=str(exc))))
        return 2
    print(encoded)
    return 0


def main(argv=None):
    return _run(_parse_args(argv))


# Only a parsed, standalone status query can omit the family archive guards.
# observe_files still fences every observed path and the SQLite read snapshot.
_cli_args = _parse_args(None) if __name__ == "__main__" else None
if _cli_args is not None and _cli_args.command == "status":
    import workflow_observation as _metadata_observer
    from workflow_observation import observe_files as read_only_observation

    def validate_observation(*args, **kwargs):
        # Only attempts with audit progress or result evidence need the validator.
        from artifact_audit_runtime import validate_observation as validate
        return validate(*args, **kwargs)
else:
    # Library callers expect these bindings to be available and patchable on import.
    import artifact_provenance as provenance
    import producer_graph
    from artifact_audit_runtime import validate_observation
    from gene_family_output_store import GeneFamilyOutputStore, archive_queue_status, read_only_observation
    from terminal_artifact_validation import verify_terminal_profile

    _metadata_observer = provenance

if _cli_args is not None:
    sys.exit(_run(_cli_args))
