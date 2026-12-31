"""Fit DTLX on stable inputs and replay the native history and optional event support."""

import argparse
import csv
import fcntl
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from functools import partial
from io import StringIO
from itertools import zip_longest
from pathlib import Path

from gg_mintx_aioi import (
    RESULT_SECTIONS,
    begin_update,
    check_status,
    digest,
    inventory,
    open_text,
    production,
    read_json,
    receipt_digest,
    receipt_snapshot,
    separate_paths,
    stage,
    tool_identity,
    verify_receipts,
    write_json,
)
from gg_mintx_aioi import invoke as invoke_native

# Reserve the core producer's stdout for its generation digest.
invoke = partial(invoke_native, stdout=sys.stderr)


def read_newick(stream, path, rooted=True):
    from Bio import Phylo

    terminated = False
    for line in stream:
        if line.strip():
            terminated = line.rstrip().endswith(";")
        if rooted:
            for flag, value in re.findall(r"\[&([ru])\]|\bnwkit_rooted=([^:\]]+)", line.lower()):
                if flag != "r" and value.strip() != "yes":
                    raise ValueError(f"Explicitly unrooted tree in {path}")
    if not terminated:
        raise ValueError(f"Incomplete Newick tree in {path}")
    stream.seek(0)
    return Phylo.read(stream, "newick")


def read_tree(path, rooted=True):
    with open_text(path) as stream:
        return read_newick(stream, path, rooted)


def tree_tips(path, *, rooted=True, lengths=False):
    tree = read_tree(path, rooted)
    labels = set()
    for node in tree.find_clades(order="level"):
        if node.is_terminal():
            if not node.name or node.name in labels:
                raise ValueError(f"Unnamed or duplicate tip in {path}")
            labels.add(node.name)
        elif len(node.clades) != 2 and not (node is tree.root and not rooted and len(node.clades) == 3):
            raise ValueError(f"Expected binary tree with the requested root in {path}")
        if lengths and node is not tree.root and (
            node.branch_length is None or not math.isfinite(node.branch_length) or node.branch_length < 0
        ):
            raise ValueError(f"Expected finite nonnegative branch lengths in {path}")
    if len(labels) < 2:
        raise ValueError(f"Too few tips in {path}")
    return labels


def alignment_ids(path):
    ids = []
    size, width = 0, None
    with path.open() as stream:
        for line in stream:
            if line.startswith(">"):
                if ids:
                    if not size or width not in (None, size):
                        raise ValueError(f"Invalid alignment: {path}")
                    width = size
                if not line[1:].split():
                    raise ValueError(f"Empty alignment ID: {path}")
                ids.append(line[1:].split()[0])
                size = 0
            elif line.strip():
                if not ids:
                    raise ValueError(f"Missing FASTA header: {path}")
                size += len(line.strip())
    if not size or width != size or len(ids) != len(set(ids)):
        raise ValueError(f"Unequal lengths or duplicate IDs in {path}")
    return ids


def mapping(args, genes, species):
    from nwkit.species_parser import get_species_parser

    parser = get_species_parser(args)
    rows = ["gene\tspecies\n"]
    for gene in genes:
        label = parser.parse(gene).species_label
        if label not in species:
            raise ValueError(f"Gene {gene} maps to unknown species {label}")
        rows.append(f"{gene}\t{label}\n")
    return "".join(rows)


def tree_signature(tree, labels=None):
    """Summarize descendant sets in linear space, independently of child order."""
    signatures, branches, tips = {}, {}, set()
    internal = []
    stack = [(tree.root, False)]
    while stack:
        node, visited = stack.pop()
        if node.is_terminal():
            if not node.name or node.name in tips:
                raise ValueError("Missing or duplicate history tip")
            tips.add(node.name)
            value = int.from_bytes(hashlib.sha256(node.name.encode()).digest())
        elif not visited:
            if len(node.clades) != 2:
                raise ValueError("Expected a binary history")
            stack.append((node, True))
            stack.extend((child, False) for child in reversed(node.clades))
            continue
        else:
            left, right = node.clades
            value = signatures.pop(left) ^ signatures.pop(right)
            if labels is not None:
                internal.append(value)
        signatures[node] = value
        if labels is not None and node.name:
            if node.name in labels:
                raise ValueError(f"Ambiguous history node: {node.name}")
            labels[node.name] = value
        if node is not tree.root:
            branches[value] = node.branch_length
    if len(tips) < 2:
        raise ValueError("Empty history")
    if labels is not None:
        # Resolve indices to the same clades as explicit names. The common
        # tip index precedes internal nodes in postorder, including the root.
        ordered = [labels[name] for name in sorted(tips)]
        ordered.extend(internal)
        for index, value in enumerate(ordered):
            labels.setdefault(str(index), value)
    return tips, branches


def check_tree_record(record, expected, *, lengths=False):
    if isinstance(record, dict) and record:
        if record.get("rooted", True) is not True:
            raise ValueError("Explicitly unrooted recorded tree")
        if "newick" not in record:
            return
        record = record["newick"]
    if not isinstance(record, str) or not record.lstrip().startswith(("(", "[")) or not record.rstrip().endswith(";"):
        raise ValueError("Malformed recorded tree")
    tips, branches = tree_signature(read_newick(StringIO(record), "recorded tree"))
    if tips != expected[0] or branches.keys() != expected[1].keys():
        raise ValueError("Recorded topology differs from the native tree")
    if lengths:
        for clade, length in branches.items():
            if length is None or length < 0 or not math.isclose(length, expected[1][clade], rel_tol=1e-8, abs_tol=1e-10):
                raise ValueError("Recorded optimized branch lengths differ from G")


def check_fit(path, inputs, observed, genes):
    run = read_json(path, deferred_support=True)
    if run.get("status") != "success" or type(run.get("exit_code")) is not int or run["exit_code"] != 0:
        raise ValueError(f"Missing successful inference in {path}")
    model = run.get("model")
    if not isinstance(model, dict) or not re.fullmatch("[a-f0-9]{64}", str(run.get("reconciliation_state_sha256"))):
        raise ValueError(f"Missing fitted model or reconciliation state in {path}")
    for key in ("model", "datatype", "reconciliation"):
        actual = model.get("substitution" if key == "model" else key)
        if not isinstance(actual, str) or actual.upper() != inputs[key].upper():
            raise ValueError(f"Incorrect fit {key} in {path}")
        for section in (run, run.get("settings", {})):
            if isinstance(section.get(key), str) and section[key].upper() != inputs[key].upper():
                raise ValueError(f"Conflicting fit {key} in {path}")
    saved = run.get("inputs")
    if not isinstance(saved, dict):
        raise ValueError(f"Missing saved replay inputs in {path}")
    for key, filename in (("species_tree", "species.nwk"), ("alignment", "alignment.fa"),
                          ("gene_tree", "initial.nwk"), ("mapping", "mapping.tsv")):
        source = path.parent / filename
        checksum = inputs["mapping_sha256"] if key == "mapping" else inputs["sources"][filename]
        record = saved.get(key)
        check_status(record, path)
        if (not isinstance(record, dict) or record.get("path") != str(source)
                or record.get("sha256") != checksum or digest(source) != checksum):
            raise ValueError(f"Incorrect replay input: {key}")
    if tree_tips(observed, lengths=True) != set(genes):
        raise ValueError("Optimized G tips differ from the alignment")
    signature = tree_signature(read_tree(observed))
    outputs = run.get("outputs")
    if not isinstance(outputs, dict) or not isinstance(outputs.get("gene_tree_newick"), str):
        raise ValueError("Missing fitted G")
    check_tree_record(outputs["gene_tree_newick"], signature, lengths=True)
    if "gene_tree" in outputs:
        record = outputs["gene_tree"]
        if isinstance(record, dict):
            if (record.get("path", str(observed)) != str(observed)
                    or ("sha256" in record and record["sha256"] != digest(observed))):
                raise ValueError("Saved gene tree does not match observed G")
        if record != str(observed):
            check_tree_record(record, signature, lengths=True)
    if observed.suffix == ".gz":
        with open_text(observed) as source, (path.parent / "observed.nwk").open() as copy:
            if any(a != b for a, b in zip_longest(source, copy)):
                raise ValueError("The downstream copy of G differs from the fit")
    return run["reconciliation_state_sha256"]


def check_replay(data, binding, section_name=None, *, event_draws=None, analytical_empty=False):
    if section_name:
        record = data.get(section_name)
        if (not isinstance(record, dict) or any(record.get(k) != v for k, v in binding.items())
                or (section_name == "source" and record.get("fit_checksum_verified") is not True)):
            raise ValueError("Replay is not bound to the saved fit and reconciliation state")
    # The native binding and all additional replay declarations must agree.
    sections = [(data, event_draws)]
    while sections:
        section, draws = sections.pop()
        if not isinstance(section, dict):
            raise ValueError("Invalid replay settings")
        # A summary cannot contradict the native sampling counters. Loss support
        # has its own analytical denominator, independent of sampled events.
        if draws is not None:
            for key in ("completed_draws", "draws_completed", "draws_requested", "requested_draws",
                        "histories_drawn", "event_denominator"):
                count = 0 if analytical_empty and key not in {"requested_draws", "draws_requested"} else draws
                if key in section and (type(section[key]) is not int or section[key] != count):
                    raise ValueError(f"Inconsistent support {key}, expected {count}")
        for key in section.keys() & RESULT_SECTIONS:
            if isinstance(section[key], dict):
                sections.append((section[key], None if key == "observable_loss_support" else draws))
            elif key in ("inputs", "settings", "outputs", "replay", "summary"):
                raise ValueError("Invalid replay settings")
        if any(section.get(key, False) is not False for key in ("searched", "refitted", "allow_partial")):
            raise ValueError("Expected an exact replay without search or refitting")
        if section.get("fit_checksum_verified", True) is not True:
            raise ValueError("Replay reports failed fit checksum verification")
        if any(section.get(k, v) != v for k, v in binding.items()):
            raise ValueError("Replay belongs to a different fit")
        for key in ("run", "input_run", "source_run"):
            record = section.get(key, {})
            if isinstance(record, str):
                record = {"path": record}
            if not isinstance(record, dict):
                raise ValueError("Invalid replay input")
            for field in ("path", "sha256"):
                expected = binding["saved_run_" + field]
                if record.get(field, expected) != expected or section.get(key + "_" + field, expected) != expected:
                    raise ValueError(f"Incorrect replay {field}")


def native_nodes(tree, signature):
    """Resolve document node IDs by topology, independently of serialization order."""
    nodes = {node["id"]: node for node in tree["nodes"]}
    parents = {tree["root"]: None}
    pending = [(tree["root"], False)]
    tips, clades = set(), {}
    while pending:
        key, visited = pending.pop()
        node = nodes[key]
        children = node["children"]
        if not children:
            name = node["label"]
            if not name or name in tips:
                raise ValueError("Invalid native tip")
            tips.add(name)
            value = int.from_bytes(hashlib.sha256(name.encode()).digest())
        elif visited:
            value = clades[children[0]] ^ clades[children[1]]
        else:
            if len(children) != 2:
                raise ValueError("Expected a binary native history")
            pending.append((key, True))
            for child in children:
                if child in parents:
                    raise ValueError("Cycle or repeated native child")
                parents[child] = key
                pending.append((child, False))
            continue
        if key != tree["root"] and tree["id"] == "G":
            length = node["branch_length"]
            if not isinstance(length, (float, int)) or not math.isclose(
                    length, signature[1][value], rel_tol=1e-8, abs_tol=1e-10):
                raise ValueError("Native history has inconsistent optimized lengths")
        clades[key] = value
    if (len(clades) != len(tree["nodes"]) or tips != signature[0]
            or {v for k, v in clades.items() if k != tree["root"]} != signature[1].keys()):
        raise ValueError("History document and native tree disagree")
    return clades, parents


def native_correspondence(history, rows, signatures, labels):
    trees = {tree["id"]: tree for tree in history["trees"]}
    if len(trees) != len(history["trees"]) or trees.keys() != signatures.keys():
        raise ValueError("Missing or duplicate native history tree")
    parents = {}
    for side, signature in signatures.items():
        labels[side.lower()], parents[side] = native_nodes(trees[side], signature)
    reconciliation, = history["reconciliations"]
    events = {event["id"]: event for event in reconciliation["events"]}
    if not events or len(events) != len(reconciliation["events"]):
        raise ValueError("Missing or duplicate native event")
    # Origin and hidden paths can visit the same branch more than once.
    # Bind every event before reducing them to distinct H/G branch pairs.
    pairs, remaining = {}, set(events)
    for row in rows:
        for side in signatures:
            key = row[side]
            parent = parents[side][key] if key is not None else None
            position = None if key is None else ("edge" if parent is not None else "root")
            if row[side + "_parent"] != parent or row[side + "_position"] != position:
                raise ValueError("Inconsistent native branch position")
        if row["relation"] == "G_only_X1":
            if row["event_id"] is not None or row["S"] is not None:
                raise ValueError("G-only node has a native event")
        else:
            event = events[row["event_id"]]
            if (row["event_id"] not in remaining or row["H"] != event["lower_node"] or row["S"] != event["upper_node"]
                    or row["donor_S"] != event.get("donor_node") or row["recipient_S"] != event.get("recipient_node")):
                raise ValueError("Conflicting native event assignment")
            remaining.remove(row["event_id"])
        pair = row["H"], row["G"]
        if pair in pairs and (row["H"] is None or row["relation"] != pairs[pair]["relation"]):
            raise ValueError("Inconsistent repeated branch")
        pairs[pair] = dict(H_branch=row["H"], G_branch=row["G"], relation=row["relation"])
    if remaining:
        raise ValueError("Missing native event correspondence")
    return list(pairs.values()), events


def check_correspondence(rows, latent, observed, labels, path):
    if not isinstance(rows, list) or not rows or latent[0] != observed[0]:
        raise ValueError("Missing or unrelated H/G branch correspondence")
    sides = {"exact_descendants": "hg", "H_only_X1": "h", "G_only_X1": "g"}
    seen = {"h": set(), "g": set()}
    branches = {"h": latent[1].keys(), "g": observed[1].keys()}
    for row in rows:
        check_status(row, path)
        if not isinstance(row, dict) or row.get("relation") not in sides:
            raise ValueError("Invalid native H/G branch correspondence")
        relation = row["relation"]
        descendants = set()
        for side in seen:
            ids = [v for key, v in row.items() if re.fullmatch(
                rf"{side}_(?:(?:branch|edge|node|child)(?:_id|_index)?|id)", key.lower())
                and v not in (None, "", ".")]
            if side not in sides[relation]:
                if ids:
                    raise ValueError("Unexpected opposite branch for X1")
                continue
            if not ids or any(type(value) not in (int, str) for value in ids):
                raise ValueError(f"Missing {side.upper()} branch identity")
            resolved = {labels[side].get(str(value).strip()) for value in ids}
            if None in resolved or len(resolved) != 1:
                raise ValueError(f"Unknown or inconsistent {side.upper()} branch: {ids}")
            clade = resolved.pop()
            if clade in seen[side]:
                raise ValueError(f"Duplicate {side.upper()} branch")
            other = "g" if side == "h" else "h"
            if relation != "exact_descendants" and (clade not in branches[side] or clade in branches[other]):
                raise ValueError("A root or shared branch cannot be X1-only")
            seen[side].add(clade)
            descendants.add(clade)
        if len(descendants) != 1:
            raise ValueError("Linked H and G branches must have identical descendants")
    # The root, if present, is an extra exact link. It cannot stand in for a branch.
    if any(not branches[side] <= seen[side] for side in seen):
        raise ValueError("Incomplete branch correspondence for H and G")


def endpoint_column(fields, role, alias):
    # Counts and other ancillary columns do not identify species nodes.
    pattern = rf"(?:{role}(?:_species)?|{alias}_species)(?:_(?:node|branch|edge))?(?:_id|_index)?"
    matches = [name for name in fields if re.fullmatch(pattern, name.lower())]
    if len(matches) != 1:
        raise ValueError(f"Expected one {role} species endpoint column")
    return matches[0]


def check_events(path, species_tree, species=None, native=None):
    if species is None:
        species = {}
        tree_signature(species_tree, species)
    with open_text(path) as stream:
        events = csv.DictReader(stream, delimiter="\t")
        fields = events.fieldnames or []
        event_columns = [k for k in fields if k.lower() in {"event", "kind", "event_type", "type", "event_kind", "event_code"}]
        donor = endpoint_column(fields, "donor", "from")
        recipient = endpoint_column(fields, "recipient", "to")
        if len(event_columns) != 1 or len(set(fields)) != len(fields):
            raise ValueError("Invalid event table header")
        event, = event_columns
        for row in events:
            if None in row or None in row.values() or row[event].strip() in ("", "."):
                raise ValueError("Incomplete event row")
            check_status(row, path, row=True)
            if native is not None:
                entry = native.pop(row["event_id"])
                if any(row[k] != entry.get(k, "") for k in ("lower_node", "upper_node", "donor_node", "recipient_node")):
                    raise ValueError("Native event table disagrees with the history")
            if row[event].strip().upper() in {"T", "T1", "T2", "TRANSFER"}:
                direction = set()
                for field in (donor, recipient):
                    endpoint = row[field].strip()
                    if endpoint.isdecimal():
                        endpoint = str(int(endpoint))
                    if endpoint not in species:
                        raise ValueError(f"Transfer refers to an unknown species node: {endpoint}")
                    direction.add(species[endpoint])
                if len(direction) != 2:
                    raise ValueError("Missing transfer direction")
    if native:
        raise ValueError("Missing native event rows")


def check_history(path, suffix, run_file, observed, binding):
    receipt = read_json(path / "history.completed.json")
    check_replay(receipt, binding)
    files = receipt.get("files")
    required = {f"history.{name}{suffix}" for name in ("latent_tree.nwk", "events.tsv", "reconciliation.json")}
    if (receipt.get("history_status") != "available" or receipt.get("inference_status") != "success"
            or not isinstance(files, dict) or not required <= files.keys()):
        raise ValueError("Missing completed native history or file hashes")
    for name, checksum in files.items():
        if Path(name).name != name or digest(path / name) != checksum:
            raise ValueError(f"Invalid history digest: {name}")

    history = read_json(path / ("history.reconciliation.json" + suffix))
    check_replay(history, binding, "provenance")
    rows = history.get("annotations", {}).get("branch_correspondence", {}).get("rows")
    labels = {"h": {}, "g": {}}
    latent = tree_signature(read_tree(path / ("history.latent_tree.nwk" + suffix)), labels["h"])
    gene = tree_signature(read_tree(observed), labels["g"])
    species_tree = read_tree(run_file.parent / "species.nwk")
    species = tree_signature(species_tree)
    for name, signature in (("H", latent), ("G", gene), ("S", species)):
        if name in history:
            check_tree_record(history[name], signature, lengths=name == "G")
    native = None
    if "trees" in history or history.get("kind") == "reconciliation_document":
        rows, native = native_correspondence(history, rows, {"H": latent, "G": gene, "S": species}, labels)
    check_correspondence(rows, latent, gene, labels, path)
    check_events(path / ("history.events.tsv" + suffix), species_tree, labels.get("s"), native)


def check_support(path, expected, seed, roots, binding):
    result = read_json(path, support=True)
    outputs = result.get("outputs", {})
    if not isinstance(outputs, dict):
        raise ValueError(f"Missing support outputs in {path}")
    sampling = outputs.get("support_sampling", {})
    events = outputs.get("observable_event_support", {})
    for section in (result.get("summary", {}), sampling, events,
                    result.get("support", {}), outputs.get("observable_loss_support", {})):
        if not isinstance(section, dict):
            raise ValueError(f"Invalid support section in {path}")
    # In an analytically empty projection no sampling was needed. A
    # truncated sample with zero draws must still fail.
    empty = sampling.get("event_method") == "analytical_empty"
    if empty and (sampling.get("loss_method") != "analytical_empty" or sampling.get("allocation") != "none"
                  or sampling.get("root_allocations") != [] or events.get("calls") != []
                  or sampling.get("loss_denominator") != 0):
        raise ValueError("Conflicting analytically empty support")
    check_replay(result, binding, "source", event_draws=expected, analytical_empty=empty)
    if (result.get("searched") is not False or result.get("refitted") is not False
            or sampling.get("roots") != roots or sampling.get("seed") != seed
            or events.get("kinds") != "DT2X" or events.get("status") != "ok"):
        raise ValueError(f"Missing or inconsistent DTX replay in {path}")
    if (not {"histories_drawn", "draws_requested", "event_denominator"} <= sampling.keys()
            or not {"draws_completed", "draws_requested"} <= events.keys()):
        raise ValueError(f"Expected {expected} completed support draws in {path}")


def record_verified(contract, verify, *, output_sources=None, prepare=None):
    """Check the actual manifest bytes before the standard atomic publication."""
    import artifact_provenance as provenance

    with provenance.artifact_manifest_lock(contract):
        failure = provenance.output_fasta_contract_failure(contract)
        if failure:
            raise ValueError(failure)
        payload = provenance.build_contract(contract, include_diagnostics=True, output_sources=output_sources)
        verify(payload)
        if contract.manifest.exists():
            previous = provenance.load_manifest(contract.manifest)
            if provenance.contract_comparison_payload(previous) == provenance.contract_comparison_payload(payload):
                if prepare:
                    prepare(None)
                return payload
        attempt = os.environ.get("GG_OBSERVATION_ATTEMPT_DIR")
        if attempt:
            payload["diagnostics"]["observation_attempt_id"] = Path(attempt).name
        if prepare:
            prepare(payload)
        provenance.write_manifest_atomic(contract.manifest, payload)
        if attempt:
            from workflow_observation import record_contract_result

            record_contract_result(contract, 0)
        return payload


def tree_stage(argv):
    """Carry producer digests across IQ-TREE, rooting and optional query extraction."""
    import artifact_provenance as provenance

    parser = argparse.ArgumentParser()
    parser.add_argument("--publish", type=int, choices=(0, 1), required=True)
    parser.add_argument("--expect", action="append", default=[])
    parser.add_argument("--absent", type=Path, action="append", default=[])
    parser.add_argument("--take", nargs="+", required=True)
    parser.add_argument("--contract", nargs=argparse.REMAINDER, required=True)
    args = parser.parse_args(argv)
    contract = provenance.build_parser().parse_args(["record", *args.contract])

    def verify(payload):
        # Compare the actual bytes about to be recorded, under the manifest
        # lock. Never certify a later input for an earlier search.
        recorded = {item["label"]: item.get("sha256") for side in ("inputs", "outputs") for item in payload[side]}
        for path in args.absent:
            if path.exists() or path.is_symlink():
                raise ValueError(f"Unexpected input during {contract.step} publication: {path}")
        for pair in args.expect:
            label, checksum = pair.split("=", 1)
            if not checksum or recorded.get(label) != checksum:
                raise ValueError(f"{label} changed during {contract.step} publication. Retry the family.")

    if args.publish:
        payload = record_verified(contract, verify)
    else:
        # The shared checker already validated the cache. Take the digest
        # from that producer receipt, never by re-hashing a later live tree.
        payload = provenance.load_manifest(contract.manifest)
        verify(payload)
    handoff = {item["label"]: item["sha256"] for item in payload["outputs"]}
    # A cached clade still depends on the query and BLAST table. Carry
    # the producer's input hashes through inference and family publication.
    inputs = {item["label"]: item["sha256"] for item in payload["inputs"]}
    for label, path in provenance.parse_path_pairs(contract.input, "--input"):
        if label in args.take:
            if digest(Path(path)) != inputs[label]:
                raise ValueError(f"{label} changed before {contract.step} handoff")
            handoff[label] = inputs[label]
    print(*(handoff[key] for key in args.take))


def verify_absent_blast(path):
    if path and os.path.lexists(path):
        raise ValueError(f"Unexpected BLAST input after query extraction: {path}")


def verify_results(observed, *, expected=None, draws=None, seed=None):
    """Check the whole native generation before consumption and before family commit."""
    root = observed.parent.parent
    marker = root / "complete.json"
    result, generation = receipt_snapshot(marker)
    if expected is not None and generation != expected:
        raise ValueError("The completed aioi run changed during family processing")
    checked = {marker: generation}
    verify_absent_blast(result.get("absent_blast"))
    for source, checksum in result.get("inputs", {}).items():
        if digest(Path(source)) != checksum:
            raise ValueError(f"Live input changed after aioi: {source}")
    measured = result["support"] != "unmeasured"
    if draws is not None and measured != bool(draws):
        raise ValueError("Unexpected aioi support measurement")
    receipts = {}
    for name in ("fit", "history", "support"):
        if name == "support" and not measured:
            continue
        path = root / f"{name}.gg.json"
        checked[path] = result[name]
        receipt, _ = receipt_snapshot(path, result[name])
        receipts[name] = receipt
        if name != "fit" and receipt["inputs"]["fit"] != result["fit"]:
            raise ValueError(f"The aioi {name} replay belongs to another fit")
        if name == "support":
            settings = receipt["inputs"]
            if ((draws is not None and settings["draws"] != draws)
                    or (seed is not None and settings["seed"] != seed)):
                raise ValueError("Unexpected aioi support draws or seed")
            # Earlier receipts could hash an older replay after validating
            # a newer one. Check the native sampling record itself.
            fit = receipts["fit"]
            suffix = ".gz" if fit["inputs"]["gzip"] else ""
            run_file = root / "fit" / ("fit.run.json" + suffix)
            roots = "fixed" if fit["inputs"]["rooting"] == "fixed" else "mixed"
            check_support(root / name / ("calls.support.json" + suffix), settings["draws"], settings["seed"], roots, {
                "saved_run_path": str(run_file),
                "saved_run_sha256": fit["files"][run_file.name],
                "state_sha256": read_json(run_file, deferred_support=True)["reconciliation_state_sha256"],
            })
        files = inventory(root / name)
        if name == "fit":
            tree_digest = receipt["files"][observed.name]
            if files.get(observed.name) != tree_digest:
                raise ValueError("The observed tree changed after aioi verification. Retry the family.")
        if files != receipt["files"]:
            raise ValueError(f"The aioi {name} files changed after verification")
    verify_receipts(checked)
    return generation, tree_digest


@contextmanager
def workspace_lock(root):
    """Serialize namespace changes across array tasks and both backends."""
    root.mkdir(parents=True, exist_ok=True)
    fd = os.open(root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)


def reserve_legacy_workspace(root, family):
    # The normal run-lock directory makes the root nonempty before releasing
    # the initialization lock. No additional marker is needed for GeneRax.
    with workspace_lock(root):
        if any(os.path.lexists(path) for path in (
            root / ".gg_aioi.json", root / f".aioi-{family}.pending", root.parent / "aioi" / root.name / family
        )):
            raise ValueError("Found aioi outputs or pending recovery. Use a separate workspace for GeneRax.")
        (root / ".gg_run_locks").mkdir(exist_ok=True)


def prepare_workspace(root, family, *inputs):
    """Reserve a clean family output namespace before the shell can clean or write it."""
    if not family or family.startswith(".") or "/" in family or "\\" in family:
        raise ValueError(f"Unsafe aioi family ID: {family!r}")
    native = root.parent / "aioi" / root.name
    marker = root / ".gg_aioi.json"
    for path in (root, root.parent / "aioi", native, native / family, marker):
        if path.is_symlink():
            raise ValueError(f"Redirected aioi workspace: {path}")
    separate_paths(inputs, root, native)
    identity = {"backend": "aioi", "family_root": str(root.resolve()), "native_root": str(native.resolve())}
    with workspace_lock(root):
        if marker.exists():
            if not marker.is_file() or marker.stat().st_nlink != 1 or read_json(marker) != identity:
                raise ValueError(f"Invalid aioi workspace identity. Use a separate workspace: {marker}")
        else:
            if any(root.iterdir()) or (native.exists() and any(native.iterdir())):
                if (root / f".aioi-{family}.pending").exists():
                    raise ValueError(f"Unowned aioi recovery journal. Use a separate workspace: {root}")
                if (root / "rooted_tree" / f"{family}_root.nwk").exists():
                    raise ValueError(f"Untracked rooted_tree output. Use a separate workspace: {root}")
                raise ValueError(f"Existing family outputs. Use a separate workspace for aioi: {root}")
            write_json(marker, identity)
        for path in root.iterdir():
            if path.is_symlink():
                raise ValueError(f"Redirected family path: {path}")


def publication_targets(root, family):
    return (root / "rooted_tree" / f"{family}_root.nwk",
            root / "artifact_provenance" / f"{family}.aioi_tree.json")


def guard_tree_readers(root, scratch):
    """Keep GRAMPA on its store reader even if .gg_store is lost mid-install."""
    # Its raw-copy fallback runs only when BOTH recognized directories are
    # absent. Reserve the second name only during publication. Never open a
    # legacy archive as a guard or write store metadata into it.
    guard = root / ".gg_archives"
    if not (root / ".gg_store").is_dir():
        raise ValueError("Missing family state before tree publication")
    if not os.path.lexists(guard):
        staged = scratch / "guard"
        staged.mkdir()
        (staged / ".aioi-publication").mkdir()
        staged.rename(guard)
    elif (guard.is_symlink() or not (guard / ".aioi-publication").is_dir()
          or {item.name for item in guard.iterdir()} != {".aioi-publication"}):
        raise ValueError(f"Unexpected legacy archive during tree publication: {guard}")


def published_digest(path):
    if path.is_symlink() or path.parent.is_symlink() or (path.exists() and (
            not path.is_file() or path.stat().st_nlink != 1)):
        raise ValueError(f"Redirected family output: {path}")
    return digest(path) if path.exists() else None


def check_tree_owner(root, family):
    """Never let legacy rebuild policy claim another producer's genome tree."""
    tree, manifest = publication_targets(root, family)
    if published_digest(manifest) is None:
        if published_digest(tree) is not None:
            raise ValueError(f"Untracked rooted_tree output. Use a separate workspace: {tree}")
        return
    record = read_json(manifest)
    outputs = record.get("outputs", [])
    if (record.get("step") != "aioi_tree" or record.get("family_id") != family
            or len(outputs) != 1 or outputs[0].get("label") != "rooted_tree"
            or outputs[0].get("scope") != "logical" or outputs[0].get("path") != str(tree.relative_to(root))):
        raise ValueError(f"Unrecognized rooted_tree provenance. Use a separate workspace: {manifest}")


def tree_publication(store, family):
    """Verify the same journal ownership and backup bytes for readers and rollback."""
    root = store.root
    pending = root / f".aioi-{family}.pending"
    if pending.is_symlink() or pending.parent != root:
        raise ValueError(f"Invalid tree recovery path: {pending}")
    files = inventory(pending)
    record = read_json(pending / "restore.json")
    state = store.family_observation(family)
    if not state or not state["run_token"] or state["run_token"] != record.get("run_token"):
        raise ValueError("Missing or stale family run token during tree recovery")
    committed = state["status"] == "complete"
    targets = publication_targets(root, family)
    previous, candidate = record.get("previous"), record.get("candidate")
    names = {path.name for path in targets}
    if (not isinstance(previous, dict) or not isinstance(candidate, dict)
            or set(previous) != names or set(candidate) != names
            or any(not isinstance(value, str) or not re.fullmatch("[a-f0-9]{64}", value)
                   for value in candidate.values())):
        raise ValueError("Invalid tree recovery inventory")
    if (files.keys() - names - {"restore.json", "candidate"}
            or any(entry.is_dir() for entry in pending.iterdir())
            or any(files.get(name) != checksum for name, checksum in previous.items())
            or ("candidate" in files and files["candidate"] != candidate[targets[0].name])):
        raise ValueError(f"Tree recovery files changed: {pending}")

    return committed, previous, candidate


def recover_tree(root, family):
    """Finish or undo an interrupted publication under the core's family run lock."""
    import artifact_provenance as provenance
    from gene_family_output_store import GeneFamilyOutputStore

    store = GeneFamilyOutputStore(root, family_filter=family)
    pending = root / f".aioi-{family}.pending"
    targets = publication_targets(root, family)
    committed, previous, candidate = tree_publication(store, family)
    # Check both destinations before touching either. A user may have restored
    # an independent tree or manifest while the interrupted job was down.
    live = {path: published_digest(path) for path in targets}
    for path, checksum in live.items():
        # A collector can run between a successful commit and journal
        # retirement. Verify the actual archived bytes without materializing
        # or overwriting anything. Rollback still requires live destinations.
        if committed and checksum is None:
            with store.open_binary(path.parent.name, path.name) as handle:
                checksum = hashlib.file_digest(handle, "sha256").hexdigest()
        if checksum != candidate[path.name] and (committed or checksum != previous[path.name]):
            raise ValueError(f"Tree recovery refused to overwrite an independent output: {path}")
    with tempfile.TemporaryDirectory(dir=root, prefix=".aioi-") as scratch:
        # Keep the journal intact through both restores for a safe retry.
        for path, checksum in live.items():
            prior = previous[path.name]
            if committed or checksum == prior:
                continue
            copy = Path(scratch) / path.name
            if prior is not None:
                provenance.snapshot_recovery_candidate(pending / path.name, copy)
                if digest(copy) != prior:
                    raise ValueError(f"Backup changed during tree recovery: {path}")
            if published_digest(path) != checksum:
                raise ValueError(f"Destination changed during tree recovery: {path}")
            if prior is None:
                path.unlink()
            else:
                copy.replace(path)
        with workspace_lock(root):
            pending.rename(Path(scratch) / "retired")
            guard = root / ".gg_archives"
            marker = guard / ".aioi-publication"
            if (not guard.is_symlink() and marker.is_dir() and not any(root.glob(".aioi-*.pending"))
                    and {item.name for item in guard.iterdir()} == {marker.name}):
                # Only remove empty directories. An unexpected file must survive recovery.
                marker.rmdir()
                guard.rmdir()
    return committed


def publish_tree(argv):
    """Install G and its manifest, then commit by accepting the family token."""
    import artifact_provenance as provenance
    from gene_family_output_store import GeneFamilyOutputStore, record_family_output_inventory

    parser = argparse.ArgumentParser()
    parser.add_argument("--expected", required=True)
    parser.add_argument("--update", type=int, choices=(0, 1), required=True)
    parser.add_argument("--run-token", required=True)
    parser.add_argument("--draws", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--contract", nargs=argparse.REMAINDER, required=True)
    args = parser.parse_args(argv)
    contract = provenance.build_parser().parse_args(["record", *args.contract])
    root, family = contract.logical_root, contract.family_id
    observed = Path(dict(provenance.parse_path_pairs(contract.input, "--input"))["observed_tree"])
    tree = Path(dict(provenance.parse_path_pairs(contract.output, "--output"))["rooted_tree"])
    verify_generation = partial(verify_results, observed, expected=args.expected, draws=args.draws, seed=args.seed)
    _, tree_digest = verify_generation()

    def verify(payload):
        if any(item["sha256"] != tree_digest for item in payload["inputs"] + payload["outputs"]):
            raise ValueError("Published tree differs from the verified observed tree")

    store = GeneFamilyOutputStore(root, family_filter=family)
    state = store.family_observation(family)
    if not state or state["status"] != "running" or not args.run_token or state["run_token"] != args.run_token:
        raise ValueError("Stale family run token")
    targets = publication_targets(root, family)
    if (tree, contract.manifest) != targets:
        raise ValueError("Unexpected family tree or manifest destination")
    for path in targets:
        if path.is_symlink() or path.parent.is_symlink():
            raise ValueError(f"Redirected family output: {path}")
        record_family_output_inventory(root, family, path)
    if args.update:
        pending = root / f".aioi-{family}.pending"
        if pending.parent != root or pending.exists() or pending.is_symlink():
            raise ValueError(f"Unexpected tree publication: {pending}")
        tree.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root, prefix=".aioi-") as scratch:
            staged = Path(scratch) / "publication"
            staged.mkdir()
            tree_copy = staged / "candidate"
            provenance.snapshot_recovery_candidate(observed, tree_copy)
            if digest(tree_copy) != tree_digest:
                raise ValueError("The observed tree changed during publication")
            previous = {}
            candidate = {tree.name: tree_digest}

            def prepare(payload):
                # Under the manifest lock, bind both old and new bytes before
                # the first replacement. Use the artifact writer's exact encoding.
                check_tree_owner(root, family)
                for path in targets:
                    previous[path.name] = None
                    if path.exists():
                        provenance.snapshot_recovery_candidate(path, staged / path.name)
                        previous[path.name] = digest(staged / path.name)
                if payload is None:
                    candidate[contract.manifest.name] = previous[contract.manifest.name]
                else:
                    preview = Path(scratch) / "manifest"
                    provenance.write_manifest_atomic(preview, payload)
                    candidate[contract.manifest.name] = digest(preview)
                if any(published_digest(path) != previous[path.name] for path in targets):
                    raise ValueError("Family outputs changed during publication")
                write_json(staged / "restore.json", {"run_token": args.run_token,
                                                     "previous": previous, "candidate": candidate})
                with workspace_lock(root):
                    staged.rename(pending)
                    guard_tree_readers(root, Path(scratch))

            record_verified(contract, verify, output_sources={"rooted_tree": str(tree_copy)}, prepare=prepare)
        if (published_digest(tree) != previous[tree.name]
                or published_digest(contract.manifest) != candidate[contract.manifest.name]):
            raise ValueError("Family outputs changed during publication")
        (pending / "candidate").replace(tree)
    else:
        check_tree_owner(root, family)
        candidate = {contract.manifest.name: published_digest(contract.manifest)}
        verify(provenance.load_manifest(contract.manifest))
    # The copy and manifest can take time to install. Revalidate the whole
    # generation after installation, while rollback is still possible.
    verify_generation()
    if (published_digest(tree) != tree_digest
            or published_digest(contract.manifest) != candidate[contract.manifest.name]):
        raise ValueError("Published tree differs from the verified observed tree")
    if not store.mark_family_state(family, "complete", args.run_token, require_running=True):
        raise ValueError("Stale family run token")


def run(args):
    if args.threads < 1 or args.memory_gb < 1 or args.support_draws < 0 or args.support_seed < 0:
        raise ValueError("Invalid aioi resources or support settings")
    root = args.output.absolute()
    sources = {"species.nwk": args.species_tree, "initial.nwk": args.gene_tree, "alignment.fa": args.alignment}
    live = [*sources.values(), args.source_alignment, args.species_map_tsv, Path(__file__)]
    if args.record_fit:
        import artifact_provenance as provenance

        contract = provenance.build_parser().parse_args(["record", *args.record_fit])
        declared = {label: Path(path) for label, path in provenance.parse_path_pairs(contract.input, "--input")}
        live.extend(declared.values())
    separate_paths(live, root)
    # Capture before parsing, including the unconverted alignment and parser
    # inputs that are not themselves part of the four staged replay files.
    original = {path: digest(path) for path in dict.fromkeys(Path(item) for item in live if item)}
    if args.record_fit and (args.source_alignment != declared["alignment"]
                            or args.alignment_digests != [original[declared["alignment"]], original[args.alignment]]):
        raise ValueError("Source or prepared alignment changed after conversion. Retry the family.")
    if args.record_fit and (args.gene_tree != declared["initial_tree"]
                            or args.initial_tree_digest != original[args.gene_tree]):
        raise ValueError("The initial tree changed after its producer verified it. Retry the family.")
    if args.record_fit and original[args.species_tree] != original[declared["species_tree"]]:
        raise ValueError("Shared species tree changed after pruning. Retry with the original selection.")
    if args.species_map_digest and original[Path(args.species_map_tsv)] != args.species_map_digest:
        raise ValueError("Species map changed after NWKIT rooting. Retry the family.")
    if args.record_fit:
        for label, expected in (("query", args.query_digest), ("query_fasta", args.query_fasta_digest),
                                ("query_blast", args.blast_digest)):
            if label in declared and original[declared[label]] != expected:
                raise ValueError(f"{label} changed after seed selection. Retry the family.")
        verify_absent_blast(args.absent_blast)
    # The analysis alignment may be compressed CDS while inference uses
    # translated protein. Keep the original bytes for all later consumers.
    if args.source_alignment and original[args.source_alignment] != original[args.alignment]:
        suffix = ".gz" if args.source_alignment.suffix == ".gz" else ""
        sources["source.fa" + suffix] = args.source_alignment
    if args.species_map_tsv:
        suffix = ".gz" if Path(args.species_map_tsv).suffix == ".gz" else ""
        sources["species_map.tsv" + suffix] = Path(args.species_map_tsv)
    species = tree_tips(args.species_tree)
    if args.support_draws and 2 * len(species) - 1 > 2048:
        raise ValueError("DTLX support requires <=2048 species nodes. Set aioi_support_draws=0 to omit it.")
    genes = alignment_ids(args.alignment)
    if set(genes) != tree_tips(args.gene_tree, rooted=args.rooting == "fixed"):
        raise ValueError("Alignment and initial gene-tree tips differ")
    labels = mapping(args, genes, species)
    suffix = ".gz" if args.gzip else ""
    flags = ["--gzip"] if args.gzip else []
    memory = ["--memory-limit", f"{args.memory_gb}GiB"]
    rooting = {"all": [], "fixed": ["--root-search", "fixed"]}[args.rooting]
    support_roots = "fixed" if args.rooting == "fixed" else "mixed"
    fit = root / "fit"
    run_file = fit / ("fit.run.json" + suffix)
    observed = fit / ("fit.gene_tree.nwk" + suffix)
    fit_inputs = {
        "directory": str(fit), "aioi": tool_identity("aioi"), "model": args.model, "datatype": args.datatype,
        "implementation": original[Path(__file__)], "nwkit_identity": args.nwkit_identity,
        "reconciliation": "DTLX", "seed": 0, "rooting": args.rooting, "gzip": args.gzip,
        "sources": {name: original[path] for name, path in sources.items()},
        "mapping_sha256": hashlib.sha256(labels.encode()).hexdigest(),
    }

    def infer(path):
        path.mkdir()
        for name, source in sources.items():
            shutil.copyfile(source, path / name)
            if digest(path / name) != fit_inputs["sources"][name]:
                raise ValueError(f"Changed input during staging: {source}")
        (path / "mapping.tsv").write_text(labels)
        invoke("aioi", "infer", "--species-tree", path / "species.nwk", "--gene-tree", path / "initial.nwk",
               "--alignment", path / "alignment.fa", "--mapping", path / "mapping.tsv",
               "--datatype", args.datatype, "--model", args.model, "--reconciliation", "DTLX",
               "--support-draws", 0, "--seed", 0, "--threads", args.threads,
               "--prefix", path / "fit", *rooting, *memory, *flags)
        if args.gzip:
            with open_text(observed) as source, (path / "observed.nwk").open("x") as target:
                shutil.copyfileobj(source, target)

    with production(root):
        receipt = root / "fit.gg.json"
        if args.stale_policy == "stop" and receipt.exists() and read_json(receipt)["inputs"] != fit_inputs:
            raise ValueError("Changed aioi fit inputs. Use artifact_stale_policy=rebuild to regenerate.")
        begin_update(root, {"fit": "fit", "history": "history", "support": "support"})
        binding = {"saved_run_path": str(run_file)}

        def validate_fit(path):
            binding["state_sha256"] = check_fit(run_file, fit_inputs, observed, genes)

        # The native run binds only four replay files. Bind the staged CDS
        # and parser map too, using the exact inventory accepted by stage.
        fitted = stage(fit, fit_inputs, infer, force=args.force_fit, validate=validate_fit,
                       expected_files=fit_inputs["sources"])
        binding["saved_run_sha256"] = fitted["files"][run_file.name]
        replay = {"fit": receipt_digest(receipt, fitted)}

        def verify_replay():
            if digest(receipt) != replay["fit"] or inventory(fit) != fitted["files"]:
                raise ValueError("Fit or original inputs changed during replay")

        def history(path):
            path.mkdir()
            invoke("aioi", "reconcile", "--run", run_file, "--prefix", path / "history", *flags)
            verify_replay()

        reconciled = stage(root / "history", replay, history, force=args.force_fit,
                           validate=lambda path: check_history(path, suffix, run_file, observed, binding))
        result = {**replay, "history": receipt_digest(root / "history.gg.json", reconciled), "support": "unmeasured"}

        def support(path):
            path.mkdir()
            invoke("aioi", "support", "--run", run_file, "--prefix", path / "calls", "--event-support", "dtx",
                   "--support-draws", args.support_draws, "--support-seed", args.support_seed,
                   "--support-roots", support_roots, *memory, *flags)

        def verify_family():
            verify_replay()
            verify_absent_blast(args.absent_blast)
            if (digest(root / "history.gg.json") != result["history"]
                    or inventory(root / "history") != reconciled["files"]):
                raise ValueError("History changed during support replay")
            for path, checksum in original.items():
                if digest(path) != checksum:
                    raise ValueError(f"Live input changed during aioi: {path}")

        def validate_support(path):
            check_support(path / ("calls.support.json" + suffix), args.support_draws,
                          args.support_seed, support_roots, binding)
            verify_family()

        # Support may be interrupted without running exception handlers. Its
        # retry must see the new fit and history under the new contract.
        if args.record_fit:
            def verify_fit(payload):
                recorded = {item["label"]: item["sha256"] for item in payload["inputs"]}
                if recorded != {label: original[path] for label, path in declared.items()}:
                    raise ValueError("Live input changed while recording aioi provenance")
                verify_family()

            record_verified(contract, verify_fit)
            result["inputs"] = {str(path.absolute()): original[path] for path in declared.values()}
            result["inputs"][str(contract.manifest.absolute())] = digest(contract.manifest)
            if args.absent_blast:
                result["absent_blast"] = str(args.absent_blast.absolute())
        if args.support_draws:
            sampled = stage(root / "support", {
                **replay, "draws": args.support_draws, "seed": args.support_seed,
                "events": "dtx", "roots": support_roots,
            }, support, force=args.force_fit, validate=validate_support)
            result["support"] = receipt_digest(root / "support.gg.json", sampled)
        verify_family()
        marker = root / "complete.json"
        generation = write_json(marker, result, return_digest=bool(args.record_fit))
        if args.record_fit:
            print(generation)
        else:
            print(f"aioi DTLX complete: {marker}")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("species-tree", "gene-tree", "alignment", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--source-alignment", type=Path, help="Original alignment before decompression or translation")
    parser.add_argument("--initial-tree-digest")
    parser.add_argument("--alignment-digests", nargs=2, metavar=("SOURCE_SHA256", "PREPARED_SHA256"))
    for key in ("threads", "memory-gb", "support-draws", "support-seed"):
        parser.add_argument("--" + key, type=int, required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--datatype", choices=("aa", "dna"), required=True)
    parser.add_argument("--rooting", choices=("fixed", "all"), required=True)
    parser.add_argument("--gzip", type=int, choices=(0, 1), required=True)
    parser.add_argument("--stale-policy", choices=("stop", "rebuild"), default="stop")
    parser.add_argument("--nwkit-identity")
    parser.add_argument("--force-fit", action="store_true", help="Rebuild a stale core artifact and its replays")
    parser.add_argument("--species-parser", default="extended-taxonomic")
    parser.add_argument("--species-regex")
    parser.add_argument("--species-map-tsv")
    parser.add_argument("--species-map-digest")
    parser.add_argument("--query-digest")
    parser.add_argument("--query-fasta-digest")
    blast = parser.add_mutually_exclusive_group()
    blast.add_argument("--blast-digest")
    blast.add_argument("--absent-blast", type=Path)
    parser.add_argument("--record-fit", nargs=argparse.REMAINDER, help="Core artifact_provenance.py record arguments")
    return parser.parse_args(argv)


if __name__ == "__main__":
    try:
        if sys.argv[1:2] == ["prepare-workspace"]:
            prepare_workspace(Path(sys.argv[2]), *sys.argv[3:])
        elif sys.argv[1:2] == ["reserve-legacy"]:
            reserve_legacy_workspace(Path(sys.argv[2]), sys.argv[3])
        elif sys.argv[1:2] == ["tree-stage"]:
            tree_stage(sys.argv[2:])
        elif sys.argv[1:2] == ["verify"]:
            print(verify_results(Path(sys.argv[2]), draws=int(sys.argv[3]),
                                 seed=int(sys.argv[4]) if len(sys.argv) > 4 else None,
                                 expected=sys.argv[5] if len(sys.argv) > 5 else None)[0])
        elif sys.argv[1:2] == ["publish-tree"]:
            publish_tree(sys.argv[2:])
        elif sys.argv[1:2] == ["recover-tree"]:
            print("complete" if recover_tree(Path(sys.argv[2]), sys.argv[3]) else "restored")
        else:
            run(parse_args())
    except (ValueError, KeyError, OSError, RuntimeError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"aioi failed: {error}") from error
