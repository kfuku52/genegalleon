"""Retire private gene-model work after the last successful input-generation phase.

Only publications made under a new, opted-in plan are eligible. Never infer
ownership from a directory name, recursively remove a tree or follow a link.
"""
import argparse
import hashlib
import json
import os
import stat
from pathlib import Path

if __package__:
    from .input_generation_array_state import atomic_json, digest
    from .shared_namespace_lock import parent_exclusive_owner
else:
    from input_generation_array_state import atomic_json, digest
    from shared_namespace_lock import parent_exclusive_owner


WORK = ".gg-work-v1"
PRODUCTS = ".gg-products.json.gz"
KINDS = ("rescue", "refinement")
RESCUE_STAGES = {"prepared", "synteny", "oriongeno_protein_search", "miniprot_predictions", "native_split_candidates"}
REFINEMENT_STAGES = {"catalog_index", "catalog_index_final", "correspondence", "selection_initial", "selection_final"}
WORKER_FILES = {
    "genome.unique.gff", "genome_prediction_query_mapping.tsv", "genome_query_mapping.tsv",
    "genome_search_inputs.jsonl.gz", "genome_search_nomination.json", "local_search_inputs.jsonl.gz",
    "intervals.zip", "candidates.json", "architecture_projections.json", "model_repair_candidates.json",
    "oriongeno_candidates.json", "split_model_candidates.json", "miniprot_checkpoint.json",
    "raw_validation_memo.json", "search_inputs.json",
}
WORKER_DIRS = {"model_store", "model_repair_search", "native_genomewide_search", "native_genomewide_transfer"}


def roots():
    return {kind: Path(path) for kind in KINDS if (path := os.environ.get("GG_PRUNE_" + kind.upper()))}


def require(ok, path):
    if not ok:
        raise ValueError(f"Unsafe or changed gene-model publication: {path}")


def regular(path):
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode) and path.resolve() == path, path)
    return [info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns]


def read(path):
    regular(path)
    return json.loads(path.read_bytes())


def relative(name):
    path = Path(name)
    require(path.parts and not path.is_absolute() and ".." not in path.parts and str(path) == name, name)
    return path


def disposable(kind, stage, name):
    parts = relative(stage).parts
    member = relative(name)
    if member.name in {"receipt.json", "performance.json", "summary.json", "excluded_loci.jsonl", "short_cds.tsv"}:
        return False
    if kind == "refinement":
        return stage in REFINEMENT_STAGES or (len(parts) == 2 and parts[0] in {"catalog", "predictions"})
    if len(parts) != 2:
        return False
    if parts[0] == "rescued":
        return name in WORKER_FILES or member.parts[0] in WORKER_DIRS
    return parts[0] in RESCUE_STAGES


def check_writable(root):
    if os.path.lexists(root / PRODUCTS):
        raise ValueError(f"Gene-model work was retired in {root}. Use new output directories for recomputation.")


def owner(root, kind):
    plan = root / "plan.json"
    regular(plan)
    return {"kind": kind, "plan": digest(plan), "roots": {k: str(v) for k, v in roots().items()}}


def begin(root, kind):
    """Called only by the creator of a new frozen plan, never on resume."""
    if roots().get(kind) != root or root.resolve() != root:
        return
    directory = root / WORK
    directory.mkdir(mode=0o700)
    atomic_json(directory / "owner.json", owner(root, kind), immutable=True)


def record_path(root, stage):
    return root / WORK / (hashlib.sha256(stage.encode()).hexdigest() + ".json")


def record(root, stage, files):
    """Remember only files hashed by the builder, while its publisher lock is held."""
    kind = next((k for k, path in roots().items() if path == root), None)
    if not kind or not (root / WORK / "owner.json").is_file():
        return
    stage = str(stage)
    members = [name for name in files if disposable(kind, stage, name)]
    products = {"rescue": {"augmented", "qc_report"}, "refinement": {"effective"}}
    if not members and stage not in products[kind]:
        return
    directory = root / stage
    receipt = directory / "receipt.json"
    regular(receipt)
    require((root / WORK).resolve() == root / WORK, root)
    # Downstream workers can hard-link Miniprot files and thereby change ctime.
    atomic_json(record_path(root, stage), {"stage": stage, "receipt": digest(receipt),
                                          "files": {name: regular(directory / name) for name in members}})


def verify_product(root, stage, plan_sha, required):
    directory = root / stage
    published = read(record_path(root, stage))
    regular(directory / "receipt.json")
    require(published["stage"] == stage and digest(directory / "receipt.json") == published["receipt"], directory)
    receipt = read(directory / "receipt.json")
    require(receipt["key"]["plan"] == plan_sha and required <= receipt["files"].keys(), directory)
    for name, expected in receipt["files"].items():
        path = directory / relative(name)
        regular(path)
        require(digest(path) == expected, path)
    return receipt


def verify_results(root, kind, plan_sha):
    if kind == "refinement":
        plan = read(root / "plan.json")
        request = plan["request"]
        assemblies = request.get("transcriptome_sources", {})
        required = {"summary.json"}
        if assemblies:
            required.add("sequence/inputs.tsv")
        if not assemblies or set(request.get("target_species", plan["species"])) - assemblies.keys():
            required.add("inputs.tsv")
        verify_product(root, "effective", plan_sha, required)
        return
    augmented = verify_product(root, "augmented", plan_sha, {"inputs.tsv"})
    for name, expected in augmented["key"]["rescue_receipts"].items():
        path = root / "rescued" / relative(name) / "receipt.json"
        regular(path)
        require(digest(path) == expected, path)
    qc = verify_product(root, "qc_report", plan_sha, {"before_after.tsv"})
    require(qc["key"]["augmented"] == digest(root / "augmented/receipt.json")
            and qc["key"]["inputs"] == augmented["files"]["inputs.tsv"], root)


def inventory(root, kind, protected):
    directory = root / WORK
    metadata = read(directory / "owner.json")
    require(metadata == owner(root, kind), root)
    verify_results(root, kind, metadata["plan"])
    stages = []
    for path in sorted(directory.glob("*.json")):
        if path.name == "owner.json":
            continue
        row = read(path)
        stage = row["stage"]
        dest = root / relative(stage)
        require(path == record_path(root, stage), path)
        receipt = dest / "receipt.json"
        files = read(receipt)["files"]
        require(digest(receipt) == row["receipt"], receipt)
        for name, stamp in row["files"].items():
            member = dest / relative(name)
            require(name in files and disposable(kind, stage, name), member)
            current = regular(member)
            require(current[:3] == stamp[:3], member)
            if current != stamp:  # hard link or an edit with a restored timestamp
                require(digest(member) == files[name], member)
            require(not any(member == p or p in member.parents or member in p.parents for p in protected), member)
        stages.append(row)
    return {**metadata, "stages": stages}


def unlink(root, path, stamp):
    # Resolve every component without symlinks even if a directory changed
    # between the all-roots preflight and this unlink. Never remove siblings.
    flags = os.O_DIRECTORY | os.O_NOFOLLOW | os.O_RDONLY
    fd = os.open(root, flags)
    try:
        for part in path.parent.parts:
            child = os.open(part, flags, dir_fd=fd)
            os.close(fd)
            fd = child
        info = os.stat(path.name, dir_fd=fd, follow_symlinks=False)
        require(stat.S_ISREG(info.st_mode) and [info.st_ino, info.st_size, info.st_mtime_ns] == stamp[:3], root / path)
        os.unlink(path.name, dir_fd=fd)
    finally:
        os.close(fd)


def finish(tokens, protected):
    configured = roots()
    # A legacy root, a retained run or a different phase configuration is
    # never retroactively adopted, even when it has perfectly valid receipts.
    if not configured or not all((r / WORK / "owner.json").is_file() for r in configured.values()):
        print("No complete set of newly managed gene-model plans. Retaining existing work.")
        return
    for kind, root in configured.items():
        require(root.is_absolute() and root.resolve() == root and root != Path("/"), root)
        require(all(root != p and root not in p.parents for k, p in configured.items() if k != kind), root)
        lock = parent_exclusive_owner(root / ".array-phase.lock")
        require(lock and lock["token"] == tokens.get(kind), root)
    if len(configured) == 2:
        request = read(configured["refinement"] / "plan.json")["request"]
        if request.get("rescue_output") != str(configured["rescue"]):
            print("Separate refinement input. Retaining work for the independent plans.")
            return
    # Check *both* final products and every candidate before the first unlink.
    reports = {root: inventory(root, kind, protected) for kind, root in configured.items()}
    for root, report in reports.items():
        atomic_json(root / PRODUCTS, report, immutable=True)
    for root, report in reports.items():
        count = 0
        for row in report["stages"]:
            for name, stamp in row["files"].items():
                unlink(root, Path(row["stage"]) / name, stamp)
                count += 1
            record_path(root, row["stage"]).unlink()
        (root / WORK / "owner.json").unlink()
        if not any((root / WORK).iterdir()):
            (root / WORK).rmdir()
        print(f"Retired {count} gene-model intermediate files in {root}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protect", nargs="*", default=[])
    args = parser.parse_args()
    finish({k: os.environ.get("GG_PRUNE_TOKEN_" + k.upper()) for k in KINDS},
           {Path(p).resolve() for p in args.protect if p})
