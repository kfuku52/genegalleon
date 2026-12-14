"""Immutable array plans and verified, atomic per-worker completion receipts."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import stat
import tempfile
from pathlib import Path

if __package__:
    from .filesystem_io import gzip_text_writer
    from .performance_metrics import count
else:
    from filesystem_io import gzip_text_writer
    from performance_metrics import count


def _stat_identity(info):
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)


def digest(path):
    return digest_with_small_content(path)[0]


def digest_with_small_content(path):
    """Return the digest and, for a single-buffer read, the verified bytes."""
    result = hashlib.sha256()
    content = None
    with os.fdopen(os.open(path, os.O_RDONLY | os.O_NONBLOCK), "rb") as handle:
        before = os.fstat(handle.fileno())
        if not stat.S_ISREG(before.st_mode):
            raise ValueError("Expected a regular file for hashing: " + str(path))
        # Reuse a bounded buffer on multi-GiB SIFs. Small provenance inputs
        # need only their own size, and even an empty file must be read to EOF.
        buffer = memoryview(bytearray(min(1024 * 1024, max(1, before.st_size))))
        while size := handle.readinto(buffer):
            result.update(buffer[:size])
            content = buffer if size == before.st_size else None
            count("sha256_bytes", size)
        after = os.fstat(handle.fileno())
        current = os.stat(path)
        if _stat_identity(before) != _stat_identity(after) or _stat_identity(before) != _stat_identity(current):
            raise OSError("File changed while hashing: " + str(path))
    count("sha256_reads")
    return result.hexdigest(), content


class FreshDigestBatch:
    """One fresh verification boundary; never persisted or reused after writes.

    Stat identities fence full content reads, rather than authorizing a saved
    checksum. Call check before accepting/publishing any result from the batch.
    """

    def __init__(self, *, scoped_reads=False):
        self.paths = {}
        self.hashes = {}
        # Scoped callers explicitly check the full batch before accepting outputs.
        self.scoped_reads = scoped_reads

    def _check_paths(self, paths):
        for path in paths:
            identity, target = self.paths[path]
            if (_stat_identity(os.stat(path)) != identity
                    or str(Path(path).resolve(strict=True)) != target):
                raise OSError("File changed while hashing: " + path)

    def check(self):
        self._check_paths(self.paths)

    def _hash(self, path):
        identity, target = self.paths[path]
        if identity not in self.hashes:
            self.hashes[identity] = digest(target)
        return self.hashes[identity]

    def read(self, paths, *, expected=None):
        """Hash requested members, stopping at the first incorrect expected hash."""
        paths = list(dict.fromkeys(str(path) for path in paths))
        if self.scoped_reads:
            self._check_paths(path for path in paths if path in self.paths)
        else:
            self.check()
        for path in paths:
            if path not in self.paths:
                self.paths[path] = (_stat_identity(os.stat(path)), str(Path(path).resolve(strict=True)))
        result = {}
        for path in paths:
            result[path] = self._hash(path)
            if expected is not None and result[path] != expected[path]:
                raise ValueError("File hash mismatch: " + path)
        if self.scoped_reads:
            self._check_paths(paths)
        else:
            self.check()
        return result


def digest_paths(paths):
    """Hash each physical file once within one fresh verification boundary."""
    return FreshDigestBatch().read(paths)


def _write_json_stream(handle, value):
    """Keep the legacy JSON bytes without materializing the whole document."""
    limit = 1024 * 1024
    chunks, size = [], 0
    for chunk in json.JSONEncoder(sort_keys=True, indent=2).iterencode(value):
        if size + len(chunk) > limit:
            if chunks:
                handle.write("".join(chunks))
                chunks, size = [], 0
            if len(chunk) > limit:
                for start in range(0, len(chunk), limit):
                    handle.write(chunk[start:start + limit])
                continue
        chunks.append(chunk)
        size += len(chunk)
    if chunks:
        handle.write("".join(chunks))
    handle.write("\n")


def _same_text(left, right, compressed=False):
    # read_text previously accepted equivalent CRLF/CR input. Compare decoded
    # universal-newline text in bounded blocks to preserve that contract.
    opener = gzip.open if compressed else open
    with opener(left, 'rt', encoding='utf-8') as a, opener(right, 'rt', encoding='utf-8') as b:
        while True:
            first, second = a.read(1024 * 1024), b.read(1024 * 1024)
            if first != second:
                return False
            if not first:
                return True


def atomic_json(path, value, immutable=False):
    path = Path(path)
    compressed = path.suffix == '.gz'
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent, delete=False) as handle:
            temporary = Path(handle.name)
            if compressed:
                with gzip_text_writer(temporary) as gzip_handle:
                    _write_json_stream(gzip_handle, value)
            else:
                _write_json_stream(handle, value)
        if immutable:
            try:
                os.link(temporary, path)
            except FileExistsError:
                if not _same_text(path, temporary, compressed=compressed):
                    raise ValueError("Plan already exists with different inputs; use a new output workspace: " + str(path)) from None
        else:
            os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def safe_component(value):
    return (isinstance(value, str) and bool(value) and not value.startswith(".")
            and not any(char in value for char in ("/", "\\"))
            and not any(ord(char) < 32 or ord(char) == 127 for char in value))


def load_plan(path):
    return parse_plan(Path(path).read_text())


def parse_plan(payload):
    plan = json.loads(payload)
    tasks = plan["tasks"]
    species = [task["species_prefix"] for task in tasks]
    if any(not safe_component(name) for name in species):
        raise ValueError("Task species prefixes must be safe, non-hidden filename components")
    if not tasks or len(set(species)) != len(tasks) or plan["task_count"] != len(tasks):
        raise ValueError("Invalid task plan: empty tasks, duplicate species, or inconsistent count")
    return plan


def receipt_path(plan, index):
    return Path(str(plan) + ".completed") / (str(index) + ".json")


def namespace_path(path, namespace_root=None):
    """Resolve a donor's saved /workspace paths in that donor's own mount."""
    path = Path(path)
    virtual = Path("/workspace")
    if namespace_root is not None and (path == virtual or virtual in path.parents):
        relative = path.relative_to(virtual)
        if ".." in relative.parts:
            raise ValueError("Saved workspace path contains parent traversal")
        return Path(namespace_root) / relative
    return path


def read_verified_receipt(plan, index, plan_sha256=None, *, namespace_root=None):
    """Return the verified receipt, or None if any of its members changed."""
    try:
        batch = FreshDigestBatch(scoped_reads=True)
        path = receipt_path(plan, index)
        metadata = batch.read([path] if plan_sha256 else [path, plan])
        receipt = json.loads(path.read_text())
        if receipt["plan_sha256"] != (plan_sha256 or metadata[str(plan)]) or receipt["task_index"] != index:
            return None
        if not isinstance(receipt["files"], dict) or not receipt["files"]:
            return None
        members = {}
        for name, value in receipt["files"].items():
            member = str(namespace_path(name, namespace_root))
            if member in members and members[member] != value:
                return None
            members[member] = value
        # Fence all names together instead of revisiting every earlier member
        # after each hash. Expected hashes still stop before later large reads.
        batch.read(members, expected=members)
        # No saved digest survives this call. Fence metadata, all aliases and
        # earlier members until even the last output has been read.
        batch.check()
        return receipt
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None


def verify_receipt(plan, index, plan_sha256=None, *, namespace_root=None):
    """Verify one fresh receipt boundary, hashing each physical member once."""
    return read_verified_receipt(plan, index, plan_sha256, namespace_root=namespace_root) is not None


def frozen_input_hashes(plan_path, plan, index):
    task = plan["tasks"][index - 1]
    expected = dict(task.get("input_sha256", {}))
    if "manifest_row" in task:
        cached = json.loads((Path(str(plan_path) + ".tasks") / (str(index) + ".json")).read_text())
        if cached.get("plan_sha256") != digest(plan_path) or cached.get("task_index") != index:
            raise ValueError("Resolved download cache belongs to another plan/task")
        for source, value in cached["task"]["input_sha256"].items():
            if source in expected and expected[source] != value:
                raise ValueError("Resolved download cache source hash conflicts with the frozen plan: " + source)
            expected[source] = value
    return expected


def export_manifest(plan, outfile, tasks=None, *, cloned_cds_options=None):
    selected_tasks = plan["tasks"] if tasks is None else list(tasks)
    rows = [dict(task.get("manifest_row") or {"provider": task["provider"],
            "id": task["species_key"], "species_key": task["species_key"]}) for task in selected_tasks]
    if cloned_cds_options is not None:
        options = cloned_cds_options
        if not isinstance(options, dict) or not options or set(options) - {
                'cloned_cds_unresolved_policy', 'cloned_cds_index_batch_bases'}:
            raise ValueError('Invalid cloned CDS export options')
        if 'cloned_cds_unresolved_policy' in options and options['cloned_cds_unresolved_policy'] not in {'error', 'retain_source'}:
            raise ValueError('Invalid cloned CDS unresolved policy')
        size = options.get('cloned_cds_index_batch_bases', 'auto')
        if not isinstance(size, str) or size != 'auto' and (not size.isdecimal() or int(size) < 1):
            raise ValueError('Invalid cloned CDS index batch size')
        if any(not row.get('cloned_cds_fasta') or (row.get('cloned_cds_mode') or 'genomic') != 'genomic' for row in rows):
            raise ValueError('Cloned CDS export options require genomic cloned input rows')
        for row in rows:
            row.update(options)
    fields = ["provider", "id", "species_key"] + sorted({key for row in rows for key in row} - {"provider", "id", "species_key"})
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
    path = Path(outfile)
    data = buffer.getvalue().encode("utf-8")
    if path.is_file() and path.read_bytes() == data:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        temp = Path(handle.name)
        handle.write(data)
    try:
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def export_staged_manifest(plan_path, outfile, donor_plans=()):
    """Export exact staged inputs; raw bytes are freshly checked by prepare.

    The primary plan fixes the species/order. Later prepared donors may replace
    those species' inputs, retaining their native staging and curation evidence.
    No formatter or BUSCO completion is inferred from a staging receipt.
    """
    from input_generation_staging_reuse import REUSE_FIELDS, StagedProofReader

    plan_path = Path(plan_path).resolve(strict=True)
    batch = FreshDigestBatch(scoped_reads=True)
    sources = {}
    primary = None
    reader = StagedProofReader()
    raw_paths = set()
    for source in (plan_path, *map(Path, donor_plans)):
        source = source.resolve(strict=True)
        workspace = source.parents[3]
        if source != workspace / "output/input_generation/tmp/task_plan.json":
            raise ValueError("Staged export requires a native workspace task plan")
        batch.read([source, Path(str(source) + ".settings.json"), Path(str(source) + ".prepared.json")])
        if not prepared(source, namespace_root=workspace):
            raise ValueError("Staged export requires verified prepare evidence")
        plan = load_plan(source)
        if plan.get("download_mode") != "staged":
            raise ValueError("Staged export requires a staged manifest plan")
        if primary is None:
            primary = plan
        selected = {task["species_prefix"]: task for task in primary["tasks"]}
        receipt_paths = [Path(str(source) + ".tasks") / f"{index}.json"
                         for index, task in enumerate(plan["tasks"], 1) if task["species_prefix"] in selected]
        hashes = batch.read([source, *receipt_paths])
        for index, task in enumerate(plan["tasks"], 1):
            species = task["species_prefix"]
            if species not in selected:
                continue
            if any(task[key] != selected[species][key] for key in ("provider", "species_key")):
                raise ValueError("Staged donor species/provider differs: " + species)
            receipt_path = Path(str(source) + ".tasks") / f"{index}.json"
            receipt = json.loads(receipt_path.read_text())
            actual = receipt["task"]
            if (receipt.get("plan_sha256") != hashes[str(source)]
                    or receipt.get("task_index") != index
                    or any(actual.get(key) != task[key] for key in ("provider", "species_key", "species_prefix"))):
                raise ValueError("Staged receipt belongs to another plan/task")
            row = {key: value for key, value in task["manifest_row"].items() if key not in REUSE_FIELDS}
            for role in ("cds", "gff", "gbff", "genome"):
                raw = actual.get(role + "_path")
                row[role + "_url"] = namespace_path(raw, workspace).as_uri() if raw else ""
                if raw:
                    raw_paths.add(str(namespace_path(raw, workspace)))
                row[role + "_archive_member"] = ""
            row.update(bind_local_sources="1", reuse_staged_plan=str(source),
                       reuse_staged_plan_sha256=hashes[str(source)],
                       reuse_staged_workspace=str(workspace), reuse_staged_task_index=str(index),
                       reuse_staged_receipt_sha256=hashes[str(receipt_path)])
            # Check role hashes and namespace mapping using the same consumer
            # as planning. It reads only sealed metadata and stat identities.
            reader.resolve({**task, "manifest_row": row})
            sources[species] = {**selected[species], "manifest_row": row}
    batch.check()
    reader.check()
    output = Path(outfile).resolve()
    for source in {*batch.paths, *reader.identities, *raw_paths}:
        if output == Path(source).resolve() or (output.exists() and os.path.samefile(output, source)):
            raise ValueError("Staged export output overlaps protected source evidence/input")
    export_manifest(primary, outfile, tasks=[sources[task["species_prefix"]] for task in primary["tasks"]])


def prepared(plan, *, namespace_root=None, task_index=None):
    try:
        marker = json.loads(Path(str(plan) + ".prepared.json").read_text())
        if marker["plan_sha256"] != digest(plan) or marker["settings_sha256"] != digest(str(plan) + ".settings.json"):
            return False
        files = {str(namespace_path(path, namespace_root)): value for path, value in marker.get("files", {}).items()}
        if task_index is not None:
            count_tasks = load_plan(plan)["task_count"]
            if not 1 <= task_index <= count_tasks:
                return False
            staging = Path(str(plan) + ".tasks").resolve()
            # Only known per-task receipts are private to other workers. All
            # shared and unknown marker entries still require a fresh check.
            other_receipts = {str(staging / f"{index}{suffix}")
                              for index in range(1, count_tasks + 1) if index != task_index
                              for suffix in (".json", ".resolved.tsv")}
            files = {path: value for path, value in files.items()
                     if str(Path(path).absolute()) not in other_receipts}
        return digest_paths(files) == files
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return False


def claim_workspace(plan, workspace, create=False, output_dirs=(), *, namespace_root=None):
    """A workspace's shard namespace belongs to exactly one immutable plan."""
    markers = [Path(workspace) / ".array-plan.json"]
    markers.extend(Path(str(Path(path).resolve()) + ".gg-input-generation-owner.json") for path in output_dirs)
    identity = {"task_plan": str(Path(plan).resolve()), "plan_sha256": digest(plan),
                "workspace": str(Path(workspace).resolve())}
    # All output locks are held by the core before checking or creating claims.
    for marker in markers:
        if marker.exists():
            saved = json.loads(marker.read_text())
            if namespace_root is not None:
                for key in ("task_plan", "workspace"):
                    saved[key] = str(namespace_path(saved[key], namespace_root).resolve())
            if saved != identity:
                raise ValueError("Output location belongs to another array plan: " + str(marker))
        if not create and not marker.is_file():
            raise ValueError("This output location is not prepared for this task plan: " + str(marker))
    if create:
        for marker in markers:
            atomic_json(marker, identity, immutable=True)


def output_lock_paths(paths):
    for path in sorted({str(Path(path).resolve()) for path in paths}):
        if "\n" in path:
            raise ValueError("Newlines are unsupported in array output directory paths")
        lock = Path(path + ".gg-input-generation.lock")
        lock.parent.mkdir(parents=True, exist_ok=True)
        yield str(lock)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("complete", "pending", "verify", "invalidate", "configure", "prepared", "check-prepared", "claim-workspace", "index", "export-manifest", "export-staged-manifest", "output-lock-paths"))
    parser.add_argument("--task-plan", required=True)
    parser.add_argument("--task-index", type=int)
    parser.add_argument("--file", action="append", default=[])
    parser.add_argument("--setting", action="append", default=[])
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--workspace")
    parser.add_argument("--outfile")
    parser.add_argument("--staged-donor-plan", action="append", default=[], type=Path)
    args = parser.parse_args()
    if args.action == "output-lock-paths":
        print("\n".join(output_lock_paths(args.file)))
        return
    if args.action == "configure":
        path = Path(args.task_plan + ".settings.json")
        settings = dict(item.split("=", 1) for item in args.setting)
        settings["input_sha256"] = {str(Path(p).resolve()): digest(p) if Path(p).is_file() else None for p in args.file}
        if not args.prepare and not path.exists():
            parser.error("Array settings are missing; run array_prepare first")
        atomic_json(path, settings, immutable=True)
        return
    plan = load_plan(args.task_plan)
    if args.action == "export-staged-manifest":
        if not args.outfile:
            parser.error("--outfile is required")
        export_staged_manifest(args.task_plan, args.outfile, args.staged_donor_plan)
        return
    if args.action == "export-manifest":
        if not args.outfile:
            parser.error("--outfile is required")
        export_manifest(plan, args.outfile)
        return
    if args.action == "claim-workspace":
        if not args.workspace:
            parser.error("--workspace is required")
        claim_workspace(args.task_plan, args.workspace, args.prepare, args.file)
        return
    if args.action == "prepared":
        atomic_json(args.task_plan + ".prepared.json", {"plan_sha256": digest(args.task_plan),
                    "settings_sha256": digest(args.task_plan + ".settings.json"),
                    "files": {str(Path(p).resolve()): digest(p) for p in args.file}})
        return
    if args.action == "check-prepared":
        raise SystemExit(0 if prepared(args.task_plan, task_index=args.task_index) else 1)
    if args.action == "pending":
        plan_sha256 = digest(args.task_plan)
        print(",".join(str(i) for i in range(1, plan["task_count"] + 1) if not verify_receipt(args.task_plan, i, plan_sha256)))
        return
    index = args.task_index
    if index is None or not 1 <= index <= plan["task_count"]:
        parser.error("A valid task index is required")
    if args.action == "index":
        print(index)
        return
    if args.action == "verify":
        raise SystemExit(0 if verify_receipt(args.task_plan, index) else 1)
    path = receipt_path(args.task_plan, index)
    if args.action == "invalidate":
        path.unlink(missing_ok=True)
        return
    if not args.file or any(not Path(p).is_file() or Path(p).stat().st_size == 0 for p in args.file):
        parser.error("Completion requires nonempty output files")
    expected_inputs = frozen_input_hashes(args.task_plan, plan, index)
    # Raw sources are also declared receipt files by the worker. Verify the
    # union once at this publication boundary, then fence the whole batch;
    # no digest from an earlier stage or invocation is reused.
    output_paths = [str(Path(p).resolve()) for p in args.file]
    observed = digest_paths([*expected_inputs, *output_paths])
    if any(observed[p] != expected for p, expected in expected_inputs.items()):
        parser.error("Raw inputs changed while the task was running")
    atomic_json(path, {"plan_sha256": digest(args.task_plan), "task_index": index,
                       "species_prefix": plan["tasks"][index-1]["species_prefix"],
                       "files": {**{p: observed[p] for p in output_paths}, **expected_inputs}})


if __name__ == "__main__":
    main()
