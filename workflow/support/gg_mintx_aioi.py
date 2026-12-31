"""Local, byte-verified receipts for native tools that record absolute replay paths."""

import fcntl
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def tool_identity(name):
    executable = shutil.which(name)
    if not executable:
        raise FileNotFoundError(f"{name} is required on PATH")
    return digest(Path(executable))


def invoke(*args, env=None, stdout=None):
    subprocess.run(list(map(str, args)), env=env, stdout=stdout, check=True)


def open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


# Native result records can nest a completion declaration or replay binding.
# Keep status and replay validation on the same set of records.
RESULT_SECTIONS = {
    "inference", "search", "fit", "completion", "result", "status", "support", "reconciliation", "history",
    "summary", "settings", "inputs", "outputs", "support_sampling", "observable_event_support",
    "observable_loss_support", "annotations", "branch_correspondence", "quant", "quantification",
    "assessment", "markers", "annotation", "functions", "replay", "run", "input_run", "source_run",
    "source", "provenance", "model", "H", "G", "S", "gene_tree",
}
SUCCESS_FLAGS = {"complete", "completed", "success", "is_complete", "measured"}
STATUS_FLAGS = SUCCESS_FLAGS | {"partial", "incomplete", "is_partial"}
SUCCESS_STATES = {"success", "ok", "complete", "completed"}


def check_status(section, path, *, support=False, name=None, row=False):
    if not isinstance(section, dict):
        return
    # A status can be absent where other native evidence proves completion.
    # When present it must positively identify a finished result.
    if "status" in section:
        allowed = SUCCESS_STATES
        if name == "observable_loss_support":
            allowed = allowed | {"analytical_empty", "analytical"}
        elif not support and name == "markers":
            allowed = allowed | {"assessed"}
        elif not support and name in {"H", "G", "S", "history", "gene_tree"}:
            allowed = allowed | {"available"}
        if not isinstance(section["status"], str) or section["status"] not in allowed:
            raise ValueError(f"Unsuccessful status {section['status']!r} in {path}")
    if section.get("inference_status", "success") != "success" or section.get("history_status", "available") != "available":
        raise ValueError(f"Unsuccessful inference or unavailable history in {path}")
    if "exit_code" in section and section["exit_code"] != 0 and not (row and section["exit_code"] == "0"):
        raise ValueError(f"Unsuccessful result in {path}")
    # MinTx reports a count of complete markers, including measured zero.
    for key in section.keys() & STATUS_FLAGS:
        value = section[key]
        if name == "markers" and key == "complete" and type(value) is int:
            continue
        valid = ("true", "1") if key in SUCCESS_FLAGS else ("false", "0")
        if str(value).strip().lower() not in valid:
            raise ValueError(f"Explicitly incomplete {key} in {path}")
    for key in section.keys() & RESULT_SECTIONS:
        if isinstance(section[key], dict):
            check_status(section[key], path, support=support, name=key)
    if name == "markers" and "counts" in section:
        check_status(section["counts"], path, support=support, name="markers")


def read_json(path, *, support=False, deferred_support=False):
    with open_text(path) as stream:
        data = json.load(stream)
    if not isinstance(data, dict) or not data:
        raise ValueError(f"Expected a nonempty JSON object in {path}")
    checked = data
    if deferred_support and isinstance(data.get("outputs"), dict):
        # Inference deliberately leaves support to the independent replay.
        # A replay itself must never satisfy completion with these sentinels.
        checked = {**data, "outputs": {
            key: value for key, value in data["outputs"].items()
            if key not in {"observable_event_support", "observable_loss_support"} or value != {"status": "disabled"}
        }}
    check_status(checked, path, support=support)
    return data


def receipt_snapshot(path, expected=None):
    """Parse exactly the small JSON document whose digest is being checked."""
    contents = path.read_bytes()
    checksum = hashlib.sha256(contents).hexdigest()
    if expected is not None and checksum != expected:
        raise ValueError(f"Stage receipt changed after verification: {path}")
    record = json.loads(contents)
    if not isinstance(record, dict) or not record:
        raise ValueError(f"Invalid receipt: {path}")
    check_status(record, path)
    return record, checksum


def verify_receipts(receipts):
    for path, checksum in receipts.items():
        if digest(path) != checksum:
            raise ValueError(f"Stage receipt changed during publication: {path}")


def write_json(path, data, *, return_digest=False, receipts=None):
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as stream:
        tmp = Path(stream.name)
        try:
            json.dump(data, stream, sort_keys=True, indent=2)
            stream.write("\n")
            stream.close()
            # Bind a producer handoff to the private bytes before publication.
            checksum = digest(tmp) if return_digest else None
            if receipts:
                verify_receipts(receipts)
            tmp.replace(path)
            return checksum
        finally:
            tmp.unlink(missing_ok=True)


def receipt_digest(path, verified):
    """Hash only the receipt that the stage validated, including on cache hits."""
    contents = path.read_bytes()
    if json.loads(contents) != verified:
        raise ValueError(f"Stage receipt changed after validation: {path}")
    return hashlib.sha256(contents).hexdigest()


def regular_files(root):
    if root.is_symlink() or not root.is_dir():
        raise ValueError(f"Expected a real directory: {root}")
    def fail(error):
        raise error
    for directory, dirs, names in os.walk(root, onerror=fail):
        for name in dirs + names:
            path = Path(directory) / name
            if path.is_symlink():
                raise ValueError(f"Unexpected link in {root}: {path}")
        for name in names:
            path = Path(directory) / name
            if not path.is_file() or path.stat().st_nlink != 1:
                raise ValueError(f"Expected an unlinked regular file: {path}")
            yield path


def inventory(root, *, allow_empty=False):
    files = {str(path.relative_to(root)): digest(path) for path in regular_files(root)}
    if not files and not allow_empty:
        raise ValueError(f"No outputs in {root}")
    return files


def separate_paths(inputs, *destinations):
    """Check both the supplied paths and their targets before any mkdir or replacement."""
    roots = []
    for directory in destinations:
        target = directory.resolve()
        if any(target.is_relative_to(other) or other.is_relative_to(target) for other in roots):
            raise ValueError(f"Writable directories overlap: {directory}")
        roots.append(target)
    for source in inputs:
        if not source:
            continue
        path = Path(source).absolute()
        # A path can pass through a managed directory via a link and then
        # resolve outside it. Replacing that directory still destroys the path.
        for part in (path, *path.parents):
            if any(part.resolve().is_relative_to(root) or part.is_relative_to(root) for root in roots):
                raise ValueError(f"Input and writable paths overlap: {source}")
        if path.is_dir() and any(root.is_relative_to(path.resolve()) for root in roots):
            raise ValueError(f"Database and writable paths overlap: {source}")


def begin_update(root, stages):
    """Establish ownership of the whole generation under lock, including disabled stages."""
    marker = root / "complete.json"
    for name in ("complete.json", "coassemble.json", *(s + ".gg.json" for s in stages.values())):
        target = root / name
        if target.is_symlink() or (target.exists() and (not target.is_file() or target.stat().st_nlink != 1)):
            raise ValueError(f"Redirected output: {target}")
    previous = read_json(marker) if marker.exists() else None
    for key, name in stages.items():
        directory = root / name
        receipt = root / (name + ".gg.json")
        if previous is not None:
            claimed = previous.get(key)
            if not (key in {"markers", "annotation", "evidence", "support"} and claimed == "unmeasured"):
                if not receipt.is_file() or digest(receipt) != claimed:
                    raise ValueError(f"Untracked completion file: {marker}")
        if directory.is_symlink():
            raise ValueError(f"Redirected output: {directory}")
        if name == "catalog":
            intent = root / "coassemble.json"
            if directory.exists() and not receipt.exists() and not intent.exists():
                raise ValueError("Refusing to adopt an untracked catalog")
            if intent.exists() and read_json(intent).get("identity", {}).get("catalog") != str(directory):
                raise ValueError(f"Untracked catalog intent: {intent}")
            if directory.exists():
                tracked = read_json(receipt)["files"] if receipt.exists() else None
                for path in regular_files(directory):
                    if tracked is not None and str(path.relative_to(directory)) not in tracked:
                        raise ValueError(f"Untracked catalog file: {path}")
            continue
        pending = root / f".{name}.pending"
        backup = root / f".{name}.previous"
        if pending.is_symlink() or backup.is_symlink() or (backup.exists() and not pending.exists()):
            raise ValueError(f"Unexpected transaction for {directory}")
        if pending.exists():
            transaction = read_json(pending)
            if (pending.stat().st_nlink != 1 or set(transaction) != {"path", "previous"}
                    or transaction["path"] != str(directory)):
                raise ValueError(f"Unexpected transaction: {pending}")
            prior = transaction["previous"]
            if prior is not None and (not isinstance(prior, dict) or not isinstance(prior.get("inputs"), dict)
                                      or not isinstance(prior.get("files"), dict)):
                raise ValueError(f"Invalid previous receipt in {pending}")
            if backup.exists():
                if prior is None or any(str(p.relative_to(backup)) not in prior["files"] for p in regular_files(backup)):
                    raise ValueError(f"Untracked backup: {backup}")
                # A build interrupted before publication may contain arbitrary
                # partial files. Recovery saves those separately for inspection.
                if receipt.is_file() and read_json(receipt) == prior:
                    continue
            elif prior is None and not receipt.exists():
                continue
        if receipt.exists():
            record = read_json(receipt)
            if not isinstance(record.get("inputs"), dict) or not isinstance(record.get("files"), dict):
                raise ValueError(f"Untracked stage receipt: {receipt}")
            if directory.exists():
                for path in regular_files(directory):
                    if str(path.relative_to(directory)) not in record["files"]:
                        raise ValueError(f"Untracked file in {directory}: {path}")
        elif directory.exists():
            raise ValueError(f"Untracked output directory: {directory}")
    if previous is not None:
        marker.unlink()


@contextmanager
def production(root, stages=None):
    """Serialize native writes and validation for one species or family."""
    if root.is_symlink() or root.parent.is_symlink():
        raise ValueError(f"Redirected output directory: {root}")
    root.mkdir(parents=True, exist_ok=True)
    fd = os.open(root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if stages is not None:
            begin_update(root, stages)
        yield
    finally:
        os.close(fd)


def stage(path, inputs, build, *, force=False, validate=None, expected_files=None):
    """Build at the final absolute path. Keep the previous generation until commit."""
    receipt = path.with_suffix(".gg.json")
    backup = path.with_name("." + path.name + ".previous")
    pending = path.with_name("." + path.name + ".pending")
    for target in (path, backup, receipt, pending):
        if target.is_symlink():
            raise ValueError(f"Redirected output: {target}")

    def tracked_files(directory, previous):
        files = inventory(directory, allow_empty=True)
        extra = files.keys() - previous["files"].keys()
        if extra:
            raise ValueError(f"Untracked file in {directory}: {min(extra)}")
        return files

    def validate_files(files):
        for name, checksum in (expected_files or {}).items():
            if files.get(name) != checksum:
                raise ValueError(f"Staged input changed: {path / name}")
        if validate:
            # Bind validation to the bytes present before it started. The
            # MinTx exporter also returns hashes of two newly written tables.
            additions = validate(path) or {}
            if files.keys() & additions.keys():
                raise ValueError(f"Validation replaced native files in {path}")
            files = files | additions
            if files != inventory(path):
                raise ValueError(f"Native outputs changed during validation: {path}")
        return files

    def retire(previous):
        if backup.exists():
            tracked_files(backup, previous)
            shutil.rmtree(backup)

    def recover(*, interrupted=False):
        transaction = read_json(pending)
        if transaction["path"] != str(path):
            raise ValueError(f"Unexpected transaction: {pending}")
        previous = transaction["previous"]
        # The receipt replacement commits the whole generation. After a kill,
        # either finish retiring its backup or roll back the interrupted build.
        if receipt.is_file() and read_json(receipt) != previous:
            retire(previous)
        elif backup.exists() or previous is None:
            if path.exists():
                if interrupted:
                    # After an interruption there is no inventory to distinguish
                    # partially written outputs from files added by the user.
                    saved = Path(tempfile.mkdtemp(dir=path.parent, prefix=f".{path.name}.interrupted-"))
                    path.rename(saved / path.name)
                else:
                    shutil.rmtree(path)
            if backup.exists():
                backup.rename(path)
        pending.unlink()

    if pending.exists():
        recover(interrupted=True)
    if backup.exists():
        raise ValueError(f"Unexpected backup: {backup}")
    previous = read_json(receipt) if receipt.is_file() else None
    if path.exists():
        if not previous:
            raise ValueError(f"Untracked output directory: {path}")
        current = tracked_files(path, previous)
        if not force and previous["inputs"] == inputs and previous["files"] == current:
            validate_files(current)
            return previous
    elif previous:
        receipt.unlink()
        previous = None
    write_json(pending, {"path": str(path), "previous": previous})
    if path.exists():
        path.rename(backup)
    try:
        build(path)
        result = {"inputs": inputs, "files": validate_files(inventory(path))}
        write_json(receipt, result)
    except BaseException:
        recover()
        raise
    retire(previous)
    pending.unlink()
    return result
