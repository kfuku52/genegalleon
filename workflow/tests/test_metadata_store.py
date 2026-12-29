"""Lossless metadata retirement and public read/restart compatibility."""
import contextlib
import errno
import hashlib
import json
import os
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path
from unittest import mock

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
if str(SUPPORT) not in sys.path:
    sys.path.insert(0, str(SUPPORT))
import metadata_store as store  # noqa: E402
import workflow_observation as observer  # noqa: E402

# Older pathlib versions bind stat and lstat on a shared accessor at import time.
_STAT_OWNER = getattr(Path(), "_accessor", os)
_LSTAT_OWNER = _STAT_OWNER if hasattr(_STAT_OWNER, "lstat") else os


def closed_attempt(root, number=1, state="exited"):
    aid = f"{number:032x}"
    attempt = root / aid
    attempt.mkdir(parents=True)
    value = {"schema": observer.SCHEMA, "attempt_id": aid, "workflow": "gg_gene_evolution",
             "started_at_ns": 1, "execution_state": state, "completion_state": "unverified",
             "exit_code": 0 if state == "exited" else None, "accepted_exit_codes": [0]}
    if state == "exited":
        value.update(finished_at_ns=2, execution_accepted=True)
    observer.atomic_json(attempt / "run.json", value)
    key = observer.json_digest(["OG0000001", "mafft"])
    observer.atomic_json(attempt / ("contract-" + key + ".json"), {
        "schema": "genegalleon-contract-observation-v1", "attempt_id": aid,
        "family_id": "OG0000001", "step": "mafft", "operation": "record", "exit_code": 0,
        "observed_at_ns": 2, "argv": [], "manifest_sha256": None})
    return attempt


def pack(root, **kwargs):
    return store.pack(root, writers_stopped=True, delete_originals=True, **kwargs)


def _metadata_outcome(function, *args):
    try:
        return function(*args)
    except (OSError, ValueError, TypeError) as error:
        return type(error), str(error)


def test_metadata_scope_constructs_only_required_parents(tmp_path, monkeypatch):
    root = tmp_path / "observations"
    root.mkdir()
    path = root / "attempt" / "run.json"
    parents_type = type(path.parents)
    get_parent = parents_type.__getitem__
    constructed = []

    def track(parents, index):
        parent = get_parent(parents, index)
        constructed.append(parent)
        return parent

    monkeypatch.setattr(parents_type, "__getitem__", track)
    assert store.scope(path) == root
    assert constructed == [root, path.parent]


@pytest.mark.parametrize("replacement", ["missing", "file"])
def test_metadata_scope_rechecks_between_probes(tmp_path, monkeypatch, replacement):
    root = tmp_path / "versions"
    root.mkdir()
    is_symlink = Path.is_symlink

    def replace_after_check(path):
        result = is_symlink(path)
        if path == root:
            root.rmdir()
            if replacement == "file":
                root.touch()
        return result

    monkeypatch.setattr(Path, "is_symlink", replace_after_check)
    outcome = _metadata_outcome(store.scope, root / "run.log")
    if replacement == "missing":
        assert outcome is None
    else:
        assert outcome == (ValueError, f"Metadata root must be a physical directory: {root}")


def test_metadata_scope_rechecks_replaced_directories(tmp_path):
    root = tmp_path / "observations"
    parent = root / "attempt"
    path = parent / "missing" / "run.json"
    parent.mkdir(parents=True)
    with store.read_snapshot():
        for directory, message in ((parent, "Symlinked metadata ancestor"),
                                   (root, "Metadata root must be a physical directory")):
            assert store.scope(path) == root
            target = directory.rename(tmp_path / ("old-" + directory.name))
            directory.symlink_to(target, target_is_directory=True)
            assert _metadata_outcome(store.scope, path) == (ValueError, f"{message}: {directory}")
            target.rename(tmp_path / ("moved-" + directory.name))
            assert _metadata_outcome(store.scope, path) == (ValueError, f"{message}: {directory}")
            directory.unlink()
        assert store.scope(path) is None
        root.touch()
        assert _metadata_outcome(store.scope, path) == (ValueError, f"Metadata root must be a physical directory: {root}")


def test_metadata_scope_nearest_registered_root(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    outer = Path.cwd() / "observations"
    for name in ("versions/performance", ".gg_store/index", ".gg_store/index-by-subdir", "runtime"):
        inner = outer / name
        inner.parent.mkdir(parents=True, exist_ok=True)
        assert store.scope(inner / "file") is None  # Missing inner roots take precedence too.
        inner.mkdir()
        assert store.scope(inner) == inner
        assert store.scope(f"observations/{name}/sub/file") == inner
    for name in ("performance", "index", "index-by-subdir"):
        (outer / name).mkdir()
        assert store.scope(outer / name / "file") == outer
    assert store.scope("observations/runtime/../file") == outer
    alias = tmp_path / "alias"
    alias.symlink_to(outer, target_is_directory=True)
    assert store.scope(alias / "runtime" / "file") == alias / "runtime"


def test_metadata_scope_lookup_errors_match_pathlib(tmp_path, monkeypatch):
    def original(root):
        if root.is_symlink():
            raise ValueError(f"Metadata root must be a physical directory: {root}")
        if not root.exists():
            return None
        if not root.is_dir():
            raise ValueError(f"Metadata root must be a physical directory: {root}")
        return root

    (tmp_path / "file").touch()
    (tmp_path / "loop").symlink_to("loop")
    for name in ("missing", "file", "loop", "x" * 4096, "bad\0name"):
        root = tmp_path / name / "versions"
        assert _metadata_outcome(store.scope, root / "file") == _metadata_outcome(original, root)

    def lookup(function, path, code, failures):
        probes = 0

        def probe(*args, **kwargs):
            nonlocal probes
            probes += 1
            if failures is None or probes in failures:
                raise OSError(code, "injected lookup failure", str(root))
            return directory

        with monkeypatch.context() as patch:
            patch.setattr(_STAT_OWNER, "stat", probe)
            patch.setattr(_LSTAT_OWNER, "lstat", probe)
            outcome = _metadata_outcome(function, path)
            assert probes
            return outcome, probes

    root = tmp_path / "versions"
    root.mkdir()
    directory = root.lstat()
    for code in (errno.ENOENT, errno.ENOTDIR, errno.ELOOP, errno.EBADF, errno.EACCES, errno.EIO):
        for failures in (None, {1}, {2}, {3}, {1, 3}):
            expected = lookup(original, root, code, failures)
            assert lookup(store.scope, root / "file", code, failures) == expected, (code, failures)


def test_metadata_key_matches_lexical_relative_to(tmp_path):
    def original(root, path):
        return store._validate_key(Path(path).relative_to(root).as_posix())

    for root in (tmp_path / "observations", Path("observations"), Path("."), Path("parent/../observations")):
        for path in (root, root / "run.json", root / "attempt" / "run.json", root / "a/./b//c",
                     root / "../outside", root / "a/../b", root / "bad\0name", root / "a/bad\0name",
                     Path(str(root) + "-other") / "run.json", Path("relative"), tmp_path / "absolute"):
            for args in ((root, path), (root, str(path)), (str(root), path)):
                assert _metadata_outcome(store._key, *args) == _metadata_outcome(original, *args), args


@contextlib.contextmanager
def expect_scandir_error(monkeypatch, target, walk):
    scandir = os.scandir
    error = OSError(errno.EIO, "injected scan failure", str(target))
    visits = 0

    def fail_scan(path):
        nonlocal visits
        if str(path) == str(target):
            visits += 1
            if visits >= walk:
                raise error
        return scandir(path)

    with monkeypatch.context() as patch:
        patch.setattr(os, "scandir", fail_scan)
        with pytest.raises(OSError) as caught:
            yield
    assert caught.value is error
    assert (caught.value.errno, caught.value.filename) == (errno.EIO, str(target))
    assert visits == walk


@pytest.mark.parametrize("walk", [1, 2], ids=["initial", "final"])
@pytest.mark.parametrize("directory", [".", "group", "empty"])
def test_pack_scan_error_preserves_database_and_sources(tmp_path, monkeypatch, walk, directory):
    root = tmp_path / "resource_metrics"
    root.mkdir()
    (root / "prior.json").write_text("{}")
    pack(root)
    (root / "group").mkdir()
    (root / "empty").mkdir()
    (root / "metric.json").write_text('{"cpus": 1}')
    (root / "group" / "metric.json").write_text('{"cpus": 2}')

    def files():
        return {p: (store.signature(p), p.read_bytes()) for p in root.rglob("*") if p.is_file()}

    before = files()
    assert root / store.DATABASE in before
    with expect_scandir_error(monkeypatch, root / directory, walk):
        pack(root)
    assert files() == before


def test_pack_restore_and_idempotent_reimport(tmp_path):
    root = tmp_path / "resource_metrics"
    root.mkdir()
    path = root / "attempt-a.json"
    raw = b'{"workflow":"gg_gene_evolution","cpus":4,"wall_seconds":12.25}\n'
    path.write_bytes(raw)
    os.chmod(path, 0o640)
    os.utime(path, ns=(1234567890, 1234567890))
    original_mtime = path.stat().st_mtime_ns
    result = pack(root)
    assert result["removed_files"] == 1 and not path.exists()
    assert observer.read_regular_bytes(path) == raw
    assert store.archived_bytes(path) == raw
    with sqlite3.connect((root / store.DATABASE).as_uri() + "?mode=ro", uri=True) as db:
        assert db.execute("SELECT workflow,cpus,wall_seconds FROM records").fetchone() == ("gg_gene_evolution", 4, 12.25)
    assert pack(root)["removed_files"] == 0
    assert store.restore(root, writers_stopped=True) == {"restored_files": 1, "database_retained": True}
    assert path.read_bytes() == raw and path.stat().st_mtime_ns == original_mtime
    assert path.stat().st_mode & 0o777 == 0o640
    assert store.restore(root, writers_stopped=True) == {"restored_files": 0, "database_retained": True}
    path.write_bytes(b'{"cpus":8}')
    assert observer.read_regular_bytes(path) == b'{"cpus":8}'
    pack(root)
    assert store.archived_bytes(path) == b'{"cpus":8}'


def test_filtered_archive_listing_still_validates_unselected_paths(tmp_path):
    root = tmp_path / "resource_metrics"
    child = root / "group"
    child.mkdir(parents=True)
    for path in [root / "OG1.json", root / "OG10.json", child / "é.json"]:
        path.write_text("{}")
    pack(root)
    assert store.archived_children(root, include_name=lambda name: name == "OG1.json") == [root / "OG1.json"]
    assert store.archived_children(root, directories=True) == [child]
    assert store.archived_children(child) == [child / "é.json"]
    with sqlite3.connect(root / store.DATABASE) as db:
        db.execute("UPDATE files SET path='../outside' WHERE path='OG10.json'")
    with pytest.raises(ValueError, match="Unsafe metadata key"):
        store.archived_children(root, include_name=lambda name: name == "OG1.json")


def archive_listing_root(tmp_path, keys):
    root = tmp_path / "resource_metrics"
    for key in keys:
        path = root / key
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("{}")
    pack(root)
    return root


def test_archived_children_missing_empty_and_unsafe_database(tmp_path):
    root = tmp_path / "resource_metrics"
    root.mkdir()
    database = root / store.DATABASE
    observed = []
    with store.read_snapshot():
        assert store.archived_children(root, observe=observed.append) == []
        assert store.archived_children(root, directories=True, observe=observed.append) == []
    assert observed == [database] and not database.exists()
    pack(root)
    assert store.archived_children(root) == []
    database.chmod(0o620)
    with pytest.raises(ValueError, match="owned regular file"):
        store.archived_children(root)


@pytest.mark.parametrize("directories", [False, True])
def test_archived_children_bounds_read_ahead_in_one_pass(tmp_path, monkeypatch, directories):
    prefix = "group/" if directories else ""
    root = archive_listing_root(tmp_path, (f"{prefix}{i}.json" for i in range(128)))
    db, _, _ = store._connection(root)
    validate = store._validate_key
    fetched = checked = 0
    cursors = set()

    def track(cursor, row):
        nonlocal fetched
        cursors.add(cursor)
        fetched += 1
        assert fetched - checked <= 32
        return row

    def check(key):
        nonlocal checked
        checked += 1
        return validate(key)

    monkeypatch.setattr(db, "row_factory", track)
    monkeypatch.setattr(store, "_validate_key", check)
    if directories:
        assert store.archived_children(root, directories=True) == [root / "group"]
    else:
        assert store.archived_children(root, include_name=lambda name: name == "42.json") == [root / "42.json"]
    assert fetched == checked == 128
    cursor, = cursors
    with pytest.raises(sqlite3.ProgrammingError):
        cursor.fetchone()


@pytest.mark.parametrize("unsafe", [False, True])
def test_archive_listing_closes_cursor_on_error(tmp_path, monkeypatch, unsafe):
    root = archive_listing_root(tmp_path, ("a.json", "b.json", "c.json", "d.json"))
    database = root / store.DATABASE
    if unsafe:
        with contextlib.closing(sqlite3.connect(database)) as db, db:
            db.execute("UPDATE files SET path='b/../skip.json' WHERE path='b.json'")
    reader, _, _ = store._connection(root)
    cursors = []
    monkeypatch.setattr(reader, "row_factory", lambda cursor, row: cursors.append(cursor) or row)
    seen = []

    def include(name):
        seen.append(name)
        if not unsafe:
            raise RuntimeError("predicate failed")
        return True

    error, message = (ValueError, "Unsafe metadata key") if unsafe else (RuntimeError, "predicate failed")
    with pytest.raises(error, match=message):
        store.archived_children(root, include_name=include)
    assert seen == ["a.json"]
    with pytest.raises(sqlite3.ProgrammingError):
        cursors[0].fetchone()
    with contextlib.closing(sqlite3.connect(database, timeout=0)) as writer:
        writer.execute("BEGIN EXCLUSIVE")


def test_archived_children_nested_reads_preserve_predicate_order_and_prefix(tmp_path):
    keys = ("é/β/1.json", "é/a/2.json", "é/a/1.json", "é/a-/1.json", "é/ω.json", "éx/other/1.json")
    root = archive_listing_root(tmp_path, keys)
    group = root / "é"
    reader, _, _ = store._connection(root)
    seen = []

    def include(name):
        seen.append(name)
        if len(seen) == 1:
            assert store.archived_children(group) == [group / "ω.json"]
            # Nested lookups can evict the outer reader from the connection cache.
            for i in range(9):
                other = tmp_path / str(i) / root.name
                other.mkdir(parents=True)
                shutil.copy(root / store.DATABASE, other)
                assert store.archived_exists(other / "é/ω.json")
        return len(seen) != 2

    assert store.archived_children(group, directories=True, include_name=include) == [
        group / "a", group / "a-", group / "β"]
    assert seen == ["a-", "a", "a", "β"]
    with pytest.raises(sqlite3.ProgrammingError):
        reader.execute("SELECT 1")


@pytest.mark.parametrize("snapshot", [False, True])
def test_archive_listing_fences_database_replacement(tmp_path, snapshot):
    root = archive_listing_root(tmp_path, ["a.json"])
    database = root / store.DATABASE
    replacement = tmp_path / "replacement"
    shutil.copy(database, replacement)
    observed = []

    def replace(name):
        replacement.replace(database)
        return True

    with pytest.raises(ValueError, match="changed during observation" if snapshot else "changed during read"):
        with store.read_snapshot() if snapshot else contextlib.nullcontext():
            assert store.archived_children(root, observe=observed.append, include_name=replace) == [root / "a.json"]
    assert observed == [database]


def test_public_status_identical_with_live_and_archived_attempts(tmp_path):
    root = tmp_path / "observations"
    closed = closed_attempt(root)
    live = closed_attempt(root, 2, "started")
    argv = [sys.executable, str(SUPPORT / "workflow_api.py"), "status", "--directory", str(root),
            "--page-size", "512", "--max-records", "20"]
    before = json.loads(subprocess.run(argv, capture_output=True, text=True, check=True).stdout)
    result = pack(root)
    assert result["removed_files"] == 2
    assert not (closed / "run.json").exists() and (live / "run.json").exists()
    after = json.loads(subprocess.run(argv, capture_output=True, text=True, check=True).stdout)
    for key in ("records", "fingerprints", "inventory_count", "inventory_sha256", "root_identity"):
        assert after[key] == before[key]


@pytest.mark.parametrize("directory", ["observations", ".gg_store/index", "runtime"])
@pytest.mark.parametrize("size", [0, 512])
def test_metadata_source_read_sizes(tmp_path, monkeypatch, directory, size):
    root = tmp_path / directory
    root.mkdir(parents=True)
    path = root / "source.json"
    raw = b"x" * size
    path.write_bytes(raw)
    immutable = directory == "runtime"
    if immutable:
        path.chmod(0o444)
    requests = []
    fdopen = os.fdopen

    @contextlib.contextmanager
    def track(fd, mode):
        with fdopen(fd, mode) as handle, mock.patch.object(handle, "read", wraps=handle.read) as read:
            yield handle
            requests.extend(read.call_args_list)
        if immutable and len(requests) == 1:
            os.link(path, tmp_path / "link")

    monkeypatch.setattr(store.os, "fdopen", track)
    result = store._read_source(path, root=root)
    assert result == (raw, store.signature(path))
    assert requests == [mock.call(size + 1)] * (2 if immutable else 1)


@pytest.mark.parametrize("raw,changed", [(b"", b"!"), (b"old", b"old!"), (b"old", b"ol")])
def test_metadata_source_length_checks(tmp_path, monkeypatch, raw, changed):
    monkeypatch.setattr(store, "MAX_BODY", len(raw))
    path = tmp_path / "source"
    path.write_bytes(raw)
    before = store.signature(path)
    assert store._read_source(path) == (raw, before)
    path.write_bytes(changed)
    if len(changed) > len(raw):
        with pytest.raises(ValueError, match="Metadata source exceeds bound"):
            store._read_source(path)
    # Keep both path signatures identical so only the byte count reveals the change.
    monkeypatch.setattr(store, "signature", lambda _: before)
    with pytest.raises(ValueError, match="^Metadata source changed while reading$"):
        store._read_source(path)


@pytest.mark.parametrize("body", [b"new", b"ol", b"old!", None], ids=["rewrite", "shrink", "grow", "replace"])
def test_metadata_source_rejects_changed_immutable_reread(tmp_path, monkeypatch, body):
    root = tmp_path / "runtime"
    root.mkdir()
    path = root / "VERSION"
    path.write_bytes(b"old")
    path.chmod(0o444)
    signature = store.signature

    def snapshots():
        yield signature(path)
        os.link(path, tmp_path / "link")
        linked = signature(path)
        if body is None:
            replacement = tmp_path / "replacement"
            replacement.write_bytes(b"old")
            replacement.replace(path)
        else:
            path.chmod(0o600)
            path.write_bytes(body)
            path.chmod(0o444)
        # Only link churn is visible to the path checks.
        yield linked
        yield linked

    monkeypatch.setattr(store, "signature", mock.Mock(side_effect=snapshots()))
    reason = "replaced" if body is None else "changed"
    with pytest.raises(ValueError, match=f"^Metadata source {reason} while rereading$"):
        store._read_source(path, root=root)


def test_source_change_before_publication_keeps_originals(tmp_path, monkeypatch):
    root = tmp_path / "versions"
    root.mkdir()
    path = root / "run.test.log"
    path.write_bytes(b"original")
    original = store._read_source
    count = 0
    def changed(path, **kwargs):
        nonlocal count
        result = original(path, **kwargs)
        count += 1
        if count == 1:
            path.write_bytes(b"changed")
        return result
    monkeypatch.setattr(store, "_read_source", changed)
    with pytest.raises(ValueError, match="changed"):
        pack(root)
    assert path.read_bytes() == b"changed" and not (root / store.DATABASE).exists()


def test_source_change_after_publication_is_not_deleted(tmp_path, monkeypatch):
    root = tmp_path / "versions"
    root.mkdir()
    path = root / "run.test.log"
    path.write_bytes(b"original")
    original = store.os.replace
    def changed(source, destination):
        original(source, destination)
        if Path(destination).name == store.DATABASE:
            path.write_bytes(b"changed")
    monkeypatch.setattr(store.os, "replace", changed)
    with pytest.raises(ValueError, match="Source changed"):
        pack(root)
    assert path.read_bytes() == b"changed" and store.archived_bytes(path) == b"original"
    assert observer.read_regular_bytes(path) == b"changed"


def test_corrupt_body_stops_reads(tmp_path):
    root = tmp_path / "versions"
    root.mkdir()
    path = root / "run.test.log"
    path.write_bytes(b"exact")
    pack(root)
    with sqlite3.connect(root / store.DATABASE) as db:
        db.execute("UPDATE files SET sha256=?", ("0" * 64,))
    with pytest.raises(ValueError, match="corrupt"):
        store.archived_bytes(path)


def unexpected_lock(*args, **kwargs):
    pytest.fail("Restore tried to lock an invalid input")


@pytest.mark.parametrize("case", ["missing", "unrelated", "nested", "index", "symlink", "file", "unowned"])
def test_restore_rejects_invalid_root_before_lock(tmp_path, monkeypatch, case):
    root = tmp_path / "versions"
    if case == "file":
        root.touch()
    elif case == "symlink":
        root.symlink_to(tmp_path, target_is_directory=True)
    elif case != "missing":
        if case in {"unrelated", "index"}:
            root = tmp_path / case
        elif case == "nested":
            root /= "subdir"
        root.mkdir(parents=True)
        (root / store.DATABASE).touch()
        if case == "unowned":
            other_uid = root.stat().st_uid + 1
            monkeypatch.setattr(store.os, "getuid", lambda: other_uid)
    monkeypatch.setattr(store, "namespace_lock", unexpected_lock)
    with pytest.raises(ValueError, match="registered metadata root|physical directory"):
        store.restore(root, writers_stopped=True)
    if case == "missing":
        assert not root.exists()


@pytest.mark.parametrize("case", ["directory", "symlink", "dangling", "hardlink", "writable", "fifo"])
def test_restore_rejects_unsafe_database_before_lock(tmp_path, monkeypatch, case):
    root = tmp_path / "versions"
    root.mkdir()
    database = root / store.DATABASE
    target = tmp_path / "other"
    if case == "directory":
        database.mkdir()
    elif case == "fifo":
        os.mkfifo(database)
    elif case == "hardlink":
        target.touch()
        os.link(target, database)
    elif case == "writable":
        database.touch()
        database.chmod(0o666)
    else:
        if case == "symlink":
            target.touch()
        database.symlink_to(target)
    monkeypatch.setattr(store, "namespace_lock", unexpected_lock)
    with pytest.raises(ValueError, match="regular file"):
        store.restore(root, writers_stopped=True)


def test_restore_requires_database_but_ordinary_reads_remain_optional(tmp_path, monkeypatch):
    root = tmp_path / "artifact_provenance"
    root.mkdir()
    monkeypatch.setattr(store, "namespace_lock", unexpected_lock)
    with pytest.raises(FileNotFoundError, match=store.DATABASE):
        store.restore(root, writers_stopped=True)
    assert store.archived_children(root) == []
    assert store.archived_bytes(root / "OG1.json") is None
    assert not store.archived_exists(root / "OG1.json")
    assert list(root.iterdir()) == []


@pytest.mark.parametrize("snapshot", [False, True])
def test_restore_requires_database_when_lock_acquired(tmp_path, monkeypatch, snapshot):
    root = tmp_path / "versions"
    root.mkdir()
    pack(root)
    original = store.namespace_lock

    @contextlib.contextmanager
    def remove_database(path, *, exclusive):
        assert exclusive
        with original(path, exclusive=exclusive):
            (root / store.DATABASE).unlink()
            yield

    monkeypatch.setattr(store, "namespace_lock", remove_database)
    with pytest.raises(FileNotFoundError, match=store.DATABASE):
        with store.read_snapshot() if snapshot else contextlib.nullcontext():
            assert store.archived_children(root) == []
            store.restore(root, writers_stopped=True)
    assert not (root / store.DATABASE).exists()


def restore_cli(root, *args):
    return subprocess.run([sys.executable, str(SUPPORT / "metadata_store.py"), "restore", "--root", str(root), *args],
                          capture_output=True, text=True)


def test_restore_cli_accepts_empty_database(tmp_path):
    root = tmp_path / "versions"
    root.mkdir()
    assert pack(root)["archived_files"] == 0
    result = restore_cli(root, "--writers-stopped")
    assert result.returncode == 0, result.stderr
    assert result.stderr == ""
    assert json.loads(result.stdout) == {"restored_files": 0, "database_retained": True}
    assert (root / store.DATABASE).is_file()


@pytest.mark.parametrize("case,reason", [
    ("writers", "Stop all workspace writers"),
    ("missing_root", "registered metadata root"),
    ("missing_db", store.DATABASE),
    ("invalid_db", "header"),
    ("schema", "no such table"),
    ("body", "decompress"),
])
def test_restore_cli_reports_errors_without_success(tmp_path, case, reason):
    root = tmp_path / "versions"
    if case != "missing_root":
        root.mkdir()
    if case == "invalid_db":
        (root / store.DATABASE).write_bytes(b"invalid")
    elif case in {"schema", "body"}:
        (root / "run.log").write_bytes(b"original")
        pack(root)
        with sqlite3.connect(root / store.DATABASE) as db:
            db.execute("DROP TABLE files" if case == "schema" else "UPDATE files SET body=x'FF00'")
    before = set(tmp_path.rglob("*"))
    result = restore_cli(root) if case == "writers" else restore_cli(root, "--writers-stopped")
    assert result.returncode != 0
    assert result.stdout == ""
    assert "Traceback" not in result.stderr
    assert "restore" in result.stderr and str(root) in result.stderr
    assert reason in result.stderr
    if case in {"writers", "missing_root", "missing_db"}:
        assert set(tmp_path.rglob("*")) == before


def test_restore_does_not_overwrite_or_escape(tmp_path):
    root = tmp_path / "versions"
    root.mkdir()
    path = root / "run.test.log"
    path.write_bytes(b"exact")
    pack(root)
    path.write_bytes(b"user change")
    with pytest.raises(ValueError, match="overwrite"):
        store.restore(root, writers_stopped=True)
    assert path.read_bytes() == b"user change"
    path.unlink()
    with sqlite3.connect(root / store.DATABASE) as db:
        db.execute("UPDATE files SET path='../outside.log'")
    with pytest.raises(ValueError, match="Unsafe metadata key"):
        store.restore(root, writers_stopped=True)
    assert not (tmp_path / "outside.log").exists()


@pytest.mark.parametrize("key,mode,mtime_ns", [
    ("z//file.log", 0o640, 1),
    ("z/./file.log", 0o640, 1),
    ("z/file.log/", 0o640, 1),
    (b"z/file.log", 0o640, 1),
    ("z.log", -1, 1),
    ("z.log", 0o10000, 1),
    ("z.log", 0.5, 1),
    ("z.log", 0o640, "invalid"),
])
def test_restore_preflights_later_rows_before_creating_files_or_parents(tmp_path, key, mode, mtime_ns):
    root = tmp_path / "versions"
    root.mkdir()
    for name in ("a.log", "z.log"):
        (root / name).write_bytes(b"exact")
    assert pack(root)["removed_files"] == 2
    with sqlite3.connect(root / store.DATABASE) as db:
        db.execute("UPDATE files SET path=?,mode=?,mtime_ns=? WHERE path='z.log'", (key, mode, mtime_ns))
    before = set(root.iterdir())
    with pytest.raises(ValueError):
        store.restore(root, writers_stopped=True)
    assert set(root.iterdir()) == before


def test_restore_missing_body_leaves_nested_parent_absent_until_retry(tmp_path, monkeypatch):
    root = tmp_path / "resource_metrics"
    path = root / "group/metrics.jsonl"
    path.parent.mkdir(parents=True)
    path.write_bytes(b"")
    path.chmod(0o1640)
    os.utime(path, ns=(-1_000_000_000, -1_000_000_000))
    pack(root)
    path.parent.rmdir()
    with monkeypatch.context() as patch:
        patch.setattr(store, "archived_bytes", lambda path: None)
        with pytest.raises(ValueError, match="Missing archived metadata"):
            store.restore(root, writers_stopped=True)
    assert not path.parent.exists()
    assert store.restore(root, writers_stopped=True)["restored_files"] == 1
    assert path.read_bytes() == b""
    assert path.stat().st_mode & 0o7777 == 0o1640
    assert path.stat().st_mtime_ns == -1_000_000_000


def test_symlink_hardlink_and_non_metadata_roots_rejected(tmp_path):
    root = tmp_path / "versions"
    root.mkdir()
    other = tmp_path / "owned.log"
    other.write_bytes(b"keep")
    path = root / "run.test.log"
    path.symlink_to(other)
    with pytest.raises(ValueError, match="regular"):
        pack(root)
    path.unlink()
    os.link(other, path)
    with pytest.raises(ValueError, match="regular"):
        pack(root)
    assert other.read_bytes() == b"keep"
    tsv = tmp_path / "stat_tree"
    tsv.mkdir()
    (tsv / "OG1.tsv").write_bytes(b"gene\tvalue\n")
    with pytest.raises(ValueError, match="registered metadata"):
        pack(tsv)


def test_offline_acknowledgement_is_required(tmp_path):
    root = tmp_path / "versions"
    root.mkdir()
    with pytest.raises(ValueError, match="Stop all workspace writers"):
        store.pack(root)


def test_observation_fence_detects_database_replacement(tmp_path):
    root = tmp_path / "observations"
    attempt = closed_attempt(root)
    pack(root)
    with pytest.raises(ValueError, match="changed"):
        with observer.observe_files():
            observer.read_regular_json(attempt / "run.json")
            info = (root / store.DATABASE).stat()
            os.utime(root / store.DATABASE, ns=(info.st_atime_ns, info.st_mtime_ns + 1_000_000_000))
            assert (root / store.DATABASE).stat().st_mtime_ns != info.st_mtime_ns


def test_inventory_journal_round_trip(tmp_path):
    root = tmp_path / "output-inventory"
    family = root / "ab" / ("a" * 64)
    family.mkdir(parents=True)
    path = family / "123.paths"
    raw = b"mafft/OG1.fa\0artifact_provenance/OG1.mafft.json\0"
    path.write_bytes(raw)
    pack(root)
    assert store.journal_paths(family) == [path]
    assert store.read_bytes(path) == raw
    (family / "inventory.paths").write_bytes(raw)
    assert store.journal_paths(family) == [family / "inventory.paths"]


def test_provenance_reader_and_managed_deletion_generations(tmp_path):
    import artifact_provenance as provenance
    from gene_family_output_store import GeneFamilyOutputStore
    root = tmp_path / "orthogroup"
    directory = root / "artifact_provenance"
    directory.mkdir(parents=True)
    path = directory / "OG0000001.mafft.json"
    raw = b'{"schema_version":1,"family_id":"OG0000001","step":"mafft"}\n'
    path.write_bytes(raw)
    pack(directory)
    assert provenance.declared_path_exists(path)
    assert provenance.load_manifest(path)["family_id"] == "OG0000001"
    logical = GeneFamilyOutputStore(root)
    assert logical.file_names("artifact_provenance") == [path.name]
    artifact = logical.source_artifact("artifact_provenance", path.name)
    assert artifact.metadata_path == directory / store.DATABASE
    assert provenance.read_manifest_from_store(logical, path.name, artifact)["step"] == "mafft"
    assert provenance.sha256_path(path) == (hashlib.sha256(raw).hexdigest(), len(raw), "file")
    logical.delete("artifact_provenance/" + path.name, family_id="OG0000001")
    assert logical.source_artifact("artifact_provenance", path.name) is None
    assert not provenance.declared_path_exists(path)
    with pytest.raises(provenance.ProvenanceError):
        provenance.load_manifest(path)
    assert store.restore(directory, writers_stopped=True)["restored_files"] == 0
    # A new publication after deletion receives a later native store generation.
    path.write_bytes(raw)
    pack(directory)
    logical = GeneFamilyOutputStore(root)
    assert logical.source_artifact("artifact_provenance", path.name) is not None
    logical.delete("artifact_provenance/" + path.name, family_id="OG0000001")
    assert logical.file_names("artifact_provenance") == []


def test_missing_legacy_metadata_namespace_stays_read_only(tmp_path):
    path = tmp_path / "artifact_provenance" / "OG1.mafft.json"
    assert store.archived_exists(path) is False
    assert store.archived_bytes(path) is None
    with pytest.raises(FileNotFoundError):
        observer.read_regular_json(path)
    assert not path.parent.exists()


def test_native_zip_index_sqlite_conversion_update_and_repair(tmp_path):
    from gene_family_output_store import (
        GeneFamilyOutputStore,
        archive_completed_outputs,
        orthogroup_id_from_name,
        repair_archive_index,
    )
    root = tmp_path / "orthogroup"
    path = root / "mafft" / "OG0000001.aln.fa"
    path.parent.mkdir(parents=True)
    path.write_bytes(b">gene\nACGT\n")
    assert archive_completed_outputs(root, "orthogroup", ["OG0000001"], orthogroup_id_from_name,
                                     include_incomplete=True)
    before = GeneFamilyOutputStore(root).source_artifact("mafft", path.name)
    for name in ("index", "index-by-subdir"):
        directory = root / ".gg_store" / name
        result = pack(directory)
        assert result["removed_files"] > 0 and not list(directory.glob("*.json"))
    logical = GeneFamilyOutputStore(root)
    assert logical.source_artifact("mafft", path.name) == before
    with logical.open_binary("mafft", path.name) as handle:
        assert handle.read() == b">gene\nACGT\n"
    with sqlite3.connect(root / ".gg_store/index" / store.DATABASE) as db:
        assert db.execute("SELECT logical_path,family_id FROM archive_entries").fetchall() == [("mafft/OG0000001.aln.fa", "OG0000001")]
    # Native archive writes retain SQLite storage and publish through the existing pending marker.
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b">gene\nTGCA\n")
    assert archive_completed_outputs(root, "orthogroup", ["OG0000001"], orthogroup_id_from_name,
                                     include_incomplete=True)
    for name in ("index", "index-by-subdir"):
        assert not list((root / ".gg_store" / name).glob("*.json"))
    with GeneFamilyOutputStore(root).open_binary("mafft", path.name) as handle:
        assert handle.read() == b">gene\nTGCA\n"
    repair_archive_index(root, remove_orphans=False)
    with GeneFamilyOutputStore(root).open_binary("mafft", path.name) as handle:
        assert handle.read() == b">gene\nTGCA\n"


def test_index_named_outside_native_store_is_not_a_metadata_root(tmp_path):
    root = tmp_path / "index"
    root.mkdir()
    (root / "scientific.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="registered metadata"):
        pack(root)


def test_same_operation_can_finish_only_its_original_retirement(tmp_path, monkeypatch):
    root = tmp_path / "versions"
    root.mkdir()
    for name in ("one.log", "two.log"):
        (root / name).write_bytes(name.encode())
    original = store._retire
    def interrupted(root, expected, operation_id):
        key = next(iter(expected))
        original(root, {key: expected[key]}, operation_id)
        raise RuntimeError("interrupted after one removal")
    monkeypatch.setattr(store, "_retire", interrupted)
    with pytest.raises(RuntimeError, match="interrupted"):
        pack(root, operation_id="test-operation")
    monkeypatch.setattr(store, "_retire", original)
    result = pack(root, operation_id="test-operation")
    assert result["idempotent_replay"] and result["removed_files"] == 2
    assert not list(root.glob("*.log"))
    (root / "one.log").write_bytes(b"a later writer")
    with pytest.raises(ValueError, match="Source changed"):
        pack(root, operation_id="test-operation")
    assert (root / "one.log").read_bytes() == b"a later writer"


def test_sqlite_version_cache_and_bounded_context_retention(tmp_path, monkeypatch):
    import version_report_identity as versions
    root = tmp_path / "version_inventory"
    versions.private_cache(root)
    keys = [f"{value:064x}" for value in range(4)]
    for i, key in enumerate(keys):
        raw = f"tool version {i}\n".encode()
        (root / (key + ".log")).write_bytes(raw)
        (root / (key + ".json")).write_text(json.dumps({"schema_version": 1, "key": key,
                                                       "sha256": hashlib.sha256(raw).hexdigest()}))
        os.utime(root / (key + ".log"), ns=((i + 1) * 1_000_000_000, (i + 1) * 1_000_000_000))
    pack(root)
    assert all(versions.cache_ready(root / (key + ".log"), key) for key in keys)
    store.pack(root, writers_stopped=True, cache_limit=2)
    assert store.cache_policy(root) == 2
    assert not versions.cache_ready(root / (keys[0] + ".log"), keys[0])
    assert versions.cache_ready(root / (keys[-1] + ".log"), keys[-1])
    before = versions.environment_identity()
    monkeypatch.setenv("GG_OBSERVATION_ATTEMPT_DIR", "/other/run-id")
    monkeypatch.setenv("GG_RESOURCE_EVENT_FILE", "/other/events-id")
    monkeypatch.setenv("GG_RESOURCE_TRACE_FILE", "/other/events-id.trace")
    monkeypatch.setenv("GG_ARRAY_JOB_ID", "123456")
    assert versions.environment_identity() == before
    monkeypatch.setenv("PYTHONPATH", "/different/library")
    assert versions.environment_identity() != before


def test_indexed_execution_fields_preserve_original_json(tmp_path):
    root = tmp_path / "observations"
    attempt = closed_attempt(root)
    path = attempt / "run.json"
    value = json.loads(path.read_text())
    value["runtime"] = {"runtime_id": "image-identity", "scheduler": {"GG_ARRAY_JOB_ID": "123", "GG_ARRAY_TASK_ID": "4"}}
    raw = json.dumps(value).encode()
    path.write_bytes(raw)
    pack(root)
    assert observer.read_regular_bytes(path) == raw
    with sqlite3.connect(root / store.DATABASE) as db:
        assert db.execute("SELECT job_id,array_task_id,started_at,finished_at FROM records WHERE path=?",
                          (attempt.name + "/run.json",)).fetchone() == ("123", "4", 1e-9, 2e-9)


def test_cache_publish_and_copy_use_sqlite_policy(tmp_path):
    import version_report_identity as versions
    root = tmp_path / "version_inventory"
    versions.private_cache(root)
    pack(root)
    store.pack(root, writers_stopped=True, cache_limit=1)
    source = tmp_path / "versions.log"
    destination = tmp_path / "copied.log"
    for i in range(2):
        source.write_bytes(f"fixture tool {i}\n".encode())
        key = f"{i:064x}"
        path = root / (key + ".log")
        subprocess.run([sys.executable, str(SUPPORT / "version_report_identity.py"), "publish-cache",
                        "--cache-file", str(path), "--key", key, "--source", str(source)], check=True)
        assert not path.exists()
        assert versions.cache_ready(path, key)
        subprocess.run([sys.executable, str(SUPPORT / "version_report_identity.py"), "copy-cache",
                        "--cache-file", str(path), "--key", key, "--destination", str(destination)], check=True)
        assert destination.read_bytes() == source.read_bytes()
    assert not versions.cache_ready(root / (f"{0:064x}" + ".log"), f"{0:064x}")
    assert store.cache_policy(root) == 1


def inventory_context(scratch="/scratch/task.1"):
    env = {"PATH": "/usr/bin:/opt/conda/bin", "HOME": "/home/fixture",
           "GG_TMP_HOST_ROOT": scratch, "GG_COMMON_TMP_ROOT": scratch,
           "GG_TMP_MOUNT": "/gg_tmp", "GG_TMP_WORKSPACE_ID": "/work/project",
           "TMPDIR": scratch + "/runtime/tmp", "TEMP": scratch,
           "APPTAINER_BINDPATH": scratch + ":/gg_tmp,/work/project:/workspace",
           "APPTAINERENV_TMPDIR": "/gg_tmp/runtime/tmp",
           "SGE_TASK_ID": "1", "JOB_ID": "100"}
    command = "apptainer exec --bind " + scratch + ":/gg_tmp --bind /work/project:/workspace"
    return command, env


def test_version_context_reuses_only_reviewed_managed_scratch():
    import version_report_identity as versions
    script_sha = hashlib.sha256((SUPPORT / "gg_versions.sh").read_bytes()).hexdigest()
    assert script_sha == versions.MANAGED_SCRATCH_INVENTORY_SHA256
    first, env = inventory_context()
    second, other = inventory_context("/scratch/task.2")
    other.update(SGE_TASK_ID="2", JOB_ID="101")
    def identity(command, values, script=script_sha):
        return versions.version_context_identity(command, script, environ=values)
    assert identity(first, env) == identity(second, other)
    assert identity(first, env, "custom-script") != identity(second, other, "custom-script")
    assert identity(first, env) != identity(first + " --cleanenv", env)
    assert identity(first, env) != identity(first.replace(":/workspace", ":/workspace:ro"), env)
    for key in ("PATH", "PYTHONPATH", "LD_LIBRARY_PATH", "GG_TMP_WORKSPACE_ID", "CUSTOM_CONFIG"):
        assert identity(first, env) != identity(first, dict(env, **{key: "/different"})), key


@pytest.mark.parametrize("field,value", [
    ("PATH", "{scratch}/bin:/usr/bin"),
    ("PYTHONPATH", "/gg_tmp/custom-library"),
    ("CUSTOM_CONFIG", "{scratch}/config"),
    ("APPTAINERENV_GG_TMP_HOST_ROOT", "/mismatched/root"),
    ("TMPDIR", "{scratch}/../other"),
    ("APPTAINER_BINDPATH", "{scratch}:/gg_tmp,{scratch}/tools:/usr/bin"),
    ("GG_COMMON_TMP_ROOT", "/different/storage"),
])
def test_version_context_keeps_literal_custom_scratch(field, value):
    import version_report_identity as versions
    contexts = []
    for scratch in ("/scratch/task.1", "/scratch/task.2"):
        command, env = inventory_context(scratch)
        env[field] = value.format(scratch=scratch)
        contexts.append(versions.version_context_identity(
            command, versions.MANAGED_SCRATCH_INVENTORY_SHA256, environ=env))
    assert contexts[0] != contexts[1]


def test_version_context_preserves_host_identity(monkeypatch):
    import version_report_identity as versions
    command, env = inventory_context()
    before = versions.version_context_identity(command, versions.MANAGED_SCRATCH_INVENTORY_SHA256, environ=env)
    uname = versions.platform.uname()
    monkeypatch.setattr(versions.platform, "uname", lambda: uname._replace(node="another-host"))
    assert before != versions.version_context_identity(command, versions.MANAGED_SCRATCH_INVENTORY_SHA256, environ=env)


def test_version_context_retains_apptainer_source_only_bindings():
    import version_report_identity as versions
    def identity(scratch, bindings):
        command, env = inventory_context(scratch)
        env.update(APPTAINER_BIND=bindings, SINGULARITY_BIND=bindings)
        return versions.version_context_identity(command, versions.MANAGED_SCRATCH_INVENTORY_SHA256, environ=env)
    one, two = "/scratch/task.1", "/scratch/task.2"
    stable = "/site/reference,/site/tools"
    assert identity(one, stable) == identity(two, stable)
    assert identity(one, stable) != identity(one, "/different/reference,/site/tools")
    # A source-only mount in scratch remains a distinct literal context.
    assert identity(one, stable + "," + one) != identity(two, stable + "," + two)
    assert versions._scratch_binds(stable + ",", one, "/gg_tmp") is None


def test_version_collection_coordination_is_bounded_and_context_scoped(tmp_path):
    import version_report_identity as versions
    paths = [tmp_path / (f"{i:064x}" + ".log") for i in range(1000)]
    locks = {versions.collection_lock_path(path) for path in paths}
    assert 1 < len(locks) <= 64
    assert all(path.parent == tmp_path for path in locks)
    assert versions.collection_lock_path(paths[0]) != versions.cache_lock_path(paths[0])
    assert not list(tmp_path.iterdir())  # Computing lock names creates no per-context files.


def test_cache_copy_uses_exact_verified_bytes_and_distinguishes_miss(tmp_path, monkeypatch):
    import version_report_identity as versions
    path = tmp_path / "cache.log"
    payload = b"verified inventory\n"
    path.write_bytes(payload)
    path.with_suffix(".json").write_text(json.dumps({"schema_version": 1, "key": "fixture",
                                                   "sha256": hashlib.sha256(payload).hexdigest()}))
    read = versions.read_bytes
    calls = []
    def replace_after_read(source):
        raw = read(source)
        if source == path:
            calls.append(source)
            path.write_bytes(b"replaced after read\n")
        return raw
    monkeypatch.setattr(versions, "read_bytes", replace_after_read)
    target = tmp_path / "out.log"
    assert versions.copy_verified_cache(path, "fixture", target)
    assert target.read_bytes() == payload and len(calls) == 1
    command = [sys.executable, str(SUPPORT / "version_report_identity.py"), "copy-cache",
               "--cache-file", str(path), "--key", "fixture", "--destination", str(target), "--if-ready"]
    assert subprocess.run(command, capture_output=True).returncode == 3
    assert target.read_bytes() == payload
    path.write_bytes(payload)
    target.unlink()
    target.mkdir()
    assert subprocess.run(command, capture_output=True).returncode not in (0, 3)


def test_cache_copy_does_not_accept_symlink_or_wrong_key(tmp_path):
    import version_report_identity as versions
    path = tmp_path / "cache.log"
    path.write_bytes(b"versions\n")
    metadata = path.with_suffix(".json")
    metadata.write_text(json.dumps({"schema_version": 1, "key": "expected",
                                   "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}))
    assert versions.verified_cache_bytes(path, "wrong") is None
    saved = tmp_path / "metadata.json"
    metadata.rename(saved)
    metadata.symlink_to(saved)
    assert versions.verified_cache_bytes(path, "expected") is None


def test_interrupted_retirement_flushes_completed_directory_and_resumes(tmp_path, monkeypatch):
    root = tmp_path / "versions"
    root.mkdir()
    for name in ["one.log", "two.log"]:
        (root / name).write_bytes(name.encode())
    unlink, sync = Path.unlink, store._sync_dir
    events = []
    def interrupted(path, *args, **kwargs):
        if path == root / "two.log":
            raise RuntimeError("retirement interrupted")
        result = unlink(path, *args, **kwargs)
        if path == root / "one.log":
            events.append("removed-one")
        return result
    def synced(path):
        events.append("synced-" + path.name)
        return sync(path)
    monkeypatch.setattr(Path, "unlink", interrupted)
    monkeypatch.setattr(store, "_sync_dir", synced)
    with pytest.raises(RuntimeError, match="retirement interrupted"):
        pack(root, operation_id="interrupted-directory-flush")
    assert events.index("removed-one") < len(events) - 1 and events[-1] == "synced-versions"
    assert store.archived_bytes(root / "one.log") == b"one.log"
    assert (root / "two.log").read_bytes() == b"two.log"
    monkeypatch.setattr(Path, "unlink", unlink)
    assert pack(root, operation_id="interrupted-directory-flush")["removed_this_call"] == 1


def test_flat_record_collection_preserves_opaque_lock_namespaces(tmp_path):
    root = tmp_path / "version_inventory"
    root.mkdir()
    (root / "fixture.log").write_bytes(b"verified version body")
    control = root / "fixture.log.lock" / "gate"
    control.mkdir(parents=True)
    outside = tmp_path / "unrelated-control"
    outside.mkdir()
    (outside / "owner.json").write_bytes(b"coordination state")
    pointer = control / "owner"
    pointer.symlink_to(outside, target_is_directory=True)
    before = pointer.lstat().st_ino
    assert pack(root)["removed_files"] == 1
    assert store.archived_bytes(root / "fixture.log") == b"verified version body"
    assert pointer.is_symlink() and pointer.lstat().st_ino == before
    assert (outside / "owner.json").read_bytes() == b"coordination state"


def coarse_database_stamps(monkeypatch):
    original = store.signature
    def coarse(path):
        value = original(path)
        return (*value[:4], 0, 0, *value[6:]) if Path(path).name == store.DATABASE else value
    monkeypatch.setattr(store, "signature", coarse)


@pytest.mark.parametrize("mutation", ["corrupt_sha", "unsafe_path"])
def test_same_stamp_sqlite_commits_invalidate_cached_reads(tmp_path, monkeypatch, mutation):
    root = tmp_path / "versions"
    root.mkdir()
    path = root / "run.test.log"
    path.write_bytes(b"exact")
    coarse_database_stamps(monkeypatch)
    pack(root)
    assert store.archived_bytes(path) == b"exact"
    database = root / store.DATABASE
    before = store.signature(database)
    with sqlite3.connect(database) as db:
        if mutation == "corrupt_sha":
            db.execute("UPDATE files SET sha256=?", ("0" * 64,))
        else:
            db.execute("UPDATE files SET path='../outside.log'")
    assert store.signature(database) == before
    with pytest.raises(ValueError, match="corrupt" if mutation == "corrupt_sha" else "Unsafe"):
        if mutation == "corrupt_sha":
            store.archived_bytes(path)
        else:
            store.restore(root, writers_stopped=True)
    assert not path.exists() and not (tmp_path / "outside.log").exists()


def test_observation_fence_sees_sqlite_commit_with_coarse_stamps(tmp_path, monkeypatch):
    root = tmp_path / "observations"
    attempt = closed_attempt(root)
    coarse_database_stamps(monkeypatch)
    original = observer.path_signature
    def coarse(path):
        value = original(path)
        return (*value[:4], 0, 0) if value is not None and Path(path).name == store.DATABASE else value
    monkeypatch.setattr(observer, "path_signature", coarse)
    pack(root)
    with pytest.raises(ValueError, match="changed"):
        with observer.observe_files():
            observer.read_regular_json(attempt / "run.json")
            with sqlite3.connect(root / store.DATABASE) as db:
                db.execute("UPDATE files SET sha256=?", ("0" * 64,))


def test_tied_cache_timestamps_keep_latest_publication(tmp_path):
    import version_report_identity as versions
    root = tmp_path / "version_inventory"
    versions.private_cache(root)
    keys = [f"{i:064x}" for i in range(3)]
    for i, key in enumerate(keys):
        path = root / (key + ".log")
        raw = f"tool version {i}\n".encode()
        path.write_bytes(raw)
        (root / (key + ".json")).write_text(json.dumps({"schema_version": 1, "key": key,
                                                       "sha256": hashlib.sha256(raw).hexdigest()}))
        os.utime(path, ns=(0, 0))
        pack(root)
        store.pack(root, writers_stopped=True, cache_limit=1)
        assert versions.cache_ready(path, key)
        assert all(not versions.cache_ready(root / (old + ".log"), old) for old in keys[:i])
        with sqlite3.connect(root / store.DATABASE) as db:
            assert db.execute("SELECT mtime_ns FROM files WHERE path=?", (path.name,)).fetchone() == (0,)


def test_observation_inventory_overlaps_independent_run_reads(tmp_path, monkeypatch):
    import threading
    root = tmp_path / "observations"
    closed = [closed_attempt(root, i) for i in range(8)]
    live = closed_attempt(root, 8, "started")
    original = store._read_source
    lock = threading.Lock()
    overlap = threading.Event()
    active = 0
    def read(path, **kwargs):
        nonlocal active
        if Path(path).name != "run.json":
            return original(path, **kwargs)
        with lock:
            active += 1
            if active >= 2:
                overlap.set()
        try:
            assert overlap.wait(2), "run headers were serialized"
            return original(path, **kwargs)
        finally:
            with lock:
                active -= 1
    monkeypatch.setattr(store, "_read_source", read)
    expected = sorted(str(p.relative_to(root)) for directory in closed for p in directory.glob("*.json"))
    assert store._inventory(root, 100) == expected
    assert (live / "run.json").exists() and active == 0


def test_observation_prefetch_rejects_symlink_before_read(tmp_path):
    root = tmp_path / "observations"
    root.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    path = outside / "run.json"
    path.write_bytes(b"do not read or retire")
    (root / ("a" * 32)).symlink_to(outside, target_is_directory=True)
    with pytest.raises(ValueError, match="Symlinked"):
        pack(root)
    assert path.read_bytes() == b"do not read or retire" and not (root / store.DATABASE).exists()


def test_snapshot_checks_only_bounded_database_headers(tmp_path, monkeypatch):
    root = tmp_path / "versions"
    root.mkdir()
    for i in range(100):
        (root / f"run.{i}.log").write_bytes(f"version {i}".encode())
    pack(root)
    original = os.fdopen
    sizes = []
    class HeaderReader:
        def __init__(self, stream):
            self.stream = stream
        def __enter__(self):
            self.stream.__enter__()
            return self
        def __exit__(self, *args):
            return self.stream.__exit__(*args)
        def fileno(self):
            return self.stream.fileno()
        def read(self, size=-1):
            sizes.append(size)
            return self.stream.read(size)
    monkeypatch.setattr(store.os, "fdopen", lambda *args, **kwargs: HeaderReader(original(*args, **kwargs)))
    monkeypatch.setattr(store, "_file_sha", lambda *_: pytest.fail("full database hashing during lookup"))
    with store.read_snapshot():
        for i in range(100):
            assert store.archived_bytes(root / f"run.{i}.log") == f"version {i}".encode()
    assert sizes and -1 not in sizes and sum(sizes) <= 400


def test_snapshot_threads_share_identities_but_not_sqlite_connections(tmp_path, monkeypatch):
    import concurrent.futures
    import threading

    root = tmp_path / "versions"
    root.mkdir()
    for index in range(64):
        (root / f"run.{index}.log").write_bytes(str(index).encode())
    pack(root)
    original, headers, lock = store._db_signature, [], threading.Lock()
    def signature(path):
        with lock:
            headers.append(path)
        return original(path)
    monkeypatch.setattr(store, "_db_signature", signature)
    barrier = threading.Barrier(4)
    def read(offset):
        barrier.wait(timeout=10)
        return [store.archived_bytes(root / f"run.{index}.log") for index in range(offset, 64, 4)]
    with store.read_snapshot():
        reader = store.snapshot_reader(read)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(reader, range(4)))
    assert results == [[str(index).encode() for index in range(offset, 64, 4)] for offset in range(4)]
    assert len(headers) <= 6  # initial identity, four opens, final identity


def test_snapshot_does_not_reuse_a_closed_lru_connection(tmp_path):
    roots = []
    for index in range(10):
        root = tmp_path / str(index) / "versions"
        root.mkdir(parents=True)
        (root / "run.log").write_bytes(str(index).encode())
        pack(root)
        roots.append(root)
    with store.read_snapshot():
        for index, root in enumerate(roots):
            assert store.archived_bytes(root / "run.log") == str(index).encode()
        assert store.archived_bytes(roots[0] / "run.log") == b"0"


def test_copied_context_cannot_reuse_a_completed_snapshot(tmp_path):
    import contextvars
    import shutil

    root = tmp_path / "versions"
    root.mkdir()
    path = root / "run.log"
    path.write_bytes(b"original")
    pack(root)
    with store.read_snapshot():
        assert store.archived_bytes(path) == b"original"
        saved = contextvars.copy_context()
    replacement = tmp_path / "replacement.db"
    shutil.copyfile(root / store.DATABASE, replacement)
    with sqlite3.connect(replacement) as database:
        database.execute("UPDATE files SET sha256=?", ("0" * 64,))
    os.replace(replacement, root / store.DATABASE)
    with pytest.raises(ValueError, match="corrupt"):
        saved.run(store.archived_bytes, path)


@pytest.mark.parametrize("mutation", ["commit", "journal", "missing_appears"])
def test_snapshot_final_fence_rejects_metadata_changes(tmp_path, monkeypatch, mutation):
    import shutil

    root = tmp_path / "versions"
    root.mkdir()
    path = root / "run.log"
    path.write_bytes(b"original")
    pack(root)
    database = root / store.DATABASE
    coarse_database_stamps(monkeypatch)
    if mutation == "missing_appears":
        saved = tmp_path / "saved.db"
        shutil.copyfile(database, saved)
        database.unlink()
    with pytest.raises(ValueError, match="changed|standalone"):
        with store.read_snapshot():
            assert store.archived_bytes(path) == (None if mutation == "missing_appears" else b"original")
            if mutation == "commit":
                with sqlite3.connect(database) as db:
                    db.execute("UPDATE files SET sha256=?", ("0" * 64,))
            elif mutation == "journal":
                Path(str(database) + "-journal").write_bytes(b"")
            else:
                shutil.copyfile(saved, database)


def test_collection_prefetch_preserves_order_and_bounded_read_ahead(tmp_path, monkeypatch):
    import threading
    import time
    root = tmp_path / "versions"
    root.mkdir()
    bodies = {f"{i:03d}.log": json.dumps({"workflow": "gg_gene_evolution", "number": i}).encode() for i in range(64)}
    for key, raw in bodies.items():
        (root / key).write_bytes(raw)
    identities = {key: list(store.signature(root / key)) for key in bodies}
    original_read, original_fields = store._read_source, store._fields
    lock, overlap = threading.Lock(), threading.Event()
    active = peak = started = 0
    checked = False
    def read(path, **kwargs):
        nonlocal active, peak, started
        with lock:
            active += 1
            peak = max(peak, active)
            started += 1
            if active >= 2:
                overlap.set()
        try:
            assert overlap.wait(2), "metadata source bodies were serialized"
            return original_read(path, **kwargs)
        finally:
            with lock:
                active -= 1
    def fields(raw):
        nonlocal checked
        if not checked:
            checked = True
            # Completed future results must not accumulate for the full input.
            time.sleep(0.03)
            with lock:
                assert 2 <= started <= 16
        return original_fields(raw)
    monkeypatch.setattr(store, "_read_source", read)
    monkeypatch.setattr(store, "_fields", fields)
    result = pack(root, operation_id="bounded-source-prefetch")
    assert result["removed_files"] == len(bodies) and active == 0 and 2 <= peak <= 16
    with sqlite3.connect(root / store.DATABASE) as db:
        assert [r[0] for r in db.execute("SELECT path FROM files ORDER BY rowid")] == sorted(bodies)
        assert {key: json.loads(value) for key, value in db.execute("SELECT path,source_identity FROM operation_files")} == identities
    assert {key: store.archived_bytes(root / key) for key in bodies} == bodies


def test_collection_prefetch_failure_joins_workers_and_keeps_sources(tmp_path, monkeypatch):
    import threading
    import time
    root = tmp_path / "versions"
    root.mkdir()
    bodies = {f"{i:03d}.log": f"version {i}".encode() for i in range(8)}
    for key, raw in bodies.items():
        (root / key).write_bytes(raw)
    original = store._read_source
    other_started, lock = threading.Event(), threading.Lock()
    active = 0
    def read(path, **kwargs):
        nonlocal active
        with lock:
            active += 1
        try:
            if Path(path).name == "000.log":
                assert other_started.wait(2), "failed read did not overlap another worker"
                raise ValueError("prefetched source failed validation")
            other_started.set()
            time.sleep(0.02)
            return original(path, **kwargs)
        finally:
            with lock:
                active -= 1
    monkeypatch.setattr(store, "_read_source", read)
    with pytest.raises(ValueError, match="prefetched source failed validation"):
        pack(root)
    assert active == 0 and not (root / store.DATABASE).exists()
    assert not list(root.glob(store.DATABASE + ".partial.*"))
    assert {key: (root / key).read_bytes() for key in bodies} == bodies


@pytest.mark.parametrize("name", ["index", "index-by-subdir"])
def test_native_index_read_budget_stays_serial(tmp_path, monkeypatch, name):
    from gene_family_output_store import archive_completed_outputs, orthogroup_id_from_name
    root = tmp_path / "orthogroup"
    families = [f"OG{i:07d}" for i in range(16)]
    for subdir in ("mafft", "muscle"):
        directory = root / subdir
        directory.mkdir(parents=True)
        for family in families:
            (directory / (family + ".aln.fa")).write_bytes(b">gene\nACGT\n")
    assert archive_completed_outputs(root, "orthogroup", families, orthogroup_id_from_name, include_incomplete=True)
    directory = root / ".gg_store" / name
    assert len(list(directory.glob("*.json"))) >= 2
    def no_pool(*args, **kwargs):
        pytest.fail("128 MiB native index records must not be prefetched concurrently")
    monkeypatch.setattr(store, "ThreadPoolExecutor", no_pool)
    assert pack(directory)["removed_files"] >= 2


def test_prefetched_source_mutation_with_same_signature_prevents_publication(tmp_path, monkeypatch):
    root = tmp_path / "versions"
    root.mkdir()
    bodies = {f"{i:03d}.log": b"original" for i in range(8)}
    for key, raw in bodies.items():
        (root / key).write_bytes(raw)
    path = root / "000.log"
    identity = store.signature(path)
    signature, fields = store.signature, store._fields
    changed = False
    def same_stamp(candidate):
        return identity if Path(candidate) == path else signature(candidate)
    def mutate(raw):
        nonlocal changed
        if not changed:
            changed = True
            path.write_bytes(b"modified")
        return fields(raw)
    monkeypatch.setattr(store, "signature", same_stamp)
    monkeypatch.setattr(store, "_fields", mutate)
    with pytest.raises(ValueError, match="Metadata source changed before publication"):
        pack(root)
    assert not (root / store.DATABASE).exists()
    assert path.read_bytes() == b"modified"
    assert all((root / key).read_bytes() == value for key, value in bodies.items() if key != path.name)


def test_prefetch_caller_failure_joins_readers_before_cleanup(tmp_path, monkeypatch):
    import threading
    import time
    root = tmp_path / "versions"
    root.mkdir()
    bodies = {f"{i:03d}.log": b"original" for i in range(8)}
    for key, raw in bodies.items():
        (root / key).write_bytes(raw)
    original = store._read_source
    other_started, failed, lock = threading.Event(), threading.Event(), threading.Lock()
    active = 0
    def read(path, **kwargs):
        nonlocal active
        with lock:
            active += 1
        try:
            if Path(path).name == "000.log":
                assert other_started.wait(2)
            else:
                other_started.set()
                assert failed.wait(2)
                time.sleep(0.02)
            return original(path, **kwargs)
        finally:
            with lock:
                active -= 1
    def caller_failed(raw):
        failed.set()
        raise ValueError("collector caller failed")
    monkeypatch.setattr(store, "_read_source", read)
    monkeypatch.setattr(store, "_fields", caller_failed)
    with pytest.raises(ValueError, match="collector caller failed"):
        pack(root)
    assert active == 0 and not (root / store.DATABASE).exists()
    assert {key: (root / key).read_bytes() for key in bodies} == bodies


@pytest.mark.parametrize("archived", [False, True])
@pytest.mark.parametrize("in_place", [False, True])
def test_materialize_families_with_packed_provenance(tmp_path, archived, in_place):
    from gene_family_output_store import (
        GeneFamilyOutputStore,
        archive_completed_outputs,
        orthogroup_id_from_name,
    )
    root = tmp_path / "orthogroup"
    families = ["OG0000001", "OG0000002"]
    expected = {}
    for family in families:
        for subdir, name, raw in (
            ("mafft", family + "_cds.aln.fa", b">gene\nACGT\n"),
            ("artifact_provenance", family + ".clipkit.json",
             json.dumps({"schema_version": 1, "family_id": family, "step": "clipkit"}).encode()),
        ):
            path = root / subdir / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(raw)
            os.utime(path, ns=(123000000000, 123000000000))
            expected[path.relative_to(root)] = (raw, path.stat().st_mtime_ns)
    directory = root / "artifact_provenance"
    pack(directory)
    database = directory / store.DATABASE
    before = hashlib.sha256(database.read_bytes()).hexdigest()
    if archived:
        archive_completed_outputs(root, "orthogroup", families, orthogroup_id_from_name,
                                  include_incomplete=True)
    destination = root if in_place else tmp_path / "restored"
    restored = GeneFamilyOutputStore(root).materialize_families(
        {families[0]}, orthogroup_id_from_name, destination_root=destination)
    assert destination / "artifact_provenance" / (families[0] + ".clipkit.json") in restored
    for relative, (raw, mtime_ns) in expected.items():
        path = destination / relative
        if families[0] in relative.name:
            assert path.read_bytes() == raw
            assert path.stat().st_mtime_ns == mtime_ns
        elif not in_place:
            assert not path.exists()
    assert hashlib.sha256(database.read_bytes()).hexdigest() == before
    assert not (directory / (families[1] + ".clipkit.json")).exists()


def test_materialize_packed_provenance_propagates_missing_record(tmp_path, monkeypatch):
    import gene_family_output_store as output_store
    root = tmp_path / "orthogroup"
    directory = root / "artifact_provenance"
    directory.mkdir(parents=True)
    (directory / "OG0000001.clipkit.json").write_bytes(b'{"step":"clipkit"}\n')
    pack(directory)
    monkeypatch.setattr(output_store, "archived_bytes", lambda *_args, **_kwargs: None)
    with pytest.raises(output_store.ArchiveStoreError, match="Archived metadata disappeared"):
        output_store.GeneFamilyOutputStore(root).materialize_family(
            "OG0000001", output_store.orthogroup_id_from_name,
            destination_root=tmp_path / "restored")
