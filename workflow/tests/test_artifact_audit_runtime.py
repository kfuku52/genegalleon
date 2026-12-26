"""Full-audit consistency, progress protocol and bounded reuse regressions."""
import argparse
import concurrent.futures
import hashlib
import importlib
import io
import json
import os
import subprocess
import sys
import threading
import time
from collections import Counter
from pathlib import Path

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
sys.path.insert(0, str(SUPPORT))
provenance = importlib.import_module("artifact_provenance")
runtime = importlib.import_module("artifact_audit_runtime")
store_module = importlib.import_module("gene_family_output_store")
AuditDigests, AuditProgress = runtime.AuditDigests, runtime.AuditProgress
source_identity, validate_observation = runtime.source_identity, runtime.validate_observation
ArchiveStoreError, GeneFamilyOutputStore = store_module.ArchiveStoreError, store_module.GeneFamilyOutputStore
INDEX_EPOCH_FILE, INDEX_UPDATE_FILE = store_module.INDEX_EPOCH_FILE, store_module.INDEX_UPDATE_FILE


@pytest.mark.parametrize(("inventory", "denied"), [
    (source_identity, "."),
    (runtime.directory_signature, "."),
    (runtime.directory_signature, "nested"),
    (provenance._directory_digest, "."),
    (provenance._directory_digest, "nested"),
    (provenance.orthofinder_logical_records, "."),
    (provenance.orthofinder_logical_records, "nested"),
])
def test_inventory_propagates_scan_failure(tmp_path, monkeypatch, inventory, denied):
    (tmp_path / "top.py").write_bytes(b"top")
    (tmp_path / "nested").mkdir()
    (tmp_path / "nested/member").write_bytes(b"member")
    error = PermissionError("inventory denied")
    scandir = os.scandir

    def fail_scan(path):
        if Path(path) == tmp_path / denied:
            raise error
        return scandir(path)

    monkeypatch.setattr(os, "scandir", fail_scan)
    with pytest.raises(PermissionError) as caught:
        inventory(tmp_path)
    assert caught.value is error


@pytest.fixture
def directory_scans(monkeypatch):
    scans = Counter()
    scandir = os.scandir

    def count_scan(path):
        scans[Path(path)] += 1
        return scandir(path)

    monkeypatch.setattr(os, "scandir", count_scan)
    return scans


def test_source_identity_only_reads_top_level_python_sources(tmp_path, directory_scans):
    sources = {".hidden.py": b"hidden", "module.py": b"module"}
    for name, data in sources.items():
        (tmp_path / name).write_bytes(data)
    (tmp_path / "other.txt").write_bytes(b"other")
    (tmp_path / "nested").mkdir()
    (tmp_path / "nested/extra.py").write_bytes(b"extra")
    hashes = {"workflow/support/" + name: hashlib.sha256(data).hexdigest() for name, data in sources.items()}
    expected = hashlib.sha256(json.dumps(hashes, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    assert source_identity(tmp_path) == expected
    assert directory_scans == {tmp_path: 1}


def test_source_identity_includes_every_module_above_the_old_256_file_limit(tmp_path):
    for index in range(257):
        (tmp_path / f"module_{index:04d}.py").write_text(f"VALUE = {index}\n")
    before = source_identity(tmp_path)
    (tmp_path / "module_0256.py").write_text("VALUE = 'changed'\n")
    assert source_identity(tmp_path) != before


def test_source_identity_retains_a_finite_file_count_boundary(tmp_path):
    for index in range(runtime.MAX_SOURCE_FILES):
        (tmp_path / f"module_{index:04d}.py").write_text("")
    assert len(source_identity(tmp_path)) == 64
    (tmp_path / "overflow.py").write_text("")
    with pytest.raises(ValueError, match="source closure exceeds bound"):
        source_identity(tmp_path)


def test_source_identity_rejects_oversized_sources_before_reading(tmp_path, monkeypatch):
    path = tmp_path / "large.py"
    with path.open("wb") as handle:
        handle.truncate(runtime.MAX_SOURCE_FILE_BYTES + 1)
    def reject_read(_path):
        raise AssertionError("oversized source must not be read")
    monkeypatch.setattr(Path, "read_bytes", reject_read)
    with pytest.raises(ValueError, match="source closure exceeds bound"):
        source_identity(tmp_path)


def test_source_identity_still_rejects_symlinks(tmp_path):
    source = tmp_path / "source.txt"
    source.write_text("VALUE = 1\n")
    (tmp_path / "alias.py").symlink_to(source)
    with pytest.raises(ValueError, match="Symlinked audit source"):
        source_identity(tmp_path)


def test_directory_signature_includes_all_entries_in_path_order(tmp_path, directory_scans):
    (tmp_path / "a.tsv").touch()
    (tmp_path / "a/.empty").mkdir(parents=True)
    (tmp_path / "a/z").touch()
    (tmp_path / ".hidden").touch()
    names = [".hidden", "a", "a/.empty", "a/z", "a.tsv"]
    assert runtime.directory_signature(tmp_path) == tuple((name, runtime.signature(tmp_path / name)) for name in names)
    assert directory_scans == {tmp_path: 1, tmp_path / "a": 1, tmp_path / "a/.empty": 1}


@pytest.mark.parametrize("root", [Path("."), Path("data/run 1"), Path("data/../data")])
def test_directory_inventories_keep_relative_spelling_without_relative_to(tmp_path, monkeypatch, root):
    monkeypatch.chdir(tmp_path)
    nested = root / "data"
    nested.mkdir(parents=True)
    member = nested / ".sample β"
    member.touch()
    expected = tuple((str(path.relative_to(root)), runtime.signature(path)) for path in (nested, member))
    relative = member.relative_to(root).as_posix().encode("utf-8")
    record = len(relative).to_bytes(8, "big") + relative + hashlib.sha256(b"").digest() + bytes(8)

    def reject_relative_to(*args, **kwargs):
        pytest.fail("The inventory already supplies descendants of the root")

    with monkeypatch.context() as patch:
        patch.setattr(Path, "relative_to", reject_relative_to)
        assert runtime.directory_signature(root) == expected
        assert provenance._directory_digest(root) == (hashlib.sha256(record).hexdigest(), 0, 1)


@pytest.mark.parametrize(("inventory", "error"), [
    (runtime.directory_signature, ValueError),
    (provenance._directory_digest, provenance.ProvenanceError),
])
def test_inventory_rejects_directory_symlink_without_descending(tmp_path, directory_scans, inventory, error):
    root = tmp_path / "root"
    root.mkdir()
    target = tmp_path / "target"
    target.mkdir()
    (root / "link").symlink_to(target, target_is_directory=True)
    with pytest.raises(error, match="Symlinked"):
        inventory(root)
    assert directory_scans == {root: 1}


def test_raw_directory_hash_and_count_share_one_walk(tmp_path, directory_scans):
    root = tmp_path / 'alignments'
    (root / 'nested').mkdir(parents=True)
    (root / 'a.fa').write_text('>a\nAA\n')
    (root / 'nested/b.fa').write_text('>b\nBB\n')
    expected = provenance.sha256_path(root)
    directory_scans.clear()
    assert provenance.raw_or_zip_directory_digest(root) == (*expected[:2], 2)
    assert directory_scans == {root: 1, root / 'nested': 1}


def test_raw_directory_propagates_disappearance_after_logical_inventory(tmp_path, monkeypatch):
    member = tmp_path / "member"
    member.touch()
    logical_records = provenance.orthofinder_logical_records

    def remove_member(root, *, observe, children):
        assert children == [member]
        assert logical_records(root, observe=observe, children=children) is None
        member.unlink()
        return None

    monkeypatch.setattr(provenance, "orthofinder_logical_records", remove_member)
    with pytest.raises(FileNotFoundError) as caught:
        provenance._directory_digest(tmp_path)
    assert caught.value.filename == str(member)


def test_raw_directory_propagates_member_lstat_failure(tmp_path, monkeypatch):
    member = tmp_path / "member"
    member.touch()
    denied = PermissionError("member denied")
    lstat = Path.lstat

    def deny_member(path):
        if path == member:
            raise denied
        return lstat(path)

    monkeypatch.setattr(Path, "lstat", deny_member)
    with pytest.raises(PermissionError) as caught:
        provenance._directory_digest(tmp_path)
    assert caught.value is denied


def test_raw_directory_classifies_once_before_hashing_only_regular_files(tmp_path, monkeypatch):
    nested = tmp_path / "nested"
    nested.mkdir()
    fifo = nested / "pipe"
    os.mkfifo(fifo)
    member = nested / "source"
    member.write_bytes(b"abc")
    observed = []
    probes = []
    hashed = []
    original_stat, original_lstat = os.stat, os.lstat
    sha256_path = provenance.sha256_path

    def count_stat(path, *args, **kwargs):
        if path in (nested, fifo, member):
            probes.append((path, kwargs.get("follow_symlinks", True)))
        return original_stat(path, *args, **kwargs)

    def count_lstat(path, *args, **kwargs):
        if path in (nested, fifo, member):
            probes.append((path, False))
        return original_lstat(path, *args, **kwargs)

    def hash_member(path):
        assert path == member
        assert probes == [(nested, False), (fifo, False), (member, False)]
        hashed.append(path)
        return sha256_path(path)

    monkeypatch.setattr(os, "stat", count_stat)
    monkeypatch.setattr(os, "lstat", count_lstat)
    monkeypatch.setattr(provenance, "observe_path", observed.append)
    monkeypatch.setattr(provenance, "sha256_path", hash_member)
    assert provenance._directory_digest(tmp_path)[1:] == (3, 1)
    assert hashed == [member]
    assert observed == [tmp_path, nested, fifo, member, member]


def test_directory_digest_shapes_share_query_proof_and_final_content_fence(tmp_path, monkeypatch):
    root = tmp_path / 'alignments'
    root.mkdir()
    source = root / 'a.fa'
    source.write_bytes(b'abc')
    original = provenance.cached_sha256_file
    reads = []
    def digest(path):
        reads.append(path)
        return original(path)
    monkeypatch.setattr(provenance, 'cached_sha256_file', digest)
    with provenance.digest_observation() as memo:
        logical = provenance.raw_or_zip_directory_digest(root)
        assert provenance.sha256_path(root) == (*logical[:2], 'directory')
        assert len(reads) == 1
    assert len(reads) == 2
    assert memo.metrics()['digest_revalidation_reads'] == 1


def test_directory_query_rehashes_content_even_with_unchanged_metadata(tmp_path, monkeypatch):
    root = tmp_path / 'alignments'
    root.mkdir()
    source = root / 'a.fa'
    source.write_bytes(b'abc')
    before = runtime.signature(root)
    members = runtime.directory_signature(root)
    monkeypatch.setattr(runtime, 'signature', lambda _path: before)
    monkeypatch.setattr(runtime, 'directory_signature', lambda _path: members)
    with pytest.raises(ValueError, match='content changed before publication'):
        with provenance.digest_observation():
            provenance.raw_or_zip_directory_digest(root)
            source.write_bytes(b'xyz')


def test_query_digest_session_rehashes_unique_sources_and_never_reuses_across_queries(tmp_path, monkeypatch):
    path = tmp_path / 'source'
    path.write_bytes(b'abc')
    original = provenance.cached_sha256_file
    calls = []
    def compute(source):
        calls.append(source)
        return original(source)
    monkeypatch.setattr(provenance, 'cached_sha256_file', compute)
    with provenance.digest_observation():
        first = provenance.sha256_path(path)
        assert provenance.sha256_path(path) == first
        assert len(calls) == 1
    assert len(calls) == 2  # final content fence
    with provenance.digest_observation():
        assert provenance.sha256_path(path) == first
    assert len(calls) == 4


def test_query_final_content_fence_rejects_change_even_with_unchanged_signature(tmp_path, monkeypatch):
    path = tmp_path / 'source'
    path.write_bytes(b'abc')
    fixed = runtime.signature(path)
    monkeypatch.setattr(runtime, 'signature', lambda path: fixed)
    with pytest.raises(ValueError, match='content changed before publication'):
        with provenance.digest_observation():
            provenance.sha256_path(path)
            path.write_bytes(b'xyz')


def test_query_digest_session_restores_persistent_cache_on_error(tmp_path):
    provenance.configure_digest_cache(tmp_path / 'cache.db')
    previous = provenance.digest_cache().database
    try:
        with pytest.raises(RuntimeError):
            with provenance.digest_observation():
                assert provenance.digest_cache() is None
                raise RuntimeError('interrupted query')
        assert provenance.digest_cache().database == previous
        assert provenance._DIGEST_OBSERVATION.get() is None
    finally:
        provenance.configure_digest_cache(None)

@pytest.mark.parametrize('layout', ['raw', 'zip'])
def test_whole_store_fingerprint_reads_each_content_once_without_metadata_hashing(tmp_path, monkeypatch, layout):
    logical = fixture(tmp_path)
    for subdir, name in [('stat_branch', 'OG0000000_stat.branch.tsv'), ('alignment', 'OG0000000.fa')]:
        path = logical / subdir / name
        path.parent.mkdir()
        path.write_bytes(b'actual source content\n')
    if layout == 'zip':
        catalog = tmp_path / 'families.txt'
        catalog.write_text('OG0000000\n')
        subprocess.run([sys.executable, str(SUPPORT / 'gene_family_output_store.py'),
            'convert-storage', '--root', str(logical), '--mode', 'orthogroup', '--to', 'zip',
            '--family-id-file', str(catalog), '--progress-interval', '0'], check=True, capture_output=True)
    expected = provenance.gene_family_store_digest(logical)
    def reject(*args):
        raise AssertionError('metadata lookup must not hash contents')
    monkeypatch.setattr(store_module, '_sha256_path', reject)
    reads = []
    original = provenance.sha256_stream
    def read(handle):
        reads.append(1)
        return original(handle)
    monkeypatch.setattr(provenance, 'sha256_stream', read)
    with store_module.read_only_observation():
        actual = provenance.gene_family_store_digest(logical)
    assert actual == expected
    assert expected[2] == 2
    assert len(reads) == expected[2]


@pytest.mark.parametrize('kind', ['directory', 'fifo', 'symlink'])
def test_memo_cannot_classify_existing_optional_output_as_absent(tmp_path, kind):
    root = tmp_path / 'logical'
    path = root / 'optional/OG0000000.tsv'
    path.parent.mkdir(parents=True)
    if kind == 'directory':
        path.mkdir()
    elif kind == 'fifo':
        os.mkfifo(path)
    else:
        path.symlink_to(tmp_path / 'missing')
    entry = {'label': 'optional', 'scope': 'logical', 'path': 'optional/OG0000000.tsv',
             'artifact_type': 'file', 'state': 'absent'}
    payload = {'schema_version': 1, 'inputs': [], 'outputs': [], 'optional_outputs': [entry]}
    status, _ = provenance.audit_manifest(payload, GeneFamilyOutputStore(root), root, tmp_path, AuditDigests())
    assert status == ('unexpected_optional_output' if kind == 'directory' else 'invalid_manifest')


@pytest.mark.parametrize('with_attempt', [False, True])
@pytest.mark.parametrize('empty_archive_state', [False, True])
def test_verify_common_input_is_read_once_then_fenced_and_attempt_bound(tmp_path, monkeypatch, with_attempt, empty_archive_state):
    import workflow_api as api
    workspace = tmp_path
    root = workspace / 'output/orthogroup'
    source = workspace / 'source'
    source.write_bytes(b'source')
    output = root / 'stat_branch/OG0000000.tsv'
    output.parent.mkdir(parents=True)
    output.write_text('output')
    attempt = workspace / ('a' * 32)
    attempt.mkdir()
    started = time.time_ns()
    monkeypatch.setenv('GG_OBSERVATION_ATTEMPT_DIR', str(attempt))
    for step in ['one', 'two']:
        argv = ['--manifest', str(root / f'artifact_provenance/OG0000000.{step}.json'),
            '--workspace-root', str(workspace), '--logical-root', str(root), '--family-id', 'OG0000000',
            '--step', step, '--input', f'source={source}', '--output', f'output={output}']
        assert provenance.dispatch(['record', *argv]) == 0
    (attempt / 'run.json').write_text(json.dumps({'schema': 'genegalleon-observation-v1',
        'attempt_id': attempt.name, 'workflow': 'gg_gene_evolution', 'started_at_ns': started,
        'finished_at_ns': time.time_ns(), 'execution_state': 'exited', 'execution_accepted': True,
        'exit_code': 0, 'accepted_exit_codes': [0]}))
    original = provenance.sha256_stream
    source_stat = source.stat()
    reads = []
    def read(handle):
        # The secure O_NOFOLLOW reader exposes a file descriptor as .name.
        # Count the actual source inode, retaining both initial and final reads.
        try:
            info = os.fstat(handle.fileno())
        except (AttributeError, io.UnsupportedOperation):
            info = None
        if info is not None and (info.st_dev, info.st_ino) == (source_stat.st_dev, source_stat.st_ino):
            reads.append(1)
        return original(handle)
    monkeypatch.setattr(provenance, 'sha256_stream', read)
    args = argparse.Namespace(root=root, workspace_root=workspace, family_id='OG0000000',
        require_step=['one', 'two'], manifest=[], profile=None, include_queue=False,
        recorded_workspace_root=None, attempt=attempt if with_attempt else None)
    state = GeneFamilyOutputStore(root).archive_root
    if empty_archive_state:
        state.mkdir()
    before = sorted(str(path.relative_to(workspace)) for path in workspace.rglob('*'))
    with store_module.read_only_observation():
        result = api.verify(args)
    assert result['completion_state'] == 'verified_declared_steps'
    assert len(reads) == 2
    assert before == sorted(str(path.relative_to(workspace)) for path in workspace.rglob('*'))
    if with_attempt:
        assert all(row['attempt_bound'] for row in result['contracts'])


@pytest.mark.parametrize('layout', ['raw', 'zip'])
@pytest.mark.parametrize('workers', [1, 2])
def test_batched_logical_digest_final_reads_preserve_readonly_observation(tmp_path, monkeypatch, layout, workers):
    logical = fixture(tmp_path, families=2)
    entries = []
    for index in range(2):
        family = f"OG{index:07d}"
        name = family + "_stat.tree.tsv"
        path = logical / 'stat_tree' / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(f"family\n{family}\n".encode())
        entries.append({'label': 'output', 'scope': 'logical', 'path': 'stat_tree/' + name,
                        'artifact_type': 'file'})
    if layout == 'zip':
        catalog = tmp_path / 'families.txt'
        catalog.write_text('OG0000000\nOG0000001\n')
        subprocess.run([sys.executable, str(SUPPORT / 'gene_family_output_store.py'),
            'convert-storage', '--root', str(logical), '--mode', 'orthogroup', '--to', 'zip',
            '--family-id-file', str(catalog), '--progress-interval', '0'], check=True, capture_output=True)
    # Any namespace-lock attempt would write on the real read-only mount.
    # Do not stub the validator, digest computation or final content fence.
    def reject_lock(*args, **kwargs):
        raise AssertionError('read-only batch attempted a namespace-lock write')
    monkeypatch.setattr(store_module, 'namespace_lock', reject_lock)
    before = sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob('*'))
    with store_module.read_only_observation():
        with provenance.digest_observation(workers=workers) as memo:
            for index, entry in enumerate(entries):
                store = GeneFamilyOutputStore(logical, family_filter=f"OG{index:07d}")
                with store.read_snapshot():
                    expected = provenance.audit_entry_digest(entry, store, logical, tmp_path)
                    assert provenance.audit_entry_digest(entry, store, logical, tmp_path, memo) == expected
        assert memo.metrics()['digest_revalidation_reads'] == 2
    assert before == sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob('*'))


def fixture(root, families=8):
    logical = root / "output/orthogroup"
    manifests = logical / "artifact_provenance"
    manifests.mkdir(parents=True)
    shared = root / "shared.tsv"
    shared.write_bytes(b"shared input\n" * 1000)
    for index in range(families):
        family = f"OG{index:07d}"
        payload = {"schema_version": 1, "family_id": family, "step": "example", "inputs": [{
            "label": "shared", "scope": "workspace", "path": "shared.tsv", "artifact_type": "file",
            "sha256": hashlib.sha256(shared.read_bytes()).hexdigest(), "size_bytes": shared.stat().st_size}],
            "outputs": []}
        (manifests / (family + ".example.json")).write_text(json.dumps(payload))
    return logical


def arguments(root, logical, report, workers=4):
    return provenance.build_parser().parse_args(["audit", "--workspace-root", str(root),
        "--logical-root", str(logical), "--mode", "orthogroup", "--output-tsv", str(report),
        "--workers", str(workers), "--progress-interval", "0"])


@pytest.mark.parametrize('workers', [1, 4])
def test_full_audit_preserves_fixed_runtime_mapping_in_manifest_workers(tmp_path, workers):
    logical = fixture(tmp_path, families=8)
    support = tmp_path / 'fixed-runtime/support'
    support.mkdir(parents=True)
    source = support / 'audit_unique_runtime_source.py'
    source.write_bytes(b'fixed runtime source\n')
    for path in (logical / 'artifact_provenance').iterdir():
        payload = json.loads(path.read_text())
        payload['inputs'] = [dict(label='runtime', scope='absolute',
            path='/script/support/' + source.name, artifact_type='file',
            sha256=hashlib.sha256(source.read_bytes()).hexdigest(), size_bytes=source.stat().st_size)]
        path.write_text(json.dumps(payload))
    report = tmp_path / 'audit.tsv'
    with provenance.runtime_support_root(support):
        assert provenance.audit(arguments(tmp_path, logical, report, workers)) == 0
    assert '\tmissing_input\t' not in report.read_text()
    assert report.read_text().count('\tcurrent\t') == 8


def test_final_audit_reopens_replaced_zip_even_with_cached_filesystem_attributes(tmp_path, monkeypatch):
    import zipfile
    logical = collection_fixture(tmp_path, 'zip', families=8)
    store = GeneFamilyOutputStore(logical)
    source = store.source_artifact('artifact_provenance', 'OG0000000.example.json').zip_path
    original_signature = runtime.signature
    frozen = original_signature(source)
    def cached_attributes(path):
        return frozen if Path(path) == source else original_signature(path)
    monkeypatch.setattr(runtime, 'signature', cached_attributes)
    monkeypatch.setattr(provenance, 'physical_audit_signature', cached_attributes)
    monkeypatch.setattr(provenance, 'GeneFamilyOutputStore', lambda root: store)
    validate = AuditDigests.validate
    def replace_before_validation(memo, *args, **kwargs):
        with zipfile.ZipFile(source) as archive:
            members = [(item.filename, archive.read(item.filename)) for item in archive.infolist()]
        replacement = source.with_suffix('.replacement')
        with zipfile.ZipFile(replacement, 'w') as archive:
            for name, body in members:
                if name.endswith('OG0000000.example.json'):
                    body = body.replace(b'example', b'changed')
                archive.writestr(name, body)
        os.replace(replacement, source)
        return validate(memo, *args, **kwargs)
    monkeypatch.setattr(AuditDigests, 'validate', replace_before_validation)
    report = tmp_path / 'audit.tsv'
    assert provenance.audit(arguments(tmp_path, logical, report)) != 0
    assert '\taudit_error\t' in report.read_text()


@pytest.mark.parametrize('layout', ['raw', 'zip', 'packed'])
@pytest.mark.parametrize('family', ['OG0000000', 'query.with.dots'])
def test_plot_arguments_are_outputs_not_manifests(tmp_path, layout, family):
    from gene_tree_plot_config import record as record_arguments

    logical = tmp_path / 'output/families'
    manifest = logical / f'artifact_provenance/{family}.tree_plot.json'
    snapshot = manifest.with_name(f'{family}.tree_plot.args.json')
    record_arguments(snapshot, logical, ['--panel1=tree'], 'taxonomic')
    assert provenance.dispatch(['record', '--workspace-root', str(tmp_path), '--logical-root', str(logical),
        '--family-id', family, '--step', 'tree_plot', '--manifest', str(manifest),
        '--output', 'tree_plot_arguments=' + str(snapshot)]) == 0
    store = GeneFamilyOutputStore(logical)
    if layout == 'zip':
        store_module.archive_completed_outputs(logical, 'orthogroup' if family.startswith('OG') else 'query2family',
            {family}, lambda _name: family, include_incomplete=True)
    elif layout == 'packed':
        import metadata_store
        metadata_store.pack(manifest.parent, writers_stopped=True, delete_originals=True)
    report = tmp_path / 'audit.tsv'
    args = arguments(tmp_path, logical, report)
    args.mode = 'orthogroup' if family.startswith('OG') else 'query2family'
    assert provenance.audit(args) == 0
    assert store.file_names('artifact_provenance') == [snapshot.name, manifest.name]
    rows = report.read_text().splitlines()
    assert len(rows) == 2 and '\ttree_plot\tcurrent\t' in rows[1]
    # A live override must still invalidate the real manifest, including after packing.
    snapshot.parent.mkdir(exist_ok=True)
    snapshot.write_text('{"arguments": ["changed"]}')
    assert provenance.audit(args) == 1
    assert '\tchanged_output\t' in report.read_text()
    assert '\tinvalid_manifest\t' not in report.read_text()
    store.delete('artifact_provenance/' + snapshot.name, family_id=family)
    assert provenance.audit(args) == 1
    assert '\tmissing_output\t' in report.read_text()


def test_missing_identity_in_real_manifest_is_not_ignored(tmp_path):
    logical = fixture(tmp_path, families=1)
    (logical / 'artifact_provenance/OG0000000.example.json').write_text('{"schema_version": 1}')
    report = tmp_path / 'audit.tsv'
    assert provenance.audit(arguments(tmp_path, logical, report)) == 1
    assert '\tinvalid_manifest\tfamily_id and step are required\t' in report.read_text()


def test_digest_reuse_single_flight_and_final_change_fence(tmp_path):
    path = tmp_path / "shared"
    path.write_bytes(b"abc")
    memo, calls, lock = AuditDigests(), [], threading.Lock()
    def compute():
        with lock:
            calls.append(1)
        time.sleep(0.01)
        data = path.read_bytes()
        return hashlib.sha256(data).hexdigest(), len(data)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(lambda _: memo.read(path, compute), range(40)))
    assert len(set(rows)) == 1 and len(calls) == 1
    assert memo.metrics()["digest_bytes_read"] == 3
    memo.validate()
    previous = path.stat()
    path.write_bytes(b"xyz")
    os.utime(path, ns=(previous.st_atime_ns, previous.st_mtime_ns))
    with pytest.raises(ValueError, match="changed before publication"):
        memo.validate()


def test_directory_membership_and_distinct_member_count_constraints(tmp_path):
    path = tmp_path / "directory"
    path.mkdir()
    child = path / "file"
    child.write_text("abc")
    memo, calls = AuditDigests(), []
    def compute():
        calls.append(1)
        return hashlib.sha256(child.read_bytes()).hexdigest(), child.stat().st_size
    memo.read(path, compute, directory=True, constraint=1)
    memo.read(path, compute, directory=True, constraint=2)
    assert len(calls) == 2
    child.write_text("xyz")
    with pytest.raises(ValueError, match="changed before publication"):
        memo.validate()


def test_coarse_filesystem_times_require_content_revalidation(tmp_path, monkeypatch):
    path = tmp_path / "source"
    path.write_bytes(b"abc")
    original = runtime.signature
    def coarse(path):
        values = original(path)
        return values[:4] + tuple(value // 1_000_000_000 * 1_000_000_000 for value in values[4:])
    monkeypatch.setattr(runtime, "signature", coarse)
    memo = AuditDigests()
    def compute():
        return hashlib.sha256(path.read_bytes()).hexdigest(), path.stat().st_size
    memo.read(path, compute)
    memo.validate()
    assert memo.metrics()["digest_revalidation_reads"] == 1
    path.write_bytes(b"xyz")
    with pytest.raises(ValueError, match="changed before publication"):
        memo.validate()


def test_guard_capacity_fails_closed_instead_of_dropping_source_checks():
    memo = AuditDigests(limit=1)
    memo.guard("one", 1, lambda: 1)
    with pytest.raises(ValueError, match="bounded capacity"):
        memo.guard("two", 2, lambda: 2)


@pytest.mark.parametrize('kind', ['content', 'guards', 'spilled_guards'])
def test_final_revalidation_refills_idle_workers_before_a_slow_window_tail(tmp_path, kind):
    """A late slow source must not leave every other reader idle at a batch boundary."""
    memo = AuditDigests(limit=2 if kind == 'spilled_guards' else 64,
                        spill_guards=kind == 'spilled_guards')
    next_window_started = threading.Event()
    validating = False
    checked = []

    def check(index):
        if index == 15:
            assert next_window_started.wait(5), 'idle readers waited for the whole batch'
        if index == 16:
            next_window_started.set()
        checked.append(index)

    try:
        for index in range(40):
            if kind == 'content':
                path = tmp_path / str(index)
                path.write_text(str(index))

                def compute(path=path, index=index):
                    if validating:
                        check(index)
                    raw = path.read_bytes()
                    return hashlib.sha256(raw).hexdigest(), len(raw)

                memo.read(path, compute)
            else:
                def read(index=index):
                    check(index)
                    return index
                memo.guard(str(index), index, read)
        validating = True
        memo.validate(workers=2)
        assert sorted(checked) == list(range(40))
        if kind == 'content':
            assert memo.metrics()['digest_revalidation_reads'] == 40
    finally:
        memo.close()


def test_revalidation_submission_window_does_not_eagerly_consume_all_sources():
    consumed, results, errors = [], [], []
    window_ready, release = threading.Event(), threading.Event()

    def sources():
        for index in range(100):
            consumed.append(index)
            if len(consumed) == 16:
                window_ready.set()
            yield index

    def check(index):
        if index == 0:
            assert release.wait(5)
        return index

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        def consume():
            try:
                results.extend(runtime._validation_results(pool, check, sources(), 16))
            except BaseException as exc:
                errors.append(exc)
        thread = threading.Thread(target=consume)
        thread.start()
        try:
            assert window_ready.wait(5)
            assert consumed == list(range(16))
        finally:
            release.set()
            thread.join(5)
        assert not thread.is_alive() and not errors
    assert results == list(range(100))


def test_revalidation_reports_first_input_failure_and_joins_submitted_readers():
    later_failure = threading.Event()
    consumed, finished = [], []

    def sources():
        for index in range(100):
            consumed.append(index)
            yield index

    def check(index):
        if index == 0:
            assert later_failure.wait(5)
            raise ValueError('first source failed')
        if index == 1:
            later_failure.set()
            raise ValueError('second source failed earlier')
        time.sleep(0.001)
        finished.append(index)

    with pytest.raises(ValueError, match='^first source failed$'):
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            list(runtime._validation_results(pool, check, sources(), 16))
    assert consumed == list(range(16))
    assert sorted(finished) == list(range(2, 16))


@pytest.mark.parametrize('workers', [1, 4])
def test_spilled_guards_retain_every_final_check_and_detect_late_mutation(workers):
    memo = AuditDigests(limit=2, spill_guards=True)
    values = {str(index): (index, 'same') for index in range(19)}
    calls = []
    try:
        for key, identity in values.items():
            def read(key=key):
                calls.append(key)
                return values[key]
            memo.guard(('logical', key), identity, read)
        assert not memo.guards
        assert memo.metrics()['source_guard_count'] == 19
        memo.validate(workers=workers)
        assert sorted(calls) == sorted(values)
        memo.guard(('logical', '0'), values['0'], lambda: values['0'])
        assert memo.metrics()['source_guard_count'] == 19
        with pytest.raises(ValueError, match='changed during'):
            memo.guard(('logical', '0'), (0, 'different'), lambda: (0, 'different'))
        values['0'] = (0, 'changed after audit')
        with pytest.raises(ValueError, match='changed before publication'):
            memo.validate(workers=workers)
        directory = Path(memo.guard_spill.directory.name)
        assert directory.is_dir()
    finally:
        memo.close()
    assert not directory.exists()


def test_full_audit_spill_exceeds_old_capacity_without_dropping_fences():
    memo = AuditDigests(spill_guards=True)
    checked = set()
    try:
        for index in range(250001):
            def read(index=index):
                checked.add(index)
                return (index, 'source')
            memo.guard(('source', index), (index, 'source'), read)
        memo.validate(workers=4)
        assert len(checked) == 250001
        assert memo.metrics()['source_guard_count'] == 250001
        assert memo.metrics()['source_guard_spilled'] == 1
    finally:
        memo.close()


def test_spill_failure_and_identity_types_fail_closed(monkeypatch):
    from artifact_audit_guards import GuardSpill, encode
    assert encode((True,)) != encode((1,))
    assert encode(('a',)) != encode(['a'])
    spill = GuardSpill()
    try:
        class Full:
            def __len__(self):
                return 2_000_000
        spill.readers = Full()
        with pytest.raises(ValueError, match='bounded capacity'):
            spill.guard('over', 1, lambda: 1)
    finally:
        spill.close()


def test_spill_inventory_loss_is_never_accepted():
    memo = AuditDigests(limit=1, spill_guards=True)
    try:
        memo.guard('one', 1, lambda: 1)
        memo.guard('two', 2, lambda: 2)
        memo.guard_spill.database.execute('DELETE FROM guards WHERE reader=0')
        with pytest.raises(ValueError, match='inventory changed'):
            memo.validate()
    finally:
        memo.close()


def test_large_spilled_inventory_does_not_amplify_unrelated_guard_reads():
    from artifact_audit_guards import GuardSpill, encode
    inventory = tuple(f'OG{index:07d}.summary_statistics.json' for index in range(107841))
    spill = GuardSpill()
    io_path = Path('/proc/self/io')
    def read_chars():
        return int(dict(line.split(':', 1) for line in io_path.read_text().splitlines())['rchar'])
    try:
        spill.guard(('logical', 'collection_inventory', 'artifact_provenance'), inventory, lambda: inventory)
        before = read_chars() if io_path.exists() else None
        for index in range(512):
            identity = (index, 'source')
            spill.guard(('logical', f'artifact_provenance/OG{index:07d}.json'), identity,
                        lambda identity=identity: identity)
        if before is not None:
            # A large inline B-tree payload used to cause >4 GiB of reads here,
            # even from the OS cache. This generous I/O bound is not a timer.
            assert read_chars() - before < 128 * 1024 * 1024
        values = list(spill.values())
        assert len(values) == 513
        assert all(expected == encode(reader()) for expected, reader in values)
        assert spill.database.execute('PRAGMA max_page_count').fetchone()[0] > 262144
        with pytest.raises(ValueError, match='changed during'):
            spill.guard(('logical', 'collection_inventory', 'artifact_provenance'), (), lambda: ())
    finally:
        spill.close()


def test_audit_capacity_is_one_structural_error_not_invalid_families(tmp_path, monkeypatch):
    logical = fixture(tmp_path, families=10)
    def full(*args, **kwargs):
        raise runtime.AuditCapacityError('Audit source guard spill exceeds its bounded capacity')
    monkeypatch.setattr(AuditDigests, 'guard', full)
    report = tmp_path / 'audit.tsv'
    assert provenance.audit(arguments(tmp_path, logical, report)) == 1
    rows = report.read_text().splitlines()
    assert len(rows) == 2
    assert '\tsnapshot_identity\taudit_error\t' in rows[1]
    assert 'invalid_manifest' not in report.read_text()


def test_digest_capacity_fails_closed_even_for_concurrent_first_reads(tmp_path):
    memo = AuditDigests(limit=1)
    paths = []
    for index in range(256):
        path = tmp_path / str(index)
        key = str(path.absolute()), None, False, None
        if not paths or hash(key) % 256 != hash((str(paths[0].absolute()), None, False, None)) % 256:
            path.write_bytes(b"abc")
            paths.append(path)
        if len(paths) == 2:
            break
    barrier = threading.Barrier(2)
    def read(path):
        first = True
        def compute():
            nonlocal first
            if first:
                first = False
                barrier.wait(timeout=5)
            return hashlib.sha256(path.read_bytes()).hexdigest(), 3
        return memo.read(path, compute)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futures = [pool.submit(read, path) for path in paths]
        outcomes = []
        for future in futures:
            try:
                outcomes.append(future.result())
            except ValueError as exc:
                outcomes.append(str(exc))
    assert sum(isinstance(value, str) and "bounded capacity" in value for value in outcomes) == 1
    assert len(memo.entries) == 1
    memo.validate()


@pytest.mark.parametrize('workers', [1, 4])
def test_digest_spill_retains_reuse_and_every_final_content_read(tmp_path, workers):
    paths = [tmp_path / str(index) for index in range(19)]
    calls = []
    memo = AuditDigests(limit=2, spill_digests=True)
    try:
        for index, path in enumerate(paths):
            path.write_text(str(index))
            def read(path=path):
                calls.append(path.name)
                data = path.read_bytes()
                return hashlib.sha256(data).hexdigest(), len(data)
            memo.read(path, read)
        # Revisit a cold source. Neither its bytes nor its original identity may be rebound.
        assert memo.read(paths[0], lambda: pytest.fail('cold cache hit rehashed content'))[1] == 1
        assert len(calls) == len(paths)
        assert len(memo.entries) <= 2
        assert memo.metrics()['digest_spilled_entries'] == len(paths)
        memo.validate(workers=workers)
        assert sorted(calls) == sorted([path.name for path in paths] * 2)
        directory = Path(memo.digest_spill.directory.name)
        with pytest.raises(ValueError, match='changed during'):
            paths[0].write_text('changed')
            memo.read(paths[0], lambda: ('unexpected', 7))
    finally:
        memo.close()
    assert not directory.exists()


def test_digest_spill_rechecks_content_with_unchanged_file_signatures(tmp_path, monkeypatch):
    path = tmp_path / 'source'
    path.write_bytes(b'abc')
    fixed = runtime.signature(path)
    monkeypatch.setattr(runtime, 'signature', lambda _path: fixed)
    memo = AuditDigests(limit=1, spill_digests=True)
    try:
        for member in ('one', 'two'):
            memo.read(path, lambda: (hashlib.sha256(path.read_bytes()).hexdigest(), 3), member=member)
        path.write_bytes(b'xyz')
        with pytest.raises(ValueError, match='content changed before publication'):
            memo.validate(workers=4)
    finally:
        memo.close()


def test_digest_spill_preserves_directory_result_types_and_constraints(tmp_path):
    directory = tmp_path / 'directory'
    directory.mkdir()
    (directory / 'child').write_bytes(b'abc')
    memo = AuditDigests(limit=1, spill_digests=True)
    try:
        for constraint in (('directory', None), ('logical_directory', 1)):
            assert memo.read(directory, lambda: provenance._directory_digest(directory),
                             directory=True, constraint=constraint)[2] == 1
        memo.validate()
        assert memo.metrics()['digest_revalidation_reads'] == 2
        (directory / 'extra').write_bytes(b'xyz')
        with pytest.raises(ValueError, match='changed before publication'):
            memo.validate()
    finally:
        memo.close()


def test_digest_spill_inventory_loss_fails_closed(tmp_path):
    path = tmp_path / 'source'
    path.write_bytes(b'abc')
    memo = AuditDigests(limit=1, spill_digests=True)
    try:
        for member in ('one', 'two'):
            memo.read(path, lambda: ('expected', 3), member=member)
        memo.digest_spill.database.execute('DELETE FROM guards WHERE reader=0')
        with pytest.raises(ValueError, match='inventory changed'):
            memo.validate()
    finally:
        memo.close()


def test_digest_spill_storage_failure_is_one_audit_error(tmp_path, monkeypatch):
    logical = fixture(tmp_path, families=2)
    for index in range(2):
        path = logical / f'artifact_provenance/OG{index:07d}.example.json'
        payload = json.loads(path.read_bytes())
        source = tmp_path / f'source-{index}'
        source.write_text(str(index))
        payload['inputs'] = [dict(label='source', scope='workspace', path=source.name, artifact_type='file',
                                  sha256=hashlib.sha256(source.read_bytes()).hexdigest(), size_bytes=1)]
        path.write_text(json.dumps(payload))
    original = AuditDigests
    monkeypatch.setattr(provenance, 'AuditDigests', lambda **kwargs: original(limit=1, **kwargs))
    from artifact_audit_guards import DigestSpill
    def fail(spill, *args):
        raise runtime.AuditCapacityError('Audit digest spill failed: no space')
    monkeypatch.setattr(DigestSpill, 'guard', fail)
    report = tmp_path / 'audit.tsv'
    assert provenance.audit(arguments(tmp_path, logical, report)) == 1
    assert report.read_text().count('\taudit_error\t') == 1
    assert 'invalid_manifest' not in report.read_text()


@pytest.mark.parametrize('kind', ['GuardSpill', 'DigestSpill'])
def test_spill_grows_beyond_old_application_limits(kind):
    import artifact_audit_guards as guards
    spill = getattr(guards, kind)()
    try:
        # Check the effective SQLite ceiling without allocating a GiB in every
        # regression run. Large capacity qualification uses the benchmark.
        assert spill.database.execute('PRAGMA max_page_count').fetchone()[0] > 262144
        spill.guard('key', ('original', 1), lambda: ('original', 1))
        assert list(spill.values())[0][0] == guards.encode(('original', 1))
    finally:
        spill.close()


@pytest.mark.parametrize('kind', ['GuardSpill', 'DigestSpill'])
@pytest.mark.parametrize('stage', ['directory', 'connect', 'schema'])
def test_spill_initialization_failure_is_a_clean_audit_error(tmp_path, monkeypatch, kind, stage):
    import artifact_audit_guards as guards
    original = guards.sqlite3.connect
    if stage == 'directory':
        def fail(**kwargs):
            raise OSError('temporary disk is full')
        monkeypatch.setattr(guards.tempfile, 'TemporaryDirectory', fail)
    else:
        monkeypatch.setattr(guards.tempfile, 'tempdir', str(tmp_path))
        def connect(*args, **kwargs):
            if stage == 'connect':
                raise guards.sqlite3.OperationalError('unable to open database file')
            connection = original(*args, **kwargs)
            connection.execute('PRAGMA query_only=ON')
            return connection
        monkeypatch.setattr(guards.sqlite3, 'connect', connect)
    with pytest.raises(runtime.AuditCapacityError, match='spill failed.*TMPDIR'):
        getattr(guards, kind)()
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize('kind', ['GuardSpill', 'DigestSpill'])
def test_spill_sqlite_capacity_failure_is_explicit_and_cannot_be_reused(kind):
    import artifact_audit_guards as guards
    spill = getattr(guards, kind)()
    directory = Path(spill.directory.name)
    try:
        spill.guard('original', 1, lambda: 1)
        spill.database.execute('PRAGMA max_page_count=16')
        with pytest.raises(runtime.AuditCapacityError, match='spill failed.*full.*TMPDIR'):
            spill.guard('key', 'x' * 65536, lambda: None)
        # SQLite may have rolled back all previously registered rows. Even
        # after space is restored this audit must restart, never lose fences.
        spill.database.execute('PRAGMA max_page_count=262144')
        with pytest.raises(runtime.AuditCapacityError, match='spill failed'):
            spill.guard('retry', 2, lambda: 2)
        with pytest.raises(runtime.AuditCapacityError, match='spill failed'):
            list(spill.values())
        if kind == 'DigestSpill':
            with pytest.raises(runtime.AuditCapacityError, match='spill failed'):
                spill.get('original')
    finally:
        spill.close()
    assert not directory.exists()


def test_spilled_digest_reads_remain_single_flight_with_cold_cache(tmp_path):
    source = tmp_path / 'source'
    source.write_bytes(b'abc')
    reads = []
    memo = AuditDigests(limit=1, spill_digests=True)
    try:
        def compute():
            reads.append(1)
            return hashlib.sha256(source.read_bytes()).hexdigest(), 3
        memo.read(source, compute, member='cold')
        memo.read(source, compute, member='hot')
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as executor:
            assert len(set(executor.map(lambda _: memo.read(source, compute, member='cold'), range(40)))) == 1
        assert len(reads) == 2
        memo.validate(workers=4)
        assert len(reads) == 4
    finally:
        memo.close()


@pytest.mark.parametrize('spilled', [False, True])
def test_duplicate_guard_keeps_original_active_store_snapshot(tmp_path, monkeypatch, spilled):
    logical = tmp_path / 'families'
    source = logical / 'data/OG0000000.tsv'
    source.parent.mkdir(parents=True)
    source.write_bytes(b'abc')
    original, later = GeneFamilyOutputStore(logical), GeneFamilyOutputStore(logical)
    memo = AuditDigests(limit=1, spill_guards=spilled)
    def identity(store):
        return provenance._audit_artifact_identity(store.source_artifact('data', source.name))
    try:
        with original.read_snapshot():
            memo.guard('source', identity(original), lambda: identity(original))
            if spilled:
                memo.guard('other', (), lambda: ())
            with later.read_snapshot():
                memo.guard('source', identity(later), lambda: identity(later))
            def reject_epoch():
                pytest.fail('final reader lost the original active snapshot')
            monkeypatch.setattr(later, '_read_index_epoch', reject_epoch)
            memo.validate(workers=4)
            source.write_bytes(b'changed')
            with pytest.raises(ValueError, match='changed before publication'):
                memo.validate(workers=4)
    finally:
        memo.close()


def test_workspace_mutation_between_manifest_reads_cannot_rebind_digest(tmp_path, monkeypatch):
    logical = fixture(tmp_path, families=2)
    original = provenance.audit_manifest
    def changing(payload, *args):
        result = original(payload, *args)
        if payload["family_id"] == "OG0000000":
            shared = tmp_path / "shared.tsv"
            shared.write_bytes(shared.read_bytes() + b"changed\n")
            second = logical / "artifact_provenance/OG0000001.example.json"
            updated = json.loads(second.read_text())
            updated["inputs"][0]["sha256"] = hashlib.sha256(shared.read_bytes()).hexdigest()
            updated["inputs"][0]["size_bytes"] = shared.stat().st_size
            second.write_text(json.dumps(updated))
        return result
    monkeypatch.setattr(provenance, "audit_manifest", changing)
    report = tmp_path / "audit.tsv"
    assert provenance.audit(arguments(tmp_path, logical, report, workers=1)) == 1
    assert "snapshot_identity\taudit_error" in report.read_text()


@pytest.mark.parametrize("marker", [INDEX_EPOCH_FILE, INDEX_UPDATE_FILE])
def test_store_snapshot_rejects_metadata_publication_or_interrupted_update(tmp_path, marker):
    store = GeneFamilyOutputStore(tmp_path)
    store.archive_root.mkdir()
    with pytest.raises(ArchiveStoreError):
        with store.read_snapshot():
            (store.archive_root / marker).write_text("changed")
    assert store._read_snapshot_epoch is None
    assert not store._snapshot_zip_readers


def test_optional_absence_is_fenced(tmp_path):
    logical = fixture(tmp_path)
    memo = AuditDigests()
    entry = {"scope": "workspace", "path": "optional", "state": "absent", "artifact_type": "file"}
    with pytest.raises(FileNotFoundError):
        provenance.audit_entry_digest(entry, GeneFamilyOutputStore(logical), logical, tmp_path, memo)
    (tmp_path / "optional").write_text("new output")
    with pytest.raises(ValueError, match="Logical audit source changed"):
        memo.validate()


def test_threaded_audit_matches_serial_and_binds_machine_result(tmp_path):
    logical = fixture(tmp_path)
    reports = [tmp_path / f"audit-{workers}.tsv" for workers in (1, 4)]
    for workers, report in zip((1, 4), reports, strict=True):
        assert provenance.audit(arguments(tmp_path, logical, report, workers)) == 0
        result = json.loads(report.with_suffix(".tsv.result.json").read_text())
        assert result["checked"] == 8 and result["status_counts"] == {"current": 8}
        assert result["source_sha256"] == source_identity(SUPPORT)
        assert result["report_sha256"] == hashlib.sha256(report.read_bytes()).hexdigest()
        assert result["metrics"]["unique_digest_reads"] == 1
    assert reports[0].read_bytes() == reports[1].read_bytes()


def test_packed_manifest_audit_reuses_headers_and_rechecks_every_body(tmp_path, monkeypatch):
    import sqlite3

    import metadata_store

    logical = fixture(tmp_path, families=64)
    metadata_store.pack(logical / "artifact_provenance", writers_stopped=True, delete_originals=True)
    original, calls, lock = metadata_store._db_signature, [], threading.Lock()
    def header(path):
        with lock:
            calls.append(path)
        return original(path)
    monkeypatch.setattr(metadata_store, "_db_signature", header)
    report = tmp_path / "audit.tsv"
    assert provenance.audit(arguments(tmp_path, logical, report, workers=4)) == 0
    assert len(calls) <= 12
    assert json.loads(report.with_suffix(".tsv.result.json").read_bytes())["status_counts"] == {"current": 64}
    # A fresh operation must read the packed bytes again, not accept a saved proof.
    with sqlite3.connect(logical / "artifact_provenance" / metadata_store.DATABASE) as db:
        db.execute("UPDATE files SET sha256=? WHERE path=?", ("0" * 64, "OG0000000.example.json"))
    assert provenance.audit(arguments(tmp_path, logical, report, workers=4)) != 0


def test_packed_manifest_commit_after_content_fence_rejects_publication(tmp_path, monkeypatch):
    import sqlite3

    import metadata_store

    logical = fixture(tmp_path, families=4)
    root = logical / "artifact_provenance"
    metadata_store.pack(root, writers_stopped=True, delete_originals=True)
    original = AuditDigests.validate
    def changed(memo, **kwargs):
        original(memo, **kwargs)
        with sqlite3.connect(root / metadata_store.DATABASE) as db:
            db.execute("UPDATE files SET sha256=?", ("0" * 64,))
    monkeypatch.setattr(AuditDigests, "validate", changed)
    report = tmp_path / "audit.tsv"
    assert provenance.audit(arguments(tmp_path, logical, report, workers=4)) != 0
    assert "audit_error" in report.read_text()


def test_manifest_mutation_during_audit_fails_before_success_publication(tmp_path, monkeypatch):
    logical = fixture(tmp_path, 1)
    original = provenance.audit_manifest
    def changing(*args):
        result = original(*args)
        next((logical / "artifact_provenance").iterdir()).write_text("{}")
        return result
    monkeypatch.setattr(provenance, "audit_manifest", changing)
    report = tmp_path / "audit.tsv"
    assert provenance.audit(arguments(tmp_path, logical, report, 1)) == 1
    assert "snapshot_identity\taudit_error" in report.read_text()
    assert json.loads(report.with_suffix(".tsv.result.json").read_text())["exit_code"] == 1


def test_full_audit_does_not_reuse_persistent_cross_run_digests(tmp_path, monkeypatch):
    logical = fixture(tmp_path)
    provenance.configure_digest_cache(tmp_path / "old-cache.sqlite3")
    previous = provenance.digest_cache().database
    original = provenance.audit_manifest
    def inspect(*args):
        assert provenance.digest_cache() is None
        return original(*args)
    monkeypatch.setattr(provenance, "audit_manifest", inspect)
    try:
        assert provenance.audit(arguments(tmp_path, logical, tmp_path / "audit.tsv")) == 0
        assert provenance.digest_cache().database == previous
    finally:
        provenance.configure_digest_cache(None)


@pytest.mark.parametrize("interval", [-1, float("nan"), float("inf")])
def test_progress_rejects_invalid_interval(tmp_path, interval):
    with pytest.raises(ValueError):
        AuditProgress(tmp_path / "progress.json", interval=interval)


def test_server_stdout_remains_numeric_with_progress(tmp_path):
    logical = fixture(tmp_path)
    argv = ["audit", "--workspace-root", str(tmp_path), "--logical-root", str(logical),
            "--mode", "orthogroup", "--output-tsv", str(tmp_path / "audit.tsv"), "--progress-interval", "0.01"]
    result = subprocess.run([sys.executable, "-B", str(SUPPORT / "artifact_provenance.py"), "serve"],
                            input=("\0".join(argv) + "\0\0").encode(), capture_output=True)
    assert result.returncode == 0 and result.stdout == b"0\n", result.stderr
    progress = json.loads((tmp_path / "audit.tsv.progress.json").read_text())
    assert progress["state"] == "completed" and progress["completed"] == progress["total"] == 8


def test_progress_validation_rejects_false_counts_and_attempt(tmp_path):
    attempt = "a" * 32
    with AuditProgress(tmp_path / "progress.json", attempt_dir=tmp_path / attempt,
                       source_sha256="b" * 64) as progress:
        row = progress.payload()
        validate_observation(row, attempt)
        row["completed"] = True
        with pytest.raises(ValueError):
            validate_observation(row, attempt)


def collection_fixture(root, layout='raw', families=64):
    logical = fixture(root, families=families)
    for subdir, suffix in [('stat_tree', '_stat.tree.tsv'), ('alignment', '.fa')]:
        directory = logical / subdir
        directory.mkdir()
        for index in range(families):
            (directory / f'OG{index:07d}{suffix}').write_text(f'family {index}: {subdir}\n')
    if layout != 'raw':
        catalog = root / 'families.txt'
        catalog.write_text(''.join(f'OG{index:07d}\n' for index in range(families)))
        subprocess.run([sys.executable, str(SUPPORT / 'gene_family_output_store.py'),
            'convert-storage', '--root', str(logical), '--mode', 'orthogroup', '--to', 'zip',
            '--family-id-file', str(catalog), '--progress-interval', '0'], check=True, capture_output=True)
        if layout == 'mixed':
            (logical / 'stat_tree').mkdir(exist_ok=True)
            (logical / 'stat_tree/OG0000000_stat.tree.tsv').write_text('live override\n')
    return logical


@pytest.mark.parametrize('layout', ['raw', 'zip', 'mixed'])
def test_parallel_whole_store_digest_retains_canonical_bytes_and_readonly_context(tmp_path, monkeypatch, layout):
    logical = collection_fixture(tmp_path, layout)
    with store_module.read_only_observation():
        expected = provenance.gene_family_store_digest(logical, workers=1)
    original = provenance._store_artifact_digest
    seen, lock = [], threading.Lock()
    def read(store, artifact):
        assert provenance.observing_files()
        assert provenance._DIGEST_OBSERVATION.get() is not None
        assert provenance._RUNTIME_SUPPORT_ROOT.get() == SUPPORT.resolve()
        result = original(store, artifact)
        with lock:
            seen.append(artifact.logical_path)
        return result
    monkeypatch.setattr(provenance, '_store_artifact_digest', read)
    before = sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob('*'))
    with store_module.read_only_observation(), provenance.runtime_support_root(SUPPORT):
        with provenance.digest_observation(workers=4, spill_guards=True) as memo:
            assert provenance.gene_family_store_digest(logical, workers=4) == expected
    assert expected[2] == len(seen) == len(set(seen)) == 128
    assert memo.metrics()['digest_revalidation_reads'] == 128
    assert before == sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob('*'))


def test_whole_store_io_workers_are_bounded_by_allocated_cpus_and_keep_order(tmp_path, monkeypatch):
    logical = collection_fixture(tmp_path)
    with store_module.read_only_observation():
        expected = provenance.gene_family_store_digest(logical, workers=1)
    original = provenance._store_member_digest
    barrier, lock = threading.Barrier(4), threading.Lock()
    active = peak = entered = 0
    def read(*args):
        nonlocal active, peak, entered
        with lock:
            active += 1
            peak = max(peak, active)
            entered += 1
            initial = entered <= 4
        try:
            if initial:
                barrier.wait(timeout=10)
            if args[-1].startswith('OG0000000'):
                time.sleep(0.01)
            return original(*args)
        finally:
            with lock:
                active -= 1
    monkeypatch.setattr(provenance, '_store_member_digest', read)
    monkeypatch.setenv('GG_TASK_CPUS', '16')
    with store_module.read_only_observation():
        assert provenance.gene_family_store_digest(logical) == expected
    assert peak == 4 and active == 0 and entered == 128


@pytest.mark.parametrize('marker', [INDEX_EPOCH_FILE, INDEX_UPDATE_FILE])
def test_parallel_whole_store_digest_retains_publication_fence(tmp_path, monkeypatch, marker):
    logical = collection_fixture(tmp_path)
    store = GeneFamilyOutputStore(logical)
    store.archive_root.mkdir(exist_ok=True)
    monkeypatch.setattr(provenance, 'GeneFamilyOutputStore', lambda root: store)
    original, lock = provenance._store_member_digest, threading.Lock()
    changed = False
    def read(*args):
        nonlocal changed
        result = original(*args)
        with lock:
            if not changed:
                (store.archive_root / marker).write_text('changed')
                changed = True
        return result
    monkeypatch.setattr(provenance, '_store_member_digest', read)
    with pytest.raises(ArchiveStoreError), store_module.read_only_observation():
        provenance.gene_family_store_digest(logical, workers=4)
    assert store._read_snapshot_epoch is None and not store._snapshot_zip_readers


def test_parallel_whole_store_member_failure_joins_workers_before_snapshot_closes(tmp_path, monkeypatch):
    logical = collection_fixture(tmp_path, 'zip')
    store = GeneFamilyOutputStore(logical)
    monkeypatch.setattr(provenance, 'GeneFamilyOutputStore', lambda root: store)
    original, lock = provenance._store_member_digest, threading.Lock()
    active = 0
    def read(*args):
        nonlocal active
        with lock:
            active += 1
        try:
            if args[-1].startswith('OG0000003'):
                raise OSError('unreadable member')
            return original(*args)
        finally:
            with lock:
                active -= 1
    monkeypatch.setattr(provenance, '_store_member_digest', read)
    with store_module.read_only_observation(), pytest.raises(OSError, match='unreadable member'):
        provenance.gene_family_store_digest(logical, workers=4)
    assert active == 0 and store._read_snapshot_epoch is None and not store._snapshot_zip_readers


def test_parallel_whole_store_query_rehashes_content_before_publication(tmp_path):
    logical = collection_fixture(tmp_path)
    with pytest.raises(ValueError, match='changed'), store_module.read_only_observation():
        with provenance.digest_observation(workers=4, spill_guards=True):
            provenance.gene_family_store_digest(logical, workers=4)
            path = logical / 'stat_tree/OG0000000_stat.tree.tsv'
            path.write_bytes(b'x' * path.stat().st_size)


@pytest.mark.parametrize('workers', [0, -1, True, '4', 1.5])
def test_whole_store_digest_rejects_invalid_explicit_worker_counts(tmp_path, workers):
    with pytest.raises(ValueError, match='positive integer'):
        provenance.gene_family_store_digest(tmp_path, workers=workers)


@pytest.mark.parametrize('layout', ['raw', 'zip', 'mixed'])
def test_subdirectory_parallel_digest_preserves_bytes_and_final_content_fence(tmp_path, monkeypatch, layout):
    logical = collection_fixture(tmp_path, layout)
    monkeypatch.setenv('GG_TASK_CPUS', '1')
    with store_module.read_only_observation():
        expected = provenance.gene_family_subdir_digest(logical, 'stat_tree')
    monkeypatch.setenv('GG_TASK_CPUS', '4')
    with store_module.read_only_observation(), provenance.digest_observation(workers=4) as memo:
        assert provenance.gene_family_subdir_digest(logical, 'stat_tree') == expected
    assert expected[2] == memo.metrics()['digest_revalidation_reads'] == 64
    with pytest.raises(ValueError, match='changed'), store_module.read_only_observation():
        with provenance.digest_observation(workers=4):
            provenance.gene_family_subdir_digest(logical, 'stat_tree')
            # A raw override must invalidate the query even for a ZIP fixture.
            path = logical / 'stat_tree/OG0000000_stat.tree.tsv'
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(b'x' * len(b'family 0: stat_tree\n'))


@pytest.mark.parametrize('outer_parallel', [False, True])
def test_subdirectory_io_does_not_multiply_outer_audit_parallelism(tmp_path, monkeypatch, outer_parallel):
    logical = collection_fixture(tmp_path)
    monkeypatch.setenv('GG_TASK_CPUS', '16')
    original = provenance._store_member_digest
    barrier, lock = threading.Barrier(4), threading.Lock()
    active = peak = entered = 0
    def read(*args):
        nonlocal active, peak, entered
        with lock:
            active += 1
            peak = max(peak, active)
            entered += 1
            initial = entered <= 4
        try:
            if initial:
                barrier.wait(timeout=10)
            time.sleep(0.001)
            return original(*args)
        finally:
            with lock:
                active -= 1
    monkeypatch.setattr(provenance, '_store_member_digest', read)
    def digest(_index):
        with store_module.read_only_observation():
            return provenance.gene_family_subdir_digest(logical, 'stat_tree')
    if outer_parallel:
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(digest, range(4)))
        assert len(set(results)) == 1
    else:
        digest(0)
    assert peak == 4 and active == 0


@pytest.mark.parametrize('value', ['0', '-1', 'invalid'])
def test_subdirectory_digest_rejects_invalid_allocated_cpu_count(tmp_path, monkeypatch, value):
    logical = collection_fixture(tmp_path)
    monkeypatch.setenv('GG_TASK_CPUS', value)
    with pytest.raises(ValueError):
        provenance.gene_family_subdir_digest(logical, 'stat_tree')


@pytest.mark.parametrize("change_selected", [False, True])
def test_frozen_family_audit_rechecks_only_selected_sources_after_publication(tmp_path, monkeypatch, change_selected):
    logical = tmp_path / "orthogroup"
    family = "OG0000001"
    manifest = logical / "artifact_provenance" / f"{family}.summary_statistics.json"
    input_path = logical / "clipkit" / f"{family}_cds.clipkit.fa"
    branch = logical / "stat_branch" / f"{family}_stat.branch.tsv"
    tree = logical / "stat_tree" / f"{family}_stat.tree.tsv"
    for path in (input_path, branch, tree):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"approved\n")
    args = ["--logical-root", str(logical), "--workspace-root", str(tmp_path),
            "--manifest", str(manifest), "--step", "summary_statistics", "--family-id", family,
            "--output", f"stat_branch={branch}", "--output", f"stat_tree={tree}"]
    assert provenance.dispatch(["record", *args, "--input", f"input={input_path}"]) == 0
    original = provenance.GeneFamilyOutputStore._read_index_epoch
    changed = False

    def publish_after_initial_read(store):
        nonlocal changed
        return "after" if changed else original(store)

    original_audit = provenance.audit_manifest
    original_open = provenance.open_reference
    content_reads = Counter()

    def counted_open(reference, *args, **kwargs):
        content_reads[reference["label"]] += 1
        return original_open(reference, *args, **kwargs)

    def audit(*args, **kwargs):
        nonlocal changed
        status = original_audit(*args, **kwargs)
        changed = True
        if change_selected:
            replacement = input_path.with_name("replacement")
            replacement.write_bytes(b"replaced\n")
            replacement.replace(input_path)
        return status

    monkeypatch.setattr(provenance.GeneFamilyOutputStore, "_read_index_epoch", publish_after_initial_read)
    monkeypatch.setattr(provenance, "audit_manifest", audit)
    monkeypatch.setattr(provenance, "open_reference", counted_open)
    frozen = ["needs-run", *args, "--frozen-family-summary", "--legacy-policy", "stop", "--stale-policy", "stop"]
    result = provenance.dispatch(frozen)
    assert (result == provenance.CURRENT) is (not change_selected)
    assert changed
    if not change_selected:
        assert content_reads == {"input": 2, "stat_branch": 2, "stat_tree": 2}


@pytest.mark.parametrize("legacy", [False, True])
def test_frozen_plot_archive_reservation_retains_the_manifest_bound_members(tmp_path, monkeypatch, legacy):
    from dataclasses import replace

    from frozen_plot_archives import audited_family_versions

    logical = tmp_path / "output/orthogroup"
    family = "OG0000001"
    manifest = logical / "artifact_provenance" / f"{family}.summary_statistics.json"
    branch = logical / "stat_branch" / f"{family}_stat.branch.tsv"
    tree = logical / "stat_tree" / f"{family}_stat.tree.tsv"
    source = tmp_path / "catalog.tsv"
    source.write_bytes(b"frozen input\n")
    for path in (branch, tree):
        path.parent.mkdir(parents=True)
        path.write_bytes(b"value\n1\n")
    args = ["--logical-root", str(logical), "--workspace-root", str(tmp_path),
            "--manifest", str(manifest), "--step", "summary_statistics", "--family-id", family,
            "--output", f"stat_branch={branch}", "--output", f"stat_tree={tree}"]
    assert provenance.dispatch(["record", *args, "--input", f"input={source}"]) == 0
    recorded = provenance.load_manifest(manifest)
    store_module.archive_completed_outputs(logical, "orthogroup", [family],
                                           store_module.orthogroup_id_from_name, include_incomplete=True)
    if legacy:
        original = GeneFamilyOutputStore._artifact_unchecked

        def read_legacy(self, *args, **kwargs):
            artifact = original(self, *args, **kwargs)
            return replace(artifact, zip_signature=None) if artifact and artifact.zip_path else artifact

        monkeypatch.setattr(GeneFamilyOutputStore, "_artifact_unchecked", read_legacy)
    store = GeneFamilyOutputStore(logical, family_filter=family)
    versions = list(audited_family_versions(store, manifest.name, recorded))
    assert {item.logical_path for item in versions} >= {str(branch.relative_to(logical)), str(tree.relative_to(logical))}
    consumer = "ss-" + "f" * 32
    selection = store.reserve_archive_versions(consumer, versions, max_bytes=1024 * 1024, verify_legacy=legacy)
    monkeypatch.setenv("GG_FROZEN_PLOT_ARCHIVE_CONSUMER", consumer)
    frozen = ["needs-run", *args, "--frozen-family-summary", "--legacy-policy", "stop", "--stale-policy", "stop"]
    assert provenance.dispatch(frozen) == provenance.CURRENT
    store.release_archive_versions(consumer, selection)
    assert provenance.dispatch(frozen) != provenance.CURRENT


def test_frozen_family_statistics_verifies_retained_packed_manifest(tmp_path):
    from metadata_store import pack

    logical = tmp_path / "output/orthogroup"
    branch = logical / "stat_branch/OG0000001_stat.branch.tsv"
    tree = logical / "stat_tree/OG0000001_stat.tree.tsv"
    source = tmp_path / "input.tsv"
    manifest_path = logical / "artifact_provenance/OG0000001.summary_statistics.json"
    source.write_bytes(b"original data\n")
    for path in (branch, tree):
        path.parent.mkdir(parents=True)
        path.write_bytes(b"value\n1\n")
    args = ["--logical-root", str(logical), "--workspace-root", str(tmp_path),
            "--manifest", str(manifest_path), "--step", "summary_statistics", "--family-id", "OG0000001",
            "--output", f"stat_branch={branch}", "--output", f"stat_tree={tree}"]
    assert provenance.dispatch(["record", *args, "--input", f"source={source}"]) == 0
    payload = provenance.load_manifest(manifest_path)
    code = b"retained producer source\n"
    digest = hashlib.sha256(code).hexdigest()
    payload["inputs"].append({"label": "old_recipe", "artifact_type": "file",
                              "scope": "absolute", "path": "/script/support/retained-test.py",
                              "size_bytes": len(code), "sha256": digest})
    provenance.write_manifest_atomic(manifest_path, payload)
    pack(manifest_path.parent, writers_stopped=True, delete_originals=True)
    archive = tmp_path / "output/.gg_producer_inputs"
    archive.mkdir()
    (archive / digest).write_bytes(code)
    audit = ["needs-run", *args, "--frozen-family-summary", "--legacy-policy", "stop", "--stale-policy", "stop"]
    assert provenance.dispatch(audit) == provenance.CURRENT
    assert not manifest_path.exists()
    assert provenance.load_manifest(manifest_path) == payload
    source.write_bytes(b"changed data\n")
    assert provenance.dispatch(audit) == provenance.STALE_STOP
    source.write_bytes(b"original data\n")
    (archive / digest).write_bytes(b"changed producer\n")
    assert provenance.dispatch(audit) == provenance.STALE_STOP

    (archive / digest).unlink()
    producer_support = tmp_path / "retained" / "support"
    producer_support.mkdir(parents=True)
    producer_file = producer_support / "retained-test.py"
    producer_file.write_bytes(code)
    assert provenance.dispatch([*audit, "--producer-support-dir", str(producer_support)]) == provenance.CURRENT
    producer_file.write_bytes(b"changed mounted producer\n")
    assert provenance.dispatch([*audit, "--producer-support-dir", str(producer_support)]) == provenance.STALE_STOP


@pytest.mark.parametrize("change", [None, "old-index", "same-size-rewrite"])
def test_tracked_zip_reuses_only_a_published_inode(tmp_path, monkeypatch, change):
    family = "OG0000001"
    logical = tmp_path / "families"
    name = f"{family}.txt"
    source = logical / "results" / name
    source.parent.mkdir(parents=True)
    data = b"published artifact\n" * 1024
    source.write_bytes(data)
    store_module.archive_completed_outputs(
        logical, "orthogroup", {family}, lambda _: family,
        include_incomplete=True, compression="store",
    )
    store = GeneFamilyOutputStore(logical, family_filter=family)
    artifact = store.source_artifact("results", name)
    assert artifact.zip_signature == store_module._stat_signature(artifact.zip_path)
    if change == "old-index":
        from dataclasses import replace
        monkeypatch.setattr(store, "source_artifact", lambda *_: replace(artifact, zip_signature=None))
    elif change == "same-size-rewrite":
        path = artifact.zip_path
        before = path.stat()
        data_in_zip = path.read_bytes()
        assert data in data_in_zip
        path.write_bytes(data_in_zip.replace(data, b"?" * len(data), 1))
        os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns))
        assert store_module._stat_signature(path) != artifact.zip_signature
    entry = {"scope": "logical", "path": f"results/{name}"}
    if change is None:
        def disallow_open(*_, **__):
            pytest.fail("tracked verification decompressed a verified ZIP member")
        monkeypatch.setattr(store, "open_binary", disallow_open)
    memo = AuditDigests(trust_published_zip=True)
    if change == "same-size-rewrite":
        from zipfile import BadZipFile
        with pytest.raises(BadZipFile, match="Bad CRC"):
            provenance.audit_entry_digest(entry, store, logical, tmp_path, memo)
        return
    result = provenance.audit_entry_digest(entry, store, logical, tmp_path, memo)
    memo.validate()
    assert result == (hashlib.sha256(data).hexdigest(), len(data))
    assert memo.metrics()["digest_revalidation_reads"] == int(change == "old-index")
