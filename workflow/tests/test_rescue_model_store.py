"""Lossless compact publications, selective integrity, and legacy interoperability."""
import copy
import errno
import gzip
import hashlib
import json
import sqlite3
import zipfile
from contextlib import closing, contextmanager
from pathlib import Path

import pytest

from workflow.support import rescue_model_store as store


def receipt(directory):
    files = {p.relative_to(directory).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
             for p in directory.rglob("*") if p.is_file() and p.name != "receipt.json"}
    (directory / "receipt.json").write_text(json.dumps({"key": {"species": "test"}, "files": files}, sort_keys=True))


def model(i=0, status="proposal"):
    paf = f"#PAF\tquery{i}\t10\t0\t10\t+\tchr1\t100\t3\t33\t10\t10\t60\n"
    raw = {"seqid": "chr1", "strand": "+", "cds": [[3, 33, 0]], "frameshift": False,
           "coverage": 1.0, "identity": 0.8, "query": f"query{i}", "id": f"old{i}",
           "paf_query": f"query{i}", "paf": paf, "evidence": {"donor": f"species{i}", "query": f"gene{i}"}}
    return {"query": f"query{i}", "seqid": "chr1", "cds": [[3, 36, 0]], "strand": "+",
            "sequence": "ATG" + "AAA" * 9 + "TAA", "coverage": 1.0, "identity": 0.8,
            "id": f"new{i}", "paf": paf, "paf_query": f"query{i}", "raw_prediction": raw,
            "evidence": copy.deepcopy(raw["evidence"]), "status": status, "support": [raw["evidence"]],
            "problems": [], "terminal_completion": {"status": "completed", "query": f"gene{i}"},
            "quality_evidence": {"coding": True}, "partial_evidence": {"partial": i % 2 == 1},
            "unknown": {"null": None, "empty": [], "unicode": "β植物", "number": -0.0}}


def published(tmp_path, records, *, partial=None, revisions=None, codec="gzip", archive_shards=False):
    directory = tmp_path / "worker"
    manifest = store.write_model_store(directory, iter(records), partial_models=partial,
                                       revisions=revisions, shard_bytes=900, codec=codec, archive_shards=archive_shards)
    receipt(directory)
    return directory, manifest


@pytest.mark.parametrize("token", [b"NaN", b"-Infinity", b"1e999", b'"\\ud800"', b'{"\\udfff":0}'])
def test_model_envelope_rejects_invalid_nested_values(token):
    with pytest.raises(ValueError):
        store._decode_line(b'{"context":{"nested":[' + token + b']}}\n')


def test_model_envelope_preserves_unicode_and_float_values():
    text = '{"context":{"literal":"植物","escaped":"\\ud83c\\udf31","x":-2.5e-10}}'
    for encoding in ("utf-8", "utf-16"):
        assert store._decode_line(text.encode(encoding)) == json.loads(text)


@pytest.mark.parametrize("codec", ["gzip", "zstd"])
def test_externally_verified_shards_skip_only_the_second_digest(tmp_path, monkeypatch, codec):
    if codec == "zstd":
        pytest.importorskip("zstandard")
    path = tmp_path / "shard"
    path.write_bytes(store._compress(b'{"context":{}}\n', codec, 1))
    with pytest.raises(ValueError, match="checksum changed"):
        list(store._lines(path, codec, "0" * 64))
    def redundant_digest(*args):
        pytest.fail("unexpected second shard hash")
    monkeypatch.setattr(store, "_HashReader", redundant_digest)
    assert list(store._lines(path, codec)) == [{"context": {}}]


@pytest.mark.parametrize("archive_shards", [False, True])
@pytest.mark.parametrize("codec", ["gzip", "auto", "zstd"])
def test_exact_all_records_fields_order_and_raw_binding(tmp_path, codec, archive_shards):
    if codec == "zstd":
        pytest.importorskip("zstandard")
    original = [model(0, "accepted"), model(1, "accepted_alternative_path"), model(2), model(3)]
    revisions = [{**model(2), "support": [model(0)["evidence"], model(3)["evidence"]]}]
    directory, manifest = published(tmp_path, original, revisions=revisions, codec=codec, archive_shards=archive_shards)
    restored = list(store.iter_models(directory))
    assert restored == original
    assert json.dumps(restored, ensure_ascii=False) == json.dumps(original, ensure_ascii=False)
    assert list(store.iter_accepted_models(directory)) == [original[0]]
    assert list(store.iter_models(directory, statuses={"accepted_alternative_path"})) == [original[1]]
    assert list(store.iter_partial_models(directory)) == [original[1], original[3]]
    assert list(store.iter_revision_models(directory)) == revisions
    assert manifest["counts"]["bodies"] == 1
    assert manifest["codec"] in {"gzip", "zstd"}
    assert list(store.iter_models(directory / "model_store")) == original


def even_candidate(context):
    return int(context["query"].removeprefix("query")) % 2 == 0


@pytest.mark.parametrize("archive_shards", [False, True])
@pytest.mark.parametrize("reader", ["raw_cache", "selective", "parallel_selective", "revision"])
@pytest.mark.parametrize("fault", [None, "full", "corrupt", "source_replaced"])
def test_replay_body_database_uses_verified_scratch(tmp_path, monkeypatch, reader, fault, archive_shards):
    from workflow.support.input_generation_array_state import FreshDigestBatch

    records = [model(i) for i in range(8)]
    directory, _ = published(tmp_path, records, revisions=records if reader == "revision" else None,
                             archive_shards=archive_shards)
    filename = "revision.sqlite" if reader == "revision" else "bodies.sqlite"
    original = directory / "model_store" / filename
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    real_stat, real_copy, real_open = store._stat, store.shutil.copyfile, store._readonly
    opened = []

    def separate_device(path):
        stats = real_stat(path)
        return (-1, *stats[1:]) if path == original else stats

    def copy_body(source, destination):
        if fault == "full":
            destination.write_bytes(b"partial")
            raise OSError(errno.ENOSPC, "No space")
        real_copy(source, destination)
        if fault == "corrupt":
            destination.write_bytes(b"corrupt")
        elif fault == "source_replaced":
            replacement = original.with_name("replacement.sqlite")
            real_copy(source, replacement)
            replacement.replace(original)

    def traced(path):
        opened.append(path)
        if fault == "full":
            assert not any(scratch.glob("gg-model-bodies-*"))
        return real_open(path)

    monkeypatch.setattr(store, "_stat", separate_device)
    monkeypatch.setattr(store.tempfile, "gettempdir", lambda: str(scratch))
    monkeypatch.setattr(store.shutil, "copyfile", copy_body)
    monkeypatch.setattr(store, "_readonly", traced)
    if reader == "raw_cache":
        rows = store.iter_models(directory, verification=FreshDigestBatch())
        expected = records
    elif reader == "revision":
        rows = store.iter_revision_models(directory, frozen_key=store.frozen_model_store_key(directory, kind="revision"))
        expected = records
    else:
        workers = 2 if reader == "parallel_selective" else 1
        rows = store.iter_model_items(directory, context_filter=even_candidate, scan_workers=workers)
        expected = [(i, records[i]) for i in range(0, len(records), 2)]
    if fault in {"corrupt", "source_replaced"}:
        with pytest.raises(ValueError, match="changed during scratch copy"):
            list(rows)
        assert not opened
    else:
        assert list(rows) == expected
        assert len(opened) == 1
        assert opened[0] == original if fault == "full" else scratch in opened[0].parents
    assert not any(scratch.iterdir())


def test_revision_overlay_checks_source_if_scratch_is_on_same_device(tmp_path, monkeypatch):
    records = [model(0)]
    directory, _ = published(tmp_path, records, revisions=records)
    key = store.frozen_model_store_key(directory, kind="revision")
    original = directory / "model_store/revision.sqlite"
    monkeypatch.setattr(store.tempfile, "gettempdir", lambda: str(tmp_path))
    original.write_bytes(original.read_bytes() + b"corrupt")
    with pytest.raises(ValueError, match="checksum changed: revision.sqlite"):
        list(store.iter_revision_models(directory, frozen_key=key))


def test_mutating_restored_candidate_does_not_change_other_candidates(tmp_path):
    directory, _ = published(tmp_path, [model(0), model(1)])
    iterator = store.iter_models(directory)
    first = next(iterator)
    first["cds"][0][0] = 999
    first["raw_prediction"]["cds"][0][0] = 888
    first["problems"].append("bad")
    second = next(iterator)
    assert second == model(1)
    assert list(iterator) == []


def test_parallel_model_store_hashes_preserve_manifest_and_verify_copies(tmp_path, monkeypatch):
    records = [model(i, "accepted" if i % 2 else "proposal") for i in range(16)]
    source, manifest = published(tmp_path, records, archive_shards=True)
    scratch = tmp_path / "scratch"
    scratch.mkdir()

    @contextmanager
    def separate_scratch(_):
        yield scratch

    monkeypatch.setattr(store, "scratch_build_directory", separate_scratch)
    destination = tmp_path / "parallel"
    result = store.write_model_store(destination, records, shard_bytes=900, codec="gzip", publication_workers=4)
    assert result == manifest
    assert (destination / "model_store/manifest.json").read_bytes() == (source / "model_store/manifest.json").read_bytes()

    real_copy = store.shutil.copyfile

    def corrupt_copy(origin, target):
        real_copy(origin, target)
        if target.name == "bodies.sqlite":
            target.write_bytes(b"corrupt")

    for path in scratch.iterdir():
        path.unlink()
    monkeypatch.setattr(store.shutil, "copyfile", corrupt_copy)
    failed = tmp_path / "corrupt"
    with pytest.raises(OSError, match="Copied model-store member differs: bodies.sqlite"):
        store.write_model_store(failed, records, shard_bytes=900, codec="gzip", publication_workers=4)
    assert not (failed / "model_store").exists()

    def fail_sync(path):
        if path.name == "manifest.json":
            raise OSError("failed to sync manifest")

    for path in scratch.iterdir():
        path.unlink()
    monkeypatch.setattr(store.shutil, "copyfile", real_copy)
    monkeypatch.setattr(store, "_sync_file", fail_sync)
    failed = tmp_path / "unsynced"
    with pytest.raises(OSError, match="failed to sync manifest"):
        store.write_model_store(failed, records, shard_bytes=900, codec="gzip", publication_workers=4)
    assert not (failed / "model_store").exists()


@pytest.mark.parametrize('codec', ['gzip', 'zstd'])
def test_stored_body_with_matching_prefix_is_rejected(tmp_path, codec):
    if codec == 'zstd':
        pytest.importorskip('zstandard')
    body = b'expected body'
    sha = hashlib.sha256(body).hexdigest()
    with closing(store._database(tmp_path / 'bodies.sqlite')) as database:
        database.execute('INSERT INTO bodies VALUES (?,?)', (sha, store._compress(body + b'extra', codec, 1)))
        with pytest.raises(ValueError, match='Model-store body hash collision'):
            store._insert_body(database, body, 1, codec, packed_sha=sha)


@pytest.mark.parametrize('frames', ['sized', 'unsized', 'concatenated'])
def test_zstd_model_store_frame_fast_path_preserves_streamed_bytes_and_bound(monkeypatch, frames):
    zstd = pytest.importorskip('zstandard')
    data = b'bounded record'
    first = zstd.ZstdCompressor(write_content_size=frames != 'unsized').compress(data)
    encoded = first + zstd.ZstdCompressor().compress(b'another record') if frames == 'concatenated' else first
    with closing(zstd.ZstdDecompressor().stream_reader(encoded)) as reader:
        expected = reader.read(store.MAX_RECORD_BYTES + 1)
    assert store._decompress(encoded, 'zstd') == expected
    monkeypatch.setattr(store, 'MAX_RECORD_BYTES', len(data) - 1)
    with pytest.raises(ValueError, match='Model-store record exceeds bounded buffer'):
        store._decompress(encoded, 'zstd')


def test_scratch_publication_preserves_exact_store_and_rejects_corrupt_copy(tmp_path, monkeypatch):
    records = [model(0, 'accepted'), model(1), model(2)]
    before, expected = published(tmp_path / 'direct', records, revisions=records, archive_shards=True)
    scratch = tmp_path / 'scratch'
    scratch.mkdir()

    @contextmanager
    def scratch_directory(staging):
        assert not any(staging.iterdir())
        with store.tempfile.TemporaryDirectory(dir=scratch) as directory:
            yield Path(directory)

    monkeypatch.setattr(store, 'scratch_build_directory', scratch_directory)
    after, actual = published(tmp_path / 'local', records, revisions=records, archive_shards=True)
    assert actual == expected
    assert (after / 'receipt.json').read_bytes() == (before / 'receipt.json').read_bytes()
    assert list(store.iter_models(after)) == records
    assert list(store.iter_revision_models(after)) == records

    copy = store.shutil.copyfile

    def corrupt_copy(source, destination):
        assert scratch in source.parents
        copy(source, destination)
        with destination.open('ab') as handle:
            handle.write(b'damage')

    monkeypatch.setattr(store.shutil, 'copyfile', corrupt_copy)
    failed = tmp_path / 'failed'
    with pytest.raises(OSError, match='Copied model-store member differs'):
        store.write_model_store(failed, records, codec='gzip')
    assert not any(failed.iterdir())
    assert not any(scratch.iterdir())


@pytest.mark.parametrize('scope', ['models', 'accepted', 'partial', 'revision'])
def test_repeated_decoded_bodies_keep_every_returned_mutable_field_independent(tmp_path, scope):
    records = [model(2*i+1, 'accepted') for i in range(5)]
    directory, _ = published(tmp_path, records, revisions=records)
    reader = store._iter(directory, scope)
    first, second = next(reader), next(reader)
    first['cds'][0][0] = -1
    second['raw_prediction']['cds'][0][0] = -2
    second['support'][0]['donor'] = 'changed'
    second['unknown']['empty'].append('changed')
    remaining = list(reader)
    assert store._json(remaining) == store._json(records[2:])
    assert store._json(list(store._iter(directory, scope))) == store._json(records)


@pytest.mark.parametrize('byte_limit, entry_limit', [(5000, 20), (1024*1024, 2), (128, 20), (5000, 0)])
def test_decoded_body_cache_remains_bounded_and_oversized_values_are_still_read(tmp_path, monkeypatch, byte_limit, entry_limit):
    records = [{**model(i), 'seqid': 'chr'+str(i//3)} for i in range(36)]
    directory, _ = published(tmp_path, records)
    instances = []
    initialise = store._DecodedBodies.__init__
    def observed(self, *args, **kwargs):
        initialise(self, *args, **kwargs)
        instances.append(self)
    monkeypatch.setattr(store._DecodedBodies, '__init__', observed)
    monkeypatch.setattr(store._DecodedBodies, 'max_decoded_bytes', byte_limit)
    monkeypatch.setattr(store._DecodedBodies, 'max_decoded_entries', entry_limit)
    assert store._json(list(store.iter_models(directory))) == store._json(records)
    assert instances and all(value.decoded_bytes <= byte_limit and len(value.decoded) <= entry_limit for value in instances)
    if byte_limit >= 5000 and entry_limit:
        assert all(value.decoded for value in instances)


def test_repeated_deeply_nested_saved_body_keeps_the_json_decoder_depth_contract(tmp_path):
    nested = 'retained'
    for _ in range(600):
        nested = {'nested': nested}
    records = [{**model(i), 'assembly_ambiguous_bases': nested} for i in range(3)]
    directory, _ = published(tmp_path, records)
    assert store._json(list(store.iter_models(directory))) == store._json(records)


@pytest.mark.parametrize("legacy", [False, True])
def test_model_id_selection_keeps_duplicate_order_fields_and_statuses(tmp_path, legacy):
    records = [{**model(i), "model_id": f"gene{i % 3}"} for i in range(9)]
    records[6]["status"] = "unresolved"
    if legacy:
        directory = tmp_path
        (directory / "models.json").write_text(json.dumps(records))
        receipt(directory)
    else:
        directory, _ = published(tmp_path, records)
    expected = [r for r in records if r["model_id"] == "gene0"]
    actual = list(store.iter_models(directory, model_ids={"gene0", "absent"}))
    assert json.dumps(actual, ensure_ascii=False) == json.dumps(expected, ensure_ascii=False)
    assert list(store.iter_models(directory, model_ids={"gene0"}, statuses={"unresolved"})) == [records[6]]
    assert list(store.iter_models(directory, model_ids=set())) == []


@pytest.mark.parametrize("codec", ["gzip", "zstd"])
def test_model_id_selection_only_reconstructs_matches(tmp_path, monkeypatch, codec):
    if codec == "zstd":
        pytest.importorskip("zstandard")
    records = [{**model(i), "model_id": f"gene{i}"} for i in range(12)]
    directory, _ = published(tmp_path, records, codec=codec)
    calls = []
    unpack = store._unpack

    def counted(envelope, *args, **kwargs):
        calls.append(envelope["context"]["model_id"])
        return unpack(envelope, *args, **kwargs)

    monkeypatch.setattr(store, "_unpack", counted)
    assert list(store.iter_models(directory, model_ids={"gene2", "gene10"})) == [records[2], records[10]]
    assert calls == ["gene2", "gene10"]


@pytest.mark.parametrize("selected", [set(), {"gene0"}])
@pytest.mark.parametrize("member", ["bodies.sqlite", "models-000001.jsonl.gz"])
def test_model_id_selection_checks_unselected_source_bytes(tmp_path, selected, member):
    records = [{**model(i), "model_id": f"gene{i}"} for i in range(4)]
    directory, _ = published(tmp_path, records)
    key = store.frozen_model_store_key(directory)
    path = directory / "model_store" / member
    with path.open("ab") as handle:
        handle.write(gzip.compress(b"") if member.endswith(".gz") else b"changed")
    with pytest.raises(ValueError, match="checksum"):
        list(store.iter_models(directory, model_ids=selected, frozen_key=key))


@pytest.mark.parametrize("member", ["receipt.json", "model_store/bodies.sqlite"])
def test_model_id_selection_preserves_end_generation_and_member_fences(tmp_path, member):
    records = [{**model(i), "model_id": f"gene{i}"} for i in range(3)]
    directory, _ = published(tmp_path, records)
    iterator = store.iter_models(directory, model_ids={"gene0"})
    assert next(iterator) == records[0]
    with (directory / member).open("ab") as handle:
        handle.write(b" ")
    with pytest.raises(ValueError, match="generation|during consumption"):
        list(iterator)


def test_model_id_selection_checks_counts_even_without_matches(tmp_path):
    directory, _ = published(tmp_path, [model(0)])
    path = directory / "model_store/manifest.json"
    value = json.loads(path.read_text())
    value["shards"][0]["count"] += 1
    value["counts"]["models"] += 1
    path.write_text(json.dumps(value))
    receipt(directory)
    with pytest.raises(ValueError, match="shard count"):
        list(store.iter_models(directory, model_ids={"absent"}))


@pytest.mark.parametrize("bad", ["gene0", b"gene0", {1}])
def test_model_id_selection_rejects_ambiguous_id_collections(tmp_path, bad):
    directory, _ = published(tmp_path, [model(0)])
    with pytest.raises(ValueError, match="collection of strings"):
        list(store.iter_models(directory, model_ids=bad))


@pytest.mark.parametrize("legacy_layout", [False, True])
def test_donor_metrics_preserve_all_views_without_duplicating_dna(tmp_path, monkeypatch, legacy_layout):
    records = [model(0, "accepted"), model(1, "accepted")]
    metrics = {"coverage", "identity", "query_span_coverage", "query_start", "query_end", "query_length"}
    for i, record in enumerate(records):
        values = dict(coverage=.91 + i * .01, identity=.8 + i * .05, query_span_coverage=.95,
                      query_start=i, query_end=100 + i, query_length=110 + i)
        record.update(values)
        record["raw_prediction"].update(values)
    revisions = [copy.deepcopy(records[1])]
    with monkeypatch.context() as patch:
        if legacy_layout:
            patch.setattr(store, "BODY_FIELDS", store.BODY_FIELDS | metrics)
        directory, manifest = published(tmp_path, records, revisions=revisions)
    assert manifest["counts"]["bodies"] == (2 if legacy_layout else 1)
    for read, expected in [(store.iter_models, records), (store.iter_accepted_models, records),
                           (store.iter_partial_models, [records[1]]), (store.iter_revision_models, revisions)]:
        assert json.dumps(list(read(directory)), ensure_ascii=False) == json.dumps(expected, ensure_ascii=False)
    restored = list(store.iter_models(directory))
    restored[0]["coverage"] = .1
    restored[0]["raw_prediction"]["query_end"] = -1
    assert list(store.iter_models(directory)) == records


@pytest.mark.parametrize("prefix", ["##PAF\t", "#PAF\t", ""])
@pytest.mark.parametrize("newline", ["\n", "\r\n", ""])
def test_real_miniprot_paf_aliases_share_body_with_exact_nested_binding(tmp_path, prefix, newline):
    records = [model(0), model(1)]
    for record in records:
        record["paf"] = prefix + record["paf"].removeprefix("#PAF\t").rstrip("\r\n") + newline
        record["raw_prediction"]["paf"] = record["paf"]
    body0, envelope0 = store._pack(records[0])
    body1, envelope1 = store._pack(records[1])
    assert body0 == body1
    assert envelope0 != envelope1
    assert b"query0" not in body0 and b"query1" not in body1
    assert store._unpack(envelope0, body0) == records[0]
    directory, manifest = published(tmp_path, records)
    assert manifest["counts"]["bodies"] == 1
    assert list(store.iter_models(directory)) == records


@pytest.mark.parametrize("kind", ["models", "accepted", "partial", "revision"])
def test_frozen_key_verify_and_atomic_legacy_export(tmp_path, kind):
    records = [model(0, "accepted"), model(1), model(2)]
    revisions = [model(9)]
    directory, _ = published(tmp_path, records, revisions=revisions)
    key = store.frozen_model_store_key(directory, kind=kind)
    assert key["kind"] == kind
    assert "model_store/manifest.json" in key["files"]
    assert store.verify_model_store_key(directory, key) is True
    output = tmp_path / f"{kind}.json"
    store.export_legacy_models(directory, output, kind=kind, frozen_key=key)
    expected = {"models": records, "accepted": records[:1], "partial": records[1:2], "revision": revisions}[kind]
    assert json.loads(output.read_text()) == expected


def test_accepted_and_revision_only_verify_their_own_dependencies(tmp_path, monkeypatch):
    directory, manifest = published(tmp_path, [model(0, "accepted"), model(1)], revisions=[model(2)])
    calls = []
    original = store._digest
    monkeypatch.setattr(store, "_digest", lambda p: (calls.append(Path(p).name), original(p))[1])
    key = store.frozen_model_store_key(directory, kind="accepted")
    assert calls == []  # Capture only reads small manifest/receipt snapshots.
    assert set(key["files"]) == {"model_store/manifest.json", "model_store/accepted.sqlite"}
    (directory / "model_store" / manifest["shards"][1]["path"]).write_bytes(b"broken rejected shard")
    assert list(store.iter_accepted_models(directory)) == [model(0, "accepted")]
    assert list(store.iter_revision_models(directory)) == [model(2)]
    assert "bodies.sqlite" not in calls
    with pytest.raises((ValueError, gzip.BadGzipFile)):
        list(store.iter_models(directory))


def test_partial_scope_excludes_unrelated_shards_and_preserves_explicit_order(tmp_path):
    records = [model(0), model(1), model(2)]
    directory, manifest = published(tmp_path, records, partial=[records[2], records[0], records[2]])
    key = store.frozen_model_store_key(directory, kind="partial")
    unused = manifest["shards"][1]["path"]
    assert f"model_store/{unused}" not in key["files"]
    (directory / "model_store" / unused).write_bytes(b"unused bad shard")
    assert list(store.iter_partial_models(directory, frozen_key=key)) == [records[2], records[0], records[2]]


@pytest.mark.parametrize("ordinals", [(12, 2, 2, 7, 0, 12), (2, 2, 2, 7, 12, 12)])
def test_partial_sparse_repeated_records_keep_full_qc_and_independence(tmp_path, ordinals):
    records = [model(i, "accepted_alternative_path" if i == 2 else "proposal") for i in range(13)]
    for i, record in enumerate(records):
        record["problems"] = ["missing_stop", "internal_stop"] if i % 3 == 0 else []
        record["unknown"]["lineage"] = {"source_rescue": [i, "植物🙂"]}
    partial = [records[i] for i in ordinals]
    directory = tmp_path / "worker"
    manifest = store.write_model_store(directory, records, partial_models=partial,
                                       shard_bytes=5500, codec="gzip")
    assert len(manifest["shards"]) > 1
    assert manifest["partial_ordered"] == (list(ordinals) == sorted(ordinals))
    receipt(directory)
    restored = list(store.iter_partial_models(directory))
    assert json.dumps(restored, ensure_ascii=False) == json.dumps(partial, ensure_ascii=False)
    iterator = store.iter_partial_models(directory)
    first = next(iterator)
    first["unknown"]["lineage"]["source_rescue"].append("changed")
    first["raw_prediction"]["cds"][0][0] = -1
    second = next(iterator)
    second["problems"].append("changed")
    assert next(iterator) == records[2]
    assert list(iterator) == partial[3:]


def test_partial_lookup_sql_is_bounded_by_shards_instead_of_envelope_count(tmp_path, monkeypatch):
    records = [model(i) for i in range(120)]
    partial = [records[i] for i in (117, 2, 2, 79, 119)]
    directory = tmp_path / "worker"
    manifest = store.write_model_store(directory, records, partial_models=partial,
                                       shard_bytes=1024 * 1024, codec="gzip")
    assert len(manifest["shards"]) == 1
    receipt(directory)
    statements = []
    original = store._readonly
    def traced(path):
        db = original(path)
        if Path(path).name == "partial.sqlite":
            db.set_trace_callback(statements.append)
        return db
    monkeypatch.setattr(store, "_readonly", traced)
    assert list(store.iter_partial_models(directory)) == partial
    reference_reads = [sql for sql in statements if sql.lstrip().upper().startswith("SELECT")]
    assert len(reference_reads) <= 2 + len(manifest["shards"])


@pytest.mark.parametrize("line", [-1, 9999, None, 0.5])
def test_partial_invalid_line_reference_rejected_after_authenticating_receipt(tmp_path, line):
    records = [model(i) for i in range(3)]
    directory, _ = published(tmp_path, records, partial=[records[1]])
    with sqlite3.connect(directory / "model_store/partial.sqlite") as db:
        db.execute("UPDATE refs SET line=?", (line,))
    path = directory / "model_store/manifest.json"
    manifest = json.loads(path.read_text())
    manifest["files"]["partial.sqlite"] = hashlib.sha256(
        (directory / "model_store/partial.sqlite").read_bytes()).hexdigest()
    path.write_text(json.dumps(manifest))
    receipt(directory)
    with pytest.raises(ValueError, match="partial.*(line|reference)"):
        list(store.iter_partial_models(directory))


def test_partial_consumes_trailing_unreferenced_bytes_and_checks_hash(tmp_path):
    records = [model(i) for i in range(3)]
    directory = tmp_path / "worker"
    manifest = store.write_model_store(directory, records, partial_models=[records[0]],
                                       shard_bytes=1024 * 1024, codec="gzip", archive_shards=False)
    receipt(directory)
    key = store.frozen_model_store_key(directory, kind="partial")
    path = directory / "model_store" / manifest["shards"][0]["path"]
    with path.open("ab") as handle:
        handle.write(gzip.compress(b""))
    iterator = store.iter_partial_models(directory, frozen_key=key)
    assert next(iterator) == records[0]
    with pytest.raises(ValueError, match="shard checksum"):
        list(iterator)


def test_partial_authentic_shard_wrong_count_rejected_at_end(tmp_path):
    records = [model(i) for i in range(3)]
    directory = tmp_path / "worker"
    store.write_model_store(directory, records, partial_models=[records[0]],
                            shard_bytes=1024 * 1024, codec="gzip")
    path = directory / "model_store/manifest.json"
    manifest = json.loads(path.read_text())
    manifest["shards"][0]["count"] += 1
    manifest["counts"]["models"] += 1
    path.write_text(json.dumps(manifest))
    receipt(directory)
    iterator = store.iter_partial_models(directory)
    assert next(iterator) == records[0]
    with pytest.raises(ValueError, match="shard count"):
        list(iterator)


@pytest.mark.parametrize("member", ["accepted.sqlite", "bodies.sqlite", "models-000000.jsonl.gz"])
def test_mutated_or_missing_consumed_member_rejected(tmp_path, member):
    directory, _ = published(tmp_path, [model(0, "accepted")])
    kind = "accepted" if member == "accepted.sqlite" else "models"
    key = store.frozen_model_store_key(directory, kind=kind)
    path = directory / "model_store" / member
    with path.open("ab") as handle:
        handle.write(b"mutation")
    with pytest.raises(ValueError, match="checksum"):
        store.verify_model_store_key(directory, key)
    path.unlink()
    with pytest.raises(ValueError, match="Missing"):
        store.verify_model_store_key(directory, key)


def test_generation_and_end_fences(tmp_path):
    directory, _ = published(tmp_path, [model(0), model(1)])
    key = store.frozen_model_store_key(directory)
    iterator = store.iter_models(directory, frozen_key=key)
    assert next(iterator) == model(0)
    receipt_path = directory / "receipt.json"
    receipt_path.write_bytes(receipt_path.read_bytes() + b" ")
    with pytest.raises(ValueError, match="generation"):
        list(iterator)
    with pytest.raises(ValueError, match="generation"):
        store.verify_model_store_key(directory, key)


def test_member_mutation_after_initial_verification_rejected_at_end(tmp_path):
    directory, _ = published(tmp_path, [model(0), model(1)])
    iterator = store.iter_models(directory)
    next(iterator)
    path = directory / "model_store/bodies.sqlite"
    with path.open("ab") as handle:
        handle.write(b"changed while reading")
    with pytest.raises(ValueError, match="during consumption"):
        list(iterator)


@pytest.mark.parametrize("legacy", [False, True])
def test_live_accepted_verification_reads_each_member_once_and_keeps_copies_independent(tmp_path, monkeypatch, legacy):
    from workflow.support import input_generation_array_state as state

    records = [model(0, "accepted"), model(1)]
    if legacy:
        directory = tmp_path
        (directory / "models.json").write_text(json.dumps(records))
        receipt(directory)
    else:
        directory, _ = published(tmp_path, records)
    key = store.frozen_model_store_key(directory, kind="accepted")
    calls = []
    real_digest = state.digest

    def hashed(path):
        calls.append(str(path))
        return real_digest(path)

    monkeypatch.setattr(state, "digest", hashed)
    monkeypatch.setattr(store, "_digest", hashed)
    proof = state.FreshDigestBatch()
    expected = {str(directory / member): sha for member, sha in key["files"].items()}
    expected[str(directory / "receipt.json")] = key["producer_receipt_sha256"]
    assert proof.read(expected) == expected
    first = list(store.iter_accepted_models(directory, frozen_key=key, verification=proof))
    assert first == records[:1]
    first[0]["cds"][0][0] = -99
    assert list(store.iter_accepted_models(directory, frozen_key=key, verification=proof)) == records[:1]
    assert sorted(calls) == sorted(expected)
    proof.check()


@pytest.mark.parametrize("legacy", [False, True])
@pytest.mark.parametrize("when", ["before_read", "after_prehash", "during_consumption", "after_consumption"])
def test_live_accepted_verification_rejects_content_mutation(tmp_path, legacy, when):
    from workflow.support.input_generation_array_state import FreshDigestBatch

    records = [model(0, "accepted"), model(1, "accepted")]
    if legacy:
        directory = tmp_path
        (directory / "models.json").write_text(json.dumps(records))
        receipt(directory)
    else:
        directory, _ = published(tmp_path, records)
    key = store.frozen_model_store_key(directory, kind="accepted")
    member = directory / ("models.json" if legacy else "model_store/accepted.sqlite")
    proof = FreshDigestBatch()
    if when == "after_prehash":
        proof.read([member])
    iterator = store.iter_accepted_models(directory, frozen_key=key, verification=proof)
    if when == "during_consumption":
        assert next(iterator) == records[0]
    if when == "after_consumption":
        assert list(iterator) == records
    with member.open("ab") as handle:
        handle.write(b" ")
    with pytest.raises((ValueError, OSError), match="checksum|changed"):
        if when == "after_consumption":
            proof.check()
        else:
            list(iterator)


@pytest.mark.parametrize("bad", ["../outside", "/absolute", "a/../b", "a\\b", "a//b", "./a", "bad\nname"])
def test_unsafe_receipt_members_rejected(tmp_path, bad):
    directory, _ = published(tmp_path, [])
    value = json.loads((directory / "receipt.json").read_text())
    value["files"][bad] = "0" * 64
    (directory / "receipt.json").write_text(json.dumps(value))
    with pytest.raises(ValueError, match="Unsafe"):
        store.frozen_model_store_key(directory)


def test_symlink_members_and_unreceipted_manifest_rejected(tmp_path):
    directory, _ = published(tmp_path, [model(0)])
    member = directory / "model_store/bodies.sqlite"
    saved = tmp_path / "saved.sqlite"
    member.rename(saved)
    member.symlink_to(saved)
    key = store.frozen_model_store_key(directory)
    with pytest.raises(ValueError, match="Symlink"):
        store.verify_model_store_key(directory, key)
    value = json.loads((directory / "receipt.json").read_text())
    del value["files"]["model_store/manifest.json"]
    (directory / "receipt.json").write_text(json.dumps(value))
    with pytest.raises(ValueError, match="not bound"):
        store.frozen_model_store_key(directory)


@pytest.mark.parametrize("kind", ["models", "accepted", "partial", "revision"])
def test_legacy_reader_export_and_missing_optional_files(tmp_path, kind):
    records = [model(0, "accepted"), model(1, "accepted_alternative_path")]
    (tmp_path / "models.json").write_text(json.dumps(records))
    receipt(tmp_path)
    expected = {"models": records, "accepted": records[:1], "partial": [], "revision": []}[kind]
    key = store.frozen_model_store_key(tmp_path, kind=kind)
    assert store.verify_model_store_key(tmp_path, key)
    output = tmp_path.parent / f"export-{tmp_path.name}-{kind}.json"
    store.export_legacy_models(tmp_path, output, kind=kind, frozen_key=key)
    assert json.loads(output.read_text()) == expected
    if kind in {"partial", "revision"}:
        optional = "partial_models.json" if kind == "partial" else "revision_candidates.json"
        (tmp_path / optional).write_text("[]")
        with pytest.raises(ValueError):
            store.verify_model_store_key(tmp_path, key)


def test_legacy_malformed_or_mutated_array_rejected(tmp_path):
    path = tmp_path / "models.json"
    path.write_text('[{"query":"x"},]')
    receipt(tmp_path)
    with pytest.raises(ValueError):
        list(store.iter_models(tmp_path))
    path.write_text("[]")
    with pytest.raises(ValueError, match="checksum"):
        list(store.iter_models(tmp_path))


def test_failed_write_cleans_and_does_not_replace_existing_publication(tmp_path):
    def bad():
        yield model(0)
        raise RuntimeError("producer failed")
    with pytest.raises(RuntimeError, match="producer failed"):
        store.write_model_store(tmp_path, bad(), codec="gzip")
    assert list(tmp_path.iterdir()) == []
    store.write_model_store(tmp_path, [model(0)], codec="gzip")
    before = (tmp_path / "model_store/manifest.json").read_bytes()
    with pytest.raises(ValueError, match="already exists"):
        store.write_model_store(tmp_path, [], codec="gzip")
    assert (tmp_path / "model_store/manifest.json").read_bytes() == before


def test_partial_nonmember_and_nonfinite_record_rejected(tmp_path):
    with pytest.raises(ValueError, match="exact"):
        store.write_model_store(tmp_path, [model(0)], partial_models=[model(1)], codec="gzip")
    assert list(tmp_path.iterdir()) == []
    with pytest.raises(ValueError):
        store.write_model_store(tmp_path, [{**model(0), "identity": float("nan")}], codec="gzip")
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("records", [[], [model(0)]])
def test_producer_can_read_before_receipt_only_with_explicit_unverified_mode(tmp_path, records):
    store.write_model_store(tmp_path, records, codec="gzip")
    assert list(store.iter_models(tmp_path, verify=False)) == records
    with pytest.raises(ValueError, match="receipt"):
        list(store.iter_models(tmp_path))
    with pytest.raises(ValueError, match="immutable"):
        store.export_legacy_models(tmp_path, tmp_path / "model_store/legacy.json", verify=False)


def test_missing_null_empty_fields_and_unknown_raw_fields_preserved(tmp_path):
    records = [{"x": 1}, {"sequence": None, "raw_prediction": None},
               {"raw_prediction": {"custom": {}, "cds": [], "paf": "not a PAF"}, "cds": []}]
    directory, _ = published(tmp_path, records)
    assert list(store.iter_models(directory)) == records


def test_actual_body_dedup_and_no_large_partial_duplicate(tmp_path):
    records = [model(i) for i in range(50)]
    directory, manifest = published(tmp_path, records)
    with sqlite3.connect(directory / "model_store/bodies.sqlite") as db:
        assert db.execute("SELECT COUNT(*) FROM bodies").fetchone()[0] == 1
        assert {x[0] for x in db.execute("SELECT name FROM sqlite_master WHERE type='table'")} == {"bodies"}
    with sqlite3.connect(directory / "model_store/partial.sqlite") as db:
        assert db.execute("SELECT COUNT(*) FROM refs").fetchone()[0] == 25
        assert db.execute("SELECT DISTINCT typeof(shard) FROM refs").fetchall() == [("integer",)]
        assert {x[0] for x in db.execute("SELECT name FROM sqlite_master WHERE type='table'")} == {"refs"}
    assert manifest["counts"]["models"] == 50


def test_body_batches_append_in_input_order_and_check_existing_hashes(tmp_path):
    bodies = {}
    for i in range(store.BODY_DB_BATCH + 1):
        body = store._json({"sequence": "ACGT" * i})
        bodies[hashlib.sha256(body).hexdigest()] = body
    with closing(store._database(tmp_path / "bodies.sqlite")) as db:
        store._insert_bodies(db, bodies, store._Bodies(db, "gzip"), 1)
        # A fresh body cache forces comparison against the stored bytes.
        store._insert_bodies(db, bodies, store._Bodies(db, "gzip"), 1)
        assert db.execute("SELECT sha FROM bodies ORDER BY rowid").fetchall() == [(sha,) for sha in bodies]
        first = next(iter(bodies))
        with pytest.raises(ValueError, match="body hash collision"):
            store._insert_bodies(db, {first: b"different"}, store._Bodies(db, "gzip"), 1)
        for invalid in (None, first):
            with pytest.raises(sqlite3.IntegrityError):
                db.execute("INSERT INTO bodies VALUES (?,?)", (invalid, b"data"))


def test_without_rowid_body_store_and_overlays_remain_readable(tmp_path, monkeypatch):
    def legacy_database(path):
        db = sqlite3.connect(path)
        db.execute("CREATE TABLE bodies (sha TEXT PRIMARY KEY, data BLOB NOT NULL) WITHOUT ROWID")
        return db

    records = [model(0, "accepted"), {**model(1), "sequence": "ATGCCCTAA"}, model(2, "accepted")]
    revisions = records[::-1]
    with monkeypatch.context() as writer:
        writer.setattr(store, "_database", legacy_database)
        directory, _ = published(tmp_path, records, revisions=revisions)
    assert list(store.iter_models(directory)) == records
    assert list(store.iter_accepted_models(directory)) == records[::2]
    assert list(store.iter_partial_models(directory)) == [records[1]]
    assert list(store.iter_revision_models(directory)) == revisions


@pytest.mark.parametrize("explicit", [False, True])
def test_all_model_lookup_index_is_ephemeral_or_never_created(tmp_path, explicit, monkeypatch):
    records = [model(i) for i in range(6)]
    original = store.sqlite3.connect
    lookup_paths = []
    def track(path, *args, **kwargs):
        if Path(path).name == ".lookup.sqlite":
            lookup_paths.append(Path(path))
        return original(path, *args, **kwargs)
    monkeypatch.setattr(store.sqlite3, "connect", track)
    partial = [records[5], records[1]] if explicit else None
    directory, manifest = published(tmp_path, records, partial=partial)
    assert bool(lookup_paths) == explicit
    assert not any(p.exists() for p in lookup_paths)
    assert all("lookup" not in member for member in manifest["files"])
    with original(directory / "model_store/bodies.sqlite") as db:
        assert db.execute("SELECT COUNT(*) FROM sqlite_master WHERE name='model_refs'").fetchone()[0] == 0
    assert list(store.iter_partial_models(directory)) == (partial if explicit else records[1::2])


@pytest.mark.parametrize("explicit", [False, True])
def test_model_order_partial_reader_does_not_materialize_context_spool(tmp_path, explicit, monkeypatch):
    records = [model(i) for i in range(6)]
    partial = [records[1], records[1], records[5]] if explicit else None
    directory, manifest = published(tmp_path, records, partial=partial)
    assert manifest["partial_ordered"] is True
    def forbid(*args, **kwargs):
        raise AssertionError("Monotonic partial references must stream without spool")
    monkeypatch.setattr(store.tempfile, "TemporaryDirectory", forbid)
    assert list(store.iter_partial_models(directory)) == (partial if explicit else records[1::2])


def test_atomic_directory_export_with_bound_receipt(tmp_path):
    records = [model(0, "accepted"), model(1)]
    revisions = [model(2)]
    source, _ = published(tmp_path, records, revisions=revisions)
    destination = tmp_path / "legacy-export"
    proof = store.export_legacy_models(source, destination, directory=True)
    assert json.loads((destination / "models.json").read_text()) == records
    assert json.loads((destination / "partial_models.json").read_text()) == records[1:]
    assert json.loads((destination / "revision_candidates.json").read_text()) == revisions
    assert proof == json.loads((destination / "export_receipt.json").read_text())
    assert proof["source_keys"]["models"] == store.frozen_model_store_key(source)
    with pytest.raises(ValueError, match="already exists"):
        store.export_legacy_models(source, destination, directory=True)


def test_directory_export_source_generation_change_discards_partial_output(tmp_path, monkeypatch):
    source, _ = published(tmp_path, [model(0)])
    original = store.export_legacy_models
    def changing(*args, **kwargs):
        result = original(*args, **kwargs)
        if not kwargs.get("directory"):
            (source / "receipt.json").write_text((source / "receipt.json").read_text() + " ")
        return result
    monkeypatch.setattr(store, "export_legacy_models", changing)
    destination = tmp_path / "must-not-publish"
    with pytest.raises(ValueError, match="generation"):
        original(source, destination, directory=True)
    assert not destination.exists()
    assert not list(tmp_path.glob(".model-export-*"))


def test_manifest_rejects_duplicate_shard_with_matching_ordinals(tmp_path):
    directory, manifest = published(tmp_path, [model(0), model(1)])
    manifest["shards"][1]["path"] = manifest["shards"][0]["path"]
    (directory / "model_store/manifest.json").write_text(json.dumps(manifest))
    receipt(directory)
    with pytest.raises(ValueError, match="Malformed model-store shard index"):
        store.frozen_model_store_key(directory)


@pytest.mark.parametrize("change", ["schema", "codec", "count", "scope", "unsafe_shard"])
def test_unknown_or_malformed_manifest_rejected_even_with_new_receipt(tmp_path, change):
    directory, manifest = published(tmp_path, [model(0)])
    if change == "schema":
        manifest["schema"] = True
    elif change == "codec":
        manifest["codec"] = manifest["body_codec"] = "unknown"
    elif change == "count":
        manifest["counts"]["models"] = 9
    elif change == "scope":
        manifest["scopes"]["accepted"] = ["bodies.sqlite"]
    else:
        manifest["files"]["../outside"] = "0" * 64
    (directory / "model_store/manifest.json").write_text(json.dumps(manifest))
    receipt(directory)
    with pytest.raises(ValueError):
        store.frozen_model_store_key(directory)


def test_bounded_body_and_envelope_fail_without_partial_publication(tmp_path, monkeypatch):
    monkeypatch.setattr(store, "MAX_RECORD_BYTES", 128)
    with pytest.raises(ValueError, match="bounded"):
        store.write_model_store(tmp_path, [model(0)], codec="gzip")
    assert not list(tmp_path.iterdir())


def test_legacy_export_cannot_overwrite_its_source(tmp_path):
    records = [model(0)]
    (tmp_path / "models.json").write_text(json.dumps(records))
    receipt(tmp_path)
    with pytest.raises(ValueError, match="consumed source"):
        store.export_legacy_models(tmp_path, tmp_path / "models.json")
    assert json.loads((tmp_path / "models.json").read_text()) == records


def test_writer_defaults_to_a_stored_zip_and_rejects_a_changed_member(tmp_path):
    directory = tmp_path / "worker"
    records = [model(i, "accepted" if i == 0 else "proposal") for i in range(6)]
    manifest = store.write_model_store(directory, records, shard_bytes=900, codec="gzip")
    receipt(directory)
    root = directory / "model_store"
    archive = root / store.SHARD_ARCHIVE
    key = store.frozen_model_store_key(directory)
    assert key["files"]["model_store/models.zip"] == manifest["files"]["models.zip"]
    assert not any((root / shard["path"]).exists() for shard in manifest["shards"])
    assert list(store.iter_models(directory, frozen_key=key)) == records

    # Repacking a modified gzip member gives it a valid ZIP CRC. The rescue
    # reader still rejects it by the original member's receipted SHA-256.
    replacement = tmp_path / "replacement.zip"
    with zipfile.ZipFile(archive) as source, zipfile.ZipFile(replacement, "x") as output:
        for i, info in enumerate(source.infolist()):
            assert info.compress_type == zipfile.ZIP_STORED
            body = source.read(info)
            output.writestr(info, body + gzip.compress(b"") if i == 0 else body)
    replacement.replace(archive)
    assert list(store.iter_accepted_models(directory)) == [records[0]]
    with pytest.raises(ValueError, match="Model-store shard checksum changed"):
        list(store.iter_models(directory, frozen_key=key))
    with pytest.raises(ValueError, match="Model-store checksum changed"):
        store.verify_model_store_key(directory, key)
