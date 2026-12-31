"""Lossless, bounded rescue-model publications with selective verified readers.

Candidate order and every JSON field are retained. Shared bodies contain only
exactly equal predictor/DNA values; evidence and decisions remain per candidate.
The manifest is an index, not an independent trust anchor: verified readers bind
it and their consumed members to the enclosing producer receipt. A streaming
reader must be exhausted to complete its checksum and generation fence.
"""
import errno
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import sqlite3
import sys
import tempfile
import zipfile
from collections import OrderedDict, deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, closing, contextmanager, nullcontext
from itertools import batched, chain, islice
from pathlib import Path, PurePosixPath

if __package__:
    from .filesystem_io import scratch_build_directory
    from .stage_output_hashes import hash_paths
    from .supervised_pool import supervised_pool
else:
    from filesystem_io import scratch_build_directory
    from stage_output_hashes import hash_paths
    from supervised_pool import supervised_pool

FORMAT = "gg_rescue_model_store_v1"
SHARD_ARCHIVE = "models.zip"
LEGACY_SHARD_ARCHIVE = "legacy-models.zip"
KINDS = {"models", "accepted", "partial", "revision"}
BODY_FIELDS = frozenset({
    "seqid", "strand", "cds", "sequence", "assembly_ambiguous_bases",
    "frameshift", "paf_seqid", "paf_strand", "search",
})
# Donor alignment metrics belong to the existing per-candidate context, including
# raw_prediction. Otherwise each metric variant duplicates an identical DNA body.
# The layout records both placements, so old stores and readers remain valid.
SHARD_BYTES = 128 * 1024 * 1024
BODY_DB_BATCH = 128
MAX_RECORD_BYTES = 64 * 1024 * 1024
_SHA = re.compile(r"[0-9a-f]{64}\Z")
_PAF = re.compile(r"\A(##?PAF\t)?([^\t\r\n]+)(\t[^\r\n]*)(\r?\n)?\Z")
_JSON = json.JSONEncoder(ensure_ascii=False, allow_nan=False, separators=(",", ":"))
_SORTED_JSON = json.JSONEncoder(ensure_ascii=False, allow_nan=False, separators=(",", ":"), sort_keys=True)


def _json(value, *, sort=False):
    encoder = _SORTED_JSON if sort else _JSON
    return encoder.encode(value).encode("utf-8")


def _codec(value):
    if value not in {"auto", "gzip", "zstd"}:
        raise ValueError("Unsupported model-store compression")
    if value != "gzip":
        try:
            import zstandard
        except ImportError:
            if value == "zstd":
                raise ValueError("Model-store zstd codec requires zstandard") from None
        else:
            return "zstd", zstandard.__version__
    return "gzip", "stdlib"


def _compress(value, codec, level):
    if codec == "gzip":
        return gzip.compress(value, compresslevel=level, mtime=0)
    import zstandard
    return zstandard.ZstdCompressor(level=level, write_checksum=True).compress(value)


def _decompress(value, codec, *, expected_size=None):
    limit = MAX_RECORD_BYTES if expected_size is None else min(MAX_RECORD_BYTES, expected_size)
    if codec == "gzip":
        reader = gzip.GzipFile(fileobj=io.BytesIO(value), mode="rb")
    else:
        import zstandard
        decoder = zstandard.ZstdDecompressor()
        try:
            # SQLite bodies and overlays written here are single frames with
            # a declared size. Keep the streaming path for older encodings
            # and require the same bounds before allocating output.
            size = zstandard.frame_content_size(value)
            if 0 < size <= limit:
                return decoder.decompress(value, allow_extra_data=False)
        except zstandard.ZstdError:
            # The streaming reader retains its existing behavior for frames
            # with extra data and reports errors on undecodable content.
            decoder = zstandard.ZstdDecompressor()
        reader = decoder.stream_reader(io.BytesIO(value))
    with reader:
        # A writer comparing a stored body to known bytes needs at most one
        # extra byte to reject unequal bodies. Readers keep the full bound.
        result = reader.read(limit + 1)
    if len(result) > MAX_RECORD_BYTES:
        raise ValueError("Model-store record exceeds bounded buffer")
    return result


def _writer(path, codec, level):
    if codec == "gzip":
        return gzip.GzipFile(filename=path, mode="wb", compresslevel=level, mtime=0)
    import zstandard
    return zstandard.ZstdCompressor(level=level, write_checksum=True).stream_writer(Path(path).open("wb"))


def _digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _sync_directory(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _sync_file(path):
    with path.open("rb") as handle:
        os.fsync(handle.fileno())


def _sync_files(paths, workers):
    if workers == 1:
        for path in paths:
            _sync_file(path)
    else:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            for batch in batched(paths, workers * 16):
                list(executor.map(_sync_file, batch))


def _safe_member(value):
    if (not isinstance(value, str) or not value or "\\" in value
            or any(ord(c) < 32 for c in value)):
        raise ValueError("Unsafe model-store member")
    p = PurePosixPath(value)
    if p.is_absolute() or str(p) != value or any(c in {"", ".", ".."} for c in p.parts):
        raise ValueError("Unsafe model-store member")
    return value


def _member(root, value):
    value = _safe_member(value)
    current = root
    for part in PurePosixPath(value).parts:
        current = current / part
        if current.is_symlink():
            raise ValueError("Symlink model-store member")
    if not current.is_file():
        raise ValueError(f"Missing model-store member: {value}")
    return current


def _snapshot(path):
    raw = Path(path).read_bytes()
    try:
        value = json.loads(raw)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError("Malformed model-store metadata") from error
    return value, hashlib.sha256(raw).hexdigest()


def _layout(directory):
    directory = Path(directory).resolve()
    if (directory / "manifest.json").is_file():
        return directory.parent, directory
    return directory, directory / "model_store"


def _split_fields(record):
    shared, context = {}, {}
    for key, value in record.items():
        if key in BODY_FIELDS:
            shared[key] = value
        elif key == "paf" and isinstance(value, str) and (match := _PAF.fullmatch(value)):
            shared[key] = [match[1], match[3], match[4]]
            context[key] = {"paf_query_token": match[2]}
        else:
            context[key] = value
    return shared, context, list(record)


def _shared_body_key(fields):
    """Key plain values and private-batch CDS aliases without copying the latter."""
    items = []
    for name, value in fields.items():
        kind = type(value)
        if kind in (str, int, bool, type(None)):
            key = kind, value
        elif name == "cds" and kind is list:
            # The worker owns the materialized batch and never mutates it.
            key = list, id(value)
        elif name == "raw_prediction" and kind is dict:
            nested = _shared_body_key(value)
            if nested is None:
                return None
            key = dict, nested
        else:
            return None
        items.append((name, key))
    return tuple(items)


def _pack(record, *, _validate_envelope=True, _batch_bodies=None):
    if not isinstance(record, dict) or any(not isinstance(k, str) for k in record):
        raise ValueError("Model-store records must be JSON objects")
    shared, context, order = _split_fields(record)
    raw_order = None
    if isinstance(record.get("raw_prediction"), dict):
        raw_body, raw_context, raw_order = _split_fields(record["raw_prediction"])
        shared["raw_prediction"] = raw_body
        context["raw_prediction"] = raw_context
    key = _shared_body_key(shared) if _batch_bodies is not None else None
    saved = _batch_bodies.get(key) if key is not None else None
    if saved is None:
        body = _json(shared, sort=True)
        if len(body) > MAX_RECORD_BYTES:
            raise ValueError("Model-store body exceeds bounded buffer")
        sha = hashlib.sha256(body).hexdigest()
        if key is not None:
            _batch_bodies[key] = body, sha
    else:
        body, sha = saved
    envelope = {"body": sha, "context": context, "order": order}
    if raw_order is not None:
        envelope["raw_order"] = raw_order
    # Direct calls retain candidate-only validation, including nonfinite values.
    # The writer validates the final stored envelope before any record writes.
    if _validate_envelope:
        _json(envelope)
    return body, envelope


def _restore_fields(shared, context, order):
    if (not isinstance(shared, dict) or not isinstance(context, dict) or not isinstance(order, list)
            or any(not isinstance(k, str) for k in order) or len(set(order)) != len(order)
            or set(order) != set(shared) | set(context)):
        raise ValueError("Malformed model-store field layout")
    result = {}
    for key in order:
        if key == "paf" and key in shared and key in context:
            parts, token = shared[key], context[key]
            if (not isinstance(parts, list) or len(parts) != 3
                    or not isinstance(token, dict) or set(token) != {"paf_query_token"}
                    or not isinstance(token["paf_query_token"], str)
                    or parts[0] not in {None, "#PAF\t", "##PAF\t"} or not isinstance(parts[1], str)
                    or parts[2] not in {None, "\n", "\r\n"}):
                raise ValueError("Malformed shared PAF binding")
            result[key] = (parts[0] or "") + token["paf_query_token"] + parts[1] + (parts[2] or "")
        elif key in shared and key in context:
            raise ValueError("Overlapping model-store fields")
        else:
            result[key] = shared[key] if key in shared else context[key]
    return result


def _unpack(envelope, body, *, _context_owned=False, _body_decoded=False):
    if (not isinstance(envelope, dict) or set(envelope) - {"body", "context", "order", "raw_order", "ordinal"}
            or not _SHA.fullmatch(str(envelope.get("body", "")))):
        raise ValueError("Malformed model-store envelope")
    # Copies must be independent: callers routinely modify CDS/evidence/status.
    shared = body if _body_decoded else json.loads(body)
    context = envelope["context"]
    # Owned contexts were decoded by _decode_line or written to our private
    # partial spool with _json. Other callers still need a validated private copy.
    if not _context_owned:
        context = json.loads(_json(context))
    if "raw_order" in envelope:
        if "raw_prediction" not in shared or "raw_prediction" not in context:
            raise ValueError("Missing raw-prediction field layout")
        context["raw_prediction"] = _restore_fields(
            shared.pop("raw_prediction"), context["raw_prediction"], envelope["raw_order"])
    return _restore_fields(shared, context, envelope["order"])


def _database(path):
    db = sqlite3.connect(path)
    db.execute("PRAGMA journal_mode=OFF")
    db.execute("PRAGMA synchronous=OFF")
    # Append blobs by rowid so random SHA index splits move only keys and rowids.
    db.execute("CREATE TABLE bodies (sha TEXT NOT NULL PRIMARY KEY, data BLOB NOT NULL)")
    return db


def _insert_body(db, body, level, codec, cache=None, *, packed_sha=None):
    sha = hashlib.sha256(body).hexdigest() if packed_sha is None else packed_sha
    if cache is not None and sha in cache.cache:
        if cache.cache[sha] != body:
            raise ValueError("Model-store body hash collision")
        cache.cache.move_to_end(sha)
        return sha
    found = db.execute("SELECT data FROM bodies WHERE sha=?", (sha,)).fetchone()
    if found is None:
        db.execute("INSERT INTO bodies VALUES (?,?)", (sha, cache.compress(body, level) if cache is not None
                                                        else _compress(body, codec, level)))
    elif _decompress(found[0], codec, expected_size=len(body)) != body:
        raise ValueError("Model-store body hash collision")
    if cache is not None:
        cache.remember(sha, body)
    return sha



def _insert_bodies(db, bodies, cache, level):
    """Verify and insert bounded sets of bodies with one SQLite writer."""
    for batch in batched(bodies.items(), BODY_DB_BATCH):
        missing = {}
        for sha, body in batch:
            earlier = cache.cache.get(sha)
            if earlier is None:
                missing[sha] = body
            elif earlier != body:
                raise ValueError("Model-store body hash collision")
            else:
                cache.cache.move_to_end(sha)
        if not missing:
            continue
        parameters = ",".join("?" for _ in missing)
        present = dict(db.execute(f"SELECT sha,data FROM bodies WHERE sha IN ({parameters})", tuple(missing)))
        inserts = []
        for sha, body in missing.items():
            if sha not in present:
                inserts.append((sha, cache.compress(body, level)))
            elif _decompress(present[sha], cache.codec, expected_size=len(body)) != body:
                raise ValueError("Model-store body hash collision")
            cache.remember(sha, body)
        db.executemany("INSERT INTO bodies VALUES (?,?)", inserts)


def _overlay(path):
    db = _database(path)
    db.execute("CREATE TABLE entries (ordinal INTEGER PRIMARY KEY, envelope BLOB NOT NULL)")
    return db


def _add_overlay(db, ordinal, body, envelope, level, codec, cache=None, *, _encoded_envelope=None):
    encoded = _json(envelope) if _encoded_envelope is None else _encoded_envelope
    _add_packed_overlay(db, ordinal, body, envelope["body"], encoded, level, codec, cache)


def _add_packed_overlay(db, ordinal, body, sha, encoded, level, codec, cache):
    _insert_body(db, body, level, codec, cache, packed_sha=sha)
    db.execute("INSERT INTO entries VALUES (?,?)", (ordinal, _compress(encoded, codec, level)))


def write_model_store(directory, models, *, partial_models=None, revisions=None,
                      shard_bytes=SHARD_BYTES, codec="auto", compression_level=1,
                      publication_workers=1, packing_workers=1, archive_shards=True, _restore_audits=None):
    """Atomically publish into ``directory/model_store`` without replacing data.

    ``partial_models=None`` records references for ``partial_evidence.partial``.
    Explicit partial records must be exact members of models. Revision records
    can differ from models and are stored in an independent, small overlay.
    ``publication_workers`` bounds concurrent checksums and file syncs.
    Parallel packing requires stable, picklable input records and is used only
    when the main stream supplies its own partial references.
    Internal producers can keep large audit dictionaries packed across IPC.
    _restore_audits must leave the status and partial-reference fields intact.
    Shards are published in a stored ZIP by default. Existing loose shards remain readable.
    Publication is immutable; the enclosing stage subsequently hashes all files
    into its normal receipt. No receipt is fabricated by this writer.
    """
    codec, codec_version = _codec(codec)
    if type(compression_level) is not int or not 0 <= compression_level <= (9 if codec == "gzip" else 22):
        raise ValueError("Unsupported model-store compression")
    if type(shard_bytes) is not int or shard_bytes < 1:
        raise ValueError("Invalid model-store shard bound")
    if type(publication_workers) is not int or publication_workers < 1:
        raise ValueError("Model-store publication workers must be a positive integer")
    if type(packing_workers) is not int or packing_workers < 1:
        raise ValueError("Model-store packing workers must be a positive integer")
    directory = Path(directory)
    target = directory if directory.name == "model_store" else directory / "model_store"
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() or target.is_symlink():
        raise ValueError("Model-store publication already exists")
    with tempfile.TemporaryDirectory(prefix=".model-store-", dir=target.parent) as directory:
        staging = Path(directory)
        with scratch_build_directory(staging) as work:
            manifest = _build_model_store(work, models, partial_models, revisions, shard_bytes,
                                          codec, codec_version, compression_level, publication_workers, packing_workers,
                                          archive_shards, _restore_audits)
            if work != staging:
                def copy_member(path):
                    target_path = staging / path.name
                    shutil.copyfile(path, target_path)
                    copied = _digest(target_path)
                    if copied != manifest["files"][path.name]:
                        raise OSError(f"Copied model-store member differs: {path.name}")
                    return copied

                hash_paths(work, (work / name for name in _physical_files(manifest)),
                           workers=publication_workers, hash_function=copy_member)
        (staging / "manifest.json").write_bytes(_json(manifest) + b"\n")
        _sync_files(staging.iterdir(), publication_workers)
        os.rename(staging, target)
        _sync_directory(target.parent)
        return manifest


def _encode_model(record, ordinal, *, track_fingerprint=False, batch_bodies=None):
    body, envelope = _pack(record, _validate_envelope=False, _batch_bodies=batch_bodies)
    fingerprint = hashlib.sha256(_json(envelope)).digest() if track_fingerprint else None
    envelope["ordinal"] = ordinal
    packed = _json(envelope) + b"\n"
    if len(packed) > MAX_RECORD_BYTES:
        raise ValueError("Model-store record exceeds bounded buffer")
    return body, envelope["body"], packed, fingerprint


def _encode_model_batch(batch, first, restore_audits=None):
    if restore_audits is not None:
        batch = [restore_audits(row) for row in batch]

    # Live native rescue already shares checked CDS lists across donor hits.
    # Input without such aliases uses the original canonical serializer.
    def is_native(record):
        return type(record) is dict and record.get("search") == "oriongeno_genomewide_path"

    native = [row for row in batch if is_native(row)]
    memo = {} if len(native) > len({id(row.get("cds")) for row in native}) else None
    return [_encode_model(record, ordinal, batch_bodies=memo if is_native(record) else None)
            for ordinal, record in enumerate(batch, first)]


def _encoded_models(models, track_fingerprint, workers, restore_audits=None):
    batch_size = 128
    minimum_records = 512
    models = iter(models)
    if workers > 1 and not track_fingerprint:
        first = list(islice(models, minimum_records))
        models = chain(first, models)
        if len(first) < minimum_records:
            workers = 1
        del first
    if workers == 1 or track_fingerprint:
        for ordinal, record in enumerate(models):
            if restore_audits is not None:
                record = restore_audits(record)
            yield record, _encode_model(record, ordinal, track_fingerprint=track_fingerprint)
        return

    pending = deque()
    ordinal = 0
    with supervised_pool(max_workers=workers) as pool:
        def consume():
            batch, future = pending.popleft()
            yield from zip(batch, future.result(), strict=True)

        for batch in batched(models, batch_size):
            pending.append((batch, pool.submit(_encode_model_batch, batch, ordinal, restore_audits)))
            ordinal += len(batch)
            if len(pending) >= workers * 2:
                yield from consume()
        while pending:
            yield from consume()


def _write_shard(path, packed, codec, level):
    with _writer(path, codec, level) as handle:
        handle.write(packed)


class _ModelShards:
    """Write final shards in order, with at most four queued compression blocks."""

    def __init__(self, path, shard_bytes, codec, level, archive):
        self.path, self.shard_bytes, self.codec, self.level = path, shard_bytes, codec, level
        self.archive = archive
        self.streams = ExitStack()
        self.executor = None
        self.handle = None
        self.pending = deque()
        self.manifest = []
        self.packed = bytearray()
        self.first = self.rows = self.size = 0

    def append(self, packed):
        if self.rows and self.size + len(packed) > self.shard_bytes:
            self._flush(last=True)
        location = len(self.manifest), self.rows
        self.packed.extend(packed)
        self.rows += 1
        self.size += len(packed)
        if len(self.packed) >= 1024 * 1024:
            self._flush(last=False)
        return location

    def _write(self, name, packed, last):
        if self.handle is None:
            if self.archive is None:
                writer = _writer(self.path / name, self.codec, self.level)
            else:
                raw = self.streams.enter_context(self.archive.open(name, "w", force_zip64=True))
                if self.codec == "gzip":
                    writer = gzip.GzipFile(filename=name, fileobj=raw, mode="wb",
                                           compresslevel=self.level, mtime=0)
                else:
                    import zstandard
                    writer = zstandard.ZstdCompressor(level=self.level, write_checksum=True).stream_writer(
                        raw, closefd=False)
            self.handle = self.streams.enter_context(writer)
        self.handle.write(packed)
        if last:
            self.close()

    def _flush(self, *, last):
        extension = "gz" if self.codec == "gzip" else "zst"
        name = f"models-{len(self.manifest):06d}.jsonl.{extension}"
        arguments = name, self.packed, last
        if self.executor is None:
            self._write(*arguments)
        else:
            if len(self.pending) >= 4:
                self.pending.popleft().result()
            self.pending.append(self.executor.submit(self._write, *arguments))
        self.packed = bytearray()
        if last:
            self.manifest.append({"path": name, "first": self.first, "count": self.rows})
            self.first += self.rows
            self.rows = self.size = 0

    def close(self):
        self.handle = None
        self.streams.close()

    def finish(self):
        if self.rows:
            self._flush(last=True)
        while self.pending:
            self.pending.popleft().result()
        return self.manifest


def _build_model_store(tmp, models, partial_models, revisions, shard_bytes, codec, codec_version, compression_level,
                       hash_workers, packing_workers, archive_shards, restore_audits=None):
    dbs = []
    try:
        body_db = _database(tmp / "bodies.sqlite")
        # Give only the main writer a 16 MiB page cache for repeated SHA index updates.
        body_db.execute("PRAGMA cache_size=-16384")
        lookup_db = None
        if partial_models is not None:
            # Needed only to resolve an explicit, possibly reordered legacy
            # partial stream. Never keep all-candidate lookup metadata in the
            # published DNA-body database or build it for normal producers.
            lookup_db = sqlite3.connect(tmp / ".lookup.sqlite")
            lookup_db.execute("PRAGMA journal_mode=OFF")
            lookup_db.execute("PRAGMA synchronous=OFF")
            lookup_db.execute("CREATE TABLE model_refs (fingerprint BLOB, ordinal INTEGER PRIMARY KEY, shard INTEGER, line INTEGER)")
            lookup_db.execute("CREATE INDEX fingerprints ON model_refs(fingerprint)")
        accepted_db = _overlay(tmp / "accepted.sqlite")
        revision_db = _overlay(tmp / "revision.sqlite")
        partial_db = sqlite3.connect(tmp / "partial.sqlite")
        partial_db.execute("CREATE TABLE refs (position INTEGER PRIMARY KEY, ordinal INTEGER, shard INTEGER, line INTEGER)")
        partial_db.execute("CREATE INDEX locations ON refs(shard,line)")
        dbs = [body_db, accepted_db, revision_db, partial_db]
        if lookup_db is not None:
            dbs.append(lookup_db)
        body_cache = _Bodies(body_db, codec)
        accepted_cache = _Bodies(accepted_db, codec)
        revision_cache = _Bodies(revision_db, codec)
        count = accepted_count = partial_count = 0
        partial_ordered, last_partial_ordinal = True, -1
        # Compression uses a single stream and shares the existing worker
        # budget with packers. No full uncompressed shard is buffered.
        threaded = hash_workers > 1 and packing_workers >= 4
        with ExitStack() as resources:
            archive = None
            if archive_shards:
                archive = resources.enter_context(zipfile.ZipFile(tmp / SHARD_ARCHIVE, "x", compression=zipfile.ZIP_STORED))
            shards = _ModelShards(tmp, shard_bytes, codec, compression_level, archive)
            resources.callback(shards.close)
            if threaded:
                shards.executor = resources.enter_context(ThreadPoolExecutor(max_workers=1))
            packers = packing_workers - int(threaded)
            encoded = resources.enter_context(closing(_encoded_models(models, lookup_db is not None, packers, restore_audits)))
            bodies = {}
            body_bytes = 0
            for ordinal, (record, (body, sha, packed, fingerprint)) in enumerate(encoded):
                shard, line = shards.append(packed)
                if sha in body_cache.cache:
                    if body_cache.cache[sha] != body:
                        raise ValueError("Model-store body hash collision")
                    body_cache.cache.move_to_end(sha)
                elif sha in bodies:
                    if bodies[sha] != body:
                        raise ValueError("Model-store body hash collision")
                else:
                    bodies[sha] = body
                    body_bytes += len(body)
                    if len(bodies) >= BODY_DB_BATCH or body_bytes >= 8 * 1024 * 1024:
                        _insert_bodies(body_db, bodies, body_cache, compression_level)
                        bodies.clear()
                        body_bytes = 0
                if lookup_db is not None:
                    lookup_db.execute("INSERT INTO model_refs VALUES (?,?,?,?)", (fingerprint, ordinal, shard, line))
                if record.get("status") == "accepted":
                    _add_packed_overlay(accepted_db, ordinal, body, sha, memoryview(packed)[:-1],
                                        compression_level, codec, accepted_cache)
                    accepted_count += 1
                if partial_models is None and isinstance(record.get("partial_evidence"), dict) and record["partial_evidence"].get("partial"):
                    partial_db.execute("INSERT INTO refs VALUES (?,?,?,?)", (partial_count, ordinal, shard, line))
                    partial_count += 1
                count += 1
            _insert_bodies(body_db, bodies, body_cache, compression_level)
            shards = shards.finish()
        if partial_models is not None:
            for record in partial_models:
                body, envelope = _pack(record, _validate_envelope=False)
                fingerprint = hashlib.sha256(_json(envelope)).digest()
                match = lookup_db.execute("SELECT ordinal,shard,line FROM model_refs WHERE fingerprint=? ORDER BY ordinal LIMIT 1", (fingerprint,)).fetchone()
                if match is None:
                    raise ValueError("Partial record is not an exact model-store member")
                # Verify equal body bytes, not only equal SHA, before referencing.
                _insert_body(body_db, body, compression_level, codec, body_cache, packed_sha=envelope["body"])
                if match[0] < last_partial_ordinal:
                    partial_ordered = False
                last_partial_ordinal = match[0]
                partial_db.execute("INSERT INTO refs VALUES (?,?,?,?)", (partial_count, *match))
                partial_count += 1
            lookup_db.close()
            dbs.remove(lookup_db)
            (tmp / ".lookup.sqlite").unlink()
        revision_count = 0
        for ordinal, record in enumerate(revisions or ()):
            body, envelope = _pack(record, _validate_envelope=False)
            envelope["ordinal"] = ordinal
            # Candidate context must validate before body insertion/collisions.
            packed = _json(envelope)
            _add_overlay(revision_db, ordinal, body, envelope, compression_level, codec, revision_cache,
                         _encoded_envelope=packed)
            del packed
            revision_count += 1
        body_count = body_db.execute("SELECT COUNT(*) FROM bodies").fetchone()[0]
        partial_shards = [shards[r[0]]["path"] for r in partial_db.execute("SELECT DISTINCT shard FROM refs ORDER BY shard")]
        for db in dbs:
            db.commit()
            db.close()
        dbs = []
        hashes = hash_paths(tmp, tmp.iterdir(), workers=hash_workers, hash_function=_digest)
        storage = {}
        if archive_shards:
            storage["shard_archive"] = SHARD_ARCHIVE
            hashes.update(_archive_shard_hashes(tmp, shards))
        files = dict(sorted(hashes.items()))
        scopes = {
            "models": ["bodies.sqlite", *(s["path"] for s in shards)],
            "accepted": ["accepted.sqlite"],
            "revision": ["revision.sqlite"],
            "partial": ["partial.sqlite", *(["bodies.sqlite", *partial_shards] if partial_count else [])],
        }
        return {"schema": 1, "format": FORMAT, "codec": codec, "body_codec": codec,
                "codec_version": codec_version,
                "compression_level": compression_level, "files": files, "scopes": scopes,
                "shards": shards, "partial_ordered": partial_ordered, **storage,
                "counts": {"models": count, "accepted": accepted_count,
                                             "partial": partial_count, "revision": revision_count,
                                             "bodies": body_count}}
    finally:
        for db in dbs:
            db.close()


def _physical_files(manifest, names=None):
    """Map logical shard dependencies to the receipted files on disk."""
    files = manifest["files"]
    names = files if names is None else names
    archive = manifest.get("shard_archive")
    if archive is None:
        return {name: files[name] for name in names}
    shards = {item["path"] for item in manifest["shards"]}
    return {name: files[name] for name in (archive if name in shards else name for name in names)}


def _legacy_archive(store, manifest):
    if "shard_archive" in manifest or not manifest["shards"]:
        return None
    path = store / LEGACY_SHARD_ARCHIVE
    if not os.path.lexists(path):
        return None
    return _member(store, LEGACY_SHARD_ARCHIVE)


def _legacy_members(root, store, manifest, files):
    prefix = store.relative_to(root).as_posix()
    names = (shard["path"] for shard in manifest["shards"])
    return {f"{prefix}/{name}": name for name in names if f"{prefix}/{name}" in files}


@contextmanager
def _open_shards(store, manifest, *, legacy_archive=None):
    archive = manifest.get("shard_archive") or (legacy_archive.name if legacy_archive else None)
    if archive is None:
        yield store
        return
    try:
        with zipfile.ZipFile(_member(store, archive)) as handle:
            members = handle.infolist()
            names = {item["path"] for item in manifest["shards"]}
            if (len(members) != len(names) or {member.filename for member in members} != names
                    or any(member.compress_type != zipfile.ZIP_STORED or member.flag_bits & 1 for member in members)):
                raise ValueError("Model-store ZIP membership or encoding changed")
            yield zipfile.Path(handle)
    except zipfile.BadZipFile as error:
        raise ValueError("Invalid model-store ZIP") from error


def _copy_zip_member(source, archive, name, expected):
    checksum = hashlib.sha256()
    with source.open("rb") as raw, archive.open(name, "w", force_zip64=True) as dest:
        for block in iter(lambda: raw.read(1024 * 1024), b""):
            checksum.update(block)
            dest.write(block)
    if checksum.hexdigest() != expected:
        raise ValueError(f"Model-store source shard changed: {name}")


def _archive_shard_hashes(store, shards):
    manifest = {"shard_archive": SHARD_ARCHIVE, "shards": shards}
    hashes = {}
    with _open_shards(store, manifest) as source:
        for shard in shards:
            name = shard["path"]
            with (source / name).open("rb") as raw:
                hashes[name] = hashlib.file_digest(raw, "sha256").hexdigest()
    return hashes


# Spawned workers each open the ZIP index once and keep their own reader.
_worker_shards = None


def _initialize_worker_shards(store, archive):
    global _worker_shards
    _worker_shards = zipfile.Path(_member(store, archive)) if archive else store


def _validate_manifest(manifest):
    if (not isinstance(manifest, dict) or type(manifest.get("schema")) is not int
            or manifest.get("schema") != 1 or manifest.get("format") != FORMAT
            or manifest.get("codec") not in {"gzip", "zstd"} or manifest.get("body_codec") != manifest.get("codec")
            or not isinstance(manifest.get("files"), dict) or set(manifest.get("scopes", {})) != KINDS
            or not isinstance(manifest.get("counts"), dict) or not isinstance(manifest.get("shards"), list)):
        raise ValueError("Unknown or malformed model-store manifest")
    for member, digest in manifest["files"].items():
        _safe_member(member)
        if not isinstance(digest, str) or not _SHA.fullmatch(digest):
            raise ValueError("Malformed model-store digest")
    for kind, members in manifest["scopes"].items():
        if (not isinstance(members, list) or len(members) != len(set(members))
                or any(p not in manifest["files"] for p in members)):
            raise ValueError("Malformed model-store scope")
        if type(manifest["counts"].get(kind)) is not int or manifest["counts"][kind] < 0:
            raise ValueError("Malformed model-store count")
    _codec(manifest["codec"])
    ordinal = 0
    shard_names, seen = [], set()
    for shard in manifest["shards"]:
        if (not isinstance(shard, dict) or set(shard) != {"path", "first", "count"}
                or shard["path"] not in manifest["files"] or shard["path"] in seen
                or type(shard["first"]) is not int or shard["first"] != ordinal
                or type(shard["count"]) is not int or shard["count"] < 1):
            raise ValueError("Malformed model-store shard index")
        shard_names.append(shard["path"])
        seen.add(shard["path"])
        ordinal += shard["count"]
    if "shard_archive" in manifest and (manifest["shard_archive"] != SHARD_ARCHIVE
            or SHARD_ARCHIVE not in manifest["files"] or SHARD_ARCHIVE in seen
            or any("/" in name or not name.endswith((".jsonl.gz", ".jsonl.zst")) for name in seen)):
        raise ValueError("Malformed model-store shard archive")
    partial_members = seen | {"partial.sqlite", "bodies.sqlite"}
    if (ordinal != manifest["counts"]["models"] or manifest["scopes"]["models"] != ["bodies.sqlite", *shard_names]
            or manifest["scopes"]["accepted"] != ["accepted.sqlite"]
            or manifest["scopes"]["revision"] != ["revision.sqlite"]
            or not manifest["scopes"]["partial"] or manifest["scopes"]["partial"][0] != "partial.sqlite"
            or not partial_members.issuperset(manifest["scopes"]["partial"])):
        raise ValueError("Malformed model-store scope dependencies")


def _manifest(store):
    manifest, sha = _snapshot(store / "manifest.json")
    _validate_manifest(manifest)
    return manifest, sha


def _receipt(root):
    path = root / "receipt.json"
    if not path.is_file() or path.is_symlink():
        raise ValueError("Model-store producer receipt is required")
    receipt, sha = _snapshot(path)
    if not isinstance(receipt, dict) or not isinstance(receipt.get("key"), dict) or not isinstance(receipt.get("files"), dict):
        raise ValueError("Malformed model-store producer receipt")
    for member, digest in receipt["files"].items():
        _safe_member(member)
        if not isinstance(digest, str) or not _SHA.fullmatch(digest):
            raise ValueError("Malformed producer receipt digest")
    return receipt, sha


def frozen_model_store_key(directory, *, kind="models"):
    """Cheap receipt-bound key; hash selected contents at verification/iteration."""
    if kind not in KINDS:
        raise ValueError("Unknown model-store kind")
    root, store = _layout(directory)
    receipt, receipt_sha = _receipt(root)
    if (store / "manifest.json").is_file():
        manifest, manifest_sha = _manifest(store)
        prefix = store.relative_to(root).as_posix()
        files = {f"{prefix}/manifest.json": manifest_sha}
        files.update({f"{prefix}/{p}": digest for p, digest in _physical_files(manifest, manifest["scopes"][kind]).items()})
        if any(receipt["files"].get(p) != sha for p, sha in files.items()):
            raise ValueError("Model-store manifest/members are not bound to producer receipt")
        return {"schema": 1, "format": FORMAT, "kind": kind, "manifest_sha256": manifest_sha,
                "producer_receipt_sha256": receipt_sha, "files": files, "absent": []}
    member = {"models": "models.json", "accepted": "models.json", "partial": "partial_models.json",
              "revision": "revision_candidates.json"}[kind]
    files, absent = {}, []
    if member in receipt["files"]:
        files[member] = receipt["files"][member]
    elif kind in {"partial", "revision"} and not (root / member).exists() and not (root / member).is_symlink():
        absent.append(member)
    else:
        raise ValueError("Legacy model file is not bound to producer receipt")
    return {"schema": 1, "format": "legacy_json_array", "kind": kind, "manifest_sha256": None,
            "producer_receipt_sha256": receipt_sha, "files": files,
            "absent": ["model_store/manifest.json", *absent]}


def _check_key(directory, key, kind=None):
    if (not isinstance(key, dict) or type(key.get("schema")) is not int
            or key.get("schema") != 1 or key.get("kind") not in KINDS
            or (kind is not None and key["kind"] != kind)):
        raise ValueError("Malformed frozen model-store key")
    if frozen_model_store_key(directory, kind=key["kind"]) != key:
        raise ValueError("Model-store publication generation changed")


@contextmanager
def verified_legacy_shards(directory, files):
    """Verify selected archived receipt members and fence their ZIP through the caller's read."""
    root, store = _layout(directory)
    if not os.path.lexists(store / LEGACY_SHARD_ARCHIVE):
        yield {}
        return
    manifest, manifest_sha = _manifest(store)
    archive = _legacy_archive(store, manifest)
    members = _legacy_members(root, store, manifest, files) if archive else {}
    if not members:
        yield {}
        return
    receipt, receipt_sha = _receipt(root)
    manifest_member = f"{store.relative_to(root).as_posix()}/manifest.json"
    if (receipt["files"].get(manifest_member) != manifest_sha
            or any(files[member] != manifest["files"][name]
                   or files[member] != receipt["files"].get(member) for member, name in members.items())):
        raise ValueError("Archived model-store shards are not bound to producer receipt")
    identity = _stat(archive)
    with _open_shards(store, manifest, legacy_archive=archive) as shards:
        for member, name in members.items():
            with (shards / name).open("rb") as source:
                if hashlib.file_digest(source, "sha256").hexdigest() != files[member]:
                    raise ValueError(f"Model-store checksum changed: {member}")
    yield members
    if (_stat(_member(store, archive.name)) != identity or _receipt(root)[1] != receipt_sha
            or _manifest(store)[1] != manifest_sha):
        raise ValueError("Archived model-store generation changed")


def verify_model_store_key(directory, key):
    """Return True after hashing every consumed member; reject changed generations."""
    _check_key(directory, key)
    root, _ = _layout(directory)
    with verified_legacy_shards(directory, key["files"]) as archived:
        for member, expected in key["files"].items():
            if member not in archived and _digest(_member(root, member)) != expected:
                raise ValueError(f"Model-store checksum changed: {member}")
    _check_key(directory, key)
    return True


def _readonly(path):
    return sqlite3.connect(Path(path).as_uri() + "?mode=ro&immutable=1", uri=True)


@contextmanager
def _open_body_database(path, expected=None, *, verify_source=False):
    """Use a private, byte-verified SQLite copy for random reads on shared storage."""
    with ExitStack() as resources:
        readable = path
        if expected is not None:
            source = _stat(path)
            scratch = Path(tempfile.gettempdir())
            if scratch.stat().st_dev != source[0] and shutil.disk_usage(scratch).free >= source[2]:
                try:
                    directory = resources.enter_context(tempfile.TemporaryDirectory(
                        prefix="gg-model-bodies-", dir=scratch))
                    copied = Path(directory) / path.name
                    shutil.copyfile(path, copied)
                except OSError as error:
                    if error.errno not in {errno.ENOSPC, errno.EDQUOT}:
                        raise
                    resources.close()
                else:
                    if _digest(copied) != expected or _stat(path) != source:
                        raise ValueError("Model-store body database changed during scratch copy")
                    readable = copied
            if readable == path and verify_source and _digest(path) != expected:
                raise ValueError(f"Model-store checksum changed: {path.name}")
        yield resources.enter_context(closing(_readonly(readable)))


class _Bodies:
    def __init__(self, db, codec):
        self.db = db
        self.codec = codec
        self.cache = OrderedDict()
        self.bytes = 0
        self._compressor = None
        self._compression_level = None

    def compress(self, body, level):
        if self.codec == "gzip":
            return _compress(body, self.codec, level)
        if self._compressor is None or level != self._compression_level:
            import zstandard

            self._compressor = zstandard.ZstdCompressor(level=level, write_checksum=True)
            self._compression_level = level
        return self._compressor.compress(body)

    def read(self, sha):
        if sha in self.cache:
            self.cache.move_to_end(sha)
            return self.cache[sha]
        row = self.db.execute("SELECT data FROM bodies WHERE sha=?", (sha,)).fetchone()
        if row is None:
            raise ValueError("Missing model-store body")
        body = _decompress(row[0], self.codec)
        if len(body) > MAX_RECORD_BYTES or hashlib.sha256(body).hexdigest() != sha:
            raise ValueError("Malformed model-store body")
        self.remember(sha, body)
        return body

    def remember(self, sha, body):
        if len(body) <= 8 * 1024 * 1024:
            self.cache[sha] = body
            self.bytes += len(body)
            while len(self.cache) > 2048 or self.bytes > 16 * 1024 * 1024:
                _, old = self.cache.popitem(last=False)
                self.bytes -= len(old)


def _copy_body(value):
    """Copy mutable JSON containers while sharing immutable decoded DNA strings."""
    if type(value) not in (dict, list):
        return value
    result = value.copy()
    pending = [result]
    while pending:
        container = pending.pop()
        entries = container.items() if type(container) is dict else enumerate(container)
        for key, item in entries:
            if type(item) in (dict, list):
                child = item.copy()
                container[key] = child
                pending.append(child)
    return result


def _body_size(value):
    size, pending = 0, [value]
    while pending:
        item = pending.pop()
        size += sys.getsizeof(item)
        if type(item) is dict:
            pending.extend(item.keys())
            pending.extend(item.values())
        elif type(item) is list:
            pending.extend(item)
    return size


class _DecodedBodies(_Bodies):
    """Context-local decoded reuse, admitted only after a repeated body read.

    Unique bodies use the original one-pass decoder. Repeated bodies retain at
    most 16 MiB of conservatively counted Python data, in addition to the existing
    raw-byte cache. Every returned mutable container remains independent.
    """
    max_decoded_bytes = 16 * 1024 * 1024
    max_decoded_entries = 2048

    def __init__(self, db, codec):
        super().__init__(db, codec)
        self.decoded = OrderedDict()
        self.decoded_bytes = 0

    def unpack(self, envelope, *, context_owned=False):
        sha = envelope["body"]
        if sha in self.decoded:
            body, _ = self.decoded[sha]
            self.decoded.move_to_end(sha)
            body = _copy_body(body)
        else:
            repeated = sha in self.cache
            raw = self.read(sha)
            if not repeated:
                return _unpack(envelope, raw, _context_owned=context_owned)
            body = json.loads(raw)
            weight = _body_size(body) + sys.getsizeof(sha) + 256
            if self.max_decoded_entries and weight <= self.max_decoded_bytes:
                while self.decoded and (len(self.decoded) >= self.max_decoded_entries
                        or self.decoded_bytes + weight > self.max_decoded_bytes):
                    _, (_, removed) = self.decoded.popitem(last=False)
                    self.decoded_bytes -= removed
                self.decoded[sha] = body, weight
                self.decoded_bytes += weight
                body = _copy_body(body)
        return _unpack(envelope, body, _context_owned=context_owned, _body_decoded=True)


class _HashReader:
    def __init__(self, handle):
        self.handle = handle
        self.hash = hashlib.sha256()

    def read(self, size=-1):
        value = self.handle.read(size)
        self.hash.update(value)
        return value

    def readinto(self, buffer):
        value = self.read(len(buffer))
        buffer[:len(value)] = value
        return len(value)

    def close(self):
        self.handle.close()


def _record_lines(path, codec, expected=None):
    with path.open("rb") as raw:
        reader = raw if expected is None else _HashReader(raw)
        if codec == "gzip":
            handle = gzip.GzipFile(fileobj=reader, mode="rb")
        else:
            import zstandard
            handle = io.BufferedReader(zstandard.ZstdDecompressor().stream_reader(reader))
        with handle:
            while line := handle.readline(MAX_RECORD_BYTES + 1):
                if len(line) > MAX_RECORD_BYTES or not line.endswith(b"\n"):
                    raise ValueError("Malformed or oversized model-store JSONL record")
                yield line
        if expected is not None and reader.hash.hexdigest() != expected:
            raise ValueError("Model-store shard checksum changed")


def _finite_float(token):
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("Nonfinite number in model-store record")
    return value


_ENVELOPE_DECODER = json.JSONDecoder(parse_float=_finite_float, parse_constant=_finite_float)


def _decode_line(line):
    try:
        text = line.decode(json.detect_encoding(line))
        envelope = _ENVELOPE_DECODER.decode(text)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError("Malformed model-store JSONL record") from error
    # Literal text has already passed Unicode decoding. Escapes can introduce a
    # lone surrogate; validate those uncommon records before handing off ownership.
    if "\\u" in text:
        _json(envelope)
    return envelope


def _lines(path, codec, expected=None):
    for line in _record_lines(path, codec, expected):
        yield _decode_line(line)


def _selection_context(envelope):
    if (not isinstance(envelope, dict) or set(envelope) - {"body", "context", "order", "raw_order", "ordinal"}
            or not _SHA.fullmatch(str(envelope.get("body", "")))
            or not isinstance(envelope.get("context"), dict)):
        raise ValueError("Malformed model-store envelope")
    return envelope["context"]


def _filter_shard(member, codec, expected, first, count, predicate, destination):
    seen = 0
    with destination.open("xb") as output:
        for line in _record_lines(_worker_shards / member, codec, expected):
            envelope = _decode_line(line)
            context = _selection_context(envelope)
            if envelope.get("ordinal") != first + seen:
                raise ValueError("Model-store candidate order changed")
            if predicate(context):
                output.write(line)
            seen += 1
    if seen != count:
        raise ValueError("Model-store shard count changed")


def _selected_shard_rows(store, manifest, verify_shards, predicate, workers, *, legacy_archive=None):
    """Verify each complete shard and consume its selected lines in source order."""
    codec = manifest["codec"]
    archive = manifest.get("shard_archive") or (legacy_archive.name if legacy_archive else None)
    pending = deque()
    with tempfile.TemporaryDirectory(prefix="gg-model-selection-") as directory, \
            supervised_pool(max_workers=workers,
                                initializer=_initialize_worker_shards,
                                initargs=(store, archive)) as pool:
        def consume():
            path, future = pending.popleft()
            future.result()
            with path.open("rb") as handle:
                while line := handle.readline(MAX_RECORD_BYTES + 1):
                    if len(line) > MAX_RECORD_BYTES or not line.endswith(b"\n"):
                        raise ValueError("Malformed model-store selection scratch record")
                    yield _decode_line(line)
            path.unlink()

        for index, shard in enumerate(manifest["shards"]):
            member = shard["path"]
            expected = manifest["files"][member] if verify_shards else None
            output = Path(directory) / str(index)
            pending.append((output, pool.submit(_filter_shard, member, codec, expected,
                                                shard["first"], shard["count"], predicate, output)))
            if len(pending) >= workers * 2:
                yield from consume()
        while pending:
            yield from consume()


def _stat(path):
    st = path.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def _iter(directory, kind, *, statuses=None, verify=True, frozen_key=None, verification=None, model_ids=None,
          context_filter=None, with_ordinals=False, scan_workers=1):
    if model_ids is not None:
        if isinstance(model_ids, (str, bytes)):
            raise ValueError("Model IDs must be a collection of strings")
        model_ids = frozenset(model_ids)
        if any(not isinstance(value, str) for value in model_ids):
            raise ValueError("Model IDs must be a collection of strings")
    root, store = _layout(directory)
    key = frozen_key or (frozen_model_store_key(directory, kind=kind) if verify or verification is not None else None)
    if frozen_key:
        _check_key(directory, key, kind)
    manifest = _manifest(store)[0] if (store / "manifest.json").is_file() else None
    legacy_archive = _legacy_archive(store, manifest) if manifest and kind in {"models", "partial"} else None
    files = key["files"] if key is not None else {}
    archived = _legacy_members(root, store, manifest, files) if legacy_archive else {}
    archive_identity = _stat(legacy_archive) if key is not None and legacy_archive else None
    paths = {p: _member(root, p) for p in files if p not in archived}
    stats = {p: _stat(path) for p, path in paths.items()} if verification is None else {}
    if verification is not None:
        expected = {str(path): key["files"][member] for member, path in paths.items()}
        expected[str(root / "receipt.json")] = key["producer_receipt_sha256"]
        if verification.read(expected) != expected:
            raise ValueError("Model-store checksum changed within verification boundary")
    if manifest is None:
        # Lazy import avoids a cycle with prediction-cache's new-store reader.
        try:
            from rescue_prediction_cache import stream_json_array
        except ImportError:
            from .rescue_prediction_cache import stream_json_array
        member = {"models": "models.json", "accepted": "models.json", "partial": "partial_models.json",
                  "revision": "revision_candidates.json"}[kind]
        if (root / member).is_file():
            hasher = hashlib.sha256() if verification is None else None
            for ordinal, record in enumerate(stream_json_array(root / member, hasher=hasher)):
                if not isinstance(record, dict):
                    raise ValueError("Legacy model record is not an object")
                if ((kind != "accepted" or record.get("status") == "accepted")
                        and (statuses is None or record.get("status") in statuses)
                        and (model_ids is None or record.get("model_id") in model_ids)
                        and (context_filter is None or context_filter(_split_fields(record)[1]))):
                    yield (ordinal, record) if with_ordinals else record
            if key is not None and hasher is not None and hasher.hexdigest() != key["files"][member]:
                raise ValueError("Legacy model checksum changed")
    else:
        prefix = store.relative_to(root).as_posix()
        revision_member = f"{prefix}/revision.sqlite" if kind == "revision" else None
        archive_member = f"{prefix}/{manifest['shard_archive']}" if "shard_archive" in manifest else None
        if key is not None and verification is None:
            for member, path in paths.items():
                if (member not in (revision_member, archive_member) and not member.endswith((".jsonl.gz", ".jsonl.zst"))
                        and _digest(path) != key["files"][member]):
                    raise ValueError(f"Model-store checksum changed: {member}")
        if kind in {"accepted", "revision"}:
            path = store / f"{kind}.sqlite"
            if revision_member is not None and key is not None:
                # The overlay's body lookups are random even though its
                # envelopes are consumed in ordinal order. Verify the local
                # copy, or the source when no separate scratch is available.
                database = _open_body_database(path, key["files"][revision_member],
                                               verify_source=verification is None)
            else:
                database = closing(_readonly(path))
            with database as db:
                bodies = _DecodedBodies(db, manifest["body_codec"])
                count = 0
                for ordinal, blob in db.execute("SELECT ordinal,envelope FROM entries ORDER BY ordinal"):
                    envelope = _decode_line(_decompress(blob, manifest["codec"]))
                    if envelope.get("ordinal") != ordinal:
                        raise ValueError("Model-store overlay order changed")
                    record = bodies.unpack(envelope, context_owned=True)
                    if kind == "accepted" and record.get("status") != "accepted":
                        raise ValueError("Non-primary record in accepted overlay")
                    count += 1
                    if statuses is None or record.get("status") in statuses:
                        yield (ordinal, record) if with_ordinals else record
                if count != manifest["counts"][kind]:
                    raise ValueError("Model-store overlay count changed")
        elif kind == "partial":
            shard_reader = (_open_shards(store, manifest, legacy_archive=legacy_archive)
                            if manifest["counts"]["partial"] else nullcontext(store))
            with shard_reader as shards:
                yield from _partials(store, manifest, key, shards)
        elif (scan_workers > 1 and context_filter is not None and model_ids is None and key is not None
              and len(manifest["shards"]) >= scan_workers * 2):
            with _open_shards(store, manifest, legacy_archive=legacy_archive), \
                    _open_body_database(store / "bodies.sqlite", key["files"][f"{prefix}/bodies.sqlite"]) as db:
                bodies = _DecodedBodies(db, manifest["body_codec"])
                for envelope in _selected_shard_rows(store, manifest, verification is None or bool(legacy_archive),
                                                     context_filter, scan_workers, legacy_archive=legacy_archive):
                    record = bodies.unpack(envelope, context_owned=True)
                    if statuses is None or record.get("status") in statuses:
                        yield (envelope["ordinal"], record) if with_ordinals else record
        else:
            stage_bodies = context_filter is not None or verification is not None
            checksum = key["files"][f"{prefix}/bodies.sqlite"] if key is not None and stage_bodies else None
            with _open_shards(store, manifest, legacy_archive=legacy_archive) as shards, \
                    _open_body_database(store / "bodies.sqlite", checksum) as db:
                bodies, ordinal = _DecodedBodies(db, manifest["body_codec"]), 0
                for shard in manifest["shards"]:
                    count = 0
                    name = shard["path"]
                    path = _member(store, name) if shards is store else shards / name
                    expected = (manifest["files"][name]
                                if key is not None and (verification is None or legacy_archive) else None)
                    if shard["first"] != ordinal:
                        raise ValueError("Model-store shard order changed")
                    for envelope in _lines(path, manifest["codec"], expected):
                        if envelope.get("ordinal") != ordinal:
                            raise ValueError("Model-store candidate order changed")
                        ordinal += 1
                        count += 1
                        if model_ids is not None or context_filter is not None:
                            # Selection consumes and hashes every shard and the
                            # complete body DB. Only selected body payloads need
                            # decompression/reassembly; the full reader remains
                            # available for validating every record's layout.
                            context = _selection_context(envelope)
                            if model_ids is not None and context.get("model_id") not in model_ids:
                                continue
                            if context_filter is not None and not context_filter(context):
                                continue
                        record = bodies.unpack(envelope, context_owned=True)
                        if statuses is None or record.get("status") in statuses:
                            yield (envelope["ordinal"], record) if with_ordinals else record
                    if count != shard["count"]:
                        raise ValueError("Model-store shard count changed")
                if ordinal != manifest["counts"]["models"]:
                    raise ValueError("Model-store candidate count changed")
    if key is not None:
        _check_key(directory, key, kind)
        if (any(_stat(paths[member]) != identity for member, identity in stats.items())
                or (archive_identity is not None and _stat(_member(store, legacy_archive.name)) != archive_identity)):
            raise ValueError("Model-store member changed during consumption")
    if verification is not None:
        verification.check()


def _partials(store, manifest, key, shards):
    refs = _readonly(store / "partial.sqlite")
    body_db = None
    try:
        count = refs.execute("SELECT COUNT(*) FROM refs").fetchone()[0]
        if count != manifest["counts"]["partial"]:
            raise ValueError("Model-store partial count changed")
        if not count:
            return
        body_db = _readonly(store / "bodies.sqlite")
        bodies = _DecodedBodies(body_db, manifest["body_codec"])
        if manifest.get("partial_ordered") is True:
            position = 0
            for found_position, envelope, context_owned in _partial_entries(store, manifest, key, refs, shards):
                if found_position != position:
                    raise ValueError("Model-store partial order changed")
                position += 1
                yield bodies.unpack(envelope, context_owned=context_owned)
            if position != count:
                raise ValueError("Missing model-store partial reference")
            return
        # Explicit partial input may reorder or repeat models. Spool only compact
        # envelopes, on temporary disk, to recover exact partial order boundedly.
        with tempfile.TemporaryDirectory(prefix="gg-model-partial-") as tmp:
            spool = sqlite3.connect(Path(tmp) / "partial.sqlite")
            try:
                spool.execute("CREATE TABLE entries (position INTEGER PRIMARY KEY,envelope BLOB)")
                for position, envelope, _ in _partial_entries(store, manifest, key, refs, shards):
                    spool.execute("INSERT INTO entries VALUES (?,?)", (position, _json(envelope)))
                if spool.execute("SELECT COUNT(*) FROM entries").fetchone()[0] != count:
                    raise ValueError("Missing model-store partial reference")
                for (_, blob) in spool.execute("SELECT position,envelope FROM entries ORDER BY position"):
                    envelope = json.loads(blob)
                    yield bodies.unpack(envelope, context_owned=True)
            finally:
                spool.close()
    finally:
        refs.close()
        if body_db is not None:
            body_db.close()


def _partial_entries(store, manifest, key, refs, shards):
    for (shard_index,) in refs.execute("SELECT DISTINCT shard FROM refs ORDER BY shard"):
        if type(shard_index) is not int or not 0 <= shard_index < len(manifest["shards"]):
            raise ValueError("Malformed model-store partial shard reference")
        shard = manifest["shards"][shard_index]["path"]
        path = _member(store, shard) if shards is store else shards / shard
        expected = manifest["files"][shard] if key is not None else None
        if key is not None and shard not in manifest["scopes"]["partial"]:
            raise ValueError("Model-store partial shard is not in the producer scope")
        references = refs.execute(
            "SELECT line,position,ordinal FROM refs WHERE shard=? ORDER BY line,position", (shard_index,))
        reference = next(references, None)
        count = 0
        for line, envelope in enumerate(_lines(path, manifest["codec"], expected)):
            count += 1
            if (not isinstance(envelope, dict) or type(envelope.get("ordinal")) is not int
                    or envelope["ordinal"] != manifest["shards"][shard_index]["first"] + line):
                raise ValueError("Model-store partial shard order changed")
            if reference is not None and (type(reference[0]) is not int or reference[0] < line):
                raise ValueError("Malformed model-store partial line reference")
            while reference is not None and reference[0] == line:
                _, position, ordinal = reference
                if (type(position) is not int or position < 0 or type(ordinal) is not int
                        or envelope["ordinal"] != ordinal):
                    raise ValueError("Model-store partial reference changed")
                reference = next(references, None)
                # Earlier references to the same envelope must leave it intact.
                yield position, envelope, reference is None or reference[0] != line
        if count != manifest["shards"][shard_index]["count"]:
            raise ValueError("Model-store partial shard count changed")
        if reference is not None:
            raise ValueError("Missing model-store partial line reference")


def iter_models(directory, *, statuses=None, verify=True, frozen_key=None, model_ids=None, verification=None):
    """Read ordered candidates, optionally materializing only given model IDs.

    ID selection preserves repeated matches and still consumes/checksums every
    source shard and the complete body database. A caller can share its live
    verification batch when it has already hashed those members. This also
    enables a verified scratch copy for body lookups. Exhaust the iterator
    to finish the generation fence. Unselected bodies are not decoded
    or layout-validated; use the default full reader for a complete layout audit.
    """
    return _iter(directory, "models", statuses=statuses, verify=verify, frozen_key=frozen_key,
                 model_ids=model_ids, verification=verification)


def iter_model_items(directory, *, context_filter=None, frozen_key=None, verification=None, scan_workers=1):
    """Yield original ordinals and selected models after full stream verification.

    The predicate reads candidate context only and must not mutate it. Unselected
    DNA bodies need not be restored, but every raw shard and body database is
    freshly hashed. Exhaust before consuming decisions or publishing a result.
    Parallel scans require a picklable predicate without side effects and use
    bounded batches of private scratch files for selected rows. A selective
    scan uses a checksum-verified body database copy when the temporary
    directory is on a separate filesystem with sufficient space.
    """
    if type(scan_workers) is not int or scan_workers < 1:
        raise ValueError("Model-store scan workers must be a positive integer")
    return _iter(directory, "models", context_filter=context_filter,
                 frozen_key=frozen_key, verification=verification, with_ordinals=True, scan_workers=scan_workers)


def iter_accepted_models(directory, *, verify=True, frozen_key=None, verification=None):
    """Read accepted paths, optionally sharing one live fresh verification batch.

    The batch hashes each consumed physical file in full, then fences those
    identities throughout consumption. It cannot reuse a persisted digest or
    exempt an unread member from verification. Exhaust the iterator as usual.
    """
    return _iter(directory, "accepted", verify=verify, frozen_key=frozen_key, verification=verification)


def iter_partial_models(directory, *, verify=True, frozen_key=None):
    return _iter(directory, "partial", verify=verify, frozen_key=frozen_key)


def iter_revision_models(directory, *, verify=True, frozen_key=None):
    return _iter(directory, "revision", verify=verify, frozen_key=frozen_key)


def export_legacy_models(source, destination, *, kind="models", verify=True, frozen_key=None, directory=False):
    """Atomically export an exact ordered legacy array without loading it all."""
    if directory:
        return _export_directory(source, destination, verify=verify)
    if kind not in KINDS:
        raise ValueError("Unknown model-store kind")
    destination = Path(destination)
    root, store = _layout(source)
    if destination.resolve().is_relative_to(store):
        raise ValueError("Legacy export cannot overwrite the immutable model store")
    if destination.resolve() == root / "receipt.json":
        raise ValueError("Legacy export cannot overwrite the producer receipt")
    key = frozen_key or (frozen_model_store_key(source, kind=kind) if verify else None)
    if key is not None and destination.resolve() in {_member(root, p).resolve() for p in key["files"]}:
        raise ValueError("Legacy export cannot overwrite consumed source members")
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=f".{destination.name}-", dir=destination.parent)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(b"[")
            first = True
            for record in _iter(source, kind, verify=verify, frozen_key=key):
                if not first:
                    handle.write(b",")
                handle.write(_json(record))
                first = False
            handle.write(b"]\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, destination)
        _sync_directory(destination.parent)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def _export_directory(source, destination, *, verify):
    destination = Path(destination)
    root, publication = _layout(source)
    if destination.resolve() == root or destination.resolve().is_relative_to(publication):
        raise ValueError("Legacy export cannot overwrite source publication")
    if destination.exists() or destination.is_symlink():
        raise ValueError("Legacy export destination already exists")
    destination.parent.mkdir(parents=True, exist_ok=True)
    keys = {kind: frozen_model_store_key(source, kind=kind) for kind in ("models", "partial", "revision")}
    tmp = Path(tempfile.mkdtemp(prefix=".model-export-", dir=destination.parent))
    try:
        names = {"models": "models.json", "partial": "partial_models.json", "revision": "revision_candidates.json"}
        for kind, name in names.items():
            export_legacy_models(source, tmp / name, kind=kind, verify=verify, frozen_key=keys[kind])
        # Source checksums and metadata are fenced after the last exported row.
        for key in keys.values():
            verify_model_store_key(source, key)
        export_receipt = {"schema": 1, "format": "gg_rescue_legacy_export_v1", "source": str(root),
                          "source_keys": keys, "files": {name: _digest(tmp / name) for name in names.values()}}
        (tmp / "export_receipt.json").write_bytes(_json(export_receipt) + b"\n")
        with (tmp / "export_receipt.json").open("rb") as handle:
            os.fsync(handle.fileno())
        os.rename(tmp, destination)
        _sync_directory(destination.parent)
        return export_receipt
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
