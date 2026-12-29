"""Typed, content-bound row retrieval for repeatedly queried species tables."""

import hashlib
import inspect
import json
import os
import sqlite3
import tempfile
import zlib
from contextlib import closing
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from input_generation_array_state import FreshDigestBatch, atomic_json
    from shared_namespace_lock import namespace_lock
except ImportError:  # package imports
    from .input_generation_array_state import FreshDigestBatch, atomic_json
    from .shared_namespace_lock import namespace_lock


def _payload(row):
    text = json.dumps(row, ensure_ascii=False)
    # Wide numeric tables otherwise duplicate large decimal strings in the
    # index. Independent row compression retains indexed access and cheap
    # fresh content verification; narrow records avoid compression overhead.
    return zlib.compress(text.encode('utf-8'), level=1) if len(text) >= 1024 else text


def _build(database, frame):
    with closing(sqlite3.connect(database)) as connection, connection:
        connection.execute('CREATE TABLE rows (ordinal INTEGER PRIMARY KEY, gene_id TEXT, index_value TEXT, payload TEXT)')
        connection.executemany('INSERT INTO rows VALUES (?, ?, ?, ?)',
            ((i, str(row[1]), json.dumps(row[0]), _payload(row[1:]))
             for i, row in enumerate(frame.itertuples(index=True, name=None))))
        connection.execute('CREATE INDEX gene_ids ON rows(gene_id)')
        connection.execute('CREATE TABLE metadata (payload TEXT)')
        connection.execute('INSERT INTO metadata VALUES (?)', (json.dumps({
            'columns': list(frame.columns), 'dtypes': [str(t) for t in frame.dtypes],
            'index_name': frame.index.name, 'index_dtype': str(frame.index.dtype),
        }),))


def _frame_from_rows(rows, columns, dtypes):
    # Leave mixed traits and repeated labels to pandas' full-table inference.
    if (len(columns) < 2 or len(dtypes) != len(columns)
            or dtypes[0] not in ('object', 'str', 'string')
            or any(dtype != 'float64' for dtype in dtypes[1:])
            or not all(isinstance(column, str) for column in columns)
            or len(set(columns)) != len(columns)):
        return pd.DataFrame(rows, columns=columns)

    # DataFrame materializes a row iterator. Stream one fixed-width subarray
    # per hit instead, without assuming how many rows match each requested ID.
    ids = []

    def numeric_rows():
        for row in rows:
            ids.append(row[0])
            yield row[1:]

    values = np.fromiter(numeric_rows(), dtype=(np.float64, (len(columns) - 1,)))
    frame = pd.DataFrame(values, columns=columns[1:], copy=False)
    frame.insert(0, columns[0], ids)
    return frame


def read_subset(path, identifiers, loader, cache_dir=None, *, source_proof=None):
    """Preserve parser types, duplicate rows and original row order/index.

    Without a cache this retains the direct parser path. Each cached read freshly
    hashes the source and the published index, fencing changes through retrieval.
    Cache publication uses the workflow's lock and atomic receipt primitives.
    """
    path = Path(path)
    if not cache_dir:
        if source_proof is not None:
            source_proof.read([path])
        frame = loader(path)
        if source_proof is not None:
            source_proof.check()
        return frame.loc[frame.iloc[:, 0].astype(str).isin(identifiers)].copy()
    root = Path(cache_dir).expanduser().resolve()
    source = source_proof if source_proof is not None else FreshDigestBatch()
    digest = source.read([path])[str(path)]
    if root == path.resolve() or root in path.resolve().parents:
        raise ValueError('Trait index cache must not contain the source')
    key = {'schema': 1, 'source_sha256': digest, 'source_path': str(path.absolute()),
           'pandas': pd.__version__,
           'infer_string': pd.options.future.infer_string, 'string_storage': pd.options.mode.string_storage,
           'reader': hashlib.sha256(inspect.getsource(loader).encode()).hexdigest(),
           'line_comment_reader': hashlib.sha256(Path(__file__).with_name('line_comment_stream.py').read_bytes()).hexdigest(),
           'indexer': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    token = hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()
    root.mkdir(parents=True, exist_ok=True)
    database, receipt = root / (token + '.sqlite3'), root / (token + '.json')
    with namespace_lock(root / '.locks' / (token + '.lock'), exclusive=True):
        source.check()
        index_proof = FreshDigestBatch()
        try:
            saved = json.loads(receipt.read_text())
            valid = saved['key'] == key and index_proof.read([database])[str(database)] == saved['sha256']
        except (OSError, ValueError, KeyError, TypeError):
            valid = False
        if not valid:
            # The database is a single atomic publication. A crash between it
            # and the receipt leaves a mismatch that the next reader rebuilds.
            with tempfile.TemporaryDirectory(prefix='.trait-index-', dir=root) as temporary:
                staged = Path(temporary) / 'rows.sqlite3'
                _build(staged, loader(path))
                proof = FreshDigestBatch()
                output_hash = proof.read([staged])[str(staged)]
                source.check()
                proof.check()
                os.replace(staged, database)
                atomic_json(receipt, {'key': key, 'sha256': output_hash})
            index_proof = FreshDigestBatch()
            if index_proof.read([database])[str(database)] != output_hash:
                raise OSError('Trait index changed during publication')
        with closing(sqlite3.connect(database.as_uri() + '?mode=ro', uri=True)) as connection:
            metadata = json.loads(connection.execute('SELECT payload FROM metadata').fetchone()[0])
            # Avoid SQLite's parameter limit; retain each duplicate source row.
            connection.execute('CREATE TEMP TABLE wanted (gene_id TEXT PRIMARY KEY)')
            connection.executemany('INSERT OR IGNORE INTO wanted VALUES (?)', ((str(g),) for g in identifiers))
            # Match requested IDs in the covering index first. Order only the
            # integer keys, so SQLite need not sort or spill whole row payloads.
            rows = connection.execute(
                'SELECT rows.index_value, rows.payload FROM rows WHERE rows.ordinal IN ('
                'SELECT hits.ordinal FROM wanted CROSS JOIN rows AS hits INDEXED BY gene_ids '
                'ON hits.gene_id = wanted.gene_id) ORDER BY rows.ordinal'
            )
            index_values = []

            def decoded_rows():
                for index_value, payload in rows:
                    index_values.append(json.loads(index_value))
                    yield json.loads(zlib.decompress(payload) if isinstance(payload, bytes) else payload)

            dtypes = metadata['dtypes']
            frame = _frame_from_rows(decoded_rows(), metadata['columns'], dtypes)
            frame.index = pd.Index(index_values, dtype=metadata['index_dtype'], name=metadata['index_name'])
        unique = frame.columns.is_unique
        if unique and not index_values and all(isinstance(dtype, str) for dtype in dtypes):
            # Empty columns start as object. Convert just once per dtype name.
            empty = pd.Series(dtype=object)
            arrays = {}
            data = {}
            for column, dtype in zip(frame.columns, dtypes, strict=True):
                if dtype not in arrays:
                    arrays[dtype] = empty.astype(dtype).array
                data[column] = arrays[dtype]
            frame = pd.DataFrame(data, index=frame.index, columns=frame.columns)
        else:
            # With repeated labels an earlier assignment can change later columns.
            for column, inferred, dtype in zip(frame.columns, frame.dtypes, dtypes, strict=True):
                if not unique or str(inferred) != dtype:
                    frame[column] = frame[column].astype(dtype)
        # The reconstructed frame is already private to this read.
        matched = frame.iloc[:, 0].astype(str).isin(identifiers)
        if not matched.all():
            frame = frame.loc[matched].copy()
        source.check()
        index_proof.check()
    return frame
