"""Opt-in nucleotide screen of CDS against a local, curated rRNA reference."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from itertools import compress
from pathlib import Path

COLUMNS = ('query_id', 'reference_id', 'strand', 'query_length', 'qstart', 'qend',
           'sstart', 'send', 'length', 'identical', 'identity_pct', 'coverage_pct',
           'evalue', 'bitscore', 'reason')
HOLD = 'rrna_like_cds'
BATCH_BP = 8_000_000
BATCH_RECORDS = 16_384
_DNA = b'ACGTURYSWKMBDHVNacgturyswkmbdhvn'
POLICY = dict(program='megablast', word_size=17, dust='no', strand='both', evalue=1e-15,
              min_length=90, min_identity=90, min_coverage=90)


def checksum(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for part in iter(lambda: stream.read(1 << 20), b''):
            h.update(part)
    return h.hexdigest()


def records(path):
    with Path(path).open('rb') as f:
        compressed = f.read(2) == b'\x1f\x8b'
    title, parts = None, []
    with (gzip.open if compressed else open)(path, 'rt', encoding='utf-8') as f:
        for line in f:
            if line.startswith('>'):
                if title is not None:
                    yield title, ''.join(parts)
                title, parts = line[1:].rstrip('\r\n'), []
            elif line.strip():
                if title is None:
                    raise ValueError('Sequence before first FASTA header')
                parts.append(''.join(line.split()))
    if title is None:
        raise ValueError('Empty FASTA file')
    yield title, ''.join(parts)


def batches(entries):
    identifiers = set()
    chunk, bases = [], 0
    for title, dna in entries:
        if not title or title[0].isspace():
            raise ValueError('Missing FASTA ID')
        key = title.split()[0]
        if key in identifiers or not key.isprintable():
            raise ValueError('Duplicate or invalid FASTA ID: ' + repr(key))
        identifiers.add(key)
        if not dna or not dna.isascii() or dna.encode('ascii').translate(None, _DNA):
            raise ValueError('Invalid nucleotide FASTA for ' + key)
        chunk.append((key, title, dna))
        bases += len(dna)
        if bases >= BATCH_BP or len(chunk) >= BATCH_RECORDS:
            yield chunk
            chunk, bases = [], 0
    if chunk:
        yield chunk


def reference(path):
    """Freeze the reference bytes and the implementation, never a command from a plan."""
    path = Path(path).resolve(strict=True)
    if not path.is_file():
        raise ValueError('Expected a local rRNA FASTA')
    for _ in batches(records(path)):
        pass
    return dict(file=str(path), digest=checksum(path), scanner=checksum(__file__),
                policy=POLICY.copy(), blastn=checksum(executable()))


def executable():
    path = shutil.which('blastn')
    if not path:
        raise ValueError('rRNA screening requires blastn on PATH')
    return Path(path).resolve(strict=True)


def verify(spec):
    program = executable()
    if (spec['policy'] != POLICY or spec['scanner'] != checksum(__file__)
            or spec['blastn'] != checksum(program) or spec['digest'] != checksum(spec['file'])):
        raise ValueError('Changed rRNA reference, implementation or BLASTN. Make a fresh plan.')
    return program


def write_batch(stream, rows, prefix, mapping):
    for key, _, dna in rows:
        # A bare q + five digits can be interpreted as a Swiss-Prot accession.
        alias = f'gg-rna-{prefix}-{len(mapping)}'
        mapping[alias] = key, len(dna)
        stream.write('>' + alias + '\n' + dna.upper().replace('U', 'T') + '\n')


def choose(lines, queries, references):
    winners = {}
    for line in lines:
        fields = line.split()
        if len(fields) != 10 or fields[0] not in queries or fields[1] not in references:
            raise ValueError('Unexpected BLASTN record: ' + repr(fields[:2]))
        key, size = queries[fields[0]]
        ref, nref = references[fields[1]]
        a, b, c, d, width, same = map(int, fields[2:8])
        e, bits = map(float, fields[8:])
        span, match = abs(b - a) + 1, abs(d - c) + 1
        if not (1 <= a <= size and 1 <= b <= size and 1 <= c <= nref and 1 <= d <= nref
                and max(span, match) <= width and 0 <= same <= span + match - width
                and math.isfinite(e) and math.isfinite(bits) and min(e, bits) >= 0):
            raise ValueError('Invalid rRNA alignment for ' + key)
        if (e > POLICY['evalue'] or width < POLICY['min_length'] or
                100 * same < POLICY['min_identity'] * width or 100 * span < POLICY['min_coverage'] * size):
            continue
        identity = 100 * same / width
        rank = (-bits, e, -span, -identity, ref, a, b, c, d, -same, width)
        if key not in winners or rank < winners[key][0]:
            direction = '-' if (b - a) * (d - c) < 0 else '+'
            winners[key] = rank, (key, ref, direction, size, a, b, c, d, width, same,
                                  identity, 100 * span / size, e, bits, HOLD)
    return {key: pair[1] for key, pair in winners.items()}


# A necessary condition for a qualifying HSP, independent of BLAST's seed heuristics.
# Count overlapping 9-mers separately on each strand. Surplus matches (including
# crosses between adjacent records) can only send extra records to BLAST.
_BASES = bytes.maketrans(b'ACGTUacgtu', bytes([0, 1, 2, 3, 3] * 2))
_WORD_BLOCK = 512_000


def _words(bases):
    """Pack each run of nine consecutive bases into an 18-bit lookup key."""
    pairs = (bases[:-1] << 2) | bases[1:]
    quads = (pairs[:-2] << 4) | pairs[2:]
    words = quads[:-5].astype('uint32')
    words <<= 8
    words |= quads[4:-1]
    words <<= 2
    words |= bases[8:]
    return words


def _word_table(subject):
    if not subject or min(POLICY['min_length'], POLICY['min_identity'], POLICY['min_coverage']) < 90:
        return None
    # Keep small, stand-alone audits usable with BLAST+ and the standard library.
    try:
        import numpy as np
    except ImportError:
        return None
    bases = np.frombuffer(subject.translate(_BASES), dtype='uint8')
    if bases.max() > 3 or bases.size < 9:
        return None
    table = np.zeros(4**9, dtype='uint8')
    table[_words(bases)] = 1
    table[_words(bases[::-1] ^ 3)] |= 2
    return table


def _possible(rows, table):
    """Every HSP of W columns has W-8 windows. Each error spoils at most 9.

    At >=90% identity, >=90% coverage and W>=90, at least W/10-8
    windows match exactly, hence at least max(1, ceil(0.09 * len(CDS))-8).
    Count query positions, even when several carry the same word. A gap
    counts as an error. Always defer ambiguous sequences to BLAST.
    """
    import numpy as np

    lengths = np.fromiter((len(dna) for _, _, dna in rows), dtype=np.int64, count=len(rows))
    starts = lengths.cumsum() - lengths
    # Pad the end so even a short final record has a valid reduceat index.
    raw = b''.join(dna.encode('ascii') for _, _, dna in rows) + bytes(8)
    bases = np.frombuffer(raw.translate(_BASES), dtype='uint8')
    possible = np.maximum.reduceat(bases, starts) > 3
    strands = table[_words(bases & 3)]
    minimum = np.maximum(1, (9 * lengths + 99) // 100 - 8)
    for bit in (1, 2):
        possible |= np.add.reduceat(strands & bit, starts, dtype=np.int64) >= bit * minimum
    return list(compress(rows, possible.tolist()))


def _select(block, table):
    # Bound temporary vectors independently of the BLAST batch size.
    selected = []
    first = size = 0
    for i, row in enumerate(block):
        length = len(row[2])
        if size + length > _WORD_BLOCK:
            if i > first:
                selected.extend(_possible(block[first:i], table))
            first, size = i, 0
        if length > _WORD_BLOCK:
            selected.append(row)
            first = i + 1
        else:
            size += length
    if first < len(block):
        selected.extend(_possible(block[first:], table))
    return selected


class ScreenPair:
    """Share exact CDS results only between two in-memory passes of a worker."""

    def __init__(self):
        self.signature = None
        self.results = None


def _blast(command, query, refs, selected):
    if not selected:
        return {}
    queries = {}
    with query.open('w') as f:
        write_batch(f, selected, 'q', queries)
    with subprocess.Popen(command, text=True, stdout=subprocess.PIPE) as proc:
        try:
            hits = choose(proc.stdout, queries, refs)
        except BaseException:
            proc.kill()
            raise
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, command)
    return hits


def screen(spec, entries, report, *, retained=None, pair=None, cpus=1):
    """Batch queries, retaining only positive evidence unless pairing two passes."""
    if type(cpus) is not int or cpus < 1:
        raise ValueError('rRNA screen requires a positive CPU count')
    # Each BLAST process also holds its own subject / word tables. Bound
    # concurrency independently of the total number of input batches.
    budget = os.environ.get('GG_MEM_TOOL_GB', '')
    workers = min(cpus, 4, max(1, int(budget) // 2) if budget.isdecimal() else 4)
    program = verify(spec)
    previous = {}
    remember = None
    if pair is not None:
        signature = json.dumps(spec, sort_keys=True)
        if pair.results is None:
            remember = {}
        elif pair.signature != signature:
            raise ValueError('Different rRNA screen for paired passes')
        else:
            previous = pair.results
    positive = {}
    count = 0
    with (tempfile.TemporaryDirectory() as scratch,
          Path(report).open('x', newline='', encoding='utf-8') as audit,
          ThreadPoolExecutor(max_workers=workers) if workers > 1 else nullcontext() as pool):
        writer = csv.writer(audit, delimiter='\t', lineterminator='\n')
        writer.writerow(COLUMNS)
        subject = Path(scratch) / 'r.fa'
        query = Path(scratch) / ('q0.fa' if pool else 'q.fa')
        refs = {}
        subject_bases = bytearray()
        with subject.open('w') as f:
            for block in batches(records(spec['file'])):
                write_batch(f, block, 'r', refs)
                if subject_bases is None:
                    continue
                for _, _, dna in block:
                    if len(subject_bases) + len(dna) > 64_000:
                        subject_bases = None
                        break
                    subject_bases.extend(dna.encode('ascii'))
        if not refs:
            raise ValueError('Empty rRNA reference')
        command = [str(program), '-task', POLICY['program'], '-subject', str(subject), '-query', str(query),
                   '-max_target_seqs', str(max(5, len(refs))), '-parse_deflines',
                   '-outfmt', '6 qseqid sseqid qstart qend sstart send length nident evalue bitscore']
        for key in ('word_size', 'dust', 'strand', 'evalue'):
            command.extend(['-' + key, str(POLICY[key])])

        def flush(rows, selected):
            # BLAST compares each query to the *entire* unmodified subject.
            # Repeated rRNA copies can otherwise dominate a single batch.
            by_sequence = {}
            for row in selected:
                if row[2] not in previous:
                    by_sequence.setdefault(row[2], row)
            unique = list(by_sequence.values())
            lanes = min(workers, len(unique))
            if lanes < 2 or (len(unique) < min(256, BATCH_RECORDS)
                             and sum(len(r[2]) for r in unique) < 250_000):
                hits = _blast(command, query, refs, unique) if unique else {}
            else:
                # Interleave neighboring loci so a cluster of strong BLAST
                # matches doesn't strand the other workers. Only one input
                # batch and at most one query file per lane are ever live.
                futures = []
                for i in range(lanes):
                    slot = Path(scratch) / f'q{i}.fa'
                    argv = command.copy()
                    argv[argv.index('-query') + 1] = str(slot)
                    futures.append(pool.submit(_blast, argv, slot, refs, unique[i::lanes]))
                hits = {}
                for future in futures:
                    hits.update(future.result())
            # Restore all identifiers in original order, including duplicates
            # and positives reused from a paired screen.
            for key, title, seq in rows:
                query_row = by_sequence.get(seq)
                hit = hits.get(query_row[0]) if query_row else previous.get(seq)
                if hit:
                    if key != hit[0]:
                        hit = (key, *hit[1:])
                    writer.writerow(hit)
                    positive[key] = hit
                    if remember is not None:
                        remember[seq] = hit
                elif retained is not None:
                    retained.write(f'>{title}\n{seq}\n')

        table = None
        pending = []
        size = 0
        for block in batches(entries):
            count += len(block)
            if remember is not None:
                # References to immutable strings already owned by the worker.
                for _, _, seq in block:
                    remember.setdefault(seq, None)
            fresh = [row for row in block if row[2] not in previous] if previous else block
            if subject_bases is not None and sum(len(row[2]) for row in fresh) >= 100_000:
                table = _word_table(subject_bases)
                subject_bases = None
            selected = _select(fresh, table) if table is not None else fresh
            if retained is not None:
                flush(block, selected)
                continue
            if previous:
                # Interleave cached positives and new candidates in input order.
                keys = {row[0] for row in selected}
                selected = [r for r in block if r[0] in keys or previous.get(r[2])]
            # The candidate list can be tiny after screening. Pack it across
            # input batches without retaining the rejected sequences.
            for row in selected:
                pending.append(row)
                size += len(row[2])
                if size >= BATCH_BP or len(pending) >= BATCH_RECORDS:
                    flush(pending, pending)
                    pending = []
                    size = 0
        if pending:
            flush(pending, pending)
    verify(spec)
    with Path(report).with_suffix('.json').open('x') as f:
        json.dump(dict(reference=spec, checked=count, flagged=len(positive)), f, indent=2)
    if remember is not None:
        pair.signature, pair.results = signature, remember
    return positive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cds', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--cpus', type=int, default=1)
    args = parser.parse_args()
    dest = args.output.absolute()
    if dest.exists() or dest.is_symlink():
        parser.error('Choose a new output directory')
    spec = reference(args.reference)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / 'out'
        stage.mkdir()
        with (stage / 'retained.fa').open('w', encoding='utf-8') as kept:
            screen(spec, records(args.cds), stage / 'hits.tsv', retained=kept, cpus=args.cpus)
        stage.rename(dest)


if __name__ == '__main__':
    main()
