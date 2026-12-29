"""Opt-in nucleotide screen of CDS against a local, curated rRNA reference."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

COLUMNS = ('query_id', 'reference_id', 'strand', 'query_length', 'qstart', 'qend',
           'sstart', 'send', 'length', 'identical', 'identity_pct', 'coverage_pct',
           'evalue', 'bitscore', 'reason')
HOLD = 'rrna_like_cds'
BATCH_BP = 8_000_000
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
        if not dna or not dna.isascii() or dna.upper().strip('ACGTURYSWKMBDHVN'):
            raise ValueError('Invalid nucleotide FASTA for ' + key)
        chunk.append((key, title, dna))
        bases += len(dna)
        if bases >= BATCH_BP or len(chunk) >= 16384:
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


def screen(spec, entries, report, *, retained=None):
    """Batch queries, retaining only positive evidence in memory."""
    program = verify(spec)
    positive = {}
    count = 0
    with tempfile.TemporaryDirectory() as scratch, Path(report).open('x', newline='', encoding='utf-8') as audit:
        writer = csv.writer(audit, delimiter='\t', lineterminator='\n')
        writer.writerow(COLUMNS)
        subject, query = Path(scratch) / 'r.fa', Path(scratch) / 'q.fa'
        refs = {}
        with subject.open('w') as f:
            for block in batches(records(spec['file'])):
                write_batch(f, block, 'r', refs)
        if not refs:
            raise ValueError('Empty rRNA reference')
        command = [str(program), '-task', POLICY['program'], '-subject', str(subject), '-query', str(query),
                   '-max_target_seqs', str(max(5, len(refs))), '-parse_deflines',
                   '-outfmt', '6 qseqid sseqid qstart qend sstart send length nident evalue bitscore']
        for key in ('word_size', 'dust', 'strand', 'evalue'):
            command.extend(['-' + key, str(POLICY[key])])
        for block in batches(entries):
            count += len(block)
            queries = {}
            with query.open('w') as f:
                write_batch(f, block, 'q', queries)
            with subprocess.Popen(command, text=True, stdout=subprocess.PIPE) as proc:
                try:
                    hits = choose(proc.stdout, queries, refs)
                except BaseException:
                    proc.kill()
                    raise
                if proc.wait():
                    raise subprocess.CalledProcessError(proc.returncode, command)
            for key, title, seq in block:
                if key in hits:
                    writer.writerow(hits[key])
                    positive[key] = hits[key]
                elif retained is not None:
                    retained.write(f'>{title}\n{seq}\n')
    verify(spec)
    with Path(report).with_suffix('.json').open('x') as f:
        json.dump(dict(reference=spec, checked=count, flagged=len(positive)), f, indent=2)
    return positive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cds', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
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
            screen(spec, records(args.cds), stage / 'hits.tsv', retained=kept)
        stage.rename(dest)


if __name__ == '__main__':
    main()
