import gzip
import hashlib
import io
import random
import sys
from pathlib import Path

import pytest

from workflow.support import rrna_screen as screen


def test_exact_hsp_thresholds_and_strand():
    refs = {'x': ('id-z', 300), 'y': ('id-a', 300)}
    queries = {'a': ('gene', 100), 'b': ('partial', 156), 'c': ('weak', 100), 'd': ('short', 89)}
    lines = ['a x 1 90 120 31 90 81 1e-18 200', 'a y 1 90 110 21 90 81 1e-18 200',
             'b x 1 140 1 140 140 140 1e-90 330', 'c x 1 90 1 90 90 80 1e-80 200',
             'd x 1 89 1 89 89 89 1e-19 170', 'a x 1 99 1 99 99 99 1e-14 250']
    hits = screen.choose(lines, queries, refs)
    assert hits == screen.choose(reversed(lines), queries, refs)
    assert list(hits) == ['gene'] and hits['gene'][:3] == ('gene', 'id-a', '-')


@pytest.mark.parametrize('row', [
    'z x 1 90 120 31 90 81 1e-18 200', 'a x 1 109 120 31 90 81 1e-18 200',
    'a x 1 90 120 31 90 99 1e-18 200', 'a x 1 90 120 31 90 81 nan 200',
    'a x 1 90 120 31 90 81 1e-18 -1'])
def test_invalid_alignment(row):
    with pytest.raises(ValueError):
        screen.choose([row], {'a': ('gene', 100)}, {'x': ('r', 300)})


def test_identifiers_are_not_accessions():
    mapping = {}
    stream = io.StringIO()
    screen.write_batch(stream, [(str(i), '', 'A') for i in range(10001)], 'q', mapping)
    # q10000 would be parsed as sp|q10000| by BLAST.
    assert mapping['gg-rna-q-10000'] == ('10000', 1)


def test_batch_rejects_duplicate_across_chunks(monkeypatch):
    monkeypatch.setattr(screen, 'BATCH_BP', 3)
    with pytest.raises(ValueError, match='Duplicate'):
        list(screen.batches([('id', 'ATT'), ('id description', 'GCG')]))


@pytest.mark.parametrize('fasta', ['', 'ACC', '>id\nA-\n', '>id\n', '> \nAC\n'])
def test_invalid_file(fasta, tmp_path):
    path = tmp_path / 'invalid.fa'
    path.write_text(fasta)
    with pytest.raises(ValueError):
        list(screen.batches(screen.records(path)))


def test_offline_filter_including_gzip_integrity_failure_and_atomic_output(monkeypatch, tmp_path):
    src, ref, folder = (tmp_path / k for k in ('input', 'rna.fa', 'report'))
    src.write_bytes(gzip.compress(b'>gene|x\n' + b'A' * 100 + b'\n>keep desc\nacgu\n'))
    ref.write_text('>rna\n' + 'A' * 200 + '\n')
    monkeypatch.setattr(screen, 'executable', lambda: Path(sys.executable))
    original = hashlib.sha256(src.read_bytes()).hexdigest()
    monkeypatch.setattr(sys, 'argv', ['rrna_screen', '--cds', str(src), '--reference', str(ref), '--output', str(folder)])

    class Process:
        returncode = 0

        def __init__(self, args, **kwargs):
            assert b'>gg-rna-q-0' in Path(args[args.index('-query') + 1]).read_bytes()
            self.stdout = io.StringIO('gg-rna-q-0 gg-rna-r-0 1 100 1 100 100 100 1e-99 200\n')

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def wait(self):
            return self.returncode

    monkeypatch.setattr(screen.subprocess, 'Popen', Process)
    Process.returncode = 1
    with pytest.raises(screen.subprocess.CalledProcessError):
        screen.main()
    assert not folder.exists()
    Process.returncode = 0
    screen.main()
    assert (folder / 'retained.fa').read_text() == '>keep desc\nacgu\n'
    assert 'gene|x\trna' in (folder / 'hits.tsv').read_text()
    with pytest.raises(SystemExit):
        screen.main()
    assert screen.checksum(src) == original
    spec = screen.reference(ref)
    ref.write_text('>rna\nCCC\n')
    with pytest.raises(ValueError, match='Changed'):
        screen.verify(spec)


def test_word_filter_keeps_boundary_hits_and_counts_repeated_positions(monkeypatch):
    pytest.importorskip('numpy')
    # 81/90 identities spanning exactly 90/100 bases, with one intact 9-mer.
    edge = ('A' * 8 + 'C') * 9 + 'A' * 9 + 'C' * 10
    reverse = edge[::-1].translate(str.maketrans('AC', 'ug'))
    # A longer HSP requires multiple positions even when all share one word.
    table = screen._word_table(b'A' * 300)
    rows = [('x', '', dna) for dna in (edge, reverse, 'A' * 300, 'C' * 240, 'C' * 239 + 'N', 'C')]
    monkeypatch.setattr(screen, '_WORD_BLOCK', 300)
    assert screen._select(rows, table) == [rows[i] for i in (0, 1, 2, 4)]
    assert screen._select([('big', '', 'C' * 301), rows[3]], table) == [('big', '', 'C' * 301)]
    assert screen._word_table(b'A' * 200 + b'N') is None
    monkeypatch.setitem(screen.POLICY, 'min_identity', 89)
    assert screen._word_table(b'A' * 300) is None


def test_word_filter_keeps_gapped_alignments_on_both_strands():
    pytest.importorskip('numpy')
    rng = random.Random(78)
    for width in (90, 99, 100, 101, 220, 500, 1010):
        for _ in range(12):
            seq = rng.choices('ACGT', k=width)
            ref = seq.copy()
            for i in rng.sample(range(width), width // 10):
                if i % 3 == 0:
                    seq[i] = ''
                elif i % 3 == 1:
                    ref[i] = ''
                else:
                    seq[i] = 'C' if ref[i] == 'A' else 'A'
            table = screen._word_table(''.join(ref).encode('ascii'))
            forward = ''.join(seq)
            forward += 'C' * (len(forward) // 9)
            for dna in (forward, forward[::-1].translate(str.maketrans('ACGT', 'TGCA'))):
                rows = [('cds', '', dna)]
                assert screen._select(rows, table) == rows


def test_word_filter_and_paired_passes_preserve_query_order(monkeypatch, tmp_path):
    pytest.importorskip('numpy')
    monkeypatch.setattr(screen, 'executable', lambda: Path(sys.executable))
    monkeypatch.setattr(screen, 'BATCH_BP', 100_000)
    ref = tmp_path / 'rna.fa'
    ref.write_text('>r\n' + 'A' * 300 + '\n')
    spec = screen.reference(ref)
    calls = []

    def search(command, query, refs, selected):
        if selected:
            calls.append([key for key, _, _ in selected])
        return {key: (key, 'r', '+', 300, 1, 300, 1, 300, 300, 300, 100, 100, 0, 600, screen.HOLD)
                for key, _, dna in selected if dna.startswith('A')}

    monkeypatch.setattr(screen, '_blast', search)
    pair = screen.ScreenPair()
    clean = 'C' * 100_000
    hit = 'A' * 300
    first = [('x', hit), ('n', clean), ('y', hit), ('m', clean)]
    assert list(screen.screen(spec, first, tmp_path / 'a.tsv', pair=pair)) == ['x', 'y']
    assert calls == [['x']]  # Both records are emitted, only one is aligned.
    new = [('copy', hit), ('x', 'A' * 299 + 'C'), ('other', clean), ('last', hit)]
    matches = screen.screen(spec, new, tmp_path / 'b.tsv', pair=pair)
    assert calls == [['x'], ['x']]
    assert list(matches) == ['copy', 'x', 'last']
    assert [v[0] for v in matches.values()] == list(matches)
    assert screen.screen(spec, new, tmp_path / 'c.tsv') == matches
    for ext in ('tsv', 'json'):
        assert (tmp_path / f'b.{ext}').read_bytes() == (tmp_path / f'c.{ext}').read_bytes()
    ref.write_text('>other\nGGG\n')
    with pytest.raises(ValueError, match='Changed'):
        screen.screen(spec, first, tmp_path / 'old.tsv', pair=pair)
    with pytest.raises(ValueError, match='Different'):
        screen.screen(screen.reference(ref), first, tmp_path / 'new.tsv', pair=pair)


def test_parallel_batch_slots_keep_serial_evidence_order_and_cleanup(monkeypatch, tmp_path):
    from threading import Barrier
    monkeypatch.setattr(screen, 'executable', lambda: Path(sys.executable))
    monkeypatch.setattr(screen, 'BATCH_RECORDS', 2)
    monkeypatch.setenv('GG_MEM_TOOL_GB', '4')
    ref = tmp_path / 'r.fa'
    ref.write_text('>r\n' + 'A' * 100 + '\n')
    spec = screen.reference(ref)
    slots, barrier = set(), Barrier(2, timeout=5)
    records = [(f'query{i}', ('A' if i % 2 else 'T') * (101 + i)) for i in range(11)]

    def search(command, path, refs, selected):
        assert command[command.index('-query') + 1] == str(path)
        path.write_text(selected[0][0])
        slots.add(path)
        if path.name != 'q.fa' and selected[0][0] in {'query0', 'query1'}:
            barrier.wait()
        assert path.read_text() == selected[0][0]
        return {k: (k, 'r', screen.HOLD) for k, _, seq in selected if seq[0] == 'A'}

    monkeypatch.setattr(screen, '_blast', search)
    outputs = []
    for cpus in (1, 4):
        slots.clear()
        report = tmp_path / f'hits{cpus}.tsv'
        kept = io.StringIO()
        pair = screen.ScreenPair()
        positive = screen.screen(spec, iter(records), report, retained=kept, pair=pair, cpus=cpus)
        outputs.append((list(positive.items()), report.read_bytes(), report.with_suffix('.json').read_bytes(),
                        kept.getvalue(), pair.results))
        assert len(slots) == min(cpus, 2)
        assert not any(p.exists() for p in slots)
    assert outputs[0] == outputs[1]
    pair = screen.ScreenPair()

    def fail(command, path, refs, selected):
        slots.add(path)
        raise OSError('failed batch')

    monkeypatch.setattr(screen, '_blast', fail)
    with pytest.raises(OSError, match='failed batch'):
        screen.screen(spec, records, tmp_path / 'bad.tsv', pair=pair, cpus=2)
    assert pair.results is None and not (tmp_path / 'bad.json').exists()
    assert not any(p.parent.exists() for p in slots)


def test_interleaved_batches_collapse_exact_queries_and_restore_each_record(monkeypatch, tmp_path):
    from collections import Counter

    monkeypatch.setattr(screen, 'executable', lambda: Path(sys.executable))
    monkeypatch.setenv('GG_MEM_TOOL_GB', '8')
    ref = tmp_path / 'ref.fa'
    ref.write_text('>r\n' + 'A' * 100 + 'C' * 100 + '\n')
    spec = screen.reference(ref)
    sequences = [('A' if i % 2 else 'C') * (100 + i) for i in range(300)]
    rows = [(f'k{i} desc', seq) for i, seq in enumerate(sequences + sequences[-2:] * 600)]
    calls = []

    def search(command, path, refs, selected):
        calls.append([seq for _, _, seq in selected])
        return {key: (key, 'r', screen.HOLD) for key, _, seq in selected if seq.startswith('A')}

    monkeypatch.setattr(screen, '_blast', search)
    retained = io.StringIO()
    result = screen.screen(spec, rows, tmp_path / 'report.tsv', retained=retained, cpus=4)
    assert len(calls) == 4
    assert Counter(seq for group in calls for seq in group) == Counter(sequences)
    expected = [title.split()[0] for title, seq in rows if seq.startswith('A')]
    assert list(result) == [row[0] for row in result.values()] == expected
    assert retained.getvalue() == ''.join(f'>{title}\n{seq}\n' for title, seq in rows if seq.startswith('C'))
