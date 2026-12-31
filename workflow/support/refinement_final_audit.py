"""Read-only QC for the final representative views of a screened refinement."""
import csv
import hashlib
from collections import Counter, defaultdict
from itertools import zip_longest

from Bio.Seq import Seq

if __package__:
    from . import rrna_screen
    from .fasta_sequence_store import open_text
else:
    import rrna_screen
    from fasta_sequence_store import open_text


def _records(path):
    # An effective view can legitimately have zero admitted coding sequences.
    with open_text(path) as stream:
        if not stream.read(1):
            return
    yield from rrna_screen.records(path)


def coding_issues(cds, protein, code):
    """Compare the translated analysis view, not untrimmed partial source codons."""
    seen = {}
    for dna, peptide in zip_longest(_records(cds), _records(protein)):
        if not dna or not peptide or dna[0].split()[0] != peptide[0].split()[0]:
            raise ValueError('Unpaired final CDS and protein records')
        key, seq = dna[0].split()[0], dna[1].upper()
        digest = hashlib.sha256(seq.encode('ascii')).digest()
        first = seen.setdefault(digest, key)
        if first != key:
            yield key, 'identical_cds', first
        if len(seq) % 3:
            yield key, 'incomplete_codon', str(len(seq))
        elif str(Seq(seq).translate(table=code)).removesuffix('*') != peptide[1].upper():
            yield key, 'translation_mismatch', ''


def junction_issues(path):
    """Inspect adjacent analysis CDS blocks in transcript order on both strands."""
    chains = defaultdict(list)
    with open_text(path) as stream:
        for line in stream:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or '\tCDS\t' not in line:
                continue
            chrom, _, kind, a, b, _, strand, phase, attributes = line.rstrip().split('\t')
            if kind != 'CDS':
                continue
            parents = [v[7:] for v in attributes.split(';') if v.startswith('Parent=')]
            if not parents:
                yield chrom, 'missing_cds_parent', a
            for group in parents:
                for parent in group.split(','):
                    chains[parent].append((chrom, strand, int(a), int(b), phase))
    for parent, rows in chains.items():
        if len({r[:2] for r in rows}) != 1 or rows[0][1] not in ('+', '-'):
            yield parent, 'inconsistent_cds_path', ''
            continue
        minus = rows[0][1] == '-'
        expected, previous = 0, None
        for chrom, _, a, b, phase in sorted(rows, reverse=minus):
            position = f'{chrom}:{a}-{b}'
            if phase != str(expected):
                yield parent, 'cds_phase', position
            if previous is not None:
                gap = (previous - b if minus else a - previous) - 1
                if gap < 15:
                    yield parent, 'overlapping_cds' if gap < 0 else 'short_cds_gap', f'{position} gap={gap}'
            previous = a if minus else b
            expected = (expected - (b - a + 1)) % 3


def audit(directory, name, spec, cds, protein, code, gff=None, untrimmed=None, *, cpus=1):
    directory.mkdir(parents=True)
    hits, counts = {}, Counter()
    if spec:
        pair = rrna_screen.ScreenPair() if untrimmed else None
        if untrimmed:
            rrna_screen.screen(spec, _records(untrimmed), directory / 'representatives.tsv', pair=pair, cpus=cpus)
        hits = rrna_screen.screen(spec, _records(cds), directory / 'analysis.tsv', pair=pair, cpus=cpus)
        counts['rrna_like_cds'] = len(hits)
    with (directory / 'issues.tsv').open('x', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(('species', 'id', 'issue', 'detail'))
        for key, row in hits.items():
            writer.writerow((name, key, rrna_screen.HOLD, row[1]))
        for items in (coding_issues(cds, protein, code), junction_issues(gff) if gff else ()):
            for key, issue, detail in items:
                writer.writerow((name, key, issue, detail))
                counts[issue] += 1
    return dict(counts)
