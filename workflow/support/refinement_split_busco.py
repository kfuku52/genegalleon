"""Pinned, paired BUSCO transcriptome evidence for a single substitution per comparison."""
import hashlib
import json
import re
from collections import defaultdict
from datetime import date
from decimal import Decimal
from pathlib import Path

from Bio.Seq import Seq

if __package__:
    from .fasta_sequence_store import open_text
    from .input_generation_array_state import FreshDigestBatch
else:
    from fasta_sequence_store import open_text
    from input_generation_array_state import FreshDigestBatch

BASIS = 'oriongeno_reciprocal_boundaries_swissprot_omamer_busco'
SUPPORTED = 'complete_single_copy_pair_retained'
_HEADER = '# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\tDescription'
_LINEAGE = re.compile(r'# The lineage dataset is: ([\w.-]+) \(Creation date: (\d{4}-\d\d-\d\d), '
                      r'number of genomes: ([1-9]\d*), number of BUSCOs: ([1-9]\d*)\)')
_COORDS = re.compile(r'(\S+):([0-9]+)-([0-9]+)')


def _dna(sequence):
    return hashlib.sha256(sequence.upper().encode('ascii')).hexdigest()


def _representatives(path):
    """Read the entire ID inventory, retaining only lengths and sequence digests."""
    records = {}
    identifier = None
    parts = []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip('\r\n')
            if line.startswith('>'):
                if identifier:
                    records[identifier] = _record(parts)
                identifier = line[1:]
                if (not re.fullmatch(r'\S+', identifier) or _COORDS.fullmatch(identifier)
                        or identifier in records):
                    raise ValueError(f'Duplicate or ambiguous representative CDS ID in {path}: {identifier}')
                parts = []
            elif line:
                if not identifier:
                    raise ValueError(f'Missing representative CDS header in {path}')
                parts.append(line)
    if not identifier:
        raise ValueError(f'Empty representative CDS FASTA: {path}')
    records[identifier] = _record(parts)
    return records


def _record(parts):
    sequence = ''.join(parts).upper()
    if not re.fullmatch('[ACGTRYSWKMBDHVN]+', sequence):
        raise ValueError('Empty or invalid representative DNA')
    return len(sequence), _dna(sequence)


def _inventory(records):
    return hashlib.sha256(json.dumps(records, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def _table(path, records):
    """Require an intact transcriptome table, including the non-candidate markers."""
    metadata = {}
    header = False
    markers, hits = {}, defaultdict(list)
    seen = set()
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            row = line.rstrip('\r\n')
            if not row:
                continue
            error = f'Invalid BUSCO transcriptome table {path} at line {number}'
            if row.startswith('#'):
                if row.startswith('# BUSCO version'):
                    match = re.fullmatch(r'# BUSCO version is: (\d+\.\d+\.\d+) *', row)
                    if not match or 'version' in metadata:
                        raise ValueError(error)
                    metadata['version'] = match[1]
                elif row.startswith('# The lineage'):
                    match = _LINEAGE.fullmatch(row.rstrip())
                    if not match or 'lineage' in metadata:
                        raise ValueError(error)
                    metadata.update(lineage=match[1], release=date.fromisoformat(match[2]).isoformat(),
                                    genomes=int(match[3]), markers=int(match[4]))
                elif row.startswith('# BUSCO was run in mode:'):
                    if row.split(':', 1)[1].strip() not in ('transcriptome', 'euk_tran'):
                        raise ValueError(error)
                elif '\t' in row or row.startswith('# Busco id'):
                    if header or row.rstrip() != _HEADER:
                        raise ValueError(error)
                    header = True
                continue
            cells = row.split('\t')
            if (not header or len(cells) < 2 or not re.fullmatch('[A-Za-z0-9][A-Za-z0-9_.-]*', cells[0])
                    or cells[1] not in ('Complete', 'Duplicated', 'Fragmented', 'Missing')):
                raise ValueError(error)
            marker, status = cells[:2]
            if marker in markers and not (markers[marker] == status == 'Duplicated'):
                raise ValueError(f'Ambiguous BUSCO marker {marker} in {path}')
            markers[marker] = status
            if status == 'Missing':
                if len(cells) > 7 or any(c not in ('', '-') for c in cells[2:5]):
                    raise ValueError(error)
                continue
            if (len(cells) != 7 or not (match := _COORDS.fullmatch(cells[2]))
                    or not re.fullmatch(r'[0-9]+(?:\.[0-9]+)?', cells[3])
                    or not re.fullmatch('[1-9][0-9]*', cells[4])):
                raise ValueError(error)
            identifier, start, end = match[1], int(match[2]), int(match[3])
            key = marker, identifier, start, end
            if identifier not in records or not 0 <= start < end < records[identifier][0] or key in seen:
                raise ValueError(error)
            seen.add(key)
            hits[identifier].append(dict(marker=marker, status=status, start=start, end=end, score=cells[3]))
    if not header or 'version' not in metadata or len(markers) != metadata.get('markers'):
        raise ValueError(f'Incomplete BUSCO transcriptome table: {path}')
    return metadata, markers.keys(), hits


def _reason(before, after):
    if len(before) != 2 or any(hit['status'] != 'Complete' for hit in before):
        return 'source_not_two_single_copy_markers'
    if before[0]['end'] >= before[1]['start']:
        return 'overlapping_source_regions'
    if any(len(rows) != 1 or rows[0]['status'] != 'Complete' for rows in after):
        return 'products_not_individually_single_copy'
    for source, (product,) in zip(before, after, strict=True):
        if source['marker'] != product['marker']:
            return 'marker_order_or_identity_mismatch'
        if Decimal(product['score']) < Decimal(source['score']):
            return 'lower_product_score'
    return SUPPORTED


def _terminal_start(cds, candidate, marker, crossing):
    """The only shared codon allowed is the intact downstream ORF's start."""
    start = marker['end'] // 3
    if crossing != {start} or marker['start'] % 3 or marker['end'] % 3 != 2:
        return False
    first, second = candidate['source_windows']
    source = candidate.get('source_protein')
    proteins = candidate.get('proteins', ())
    if not source or len(proteins) != 2 or not candidate.get('genetic_code'):
        return False
    product = proteins[1]
    suffix = cds[3 * start:].upper()
    return (first.isdisjoint(second) and second == set(range(start, len(source)))
            and len(cds) == 3 * (len(source) + 1) and suffix.startswith('ATG')
            and suffix == candidate['paths'][1]['sequence'].upper()
            and source[start:] == product and '*' not in product
            and str(Seq(suffix).translate(table=candidate['genetic_code'])) == product + '*')


def _unique_fields(items):
    if len(dict(items)) != len(items):
        raise ValueError('Duplicate split BUSCO configuration field')
    return dict(items)


def _fields(data, keys):
    if not isinstance(data, dict) or data.keys() != set(keys.split()):
        raise ValueError('Expected split BUSCO fields ' + keys)


class SplitBusco:
    """Only the effective policy uses these proofs. Never add them to a search cache."""

    def __init__(self, config):
        self.proof = FreshDigestBatch()
        config = Path(config).absolute()
        self.directory = config.parent
        files = self.proof.read([config, Path(__file__)])
        data = json.loads(config.read_text(), object_pairs_hook=_unique_fields)
        _fields(data, 'schema pairs')
        if (type(data['schema']) is not int or data['schema'] != 1
                or not isinstance(data['pairs'], list) or not data['pairs']):
            raise ValueError('Expected split BUSCO schema 1 and nonempty pairs')
        self.pairs, self.backgrounds = {}, {}
        self.sources = set()
        self._dataset = None
        self.contract = dict(schema=1, config_sha256=files[str(config)], implementation=files[__file__],
                             inputs={})
        for pair in data['pairs']:
            self._load(pair)
        self.check()

    def _read(self, phase):
        _fields(phase, 'cds cds_sha256 table table_sha256')
        paths = {}
        for kind in ('cds', 'table'):
            name, pin = phase[kind], phase[kind + '_sha256']
            if not isinstance(name, str) or not name or not isinstance(pin, str) or not re.fullmatch('[0-9a-f]{64}', pin):
                raise ValueError('Both CDS and table require a path and SHA256 pin')
            path = paths[kind] = self.directory / name
            self.proof.read([path], expected={str(path): pin})
            self.contract['inputs'][str(path)] = pin
        records = _representatives(paths['cds'])
        return records, *_table(paths['table'], records)

    def _load(self, pair):
        _fields(pair, 'species source_gene_id source_id products before after')
        species, owner, source, products = (pair[k] for k in ('species', 'source_gene_id', 'source_id', 'products'))
        if (not isinstance(products, list) or len(products) != 2
                or not all(isinstance(x, str) and re.fullmatch(r'\S+', x) for x in (species, owner, source, *products))
                or len({source, *products}) != 3 or (species, owner) in self.pairs or (species, source) in self.sources):
            raise ValueError('Expected one unique source and an explicit ordered pair of distinct products')
        self.sources.add((species, source))
        old, metadata, markers, before = self._read(pair['before'])
        new, other, other_markers, after = self._read(pair['after'])
        if self._dataset is None:
            self._dataset = metadata, markers
        if metadata != other or markers != other_markers or self._dataset != (metadata, markers):
            raise ValueError('Incompatible BUSCO releases or marker sets')
        if old.keys() - new.keys() != {source} or new.keys() - old.keys() != set(products):
            raise ValueError('BUSCO FASTAs must replace exactly the named source by the ordered pair')
        inventory = _inventory(old)
        if (self.backgrounds.setdefault(species, inventory) != inventory
                or any(new[k] != old[k] for k in old.keys() & new.keys())):
            raise ValueError('BUSCO representative background changed')
        hashes = [new[q][1] for q in products]
        if len({old[source][1], *hashes}) != 3:
            raise ValueError('Indistinguishable BUSCO products')
        original = sorted(before[source], key=lambda row: row['start'])
        separate = [after[q] for q in products]
        self.pairs[species, owner] = dict(
            species=species, source_gene_id=owner, source_id=source, source_cds_sha256=old[source][1],
            source_length=old[source][0], products=products, product_cds_sha256=hashes,
            busco=metadata, before=original, after=separate,
            reason=_reason(original, separate))

    def check(self, *, output=None):
        self.proof.check()
        if output is not None:
            dest = (Path(output) / 'effective').resolve()
            if any(Path(p).resolve().is_relative_to(dest) or Path(p).is_relative_to(dest) for p in self.proof.paths):
                raise ValueError('Keep split BUSCO inputs outside the replaceable effective stage')

    def assess(self, species, source_id, cds, candidate):
        record = self.pairs.get((species, candidate['owner']))
        if not record:
            return None
        if source_id != record['source_id'] or _dna(cds) != record['source_cds_sha256']:
            return dict(record, reason='source_id_or_cds_mismatch')
        if [_dna(p['sequence']) for p in candidate['paths']] != record['product_cds_sha256']:
            return dict(record, reason='ordered_product_cds_mismatch')
        if record['reason'] != SUPPORTED:
            return dict(record)
        windows = candidate['source_windows']
        result = dict(record, marker_coverage=[])
        for i, hit in enumerate(record['before']):
            # A partial boundary codon can expose a conflict but cannot prove coverage.
            region = range(hit['start'] // 3, hit['end'] // 3 + 1)
            complete = range((hit['start'] + 2) // 3, (hit['end'] + 1) // 3)
            matched = len(windows[i].intersection(complete))
            crossing = windows[1-i].intersection(region)
            result['marker_coverage'].append(dict(marker=hit['marker'], matched=matched, total=len(region)))
            if not matched:
                return dict(result, reason='ambiguous_source_marker_placement')
            if crossing:
                if i != 0 or not _terminal_start(cds, candidate, hit, crossing):
                    return dict(result, reason='ambiguous_source_marker_placement')
                result['terminal_touch'] = dict(marker=hit['marker'], source_codon=region[-1], start='ATG')
        if any(c['matched'] < 2 or 10 * c['matched'] < 9 * c['total'] for c in result['marker_coverage']):
            return dict(result, reason='insufficient_source_marker_coverage')
        return result

    def verify_background(self, species, path, fissions):
        """Undo only the new adoptions and require the exact pre-pilot representative inventory."""
        applied = [row for row in fissions if row['species'] == species and row.get('basis') == BASIS]
        if not applied:
            return
        records = _representatives(path)
        for row in applied:
            pair = self.pairs[species, row['source_gene_id']]
            for model, expected in zip(row['models'], pair['product_cds_sha256'], strict=True):
                if records.pop(model['gene_id'])[1] != expected:
                    raise ValueError('Published BUSCO product changed')
            if pair['source_id'] in records or pair['source_id'] != row['replaced_gene_id']:
                raise ValueError('Published BUSCO source changed')
            records[pair['source_id']] = (pair['source_length'], pair['source_cds_sha256'])
        if _inventory(records) != self.backgrounds[species]:
            raise ValueError('Published representative background differs from BUSCO input')
