#!/usr/bin/env python3
"""Source-bound ANNEVO candidates for the existing conservative model gates.

ANNEVO supplies coding paths, never independent biological support. Protein
support is measured against each nominated donor; callers retain ownership,
genomic QC, independent-species, admission and representative-selection rules.
"""
import argparse
import bisect
import csv
import json
import os
import re
import tempfile
from collections import defaultdict, deque
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from functools import lru_cache
from hashlib import sha256
from itertools import chain, islice
from multiprocessing import get_context
from pathlib import Path

from Bio.Seq import Seq

try:
    from fasta_sequence_store import exclusive_lock
except ImportError:
    # Establish the shared support import path for package callers before
    # importing the model selector's transitive support dependencies.
    from .fasta_sequence_store import exclusive_lock

try:
    import rescue_alignment_kernel as alignment_kernel
    from annevo_model_selection import PROFILES
    from format_species_annotation.common import parse_gff_attributes
    from gene_model_selection import pair_score
    from genome_sequence_identity import genome_contig_fingerprints, genome_sequence_digest
    from input_generation_array_state import FreshDigestBatch, atomic_json, digest, digest_paths
except ImportError:
    from . import rescue_alignment_kernel as alignment_kernel
    from .annevo_model_selection import PROFILES
    from .format_species_annotation.common import parse_gff_attributes
    from .gene_model_selection import pair_score
    from .genome_sequence_identity import genome_contig_fingerprints, genome_sequence_digest
    from .input_generation_array_state import FreshDigestBatch, atomic_json, digest, digest_paths


def prediction_identity(gff, receipt, genome_sha256, genetic_code=1, genome=None, *, engine="annevo", verification=None):
    """Verify native prediction provenance, fencing any supplied batch at its caller."""
    standalone = verification is None
    if standalone:
        verification = FreshDigestBatch(scoped_reads=True)
    receipt = Path(receipt)
    raw_sha = verification.read([receipt])[str(receipt)]
    raw = receipt.read_bytes()
    if sha256(raw).hexdigest() != raw_sha:
        raise ValueError('ANNEVO receipt changed during reading')
    value = json.loads(raw)
    if not isinstance(value, dict):
        raise ValueError('ANNEVO native receipt must be an object')
    if engine not in {'annevo', 'oriongeno'}:
        raise ValueError('Unsupported native prediction engine')
    profiles = PROFILES
    if engine == 'oriongeno':
        from oriongeno_model_profiles import PROFILES as profiles
    gpu = value.get('gpu_probe')
    if (type(value.get('schema_version')) is not int or value['schema_version'] != 1
            or value.get('kind') != 'genegalleon-' + engine + '-native-prediction'
            or type(value.get('native_returncode')) is not int or value['native_returncode'] != 0
            or not isinstance(gpu, dict) or gpu.get('gpu_verified') is not True
            or value.get('model_profile') not in profiles or genetic_code != 1):
        raise ValueError('ANNEVO candidates require a successful supported native GPU receipt and genetic code 1')
    settings = value.get('inference_settings')
    # Old Magnoliopsida receipts predate inference_settings. Newly supported
    # profiles must retain the producer's explicit model/lineage pairing.
    if ((engine != 'annevo' or settings is not None or value['model_profile'] != 'Magnoliopsida')
            and (not isinstance(settings, dict) or settings.get('lineage') != value['model_profile'])):
        raise ValueError('ANNEVO candidate model profile differs from its native inference lineage')
    genome_match = 'raw_identity'
    if value.get('genome_sha256') != genome_sha256:
        expected_sequence = value.get('genome_sequence_sha256')
        if (genome is None or not re.fullmatch('[0-9a-f]{64}', str(expected_sequence))
                or genome_sequence_digest(genome) != expected_sequence
                or verification.read([genome])[str(genome)] != genome_sha256):
            raise ValueError('ANNEVO candidate genome differs from the target assembly bytes or contig sequences')
        genome_match = 'contig_sequence_identity'
    gff = Path(gff)
    if (type(value.get('GFF_bytes')) is not int
            or value.get('GFF_sha256') != verification.read([gff])[str(gff)]
            or value['GFF_bytes'] != gff.stat().st_size):
        raise ValueError('ANNEVO candidate GFF differs from its native receipt')
    if engine == 'oriongeno':
        try:
            from oriongeno_outputs import verify_companions
        except ImportError:
            from .oriongeno_outputs import verify_companions
        # Gene-model consumers do not use the separate repeat annotation.
        verify_companions(value, gff, require_repeat=False)
    for field, size in (('runtime_digest', 64), ('model_sha256', 64), ('source_commit', 40), ('cache_key', 64),
                        ('genome_sha256', 64)):
        if not re.fullmatch('[0-9a-f]{' + str(size) + '}', str(value.get(field, ''))):
            raise ValueError('ANNEVO receipt lacks its exact ' + field)
    if standalone:
        verification.check()
    return {key: value[key] for key in ('genome_sha256', 'GFF_sha256', 'GFF_bytes', 'runtime_digest',
                                      'model_sha256', 'source_commit', 'model_profile', 'cache_key')} | {
                                          'receipt_sha256': raw_sha, 'target_genome_sha256': genome_sha256,
                                          'genome_match': genome_match,
                                          **({'genome_sequence_sha256': value['genome_sequence_sha256']}
                                             if value.get('genome_sequence_sha256') else {})}


def scoped_oriongeno_rows(stream, contigs):
    """Keep GFF rows on the selected contigs without changing their bytes."""
    for line in stream:
        if line.startswith(b'##FASTA'):
            raise ValueError('Scoped OrionGeno GFF cannot contain embedded FASTA')
        if line.startswith(b'##sequence-region'):
            fields = line.split()
            if len(fields) != 4:
                raise ValueError('Invalid OrionGeno sequence-region directive')
            if fields[1] not in contigs:
                continue
        elif line.strip() and not line.startswith(b'#'):
            if b'\t' not in line:
                raise ValueError('Invalid OrionGeno GFF feature row')
            if line.partition(b'\t')[0] not in contigs:
                continue
        yield line


def scoped_oriongeno_identity(gff, receipt, parent_genome, parent_gff, genome, genetic_code, *, verification):
    """Bind a coordinate-preserving subset to its actual native prediction."""
    paths = [Path(path) for path in (gff, receipt, parent_genome, parent_gff, genome)]

    def stamps():
        return [(s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)
                for s in (path.stat() for path in paths)]

    before = stamps()
    parent_sha = verification.read([parent_genome])[str(parent_genome)]
    parent_identity = prediction_identity(parent_gff, receipt, parent_sha, genetic_code, parent_genome,
                                          engine='oriongeno', verification=verification)
    original = genome_contig_fingerprints(parent_genome)
    selected = genome_contig_fingerprints(genome)
    if not selected.keys() < original.keys() or any(fp != original[seqid] for seqid, fp in selected.items()):
        raise ValueError('OrionGeno target must be an exact contig subset of its prediction genome')
    expected = sha256()
    with Path(parent_gff).open('rb') as stream:
        for row in scoped_oriongeno_rows(stream, {seqid.encode() for seqid in selected}):
            expected.update(row)
    hashes = verification.read([genome, gff])
    target_sha, scoped_sha = hashes[str(genome)], hashes[str(gff)]
    if scoped_sha != expected.hexdigest():
        raise ValueError('Scoped OrionGeno GFF differs from the selected native prediction rows')
    if stamps() != before:
        raise ValueError('Scoped OrionGeno inputs changed during verification')
    return {**parent_identity, 'GFF_sha256': scoped_sha, 'GFF_bytes': before[0][2],
            'genome_match': 'contig_subset_identity', 'target_genome_sha256': target_sha,
            'selected_contigs': sorted(selected), 'parent_prediction': {
                'genome': str(parent_genome), 'target_genome_sha256': parent_sha,
                'gff': str(parent_gff), 'GFF_sha256': parent_identity['GFF_sha256']}}


def freeze_inputs(path, sources, *, engine="annevo"):
    """Freeze a subset of target species; missing rows leave their route unchanged."""
    verification = FreshDigestBatch(scoped_reads=True)
    frozen = _freeze_inputs(Path(path).resolve(), sources, engine, verification)
    try:
        verification.check()
    except OSError as error:
        raise ValueError('ANNEVO inputs changed during planning') from error
    return frozen


def _freeze_inputs(table, sources, engine, verification):
    if table.is_dir() and engine == 'oriongeno':
        # Automatic cohort discovery freezes only this cohort's completed tables.
        tables = [table / name / 'candidate_inputs.tsv' for name in sorted(sources)
                  if (table / name / 'candidate_inputs.tsv').is_file()]
        predictions, files = {}, {}
        for source_table in tables:
            part = _freeze_inputs(source_table.resolve(), sources, engine, verification)
            if set(predictions) & set(part['predictions']):
                raise ValueError('Duplicate OrionGeno species in native tables')
            predictions.update(part['predictions'])
            files.update(part['files'])
        # The automatic shared prediction directory can contain only another
        # cohort. Freeze this cohort's empty subset; missing native predictions
        # still allow existing-annotation UTR completion.
        return dict(table=str(table), tables=list(map(str, tables)), predictions=predictions, files=files)
    table_sha = verification.read([table])[str(table)]
    result, files = {}, {str(table): table_sha}
    with table.open(newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        native_fields = ['species', 'gff', 'receipt']
        scoped = engine == 'oriongeno' and reader.fieldnames == [*native_fields, 'parent_genome', 'parent_gff']
        if reader.fieldnames != native_fields and not scoped:
            raise ValueError('Prediction input TSV requires species, gff, receipt columns in that order')
        for row in reader:
            if None in row or any(not value for value in row.values()):
                raise ValueError('Incomplete ANNEVO input row')
            name = row['species']
            if name not in sources or name in result:
                raise ValueError('Unknown or duplicate ANNEVO target species: ' + name)
            locations = {}
            for role in reader.fieldnames[1:]:
                location = Path(row[role])
                locations[role] = str((location if location.is_absolute() else table.parent / location).resolve())
            source = sources[name]
            if scoped:
                identity = scoped_oriongeno_identity(**locations, genome=source['genome'],
                                                     genetic_code=source.get('genetic_code', 1),
                                                     verification=verification)
                files[locations['parent_gff']] = identity['parent_prediction']['GFF_sha256']
            else:
                genome = source['genome']
                genome_sha = verification.read([genome])[str(genome)]
                identity = prediction_identity(**locations, genome_sha256=genome_sha, genome=genome,
                                               genetic_code=source.get('genetic_code', 1), engine=engine,
                                               verification=verification)
            result[name] = {role: locations[role] for role in ('gff', 'receipt')} | {'identity': identity}
            files.update({locations['gff']: identity['GFF_sha256'], locations['receipt']: identity['receipt_sha256']})
    if not result:
        raise ValueError('ANNEVO input TSV contains no predictions')
    return {'table': str(table), 'predictions': result, 'files': files}


def verify_inputs(frozen, names=None, *, verification=None):
    if not frozen:
        return
    selected = frozen['predictions'] if names is None else {n: frozen['predictions'][n] for n in names if n in frozen['predictions']}
    paths = [*frozen.get('tables', [frozen['table']]), *(p[role] for p in selected.values() for role in ('gff', 'receipt'))]
    paths.extend(p['identity']['parent_prediction']['gff'] for p in selected.values()
                 if 'parent_prediction' in p.get('identity', {}))
    expected = {p: frozen['files'][p] for p in paths}
    if (verification.read(expected) if verification is not None else digest_paths(expected)) != expected:
        raise ValueError('Frozen ANNEVO candidate input changed')


def read_paths(path, genome, *, engine="annevo"):
    """Read native GFF relationships and zero-based CDS blocks without repair."""
    if engine == 'oriongeno':
        from transcript_utrs import load_models
        references = set(genome.references)
        result = []
        for model in load_models(path).values():
            seqid = model['seqid']
            if seqid not in references:
                raise ValueError('OrionGeno model outside target genome')
            length = genome.get_reference_length(seqid)
            if any(b > length for _, b in model['exons']):
                raise ValueError('OrionGeno model outside target genome')
            cds = sorted(model['cds'], reverse=model['strand'] == '-')
            if any(p not in {0, 1, 2} for _, _, p in cds):
                raise ValueError('OrionGeno CDS lacks phase')
            result.append(dict(native_transcript_id=model['id'], native_gene_id=model['gene'],
                               seqid=model['seqid'], strand=model['strand'], cds=cds,
                               start=min(b[0] for b in cds), end=max(b[1] for b in cds)))
        return result
    features, transcripts, cds = {}, {}, defaultdict(list)
    references = set(genome.references)
    with Path(path).open() as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\r\n').split('\t')
            if len(f) != 9 or f[2] not in {'gene', 'mRNA', 'exon', 'CDS'}:
                raise ValueError('Unsupported native ANNEVO GFF row: ' + str(number))
            parsed = parse_gff_attributes(f[8])
            if f[2] == 'gene' and parsed.get('Parent'):
                raise ValueError('ANNEVO gene has an unexpected parent')
            if any(len(parsed.get(key, ())) != 1 for key in ('ID',) + (() if f[2] == 'gene' else ('Parent',))):
                raise ValueError('ANNEVO GFF requires unique feature and parent identifiers')
            attrs = {key: values[0] for key, values in parsed.items() if len(values) == 1}
            identifier = attrs.get('ID')
            if not identifier or identifier in features:
                raise ValueError('Missing or duplicate ANNEVO feature ID')
            start, end = int(f[3]) - 1, int(f[4])
            if (f[0] not in references or f[6] not in {'+', '-'}
                    or not 0 <= start < end <= genome.get_reference_length(f[0])):
                raise ValueError('ANNEVO GFF feature outside target genome or unknown strand')
            features[identifier] = (f[2], f[0], start, end, f[6], attrs.get('Parent'))
            if f[2] == 'mRNA':
                transcripts[identifier] = {'native_transcript_id': identifier, 'native_gene_id': attrs.get('Parent'),
                                           'seqid': f[0], 'strand': f[6]}
            elif f[2] == 'CDS':
                if f[7] not in {'0', '1', '2'} or not attrs.get('Parent'):
                    raise ValueError('ANNEVO CDS lacks an explicit phase or parent')
                cds[attrs['Parent']].append([start, end, int(f[7])])
    for identifier, (kind, seqid, start, end, strand, parent) in features.items():
        if kind == 'gene':
            if parent:
                raise ValueError('ANNEVO gene has an unexpected parent')
            continue
        owner = features.get(parent)
        required = 'gene' if kind == 'mRNA' else 'mRNA'
        if not owner or owner[0] != required or owner[1] != seqid or owner[4] != strand or not owner[2] <= start < end <= owner[3]:
            raise ValueError('ANNEVO GFF has an invalid feature ownership relationship: ' + identifier)
    paths = []
    for identifier, transcript in transcripts.items():
        blocks = sorted(cds.get(identifier, []), reverse=transcript['strand'] == '-')
        if not blocks:
            raise ValueError('ANNEVO transcript has no coding path')
        ordered = sorted(blocks)
        if any(a[1] > b[0] for a, b in zip(ordered, ordered[1:], strict=False)):
            raise ValueError('ANNEVO coding blocks overlap')
        paths.append({**transcript, 'cds': blocks,
                      'start': min(b[0] for b in blocks), 'end': max(b[1] for b in blocks)})
    return paths


def _score_protein_batch(pairs):
    """Only strings cross the process boundary when the native library is absent."""
    return [pair_score({'protein': a}, {'protein': b}) for a, b in pairs]


def _native_scorer(kernel):
    """Reuse immutable exact scores only within this nomination, never evidence."""
    @lru_cache(maxsize=4096)
    def score(a, b):
        # Match gene_model_selection._protein, including exactly one terminal stop.
        x, y = a.upper().removesuffix('*'), b.upper().removesuffix('*')
        n, m = len(x), len(y)
        if (x != y and x.isascii() and y.isascii()
                and min(n, m) >= alignment_kernel.MIN_FAST_LENGTH
                and max(n, m) <= alignment_kernel.MAX_FAST_LENGTH and n * m <= 25_000_000):
            counts = alignment_kernel.buffer()
            status = kernel(x.encode('ascii'), n, y.encode('ascii'), m, counts)
            if status:
                raise ValueError(f'Native protein alignment failed for lengths {n} and {m} (status {status})')
            return alignment_kernel.score_counts(n, m, *counts)
        return pair_score({'protein': a}, {'protein': b})

    def batch(pairs):
        return [(score if len(a) + len(b) <= 4096 else score.__wrapped__)(a, b) for a, b in pairs]
    return batch


def _scored_pairs(pairs, cpus):
    """Bound work in flight and emit each donor and placement in input order."""
    kernel = alignment_kernel.compiled_kernel()
    score_batch = _native_scorer(kernel) if kernel is not None else _score_protein_batch
    batch_size = 64
    pairs = iter(pairs)
    initial = list(islice(pairs, max(512, cpus * batch_size))) if cpus > 1 else []
    remaining = chain(initial, pairs)
    if len(initial) < 512:
        for path, region, native, donor in remaining:
            yield path, region, score_batch([(native, donor)])[0]
        return
    # ctypes releases the GIL. Threads share the memo and never touch a genome
    # handle. The portable fallback still spawns processes to avoid the GIL.
    workers = min(cpus, (len(initial) + batch_size - 1) // batch_size)
    pool = (ThreadPoolExecutor(max_workers=workers) if kernel is not None else
            ProcessPoolExecutor(max_workers=workers, mp_context=get_context('spawn')))
    pending = deque()
    with pool:
        while batch := list(islice(remaining, batch_size)):
            future = pool.submit(score_batch, [(a, b) for _, _, a, b in batch])
            pending.append((batch, future))
            if len(pending) >= workers * 2:
                ready, result = pending.popleft()
                for (path, region, _, _), score in zip(ready, result.result(), strict=True):
                    yield path, region, score
        for ready, result in pending:
            for (path, region, _, _), score in zip(ready, result.result(), strict=True):
                yield path, region, score


def nominate(frozen, name, regions, proteins, genome, params, *, cpus=1, engine="annevo"):
    """Align only paths fully inside nominated windows to their actual donors."""
    if type(cpus) is not int or cpus < 1:
        raise ValueError('ANNEVO comparison CPUs must be a positive integer')
    if not frozen or name not in frozen['predictions']:
        return [], {'native_paths': 0, 'candidate_pairs': 0, 'proposals': []}
    verify_inputs(frozen, [name])
    prediction = frozen['predictions'][name]
    paths = read_paths(prediction['gff'], genome, engine=engine)
    tracks = defaultdict(list)
    for path in paths:
        tracks[path['seqid']].append(path)
    indexes = {}
    for seqid, rows in tracks.items():
        rows.sort(key=lambda p: (p['start'], p['end'], p['native_transcript_id']))
        indexes[seqid] = [p['start'] for p in rows], rows
    results, proposals, nominated, protein_cache = [], [], set(), {}
    cap = int(params.get('candidate_limit', 30))
    def candidate_pairs():
        for region in regions:
            # A whole-genome nomination cannot assign an ANNEVO hit to a locus.
            # Existing miniprot genomic placement supplies a bounded target span.
            if region.get('genome_only') and not region.get('annevo_bounded_placement'):
                continue
            starts, rows = indexes.get(region['seqid'], ([], []))
            hits = [p for p in rows[bisect.bisect_left(starts, region['start']):bisect.bisect_left(starts, region['end'])]
                    if p['end'] <= region['end']]
            if len(hits) > cap:
                proposals.append({'query': region['id'], 'reason': 'annevo_candidate_limit_exceeded', 'paths': len(hits)})
                continue
            for path in hits:
                nominated.add(path['native_transcript_id'])
                token = path['native_transcript_id']
                if token not in protein_cache:
                    sequence = ''.join(str(Seq(genome.fetch(path['seqid'], a, b)).reverse_complement())
                                       if path['strand'] == '-' else genome.fetch(path['seqid'], a, b)
                                       for a, b, _ in path['cds']).upper()
                    protein_cache[token] = str(Seq(sequence).translate()).removesuffix('*') if len(sequence) % 3 == 0 else ''
                donor = proteins[region['donor']][region['query']]
                yield path, region, protein_cache[token], donor
    for path, region, score in _scored_pairs(candidate_pairs(), cpus):
        alignment = score.as_dict()
        # Neither input supplies donor exon coordinates. Equal empty
        # junction lists are not evidence of conserved target splicing.
        # Retain the existing raw PairScore fields for saved-data readers,
        # while explicitly marking their missing structural input.
        alignment['junction_information_available'] = False
        alignment['score_basis'] = 'protein_only_without_donor_junctions'
        problems = []
        if score.bounded:
            problems.append(engine + '_alignment_bounded')
        if min(score.coverage_a, score.coverage_b) < params['minimum_coverage']:
            problems.append('low_reciprocal_coverage')
        evidence = {**region, engine: {**prediction['identity'],
                    'native_transcript_id': path['native_transcript_id'], 'native_gene_id': path['native_gene_id'],
                    'alignment': alignment}}
        results.append({'seqid': path['seqid'], 'strand': path['strand'], 'cds': [list(b) for b in path['cds']],
                        'query': region['id'], 'coverage': score.coverage_b, 'identity': score.identity,
                        'frameshift': False, 'evidence': evidence, 'search': engine + '_nominated_path',
                        engine + '_problems': problems})
    proposals.extend({'native_transcript_id': p['native_transcript_id'], 'reason': 'no_bounded_donor_nomination'}
                     for p in paths if p['native_transcript_id'] not in nominated)
    verify_inputs(frozen, [name])
    return results, {'native_paths': len(paths), 'candidate_pairs': len(results), 'proposals': proposals}


def gff_attributes(evidence):
    """Keep engine provenance distinct from independent donor-species support."""
    from urllib.parse import quote
    engines = [engine for engine in ('annevo', 'oriongeno') if any(r.get(engine) for r in evidence)]
    if not engines:
        return ''
    result = ';prediction_engine=' + ','.join(e.upper() if e == 'annevo' else 'OrionGeno' for e in engines)
    for engine in engines:
        ids = sorted({r[engine]['native_transcript_id'] for r in evidence if r.get(engine)})
        result += ';' + engine + '_native_transcripts=' + ','.join(quote(i, safe='._-:') for i in ids)
    return result


def confirm_transferred_structure(native_models, transferred):
    """Protein similarity alone does not corroborate a target exon chain.

    Require the same donor query's actual genomic mapping to retain every
    internal junction and compatible coding coordinates. Partial start/stop
    transfer can still corroborate internal structure. Another ANNEVO row
    cannot supply this check, and this never adds a donor species.
    """
    from rescue_coding_paths import coding_shape, compatible_paths
    def key(model):
        evidence = model.get('evidence', {})
        return (model.get('gene_id', evidence.get('target')), model.get('donor_species', evidence.get('donor')),
                model.get('donor_candidate', evidence.get('query')), model['seqid'], model['strand'])
    def junctions(model):
        ordered = sorted(model['cds'])
        return tuple((a[1], b[0]) for a, b in zip(ordered, ordered[1:], strict=False))
    def checked_support(model):
        donor, query = key(model)[1:3]
        return {**model, 'problems': [], 'support': [],
                'evidence': {**model.get('evidence', {}), 'donor': donor, 'query': query}}
    native_models = list(native_models)
    if not native_models:
        return
    needed = {key(model) for model in native_models}
    by_query = defaultdict(list)
    allowed = {'missing_start', 'missing_stop', 'unanchored_genome_search'}
    for model in transferred:
        if (not model.get('sequence') or not model.get('cds')
                or any(model.get('evidence', {}).get(e) for e in
                       ('annevo', 'oriongeno', 'retained_annotation_candidate'))
                or set(model.get('problems', ())) - allowed):
            continue
        query = key(model)
        if query in needed:
            by_query[query].append(model)
    junction_index = {}
    for model in native_models:
        engine = next(e for e in ('annevo', 'oriongeno') if model.get('evidence', {}).get(e))
        model['problems'] = [p for p in model['problems'] if p != engine + '_unconfirmed_coding_structure']
        whole_path = model.get('evidence', {}).get('genome_only')
        query = key(model)
        matches_by_query = by_query.get(query, ())
        if len(matches_by_query) < 2:
            # A lookup miss or a single transfer needs no junction index.
            same_junctions = (other for other in matches_by_query if junctions(other) == junctions(model))
        else:
            if query not in junction_index:
                groups = defaultdict(list)
                for other in matches_by_query:
                    groups[junctions(other)].append(other)
                junction_index[query] = groups
            same_junctions = junction_index[query].get(junctions(model), ())
        if whole_path:
            # An unanchored candidate requires a mapping of both termini.
            shape = coding_shape(model)
            same_junctions = (other for other in same_junctions if coding_shape(other) == shape
                              and not {'missing_start', 'missing_stop'}.intersection(other.get('problems', ())))
        support = None
        matches = []
        for other in same_junctions:
            if support is None:
                support = checked_support(model)
            if compatible_paths(support, checked_support(other)):
                matches.append(other)
        model['evidence'][engine]['genomic_structure_transfer'] = {
            'confirmed': bool(matches), 'counting_unit': 'same_donor_query_genomic_mapping',
            'scope': 'whole_coding_path' if whole_path else 'internal_junctions',
            'matching_paths': [{'query': row['query'], 'cds': row['cds']} for row in matches]}
        if not matches:
            model['problems'] = sorted(set(model['problems']) | {engine + '_unconfirmed_coding_structure'})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--engine', choices=['annevo', 'oriongeno'], default='annevo')
    parser.add_argument('--species', required=True)
    parser.add_argument('--genome', required=True, type=Path)
    parser.add_argument('--gff', required=True, type=Path)
    parser.add_argument('--receipt', required=True, type=Path)
    parser.add_argument('--genetic-code', type=int, default=1)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if not re.fullmatch('[A-Za-z0-9_.-]+', args.species):
        raise ValueError('Invalid species identifier')
    identity = prediction_identity(args.gff, args.receipt, digest(args.genome),
                                   genetic_code=args.genetic_code, genome=args.genome, engine=args.engine)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with exclusive_lock(args.output.with_suffix(args.output.suffix + '.lock')):
        with tempfile.NamedTemporaryFile(mode='w', dir=args.output.parent, newline='', delete=False) as stream:
            temporary = Path(stream.name)
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(['species', 'gff', 'receipt'])
            writer.writerow([args.species, str(args.gff.resolve()), str(args.receipt.resolve())])
            stream.flush()
            os.fsync(stream.fileno())
        try:
            if args.output.is_symlink() or (args.output.exists() and args.output.read_bytes() != temporary.read_bytes()):
                raise ValueError('ANNEVO candidate table already exists with different inputs')
            provenance = args.output.with_suffix(args.output.suffix + '.provenance.json')
            if provenance.is_symlink():
                raise ValueError('ANNEVO candidate provenance is redirected')
            if not provenance.exists() or json.loads(provenance.read_text()) != identity:
                atomic_json(provenance, identity)
            if not args.output.exists():
                temporary.replace(args.output)
        finally:
            temporary.unlink(missing_ok=True)


if __name__ == '__main__':
    main()
