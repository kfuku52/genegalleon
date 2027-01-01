"""rRNA evidence boundaries for genomic rescue and a shared donor panel."""

import csv
import hashlib
import json
from pathlib import Path

if __package__:
    from . import rrna_screen as rna
    from .shared_namespace_lock import parent_exclusive_owner
else:
    import rrna_screen as rna
    from shared_namespace_lock import parent_exclusive_owner


def separate(root, paths):
    root = Path(root).resolve()
    for subdir in ('prepared', 'rescued', 'miniprot_predictions', 'synteny', 'augmented', 'oriongeno_scores', '.locks', '.plan.lock', 'plan.json'):
        if (root / subdir).is_symlink():
            raise ValueError('Unsafe rRNA output directory: ' + str(root / subdir))
    for path in paths:
        name = Path(path).absolute()
        if any(p == root or root in p.parents for p in (name, name.resolve())):
            raise ValueError(f'Keep rRNA, sources and working directories separate: {name}')


def configure(root, args):
    path = getattr(args, 'rrna_reference', None)
    if not path:
        return None
    if getattr(args, 'gemoma_jar', None):
        raise ValueError('GeMoMa requires unscreened donor GFFs. Disable it for rRNA screening.')
    separate(root, [path])
    # The entrypoint locks a fresh directory before planning. Ignore only
    # the launcher's own empty lock file and its active namespace.
    if root.exists() and not (root / 'plan.json').is_file():
        allowed = set()
        lock = root / '.array-phase.lock'
        if (not lock.is_symlink() and lock.is_file() and lock.stat().st_size == 0
                and parent_exclusive_owner(lock)):
            allowed.update((lock, lock.with_name(lock.name + '.namespace-v1')))
        if any(p not in allowed and (p.name != '.plan.lock' or not p.is_file()) for p in root.iterdir()):
            raise ValueError('Choose an empty output directory for rRNA screening')
    return {**rna.reference(path), 'integration': rna.checksum(__file__)}


def validate(request):
    if 'rrna' not in request:
        return
    spec = request['rrna']
    if (not spec or request['files'].get(spec['file']) != spec['digest']
            or spec['integration'] != rna.checksum(__file__)):
        raise ValueError('Incomplete or stale rRNA plan')
    rna.verify(spec)


def check_panel(directory, spec):
    files = json.loads((directory / 'receipt.json').read_bytes())['files']
    required = {f'rrna_{part}.{ext}' for part in ('anchors', 'input', 'corrected') for ext in ('tsv', 'json')}
    if not required <= files.keys():
        raise ValueError('Unverified rRNA audit for ' + directory.name)
    info = json.loads((directory / 'rrna_anchors.json').read_bytes())
    if info['reference'] != spec:
        raise ValueError('Incompatible donor rRNA audit for ' + directory.name)


def anchors(spec, directory, supplied, normalised, proteins, *, cpus=1):
    """Only remove entries from the evidence view, never rewrite the input annotation."""
    pair = rna.ScreenPair()
    hits = rna.screen(spec, supplied.items(), directory / 'rrna_input.tsv', pair=pair, cpus=cpus)
    repaired = ((key, record['sequence']) for key, record in normalised.items())
    hits.update(rna.screen(spec, repaired, directory / 'rrna_corrected.tsv', pair=pair, cpus=cpus))
    blocked = proteins.keys() & hits.keys()
    with (directory / 'rrna_anchors.tsv').open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(rna.COLUMNS)
        writer.writerows(hits[key] for key in sorted(blocked))
    summary = dict(reference=spec, checked=len(proteins), withheld=len(blocked))
    (directory / 'rrna_anchors.json').write_text(json.dumps(summary, sort_keys=True) + '\n')
    return dict.fromkeys(blocked, rna.HOLD)


def classify(spec, models, report, *, pair=None, cpus=1):
    """A CDS can have many alignments. Screen one copy and flag every matching path."""
    if spec is None:
        return
    groups = {}
    for model in models:
        if not model.get('sequence') or set(model['problems']) - {
            'overlap_existing_annotation', 'unanchored_genome_search', 'outside_expected_synteny_interval',
            'low_coverage', 'low_identity'
        }:
            continue
        groups.setdefault(model['sequence'], []).append(model)
    ids = {hashlib.sha256(seq.encode()).hexdigest(): seq for seq in groups}
    hits = rna.screen(spec, ids.items(), report, pair=pair, cpus=cpus)
    with Path(report).with_suffix('.paths.tsv').open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(('query_id', 'donor', 'donor_query', 'query', 'native_transcript_id', 'seqid', 'strand', 'cds'))
        for key in hits:
            for model in groups[ids[key]]:
                model['problems'] = [*model['problems'], rna.HOLD]
                evidence = model.get('evidence', {})
                writer.writerow((key, evidence.get('donor'), evidence.get('query'), model.get('query'),
                                 model.get('native_transcript_id'), model.get('seqid'), model.get('strand'),
                                 json.dumps(model.get('cds', []), separators=(',', ':'))))


def donor_catalog(request, name, catalog, directory, *, cpus=1):
    """Reconstructed isoforms can differ from the screened anchor FASTA."""
    blocked = set()
    for path in request['rrna_reports'][name]:
        with Path(path).open(newline='') as f:
            blocked.update(row['query_id'] for row in csv.DictReader(f, delimiter='\t'))
    entries = ((c['candidate_id'], c['cds']) for locus in catalog['loci']
               for c in locus['candidates'] if c['cds'])
    hits = rna.screen(request['rrna'], entries, directory / 'rrna_isoforms.tsv', cpus=cpus)
    withheld, kept = [], []
    for locus in catalog['loci']:
        eligible = []
        for c in locus['candidates']:
            source_ids = set(c['source_fasta_ids'])
            source_ids.update(e['source_fasta_id'] for e in c.get('source_coding_path_evidence', ()))
            key = c['candidate_id']
            if key not in hits and not source_ids & blocked:
                eligible.append(c)
                continue
            withheld.append(key)
            for field in ('baseline_candidate_id', 'source_baseline_candidate_id', 'source_baseline_coding_candidate_id'):
                if locus.get(field) == key:
                    locus.pop(field)
                    locus.pop('source_baseline_basis', None)
        if eligible:
            locus['candidates'] = eligible
            kept.append(locus)
        else:
            catalog.setdefault('withheld_rrna_loci', []).append(locus['gene_id'])
            catalog['excluded_loci'].append({**locus, 'exclusion_reason': rna.HOLD})
    if not withheld:
        return
    if not kept:
        raise ValueError('No remaining fixed donor loci for ' + name)
    catalog['loci'] = kept
    catalog['withheld_rrna_candidates'] = withheld
    candidates = [c for gene in kept for c in gene['candidates']]
    excluded = catalog['excluded_loci']
    catalog['summary'].update(loci=len(kept), candidates=len(candidates),
                              usable_candidates=sum(c['quality']['usable'] for c in candidates),
                              coding_paths=len({c['coding_key'] for c in candidates}),
                              rescue_alternative_coding_paths=sum(bool(c.get('rescue_alternative_coding_path'))
                                                                 for c in candidates),
                              excluded_loci=len(excluded),
                              excluded_candidates=sum(len(g['candidates']) for g in excluded))


def final_check(spec, accepted, folder, *, cpus=1):
    """Publication must agree with the worker store and every alternate path."""
    def entries():
        for primary in accepted:
            for model in (primary, *primary.get('alternative_coding_paths', ())):
                yield model['model_id'], model['sequence']

    bad = rna.screen(spec, entries(), folder / 'published.tsv', cpus=cpus)
    if bad:
        raise ValueError('Rebuild rescue worker containing rRNA-like path ' + next(iter(bad)))
