"""Bounded architecture nominations from existing comparisons and validated projections."""
import hashlib
from collections import defaultdict
from itertools import combinations

try:
    from rescue_coding_paths import coding_shape
except ImportError:
    from .rescue_coding_paths import coding_shape


PUBLICATION = 'architecture_projections.json'
PLACEMENT = {'overlap_existing_annotation', 'unanchored_genome_search', 'outside_expected_synteny_interval'}
ORDINARY_SEARCHES = ('synteny_interval', 'genome_fallback', 'model_repair')


def _positions(path):
    result = {}
    with path.open() as handle:
        for line in handle:
            chrom, start, end, identifier, _, strand = line.rstrip().split('\t')
            result[identifier] = chrom, strand, int(start), int(end)
    return result


def _ordered(first, second, maximum):
    if not first or not second or first[:2] != second[:2] or first[1] not in ('+', '-'):
        return False
    gap = second[2] - first[3] if first[1] == '+' else first[2] - second[3]
    return 0 <= gap <= maximum


def _offer(ranks, short, long, score):
    """Keep the best scores for two distinct partners, highest first."""
    best = ranks.get(short)
    if best is None:
        ranks[short] = long, score, None, 0.
        return
    first, top, second, runner_up = best
    if score <= runner_up:
        return
    if long == first:
        if score > top:
            ranks[short] = first, score, second, runner_up
    elif score > top:
        ranks[short] = long, score, first, top
    else:
        ranks[short] = first, top, long, score


def _has_rival(best, long, score):
    first, top, _, runner_up = best
    return (runner_up if first == long else top) >= .95 * score


def complementary_targets(path, target_first, target_lengths, donor_lengths, target_bed,
                          donor_bed, loci, donor, params, counts):
    """Read validated LAST columns, keeping only bounded short-to-long matches.

    The two directions are deliberately independent of reciprocal correspondence.
    A fusion has two partners by definition. Only ambiguity on the short side
    or multiple plausible pairs makes a projection uninformative as a vote.
    """
    hits = defaultdict(dict)
    target_ranks, donor_ranks = {}, {}
    target_col, donor_col = (0, 1) if target_first else (1, 0)
    minimum_identity = max(.50, params['minimum_identity'])
    max_target_fragment = .90 * max(donor_lengths.values(), default=0)
    max_donor_fragment = .90 * max(target_lengths.values(), default=0)
    with path.open() as handle:
        for line in handle:
            fields = line.split()
            if not fields or line[0] == '#':
                continue
            a, b = fields[target_col], fields[donor_col]
            la, lb = target_lengths[a], donor_lengths[b]
            # Even a weak or wrong-length match can compete with another row.
            # Skip ranking only proteins that can never be the short partner.
            target_short = 15 <= la <= max_target_fragment
            donor_short = 100 <= lb <= max_donor_fragment
            if not target_short and not donor_short:
                continue
            score = float(fields[11])
            if target_short:
                _offer(target_ranks, a, b, score)
            if donor_short:
                _offer(donor_ranks, b, a, score)
            fission = la > lb
            if fission:
                if not donor_short or lb > .90 * la:
                    continue
            else:
                if not target_short or la > .90 * lb:
                    continue
                a, b, la, lb = b, a, lb, la
            long_col, short_col = (6, 8) if fission == target_first else (8, 6)
            if (float(fields[2]) / 100 < minimum_identity or
                    int(fields[short_col + 1]) - int(fields[short_col]) + 1 < .80 * lb):
                counts['weak_fragment_alignment'] += 1
                continue
            start, end = int(fields[long_col]) - 1, int(fields[long_col + 1])
            if end - start < (.10 if fission else .20) * la:
                counts['weak_fragment_alignment'] += 1
                continue
            group = hits[fission, a]
            if len(group) <= 8 and (b not in group or score > group[b][2]):
                group[b] = (start, end, score)
    beds = {}
    for (fission, long), group in sorted(hits.items()):
        if len(group) < 2:
            continue
        if len(group) > 8:
            counts['excess_fragment_partners'] += 1
            continue
        if fission not in beds:
            beds[fission] = _positions(donor_bed if fission else target_bed)
        positions = beds[fission]
        ranks = donor_ranks if fission else target_ranks
        length = (target_lengths if fission else donor_lengths)[long]
        pairs = []
        for left, right in combinations(sorted(group, key=lambda key: (group[key], key)), 2):
            a, b, _ = group[left]
            c, d, _ = group[right]
            # LAST hits may share one terminal residue for nomination only.
            overlap = max(0, b - c)
            covered = (b - a) + (d - c) - overlap
            if a >= c or b >= d or overlap > 1 or covered < (.85 if fission else .75) * length:
                counts['noncomplementary_fragments'] += 1
                continue
            if not _ordered(positions.get(left), positions.get(right), 100_000 if fission else params['max_interval']):
                counts['noncollinear_fragments'] += 1
                continue
            pairs.append((left, right))
        for pair in pairs:
            owners = tuple(loci.get(key) for key in ((long,) if fission else pair))
            if not all(owners) or len(set(owners)) != len(owners):
                counts['ambiguous_source_owner'] += 1
                continue
            ambiguous = len(pairs) > 1 or any(_has_rival(ranks[key], long, group[key][2]) for key in pair)
            if ambiguous:
                counts['ambiguous_projection'] += 1
            for query in (pair if fission else (long,)):
                yield owners, donor, query, ambiguous


def target_identity(row):
    """A single-source window cannot prove coverage of a wider merge window."""
    owners = tuple(row.get('architecture_owners', [row['gene_id']]))
    return row['species'], owners, row['donor'], row['query']


def add_targets(targets, species, nominations, counts):
    """Require replication to spend a search window. This is not admission."""
    indexed = {target_identity(row): row for row in targets}
    for owners, group in sorted(nominations.items()):
        if len({donor for donor, _ in group}) < 2:
            counts['unreplicated_architecture'] += 1
            continue
        for (donor, query), ambiguous in sorted(group.items()):
            key = species, owners, donor, query
            if key not in indexed:
                indexed[key] = dict(species=species, gene_id=owners[0], donor=donor, query=query)
                targets.append(indexed[key])
            row = indexed[key]
            row['architecture_owners'] = list(owners)
            if ambiguous:
                row['ambiguous_projection'] = True
            counts['fission_queries' if len(owners) == 1 else 'merge_queries'] += 1
    return targets


def projection_support(evidence, metrics):
    if (not evidence.get('donor') or not evidence.get('query')
            or any(evidence.get(flag) for flag in ('annevo', 'oriongeno', 'boundary_candidate',
                                                  'retained_annotation_candidate'))
            or not {'coverage', 'identity', 'problems'} <= metrics.keys()
            or set(metrics['problems']) - PLACEMENT or metrics.get('frameshift')):
        return None
    hit = {key: evidence[key] for key in ('donor', 'query', 'ambiguous_projection') if key in evidence}
    return dict(hit, coverage=metrics['coverage'], identity=metrics['identity'], flags=sorted(metrics['problems']))


def merge_projection_origin(model):
    """Derive provenance from the validated search and its actual target, including on replay."""
    evidence = model['evidence']
    if 'architecture_owners' in evidence:
        return 'architecture'
    search = model.get('search')
    if search == 'model_repair' and evidence.get('gene_id') not in model['revision_owner_ids']:
        return 'unknown'
    return search if search in ORDINARY_SEARCHES else 'unknown'


def fission_paths(models, species, ownership=None, *, counts=None):
    """Group complete single-owner pieces. Older revision stores group evidence too."""
    groups = defaultdict(dict)
    for model in models:
        owners = model.get('revision_owner_ids', ())
        if (len(owners) != 1 or not model.get('sequence') or not model.get('cds')
                or model.get('search') not in (None, 'synteny_interval', 'genome_fallback', 'model_repair')
                or model.get('frameshift') or set(model['problems']) - PLACEMENT):
            continue
        owner = owners[0]
        shape = coding_shape(model)
        if ownership is not None:
            existing = ownership.overlapping(model)
            if (len(existing) != 1 or existing[0]['gene_id'] != owner
                    or existing[0]['strand'] != model['strand'] or len(existing[0].get('cds', ())) < 2):
                continue
            source = existing[0]['cds']
            if len(model['sequence']) >= sum(b - a for a, b in source):
                continue
        evidence = [(model.get('evidence', {}), model)]
        evidence.extend((hit, hit.get('alignment', {})) for hit in model.get('support', ()))
        checksum = hashlib.sha256(model['sequence'].encode()).hexdigest()
        for origin, metrics in evidence:
            hit = projection_support(origin, metrics)
            if not hit or hit['donor'] == species:
                continue
            row = groups[owner].setdefault(shape, {
                'source_gene_id': owner, 'seqid': model['seqid'], 'strand': model['strand'],
                'cds': model['cds'], 'cds_sha256': checksum, 'support': []})
            if row['cds_sha256'] != checksum:
                raise ValueError('Inconsistent CDS for projected split: ' + owner)
            if hit not in row['support']:
                row['support'].append(hit)
    rows = []
    for owner, paths in sorted(groups.items()):
        if len(paths) < 2:
            if counts is not None:
                counts['single_projected_piece'] += 1
            continue
        for _, row in sorted(paths.items()):
            row['support'].sort(key=lambda h: (h['donor'], h['query'], -h['coverage'], -h['identity']))
            rows.append(row)
    return rows


def mark_copy_conflicts(rows):
    """A protein projected at different source loci cannot vote at either."""
    owners_by_donor = defaultdict(dict)
    conflicts = False
    for row in rows:
        owners = ((row['source_gene_id'],) if 'source_gene_id' in row else
                  tuple(sorted(o['gene_id'] for o in row['owner_overlap'])))
        for hit in row['support']:
            queries = owners_by_donor[hit['donor']]
            query = hit['query']
            if hit.get('ambiguous_projection') or queries.setdefault(query, owners) != owners:
                queries[query] = None
                conflicts = True
    if conflicts:
        for row in rows:
            for hit in row['support']:
                if owners_by_donor[hit['donor']][hit['query']] is None:
                    hit['ambiguous_projection'] = True
