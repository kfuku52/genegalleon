"""Private, protein-only checks for native two-part splits."""

import csv
import re
from pathlib import Path

if __package__:
    from .refinement_reverse_search import reverse_search as reverse_search
    from .rescue_homology_policy import homology_supported
else:
    from refinement_reverse_search import reverse_search as reverse_search
    from rescue_homology_policy import homology_supported

ANCHORED = 'oriongeno_and_anchored_protein_boundaries'
BOUNDARY = 'oriongeno_and_protein_boundaries'


def mode_key(mode):
    """Leave the production effective receipt unchanged."""
    if mode not in ('default', 'anchored', 'boundary'):
        raise ValueError('protein_boundary_mode must be default, anchored or boundary')
    return {} if mode == 'default' else {'protein_boundary_mode': mode}


def native_pair(candidate):
    paths = candidate.get('paths', ())
    return ('projection_paths' not in candidate and candidate.get('owner') and candidate.get('genetic_code')
            and len(paths) == len(candidate['proteins']) == 2
            and all(p.get('native_gene_id') and p.get('native_transcript_id') and p.get('sequence')
                    and 'projection_queries' not in p for p in paths)
            and paths[0]['native_gene_id'] != paths[1]['native_gene_id']
            and paths[0]['native_transcript_id'] != paths[1]['native_transcript_id'])


def donor_records(wanted, proteins, id_maps):
    """Resolve only the requested subjects, reading each frozen donor once."""
    sequences, loci = {}, {}
    for donor, identifiers in wanted.items():
        for identifier, protein in proteins(donor):
            if identifier in identifiers:
                key = donor, identifier
                sequences[key] = None if key in sequences else protein
        if donor in id_maps:
            with Path(id_maps[donor]).open() as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    key = donor, row['jcvi_id']
                    if row['status'] == 'selected' and key[1] in identifiers:
                        loci[key] = None if key in loci else row['locus_id']
    return sequences, loci


def distinct_loci(donor, queries, positions, mapped):
    a, b = queries
    if any(q not in positions or q in getattr(positions, 'duplicates', ()) for q in queries):
        return False
    left, right = positions[a], positions[b]
    for owner, chrom, strand, start, end in (left, right):
        if not owner or owner == '.' or not chrom or chrom == '.' or strand not in ('+', '-') or not 0 <= start < end:
            return False
    if mapped is not None:
        owners = [mapped.get((donor, q)) for q in queries]
        if not all(owners) or '.' in owners or owners[0] == owners[1]:
            return False
    return (left[0] != right[0] and
            (left[1] != right[1] or left[4] <= right[3] or right[4] <= left[3]))


def terminal_proof(protein, subject, trace, end):
    """Replay BTOP on the actual two proteins, using zero-based, half-open bounds."""
    if not trace:
        return None
    btop, bounds = trace
    if not btop or not bounds or not subject or len(bounds) != 6:
        return None
    q, qe, qlen, s, se, slen = bounds
    if not (0 <= q < qe <= qlen == len(protein) and 0 <= s < se <= slen == len(subject)):
        return None
    if end == 'C':
        if qe != qlen or se != slen:
            return None
    elif end != 'N' or q or s:
        return None
    # A substitution pairs two residues. An insertion in either sequence
    # interrupts the run even if every query position has a partner.
    cursor = paired = first = last = 0
    gap = False
    for match in re.finditer(r'[0-9]+|[A-Z-]{2}', btop):
        if match.start() != cursor:
            return None
        cursor = match.end()
        btop_op = match.group()
        if btop_op.isdigit():
            size = int(btop_op)
            if q + size > qe or s + size > se or protein[q:q+size] != subject[s:s+size]:
                return None
            q += size
            s += size
        else:
            a, b = btop_op
            if a == b or (a != '-' and (q >= qe or protein[q] != a)) or (b != '-' and (s >= se or subject[s] != b)):
                return None
            q += a != '-'
            s += b != '-'
            if '-' in btop_op:
                gap = True
                last = 0
                continue
            size = 1
        paired += size
        last += size
        if not gap:
            first += size
    if (cursor != len(btop) or q != qe or s != se or paired < .90 * max(qlen, slen)
            or (last if end == 'C' else first) < 6):
        return None
    edge = slice(-6, None) if end == 'C' else slice(6)
    query_end, subject_end = protein[edge], subject[edge]
    if not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{12}', query_end + subject_end):
        return None
    return dict(end=end, query_residues=query_end, donor_residues=subject_end,
                bounds=list(bounds), paired_residues=paired)


def reciprocal_exclusion(hit, owner, window, policy):
    """The donor must uniquely return to this part of the original fused locus."""
    if not hit:
        return 'missing_reverse_hit'
    if hit['source_gene_id'] != owner:
        return 'different_reverse_target'
    if (hit['other_locus_bitscore'] or 0) >= .95 * hit['bitscore']:
        return 'ambiguous_reverse_target'
    start, stop = hit['target_interval']
    if (not window or sum(start <= i < stop for i in window) < .80 * len(window)
            or not homology_supported(hit['donor_coverage'], hit['identity'], policy)):
        return 'insufficient_reverse_homology'
    return None


def reciprocal_votes(candidate, audit, reverse, policy):
    """Check both returns, preserving forward exclusions even when a query was searched for another split."""
    votes = {}
    excluded = audit['excluded_donors']
    for donor, pair in audit['checked_pairs'].items():
        if donor in excluded:
            continue
        for part, window in zip(('first', 'second'), candidate['source_windows'], strict=True):
            hit = reverse.get((donor, pair[part]['query']))
            pair[part]['reverse_hit'] = hit
            if reason := reciprocal_exclusion(hit, candidate['owner'], window, policy):
                pair[part]['reverse_exclusion'] = reason
                excluded.setdefault(donor, reason)
        if donor not in excluded:
            pair['pair_role'] = 'anchor' if pair['relative_locus'] == 'inside' else 'protein_only'
            votes[donor] = pair
    return votes


def route_decision(mode, votes, groups, minimum, flank_evidence):
    """Count only complete pairs on disjoint, known sister branches."""
    inside = [d for d, pair in votes.items() if pair['relative_locus'] == 'inside']
    if mode not in ('anchored', 'boundary'):
        raise ValueError('Protein boundary route is disabled')
    anchored = bool(inside) or mode == 'anchored'
    required = 2 if anchored else 3
    members = [d for group in groups for d in group]
    if not inside and (anchored or flank_evidence):
        reason = 'missing_inside_boundary_pair'
    elif not all(groups) or len(members) != len(set(members)) or set(members) != votes.keys():
        reason = 'unresolved_sister_groups'
    elif len(votes) < minimum:
        reason = 'insufficient_boundary_species'
    elif len(groups) < required:
        reason = 'insufficient_boundary_groups'
    else:
        reason = 'supported_split'
    return dict(route=ANCHORED if anchored else BOUNDARY, mode=mode, reason=reason,
                inside_species=inside, minimum_species=minimum, minimum_groups=required, support_groups=groups,
                flank_evidence=flank_evidence)
