"""Private, protein-only checks for native two-part splits."""

import csv
import re
from pathlib import Path

from Bio.Data import CodonTable
from Bio.Seq import Seq

if __package__:
    from .protein_evidence import ABSTENTIONS
    from .refinement_reverse_search import reverse_search as reverse_search
    from .rescue_homology_policy import homology_supported
else:
    from protein_evidence import ABSTENTIONS
    from refinement_reverse_search import reverse_search as reverse_search
    from rescue_homology_policy import homology_supported

ANCHORED = 'oriongeno_and_anchored_protein_boundaries'
BOUNDARY = 'oriongeno_and_protein_boundaries'
SHORT_PAIR = 'oriongeno_short_pair_reciprocal_boundaries_swissprot_omamer'
SHORT_PAIR_POLICY = {'route': SHORT_PAIR, 'minimum_identity': .70, 'minimum_coverage': .90, 'exact_terminal_residues': 6}
FIXED_DONOR = 'oriongeno_fixed_donor_reciprocal_split_swissprot_omamer'
PAIR_IDENTITY = .50
PAIR_COVERAGE = .90
WINDOW_COVERAGE = .80
FIXED_DONOR_POLICY = {'route': FIXED_DONOR, 'minimum_groups': 2, 'minimum_identity': PAIR_IDENTITY,
                      'minimum_paired_coverage': PAIR_COVERAGE, 'terminal_fraction': .05, 'terminal_limit': 10,
                      'minimum_reverse_coverage': .80, 'minimum_window_coverage': WINDOW_COVERAGE,
                      'forward_tie_minimum_groups': 3, 'withhold_largest_group': True}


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


def complete_products(candidate):
    """Require the native, stop-inclusive translations used for the architecture comparison."""
    if not native_pair(candidate):
        return False
    code = candidate['genetic_code']
    table = CodonTable.unambiguous_dna_by_id[code]
    for path, protein in zip(candidate['paths'], candidate['proteins'], strict=True):
        dna = path['sequence']
        if (path.get('problems') or len(dna) != 3 * (len(protein) + 1)
                or dna[:3] not in table.start_codons or (code == 1 and dna[:3] != 'ATG')
                or dna[-3:] not in table.stop_codons or not re.fullmatch('[ACGT]+', dna)
                or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+', protein)
                or str(Seq(dna[:-3]).translate(table=code)) != protein):
            return False
    return True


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


def donor_genes(donor, queries, positions, mapped):
    """A prepared ID map or catalog owner establishes identity independently of placement."""
    if len(set(queries)) != 2 or any(q in getattr(positions, 'duplicates', ()) for q in queries):
        return None
    owners = []
    for query in queries:
        locus = positions.get(query)
        owner = mapped.get((donor, query)) if mapped is not None else locus and locus[0]
        if not owner or owner == '.' or (locus and locus[0] not in (query, owner)):
            return None
        owners.append(owner)
    return owners if owners[0] != owners[1] else None


def distinct_copy_sets(donor, copies, positions, mapped, sequences):
    """Even an abstaining paralog must not alias the other half or a duplicate ID."""
    seen = set()
    for part in copies:
        for query in part:
            key = donor, query
            if (query in getattr(positions, 'duplicates', ()) or key in sequences and not sequences[key]):
                return False
            locus = positions.get(query)
            owner = mapped.get(key, locus and locus[0])
            if ((key in mapped or locus) and (not owner or owner == '.'
                    or locus and locus[0] not in (query, owner))):
                return False
            if query in seen or owner in seen:
                return False
            seen.add(query)
            if owner:
                seen.add(owner)
    return True


def terminal_proof(protein, subject, trace, end, *, allow_offset=False):
    """Replay BTOP on the actual two proteins, using zero-based, half-open bounds."""
    if not trace:
        return None
    btop, bounds = trace
    if not btop or not bounds or not subject or len(bounds) != 6:
        return None
    q, qe, qlen, s, se, slen = bounds
    if not (0 <= q < qe <= qlen == len(protein) and 0 <= s < se <= slen == len(subject)):
        return None
    if end not in ('C', 'N'):
        return None
    offsets = (qlen - qe, slen - se) if end == 'C' else (q, s)
    for offset, length in zip(offsets, (qlen, slen), strict=True):
        limit = min(FIXED_DONOR_POLICY['terminal_limit'], length * FIXED_DONOR_POLICY['terminal_fraction'])
        if offset > (limit if allow_offset else 0):
            return None
    # A substitution pairs two residues. An insertion in either sequence
    # interrupts the run even if every query position has a partner.
    cursor = paired = first = last = identical = gaps = 0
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
            identical += size
        else:
            a, b = btop_op
            if a == b or (a != '-' and (q >= qe or protein[q] != a)) or (b != '-' and (s >= se or subject[s] != b)):
                return None
            q += a != '-'
            s += b != '-'
            if '-' in btop_op:
                gap = True
                gaps += 1
                last = 0
                continue
            size = 1
        paired += size
        last += size
        if not gap:
            first += size
    if (cursor != len(btop) or q != qe or s != se or paired < PAIR_COVERAGE * max(qlen, slen)
            or (last if end == 'C' else first) < 6):
        return None
    query_end = protein[qe-6:qe] if end == 'C' else protein[bounds[0]:bounds[0]+6]
    subject_end = subject[se-6:se] if end == 'C' else subject[bounds[3]:bounds[3]+6]
    if not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{12}', query_end + subject_end):
        return None
    proof = {'end': end, 'query_residues': query_end, 'donor_residues': subject_end,
             'bounds': list(bounds), 'paired_residues': paired}
    if allow_offset:
        proof.update(query_offset=offsets[0], donor_offset=offsets[1], identity=identical / (paired + gaps))
    return proof


def reciprocal_exclusion(hit, owner, window, policy):
    """The donor must uniquely return to this part of the original fused locus."""
    if not hit:
        return 'missing_reverse_hit'
    if hit['source_gene_id'] != owner:
        return 'different_reverse_target'
    if (hit['other_locus_bitscore'] or 0) >= .95 * hit['bitscore']:
        return 'ambiguous_reverse_target'
    start, stop = hit['target_interval']
    if (not window or sum(start <= i < stop for i in window) < WINDOW_COVERAGE * len(window)
            or not homology_supported(hit['donor_coverage'], hit['identity'], policy)):
        return 'insufficient_reverse_homology'
    return None


def _short_anchor(pair):
    return pair['consecutive'] and pair['gap_bases'] <= 10_000


def _short_pair_exclusion(candidate, pair):
    """Additional checks after both ordinary terminal and reciprocal proofs."""
    if pair['gap_bases'] is None:
        return 'incompatible_pair_order'
    if _short_anchor(pair) and pair['relative_locus'] != 'inside':
        return 'missing_verified_short_pair'
    first, second = pair['first'], pair['second']
    coverage = SHORT_PAIR_POLICY['minimum_coverage']
    identity = SHORT_PAIR_POLICY['minimum_identity']
    for hit, window in zip((first, second), candidate['source_windows'], strict=True):
        proof, reverse = hit['terminal_alignment'], hit['reverse_hit']
        if (min(hit['identity'], reverse['identity']) < identity
                or min(hit['coverage'], hit['paired_coverage'], reverse['donor_coverage']) < coverage):
            return 'insufficient_short_pair_homology'
        if (len(proof['query_residues']) != SHORT_PAIR_POLICY['exact_terminal_residues']
                or proof['query_residues'] != proof['donor_residues']):
            return 'nonidentical_split_terminus'
        start, stop = reverse['target_interval']
        if (not 0 <= start < stop <= len(candidate['source_protein'])
                or sum(start <= i < stop for i in window) < coverage * len(window)):
            return 'insufficient_reverse_window'
    a, b = first['reverse_hit'], second['reverse_hit']
    left, right = candidate['source_windows']
    if (not a.get('target_locus') or a['target_locus'] != b.get('target_locus')
            or not max(left) < a['target_interval'][1] <= b['target_interval'][0] <= min(right)):
        return 'incompatible_reverse_pair'
    return None


def ordered_windows(candidate):
    left, right = candidate['source_windows']
    return (bool(left) and bool(right)
            and 0 <= min(left) <= max(left) < min(right) <= max(right) < len(candidate['source_protein']))


def _ordered_returns(candidate, pair):
    a, b = pair['first']['reverse_hit'], pair['second']['reverse_hit']
    left, right = a['target_interval'], b['target_interval']
    return (a.get('target_locus') and a['target_locus'] == b.get('target_locus')
            and a['target_locus'] == candidate.get('target_locus', a['target_locus'])
            and 0 <= left[0] < left[1] <= right[0] < right[1] <= len(candidate['source_protein']))


def fixed_pair_order(pair):
    """Display stronger reciprocal pairs first. Placement only breaks protein ties."""
    hits = pair['first'], pair['second']
    identity = min(min(h['identity'], h['reverse_hit']['identity']) for h in hits)
    coverage = min(min(h['paired_coverage'], h['reverse_hit']['donor_coverage']) for h in hits)
    return (-identity, -coverage, pair['relative_locus'] != 'inside', not _short_anchor(pair), pair['species'])


def reciprocal_votes(candidate, audit, reverse, policy, *, short_pair=False, fixed_donor=False):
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
            elif fixed_donor:
                start, stop = hit['target_interval']
                pair[part]['source_window_coverage'] = sum(start <= i < stop for i in window) / len(window)
        if donor in excluded:
            continue
        if fixed_donor:
            if not _ordered_returns(candidate, pair):
                excluded[donor] = 'incompatible_reverse_pair'
                continue
            pair['pair_role'] = 'reciprocal_pair'
        elif short_pair:
            if reason := _short_pair_exclusion(candidate, pair):
                excluded[donor] = reason
                continue
            pair['pair_role'] = 'anchor' if _short_anchor(pair) else 'corroboration'
        else:
            pair['pair_role'] = 'anchor' if pair['relative_locus'] == 'inside' else 'protein_only'
        votes[donor] = pair
    return votes


def fixed_donor_exclusion(audit, votes, groups):
    """Apply the same panel vetoes and independence test before and after reverse search."""
    excluded = audit['excluded_donors']
    ties = audit.get('forward_copy_ties', {})
    if (any(reason not in ABSTENTIONS and not (d in ties and reason == 'ambiguous_protein_hit')
            for d, reason in excluded.items())
            or any(excluded.get(d) != 'ambiguous_protein_hit' for d in ties)
            or votes.keys() != audit['checked_pairs'].keys() - excluded.keys()):
        return 'conflicting_panel_evidence'
    members = [d for group in groups for d in group]
    if (not all(groups) or len(votes) < audit['minimum_species'] or len(groups) < audit['minimum_groups']
            or len(members) != len(set(members)) or set(members) != votes.keys()):
        return 'insufficient_independent_reciprocal_pairs'
    if ties:
        audit['votes_without_largest_group'] = len(votes) - max(map(len, groups))
        if (len(groups) < FIXED_DONOR_POLICY['forward_tie_minimum_groups']
                or audit['votes_without_largest_group'] < audit['minimum_species']):
            return 'insufficient_independent_reciprocal_pairs'
    return None


def short_pair_decision(record, audit, votes, groups):
    """Recount the single original short anchor and independently returning pairs."""
    fallback = record['fallback']
    checked, excluded = audit['checked_pairs'], audit['excluded_donors']
    anchors = [d for d, pair in votes.items() if _short_anchor(pair)]
    inside = [d for d, pair in votes.items() if pair['relative_locus'] == 'inside']
    members = [d for group in groups for d in group]
    minimum = max(2, record['minimum_species'])
    if (record['reason'] not in ('insufficient_collinear_donor_species', 'split_support_on_one_sister_branch')
            or fallback['reason'] != 'missing_flanked_pair'
            or record['protein_evidence']['reason'] != 'concordant_split'
            or record['protein_evidence']['conflicts']
            or record.get('fusion_annotation_support') or record.get('off_locus_fusion_donors')
            or record.get('ambiguous_donor_species') or set(excluded.values()) - ABSTENTIONS
            or votes.keys() != checked.keys() - excluded.keys()
            or any(p['relative_locus'] not in ('inside', 'absent') for p in votes.values())):
        reason = 'conflicting_panel_evidence'
    elif len(anchors) != 1 or anchors != fallback['anchor_species'] or anchors[0] not in inside:
        reason = 'missing_verified_short_pair'
    elif (not all(groups) or len(members) != len(set(members)) or set(members) != votes.keys()
          or len(groups) < 2 or len(votes) < minimum):
        reason = 'insufficient_independent_reciprocal_pairs'
    else:
        reason = 'supported_split'
    return {'route': SHORT_PAIR, 'reason': reason, 'minimum_species': minimum, 'minimum_groups': 2,
            'support_groups': groups, 'inside_species': inside, 'anchor_species': anchors}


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
