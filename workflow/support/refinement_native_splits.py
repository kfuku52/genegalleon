"""Use native coding paths and cross-species evidence to resolve locus boundaries."""
import csv
import hashlib
import io
import re
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import combinations, groupby, pairwise
from operator import itemgetter
from pathlib import Path

from Bio import Phylo
from Bio.Seq import Seq

try:
    import protein_evidence as protein_policy
    import refinement_protein_boundaries as boundaries
    import refinement_split_busco as busco
    from fasta_sequence_store import fasta_records
    from gene_model_store import iter_loci
    from rescue_architecture import ORDINARY_SEARCHES, _has_rival, _offer
    from rescue_boundary_revalidation import _junction, _phases
    from rescue_coding_paths import OwnershipIndex, coding_overlap, coding_shape
    from rescue_gene_models import run, validate_model
    from rescue_homology_policy import homology_supported
except ImportError:
    from . import protein_evidence as protein_policy
    from . import refinement_protein_boundaries as boundaries
    from . import refinement_split_busco as busco
    from .fasta_sequence_store import fasta_records
    from .gene_model_store import iter_loci
    from .rescue_architecture import ORDINARY_SEARCHES, _has_rival, _offer
    from .rescue_boundary_revalidation import _junction, _phases
    from .rescue_coding_paths import OwnershipIndex, coding_overlap, coding_shape
    from .rescue_gene_models import run, validate_model
    from .rescue_homology_policy import homology_supported


SEQUENCE_MERGE_POLICY = {'route': 'cross_junction_donor_proteins_swissprot_omamer',
                         'minimum_species': 3, 'minimum_groups': 2,
                         'forward_tie_minimum_groups': 3, 'withhold_largest_group': True,
                         'discordant_top_ids': 'require_fusion_on_all_raw_near_best_copies',
                         'copy_proof_scope': 'all_ambiguous_donors_with_joined_tie_in_candidate',
                         'minimum_identity': .50, 'minimum_paired_coverage': .90}


def complete_source_orf(model):
    quality = model['quality']
    return quality['valid_orf'] or (quality.get('usable') and quality.get('has_start')
            and quality.get('has_stop') and not quality.get('translation_offset')
            and not quality.get('incomplete_codon'))


def _withhold_start(candidate, audit):
    """Only the complementary routes require an ATG in the standard code."""
    if candidate.get('genetic_code') == 1:
        paths = candidate['paths'] if 'paths' in candidate else (candidate['checked'],)
        starts = [path['sequence'][:3] for path in paths]
        if any(codon != 'ATG' for codon in starts):
            audit.update(reason='noncanonical_start_codon', start_codons=starts)
            return True
    return False


def _in_frame_codons(fragment, path, protein_length):
    """Project complete source codons onto the native translated path."""
    reverse = path['strand'] == '-'
    boundaries = defaultdict(int)
    codons = set()
    offset = -path.get('quality', {}).get('translation_offset', 0)
    for start, end, phase in path['cds']:
        for a, b, source_phase in fragment['blocks']:
            left, right = max(start, a), min(end, b)
            if left >= right:
                continue
            if (end - b - phase + source_phase if reverse else a - start - phase + source_phase) % 3:
                continue
            begin = offset + (end - right if reverse else left - start)
            limit = min(3 * protein_length, begin + right - left)
            begin = max(0, begin)
            first, stop = (begin + 2) // 3, limit // 3
            codons.update(range(first, stop))
            for position in range(begin, min(first * 3, limit)):
                boundaries[position // 3] |= 1 << (position % 3)
            for position in range(max(first * 3, stop * 3, begin), limit):
                boundaries[position // 3] |= 1 << (position % 3)
        offset += end - start
    codons.update(i for i, mask in boundaries.items() if mask == 7)
    return codons


def nominate(paths, originals, ownership, genome, code, params, species, excluded_shapes, *,
             rna_available=False, intact_only=False, comparative=False, projected_shapes=(),
             verify_owners=(), verify_shapes=(), sequence_only=False):
    """Validate native CDS and unambiguous source geometry before protein search."""
    candidates = {}
    for path in paths:
        shape = coding_shape(path)
        if shape in excluded_shapes or path['end'] - path['start'] > params['max_interval']:
            continue
        existing = ownership.overlapping(path)
        if len(existing) < 2 or any(owner['strand'] != path['strand']
                                    or owner['gene_id'] not in originals for owner in existing):
            continue
        fragments = [originals[owner['gene_id']] for owner in existing]
        intact = [fragment for fragment in fragments if complete_source_orf(fragment)]
        needs_rna = len(intact) > 1
        confirmed = comparative and shape in projected_shapes
        verify = needs_rna and not (rna_available or confirmed or sequence_only)
        members = {fragment['source_gene_id'] for fragment in fragments}
        if verify and (not comparative or (shape not in verify_shapes and members.isdisjoint(verify_owners))):
            continue
        bounds = sorted((min(a for a, _, _ in fragment['blocks']), max(b for _, b, _ in fragment['blocks']))
                        for fragment in fragments)
        for (_, left), (right, _) in pairwise(bounds):
            if left > right:
                break
            if left < right and any(owner['gene_id'] not in members for owner in
                                    ownership.overlapping({**path, 'start': left, 'end': right, 'cds': [[left, right]]})):
                break
        else:
            geometry = []
            low_retention = False
            for fragment in fragments:
                overlap, frame = coding_overlap({**fragment, 'cds': fragment['blocks']}, path)
                size = len(fragment['cds'])
                low_retention |= frame < .80 * size
                if frame < size * (2 / 3 if confirmed or not needs_rna else .80):
                    break
                geometry.append({'gene_id': fragment['source_gene_id'], 'cds_bases': size, 'overlap_bases': overlap})
            else:
                assess = comparative and (confirmed or verify or sequence_only or low_retention and not needs_rna)
                if (intact_only and not (needs_rna or assess)) or (low_retention and not comparative):
                    continue
                if shape in candidates:
                    if 'native_transcript_id' in path:
                        candidates[shape]['review']['oriongeno_transcripts'].append(path['native_transcript_id'])
                    continue
                checked = validate_model({**path, 'coverage': 1., 'identity': 1., 'frameshift': False},
                                         genome, code, params)
                if checked['problems'] or coding_shape(checked) != shape:
                    continue
                protein = str(Seq(checked['sequence']).translate(table=code)).removesuffix('*')
                windows = {fragment['source_gene_id']: _in_frame_codons(fragment, path, len(protein))
                           for fragment in fragments}
                if not all(windows.values()):
                    continue
                key = (shape, tuple(sorted(members)))
                identifier = species + '_ggmerge_' + hashlib.sha256(repr(key).encode()).hexdigest()[:16]
                candidates[shape] = {'review': {
                    'candidate_id': identifier, 'seqid': path['seqid'], 'strand': path['strand'], 'cds': checked['cds'],
                    'cds_sha256': hashlib.sha256(checked['sequence'].encode()).hexdigest(),
                    'owner_overlap': sorted(geometry, key=lambda row: row['gene_id']),
                    'oriongeno_transcripts': ([path['native_transcript_id']] if 'native_transcript_id' in path else []),
                    'adoption': 'automatic',
                    'basis': ('oriongeno_cross_fragment_homology_and_target_rna' if needs_rna else
                              'oriongeno_and_cross_fragment_protein_homology')},
                    'checked': checked, 'protein': protein, 'windows': windows, 'genetic_code': code,
                    'protect_rna_paths': intact if needs_rna else []}
                if assess:
                    candidate = candidates[shape]
                    candidate['source_fragments'] = [
                        (f['source_gene_id'], f['protein'], _in_frame_codons(
                            {'blocks': path['cds']}, {**f, 'cds': f['blocks']}, len(f['protein'])))
                        for f in sorted(fragments, key=lambda f: min(windows[f['source_gene_id']]))]
                    candidate['protect_rna_paths'] = fragments
                    candidate['review']['basis'] = 'conserved_coding_bridge_and_complementary_fragments'
                    if verify:
                        candidate['verification_only'] = True
    return candidates


def _untrusted_source(source):
    return (not source.get('source_transcript_id') or source.get('source_blocks', source['blocks']) != source['blocks']
            or any(source['quality'].get(k) for k in ('phase_unknown', 'phase_inferred', 'phase_conflict')))


def source_donor_shift(path, fragments):
    """Identify a projected donor that disagrees with a retained source acceptor."""
    donor = 1 if path['strand'] == '+' else 0
    acceptor = 1 - donor
    sites = defaultdict(list)
    for source in fragments:
        for a, b in pairwise(source['blocks']):
            sites[b[acceptor]].append((source, a, b))
    changes, unsafe = [], False
    for i, (a, b) in enumerate(pairwise(path['cds'])):
        original = sites.get(b[acceptor], ())
        if not any(old[donor] != a[donor] for _, old, _ in original):
            continue
        if len(original) != 1:
            return {'reason': 'ambiguous_source_junction'}
        source, old, following = original[0]
        delta = (a[donor] - old[donor]) * (1 if donor else -1)
        change = {'source_gene_id': source['source_gene_id'], 'source_transcript_id': source.get('source_transcript_id'),
                  'junction_index': i, 'acceptor': b[acceptor], 'phase': b[2], 'projected_donor': a[donor],
                  'source_donor': old[donor], 'added_bases': delta}
        changes.append(change)
        if following[2] != b[2] or _untrusted_source(source):
            unsafe = True
    if not changes:
        return
    if len(changes) > 1:
        if unsafe or len(fragments) != 2 or len({c['acceptor'] for c in changes}) != len(changes):
            return {'reason': 'ambiguous_source_junction'}
        return {'compound': changes}
    change, = changes
    if unsafe or change['added_bases'] <= 0 or change['added_bases'] % 3:
        change['reason'] = 'unsafe_source_donor_shift'
    return change


def _compound_terminal(candidate, source, flank, origin):
    """The last retained codon must end at the donor of the final source intron."""
    path, protein = candidate['checked'], candidate['protein']
    if len(source['blocks']) < 2 or flank >= len(protein) - 1 or len(origin) != len(path['sequence']):
        return
    previous, discarded = source['blocks'][-2:]
    last = path['cds'][-1]
    donor = int(path['strand'] == '+')
    step = 1 if donor else -1
    start = 3 * (flank + 1)
    added = len(origin) - start
    # Keep the entire flank and extension in one exon. All bases through
    # the stop must be new and lie strictly inside the old intron.
    if (discarded[2] or last[1] - last[0] < added + 3 or previous[1] - previous[0] < 3
            or (last[donor] - previous[donor]) * step != added
            or (discarded[1-donor] - last[donor]) * step < 0
            or any(pos is not None for pos in origin[start:])):
        return
    old_start = len(source['cds']) - (discarded[1] - discarded[0])
    old = source['protein'][old_start // 3:]
    new = protein[flank+1:]
    if not old or old == new:
        return
    for cds, peptide in ((source['cds'][old_start:], old), (path['sequence'][start:], new)):
        if (len(cds) != 3 * (len(peptide) + 1)
                or str(Seq(cds).translate(table=candidate['genetic_code'])) != peptide + '*'):
            return
    return {'left_flank': flank, 'source_junction': [previous[donor], discarded[1-donor]],
            'source_peptide': old, 'replacement_peptide': new}


def compound_intervals(candidate):
    """Bracket every discontinuity in either CDS with whole, ordered source codons."""
    path = candidate['checked']
    sources = sorted(candidate['protect_rna_paths'], key=lambda f: min(candidate['windows'][f['source_gene_id']]))
    if len(sources) != 2 or len({f.get('source_transcript_id') for f in sources}) != 2:
        return

    def bases(blocks):
        for a, b, _ in blocks:
            yield from (range(a, b) if path['strand'] == '+' else range(b - 1, a - 1, -1))

    # Concatenate in translation order, retaining the first stop as a break
    # even when there is no new amino acid at the join.
    reference = ''.join(f['cds'] for f in sources)
    offsets, retention = {}, {}
    for f in sources:
        quality = f['quality']
        blocks = f['blocks']
        overlap, frame = coding_overlap({**f, 'cds': blocks}, path)
        if (not quality['valid_orf'] or _untrusted_source(f) or _phases(blocks) != blocks
                or any(quality.get(k) for k in ('partial', 'annotated_partial', 'phase_unresolved', 'ownership_conflict'))
                or overlap != frame or 5 * frame < 4 * len(f['cds'])):
            return
        retention[f['source_gene_id']] = frame
        for pos in bases(blocks):
            offsets[pos] = len(offsets)
    if len(offsets) != len(reference) or re.search('[^ACDEFGHIKLMNPQRSTVWY]', candidate['protein']):
        return
    origin = [offsets.get(pos) for pos in bases(path['cds'])]
    previous = -1
    anchors = []
    for i, j in enumerate(origin):
        if j is None:
            continue
        if j <= previous or (i - j) % 3 or path['sequence'][i] != reference[j]:
            return
        previous = j
        if i % 3 == 0 and origin[i+1:i+3] == [j+1, j+2]:
            anchors.append((i // 3, j // 3))
    # The terminal stop cannot serve as a paired protein flank.
    n, m = len(candidate['protein']), len(reference) // 3
    if not anchors or anchors[0] != (0, 0):
        return
    runs = [[a, b] for (a, x), (b, y) in pairwise(anchors) if b != a+1 or y != x+1]
    if runs:
        proof = {'in_frame_bases': retention, 'paired_flanks': runs}
        if anchors[-2:] != [(n-1, m-2), (n, m-1)]:
            terminal = _compound_terminal(candidate, sources[-1], anchors[-1][0], origin)
            if not terminal:
                return
            proof['terminal'] = terminal
        return proof


def verify_donor_shift(projected, native, genome):
    """Require identical phased paths except for one source-backed internal donor."""
    change = projected['donor_shift']
    old, new = projected['checked'], native['checked']
    i, size = change['junction_index'], change['added_bases']
    donor = 1 if old['strand'] == '+' else 0
    a, b = old['cds'], new['cds']
    if (not native['review']['oriongeno_transcripts'] or not all(native['review']['oriongeno_transcripts'])
            or any(old[k] != new[k] for k in ('seqid', 'strand', 'start', 'end'))
            or len(a) != len(b) or a[:i] != b[:i] or a[i+1:] != b[i+1:]
            or a[i][1-donor] != b[i][1-donor] or a[i][2] != b[i][2] or b[i][donor] != change['source_donor']):
        return 'native_path_mismatch'
    motifs = [_junction(path, path['cds'][i], path['cds'][i+1], genome) for path in (old, new)]
    if any(m not in (('GT', 'AG'), ('GC', 'AG')) for m in motifs):
        return 'unsafe_donor_motif'
    offset = sum(end - start for start, end, _ in b[:i+1])
    protein, retained = projected['protein'], native['protein']
    # A split codon may survive on either side. A substitution at that
    # codon cannot be explained by a protein insertion alone.
    starts = [j for j in range(offset // 3, (offset + 2) // 3 + 1)
              if protein[:j] + protein[j+size//3:] == retained]
    if not starts or old['sequence'][:offset] + old['sequence'][offset+size:] != new['sequence']:
        return 'not_a_pure_insertion'
    change.update(projected_splice='-'.join(motifs[0]), native_splice='-'.join(motifs[1]),
                  cds_offset=offset, removed_peptide=protein[starts[0]:starts[0]+size//3],
                  verified_native_junction=True)


def junction_slide(projected, native, genome):
    """Compare two validated, phased paths in transcript order, without seeking new splice sites."""
    old, new = projected['checked'], native['checked']
    before, after = projected['protein'], native['protein']
    if (any(old[k] != new[k] for k in ('seqid', 'strand', 'start', 'end'))
            or len(old['cds']) != len(new['cds']) or len(before) != len(after)
            or projected['windows'].keys() != native['windows'].keys()
            or old['sequence'][:3] != new['sequence'][:3] or old['sequence'][-3:] != new['sequence'][-3:]
            or any(_withhold_start(c, {}) or 3 * (len(c['protein']) + 1) != len(c['checked']['sequence'])
                   for c in (projected, native))):
        return
    donor = int(old['strand'] == '+')
    def sites(blocks):
        return [(a[donor], b[1-donor]) for a, b in pairwise(blocks)]
    # With fixed outer ends these junctions account for every other CDS boundary.
    differences = [(i, a, b) for i, (a, b) in enumerate(zip(sites(old['cds']), sites(new['cds']), strict=True))
                   if a != b]
    if len(differences) != 1:
        return
    i, a, b = differences[0]
    shift = b[0] - a[0]
    if not 0 < abs(shift) <= 6 or b[1] - a[1] != shift:
        return
    for source in projected['protect_rna_paths']:
        quality = source['quality']
        if (not quality['valid_orf'] or not source.get('source_transcript_id')
                or any(quality.get(k) for k in ('phase_unknown', 'phase_inferred', 'phase_conflict'))
                or source.get('source_blocks', source['blocks']) != source['blocks'] or a in sites(source['blocks'])):
            return
        # Verification-only nomination already requires 80% for the native path.
        if coding_overlap({**source, 'cds': source['blocks']}, old)[1] < .80 * len(source['cds']):
            return
    motifs = [_junction(path, path['cds'][i], path['cds'][i+1], genome) for path in (old, new)]
    if any(m not in (('GT', 'AG'), ('GC', 'AG')) for m in motifs):
        return
    offsets = [sum(end - start for start, end, _ in path['cds'][:i+1]) for path in (old, new)]
    changed = [j for j, (x, y) in enumerate(zip(before, after, strict=True)) if x != y]
    if len(changed) != 1 or not min(offsets) // 3 <= changed[0] <= (max(offsets) - 1) // 3:
        return
    site, = changed
    return {'junction_index': i, 'shift_bases': shift, 'projected_junction': list(a), 'native_junction': list(b),
            'projected_splice': '-'.join(motifs[0]), 'native_splice': '-'.join(motifs[1]),
            'residue_index': site, 'projected_residue': before[site], 'native_residue': after[site]}


def nominate_extensions(groups, originals, genome, code, params, species, *, rna_available=False):
    """Recover missing terminal CDS with in-frame overlap and donor coverage of the added residues."""
    candidates = {}
    for owner, paths in groups.items():
        original = originals.get(owner)
        if not original:
            continue
        quality, source_cds = original['quality'], original['blocks']
        intact = complete_source_orf(original)
        if (intact and not rna_available) or (not intact and not quality['partial']):
            continue
        old_size = len(original['cds'])
        source = {**original, 'cds': source_cds}
        for path in paths:
            size = sum(b - a for a, b, _ in path['cds'])
            if size - old_size < max(90, .20 * old_size) or path['end'] - path['start'] > params['max_interval']:
                continue
            overlap, frame = coding_overlap(source, path)
            if frame < .90 * old_size:
                continue
            if not intact:
                start, stop = (0, 1) if source['strand'] == '+' else (1, 0)
                if ((quality['has_start'] and source_cds[0][start] != path['cds'][0][start])
                        or (quality['has_stop'] and source_cds[-1][stop] != path['cds'][-1][stop])):
                    continue
                if not (quality['has_start'] or quality['has_stop']) and frame < .95 * old_size:
                    continue
            shape = coding_shape(path)
            if shape in candidates:
                candidates[shape]['review']['oriongeno_transcripts'].append(path['native_transcript_id'])
                continue
            checked = validate_model({**path, 'coverage': 1., 'identity': 1., 'frameshift': False}, genome, code, params)
            if checked['problems'] or coding_shape(checked) != shape:
                continue
            protein = str(Seq(checked['sequence']).translate(table=code)).removesuffix('*')
            retained = _in_frame_codons(original, path, len(protein))
            added = set(range(len(protein))) - retained
            if not retained or not added:
                continue
            identifier = species + '_ggrepair_' + hashlib.sha256(repr((owner, shape)).encode()).hexdigest()[:16]
            candidates[shape] = {
                'review': {'candidate_id': identifier, 'kind': 'coding_path', 'seqid': path['seqid'],
                           'strand': path['strand'], 'cds': checked['cds'], 'adoption': 'automatic',
                           'cds_sha256': hashlib.sha256(checked['sequence'].encode()).hexdigest(),
                           'owner_overlap': [{'gene_id': owner, 'cds_bases': old_size, 'overlap_bases': overlap}],
                           'oriongeno_transcripts': [path['native_transcript_id']],
                           'basis': ('oriongeno_cds_extension_with_target_rna' if intact else
                                     'oriongeno_partial_cds_extension')},
                'checked': checked, 'protein': protein, 'windows': {'retained': retained, 'added': added},
                'protect_rna_paths': [original] if intact else []}
    return candidates


def collinear_gap(first, second):
    if not first or not second:
        return None
    a_id, a_seq, a_strand, a_start, a_end = first
    b_id, b_seq, b_strand, b_start, b_end = second
    if a_id == b_id or a_seq != b_seq or a_strand != b_strand or a_strand not in {'+', '-'}:
        return None
    gap = b_start - a_end if a_strand == '+' else a_start - b_end
    return gap if gap >= 0 else None


def native_paths_by_ownership(paths, ownership, *, include_merges, extensions=None, single_paths=None):
    merge_paths = []
    singles = defaultdict(list)
    source_sizes = {}
    for path in paths:
        owners = ownership.overlapping(path)
        if include_merges and len(owners) >= 2:
            merge_paths.append(path)
        elif len(owners) == 1 and owners[0]['strand'] == path['strand']:
            member = owners[0]
            key = member['gene_id']
            singles[key].append(path)
            if extensions is not None:
                if key not in source_sizes:
                    source_sizes[key] = sum(b - a for a, b in set(map(tuple, member['cds'])))
                old = source_sizes[key]
                if old and sum(b - a for a, b, _ in path['cds']) - old >= max(90, .20 * old):
                    extensions[key].append(path)
    if single_paths is not None:
        single_paths.update(singles)
    return merge_paths, {owner: paths for owner, paths in singles.items()
                         if len({path['native_gene_id'] for path in paths}) >= 2}


def fission_overlaps(candidate, original, blocked):
    blocks = original['blocks']
    source = {**original, 'cds': blocks, 'start': min(b[0] for b in blocks), 'end': max(b[1] for b in blocks)}
    return blocked.overlapping(source) or any(blocked.overlapping(path) for path in candidate['paths'])


def _projection_hits(row, donors, params, *, ordinary_only=False):
    for hit in row['support']:
        if ordinary_only and hit.get('projection_origin') not in ORDINARY_SEARCHES:
            continue
        donor = hit['donor']
        if (donor not in donors or not hit.get('query') or hit.get('predictor', 'miniprot') != 'miniprot'
                or set(hit.get('flags', ())) - {'overlap_existing_annotation', 'unanchored_genome_search',
                                                'outside_expected_synteny_interval'}
                or not homology_supported(hit['coverage'], hit['identity'], params)):
            continue
        yield hit


def projection_votes(row, donors, params, *, ordinary_only=False):
    """Collapse duplicate records, withholding ambiguous donor copies."""
    queries = defaultdict(set)
    ambiguous = set()
    for hit in _projection_hits(row, donors, params, ordinary_only=ordinary_only):
        donor = hit['donor']
        queries[donor].add(hit['query'])
        if hit.get('ambiguous_projection'):
            ambiguous.add(donor)
    ambiguous.update(d for d, ids in queries.items() if len(ids) != 1)
    return {d: ids for d, ids in queries.items() if d not in ambiguous}, ambiguous


def _projection_claims(groups, donors, params, candidate_owners, *, retain_paths=False):
    """Index claimed queries, with a veto for ambiguous or misplaced copies."""
    assigned, conflicts = {}, {}
    copies = {}
    by_locus = {owner: defaultdict(set) for owner in candidate_owners}
    for owner, rows in groups.items():
        for row in rows:
            path = owner, coding_shape(row)
            for hit in _projection_hits(row, donors, params):
                key = hit['donor'], hit['query']
                if owner in by_locus:
                    by_locus[owner][hit['donor']].add(hit['query'])
                if assigned.setdefault(key, path) != path or hit.get('ambiguous_projection'):
                    conflicts[key] = 'conflicting_projection_query'
                elif 'outside_expected_synteny_interval' in hit.get('flags', ()):
                    conflicts.setdefault(key, 'off_locus_projection')
                if retain_paths:
                    previous = copies.setdefault((path, hit['donor']), key)
                    if previous != key:
                        conflicts[previous] = conflicts[key] = 'conflicting_projection_query'
    return {key: conflicts.get(key, path[1] if retain_paths else None) for key, path in assigned.items()}, by_locus


def merge_projection_claims(request, species, donors, params, *, retain_paths=False):
    rows = (row for key in ('automatic_split_merges', 'projected_fissions', 'automatic_model_repairs')
            for row in request.get(key, {}).get(species, ()))
    claims, _ = _projection_claims({species: rows}, donors, params, (), retain_paths=retain_paths)
    return claims


def projected_fissions(groups, originals, ownership, genome, code, params, blocked, species, donors, decisions):
    """Use only verified one-owner CDS paths as alternatives to native predictions."""
    candidates = {}
    donors = set(donors) - {species}
    minimum = max(2, params['min_support'])
    for owner, rows in sorted(groups.items()):
        if owner not in originals:
            continue
        original = originals[owner]
        record = {'species': species, 'source_gene_id': owner, 'basis': 'miniprot_projection',
                  'source_transcript_id': original['source_transcript_id']}
        if not original['quality']['valid_orf'] or len(original['blocks']) < 2:
            decisions.append({**record, 'reason': 'source_not_complete_spliced_cds'})
            continue
        if len(rows) > params['candidate_limit']:
            decisions.append({**record, 'reason': 'excess_projected_paths', 'count': len(rows)})
            continue
        paths = []
        for row in rows:
            queries, ambiguous = projection_votes(row, donors, params)
            path = {**row, 'start': min(b[0] for b in row['cds']), 'end': max(b[1] for b in row['cds']),
                    'projection_queries': queries, 'ambiguous_projections': ambiguous}
            existing = ownership.overlapping(path)
            if len(existing) != 1 or existing[0]['gene_id'] != owner or existing[0]['strand'] != row['strand']:
                reason = 'changed_projection_ownership'
            elif len(queries) < minimum:
                reason = 'insufficient_unambiguous_projections'
            else:
                paths.append(path)
                continue
            decisions.append({**record, 'reason': reason, 'cds_sha256': row['cds_sha256'],
                              'projection_donors': sorted(queries), 'minimum_species': minimum,
                              'ambiguous_donor_species': sorted(ambiguous)})
        if len(paths) < 2:
            continue
        rejected = set()
        proposed = nominate_fissions({owner: paths}, originals, genome, code, params, blocked, rejected=rejected)
        if not proposed:
            decisions.append({**record, 'reason': min(rejected) if rejected else 'noncomplementary_projected_paths',
                              'prefilter_reasons': sorted(rejected), 'path_count': len(paths)})
        for key, proposal in proposed.items():
            proposal['projection_paths'] = [
                {k: path[k] for k in ('cds', 'cds_sha256', 'support')} for path in proposal['paths']]
            candidates[key] = proposal
    if candidates:
        # Include claims at ineligible loci and on paths below the vote minimum.
        claims, by_locus = _projection_claims(groups, donors, params, {p['owner'] for p in candidates.values()})
        for proposal in candidates.values():
            proposal['projection_claims'] = claims
            proposal['locus_queries'] = by_locus[proposal['owner']]
    return candidates


def nominate_fissions(groups, originals, genome, code, params, blocked, *, rejected=None):
    """Find two complete ORFs that reconstruct a source CDS across a splice."""
    candidates = {}
    if rejected is None:
        rejected = set()
    for owner, paths in groups.items():
        original = originals.get(owner)
        if not original or not original['quality']['valid_orf'] or len(original['blocks']) < 2:
            continue
        blocks = original['blocks']
        source = {**original, 'cds': blocks, 'start': min(b[0] for b in blocks), 'end': max(b[1] for b in blocks)}
        if blocked.overlapping(source):
            rejected.add('competing_model_edit')
            continue
        source_size = len(original['cds'])
        pieces = []
        for path in paths:
            size = sum(b - a for a, b, _ in path['cds'])
            if size < 303 or path['end'] - path['start'] > params['max_interval']:
                rejected.add('projected_path_length')
                continue
            if blocked.overlapping(path):
                rejected.add('competing_model_edit')
                continue
            _, in_frame = coding_overlap(source, path)
            if in_frame < max(.80 * size, .10 * source_size):
                rejected.add('insufficient_in_frame_overlap')
                continue
            checked = validate_model({**path, 'coverage': 1., 'identity': 1., 'frameshift': False},
                                     genome, code, params)
            if checked['problems'] or coding_shape(checked) != coding_shape(path):
                rejected.update(checked['problems'] or ['changed_projection_path'])
                continue
            if 'projection_queries' in path and hashlib.sha256(checked['sequence'].encode()).hexdigest() != path['cds_sha256']:
                rejected.add('projection_cds_mismatch')
                continue
            protein = str(Seq(checked['sequence']).translate(table=code)).removesuffix('*')
            pieces.append((checked, in_frame, protein))
        reverse = source['strand'] == '-'
        pieces.sort(key=lambda piece: piece[0]['start'], reverse=reverse)
        for (first, a_size, a_protein), (second, b_size, b_protein) in combinations(pieces, 2):
            if (('native_gene_id' in first and first['native_gene_id'] == second['native_gene_id'])
                    or (second['end'] > first['start'] if reverse else first['end'] > second['start'])
                    or a_size + b_size < .85 * source_size):
                rejected.add('noncomplementary_projected_paths')
                continue
            bridges = []
            for left, right in pairwise(source['cds']):
                if not (coding_overlap({**source, 'cds': [left]}, first)[1]
                        and coding_overlap({**source, 'cds': [right]}, second)[1]):
                    continue
                bridges.append([right[1], left[0]] if reverse else [left[1], right[0]])
            if len(bridges) != 1:
                rejected.add('missing_unique_fusion_splice')
                continue
            windows = tuple(_in_frame_codons({'blocks': piece['cds']}, source, len(original['protein']))
                            for piece in (first, second))
            if not all(windows):
                continue
            key = owner, coding_shape(first), coding_shape(second)
            candidates.setdefault(key, {
                'owner': owner, 'source_protein': original['protein'], 'source_windows': windows, 'genetic_code': code,
                'proteins': (a_protein, b_protein), 'paths': (first, second),
                'bridge': bridges[0], 'source_in_frame_bases': (a_size, b_size),
                'source_span': {k: source[k] for k in ('seqid', 'start', 'end', 'strand')},
            })
    return candidates


def sister_clades(path, cohorts, *, midpoint_root=False):
    """Group donors by where their lineage meets the target, nearest first."""
    tree = Phylo.read(path, 'newick')
    leaves = tree.get_terminals()
    names = {leaf.name for leaf in leaves}
    expected = set(cohorts) | {donor for cohort in cohorts.values() for donor in cohort}
    if len(names) != len(leaves) or not expected <= names:
        raise ValueError('Refinement species tree must have distinct leaves and include all native donor cohorts')
    if midpoint_root:
        tree.root_at_midpoint()
    groups = {}
    for target, donors in cohorts.items():
        lineage = [tree.root, *tree.get_path(target)]
        allowed = set(donors)
        groups[target] = [
            [members for sibling in parent.clades if sibling is not child
             if (members := sorted(allowed.intersection(leaf.name for leaf in sibling.get_terminals())))]
            for parent, child in reversed(list(pairwise(lineage)))
        ]
    return groups


def fission_decision(sister_groups, split, fused, minimum_species):
    """Require support on distinct sister branches and within the nearest informative group."""
    informative = set(split) | set(fused)
    split_groups = [sorted(set(group) & split.keys()) for level in sister_groups for group in level
                    if set(group) & split.keys()]
    closest = next((sorted({name for group in level for name in group} & informative)
                    for level in sister_groups if any(informative.intersection(group) for group in level)), [])
    if len(split) < minimum_species:
        reason = 'insufficient_collinear_donor_species'
    elif not sister_groups:
        reason = 'species_tree_unavailable'
    elif len(split_groups) < 2:
        reason = 'split_support_on_one_sister_branch'
    elif any(fused[name].get('rna_witnesses', 0) >= 2 for name in closest if name in fused):
        reason = 'closest_donor_fusion_supported_by_rna'
    elif any(hit.get('syntenic_rna_witnesses', 0) >= 2 for hit in fused.values()):
        reason = 'syntenic_donor_fusion_supported_by_rna'
    elif not set(closest) & split.keys():
        reason = 'closest_informative_donors_support_fusion'
    elif any(name in fused for name in closest):
        reason = 'mixed_closest_donor_architectures'
    elif len(split) == 2 and any(hit.get('within_syntenic_flanks') for hit in fused.values()):
        reason = 'syntenic_fusion_with_minimal_split_support'
    else:
        reason = 'supported_split'
    return {'reason': reason, 'closest_informative_species': closest, 'split_support_groups': split_groups}


def _projection_matches(candidate, donor, hits):
    """Distinguish an absent projection from a withheld or contradictory one."""
    claims = candidate.get('projection_claims', {})
    matched = []
    for part, path, hit in zip(('first', 'second'), candidate['paths'], hits, strict=True):
        if donor in path['ambiguous_projections']:
            return (), 'ambiguous_projection'
        queries = path['projection_queries'].get(donor)
        if queries and (len(queries) != 1 or hit['query'] not in queries):
            return (), 'projection_query_mismatch'
        key = donor, hit['query']
        if claims.get(key):
            return (), claims[key]
        if not queries and key in claims:
            return (), 'conflicting_projection_query'
        if queries:
            matched.append(part)
    if matched and len(candidate.get('locus_queries', {}).get(donor, ())) > len(matched):
        return (), 'conflicting_projection_query'
    return (matched, None) if matched else ((), 'no_matching_projection')


def _split_pair(donor, gap, a, b):
    return {'species': donor, 'gap_bases': gap,
            'first': {k: v for k, v in a.items() if k != 'tied'},
            'second': {k: v for k, v in b.items() if k != 'tied'}}


def _full_length_hit(hit, policy):
    return hit['paired_coverage'] >= .80 and homology_supported(hit['coverage'], hit['identity'], policy)


def _ambiguous_hit(hit, ranks):
    return hit['tied'] or _has_rival(ranks[hit['donor']], hit['query'], hit['bitscore'])


def _shared_split_hits(candidates, best, policy, copy_ties=None):
    """Flag best donor copies that also match a different candidate locus."""
    owners, shared = {}, set()
    pieces = {(c['owner'], p) for c in candidates.values() if 'owner' in c for p in c['proteins']}
    if len({owner for owner, _ in pieces}) < 2:
        return shared
    tied_donors = {d for _, d in copy_ties} if copy_ties else set()
    for owner, protein in pieces:
        for donor, hit in best[protein].items():
            copies = copy_ties.get((protein, donor)) if copy_ties else None
            if donor in tied_donors or _full_length_hit(hit, policy):
                for query in copies or (hit['query'],):
                    key = donor, query
                    if owners.setdefault(key, owner) != owner:
                        shared.add(key)
    return shared


def _track_copy_ties(ties, protein, hit, rank):
    """Keep every near-best ID for conflict checks, including hits below the QC floors."""
    key = protein, hit['donor']
    top, score, other, runner = rank
    if runner < .95 * score:
        ties.pop(key, None)
    elif hit['bitscore'] >= .95 * score:
        copies = ties.setdefault(key, {})
        if top not in copies:
            copies = ties[key] = {q: s for q, s in copies.items() if s >= .95 * score}
        copies[hit['query']] = hit['bitscore']
        copies[top], copies[other] = score, runner


_HELD_SPLITS = ('insufficient_collinear_donor_species', 'split_support_on_one_sister_branch')


def assess_proposals(evidence, splits, *, merges=None, native=None):
    """Scope only the DB comparisons. Every proposal still competes in the donor panel."""
    alternatives = {key: (c['source_protein'], c['proteins']) for key, c in splits.items()}
    alternatives.update(merges or {})

    def audit_only():
        for key, candidate in splits.items():
            # The boundary, fixed-donor and BUSCO routes all require a native pair.
            if not boundaries.native_pair(candidate):
                yield key
        for shape in merges or ():
            candidate = (native or {}).get(shape, {})
            # DonorSearch.support can recount projected joins too. A contested
            # slide may lose slide_shape before that pass, so keep it eligible.
            recount = 'sequence_claims' in candidate and 'decision' in candidate and 'donor_shift' not in candidate
            if not candidate.get('sequence_only') and not recount:
                yield shape

    return protein_policy.assess_architectures(evidence, alternatives, audit_only=audit_only())


def _fixed_donor_candidate(candidate, record):
    """Reconsider only native splits still short of positional support."""
    evidence = record['protein_evidence']
    return (record['reason'] in _HELD_SPLITS
            and record['fallback']['reason'] in (*_HELD_SPLITS, 'missing_short_consecutive_pair', 'missing_flanked_pair')
            and not record['fusion_annotation_support'] and not record.get('off_locus_fusion_donors')
            and evidence['reason'] == 'concordant_split' and not evidence['conflicts']
            and evidence['distinct_intact_hogs'] and evidence['separate_swissprot']
            and not evidence['intact_fusion_hog'] and not evidence['strong_fusion_hit']
            and ('split_busco' not in record or record['split_busco']['reason'] == busco.SUPPORTED)
            and boundaries.complete_products(candidate) and boundaries.ordered_windows(candidate))


def _apply_boundary_votes(record, audit, groups, votes):
    revised = fission_decision(groups, votes, {}, record['minimum_species'])
    audit.update(original_reason=record['reason'], original_fallback=record['fallback'],
                 original_support_exclusions=record['support_exclusions'])
    support = list(votes.values())
    if audit['route'] == boundaries.FIXED_DONOR:
        support.sort(key=boundaries.fixed_pair_order)
    record.update(revised, basis=audit['route'], fallback=audit, support=support,
                  support_exclusions=dict(Counter(audit['excluded_donors'].values())))


def _paired_runs(traceback, start, donor_insertions=None):
    """Yield query spans paired to donor residues in a DIAMOND BTOP."""
    for token in re.findall(r'\d+|[^\d]{2}', traceback):
        if token.isdecimal():
            count = int(token)
            yield start, count
            start += count
        elif token[0] == '-':
            if donor_insertions is not None:
                donor_insertions.add(start)
        else:
            if token[1] != '-':
                yield start, 1
            start += 1


def _paired_positions(traceback, start, donor_insertions=None):
    paired = set()
    for offset, count in _paired_runs(traceback, start, donor_insertions):
        paired.update(range(offset, offset + count))
    return paired


def _insertion_gap(proposal, native, projected_trace, native_trace):
    """Allow gap slippage only across sequence-identical placements of the same deletion."""
    change = proposal['donor_shift']
    gene, offset = change['source_gene_id'], change['cds_offset']
    size = change['added_bases'] // 3
    protein = proposal['protein']
    extra, retained_extra = set(), set()
    paired = _paired_positions(*projected_trace, extra)
    retained = _paired_positions(*native_trace, retained_extra)
    for start in sorted(i + 1 for i in paired if i + 1 not in paired):
        end = start + size
        if end not in paired or not paired.isdisjoint(range(start, end)) or protein[:start] + protein[end:] != native['protein']:
            continue
        # Require both flanks in the source, including all residues traversed
        # by a shifted gap. A compensating donor insertion is contradictory.
        left, right = min(offset // 3, start) - 1, max((offset + 2) // 3, start)
        if ({left, right + size} <= proposal['windows'][gene] and {left, right} <= native['windows'][gene]
                and paired.issuperset(range(left, start)) and paired.issuperset(range(end, right + size + 1))
                and retained.issuperset(range(left, right + 1))
                and extra.isdisjoint(range(left + 1, right + size + 1))
                and retained_extra.isdisjoint(range(left + 1, right + 1))):
            return {'projected_gap': [start, end], 'native_paired_flanks': [left, right]}


def _confirm_insertion(proposal, native, before, after, traces):
    """Every anchored voter must identify the same copy and support the deletion."""
    audit = proposal['decision']['fallback']
    old, new = coding_shape(proposal['review']), coding_shape(native['review'])
    if before.keys() != after.keys() or any(before[d]['query'] != h['query'] for d, h in after.items()):
        audit.update(reason='discordant_insertion_donors', support=list(after.values()))
        return False
    for donor, hit in after.items():
        gap = _insertion_gap(proposal, native, traces[old, donor], traces[new, donor])
        if gap:
            hit['insertion_check'] = gap
    unconfirmed = [d for d, h in after.items() if 'insertion_check' not in h]
    if unconfirmed:
        audit.update(reason='unconfirmed_projection_insertion', unconfirmed_donors=unconfirmed,
                     support=list(after.values()))
        return False
    audit['donor_shift']['reason'] = 'source_junction_retained_without_projection_only_insertion'
    return True


def _compound_trace(protein, paired, edges, traceback, bounds, *, terminal=False):
    """Replay one winning BTOP. A donor-only residue breaks the edge before q."""
    if not bounds:
        return
    start, end, size, left, right, length = bounds
    tokens = re.findall(r'\d+|[ACDEFGHIKLMNPQRSTVWXY-]{2}', traceback)
    if terminal and (end != size or right != length):
        return
    if (size != len(protein) or not 0 <= start <= min(paired) <= max(paired) < end <= size
            or not 0 <= left < right <= length or ''.join(tokens) != traceback):
        return
    q, s, differences = start, left, []
    for token in tokens:
        if token.isdecimal():
            q += int(token)
            s += int(token)
            continue
        a, b = token
        # DIAMOND can mask remote subject residues. Replay them only for coordinates.
        if a == 'X' or (b == 'X' and q in paired):
            return
        if a == b or (a != '-' and protein[q:q+1] != a):
            return
        if (a == '-' and (q in edges or terminal and q == size)) or (b == '-' and q in paired):
            return
        if a != '-' and q in paired:
            differences.append([q, b])
        q += a != '-'
        s += b != '-'
    if (q, s) == (end, right):
        evidence = {'query_interval': [start, end], 'subject_interval': [left, right],
                    'substitutions': differences}
        if terminal:
            evidence.update(query_length=size, subject_length=length)
        return evidence


def _confirm_compound(candidate, votes, traces):
    """Every coanchored voter must traverse all changes on its original alignment."""
    runs = candidate['compound']['paired_flanks']
    paired = {i for a, b in runs for i in range(a, b + 1)}
    edges = {i for a, b in runs for i in range(a + 1, b + 1)}
    novel = {i for a, b in runs for i in range(a + 1, b)}
    terminal = candidate['compound'].get('terminal')
    if terminal:
        tail = range(terminal['left_flank'], len(candidate['protein']))
        paired.update(tail)
        edges.update(tail[1:])
        novel.update(tail[1:])
    shape = coding_shape(candidate['checked'])
    mismatches = []
    for donor, hit in votes.items():
        evidence = _compound_trace(candidate['protein'], paired, edges, *traces[shape, donor], terminal=bool(terminal))
        if not evidence:
            return False
        hit['compound_check'] = evidence
        mismatches.append({i for i, _ in evidence['substitutions']})
    if terminal:
        exact = [d for d, diff in zip(votes, mismatches, strict=True) if diff.isdisjoint(tail)]
        if not exact:
            return False
        terminal['exact_donors'] = exact
    # Each new junction needs an exact local match in one voter, including
    # both flanks of a split codon or a deletion with no new residues.
    offset = 0
    for start, end, _ in candidate['checked']['cds'][:-1]:
        offset += end - start
        site = offset // 3
        if (offset % 3 and site in edges and site+1 in edges
                and not any(diff.isdisjoint(range(site-1, site+2)) for diff in mismatches)):
            return False
    return (all(2 * sum(i in diff for diff in mismatches) < len(votes) for i in novel)
            and all(any(i-1 not in diff and i not in diff for diff in mismatches) for i in edges))


def _slide_trace(protein, site, traceback, bounds):
    """Replay BTOP on the actual peptide. Keep both gap placement and the aligned subject sequence."""
    if not bounds:
        return
    start, stop, size, left, right, length = bounds
    tokens = re.findall(r'\d+|[A-Z-]{2}', traceback)
    if (size != len(protein) or not 0 <= start <= site - 2 or not site + 2 < stop <= size
            or not 0 <= left < right <= length or 'X' in traceback or ''.join(tokens) != traceback):
        return
    q, s, index = start, left, None
    gaps, subject = [], []
    for token in tokens:
        if token.isdecimal():
            count = int(token)
            residues = protein[q:q+count]
        else:
            a, b = token
            if a == b or (a != '-' and a != protein[q:q+1]):
                return
            if '-' in token:
                if abs(q - site) <= 2:
                    return
                gaps.append((q, s, a == '-'))
            count, residues = int(a != '-'), b.strip('-')
        if q <= site < q + count:
            index = s + site - q
        subject.append(residues)
        q += count
        s += len(residues)
    if (q, s) == (stop, right) and index is not None:
        return bounds, gaps, index, ''.join(subject)


def flanking_anchor_index(blocks, target_positions, donor_positions, max_interval):
    """Index bounded inter-anchor intervals in both genomes, including inversions."""
    def interval(left, right):
        if left is None or right is None or left[1] != right[1]:
            return None
        a, b = sorted((left, right), key=lambda x: x[3])
        return (a[1], a[4], b[3]) if 0 < b[3] - a[4] <= max_interval else None

    bounds = set()
    for block in blocks:
        for (ta, da), (tb, db) in pairwise(block):
            target = interval(target_positions.get(ta), target_positions.get(tb))
            donor = interval(donor_positions.get(da), donor_positions.get(db))
            if target and donor:
                bounds.add((target, donor))
    return OwnershipIndex({'seqid': seqid, 'start': start, 'end': end,
                           'gene_id': ((seqid, start, end), donor), 'donor': donor}
                          for (seqid, start, end), donor in bounds)


def uniquely_flanked_locus(index, span):
    windows = {row['donor'] for row in index.overlapping(span)
               if row['start'] <= span['start'] and span['end'] <= row['end']}
    return next(iter(windows)) if len(windows) == 1 else None


class _ScoredBlock(list):
    """Keep the pair-list interface for ordinary flanks and merges."""

    def __init__(self, pairs):
        super().__init__(pairs)
        self.scores = {}


class _UnverifiedBlocks(list):
    """Keep the ordinary pair lists when raw links could not be replayed."""


class _ReplayedBlocks(list):
    """Distinguish exact raw replays from plain legacy block lists."""


def scored_anchor_blocks(blocks, raw, *, swap=False):
    """Use scores only for exact, complete replays of the published block list."""
    if swap:
        blocks = [[(b, a) for a, b in block] for block in blocks]
    if not raw:
        return _UnverifiedBlocks(blocks)
    rows = io.BytesIO(raw)
    scored = _ReplayedBlocks()
    try:
        for block in blocks:
            if not block or next(rows).rstrip(b'\r\n') != b'###':
                return _UnverifiedBlocks(blocks)
            current = _ScoredBlock(block)
            counts = Counter(t for t, _ in block)
            for t, d in block:
                a, b, value = next(rows).decode().split()
                if ((b, a) if swap else (a, b)) != (t, d) or not re.fullmatch(r'[1-9][0-9]*L?', value):
                    return _UnverifiedBlocks(blocks)
                # Only targets with two partners need score adjudication.
                if counts[t] == 2:
                    current.scores[t, d] = int(value.removesuffix('L')), value.endswith('L')
            scored.append(current if current.scores else block)
    except (StopIteration, ValueError):
        return _UnverifiedBlocks(blocks)
    return scored if next(rows, None) is None else _UnverifiedBlocks(blocks)


def _aliased_loci(ids, positions):
    """Loci represented by more than one anchored ID in this comparison."""
    renamed = Counter(p[0] for key in ids if (p := positions.get(key)) and p[0] != key)
    return {gene for gene, count in renamed.items() if count > 1 or gene in ids}


def outer_anchor_blocks(blocks, target, donor, *, track_assignments=False, track_pairs=False):
    """Index collinear blocks even when a candidate itself contains an anchor."""
    features = []
    targets = defaultdict(set)
    seen, reused = set(), Counter()
    repeated, unverified = set(), set()
    unsafe_targets, unsafe_donors = set(), set()
    unbounded, malformed = [], []
    duplicate_targets = getattr(target, 'duplicates', ())
    duplicate_donors = getattr(donor, 'duplicates', ())
    for block in blocks:
        groups = defaultdict(list)
        links = defaultdict(set)
        assigned = set()
        incomplete = duplicate = unplaced = False
        for t, d in block:
            # Even a singleton or unplaced anchor can assign a query elsewhere.
            if t in targets[d]:
                repeated.add(d)
                unsafe_targets.add(t)
            if d in assigned:
                unverified.add(d)
            assigned.add(d)
            targets[d].add(t)
            if d in links[t]:
                duplicate = True
                continue
            links[t].add(d)
            a = target.get(t)
            if a and a[3] >= a[4]:
                # A reversed span must not cancel a dropped internal anchor
                # in the endpoint counts used by the marker reuse proofs.
                malformed.append({'seqid': a[1], 'start': a[4], 'end': a[3]+1, 'gene_id': t})
            if a and d in donor:
                b = donor[d]
                if t in duplicate_targets or d in duplicate_donors or a[3] >= a[4] or b[3] >= b[4]:
                    incomplete = True
                if a[3] < 0 or b[3] < 0 or a[1] in (None, '', '.') or b[1] in (None, '', '.'):
                    unplaced = True
                groups[a[1], b[1]].append((a[3], a[4], b[3], b[4], t, d))
            else:
                incomplete = True
                if a:
                    unbounded.append(a)
        # Store one compact list of partners per target for the lifetime of
        # this target comparison. Never append to it when querying a locus.
        partners = {t: tuple(sorted(ids)) for t, ids in links.items()}
        reused.update(seen.intersection(links))  # Count blocks after the first, including singletons.
        seen.update(links)
        clean = not (incomplete or duplicate or unplaced) and len(groups) == 1 and len(links) > 1
        if not clean or len(assigned) < 2:
            unsafe_targets.update(links)
            unsafe_donors.update(assigned)
        for ids in links.values():
            if len(ids) != 1:
                unverified.update(ids)
        for (chrom, other), anchors in groups.items():
            if len(anchors) == 1:
                unbounded.append(target[anchors[0][4]])
            else:
                anchors.sort()
                ends = sorted(anchors, key=itemgetter(1))
                features.append({'seqid': chrom, 'start': anchors[0][0], 'end': ends[-1][1],
                                 'gene_id': len(features)+1, 'other': other, 'anchors': anchors,
                                 'ends': ends, 'links': partners, 'incomplete': incomplete, 'clean': clean,
                                 'one_to_one': len(anchors) == len(links) == len(assigned),
                                 'scores': getattr(block, 'scores', None),
                                 'ambiguous_block': duplicate or len(groups) != 1})
    index = OwnershipIndex(features)
    index.target = target
    if track_assignments:
        # A remote or unplaced link is evidence even if it produced no interval.
        index.assigned_donors = set(targets)
        index.assigned_targets = seen
    index.reused_sources = reused
    unsafe_donors.update(repeated)
    if track_pairs and not isinstance(blocks, _UnverifiedBlocks):
        # Count every partner, including assignments that produced no interval.
        # Only retain unique queries of two-partner sources. Repeated edges
        # were marked unsafe before the per-query sets collapsed them.
        degree = Counter(t for ids in targets.values() for t in ids)
        index.raw_replayed = isinstance(blocks, _ReplayedBlocks)
        index.pair_sources = {}
        for q, ids in targets.items():
            if len(ids) == 1 and q not in unsafe_donors:
                t, = ids
                if degree[t] == 2 and t not in unsafe_targets:
                    index.pair_sources[q] = t
    index.unsafe_targets = unsafe_targets
    index.unsafe_donors = unsafe_donors
    index.target_aliases = _aliased_loci(seen, target)
    index.donor_aliases = _aliased_loci(targets, donor)
    index.malformed_targets = OwnershipIndex(malformed) if malformed else None
    # A dropped singleton or missing donor can still be an internal anchor.
    index.unbounded_starts = sorted((p[1], p[3]) for p in unbounded if p[1])
    index.unbounded_ends = sorted((p[1], p[4]) for p in unbounded if p[1])
    # If every required link exists within one block, a larger count proves
    # an assignment to an additional target somewhere in this comparison.
    index.multiple_targets = {d: len(ids) for d, ids in targets.items() if len(ids) > 1}
    index.repeated_edges = repeated
    # Qualify every occurrence of d. A remote target's other blocks may
    # assign it to unrelated donors, so the proof belongs to the edge.
    index.marker_targets = {}
    for d in index.multiple_targets:
        ids = targets[d]
        if d in unverified or d in unsafe_donors:
            continue
        chromosomes = Counter(target[t][1] for t in ids)
        if len(chromosomes) > 1:
            assignments = tuple(sorted(ids))
            for t in ids:
                if chromosomes[target[t][1]] == 1:
                    index.marker_targets[t, d] = assignments
    return index


def _block_flanks(block, span, limit):
    """Find only the nearest external anchors, retaining all tied partners."""
    starts, ends = block['anchors'], block['ends']
    i = bisect_right(ends, span['start'], key=itemgetter(1))
    j = bisect_left(starts, span['end'], key=itemgetter(0))
    if not i or j == len(starts):
        return None
    lo, hi = ends[i-1][1], starts[j][0]
    if span['start'] - lo > limit or hi - span['end'] > limit:
        return None
    left = ends[bisect_left(ends, lo, key=itemgetter(1)):i]
    right = starts[j:bisect_right(starts, hi, key=itemgetter(0))]
    # j - i counts anchor pairs overlapping the target span.
    return left, right, j - i


def _nearest_flanks(index, span, limit):
    for block in index.overlapping(span):
        if flanks := _block_flanks(block, span, limit):
            yield block, *flanks


def _all_bounds_examined(index, span, start, end, count):
    """No partial block or dropped singleton in the union of the bounded target gaps."""
    bounds = {**span, 'start': start, 'end': end}
    return (bisect_left(index.unbounded_starts, (span['seqid'], end))
            == bisect_right(index.unbounded_ends, (span['seqid'], start))
            and not (index.malformed_targets and index.malformed_targets.overlapping(bounds))
            and len(index.overlapping(bounds)) == count)


def _bound_counts(block, left, right):
    """Count links overlapping each interval, including both bounding genes."""
    target = (bisect_left(block['anchors'], right[1], key=itemgetter(0))
              - bisect_right(block['ends'], left[0], key=itemgetter(1)))
    # Index only blocks reached by a reuse proof, once per comparison.
    if 'donor_bounds' not in block:
        block['donor_bounds'] = (sorted(block['anchors'], key=itemgetter(2)), sorted(a[3] for a in block['anchors']))
    starts, ends = block['donor_bounds']
    lo, hi = min(left[2], right[2]), max(left[3], right[3])
    return target, bisect_left(starts, hi, key=itemgetter(2)) - bisect_right(ends, lo)


def _consistent_bounds(index, span, positions, windows, *, require_local_reuse=False):
    """Check each exposed target against the primary bounds of its own block."""
    start, end = span['start'], span['end']
    targets = set()
    for block, left, right, internal, lifted in windows:
        targets.update((left[4], right[4]))
        start, end = min(start, left[1]), max(end, right[0])
        expected = 2 + internal + (lifted is not None)
        if len(block['anchors']) == expected:
            continue
        target, donor = _bound_counts(block, left, right)
        if target != expected:
            return False
        # An outward lift shares its target with the primary but lies
        # outside the donor core. Check the copy itself and expose every
        # intervening link to the same order and exclusivity tests below.
        lo, hi = min(left[2], right[2]), max(left[3], right[3])
        if lifted and (lifted[3] <= lo or hi <= lifted[2]):
            if _bound_counts(block, lifted, lifted)[1] != 1:
                return False
            expected -= 1
            a, b = (lifted[3], lo) if lifted[3] <= lo else (hi, lifted[2])
            starts = block['donor_bounds'][0]
            i, j = (bisect_left(starts, x, key=itemgetter(2)) for x in (a, b))
            targets.update(edge[4] for edge in starts[i:j])
        if donor != expected:
            return False
    if not _all_bounds_examined(index, span, start, end, len(windows)):
        return False

    for t in targets:
        if t in index.unsafe_targets or index.target[t][0] in index.target_aliases:
            return False
        if require_local_reuse and index.reused_sources[t] + 1 != sum(t in b['links'] for b, *_ in windows):
            return False
    for block, left, right, _, lifted in windows:
        edges = [left, right]
        for t in targets:
            if t in (left[4], right[4]) or t not in block['links']:
                continue
            partners = block['links'][t]
            if len(partners) != 1 or (require_local_reuse and partners[0] in index.multiple_targets):
                return False
            d, = partners
            edge = (*index.target[t][3:], *positions[d][3:], t, d)
            if _bound_counts(block, edge, edge) != (1, 1):
                return False
            edges.append(edge)
        # The counts put extra targets outside the nearest boundaries.
        # Donor order must follow target order, reversing for an inversion.
        inverted = left[2] > right[2]
        for a, b in pairwise(sorted(edges)):
            if a[1] > b[0] or (b[3] > a[2] if inverted else a[3] > b[2]):
                return False
        if lifted:
            edges.append(lifted)
        if any(a[5] in index.unsafe_donors or positions[a[5]][0] in index.donor_aliases for a in edges):
            return False
    return True


def _oriented_link(index, positions, edge, inverted):
    t, d = edge
    a, b = index.target[t][2], positions[d][2]
    return a in ('+', '-') and b in ('+', '-') and (a != b) == inverted


def _same_source_pair(index, source, span, positions, queries):
    """Both unique links must account for all internal anchors, even across blocks."""
    pairs = getattr(index, 'pair_sources', {})
    if (not source or source == '.' or len(queries) != 2 or queries[0] == queries[1]
            or any(pairs.get(q) != source or positions[q][0] in index.donor_aliases for q in queries)):
        return False
    locus, chrom, strand, start, stop = index.target[source]
    if (locus in index.target_aliases or strand not in ('+', '-') or (chrom, strand) != (span['seqid'], span['strand'])
            or not 0 <= start < stop or start >= span['end'] or stop <= span['start']):
        return False
    windows = []
    found = 0
    for block, left, right, internal in _nearest_flanks(index, span, 500_000):
        linked = block['links'].get(source, ())
        if not block['clean'] or internal != len(linked) or len(left) != 1 or len(right) != 1:
            return False
        a, b = left[0], right[0]
        region = _outer_region(block, a, b, strand, 500_000)
        inverted = a[2] > b[2]
        if not region or any(d in index.multiple_targets or not _oriented_link(index, positions, (t, d), inverted)
                             for t, d in (a[4:], b[4:])):
            return False
        if linked:
            if start < a[1] or stop > b[0]:
                return False
            if len(linked) == 2 and collinear_gap(*(positions[q] for q in queries)) is None:
                return False
            if any(not within_flanks(region[:3], positions[q]) or positions[q][2] != region[3] for q in linked):
                return False
            found += len(linked)
        windows.append((block, a, b, internal, None))
    return found == 2 and _consistent_bounds(index, span, positions, windows, require_local_reuse=True)


def _exclusive_source_pair(index, species, owner, span, positions, queries):
    """Prove the two local assignments without using peripheral markers as votes."""
    if not getattr(index, 'raw_replayed', False) or len(queries) != 2 or queries[0] == queries[1]:
        return None
    source = _source_anchor(index.target, species, owner)
    # pair_sources counts every link across the comparison, including repeats,
    # remote assignments and links that did not produce an interval.
    if (not source or source == '.' or any(index.pair_sources.get(q) != source for q in queries)
            or ({owner, species + '_' + owner} - {source}) & index.assigned_targets):
        return None
    locus, chrom, strand, start, stop = index.target[source]
    if (locus in index.target_aliases or strand not in ('+', '-') or (chrom, strand) != (span['seqid'], span['strand'])
            or not 0 <= start < stop or start >= span['end'] or stop <= span['start']):
        return None
    # Inspect the BED too. An unlinked internal gene, alias or overlapping
    # copy must not disappear simply because the block reader dropped it.
    lo, hi = min(start, span['start']), max(stop, span['end'])
    for key, (gene, seqid, _, a, b) in index.target.items():
        if key != source and (gene in (owner, locus) or (seqid == chrom and a < hi and b > lo)):
            return None
    for q in queries:
        gene, seqid, _, a, b = positions[q]
        if any(k != q and (p[0] == gene or (p[1] == seqid and p[3] < b and p[4] > a))
               for k, p in positions.items()):
            return None
    blocks = index.overlapping(span)
    if not _all_bounds_examined(index, span, span['start'], span['end'], len(blocks)):
        return None
    found = []
    for block in blocks:
        flanks = _block_flanks(block, span, 500_000)
        if not flanks or not block['clean']:
            return None
        left, right, internal = flanks
        linked = block['links'].get(source, ())
        if internal != len(linked):
            return None
        if len(linked) == 2 and collinear_gap(*(positions[q] for q in queries)) is None:
            return None
        # As in _same_source_pair, each link must fit every enclosing
        # interval of its own block. Empty windows cannot place either query.
        for a in left:
            for b in right:
                region = _outer_region(block, a, b, strand, 500_000)
                if (not region or start < a[1] or stop > b[0]
                        or any(not within_flanks(region[:3], positions[q]) or positions[q][2] != region[3]
                               for q in linked)):
                    return None
        found.extend(linked)
    if sorted(found) == sorted(queries):
        return [[source, q] for q in queries]


def _outer_region(block, a, b, strand, limit):
    if a[3] <= b[2]:
        start, end = a[3], b[2]
    elif b[3] <= a[2]:
        start, end, strand = b[3], a[2], '-' if strand == '+' else '+'
    else:
        return None
    if 0 < end-start <= 2*limit:
        return block['other'], start, end, strand


def _outer_intervals(index, span, limit):
    for block, left, right, internal in _nearest_flanks(index, span, limit):
        for a in left:
            for b in right:
                region = _outer_region(block, a, b, span['strand'], limit)
                if region:
                    yield region, block, a, b, len(left) == len(right) == 1, internal


def outer_regions(index, span, limit):
    return {region for region, *_ in _outer_intervals(index, span, limit)}


def _weak_flank_edge(index, positions, source, queries, rival, scores, tied):
    """Resolve exactly one tied nearest flank, conditional on the remaining bounds."""
    if len(tied) != 2 or tied[0][4] != tied[1][4]:
        return None
    primary, weak = sorted(tied, key=lambda a: a[5] == rival)
    flank, partner = primary[4:]
    if (weak[5] != rival
            or index.target[flank][0] == index.target[source][0]
            or {index.target[flank][2], index.target[source][2]} != {'+', '-'}
            or {positions[partner][2], positions[rival][2]} != {'+', '-'}
            or positions[partner][0] in {positions[q][0] for q in queries}):
        return None
    other, = (q for q in queries if q != rival)
    source_score, source_lifted = scores[source, rival]
    flank_score, flank_lifted = scores[flank, partner]
    score, lifted = scores[flank, rival]
    if (source_lifted or flank_lifted or not lifted or not scores[source, other][1]
            or 10 * score >= min(source_score, flank_score)):
        return None
    return primary, {
        'disregarded_edge': {'target': flank, 'query': rival, 'score': score, 'lifted': True,
                             'reason': 'weak_lifted_link_incompatible_with_flank_orientation'},
        'lifted_source_link': {'target': source, 'query': other, 'score': scores[source, other][0], 'lifted': True},
    }


def _empty_interval_reuse(index, positions, marker, queries, elsewhere):
    """Account for the flank's sole extra block, already checked as empty and off chromosome."""
    flank, primary = marker
    if index.reused_sources[flank] != 1:
        return None
    for region, block, a, b in elsewhere:
        links = block['links']
        if flank not in links:
            continue
        if not block['one_to_one']:
            return None
        partner, = links[flank]
        if (partner in index.multiple_targets or partner in index.repeated_edges
                or any(positions[partner][0] == positions[q][0] for q in (*queries, primary))):
            return None
        # The extra edge must be beyond the same boundary in both genomes,
        # including when the alternate interval is inverted.
        locus, other = index.target[flank], positions[partner]
        if locus[4] <= a[0]:
            near, far = a, b
        elif locus[3] >= b[1]:
            near, far = b, a
        else:
            return None
        outside = other[4] <= near[2] if near[2] < far[2] else other[3] >= near[3]
        if not outside:
            return None
        return {'reason': 'outside_empty_interval_on_other_donor_chromosome',
                'target': flank, 'query': partner, 'donor_interval': list(region),
                'outer_anchors': [list(a[4:]), list(b[4:])]}


def _primary_marker_reuse(index, span, positions, source, queries, containing, elsewhere, remote):
    """Account for the local end of a marker with verified cross-chromosome assignments."""
    t, d, region, a, b = remote
    ids = index.marker_targets[t, d]
    reuse = {'reason': 'other_target_chromosomes', 'target': t, 'query': d, 'donor_interval': list(region),
             'outer_anchors': [list(a[4:]), list(b[4:])],
             'other_targets': [{'target': x, 'seqid': index.target[x][1]} for x in ids if x != t]}
    pair, block, left, right = containing
    windows = [(other, lo, hi, 2 if other is block else 0, None) for _, other, lo, hi in (containing, *elsewhere)]
    recurring = any(m[4] in index.reused_sources for _, lo, hi, *_ in windows for m in (lo, hi))
    if not recurring and index.reused_sources.keys().isdisjoint(ids):
        return reuse

    # For the additional cases, check orientation in the block carrying both
    # primary links, even if the reused donor marker bounds an empty interval.
    inverted = pair[3] != span['strand']
    if (index.target[source][0] in index.target_aliases or any(positions[q][0] in index.donor_aliases for q in queries)
            or not all(_oriented_link(index, positions, edge, inverted)
                       for edge in (left[4:], right[4:], (source, queries[0]), (source, queries[1])))):
        return None
    if not _consistent_bounds(index, span, positions, windows, require_local_reuse=True):
        return None
    if recurring:
        # Windows sharing a marker must be disjoint even at their bounding genes.
        extents = sorted((w['other'], min(lo[2], hi[2]), max(lo[3], hi[3])) for w, lo, hi, *_ in windows)
        if any(x[0] == y[0] and x[2] > y[1] for x, y in pairwise(extents)):
            return None
    if t in index.reused_sources:
        # Its only other assignment must be the same-side bound of the
        # containing block, never just an exterior link.
        partner = left if a[4] == t else right
        if index.reused_sources[t] != 1 or len(elsewhere) != 1 or partner[4] != t or partner[5] == d:
            return None
        reuse['containing_link'] = list(partner[4:])
    return reuse


def _scored_pair_anchors(index, span, source, positions, queries, rival):
    """Prove two primary links, or adjudicate the short pair's sole rival edge."""
    if source in index.reused_sources:
        return None, 'rival_source_assignment'
    found, elsewhere = None, []
    weak_marker = remote = None
    clean_bounds = True
    for block, left, right, internal in _nearest_flanks(index, span, 500_000):
        links, scores = block['links'], block['scores']
        if block['incomplete'] or block['ambiguous_block']:
            return None, 'ambiguous_flanks'
        if source in links:
            if links[source] != tuple(sorted(queries)) or internal != 2:
                return None, 'rival_source_assignment'
            if not scores:
                return None, 'missing_anchor_scores'
            if rival:
                tied = left if len(left) == 2 else right
                resolved = _weak_flank_edge(index, positions, source, queries, rival, scores, tied)
                if not resolved:
                    return None, 'rival_target_assignment'
                primary, adjudication = resolved
                # Both slices are local copies. Keep all ties in the ordinary index.
                tied[:] = [primary]
                weak_marker = primary[4:]
                primary_links = [(source, rival), weak_marker]
            else:
                primary_links = [(source, q) for q in queries]
                if any(scores[edge][1] for edge in primary_links):
                    return None, 'lifted_source_assignment'
        if len(left) != 1 or len(right) != 1:
            return None, 'ambiguous_flanks'
        a, b = left[0], right[0]
        if not block['clean'] or a[5] in index.repeated_edges or b[5] in index.repeated_edges:
            clean_bounds = False
        region = _outer_region(block, a, b, span['strand'], 500_000)
        for t, d in (a[4:], b[4:]):
            if d not in index.multiple_targets:
                continue
            if (rival or remote or (t, d) not in index.marker_targets or index.target[t][0] == index.target[source][0]
                    or any(positions[d][0] == positions[q][0] for q in queries)):
                return None, 'ambiguous_flanks'
            remote = t, d, region, a, b
        if not region or min(a[0], b[0], a[2], b[2]) < 0:
            return None, 'missing_conserved_flanks'
        if source not in links:
            if internal or not outside_flanks(region[:3], positions, queries):
                return None, 'competing_flanking_interval'
            elsewhere.append((region, block, a, b))
            continue
        locus = index.target[source]
        if (found or locus[3] < a[1] or locus[4] > b[0]
                or not all(within_flanks(region[:3], positions[q]) and positions[q][2] == region[3]
                           for q in queries)):
            return None, 'incompatible_anchor_orientation_or_overlap'
        containing = region, block, a, b
        found = {'target_ids': [source], 'outer_anchors': [list(a[4:]), list(b[4:])],
                 'donor_interval': list(region),
                 'primary_links': [{'target': t, 'query': d, 'score': scores[t, d][0]}
                                   for t, d in primary_links]}
        if rival:
            found.update(adjudication)
    if not found:
        return None, 'missing_internal_anchors'
    chrom, start, end, _ = found['donor_interval']
    if any(c == chrom and (rival or (lo < end and start < hi)) for (c, lo, hi, _), *_ in elsewhere):
        return None, 'competing_flanking_interval'
    if remote:
        reuse = _primary_marker_reuse(index, span, positions, source, queries, containing, elsewhere, remote)
        if not reuse:
            return None, 'ambiguous_flanks'
        found['inverted'] = containing[0][3] != span['strand']
    elif weak_marker and weak_marker[0] in index.reused_sources:
        reuse = _empty_interval_reuse(index, positions, weak_marker, queries, elsewhere)
        if not reuse:
            return None, 'rival_target_assignment'
    else:
        return found, None
    if not clean_bounds:
        return None, 'ambiguous_flanks'
    found['external_marker_reuse'] = reuse
    return found, None


def _merge_proteins(candidate):
    yield candidate['protein']
    for _, protein, _ in candidate.get('source_fragments', ()):
        yield protein


def merge_query_proteins(candidates):
    for candidate in candidates.values():
        yield from _merge_proteins(candidate)


def bridges_paired(windows, paired):
    spans = sorted((min(window), max(window)) for window in windows.values())
    for (_, left), (right, _) in pairwise(spans):
        if left >= right:
            return False
        bridge = range(max(0, left - 2), right + 3)
        if left not in paired or right not in paired or sum(i in paired for i in bridge) < .8 * len(bridge):
            return False
    return True


def _merge_paired_positions(hit, traceback, start, length, params):
    coverage, identity = hit['coverage'], hit['identity']
    if identity < .50 or coverage < .90 or not homology_supported(coverage, identity, params):
        return None
    paired = _paired_positions(traceback, start)
    return paired if len(paired) / length >= params['minimum_coverage'] else None


def _strong_sequence_bridge(identity, paired_coverage, fragment_coverage, params):
    policy = SEQUENCE_MERGE_POLICY
    return (identity >= policy['minimum_identity']
            and min(paired_coverage, *fragment_coverage.values()) >= policy['minimum_paired_coverage']
            and homology_supported(paired_coverage, identity, params))


def _discordant_merge_copies(candidate, hits, ranks, copy_ties):
    """For a join with a raw bridge tie, expand a ranking veto to all ambiguous donors."""
    if len(candidate['source_fragments']) != 2:
        return {}
    protein = candidate['protein']

    def different_winner(part, donor, query):
        rank = ranks[part].get(donor)
        # A co-best match to the selected bridge already counts as agreement.
        return rank and rank[0] != query and copy_ties.get((part, donor), {}).get(query) != rank[1]

    if not any(different_winner(part, donor, hit['query'])
               for donor, hit in hits.items() if hit['bitscore'] == ranks[protein][donor][1]
               for _, part, _ in candidate['source_fragments']):
        return {}

    # Include singleton winners and donors with no passing bridge. Every ID
    # must have all three alignments, even below another query's 95% cutoff.
    copies = defaultdict(set)
    for part in _merge_proteins(candidate):
        for donor, rank in ranks[part].items():
            copies[donor].update(copy_ties.get((part, donor), (rank[0],)))
    return {donor: ids for donor, ids in copies.items() if len(ids) > 1}


def _copy_supports_fusion(shape, donor, query, genes, spanning, strong, aligned):
    first, second = ((shape, donor, query, gene) for gene in genes)
    return ((shape, donor, query) in spanning and first in strong and second in strong
            and aligned[first][1] <= aligned[second][0])


def _support_groups(levels, hits):
    return [sorted(members) for level in levels for group in level if (members := set(group) & hits.keys())]


def _sequence_merge_exclusion(candidate, audit, ambiguous_projections):
    record = candidate['decision']
    evidence = record.get('protein_evidence', {})
    if (evidence.get('reason') != 'intact_fusion_support' or evidence['conflicts']
            or not evidence['intact_fusion_hog'] or not evidence['strong_fusion_hit']
            or evidence['fusion']['swissprot']['strong'] != 'other_only'
            or evidence['distinct_intact_hogs'] or evidence['separate_swissprot']
            or all(p['omamer']['intact'] or p['swissprot']['strong'] for p in evidence['products'])):
        return 'missing_concordant_fusion_evidence'
    if ambiguous_projections or record.get('ambiguous_ordinary_donors'):
        return 'ambiguous_donor_assignment'
    if candidate.get('separate_homologues') or record.get('opposing_donor'):
        audit['opposing_donor'] = candidate.get('separate_homologues') or record['opposing_donor']
        return 'separate_donor_homologues'
    originals = candidate['protect_rna_paths']
    if (len(originals) != 2 or candidate.get('unsafe_boundaries')
            or any(_untrusted_source(m) for m in originals)
            or source_donor_shift(candidate['checked'], originals)):
        return 'unsafe_merge_boundaries'
    by_id = {m['source_gene_id']: m for m in originals}
    first, last = (by_id[g] for g, _, _ in candidate['source_fragments'])
    path = candidate['checked']
    start, stop = (0, 1) if path['strand'] == '+' else (1, 0)
    if ((first['quality']['has_start'] and first['blocks'][0][start] != path['cds'][0][start])
            or (last['quality']['has_stop'] and last['blocks'][-1][stop] != path['cds'][-1][stop])):
        return 'unsafe_merge_boundaries'
    if sum(map(complete_source_orf, originals)) == 1:
        intact = next(m for m in originals if complete_source_orf(m))
        if (not any(candidate['review']['oriongeno_transcripts'])
                or coding_overlap({**intact, 'cds': intact['blocks']}, candidate['checked'])[1] != len(intact['cds'])):
            return 'complete_fragment_requires_matching_native_path'


def _shared_merge_hits(candidates, best, ranks, copy_ties=None):
    """A best bridge or source peptide assignment at a second locus is a veto."""
    assigned, shared = {}, set()
    for shape, candidate in candidates.items():
        if 'junction_slide' in candidate:
            # Only its projected bridge may claim donor copies against another locus.
            continue
        members = frozenset(row['gene_id'] for row in candidate['review']['owner_overlap'])
        keys = {(d, h['query']) for d, h in best.get(shape, {}).items()}
        keys.update((d, rank[0]) for _, protein, _ in candidate.get('source_fragments', ())
                    for d, rank in ranks.get(protein, {}).items())
        if copy_ties:
            # A raw near-best copy can be claimed elsewhere even below the voting floors.
            for protein in _merge_proteins(candidate):
                for donor, rank in ranks.get(protein, {}).items():
                    keys.update((donor, q) for q in copy_ties.get((protein, donor), (rank[0],)))
        for key in keys:
            if assigned.setdefault(key, members) != members:
                shared.add(key)
    return shared


def _discordant_marker(index, positions, left, right, scores, inverted):
    """Return the two primary bounds and the weaker, strand-incompatible lift."""
    tied, single = (left, right) if len(left) == 2 else (right, left)
    if (len(tied) != 2 or len(single) != 1 or tied[0][4] != tied[1][4]
            or not scores or any(a[4:] not in scores for a in tied)
            or max(tied[0][2], tied[1][2]) < min(tied[0][3], tied[1][3])):
        return None
    primary, lifted = sorted(tied, key=lambda a: scores[a[4:]][1])
    high, low = scores[primary[4:]], scores[lifted[4:]]
    if high[1] or not low[1] or low[0] >= high[0]:
        return None
    for marker in (primary, lifted, single[0]):
        opposite = not inverted if marker is lifted else inverted
        if not _oriented_link(index, positions, marker[4:], opposite):
            return None
    return (primary, single[0], lifted) if tied is left else (single[0], primary, lifted)


class DonorSearch:
    """Share one lazily built protein database across the finalization targets."""

    def __init__(self, panel, db, directory, cpus, rna_counts=None, *, flanking_blocks=None,
                 protein_boundary_mode='default', protein_evidence=None, split_busco=None):
        boundaries.mode_key(protein_boundary_mode)
        if protein_evidence is not None and protein_boundary_mode != 'default':
            raise ValueError('Choose one protein evidence policy')
        if split_busco is not None and protein_evidence is None:
            raise ValueError('--split-busco requires --protein-evidence')
        self.split_busco = split_busco
        self.protein_evidence = protein_evidence
        self.protein_boundary_mode = protein_boundary_mode
        self.panel = panel
        self.db = db
        self.directory = Path(directory)
        self.cpus = cpus
        self.subjects = []
        self._duplicate_subjects = None
        self.positions = {}
        self.rna_counts = defaultdict(dict)
        for (species, seqid, strand, blocks), count in (rna_counts or {}).items():
            if count >= 2:
                self.rna_counts[species][seqid, strand, blocks] = count
        self.observed_fusions = {}
        self.database = self.directory / 'donors.dmnd'
        self._queries = ()
        self.flanking_blocks = flanking_blocks
        self.outer_target = None
        self.outer_blocks = {}
        self.last_regions = {}
        self.ranks = {}

    def _proteins(self, name):
        path = self.panel.get('proteins', {}).get(name)
        if path:
            for identifier, _, protein in fasta_records(Path(path)):
                if protein:
                    if self.protein_evidence is not None:
                        protein = protein.removesuffix('*')
                        if not protein or '*' in protein:
                            raise ValueError('Invalid donor protein: ' + identifier)
                    yield identifier, protein
        else:
            for locus in iter_loci(self.db, name):
                for model in locus['candidates']:
                    if model['origin'] == 'original' and model['quality']['valid_orf']:
                        yield model['candidate_id'], model['protein']

    def _build(self):
        self.directory.mkdir()
        fasta = self.directory / 'donors.fa'
        with fasta.open('w') as handle:
            for donor in sorted({donor for cohort in self.panel['donors'].values() for donor in cohort}):
                for identifier, protein in self._proteins(donor):
                    handle.write(f'>d{len(self.subjects)}\n{protein}\n')
                    self.subjects.append((donor, identifier))
        if self.subjects:
            run([self.panel['executable']['path'], 'makedb', '--in', fasta, '--db', self.database,
                 '--threads', self.cpus], self.directory, 'makedb')
        fasta.unlink()

    def search(self, proteins):
        """Write one temporary DIAMOND result and return its query index."""
        self._queries = ()
        sequences = tuple(dict.fromkeys(proteins))
        if not sequences:
            return ()
        if not self.directory.exists():
            self._build()
        if not self.subjects:
            return ()
        query = self.directory / 'queries.fa'
        output = self.directory / 'hits.tsv'
        with query.open('w') as handle:
            for index, protein in enumerate(sequences):
                handle.write(f'>q{index}\n{protein}\n')
        run([self.panel['executable']['path'], 'blastp', '--query', query, '--db', self.database,
             '--threads', self.cpus, '--very-sensitive', '--evalue', '1e-5', '--max-target-seqs', '0',
             '--max-hsps', '1', '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'qstart', 'qend', 'qlen',
             'sstart', 'send', 'slen', 'bitscore', 'btop'], self.directory, 'blastp', output)
        self._queries = sequences
        return sequences

    def alignments(self, species, proteins, *, batch=None, subject_intervals=False, trace_bounds=False):
        if not proteins:
            return
        sequences = self.search(proteins) if batch is None else batch
        if not sequences:
            return
        if sequences is not self._queries:
            raise ValueError('DIAMOND result was replaced by another search')
        query_ids = {index for index, protein in enumerate(sequences) if protein in proteins}
        output = self.directory / 'hits.tsv'
        allowed = set(self.panel['donors'][species])
        with output.open() as handle:
            for line in handle:
                q, s, identity, qstart, qend, qlen, sstart, send, slen, bitscore, traceback = line.split()
                index = int(q[1:])
                if index not in query_ids:
                    continue
                donor, identifier = self.subjects[int(s[1:])]
                if donor not in allowed:
                    continue
                qstart, qend, qlen, sstart, send, slen = map(int, (qstart, qend, qlen, sstart, send, slen))
                query_coverage = (qend - qstart + 1) / qlen
                donor_coverage = (send - sstart + 1) / slen
                yield sequences[index], {
                    'donor': donor, 'query': identifier, 'identity': float(identity) / 100,
                    'coverage': min(query_coverage, donor_coverage), 'query_coverage': query_coverage,
                    'donor_coverage': donor_coverage, 'bitscore': float(bitscore),
                    **({'subject_start': sstart - 1, 'subject_end': send} if subject_intervals else {}),
                    **({'bounds': (qstart - 1, qend, qlen, sstart - 1, send, slen)} if trace_bounds else {}),
                }, traceback, qstart - 1, max(qlen, slen)

    def support(self, species, candidates, params, *, batch=None):
        minimum = max(2, params['min_support'])
        guarded = {shape: c for shape, c in candidates.items() if c.get('source_fragments')}
        if guarded and batch is None:
            batch = self.search(merge_query_proteins(candidates))

        queries = defaultdict(list)
        for shape, candidate in candidates.items():
            queries[candidate['protein']].append((shape, candidate['windows']))
        slides = {shape: c['slide_shape'] for shape, c in guarded.items() if 'slide_shape' in c}
        recount = {s: c for s, c in guarded.items() if 'sequence_claims' in c and 'decision' in c
                   and 'donor_shift' not in c and 'slide_shape' not in c}
        # _filter_merge_votes adds protein ties to this field for the earlier routes.
        ambiguous_projections = {s for s, c in recount.items() if c['decision'].get('ambiguous_donor_species')}
        copy_ties = {} if recount else None
        ranks = {c['protein']: {} for c in guarded.values()
                 if c.get('ordinary_queries') or (c.get('verification_only') and 'junction_slide' not in c)}
        # Keep verifier-only protein ranks out of the claims made by other loci.
        search_ranks = {guarded[s]['protein']: {} for s in (*slides.values(), *recount)} | ranks
        # A near-best peptide ID can fall below the joined cutoff. Rank all
        # three queries before filtering so pass two can check every bridge.
        raw_ranks = {p: {} for p in merge_query_proteins(candidates)} | search_ranks if recount else search_ranks
        traces = {}
        best = defaultdict(dict)
        runners_up = defaultdict(dict)
        options = {'trace_bounds': True} if slides or any('compound' in c for c in guarded.values()) else {}
        first_pass = raw_ranks if recount else queries
        for protein, hit, traceback, start, length in self.alignments(species, first_pass, batch=batch, **options):
            if options:
                bounds = hit.pop('bounds', None)
            if protein in raw_ranks:
                _offer(raw_ranks[protein], hit['donor'], hit['query'], hit['bitscore'])
                if recount:
                    _track_copy_ties(copy_ties, protein, hit, raw_ranks[protein][hit['donor']])
            if protein not in queries:
                continue
            paired = _merge_paired_positions(hit, traceback, start, length, params)
            if paired is None:
                continue
            paired_coverage = len(paired) / length
            donor = hit['donor']
            for shape, windows in queries[protein]:
                fragment_coverage = {gene: len(window & paired) / len(window) for gene, window in windows.items()}
                if min(fragment_coverage.values()) < .80:
                    continue
                if shape in guarded and not bridges_paired(windows, paired):
                    continue
                previous = best[shape].get(donor)
                if previous and hit['query'] != previous['query'] and 'projected_queries' in candidates[shape]:
                    other = min(hit['bitscore'], previous['bitscore'])
                    runners_up[shape][donor] = max(runners_up[shape].get(donor, 0), other)
                if previous is None or (hit['bitscore'], hit['query']) > (previous['bitscore'], previous['query']):
                    best[shape][donor] = {**hit, 'paired_coverage': paired_coverage,
                                         'fragment_coverage': fragment_coverage, 'flags': []}
                    if shape in slides or 'junction_slide' in candidates[shape] or 'compound' in candidates[shape]:
                        traces[shape, donor] = traceback, bounds
                    elif 'retained_shape' in candidates[shape] or candidates[shape].get('verification_only'):
                        traces[shape, donor] = traceback, start
        # A raw ordinary nomination can fall outside the flanks. In that case
        # the strict rule removes independent proteins before checking their
        # source alignments. Retain them separately for the same fragment pass.
        pending, unfiltered = {}, {}
        raw = {s: dict(best[s]) for s in recount}
        tied_shapes = {s for s, c in recount.items() if any((c['protein'], d) in copy_ties for d in raw[s])}
        copy_checks = {s: checks for s, c in recount.items() if s in tied_shapes
                       and (checks := _discordant_merge_copies(c, raw[s], raw_ranks, copy_ties))}
        for shape, candidate in guarded.items():
            if candidate.get('sequence_only'):
                best.pop(shape, None)
                continue
            if candidate.get('verification_only'):
                # Score the native chain and its fragments, but never let it
                # become a second, independently admissible candidate.
                pending[shape] = unfiltered[shape] = best.pop(shape, {})
                continue
            if 'projected_queries' not in candidate:
                continue
            tied = {d for d, score in runners_up[shape].items() if score >= .95 * best[shape][d]['bitscore']}
            if ranks:
                unfiltered[shape] = dict(best[shape])
            self._filter_merge_votes(species, candidate, best[shape], tied, minimum)
            if candidate.get('ordinary_queries') and not candidate.get('ordinary_bridge'):
                pending[shape] = unfiltered[shape]
        for shape, other in slides.items():
            # A verifier cannot initiate fragment comparisons for a held projection.
            if not guarded[shape].get('ordinary_bridge') or len(best[shape]) < max(3, minimum):
                pending[other].clear()
        if guarded:
            verified = self._check_source_architecture(
                species, guarded, best, batch, pending=raw | pending, protein_ranks=ranks, params=params,
                copy_ties=copy_ties, copy_checks=copy_checks, raw_ranks=raw_ranks if recount else None)
        shared = _shared_merge_hits({s: c for s, c in candidates.items() if not c.get('sequence_only')},
                                    best | unfiltered, ranks) if pending else set()
        search_ranks.update(ranks)  # Include original fragment ranks in the paired checks.
        if recount:
            bridges = best | unfiltered | raw
            rivals = {}
            if untied_shapes := recount.keys() - tied_shapes:
                rivals.update(dict.fromkeys(untied_shapes, _shared_merge_hits(candidates, bridges, search_ranks)))
            if copy_checks:
                # Only the all-copy proof includes source claims from targets
                # whose own bridges failed QC. Reuse each index across joins.
                raw_shared = _shared_merge_hits(candidates, bridges, raw_ranks, copy_ties)
                rivals.update(dict.fromkeys(copy_checks, raw_shared))
            if agreement := tied_shapes - copy_checks.keys():
                active = {p: raw_ranks[p] for p in queries} | ranks
                shared_copies = (raw_shared if copy_checks and active.keys() == raw_ranks.keys()
                                 else _shared_merge_hits(candidates, bridges, active, copy_ties))
                rivals.update(dict.fromkeys(agreement, shared_copies))
        levels = self.panel.get('sister_clades', {}).get(species, ())
        for shape, candidate in guarded.items():
            if 'projected_queries' not in candidate:
                continue
            record = candidate['decision']
            record['support'] = [best[shape][d] for d in sorted(best[shape])]
            record['basis'] = candidate['review']['basis']
            if (shape in pending and len(best[shape]) < minimum
                    and record['reason'] == 'insufficient_complementary_donor_support'):
                votes = self._anchored_merge_support(
                    species, candidate, pending[shape], ranks, shared, levels, params, traces=traces)
                if not votes:
                    continue
                if 'retained_shape' in candidate:
                    other = candidate['retained_shape']
                    native = candidates[other]
                    retained = self._anchored_merge_support(
                        species, native, pending[other], ranks, shared, levels, params, proposal=candidate)
                    if not retained or not _confirm_insertion(candidate, native, votes, retained, traces):
                        continue
                    shape, candidate, votes = other, native, retained
                    candidate['decision'] = record
                else:
                    candidate['review']['ordinary_projection_donors'] = record['ordinary_projection_donors']
                best[shape] = votes
                audit = record['fallback']
                audit['original_excluded_protein_donors'] = record.get('excluded_protein_donors', {})
                record.update(basis=audit['route'], support=list(votes.values()), excluded_protein_donors=audit['excluded_donors'])
                candidate['review'].update(basis=audit['route'], fallback=audit)
            if len(best[shape]) < minimum:
                continue
            branches = _support_groups(levels, best[shape])
            record['support_groups'] = branches
            if len(branches) < 2 and not candidate.get('ordinary_bridge'):
                record['reason'] = 'merge_support_on_one_sister_branch' if levels else 'species_tree_unavailable'
                best[shape].clear()
            else:
                candidate['review']['support_groups'] = branches
                if 'slide_shape' in candidate and candidate.get('ordinary_bridge'):
                    other = candidate['slide_shape']
                    native = candidates[other]
                    proof = self._junction_slide_support(candidate, native, pending[other], traces, search_ranks, shared)
                    if proof:
                        # Substitute only after ordinary approval. All downstream
                        # junction, conflict and publication checks use the adopted shape.
                        votes, audit = proof
                        del best[shape]
                        best[other] = votes
                        native['decision'] = record
                        native['review'].update(junction_slide=audit, support_groups=branches)
                        record.update(junction_slide=audit, support=list(votes.values()))
        for shape, candidate in recount.items():
            if len(best[shape]) < minimum:
                votes = self._sequence_merge_support(
                    species, candidate, raw[shape], search_ranks, rivals[shape], levels, params, copy_ties,
                    shape in ambiguous_projections, copy_checks.get(shape, {}), verified.get(shape, ()))
                if votes:
                    best[shape] = votes
        return {shape: [hits[donor] for donor in sorted(hits)] for shape, hits in best.items()
                if len(hits) >= minimum}

    def _duplicate_queries(self):
        if self._duplicate_subjects is None:
            # The database is grouped by donor. A repeated label cannot identify one DIAMOND subject.
            self._duplicate_subjects = {key for _, rows in groupby(self.subjects, itemgetter(0))
                                        for key, n in Counter(rows).items() if n > 1}
        return self._duplicate_subjects

    def _junction_slide_support(self, proposal, native, hits, traces, ranks, shared):
        """Only the original bridge voters may adjudicate the single changed residue."""
        original = {**proposal['review'], 'support': proposal['decision']['support']}
        if len(original['support']) < 3 or len(original['support_groups']) < 2 or native['decision'].get('reason'):
            return
        self._duplicate_queries()
        change = native['junction_slide']
        site = change['residue_index']
        old, new = coding_shape(original), proposal['slide_shape']
        claims = proposal['projection_claims']
        proteins = [proposal['protein'], native['protein'], *(p for _, p, _ in native['source_fragments'])]
        evidence, votes = [], {}
        for hit in original['support']:
            donor, query = hit['donor'], hit['query']
            key = donor, query
            other = hits.get(donor)
            if (not other or other['query'] != query or not other.get('fragment_donor_intervals')
                    or not 0 < hit['bitscore'] < other['bitscore'] < float('inf')
                    or query in getattr(self._positions(donor), 'duplicates', ())
                    or key in self._duplicate_subjects or key in shared
                    or key in claims and (claims[key] or query not in proposal['projected_queries'].get(donor, ()))):
                return
            for protein in proteins:
                rank = ranks[protein].get(donor)
                if not rank or rank[0] != query or _has_rival(rank, query, rank[1]):
                    return
            trace = _slide_trace(proposal['protein'], site, *traces[old, donor])
            if not trace or trace != _slide_trace(native['protein'], site, *traces[new, donor]):
                return
            bounds, _, index, subject = trace
            residue = subject[index - bounds[3]]
            if residue == change['projected_residue']:
                return
            evidence.append({'donor': donor, 'query': query, 'subject_index': index, 'subject_residue': residue,
                             'query_interval': list(bounds[:2]), 'subject_interval': list(bounds[3:5])})
            votes[donor] = other
        if any(item['subject_residue'] == change['native_residue'] for item in evidence):
            return votes, {**change, 'proposal': original, 'evidence': evidence}

    def _filter_merge_votes(self, species, candidate, hits, tied, minimum):
        """Keep independent protein votes only for an ordinary, replicated intact bridge."""
        record, span = candidate['decision'], candidate['checked']
        projected = candidate['projected_queries']
        ordinary = candidate.get('ordinary_queries', {})
        if self.protein_boundary_mode != 'default':
            # Observe both nominations and protein hits before any are removed.
            # This never supplies a vote or changes an exclusion.
            def locations(donor, queries):
                return {q: self._pilot_location(species, donor, span, [q]) for q in sorted(queries)}

            nominations = defaultdict(set, {d: set(ids) for d, ids in projected.items() if d != species})
            for hit in candidate['review'].get('projection_support', ()):
                if hit.get('query') and hit['donor'] != species and hit['donor'] in self.panel['donors'][species]:
                    nominations[hit['donor']].add(hit['query'])
            record['merge_flanks'] = {
                'proteins': {d: locations(d, [h['query']]) for d, h in hits.items() if d != species},
                'projections': {d: locations(d, ids) for d, ids in nominations.items()},
            }
        outside = {d for d, ids in ordinary.items() if self.relative_locus(species, d, span, ids) == 'outside'}
        if outside:
            record['off_locus_projection_donors'] = sorted(outside)
            record['ordinary_projection_donors'] = sorted(ordinary.keys() - outside)
        independent = len(ordinary) - len(outside) >= minimum
        ambiguous_copies = set()
        if independent:
            candidate['ordinary_bridge'] = True
            candidate['review'].update(basis='conserved_coding_bridge_and_complementary_fragments',
                                       ordinary_projection_donors=record['ordinary_projection_donors'])
            ambiguous_copies = {(h['donor'], h['query']) for h in candidate['review']['projection_support']
                                if h.get('ambiguous_projection')}
        record['ambiguous_donor_species'] = sorted(set(record['ambiguous_donor_species']) | tied)
        for donor, hit in list(hits.items()):
            query = hit['query']
            if donor == species or donor in tied or (donor, query) in ambiguous_copies:
                reason = 'ambiguous_protein_hit'
            elif not independent and query not in projected.get(donor, ()):
                reason = 'projection_query_mismatch'
            elif query not in self._positions(donor):
                reason = 'missing_donor_position'
            elif self.relative_locus(species, donor, span, [query]) == 'outside':
                reason = 'off_locus_protein'
            elif independent and donor in ordinary and query not in ordinary[donor] and self._distinct_loci(
                    donor, query, next(iter(ordinary[donor]))):
                reason = 'inconsistent_donor_loci'
            else:
                continue
            record.setdefault('excluded_protein_donors', {})[donor] = reason
            del hits[donor]

    def _distinct_loci(self, donor, first, second):
        """Different IDs can describe the same locus. Disjoint mapped copies cannot."""
        positions = self._positions(donor)
        a, b = positions.get(first), positions.get(second)
        return bool(a and b and (a[1:3] != b[1:3] or a[4] <= b[3] or b[4] <= a[3]))

    def _anchored_merge_vote(self, species, donor, candidate, hit, ranks, shared, projections, exact, proposal):
        if donor == species or donor not in self.panel['donors'][species]:
            return None, 'not_external_donor'
        # Off-locus nominations and outer markers cannot erase an ambiguous copy.
        if 'compound' in candidate and hit and (
                (donor, hit['query']) in self._duplicate_queries()
                or proposal['decision'].get('excluded_protein_donors', {}).get(donor) == 'ambiguous_protein_hit'):
            return None, 'ambiguous_protein_hit'
        if donor in proposal['decision'].get('off_locus_projection_donors', ()):
            return None, 'off_locus_projection'
        if not hit:
            return None, ('insufficient_bridge_homology' if donor in ranks[candidate['protein']]
                          else 'missing_protein_hit')
        query = hit['query']
        key = donor, query
        if _has_rival(ranks[candidate['protein']][donor], query, hit['bitscore']):
            return None, 'ambiguous_protein_hit'
        if hit['paired_coverage'] < .90 or min(hit['fragment_coverage'].values()) < .90:
            return None, 'insufficient_paired_coverage'
        if key in shared:
            return None, 'rival_matching_locus'
        claims = proposal.get('projection_claims', {})
        if donor in projections:
            if donor not in proposal['projected_queries'] or len(projections[donor]) != 1:
                return None, 'ambiguous_projection'
            if query not in projections[donor]:
                return None, 'projection_query_mismatch'
            if claims.get(key):
                return None, claims[key]
        elif key in claims:
            return None, 'conflicting_projection_query'
        if query not in self._positions(donor):
            return None, 'missing_donor_position'
        location = self.relative_locus(species, donor, candidate['checked'], [query])
        if location == 'outside':
            return None, 'off_locus_protein'
        if not hit.get('fragment_donor_intervals'):
            return None, hit.get('fragment_exclusion', 'missing_retained_fragment')
        owners = []
        for gene, protein, _ in candidate['source_fragments']:
            rank = ranks[protein][donor]
            if rank[0] != query or _has_rival(rank, query, rank[1]):
                return None, 'rival_fragment_assignment'
            owners.append(gene)
        evidence, reason = self._internal_anchors(species, donor, candidate['checked'], owners, [query])
        if (reason == 'ambiguous_flanks' and location == 'inside' and exact.get(donor) == query
                and not any(h.get('ambiguous_projection') or 'outside_expected_synteny_interval' in h.get('flags', ())
                            for h in proposal['review']['projection_support'] if h['donor'] == donor)):
            evidence = self._invariant_merge_flanks(species, donor, candidate['checked'], owners, query)
        if not evidence:
            return None, reason
        return {**hit, 'internal_anchors': evidence}, None

    def _invariant_merge_flanks(self, species, donor, span, owners, query):
        """Recheck a single tied marker after the ordinary source and query checks."""
        index, positions = self._outer_index(species, donor), self._positions(donor)
        sources = [_source_anchor(index.target, species, gene) for gene in owners]
        blocks = index.overlapping(span)
        if (len(blocks) != 1 or not blocks[0]['clean'] or not blocks[0]['scores']
                or query in index.repeated_edges or any(t in index.reused_sources for t in sources)):
            return None
        block, = blocks
        left, right, internal = _block_flanks(block, span, 500_000)
        tied, single = (left, right) if len(left) == 2 else (right, left)
        if (len(tied) != 2 or len(single) != 1 or tied[0][4] != tied[1][4] or internal != len(sources)
                or any(block['links'].get(t) != (query,) or index.target[t][3] < left[0][1]
                       or index.target[t][4] > right[0][0] for t in sources)):
            return None
        bounds = left[0][1], right[0][0]
        if (len({index.target[t][0] for t in (*sources, left[0][4], right[0][4])}) != len(sources) + 2
                or len(index.overlapping({**span, 'start': bounds[0], 'end': bounds[1]})) != 1
                or bisect_left(index.unbounded_starts, (span['seqid'], bounds[1]))
                != bisect_right(index.unbounded_ends, (span['seqid'], bounds[0]))):
            return None
        scores = [block['scores'].get(a[4:]) for a in tied]
        x, y = (a[5] for a in tied)
        locus = positions[query]
        if (any(not s or s[1] for s in scores) or scores[0] == scores[1]
                or not self._consecutive(donor, x, y) or tied[0][3] > tied[1][2]
                or len({locus[0]} | {positions[a[5]][0] for a in left + right}) != 4):
            return None
        # Other targets may reuse external markers elsewhere. Only assignments
        # in this block affect the local alternatives. The internal query is
        # still subject to the comparison-wide exclusivity check.
        inverted = locus[2] != span['strand']
        for marker in left + right:
            t, d = marker[4:]
            a, b = index.target[t][2], positions[d][2]
            if (a not in ('+', '-') or b not in ('+', '-') or (a != b) != inverted
                    or any(d in ids for other, ids in block['links'].items() if other != t)):
                return None
        alternatives = []
        local = {*sources, tied[0][4], single[0][4]}
        for marker, (score, lifted) in zip(tied, scores, strict=True):
            a, b = (marker, single[0]) if tied is left else (single[0], marker)
            region = _outer_region(block, a, b, span['strand'], 500_000)
            if (not region or region[3] != locus[2] or not within_flanks(region[:3], locus)
                    or any(t not in local and lo < region[2] and hi > region[1]
                           for _, _, lo, hi, t, _ in block['anchors'])):
                return None
            alternatives.append({'outer_anchors': [list(a[4:]), list(b[4:])], 'donor_interval': list(region),
                                 'query': marker[5], 'score': score, 'lifted': lifted})
        return {'target_ids': sources, 'target_interval': [span['seqid'], *bounds, span['strand']],
                'tandem_marker': tied[0][4], 'alternatives': alternatives, 'query': query,
                'relative_locus': 'inside', 'inverted': inverted}

    def _merge_marker_abstains(self, species, donor, candidate, query):
        """Recheck only an ambiguous flank after all protein and projection gates passed."""
        index = self._outer_index(species, donor)
        positions, span = self._positions(donor), candidate['checked']
        if not index or query not in positions:
            return False
        sources = [_source_anchor(index.target, species, gene) for gene, _, _ in candidate['source_fragments']]
        locus = positions[query]
        if (len(sources) != 2 or None in sources or len(set(sources)) != 2
                or any(t in index.reused_sources or index.target[t][0] in index.target_aliases for t in sources)
                or index.multiple_targets.get(query) != 2 or query in index.repeated_edges
                or locus[0] in index.donor_aliases):
            return False
        chromosomes = set()
        windows = []
        for block in index.overlapping(span):
            chrom = block['other']
            if not block['clean'] or chrom in chromosomes:
                return False
            chromosomes.add(chrom)
            flanks = _block_flanks(block, span, 500_000)
            if not flanks:
                return False
            left, right, internal = flanks
            if chrom != locus[1]:
                if (internal or len(left) != 1 or len(right) != 1
                        or not _outer_region(block, left[0], right[0], span['strand'], 500_000)):
                    return False
                windows.append((block, left[0], right[0], 0, None))
            else:
                if (internal != 2 or locus[2] not in ('+', '-')
                        or any(block['links'].get(t) != (query,) or index.target[t][3] < left[0][1]
                               or index.target[t][4] > right[0][0] for t in sources)
                        or len({locus[0]} | {positions[a[5]][0] for a in left + right}) != 4):
                    return False
                bounds = _discordant_marker(index, positions, left, right, block['scores'], locus[2] != span['strand'])
                if not bounds:
                    return False
                # _outer_intervals omits unevaluable bounds. Both alternatives must pass.
                for a in left:
                    for b in right:
                        region = _outer_region(block, a, b, span['strand'], 500_000)
                        if not region or region[3] != locus[2] or not within_flanks(region[:3], locus):
                            return False
                primary_left, primary_right, lifted = bounds
                windows.append((block, primary_left, primary_right, internal, lifted))
        return locus[1] in chromosomes and _consistent_bounds(index, span, positions, windows)

    def _anchored_merge_support(self, species, candidate, hits, ranks, shared, levels, params, *, proposal=None,
                                traces=None):
        """Ordinary projections nominate geometry. Only independently coanchored proteins vote."""
        proposal = proposal or candidate
        review, record = proposal['review'], proposal['decision']
        minimum = max(2, params['min_support'])
        projections = defaultdict(set)
        for hit in review['projection_support']:
            projections[hit['donor']].add(hit['query'])
        # A path modified during splice revalidation was not projected exactly.
        ordinary = _projection_hits({'support': review['projection_support']}, candidate.get('ordinary_queries', {}),
                                    params, ordinary_only=True)
        exact = {}
        for hit in ordinary:
            d, q = hit['donor'], hit['query']
            if (candidate['projected_queries'].get(d) == projections[d] == {q}
                    and candidate.get('projection_claims', {}).get((d, q)) != 'conflicting_projection_query'
                    and hit.get('splice_revalidation', {}).get('original_cds', review['cds']) == review['cds']):
                exact[d] = q
        audit = {'route': 'ordinary_projections_and_coanchored_donor_proteins',
                 'original_reason': record['reason'], 'exact_ordinary_queries': exact}
        change = proposal.get('donor_shift')
        if change:
            audit['donor_shift'] = change
        if candidate is not proposal:
            change['proposal']['fallback'] = {k: v for k, v in record['fallback'].items() if k != 'donor_shift'}
            audit['route'] = 'oriongeno_source_junction_and_coanchored_donor_proteins'
        record['fallback'] = audit
        if candidate is not proposal and candidate['decision'].get('reason') == 'separate_collinear_donor_genes':
            audit.update(reason='separate_collinear_donor_genes', opposing_donor=candidate['decision']['opposing_donor'])
            return
        if _withhold_start(candidate, audit):
            return
        if candidate is proposal and len(exact) < minimum:
            audit['reason'] = 'insufficient_unambiguous_projections'
            return
        if not levels:
            audit['reason'] = 'species_tree_unavailable'
            return
        votes, excluded = {}, {}
        for donor in sorted(projections.keys() | ranks[candidate['protein']].keys()):
            vote, reason = self._anchored_merge_vote(
                species, donor, candidate, hits.get(donor), ranks, shared, projections, exact, proposal)
            if reason:
                excluded[donor] = reason
            else:
                votes[donor] = vote
        tandem = {d for d, hit in votes.items() if 'tandem_marker' in hit['internal_anchors']}
        if tandem:
            groups = _support_groups(levels, votes)
            clean = {d for group in groups for d in group if d not in tandem}
            for donor in sorted(tandem):
                if not any(donor in group and clean.difference(group) for group in groups):
                    del votes[donor]
                    excluded[donor] = 'missing_independent_sister_branch'
        matched = sorted(votes.keys() & exact.keys())
        compound = candidate.get('compound')
        required = minimum if matched and not compound else max(3, minimum)
        groups = _support_groups(levels, votes)
        enough = len(votes) >= required and len(groups) >= 2
        if compound and enough:
            if _confirm_compound(candidate, votes, traces):
                change.update(compound_check=compound, reason='verified_compound_source_junctions')
            else:
                change['reason'] = 'unconfirmed_compound_source_junctions'
                compound = None
        if enough and not matched and (not change or compound):
            for donor, reason in excluded.items():
                if reason == 'ambiguous_flanks' and self._merge_marker_abstains(
                        species, donor, candidate, hits[donor]['query']):
                    excluded[donor] = 'abstained_incompatible_lifted_outer_marker'
        audit.update(excluded_donors=excluded, matching_ordinary_donors=matched, minimum_species=required,
                     protein_donors=list(votes), support_groups=groups)
        if len(votes) < required:
            audit['reason'] = 'insufficient_anchored_donor_support'
        elif len(groups) < 2:
            audit['reason'] = 'merge_support_on_one_sister_branch'
        elif (change or not set(matched).difference(tandem)) and set(excluded.values()) - {
                'not_external_donor', 'off_locus_projection', 'off_locus_protein', 'missing_protein_hit',
                'insufficient_bridge_homology', 'insufficient_paired_coverage', 'missing_retained_fragment',
                'missing_donor_position', 'missing_conserved_flanks', 'missing_internal_anchors',
                'abstained_incompatible_lifted_outer_marker'}:
            audit['reason'] = 'conflicting_donor_assignments'
        else:
            audit['reason'] = 'supported_merge'
            if change and candidate is proposal and not compound:
                audit['support'] = list(votes.values())
                if 'retained_shape' not in candidate:
                    audit['reason'] = change['reason']
                    return
            return votes
        audit['support'] = list(votes.values())

    def _sequence_merge_conflict(self, candidate, donor, hit, ranks, shared, projections, copy_ties, verified_copies):
        """Only the fragment ranking veto can yield to proof on every plausible copy."""
        protein, query = candidate['protein'], hit['query']
        rank = ranks[protein][donor]
        copies = copy_ties.get((protein, donor), {})
        # _has_rival is also true when a stronger hit failed the bridge filters.
        if hit['bitscore'] != rank[1] or (_has_rival(rank, query, hit['bitscore']) and query not in copies):
            return 'ambiguous_protein_hit'
        ids = verified_copies or copies or (query,)
        if any((donor, q) in shared or (donor, q) in self._duplicate_queries() for q in ids):
            return 'ambiguous_protein_hit'
        duplicates = getattr(self._positions(donor), 'duplicates', ())
        if any(q in duplicates for q in ids):
            return 'ambiguous_protein_hit'
        if (projections.get(donor, query) != query
                or any((donor, q) in candidate['sequence_claims'] and projections.get(donor) != q for q in ids)):
            return 'conflicting_projection_query'
        if (hit.get('fragment_exclusion') == 'overlapping_or_unordered_fragments'
                or donor in candidate.get('unordered_copies', ())):
            return 'overlapping_or_unordered_fragments'
        if verified_copies:
            return
        for _, part, _ in candidate['source_fragments']:
            rank = ranks.get(part, {}).get(donor)
            if not rank:
                continue
            tied = copy_ties.get((part, donor), {})
            if tied:
                # Equal scores can arrive in any order. Both peptides must still
                # rank the chosen bridge first and have no other competing IDs.
                if tied.get(query) != rank[1] or tied.keys() - copies.keys():
                    return 'rival_fragment_assignment'
            elif rank[0] != query or _has_rival(rank, query, rank[1]):
                return 'rival_fragment_assignment'

    def _sequence_merge_support(self, species, candidate, hits, ranks, shared, levels, params,
                                copy_ties, ambiguous_projections, copy_checks, verified_donors):
        """Recount held joins from the original batch, without requiring a positional vote."""
        record, review = candidate['decision'], candidate['review']
        policy = SEQUENCE_MERGE_POLICY
        required = max(policy['minimum_species'], params['min_support'])
        audit = {'route': policy['route'], 'original_reason': record['reason'],
                 'minimum_species': required, 'excluded_donors': {}}
        record['sequence_merge'] = audit
        if reason := _sequence_merge_exclusion(candidate, audit, ambiguous_projections):
            audit['reason'] = reason
            return
        if _withhold_start(candidate, audit):
            return
        claims, projections = candidate['sequence_claims'], {}
        shape = coding_shape(review)
        for h in review.get('projection_support', ()):
            d, q = h['donor'], h['query']
            if d not in self.panel['donors'][species] or d == species:
                continue
            if (h.get('ambiguous_projection') or projections.setdefault(d, q) != q
                    or claims.get((d, q)) not in (None, shape, 'off_locus_projection')
                    or h.get('splice_revalidation', {}).get('original_cds', review['cds']) != review['cds']):
                audit['reason'] = 'conflicting_projection_query'
                return
        votes = {}
        for d in sorted(ranks[candidate['protein']].keys() - hits.keys()):
            audit['excluded_donors'][d] = 'insufficient_bridge_homology'
        if unproven := copy_checks.keys() - verified_donors:
            audit['excluded_donors'].update(dict.fromkeys(sorted(unproven), 'rival_fragment_assignment'))
            audit['reason'] = 'conflicting_donor_assignments'
            return
        for donor, hit in sorted(hits.items()):
            query = hit['query']
            if donor == species or donor not in self.panel['donors'][species]:
                continue
            verified = copy_checks.get(donor)
            if reason := self._sequence_merge_conflict(
                    candidate, donor, hit, ranks, shared, projections, copy_ties, verified):
                audit['excluded_donors'][donor] = reason
                audit['reason'] = 'conflicting_donor_assignments'
                return
            copies = copy_ties.get((candidate['protein'], donor))
            if (donor not in candidate.get('strong_fragments', ())
                    or not _strong_sequence_bridge(
                        hit['identity'], hit['paired_coverage'], hit['fragment_coverage'], params)):
                audit['excluded_donors'][donor] = 'insufficient_paired_homology'
                if copies or verified:
                    audit['reason'] = 'conflicting_donor_assignments'
                    return
                continue
            if copies or verified:
                audit['excluded_donors'][donor] = 'ambiguous_protein_hit'
                if copies:
                    audit.setdefault('forward_copy_ties', {})[donor] = sorted(copies)
                continue
            location = self.relative_locus(species, donor, candidate['checked'], [query])
            votes[donor] = {**hit, 'relative_locus': location or 'unresolved'}
        if copy_checks:
            audit['concordant_fusion_copies'] = {d: sorted(ids) for d, ids in sorted(copy_checks.items())}
        groups = _support_groups(levels, votes)
        audit.update(protein_donors=sorted(votes), support_groups=groups)
        reliable = {h['donor'] for h in _projection_hits({'support': review.get('projection_support', ())},
                                                        projections, params)
                    if h['identity'] >= policy['minimum_identity'] and h['coverage'] >= policy['minimum_paired_coverage']
                    and h['donor'] not in copy_checks
                    and not any((p, h['donor']) in copy_ties for p in _merge_proteins(candidate))}
        minimum_groups, independent = policy['minimum_groups'], len(votes)
        if audit.get('forward_copy_ties'):
            minimum_groups = policy['forward_tie_minimum_groups']
            independent -= max(map(len, groups), default=0)
            audit.update(minimum_groups=minimum_groups, reliable_projection_donors=sorted(reliable),
                         votes_without_largest_group=independent)
        if not any(review['oriongeno_transcripts']) and len(reliable) < 2 and reliable.isdisjoint(votes):
            audit['reason'] = 'missing_verified_join'
            return
        if (independent < required or len(groups) < minimum_groups
                or sum(map(len, groups)) != len(votes) or set().union(*groups) != votes.keys()):
            audit['reason'] = 'insufficient_independent_merge_support'
            return
        audit['reason'] = 'supported_merge'
        del record['sequence_merge']
        if 'fallback' in record:
            audit['original_fallback'] = record['fallback']
        audit['original_excluded_protein_donors'] = record.get('excluded_protein_donors', {})
        record.update(basis=audit['route'], minimum_species=required, support=list(votes.values()),
                      support_groups=groups, fallback=audit,
                      excluded_protein_donors=audit['excluded_donors'])
        review.update(basis=audit['route'], support_groups=groups, fallback=audit)
        return votes

    def _check_source_architecture(self, species, candidates, best, batch, *, pending=None, protein_ranks=None,
                                   params=None, copy_ties=None, copy_checks=None, raw_ranks=None):
        pending = pending or {}
        copy_checks = copy_checks or {}
        fragments = defaultdict(list)
        for shape, candidate in candidates.items():
            if best.get(shape) or pending.get(shape):
                for gene, protein, retained in candidate['source_fragments']:
                    fragments[protein].append((shape, gene, retained))
        if raw_ranks is not None:
            # Only expose ranks for the fragments the earlier routes already inspect.
            protein_ranks.update((p, raw_ranks[p]) for p in fragments if raw_ranks[p])
        bridges = defaultdict(list)
        for shape, checks in copy_checks.items():
            bridges[candidates[shape]['protein']].append((shape, candidates[shape]['windows'], checks))
        aligned, separate, strong, spanning = {}, defaultdict(dict), set(), set()
        second_pass = fragments.keys() | bridges.keys() if bridges else fragments
        for protein, hit, traceback, start, length in self.alignments(
                species, second_pass, batch=batch, subject_intervals=True):
            donor, query = hit['donor'], hit['query']
            for shape, windows, checks in bridges.get(protein, ()):
                if query not in checks.get(donor, ()):
                    continue
                paired = _merge_paired_positions(hit, traceback, start, length, params)
                if paired is None or not bridges_paired(windows, paired):
                    continue
                coverage = {gene: len(window & paired) / len(window) for gene, window in windows.items()}
                if _strong_sequence_bridge(hit['identity'], len(paired) / length, coverage, params):
                    spanning.add((shape, donor, query))
            if protein not in fragments:
                continue
            if pending and raw_ranks is None:
                _offer(protein_ranks.setdefault(protein, {}), donor, query, hit['bitscore'])
            if hit['identity'] < .50 or hit['query_coverage'] < 2 / 3:
                continue
            paired = _paired_positions(traceback, start)
            for shape, gene, retained in fragments[protein]:
                if hit['coverage'] >= .85 and len(paired) >= .80 * len(protein):
                    rank = separate[shape, donor]
                    if gene not in rank or hit['bitscore'] > rank[gene][0]:
                        rank[gene] = (hit['bitscore'], {query})
                    elif hit['bitscore'] == rank[gene][0]:
                        rank[gene][1].add(query)
                selected = pending.get(shape, best[shape]).get(donor, {}).get('query')
                checking = query in copy_checks.get(shape, {}).get(donor, ())
                if query != selected and not checking:
                    copies = copy_ties and copy_ties.get((candidates[shape]['protein'], donor))
                    if not selected or not copies or query not in copies:
                        continue
                kept = len(paired & retained)
                if kept >= .90 * len(paired) and kept >= 15:
                    aligned[shape, donor, query, gene] = hit['subject_start'], hit['subject_end']
                    if ((query == selected or checking) and 'sequence_claims' in candidates[shape]
                            and kept >= .90 * len(protein)
                            and homology_supported(kept / len(protein), hit['identity'], params)):
                        strong.add((shape, donor, query, gene))
        verified = defaultdict(set)
        for shape, candidate in candidates.items():
            genes = [gene for gene, _, _ in candidate['source_fragments']]
            candidate.pop('separate_homologues', None)
            candidate.pop('strong_fragments', None)
            candidate.pop('unordered_copies', None)
            hits = pending.get(shape, best[shape])
            checks = copy_checks.get(shape, {})
            for donor in list(hits):
                query = hits[donor]['query']
                if donor in checks and all(_copy_supports_fusion(shape, donor, q, genes, spanning, strong, aligned)
                                           for q in checks[donor]):
                    verified[shape].add(donor)
                if copy_ties and 'sequence_claims' in candidate:
                    for other in copy_ties.get((candidate['protein'], donor), ()):
                        if other == query:
                            continue
                        spans = [aligned.get((shape, donor, other, gene)) for gene in genes]
                        if all(spans) and any(left[1] > right[0] for left, right in pairwise(spans)):
                            candidate.setdefault('unordered_copies', set()).add(donor)
                spans = [aligned.get((shape, donor, query, gene)) for gene in genes]
                if not all(spans) or any(left[1] > right[0] for left, right in pairwise(spans)):
                    reason = 'missing_retained_fragment' if not all(spans) else 'overlapping_or_unordered_fragments'
                    if 'decision' in candidate and donor in best[shape]:
                        candidate['decision'].setdefault('excluded_protein_donors', {})[donor] = reason
                    if shape in pending:
                        hits[donor]['fragment_exclusion'] = reason
                    best[shape].pop(donor, None)
                else:
                    if 'sequence_claims' in candidate and all((shape, donor, query, gene) in strong for gene in genes):
                        candidate.setdefault('strong_fragments', set()).add(donor)
                    hits[donor]['fragment_donor_intervals'] = [
                        {'gene_id': gene, 'start': start, 'end': end}
                        for gene, (start, end) in zip(genes, spans, strict=True)]
            for donor in self.panel['donors'][species]:
                ranks = separate.get((shape, donor), {})
                if not all(gene in ranks for gene in genes):
                    continue
                if 'sequence_claims' in candidate and len(set().union(*(ranks[g][1] for g in genes))) > 1:
                    candidate['separate_homologues'] = donor
                positions = self._positions(donor)
                # Tied paralogs cannot establish a separate, ordered architecture.
                if any(len(ranks[g][1]) != 1 for g in genes):
                    continue
                loci = [positions.get(next(iter(ranks[g][1]))) for g in genes]
                if all((gap := collinear_gap(a, b)) is not None and gap <= 10_000
                       for a, b in pairwise(loci)):
                    # An adjacent paralogue pair outside every flanked interval is
                    # informative only when the fused orthologue itself is localized.
                    projections = candidate.get('projected_queries', {})
                    span = candidate.get('checked')
                    if projections and span and self.relative_locus(
                            species, donor, span, [next(iter(ranks[g][1])) for g in genes]) == 'outside':
                        corroborated = [d for d, h in best[shape].items() if
                                        h['query'] in projections.get(d, ()) and self.relative_locus(
                                            species, d, span, [h['query']]) == 'inside']
                        if len(corroborated) >= 2 and sum(
                                h['query'] in projections.get(d, ()) for d, h in best[shape].items()) >= 3:
                            for d in corroborated:
                                best[shape][d]['flags'].append('separate_paralogs_outside_flanks:' + donor)
                            continue
                    if 'decision' in candidate:
                        candidate['decision'].update(reason='separate_collinear_donor_genes', opposing_donor=donor)
                    best[shape].clear()
                    break
        return verified

    def _positions(self, donor):
        if donor not in self.positions:
            bed = self.panel.get('positions', {}).get(donor)
            positions = {}
            if bed:
                with Path(bed).open() as handle:
                    positions = read_positions(handle)
            else:
                for locus in iter_loci(self.db, donor):
                    for model in locus['candidates']:
                        if model['origin'] == 'original' and model['quality']['valid_orf'] and model['blocks']:
                            blocks = model['blocks']
                            positions[model['candidate_id']] = (
                                model['source_gene_id'], model['seqid'], model['strand'],
                                min(b[0] for b in blocks), max(b[1] for b in blocks))
            self.positions[donor] = positions
        return self.positions[donor]

    def _outer_index(self, species, donor):
        if not self.flanking_blocks:
            return None
        combined = self.protein_evidence is not None
        cache_key = species, self.protein_boundary_mode, combined
        if self.outer_target != cache_key:
            self.outer_blocks.clear()
            self.last_regions.clear()
            self.outer_target = cache_key
        if donor not in self.outer_blocks:
            pair = self.flanking_blocks(species, donor)
            self.outer_blocks[donor] = outer_anchor_blocks(
                *pair, self._positions(donor), track_assignments=self.protein_boundary_mode != 'default' or combined,
                track_pairs=combined) if pair else None
        return self.outer_blocks[donor]

    def _flank_regions(self, species, donor, span):
        """Reuse only the current source interval per donor across alternative paths."""
        blocks = self._outer_index(species, donor)
        if not blocks:
            return ()
        key = span['seqid'], span['start'], span['end'], span['strand']
        previous = self.last_regions.get(donor)
        if previous is None or previous[0] != key:
            self.last_regions[donor] = key, outer_regions(blocks, span, 500_000)
        return self.last_regions[donor][1]

    def relative_locus(self, species, donor, span, queries):
        """Locate homologues between two outer anchors within 500 kb of each target edge."""
        regions = self._flank_regions(species, donor, span)
        if not regions or not queries:
            return None
        positions = self._positions(donor)
        if any(q not in positions for q in queries):
            return None
        if all(all(within_flanks(r[:3], positions[q]) and positions[q][2] == r[3] for q in queries)
               for r in regions):
            return 'inside'
        if all(outside_flanks(r[:3], positions, queries) for r in regions):
            return 'outside'
        return None

    def _internal_anchors(self, species, donor, span, owners, queries, *, primary_pair=False):
        """Prove a many-to-one join or a one-to-two native pair in one block."""
        index = self._outer_index(species, donor)
        if not index or donor == species:
            return None, 'missing_conserved_flanks'
        target, positions = index.target, self._positions(donor)
        sources = [_source_anchor(target, species, owner) for owner in owners]
        if None in sources or len(set(sources)) != len(owners):
            return None, 'unresolved_source_anchor'
        if any(q not in positions or q in getattr(positions, 'duplicates', ()) for q in queries):
            return None, 'unresolved_donor_anchor'
        pair = len(queries) == 2
        rivals = [q for q in queries if index.multiple_targets.get(q, 1) > len(sources)]
        if rivals and (not pair or primary_pair or len(rivals) != 1 or index.multiple_targets[rivals[0]] != 2):
            return None, 'rival_target_assignment'
        loci = [target[t] for t in sources]
        if (any(not 0 <= p[3] < p[4] for p in loci + [positions[q] for q in queries])
                or any(p[1:3] != (span['seqid'], span['strand']) or p[3] >= span['end'] or p[4] <= span['start']
                       for p in loci) or any(collinear_gap(a, b) is None for a, b in pairwise(loci))):
            return None, 'inconsistent_anchor_positions'
        if primary_pair or rivals:
            return _scored_pair_anchors(index, span, sources[0], positions, queries, rivals[0] if rivals else None)
        expected = tuple(sorted(queries))
        found = None
        for region, block, left, right, unique, internal in _outer_intervals(index, span, 500_000):
            links = block['links']
            if outside_flanks(region[:3], positions, queries):
                # Only an unrelated chromosome with no anchor at this source
                # can explain a disagreement about a short consecutive pair.
                if pair and (region[0] == positions[queries[0]][1] or internal or block['incomplete']
                             or any(t in links for t in sources)):
                    return None, 'competing_flanking_interval'
                continue
            if not all(within_flanks(region[:3], positions[q]) and positions[q][2] == region[3] for q in queries):
                return None, 'incompatible_anchor_orientation_or_overlap'
            if not any(t in links for t in sources):
                continue
            if (not unique or block['incomplete'] or (pair and internal != 2)
                    or any(len(links[a[4]]) != 1 for a in (left, right))
                    or any(p[3] < left[1] or p[4] > right[0] for p in loci)):
                return None, 'ambiguous_flanks'
            if any(t in links and links[t] != expected for t in sources):
                return None, 'rival_source_assignment'
            if not all(t in links for t in sources):
                continue
            found = {'target_ids': sources, 'outer_anchors': [list(left[4:]), list(right[4:])],
                     'donor_interval': list(region)}
        return (found, None) if found else (None, 'missing_internal_anchors')

    def _consecutive(self, donor, a, b):
        if donor not in self.ranks:
            chromosomes = defaultdict(list)
            for key, (_, chrom, _, start, end) in self._positions(donor).items():
                chromosomes[chrom].append((start, end, key))
            self.ranks[donor] = {key: i for loci in chromosomes.values()
                                 for i, (_, _, key) in enumerate(sorted(loci))}
        return abs(self.ranks[donor][a] - self.ranks[donor][b]) == 1

    def _rna_supported_donor_models(self, donor):
        if donor not in self.observed_fusions:
            counts = self.rna_counts.get(donor, {})
            direct, supported_loci = {}, defaultdict(dict)
            if counts:
                for locus in iter_loci(self.db, donor):
                    for candidate in locus['candidates']:
                        if candidate['origin'] != 'original' or not candidate['quality']['valid_orf']:
                            continue
                        blocks = tuple(tuple(b[:2]) for b in candidate['blocks'])
                        count = counts.get((candidate['seqid'], candidate['strand'], blocks))
                        if count and len(blocks) > 1:
                            direct[candidate['candidate_id']] = count
                            proteins = supported_loci[candidate['source_gene_id']]
                            protein = candidate['protein']
                            proteins[protein] = max(proteins.get(protein, 0), count)
            mapping = self.panel.get('id_maps', {}).get(donor)
            if mapping and supported_loci:
                with Path(mapping).open(newline='') as handle:
                    selected = {row['jcvi_id']: row['locus_id'] for row in csv.DictReader(handle, delimiter='\t')
                                if row['status'] == 'selected' and row['locus_id'] in supported_loci}
                direct = {identifier: supported_loci[selected[identifier]][protein]
                          for identifier, protein in self._proteins(donor)
                          if identifier in selected and protein in supported_loci[selected[identifier]]}
            elif mapping:
                direct = {}
            self.observed_fusions[donor] = direct
        return self.observed_fusions[donor]

    def _fallback_locus(self, species, donor, span, queries):
        locus = self.relative_locus(species, donor, span, queries)
        if locus is None and self._flank_regions(species, donor, span):
            # A partial overlap, incompatible orientation or disagreement between
            # intervals is different from having no flanking information.
            return 'ambiguous'
        return locus

    def _pilot_location(self, species, donor, span, queries):
        positions = self._positions(donor)
        if any(q not in positions or q in getattr(positions, 'duplicates', ()) for q in queries):
            return 'unresolved_position'
        location = self._fallback_locus(species, donor, span, queries)
        if location:
            return location
        index = self._outer_index(species, donor)
        if index and (index.assigned_donors.intersection(queries)
                      or not _all_bounds_examined(index, span, span['start'], span['end'], 0)):
            return 'ambiguous'
        return 'absent'

    def _projection_replication(self, species, candidate, best, ranks, shared, audit):
        """Recount exact paths without borrowing a vote from the paired alignments."""
        claims = candidate.get('projection_claims', {})
        donors, exclusions = [], []
        for path, protein in zip(candidate['paths'], candidate['proteins'], strict=True):
            eligible, excluded = [], {}
            for donor, queries in path['projection_queries'].items():
                if donor == species or len(queries) != 1 or donor in path['ambiguous_projections']:
                    continue
                query, = queries
                hit = best[protein].get(donor)
                if claims.get((donor, query)):
                    excluded[donor] = claims[donor, query]
                elif (donor, query) in shared:
                    excluded[donor] = 'rival_matching_locus'
                elif hit and _ambiguous_hit(hit, ranks[protein]):
                    excluded[donor] = 'ambiguous_protein_hit'
                elif hit and hit['query'] != query:
                    excluded[donor] = 'projection_query_mismatch'
                else:
                    locus = self._fallback_locus(species, donor, candidate['source_span'], queries)
                    if locus in (None, 'inside'):
                        eligible.append(donor)
                    else:
                        excluded[donor] = 'off_locus_projection' if locus == 'outside' else 'ambiguous_flanks'
            donors.append(sorted(eligible))
            exclusions.append(excluded)
        audit['projection_donors_by_part'] = donors
        if any(exclusions):
            audit['projection_exclusions_by_part'] = exclusions
        return min(map(len, donors))

    def _complementary_pair(self, species, donor, candidate, hits, ranks, shared, policy):
        """Classify a donor independently of the ordinary split and accession votes."""
        for protein, hit in zip(candidate['proteins'], hits, strict=True):
            if _ambiguous_hit(hit, ranks[protein]):
                return None, 'ambiguous_protein_hit'
            if not _full_length_hit(hit, policy):
                return None, 'insufficient_full_length_homology'
            if (donor, hit['query']) in shared:
                return None, 'rival_matching_locus'
        projected = candidate.get('projection_paths')
        if projected:
            matched, reason = _projection_matches(candidate, donor, hits)
            if reason:
                return None, reason
        a, b = (hit['query'] for hit in hits)
        positions = self._positions(donor)
        gap = collinear_gap(positions.get(a), positions.get(b))
        if gap is None or gap > 100_000:
            return None, 'noncollinear_or_distant_pair'
        consecutive = self._consecutive(donor, a, b)
        close = consecutive and gap <= 10_000
        if projected and not close:
            return None, 'not_short_consecutive_pair'
        locus = self._fallback_locus(species, donor, candidate['source_span'], [a, b])
        if locus == 'outside':
            return None, 'off_locus_pair'
        direct = None
        if locus == 'ambiguous' and close:
            if not projected and candidate.get('owner'):
                direct, _ = self._internal_anchors(species, donor, candidate['source_span'], [candidate['owner']], [a, b])
            if not direct:
                return None, 'ambiguous_flanks'
        if not close and locus is None:
            return None, 'missing_conserved_flanks'
        pair = _split_pair(donor, gap, *hits)
        pair.update(consecutive=consecutive, relative_locus=locus)
        if direct:
            pair['internal_anchors'] = direct
        anchor = close
        if projected:
            pair['matching_projection_parts'] = matched
            anchor = len(matched) == 2
        pair['pair_role'] = 'anchor' if anchor else 'complement'
        return pair, None

    def _primary_pair_support(self, species, candidate, pairs, groups, record):
        """Count only independently proven, non-short pairs. Never pool routes."""
        previous = record['fallback']
        excluded = {d: reason for d, reason in previous['excluded_donors'].items() if d not in pairs}
        excluded.update(dict.fromkeys(previous['anchor_species'], 'short_consecutive_pair'))
        votes = {}
        for donor, pair in pairs.items():
            hits = pair['first'], pair['second']
            if any(h['paired_coverage'] < .90 for h in hits):
                excluded[donor] = 'insufficient_paired_coverage'
                continue
            evidence, reason = self._internal_anchors(
                species, donor, candidate['source_span'], [candidate['owner']], [h['query'] for h in hits],
                primary_pair=True)
            if reason:
                excluded[donor] = reason
                continue
            votes[donor] = {**pair, 'pair_role': 'primary_pair', 'internal_anchors': evidence}
        inside = [d for d, pair in votes.items() if pair['relative_locus'] == 'inside']
        revised = fission_decision(groups, votes, {}, record['minimum_species'])
        if votes and not inside:
            revised['reason'] = 'missing_inside_primary_pair'
        audit = {'route': 'oriongeno_and_primary_donor_pairs', 'reason': revised['reason'],
                 'primary_pair_species': list(votes), 'inside_species': inside, 'excluded_donors': excluded}
        if revised['reason'] != 'supported_split':
            previous['primary_pairs'] = audit
            return
        audit.update(original_reason=record['reason'], complementary_reason=previous['reason'],
                     original_support_exclusions=record['support_exclusions'])
        record.update(revised, basis=audit['route'], fallback=audit, support=list(votes.values()),
                      support_exclusions=dict(Counter(excluded.values())))

    def _complementary_support(self, species, candidate, policy, best, ranks, shared, groups, record):
        """Try a fresh, stricter vote only after the ordinary evidence falls short."""
        projected = candidate.get('projection_paths')
        route = ('miniprot_and_complementary_donor_pairs' if projected else
                 'oriongeno_and_flanked_donor_pairs')
        audit = {'route': route, 'original_reason': record['reason']}
        record['fallback'] = audit
        if record['fusion_annotation_support'] or record.get('off_locus_fusion_donors'):
            audit['reason'] = 'competing_fusion'
            return
        if not groups:
            audit['reason'] = 'species_tree_unavailable'
            return
        if not candidate.get('source_span'):
            audit['reason'] = 'missing_source_span'
            return
        minimum = record['minimum_species']
        first, second = (best[protein] for protein in candidate['proteins'])
        votes, excluded, nonshort = {}, {}, {}
        for donor in sorted(first.keys() | second.keys()):
            if donor not in first or donor not in second:
                excluded[donor] = 'missing_paired_protein_hit'
                continue
            pair, reason = self._complementary_pair(
                species, donor, candidate, (first[donor], second[donor]), ranks, shared, policy)
            if reason:
                excluded[donor] = reason
                continue
            if not projected and pair['pair_role'] == 'complement':
                nonshort[donor] = pair
                if pair['relative_locus'] != 'inside':
                    excluded[donor] = 'ambiguous_flanks'
                    continue
            votes[donor] = pair
        anchors = [d for d, pair in votes.items() if pair['pair_role'] == 'anchor']
        complements = [d for d, pair in votes.items() if pair['pair_role'] == 'complement']
        audit.update(anchor_species=anchors, complementary_species=complements, excluded_donors=excluded)
        if _withhold_start(candidate, audit):
            return
        if not anchors:
            audit['reason'] = 'missing_exact_projected_pair' if projected else 'missing_short_consecutive_pair'
        elif not complements:
            audit['reason'] = 'missing_complementary_projection' if projected else 'missing_flanked_pair'
        else:
            revised = fission_decision(groups, votes, {}, minimum)
            audit['reason'] = revised['reason']
        if audit['reason'] != 'supported_split':
            if nonshort and candidate.get('owner'):
                self._primary_pair_support(species, candidate, nonshort, groups, record)
            return
        if projected and self._projection_replication(species, candidate, best, ranks, shared, audit) < minimum:
            audit['reason'] = 'insufficient_unambiguous_projections'
            return
        audit['original_support_exclusions'] = record['support_exclusions']
        record.update(revised, basis=route, support=list(votes.values()),
                      support_exclusions=dict(Counter(excluded.values())))

    def _boundary_flanks(self, species, donor, candidate, queries, pair):
        """Allow unclear markers or an exclusive source pair to abstain, never to vote."""
        reason = self._check_boundary_flanks(species, donor, candidate, queries, pair)
        if self.protein_evidence is None or reason not in ('ambiguous_flanks', 'lifted_source_assignment',
                                                           'rival_target_assignment'):
            return reason
        if pair['relative_locus'] == 'unresolved_position':
            return 'unresolved_position'
        span, owner = candidate['source_span'], candidate['owner']
        if any(self.relative_locus(species, donor, span, [q]) == 'outside' for q in queries):
            return 'off_locus_pair'
        index = self._outer_index(species, donor)
        if not index:
            return reason
        source = _source_anchor(index.target, species, owner)
        if source is None and (owner in getattr(index.target, 'by_locus', {})
                               or {owner, species + '_' + owner}.intersection(index.assigned_targets)):
            return 'unresolved_source_anchor'
        if _same_source_pair(index, source, span, self._positions(donor), queries):
            # An unplaced alternative ID is absent from the position-based alias index.
            if ({owner, species + '_' + owner} - {source}).intersection(index.assigned_targets):
                return 'unresolved_source_anchor'
            pair['same_source_links'] = [[source, q] for q in queries]
            return 'ambiguous_flanks'
        if reason != 'ambiguous_flanks':
            return reason
        if source in index.assigned_targets or index.assigned_donors.intersection(queries):
            return 'rival_target_assignment'
        blocks = index.overlapping(span)
        if (not _all_bounds_examined(index, span, span['start'], span['end'], len(blocks))
                or any(not (flanks := _block_flanks(block, span, 500_000)) or flanks[2] for block in blocks)):
            return 'unresolved_source_anchor'
        return reason

    def _check_boundary_flanks(self, species, donor, candidate, queries, pair):
        """Allow one clean enclosing interval or a genuine absence of local links."""
        location = pair['relative_locus']
        if location == 'outside':
            return 'off_locus_pair'
        if location not in ('absent', 'inside'):
            return 'ambiguous_flanks'
        index = self._outer_index(species, donor)
        if not index:
            return None
        owner, span = candidate['owner'], candidate['source_span']
        source = _source_anchor(index.target, species, owner)
        if source is None and (owner in getattr(index.target, 'by_locus', {})
                               or {owner, species + '_' + owner}.intersection(index.assigned_targets)):
            return 'unresolved_source_anchor'
        if location == 'absent':
            return 'ambiguous_flanks' if source in index.assigned_targets else None
        intervals = list(_outer_intervals(index, span, 500_000))
        if len(intervals) != 1:
            return 'ambiguous_flanks'
        region, block, left, right, unique, internal = intervals[0]
        positions = self._positions(donor)
        inverted = left[2] > right[2]
        if (not unique or not block['clean']
                or any(len(block['links'][t]) != 1 or d in index.multiple_targets
                       or not _oriented_link(index, positions, (t, d), inverted)
                       for t, d in (left[4:], right[4:]))
                or not _consistent_bounds(index, span, positions, [(block, left, right, internal, None)],
                                          require_local_reuse=True)):
            return 'ambiguous_flanks'
        # Outer bounds cannot legitimize a donor assigned to a different target,
        # or an internal target assigned to a third copy.
        linked = set(block['links'].get(source, ()))
        if (bool(linked) != (source in index.assigned_targets)
                or internal != len(linked) or linked != index.assigned_donors.intersection(queries)
                or source in index.reused_sources or source in index.unsafe_targets
                or any(q in index.multiple_targets or q in index.unsafe_donors
                       or positions[q][0] in index.donor_aliases for q in queries)):
            return 'rival_target_assignment'
        if linked:
            scores = block['scores']
            if scores and any(scores.get((source, q), (0, False))[1] for q in linked):
                return 'lifted_source_assignment'
            locus, chrom, strand, start, stop = index.target[source]
            if (locus in index.target_aliases or (chrom, strand) != (span['seqid'], span['strand'])
                    or not left[1] <= start < stop <= right[0] or start >= span['end'] or stop <= span['start']):
                return 'inconsistent_anchor_positions'
        pair['outer_anchors'] = [list(left[4:]), list(right[4:])]
        pair['donor_interval'] = list(region)
        return None

    def _boundary_pair(self, species, candidate, donor, hits, ranks, shared, policy, traces,
                       sequences, mapped, claims, pair, *, short_pair=False):
        queries = [h['query'] for h in hits]
        positions = self._positions(donor)
        if not boundaries.distinct_loci(donor, queries, positions, mapped):
            return 'unresolved_or_overlapping_loci'
        gap = collinear_gap(*(positions[q] for q in queries))
        consecutive = gap is not None and self._consecutive(donor, *queries)
        pair.update(gap_bases=gap, consecutive=consecutive)
        if consecutive and gap <= 10_000 and not short_pair:
            return 'short_consecutive_pair'
        location = pair['relative_locus']
        if location == 'inside' and gap is None:
            return 'incompatible_anchor_order'
        combined = self.protein_evidence is not None
        abstain = self._boundary_flanks(species, donor, candidate, queries, pair)
        if short_pair:
            index = self._outer_index(species, donor)
            if index is not None and not getattr(index, 'raw_replayed', False):
                return 'unverified_flank_comparison'
        elif (combined and abstain == 'rival_target_assignment' and self.split_busco is not None
                and candidate.get('split_busco', {}).get('reason') == busco.SUPPORTED):
            links = _exclusive_source_pair(self._outer_index(species, donor), species, candidate['owner'],
                                           candidate['source_span'], positions, queries)
            if links:
                pair.update(same_source_links=links, busco_original_exclusion=abstain)
                abstain = 'ambiguous_flanks'
        if abstain and (not combined or abstain != 'ambiguous_flanks'):
            return abstain
        # For the combined route a weak first hit or unclear flanks must
        # never hide a competing copy or contradictory claim on either hit.
        for part, end, protein, path, hit in zip(('first', 'second'), ('C', 'N'), candidate['proteins'],
                                                 candidate['paths'], hits, strict=True):
            key = donor, hit['query']
            top, score, _, runner = ranks[protein][donor]
            pair[part]['other_copy_bitscore'] = (runner if top == hit['query'] else score) or None
            if key in self._duplicate_queries() or _ambiguous_hit(hit, ranks[protein]):
                return 'ambiguous_protein_hit'
            if key in shared:
                return 'rival_matching_locus'
            claim = claims.get(key)
            if claim and claim != coding_shape(path):
                return claim if isinstance(claim, str) else 'conflicting_projection_query'
            if not _full_length_hit(hit, policy) or hit['paired_coverage'] < .90:
                abstain = abstain or 'insufficient_full_length_homology'
                if not combined:
                    return abstain
            if not sequences.get(key):
                return 'missing_or_duplicate_donor_protein'
            if abstain:
                continue
            trace = traces[protein, donor]
            proof = boundaries.terminal_proof(protein, sequences[key], trace, end)
            if not proof:
                pair[part]['unverified_bounds'] = trace[1]
                abstain = 'unverified_' + part + '_terminus'
                if not combined:
                    return abstain
                continue
            pair[part]['terminal_alignment'] = proof
        return abstain

    def _fixed_donor_forward(self, species, candidate, donors, best, ranks, shared, copy_ties, policy, traces,
                             sequences, mapped, claims, minimum, groups):
        """Keep the best two product hits fixed. Placement can describe, never replace, either hit."""
        pairs, excluded = {}, {}
        audit = {'route': boundaries.FIXED_DONOR, 'minimum_species': minimum,
                 'minimum_groups': boundaries.FIXED_DONOR_POLICY['minimum_groups'],
                 'checked_pairs': pairs, 'excluded_donors': excluded}
        for donor in sorted(donors):
            hits = [best[p].get(donor) for p in candidate['proteins']]
            # Inspect both halves and all near-best copies before a donor can abstain.
            copies = []
            for protein, hit in zip(candidate['proteins'], hits, strict=True):
                tied = copy_ties.get((protein, donor), {})
                queries = sorted(tied) if tied else [hit['query']] if hit else []
                copies.append(queries)
                if not hit:
                    continue
                if _ambiguous_hit(hit, ranks[protein]) and hit['query'] not in tied:
                    excluded[donor] = 'ambiguous_protein_hit'
                for query in queries:
                    key = donor, query
                    if key in self._duplicate_queries():
                        excluded[donor] = 'missing_or_duplicate_donor_protein'
                    elif key in shared:
                        excluded[donor] = 'rival_matching_locus'
                    elif key in claims:
                        excluded[donor] = 'conflicting_projection_query'
            if donor in excluded:
                continue
            ambiguous = any(len(part) > 1 for part in copies)
            if not all(hits):
                excluded[donor] = 'ambiguous_protein_hit' if ambiguous else 'missing_paired_protein_hit'
                continue
            queries = [h['query'] for h in hits]
            positions = self._positions(donor)
            owners = boundaries.donor_genes(donor, queries, positions,
                                            mapped if donor in self.panel.get('id_maps', {}) else None)
            gap = collinear_gap(*(positions.get(q) for q in queries))
            pair = pairs[donor] = _split_pair(donor, gap, *hits)
            if not owners:
                excluded[donor] = 'unresolved_or_same_donor_gene'
                continue
            if ambiguous:
                if any(not sequences.get((donor, q)) for q in queries):
                    excluded[donor] = 'missing_or_duplicate_donor_protein'
                elif not boundaries.distinct_copy_sets(donor, copies, positions, mapped, sequences):
                    excluded[donor] = 'unresolved_or_same_donor_gene'
                else:
                    excluded[donor] = 'ambiguous_protein_hit'
                    audit.setdefault('forward_copy_ties', {})[donor] = copies
                continue
            pair.update(donor_genes=owners, consecutive=gap is not None and self._consecutive(donor, *queries),
                        donor_positions=[positions.get(q) for q in queries],
                        relative_locus=(self._pilot_location(species, donor, candidate['source_span'], queries)
                                        if self.flanking_blocks else 'unavailable'))
            index = self._outer_index(species, donor)
            pair['anchored_queries'] = sorted(index.assigned_donors.intersection(queries)) if index else []
            for part, end, protein in zip(('first', 'second'), ('C', 'N'), candidate['proteins'], strict=True):
                hit = pair[part]
                hit['other_copy_bitscore'] = ranks[protein][donor][3] or None
                subject = sequences.get((donor, hit['query']))
                if not subject:
                    excluded[donor] = 'missing_or_duplicate_donor_protein'
                    break
                coverage = min(hit['coverage'], hit['paired_coverage'])
                if not homology_supported(coverage, hit['identity'], policy):
                    excluded.setdefault(donor, 'insufficient_full_length_homology')
                    continue
                trace = traces[protein, donor]
                proof = boundaries.terminal_proof(protein, subject, trace, end, allow_offset=True)
                if not proof:
                    hit['unverified_bounds'] = trace[1]
                    excluded.setdefault(donor, 'unverified_' + part + '_terminus')
                    continue
                hit['terminal_alignment'] = proof
                paired = proof['paired_residues'] / max(len(protein), len(subject))
                if not homology_supported(paired, proof['identity'], policy):
                    excluded.setdefault(donor, 'insufficient_full_length_homology')
        eligible = {d: p for d, p in pairs.items() if d not in excluded}
        audit['forward_groups'] = _support_groups(groups, eligible)
        audit['reason'] = boundaries.fixed_donor_exclusion(audit, eligible, audit['forward_groups'])
        return audit

    def _boundary_support(self, species, pending, result, best, ranks, shared, policy, groups, traces, claims,
                          fixed, reverse_policy, copy_ties, fixed_shared):
        """Recount from complete paired evidence, with one reverse search for this target."""
        wanted = defaultdict(set)
        donors = set(self.panel['donors'][species]) - {species}
        for candidate in (pending | fixed).values():
            first, second = (best[p] for p in candidate['proteins'])
            for d in donors & first.keys() & second.keys():
                wanted[d].update((first[d]['query'], second[d]['query']))
                for protein in candidate['proteins']:
                    wanted[d].update(copy_ties.get((protein, d), ()))
        maps = self.panel.get('id_maps', {})
        sequences, mapped = boundaries.donor_records(wanted, self._proteins, maps)
        reverse_queries, audits = {}, {}
        for key, candidate in pending.items():
            short_pair = result[key]['fallback']['reason'] == 'missing_flanked_pair'
            first, second = (best[p] for p in candidate['proteins'])
            pairs, excluded = {}, {}
            audits[key] = dict(checked_pairs=pairs, excluded_donors=excluded)
            for donor in sorted(donors):
                if donor not in first or donor not in second:
                    excluded[donor] = 'missing_paired_protein_hit'
                    # A missing second product gives no vote. A positive rival
                    # for the observed product must still block the new route.
                    if self.protein_evidence is not None:
                        for protein, path in zip(candidate['proteins'], candidate['paths'], strict=True):
                            hit = best[protein].get(donor)
                            if not hit:
                                continue
                            subject = donor, hit['query']
                            claim = claims.get(subject)
                            queries = [hit['query']]
                            location = self._pilot_location(species, donor, candidate['source_span'], queries)
                            conflict = self._boundary_flanks(species, donor, candidate, queries, {'relative_locus': location})
                            if (conflict not in (None, 'ambiguous_flanks') or subject in shared
                                    or subject in self._duplicate_queries() or _ambiguous_hit(hit, ranks[protein])
                                    or (claim and claim != coding_shape(path))):
                                excluded[donor] = 'conflicting_unpaired_hit'
                    continue
                hits = first[donor], second[donor]
                queries = [h['query'] for h in hits]
                pair = pairs[donor] = _split_pair(donor, None, *hits)
                pair['relative_locus'] = self._pilot_location(species, donor, candidate['source_span'], queries)
                reason = self._boundary_pair(species, candidate, donor, hits, ranks, shared, policy, traces,
                                             sequences, mapped if donor in maps else None, claims, pair,
                                             short_pair=short_pair)
                if reason:
                    excluded[donor] = reason
            if self.protein_evidence is not None:
                # Every reverse failure is a veto under these two policies. A
                # panel already failing the forward count cannot recover.
                forward = {d: pair for d, pair in pairs.items() if d not in excluded}
                decision = boundaries.short_pair_decision if short_pair else protein_policy.boundary_decision
                preliminary = decision(result[key], audits[key], forward, _support_groups(groups, forward))
                if preliminary['reason'] != 'supported_split':
                    preliminary['forward_groups'] = preliminary.pop('support_groups')
                    audits[key].update(preliminary)
                    if preliminary['reason'] == 'missing_verified_short_pair':
                        for d in preliminary['anchor_species']:
                            if d not in preliminary['inside_species']:
                                excluded[d] = preliminary['reason']
        fixed_audits = {}
        for key, candidate in fixed.items():
            rivals = fixed_shared if any((p, d) in copy_ties for p in candidate['proteins'] for d in donors) else shared
            audit = self._fixed_donor_forward(species, candidate, donors, best, ranks, rivals, copy_ties, policy,
                                              traces, sequences, mapped, claims, result[key]['minimum_species'], groups)
            fixed_audits[key] = audit
        for audit in (*audits.values(), *fixed_audits.values()):
            if audit.get('reason'):
                continue
            for donor, pair in audit['checked_pairs'].items():
                if donor not in audit['excluded_donors']:
                    for part in ('first', 'second'):
                        subject = donor, pair[part]['query']
                        reverse_queries[subject] = sequences[subject]
        reverse = {}
        if reverse_queries and self.db is not None:
            reverse = boundaries.reverse_search(
                reverse_queries, iter_loci(self.db, species), self.directory,
                self.panel.get('executable', {}).get('path'), self.cpus, run)
        for key, candidate in pending.items():
            record, audit = result[key], audits[key]
            if audit.get('reason'):
                record['fallback']['protein_boundary'] = audit
                continue
            short_pair = record['fallback']['reason'] == 'missing_flanked_pair'
            votes = boundaries.reciprocal_votes(candidate, audit, reverse, policy, short_pair=short_pair)
            excluded = audit['excluded_donors']
            evidence = (any(p['relative_locus'] != 'absent' for p in audit['checked_pairs'].values())
                        or bool(set(excluded.values()) & {'ambiguous_flanks', 'unresolved_source_anchor',
                                                         'off_locus_projection', 'conflicting_projection_query'}))
            support_groups = _support_groups(groups, votes)
            if short_pair:
                audit.update(boundaries.short_pair_decision(record, audit, votes, support_groups))
            elif self.protein_evidence is not None:
                pairs = audit['checked_pairs']
                extra = {d for d, p in pairs.items() if 'busco_original_exclusion' in p}
                if extra:
                    # A new adoption must also prove any other assigned
                    # abstentions, even those the original policy tolerated.
                    for d, pair in pairs.items():
                        if d not in extra and excluded.get(d) == 'ambiguous_flanks' and 'same_source_links' in pair:
                            queries = [pair[part]['query'] for part in ('first', 'second')]
                            if not _exclusive_source_pair(self._outer_index(species, d), species, candidate['owner'],
                                                          candidate['source_span'], self._positions(d), queries):
                                excluded[d] = 'unverified_same_source_links'
                audit.update(protein_policy.boundary_decision(record, audit, votes, support_groups))
                if extra:
                    audit['route'] = busco.BASIS
            else:
                audit.update(boundaries.route_decision(self.protein_boundary_mode, votes, support_groups,
                                                      record['minimum_species'], evidence))
            if audit['reason'] != 'supported_split':
                record['fallback']['protein_boundary'] = audit
                continue
            _apply_boundary_votes(record, audit, groups, votes)
        for key, candidate in fixed.items():
            record, audit = result[key], fixed_audits[key]
            if record['reason'] == 'supported_split':
                continue
            if not audit['reason']:
                votes = boundaries.reciprocal_votes(candidate, audit, reverse, reverse_policy, fixed_donor=True)
                audit['support_groups'] = _support_groups(groups, votes)
                audit['inside_species'] = [d for d, p in votes.items() if p['relative_locus'] == 'inside']
                audit['reason'] = boundaries.fixed_donor_exclusion(audit, votes, audit['support_groups'])
            if audit['reason']:
                record['fallback']['fixed_donor'] = audit
            else:
                audit['reason'] = 'supported_split'
                _apply_boundary_votes(record, audit, groups, votes)

    def fission_support(self, species, candidates, params, *, batch=None, accession_keys=(), boundary_claims=None, architectures=None):
        proteins = {protein for candidate in candidates.values()
                    for protein in (candidate['source_protein'], *candidate['proteins'])}
        source_windows = defaultdict(dict)
        for key, candidate in candidates.items():
            source_windows[candidate['source_protein']][key] = [
                (sum(1 << i for i in window), .80 * len(window)) for window in candidate['source_windows']]
        best = defaultdict(dict)
        runners_up = defaultdict(float)
        # A near-tied copy can invalidate a fallback even if the copy fails a
        # length or identity filter. Keep just two distinct scores per donor.
        ranks = {p: {} for c in candidates.values() for p in c['proteins']}
        spanning = defaultdict(dict)
        spanning_loci = defaultdict(lambda: defaultdict(set))
        spanning_rna_donors = defaultdict(lambda: defaultdict(set))
        if self.protein_evidence is not None and architectures is None:
            architectures = assess_proposals(self.protein_evidence, candidates)
        pilot = (self.protein_boundary_mode != 'default' or self.protein_evidence is not None) and any(
            key not in accession_keys and boundaries.native_pair(c)
            and (self.protein_evidence is None or architectures[key]['reason'] == 'concordant_split')
            for key, c in candidates.items())
        traces, pending, fixed, copy_ties = {}, {}, {}, {}
        options = {'trace_bounds': True} if pilot else {}
        if pilot and batch is not None and not proteins.issubset(batch):
            raise ValueError('Incomplete split protein search batch')
        for protein, hit, traceback, start, length in self.alignments(species, proteins, batch=batch, **options):
            if hit['donor'] == species:
                continue
            if pilot:
                hit = hit.copy()
                bounds = hit.pop('bounds', None)
            if protein in ranks:
                _offer(ranks[protein], hit['donor'], hit['query'], hit['bitscore'])
                if pilot and self.protein_evidence is not None:
                    _track_copy_ties(copy_ties, protein, hit, ranks[protein][hit['donor']])
            if hit['identity'] < .45 or hit['coverage'] < .65:
                continue
            windows_by_candidate = source_windows.get(protein) if hit['identity'] >= .50 else None
            count = mask = 0
            for offset, size in _paired_runs(traceback, start):
                count += size
                if windows_by_candidate:
                    mask |= ((1 << size) - 1) << offset
            proportion = count / length
            if proportion < .60:
                continue
            donor = hit['donor']
            if windows_by_candidate and proportion >= .80:
                for key, windows in windows_by_candidate.items():
                    if not all((mask & window).bit_count() >= minimum for window, minimum in windows):
                        continue
                    if self.flanking_blocks:
                        spanning_loci[key][donor].add(hit['query'])
                    if donor in self.rna_counts:
                        spanning_rna_donors[key][donor].add(hit['query'])
                    previous = spanning[key].get(donor)
                    if previous is None or (hit['bitscore'], hit['query']) > (previous['bitscore'], previous['query']):
                        spanning[key][donor] = {**hit, 'paired_coverage': proportion}
            previous = best[protein].get(donor)
            if previous and hit['query'] != previous['query']:
                runners_up[protein, donor] = max(runners_up[protein, donor], min(hit['bitscore'], previous['bitscore']))
            if previous is None or hit['bitscore'] > previous['bitscore']:
                best[protein][donor] = {**hit, 'paired_coverage': proportion, 'tied': False}
                if pilot and protein in ranks:
                    traces[protein, donor] = traceback, bounds
            elif hit['bitscore'] == previous['bitscore'] and hit['query'] != previous['query']:
                previous['tied'] = True

        result = {}
        flank_indices = {}
        shared_hits = None
        # These forward floors apply only to fallbacks. Keep stricter species profiles.
        pair_policy = {**params, 'minimum_coverage': max(boundaries.PAIR_COVERAGE, params.get('minimum_coverage', 0)),
                       'minimum_identity': max(boundaries.PAIR_IDENTITY, params.get('minimum_identity', 0))}
        groups = self.panel.get('sister_clades', {}).get(species, [])
        minimum = max(2, params['min_support'])
        for key, candidate in candidates.items():
            opposed = spanning[key]
            first, second = (best[protein] for protein in candidate['proteins'])
            support, extended = {}, {}
            projected = candidate.get('projection_paths')
            ambiguous = set()
            paired_donors = first.keys() & second.keys()
            exclusions = Counter()
            if projected:
                left, right = candidate['paths']
                ambiguous.update(left['ambiguous_projections'] | right['ambiguous_projections'])
                joint = left['projection_queries'].keys() & right['projection_queries'].keys()
                if joint - paired_donors:
                    exclusions['missing_paired_protein_hit'] = len(joint - paired_donors)
            elif unpaired := first.keys() ^ second.keys():
                exclusions['missing_paired_protein_hit'] = len(unpaired)
            for donor in sorted(paired_donors):
                a, b = first[donor], second[donor]
                if a['tied'] or b['tied'] or (projected and any(
                        runners_up[protein, donor] >= .95 * hit['bitscore']
                        for protein, hit in zip(candidate['proteins'], (a, b), strict=True))):
                    ambiguous.add(donor)
                    exclusions['ambiguous_protein_hit'] += 1
                    continue
                if projected:
                    if (a['query'] not in left['projection_queries'].get(donor, ())
                            or b['query'] not in right['projection_queries'].get(donor, ())):
                        exclusions['projection_query_mismatch'] += 1
                        continue
                    if not all(homology_supported(h['coverage'], h['identity'], params) for h in (a, b)):
                        exclusions['insufficient_homology'] += 1
                        continue
                    if self.relative_locus(species, donor, candidate['source_span'], [a['query'], b['query']]) == 'outside':
                        exclusions['off_locus_pair'] += 1
                        continue
                positions = self._positions(donor)
                gap = collinear_gap(positions.get(a['query']), positions.get(b['query']))
                if gap is None or gap > 100_000:
                    exclusions['noncollinear_or_distant_pair'] += 1
                    continue
                bucket = support
                if gap > 10_000:
                    if not self.flanking_blocks or not self._consecutive(donor, a['query'], b['query']):
                        exclusions['unconfirmed_extended_pair'] += 1
                        continue
                    bucket = extended
                bucket[donor] = _split_pair(donor, gap, a, b)
            # Treat donor species with both architectures as ambiguous at this locus.
            unambiguous = {name: hit for name, hit in support.items() if name not in opposed}
            decision = fission_decision(groups, unambiguous, opposed, minimum)
            if (extended and not opposed and len(support) + len(extended) >= max(3, minimum)
                    and decision['reason'] in ('insufficient_collinear_donor_species', 'split_support_on_one_sister_branch')):
                combined = {**support, **extended}
                revised = fission_decision(groups, combined, opposed, minimum)
                if revised['reason'] == 'supported_split':
                    localized_pairs = []
                    for d, h in combined.items():
                        a, b = h['first']['query'], h['second']['query']
                        if self._consecutive(d, a, b) and self.relative_locus(
                                species, d, candidate['source_span'], [a, b]) == 'inside':
                            localized_pairs.append(d)
                    if len(localized_pairs) >= 2:
                        support = unambiguous = combined
                        decision = {**revised, 'syntenic_adjacent_pairs': sorted(localized_pairs)}
            excluded = []
            localized = {}
            if self.flanking_blocks and (len(support) >= minimum or key in accession_keys) and opposed:
                for donor in sorted(opposed):
                    if donor not in flank_indices:
                        inputs = self.flanking_blocks(species, donor)
                        flank_indices[donor] = (flanking_anchor_index(*inputs, self._positions(donor), params['max_interval'])
                                                if inputs else None)
                    flank = flank_indices[donor]
                    if not flank:
                        continue
                    region = uniquely_flanked_locus(flank, candidate['source_span'])
                    positions = self._positions(donor)
                    if region:
                        localized[donor] = {q for q in spanning_loci[key][donor] if q in positions
                                            and within_flanks(region, positions[q])}
                        if localized[donor]:
                            opposed[donor]['within_syntenic_flanks'] = True
                    if region and donor in spanning_rna_donors[key]:
                        observed = self._rna_supported_donor_models(donor)
                        count, query = max(((observed[q], q) for q in spanning_rna_donors[key][donor] & observed.keys()
                                             if q in positions and within_flanks(region, positions[q])), default=(0, ''))
                        if count >= 2:
                            opposed[donor].update(syntenic_rna_witnesses=count, syntenic_rna_query=query)
                    if region and outside_flanks(region, positions, spanning_loci[key][donor]):
                        excluded.append(donor)
                        del opposed[donor]
                        if donor in support and all(within_flanks(region, positions[h['query']])
                                                    for h in (support[donor]['first'], support[donor]['second'])):
                            unambiguous[donor] = support[donor]
                decision = fission_decision(groups, unambiguous, opposed, minimum)
                if excluded:
                    decision['off_locus_fusion_donors'] = excluded
            rna_donors = set(decision['closest_informative_species']) & opposed.keys() & spanning_rna_donors[key].keys()
            for donor in rna_donors:
                representative = opposed[donor]['query']
                verified = self._rna_supported_donor_models(donor)
                witness = representative
                count = verified.get(representative, 0)
                if donor in localized:
                    count, witness = max(((verified[q], q) for q in localized[donor] & verified.keys()),
                                         default=(0, representative))
                elif count < 2 and verified:
                    # A lower-scoring isoform of the same locus can supply the
                    # RNA witness. Evidence from other paralogous loci cannot.
                    positions = self._positions(donor)
                    position = positions.get(representative)
                    if position is not None:
                        alternatives = [(verified[candidate], candidate)
                                        for candidate in spanning_rna_donors[key][donor] & verified.keys()
                                        if (other := positions.get(candidate)) is not None and other[:3] == position[:3]]
                        count, witness = max(alternatives, default=(count, witness))
                opposed[donor]['rna_witnesses'] = count
                if witness != representative:
                    opposed[donor]['rna_supported_query'] = witness
            if rna_donors:
                decision.update(fission_decision(groups, unambiguous, opposed, minimum))
            insufficient = decision['reason'] in _HELD_SPLITS
            if insufficient:
                if support.keys() & opposed.keys():
                    exclusions['competing_fusion'] = len(support.keys() & opposed.keys())
                if extended:
                    exclusions['unconfirmed_extended_pair'] += len(extended)
                decision.update(minimum_species=minimum, support_exclusions=dict(exclusions))
                if projected:
                    decision['common_projection_donors'] = sorted(joint)
                else:
                    decision['paired_protein_donors'] = sorted(paired_donors)
            result[key] = {**decision, 'support': list(unambiguous.values()),
                           'fusion_annotation_support': [opposed[donor] for donor in sorted(opposed)],
                           'ambiguous_donor_species': sorted(ambiguous | (support.keys() & opposed.keys()))}
            if self.protein_evidence is not None:
                result[key]['protein_evidence'] = architectures[key]
                if 'split_busco' in candidate:
                    result[key]['split_busco'] = candidate['split_busco']
            if insufficient and key not in accession_keys:
                if shared_hits is None:
                    shared_hits = _shared_split_hits(candidates, best, pair_policy)
                self._complementary_support(species, candidate, pair_policy, best, ranks, shared_hits, groups, result[key])
                fallback = result[key]['fallback']['reason']
                if (pilot and boundaries.native_pair(candidate)
                        and (fallback == 'missing_short_consecutive_pair'
                             or (self.protein_evidence is not None and fallback == 'missing_flanked_pair'))):
                    if self.protein_evidence is not None and self.flanking_blocks is None:
                        result[key]['fallback']['protein_boundary'] = {'reason': 'missing_flank_verification'}
                    elif self.protein_evidence is None or architectures[key]['reason'] == 'concordant_split':
                        pending[key] = candidate
            if self.protein_evidence is not None:
                audit = result[key]['protein_evidence']
                if (result[key]['reason'] == 'supported_split'
                        and (audit['intact_fusion_hog'] or audit['strong_fusion_hit'])):
                    audit['conflicts'].append('panel_split_vs_fusion')
                if opposed and (audit['distinct_intact_hogs'] or audit['separate_swissprot']):
                    audit['conflicts'].append('panel_fusion_vs_split')
                if (insufficient and key not in accession_keys and pilot
                        and _fixed_donor_candidate(candidate, result[key])):
                    fixed[key] = candidate
        if pending or fixed:
            fixed_shared = (_shared_split_hits(candidates, best, pair_policy, copy_ties)
                            if fixed and copy_ties else shared_hits)
            floor = boundaries.FIXED_DONOR_POLICY['minimum_reverse_coverage']
            reverse_policy = dict(pair_policy, minimum_coverage=max(floor, params.get('minimum_coverage', 0)))
            self._boundary_support(species, pending, result, best, ranks, shared_hits, pair_policy, groups,
                                   traces, boundary_claims or {}, fixed, reverse_policy, copy_ties, fixed_shared)
        return result


class _BedPositions(dict):
    """Track conflicts separately so legacy coordinate lookups stay unchanged."""

    def __init__(self):
        super().__init__()
        self.duplicates = set()
        self.by_locus = {}


def read_positions(lines, mapping=()):
    positions = _BedPositions()
    for line in lines:
        seqid, a, b, identifier, _, strand = line.rstrip().split('\t')
        if identifier in positions:
            positions.duplicates.add(identifier)
        positions[identifier] = (identifier, seqid, strand, int(a), int(b))
    for row in csv.DictReader(mapping, delimiter='\t'):
        if row['status'] == 'selected' and row['locus_id']:
            owner, identifier = row['locus_id'], row['jcvi_id']
            if positions.by_locus.setdefault(owner, identifier) != identifier:
                positions.by_locus[owner] = None
            if identifier in positions:
                locus, *location = positions[identifier]
                if locus not in (identifier, owner):
                    positions.duplicates.add(identifier)
                positions[identifier] = (owner, *location)
    return positions


def _source_anchor(positions, species, owner):
    canonical = species + '_' + owner.removeprefix(species + '_')
    ids = {t for t in (owner, canonical) if t in positions}
    if owner in getattr(positions, 'by_locus', {}):
        ids.add(positions.by_locus[owner])
    if len(ids) == 1:
        identifier, = ids
        if (identifier in positions and identifier not in getattr(positions, 'duplicates', ())
                and positions[identifier][0] in (identifier, owner)):
            return identifier
    return None


def outside_flanks(region, positions, hits):
    seqid, start, end = region
    return all((pos := positions.get(hit)) is not None
               and (pos[1] != seqid or pos[4] <= start or pos[3] >= end) for hit in hits)


def within_flanks(region, position):
    seqid, start, end = region
    return position[1] == seqid and start <= position[3] and position[4] <= end
