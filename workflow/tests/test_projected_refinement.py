"""Synthetic rescue projections, with no separate native genome predictions."""
import hashlib
import json
import sys
from collections import defaultdict
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'support'))
refine = import_module('gene_model_refinement')
splits = refine.refinement_native_splits
rescue = refine.rescue
architecture = rescue.rescue_architecture


class Genome:
    def __init__(self, dna):
        self.dna = dna

    def get_reference_length(self, seqid):
        return len(self.dna)

    def fetch(self, seqid, start, end):
        return self.dna[start:end]


def source_model(owner, blocks, cds, strand):
    model = dict(candidate_id=owner + '.t', source_transcript_id=owner + '.t', source_gene_id=owner,
                 seqid='c', strand=strand, origin='original', blocks=blocks, cds=cds)
    model['quality'] = refine.validate_candidate(model)
    return model


def ownership(models):
    return rescue.OwnershipIndex(dict(gene_id=m['source_gene_id'], seqid='c', strand=m['strand'],
                                      start=min(b[0] for b in m['blocks']), end=max(b[1] for b in m['blocks']),
                                      cds=[b[:2] for b in m['blocks']]) for m in models)


def projection(query, donor, blocks, strand, sequence, owners):
    return dict(seqid='c', strand=strand, cds=blocks, sequence=sequence,
                start=min(b[0] for b in blocks), end=max(b[1] for b in blocks),
                coverage=1., identity=1., frameshift=False, problems=['overlap_existing_annotation'],
                revision_owner_ids=owners, evidence=dict(donor=donor, query=query))


def setup_search(tmp_path, case):
    panel = {'donors': {'target': ['d1', 'd2']},
             'sister_clades': {'target': [[['d1']], [['d2']]]}}
    if case == 'one_branch':
        panel['sister_clades']['target'] = [[['d1', 'd2']]]
    search = splits.DonorSearch(panel, None, tmp_path / 'search', 1)
    for donor in ('d1', 'd2'):
        search.positions[donor] = {'x': ('x', 'c', '+', 10, 370), 'y': ('y', 'c', '+', 430, 760),
                                   'xy': ('xy', 'c', '+', 10, 760)}
    return search


def hit(protein, donor, query, start=0, length=None):
    n = len(protein)
    return (protein, dict(donor=donor, query=query, bitscore=100, coverage=n / (length or n), identity=1.,
                          query_coverage=1., subject_start=start, subject_end=start + n), str(n), 0, length or n)


@pytest.mark.parametrize(('case', 'reason'), [
    ('plus', 'split_applied'), ('minus', 'split_applied'), ('fusion', 'insufficient_collinear_donor_species'),
    ('one_branch', 'split_support_on_one_sister_branch'), ('tie', 'insufficient_collinear_donor_species'),
    ('unlinked', 'insufficient_collinear_donor_species'), ('wrong_query', 'insufficient_collinear_donor_species'),
    ('same_copy', 'insufficient_collinear_donor_species'), ('ambiguous', 'insufficient_unambiguous_projections'),
    ('protected', 'ineligible_or_protected_source'), ('wrong_frame', 'insufficient_in_frame_overlap'),
    ('checksum', 'projection_cds_mismatch'), ('rna', 'possible_target_fusion_one_rna_witness'),
    ('junction', 'possible_target_fusion_replicated_junction'), ('strict', 'insufficient_unambiguous_projections'),
    ('short', 'short_coding_intron'), ('near_tie', 'insufficient_collinear_donor_species'),
    ('missing_hit', 'insufficient_collinear_donor_species'), ('weak_hit', 'insufficient_collinear_donor_species'),
])
def test_projected_fission_without_native(tmp_path, monkeypatch, case, reason):
    strand = '-' if case == 'minus' else '+'
    left = 'ATG' + 'GCT' * 118 + 'GTTTAA'
    right = 'ATG' + 'CAA' * 109 + 'TAA'
    dna = left + 'AC' * 32 + 'AG' + right
    a, b, head = [0, len(left), 0], [len(dna) - len(right), len(dna), 0], [0, len(left) - 6, 0]
    if strand == '-':
        a, b, head = ([len(dna) - y, len(dna) - x, 0] for x, y, _ in (a, b, head))
        dna = str(Seq(dna).reverse_complement())
    if case == 'short':
        dna = left[:-6] + 'GTCCCCCCAG' + left[-6:] + dna[len(left) + 10:]
    original = source_model('fusion', [head, b], left[:-6] + right, strand)
    if case == 'protected':
        original['quality']['annotated_exception'] = 'annotated_pseudogene'
    index = ownership([original])
    models = [projection(query, donor, [block], strand, sequence, ['fusion'])
              for query, block, sequence in [('x', a, left), ('y', b, right)] for donor in ('d1', 'd2')]
    if case == 'short':
        for model in models[:2]:
            model.update(cds=[head, [head[1] + 10, len(left) + 10, 0]], end=len(left) + 10)
    rows = architecture.fission_paths(models, 'target', index)
    assert len(rows) == 2 and all(len(row['support']) == 2 for row in rows)
    if case == 'ambiguous':
        rows[0]['support'].append(dict(rows[0]['support'][0], query='duplicate'))
    elif case == 'wrong_frame':
        rows[0]['cds'][0][2] = 1
    elif case == 'checksum':
        rows[0]['cds_sha256'] = '0' * 64
    search = setup_search(tmp_path, case)
    if case == 'unlinked':
        search.positions['d2']['y'] = ('y', 'other', '+', 430, 760)
    if case == 'same_copy':
        search.positions['d2']['y'] = ('x', 'c', '+', 430, 760)
    alignments = []
    for donor in ('d1', 'd2'):
        for sequence, query in ((left, 'x'), (right, 'y')):
            protein = str(Seq(sequence).translate())[:-1]
            if case == 'missing_hit' and donor == 'd1' and query == 'x':
                continue
            if case == 'wrong_query' and donor == 'd1' and query == 'x':
                query = 'other'
            alignments.append(hit(protein, donor, query))
            if case == 'weak_hit' and donor == 'd1' and query == 'x':
                alignments[-1][1]['identity'] = .47
            if case in ('tie', 'near_tie') and donor == 'd2':
                alternative = hit(protein, donor, 'alternative')
                alternative[1]['bitscore'] = 96 if case == 'near_tie' else 100
                alignments.append(alternative)
    if case == 'fusion':
        alignments.append(hit(original['protein'], 'd1', 'xy'))
    monkeypatch.setattr(search, 'alignments', lambda *args, **kwargs: iter(alignments))
    monkeypatch.setattr(refine, 'iter_loci', lambda *_: [dict(gene_id='target_fusion', candidates=[original])])
    selected = {'target_fusion': {'candidate_id': original['candidate_id']}}
    request = {'sources': {'target': dict(gff='unused', genetic_code=1)}, 'projected_fissions': {'target': rows},
               'parameters': dict(refine.DEFAULTS, min_support=3 if case == 'strict' else 2)}
    counts = {refine.rna_candidate_key(original, 'target'): 1} if case == 'rna' else {}
    if case == 'junction':
        request['rna_bams'] = {'target': [{}]}

        def witnesses(*args, bridge_witnesses=None):
            if bridge_witnesses:
                bridge_witnesses['c', strand, head[1], b[0]].update({'r1': (1, 2), 'r2': (2, 3)})
            return {}
        monkeypatch.setattr(refine, 'native_rna_counts', witnesses)
    decisions = []
    genes, _, _, _, audit = refine._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, genome=Genome(dna), ownership=index,
        fission_decisions=decisions, rna_counts=counts)
    assert [r['reason'] for r in decisions] == [reason] * (2 if case == 'strict' else 1)
    exclusions = {'fusion': 'competing_fusion', 'tie': 'ambiguous_protein_hit', 'near_tie': 'ambiguous_protein_hit',
                  'missing_hit': 'missing_paired_protein_hit', 'weak_hit': 'insufficient_homology',
                  'wrong_query': 'projection_query_mismatch', 'unlinked': 'noncollinear_or_distant_pair',
                  'same_copy': 'noncollinear_or_distant_pair'}
    if case in exclusions:
        assert decisions[0]['support_exclusions'] == {exclusions[case]: 1}
        assert decisions[0]['common_projection_donors'] == ['d1', 'd2']
    if case == 'strict':
        assert all(d['projection_donors'] == ['d1', 'd2'] and d['minimum_species'] == 3 for d in decisions)
    if reason != 'split_applied':
        assert not genes and not audit and len(selected) == 1
        return
    assert [g['candidates'][0]['cds'] for g in genes] == [left, right]
    assert len(audit) == 1 and len(audit[0]['support']) == 2
    assert all('oriongeno' not in g['candidates'][0]['support'] for g in genes)
    assert {r['reason'] for k, r in selected.items() if k != 'target_fusion'} == {'miniprot_and_collinear_donor_gene_pairs'}


@pytest.mark.parametrize(('fission', 'length', 'start', 'end', 'accepted'), [
    (True, 310, 162, 310, True),   # LAST reports both endpoints inclusively.
    (True, 310, 161, 310, False),
    (True, 400, 162, 340, True),   # 85% union coverage
    (True, 400, 162, 339, False),
    (False, 400, 162, 300, True),  # 75% union coverage
    (False, 400, 162, 299, False),
    (False, 400, 161, 300, False),
])
def test_complementary_targets_terminal_overlap(tmp_path, fission, length, start, end, accepted):
    path, bed = tmp_path / 'target.query.last', tmp_path / 'genes.bed'
    bed.write_text('c\t0\t486\tx\t0\t+\nc\t500\t1100\ty\t0\t+\n')
    size = end - start + 1
    path.write_text('xy x 99.4 162 1 0 1 162 1 162 0 300\n'
                    f'xy y 100 {size} 0 0 {start} {end} 1 {size} 0 280\n')
    long, short = {'xy': length}, {'x': 162, 'y': size}
    counts = defaultdict(int)
    hits = list(architecture.complementary_targets(
        path, fission, long if fission else short, short if fission else long, bed, bed,
        {'xy': 'xy', 'x': 'x', 'y': 'y'}, 'd1', refine.DEFAULTS, counts))
    expected = [(('xy',), 'd1', q, False) for q in ('x', 'y')] if fission else [(('x', 'y'), 'd1', 'xy', False)]
    assert hits == (expected if accepted else [])
    assert dict(counts) == ({} if accepted else {'noncomplementary_fragments': 1})


def test_fragment_ranks_match_distinct_partner_maxima():
    ranks, maxima = {}, {}
    for partner, score in [('a', 90), ('a', 85), ('b', 95), ('c', 99), ('b', 100), ('a', 100),
                           ('b', 101), ('b', 102), ('d', 20), ('c', 102), ('e', 102), ('a', 110)]:
        architecture._offer(ranks, 'short', partner, score)
        maxima[partner] = max(score, maxima.get(partner, 0))
        first, top, second, runner_up = ranks['short']
        assert first != second
        assert (top, runner_up) == (maxima[first], maxima.get(second, 0))
        assert [top, runner_up] == sorted([*maxima.values(), 0], reverse=True)[:2]


@pytest.mark.parametrize('target_first', [True, False])
@pytest.mark.parametrize('weak_first', [True, False])
@pytest.mark.parametrize(('split_score', 'merge_score', 'split_ambiguous', 'merge_ambiguous'), [
    (190, 189.99, True, False),
    (189.99, 230, False, True),
    (251, 190, True, True),
])
def test_complementary_targets_rank_weak_hits_in_both_directions(
        tmp_path, target_first, weak_first, split_score, merge_score, split_ambiguous, merge_ambiguous):
    # The two proteins named x belong to different species and have independent rivals.
    targets = {'fusion': 240, 'x': 120, 'z': 120, 'equal': 120, 'low': 240}
    donors = {'joined': 240, 'x': 120, 'y': 120, 'copy': 240, 'other': 240}
    pairs = [
        ('fusion', 'x', 100, 1, 120, 1, 120, 200),
        ('fusion', 'y', 100, 121, 240, 1, 120, 200),
        ('x', 'joined', 100, 1, 120, 1, 120, 200),
        ('z', 'joined', 100, 1, 120, 121, 240, 200),
    ]
    weak = [
        ('equal', 'x', 100, 1, 120, 1, 120, split_score),  # Equal lengths still compete.
        ('low', 'x', 49, 1, 120, 1, 120, 100),
        ('x', 'copy', 49, 1, 120, 1, 120, merge_score),
        ('x', 'copy', 49, 1, 120, 1, 120, 10),
        ('x', 'other', 100, 1, 95, 1, 120, 185),
        # Higher scores for the same partner cannot change the qualifying score of 200.
        ('fusion', 'x', 49, 1, 120, 1, 120, 250),
        ('x', 'joined', 100, 1, 120, 1, 47, 230),
    ]
    path, bed = tmp_path / 'target.query.last', tmp_path / 'genes.bed'
    bed.write_text('c\t0\t360\tx\t0\t+\nc\t400\t760\ty\t0\t+\nc\t400\t760\tz\t0\t+\n')
    with path.open('w') as handle:
        for a, b, identity, a0, a1, b0, b1, score in (weak + pairs if weak_first else pairs + weak):
            if not target_first:
                a, b, a0, a1, b0, b1 = b, a, b0, b1, a0, a1
            handle.write(f'{a} {b} {identity} 120 0 0 {a0} {a1} {b0} {b1} 0 {score}\n')
    counts = defaultdict(int)
    assert list(architecture.complementary_targets(
        path, target_first, targets, donors, bed, bed, {key: key for key in targets}, 'd1', refine.DEFAULTS, counts,
    )) == [
        (('x', 'z'), 'd1', 'joined', merge_ambiguous),
        (('fusion',), 'd1', 'x', split_ambiguous),
        (('fusion',), 'd1', 'y', split_ambiguous),
    ]
    assert dict(counts) == {'weak_fragment_alignment': 6, 'ambiguous_projection': split_ambiguous + merge_ambiguous}


@pytest.mark.parametrize('direction', ['one_to_many', 'many_to_one'])
@pytest.mark.parametrize('reverse', [True, False])
@pytest.mark.parametrize('case', ['positive', 'duplicate', 'paralog', 'inverted'])
def test_complementary_hits_nominate_but_never_vote(tmp_path, direction, reverse, case):
    fission = direction == 'one_to_many'
    long, short = {'xy': 240}, {'x': 120, 'y': 120}
    if case == 'duplicate':
        long['xy2'] = 240
    path, bed = tmp_path / 'target.query.last', tmp_path / 'genes.bed'
    bed.write_text('c\t0\t360\tx\t0\t+\nc\t430\t790\ty\t0\t' + ('-' if case == 'inverted' else '+') + '\n')
    rows = []
    for key in long:
        for fragment, start in [('x', 1), ('y', 1 if case == 'paralog' else 121)]:
            a, b = (key, start, start + 119), (fragment, 1, 120)
            if fission == reverse:
                a, b = b, a
            rows.append(f'{a[0]} {b[0]} 100 120 0 0 {a[1]} {a[2]} {b[1]} {b[2]} 0 250\n')
    path.write_text(''.join(rows))
    counts, nominations = defaultdict(int), defaultdict(dict)
    for donor in ('d1', 'd2'):
        for owners, species, query, ambiguous in architecture.complementary_targets(
                path, not reverse, long if fission else short, short if fission else long, bed, bed,
                {key: key for key in [*long, *short]}, donor, refine.DEFAULTS, counts):
            nominations[owners][species, query] = ambiguous
    targets = architecture.add_targets([], 'target', nominations, counts)
    if case in ('inverted', 'paralog'):
        assert not targets and counts['noncollinear_fragments' if case == 'inverted' else 'noncomplementary_fragments']
        return
    assert targets and all(t['architecture_owners'] == (['xy'] if fission else ['x', 'y'])
                           for t in targets if t['gene_id'] != 'xy2')
    assert all(bool(t.get('ambiguous_projection')) == (case == 'duplicate') for t in targets)
    assert not any('reciprocal_locus' in t or 'syntenic_locus' in t for t in targets)


@pytest.mark.parametrize(('case', 'reason'), [
    ('positive', 'merge_applied'), ('minus', 'merge_applied'), ('one_branch', 'merge_support_on_one_sister_branch'),
    ('tie', 'insufficient_complementary_donor_support'), ('paralog', 'insufficient_complementary_donor_support'),
    ('separate', 'separate_collinear_donor_genes'), ('rna', 'original_fragment_supported_by_rna'),
    ('short', 'short_coding_intron'), ('ambiguous', 'insufficient_unambiguous_projections'),
    ('lost_splice', 'replicated_lost_junction'), ('new_splice', 'merge_applied'),
])
def test_projected_merge_without_native(tmp_path, monkeypatch, case, reason):
    first, last = 'ATG' + 'GCT' * 119, 'CAA' * 110 + 'TAA'
    if case == 'lost_splice':
        first = first[:180] + 'GTT' + 'GCT' * 8 + 'CAG' + first[210:]
    intron = 'GT' + 'C' * (6 if case == 'short' else 60) + 'AG'
    dna = first + intron + last
    strand = '-' if case == 'minus' else '+'
    a, b = [0, len(first), 0], [len(first + intron), len(dna), 0]
    if strand == '-':
        dna = str(Seq(dna).reverse_complement())
        a, b = ([len(dna) - y, len(dna) - x, 0] for x, y, _ in (a, b))
    fragments = [source_model('a', [a], first, strand), source_model('b', [b], last, strand)]
    if case == 'lost_splice':
        fragments[0] = source_model('a', [[0, 180, 0], [210, 360, 0]], first[:180] + first[210:], strand)
    index = ownership(fragments)
    projections = [projection('xy', donor, [a, b], strand, first + last, ['a', 'b']) for donor in ('d1', 'd2')]
    rows = rescue.split_model_candidates(projections, index, 'target')
    assert len(rows) == 1
    if case == 'ambiguous':
        rows[0]['support'].append(dict(rows[0]['support'][0], query='paralog'))
    search = setup_search(tmp_path, case)
    joined = str(Seq(first + last).translate())[:-1]
    def alignments(species, proteins, **kwargs):
        for donor in ('d1', 'd2'):
            if joined in proteins:
                yield hit(joined, donor, 'xy')
                if case == 'tie' and donor == 'd1':
                    yield hit(joined, donor, 'duplicate')
            else:
                for model, offset, query in zip(fragments, [0, 0 if case == 'paralog' else 120], ['x', 'y'], strict=True):
                    yield hit(model['protein'], donor, 'xy', offset, len(joined))
                    if case == 'separate':
                        yield hit(model['protein'], donor, query)
    monkeypatch.setattr(search, 'search', tuple)
    monkeypatch.setattr(search, 'alignments', alignments)
    monkeypatch.setattr(refine, 'iter_loci', lambda *_: [dict(gene_id=m['source_gene_id'], candidates=[m]) for m in fragments])
    request = {'sources': {'target': dict(gff='unused', genetic_code=1)}, 'automatic_split_merges': {'target': rows},
               'parameters': refine.DEFAULTS, 'native_split_panel': search.panel}
    selected = {m['source_gene_id']: {'candidate_id': m['candidate_id']} for m in fragments}
    counts = {refine.rna_candidate_key(fragments[0], 'target'): 1} if case == 'rna' else {}
    if case in ('lost_splice', 'new_splice'):
        request['rna_bams'] = {'target': [{}]}

        def witnesses(*args, bridge_witnesses=None):
            site = (180, 210) if case == 'lost_splice' else (a[1], b[0])
            if bridge_witnesses:
                bridge_witnesses[('c', strand, *site)].update({'r1': (1, 2), 'r2': (2, 3)})
            return {}
        monkeypatch.setattr(refine, 'native_rna_counts', witnesses)
    decisions = []
    genes, _, audit, _, _ = refine._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, genome=Genome(dna), ownership=index,
        merge_decisions=decisions, rna_counts=counts)
    assert [r['reason'] for r in decisions] == [reason]
    if reason == 'merge_applied':
        assert len(genes) == len(audit) == 1
        assert audit[0]['cds_sha256'] == hashlib.sha256((first + last).encode()).hexdigest()
        assert audit[0]['projection_source'] == 'miniprot'
        if case == 'new_splice':
            assert audit[0]['new_junction_witnesses'] == [2]
    else:
        assert not genes and not audit


@pytest.mark.parametrize(('case', 'reason'), [
    ('independent', 'merge_applied'), ('different_queries', 'merge_applied'), ('one_branch', 'merge_applied'),
    ('no_tree', 'merge_applied'), ('abstain', 'merge_applied'), ('novel_rival', 'merge_applied'),
    ('ordinary_rival', 'competing_model_edit'), ('rna_rival', 'competing_model_edit'), ('legacy_rival', 'competing_model_edit'),
    ('mixed_strict', 'merge_applied'), ('mixed', 'merge_support_on_one_sister_branch'),
    ('architecture', 'merge_support_on_one_sister_branch'), ('legacy', 'merge_support_on_one_sister_branch'),
    ('incomplete', 'merge_support_on_one_sister_branch'), ('one_intact', 'complete_fragment_requires_matching_native_path'),
    ('unverified', 'insufficient_complementary_donor_support'), ('duplicate', 'insufficient_unambiguous_projections'),
    ('different_cds', 'insufficient_unambiguous_projections'), ('ambiguous', 'insufficient_unambiguous_projections'),
    ('copy_conflict', 'insufficient_unambiguous_projections'), ('weak', 'insufficient_unambiguous_projections'),
    ('projection_minimum', 'insufficient_unambiguous_projections'), ('protein_minimum', 'insufficient_complementary_donor_support'),
    ('off_locus', 'insufficient_complementary_donor_support'), ('outside_projection', 'insufficient_complementary_donor_support'),
    ('disjoint_queries', 'insufficient_complementary_donor_support'), ('ambiguous_protein', 'insufficient_complementary_donor_support'),
    ('near_tie', 'insufficient_complementary_donor_support'), ('overlap', 'insufficient_complementary_donor_support'),
    ('unpaired', 'insufficient_complementary_donor_support'), ('separate', 'separate_collinear_donor_genes'),
    ('checksum', 'changed_projection_cds_or_ownership'), ('ownership', 'changed_projection_ownership'),
    ('short', 'short_coding_intron'), ('lost_splice', 'replicated_lost_junction'),
    ('rna', 'original_fragment_supported_by_rna'), ('protected', 'ineligible_or_protected_source'),
])
def test_ordinary_bridge_evidence(tmp_path, monkeypatch, case, reason):
    # Two complete annotated ORFs. The upstream tail and stop lie in the proposed intron.
    first = 'ATG' + 'GCT' * 119
    if case == 'lost_splice':
        first = first[:180] + 'GTT' + 'GCT' * 8 + 'CAG' + first[210:]
    intron = 'GTTGTTTAA' + 'C' * (0 if case == 'short' else 60) + 'AG'
    last = ('GCC' if case == 'incomplete' else 'ATG') + 'CAA' * 109 + 'TAA'
    dna = first + intron + last
    a, b = [0, 360, 0], [360 + len(intron), len(dna), 0]
    left = [[0, 369, 0]]
    if case == 'lost_splice':
        left = [[0, 180, 0], [210, 369, 0]]
    if case in ('incomplete', 'one_intact'):
        left = [a]
    fragments = [source_model('a', left, ''.join(dna[x:y] for x, y, _ in left), '+'),
                 source_model('b', [b], last, '+')]
    if case == 'protected':
        fragments[0]['quality']['annotated_exception'] = 'protected'
    index = ownership(fragments)

    def project(donor, *, alternate=False, widened=False, query='xy'):
        end = 363 if alternate else 360
        model = projection(query, donor, [[0, end, 0], b], '+', dna[:end] + last, ['a', 'b'])
        if widened:
            model['search'] = 'model_repair'
            model['evidence'].update(gene_id='a', architecture_owners=['a', 'b'])
        elif case != 'unverified':
            model['search'] = 'synteny_interval' if donor == 'd1' else 'genome_fallback'
        return model

    models = [project('d1', widened=case == 'architecture'),
              project('d2', alternate=case == 'different_cds', widened=case in ('mixed', 'mixed_strict', 'architecture'))]
    if case == 'duplicate':
        models = [models[0], models[0], project('d1', widened=True), project('target')]
    if case == 'weak':
        models[1]['coverage'] = .69
    if case == 'ambiguous':
        models.append(project('d1', query='paralog'))
    if case == 'abstain':
        models.extend([project('d1', widened=True, query='other'), project('d5'), project('d5', query='copy')])
    if case == 'ambiguous_protein':
        copy = project('d3', widened=True, query='protein')
        copy['evidence']['ambiguous_projection'] = True
        models.append(copy)
    if case == 'protein_minimum':
        models.append(project('d5'))
    if case.endswith('_rival'):
        models.extend(project(d, alternate=True, widened=case != 'ordinary_rival') for d in ('d1', 'd2'))
    rows = rescue.split_model_candidates(models, index, 'target')
    if case == 'copy_conflict':
        architecture.mark_copy_conflicts([*rows, dict(source_gene_id='other', support=[dict(rows[0]['support'][0])])])
    if case in ('legacy', 'legacy_rival'):
        for row in rows:
            if case == 'legacy' or row['cds'][0][1] == 363:
                for h in row['support']:
                    del h['projection_origin']
    if case == 'checksum':
        rows[0]['cds_sha256'] = '0' * 64
    if case == 'ownership':
        rows[0]['owner_overlap'][0]['overlap_bases'] -= 1

    search = setup_search(tmp_path, 'one_branch')
    search.panel['donors']['target'].extend(['d3', 'd4', 'd5'])
    if case.endswith('_rival') or case == 'mixed_strict':
        search.panel['sister_clades']['target'] = [[['d1']], [['d2']], [['d3', 'd4']]]
    if case == 'no_tree':
        search.panel.pop('sister_clades')
    for donor in search.panel['donors']['target']:
        search.positions[donor] = dict(search.positions['d1'], protein=search.positions['d1']['xy'])
    if case == 'disjoint_queries':
        search.positions['d1']['protein'] = ('other', 'c', '+', 900, 1600)
    if case in ('outside_projection', 'off_locus'):
        outside = 'd1' if case == 'outside_projection' else 'd3'
        monkeypatch.setattr(search, 'relative_locus', lambda s, d, span, ids: 'outside' if d == outside else None)

    different_ids = case in ('different_queries', 'disjoint_queries')
    same = different_ids or case in ('one_branch', 'mixed', 'mixed_strict', 'architecture', 'legacy', 'incomplete')
    proteins = {d: 'xy' if same and not different_ids else 'protein'
                for d in (('d1', 'd2') if same else ('d3', 'd4'))}
    if case == 'abstain':
        proteins['d5'] = 'protein'
    joined = str(Seq(first + last).translate())[:-1]
    alternative = str(Seq(first + 'GTT' + last).translate())[:-1]
    batches = []

    def alignments(species, queries, *, batch, subject_intervals=False):
        assert batch is batches[0]
        if not subject_intervals:
            for donor, query in proteins.items():
                record = hit(joined, donor, query)
                if case == 'unpaired':
                    record = (*record[:2], '119A-110', *record[3:])
                yield record
                if (case, donor) in (('near_tie', 'd3'), ('abstain', 'd5')):
                    rival = hit(joined, donor, 'rival')
                    rival[1]['bitscore'] = 95
                    yield rival
            if alternative in queries:
                for donor in ('d1', 'd2'):
                    yield hit(alternative, donor, 'xy')
            return
        for donor, query in proteins.items() | {('d1', 'xy'), ('d2', 'xy')}:
            for i, fragment in enumerate(fragments):
                protein = fragment['protein']
                offset = (110 if case == 'overlap' else 120) if i else 0
                aligned = min(120, len(protein))
                record = hit(protein, donor, query, offset, len(joined))
                record[1].update(subject_end=offset + aligned, query_coverage=aligned / len(protein))
                yield (*record[:2], str(aligned), *record[3:])
                if case == 'separate' and donor == 'd1':
                    yield hit(protein, donor, ('x', 'y')[i])

    def search_once(sequences):
        batches.append(tuple(sequences))
        return batches[-1]

    monkeypatch.setattr(search, 'search', search_once)
    monkeypatch.setattr(search, 'alignments', alignments)
    monkeypatch.setattr(refine, 'iter_loci', lambda *_: [dict(gene_id=m['source_gene_id'], candidates=[m]) for m in fragments])
    selected = {m['source_gene_id']: {'candidate_id': m['candidate_id']} for m in fragments}
    params = dict(refine.DEFAULTS, min_support=3 if case.endswith('_minimum') else 2)
    request = {'sources': {'target': dict(gff='unused', genetic_code=1)}, 'automatic_split_merges': {'target': rows},
               'parameters': params, 'native_split_panel': search.panel}
    counts = {refine.rna_candidate_key(fragments[0], 'target'): 1} if case == 'rna' else {}
    if case == 'rna_rival':
        counts['target', 'c', '+', ((0, 363), tuple(b[:2]))] = 1
    if case == 'lost_splice':
        def evidence(*args, bridge_witnesses=None):
            bridge_witnesses['c', '+', 180, 210].update(dict.fromkeys(['r1', 'r2']))
            return {}
        monkeypatch.setattr(refine, 'native_rna_counts', evidence)
    decisions = []
    genes, _, audit, _, _ = refine._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, genome=Genome(dna), ownership=index,
        merge_decisions=decisions, rna_counts=counts)
    assert len(batches) <= 1
    assert {d['reason'] for d in decisions} == ({reason, 'superseded_by_ordinary_coding_bridge'}
                                               if case == 'novel_rival' else {reason})
    if reason != 'merge_applied':
        assert not genes and not audit
        return
    assert len(genes) == len(audit) == len(batches) == 1
    row, = audit
    assert row['cds'] == [a, b]
    if case == 'novel_rival':
        assert [d['preferred_candidate_id'] for d in decisions if 'preferred_candidate_id' in d] == [row['candidate_id']]
    assert all(len(h['fragment_donor_intervals']) == 2 for h in row['support'])
    if case == 'mixed_strict':
        assert row['basis'] == 'miniprot_and_complementary_donor_proteins'
        assert len(row['support_groups']) == 2
    else:
        assert row['basis'] == 'conserved_coding_bridge_and_complementary_fragments'
        assert row['ordinary_projection_donors'] == ['d1', 'd2']
        assert [h['donor'] for h in row['support']] == (['d1', 'd2'] if same else ['d3', 'd4'])


def test_projection_cache_requires_verified_identical_windows(tmp_path):
    old = tmp_path / 'worker'
    source, dest = old / 'model_repair_search', tmp_path / 'replay'
    source.mkdir(parents=True)
    dest.mkdir()
    query = dict(id='review_1', species='target', gene_id='a', donor='donor', query='xy',
                 seqid='c', start=1, end=2000, architecture_owners=['a', 'b'])
    (source / 'targets.json').write_text(json.dumps([query]))
    for filename in (rescue.INTERVAL_ARCHIVE, rescue.LOCAL_RECORDS):
        (source / filename).write_bytes(b'archived')
    (old / 'receipt.json').write_text(json.dumps({'files': rescue.hash_outputs(old)}))
    cache = SimpleNamespace(directory=old, local_search_compatible=True, batch=rescue.FreshDigestBatch())
    cache.check = cache.batch.check
    cache.batch.read([old / 'receipt.json'])
    assert not rescue.reuse_repair_search(cache, dest, {'review_1': dict(query, end=2100)})
    assert not list(dest.iterdir())
    assert rescue.reuse_repair_search(cache, dest, {'review_1': query})
    assert (dest / rescue.INTERVAL_ARCHIVE).read_bytes() == b'archived'
    (source / rescue.LOCAL_RECORDS).write_bytes(b'changed')
    with pytest.raises(OSError, match='changed while hashing'):
        rescue.reuse_repair_search(cache, dest, {'review_1': query})


def test_grouped_rescue_revisions_require_measured_evidence_and_distinct_loci():
    rows = [projection(q, 'd1', [block], '+', 'ATG' + 'GCT' * 99 + 'TAA', ['gene'])
            for q, block in [('x', [0, 303, 0]), ('y', [400, 703, 0])]]
    for row in rows:
        row['support'] = [dict(donor='d2', query=row['evidence']['query'],
                               alignment=dict(coverage=1., identity=1., problems=['overlap_existing_annotation'])),
                          dict(donor='unmeasured', query='x'),
                          dict(donor='bad', query='y', alignment=dict(coverage=1., identity=1., problems=['frameshift']))]
    paths = architecture.fission_paths(iter(rows), 'target')
    assert len(paths) == 2 and all([h['donor'] for h in p['support']] == ['d1', 'd2'] for p in paths)
    rival = {'source_gene_id': 'other', 'support': [dict(paths[0]['support'][0])]}
    architecture.mark_copy_conflicts([*paths, rival])
    usable, ambiguous = splits.projection_votes(paths[0], ['d1', 'd2'], refine.DEFAULTS)
    assert usable == {'d2': {'x'}} and ambiguous == {'d1'}
    assert rival['support'][0]['ambiguous_projection']
    assert not splits.projection_votes(paths[1], ['d1', 'd2'], refine.DEFAULTS)[1]


def test_copy_conflicts_propagate_across_paths_only_for_the_same_donor_query():
    owners = [{'gene_id': 'a'}, {'gene_id': 'b'}]
    rows = [
        dict(owner_overlap=order, support=[dict(donor='d1', query=q) for q in ('early', 'late', 'clean', 'shared')])
        for order in (owners, owners[::-1])
    ]
    rows[0]['support'][0]['ambiguous_projection'] = True
    rows[1]['support'][1]['ambiguous_projection'] = True
    rows.append(dict(source_gene_id='c', support=[dict(donor=d, query='shared') for d in ('d1', 'd2')]))
    architecture.mark_copy_conflicts(rows)
    for row in rows[:2]:
        assert [h['query'] for h in row['support'] if h.get('ambiguous_projection')] == ['early', 'late', 'shared']
    assert [h['donor'] for h in rows[2]['support'] if h.get('ambiguous_projection')] == ['d1']
