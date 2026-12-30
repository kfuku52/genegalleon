"""Synthetic rescue projections, with no separate native genome predictions."""
import hashlib
import json
import sys
from collections import defaultdict
from importlib import import_module
from itertools import permutations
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


@pytest.mark.parametrize('conflict', ['different_path', 'ambiguous', 'none'])
def test_projection_conflicts_take_priority_over_off_locus_rows(conflict):
    hit = dict(donor='d', query='q', coverage=1., identity=1.)
    row = dict(seqid='c', strand='+', cds=[[0, 300, 0]], support=[hit])
    outside = dict(row, support=[dict(hit, flags=['outside_expected_synteny_interval'])])
    other = dict(row, cds=[[3, 300, 0]]) if conflict == 'different_path' else dict(
        row, support=[dict(hit, ambiguous_projection=conflict == 'ambiguous')])
    for rows in permutations([row, outside, other]):
        claims, _ = splits._projection_claims({'s': rows}, ['d'], refine.DEFAULTS, ['s'])
        expected = 'off_locus_projection' if conflict == 'none' else 'conflicting_projection_query'
        assert claims == {('d', 'q'): expected}


def test_boundary_claims_withhold_competing_copies_on_one_path():
    hit = dict(donor='d', query='q', coverage=1., identity=1.)
    row = dict(seqid='c', strand='+', cds=[[0, 300, 0]], support=[hit, dict(hit, donor='e')])
    other = dict(row, support=[dict(hit, query='r')])
    request = {'projected_fissions': {'s': [row, other]}}
    claims = splits.merge_projection_claims(request, 's', {'d', 'e'}, refine.DEFAULTS, retain_paths=True)
    assert claims == {('d', 'q'): 'conflicting_projection_query', ('d', 'r'): 'conflicting_projection_query',
                      ('e', 'q'): splits.coding_shape(row)}
    assert splits.merge_projection_claims(request, 's', {'d', 'e'}, refine.DEFAULTS) == dict.fromkeys(claims)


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
    ('short_daughter', 'short_complete_cds'),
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
    decisions, short_audit = [], []
    if case == 'short_daughter':
        request['parameters'] = dict(refine.DEFAULTS, min_cds_nt=len(left))
    genes, _, _, _, audit = refine._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, genome=Genome(dna), ownership=index,
        fission_decisions=decisions, rna_counts=counts, short_audit=short_audit)
    if case == 'short_daughter':
        assert len(short_audit) == 1 and short_audit[0][6] == len(right)
        assert selected == {'target_fusion': {'candidate_id': original['candidate_id']}}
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


@pytest.fixture
def complementary_projection(tmp_path, monkeypatch):
    left = 'ATGATG' + 'GCT' * 117 + 'GTTTAA'
    right = 'ATGATG' + 'CAA' * 108 + 'TAA'
    dna = left + 'AC' * 32 + 'AG' + right
    a, b = [0, len(left), 0], [len(dna) - len(right), len(dna), 0]
    original = source_model('fusion', [[0, len(left) - 6, 0], b], left[:-6] + right, '+')
    index = ownership([original])
    projections = [projection(q, d, [block], '+', seq, ['fusion'])
                   for q, block, seq, donors in [('x', a, left, ('d1', 'd2')), ('y', b, right, ('d1', 'd3'))]
                   for d in donors]
    rows = architecture.fission_paths(projections, 'target', index)
    panel = {'donors': {'target': ['d1', 'd2', 'd3']},
             'sister_clades': {'target': [[['d1']], [['d2', 'd3']]]}}
    search = splits.DonorSearch(panel, None, tmp_path / 'search', 1)
    search.positions = {
        'd1': {'x': ('x', 'c', '+', 10, 370), 'y': ('y', 'c', '+', 430, 760)},
        'd2': {'x': ('x', 'c', '-', 10340, 10700), 'y': ('y', 'c', '-', 10, 340)},
        'd3': {'y': ('y', 'c', '+', 430, 760)}}
    proteins = [str(Seq(cds).translate())[:-1] for cds in (left, right)]
    alignments = [hit(p, d, q) for d in search.positions
                  for p, q in zip(proteins, ('x', 'y'), strict=True) if q in search.positions[d]]
    monkeypatch.setattr(search, 'alignments', lambda *args, **kwargs: iter(alignments))
    monkeypatch.setattr(refine, 'iter_loci', lambda *_: [dict(gene_id='target_fusion', candidates=[original])])
    request = {'sources': {'target': dict(gff='unused', genetic_code=1)}, 'projected_fissions': {'target': rows},
               'parameters': dict(refine.DEFAULTS)}
    case = SimpleNamespace(rows=rows, search=search, alignments=alignments, request=request, original=original,
                           proteins=proteins, sequences=[left, right], native={}, counts={})

    def evaluate():
        selected, decisions = {'target_fusion': {'candidate_id': original['candidate_id']}}, []
        genes, _, _, _, audit = refine._prepare_reviewed_models(
            request, 'target', None, selected, donor_search=search, genome=Genome(dna), ownership=index,
            fission_groups=case.native, fission_decisions=decisions, rna_counts=case.counts)
        assert len(genes) == 2 * len(audit) == len(selected) - 1
        json.dumps([audit, decisions])
        case.audit, case.genes = audit, genes
        return [r for r in decisions if r['source_gene_id'] == 'fusion']

    case.evaluate = evaluate
    return case


@pytest.mark.parametrize('dispersed', [True, False])
def test_protein_boundary_modes_leave_projection_decisions_unchanged(complementary_projection, dispersed):
    case = complementary_projection
    if dispersed:
        case.search.positions['d1']['x'] = ('x', 'other', '+', 10, 370)
    ordinary = case.evaluate()
    assert bool(case.genes) != dispersed
    for mode in ('anchored', 'boundary'):
        case.search.protein_boundary_mode = mode
        assert case.evaluate() == ordinary


@pytest.mark.parametrize('missing', ['first', 'second', 'below_threshold'])
def test_projected_split_with_one_exact_pair_and_an_independent_half(complementary_projection, missing):
    case = complementary_projection
    left, right = (row['support'] for row in case.rows)
    if missing == 'first':
        left[1]['donor'], right[1]['donor'] = 'd3', 'd2'
        case.alignments.pop()
        case.alignments.append(hit(case.proteins[0], 'd3', 'x'))
        case.search.positions['d3'] = {'x': ('x', 'c', '+', 10, 370)}
    if missing == 'below_threshold':
        right.append(dict(right[0], donor='d2', query='weak', identity=.49))
    # Repeated measurements and a projection-only donor do not add pair votes.
    left.append(left[0].copy())
    case.alignments.append(case.alignments[0])
    decision, = case.evaluate()
    assert decision['reason'] == 'split_applied'
    assert decision['basis'] == 'miniprot_and_complementary_donor_pairs'
    assert decision['split_support_groups'] == [['d1'], ['d2']]
    assert decision['common_projection_donors'] == ['d1']
    assert decision['fallback']['anchor_species'] == ['d1']
    assert decision['fallback']['complementary_species'] == ['d2']
    assert decision['fallback']['excluded_donors'] == {'d3': 'missing_paired_protein_hit'}
    first, second = decision['support']
    assert first['matching_projection_parts'] == ['first', 'second']
    assert second['matching_projection_parts'] == (['second'] if missing == 'first' else ['first'])
    assert second['gap_bases'] == 10_000 and second['consecutive']
    assert [r['species'] for r in decision['support']] == ['d1', 'd2']
    assert case.audit[0]['fallback'] == decision['fallback']
    assert not decision['oriongeno_transcripts']
    assert [g['candidates'][0]['cds'] for g in case.genes] == case.sequences
    assert all(g['candidates'][0]['support'] == {'donors': ['d1', 'd2']} for g in case.genes)


@pytest.mark.parametrize(('case_name', 'cause'), [
    ('different_copy', 'projection_query_mismatch'), ('wrong_present', 'projection_query_mismatch'),
    ('withheld', 'ambiguous_projection'), ('multiple', 'ambiguous_projection'),
    ('rival_locus', 'conflicting_projection_query'), ('rival_path', 'conflicting_projection_query'),
    ('other_projection', 'conflicting_projection_query'), ('flagged', 'off_locus_projection'),
    ('neither', 'no_matching_projection'), ('intervening', 'not_short_consecutive_pair'),
    ('too_far', 'not_short_consecutive_pair'), ('same_gene', 'noncollinear_or_distant_pair'),
    ('outside', 'off_locus_pair'), ('tie', 'ambiguous_protein_hit'), ('weak_rival', 'ambiguous_protein_hit'),
    ('low_paired', 'insufficient_full_length_homology'), ('low_coverage', 'insufficient_full_length_homology'),
    ('low_identity', 'insufficient_full_length_homology'), ('configured', 'insufficient_full_length_homology'),
])
def test_missing_projection_must_be_uncontested(complementary_projection, monkeypatch, case_name, cause):
    case = complementary_projection
    left, right = (row['support'] for row in case.rows)
    positions = case.search.positions['d2']
    y = dict(right[0], donor='d2')
    if case_name == 'different_copy':
        right.append(dict(y, query='other'))
    elif case_name == 'wrong_present':
        left[1]['query'] = 'other'
    elif case_name == 'withheld':
        right.append(dict(y, ambiguous_projection=True))
    elif case_name == 'multiple':
        right.extend([y, dict(y, query='other')])
    elif case_name in ('rival_locus', 'rival_path'):
        owner = 'ineligible' if case_name == 'rival_locus' else 'fusion'
        case.rows.append(dict(case.rows[0], source_gene_id=owner, support=[y]))
    elif case_name == 'other_projection':
        start, end, _ = case.rows[1]['cds'][0]
        case.rows.append(dict(case.rows[1], cds=[[start + 3, end, 0]], support=[dict(y, query='another')],
                              cds_sha256=hashlib.sha256(case.sequences[1][3:].encode()).hexdigest()))
    elif case_name == 'flagged':
        left[1]['flags'] = ['outside_expected_synteny_interval']
    elif case_name == 'neither':
        left[1]['donor'] = 'd3'
    elif case_name == 'intervening':
        positions['middle'] = ('middle', 'c', '+', 500, 800)
    elif case_name == 'too_far':
        positions['x'] = ('x', 'c', '-', 10341, 10701)
    elif case_name == 'same_gene':
        positions['x'] = ('y', 'c', '-', 10340, 10700)
    elif case_name == 'outside':
        monkeypatch.setattr(case.search, 'relative_locus', lambda s, d, *args: 'outside' if d == 'd2' else None)
    elif case_name in ('tie', 'weak_rival'):
        rival = hit(case.proteins[1], 'd2', 'rival')
        if case_name == 'weak_rival':
            rival[1].update(bitscore=95, coverage=.50)
        case.alignments.insert(0, rival)
    elif case_name == 'low_paired':
        p, h, _, start, n = case.alignments[3]
        case.alignments[3] = p, h, str(87) + 'A-' * (n - 87), start, n
    elif case_name == 'low_coverage':
        case.alignments[3][1]['coverage'] = .899
    elif case_name == 'low_identity':
        case.request['parameters']['minimum_identity'] = .45
        case.alignments[3][1]['identity'] = .49
    elif case_name == 'configured':
        case.request['parameters']['minimum_identity'] = .85
        case.alignments[3][1]['identity'] = .84
    decisions = case.evaluate()
    assert not case.audit
    pair, = [d for d in decisions if 'projection_paths' in d]
    assert pair['reason'] == 'insufficient_collinear_donor_species'
    assert pair['fallback']['excluded_donors']['d2'] == cause
    assert [s['species'] for s in pair['support']] == ['d1']


@pytest.mark.parametrize(('case_name', 'cause'), [
    ('no_anchor', 'missing_exact_projected_pair'), ('anchor_not_adjacent', 'missing_exact_projected_pair'),
    ('one_branch', 'split_support_on_one_sister_branch'), ('higher_minimum', 'insufficient_collinear_donor_species'),
    ('fusion', 'competing_fusion'), ('off_locus_projection', 'insufficient_unambiguous_projections'),
    ('rna', 'possible_target_fusion_one_rna_witness'), ('junction', 'possible_target_fusion_replicated_junction'),
])
def test_complementary_projection_holds_conflicts(complementary_projection, monkeypatch, case_name, cause):
    case = complementary_projection
    if case_name == 'no_anchor':
        case.rows[1]['support'][0]['query'] = 'other'
        case.search.positions['d3']['x'] = case.search.positions['d1']['x']
        case.alignments.append(hit(case.proteins[0], 'd3', 'x'))
    elif case_name == 'anchor_not_adjacent':
        case.search.positions['d1']['other'] = ('other', 'c', '-', 390, 410)
    elif case_name == 'one_branch':
        case.search.panel['sister_clades']['target'] = [[['d1', 'd2']], [['d3']]]
    elif case_name == 'higher_minimum':
        case.request['parameters']['min_support'] = 3
        for row in case.rows:
            row['support'].append(dict(row['support'][0], donor='d4'))
        case.search.panel['donors']['target'].append('d4')
        case.search.panel['sister_clades']['target'].append([['d4']])
    elif case_name == 'fusion':
        case.alignments.append(hit(case.original['protein'], 'd3', 'fused'))
    elif case_name == 'off_locus_projection':
        monkeypatch.setattr(case.search, 'relative_locus', lambda s, d, *args: 'outside' if d == 'd3' else None)
    elif case_name == 'rna':
        case.counts[refine.rna_candidate_key(case.original, 'target')] = 1
    elif case_name == 'junction':
        case.request['rna_bams'] = {'target': [{}]}

        def witnesses(*args, bridge_witnesses=None):
            for evidence in (bridge_witnesses or {}).values():
                evidence.update({'a': (1, 2), 'b': (2, 3)})
            return {}

        monkeypatch.setattr(refine, 'native_rna_counts', witnesses)
    decision, = case.evaluate()
    assert not case.audit
    if case_name in ('rna', 'junction'):
        assert decision['reason'] == cause and decision['fallback']['reason'] == 'supported_split'
    else:
        assert decision['fallback']['reason'] == cause


def test_new_projection_cannot_displace_different_native_split(complementary_projection):
    case = complementary_projection
    a, b = (row['cds'][0] for row in case.rows)
    case.native['fusion'] = [
        dict(seqid='c', strand='+', start=start, end=end, cds=[[start, end, 0]],
             native_gene_id=gene, native_transcript_id=gene + '.t')
        for start, end, gene in [(3, a[1], 'other'), (b[0], b[1], 'right')]]
    case.alignments.extend(hit(case.proteins[0][1:], donor, 'x') for donor in ('d1', 'd2'))
    native, projected = case.evaluate()
    assert native['reason'] == 'split_applied' and 'fallback' not in native
    assert projected['reason'] == 'competing_splits'
    assert case.audit[0]['oriongeno_transcripts'] == ['other.t', 'right.t']
    assert case.genes[0]['candidates'][0]['cds'] == case.sequences[0][3:]


@pytest.mark.parametrize('case', ['competing_start', 'ttg', 'other_code', 'strict'])
def test_projected_complement_does_not_choose_a_noncanonical_start(tmp_path, monkeypatch, case):
    left, right = 'ATG' + 'GCT' * 118 + 'GTTTAA', 'ATG' + 'CAA' * 109 + 'TAA'
    extension = 'ATGTTG' + 'GCC' * 25 + 'CAG'
    intron = 'GT' + 'C' * 60 + 'AG'
    prefix = left + 'AC' * 32 + extension
    dna = prefix + right[:180] + intron + right[180:]
    b = [[len(prefix), len(prefix)+180, 0], [len(prefix)+180+len(intron), len(dna), 0]]
    model = source_model('fusion', [[0, len(left)-6, 0], *b], left[:-6] + right, '+')
    assert len(right) / len(extension + right) < .80 < len(right) / len(extension[3:] + right)
    paths = [projection('x', d, [[0, len(left), 0]], '+', left, ['fusion']) for d in ('d1', 'd2')]
    for offset in ([0, 3] if case == 'competing_start' else [3]):
        part = [[len(prefix)-len(extension)+offset, b[0][1], 0], b[1]]
        paths.extend(projection('y', d, part, '+', extension[offset:] + right, ['fusion'])
                     for d in ('d1', 'd2' if case == 'strict' else 'd3'))
    index = ownership([model])
    search = setup_search(tmp_path, '')
    search.panel['donors']['target'].append('d3')
    search.panel['sister_clades']['target'][1][0].append('d3')
    for positions in search.positions.values():
        del positions['xy']
    rows = architecture.fission_paths(paths, 'target', index)
    proposals = splits.projected_fissions({'fusion': rows}, {'fusion': model}, index, Genome(dna),
                                          11 if case == 'other_code' else 1, refine.DEFAULTS,
                                          rescue.OwnershipIndex([]), 'target', search.panel['donors']['target'], [])
    proposal, = proposals.values()
    assert proposal['paths'][1]['sequence'] == extension[3:] + right
    hits = [hit(p, d, q) for p, q in zip(proposal['proteins'], 'xy', strict=True) for d in ('d1', 'd2')]
    monkeypatch.setattr(search, 'alignments', lambda *a, **kw: iter(hits))
    decision, = search.fission_support('target', proposals, refine.DEFAULTS).values()
    if case in ('strict', 'other_code'):
        assert decision['reason'] == 'supported_split'
        assert ('fallback' in decision) == (case == 'other_code')
    else:
        assert decision['reason'] == 'insufficient_collinear_donor_species'
        assert decision['fallback']['reason'] == 'noncanonical_start_codon'
        assert decision['fallback']['start_codons'] == ['ATG', 'TTG']


@pytest.mark.parametrize('case', ['same_partition', 'one_vote', 'fusion', 'other_start', 'rna', 'ttg'])
def test_native_split_and_failed_projected_variant(tmp_path, monkeypatch, case):
    # The projection skips an internal 30-base exon segment, retaining the
    # outer boundaries of the left part and the exact CDS of the right part.
    left = ('TTG' if case == 'ttg' else 'ATG') + 'ATG' + 'GCT' * 58 + 'GTT' + 'GCT' * 8 + 'CAG' + 'GCT' * 49 + 'GTTTAA'
    right = 'ATG' + 'CAA' * 109 + 'TAA'
    dna = 'C' * 300 + left + 'AC' * 32 + 'AG' + right
    a, b = [300, 300 + len(left), 0], [len(dna)-len(right), len(dna), 0]
    source = source_model('g', [[300, a[1]-6, 0], b], left[:-6] + right, '+')
    index = ownership([source])
    native = [dict(seqid='c', strand='+', start=x, end=y, cds=[[x, y, 0]],
                   native_gene_id=q, native_transcript_id=q + '.t') for (x, y, _), q in zip((a, b), 'xy', strict=True)]
    offset = 3 if case == 'other_start' else 0
    variant = [[300+offset, 480, 0], [510, a[1], 0]]
    variant_cds = left[offset:180] + left[210:]
    projections = [projection(q, d, block, '+', seq, ['g']) for d in ('d1', 'd2')
                   for q, block, seq in [('x', variant, variant_cds), ('y', [b], right)]]
    rows = architecture.fission_paths(projections, 'target', index)
    search = setup_search(tmp_path, '')
    target = {'l': ('l', 'c', '+', 0, 100), 'r': ('r', 'c', '+', len(dna)+10, len(dna)+50)}
    search.flanking_blocks = lambda s, d: ([[('l', 'lo'), ('r', 'hi')]], target) if d == 'd2' else None
    del search.positions['d1']['xy']
    search.positions['d2'] = dict(x=('x', 'c', '+', 100, 470), y=('y', 'c', '+', 12000, 12400),
                                  lo=('lo', 'c', '+', 0, 80), hi=('hi', 'c', '+', 12500, 12600))
    hits = [hit(str(Seq(seq).translate())[:-1], d, q) for d in ('d1', 'd2') for q, seq in [('x', left), ('y', right)]]
    if case == 'one_vote':
        hits.append(hit(str(Seq(variant_cds).translate())[:-1], 'd1', 'x'))
    if case == 'fusion':
        hits.append(hit(source['protein'], 'd1', 'fusion'))
    monkeypatch.setattr(search, 'alignments', lambda *a, **kw: iter(hits))
    monkeypatch.setattr(refine, 'iter_loci', lambda *_: [dict(gene_id='g', candidates=[source])])
    request = dict(sources={'target': dict(gff='unused', genetic_code=1)}, projected_fissions={'target': rows},
                   parameters=refine.DEFAULTS)
    counts = {refine.rna_candidate_key(source, 'target'): 1} if case == 'rna' else {}
    decisions = []
    genes, _, _, _, audit = refine._prepare_reviewed_models(
        request, 'target', None, {'g': {'candidate_id': source['candidate_id']}}, donor_search=search,
        genome=Genome(dna), ownership=index, fission_groups={'g': native}, fission_decisions=decisions, rna_counts=counts)
    decision, projected = decisions
    assert projected['reason'] == 'insufficient_collinear_donor_species'
    assert len(projected['support']) == (case == 'one_vote')
    if case == 'same_partition':
        assert [gene['candidates'][0]['cds'] for gene in genes] == [left, right]
        assert decision['reason'] == 'split_applied'
        assert audit[0]['fallback']['unsupported_same_partition_projection'] == [
            p['cds_sha256'] for p in projected['projection_paths']]
    else:
        assert not genes and not audit
        if case == 'ttg':
            assert decision['fallback']['reason'] == 'noncanonical_start_codon'
        elif case == 'fusion':
            assert decision['fallback']['reason'] == 'competing_fusion'
        else:
            assert decision['reason'] == ('possible_target_fusion_one_rna_witness' if case == 'rna' else 'competing_splits')


@pytest.mark.parametrize('reason', ['ambiguous_protein_hit', 'projection_query_mismatch'])
def test_unpaired_projection_cannot_supply_a_contradicted_vote(complementary_projection, reason):
    case = complementary_projection
    if reason == 'ambiguous_protein_hit':
        case.alignments.append(hit(case.proteins[1], 'd3', 'copy'))
    else:
        case.rows[1]['support'][1]['query'] = 'copy'
    decision, = case.evaluate()
    assert not case.audit
    assert decision['fallback']['reason'] == 'insufficient_unambiguous_projections'
    assert decision['fallback']['projection_exclusions_by_part'] == [{}, {'d3': reason}]


def test_existing_projected_route_keeps_original_support(complementary_projection):
    case = complementary_projection
    # The third donor could vote under the fallback. The first two already
    # suffice under the original rules, even with an intervening gene.
    case.rows[1]['support'].append(dict(case.rows[1]['support'][0], donor='d2'))
    case.search.positions['d3']['x'] = case.search.positions['d1']['x']
    case.alignments.append(hit(case.proteins[0], 'd3', 'x'))
    case.search.positions['d2']['middle'] = ('middle', 'c', '+', 500, 800)
    decision, = case.evaluate()
    assert decision['reason'] == 'split_applied' and 'fallback' not in decision
    assert decision['basis'] == 'miniprot_and_collinear_donor_gene_pairs'
    assert [h['species'] for h in decision['support']] == ['d1', 'd2']


def test_projected_fallback_meets_higher_minimum_on_both_paths_and_pairs(complementary_projection):
    case = complementary_projection
    case.request['parameters']['min_support'] = 3
    case.search.panel['donors']['target'].extend(['d4', 'd5'])
    case.search.panel['sister_clades']['target'].append([['d4', 'd5']])
    for row, donor in zip(case.rows, ('d4', 'd5'), strict=True):
        row['support'].append(dict(row['support'][0], donor=donor))
    case.search.positions['d4'] = case.search.positions['d1']
    case.alignments.extend(hit(p, 'd4', q) for p, q in zip(case.proteins, 'xy', strict=True))
    decision, = case.evaluate()
    assert decision['reason'] == 'split_applied'
    assert decision['fallback']['projection_donors_by_part'] == [['d1', 'd2', 'd4'], ['d1', 'd3', 'd5']]
    assert [h['species'] for h in decision['support']] == ['d1', 'd2', 'd4']
    # Neither self evidence nor a second record from d1 can replace d5.
    for donor in ('target', 'd1'):
        case.rows[1]['support'][-1]['donor'] = donor
        decision, = case.evaluate()
        assert not case.audit and decision['reason'] == 'insufficient_unambiguous_projections'
        assert decision['projection_donors'] == ['d1', 'd3']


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
    ('short_merge', 'short_complete_cds'),
    ('combined_positive', 'merge_applied'), ('combined_one_branch', 'merge_support_on_one_sister_branch'),
])
def test_projected_merge_without_native(tmp_path, monkeypatch, case, reason):
    combined = case.startswith('combined_')
    case = case.removeprefix('combined_')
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
    if combined:
        from workflow.tests.test_protein_evidence import evidence

        def search_both(proteins):
            assert set(proteins) == {joined, *(m['protein'] for m in fragments)}
            return {joined: evidence(), fragments[0]['protein']: evidence('A', 'X'),
                    fragments[1]['protein']: evidence('B', 'Y')}

        search.protein_evidence = SimpleNamespace(search=search_both)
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
    decisions, short_audit = [], []
    if case == 'short_merge':
        request['parameters'] = dict(refine.DEFAULTS, min_cds_nt=len(first + last) + 1)
    genes, _, audit, _, _ = refine._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, genome=Genome(dna), ownership=index,
        merge_decisions=decisions, rna_counts=counts, short_audit=short_audit)
    if case == 'short_merge':
        assert len(short_audit) == 1 and short_audit[0][6] == len(first + last)
        assert selected == {m['source_gene_id']: {'candidate_id': m['candidate_id']} for m in fragments}
    assert [r['reason'] for r in decisions] == [reason]
    if combined:
        comparison = decisions[0]['protein_evidence']
        assert comparison['reason'] == 'concordant_split'
        assert ('panel_merge_vs_split' in comparison['conflicts']) == (reason == 'merge_applied')
    else:
        assert 'protein_evidence' not in decisions[0]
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


@pytest.mark.parametrize('boundary_mode', ['default', 'boundary'])
@pytest.mark.parametrize(('case', 'outcome'), [
    ('positive', 'merge_applied'), ('three_only', 'merge_applied'), ('minimum_three', 'merge_applied'),
    ('boundary', 'merge_applied'), ('opposite', 'merge_applied'), ('intervening', 'changed_projection_ownership'),
    ('three_conflict', 'conflicting_donor_assignments'), ('revalidated', 'insufficient_unambiguous_projections'),
    ('other_code', 'merge_applied'), ('strict', 'strict'), ('ordinary', 'ordinary'), ('strict_flagged', 'strict'),
    ('ttg', 'noncanonical_start_codon'), ('two_only', 'insufficient_anchored_donor_support'),
    ('nominations_only', 'insufficient_anchored_donor_support'),
    ('one_branch', 'merge_support_on_one_sister_branch'), ('no_tree', 'species_tree_unavailable'),
    ('minimum', 'insufficient_anchored_donor_support'), ('self', 'not_external_donor'),
    ('unanchored', 'missing_internal_anchors'), ('outside', 'off_locus_protein'),
    ('absent', 'missing_conserved_flanks'),
    ('missing', 'missing_donor_position'), ('different_query', 'projection_query_mismatch'),
    ('ambiguous', 'ambiguous_projection'), ('flagged', 'off_locus_projection'),
    ('near_tie', 'ambiguous_protein_hit'), ('fragment_tie', 'rival_fragment_assignment'),
    ('paired', 'insufficient_paired_coverage'), ('window', 'insufficient_paired_coverage'),
    ('overlap', 'overlapping_or_unordered_fragments'), ('weak', 'insufficient_bridge_homology'),
    ('unpaired', 'insufficient_bridge_homology'), ('lost_fragment', 'missing_retained_fragment'),
    ('separate', 'separate_collinear_donor_genes'), ('rna', 'original_fragment_supported_by_rna'),
    ('rival', 'competing_model_edit'), ('other_locus', 'conflicting_projection_query'),
])
def test_coanchored_merge_after_ordinary_projection_abstains(tmp_path, monkeypatch, case, outcome, boundary_mode):
    first = ('TTG' if case in ('ttg', 'other_code', 'ordinary', 'strict') else 'ATG') + 'GCT' * 119
    intron, second = 'GTTGTTTAA' + 'C' * 60 + 'AG', 'ATG' + 'CAA' * 109 + 'TAA'
    dna = 'C' * 500 + first + intron + second
    a, b = [500, 860, 0], [len(dna)-len(second), len(dna), 0]
    models = [source_model('a', [[500, 869, 0]], first + intron[:9], '+'), source_model('b', [b], second, '+')]
    index = ownership(models)
    donors = ['d1', 'd2', 'd3', 'd4', 'd5']
    minimum = 3 if case in ('minimum', 'minimum_three') else 2
    nominations = donors[:2] + (['d5'] if minimum == 3 else [])
    projected = [dict(projection('q', d, [a, b], '+', first + second, ['a', 'b']), search='synteny_interval')
                 for d in nominations]
    if case == 'flagged':
        projected[0]['problems'].append('outside_expected_synteny_interval')
    if case in ('different_query', 'ambiguous', 'strict_flagged', 'strict'):
        extra = projection('other' if case == 'different_query' else 'q', 'd3', [a, b], '+', first + second, ['a', 'b'])
        if case == 'ambiguous':
            extra['evidence']['ambiguous_projection'] = True
        if case == 'strict_flagged':
            extra['problems'].append('outside_expected_synteny_interval')
        projected.append(extra)
    if case == 'rival':
        projected.extend(dict(projection('alt', d, [[500, 863, 0], b], '+', first + 'GTT' + second, ['a', 'b']),
                              search='synteny_interval') for d in nominations)
    rows = rescue.split_model_candidates(projected, index, 'target')
    if case == 'revalidated':
        rows[0]['support'][1]['splice_revalidation'] = {'original_cds': [[500, len(dna), 0]]}
    if case in ('opposite', 'intervening'):
        other = source_model('other', [[880, 910, 0]], 'ATG' + 'GCT' * 8 + 'TAA',
                             '-' if case == 'opposite' else '+')
        index = ownership([*models, other])
    target = {'l': ('l', 'c', '+', 100, 200), 'r': ('r', 'c', '+', len(dna)+10, len(dna)+200),
              'target_a': ('a', 'c', '+', 500, 869), 'target_b': ('b', 'c', '+', *b[:2])}
    elsewhere = [('l', 'lo2'), ('r', 'hi2')]
    calls = []

    def flanks(species, donor):
        calls.append(donor)
        if donor == 'd3' and case == 'absent':
            return None
        if (donor == 'd2' and case != 'ordinary') or (donor == 'd3' and case == 'outside'):
            return [elsewhere], target
        lo, hi = ('hi', 'lo') if donor == 'd3' else ('lo', 'hi')
        direct = [('l', lo), ('target_a', 'q'), ('target_b', 'q'), ('r', hi)]
        if donor == 'd3' and case == 'unanchored':
            direct.pop(1)
        return iter([direct, elsewhere]), target

    panel = dict(donors={'target': donors}, sister_clades={'target': [[['d1', 'd2']], [['d3'], ['d4', 'd5']]]})
    if case == 'one_branch':
        panel['sister_clades']['target'] = [[donors]]
    if case == 'no_tree':
        panel.pop('sister_clades')
    search = splits.DonorSearch(panel, None, tmp_path, 1, flanking_blocks=flanks, protein_boundary_mode=boundary_mode)
    for donor in donors:
        search.positions[donor] = dict(q=('q', 'd', '-' if donor == 'd3' else '+', 200, 900),
                                       lo=('lo', 'd', '+', 0, 100), hi=('hi', 'd', '+', 1000, 1100),
                                       lo2=('lo2', 'dup', '+', 0, 100), hi2=('hi2', 'dup', '+', 1000, 1100))
    if case == 'missing':
        del search.positions['d3']['q']
    if case == 'rival':
        for d in ('d1', 'd2'):
            search.positions[d]['alt'] = ('alt', 'dup', '+', 200, 900)
    search.positions['d4'].update(x=('x', 'd', '+', 300, 600), y=('y', 'd', '+', 650, 950))
    active = ['d1', 'd2', 'target' if case == 'self' else 'd3']
    if case == 'nominations_only':
        active.clear()
    if case in ('three_only', 'three_conflict', 'two_only', 'minimum_three'):
        active.append('d4')
    if case in ('three_only', 'two_only'):
        active.remove('d1')
    if case in ('three_only', 'three_conflict'):
        active.append('d5')
    joined = str(Seq(first + second).translate())[:-1]
    alternative = str(Seq(first + 'GTT' + second).translate())[:-1]
    batches = []

    def alignments(species, queries, *, batch, subject_intervals=False):
        assert batch is batches[0]
        if not subject_intervals:
            for d in active:
                p, h, trace, start, length = hit(joined, d, 'q')
                if d == 'd1' and case == 'three_conflict':
                    yield p, dict(h, query='rival', bitscore=95), trace, start, length
                if d == 'd3':
                    if case in ('near_tie', 'boundary'):
                        score = 95 if case == 'near_tie' else 94.99
                        yield p, dict(h, query='tied', bitscore=score, coverage=.4), trace, start, length
                    if case == 'weak':
                        h['identity'] = .49
                    if case in ('paired', 'window', 'unpaired', 'boundary'):
                        trace = {'paired': '96' + 'A-' * 13 + '31' + 'A-' * 11 + '79',
                                 'boundary': '100' + 'A-' * 12 + '28' + 'A-' * 11 + '79',
                                 'window': '90' + 'A-' * 13 + '127', 'unpaired': '119A-110'}[case]
                yield p, h, trace, start, length
            if case == 'rival':
                assert alternative in queries
                for d in ('d1', 'd2'):
                    yield hit(alternative, d, 'alt')
            return
        for d in active:
            for i, model in enumerate(models):
                protein = model['protein']
                if case == 'lost_fragment' and d == 'd3' and i == 1:
                    continue
                offset = 119 if case == 'overlap' and d == 'd3' else 120
                p, h, _, start, length = hit(protein, d, 'q', offset * i, len(joined))
                n = min(120, len(p))
                h.update(subject_end=h['subject_start']+n, query_coverage=n/len(p))
                yield p, h, str(n), start, length
                if case == 'fragment_tie' and d == 'd3' and i == 1:
                    yield p, dict(h, query='another', bitscore=95), str(n), start, length
                if case == 'rival' and d in ('d1', 'd2'):
                    yield p, dict(h, query='alt', bitscore=87, subject_start=121*i, subject_end=121*i+n), str(n), start, length+1
        if case == 'separate':
            for m, q in zip(models, 'xy', strict=True):
                yield hit(m['protein'], 'd4', q)

    def search_once(proteins):
        batches.append(tuple(proteins))
        return batches[-1]

    monkeypatch.setattr(search, 'search', search_once)
    monkeypatch.setattr(search, 'alignments', alignments)
    monkeypatch.setattr(refine, 'iter_loci', lambda *_: [dict(gene_id=m['source_gene_id'], candidates=[m]) for m in models])
    request = dict(sources={'target': dict(gff='unused', genetic_code=11 if case == 'other_code' else 1)},
                   parameters=dict(refine.DEFAULTS, min_support=minimum), automatic_split_merges={'target': rows},
                   native_split_panel=panel)
    if case == 'other_locus':
        request['projected_fissions'] = {'target': [dict(source_gene_id='other', seqid='c', strand='+',
                                                        cds=[a], support=[dict(rows[0]['support'][0], donor='d3')])]}
    selected = {m['source_gene_id']: {'candidate_id': m['candidate_id']} for m in models}
    counts = {refine.rna_candidate_key(models[0], 'target'): 1} if case == 'rna' else {}
    decisions = []
    genes, _, audit, _, _ = refine._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, genome=Genome(dna), ownership=index,
        merge_decisions=decisions, rna_counts=counts)
    assert len(calls) == len(set(calls))
    record, = [r for r in decisions if r['cds_sha256'] == hashlib.sha256((first+second).encode()).hexdigest()]
    json.dumps([audit, decisions])
    if boundary_mode == 'default':
        assert 'merge_flanks' not in record
    elif case in ('absent', 'outside', 'unanchored', 'missing'):
        locations = record['merge_flanks']
        assert locations['projections']['d2']['q'] == 'outside'
        assert locations['proteins']['d3']['q'] == {
            'absent': 'absent', 'outside': 'outside', 'unanchored': 'ambiguous', 'missing': 'unresolved_position'}[case]
    if case == 'intervening':
        assert not batches and not genes and record['reason'] == outcome
        return
    assert len(batches) == 1
    if case in ('ordinary', 'strict', 'strict_flagged', 'rival'):
        assert len(genes) == 1 and 'fallback' not in audit[0]
        assert record['reason'] == ('competing_model_edit' if case == 'rival' else 'merge_applied')
        assert audit[0]['cds'][0][1] == (863 if case == 'rival' else 860)
        assert audit[0]['basis'] == ('miniprot_and_complementary_donor_proteins' if outcome == 'strict' else
                                     'conserved_coding_bridge_and_complementary_fragments')
        if case == 'rival':
            assert record['fallback']['reason'] == 'competing_model_edit'
        return
    if case == 'separate':
        assert record['reason'] == outcome and not genes
        return
    fallback = record['fallback']
    assert fallback['exact_ordinary_queries'] == dict.fromkeys(['d1'] if case == 'revalidated' else nominations, 'q')
    if outcome != 'merge_applied':
        assert not genes and not audit
        if case == 'rna':
            assert record['reason'] == outcome
        else:
            assert record['reason'] == 'insufficient_complementary_donor_support'
            donor = {'flagged': 'd1', 'self': 'target'}.get(case, 'd3')
            if outcome != fallback['reason']:
                assert fallback['excluded_donors'][donor] == outcome
            if case == 'nominations_only':
                assert record['support'] == fallback['support'] == []
            if case == 'ttg':
                assert fallback['start_codons'] == ['TTG']
            if case == 'three_conflict':
                assert [h['donor'] for h in fallback['support']] == ['d3', 'd4', 'd5']
                assert fallback['excluded_donors']['d1'] == 'ambiguous_protein_hit'
        return
    assert record['reason'] == 'merge_applied'
    assert record['basis'] == audit[0]['basis'] == 'ordinary_projections_and_coanchored_donor_proteins'
    assert fallback == audit[0]['fallback'] and fallback['reason'] == 'supported_merge'
    assert fallback['excluded_donors']['d2'] == 'off_locus_projection'
    assert fallback['matching_ordinary_donors'] == ([] if case == 'three_only' else ['d1'])
    voters = sorted(set(active) - {'d2'})
    assert fallback['protein_donors'] == [h['donor'] for h in record['support']] == voters
    assert audit[0]['support'] == record['support'] and len(record['support_groups']) >= 2
    assert all(h['internal_anchors']['target_ids'] == ['target_a', 'target_b'] for h in record['support'])
    if case == 'boundary':
        assert record['support'][-1]['paired_coverage'] == .90
        assert set(record['support'][-1]['fragment_coverage'].values()) == {.90}
    model = genes[0]['candidates'][0]
    assert model['support'] == {'donors': voters} and model['cds'] == first + second


def shifted_join(tmp_path, strand, phase, case, *, first=None, second=None, linker='', omitted='', terminal=None):
    """Two intact sources. The projection includes part of an internal source intron."""
    first = first or 'ATG' + 'CAA' * 59 + 'GCT' + 'TAC' * 59
    second = second or 'ATG' + 'GAG' * 109 + 'TAA'
    if terminal:
        replacement, discarded = terminal
        second = second[:-len(replacement)] + replacement
    if case == 'noncanonical':
        first = 'TTG' + first[3:]
    cut = 180 + (-phase) % 3
    insert = {'slip': 'GCT' * 4, 'substitution': 'GCACCCAACAAA', 'unsafe': 'ATACCCAACAAG',
              'internal_stop': 'GCATAAAACAAG'}.get(case, 'GCACCCAACAAG')
    intron = insert + ('AT' if case == 'unsafe' else 'GT') + 'C' * 64 + ('AC' if case == 'unsafe' else 'AG')
    bridge = 'GTTGTTTAA' + 'C' * 60 + 'AG'
    gap = 'GT' + 'C' * 64 + 'AG'
    skip = gap + omitted + gap if omitted else ''
    split = 120 + (-phase) % 3
    dna = ('C' * 400 + first[:cut] + intron + first[cut:] + bridge + linker
           + second[:split] + skip + second[split:] + 'C' * 400)
    if terminal:
        final = len(dna) - 400 + 66
        dna = dna[:final-2] + 'AG' + discarded + dna[final+len(discarded):]
    middle = 400 + len(first + intron)
    if strand == '-':
        dna = str(Seq(dna).reverse_complement())

    def block(start, end, frame=0):
        return [start, end, frame] if strand == '+' else [len(dna)-end, len(dna)-start, frame]

    a = block(400, 400 + cut)
    b = block(400 + cut + len(intron), middle, phase)
    c = block(middle + len(bridge), len(dna) - 400)
    blocks = [a, b, c]
    proposed = [block(400, 400 + cut + len(insert)), b, c]
    source = source_model('a', [a, block(400 + cut + len(intron), middle + 9, phase)], first + bridge[:9], strand)
    start = middle + len(bridge + linker)
    if omitted:
        end = start + split
        last = block(end + len(skip), len(dna)-400, phase)
        proposed[-1:] = [block(middle + len(bridge), end), last]
        blocks = proposed
        exon = block(end + len(gap), end + len(gap + omitted), phase)
        tail, tail_blocks = second[split:], [last]
        if terminal:
            retained = block(end + len(skip), len(dna)-400-len(replacement), phase)
            tail_blocks = [retained, block(final, final + len(discarded))]
            tail = tail[:-len(replacement)] + discarded
        other = source_model('b', [block(start, end), exon, *tail_blocks], second[:split] + omitted + tail, strand)
    else:
        other = source_model('b', [block(start, len(dna)-400)], second, strand)
    models = [source, other]
    index = ownership(models)
    native = dict(seqid='c', strand=strand, start=400, end=len(dna)-400, cds=blocks,
                  native_gene_id='join', native_transcript_id='join.t')
    original = first[:cut] + insert + first[cut:] + linker + second
    sequence = original if omitted else first + linker + second
    donors = ['d1', 'd2', 'd3', 'd4'] + (['d5'] if case == 'discordant' else [])
    projected = [dict(projection('q', d, proposed, strand, original, ['a', 'b']), search='synteny_interval')
                 for d in donors[:2]]
    if case == 'strict':
        projected.append(projection('q', 'd3', proposed, strand, original, ['a', 'b']))
    if case == 'duplicate':
        projected.append(dict(projected[0], search='genome_fallback'))
    rows = rescue.split_model_candidates(projected, index, 'target')
    panel = dict(donors={'target': donors}, sister_clades={'target': [[donors[:2]], [donors[2:]]]},
                 executable={'path': 'diamond'})
    request = dict(sources={'target': dict(gff='unused', genetic_code=1)}, parameters=dict(refine.DEFAULTS),
                   native_split_panel=panel, automatic_split_merges={'target': rows})
    target = dict(l=('l', 'c', strand, 100, 200), r=('r', 'c', strand, len(dna)-200, len(dna)-100))
    for model in models:
        gene = model['source_gene_id']
        target[gene] = (gene, 'c', strand, min(x[0] for x in model['blocks']), max(x[1] for x in model['blocks']))
    direct = [('l', 'lo'), ('a', 'q'), ('b', 'q'), ('r', 'hi')]
    def flanks(species, donor):
        return ([[('l', 'x'), ('r', 'y')]] if donor == 'd2' and case != 'ordinary' else [direct]), target
    search = splits.DonorSearch(panel, None, tmp_path, 1, flanking_blocks=flanks)
    for d in donors:
        search.positions[d] = dict(q=('q', 'd', strand, 200, 900), lo=('lo', 'd', strand, 0, 100),
                                   hi=('hi', 'd', strand, 1000, 1100), x=('x', 'dup', strand, 0, 100),
                                   y=('y', 'dup', strand, 1000, 1100))
    return SimpleNamespace(request=request, genome=Genome(dna), models=models, index=index, search=search,
                           native=native, paths=[native], original=original, sequence=sequence,
                           projected=str(Seq(original).translate())[:-1], retained=str(Seq(sequence).translate())[:-1],
                           donors=donors, cut=cut, counts={}, terminal=terminal)


def run_shifted_join(data, monkeypatch):
    loci = [dict(gene_id=m['source_gene_id'], candidates=[m]) for m in data.models]
    monkeypatch.setattr(refine, 'iter_loci', lambda *_: loci)
    selected = {m['source_gene_id']: {'candidate_id': m['candidate_id']} for m in data.models}
    before = json.dumps([data.paths, data.request['automatic_split_merges']])
    decisions = []
    genes, _, events, _, _ = refine._prepare_reviewed_models(
        data.request, 'target', None, selected, donor_search=data.search, genome=data.genome, ownership=data.index,
        native_paths=data.paths, merge_decisions=decisions, rna_counts=data.counts)
    assert json.dumps([data.paths, data.request['automatic_split_merges']]) == before
    json.dumps([events, decisions])
    return genes, events, decisions, selected


def shifted_alignments(data, monkeypatch, case, *, tandem=False, compound_traces=None):
    """Supply one DIAMOND result at the executable boundary, including BTOP gaps."""
    calls = []
    contested = 'd1' if tandem and case != 'other_tie' else 'd4'
    if case == 'off_locus_tie':
        contested = 'd2'
    data.search.subjects = [(d, 'q') for d in data.donors] + [(contested, 'rival')]
    length = len(data.retained)
    def run(command, directory, label, output):
        assert label == 'blastp'
        sequences = (directory / 'queries.fa').read_text().splitlines()[1::2]
        calls.append(sequences)
        with output.open('w') as handle:
            for i, protein in enumerate(sequences):
                for j, donor in enumerate(data.donors):
                    if (case == 'two' or tandem and case != 'other_tie') and donor == 'd4':
                        continue
                    stop, start, end, trace = len(protein), 1, length, str(length)
                    if compound_traces is not None:
                        if protein == data.projected:
                            trace, extra = compound_traces.get(donor, (trace, 0))
                            end += extra
                            if donor == 'd4' and case == 'partial_terminal':
                                stop -= 1
                        elif protein == data.models[0]['protein']:
                            stop, end = 120, 124
                            trace = '60' + ''.join('-' + aa for aa in data.projected[60:64]) + '60'
                        else:
                            assert protein == data.models[1]['protein']
                            a, b, _ = data.models[1]['blocks'][1]
                            skipped = (b - a) // 3
                            if data.terminal:
                                replacement, discarded = data.terminal
                                stop -= len(discarded) // 3 - 1
                                end -= len(replacement) // 3 - 1
                            start = end - stop + skipped + 1
                            trace = '40' + ''.join(aa + '-' for aa in protein[40:40+skipped]) + str(stop-40-skipped)
                    elif protein == data.projected:
                        at = 61 if case == 'slip' or data.cut % 3 == 2 else 60
                        gap = ''.join(aa + '-' for aa in protein[at:at+4])
                        trace = f'{at}{gap}{length-at}'
                        if donor == 'd4' and case == 'paired':
                            trace, end = str(stop), stop
                        if donor == 'd4' and case == 'partial_gap':
                            trace = '60A-P-N-50K-' + str(length-110)
                    elif protein == data.retained:
                        if donor == 'd4' and case in ('missing_native_hit', 'discordant'):
                            continue
                        if donor == 'd4' and case == 'unpaired_flank':
                            trace = '59Q-' + str(length-60)
                        if donor == 'd4' and case == 'donor_insertion':
                            trace = '60-A' + str(length-60)
                    elif protein == data.models[0]['protein']:
                        stop = end = 120
                        trace = '120'
                    else:
                        assert protein == data.models[1]['protein']
                        start, trace = 121, str(stop)
                        if donor == 'd4' and case == 'overlap':
                            start = 120
                    size = max(end, length) + int(donor == 'd4' and case == 'long_subject')
                    line = f'q{i} d{j} 98 1 {stop} {len(protein)} {start} {end} {size} 100 {trace}\n'
                    handle.write(line)
                    if donor == contested and ((case in ('native_tie', 'protein_tie', 'other_tie', 'off_locus_tie') and protein == data.retained)
                                               or (case == 'fragment_tie' and protein == data.models[0]['protein'])):
                        handle.write(line.replace(f' d{j} ', f' d{len(data.donors)} ').replace(' 100 ', ' 95 '))
    monkeypatch.setattr(splits, 'run', run)
    return calls


def compound_join(tmp_path, strand, phase=0, *, extra=0, **kwargs):
    data = shifted_join(tmp_path, strand, phase, 'compound', omitted='GCC' * 4, linker='GAAGCTTAC', **kwargs)
    for i in range(extra):
        donor = f'd{i+5}'
        data.donors.append(donor)
        data.search.positions[donor] = data.search.positions['d4'].copy()
        data.search.panel['sister_clades']['target'][1][0].append(donor)
    return data


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('phase', [0, 1, 2])
def test_compound_join_proves_all_changes_in_one_search(tmp_path, monkeypatch, strand, phase):
    data = compound_join(tmp_path, strand, phase)
    p = data.projected
    traces = {'d4': (f'61{p[61]}W{len(p)-62}', 0)}
    calls = shifted_alignments(data, monkeypatch, '', compound_traces=traces)
    (gene,), (event,), (decision,), _ = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1 and set(calls[0]) == {p, *(m['protein'] for m in data.models)}
    assert decision['reason'] == 'merge_applied' and decision['candidate_id'] == gene['gene_id']
    assert gene['candidates'][0]['cds'] == data.original
    audit = event['fallback']
    assert audit == decision['fallback'] and audit['reason'] == 'supported_merge'
    assert audit['minimum_species'] == 3 and audit['protein_donors'] == ['d1', 'd3', 'd4']
    assert audit['exact_ordinary_queries'] == {'d1': 'q', 'd2': 'q'}
    change = audit['donor_shift']
    assert [s['source_gene_id'] for s in change['compound']] == ['a', 'b']
    assert change['reason'] == 'verified_compound_source_junctions'
    proof = change['compound_check']
    assert proof['native_transcript_id'] == 'join.t' and proof['in_frame_bases'] == {'a': 360, 'b': 333}
    assert proof['paired_flanks'] == [[59, 64 + bool(phase)], [123, 127], [166, 167 + bool(phase)]]
    assert 'terminal' not in proof
    assert [h['compound_check']['substitutions'] for h in event['support']] == [[], [], [[61, 'W']]]


@pytest.mark.parametrize('terminal', [False, True])
def test_compound_remote_mask(terminal):
    paired, edges = {3, 4, 5}, {4, 5}
    if terminal:
        paired.update((8, 9, 10))
        edges.update((9, 10))

    def replay(trace, protein='MSACDEFGHIK'):
        return splits._compound_trace(protein, paired, edges, trace, (0, 11, 11, 2, 14, 14), terminal=terminal)

    proof = replay('1SX-X2DW4IR1')
    assert proof and proof['subject_interval'] == [2, 14]
    assert proof['substitutions'] == ([[4, 'W'], [9, 'R']] if terminal else [[4, 'W']])
    assert replay('1XA-X9', 'MXACDEFGHIK') is None
    assert replay('1SB-X9') is None
    assert replay('1SX-X1CX7') is None  # Internal flank
    assert replay('1SX-X2DX6') is None  # Disputed residue
    assert replay('1SX2-X7') is None  # Insertion on a challenged edge
    if terminal:
        assert replay('1SX-X6HX2') is None  # Terminal flank
        assert replay('1SX-X8KX') is None
        assert replay('1SX9-X') is None


@pytest.mark.parametrize('strand', ['+', '-'])
def test_compound_terminal_extension(tmp_path, monkeypatch, strand):
    data = compound_join(tmp_path, strand, phase=1, terminal=('GTTGCTAAATGA', 'CAATTTTAA'))
    p = data.projected
    traces = {'d3': (f'{len(p)-3}VL2', 0), 'd4': (f'{len(p)-1}KR', 0)}
    calls = shifted_alignments(data, monkeypatch, '', compound_traces=traces)
    (gene,), (event,), (decision,), _ = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1 and gene['candidates'][0]['cds'] == data.original
    assert decision['fallback'] == event['fallback']
    proof = event['fallback']['donor_shift']['compound_check']
    assert proof['native_transcript_id'] == 'join.t'
    assert proof['paired_flanks'] == [[59, 65], [123, 127], [166, 168]]
    penultimate, final = data.models[1]['blocks'][-2:]
    donor = int(strand == '+')
    assert proof['terminal'] == dict(left_flank=len(p)-4, source_peptide='QF', replacement_peptide='VAK',
                                     source_junction=[penultimate[donor], final[1-donor]], exact_donors=['d1'])
    checks = [h['compound_check'] for h in event['support']]
    assert [h['substitutions'] for h in checks] == [[], [[len(p)-3, 'L']], [[len(p)-1, 'R']]]
    assert all(h['query_interval'][1] == h['query_length'] == len(p)
               and h['subject_interval'][1] == h['subject_length'] for h in checks)


@pytest.mark.parametrize('case', ['new_splice', 'reuse_stop', 'missing_stop', 'incomplete_source', 'changed_start'])
def test_compound_terminal_unsafe_geometry(tmp_path, case):
    data = compound_join(tmp_path, '+', terminal=('GTTGCTAAATGA', 'CAATTTTGA'))
    path = dict(data.native, sequence=data.original)
    candidate = dict(checked=path, protein=data.projected, genetic_code=1,
                     protect_rna_paths=data.models, windows={'a': {0}, 'b': {127}})
    assert splits.compound_intervals(candidate)['terminal']
    blocks = path['cds']
    start, end, _ = blocks[-1]
    if case == 'new_splice':
        blocks[-1:] = [[start, end-9, 0], [end+24, end+33, 0]]
    elif case == 'reuse_stop':
        old_end = data.models[1]['blocks'][-1][1]
        blocks[-1:] = [[start, end-3, 0], [old_end-3, old_end, 0]]
    elif case == 'missing_stop':
        path['sequence'] = data.original[:-3] + 'GGA'
    elif case == 'incomplete_source':
        data.models[1]['cds'] = data.models[1]['cds'][:-3] + 'GGA'
    elif case == 'changed_start':
        a, b, _ = blocks[0]
        blocks[:1] = [[a-33, a-30, 0], [a+3, b, 0]]
    assert splits.compound_intervals(candidate) is None


def test_compound_terminal_single_new_residue(tmp_path, monkeypatch):
    data = compound_join(tmp_path, '+', terminal=('GCTTAG', 'CAATTTTAA'))
    calls = shifted_alignments(data, monkeypatch, '', compound_traces={})
    (gene,), (event,), _, _ = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1 and gene['candidates'][0]['cds'] == data.original
    terminal = event['fallback']['donor_shift']['compound_check']['terminal']
    assert terminal['replacement_peptide'] == 'A' and terminal['exact_donors'] == ['d1', 'd3', 'd4']


@pytest.mark.parametrize('case', [
    'partial_terminal', 'long_subject', 'trailing_gap', 'tail_gap', 'donor_gap', 'masked', 'last_tie', 'no_whole_match',
    'internal_gap', 'stop_only', 'old_stop_only', 'same_peptide', 'partial_source', 'no_native', 'two',
])
def test_compound_terminal_requires_complete_proof(tmp_path, monkeypatch, case):
    replacement = 'TGA' if case == 'stop_only' else 'GTTGCTAAATGA'
    old = {'same_peptide': 'GTCGCCAAGTAA', 'old_stop_only': 'TAA'}.get(case, 'CAATTTTAA')
    data = compound_join(tmp_path, '-', terminal=(replacement, old), extra=int(case == 'last_tie'))
    p, traces = data.projected, {}
    n = len(p)
    if case == 'partial_terminal':
        traces['d4'] = (str(n-1), -1)
    elif case == 'trailing_gap':
        traces['d4'] = (f'{n}-W', 1)
    elif case == 'tail_gap':
        traces['d4'] = (f'{n-2}A--W1', 0)
    elif case == 'donor_gap':
        traces['d4'] = (f'{n-1}-W1', 1)
    elif case == 'masked':
        traces['d4'] = (f'{n-1}KX', 0)
    elif case == 'last_tie':
        traces = dict.fromkeys(['d3', 'd4'], (f'{n-1}KR', 0))
    elif case == 'no_whole_match':
        for d, i in zip(['d1', 'd3', 'd4'], [n-4, n-2, n-1], strict=True):
            traces[d] = (f'{i}{p[i]}W{n-i-1}', 0)
    elif case == 'internal_gap':
        traces['d4'] = (f'61{p[61]}-1-W{n-63}', 0)
    elif case == 'partial_source':
        data.models[1]['quality']['annotated_partial'] = True
    elif case == 'no_native':
        data.paths.clear()
    calls = shifted_alignments(data, monkeypatch, case, compound_traces=traces)
    genes, events, (decision,), _ = run_shifted_join(data, monkeypatch)
    assert not genes and not events and len(calls) == 1
    if case in ('stop_only', 'old_stop_only', 'same_peptide', 'partial_source'):
        assert decision['fallback']['reason'] == 'unsafe_compound_source_junctions'
    elif case == 'no_native':
        assert decision['fallback']['reason'] == 'missing_verified_native_join'
    elif case == 'two':
        assert decision['fallback']['reason'] == 'insufficient_anchored_donor_support'
    else:
        assert decision['fallback']['reason'] == 'unconfirmed_compound_source_junctions'


@pytest.mark.parametrize('case', [
    'insertion', 'one_gap', 'compensated', 'donor_gap', 'deletion_edge', 'bridge', 'split_codon', 'masked',
    'ambiguous', 'wrong_query', 'wrong_bounds', 'minority', 'no_exact_edge', 'no_exact_split', 'no_native', 'ends', 'phase',
    'extra_path', 'partial', 'inferred', 'source_sequence', 'multiple_sources', 'low_retention', 'rna',
    'two', 'one_branch', 'protein_tie', 'off_locus_tie', 'fragment_tie', 'duplicate_query', 'orientation', 'inexact_projection',
])
def test_compound_join_withholds_unproven_changes(tmp_path, monkeypatch, case):
    data = compound_join(tmp_path, '-', int(case in ('split_codon', 'no_exact_split')),
                         extra=int(case in ('protein_tie', 'fragment_tie', 'orientation')))
    p = data.projected
    traces = {}
    def gap(i, n=1):
        return f'{i}' + ''.join(aa + '-' for aa in p[i:i+n]) + str(len(p)-i-n), -n
    if case == 'insertion':
        traces = dict.fromkeys(data.donors, gap(60, 4))
    elif case in ('one_gap', 'deletion_edge', 'bridge', 'split_codon'):
        traces['d4'] = gap({'one_gap': 63, 'deletion_edge': 166, 'bridge': 124, 'split_codon': 167}[case])
    elif case == 'compensated':
        traces['d4'] = (f'61{p[61]}-1-W{len(p)-63}', 0)
    elif case == 'donor_gap':
        traces['d4'] = (f'167-W{len(p)-167}', 1)
    elif case in ('masked', 'ambiguous', 'wrong_query', 'minority', 'wrong_bounds'):
        pair = {'masked': p[62] + 'X', 'ambiguous': p[62] + 'B', 'wrong_query': 'WY'}.get(case, p[62] + 'W')
        traces['d4'] = (f'62{pair}{len(p)-63}', int(case == 'wrong_bounds'))
        if case == 'minority':
            traces['d3'] = traces['d4']
    elif case in ('no_exact_edge', 'no_exact_split'):
        sites = [166, 167, 166 if case == 'no_exact_edge' else 168]
        for d, i in zip(['d1', 'd3', 'd4'], sites, strict=True):
            traces[d] = (f'{i}{p[i]}W{len(p)-i-1}', 0)
    elif case == 'no_native':
        data.paths.clear()
        data.request['automatic_split_merges']['target'][0]['oriongeno_transcripts'] = ['join.t']
    elif case in ('ends', 'phase', 'extra_path'):
        blocks = [b.copy() for b in data.native['cds']]
        blocks[0][1] -= 3 if case != 'phase' else 0
        blocks[1][2] += int(case == 'phase')
        other = dict(data.native, cds=blocks, end=blocks[0][1], native_transcript_id='other')
        data.paths = [other] + (data.paths if case == 'extra_path' else [])
    elif case in ('partial', 'inferred'):
        data.models[1]['quality']['annotated_partial' if case == 'partial' else 'phase_inferred'] = True
    elif case == 'source_sequence':
        data.models[0]['cds'] = 'ATGCCC' + data.models[0]['cds'][6:]
    elif case == 'multiple_sources':
        data.index.overlapping(data.native)[0]['transcript_cds'] = {'other': []}
    elif case == 'low_retention':
        data = shifted_join(tmp_path, '-', 0, 'compound', omitted='GCT' * 32)
    elif case == 'rna':
        data.counts[refine.rna_candidate_key(data.models[0], 'target')] = 1
    elif case == 'one_branch':
        data.search.panel['sister_clades']['target'] = [[data.donors]]
    elif case == 'orientation':
        data.search.positions['d4']['q'] = ('q', 'd', '+', 200, 900)
    elif case == 'inexact_projection':
        data.request['automatic_split_merges']['target'][0]['support'][0]['splice_revalidation'] = {'original_cds': []}
    calls = shifted_alignments(data, monkeypatch, case, compound_traces=traces)
    if case == 'duplicate_query':
        data.search.subjects.insert(4, ('d4', 'q'))
    genes, events, (decision,), _ = run_shifted_join(data, monkeypatch)
    assert not genes and not events and len(calls) == 1
    audit = decision['fallback']
    if traces:
        assert audit['reason'] == 'unconfirmed_compound_source_junctions'
    if case in ('partial', 'source_sequence', 'low_retention'):
        assert audit['reason'] == 'unsafe_compound_source_junctions'
    if case == 'extra_path':
        assert audit['reason'] == 'competing_native_joins'
    if case in ('no_native', 'ends', 'phase'):
        assert audit['reason'] == 'missing_verified_native_join'
    if case == 'off_locus_tie':
        assert audit['excluded_donors']['d2'] == 'ambiguous_protein_hit'
    if case in ('protein_tie', 'fragment_tie'):
        assert audit['reason'] == 'conflicting_donor_assignments' and audit['protein_donors'] == ['d1', 'd3', 'd5']
        assert audit['excluded_donors']['d4'] == (
            'ambiguous_protein_hit' if case == 'protein_tie' else 'rival_fragment_assignment')


@pytest.mark.parametrize('case', ['supported', 'two', 'unpaired', 'matched'])
def test_compound_marker_abstains_only_after_proof(tmp_path, monkeypatch, case):
    data = compound_join(tmp_path, '+', extra=2)
    data.search.panel['sister_clades']['target'] = [[['d1', 'd2', 'd3']], [['d4', 'd5', 'd6']]]
    flanks = data.search.flanking_blocks
    data.search.positions['d6']['alt'] = ('alt', 'd', '-', 1200, 1300)
    def markers(species, donor):
        if donor == 'd1' and case != 'matched':
            return flanks(species, 'd2')
        blocks, target = flanks(species, donor)
        if donor == 'd6':
            block = [*blocks[0], ('r', 'alt')]
            raw = '###\n' + ''.join(f'{t} {q} {"20L" if q == "alt" else "100"}\n' for t, q in block)
            blocks = splits.scored_anchor_blocks([block], raw.encode())
        return blocks, target
    data.search.flanking_blocks = markers
    traces = {'d4': (f'60{data.projected[60]}-{len(data.projected)-61}', -1)} if case == 'unpaired' else {}
    shifted_alignments(data, monkeypatch, case, compound_traces=traces)
    genes, _, (decision,), _ = run_shifted_join(data, monkeypatch)
    audit = decision['fallback']
    assert 'd6' not in audit['protein_donors']
    if case == 'supported':
        assert genes and audit['excluded_donors']['d6'] == 'abstained_incompatible_lifted_outer_marker'
    else:
        assert not genes and audit['excluded_donors']['d6'] == 'ambiguous_flanks'


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize(('phase', 'case'), [(0, 'exact'), (1, 'exact'), (2, 'exact'), (0, 'slip'), (0, 'duplicate')])
def test_coanchor_adopts_only_verified_source_donor(tmp_path, monkeypatch, strand, phase, case):
    data = shifted_join(tmp_path, strand, phase, case)
    if case == 'duplicate':
        data.paths.append(dict(data.native, native_transcript_id='join.copy'))
    calls = shifted_alignments(data, monkeypatch, case)
    (gene,), (event,), (decision,), selected = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1 and set(calls[0]) == {data.projected, data.retained, *(m['protein'] for m in data.models)}
    assert decision['reason'] == 'merge_applied'
    expected = 'target_ggmerge_' + hashlib.sha256(repr((refine.coding_shape(data.native), ('a', 'b'))).encode()).hexdigest()[:16]
    assert decision['candidate_id'] != expected == decision['adopted_candidate_id'] == event['candidate_id'] == gene['gene_id']
    assert selected[expected]['source_transcript_id'] == expected + '.t1'
    model, = gene['candidates']
    assert model['cds'] == data.sequence and model['protein'] == data.retained
    assert model['blocks'] == event['cds'] == data.native['cds']
    assert decision['adopted_cds_sha256'] == event['cds_sha256'] == hashlib.sha256(data.sequence.encode()).hexdigest()
    assert event['oriongeno_transcripts'] == (['join.t', 'join.copy'] if case == 'duplicate' else ['join.t'])
    assert 'projection_source' not in model and 'projection_support' not in event and 'ordinary_projection_donors' not in event
    audit = event['fallback']
    assert audit == decision['fallback'] and audit['reason'] == 'supported_merge'
    assert audit['exact_ordinary_queries'] == {} and audit['matching_ordinary_donors'] == [] and audit['minimum_species'] == 3
    change = audit['donor_shift']
    assert change['proposal']['cds_sha256'] == decision['cds_sha256'] == hashlib.sha256(data.original.encode()).hexdigest()
    assert change['proposal']['fallback']['exact_ordinary_queries'] == {'d1': 'q', 'd2': 'q'}
    assert change['native']['candidate_id'] == expected and change['verified_native_junction']
    assert (change['source_gene_id'], change['added_bases'], change['phase']) == ('a', 12, phase)
    assert (change['native_splice'], change['projected_splice']) == ('GC-AG', 'GT-AG')
    assert event['support'] == decision['support'] and audit['protein_donors'] == ['d1', 'd3', 'd4']
    assert all(h['paired_coverage'] == 1. and h['internal_anchors']['target_ids'] == ['a', 'b'] for h in event['support'])
    at = 61 if case == 'slip' or phase == 1 else 60
    assert all(h['insertion_check']['projected_gap'] == [at, at+4] for h in event['support'])


@pytest.mark.parametrize(('case', 'reason'), [
    ('absent', 'missing_verified_native_join'), ('phase', 'missing_verified_native_join'),
    ('long', 'missing_verified_native_join'), ('unsafe', 'unsafe_donor_motif'),
    ('other_boundary', 'native_path_mismatch'), ('two_paths', 'competing_native_joins'),
    ('substitution', 'not_a_pure_insertion'), ('inferred', 'unsafe_source_donor_shift'),
    ('internal_stop', 'invalid_cds_or_insufficient_in_frame_retention'), ('noncanonical', 'noncanonical_start_codon'),
    ('missing_transcript', 'native_path_mismatch'), ('multiple_sources', 'ambiguous_source_junction'),
    ('wrong_chromosome', 'missing_verified_native_join'), ('wrong_strand', 'missing_verified_native_join'),
    ('rna', 'target_rna_available'), ('two', 'insufficient_anchored_donor_support'),
    ('missing_native_hit', 'insufficient_anchored_donor_support'), ('native_tie', 'insufficient_anchored_donor_support'),
    ('fragment_tie', 'conflicting_donor_assignments'), ('overlap', 'conflicting_donor_assignments'),
    ('paired', 'unconfirmed_projection_insertion'), ('partial_gap', 'unconfirmed_projection_insertion'),
    ('unpaired_flank', 'unconfirmed_projection_insertion'), ('donor_insertion', 'unconfirmed_projection_insertion'),
    ('discordant', 'discordant_insertion_donors'),
    ('short', 'short_coding_intron'), ('protected', 'ineligible_or_protected_source'),
    ('checksum', 'changed_projection_cds_or_ownership'),
])
def test_shifted_projection_cannot_escape_failed_proof(tmp_path, monkeypatch, case, reason):
    data = shifted_join(tmp_path, '-', 2 if case == 'substitution' else 0, case)
    a, b, c = data.native['cds']
    if case == 'absent':
        data.paths.clear()
    elif case == 'missing_transcript':
        del data.native['native_transcript_id']
    elif case == 'multiple_sources':
        for owner in data.index.overlapping(data.native):
            if owner['gene_id'] == 'a':
                owner['transcript_cds'] = {'a.t': owner['cds'], 'other': owner['cds']}
    elif case == 'wrong_chromosome':
        data.native['seqid'] = 'elsewhere'
    elif case == 'wrong_strand':
        data.native['strand'] = '+'
    elif case == 'phase':
        data.native['cds'] = [a, [*b[:2], 1], c]
    elif case == 'long':
        data.request['parameters']['max_intron'] = 72
    elif case in ('other_boundary', 'two_paths'):
        other = dict(data.native, cds=[a, [b[0]-3, b[1], 0], c], native_transcript_id='variant')
        data.paths = [other] + (data.paths if case == 'two_paths' else [])
    elif case == 'inferred':
        data.models[0]['quality']['phase_inferred'] = True
    elif case == 'rna':
        data.counts[refine.rna_candidate_key(data.models[0], 'target')] = 1
    elif case == 'short':
        data.request['parameters']['min_intron'] = 69
    elif case == 'protected':
        data.models[0]['quality']['annotated_exception'] = 'annotated_pseudogene'
    elif case == 'checksum':
        data.request['automatic_split_merges']['target'][0]['cds_sha256'] = '0' * 64
    calls = shifted_alignments(data, monkeypatch, case)
    genes, events, (decision,), _ = run_shifted_join(data, monkeypatch)
    assert not genes and not events and len(calls) <= 1
    assert decision.get('fallback', decision)['reason'] == reason
    if case in ('fragment_tie', 'overlap'):
        assert decision['fallback']['excluded_donors']['d4'] == (
            'rival_fragment_assignment' if case == 'fragment_tie' else 'overlapping_or_unordered_fragments')
    if reason == 'unconfirmed_projection_insertion':
        assert decision['fallback']['unconfirmed_donors'] == ['d4']


@pytest.mark.parametrize('case', ['ordinary', 'strict', 'native_rna'])
def test_shift_conflict_preserves_independent_routes(tmp_path, monkeypatch, case):
    data = shifted_join(tmp_path, '+', 0, case)
    if case == 'native_rna':
        data.counts[refine.rna_candidate_key(dict(data.native, blocks=data.native['cds']), 'target')] = 2
    calls = shifted_alignments(data, monkeypatch, case)
    (gene,), (event,), (decision,), _ = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1 and 'fallback' not in event
    if case == 'native_rna':
        assert gene['candidates'][0]['cds'] == data.sequence and event['whole_cds_rna_witnesses'] == 2
        assert decision['fallback']['reason'] == 'target_rna_available'
    else:
        assert gene['candidates'][0]['cds'] == data.original and decision['reason'] == 'merge_applied'
        assert event['basis'] == ('conserved_coding_bridge_and_complementary_fragments' if case == 'ordinary'
                                  else 'miniprot_and_complementary_donor_proteins')


@pytest.mark.parametrize('case', [
    'inverted', 'right', 'forward', 'remote_reuse', 'swap', 'unscored', 'bad_replay', 'lifted', 'tie',
    'nonconsecutive', 'overlap', 'paralog', 'duplicate', 'unplaced', 'unknown', 'opposite', 'wrong_single',
    'partial', 'far', 'second_block', 'extra_internal', 'rival_query', 'rival_source', 'single_internal', 'extra_local',
    'other_branch_missing', 'inexact', 'flagged', 'wrong_query', 'fragment_tie', 'protein_tie', 'other_tie',
])
def test_coanchor_tandem_outer_marker_requires_invariant_bounds(tmp_path, monkeypatch, case):
    data = shifted_join(tmp_path, '-', 0, case)
    data.paths = []
    blocks = data.native['cds']
    # The opposite-strand intronic CDS has its own intact ORF and must survive.
    end = blocks[0][0] - 20
    nested = 'ATG' + 'GCT' * 8 + 'TAA'
    data.genome.dna = data.genome.dna[:end-30] + nested + data.genome.dna[end:]
    data.models.append(source_model('nested', [[end-30, end, 0]], nested, '+'))
    data.index = ownership(data.models)
    projected = [dict(projection('q', d, blocks, '-', data.sequence, ['a', 'b']), search='synteny_interval')
                 for d in data.donors[:2]]
    if case == 'flagged':
        projected[0]['problems'].append('outside_expected_synteny_interval')
    if case == 'wrong_query':
        projected[0]['evidence']['query'] = 'hi'
    rows = rescue.split_model_candidates(projected, data.index, 'target')
    if case == 'inexact':
        rows[0]['support'][0]['splice_revalidation'] = {'original_cds': [[400, end, 0]]}
    data.request['automatic_split_merges']['target'] = rows
    if case == 'other_branch_missing':
        data.search.panel['sister_clades']['target'] = [[data.donors]]
    original = data.search.flanking_blocks
    _, target = original('target', 'd1')
    strand = '-' if case == 'forward' else '+'
    pos = data.search.positions['d1']
    for d in ('lo', 'hi', 'q'):
        pos[d] = (d, 'd', strand, *pos[d][3:])
    low, high = ('lo', 'hi') if strand == '-' else ('hi', 'lo')
    marker = 'r' if case == 'right' else 'l'
    direct = [('l', low), ('b', 'q'), ('a', 'q'), ('r', high), (marker, 'alt')]
    pos['alt'] = ('alt', 'd', strand, 100, 160) if case in ('right', 'forward') else ('alt', 'd', strand, 1150, 1200)
    target.update(u=('u', 'other', '-', 0, 100), v=('v', 'other', '-', 500, 600), mid=('mid', 'c', '-', 460, 510))
    links = [direct]
    if case == 'remote_reuse':
        links.append([('u', 'hi'), ('v', 'alt')])
    elif case == 'nonconsecutive':
        pos['between'] = ('between', 'd', '+', 1100, 1140)
    elif case in ('overlap', 'partial', 'far'):
        x = {'overlap': 1099, 'partial': 899, 'far': 1000101}[case]
        pos['alt'] = ('alt', 'd', '+', x, x+50)
    elif case == 'paralog':
        pos['alt'] = ('hi', *pos['alt'][1:])
    elif case == 'duplicate':
        direct.append(direct[-1])
    elif case == 'unplaced':
        del pos['alt']
    elif case in ('unknown', 'opposite', 'wrong_single'):
        d = 'lo' if case == 'wrong_single' else 'alt'
        pos[d] = (d, 'd', '.' if case == 'unknown' else '-', *pos[d][3:])
    elif case == 'second_block':
        links.append([('l', 'hi'), ('r', 'lo')])
    elif case == 'extra_internal':
        direct.append(('mid', 'alt'))
    elif case == 'extra_local':
        target['farther'] = ('farther', 'c', '-', 10, 80)
        pos['local'] = ('local', 'd', '+', 930, 960)
        direct.append(('farther', 'local'))
    elif case in ('rival_query', 'rival_source', 'single_internal'):
        links.append([{'rival_query': ('u', 'q'), 'rival_source': ('a', 'x'), 'single_internal': ('mid', 'lo')}[case]])
    if case == 'swap':
        links = [[(d, t) for t, d in block] for block in links]
    scores = ['640', '590', '580', '610', {'lifted': '480L', 'tie': '640'}.get(case, '480'), '100']
    raw = ''.join('###\n' + ''.join(f'{t} {d} {scores[i]}\n' for i, (t, d) in enumerate(block))
                  for block in links).encode()
    if case == 'bad_replay':
        raw = raw.replace(b'b q', b'b z')
    scored = splits.scored_anchor_blocks(links, None if case == 'unscored' else raw, swap=case == 'swap')
    data.search.flanking_blocks = lambda s, d: (scored, target) if d == 'd1' else original(s, d)
    calls = shifted_alignments(data, monkeypatch, case, tandem=True)
    genes, events, (decision,), selected = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1
    audit = decision['fallback']
    if case not in ('inverted', 'right', 'forward', 'remote_reuse', 'swap'):
        assert not genes and not events and audit['reason'] != 'supported_merge'
        if case == 'other_tie':
            assert audit['reason'] == 'conflicting_donor_assignments'
        if case == 'other_branch_missing':
            assert audit['excluded_donors']['d1'] == 'missing_independent_sister_branch'
        return
    event, = events
    assert selected['nested'] == {'candidate_id': 'nested.t'} and event['replaced_gene_ids'] == ['a', 'b']
    assert decision['reason'] == 'merge_applied' and event['fallback'] == audit
    assert audit['protein_donors'] == ['d1', 'd3'] and audit['matching_ordinary_donors'] == ['d1']
    evidence = event['support'][0]['internal_anchors']
    assert evidence['target_ids'] == ['a', 'b'] and evidence['tandem_marker'] == marker
    assert evidence['query'] == 'q' and evidence['relative_locus'] == 'inside'
    assert evidence['inverted'] == (case != 'forward')
    choices = evidence['alternatives']
    assert len(choices) == 2 and not any(a['lifted'] for a in choices)
    assert {a['score'] for a in choices} == {480, 610 if marker == 'r' else 640}
    assert {a['query'] for a in choices} == {'alt', high if marker == 'r' else low}
    assert {tuple(a['donor_interval']) for a in choices} == {
        ('d', 100, 1000, strand), ('d', 160, 1000, strand) if case in ('right', 'forward') else ('d', 100, 1150, strand)}


def _remote_merge_blocks(target, pos, blocks, case):
    """Two empty alternatives with distant many-to-many links, plus reused external bounds."""
    target.update(u=('u', 'c', '+', 120, 150), v=('v', 'c', '+', 750, 775),
                  w=('w', 'c', '+', 105, 115), z=('z', 'c', '+', 780, 790))
    pos.update(w=('w', 'third', '+', 0, 50), z=('z', 'third', '+', 1000, 1050))
    blocks.append([('w', 'w'), ('z', 'z')])
    for block, chrom, size in zip(blocks[1:], ('other', 'third'), (457, 56), strict=True):
        for i in range(size-2):
            t, d = f'{chrom}_t{i}', f'{chrom}_d{i}'
            start = 3000 + 100*i
            target[t] = (t, 'c', '+', start, start+50)
            pos[d] = (d, chrom, '+', start, start+50)
            block.append((t if i != 2 else block[-1][0], d if i != 4 else block[-1][1]))
    target.update(p=('p', 'remote', '+', 0, 50), s=('s', 'remote', '-', 100, 150),
                  f=('f', 'c', '+', 90000, 90100), g=('g', 'c', '+', 91000, 91100))
    pos.update(f=('f', 'd', '+', 1100, 1150), g=('g', 'fourth', '+', 100, 150),
               h=('h', 'fourth', '+', 200, 250))
    blocks.extend([[('p', 'lo'), ('s', 'hi')], [('f', 'alt'), ('g', 'f')],
                   [('p', 'x'), ('s', 'y')], [('r', 'g'), ('g', 'h')]])
    if case == 'remote_reordered':
        blocks.reverse()
    elif case == 'remote_empty_only':
        del blocks[3:]
    elif case == 'remote_bounds_only':
        del blocks[1:3]
    elif case == 'remote_same_chromosome':
        for _, d in blocks[2]:
            pos[d] = (d, 'other', *pos[d][2:])
    elif case == 'remote_singleton':
        blocks.append([('p', 'alt')])
    elif case == 'remote_missing':
        blocks[3].append(('p', 'missing'))
    elif case == 'remote_mixed':
        blocks[4].append(('p', 'lo'))
    elif case == 'remote_repeat':
        blocks.append([('f', 'alt'), ('g', 'hi')])
    elif case == 'remote_target_fragment':
        blocks.append([('r', 'h')])
    elif case == 'remote_empty_fragment':
        blocks.append([('f', 'x')])
    elif case == 'remote_unplaced':
        pos['third_d12'] = ('third_d12', '.', '+', 10, 100)
    elif case == 'remote_query_alias':
        pos['other_d10'] = ('q', *pos['other_d10'][1:])
    elif case == 'remote_source_alias':
        target['p'] = ('a', *target['p'][1:])
    elif case == 'remote_partial':
        target['f'] = ('f', 'c', '+', 701, 720)
    elif case == 'remote_malformed_gap':
        # A reversed interval must not cancel the internal singleton in the endpoint counts.
        target.update(inner=('inner', 'c', '+', 300, 325), bad=('bad', 'c', '+', 950, 10))
        blocks.extend([[('inner', 'missing')], [('bad', 'missing')]])
    elif case == 'remote_local_partner':
        blocks[0].append(('f', 'alt'))
        blocks.pop(4)
    elif case in ('remote_inner', 'remote_empty_inner'):
        d = 'f' if case == 'remote_inner' else 'third_d10'
        pos[d] = (d, pos[d][1], '+', 725, 750)
        if d == 'f':
            blocks[0].append(('p_local', d))
            target['p_local'] = ('p_local', 'c', '+', 2000, 2050)
    elif case == 'remote_empty_tie':
        blocks[1].append(('u', 'other_d10'))
    elif case == 'remote_local_alias':
        blocks[1].append(('l', 'other_d10'))
    elif case == 'remote_wrong_strand':
        pos['hi'] = ('hi', 'd', '+', 800, 850)


def _shared_merge_blocks(target, pos, blocks, case):
    """One focal block, two different empty windows, the last one inverted."""
    focal = blocks[0]
    if case != 'window_lift_only':
        target.update(u=('u', 'c', '+', 130, 160), v=('v', 'c', '+', 730, 760))
        pos.update(r2=('r2', 'other', '-', 1200, 1250), l3=('l3', 'third', '-', 1300, 1350),
                   u3=('u3', 'third', '-', 1000, 1050), v3=('v3', 'third', '-', 200, 250),
                   r3=('r3', 'third', '+', 0, 50))
        blocks[1] = [('l', 'x'), ('v', 'y'), ('r', 'r2')]
        blocks.append([('l', 'l3'), ('u', 'u3'), ('v', 'v3'), ('r', 'r3')])
    if case == 'window_bounds_only':
        return
    # The two separate downstream targets map between the primary and
    # the weaker lifted copy. Neither is an alternative for the marker.
    target.update(p=('p', 'c', '+', 1200, 1250), s=('s', 'c', '+', 2000, 2050))
    pos.update(p=('p', 'd', '+', 1500, 1550), s=('s', 'd', '+', 4000, 4050),
               alt=('alt', 'd', '+', 9000, 9050))
    focal.extend([('p', 'p'), ('s', 's')])
    if case == 'window_reordered':
        focal[-2:] = reversed(focal[-2:])
        blocks.reverse()
    elif case in ('window_inverted', 'window_left'):
        pos.update(p=('p', 'd', '-', 60, 80), s=('s', 'd', '-', 30, 50), alt=('alt', 'd', '-', 0, 15))
        if case == 'window_inverted':
            focal[0], focal[3] = ('l', 'hi'), ('r', 'lo')
            pos['q'] = ('q', 'd', '+', 200, 700)
        else:
            focal[4] = ('l', 'alt')
            target.update(p=('p', 'c', '-', 30, 40), s=('s', 'c', '-', 0, 10))
    elif case == 'window_crossed':
        pos['l3'] = ('l3', 'third', '-', 80, 130)
    elif case == 'window_inner_lift':
        # Both choices still enclose q, but p and s now lie inside the primary.
        pos.update(hi=('hi', 'd', '-', 9000, 9050), alt=('alt', 'd', '+', 800, 850))
    elif case == 'window_remote_partner':
        target.update(f=('f', 'remote', '+', 100, 150), g=('g', 'remote', '+', 200, 250))
        blocks.append([('f', 'p'), ('g', 's')])
    elif case == 'window_extra_choice':
        pos['copy'] = ('copy', 'third', '+', 60, 90)
        blocks[2].append(('r', 'copy'))
    elif case in ('window_local_rival', 'window_local_overlap', 'window_local_alias'):
        # The same right marker is exterior here. An unrelated link must
        # not claim its partner or overlap either end of this link.
        start = 899 if case == 'window_local_alias' else 20000
        target['other'] = ('other', 'c', '+', start, start+60)
        start = 1249 if case == 'window_local_overlap' else 1500
        pos['other'] = ('other', 'other', '+', start, start+60)
        blocks[1].append(('other', 'r2' if case == 'window_local_rival' else 'other'))
    elif case in ('window_wrong_side', 'window_target_overlap'):
        start = 0 if case == 'window_wrong_side' else 899
        target['p'] = ('p', 'c', '+', start, start+40)
    elif case in ('window_core', 'window_primary_overlap', 'window_lift_overlap', 'window_swapped', 'window_overlap'):
        start = {'window_core': 730, 'window_primary_overlap': 849, 'window_lift_overlap': 8999,
                 'window_swapped': 5000, 'window_overlap': 3990}[case]
        d = 's' if case == 'window_lift_overlap' else 'p'
        pos[d] = (d, 'd', '+', start, start+50)
    elif case in ('window_partner', 'window_competitor', 'window_third_copy'):
        pos['extra'] = ('extra', 'd', '+', 5000, 5050)
        target['extra'] = ('extra', 'c', '+', 2400, 2450)
        focal.append({'window_partner': ('p', 'extra'), 'window_competitor': ('extra', 's'),
                      'window_third_copy': ('r', 'extra')}[case])
    elif case == 'window_alias':
        pos['p'] = ('s', *pos['p'][1:])
    elif case == 'window_singleton':
        blocks.append([('p', 'x')])
    elif case == 'window_unbounded':
        pos['alt'] = ('alt', 'd', '+', 1000151, 1000201)


@pytest.mark.parametrize('case', [
    'right', 'left', 'inverted', 'untied', 'matched', 'two_votes', 'one_branch', 'inexact',
    'fragment_rival', 'protein_rival', 'projection_rival', 'other_conflict',
    'absent', 'bad_replay', 'primary', 'both_lifted', 'tie', 'stronger', 'compatible', 'wrong_primary',
    'unknown_strand', 'wrong_left', 'partial', 'partial_second', 'overlap', 'unbounded', 'unplaced', 'duplicate',
    'extra_internal', 'singleton_internal', 'unplaced_internal', 'partial_block',
    'source_reused', 'query_reused', 'marker_reused', 'source_outside', 'query_alias',
    'source_rival', 'other_interval', 'other_tie', 'other_incomplete',
    'remote_reuse', 'remote_reordered', 'remote_empty_only', 'remote_bounds_only', 'remote_same_chromosome',
    'remote_singleton', 'remote_missing', 'remote_mixed', 'remote_repeat',
    'remote_target_fragment', 'remote_empty_fragment', 'remote_unplaced', 'remote_query_alias', 'remote_source_alias',
    'remote_partial', 'remote_malformed_gap', 'remote_local_partner', 'remote_inner', 'remote_empty_inner', 'remote_empty_tie',
    'remote_local_alias', 'remote_wrong_strand',
    'window_shared', 'window_bounds_only', 'window_lift_only', 'window_reordered', 'window_inverted', 'window_left',
    'window_crossed', 'window_extra_choice', 'window_wrong_side', 'window_target_overlap', 'window_core',
    'window_primary_overlap', 'window_lift_overlap', 'window_swapped', 'window_overlap', 'window_partner',
    'window_competitor', 'window_third_copy', 'window_alias', 'window_singleton', 'window_unbounded',
    'window_local_rival', 'window_local_overlap', 'window_local_alias', 'window_inner_lift', 'window_remote_partner',
])
def test_coanchor_marker_abstention_never_supplies_a_vote(tmp_path, monkeypatch, case):
    target = dict(l=('l', 'c', '+', 50, 100), r=('r', 'c', '-', 800, 900),
                  a=('a', 'c', '-', 200, 400), b=('b', 'c', '-', 500, 700),
                  u=('u', 'c', '+', 0, 25), v=('v', 'c', '+', 950, 975))
    pos = dict(lo=('lo', 'd', '+', 100, 150), hi=('hi', 'd', '-', 800, 850),
               q=('q', 'd', '-', 200, 700), alt=('alt', 'd', '+', 900, 950),
               x=('x', 'other', '+', 0, 50), y=('y', 'other', '+', 1000, 1050))
    direct = [('l', 'lo'), ('a', 'q'), ('b', 'q'), ('r', 'hi')]
    other = [('u', 'x'), ('v', 'y')]
    ordinary_target = target.copy()
    tied = [*direct, ('r', 'alt')]
    scores = ['500', '600', '700', '1390', '238L']
    blocks = [tied, other.copy()]
    if case == 'untied':
        tied.pop()
    elif case in ('left', 'partial_second', 'inverted'):
        pos['alt'] = ('alt', 'd', '-', 0, 50)
        if case != 'inverted':
            tied[-1] = ('l', 'alt')
            if case == 'partial_second':
                pos['alt'] = ('alt', 'd', '-', 151, 201)
        else:
            tied[0], tied[3] = ('l', 'hi'), ('r', 'lo')
            pos['q'] = ('q', 'd', '+', 200, 700)
    elif case in ('primary', 'both_lifted', 'tie', 'stronger'):
        scores[-2:] = {'primary': ['1390', '238'], 'both_lifted': ['1390L', '238L'],
                       'tie': ['1390', '1390L'], 'stronger': ['1390', '1391L']}[case]
    elif case in ('compatible', 'wrong_primary', 'unknown_strand', 'wrong_left'):
        d, strand = {'compatible': ('alt', '-'), 'wrong_primary': ('hi', '+'),
                     'unknown_strand': ('alt', '.'), 'wrong_left': ('lo', '-')}[case]
        pos[d] = (d, 'd', strand, *pos[d][3:])
    elif case in ('partial', 'overlap', 'unbounded'):
        start = {'partial': 699, 'overlap': 849, 'unbounded': 1000151}[case]
        pos['alt'] = ('alt', 'd', '+', start, start+50)
    elif case in ('unplaced', 'duplicate', 'extra_internal', 'source_rival'):
        target['mid'] = ('mid', 'c', '-', 415, 435)
        pos['z'] = ('z', 'd', '-', 750, 775)
        tied.append({'unplaced': ('mid', 'unknown'), 'duplicate': tied[0],
                     'extra_internal': ('mid', 'z'), 'source_rival': ('a', 'z')}[case])
    elif case in ('source_reused', 'query_reused', 'marker_reused'):
        blocks.append([{'source_reused': ('a', 'x'), 'query_reused': ('u', 'q'), 'marker_reused': ('u', 'alt')}[case]])
    elif case in ('singleton_internal', 'unplaced_internal', 'partial_block'):
        target['mid'] = ('mid', 'c', '-', 415, 435)
        pos['inner'] = ('inner', 'd', '-', 750, 775)
        blocks.append([('mid', 'missing' if case == 'unplaced_internal' else 'inner')])
        if case == 'partial_block':
            pos['z'] = ('z', 'd', '-', 0, 25)
            blocks[-1].append(('u', 'z'))
    elif case == 'query_alias':
        pos['alt'] = ('q', *pos['alt'][1:])
    elif case == 'source_outside':
        target['a'] = ('a', 'c', '-', 90, 400)
    elif case == 'other_interval':
        pos.update(x=('x', 'd', '+', 2000, 2050), y=('y', 'd', '+', 3000, 3050))
    elif case in ('other_tie', 'other_incomplete'):
        pos['z'] = ('z', 'other', '+', 1100, 1150)
        blocks[1].append(('v', 'z' if case == 'other_tie' else 'unknown'))
    elif case.startswith('remote_'):
        _remote_merge_blocks(target, pos, blocks, case)
    elif case.startswith('window_'):
        _shared_merge_blocks(target, pos, blocks, case)
    raw = ''.join('###\n' + ''.join(f'{t} {d} {scores[i] if i < len(scores) else 100}\n'
                                    for i, (t, d) in enumerate(block)) for block in blocks).encode()
    if case == 'bad_replay':
        raw = raw.replace(b'v y', b'v z')
    scored = splits.scored_anchor_blocks(blocks, None if case == 'absent' else raw)
    donors = ['d1', 'd2', 'd3', 'd4', 'd5', 'd6']
    levels = [[donors]] if case == 'one_branch' else [[['d1', 'd3']], [['d4', 'd5', 'd6']]]
    panel = dict(donors={'t': donors}, sister_clades={'t': levels})

    def flanks(species, donor):
        if donor == 'd6':
            return scored, target
        return ([other] if donor == 'd2' else [direct]), ordinary_target

    search = splits.DonorSearch(panel, None, tmp_path, 1, flanking_blocks=flanks)
    search.positions = {d: dict(pos, q=('q', 'd', '-', 200, 700)) for d in donors}
    search.positions['d6'] = pos
    # d1 and d2 nominate the same path. Only d3, d4 and d5 supply clean independent votes.
    span = dict(seqid='c', strand='-', start=200, end=700, sequence='ATG')
    ordinary = {d: {'q'} for d in donors[:2]}
    support = [dict(donor=d, query='q', projection_origin='synteny_interval', coverage=1., identity=1.) for d in ordinary]
    if case == 'inexact':
        support[0]['splice_revalidation'] = {'original_cds': [[200, 701, 0]]}
    review = dict(basis='original', cds=[[200, 700, 0]], projection_support=support,
                  owner_overlap=[dict(gene_id=g) for g in 'ba'])
    decision = dict(reason='insufficient_complementary_donor_support', ambiguous_donor_species=[],
                    ordinary_projection_donors=list(ordinary))
    fragments = [('b', 'M'*50, set(range(50))), ('a', 'K'*50, set(range(50)))]
    joined = fragments[0][1] + fragments[1][1]
    candidate = dict(checked=span, genetic_code=1, review=review, decision=decision, protein=joined,
                     windows={'b': set(range(50)), 'a': set(range(50, 100))}, source_fragments=fragments,
                     projected_queries=ordinary, ordinary_queries=ordinary)
    if case == 'projection_rival':
        candidate['projection_claims'] = {('d6', 'q'): 'conflicting_projection_query'}
    active = donors[2:] + (['d1'] if case in ('matched', 'other_conflict') else [])
    if case == 'two_votes':
        active.remove('d5')
    passes = []

    def alignments(species, queries, *, batch, subject_intervals=False):
        passes.append(subject_intervals)
        for d in active:
            if subject_intervals:
                for i, (_, p, _) in enumerate(fragments):
                    yield hit(p, d, 'q', i*50, 100)
                if case == 'fragment_rival' and d == 'd6':
                    yield hit(fragments[0][1], d, 'copy', 0, 100)
            else:
                yield hit(joined, d, 'q')
                if (case, d) in (('protein_rival', 'd6'), ('other_conflict', 'd1')):
                    yield hit(joined, d, 'copy')

    monkeypatch.setattr(search, 'alignments', alignments)
    votes = search.support('t', {1: candidate}, refine.DEFAULTS, batch=(joined,))
    assert passes == [False, True]
    audit = decision['fallback']
    if case == 'inexact':
        assert not votes and audit['reason'] == 'insufficient_unambiguous_projections'
        return
    voters = ['d3', 'd4'] if case == 'two_votes' else ['d3', 'd4', 'd5']
    if case == 'untied':
        voters.append('d6')
    if case == 'matched':
        voters.insert(0, 'd1')
    assert audit['protein_donors'] == voters
    abstained = 'abstained_incompatible_lifted_outer_marker'
    if case in ('right', 'left', 'inverted', 'matched', 'untied', 'remote_reuse', 'remote_reordered',
                'remote_empty_only', 'remote_bounds_only', 'window_shared', 'window_bounds_only',
                'window_lift_only', 'window_reordered', 'window_inverted', 'window_left', 'window_remote_partner'):
        assert audit['reason'] == 'supported_merge' and [h['donor'] for h in votes[1]] == voters
        assert audit['matching_ordinary_donors'] == (['d1'] if case == 'matched' else [])
        if case.startswith(('remote_', 'window_')):
            assert audit['support_groups'] == [['d3'], ['d4', 'd5']]
            assert audit['exact_ordinary_queries'] == {'d1': 'q', 'd2': 'q'}
        if case != 'untied':
            assert audit['excluded_donors']['d6'] == ('ambiguous_flanks' if case == 'matched' else abstained)
            if case == 'remote_bounds_only':
                assert search.relative_locus('t', 'd6', span, ['q']) == 'inside'
            else:
                assert search.relative_locus('t', 'd6', span, ['q']) is None
    else:
        assert not votes and audit['reason'] == {
            'two_votes': 'insufficient_anchored_donor_support', 'one_branch': 'merge_support_on_one_sister_branch'
        }.get(case, 'conflicting_donor_assignments')
        assert audit['excluded_donors']['d6'] == {
            'query_reused': 'rival_target_assignment', 'fragment_rival': 'rival_fragment_assignment',
            'protein_rival': 'ambiguous_protein_hit', 'projection_rival': 'conflicting_projection_query',
            'partial': 'incompatible_anchor_orientation_or_overlap', 'other_conflict': abstained
        }.get(case, 'ambiguous_flanks')
        if case == 'other_conflict':
            assert audit['excluded_donors']['d1'] == 'ambiguous_protein_hit'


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


def junction_slide_data(tmp_path, strand='+', shift=2, *, first=None, middle='GAA' * 15, second=None, case=''):
    """Two complete sources with a short intervening exon and two possible splice registers."""
    first = first or 'ATG' + 'GCT' * 118
    second = second or 'ATG' + 'CAA' * 109 + 'TAA'
    prefix, exchanged = {2: ('GTGCTC', 'AGC'), 3: ('GCAGTT', 'CAG'), 4: ('GTAGGC', 'CCAGCT'),
                         5: ('GTTGAGCTC', 'GTTAGC'), 6: ('GTTGAAGCT', 'GTTCAG'),
                         9: ('GTTGCAAAGGCT', 'ACTGCAAAG')}[abs(shift)]
    if case in ('low_retention', 'low_projected'):
        prefix += 'CAA' * 27
    elif case == 'lost_fragment':
        # Projection retains 120 of 133 paired residues, native retains only 119.
        prefix += 'CAA' * 12
    elif case == 'at_ac':
        prefix = 'AT' + prefix[2:]
    elif case == 'noncanonical':
        first = 'TTG' + first[3:]
    elif case == 'internal_stop':
        exchanged = 'TAG'
    elif case == 'two_changes':
        prefix, exchanged = 'GTGCTAGTT', 'AGCAAG'
    elif case == 'silent':
        exchanged = 'GTTGAG'
    elif case == 'split_codon':
        # Both junctions split codons, at different phases. The first affected codon is synonymous.
        first, prefix, exchanged = first + 'CC', 'GTGC', 'AGCA'
    intron = prefix + 'TAA' + 'C' * 60 + ('AC' if case == 'at_ac' else 'AG')
    exon = exchanged + middle
    bridge = 'GTTGTTTAA' + 'C' * 60 + 'AG'
    if case == 'two_introns':
        # Slide a second junction silently, leaving only the first AA substitution.
        exon, bridge = exon[:-6] + 'GTTGAA', bridge[:-8] + 'AGGTTGAG'
    dna = first + intron + exon + bridge + second
    cut, start, end = len(first), len(first + intron), len(first + intron + exon)
    if strand == '-':
        dna = str(Seq(dna).reverse_complement())

    def block(a, b, phase=0):
        return [a, b, phase] if strand == '+' else [len(dna)-b, len(dna)-a, phase]

    last = block(len(dna)-len(second), len(dna))
    def chain(offset):
        cds = [block(0, cut + offset), block(start + offset, end, -(cut + offset) % 3), last]
        return cds, first + intron[:offset] + exon[offset:] + second

    proposed, original = chain(max(0, shift))
    blocks, sequence = chain(max(0, -shift))
    if case == 'two_introns':
        blocks[1:] = [block(start, end-6), block(len(dna)-len(second)-6, len(dna))]
        sequence = first + exon[:-6] + bridge[-6:] + second
    left = source_model('a', [block(0, cut + len(prefix) + 3)], first + prefix + 'TAA', strand)
    if case in ('exact_source', 'native_source'):
        offset = shift if case == 'exact_source' else 0
        source, joined = chain(offset)
        left = source_model('a', [source[0], block(start + offset, end + 9, -offset % 3)],
                            joined[:-len(second)] + bridge[:9], strand)
    models = [left, source_model('b', [last], second, strand)]
    index = ownership(models)
    native = dict(seqid='c', strand=strand, start=0, end=len(dna), cds=blocks,
                  native_gene_id='join', native_transcript_id='join.t')
    donors = ['d1', 'd2', 'd3', 'd4']
    projections = [dict(projection('q', d, proposed, strand, original, ['a', 'b']), search='synteny_interval')
                   for d in donors[:2]]
    rows = rescue.split_model_candidates(projections, index, 'target')
    panel = dict(donors={'target': donors}, sister_clades={'target': [[donors[:2]], [donors[2:]]]},
                 executable={'path': 'diamond'})
    request = dict(sources={'target': dict(gff='unused', genetic_code=1)}, parameters=dict(refine.DEFAULTS),
                   native_split_panel=panel, automatic_split_merges={'target': rows})
    search = splits.DonorSearch(panel, None, tmp_path, 1)
    for donor in donors:
        search.positions[donor] = {'q': ('q', 'c', strand, 0, len(dna)), 'rival': ('r', 'c', strand, 2000, 3000)}
    return SimpleNamespace(request=request, genome=Genome(dna), models=models, index=index, search=search,
                           native=native, paths=[native], original=original, sequence=sequence, donors=donors,
                           projected=str(Seq(original).translate())[:-1], retained=str(Seq(sequence).translate())[:-1],
                           cut=cut, counts={})


def junction_slide_hits(data, monkeypatch, case=''):
    """Supply the shared blastp output. A fourth voter can veto three positive pairs."""
    data.search.subjects = [(d, 'q') for d in data.donors] + [('d4', 'rival')]
    if case == 'duplicate_subject':
        data.search.subjects.append(('d4', 'q'))
    calls = []
    length = len(data.retained)
    pairs = zip(data.projected, data.retained, strict=True)
    site = next((i for i, (a, b) in enumerate(pairs) if a != b), data.cut // 3)

    def aligned(protein, residue, start=0):
        if protein[site] == residue:
            return str(length-start)
        return f'{site-start}{protein[site]}{residue}{length-site-1}'

    def run(command, directory, label, output):
        assert label == 'blastp'
        proteins = (directory / 'queries.fa').read_text().splitlines()[1::2]
        calls.append(proteins)
        with output.open('w') as handle:
            for i, protein in enumerate(proteins):
                for j, donor in enumerate(data.donors):
                    if case == 'two_voters' and j >= 2 or case == 'failed_bridge' and j and protein == data.projected:
                        continue
                    fault = case if donor == 'd4' else ''
                    if fault in ('extra_native_vote', 'one_voting_group') and protein == data.projected:
                        continue
                    score, start, stop, left, right, identity = 100, 0, len(protein), 0, length, 98
                    if protein in (data.projected, data.retained):
                        native = protein == data.retained
                        if native and fault == 'missing':
                            continue
                        residue = data.retained[site] if j == 0 and case != 'no_exact' else 'T'
                        if fault == 'projected_match':
                            residue = data.projected[site]
                        if native:
                            score = {'equal': 100, 'worse': 99}.get(fault, 103)
                            if fault == 'weak':
                                identity = 49
                            if fault in ('discordant', 'unknown'):
                                residue = 'X' if fault == 'unknown' else 'P'
                        trace = aligned(protein, residue)
                        if native and fault == 'subject_start':
                            left, right = 1, length + 1
                        if native and fault == 'query_start':
                            start, right = 1, length - 1
                            trace = aligned(protein, residue, start)
                        if fault == 'local_gap' or native and fault == 'offset_gap':
                            gap = 1 if fault == 'local_gap' else 5
                            trace = (f'{site-gap}-A{gap}{protein[site]}{residue}{gap}'
                                     f'{protein[site+gap+1]}-{length-site-gap-2}')
                        if native and fault == 'bad_query':
                            trace = f'{site}{data.projected[site]}{residue}{length-site-1}'
                        if case == 'stable_gap':
                            right += 1
                            trace = f'{site-10}-A' + aligned(protein, residue, site-10)
                    elif protein == data.models[0]['protein']:
                        stop = right = len(protein) if fault == 'lost_fragment' else data.cut // 3
                        trace = str(stop)
                        if case == 'stable_gap':
                            right += 1
                            trace = f'{site-10}-A10'
                    else:
                        assert protein == data.models[1]['protein']
                        if case == 'stable_gap':
                            right += 1
                        left = right - stop
                        trace = str(stop)
                    subject_length = max(length + (case == 'stable_gap'), right)
                    line = (f'q{i} d{j} {identity} {start+1} {stop} {len(protein)} '
                            f'{left+1} {right} {subject_length} {score} {trace}\n')
                    if fault == 'duplicate_subject' and protein == data.retained:
                        line = line.replace(' d3 ', ' d5 ')
                    handle.write(line)
                    if fault == 'projected_rival' and protein == data.projected:
                        # Below the ordinary identity cutoff but still a raw score rival.
                        handle.write(line.replace(' d3 98 ', ' d4 49 ').replace(' 100 ', ' 95 '))
                    if (fault in ('native_tie', 'changed_subject') and protein == data.retained
                            or fault == 'fragment_tie' and protein == data.models[0]['protein']):
                        other = 110 if fault == 'changed_subject' else 98
                        handle.write(line.replace(' d3 ', ' d4 ').replace(f' {score} ', f' {other} '))
    monkeypatch.setattr(splits, 'run', run)
    return calls


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('shift', [2, -2, 3, -4, 5, -6])
def test_junction_slide_replaces_only_the_proven_chain(tmp_path, monkeypatch, strand, shift):
    data = junction_slide_data(tmp_path, strand, shift)
    calls = junction_slide_hits(data, monkeypatch)
    (gene,), (event,), (decision,), selected = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1 and set(calls[0]) == {data.projected, data.retained, *(m['protein'] for m in data.models)}
    model, = gene['candidates']
    assert model['blocks'] == event['cds'] == data.native['cds']
    assert model['cds'] == data.sequence and model['protein'] == data.retained
    assert 'projection_source' not in model and 'projection_support' not in event
    assert event['oriongeno_transcripts'] == ['join.t']
    assert event['candidate_id'] == decision['adopted_candidate_id'] == gene['gene_id'] in selected
    assert decision['reason'] == 'merge_applied' and decision['support'] == event['support']
    assert [h['donor'] for h in event['support']] == data.donors
    assert all(h['bitscore'] == 103 and len(h['fragment_donor_intervals']) == 2 for h in event['support'])
    slide = event['junction_slide']
    site = data.cut // 3 + (abs(shift) >= 5)
    assert slide == decision['junction_slide'] and slide['residue_index'] == site
    assert slide['shift_bases'] == (-shift if strand == '+' else shift)
    assert slide['native_residue'] == data.retained[site] != slide['projected_residue']
    assert [v['subject_index'] for v in slide['evidence']] == [site] * 4
    assert [v['subject_residue'] for v in slide['evidence']] == [slide['native_residue'], 'T', 'T', 'T']
    assert slide['proposal']['candidate_id'] == decision['candidate_id'] != event['candidate_id']
    assert slide['proposal']['projection_support'] == data.request['automatic_split_merges']['target'][0]['support']
    assert all(h['bitscore'] == 100 for h in slide['proposal']['support'])
    assert event['owner_overlap'] == rescue.split_model_geometry(data.native, data.index)
    assert slide['proposal']['owner_overlap'] != event['owner_overlap']


@pytest.mark.parametrize('case', ['stable_gap', 'native_source', 'duplicate', 'extra_native_vote', 'split_codon'])
def test_junction_slide_audits_the_adopted_chain(tmp_path, monkeypatch, case):
    data = junction_slide_data(tmp_path, '-', case=case)
    if case == 'duplicate':
        data.paths.append(dict(data.native, native_transcript_id='alias'))
    junction_slide_hits(data, monkeypatch, case)
    result = run_shifted_join(data, monkeypatch)
    _, (event,), (decision,), _ = result
    assert event['cds'] == data.native['cds']
    assert decision['new_junction_witnesses'] == ([0] if case == 'native_source' else [0, 0])
    site = data.cut // 3 + (case == 'split_codon')
    assert event['junction_slide']['residue_index'] == site
    assert all(e['subject_index'] == site + (case == 'stable_gap') for e in event['junction_slide']['evidence'])
    if case == 'split_codon':
        assert event['junction_slide']['proposal']['cds'][1][2] == 2 and event['cds'][1][2] == 1
    if case == 'extra_native_vote':
        assert [v['donor'] for v in event['support']] == data.donors[:3]
        assert [v['donor'] for v in event['junction_slide']['evidence']] == data.donors[:3]
        assert event['support_groups'] == [['d1', 'd2'], ['d3']]
    if case == 'duplicate':
        assert event['oriongeno_transcripts'] == ['alias', 'join.t']
        data.paths.reverse()
        assert result == run_shifted_join(data, monkeypatch)


@pytest.mark.parametrize('case', [
    'equal', 'worse', 'missing', 'native_tie', 'changed_subject', 'fragment_tie', 'subject_start', 'query_start',
    'offset_gap', 'local_gap', 'discordant', 'unknown', 'projected_match', 'no_exact', 'two_voters', 'one_group',
    'no_native', 'bad_phase', 'no_id', 'ambiguous', 'exact_source', 'low_retention', 'long', 'two_changes',
    'rna', 'bam', 'accession', 'partial', 'strict', 'at_ac', 'noncanonical', 'internal_stop', 'low_projected',
    'lost_fragment', 'uncertain_phase', 'source_isoforms', 'weak', 'bad_query', 'projected_rival', 'no_tree',
    'duplicate_position', 'duplicate_subject', 'other_locus', 'silent', 'two_introns', 'source_id', 'source_blocks',
    'one_voting_group',
])
def test_junction_slide_failed_proof_preserves_projection(tmp_path, monkeypatch, case):
    shift = {'long': 9, 'two_changes': 6, 'silent': 6, 'low_projected': -2,
             'lost_fragment': 3, 'internal_stop': 3}.get(case, 2)
    data = junction_slide_data(tmp_path, shift=shift, case=case)
    row, = data.request['automatic_split_merges']['target']
    if case == 'one_group':
        data.search.panel['sister_clades']['target'] = [[data.donors]]
    elif case == 'one_voting_group':
        data.search.panel['sister_clades']['target'] = [[data.donors[:3]], [data.donors[3:]]]
    elif case == 'no_tree':
        data.search.panel.pop('sister_clades')
    elif case == 'no_native':
        data.paths.clear()
    elif case == 'bad_phase':
        data.native['cds'][1][2] = 2
    elif case == 'no_id':
        del data.native['native_transcript_id']
    elif case == 'ambiguous':
        a, b, c = data.native['cds']
        data.paths.append(dict(data.native, cds=[a, [b[0], b[1]+3, 0], c], native_transcript_id='other'))
    elif case == 'rna':
        data.counts['target', 'c', '+', ((0, 12),)] = 1
    elif case == 'bam':
        data.request['rna_bams'] = {'target': [{}]}
        monkeypatch.setattr(refine, 'native_rna_counts', lambda *args, **kwargs: {})
    elif case == 'accession':
        data.request['accession_rna'] = {'target': [{}]}
        monkeypatch.setattr(refine.refinement_accession_rna, 'anchored_support', lambda *_: {})
    elif case == 'partial':
        data.models[0]['quality'].update(annotated_partial=True, valid_orf=False, partial=True)
    elif case == 'uncertain_phase':
        data.models[0]['quality']['phase_inferred'] = True
    elif case == 'source_id':
        data.models[0]['source_transcript_id'] = ''
    elif case == 'source_blocks':
        data.models[0]['source_blocks'] = [[0, data.cut, 0]]
    elif case == 'source_isoforms':
        owner = data.index.overlapping(data.native)[0]
        owner['transcript_cds'] = {'one': owner['cds'], 'two': owner['cds']}
    elif case == 'duplicate_position':
        data.search.positions['d4'] = splits.read_positions(['c\t0\t600\tq\t0\t+\n', 'c\t900\t1500\tq\t0\t+\n'])
    elif case == 'other_locus':
        # An independent protein voter has its only projection at another locus.
        other = dict(row, seqid='elsewhere', owner_overlap=[{'gene_id': 'other'}],
                     support=[dict(row['support'][0], donor='d4')])
        data.request['automatic_model_repairs'] = {'target': [other]}
    elif case == 'strict':
        row['support'].extend(dict(row['support'][0], donor=d) for d in data.donors[2:])
        for hit in row['support']:
            hit['projection_origin'] = 'architecture'
    calls = junction_slide_hits(data, monkeypatch, case)
    result = run_shifted_join(data, monkeypatch)
    (gene,), (event,), (decision,), _ = result
    assert len(calls) == 1
    if case in ('lost_fragment', 'projected_rival', 'equal', 'weak'):
        assert data.retained in calls[0] and len(event['support']) == 4
    if case == 'one_voting_group':
        assert data.retained in calls[0] and event['support_groups'] == [data.donors[:3]]
    assert decision['reason'] == 'merge_applied' and 'adopted_candidate_id' not in decision
    assert gene['gene_id'] == event['candidate_id'] == row['candidate_id']
    assert gene['candidates'][0]['cds'] == data.original
    assert event['projection_support'] == row['support'] and 'junction_slide' not in event
    data.paths.clear()
    assert result == run_shifted_join(data, monkeypatch)


@pytest.mark.parametrize('case', ['failed_bridge', 'supported_source'])
def test_junction_slide_never_rescues_a_held_merge(tmp_path, monkeypatch, case):
    data = junction_slide_data(tmp_path)
    if case == 'supported_source':
        data.counts[refine.rna_candidate_key(data.models[0], 'target')] = 1
    calls = junction_slide_hits(data, monkeypatch, case)
    genes, events, (decision,), _ = run_shifted_join(data, monkeypatch)
    assert not genes and not events and len(calls) == 1
    assert decision['reason'] == ('original_fragment_supported_by_rna' if case == 'supported_source'
                                  else 'insufficient_complementary_donor_support')
    assert 'adopted_candidate_id' not in decision


@pytest.mark.parametrize('weak', [False, True])
def test_junction_slide_without_projected_hits_cannot_supply_rival_ranks(tmp_path, monkeypatch, weak):
    data = junction_slide_data(tmp_path)
    calls = junction_slide_hits(data, monkeypatch)
    alignments, shared = data.search.alignments, splits._shared_merge_hits

    def filtered(*args, **kwargs):
        for row in alignments(*args, **kwargs):
            if row[0] == data.projected:
                continue
            if weak and row[0] == data.retained:
                row[1]['identity'] = .2
            yield row

    def other_loci(candidates, best, ranks):
        # Another locus claims d4. Neither a verifier-only fragment lookup nor
        # a raw hit to its protein (also a peptide elsewhere) may dispute it.
        candidates, best = dict(candidates), dict(best)
        candidates['elsewhere'] = dict(review={'owner_overlap': [{'gene_id': 'x'}, {'gene_id': 'y'}]})
        best['elsewhere'] = {'d4': {'query': 'q'}}
        if weak:
            candidates['inactive'] = dict(review={'owner_overlap': [{'gene_id': 'z'}]},
                                          source_fragments=[('z', data.retained, set())])
        disputed = shared(candidates, best, ranks)
        assert ('d4', 'q') not in disputed
        return disputed

    monkeypatch.setattr(data.search, 'alignments', filtered)
    monkeypatch.setattr(splits, '_shared_merge_hits', other_loci)
    genes, events, (decision,), _ = run_shifted_join(data, monkeypatch)
    assert len(calls) == 1 and not genes and not events
    assert decision['reason'] == 'insufficient_complementary_donor_support'
