"""Pure positional and residue measurements on verified native split paths."""

import json
import random
from copy import deepcopy

import pytest
from Bio.Data import CodonTable

from workflow.support import refinement_split_exons as pilot

CODON = {aa: codon for codon, aa in CodonTable.unambiguous_dna_by_id[1].forward_table.items()}


def models(strand='+', remainder=0):
    rng = random.Random(410)
    first = 'M' + ''.join(rng.choices(list(CODON), k=99)) + 'A' + 'DEQYTAVICSW'
    second = 'MSDLKEHWGFPN' + 'A' + ''.join(rng.choices(list(CODON), k=99))
    left = [100, 400 + remainder, 0]
    right = [1500, 1803 - remainder, -remainder % 3]

    def chain(blocks, protein):
        if strand == '-':
            blocks = [[2000-b, 2000-a, p] for a, b, p in blocks]
        return dict(seqid='chr', strand=strand, cds=deepcopy(blocks), protein=protein)

    source = chain([left, right], first[:100] + second[12:])
    products = [chain([left, [600, 639-remainder, -remainder % 3]], first),
                chain([[1300, 1336+remainder, 0], right], second)]
    bridge = [left[1], right[0]] if strand == '+' else [500, 2000-left[1]]
    return source, products, bridge


def test_weak_alignment_reports_actual_evidence():
    source, products, bridge = models()
    donors = deepcopy(products)
    model = donors[0]
    q = model['protein']
    model['protein'] = ''.join(('A' if aa != 'A' else 'G') if i in range(4, 96, 3) or i == 105 else aa
                               for i, aa in enumerate(q))
    row = pilot.score_split_exons(source, products, bridge, donors)['first']
    assert not row['matched']
    assert row['junction_conserved'] and row['identical_context'] == 6
    assert row['aligned_residues'] == 12 and row['identical_residues'] == 11
    assert row['reason'] == 'weak_alignment' and row['identity'] < .80


def test_equally_good_gap_placements_disagree_on_the_cut():
    source, products, bridge = models()
    first, second = deepcopy(products)
    # Duplicating the residue beside the cut leaves two equally good
    # placements. Only one aligns both sides of the annotated junction.
    p = first['protein']
    first['protein'] = p[:100] + p[99:]
    first['cds'][0][0] -= 3
    row = pilot.score_split_exons(source, products, bridge, [first, second])['first']
    assert row['alignments'] == 2 and row['aligned_residues'] == row['identical_residues'] == 12
    assert not row['junction_conserved'] and not row['matched']


def test_low_coverage_retains_n_terminal_measurements():
    source, products, bridge = models()
    first, second = deepcopy(products)
    second['protein'] = second['protein'][:-12]
    second['cds'][-1][1] -= 36
    row = pilot.score_split_exons(source, products, bridge, [first, second])['second']
    assert row['junction_conserved'] and row['ungapped_context'] and row['identical_residues'] == 12
    assert row['coverage'] < .90 and row['identity'] == 1
    assert not row['matched'] and row['reason'] == 'weak_alignment'


def test_independent_ends_and_read_only_json_replay():
    source, products, bridge = models()
    donors = deepcopy(products)
    donors[0] = None
    args = [source, products, bridge, donors]
    saved = json.dumps(args)
    result = pilot.score_split_exons(*args)
    assert result['first']['reason'] == 'missing_homolog'
    assert result['first']['novel_residues'] == 12 and 'alignments' not in result['first']
    assert result['second']['matched']
    assert json.dumps(args) == saved
    assert json.loads(json.dumps(result)) == pilot.score_split_exons(*json.loads(saved))
    assert set(result) == {'first', 'second'}


@pytest.mark.parametrize('field,value,reason', [
    ('genetic_code', True, 'invalid_genetic_code'), ('genetic_code', 0, 'invalid_genetic_code'),
    ('seqid', '.', 'invalid_reference_or_strand'), ('strand', None, 'invalid_reference_or_strand'),
    ('protein', '', 'invalid_protein_or_start'), ('cds', [], 'missing_cds'),
    ('cds', [[0, 339, None]], 'invalid_cds_interval'), ('cds', [[0, 339, 1]], 'invalid_cds_phase'),
])
def test_invalid_donor_cannot_establish_a_cut(field, value, reason):
    source, products, bridge = models()
    donors = deepcopy(products)
    donors[1][field] = value
    rows = pilot.score_split_exons(source, products, bridge, donors)
    assert rows['first']['matched']
    assert not rows['second']['matched'] and not rows['second']['junction_conserved']
    assert rows['second']['reason'] == reason


@pytest.mark.parametrize('case,reason', [
    ('missing', 'missing_homolog'), ('wrong_phase', 'junction_phase_mismatch'),
    ('shift', 'junction_position_mismatch'), ('partial', 'not_new_terminal_exon'),
    ('short', 'short_novel_exon'), ('single', 'no_terminal_junction'),
    ('gap', 'gapped_or_displaced_terminal_context'), ('terminal_gap', 'gapped_or_displaced_terminal_context'),
    ('poor', 'weak_exon_identity'), ('junction', 'weak_junction_context'),
    ('repeat', 'repeated_context_or_exon'), ('alternatives', 'ambiguous_alignment'),
    ('bad', 'invalid_homolog'), ('ambiguous_aa', 'invalid_protein_or_start'),
])
def test_donor_and_exon_exclusions_leave_other_end_visible(case, reason):
    source, products, bridge = models()
    a = products[0]
    donors = deepcopy(products)
    d = donors[0]
    p = d['protein']
    if case == 'missing':
        donors[0] = None
    if case == 'wrong_phase':
        donors[0] = models('+', 1)[1][0]
    if case == 'shift':
        d['cds'][0][1] -= 3
        d['cds'][1][0] -= 3
    if case == 'partial':
        a['cds'] = [[100, 439, 0]]
    if case == 'short':
        a['cds'][1][1] -= 21
        a['protein'] = p[:-7]
    if case == 'single':
        d['cds'] = [[100, 439, 0]]
    if case == 'gap':
        d['protein'] = p[:99] + 'QQ' + p[99:-2]
    if case == 'terminal_gap':
        d['protein'] = p[:102] + p[104:] + 'II'
    if case == 'poor':
        d['protein'] = p[:-5] + 'KKKKK'
    if case == 'junction':
        d['protein'] = p[:97] + 'KKK' + p[100:]
    if case == 'repeat':
        a['protein'] = d['protein'] = p[:100] + 'L' * 12
    if case == 'alternatives':
        source['protein'] = source['protein'][:30] + 'L'*16 + source['protein'][46:]
        a['protein'] = p[:30] + 'L'*16 + p[46:]
        d['protein'] = p[:30] + 'L'*17 + p[46:]
        d['cds'][0][0] -= 3
    if case == 'bad':
        donors[0] = {}
    if case == 'ambiguous_aa':
        d['protein'] = p[:-1] + 'X'
    result = pilot.score_split_exons(source, products, bridge, donors)
    row = result['first']
    assert not row['matched'] and row['reason'] == reason
    if case in ('wrong_phase', 'shift'):
        assert not row['junction_conserved'] and row['identical_residues'] == 12
    if case == 'poor':
        assert row['junction_conserved'] and row['aligned_residues'] == 12 and row['identical_residues'] == 7
    if case == 'single':
        assert not row['junction_conserved'] and row['identical_residues'] == 12
    if case == 'junction':
        assert row['junction_conserved'] and row['ungapped_context'] and row['identical_context'] < 5
    assert result['second']['matched']


def test_junction_uses_alignment_and_distance_from_correct_end():
    source, products, bridge = models()
    first, second = deepcopy(products)
    first['protein'] = first['protein'][:20] + 'PPQ' + first['protein'][20:]
    first['cds'][0][0] -= 9
    second['protein'] += 'V'
    second['cds'][-1][1] += 3
    rows = pilot.score_split_exons(source, products, bridge, [first, second])
    assert rows['first']['matched'] and rows['first']['donor_interval'] == [103, 115]
    assert rows['second']['matched'] and rows['second']['donor_interval'] == [0, 12]


def test_short_adjacent_exons_and_splice_within_stop():
    source, products, bridge = models()
    donors = deepcopy(products)
    donors[0]['cds'][:1] = [[100, 394, 0], [500, 506, 0]]
    donors[1]['cds'][1:] = [[1500, 1506, 0], [1600, 1897, 0]]
    scores = pilot.score_split_exons(source, products, bridge, donors)
    assert {row['reason'] for row in scores.values()} == {'short_junction_context'}
    products[0]['cds'] = [[100, 402, 0], [600, 601, 1]]
    products[0]['protein'] = products[0]['protein'][:100]
    first = pilot.score_split_exons(source, products, bridge, donors)['first']
    assert first['reason'] == 'short_novel_exon' and first['novel_residues'] == 0


@pytest.mark.parametrize('case,reason', [
    ('bridge', 'not_original_splice'), ('strand', 'different_locus'), ('seqid', 'different_locus'),
    ('order', 'cds_order_or_overlap'), ('phase', 'invalid_cds_phase'),
    ('stop', 'cds_protein_length_mismatch'), ('internal_stop', 'invalid_protein_or_start'),
    ('backwards', 'overlapping_or_reversed_products'), ('overlap', 'overlapping_or_reversed_products'),
    ('retained', 'inconsistent_source_translation'), ('no_anchor', 'unmapped_source_flank'),
    ('frame', 'out_of_frame_source_overlap'), ('bool', 'invalid_cds_interval'),
    ('code', 'inconsistent_target_code'), ('missing_product', 'invalid_pair_or_splice'),
    ('unpaired', 'invalid_homolog_pair'), ('invalid_start', 'invalid_protein_or_start'),
])
def test_target_must_reconstruct_both_flanks(case, reason):
    source, products, bridge = models()
    donors = deepcopy(products)
    a, b = products
    if case == 'bridge':
        bridge[0] += 1
    if case == 'strand':
        source['strand'] = '-'
        source['cds'].reverse()
    if case == 'seqid':
        b['seqid'] = 'other'
    if case == 'order':
        b['cds'].reverse()
    if case == 'phase':
        b['cds'][1][2] = 1
    if case == 'stop':
        a['cds'][1][1] -= 3
    if case == 'internal_stop':
        b['protein'] += '*'
    if case == 'backwards':
        products.reverse()
    if case == 'overlap':
        b['cds'][0] = [630, 666, 0]
    if case == 'retained':
        source['protein'] = 'MWK' + source['protein'][3:]
    if case == 'no_anchor':
        a['cds'][0] = [410, 710, 0]
        a['cds'][1] = [720, 759, 0]
    if case == 'frame':
        a['cds'][0] = [101, 401, 0]
    if case == 'bool':
        a['cds'][0][2] = False
    if case == 'code':
        a['genetic_code'] = 11
    if case == 'missing_product':
        products.pop()
    if case == 'unpaired':
        donors.pop()
    if case == 'invalid_start':
        source['protein'] = 'Q' + source['protein'][1:]
    result = pilot.score_split_exons(source, products, bridge, donors)
    assert all(not row['matched'] and row['reason'] == reason for row in result.values())
