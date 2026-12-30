"""Offline protein-boundary proofs, including the reverse DIAMOND table contract."""

import sys
from importlib import import_module
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'support'))
boundary = import_module('refinement_protein_boundaries')


def test_pilot_keys_are_distinct_and_closed():
    assert boundary.mode_key('default') == {}
    for mode in ('anchored', 'boundary'):
        assert boundary.mode_key(mode) == {'protein_boundary_mode': mode}
    for invalid in ('', None, 'on', 'Boundary'):
        with pytest.raises(ValueError, match='protein_boundary_mode'):
            boundary.mode_key(invalid)


def test_only_native_distinct_paths_are_eligible():
    a = dict(native_gene_id='a', native_transcript_id='a.1', sequence='ATG')
    b = dict(native_gene_id='b', native_transcript_id='b.1', sequence='ATG')
    candidate = dict(owner='gene', genetic_code=1, paths=[a, b], proteins=['M', 'M'])
    assert boundary.native_pair(candidate)
    for changed in (dict(projection_paths=[]), dict(owner=None), dict(genetic_code=None),
                    dict(paths=[a, a]), dict(paths=[a, b, b]), dict(paths=[a, dict(b, native_gene_id='a')]),
                    dict(paths=[a, dict(b, projection_queries={})]), dict(paths=[a, dict(b, native_transcript_id=None)])):
        assert not boundary.native_pair(candidate | changed)


@pytest.mark.parametrize('end', ['C', 'N'])
@pytest.mark.parametrize('gap', ['A-', '-A'])
@pytest.mark.parametrize('run', [0, 1, 5, 6, 7])
def test_both_sequences_must_pair_over_the_terminal_six(end, gap, run):
    lengths = [100 + (aa == 'A') for aa in gap]
    q, s = lengths
    btop = f'{100-run}{gap}{run}' if end == 'C' else f'{run}{gap}{100-run}'
    proof = boundary.terminal_proof('A' * q, 'A' * s, (btop, (0, q, q, 0, s, s)), end)
    assert bool(proof) == (run >= 6)
    if proof:
        assert proof['paired_residues'] == 100
        assert proof['query_residues'] == proof['donor_residues'] == 'AAAAAA'


@pytest.mark.parametrize('end', ['C', 'N'])
@pytest.mark.parametrize('q,s', [(1, 0), (0, 1), (1, 1)])
def test_terminal_offsets_are_directional(end, q, s):
    bounds = (q, 100+q, 100+q, s, 100+s, 100+s) if end == 'N' else (0, 100, 100+q, 0, 100, 100+s)
    args = 'A' * (100+q), 'A' * (100+s), ('100', bounds)
    assert not boundary.terminal_proof(*args, end)
    assert boundary.terminal_proof(*args, 'C' if end == 'N' else 'N')


def test_substitutions_pair_but_trace_must_replay_actual_hit():
    protein = 'A' * 100
    subject = 'A' * 97 + 'VAA'
    bounds = 0, 100, 100, 0, 100, 100
    proof = boundary.terminal_proof(protein, subject, ('97AV2', bounds), 'C')
    assert proof['donor_residues'] == 'AAAVAA'
    for trace in ('100', '97VA2', '97AV3', '97AV', '97AV2-', '97--3', '97AV2!', ''):
        assert boundary.terminal_proof(protein, subject, (trace, bounds), 'C') is None
    assert not boundary.terminal_proof(protein, subject, ('97AV2', None), 'C')
    assert not boundary.terminal_proof(protein, subject[:-1], ('97AV2', bounds), 'C')
    assert not boundary.terminal_proof(protein, None, ('100', bounds), 'C')
    assert not boundary.terminal_proof('X' * 100, 'X' * 100, ('100', bounds), 'N')
    assert not boundary.terminal_proof(protein, protein, ('89', (11, 100, 100, 11, 100, 100)), 'C')
    assert boundary.terminal_proof(protein, protein, ('90', (10, 100, 100, 10, 100, 100)), 'C')


@pytest.mark.parametrize('end', ['N', 'C'])
@pytest.mark.parametrize('length,query_offset,donor_offset,accepted', [
    (100, 5, 0, True), (100, 0, 5, True), (119, 6, 0, False), (119, 0, 6, False),
    (200, 10, 10, True), (300, 11, 0, False), (300, 0, 11, False),
])
def test_fixed_pair_replays_both_offset_ends(end, length, query_offset, donor_offset, accepted):
    count = length - max(query_offset, donor_offset)
    q, s = ((query_offset, donor_offset) if end == 'N' else
            (length - query_offset - count, length - donor_offset - count))
    bounds = q, q + count, length, s, s + count, length
    protein = 'A' * length
    pos = s if end == 'N' else s + count - 1
    donor = protein[:pos] + 'V' + protein[pos+1:]
    trace = ('AV' + str(count-1) if end == 'N' else str(count-1) + 'AV', bounds)
    assert not boundary.terminal_proof(protein, donor, trace, end)
    proof = boundary.terminal_proof(protein, donor, trace, end, allow_offset=True)
    assert bool(proof) == accepted
    if accepted:
        assert (proof['query_offset'], proof['donor_offset']) == (query_offset, donor_offset)
        assert proof['paired_residues'] == count and proof['bounds'] == list(bounds)
        assert proof['identity'] == (count-1)/count
        assert proof['query_residues'] == 'AAAAAA'
        assert proof['donor_residues'] == ('VAAAAA' if end == 'N' else 'AAAAAV')
    assert not boundary.terminal_proof(protein, donor, (str(count), bounds), end, allow_offset=True)


@pytest.mark.parametrize('end,trace', [('N', '5A--A94'), ('C', '94A--A5')])
def test_fixed_pair_needs_paired_residues_at_the_observed_edge(end, trace):
    bounds = 0, 100, 100, 0, 100, 100
    assert not boundary.terminal_proof('A'*100, 'A'*100, (trace, bounds), end, allow_offset=True)


def test_fixed_products_and_source_windows_are_actual_complete_native_products():
    x = {'native_gene_id': 'x', 'native_transcript_id': 'x.1', 'sequence': 'ATGAAATAA'}
    y = {'native_gene_id': 'y', 'native_transcript_id': 'y.1', 'sequence': 'ATGCCCTAG'}
    candidate = {'owner': 'g', 'paths': (x, y), 'genetic_code': 1, 'proteins': ('MK', 'MP'),
                 'source_protein': 'MKMP', 'source_windows': ({0, 1}, {2, 3})}
    assert boundary.complete_products(candidate) and boundary.ordered_windows(candidate)
    for change in ({'sequence': 'ATG'}, {'sequence': 'ATGAAAAAA'}, {'sequence': 'ATGTAGTAA'},
                   {'sequence': 'ATGCCCTAA'}, {'sequence': 'TTGAAATAA'}, {'projection_queries': {}},
                   {'native_gene_id': 'y'}, {'problems': ['short_coding_intron']}):
        assert not boundary.complete_products(dict(candidate, paths=(x | change, y)))
    for windows in [([], [1]), ([1], [1, 2]), ([2], [1]), ([-1], [1]), ([0], [4])]:
        assert not boundary.ordered_windows(dict(candidate, source_windows=windows))


def test_fixed_pair_requires_resolved_genes_even_without_coordinates():
    mapped = {('d', 'x'): 'gene1', ('d', 'y'): 'gene2'}
    assert boundary.donor_genes('d', 'xy', {}, mapped) == ['gene1', 'gene2']
    assert not boundary.donor_genes('d', 'xy', {}, None)
    assert not boundary.donor_genes('d', 'xx', {}, mapped)
    assert not boundary.donor_genes('d', 'xy', {'x': ('other', 'chr', '+', 0, 1)}, mapped)
    for other in ('gene1', None, '.'):
        assert not boundary.donor_genes('d', 'xy', {}, {**mapped, ('d', 'y'): other})


@pytest.mark.parametrize('second,valid', [
    (('x', 'd', '+', 400, 700), False), (('y', 'c', '-', 299, 599), False),
    (('y', 'c', '-', 300, 600), True), (('y', 'd', '-', 0, 300), True),
    (('y', '.', '+', 0, 300), False), (('y', 'c', '.', 500, 800), False),
    (('y', 'c', '+', 600, 600), False),
])
def test_loci_can_move_but_cannot_overlap_or_alias(second, valid):
    positions = dict(x=('x', 'c', '+', 0, 300), y=second)
    assert boundary.distinct_loci('d', ['x', 'y'], positions, None) == valid
    assert not boundary.distinct_loci('d', ['x', 'y'], positions, {})
    assert not boundary.distinct_loci('d', ['x', 'y'], positions, {('d', 'x'): 'A', ('d', 'y'): 'A'})
    assert not boundary.distinct_loci('d', ['x', 'z'], positions, None)


def test_requested_subjects_are_loaded_once_and_duplicates_fail_closed(tmp_path):
    mapping = tmp_path / 'ids.tsv'
    mapping.write_text('jcvi_id\tlocus_id\tstatus\nx\tg\tselected\ny\th\tselected\ny\ti\tselected\n')
    calls = []

    def proteins(donor):
        calls.append(donor)
        return [('x', 'M'), ('x', 'A'), ('y', 'V'), ('z', 'K')]

    subjects, mapped = boundary.donor_records({'d': {'x', 'y'}}, proteins, {'d': mapping})
    assert subjects == {('d', 'x'): None, ('d', 'y'): 'V'}
    assert mapped == {('d', 'x'): 'g', ('d', 'y'): None}
    assert calls == ['d']


@pytest.mark.parametrize('case,reason', [
    ('unique', None), ('weak_rival', None), ('short_rival', 'ambiguous_reverse_target'),
    ('winner_elsewhere', 'different_reverse_target'), ('wrong_window', 'insufficient_reverse_homology'),
    ('short', 'insufficient_reverse_homology'), ('identity', 'insufficient_reverse_homology'),
    ('missing', 'missing_reverse_hit'), ('no_catalog', 'missing_reverse_hit'),
    ('one_locus', 'missing_reverse_hit'), ('missing_protein', 'missing_reverse_hit'),
])
def test_reverse_search_ranks_other_loci_before_filtering(tmp_path, case, reason):
    model = dict(source_gene_id='g', protein='A' * 100 + 'V' * 100, quality={'valid_orf': True}, origin='original')
    rival = dict(model, source_gene_id='h', protein='A' * 100)
    if case == 'missing_protein':
        rival.update(protein='', quality={'usable': True})
    loci = [dict(gene_id='target_g', candidates=[model, dict(model, origin='predicted')]),
            dict(gene_id='target_h', candidates=[rival])]
    if case in ('one_locus', 'no_catalog'):
        loci = loci[:1] if case == 'one_locus' else []
    calls = []

    def run(command, directory, label, output=None):
        calls.append(command[1])
        if command[1] == 'makedb':
            assert (directory / 'targets.fa').read_text().count('>t') == 3
            return
        assert command[command.index('--max-target-seqs')+1] == '0'
        assert (directory / 'donors.fa').read_text().count('>d') == 2
        identity = 49 if case == 'identity' else 50
        end = 89 if case == 'short' else 90
        interval = '101 200' if case == 'wrong_window' else '1 100'
        rows = [f'd0 t0 100 {identity} 1 {end} {interval}', 'd0 t1 99 100 1 100 1 100', 'd1 t0 100 100 1 100 101 200']
        if case in ('short_rival', 'weak_rival', 'winner_elsewhere'):
            score = {'short_rival': 95, 'weak_rival': 94.99, 'winner_elsewhere': 101}[case]
            rows.insert(0, f'd0 t2 {score} 99 1 20 1 20')
        output.write_text('' if case == 'missing' else '\n'.join(rows) + '\n')

    queries = {('d', 'x'): 'A' * 100, ('d', 'y'): 'V' * 100}
    result = boundary.reverse_search(queries, iter(loci), tmp_path, 'diamond', 1, run)
    policy = dict(minimum_coverage=.90, minimum_identity=.50)
    assert boundary.reciprocal_exclusion(result.get(('d', 'x')), 'g', range(100), policy) == reason
    assert calls == ([] if case in ('one_locus', 'no_catalog', 'missing_protein') else ['makedb', 'blastp'])
    if result:
        assert boundary.reciprocal_exclusion(result['d', 'y'], 'g', range(100, 200), policy) is None
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize('mode,inside,groups,minimum,evidence,reason', [
    ('anchored', True, ['a', 'b'], 2, True, 'supported_split'),
    ('boundary', True, ['a', 'b'], 2, True, 'supported_split'),
    ('anchored', False, ['a', 'b', 'c'], 2, False, 'missing_inside_boundary_pair'),
    ('boundary', False, ['a', 'b', 'c'], 2, False, 'supported_split'),
    ('boundary', False, ['a', 'b', 'c'], 2, True, 'missing_inside_boundary_pair'),
    ('boundary', False, ['ab', 'c'], 2, False, 'insufficient_boundary_groups'),
    ('anchored', True, ['ab'], 2, True, 'insufficient_boundary_groups'),
    ('boundary', True, ['a', 'b'], 3, True, 'insufficient_boundary_species'),
    ('boundary', False, ['a', 'a', 'b'], 2, False, 'unresolved_sister_groups'),
    ('anchored', True, ['a', 'b'], 2, True, 'unresolved_sister_groups'),
])
def test_species_and_tree_groups_are_independent(mode, inside, groups, minimum, evidence, reason):
    votes = {d: {'relative_locus': 'inside' if d == 'a' and inside else 'absent'} for d in ''.join(groups)}
    if reason == 'unresolved_sister_groups' and inside:
        votes['unplaced'] = {'relative_locus': 'absent'}
    decision = boundary.route_decision(mode, votes, list(map(list, groups)), minimum, evidence)
    assert decision['reason'] == reason
    if reason == 'supported_split':
        assert decision['route'] == (boundary.ANCHORED if inside else boundary.BOUNDARY)


def test_fixed_only_copy_tie_requires_support_after_losing_any_group():
    votes = dict.fromkeys('abcdefgh')
    groups = ['abcd', 'ef', 'g', 'h']
    audit = {'checked_pairs': {**votes, 'x': None}, 'minimum_species': 4, 'minimum_groups': 2,
             'excluded_donors': {'x': 'ambiguous_protein_hit'}}
    check = boundary.fixed_donor_exclusion
    assert check(audit, votes, groups) == 'conflicting_panel_evidence'
    audit['forward_copy_ties'] = {'x': [['q', 'r'], ['s']]}
    assert check(audit, votes, groups) is None
    assert check(audit, votes, ['abcde', 'f', 'gh']) == 'insufficient_independent_reciprocal_pairs'
    assert check(audit, votes, ['abcd', 'efgh']) == 'insufficient_independent_reciprocal_pairs'
    audit['excluded_donors']['h'] = 'ambiguous_reverse_target'
    votes.pop('h')
    assert check(audit, votes, ['abc', 'de', 'fg']) == 'conflicting_panel_evidence'
    assert 'ambiguous_protein_hit' not in boundary.ABSTENTIONS


def test_tied_copy_cannot_hide_alias_of_mate_or_duplicate_subject():
    copies = [['x', 'copy'], ['y']]
    loci = {('d', 'x'): 'a', ('d', 'copy'): 'b', ('d', 'y'): 'c'}
    sequences = dict.fromkeys(loci, 'M')
    assert boundary.distinct_copy_sets('d', copies, {}, loci, sequences)
    for owner in ('a', 'c', None):
        assert not boundary.distinct_copy_sets('d', copies, {}, {**loci, ('d', 'copy'): owner}, sequences)
    sequences['d', 'copy'] = None
    assert not boundary.distinct_copy_sets('d', copies, {}, loci, sequences)


def test_reciprocal_evidence_cannot_rescue_a_rejected_forward_pair():
    candidate = dict(owner='g', source_windows=(set(range(100)), set(range(100, 200))))
    pairs = {d: dict(relative_locus='inside' if d == 'a' else 'absent',
                     first=dict(query='x'), second=dict(query='y')) for d in 'abcd'}
    audit = dict(checked_pairs=pairs, excluded_donors={'d': 'rival_matching_locus'})
    reverse = {(d, q): dict(bitscore=120, other_locus_bitscore=None, identity=.58, donor_coverage=.98,
                            source_gene_id='g', target_interval=interval)
               for d in pairs for q, interval in [('x', [0, 100]), ('y', [100, 200])]}
    del reverse['b', 'y']
    reverse['c', 'x']['source_gene_id'] = 'other'
    votes = boundary.reciprocal_votes(candidate, audit, reverse, dict(minimum_coverage=.90, minimum_identity=.50))
    assert list(votes) == ['a'] and votes['a']['pair_role'] == 'anchor'
    assert pairs['b']['second']['reverse_exclusion'] == 'missing_reverse_hit'
    assert pairs['c']['second']['reverse_hit']['source_gene_id'] == 'g'
    assert audit['excluded_donors'] == {'b': 'missing_reverse_hit', 'c': 'different_reverse_target',
                                        'd': 'rival_matching_locus'}
    assert 'reverse_hit' not in pairs['d']['first']


@pytest.mark.parametrize('donor,part', [('near', 'first'), ('near', 'second'), ('far', 'first'), ('far', 'second')])
@pytest.mark.parametrize('case,reason', [
    ('exact', None), ('identity', 'insufficient_short_pair_homology'),
    ('reverse_identity', 'insufficient_short_pair_homology'), ('substitution', 'nonidentical_split_terminus'),
    ('short_return', 'insufficient_reverse_homology'), ('window', 'insufficient_reverse_window'),
    ('overlap', 'incompatible_reverse_pair'), ('offset', 'incompatible_reverse_pair'),
    ('different_locus', 'incompatible_reverse_pair'), ('rival', 'ambiguous_reverse_target'),
    ('missing', 'missing_reverse_hit'), ('stricter_profile', 'insufficient_reverse_homology'),
])
def test_short_pair_needs_both_termini_and_ordered_returns(donor, part, case, reason):
    candidate = {'owner': 'g', 'source_protein': 'A' * 100 + 'V' * 100,
                 'source_windows': (range(100), range(100, 200))}
    policy = {'minimum_identity': .71 if case == 'stricter_profile' else .50, 'minimum_coverage': .90}
    pairs, reverse = {}, {}
    for d in ('near', 'far'):
        pair = pairs[d] = {'relative_locus': 'inside' if d == 'near' else 'absent',
                           'consecutive': True, 'gap_bases': 10_000 if d == 'near' else 120_000}
        for name, end, aa, start in [('first', 'C', 'A', 0), ('second', 'N', 'V', 100)]:
            proof = boundary.terminal_proof(aa * 100, aa * 100, ('100', (0, 100, 100, 0, 100, 100)), end)
            pair[name] = {'query': name, 'identity': .70, 'coverage': 1., 'paired_coverage': 1., 'terminal_alignment': proof}
            reverse[d, name] = {'source_gene_id': 'g', 'target_locus': 'target_g', 'bitscore': 100,
                                'other_locus_bitscore': None, 'identity': .70, 'donor_coverage': .90,
                                'target_interval': [start, start+100]}
    forward, hit = pairs[donor][part], reverse[donor, part]
    if case == 'identity':
        forward['identity'] = .699
    elif case == 'reverse_identity':
        hit['identity'] = .699
    elif case == 'substitution':
        q, s, trace, end = (('A'*100, 'A'*99+'K', '99AK', 'C') if part == 'first'
                            else ('V'*100, 'K'+'V'*99, 'VK99', 'N'))
        forward['terminal_alignment'] = boundary.terminal_proof(q, s, (trace, (0, 100, 100, 0, 100, 100)), end)
    elif case == 'short_return':
        hit['donor_coverage'] = .899
    elif case == 'window':
        hit['target_interval'] = [11, 100] if part == 'first' else [100, 189]
    elif case == 'overlap':
        hit['target_interval'] = [0, 101] if part == 'first' else [99, 200]
    elif case == 'offset':
        hit['target_interval'] = [0, 99] if part == 'first' else [101, 200]
    elif case == 'different_locus':
        hit['target_locus'] = 'other'
    elif case == 'rival':
        hit['other_locus_bitscore'] = 95
    elif case == 'missing':
        del reverse[donor, part]
    audit = {'checked_pairs': pairs, 'excluded_donors': {}}
    votes = boundary.reciprocal_votes(candidate, audit, reverse, policy, short_pair=True)
    assert audit['excluded_donors'].get(donor) == reason
    record = {'reason': 'insufficient_collinear_donor_species', 'minimum_species': 2,
              'fallback': {'reason': 'missing_flanked_pair', 'anchor_species': ['near']},
              'protein_evidence': {'reason': 'concordant_split', 'conflicts': []}}
    decision = boundary.short_pair_decision(record, audit, votes, [[d] for d in votes])
    assert (decision['reason'] == 'supported_split') == (reason is None)
    assert decision['route'] == boundary.SHORT_PAIR


def test_unusable_reverse_query_or_invalid_alignment_cannot_establish_a_vote(tmp_path):
    model = dict(origin='original', quality=dict(valid_orf=True), source_gene_id='owner', protein='M' * 100)
    loci = [dict(gene_id=g, candidates=[model]) for g in ('locus', 'other')]
    queries = {('d', 'q'): 'M' * 100}
    for invalid in ('d0 t0 nan 50 1 100 1 100', 'd0 t0 120 50 1 101 1 100', 'd0 t-1 120 50 1 100 1 100'):
        def bad_result(command, directory, label, output=None, row=invalid):
            if output:
                output.write_text(row + '\n')

        with pytest.raises(ValueError, match='Invalid reverse protein'):
            boundary.reverse_search(queries, loci, tmp_path, 'diamond', 1, bad_result)
    assert not boundary.reverse_search(queries, loci, tmp_path, None, 1, None)
    assert not boundary.reverse_search({}, loci, tmp_path, 'diamond', 1, None)
    with pytest.raises(ValueError, match='disabled'):
        boundary.route_decision('default', {}, [], 2, False)
