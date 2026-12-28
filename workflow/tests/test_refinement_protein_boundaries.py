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
