"""Offline combined-policy tests with synthetic searches and real parsers/caches."""
import json
import sqlite3
import sys
from collections import Counter
from contextlib import closing
from importlib import import_module
from pathlib import Path

import pytest
from Bio.SeqIO.FastaIO import SimpleFastaParser

from workflow.support import protein_evidence as pe

HEADER = '! OMAmer\nqseqid\thogid\toverlap\tqseqlen\thog_median_len\n'
HEADER_21 = ('!OMAmer version: 2.1.0\n!metadata\n'
             'qseqid\thogid\thoglevel\tfamily_p\tfamily_count\tfamily_normcount\tsubfamily_score\t'
             'subfamily_count\tqseqlen\tsubfamily_medianseqlen\tqseq_overlap\n')


def oma_row(query, length):
    return f'{query}\tHOG:E0000123.1a.2b\tPlants\t1e-20\t25\t0.7\t0.6\t20\t{length+1}\t100\t0.8\n'


def unassigned(query, length='N/A'):
    return f'{query}\tN/A\tN/A\tN/A\tN/A\tN/A\tN/A\tN/A\t{length}\tN/A\tN/A\n'


def test_omamer_21_tabular_output_and_complete_query_set(tmp_path):
    path = tmp_path / 'hits'
    path.write_text(HEADER_21 + oma_row('q', 79) + unassigned('r') + unassigned('s', 7) + '!metadata\n')
    queries = dict(q='M' * 79, r='K' * 100, s='P' * 6)
    results = pe.read_omamer(path, queries)
    assert results['q']['reason'] == 'short' and results['q']['length_ratio'] == .79
    assert results['r'] == dict(qseqlen=None, hog=None, root=None, intact=False, reason='no_hog')
    assert results['s'] == dict(results['r'], qseqlen=7)
    with pytest.raises(ValueError, match='Incomplete'):
        pe.read_omamer(path, {**queries, 'missing': 'K' * 6})


@pytest.mark.parametrize('extra', ['qseqid', 'hogid', 'qseqlen', 'qseq_overlap', 'subfamily_medianseqlen',
                                   'overlap', 'hog_median_len', 'hog_median_seq_len', 'hog_median_length'])
def test_omamer_rejects_duplicate_and_ambiguous_headers(tmp_path, extra):
    path = tmp_path / 'hits'
    path.write_text(HEADER_21.rstrip() + '\t' + extra + '\n')
    with pytest.raises(ValueError, match='header'):
        pe.read_omamer(path, {})


@pytest.mark.parametrize('length,reported,overlap,expected', [
    (80, 81, .8, 'intact'), (125, 126, 1, 'intact'), (79, 80, 1, 'short'), (126, 126, 1, 'long'),
    (100, 101, .7999, 'low_overlap'),
])
def test_omamer_uses_fasta_length_and_root(tmp_path, length, reported, overlap, expected):
    path = tmp_path / 'hits'
    path.write_text(HEADER + f'q\tHOG:E0000123.1a.2b\t{overlap}\t{reported}\t100\n')
    value = pe.read_omamer(path, {'q': 'M' * length})['q']
    assert value['root'] == 'HOG:E0000123'
    assert value['reason'] == expected and value['intact'] == (expected == 'intact')
    assert value['length_ratio'] == length / 100


@pytest.mark.parametrize('row', [
    '', 'q\tHOG:1\t1\t103\t100', 'p\tHOG:1\t1\t100\t100', 'q\tHOG:1\tNaN\t100\t100',
    'q\tHOG:1\t1\t100\t0', 'q\tinvalid\t1\t100\t5', 'q\tna\tna\t100',
    'q\tna\tna\t100\tna\nq\tHOG:2\t1\t100\t100',
])
def test_truncated_or_invalid_search_aborts(tmp_path, row):
    path = tmp_path / 'out'
    path.write_text(HEADER + row)
    with pytest.raises(ValueError):
        pe.read_omamer(path, {'q': 'M' * 100})


def hit(group, accession, **updates):
    return dict(dict(annotation_group=group, accession=accession, te_annotation_basis=[], bits=200,
                     identity_pct=50, evalue=1e-30, alignment_length=100, paired_residues=100,
                     query_coverage=1., target_coverage=1.), **updates)


@pytest.mark.parametrize('override', [dict(evalue=1e-6), dict(identity_pct=34), dict(paired_residues=49),
                                      dict(query_coverage=.79), dict(target_coverage=.79)])
def test_weak_or_partial_te_cannot_remove_a_model(override):
    assert pe.swiss_support([hit('te_related', 'T', **override)])['strong'] is None


def evidence(family=None, accession=None):
    return dict(omamer=dict(root=family, intact=bool(family)),
                swissprot=pe.swiss_support([hit('other', accession)] if accession else []))


@pytest.mark.parametrize('fusion,first,second,reason', [
    (evidence(), evidence('A', 'X'), evidence('B', 'Y'), 'concordant_split'),
    (evidence('C'), evidence('A', 'X'), evidence('B', 'Y'), 'intact_fusion_support'),
    (evidence(None, 'F'), evidence('A', 'X'), evidence('B', 'Y'), 'intact_fusion_support'),
    (evidence(), evidence('A', 'X'), evidence('A', 'Y'), 'shared_root_hog'),
    (evidence(), evidence('A', 'X'), evidence('B', 'X'), 'shared_swissprot_accession'),
    (evidence(), evidence('A'), evidence('B'), 'missing_separate_swissprot_support'),
    (evidence(), evidence(None, 'X'), evidence('B', 'Y'), 'missing_distinct_intact_hogs'),
    (evidence(), evidence(), evidence(), 'missing_distinct_intact_hogs'),
])
def test_competing_architectures(fusion, first, second, reason):
    result = pe.architecture(fusion, [first, second])
    assert result['reason'] == reason
    if reason == 'intact_fusion_support':
        assert 'support_for_both_architectures' in result['conflicts']


@pytest.mark.parametrize('case', ['supported', 'one_branch', 'missing_reverse', 'off_locus', 'rival', 'ambiguous',
                                   'fusion', 'off_locus_fusion', 'higher_minimum', 'reused_group', 'hog_only'])
def test_concordance_only_relaxes_absence_of_flanks(case):
    votes = {d: {'relative_locus': 'absent'} for d in 'ab'}
    record = dict(reason='insufficient_collinear_donor_species', minimum_species=2,
                  fallback=dict(reason='missing_short_consecutive_pair'), protein_evidence=dict(reason='concordant_split'))
    audit = dict(checked_pairs=votes, excluded_donors={'c': 'missing_paired_protein_hit'})
    groups = [['a'], ['b']]
    if case in ('missing_reverse', 'off_locus', 'rival'):
        audit['excluded_donors']['c'] = case
    if case == 'one_branch':
        groups = [['a', 'b']]
    if case == 'reused_group':
        groups.append(['b'])
    if case == 'ambiguous':
        votes['b']['relative_locus'] = 'ambiguous'
    if case == 'higher_minimum':
        record['minimum_species'] = 3
    if case == 'fusion':
        record['fusion_annotation_support'] = [{'donor': 'c'}]
    if case == 'off_locus_fusion':
        record['off_locus_fusion_donors'] = ['c']
    if case == 'hog_only':
        record['protein_evidence']['reason'] = 'missing_separate_swissprot_support'
    decision = pe.boundary_decision(record, audit, votes, groups)
    assert (decision['reason'] == 'supported_split') == (case == 'supported')


@pytest.mark.parametrize('exclusion,allowed', [
    ('unverified_first_terminus', True), ('unverified_second_terminus', True),
    ('insufficient_full_length_homology', True), ('ambiguous_flanks', True),
    ('ambiguous_protein_hit', False), ('rival_matching_locus', False), ('off_locus_pair', False),
    ('conflicting_projection_query', False), ('unresolved_source_anchor', False),
    ('missing_reverse_hit', False), ('insufficient_reverse_homology', False),
    ('ambiguous_reverse_target', False), ('unknown', False),
])
def test_extra_nonvoter_cannot_add_a_vote_or_conceal_a_conflict(exclusion, allowed):
    votes = {d: dict(relative_locus='absent') for d in 'ab'}
    record = dict(reason='insufficient_collinear_donor_species', minimum_species=2,
                  fallback=dict(reason='missing_short_consecutive_pair'), protein_evidence=dict(reason='concordant_split'))
    audit = dict(checked_pairs={**votes, 'c': dict(relative_locus='ambiguous')}, excluded_donors={'c': exclusion})
    groups = [['a'], ['b']]
    decision = pe.boundary_decision(record, audit, votes, groups)
    assert (decision['reason'] == 'supported_split') == allowed
    assert pe.boundary_decision(record, audit, audit['checked_pairs'], [*groups, ['c']])['reason'] != 'supported_split'
    record['minimum_species'] = 3
    assert pe.boundary_decision(record, audit, votes, groups)['reason'] != 'supported_split'


CDS = ['ATG' + codon * 99 + 'TAA' for codon in ('AAA', 'TTT', 'CCC', 'GAG')]
PROTEINS = [pe.swiss.protein(seq, 1) for seq in CDS]


@pytest.fixture
def databases(tmp_path, monkeypatch):
    prefix = tmp_path / 'sp'
    metadata = tmp_path / 'meta.tsv'
    db = tmp_path / 'oma.h5'
    for path in (tmp_path / 'sp.mmseqs', tmp_path / 'sp.mmseqs.dbtype', db, tmp_path / 'mmseqs', tmp_path / 'omamer'):
        path.write_text('test')
    targets = [('T', 'Transposase', 0), ('P', 'ATPase', 1), ('U', 'Transposase', 2), ('V', 'Kinase', 2)]
    (tmp_path / 'sp.pep').write_text(''.join(f'>{a} {name}\n{PROTEINS[i]}\n' for a, name, i in targets))
    metadata.write_text('accession\tkeywords\tgo_terms\n' + ''.join(f'{a}\t\t\n' for a, _, _ in targets))
    config = tmp_path / 'pins.json'
    config.write_text(json.dumps(dict(swissprot_prefix=str(prefix), swissprot_metadata=str(metadata),
                                      omamer_db=str(db), cache=str(tmp_path / 'cache'), memory_gb=2,
                                      **pe.database_pins(prefix, metadata, db, pe.FreshDigestBatch()))))
    monkeypatch.setattr(pe.shutil, 'which', lambda tool: str(tmp_path / tool))
    monkeypatch.setattr(pe.importlib.metadata, 'version', lambda _: 'test')
    monkeypatch.setattr(pe.subprocess, 'check_output', lambda *args, **kwargs: 'test')
    calls = Counter()

    def fixture_records(path):
        # Use an independent FASTA reader for the synthetic executables and reference fixture.
        with path.open() as stream:
            for title, sequence in SimpleFastaParser(stream):
                yield title.split()[0], title, sequence

    monkeypatch.setattr(pe.swiss, 'fasta_records', fixture_records)

    def run(argv, *, check):
        assert check
        if argv[:2] == ['mmseqs', 'createdb']:
            calls['createdb'] += 1
        elif argv[:2] == ['mmseqs', 'search']:
            assert argv[3] == str(prefix) + '.mmseqs'
            calls['mmseqs'] += 1
        elif argv[:2] == ['mmseqs', 'convertalis']:
            path = Path(argv[5])
            rows = []
            for q, _, p in pe.swiss.fasta_records(path.parent / 'query.fa'):
                assert len(p) >= 6 and pe.sequence_key(p) == q
                calls['swiss_queries'] += 1
                rows.extend(f'{q}\t{a}\t100\t100\t1e-40\t180\t100\t100\t1\t100\t1\t100\t{p}\t{p}\n'
                            for a, _, i in targets if p == PROTEINS[i])
            path.write_text(''.join(rows))
        else:
            assert argv[:2] == ['omamer', 'search'] and argv[3] == db and argv[-2:] == ['--nthreads', '2']
            calls['omamer'] += 1
            rows = []
            for q, _, p in pe.swiss.fasta_records(argv[5]):
                assert len(p) >= 6 and pe.sequence_key(p) == q
                calls['oma_queries'] += 1
                rows.append(unassigned(q) if p == PROTEINS[3] else oma_row(q, len(p)))
            Path(argv[7]).write_text(HEADER_21 + ''.join(rows))

    monkeypatch.setattr(pe.subprocess, 'run', run)
    return config, calls


def scoped_session(config, scope):
    path = config.with_name(f'{scope}.json')
    path.write_text(json.dumps(dict(json.loads(config.read_text()), search_scope=scope)))
    return pe.ProteinEvidence(path, 2)


def test_decision_scope_static_pins_and_contract(databases, monkeypatch, capsys):
    config, calls = databases
    data = json.loads(config.read_text())
    argv = ['protein_evidence.py', 'pin']
    for key in ('swissprot_prefix', 'swissprot_metadata', 'omamer_db', 'cache', 'memory_gb'):
        argv.extend(['--' + key.replace('_', '-'), str(data[key])])
    for extra, scope in [([], 'decision'), (['--search-scope', 'full'], 'full')]:
        monkeypatch.setattr(sys, 'argv', argv + extra)
        pe.main()
        assert json.loads(capsys.readouterr().out) == dict(data, search_scope=scope)
    monkeypatch.setattr(sys, 'argv', argv + ['--search-scope', 'both'])
    with pytest.raises(SystemExit) as exc:
        pe.main()
    assert exc.value.code == 2 and '--search-scope' in capsys.readouterr().err
    legacy = pe.ProteinEvidence(config, 2)
    assert legacy.contract == scoped_session(config, 'full').contract
    assert legacy.contract['search_scope'] == 'full'
    assert scoped_session(config, 'decision').contract == dict(legacy.contract, search_scope='decision')
    for invalid in (None, '', 'both', 'Decision', False, [], {}):
        config.write_text(json.dumps(dict(data, search_scope=invalid)))
        with pytest.raises(ValueError, match='search_scope'):
            pe.ProteinEvidence(config)
    config.write_text(json.dumps(dict(data, scope='decision')))
    with pytest.raises(ValueError, match='configuration'):
        pe.ProteinEvidence(config)
    assert not calls


def test_decision_scope_static_rescue_paths(databases, monkeypatch):
    config, calls = databases
    batches = []

    def swiss_search(queries, *args, bind_queries):
        assert bind_queries
        batches.append(set(queries.values()))
        return {q: [hit('te_related', 'T')] if p == PROTEINS[0] else [] for q, p in queries.items()}, {}, len(queries)

    monkeypatch.setattr(pe.swiss, 'search', swiss_search)
    paths = [dict(model_id='main', sequence=CDS[3], alternative_coding_paths=[
        dict(model_id='alt', sequence=CDS[0]), dict(model_id='short', sequence='ATGAAATAA')]),
        dict(model_id='duplicate', sequence=CDS[0])]
    decision = scoped_session(config, 'decision')
    rows = decision.rescue_decisions(paths, 1)
    assert [r['withhold'] for r in rows] == [False, True, False, True]
    assert rows[1]['reason'] == pe.TE_REASON
    assert rows[2]['reason'] == rows[2]['evidence']['omamer']['reason'] == 'too_short'
    assert rows[0]['evidence']['swissprot']['group'] == 'no_informative_hit'
    assert rows[0]['evidence']['omamer']['reason'] == rows[1]['evidence']['omamer']['reason'] == 'not_searched'
    context, = decision.rescue_decisions([dict(model_id='dual', sequence='ATGAAATGA')], 27)
    assert context['reason'] == 'context_dependent_code' and context['evidence'] is None
    assert not calls and not (decision.cache / 'omamer').exists()
    assert decision.counts == dict(batch_unique=3, swissprot_searched=2, omamer_searched=0)
    full = scoped_session(config, 'full')
    audited = full.rescue_decisions(paths, 1)
    assert batches == [{PROTEINS[0], PROTEINS[3]}] * 2
    assert calls['oma_queries'] == full.counts['omamer_searched'] == 2
    assert audited[0]['evidence']['omamer']['reason'] == 'no_hog'
    assert audited[1]['evidence']['omamer']['intact']
    for i, row in enumerate(rows):
        assert row == {**audited[i], 'evidence': dict(audited[i]['evidence'], omamer=row['evidence']['omamer'])}


def test_rescue_scope_transitions_share_verified_hits(databases):
    config, calls = databases
    paths = [dict(model_id='primary', sequence=CDS[3], alternative_coding_paths=[dict(model_id='te', sequence=CDS[0])])]
    decision = scoped_session(config, 'decision')
    original = decision.rescue_decisions(paths, 1)
    assert [row['withhold'] for row in original] == [False, True]
    assert calls['swiss_queries'] == 2 and not calls['omamer']
    full = scoped_session(config, 'full')
    audited = full.rescue_decisions(paths, 1)
    assert full.counts == dict(batch_unique=2, swissprot_searched=0, omamer_searched=2)
    assert decision.rescue_decisions(paths, 1) == original
    assert pe.ProteinEvidence(config, 2).rescue_decisions(paths, 1) == audited
    assert calls['swiss_queries'] == calls['oma_queries'] == 2


def test_decision_scope_static_architecture_batch_and_cache(databases):
    config, calls = databases
    # No positive Swiss-Prot rows are needed to exercise both real SQLite caches.
    fusion = PROTEINS[3]
    a, b, c, d, e = ('M' + aa * 99 for aa in 'ANQRS')
    alternatives = {'native': (fusion, [a, b]), 'same': (fusion, [a + '*', b]),
                    'projected': (fusion, [a + '*', c]), 'audit_merge': (d, [c, e]),
                    'short': (None, ['MK', e])}
    audit_only = alternatives.keys() - {'native'}
    decision = scoped_session(config, 'decision')
    rows = pe.assess_architectures(decision, alternatives, audit_only=audit_only)
    assert decision.counts == dict(batch_unique=3, swissprot_searched=3, omamer_searched=3)
    assert calls['swiss_queries'] == calls['oma_queries'] == 3
    assert rows['same'] == rows['native']
    assert rows['projected']['fusion'] == rows['native']['fusion']
    assert rows['projected']['products'][0] == rows['native']['products'][0]
    assert rows['projected']['reason'] == rows['audit_merge']['reason'] == 'not_searched'
    missing = rows['projected']['products'][1]
    assert missing['protein_sha256'] == pe.sequence_key(c)
    assert missing['swissprot']['group'] == 'not_assessed'
    assert missing['swissprot']['no_support_reason'] == missing['omamer']['reason'] == 'not_searched'
    assert rows['short']['fusion'] is None and rows['short']['products'][0]['omamer']['reason'] == 'too_short'
    assert pe.architecture(missing, [evidence('A', 'X'), evidence('B', 'Y')])['reason'] == 'not_searched'

    full = scoped_session(config, 'full')
    audited = pe.assess_architectures(full, alternatives, audit_only=audit_only)
    assert full.counts == dict(batch_unique=7, swissprot_searched=3, omamer_searched=3)
    assert audited['native'] == rows['native'] and audited['projected']['products'][1]['omamer']['intact']
    assert pe.assess_architectures(decision, alternatives, audit_only=audit_only) == rows
    assert pe.assess_architectures(full, alternatives) == audited
    assert calls == dict(createdb=2, mmseqs=2, omamer=2, swiss_queries=6, oma_queries=6)
    cold_config = config.with_name('cold.json')
    cold_config.write_text(json.dumps(dict(json.loads(config.read_text()), cache=str(config.parent / 'cold'))))
    cold = pe.ProteinEvidence(cold_config, 2)
    assert pe.assess_architectures(cold, alternatives) == audited
    assert cold.counts == dict(batch_unique=7, swissprot_searched=6, omamer_searched=6)
    skipped = pe.assess_architectures(decision, {'merge': alternatives['audit_merge']}, audit_only=['merge'])
    assert skipped['merge'] == rows['audit_merge']
    assert decision.counts == dict(batch_unique=6, swissprot_searched=3, omamer_searched=3)
    with pytest.raises(ValueError, match='Invalid evidence protein'):
        pe.assess_architectures(decision, {'bad': ('M*K', [a, b])}, audit_only=['bad'])
    decision.db.write_text('changed')
    with pytest.raises(OSError):
        pe.assess_architectures(decision, alternatives, audit_only=alternatives)
    with pytest.raises(OSError):
        decision.rescue_decisions([dict(model_id='main', sequence=CDS[3])], 1)


def test_short_translations_are_unassessed_and_the_cds_gate_is_independent(databases):
    from workflow.support import short_cds_policy

    config, calls = databases
    session = pe.ProteinEvidence(config, 2)
    paths = [dict(model_id=str(n), sequence='ATG' + 'AAA' * (n-1) + 'TAA') for n in range(1, 6)]
    rows = session.rescue_decisions(paths, 1)
    assert not calls
    for path, row in zip(paths, rows, strict=True):
        item = row['evidence']
        assert not row['withhold'] and row['reason'] == item['omamer']['reason'] == 'too_short'
        assert not item['omamer']['intact'] and item['length'] == int(path['model_id'])
        assert item['swissprot']['group'] == 'not_assessed' and item['swissprot']['strong'] is None
        assert not short_cds_policy.allows({}, 'target', 'frozen_rescue', path)
        assert short_cds_policy.allows({'min_cds_nt': 0}, 'target', 'frozen_rescue', path)
    assert pe.architecture(rows[0]['evidence'], [evidence('A', 'X'), evidence('B', 'Y')])['reason'] == 'too_short'
    mixed = session.search(['M', 'MKKKK*', 'MKKKKK', 'MKKKKK*'])
    assert mixed['MKKKK*'] == rows[-1]['evidence']
    assert mixed['MKKKKK']['omamer']['qseqlen'] == 7
    assert calls == dict(mmseqs=1, createdb=1, omamer=1, swiss_queries=1, oma_queries=1)


def test_optional_single_terminal_stop_shares_both_caches(databases):
    config, calls = databases
    session = pe.ProteinEvidence(config, 2)
    protein = PROTEINS[0]
    first = session.search([protein + '*'])[protein + '*']
    assert first['swissprot']['strong'] == 'te_only' and first['omamer']['intact']
    assert first['length'] == len(protein) and first['protein_sha256'] == pe.sequence_key(protein)
    assert session.search([protein])[protein] == first
    for invalid in ('*', 'M*K', protein + '**', protein + '*K'):
        with pytest.raises(ValueError, match='Invalid evidence protein'):
            session.search([invalid])
    assert calls['swiss_queries'] == calls['oma_queries'] == 1


def test_rescue_and_refinement_share_searches_including_negative_results(databases):
    config, calls = databases
    session = pe.ProteinEvidence(config, 2)
    paths = [dict(model_id=f'id{i}', sequence=seq) for i, seq in enumerate(CDS)]
    primary = dict(paths[0], alternative_coding_paths=paths[1:])
    result = session.rescue_decisions([primary, dict(paths[0], model_id='duplicate')], 1)
    assert [r['withhold'] for r in result] == [True, False, False, False, True]
    assert result[0]['reason'] == pe.TE_REASON and result[0]['evidence']['omamer']['intact']
    assert [r['evidence']['swissprot']['group'] for r in result[:4]] == [
        'te_only', 'other_only', 'both', 'no_informative_hit']
    assert result[3]['evidence']['omamer']['reason'] == 'no_hog'
    warm = pe.ProteinEvidence(config, 2)
    architectures = pe.assess_architectures(warm, {1: (PROTEINS[3], PROTEINS[:2]), 2: (PROTEINS[0], PROTEINS[1:])})
    assert architectures[1]['products'][0] == result[0]['evidence']
    assert 'te_support' in architectures[2]['conflicts']
    assert calls == dict(mmseqs=1, createdb=1, omamer=1, swiss_queries=4, oma_queries=4)
    assert warm.counts['omamer_searched'] == warm.counts['swissprot_searched'] == 0


def test_code_specific_translation_and_unassessed_code(monkeypatch):
    session = object.__new__(pe.ProteinEvidence)
    queried = []

    def search(proteins):
        queried.extend(proteins)
        return {p: evidence() for p in proteins if p}

    monkeypatch.setattr(session, 'search', search)
    path = dict(model_id='id', sequence='ATGTGATAA')
    assert not session.rescue_decisions([path], 4)[0]['withhold'] and queried == ['MW']
    with pytest.raises(ValueError, match='internal stop'):
        session.rescue_decisions([path], 1)
    assert session.rescue_decisions([dict(path, sequence='ATGAAATGA')], 27)[0]['reason'] == 'context_dependent_code'


def test_tampered_cache_repairs_only_bad_sequences(databases):
    config, calls = databases
    session = pe.ProteinEvidence(config, 2)
    before = session.search(PROTEINS)
    for pattern in ('omamer/*/hits.sqlite3', 'swissprot/*/queries.sqlite3'):
        path, = session.cache.glob(pattern)
        with closing(sqlite3.connect(path)) as connection, connection:
            connection.execute("UPDATE hits SET payload='[]' WHERE query=?", (pe.sequence_key(PROTEINS[0]),))
    assert pe.ProteinEvidence(config, 2).search(PROTEINS) == before
    assert calls['swiss_queries'] == calls['oma_queries'] == 5
    (session.db.parent / 'omamer').write_text('changed tool')
    new = pe.ProteinEvidence(config, 2)
    assert new.contract != session.contract and new.search(PROTEINS) == before
    assert calls['swiss_queries'] == 5 and calls['oma_queries'] == 9


@pytest.mark.parametrize('name', ['sp.pep', 'sp.mmseqs', 'sp.mmseqs.dbtype', 'sp.mmseqs.new', 'meta.tsv', 'oma.h5'])
def test_db_changes_and_mixed_species_pins_fail_closed(databases, name):
    config, calls = databases
    session = pe.ProteinEvidence(config, 2)
    (config.parent / name).write_text('new contents')
    with pytest.raises((ValueError, OSError)):
        session.check()
    with pytest.raises(ValueError, match='SHA256'):
        pe.ProteinEvidence(config, 2)
    pins = pe.database_pins(session.prefix, session.metadata, session.db, pe.FreshDigestBatch())
    config.write_text(json.dumps({**json.loads(config.read_text()), **pins}))
    with pytest.raises(ValueError, match='different inputs'):
        pe.ProteinEvidence(config, 2)
    assert not calls


@pytest.mark.parametrize('field', ['swissprot_sha256', 'omamer_sha256'])
def test_mandatory_pins(databases, field):
    config, _ = databases
    data = json.loads(config.read_text())
    data[field] = ''
    config.write_text(json.dumps(data))
    with pytest.raises(ValueError, match='SHA256'):
        pe.ProteinEvidence(config)


def test_relabelled_negative_cache_rows_cannot_hide_te(databases):
    config, calls = databases
    session = pe.ProteinEvidence(config, 2)
    before = session.search(PROTEINS)
    for pattern, column in (('omamer/*/hits.sqlite3', 'checksum'), ('swissprot/*/queries.sqlite3', 'sha256')):
        path, = session.cache.glob(pattern)
        with closing(sqlite3.connect(path)) as connection, connection:
            connection.execute(f'UPDATE hits SET (payload,{column})=(SELECT payload,{column} FROM hits WHERE query=?) '
                               'WHERE query=?', (pe.sequence_key(PROTEINS[3]), pe.sequence_key(PROTEINS[0])))
    assert session.search(PROTEINS) == before
    assert calls['swiss_queries'] == calls['oma_queries'] == 5


def test_mixed_te_support_and_partial_te_hold_concordance():
    for te in (hit('te_related', 'T'), hit('te_related', 'T', target_coverage=.1)):
        first = evidence('A', 'X')
        first['swissprot'] = pe.swiss_support([hit('other', 'X'), te])
        result = pe.architecture(evidence(), [first, evidence('B', 'Y')])
        assert result['reason'] == 'te_support'


def test_disjoint_cache_and_checked_configuration(databases):
    config, _ = databases
    with pytest.raises(ValueError, match='separate'):
        pe.ProteinEvidence(config, 2, roots=(config.parent,))
    session = pe.ProteinEvidence(config, 2)
    config.write_text(config.read_text() + '\n')
    with pytest.raises(OSError):
        session.search(PROTEINS)


def test_warm_policy_does_not_reread_database_bytes(databases, monkeypatch):
    config, _ = databases
    module = import_module(pe.FreshDigestBatch.__module__)
    reads = Counter()
    original = module.digest

    def count(path):
        reads[Path(path).name] += 1
        return original(path)

    monkeypatch.setattr(module, 'digest', count)
    session = pe.ProteinEvidence(config, 2)
    cold = session.search(PROTEINS)
    for _ in range(3):
        assert session.search(reversed(PROTEINS)) == cold
    for name in ('sp.pep', 'sp.mmseqs', 'sp.mmseqs.dbtype', 'meta.tsv', 'oma.h5'):
        assert reads[name] == 1


def test_pinned_session_reuse_checks_identity_for_each_species(databases, monkeypatch):
    config, _ = databases
    root = config.parent / 'rescue'
    spec = pe.freeze(config, root)
    module = import_module(pe.FreshDigestBatch.__module__)
    reads = Counter()
    original = module.digest

    def count(path):
        reads[Path(path).name] += 1
        return original(path)

    monkeypatch.setattr(module, 'digest', count)
    session = None
    for _ in range(6):
        session = pe.from_plan(spec, root, 2, session)
    assert reads['oma.h5'] == reads['sp.mmseqs'] == 1
    (config.parent / 'oma.h5').write_text('replacement')
    with pytest.raises(OSError, match='File changed'):
        pe.from_plan(spec, root, 2, session)


def test_ordinary_advisory_search_remains_independent(databases):
    config, calls = databases
    session = pe.ProteinEvidence(config, 2)
    queries = {pe.sequence_key(p): p for p in PROTEINS}

    def advisory():
        return pe.swiss.search(queries, session.prefix, session.metadata, session.cache / 'swissprot',
                               pe.swiss.DEFAULTS, 'test', session.proof, 2, 2, None)

    hits, contract, misses = advisory()
    assert misses == len(queries) and 'checksum' not in contract['alignment']
    assert calls['omamer'] == 0
    enabled = session.search(PROTEINS)
    assert [pe.swiss.classify(hits[q], pe.swiss.DEFAULTS)[0] for q in queries] == [
        enabled[p]['swissprot']['group'] for p in PROTEINS]
    assert advisory() == (hits, contract, 0)
