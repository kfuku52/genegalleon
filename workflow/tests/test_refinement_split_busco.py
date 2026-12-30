"""Offline paired transcriptome proofs. No BUSCO executable or protein search."""
import gzip
import hashlib
import json

import pytest
from Bio.Seq import Seq

from workflow.support import refinement_split_busco as busco

SPECIES = 'Genus_species'
SOURCE = SPECIES + '_gene'
PRODUCTS = [SOURCE + '_pilot_1', 'arbitrary.2']
FIRST = 'ATG' + 'AAA' * 827 + 'TAA'
SECOND = 'ATG' + 'TTT' * 212 + 'TAA'
FUSED = FIRST[:-3] + 'GCT' * 7 + SECOND
HEADER = ('# BUSCO version is: 6.1.0 \n'
          '# The lineage dataset is: embryophyta_odb12 (Creation date: 2026-05-22, number of genomes: 78, '
          'number of BUSCOs: 6)\n# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\tDescription\n')


def row(marker, status, sequence, score='43.2'):
    return f'{marker}at3193\t{status}\t{sequence}\t{score}\t88\thttps://example.org/{marker}\tTest gene\n'


def pin(config, data):
    for pair in data['pairs']:
        for phase in ('before', 'after'):
            files = pair[phase]
            for kind in ('cds', 'table'):
                files[kind + '_sha256'] = hashlib.sha256((config.parent / files[kind]).read_bytes()).hexdigest()
    config.write_text(json.dumps(data))


def paired_files(tmp_path, *, species=SPECIES, owner='gene', source=SOURCE, dna=FUSED, products=(FIRST, SECOND),
                 regions=('0-2483', '2505-3146')):
    background = '>other\nATGAAATAA\n>third\nATGCCCTAA\n'
    (tmp_path / 'before.fa').write_text(f'>{source}\n{dna}\n' + background)
    (tmp_path / 'after.fa').write_text(background + ''.join(
        f'>{q}\n{s}\n' for q, s in zip(PRODUCTS, products, strict=True)))
    common = ('3at3193\tMissing\n' + row(4, 'Fragmented', 'third:0-5') +
              row(5, 'Duplicated', 'other:0-5') + row(5, 'Duplicated', 'third:0-5') +
              '6at3193\tMissing\t-\t-\t-\t-\t-\n')
    (tmp_path / 'before.tsv').write_text(HEADER + row(2, 'Complete', source + ':' + regions[1]) + common
                                        + row(1, 'Complete', source + ':' + regions[0]))
    (tmp_path / 'after.tsv').write_text(HEADER + row(1, 'Complete', PRODUCTS[0] + ':0-' + str(len(products[0])-1))
                                       + row(2, 'Complete', PRODUCTS[1] + ':0-' + str(len(products[1])-1), '44') + common)
    pair = dict(species=species, source_gene_id=owner, source_id=source, products=PRODUCTS,
                before=dict(cds='before.fa', table='before.tsv'), after=dict(cds='after.fa', table='after.tsv'))
    config = tmp_path / 'busco.json'
    pin(config, dict(schema=1, pairs=[pair]))
    return config


def assess(session, source=SOURCE, dna=FUSED, products=(FIRST, SECOND), *, windows=None):
    candidate = dict(owner='gene', paths=[dict(sequence=p) for p in products],
                     source_windows=windows or (set(range(828)), set(range(835, 1048))))
    return session.assess(SPECIES, source, dna, candidate)


def test_complete_inclusive_regions_and_exact_ordered_dna(tmp_path):
    session = busco.SplitBusco(paired_files(tmp_path))
    result = assess(session)
    assert result['reason'] == busco.SUPPORTED
    assert 'terminal_touch' not in result
    assert result['busco'] == dict(lineage='embryophyta_odb12', version='6.1.0', release='2026-05-22',
                                   genomes=78, markers=6)
    assert [r['marker'] for r in result['before']] == ['1at3193', '2at3193']
    assert result['after'][1][0]['end'] == len(SECOND)-1
    assert result['source_cds_sha256'] == hashlib.sha256(FUSED.encode()).hexdigest()
    assert result['product_cds_sha256'] == [hashlib.sha256(p.encode()).hexdigest() for p in (FIRST, SECOND)]
    assert session.assess(SPECIES + '_x', SOURCE, FUSED, dict(owner='gene')) is None
    assert session.assess(SPECIES, SOURCE, FUSED, dict(owner='other')) is None
    for windows in (({900}, {100}), ({100, 835}, {900}), ({100}, {830})):
        assert assess(session, windows=windows)['reason'] == 'ambiguous_source_marker_placement'
    for change in (dict(source=SOURCE + 'x'), dict(dna=FUSED.replace('AAA', 'AAG', 1))):
        assert assess(session, **change)['reason'] == 'source_id_or_cds_mismatch'
    for products in ((SECOND, FIRST), (FIRST, SECOND.replace('TTT', 'TTC', 1)), (FIRST + 'A', SECOND)):
        assert assess(session, products=products)['reason'] == 'ordered_product_cds_mismatch'


@pytest.mark.parametrize('case', [
    'exact', 'two_codons', 'partial_codon', 'shifted_frame', 'wrong_start', 'synonymous', 'different_stop',
    'missing_stop', 'internal_stop', 'short_product', 'discontinuous', 'wrong_protein', 'other_crossing',
    'little_first', 'little_second',
])
def test_terminal_touch_requires_exact_full_downstream_orf(tmp_path, case):
    # Minus-strand CDS and windows are already in translation order.
    first = 'ATG' + 'AAA' * 823 + 'GTGTAA'
    second = 'ATG' + 'TTT' * 222 + 'TAA'
    if case == 'wrong_start':
        second = 'GTG' + second[3:]
    if case == 'missing_stop':
        second = second[:-3] + 'AAA'
    if case == 'internal_stop':
        second = second.replace('TTT', 'TAG', 1)
    dna = first[:-6] + 'GCT' * 3 + second
    if case == 'synonymous':
        second = second.replace('TTT', 'TTC', 1)
    if case == 'different_stop':
        second = second[:-3] + 'TAG'
    if case == 'short_product':
        second = second[:-6] + 'TAA'
    regions = ({'two_codons': '0-2486', 'partial_codon': '0-2482', 'shifted_frame': '1-2483'}.get(case, '0-2483'),
               '3126-3152' if case == 'little_second' else '2505-3146')
    session = busco.SplitBusco(paired_files(tmp_path, dna=dna, products=(first, second), regions=regions))
    windows = set(range(824)), set(range(827, 1050))
    if case == 'discontinuous':
        windows[1].remove(900)
    if case == 'other_crossing':
        windows[0].add(900)
    if case == 'little_first':
        windows[0].intersection_update({0})
    proteins = [str(Seq(p).translate()).removesuffix('*') for p in (first, second)]
    if case == 'wrong_protein':
        proteins[1] = 'M' * 223
    candidate = dict(owner='gene', paths=[dict(sequence=p, strand='-') for p in (first, second)],
                     genetic_code=1, source_windows=windows, proteins=proteins,
                     source_protein=str(Seq(dna).translate()).removesuffix('*'))
    result = session.assess(SPECIES, SOURCE, dna, candidate)
    if case == 'exact':
        assert result['reason'] == busco.SUPPORTED
        assert result['terminal_touch'] == dict(marker='1at3193', source_codon=827, start='ATG')
        assert result['marker_coverage'] == [dict(marker='1at3193', matched=824, total=828),
                                             dict(marker='2at3193', matched=214, total=214)]
    elif case in ('little_first', 'little_second'):
        assert result['reason'] == 'insufficient_source_marker_coverage'
    else:
        assert result['reason'] == 'ambiguous_source_marker_placement'


@pytest.mark.parametrize('first,second,accepted', [(90, 90, True), (89, 90, False), (90, 89, False),
                                                    (1, 100, False), (100, 1, False)])
def test_both_windows_need_ninety_percent_marker_coverage(tmp_path, first, second, accepted):
    session = busco.SplitBusco(paired_files(tmp_path, regions=('0-299', '2505-2804')))
    result = assess(session, windows=(set(range(first)), set(range(835, 835+second))))
    assert result['reason'] == (busco.SUPPORTED if accepted else 'insufficient_source_marker_coverage')


@pytest.mark.parametrize('region', ['0-2', '2-6'])
def test_one_codon_is_not_a_marker_proof(tmp_path, region):
    session = busco.SplitBusco(paired_files(tmp_path, regions=(region, '2505-3146')))
    assert assess(session)['reason'] == 'insufficient_source_marker_coverage'


@pytest.mark.parametrize('old,new', [('6.1.0', '6.1.0'), ('6.1.0', '6.1.1'), ('odb12', 'odb10'),
                                     ('2026-05-22', '2026-05-21'), ('6at3193', '7at3193')])
def test_one_busco_dataset_per_policy(tmp_path, old, new):
    config = paired_files(tmp_path)
    data = json.loads(config.read_text())
    other = json.loads(config.read_text())['pairs'][0]
    other['species'] = 'Other_species'
    for phase in ('before', 'after'):
        table = tmp_path / other[phase]['table']
        other[phase]['table'] = 'other-' + table.name
        (tmp_path / other[phase]['table']).write_text(table.read_text().replace(old, new))
    data['pairs'].append(other)
    pin(config, data)
    if old == new:
        assert len(busco.SplitBusco(config).pairs) == 2
    else:
        with pytest.raises(ValueError, match='Incompatible BUSCO'):
            busco.SplitBusco(config)


@pytest.mark.parametrize('path,old,new,reason', [
    ('before.tsv', ':2505-', ':2483-', 'overlapping_source_regions'),
    ('before.tsv', 'Complete', 'Fragmented', 'source_not_two_single_copy_markers'),
    ('before.tsv', 'Complete', 'Duplicated', 'source_not_two_single_copy_markers'),
    ('before.tsv', 'third:0-5', SOURCE + ':3-5', 'source_not_two_single_copy_markers'),
    ('after.tsv', 'Complete', 'Fragmented', 'products_not_individually_single_copy'),
    ('after.tsv', 'Complete', 'Duplicated', 'products_not_individually_single_copy'),
    ('after.tsv', 'third:0-5', PRODUCTS[0] + ':3-5', 'products_not_individually_single_copy'),
    ('after.tsv', PRODUCTS[1] + ':0-641', PRODUCTS[0] + ':0-641', 'products_not_individually_single_copy'),
    ('after.tsv', '\t43.2\t', '\t43.199999999999999999\t', 'lower_product_score'),
    ('after.tsv', '\t44\t', '\t43.1\t', 'lower_product_score'),
])
def test_inconclusive_biology_is_auditable(tmp_path, path, old, new, reason):
    config = paired_files(tmp_path)
    file = tmp_path / path
    file.write_text(file.read_text().replace(old, new, 1))
    pin(config, json.loads(config.read_text()))
    assert assess(busco.SplitBusco(config))['reason'] == reason


def test_swapped_markers_do_not_follow_the_order_in_the_file(tmp_path):
    config = paired_files(tmp_path)
    after = tmp_path / 'after.tsv'
    after.write_text(after.read_text().replace('1at', 'temp').replace('2at', '1at').replace('temp', '2at'))
    pin(config, json.loads(config.read_text()))
    assert assess(busco.SplitBusco(config))['reason'] == 'marker_order_or_identity_mismatch'


@pytest.mark.parametrize('path,old,new', [
    ('before.tsv', '6.1.0', '6.0.0'), ('before.tsv', '2026-05-22', '2026-05-21'),
    ('before.tsv', 'odb12', 'odb10'), ('before.tsv', 'genomes: 78', 'genomes: 77'),
    ('before.tsv', 'BUSCOs: 6', 'BUSCOs: 7'), ('before.tsv', '6at3193', '7at3193'),
    ('before.tsv', '# Busco id', '# BUSCO was run in mode: proteins\n# Busco id'),
    ('before.tsv', '# Busco id', '# BUSCO version is: 6.1.0\n# Busco id'),
    ('before.tsv', 'Sequence', 'Gene Start'), ('before.tsv', 'Score', 'Score\tScore'),
    ('before.tsv', '2505-3146', '3146-2505'), ('before.tsv', '0-2483', '0-3147'),
    ('before.tsv', ':0-2483', ''), ('before.tsv', '0-2483', '-1-2483'),
    ('after.tsv', ':0-641', ':0-642'), ('after.tsv', 'arbitrary.2', 'arbitrary'),
    ('after.tsv', 'third:0-5', 'unknown:0-5'), ('after.tsv', 'Complete', 'complete'),
    ('after.tsv', '43.2', 'NaN'), ('after.tsv', '43.2', 'Inf'), ('after.tsv', '43.2', '-1'),
    ('after.tsv', '3at3193\tMissing', '1at3193\tMissing'), ('after.tsv', '3at3193\tMissing', ''),
    ('after.tsv', '3at3193\tMissing', '3at3193\tMissing\tother:0-5'),
    ('after.tsv', '3at3193\tMissing', row(1, 'Complete', 'other:0-5') + '3at3193\tMissing'),
    ('after.fa', 'ATGAAATAA', 'ATGAAGTAA'), ('after.fa', 'ATGAAATAA', 'ATGAAA?AA'),
    ('after.fa', '>other', '>other\nATGAAATAA\n>other'), ('after.fa', '>other', '>extra\nATG\n>other'),
    ('after.fa', '>other', '>other:0-8'), ('after.fa', '>third', '>third desc'),
])
def test_invalid_even_with_updated_pins(tmp_path, path, old, new):
    config = paired_files(tmp_path)
    file = tmp_path / path
    assert old in file.read_text()
    file.write_text(file.read_text().replace(old, new, 1))
    pin(config, json.loads(config.read_text()))
    with pytest.raises(ValueError):
        busco.SplitBusco(config)


@pytest.mark.parametrize('case', ['extra', 'missing', 'duplicate', 'products', 'source', 'bad_pin', 'duplicate_key'])
def test_strict_manifest(tmp_path, case):
    config = paired_files(tmp_path)
    data = json.loads(config.read_text())
    pair = data['pairs'][0]
    if case == 'extra':
        pair['after']['mode'] = 'genome'
    elif case == 'missing':
        del pair['before']['cds_sha256']
    elif case == 'duplicate':
        data['pairs'].append(pair)
    elif case == 'products':
        pair['products'] = PRODUCTS[:1] * 2
    elif case == 'source':
        pair['source_id'] = SOURCE[:-1]
    elif case == 'bad_pin':
        pair['after']['table_sha256'] = '0' * 64
    config.write_text(json.dumps(data))
    if case == 'duplicate_key':
        config.write_text('{"schema":1,' + config.read_text()[1:])
    with pytest.raises(ValueError):
        busco.SplitBusco(config)


@pytest.mark.parametrize('name', ['before.fa', 'after.fa', 'before.tsv', 'after.tsv', 'busco.json'])
def test_receipt_identity_and_live_generation(tmp_path, name):
    config = paired_files(tmp_path)
    session = busco.SplitBusco(config)
    file = tmp_path / name
    replacement = tmp_path / 'replacement'
    replacement.write_bytes(file.read_bytes())
    replacement.replace(file)
    with pytest.raises(OSError):
        session.check()
    file.write_text(file.read_text() + '\n')
    if file != config:
        with pytest.raises(ValueError, match='hash mismatch'):
            busco.SplitBusco(config)
        pin(config, json.loads(config.read_text()))
    assert busco.SplitBusco(config).contract != session.contract


def test_effective_inventory_replays_only_new_substitutions(tmp_path):
    session = busco.SplitBusco(paired_files(tmp_path))
    row = dict(species=SPECIES, source_gene_id='gene', replaced_gene_id=SOURCE, basis=busco.BASIS,
               models=[dict(gene_id='new1'), dict(gene_id='new2')])
    path = tmp_path / 'effective.fa.gz'
    for first, other in [(FIRST, 'ATGAAATAA'), (FIRST, 'ATGAAGTAA'), (FIRST[:-3], 'ATGAAATAA')]:
        with gzip.open(path, 'wt') as stream:
            stream.write(f'>new1\n{first}\n>new2\n{SECOND}\n>other\n{other}\n>third\nATGCCCTAA\n')
        if first == FIRST and other == 'ATGAAATAA':
            session.verify_background(SPECIES, path, [row])
        else:
            with pytest.raises(ValueError, match='Published'):
                session.verify_background(SPECIES, path, [row])
    session.verify_background(SPECIES, path, [dict(row, basis='ordinary')])


def test_inputs_must_survive_publication(tmp_path):
    dest = tmp_path / 'effective'
    dest.mkdir()
    session = busco.SplitBusco(paired_files(dest))
    with pytest.raises(ValueError, match='replaceable'):
        session.check(output=tmp_path)
