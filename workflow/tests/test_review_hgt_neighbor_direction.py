import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'support'))
from review_hgt_neighbor_direction import EVENT_FIELDS, LINK_FIELDS, review  # noqa: E402


def write(path, fields, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


@pytest.mark.parametrize(('third_event', 'reverse_support', 'expected'), [
    ('independent', '83', 'neighbor_supported_reverse'),
    ('independent', '', 'withheld'),
    ('same_family', '83', 'withheld'),
    ('different_donor', '83', 'withheld'),
    ('weak', '83', 'withheld'),
    ('different_scaffold', '83', 'withheld'),
    ('overlapping', '83', 'withheld'),
    ('missing_focal', '83', 'withheld'),
])
def test_reverse_review_from_native_tables(tmp_path, third_event, reverse_support, expected):
    root = tmp_path / 'coordinates'
    root.mkdir()
    tree = tmp_path / 'species.nwk'
    tree.write_text('((D:1,E:1)DE:1,T:1)root;\n')
    rules = tmp_path / 'profile.json'
    rules.write_text(json.dumps({
        'schema_version': 1,
        'donor': {'kind': 'tips', 'values': ['D', 'E']},
        'recipient': {'kind': 'tips', 'values': ['T']},
    }))

    def event(event_id, family, donor, recipient, support):
        return dict(event_id=event_id, orthogroup=family, branch_id='1', node_name='n1', event_index='1',
                    generax_transfer=f'Y@{donor}@{recipient}', generax_donor_node=donor,
                    generax_recipient_node=recipient, analysis_donor_node=donor, analysis_recipient_node=recipient,
                    mapping_status='matched', species_tree_mapping_status='matched_external_tree',
                    support_generax_ufboot=support, support_status='measured' if support else 'missing_ufboot')

    events = [
        event('reverse', 'OG1', 'T', 'D', reverse_support),
        event('left', 'OG2', 'D', 'T', '95'),
        event('right', 'OG2' if third_event == 'same_family' else 'OG3',
              'E' if third_event == 'different_donor' else 'D', 'T', '94' if third_event == 'weak' else '99'),
    ]
    source = tmp_path / 'events.tsv'
    write(source, EVENT_FIELDS, events)
    before = source.read_bytes()
    genes = tmp_path / 'links.tsv'
    links = []
    for row in events:
        for side in ('donor', 'recipient'):
            species = row[f'analysis_{side}_node']
            scaffold = 'other' if third_event == 'different_scaffold' and row['event_id'] == 'right' else 'scf'
            links.append(dict({field: row[field] for field in EVENT_FIELDS[:10]},
                              side=side, gene_id=f"{species}_{row['event_id']}", gene_species=species,
                              lineage_status='retained', eligible_for_context='true', host_scaffold_status='measured',
                              host_scaffold_id=scaffold, host_scaffold_count_unit='gff_locus',
                              host_scaffold_locus_id=row['event_id'], **{
                                  'host_scaffold_background_class_' + key: value
                                  for key, value in dict(total_count=20, compatible_count=9, incompatible_count=1,
                                                         unresolved_count=10, classified_fraction=.5,
                                                         compatible_fraction=.9).items()}))
    write(genes, LINK_FIELDS, links)
    coordinates = [
        dict(gene_id='T_reverse', chromosome='scf', start=100, end=110, splice_mode='cis'),
        dict(gene_id='T_left', chromosome='scf', start=69, end=80, splice_mode='cis'),
        dict(gene_id='T_right', chromosome='other' if third_event == 'different_scaffold' else 'scf',
             start=105 if third_event == 'overlapping' else 130, end=140, splice_mode='cis'),
    ]
    write(root / 'T.gff_info.tsv', tuple(coordinates[0]), coordinates[third_event == 'missing_focal':])
    out = tmp_path / 'report'
    summary = review(source, genes, tree, '', root, [rules], out, max_gap=20)
    with (out / 'reverse_neighbor_audit.tsv').open(newline='') as handle:
        result, = csv.DictReader(handle, delimiter='\t')
    assert result['generax_transfer'] == 'Y@T@D'
    assert (result['proposed_donor_node'], result['proposed_recipient_node']) == ('D', 'T')
    assert result['status'] == expected
    assert summary['profiles']['profile']['reverse_events_supported'] == (expected == 'neighbor_supported_reverse')
    if expected == 'neighbor_supported_reverse':
        anchors = json.loads(result['supporting_neighbors'])
        assert {row['event_id'] for row in anchors} == {'left', 'right'}
    assert source.read_bytes() == before
