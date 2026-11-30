import io
import json
import shutil
import sys
from pathlib import Path
from urllib.error import HTTPError
from zipfile import ZipFile

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'support'))
import public_plant_traits as p


class Fixture:
    def __init__(self, tables=None, payloads=None):
        self.tables = tables or {}
        self.payloads = iter(payloads or [])
        self.decisions = []
    def csv(self, url, **kwargs):
        key = url if url in self.tables else int(url.rsplit('/', 1)[-1])
        return self.tables[key].copy()
    def get(self, url, **kwargs):
        return json.dumps(next(self.payloads)).encode()
    def json(self, url, **kwargs):
        return next(self.payloads)


def test_brot_does_not_pool_representations_or_promote_subspecies():
    table = pd.DataFrame([
        ['1', 'Quercus robur', 'RespFire', 'yes', '[2]', 'boolean', 'paper'],
        ['2', 'Quercus robur', 'RespFire', '80', '%', 'quantitative', 'paper'],
        ['3', 'Quercus robur subsp. robur', 'RespFire', 'yes', '[2]', 'boolean', 'paper'],
    ], columns=['ID', 'Taxon', 'Trait', 'Data', 'Units', 'DataType', 'SourceID'])
    rows = p.brot(Fixture({11194784: table}), {}, {'Quercus robur': 'Quercus_robur'})
    assert len(rows) == 2
    assert {row[1] for row in rows} == {'RespFire|boolean|[2]', 'RespFire|quantitative|%'}
    assert json.loads(rows[0][-1])['SourceID'] == 'paper'


def test_stephens_pollination_requires_species_system_evidence():
    record = {
        'taxon_name': 'Ipomoea alba', 'rank_scored_at': 'species', 'syndrome_or_system': 'system',
        'pollination': 'bat, hummingbird and moth', 'wind_water_animal_pollination': 'animal',
        'wind_pollination_explicitly_tested': 'no', 'nectar': 'yes', 'reference': 'field study',
    }
    table = pd.DataFrame([
        record,
        dict(record, taxon_name='Ipomoea purpurea', syndrome_or_system='syndrome'),
        dict(record, taxon_name='Ipomoea hederacea', rank_scored_at='genus'),
        dict(record, taxon_name='Ipomoea nil', pollination='animal', nectar=''),
        dict(record, taxon_name='Ipomoea tricolor', pollination='insect', nectar='no',
             wind_pollination_explicitly_tested='yes'),
        dict(record, taxon_name='Ipomoea indica', pollination='mammal', nectar=''),
        dict(record, taxon_name='Zostera marina', pollination='wind and water',
             wind_water_animal_pollination='wind&water', nectar=''),
    ])
    targets = {name: name.replace(' ', '_') for name in table['taxon_name']}
    rows = p.stephens_pollination(Fixture({p.POLLINATION_CSV: table}), {}, targets)
    states = {}
    for species, trait, value, _, _, reference, source_context in rows:
        states.setdefault(species, {})[trait] = value
        assert reference == 'field study'
        assert json.loads(source_context)['taxon_name'] in targets
    assert states['Ipomoea_alba'] == {
        'water_pollination': 0, 'vertebrate_pollination': 1, 'bird_pollination': 1,
        'bat_pollination': 1, 'floral_nectar': 1,
    }
    assert states['Ipomoea_nil'] == {'water_pollination': 0}
    assert states['Ipomoea_tricolor']['wind_pollination'] == 0
    assert states['Ipomoea_tricolor']['floral_nectar'] == 0
    assert states['Ipomoea_indica']['vertebrate_pollination'] == 1
    assert 'bat_pollination' not in states['Ipomoea_indica']
    assert states['Zostera_marina']['wind_pollination'] == states['Zostera_marina']['water_pollination'] == 1
    assert not {'Ipomoea_purpurea', 'Ipomoea_hederacea'} & states.keys()


def test_meyer_mating_uses_only_unambiguous_species_level_states():
    table = pd.DataFrame([
        ['Capsella rubella', 'sc'], ['Capsella grandiflora', 'si'], ['Capsella orientalis', 'na'],
        ['Capsella rubella subsp. rubella', 'si'], ['Capsella bursa-pastoris', 'sc?'],
    ], columns=['genus_species', 'mating_system'])
    targets = {name: name.replace(' ', '_') for name in table['genus_species']}
    rows = p.meyer_mating(Fixture({p.MATING_CSV: table}), {}, targets)
    assert [row[:3] for row in rows] == [
        ['Capsella_rubella', 'self_compatible', 1], ['Capsella_grandiflora', 'self_compatible', 0],
    ]


def test_public_trait_replay_preserves_evidence_after_relocation(tmp_path):
    source = b'genus_species,mating_system\nCapsella rubella,sc\n'
    labels = ['Capsella_rubella']
    original = tmp_path / 'original'
    expected = p.load_public_traits('meyer_mating', {}, labels, original, 1, False,
                                    opener=lambda *args, **kwargs: io.BytesIO(source))
    archived = tmp_path / 'archive'
    shutil.move(original, archived)
    receipt = next((archived / 'meyer_mating/runs').glob('*.json'))

    def network_forbidden(*args, **kwargs):
        raise AssertionError('Archived acquisition touched the network')

    config = {'public_trait_receipt': str(receipt)}
    replay = p.load_public_traits('meyer_mating', config, labels, tmp_path / 'replay', 1, False,
                                  opener=network_forbidden)
    pd.testing.assert_frame_equal(replay, expected)
    next((archived / 'meyer_mating/raw').glob('*.bin')).write_bytes(b'altered snapshot')
    with pytest.raises(ValueError, match='SHA-256 mismatch'):
        p.load_public_traits('meyer_mating', config, labels, tmp_path / 'replay', 1, False,
                             opener=network_forbidden)


def test_public_trait_replay_rejects_wrong_acquisition_mode(tmp_path):
    from test_generate_species_trait import load_script_module

    generator = load_script_module()
    with pytest.raises(ValueError, match='require acquisition_mode=public_plant_traits'):
        generator.load_database_table('brot', {
            'acquisition_mode': 'bulk', 'public_trait_receipt': str(tmp_path / 'receipt.json'),
        }, [], ['Quercus_robur'], tmp_path, 1, True)


def test_reviewed_alias_requires_evidence_and_cannot_override_exact_target(tmp_path):
    path = tmp_path / 'mappings.tsv'
    header = 'source_species\ttarget_species\tevidence\n'
    path.write_text(header + 'Synonym alba\tCapsella rubella\tTaxonomic revision, figure 3\n')
    cfg = {'public_species_mapping_file': str(path)}
    source = b'genus_species,mating_system\nSynonym alba,sc\n'
    labels = ['Capsella_rubella']

    def opener(*args, **kwargs):
        return io.BytesIO(source)

    frame = p.load_public_traits('meyer_mating', cfg, labels, tmp_path, 1, False, opener=opener)
    assert list(frame['species']) == labels
    receipt = json.loads(next((tmp_path / 'meyer_mating/runs').glob('*.json')).read_text())
    assert receipt['reviewed_species_mapping']['accepted'][0]['evidence'] == 'Taxonomic revision, figure 3'
    with pytest.raises(ValueError, match='conflicts with an exact target'):
        p.load_public_traits('meyer_mating', cfg, labels + ['Synonym_alba'], tmp_path, 1, False, opener=opener)
    path.write_text(header + 'Synonym alba\tCapsella rubella\t\n')
    with pytest.raises(ValueError, match='Invalid or duplicate'):
        p.load_public_traits('meyer_mating', cfg, labels, tmp_path, 1, False, opener=opener)


def test_fungalroot_joins_only_species_rank_and_does_not_treat_untested_as_absent(tmp_path):
    data = io.BytesIO()
    with ZipFile(data, 'w') as archive:
        archive.writestr(
            'occurrences.csv',
            'ID,scientificName,taxonRank\n'
            '1,Quercus robur L.,Species\n'
            '2,Quercus robur subsp. broteroana,Subspecies\n'
            '3,Capsella rubella Reut.,Species\n'
            '4,Quercus ilex L.,Species\n'
            '5,Quercus lobata Née,Species\n',
        )
        archive.writestr(
            'measurements.csv',
            'Core ID,measurementType,measurementValue\n'
            '1,Mycorrhiza type,"EcM, AM undetermined"\n'
            '1,Source,study A\n'
            '1,Source,study B\n'
            '1,Source,study A\n'
            '1,Host age,5\n'
            '2,Mycorrhiza type,non-mycorrhizal\n'
            '3,Mycorrhiza type,non-mycorrhizal\n'
            '4,Mycorrhiza type,Other\n'
            '5,Mycorrhiza type,AM\n',
        )
    acquisition = p.Acquisition(tmp_path, 1, opener=lambda *args, **kwargs: io.BytesIO(data.getvalue()))
    targets = {
        name: name.replace(' ', '_')
        for name in ['Quercus robur', 'Quercus ilex', 'Quercus lobata', 'Capsella rubella']
    }
    rows = p.fungalroot(acquisition, {}, targets)
    assert [(r[0], r[1], r[2]) for r in rows] == [
        ('Quercus_robur', 'non_mycorrhizal', 0),
        ('Quercus_robur', 'ectomycorrhizal', 1),
        ('Capsella_rubella', 'non_mycorrhizal', 1),
        ('Capsella_rubella', 'arbuscular_mycorrhizal', 0),
        ('Capsella_rubella', 'ectomycorrhizal', 0),
        ('Quercus_lobata', 'non_mycorrhizal', 0),
        ('Quercus_lobata', 'arbuscular_mycorrhizal', 1),
    ]
    assert rows[0][4:6] == ['1', 'study A | study B']


def cpt_tables():
    tables = {file_id: pd.DataFrame({'SAMPLE ID': ['1'], 'x': ['2']}) for file_id in p.CPT_FILES.values()}
    tables[p.CPT_FILES['species']] = pd.DataFrame({'SAMPLE ID': ['1'], 'SPECIES ID': ['SP1'], 'ACCEPTED GENUS': ['Allium'], 'ACCEPTED SPECIES': ['senescens']})
    tables[p.CPT_FILES['taxonomy']] = tables[p.CPT_FILES['species']].drop(columns='SAMPLE ID')
    tables[p.CPT_FILES['pathway']] = pd.DataFrame({'SPECIES ID': ['SP1'], 'Photo_Path': ['C3']})
    return tables


def test_cpt_joins_samples_and_species_and_excludes_flagged():
    tables = cpt_tables()
    tables[p.CPT_FILES['chemical']]['flagged'] = 'unreliable'
    rows = p.cpt(Fixture(tables), {}, {'Allium senescens': 'Allium_senescens'})
    assert 'pathway:Photo_Path' in {r[1] for r in rows}
    assert not any(r[1].startswith('chemical:') for r in rows)
    assert all(r[0] == 'Allium_senescens' for r in rows)


@pytest.mark.parametrize('problem', ['duplicate', 'unmapped'])
def test_cpt_rejects_bad_joins(problem):
    tables = cpt_tables()
    if problem == 'duplicate':
        tables[p.CPT_FILES['species']] = pd.concat([tables[p.CPT_FILES['species']]] * 2)
    else:
        tables[p.CPT_FILES['chemical']]['SAMPLE ID'] = 'missing'
    with pytest.raises(ValueError):
        p.cpt(Fixture(tables), {}, {'Allium senescens': 'Allium_senescens'})


def test_bien_validates_species_and_preserves_unit_and_citation():
    record = dict(scrubbed_species_binomial='Quercus robur', trait_name='height', trait_value='3', unit='m', id=1, source_citation='paper', access='public')
    rows = p.bien(Fixture(payloads=[{'data': [record]}]), {'response_format': 'json'}, {'Quercus robur': 'Quercus_robur'})
    assert rows[0][1:4] == ['height|m', '3', 'm']
    assert rows[0][5] == 'paper'
    with pytest.raises(ValueError, match='unexpected species'):
        p.bien(Fixture(payloads=[{'data': [record]}]), {'response_format': 'json'}, {'Pinus pinaster': 'Pinus_pinaster'})


def test_bien_service_failure_is_not_missing_data(tmp_path):
    def fail(request, **kwargs):
        raise HTTPError(request.full_url, 404, 'not found', {}, io.BytesIO(b'<html>Cannot GET route</html>'))
    with pytest.raises(ValueError, match='endpoint unavailable'):
        p.load_public_traits('bien', {}, ['Quercus_robur'], tmp_path, 1, False, opener=fail)
    report = json.loads(next((tmp_path / 'bien/runs').glob('*.json')).read_text())
    assert report['status'] == 'failed'
    assert not list((tmp_path / 'bien/runs').glob('*.tsv'))


def test_bien_documented_no_data_response(tmp_path):
    def empty(request, **kwargs):
        data = b'{"message":"No data found for species Quercus robur"}'
        raise HTTPError(request.full_url, 404, 'not found', {}, io.BytesIO(data))
    table = p.load_public_traits('bien', {}, ['Quercus_robur'], tmp_path, 1, False, opener=empty)
    assert table.empty
    receipt = next((tmp_path / 'bien/runs').glob('*.json'))
    report = json.loads(receipt.read_text())
    assert report['status'] == 'complete' and len(report['requests']) == 1

    def network_forbidden(*args, **kwargs):
        raise AssertionError('Archived acquisition touched the network')

    replay = p.load_public_traits('bien', {'public_trait_receipt': str(receipt)},
                                  ['Quercus_robur'], tmp_path / 'replay', 1, False, opener=network_forbidden)
    assert replay.empty


@pytest.mark.parametrize('payload,empty', [
    (b'{"message":"No traits available for species Quercus robur"}', True),
    (b'<html>Cannot GET route</html>', False),
])
def test_bien_no_data_through_real_guarded_http_path(tmp_path, monkeypatch, payload, empty):
    import threading
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    monkeypatch.setenv('GG_INPUT_DOWNLOAD_LIMIT_DIR', str(tmp_path / 'limits'))
    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(404)
            self.send_header('Content-Type', 'application/json' if empty else 'text/html')
            self.end_headers()
            self.wfile.write(payload)
        def log_message(self, *args):
            pass
    server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
    thread = threading.Thread(target=server.serve_forever, kwargs={"poll_interval": 0.01}, daemon=True)
    thread.start()
    source = {'uri': f'http://127.0.0.1:{server.server_port}/api/download/traits'}
    try:
        if empty:
            table = p.load_public_traits('bien', source, ['Quercus_robur'], tmp_path / 'cache', 2, False)
            assert table.empty
            report = json.loads(next((tmp_path / 'cache/bien/runs').glob('*.json')).read_text())
            assert report['status'] == 'complete'
            assert Path(report['requests'][0]['path']).read_bytes() == payload
        else:
            with pytest.raises(ValueError, match='endpoint unavailable'):
                p.load_public_traits('bien', source, ['Quercus_robur'], tmp_path / 'cache', 2, False)
    finally:
        server.shutdown()
        server.server_close()
        thread.join()


@pytest.mark.parametrize('newick, message', [
    ('(Pinus_pinaster,Pinus_pinaster);', 'duplicate terminal names'),
    ('(Pinus_pinaster,:0.1);', 'unnamed terminal'),
])
def test_tree_cohort_rejects_ambiguous_tip_labels(tmp_path, newick, message):
    from test_generate_species_trait import run_script

    tree = tmp_path / 'rooted.nwk'
    tree.write_text(newick)
    result = run_script('--species-source', 'species_tree', '--species-tree', str(tree), '--dry-run')
    assert result.returncode != 0
    assert message in result.stderr


def test_algae_does_not_inherit_and_preserves_measurement_context():
    hit = dict(scientificname='Ulva lactuca', rank='Species', status='accepted', AphiaID=1)
    attribute = dict(AphiaID=1, measurementTypeID=15, measurementType='Body size', measurementValue='20', AphiaID_Inherited=1, source_id=2, children=[{'measurementType': 'Unit', 'measurementValue': 'cm'}])
    inherited = dict(attribute, AphiaID_Inherited=9)
    rows = p.algaetraits(Fixture(payloads=[[hit], [attribute, inherited]]), {}, {'Ulva lactuca': 'Ulva_lactuca'})
    assert len(rows) == 1
    assert json.loads(rows[0][2])['qualifiers'][0]['measurementValue'] == 'cm'


def test_algae_ambiguous_name_is_not_selected():
    hit = dict(scientificname='Ulva lactuca', rank='Species', status='accepted', AphiaID=1)
    assert p.algaetraits(Fixture(payloads=[[hit, dict(hit, AphiaID=2)]]), {}, {'Ulva lactuca': 'Ulva_lactuca'}) == []


def test_dry_run_has_no_download_or_write(tmp_path):
    def forbidden(*args, **kwargs):
        raise AssertionError('network access')
    assert p.load_public_traits('brot', {}, ['Quercus_robur'], tmp_path, 1, True, opener=forbidden) is None
    assert not list(tmp_path.iterdir())


def test_generator_dispatches_and_publishes_schema(tmp_path):
    from test_generate_species_trait import run_script
    source = tmp_path / 'brot.csv'
    source.write_text(
        'ID,Taxon,Trait,Data,Units,DataType,SourceID\n'
        '1,Quercus robur,Height,4,m,quantitative,paper\n'
        '2,Quercus robur,RespFire,yes,[2],boolean,study_a\n'
        '3,Quercus robur,RespFire,no,[2],boolean,study_b\n'
        '4,Pinus pinaster,RespFire,no,[2],boolean,study_a\n'
        '5,Pinus pinaster,RespFire,100,%,quantitative,study_b\n'
        '6,Alnus incana,RespFire,variable,[2],boolean,study_b\n'
    )
    # Exercise anonymous HTTP acquisition through the complete generator CLI.
    import threading
    from functools import partial
    from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
    server = ThreadingHTTPServer(('127.0.0.1', 0), partial(SimpleHTTPRequestHandler, directory=str(tmp_path)))
    thread = threading.Thread(target=server.serve_forever, kwargs={"poll_interval": 0.01}, daemon=True)
    thread.start()
    try:
        tree = tmp_path / 'rooted.nwk'
        tree.write_text('((Pinus_pinaster,Quercus_robur),Alnus_incana);\n')
        sources = tmp_path / 'sources.tsv'
        sources.write_text('database\tacquisition_mode\turi\tspecies_column\ttrait_key_column\nbrot\tpublic_plant_traits\thttp://127.0.0.1:%s/brot.csv\tspecies\ttrait_key\n' % server.server_port)
        plan = tmp_path / 'plan.tsv'
        plan.write_text(
            'database\tsource_column\toutput_trait\tvalue_type\taggregation\ttrait_key\ttrait_key_column\tpositive_values\tnegative_values\n'
            'brot\tvalue\theight_m\tnumeric\tmedian\tHeight|quantitative|m\ttrait_key\t\t\n'
            'brot\tvalue\tresprouts\tbinary\tconsensus\tRespFire|boolean|[2]\ttrait_key\tyes\tno\n'
        )
        output = tmp_path / 'traits.tsv'
        result = run_script('--species-source', 'species_tree', '--species-tree', str(tree),
                            '--trait-plan', str(plan), '--database-sources', str(sources),
                            '--downloads-dir', str(tmp_path / 'downloads'), '--output', str(output), '--strict')
        assert result.returncode == 0, result.stdout + result.stderr
        table = pd.read_csv(output, sep='\t').set_index('species')
        assert table.loc['Quercus_robur', 'height_m'] == 4
        assert pd.isna(table.loc['Pinus_pinaster', 'height_m'])
        assert pd.isna(table.loc['Quercus_robur', 'resprouts'])
        assert table.loc['Pinus_pinaster', 'resprouts'] == 0
        assert pd.isna(table.loc['Alnus_incana', 'resprouts'])
        metadata = json.loads(Path(str(output) + '.metadata.json').read_text())
        assert metadata['binary_coverage']['resprouts'] == {
            'positive': 0, 'negative': 1, 'missing': 2, 'other_observed': 0,
            'unresolved_conflicts': ['Quercus_robur'],
        }
        assert Path(str(output) + '.schema.json').exists()
    finally:
        server.shutdown()
        server.server_close()
        thread.join()


def test_cpt_pathway_uses_taxonomy_not_sample_subset():
    tables = cpt_tables()
    tables[p.CPT_FILES['taxonomy']] = pd.DataFrame({'SPECIES ID': ['SP2'], 'ACCEPTED GENUS': ['Pinus'], 'ACCEPTED SPECIES': ['pinaster']})
    tables[p.CPT_FILES['pathway']] = pd.DataFrame({'SPECIES ID': ['SP2'], 'Photo_Path': ['C3']})
    rows = p.cpt(Fixture(tables), {}, {'Pinus pinaster': 'Pinus_pinaster'})
    assert len(rows) == 1 and rows[0][2] == 'C3'


def test_hydraulic_csv_encoding(tmp_path):
    data = 'SAMPLE ID,Ψtlp\n1,-1.2\n'.encode('gb18030')
    acquisition = p.Acquisition(tmp_path, 1, lambda *args, **kwargs: io.BytesIO(data))
    assert list(acquisition.csv('https://example.org/hydraulic', encoding='gb18030')) == ['SAMPLE ID', 'Ψtlp']


def test_missing_source_tokens_not_text_labels(tmp_path):
    data = b'ID,Taxon,Trait,Data,Units,DataType,SourceID\n1,Quercus robur,GrowthForm,NA,[13],categorical,paper\n'
    table = p.load_public_traits('brot', {}, ['Quercus_robur'], tmp_path, 1, False, opener=lambda *args, **kwargs: io.BytesIO(data))
    assert table.empty
    report = json.loads(next((tmp_path / 'brot/runs').glob('*.json')).read_text())
    assert report['missing_value_rows'] == 1


def test_bien_csv_live_contract_and_nonpublic_exclusion(tmp_path):
    data = b'trait_id,scrubbed_species_binomial,trait_name,trait_value,unit,access,url_source\n1,Quercus robur,height,4,m,public,paper\n2,Quercus robur,height,7,m,private,paper2\n'
    table = p.load_public_traits('bien', {}, ['Quercus_robur'], tmp_path, 1, False, opener=lambda *args, **kwargs: io.BytesIO(data))
    assert table.value.tolist() == ['4']
    assert table.source_reference.tolist() == ['paper']
    report = json.loads(next((tmp_path / 'bien/runs').glob('*.json')).read_text())
    assert report['species_decisions'][0]['status'] == 'excluded_nonpublic'
