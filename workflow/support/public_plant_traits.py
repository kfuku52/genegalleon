"""Anonymous public plant-trait adapters; source rows remain inspectable on disk."""
import csv
import hashlib
import io
import json
import os
import re
import tempfile
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote
from urllib.request import Request
from zipfile import ZipFile

import pandas as pd
from format_species_network import guarded_urlopen
from species_labeling import species_label_from_taxonomic_text

DATABASES = ('bien', 'brot', 'cpt', 'algaetraits', 'stephens_pollination', 'meyer_mating', 'fungalroot')
CPT_FILES = {
    'species': 38095881, 'taxonomy': 38217405, 'chemical': 38095812, 'hydraulic': 38095830,
    'morphometric': 38095836, 'photosynthetic': 38095848,
    'functional': 38095854, 'pathway': 42349308,
}
COLUMNS = ['species', 'trait_key', 'value', 'unit', 'source_id', 'source_reference', 'context']
POLLINATION_CSV = (
    'https://raw.githubusercontent.com/rubysaltbush/pollination-macroevolution/'
    '3e2de5feb7c1353d3ec8208e8e17e96d1d099b0d/data_input/pollination_macroevolution_datatopublish_20221125.csv'
)
MATING_CSV = (
    'https://raw.githubusercontent.com/elenacicada/interesting_flowers/'
    '5a4defc24e308a899e4f5557e552ac6c2738187f/Output_Data_MS.csv'
)
FUNGALROOT_ARCHIVE = 'https://orphans.gbif.org/EE/744edc21-8dd2-474e-8a0b-b8c3d56a3c2d.232.zip'
BIRD_AGENTS = {'bird', 'hummingbird'}
MAMMAL_AGENTS = {'bat', 'mammal', 'small mammal', 'rodent'}
VERTEBRATE_AGENTS = BIRD_AGENTS | MAMMAL_AGENTS | {'lizard'}
IDENTIFIED_AGENTS = VERTEBRATE_AGENTS | {
    'bee', 'beetle', 'butterfly', 'cockroach', 'cricket', 'fly', 'gall midge', 'hymenoptera',
    'insect', 'lepidoptera', 'moth', 'thrip', 'wasp', 'water', 'wind',
}
AM_POSITIVE = {'AM', 'EcM,AM', 'ErM,AM'}
ECM_POSITIVE = {'EcM,AM', 'EcM, AM undetermined', 'EcM, no AM colonization', 'ErM,EcM'}
NONMYCORRHIZAL = 'non-mycorrhizal'


def atomic_write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        handle.write(data)
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def archived_requests(receipt, database):
    path = Path(receipt)
    report = json.loads(path.read_bytes())
    if (not isinstance(report, dict) or report.get('database') != database
            or report.get('status') != 'complete' or not isinstance(report.get('requests'), list)):
        raise ValueError('Public trait replay requires a completed receipt for ' + database)
    requests = {}
    for record in report['requests']:
        if not isinstance(record, dict):
            raise ValueError('Invalid request in public trait receipt: ' + str(path))
        url, digest = record.get('url'), record.get('sha256')
        if not isinstance(url, str) or not url or not isinstance(digest, str) or not re.fullmatch('[a-f0-9]{64}', digest):
            raise ValueError('Invalid request in public trait receipt: ' + str(path))
        raw = path.parent.parent / 'raw' / (digest + '.bin')
        if url in requests and requests[url] != (raw, digest):
            raise ValueError('Ambiguous archived payload for ' + url)
        requests[url] = (raw, digest)
    return requests


def public_trait_inputs(config):
    return [Path(config[key]) for key in ('public_species_mapping_file', 'public_trait_receipt')
            if config.get(key)]


class Acquisition:
    def __init__(self, directory, timeout, opener=guarded_urlopen, replay=None):
        self.directory = Path(directory)
        self.timeout = timeout
        self.opener = opener
        self.records = []
        self.decisions = []
        self.last_request = None
        self.replay = replay

    def get(self, url, *, bien_empty=False):
        if self.replay is not None:
            if url not in self.replay:
                raise ValueError('Public trait replay has no archived response for ' + url)
            raw, digest = self.replay[url]
            data = raw.read_bytes()
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError('Archived public trait response SHA-256 mismatch: ' + str(raw))
            self.save(url, data)
            if bien_empty:
                try:
                    if bien_no_data(json.loads(data)):
                        return b''
                except ValueError:
                    pass  # The archived successful response can be CSV.
            return data
        # The published BIEN backend limits an IP to 100 requests / 15 minutes.
        interval = 9.1 if bien_empty else 0.4
        if self.last_request is not None:
            time.sleep(max(0, interval - (time.monotonic() - self.last_request)))
        self.last_request = time.monotonic()
        try:
            with self.opener(Request(url, headers={'User-Agent': 'genegalleon-public-traits'}), timeout=self.timeout) as response:
                data = response.read()
        except HTTPError as exc:
            # BIEN's documented no-observations response is distinct from a missing route.
            if not bien_empty or exc.code != 404:
                raise
            with exc:
                data = exc.read()
            try:
                payload = json.loads(data)
            except ValueError:
                raise ValueError('BIEN endpoint unavailable (non-JSON 404)') from exc
            if not bien_no_data(payload):
                raise ValueError('Unexpected BIEN 404 response') from exc
            self.save(url, data)
            return b''
        self.save(url, data)
        return data

    def save(self, url, data):
        digest = hashlib.sha256(data).hexdigest()
        path = self.directory / 'raw' / (digest + '.bin')
        atomic_write(path, data)
        self.records.append({'url': url, 'sha256': digest, 'path': str(path),
                             'retrieved_at': datetime.now(timezone.utc).isoformat()})

    def json(self, url, **kwargs):
        data = self.get(url, **kwargs)
        return json.loads(data) if data.strip() else []

    def csv(self, url, encoding=None):
        data = self.get(url)
        # Chinese release CSVs use a legacy encoding; Latin-1 preserves bytes,
        # including the hydraulic header, without replacement characters.
        try:
            text = data.decode(encoding or 'utf-8-sig')
        except UnicodeDecodeError:
            text = data.decode('latin1')
        return pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)


def bien_no_data(payload):
    return isinstance(payload, dict) and str(payload.get('message', '')).startswith(
        ('No data found for species ', 'No traits available for species ')
    )


def exact_species(name):
    """Do not promote qualified names, morphospecies or higher taxa to species."""
    name = str(name).strip().replace('_', ' ')
    return name if re.fullmatch(r'[A-Z][a-z-]+ [a-z][a-z-]+', name) and name.split()[1] not in {'sp', 'spp', 'cf', 'aff'} else None


def match_source_species(names, targets, normalize=exact_species):
    """Resolve each distinct source name once, then label its observations."""
    matches = {name: targets.get(normalize(name)) for name in names.unique()}
    return names.map(matches)


def add_reviewed_species_mappings(mapping_path, targets):
    raw = Path(mapping_path).read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode('utf-8-sig'), newline=''), delimiter='\t', strict=True)
    required = {'source_species', 'target_species', 'evidence'}
    columns = reader.fieldnames or []
    if not required.issubset(columns) or len(set(columns)) != len(columns):
        raise ValueError('Public trait species mapping requires unique source_species, target_species and evidence columns')
    decisions = []
    seen = set()
    exact_targets = targets.copy()
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError('Ragged public trait species mapping at line ' + str(reader.line_num))
        source = exact_species(row['source_species'])
        target = exact_species(row['target_species'])
        evidence = row['evidence'].strip()
        if not source or not target or not evidence or source in seen:
            raise ValueError('Invalid or duplicate public trait species mapping at line ' + str(reader.line_num))
        seen.add(source)
        if target not in exact_targets:
            continue
        label = exact_targets[target]
        if source in exact_targets and exact_targets[source] != label:
            raise ValueError('Reviewed public trait mapping conflicts with an exact target: ' + source)
        targets[source] = label
        decisions.append({'source_species': source, 'species': label, 'evidence': evidence})
    return {'path': str(mapping_path), 'sha256': hashlib.sha256(raw).hexdigest(), 'accepted': decisions}


def context(row):
    return json.dumps(dict(row), ensure_ascii=False, sort_keys=True)


def pollination_states(record):
    modes = set(record['wind_water_animal_pollination'].strip().lower().split('&'))
    if modes <= {'animal', 'wind', 'water'}:
        if 'wind' in modes or record['wind_pollination_explicitly_tested'].strip().lower() == 'yes':
            yield 'wind_pollination', int('wind' in modes)
        yield 'water_pollination', int('water' in modes)

    agents = set(re.split(r'\s+and\s+|,\s*', record['pollination'].strip().lower()))
    for key, positive, ambiguous in (
        ('vertebrate_pollination', VERTEBRATE_AGENTS, set()),
        ('bird_pollination', BIRD_AGENTS, set()),
        ('bat_pollination', {'bat'}, {'mammal', 'small mammal'}),
    ):
        if agents & positive:
            yield key, 1
        elif agents <= IDENTIFIED_AGENTS - ambiguous:
            yield key, 0
    nectar = {'no': 0, 'yes': 1}.get(record['nectar'].strip().lower())
    if nectar is not None:
        yield 'floral_nectar', nectar


def stephens_pollination(acquisition, config, targets):
    table = acquisition.csv(config.get('uri') or POLLINATION_CSV)
    required = {'taxon_name', 'rank_scored_at', 'syndrome_or_system', 'pollination',
                'wind_water_animal_pollination', 'wind_pollination_explicitly_tested', 'nectar'}
    if not required.issubset(table.columns):
        raise ValueError('Stephens pollination source is missing required columns')
    rows = []
    for index, record in enumerate(table.to_dict('records'), start=1):
        name = exact_species(record['taxon_name'])
        if name not in targets or record['rank_scored_at'] != 'species' or record['syndrome_or_system'] != 'system':
            continue
        reference = record.get('url') or record.get('reference') or 'https://doi.org/10.5281/zenodo.7765174'
        for key, value in pollination_states(record):
            rows.append([targets[name], key, value, '', str(index), reference, context(record)])
    return rows


def meyer_mating(acquisition, config, targets):
    table = acquisition.csv(config.get('uri') or MATING_CSV)
    if not {'genus_species', 'mating_system'}.issubset(table.columns):
        raise ValueError('Meyer mating source is missing required columns')
    rows = []
    for index, record in enumerate(table.to_dict('records'), start=1):
        name = exact_species(record['genus_species'])
        state = {'sc': 1, 'si': 0}.get(record['mating_system'].strip().lower())
        if name in targets and state is not None:
            rows.append([targets[name], 'self_compatible', state, '', str(index),
                         'https://doi.org/10.5061/dryad.cc2fqz6hr', context(record)])
    return rows


def mycorrhiza_states(observation):
    if observation == NONMYCORRHIZAL:
        yield 'non_mycorrhizal', 1
    elif observation in AM_POSITIVE | ECM_POSITIVE | {'ErM', 'OM'}:
        yield 'non_mycorrhizal', 0
    if observation in AM_POSITIVE or observation in {NONMYCORRHIZAL, 'EcM, no AM colonization'}:
        yield 'arbuscular_mycorrhizal', int(observation in AM_POSITIVE)
    if observation in ECM_POSITIVE or observation in {NONMYCORRHIZAL, 'non-ectomycorrhizal (AM undetermined)'}:
        yield 'ectomycorrhizal', int(observation in ECM_POSITIVE)


def fungalroot(acquisition, config, targets):
    data = acquisition.get(config.get('uri') or FUNGALROOT_ARCHIVE)
    with ZipFile(io.BytesIO(data)) as archive:
        with archive.open('occurrences.csv') as handle:
            occurrences = pd.read_csv(handle, usecols=['ID', 'scientificName', 'taxonRank'],
                                      dtype=str, keep_default_na=False)
        with archive.open('measurements.csv') as handle:
            measurements = pd.read_csv(handle, usecols=['Core ID', 'measurementType', 'measurementValue'],
                                       dtype=str, keep_default_na=False)
    if occurrences['ID'].eq('').any() or occurrences['ID'].duplicated().any():
        raise ValueError('FungalRoot occurrence IDs must be nonempty and unique')
    if not measurements['Core ID'].isin(occurrences['ID']).all():
        raise ValueError('FungalRoot measurements contain unknown occurrence IDs')

    species = occurrences.loc[occurrences['taxonRank'].eq('Species')].copy()
    species['species'] = match_source_species(
        species['scientificName'], targets, lambda name: exact_species(species_label_from_taxonomic_text(name))
    )
    relevant = measurements['measurementType'].isin({'Mycorrhiza type', 'Source'})
    matched = measurements.loc[relevant].merge(
        species.dropna(subset=['species']), left_on='Core ID', right_on='ID', validate='many_to_one'
    )
    references = (matched.loc[matched['measurementType'].eq('Source'), ['ID', 'measurementValue']]
                  .drop_duplicates().set_index('ID')['measurementValue'])
    if not references.index.is_unique:
        references = references.groupby(level=0, sort=False).agg(' | '.join)
    rows = []
    for record in matched.loc[matched['measurementType'].eq('Mycorrhiza type')].to_dict('records'):
        reference = references.get(record['ID']) or 'https://doi.org/10.15468/a7ujmj'
        record_context = context(record)
        for key, value in mycorrhiza_states(record['measurementValue']):
            rows.append([record['species'], key, value, '', record['ID'], reference, record_context])
    return rows


def brot(acquisition, config, targets):
    table = acquisition.csv(config.get('uri') or 'https://ndownloader.figshare.com/files/11194784')
    required = {'ID', 'Taxon', 'Trait', 'Data', 'Units', 'DataType', 'SourceID'}
    if not required.issubset(table.columns):
        raise ValueError('BROT source is missing required columns')
    labels = match_source_species(table['Taxon'], targets)
    matched = labels.notna()
    rows = []
    for label, record in zip(labels.loc[matched], table.loc[matched].to_dict('records'), strict=True):
        # BROT mixes quantitative and categorical representations of the same
        # trait. Never pool percentages, yes/no, or different physical units.
        key = '|'.join([record['Trait'], record['DataType'], record['Units']])
        rows.append([label, key, record['Data'], record['Units'], record['ID'], record['SourceID'], context(record)])
    return rows


def cpt(acquisition, config, targets):
    base = config.get('uri') or 'https://ndownloader.figshare.com/files/'
    tables = {name: acquisition.csv(base.rstrip('/') + '/' + str(file_id), **({'encoding': 'gb18030'} if name == 'hydraulic' else {})) for name, file_id in CPT_FILES.items()}
    mapping = tables['species']
    required = {'SAMPLE ID', 'SPECIES ID', 'ACCEPTED GENUS', 'ACCEPTED SPECIES'}
    if not required.issubset(mapping.columns):
        raise ValueError('CPT species translations missing required columns')
    mapping = mapping.copy()
    mapping['species'] = (mapping['ACCEPTED GENUS'] + ' ' + mapping['ACCEPTED SPECIES']).map(exact_species)
    if mapping['SAMPLE ID'].duplicated().any() or mapping['SAMPLE ID'].eq('').any():
        raise ValueError('CPT sample mapping must have unique nonempty sample IDs')
    taxonomy = tables['taxonomy'].copy()
    if not {'SPECIES ID', 'ACCEPTED GENUS', 'ACCEPTED SPECIES'}.issubset(taxonomy.columns):
        raise ValueError('CPT taxonomy missing required columns')
    taxonomy['species'] = (taxonomy['ACCEPTED GENUS'] + ' ' + taxonomy['ACCEPTED SPECIES']).map(exact_species)
    rows = []
    for table_name, table in tables.items():
        if table_name in {'species', 'taxonomy'}:
            continue
        key = 'SPECIES ID' if table_name == 'pathway' else 'SAMPLE ID'
        if key not in table:
            raise ValueError('CPT table missing ' + key)
        lookup = (taxonomy if table_name == 'pathway' else mapping)[[key, 'species']].drop_duplicates()
        if lookup[key].duplicated().any():
            raise ValueError('CPT ambiguous species mapping')
        merged = table.merge(lookup, on=key, how='left', validate='many_to_one', indicator=True)
        if (merged['_merge'] != 'both').any():
            raise ValueError('CPT trait rows contain unmapped IDs')
        for record in merged.to_dict('records'):
            name = record['species']
            if name not in targets:
                continue
            # Published outlier flags apply to the original record. Keep raw
            # records, but exclude flagged observations from analytical values.
            flagged = str(record.get('flagged', '')).strip()
            if flagged not in {'', '0', 'NA'}:
                continue
            for column in table.columns:
                if column in {key, 'flagged'}:
                    continue
                value = record[column]
                rows.append([targets[name], table_name + ':' + column.strip(), value,
                             'see_CPT_v2_dictionary', table_name + ':' + record[key],
                             'https://doi.org/10.6084/m9.figshare.19448219', context(record)])
    return rows


def bien(acquisition, config, targets):
    base = config.get('uri') or 'https://mint-pheasant.nceas.ucsb.edu:5775/api/download/traits'
    response_format = config.get('response_format') or 'csv'
    if response_format not in {'csv', 'json'}:
        raise ValueError('BIEN response_format must be csv or json')
    rows = []
    for name, label in targets.items():
        url = base + '?species=' + quote(name, safe='')
        data = acquisition.get(url, bien_empty=True)
        if not data.strip():
            records = []
        elif response_format == 'json':
            payload = json.loads(data)
            if not isinstance(payload, dict) or not isinstance(payload.get('data'), list):
                raise ValueError('BIEN response must contain a data array')
            records = payload['data']
        else:
            table = pd.read_csv(io.StringIO(data.decode('utf-8-sig')), dtype=str, keep_default_na=False)
            if not {'trait_id', 'scrubbed_species_binomial', 'trait_name', 'trait_value', 'unit', 'access'}.issubset(table.columns):
                raise ValueError('BIEN CSV missing required columns')
            records = table.rename(columns={'trait_id': 'id'}).to_dict('records')
        for record in records:
            required = {'scrubbed_species_binomial', 'trait_name', 'trait_value', 'unit', 'id', 'access'}
            if not isinstance(record, dict) or not required.issubset(record):
                raise ValueError('BIEN record missing required fields')
            if record['scrubbed_species_binomial'] != name:
                raise ValueError('BIEN returned an unexpected species')
            if str(record['access']).strip().lower() != 'public':
                acquisition.decisions.append({'species': name, 'source_id': str(record['id']), 'status': 'excluded_nonpublic'})
                continue
            # Unit is part of the key to prevent scientifically invalid pooling.
            unit = str(record['unit'] or '')
            rows.append([label, record['trait_name'] + '|' + unit, record['trait_value'], unit,
                         str(record['id']), record.get('source_citation') or record.get('url_source', ''), context(record)])
    return rows


def algaetraits(acquisition, config, targets):
    base = (config.get('uri') or 'https://www.marinespecies.org/rest').rstrip('/')
    rows = []
    for name, label in targets.items():
        hits = acquisition.json(base + '/AphiaRecordsByName/' + quote(name, safe='') + '?like=false&marine_only=false')
        if not isinstance(hits, list):
            raise ValueError('WoRMS name lookup must return an array')
        matches = [hit for hit in hits if hit.get('scientificname') == name and hit.get('rank') == 'Species' and hit.get('status') == 'accepted']
        if len(matches) != 1:
            if hasattr(acquisition, 'decisions'):
                acquisition.decisions.append({'species': name, 'status': 'unresolved', 'exact_accepted_hits': len(matches)})
            continue
        aphia = matches[0]['AphiaID']
        attributes = acquisition.json(base + '/AphiaAttributesByAphiaID/' + str(aphia))
        if not isinstance(attributes, list):
            raise ValueError('WoRMS attributes must return an array')
        for record in attributes:
            if not {'AphiaID', 'measurementTypeID', 'measurementType', 'measurementValue', 'AphiaID_Inherited'}.issubset(record):
                raise ValueError('WoRMS attribute missing required fields')
            # Never inherit genus/other-species observations. Child attributes
            # describe the parent measurement (unit, locality, life stage).
            if str(record['AphiaID']) != str(aphia) or str(record['AphiaID_Inherited']) != str(aphia):
                continue
            qualifiers = record.get('children', [])
            key = str(record['measurementTypeID']) + '|' + record['measurementType']
            if qualifiers:
                # Preserve complex measurements as JSON, not unqualified numbers.
                value = context({'value': record['measurementValue'], 'qualifiers': qualifiers})
            else:
                value = record['measurementValue']
            rows.append([label, key, value, 'see_context', str(record.get('source_id', '')),
                         record.get('reference', ''), context(record)])
    return rows


def load_public_traits(database, config, species, downloads_dir, timeout, dry_run, opener=guarded_urlopen):
    if database not in DATABASES:
        raise ValueError('Unknown public plant database: ' + database)
    targets = {}
    excluded_target_labels = []
    for label in species:
        name = exact_species(label)
        if name:
            if name in targets and targets[name] != label:
                raise ValueError('Duplicate species labels for ' + name)
            targets[name] = label
        else:
            excluded_target_labels.append(label)
    mapping = config.get('public_species_mapping_file')
    mapping_audit = add_reviewed_species_mappings(mapping, targets) if mapping else None
    receipt = config.get('public_trait_receipt')
    replay = archived_requests(receipt, database) if receipt else None
    if dry_run:
        print('[dry-run] {} {} acquisition for {} species names'.format(
            'archived' if receipt else 'anonymous', database, len(targets)))
        return None
    directory = Path(downloads_dir) / database
    acquisition = Acquisition(directory, timeout, opener, replay)
    report = {'database': database, 'targets': list(species), 'status': 'running'}
    report['excluded_target_labels'] = excluded_target_labels
    if mapping_audit:
        report['reviewed_species_mapping'] = mapping_audit
    if receipt:
        report['replayed_from'] = str(receipt)
    run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%f') + '-' + uuid.uuid4().hex
    try:
        rows = globals()[database](acquisition, config, targets)
        table = pd.DataFrame(rows, columns=COLUMNS).drop_duplicates()
        observed = table['value'].map(lambda value: value is not None and str(value).strip().lower() not in {'', 'na', 'nan', 'n/a', 'null', 'none', 'unknown'})
        report['missing_value_rows'] = int((~observed).sum())
        table = table.loc[observed].reset_index(drop=True)
        data = table.to_csv(sep='\t', index=False).encode()
        normalized = directory / 'runs' / (run_id + '.tsv')
        atomic_write(normalized, data)
        report.update(status='complete', rows=len(table), normalized=str(normalized),
                      normalized_sha256=hashlib.sha256(data).hexdigest())
        return table
    except Exception as exc:
        report.update(status='failed', error=str(exc))
        raise
    finally:
        report['requests'] = acquisition.records
        report['species_decisions'] = acquisition.decisions
        atomic_write(directory / 'runs' / (run_id + '.json'), json.dumps(report, indent=2).encode())
