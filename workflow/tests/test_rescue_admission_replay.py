"""Real genomic admission from frozen evidence, without another prediction run."""
import copy
import csv
import gzip
import importlib
import json
import os
import shutil
import subprocess
import sys
import zipfile
from collections import defaultdict
from pathlib import Path
from threading import Event
from types import SimpleNamespace

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / 'support'
sys.path.insert(0, str(SUPPORT))
rescue = importlib.import_module('rescue_gene_models')
replay = importlib.import_module('rescue_admission_replay')
store = importlib.import_module('rescue_model_store')


def test_rewrite_table_preserves_csv_records_and_logical_ordinals(tmp_path):
    source = tmp_path / 'audit.tsv'
    source.write_bytes(
        'query\tnote\r\nunchanged\t植物\r\n\rquoted\t"tab\tand\r\nnewline"\r'
        'updated\t"old ""quote"""\nsummary\tbare"quote'.encode()
    )
    result = tmp_path / 'replayed.tsv'
    updates = {3: {'query': 'updated', 'note': 'new\ttext'}}
    appended = [{'query': 'appended', 'note': 'more'}]

    def make_row(model):
        return model['query'], model['note']

    replay._rewrite_table(source, result, updates, appended, make_row, 4, allow_tail=True)
    assert result.read_bytes() == (
        'query\tnote\nunchanged\t植物\n\nquoted\t"tab\tand\r\nnewline"\n'
        'updated\t"new\ttext"\nappended\tmore\nsummary\t"bare""quote"\n'.encode()
    )
    with pytest.raises(ValueError, match='audit order changed'):
        replay._rewrite_table(source, tmp_path / 'bad-order.tsv', {2: updates[3]}, appended, make_row, 5)


def test_rewrite_table_still_enforces_csv_field_limit(tmp_path):
    source = tmp_path / 'audit.tsv'
    limit = 16
    source.write_text('query\tnote\n' + 'x' * (limit + 1) + '\tnote\n')
    previous = csv.field_size_limit(limit)
    try:
        with pytest.raises(csv.Error, match='field larger than field limit'):
            replay._rewrite_table(source, tmp_path / 'too-large.tsv', {}, [], tuple, 1)
    finally:
        csv.field_size_limit(previous)


@pytest.fixture
def completed(tmp_path, request):
    """Actual prepared anchors, indexed genomic QC and ordinary stage receipts."""
    root, source = tmp_path / 'previous', tmp_path / 'producer'
    root.mkdir()
    tools = rescue.identities()
    bindings = {*replay.MODULES, *replay.FUNCTIONS, 'rescue_cached_validation.py', 'rescue_source_verification.py'}
    for name in bindings:
        path = source / 'workflow/support' / name
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(SUPPORT / name, path)
    sources, files = {}, {}
    names = ['Target_species', 'Relative_species']
    for name in names:
        directory = tmp_path / name
        directory.mkdir()
        coding = 'ATGCCCTAA' if name == names[0] else 'ATGAAATAA'
        (directory / 'genome.fa').write_text('>owned\n' + coding + '\n>missing\nATGAAATAA\n>disrupted\nATGTAATAA\n')
        (directory / 'cds.fa').write_text(f'>{name}_g\n{coding}\n')
        (directory / 'busco.txt').write_text('# frozen synthetic pre-rescue summary\n')
        (directory / 'annotation.gff3').write_text(
            '##gff-version 3\nowned\ttest\tgene\t1\t9\t.\t+\t.\tID=g\n'
            'owned\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n'
            'owned\ttest\tCDS\t1\t9\t.\t+\t0\tParent=t\n')
        sources[name] = {'species': name, 'fasta': str(directory / 'cds.fa'), 'gff': str(directory / 'annotation.gff3'),
                         'genome': str(directory / 'genome.fa'), 'mode': 'cds', 'genetic_code': 1,
                         'busco': str(directory / 'busco.txt'), 'quality': {'complete_pct': 90.0},
                         'feature': 'gene', 'attribute': 'ID'}
        files.update({str(p): rescue.digest(p) for p in directory.iterdir()})
    defaults = {a.dest: a.default for a in rescue.parser()._subparsers._group_actions[0].choices['plan']._actions}
    params = {key: defaults[key] for key in rescue.PARAMETERS}
    if getattr(request, 'param', None) == 'pre-length-policy':
        del params['min_cds_nt']
    else:
        params['min_cds_nt'] = 0  # The replay fixture has nine-base coding paths.
    history_case = getattr(request, 'param', None)
    targets = names[:1] if history_case == 'donor-only' else names
    plan = {'output': str(root), 'species': targets, 'common_references': [names[1]],
            'donors': {names[0]: [names[1]], names[1]: [names[0]]},
            'nearest_references': {names[0]: [names[1]], names[1]: [names[0]]},
            'synteny_jobs': [{'id': 'comparison_000001', 'index': 1, 'a': names[0], 'b': names[1], 'kind': 'pair'}],
            'request': {'schema': rescue.SCHEMA, 'sources': sources, 'files': files, 'parameters': params,
                        'tools': tools, 'species_profiles': {}, 'gemoma_jar': None,
                        'output_storage': {'format': 'compact', 'retain_search_inputs': False}}}
    if history_case == 'screened':
        reference = tmp_path / 'rrna.fa'
        reference.write_text('>test\n' + 'AGCT' * 45 + '\n')
        plan['request']['rrna'] = rescue.rescue_rrna.configure(tmp_path / 'unused', SimpleNamespace(rrna_reference=reference))
        files[str(reference)] = rescue.digest(reference)
    if history_case in {'separate-history', 'separate-code', 'duplicate-history'}:
        ancestor = tmp_path / 'separate-annotation-history'
        ancestor.mkdir()
        ancestor_plan = {**copy.deepcopy(plan), 'output': str(ancestor)}
        if history_case == 'separate-code':
            ancestor_plan['request']['sources'][names[0]]['genetic_code'] = 4
        rescue.atomic_json(ancestor / 'plan.json', ancestor_plan)
        sha = rescue.digest(ancestor / 'plan.json')
        receipts = {}
        for name in names:
            directory = ancestor / 'rescued' / name
            rows = [{'model_id': 'historical_primary', 'seqid': 'missing', 'strand': '+', 'cds': [[0, 9, 0]],
                     'sequence': 'ATGAAATAA', 'problems': [], 'status': 'accepted',
                     'evidence': {'donor': names[1], 'query': names[1] + '_g'}}] if name == names[0] else []
            store.write_model_store(directory, rows, codec='gzip')
            rescue.atomic_json(directory / 'candidates.json', [])
            files = {str(p.relative_to(directory)): rescue.digest(p) for p in directory.rglob('*') if p.is_file()}
            rescue.atomic_json(directory / 'receipt.json', {'key': {'plan': sha, 'species': name}, 'files': files})
            receipts[name] = rescue.digest(directory / 'receipt.json')
        plan['request']['integration_reclassification'] = {'source_root': str(ancestor), 'source_plan_sha256': sha,
                                                           'source_worker_receipts': receipts}
        if history_case == 'duplicate-history':
            plan['request']['prediction_cache'] = rescue.frozen_prediction_cache_key(ancestor)
    for name, raw in {'selection.nwk': '(Target_species,Relative_species);', 'quality.tsv': 'quality\n',
                      'references.nwk': '(Target_species,Relative_species);', 'references.tsv': 'references\n'}.items():
        (root / name).write_text(raw)
    rescue.atomic_json(root / 'plan.json', plan)
    for name in names:
        rescue.prepared(root, plan, name)
    job = plan['synteny_jobs'][0]
    rescue.stage(root, Path('synteny') / job['id'], rescue.comparison_key(root, job),
                 lambda tmp: rescue.atomic_json(tmp / 'blocks.json', []))
    donor = next(rescue.fasta_records(root / 'prepared' / names[1] / 'genes.pep'))[0]
    evidence = {'id': 'transfer', 'target': names[0], 'donor': names[1], 'query': donor,
                'genome_only': True, 'placement': 'unanchored'}
    intact = {'query': 'transfer', 'id': 'raw', 'seqid': 'missing', 'strand': '+', 'cds': [[0, 9, 0]],
              'frameshift': False, 'coverage': 1.0, 'identity': 1.0, 'sequence': 'ATGAAATAA',
              'genetic_code': 1, 'problems': ['competing_new_models'], 'status': 'unresolved',
              'evidence': evidence, 'partial_evidence': {'partial': False},
              'query_start': 0, 'query_end': 2, 'query_length': 2,
              'unknown': {'number': -0.0, 'unicode': '植物'}}
    rejected = copy.deepcopy(intact)
    rejected.update(query='strict-rejection', seqid='disrupted', sequence='ATGTAATAA', problems=['internal_stop'])
    rows = [intact, rejected]
    diagnostics = getattr(request, 'param', 'legacy')
    diagnostic = rescue.rescue_diagnostics
    if diagnostics == 'summary':
        for model in rows:
            model['quality_evidence'] = rescue.model_quality(model, 1)
    for name in targets:
        records = rows if name == names[0] else []
        def build(tmp, records=records, name=name):
            store.write_model_store(tmp, records, shard_bytes=400, codec='gzip')
            rescue.atomic_json(tmp / 'candidates.json', [])
            rescue.atomic_json(tmp / 'search_inputs.json', {'prepared_receipts': {}, 'schema': 1})
            if diagnostics == 'summary':
                rescue.atomic_json(tmp / diagnostic.SUMMARY,
                    {'schema': 1, **diagnostic.summarize(records), 'unresolved_queries': 1})
                diagnostic.write_table(tmp / diagnostic.UNRESOLVED, ('candidate', 'donor_gene'),
                                       [('no-result', donor)])
            else:
                diagnostic.write_table(tmp / diagnostic.detail_name('audit.tsv', diagnostics), diagnostic.AUDIT,
                    [diagnostic.audit_row(m) for m in records] + [diagnostic.unresolved_row('no-result', donor)])
                diagnostic.write_table(tmp / diagnostic.detail_name('quality_flags.tsv', diagnostics), diagnostic.QUALITY,
                    [(m['query'], '', m['status'], '', '', '', '', '', '', '') for m in records])
            (tmp / 'unknown.txt').write_text('complete original publication\n')
        rescue.stage(root, Path('rescued') / name, rescue.rescue_key(root, plan, name), build)
    return root, source, plan, rows


@pytest.mark.parametrize('completed', ['screened'], indirect=True)
def test_screened_replay_retains_reference_and_rechecks_admission(completed, tmp_path):
    previous, producer, old, _ = completed
    output = tmp_path / 'screened-replay'
    plan = replay.build_plan(previous, producer, output)
    assert plan['request']['rrna'] == old['request']['rrna']
    replay.prepare(output, plan, 2)
    directory = rescue.rescue(output, plan, 'Target_species', 2)
    assert len(list(store.iter_accepted_models(directory))) == 1
    assert json.loads((directory / 'rrna_candidates.json').read_text())['flagged'] == 0
    with pytest.raises(ValueError, match='genomewide'):
        replay.build_plan(previous, producer, tmp_path / 'forbidden', native_extension=True)
    native = importlib.import_module('rescue_native_genomewide')
    with pytest.raises(ValueError, match='genomewide rRNA'):
        native.build_plan(previous, tmp_path / 'no-archived-source')
    assert not (tmp_path / 'no-archived-source').exists()
    (previous / 'augmented').symlink_to(tmp_path / 'Target_species', target_is_directory=True)
    with pytest.raises(ValueError, match='Unsafe rRNA output'):
        rescue.load(previous)


@pytest.mark.parametrize('completed', ['legacy', 'full', 'summary'], indirect=True)
def test_standard_replay_reuses_evidence_rechecks_admission_and_retains_rejections(completed, tmp_path, monkeypatch):
    previous, producer, old, rows = completed
    before = {str(p): p.read_bytes() for p in previous.rglob('*') if p.is_file()}
    output = tmp_path / 'new-generation'
    plan = replay.build_plan(previous, producer, output)
    assert plan['request']['parameters'] == old['request']['parameters']
    replay.prepare(output, plan, 2)
    def forbidden(*args, **kwargs):
        raise AssertionError('Prediction/alignment must not run in admission replay')
    monkeypatch.setattr(rescue, 'search_intervals', forbidden)
    monkeypatch.setattr(rescue, 'run', forbidden)
    native = importlib.import_module('annevo_gene_models')
    monkeypatch.setattr(native, 'nominate', forbidden)
    validator, calls = rescue.validate_model, []
    def fresh(*args):
        calls.append(args[0]['query'])
        return validator(*args)
    monkeypatch.setattr(rescue, 'validate_model', fresh)
    result = rescue.rescue(output, plan, 'Target_species', 2)
    current = list(store.iter_models(result))
    assert current[0]['status'] == 'accepted' and current[0]['problems'] == []
    assert current[1] == rows[1]
    assert current[0]['unknown'] == rows[0]['unknown']
    assert calls == ['transfer']
    assert list(store.iter_accepted_models(result)) == [current[0]]
    diagnostic = rescue.rescue_diagnostics
    if (result / diagnostic.SUMMARY).exists():
        summary = json.loads((result / diagnostic.SUMMARY).read_text())
        assert summary['status_counts'] == {'accepted': 1, 'unresolved': 1}
        assert summary['reason_counts'] == {'internal_stop': 1}
        assert list(diagnostic.unresolved_rows(result))[0][0] == 'no-result'
        assert diagnostic.legacy_table(result, 'audit.tsv') is None
    else:
        with diagnostic.text_open(diagnostic.legacy_table(result, 'audit.tsv'), 'r') as stream:
            audit = stream.read().splitlines()
        assert audit[-1].startswith('no-result\t') and len(audit) == 4
    assert (result / 'unknown.txt').read_text() == 'complete original publication\n'
    proof = json.loads((result / 'admission_replay.json').read_text())
    assert proof['full_stream_verified'] and proof['admitted_cds_freshly_validated']
    assert proof['counts'] == {'raw_records': 2, 'admission_rechecked': 1, 'unchanged_strict_rejections': 1}
    assert {str(p): p.read_bytes() for p in previous.rglob('*') if p.is_file()} == before


def test_replay_refuses_a_corrupt_parallel_sidecar_copy(completed, tmp_path, monkeypatch):
    previous, producer, _old, _rows = completed
    output = tmp_path / 'new-generation'
    plan = replay.build_plan(previous, producer, output)
    replay.prepare(output, plan, 2)
    copyfileobj = replay.shutil.copyfileobj

    def corrupt(source, target, *args, **kwargs):
        copyfileobj(source, target, *args, **kwargs)
        if Path(source.name).name == 'unknown.txt':
            target.write(b'changed')

    monkeypatch.setattr(replay.shutil, 'copyfileobj', corrupt)
    with pytest.raises(ValueError, match='Admission sidecar changed during copying'):
        rescue.rescue(output, plan, 'Target_species', 4)
    assert not (output / 'rescued/Target_species').exists()


def test_parallel_prepare_can_resume_after_one_donor_copy_fails(completed, tmp_path, monkeypatch):
    previous, producer, _, _ = completed
    output = tmp_path / 'new-generation'
    plan = replay.build_plan(previous, producer, output)
    copy_verified = rescue.copy_verified_comparison
    target = output / 'prepared/Target_species/receipt.json'
    target_published = Event()
    stage = rescue.stage

    def fail_donor(source, destination, key, workers):
        if source.name == 'Relative_species':
            assert target_published.wait(timeout=30)
            raise OSError('failed donor copy')
        return copy_verified(source, destination, key, workers)

    def record_publication(root, relative, *args, **kwargs):
        directory = stage(root, relative, *args, **kwargs)
        if directory == target.parent:
            target_published.set()
        return directory

    with monkeypatch.context() as patch:
        patch.setattr(rescue, 'copy_verified_comparison', fail_donor)
        patch.setattr(rescue, 'stage', record_publication)
        with pytest.raises(OSError, match='failed donor copy'):
            replay.prepare(output, plan, 2)
    inode = target.stat().st_ino
    assert not (output / 'prepared/Relative_species').exists()
    assert not (output / 'synteny').exists()

    replay.prepare(output, plan, 2)
    assert target.stat().st_ino == inode
    assert (output / 'prepared/Relative_species/receipt.json').is_file()
    assert (output / 'synteny/comparison_000001/receipt.json').is_file()


@pytest.mark.parametrize('member', ['prepared', 'genome', 'producer', 'plan'])
def test_replay_checks_verified_inputs_after_hashing_outputs(completed, tmp_path, monkeypatch, member):
    previous, producer, _, _ = completed
    output = tmp_path / 'new-generation'
    plan = replay.build_plan(previous, producer, output)
    replay.prepare(output, plan, 2)
    if member == 'prepared':
        path = output / 'prepared/Target_species/genes.pep'
    elif member == 'genome':
        path = Path(plan['request']['sources']['Target_species']['genome'])
    elif member == 'producer':
        path = previous / 'rescued/Target_species/unknown.txt'
    else:
        path = output / 'plan.json'
    hash_outputs = rescue.hash_outputs

    def change_after_hashing(directory, **kwargs):
        hashes = hash_outputs(directory, **kwargs)
        with path.open('ab') as handle:
            handle.write(b'changed')
        return hashes

    monkeypatch.setattr(rescue, 'hash_outputs', change_after_hashing)
    with pytest.raises((ValueError, OSError), match='changed'):
        rescue.rescue(output, plan, 'Target_species', 2)
    assert not (output / 'rescued/Target_species').exists()


@pytest.mark.parametrize('fault', ['validator', 'raw-module', 'runtime', 'unbound-source', 'native-confirmation'])
def test_replay_abstains_when_reuse_contract_cannot_be_proven(completed, tmp_path, fault):
    previous, source, plan, _ = completed
    if fault == 'runtime':
        plan['request']['tools']['biopython'] = 'different'
    else:
        filename = {'validator': 'rescue_gene_models.py', 'raw-module': 'rescue_raw_validation.py',
                    'unbound-source': 'rescue_model_quality.py', 'native-confirmation': 'annevo_gene_models.py'}[fault]
        path = source / 'workflow/support' / filename
        old = path.read_text()
        if fault in {'validator', 'native-confirmation'}:
            name = 'validate_model' if fault == 'validator' else 'confirm_transferred_structure'
            old = old.replace('def ' + name + '(', 'def altered_' + name + '(')
        else:
            old += '\n# changed producer bytes\n'
        path.write_text(old)
        field = {**replay.MODULES, 'rescue_gene_models.py': 'implementation',
                 'annevo_gene_models.py': 'annevo_candidate_implementation'}[filename]
        if fault != 'unbound-source':
            plan['request']['tools'][field] = rescue.digest(path)
    with pytest.raises((ValueError, KeyError)):
        replay.prove_contract(plan, source)
    assert not (tmp_path / 'new').exists()


@pytest.mark.parametrize('fault', ['parameters', 'donors', 'profiles', 'raw-bytes', 'prepared-bytes', 'genome'])
def test_changed_inputs_or_frozen_scope_never_publish(completed, tmp_path, fault):
    previous, source, old, _ = completed
    output = tmp_path / 'new'
    plan = replay.build_plan(previous, source, output)
    if fault == 'parameters':
        plan['request']['parameters']['minimum_coverage'] = .1
    elif fault == 'donors':
        plan['donors']['Target_species'] = []
    elif fault == 'profiles':
        plan['request']['species_profiles'] = {'Target_species': {'minimum_coverage': .1}}
    elif fault == 'raw-bytes':
        path = previous / 'rescued/Target_species/model_store/bodies.sqlite'
        path.write_bytes(path.read_bytes() + b'bad')
    elif fault == 'prepared-bytes':
        path = previous / 'prepared/Target_species/genes.pep'
        path.write_text(path.read_text() + 'bad')
    else:
        path = Path(old['request']['sources']['Target_species']['genome'])
        path.write_text(path.read_text().replace('ATGAAATAA', 'ATGCCCTAA'))
    rescue.atomic_json(output / 'plan.json', plan)
    with pytest.raises((ValueError, OSError)):
        replay.prepare(output, plan, 1)
        rescue.rescue(output, plan, 'Target_species', 1)
    assert not (output / 'rescued/Target_species/receipt.json').exists()


def test_replay_requires_all_workers_and_new_output(completed, tmp_path):
    previous, source, _, _ = completed
    with pytest.raises(ValueError, match='new, disjoint'):
        replay.build_plan(previous, source, previous / 'child')
    (previous / 'rescued/Relative_species/receipt.json').unlink()
    with pytest.raises(ValueError, match='all completed'):
        replay.build_plan(previous, source, tmp_path / 'new')


def test_native_unconfirmed_and_structural_failures_are_not_cleared():
    for reason in ('annevo_unconfirmed_coding_structure', 'oriongeno_unconfirmed_coding_structure',
                   'frameshift', 'internal_stop', 'invalid_phase', 'assembly_gap_within_model_span'):
        row = {'problems': [reason, 'competing_new_models'], 'status': 'unresolved'}
        assert not replay.eligible(row)
        replay.reset_admission(row)
        assert row == {'problems': [reason]}


@pytest.mark.parametrize('completed', [None, 'donor-only'], indirect=True)
def test_standard_cli_owns_plan_import_worker_and_resume(completed, tmp_path):
    previous, source, _, _ = completed
    output = tmp_path / 'cli'
    command = [sys.executable, str(Path(rescue.__file__))]
    result = subprocess.check_output([*command, 'reclassify-plan', '--previous-output', str(previous),
                                      '--producer-source', str(source), '--output', str(output)], text=True)
    assert json.loads(result)['admission_replay'] is True
    subprocess.check_call([*command, 'reclassify-prepare', '--output', str(output), '--cpus', '2'])
    subprocess.check_call([*command, 'rescue', '--output', str(output), '--cpus', '2', '--task-index', '1'])
    worker = output / 'rescued/Target_species'
    before = {str(p): (p.stat().st_ino, p.read_bytes()) for p in worker.rglob('*') if p.is_file()}
    again = subprocess.check_output([*command, 'rescue', '--output', str(output), '--cpus', '2', '--task-index', '1'], text=True)
    assert 'Reused rescued/Target_species' in again
    assert {str(p): (p.stat().st_ino, p.read_bytes()) for p in worker.rglob('*') if p.is_file()} == before


def test_producer_source_change_during_contract_check_abstains(completed, monkeypatch):
    _, source, plan, _ = completed
    original = replay._definitions
    changed = False
    def replacing(path, names):
        nonlocal changed
        value = original(path, names)
        if not changed:
            changed = True
            target = source / 'workflow/support/rescue_raw_validation.py'
            target.write_text(target.read_text() + '\n# changed during proof\n')
        return value
    monkeypatch.setattr(replay, '_definitions', replacing)
    with pytest.raises(OSError, match='changed'):
        replay.prove_contract(plan, source)


def test_invalid_primary_cannot_survive_as_an_unselected_rejection(completed, tmp_path):
    previous, source, _, rows = completed
    worker = previous / 'rescued/Target_species'
    prior_receipt = json.loads((worker / 'receipt.json').read_text())
    shutil.rmtree(worker / 'model_store')
    records = copy.deepcopy(rows)
    records[1]['status'] = 'accepted'
    store.write_model_store(worker, records, codec='gzip')
    files = {str(p.relative_to(worker)): rescue.digest(p) for p in worker.rglob('*')
             if p.is_file() and p.name != 'receipt.json'}
    rescue.atomic_json(worker / 'receipt.json', {'key': prior_receipt['key'], 'files': files})
    output = tmp_path / 'new'
    plan = replay.build_plan(previous, source, output)
    replay.prepare(output, plan, 1)
    with pytest.raises(ValueError, match='Prior primary|Previous accepted'):
        rescue.rescue(output, plan, 'Target_species', 1)
    assert not (output / 'rescued/Target_species/receipt.json').exists()


@pytest.mark.parametrize('completed', ['separate-history'], indirect=True)
def test_separate_producer_annotation_source_is_bound_and_kept_across_replays(completed, tmp_path):
    previous, source, old, _ = completed
    output = tmp_path / 'new'
    plan = replay.build_plan(previous, source, output)
    parent = old['request']['integration_reclassification']['source_root']
    assert plan['request']['admission_cache']['annotation_history']['root'] == parent
    assert 'integration_reclassification' not in plan['request']
    replay.prepare(output, plan, 1)
    result = rescue.rescue(output, plan, 'Target_species', 1)
    primary, = store.iter_accepted_models(result)
    assert primary['retained_coding_path']['source_directory'] == parent + '/rescued/Target_species'
    assert primary['retained_coding_path']['history_depth'] == 1
    assert primary['retained_coding_path']['locus_model_ids'] == ['historical_primary']
    assert replay._legacy_annotation_history(plan) == plan['request']['admission_cache']['annotation_history']


@pytest.mark.parametrize('completed', ['separate-code'], indirect=True)
def test_separate_annotation_history_cannot_cross_genetic_code(completed, tmp_path):
    previous, source, _, _ = completed
    output = tmp_path / 'new'
    plan = replay.build_plan(previous, source, output)
    replay.prepare(output, plan, 1)
    with pytest.raises(ValueError, match='genome/code differs'):
        rescue.rescue(output, plan, 'Target_species', 1)
    assert not (output / 'rescued/Target_species/receipt.json').exists()


@pytest.mark.parametrize('completed', ['duplicate-history'], indirect=True)
def test_annotation_ancestor_already_in_prediction_history_is_not_read_twice(completed, tmp_path):
    previous, source, _, _ = completed
    output = tmp_path / 'new'
    plan = replay.build_plan(previous, source, output)
    replay.prepare(output, plan, 1)
    worker = rescue.rescue(output, plan, 'Target_species', 1)
    history = json.loads((worker / 'retained_annotation_sources.json').read_text())
    parent = plan['request']['admission_cache']['annotation_history']['root']
    rows = [row for row in history if row['directory'] == parent + '/rescued/Target_species' and row['status'] == 'verified']
    assert len(rows) == 1


def test_repair_replay_searches_only_missing_donor_windows(tmp_path, monkeypatch):
    worker, destination = tmp_path/'old', tmp_path/'replay'
    archive = worker/'model_repair_search'
    archive.mkdir(parents=True)
    rows = [dict(species='target',gene_id='gene',donor=name,query='q') for name in ('old','new')]
    (archive/'targets.json').write_text(json.dumps(rows[:1]))
    files = ['model_repair_search/'+leaf for leaf in ('targets.json',rescue.LOCAL_RECORDS,rescue.INTERVAL_ARCHIVE)]
    calls = []
    def cached(directory, targets, *args):
        calls.append(('reuse', [r['donor'] for r in targets]))
        return ['old']
    def project(tmp, targets, *args, archive_name):
        assert archive_name.parent == Path('model_repair_search')
        calls.append(('align', [r['donor'] for r in targets]))
        return ['new']
    monkeypatch.setattr(rescue,'replay_model_repair_search',cached)
    monkeypatch.setattr(rescue,'search_model_repair_targets',project)
    assert replay.replay_repair_targets(rescue,worker,files,destination,rows,[],None,{},None,1,{},1) == ['old','new']
    assert calls == [('reuse',['old']),('align',['new'])]


def test_replayed_merge_publication_keeps_each_search_origin(tmp_path):
    worker, destination = tmp_path / 'normal', tmp_path / 'replay'
    archive = worker / 'model_repair_search'
    archive.mkdir(parents=True)
    destination.mkdir()
    dna = 'ATG' + 'GCT' * 38 + 'TAA'
    genome = SimpleNamespace(fetch=lambda seqid, start, end: dna[start:end],
                             get_reference_length=lambda seqid: len(dna))
    proteins = {donor: {'q': 'M' + 'A' * 38} for donor in ('d1', 'd2')}
    existing = [dict(gene_id=g, seqid='c', strand='+', start=i, end=i+60, cds=[[i, i+60]])
                for g, i in [('a', 0), ('b', 60)]]
    ownership = rescue.OwnershipIndex(existing)
    ordinary = dict(species='target', gene_id='a', donor='d1', query='q', syntenic_locus='a')
    widened = dict(species='target', gene_id='a', donor='d1', query='q', architecture_owners=['a', 'b'])
    targets = [ordinary, widened, dict(widened, donor='d2')]
    queries = {str(i): dict(t, id=str(i), seqid='c', start=0, end=len(dna)) for i, t in enumerate(targets)}
    # The same donor and window can occur in two searches. Archived nomination flags are stale.
    rescue.atomic_json(archive / 'targets.json', [dict(q, ambiguous_projection=True) for q in queries.values()])
    with gzip.open(archive / rescue.LOCAL_RECORDS, 'wt') as stream:
        rescue.write_record(stream, rescue.local_record(1, ('c', 0, len(dna)), queries.values(), proteins, dna))
    gff = ''.join(f'##PAF\t{i}\t39\t0\t39\t+\tc\t120\t0\t117\t39\t39\t60\tcg:Z:39M\n'
                  f'c\ttest\tmRNA\t1\t120\t.\t+\t.\tID=m{i};Target={i} 1 39;Identity=1\n'
                  f'c\ttest\tCDS\t1\t120\t.\t+\t0\tParent=m{i}\n' for i in queries)
    with zipfile.ZipFile(archive / rescue.INTERVAL_ARCHIVE, 'w') as handle:
        handle.writestr('intervals/1/models.gff', gff)
    params = {'minimum_identity': .50, 'minimum_coverage': .70}
    normal = rescue.validate_model_repair_predictions(
        rescue.iter_miniprot(gff.splitlines()), queries, ownership, genome, 1, params)
    restored = replay.replay_repair_targets(rescue, worker, rescue.hash_outputs(worker), destination,
                                             targets[::-1], existing, ownership, proteins, genome, 1, params, 1)
    for directory, models in [(worker, normal), (destination, restored)]:
        rescue.publish_projections(directory, [], models, ownership, 'target', genome,
                                   {'genetic_code': 1, 'gff': 'unused'}, params, proteins, defaultdict(int))
    leaf = 'split_model_candidates.json'
    assert (worker / leaf).read_bytes() == (destination / leaf).read_bytes()
    row, = json.loads((destination / leaf).read_text())
    assert [(h['donor'], h['projection_origin']) for h in row['support']] == [
        ('d1', 'architecture'), ('d1', 'model_repair'), ('d2', 'architecture')]
    assert not any(h.get('ambiguous_projection') for h in row['support'])


@pytest.mark.parametrize('completed', ['pre-length-policy'], indirect=True)
def test_replay_of_pre_policy_evidence_applies_new_default(completed, tmp_path):
    previous, producer, old, rows = completed
    output = tmp_path / 'new-policy'
    plan = replay.build_plan(previous, producer, output)
    assert 'min_cds_nt' not in old['request']['parameters']
    assert plan['request']['parameters']['min_cds_nt'] == 93
    replay.prepare(output, plan, 1)
    worker = rescue.rescue(output, plan, 'Target_species', 1)
    current = list(store.iter_models(worker))
    assert current[0]['status'] == 'unresolved' and 'short_complete_cds' in current[0]['problems']
    assert current[1] == rows[1] and not list(store.iter_accepted_models(worker))
    decision, = rescue.table(worker / 'short_cds.tsv')
    assert decision['decision'] == 'withhold' and decision['cds_nt'] == '9'


@pytest.mark.parametrize('group', ['te_only', 'both', 'other_only', 'no_informative_hit'])
def test_protein_filter_replays_only_accepted_paths_and_preserves_inputs(completed, tmp_path, monkeypatch, group):
    policy = importlib.import_module('protein_evidence')
    previous, source, _, _ = completed
    baseline = tmp_path / 'baseline'
    plan = replay.build_plan(previous, source, baseline)
    replay.prepare(baseline, plan, 1)
    for species in plan['species']:
        rescue.rescue(baseline, plan, species, 1)
    worker = baseline / 'rescued/Target_species'
    primary, = store.iter_accepted_models(worker)
    before = rescue.hash_outputs(baseline)
    evidence = object.__new__(policy.ProteinEvidence)
    evidence.cpus = 1
    evidence.contract = {'schema': 1, 'test': group}
    evidence.check = lambda: None
    queries = []

    def search(proteins):
        proteins = list(proteins)
        queries.extend(proteins)
        return {p: {'swissprot': {'strong': group}, 'omamer': {'intact': True}} for p in proteins}

    def forbidden(*args, **kwargs):
        raise AssertionError('Protein filtering must not rerun predictions or raw validation')

    evidence.search = search
    monkeypatch.setattr(rescue, 'search_intervals', forbidden)
    monkeypatch.setattr(rescue, 'validate_model', forbidden)
    result = tmp_path / 'filtered'
    exported = policy.replay_rescue(baseline, result, evidence)
    assert json.loads((result / 'plan.json').read_text())['donors'] == plan['donors']
    filtered = result / 'rescued/Target_species'
    paths = list(store.iter_accepted_models(filtered))
    assert paths == ([] if group == 'te_only' else [primary])
    audit, = json.loads((filtered / 'protein_evidence.json').read_text())['paths']
    assert audit['admitted'] == (group != 'te_only')
    rows = list(store.iter_models(filtered))
    assert rows[1] == list(store.iter_models(worker))[1]
    assert rows[0]['problems'] == ([policy.TE_REASON] if group == 'te_only' else [])
    entry = next(row for row in rescue.table(exported / 'inputs.tsv') if row['species'] == 'Target_species')
    assert entry['original_cds'] == '1' and int(entry['rescued_models']) == len(paths)
    assert ('Target_species_g', 'ATGCCCTAA') in [(q, p) for q, _, p in rescue.fasta_records(Path(entry['cds']))]
    policy.replay_rescue(baseline, result, evidence)
    assert queries == ['MK'] and rescue.hash_outputs(baseline) == before
    evidence.contract = {'schema': 2}
    with pytest.raises(ValueError):
        policy.replay_rescue(baseline, result, evidence)


def test_protein_evidence_script_replays_short_paths_without_search(completed, tmp_path):
    """Exercise the documented commands in fresh interpreters, including worker imports."""
    previous, source, _, _ = completed
    baseline = tmp_path / 'baseline'
    plan = replay.build_plan(previous, source, baseline)
    replay.prepare(baseline, plan, 1)
    for species in plan['species']:
        rescue.rescue(baseline, plan, species, 1)
    before = rescue.hash_outputs(baseline)
    command = [sys.executable, SUPPORT / 'protein_evidence.py']
    for name in ('sp.pep', 'sp.mmseqs', 'sp.mmseqs.dbtype', 'meta.tsv', 'oma.h5'):
        (tmp_path / name).write_text('unused database\n')
    config = tmp_path / 'evidence.json'
    config.write_bytes(subprocess.check_output([
        *command, 'pin', '--swissprot-prefix', tmp_path / 'sp', '--swissprot-metadata', tmp_path / 'meta.tsv',
        '--omamer-db', tmp_path / 'oma.h5', '--cache', tmp_path / 'cache']))
    # No search is permitted. Only tool identity checks should run, even
    # in runtimes where OMAmer is unavailable on this architecture.
    for name in ('mmseqs', 'omamer'):
        tool = tmp_path / name
        tool.write_text('#!/bin/sh\n[ "$1" = version ] || exit 1\necho test\n')
        tool.chmod(0o700)
    metadata = tmp_path / 'omamer-0.dist-info'
    metadata.mkdir()
    (metadata / 'METADATA').write_text('Name: omamer\nVersion: 0\n')
    env = dict(os.environ, PATH=str(tmp_path) + os.pathsep + os.environ['PATH'],
               PYTHONPATH=str(tmp_path) + os.pathsep + os.environ.get('PYTHONPATH', ''))
    output = tmp_path / 'filtered'
    run = [*command, 'rescue', '--previous-output', baseline, '--output', output, '--protein-evidence', config]
    for unique in (1, 0):
        result = json.loads(subprocess.check_output(run, env=env, text=True).splitlines()[-1])
        assert result['counts'] == dict(batch_unique=unique, omamer_searched=0, swissprot_searched=0)
        assert (Path(result['augmented']) / 'inputs.tsv').is_file()
    worker = output / 'rescued/Target_species'
    row, = json.loads((worker / 'protein_evidence.json').read_text())['paths']
    assert row['reason'] == 'too_short' and row['admitted'] and not row['withhold']
    assert row['evidence']['length'] == 2 and row['evidence']['swissprot']['group'] == 'not_assessed'
    assert list(store.iter_accepted_models(worker)) == list(store.iter_accepted_models(baseline / 'rescued/Target_species'))
    assert rescue.hash_outputs(baseline) == before
