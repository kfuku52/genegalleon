"""Frozen per-species handoff, native provenance and CPU-only completeness gates."""
import csv
import gzip
import hashlib
import http.server
import importlib
import json
import re
import shutil
import subprocess
import sys
import threading
from pathlib import Path

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / 'support'
sys.path.insert(0, str(SUPPORT))
cohort = importlib.import_module('genome_annotation_cohort')
provenance = importlib.import_module('artifact_provenance')


def fixture(tmp_path):
    project = tmp_path.resolve()
    for directory in ('work', 'assets', 'runtime'):
        (project / directory).mkdir()
    (project / 'image.sif').write_bytes(b'fixture')
    genome = project / 'source.fa'
    genome.write_text('>contig\nATGAAATAA\n')
    member = dict(task=1, species='Plant_one', filename='Plant_one.genome.fa',
                  source=dict(local_path=str(genome), sha256=cohort.file_sha(genome)))
    manifest = dict(schema_version=1, busco_lineage='embryophyta_odb12',
                    project_root=str(project), work_root=str(project / 'work'),
                    downloads_root=str(project / 'assets'), runtime_root=str(project / 'runtime'),
                    image_path=str(project / 'image.sif'), members=[member])
    workspace = project / 'work/Plant_one'
    workspace.mkdir()
    return manifest, member, workspace


def record(path, workspace, step, inputs, outputs, parameters=None):
    logical = workspace / 'output/.gg_global_artifacts'
    payload = dict(schema_version=1, step=step, family_id='Plant_one',
                   inputs=provenance.describe_paths(inputs, logical, workspace),
                   outputs=provenance.describe_paths(outputs, logical, workspace),
                   optional_outputs=[], parameters=parameters or {})
    cohort.atomic_json(path, payload)


@pytest.mark.parametrize('damage', ['none', 'genome', 'gff', 'receipt', 'runner', 'species', 'path', 'failed'])
def test_cpu_format_reuse_audits_original_prediction_without_gpu(tmp_path, monkeypatch, damage):
    from oriongeno_prediction_reuse import verify

    manifest, member, workspace = fixture(tmp_path)
    cohort.acquire(manifest, member, workspace)
    genome = workspace / 'input/species_genome/Plant_one.genome.fa'
    root = workspace / 'output/genome_prediction/oriongeno/Plant_one'
    root.mkdir(parents=True)
    gff, receipt, runner = root / 'Plant_one.gff3', root / 'native_prediction.json', tmp_path / 'runner.py'
    gff.write_text('saved GPU prediction')
    receipt.write_text(json.dumps(dict(kind='genegalleon-oriongeno-native-prediction',
        native_returncode=1 if damage == 'failed' else 0)))
    runner.write_text('original runtime')
    proof = root / 'prediction.provenance.json'
    record(proof, workspace, 'genome_annotation_oriongeno_prediction',
        [('genome', str(genome)), ('runner', str(runner))],
        [('gff', str(gff)), ('native_receipt', str(receipt))], {'threads': '8'})
    before = proof.read_bytes()
    if damage in ('genome', 'gff', 'receipt', 'runner'):
        {'genome': genome, 'gff': gff, 'receipt': receipt, 'runner': runner}[damage].write_text('changed')
    if damage == 'species':
        value = json.loads(before)
        value['family_id'] = 'Other_species'
        proof.write_text(json.dumps(value))
    monkeypatch.delenv('CUDA_VISIBLE_DEVICES', raising=False)
    arguments = (workspace, 'Plant_one', genome, gff if damage != 'path' else runner, receipt, SUPPORT)
    if damage == 'none':
        assert verify(*arguments) == dict(verified=True, species='Plant_one', prediction_reused=True, original_threads='8')
        assert proof.read_bytes() == before
        assert gff.read_text() == 'saved GPU prediction'
    else:
        with pytest.raises(ValueError):
            verify(*arguments)


def prediction(workspace, cds_name='Plant_one.cds.fa', genome_filename='Plant_one.genome.fa'):
    root = workspace / 'output/genome_prediction/oriongeno/Plant_one'
    formatted = root / 'formatted/generation'
    for role in ('cds', 'gff', 'genome'):
        directory = formatted / ('species_' + role)
        directory.mkdir(parents=True)
        filename = {'gff': 'Plant_one.gff3', 'cds': cds_name, 'genome': 'Plant_one.genome.fa'}[role]
        (directory / filename).write_text('formatted fixture ' + role)
        (directory / (filename + '.audit.json')).write_text('formatter audit fixture')
    gff = root / 'Plant_one.gff3'
    gff.write_text('native fixture')
    genome = workspace / 'input/species_genome' / genome_filename
    record(root / 'prediction.provenance.json', workspace, 'genome_annotation_oriongeno_prediction',
           [('genome', str(genome))], [('gff', str(gff))])
    record(root / 'format.provenance.json', workspace, 'genome_annotation_oriongeno_format',
           [('genome', str(genome)), ('gff', str(gff))], [('formatted', str(formatted))])
    return root


def owning_release(manifest, name):
    from test_gg_util_paths import _canonical_sha256, _write_runtime_release_contract

    prefix = 'acquisition_' if name == 'gg_input_generation' else ''
    root = Path(manifest['project_root']) / (prefix + 'runtime')
    _write_runtime_release_contract(root, name)
    path = root / '.kfauto-release.json'
    value = json.loads(path.read_text())
    value['project_root'] = manifest['project_root']
    value['contract_sha256'] = _canonical_sha256({k: v for k, v in value.items() if k != 'contract_sha256'})
    path.write_text(json.dumps(value))
    manifest[prefix + 'runtime_root'] = str(root)
    manifest[prefix + 'runtime_manifest_sha256'] = cohort.file_sha(path)
    return root


@pytest.mark.parametrize('damage', ['none', 'digest', 'phase', 'workflow', 'missing'])
def test_acquisition_override_preserves_frozen_manifest_and_prediction_runtime(tmp_path, damage):
    manifest, _, _ = fixture(tmp_path)
    updated = dict(manifest)
    root = owning_release(updated, 'gg_input_generation')
    if damage == 'workflow':
        root = owning_release(updated, 'gg_genome_annotation')
    digest = cohort.file_sha(root / '.kfauto-release.json')
    before = json.dumps(manifest, sort_keys=True)
    if damage == 'none':
        result = cohort.acquisition_runtime(manifest, 'acquire', root, digest)
        assert result['acquisition_runtime_root'] == str(root)
        assert result['runtime_root'] == manifest['runtime_root']
        assert result['members'] == manifest['members']
        assert json.dumps(manifest, sort_keys=True) == before
    else:
        with pytest.raises(ValueError):
            cohort.acquisition_runtime(manifest, 'predict' if damage == 'phase' else 'acquire', root,
                None if damage == 'missing' else '0' * 64 if damage == 'digest' else digest)


@pytest.mark.parametrize('phase', ['predict', 'busco', 'format'])
@pytest.mark.parametrize('damage', ['none', 'digest', 'phase', 'workflow', 'missing', 'contract'])
def test_annotation_override_keeps_frozen_inputs_workspace_and_acquisition(tmp_path, phase, damage):
    manifest, _, _ = fixture(tmp_path)
    manifest.update(acquisition_runtime_root='retained-acquisition', acquisition_runtime_manifest_sha256='a' * 64)
    updated = dict(manifest)
    root = owning_release(updated, 'gg_input_generation' if damage == 'workflow' else 'gg_genome_annotation')
    path = root / '.kfauto-release.json'
    if damage == 'contract':
        value = json.loads(path.read_text())
        value['project_root'] = '/another-project'
        path.write_text(json.dumps(value))
    digest = cohort.file_sha(path)
    before = json.dumps(manifest, sort_keys=True)
    if damage == 'none':
        result = cohort.annotation_runtime(manifest, phase, root, digest)
        assert result['runtime_root'] == str(root)
        assert result['runtime_manifest_sha256'] == digest
        for key in ('members', 'work_root', 'downloads_root', 'busco_lineage', 'image_path',
                    'acquisition_runtime_root', 'acquisition_runtime_manifest_sha256'):
            assert result[key] == manifest[key]
        assert json.dumps(manifest, sort_keys=True) == before
    else:
        with pytest.raises(ValueError):
            cohort.annotation_runtime(manifest, 'acquire' if damage == 'phase' else phase, root,
                None if damage == 'missing' else '0' * 64 if damage == 'digest' else digest)


@pytest.mark.parametrize('name', ['gg_input_generation', 'gg_genome_annotation', 'gg_transcriptome_generation'])
@pytest.mark.parametrize('bare_host_path', [False, True])
def test_dispatch_passes_the_owning_snapshot_through_real_bootstrap(tmp_path, monkeypatch, name, bare_host_path):
    manifest, _, workspace = fixture(tmp_path)
    owning_release(manifest, 'gg_genome_annotation')
    root = owning_release(manifest, name)
    if bare_host_path:
        binaries = tmp_path / 'host-bin'
        binaries.mkdir()
        (binaries / 'bash').symlink_to(shutil.which('bash'))
        monkeypatch.setenv('PATH', str(binaries))
        assert shutil.which('python') is None
    monkeypatch.setenv('KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256', '0' * 64)
    env = cohort.environment(manifest, workspace)
    assert 'KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256' not in env
    original_run = subprocess.run
    calls = []
    aliases = []
    def boundary(argv, *, cwd, env, check):
        assert cwd == root and argv == ['bash', str(root / 'workflow' / (name + '_entrypoint.sh'))]
        assert env['KFAUTO_RUNTIME_RELEASE_ROOT'] == str(root)
        alias = Path(shutil.which('python', path=env['PATH']))
        assert alias.parent.name.startswith('.gg-host-python-')
        probe = original_run([str(alias), '-c', 'import sys; print(sys.executable)'],
                             env=env, check=True, capture_output=True, text=True)
        assert probe.stdout.strip() == sys.executable
        aliases.append(alias)
        command = ('source "$1"; gg_validate_explicit_runtime_release "$KFAUTO_RUNTIME_RELEASE_ROOT" '
                   '"$2" "$1" "$KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256"')
        result = original_run(['bash', '-c', command, 'bootstrap',
            str(root / 'workflow/support/gg_entrypoint_bootstrap.sh'), name], env=env, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == str(root / 'workflow')
        calls.append(argv)
    monkeypatch.setattr(cohort.subprocess, 'run', boundary)
    cohort.entrypoint(manifest, name, env)
    assert len(calls) == 1
    assert all(not alias.parent.exists() for alias in aliases)


@pytest.mark.parametrize('damage', ['digest', 'workflow', 'source_file'])
def test_changed_owning_runtime_cannot_enter_a_native_stage(tmp_path, monkeypatch, damage):
    manifest, _, workspace = fixture(tmp_path)
    root = owning_release(manifest, 'gg_genome_annotation')
    if damage == 'digest':
        manifest['runtime_manifest_sha256'] = '0' * 64
    elif damage == 'workflow':
        manifest['acquisition_runtime_root'] = str(root)
        manifest['acquisition_runtime_manifest_sha256'] = manifest['runtime_manifest_sha256']
    else:
        (root / 'workflow/core/gg_genome_annotation_core.sh').write_text('changed')
    original_run = subprocess.run
    def boundary(argv, *, cwd, env, check):
        command = ('source "$1"; gg_validate_explicit_runtime_release "$KFAUTO_RUNTIME_RELEASE_ROOT" '
                   'gg_genome_annotation "$1" "$KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256"')
        result = original_run(['bash', '-c', command, 'bootstrap',
            str(root / 'workflow/support/gg_entrypoint_bootstrap.sh')], env=env, capture_output=True, text=True)
        assert result.returncode != 0 and 'file changed' in result.stderr
        raise ValueError('Real bootstrap rejected changed source')
    monkeypatch.setattr(cohort.subprocess, 'run', boundary)
    with pytest.raises(ValueError):
        cohort.entrypoint(manifest, 'gg_input_generation' if damage == 'workflow' else 'gg_genome_annotation',
                          cohort.environment(manifest, workspace))
    assert not list(workspace.glob('.gg-host-python-*'))


def test_unique_frozen_membership_and_exact_lineage(tmp_path):
    manifest, member, _ = fixture(tmp_path)
    assert cohort.select(manifest, 1) == member
    for bad in ({'busco_lineage': 'eukaryota_odb12'}, {'members': [member, member]},
                {'members': [{**member, 'task': 2}]}, {'members': [{**member, 'species': '../escape'}]},
                {'members': [{**member, 'filename': 'Other.genome.fa'}]},
                {'members': [{**member, 'annotation_species': '../escape'}]},
                {'members': [{**member, 'annotation_species': None}]}):
        with pytest.raises(ValueError):
            cohort.select({**manifest, **bad}, 1)
    with pytest.raises(ValueError):
        cohort.select(manifest, 2)


@pytest.mark.parametrize('name,expected', [
    ('Plant_one.cds.fa', True), ('Plant_one.cds.fa.gz', True), ('Plant_one.FASTA', True),
    ('Plant_one_gff3.derived.cds.fa.gz', True),
    ('Plant_one_gff3.derived.cds.fa.gz.cds-normalisation.json', False),
    ('Plant_one_two_gff3.derived.cds.fa.gz', False),
    ('Plant_one.extra.cds.fa', False), ('Plant_one_two.cds.fa', False),
    ('Other_species.cds.fa', False), ('Plant_one.cds.fa.audit.json', False),
])
def test_cohort_uses_the_entire_frozen_id_for_cds_handoffs(name, expected):
    assert cohort.matches_formatted_cds(name, 'Plant_one') is expected
    assert cohort.matches_formatted_cds('Oryza_sativa_Indica_Group.cds.fa.gz',
                                       'Oryza_sativa_Indica_Group')


def test_annotation_phases_bound_every_public_run_flag():
    entrypoint = (SUPPORT.parent / 'gg_genome_annotation_entrypoint.sh').read_text()
    declared = {name.upper() for name in re.findall(r'^(run_[a-z0-9_]+)=', entrypoint, re.MULTILINE)}
    assert {'RUN_' + name for name in cohort.ANNOTATION_RUN_FLAGS} == declared


def test_phase_environment_does_not_enable_inherited_debug_steps(tmp_path, monkeypatch):
    manifest, _, workspace = fixture(tmp_path)
    monkeypatch.setenv('gg_debug_mode', '1')
    env = cohort.environment(manifest, workspace)
    result = subprocess.run(['bash', '-c', 'source "$1"; run_busco_cds=0; '
                             'enable_all_run_flags_for_debug_mode; printf "%s" "$run_busco_cds"',
                             'debug', str(SUPPORT / 'gg_util/08_execution_reporting.sh')],
                            env=env, check=True, capture_output=True, text=True)
    assert result.stdout == '0'


def test_local_acquisition_is_physical_reusable_and_hash_bound(tmp_path):
    manifest, member, workspace = fixture(tmp_path)
    cohort.acquire(manifest, member, workspace)
    target = workspace / 'input/species_genome/Plant_one.genome.fa'
    source = Path(member['source']['local_path'])
    original = source.read_bytes()
    assert target.read_bytes() == original and not target.samefile(source)
    assert not target.is_symlink()
    first = (workspace / 'genome.acquired.json').read_bytes()
    before = target.stat()
    cohort.acquire(manifest, member, workspace)
    assert first == (workspace / 'genome.acquired.json').read_bytes()
    after = target.stat()
    assert (after.st_ino, after.st_ctime_ns, after.st_mtime_ns, after.st_size) == (
        before.st_ino, before.st_ctime_ns, before.st_mtime_ns, before.st_size)
    Path(member['source']['local_path']).write_text('changed')
    assert target.read_bytes() == original
    with pytest.raises(ValueError, match='changed'):
        cohort.acquire(manifest, member, workspace)


def test_acquisition_preserves_an_active_source_verification(tmp_path):
    from input_generation_array_state import FreshDigestBatch

    manifest, member, workspace = fixture(tmp_path)
    source = Path(member['source']['local_path'])
    before = source.stat()
    proof = FreshDigestBatch()
    proof.read([source])
    cohort.acquire(manifest, member, workspace)
    proof.check()
    after = source.stat()
    assert (after.st_ino, after.st_ctime_ns, after.st_nlink) == (before.st_ino, before.st_ctime_ns, before.st_nlink)
    target = workspace / 'input/species_genome/Plant_one.genome.fa'
    assert target.read_bytes() == source.read_bytes()
    assert not target.samefile(source)


@pytest.mark.parametrize('failure', ['copy_error', 'changed_copy', 'occupied', 'symlink'])
def test_acquisition_never_publishes_partial_or_overwrites_existing_input(tmp_path, monkeypatch, failure):
    manifest, member, workspace = fixture(tmp_path)
    source = Path(member['source']['local_path'])
    original = source.read_bytes()
    target = workspace / 'input/species_genome/Plant_one.genome.fa'
    target.parent.mkdir(parents=True)
    if failure == 'occupied':
        target.write_bytes(b'other')
    elif failure == 'symlink':
        target.symlink_to(source)
    else:
        def damaged(inp, out, length):
            out.write(b'partial')
            if failure == 'copy_error':
                raise OSError('copy failed')
        monkeypatch.setattr(cohort.shutil, 'copyfileobj', damaged)
    with pytest.raises((ValueError, OSError)):
        cohort.acquire(manifest, member, workspace)
    assert source.read_bytes() == original
    assert not (workspace / 'genome.acquired.json').exists()
    assert not list(target.parent.glob('.cohort-input-*'))
    if failure == 'occupied':
        assert target.read_bytes() == b'other'
    elif failure == 'symlink':
        assert target.is_symlink()
    else:
        assert not target.exists()


@pytest.mark.parametrize('bad_digest', ['md5', 'sha256'])
def test_public_acquisition_calls_native_download_only_and_rejects_bad_digest(tmp_path, monkeypatch, bad_digest):
    manifest, _, workspace = fixture(tmp_path)
    payload = b'download fixture'
    checksums = dict(md5=hashlib.md5(payload, usedforsecurity=False).hexdigest(),
                     sha256=hashlib.sha256(payload).hexdigest())
    checksums[bad_digest] = '0' * len(checksums[bad_digest])
    member = dict(task=1, species='Plant_one', filename='Plant_one.genome.fa',
                  source=dict(url='https://example.invalid/genome.fa', **checksums))
    calls = []
    def native(manifest, name, env):
        calls.append((name, env))
        rows = list(csv.DictReader(open(env['GG_INPUT_DOWNLOAD_MANIFEST']), delimiter='\t'))
        assert rows == [dict(provider='direct', id='Plant_one', species_key='Plant_one',
                             genome_url=member['source']['url'], genome_filename=member['filename'], genome_archive_member='')]
        root = cohort.provider_raw_dir('direct', workspace / 'raw', member['species'])
        root.mkdir(parents=True)
        (root / member['filename']).write_bytes(payload)
    monkeypatch.setattr(cohort, 'entrypoint', native)
    with pytest.raises(ValueError, match='published MD5' if bad_digest == 'md5' else 'changed'):
        cohort.acquire(manifest, member, workspace)
    assert not (workspace / 'genome.acquired.json').exists()
    assert not (workspace / 'input/species_genome/Plant_one.genome.fa').exists()
    assert calls[0][0] == 'gg_input_generation'
    assert calls[0][1]['GG_INPUT_DOWNLOAD_ONLY'] == '1'
    assert calls[0][1]['GG_INPUT_RUN_SPECIES_BUSCO'] == '0'


@pytest.mark.parametrize('published_md5', [False, True])
def test_native_public_download_and_warm_reuse_preserve_genome_bytes(tmp_path, monkeypatch, published_md5):
    manifest, member, workspace = fixture(tmp_path)
    data = b'>contig\nATGAAATAA\n'
    requests = []
    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            requests.append(self.path)
            self.send_response(200)
            self.send_header('Content-Length', str(len(data)))
            self.end_headers()
            self.wfile.write(data)

        def log_message(self, *args):
            pass
    server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    member['source'] = dict(url=f'http://127.0.0.1:{server.server_port}/genome.fa')
    if published_md5:
        member['source']['md5'] = hashlib.md5(data, usedforsecurity=False).hexdigest()
    def native(manifest, name, env):
        subprocess.run([sys.executable, str(SUPPORT / 'format_species_inputs.py'), '--provider', 'direct',
                        '--download-only', '--download-manifest', env['GG_INPUT_DOWNLOAD_MANIFEST'],
                        '--resolved-manifest-output', str(workspace / 'resolved.tsv'),
                        '--download-dir', env['GG_INPUT_DOWNLOAD_DIR'], '--jobs', '1'], env=env, check=True)
    monkeypatch.setattr(cohort, 'entrypoint', native)
    try:
        cohort.acquire(manifest, member, workspace)
        first = (workspace / 'genome.acquired.json').read_bytes()
        assert json.loads(first)['sha256'] == hashlib.sha256(data).hexdigest()
        count = len(requests)
        cohort.acquire(manifest, member, workspace)
        assert first == (workspace / 'genome.acquired.json').read_bytes()
        assert len(requests) == count == 1
        assert (workspace / 'input/species_genome/Plant_one.genome.fa').read_bytes() == data
    finally:
        server.shutdown()
        thread.join()


@pytest.mark.parametrize('damage', ['missing', 'changed', 'formatted_gff', 'formatted_genome', 'wrong_lineage', 'none'])
def test_busco_requires_current_native_prediction_and_successful_native_proof(tmp_path, monkeypatch, damage):
    manifest, member, workspace = fixture(tmp_path)
    cohort.acquire(manifest, member, workspace)
    cds_name = 'Plant_one_gff3.derived.cds.fa.gz'
    root = prediction(workspace, cds_name)
    calls = []
    def native(manifest, name, env):
        calls.append(env)
        assert env['GG_COMMON_REPRESENTATIVE_INPUTS'] == ''
        assert env['GG_GENOME_ANNOTATION_REPRESENTATIVE_INPUTS'] == ''
        assert all(env['GG_GENOME_ANNOTATION_RUN_' + flag] == ('1' if flag == 'BUSCO_CDS' else '0')
                   for flag in cohort.ANNOTATION_RUN_FLAGS)
        assert env['GG_GENOME_ANNOTATION_GENOME_ANNOTATION_BACKEND'] == 'none'
        assert env['GG_GENOME_ANNOTATION_RUN_BUSCO_CDS'] == '1'
        assert env['GG_GENOME_ANNOTATION_RUN_PARALOG_KS'] == '0'
        assert env['GG_COMMON_BUSCO_LINEAGE'] == 'embryophyta_odb12'
        assert Path(env['gg_workspace_dir']) == workspace / 'busco'
        assert env['GG_ARRAY_TASK_ID'] == '1'
        inputs = workspace / 'busco/input'
        assert {p.name for p in inputs.iterdir()} == {'species_cds'}
        assert (inputs / 'species_cds' / cds_name).read_bytes() == (
            root / 'formatted/generation/species_cds' / cds_name).read_bytes()
        if damage in {'wrong_lineage', 'none'}:
            phase_workspace = workspace / 'busco'
            output = phase_workspace / 'output/short.txt'
            output.parent.mkdir(parents=True)
            output.write_text('BUSCO fixture')
            record(phase_workspace / 'output/artifact_provenance/genome_annotation/Plant_one.busco_cds.json',
                   phase_workspace, 'genome_annotation_busco_cds', [], [('short_summary', str(output))],
                   {'lineage': 'eukaryota_odb12' if damage == 'wrong_lineage' else 'embryophyta_odb12'})
    monkeypatch.setattr(cohort, 'entrypoint', native)
    if damage == 'changed':
        (root / 'Plant_one.gff3').write_text('tampered')
    elif damage in {'formatted_gff', 'formatted_genome'}:
        role = damage.removeprefix('formatted_')
        path = root / 'formatted/generation' / ('species_' + role)
        next(p for p in path.iterdir() if not p.name.endswith('.json')).write_text('tampered')
    if damage == 'none':
        cohort.annotate(manifest, member, workspace, 'busco')
    else:
        with pytest.raises((ValueError, FileNotFoundError, provenance.ProvenanceError)):
            cohort.annotate(manifest, member, workspace, 'busco')
    assert bool(calls) == (damage not in {'changed', 'formatted_gff', 'formatted_genome'})


def test_same_species_samples_keep_separate_annotation_and_busco_artifacts(tmp_path, monkeypatch):
    manifest, member, _ = fixture(tmp_path)
    members = []
    for task in (1, 2):
        sample = f'Plant_one_sample{task}'
        source = tmp_path / f'{sample}.fa'
        source.write_text(f'>contig_{task}\nATGAAATAA\n')
        members.append(dict(member, task=task, species=sample, annotation_species='Plant_one',
                            filename=f'{sample}.genome.fa',
                            source=dict(local_path=str(source), sha256=cohort.file_sha(source))))
    manifest['members'] = members
    manifest['prediction_support_root'] = str(SUPPORT)
    calls = []

    def native(_, name, env):
        assert name == 'gg_genome_annotation'
        assert env['GG_GENOME_ANNOTATION_EXPECTED_ANNOTATION_SPECIES'] == 'Plant_one'
        phase_workspace = Path(env['gg_workspace_dir'])
        if env['GG_GENOME_ANNOTATION_RUN_BUSCO_CDS'] == '1':
            assert (phase_workspace / 'input/species_cds/Plant_one.cds.fa').read_text() == 'formatted fixture cds'
            summary = phase_workspace / 'output/short.txt'
            summary.parent.mkdir()
            summary.write_text(phase_workspace.parent.name)
            record(phase_workspace / 'output/artifact_provenance/genome_annotation/Plant_one.busco_cds.json',
                   phase_workspace, 'genome_annotation_busco_cds', [], [('short_summary', str(summary))],
                   {'lineage': manifest['busco_lineage']})
            calls.append((phase_workspace, 'busco'))
        else:
            mode = env['GG_GENOME_ANNOTATION_ORIONGENO_PREDICTION_MODE']
            if mode == 'predict':
                prediction(phase_workspace, genome_filename=phase_workspace.name + '.genome.fa')
            calls.append((phase_workspace, mode))

    monkeypatch.setattr(cohort, 'entrypoint', native)
    for task in (1, 2):
        selected = cohort.select(manifest, task)
        workspace = Path(manifest['work_root']) / selected['species']
        workspace.mkdir()
        cohort.acquire(manifest, selected, workspace)
        assert json.loads((workspace / 'genome.acquired.json').read_text())['species'] == selected['species']
        for phase in ('predict', 'format', 'busco'):
            cohort.annotate(manifest, selected, workspace, phase)
        assert calls[-3:] == [(workspace, 'predict'), (workspace, 'reuse'), (workspace / 'busco', 'busco')]
        assert (workspace / 'busco/output/short.txt').read_text() == selected['species']
    assert len(calls) == 6


def test_wrong_manifest_hash_rejected_without_creating_workspaces(tmp_path):
    manifest, _, workspace = fixture(tmp_path)
    path = tmp_path / 'cohort.json'
    path.write_text(json.dumps(manifest))
    workspace.rmdir()
    result = subprocess.run([sys.executable, str(SUPPORT / 'genome_annotation_cohort.py'), '--manifest', str(path),
                             '--manifest-sha256', '0' * 64, '--phase', 'acquire', '--task', '1'], capture_output=True, text=True)
    assert result.returncode != 0
    assert 'manifest changed' in result.stderr
    assert not workspace.exists()


def test_local_acquisition_cli_needs_only_the_host_standard_library(tmp_path):
    manifest, member, workspace = fixture(tmp_path)
    manifest['image_sha256'] = cohort.file_sha(Path(manifest['image_path']))
    path = tmp_path / 'cohort.json'
    path.write_text(json.dumps(manifest))
    result = subprocess.run([sys.executable, '-S', '-B', str(SUPPORT / 'genome_annotation_cohort.py'),
        '--manifest', str(path), '--manifest-sha256', cohort.file_sha(path), '--task', '1', '--phase', 'acquire'],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert (workspace / 'input/species_genome/Plant_one.genome.fa').read_bytes() == Path(member['source']['local_path']).read_bytes()


def test_provider_path_primitive_preserves_the_existing_public_export():
    import format_species_common
    from format_species_providers.common import provider_raw_dir
    assert provider_raw_dir is format_species_common.provider_raw_dir


@pytest.mark.parametrize('compressed', [False, True])
def test_acquisition_repairs_only_line_breaks_and_reuses_the_verified_copy(tmp_path, monkeypatch, compressed):
    from genome_sequence_identity import genome_sequence_digest

    manifest, member, workspace = fixture(tmp_path)
    source = Path(member['source']['local_path'])
    raw = b'>000001F\r\n' + b'ACGT' * 400_000 + b'>000002F\r\nATG\r\n'
    original = gzip.compress(raw) if compressed else raw
    if compressed:
        member['filename'] += '.gz'
    source.write_bytes(original)
    member['source']['sha256'] = cohort.file_sha(source)
    target = workspace / 'input/species_genome' / member['filename']
    cohort.acquire(manifest, member, workspace)
    output = gzip.decompress(target.read_bytes()) if compressed else target.read_bytes()
    assert output == raw.replace(b'>000002F', b'\n>000002F')
    assert source.read_bytes() == original
    lengths = {}
    genome_sequence_digest(target, contig_lengths=lengths)
    assert lengths == {'000001F': 1_600_000, '000002F': 3}
    receipt_path = workspace / 'genome.acquired.json'
    receipt = receipt_path.read_bytes()
    parsed = json.loads(receipt)
    assert parsed['sha256'] == cohort.file_sha(target)
    proof = parsed['fasta_boundary_repair']
    assert proof['source_sha256'] == cohort.file_sha(source)
    assert proof['output_sha256'] == cohort.file_sha(target)
    assert proof['insertions'] == [
        dict(character_offset=raw.index(b'>000002F'), previous_contig='000001F', contig='000002F')]
    assert target.stat().st_mode & 0o077 == 0

    inode = target.stat().st_ino
    with monkeypatch.context() as patch:
        patch.setattr(cohort, 'repair_bound_genome', lambda _: pytest.fail('verified result was rescanned'))
        cohort.acquire(manifest, member, workspace)
    assert target.stat().st_ino == inode
    receipt_path.unlink()
    cohort.acquire(manifest, member, workspace)
    assert receipt_path.read_bytes() == receipt
    assert target.stat().st_ino == inode


@pytest.mark.parametrize('payload, repair_error', [
    (b'>000001F\nACGT>INVALID\nATG\n', 'Ambiguous inline'),
    (b'>000001F\nACGT>000002F\nATX\n', 'Invalid DNA'),
])
def test_failed_structural_repair_has_no_published_input(tmp_path, payload, repair_error):
    manifest, member, workspace = fixture(tmp_path)
    source = Path(member['source']['local_path'])
    source.write_bytes(payload)
    member['source']['sha256'] = cohort.file_sha(source)
    with pytest.raises(ValueError, match=repair_error):
        cohort.acquire(manifest, member, workspace)
    assert source.read_bytes() == payload
    assert not (workspace / 'genome.acquired.json').exists()
    assert not any((workspace / 'input/species_genome').iterdir())


def test_normal_header_description_is_not_an_inline_header(tmp_path, monkeypatch):
    import genome_fasta_repair

    manifest, member, workspace = fixture(tmp_path)
    # Force a normal description to cross read blocks.
    monkeypatch.setattr(genome_fasta_repair, 'BLOCK_SIZE', 7)
    source = Path(member['source']['local_path'])
    header = b'>ctg000001 annotation contains > reference\r\n'
    ordinary = header + b'ACGT\r\n>ctg000002 annotation: >\r\nATG\r\n'
    source.write_bytes(ordinary)
    member['source']['sha256'] = cohort.file_sha(source)
    cohort.acquire(manifest, member, workspace)
    target = workspace / 'input/species_genome' / member['filename']
    assert target.read_bytes() == ordinary
    assert 'fasta_boundary_repair' not in json.loads((workspace / 'genome.acquired.json').read_text())


def test_acquisition_repairs_multiple_boundaries_and_records_original_offsets(tmp_path):
    manifest, member, workspace = fixture(tmp_path)
    source = Path(member['source']['local_path'])
    payload = b'>ctg000001\r\nAAA>ctg000002\r\nATG>ctg000003\r\nCCC\r\n'
    source.write_bytes(payload)
    member['source']['sha256'] = cohort.file_sha(source)
    cohort.acquire(manifest, member, workspace)
    target = workspace / 'input/species_genome' / member['filename']
    assert target.read_bytes() == payload.replace(b'A>ctg', b'A\n>ctg').replace(b'G>ctg', b'G\n>ctg')
    receipt = json.loads((workspace / 'genome.acquired.json').read_text())
    assert [edit['character_offset'] for edit in receipt['fasta_boundary_repair']['insertions']] == [
        payload.index(b'>ctg000002'), payload.index(b'>ctg000003')]
