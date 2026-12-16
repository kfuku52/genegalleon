#!/usr/bin/env python3
"""Run independently scheduled acquisition, prediction and CDS BUSCO for a frozen cohort.

The existing entrypoints own downloading, prediction, formatting and resumption.
This host-side driver freezes task membership and hands verified physical inputs
between those stages; it never submits scheduler jobs or replaces curated inputs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from artifact_provenance import audit_manifest, load_manifest, resolve_reference, runtime_support_root
from format_species_common import provider_raw_dir
from format_species_constants import FASTA_EXTENSIONS
from gene_family_output_store import GeneFamilyOutputStore
from genome_fasta_repair import repair_audit, repair_bound_genome
from runtime_asset_io import atomic_json, file_sha
from shared_namespace_lock import namespace_lock

ANNOTATION_RUN_FLAGS = ('COLLECT_GFF_INFO', 'BUSCO_CDS', 'UNIPROT_ANNOTATION', 'CDSKIT_LOCALIZE',
                        'CDS_FX2TAB', 'CDS_MMSEQS2TAXONOMY', 'SCAFFOLD_TAXONOMY',
                        'CDS_CONTAMINATION_REMOVAL', 'ANNOTATION', 'PARALOG_KS', 'BUSCO_GENOME',
                        'SUBPHASER', 'GENOME_FX2TAB', 'SCAFFOLD_HISTOGRAM', 'GENOME_MMSEQS2TAXONOMY',
                        'GENOME_CONTAMINATION_REMOVAL', 'JCVI_DOTPLOT', 'GENOMESCOPE', 'SMUDGEPLOT',
                        'MULTISPECIES_SUMMARY', 'TRANSCRIPT_QUANTIFICATION')


def matches_formatted_cds(filename, species):
    """Match the complete frozen ID and a known CDS/FASTA filename suffix."""
    suffixes = {role + extension for role in ('', '.cds', '_gff3.derived.cds') for extension in FASTA_EXTENSIONS}
    return filename.startswith(species) and filename[len(species):].lower() in suffixes


def physical(path, *, directory=False):
    path = Path(path)
    if (not path.is_absolute() or path.resolve() != path or path.is_symlink()
            or not (path.is_dir() if directory else path.is_file())
            or path.stat().st_uid != os.getuid()):
        raise ValueError(f"Expected an owned physical {'directory' if directory else 'file'}: {path}")
    return path


def select(manifest, task):
    if manifest.get('schema_version') != 1 or manifest.get('busco_lineage') != 'embryophyta_odb12':
        raise ValueError('Unsupported cohort schema or BUSCO lineage')
    members = manifest['members']
    if (not members or [m['task'] for m in members] != list(range(1, len(members) + 1))
            or len({m['species'] for m in members}) != len(members)):
        raise ValueError('Cohort membership must have unique species and consecutive frozen tasks')
    for member in members:
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_.-]+', member['species']):
            raise ValueError('Invalid species label')
        if member['filename'] not in (member['species'] + '.genome.fa', member['species'] + '.genome.fa.gz'):
            raise ValueError('Genome filename must bind the frozen species and role')
        # The member ID binds the workspace and acquired filename. The
        # annotation label identifies the native results within that workspace.
        annotation_species = member.get('annotation_species', member['species'])
        if not isinstance(annotation_species, str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_.-]+', annotation_species):
            raise ValueError('Invalid annotation species label')
    if type(task) is not int or not 1 <= task <= len(members):
        raise ValueError('Task is outside the frozen cohort')
    return members[task - 1]


def _verified_input_sha256(path, expected_sha256, expected_md5):
    if expected_md5:
        sha256 = hashlib.sha256()
        md5 = hashlib.md5(usedforsecurity=False)
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
                sha256.update(chunk)
                md5.update(chunk)
        if md5.hexdigest() != expected_md5:
            raise ValueError('Downloaded genome does not match the published MD5')
        actual = sha256.hexdigest()
    else:
        actual = file_sha(path)
    if expected_sha256 is not None and actual != expected_sha256:
        raise ValueError('Source changed while preparing native input')
    return actual


def bind(source, target, *, expected_sha256=None, expected_md5=None, prepare=None, prior_repair=None):
    """Publish or reuse a verified private copy and return its SHA256 for the receipt."""
    source = physical(source)
    target.parent.mkdir(parents=True, exist_ok=True)
    physical(target.parent, directory=True)
    if target.exists() or target.is_symlink():
        actual = _verified_input_sha256(source, expected_sha256, expected_md5)
        if target.is_symlink():
            raise ValueError(f'Conflicting native input: {target}')
        bound = file_sha(physical(target))
        if bound == actual:
            return bound
        if prior_repair and prior_repair.get('source_sha256') == actual and prior_repair.get('output_sha256') == bound:
            return bound
        if prepare is None:
            raise ValueError(f'Conflicting native input: {target}')
        expected_sha256 = actual
    if expected_sha256 is None and not expected_md5:
        expected_sha256 = file_sha(source)
    # A hardlink to the source changes its ctime and invalidates another
    # command's live source proof. Publish a verified private copy instead.
    fd, name = tempfile.mkstemp(prefix='.cohort-input-', dir=target.parent)
    pending = Path(name)
    try:
        with os.fdopen(fd, 'wb') as out:
            with source.open('rb') as inp:
                shutil.copyfileobj(inp, out, 8 * 1024 * 1024)
            out.flush()
            os.fsync(out.fileno())
        actual = _verified_input_sha256(pending, expected_sha256, expected_md5)
        if prepare is not None:
            actual = prepare(pending, actual)
        try:
            os.link(pending, target)
        except FileExistsError:
            if target.is_symlink() or file_sha(physical(target)) != actual:
                raise ValueError(f'Conflicting native input: {target}') from None
        return actual
    finally:
        pending.unlink(missing_ok=True)


def environment(manifest, workspace):
    project = physical(manifest['project_root'], directory=True)
    cache = physical(manifest['downloads_root'], directory=True)
    runtime = physical(manifest['runtime_root'], directory=True)
    image = physical(manifest['image_path'])
    if any(not p.is_relative_to(project) for p in (workspace, cache, runtime, image)):
        raise ValueError('Cohort paths must stay in the bound project')
    env = dict(os.environ)
    # Do not let another analysis's scoped overrides leak into this phase.
    for key in list(env):
        if key.startswith(('GG_INPUT_', 'GG_GENOME_ANNOTATION_', 'KFAUTO_RUNTIME_RELEASE_')):
            del env[key]
    env.update(gg_workspace_dir=str(workspace), gg_container_image_path=str(image), gg_debug_mode='0',
               GG_ARRAY_TASK_ID='1',
               GG_COMMON_DOWNLOADS_ROOT=str(cache), GG_COMMON_TMP_ROOT='workspace',
               GG_COMMON_BUSCO_LINEAGE=manifest['busco_lineage'], GG_COMMON_GENETIC_CODE='1',
               GG_COMMON_REPRESENTATIVE_INPUTS='',
               GG_CONTAINER_PROJECT_ROOT_BIND=f'{project}:{project}')
    return env


def entrypoint(manifest, name, env):
    acquisition = name == 'gg_input_generation'
    prefix = 'acquisition_' if acquisition else ''
    runtime = physical(manifest[prefix + 'runtime_root'], directory=True)
    if not runtime.is_relative_to(Path(manifest['project_root'])):
        raise ValueError('Owning runtime escapes the cohort project')
    path = physical(runtime / '.kfauto-release.json')
    if file_sha(path) != manifest[prefix + 'runtime_manifest_sha256']:
        raise ValueError('Owning runtime inventory changed')
    release = json.loads(path.read_text())
    contract = {key: value for key, value in release.items() if key != 'contract_sha256'}
    def canonical(value):
        return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    if (canonical(contract) != release['contract_sha256'] or release['workflow'] != name
            or release['project_root'] != manifest['project_root'] or release['release_root'] != str(runtime)
            or release['kind'] != 'immutable-genegalleon-runtime-release-v1'):
        raise ValueError('Owning runtime workflow or contract changed')
    required = {'VERSION', 'workflow/' + name + '_entrypoint.sh', 'workflow/core/' + name + '_core.sh',
                'workflow/support/artifact_provenance.py', 'workflow/support/gg_entrypoint_bootstrap.sh',
                'workflow/support/gg_util.sh'}
    inventory = {item['path']: item['sha256'] for item in release['installed_files']}
    snapshot = dict(schema_version=1, kind='gridengine-runtime-release-snapshot-v1',
                    project_root=release['project_root'], workflow=name, release_root=str(runtime),
                    target_ref=release['target_ref'], release_contract_sha256=release['contract_sha256'],
                    file_sha256={path: inventory[path] for path in sorted(required)})
    env = {**env, 'KFAUTO_RUNTIME_RELEASE_ROOT': str(runtime),
           'KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256': canonical(snapshot)}
    # Site launchers may expose only python3. Keep every host-side bootstrap
    # call on this same interpreter, preserving its virtual-environment prefix.
    with tempfile.TemporaryDirectory(prefix='.gg-host-python-',
            dir=physical(env['gg_workspace_dir'], directory=True)) as tools:
        python = Path(tools) / 'python'
        python.write_text('#!/bin/sh\nexec ' + shlex.quote(sys.executable) + ' "$@"\n')
        python.chmod(0o500)
        env['PATH'] = tools + os.pathsep + env.get('PATH', '/usr/local/bin:/usr/bin:/bin')
        subprocess.run(['bash', str(runtime / 'workflow' / (name + '_entrypoint.sh'))],
                       cwd=runtime, env=env, check=True)


def acquire(manifest, member, workspace):
    source = member['source']
    expected_sha256 = source.get('sha256')
    expected_md5 = None
    if source.get('local_path'):
        genome = source['local_path']
        if not expected_sha256:
            raise ValueError('Local genome requires a SHA256 digest')
    else:
        expected_md5 = source.get('md5')
        if expected_md5 and source.get('archive_member'):
            raise ValueError('The published MD5 of an archive cannot verify an extracted genome')
        row_path = workspace / 'genome.download.tsv'
        row = dict(provider='direct', id=member['species'], species_key=member['species'],
                   genome_url=source['url'], genome_filename=member['filename'],
                   genome_archive_member=source.get('archive_member', ''))
        with row_path.open('w') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(row), delimiter='\t')
            writer.writeheader()
            writer.writerow(row)
        env = environment(manifest, workspace)
        env.update(GG_INPUT_PROVIDER='direct', GG_INPUT_DOWNLOAD_MANIFEST=str(row_path),
                   GG_INPUT_REPRESENTATIVE_INPUTS='',
                   GG_INPUT_DOWNLOAD_DIR=str(workspace / 'raw'), GG_INPUT_DOWNLOAD_ONLY='1',
                   GG_INPUT_DOWNLOAD_LIMIT_DIR=str(Path(manifest['downloads_root']) / 'input_download_limits'),
                   GG_INPUT_INPUT_GENERATION_MODE='single')
        for flag in ('VALIDATE_INPUTS', 'CDS_FX2TAB', 'SPECIES_BUSCO', 'MULTISPECIES_SUMMARY',
                     'SPECIES_TAXONOMY', 'GENERATE_SPECIES_TRAIT', 'GENE_MODEL_RESCUE', 'GENE_MODEL_REFINEMENT'):
            env['GG_INPUT_RUN_' + flag] = '0'
        entrypoint(manifest, 'gg_input_generation', env)
        genome = provider_raw_dir('direct', workspace / 'raw', member['species']) / member['filename']
    target = workspace / 'input/species_genome' / member['filename']
    receipt_path = workspace / 'genome.acquired.json'
    receipt = dict(species=member['species'], source=source, path=str(target))
    prior = None
    if receipt_path.exists() or receipt_path.is_symlink():
        saved = json.loads(physical(receipt_path).read_text())
        previous = saved.get('fasta_boundary_repair')
        if (isinstance(previous, dict) and previous.get('schema_version') == 1
                and previous.get('kind') == 'genegalleon-fasta-boundary-repair'
                and previous.get('output_sha256') == saved.get('sha256')
                and previous.get('insertions') and all(saved.get(k) == v for k, v in receipt.items())):
            prior = previous

    def prepare(pending, source_sha):
        edits = repair_bound_genome(pending)
        if not edits:
            return source_sha
        digest = file_sha(pending)
        receipt['fasta_boundary_repair'] = repair_audit(
            source_sha, digest, edits, newline_mode='zero-based decoded stream with original newlines')
        return digest

    digest = bind(genome, target, expected_sha256=expected_sha256, expected_md5=expected_md5,
                  prepare=prepare, prior_repair=prior)
    if (prior is not None and prior['output_sha256'] == digest and prior['source_sha256'] != digest
            and 'fasta_boundary_repair' not in receipt):
        receipt['fasta_boundary_repair'] = prior
    atomic_json(receipt_path, dict(receipt, sha256=digest))


def audit(path, workspace, step, species, *, support_root=None):
    payload = load_manifest(path)
    if payload.get('step') != step or payload.get('family_id') != species:
        raise ValueError('Native artifact identity differs from the cohort member')
    logical = workspace / 'output/.gg_global_artifacts'
    with runtime_support_root(support_root or Path(__file__).parent):
        status, reason = audit_manifest(payload, GeneFamilyOutputStore(logical), logical, workspace)
    if status != 'current':
        raise ValueError(f'Native artifact is not current: {status}: {reason}')
    return payload


def annotate(manifest, member, workspace, phase):
    receipt = json.loads(physical(workspace / 'genome.acquired.json').read_text())
    genome = physical(workspace / 'input/species_genome' / member['filename'])
    if (receipt['source'] != member['source'] or receipt['species'] != member['species']
            or receipt['path'] != str(genome) or receipt['sha256'] != file_sha(genome)):
        raise ValueError('Acquisition receipt or genome has changed')
    species = member.get('annotation_species', member['species'])
    prediction = workspace / 'output/genome_prediction/oriongeno' / species
    phase_workspace = workspace
    if phase == 'busco':
        support_root = manifest.get('prediction_support_root')
        support = Path(support_root) if support_root else None
        audit(prediction / 'prediction.provenance.json', workspace, 'genome_annotation_oriongeno_prediction', species,
              support_root=support)
        formatted = audit(prediction / 'format.provenance.json', workspace, 'genome_annotation_oriongeno_format', species,
                          support_root=support)
        entry = next(e for e in formatted['outputs'] if e['label'] == 'formatted')
        directory = resolve_reference(entry, workspace / 'output/.gg_global_artifacts', workspace)
        phase_workspace = workspace / 'busco'
        # The audit above covers the complete formatted triplet. CPU CDS BUSCO
        # consumes only CDS; duplicating the genome and GFF adds no evidence.
        files = [p for p in (directory / 'species_cds').iterdir() if p.is_file() and not p.name.startswith('.')
                 and matches_formatted_cds(p.name, species)]
        if len(files) != 1:
            raise ValueError('Expected one verified formatted CDS file')
        bind(files[0], phase_workspace / 'input/species_cds' / files[0].name)
    env = environment(manifest, phase_workspace)
    for flag in ANNOTATION_RUN_FLAGS:
        env['GG_GENOME_ANNOTATION_RUN_' + flag] = '0'
    env.update(GG_GENOME_ANNOTATION_GENOME_ANNOTATION_BACKEND='oriongeno' if phase == 'predict' else 'none',
               GG_GENOME_ANNOTATION_EXPECTED_ANNOTATION_SPECIES=species,
               GG_GENOME_ANNOTATION_REPRESENTATIVE_INPUTS='',
               GG_GENOME_ANNOTATION_ORIONGENO_MODEL_PROFILE='plants',
               GG_GENOME_ANNOTATION_ORIONGENO_BATCH_SIZE='1',
               GG_GENOME_ANNOTATION_ORIONGENO_PREDICTION_MODE='predict',
               GG_GENOME_ANNOTATION_ORIONGENO_PREDICTION_SUPPORT_ROOT='',
               GG_GENOME_ANNOTATION_RUN_BUSCO_CDS='1' if phase == 'busco' else '0',
               GG_GENOME_ANNOTATION_BUSCO_LINEAGE=manifest['busco_lineage'])
    if phase == 'format':
        env.update(GG_GENOME_ANNOTATION_GENOME_ANNOTATION_BACKEND='oriongeno',
                   GG_GENOME_ANNOTATION_ORIONGENO_PREDICTION_MODE='reuse',
                   GG_GENOME_ANNOTATION_ORIONGENO_PREDICTION_SUPPORT_ROOT=manifest['prediction_support_root'])
    entrypoint(manifest, 'gg_genome_annotation', env)
    if phase in ('predict', 'format'):
        audit(prediction / 'prediction.provenance.json', workspace, 'genome_annotation_oriongeno_prediction', species,
              support_root=Path(manifest['prediction_support_root']) if phase == 'format' else None)
        audit(prediction / 'format.provenance.json', workspace, 'genome_annotation_oriongeno_format', species)
    else:
        proof = phase_workspace / 'output/artifact_provenance/genome_annotation' / (species + '.busco_cds.json')
        result = audit(proof, phase_workspace, 'genome_annotation_busco_cds', species)
        if result['parameters'].get('lineage') != manifest['busco_lineage']:
            raise ValueError('BUSCO artifact has the wrong lineage')


def phase_runtime(manifest, phase, root, sha256, *, acquisition):
    """Bind a qualified owning release while retaining the frozen data contract."""
    if root is None and sha256 is None:
        return manifest
    phases = ('acquire',) if acquisition else ('predict', 'busco', 'format')
    if phase not in phases or root is None or not re.fullmatch(r'[0-9a-f]{64}', sha256 or ''):
        raise ValueError('Runtime override requires its exact release digest and owning phase')
    release = physical(root, directory=True)
    project = physical(manifest['project_root'], directory=True)
    if release == project or not release.is_relative_to(project):
        raise ValueError('Runtime override escapes the bound project')
    path = physical(release / '.kfauto-release.json')
    if path.stat().st_size > 4 * 1024**2 or file_sha(path) != sha256:
        raise ValueError('Runtime override changed')
    value = json.loads(path.read_text())
    contract = {k: v for k, v in value.items() if k != 'contract_sha256'}
    canonical = hashlib.sha256(json.dumps(contract, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    if (value['kind'] != 'immutable-genegalleon-runtime-release-v1'
            or value['workflow'] != ('gg_input_generation' if acquisition else 'gg_genome_annotation')
            or value['project_root'] != str(project)
            or value['release_root'] != str(release) or canonical != value['contract_sha256']):
        raise ValueError('Runtime override contract changed')
    prefix = 'acquisition_' if acquisition else ''
    return {**manifest, prefix + 'runtime_root': str(release), prefix + 'runtime_manifest_sha256': sha256}


def acquisition_runtime(manifest, phase, root=None, sha256=None):
    """Bind a new acquisition-only release without rewriting a frozen cohort."""
    return phase_runtime(manifest, phase, root, sha256, acquisition=True)


def annotation_runtime(manifest, phase, root=None, sha256=None):
    """Resume prediction/BUSCO in the real workspace with a new owning release."""
    return phase_runtime(manifest, phase, root, sha256, acquisition=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--manifest-sha256', required=True)
    parser.add_argument('--task', type=int, required=True)
    parser.add_argument('--phase', choices=('acquire', 'predict', 'busco', 'format'), required=True)
    parser.add_argument('--acquisition-runtime-root', type=Path)
    parser.add_argument('--acquisition-runtime-manifest-sha256')
    parser.add_argument('--annotation-runtime-root', type=Path)
    parser.add_argument('--annotation-runtime-manifest-sha256')
    parser.add_argument('--prediction-runtime-root', type=Path)
    parser.add_argument('--prediction-runtime-manifest-sha256')
    args = parser.parse_args()
    path = physical(args.manifest)
    if file_sha(path) != args.manifest_sha256:
        parser.error('Cohort manifest changed')
    manifest = json.loads(path.read_text())
    has_prediction_runtime = args.prediction_runtime_root is not None or args.prediction_runtime_manifest_sha256 is not None
    if args.phase == 'format' or (args.phase == 'busco' and has_prediction_runtime):
        if args.prediction_runtime_root is None or args.prediction_runtime_manifest_sha256 is None:
            parser.error('Resumption requires the complete original prediction runtime binding')
        previous = annotation_runtime(manifest, 'predict', args.prediction_runtime_root,
                                      args.prediction_runtime_manifest_sha256)
        manifest = {**manifest, 'prediction_support_root': str(Path(previous['runtime_root']) / 'workflow/support')}
    elif has_prediction_runtime:
        parser.error('Original prediction runtime is only valid for format or BUSCO resumption')
    manifest = acquisition_runtime(manifest, args.phase, args.acquisition_runtime_root,
                                   args.acquisition_runtime_manifest_sha256)
    manifest = annotation_runtime(manifest, args.phase, args.annotation_runtime_root,
                                  args.annotation_runtime_manifest_sha256)
    member = select(manifest, args.task)
    work_root = physical(manifest['work_root'], directory=True)
    workspace = work_root / member['species']
    environment(manifest, workspace)
    workspace.mkdir(parents=True, exist_ok=True, mode=0o700)
    physical(workspace, directory=True)
    with namespace_lock(workspace / '.cohort.lock', exclusive=True, timeout=60):
        if args.phase == 'acquire':
            acquire(manifest, member, workspace)
        else:
            annotate(manifest, member, workspace, args.phase)


if __name__ == '__main__':
    main()
