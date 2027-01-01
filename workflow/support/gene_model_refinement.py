#!/usr/bin/env python3
"""Restartable coding-model refinement and conserved isoform selection.

Original annotations are immutable. Genomic representatives have exact GFF
paths, and assembly representatives retain their original transcript IDs.
"""
import argparse
import bisect
import contextlib
import copy
import csv
import functools
import gzip
import hashlib
import importlib.metadata
import io
import json
import math
import os
import re
import resource
import shutil
import sqlite3
import sys
import tempfile
import time
from collections import Counter, defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
from itertools import chain, islice, pairwise
from pathlib import Path
from urllib.parse import quote

from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from cdskit.translate import translate_sequence_string

if __package__:
    from .supervised_pool import supervised_pool
else:
    from supervised_pool import supervised_pool

try:
    import annevo_gene_models
    import gene_model_transcriptome as transcriptome
    import protein_evidence as protein_policy
    import refinement_accession_rna
    import refinement_final_audit
    import refinement_native_splits
    import refinement_protein_boundaries
    import refinement_rna
    import refinement_split_busco
    import refinement_transcript_repairs as transcript_repairs_module
    import refinement_transcriptome_edges
    import rescue_gene_models as rescue
    import rescue_split_replay
    import short_cds_policy as short_cds
    from fasta_sequence_store import exclusive_lock, fasta_records, open_text
    from filesystem_io import (
        copy_final_file,
        final_path,
        receipted_compressed_member,
        scratch_build_directory,
        text_writer,
    )
    from format_species_annotation.common import parse_gff_attributes
    from gene_model_catalog import (
        SOURCE_RESCUE_LOCUS_ATTRIBUTES,
        _formatted_id,
        _generated_annotation_source,
        build_catalog,
        collapse_coge_export_copies,
        indexed_genome,
        target_genome_index,
        validate_candidate,
        write_catalog,
    )
    from gene_model_selection import _baseline, pair_score, select_representatives
    from gene_model_species_profiles import DEFAULT_MIN_INTRON, parameters_for, read_profiles
    from gene_model_store import _connection as store_connection
    from gene_model_store import build_store, iter_loci, iter_locus_keys, load_locus, select_from_store
    from input_generation_array_state import FreshDigestBatch, atomic_json, digest, digest_paths
    from refinement_input_snapshot import RefinementInputSnapshot
    from refinement_receipt_snapshot import ReceiptSnapshot
    from rescue_coding_paths import coding_overlap, coding_shape
    from rescue_homology_policy import homology_supported
    from rescue_model_store import frozen_model_store_key, iter_revision_models, verify_model_store_key
    from rescue_prediction_cache import stream_json_array
    from rescue_prepared_snapshot import PreparedSnapshot
except ImportError:
    from . import (
        annevo_gene_models,
        refinement_accession_rna,
        refinement_final_audit,
        refinement_native_splits,
        refinement_protein_boundaries,
        refinement_rna,
        refinement_split_busco,
        refinement_transcriptome_edges,
        rescue_split_replay,
    )
    from . import gene_model_transcriptome as transcriptome
    from . import protein_evidence as protein_policy
    from . import refinement_transcript_repairs as transcript_repairs_module
    from . import rescue_gene_models as rescue
    from . import short_cds_policy as short_cds
    from .fasta_sequence_store import exclusive_lock, fasta_records, open_text
    from .filesystem_io import (
        copy_final_file,
        final_path,
        receipted_compressed_member,
        scratch_build_directory,
        text_writer,
    )
    from .format_species_annotation.common import parse_gff_attributes
    from .gene_model_catalog import (
        SOURCE_RESCUE_LOCUS_ATTRIBUTES,
        _formatted_id,
        _generated_annotation_source,
        build_catalog,
        collapse_coge_export_copies,
        indexed_genome,
        target_genome_index,
        validate_candidate,
        write_catalog,
    )
    from .gene_model_selection import _baseline, pair_score, select_representatives
    from .gene_model_species_profiles import DEFAULT_MIN_INTRON, parameters_for, read_profiles
    from .gene_model_store import _connection as store_connection
    from .gene_model_store import build_store, iter_loci, iter_locus_keys, load_locus, select_from_store
    from .input_generation_array_state import FreshDigestBatch, atomic_json, digest, digest_paths
    from .refinement_input_snapshot import RefinementInputSnapshot
    from .refinement_receipt_snapshot import ReceiptSnapshot
    from .rescue_coding_paths import coding_overlap, coding_shape
    from .rescue_homology_policy import homology_supported
    from .rescue_model_store import frozen_model_store_key, iter_revision_models, verify_model_store_key
    from .rescue_prediction_cache import stream_json_array
    from .rescue_prepared_snapshot import PreparedSnapshot

SCHEMA = 1
MAP_FIELDS = ('species', 'gene_id', 'candidate_id', 'source_transcript_id', 'status', 'score', 'margin', 'reason')
CONCRETE_CDS = re.compile('[ACGT]+')
OWNERSHIP_ATTRIBUTES = frozenset(('ID', 'Parent', 'gene_id', 'transcript_id'))
DEFAULTS = dict(policy='conserved', mode='conservative', isoform_adoption='rna_required', min_margin=0.10, min_support=2,
                minimum_coverage=0.70, minimum_identity=0.50, minimum_broad_coverage=0.90,
                minimum_lower_coverage_identity=0.70, max_intron=20000,
                padding=2000, max_interval=200000, candidate_limit=32, min_cds_nt=short_cds.DEFAULT_MIN_CDS_NT)


# Invocation-local reuse avoids re-reading every catalog for every target worker.
# Fresh CLI boundaries and each publication still verify frozen source bytes.
_INVOCATION_CACHE = None
_RECEIPT_SNAPSHOT = None
_INPUT_SNAPSHOT = None


def _receipt_verifier(cpus):
    """Bound parallel full-byte member hashing by the allocated CPUs."""
    return functools.partial(rescue.verified, hash_workers=min(cpus, 4))


@contextlib.contextmanager
def invocation_context(cpus=1):
    """Retain immutable dependency proofs only within an explicit command."""
    global _INVOCATION_CACHE, _RECEIPT_SNAPSHOT, _INPUT_SNAPSHOT
    previous = _INVOCATION_CACHE, _RECEIPT_SNAPSHOT, _INPUT_SNAPSHOT
    snapshot = ReceiptSnapshot(_receipt_verifier(cpus))
    inputs = RefinementInputSnapshot()
    _INVOCATION_CACHE, _RECEIPT_SNAPSHOT = {}, snapshot
    _INPUT_SNAPSHOT = inputs
    try:
        with inputs, snapshot:
            yield
    finally:
        _INVOCATION_CACHE, _RECEIPT_SNAPSHOT, _INPUT_SNAPSHOT = previous


def invocation_cached(function):
    @functools.wraps(function)
    def wrapped(root, value, *args, **kwargs):
        if _INVOCATION_CACHE is None:
            return function(root, value, *args, **kwargs)
        semantic = args[:1] if function.__name__ in {'catalog_species', 'predict_species'} else ()
        if function.__name__ in {'select', 'catalog_index'}:
            semantic = (kwargs.get('predictions', args[0] if args else False),)
        key = (function.__name__, str(root), semantic)
        if key not in _INVOCATION_CACHE:
            _INVOCATION_CACHE[key] = function(root, value, *args, **kwargs)
        return _INVOCATION_CACHE[key]
    return wrapped


def implementation():
    modules = (sys.modules[build_catalog.__module__], sys.modules[select_representatives.__module__],
               sys.modules[rescue.validate_model.__module__], sys.modules[atomic_json.__module__],
               sys.modules[build_store.__module__])
    support = Path(__file__).parent
    dependencies = ('short_cds_policy.py', 'short_cds_gff.py', 'cds_model_normalisation.py', 'gff_feature_structure.py', 'gff_attribute_syntax.py',
                    'fasta_sequence_store.py', 'filesystem_io.py', 'species_labeling.py', 'pairwise_synteny.py',
                    'representative_selection.py', 'rescue_anchor_admission.py', 'gene_model_species_profiles.py',
                    'format_species_writers.py', 'format_species_common.py', 'format_species_constants.py',
                    'format_species_provider_config.py', 'format_species_taxonomy.py',
                    'rescue_terminal_completion.py', 'rescue_coding_paths.py', 'rescue_architecture.py',
                    'rescue_homology_policy.py', 'rescue_path_compatibility.py', 'rescue_boundary_revalidation.py',
                    'rescue_model_store.py', 'rescue_prediction_cache.py', 'rescue_raw_validation.py', 'supervised_pool.py',
                    'rescue_prepared_snapshot.py', 'rescue_source_verification.py', 'refinement_receipt_snapshot.py',
                    'refinement_input_snapshot.py', 'refinement_native_splits.py', 'refinement_protein_boundaries.py',
                    'refinement_reverse_search.py',
                    'refinement_transcript_repairs.py', 'rescue_split_replay.py', 'annevo_gene_models.py', 'oriongeno_runtime.py', 'oriongeno_model_profiles.py', 'transcript_utrs.py', 'genome_sequence_identity.py',
                    'gene_model_source_retention.py', 'gene_model_transcriptome.py', 'rename_rnabloom_transcripts.py',
                    'model_protein_correspondence.py', 'refinement_rna.py', 'refinement_accession_rna.py',
                    'refinement_transcriptome_edges.py')
    files = [support / name for name in dependencies] + list((support / 'format_species_annotation').rglob('*.py'))
    return {str(Path(m.__file__).name): digest(m.__file__) for m in modules} | {Path(__file__).name: digest(__file__)} | {str(p.relative_to(support)): digest(p) for p in files}


def dependency_identities():
    from Bio.Align import _pairwisealigner
    return {'versions': {name: importlib.metadata.version(name) for name in ('biopython', 'pysam')},
            'python': sys.version, 'sqlite': sqlite3.sqlite_version,
            'pairwise_aligner_sha256': digest(_pairwisealigner.__file__)}


def read_table(path):
    return rescue.table(path)


def revision_worker(request, name):
    """Resolve either frozen revision publication without inventing a JSON path."""
    stored = request.get('revision_model_stores', {}).get(name)
    if stored:
        return Path(stored['directory'])
    legacy = request.get('revision_candidates', {}).get(name)
    return Path(legacy).parent if legacy else None


def revision_models(request, name):
    directory = revision_worker(request, name)
    if directory is None:
        return iter(())
    stored = request.get('revision_model_stores', {}).get(name)
    if stored:
        return iter_revision_models(directory, frozen_key=stored['key'])
    return iter_revision_models(directory)


def read_model_publication(path, receipt_sha, *, required=True):
    receipt = (path.parent / 'receipt.json').read_bytes()
    if hashlib.sha256(receipt).hexdigest() != receipt_sha:
        raise ValueError('Rescue worker receipt changed during planning: ' + str(path.parent))
    expected = json.loads(receipt)['files'].get(path.name)
    if expected is None:
        if required:
            raise ValueError('Rescue has no verified candidate publication: ' + str(path))
        return [], None
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError('Candidates differ from the verified rescue publication: ' + str(path))
    return json.loads(data), expected


def freeze_model_reviews(approvals, anchor_root, receipts, publication, label):
    approvals = Path(approvals).resolve()
    data = approvals.read_bytes()
    rows = list(csv.DictReader(io.StringIO(data.decode(), newline=''), delimiter='\t'))
    if not rows or any(set(row) != {'species', 'candidate_id'} or not all(row.values()) for row in rows):
        raise ValueError(label + ' approvals require species and candidate_id columns and at least one row')
    requested = defaultdict(set)
    for row in rows:
        name, identifier = row['species'], row['candidate_id']
        if name not in receipts:
            raise ValueError(label + ' approval requires completed rescue for species: ' + name)
        if identifier in requested[name]:
            raise ValueError('Duplicate ' + label.lower() + ' approval: ' + identifier)
        requested[name].add(identifier)
    publications = {str(approvals): hashlib.sha256(data).hexdigest()}
    selected = {}
    for name, identifiers in sorted(requested.items()):
        path = anchor_root / 'rescued' / name / publication
        rows, expected = read_model_publication(path, receipts[name])
        candidates = {row['candidate_id']: row for row in rows}
        claimed = set()
        selected[name] = []
        for identifier in sorted(identifiers):
            if identifier not in candidates:
                raise ValueError('Unknown ' + label.lower() + ' candidate for ' + name + ': ' + identifier)
            candidate = candidates[identifier]
            owners = {row['gene_id'] for row in candidate['owner_overlap']}
            if owners & claimed:
                raise ValueError('Approved ' + label.lower() + ' candidates share a source gene: ' + identifier)
            claimed.update(owners)
            selected[name].append(candidate)
        publications[str(path)] = expected
    return selected, publications


def same_species_split_hits(review, species):
    """Nominate a continuous coding path spanning exactly two source models."""
    if len(review['cds']) != 1 or len(review['owner_overlap']) != 2:
        return []
    return [hit for hit in review['support']
            if hit['donor'] == species and hit['coverage'] >= .90 and hit['identity'] >= .80]


def freeze_split_donors(options, oriongeno, anchor_root, anchor_plan_sha, sources, rescue_proof):
    queries, same_species = defaultdict(set), defaultdict(set)
    predictions = (oriongeno or {}).get('predictions', {})
    for name, rows in options.items():
        for row in rows:
            same_species[name].update(hit['query'] for hit in same_species_split_hits(row, name))
            if name in predictions:
                for hit in row['support']:
                    if hit['donor'] != name:
                        queries[hit['donor']].add(hit['query'])
    for donor, wanted in same_species.items():
        if wanted:
            queries[donor].update(wanted)
    proteins, loci = {}, {}
    for donor, identifiers in sorted(queries.items()):
        directory = anchor_root / 'prepared' / donor
        if donor not in sources or not rescue.verified_dependency(
                rescue_proof, directory, {'plan': anchor_plan_sha, 'species': donor}):
            raise ValueError('Split merge donor preparation is incomplete: ' + donor)
        proteins[donor] = {identifier: sequence for identifier, _, sequence in
                          fasta_records(directory / 'genes.pep') if identifier in identifiers}
        if same_species[donor]:
            mapped = defaultdict(set)
            for row in read_table(directory / 'genes.id_map.tsv'):
                if row['status'] == 'selected' and row['jcvi_id'] in same_species[donor]:
                    mapped[row['jcvi_id']].add(row['locus_id'])
            loci[donor] = {query: next(iter(ids)) for query, ids in mapped.items() if len(ids) == 1}
    return proteins, loci


def freeze_native_split_panel(oriongeno, sources, anchor_root, anchor_sha, rescue_donors, proof, projection_species=()):
    """Bind donor proteins and executable to the same immutable refinement inputs."""
    cohorts = {}
    for name in sorted(set((oriongeno or {}).get('predictions', {})) | set(projection_species)):
        available = rescue_donors.get(name, ()) if anchor_root else sources.keys()
        donors = sorted(set(available) & sources.keys() - {name})
        if len(donors) >= 2:
            cohorts[name] = donors
    if not cohorts:
        return {}, []
    executable = shutil.which('diamond')
    if not executable:
        raise ValueError('DIAMOND is required to evaluate coding-path architecture')
    proteins, positions, id_maps, files = {}, {}, {}, []
    if anchor_root:
        for donor in sorted({d for cohort in cohorts.values() for d in cohort}):
            directory = anchor_root / 'prepared' / donor
            if not rescue.verified_dependency(proof, directory, {'plan': anchor_sha, 'species': donor}):
                raise ValueError('Native coding-path donor preparation is incomplete: ' + donor)
            proteins[donor] = str((directory / 'genes.pep').resolve())
            positions[donor] = str((directory / 'genes.bed').resolve())
            id_maps[donor] = str((directory / 'genes.id_map.tsv').resolve())
            files.extend((proteins[donor], positions[donor], id_maps[donor], str(directory / 'receipt.json')))
    return {'donors': cohorts, 'proteins': proteins, 'positions': positions, 'id_maps': id_maps,
            'executable': {'path': executable, 'sha256': digest(executable)}}, files


def plan(output, inputs=None, rescue_output=None, edges=None, rna=None, species_profiles=None, annevo_inputs=None, oriongeno_inputs=None, *, split_model_merges=None, model_repairs=None, transcriptome_inputs=None, rna_bam_dir=None, transcriptome_assembly_dir=None,
         assembly_genetic_codes=None, assembly_cpus=1, donor_plan=None, target=None, species_tree=None, accession_rna=None,
         rrna_reference=None, final_audit=False, protein_evidence=None,
         cpus=1, min_cds_nt=short_cds.DEFAULT_MIN_CDS_NT, short_cds_exceptions=None, **parameters):
    if type(cpus) is not int or cpus < 1:
        raise ValueError('--cpus must be positive')
    root = Path(output).resolve()
    rescue.gene_model_output_cleanup.check_writable(root)
    root.mkdir(parents=True, exist_ok=True)
    with exclusive_lock(root / '.plan.lock'), ReceiptSnapshot(_receipt_verifier(cpus)) as rescue_proof:
        transcriptome_sources = {}
        transcriptome_proof = FreshDigestBatch()
        if transcriptome_inputs:
            transcriptome_inputs = Path(transcriptome_inputs).resolve()
            transcriptome_proof.read([transcriptome_inputs])
            transcriptome_sources = transcriptome.read_sources(transcriptome_inputs)
        receipts = {}
        pool = None
        rrna, rrna_reports = None, {}
        genomic_targets = []
        if rescue_output:
            if inputs:
                raise ValueError('Choose --inputs or --rescue-output; explicit inputs must not be silently ignored')
            anchor_root = Path(rescue_output).resolve()
            # Consume the frozen producer; its schema, receipts and inputs are
            # verified below. A downstream catalogue update does not rerun it.
            anchors = rescue.load(anchor_root, inspect_only=True)
            anchor_plan_sha = rescue.plan_digest(anchor_root, anchors)
            sources = copy.deepcopy(anchors['request']['sources'])
            files = [str(anchor_root / 'plan.json')]
            augmented = anchor_root / 'augmented'
            pool = anchors['request'].get('fixed_donor_pool')
            if not pool:
                rrna = anchors['request'].get('rrna')
                if rrna:
                    files.append(rrna['file'])
            if donor_plan and (not pool or Path(donor_plan).resolve() != Path(pool['root'])):
                raise ValueError('Refinement donor plan must match the rescue donor plan')
            if pool:
                genomic_targets = anchors['species']
                if target and target not in genomic_targets:
                    raise ValueError('Requested refinement target does not match the rescue target')
                if len(genomic_targets) != 1 or not augmented.is_dir():
                    raise ValueError('Fixed-panel refinement requires completed rescue for exactly one genomic target')
                target, = genomic_targets
                used = set(anchors['donors'][target])
                if used != set(pool['species']) - {target}:
                    raise ValueError('Rescue donors differ from the fixed panel')
                sources = {name: sources[name] for name in [target, *sorted(used)]}
            revision_candidates, revision_model_stores, revision_donor_maps = {}, {}, {}
            if augmented.exists():
                for name in anchors['species']:
                    directory = anchor_root / 'rescued' / name
                    worker_key = rescue.rescue_key(anchor_root, anchors, name, dependency_snapshot=rescue_proof)
                    if not rescue.verified_dependency(rescue_proof, directory, worker_key):
                        raise ValueError('Missing-gene rescue incomplete or corrupt: ' + name)
                    receipt_path = directory / 'receipt.json'
                    receipts[name] = digest(receipt_path)
                    rescue_proof.check({receipt_path: receipts[name]})
                    files.append(str(directory / 'receipt.json'))
                    revision_path = directory / 'revision_candidates.json'
                    if (directory / 'model_store/manifest.json').is_file():
                        stored_key = frozen_model_store_key(directory, kind='revision')
                        verify_model_store_key(directory, stored_key)
                        revision_model_stores[name] = {'directory': str(directory.resolve()), 'key': stored_key}
                        files.extend(str((directory / member).resolve()) for member in stored_key['files'])
                    elif revision_path.is_file():
                        worker_receipt = json.loads((directory / 'receipt.json').read_text())
                        if worker_receipt['files'].get('revision_candidates.json') != digest(revision_path):
                            raise ValueError('Rescue revisions are not a verified worker publication: ' + name)
                        revision_candidates[name] = str(revision_path.resolve())
                        files.append(str(revision_path.resolve()))
                augmented_key = {'plan': anchor_plan_sha, 'rescue_receipts': receipts}
                if not rescue.verified_dependency(rescue_proof, augmented, augmented_key):
                    raise ValueError('Augmented rescue inputs incomplete or corrupt')
                rows = read_table(augmented / 'inputs.tsv')
                if len(rows) != len(anchors['species']) or {row['species'] for row in rows} != set(anchors['species']):
                    raise ValueError('Augmented rescue input species disagree with the anchor plan')
                for row in rows:
                    source = sources[row['species']]
                    for field, role in (('cds', 'fasta'), ('gff', 'gff'), ('genome', 'genome')):
                        path = Path(row[field])
                        source[role] = str((path if path.is_absolute() else augmented / path).resolve())
                files += [str(augmented / 'receipt.json'), str(augmented / 'inputs.tsv')]
                donors = set()
                for name in sorted(set(revision_candidates) | set(revision_model_stores)):
                    request_revisions = {'revision_candidates': revision_candidates,
                                         'revision_model_stores': revision_model_stores}
                    for model in revision_models(request_revisions, name):
                        donors.update(e['donor'] for e in [model.get('evidence', {}), *model.get('support', [])]
                                      if e.get('donor'))
                for donor in sorted(donors):
                    if donor not in sources:
                        raise ValueError('Rescue revision donor is absent from the frozen cohort: ' + donor)
                    directory = anchor_root / 'prepared' / donor
                    if not rescue.verified_dependency(rescue_proof, directory, {'plan': augmented_key['plan'], 'species': donor}):
                        raise ValueError('Rescue revision donor preparation is incomplete: ' + donor)
                    metadata = {role: str((directory / filename).resolve()) for role, filename in
                                (('mapping', 'genes.id_map.tsv'), ('protein', 'genes.pep'), ('receipt', 'receipt.json'))}
                    revision_donor_maps[donor] = metadata
                    files.extend(metadata.values())
        else:
            anchor_root = None
            revision_candidates, revision_model_stores, revision_donor_maps = {}, {}, {}
            sources = {}
            for row in read_table(inputs) if inputs else ():
                name = row['species']
                rescue.safe_token(name, 'species')
                if name in sources:
                    raise ValueError('Duplicate species: ' + name)
                base = Path(inputs).resolve().parent
                def resolve_path(value, base=base):
                    p = Path(value)
                    return str((p if p.is_absolute() else base / p).resolve())
                sources[name] = {'species': name, 'fasta': resolve_path(row.get('cds', row.get('fasta', ''))),
                                 'gff': resolve_path(row['gff']), 'genome': resolve_path(row['genome']),
                                 'genetic_code': int(row.get('genetic_code') or 1)}
            files = [str(Path(inputs).resolve())] if inputs else []
            if donor_plan:
                if inputs:
                    raise ValueError('Fixed-panel genomic refinement requires a completed fixed-panel rescue')
                donor_root = Path(donor_plan).resolve(strict=True)
                donors = rescue.load(donor_root, inspect_only=True)
                if donors['request'].get('fixed_donor_pool'):
                    raise ValueError('A target rescue plan cannot define a donor panel')
                pool = {'root': str(donor_root), 'species': donors['species'],
                        'plan_sha256': rescue.plan_digest(donor_root, donors)}
                sources = copy.deepcopy(donors['request']['sources'])
        if transcriptome_assembly_dir and not transcriptome_inputs and not genomic_targets:
            if pool and not target:
                raise ValueError('Use --target to select one assembly from a fixed-panel assembly directory')
            transcriptome_sources, prepared_files = transcriptome.prepare_assemblies(
                transcriptome_assembly_dir, {} if pool else sources, root / 'assembly_inputs', assembly_cpus, assembly_genetic_codes,
                transcriptome_proof, **({'only': target} if target else {}))
            files.extend(prepared_files)
        if pool:
            if not genomic_targets:
                for name in transcriptome_sources:
                    sources.pop(name, None)
            fixed_donors = sorted(sources.keys() - set(genomic_targets))
            targets = sorted(set(genomic_targets) | transcriptome_sources.keys())
            if len(targets) != 1 or (genomic_targets and transcriptome_sources):
                raise ValueError('Use a separate fixed-panel refinement output for each target')
            if target and targets != [target]:
                raise ValueError('Requested refinement target is absent from the inputs')
            if edges:
                raise ValueError('Fixed-panel refinement uses the rescue or protein correspondence')
            donor_root = Path(pool['root'])
            if root.is_relative_to(donor_root) or donor_root.is_relative_to(root):
                raise ValueError('Use separate refinement and donor plan directories')
            donor_plan_path = str(donor_root / 'plan.json')
            donor_record = rescue.load(donor_root, inspect_only=True)
            if rescue.plan_digest(donor_root, donor_record) != pool['plan_sha256']:
                raise ValueError('Frozen donor plan changed')
            expected_donors = {sources[name][role]: donor_record['request']['files'][sources[name][role]]
                               for name in fixed_donors for role in ('fasta', 'gff', 'genome')}
            transcriptome_proof.read(expected_donors, expected=expected_donors)
            transcriptome_proof.read([donor_plan_path], expected={donor_plan_path: pool['plan_sha256']})
            files.append(donor_plan_path)
            rrna = donor_record['request'].get('rrna')
            if anchor_root and anchors['request'].get('rrna') != rrna:
                raise ValueError('Rescue and refinement must share the donor rRNA policy')
            if rrna:
                files.append(rrna['file'])
                for name in fixed_donors:
                    directory = donor_root / 'prepared' / name
                    key = {'plan': pool['plan_sha256'], 'species': name}
                    if not rescue.verified_dependency(rescue_proof, directory, key):
                        raise ValueError('Missing or corrupt rRNA donor preparation: ' + name)
                    receipt = directory / 'receipt.json'
                    if 'prepared_receipts' in pool:
                        rescue_proof.check({receipt: pool['prepared_receipts'][name]})
                    rescue.rescue_rrna.check_panel(directory, rrna)
                    rrna_reports[name] = [str(directory / f'rrna_{part}.tsv') for part in ('input', 'corrected')]
                    files.extend([str(receipt), *rrna_reports[name]])
        elif target:
            raise ValueError('--target requires a fixed donor plan')
        if rrna_reference:
            path = Path(rrna_reference).resolve(strict=True)
            if rrna:
                if str(path) != rrna['file']:
                    raise ValueError('Refinement must use the frozen rRNA reference')
            elif pool:
                raise ValueError('Rebuild the unscreened donor panel before enabling rRNA screening')
            else:
                scanner = rescue.rescue_rrna.rna
                rrna = {**scanner.reference(path), 'integration': scanner.checksum(rescue.rescue_rrna.__file__)}
                files.append(rrna['file'])
        if rrna:
            rescue.rescue_rrna.separate(root, [rrna['file']])
        if sources.keys() & transcriptome_sources.keys():
            raise ValueError('A species may occur in only one of the genomic and transcriptome inputs')
        if not sources and not transcriptome_sources:
            raise ValueError('Provide species through --inputs, --rescue-output or --transcriptome-inputs')
        if transcriptome_sources:
            if transcriptome_inputs:
                files.append(str(transcriptome_inputs))
            files.extend(s[k] for s in transcriptome_sources.values()
                         for k in ('fasta', 'transcript_gene_map', 'transcript') if k in s)
        inherited = {k: v for k, v in anchors['request']['parameters'].items() if k.startswith('terminal_')} if anchor_root else {}
        params = {**DEFAULTS, **inherited, **parameters, **short_cds.freeze(min_cds_nt, short_cds_exceptions)}
        if short_cds_exceptions:
            files.append(params['short_cds_exceptions']['path'])
        if params['policy'] not in {'longest', 'conserved'} or params['mode'] not in {'off', 'audit', 'conservative'}:
            raise ValueError('Unknown selection policy/refinement mode')
        if params['isoform_adoption'] not in {'rna_required', 'conservation_supported'}:
            raise ValueError('Unknown isoform adoption policy')
        if params['isoform_adoption'] == 'conservation_supported' and params['policy'] != 'conserved':
            raise ValueError('Conservation-supported isoform adoption requires the conserved selection policy')
        if any(not math.isfinite(float(params[k])) or not 0 <= float(params[k]) <= 1
               for k in ('min_margin', 'minimum_coverage', 'minimum_identity', 'minimum_broad_coverage',
                         'minimum_lower_coverage_identity')):
            raise ValueError('Invalid probability/margin')
        if any(int(params[k]) < 1 for k in ('min_support', 'max_intron', 'max_interval', 'candidate_limit')) or params['padding'] < 0:
            raise ValueError('Invalid resource/evidence bound')
        files += [s[k] for s in sources.values() for k in ('fasta', 'gff', 'genome')]
        prediction_sources = {n: sources[n] for n in genomic_targets} if pool else sources
        profiles = (read_profiles(species_profiles, prediction_sources) if species_profiles else
                    copy.deepcopy(anchors['request'].get('species_profiles', {})) if anchor_root else {})
        for optional in (edges, rna, species_profiles):
            if optional:
                files.append(str(Path(optional).resolve()))
        rna_bams = refinement_rna.discover(rna_bam_dir, prediction_sources) if rna_bam_dir else {}
        files.extend(path for entries in rna_bams.values() for entry in entries for path in entry.values() if path)
        inherited_annevo = anchors['request'].get('annevo') if anchor_root else None
        if inherited_annevo:
            annevo_gene_models.verify_inputs(inherited_annevo)
        annevo_table = annevo_inputs or (inherited_annevo['table'] if inherited_annevo else None)
        annevo = annevo_gene_models.freeze_inputs(annevo_table, prediction_sources) if annevo_table else None
        if annevo:
            annevo_gene_models.verify_inputs(annevo)
            files.extend(annevo['files'])
        inherited_oriongeno = anchors['request'].get('oriongeno') if anchor_root else None
        if inherited_oriongeno:
            annevo_gene_models.verify_inputs(inherited_oriongeno)
        oriongeno = (annevo_gene_models.freeze_inputs(oriongeno_inputs, prediction_sources, engine='oriongeno')
                     if oriongeno_inputs else copy.deepcopy(inherited_oriongeno))
        if oriongeno:
            files.extend(oriongeno['files'])
        genomic_prediction = bool(genomic_targets if pool else sources) and params['mode'] != 'off'
        tool = shutil.which('miniprot') if genomic_prediction else None
        reviews, publications, claimed = {}, {}, set()
        for key, approvals, publication, label in (
            ('split_model_merges', split_model_merges, 'split_model_candidates.json', 'Split model'),
            ('model_repairs', model_repairs, 'model_repair_candidates.json', 'Model repair'),
        ):
            if not approvals:
                continue
            if not receipts or params['mode'] != 'conservative':
                raise ValueError(label + ' approvals require completed --rescue-output and --mode conservative')
            selected, proof = freeze_model_reviews(approvals, anchor_root, receipts, publication, label)
            owners = {(name, owner['gene_id']) for name, candidates in selected.items()
                      for candidate in candidates for owner in candidate['owner_overlap']}
            if owners & claimed:
                raise ValueError('Approved repair and merge share a source gene: ' + str(sorted(owners & claimed)))
            claimed.update(owners)
            reviews[key] = selected
            publications.update(proof)
            files.extend(proof)
        if params['mode'] == 'conservative':
            projected_fissions = {}
            for name, receipt_sha in sorted(receipts.items()):
                path = anchor_root / 'rescued' / name / rescue.rescue_architecture.PUBLICATION
                evidence, expected = read_model_publication(path, receipt_sha, required=False)
                if expected:
                    rows = evidence['fission_paths']
                    files.append(str(path))
                    publications[str(path)] = expected
                else:
                    # Older workers persisted complete one-owner paths in the
                    # verified compact or legacy revision stream.
                    with open_text(Path(sources[name]['gff'])) as handle:
                        ownership = rescue.OwnershipIndex(rescue.original_ownership(handle, rescue.attributes))
                    rows = rescue.rescue_architecture.fission_paths(revision_models({
                        'revision_candidates': revision_candidates, 'revision_model_stores': revision_model_stores},
                        name), name, ownership)
                    del ownership
                    rescue.rescue_architecture.mark_copy_conflicts(rows)
                if rows:
                    projected_fissions[name] = rows
            if projected_fissions:
                reviews['projected_fissions'] = projected_fissions
            for key, publication in (('automatic_model_repairs', 'model_repair_candidates.json'),
                                     ('automatic_split_merges', 'split_model_candidates.json')):
                automatic = {}
                for name, receipt_sha in sorted(receipts.items()):
                    path = anchor_root / 'rescued' / name / publication
                    rows, expected = read_model_publication(path, receipt_sha, required=False)
                    candidates = []
                    for row in rows:
                        if any((name, owner['gene_id']) in claimed for owner in row['owner_overlap']):
                            continue
                        support = row['support']
                        if key == 'automatic_model_repairs':
                            if row['kind'] != 'coding_path':
                                continue
                            support = [hit for hit in support if any(hit.get(k) for k in
                                       ('syntenic_locus', 'reciprocal_locus', 'internal_gap_locus', 'terminal_locus'))]
                        if (len({hit['donor'] for hit in support} - {name}) >= 2
                                or key == 'automatic_split_merges' and same_species_split_hits(row, name)):
                            candidates.append(row)
                    if candidates:
                        automatic[name] = candidates
                        publications[str(path)] = expected
                        files.append(str(path))
                if automatic:
                    reviews[key] = automatic
        split_donor_proteins, split_same_species_loci = freeze_split_donors(
            reviews.get('automatic_split_merges', {}), oriongeno, anchor_root, anchor_plan_sha if anchor_root else None,
            sources, rescue_proof)
        native_split_panel, native_split_publications = {}, {}
        projection_species = {name for name, rows in reviews.get('automatic_split_merges', {}).items()
                              if any(len({hit['donor'] for hit in row['support']} - {name}) >= 2 for row in rows)}
        projection_species.update(reviews.get('projected_fissions', {}))
        if params['mode'] == 'conservative' and (oriongeno or projection_species):
            for name, prediction in (oriongeno or {}).get('predictions', {}).items():
                published = (rescue_split_replay.read_publication(
                    anchor_root, name, anchor_plan_sha, receipts[name], sources[name],
                    oriongeno['files'][prediction['gff']], {**params, **profiles.get(name, {})}, transcriptome_proof)
                    if name in receipts else None)
                if published is not None:
                    native_split_publications[name], proof_files = published
                    files.extend(proof_files)
            native_split_panel, donor_files = freeze_native_split_panel(
                oriongeno, sources, anchor_root, anchor_plan_sha if anchor_root else None,
                anchors['donors'] if anchor_root else {}, rescue_proof, projection_species)
            files.extend(donor_files)
            if native_split_panel:
                guide = (anchors['request'].get('guide_tree_receipt')
                         if not species_tree and anchor_root else None)
                tree = (Path(species_tree).resolve(strict=True) if species_tree else
                        Path(guide).parent / 'guide_tree.nwk' if guide else
                        anchor_root / 'selection.nwk' if anchor_root else None)
                if tree and (species_tree or guide or tree.is_file()):
                    version = transcriptome_proof.read([str(tree)])[str(tree)]
                    if guide and version != anchors['request']['files'].get(str(tree)):
                        raise ValueError('Frozen rescue guide tree changed: ' + str(tree))
                    native_split_panel['sister_clades'] = refinement_native_splits.sister_clades(
                        tree, native_split_panel['donors'], midpoint_root=bool(guide))
                    native_split_panel['tree_rooting'] = 'midpoint' if guide else 'as_supplied'
                    files.append(str(tree))
        accession_evidence = {}
        if accession_rna:
            manifest = Path(accession_rna).resolve(strict=True)
            transcriptome_proof.read([manifest])
            accession_evidence = refinement_accession_rna.read_manifest(manifest, prediction_sources)
            uncovered = set(accession_evidence) - native_split_panel.get('sister_clades', {}).keys()
            if uncovered:
                raise ValueError('Accession RNA requires conservative OrionGeno split assessment with a species tree: '
                                 + ', '.join(sorted(uncovered)))
            files.append(str(manifest))
            files.extend(row[role] for rows in accession_evidence.values() for row in rows
                         for role in refinement_accession_rna.ROLES)
        request = {'schema': SCHEMA, 'sources': sources, 'files': transcriptome_proof.read(files), 'parameters': params,
                   'implementation': implementation(), 'dependencies': dependency_identities(), 'rescue_output': str(anchor_root) if anchor_root else None,
                   'edges': str(Path(edges).resolve()) if edges else None,
                   'rna': str(Path(rna).resolve()) if rna else None, 'species_profiles': profiles,
                   'revision_candidates': revision_candidates,
                   'revision_model_stores': revision_model_stores,
                   'revision_donor_maps': revision_donor_maps,
                   'miniprot': {'path': tool, 'sha256': digest(tool)} if tool else None}
        if short_cds_exceptions:
            table = params['short_cds_exceptions']
            rescue.require_same_key(table['sha256'], request['files'][table['path']])
        if anchor_root:
            rescue.require_same_key(anchor_plan_sha, request['files'][str(anchor_root / 'plan.json')])
        if any(request['files'][path] != expected for path, expected in publications.items()):
            raise ValueError('Reviewed candidate publication changed during planning')
        request.update(reviews)
        if native_split_publications:
            request['native_split_publications'] = native_split_publications
        if native_split_panel:
            request['native_split_panel'] = native_split_panel
        if split_donor_proteins:
            request['split_merge_donor_proteins'] = split_donor_proteins
        if split_same_species_loci:
            request['split_merge_same_species_loci'] = split_same_species_loci
        if rna_bams:
            request['rna_bams'] = rna_bams
        if accession_evidence:
            request['accession_rna'] = accession_evidence
        if annevo:
            request['annevo'] = annevo
        if oriongeno:
            request['oriongeno'] = oriongeno
        if transcriptome_sources:
            request['transcriptome_sources'] = transcriptome_sources
        if pool:
            request['target_species'] = targets
            request['fixed_donors'] = fixed_donors
            request['donor_plan_path'] = donor_plan_path
        if rrna:
            request.update(rrna=rrna, rrna_reports=rrna_reports)
            rescue.rescue_rrna.validate(request)
        if final_audit:
            request['final_audit'] = True
        if protein_evidence and prediction_sources:
            spec = protein_policy.freeze(protein_evidence, root)
            if anchor_root and (prior := anchors['request'].get('protein_decision')):
                rescue.require_same_key(prior['policy']['databases'], spec['policy']['databases'])
            request['protein_decision'] = spec
            request['files'][spec['file']] = spec['digest']
        if not edges and transcriptome_sources and len(sources) + len(transcriptome_sources) > 1:
            diamond = shutil.which('diamond')
            if not diamond:
                raise ValueError('DIAMOND is required to infer transcriptome correspondence')
            request['transcriptome_diamond'] = {'path': diamond, 'sha256': digest(diamond)}
        if not edges and not anchor_root and not transcriptome_sources:
            raise ValueError('A frozen synteny rescue plan or explicit trusted correspondence table is required')
        if genomic_prediction and not tool:
            raise ValueError('miniprot is required for prediction')
        transcriptome_proof.check()
        rescue_proof.check_all()
        path = root / 'plan.json'
        if path.exists():
            previous = json.loads(path.read_text())
            if previous['request'] != request:
                raise ValueError('Frozen refinement plan differs; use a new output directory')
            return previous
        value = {'request': request, 'species': sorted(sources.keys() | transcriptome_sources.keys())}
        atomic_json(path, value, immutable=True)
        rescue.gene_model_output_cleanup.begin(root, 'refinement')
        return value


def target_species(value):
    return value['request'].get('target_species', value['species'])


def donor_cache(request):
    return Path(request['donor_plan_path']).parent.parent / 'gene_model_refinement_donor_cache'


def donor_catalog_key(request, name):
    source = request['sources'][name]
    policy = {}
    if 'rrna' in request:
        policy = {'rrna': request['rrna'], 'reports': [request['files'][p] for p in request['rrna_reports'][name]]}
    return {**policy, 'schema': 1, 'species': name, 'genetic_code': source['genetic_code'],
            'files': {role: request['files'][source[role]] for role in ('fasta', 'gff', 'genome')},
            'implementation': request['implementation'], 'dependencies': request['dependencies']}


def donor_catalog_relative(request, name):
    key = json.dumps(donor_catalog_key(request, name), sort_keys=True).encode()
    return Path('catalog') / hashlib.sha256(key).hexdigest()


def catalog_directory(root, value, name):
    request = value['request']
    if name in request.get('fixed_donors', ()):
        return donor_cache(request) / donor_catalog_relative(request, name)
    return root / 'catalog' / name


def catalog_hashes(root, value):
    return {name: digest(catalog_directory(root, value, name) / 'receipt.json') for name in value['species']}


def load(root, names=None):
    root = Path(root)
    try:
        value = json.loads((root / 'plan.json').read_text())
    except (OSError, ValueError) as exc:
        if _INPUT_SNAPSHOT is not None:
            _INPUT_SNAPSHOT.reject_plan_read(exc)
        raise
    if _INPUT_SNAPSHOT is not None:
        _INPUT_SNAPSHOT.verify_plan(root, value)
    request = value['request']
    rescue.rescue_rrna.validate(request)
    if request['schema'] != SCHEMA or request['implementation'] != implementation() or request['dependencies'] != dependency_identities():
        raise ValueError('Refinement implementation changed; use a new output directory')
    source_paths = {name: [source[k] for k in ('fasta', 'gff', 'genome')]
                    for name, source in request['sources'].items()}
    source_paths.update({name: [source[k] for k in ('fasta', 'transcript_gene_map')]
                         for name, source in request.get('transcriptome_sources', {}).items()})
    species_paths = set(chain.from_iterable(source_paths.values()))
    native_groups = [request.get(engine, {}).get('predictions', {}) for engine in ('annevo', 'oriongeno')]
    species_paths.update(prediction[k] for native in native_groups for prediction in native.values() for k in ('gff', 'receipt'))
    bam_paths = {n: {path for entry in entries for path in entry.values() if path}
                 for n, entries in request.get('rna_bams', {}).items()}
    accession_paths = {n: {entry[role] for entry in entries for role in refinement_accession_rna.ROLES}
                       for n, entries in request.get('accession_rna', {}).items()}
    species_paths.update(chain.from_iterable(bam_paths.values()))
    species_paths.update(chain.from_iterable(accession_paths.values()))
    files = request['files'] if names is None else {p: value for p, value in request['files'].items() if p not in species_paths}
    if names is not None:
        files.update({path: request['files'][path] for name in names for path in source_paths[name]})
        files.update({native[n][k]: request['files'][native[n][k]] for native in native_groups for n in names if n in native for k in ('gff', 'receipt')})
        files.update({path: request['files'][path] for n in names for path in bam_paths.get(n, ())})
        files.update({path: request['files'][path] for n in names for path in accession_paths.get(n, ())})
    if _INPUT_SNAPSHOT is None:
        if digest_paths(files) != files:
            raise ValueError('Frozen refinement input changed')
    else:
        _INPUT_SNAPSHOT.verify_files(files)
    executables = [request.get(key) for key in ('miniprot', 'transcriptome_diamond')]
    executables.append(request.get('native_split_panel', {}).get('executable'))
    for tool in executables:
        if not tool:
            continue
        if _INPUT_SNAPSHOT is not None:
            _INPUT_SNAPSHOT.verify_predictor(tool['path'], tool['sha256'])
        elif digest(tool['path']) != tool['sha256']:
            raise ValueError('Frozen predictor changed: ' + tool['path'])
    return value


def stage(root, relative, key, builder, names=None, prepared_snapshot=None, *, cpus=1, dependency_check=None):
    dependencies = key.get('dependencies', {})
    catalog_deps = dependencies.get('catalog', {})
    value = json.loads((root / 'plan.json').read_text()) if catalog_deps else None
    snapshots = {catalog_directory(root, value, name) / 'receipt.json': expected
                 for name, expected in catalog_deps.items()}
    snapshots.update({root / directory / 'receipt.json': expected
                      for directory, expected in dependencies.get('index', {}).items()})
    for field, directory in (('correspondence', 'correspondence'), ('initial', 'selection_initial'), ('selection', 'selection_final')):
        if field in dependencies:
            snapshots[root / directory / 'receipt.json'] = dependencies[field]
    if 'anchors' in dependencies or 'prepared' in dependencies:
        anchor_root = Path(json.loads((root / 'plan.json').read_text())['request']['rescue_output'])
        for field, directory in (('anchors', 'synteny'), ('prepared', 'prepared')):
            snapshots.update({anchor_root / directory / name / 'receipt.json': expected
                              for name, expected in dependencies.get(field, {}).items()})
    snapshots.update({root / 'predictions' / name / 'receipt.json': expected
                      for name, expected in dependencies.get('predictions', {}).items()})
    if dependencies.get('rescue_workers'):
        request = json.loads((root / 'plan.json').read_text())['request']
        snapshots.update({revision_worker(request, name) / 'receipt.json': expected
                          for name, expected in dependencies['rescue_workers'].items()})
    snapshots = {str(path): expected for path, expected in snapshots.items()}
    prepared_receipts = ({str(prepared_snapshot.root / 'prepared' / name / 'receipt.json'): name
                          for name in dependencies.get('prepared', {})} if prepared_snapshot else {})
    ordinary = {path: expected for path, expected in snapshots.items() if path not in prepared_receipts}
    receipt_snapshot = _RECEIPT_SNAPSHOT

    def guard():
        load(root, names)
        if receipt_snapshot is None:
            rescue.require_same_key(ordinary, digest_paths(ordinary))
        else:
            receipt_snapshot.verify(ordinary)
        if prepared_snapshot is not None:
            try:
                prepared_snapshot.check_all()
                for path, name in prepared_receipts.items():
                    rescue.require_same_key(snapshots[path], prepared_snapshot.receipt_digest(name))
            except (OSError, ValueError) as exc:
                raise ValueError('Stage dependency content changed: prepared annotation') from exc
        for path in snapshots:
            if path in prepared_receipts or receipt_snapshot is not None:
                continue
            directory = Path(path).parent
            receipt = json.loads(Path(path).read_text())
            if not rescue.verified(directory, receipt['key']):
                raise ValueError('Stage dependency content changed: ' + str(directory))

    def measured(tmp):
        start, cpu = time.perf_counter(), time.process_time()
        children_before = resource.getrusage(resource.RUSAGE_CHILDREN)
        builder(tmp)
        children = resource.getrusage(resource.RUSAGE_CHILDREN)
        self_usage = resource.getrusage(resource.RUSAGE_SELF)
        rss_factor = 1024 ** 2 if sys.platform == 'darwin' else 1024
        atomic_json(tmp / 'performance.json', {'builder_wall_seconds': time.perf_counter() - start,
                    'builder_process_cpu_seconds': time.process_time() - cpu,
                    'builder_child_cpu_seconds': children.ru_utime + children.ru_stime - children_before.ru_utime - children_before.ru_stime,
                    'process_lifetime_peak_rss_mib': self_usage.ru_maxrss / rss_factor,
                    'child_lifetime_peak_rss_mib': children.ru_maxrss / rss_factor,
                    'note': 'Builder excludes source/receipt verification; RSS is a lifetime high-water mark, not an isolated stage peak.'})
    def publication_guard():
        if _INPUT_SNAPSHOT is not None:
            load(root, names)
        if receipt_snapshot is not None:
            receipt_snapshot.check(ordinary)
        if prepared_snapshot is not None:
            try:
                prepared_snapshot.check_all()
            except (OSError, ValueError) as exc:
                raise ValueError('Stage dependency content changed: prepared annotation') from exc
        if dependency_check is not None:
            dependency_check()

    options = ({'publication_guard': publication_guard}
               if prepared_snapshot or receipt_snapshot or _INPUT_SNAPSHOT or dependency_check else {})
    if receipt_snapshot is not None:
        options['verify'] = receipt_snapshot.verify_reusable
    if cpus > 1:
        options['hash_workers'] = min(cpus, 4)
    return rescue.stage(root, Path(relative), {'plan': digest(root / 'plan.json'), **key}, measured, guard, **options)


@invocation_cached
def catalog_species(root, value, name, *, cpus=1):
    request = value['request']
    if name in request.get('fixed_donors', ()):
        source = request['sources'][name]

        def build_donor(tmp):
            catalog = build_catalog(name, source['fasta'], source['gff'], source['genome'], source['genetic_code'])
            if request.get('rrna'):
                rescue.rescue_rrna.donor_catalog(request, name, catalog, tmp, cpus=cpus)
            for locus in catalog['loci']:
                locus['fixed_representative'] = True
            write_catalog(catalog, tmp)

        def guard():
            load(root, [name])

        options = {'verify': _RECEIPT_SNAPSHOT.verify_reusable} if _RECEIPT_SNAPSHOT is not None else {}
        return rescue.stage(donor_cache(request), donor_catalog_relative(request, name),
                            donor_catalog_key(request, name), build_donor, guard, publication_guard=guard,
                            shared_cache=True, **options)

    def publish(catalog, tmp):
        if request.get('rrna') and not request.get('fixed_donors'):
            # In a cohort each target can also be a donor. Do not delete input
            # models. A gene-level edge cannot disambiguate its source isoform.
            entries = ((c['candidate_id'], c['cds']) for gene in catalog['loci']
                       for c in gene['candidates'] if c['cds'])
            hits = rescue.rescue_rrna.rna.screen(request['rrna'], entries, tmp / 'rrna_isoforms.tsv', cpus=cpus)
            catalog['rrna_excluded_edges'] = [gene['gene_id'] for gene in catalog['loci']
                                               if any(c['candidate_id'] in hits for c in gene['candidates'])]
        write_catalog(catalog, tmp)

    def build(tmp):
        transcriptome_source = value['request'].get('transcriptome_sources', {}).get(name)
        if transcriptome_source:
            publish(transcriptome.build_catalog(name, transcriptome_source), tmp)
            return
        source = value['request']['sources'][name]
        catalog = build_catalog(name, source['fasta'], source['gff'], source['genome'], source['genetic_code'])
        entries = value['request'].get('rna_bams', {}).get(name, [])
        if value['request']['rna'] or entries:
            evidence = read_table(value['request']['rna']) if value['request']['rna'] else []
            evidence.extend(refinement_rna.evidence_rows(
                name, source['genome'], entries,
                (c for gene in catalog['loci'] if len(gene['candidates']) > 1 or any(
                    c.get('rescue_alternative_coding_path') for c in gene['candidates']) for c in gene['candidates']), tmp))
            rna = rna_path_index(evidence)
            for gene in catalog['loci']:
                for candidate in gene['candidates']:
                    paths = rna_support(candidate, name, rna)
                    candidate['quality']['rna_supported'] = bool(paths)
                    candidate.setdefault('support', {})['rna_paths'] = paths
        params = parameters_for(value['request'], name)
        short_audit = []
        short_cds.filter_catalog(catalog, params, short_audit)
        short_cds.write(tmp, short_audit)
        for gene in catalog['loci']:
            for candidate in gene['candidates']:
                if candidate.get('rescue_alternative_coding_path'):
                    paths = candidate.get('support', {}).get('rna_paths', [])
                    status = 'accepted' if candidate['quality'].get('valid_orf') else 'proposal'
                    set_representative_admission({'candidate': candidate, 'rna_paths': paths, 'status': status}, True, params)
        publish(catalog, tmp)
    return stage(root, Path('catalog') / name, {}, build, [name])


def _build_catalog_worker(root, expected_plan, name):
    with invocation_context():
        value = load(root, [name])
        rescue.require_same_key(expected_plan, value)
        directory = catalog_species(root, value, name)
        receipt = (directory / 'receipt.json').read_bytes()
        request = value['request']
        key = (donor_catalog_key(request, name) if name in request.get('fixed_donors', ())
               else {'plan': rescue.plan_digest(root, value)})
        rescue.require_same_key(key, json.loads(receipt)['key'])
        return directory, hashlib.sha256(receipt).hexdigest()


def _build_catalogs(root, value, names, cpus):
    """Build independent cold catalogs within the command's resources."""
    # Serial catalog builds can use the full CPU budget for each BLAST
    # screen. Concurrent catalog workers each run one BLAST at a time.
    def serial():
        return [catalog_species(root, value, name, cpus=cpus) for name in names]

    budget = os.environ.get('GG_MEM_TOOL_GB', '')
    if cpus < 2 or len(names) < 2 or not budget.isdecimal() or int(budget) < 8:
        return serial()

    directories = {name: catalog_directory(root, value, name) for name in names}
    missing = [name for name, directory in directories.items() if not (directory / 'receipt.json').is_file()]
    if len(missing) < 2:
        return serial()

    # Estimate Python object storage from the annotation inputs, leaving space
    # for the parent and decompression. RNA read evidence has a separate working set.
    request = value['request']
    assemblies = request.get('transcriptome_sources', {})
    rna_bams = request.get('rna_bams', {})
    annotation_sizes = {}
    for name in missing:
        if request.get('rna') or rna_bams.get(name):
            return serial()
        if name in assemblies:
            source, fields = assemblies[name], ('fasta', 'transcript_gene_map')
        else:
            source, fields = request['sources'][name], ('fasta', 'gff')
        annotation_sizes[name] = sum(Path(source[field]).stat().st_size for field in fields)
    workers = min(cpus, len(missing), 8)
    # Start larger builds first so one late catalog cannot strand the other workers.
    build_order = sorted(missing, key=annotation_sizes.__getitem__, reverse=True)
    available = (int(budget) - 4) * 1024 ** 3
    while workers > 1 and sum(annotation_sizes[name] for name in build_order[:workers]) * 64 > available:
        workers -= 1
    if workers < 2:
        return serial()

    cold = set(missing)
    for name in names:
        if name not in cold:
            directories[name] = catalog_species(root, value, name)

    pending, receipts = deque(), {}
    with supervised_pool(max_workers=workers) as executor:
        for name in build_order:
            pending.append(executor.submit(_build_catalog_worker, root, value, name))
            if len(pending) >= workers * 2:
                directory, sha = pending.popleft().result()
                receipts[directory / 'receipt.json'] = sha
        for future in pending:
            directory, sha = future.result()
            receipts[directory / 'receipt.json'] = sha
    if _RECEIPT_SNAPSHOT is not None:
        _RECEIPT_SNAPSHOT.verify(receipts)
    return list(directories.values())


@invocation_cached
def catalog_index(root, value, predictions=False, *, cpus=1):
    dependencies = {}
    if predictions:
        initial_db = catalog_index(root, value, cpus=cpus)
        initial_receipt = (initial_db.parent / 'receipt.json').read_bytes()
        initial_record = json.loads(initial_receipt)
        initial_files = initial_record['files']
        dependencies['index'] = {'catalog_index': hashlib.sha256(initial_receipt).hexdigest()}
        for name in target_species(value):
            predict_species(root, value, name, cpus)
        dependencies['predictions'] = {n: digest(root / 'predictions' / n / 'receipt.json') for n in target_species(value)}
    else:
        directories = _build_catalogs(root, value, value['species'], cpus)
    dependencies['catalog'] = catalog_hashes(root, value)
    if predictions and initial_record['key']['dependencies']['catalog'] != dependencies['catalog']:
        raise ValueError('Initial refinement index catalog receipts changed before final indexing')

    def build(tmp):
        if predictions:
            raw_summary = (initial_db.parent / 'summary.json').read_bytes()
            if hashlib.sha256(raw_summary).hexdigest() != initial_files['summary.json']:
                raise ValueError('Initial refinement index summary changed during copying')
            summary = json.loads(raw_summary)
            overlays = catalog_prediction_overlays(root, target_species(value))
            first_overlay = next(overlays, None)
            summary['accepted_prediction_count'] = 0
        # Without accepted predictions a verified sequential copy is all the
        # final index needs. Keep SQLite updates on local scratch when present.
        scratch = (contextlib.nullcontext(tmp) if predictions and first_overlay is None
                   else scratch_build_directory(tmp))
        with scratch as work:
            db = work / 'loci.sqlite3'
            if predictions:
                copy_refinement_index(initial_db, db, initial_files[db.name])
                if first_overlay is not None:
                    apply_catalog_predictions(db, summary, chain((first_overlay,), overlays))
            else:
                summary = build_store(directories, db)
            if work != tmp:
                shutil.copyfile(db, tmp / db.name)
            if work != tmp or predictions:
                with (tmp / db.name).open('rb') as handle:
                    os.fsync(handle.fileno())
        summary['database'] = str((root / ('catalog_index_final' if predictions else 'catalog_index') / 'loci.sqlite3').resolve())
        atomic_json(tmp / 'summary.json', summary)
    directory = stage(root, 'catalog_index_final' if predictions else 'catalog_index', {'dependencies': dependencies}, build)
    return directory / 'loci.sqlite3'


def catalog_prediction_overlays(root, species):
    for name in species:
        by_gene = defaultdict(list)
        for model in stream_json_array(root / 'predictions' / name / 'predictions.json'):
            if model['status'] == 'accepted':
                by_gene[model['gene_id']].append(model['candidate'])
        for gene, candidates in by_gene.items():
            yield name, gene, candidates


def apply_catalog_predictions(db, summary, overlays):
    accepted_count = 0
    with contextlib.closing(sqlite3.connect(db)) as connection, connection:
        for name, gene, candidates in overlays:
            locus = load_locus(connection, name, gene)
            locus['candidates'].extend(candidates)
            connection.executemany('INSERT INTO candidate_owners(species,candidate_id,gene_id) VALUES(?,?,?)',
                                   ((name, candidate['candidate_id'], gene) for candidate in candidates))
            serialized = json.dumps(locus, sort_keys=True)
            connection.execute('UPDATE loci SET json=? WHERE species=? AND gene_id=?', (serialized, name, gene))
            accepted_count += len(candidates)
            summary['max_locus_json_bytes'] = max(summary['max_locus_json_bytes'], len(serialized.encode()))
    summary['accepted_prediction_count'] = accepted_count
    summary['candidate_count'] += accepted_count


def copy_refinement_index(source, destination, expected_sha256):
    """Copy and check a receipted refinement index in one pass."""
    checksum = hashlib.sha256()
    with source.open('rb') as original, destination.open('wb') as copy_file:
        for chunk in iter(lambda: original.read(1024 * 1024), b''):
            copy_file.write(chunk)
            checksum.update(chunk)
    if checksum.hexdigest() != expected_sha256:
        raise OSError('Copied refinement SQLite index differs from its source database')


def _flanked_locus_pairs(db, species_a, species_b, anchor_pairs, position_index, params):
    """Pair existing nonanchor loci only between two conserved anchors."""
    def interior(species, left, right):
        positions, tracks = position_index[species]
        a, b = positions[left], positions[right]
        if a['seqid'] != b['seqid']:
            return []
        low, high = sorted((a, b), key=lambda g: g['start'])
        start, end = low['end'], high['start']
        if end <= start or end - start > params['max_interval']:
            return []
        starts, genes = tracks[a['seqid']]
        found = [g for g in genes[bisect.bisect_left(starts, start):bisect.bisect_left(starts, end)] if g['end'] <= end]
        return found if a['start'] < b['start'] else list(reversed(found))
    for left, right in zip(anchor_pairs, anchor_pairs[1:], strict=False):
        if None in (*left, *right):
            continue
        a = interior(species_a, left[0], right[0])
        b = interior(species_b, left[1], right[1])
        if not a or len(a) != len(b) or len(a) > 8:
            continue
        for ga, gb in zip(a, b, strict=True):
            la, lb = load_locus(db, species_a, ga['gene_id']), load_locus(db, species_b, gb['gene_id'])
            ca = max(la['candidates'], key=lambda c: c.get('corrected_cds_length', len(c['cds'])))
            cb = max(lb['candidates'], key=lambda c: c.get('corrected_cds_length', len(c['cds'])))
            yield (species_a, species_b, ga['gene_id'], gb['gene_id'], left, right), (ca, cb)


def _flanked_edge(context, score, params):
    if score.bounded or score.identity < params['minimum_identity'] or min(score.coverage_a, score.coverage_b) < 0.75:
        return None
    species_a, species_b, ga, gb, left, right = context
    return dict(species_a=species_a, gene_a=ga, species_b=species_b, gene_b=gb, weight=0.8, ambiguous=False,
                evidence={'kind': 'two_flanking_anchors', 'left': list(left), 'right': list(right),
                          'identity': score.identity, 'coverage_a': score.coverage_a, 'coverage_b': score.coverage_b})


def infer_flanked_loci(db, species_a, species_b, anchor_pairs, position_index, params):
    """Require independent coding similarity after pairing equal bounded ranks."""
    return [edge for context, (ca, cb) in _flanked_locus_pairs(db, species_a, species_b, anchor_pairs, position_index, params)
            if (edge := _flanked_edge(context, pair_score(ca, cb), params)) is not None]


def uses_rescue_correspondence(request):
    return bool(request['rescue_output'] and (not request['edges'] or request.get('transcriptome_sources')))


@invocation_cached
def correspondence(root, value, cpus=1, comparison_cache=None):
    db = catalog_index(root, value, cpus=cpus)
    request = value['request']
    anchor_root = Path(request['rescue_output']) if request['rescue_output'] else None
    if uses_rescue_correspondence(request):
        anchor_plan = rescue.load(anchor_root, inspect_only=True)
        with PreparedSnapshot(anchor_root, anchor_plan, rescue) as snapshot:
            return _correspondence(root, value, db, cpus, comparison_cache, anchor_plan, snapshot)
    return _correspondence(root, value, db, cpus, comparison_cache)


def refinement_comparison(anchor_root, plan, job, prepared, cpus, comparison_cache, *, rebuild):
    """Consume a complete comparison under its producer's frozen input key."""
    directory = anchor_root / 'synteny' / job['id']
    key = rescue.comparison_key(anchor_root, job, prepared)
    proof = _RECEIPT_SNAPSHOT
    verify = (proof.verify_reusable if proof is not None else
              functools.partial(rescue.verified, hash_workers=min(cpus, 4)))
    if not verify(directory, key):
        if not rebuild or 'locuskit' not in plan['request']['tools']:
            raise ValueError('Missing or corrupt frozen rescue comparison: ' + job['id']
                             + '. Restore it using the original rescue plan.')
        rescue.synteny(anchor_root, plan, job['index'], cpus, comparison_cache, prepared_snapshot=prepared)
        if not verify(directory, key):
            raise ValueError('Unverified synteny comparison: ' + job['id'])
    path = directory / 'receipt.json'
    receipt = path.read_bytes()
    expected = hashlib.sha256(receipt).hexdigest()
    if proof is not None:
        proof.check({path: expected})
    if json.loads(receipt).get('key') != key:
        raise ValueError('Unverified synteny comparison: ' + job['id'])
    return expected


def _correspondence(root, value, db, cpus, comparison_cache, anchor_plan=None, prepared_snapshot=None):
    request = value['request']
    dependencies = {'catalog': catalog_hashes(root, value),
                    'index': {db.parent.name: digest(db.parent / 'receipt.json')}}
    anchor_root = Path(request['rescue_output']) if request['rescue_output'] else None
    jobs = []
    if anchor_plan is not None:
        jobs = [j for j in anchor_plan['synteny_jobs'] if j['a'] != j['b']]
        dependencies['anchors'] = {
            job['id']: refinement_comparison(anchor_root, anchor_plan, job, prepared_snapshot, cpus,
                                             comparison_cache, rebuild='fixed_donors' not in request)
            for job in jobs}
        dependencies['prepared'] = {}
        anchor_species = sorted({job[side] for job in jobs for side in ('a', 'b')})
        if 'fixed_donors' not in request:
            anchor_species = sorted(request['sources'])
        for name in anchor_species:
            prepared_snapshot.prepared(name)
            dependencies['prepared'][name] = prepared_snapshot.receipt_digest(name)
    def build(tmp):
        edges = []
        sequence_edges = set()
        if request['edges']:
            valid = defaultdict(set)
            excluded = set()
            for species in set(target_species(value)) & request['sources'].keys():
                metadata = json.loads((catalog_directory(root, value, species) / 'catalog_metadata.json').read_text())
                excluded.update((species, gene) for gene in metadata.get('withheld_short_loci', ()))
            for species in request.get('rrna_reports', ()):
                metadata = json.loads((catalog_directory(root, value, species) / 'catalog_metadata.json').read_text())
                excluded.update((species, gene) for gene in metadata.get('withheld_rrna_loci', ()))
            for species, gene in iter_locus_keys(db):
                valid[species].add(gene)
            for row in read_table(request['edges']):
                a, b, ga, gb = (row[k] for k in ('species_a', 'species_b', 'gene_a', 'gene_b'))
                if a == b or ((a, ga) not in excluded and ga not in valid.get(a, set())) or (
                        (b, gb) not in excluded and gb not in valid.get(b, set())):
                    raise ValueError('Correspondence references absent locus or same species: ' + str(row))
                weight = float(row.get('weight') or 1)
                if not math.isfinite(weight) or weight <= 0 or weight > 1:
                    raise ValueError('Invalid correspondence weight')
                if (a, ga) in excluded or (b, gb) in excluded:
                    continue
                sequence_only = any(n in request.get('transcriptome_sources', {}) for n in (a, b))
                ambiguity = (row.get('ambiguous') or '').strip().lower()
                if sequence_only:
                    pair = tuple(sorted(((a, ga), (b, gb))))
                    if pair in sequence_edges or ambiguity not in {'', '0', '1', 'false', 'true', 'no', 'yes'}:
                        raise ValueError('Duplicate or malformed transcriptome correspondence: ' + str(row))
                    sequence_edges.add(pair)
                edges.append(dict(species_a=a, gene_a=ga, species_b=b, gene_b=gb, weight=weight,
                                  evidence=row.get('evidence') or ('user_frozen_orthology' if sequence_only else 'user_frozen_synteny'),
                                  ambiguous=ambiguity in {'1', 'true', 'yes'}))
                if sequence_only:
                    edges[-1]['comparison_basis'] = 'protein_alignment'
        if anchor_plan is not None:
            aliases, position_index = {}, {}
            for n in anchor_species:
                prepared_snapshot.check([n])
                lookup, positions, tracks = {}, {}, defaultdict(list)
                for g in iter_loci(db, n):
                    for token in {g['gene_id'], g['gene_id'].removeprefix(n + '_'),
                                  *(c['source_gene_id'] for c in g['candidates']), *(c.get('gene_token', '') for c in g['candidates'])}:
                        if token in lookup and lookup[token] != g['gene_id']:
                            raise ValueError('Ambiguous gene alias: ' + token)
                        lookup[token] = g['gene_id']
                    blocks = [b for c in g['candidates'] for b in c['blocks']]
                    if not blocks:
                        continue
                    position = dict(gene_id=g['gene_id'], seqid=g['seqid'], start=min(b[0] for b in blocks),
                                    end=max(b[1] for b in blocks))
                    positions[g['gene_id']] = position
                    tracks[g['seqid']].append(position)
                aliases[n] = {r['jcvi_id']: lookup.get(r['locus_id']) or lookup.get(r['original_id'])
                              for r in read_table(anchor_root / 'prepared' / n / 'genes.id_map.tsv') if r['status'] == 'selected'}
                ordered = {seqid: sorted(genes, key=lambda g: g['start']) for seqid, genes in tracks.items()}
                position_index[n] = positions, {seqid: ([g['start'] for g in genes], genes) for seqid, genes in ordered.items()}
            def score_inputs(connection):
                for job in jobs:
                    directory = anchor_root / 'synteny' / job['id']
                    if _RECEIPT_SNAPSHOT is None:
                        blocks = json.loads((directory / 'blocks.json').read_text())
                    else:
                        present, blocks = _RECEIPT_SNAPSHOT.read_json_member(
                            directory / 'receipt.json', dependencies['anchors'][job['id']], 'blocks.json')
                        if not present:
                            raise ValueError('Synteny comparison has no receipted blocks')
                    for block in blocks:
                        anchor_pairs = [(aliases[job['a']].get(a), aliases[job['b']].get(b)) for a, b in block]
                        yield from _flanked_locus_pairs(connection, job['a'], job['b'], anchor_pairs,
                                                        position_index, request['parameters'])
                        # Emit anchor evidence after its block's flanked pairs,
                        # preserving which evidence wins a duplicate edge.
                        yield (job, anchor_pairs), None

            with store_connection(db) as connection:
                for context, score in _ordered_scores(score_inputs(connection), pair_score, (), cpus):
                    if score is not None:
                        edge = _flanked_edge(context, score, request['parameters'])
                        if edge is not None:
                            edges.append(edge)
                        continue
                    job, anchor_pairs = context
                    for i, (ga, gb) in enumerate(anchor_pairs):
                        if not ga or not gb:
                            continue
                        # Boundary anchors lack two independent flanks and are audit-only.
                        edges.append(dict(species_a=job['a'], gene_a=ga, species_b=job['b'], gene_b=gb,
                                          weight=1.0, evidence={'comparison': job['id'], 'anchors': len(anchor_pairs),
                                                              'left_flank': i > 0, 'right_flank': i + 1 < len(anchor_pairs)},
                                          ambiguous=i == 0 or i + 1 == len(anchor_pairs)))
        if request.get('transcriptome_diamond'):
            with contextlib.ExitStack() as stack:
                scratch = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix='transcriptome-proteins-', dir=tmp)))
                executable = request['transcriptome_diamond']['path']
                if 'target_species' in request:
                    target, = request['target_species']
                    donors = request['fixed_donors']
                    edges.extend(refinement_transcriptome_edges.fixed_panel_edges(
                        db, target, donors, executable, request['parameters'], scratch, cpus, donor_cache(request),
                        {n: donor_catalog_key(request, n) for n in donors}, lambda: load(root)))
                else:
                    edges.extend(refinement_transcriptome_edges.infer_edges(
                        db, value['species'], request['transcriptome_sources'], executable,
                        request['parameters'], scratch, cpus))
        blocked = set()
        if request.get('rrna') and not request.get('fixed_donors'):
            for species in value['species']:
                metadata = json.loads((catalog_directory(root, value, species) / 'catalog_metadata.json').read_text())
                blocked.update((species, gene) for gene in metadata['rrna_excluded_edges'])
        unique = {}
        for e in edges:
            key = tuple(sorted(((e['species_a'], e['gene_a']), (e['species_b'], e['gene_b']))))
            if blocked and not blocked.isdisjoint(key):
                continue
            old = unique.get(key)
            if old is None or old['ambiguous'] and not e['ambiguous']:
                unique[key] = e
        edges = [unique[k] for k in sorted(unique)]
        neighbors = defaultdict(set)
        for e in edges:
            if not e['ambiguous']:
                neighbors[(e['species_a'], e['gene_a'], e['species_b'])].add(e['gene_b'])
                neighbors[(e['species_b'], e['gene_b'], e['species_a'])].add(e['gene_a'])
        for e in edges:
            if len(neighbors[e['species_a'], e['gene_a'], e['species_b']]) > 1 or len(neighbors[e['species_b'], e['gene_b'], e['species_a']]) > 1:
                e['ambiguous'] = True
        atomic_json(tmp / 'edges.json', edges)
        atomic_json(tmp / 'donor_species.json', correspondence_donor_species(edges))
        atomic_json(tmp / 'summary.json', {'edges': len(edges), 'ambiguous': sum(e['ambiguous'] for e in edges)})
    return stage(root, 'correspondence', {'dependencies': dependencies}, build,
                 prepared_snapshot=prepared_snapshot)


def correspondence_donor_species(edges):
    """Project the final nonambiguous edges without changing source guards."""
    donors = defaultdict(set)
    for edge in edges:
        if not edge['ambiguous']:
            a, b = edge['species_a'], edge['species_b']
            donors[a].add(b)
            donors[b].add(a)
    return {name: sorted(values) for name, values in sorted(donors.items())}


def prediction_donor_names(directory, name, species):
    """Use a verified additive projection; old publications retain edge scan."""
    path = directory / 'receipt.json'
    expected = digest(path)
    if _RECEIPT_SNAPSHOT is not None:
        present, donors = _RECEIPT_SNAPSHOT.read_json_member(path, expected, 'donor_species.json')
    else:
        # Outside an explicit command, keep ordinary full verification and
        # discard this single-use read fence immediately.
        with ReceiptSnapshot(rescue.verified) as proof:
            present, donors = proof.read_json_member(path, expected, 'donor_species.json')
    if not present:
        donors = correspondence_donor_species(json.loads((directory / 'edges.json').read_text()))
    if (not isinstance(donors, dict) or not set(donors) <= set(species)
            or any(not isinstance(values, list) or any(not isinstance(value, str) for value in values)
                   or values != sorted(set(values)) or not set(values) <= set(species)
                   for values in donors.values())):
        raise ValueError('Invalid correspondence donor species projection')
    return sorted({name, *donors.get(name, [])})


@invocation_cached
def select(root, value, predictions=False, *, cpus=1):
    db = catalog_index(root, value, predictions, cpus=cpus)
    directory = correspondence(root, value, cpus)
    params = value['request']['parameters']
    dependencies = {'correspondence': digest(directory / 'receipt.json'),
                    'catalog': catalog_hashes(root, value),
                    'index': {db.parent.name: digest(db.parent / 'receipt.json')}}
    if predictions:
        dependencies['predictions'] = {n: digest(root / 'predictions' / n / 'receipt.json') for n in target_species(value)}
        initial = select(root, value, cpus=cpus)
        dependencies['initial'] = digest(initial / 'receipt.json')

    def build(tmp):
        if predictions:
            count = json.loads((db.parent / 'summary.json').read_text())['accepted_prediction_count']
            assembly_only = set(target_species(value)) <= value['request'].get('transcriptome_sources', {}).keys()
            if assembly_only and count != 0:
                raise ValueError('Assembly-only target has an unexpected genomic prediction')
            if count == 0:
                # Correspondence and indexed coding loci are unchanged. All
                # same-coordinate repairs require an accepted prediction.
                for filename in ('selection.json', 'representative_map.tsv'):
                    shutil.copyfile(initial / filename, tmp / filename)
                return
        edges = json.loads((directory / 'edges.json').read_text())
        # Graph components read loci in an order that is expensive on shared
        # storage. Verify one sequential copy before opening it for selection.
        scratch_context = (scratch_build_directory(db.parent) if 'fixed_donors' in value['request']
                           else contextlib.nullcontext(db.parent))
        with scratch_context as scratch:
            selection_db = db
            if scratch != db.parent:
                receipt = (db.parent / 'receipt.json').read_bytes()
                if hashlib.sha256(receipt).hexdigest() != dependencies['index'][db.parent.name]:
                    raise ValueError('Refinement index receipt changed before selection')
                selection_db = scratch / db.name
                copy_refinement_index(db, selection_db, json.loads(receipt)['files'][db.name])
            selection = select_from_store(selection_db, edges, policy=params['policy'], min_margin=params['min_margin'],
                                          min_support=params['min_support'], candidate_limit=params['candidate_limit'])
        if predictions:
            repairs = (row for name in target_species(value)
                       for row in stream_json_array(root / 'predictions' / name / 'predictions.json')
                       if row.get('same_coordinate_source_repair'))
            selection = apply_same_coordinate_repairs(selection, repairs)
        atomic_json(tmp / 'selection.json', selection)
        rescue.write_tsv(tmp / 'representative_map.tsv', MAP_FIELDS,
                         [[r.get(k, '') for k in MAP_FIELDS] for r in selection['selections']])
    return stage(root, 'selection_final' if predictions else 'selection_initial', {'dependencies': dependencies}, build, cpus=cpus)


def complete_rna_paths(rows):
    for row in rows:
        blocks = row['cds_blocks']
        if isinstance(blocks, str):
            blocks = json.loads(blocks)
        if not isinstance(blocks, list) or not blocks or row['strand'] not in {'+', '-'}:
            raise ValueError('Invalid whole coding RNA path')
        if any(not isinstance(b, list) or len(b) != 2 or any(type(v) is not int for v in b) or b[0] < 0 or b[1] <= b[0] for b in blocks):
            raise ValueError('RNA coding intervals require integer zero-based half-open coordinates')
        if any((a[1] > b[0] if row['strand'] == '+' else b[1] > a[0]) for a, b in zip(blocks, blocks[1:], strict=False)):
            raise ValueError('RNA coding intervals must be disjoint and in transcript order')
        count = int(row.get('count') or 1)
        if count > 0:
            yield (row['species'], row['seqid'], row['strand'], tuple(map(tuple, blocks))), row, count


def rna_path_index(rows):
    """Index complete coding paths once; junctions alone never supply support."""
    if isinstance(rows, dict):
        return rows
    index = defaultdict(set)
    for key, row, _ in complete_rna_paths(rows):
        index[key].add(row.get('transcript_id') or 'rna_path')
    return {key: sorted(values) for key, values in index.items()}


def rna_witness_counts(rows):
    counts = defaultdict(dict)
    for key, row, count in complete_rna_paths(rows):
        molecule = row.get('read_name') or row.get('transcript_id') or 'rna_path'
        counts[key][molecule] = max(counts[key].get(molecule, 0), count)
    return {key: sum(witnesses.values()) for key, witnesses in counts.items()}


def rna_candidate_key(candidate, name):
    return name, candidate['seqid'], candidate['strand'], tuple(tuple(b[:2]) for b in candidate['blocks'])


def rna_support(candidate, name, rows):
    return list(rna_path_index(rows).get(rna_candidate_key(candidate, name), ()))


def annotation_ownership_spans(gff_path, catalog):
    owners = {c[key]: g['gene_id'] for g in catalog['loci'] for c in g['candidates']
              for key in ('source_gene_id', 'source_transcript_id', 'gene_token') if c.get(key)}
    spans = {}
    with open_text(Path(gff_path)) as handle:
        for line in handle:
            if line.rstrip('\r\n') == '##FASTA':
                break
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip().split('\t')
            if len(f) != 9:
                raise ValueError('Invalid annotation row')
            parsed = parse_gff_attributes(f[8], keys=OWNERSHIP_ATTRIBUTES)
            attr = {key: values[0] for key, values in parsed.items() if values}
            identifier = attr.get('ID', attr.get('transcript_id', attr.get('gene_id', '')))
            declared = parsed.get('Parent', ()) + parsed.get('gene_id', ()) + parsed.get('transcript_id', ())
            if (f[2].lower().endswith(('gene', 'rna', 'transcript')) or f[2] in {'CDS', 'exon'}
                    or identifier in owners or parsed.get('gene_id') or parsed.get('transcript_id')
                    or any(token in owners for token in declared)):
                fallback = attr.get('gene_id') or next(iter(parsed.get('Parent', ())), identifier)
                owner = owners.get(identifier) or next((owners[p] for p in declared if p in owners), 'annotation:' + fallback)
                # Opposite-strand annotation is not ownership of this coding
                # path. Unknown strand retains the conservative span gate.
                strand = f[6] if f[6] in {'+', '-'} else '.'
                key = f[0], owner, strand
                start, end = int(f[3]) - 1, int(f[4])
                previous = spans.get(key, (start, end))
                spans[key] = min(previous[0], start), max(previous[1], end)
    coding = defaultdict(list)
    for gene in catalog['loci']:
        if gene.get('ambiguous_coordinates') or any(c.get('quality', {}).get('structure_problem') for c in gene['candidates']):
            continue
        for candidate in gene['candidates']:
            coding[gene['gene_id'], candidate.get('seqid', gene['seqid']),
                   candidate.get('strand', gene['strand'])].extend(candidate['blocks'])
    result = []
    for (seqid, owner, strand), (start, end) in sorted(spans.items()):
        row = {'seqid': seqid, 'start': start, 'end': end, 'gene_id': owner, 'strand': strand}
        # For a reconstructed coding locus, an intron/UTR overlap alone does
        # not fuse coding models. Noncoding or unbound owners keep full spans.
        blocks = coding.get((owner, seqid, strand), []) if strand != '.' else []
        if blocks:
            row['cds_blocks'] = sorted({tuple(b[:2]) for b in blocks})
        result.append(row)
    return result


def set_representative_admission(row, valid_original, params):
    """Set the independent adoption gate without changing prediction evidence."""
    conservation_adoption = (valid_original and not row['rna_paths']
                             and params.get('isoform_adoption', 'rna_required') == 'conservation_supported'
                             and params['policy'] == 'conserved')
    quality = row['candidate']['quality']
    quality['representative_eligible'] = row['status'] == 'accepted' and (bool(row['rna_paths']) or not valid_original or conservation_adoption)
    quality.pop('representative_admission', None)
    if conservation_adoption:
        quality['representative_admission'] = 'conservation_supported'


def same_coordinate_source_owner(model, gene, genetic_code):
    """Identify one source-invalid, otherwise complete exact genomic path."""
    if gene.get('ambiguous_coordinates') or not isinstance(genetic_code, int) or isinstance(genetic_code, bool):
        return None
    shape = (model['seqid'], model['strand'], tuple(tuple(b) for b in model['cds']))
    matches = [c for c in gene['candidates'] if
               (c.get('seqid', gene['seqid']), c.get('strand', gene['strand']),
                tuple(tuple(b) for b in c['blocks'])) == shape]
    if len(matches) != 1:
        return None
    original = matches[0]
    quality = original.get('quality', {})
    sources = original.get('source_cds', [])
    if (original.get('origin') != 'original' or not quality.get('sequence_mismatch')
            or original.get('cds') != model.get('sequence') or len(sources) != 1
            or not sources[0].get('cds') or sources[0].get('sequence_agreement') is not False
            or sources[0]['cds'] == original['cds']):
        return None
    prohibited = ('partial', 'annotated_partial', 'phase_conflict', 'phase_unknown',
                  'phase_unresolved', 'internal_stop', 'ambiguous', 'invalid_base',
                  'incomplete_codon', 'translation_uncertain', 'structure_problem',
                  'annotated_exception', 'annotated_pseudogene', 'translation_exception',
                  'sequence_exception', 'frameshift', 'ownership_conflict')
    if any(quality.get(flag) for flag in prohibited):
        return None
    probe = copy.deepcopy(original)
    probe['quality']['sequence_mismatch'] = False
    try:
        fresh = validate_candidate(probe, genetic_code)
    except (TypeError, ValueError):
        return None
    if not fresh.get('valid_orf') or any(fresh.get(flag) for flag in prohibited):
        return None
    return original


def apply_same_coordinate_repairs(selection, prediction_rows):
    """Update a newly built selection in place, retaining bounded graph audit."""
    repairs = defaultdict(list)
    for row in prediction_rows:
        proof = row.get('same_coordinate_source_repair')
        candidate = row.get('candidate', {})
        if (row.get('status') != 'accepted' or not isinstance(proof, dict)
                or proof.get('schema') != 1 or not proof.get('baseline_candidate_id')
                or proof.get('minimum_external_species', 0) < 2
                or len(set(proof.get('independent_external_species', []))) < proof['minimum_external_species']
                or not candidate.get('quality', {}).get('valid_orf')
                or not candidate.get('quality', {}).get('representative_eligible')
                or hashlib.sha256(candidate.get('cds', '').encode()).hexdigest() != proof.get('genomic_cds_sha256')
                or candidate.get('source_transcript_id') != proof.get('source_transcript_id')):
            continue
        shape = (candidate.get('seqid'), candidate.get('strand'),
                 tuple(tuple(b) for b in candidate.get('blocks', [])))
        if hashlib.sha256(json.dumps(shape).encode()).hexdigest() != proof.get('coding_key'):
            continue
        probe = copy.deepcopy(candidate)
        try:
            fresh = validate_candidate(probe, proof.get('genetic_code'))
        except (TypeError, ValueError):
            continue
        if not fresh.get('valid_orf') or not fresh.get('usable'):
            continue
        repairs[proof['species'], row['gene_id']].append(row)
    applied = {}
    for decision in selection['selections']:
        matches = repairs.get((decision['species'], decision['gene_id']), [])
        if len(matches) != 1:
            continue
        row = matches[0]
        proof = row['same_coordinate_source_repair']
        if decision['candidate_id'] not in {proof['original_candidate_id'], row['candidate']['candidate_id']}:
            continue
        previous = copy.deepcopy(decision)
        baseline = proof['baseline_candidate_id']
        applied[decision['species'], decision['gene_id']] = {
            'species': decision['species'], 'gene_id': decision['gene_id'],
            'original_candidate_id': decision['candidate_id'],
            'final_candidate_id': row['candidate']['candidate_id'],
            'baseline_candidate_id': baseline, 'source_selected_flags': [],
            'change_count_delta': (int(row['candidate']['candidate_id'] != baseline)
                                   - int(decision['candidate_id'] != baseline))}
        decision.update(candidate_id=row['candidate']['candidate_id'], status='sequence_repaired',
                        reason='trusted_same_coordinate_genome_cds',
                        source_correspondence_decision=previous,
                        same_coordinate_source_repair=copy.deepcopy(proof),
                        orthology='unassigned', expected_copy='unassigned')
    if not applied:
        return selection
    # Retain only original flags for repaired loci, not a second scores table.
    for score in selection.get('scores', []):
        audit = applied.get((score['species'], score['gene_id']))
        if audit is not None:
            audit['source_selected_flags'].append(
                {'candidate_id': score['candidate_id'], 'selected': score['selected']})
            score['selected'] = score['candidate_id'] == audit['final_candidate_id']
    if isinstance(selection.get('metrics'), dict):
        selection['source_correspondence_metrics'] = dict(selection['metrics'])
        selection['metrics'] = dict(selection['metrics'])
        if 'changed_representatives' in selection['metrics']:
            selection['metrics']['changed_representatives'] += sum(
                audit['change_count_delta'] for audit in applied.values())
        selection['metrics']['same_coordinate_sequence_repairs'] = len(applied)
    selection['same_coordinate_repair_audit'] = list(applied.values())
    return selection


def introduces_short_intron(path, originals, minimum):
    """Compare half-open CDS junction coordinates on the same contig and strand."""
    short = {(a, b) for a, b in transcript_repairs_module.junctions(path['cds'])
             if 0 < b - a < minimum}
    if not short:
        return False
    for original in originals:
        if original.get('seqid') == path['seqid'] and original.get('strand') == path['strand']:
            short.difference_update(transcript_repairs_module.junctions(original['blocks']))
            if not short:
                return False
    return True


def classify_predictions(models, catalog, edges, params, rna_rows, genome_hash, *, short_audit=None):
    """Require target ownership, intact genomic ORF and independent support."""
    rna_rows = rna_path_index(rna_rows)
    models = iter(models)
    try:
        first_model = next(models)
    except StopIteration:
        return []
    loci = {g['gene_id']: g for g in catalog['loci']}
    # Freeze the same species/locus predicates once. Scanning a cohort-wide
    # correspondence graph for every predicted coding path is quadratic.
    ambiguous_loci, trusted_donors = set(), defaultdict(set)
    for edge in edges:
        for side, other in (('a', 'b'), ('b', 'a')):
            if edge['species_' + side] != catalog['species']:
                continue
            gene = edge['gene_' + side]
            if edge.get('ambiguous'):
                ambiguous_loci.add(gene)
            else:
                trusted_donors[gene].add(edge['species_' + other])
    tracks = defaultdict(list)
    for g in loci.values():
        blocks = [b for c in g['candidates'] for b in c['blocks']]
        if not blocks:
            continue
        ambiguous = g.get('ambiguous_coordinates')
        strand = '.' if ambiguous else g.get('strand', '.')
        start = min(b[0] for b in blocks)
        end = max(b[1] for b in blocks)
        coding = (() if ambiguous or any(c.get('quality', {}).get('structure_problem') for c in g['candidates'])
                  else tuple(tuple(b[:2]) for b in blocks))
        tracks[g['seqid']].append((start, end, g['gene_id'], strand, coding))
    for row in catalog.get('annotation_spans', []):
        coding = tuple(tuple(b[:2]) for b in row.get('cds_blocks', ()))
        tracks[row['seqid']].append((row['start'], row['end'], row['gene_id'], row.get('strand', '.'), coding))
    indexes = {}
    for seqid, rows in tracks.items():
        rows.sort()
        maxima, maximum = [], 0
        for _, end, *_ in rows:
            maximum = max(maximum, end)
            maxima.append(maximum)
        indexes[seqid] = [r[0] for r in rows], rows, maxima
    def foreign_overlap(seqid, strand, blocks, start, end, owner):
        starts, rows, maxima = indexes.get(seqid, ([], [], []))
        i = bisect.bisect_left(starts, end) - 1
        while i >= 0 and maxima[i] > start:
            a, b, gene, other_strand, other_blocks = rows[i]
            if (gene != owner and a < end and b > start and (other_strand not in {'+', '-'} or other_strand == strand)
                    and (other_strand not in {'+', '-'} or not other_blocks
                         or any(x[0] < y[1] and x[1] > y[0] for x in blocks for y in other_blocks))):
                return True
            i -= 1
        return False
    grouped = {}
    for m in chain((first_model,), models):
        g = loci[m['gene_id']]
        candidate = {'seqid': m['seqid'], 'strand': m['strand'], 'blocks': m['cds'], 'cds': m['sequence'],
                     'origin': 'predicted', 'source_gene_id': g['candidates'][0]['source_gene_id'],
                     'gene_token': g.get('gene_token', g['candidates'][0].get('gene_token', g['gene_id'])), 'junctions': []}
        shape = (candidate['seqid'], candidate['strand'], tuple(tuple(b) for b in candidate['blocks']))
        original_shapes = {(c.get('seqid', g['seqid']), c.get('strand', g['strand']), tuple(tuple(b) for b in c['blocks'])) for c in g['candidates']}
        # Alignment quality belongs to this donor, not the shared coding path.
        # Failed alignments cannot veto a supported path or count as support.
        alignment_problems = sorted(set(m['problems']) & {'low_coverage', 'low_identity',
                                                        'low_reciprocal_coverage', 'annevo_alignment_bounded',
                                                        'annevo_unconfirmed_coding_structure', 'oriongeno_alignment_bounded',
                                                        'oriongeno_unconfirmed_coding_structure'})
        problems = sorted(set(m['problems']) - set(alignment_problems))
        if g.get('ambiguous_coordinates'):
            problems.append('ambiguous_locus_coordinates')
        if m['gene_id'] in ambiguous_loci:
            problems.append('ambiguous_locus_correspondence')
        source_repair_owner = same_coordinate_source_owner(m, g, catalog.get('genetic_code'))
        if m.get('same_coordinate_repair_only') and source_repair_owner is None:
            problems.append('same_coordinate_repair_required')
        if shape in original_shapes:
            problems.append('existing_coding_path')
        if candidate['strand'] != g['strand'] or candidate['seqid'] != g['seqid']:
            problems.append('wrong_locus_strand')
        start, end = min((b[0] for b in m['cds']), default=0), max((b[1] for b in m['cds']), default=0)
        if foreign_overlap(m['seqid'], m['strand'], m['cds'], start, end, m['gene_id']):
            problems.append('overlap_other_locus')
        owners = [c for c in g['candidates'] if any(a[0] < b[1] and a[1] > b[0] for a in c['blocks'] for b in m['cds'])]
        if not owners:
            problems.append('no_overlap_owned_locus')
        # Protected exceptions cannot become normal genes through donor transfer.
        if any(c.get('quality', {}).get('annotated_pseudogene') or c.get('quality', {}).get('translation_exception') or c.get('quality', {}).get('annotated_exception') or c.get('quality', {}).get('sequence_exception') for c in g['candidates']):
            problems.append('protected_annotation_exception')
        key = m['gene_id'], shape
        row = grouped.get(key)
        # The first candidate's quality remains untouched until grouping ends.
        # Different sequences at the same coordinates still run full QC.
        if (row is not None and type(candidate['cds']) is str
                and type(row['candidate']['cds']) is str and candidate['cds'] == row['candidate']['cds']):
            candidate = row['candidate']
            retention = row['source_structure_retention']
            rna_paths = row['rna_paths']
        else:
            identity = {'assembly': genome_hash, 'gene': m['gene_id'], 'shape': shape, 'cds': candidate['cds']}
            identifier = catalog['species'] + '_ggrefine_' + hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:20]
            candidate.update(candidate_id=identifier, source_transcript_id=identifier,
                             coding_key=hashlib.sha256(json.dumps(shape).encode()).hexdigest())
            candidate['quality'] = validate_candidate(candidate, catalog.get('genetic_code', 1))
            if introduces_short_intron(m, (c for c in g['candidates'] if c.get('origin') == 'original'),
                                       params.get('min_intron', DEFAULT_MIN_INTRON)):
                problems.append('short_coding_intron')
            rna_paths = rna_support(candidate, catalog['species'], rna_rows)
            candidate['quality']['rna_supported'] = bool(rna_paths)
            from gene_model_source_retention import source_structure_retention
            retention = source_structure_retention(candidate, g['candidates'], catalog.get('genetic_code', 1))
        if not candidate['quality']['valid_orf']:
            problems.append('invalid_predicted_coding_path')
        if m['donor_species'] not in trusted_donors[m['gene_id']]:
            problems.append('untrusted_donor_correspondence')
        rna_confirmed_structure = (candidate['quality']['rna_supported']
                                   and any(p.endswith('_unconfirmed_coding_structure') for p in alignment_problems))
        if rna_confirmed_structure:
            alignment_problems = [p for p in alignment_problems if not p.endswith('_unconfirmed_coding_structure')]
        explicit_intact_adoption = (params.get('isoform_adoption') == 'conservation_supported'
                                   and any(c['quality'].get('valid_orf') for c in g['candidates']))
        if not candidate['quality']['rna_supported'] and not retention['preserved'] and not explicit_intact_adoption:
            problems.append('unconfirmed_source_structure_change')
        if not candidate['quality']['rna_supported'] and any(c.get('quality', {}).get('sequence_mismatch') for c in owners):
            problems.append('unresolved_source_sequence_mismatch')
        if row is None:
            row = {'gene_id': m['gene_id'], 'candidate': candidate, 'problems': problems,
                   'donors': [], 'alignments': [], 'rna_paths': rna_paths,
                   'source_structure_retention': retention}
            grouped[key] = row
        supported = not alignment_problems and 'untrusted_donor_correspondence' not in problems
        if supported:
            row['donors'].append(m['donor_species'])
        if (supported and source_repair_owner is not None
                and m['donor_species'] != catalog['species']
                and 'minimum_identity' in params and 'minimum_coverage' in params
                and homology_supported(m['coverage'], m['identity'], params)):
            row.setdefault('_same_coordinate_repair_support', []).append(
                (m['donor_species'], source_repair_owner))
        row['alignments'].append({'donor_species': m['donor_species'], 'donor_candidate': m['donor_candidate'],
                                  'identity': m['identity'], 'coverage': m['coverage'],
                                  'supports_path': supported, 'problems': alignment_problems,
                                  **({'terminal_completion': m['terminal_completion']} if m.get('terminal_completion') else {}),
                                  **({'rescue_revision_model_id': m['rescue_revision_model_id']} if m.get('rescue_revision_model_id') else {})})
        for engine in ('annevo', 'oriongeno'):
            if m.get('evidence', {}).get(engine):
                row['alignments'][-1][engine] = m['evidence'][engine]
                if rna_confirmed_structure:
                    row['alignments'][-1]['structure_confirmation'] = 'whole_coding_RNA'
        row['problems'] = sorted(set(row['problems'] + problems))
    result = []
    for row in grouped.values():
        row['donors'] = sorted(set(row['donors']))
        repair_support = row.pop('_same_coordinate_repair_support', [])
        external = sorted({donor for donor, _ in repair_support})
        minimum = max(2, params['min_support'])
        exceptional = {'existing_coding_path', 'unresolved_source_sequence_mismatch',
                       'ambiguous_locus_correspondence'}
        if (len(external) >= minimum and params['mode'] == 'conservative'
                and params['policy'] == 'conserved'
                and not set(row['problems']) - exceptional
                and row['candidate']['quality'].get('valid_orf')
                and row['candidate']['cds'] == repair_support[0][1]['cds']):
            owner = repair_support[0][1]
            row['same_coordinate_source_repair'] = {
                'schema': 1, 'species': catalog['species'],
                'original_candidate_id': owner['candidate_id'],
                'baseline_candidate_id': _baseline(loci[row['gene_id']], loci[row['gene_id']]['candidates'])['candidate_id'],
                'source_transcript_id': owner['source_transcript_id'],
                'supplied_cds_sha256': hashlib.sha256(owner['source_cds'][0]['cds'].encode()).hexdigest(),
                'genomic_cds_sha256': hashlib.sha256(row['candidate']['cds'].encode()).hexdigest(),
                'assembly_sha256': genome_hash, 'minimum_external_species': minimum,
                'genetic_code': catalog['genetic_code'], 'coding_key': row['candidate']['coding_key'],
                'independent_external_species': external,
                'correspondence_ambiguity': 'ambiguous_locus_correspondence' in row['problems'],
                'orthology': 'unassigned', 'expected_copy': 'unassigned'}
            row['candidate']['source_transcript_id'] = owner['source_transcript_id']
            row['candidate']['same_coordinate_source_repair'] = copy.deepcopy(row['same_coordinate_source_repair'])
            row['candidate']['gene_id'] = row['gene_id']
            row['problems'] = sorted(set(row['problems']) - exceptional)
        if not row['donors']:
            row['problems'].append('no_qualifying_donor_alignment')
        if len(row['donors']) < params['min_support'] and not row['rna_paths']:
            row['problems'].append('insufficient_independent_support')
        if (row['candidate']['quality'].get('valid_orf')
                and not short_cds.allows(params, catalog['species'], 'refinement_prediction', row['candidate'],
                                         short_audit, support={'donors': row['donors'], 'rna_paths': row['rna_paths']})):
            row['problems'].append(short_cds.PROBLEM)
        row['status'] = 'accepted' if not row['problems'] and params['mode'] == 'conservative' else 'proposal'
        valid_original = any(c['quality'].get('valid_orf') for c in loci[row['gene_id']]['candidates'])
        row['change_type'] = ('model_revision' if row.get('same_coordinate_source_repair')
                              else 'isoform_addition' if valid_original else 'model_revision')
        row['evidence_class'] = ('homology_supported_same_coordinate_repair'
                                 if row.get('same_coordinate_source_repair') else
                                 'rna_path_supported' if row['rna_paths'] else 'homology_only_predicted')
        set_representative_admission(row, valid_original, params)
        row['candidate']['support'] = {'donors': row['donors'], 'rna_paths': row['rna_paths'], 'class': row['evidence_class']}
        for engine in ('annevo', 'oriongeno'):
            if any(a.get(engine) for a in row['alignments']):
                row['candidate']['support'][engine] = [a[engine] for a in row['alignments'] if a.get(engine)]
        result.append(row)
    active = []
    ordered = sorted(result, key=lambda r: (r['candidate']['seqid'], min(b[0] for b in r['candidate']['blocks'])))
    for row in ordered:
        c = row['candidate']
        if not c['quality'].get('valid_orf') or set(row['problems']) - {'insufficient_independent_support'}:
            continue
        start, end = min(b[0] for b in c['blocks']), max(b[1] for b in c['blocks'])
        active = [(s, e, other) for s, e, other in active if other['candidate']['seqid'] == c['seqid'] and e > start]
        for _, _, other in active:
            if (other['gene_id'] != row['gene_id'] and other['candidate']['strand'] == c['strand']
                    and any(a[0] < b[1] and a[1] > b[0] for a in c['blocks'] for b in other['candidate']['blocks'])):
                for conflicting in (row, other):
                    conflicting['status'] = 'proposal'
                    if 'competing_predictions_overlap' not in conflicting['problems']:
                        conflicting['problems'].append('competing_predictions_overlap')
                    conflicting['candidate']['quality']['representative_eligible'] = False
        active.append((start, end, row))
    return sorted(result, key=lambda r: (r['gene_id'], r['candidate']['candidate_id']))


def rescue_revision_donor_resolver(request, connection):
    """Resolve a frozen rescue protein query to its exact catalog locus/path."""
    lookups, proteins, resolved = {}, {}, {}
    def resolve(donor, query):
        key = donor, query
        if key in resolved:
            return resolved[key]
        metadata = request.get('revision_donor_maps', {}).get(donor)
        if not metadata:
            return None
        if donor not in lookups:
            lookups[donor] = {row['jcvi_id']: row for row in read_table(metadata['mapping']) if row['status'] == 'selected'}
            proteins[donor] = {identifier: sequence for identifier, _, sequence in rescue.fasta_records(Path(metadata['protein']))}
        row = lookups[donor].get(query)
        reference = proteins[donor].get(query)
        found = {}
        if row and reference:
            for token in {row.get('locus_id', ''), row.get('original_id', '')} - {''}:
                try:
                    locus = load_locus(connection, donor, _formatted_id(donor, token))
                except KeyError:
                    continue
                found[locus['gene_id']] = locus
        result = None
        if len(found) == 1:
            locus = next(iter(found.values()))
            agreeing = [c for c in locus['candidates'] if c['quality'].get('usable') and c.get('protein') == reference]
            bound = [c for c in agreeing if row['original_id'] in c.get('source_fasta_ids', [])]
            agreeing = bound or agreeing
            baseline = locus.get('source_baseline_candidate_id') or locus.get('source_baseline_coding_candidate_id')
            selected = next((c for c in agreeing if c['candidate_id'] == baseline), None)
            if selected is None and agreeing and len({c['coding_key'] for c in agreeing}) == 1:
                selected = min(agreeing, key=lambda c: c['candidate_id'])
            if selected is not None and not locus.get('ambiguous_coordinates'):
                result = locus['gene_id'], selected['candidate_id']
        resolved[key] = result
        return result
    return resolve


def import_rescue_revisions(models, catalog, edges, params, genome, resolve_donor):
    """Nominate existing loci without converting missing-gene support to trust.

    Only the original ownership-routing decision is removed. The current
    genome, protected annotations, correspondence, donor-specific alignment
    metrics and ordinary refinement acceptance/adoption gates still apply.
    """
    owners = defaultdict(set)
    for gene in catalog['loci']:
        for token in {gene['gene_id'], gene.get('source_gene_id', ''), gene.get('gene_token', ''),
                      *(c.get('source_gene_id', '') for c in gene['candidates']),
                      *(c.get('gene_token', '') for c in gene['candidates'])} - {''}:
            owners[token].add(gene['gene_id'])
    trusted = defaultdict(set)
    for edge in edges:
        if edge.get('ambiguous'):
            continue
        for side, other in (('a', 'b'), ('b', 'a')):
            if edge['species_' + side] == catalog['species']:
                trusted[edge['gene_' + side], edge['species_' + other]].add(edge['gene_' + other])
    validated, proposals = [], []
    for raw in models:
        nomination = {'model_id': raw.get('model_id', ''), 'status': 'rescue_revision_nomination',
                      'revision_owner_ids': raw.get('revision_owner_ids', [])}
        declared = raw.get('revision_owner_ids', [])
        mapped = set().union(*(owners.get(token, set()) for token in declared)) if declared else set()
        if len(declared) != 1 or len(mapped) != 1:
            proposals.append({**nomination, 'reason': 'ambiguous_or_absent_rescue_revision_owner'})
            continue
        gene_id = next(iter(mapped))
        original_problems = set(raw.get('problems', [])) - {'overlap_existing_annotation', 'low_coverage', 'low_identity'}
        evidence_rows = [(raw.get('evidence', {}), raw)]
        primary = raw.get('evidence', {})
        for evidence in raw.get('support', []):
            if (evidence.get('donor'), evidence.get('query')) == (primary.get('donor'), primary.get('query')):
                continue
            metrics = evidence.get('alignment', evidence)
            if not all(key in metrics for key in ('coverage', 'identity', 'problems')):
                proposals.append({**nomination, 'gene_id': gene_id, 'donor': evidence.get('donor'),
                                  'reason': 'rescue_support_without_alignment_metrics'})
                continue
            evidence_rows.append((evidence, metrics))
        for evidence, metrics in evidence_rows:
            donor, query = evidence.get('donor'), evidence.get('query')
            correspondence = resolve_donor(donor, query) if donor and query else None
            if correspondence is None or correspondence[0] not in trusted[gene_id, donor]:
                proposals.append({**nomination, 'gene_id': gene_id, 'donor': donor, 'query': query,
                                  'reason': 'untrusted_rescue_donor_query_correspondence'})
                continue
            model = copy.deepcopy(raw)
            model.update(gene_id=gene_id, donor_species=donor, donor_candidate=correspondence[1],
                         coverage=metrics['coverage'], identity=metrics['identity'])
            # Reconstruct from this genome even when the rescue publication
            # already recorded successful QC. Do not accept supplied DNA.
            checked = rescue.validate_model(model, genome, catalog.get('genetic_code', 1), params)
            preserved = original_problems | (set(metrics.get('problems', [])) - {'overlap_existing_annotation'})
            if raw.get('sequence') != checked['sequence']:
                preserved.add('imported_rescue_sequence_mismatch')
            checked['problems'] = sorted(set(checked['problems']) | preserved)
            checked['rescue_revision_model_id'] = raw.get('model_id', '')
            validated.append(checked)
    return validated, proposals


def search_refinement_intervals(root, request, tmp, windows, proteins, genome, source, params, cpus):
    if not windows:
        return []
    code = source['genetic_code']
    intron = params['max_intron']
    executable = request['miniprot']['path']
    if 'fixed_donors' not in request:
        return rescue.search_intervals(tmp, windows, proteins, genome, code, intron, cpus,
                                       compact=True, executable=executable)
    key = {'schema': 1, 'genome': request['files'][source['genome']], 'code': code, 'max_intron': intron,
           'miniprot': request['miniprot']['sha256'], 'implementation': request['implementation'],
           'windows': [[list(window), [[region['id'], region['donor'], region['query'],
                         hashlib.sha256(proteins[region['donor']][region['query']].encode()).hexdigest()]
                        for region in regions]] for window, regions in windows.items()]}
    relative = Path('miniprot') / hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()

    def build_raw(work):
        models = rescue.search_intervals(work, windows, proteins, genome, code, intron, cpus,
                                         compact=True, executable=executable)
        atomic_json(work / 'raw_models.json', models)

    def guard():
        load(root)

    cache = rescue.stage(donor_cache(request), relative, key, build_raw, guard, publication_guard=guard, shared_cache=True)
    receipt_path = cache / 'receipt.json'
    receipt_sha = digest(receipt_path)
    with ReceiptSnapshot(rescue.verified) as proof:
        if not rescue.verified_dependency(proof, cache, key):
            raise ValueError('Unverified refinement predictor cache')
        present, models = proof.read_json_member(receipt_path, receipt_sha, 'raw_models.json')
        if not present:
            raise ValueError('Refinement predictor cache lacks its models')
        record = json.loads(receipt_path.read_bytes())
        proof.check({receipt_path: receipt_sha})
        for member in (rescue.INTERVAL_ARCHIVE, rescue.LOCAL_RECORDS):
            shutil.copyfile(cache / member, tmp / member)
            if digest(tmp / member) != record['files'][member]:
                raise ValueError('Refinement predictor diagnostics changed during copy')
    return models


def _nomination_indexes(targets, baseline, donors, params):
    """Find donor coding paths that warrant a new predictor search."""
    searches = []
    target_baseline = targets[baseline]
    for index, candidate in enumerate(donors):
        if not candidate['quality'].get('usable') or not candidate['protein']:
            continue
        baseline_score = None
        discrepancy = (not target_baseline['quality'].get('valid_orf')
                       or len(targets) < len(donors)
                       or abs(len(candidate['protein']) - len(target_baseline['protein']))
                       > max(3, len(candidate['protein']) * .05))
        if not discrepancy:
            baseline_score = pair_score(target_baseline, candidate)
            discrepancy = (not baseline_score.bounded and baseline_score.identity >= params['minimum_identity']
                           and (not homology_supported(min(baseline_score.coverage_a, baseline_score.coverage_b),
                                                      baseline_score.identity, params)
                                or (len(target_baseline['blocks']) > 1 and len(candidate['blocks']) > 1
                                    and baseline_score.junction_similarity < 0.8)))
        if not discrepancy:
            continue
        for known in targets:
            if not known['quality'].get('valid_orf'):
                continue
            match = (baseline_score if known is target_baseline and baseline_score is not None
                     else pair_score(known, candidate))
            if not match.bounded and homology_supported(min(match.coverage_a, match.coverage_b), match.identity, params) and match.junction_similarity >= 0.95:
                break
        else:
            searches.append(index)
    return searches


def _score_batch(function, rows, options):
    return [function(*row, *options) if row is not None else None for row in rows]


def _ordered_scores(inputs, function, options, cpus):
    """Score bounded batches while keeping database reads and result order local."""
    batch_size = 64
    minimum_parallel_edges = 512
    initial = list(islice(inputs, minimum_parallel_edges)) if cpus > 1 else []
    remaining = chain(initial, inputs)
    if len(initial) < minimum_parallel_edges:
        for context, row in remaining:
            yield context, function(*row, *options) if row is not None else None
        return

    def consume(batch):
        contexts, future = batch
        yield from zip(contexts, future.result(), strict=True)

    workers = min(cpus, 8)
    pending = deque()
    with supervised_pool(max_workers=workers) as executor:
        while batch := list(islice(remaining, batch_size)):
            contexts, rows = zip(*batch, strict=True)
            pending.append((contexts, executor.submit(_score_batch, function, rows, options)))
            if len(pending) >= workers * 2:
                yield from consume(pending.popleft())
        while pending:
            yield from consume(pending.popleft())


def _ordered_nominations(inputs, params, cpus):
    for context, result in _ordered_scores(inputs, _nomination_indexes, (params,), cpus):
        yield context, result or []


@invocation_cached
def predict_species(root, value, name, cpus=1):
    if name not in target_species(value):
        raise ValueError('Donor-only species has no refinement prediction: ' + name)
    initial = select(root, value, cpus=cpus)
    cat_dir = catalog_species(root, value, name)
    db = catalog_index(root, value, cpus=cpus)
    corr = correspondence(root, value, cpus)
    donor_names = prediction_donor_names(corr, name, value['species'])
    params, source = parameters_for(value['request'], name), value['request']['sources'].get(name)
    dependencies = {'initial': digest(initial / 'receipt.json'), 'catalog': catalog_hashes(root, value),
                    'correspondence': digest(corr / 'receipt.json'),
                    'index': {db.parent.name: digest(db.parent / 'receipt.json')}}
    revision_directory = revision_worker(value['request'], name)
    if revision_directory is not None:
        dependencies['rescue_workers'] = {name: digest(revision_directory / 'receipt.json')}
    def build(tmp):
        if params['mode'] == 'off' or source is None:
            atomic_json(tmp / 'predictions.json', [])
            return
        catalog = json.loads((cat_dir / 'catalog_metadata.json').read_text())
        catalog['loci'] = list(iter_loci(db, name))
        edges = json.loads((corr / 'edges.json').read_text())
        edges = [edge for edge in edges if edge.get('comparison_basis') != 'protein_alignment'
                 and name in (edge['species_a'], edge['species_b'])]
        loci = {g['gene_id']: g for g in catalog['loci']}
        needed = {(edge['species_' + side], edge['gene_' + side])
                  for edge in edges if not edge['ambiguous'] for side in ('a', 'b')}
        # The receipted map contains every selection's ID and status without
        # the cohort-wide scoring and audit payloads from selection.json.
        with (initial / 'representative_map.tsv').open(newline='', encoding='utf-8') as handle:
            decisions = {(row['species'], row['gene_id']): (row['candidate_id'], row['status'])
                         for row in csv.DictReader(handle, delimiter='\t')
                         if (row['species'], row['gene_id']) in needed}
        proteins, windows, queries = {}, defaultdict(list), {}
        proposals = []
        def scoring_inputs(connection):
            for edge in edges:
                if edge['ambiguous']:
                    continue
                target_side = 'a' if edge['species_a'] == name else 'b'
                donor_side = 'b' if target_side == 'a' else 'a'
                target_gene = edge['gene_' + target_side]
                donor = edge['species_' + donor_side]
                target = loci[target_gene]
                donor_locus = load_locus(connection, donor, edge['gene_' + donor_side])
                target_candidate_id, target_status = decisions[name, target_gene]
                baseline = next(i for i, c in enumerate(target['candidates'])
                                if c['candidate_id'] == target_candidate_id)
                target_baseline = target['candidates'][baseline]
                repair_only = (target_status == 'ambiguous_correspondence'
                               and same_coordinate_source_owner(
                                   {'seqid': target['seqid'], 'strand': target['strand'],
                                    'cds': target_baseline['blocks'], 'sequence': target_baseline['cds']},
                                   target, catalog.get('genetic_code')) is not None)
                if (target.get('ambiguous_coordinates') or donor_locus.get('ambiguous_coordinates')
                        or (target_status == 'ambiguous_correspondence' and not repair_only)
                        or decisions[donor, donor_locus['gene_id']][1] == 'ambiguous_correspondence'):
                    yield ({'gene_id': target_gene, 'status': 'ambiguous_locus_ownership', 'donor': donor}, None)
                    continue
                if not any(c['cds'] and c['blocks'] for c in target['candidates']):
                    yield ({'gene_id': target_gene, 'status': 'unreconstructible_original', 'donor': donor}, None)
                    continue
                if len(target['candidates']) > params['candidate_limit'] or len(donor_locus['candidates']) > params['candidate_limit']:
                    yield ({'gene_id': target_gene, 'status': 'candidate_limit_exceeded', 'donor': donor}, None)
                    continue
                yield ((target_gene, donor, target, donor_locus['candidates'], repair_only),
                       (target['candidates'], baseline, donor_locus['candidates']))

        with store_connection(db) as connection:
            for context, searches in _ordered_nominations(scoring_inputs(connection), params, cpus):
                if isinstance(context, dict):
                    proposals.append(context)
                    continue
                if not searches:
                    continue
                target_gene, donor, target, candidates, repair_only = context
                blocks = [b for c in target['candidates'] for b in c['blocks']]
                start, end = max(0, min(b[0] for b in blocks) - params['padding']), max(b[1] for b in blocks) + params['padding']
                for index in searches:
                    candidate = candidates[index]
                    if end - start > params['max_interval']:
                        proposals.append({'gene_id': target_gene, 'status': 'interval_too_large', 'donor': donor})
                        continue
                    qid = 'q' + hashlib.sha256((target_gene + donor + candidate['candidate_id']).encode()).hexdigest()[:24]
                    region = {'id': qid, 'seqid': target['seqid'], 'start': start, 'end': end, 'query': candidate['candidate_id'],
                              'donor': donor, 'gene_id': target_gene, 'donor_candidate': candidate['candidate_id'],
                              **({'same_coordinate_repair_only': True} if repair_only else {})}
                    queries[qid] = region
                    proteins.setdefault(donor, {})[candidate['candidate_id']] = candidate['protein']
                    windows[target['seqid'], start, end].append(region)
        validated = []
        # Nominate first: a species with no search windows needs no genome I/O.
        revisions = iter(revision_models(value['request'], name))
        first_revision = next(revisions, None)
        revision_count = 0
        def counted_revisions():
            nonlocal revision_count
            for model in chain((first_revision,), revisions):
                revision_count += 1
                yield model
        native_engines = [e for e in ('annevo', 'oriongeno') if name in value['request'].get(e, {}).get('predictions', {})]
        native_enabled = bool(native_engines)
        with indexed_genome(source['genome']) if windows or first_revision is not None or native_enabled else contextlib.nullcontext() as genome:
            raw_validation = rescue.RawValidationMemo(rescue.validate_model, genome, source['genetic_code'], params,
                                                      candidate_homology=rescue.homology_problems)
            bounded = {}
            for (seqid, start, end), regions in windows.items():
                end = min(end, genome.get_reference_length(seqid))
                for region in regions:
                    region['end'] = end
                bounded[seqid, start, end] = regions
            models = search_refinement_intervals(root, value['request'], tmp, bounded, proteins,
                                                 genome, source, params, cpus)
            for model in models:
                region = queries[model['query']]
                model['seqid'] = region['seqid']
                model['cds'] = [[a + region['start'], b + region['start'], p] for a, b, p in model['cds']]
                model.update(gene_id=region['gene_id'], donor_species=region['donor'], donor_candidate=region['donor_candidate'])
                if region.get('same_coordinate_repair_only'):
                    model['same_coordinate_repair_only'] = True
                checked = raw_validation.validate(model)
                checked = rescue.complete_terminals(checked, genome, source['genetic_code'], params,
                    proteins[region['donor']][region['donor_candidate']], rescue.validate_model)
                if any(a < region['start'] or b > region['end'] for a, b, _ in checked['cds']):
                    checked['problems'].append('outside_search_window')
                validated.append(checked)
            for engine in native_engines:
                import annevo_gene_models
                native_regions = [{**region, 'query': region['donor_candidate']} for region in queries.values()]
                native_models, native_audit = annevo_gene_models.nominate(
                    value['request'][engine], name, native_regions, proteins, genome, params, cpus=cpus, engine=engine)
                native_checked = []
                for model in native_models:
                    region = queries[model['query']]
                    model.update(gene_id=region['gene_id'], donor_species=region['donor'], donor_candidate=region['donor_candidate'])
                    if region.get('same_coordinate_repair_only'):
                        model['same_coordinate_repair_only'] = True
                    checked = raw_validation.validate(model)
                    checked['problems'] = sorted(set(checked['problems']) | set(model[engine + '_problems']))
                    native_checked.append(checked)
                annevo_gene_models.confirm_transferred_structure(native_checked, validated)
                validated.extend(native_checked)
                atomic_json(tmp / (engine + '_candidates.json'), native_audit)
            if first_revision is not None:
                with store_connection(db) as connection:
                    imported, import_proposals = import_rescue_revisions(
                        counted_revisions(), catalog, edges, params, genome,
                        rescue_revision_donor_resolver(value['request'], connection))
                validated.extend(imported)
                proposals.extend(import_proposals)
        rna = read_table(value['request']['rna']) if value['request']['rna'] else []
        rna.extend(refinement_rna.evidence_rows(name, source['genome'],
                                               value['request'].get('rna_bams', {}).get(name, []), validated, tmp))
        if validated:
            catalog['annotation_spans'] = annotation_ownership_spans(source['gff'], catalog)
        short_audit = []
        predictions = classify_predictions(validated, catalog, edges, params, rna, value['request']['files'][source['genome']],
                                           short_audit=short_audit)
        short_cds.write(tmp, short_audit)
        atomic_json(tmp / 'predictions.json', predictions)
        atomic_json(tmp / 'nominations.json', {'queries': list(queries.values()), 'proposals': proposals})
        atomic_json(tmp / 'summary.json', {'queries': len(queries), 'windows': len(windows), 'alignments': len(validated),
                                         'rescue_revision_models': revision_count,
                                         'accepted': sum(r['status'] == 'accepted' for r in predictions),
                                         'proposals': sum(r['status'] != 'accepted' for r in predictions) + len(proposals)})
    return stage(root, Path('predictions') / name, {'dependencies': dependencies}, build, donor_names, cpus=cpus)


def source_rescue_locus_provenance(gene):
    """Preserve historical locus evidence without borrowing old path support."""
    fields = {key for _, key in SOURCE_RESCUE_LOCUS_ATTRIBUTES}
    result = {}
    records = [gene.get('source_rescue_locus_provenance', {})]
    for candidate in gene.get('candidates', ()):
        records.extend((candidate.get('source_rescue_locus_provenance', {}), candidate.get('rescue_path_selection', {})))
    for record in records:
        for key in fields & record.keys():
            value = str(record[key])
            if key in result and result[key] != value:
                raise ValueError('Conflicting historical rescue locus provenance: ' + gene['gene_id'])
            result[key] = value
    return result


def candidate_gff(gene, candidate, name, *, gene_id=None, gene_token=None):
    blocks = candidate['blocks']
    def attr(text):
        return quote(str(text), safe='._-:')
    gid, tid = attr(gene['gene_id'] if gene_id is None else gene_id), attr(candidate['source_transcript_id'])
    token = attr(gene['gene_id'] if gene_token is None else gene_token)
    start, end = min(b[0] for b in blocks), max(b[1] for b in blocks)
    seqid, strand = candidate.get('seqid', gene['seqid']), candidate.get('strand', gene['strand'])
    def row(kind, a, b, phase, attributes):
        return f'{seqid}\tGeneGalleon\t{kind}\t{a + 1}\t{b}\t.\t{strand}\t{phase}\t{attributes}\n'
    history = source_rescue_locus_provenance(gene)
    historical_attributes = ''.join(f';{attribute}={attr(history[key])}' for attribute, key in SOURCE_RESCUE_LOCUS_ATTRIBUTES
                                    if key in history)
    path_attributes = ''
    donors = candidate.get('support', {}).get('donors')
    if donors is not None:
        if not isinstance(donors, list) or any(not isinstance(donor, str) or not donor for donor in donors):
            raise ValueError('Invalid current coding-path donor support: ' + candidate['candidate_id'])
        path_attributes = ';path_independent_donor_species_count=' + str(len(set(donors) - {name}))
    if candidate.get('projection_source'):
        path_attributes += ';projection_source=' + attr(candidate['projection_source'])
    if candidate.get('derived_from_transcripts'):
        path_attributes += ';derived_from_transcript=' + ','.join(map(attr, candidate['derived_from_transcripts']))
    import annevo_gene_models
    path_attributes += annevo_gene_models.gff_attributes(
        [{engine: origin} for engine in ('annevo', 'oriongeno') for origin in candidate.get('support', {}).get(engine, [])])
    lines = [row('gene', start, end, '.', 'ID=' + gid + historical_attributes),
             row('mRNA', start, end, '.', f'ID={tid};Parent={gid};gene_id={token}' + path_attributes)]
    for i, (a, b, phase) in enumerate(blocks, 1):
        lines += [row('exon', a, b, '.', f'ID={tid}.exon{i};Parent={tid}'),
                  row('CDS', a, b, phase, f'ID={tid}.cds{i};Parent={tid};gene_id={token}')]
    return ''.join(lines)


def _gff_source_graph(original, *, retain_attributes=True):
    """Parse source relationships, retaining decoded attributes only for callers that need them."""
    records, parents, implicit = [], {}, {}
    lines = original.splitlines(keepends=True) if isinstance(original, str) else original
    for line in lines:
        if line.strip() == '##FASTA':
            break
        if line.startswith('#') or not line.strip():
            attributes, parent_ids = ({}, []) if retain_attributes else (None, ())
            records.append((line, None, attributes, parent_ids))
            continue
        fields = line.rstrip().split('\t')
        if len(fields) != 9:
            raise ValueError('Invalid source GFF row')
        is_gtf = bool(re.match(r'^\s*[^\s=;]+\s+', fields[8]))
        parsed = parse_gff_attributes(fields[8])
        attributes = {key: values[0] for key, values in parsed.items() if values}
        parent_ids = parsed.get('Parent', ())
        tid, gid = attributes.get('transcript_id'), attributes.get('gene_id')
        # GTF encodes its graph on every child rather than requiring ID/Parent rows.
        if tid and not attributes.get('ID') and fields[2].lower().endswith(('rna', 'transcript')):
            attributes['ID'] = tid
        elif gid and not tid and fields[2].lower().endswith('gene') and not attributes.get('ID'):
            attributes['ID'] = gid
        if not parent_ids and tid:
            parent_ids = [gid] if attributes.get('ID') == tid else [tid]
            parent_ids = tuple(filter(None, parent_ids))
        if tid and gid:
            parents.setdefault(tid, set()).add(gid)
            implicit.setdefault(tid, (gid, fields[0], fields[6], []) )[3].append((int(fields[3]), int(fields[4])))
        identifier = attributes.get('ID')
        if identifier:
            parents.setdefault(identifier, set()).update(parent_ids)
        # Produce GFF3 for every effective view; exact source syntax remains archived.
        if parsed and (is_gtf or bool(re.fullmatch(r'[^\s=;]+', fields[8].strip()))):
            values = dict(parsed)
            for key in ('ID',):
                if key in attributes:
                    values[key] = (attributes[key],)
            if parent_ids:
                values['Parent'] = tuple(parent_ids)
            fields[8] = ';'.join(key + '=' + ','.join(quote(value, safe='._-:') for value in vals) for key, vals in values.items())
            line = '\t'.join(fields) + '\n'
        else:
            # Preserve structured GFF3 fields such as Target and Gap. Add only
            # graph attributes missing from transcript/gene identity evidence.
            additions = []
            if attributes.get('ID') and not parsed.get('ID'):
                additions.append('ID=' + quote(attributes['ID'], safe='._-:'))
            if parent_ids and not parsed.get('Parent'):
                additions.append('Parent=' + ','.join(quote(parent, safe='._-:') for parent in parent_ids))
            if additions:
                fields[8] = fields[8].rstrip(';') + ';' + ';'.join(additions)
                line = '\t'.join(fields) + '\n'
        records.append((line, fields, attributes if retain_attributes else identifier,
                        list(parent_ids) if retain_attributes else parent_ids))
    return records, parents, implicit


def _selected_gff_source_rows(source_graph, transcript_ids, *, retain_all=False, synthetic_parents_only=False,
                              canonical_cds_phases=None):
    """Render a selected or complete view without mutating the parsed graph."""
    if synthetic_parents_only and not retain_all:
        raise ValueError('Synthetic parent export requires the complete source graph')
    records, parents, implicit = source_graph

    def record_id(value):
        return value.get('ID') if isinstance(value, dict) else value

    if retain_all:
        transcript_ids = set(transcript_ids) | set(implicit)
    ancestors, pending = set(), list(transcript_ids)
    while pending and not retain_all:
        identifier = pending.pop()
        for parent in parents.get(identifier, set()) - ancestors - {''}:
            ancestors.add(parent)
            pending.append(parent)
    coding_owners = {parent for _, fields, _, pids in records if fields is not None and fields[2] == 'CDS' for parent in pids}
    excluded_coding_owners = coding_owners - transcript_ids
    selected_ancestors = transcript_ids | ancestors
    descendants = set(transcript_ids)
    changed = True
    while changed and not retain_all:
        changed = False
        for _, fields, identifier, parent_ids in records:
            identifier = record_id(identifier)
            if fields is None or identifier in ancestors or identifier in excluded_coding_owners:
                continue
            if descendants.intersection(parent_ids):
                if identifier and identifier not in descendants:
                    descendants.add(identifier)
                    changed = True
    structural_parents = descendants | ancestors
    lines, known_ids = [], {identifier for _, fields, value, _ in records if fields is not None
                           and (identifier := record_id(value)) is not None}
    gene_spans = defaultdict(list)
    for tid in sorted(transcript_ids & implicit.keys()):
        gid, seqid, strand, spans = implicit[tid]
        if gid in known_ids and tid in known_ids:
            continue
        start, end = min(a for a, _ in spans), max(b for _, b in spans)
        if gid not in known_ids:
            gene_spans[(gid, seqid, strand)].append((start, end))
        if tid not in known_ids:
            kind = 'mRNA' if tid in coding_owners else 'transcript'
            lines.append(f'{seqid}\tGeneGalleon\t{kind}\t{start}\t{end}\t.\t{strand}\t.\tID={quote(tid, safe="._-:")};Parent={quote(gid, safe="._-:")};gene_id={quote(gid, safe="._-:")}\n')
    for _, fields, identifier, parent_ids in records:
        if (fields is not None and parent_ids and fields[2].lower().endswith(('rna', 'transcript'))
                and (retain_all or record_id(identifier) in selected_ancestors)):
            span = int(fields[3]), int(fields[4])
            for gid in parent_ids:
                if gid not in known_ids:
                    gene_spans[(gid, fields[0], fields[6])].append(span)
    synthesized_genes = []
    for (gid, seqid, strand), spans in sorted(gene_spans.items()):
        start, end = min(a for a, _ in spans), max(b for _, b in spans)
        synthesized_genes.append(f'{seqid}\tGeneGalleon\tgene\t{start}\t{end}\t.\t{strand}\t.\tID={quote(gid, safe="._-:")}\n')
    lines = ['##gff-version 3\n'] + synthesized_genes + lines
    if synthetic_parents_only:
        return ''.join(lines)
    for line, fields, identifier, parent_ids in records:
        if fields is None:
            if not line.startswith('##gff-version'):
                lines.append(line)
            continue
        identifier = record_id(identifier) or ''
        structural = identifier in transcript_ids or identifier in ancestors
        keep = retain_all or structural or identifier in descendants or (identifier not in coding_owners and bool(descendants.intersection(parent_ids)))
        if keep:
            retained = parent_ids
            if parent_ids and not retain_all:
                retained = [parent for parent in parent_ids if parent in (structural_parents if structural else descendants)]
                if not retained:
                    continue
                fields = fields[:]
                parts = fields[8].split(';')
                fields[8] = ';'.join('Parent=' + ','.join(quote(parent, safe='._-:') for parent in retained) if part.startswith('Parent=') else part for part in parts)
                line = '\t'.join(fields) + '\n'
            if canonical_cds_phases and fields[2] == 'CDS' and retained:
                axis = fields[0], fields[6], int(fields[3]) - 1, int(fields[4])
                proven = {canonical_cds_phases.get((parent, *axis, fields[7])) for parent in retained}
                if len(proven) == 1 and None not in proven:
                    fields = fields[:]
                    fields[7] = proven.pop()
                    line = '\t'.join(fields) + '\n'
            lines.append(line)
    return ''.join(lines)


def selected_gff_rows(original, transcript_ids, *, retain_all=False):
    """Canonicalize source relationships, retaining selected or all features."""
    return _selected_gff_source_rows(_gff_source_graph(original), transcript_ids, retain_all=retain_all)


def record_canonical_source_phases(phases, candidate):
    """Collect phase-only changes backed by an admitted source sequence."""
    source_blocks = candidate.get('source_blocks')
    if source_blocks is None:
        return
    axis = candidate['source_transcript_id'], candidate['seqid'], candidate['strand']
    for source, canonical in zip(source_blocks, candidate['blocks'], strict=True):
        if source[:2] != canonical[:2]:
            raise ValueError('Canonical source phase changed CDS geometry')
        old = str(source[2]) if source[2] in (0, 1, 2) else '.'
        phases[(*axis, *source[:2], old)] = str(canonical[2])


def extend_gene_bounds(original, bounds):
    if not bounds:
        return original, []
    lines, changes = [], []
    for line in original.splitlines(keepends=True):
        if line.startswith('#') or not line.strip():
            lines.append(line)
            continue
        fields = line.rstrip().split('\t')
        if len(fields) == 9 and fields[2].lower().endswith('gene'):
            parsed = parse_gff_attributes(fields[8], keys={'ID', 'gene_id'})
            identifier = next(iter(parsed.get('ID', parsed.get('gene_id', ()))), None)
            if identifier in bounds:
                start, end = bounds[identifier]
                a, b = min(int(fields[3]), start + 1), max(int(fields[4]), end)
                if (a, b) != (int(fields[3]), int(fields[4])):
                    changes.append({'source_gene_id': identifier, 'before': [int(fields[3]), int(fields[4])], 'after': [a, b]})
                    fields[3], fields[4] = str(a), str(b)
                    line = '\t'.join(fields) + '\n'
        lines.append(line)
    return ''.join(lines), changes


def attach_refined_transcripts(original, additions):
    """Keep each added transcript inside the GFF3 group of its source gene."""
    if not additions or not re.search(r'^###\r?$', original, re.MULTILINE):
        return original.rstrip() + '\n' + ''.join(text for _, text in additions)
    lines = original.rstrip().splitlines(keepends=True)
    lines[-1] += '\n'
    parents = {parent for parent, _ in additions if parent is not None}
    placements, group_parents = {}, set()
    for index, line in enumerate(lines):
        if line.rstrip('\r\n') == '###':
            placements.update((parent, index) for parent in group_parents)
            group_parents.clear()
        elif line.strip() and not line.startswith('#'):
            fields = line.rstrip('\r\n').split('\t')
            if fields[2].lower().endswith('gene'):
                group_parents.update(parents.intersection(parse_gff_attributes(fields[8], keys={'ID'}).get('ID', ())))
    insertions = defaultdict(list)
    for parent, rows in additions:
        insertions[placements.get(parent, len(lines))].append(rows)
    def output():
        for index, line in enumerate(lines):
            yield from insertions.get(index, ())
            yield line
        yield from insertions.get(len(lines), ())
    return ''.join(output())


def analysis_coding_candidate(candidate, genetic_code=None, *, projection=False):
    """Clip only already-known partial codon bases for the CDS analysis view."""
    quality = candidate.get('quality', {})
    expected = str(candidate.get('protein', '')).upper()
    if not quality.get('usable') or not expected or '*' in expected:
        raise ValueError('Analysis CDS requires an admitted source translation')
    offset = int(quality.get('translation_offset', 0))
    if offset not in {0, 1, 2}:
        raise ValueError('Invalid known translation offset')
    strand = candidate.get('strand')
    if strand not in {'+', '-'}:
        raise ValueError('Analysis CDS requires a known strand')
    sequence = str(candidate['cds']).upper()
    blocks = sorted((list(b) for b in candidate['blocks']), key=lambda b: (b[0], b[1]), reverse=strand == '-')
    if not blocks or any(b[0] < 0 or b[1] <= b[0] for b in blocks) or sum(b[1] - b[0] for b in blocks) != len(sequence):
        raise ValueError('Analysis CDS geometry differs from source sequence')
    coding = sequence[offset:]
    trailing = len(coding) % 3
    coding = coding[:len(coding) - trailing]
    code = int(genetic_code if genetic_code is not None else quality.get('genetic_code', 1))
    # Catalog-admitted ordinary DNA uses the same translation kernel as
    # catalog construction. Preserve Biopython's handling of other spellings
    # and code overrides for direct callers.
    if code == 1 and CONCRETE_CDS.fullmatch(coding):
        translated = translate_sequence_string(coding, code, False)
    else:
        translated = str(Seq(coding).translate(table=code)) if coding else ''
    if translated.removesuffix('*') != expected:
        raise ValueError('Analysis CDS does not reproduce the admitted protein')
    def clip(amount, at_start):
        while amount:
            index = 0 if at_start else -1
            width = blocks[index][1] - blocks[index][0]
            removed = min(width, amount)
            if removed == width:
                blocks.pop(index)
            elif (strand == '+') == at_start:
                blocks[index][0] += removed
            else:
                blocks[index][1] -= removed
            amount -= removed
    clip(offset, True)
    clip(trailing, False)
    cumulative = 0
    junctions = []
    for index, block in enumerate(blocks):
        block[2] = (3 - cumulative % 3) % 3
        cumulative += block[1] - block[0]
        if not projection and index + 1 < len(blocks):
            following = blocks[index + 1]
            donor, acceptor = (block[1], following[0]) if strand == '+' else (block[0], following[1])
            junctions.append([donor, acceptor, cumulative % 3])
    if projection:
        # The analysis view consumes geometry and admission only.
        return {'cds': coding, 'protein': expected, 'blocks': blocks, 'seqid': candidate['seqid'],
                'strand': strand, 'source_transcript_id': candidate['source_transcript_id'],
                'quality': {'usable': True}}
    result = copy.deepcopy(candidate)
    result.update(cds=coding, protein=expected, blocks=blocks, junctions=junctions,
                  analysis={'removed_first_bases': offset, 'removed_final_bases': trailing,
                            'source_cds_length': len(sequence), 'analysis_cds_length': len(coding)})
    result['quality'].update(translation_offset=0, incomplete_codon=False)
    return result


def analysis_gff_rows(selected_gff_text, analysis_candidates):
    """Keep the selected source graph and clip CDS rows per admitted owner."""
    out = io.StringIO()
    _write_analysis_gff(out, selected_gff_text, analysis_candidates)
    return out.getvalue()


def _write_analysis_gff(stream, selected_gff_text, analysis_candidates):
    # Keep only raw rows, graph ownership and CDS clipping information.
    # Materializing all split fields and output lines together is expensive.
    candidates = analysis_candidates.values() if isinstance(analysis_candidates, dict) else analysis_candidates
    by_owner = {}
    indexes = {}
    for candidate in candidates:
        owner = candidate['source_transcript_id']
        if owner in by_owner:
            raise ValueError('Duplicate admitted transcript identity')
        if not candidate.get('quality', {}).get('usable') or not candidate.get('protein'):
            raise ValueError('Analysis GFF requires admitted coding paths')
        by_owner[owner] = candidate
        ordered = sorted(tuple(b) for b in candidate['blocks'])
        indexes[owner] = [b[0] for b in ordered], ordered
    source = _selected_gff_source_rows(_gff_source_graph(selected_gff_text, retain_attributes=False), set(by_owner))
    records, used_ids, owner_shapes, exported = [], set(), defaultdict(lambda: defaultdict(list)), defaultdict(list)
    for line in source.splitlines(keepends=True):
        if line.startswith('#') or not line.strip():
            records.append((line, None, None, None))
            continue
        line = line.rstrip('\r\n')
        fields = line.split('\t')
        attributes = parse_gff_attributes(fields[8], keys=OWNERSHIP_ATTRIBUTES)
        identifier = next(iter(attributes.get('ID', ())), None)
        if identifier:
            used_ids.add(identifier)
        shapes = None
        if fields[2] == 'CDS':
            shapes = {}
            owners = attributes.get('Parent', ()) or attributes.get('transcript_id', ()) or attributes.get('ID', ())
            start, end = int(fields[3]) - 1, int(fields[4])
            for owner in sorted(set(owners) & by_owner.keys()):
                candidate = by_owner[owner]
                if (fields[0], fields[6]) != (candidate['seqid'], candidate['strand']):
                    raise ValueError('Analysis GFF source axis differs from admitted path')
                starts, blocks = indexes[owner]
                position = bisect.bisect_left(starts, start)
                matching = []
                while position < len(blocks) and blocks[position][0] < end:
                    block = blocks[position]
                    if block[1] > end:
                        raise ValueError('Analysis CDS extends beyond its source block')
                    matching.append(block)
                    position += 1
                shapes[owner] = matching
                exported[owner].extend(matching)
                if identifier:
                    owner_shapes[identifier][owner].extend(matching)
        records.append((line, identifier, attributes.get('Parent', ()), shapes))
    del source
    for owner, candidate in by_owner.items():
        if sorted(exported[owner]) != sorted(tuple(b) for b in candidate['blocks']):
            raise ValueError('Analysis GFF does not contain the exact admitted CDS path')
    del exported, indexes, by_owner
    feature_ids = {}
    replacements = defaultdict(set)
    for identifier, paths in sorted(owner_shapes.items()):
        groups = defaultdict(list)
        for owner, shape in sorted(paths.items()):
            groups[tuple(sorted(shape))].append(owner)
        if len(groups) == 1 and next(iter(groups)):
            continue  # A single nonempty shape keeps the original ID for every owner.
        for shape, owners in sorted(groups.items()):
            assigned = identifier
            if len(groups) > 1 and shape:
                key = json.dumps([identifier, shape, owners], sort_keys=True)
                assigned = identifier + '_gganalysis_' + hashlib.sha256(key.encode()).hexdigest()[:16]
                suffix = 0
                while assigned in used_ids:
                    suffix += 1
                    assigned = identifier + '_gganalysis_' + hashlib.sha256(key.encode()).hexdigest()[:16] + '_' + str(suffix)
                used_ids.add(assigned)
            for owner in owners:
                feature_ids[identifier, owner] = assigned
            if shape:
                replacements[identifier].add(assigned)
        replacements.setdefault(identifier, set())
    del owner_shapes, used_ids

    def replace_attribute(text, key, values):
        replacement = key + '=' + ','.join(quote(str(value), safe='._-:') for value in values)
        parts = text.split(';')
        if any(part.startswith(key + '=') for part in parts):
            return ';'.join(replacement if part.startswith(key + '=') else part for part in parts)
        return text.rstrip(';') + ';' + replacement
    # Only features clipped away entirely can orphan non-CDS descendants.
    # Propagate those losses to a fixed point without allocating a second
    # copy of the graph, and retain multiply-parented rows with a live owner.
    removed = {identifier for identifier, values in replacements.items() if not values}
    if removed:
        changed = True
        while changed:
            changed = False
            for _, identifier, parents, shapes in records:
                if (shapes is None and identifier and identifier not in removed and parents
                        and all(parent in removed for parent in parents)):
                    removed.add(identifier)
                    changed = True

    for line, identifier, parents, shapes in records:
        if parents is None:
            stream.write(line)
            continue
        if shapes is None:
            if parents:
                mapped = sorted({value for parent in parents if parent not in removed
                                 for value in replacements.get(parent, (parent,))})
                if not mapped:
                    continue
                if list(parents) != mapped:
                    prefix, attrs = line.rsplit('\t', 1)
                    line = prefix + '\t' + replace_attribute(attrs, 'Parent', mapped)
            stream.write(line + '\n')
            continue
        groups = defaultdict(list)
        for owner, blocks in shapes.items():
            assigned = feature_ids.get((identifier, owner), identifier)
            for block in blocks:
                groups[block, assigned].append(owner)
        for (block, assigned), owners in sorted(groups.items()):
            revised = line.split('\t')
            revised[3], revised[4], revised[7] = str(block[0] + 1), str(block[1]), str(block[2])
            if parents:
                revised[8] = replace_attribute(revised[8], 'Parent', sorted(owners))
            if identifier and assigned != identifier:
                revised[8] = replace_attribute(revised[8], 'ID', [assigned])
            stream.write('\t'.join(revised) + '\n')


def source_phase_repair(candidate, species):
    """A complete, source-matching CDS fixes conflicting numeric phases uniquely."""
    quality = candidate['quality']
    blocks = candidate['blocks']
    sequence = candidate['cds']
    if (not quality.get('phase_conflict') or not quality.get('has_start') or not quality.get('has_stop')
            or quality.get('partial') or not blocks or blocks[0][2] != 0
            or any(block[2] not in (0, 1, 2) for block in blocks)
            or not any(record['cds'].upper() == sequence for record in candidate.get('source_cds', []))
            or rescue.phase_conventions([{'start': a, 'end': b, 'phase': str(p)} for a, b, p in blocks])):
        return None
    fixed = rescue.coding_phases(blocks)
    shape = candidate['seqid'], candidate['strand'], fixed
    identifier = species + '_ggphase_' + hashlib.sha256(repr((candidate['source_gene_id'], shape)).encode()).hexdigest()[:16]
    return {'candidate_id': identifier, 'kind': 'phase_only', 'adoption': 'automatic',
            'basis': 'exact_source_cds', 'seqid': candidate['seqid'], 'strand': candidate['strand'],
            'cds': fixed, 'cds_sha256': hashlib.sha256(sequence.encode()).hexdigest(), 'support': []}


def automatic_coding_gain(original, checked, *, syntenic):
    """Keep the intact source CDS or extend a partial model in the same frame."""
    old, new = original['cds'], checked['sequence']
    if len(new) - len(old) < 3 * max(15, .10 * len(old) / 3):
        return False
    _, in_frame = coding_overlap({**original, 'cds': original['blocks']}, checked)
    quality = original['quality']
    blocks, repaired = original['blocks'], checked['cds']
    start_side, stop_side = (0, 1) if original['strand'] == '+' else (1, 0)
    same_start = blocks[0][start_side] == repaired[0][start_side]
    same_stop = blocks[-1][stop_side] == repaired[-1][stop_side]
    if refinement_native_splits.complete_source_orf(original) or not syntenic:
        if in_frame == len(old) and (new.endswith(old) or new.startswith(old)):
            return True
        return bool(quality.get('has_stop') and same_start and in_frame >= len(old) - 3 and new.startswith(old[:-3]))
    return (quality['partial'] and in_frame * 3 >= len(old) * 2
            and ((quality['has_start'] and same_start) or (quality['has_stop'] and same_stop)))


def _reciprocal_partial_extension(original, checked, support, params):
    """Allow a partial terminal exon to end at a new splice on the incomplete side."""
    quality = original['quality']
    if (not quality['partial'] or quality['has_start'] == quality['has_stop']
            or any('internal_gap_locus' in h for h in support)
            or len(checked['sequence']) - len(original['cds']) < max(45, .10 * len(original['cds']))):
        return []
    old, new = original['blocks'], checked['cds']
    _, frame = coding_overlap({**original, 'cds': old}, checked)
    if frame < .90 * len(original['cds']) or len(new) <= len(old):
        return []
    # Compare from the known terminus toward the unfinished one.
    if quality['has_stop']:
        old, new = old[::-1], new[::-1]
    side = 0 if (original['strand'] == '+') == quality['has_start'] else 1
    last = len(old) - 1
    if old[:last] != new[:last] or old[last][side] != new[last][side]:
        return []
    strong = [h for h in support if h.get('reciprocal_locus') == original['source_gene_id']
              and h.get('query') and not h.get('ambiguous_projection') and h['identity'] >= .50 and h['coverage'] >= .90]
    donors = {h['donor'] for h in strong}
    if len(donors) < max(2, params['min_support']) or len({(h['donor'], h['query']) for h in strong}) != len(donors):
        return []
    return strong


def repair_coordinates(review):
    blocks = review['cds']
    return {'seqid': review['seqid'], 'strand': review['strand'], 'cds': blocks,
            'start': min(b[0] for b in blocks), 'end': max(b[1] for b in blocks)}


def automatic_model_choices(options, originals, ownership, genome, code, params, *, rna_check=None):
    """Choose a unique qualifying path and keep competing qualifying paths unresolved."""
    candidates = defaultdict(list)
    for owner, rows in options.items():
        original, _ = originals[owner]
        supported = []
        for review in rows:
            coordinates = repair_coordinates(review)
            geometry, exact = rescue.model_repair_geometry(coordinates, ownership)
            if [row['gene_id'] for row in geometry] != [owner]:
                continue
            basis = review.get('basis', 'exact_source_cds')
            if review['kind'] == 'phase_only':
                if not exact:
                    continue
                # This path has exact source evidence rather than alignment metrics.
                metrics = {'coverage': 0., 'identity': 0.}
                checks = {**params, 'minimum_coverage': 0., 'minimum_identity': 0., 'minimum_broad_coverage': 0.}
                support = []
            else:
                if exact or geometry != review['owner_overlap']:
                    continue
                support = [row for row in review['support']
                           if owner in (row.get('syntenic_locus'), row.get('reciprocal_locus'), row.get('internal_gap_locus'), row.get('terminal_locus'))
                           and row['donor'] != original['species']
                           and homology_supported(row['coverage'], row['identity'], params)]
                if len({row['donor'] for row in support}) < max(2, params['min_support']):
                    continue
                syntenic = len({row['donor'] for row in support if row.get('syntenic_locus') == owner}) >= max(2, params['min_support'])
                basis = 'syntenic_cds_gain' if syntenic else 'reciprocal_cds_extension'
                metrics, checks = support[0], params
            checked = rescue.validate_model({**coordinates, 'coverage': metrics['coverage'],
                                             'identity': metrics['identity'], 'frameshift': False},
                                            genome, code, checks)
            if (checked['problems'] or checked['cds'] != review['cds']
                    or hashlib.sha256(checked['sequence'].encode()).hexdigest() != review['cds_sha256']):
                continue
            if review['kind'] == 'coding_path':
                gain = automatic_coding_gain(original, checked, syntenic=syntenic)
                if not gain and (strong := _reciprocal_partial_extension(original, checked, support, params)):
                    gain, support, basis = True, strong, 'reciprocal_partial_cds_extension'
                ordinary = {h['donor'] for h in support if 'internal_gap_locus' not in h}
                if not gain or len(ordinary) < max(2, params['min_support']):
                    gap_donors = {h['donor'] for h in support if 'internal_gap_locus' in h or 'syntenic_locus' in h}
                    _, frame = coding_overlap({**original, 'cds': original['blocks']}, checked)
                    if (not rna_check or not any('internal_gap_locus' in h for h in support)
                            or len(gap_donors) < max(2, params['min_support'])
                            or refinement_native_splits.complete_source_orf(original)
                            or frame < .90 * len(original['cds'])
                            or len(checked['sequence']) - len(original['cds']) < max(45, .10 * len(original['cds']))):
                        continue
                    basis = 'conserved_internal_gap_with_target_rna'

            if review['kind'] == 'coding_path' and any('terminal_locus' in row for row in support):
                old, new = original['cds'], checked['sequence']
                support = [row for row in support if 'terminal_locus' not in row or
                           (new.endswith(old) if row['terminal_side'] == 'N' else new.startswith(old[:-3]))]
                if len({row['donor'] for row in support}) < max(2, params['min_support']):
                    continue
                if any('terminal_locus' in row for row in support) and not syntenic:
                    basis = 'comparative_terminal_extension'
            supported.append(({**review, 'owner_overlap': geometry, 'support': support,
                               'adoption': 'automatic', 'basis': basis}, checked))
        if supported:
            candidates[owner] = supported
    excluded = rna_check(candidates, originals) if rna_check else set()
    choices = []
    for owner, supported in candidates.items():
        original, chosen = originals[owner]
        supported = [pair for pair in supported if pair[0]['candidate_id'] not in excluded]
        if len(supported) != 1:
            continue
        review, checked = supported[0]
        if chosen['candidate_id'] == original['candidate_id'] or (
                chosen['cds'] == checked['sequence'] and chosen['blocks'] == review['cds']
                and chosen['seqid'] == review['seqid'] and chosen['strand'] == review['strand']):
            choices.append((review, checked))
    return choices


def fragment_donor_span(aligner, protein, donor, params):
    """Bound the union of credible optimal placements on the donor."""
    if not protein or len(protein) * len(donor) > params.get('terminal_max_alignment_cells', 25_000_000):
        return None
    low, high = len(donor), 0
    for index, alignment in enumerate(islice(aligner.align(protein, donor), 9)):
        if index == 8:
            return None
        blocks = list(zip(*alignment.aligned, strict=True))
        paired = sum(int(b - a) for (a, b), _ in blocks)
        identical = sum(sum(x == y for x, y in zip(protein[a:b], donor[c:d], strict=True))
                        for (a, b), (c, d) in blocks)
        if paired * 3 < len(protein) * 2 or identical < paired * params['minimum_identity']:
            return None
        low = min(low, int(blocks[0][1][0]))
        high = max(high, int(blocks[-1][1][1]))
    return (low, high) if low < high else None


def complementary_split_support(fragments, support, proteins, params):
    """Require separate, ordered regions of the same donor for all fragments."""
    aligner = PairwiseAligner(mode='local', match_score=2, mismatch_score=-1,
                              open_gap_score=-5, extend_gap_score=-.5)
    accepted = []
    for hit in support:
        donor = proteins.get(hit['donor'], {}).get(hit['query'], '').upper().removesuffix('*')
        if not donor or set(donor) - set('ACDEFGHIKLMNPQRSTVWYX'):
            continue
        spans = []
        for fragment in fragments:
            span = fragment_donor_span(aligner, fragment['protein'], donor, params)
            if span is None or (spans and spans[-1][1] > span[0]):
                break
            spans.append(span)
        else:
            accepted.append({**hit, 'fragment_donor_intervals': [
                {'gene_id': fragment['source_gene_id'], 'start': start, 'end': end}
                for fragment, (start, end) in zip(fragments, spans, strict=True)]})
    return accepted


def conserved_split_bridge(protein, donor, start, end, params):
    """Require the bridge and flanking codons to align through one homologous segment."""
    if len(protein) * len(donor) > params.get('terminal_max_alignment_cells', 25_000_000):
        return None
    aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-1,
                              open_gap_score=-5, extend_gap_score=-.5)
    evidence, donor_start = [], None
    for index, alignment in enumerate(islice(aligner.align(protein, donor), 9)):
        if index == 8:
            return None
        pairs = {int(a + k): int(c + k) for (a, b), (c, _) in zip(*alignment.aligned, strict=True)
                 for k in range(int(b - a))}
        flank_start = pairs.get(start - 3)
        if flank_start is None or any(pairs.get(i) != flank_start + offset
                                     for offset, i in enumerate(range(start - 3, end + 3))):
            return None
        if donor_start is not None and donor_start != flank_start + 3:
            return None
        donor_start = flank_start + 3
        coverage = len(pairs) / max(len(protein), len(donor))
        identity = sum(protein[i] == donor[j] for i, j in pairs.items()) / len(pairs)
        identical = sum(protein[i] == donor[pairs[i]] for i in range(start, end))
        if (coverage < .90 or identity < .80 or identical * 4 < (end - start) * 3
                or not homology_supported(coverage, identity, params)):
            return None
        evidence.append({'coverage': coverage, 'identity': identity, 'identical_bridge_residues': identical})
    if not evidence:
        return None
    return {**min(evidence, key=lambda row: (row['coverage'], row['identity'])),
            'candidate_interval': [start, end], 'donor_interval': [donor_start, donor_start + end - start]}


def same_species_bridge_support(fragments, checked, hits, proteins, reference_by_query, code, params):
    """Recheck a missing stop, a complete downstream model and a distinct intact copy."""
    if len(checked['cds']) != 1 or len(fragments) != 2:
        return []
    first, second = fragments
    if (first['quality']['has_stop'] or not second['quality']['valid_orf']
            or any(len(fragment['blocks']) != 1
                   or coding_overlap({**fragment, 'cds': fragment['blocks']}, checked)[1] != len(fragment['cds'])
                   for fragment in fragments)):
        return []
    lower, upper, _ = checked['cds'][0]
    if checked['strand'] == '+':
        left, right = first['blocks'][0][1] - lower, second['blocks'][0][0] - lower
    else:
        left, right = upper - first['blocks'][0][0], upper - second['blocks'][0][1]
    if left % 3 or right % 3 or right - left < 24:
        return []
    protein = str(Seq(checked['sequence']).translate(table=code)).removesuffix('*')
    accepted = []
    members = {fragment['source_gene_id'] for fragment in fragments}
    for hit in complementary_split_support(fragments, hits, proteins, params):
        reference = reference_by_query.get(hit['query'])
        if reference is None or reference['source_gene_id'] in members:
            continue
        if (reference['seqid'] == checked['seqid']
                and min(a for a, _, _ in reference['blocks']) < upper
                and max(b for _, b, _ in reference['blocks']) > lower):
            continue
        bridge = conserved_split_bridge(protein, reference['protein'], left // 3, right // 3, params)
        if bridge:
            accepted.append({**hit, 'reference_gene_id': reference['source_gene_id'],
                             'reference_transcript_id': reference['source_transcript_id'], 'coding_bridge': bridge})
    return accepted


def automatic_split_choices(options, originals, ownership, genome, code, params, species, *,
                            prediction_gff=None, donor_proteins=None, same_species_references=None, native_paths=None):
    """Combine published geometry with independent evidence for one complete CDS."""
    choices = []
    predictions = None
    donor_proteins = donor_proteins or {}
    same_species_references = same_species_references or {}
    minimum_donors = max(2, params['min_support'])
    for review in options:
        members = {row['gene_id'] for row in review['owner_overlap']}
        if not members <= originals.keys():
            continue
        fragments = sorted((originals[member] for member in members),
                           key=lambda row: min(a for a, _, _ in row['blocks']),
                           reverse=review['strand'] == '-')
        intact = [row for row in fragments if refinement_native_splits.complete_source_orf(row)]
        if len(intact) > 1:
            continue
        coordinates = repair_coordinates(review)
        if rescue.split_model_geometry(coordinates, ownership) != review['owner_overlap']:
            continue
        eligible, _ = refinement_native_splits.projection_votes(review, set(donor_proteins) - {species}, params)
        external = [row for row in review['support'] if row['query'] in eligible.get(row['donor'], ())
                    and homology_supported(row['coverage'], row['identity'], params)]
        if len({row['donor'] for row in external}) < minimum_donors:
            external = []
        same_species = [row for row in same_species_split_hits(review, species)
                        if row['query'] in same_species_references
                        and homology_supported(row['coverage'], row['identity'], params)]
        if not (external or same_species):
            continue
        hit = (external or same_species)[0]
        checked = rescue.validate_model({**coordinates, 'coverage': hit['coverage'],
                                         'identity': hit['identity'], 'frameshift': False},
                                        genome, code, params)
        if (checked['problems'] or checked['cds'] != review['cds']
                or hashlib.sha256(checked['sequence'].encode()).hexdigest() != review['cds_sha256']):
            continue
        for original in fragments:
            _, in_frame = coding_overlap({**original, 'cds': original['blocks']}, checked)
            length = len(original['cds'])
            if refinement_native_splits.complete_source_orf(original):
                if in_frame != length or len(checked['sequence']) <= length:
                    break
            elif in_frame < .80 * length:
                break
        else:
            # Projection-only joins go through the shared protein/architecture
            # search, even when every source fragment is incomplete.
            support = []
            if intact and external and prediction_gff and donor_proteins:
                if predictions is None:
                    predictions = defaultdict(list)
                    if native_paths is None:
                        native_paths = annevo_gene_models.read_paths(prediction_gff, genome, engine='oriongeno')
                    for path in native_paths:
                        predictions[coding_shape(path)].append(path['native_transcript_id'])
                transcripts = predictions.get(coding_shape(checked))
                if transcripts:
                    complementary = complementary_split_support(fragments, external, donor_proteins, params)
                    if len({row['donor'] for row in complementary}) >= minimum_donors:
                        support = complementary
                        evidence = {'basis': 'oriongeno_and_complementary_donors',
                                    'oriongeno_transcripts': sorted(transcripts)}
            if not support and same_species:
                support = same_species_bridge_support(
                    fragments, checked, same_species, donor_proteins, same_species_references, code, params)
                evidence = {'basis': 'same_species_copy_and_conserved_coding_bridge'}
            if support:
                choices.append(({**review, **evidence, 'support': support, 'adoption': 'automatic'}, checked))
    return choices


def independent_source_phases(source_gff, options, originals):
    """Return phase repairs whose CDS rows can be edited without affecting other transcripts."""
    expected = {}
    for owner, rows in options.items():
        if rows[0]['kind'] == 'phase_only':
            model = originals[owner][0]
            expected[owner] = {(model['seqid'], model['strand'], a, b, model['source_transcript_id'])
                               for a, b, _ in model['blocks']}
    if not expected:
        return set()
    pending = set().union(*expected.values())
    positions = {key[:4] for key in pending}
    seen, ambiguous = set(), set()
    with open_text(Path(source_gff)) as handle:
        for line in handle:
            if line.strip() == '##FASTA':
                break
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip().split('\t')
            if len(fields) != 9 or fields[2] != 'CDS':
                continue
            locus = fields[0], fields[6], int(fields[3]) - 1, int(fields[4])
            if locus not in positions:
                continue
            attrs = parse_gff_attributes(fields[8], keys={'Parent', 'transcript_id'})
            parents = attrs.get('Parent') or attrs.get('transcript_id', ())
            matches = {(*locus, parent) for parent in parents} & pending
            if len(parents) != 1:
                ambiguous.update(matches)
            ambiguous.update(matches & seen)
            seen.update(matches)
    return {owner for owner, keys in expected.items() if keys <= seen and not keys & ambiguous}


def adopt_published_native_splits(rows, originals, ownership, genome, code, params, name, excluded):
    """Reuse protein evidence while checking current representative and genomic ownership."""
    choices = []
    for row in rows:
        path = {**repair_coordinates(row), 'native_transcript_id': row['oriongeno_transcripts'][0]}
        shape = coding_shape(path)
        if shape in excluded:
            continue
        support = [hit for hit in row['support'] if hit['donor'] != name
                   and homology_supported(hit['coverage'], hit['identity'], params)
                   and hit['paired_coverage'] >= params['minimum_coverage']]
        if len({hit['donor'] for hit in support}) < max(2, params['min_support']):
            continue
        nominated = refinement_native_splits.nominate([path], originals, ownership, genome, code, params, name, set())
        if shape not in nominated:
            continue
        confirmed = nominated[shape]
        if any(row[k] != confirmed['review'][k] for k in ('candidate_id', 'cds_sha256', 'owner_overlap')):
            raise ValueError('Published OrionGeno split model changed: ' + row['candidate_id'])
        choices.append(({**row, 'support': support}, confirmed['checked']))
    return choices


def native_rna_counts(request, name, paths, donor_search, genome, supplied, *, bridge_witnesses=None):
    """Check complete coding paths in the indexed target RNA, when present."""
    entries = request.get('rna_bams', {}).get(name, [])
    if not entries or not paths:
        return supplied or {}
    temporary = (tempfile.TemporaryDirectory(prefix='refinement-rna-') if donor_search is None
                 else contextlib.nullcontext(donor_search.directory.parent))
    with temporary as directory:
        scratch = Path(directory) / (name + '.rna')
        scratch.mkdir(exist_ok=True)
        evidence = refinement_rna.evidence_rows(
            name, request['sources'][name]['genome'], entries, paths, scratch, limit=2, genome=genome,
            bridge_witnesses=bridge_witnesses)
    bam = rna_witness_counts(evidence)
    # An explicit path table and BAM may describe the same molecules.
    return {**(supplied or {}), **{key: max(count, (supplied or {}).get(key, 0)) for key, count in bam.items()}}


def terminal_rna_conflicts(candidates, originals, request, name, donor_search, genome, rna_counts):
    """Check altered splices with one indexed BAM pass across candidate loci."""
    def junctions(path):
        blocks = sorted(path['blocks'])
        return {(path['seqid'], path['strand'], a[1], b[0]) for a, b in zip(blocks, blocks[1:], strict=False)}
    queries, paths, witnesses, require = {}, [], {}, set()
    for owner, pairs in candidates.items():
        original = originals[owner][0]
        old = junctions(original)
        for row, checked in pairs:
            if row['kind'] != 'coding_path':
                continue
            revised = {**checked, 'blocks': checked['cds']}
            new = junctions(revised)
            if row['basis'] == 'conserved_internal_gap_with_target_rna':
                require.add(row['candidate_id'])
            if new - old or row['candidate_id'] in require:
                queries[row['candidate_id']] = old, new, rna_candidate_key(original, name), rna_candidate_key(revised, name)
                paths.extend((original, revised))
                for site in old | new:
                    witnesses.setdefault(site, {})
    counts = native_rna_counts(request, name, paths, donor_search, genome, rna_counts, bridge_witnesses=witnesses)
    observed = {site for site in witnesses if len(witnesses[site]) >= 2}
    return {key for key, (old, new, previous, path) in queries.items()
            if observed & (old - new) or (old - new and counts.get(previous, 0)) or (counts.get(path, 0) < 2 and
               ((key in require and not new - old) or
                ((key in require or observed & (old | new)) and not (new - old) <= observed)))}


def _junction_slide_pairs(projections, native_paths, records):
    """Index only frozen chains spanning a nominated pair. Transcript aliases share one shape."""
    if not projections:
        return {}
    def bounds(path):
        return path['seqid'], path['strand'], path['start'], path['end']
    spans = {bounds(path): set() for path in projections.values()}
    for path in native_paths:
        key = bounds(path)
        if key in spans:
            spans[key].add(coding_shape(path))
    pairs = {}
    for shape, path in projections.items():
        alternatives = spans[bounds(path)]
        if len(alternatives) == 1:
            other, = alternatives
            if other not in records:
                pairs[shape] = other
    return pairs


def _verify_shifted_joins(joined, shifts, ownership, genome, slides=(), native_paths=()):
    """Pair a projection with at most one intact native alternative, never an independent edit."""
    variants = defaultdict(set)
    for shape, item in joined.items():
        for owner in item['review']['owner_overlap']:
            variants[owner['gene_id']].add(shape)
    # Count even native alternatives filtered out before protein nomination.
    compound = {g for shape, change in shifts.items() if 'compound' in change and shape in joined
                for g in joined[shape]['windows']}
    predictions = defaultdict(set)
    if compound:
        for path in native_paths:
            for owner in ownership.overlapping(path):
                if owner['gene_id'] in compound:
                    predictions[owner['gene_id']].add(coding_shape(path))
    for shape, change in shifts.items():
        candidate = joined.get(shape)
        if not candidate or not candidate.get('ordinary_queries'):
            continue
        candidate['donor_shift'] = change
        review = candidate['review']
        change['proposal'] = {k: review[k] for k in ('candidate_id', 'seqid', 'strand', 'cds', 'cds_sha256',
                                                      'projection_support')}
        if change.get('reason'):
            continue
        if 'compound' in change:
            checked = candidate['checked']
            transcript = checked.get('native_transcript_id')
            if (not transcript or transcript not in review['oriongeno_transcripts']
                    or any(shape not in predictions[g] for g in candidate['windows'])
                    or any(checked[k] != v for k, v in repair_coordinates(review).items())):
                change['reason'] = 'missing_verified_native_join'
            elif any(len(predictions[g]) > 1 for g in candidate['windows']):
                change['reason'] = 'competing_native_joins'
            elif proof := refinement_native_splits.compound_intervals(candidate):
                candidate['compound'] = {**proof, 'native_transcript_id': transcript}
            else:
                change['reason'] = 'unsafe_compound_source_junctions'
            continue
        alternatives = set().union(*(variants[o['gene_id']] for o in review['owner_overlap']))
        if not review['oriongeno_transcripts']:
            alternatives.discard(shape)
        if len(alternatives) != 1:
            change['reason'] = 'competing_native_joins' if alternatives else 'missing_verified_native_join'
            continue
        other, = alternatives
        native = joined[other]
        row = native['review']
        change['native'] = {k: row[k] for k in ('candidate_id', 'cds', 'cds_sha256', 'oriongeno_transcripts')}
        if not native.get('verification_only'):
            change['reason'] = 'competing_model_edit'
        elif reason := refinement_native_splits.verify_donor_shift(candidate, native, genome):
            change['reason'] = reason
        elif (row['owner_overlap'] != review['owner_overlap']
              or rescue.split_model_geometry(native['checked'], ownership) != row['owner_overlap']):
            change['reason'] = 'changed_native_ownership'
        else:
            candidate['retained_shape'] = other
            native['decision'] = {}
    retained = {c['retained_shape'] for c in joined.values() if 'retained_shape' in c}
    for shape, other in slides:
        candidate, native = joined.get(shape), joined.get(other)
        if not candidate or not native or not native.get('verification_only') or other in retained:
            continue
        row = native['review']
        ids = row['oriongeno_transcripts']
        if not ids or not all(ids) or rescue.split_model_geometry(native['checked'], ownership) != row['owner_overlap']:
            continue
        if change := refinement_native_splits.junction_slide(candidate, native, genome):
            row['oriongeno_transcripts'] = sorted(set(ids))
            candidate['slide_shape'] = other
            native.update(junction_slide=change, decision={})
            retained.add(other)
    for shape in list(joined):
        if joined[shape].get('verification_only') and shape not in retained:
            del joined[shape]


def nominate_native_models(extensions, merges, originals, ownership, genome, code, params,
                           request, name, rna_counts, automatic, records, *, sequence_merges=False):
    projections = request.get('automatic_split_merges', {}).get(name, ())
    if not (extensions or merges or projections):
        return {}
    rna_available = bool(request.get('rna_bams', {}).get(name)) or any(
        key[0] == name for key in (rna_counts or {}))
    existing = {coding_shape(review) for review, _ in automatic}
    extensions = refinement_native_splits.nominate_extensions(
        extensions, originals, genome, code, params, name, rna_available=rna_available)
    projected, queries, ordinary = {}, {}, {}
    shifts, slide_proposals, verify_owners = {}, {}, set()
    target_rna = rna_available or request.get('accession_rna', {}).get(name)
    panel = request.get('native_split_panel', {})
    donors = set(panel.get('donors', {}).get(name, ())) - {name}
    minimum = max(2, params['min_support'])
    can_slide = (merges and not target_rna and len(donors) >= max(3, minimum)
                 and sum(map(len, panel.get('sister_clades', {}).get(name, ()))) >= 2)
    for row in projections:
        shape = coding_shape(row)
        record = records[shape]
        if shape in existing:
            record['reason'] = 'competing_model_edit'
            continue
        owners = record['source_gene_ids']
        if not all(g in originals for g in owners):
            continue
        queries[shape], ambiguous = refinement_native_splits.projection_votes(row, donors, params)
        record.update(ambiguous_donor_species=sorted(ambiguous), projection_donors=sorted(queries[shape]),
                      minimum_species=minimum)
        intact = sum(1 for g in owners if refinement_native_splits.complete_source_orf(originals[g]))
        if intact == len(owners) and intact >= 2:
            votes, withheld = refinement_native_splits.projection_votes(row, donors, params, ordinary_only=True)
            record.update(ordinary_projection_donors=sorted(votes), ambiguous_ordinary_donors=sorted(withheld))
            if len(votes) >= minimum:
                ordinary[shape] = votes
        if shape not in ordinary and len(queries[shape]) < minimum:
            record['reason'] = 'insufficient_unambiguous_projections'
            continue
        if intact == 1:
            record['reason'] = 'complete_fragment_requires_matching_native_path'
            continue
        if introduces_short_intron(row, [originals[g] for g in owners], params.get('min_intron', DEFAULT_MIN_INTRON)):
            record['reason'] = 'short_coding_intron'
            continue
        path = repair_coordinates(row)
        if rescue.split_model_geometry(path, ownership) != row['owner_overlap']:
            record['reason'] = 'changed_projection_ownership'
            continue
        record['reason'] = 'invalid_cds_or_insufficient_in_frame_retention'
        projected[shape] = row
        if shape in ordinary:
            change = refinement_native_splits.source_donor_shift(path, [originals[g] for g in owners])
            if not change and not (can_slide and len(owners) == 2):
                continue
            ambiguous = any(o.get('transcript_cds') or sorted(o['cds']) != sorted(
                b[:2] for b in originals[o['gene_id']]['blocks']) for o in ownership.overlapping(path))
            if change:
                shifts[shape] = change
                if target_rna:
                    change['reason'] = 'target_rna_available'
                elif ambiguous:
                    change['reason'] = 'ambiguous_source_junction'
                elif not change.get('reason') and 'compound' not in change:
                    verify_owners.update(owners)
            elif not ambiguous:
                slide_proposals[shape] = path
    slides = _junction_slide_pairs(slide_proposals, merges, records)
    joined = refinement_native_splits.nominate(
        merges, originals, ownership, genome, code, params, name, existing, comparative=True,
        projected_shapes=projected, rna_available=rna_available,
        verify_owners=verify_owners, verify_shapes=set(slides.values()),
        intact_only=name in request.get('native_split_publications', {}))
    for shape, candidate in refinement_native_splits.nominate(
            (repair_coordinates(row) for shape, row in projected.items() if shape not in joined),
            originals, ownership, genome, code, params, name, existing, comparative=True,
            projected_shapes=projected, intact_only=True).items():
        if candidate.get('source_fragments'):
            joined[shape] = candidate
    claims = refinement_native_splits.merge_projection_claims(request, name, donors, params) if ordinary else {}
    for shape in projected.keys() & joined.keys():
        row, review = projected[shape], joined[shape]['review']
        record = records[shape]
        if review['cds_sha256'] != row['cds_sha256'] or review['owner_overlap'] != row['owner_overlap']:
            record['reason'] = 'changed_projection_cds_or_ownership'
            del joined[shape]
        elif joined[shape].get('source_fragments'):
            record['reason'] = 'insufficient_complementary_donor_support'
            joined[shape].update(projected_queries=queries[shape], ordinary_queries=ordinary.get(shape, {}),
                                 projection_claims=claims, decision=record)
            review.update(basis='miniprot_and_complementary_donor_proteins', projection_source='miniprot',
                          projection_support=row['support'])
    verifiers = {s for s, c in joined.items() if c.get('verification_only')}
    if shifts or slides:
        _verify_shifted_joins(joined, shifts, ownership, genome, slides.items(), merges)
    if sequence_merges:
        # Keep verifier chains and previously resolved paths out of the new nomination.
        rows = {coding_shape(row): row for row in projections}
        held = {s for s in rows if records[s]['reason'] == 'insufficient_unambiguous_projections'
                and queries.get(s) and not records[s]['ambiguous_donor_species']}
        paths = chain(merges, (repair_coordinates(rows[s]) for s in rows if s in held))
        extra = refinement_native_splits.nominate(
            paths, originals, ownership, genome, code, params, name,
            existing | joined.keys() | verifiers | (rows.keys() - held), comparative=True, sequence_only=True)
        for shape, item in extra.items():
            review = item['review']
            if shape in rows:
                row = rows[shape]
                if review['cds_sha256'] != row['cds_sha256'] or review['owner_overlap'] != row['owner_overlap']:
                    records[shape]['reason'] = 'changed_projection_cds_or_ownership'
                    continue
                review.update(projection_source='miniprot', projection_support=row['support'])
            item['sequence_only'] = True
            joined[shape] = item
        claims = refinement_native_splits.merge_projection_claims(request, name, donors, params, retain_paths=True)
        for shape, item in joined.items():
            if item.get('source_fragments') and not item.get('verification_only'):
                item['sequence_claims'] = claims
                path = item['checked']
                span = {**path, 'cds': [[path['start'], path['end']]]}
                junctions = transcript_repairs_module.junctions(path['cds'])
                item['unsafe_boundaries'] = (
                    rescue.split_model_geometry(path, ownership) != item['review']['owner_overlap']
                    or any(transcript_repairs_module.junctions(m['blocks']) - junctions for m in item['protect_rna_paths'])
                    or any(o['gene_id'] not in item['windows'] or o.get('transcript_cds')
                           or sorted(o['cds']) != sorted(b[:2] for b in originals[o['gene_id']]['blocks'])
                           for o in ownership.overlapping(span)))
    return {shape: candidate for shape, candidate in (extensions | joined).items() if shape not in existing}


def native_model_choices(proposals, params, request, name, donor_search, genome, rna_counts, *, batch=None):
    if not proposals:
        return []
    hits = donor_search.support(name, proposals, params, batch=batch)
    rna_paths, sites, junctions = [], {}, {}
    for shape in hits:
        candidate = proposals[shape]
        if 'decision' in candidate:
            checked = candidate['checked']
            old = {site for original in candidate['protect_rna_paths']
                   for site in transcript_repairs_module.junctions(original['blocks'])}
            new = set(transcript_repairs_module.junctions(checked['cds']))
            junctions[shape] = old - new, new - old
            for site in old ^ new:
                sites[(checked['seqid'], checked['strand'], *site)] = {}
        if candidate['protect_rna_paths']:
            rna_paths.append({**candidate['checked'], 'blocks': candidate['checked']['cds']})
            rna_paths.extend(candidate['protect_rna_paths'])
    counts = native_rna_counts(request, name, rna_paths, donor_search, genome, rna_counts, bridge_witnesses=sites)
    choices = []
    for shape, support in hits.items():
        candidate = proposals[shape]
        review, checked = candidate['review'], candidate['checked']
        if candidate['protect_rna_paths']:
            count = counts.get(rna_candidate_key({**checked, 'blocks': checked['cds']}, name), 0)
            opponent = max(counts.get(rna_candidate_key(old, name), 0) for old in candidate['protect_rna_paths'])
            if 'decision' in candidate:
                record = candidate['decision']
                lost, added = junctions[shape]
                evidence = {site: len(sites[(checked['seqid'], checked['strand'], *site)]) for site in lost | added}
                record.update(original_rna_witnesses=opponent, whole_cds_rna_witnesses=count,
                              lost_junction_witnesses=max((evidence[s] for s in lost), default=0),
                              new_junction_witnesses=[evidence[s] for s in sorted(added)])
                if opponent or record['lost_junction_witnesses'] >= 2:
                    record['reason'] = 'original_fragment_supported_by_rna' if opponent else 'replicated_lost_junction'
                    continue
                if any(record['new_junction_witnesses']):
                    review['new_junction_witnesses'] = record['new_junction_witnesses']
                record['reason'] = 'competing_model_edit'
            if (not candidate.get('source_fragments') and count < 2) or opponent:
                continue
            if count:
                review = {**review, 'whole_cds_rna_witnesses': count}
        choices.append(({**review, 'support': support}, checked))
    return choices


def distinguish_projected_joins(automatic, native, projections, search, name, params):
    """Rank qualified joins only within an identical group of source genes."""
    preferred = {}
    if not projections or not search:
        return preferred
    groups = defaultdict(dict)
    for row, checked in automatic:
        if not row.get('kind'):
            groups[frozenset(h['gene_id'] for h in row['owner_overlap'])][coding_shape(row)] = (row, checked)
    projected = {coding_shape(row): row for row in projections}
    for members, choices in groups.items():
        if len(choices) < 2 or not choices.keys() <= projected.keys():
            continue
        ordinary = {shape for shape in choices if native.get(shape, {}).get('ordinary_bridge')}
        if ordinary:
            # Only a projection-only alternative may yield to an ordinary join.
            # A second ordinary CDS, native path or RNA witness keeps the conflict.
            rivals = choices.keys() - ordinary
            if len(ordinary) == 1 and all(projection_only_rival(choices[shape][0], params) for shape in rivals):
                preferred[members] = ordinary
                winner = choices[next(iter(ordinary))][0]['candidate_id']
                for shape in rivals:
                    native[shape]['decision'].update(reason='superseded_by_ordinary_coding_bridge',
                                                     preferred_candidate_id=winner)
            continue
        if not search.flanking_blocks:
            continue
        localized, elsewhere = [], set()
        for shape, (row, span) in choices.items():
            donors = defaultdict(set)
            for h in projected[shape]['support']:
                if h['donor'] != name and homology_supported(h['coverage'], h['identity'], params):
                    donors[h['donor']].add(h['query'])
            if not donors or row.get('whole_cds_rna_witnesses'):
                continue
            locations = {d: search.relative_locus(name, d, span, qs)
                         for d, qs in donors.items()}
            if all(x == 'outside' for x in locations.values()):
                elsewhere.add(shape)
                continue
            if not native.get(shape, {}).get('source_fragments'):
                continue
            same = {h['donor'] for h in row['support'] if h['query'] in donors.get(h['donor'], ())}
            if len(same) >= 3 and sum(locations[d] == 'inside' for d in same) >= 2:
                localized.append(shape)
        if len(localized) == 1 and choices.keys() - set(localized) == elsewhere:
            preferred[members] = set(localized)
            choices[localized[0]][0]['basis'] = 'syntenic_donor_projections_over_off_locus_alternatives'
    return preferred


def projection_only_rival(row, params):
    """Require positive evidence that a competing join used a widened search."""
    if (row.get('projection_source') != 'miniprot' or row.get('oriongeno_transcripts')
            or row.get('whole_cds_rna_witnesses') or row.get('new_junction_witnesses')):
        return False
    voters = {(hit['donor'], hit['query']) for hit in row['support']}
    return any(hit.get('projection_origin') == 'architecture' and (hit['donor'], hit['query']) in voters
               and homology_supported(hit['coverage'], hit['identity'], params)
               for hit in row['projection_support'])


def accession_repair_candidates(rows, originals, ownership, genome, code, params, species):
    """Revalidate projected CDS before consulting independent accession transcripts."""
    candidates = {}
    for row in rows:
        members = tuple(h['gene_id'] for h in row['owner_overlap'])
        if not all(g in originals for g in members) or row.get('kind') not in (None, 'coding_path'):
            continue
        path = repair_coordinates(row)
        single = len(members) == 1
        if single != bool(row.get('kind')) or path['end'] - path['start'] > params['max_interval']:
            continue
        geometry = (rescue.model_repair_geometry(path, ownership)[0] if single else
                    rescue.split_model_geometry(path, ownership))
        if geometry != row['owner_overlap']:
            continue
        support = [h for h in row['support'] if h['donor'] != species
                   and homology_supported(h['coverage'], h['identity'], params)
                   and (not single or members[0] in (h.get('syntenic_locus'), h.get('reciprocal_locus')))]
        if len({h['donor'] for h in support}) < max(2, params['min_support']):
            continue
        models = [originals[g] for g in members]
        if any(coding_overlap({**m, 'cds': m['blocks']}, path)[1] < (.90 if single else 2 / 3) * len(m['cds'])
               for m in models):
            continue
        checked = rescue.validate_model({**path, 'coverage': 1., 'identity': 1., 'frameshift': False},
                                        genome, code, params)
        if (checked['problems'] or checked['cds'] != row['cds']
                or hashlib.sha256(checked['sequence'].encode()).hexdigest() != row['cds_sha256']):
            continue
        old = tuple(m['protein'].upper().removesuffix('*') for m in models)
        protein = str(Seq(checked['sequence']).translate(table=code)).removesuffix('*')
        if single and len(protein) - len(old[0]) < max(15, .10 * len(old[0])):
            continue
        candidates[row['candidate_id']] = (dict(owners=members, old=old, new=(protein,)),
                                            {**row, 'support': support, 'adoption': 'automatic'}, checked)
    return candidates


def accession_model_choices(candidates, evidence, originals, request, name, search, genome, supplied):
    choices = []
    paths, sites, lost = {}, {}, {}
    for key in candidates.keys() & evidence.keys():
        row, review, checked = candidates[key]
        revised = sorted(checked['cds'])
        new = {(a[1], b[0]) for a, b in pairwise(revised)}
        removed = set()
        for owner in row['owners']:
            original = paths[owner] = originals[owner]
            blocks = sorted(original['blocks'])
            removed.update((original['seqid'], original['strand'], a[1], b[0])
                           for a, b in pairwise(blocks) if (a[1], b[0]) not in new)
        lost[key] = removed
        sites.update((site, {}) for site in removed)
    counts = native_rna_counts(request, name, list(paths.values()), search, genome, supplied, bridge_witnesses=sites)
    for key, removed in lost.items():
        row, review, checked = candidates[key]
        if (any(len(sites[site]) >= 2 for site in removed)
                or any(counts.get(rna_candidate_key(paths[g], name), 0) for g in row['owners'])):
            continue
        choices.append(({**review, 'accession_rna_support': evidence[key],
                         'basis': 'syntenic_accession_transcript_and_donor_projections'}, checked))
    return choices


def better_transcript_representatives(comparisons, search, params):
    """Compare alternatives and the current representative against identical donor proteins."""
    if not comparisons:
        return set()
    if params.get('policy') == 'longest':
        return {key for key, (new, old, _) in comparisons.items() if len(new['cds']) > len(old['cds'])}
    if not search:
        return set()
    wanted = defaultdict(set)
    references = {}
    for key, (_, _, hits) in comparisons.items():
        species = defaultdict(set)
        for h in hits:
            if h.get('query') and (h.get('syntenic_locus') or h.get('reciprocal_locus')):
                species[h['donor']].add(h['query'])
        references[key] = {d: next(iter(q)) for d,q in species.items() if len(q) == 1}
        for d,q in references[key].items():
            wanted[d].add(q)
    proteins = {d:{q:p for q,p in search._proteins(d) if q in queries} for d,queries in wanted.items()}
    better = set()
    for key, (new, old, _) in comparisons.items():
        gains = []
        for donor, query in references[key].items():
            protein = proteins[donor].get(query)
            if protein:
                reference = {'protein':protein}
                a = pair_score({'protein':new['protein']}, reference)
                b = pair_score({'protein':old['protein']}, reference)
                if not a.bounded and not b.bounded:
                    gains.append(a.score - b.score)
        if len(gains) >= max(2, params['min_support']) and min(gains) > 0 and min(gains) >= params['min_margin']:
            better.add(key)
    return better


def reusable_transcript_prediction(gene, shape, selected_id):
    matches = [c for c in gene['candidates'] if c.get('blocks') and
               coding_shape({**c, 'cds': c['blocks']}) == shape]
    if not matches:
        return True, None
    if len(matches) == 1:
        model = matches[0]
        if (model['origin'] == 'predicted' and model['candidate_id'] != selected_id
                and not model.get('rescue_alternative_coding_path')
                and not model.get('same_coordinate_source_repair')):
            return True, model
    return False, None


def publish_transcript_repairs(proposals, anchored, name, code, params, genome, request, search,
                               supplied, owners, selected, repaired, audit, transcript_repairs, blocked, short_audit=None):
    """Publish supported isoforms; promotion is a separate, per-gene decision."""
    sites, paths = {}, {}
    translations = defaultdict(set)
    for shape, item in proposals.items():
        source, checked = item['models'][0], item['checked']
        revised = {**checked, 'blocks': checked['cds']}
        owner = source['source_gene_id']
        translations[owner, item['protein']].add(shape)
        gene = owners[owner]
        current_id = selected[gene['gene_id']]['candidate_id']
        current = next((c for c in gene['candidates'] if c['candidate_id'] == current_id), None)
        for path in (source, revised, *([current] if current and current['blocks'] else [])):
            paths[rna_candidate_key(path, name)] = path
        removed = transcript_repairs_module.junctions(source['blocks']) - transcript_repairs_module.junctions(checked['cds'])
        item['lost_junctions'] = [(source['seqid'], source['strand'], a, b) for a, b in removed]
        sites.update((site, {}) for site in item['lost_junctions'])
    counts = native_rna_counts(request, name, list(paths.values()), search, genome, supplied,
                               bridge_witnesses=sites) if paths else supplied or {}
    pending = defaultdict(list)
    comparisons = {}
    for shape, item in proposals.items():
        models, row, checked = item['models'], item['review'], item['checked']
        source = models[0]
        owner, identifier = source['source_gene_id'], row['candidate_id']
        gene = owners[owner]
        if blocked.overlapping(checked, owner=gene['gene_id']):
            continue
        selection = selected[gene['gene_id']]
        current = next((c for c in gene['candidates'] if c['candidate_id'] == selection['candidate_id']), None)
        if current is None and gene['gene_id'] not in repaired:
            continue
        support = row['support']
        independent = {h['donor'] for h in support if h['donor'] != name}
        if len(independent) < max(2, params['min_support']):
            continue
        accession = anchored.get(('transcript', identifier), [])
        if (len(translations[owner, item['protein']]) != 1 or
                any(c.get('protein') == item['protein'] and c is not item.get('prediction')
                    for c in gene['candidates'])):
            accession = []
        revised_key = name, shape[0], shape[1], tuple(b[:2] for b in shape[2])
        rna = counts.get(revised_key, 0)
        old_rna = counts.get(rna_candidate_key(source, name), 0)
        old_witness = bool(old_rna or any(len(sites[k]) >= 2 for k in item['lost_junctions'])
                           or any(v.get('original_transcript_witnesses') for v in accession))
        syntenic = {h['donor'] for h in support if h.get('syntenic_locus') == owner}
        syntenic_gain = len(syntenic) >= max(2, params['min_support'])
        ordinary = {h['donor'] for h in support if owner in (h.get('reciprocal_locus'), h.get('syntenic_locus'))}
        conserved_gain = (len(ordinary) >= max(2, params['min_support'])
                          and automatic_coding_gain(source, checked, syntenic=syntenic_gain))
        if (not conserved_gain and not accession and rna < 2
                and (strong := _reciprocal_partial_extension(source, checked, support, params))):
            conserved_gain = True
            support = strong
            independent = {h['donor'] for h in strong}
            row = {**row, 'support': support}
        partial = not refinement_native_splits.complete_source_orf(source)
        independent_native = bool(item.get('windows') and partial)
        direct = rna >= 2 or bool(accession)
        if not (direct or conserved_gain or independent_native):
            continue
        tids = sorted({m['source_transcript_id'] for m in models})
        basis = ('target_rna_transcript_repair' if rna >= 2 else 'accession_rna_transcript_repair'
                 if accession else 'comparative_transcript_repair')
        candidate = dict(candidate_id=identifier, species=name, gene_id=gene['gene_id'],
                         gene_token=gene.get('gene_token', gene['gene_id']), source_gene_id=owner,
                         source_transcript_id=identifier + '.t1', origin='automatic_model_repair',
                         blocks=checked['cds'], seqid=row['seqid'], strand=row['strand'], cds=checked['sequence'],
                         repair_kind='coding_path', derived_from_transcripts=tids,
                         support={'donors': sorted(independent)})
        prediction = item.get('prediction')
        if prediction:
            if prediction['cds'] != candidate['cds']:
                continue
            candidate.update(candidate_id=prediction['candidate_id'], source_transcript_id=prediction['source_transcript_id'],
                             reused_prediction=True)
            candidate['support'] = {**prediction.get('support', {}), **candidate['support']}
        if row.get('oriongeno_transcripts'):
            candidate['support']['oriongeno'] = [{'native_transcript_id': t} for t in sorted(set(row['oriongeno_transcripts']))]
        candidate['quality'] = validate_candidate(candidate, code)
        if not candidate['quality']['valid_orf']:
            continue
        if not short_cds.allows(params, name, 'transcript_repair', candidate, short_audit,
                                support={'donors': sorted(independent), 'rna_witnesses': rna, 'accession_rna': accession}):
            continue
        record = {**row, 'species': name, 'gene_id': gene['gene_id'], 'derived_from_transcripts': tids,
                  'source_transcript_id': candidate['source_transcript_id'], 'basis': basis,
                  'previous_candidate_id': selection['candidate_id'],
                  'cds_changes': transcript_repairs_module.changed_blocks(source['blocks'], candidate['blocks'])}
        if prediction:
            record.update(candidate_id=candidate['candidate_id'], rescue_or_native_candidate_id=identifier)
        if accession:
            record['accession_rna_support'] = accession
        if rna or old_witness:
            record.update(whole_cds_rna_witnesses=rna, original_path_supported=old_witness)
        local_confirmation = rna >= 2 or bool(accession and syntenic_gain)
        can_promote = (current is not None and current['candidate_id'] in {m['candidate_id'] for m in models}
                       and not old_witness and (direct or partial)
                       and (selection.get('status') != 'ambiguous_correspondence' or local_confirmation))
        if (direct and not can_promote and current is not None and current['origin'] == 'original'
                and not old_witness and not counts.get(rna_candidate_key(current, name), 0)
                and selection.get('status') != 'ambiguous_correspondence'
                and not transcript_repairs_module.protected(current)
                and current['candidate_id'] not in {m['candidate_id'] for m in models}):
            comparisons[candidate['candidate_id']] = candidate, current, support
        pending[gene['gene_id']].append((candidate, record, direct, can_promote))
    better = better_transcript_representatives(comparisons, search, params)
    overlaps = rescue.OwnershipIndex([{**repair_coordinates(record), 'gene_id': gene_id}
                                     for gene_id, entries in pending.items() for _, record, _, _ in entries])
    for gene_id, entries in pending.items():
        by_source = defaultdict(list)
        for candidate, record, direct, eligible in entries:
            if overlaps.overlapping(repair_coordinates(record), owner=gene_id):
                continue
            if candidate['candidate_id'] in better:
                eligible = True
                record['representative_evidence'] = 'longest' if params['policy'] == 'longest' else 'conserved_donor_score'
            by_source[tuple(record['derived_from_transcripts'])].append((candidate, record, direct, eligible))
        keep = [entry for group in by_source.values() for entry in group if entry[2] or len(group) == 1]
        promotable = [c['candidate_id'] for c, _, _, eligible in keep if eligible]
        originally_ambiguous = selected[gene_id].get('status') == 'ambiguous_correspondence'
        for candidate, record, _, eligible in keep:
            representative = eligible and len(promotable) == 1 and gene_id not in repaired
            if candidate.get('reused_prediction') and not representative:
                if (not originally_ambiguous or
                        any(c['candidate_id'] == candidate['candidate_id'] and c['quality'].get('rna_supported')
                            for c in owners[candidate['source_gene_id']]['candidates'])):
                    continue
            record['representative'] = representative
            if representative:
                repaired[gene_id] = candidate
                selected[gene_id] = dict(species=name, gene_id=gene_id, candidate_id=candidate['candidate_id'],
                                         source_transcript_id=candidate['source_transcript_id'],
                                         status='repaired_model', reason='automatic_model_repair')
            transcript_repairs_module.register(transcript_repairs, candidate)
            audit.append(record)


def _merge_competitors(native, other_edits, splits, originals, transcripts, extra_paths=(), *, include_extra=False):
    paths, owners = [], Counter()
    for row in chain(other_edits, (c['review'] for c in native.values() if not c.get('verification_only')
                                   and (include_extra or not c.get('sequence_only')))):
        owners.update(item['gene_id'] for item in row['owner_overlap'])
        paths.append({**repair_coordinates(row), 'gene_id': row['candidate_id']})
    for item in transcripts:
        owner = item['models'][0]['source_gene_id']
        owners[owner] += 1
        paths.append({**item['checked'], 'gene_id': owner})
    for item in splits:
        owner = item['owner']
        owners[owner] += 1
        paths.extend({**path, 'gene_id': owner} for path in item['paths'])
        paths.append({**item['source_span'], 'gene_id': owner, 'cds': originals[owner]['blocks']})
    return owners, rescue.OwnershipIndex(chain(paths, extra_paths))


def _hold_contested_slides(native, other_edits, splits, originals, transcripts, selected):
    """Check both footprints before search. A conflict discards only the verifier."""
    pairs = [(c, native[c['slide_shape']]) for c in native.values() if 'slide_shape' in c]
    if not pairs:
        return
    extra = ({**alt['checked'], 'gene_id': c['review']['candidate_id']} for c, alt in pairs)
    owners, index = _merge_competitors(native, other_edits, splits, originals, transcripts, extra)
    for proposal, alternative in pairs:
        identifier = proposal['review']['candidate_id']
        if (identifier in selected or alternative['review']['candidate_id'] in selected
                or any(owners[g] > 1 for g in proposal['windows'])
                or any(index.overlapping(c['checked'], owner=identifier) for c in (proposal, alternative))):
            del native[proposal.pop('slide_shape')]


def _uncontested_bridges(bridges, native, other_edits, splits, originals, transcripts):
    """Resolve conventional edits first. Even a pending split or transcript has priority."""
    if not bridges:
        return
    other_edits = list(other_edits)
    indexes = {}
    for row, checked in bridges:
        sequence = row.get('basis') == refinement_native_splits.SEQUENCE_MERGE_POLICY['route']
        if sequence not in indexes:
            indexes[sequence] = _merge_competitors(native, other_edits, splits, originals, transcripts,
                                                    include_extra=sequence)
        owners, index = indexes[sequence]
        # The original, longer proposal reserves both footprints. An edit
        # touching only its insertion must still compete with the native join.
        proposal = row['fallback'].get('donor_shift', {}).get('proposal')
        span = repair_coordinates(proposal) if proposal else checked
        if sequence:
            span = {**span, 'cds': [[span['start'], span['end']]]}
        if (any(owners[item['gene_id']] > 1 for item in row['owner_overlap'])
                or index.overlapping(span, owner=(proposal or row)['candidate_id'])):
            row['fallback']['reason'] = 'competing_model_edit'
        else:
            yield row, checked


def _unsupported_partition_variant(native, rival, record):
    """A failed nomination can describe the same split without supporting it."""
    if (native.get('projection_paths') or not rival.get('projection_paths')
            or record.get('reason') != 'insufficient_collinear_donor_species'
            or record.get('support') != [] or record.get('fusion_annotation_support') != []
            or record.get('off_locus_fusion_donors') or record.get('accession_rna_support')
            or record.get('support_exclusions', {}).get('unconfirmed_extended_pair')
            or record.get('fallback', {}).get('anchor_species')
            or record.get('fallback', {}).get('complementary_species')
            or native['owner'] != rival['owner'] or native['bridge'] != rival['bridge']):
        return False
    parts = list(zip(native['paths'], rival['paths'], strict=True))
    return (all(a[k] == b[k] for a, b in parts for k in ('seqid', 'strand', 'start', 'end'))
            and any(coding_shape(a) == coding_shape(b) for a, b in parts))


def _split_span(proposal):
    span = proposal['source_span']
    regions = (span, *proposal['paths'])
    start = min(path['start'] for path in regions)
    end = max(path['end'] for path in regions)
    return {**span, 'start': start, 'end': end, 'cds': [[start, end]]}


def _hold_competing_fallbacks(proposals, decisions, transcript_edits=()):
    """A weaker split cannot displace or put an existing choice into conflict."""
    fallback = [key for key, record in decisions.items()
                if record['reason'] == 'supported_split' and 'fallback' in record]
    if not fallback:
        return
    by_owner = defaultdict(set)
    for key, proposal in proposals.items():
        by_owner[proposal['owner']].add(key)
    paths = rescue.OwnershipIndex({**path, 'gene_id': proposal['owner']}
                                  for proposal in proposals.values() for path in proposal['paths'])
    # Transcript repairs are finalized later. A new fallback must not retire
    # a source or occupy its proposed coding bases before that decision.
    edits = [{**item['checked'], 'gene_id': item['models'][0]['source_gene_id']} for item in transcript_edits]
    edit_owners = {edit['gene_id'] for edit in edits}
    edits = rescue.OwnershipIndex(edits)
    for key in fallback:
        proposal = proposals[key]
        owner = proposal['owner']
        rivals = by_owner[owner] - {key}
        fixed = decisions[key].get('basis') == refinement_protein_boundaries.FIXED_DONOR
        footprint = [_split_span(proposal)] if fixed else proposal['paths']
        if len(rivals) == 1 and not fixed:
            rival, = rivals
            if _unsupported_partition_variant(proposal, proposals[rival], decisions.get(rival, {})):
                decisions[key]['fallback']['unsupported_same_partition_projection'] = [
                    path['cds_sha256'] for path in proposals[rival]['projection_paths']]
                rivals.clear()
        if rivals:
            decisions[key]['reason'] = 'competing_splits'
        elif any(paths.overlapping(path, owner=owner) for path in footprint):
            decisions[key]['reason'] = 'overlapping_splits'
        elif owner in edit_owners or any(edits.overlapping(path) for path in footprint):
            decisions[key]['reason'] = 'competing_model_edit'


def assess_protein_alternatives(evidence, species, code, params, genome, originals, splits, native, automatic,
                                options, records, decisions):
    """Batch both architectures, including validated candidates held by the panel."""
    alternatives = {}
    merges = {coding_shape(row): (row, None) for row in options}
    merges.update({shape: (c['review'], c['checked']) for shape, c in native.items()
                   if len(c['review']['owner_overlap']) >= 2})
    merges.update({coding_shape(row): (row, checked) for row, checked in automatic if not row.get('kind')})
    for shape, (review, checked) in merges.items():
        owners = [h['gene_id'] for h in review['owner_overlap']]
        if shape not in records:
            records[shape] = dict(species=species, source_gene_ids=owners, candidate_id=review['candidate_id'],
                                  cds_sha256=review['cds_sha256'], reason='merge_not_applied')
            decisions.append(records[shape])
        record = records[shape]
        if not all(g in originals for g in owners):
            record['protein_evidence'] = {'reason': 'ineligible_or_protected_source'}
            continue
        if checked is None:
            checked = rescue.validate_model({**repair_coordinates(review), 'frameshift': False,
                                              'coverage': 1., 'identity': 1.}, genome, code, params)
        if (checked['problems'] or coding_shape(checked) != shape
                or hashlib.sha256(checked['sequence'].encode()).hexdigest() != record['cds_sha256']):
            record['protein_evidence'] = {'reason': 'invalid_or_changed_merge_cds'}
            continue
        fusion = protein_policy.swiss.protein(checked['sequence'], code)
        alternatives[shape] = fusion, [originals[g].get('protein') for g in record['source_gene_ids']]
    results = refinement_native_splits.assess_proposals(evidence, splits, merges=alternatives, native=native)
    for shape in merges.keys() & results.keys():
        records[shape]['protein_evidence'] = results[shape]
        if native.get(shape, {}).get('sequence_only'):
            native[shape]['decision'] = records[shape]
    return {key: results[key] for key in splits}


def prepare_reviewed_models(request, name, db, selected, *, donor_search=None, rna_counts=None, fission_decisions=None,
                            merge_decisions=None, transcript_repairs=None, short_audit=None, protein_evidence=None):
    """Recheck merge and repair paths against the frozen target inputs."""
    native = request.get('oriongeno', {}).get('predictions', {}).get(name)
    if donor_search is None or name not in donor_search.panel['donors']:
        return _prepare_reviewed_models(request, name, db, selected, rna_counts=rna_counts,
                                        fission_decisions=fission_decisions, merge_decisions=merge_decisions,
                                        transcript_repairs=transcript_repairs, short_audit=short_audit, protein_evidence=protein_evidence)
    if not native:
        return _prepare_reviewed_models(request, name, db, selected, donor_search=donor_search,
                                        rna_counts=rna_counts, fission_decisions=fission_decisions,
                                        merge_decisions=merge_decisions, transcript_repairs=transcript_repairs, short_audit=short_audit, protein_evidence=protein_evidence)
    source = request['sources'][name]
    with open_text(Path(source['gff'])) as handle:
        ownership = rescue.OwnershipIndex(rescue.original_ownership(handle, rescue.attributes))
    with indexed_genome(source['genome']) as genome:
        paths = annevo_gene_models.read_paths(native['gff'], genome, engine='oriongeno')
        extensions, single_paths = defaultdict(list), {}
        native_paths, fission_groups = refinement_native_splits.native_paths_by_ownership(
            paths, ownership, include_merges=True, extensions=extensions, single_paths=single_paths)
        return _prepare_reviewed_models(request, name, db, selected, donor_search=donor_search,
                                        genome=genome, ownership=ownership, native_paths=native_paths,
                                        fission_groups=fission_groups, extensions=extensions, rna_counts=rna_counts,
                                        fission_decisions=fission_decisions, merge_decisions=merge_decisions, single_paths=single_paths,
                                        transcript_repairs=transcript_repairs, short_audit=short_audit, protein_evidence=protein_evidence)


def _prepare_reviewed_models(request, name, db, selected, *, donor_search=None,
                             genome=None, ownership=None, native_paths=None, fission_groups=None,
                             extensions=None, rna_counts=None, fission_decisions=None, merge_decisions=None,
                             single_paths=None, transcript_repairs=None, short_audit=None, protein_evidence=None):
    if protein_evidence is None:
        protein_evidence = getattr(donor_search, 'protein_evidence', None)
    if transcript_repairs is None:
        transcript_repairs = {}
    single_paths = single_paths or {}
    transcript_loci, phase_models, phase_options = {}, {}, {}
    merges = request.get('split_model_merges', {}).get(name, [])
    repairs = request.get('model_repairs', {}).get(name, [])
    source = request['sources'][name]
    parameters = parameters_for(request, name)
    targets = {row['gene_id'] for review in chain(merges, repairs) for row in review['owner_overlap']}
    nominations = defaultdict(list)
    for row in request.get('automatic_model_repairs', {}).get(name, []):
        nominations[row['owner_overlap'][0]['gene_id']].append(row)
    split_options = request.get('automatic_split_merges', {}).get(name, [])
    published_native = request.get('native_split_publications', {}).get(name, [])
    split_targets = {row['gene_id'] for review in chain(split_options, published_native) for row in review['owner_overlap']}
    if native_paths:
        split_targets.update(owner['gene_id'] for path in native_paths for owner in ownership.overlapping(path))
    projected_paths = defaultdict(list)
    for row in request.get('projected_fissions', {}).get(name, ()):
        projected_paths[row['source_gene_id']].append(row)
    split_targets.update(projected_paths)
    split_targets.update(fission_groups or {})
    split_targets.update(extensions or {})
    owners, auto_originals, auto_options, split_originals = {}, {}, {}, {}
    same_species_loci = request.get('split_merge_same_species_loci', {}).get(name, {})
    reference_ids = set(same_species_loci.values())
    donor_proteins = request.get('split_merge_donor_proteins', {})
    reference_models = {}
    seen_automatic, duplicate_automatic = set(), set()
    for gene in iter_loci(db, name):
        originals = [c for c in gene['candidates'] if c['origin'] == 'original']
        ids = {row['source_gene_id'] for row in originals}
        duplicate_automatic.update(ids & seen_automatic)
        seen_automatic.update(ids)
        if ids & targets:
            if len(ids) != 1 or gene.get('ambiguous_coordinates') or ids & owners.keys():
                raise ValueError('Ambiguous catalog ownership for reviewed model: ' + gene['gene_id'])
            owners[next(iter(ids))] = gene
            continue
        if parameters['mode'] != 'conservative' or gene.get('ambiguous_coordinates') or len(ids) != 1:
            continue
        owner = next(iter(ids))
        if owner in nominations or (len(originals) > 1 and owner in single_paths):
            transcript_loci[owner] = transcript_repairs_module.TranscriptPaths(originals)
            owners[owner] = gene
        if len(originals) != 1:
            for model in originals:
                if transcript_repairs_module.protected(model):
                    continue
                phase = source_phase_repair(model, name)
                if phase:
                    key = (owner, model['source_transcript_id'])
                    phase_models[key], phase_options[key] = (model, None), [phase]
                    owners[owner] = gene
            continue
        original = originals[0]
        owner = original['source_gene_id']
        if any(original['quality'].get(flag) for flag in (
                'annotated_exception', 'structure_problem', 'internal_stop', 'ambiguous',
                'invalid_base', 'translation_uncertain', 'phase_unresolved', 'sequence_mismatch')):
            continue
        chosen_id = selected[gene['gene_id']]['candidate_id']
        if (owner in reference_ids and original['quality']['valid_orf']
                and not any(_generated_annotation_source(label)
                            for label in original.get('source_annotation_sources', ()))):
            reference_models[owner] = original
        if (owner in split_targets and chosen_id == original['candidate_id']
                and original['quality']['usable']):
            split_originals[owner] = original
            owners[owner] = gene
        phase = source_phase_repair(original, name)
        options = [phase] if phase else nominations.get(owner, []) if original['quality']['usable'] else []
        if options:
            if owner in auto_originals:
                auto_options.pop(owner, None)
                continue
            chosen = next(c for c in gene['candidates'] if c['candidate_id'] == chosen_id)
            auto_originals[owner], auto_options[owner], owners[owner] = (original, chosen), options, gene
    manual_owners = {owner: owners[owner] for owner in targets if owner in owners}
    if targets != manual_owners.keys() or len({gene['gene_id'] for gene in manual_owners.values()}) != len(targets):
        raise ValueError('Approved model owners do not match distinct catalog loci: ' + name)
    for owner in duplicate_automatic:
        auto_options.pop(owner, None)
        split_originals.pop(owner, None)
        transcript_loci.pop(owner, None)
    same_species_references = {query: reference_models[locus] for query, locus in same_species_loci.items()
                               if locus in reference_models and locus not in duplicate_automatic
                               and reference_models[locus]['protein'] == donor_proteins.get(name, {}).get(query)}
    phase_options = {k: v for k,v in phase_options.items() if k[0] not in duplicate_automatic}
    independent = independent_source_phases(source['gff'], auto_options | phase_options, auto_originals | phase_models)
    auto_options = {owner: rows for owner, rows in auto_options.items()
                    if rows[0]['kind'] != 'phase_only' or owner in independent}
    if fission_decisions is None:
        fission_decisions = []
    if merge_decisions is None:
        merge_decisions = []
    merge_records = {}
    for review in split_options:
        record = {'species': name, 'candidate_id': review['candidate_id'],
                  'source_gene_ids': [hit['gene_id'] for hit in review['owner_overlap']],
                  'cds_sha256': review['cds_sha256'], 'reason': 'ineligible_or_protected_source'}
        merge_records[coding_shape(review)] = record
        merge_decisions.append(record)
    for owner in sorted(projected_paths):
        if owner in split_originals and donor_search is not None:
            continue
        fission_decisions.append({'species': name, 'source_gene_id': owner, 'basis': 'miniprot_projection',
                                  'reason': ('ineligible_or_protected_source' if owner not in split_originals
                                             else 'insufficient_collinear_donor_species')})
    if not (targets or auto_options or split_originals or transcript_loci or phase_options):
        return [], {}, [], [], []
    if ownership is None:
        with open_text(Path(source['gff'])) as handle:
            ownership = rescue.OwnershipIndex(rescue.original_ownership(handle, rescue.attributes))
    code = source['genetic_code']
    new_genes, repaired, merge_audit, repair_audit, fission_audit, footprints = [], {}, [], [], [], []
    genome_context = indexed_genome(source['genome']) if genome is None else contextlib.nullcontext(genome)
    with genome_context as genome:
        rna_check = None
        if donor_search is not None and (request.get('rna_bams', {}).get(name)
                                         or any(key[0] == name for key in (rna_counts or {}))):
            def rna_check(candidates, originals):
                return terminal_rna_conflicts(candidates, originals, request, name, donor_search, genome, rna_counts)
        automatic = automatic_model_choices(auto_options, auto_originals, ownership, genome, code, parameters,
                                            rna_check=rna_check)
        native = request.get('oriongeno', {}).get('predictions', {}).get(name, {})
        automatic.extend(automatic_split_choices(
            split_options, split_originals, ownership, genome, code, parameters, name,
            prediction_gff=native.get('gff'), donor_proteins=donor_proteins,
            same_species_references=same_species_references, native_paths=native_paths))
        existing = {coding_shape(row) for row, _ in automatic if 'kind' not in row}
        if published_native:
            automatic.extend(adopt_published_native_splits(
                published_native, split_originals, ownership, genome, code, parameters, name, existing))
        native = nominate_native_models(
            extensions or {}, native_paths or [], split_originals, ownership, genome, code, parameters,
            request, name, rna_counts, automatic, merge_records,
            sequence_merges=protein_evidence is not None) if donor_search is not None else {}
        split_proposals = {}
        if donor_search is not None and (fission_groups or projected_paths):
            blocked = rescue.OwnershipIndex([{**repair_coordinates(row), 'gene_id': row['candidate_id']}
                                             for row in chain(merges, repairs, (row for row, _ in automatic))])
            split_proposals = refinement_native_splits.nominate_fissions(
                fission_groups or {}, split_originals, genome, code, parameters, blocked)
            if protein_evidence is not None:
                for proposal in split_proposals.values():
                    proposal['target_locus'] = owners[proposal['owner']]['gene_id']
            busco = getattr(donor_search, 'split_busco', None)
            if busco is not None:
                for proposal in split_proposals.values():
                    owner = proposal['owner']
                    if refinement_protein_boundaries.native_pair(proposal):
                        assessment = busco.assess(name, owners[owner]['gene_id'], split_originals[owner]['cds'], proposal)
                        if assessment:
                            proposal['split_busco'] = assessment
            projected = refinement_native_splits.projected_fissions(
                projected_paths, split_originals, ownership, genome, code, parameters, blocked, name,
                donor_search.panel['donors'][name], fission_decisions)
            for key, proposal in projected.items():
                split_proposals.setdefault(key, proposal)
        if protein_evidence is not None:
            merge_sources = dict(split_originals)
            for review in merges:
                for overlap in review['owner_overlap']:
                    owner = overlap['gene_id']
                    gene = owners[owner]
                    for model in gene['candidates']:
                        if (model['candidate_id'] == selected[gene['gene_id']]['candidate_id']
                                and model['quality']['usable']):
                            merge_sources[owner] = model
            architectures = assess_protein_alternatives(
                protein_evidence, name, code, parameters, genome, merge_sources, split_proposals, native, automatic,
                chain(split_options, published_native, merges), merge_records, merge_decisions)
        projected_transcripts, native_transcripts = {}, {}
        accession_entries = request.get('accession_rna', {}).get(name, ())
        rna_available = bool(accession_entries or request.get('rna_bams', {}).get(name)
                             or any(key[0] == name for key in (rna_counts or {})))
        for owner, paths in transcript_loci.items():
            projected = transcript_repairs_module.nominate_projected(
                nominations.get(owner, ()), paths, ownership, genome, code, parameters, name)
            if owner in single_paths and len(owners[owner]['candidates']) > 1:
                native_transcripts.update(transcript_repairs_module.nominate_native(
                    paths, single_paths[owner], owner, genome, code, parameters, name, rna_available, projected))
            projected_transcripts.update(projected)
        _hold_contested_slides(native, chain(merges, repairs, (row for row, _ in automatic)),
                               split_proposals.values(), split_originals,
                               chain(projected_transcripts.values(), native_transcripts.values()), selected)
        batch = None
        if (native and split_proposals) or native_transcripts:
            proteins = list(refinement_native_splits.merge_query_proteins(native))
            proteins.extend(refinement_native_splits.merge_query_proteins(native_transcripts))
            for proposal in split_proposals.values():
                proteins.extend((proposal['source_protein'], *proposal['proteins']))
            batch = donor_search.search(proteins)
        if native_transcripts:
            hits = donor_search.support(name, native_transcripts, parameters, batch=batch)
            for shape, support in hits.items():
                item = native_transcripts[shape]
                item['review']['support'] = support
                projected_transcripts[shape] = item
        native_choices = native_model_choices(
            native, parameters, request, name, donor_search, genome, rna_counts, batch=batch)
        bridges = [choice for choice in native_choices if 'fallback' in choice[0]]
        native_choices = [choice for choice in native_choices if 'fallback' not in choice[0]]
        automatic.extend(native_choices)
        accession_entries = request.get('accession_rna', {}).get(name, ())
        anchored = {}
        preferred = distinguish_projected_joins(automatic, native, split_options, donor_search, name, parameters)
        accession_choices = []
        if accession_entries and donor_search is not None:
            eligible_originals = {g: m for g, (m, chosen) in auto_originals.items()
                                  if m['candidate_id'] == chosen['candidate_id'] and g not in duplicate_automatic}
            eligible_originals.update(split_originals)
            # Accession transcripts may distinguish qualifying projections.
            # They cannot restore a vetoed join or substitute for paired donors.
            eligible_joins = {coding_shape(row) for row, _ in automatic if 'kind' not in row}
            candidates = accession_repair_candidates(
                chain((row for row in split_options if coding_shape(row) in eligible_joins),
                      chain.from_iterable(auto_options.values())), eligible_originals, ownership,
                genome, code, parameters, name)
            queries = {k: v[0] for k, v in candidates.items()}
            queries.update({k: {'owners': [v['owner']], 'old': (v['source_protein'],), 'new': v['proteins']}
                            for k, v in split_proposals.items() if not v.get('projection_paths')})
            queries.update({('transcript', v['review']['candidate_id']): {
                'owners': [v['models'][0]['source_gene_id']], 'old': (v['models'][0]['protein'],),
                'new': (v['protein'],), 'allow_alternative': True} for v in projected_transcripts.values()})
            anchored = refinement_accession_rna.anchored_support(
                accession_entries, queries, donor_search.panel, name)
            accession_choices = accession_model_choices(candidates, anchored, eligible_originals, request,
                                                       name, donor_search, genome, rna_counts)
            # An RNA match ranks competing CDS only within the same source loci.
            # Distinct paths encoding the same protein remain ambiguous.
            for row, _ in accession_choices:
                members = frozenset(h['gene_id'] for h in row['owner_overlap'])
                preferred.setdefault(members, set()).add(coding_shape(row))
            by_shape = {coding_shape(row): (row, checked) for row, checked in automatic}
            for row, checked in accession_choices:
                shape = coding_shape(row)
                if shape in by_shape:
                    previous = by_shape[shape][0]
                    row = {**previous, 'accession_rna_support': row['accession_rna_support']}
                by_shape[shape] = row, checked
            automatic = list(by_shape.values())
        minimum_intron = parameters.get('min_intron', DEFAULT_MIN_INTRON)
        def eligible_path(row):
            parents = (model for hit in row['owner_overlap'] for model in owners[hit['gene_id']]['candidates']
                       if model['origin'] == 'original')
            return not introduces_short_intron(row, parents, minimum_intron)

        def length_allowed(row, checked):
            kind = 'model_repair' if row.get('kind') else 'split_model_merge'
            allowed = short_cds.allows(parameters, name, kind, {**checked, 'candidate_id': row['candidate_id']},
                                       short_audit, support=row.get('support'))
            if not allowed and coding_shape(row) in merge_records:
                merge_records[coding_shape(row)]['reason'] = short_cds.PROBLEM
            return allowed

        automatic = [(row, checked) for row, checked in automatic if eligible_path(row) and length_allowed(row, checked)]
        other_edits = chain(merges, repairs, (row for row, _ in automatic))
        for choice in _uncontested_bridges(bridges, native, other_edits, split_proposals.values(),
                                            split_originals, projected_transcripts.values()):
            if eligible_path(choice[0]) and length_allowed(*choice):
                automatic.append(choice)
                native_choices.append(choice)
        owner_groups = {row['candidate_id']: frozenset(h['gene_id'] for h in row['owner_overlap'])
                        for row, _ in automatic} if preferred else {}
        automatic_paths = rescue.OwnershipIndex([{**repair_coordinates(row), 'gene_id': row['candidate_id']}
                                                 for row, _ in automatic])
        manual_paths = rescue.OwnershipIndex([{**repair_coordinates(row), 'gene_id': row['candidate_id']}
                                              for row in chain(merges, repairs)])
        for review, checked in chain(((row, None) for row in chain(merges, repairs)), automatic):
            identifier = review['candidate_id']
            kind = review.get('kind')
            blocks = review['cds']
            coordinates = repair_coordinates(review)
            manual = checked is None
            if not manual:
                conflicts = automatic_paths.overlapping(coordinates, owner=identifier)
                group = owner_groups.get(identifier)
                if group in preferred:
                    if preferred[group] != {coding_shape(review)}:
                        continue
                    conflicts = [hit for hit in conflicts if owner_groups[hit['gene_id']] != group]
                if conflicts or manual_paths.overlapping(coordinates):
                    continue
                geometry, support = review['owner_overlap'], review['support']
            else:
                if kind:
                    geometry, exact = rescue.model_repair_geometry(coordinates, ownership)
                    if kind != ('phase_only' if exact else 'coding_path'):
                        raise ValueError('Approved model repair type changed: ' + identifier)
                else:
                    geometry = rescue.split_model_geometry(coordinates, ownership)
                if not geometry or geometry != review['owner_overlap']:
                    raise ValueError('Approved model ownership changed: ' + identifier)
                support = [row for row in review['support']
                           if homology_supported(row['coverage'], row['identity'], parameters)]
                if not support or (kind and len({r['donor'] for r in support} - {name}) < (
                        1 if kind == 'phase_only' else max(2, parameters['min_support']))):
                    raise ValueError('Approved model lacks required independent homology: ' + identifier)
                checked = rescue.validate_model({**coordinates, 'coverage': support[0]['coverage'],
                                                 'identity': support[0]['identity'], 'frameshift': False},
                                                genome, code, parameters)
            sequence = checked['sequence']
            donors = sorted({row['donor'] for row in support})
            if (checked['problems'] or checked['cds'] != blocks
                    or hashlib.sha256(sequence.encode()).hexdigest() != review['cds_sha256']):
                raise ValueError('Approved model no longer has a complete validated CDS: ' + identifier)
            if manual and not length_allowed(review, checked):
                continue

            source_id, gene_id, gene_token, transcript = identifier, identifier, identifier, identifier + '.t1'
            audit = {**review, 'species': name}
            if kind:
                source_id = geometry[0]['gene_id']
                gene = owners[source_id]
                gene_id = gene['gene_id']
                gene_token = gene.get('gene_token', gene_id)
                originals = [c for c in gene['candidates'] if c['origin'] == 'original']
                if any(c['quality'].get('annotated_exception') for c in originals):
                    raise ValueError('Approved model repair targets a protected annotation: ' + identifier)
                if kind == 'phase_only':
                    matches = [c for c in originals if
                               [b[:2] for b in c['blocks']] == [b[:2] for b in blocks]
                               and c['quality'].get('phase_conflict') and c['cds'] == sequence
                               and any(row['cds'].upper() == sequence for row in c.get('source_cds', []))]
                    if len(matches) != 1:
                        raise ValueError('Phase-only repair requires one conflicting source model with identical CDS: ' + identifier)
                    transcript = matches[0]['source_transcript_id']
                audit['previous_candidate_id'] = selected[gene_id]['candidate_id']
            elif identifier in selected:
                raise ValueError('Approved split model ID collides with an existing catalog locus: ' + identifier)
            automatic_adoption = review.get('adoption') == 'automatic'
            origin = ('automatic_model_repair' if automatic_adoption else 'reviewed_model_repair') if kind else 'split_model_merge'
            candidate = {'candidate_id': identifier, 'gene_id': gene_id, 'species': name,
                         'source_gene_id': source_id, 'source_transcript_id': transcript, 'gene_token': gene_token,
                         'seqid': review['seqid'], 'strand': review['strand'], 'blocks': blocks,
                         'cds': sequence, 'origin': origin, 'support': {'donors': donors}}
            if review.get('projection_source'):
                candidate['projection_source'] = review['projection_source']
            if review.get('oriongeno_transcripts'):
                candidate['support']['oriongeno'] = [
                    {'native_transcript_id': label} for label in review['oriongeno_transcripts']]
            candidate['quality'] = validate_candidate(candidate, code)
            if not candidate['quality']['valid_orf'] or not candidate['protein']:
                if review.get('adoption') == 'automatic':
                    continue
                raise ValueError('Approved model cannot be admitted for translation: ' + identifier)
            audit.update(gene_id=gene_id, source_transcript_id=transcript)
            if kind:
                candidate['repair_kind'] = kind
                candidate['derived_from_transcripts'] = sorted({
                    c['source_transcript_id'] for c in originals if len(originals) == 1 or
                    (kind == 'phase_only' and c['source_transcript_id'] == transcript)})
                audit.update(derived_from_transcripts=candidate['derived_from_transcripts'], representative=True)
                if len(originals) == 1:
                    audit['cds_changes'] = transcript_repairs_module.changed_blocks(originals[0]['blocks'], blocks)
                repaired[gene_id] = candidate
                transcript_repairs_module.register(transcript_repairs, candidate)
                repair_audit.append(audit)
            else:
                new_genes.append({'gene_id': identifier, 'seqid': review['seqid'], 'strand': review['strand'],
                                  'candidates': [candidate]})
                audit['replaced_gene_ids'] = [owners[row['gene_id']]['gene_id'] for row in geometry]
                merge_audit.append(audit)
                shape = coding_shape(review)
                record = merge_records.get(shape)
                if native.get(shape, {}).get('verification_only'):
                    record = native[shape]['decision']
                    record.update(adopted_candidate_id=identifier, adopted_cds_sha256=review['cds_sha256'])
                if record is not None:
                    record.update(reason='merge_applied', basis=review.get('basis'), gene_id=gene_id)
                    if protein_evidence is not None:
                        applied = merge_records[shape]
                        if applied is not record:
                            applied.update(reason='merge_applied', basis=review.get('basis'), gene_id=gene_id)
                        comparison = applied['protein_evidence']
                        if comparison.get('distinct_intact_hogs') or comparison.get('separate_swissprot'):
                            comparison['conflicts'].append('reviewed_merge_vs_split' if manual else 'panel_merge_vs_split')
                        audit['protein_evidence'] = comparison
            selected[gene_id] = {'species': name, 'gene_id': gene_id, 'candidate_id': identifier,
                                 'source_transcript_id': transcript,
                                 'status': 'repaired_model' if kind else 'merged_split_model',
                                 'reason': ('automatic_model_repair' if kind else 'automatic_split_model_merge')
                                 if automatic_adoption else
                                 ('reviewed_rescue_model_repair' if kind else 'reviewed_rescue_split_model')}
            if review.get('projection_source'):
                selected[gene_id]['reason'] = review['basis']
            footprints.append({**coordinates, 'gene_id': identifier})
        approved_paths = rescue.OwnershipIndex(footprints)
        if split_proposals:
            # New native repairs are selected after the shared search. Their
            # footprints still take precedence over a competing split.
            blocked = rescue.OwnershipIndex([{**repair_coordinates(row), 'gene_id': row['candidate_id']}
                                             for row, _ in chain(native_choices, accession_choices) if eligible_path(row)])
            proposals = {key: candidate for key, candidate in split_proposals.items()
                         if not refinement_native_splits.fission_overlaps(
                             candidate, split_originals[candidate['owner']], blocked)}
            for key in sorted(split_proposals.keys() - proposals.keys()):
                proposal = split_proposals[key]
                evidence = ({'projection_paths': proposal['projection_paths']} if proposal.get('projection_paths') else
                            {'oriongeno_transcripts': [p['native_transcript_id'] for p in proposal['paths']
                                                       if 'native_transcript_id' in p]})
                if protein_evidence is not None:
                    evidence['protein_evidence'] = architectures[key]
                if 'split_busco' in proposal:
                    evidence['split_busco'] = proposal['split_busco']
                fission_decisions.append({'species': name, 'source_gene_id': proposal['owner'],
                                          **evidence, 'reason': 'competing_model_edit'})
            accession_keys = {key for key in proposals.keys() & anchored.keys()
                              if not proposals[key].get('projection_paths')}
            options = {'accession_keys': accession_keys} if accession_keys else {}
            if protein_evidence is not None:
                options['architectures'] = architectures
            if ((protein_evidence is not None or getattr(donor_search, 'protein_boundary_mode', 'default') != 'default')
                    and any(refinement_protein_boundaries.native_pair(c) for c in proposals.values())):
                options['boundary_claims'] = refinement_native_splits.merge_projection_claims(
                    request, name, set(donor_search.panel['donors'][name]), parameters, retain_paths=True)
            decisions = donor_search.fission_support(name, proposals, parameters, batch=batch, **options)
            _hold_competing_fallbacks(split_proposals, decisions, projected_transcripts.values())
            entries = request.get('rna_bams', {}).get(name, [])
            rna_available = bool(entries) or any(path[0] == name for path in (rna_counts or {}))
            checked = {key for key, record in decisions.items()
                       if record['reason'] in ('supported_split', 'mixed_closest_donor_architectures',
                                                'syntenic_fusion_with_minimal_split_support')}
            weak_accession = {key for key, record in decisions.items() if key in accession_keys and
                             record['reason'] in ('insufficient_collinear_donor_species', 'split_support_on_one_sister_branch')
                             and not any(h.get('rna_witnesses', 0) >= 2 or h.get('syntenic_rna_witnesses', 0) >= 2
                                         for h in record['fusion_annotation_support'])}
            checked.update(weak_accession)
            ready = {proposals[key]['owner'] for key in checked}
            bridge_keys = {key: (proposals[key]['source_span']['seqid'], proposals[key]['source_span']['strand'],
                                 *proposals[key]['bridge']) for key in checked} if entries else {}
            bridge_witnesses = {bridge: {} for bridge in bridge_keys.values()}
            counts = native_rna_counts(request, name, [split_originals[owner] for owner in ready],
                                       donor_search, genome, rna_counts, bridge_witnesses=bridge_witnesses)
            junction_counts = {key: len(bridge_witnesses[bridge]) for key, bridge in bridge_keys.items()}
            accession_entries = request.get('accession_rna', {}).get(name)
            accession_matches = {}
            if accession_entries:
                eligible = {key for key in checked - weak_accession if not proposals[key].get('projection_paths')
                            and decisions[key]['reason'] != 'supported_split'
                            and not counts.get(rna_candidate_key(split_originals[proposals[key]['owner']], name), 0)
                            and junction_counts.get(key, 0) < 2}
                accession_matches = refinement_accession_rna.accession_support(accession_entries, proposals, eligible)
            choices = defaultdict(list)
            for key, record in decisions.items():
                proposal = proposals[key]
                owner = proposal['owner']
                original = split_originals[owner]
                witness_key = rna_candidate_key(original, name)
                record.update(species=name, source_gene_id=owner,
                              source_transcript_id=original['source_transcript_id'],
                              replaced_splice=proposal['bridge'],
                              oriongeno_transcripts=[p['native_transcript_id'] for p in proposal['paths']
                                                     if 'native_transcript_id' in p])
                if proposal.get('projection_paths'):
                    record.setdefault('basis', 'miniprot_and_collinear_donor_gene_pairs')
                    record['projection_paths'] = proposal['projection_paths']
                # Evaluate every daughter before retiring a single source locus.
                admitted = [short_cds.allows(parameters, name, 'fused_model_split', path, short_audit,
                                             support=record.get('support')) for path in proposal['paths']]
                if (record.get('basis') in (refinement_split_busco.BASIS, refinement_protein_boundaries.SHORT_PAIR,
                                            refinement_protein_boundaries.FIXED_DONOR)
                        and record['reason'] == 'supported_split'):
                    # The two native paths already have one owner each. Also
                    # protect internal genes absent from the prepared BED.
                    if record['basis'] == refinement_protein_boundaries.FIXED_DONOR:
                        interval = _split_span(proposal)
                        if approved_paths.overlapping(interval):
                            record['reason'] = 'competing_model_edit'
                    else:
                        span = proposal['source_span']
                        interval = {**span, 'cds': [[span['start'], span['end']]]}
                    if {g['gene_id'] for g in ownership.overlapping(interval)} != {owner}:
                        record['reason'] = 'conflicting_source_ownership'
                if not all(admitted):
                    record['reason'] = short_cds.PROBLEM
                elif any(introduces_short_intron(path, [original], minimum_intron) for path in proposal['paths']):
                    record['reason'] = 'short_coding_intron'
                elif key in checked:
                    count = counts.get(witness_key, 0)
                    local = junction_counts.get(key, 0)
                    record['rna_witnesses'] = count
                    if local:
                        record['fusion_junction_rna_witnesses'] = local
                    record['target_rna_status'] = ('replicated_full_cds' if count >= 2 else 'one_full_cds_witness'
                                                   if count == 1 else 'replicated_fusion_junction'
                                                   if local >= 2 else 'one_fusion_junction_witness'
                                                   if local == 1 else 'no_full_cds_witness'
                                                   if rna_available else 'unavailable')
                    if count:
                        record['reason'] = ('target_fusion_supported_by_rna' if count >= 2
                                            else 'possible_target_fusion_one_rna_witness')
                    elif local >= 2:
                        record['reason'] = 'possible_target_fusion_replicated_junction'
                    elif key in accession_matches or key in weak_accession:
                        record['accession_rna_support'] = anchored.get(key) or accession_matches[key]
                        choices[owner].append(key)
                    elif record['reason'] == 'supported_split':
                        choices[owner].append(key)
            unique = {owner: keys[0] for owner, keys in choices.items() if len(keys) == 1}
            for keys in choices.values():
                if len(keys) > 1:
                    for key in keys:
                        decisions[key]['reason'] = 'competing_splits'
            fission_paths = rescue.OwnershipIndex([{**path, 'gene_id': owner}
                                                 for owner, key in unique.items()
                                                 for path in proposals[key]['paths']])
            for owner, key in unique.items():
                proposal, decision = proposals[key], decisions[key]
                if any(fission_paths.overlapping(path, owner=owner) for path in proposal['paths']):
                    decision['reason'] = 'overlapping_splits'
                    continue
                decision['reason'] = 'split_applied'
                loci, audit = adopt_fused_model_split(
                    name, proposal, decision['support'], owners[owner]['gene_id'], code, selected)
                if decision.get('basis') in (refinement_protein_boundaries.ANCHORED, refinement_protein_boundaries.BOUNDARY,
                                              protein_policy.SPLIT_BASIS, refinement_split_busco.BASIS,
                                              refinement_protein_boundaries.SHORT_PAIR,
                                              refinement_protein_boundaries.FIXED_DONOR):
                    for locus in loci:
                        selected[locus['gene_id']]['reason'] = decision['basis']
                new_genes.extend(loci)
                fission_audit.append({**decision, **audit})
            if fission_decisions is not None:
                fission_decisions.extend(decisions.values())
        # Keep gene-level architecture decisions ahead of transcript additions.
        retired = {g for m in merge_audit for g in m['replaced_gene_ids']}
        retired.update(m['replaced_gene_id'] for m in fission_audit)
        source_loci = {c['candidate_id']: g for g,c in repaired.items()}
        blocked = rescue.OwnershipIndex(
            [{**p, 'gene_id': source_loci.get(p['gene_id'], p['gene_id'])} for p in footprints]
            + [{**repair_coordinates(m), 'gene_id': m['gene_id']} for f in fission_audit for m in f['models']])
        existing = {coding_shape(row) for row in repair_audit}
        remaining = {}
        for shape, proposal in projected_transcripts.items():
            if introduces_short_intron(proposal['checked'], proposal['models'], minimum_intron):
                continue
            gene = owners[proposal['models'][0]['source_gene_id']]
            if shape in existing or gene['gene_id'] in retired:
                continue
            eligible, prediction = reusable_transcript_prediction(gene, shape, selected[gene['gene_id']]['candidate_id'])
            if eligible:
                remaining[shape] = {**proposal, 'prediction': prediction}
        publish_transcript_repairs(remaining, anchored, name, code, parameters, genome, request, donor_search,
                                   rna_counts, owners, selected, repaired, repair_audit, transcript_repairs, blocked, short_audit)
        for owner, tid in sorted(phase_options.keys() & independent):
            model = phase_models[owner, tid][0]
            row = phase_options[owner, tid][0]
            gene_id = owners[owner]['gene_id']
            path = repair_coordinates(row)
            features = ownership.overlapping(path)
            if (gene_id in retired or len(features) != 1 or features[0]['gene_id'] != owner
                    or blocked.overlapping(path, owner=gene_id)):
                continue
            checks = {**parameters, 'minimum_coverage': 0., 'minimum_identity': 0., 'minimum_broad_coverage': 0.}
            checked = rescue.validate_model({**path, 'coverage': 0., 'identity': 0., 'frameshift': False},
                                            genome, code, checks)
            if checked['problems'] or checked['sequence'] != model['cds'] or checked['cds'] != row['cds']:
                continue
            identifier = name + '_ggphase_' + hashlib.sha256(repr((owner, tid, coding_shape(row))).encode()).hexdigest()[:16]
            candidate = {**model, 'candidate_id': identifier, 'origin': 'automatic_model_repair',
                         'blocks': row['cds'], 'repair_kind': 'phase_only', 'derived_from_transcripts': [tid]}
            candidate['quality'] = validate_candidate(candidate, code)
            if not candidate['quality']['valid_orf']:
                continue
            if not short_cds.allows(parameters, name, 'phase_repair', candidate, short_audit, support=row.get('support')):
                continue
            chosen = selected[gene_id]
            promote = chosen['candidate_id'] == model['candidate_id']
            transcript_repairs_module.register(transcript_repairs, candidate)
            repair_audit.append({**row, 'candidate_id': identifier, 'species': name, 'gene_id': gene_id,
                                 'source_transcript_id': tid, 'derived_from_transcripts': [tid],
                                 'owner_overlap': [{'gene_id': owner, 'cds_bases':len(model['cds']),
                                                    'overlap_bases':len(model['cds'])}],
                                 'representative': promote, 'previous_candidate_id': chosen['candidate_id'],
                                 'cds_changes': transcript_repairs_module.changed_blocks(model['blocks'], row['cds'])})
            if promote:
                repaired[gene_id] = candidate
                selected[gene_id] = {**chosen, 'candidate_id': identifier, 'status': 'repaired_model',
                                     'reason': 'automatic_model_repair'}
    for path in footprints:
        if approved_paths.overlapping(path, owner=path['gene_id']):
            raise ValueError('Approved model coding paths overlap: ' + path['gene_id'])
    return new_genes, repaired, merge_audit, repair_audit, fission_audit


def adopt_fused_model_split(name, proposal, support, original, code, selected):
    """Publish both validated replacements with new IDs and shared provenance."""
    donors = [row['species'] for row in support]
    genes, models = [], []
    for path, overlap in zip(proposal['paths'], proposal['source_in_frame_bases'], strict=True):
        key = original, coding_shape(path)
        identifier = name + '_ggsplit_' + hashlib.sha256(repr(key).encode()).hexdigest()[:16]
        if identifier in selected:
            raise ValueError('Fused model split ID collides with an existing catalog locus: ' + identifier)
        tid = identifier + '.t1'
        candidate = {
            'candidate_id': identifier, 'gene_id': identifier, 'species': name,
            'source_gene_id': identifier, 'source_transcript_id': tid, 'gene_token': identifier,
            'seqid': path['seqid'], 'strand': path['strand'], 'blocks': path['cds'],
            'cds': path['sequence'], 'origin': 'fused_model_split', 'support': {'donors': donors},
        }
        if 'native_transcript_id' in path:
            candidate['support']['oriongeno'] = [{'native_transcript_id': path['native_transcript_id']}]
        else:
            candidate['projection_source'] = 'miniprot'
        candidate['quality'] = validate_candidate(candidate, code)
        if not candidate['quality']['valid_orf'] or not candidate['protein']:
            raise ValueError('Validated fused model split cannot be translated: ' + identifier)
        genes.append({'gene_id': identifier, 'seqid': path['seqid'], 'strand': path['strand'],
                      'candidates': [candidate]})
        models.append({'gene_id': identifier, 'transcript_id': tid, 'seqid': path['seqid'],
                       'strand': path['strand'], 'cds': path['cds'],
                       'cds_sha256': hashlib.sha256(path['sequence'].encode()).hexdigest(),
                       'source_in_frame_bases': overlap, 'oriongeno_transcript': path.get('native_transcript_id'),
                       **({'projection_source': 'miniprot'} if proposal.get('projection_paths') else {})})
    for row in models:
        identifier = row['gene_id']
        selected[identifier] = {'species': name, 'gene_id': identifier, 'candidate_id': identifier,
                                'source_transcript_id': row['transcript_id'], 'status': 'split_fused_model',
                                'reason': ('miniprot_and_collinear_donor_gene_pairs' if proposal.get('projection_paths')
                                           else 'oriongeno_and_collinear_donor_gene_pairs')}
    return genes, {'species': name, 'source_gene_id': proposal['owner'], 'replaced_gene_id': original,
                   'previous_candidate_id': selected[original]['candidate_id'],
                   'replaced_splice': proposal['bridge'], 'models': models, 'support': support}


def apply_reviewed_phase_rows(graph, repairs):
    """Change only the selected transcript's CDS phase fields in derived views."""
    expected = {(c['source_transcript_id'], c['seqid'], c['strand'], a, b): phase
                for c in repairs if c['repair_kind'] == 'phase_only' for a, b, phase in c['blocks']}
    if not expected:
        return
    seen = set()
    for i, (_, fields, identifier, parents) in enumerate(graph[0]):
        if fields is None or fields[2] != 'CDS':
            continue
        keys = [(p, fields[0], fields[6], int(fields[3]) - 1, int(fields[4])) for p in parents]
        matches = expected.keys() & set(keys)
        if not matches:
            continue
        if len(matches) != 1 or len(parents) != 1 or matches & seen:
            raise ValueError('Cannot isolate reviewed phase correction to one transcript: ' + str(matches))
        seen.update(matches)
        fields = fields[:]
        fields[7] = str(expected[next(iter(matches))])
        graph[0][i] = ('\t'.join(fields) + '\n', fields, identifier, parents)
    if seen != expected.keys():
        raise ValueError('Reviewed phase correction did not match source CDS rows: '
                         + str(sorted(expected.keys() - seen)))


def _normalized_gff_text(text):
    """Match universal newlines from the former on-disk text round trip."""
    return text.replace('\r\n', '\n').replace('\r', '\n') if '\r' in text else text


def write_sequence_view(tmp, db, request, selected_by_species, retired_by_species, coding_audit):
    """Publish paired coding sequences for the complete mixed cohort."""
    output = tmp / 'sequence'
    for directory in ('species_cds', 'species_protein', 'species_transcript'):
        (output / directory).mkdir(parents=True)
    genome_admission = {(name, gene): status for name, gene, _, status, *_ in coding_audit}
    transcriptome_sources = request['transcriptome_sources']
    inputs, decisions = [], []
    for name in sorted(selected_by_species):
        rows = selected_by_species[name]
        cds_path, pep_path = (final_path(output / role / (name + '.fa')) for role in ('species_cds', 'species_protein'))
        transcript_path = final_path(output / 'species_transcript' / (name + '.fa'))
        transcript_input = ''
        if name in request['sources']:
            code = request['sources'][name]['genetic_code']
            os.link(tmp / 'species_transcript' / transcript_path.name, transcript_path)
            transcript_input = transcript_path.relative_to(output)
            os.link(tmp / 'analysis_cds' / cds_path.name, cds_path)
            os.link(tmp / 'species_protein' / pep_path.name, pep_path)
            for row in rows:
                gene = row['gene_id']
                if gene not in retired_by_species.get(name, ()):
                    decisions.append((row, 'genome_annotation', '', genome_admission[name, gene]))
            kind = 'genome_annotation'
        else:
            source = transcriptome_sources[name]
            code = source['genetic_code']
            selected = {row['gene_id']: row for row in rows}
            transcript_ids = set()
            with text_writer(cds_path) as cds, text_writer(pep_path) as protein:
                for locus in iter_loci(db, name):
                    gene = locus['gene_id']
                    row = selected[gene]
                    records = locus['candidates']
                    candidate = next(c for c in records if c['candidate_id'] == row['candidate_id'])
                    baseline = _baseline(locus, records)['source_transcript_id']
                    usable = candidate['quality']['usable']
                    if usable:
                        sequence = candidate['cds']
                        cds.write(f'>{gene}\n{sequence[:len(sequence) // 3 * 3]}\n')
                        protein.write(f'>{gene}\n{candidate["protein"]}\n')
                        transcript_ids.add(row['source_transcript_id'])
                    decisions.append((row, 'transcriptome_assembly', baseline, 'included' if usable else 'excluded'))
            if source.get('transcript'):
                transcriptome.write_selected_transcripts(source['transcript'], transcript_ids, transcript_path)
                transcript_input = transcript_path.relative_to(output)
            kind = 'transcriptome_assembly'
        inputs.append((name, kind, cds_path.relative_to(output), pep_path.relative_to(output), code, transcript_input))
    rescue.write_tsv(output / 'inputs.tsv', ('species', 'source_kind', 'cds', 'protein', 'genetic_code', 'transcript'), inputs)
    rescue.write_tsv(output / 'species_genetic_code.tsv', ('species', 'genetic_code'),
                     [(name, code) for name, _, _, _, code, _ in inputs])
    rescue.write_tsv(final_path(output / 'representative_map.tsv'), (*MAP_FIELDS, 'source_kind', 'baseline_transcript_id', 'sequence_admission'),
                     [[*(row.get(k, '') for k in MAP_FIELDS), kind, baseline, admission]
                      for row, kind, baseline, admission in decisions])
    assembly_rows = [row for row, kind, _, _ in decisions if kind == 'transcriptome_assembly']
    return {'transcriptome_species': len(transcriptome_sources), 'transcriptome_loci': len(assembly_rows),
            'transcriptome_changed_representatives': sum(row['status'] == 'conserved' for row in assembly_rows)}


def native_fission_blocks(root, request, selection, selection_sha, proof, used_receipts=None):
    """Load receipted comparisons on demand for split and merge evidence."""
    anchor_root = Path(request['rescue_output'])
    comparisons = dependencies = target_cache = None
    used = {} if used_receipts is None else used_receipts

    def load_pair(target, donor):
        nonlocal comparisons, dependencies, target_cache
        if comparisons is None:
            selected_receipt = selection / 'receipt.json'
            proof.verify({selected_receipt: selection_sha})
            selected_raw = selected_receipt.read_bytes()
            proof.check({selected_receipt: hashlib.sha256(selected_raw).hexdigest()})
            correspondence_receipt = root / 'correspondence' / 'receipt.json'
            expected = json.loads(selected_raw)['key']['dependencies']['correspondence']
            proof.verify({correspondence_receipt: expected})
            raw = correspondence_receipt.read_bytes()
            proof.check({correspondence_receipt: hashlib.sha256(raw).hexdigest()})
            used.update({selected_receipt: selection_sha, correspondence_receipt: expected})
            dependencies = json.loads(raw)['key']['dependencies']
            anchor_plan = rescue.load(anchor_root, inspect_only=True)
            comparisons = {(min(job['a'], job['b']), max(job['a'], job['b'])): job
                           for job in anchor_plan['synteny_jobs'] if job['id'] in dependencies['anchors']}
        job = comparisons.get(tuple(sorted((target, donor))))
        if job is None:
            return None
        block_receipt = anchor_root / 'synteny' / job['id'] / 'receipt.json'
        block_sha = dependencies['anchors'][job['id']]
        present, blocks = proof.read_json_member(block_receipt, block_sha, 'blocks.json')
        if not present:
            raise ValueError('Synteny comparison has no receipted blocks')
        used[block_receipt] = block_sha
        if not blocks:
            return None
        if target_cache is None or target_cache[0] != target:
            receipt = anchor_root / 'prepared' / target / 'receipt.json'
            prepared_sha = dependencies['prepared'][target]
            bed = proof.read_member(receipt, prepared_sha, 'genes.bed')
            if bed is None:
                raise ValueError('Prepared anchor target has no receipted BED: ' + target)
            mapping = proof.read_member(receipt, prepared_sha, 'genes.id_map.tsv')
            used[receipt] = prepared_sha
            target_cache = target, refinement_native_splits.read_positions(
                bed.decode().splitlines(), mapping.decode().splitlines() if mapping else ())
        raw = proof.read_member(block_receipt, block_sha, 'target.query.lifted.anchors')
        blocks = refinement_native_splits.scored_anchor_blocks(blocks, raw, swap=job['a'] != target)
        return blocks, target_cache[1]

    return load_pair


def effective_policy_key(request, mode, evidence, split_busco=None):
    key = refinement_protein_boundaries.mode_key(mode)
    audit = {'final_audit': digest(Path(refinement_final_audit.__file__))} if request.get('rrna') or request.get('final_audit') else {}
    if evidence is None:
        if split_busco is not None:
            raise ValueError('--split-busco requires --protein-evidence')
        return {**key, **audit}
    if key:
        raise ValueError('Choose one protein evidence policy')
    evidence.check()
    if request.get('rescue_output'):
        path = Path(request['rescue_output']) / 'plan.json'
        raw = path.read_bytes()
        rescue.require_same_key(request['files'][str(path)], hashlib.sha256(raw).hexdigest())
        upstream = json.loads(raw)['request']
        if prior := upstream.get('protein_decision'):
            rescue.require_same_key(prior['policy']['databases'], evidence.contract['databases'])
        cache = upstream.get('admission_cache') or {}
        contract = cache.get('contract', {})
        if contract.get('scope') == 'protein_evidence':
            rescue.require_same_key(contract['policy']['databases'], evidence.contract['databases'])
    key['protein_evidence'] = evidence.contract
    if request.get('native_split_panel'):
        key['short_pair_policy'] = refinement_protein_boundaries.SHORT_PAIR_POLICY
        key['fixed_donor_split_policy'] = refinement_protein_boundaries.FIXED_DONOR_POLICY
        key['sequence_merge_policy'] = refinement_native_splits.SEQUENCE_MERGE_POLICY
    if split_busco is not None:
        split_busco.check()
        targets = request['sources'].keys() & set(request.get('target_species', request['sources']))
        if split_busco.backgrounds.keys() - targets:
            raise ValueError('Split BUSCO species must be genomic refinement targets')
        key['split_busco'] = split_busco.contract
    return {**key, **audit}


def _write_gff(path, text):
    """Bound the extra UTF-8 and compression buffers for genome-size GFFs."""
    chunk = 1024 * 1024
    with text_writer(path) as stream:
        for start in range(0, len(text), chunk):
            stream.write(text[start:start + chunk])


def _write_representatives(paths, augmented, transcripts):
    _write_gff(paths['gff'], augmented)
    with text_writer(paths['transcript']) as stream:
        for tid, sequence in sorted(transcripts.items()):
            stream.write('>' + quote(tid, safe='._-:') + ' utr_policy=projected_longest_per_side\n' + sequence + '\n')


def finalize(root, value, *, cpus=1, protein_boundary_mode='default', protein_evidence=None, split_busco=None):
    protein_evidence = protein_policy.from_plan(value['request'].get('protein_decision'), root, cpus, protein_evidence)
    pilot_key = effective_policy_key(value['request'], protein_boundary_mode, protein_evidence, split_busco)
    if split_busco is not None:
        split_busco.check(output=root)
    final = select(root, value, predictions=True, cpus=cpus)
    db = catalog_index(root, value, predictions=True, cpus=cpus)
    dependencies = {'selection': digest(final / 'receipt.json'),
                    'catalog': catalog_hashes(root, value),
                    'index': {db.parent.name: digest(db.parent / 'receipt.json')}}
    request = value['request']
    panel = request.get('native_split_panel')
    flanking_blocks = None

    def build(tmp):
        # Model review precedes all publication. Join every writer before
        # hashing, before a new species, and before stage cleanup on error.
        if cpus < 2 or not request.get('sources'):
            return publish(tmp, None)
        with ThreadPoolExecutor(max_workers=min(cpus - 1, 2)) as writers:
            return publish(tmp, writers)

    def publish(tmp, writers):
        targets = set(target_species(value))
        selections = [row for row in json.loads((final / 'selection.json').read_text())['selections']
                      if row['species'] in targets]
        selected_by_species = defaultdict(list)
        for selected_row in selections:
            selected_by_species[selected_row['species']].append(selected_row)
        ambiguous_predictions = {(s['species'], s['gene_id']): s['reason'] for s in selections
                                 if s['status'] == 'ambiguous_correspondence'}
        new_genes_by_species, repaired_by_species, retired_by_species = {}, {}, {}
        merges, repairs, fissions, fission_decisions, merge_decisions = [], [], [], [], []
        short_audit = []
        rna_counts = rna_witness_counts(read_table(request['rna'])) if request.get('rna') else {}
        with tempfile.TemporaryDirectory(prefix='native-split-', dir=tmp) as scratch:
            donor_search = (refinement_native_splits.DonorSearch(
                panel, db, Path(scratch) / 'protein_search', cpus, rna_counts,
                flanking_blocks=flanking_blocks, protein_boundary_mode=protein_boundary_mode,
                protein_evidence=protein_evidence, split_busco=split_busco) if panel else None)
            for name in sorted(targets & request['sources'].keys()):
                if parameters_for(request, name)['mode'] != 'conservative':
                    continue
                selected = {row['gene_id']: row for row in selected_by_species[name]}
                all_repairs = {}
                new_genes, _, merge_audit, repair_audit, fission_audit = prepare_reviewed_models(
                    request, name, db, selected, donor_search=donor_search, rna_counts=rna_counts,
                    fission_decisions=fission_decisions, merge_decisions=merge_decisions, transcript_repairs=all_repairs,
                    short_audit=short_audit, protein_evidence=protein_evidence)
                selected_by_species[name] = list(selected.values())
                new_genes_by_species[name] = new_genes
                by_gene = defaultdict(list)
                for model in all_repairs.values():
                    by_gene[model['gene_id']].append(model)
                repaired_by_species[name] = by_gene
                retired_by_species[name] = {gene_id for row in merge_audit for gene_id in row['replaced_gene_ids']}
                retired_by_species[name].update(row['replaced_gene_id'] for row in fission_audit)
                merges.extend(merge_audit)
                repairs.extend(repair_audit)
                fissions.extend(fission_audit)
        for role in ('species_cds', 'species_protein', 'species_gff', 'species_genome', 'analysis_cds', 'analysis_gff', 'full_annotation', 'source_annotation', 'source_cds', 'all_candidates', 'species_transcript', 'utr_audit'):
            (tmp / role).mkdir()
        map_path = final_path(tmp / 'representative_map.tsv')
        if merges or repairs or fissions or request.get('transcriptome_sources') or 'target_species' in request:
            rescue.write_tsv(map_path, MAP_FIELDS, [[row.get(k, '') for k in MAP_FIELDS]
                             for name in sorted(targets & request['sources'].keys()) for row in selected_by_species[name]
                             if row['gene_id'] not in retired_by_species.get(name, ())])
        else:
            copy_final_file(final / 'representative_map.tsv', map_path)
        if merges:
            atomic_json(tmp / 'split_model_merges.json', merges)
        if merge_decisions:
            atomic_json(tmp / 'split_model_merge_decisions.json', merge_decisions)
        if repairs:
            atomic_json(tmp / 'model_repairs.json', repairs)
        if fissions:
            atomic_json(tmp / 'fused_model_splits.json', fissions)
        if fission_decisions:
            atomic_json(tmp / 'fused_model_split_decisions.json', fission_decisions)
        representative_map_proof = FreshDigestBatch()
        rows, changes, translation_audit, coding_audit, exclusions, gene_bounds_audit = [], [], [], [], [], []
        unpublished_candidates, utr_summaries = [], []
        for name in sorted(targets & request['sources'].keys()):
            catalog = json.loads((root / 'catalog' / name / 'catalog_metadata.json').read_text())
            catalog['loci'] = iter_loci(db, name)
            source = value['request']['sources'][name]
            selected = {r['gene_id']: r for r in selected_by_species[name]}
            genome_suffix = '.fa.gz' if Path(source['genome']).suffix.lower() == '.gz' else '.fa'
            paths = {'cds': tmp / 'species_cds' / (name + '.fa'), 'protein': tmp / 'species_protein' / (name + '.fa'),
                     'gff': tmp / 'species_gff' / (name + '.gff3'), 'genome': tmp / 'species_genome' / (name + genome_suffix),
                     'analysis_cds': tmp / 'analysis_cds' / (name + '.fa'), 'analysis_gff': tmp / 'analysis_gff' / (name + '.gff3'),
                     'transcript': tmp / 'species_transcript' / (name + '.fa')}
            paths = {key: final_path(path) for key, path in paths.items()}
            # Preserve the exact supplied CDS bytes independently of genomic reconstruction.
            cds_suffix = '.fa.gz' if Path(source['fasta']).name.lower().endswith('.gz') else '.fa'
            shutil.copyfile(source['fasta'], tmp / 'source_cds' / (name + cds_suffix))
            # Keep the effective view self-contained without expanding compressed inputs.
            if writers:
                genome_copy = writers.submit(copy_final_file, source['genome'], paths['genome'])
            else:
                copy_final_file(source['genome'], paths['genome'])
            full_path = final_path(tmp / 'full_annotation' / (name + '.gff3'))
            source_annotation = final_path(tmp / 'source_annotation' / (name + '.gff3'))
            copy_final_file(source['gff'], source_annotation)
            with open_text(source_annotation, newline='') as handle:
                original = collapse_coge_export_copies(handle.read())
            if catalog.get('withheld_short_transcripts'):
                from short_cds_gff import prune
                original = ''.join(prune(original.splitlines(keepends=True), set(catalog['withheld_short_transcripts'])))
            source_graph = _gff_source_graph(original, retain_attributes=False)
            retired = retired_by_species.get(name, set())
            new_genes = new_genes_by_species.get(name, [])
            repaired = repaired_by_species.get(name, {})
            apply_reviewed_phase_rows(source_graph, chain.from_iterable(repaired.values()))
            new_transcripts = [gene['candidates'][0] for gene in new_genes]
            new_transcripts.extend(c for c in chain.from_iterable(repaired.values()) if c['repair_kind'] == 'coding_path')
            if new_transcripts:
                occupied = source_graph[1].keys() | source_graph[2].keys()
                occupied.update(row['source_transcript_id'] for row in selected_by_species[name]
                                if row['status'] not in {'merged_split_model', 'repaired_model', 'split_fused_model'})
                for candidate in new_transcripts:
                    tid = candidate['source_transcript_id']
                    identifiers = {tid, *(f'{tid}.{kind}{i}' for kind in ('exon', 'cds')
                                   for i in range(1, len(candidate['blocks']) + 1))}
                    if candidate['origin'] in {'split_model_merge', 'fused_model_split'}:
                        identifiers.add(candidate['gene_id'])
                    if identifiers & occupied:
                        raise ValueError('Approved model GFF ID collides: ' + candidate['candidate_id'])
                    occupied.update(identifiers)
            directive = re.search(r'^##FASTA(?:\r?\n|$)', original, flags=re.MULTILINE)
            sep, embedded = ('##FASTA', original[directive.start() + len('##FASTA'):]) if directive else ('', '')
            additions, predicted_rows, original_transcripts, expanded_bounds, analysis_candidates = [], [], set(), {}, []
            canonical_cds_phases = {}
            with text_writer(paths['cds']) as cds, text_writer(paths['protein']) as pep, \
                    text_writer(paths['analysis_cds']) as analysis_cds, \
                    text_writer(final_path(tmp / 'all_candidates' / (name + '.fa'))) as all_cds:
                for gene in chain(catalog['loci'], new_genes):
                    chosen = selected[gene['gene_id']]
                    candidates = {c['candidate_id']: c for c in gene['candidates']}
                    for repair in repaired.get(gene['gene_id'], ()):
                        existing = candidates.get(repair['candidate_id'])
                        if existing and not (repair.get('reused_prediction') and existing['origin'] == 'predicted'
                                and existing['source_transcript_id'] == repair['source_transcript_id']
                                and existing['blocks'] == repair['blocks'] and existing['cds'] == repair['cds']):
                            raise ValueError('Approved model repair ID collides: ' + repair['candidate_id'])
                        candidates[repair['candidate_id']] = repair
                    candidate = candidates[chosen['candidate_id']]
                    for c in candidates.values():
                        if (c['origin'] == 'predicted' and not c.get('rescue_alternative_coding_path')
                                and not c.get('same_coordinate_source_repair') and not c['quality'].get('rna_supported')
                                and (name, gene['gene_id']) in ambiguous_predictions
                                and c['candidate_id'] != chosen['candidate_id']):
                            # Keep copy-unresolved homology in the prediction audit.
                            unpublished_candidates.append({'species': name, 'gene_id': gene['gene_id'],
                                'candidate_id': c['candidate_id'], 'reason': ambiguous_predictions[name, gene['gene_id']]})
                            continue
                        all_cds.write(f">{c['candidate_id']}\n{c['cds']}\n")
                        if c['origin'] in {'split_model_merge', 'fused_model_split'}:
                            additions.append((None, candidate_gff(gene, c, name)))
                        elif (c.get('repair_kind') == 'coding_path' or
                              (c['origin'] == 'predicted' and not c.get('rescue_alternative_coding_path')
                               and not c.get('same_coordinate_source_repair'))):
                            # Preserve the original gene and attach only new transcript/CDS rows.
                            _, _, transcript_rows = candidate_gff(
                                gene, c, name, gene_id=c['source_gene_id'],
                                gene_token=c.get('gene_token', gene.get('gene_token', gene['gene_id']))).partition('\n')
                            start, end = min(b[0] for b in c['blocks']), max(b[1] for b in c['blocks'])
                            old = expanded_bounds.get(c['source_gene_id'], (start, end))
                            expanded_bounds[c['source_gene_id']] = min(old[0], start), max(old[1], end)
                            additions.append((c['source_gene_id'], transcript_rows))
                    if gene['gene_id'] in retired:
                        continue
                    exportable = bool(candidate['cds']) and bool(candidate['blocks']) and not gene.get('ambiguous_coordinates') and not candidate['quality'].get('sequence_mismatch') and not candidate['quality'].get('structure_problem')
                    if exportable:
                        cds.write(f">{gene['gene_id']}\n{candidate['cds']}\n")
                    else:
                        problem = candidate['quality'].get('structure_problem')
                        reason = 'invalid_annotation_structure:' + str(problem) if problem else 'source_cds_sequence_mismatch' if candidate['quality'].get('sequence_mismatch') else 'unreconstructible_or_ambiguous_coordinates'
                        exclusions.append((name, gene['gene_id'], candidate['candidate_id'], reason))
                    admitted = exportable and candidate['quality'].get('usable', False) and bool(candidate['protein']) and '*' not in candidate['protein']
                    if admitted:
                        pep.write(f">{gene['gene_id']}\n{candidate['protein']}\n")
                        coding_candidate = analysis_coding_candidate(candidate, projection=True)
                        if candidate['origin'] == 'original':
                            record_canonical_source_phases(canonical_cds_phases, candidate)
                        coding_sequence = coding_candidate.pop('cds')
                        analysis_cds.write(f">{gene['gene_id']}\n{coding_sequence}\n")
                        analysis_candidates.append(coding_candidate)
                        head = candidate['quality'].get('translation_offset', 0)
                        tail = len(candidate['cds']) - head - len(coding_sequence)
                        coding_audit.append((name, gene['gene_id'], candidate['candidate_id'], 'included', head, tail,
                                             len(candidate['cds']), len(coding_sequence)))
                    else:
                        coding_audit.append((name, gene['gene_id'], candidate['candidate_id'], 'excluded', '', '', len(candidate['cds']), 0))
                    translation_audit.append((name, gene['gene_id'], candidate['candidate_id'], 'included' if admitted else 'excluded', json.dumps(candidate['quality'], sort_keys=True)))
                    if not exportable:
                        pass
                    elif (candidate['origin'] == 'original' or candidate.get('rescue_alternative_coding_path')
                          or candidate.get('same_coordinate_source_repair') or candidate.get('repair_kind') == 'phase_only'):
                        original_transcripts.add(candidate['source_transcript_id'])
                    else:
                        predicted_rows.append(candidate_gff(gene, candidate, name))
                    changes.append({**chosen, 'selected_origin': candidate['origin']})
            if split_busco is not None:
                split_busco.verify_background(name, paths['cds'], fissions)
            selected_gff = _selected_gff_source_rows(
                source_graph, original_transcripts, canonical_cds_phases=canonical_cds_phases) + ''.join(predicted_rows)
            del original_transcripts, predicted_rows, canonical_cds_phases
            # Both annotation views now have their source rows. Release the
            # graph before building transcript sequences and the analysis GFF.
            derived_original, bound_changes = extend_gene_bounds(_selected_gff_source_rows(source_graph, set(), retain_all=True), expanded_bounds)
            del source_graph
            for identifier in retired:
                del selected[identifier]
            import transcript_utrs
            native_prediction = value['request'].get('oriongeno', {}).get('predictions', {}).get(name)
            native_models = transcript_utrs.load_models(native_prediction['gff']) if native_prediction else None
            with indexed_genome(source['genome']) as genome:
                augmented, utr_audit, transcripts = transcript_utrs.complete(
                    _normalized_gff_text(selected_gff), original, genome, name, native_models)
            del original, native_models, selected_gff
            if writers:
                representatives = writers.submit(_write_representatives, paths, augmented, transcripts)
            else:
                _write_representatives(paths, augmented, transcripts)
            audited_transcripts = {r['transcript_id'] for r in utr_audit}
            for gene_id, chosen in selected.items():
                if chosen['source_transcript_id'] not in audited_transcripts:
                    utr_audit.append(dict(species=name, gene_id=gene_id,
                                          transcript_id=chosen['source_transcript_id'], status='unexportable'))
            atomic_json(tmp / 'utr_audit' / (name + '.json.gz'), utr_audit)
            utr_summaries.append((name, len(selected), len(transcripts),
                                  sum(bool(r.get('utr5', {}).get('length')) for r in utr_audit),
                                  sum(bool(r.get('utr3', {}).get('length')) for r in utr_audit),
                                  sum(bool(r.get('utr5', {}).get('length')) and bool(r.get('utr3', {}).get('length')) for r in utr_audit)))
            if writers:
                representatives.result()
            del transcripts
            with text_writer(paths['analysis_gff']) as stream:
                _write_analysis_gff(stream, augmented, analysis_candidates)
            del analysis_candidates
            gene_bounds_audit.extend(dict(species=name, **row) for row in bound_changes)
            updates = {}
            selected_models = transcript_utrs.read_models(augmented, strict=False)
            del augmented
            for record in utr_audit:
                if 'utr5' not in record:
                    continue
                tid = record['transcript_id']
                updates[tid] = dict(model=selected_models[tid], exons=selected_models[tid]['exons'],
                                    choices={'5': record['utr5'], '3': record['utr3']})
            del selected_models, utr_audit
            full_text = attach_refined_transcripts(derived_original, additions) + (sep + embedded if sep else '')
            del derived_original, additions, embedded
            _write_gff(full_path, transcript_utrs.render(_normalized_gff_text(full_text), updates))
            if writers:
                genome_copy.result()
            del updates, full_text
            map_hashes = representative_map_proof.read([map_path])
            row = {'species': name, **{k: str((root / 'effective' / p.relative_to(tmp)).resolve()) for k, p in paths.items()},
                   'representative_map': str((root / 'effective' / map_path.name).resolve()),
                   'genetic_code': source['genetic_code'], 'representative_map_sha256': map_hashes[str(map_path)]}
            hashes = rescue.hash_paths(tmp, paths.values(), workers=min(cpus, 4), hash_function=digest)
            for k, path in paths.items():
                row[k + '_sha256'] = hashes[str(path.relative_to(tmp))]
            rows.append(row)
        rescue.write_tsv(tmp / 'effective_exclusions.tsv', ('species', 'gene_id', 'candidate_id', 'reason'), exclusions)
        atomic_json(tmp / 'gene_bounds_changes.json', gene_bounds_audit)
        short_cds.write(tmp, short_audit, include=(root / stage_name / name
                        for name in sorted(targets & request['sources'].keys()) for stage_name in ('catalog', 'predictions')))
        atomic_json(tmp / 'unpublished_candidates.json', unpublished_candidates)
        rescue.write_tsv(tmp / 'utr_summary.tsv', ('species', 'representatives', 'exported_transcripts', 'with_5prime_utr', 'with_3prime_utr', 'with_both_utrs'), utr_summaries)
        rescue.write_tsv(tmp / 'translation_admission.tsv.gz', ('species', 'gene_id', 'candidate_id', 'status', 'quality'), translation_audit)
        rescue.write_tsv(tmp / 'coding_admission.tsv.gz', ('species', 'gene_id', 'candidate_id', 'status', 'head_bases_removed', 'tail_bases_removed', 'source_cds_length', 'analysis_cds_length'), coding_audit)
        rescue.write_tsv(tmp / 'species_genetic_code.tsv', ('species', 'genetic_code'), [(r['species'], r['genetic_code']) for r in rows])
        if rows:
            fields = list(rows[0])
            rescue.write_tsv(tmp / 'inputs.tsv', fields, [[r[k] for k in fields] for r in rows])
        sequence_summary = (write_sequence_view(tmp, db, request, selected_by_species, retired_by_species, coding_audit)
                            if request.get('transcriptome_sources') else {})
        if request.get('rrna') or request.get('final_audit'):
            audit = {}
            for name in sorted(targets):
                genomic = name in request['sources']
                base = tmp if genomic else tmp / 'sequence'
                code = request['sources' if genomic else 'transcriptome_sources'][name]['genetic_code']
                audit[name] = refinement_final_audit.audit(
                    tmp / 'final_audit' / name, name, request.get('rrna'),
                    final_path(base / ('analysis_cds' if genomic else 'species_cds') / (name + '.fa')),
                    final_path(base / 'species_protein' / (name + '.fa')), code,
                    final_path(base / 'analysis_gff' / (name + '.gff3')) if genomic else None,
                    final_path(base / 'species_cds' / (name + '.fa')) if genomic else None, cpus=cpus)
            atomic_json(tmp / 'final_audit' / 'summary.json', audit)
        atomic_json(tmp / 'changes.json', changes)
        atomic_json(tmp / 'summary.json', {'species': len(rows), 'loci': len(changes),
                                         'changed_representatives': sum(r['status'] in {'conserved', 'sequence_repaired', 'merged_split_model', 'split_fused_model', 'repaired_model'} for r in changes),
                                         'fused_models_split': len(fissions),
                                         'same_coordinate_sequence_repairs': sum(r['status'] == 'sequence_repaired' for r in changes),
                                         'predicted_selected': sum(r['selected_origin'] == 'predicted' for r in changes),
                                         **sequence_summary})
        representative_map_proof.check()
    with contextlib.ExitStack() as stack:
        check_flanking_dependencies = None
        if panel and uses_rescue_correspondence(request):
            proof = _RECEIPT_SNAPSHOT or stack.enter_context(ReceiptSnapshot(_receipt_verifier(cpus)))
            used_anchor_receipts = {}
            flanking_blocks = native_fission_blocks(root, request, final, dependencies['selection'],
                                                   proof, used_anchor_receipts)

            def check_flanking_dependencies():
                proof.check(used_anchor_receipts)

        def check_dependencies():
            if check_flanking_dependencies:
                check_flanking_dependencies()
            if protein_evidence is not None:
                protein_evidence.check()
            if split_busco is not None:
                split_busco.check()

        result = stage(root, 'effective', {'dependencies': dependencies, **pilot_key}, build, cpus=cpus,
                       dependency_check=check_dependencies if protein_evidence is not None else check_flanking_dependencies)
        if protein_evidence is not None:
            protein_evidence.check()
        if split_busco is not None:
            split_busco.check()
        return result


EFFECTIVE_VIEW_NAMES = {
    'cds': 'species_cds', 'protein': 'species_protein', 'gff': 'species_gff', 'genome': 'species_genome',
    'transcript': 'species_transcript', 'analysis_cds': 'analysis_cds', 'analysis_gff': 'analysis_gff',
    'representative_map': 'representative_map.tsv',
}
GENOMIC_ROLES = ('cds', 'protein', 'gff', 'genome', 'representative_map')


def verified_input_rows(inputs, roles=None, *, species_names=None, view_names=(), verification=None):
    """Bind the requested rows and file roles to the published manifest. No roles requests full QC."""
    def identity(path):
        info = path.stat()
        return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns, path.resolve(strict=True)

    inputs = Path(inputs)
    input_identity = identity(inputs)
    raw_manifest = inputs.read_bytes()
    tsv = gzip.decompress(raw_manifest) if inputs.suffix.lower() == '.gz' else raw_manifest
    rows = list(csv.DictReader(io.StringIO(tsv.decode('utf-8'), newline=''), delimiter='\t'))
    if not rows:
        raise ValueError('Empty effective input manifest')
    roots = {Path(row['cds']).parent.parent for row in rows}
    if len(roots) != 1:
        raise ValueError('Effective inputs must share one published view')
    root = roots.pop()
    receipt_path = root / 'receipt.json'
    receipt_identity = identity(receipt_path)
    raw_receipt = receipt_path.read_bytes()
    receipt = json.loads(raw_receipt)
    if (not isinstance(receipt, dict) or 'key' not in receipt or not isinstance(receipt.get('files'), dict)
            or not receipt['files'] or any(not isinstance(path, str) or not isinstance(value, str)
                                          for path, value in receipt['files'].items())):
        raise ValueError('Effective view is incomplete or corrupt')
    files = receipt['files']
    metadata = {str(inputs): hashlib.sha256(raw_manifest).hexdigest(),
                str(receipt_path): hashlib.sha256(raw_receipt).hexdigest()}
    if metadata[str(inputs)] != files.get('inputs.tsv'):
        raise ValueError('Effective input manifest differs from the published view')
    if species_names is not None:
        wanted = set(species_names)
        rows = [row for row in rows if row['species'] in wanted]
        if len(rows) != len(wanted) or {row['species'] for row in rows} != wanted:
            raise ValueError('Expected one effective input row per requested species')
    full = roles is None
    roles = GENOMIC_ROLES if full else roles
    # Older manifests can publish optional directories with receipt hashes
    # before gaining the per-row role columns. Preserve directory lookups.
    view_names = tuple(receipted_compressed_member(files, name) if name == 'representative_map.tsv' else name
                       for name in view_names)
    published_names = {name.split('/', 1)[0] for name in files}
    selected = {}
    for row in rows:
        for role in roles:
            path, expected = row.get(role), row.get(role + '_sha256')
            if (role not in row and role + '_sha256' not in row and role not in GENOMIC_ROLES
                    and EFFECTIVE_VIEW_NAMES[role] in view_names and EFFECTIVE_VIEW_NAMES[role] in published_names):
                continue
            if not path or not expected or selected.get(path, expected) != expected:
                raise ValueError('Missing or inconsistent effective input for ' + role)
            selected[path] = expected
    if full:
        members = files
    else:
        members = {path: sha for path, sha in files.items()
                   if path.split('/', 1)[0] in view_names or str(root / path) in selected}
        if any(name.endswith(('.tsv', '.tsv.gz')) and name not in members for name in view_names):
            raise ValueError('Effective view is incomplete or corrupt')
    if any(not (root / path).is_file() for path in members):
        raise ValueError('Effective view is incomplete or corrupt')
    paths = [*metadata, *selected, *(root / path for path in members)]
    hashes = digest_paths(paths) if verification is None else verification.read(paths)
    if (identity(inputs) != input_identity or identity(receipt_path) != receipt_identity
            or any(hashes[path] != value for path, value in metadata.items())):
        raise OSError('Effective manifest or receipt changed while verifying')
    for path, expected in selected.items():
        if hashes[path] != expected:
            if path == rows[0].get('representative_map'):
                raise ValueError('Effective representative map changed')
            raise ValueError('Effective input changed: ' + path)
    if any(hashes[str(root / path)] != value for path, value in members.items()):
        raise ValueError('Effective view is incomplete or corrupt')
    return rows


def verify_inputs(inputs, field=None, *, species=None, verification=None):
    layout = field in {'layout', 'analysis_layout', 'coding_layout'}
    if species is not None and field not in EFFECTIVE_VIEW_NAMES:
        raise ValueError('Select a single effective input field with --species')
    if not field:
        return verified_input_rows(inputs, verification=verification)
    if layout:
        roles = GENOMIC_ROLES if field == 'layout' else ('analysis_cds', 'protein', 'analysis_gff', 'genome', 'representative_map')
        names = tuple(EFFECTIVE_VIEW_NAMES[role] for role in roles) + ('species_genetic_code.tsv',)
    else:
        if field not in EFFECTIVE_VIEW_NAMES:
            raise ValueError('Unknown effective input field: ' + str(field))
        roles, names = (field,), (EFFECTIVE_VIEW_NAMES[field],)
    batch = FreshDigestBatch(scoped_reads=True) if verification is None else verification
    rows = verified_input_rows(inputs, roles, species_names=[species] if species is not None else None,
                               view_names=() if species is not None else names, verification=batch)
    root = Path(rows[0]['cds']).parent.parent
    if 'representative_map.tsv' in names:
        map_name = Path(rows[0]['representative_map']).name
        if (map_name not in ('representative_map.tsv', 'representative_map.tsv.gz')
                or any(Path(row['representative_map']) != root / map_name for row in rows)):
            raise ValueError('Unexpected effective representative map path')
        names = tuple(map_name if name == 'representative_map.tsv' else name for name in names)
    if layout:
        if any(not (root / name).exists() for name in names):
            raise ValueError('Published view lacks requested inputs; generate a new refinement output')
        result = '\t'.join(str(root / name) for name in names)
        if field == 'coding_layout':
            if any('analysis_cds' not in row for row in rows):
                raise ValueError('Published view lacks per-species coding paths for a genetic code lookup')
            codes = set()
            for row in rows:
                with open_text(Path(row['analysis_cds'])) as stream:
                    if stream.read(1):
                        codes.add(int(row['genetic_code']))
            if len(codes) != 1:
                raise ValueError('CDS analysis requires one common genetic code; use input_sequence_mode=protein for mixed codes')
            result += '\t' + str(codes.pop())
    else:
        result = rows[0][field] if species is not None else str(root / names[0])
    batch.check()
    return result


def verify_quant_transcripts(inputs, species, output_map):
    """Verify the chosen cDNA and emit an exact map for its quantification target IDs."""
    rescue.safe_token(species, 'Quantification species')
    batch = FreshDigestBatch(scoped_reads=True)
    inputs = inputs.resolve(strict=True)
    if inputs.parent.name == 'sequence':
        view = inputs.parent
        root = view.parent
        receipt = root / 'receipt.json'
        digest_before = batch.read([inputs, receipt])
        members = json.loads(receipt.read_text())['files']
        if inputs.name != 'inputs.tsv' or digest_before[str(inputs)] != members.get('sequence/inputs.tsv'):
            raise ValueError('Assembly quantification manifest differs from the effective view')
        with inputs.open(newline='') as stream:
            matches = [r for r in csv.DictReader(stream, delimiter='\t') if r['species'] == species]
        if len(matches) != 1 or not matches[0].get('transcript'):
            raise ValueError(f'Expected one published transcript reference for {species}')
        row = matches[0]
        reference = root / receipted_compressed_member(members, 'sequence/species_transcript/' + species + '.fa')
        mapping = root / receipted_compressed_member(members, 'sequence/representative_map.tsv')
        if reference != view / row['transcript']:
            raise ValueError('Unexpected transcript path in the effective sequence view')
        expected = {}
        for path in (reference, mapping):
            sha = members.get(str(path.relative_to(root)))
            if path.resolve(strict=True) != path or not sha:
                raise ValueError('Effective sequence view lacks a verified transcript or representative map')
            expected[str(path)] = sha
        batch.read(expected, expected=expected)
        source_kind = row['source_kind']
        if source_kind not in {'genome_annotation', 'transcriptome_assembly'}:
            raise ValueError(f'Unexpected quantification source kind: {source_kind}')
        genomic = source_kind == 'genome_annotation'
    else:
        row, = verified_input_rows(inputs, ('transcript', 'representative_map'), species_names=[species],
                                   verification=batch)
        reference, mapping = Path(row['transcript']), Path(row['representative_map'])
        genomic = True

    genes = {}
    with open_text(mapping, newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            if row['species'] != species:
                continue
            transcript_id = row['source_transcript_id']
            target_id = quote(transcript_id, safe='._-:') if genomic else transcript_id
            gene = row['gene_id']
            if target_id in genes and genes[target_id] != (gene, transcript_id):
                raise ValueError(f'Ambiguous gene for transcript {transcript_id}')
            genes[target_id] = gene, transcript_id
    targets = {}
    for target_id, _, sequence in fasta_records(reference):
        if not sequence or target_id in targets or target_id not in genes:
            raise ValueError(f'Empty, duplicate or unmapped quantification target: {target_id}')
        targets[target_id] = genes[target_id]
    if not targets:
        raise ValueError(f'No published transcripts for {species}')
    batch.check()
    output_map.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output_map.parent) as tmp:
        path = Path(tmp) / 'transcript_gene.tsv'
        rescue.write_tsv(path, ('target_id', 'gene_id', 'source_transcript_id'),
                         [(key, *value) for key, value in sorted(targets.items())])
        if output_map.is_symlink() or not output_map.is_file() or path.read_bytes() != output_map.read_bytes():
            path.replace(output_map)
    return str(reference)


def inspect_stages(root, value, cpus=1, *, effective_verification=None, protein_boundary_mode='default',
                   protein_evidence=None, split_busco=None):
    """Check the required dependency graph, including absent publications.

    A receipt's own key is not evidence that it belongs to this run or its
    current upstream stages. Reconstruct those keys from the frozen plan and
    the current dependency receipts without building or repairing anything.
    """
    protein_evidence = protein_policy.from_plan(value['request'].get('protein_decision'), root, cpus, protein_evidence)
    plan_hash = digest(root / 'plan.json')
    verify = _receipt_verifier(cpus)
    verified_view = None
    if effective_verification is not None:
        # The genomic QC path reads all effective members once, including the
        # role paths that can live outside the publication. Reuse that proof
        # when validating this stage's key below.
        rows = verify_inputs(root / 'effective' / 'inputs.tsv', verification=effective_verification)
        verified_view = Path(rows[0]['cds']).parent.parent

    def receipt_hash(relative):
        try:
            return digest(root / relative / 'receipt.json')
        except OSError:
            return None

    catalog_dirs = {name: catalog_directory(root, value, name) for name in value['species']}
    catalogs = {name: receipt_hash(path) for name, path in catalog_dirs.items()}
    predictions = {name: receipt_hash(Path('predictions') / name) for name in target_species(value)}
    initial_index = {'catalog_index': receipt_hash(Path('catalog_index'))}
    final_index = {'catalog_index_final': receipt_hash(Path('catalog_index_final'))}
    fixed = set(value['request'].get('fixed_donors', ()))
    expected = {str(Path('catalog') / name): {} for name in value['species'] if name not in fixed}
    expected['catalog_index'] = {'dependencies': {'catalog': catalogs}}
    correspondence_dependencies = {'catalog': catalogs, 'index': initial_index}
    request = value['request']
    anchors = {'donor_catalog/' + name: verify(catalog_dirs[name], donor_catalog_key(request, name))
               for name in sorted(fixed)}
    if uses_rescue_correspondence(request):
        anchor_root = Path(request['rescue_output'])
        anchor_plan = rescue.load(anchor_root, inspect_only=True)
        jobs = [job for job in anchor_plan['synteny_jobs'] if job['a'] != job['b']]
        prepared_hashes = {}
        anchor_hash = rescue.plan_digest(anchor_root, anchor_plan)
        prepared_names = ({job[side] for job in jobs for side in ('a', 'b')}
                          if 'fixed_donors' in request else request['sources'])
        with ReceiptSnapshot(verify) as prepared_proof:
            for name in sorted(prepared_names):
                directory = anchor_root / 'prepared' / name
                member = directory / 'receipt.json'
                try:
                    valid = rescue.verified_dependency(prepared_proof, directory, {'plan': anchor_hash, 'species': name})
                    prepared_hashes[name] = digest(member) if valid else None
                    if valid:
                        prepared_proof.check({member: prepared_hashes[name]})
                except (OSError, ValueError, KeyError):
                    prepared_hashes[name] = None
                anchors['prepared/' + name] = prepared_hashes[name] is not None
            anchor_hashes = {}
            for job in jobs:
                directory = anchor_root / 'synteny' / job['id']
                try:
                    prepared = {name: prepared_hashes[name] for name in {job['a'], job['b']}}
                    if not all(prepared.values()):
                        raise ValueError('Prepared comparison inputs are unavailable')
                    anchor_hashes[job['id']] = digest(directory / 'receipt.json')
                    key = {'plan': anchor_hash, 'job': job, 'prepared': prepared}
                    anchors['anchors/' + job['id']] = rescue.verified_dependency(prepared_proof, directory, key)
                    if anchors['anchors/' + job['id']]:
                        prepared_proof.check({directory / 'receipt.json': anchor_hashes[job['id']]})
                except (OSError, ValueError, KeyError):
                    anchor_hashes[job['id']] = None
                    anchors['anchors/' + job['id']] = False
            # Ordinary missing/corrupt results never acquire a proof. A change
            # to a generation already verified during QC must still fail closed.
            prepared_proof.check_all()
        correspondence_dependencies['anchors'] = anchor_hashes
        correspondence_dependencies['prepared'] = prepared_hashes
    expected['correspondence'] = {'dependencies': correspondence_dependencies}
    selection_dependencies = {'correspondence': receipt_hash(Path('correspondence')), 'catalog': catalogs,
                              'index': initial_index}
    expected['selection_initial'] = {'dependencies': selection_dependencies}
    prediction_dependencies = {'initial': receipt_hash(Path('selection_initial')), **selection_dependencies}
    for name in target_species(value):
        dependencies = dict(prediction_dependencies)
        revision_directory = revision_worker(request, name)
        if revision_directory is not None:
            try:
                worker_hash = digest(revision_directory / 'receipt.json')
            except OSError:
                worker_hash = None
            dependencies['rescue_workers'] = {name: worker_hash}
        expected[str(Path('predictions') / name)] = {'dependencies': dependencies}
    expected['catalog_index_final'] = {'dependencies': {'catalog': catalogs, 'index': initial_index,
                                                        'predictions': predictions}}
    final_selection_dependencies = {**selection_dependencies, 'predictions': predictions, 'index': final_index}
    final_selection_dependencies['initial'] = prediction_dependencies['initial']
    expected['selection_final'] = {'dependencies': final_selection_dependencies}
    expected['effective'] = {'dependencies': {'selection': receipt_hash(Path('selection_final')), 'catalog': catalogs,
                                            'index': final_index},
                             **effective_policy_key(value['request'], protein_boundary_mode, protein_evidence, split_busco)}
    result = {}
    for relative, key in expected.items():
        key = {'plan': plan_hash, **key}
        if relative == 'effective' and verified_view == root / relative:
            # verify_inputs has already hashed the full published inventory.
            # Check its generation again and still require this run's stage key.
            path = root / relative / 'receipt.json'
            expected_sha = effective_verification.read([path])[str(path)]
            receipt = path.read_bytes()
            effective_verification.check()
            if hashlib.sha256(receipt).hexdigest() != expected_sha:
                raise ValueError('Effective receipt changed during QC')
            result[relative] = json.loads(receipt)['key'] == key
        else:
            result[relative] = verify(root / relative, key)
    if protein_evidence is not None:
        protein_evidence.check()
    if split_busco is not None:
        split_busco.check()
    return result | anchors


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    prep = sub.add_parser('plan')
    short_cds.add_arguments(prep)
    prep.add_argument('--output', required=True, type=Path)
    prep.add_argument('--inputs', type=Path)
    prep.add_argument('--transcriptome-assembly-dir', type=Path, help='Discover assemblies in standard transcriptome generation output')
    prep.add_argument('--assembly-genetic-codes', type=Path, help='Species genetic code TSV for discovered assemblies')
    prep.add_argument('--assembly-cpus', type=int, default=1)
    prep.add_argument('--cpus', type=int, default=1)
    prep.add_argument('--transcriptome-inputs', type=Path, help='Assembly species TSV: species,cds,transcript_gene_map[,genetic_code]')
    prep.add_argument('--rescue-output', type=Path)
    prep.add_argument('--rrna-reference', type=Path, help='Inherit screened plans or specify a reference for final QC')
    prep.add_argument('--final-audit', action='store_true', help='Audit final sequences and junctions even without an rRNA screen')
    prep.add_argument('--protein-evidence', type=Path, help='Freeze a protein evidence configuration for finalization and QC')
    prep.add_argument('--donor-plan', type=Path, help='Frozen rescue donor plan for one transcriptome target; genomic targets inherit it from rescue')
    prep.add_argument('--target', help='Species to discover in a shared transcriptome assembly directory')
    prep.add_argument('--edges', type=Path)
    prep.add_argument('--species-tree', type=Path, help='Rooted species Newick for direct-input fusion resolution; defaults to the rescue guide tree')
    prep.add_argument('--rna-bam-dir', type=Path, help='Directory of species-named, genome-aligned RNA BAMs')
    prep.add_argument('--rna', type=Path, help='Whole coding RNA paths: species,seqid,strand,cds_blocks(JSON),transcript_id,count TSV')
    prep.add_argument('--accession-rna', type=Path, help='Manifest of RNA-backed GTF and protein data from other accessions')
    prep.add_argument('--model-repairs', type=Path, help='Reviewed single-locus rescue candidates TSV: species,candidate_id')
    prep.add_argument('--split-model-merges', type=Path, help='Reviewed rescue merge candidates TSV: species,candidate_id')
    prep.add_argument('--oriongeno-inputs', type=Path, help='Native OrionGeno TSV: species,gff,receipt; also supplies UTRs')
    prep.add_argument('--annevo-inputs', type=Path, help='Source-bound native ANNEVO candidate TSV: species,gff,receipt')
    prep.add_argument('--species-profiles', type=Path, help='Explicit target-species prediction parameter overrides (TSV)')
    for key, default in DEFAULTS.items():
        if key == 'min_cds_nt':
            continue  # Registered by the shared length policy with strict integer parsing.
        prep.add_argument('--' + key.replace('_', '-'), type=type(default), default=default)
    assembly = sub.add_parser('prepare-transcriptome', help='Extract one CDS per assembled transcript without collapsing isoforms')
    assembly.add_argument('--assembly', type=Path, required=True)
    assembly.add_argument('--species', required=True)
    assembly.add_argument('--output', type=Path, required=True)
    grouping = assembly.add_mutually_exclusive_group(required=True)
    grouping.add_argument('--assembler', choices=['trinity', 'rnaspades', 'rna-bloom2'])
    grouping.add_argument('--gene-map', type=Path, help='Explicit transcript_id, gene_id[,baseline] TSV')
    assembly.add_argument('--corset-clusters', type=Path)
    assembly.add_argument('--genetic-code', type=int, default=1)
    assembly.add_argument('--cpus', type=int, default=1)
    for command in ('catalog', 'correspondence', 'select', 'predict', 'finalize', 'run', 'status', 'qc'):
        s = sub.add_parser(command)
        s.add_argument('--output', type=Path, required=True)
        s.add_argument('--task-index', type=int)
        s.add_argument('--cpus', type=int, default=1)
        s.add_argument('--comparison-cache', type=Path)
        if command in ('finalize', 'run', 'status', 'qc'):
            s.add_argument('--protein-evidence', type=Path, help='Pinned Swiss-Prot + OMAmer policy JSON for effective models')
            s.add_argument('--split-busco', type=Path, help='Pinned paired transcriptome BUSCO JSON (requires --protein-evidence)')
    check = sub.add_parser('verify-inputs')
    check.add_argument('--inputs', required=True, type=Path)
    check.add_argument('--species', help='Return the verified file for one exact species and field')
    check.add_argument('--field', choices=['cds', 'protein', 'gff', 'genome', 'analysis_cds', 'analysis_gff', 'representative_map', 'transcript', 'layout', 'analysis_layout', 'coding_layout'])
    quant = sub.add_parser('verify-quant-transcripts', help='Verify one refined transcript reference and publish its transcript-to-gene map')
    quant.add_argument('--inputs', type=Path, required=True)
    quant.add_argument('--species', required=True)
    quant.add_argument('--gene-map', type=Path, required=True)
    utr = sub.add_parser('reproject-utrs', help='Re-evaluate UTRs from a completed, immutable coding-model view')
    utr.add_argument('--source-output', required=True, type=Path)
    utr.add_argument('--output', required=True, type=Path)
    utr.add_argument('--source-receipt-sha256', required=True)
    utr.add_argument('--species', action='append', help='Repeat for a subset; defaults to the complete source cohort')
    shared = sub.add_parser('curate-shared-introns', help='Review shared introns and omit rows represented by exons')
    shared.add_argument('--gff', required=True, type=Path)
    shared.add_argument('--output', required=True, type=Path)
    return p


def _main(args):
    if args.command == 'curate-shared-introns':
        import curate_shared_introns

        report = curate_shared_introns.curate(args.gff, args.output)
        print(json.dumps({'shared_sites': len(report['shared_sites']), 'omitted_rows': report['omitted_rows']}))
        return
    if args.command == 'prepare-transcriptome':
        transcriptome.prepare(args.assembly, args.species, args.output, args.genetic_code, args.cpus,
                              args.assembler, args.corset_clusters, args.gene_map)
        return
    if args.command == 'reproject-utrs':
        import transcript_utr_reassessment
        transcript_utr_reassessment.reproject(args.source_output, args.output, args.source_receipt_sha256, args.species)
        return
    if args.command == 'verify-quant-transcripts':
        print(verify_quant_transcripts(args.inputs, args.species, args.gene_map))
        return
    if args.command == 'verify-inputs':
        result = verify_inputs(args.inputs, args.field, species=args.species)
        print(result if isinstance(result, str) else json.dumps(result, sort_keys=True))
        return
    if args.command == 'plan':
        plan(args.output, args.inputs, args.rescue_output, args.edges, args.rna,
             species_profiles=args.species_profiles, annevo_inputs=args.annevo_inputs, oriongeno_inputs=args.oriongeno_inputs,
             split_model_merges=args.split_model_merges, model_repairs=args.model_repairs,
             transcriptome_inputs=args.transcriptome_inputs, rna_bam_dir=args.rna_bam_dir,
             transcriptome_assembly_dir=args.transcriptome_assembly_dir,
             assembly_genetic_codes=args.assembly_genetic_codes, assembly_cpus=args.assembly_cpus, donor_plan=args.donor_plan, target=args.target,
             species_tree=args.species_tree, accession_rna=args.accession_rna, cpus=args.cpus,
             rrna_reference=args.rrna_reference, final_audit=args.final_audit, protein_evidence=args.protein_evidence,
             short_cds_exceptions=args.short_cds_exceptions,
             **{k: getattr(args, k) for k in DEFAULTS})
        return
    if args.cpus < 1:
        raise ValueError('--cpus must be positive')
    root = args.output.resolve()
    value = load(root)
    split_busco = None
    if getattr(args, 'split_busco', None):
        if not args.protein_evidence and not value['request'].get('protein_decision'):
            raise ValueError('--split-busco requires --protein-evidence')
        split_busco = refinement_split_busco.SplitBusco(args.split_busco)
    evidence = None
    if getattr(args, 'protein_evidence', None):
        roots = [root]
        if value['request'].get('rescue_output'):
            roots.append(value['request']['rescue_output'])
        evidence = protein_policy.ProteinEvidence(args.protein_evidence, args.cpus, roots=roots)
        effective_policy_key(value['request'], 'default', evidence, split_busco)
    names = target_species(value) if args.command in {'predict', 'run'} else value['species']
    if args.task_index is not None:
        if not 1 <= args.task_index <= len(names):
            raise ValueError('Invalid task index')
        names = [names[args.task_index - 1]]
    # Retain a single target across catalog construction, prediction and
    # publication. A panel must never pin all of its donor genomes in scratch.
    targets = target_species(value)
    target = value['request'].get('sources', {}).get(targets[0]) if len(targets) == 1 else None
    with target_genome_index(target.get('genome') if target else None):
        if args.command == 'catalog':
            _build_catalogs(root, value, names, args.cpus)
        if args.command in {'correspondence', 'run'}:
            correspondence(root, value, args.cpus, args.comparison_cache)
        if args.command in {'select', 'run'}:
            select(root, value, cpus=args.cpus)
        if args.command in {'predict', 'run'}:
            for name in names:
                predict_species(root, value, name, args.cpus)
        if args.command in {'finalize', 'run'}:
            finalize(root, value, cpus=args.cpus, protein_evidence=evidence, split_busco=split_busco)
            if evidence is not None:
                print(json.dumps({'protein_evidence_searches': evidence.counts}))
    if args.command in {'status', 'qc'}:
        effective_verification = (FreshDigestBatch()
                                  if args.command == 'qc' and set(target_species(value)) & value['request']['sources'].keys()
                                  else None)
        stages = inspect_stages(root, value, args.cpus, effective_verification=effective_verification,
                                protein_evidence=evidence, split_busco=split_busco)
        result = {'species': len(target_species(value)), 'stages': stages}
        if args.command == 'qc' and not all(result['stages'].values()):
            invalid = [name for name, valid in result['stages'].items() if not valid]
            raise ValueError('Corrupt refinement stage or missing publication: ' + ', '.join(invalid))
        load(root)
        if effective_verification is not None:
            effective_verification.check()
        if split_busco is not None:
            split_busco.check()
        print(json.dumps(result, sort_keys=True))
        return
    load(root)
    if split_busco is not None:
        split_busco.check()


def main():
    args = parser().parse_args()
    with invocation_context(cpus=max(1, getattr(args, 'cpus', 1))):
        _main(args)


if __name__ == '__main__':
    main()
