"""Standard, source-proven admission replay of completed rescue evidence.

This is deliberately narrower than prediction-cache replay: searches, raw QC,
boundary alternatives and native donor/structure evidence must be unchanged.
Only placement, ownership and coding-path admission run again. Unknown producer
implementations or changed scientific settings require ordinary raw replay.
"""
import ast
import copy
import hashlib
import json
import shutil
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from itertools import chain
from pathlib import Path

try:
    import rescue_model_store as store
    from rescue_model_store_patch import patch_model_store
    from stage_output_hashes import hash_paths
except ImportError:
    from . import rescue_model_store as store
    from .rescue_model_store_patch import patch_model_store
    from .stage_output_hashes import hash_paths

POST = frozenset({'rrna_like_cds', 'short_complete_cds', 'overlap_existing_annotation', 'competing_new_models',
                  'ambiguous_coding_path_representative', 'ambiguous_annevo_coding_path_representative',
                  'ambiguous_oriongeno_coding_path_representative', 'outside_expected_synteny_interval',
                  'unanchored_genome_search'})
MUTABLE = frozenset({'status', 'model_id', 'parent_model_id', 'alternative_coding_paths', 'path_selection',
                     'locus_support', 'support', 'revision_owner_ids', 'revision_disposition',
                     'placement_evidence', 'quality_evidence', 'presence_evidence', 'integration_conflict',
                     'retained_coding_path'})
MODULES = {
    'rescue_raw_validation.py': 'raw_validation_implementation',
    'rescue_homology_policy.py': 'homology_problems_implementation',
    'rescue_path_compatibility.py': 'protein_path_support_implementation',
    'rescue_terminal_completion.py': 'complete_terminals_implementation',
    'rescue_boundary_revalidation.py': 'revalidate_boundaries_implementation',
    'rescue_additional_candidates.py': 'nominate_genome_only_candidates_implementation',
    'gene_model_selection.py': 'annevo_alignment_implementation',
    'gene_model_species_profiles.py': 'species_profiles_implementation',
    'rescue_model_quality.py': 'quality_implementation',
    'rescue_anchor_admission.py': 'anchor_admission_implementation',
    'cds_model_normalisation.py': 'cds_normalisation_implementation',
    'pairwise_synteny.py': 'mapping_implementation',
    'fasta_sequence_store.py': 'reader_implementation',
    'gene_model_catalog.py': 'genome_index_implementation',
    'gff_attribute_syntax.py': 'attribute_syntax_implementation',
    'rescue_prediction_cache.py': 'verify_prediction_cache_implementation',
    'rescue_search_inputs.py': 'search_inputs_implementation',
    'transcript_utrs.py': 'transcript_utr_implementation',
    'genome_sequence_identity.py': 'annevo_genome_identity_implementation',
    'format_species_annotation/common.py': 'ownership_attribute_parser_implementation',
}
FUNCTIONS = {
    'rescue_gene_models.py': ('validate_model', 'prepared', 'build_comparison', 'align_self', 'parse_anchors',
                              'run', 'candidate_intervals', 'local_flanks', 'candidates', 'iter_miniprot'),
    'annevo_gene_models.py': ('read_paths', '_score_protein_batch', '_scored_pairs', 'nominate',
                            'confirm_transferred_structure'),
    'rescue_coding_paths.py': ('coding_shape', 'coding_overlap', 'alignment_support', 'compatible_paths', 'original_ownership'),
    'input_generation_array_state.py': ('FreshDigestBatch', 'digest', 'digest_paths', 'atomic_json'),
    'gene_model_catalog.py': ('indexed_genome', 'create_index'),
}
# Architecture nominations and both projection publications are rebuilt here.
# None of the producer's architecture decisions are admission evidence.
ALLOWED_TOOL_CHANGES = frozenset({'short_cds_implementation', 'implementation', 'model_store_implementation', 'resolve_coding_paths_implementation',
                                'annevo_candidate_implementation', 'state_implementation',
                                'comparison_copy_proof_implementation', 'output_hashes_implementation',
                                'admission_replay_implementation', 'admission_patch_implementation', 'model_protein_correspondence',
                                'architecture_implementation',
                                'genome_index_implementation'})


# Exact revisions compared for identical QC results and records.
_EQUIVALENT_QC = {
    'rescue_raw_validation.py': ('959bf2ae6be0d92d8ee20b2f4291dc91d1f53f23eb49c9beaece1762b33cf701',
                                 '64268276c0ffeabd754922c023117aaf22814bd850e34abb871596ad08dc95e8'),
    'rescue_model_quality.py': ('0beabb4162772ec5f7ced15d6a195b3d19aea9a75cebb3136ca63bf0c079c878',
                                'e175bb3f25334b0ffb6febc95c29dc1c2c38fbf506e8feb9d7bac00b75a79e64'),
    'rescue_cached_validation.py': ('6a80b411fe0c35738734e41e59ed8542b50bbf832990bbee756112f871de3895',
                                    '06570d76d24fc8132b58d65042819a05df4221d3b3f97c4d2d071f786287332e',
                                    '35e8fc442c164915418162cfbe963f3c7dc163a8dbaed1df17430b1e2745079c'),
}


def qc_implementation_equivalent(filename, previous, current):
    qualified = _EQUIVALENT_QC.get(filename)
    return previous == current or (qualified is not None and current == qualified[-1] and previous in qualified[:-1])


def replay_repair_targets(r, worker, files, tmp, targets, existing, ownership, proteins, genome, code, params, cpus, *, counts=None):
    """Reuse receipted local projections and align only newly nominated donor/locus pairs."""
    key = r.rescue_architecture.target_identity
    options = {} if counts is None else {'counts': counts}
    pending = {key(row): row for row in targets}
    checked = []
    archives = sorted({Path(member).parent for member in files if member.startswith('model_repair_search/')
                       and Path(member).name in ('targets.json', r.LOCAL_RECORDS, r.INTERVAL_ARCHIVE)})
    for archive in archives:
        if not all((archive / item).as_posix() in files for item in ('targets.json', r.LOCAL_RECORDS, r.INTERVAL_ARCHIVE)):
            raise ValueError('Incomplete receipted model repair search')
        if pending:
            recorded = {key(row) for row in json.loads((worker / archive / 'targets.json').read_text())}
            common = [pending.pop(k) for k in sorted(pending.keys() & recorded)]
            if common:
                checked.extend(r.replay_model_repair_search(worker / archive, common, ownership, proteins, genome,
                                                            code, params, **options))
                if counts is not None:
                    counts['reused_local_queries'] += len(common)
    if pending:
        archive = Path('model_repair_search')
        if archive in archives:
            # Content addressing makes additional archives reproducible across successive replays.
            label = hashlib.sha256(json.dumps(sorted(pending)).encode()).hexdigest()
            archive /= 'additional-' + label
        checked.extend(r.search_model_repair_targets(tmp, list(pending.values()), existing, ownership, proteins,
                                                     genome, code, params, cpus, archive_name=archive, **options))
    return checked


def _r():
    try:
        import rescue_gene_models
    except ImportError:
        from . import rescue_gene_models
    return rescue_gene_models


def _definitions(path, names):
    definitions = {node.name: ast.dump(node, include_attributes=False)
                   for node in ast.parse(Path(path).read_text()).body if hasattr(node, 'name')}
    if set(names) - definitions.keys():
        raise ValueError('Missing rescue replay function: ' + str(path))
    return {name: definitions[name] for name in names}


def prove_contract(previous_plan, producer_source):
    """Bind unchanged strict science to actual archived producer source bytes."""
    r = _r()
    old = Path(producer_source).resolve(strict=True) / 'workflow/support'
    current = Path(r.__file__).resolve().parent
    before, after = previous_plan['request']['tools'], r.identities()
    bindings = {**MODULES, 'rescue_gene_models.py': 'implementation',
                'annevo_gene_models.py': 'annevo_candidate_implementation',
                'rescue_coding_paths.py': 'resolve_coding_paths_implementation',
                'input_generation_array_state.py': 'state_implementation'}
    if 'source_verification_implementation' in before:
        bindings['rescue_source_verification.py'] = 'source_verification_implementation'
    cached_field = 'cached_validation_implementation'
    if cached_field in before:
        bindings['rescue_cached_validation.py'] = cached_field
    hashes = {}
    batch = r.FreshDigestBatch()
    observed = batch.read([*[old / filename for filename in bindings],
                           *[current / filename for filename in MODULES.keys() | FUNCTIONS.keys() | _EQUIVALENT_QC.keys()]])
    for filename, field in bindings.items():
        value = observed[str(old / filename)]
        if before.get(field) != value:
            raise ValueError('Producer source is not bound to its plan: ' + filename)
        hashes[str(old / filename)] = value
    # The catalog module also owns the FASTA indexer. Rescue uses only its
    # indexed-genome entrypoint, so compare those two bound functions below.
    for filename in MODULES.keys() - FUNCTIONS.keys():
        if not qc_implementation_equivalent(filename, hashes[str(old / filename)], observed[str(current / filename)]):
            raise ValueError('Strict rescue evidence implementation changed: ' + filename)
    for filename, names in FUNCTIONS.items():
        if _definitions(old / filename, names) != _definitions(current / filename, names):
            raise ValueError('Rescue replay function changed: ' + filename)
    permitted = set(ALLOWED_TOOL_CHANGES)
    for filename in _EQUIVALENT_QC.keys() & bindings.keys():
        field = bindings[filename]
        if qc_implementation_equivalent(filename, hashes[str(old / filename)], observed[str(current / filename)]):
            permitted.add(field)
    if 'source_verification_implementation' not in before:
        permitted.add('source_verification_implementation')
    # This route is absent from legacy plans. Once used, its implementation is
    # strict evidence and cannot change during an admission-only replay.
    if not previous_plan['request'].get('oriongeno_genomewide'):
        permitted.update(('native_genomewide_implementation', 'native_protein_scoring_implementation',
                          'native_protein_alignment_implementation', 'native_protein_alignment_source'))
    # Older producers did not declare a worker dispatcher. For newer producers,
    # the binding above checks its archived identity and measured equivalence.
    if 'cached_validation_implementation' not in before:
        permitted.add('cached_validation_implementation')
    if 'genomewide_reuse_implementation' not in before:
        permitted.add('genomewide_reuse_implementation')
    if not previous_plan['request'].get('oriongeno'):
        permitted.update(('oriongeno_candidate_implementation', 'oriongeno_profiles_implementation'))
    if any(before.get(k) != after.get(k) for k in before.keys() | after.keys() if k not in permitted):
        raise ValueError('Rescue evidence runtime/tool identities changed')
    if previous_plan['request'].get('gemoma_jar'):
        raise ValueError('Admission replay does not yet qualify GeMoMa evidence')
    batch.check()
    return {'schema': 1, 'producer_source': str(old.parent.parent), 'source_files': hashes,
            'current_implementation': after['implementation'],
            'strict_qc_unchanged': True, 'native_alignment_and_structure_unchanged': True,
            'searches_reexecuted': False, 'native_prediction_reexecuted': False}


def _legacy_annotation_history(plan):
    """Keep a producer's separately declared annotation source, without QC reuse."""
    value = plan['request'].get('integration_reclassification')
    if value is None:
        inherited = plan['request'].get('admission_cache', {}).get('annotation_history')
        if inherited is None:
            return None
        value = {'source_root': inherited['root'], 'source_plan_sha256': inherited['plan_sha256'],
                 'source_worker_receipts': inherited['worker_receipts']}
    if not isinstance(value, dict):
        raise ValueError('Malformed prior annotation-source declaration')
    root, sha, workers = (value.get(k) for k in ('source_root', 'source_plan_sha256', 'source_worker_receipts'))
    def valid_sha(s):
        return isinstance(s, str) and len(s) == 64 and not set(s) - set('0123456789abcdef')
    if (not isinstance(root, str) or not Path(root).is_absolute() or '..' in Path(root).parts
            or not valid_sha(sha) or not isinstance(workers, dict) or set(workers) != set(plan['species'])
            or not all(valid_sha(s) for s in workers.values())):
        raise ValueError('Prior annotation source lacks complete frozen identities')
    return {'root': str(Path(root).resolve(strict=True)), 'plan_sha256': sha, 'worker_receipts': workers}


def build_plan(previous_output, producer_source, output, *, native_extension=False,
               completed_output=None, completed_producer_source=None, automatic=False, compact_diagnostics=False,
               oriongeno_additions=False, protein_evidence=None):
    r = _r()
    previous, root = Path(previous_output).resolve(strict=True), Path(output).resolve()
    if root == previous or previous in root.parents or root in previous.parents or root.exists():
        raise ValueError('Admission replay requires a new, disjoint output directory')
    prior = r.load(previous, inspect_only=True)
    if prior['request'].get('protein_decision'):
        raise ValueError('Rescue already includes protein decisions. Resume the original frozen plan.')
    if prior['request'].get('rrna') and (completed_output or native_extension):
        raise ValueError('Plan genomewide rRNA rescue directly with the frozen panel and --oriongeno-genomewide')
    if prior['request'].get('admission_cache', {}).get('contract', {}).get('scope') == 'protein_evidence':
        raise ValueError('Start a new comparison from the unfiltered rescue producer')
    if protein_evidence is None and prior['request'].get('oriongeno_without_donor'):
        if prior['request'].get('rrna'):
            raise ValueError('Use the original screened plan or rebuild donor-free rescue with --rrna-reference')
        message = 'Donor-free OrionGeno models require ordinary planning with --prediction-cache, not donor admission replay'
        if automatic:
            from rescue_native_genomewide_reuse import IncompatibleEvidence
            raise IncompatibleEvidence(message)
        raise ValueError(message)
    if protein_evidence is not None:
        from rescue_oriongeno_admission import contract

        if any((automatic, oriongeno_additions, native_extension, compact_diagnostics, completed_output,
                completed_producer_source, producer_source)):
            raise ValueError('Protein evidence filters an existing admission only')
        proof = {'scope': 'protein_evidence', 'policy': protein_evidence.contract, 'worker': contract()}
    elif oriongeno_additions:
        from rescue_oriongeno_admission import contract

        if not prior['request'].get('oriongeno'):
            raise ValueError('OrionGeno additions require frozen native predictions')
        proof = {'scope': 'oriongeno_additions', 'policy': contract()}
    elif native_extension:
        if prior['request'].get('oriongeno_genomewide'):
            raise ValueError('Native evidence extension requires the pre-genomewide producer')
        import rescue_native_genomewide_reuse
        try:
            proof = rescue_native_genomewide_reuse.prove_contract(prior, producer_source)
        except FileNotFoundError as exc:
            raise rescue_native_genomewide_reuse.IncompatibleEvidence('Archived producer source is incomplete') from exc
    else:
        if compact_diagnostics:
            raise ValueError('Diagnostic conversion requires a native extension')
        if completed_output or completed_producer_source:
            raise ValueError('Completed imports require the explicit native extension route')
        proof = prove_contract(prior, producer_source)
    frozen = r.frozen_prediction_cache_key(previous)
    if set(frozen['species']) != set(prior['species']):
        raise ValueError('Admission replay requires all completed producer workers')
    compact = sum(row.get('model_store', {}).get('format') == store.FORMAT for row in frozen['species'].values())
    if automatic and not compact:
        raise rescue_native_genomewide_reuse.IncompatibleEvidence('No compact producer publications')
    if not automatic and compact != len(frozen['species']):
        raise ValueError('Admission replay requires compact raw publications')
    plan = copy.deepcopy(prior)
    plan['output'] = str(root)
    plan['request']['tools'] = r.identities()
    plan['request']['parameters'].setdefault('min_cds_nt', r.short_cds.DEFAULT_MIN_CDS_NT)
    r.short_cds.verify(plan['request']['parameters'])
    plan['request']['prediction_cache'] = frozen
    plan['request']['admission_cache'] = {'root': str(previous), 'plan_sha256': frozen['plan_sha256'],
                                         'contract': proof, 'species': frozen['species'],
                                         'annotation_history': _legacy_annotation_history(prior)}
    plan['request'].pop('integration_reclassification', None)
    if oriongeno_additions:
        plan['request']['oriongeno_without_donor'] = proof['policy']
    if native_extension:
        import rescue_native_genomewide
        plan['request']['oriongeno_genomewide']=rescue_native_genomewide.CONTRACT
        if automatic:
            plan['request']['admission_cache']['automatic'] = True
        if compact_diagnostics:
            plan['request']['admission_cache']['compact_diagnostics'] = True
            plan['request']['output_storage'] = {**r.output_storage(prior), 'diagnostics': 'summary'}
        if completed_output:
            try:
                plan['request']['native_genomewide_worker_imports'] = rescue_native_genomewide_reuse.freeze_completed(
                    plan, completed_output, completed_producer_source)
            except rescue_native_genomewide_reuse.IncompatibleEvidence as exc:
                raise ValueError('Cannot import completed native workers: ' + str(exc)) from exc
    metadata = {}
    for name in ('selection.nwk', 'quality.tsv', 'references.nwk', 'references.tsv'):
        metadata[name] = (previous / name).read_bytes()
    plan['request']['admission_cache']['metadata_sha256'] = {
        name: hashlib.sha256(raw).hexdigest() for name, raw in metadata.items()}
    r.require_same_key(frozen, r.frozen_prediction_cache_key(previous))
    r.require_same_key(frozen['plan_sha256'], r.plan_digest(previous, prior))
    if any(r.digest(previous / name) != sha for name, sha in plan['request']['admission_cache']['metadata_sha256'].items()):
        raise ValueError('Admission metadata changed during plan creation')
    r.refresh_source_versions(plan)
    root.mkdir(parents=True)
    for name, raw in metadata.items():
        (root / name).write_bytes(raw)
    r.atomic_json(root / 'plan.json', plan, immutable=True)
    return plan


def previous_context(root, plan):
    r = _r()
    cache = plan['request']['admission_cache']
    previous = Path(cache['root'])
    r.require_same_key(cache['species'], plan['request']['prediction_cache']['species'])
    prior = r.load(previous, inspect_only=True)
    r.require_same_key(cache['annotation_history'], _legacy_annotation_history(prior))
    if r.plan_digest(previous, prior) != cache['plan_sha256']:
        raise ValueError('Admission producer plan changed')
    native=cache['contract'].get('scope')=='native_genomewide_extension'
    additions = cache['contract'].get('scope') == 'oriongeno_additions'
    if cache['contract'].get('scope') == 'protein_evidence':
        from rescue_oriongeno_admission import contract

        proof = {'scope': 'protein_evidence', 'policy': cache['contract']['policy'], 'worker': contract()}
    elif additions:
        from rescue_oriongeno_admission import contract

        proof = {'scope': 'oriongeno_additions', 'policy': contract()}
    elif native:
        import rescue_native_genomewide
        import rescue_native_genomewide_reuse
        proof=rescue_native_genomewide_reuse.prove_contract(prior,cache['contract']['producer_source'])
        rescue_native_genomewide_reuse.verify_completed(plan)
    else:
        proof=prove_contract(prior,cache['contract']['producer_source'])
    r.require_same_key(cache['contract'],proof)
    expected = copy.deepcopy(prior)
    expected['output'] = str(root)
    expected['request']['tools'] = plan['request']['tools']
    expected['request']['parameters'].setdefault('min_cds_nt', r.short_cds.DEFAULT_MIN_CDS_NT)
    r.short_cds.verify(expected['request']['parameters'])
    expected['request']['prediction_cache'] = plan['request']['prediction_cache']
    expected['request']['admission_cache'] = cache
    expected['request'].pop('integration_reclassification', None)
    if additions:
        expected['request']['oriongeno_without_donor'] = proof['policy']
    if native:
        expected['request']['oriongeno_genomewide']=rescue_native_genomewide.CONTRACT
        if cache.get('compact_diagnostics'):
            expected['request']['output_storage'] = {**r.output_storage(prior), 'diagnostics': 'summary'}
        if 'native_genomewide_worker_imports' in plan['request']:
            expected['request']['native_genomewide_worker_imports']=plan['request']['native_genomewide_worker_imports']
    # Generation hints are refreshed by the planner. The source SHA-256 values
    # in the inherited request remain part of this exact comparison.
    expected.pop('source_versions', None)
    r.require_same_key(expected, {k: v for k, v in plan.items() if k != 'source_versions'})
    r.require_same_key(plan['request']['prediction_cache'], r.frozen_prediction_cache_key(previous))
    for name, sha in cache['metadata_sha256'].items():
        if r.digest(root / name) != sha or r.digest(previous / name) != sha:
            raise ValueError('Admission reference metadata changed')
    return previous, prior


def prepare(root, plan, cpus):
    """Import fully verified, semantically unchanged prepared/comparison stages."""
    r = _r()
    previous, prior = previous_context(root, plan)
    old_hash, new_hash = r.plan_digest(previous, prior), r.plan_digest(root, plan)
    inputs = r.RescueSourceBatch(plan)
    def guard():
        inputs.check()
        r.require_same_key(old_hash, r.plan_digest(previous, prior))
        r.require_same_key(new_hash, r.plan_digest(root, plan))

    names = sorted({name for target in plan['species'] for name in (target, *plan['donors'][target])})
    # Finish collecting source proofs before workers start checking them.
    r.verify_sources(plan, names, ['fasta', 'gff', 'genome'], verification=inputs)
    workers = min(cpus, 4, max(1, len(names), len(plan['synteny_jobs'])))
    copy_workers = cpus // workers

    def import_stage(relative, old_key, new_key):
        def build(tmp):
            r.copy_verified_comparison(previous / relative, tmp, old_key, copy_workers)
        r.stage(root, relative, new_key, build, guard, hash_workers=copy_workers, publication_guard=guard)

    def import_species(name):
        import_stage(Path('prepared') / name, {'plan': old_hash, 'species': name}, {'plan': new_hash, 'species': name})

    def import_comparison(job):
        import_stage(Path('synteny') / job['id'], r.comparison_key(previous, job), r.comparison_key(root, job))

    with ThreadPoolExecutor(max_workers=workers) as executor:
        # Each comparison key requires both prepared stages to be complete.
        for _ in executor.map(import_species, names):
            pass
        for _ in executor.map(import_comparison, plan['synteny_jobs']):
            pass


def eligible(context):
    return not set(context.get('problems', ())) - POST


def reset_admission(model):
    """Clear the derived decisions from one privately decoded replay record."""
    for key in MUTABLE & model.keys():
        del model[key]
    model['problems'] = sorted(set(model.get('problems', ())) - POST)


def read_retained(root, plan, name, previous_worker, receipt_sha, batch, history):
    r = _r()
    retained = r.read_retained_coding_paths(previous_worker, receipt_sha, verification=batch, history_audit=history)
    extra = plan['request']['admission_cache']['annotation_history']
    if extra is None:
        return retained
    parent = Path(extra['root']) / 'rescued' / name
    expected = {str(Path(extra['root']) / 'plan.json'): extra['plan_sha256'],
                str(parent / 'receipt.json'): extra['worker_receipts'][name]}
    if batch.read(expected) != expected:
        raise ValueError('Separately bound annotation history changed')
    producer = json.loads((Path(extra['root']) / 'plan.json').read_text())
    before, current = producer['request'], plan['request']
    a, b = before['sources'][name], current['sources'][name]
    if before['files'][a['genome']] != current['files'][b['genome']] or a['genetic_code'] != b['genetic_code']:
        raise ValueError('Separately bound annotation genome/code differs')
    already = [row for row in history if row.get('status') == 'verified'
               and Path(row['directory']).resolve() == parent.resolve()]
    if already:
        if any(row['receipt_sha256'] != extra['worker_receipts'][name] for row in already):
            raise ValueError('Annotation history branch has conflicting identities')
        return retained
    inherited = r.read_retained_coding_paths(parent, extra['worker_receipts'][name], verification=batch,
                                             history_audit=history, _ancestors=(previous_worker.resolve(),))
    for shape, source in inherited.items():
        if shape in retained and retained[shape]['sequence_sha256'] != source['sequence_sha256']:
            raise ValueError('Previous annotations disagree on genomic CDS sequence')
        retained.setdefault(shape, source)
    batch.check()
    return retained


def _diagnostics():
    try:
        import rescue_diagnostics
    except ImportError:
        from . import rescue_diagnostics
    return rescue_diagnostics


def _rewrite_table(source, destination, updates, appended, make_row, count, *, allow_tail=False):
    import csv
    diagnostic = _diagnostics()
    with diagnostic.text_open(source, 'r') as inp, diagnostic.text_open(destination, 'x') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(next(csv.reader(inp, delimiter='\t')))
        field_limit = csv.field_size_limit()
        total = 0
        inserted = False
        for ordinal, line in enumerate(inp):
            if ordinal == count:
                writer.writerows(make_row(m) for m in appended)
                inserted = True
            # Unchanged unquoted records already use the writer's encoding.
            # The CSV reader still handles quoted multiline fields, changed
            # ordinals and records that could exceed its field-size limit.
            if ordinal in updates or '"' in line or len(line) > field_limit:
                row = next(csv.reader(chain((line,), inp), delimiter='\t'))
                if ordinal in updates:
                    if row[0] != updates[ordinal]['query']:
                        raise ValueError('Admission audit order changed')
                    row = make_row(updates[ordinal])
                writer.writerow(row)
            else:
                out.write(line if line.endswith('\n') and not line.endswith('\r\n') else line.rstrip('\r\n') + '\n')
            total += 1
        if total < count or (not allow_tail and total != count):
            raise ValueError('Admission audit/model count differs')
        if not inserted:
            writer.writerows(make_row(m) for m in appended)


def rescue(root, plan, name, cpus, *, dependencies, parser_proof=None):
    r = _r()
    from gene_model_catalog import indexed_genome
    from input_generation_array_state import FreshDigestBatch
    previous, prior = previous_context(root, plan)
    source, params = plan['request']['sources'][name], r.parameters_for(plan['request'], name)
    old_worker = previous / 'rescued' / name
    frozen = plan['request']['admission_cache']['species'][name]
    if r.digest(old_worker / 'receipt.json') != frozen['receipt_sha256']:
        raise ValueError('Admission worker generation changed')
    old_receipt, observed_sha = store._receipt(old_worker)
    r.require_same_key(frozen['receipt_sha256'], observed_sha)
    r.require_same_key(old_receipt['key'], r.rescue_key(previous, prior, name, dependency_snapshot=dependencies))
    raw_key = store.frozen_model_store_key(old_worker)
    batch = FreshDigestBatch()
    source_proof = r.RescueSourceBatch(plan)
    expected = {str(old_worker / member): sha for member, sha in old_receipt['files'].items()}
    expected[str(old_worker / 'receipt.json')] = frozen['receipt_sha256']
    expected.update(plan['request']['admission_cache']['contract']['source_files'])
    def current_key():
        return r.rescue_key(root, plan, name, dependency_snapshot=dependencies)

    key = current_key()
    native_extension = plan['request']['admission_cache']['contract'].get('scope') == 'native_genomewide_extension'
    score_checkpoint = root / 'oriongeno_scores' / f'{name}.sqlite3' if native_extension else None
    expected[str(previous / 'plan.json')] = plan['request']['admission_cache']['plan_sha256']
    expected[str(root / 'plan.json')] = key['plan']

    def publication_guard():
        batch.check()
        dependencies.check_all()
        source_proof.check()

    def guard():
        publication_guard()
        r.require_same_key(key, current_key())
        store._check_key(old_worker, raw_key, 'models')
        r.verify_sources(plan, [name], ['genome', 'fasta', 'gff'], verification=source_proof)

    def build(tmp):
        started = time.perf_counter()
        if batch.read(expected) != expected:
            raise ValueError('Admission worker is incomplete or corrupted')
        history = []
        retained = read_retained(root, plan, name, old_worker, frozen['receipt_sha256'], batch, history)
        manifest, manifest_sha = store._manifest(old_worker / 'model_store')
        r.require_same_key(raw_key['manifest_sha256'], manifest_sha)
        counts = {'raw_records': manifest['counts']['models']}
        current = dict(store.iter_model_items(old_worker, context_filter=eligible, frozen_key=raw_key,
                                              verification=batch, scan_workers=min(cpus, 8)))
        for ordinal, primary in store._iter(old_worker, 'accepted', verification=batch, with_ordinals=True):
            if ordinal not in current or store._json(current[ordinal]) != store._json(primary):
                raise ValueError('Prior primary is not an eligible, identical raw candidate')
        fingerprints = {i: hashlib.sha256(store._json(m)).digest() for i, m in current.items()}
        partials = {i: copy.deepcopy(m.get('partial_evidence')) for i, m in current.items()}
        # Each decoded row is independent. Its fingerprint and partial
        # evidence above preserve the pre-admission values for comparison.
        diagnostic = _diagnostics()
        summary = (json.loads((old_worker / diagnostic.SUMMARY).read_text())
                   if diagnostic.SUMMARY in old_receipt['files'] else None)
        audit_path = diagnostic.legacy_table(old_worker, 'audit.tsv')
        quality_path = diagnostic.legacy_table(old_worker, 'quality_flags.tsv')
        if summary is None:
            if (audit_path is None or quality_path is None
                    or not {audit_path.name, quality_path.name} <= old_receipt['files'].keys()):
                raise ValueError('Admission producer lacks diagnostics covered by its receipt')
            if plan['request']['admission_cache'].get('compact_diagnostics'):
                summary = diagnostic.summarize_legacy(audit_path, quality_path, tmp, counts['raw_records'])
        prior_diagnostics = diagnostic.summarize(current.values()) if summary is not None else None
        for model in current.values():
            reset_admission(model)
        if any(m.get('evidence', {}).get(engine) and not plan['request'].get(engine)
               for m in current.values() for engine in ('annevo', 'oriongeno')):
            raise ValueError('Native evidence is not enabled by its frozen producer plan')
        counts['admission_rechecked'] = len(current)
        counts['unchanged_strict_rejections'] = counts['raw_records'] - len(current)
        with r.open_text(Path(source['gff'])) as handle:
            existing = r.original_ownership(handle, r.attributes)
        ownership = r.OwnershipIndex(existing)
        proteins = {donor: {i: s for i, _, s in r.fasta_records(root / 'prepared' / donor / 'genes.pep')}
                    for donor in [name, *plan['donors'][name]]}
        native_audit = None
        with indexed_genome(source['genome']) as genome:
            extra, historical = r.revalidate_retained_coding_paths(retained, current.values(), genome,
                                                                  source['genetic_code'], params, proteins, name)
            models = [*current.values(), *extra]
            for model in models:
                r.check_interval(model)
            if native_extension:
                import rescue_native_genomewide as native
                import rescue_native_genomewide_reuse
                search = partial(native.run_verified_protein_search, root, key, plan['request']['oriongeno'], name, guard)
                additions, native_audit = rescue_native_genomewide_reuse.fresh_candidates(
                    plan, name, proteins, genome, ownership, params, tmp, cpus, models, parser_proof=parser_proof,
                    search=search, score_checkpoint=score_checkpoint, score_checkpoint_key=key)
                extra.extend(additions)
                models.extend(additions)
            r.rescue_rrna.classify(plan['request'].get('rrna'), models, tmp / 'rrna_candidates.tsv', cpus=cpus)
            placement = r.reassess_unanchored_models(models, params['unanchored_min_species'],
                                                     ownership=ownership)
            short_audit = []
            r.consolidate(models, existing, name, plan.get('nearest_references', {}).get(name, ()),
                          retained_paths=retained, params=params, short_audit=short_audit)
            r.short_cds.write(tmp, short_audit)
            for model in models:
                if model['status'] in {'accepted', 'accepted_alternative_path'}:
                    fresh = r.validate_model(model, genome, source['genetic_code'], params)
                    if fresh['problems'] or fresh['cds'] != model['cds'] or fresh['sequence'] != model['sequence']:
                        raise ValueError('Admitted historical CDS failed fresh genomic QC')
                model['quality_evidence'] = r.model_quality(model, source['genetic_code'])
            architecture_counts = defaultdict(int)
            targets = [*r.verify_model_repair_targets(plan).get(name, []),
                       *r.automatic_model_repair_targets(root, plan, name, proteins, params, architecture_counts)]
            targeted = replay_repair_targets(r, old_worker, old_receipt['files'], tmp, targets, existing,
                                             ownership, proteins, genome, source['genetic_code'], params, cpus,
                                             counts=architecture_counts)
            r.rescue_rrna.classify(plan['request'].get('rrna'), targeted, tmp / 'rrna_targeted.tsv', cpus=cpus)
            r.publish_projections(tmp, models, targeted, ownership, name, genome, source, params,
                                  proteins, architecture_counts)
            r.verify_model_repair_targets(plan)
        if native_audit is not None:
            import rescue_native_genomewide
            rescue_native_genomewide.finish_audit(native_audit, models)
            r.atomic_json(tmp / 'oriongeno_genomewide.json', native_audit)
        if any(m.get('partial_evidence') != partials[i] for i, m in current.items()):
            raise ValueError('Admission replay changed partial evidence')
        revisions = {}
        for m in models:
            if len(m.get('revision_owner_ids', [])) == 1 and not set(m['problems']) - {'overlap_existing_annotation'}:
                shape = (*r.coding_shape(m), m['revision_owner_ids'][0])
                evidence = {**m['evidence'], 'alignment': {'coverage': m['coverage'], 'identity': m['identity'],
                                                          'problems': list(m['problems'])}}
                revisions.setdefault(shape, {**m, 'support': []})['support'].append(evidence)
        changed = {i: m for i, m in current.items() if hashlib.sha256(store._json(m)).digest() != fingerprints[i]}
        writing_started = time.perf_counter()
        manifest = patch_model_store(old_worker, tmp, changed, appended=extra,
                                     revisions=revisions.values(), frozen_key=raw_key,
                                     append_partial_evidence=native_audit is not None,
                                     publication_workers=min(cpus, 4))
        model_store_seconds = time.perf_counter() - writing_started
        # Copy every other receipt member without truncating a shared inode.
        mutable = {r.short_cds.AUDIT, 'audit.tsv', 'quality_flags.tsv', 'audit.tsv.gz', 'quality_flags.tsv.gz',
                   diagnostic.SUMMARY, 'search_inputs.json', 'placement_audit.json',
                   'split_model_candidates.json', 'model_repair_candidates.json', r.rescue_architecture.PUBLICATION,
                   'retained_path_revalidation.json', 'retained_annotation_sources.json', 'admission_replay.json'}
        if native_audit is not None:
            mutable.add('oriongeno_genomewide.json')
        if plan['request'].get('rrna'):
            mutable.update(p.name for p in tmp.glob('rrna_*'))
        sidecars = (store._member(old_worker, member) for member in old_receipt['files']
                    if not member.startswith('model_store/') and member not in mutable)

        def copy_sidecar(source_path):
            member = source_path.relative_to(old_worker).as_posix()
            target = tmp / member
            target.parent.mkdir(parents=True, exist_ok=True)
            with source_path.open('rb') as inp, target.open('xb') as out:
                shutil.copyfileobj(inp, out)
            actual = r.digest(target)
            if actual != old_receipt['files'][member]:
                raise ValueError('Admission sidecar changed during copying')
            return actual

        hash_paths(old_worker, sidecars, workers=min(cpus, 4), hash_function=copy_sidecar)

        if summary is not None:
            changed_diagnostics = diagnostic.summarize(chain(current.values(), extra))
            r.atomic_json(tmp / diagnostic.SUMMARY,
                          diagnostic.replace_counts(summary, prior_diagnostics, changed_diagnostics))
        else:
            _rewrite_table(audit_path, tmp / audit_path.name, current, extra, diagnostic.audit_row,
                           counts['raw_records'], allow_tail=True)
            _rewrite_table(quality_path, tmp / quality_path.name, current, extra, diagnostic.quality_row,
                           counts['raw_records'])
        if 'search_inputs.json' in old_receipt['files']:
            search = json.loads((old_worker / 'search_inputs.json').read_text())
        elif counts['raw_records'] == 0:
            # Ordinary no-window workers publish an empty store without search
            # sidecars. Their native extension starts a real search below.
            search = {'schema': 1, 'empty_producer_search': True,
                      'prepared_receipts': {n: None for n in [name, *plan['donors'][name]]}}
        else:
            raise ValueError('Nonempty admission producer lacks search input identities')
        search.update(plan_sha256=r.plan_digest(root, plan), prediction_cache=plan['request']['prediction_cache'],
                      prepared_receipts={n: r.digest(root / 'prepared' / n / 'receipt.json') for n in search['prepared_receipts']})
        r.atomic_json(tmp / 'search_inputs.json', search)
        r.atomic_json(tmp / 'placement_audit.json', placement)
        r.atomic_json(tmp / 'retained_path_revalidation.json', historical)
        r.atomic_json(tmp / 'retained_annotation_sources.json', history)
        r.atomic_json(tmp / 'admission_replay.json', {'schema': 1, 'contract': plan['request']['admission_cache']['contract'],
                      'source_worker': str(old_worker), 'source_receipt_sha256': frozen['receipt_sha256'],
                      'counts': dict(counts), 'changed_records': len(changed), 'appended_records': len(extra),
                      'published_counts': manifest['counts'], 'full_stream_verified': True,
                      'admitted_cds_freshly_validated': True, 'model_store_seconds': model_store_seconds,
                      'wall_seconds': time.perf_counter() - started})
    result = r.stage(root, Path('rescued') / name, key, build, guard, hash_workers=cpus,
                     publication_guard=publication_guard)
    if score_checkpoint is not None:
        score_checkpoint.unlink(missing_ok=True)
    return result
