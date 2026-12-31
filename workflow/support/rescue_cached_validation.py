"""Ordered, bounded CPU parallelism for pristine cached predictor validation.

Every record still uses the same genomic, terminal and boundary checks. Only
read-only indexed genome handles and local validation memos live in workers.
"""
import os
import time
from collections import deque
from contextlib import ExitStack
from functools import lru_cache
from itertools import batched, chain, islice
from threading import Condition

if __package__:
    from .supervised_pool import supervised_pool
else:
    from supervised_pool import supervised_pool


def _r():
    try:
        import rescue_gene_models
    except ImportError:
        from . import rescue_gene_models
    return rescue_gene_models


def _raw_prediction(model, fields):
    raw = {key: model[key] for key in fields if key in model}
    raw['cds'] = [list(block) for block in model['cds']]
    raw['evidence'] = dict(model['evidence'])
    return raw


def checked_prediction(model, memo, genome, code, params, protein, *, engine=None, defer_raw=False):
    r = engine or _r()
    raw = None if defer_raw else _raw_prediction(model, r.RAW_FIELDS)
    checked = memo.validate(model)
    checked = r.complete_terminals(checked, genome, code, params, protein, r.validate_model)
    checked = r.revalidate_boundaries(checked, genome, code, params, protein, r.validate_model)
    checked['problems'] = sorted(set(checked['problems']) | set(
        model.get('annevo_problems', []) + model.get('oriongeno_problems', [])))
    checked['raw_prediction'] = raw
    return r.check_interval(checked)


_CONTEXT = None


def _initialise(genome_path, code, params):
    global _CONTEXT
    import pysam
    r = _r()
    genome = r.GapCachedGenome(pysam.FastaFile(genome_path))
    memo = r.RawValidationMemo(r.validate_model, genome, code, params,
                               candidate_homology=r.homology_problems)
    _CONTEXT = genome, code, params, memo


def _batch(rows):
    genome, code, params, memo = _CONTEXT
    results = []
    for model, protein in rows:
        result = checked_prediction(model, memo, genome, code, params, protein, defer_raw=True)
        # The caller already owns this evidence. Returning it over IPC would
        # create a separate copy for each batch, held until rescue publication.
        evidence = model['evidence']
        if result['evidence'] == evidence:
            del result['evidence']
        # The frozen input stays alive in the parent. Avoid pickling a second
        # exon chain and the original (often long) PAF text back to it.
        if type(model.get('paf')) is str and result.get('paf') is model['paf']:
            result['paf'] = Ellipsis
        results.append(result)
    return results, os.getpid(), memo.diagnostics()


def share_validated_sequences(models):
    """Share exact CDS strings across batches while retaining every model and its provenance."""
    @lru_cache(maxsize=32768)
    def shared(sequence):
        return sequence

    for model in models:
        model["sequence"] = shared(model["sequence"])
        yield model


def _partition(models, workers):
    """Prefer one worker per genomic structure without stranding a worker on a repeat."""
    groups = [[] for _ in range(workers)]
    for i, model in enumerate(models):
        # A routing hint, never a validation key. The receiving worker still
        # verifies every typed block and recomputes donor-specific checks.
        try:
            cds = model['cds']
            lane = hash((cds[0][0], cds[0][1], cds[-1][0], cds[-1][1], len(cds))) % workers
        except (KeyError, IndexError, TypeError):
            lane = i % workers
        if len(groups[lane]) >= 64:
            lane = min(range(workers), key=lambda n: len(groups[n]))
        groups[lane].append(i)
    return groups


def _affine_validation(models, genome, code, params, proteins, workers, audit, snapshots):
    """Limit outstanding records to two 64-record batches per worker."""
    fields = _r().RAW_FIELDS
    pending = deque()

    def consume(item):
        batch, pieces = item
        ordered = [None] * len(batch)
        for indexes, future in pieces:
            results, pid, stats = future.result()
            if len(results) != len(indexes):
                raise ValueError('Cached prediction validation batch changed record count')
            snapshots[pid] = stats
            for i, result in zip(indexes, results, strict=True):
                ordered[i] = result
        for result, model in zip(ordered, batch, strict=True):
            if 'evidence' not in result:
                result['evidence'] = model['evidence']
            if result.get('paf') is Ellipsis and type(model.get('paf')) is str:
                result['paf'] = model['paf']
            result['raw_prediction'] = _raw_prediction(model, fields)
            yield result
            audit['records'] += 1

    with ExitStack() as stack:
        pools = [stack.enter_context(supervised_pool(
            max_workers=1, initializer=_initialise, initargs=(os.fsdecode(genome.filename), code, params),
        )) for _ in range(workers)]
        while batch := list(islice(models, workers * 64)):
            pieces = []
            for pool, indexes in zip(pools, _partition(batch, workers), strict=True):
                if not indexes:
                    continue
                rows = []
                for i in indexes:
                    model = batch[i]
                    evidence = model['evidence']
                    rows.append((model, proteins[evidence['donor']][evidence['query']]))
                pieces.append((indexes, pool.submit(_batch, rows)))
            pending.append((batch, pieces))
            audit['max_pending_batches'] = max(audit['max_pending_batches'], sum(len(job) for _, job in pending))
            if len(pending) >= 2:
                yield from consume(pending.popleft())
        while pending:
            yield from consume(pending.popleft())


def validate_cached(models, genome, code, params, proteins, cpus, serial, audit):
    """Yield in source order with at most two small pending batches per CPU.

    Small jobs retain the ordinary in-process path. Spawned workers open the
    parent's already staged/indexed genome read-only; no live Fasta/SQLite handle
    crosses the process boundary. Candidate donor proteins travel with the batch.
    """
    if type(cpus) is not int or cpus < 1:
        raise ValueError('Cached prediction validation CPUs must be positive')
    started = time.perf_counter()
    models = iter(models)
    initial = list(islice(models, 512)) if cpus > 1 else []
    audit.update(schema=1, records=0, workers=0, batch_size=64, max_pending_batches=0,
                 decisions='Unchanged genomic, homology, terminal, boundary and interval checks; original record order')
    if cpus == 1 or len(initial) < 512:
        audit['workers'] = 1
        for model in chain(initial, models):
            yield serial(model)
            audit['records'] += 1
        audit['wall_seconds'] = time.perf_counter() - started
        return
    workers = min(cpus, (len(initial) + 63) // 64)
    snapshots = {}
    audit['workers'] = workers
    yield from _affine_validation(chain(initial, models), genome, code, params, proteins, workers, audit, snapshots)
    fields = ('calls', 'hits', 'misses', 'bypasses', 'evictions', 'oversized', 'exceptions')
    audit['worker_memo_counts'] = {field: sum(value[field] for value in snapshots.values()) for field in fields}
    audit['worker_memo_peak_accounted_bytes_total'] = sum(value['peak_accounted_bytes'] for value in snapshots.values())
    audit['wall_seconds'] = time.perf_counter() - started


def native_validation_workers(cpus):
    """Bound child processes for donor-specific QC."""
    return min(2, (cpus - 1) // 3)


class NativeWorkerBudget:
    """Share all child CPU slots between exact scoring threads and repair jobs."""

    def __init__(self, slots, repair_workers):
        if type(slots) is not int or type(repair_workers) is not int or not 1 <= repair_workers <= slots:
            raise ValueError('Invalid shared native worker budget')
        self.slots = slots
        self.repair_workers = repair_workers
        self.available = slots
        self.repairs = 0
        self.waiting_repair = False
        self.condition = Condition()

    def score(self, function, *args):
        with self.condition:
            self.condition.wait_for(lambda: self.available and not (
                self.waiting_repair and self.repairs < self.repair_workers))
            self.available -= 1
        try:
            return function(*args)
        finally:
            with self.condition:
                self.available += 1
                self.condition.notify_all()

    def _finish_repair(self, _future=None):
        with self.condition:
            self.repairs -= 1
            self.available += 1
            self.condition.notify_all()

    def submit_repair(self, pool, function, rows):
        with self.condition:
            self.waiting_repair = True
            try:
                self.condition.wait_for(lambda: self.available and self.repairs < self.repair_workers)
                self.available -= 1
                self.repairs += 1
            finally:
                self.waiting_repair = False
                self.condition.notify_all()
        try:
            future = pool.submit(function, rows)
        except BaseException:
            self._finish_repair()
            raise
        future.add_done_callback(self._finish_repair)
        return future


def native_worker_allocation(cpus):
    """Use the shared budget on the thread-based SIMD path."""
    if __package__:
        from .rescue_alignment_kernel import compiled_kernel
    else:
        from rescue_alignment_kernel import compiled_kernel

    repairs = native_validation_workers(cpus)
    if not repairs:
        return cpus, None
    if compiled_kernel() is None:
        return max(1, cpus - repairs - 1), None
    return cpus - 1, NativeWorkerBudget(cpus - 1, repairs)


class _StagedValidation:
    def __init__(self, checked):
        self.checked = checked

    def validate(self, _model):
        return self.checked


def _finish_native_batch(rows):
    genome, code, params, _memo = _CONTEXT
    results = []
    for raw, checked, protein in rows:
        output = checked_prediction(raw, _StagedValidation(checked), genome, code, params, protein)
        results.append((output, output['evidence'] is raw['evidence']))
    return results


def validate_native(models, genome, code, params, proteins, cpus, memo, audit, *, budget=None, repair_workers=None):
    """Share genomic memo hits in the parent and send only donor repair to workers."""
    if __package__:
        from . import rescue_boundary_revalidation, rescue_terminal_completion
    else:
        import rescue_boundary_revalidation
        import rescue_terminal_completion

    workers = native_validation_workers(cpus) if repair_workers is None else repair_workers
    if type(workers) is not int or not 0 <= workers < cpus or (budget and workers != budget.repair_workers):
        raise ValueError('Invalid native repair worker count')
    audit.update(workers=0, offloaded=0, shared_worker_budget=budget.slots if budget else None)
    pending = deque()
    started = time.perf_counter()

    def emit(rows, indexes, future):
        if future is not None:
            for index, (output, shared_evidence) in zip(indexes, future.result(), strict=True):
                raw, _previous = rows[index]
                evidence = raw['evidence']
                if shared_evidence:
                    output['evidence'] = evidence
                output['raw_prediction']['evidence'] = dict(evidence)
                rows[index] = raw, output
        yield from rows

    with ExitStack() as stack:
        executor = None
        for batch in batched(models, 128):
            rows, indexes, repair = [], [], []
            for model in batch:
                evidence = model['evidence']
                protein = proteins[evidence['donor']][evidence['query']]
                checked = memo.validate(model)
                problems = set(checked.get('problems', ()))
                offload = (workers and len(batch) == 128 and not checked.get('frameshift') and (
                    (problems & rescue_terminal_completion._TERMINAL_PROBLEMS
                     and not problems - rescue_terminal_completion._RECHECKABLE)
                    or (problems and not problems - rescue_boundary_revalidation._RECHECKABLE)))
                if offload:
                    indexes.append(len(rows))
                    repair.append((model, checked, protein))
                    rows.append((model, None))
                else:
                    output = checked_prediction(model, _StagedValidation(checked), genome, code, params, protein)
                    rows.append((model, output))
            future = None
            if repair:
                if executor is None:
                    executor = stack.enter_context(supervised_pool(
                        max_workers=workers, initializer=_initialise,
                        initargs=(os.fsdecode(genome.filename), code, params)))
                    audit['workers'] = workers
                audit['offloaded'] += len(repair)
                future = (executor.submit(_finish_native_batch, repair) if budget is None
                          else budget.submit_repair(executor, _finish_native_batch, repair))
            pending.append((rows, indexes, future))
            if len(pending) >= max(1, 2 * workers):
                yield from emit(*pending.popleft())
        while pending:
            yield from emit(*pending.popleft())
    audit['wall_seconds_including_scoring'] = time.perf_counter() - started
