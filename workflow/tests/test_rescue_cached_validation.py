"""Actual spawned genomic replay must match the serial decision path exactly."""
import copy
from concurrent.futures import ThreadPoolExecutor
from threading import Event

import pytest
from Bio.Seq import Seq

from workflow.support import rescue_cached_validation as parallel
from workflow.support import rescue_gene_models as rescue
from workflow.support.gene_model_catalog import indexed_genome


def fixture(tmp_path, count):
    sequences = {'complete':'ATGAAATAA', 'stop':'ATGTGATAA', 'partial':'ATGAAA',
                 'minus':str(Seq('ATGAAATAA').reverse_complement()), 'splice':'ATGATAAAAGAAATAA'}
    path = tmp_path/'genome.fa'
    path.write_text(''.join('>'+name+'\n'+dna+'\n' for name,dna in sequences.items()))
    rows = []
    for i in range(count):
        seqid = list(sequences)[i % len(sequences)]
        row = dict(query='q'+str(i), seqid=seqid, strand='-' if seqid == 'minus' else '+',
            cds=[[0,len(sequences[seqid]),0]] if seqid != 'splice' else [[0,3,0],[10,16,0]],
            frameshift=i % 13 == 0, coverage=.6 if i % 7 == 0 else 1., identity=.8,
            search='genome_fallback', evidence={'target':'Target','donor':'Donor','query':'p','genome_only':True},
            unknown={'record':i,'nested':[i,{'preserve':True}]})
        rows.append(row)
    return path,rows


def evaluate(path, rows, cpus, code=1):
    arguments = ['plan', *[value for key in ('cds-dir','gff-dir','genome-dir','busco-dir','tree','output')
                          for value in ('--'+key, str(path.parent/key))]]
    defaults = rescue.parser().parse_args(arguments)
    params = {key:getattr(defaults,key) for key in rescue.PARAMETERS}
    proteins = {'Donor':{'p':'MK'}}
    audit = {}
    with indexed_genome(path) as genome:
        memo = rescue.RawValidationMemo(rescue.validate_model,genome,code,params,
                                        candidate_homology=rescue.homology_problems)
        def serial(model):
            return parallel.checked_prediction(model,memo,genome,code,params,'MK',engine=rescue)
        result = list(parallel.validate_cached(iter(rows),genome,code,params,proteins,cpus,serial,audit))
        assert genome.fetch('complete',0,9)=='ATGAAATAA'
    return result,audit


@pytest.mark.parametrize('code',[1,2])
def test_spawn_preserves_full_records_order_genetic_code_and_rejections(tmp_path,code):
    path,rows=fixture(tmp_path,577)
    original=copy.deepcopy(rows)
    serial,_=evaluate(path,copy.deepcopy(rows),1,code)
    spawned,audit=evaluate(path,rows,2,code)
    assert spawned==serial
    assert rows==original
    assert [r['query'] for r in spawned]==['q'+str(i) for i in range(577)]
    assert all(r['raw_prediction']['cds']==original[i]['cds'] for i,r in enumerate(spawned))
    assert audit['records']==577 and audit['workers']==2 and audit['max_pending_batches']<=4
    assert audit['worker_memo_counts']['calls']==577
    assert 'unanchored_genome_search' in spawned[1]['problems']
    spawned[0]['unknown']['nested'].append('changed')
    assert rows==original


def test_spawn_reuses_original_candidate_evidence_across_batches(tmp_path):
    path, rows = fixture(tmp_path, 577)
    evidence = {
        **rows[0]['evidence'], 'support': {'left': ['target', 'donor'], 'right': ['target2', 'donor2']},
    }
    for row in rows:
        row['evidence'] = evidence
    serial, _ = evaluate(path, rows, 1)
    parallel_output, _ = evaluate(path, rows, 2)
    assert parallel_output == serial
    for row, expected in zip(parallel_output, serial, strict=True):
        if expected['evidence'] == evidence:
            assert row['evidence'] is evidence
        assert row['raw_prediction']['evidence'] == evidence
        assert row['raw_prediction']['evidence'] is not evidence


def test_retained_cds_pool_shares_bytes_without_changing_records():
    cds = b"ATGGAATAA" * 200
    rows = [{"sequence": cds.decode(), "evidence": {"donor": str(i)}} for i in range(3)]
    rows[1]["sequence"] = "T" + rows[1]["sequence"][1:]
    expected = copy.deepcopy(rows)
    assert rows[0]["sequence"] is not rows[2]["sequence"]

    shared = list(parallel.share_validated_sequences(iter(rows)))

    assert shared == expected
    assert shared[0]["sequence"] is shared[2]["sequence"]
    assert shared[0]["evidence"] is not shared[2]["evidence"]


def test_small_replay_keeps_in_process_callback_without_opening_genome_or_pool():
    rows=[{'q':i} for i in range(20)]
    seen=[]
    def serial(model):
        seen.append(model['q'])
        return {'same':model['q']}
    audit={}
    result=list(parallel.validate_cached(iter(rows),None,1,{},None,8,serial,audit))
    assert result==[{'same':i} for i in range(20)] and seen==list(range(20))
    assert audit['workers']==1 and audit['records']==20


def test_child_exception_is_not_suppressed_or_published_as_a_model(tmp_path):
    path,rows=fixture(tmp_path,513)
    rows[-1]['cds']=[[0,1000000,0]]
    for cpus in (1,2):
        with pytest.raises(ValueError,match='Predicted CDS outside genome'):
            evaluate(path,copy.deepcopy(rows),cpus)


@pytest.mark.parametrize('cpus',[0,-1,True,1.5])
def test_invalid_cpu_bound_is_rejected(cpus):
    with pytest.raises(ValueError,match='CPUs must be positive'):
        list(parallel.validate_cached(iter([]),None,1,{},None,cpus,lambda x:x,{}))


@pytest.mark.parametrize('shared_budget', [False, True])
def test_native_repairs_are_selectively_parallel_and_keep_evidence_aliases(tmp_path, shared_budget):
    path, rows = fixture(tmp_path, 277)
    arguments = ['plan', *[value for key in ('cds-dir', 'gff-dir', 'genome-dir', 'busco-dir', 'tree', 'output')
                          for value in ('--'+key, str(path.parent/key))]]
    defaults = rescue.parser().parse_args(arguments)
    params = {key: getattr(defaults, key) for key in rescue.PARAMETERS}
    proteins = {'Donor': {'p': 'MK'}}
    for model in rows:
        model['evidence']['oriongeno'] = {'native_transcript_id': model['query']}
    with indexed_genome(path) as genome:
        def memo():
            return rescue.RawValidationMemo(rescue.validate_model, genome, 1, params,
                                            candidate_homology=rescue.homology_problems)

        original_memo = memo()
        expected = [parallel.checked_prediction(row, original_memo, genome, 1, params, 'MK', engine=rescue)
                    for row in rows]
        audit = {}
        budget = parallel.NativeWorkerBudget(3, 1) if shared_budget else None
        busy = Event()
        finished = Event()

        def scoring_work():
            busy.set()
            assert finished.wait(10)

        with ThreadPoolExecutor(1) as scorer:
            future = scorer.submit(budget.score, scoring_work) if budget else None
            try:
                if future is not None:
                    assert busy.wait(5)
                observed = list(parallel.validate_native(iter(rows), genome, 1, params, proteins, 4, memo(), audit,
                                                        budget=budget))
            finally:
                finished.set()
            if future is not None:
                future.result()
                assert budget.available == 3 and budget.repairs == 0
    assert 0 < audit['offloaded'] < len(rows) and audit['workers'] == 1
    assert [output for _, output in observed] == expected
    for (raw, output), reference in zip(observed, expected, strict=True):
        assert (output['evidence'] is raw['evidence']) == (reference['evidence'] is raw['evidence'])
        assert output['raw_prediction']['evidence']['oriongeno'] is raw['evidence']['oriongeno']


def test_native_repair_uses_idle_scoring_slots_and_releases_failed_tasks():
    budget = parallel.NativeWorkerBudget(2, 1)
    active_repair = Event()
    release_repair = Event()

    def repair(_rows):
        active_repair.set()
        assert release_repair.wait(5)
        raise RuntimeError('repair failed')

    with ThreadPoolExecutor(1) as repair_pool:
        future = budget.submit_repair(repair_pool, repair, [])
        try:
            assert active_repair.wait(5)
            assert budget.score(lambda: budget.available) == 0
        finally:
            release_repair.set()
        with pytest.raises(RuntimeError, match='repair failed'):
            future.result(timeout=5)
    assert budget.available == 2 and budget.repairs == 0

    def fail():
        raise ValueError('scoring failed')

    with pytest.raises(ValueError, match='scoring failed'):
        budget.score(fail)
    assert budget.available == 2


def test_spawned_validation_workers_release_pipes_after_parent_sigkill():
    import os
    import signal
    import subprocess
    import sys

    # Use a separate session so a regression cannot strand test workers.
    script = """
import os, signal, time
from workflow.support.supervised_pool import supervised_pool
with supervised_pool(max_workers=1) as pool:
    print(pool.submit(os.getpid).result(), flush=True)
    pool.submit(time.sleep, 120)
    os.kill(os.getpid(), signal.SIGKILL)
"""
    process = subprocess.Popen([sys.executable, "-c", script], start_new_session=True,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try:
        stdout, stderr = process.communicate(timeout=20)
    except BaseException:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.communicate(timeout=10)
        raise
    assert process.returncode == -signal.SIGKILL, stderr
    assert int(stdout.strip()) != process.pid


@pytest.mark.parametrize("native", [False, True])
def test_deferred_predictions_match_in_memory_order_owners_and_payload(tmp_path, native, monkeypatch):
    import json
    import sys
    from contextlib import closing

    if not native:
        monkeypatch.setitem(sys.modules, "zstandard", None)

    existing = [{"seqid": "chr", "strand": "+", "start": 0, "end": 9, "gene_id": "g"}]
    ownership = rescue.OwnershipIndex(existing)
    source = []
    for i in range(417):
        model = dict(query=str(i), strand="+", seqid="chr", cds=[[0, 9, 0]],
                     sequence="ATGAAATAA", coverage=1., identity=1.,
                     evidence={"donor": "d", "query": "p", "genome_only": i % 17 == 0},
                     problems=["frameshift"] if i % 8 else [],
                     raw_prediction={"unknown": [i, "日本語"]},
                     terminal_completion={"status": "unchanged"})
        if i == 1:
            model["boundary_revalidation"] = {"status": "ambiguous", "attempts": []}
        if i == 2:
            model["problems"] = ["missing_start", "unanchored_genome_search"]
        if i == 3:
            model["problems"] = ["outside_expected_synteny_interval"]
        source.append(model)
    expected = rescue.consolidate(copy.deepcopy(source), existing, "target")
    audits = rescue.CandidateAuditStore()
    with closing(rescue.DeferredPredictions(tmp_path, native=native)) as spool:
        retained = []
        for group in (source[:45], source[45:]):
            spool.extend(retained, group, audits)
        assert spool.count > 256
        assert "1" not in spool.detected and "3" not in spool.detected
        assert ("2" in spool.detected) == (not native)
        assert ("17" in spool.detected) == (not native)
        assert spool.count + len(retained) == len(expected)
        rescue.consolidate(retained, existing, "target")
        for _ in range(2):  # diagnostic and publication passes
            result = [audits.restore_model(row.copy()) for row in spool.merge(iter(retained), ownership)]
            assert json.dumps(result) == json.dumps(expected)
    assert not list(tmp_path.iterdir())


def test_parallel_rebuilds_raw_paf_and_independent_blocks_from_current_record(tmp_path):
    path, rows = fixture(tmp_path, 525)
    for i, row in enumerate(rows):
        row.update(paf=f"native_{i}\t" + "AT" * 1024, query_start=i, query_end=i + 2)
    expected, _ = evaluate(path, rows, 1)
    observed, _ = evaluate(path, rows, 2)
    assert observed == expected
    for data, source in zip(observed, rows, strict=True):
        assert data["raw_prediction"]["paf"] == data["paf"] == source["paf"]
        assert data["raw_prediction"]["cds"][0] is not data["cds"][0]
        assert data["raw_prediction"]["cds"][0] is not source["cds"][0]


def test_genomic_routing_keeps_matching_loci_together_and_caps_repeats():
    models = [dict(cds=[[i, i + 3, 0]], query=str(i), seqid='s') for i in range(40)]
    others = [dict(model, query='other', coverage=.4) for model in models]
    lanes = parallel._partition(models + others, 4)
    assigned = {i: lane for lane, batch in enumerate(lanes) for i in batch}
    assert sorted(assigned) == list(range(80))
    assert all(assigned[i] == assigned[i + 40] for i in range(40))
    hot = parallel._partition([models[0]] * 256, 4)
    assert [len(group) for group in hot] == [64] * 4
    assert sorted(i for batch in hot for i in batch) == list(range(256))
