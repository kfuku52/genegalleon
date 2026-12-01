import hashlib
import os
import sqlite3
import subprocess
import sys
from pathlib import Path

import pandas
import pytest

ROOT = Path(__file__).resolve().parents[2]
SUPPORT = ROOT / 'workflow/support'
sys.path.insert(0, str(SUPPORT))
import hgt_plot_inputs as index  # noqa: E402


def candidates(tmp_path):
    branch = tmp_path / 'branch.tsv'
    gene = tmp_path / 'gene.tsv'
    branch.write_text('orthogroup\tbranch_id\tcandidate_gene_count\toptional\n'
                      'OG1\t1\t2\t001\nOG2\t3\t1\tlate-text\n')
    gene.write_text('orthogroup\tgene_id\tgene_taxon\tcandidate_branch_count\tintron_supported\n'
                    'OG1\ta\tZ species\t1\tTrue\nOG2\tb\tNA\t2\t\n'
                    'OG1\tc\tA species\t3\tFalse\n')
    return branch, gene


@pytest.mark.parametrize('outcome', ['ready', 'missing-ggimage', 'failed'])
def test_parallel_render_setup_runs_once_and_shares_its_outcome(tmp_path, monkeypatch, outcome):
    from concurrent.futures import ThreadPoolExecutor

    branch, gene = candidates(tmp_path)
    runtime, db = tmp_path / 'runtime', tmp_path / 'index.db'
    runtime.mkdir()
    commands = []

    def run(argv, **kwargs):
        commands.append(argv[0])
        if argv[0] == 'R' and outcome == 'failed':
            raise subprocess.CalledProcessError(1, argv)
        return subprocess.CompletedProcess(argv, int(outcome == 'missing-ggimage'))

    monkeypatch.setattr(index.subprocess, 'run', run)
    with ThreadPoolExecutor(max_workers=2) as pool:
        workers = [pool.submit(index.prepare_renderer, runtime, db, branch, gene, True) for _ in range(2)]
        for worker in workers:
            if outcome == 'failed':
                with pytest.raises((subprocess.CalledProcessError, RuntimeError)):
                    worker.result()
            else:
                worker.result()
    assert commands == (['Rscript'] if outcome == 'missing-ggimage' else ['Rscript', 'R'])
    assert (runtime / outcome).is_file()
    assert db.exists() == (outcome == 'ready')


def test_family_frames_preserve_whole_table_types_rows_and_prefixes(tmp_path):
    branch, gene = candidates(tmp_path)
    db = tmp_path / 'index.db'
    index.prepare(db, branch, gene)
    for family, prefix in [('OG1', 'A_species_'), ('OG2', 'NA_'), ('missing', '')]:
        actual = index.read_family(db, branch, gene, family)
        for frame, path in zip(actual[:2], [branch, gene], strict=True):
            expected = pandas.read_csv(path, sep='\t', low_memory=False)
            expected = expected.loc[expected.orthogroup.astype(str) == family]
            pandas.testing.assert_frame_equal(frame, expected)
        assert actual[2] == prefix


def test_unchanged_index_reuse_does_not_parse_candidate_tables(tmp_path, monkeypatch):
    branch, gene = candidates(tmp_path)
    db = tmp_path / 'index.db'
    index.prepare(db, branch, gene)
    before = db.read_bytes()
    def reject(*args, **kwargs):
        raise AssertionError('whole candidate TSV reparsed during warm reuse')
    monkeypatch.setattr(index.pandas, 'read_csv', reject)
    index.prepare(db, branch, gene)
    assert db.read_bytes() == before
    assert len(index.read_family(db, branch, gene, 'OG1')[0]) == 1


def test_same_size_source_replacement_rejects_old_index_then_rebuilds(tmp_path):
    branch, gene = candidates(tmp_path)
    db = tmp_path / 'index.db'
    index.prepare(db, branch, gene)
    before = gene.stat()
    gene.write_text(gene.read_text().replace('Z species', 'B species'))
    os.utime(gene, ns=(before.st_atime_ns, before.st_mtime_ns))
    with pytest.raises(ValueError, match='changed since index'):
        index.read_family(db, branch, gene, 'OG1')
    index.prepare(db, branch, gene)
    assert 'B species' in index.read_family(db, branch, gene, 'OG1')[1].gene_taxon.tolist()


@pytest.mark.parametrize('coarse_field', [3, 4])
def test_coarse_metadata_cannot_hide_a_same_size_content_change(tmp_path, monkeypatch, coarse_field):
    branch, gene = candidates(tmp_path)
    original = index.signature
    fixed = {}
    for path in (branch, gene):
        value = original(path)
        value[coarse_field] = value[coarse_field] // 1_000_000_000 * 1_000_000_000
        fixed[str(path.absolute())] = value
    def coarse(path):
        value = original(path)
        if str(Path(path).absolute()) in fixed:
            value[3:] = fixed[str(Path(path).absolute())][3:]
        return value
    monkeypatch.setattr(index, 'signature', coarse)
    db = tmp_path / 'index.db'
    index.prepare(db, branch, gene)
    before = db.read_bytes()
    gene.write_text(gene.read_text().replace('Z species', 'B species'))
    with pytest.raises(ValueError, match='changed since index'):
        index.read_family(db, branch, gene, 'OG1')
    assert db.read_bytes() == before
    index.prepare(db, branch, gene)
    assert 'B species' in index.read_family(db, branch, gene, 'OG1')[1].gene_taxon.tolist()


def test_corrupt_spool_payload_is_rejected_before_deserialization(tmp_path):
    branch, gene = candidates(tmp_path)
    db = tmp_path / 'index.db'
    index.prepare(db, branch, gene)
    with sqlite3.connect(db) as connection:
        connection.execute("UPDATE frames SET payload=? WHERE family='OG1'", (b'not-json',))
    with pytest.raises(ValueError, match='Corrupt private'):
        index.read_family(db, branch, gene, 'OG1')


def test_invalid_input_cannot_replace_an_existing_index(tmp_path):
    branch, gene = candidates(tmp_path)
    db = tmp_path / 'index.db'
    index.prepare(db, branch, gene)
    before = hashlib.sha256(db.read_bytes()).hexdigest()
    branch.write_text('wrong\tcolumns\n1\t2\n')
    with pytest.raises(ValueError, match='orthogroup column'):
        index.prepare(db, branch, gene)
    assert hashlib.sha256(db.read_bytes()).hexdigest() == before
    link = tmp_path / 'unsafe.tsv'
    link.symlink_to(gene)
    with pytest.raises(ValueError, match='owned regular'):
        index.prepare(db, branch, link)


def test_indexed_annotation_matches_original_cli_bytes(tmp_path):
    branch, gene = candidates(tmp_path)
    db = tmp_path / 'index.db'
    index.prepare(db, branch, gene)
    source = tmp_path / 'stat.tsv'
    source.write_text('branch_id\tnode_name\tso_event\n1\ta\tL\n2\tc\tL\n')
    args = [sys.executable, str(SUPPORT / 'annotate_hgt_tree_plot.py'), '--stat_branch', str(source),
            '--branch_tsv', str(branch), '--gene_tsv', str(gene), '--orthogroup', 'OG1']
    original, indexed = tmp_path / 'original.tsv', tmp_path / 'indexed.tsv'
    subprocess.run([*args, '--outfile', str(original)], check=True, capture_output=True)
    prefix = tmp_path / 'prefix.txt'
    subprocess.run([*args, '--candidate_index', str(db), '--ortholog_prefix_out', str(prefix),
                    '--outfile', str(indexed)], check=True, capture_output=True)
    assert indexed.read_bytes() == original.read_bytes()
    assert prefix.read_text() == 'A_species_\n'


def shell_functions():
    source = (ROOT / 'workflow/core/gg_hgt_core.sh').read_text()
    start = source.index('hgt_plot_worker_limit() {')
    return source[start:source.index('\nif [[', start)]


@pytest.mark.parametrize('cpus,memory,requested,expected', [(4, 60, 'auto', 4), (16, 60, 'auto', 7),
    (8, 16, 'auto', 2), (4, 60, '2', 2), (1, 4, 'auto', 1)])
def test_worker_limit_respects_cpus_and_memory(cpus, memory, requested, expected):
    result = subprocess.run(['bash', '-c', shell_functions() + '\nhgt_plot_worker_limit'],
        env={**os.environ, 'GG_TASK_CPUS': str(cpus), 'GG_MEM_TOOL_GB': str(memory),
             'hgt_plot_workers': requested}, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == str(expected)


@pytest.mark.parametrize('requested', ['0', '-1', 'five', '5', '01'])
def test_worker_limit_rejects_invalid_or_overallocated_settings(requested):
    result = subprocess.run(['bash', '-c', shell_functions() + '\nhgt_plot_worker_limit'],
        env={**os.environ, 'GG_TASK_CPUS': '4', 'GG_MEM_TOOL_GB': '60', 'hgt_plot_workers': requested},
        capture_output=True, text=True)
    assert result.returncode != 0


def test_parallel_pool_reaps_failures_and_does_not_serialize_fast_workers(tmp_path):
    source = (ROOT / 'workflow/core/gg_hgt_core.sh').read_text()
    start = source.index('  hgt_plot_pids=()\n')
    end = source.index('\nfi\n\nhgt_cleanup_materialization_run', start)
    pool = source[start:end]
    script = shell_functions() + '''
hgt_plot_family() { echo "$1" >> "$RESULT"; [[ "$1" != bad ]] || return 1; sleep 0.15; }
hgt_plot_runtime=${RESULT%/*}
hgt_materialization_run_dir=$hgt_plot_runtime
hgt_plot_limit=3
hgt_orthogroups=(bad two three four five six seven eight nine ten eleven twelve last)
''' + pool
    result = subprocess.run(['bash', '-c', script], env={**os.environ, 'RESULT': str(tmp_path / 'done')},
                            capture_output=True, text=True, timeout=10)
    assert result.returncode != 0
    done = (tmp_path / 'done').read_text().splitlines()
    assert {'bad', 'five', 'eight'}.issubset(done)
    assert len(done) == len(set(done))
    assert 'last' not in done and 'two' not in done


@pytest.mark.parametrize('receipt', ['partial', 'mismatched', 'empty_table'])
def test_worker_publishes_only_successful_family_receipts(tmp_path, receipt):
    core = (ROOT / 'workflow/core/gg_hgt_core.sh').read_text()
    batch = core[core.index('hgt_plot_batch()'):core.index('hgt_finish_plot_worker()')]
    rscript = tmp_path / 'Rscript'
    rscript.write_text("""#!/usr/bin/env python
import json, os, sys
from pathlib import Path
plan = Path(sys.argv[2])
jobs = json.loads(plan.read_text())
rows = []
for job in jobs:
    Path(job['output']).write_bytes(b'%PDF-new')
    rows.append(dict(id=job['id'], output=job['output'], exit_code=int(job['id'] == 'bad'), size_bytes=8))
if os.environ['RECEIPT'] == 'mismatched':
    rows.reverse()
Path(str(plan) + '.results.json').write_text(json.dumps(dict(schema='genegalleon-plot-batch-result-v1', results=rows)))
sys.exit(1)
""")
    rscript.chmod(0o755)
    for family in ('good', 'bad'):
        (tmp_path / f'{family}_hgt_tree_plot.pdf').write_bytes(b'old PDF')
        (tmp_path / f'{family}_hgt_stat.branch.tsv').write_bytes(b'old table')
    script = batch + r"""
set -euo pipefail
hgt_materialization_run_dir=$PWD
hgt_plot_runtime=$PWD
hgt_offset=0
dir_hgt_tree_input=$PWD
dir_hgt_tree_plot=$PWD
hgt_plot_family() {
  local dir="$PWD/$1/render"
  mkdir -p "$dir"
  printf '%s\0' "--stat_branch=$dir/$1.tsv" > "$dir/args"
  printf '%s\0' "$1" > "$dir/provenance"
  printf table > "$dir/${1}_hgt_stat.branch.tsv"
  if [[ "$RECEIPT" == empty_table ]]; then : > "$dir/${1}_hgt_stat.branch.tsv"; fi
}
gg_artifact_record() { echo "$1" >> recorded; }
mv_out() { mv "$1" "$2"; }
hgt_cleanup_family_materialization() { :; }
hgt_plot_batch good bad
"""
    result = subprocess.run(['bash', '-c', script], cwd=tmp_path, capture_output=True, text=True,
                            env={**os.environ, 'gg_support_dir': str(SUPPORT), 'RECEIPT': receipt,
                                 'PATH': str(tmp_path) + os.pathsep + os.environ['PATH']})
    assert result.returncode != 0
    assert (tmp_path / 'bad_hgt_tree_plot.pdf').read_bytes() == b'old PDF'
    assert (tmp_path / 'bad_hgt_stat.branch.tsv').read_bytes() == b'old table'
    if receipt == 'partial':
        assert (tmp_path / 'good_hgt_tree_plot.pdf').read_bytes() == b'%PDF-new'
        assert (tmp_path / 'good_hgt_stat.branch.tsv').read_bytes() == b'table'
        assert (tmp_path / 'recorded').read_text() == 'good\n'
        assert (tmp_path / 'done.0').read_text().strip() == '1'
    else:
        assert (tmp_path / 'good_hgt_tree_plot.pdf').read_bytes() == b'old PDF'
        assert (tmp_path / 'good_hgt_stat.branch.tsv').read_bytes() == b'old table'
        assert not (tmp_path / 'recorded').exists()
        assert (tmp_path / 'done.0').read_text().strip() == '0'


def test_typed_index_roundtrip_retains_nonfinite_signs_and_object_boolean_nulls():
    import numpy
    frame = pandas.DataFrame({'floating': [numpy.inf, -numpy.inf, -0.0, numpy.nan],
                              'mixed': pandas.Series([True, False, numpy.nan, True], dtype=object),
                              'integer': [2**60, 2**60 + 1, 2**60 + 2, 2**60 + 3]})
    actual = index.decode_frame(index.encode_frame(frame))
    pandas.testing.assert_frame_equal(actual, frame)
    assert numpy.signbit(actual.floating.iloc[2])
