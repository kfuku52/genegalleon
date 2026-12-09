"""Exercise same-species context classification with an offline MMseqs fixture."""

import csv
import gzip
import random
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'support'))
import focus_hgt_nonself_taxonomy as nonself  # noqa: E402
from focus_hgt_context_annotations import ContextAnnotations, annotation_cells  # noqa: E402


@pytest.fixture
def taxonomy_db(tmp_path):
    path = tmp_path / 'taxa.sqlite'
    with sqlite3.connect(path) as conn:
        conn.executescript('CREATE TABLE species(taxid INTEGER PRIMARY KEY,spname TEXT,rank TEXT,track TEXT);'
                           'CREATE TABLE merged(taxid_old INTEGER,taxid_new INTEGER);')
        conn.executemany('INSERT INTO species VALUES (?,?,?,?)', [
            (1, 'root', 'no rank', '1'), (10, 'Test genus', 'genus', '10,1'),
            (11, 'Test host', 'species', '11,10,1'), (111, 'Test host strain', 'strain', '111,11,10,1'),
            (12, 'Test congener', 'species', '12,10,1'),
        ])
        conn.execute('INSERT INTO merged VALUES (13,11)')
    return path


def test_context_nonself_annotation_keeps_original_and_requires_exact_host(tmp_path, taxonomy_db):
    text = tmp_path / 'nonself.tsv'
    with text.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, nonself.FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerow(dict(species='Test_host', gene_id='gene', host_species_taxid='11', status='assigned',
                             lca_taxid='12', lca_rank='species', lca_name='Test congener',
                             lineage_taxids='1;10;12', reference_id='fixture'))
    annotations = ContextAnnotations(taxonomy_dbfile=taxonomy_db, nonself_taxonomy_tsv=text)
    record = dict(gene_id='gene', mmseqs2_lca_name='Test host', mmseqs2_lca_taxid='11',
                  mmseqs2_host_species_label='compatible')
    record.update(annotations.nonself_fields('gene', 'Test_host', '13'))
    cell = annotation_cells(record, 'Test_host', 'Focal')[-1]
    assert 'Test congener' in cell and 'Original LCA: Test host' in cell
    assert 'Host species (original): compatible' in cell
    assert record['mmseqs2_nonself_genus'] == 'Test genus'
    with pytest.raises(ValueError, match='missing a displayed CDS'):
        annotations.nonself_fields('gene', 'Wrong_host')
    assert ContextAnnotations().nonself_fields('gene', 'Test_host') == {}
    text.write_text(text.read_text().replace('1;10;12', '1;10;11;12'))
    with pytest.raises(ValueError, match='same-species result'):
        nonself.read_results(text)


def test_displayed_queries_deduplicate_exact_sites_and_read_gzip(tmp_path):
    (tmp_path / 'context_gene_audit.tsv').write_text('gene_id\tgene_species\nfocal\tTest_host\n')
    with gzip.open(tmp_path / 'context_annotation_audit.tsv.gz', 'wt') as f:
        f.write('gene_id\tcontext_focal_gene_id\tmmseqs2_host_species_taxid\n'
                'focal\tfocal\t11.0\nnear\tfocal\t\nnear\tfocal\t\n')
    rows = list(nonself.displayed_queries([tmp_path]))
    assert rows == [dict(species='Test_host', gene_id=gene, host_taxid='11') for gene in ('focal', 'near')]


def test_missing_searchable_gene_still_fails(tmp_path):
    translated = tmp_path / 'tmp/latest'
    translated.mkdir(parents=True)
    (tmp_path / 'query.lookup').write_text('0\tmissing\t0\n')
    (translated / 'orfs_aa_h').write_bytes(b'0\t0+299\n\0')
    result = tmp_path / 'result.tsv'
    result.touch()
    with pytest.raises(ValueError, match='searchable genes'):
        nonself.classify(None, 'Test_host', '11', result, {'missing'})


@pytest.mark.skipif(shutil.which('mmseqs') is None, reason='MMseqs2 runtime required')
def test_with_native_mmseqs_target_filter_preserving_other_species(tmp_path, taxonomy_db, capfd):
    rng = random.Random(985)
    codons = dict(zip('ACDEFGHIKLMNPQRSTVWY',
                      'GCT TGT GAT GAA TTT GGT CAT ATT AAA TTA ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split(),
                      strict=True))
    first, second = ('M' + ''.join(rng.choices(list(codons), k=181)) for _ in range(2))
    congener = first[:100] + ('A' if first[100] != 'A' else 'G') + first[101:]
    targets = tmp_path / 'reference.faa'
    targets.write_text(f'>self\n{first}\n>strain\n{second}\n>congener\n{congener}\n')
    dump = tmp_path / 'taxdump'
    dump.mkdir()
    nodes = [(1, 1, 'no rank', 'root'), (10, 1, 'genus', 'Test genus'),
             (11, 10, 'species', 'Test host'), (111, 11, 'strain', 'Test host strain'),
             (12, 10, 'species', 'Test congener')]
    (dump / 'nodes.dmp').write_text(''.join(f'{tid}\t|\t{parent}\t|\t{rank}\t|\t\n' for tid, parent, rank, _ in nodes))
    (dump / 'names.dmp').write_text(''.join(f'{tid}\t|\t{name}\t|\t\t|\tscientific name\t|\t\n'
                                         for tid, _, _, name in nodes))
    (dump / 'merged.dmp').touch()
    mapping = tmp_path / 'tax_mapping.tsv'
    mapping.write_text('self\t11\nstrain\t111\ncongener\t12\n')
    ref = tmp_path / 'refDB'
    subprocess.run(['mmseqs', 'createdb', str(targets), str(ref)], check=True)
    subprocess.run(['mmseqs', 'createtaxdb', str(ref), str(tmp_path / 'dbtmp'), '--ncbi-tax-dump', str(dump),
                    '--tax-mapping-file', str(mapping), '--threads', '2'], check=True)
    sources = tmp_path / 'sources.tsv'
    cds = tmp_path / 'cds.fa'
    with cds.open('w') as f:
        for gene, aa in [('first', first), ('second', second)]:
            f.write('>' + gene + '\n' + ''.join(codons[a] for a in aa) + 'TAA\n')
        f.write('>short\nATGAGGAGGTAA\n')
    sources.write_text(f'species\tcds_fasta\nTest_host\t{cds}\n')
    queries = [dict(species='Test_host', gene_id=gene, host_taxid='111')
               for gene in ('first', 'second', 'absent', 'short')]
    output = tmp_path / 'nonself.tsv'
    nonself.generate(queries, sources, ref, taxonomy_db, output, 'fixture', 2, '8G', tmp_path)
    rows = nonself.read_results(output)
    assert rows['Test_host', 'first']['lca_taxid'] == '12'
    assert rows['Test_host', 'first']['host_species_taxid'] == '11'
    assert rows['Test_host', 'second']['status'] == 'unclassified_after_exclusion'
    assert rows['Test_host', 'absent']['status'] == 'cds_unavailable'
    assert rows['Test_host', 'short']['status'] == 'no_searchable_orf'
    subprocess.run(['mmseqs', 'createindex', str(ref), str(tmp_path / 'index_tmp'), '--threads', '2',
                    '--split-memory-limit', '8G', '-s', '2'], check=True)
    assert Path(f'{ref}.idx').is_file()
    indexed_output = tmp_path / 'indexed.tsv'
    nonself.generate(queries, sources, ref, taxonomy_db, indexed_output, 'fixture', 2, '8G', tmp_path)
    assert nonself.read_results(indexed_output) == rows
    Path(f'{ref}.idx').rename(f'{ref}.idx.0')
    split_output = tmp_path / 'split-indexed.tsv'
    capfd.readouterr()
    nonself.generate(queries, sources, ref, taxonomy_db, split_output, 'fixture', 2, '8G', tmp_path)
    assert 'Index version' in capfd.readouterr().out
    assert nonself.read_results(split_output) == rows
    only_short = tmp_path / 'only-short.tsv'
    nonself.generate([queries[-1]], sources, ref, taxonomy_db, only_short, 'fixture', 2, '8G', tmp_path)
    assert nonself.read_results(only_short)['Test_host', 'short']['status'] == 'no_searchable_orf'
