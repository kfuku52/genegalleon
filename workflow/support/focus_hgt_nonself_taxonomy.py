"""Reclassify exact displayed CDS IDs against a reference excluding their species."""

import argparse
import csv
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from contextlib import closing
from pathlib import Path

from species_taxonomy import Taxonomy

FIELDS = ('species', 'gene_id', 'host_species_taxid', 'status', 'lca_taxid', 'lca_rank', 'lca_name',
          'lineage_taxids', 'reference_id')
ASSIGNED = {'assigned', 'assigned_species_unresolved'}
STATUSES = ASSIGNED | {'host_species_unresolved', 'cds_unavailable', 'no_searchable_orf',
                       'unclassified_after_exclusion', 'taxonomy_unresolved'}


def read_table(path, required):
    path = Path(path)
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f'Missing or duplicate columns in {path}')
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f'Malformed row in {path}')
            yield row


def displayed_queries(context_dirs):
    """Recover the actual plotted genes from the two existing context audits."""
    hosts = defaultdict(set)
    species_by_gene = {}
    for directory in context_dirs:
        focal = {}
        for name, required in (
            ('context_gene_audit.tsv', ('gene_id', 'gene_species')),
            ('context_annotation_audit.tsv', ('gene_id', 'context_focal_gene_id', 'mmseqs2_host_species_taxid')),
        ):
            path = directory / name
            if not path.is_file():
                path = path.with_suffix('.tsv.gz')
            for row in read_table(path, required):
                gene = row['gene_id']
                if 'gene_species' in required:
                    species = row['gene_species']
                    if not species or focal.setdefault(gene, species) != species:
                        raise ValueError(f'Conflicting focal host species: {gene}')
                    continue
                species = focal.get(row['context_focal_gene_id'])
                if not species or species_by_gene.setdefault(gene, species) != species:
                    raise ValueError(f'Conflicting displayed host species: {gene}')
                host = row['mmseqs2_host_species_taxid']
                if host:
                    hosts[species].add(host.removesuffix('.0'))
    for gene, species in sorted(species_by_gene.items()):
        if len(hosts[species]) > 1:
            raise ValueError(f'Conflicting host TaxIDs for {species}')
        yield dict(species=species, gene_id=gene, host_taxid=next(iter(hosts[species]), ''))


def positive_taxid(value):
    return bool(re.fullmatch(r'[1-9][0-9]*', value))


def read_results(path):
    records = {}
    for row in read_table(path, FIELDS):
        key = row['species'], row['gene_id']
        if not all(key) or key in records or row['status'] not in STATUSES or not row['reference_id']:
            raise ValueError(f'Invalid or duplicate non-self taxonomy record: {key}')
        if row['status'] != 'host_species_unresolved' and not positive_taxid(row['host_species_taxid']):
            raise ValueError(f'Missing or invalid excluded species TaxID: {key}')
        if row['status'] in ASSIGNED:
            ids = row['lineage_taxids'].split(';')
            if (not all(positive_taxid(value) for value in ids) or ids[-1] != row['lca_taxid']
                    or row['host_species_taxid'] in ids or len(set(ids)) != len(ids)
                    or not row['lca_name'] or not row['lca_rank']):
                raise ValueError(f'Invalid or same-species result in non-self taxonomy: {key}')
        elif any(row[field] for field in ('lca_taxid', 'lca_rank', 'lca_name', 'lineage_taxids')):
            raise ValueError(f'Non-self taxonomy status may not carry an assignment: {key}')
        records[key] = {field: row[field] for field in FIELDS[2:]}
    return records


def species_taxid(taxonomy, species, supplied):
    if supplied and not positive_taxid(supplied):
        raise ValueError(f'Invalid host TaxID for {species}: {supplied!r}')
    _, lineage = taxonomy.resolve({'species': species, 'taxid': supplied})
    return next((str(node['taxid']) for node in lineage if node['rank'] == 'species'), '')


def subset_cds(path, genes, output, expected_sha256=''):
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    if expected_sha256:
        with path.open('rb') as source:
            if hashlib.file_digest(source, 'sha256').hexdigest() != expected_sha256:
                raise ValueError(f'CDS FASTA identity changed: {path}')
    opener = gzip.open if path.suffix == '.gz' else open
    found = set()
    with opener(path, 'rt') as source, output.open('w') as destination:
        for title, sequence in SimpleFastaParser(source):
            key = title.split(maxsplit=1)[0]
            if key not in genes:
                continue
            if key in found or not sequence:
                raise ValueError(f'Duplicate or empty CDS: {key} in {path}')
            found.add(key)
            destination.write(f'>{key}\n{sequence}\n')
    return found


def run_taxonomy(query, target, host, work, threads, memory):
    """Exclude the species clade before both stages of native 2bLCA."""
    common = ['--threads', str(threads)]
    names = ('query', 'target', 'result', 'result.tsv', 'tmp')
    query_db, filtered, result, output, temp = (str(work / name) for name in names)
    subprocess.run(['mmseqs', 'createdb', str(query), query_db, *common], check=True)
    host_filter = f'!{host}'
    index = f'{target}.idx'
    # Large prefilter databases can use numbered data files under one index.
    if Path(f'{index}.index').is_file() and (Path(index).is_file() or Path(f'{index}.0').is_file()):
        # MMseqs applies this expression inside the indexed candidate search.
        # The shared prefilter index can be reused across query species.
        filtered, selection = str(target), ['--taxon-list', host_filter, '--db-load-mode', '2']
    else:
        subprocess.run(['mmseqs', 'filtertaxseqdb', str(target), filtered, '--taxon-list', host_filter,
                        '--subdb-mode', '1', *common], check=True)
        selection = []
    search = subprocess.run(['mmseqs', 'taxonomy', query_db, filtered, result, temp, '--split-mode', '2',
                             '--split-memory-limit', memory, '--majority', '0.5', '--lca-mode', '3', '--vote-mode', '1',
                             '--tax-lineage', '2', '--orf-filter', '0', *selection, *common], check=False)
    if search.returncode == 0:
        subprocess.run(['mmseqs', 'createtsv', query_db, result, output, *common], check=True)
    else:
        # A translated search rejects an empty ORF database. Require completed
        # extraction and entry into the native translated search before accepting it.
        translated = Path(temp) / 'latest'
        index = translated / 'orfs_aa.index'
        if (search.returncode != 1 or not index.is_file() or index.stat().st_size != 0
                or not (translated / 'tmp_taxonomy/latest/tmp_hsp1').is_dir()):
            search.check_returncode()
        Path(output).touch(exist_ok=False)
    return Path(output)


def searchable_genes(work, requested):
    """Read the translated ORF headers that the native taxonomy workflow searched."""
    with (work / 'query.lookup').open(newline='') as source:
        query_ids = {int(row[0]): row[1] for row in csv.reader(source, delimiter='\t')}
    if len(query_ids) != len(requested) or set(query_ids.values()) != requested:
        raise ValueError('MMseqs2 query lookup disagrees with the requested CDS')
    headers = work / 'tmp/latest/orfs_aa_h'
    return {query_ids[int(record.split(maxsplit=1)[0])]
            for record in headers.read_bytes().split(b'\0') if record.strip()}


def classify(taxonomy, species, host, path, requested):
    observations = {}
    with path.open(newline='') as source:
        for row in csv.reader(source, delimiter='\t'):
            if len(row) < 4 or row[0] not in requested or row[0] in observations:
                raise ValueError(f'Unexpected non-self MMseqs2 taxonomy row: {row[:4]}')
            gene, assigned = row[:2]
            if assigned == '0':
                observations[gene] = {'status': 'unclassified_after_exclusion'}
                continue
            resolved, lineage = taxonomy.resolve({'species': species, 'taxid': assigned})
            if not lineage:
                observations[gene] = {'status': 'taxonomy_unresolved'}
                continue
            ids = [str(node['taxid']) for node in lineage]
            if host in ids:
                raise ValueError(f'Same-species assignment survived filtering: {species}, {gene}, {assigned}')
            # Broad, mixed-species UniRef clusters cannot resolve a source species.
            known_species = any(node['rank'] == 'species' for node in lineage)
            observations[gene] = dict(status='assigned' if known_species else 'assigned_species_unresolved',
                                      lca_taxid=resolved['taxid'], lca_rank=lineage[-1]['rank'],
                                      lca_name=resolved['scientific_name'], lineage_taxids=';'.join(ids))
    missing = requested - observations.keys()
    if missing:
        unclassified_searches = missing & searchable_genes(path.parent, requested)
        if unclassified_searches:
            raise ValueError(f'Missing MMseqs2 taxonomy rows for searchable genes in {species}: {sorted(unclassified_searches)}')
        observations.update({gene: {'status': 'no_searchable_orf'} for gene in missing})
    return observations


def generate(query_rows, cds_sources, target, taxonomy_path, output, reference_id, threads, memory, scratch):
    groups = defaultdict(dict)
    for row in query_rows:
        species, gene, host = row['species'], row['gene_id'], row['host_taxid']
        if (not species or not gene or any(c.isspace() for c in gene) or gene.startswith('>')
                or gene in groups[species]):
            raise ValueError(f'Invalid or duplicate focused taxonomy query: {(species, gene)}')
        groups[species][gene] = host
    sources = {}
    for row in read_table(cds_sources, ('species', 'cds_fasta')):
        species = row['species']
        if not species or species in sources:
            raise ValueError(f'Duplicate or missing CDS source species: {species}')
        path = Path(row['cds_fasta'])
        sources[species] = ((Path(cds_sources).resolve().parent / path).resolve(), row.get('cds_sha256', ''))
    if not groups:
        raise ValueError('Focused taxonomy needs at least one query')
    taxonomy = Taxonomy(taxonomy_path)
    with closing(taxonomy.conn), tempfile.TemporaryDirectory(prefix='gg-nonself-', dir=scratch) as tmp:
        work = Path(tmp)
        staged = work / 'assignments.tsv'
        with staged.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, FIELDS, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for species, genes in sorted(groups.items()):
                hosts = {host for host in genes.values() if host}
                if len(hosts) > 1:
                    raise ValueError(f'Conflicting host TaxIDs for {species}')
                host = species_taxid(taxonomy, species, next(iter(hosts), ''))
                default = 'cds_unavailable' if host else 'host_species_unresolved'
                observations = {}
                if host and species in sources:
                    with tempfile.TemporaryDirectory(prefix='species-', dir=work) as batch:
                        batch = Path(batch)
                        query = batch / 'query.fasta'
                        found = subset_cds(sources[species][0], genes, query, sources[species][1])
                        if found:
                            result = run_taxonomy(query, target, host, batch, threads, memory)
                            observations = classify(taxonomy, species, host, result, found)
                for gene in sorted(genes):
                    writer.writerow(dict(species=species, gene_id=gene, host_species_taxid=host,
                                         reference_id=reference_id, **observations.get(gene, {'status': default})))
        read_results(staged)
        # The output stays absent until the complete table validates.
        output = Path(output)
        with tempfile.NamedTemporaryFile(dir=output.parent) as destination, staged.open('rb') as source:
            shutil.copyfileobj(source, destination)
            destination.flush()
            os.link(destination.name, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--queries', type=Path, help='TSV: species, gene_id, host_taxid (optional value)')
    source.add_argument('--context-dir', action='append', type=Path, help='Existing focused tree_plot folder; repeat for multiple groups')
    parser.add_argument('--cds-sources', required=True, type=Path, help='TSV: species, cds_fasta, optional cds_sha256')
    parser.add_argument('--target-db', required=True, type=Path, help='Existing MMseqs sequence taxonomy database prefix')
    parser.add_argument('--taxonomy-dbfile', required=True, type=Path, help='Existing ETE taxonomy SQLite file')
    parser.add_argument('--reference-id', required=True, help='Reference database version or immutable identifier')
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--split-memory-limit', default='0', help='MMseqs --split-memory-limit for each search')
    parser.add_argument('--scratch', type=Path, help='Writable local scratch for temporary database views')
    args = parser.parse_args()
    if args.threads <= 0 or not args.reference_id.strip():
        parser.error('threads must be positive and reference ID nonempty')
    queries = (read_table(args.queries, ('species', 'gene_id', 'host_taxid')) if args.queries
               else displayed_queries(args.context_dir))
    generate(queries, args.cds_sources, args.target_db, args.taxonomy_dbfile, args.output,
             args.reference_id, args.threads, args.split_memory_limit, args.scratch)


if __name__ == '__main__':
    main()
