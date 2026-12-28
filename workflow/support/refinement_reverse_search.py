"""Batch donor proteins against the target catalog and rank DIAMOND hits by locus."""

import math
import re
import tempfile
from collections import defaultdict
from pathlib import Path


def reverse_search(queries, loci, directory, executable, cpus, run):
    """One independent donor-to-target search, including non-candidate loci and isoforms."""
    if not queries or not executable:
        return {}
    with tempfile.TemporaryDirectory(dir=directory, prefix='reverse-') as scratch:
        root = Path(scratch)
        targets, database = root / 'targets.fa', root / 'targets.dmnd'
        subjects = []
        with targets.open('w') as handle:
            for locus in loci:
                for model in locus['candidates']:
                    protein = model.get('protein')
                    if not protein:
                        if model.get('quality', {}).get('usable'):
                            return {}
                        continue
                    # Even partial translations and predictions can compete.
                    owner = (model['source_gene_id'] if model['origin'] == 'original'
                             and model['quality']['valid_orf'] else None)
                    handle.write(f'>t{len(subjects)}\n{protein}\n')
                    subjects.append((locus['gene_id'], owner, len(protein)))
        if len({gene for gene, _, _ in subjects}) < 2:
            return {}
        query, output = root / 'donors.fa', root / 'reverse.tsv'
        keys = sorted(queries)
        with query.open('w') as handle:
            for i, key in enumerate(keys):
                handle.write(f'>d{i}\n{queries[key]}\n')
        run([executable, 'makedb', '--in', targets, '--db', database, '--threads', cpus], root, 'reverse_makedb')
        run([executable, 'blastp', '--query', query, '--db', database, '--threads', cpus,
             '--very-sensitive', '--evalue', '1e-5', '--max-target-seqs', '0', '--max-hsps', '1',
             '--outfmt', '6', 'qseqid', 'sseqid', 'bitscore', 'pident', 'qstart', 'qend', 'sstart', 'send'],
            root, 'reverse_blastp', output)
        ranks = defaultdict(dict)
        with output.open() as handle:
            for line in handle:
                q, s, bits, pid, qstart, qend, sstart, send = line.split()
                if not re.fullmatch('d[0-9]+', q) or not re.fullmatch('t[0-9]+', s):
                    raise ValueError('Invalid reverse protein identifier')
                key = keys[int(q[1:])]
                gene, owner, length = subjects[int(s[1:])]
                score, identity = float(bits), float(pid) / 100
                a, b, start, stop = map(int, (qstart, qend, sstart, send))
                if not (math.isfinite(score) and score > 0 and 0 <= identity <= 1
                        and 1 <= a <= b <= len(queries[key]) and 1 <= start <= stop <= length):
                    raise ValueError('Invalid reverse protein alignment')
                # Rank before QC. A short rival at another locus still counts.
                hits = ranks[key]
                if gene not in hits or score > hits[gene]['bitscore']:
                    hits[gene] = dict(target_locus=gene, source_gene_id=owner, bitscore=score,
                                      identity=identity, donor_coverage=(b-a+1) / len(queries[key]),
                                      target_interval=[start-1, stop])
                    if len(hits) > 2:
                        weakest = min(hits.values(), key=lambda h: h['bitscore'])
                        del hits[weakest['target_locus']]
        result = {}
        for key, hits in ranks.items():
            ranked = sorted(hits.values(), key=lambda h: (-h['bitscore'], h['target_locus']))
            result[key] = dict(ranked[0], other_locus=ranked[1]['target_locus'] if len(ranked) > 1 else None,
                               other_locus_bitscore=ranked[1]['bitscore'] if len(ranked) > 1 else None)
        return result
