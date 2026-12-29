# Audit CDS for rRNA similarity

Use a local, curated nucleotide rRNA FASTA. Include the rRNA families and taxa
relevant to your study. The screen requires BLAST+ `blastn` on PATH.
No database or network access is needed.

```bash
python workflow/support/rrna_screen.py --reference rrna.fa.gz --cds species.fa.gz --output audit
```

Both inputs accept plain or gzip FASTA. IDs must be unique within each file.
The destination must be new. Inspect `hits.tsv` and `hits.json` for evidence
and provenance. `retained.fa` preserves unflagged records in order. This
standalone FASTA has no matching GFF and is intended for comparison.

The screen uses both strands, megablast, word size 17 and no DUST masking.
A single HSP must span at least 90 alignment columns, have E-value ≤ 1e-15,
and meet both 90% identity and 90% CDS coverage. Coverage counts the query
bases between the inclusive endpoints without rounding. Hits are ranked by
bit score, E-value, query span, identity, reference ID and coordinates. A
partial match alone is insufficient. A hit warrants review and does not
establish noncoding status. Missing reference diversity can limit sensitivity.
