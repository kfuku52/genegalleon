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

Within each batch, identical sequences share one query. With multiple
CPUs, large query sets are interleaved across at most four BLASTN
processes. Each searches the complete reference. The writer restores
every identifier and emits hits and retained records in input order.
Use `--cpus` for the standalone audit (default 1). A declared
`GG_MEM_TOOL_GB` budget limits screening to one process per 2 GiB,
with a minimum of one.

For large batches with a small, unambiguous reference and NumPy available,
the screen first counts shared 9-mers on each strand. It skips a query only
when too few matching positions remain possible for a qualifying alignment.
Ambiguous sequences go to BLASTN. Hits always require a BLASTN alignment.
Within a worker, identical CDS can reuse results between supplied and
corrected anchors or between preview and final admission. This does not
carry over to another worker or replace the publication check.

## Screen donors and new rescue paths

The input-generation entrypoint defaults to `auto`. A screened fixed panel
provides the reference. An unscreened panel requires a rebuild or an explicit
`off`. With no panel, a screened rescue passes its reference to refinement.
Otherwise the first use downloads the [Rfam Stockholm seed alignments](https://docs.rfam.org/en/latest/api.html#stockholm-format-alignment)
for RF00001, RF00002, RF01960 and RF02543 (5S, 5.8S, eukaryotic small and
large subunit rRNA). This general reference has no project-specific entries
added. Supply a curated FASTA to tailor coverage. The workflow verifies the
source checksums, strips alignment gaps, converts U to T, deduplicates exact
sequences and caches the FASTA and manifest under `downloads/gene_model_rrna`.
If the server changes a seed, verify the release before updating the hashes.
To populate the cache before compute jobs, run
`python workflow/support/rrna_reference.py --cache /workspace/downloads/gene_model_rrna`.

For direct CLI runs, add `--rrna-reference /project/rrna.fa.gz` to
`rescue_gene_models.py plan` when building the
[fixed donor panel](gene-model-rescue.md#fixed-donor-panel) and when planning
each genomic target. Run `prepare` for the panel before planning targets.
In `gg_input_generation`, the corresponding override for target rescue is
`GG_INPUT_GENE_MODEL_RESCUE_RRNA_REFERENCE`. Keep this path visible at the
same location in each container. No reference is bundled. The screen
requires a new, empty output directory, separate from inputs. With an
automatic tree for rescue alone, the default guide directory is a sibling
named `RESCUE_ROOT.guide_tree` so a new run starts with an empty root.

- `prepared/SPECIES/rrna_{input,corrected,anchors}.tsv` report matches among
  supplied CDS, translation repairs and withheld protein anchors, respectively.
  The filtered BED, protein FASTA and selected ID mapping supply the comparison
  and search stages. A match in an existing annotation is recorded and the
  original locus remains subject to the usual target QC rules.
- Under `rescued/SPECIES/`, `rrna_candidates.tsv` covers eligible rescue
  sequences, including genomewide proposals. Separate reports cover preview,
  targeted projections and donor-free OrionGeno admission when applicable.
  A sequence digest joins each hit to its `.paths.tsv` rows. A hit carries
  `rrna_like_cds` and cannot contribute evidence for placement. Donor-free
  admission assesses valid transcripts before selecting one per gene.
- `augmented/rrna/SPECIES/` contains the input and anchor audits plus a
  final check of every new primary and alternative CDS. A remaining hit
  stops publication. JSON companions give counts and reference provenance.
- In a cohort without a fixed panel, refinement preserves target models and
  masks correspondence edges incident on a locus with a matching isoform.
  See `rrna_excluded_edges` in the catalog metadata.
- [Fixed-panel refinement](gene-model-refinement.md#use-the-same-fixed-donors-for-rescue-and-refinement)
  inherits the screen for both genome and transcriptome targets. The donor
  catalog checks reconstructed CDS separately in `rrna_isoforms.tsv` and
  records blocked candidates and loci in catalog metadata. Independent
  target annotations remain eligible. After refinement, the effective receipt
  includes `final_audit/summary.json` and per-species reports. `analysis.tsv`
  lists rRNA hits in the paired CDS/protein view. For genomes,
  `representatives.tsv` also covers untrimmed representative CDS.
  `issues.tsv` records analysis hits, identical CDS, translation discrepancies,
  and, for genomic targets, phase and adjacent CDS gap warnings in transcript
  order. A gap below 15 bp warrants review. A zero gap may simply reflect
  adjacent coding blocks. Identical sequences can occur at different loci.
  Audit warnings alone do not remove models.

The reference, BLASTN executable and screening code are bound to the plan.
Use a fresh panel and target roots to enable screening or change the
reference. Resume within those plans. A new screened rescue plan can
[reuse an exact whole-genome Miniprot search](gene-model-rescue.md#reuse-whole-genome-searches-with-rrna-screening)
from a direct screened producer. Screening, validation and adoption run
again. Do not extend a completed native genomewide run or use GeMoMa
with the screen.
Plan `--oriongeno-genomewide` directly if needed. Downstream refinement
of screened rescue requires a fixed panel. Ordinary unscreened runs
do not require BLASTN or a reference.
