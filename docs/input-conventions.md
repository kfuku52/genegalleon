# Input Conventions

Explicit orthogroup gene curation is disabled by default. Set
`orthogroup_exclude_gene_ids` to a file with one exact gene ID per line to remove
only those members during native selection. Use a new `orthogroup_catalog_name`;
the copied original tables and `Orthogroups.GeneExclusion.tsv` preserve the
change. A verified annotation cache is reused only for unchanged families;
changed families receive new representatives and annotations. Set
`orthogroup_selection_scope_name` to the preserved catalog when selection must
retain its family scope/order while reapplying all gene/species/annotation
criteria. This scope cannot be combined with an unchanged selection prefix.
Gene exclusions do not infer organelle identity or change inference, rooting,
genetic codes, thresholds, or the original input catalog.

For BUSCO species-tree markers, `species_tree_busco_copy_policy="single-copy"`
preserves the default exclusion of duplicated species/marker cells. Opt-in
`"best-score"` with `strictly_single_copy_only=0` retains one candidate per
species/marker, ranked by BUSCO HMM score, aligned length, then gene ID. The
original proteins and BUSCO tables remain unchanged; all candidates and the
selection are recorded in `output/species_tree/busco_representative_selection.tsv.gz`
and bound to the extraction provenance. This can recover marker coverage for
duplicated assemblies, but HMM ranking does not establish orthology or distinguish
alleles from paralogs. Review duplication patterns and tree sensitivity before
adopting the resulting species tree.

Older BUSCO extraction manifests without a `copy_policy` parameter retain their
historical `single-copy` meaning. Reuse still requires matching input/output
hashes and every other parameter; selecting `best-score` invalidates that
extraction provenance.

For sequence-quality ranking and a candidate audit including selection reasons,
use [`species_tree_busco_duplicate_policy=best_score`](configuration-and-common-parameters.md#busco-duplicate-representatives-for-species-trees)
instead. The default still excludes duplicates; the two opt-in policies cannot
be enabled together.

Internal species-tree node names are optional. Statistics retain an empty
mapping label for an unnamed node and preserve the original tree topology,
branch lengths, and Newick file.

The constraint checker (`species_tree_constraint.py --constraint` and `--tree`)
and HGT species-tree readers accept plain Newick or gzip files ending in `.gz`,
such as `species.nwk.gz`. HGT preserves numeric branch IDs such as `0042`.
The constraint checker writes selected alignment rows as FASTA.

### Species naming

Species IDs are inferred from filename prefixes such as `GENUS_SPECIES`.
Many joins/merges across pipeline stages rely on this convention.
`GENUS_SPECIES` is a placeholder for the actual species label, for example
`Arabidopsis_thaliana` or `Oryza_sativa`.

For most species-wise inputs, use either:

- a filename that starts with `GENUS_SPECIES_...`
- or a directory named `GENUS_SPECIES`

For staged `direct` and `ncbi` download manifests, the explicit CDS, GFF, GBFF,
and genome URL/filename columns define each file's role. A genome named
`Cmo.fasta`, for example, remains a genome even though its name has no assembly
marker. Directory-only discovery still infers roles from filenames.

Inferred roles use delimited filename markers, excluding parent directories and
the known species prefix. CDS/transcript markers take precedence over assembly
markers; protein, peptide, noncoding RNA and repeat FASTAs are not CDS fallbacks.
Singular/plural roles and provider assembly names such as `ASM9206v1`, `Chr1`
and `hap1` are recognized without matching substrings of species names.
Figshare automatic selection requires a unique full species-name match when a
species key is supplied. For opaque filenames or ambiguous versions, provide the
explicit `cds_filename`, `gff_filename` or `genome_filename` instead.

Assembly accessions are matched as complete identifiers, including their version.
NCBI directory discovery and manifest generation select one coherent assembly
bundle. Conflicting inferred CoGe/GWH/DDBJ identifiers require an explicit
source manifest. GWH/VEuPathDB lookup never substitutes a matching ID prefix for
the requested assembly. RNA-seq metadata selection matches `scientific_name`
as a whole field, excluding species names found only in descriptions.
Organelle filtering requires an affirmative organelle label; nuclear insertions
or negated labels such as `non-mitochondrial` are retained.

Downstream FASTA prefix removal treats species labels literally. GFF attribute
identification treats `#` inside attributes as data and validates all annotation
rows as nine columns, including rows after its first match. An embedded FASTA
section is consumed through EOF so gzip/encoding failures remain visible.
See the [GFF3 format specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md).
BUSCO transcript-coordinate removal requires a complete `:start-end` or
`:start..end` range; literal numeric/version suffixes such as `gene:001` and
`gene:1.2` are retained. Multiple full tables resolving to one species are an
error rather than additional species columns.
Trait and BUSCO annotation readers preserve literal hashes and quoted multiline
values while skipping whole-line comments. Trait-index reuse also binds the
shared comment reader's source identity.
Assembly summaries distinguish `isoform`, `longestCDS` and
`longestCDS_contamination_removal` using filename roles, independently of their
parent directory names.

Typical examples:

- `Arabidopsis_thaliana_Araport11.fa.gz`
- `Capsella_rubella_annotation.tsv`
- `Utricularia_gibba/`

### FASTA file extensions

Major scripts accept:

- `.fa`, `.fas`, `.fasta`, `.fna`
- `.fa.gz`, `.fas.gz`, `.fasta.gz`, `.fna.gz`

### `workspace/input/species_dnaseq`

For [Smudgeplot](smudgeplot.md), place each species' reads under
`species_dnaseq/GENUS_SPECIES/`. The annotation workflow selects species from
`species_cds`, so the directory label must match the CDS filename's species label.
The stage recursively selects non-hidden `.fq`, `.fastq`, `.fq.gz` and
`.fastq.gz` files, resolves symlinks and rejects duplicate or empty read files.
Canonical input and output paths must have no whitespace or shell metacharacters
because the native dependencies use paths in shell commands. Missing or empty
read directories skip a new analysis; a requested rebuild requires FASTQ inputs.

### `workspace/input/species_cds`

- one CDS FASTA per species,
- accepted extensions follow the FASTA list above,
- filenames must start with the species label, such as `GENUS_SPECIES_...`,
- sequence IDs must be unique,
- every sequence ID must use the required `GENUS_SPECIES_GENEID` format:
  `GENUS_SPECIES_` followed by the gene identifier.

Examples of valid `species_cds` FASTA headers:

```fasta
>Arabidopsis_thaliana_AT1G08465.1
ATGGAGAGAAATCTTCTCTCT...
>Oryza_sativa_Os01g0100100
ATGGCGTCGACGATCGAGAT...
>Selaginella_moellendorffii_GeneID112340394
ATGGCAGCTGCTGATCGTAA...
```

The `GENUS_SPECIES` prefix in each sequence ID must match the species prefix
parsed from that FASTA filename. Avoid whitespace and special punctuation in
IDs; use letters, numbers, `_`, `.`, or `-` for portable downstream joins.

Examples that fail validation:

- `>AT1G08465.1`: missing the required species prefix,
- `>Arabidopsis_thaliana|AT1G08465.1`: contains the prohibited `|` character,
- `>Arabidopsis_thaliana_AT1G08465.1` in `Oryza_sativa_IRGSP.fa.gz`:
  sequence prefix does not match the FASTA filename prefix.

### `workspace/input/species_protein`

This directory is usually not needed for CDS-first runs. When `species_cds`
inputs are available, GeneGalleon can translate them into temporary protein
FASTA files for species-tree, orthogroup, and OMArk steps.

- optional curated input used by `gg_genome_evolution_entrypoint.sh` only when
  `input_sequence_mode="protein"`,
- one protein FASTA per species,
- accepted extensions follow the same FASTA list as `species_cds`,
- sequence IDs should stay consistent with downstream orthogroup and annotation joins,
- one gene per protein is strongly recommended when using OMArk quality assessment,
- species prefix on IDs (`GENUS_SPECIES_...`) is strongly recommended.

Provide `species_protein` only when you want GeneGalleon to use a protein set
directly instead of translating `species_cds`. Common cases:

- you have curated or official protein FASTA files that should define the
  species-tree and orthogroup inputs,
- CDS files are unavailable, incomplete, or not trustworthy enough for
  translation,
- you want OMArk or other protein-based checks to evaluate the provided
  protein products rather than CDS-derived translations,
- you need to include lineages with different genetic codes and provide
  proteins that were already translated with the correct code upstream,
- you intentionally want a protein-only genome-evolution run and accept that
  CDS-only and codon-sequence-based downstream analyses are disabled.

Unlike `species_cds`, protein-mode inputs may come from external protein sets,
so the `GENUS_SPECIES_GENEID` pattern is recommended for join compatibility but
is not enforced as a CDS validation rule.

Protein validation accepts unprefixed IDs in every record and preserves them.
Empty protein files, duplicate IDs within a file, and prohibited characters are
rejected. The species identity still comes from the filename; retain compatible
IDs for downstream annotation joins.

Representative-gene annotation and orthogroup selection retain literal protein
and family IDs, including `001`, `NA`, `NULL`, and `nan`, through length tables,
membership/count tables and BLAST/MMseqs hit joins. Empty ID fields remain
missing; numeric count/length inference and missing annotation titles are
unchanged.

Important behavior:

- in `input_sequence_mode="protein"`, GeneGalleon uses `species_protein`
  directly when files are present,
- in `input_sequence_mode="cds"`, GeneGalleon ignores `species_protein` and
  always generates temporary proteins from `species_cds`.
- OMArk always runs against the effective protein set; in CDS mode that means
  temporary proteins translated from `species_cds`, not the raw CDS files.
- if you want `species_genetic_code.tsv` to affect translation, leave
  `species_protein` absent so GeneGalleon translates from `species_cds`.
- using `species_protein` can include species with different genetic codes
  because GeneGalleon does not translate CDS in that path; the trade-off is
  that codon-sequence-based analyses are unavailable.

### Reviewed short CDS exceptions

To retain a particular short predicted CDS, review its `short_cds.tsv` record
and the sequence evidence. Supply a UTF-8 tab-delimited file with this exact
header and one record per reviewed species and sequence.

```tsv
species	cds_sha256	justification
```

Copy the species label and lowercase 64-digit SHA-256 from the audit. The
digest covers uppercase, spliced DNA in coding orientation including the stop,
without a FASTA header, spaces or newline. Record the evidence in
`justification`, such as a curated protein accession and the observation
confirming the start and stop. Use a single nonempty line without tabs.
Duplicate keys and malformed rows fail planning. A table may cover multiple
species. An exception applies to all exact copies of that DNA in that species.
Changed sequences and other species need their own review. Donor counts, RNA
matches and prior adoption alone grant no exception.

The [length settings](configuration-and-common-parameters.md#short-predicted-coding-sequences)
control this review. The audit records species, source, candidate ID where
available, reference, strand, zero-based half-open CDS blocks with phases,
length, threshold, digest, decision, reason, support and justification.
Support is JSON or `none` when absent. An `allow` decision records a length
exception only. Check the usual QC and selection results for final adoption.
The audit covers complete short candidates reaching the gate. It can contain
separate rows for different searches or donors at the same path. A header
alone means no short decisions were recorded.

### GFF source and transcript identity

For an explicitly reviewed omission of annotations on references missing from a
paired genome, or retention of individually flagged source conflicts, see
[paired-input curation](paired-input-curation.md). Its decisions are bound to
exact input hashes; ordinary input-generation reference checks remain unchanged.

Direct/local CDS downloads retain model identity from structured CoGe headers;
the transport provider does not replace the CoGe model ID with the species name.
Malformed structured CDS identities and identifier sanitization collisions fail.
JGI GeneCatalog names also retain their portal and numeric protein identity when
CDS inputs arrive through direct/local transport or carry a previous species
prefix. Grouping uses that complete JGI namespace; conflicting matches still fail.
For supplied CDS, an explicit RNA-to-gene Parent remains usable when its GFF
omits CDS blocks; this does not invent missing genomic coding coordinates.

Longest-CDS validation separately follows source GFF gene parents and rejects
retained isoforms or merges of distinct declared genes. Missing or ambiguous
parent evidence is reported as unresolved rather than certified as a complete
gene mapping. Older format/validation checkpoints must be regenerated under the
current contracts before reuse can bypass these checks.

`gff2genestat.py --multiple_hits longest` selects a single transcript by its
unique CDS length, orders blocks in transcription direction, and reports genomic
start/end bounds. Identical blocks are counted once. Conflicting equal-length
transcripts, mixed coordinate systems, or duplicate gene summaries are errors;
they must not multiply rows in the downstream branch table.

Protein-mode synteny uses `gff2genestat.py --mode gene_coordinates` to read
physical gene loci. An exact gene interval remains usable when the source
provides RNA/exon annotations without CDS, or overlapping CDS parts. The table
records `coordinate_source=gene` and does not report coding frames or introns.
Discontinuous GFF3 gene rows sharing one exact feature ID on one chromosome
and strand use their genomic envelope; declared nonoverlapping parts still bound
CDS/exon/UTR children. A gene may contain explicitly linked RNA precursors on
either strand; opposite-strand children must follow a coherent RNA parent and
its coordinates. The declared gene anchor is retained. Unlinked strand conflicts,
conflicting identities, overlapping gene parts, and
incomplete explicit `part=X/Y` orders fail. This follows the
[NCBI GFF3 feature ID contract](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/).
Gene identity, chromosome, strand, bounds, ancestry and child containment remain
strict; ambiguous normalized source identifiers fail. Identifier matching uses
the formatter's complete canonical identifier and retains accession versions.
CDS-only exports and explicit representative maps retain the validated selected
CDS interval (`coordinate_source=selected_CDS`). CDS-mode synteny and ordinary
CDS trait validation keep their existing strict coding-structure contracts.
Content-bound synteny caches distinguish the two coordinate modes.
Protein locus caches additionally use a content-addressed namespace, so a
concurrent older CDS-mode producer cannot replace their coordinates.

`synteny_nonlocal_gene_policy="missing"` explicitly permits protein-mode
synteny to retain an ordered, annotated trans-spliced gene without inventing a
single locus. The default is `error`; ordinary coordinate/identity conflicts
still fail. Such a gene retains its identifier, sequences and phylogenetic tip,
with `coordinate_source=unavailable_trans_splicing` and empty coordinate fields.
The optional `locus_parts` JSON column records validated physical parts. These
parts occupy masked positions in neighborhood windows, so missing genes do not
compress offsets or become homology links. An unavailable focal gene has no
synteny links, which the existing tree panel represents as missing data, not zero.
The standalone helpers expose `--nonlocal-gene-policy missing`; it requires
protein/gene-coordinate mode without an explicit representative map. CDS trait
validation is unchanged. The policy is included in cache and stage provenance.

GFF sequence names are literal contig identifiers: `001`, `NA`, `NULL`, and `nan`
remain unchanged when read and must match the reference FASTA headers. Numeric
coordinates and other columns retain their usual type and missing-value handling.
Input generation canonicalizes exact source `OriSeqID`, unique `lcl|` aliases,
and single-field CoGe `gi|chromosome` wrappers (not multi-field NCBI GI headers)
to the exported genome FASTA IDs, including `##sequence-region` directives.
It rejects unresolved or ambiguous reference aliases; final validation also
checks reference IDs, coordinate bounds, and explicit gene/RNA parent reference
and strand consistency whenever a genome is supplied. A disagreement remains
an error even when each feature's coordinates fit its own reference sequence.
Reference normalization preserves gene/transcript identifiers and coordinates.
Safe gene-seqid repair requires a unique gene and RNA IDs, unanimous RNA
reference/strand with the exact original gene span, and supporting CDS plus
consistent exon/UTR coordinates on that reference. Missing or conflicting
evidence remains an error. Every correction is recorded in the repair audit.
Overlap rescue also preserves distinct declared gene-shaped `Parent` identities
such as `499.g7` when the corresponding gene rows are absent.

A self-parented gene/RNA export can use the RNA's distinct `Name` in child
`Parent` fields. Safe/strict repair recovers that explicit RNA ID only with one
gene/RNA model, an unused unique name, and supporting CDS children inside the
RNA on the same contig and strand. Only the RNA ID changes; its original ID is
retained in attributes and the locus-identity audit. Ambiguous names, shared
children, collisions and inconsistent geometry remain unresolved.

### Sequence-supported UTR coordinate curation

An erroneous source UTR can be curated explicitly with
`workflow/support/curate_gff_utr_coordinates.py`. This is separate from automatic
safe formatting. Supply the original GFF, genome, published CDS and independently
supplied full transcript FASTA; CDS and transcript records must use the exact
RNA ID. The tool requires unique RNA/UTR identities, consistent CDS phases,
complete stop-free coding sequence, exact genome/exon/RNA agreement and one
contiguous CDS occurrence in that RNA. Every proposed UTR interval must equal
the resulting strand-aware exon projection. Missing, shared, partial or
contradictory evidence fails without publishing a corrected GFF.

The proposal JSON binds the compressed-or-plain GFF SHA-256 and exact source
line, feature ID and coordinates:

```json
{"schema_version":1,"gff_sha256":"SOURCE_SHA256","changes":[
  {"line":123,"transcript_id":"tx1","feature_id":"tx1.utr3p1",
   "old_start":100,"old_end":900,"new_start":801,"new_end":900}
]}
```

Run in the GeneGalleon container:

```bash
python workflow/support/curate_gff_utr_coordinates.py \
  --gff original.gff.gz --genome genome.fa.gz --cds published_cds.fa.gz \
  --transcripts published_transcripts.fa.gz --proposal corrections.json \
  --outfile corrected.gff.gz --audit corrected.gff.gz.curation.json
```

Only the proposed UTR coordinate columns change. CDS sequence files and all
CDS, exon, RNA and gene rows remain intact. The audit retains input hashes,
sequence proof, original/proposed coordinates and the output hash. Outputs must
be new paths. Preserve the original dataset and frozen plans, publish the audit
with the corrected input, and use a new ordinary input-generation plan with
unchanged strict validation before adopting the result.

Complementary or inconsistent numeric phase fields can be canonicalized for a
partial terminal codon as well as a complete CDS. The proof requires one exact
genomic model, a declared first phase of zero and no internal translation stop.
An independently supplied CDS can also correct a contradictory first phase when
it matches that entire genomic CDS and only frame zero has a valid translation.
Shared, ordered, exceptional, nonnumeric or mismatched models are not corrected.
Coordinates and all source CDS bases stay intact; ordinary terminal padding,
partial-model status and the original decision remain visible in the CDS audit.

For a gene/exon-only GFF supplied with a genome and published CDS, safe/strict
formatting can reconstruct coding bounds when gene, exon-parent and CDS IDs
match completely one-to-one. Each CDS must occur exactly once in its own
strand-aware spliced exons. Unknown `N` bases must also leave only one possible
alignment; a literal match alone is insufficient. The formatter retains exon
and UTR bounds, creates an explicit RNA and phased CDS blocks, and records input
hashes and model counts under `coding_coordinates` in the GFF repair audit.
Missing, conflicting or ambiguous evidence stops reconstruction. `off` keeps
the original annotation. The original source files are never modified.

The source syntax adapter also escapes literal semicolons in the observed
Geneious `misc_feature` repeat notes. This preserves description text and does
not consume unknown fragments or structural attributes.

With `gff_repair_mode=safe` or `strict`, reused IDs on distinct coding loci and
distinct author gene/RNA IDs that collide after supported `evm.model.` prefix removal are
disambiguated only when explicit local gene/RNA parents uniquely assign every
affected child. Gene, transcript and CDS IDs receive deterministic `.locus...`
suffixes; parent references and identity attributes are updated together before
CDS extraction and longest-isoform selection. Supplied CDS records must identify
one copy through an unambiguous alias or exact source location. A reused FASTA ID
alone never selects a copy. Normal multipart CDS, shared physical features and
explicitly ordered fragments/trans-splicing keep their identities. `off` disables
this repair. Missing parents, conflicting geometry, cycles or generated-ID
collisions stop formatting; no parent rows, coding coordinates or biological
exceptions are invented. Successful mapping is recorded under `locus_identity`
in the CDS/GFF audits. Repeated standalone `intergenic_region` IDs receive
separate interval-based IDs without inventing coding parents; parentless CDS,
exons and UTRs still fail when their identity is ambiguous. Discontinuous alignment
matches with `Target` retain their source records when their IDs are isolated
from all gene-model IDs and identity references; they do not acquire invented
coding parents. Missing `Target`, shared model IDs or referenced alignment IDs
still pass through the strict collision checks. Paired CDS repairs
preserve quoted GTF attributes when recording their audit markers. Blocked
formatting writes `.locus-identity.json` beside
the planned CDS output. Original source files remain unchanged. Repeated organelle detection reuses a bounded,
content-hash-bound cache with file metadata. Rewrites or file replacements invalidate the cached
sequence IDs, and a source change during scanning stops detection. The filtering
rules and retained GFF/CDS/genome content are unchanged.


Prefer one annotation source per species. Where a workflow retains multiple
sources, `gg_gene_evolution` passes its read-only FASTA sequence store to
`gff2genestat.py --sequence-store`. The requested identifier and sequence must
match the indexed record and its unchanged input file. Conventional pairs share
the basename before `.cds`, `.pep`, or `.protein`: for example,
`Species_name_ASM1.cds.all.fa.gz` pairs with `Species_name_ASM1.62.gff.gz`.
An optional numeric annotation version and `.gene`/`.gene_exons` suffix are
accepted only when exactly one annotation matches. Unknown naming schemes or
multiple matching releases fail closed; filenames are not ranked by similarity.
Without that source binding, conflicting summaries require an input correction.

GFF annotation schema 2 invalidates old per-family and synteny summaries that
could contain summed isoforms. Follow the existing artifact-staleness policy;
an authorized `rebuild` regenerates stale outputs, while `stop` remains the
default. Do not adopt an unversioned GFF cache as a verified schema-2 result.

Ensembl stable IDs with separate GFF `version` or GTF `gene_version`,
`transcript_version`, and `protein_version` attributes match the corresponding
versioned FASTA IDs exactly. Parent links retain their original structural IDs;
a transcript version is never appended to its parent gene. Different versions
do not match, and conflicting declarations fail.

The gene-evolution synteny panel omits neighborhoods only for species with no
GFF annotation, recording a warning while retaining their sequences and tree
tips. The standalone helper defaults to requiring annotations; explicit
`--missing-annotation skip` permits absence. Ambiguous annotations and provided
GFFs with no usable FASTA matches still fail. An empty newly generated position
table is never published as a validated cache or substituted for a prior valid
cache; correct the mapping or source annotation before resuming.

Local synteny caches use `gff2genestat.py --phase-policy report`: neighborhoods
need genomic coordinates, while sequence similarity uses the supplied FASTA
independently of GFF phase. Conflicting phases remain recorded with an
unavailable coding frame; coordinate/identity validation remains strict.

### `workspace/input/species_genetic_code/species_genetic_code.tsv`

This file is optional and is consulted only when GeneGalleon translates CDS to proteins.
The current intended use is mixed-code `gg_genome_evolution` runs with `input_sequence_mode="protein"` and no prebuilt `species_protein`.

Expected columns:

- `species`
- `genetic_code`

Rules:

- `species` must match the species filename prefix such as `Tetrahymena_thermophila`,
- `genetic_code` must be an NCBI translation-table integer such as `1` or `6`,
- species absent from the table fall back to the run's default `genetic_code`,
- rows for species not present in `species_cds` are ignored with a warning.

Minimal example:

```tsv
species	genetic_code
Tetrahymena_thermophila	6
```

For `gg_gene_evolution` with `mode_gene_evolution="query2family"` and
`input_sequence_mode="protein"`, supply the complete `species_protein` inventory
and use `query_blast_method="diamond"`. Gene-list queries are extracted from
those proteins and are never translated again. Prepare proteins using each
species' nuclear genetic code before this run; the code table does not alter
prebuilt protein sequences. Native per-species protein preparation preserves the
supplied CDS reading frame and internal stops, adding only terminal padding.
CDS-only query2family remains available in CDS mode.

### `workspace/input/query_gene`

Each file is one family-level task in `mode_gene_evolution=query2family`.
Accepted forms:

- amino-acid FASTA,
- in-frame CDS FASTA,
- plain gene ID list (one ID per line).

`gg_gene_evolution_core.sh` auto-detects query type:

- FASTA with DNA sequences: translated to AA query,
- FASTA with protein sequences: used directly,
- non-FASTA text: treated as gene IDs to extract CDS then translate.

Practical notes:

- the file basename becomes the family/task ID under `workspace/output/query2family`,
- one file must correspond to one intended gene family or family-level analysis unit,
- do not put query genes from unrelated families into the same file; otherwise,
  homolog search and tree-building steps can merge different families into one
  artificial, biologically unnatural phylogeny,
- in query2family array runs, the number of files here is the scheduler array size.

If you want to analyze multiple families, create separate input files, for
example `WOX`, `MADS`, and `YABBY`, each containing only the query genes for
that family.

Gene-list example:

```text
Arabidopsis_thaliana_AT1G08465.1
AT4G00180.1
AT1G23420.2
```

CDS FASTA example:

```fasta
>Arabidopsis_thaliana_AT1G08465.1
ATGGAGAGAAATCTTCTCTCT...
>Arabidopsis_thaliana_AT4G00180.1
ATGGCGAAGAAGATCAAGAA...
```

Protein FASTA example:

```fasta
>Arabidopsis_thaliana_AT1G08465.1
MERNLLS...
>Arabidopsis_thaliana_AT4G00180.1
MAKKIK...
```

When using gene IDs rather than FASTA, keep the identifiers consistent with
the headers in `workspace/input/species_cds`.
BLAST coverage and query-marker accessions (`qacc` and `sacc`) retain literal
text, including leading zeros and NA-like IDs. DIAMOND annotation also preserves
literal query/subject identifiers (`qseqid` and `sseqid`). Empty accessions remain
missing and are excluded from marker selection; numeric and annotation columns
retain their normal missing-value handling.

For query-source ranking in presence/absence summaries, retain explicit
`species=Source species` FASTA metadata or provide a query-metadata TSV;
see [query selection and saved OG/HOG inputs](presence-absence.md).

### `workspace/input/species_expression`

These files are optional, but they enable expression-aware downstream analyses
such as expression matrix generation, expression panels in `tree_plot`, and
expression-evolution models in `gg_gene_evolution_entrypoint.sh`.

Expected layout:

- one TSV/TSV.GZ per species,
- filename starts with the species label such as `Arabidopsis_thaliana_...`,
- first column is gene ID,
- remaining columns are tissues, stages, treatments, or other conditions,
- pre-aggregated values are recommended when you want one value per condition.

The CDS annotation merger reads gene IDs literally, including leading zeros
and IDs such as `NA` or `nan`, while keeping normal missing-value handling for
annotation values. It renames only the identifier header; condition names are
preserved. BUSCO entries without a sequence ID are omitted, and missing BUSCO
metadata is serialized as `nan` in aggregated annotations.

Family expression matrices also read the first column as literal gene IDs,
preserving leading zeros and IDs such as `NA`, `NULL`, and `nan`. Numeric trait
columns retain their normal type inference and missing-value handling.

Family workflows reuse typed row indexes under `workspace/.gg_cache/trait_tables`
for expression and resolved CDS tables. Each retrieval verifies source and index
content, preserving duplicate rows and source order. Direct helper calls can opt
in with `--table-cache PATH`; a first query pays the index construction cost.

Minimal example:

```tsv
gene-id	root	leaf	flower
Arabidopsis_thaliana_AT1G08465.1	0.0000	5.3219	1.2741
Arabidopsis_thaliana_AT4G00180.1	3.1920	0.0000	0.0000
Arabidopsis_thaliana_AT1G23420.2	0.2124	2.9133	4.1170
```

Related runtime setting:

- `exp_value_type` in `workflow/gg_gene_evolution_entrypoint.sh` tells
  downstream plots and models how to interpret the input scale
  (`log2p1` by default).

For a gene family with no matched expression rows or no columns beyond the
gene identifier, GeneGalleon omits the family-level expression matrix and
skips expression-dependent downstream stages. An identifier-only or empty TSV
is not published as a usable expression artifact.

For the unified expression-trait PGLS stage, including reconciled speciation
contrast (RSC) and species-tree comparators, expression is the continuous
response and columns in `workspace/input/species_trait/species_trait.tsv` are
the predictors. All selected `pgls_methods` therefore use the same regression
direction. Numeric suffixes denote biological expression replicates by
default: `root_1`, `root_2`, and `root_3` are converted to response `root`
with three independent observations. Replicate numbers in different responses
are not assumed to identify paired samples.

Use `rsc_expression_sample_metadata` when column names do not follow that
convention, when observations are paired, or when technical replicates, batch,
or known standard errors must be represented. The path may be absolute or
relative to the workspace root. Its TSV always requires:

- `column`: exact expression-matrix column,
- `response`: response name used by RSC.

Raw-replicate input additionally requires `biological_id`, identifying an
independent biological observation. Optional raw-replicate columns are
`technical_id` and `batch`. In `rsc_within_variance="known-se"` mode, instead
provide exactly one summarized mean column per response and map its
`standard_error_column`; an optional `sample_size_column` can record the number
of observations behind that mean. These fields contain names of columns in the
expression matrix, not numeric values themselves. Known-SE mode does not use
biological/technical IDs or batch because its input is already summarized.
Columns from different responses with the same biological/technical IDs are
treated as paired measurements and are emitted on the same observation row.
Metadata containing one biological measurement per response does not by
itself turn the data into replicate mode; it is treated like an ordinary tip
value. When a shared replicate table contains a response with exactly one
observation per species, NWKIT treats that response as ordinary exact tip
values while estimating sampling uncertainty for responses that are actually
replicated. Otherwise, the selected within-variance model must be estimable for
every analyzed response; in particular, `pooled` needs residual
biological-replicate degrees of freedom when within-species variance is being
estimated. Response and predictor names must not reuse NWKIT role names
(`leaf_name`, `biological_id`, `technical_id`, or `batch`) or generated
`__standard_error`/`__sample_size` names.

RSC retains gene copies as separate reconciled lineages. Species-tree methods
must instead produce one response per species. GeneGalleon first groups gene
copies within each biological sample, applies `species_expression_aggregation`
(`sum`, `mean`, `max`, or all three) on the linear scale defined by
`exp_value_type`, and only then estimates replicate uncertainty. The default
`species_paralog_missing="error"` requires every mapped paralog to be measured
for each retained species/sample; `ignore` is an explicit change of estimand
and is recorded in the aggregation audit. If multiple paralogs tie for the
maximum and known standard errors are supplied, `max` uses the largest tied
standard error so the result is conservative and independent of input order.
For `sum` and `mean`, known-SE inputs are independent across paralogs unless
`species_paralog_sampling_covariance` names a TSV with columns `response`,
`gene_name_1`, `gene_name_2`, and `sampling_covariance`; an optional `tree_id`
column permits a single file to cover many families. Each unordered gene pair
may occur once, must map to the same species, and supplies an off-diagonal
covariance on the input expression scale. Diagonal variances continue to come
from each response's `standard_error_column`, and the resulting matrix must be
positive semidefinite. The path may be absolute or workspace-relative and is
valid only with `rsc_within_variance="known-se"`. With raw paired biological
replicates, aggregate each sample first as usual: the variance among those
aggregates already retains cross-paralog co-variation and no covariance file
is needed. The expression aggregation audit states whether declared pairs were
used.
For each family, both species-tree comparators prune the global species tree
and trait table to the species represented by reconciled gene tips; unrelated
species therefore do not make an otherwise complete family fail.

### Orthogroup copy-number tables

Copy-number preparation reads `Orthogroup` IDs literally. `001` and `1` identify
different families; `NA`, `NULL`, and `nan` are valid ID text. Empty or actually
duplicated IDs remain errors. Species counts and annotation values retain their
normal numeric and missing-value handling. Downstream copy-number trait matrices
preserve these family labels.

The HOG table formatter, gene-evolution arrays, and gene-family archive catalogs
also require unique, nonempty family IDs. Repeated IDs with different gene
memberships are ambiguous and are rejected before publishing tables or starting
family production. Repair the upstream catalog; do not merge or discard its
distinct rows to satisfy this check.

New OrthoFinder runs must record `OrthoFinder run completed` in their native
`Log.txt` before GeneGalleon publishes the results. An exit code of zero or a
partially written N0 table does not establish completion. Incomplete staged
results and `WorkingDirectory` are retained for diagnosis and upstream resume.

`genome_evolution_mode="orthogroups"` runs standard inference and annotation/selection
against an existing undated species tree, then stops before later genome analyses.
Existing sequence and tree contracts are audited with stale/legacy policy `stop`;
even a requested rebuild cannot enable those producers or adopt missing provenance.
Only inference/selection use the requested `stop` or `rebuild` policy. Set
`orthofinder_binary` to a qualified complete native executable when using an
explicit dependency runtime; its default remains `orthofinder` on PATH.
The requested `run_cds_translation` value remains effective in this mode because
temporary protein generation is an inference prerequisite for CDS inputs and
protein mode without protein inputs. An explicit value of `0` still rejects an
input that requires translation; it does not enable any other analysis stage.

### `workspace/input/species_trait/species_trait.tsv`

The first column contains species labels matching the species tree. Remaining
columns are candidate expression-trait predictors. String-valued predictors are detected as
unordered categorical variables; numeric-coded categories must be listed in
`rsc_categorical_predictors`. Ordered factors use
`rsc_ordered_predictors="TRAIT=LOW|MIDDLE|HIGH"`.

Trait-table header validation follows TSV quoting and treats a UTF-8 BOM as
an encoding marker. Duplicate headers are rejected before pandas can rename
them. The trait-schema sidecar remains bound to the original table bytes,
including its BOM and line endings.

One row per species is sufficient for ordinary trait data. Repeated species
rows are accepted by the unified stage only when `rsc_predictor_biological_id` names a column
that identifies independent predictor measurements. Technical-replicate and
batch columns can then be named by `rsc_predictor_technical_id` and
`rsc_predictor_batch`. A missing value in one raw replicate is retained as
missing for that predictor as long as every analyzed species has at least one
observed biological measurement; a predictor is rejected when any species has
no observation. For known predictor errors, use one summarized row per
species, set `rsc_predictor_within_variance="known-se"`, and list one
standard-error column per selected predictor in
`rsc_predictor_standard_error_columns`, in the same order as `rsc_predictors`;
optional sample-size columns follow the same rule. Known-SE predictor input
does not use replicate IDs or batch. Categorical replicate disagreement is
propagated as latent uncertainty by default
(`rsc_categorical_replicate_policy="latent"`).

Categorical species traits are supported by RSC and `species-nwkit`, using the
same detected or declared factor levels and reference coding.

### Transcriptome assembly input modes

With `assembly_method=mintx`, supply one approved plan per species under
`workspace/input/mintx/`. See the [flower, leaf and root example](optional-backends.md#mintx-coassembly)
for local reads, accessions and technical runs. The following discovery
modes apply to the other assembly methods.

`gg_transcriptome_generation_core.sh` defaults to `mode_transcriptome_assembly="auto"` and supports three explicit modes:

- `mode_transcriptome_assembly="sraid"`
  - input: `workspace/input/query_sra_id/GENUS_SPECIES.txt`
  - one SRA/BioProject ID per line
  - by default, GeneGalleon appends `amalgkit_sra_strategy_query` to keep transcriptome-oriented SRA strategies (`RNA-seq`, `EST`, `CLONE`); set that variable empty or broaden it if you intentionally need other strategies
- `mode_transcriptome_assembly="fastq"`
  - input: `workspace/input/species_rnaseq/GENUS_SPECIES/*.fastq.gz`
  - accepts regular files and readable absolute or relative symlinks to regular
    FASTQ files at that directory's first level; hidden files and nested files
    are excluded. Broken, unreadable or non-file FASTQ links stop discovery.
    External link targets must also be visible inside the execution container.
    Metadata provenance hashes each physical FASTQ target and records its input
    basename. Link retargeting or a changed FASTQ inventory during metadata
    generation stops publication; ordinary directory-provenance checks stay strict.
    Launchers can source the core with `GG_CORE_SOURCE_ONLY=1` and call
    `discover_native_fastq_files INPUT_DIRECTORY` inside that same container to
    qualify the exact discovery path without starting analysis.
- `mode_transcriptome_assembly="metadata"`
  - input: `workspace/input/amalgkit_metadata/GENUS_SPECIES_metadata.tsv`
  - for a reviewed cohort within the same workspace, set
    `GG_TRANSCRIPTOME_METADATA_INPUT_SUBDIR` to a relative directory under
    `workspace/input`, such as `transcriptome_route/amalgkit_metadata`. Array
    numbering then follows only that directory's sorted metadata files; outputs
    still go to the selected workspace's `output/transcriptome_assembly`.
    Parent traversal and symlinked input directories are rejected.
- `mode_transcriptome_assembly="auto"` (default)
  - auto-selects the single available input layout
  - exits with an error when multiple layouts are simultaneously present

For `mode_transcriptome_assembly="sraid"` and `mode_transcriptome_assembly="fastq"`, auto-generated amalgkit metadata is written to:

- `workspace/output/transcriptome_assembly/amalgkit_metadata/GENUS_SPECIES_metadata.tsv`

This keeps `workspace/input/amalgkit_metadata` reserved for explicit `mode_transcriptome_assembly="metadata"` inputs.

For separate acquisition and assembly hosts, the frozen-package runner
`workflow/support/transcriptome_read_preparation.py` runs the native metadata
workflow with only getfastq enabled, then repeats it with acquisition disabled
to verify the persistent cache. It qualifies the exact metadata/RUN set inside
the selected container and audits native completion with the same cache mounts.
Its receipt reports read preparation; it does not certify assembly or expression
analysis. Transfer the verified cache separately before starting assembly.

If cleanup failed after getfastq completed, the same runner's
`--recover-source-job-id ORIGINAL_ARRAY_ID` mode verifies existing reads in a
separate Slurm allocation. Run it after the source allocation has terminated.
It audits native provenance, selected metadata/RUNs, preprocessing parameters
and the container's current cache index without starting acquisition or assembly.
A new receipt records its verification `job_id` and the original `source_job_id`
separately; an already valid original receipt is preserved. Artifact readiness
does not change the source allocation's failed exit status.

Completed scratch is moved to a private sibling while its active lock is held,
then the lock is closed before deletion. This avoids an open lock becoming an
undeletable `.nfs` file. A failed retirement/deletion retains the affected tree
and propagates the error; persistent read caches remain outside that tree.

Quant reference aliases preserve the capitalization of metadata `scientific_name`
and follow AMALGKIT's filename-token rules, including an explicit `species_token`
when supplied. Metadata names do not need to be lowercased. Species-key and
TaxID validation still checks that every reference alias belongs to the selected
species. `quant/reference_aliases.tsv` records the actual staged prefix; merge
uses a temporary metadata table that groups validated aliases under that species.

### Inputs for sequential Run quantification

The [sequential driver](workflow-efficiency.md#quantify-one-run-at-a-time)
accepts a narrower input set than cohort quantification. Supply one reviewed
UTF-8 `Genus_species_metadata.tsv` with a unique header, one row per Run and
the original AMALGKIT fields. Use a simple binomial such as `Plant_one`.
The driver reads one snapshot, checks the entire table before starting
acquisition and copies the header and each row's values into a separate
workspace in input order.

- Use unique public `SRR`, `ERR` or `DRR` accessions in `run`. Confirm public
  availability yourself. Preflight does no remote lookup.
- Set `scientific_name` to the exact space-separated name, e.g. `Plant one`.
  Leave `species_token` empty or use the exact filename prefix, e.g. `Plant_one`.
  Keep any declared species TaxID consistent across rows.
- Keep the original `biosample`, `experiment`, `bioproject` and `sample_group`
  values when available. The driver checks supplied identifiers and sample
  groups in each Run's merged metadata.
- Use `lib_layout` of `single` or `paired` and explicit Illumina evidence in
  `instrument`, `instrument_model` or `platform`. Only one FASTQ or a pair of
  mates is supported. Keep native counts when available. Supply positive
  whole numbers for `total_spots` and `total_bases`. Both `spot_length` and
  the average bases per spot, when supplied or calculable, must be positive
  and at most 1,000.
- Leave `data_source` empty or use `sra`, `ncbi`, `ena`, `ddbj` or `public`.
  Leave `read_count_status` empty or use `reported` or `measured`. GSA
  metadata and pending input counts are unsupported.
- Every row must be eligible. When used, set `exclusion` to `no` and
  `is_sampled` to `yes` throughout. Leave `private_file` empty or set it to
  `no`. Exclude private reads, local paths and custom download links. Use
  accession-only sources or matching public SRA object links such as
  `s3://sra-pub-run-odp/sra/SRR123456/SRR123456` in `AWS_Link`.

Use a published [refinement view](main-stages-and-what-they-do.md#quantify-selected-transcripts).
The native entrypoint mounts the external view read-only at its absolute host
path and verifies the selected transcripts and gene mapping for each Run.

- Use `effective/sequence/inputs.tsv` when refinement published this mixed
  view with a transcript for your species. Its transcript paths are relative.
- For genomic `effective/inputs.tsv`, the absolute CDS paths and selected
  transcript and map paths must already match the host publication. A manifest
  produced under another container's `/workspace/output/...` cannot be used
  directly. Each Run has its own `/workspace`. The driver rejects this layout
  before creating output. Use a compatible published view or the native
  workflow in the original workspace. Do not edit the manifest or receipt.

Keep the publication intact, including `receipt.json`, transcript FASTA and
representative map. Use physical paths without symlinks, parent traversal,
commas or colons. Keep the generation outside the input trees. Keep the
reference and curated metadata outside the writable `workflow/` mount,
the I/O pool and the selected scratch root, including automatic `/data1`
on NIG. Keep the input files, publication and mounts stable throughout the
invocation. Give the driver exclusive use of the fresh generation. It checks
each Run at completion and the handoff to the next Run. It does not monitor
older workspaces for later edits.

### Automated provider formatting helper

Manual formatting can be replaced with `workflow/support/format_species_inputs.py`, which ports key rules from legacy raw genome formatting scripts such as:

- `data_formatting_ensemblplants.sh`
- `data_formatting_phycocosm.sh`
- `data_formatting_phytozome.sh`

`format_species_inputs.py` is the stable CLI/API facade. Its implementation is
split by responsibility across `format_species_taxonomy.py`,
`format_species_annotations.py`, `format_species_provider_resolvers.py`,
`format_species_download_runtime.py`, `format_species_discovery.py`, and
`format_species_summary.py`, with annotation grouping and GFF repair implemented
under `format_species_annotation/`. Provider-specific ID resolution uses the
common `ProviderIdResolver` interface and registry.

Example (single provider, explicit input directory):

```bash
python workflow/support/format_species_inputs.py \
  --provider ensemblplants \
  --input-dir "/path/to/raw_genomes/20230216_EnsemblPlants/original_files" \
  --species-cds-dir workspace/output/input_generation/species_cds \
  --species-gff-dir workspace/output/input_generation/species_gff
```

Example (all providers, provider-root input directory):

```bash
python workflow/support/format_species_inputs.py \
  --provider all \
  --input-dir "/path/to/raw_genomes" \
  --species-cds-dir workspace/output/input_generation/species_cds \
  --species-gff-dir workspace/output/input_generation/species_gff
```

Notes:

- output filenames are normalized to start with `GENUS_SPECIES_...`,
- formatted CDS outputs are always gzipped with `.fa.gz` extension,
- formatted GFF outputs are always gzipped with `.gff.gz` extension,
- CDS IDs are normalized into the required `GENUS_SPECIES_GENEID` pattern and
  aggregated to one representative CDS per gene,
- when provided CDS and GFF files are both available, CDS headers are resolved
  through GFF/GTF feature IDs, aliases, and parent relationships before the
  longest CDS per gene is selected; in non-strict mode, at most 10 unexpected
  unmapped/ambiguous records may fall back to header grouping only when they are
  no more than 0.1% of the CDS input. Larger mismatches are rejected as a likely
  wrong annotation bundle, and input-generation `strict=1` rejects every
  unexpected mismatch,
- a unique NCBI protein ID and matching CDS coordinates can correct a copied
  locus_tag in the FASTA header, including when two declared genes have
  identical CDS coordinates. Their distinct GFF owners remain separate,
- when a GFF omits a gene feature but an mRNA names its parent gene, that
  otherwise absent parent resolves only when it exactly matches a canonical CDS
  gene ID; a suffix or partial alias never establishes the missing ancestor,
- `--gene-grouping-mode rescue_overlap` (the entrypoint default) merges only
  compatible overlapping/fragmented models that do not cross strands or
  authoritative locus boundaries; an existing gene group remains intact when
  an overlapping model is rescued. Formatted GFF records the same rescued
  owner in `gene_id` without changing source IDs, parents, or coordinates.
  `strict` keeps provider model boundaries,
- parentless transcript/CDS names ending in `.tN`, `.mRNAN`, or other supported
  transcript suffixes infer a shared gene only when their CDS intervals form a
  connected locus on the same sequence and strand. This applies to both provided
  and GFF-derived CDS, in both grouping modes. Siblings that already share a
  missing parent participate even if an export adds a suffix to one model ID.
  Explicit gene identities take precedence. Disconnected coding loci retain
  separate source transcript IDs
  and emit a warning for review; suffix similarity alone does not delete them.
  Formatted GFF records each inferred group's owner in `gene_id`, including
  when a disconnected locus uses a shorter transcript's ID as its gene ID.
  GFF consumers therefore consider the complete group's coding isoforms,
- parentless CoGe exports group all blocks of one `Name`/`coge_fid` before
  comparing coding models. Block IDs such as `.CDS2` never become separate
  transcript or gene representatives. GFF-derived headers retain this model's
  resolved owner instead of reapplying the legacy provided-CDS header map,
- CoGe orphan CDS aliases retain a unique declared RNA-to-gene owner when
  all blocks fit that gene's sequence, strand and bounds. Multiple internal
  feature IDs can form one transcript only when every block names the same
  exact RNA ID in `Alias`, fits that RNA, has consistent metadata, and does
  not overlap another block. Ambiguous aliases remain errors,
- safe GFF normalization omits a length-zero `intergenic_region` only when
  two unique declared genes end and begin at its adjacent boundaries and no
  child references that placeholder. Gene, exon and CDS rows remain intact;
  the source line and flanking gene IDs are recorded in the repair audit,
- rescued GFF gene ownership follows the same historical ID replacements as
  emitted GFF text (including literal or percent-escaped `evm.model.`). A collision between distinct
  normalized owners fails rather than losing the selected longest model,
- an RNA's explicit missing `Parent` retains its gene ownership even for
  disconnected sibling CDS models. Conflicting sequence/strand axes fail;
  different explicit Parents remain separate during overlap rescue,
- source-gene validation reports `source_gene_complete=false` and
  `partial_explicit_parent` or `unresolved` when source ownership is unavailable.
  CDS-only annotations do not establish biological gene/isoform uniqueness.
  Coverage is printed explicitly and retained in the validation JSON; native
  validation checkpoints and worker receipts bind its contents,
- NCBI protein accessions reused at different loci are independently checked
  against exact source GFF CDS intervals, reference and strand. This resolves
  declared gene ancestry without grouping genes by proximity or overlap.
  Conflicting identifiers/locations fail; missing or ambiguous evidence remains
  explicit. Validation contract 4 rejects earlier validation checkpoints while
  allowing unchanged formatting and BUSCO stages to be reused,
- reverse complementation includes every IUPAC DNA ambiguity symbol,
- formatting contract 24 invalidates earlier formatting provenance. Use
  `artifact_stale_policy=rebuild` to regenerate affected CDS and paired GFF
  from the existing sources; an explicit `reuse` keeps the older artifact and
  does not apply this grouping correction,
- GFF-backed CDS grouping writes `*.fa.gz.gff-grouping.json` and
  `*.fa.gz.gff-grouping.tsv` audit files beside the formatted CDS, including
  mapping status and the selected representative for every input record,
- an explicit `artifact_stale_policy=reuse` may retain a pre-audit CDS output;
  its species summary then reports `cds_grouping_source=reused_without_audit`
  and leaves the grouping-audit path empty rather than inferring GFF evidence,
- common historical replacements are applied to CDS/GFF text,
- malformed UTF-8 bytes in source GFF/GTF attributes are replaced during
  formatting so structural IDs remain usable; byte/line counts and sampled
  source line numbers are recorded in the neighboring repair audit,
- formatting escapes recoverable unescaped semicolons in funannotate gene `Name`
  and mRNA `product` numeric suffixes (for example `SULTR4;1` becomes
  `SULTR4%3B1`). This runs independently of gene-ID repair and rescue flags.
  The same audit covers chemical linkage lists, nucleosome assembly protein
  suffixes and structured UniProt continuations in `description` and `Note`.
  MAKER mRNA `Note` descriptions can also escape literal delimiters inside
  balanced parentheses or square brackets, such as `(TIP1;1)` or
  `[Includes: Protease; Reverse transcriptase]`. A `key=value` boundary always
  ends the attribute; incomplete descriptions and orphan `key:value` fields
  are rejected. Numeric NAP1/HKT1 separators require matching parenthesized
  aliases. Formatting preserves the complete description and gene model.
  Independent source-gene validation treats `ID` as one opaque value while
  retaining `Parent` lists; comma-decorated author IDs cannot invent shared
  description nodes or merge unrelated gene ancestries.
  GWH EVM gene rows with an accession of the documented `GWHG…` form can
  canonicalize their bare `HC` flag to `gwh_gene_confidence=HC`; this does not
  alter gene IDs or parent relationships. Unknown orphan attributes still fail.
  Existing escapes, parent lists, IDs and coordinates are retained. The repair
  audit records each changed source line and attribute, with source/output SHA256.
  Unrecoverable attribute fragments fail with file/line context; rescue planning
  validates frozen GFF inputs and directs invalid legacy inputs back to formatting,
- empty columns after the ninth GFF column are removed during formatting and
  recorded in the syntax audit; nonempty extra columns remain errors. CDS model
  extraction uses the same canonical rows while leaving downloaded files intact,
- GFACS/TreeGenes-style GTF rows whose ninth column is a lone model ID are
  interpreted as authoritative gene boundaries and emitted as standard
  `ID`/`Parent` plus `gene_id` attributes,
- the genome FASTA reader can restore a missing newline before an inline
  header when it has the next ID in the same numbered contig series, as in
  `ACGT>001518F` immediately after contig `001517F`. Genome formatting,
  GFF reference matching, and CDS extraction use the recovered boundary.
  Ambiguous inline headers or duplicate IDs after repair cause an error.
  The hidden `.<formatted FASTA>.fasta-boundary-repair.json` records the
  source and output SHA256 hashes and insertion offsets in the decoded
  input stream. Downloaded and curated source files are retained.
- ordinary genome formatting (FASTA or GenBank/EMBL) uppercases IUPAC DNA
  bases and replaces each other sequence character (such as `-`, `.`, `?`,
  `X`, or `U`) with one `N` after stripping whitespace. Coordinates and raw
  source files are preserved. CDS reconstructed from a FASTA and GFF uses
  the same normalized genomic bases. Explicit byte-preserving paired-curation
  inputs are unchanged,
- with a paired GFF and genome, ordinary formatting automatically repairs
  evidenced UTR contamination and incorrectly exported partial-CDS frames before
  selecting the longest isoform. It uses the same transcript's genomic CDS,
  exon boundaries and coherent phase recurrence; a stop-free alternative frame
  alone cannot establish a correction. Partial-frame corrections trim the
  corresponding GFF CDS boundaries and recompute standard GFF3 phases. These
  CDS repairs do not edit the genome or source files. This runs independently of
  `GG_INPUT_RUN_GENE_MODEL_RESCUE`, including provided and GFF-derived CDS,
- a uniquely bound CDS model with complementary or inconsistent numeric phase
  fields is converted to standard GFF3 phases under the genomic sequence and
  coding-frame proof described above. This phase-only correction preserves
  bases, coordinates and IDs, and is recorded separately from sequence changes,
- `*.fa.gz.cds-normalisation.json` records source/output SHA-256 hashes,
  translation code, corrections, GFF coordinate changes and unresolved records.
  Translation exceptions, pseudogenes, ambiguous phase conventions and
  unexplained internal stops retain their supplied sequences and are reported
  as `retained_unresolved`; stops are never deleted or masked. The species
  summary records correction/unresolved counts before isoform selection and
  `cds_genetic_code`. `--genetic-code` defaults to 1; input generation forwards
  `GG_COMMON_GENETIC_CODE`. Changing sources, code or implementation invalidates
  the normalisation audit. A missing/stale audit must be regenerated before
  publishing its paired corrected GFF,
- CDS are padded to codon-length multiples after correction and representative
  selection; transcript-level redundancies are collapsed at gene level.
- formatted GFF gene IDs are conservatively repaired against the final CDS IDs by default
  (`--gff-repair-mode safe`). Only unique, collision-free mappings are applied; the
  downloaded/source GFF is not modified. Use `off` to preserve source identifiers or
  `strict` to reject ambiguous repair candidates.
- each formatted source GFF has a neighboring `*.gff.gz.repair.json` audit containing
  the old/new gene IDs, reasons, changed references, ambiguity/collision counts, and
  input/output fingerprints used for cache invalidation.
- overlapping parts of one explicit CDS ID/Parent receive
  `gg_source_overlap=confirmed` only when their ordered genome sequence exactly
  matches a complete publisher CDS with the same feature identity. The repair
  audit records source hashes, coordinates and matched CDS IDs. Missing evidence
  or a mismatch leaves the overlap unconfirmed; normal strict validation still
  rejects it. This marker does not assert ribosomal slippage or another biological
  exception, and source-supplied markers are not trusted.
- when taxonomy cache preparation succeeds, the generated
  `gg_input_generation_species.tsv` also includes:
  - `taxid`
  - `nuclear_genetic_code_id` / `nuclear_genetic_code_name`
  - `mitochondrial_genetic_code_id` / `mitochondrial_genetic_code_name`
  - `plastid_genetic_code_id` / `plastid_genetic_code_name`

### Materializing generated inputs for downstream workflows

Artifact provenance intentionally rejects symlinked input directories. When
generated input directories were linked from `workspace/input` to
`workspace/output/input_generation`, replace those links with verified regular
directories before running a downstream workflow:

```bash
python workflow/support/materialize_workspace_inputs.py apply \
  --workspace workspace \
  --backup-root .recovery/input-materialization \
  --name species_cds \
  --name species_cds_fx2tab \
  --name species_gff \
  --name species_genome
```

The helper accepts only the tracked input names and their corresponding
generated sources inside the same workspace. It rejects redirected or nested
symlinks, stages regular hardlinks (or copies across filesystems), verifies a
content digest before and after the atomic switch, and preserves every original
symlink plus a receipt under `--backup-root`. Run the same command with
`verify` in place of `apply` before submitting the downstream workflow.

Download-first workflow (manifest driven):

```bash
python workflow/support/format_species_inputs.py \
  --provider all \
  --download-manifest /path/to/download_plan.xlsx \
  --download-dir workspace/output/input_generation/tmp/input_download_cache \
  --species-cds-dir workspace/output/input_generation/species_cds \
  --species-gff-dir workspace/output/input_generation/species_gff
```

Manifest required columns:

For 1KP, use `provider=onekp`, the original four-letter sample code as `id`,
and an explicit curated `species_key` when a published name has changed. The
resolver uses the official CNGB sample index and downloads the published
`CODE-translated-nucleotides.fa.gz` CDS. It records the reported species and
sample code in the resolved manifest, rejects flagged or unknown sample identities,
and keeps translated proteins separate from nucleotide inputs. An explicit
`cds_input_type=transcriptome` selects `CODE-SOAPdenovo-Trans-assembly.fa.gz` and sends
it through the native audited ORF extractor. This is useful when the published
translated CDS set is incomplete. The four-letter 1KP sample `id` is sufficient;
the planner accepts it without requiring a redundant explicit `cds_url`, and
staging verifies the sample through the official provider resolver.
There is no automatic source switch after a
validation failure; the input kind and source remain frozen in the manifest/plan.
For explicitly declared transcriptomes, standard Trinity IDs ending in `_iN`
are grouped by their full `TRINITY_DNn_cn_gn` gene ID, retaining the longest
extracted CDS per gene. Other identifier patterns remain unchanged.
When a new plan changes a species from supplied CDS to transcriptome input,
that species is computed afresh; verified compatible species in `resume_from`
can still be reused. Changed donor files, plans and source identities remain errors.
When input validation is required, donor formatting without a current validation
checkpoint or a verified worker completion is recomputed from its original inputs.
This avoids carrying an intermediate result from a failed validator into a new plan.
Explicit local/public `cds_url` values remain supported for verified sources.

- `provider` (required; first column in XLSX templates)
- `id` (required; second column in XLSX templates)
- `species_key` is optional
- either `cds_url`, `gbff_url`, or the pair `gff_url` + `genome_url` (or `id` to auto-resolve provider-specific URLs when supported). The legacy-named `gbff_url` field accepts GenBank/GBFF and EMBL flatfiles (`.embl[.gz]`).
  - for `provider=ncbi`, when `species_key` is omitted and `id` is given, `species_key` is inferred from NCBI species metadata (e.g. `Homo_sapiens`).
  - `provider=ncbi` accepts both `GCF_*` and `GCA_*` assembly accessions and auto-resolves NCBI assembly URLs.
  - for `provider=ddbj`, `id` can be a DDBJ BioProject accession (for example `PRJDB15739`), a WGS master accession (for example `BAAHMP000000000`), or a DDBJ BioProject URL.
    - the resolver follows the public DDBJ Search API to find the `insdc-master` accession, then downloads the anonymous-FTP WGS flatfile (`GBFF`) and derives genome/GFF/CDS from it.
  - for `provider=coge`, `id` must be CoGe `genome_id` (numeric `gid`), and CDS/GFF/Genome URLs are auto-built.
    - automatic URL resolution requires matching genome metadata with `restricted=false`; private, missing, mismatched or deleted records stop before annotation/sequence exports.
    - parentless exported CDS fragments are joined using their stable `coge_fid` and exact source `Name`; conflicting names, chromosomes or strands are rejected. Safe GFF formatting normalizes their `Name` and `CDS` aliases with the same identifier rules as the derived CDS; collisions after normalization are rejected.
  - for `provider=cngb`, built-in inference resolves CNGB assembly IDs (`CNA...`, `cngb:...`) or linked `GCA/GCF` accessions and maps to downloadable assembly files.
  - for `provider=gwh`, `id` can be a `GWH...` accession (for example `GWHIGRM00000000.1`), a GWH assembly show URL, or a GWH folder/index URL.
    - accession-only inputs first try the public GWH download tree and then fall back to `gwhSearch/api -> /Assembly/.../show` when directory listing is unavailable.
  - for `provider=citrusgenomedb`, `id` can be a Citrus Genome Database organism page URL (for example `/organism/5799`) or an analysis page URL (for example `/Analysis/2530647`); the resolver discovers public genome/GFF/CDS downloads from the selected page.
  - for `provider=figshare`, `id` can be a public figshare article URL or numeric article id; the resolver uses the figshare article API to discover file downloads.
    - for multi-file articles, set one or more of `cds_filename`, `gff_filename`, or `genome_filename` to select the exact files within the article.
    - when a selected Figshare file is an archive, set the matching `*_archive_member` column to the path of the data file inside it; `.zip`, `.tar.*`, and `.rar` archives are supported.
  - for `provider=plantgarden`, `id` can be a PlantGARDEN species/genome/download URL (for example `/en/list/t64480/genome/t64480.G001`); the resolver follows the PlantGARDEN assembly page to the public download index and discovers CDS or transcript FASTA together with GFF/genome files when available.
  - for `provider=plantaedb`, `id` can be a PlantaeDB species page URL (or a relative PlantaeDB `/taxa/...` path); the resolver extracts the linked NCBI `GCA/GCF` assembly accession and delegates to the NCBI resolver.
  - for `provider=flybase`, `provider=wormbase`, `provider=vectorbase`, `provider=fernbase`, `provider=veupathdb`, and `provider=dictybase`, `id` can be resolved via explicit URL columns or `GG_<PROVIDER>_*_URL_TEMPLATE`.
  - for `provider=insectbase`, `id` can be an `IBG_*` genome identifier (for example `IBG_00001`), and the resolver uses the InsectBase genome detail API to derive CDS/GFF/genome downloads.
  - for `provider=oryza_minuta`, set `id=gramene_tetraploids`; the resolver downloads the public Gramene `oryza_minutabb` and `oryza_minutacc` CDS/GFF/genome bundles and merges them into one species-level bundle automatically.
  - for `provider=direct`, set explicit `cds_url`, `gbff_url`, or `gff_url` plus `genome_url`, or provide an index-style URL in `id` that exposes downloadable files.
    When a URL points to a shared archive, use `cds_archive_member`, `gff_archive_member`, and/or `genome_archive_member` to name the member to extract.
  - for `provider=ensembl`, `provider=ensemblplants`, `provider=ensemblmetazoa`, and `provider=ensemblprotists`, `id`-only URL inference is supported via:
    - provider defaults (for example, Ensembl or division-specific EnsemblGenomes index discovery),
    - or env templates: `GG_<PROVIDER>_CDS_URL_TEMPLATE`, `GG_<PROVIDER>_GFF_URL_TEMPLATE`, `GG_<PROVIDER>_GENOME_URL_TEMPLATE`,
    - and optional page template: `GG_<PROVIDER>_ID_URL_TEMPLATE`.
  - for `provider=fernbase`, `id`-only URL inference can also resolve from FernBase FTP directory discovery.
  - for `provider=veupathdb`, `id`-only URL inference resolves from the VEuPathDB `GenomeDataTypes` service and derives CDS from the corresponding `AnnotatedCDSs.fasta` download.
  - for `provider=dictybase`, `id`-only resolution can use `GG_DICTYBASE_*_URL_TEMPLATE`; explicit URL columns are also supported.
  - for `provider=local`, `id` can point to a local species directory (or set explicit local file paths) and formatting starts from local files.
  - when `cds_url` is blank but both `gff_url` and `genome_url` are available, `format_species_inputs.py` derives CDS sequences from the annotation and genome FASTA during formatting.
  - when only `cds_url` is available, formatting proceeds with CDS output only and leaves GFF/genome outputs empty.
  - `provider=phycocosm` and `provider=phytozome` are not supported in `--download-manifest`.
    Use `--input-dir` for local raw-file formatting only.

Optional columns:

- `species_key`
- `cds_archive_member`, `gff_archive_member`, `gbff_archive_member`, `genome_archive_member`
  (optional paths inside `.zip`, `.tar.*`, or `.rar` archives referenced by the corresponding `*_url`)
- `cds_filename`
- `gff_filename`
- `gbff_filename`
- `genome_filename`
- `fernbase_confidence_mode`
  (`high-confidence only` or `high-low combined`; only used for legacy FernBase releases
  that publish separate `highconfidence` and `lowconfidence` CDS/GFF files)
- `cds_url_template`, `gff_url_template`, `genome_url_template`
  (`{id}`, `{species_key}`, `{provider}` placeholders)
- `local_cds_path`, `local_gff_path`, `local_gbff_path`, `local_genome_path`
  (for `provider=local`)
  - `local_gbff_path` also accepts an EMBL flatfile; the field name is retained
    for manifest compatibility.
- `cloned_cds_fasta`, `cloned_cds_sha256`, `cloned_cds_ids` select optional
  [coupled cloned-CDS model replacement](#cloned-cds-model-replacement).

### Cloned CDS model replacement

Supply `cloned_cds_fasta` and its exact lowercase SHA-256 in a species manifest
row alongside source CDS, GFF and genome inputs. The FASTA path can be absolute,
relative to the manifest, or a local `file:` URL. For a mixed reference/clone
FASTA, set `cloned_cds_ids` to a JSON array of the experimentally confirmed
FASTA IDs belonging to that species, for example `["clone_A", "clone_B"]`.
An empty selector uses every record; confirm their species and experimental
identity before enabling it. IDs are the first whitespace-delimited header
tokens. Each selected sequence must be a complete, unambiguous CDS with start
and terminal stop codons, without internal stops, under the configured genetic
code. Partial reference sequences can remain unselected in the same file.
For a supplied mRNA with a verified CDS span, append `CDS=9-1085` (one-based,
inclusive) to its header. The native CDS extractor uses that declared span
before complete-CDS validation; it does not guess an ORF for a cloned record.
Keep the received original and the source of the coordinate annotation.

Set `cloned_cds_longer_only_ids` to a JSON array of selected clone IDs when those
records should replace an existing model only if their extracted CDS is longer
than every matched source CDS. Equal or shorter records are retained as
`not_longer` in the audit. The comparison uses CDS length, excluding mRNA UTRs.

The standard single and species-array routes translate and map the selected
clones with miniprot, then reconstruct their spliced genomic CDS. Automatic
replacement requires one complete genome-identical coding path per clone,
valid splice sites/phases, and explained same-strand source models. Both an
N-terminal fragment model and a separate C-terminal model are removed when their
coding blocks belong to that path. All transcripts/features of those source
genes and their corresponding CDS records are replaced together. Intronic,
opposite-strand and neighbouring genes remain. An overlapping model with coding
bases outside the clone path, a shared feature with a retained gene, or competing
clones stops replacement for review.

Large references are searched in complete-contig batches. New plans default to
`cloned_cds_index_batch_bases=auto`: use the smallest finite GeneGalleon tool/job,
Slurm or effective cgroup memory limit, reserve 25%, then allow 512 MiB plus
64 MiB per thread and an estimated 16 bytes per indexed base. This is a
conservative heuristic, not a guaranteed peak bound. Without allocation evidence,
the target is 250 million bases and the budget is explicitly unknown. A positive
integer remains supported as an additional target ceiling. Frozen older numeric
plans retain that ceiling. A single contig may exceed the target, but an estimated
budget overflow stops before indexing; request more memory for that contig.
Contigs are never cut across gene models and alignment parameters are unchanged.

Verified per-batch GFFs, command logs, peak-RSS metrics and SHA-bound receipts
persist under the curation root's `.cloned_search/` directory, outside the final
stage's temporary publication directory. Restarting with identical inputs, tool
bytes and search settings reuses complete verified batches. Incomplete or corrupt
batches are rebuilt. A smaller allocation refines only unfinished groups; plan
history is retained. Changed sources, selected queries or implementations cannot
reuse another search's results. Temporary batch FASTAs are removed after each
attempt. Failed attempts and SIGKILL remnants are diagnostic, never complete.

Every reference contig must be covered, and candidate uniqueness is checked
across all batches before publishing the coupled CDS/GFF results. Publication
remains atomic through the standard verified stage. `index_batches.json` records
allocation evidence, batch receipts, metrics and complete/partial coverage.
Changing the explicit batch option changes the frozen task/cache identity.

The default `cloned_cds_unresolved_policy=error` stops for an unmapped,
ambiguous or search-cap-limited clone. An explicit `retain_source` policy
records that clone in `audit.json:skipped` and keeps the source models instead;
uniquely resolved clones still undergo all coupled CDS/GFF checks. This does
not permit approximate genomic CDS, guessed coordinates or CDS-only overrides.
The received clone remains available as reference evidence. Native subset
exports accept the same two options through `cloned_cds_options`, preserving
source URLs and clone selectors for a newly prepared plan. Conflicting clones
and unexplained overlapping source models still stop for review.

Source gene feature IDs are resolved through the native CDS ownership index:
`gene-...` feature prefixes and distinct `locus_tag` identities do not leave old
CDS behind. Ambiguous or shared retained/replaced ownership stops replacement.
Every generated gene, transcript, exon and CDS ID is checked against existing
feature IDs before publication.

The output contains a coupled CDS/GFF bundle with gene, mRNA, exon and CDS
features, followed by ordinary native formatting and validation. New gene IDs
start with `gg_clone_`; GFF attributes record the clone ID and replaced gene IDs.
Transcript extents cover the supported CDS only; UTRs are not inferred. The
species summary's `cloned_model_audit_path` links to candidate coordinates,
removed CDS IDs and the old-to-new model mapping. Original source files are
preserved. Coupled source files and an exact reference-genome copy remain with
the audit for subsequent native ownership checks, including after temporary
download-cache cleanup; account for that genome copy in disk provisioning.

Multiple complete loci, incomplete clones, frameshifts, or any clone/reference
nucleotide difference (including a synonymous difference) require review;
there is no automatic best-hit or CDS-only fallback. Failed stages retain their
alignment logs and candidate audit when mapping has completed. A clone from a
different allele or assembly therefore needs explicit reference reconciliation
before it can become a genome-backed model. Transcriptome-only inputs cannot
establish genomic coordinates. This option cannot be combined with
`paired_curation` or staged-donor reuse fields. Cross-plan format imports are
recomputed for cloned tasks, while unchanged same-plan workers reuse their
verified model bundle. Clone hashes, selections and implementation are frozen
in the plan; changed inputs require a new plan/workspace. Use `array_prepare`
to qualify and stage inputs without performing the model mapping.
Single-run cache verification also binds the model audit and retained coupled
CDS/GFF/genome sources. Missing evidence stops reuse; after diagnosing loss,
an explicit overwrite can regenerate the bundle from unchanged qualified inputs.
GFF3/GTF source records are streamed and their parent ownership is memoized once
per feature. Missing GTF parents are synthesized separately without rendering
and reparsing all source records. Complete-view export skips the ancestry walks
needed only for partial selection. Multiple clones share an index of source CDS
extents on the requested contigs/strands; exact block checks and the original
first-conflict order remain unchanged. A single clone retains direct scanning.
Ambiguous clone mappings stop with candidate diagnostics before annotation
interpretation; input hash verification still covers every declared source.

For species with only CDS or transcriptome sequences, explicitly set
`cloned_cds_mode=sequence`. This route rejects paired GFF/GBFF/genome inputs;
the default `genomic` route retains the strict coordinate checks above.
For an experimentally preferred CDS that differs from the reference, use
[`cloned_cds_mode=experimental`](experimental-cloned-cds.md) with explicitly
reviewed projection targets and gene-level clone priorities. It records nucleotide
differences and partial ends in the paired GFF/audit without modifying the genome;
it does not assert a genome-identical CDS or select an approximate best hit.
`cds_input_type=transcriptome` uses native CDSKIT ORF extraction for the source
search and for subsequent formatting. Supplied clones still require intact
CDS, or a declared CDS span. No genomic coordinates or GFF are inferred.

The sequence route searches normalized source CDS with BLASTN. Defaults require
at least 98% nucleotide identity and 98% coverage of each existing CDS in one
alignment. `cloned_cds_min_identity` and `cloned_cds_min_target_coverage` accept
explicit fractions in `(0,1]` for this route only. Matching N- and C-terminal
fragments can be replaced together when their overlapping aligned bases agree.
A complete clone that matches exactly, without gaps, inside one longer source
CDS is also supported; the audit records both query and source coverage. Multiple
targets involving that containment case are retained as ambiguous. The optional
longer-only policy still keeps an equal or shorter clone unchanged.
Distinct overlapping target sequences, competing clones, multiple qualifying
alignments, or a capped search result are retained for review. No supported
match leaves the source unchanged. The audit records every decision, target
identity/coverage/length and old-to-new mapping; removed sequences, search
alignments and any source ORF audit remain with the derived input. Original
source files are preserved. These inputs use the same standard native
single/array plan, formatting, receipt and resume paths.

When a clone is added to supplied CDS, the staged copy drops matching species
prefixes from retained identifiers so final formatting adds the prefix once.
The audit includes `retained_cds_id_map.tsv` whenever an identifier changes.
A collision after normalization stops the operation. Transcriptome inputs
and runs with no accepted clones keep their original headers.

For reviewed competing clones or an experimentally validated CDS absent from
the available sequence catalog, opt in to
[`cloned_cds_sequence_groups`](experimental-cloned-sequences.md). One explicit
representative enters the canonical CDS set; other experimental alternatives
are archived with their candidate group. A declared unplaced CDS can be added
without deleting unrelated source models. Neither case establishes genomic
coordinates or proves that a reference genome lacks the corresponding region.

XLSX template notes:

- `download_plan.xlsx` includes drop-downs for `provider` and `id`.
- `id` drop-down values are provider-specific.
- provider drop-down order is fixed, and `local` is always listed last.
- repo-curated public `provider=direct` entries can be versioned in
  `workspace/input/input_generation/direct_catalog_curated.tsv`.
- use curated direct entries for public bundles that still need explicit filenames
  or hand-vetted URLs, instead of falling back to `provider=local`.
- curated CDS/GFF entries must form one annotation bundle: transcriptome assemblies
  are not accepted as CDS-only inputs, and repeat/reduced-model GFFs are not accepted
  as the companion gene annotation.
- catalog membership identifies a usable annotation bundle, not the best or
  newest genome. A genome-source review must include already cataloged species
  and unannotated assemblies in NCBI, GWH, specialist databases and author releases.
  Verify the target taxon and compare the same primary/haplotype and ploidy
  representation before replacing a source. A newer date, chromosome label or
  scaffold N50 alone is insufficient: check actual sequence lengths, N content
  and contig continuity, and record the provenance of completeness measurements.
  Annotation/transcript BUSCO results do not establish genome completeness.
  Keep a paired reference genome and annotation together; a superior genome
  without matching annotation belongs in the genome prediction route. Freeze
  reviewed URLs, versions, filenames, sizes and checksums before submission.
- validate catalog edits with
  `python workflow/support/validate_direct_catalog.py --manifest workspace/input/input_generation/direct_catalog_curated.tsv`.
  Add `--check-remote-gff` to stream remote GFFs and reject complete files with no
  `CDS` feature; network timeouts, size limits, and archive members are reported as
  indeterminate warnings rather than content failures.
- when a generated XLSX contains a `_direct_catalog` sheet, `format_species_inputs.py`
  can fill `provider=direct` rows from that catalog at runtime even if Excel has not
  cached the formula results.
- for large provider (`ncbi`), five model-organism IDs are shown as examples (mixed `GCF_*`/`GCA_*` formats).
- for `ddbj`, `coge`, and `cngb`, IDs are example-based by default.
- for `ddbj`, `gwh`, `citrusgenomedb`, `figshare`, `plantgarden`, `ensembl`, `ensemblplants`, `ensemblmetazoa`, `ensemblprotists`, `flybase`, `wormbase`, `vectorbase`, `fernbase`, `veupathdb`, `dictybase`, `insectbase`, `oryza_minuta`, `direct`, and `local`,
  IDs can be supplied from a prebuilt `id_options_snapshot.json`.
- when no snapshot is supplied, non-large providers fall back to IDs discovered from `--input-dir`.
- drop-down IDs are shown as `ID (Species name)` for non-`local` providers.
- for `provider=local`, drop-down IDs are plain local directory/path-style IDs.
- at runtime, `id` parsing uses the token before the first space (for non-`local` providers), so labels like `GCF_000001405.40 (Homo sapiens)` are accepted.
- any other value can still be typed manually.

Use `--download-only` to fetch raw files and stop before formatting.
Use `--dry-run` to preview downloads and formatting outputs without writing files.
Use `--jobs` to set download parallelism (defaults to `GG_TASK_CPUS`, fallback `1`).
Resolved manifest rows (for example URL/template/local-path auto-resolution and filename filling)
are written to:
- `workspace/output/input_generation/download_plan.resolved.tsv`

Download concurrency safeguards:

- per-provider caps are applied even when `--jobs` is large.
- built-in defaults stay conservative by provider; FernBase and InsectBase currently default to `2`.
- override per-provider cap with:
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_<PROVIDER>` (e.g. `..._NCBI=2`).
- NCBI E-utilities calls are throttled to documented limits by default:
  - `3 req/s` without API key,
  - `10 req/s` with `GG_NCBI_API_KEY`.
- override NCBI E-utilities rate with `GG_NCBI_EUTILS_MAX_RPS`.

Optional download authentication:

- `--auth-bearer-token-env ENV_NAME`
  - adds `Authorization: Bearer <token>` from an environment variable.
- `--auth-cookie-env ENV_NAME`
  - adds `Cookie: <value>` from an environment variable.
  - use this when you already have a copied session cookie for a portal.
- `--jgi-login-env ENV_NAME --jgi-password-env ENV_NAME`
  - logs into JGI Genome Portal via the public sign-on form and derives a session cookie automatically.
  - this is suitable for non-interactive Genome Portal downloads when direct anonymous access is not available.
- `--http-header "Key: Value"` (repeatable)
  - add arbitrary request headers (for provider-specific requirements).
  - this can be used for session-cookie based portals such as JGI Genome Portal, for example
    `--http-header "Cookie: <copied_session_cookie>"`.
  - local redirect tests confirmed custom headers are preserved by the current downloader across HTTP redirects.

Practical notes for JGI Genome Portal:

- if you use `--auth-cookie-env`, set the environment variable to the cookie value only.
  - do not include the literal `Cookie:` prefix.
- copied cookies should be treated as short-lived session artifacts.
  - lifetime depends on JGI server-side session policy and may be affected by idle timeout or re-login.
- copied cookies may not be reusable across different machines or browser contexts.
  - server-side session binding can depend on more than the raw cookie value.
- before launching a large download, run a small probe first.
  - use `--download-only --dry-run` when URL resolution is enough, or a single small direct URL when you need to validate authenticated download itself.

Build a manifest automatically from an existing local dataset tree:

```bash
python workflow/support/build_download_manifest.py \
  --provider all \
  --input-dir "/path/to/raw_genomes" \
  --id-options-snapshot /path/to/id_options_snapshot.json \
  --direct-catalog-manifest workspace/input/input_generation/direct_catalog_curated.tsv \
  --output workspace/input/input_generation/download_plan.xlsx
```

This writes `file://` URLs, so you can test the full download+format pipeline locally before replacing them with remote URLs.

Use `workspace/input/input_generation/download_plan.xlsx` as the standard runtime manifest input file.
When `GG_INPUT_DOWNLOAD_MANIFEST` is unset, GeneGalleon auto-selects a single
non-empty `download_plan*` CSV, TSV, or XLSX file that contains `provider` and
`id` columns. If multiple valid manifests coexist, set
`GG_INPUT_DOWNLOAD_MANIFEST` explicitly; GeneGalleon stops instead of guessing.
Resolved/filled rows are written to `workspace/output/input_generation/download_plan.resolved.tsv`.

Interrupted HTTP downloads retain a URL-hash-guarded `.part` file. A retry for
the same URL requests the remaining bytes with HTTP Range, verifies response
length and gzip integrity, and restarts from byte zero when the server does not
honor Range requests.

Latest template distribution:

- On each push to the default branch, GitHub Actions runs `build_download_manifest.py`
  and publishes the latest `download_plan.xlsx`.
- The workflow first builds `id_options_snapshot.json` (remote provider ID choices),
  validates the curated direct bundles (including reachable remote GFF content),
  then generates `download_plan.xlsx` from that snapshot plus
  `workspace/input/input_generation/direct_catalog_curated.tsv` when present.
- If remote ID fetch fails for some providers, the workflow reuses provider entries
  from the previous `id_options_snapshot.json` release asset.
- Release asset URL (rolling latest):
  `https://github.com/<owner>/<repo>/releases/download/download-plan-latest/download_plan.xlsx`
- Snapshot asset URL (rolling latest):
  `https://github.com/<owner>/<repo>/releases/download/download-plan-latest/id_options_snapshot.json`
- Workflow definition:
  `.github/workflows/download-plan.yml`

`gg_input_generation_entrypoint.sh` wrapper:

- runs `gg_input_generation_core.sh` inside the container as a single entrypoint,
- can download provider files from a manifest and format inputs in one run,
- can validate produced `species_cds` naming, `species_gff` consistency, and CDS-to-GFF mapping compatibility,
- CDS-to-GFF mapping validation is species-parallel and accepts `validate_cds_gff_mapping.py --nthreads N` (`--ncpu` remains as a compatibility alias),
- in non-strict mode, the mapping validator records conflicting CDS phases and
  malformed UTR coordinates as unavailable structure while still checking every
  CDS/GFF identity; warnings name affected genes and stats count both issues.
  `--strict` rejects those annotations. Missing genome sequences, ambiguous
  gene identities, and other CDS-coordinate errors remain failures,
- for NCBI-format CDS headers, a conflicting header `locus_tag` may be ignored
  only when the full CDS location identifies one GFF gene, every supplied
  `protein_id` alias agrees, and no other header identity conflicts. CDS headers
  without `protein_id` additionally require `gbkey=CDS`. The grouping audit TSV
  records the ignored source `locus_tag`; unresolved conflicts still fail.
- For the `ncbi`, `refseq`, and `genbank` providers, CDS records whose only
  identity is an anonymous `lcl..._cds_N` placeholder are excluded only when
  they cannot link to the companion GFF;
  the per-record grouping audit records `excluded_anonymous_unmapped`, while
  named, ambiguous, and wrong-file mismatches remain errors,
- NCBI `lcl|..._cds_...` headers staged by a `direct` manifest can also link
  through an exact sequence ID, strand, and CDS interval match against the paired
  GFF. This recovers anonymous pseudogene CDS without editing source headers.
  Conflicting or inexact matches remain mapping failures,
- For `Arabidopsis_thaliana` TAIR12 GFF input, `safe` and `strict` GFF repair
  use the AGI locus ID for declared genes with a `TAIR12_`-prefixed AGI ID.
  The formatter applies the same mapping to the GFF feature IDs and their
  references and to the paired CDS grouping. For example, the GFF gene becomes
  `AT1G68290` and the CDS becomes `Arabidopsis_thaliana_AT1G68290`. Original
  identifiers remain in the GFF aliases and repair audit. Target ID collisions
  stop formatting,
- can optionally generate `workspace/input/species_trait/species_trait.tsv`
  from configured trait databases. See [public plant trait sources](public-plant-traits.md)
  for BROT, CPT, AlgaeTraits and BIEN acquisition and source-specific limits.

Configuration:

- edit the `### Start: Modify this block ... ###` section in
  `workflow/gg_input_generation_entrypoint.sh`,
- keep one canonical runtime manifest, or set `GG_INPUT_DOWNLOAD_MANIFEST`
  explicitly when multiple valid `download_plan*` files must coexist.
- check resolved rows at `workspace/output/input_generation/download_plan.resolved.tsv`.

Alternative runtime overrides (without editing files) via env vars:

- `GG_INPUT_PROVIDER`, `GG_INPUT_STRICT`, `GG_INPUT_OVERWRITE`,
- `GG_INPUT_REQUIRE_CDS`, `GG_INPUT_REQUIRE_GFF`, `GG_INPUT_REQUIRE_GENOME`
  (independent formatted-output requirements; each defaults to `0`),
- `GG_INPUT_DOWNLOAD_ONLY`, `GG_INPUT_DRY_RUN`,
- `GG_INPUT_DOWNLOAD_TIMEOUT`,
- `GG_INPUT_GENE_GROUPING_MODE` (`strict` or `rescue_overlap`; default
  `rescue_overlap`),
- `GG_INPUT_GFF_REPAIR_MODE` (`off`, `safe`, or `strict`; default `safe`),
- `GG_INPUT_DOWNLOAD_MANIFEST`, `GG_INPUT_INPUT_DIR`, `GG_INPUT_DOWNLOAD_DIR`,
- `GG_INPUT_SPECIES_CDS_DIR`, `GG_INPUT_SPECIES_GFF_DIR`, `GG_INPUT_SPECIES_GENOME_DIR`,
- `GG_INPUT_SPECIES_SUMMARY_OUTPUT`,
- `GG_INPUT_RESOLVED_MANIFEST_OUTPUT`,
- `GG_INPUT_AUTH_BEARER_TOKEN_ENV`, `GG_INPUT_HTTP_HEADER`,
- `GG_INPUT_SUMMARY_OUTPUT`,
- `GG_INPUT_RUN_FORMAT_INPUTS`, `GG_INPUT_RUN_VALIDATE_INPUTS`,
- trait generation:
  `GG_INPUT_TRAIT_PROFILE` (`none`, `gift_starter`, or `gbif_distribution`; default `none`),
  `GG_INPUT_RUN_GENERATE_SPECIES_TRAIT`,
  `GG_INPUT_TRAIT_SPECIES_SOURCE` (`download_manifest`, `species_cds`, or `species_tree`; default `download_manifest`),
  `GG_INPUT_TRAIT_SPECIES_TREE` (Newick input for `species_tree`),
  `GG_INPUT_SPECIES_TRAIT_OUTPUT`,
  `GG_INPUT_TRAIT_PLAN`,
  `GG_INPUT_TRAIT_DATABASE_SOURCES`,
  `GG_INPUT_TRAIT_DATABASES`,
  `GG_INPUT_TRAIT_DOWNLOAD_DIR`,
  `GG_INPUT_TRAIT_DOWNLOAD_TIMEOUT`,
  GBIF distribution preset knobs:
  `GG_INPUT_GBIF_API`,
  `GG_INPUT_GBIF_PAGE_SIZE`,
  `GG_INPUT_GBIF_MAX_OCCURRENCES_PER_SPECIES`,
  `GG_INPUT_GBIF_GRID_DEGREES`,
  `GG_INPUT_GBIF_MIN_MATCH_CONFIDENCE`,
  `GG_INPUT_GBIF_MAX_COORDINATE_UNCERTAINTY_M`,
  `GG_INPUT_GBIF_MIN_DISTANCE_FROM_KNOWN_CENTROID_M`.
- database download caps (also used by the fair in-process dispatcher;
  RefSeq/GenBank use NCBI and Ensembl variants use ENSEMBL;
  see [shared database limits](input-generation-arrays.md#shared-database-request-limits)):
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_ENSEMBL`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_PHYCOCOSM`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_PHYTOZOME`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_NCBI`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_COGE`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_CNGB`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_FLYBASE`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_WORMBASE`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_VECTORBASE`,
  `GG_INPUT_MAX_CONCURRENT_DOWNLOADS_FERNBASE`.

Trait generation preserves missing binary observations rather than converting them
to absence. Strict mode rejects output traits with no observed values before
replacing the output table. The optional stats JSON includes observed species
counts per output trait (`num_observed_by_trait`). These counts do not by
themselves establish sufficient coverage for downstream cross-validation.
Binary trait metadata and stats also report positive, negative, and missing
counts, and identify unresolved conflicts when consensus aggregation is used.
See [public plant traits](public-plant-traits.md) for reviewed name mappings
and replaying archived public source data.

Quick preset example (enable trait stage with GIFT starter config):

```bash
GG_INPUT_TRAIT_PROFILE=gift_starter bash workflow/gg_input_generation_entrypoint.sh
```

Quick GBIF observation-trait preset (no trait-plan file or GBIF login required):

```bash
GG_INPUT_TRAIT_PROFILE=gbif_distribution bash workflow/gg_input_generation_entrypoint.sh
```

These are summaries of retained observations, not estimates of the true species
range. Keep the generated metadata and quality sidecars. See
[GBIF observation traits](gbif-observation-traits.md) for local downloads, filters,
explicit analysis selection, sensitivity replay and migration from older columns.

### Gene identity and transcript FASTA inputs

Explicit GFF gene parents delimit gene groups in both provided and derived CDS
routes, including `rescue_overlap`. Reused locus labels at different loci retain
their distinct gene IDs; conflicting duplicate gene definitions and ambiguous
parents fail. Orphan model suffixes are collapsed only within a connected coding
locus. Numeric suffix inference requires an author gene stem such as
`Lavan.20G002400.1` or `Lavan.S003640.2`; ordinary numeric gene IDs stay intact.
Ordered multipart gene rows (`is_ordered=true`) may share an ID when sequence,
strand, parents and gene identity agree; their separate coordinate parts are
retained. Other conflicting duplicate gene definitions still fail. See the
[NCBI GFF3 feature-ID specification](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/).

Transcript FASTA headers with `CDS=start-end` use that inclusive interval.
GWH `Type=mRNA` inputs use their GFF exon/CDS model to remove UTRs before longest
CDS selection. Missing or inconsistent RNA identity, exon lengths or coding
coordinates fail. Explicitly declared transcripts without CDS annotation are
excluded with their IDs recorded in the grouping audit's `rna_conversion` field.

For the EMBL Btu export convention, original author gene/transcript IDs in every
model's `Note` restore the parent hierarchy and gene labels. Coordinates, phases,
protein accessions and original export identifiers are retained. The generated
annotation records the source SHA-256 and replaced gene-feature count; the raw
source stays unchanged. A missing Note or inconsistent RNA model fails. An
explicit pseudo CDS without RNA remains at its own physical locus as a pseudo
transcript, with its annotation basis recorded. Other source conventions do not
use the Btu rule. The parentless Lavan export restores genes from its documented
author gene-number / isoform-number IDs, including disjoint alternative coding
regions within the same author gene. Different contigs or strands remain separate.
Mixed naming conventions, unknown parents and inconsistent feature coordinates
fail. Formatter contract 14 rebuilds old format checkpoints.

Formatted GFF contains annotations only. Parsers stop at the GFF3 `##FASTA`
directive; embedded genomic FASTA is retained in the untouched source and the
separate genome input. Very long embedded sequence lines must not enter feature
parsing or annotation encoding audits.

Gene-ID repair checks collisions against every GFF feature type, including
alignment evidence. It retains only proposed source and target IDs; unrelated
feature IDs do not accumulate in memory. This requires a second annotation
pass and preserves the same conservative collision decisions.

A separately qualified `metadata-cached-assembly` package consumes a transferred
native getfastq cache. The handoff must bind the source preparation receipt,
completion/file SHA contracts, exact selected metadata and native file identity
index. It keeps metadata retrieval, public read acquisition and quantification
disabled, and runs native assembly, longest CDS, statistics and
`embryophyta_odb12` BUSCO. The native workflow retains its full cache validation
and resume behavior. A changed transfer index or missing native result proof
prevents an assembly completion receipt.

In protein-mode synteny, a GTF gene feature uses its explicit gene_id as
its structural identity when GFF3 ID is absent. Explicit transcript_id and
gene_id links validate child contigs, strands and bounds, including GTF files
without separate transcript rows. Conflicting identities still fail. The gene
feature provides the physical anchor; transcript/CDS spans do not replace it.
