# Synteny-guided gene-model rescue

The input-generation entrypoint enables [decision evidence](protein-evidence.md)
and [rRNA screening](rrna-screen.md) when the stage is requested.
See [stage defaults and overrides](configuration-and-common-parameters.md#gene-model-rescue-and-refinement-defaults).

## Complete CDS length at admission

The [shared floor](configuration-and-common-parameters.md#short-predicted-coding-sequences)
defaults to 93 nt including the stop. Use `plan --min-cds-nt 0` to disable
it or `plan --short-cds-exceptions reviews.tsv` for
[reviewed exact sequences](input-conventions.md#reviewed-short-cds-exceptions).
Rescue checks the validated spliced sequence after supported terminal
completion and before ranking primary and alternative paths. This covers
local and genome-wide searches, native predictions, GeMoMa, retained paths,
replay and donor-free additions. Prior adoption cannot override the gate.
A withheld path carries `short_complete_cds` in its admission reasons.

Inspect `rescued/<species>/short_cds.tsv` for worker decisions and
`augmented/short_cds.tsv` for the combined audit. The augmented view also
checks complete input CDS paths identified as OrionGeno, ANNEVO or GeneGalleon
predictions. Matching FASTA records are identified by annotation ID and exact
DNA. The source files and frozen search evidence remain intact.

The plan binds the threshold, exception contents and implementation. Use a
fresh output directory to change them. An ordinary plan may reuse compatible
raw searches via `--prediction-cache` and reassesses adoption. Admission
replay and extension plans inherit the producer settings, using 93 and no
exceptions for older plans without this policy. Direct import of a completed
worker requires matching scientific settings and policy code.

### Reuse whole-genome searches with rRNA screening

For a new screened plan, optionally pass `--prediction-cache PREVIOUS_RESCUE`
alongside `--rrna-reference`. Choose a separate output directory. The source
must be a direct screened run with its original plan. Local nomination,
screening, query generation and all admission decisions run again. Only a
verified `miniprot_predictions/SPECIES/genome.unique.gff` can be copied.
The genome, genetic code, donors, rRNA reference and policy, BLAST and
Miniprot identities, search bounds, command arguments (including CPUs),
ordered query sequences and all aliases must match. A missing checkpoint
or incompatible search triggers a fresh search. A broken checksum stops
publication. See `miniprot_search_reuse.json` in the worker output for the
decision when a whole-genome search was requested. The new run does not
write into the previous generation. No old acceptance or QC is imported.

## Admit OrionGeno models at uncovered loci

The input-generation entrypoint enables this route when OrionGeno inputs
are available. Set `GG_INPUT_GENE_MODEL_RESCUE_ORIONGENO_WITHOUT_DONOR=0`
to disable it. With the independent CLI, pass
`plan --oriongeno-without-donor --oriongeno-inputs native.tsv`.
This adds a route after ordinary rescue. It reads the
verified OrionGeno GFF on the target assembly and checks the genomic ORF,
CDS phase, splice junctions, and assembly gaps. Existing and already rescued
coding loci keep priority. The longest valid CDS per OrionGeno gene is selected
with a stable transcript-ID tie break. Competing same-strand coding loci
remain unresolved. A species without a native prediction retains ordinary rescue.

The GFF marks these additions as `rescue_admission=oriongeno_without_donor`.
`oriongeno_without_donor.json` records the decision for each native gene.
These models contribute zero donor support and leave orthology and expected
copy unassigned. Cross-species rescue and refinement retain their own gates.
To extend a completed rescue with frozen OrionGeno inputs, run
`rescue_gene_models.py oriongeno-extend --previous-output old --output new`.
This rechecks the length of prior calls, copies the verified prepared and
synteny stages, and appends the new rows to the compact model store. It does
not repeat Miniprot, DIAMOND or OrionGeno. Use a separate output directory.

## Evaluate native predictions outside nominated regions

With OrionGeno inputs, the input-generation entrypoint enables genomewide
search independently of the donor-free admission setting. Set
`GG_INPUT_GENE_MODEL_RESCUE_ORIONGENO_GENOMEWIDE=0` to disable the search.
The independent CLI's opt-in `plan --oriongeno-genomewide --oriongeno-inputs
native.tsv` evaluates each native coding isoform without same-strand CDS overlap
with the original annotation. The ordinary bounded route remains enabled for
other native paths. Species absent from a frozen native subset keep their
ordinary rescue route and receive an explicit unavailable-native audit. Every
prepared protein from the frozen selected external donor species is eligible,
including proteins classified as already represented;
`--max-genome-queries` does not cap this candidate-first search. Target proteins
cannot provide independent donor support.

DIAMOND searches unique translated proteins with `--ultra-sensitive`, no masking
or composition correction, E-value 1000 and no target cap. Exact protein matches
are also included independently of seeding. The ratio of the shorter to the
longer protein length bounds the reciprocal coverage. Search hits below the
existing minimum on that bound are counted in the native audit. The remaining
pairs pass the existing global alignment. Identical sequences share this
computation, while donor identifiers, native isoforms and genomic copies remain
distinct. No search hit means no hit under this declared search, not proof of
biological absence or an exhaustive comparison of every possible alignment.

The ordinary genomic and unanchored admission gates still apply. Actual Miniprot
mapping at the candidate locus supplies the existing native coding-structure
check; a native coordinate window does not assign synteny, orthology or an
expected copy. Missing confirmation, invalid CDS, insufficient independent donor
support or ambiguous copies remain unresolved. Previous adopted paths remain
subject to the existing explicit annotation-retention contract.

For a completed rescue, create a new generation without repeating its already
covered Miniprot searches:

```bash
python workflow/support/rescue_gene_models.py native-genomewide-plan \
  --previous-output /data/completed_rescue --output /data/expanded_rescue
python workflow/support/rescue_gene_models.py native-genomewide-prepare \
  --output /data/expanded_rescue --cpus 4
python workflow/support/rescue_gene_models.py rescue \
  --output /data/expanded_rescue --task-index 1 --cpus 4
```

The extension freezes the same sources, reference selection, per-species profiles
and cutoffs, and explicitly imports byte-verified prepared/comparison inputs.
The original Miniprot binary must match for raw prediction-cache reuse. Native
donor alignment, genomic QC and admission run freshly; no native GPU prediction
is repeated. Complete all species before the ordinary `finalize` command.

When a `source/workflow/support` archive is available in or next to
`--previous-output`, the extension tries to reuse previously validated coding
evidence. The archive must match the producer plan and prove unchanged genomic,
homology, terminal, boundary and native coding-structure decisions. An explicit
`--producer-source /archive/producer` requires this proof. With automatic
discovery, an unavailable or incompatible source uses ordinary raw prediction
revalidation. A legacy worker, or a changed UTR parser that produces different
coding paths from that species' frozen native GFF, also uses ordinary
revalidation. The plan and existing worker audits report the reuse decision.

Prepared inputs and previous worker members used as validated evidence are
freshly byte-verified. Strict rejections remain recorded. Genomewide donor
search, Miniprot structure confirmation, placement and admission on the
combined evidence all run freshly. Admitted CDS pass fresh genomic QC. Appended candidates are written in bounded
shards in ordinal order. Use `native-genomewide-plan --diagnostics summary` to
convert retained legacy diagnostic tables into counters and exportable
unresolved-query records.

During raw prediction replay and selective scans of a verified compact store, the reader uses a private
copy of the SQLite body database in the job's temporary directory when that
directory is on a different filesystem and has enough free space. It compares
the copied bytes to the frozen receipt before opening SQLite and removes the
copy on close. Raw prediction replay shares its current input verification with the
store reader so previously hashed source members need only identity checks during the replay.
Refinement uses the same temporary-copy check for the compact `revision.sqlite`
overlay before looking up its candidate bodies.
If temporary storage fills, the reader continues from the
verified source database. During admission patching, unchanged copied files
are checked against their source digests as part of the final manifest scan.

`--completed-output /data/pilot` imports the workers already complete when
the plan is made, provided their genomewide scientific scope and decision
rules match. Use `--completed-producer-source /archive/pilot` when the source
archive is elsewhere. Later workers finishing in the producer do not change
this set. Each import retains its exact producer plan and worker receipt in
`completed_native_worker_import.json`. The producer outputs are read-only.

Each worker publishes `oriongeno_genomewide.json`, accounting for every native
transcript as original overlap, invalid translation, no protein-search hit,
admitted or not admitted. Counts of native genes can overlap across categories
when their isoforms differ. They are not counts of newly adopted loci. The normal
model store and admission audit supply final locus counts and preserved evidence.

`workflow/support/rescue_gene_models.py` is an independent, restartable CLI.
Input generation optionally runs it after formatting and initial BUSCO, before
augmented CDS/GFF inputs are used in OrthoFinder. Enable it with
`GG_INPUT_RUN_GENE_MODEL_RESCUE=1`; it is off by default. Evidence-based repairs
of existing CDS models already run during ordinary input formatting, before
longest-isoform selection, independently of this flag. That step exports matching
CDS/GFF corrections and an adjacent `*.cds-normalisation.json` audit while
preserving acquired sources; see [input conventions](input-conventions.md).
The rescue flag controls synteny searches for additional models.

`gene_model_annevo_inputs` optionally supplies verified native ANNEVO candidates
to the existing nomination/admission rules. See
[ANNEVO additions and corrections](annevo-model-improvement.md) for preparation,
independent evidence, inherited refinement and masking validation.

Rescue also exports advisory start/terminal/copy evidence. Optional target RNA,
RepeatMasker and indexed DNA BAM evidence can be audited separately, including
for frozen older runs; see [model evidence](gene-model-evidence.md). Review flags
do not silently change model admission or claim experimentally confirmed function.

```mermaid
flowchart LR
  A[Formatted CDS, GFF, genomes] --> B[Initial single-copy BUSCO proteins]
  B --> T[k-mer distances and NWKIT BioNJ guide tree]
  T --> C[Freeze common references and nearest donors]
  C --> J[Audit and admit existing protein anchors]
  J --> D[Deduplicated pair comparisons and unquota self synteny]
  D --> E[Two-anchor candidate intervals]
  D --> U[Bounded missing or ambiguous donor queries]
  E --> F[miniprot and optional GeMoMa]
  U --> F
  F --> G[ORF and conflict validation]
  G --> R[Existing-locus revision candidates for refinement]
  G --> H[Augmented CDS and GFF]
  H --> I[BUSCO for changed species and downstream orthogroups]
```

## Inputs and reference selection

Provide exactly one formatted CDS FASTA, GFF3 and genome FASTA per species.
Species prefixes and IDs follow [input conventions](input-conventions.md).
CDS-to-GFF mapping is complete and unambiguous; representative isoforms are
selected with the existing synteny mapper. Existing models undergo automatic
anchor admission before comparisons. Original files are never rewritten.
Genome contig names must be unique, and every original coding-feature span and
selected anchor must lie within a matching genome contig, including species with
no candidates. FASTA indexing warnings fail the attempt and remain in its logs.
These checks detect coordinate incompatibility; they do not establish exact
sequence agreement between every original CDS and its genomic exons.

### Existing-model anchor admission

Ordinary stop-free CDS use their original translation under the species' genetic
code. For an invalid translation, two narrowly supported normalisations are
available as a fallback for legacy or externally formatted inputs, applied only
to the temporary anchor protein:

* UTR contamination requires agreement with the same model's annotated spliced
  exons, and a stop-free, in-frame genomic CDS contained within that transcript
  and the supplied sequence. At most two terminal formatter-added Ns and the
  legacy conversion of ambiguity codes to N are allowed in identity comparisons.
  If the supplied sequence matches an annotated CDS, that model takes precedence;
  a shorter ORF in another isoform cannot reclassify its internal stop as UTR.
* Partial CDS require agreement with the same model's genomic CDS and a coherent
  chain of annotated phases. Standard GFF3 skip-count phases and complementary
  frame fields are distinguished from their exon-length recurrence. Ambiguous
  single-block models require unanimous informative evidence elsewhere in the
  source GFF. Missing, inconsistent or mixed evidence cannot establish a frame.
  Only complete codons after the annotated offset are translated; omitted
  terminal bases are recorded. Newly rescued models never establish a source
  file's phase convention.

Translation exceptions, annotated pseudogenes, conflicting reconstructions and
unexplained internal stops are withheld from both anchors and donor queries.
Stops are neither deleted nor replaced with X, and a stop-free alternative frame
alone is insufficient evidence. These records remain in exported CDS/GFF and in
the original-feature overlap checks. Withholding a model is not a gene-loss call.
If no usable anchors remain, preparation fails with its admission audit intact.
New predictions still require the complete ORF and other checks below.

Admission also recognises GeneGalleon's formatted NCBI `GeneID123` identifiers
against `GeneID:123` in `Dbxref`, and GWH gene `Accession` identifiers. The
rescue mapper can match a structural `Parent=gene-X` to CDS identifier `X`,
while preserving exact identifier matches. Automatic selection excludes
feature/attribute pairs whose matched identifiers span different parent loci,
contigs or known strands. Full, unambiguous CDS-to-GFF mapping remains required. The general pairwise
synteny command retains its existing strict translation and mapping behaviour.

Admission JSON records the genomic transcript, phase decision, sequence hashes
and reasons for every normalised or excluded representative; a TSV covers all
representatives. The helper's identity and source genome hashes are frozen in
the plan, and admission files participate in prepared/finalized receipts.

All first-pass BUSCO short summaries must contain `C:`, dataset, BUSCO version,
mode and marker count (`n:`). Comparisons require the same dataset/version/mode,
marker count and dataset creation date when present. Matching lineage names
alone cannot distinguish database revisions. Complete BUSCO is
S+D, so WGD duplication does not lower the score. NWKIT `sample --method max-pd`
selects five common references among species with completeness at least 90%.
BUSCO rank breaks equal phylogenetic-diversity gains; it does not define a
weighted quality-diversity objective. Fewer than five eligible species is an
error; change the documented threshold explicitly if appropriate.

Each target also receives its three nearest species by tree distance, with
BUSCO completeness and species name as tie-breakers. Remove self and deduplicate
shared donors and unordered pairs. Every species receives an additional raw,
unquota self comparison. At 500 species this gives at most 4,000 pair assignments
when guide panels agree,
or 5,500 when alternatives are added, before deduplication and 500 self jobs,
compared with 124,750 all-pairs jobs.

The default `GG_INPUT_GENE_MODEL_RESCUE_TREE=auto` builds an unrooted guide
from **pre-rescue single-copy BUSCO proteins**, then uses its branch distances
for both nearest donors and phylogenetically balanced common references.
BUSCO's exact predicted AA sequences are saved before temporary output removal
as `species_busco_full/single_copy/<species>.json.gz`, with table/CDS hashes and
raw predicted IDs. This avoids guessing MetaEuk coordinates from sequence IDs.
Protein IDs must correspond to the full-table match, including MetaEuk's wrapped
reference/contig/strand IDs. Preservation checks that both the tables/CDS and
the raw protein files stay unchanged while reading them. All species must use
the same complete BUSCO marker universe, including missing markers.
Older full/short-table-only runs need BUSCO regeneration to supply these proteins;
no taxonomy substitute is selected silently.

The guide selects up to 200 markers with at least 80% species occupancy,
ordered by occupancy and a deterministic marker-ID hash. Each protein uses
a bottom-256 sketch of amino-acid 5-mers. For every pair, average the Mash-style
distance `min(1, -log(2J/(1+J))/k)` across matching markers, where `J` is the
intersection fraction within the bottom-k sample of the sketch union. Missing
proteins are excluded from the denominator; present proteins with no shared
k-mers count as saturated distance 1. Ambiguous residues break k-mer windows.
Pairs require at least 50 usable shared markers and 25 per diagnostic panel with
defaults. Runs with no informative branch lengths, wholly saturated marker
pairs, or a species saturated against every other species fail instead of
selecting arbitrary neighbours. The error names the affected species. These distances guide
reference choice; they are not calibrated substitution lengths or divergence dates.

NWKIT BioNJ floors negative output lengths at zero after tree inference. Two interleaved marker panels also
produce trees; their nearest-donor agreement is a sensitivity diagnostic, not
bootstrap support. When panels disagree, retain up to three additional nearest
alternatives from their union (at most six nearest donors with defaults).
Full and panel trees, pairwise distances, selected markers, diagnostics, commands,
timings and SHA-256 receipts are saved under `<rescue output>/guide_tree/`.
Per-species sketches and pairwise distances are verified and reused from a shared
cache. Changes to a verified cache during calculation abort publication;
output files are copied atomically and checked before the completion receipt.
Caches from the earlier unfenced implementation are retained and rebuilt once
under the new cache contract, so a failed computation cannot poison a retry.
Output paths cannot overlap input files. A changed request, including changes
to support-module implementations, requires a new guide output directory. Post-rescue
BUSCO never reselects donors.

| Environment variable | Default |
| --- | --- |
| `GG_INPUT_GENE_MODEL_RESCUE_GUIDE_MARKERS` | `200` |
| `GG_INPUT_GENE_MODEL_RESCUE_GUIDE_K` | `5` |
| `GG_INPUT_GENE_MODEL_RESCUE_GUIDE_SKETCH_SIZE` | `256` |
| `GG_INPUT_GENE_MODEL_RESCUE_GUIDE_OCCUPANCY` | `0.8` |
| `GG_INPUT_GENE_MODEL_RESCUE_GUIDE_MINIMUM_SHARED` | `50` |
| `GG_INPUT_GENE_MODEL_RESCUE_GUIDE_DIR` | `<rescue output>/guide_tree` |
| `GG_INPUT_GENE_MODEL_RESCUE_GUIDE_CACHE` | `<rescue parent>/busco_guide_sketch_cache` |

A C++17 kernel performs sketching and threaded pairwise comparisons.
NWKIT receives each distance matrix directly. BioNJ uses variance-weighted
distance reduction, so branch lengths, topology and donor selection can
differ from the former RapidNJ guide. The receipt identifies the method
and hashes both the NWKIT module and its native kernel. Keep frozen guides
in place and select a new guide directory when changing methods.
See `workflow/benchmarks/benchmark_busco_guide_tree.py` for a reproducible
synthetic scaling benchmark, which excludes BUSCO execution.

Set `GG_INPUT_GENE_MODEL_RESCUE_TREE` to an external tree to bypass guide creation.
The independent rescue CLI still requires explicit `--tree`; add
`--guide-tree-receipt` to consume the generated diagnostics. Its receipt must
use the same species cohort and nearest-reference count as the rescue plan;
rebuild the guide when either changes. A manually supplied
tree without positive branch lengths uses unit edges and records that choice.
If any non-root edge has a positive length, every non-root edge must have an
explicit length. Root stem lengths do not affect this decision.

The plan freezes all source hashes, genetic codes, thresholds, reference lists,
tool identities (including executable and alignment/annotation source hashes)
and comparison indices. Post-rescue BUSCO never changes this
selection. Changed inputs/settings/tools require a new output directory.

On supported Linux Lustre mounts, planning hashes each source genome, CDS and GFF
and records its filesystem, FID and flushed data version in the existing plan.
Workers reuse the SHA-256 while the same object, path and version match. A new
generation triggers a fresh content hash. Older plans and other filesystems use
fresh hashes in each worker. Publication checks cover all consumed inputs.
This also applies to new plans derived from archived raw predictions.

## Candidate and model evidence

Pair comparisons use JCVI/DIAMOND; self comparisons use JCVI/LAST alignment and
the LOCUSKIT self-scan with no quota screening. Self alignment removes
same-ID hits, preserves high-identity paralogs and disables tandem collapsing.
Pair alignment also disables tandem collapsing. The selfscan dependency uses
four anchors and chaining distance 20; `--min-anchors` and `--distance` tune
pair comparisons. A successfully scanned pair without anchors is complete
empty evidence, not a failed job or a gene-loss call.
For each chromosome pair within a block, adjacent target anchors define
intervals. Multiple donor anchors at either flank are matched in donor rank
order, maximising matched paths and minimising rank distances; all equally good
matches are retained. This keeps parallel copies when a lifted block combines
WGD segments on the same chromosome. It is a local pairing rule, not an
orthology assignment or a global copy quota. Both target and donor flanking IDs
are recorded. Donor genes between the matched flanks nominate searches.
Both directions of a self block are examined. A donor gene can nominate multiple WGD intervals;
another retained homolog elsewhere does not remove a candidate.

Each distinct interval is searched independently, batching its donor proteins.
This prevents stronger paralogs in other intervals suppressing the local hit.
The default maximum interval is 200 kb and maximum intron is 20 kb; both are
configurable. A large/rearranged/poorly anchored region can remain unexamined.
No candidate or no alignment therefore does not imply gene loss.

The default engine is [miniprot](https://github.com/lh3/miniprot), including its
embedded PAF evidence. Default homology support requires either at least 90%
donor protein coverage and 50% identity, or at least 70% coverage and 70%
identity. A hard `minimum_coverage` floor (default 0.70) and the configured
`minimum_identity` still apply. `minimum_broad_coverage=0.90` and
`minimum_lower_coverage_identity=0.70` define the stronger identity requirement
below broad coverage; setting broad coverage to zero restores a fixed cutoff.
An explicit coverage floor of 0.95 remains strict. Frozen legacy requests
without these new fields retain their fixed cutoffs when revalidated.
Automatic annotation additionally requires an intact start and terminal stop, consistent CDS
phases, canonical GT–AG/GC–AG/AT–AC splice junctions, and no assembly ambiguities,
frameshifts or internal stops. Coding introns shorter than 15 bp are held for
review by default, including OrionGeno models without a donor. A target-species
profile can set `min_intron` to a different supported minimum (at least 4 bp).
For donor-backed paths, boundary revalidation tests continuous CDS and
nearby splice alternatives against the same genomic and donor checks. If the predictor omits the terminal stop from CDS,
the actual next genomic stop is added. Incomplete termini may additionally undergo
[bounded genomic completion and donor realignment](gene-model-terminal-completion.md).
The default bound is 300 nt per end; a stop after an already aligned donor end
permits at most two actual genomic amino acids. Hard structural failures remain
failures. True partial models stay in `partial_models.json` and cannot become
intact representatives. Minus-strand
models are reconstructed in transcription order. Coverage is the fraction of
donor residues aligned to genomic residues, including split codons, excluding
query insertions; an alignment spanning both ends is insufficient. Both the
aligned fraction and query-span fraction are retained in model evidence. These are conservative
defaults, not calibrated species-independent sensitivity estimates. Coverage
and identity are separate from genomic integrity: lower donor coverage does
not permit frameshifts, internal stops or unsupported coding boundaries.
`presence_evidence` retains intact homologue support when placement, ownership
or representative choice remains unresolved. Verified ambiguous boundary paths
can support presence without resolving the chosen annotation.

Unresolved queries optionally receive a whole-genome search. Selected donor genes
without a two-anchor nomination are also screened against the existing protein
comparisons; absent, incomplete and copy-ambiguous matches nominate a bounded,
balanced extra queue. The default is 20,000 extra queries per target, and deferred
queries are explicitly recorded. Species profiles can set `max_genome_queries`
without naming individual genes. See [nomination and verified prediction reuse](rescue-additional-candidates.md).

Local and whole-genome miniprot searches explicitly use `--outs=0.5` and `-N30`.
These bounds control discovery; every returned path still passes the independent
coverage, identity, genomic ORF, splice and ownership checks. Each producer hashes
`prediction_search_contract.json` in its receipt and binds it to the frozen plan.
Older whole-genome searches at `--outs=0.99` supply neither positive predictions
nor searched-empty coverage to a new search. Historical local-search reuse
requires an audited repository implementation and executable hash, with the
frozen parent plan and worker receipt checked recursively when predictions were
inherited. Unknown legacy implementations abstain. Raw predictions are checked
again under the current acceptance policy; previous acceptance and support
decisions are never imported.

An outside or unanchored hit can become an intact homologue annotation only with
at least one independent external donor species and compatible, unique coding-locus
support by default. A stricter two-species threshold remains available. Two paralogs from one donor remain one species of support. These hits
retain `orthology=unassigned` and `expected_copy=unassigned`; annotation is not
evidence that an expected lost copy was recovered. Incompatible or ambiguous
placements remain proposals. No genomic disruption is repaired or masked.

For missing-gene annotation, donor-query uniqueness is evaluated among intact
unannotated coding loci. A hit already owned by the original annotation does
not disqualify support for one missing locus. Ownership is measured before this
decision using the original strand and CDS intervals; unknown strand remains
conservative. Multiple unannotated alternatives still disqualify that donor
query. Existing-model revision nominations retain the original all-loci
assessment, and hard sequence checks and the two-species threshold do not change.
The placement audit retains the original all-loci decision, the annotation
scope, original owner IDs for owned paths and counts of newly supported missing
annotation records. Scores and donor support are kept per coding path; locus
placement support does not establish an RNA-supported isoform, an ortholog or
the identity of an expected lost copy. A discovered intact homologue can still
be a paralog of an already annotated gene.

Original ownership uses strand and coding overlap; intron-only or opposite-strand
overlap does not by itself veto an intact coding model. A single existing owner
receives revision nominations (direct compact access or legacy
`revision_candidates.json`) for the refinement stage's normal donor,
structure and representative-adoption checks.

For [reviewed single-locus repairs](gene-model-refinement.md#reviewed-single-locus-model-repairs),
`rescued/<species>/model_repair_candidates.json` includes complete paths that
cover at least two-thirds of the sole owner's coding bases and share at least
three-quarters of their own coding bases with that owner. Paths with unchanged
coordinates are included only when their declared phases conflict. These
publications are available for review even when the prediction has an
unresolved placement flag. At loci with multiple coding transcripts, rescue also
checks overlap against individual transcript CDSs when the combined locus
intervals dilute support. Refinement assigns the resulting candidate to its
source transcript using splice and reading-frame evidence.

Rescue also searches automatically at existing loci when two or more
reference species have longer, unambiguous internal anchors in their syntenic
blocks. The reference proteins must exceed the target by at least 15 amino acids
and 10 percent. These local searches reuse the existing synteny comparisons.
Their candidates enter the single-locus publication with the anchored owner
recorded alongside the donor alignment. Where the target lacks a resolved
syntenic anchor, reciprocal protein matches from the existing comparison can
nominate the same search. These matches must cover at least 90% of the shorter
target and 75% of the donor, and both proteins must have a unique best partner.
If the block points elsewhere, a reciprocal match reaching 90% coverage of
both proteins and 50% identity can still nominate a single-owner extension.
Refinement rechecks source retention, reading frame and ownership before
adopting an extension, including [partial terminal exons](gene-model-refinement.md#automatic-single-locus-model-repairs).

Rescue also checks the same alignments for a shared N-terminal or C-terminal
deficit, or a gap inside an otherwise aligned protein. Each donor protein must
be a unique best hit for the target, with the same type of deficit in at least
two species and a matching synteny anchor in at least one. For a terminal
deficit without a matching anchor, two unique reciprocal matches on the
same side can nominate the search at 50% identity, 90% target coverage
and 65% donor coverage. Each newly nominated projection must cover at least
90% of the donor at 50% identity or better and match one coding owner.
Miniprot projects these proteins in the target gene window. An internal gap repair that relies
on this evidence requires a partial source CDS, at least 90% in-frame retention,
and target RNA supporting the revised path or each new splice. Replicated RNA
for a conflicting original splice holds the repair. Admission replay revalidates
archived projections and searches only newly nominated donor/locus pairs.

To revisit a particular annotation even when donor screening considers it
represented, supply `--model-repair-targets TARGETS.tsv` at rescue planning.
Set `gene_model_rescue_model_repair_targets` for the input-generation workflow.
The table contains `species`, `gene_id` (the original GFF locus ID), `donor`
(a selected reference species) and `query` (its prepared protein ID). Multiple
rows can support the same locus. Rescue aligns these proteins in the locus
window with at least 2 kb of flanking sequence on each side where available,
bounded by `--max-interval`. Results from this targeted search only enter the
review publication. They never enter the automatic rescue model set.

### Donor projections at existing gene boundaries

Rescue also checks existing pairwise protein alignments for two shorter
proteins covering distinct, ordered parts of one longer protein. The shorter
genes must lie on the same chromosome and strand in transcriptional order.
One target matching two donor genes can nominate a split. Two target
fragments matching one donor gene can nominate a merge. These relationships
can be ambiguous in the ordinary reciprocal correspondence table.

Each alignment must cover at least 80% of the shorter protein at or above
both 50% identity and the configured identity threshold. On the longer protein,
the second LAST interval must start and end after the first interval's
respective endpoints. For nomination only, the intervals may share one
terminal amino acid. Their union counts that residue once and must cover at
least 85% of a putative target fusion or 75% of a joined donor.
Groups with more than eight fragment partners are withheld. At least two
donor species must nominate the same target owner or pair before rescue
runs local Miniprot in the existing bounded review search. A join window
includes both fragments. This adds no genome-wide search. Multiple plausible
pairs and near-tied short-protein matches can nominate a window but cannot
vote for a change.

`rescued/<species>/architecture_projections.json` stores compact single-owner
CDS paths, checksums, donor query IDs, alignment measurements and prefilter
counts. The worker also checks validated paths from the ordinary rescue
search. Shorter pieces can enter this publication even when neither piece
alone covers enough of the source to qualify as a single-locus repair.
Multi-owner paths enter the merge publication below. Both publications
leave the augmented annotation unchanged. Conservative refinement rechecks
the genome and donor proteins before [splitting a fused model](gene-model-refinement.md#automatic-resolution-of-fused-gene-models)
or joining fragments.

Prediction-cache replay can reuse a compatible, verified local archive
when the ordered donor queries and search windows match exactly. Admission
replay rechecks archived donor and owner combinations and searches missing
windows, including wider windows for newly nominated merges. Both routes
rerun genomic validation and regenerate the candidate publications.

Rescue publishes candidates for
[split-model merging](gene-model-refinement.md#automatic-split-model-merges)
in `rescued/<species>/split_model_candidates.json`. A candidate is a validated
donor-guided genomic coding path spanning two or more consecutive, same-strand
coding owners. It must cover at least two-thirds of each owner's distinct
coding bases. Together the owners must cover at least three-quarters of the
predicted CDS. In a two-owner merge, each owner must also cover at least
one-fifth of the predicted CDS. Source coding spans must be disjoint, and an
intervening locus on the same or unknown strand blocks the merge.
The publication records the predicted CDS blocks and phases, all owner IDs,
overlap counts, the CDS checksum and donor alignment metrics and placement flags.
Each merge support hit carries its own `projection_origin`. Ordinary Miniprot
searches use `synteny_interval`, `genome_fallback` or `model_repair` for a
local search targeted to one original owner. Windows nominated by the
complementary-fragment search use `architecture`. If both searches recover
the same CDS, each hit retains its own measurements and origin. Repetition
cannot add another species vote. Prediction-cache and admission replay derive
these fields from the validated search and current target when rebuilding
the publication. An `unknown` or absent origin, including in older publications,
cannot supply ordinary bridge evidence. Older publications remain readable
under the strict projection rules.

If a predicted exon retains the entire interval between two fragment CDSs,
rescue tests the splice at those exact boundaries. It uses a spliced path for
that donor when genomic checks confirm a complete CDS with canonical splices
and the full protein alignment improves by more than the configured terminal
alignment margin while preserving donor coverage. The candidate records both
alignment scores and the original path. Rescue retains the original prediction
in its model audit.
Rescue keeps the original models in its augmented outputs. Same-locus
alternative paths require shared coding bases in the
same frame. At least 80% overlap of the shorter CDS remains a sufficient
structural condition. Lower overlap can qualify when a whole-protein alignment
has at least 90% coverage on both sides and 50% identity, and every shared
complete genomic codon maps to a homologous protein position. The start or
first exon need not be shared. Unknown/unsupported genetic codes, inconsistent
optimal projections and exceeded comparison budgets abstain. Distinct original
annotation owners cannot be merged by this similarity rule. Pairwise
compatibility across the entire coding-connected component still prevents
bridging fusions. These thresholds govern path integration separately from
donor homology support. More nearest-species support, then more donor
species, distinguishes a representative; with equal species support, an identity
advantage of at least 0.10 is required. If that rank is tied but every path is
compatible and the locus has validated support from at least one independent
external donor species, the locus is retained with all paths. The longest CDS,
then coding coordinates, supplies a deterministic primary; it remains explicitly
`representative_status=ambiguous`. Locus support is recorded separately from
each path's own donor support, coverage and identity, including in exported GFF
attributes. A predictor's presence in the evidence does not veto this fallback.
When adding native predictions creates an incompatible component, those native
additions remain proposals and the checked donor-genomic paths are resolved
independently. A native bridge cannot fuse two transferred loci. Conflicts among
the transferred paths themselves still remain proposals. Failed CDS never
become alternatives or disqualify a separate valid path. Compatible alternatives are additional
transcripts under one gene,
with one primary CDS FASTA record. They are marked as homology predictions and
pass the existing RNA/conservation adoption policy; they are not confirmed RNA
isoforms. Conflicting predictions do not suppress optional refinement.
If refinement later selects a new path, exported `source_rescue_*` gene attributes
preserve the original locus evidence. The new transcript retains only its own
path support; the old representative ambiguity is historical evidence and does
not determine the new path's status. A subsequent catalog import keeps these
two sources of evidence separate. Existing gene IDs are retained.
When reusing a compatible prediction cache, its previously adopted primary and
alternative CDS are read from their separately verified annotation publication.
Verified cache history is followed while the source-genome checksum is unchanged,
so a CDS lost before the immediate cache can still retain its annotation position.
Each ancestor is bound through the saved plan and worker-receipt checksums; the
closest producer supplies model IDs when a path appears more than once. Missing
archived history stops discovery and is recorded in `retained_annotation_sources.json`.
Available history with a checksum failure is rejected, rather than skipped.
The accepted-model reader shares the caller's live verification batch: every
consumed physical file is freshly hashed once, then checked for changes through
the end of reading and publication. This avoids duplicate hashing within one
command without trusting saved digests, changing selected records, or reusing a
verification batch across writes or subsequent commands.
Finalization also retains independently verified prepared, synteny and rescue
publications within that command. Repeated dependency guards check the observed
generations instead of rescanning all their contents. Original and native inputs
keep a separate verification scope with the source-generation policy above. Both scopes are fenced before publication and
when reusing an existing export. A later command opens a new verification scope.
They retain annotation position only after passing current genomic and homology
checks with exactly the same CDS coordinates and nucleotide sequence. Old status
never replaces these checks or adds donor support. A new conflicting prediction
cannot invalidate such a CDS or join independent existing loci. If a historical
path is absent from current valid predictions, its fixed CDS is reconstructed
from the current genome and aligned anew to its still-available current donors.
Current transfer searches finish before this reconstruction, so existing
predictor mappings retain their provenance without redundant derived candidates.
It must pass the same structural and coverage/identity policy. One optimal
traceback can establish homology for these fixed coordinates; this does not
infer new coding boundaries or reuse historical alignment metrics. These derived
candidates may align to a donor containing X. Aligned X supplies no identity,
and the target CDS must remain unambiguous. These candidates are regenerated,
rather than replayed as pristine predictor output.
Other paths remain review proposals when they conflict. Recent annotation
anchors take priority over older conflicting paths. Older bridges cannot join
independent annotations; conflicting paths from the same historical generation
remain explicit review records without an arbitrary winner. Verified prior
publications also retain each path's primary/alternative locus membership. When
the current primary and every alternative pass fresh QC and each alternative
agrees with that primary, the existing locus remains intact. Two short paths
need not overlap each other merely because both agree with a longer primary.
Separate prior loci remain separate; overlapping primary conflicts, missing
primary witnesses and ambiguous membership still use the strict conflict review.
Retention does not assign
orthology or an expected copy, and original-annotation ownership still applies.
New alternatives supported only by the target species cannot revoke a retained
CDS. In a tied component without an external donor, only the currently validated
prior paths remain annotated; the new self-only alternatives stay unresolved.
This retention is explicitly recorded and contributes no external donor support.
Identical coordinates from multiple donors are consolidated with each donor's
own coverage and identity. Accepted IDs are stable hashes of genomic exon
coordinates; neither orthogroup IDs nor run order define them.

Optional `--gemoma-jar` / `GG_INPUT_GENE_MODEL_RESCUE_GEMOMA_JAR` runs the
[GeMoMa pipeline](https://www.jstacs.de/index.php/GeMoMa-Docs) for selected donor
transcripts and target regions, using Java and tblastn. It is an explicit local
jar dependency, not downloaded at execution. Select its compatible Java with
`--gemoma-java` / `GG_INPUT_GENE_MODEL_RESCUE_GEMOMA_JAVA`. The official 1.9 jar
uses a JavaScript engine; its absence was reproduced with Java 24, and a
separately selected Java 8 was verified. This requirement should be rechecked when the jar is
updated, rather than changing the container's default JVM. Its CDS models undergo the same
ORF/conflict checks and a donor-protein alignment for coverage/identity. Use
standard genetic code 1 for this optional refinement. Ambiguous reference
transcript mappings and references requiring complementary phase normalisation
are recorded and skipped by GeMoMa; miniprot evidence remains.

### Fixed donor panel

Create a rescue plan using only the donor CDS, GFF, genome and comparable
BUSCO inputs, then run `prepare --output /path/to/panel` once. This prepares
the donor BED and proteins without running rescue or synteny. Target plans
bind the receipts for those prepared donors. Keep the panel and its sources
at their original paths.

For each target, point `plan` at its own input directories and supply
`--donor-plan /path/to/panel` and a tree containing the target and all donor
tips. Set the same `--common-references` count as the panel. Rescue uses all
panel members except the target itself; common references and the ranking of
nearby donors remain available for the existing rescue evidence rules. The
target and panel must use comparable BUSCO results. If the target itself is in
the panel, use the same frozen input paths and settings for that species.

Input generation exposes this as
`GG_INPUT_GENE_MODEL_RESCUE_DONOR_PLAN=/path/to/panel`. Use an explicit
`GG_INPUT_GENE_MODEL_RESCUE_TREE`, since the automatic guide only sees inputs
in the target workspace. Use the resulting augmented publication directly in
[fixed-panel refinement](gene-model-refinement.md#use-the-same-fixed-donors-for-rescue-and-refinement).

To screen rRNA-like evidence, pass the same `--rrna-reference` FASTA to
the donor and target plans. For input generation, set
`GG_INPUT_GENE_MODEL_RESCUE_RRNA_REFERENCE`. See the
[scope, audit files and restart rules](rrna-screen.md).

## Commands and outputs

```bash
python workflow/support/rescue_gene_models.py plan \
  --cds-dir workspace/output/input_generation/species_cds \
  --gff-dir workspace/output/input_generation/species_gff \
  --genome-dir workspace/output/input_generation/species_genome \
  --busco-dir workspace/output/input_generation/species_cds_busco_short \
  --tree initial_species_tree.nwk --output workspace/output/input_generation/gene_model_rescue

python workflow/support/rescue_gene_models.py run \
  --output workspace/output/input_generation/gene_model_rescue --cpus 4
```

`run` executes all comparison jobs, all species rescue jobs and finalization.
Alternatively use `synteny --task-index N`, `rescue --task-index N` and
`finalize` independently. Indices are one-based and frozen. `status` reports
pending jobs. `--cpus` is the total CPU budget for one CLI worker. Independent
intervals run concurrently within that budget (one thread per interval by
default), with bounded pending work and results collected in input order.
`--interval-workers N` selects fewer concurrent intervals and divides the CPU
budget between them. All genome extraction uses the submitting thread's FASTA
handle. Parallelism across species is supplied by the scheduler.

Whole-genome fallback searches each exactly identical protein sequence once.
`genome_query_mapping.tsv` maps every original candidate to its representative;
`genome_prediction_query_mapping.tsv` records the aliases actually searched by
this worker, separately from inherited search coverage. Raw unique evidence is
in `genome.unique.gff`. Expansion restores original query order, names and model
IDs while streaming into the usual reader and QC. Every candidate keeps its own
expected interval, donor/flanks and acceptance checks, including identical
proteins nominated at different loci.

New plans default to `--model-storage compact`. Versioned compressed JSONL
shards share exact sequence/prediction bodies, while each candidate keeps its
own evidence, quality checks, status and order. Accepted and revision models
have direct access; partial evidence references the original records. Rejected,
partial and no-hit evidence remains available for cache reuse and gene-loss
audits. Readers also accept existing `models.json`, `partial_models.json` and
`revision_candidates.json` publications. `--model-storage legacy` writes those
three arrays explicitly. Input generation forwards these choices through
`GG_INPUT_GENE_MODEL_RESCUE_MODEL_STORAGE=compact|legacy`.

New compact publications write the already compressed JSONL shards into one
`model_store/models.zip` per species, using ZIP STORE. The manifest retains
individual shard paths, order and hashes, and the producer receipt binds the
physical ZIP. SQLite bodies and overlays remain directly accessible. Current
readers stream the ZIP or earlier loose shards, so existing results need no
migration. Use a ZIP-aware GeneGalleon runtime for newer publications.

For a closed worker with no consumers pinned to its receipt, convert its loose
shards offline with:

```bash
python workflow/support/archive_rescue_model_store.py /path/to/rescued/Species \
  --writers-and-receipt-consumers-stopped
```

This verifies the ZIP members against the original receipt before retiring the
loose shards and publishes a new receipt generation. Repeat the same command
to resume an interruption. For offline restoration, verify and restore the
loose members from `models.zip`, then restore the exact `manifest` and `receipt`
bytes (base64) saved in `model_store/.model-store-loose-layout.json`. Existing
dependent publications require their original receipt generation.

For a pinned historical worker, stop writers and readers using an older
runtime, then run the same command with `--preserve-receipt RECEIPT_SHA256`.
The command verifies every ZIP member against the original receipt and stores
the shards in `model_store/legacy-models.zip`. The original receipt, manifest
and frozen scope keys stay byte-identical. A compatible reader verifies the
contents directly in the ZIP. To use the original runtime again, add
`--restore-loose-shards` to the same command to restore the exact shard bytes
before restarting it. OrionGeno admission can reuse that ZIP without
expanding its shards, including when no models are admitted.

Successful predictor input FASTAs and expanded genome GFF are omitted by
default. Small records retain coordinates, input-sequence hashes, donor/query
mappings and search flags. Compact rescue writes interval GFF and logs into
`intervals.zip`, and its receipt verifies the ZIP. Only the bounded set of
pending windows uses directories in the process temporary area. On a cluster,
place the temporary area on node-local storage. Failed searches retain the
failed window's actual inputs with its diagnostics. `--retain-search-inputs`
(input generation: `GG_INPUT_GENE_MODEL_RESCUE_RETAIN_SEARCH_INPUTS=1`) keeps the
traditional interval directory layout, including successful inputs and the
combined diagnostic FASTAs. Existing directory-based receipts remain valid. The following commands create new,
verified exports without changing a completed producer or its receipt:

```bash
python workflow/support/rescue_gene_models.py export-search-inputs \
  --output /data/gene_model_rescue --task-index 1 \
  --destination /data/search_input_review --combined --cpus 4

python workflow/support/rescue_gene_models.py export-models \
  --output /data/gene_model_rescue --task-index 1 \
  --destination /data/legacy_model_export --cpus 4
```

The search export regenerates exact interval inputs from frozen genome and
prepared proteins. `--combined` also creates `regions.fa`, `queries.fa`, the
full unresolved-query FASTA and expanded genome GFF. It verifies reconstructed
sequence/GFF hashes and rechecks source and producer receipts before publishing
an export receipt. CLI export destinations must not exist and must be outside
the rescue output, including paths reached through symlinks. Legacy model exports
contain all three arrays and their own provenance receipt. Automatic compression
uses zstd when its Python module is available, otherwise gzip; the manifest
records the selected codec. Shards have a bounded target size, though a single
record can exceed it.

For targeted inspection, `rescue_model_store.iter_models(..., model_ids={...})`
restores only matching `model_id` values, retaining their source order and all
duplicate evidence records. Exhaust the iterator: it still verifies all raw
shard bytes, the full body database and the enclosing producer generation.
Only selected bodies are decompressed and layout-validated; omit `model_ids`
for a full record-layout audit. Existing publications need no rewritten index.
`workflow/benchmarks/benchmark_rescue_model_selection.py baseline` and `selected`,
run through the normal runtime wrapper, reproduce a 35,000-candidate synthetic
comparison with full input hashing and exact ordered output fingerprints.

Within one immutable genome and genetic-code context, raw DNA validation also
reuses exact candidate-independent results through a bounded cache (8,192 entries,
32 MiB of conservatively accounted Python objects). Candidate evidence, terminal
completion, placement and donor support are evaluated independently.
`raw_validation_memo.json` records hits, misses and the measured cache bounds.

| Output | Meaning |
|---|---|
| `plan.json`, `references.tsv`, `selection.nwk` | Frozen sources, selection and sparse job graph |
| `prepared/SPECIES/` | Admitted proteins, BED, ID map and original-source metadata |
| `prepared/SPECIES/genes.anchor_admission.json`, `.tsv` | Existing-model decisions, evidence and counts |
| `synteny/comparison_NNNNNN/` | Raw anchors, all blocks, commands and logs |
| `rescued/SPECIES/candidates.json` | Donor gene, flanks, interval, orientation and comparison |
| `rescued/SPECIES/model_store/`, `diagnostics.json` | Complete ordered models, direct accepted/revision access, partial references and counts of statuses, rejection reasons and quality flags |
| `rescued/SPECIES/unresolved_queries.tsv.gz` | Candidate IDs and donor queries for searches that returned no alignment, when present |
| `rescued/SPECIES/local_search_inputs.jsonl.gz`, `genome_search_inputs.jsonl.gz`, `search_inputs.json` | Reversible successful-search input descriptions, source hashes and expanded GFF hash |
| `rescued/SPECIES/genome_search_nomination.json`, `placement_audit.json`, `prediction_reuse.json` | Extra-query limits, unassigned placement decisions and verified search reuse |
| `effective/SPECIES/` | Validated per-species augmented inputs, ready for BUSCO workers |
| `augmented/species_cds`, `augmented/species_gff` | Original records plus accepted new models |
| `augmented/inputs.tsv`, `summary.json` | Explicit effective input paths and model counts |
| `augmented/anchor_admission/SPECIES.json`, `.tsv` | Admission audits after full export validation |
| `qc_report/before_after.tsv` | Initial/post-rescue BUSCO and changes, after the input-generation QC stage |

New exports default to `SPECIES.rescue.cds.fa.gz` and `SPECIES.rescue.gff3.gz`.
Use the paths in `augmented/inputs.tsv` for compressed and plain exports.
Exported FASTA keeps all original IDs, headers and sequences. GFF keeps all
original features, including any embedded FASTA. New transcript/gene IDs follow
the source mapping granularity. Finalization checks full CDS-to-GFF mapping and
frozen genome hashes. Point downstream input directories to the **augmented**
CDS/GFF directories together; using first-pass CDS silently omits rescued models.
The usual input-generation outputs themselves are not automatically installed
into `workspace/input`, and the rescue stage preserves that convention.

Input generation reruns BUSCO only for changed species, in a separate `qc/`
namespace, reusing first-pass tables for unchanged species. The independent CLI
can validate externally generated post-rescue summaries with
`qc --busco-dir DIR --output DIR`. That command checks comparability and writes
the before/after report; it does not invoke BUSCO itself.
QC report inputs and BUSCO summaries are hashed before reading and checked again
before publication. Worker completion likewise freezes model/export/QC files
before checking comparability and rechecks files and dependencies before writing
its receipt. Concurrent replacement therefore cannot publish a completed receipt
for evidence different from that checked.

Per-job locks and hashed receipts support retries. Results are published only
after successful computation; failed attempts retain their logs in `.failed`
directories and leave previous completed output intact. Genomic indexes are
scratch within one species attempt. Successful interval/model evidence persists.
A publication journal records replacement of an existing result and the expected
new job key. After SIGKILL,
the next attempt under the same job lock restores the previous directory or
retains a verified new directory with the matching key and removes its backup.
An invalid new result, including one with another job's receipt, is quarantined.
Unsafe or malformed journal paths fail without recovery writes.
This covers process interruption; power-loss durability is not established.
Comparison receipts bind prepared annotations; model receipts bind comparisons
and prepared annotations. Dependencies are checked again under the stage lock
before reuse and after computation, so replacements during a job invalidate
publication. Finalization also checks frozen inputs after export.
Finalization verifies comparison and prepared-annotation outputs as well as
model receipts. Malformed receipts and receipts belonging to other jobs are
pending work. Effective-input validation errors fail before QC dispatch; final
aggregation reuses verified worker QC even if `overwrite=1`. Array retries
check the full dependency chain, including comparisons repaired successfully
before the retry, instead of trusting a worker receipt alone.

The entrypoint keeps comparisons local until the last successful stage by default.
With retained intermediates or the standalone CLI, the shared cache defaults to
`OUTPUT_PARENT/gene_model_rescue_comparison_cache`. Override it with
`--comparison-cache DIR` or `GG_INPUT_GENE_MODEL_RESCUE_COMPARISON_CACHE`.
Cache keys bind both BED/protein files, species/direction, pair/self mode,
comparison settings, comparison implementation and relevant upstream sources
and binaries, including both `lastdb` and `lastal`. The complete JCVI and
LOCUSKIT Python implementation and compiled extensions are hashed, so an
editable support-module change invalidates reuse even without a version bump.
Python and the numerical/sorting dependency versions also form part of the key.
Plan IDs, reference-selection changes and unrelated rescue
thresholds do not invalidate identical comparisons. GFF metadata edits can reuse
a comparison only after the new plan prepares and verifies identical BED/protein
files. The full frozen input and per-plan dependency checks remain in force.
Locked, verified cache outputs are copied and rehashed into each plan; writable
files are never hard linked. Cache writers on separate nodes coordinate using
atomic shared-filesystem operations. Corrupted entries are recomputed with the
usual atomic publication and failure diagnostics. Existing results without cache keys
remain valid within their original plan and are not relabelled for another plan.
Updating the implementation/tool identities requires a new rescue output plan;
finish an active plan with its frozen source. Older shared cache entries remain
on disk and cannot match the strengthened keys.

## Array input generation

```bash
python workflow/gg_input_generation_array.py \
  --task-plan /path/workspace/output/input_generation/tmp/task_plan.json \
  --rescue --cpus 4 --memory 32G --max-running 8 --submit
```

Species rescue resources can be set independently from formatting and synteny:

```bash
python workflow/gg_input_generation_array.py \
  --task-plan /path/workspace/output/input_generation/tmp/task_plan.json \
  --rescue --cpus 4 --memory 32G --max-running 8 \
  --rescue-cpus 8 --rescue-memory 64G --rescue-max-running 6 --submit
```

The example permits up to 48 CPUs and 384 GB for species rescue; select counts
that fit the site and other jobs. Omitted rescue resource overrides retain the
existing `--cpus`, `--memory` and `--max-running` behaviour. The independent
interval-worker override is `GG_INPUT_GENE_MODEL_RESCUE_INTERVAL_WORKERS`;
zero uses task CPUs automatically. Scientific defaults are unchanged.

This adds `rescue_synteny` comparison arrays, `rescue_models` species arrays and
`rescue_finalize` after the initial prepare/worker/finalize chain. Initial
finalization is waited on so reference selection and task counts exist before
submission. Use `--rescue-output` for a custom output location. All settings use
the normal `GG_INPUT_*` forwarding registry. External trees, jars and Java
installations must be reachable at their configured paths inside the runtime;
bind an external Java installation as a directory, including its libraries.
`--retry` checks receipts and refuses
submission while rescue jobs are active or scheduler status is unavailable.
Each species worker also performs its post-rescue BUSCO and publishes a receipt
only after both model export and QC succeed; shared finalization verifies/reuses
these outputs. A failed BUSCO therefore cannot make a model worker look complete.
Worker receipt file paths are relative, so the host helper can verify them
even when the container uses different mount paths. The rescue output location
has its own phase lock, including when multiple workspaces share a custom path.
The helper previews submissions without `--submit`. UGE/PBS users can submit
these same core modes manually with their usual one-based task IDs.

### Separate miniprot and postprocessing jobs

Use `--rescue-split-miniprot` to schedule prediction and postprocessing
separately. The existing `--rescue-cpus`, `--rescue-memory` and
`--rescue-max-running` settings apply to postprocessing. Prediction defaults
to those settings and accepts its own overrides:

```bash
python workflow/gg_input_generation_array.py --task-plan /path/to/task_plan.json \
  --rescue --rescue-split-miniprot \
  --rescue-predict-cpus 8 --rescue-predict-memory 64G \
  --rescue-cpus 2 --rescue-memory 32G --submit
```

### Rescue diagnostic retention

New compact-storage plans write a small diagnostic summary. Model-level
diagnostics are already part of the model store, whose compressed shards now
target 32 MiB of uncompressed model-envelope data. Requests for full tables
can use `--diagnostics full` to write both TSVs with gzip compression, or
`--diagnostics legacy` for the historical plain TSVs. Set
`gene_model_rescue_diagnostics` for the same override in the input-generation
entrypoint. Older frozen plans retain their original diagnostic scheme.

Export detailed audit and quality tables from a completed worker with
`rescue_gene_models.py export-diagnostics --output RESCUE_ROOT --task-index N
--destination NEW_DIRECTORY`. Repeat `--candidate` to limit the export to
particular candidate IDs. Reclassification reads old plain/compressed tables
or updates the compact summary from the affected model records.

Prediction evaluates local alignments to determine which queries still need
a whole-genome search. It then saves the raw whole-genome GFF with embedded
PAF, query mappings, validated local models and targeted repair evidence under
`miniprot_predictions/SPECIES/`. It also saves a receipt for species without
search work. The checkpoint excludes the temporary genome index. Its receipt
binds the files to the frozen plan and prepared/comparison inputs.

Fresh standard rescue with genome-wide OrionGeno evidence automatically writes
the Miniprot checkpoint before validation. The native DIAMOND search publishes
a separate `oriongeno_protein_search/SPECIES/` receipt before pair scoring.
This also applies to the native search when extending previous validated
rescue evidence.

Protein scoring workers read the shared search FASTAs and receive only pair IDs.
The runtime's SIMD global alignment uses the original affine scores and tie order.
It uses eight-cell AVX2 vectors on capable x86 CPUs and the four-cell baseline on
other supported CPUs.
Scoring threads share read-only FASTA mappings, start the heavier tasks first, and
keep two groups in flight while the parent validates genomic evidence. Legacy
runtimes use the Biopython implementation in process workers.
During scoring, completed groups are stored in a single compressed SQLite
checkpoint at `oriongeno_scores/SPECIES.sqlite3`. A retry verifies the frozen
inputs and pair IDs and resumes from the saved scores, even with a different
CPU count. Genomic validation and final admission still run on retry.
The score checkpoint is removed after the rescue result has been published.

The native validator shares the genomic memo in the parent. With the SIMD
kernel, scoring threads and donor-specific terminal or boundary repair jobs
share the same child-worker slots. Scoring uses idle slots when there are no
repairs pending. Results return in candidate order, with the same
strict QC and evidence used for placement and admission.

Compact model stores keep the same on-disk record format and indexed overlays.
New stores group up to 128 MiB of uncompressed records per shard, batch exact
body lookups and inserts, and overlap bounded compression with packing. Private
packing batches can reuse the canonical bytes of identical native CDS bodies.
Older stores remain readable. In a single `run` invocation, per-target and
cohort exports share the first full-byte proof of unchanged rescue workers.

Large immutable predictor files are shared as hard links on the same
filesystem. The postprocessing and prediction paths both remain available
with their own verified receipts. When the filesystem cannot link the files,
postprocessing copies and verifies them as before. To retire separate copies
from a closed run, use `rescue_checkpoint_storage.py --output RESCUE_ROOT`
to inventory eligible duplicates and repeat with `--apply` after writers
and dependent jobs are idle. Each replacement is checked against both
receipts and keeps the original logical path. Exporting one stage copies
ordinary file contents, including files shared by hard links.

Postprocessing verifies the checkpoint and uses it for genome-wide model
validation, placement, consolidation and effective CDS/GFF export. The array
worker then runs post-rescue BUSCO. With `--retry --rescue-split-miniprot`,
species with valid checkpoints can resume postprocessing without a prediction
job. A missing or corrupt checkpoint fails a direct postprocessing request.
On a mixed Slurm retry, species with valid checkpoints can start postprocessing
while other species run prediction. The postprocessing arrays share the
configured rescue concurrency limit.
For UGE/PBS use `rescue_predict` and `rescue_postprocess` as the input-generation
modes. The standalone CLI also exposes the two phases for one frozen species:

```bash
python workflow/support/rescue_gene_models.py predict --output /path/to/rescue --task-index 1 --cpus 8
python workflow/support/rescue_gene_models.py postprocess --output /path/to/rescue --task-index 1 --cpus 2
```

The standalone commands stop at the effective CDS/GFF export. The array
entrypoint also handles BUSCO and the worker completion receipt. The split
applies to ordinary miniprot rescue. Use the existing routes for GeMoMa,
native genome-wide structure transfer and admission replay.

This stage recovers supported models and records unresolved evidence. Orthology,
copy-specific loss and ancestral-copy reconciliation belong to downstream gene
trees and synteny analyses. Self synteny alone does not date a WGD or identify a
missing ancestral copy definitively.

For bounded comparisons of serial/parallel intervals and full/deduplicated
genome searches, see [Rescue performance](rescue-performance.md).

## Validation and scale

The runtime tests mask intact/disrupted models, exercise actual WGD pair/self
comparisons on shared and separate chromosomes, and reconstruct split codons in both strands and all three intron
phases. They also test transcript-level CDS/GFF export, corrupted dependencies,
failed publication, dependency replacement during prediction, padded interval
boundaries, conflict-aware refinement, worker QC/retry and a balanced 500-tip reference-selection
plan. The 500-tip test uses tiny synthetic sources; it does not benchmark 500
real plant genomes or establish biological sensitivity/false-positive rates.
Optional GeMoMa 1.9 was additionally exercised with Java 8 on a hidden intact
single-exon model and a minus-strand, two-exon model with a split codon.
Linux arm64 Docker has been tested; SIF execution has not.
Additional tests cover actual SIGKILL at three publication boundaries, corrupted
new outputs and unsafe recovery journals, four concurrent processes publishing
one job, compressed inputs and literal numeric/missing-like contig names, partial
tree lengths, incompatible genome coordinates, duplicate contigs and QC input
replacement. Local donor-flank matching is also checked against exhaustive
ordered assignments on small randomized cases.
Mixed genetic codes are exercised with a code-4 target and code-1 donors,
including an internal TGA that codes for tryptophan in the target, in both local
and whole-genome miniprot searches.

The interval-overlap microbenchmark below measures consolidation only, excluding
synteny and alignment. On `local/genegalleon:rescue-dev-20261003` (image
`sha256:52af7d7cd2756a53fcad19b1b5534e81ef1e6203c7d5f3c1e5a1d0b00cb4773a`),
three repetitions before/after the interval-index change gave median wall times
3.709/0.0122 s (about 300-fold for this operation). Maximum process RSS was
62.5/66.6 MiB, including imports, inputs and copies. The serialized outputs had
the identical SHA256
`eed4fa36ca712a6788d8ac70e35fca007a789c30fab817179f5459fe30c9970c`.
The indexed method trades additional interval storage for fewer comparisons;
these numbers do not predict whole-workflow speed.

```bash
GG_CONTAINER_DOCKER_IMAGE=local/genegalleon:rescue-dev-20261003 \
bash workflow/tests/run_in_runtime.sh python - <<'PY'
import copy, hashlib, json, resource, time
from workflow.support.rescue_gene_models import consolidate
existing = [{'seqid': 'chr1', 'start': i * 100, 'end': i * 100 + 60}
            for i in range(30000)]
models = [{'seqid': 'chr1', 'strand': '+',
           'cds': [[4000000 + i * 100, 4000000 + i * 100 + 60, 0]],
           'problems': [], 'query': str(i), 'evidence': {'i': i}}
          for i in range(2000)]
for _ in range(3):
    work = copy.deepcopy(models)
    start = time.perf_counter()
    output = consolidate(work, existing, 'Plant_species')
    print({'seconds': time.perf_counter() - start,
           'peak_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
           'sha256': hashlib.sha256(json.dumps(output, sort_keys=True).encode()).hexdigest()})
PY
```

### Nearby coding-boundary revalidation

Strong predictions that still lack a coding terminus or have a noncanonical
splice are rechecked against the original genome after terminal completion.
The bounded search examines canonical splice boundaries within 30 nt and
uses the existing terminal extension bound (300 nt by default), with at most
128 strict-QC passing CDS paths (up to 4,096 genomic hypotheses). Failed
genomic hypotheses are rejected before donor alignment. It reconstructs phases
and the complete genomic CDS,
then requires the unchanged strict ORF, splice, genetic-code, coverage and
identity checks plus reciprocal donor-protein coverage. A fully aligned donor
permits at most the existing two-residue genomic C-terminal overhang.

Multiple optimal donor alignments to one identical genomic CDS do not create
multiple CDS paths. Different genomic paths within the existing score margin
retain an ambiguous representative. After rechecking their source sequence and
complete donor alignments, these paths enter the same final locus selection as
other complete CDS. Compatible paths are retained as alternatives under one
locus; conflicting paths remain proposals. The failed original prediction is
preserved, and derived alternatives are regenerated from that original during
cache replay. Independently verified intact paths still supply presence
evidence from a single external donor. Checked alignments retain this evidence
even when additional optimal tracebacks exceed the alignment budget, while
annotation selection remains unresolved when a budget is exceeded. This does not
assign orthology or a biologically preferred CDS. Frame disruptions, assembly ambiguity and unsupported long
tails remain failures. The original predictor coordinates and PAF are retained;
`boundary_revalidation` records attempted paths and the admission decision.
Prediction-cache replay rechecks raw predictions with the current implementation.
For at least 512 reusable raw records, `--cpus` also bounds spawned validation
workers. They open the staged genome independently and apply the same genomic,
terminal, boundary and homology checks in batches of up to 64, retaining source
order with at most two pending batches per worker. The first and last CDS blocks
and the block count route related records to the same worker until its batch
fills. Every cache hit still requires the complete validated key. Smaller replays
use the ordinary serial caller. Each worker's DNA memo is limited to 32 MiB.
Candidate metrics and donor-specific completion remain independent. `cached_prediction_validation.json`
records the replay count, worker budget and memo totals separately from the
submitting process's `raw_validation_memo.json`. Worker failures abort publication.
The dispatcher implementation is frozen in new plans; changing it does not
replace an active generation or authorize reuse of old QC decisions.
Frozen result and preparation files are hashed in groups, with full-byte reads
and generation checks before and after each group and before cache use. This
avoids repeated per-file scans of every previously verified pathname.
This step does not assign orthology or relax coding-path compatibility.

For an admission-only change, completed compact outputs can instead use the
standard verified reclassification path:

```bash
python workflow/support/rescue_gene_models.py reclassify-plan \
  --previous-output /previous/rescue --producer-source /previous/fixed/source \
  --output /new/rescue
python workflow/support/rescue_gene_models.py reclassify-prepare --output /new/rescue --cpus 4
python workflow/support/rescue_gene_models.py rescue --output /new/rescue --cpus 4
python workflow/support/rescue_gene_models.py finalize --output /new/rescue --cpus 4
```

The archived source must match the producer plan's implementation digests.
Strict validation, boundary completion, donor alignments, native structure
confirmation, preparation and comparison semantics must match the current
implementation, with unchanged scientific parameters, inputs, donor graph and
relevant runtime identities. Unknown or changed contracts fail before workers
publish; use ordinary prediction-cache replay when raw evidence must change.
GeMoMa and legacy JSON publications are not qualified by this narrower path.

Reclassification imports full-byte-verified prepared and comparison outputs
into the new plan, then runs current placement, ownership, coding-path admission
and fresh genomic QC on admitted primary and alternative CDS. It preserves
native structure decisions under the unchanged source-bound contract; it does
not clear unconfirmed-native or structural failures. Every raw candidate,
unknown field, original ordinal, partial-reference order and no-alignment audit
row survives. Unselected DNA bodies need not be reconstructed, but all source
bytes and the final generation fence are verified. Immutable copies avoid shared
writable files, and each worker retains an `admission_replay.json` proof.
Earlier v1 stores with donor metrics inside shared bodies remain readable.
Changed records may normalize that layout only after exact predictor/DNA
comparison; unselected records and partial references retain their original order.
Separately declared annotation ancestors in older integration publications are
retained through frozen plan/worker receipts and matching genome/code identity.
Their accepted CDS nominate historical paths only; current QC, donor support and
admission still apply. They cannot supply reusable native support or extra donors.

### Rerun split candidate discovery

For a completed rescue with OrionGeno predictions, rerun split candidate
discovery separately when the missing-gene predictions and genomic annotation
are already available.

```bash
python workflow/support/rescue_gene_models.py split-candidates \
  --output /previous/rescue --cpus 4
```

Use `--task-index` for one species in the frozen plan order. The command
reads the verified augmented annotation, or the completed per-species effective
annotation, plus the frozen OrionGeno GFF and prepared donor proteins. It writes
a restartable `native_split_candidates/SPECIES/` publication. A matching
publication is reused on later calls. This step runs the split-specific
protein search and does not rerun the original Miniprot mappings, synteny or
OrionGeno prediction. The current `run` and `finalize` commands also publish
these candidates. A newly created refinement plan for the same rescue uses the
published protein evidence and rechecks the selected source models before
adopting a merge.
