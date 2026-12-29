# Combined Swiss-Prot and OMAmer pilot

This opt-in policy has two independent entry points. Rescue filters the accepted
paths of a completed compact publication. Refinement compares the fused and
separate protein sequences during conservative finalization. Omitting the
options keeps the ordinary decisions and stage keys. The existing
[advisory Swiss-Prot audit](gene-model-evidence.md) stays independent.
The pilot adds no donors, RNA evidence, OMArk pass or gene-loss calls.

## Three fixed-panel targets

Run from the repository root in the GeneGalleon runtime. Use a fresh scratch
directory and three completed per-target rescue roots with the same fixed
panel. Keep each producer's original inputs, metadata, prepared stages,
comparisons, receipted compact workers and any referenced ancestors available.
A FASTA export alone is insufficient. The producer may include donor-free
OrionGeno admissions. Start each comparison from the unfiltered producer.

Set `SAVED` to the parent of `<species>/rescue`, `TRIAL` to a new directory,
`SP` to the prepared Swiss-Prot prefix, `META` to its metadata TSV or TSV.gz,
and `OMA` to the OMAmer database file. Replace the three sample names below.
Use the same CPU budget throughout. Check the locally generated pins against
the intended release before running any species.

```bash
set -euo pipefail
mkdir "$TRIAL"
P=workflow/support/protein_evidence.py
R=workflow/support/gene_model_refinement.py
E="$TRIAL/evidence.json"
python "$P" pin --swissprot-prefix "$SP" --swissprot-metadata "$META" \
  --omamer-db "$OMA" --cache "$TRIAL/cache" --memory-gb 8 > "$E"
cat "$E"
```

The required `omamer_sha256` covers the database bytes. `swissprot_sha256` is
SHA256 of compact, sorted JSON mapping each suffix (`.pep` and every
`.mmseqs*` file except `.ready` markers) and `metadata` to its file SHA256.
The cache binds one pair in immutable `databases.json`. Changing release
requires a new cache and new rescue output. Keep cache and stage directories
disjoint. Use immutable local databases and a private cache.

```bash
for s in Genus_one Genus_two Genus_three; do
  b="$TRIAL/$s"
  python "$P" rescue --previous-output "$SAVED/$s/rescue" --output "$b/rescue" \
    --protein-evidence "$E" --cpus 4
  python "$R" plan --rescue-output "$b/rescue" --output "$b/refine" \
    --mode conservative --cpus 4
  python "$R" run --output "$b/refine" --protein-evidence "$E" --cpus 4
  python "$R" qc --output "$b/refine" --protein-evidence "$E" --cpus 4
done
```

Use the same refinement plan arguments in both arms, including any original
short-CDS floor, reviewed exceptions and species profiles. Native predictions
and the guide tree can be inherited from rescue. Supply the original
`--oriongeno-inputs` and rooted `--species-tree` at planning if needed.
The additional split route needs two native predictions and sister groups.
Use the standard verified rescue comparisons. Omit RNA options for this trial.

## Reuse and A/B comparison

* **Rescue A** is the saved producer. **Rescue B** copies verified prepared and
  comparison stages and patches only affected admission groups. It retains raw
  ordering, sequences, original genes, strict rejections and revision evidence.
  No Miniprot, native prediction, alignment to panel donors, BUSCO or genome-wide
  QC rerun is needed. Export still checks input identity, length and GFF mapping.
  Repeat the same command to resume.
* **Refinement A** uses ordinary `run`. For an isolated comparison, keep rescue
  constant. On a disposable refinement root made with this implementation,
  save A's effective files for comparison, then run `finalize --output "$root"
  --protein-evidence "$E" --cpus 4`. This replaces only `effective/` and reuses
  compatible upstream stages. Use the same option for `qc` and `status`.
  Omitting it on the next finalize restores ordinary decisions. Use separate
  roots for permanent comparisons. Changing rescue inputs or implementation
  requires a fresh plan and may require initial refinement prediction.
* Each invocation verifies the DB bytes once and checks file identities
  through publication. Searches batch unique amino-acid SHA256s per target.
  SQLite caches include negative results, validate payload checksums and
  separate tool and search identities. Search, annotation, policy and database
  identities enter the rescue plan or effective receipt. The refinement policy
  must match a filtered producer's database pins.

For large databases reuse one session across the three species and both
stages. Run with `PYTHONPATH=workflow/support` from the repository root.
Here `pairs` contains three triples of absolute `Path` objects for the saved
rescue, new rescue and new refinement directories. Use the same plan arguments
as above. Each target gets an independent refinement verification scope.

```python
import gene_model_refinement as refine
from protein_evidence import ProteinEvidence, replay_rescue

session = ProteinEvidence(config_path, cpus=4, roots=[p for triple in pairs for p in triple])
for saved, filtered, root in pairs:
    replay_rescue(saved, filtered, session)
    with refine.invocation_context(cpus=4):
        value = refine.plan(root, rescue_output=filtered, cpus=4)
        for name in refine.target_species(value):
            refine.predict_species(root, value, name, 4)
        refine.finalize(root, value, cpus=4, protein_evidence=session)
    with refine.invocation_context(cpus=4):
        checks = refine.inspect_stages(root, refine.load(root), 4,
                                       effective_verification=refine.FreshDigestBatch(),
                                       protein_evidence=session)
        if not all(checks.values()):
            raise RuntimeError(checks)
session.check()
print(session.counts)
```

## Decisions and audits

Swiss-Prot uses the existing MMseqs2 search and
[TE classification](gene-model-evidence.md#candidate-only-swiss-prot-support).
A strong call requires agreement with the ordinary competitive category
and a shared accession after requiring E-value ≤ 1e-10, identity ≥ 35%,
≥ 50 paired residues, ≥ 80% paired coverage of both sequences and ≥ 90%
of the best qualifying bit score. These are pilot heuristics.

The combined search strips one optional terminal `*` before hashing and
measuring the protein, as in prepared panel FASTAs. Internal stops are
invalid. OMAmer 2.1 skips proteins shorter than six amino acids. Both
searches therefore omit 1–5 aa products and report them as `too_short`
with Swiss-Prot group `not_assessed`. This gives no support to either
architecture. The genomic CDS floor and reviewed exceptions still apply
independently. Inspect `short_cds.tsv` for length decisions.

OMAmer must return exactly one row per eligible query, including explicit
`N/A` assignments for no HOG. The 2.1 reader ignores `!` metadata and
rejects duplicate columns or competing aliases. Intact means
`qseq_overlap` ≥ 0.8 and actual FASTA length divided by
`subfamily_medianseqlen` in [0.8, 1.25]. The reported `qseqlen` may
include one extra residue. Only the FASTA length enters the ratio.
Subfamilies of the same root HOG count as one family.

* `rescued/<species>/protein_evidence.json` reports every previously accepted
  primary and alternative, its code, CDS and protein hashes, Swiss-Prot class,
  supporting accessions, HOG measurements, filter reason and final admission.
  Only `strong_swissprot_te_only` triggers the protein filter. The independent
  length gate and normal sibling ranking still apply. Mixed, other-only, weak
  and absent hits do not trigger removal. Context-dependent codes are unassessed.
  Copied predictor sidecars describe the producer. Use this audit, the updated
  model store and `augmented/inputs.tsv` for post-filter outcomes.
* In `effective/fused_model_split_decisions.json` and
  `effective/split_model_merge_decisions.json`, inspect `protein_evidence`
  for the fused sequence, separate products, conflicts and evidence reason.
  Structurally invalid or protected alternatives can lack a comparison.
  The top-level reason records the final disposition. Existing panel calls
  stand even when a HOG disagrees. Merge evidence is advisory.
* The combined route, `oriongeno_reciprocal_boundaries_swissprot_omamer`,
  requires an unresolved native pair with genuinely absent flanks, two or
  more independent sister groups, the configured species minimum and the
  existing [terminal and reciprocal checks](gene-model-refinement.md#experimental-protein-boundary-modes-in-python).
  Both products need distinct intact root HOGs and disjoint strong other-only
  Swiss-Prot hits. An intact HOG or strong informative hit on the fusion,
  TE conflict, spanning donor, off-locus placement, ambiguous protein match,
  rival copy, conflicting projection or failed reciprocal test blocks this route.
  Additional donors with a missing hit, weak forward coverage, unverified
  terminus or ambiguous outer flanks abstain. They cannot supply either
  required pair. In this combined route, an additional donor can also
  abstain when the only links involving the source or either query connect
  that source once to each of the two distinct donor genes. The source
  must resolve uniquely at the proposed locus and both links must fit
  their local anchors. This includes ambiguous flanks across blocks and
  an inside pair with a lifted link. Look for `ambiguous_flanks` in
  `excluded_donors` and `same_source_links` on the corresponding entry
  in `checked_pairs`. Repeated links, another partner, incompatible anchors
  or a conflicting copy or projection on either product still veto the
  split. Each voting pair must have genuinely absent flanks.
  Existing start, intron, CDS, ownership and competing edit checks remain
  in force. The evidence sources never count as votes. Inspect `fallback`
  for donor-level exclusions and alignments. Only `split_applied` means adoption.

## Offline review of withheld OrionGeno splits

Use [score_split_exons](../workflow/support/refinement_split_exons.py) to
compare one source and two native products with one frozen donor pair.
This pure comparison uses no RNA, assigns no votes or priority, and leaves
adoption and BUSCO unchanged.

The caller verifies the held native `concordant_split` decision, provenance,
exact protein hashes, complete CDS translations, donor IDs, positions and
sister groups. Keep all vetoes and voting rules with the original screen,
including fusion, TE, alternate copies, same-source links, terminal and
reciprocal proof. An excluded pair can be measured even without hit summaries.
Use `None` for a missing or ambiguous homolog. Never pick a convenient copy.

Each `cds` lists genomic `[start, end, phase]` blocks in transcription order.
Coordinates are zero-based, half-open, including the final stop. Phase counts
bases to the next codon. The bridge is the original intron, low to high on
either strand. Use stop-free, context-free translations. Set `genetic_code`
on source and homologs when different from 1. Products inherit the source
code. Verify actual start codons upstream since a residue alone cannot
distinguish TTG from TTA.

Run this small example from the repository root.

```python
from workflow.support.refinement_split_exons import score_split_exons

def model(seqid, strand, cds, protein):
    return dict(seqid=seqid, strand=strand, cds=cds, protein=protein)

source = model("t", "+", [[100,136,0], [500,539,0]], "MAGDFPLRKSYWGQYPSNLDKTVR")
products = [
    model("t", "+", [[100,136,0], [200,227,0]], "MAGDFPLRKSYWAEIVNDCL"),
    model("t", "+", [[400,424,0], [500,539,0]], "MFLGHSTEGQYPSNLDKTVR"),
]
homologs = [
    model("d", "-", [[900,936,0], [700,727,0]], "MAGDFPLRKSYWAEIVNDVL"),
    model("d", "-", [[300,324,0], [200,239,0]], "MFLGHSTEGQYPSNLDKTVR"),
]
rows = score_split_exons(source, products, [136,500], homologs)
assert rows["first"]["identical_residues"] == 7
assert all(r["matched"] for r in rows.values())
```

To replay a verified row from `effective/fused_model_split_decisions.json`,
use `row["replaced_splice"]` and order both pairs by `row["oriongeno_transcripts"]`.
For a catalog source or donor `m`, pass
`dict(m, cds=m["blocks"], genetic_code=m["quality"]["genetic_code"])`.
Build `products` from the original fission proposal with
`[dict(p, protein=q) for p, q in zip(proposal["paths"], proposal["proteins"], strict=True)]`.

Inspect `first` (C) and `second` (N) independently. `novel_interval` covers
complete residues of a terminal CDS block strictly inside the bridge.
`aligned_residues` and `identical_residues` count paired and identical residues
even below the identity floor. Without `alignments`, zero counts mean unmeasured.
`junction_conserved` requires the same phase and aligned cut across all optima,
even with unequal terminal lengths. Inspect `ungapped_context`, `matched` and
`reason` separately. Strict matches require equal terminal lengths, continuous
mapping through the end, six or more novel residues, 90% global coverage,
80% global identity and 75% identity in both the novel exon and junction context.

By default, more than eight optimal global alignments leave that end
unmeasured. To check whether tied gap placements affect the terminal cut,
pass `diagnose_ambiguous=True` as a keyword to `score_split_exons`. For 9
through 2,048 optima, the helper uses the same scoring and examines every
optimum. It reports the minimum aligned and identical residue counts, coverage
and identity. Only residue pairs shared by all optima can establish the cut
and its context. A gap far from the cut can therefore leave
`junction_conserved=True`. The end still has `matched=False` and
`reason="ambiguous_alignment"`, even when every optimum agrees.

These extra measurements require a known count and at most 4,000,000 residues
of traceback work per end (`alignments * (product_length + donor_length)` in
amino acids). An overflow, an exceeded limit or an incomplete enumeration
leaves the end unmeasured. Both modes retain the 25,000,000-cell alignment
limit and the usual checks for up to eight optima. Each end is independent.

## Optional paired BUSCO check for native splits

Use `--split-busco` alongside `--protein-evidence` only in refinement. It can
resolve one more reason for withholding a native OrionGeno pair. An extra
donor may have ambiguous peripheral anchors even though its two queries
link exclusively to the source. The usual audit can report
`rival_target_assignment` in this case. Exact replay of the receipted raw
anchors must prove just two links across all blocks, one per query, with a
unique source at this locus. Each query must fit every enclosing interval
and strand orientation of its own block. Two links in one block must be
collinear in product order. Independently bracketed links in separate blocks
may be on different chromosomes. Additional clean windows may contain no
internal links. Flank reuse or uncertain peripheral orientation can then
cause an abstention. A competing assignment, internal gene, incompatible
interval, projection or protein copy still vetoes the route.

The donor never votes. The existing `concordant_split` call, two independent
sister branches of clean reciprocal pairs with absent flanks, the configured
species minimum and all normal model checks remain mandatory. BUSCO cannot
reverse a fusion or TE veto. Existing accepted splits keep their basis.
Rescue, merges, protein DB pins and both search caches are independent of
this option. Refinement never runs BUSCO.

### Prepare one comparison

Start with a verified protein-only pilot publication from this implementation.
Use its `effective/species_cds` FASTA, including terminal stops. Choose one
withheld row from `effective/fused_model_split_decisions.json`. Set `root` to
the refinement root, `s` to the exact species, `owner` to the row's
`source_gene_id` and `source` to the corresponding **representative FASTA ID**
from the selected locus. These IDs can differ. Set `t1` and `t2` in the row's
`oriongeno_transcripts` order, including on the minus strand. Set `B` to a
fresh directory outside the stage and cache trees.

```bash
mkdir "$B"
python "$R" qc --output "$root" --protein-evidence "$E" --cpus 4
PYTHONPATH=workflow/support python - "$root" "$B" "$s" "$owner" "$source" "$t1" "$t2" <<'PY'
import json, sys
from pathlib import Path
from Bio.Seq import Seq
import gene_model_refinement as r

root, out = map(Path, sys.argv[1:3])
s, owner, source, t1, t2 = sys.argv[3:]
req = r.load(root)['request']
manifest = root / 'effective' / 'inputs.tsv'
cds = Path(r.verify_inputs(manifest, 'cds', species=s))
products = [source + '_pilot_1', source + '_pilot_2']
with r.indexed_genome(req['sources'][s]['genome']) as genome:
    paths = r.annevo_gene_models.read_paths(req['oriongeno']['predictions'][s]['gff'], genome, engine='oriongeno')
    def dna(tid):
        p, = [p for p in paths if p['native_transcript_id'] == tid]
        parts = [Seq(genome.fetch(p['seqid'], a, b)) for a, b, phase in p['cds']]
        return ''.join(str(x.reverse_complement() if p['strand'] == '-' else x) for x in parts).upper()
    replacements = [dna(t1), dna(t2)]
with (out/'before.fa').open('x') as old, (out/'after.fa').open('x') as new:
    for key, _, seq in r.fasta_records(cds):
        old.write(f'>{key}\n{seq}\n')
        if key == source:
            for label, product in zip(products, replacements, strict=True):
                new.write(f'>{label}\n{product}\n')
        else:
            new.write(f'>{key}\n{seq}\n')
pair = dict(species=s, source_gene_id=owner, source_id=source, products=products)
(out/'pair.json').write_text(json.dumps(pair))
PY
```

Use two trusted local BUSCO transcriptome runs on **these exact files** with
the same software, settings and lineage release. Keep the unedited full
tables as `$B/before.tsv` and `$B/after.tsv`. Check the producer records
before pinning. A full table alone cannot authenticate which FASTA was run.
The following command creates the separate configuration with paths relative
to the JSON. Use one pair per source, each against the same unmodified
species background. For multiple comparisons combine the `pairs` arrays
using distinct paths relative to the combined file or absolute paths. All
comparisons in the file must share one BUSCO version, dated lineage release
and marker inventory, including comparisons for different species.

```bash
PYTHONPATH=workflow/support python - "$B" <<'PY'
import json, sys
from pathlib import Path
from input_generation_array_state import digest
from refinement_split_busco import SplitBusco

out = Path(sys.argv[1])
pair = json.loads((out/'pair.json').read_text())
for phase in ('before', 'after'):
    cds, table = phase + '.fa', phase + '.tsv'
    pair[phase] = dict(cds=cds, cds_sha256=digest(out/cds), table=table, table_sha256=digest(out/table))
path = out/'split.json'
with path.open('x') as stream:
    json.dump(dict(schema=1, pairs=[pair]), stream, indent=2)
print(SplitBusco(path).pairs)
PY
python "$R" finalize --output "$root" --protein-evidence "$E" --split-busco "$B/split.json" --cpus 4
python "$R" qc --output "$root" --protein-evidence "$E" --split-busco "$B/split.json" --cpus 4
```

Use the same flags for `run` and `status`. Only the effective receipt binds
the BUSCO policy, configuration and four file hashes. A changed pin or
omitted option requires a new finalize. Targets without a pair follow the
existing policy. A changed file under an old pin fails verification.

The reader expects representative DNA with unique, bare FASTA IDs and BUSCO
6.1-style transcriptome tables with the version, dated lineage, complete
marker inventory and seven-column header. Coordinates in `ID:0-2483` are
zero-based inclusive nucleotides. Unrelated Missing, Duplicated and Fragmented
markers are allowed. The source must have exactly two distinct single-copy
Complete markers on disjoint regions. At least 90% of each marker's source
codons must fall in its corresponding product's in-frame window, with at
least two matching codons. A marker crossing into the other window is
ambiguous, with one exception. The first marker may end on the exact
in-frame ATG that begins the second product. That product must match the
entire contiguous source CDS suffix through the stop and translate to the
full remaining source protein. No other cross-window codon is allowed.
In source-coordinate order each marker must remain individually Complete
on its named product with no other markers there and no score decrease.
Product IDs are arbitrary. The ordered DNA hashes must match the two
validated native paths. Every other representative ID and DNA must match
between inputs and, for a new adoption, the published background.

Inspect `split_busco` in the split decisions for the IDs, DNA hashes, regions,
scores and reason even when the panel vetoes adoption. `marker_coverage`
reports matched and total codons for each assessed region. `terminal_touch`
identifies the first marker and zero-based source start codon when present.
The added basis is
`oriongeno_reciprocal_boundaries_swissprot_omamer_busco`. Its `fallback`
retains the earlier decision, reciprocal votes and excluded donors.
Look for `busco_original_exclusion` and `same_source_links` on each affected
pair. Only `split_applied` retires the original.

## Small benchmark

Use one target first. Time with `/usr/bin/time -p` and record CPUs, database
pins, search counts, elapsed time and the number of changed models. Compare a
fresh cache with three new output roots sharing that warmed cache on the
same machine and producer. Keep resource settings fixed. Verify that warm
`swissprot_searched` and `omamer_searched` are zero for unchanged queries.
Compare parsed path decisions, split and merge decisions, and uncompressed
CDS, GFF and protein bytes across cold and warm runs. Exclude absolute paths,
wall times and receipt timestamps. Report all differences. Compare policy-off
and policy-on separately by locus, including TE-only holds and every new
split. No-hit rescue paths outside affected groups must be unchanged.
For an offline cache and decision check run
`python -m pytest -q workflow/tests/test_protein_evidence.py`.

For the full focused stage checks in the GeneGalleon runtime, use the
unfiltered pytest wrapper so the fast and runtime files both run.

```bash
bash workflow/tests/run_in_runtime.sh python -m pytest -q -ra \
  workflow/tests/test_protein_evidence.py \
  workflow/tests/test_refinement_protein_boundaries.py \
  workflow/tests/test_refinement_split_exon_gff.py \
  workflow/tests/test_refinement_split_exons.py \
  workflow/tests/test_refinement_split_busco.py \
  workflow/tests/test_rescue_model_store_patch.py \
  workflow/tests/test_rescue_swissprot_evidence.py \
  workflow/tests/test_rescue_admission_replay.py \
  workflow/tests/test_projected_refinement.py \
  workflow/tests/test_gene_model_refinement.py
```
