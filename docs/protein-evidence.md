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
* The sole added automatic route, `oriongeno_reciprocal_boundaries_swissprot_omamer`,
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
  workflow/tests/test_rescue_model_store_patch.py \
  workflow/tests/test_rescue_swissprot_evidence.py \
  workflow/tests/test_rescue_admission_replay.py \
  workflow/tests/test_projected_refinement.py \
  workflow/tests/test_gene_model_refinement.py
```
