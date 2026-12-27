# Which held-out genes contribute to more than one phase screen?

The optional trace follows the same test genes through nested
[structural phase screens](wgd-structural-history.md). An orthogroup (OG)
can occur in two tests through different paralogs. Even when the genes
match, the two tests can use them on discordant copies. The trace separates
these cases and shows a physical witness for each positive reuse count.

**Reuse describes dependence between observations.** It cannot establish
the number, identity, timing or origin of events. An older multiplication
and a later multiplication can leave some of the same genes informative in
both screens. Missing overlap cannot establish independence or a new event.
The trace adds no hypothesis test, threshold or event classification.

## Run from the project root

Use Python 3.12 or later with the standard library. Supply the same original
panel as for [phase inheritance](wgd-phase-inheritance.md). It contains
`hierarchy_branches.tsv`, `MCL_Orthogroups.tsv`, the `bed/` directory and
the unshuffled default [ancestral linkage](wgd-ancestral-linkage.md)
outputs `branches.tsv`, `regions.tsv` and `linkage.tsv`. Each output
directory must be new. No workflow step invokes the trace.

This example makes a small synthetic panel and runs both commands offline.
For an existing panel, set `panel` to its path and omit the generation step.

```bash
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
panel="$work/panel"
python3 - "$panel" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, "workflow/tests")
from benchmark_wgd_phase_inheritance import generate
generate(Path(sys.argv[1]), "ancestor_only", 17, chromosomes=8)
PY
python3 workflow/support/wgd_phase_trace.py --panel "$panel" --seed 17 --permutations 9999 --out "$work/trace"
python3 workflow/tests/benchmark_wgd_phase_trace.py --out "$work/benchmark" --seed 17 --replicates 3 --permutations 199
```

The two commands are independent. The second generates its own panels.
Use the same seed and draw count as a previous screen to compare phase
fields. More permutations refine the original phase calibration only.

## What enters the audit

1. `wgd_phase_inheritance.read_panel` checks the hierarchy and replays
   the linkage producer, including its training-only choice of reference.
   `wgd_structural_history.projections` reconciles the windows, intervals,
   physical gene links and roles against the BEDs and OGs. Inconsistent
   producer records fail before output. Assessment labels cannot select
   branches or copies.
2. Training OGs have a first SHA-256 byte below 128 for the UTF-8 OG ID.
   The original multi-species alignment fixes a local phase for each
   retained copy using training anchors. Only the final scored copies
   (`match.used`) enter the trace. Test OGs never refit or reorient a
   window. There is no sister selection, mapping or sister contrast.
3. The original `raw_phase` runs the linked chromosome permutations and
   regional mixture calibration. Keep the OGs in permutation-informative
   windows, including OGs with zero or negative signed scores. A whole
   window with constant permutation score contributes no scored OGs.
4. `phase_p` is the original chromosome-trimmed mixture tail
   (`robust_p` in structural history). With **M** branches having a defined
   tail, `phase_panel_p = min(1, M * phase_p)`. The existing
   `phase_supported` gate requires an adjusted value at most 0.05, at least
   two informative reference chromosomes and no species chromosome common
   to all windows with likelihood ratio above one. Undefined tails give
   `NA` for both p-values and zero for support. These p-values concern the
   original screen alone.

### Reconstruct the signed score

In one window let species **s** have **k** scored copies. For a held-out OG,
**h** of those copies contain a linked test gene. Tandems count once for
occupancy and retain every physical gene ID for tracing. Let **n** count
all species with scored copies in that daughter, including species missing
this OG or constant for it. For `0 < h < k`, set `p = h / k` and use the
following scaled vector on the species' fitted phases.

```text
v_s[i] = (1{occupied at i} - p) / (n * sqrt(h * (1 - p)))
A = sum of v_s over daughter 0
B = sum of v_s over daughter 1
score(OG) = dot(A, B)
```

Unfitted phases have zero coordinates. Species with `h = 0` or `h = k`
contribute zero and cannot witness reuse. Each side must have at least
one nonconstant species to score the OG. Their vectors can cancel exactly.
The signed contribution of a species is its vector dotted with the opposite
daughter's mean. Sum those contributions on **one** side to recover the OG
score. Dot products use the screen's 12-decimal precision for signs.

The trace checks physical membership against the scored blocks, the OG
list against the frozen match, the signed sums against each observed window
and the whole branch, and uniqueness of the scored OG within a branch.
Independent rounding can change the last decimals of a sum. Between branch
fits it keeps the scored loci, contributing profiles and physical genes.
Window fits and permutation arrays stay local to the branch.

### Compare two fits

Consider every branch whose descendant set strictly contains the focal
clade. In any scored ancestor, all focal species lie in one ancestral
daughter. The other daughter is the only source of an outside witness.
An intervening species on the focal side of that split cannot substitute.

For each shared scored OG, join the two fits on **(species, gene ID)**.
Reference, region number, interval endpoints and phase numbering may all
change. For each joined gene form the ordered pair of its focal phase and
its ancestral phase. Two such pairs must match component by component to
anchor the same copy in both fits. For example, two genes both mapped
from local phase 0 to local phase 2 agree. No equality between 0 and 2 is
required. This join serves provenance only.

The following counts use one vote per OG for each branch pair.

| Column | Required evidence |
| --- | --- |
| `overlap_ogs` | Scored in both fits, of either sign or zero. |
| `physical_ogs` | At least one exact contributing gene from **each** focal daughter recurs in the ancestor. |
| `paired_ogs` | Two such genes, one from each focal daughter, share a phase in the focal fit and share a phase in the ancestral fit. |
| `positive_overlap_ogs` | Focal score positive among the overlapping OGs. |
| `positive_physical_ogs` | Focal score positive among the physical matches. |
| `reused_ogs` | Both scores positive and a paired match passes the signed witness checks below. |

The two focal witnesses must agree with each other. In the ancestor,
both exact witnesses must agree with each other and with **one common
carrier** of this OG on their ancestral phase in the opposite daughter.
Agreement requires a strictly positive dot product of the full vectors in
that fit. Each witness, including the carrier, must also contribute
positively to its own fit against the opposite daughter mean. These
conservative conditions exclude a common occupied coordinate with net
discordance, and a positive total driven solely by other species. Finding
one qualifying triple suffices. Additional genes, species and qualifying
phases never multiply the vote.

## Read the tables

All files are tab-separated with headers. `NA` marks unavailable values.

- **`branches.tsv`** preserves every explicit nonroot branch in hierarchy
  order, including tips and unresolved branches. It records the daughters,
  reference, status, seed, draws, phase diagnostics and `phase_ogs`, split
  into `positive_ogs`, `zero_ogs` and `negative_ogs`. `ancestors`,
  `tested_ancestors` and `supported_ancestors` count all strict ancestors,
  those with a defined phase test and those passing the existing gate.
  The six columns above count **distinct OGs in the union over supported
  ancestors**. Their `any_` versions use all strict ancestors. The focal
  result never gates a count. Each match must satisfy its conditions in
  one ancestor before taking the union. Never add the pair counts to get
  the union.
- **`comparisons.tsv`** contains every strict focal `branch_id` and
  `ancestor_id` pair, nearest ancestor first, including zero-exposure
  comparisons. Both phase support flags and both scored and positive
  denominators accompany the six pair counts. These counts precede
  filtering by ancestor support. The implicit root contributes no row.
- **`loci.tsv`** has two row types. Use only `row_type=score` to sum
  `score` by branch. Each scored OG occurs once here even if there is no
  ancestor. `genes` is a JSON list of
  `[daughter, species, gene_id, copy_id, local_phase]`. Daughter 0 means
  `daughter_a`, 1 means `daughter_b`. `profiles` maps each contributing
  species to `[scaled_vector, signed_contribution]`. Indices start at zero.
  The copy ID gives the species interval in the original linkage table.

For `row_type=overlap`, each `(branch_id, ancestor_id, og_id)` appears once
when both scored the OG. The row repeats the focal region and score and
includes the ancestral region, score and support. `shared_a` and `shared_b`
mark exact matches on each focal side. `physical`, `paired` and `reused`
record the successive checks. `shared_genes` lists all
`[focal_gene, ancestral_gene]` pairs as JSON. When `reused=1`, `witness`
gives one deterministic example `[[x,y],[u,v,z]]` with the same physical
genes at x/u and y/v and the opposing carrier z. Each entry has the
five-field gene format above. Retrieve both full sets of profiles by
joining to score rows on the respective branch ID and the OG.

## Synthetic checks and limits

The benchmark calls `benchmark_wgd_phase_inheritance.generate` for every
original scenario. `replicates.tsv` gives the planted focal, inherited
and shared-subphase flags, loss and retention parameters, master seed,
panel `seed`, permutation seed, stem diagnostics and the focal trace row.
The generator uses 16 chromosomes by default. Panel seeds use the original
schedule based on master seed, scenario and zero-based replicate index.
The displayed `replicate` starts at one. Planted flags are recorded after
the audit and play no role in fitting.

`summary.tsv` counts tested, supported and exposed panels and sums OG
counts over replicates within each scenario. `reused_of_positive`,
`reused_of_positive_overlap` and `reused_of_positive_physical` divide
`reused_ogs` by the corresponding focal opportunity counts. `any_` uses
the all-ancestor numerator and the corresponding opportunities.
Fractions in the summary use pooled counts. A zero denominator gives
`NA`. Larger panels can therefore contribute more weight.

For example, the three-replicate command above gave these pooled counts
on host Python 3.14.7. The middle three count columns use supported
ancestors. The final column includes unsupported ancestors.

| Scenario | Positive | Positive overlap | Positive physical | Reused | Any reused |
| --- | ---: | ---: | ---: | ---: | ---: |
| ancestor_only | 452 | 410 | 410 | 407 | 407 |
| nested_one | 737 | 353 | 337 | 325 | 325 |
| nested_both | 748 | 192 | 161 | 144 | 144 |
| ancestor_loss | 120 | 73 | 73 | 69 | 69 |
| independent_sister | 552 | 0 | 0 | 0 | 133 |
| separate | 91 | 6 | 6 | 4 | 13 |
| no_multiplication | 0 | 0 | 0 | 0 | 0 |

An observation surviving serial multiplication can satisfy the entire
witness rule. Chance agreement is possible even with independent histories.
These small runs illustrate the distinction and cannot calibrate an event
classifier. Reuse among all positive OGs mixes opportunity with agreement.
Check the physical exposure denominator and support flags before interpreting
any fraction. A zero with no exposure conveys no evidence about origin.

Loss, incomplete BEDs, changes of reference, unresolved alignments,
different observable copies, cancellation and limited permutation
resolution can all obscure reuse. A conserved absence alone supplies no
physical carrier. Other forms of dependence, including shared training
anchors, linked genes and common assembly errors, can persist even with
no matched test genes. The audit neither removes this dependence nor
recalibrates any inference.
