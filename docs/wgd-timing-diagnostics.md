# Optional WGD timing diagnostics

After an exploratory whole-genome duplication (WGD) scan, ask whether the
duplicates predate the split from the sister clade. Start with terminal
origins for tips and branch timing for internal branches.

## Run branch timing

Run from the project root with Python 3.12. Substitute your input paths.
The output directory `timing` must not exist.

```sh
python -B workflow/support/wgd_branch_timing.py --panel panel --anchors self --gene-trees trees.zip --out timing
```

* `panel/MCL_Orthogroups.tsv` starts with `Orthogroup`, then one column per
  species. Cells hold comma-separated gene IDs or are empty. Each gene
  belongs to one species and one orthogroup (OG).
* `panel/hierarchy_branches.tsv` needs `branch_id` and comma-separated
  `descendant_taxa`. Include every species as a tip. Clades must be distinct
  and nested or disjoint. The root is optional.
* `panel/bed/SPECIES.bed` gives chromosome, zero-based start, exclusive end
  and gene ID, tab-separated without a header. Include every linked gene.
* `self/SPECIES.anchors` holds raw, uncompressed self-synteny links.
  Preserve the original `###` blocks with two gene IDs and a score per link.
  Both `panel/bed/` and `self/` must exist. At least one anchor file
  must contain a link.
* `trees.zip` needs at least one rooted `OGID_root.nwk` file. Each holds
  one terminated Newick tree with distinct leaves from that OG.

Match species IDs in descendant taxa and filenames exactly to membership
columns. Preserve gene IDs, case and leading zeros.
Normalized pair summaries can lose block boundaries and arm assignments
needed to check chromosome spans. Aggregate WGD predictions cannot recover
individual links or gene-tree splits.

## Read the three reports together

1. `branches.tsv` covers every nonroot branch. Compare `placed_ogs` with
   `candidate_ogs` and `local_only_ogs` with `quartet_candidate_ogs`.
   Check for missing BEDs and missing or empty anchors. Affected species
   can still supply tree evidence. Interpret zero as no observed match only
   if eligible comparisons were testable.
2. `families.tsv` gives one row per candidate OG per binary branch.
   Full-family placement requires genes from the sister clade and outside
   the parent. A direct pair within the OG must span two arms of the
   unpruned tree, each containing genes from both daughters. Pairs spanning
   identical arms count as one event. Quartets use one species per daughter,
   each with exactly one distinct valid pair. The same OG can support both
   analyses through different physical copies and events.

   `missing_tree` and `missing_copy` count untested quartets. In
   `quartet_category`, `unavailable` means no eligible quartet and
   `unresolved` means quartets yielded no assigned origin. Resolved origins
   identify the focal branch alone (`local_only`), one ancestor
   (`older_only`) or several branches (`mixed`).
3. `reuse.tsv` groups `older_only` reports by `origin_branch_id` and `og_id`.
   Three descendants reporting one OG to the same ancestor yield three
   `descendant_reports` and one incoming OG. Check `target_placed` and
   `target_quartet_local` for the ancestor's own evidence. Adding child
   reports to direct support would double-count shared evidence.

## Choose a follow-up

| Scientific question | What to check |
| --- | --- |
| Where should I start? | Compare the [integrated scan](wgd-ssd.md) with descriptive [branch timing](wgd-branch-timing.md) counts. |
| Could a tip pair be inherited? | Run [terminal origins](wgd-terminal-origins.md) first for sister copies and ancestral placements. For assembly checks, pass its complete `pairs.tsv`, matching BED and assembly FASTA to [terminal flanks](wgd-terminal-flanks.md). Depth normalized within each library is optional. |
| Which copies span the daughters? | Inspect [family edges](wgd-family-edges.md). Compare two anchored pairs with [shared quartets](wgd-shared-quartets.md) and trace those four genes with [quartet origins](wgd-quartet-origins.md). Use [single retention](wgd-single-retention.md) for exactly two linked copies opposite a singleton. |
| Do placements cluster? | [Block recurrence](wgd-block-recurrence.md) describes how often placed OGs share original blocks given chromosome-pair totals. |
| Is the timing pattern enriched? | [Directional enrichment](wgd-directional-enrichment.md) conditionally tests linked against matched unlinked pairs in each daughter. The same run adds [component balance](wgd-component-balance.md) in `balance.tsv` to assess sensitivity to overlapping blocks. |
| How stable are pattern frequencies? | [Timing intervals](wgd-timing-intervals.md) estimate frequencies from chromosome-disjoint matches and check single-chromosome deletions. [External loss](wgd-external-loss.md) holds the quartet fixed during external gene or species dropout. |
| Do older neighborhoods retain corresponding copies? | [Ancestral linkage](wgd-ancestral-linkage.md) tests whether outgroup neighborhoods predict gene locations. [Structural history](wgd-structural-history.md) uses its unshuffled tables to compare copy phase across daughters. |
| Does the sister share that phase? | [Phase inheritance](wgd-phase-inheritance.md) separates inherited and residual patterns. Its [order test](wgd-phase-order.md) compares observed and reversed sister profiles. [Sister projections](wgd-sister-projections.md) test each daughter separately. [Phase trace](wgd-phase-trace.md) identifies genes reused across nested screens. |

Shared genes, blocks and trees make these reports dependent. Loss, local
duplication and assembly errors can mimic the patterns. These diagnostics
neither date events nor change integrated WGD calls.
