# Optional HGT direction filters

Direction filtering is **off by default**. It affects the trait-focused view,
not the saved input cohort, reconciliation, scientific inference, or global
candidate tables. Enable it explicitly in `gg_gene_summary_entrypoint.sh`:

```bash
hgt_summary_focus_direction_filter="custom"
hgt_summary_focus_direction_rules="/absolute/path/direction-rules.json"
```

A versioned JSON file defines the two endpoints independently. For example,
select fungal donors and let the existing category-1 trait select recipients:

```json
{
  "schema_version": 1,
  "donor": {"kind": "taxonomy", "rank": "kingdom", "values": ["Fungi"], "match": "within"},
  "recipient": {"kind": "any"}
}
```

| Selector | Fields | Meaning |
| --- | --- | --- |
| `taxonomy` | `rank`, `values`, optional `match` | Match the exact saved host-species rank column; use `species_rank` for the species rank. `hgt_summary_focus_species_taxonomy` supplies the table. No network lookup or best-hit substitution. |
| `tips` | `values`, optional `match` | Classify every full-tree descendant by membership in the explicit species-tip list. All-positive internal branches qualify automatically. |
| `branches` | `values`, optional `match` | Select exact named branches of the analysis tree, including terminal or internal incoming branches. Does not expand the list to ancestors or descendants. |
| `any` | no other fields | Leave this endpoint unconstrained; mapping must still be resolved. |

`match` defaults to `within`; `outside` requires all descendants to be outside
that endpoint's taxonomy/tip set. Mixed, unknown, empty and unmapped branches
are withheld, including for exclusion rules. A missing rank is unknown, never
an automatic nonmember. Multi-valued rank cells use the saved JSON rank array.
Names are exact; duplicate/unknown fields and ambiguous or absent tip/branch
identities stop the run. Explicit tip/branch rules require no taxonomy table.
Supplying rules with an off filter is an error, not an implicit opt-in.

Both endpoints must be specified. For a plant-only recipient set, replace the
`any` selector with `{"kind":"tips","values":["Species_one","Species_two"]}`
using the exact tree labels. A shared ancestor whose complete descendant set is
in that list qualifies. This is branch selection, not ancestral trait-state
reconstruction. Category-1 trait selection remains a separate subsequent stage.
The same ancestral event counts once by event ID in the aggregate; its per-tip
context reports must not be summed as independent acquisitions.

Use rule schema version 2 when allowed donors depend on the recipient, for
example for a curated host–parasite association table:

```json
{
  "schema_version": 2,
  "donor_tips_by_recipient": {
    "Parasite_one": ["Host_one", "Host_two"],
    "Parasite_two": ["Host_two"],
    "Parasite_with_no_verified_hosts": []
  }
}
```

Use exact sampled tree-tip labels. An event passes when every donor tip is
allowed for every recipient tip. An empty list records a recipient with no
eligible donor evidence, so an event involving that recipient is withheld.
The branch audit lists each recipient branch's common allowed donors. A
passing ancestral branch describes compatibility among sampled extant tips.
Keep observation sources and taxonomic scope alongside the rule file.

The existing Pfam, protein-length and scaffold evidence rules are unchanged.
They remain separate from direction and trait membership. Mixed/missing evidence
is not converted to a passing score, and no new support threshold is imposed.

To render only the focused reports, explicitly set
`hgt_summary_plot_scope="focused"` with `run_hgt_summary_plots=1` and
`run_hgt_trait_focus=1`. This produces the focused tables, three summary figures
and qualifying native family/context PDFs, while omitting the all-candidate
summary and family PDFs. The default `all` retains the original rendering scope.
Global candidate tables remain available in either scope. Raw/ZIP gene-family
results, alignments and reconciliations are reused; no new inference is run.

## Identity and audit

The full rooted descendant-clade sets of the reconciliation and analysis trees
must form a unique bijection. Internal labels may differ; missing species,
topology differences and ambiguous unary clades are not repaired by pruning or
name guessing. Original `generax_transfer`, GeneRax endpoint labels and event
IDs are retained. Separate `analysis_donor_node` / `analysis_recipient_node`
columns identify the verified analysis-tree endpoints. Filters, trait branches
and display edges use those IDs; gene-tree event matching retains original IDs.

`direction_rules.json`, `direction_event_audit.tsv`,
`direction_species_branches.tsv` and the focused manifest record the selectors,
full descendant labels, decisions, source hashes and surviving cohort. Changing
the rule file invalidates reuse, including when plots are disabled. Mutation
during generation fails before result publication. The filtering-flow figure
labels this as `Configured donor → recipient`, separate from the pair and trait
stages. Preserve original input tables and unfiltered reports.

`any` remains a compatible spelling of `off`. The explicit
`non_arthropoda_to_insecta` and `non_arthropoda_to_arthropoda` values remain
compatibility presets with their original rules and audit columns; general
projects should use `custom`. No project species or fungal assumption is a
GeneGalleon default. The standalone `focus_hgt_traits.py` CLI exposes the same
`--direction_filter` and `--direction_rules` options.

## Optional review of reversed events

Run the following post-summary command to admit additional focused candidates
using saved genomic neighborhoods. The normal summary and trait-focus commands
leave this review off. Supply the original event and exact event-gene tables
from the same summary attempt, its named analysis species tree, and the
existing species coordinate directory.

```bash
python workflow/support/review_hgt_neighbor_direction.py \
  --events hgt_transfer_events.tsv --event-genes hgt_transfer_event_genes.tsv \
  --species-tree undated_species_tree.nwk --species-taxonomy species_taxonomy.tsv \
  --gff-root output/species_gff_info --rules direction-rules.json \
  --output neighbor-direction-review
```

Repeat `--rules` to review several groups in one pass. The filename stem
identifies each profile. Taxonomy tables are needed only for taxonomy selectors.
Both endpoints must map to the same analysis tree used in the input summary.
An event is tested in reverse only if the configured rules fail in its recorded
direction and match in reverse. The proposed donor and recipient clades must
be disjoint. The audit retains the original GeneRax token, branch IDs and UFBoot
and adds separate proposed endpoints.

By default, a reverse candidate needs measured focal UFBoot and **two
independent forward-transfer orthogroups** whose recipient loci flank the same
focal locus, on the same scaffold in the same extant species, within
20,000 bp measured between feature edges. Both witness events must have the
same exact proposed direction and UFBoot at least 95. Flanking means
non-overlapping on either side. Transcripts at one locus and multiple events
from the same orthogroup do not count as extra witnesses. Candidate and
witness events both require a retained gene on each modeled side with the
existing candidate-free scaffold evidence profile. Missing or ambiguous
single-scaffold GFF coordinates do not supply evidence.

`--max-gap-bp`, `--min-neighbor-orthogroups`, and `--min-neighbor-ufboot` adjust
the witness requirements. `reverse_neighbor_audit.tsv` records every evaluated
reversed event, its decision, the exact focal locus and the supporting event
and gene IDs. `summary.json` records the thresholds and counts. A
`neighbor_supported_reverse` decision adds a **neighborhood-supported
candidate** to the configured direction. It keeps the original reconciliation,
does not establish direction independently, and does not override any separate
Pfam or protein-length filter.
