# Review gene annotations

Run this optional helper with Python 3.9+ from the repository root after refinement or
UTR reassessment. It reads local files and writes a single TSV to stdout. It
does not change annotations, rerun selection or create per-gene files.

```bash
review=workflow/support/review_gene_annotations.py
audit=effective/utr_audit/Species_name.json.gz
gff=effective/species_gff/Species_name.gff3.gz
python3 "$review" --utr-audit "$audit"
python3 "$review" --gff "$gff"
python3 "$review" --utr-audit "$audit" --gff "$gff" > review.tsv
```

Replace the paths with files from your publication. Plain UTF-8 JSON and
GFF3 also work. Direct output to a **new** file outside the publication.
With both options, UTR rows precede independent product warnings. There is
no ID join. A successful run with no findings prints just the header.

The reader streams the top-level JSON array one transcript at a time and
reads GFF3 by line until `##FASTA`. Check the exit status before using the
TSV. An error on stderr can follow earlier rows. Discard that partial report.
Use the current `transcript_utrs.complete` audit with both end choices,
per-side `candidates`, `native_status` and detailed `native_correspondence`.
Older summaries and incomplete records cannot establish zero-length ends.

## Read a UTR row

Find the source `species`, `gene_id` and `transcript_id`. For reassessments,
check `final_gene_id` and `final_exported` in the JSON `evidence` field when
present. Each row describes one transcript. A missing UTR alone says
nothing about CDS partiality.

* `missing_ends` is `both`, `5prime`, `3prime` or `none` in transcript
  orientation. Compare `utr5_length`, `utr3_length` (retained bases) and
  the individual `utr5_reason` and `utr3_reason` from the chosen projections.
* `issues` lists side-specific findings separated by commas. `no_candidate`
  means the evaluated sources reported `no_source_utr` or `no_candidate`.
  Check the original transcript, exon and UTR rows. Leave unsupported ends
  absent. For `projection`, compare the recorded donor paths to the selected
  coding boundary.
* `ambiguity_trim` covers any candidate trimmed at an ambiguous exonic
  base, even if some bases remain or a different candidate won. Compare
  `untrimmed_length` to the retained length and check the assembly outward
  from the CDS. A zero-length tie can leave `no_source_utr` as the chosen
  reason. See the per-side donor IDs and `other_candidates` in `evidence`.
* `unsupported_structure` and `unexportable` have blank end measurements.
  Check the structural reason, transcript ownership and exon containment,
  or trace the selected ID through the representative map and GFF3.

Use `native_correspondence` to interpret the coarser `native_status`.
This describes the native donor search independently of the chosen ends.
Untrimmed transcripts with both ends retained produce no UTR warning.

| Correspondence | Check before reprojection |
| --- | --- |
| `missing_prediction` | Was a native prediction supplied for this species? |
| `no_native_prediction_on_contig`, `no_coding_overlap` | Compare contig names, prediction coverage, assembly and coding coordinates. |
| `opposite_strand_coding_overlap` | Verify strand against the source annotation. |
| `ambiguous_coding_overlap`, `overlap_assigned_to_other_gene` | Inspect `native_candidates`, competing gene IDs, exact CDS and intron chains. Never force the longest donor onto a locus. |
| `mapped` | Check the assigned donor's actual end evidence. |

For a corrected interpreter with unchanged, verified inputs, use
[refinement reprojection](gene-model-refinement.md#re-evaluate-utrs-after-coding-model-completion)
with the source receipt and a fresh output directory. If the GFF3, assembly
or native prediction needs correction, fix it upstream and produce a new
refinement with those inputs. Reprojection reuses frozen evidence. Compare
the new audit by transcript and side before accepting any change.

## Read a product row

Each flagged `product` value retains its decoded text and `feature_id`.
Use the line number, feature type, sequence ID and parent IDs in `evidence`
to locate features without IDs. Attribute and list separators are split
before percent decoding. Literal `+` survives. Tabs and line breaks in
text fields are displayed as `\t`, `\r` and `\n`.

`locus_like_id` marks patterns such as `AT1G01010` or `LOC_Os01g12345`
embedded in a name. `decoded_semicolon` marks a semicolon inside the value.
`bare_domain` and `bare_family` flag those words at the end of a name.
These are prompts for manual review. Check the source description, locus
and functional evidence. A matching ID can be local and a semicolon can
be intentional. The report makes no species or function assignment and
proposes no replacement name.
