# CSUBST site workers and ancestral inputs

The site wrapper spends its CPU budget across orthogroups. With `P` CPUs
and `F` selected families, it runs up to `min(P, F)` workers. Each gets the
integer part of `P / workers` CSUBST threads. A worker also caps the thread
settings inherited by CSUBST and R for OpenMP, OpenBLAS, MKL and NumExpr.
A smaller existing library limit still applies.

## Eight-CPU comparison

The 2026-12-02 comparison used Linux arm64 Docker with an eight-CPU quota,
CSUBST 1.19.5 and the eight-tip, 100-codon
[scan fixture](../../workflow/tests/data/csubst_scan_inference/README.md).
A single IQ-TREE fit supplied the ancestral inputs. Each of eight orthogroups
used the same input and one branch pair. An independent worker pool ran the
regular `process_og_batch` path, including CSUBST and R plots. The synthetic
tip IDs used no PDB lookup. One warmup per configuration preceded three
measured runs in rotated order. The timer excludes input preparation,
candidate selection, digest verification and packing the final ZIP.

| Workers × threads | Three elapsed times (s) | Median (s) | Median sampled peak RSS (MiB) |
| --- | --- | ---: | ---: |
| 8 × 8 (previous) | 10.30, 12.52, 12.44 | 12.44 | 3,370 |
| 8 × 1 | 8.65, 13.84, 12.05 | 12.05 | 3,379 |
| 4 × 2 | 17.22, 14.55, 15.90 | 15.90 | 1,892 |

RSS sums the parent and its descendants every 100 ms and can count shared
pages more than once. Eight single-threaded workers honor the CPU allocation.
Their elapsed times overlap the old configuration on this small input.
Four workers use less memory and complete this workload more slowly.

SHIROKANE job `133937637` repeated the same analytical workload on an
eight-slot x86-64 node in an Apptainer SIF converted from the published
amd64 GeneGalleon image (CSUBST 1.19.4). Both revisions used the same SIF,
inputs and job-local scratch, with a warmup and three runs per configuration.

| Workload | Workers × threads | Median elapsed | Median sampled peak RSS |
| --- | --- | ---: | ---: |
| Eight families, one pair each | 8 × 8 (previous) | 11.69 s | 3,704 MiB |
| Eight families, one pair each | 8 × 1 (current) | 11.68 s | 3,704 MiB |
| Eight families, one pair each | 4 × 2 (four-worker alternative) | 20.48 s | 1,916 MiB |
| One family, three pairs | 1 × 8 (previous) | 33.15 s | 578 MiB |
| One family, three pairs | 1 × 8 (current) | 32.74 s | 578 MiB |
| One family, one pair | 1 × 8 (previous) | 13.65 s | 574 MiB |
| One family, one pair | 1 × 8 (current) | 13.99 s | 571 MiB |

A separate CLI replay used two families and three eligible branch pairs per
family. With `--max_per_og 0` all six pairs were published. With
`--max_per_og 1` the same two tied winners were published on both revisions.
ZIP member names, scientific tables, retained inputs, SVGs and rasterized
PDFs matched. The comparison fixed the random seed and SVG identifiers,
normalized generation times and the reported `--threads` argument, and checked
manifest sizes against the ZIP. Runtime logs were excluded from content
comparison.

For a full-stage comparison on another workspace, run the same command at
both revisions. Use an empty private output directory at the same path for
each measured run. The wrapper reuses an existing completed ZIP.

```sh
python workflow/support/csubst_site_wrapper.py --workspace-dir "$workspace" \
    --dir_out "$scratch/results" --trait "$trait" --arity_range 2-2 \
    --ncpu 8 --max_per_og 0
```

## Repeated ancestral input

For a family with several selected branch combinations, the first candidate
that needs the ancestral ZIP decompresses a shared input. Each candidate
gets a private writable copy, including any 3Di cache. The shared tree costs
up to one extra expanded bundle per active multi-candidate family. A retry
with an existing candidate tree uses the regular ZIP replacement path.

To time preparation on the target filesystem, pass an actual family ZIP
to the paired benchmark. It alternates the two paths, skips a warmup pair,
and verifies every candidate's relative filenames and SHA-256 digests.
The timer excludes hashing.

```sh
python workflow/benchmarks/benchmark_csubst_site_staging.py \
    "$family_dir/iqtree_anc/${og}_iqtree.anc.zip" --tmp-dir "$scratch" --candidates 4
```

On SHIROKANE, the eight-tip fixture's fitted state matrix was repeated 256
times to exercise decompression and local disk I/O. The resulting ZIP was
5,555,803 bytes and expanded to 77,172,508 bytes. The project SIF ran the
command above on job-local scratch using one warmup and three measured
pairs per row.

| Candidates in one family | Extract each time | Reuse within family |
| ---: | ---: | ---: |
| 1 | 0.167 s | 0.167 s |
| 4 | 0.663 s | 0.278 s |

The 58% reduction measures input preparation. With the original small input
in Docker, three real site analyses in one family took 19.39 s before and
18.49 s after (three-run medians). A single site analysis took 6.15 s and
6.04 s respectively. Those end-to-end samples overlap.

## Candidate filtering and table reads

The site wrapper indexes retained combinations by branch within a family once
its history reaches 16 entries. Every containing combination must include the
current candidate's least frequent branch, so only that branch's list needs a
subset check. Small histories use the direct scan. Orthogroup annotation reads
select the identifier and best-hit columns when parsing the TSV. Branch-to-tip
mapping also avoids copying the statistics frame and constructing a pandas
Series for each child identifier.

SHIROKANE job `133941975` compared the readers with `ffb2bd07` in the same
project SIF. Each variant ran in a fresh Python process on the same node and
job-local input copies. The times are medians of five alternating pairs after
one warmup pair. Reader time excludes input staging and verification. Peak RSS
includes interpreter startup and digest verification.

| Input and operation | Before | After | Peak RSS before → after |
| --- | ---: | ---: | ---: |
| Read annotation, 51,590 orthogroups × 83 columns, retain 6 columns | 0.412 s | 0.206 s | 272.6 → 218.4 MiB |
| Map branches to tips, 192 statistics files, 14,864 branches | 0.822 s | 0.548 s | 144.8 → 143.5 MiB |

The input samples used the full orthogroup annotation table and 192 evenly
spaced files from the sorted available branch tables. The returned annotation
frame and every branch's descendant-tip set matched the baseline.

The filter comparison used `itertools.combinations` in input order for K=3
then K=2 with an initially empty history. The dense case used two orthogroups
of 100 branches, taking the first 6,000 triples and all 4,950 pairs per
orthogroup (21,900 input rows). The small case used all triples and pairs
from five branches in each of 400 orthogroups (8,000 rows). The filter
returned the same ordered rows and history on every run. In arm64 Docker,
the five-pair median for the dense case was 1.790 s before and 0.075 s after.
The small case took 0.012 s with either version.

SHIROKANE job `133942248` repeated the filter comparison in the project SIF.
The dense case took 1.777 s before and 0.093 s after. Single-run timings for
the small case ranged from 0.021 to 0.222 s across both versions. Job
`133942492` timed 20 small cases per variant in the same Python process
to reduce that noise. The five-pair median per case was 0.0164 s before
and 0.0162 s after.

A separate Docker replay of the site wrapper CLI used two families with
three eligible branch pairs each and `--max_per_og` values of 0 and 1.
Both versions selected the same six and two pairs, respectively. Archive
member names, tabular outputs, retained inputs, SVGs and rasterized PDFs
matched after normalizing timestamps and excluding runtime log content.
