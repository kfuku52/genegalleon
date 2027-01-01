# Reproducible plant demo

With Bash 4+, Python 3.10+ and a [prebuilt GeneGalleon container](container-build-and-runtime.md),
run the following from the checkout. The host-side generator uses only the Python standard library.

```bash
bash ./dev demo verify
bash ./dev demo --out /tmp/my-plant-run
```

The `dev` script uses the first `python3` on `PATH`. Check `python3 --version`
and, if needed, put the `bin` directory of a Python 3.10+ installation first
on `PATH`. Plain `verify` generates fresh inputs and requires Python 3.10+.
On Python 3.9 you can still use `--help` and check existing inputs with
`verify --data`.

For the standalone [copy-number convergence example](copy-number-convergence.md#try-a-synthetic-panel),
`workflow.demo.dataset.convergence_panel` creates a separate synthetic tree,
trait table, copy matrix and `quality.tsv` with ten foreground clades and
known subsets. All six transcriptomes have zero copies of OG `1`. Compare
the ordinary search with `--quality` to see why that signal disappears when
the positive counts by source are fixed. The panel needs no curated inputs.
The CLI runtime tests check it separately from entrypoint flag coverage.

Omit `--out` for a new temporary directory. Keep the printed path to inspect the
outputs. Paths must be new. The command never runs an entrypoint in your project
workspace. It reads the original seven-species inputs from this checkout, with the
[existing example](test-dataset.md) left intact.

`verify` always uses the system temporary directory, as do `run`, `wide` and
`full` without `--out`. After resolving symlinks, this directory must be outside
`workspace/input`, any `--data` directory and `--resources`. Set `TMPDIR` to a
safe sibling or, for the three run modes, choose a new `--out` directory
outside the inputs.

`GG_TEST_RUNTIME=auto` prefers a local `GENEGALLEON_SIF` (default
`genegalleon.sif`) with Apptainer or Singularity, then the local Docker image
`GG_CONTAINER_DOCKER_IMAGE` (default `local/genegalleon:dev`). Set
`GG_TEST_RUNTIME=docker` or `sif` to require a specific backend. Use the
[development checks](development-and-tests.md) to verify runtime freshness.
The demo uses the installed image without updating it. Docker gets a pinned
image ID, no pull, no network and a four-CPU limit by default. SIF relies on
the site's network and resource policy. Use `--cpus N` to adjust the workflow
CPU budget. The scheduler settings assume 4 GiB per CPU. With two or more
CPUs the quick demo splits this budget between input generation and fractionation,
then between RNA assembly and annotation. After each pair both checks must
pass before the next stage can start. With one CPU the stages run sequentially
and the assembly reserves 1 GiB, subject to the scheduler's minimum reserve.
For the 14-tip family the initial IQ-TREE search uses up to three fixed
threads to avoid a thread benchmark on each run. Its model, seed and 1,000
bootstrap replicates are unchanged.

## Distribute the inputs

```bash
bash ./dev demo rebuild --recipe workflow/demo/recipe.json \
  --out /tmp/plant-inputs --archive /tmp/plants.tar.gz
bash ./dev demo verify --data /tmp/plants.tar.gz
bash ./dev demo --data /tmp/plants.tar.gz
```

`rebuild` requires `--out` to name a directory that does not yet exist.
For `--archive`, choose a destination directory that supports hard links.
`rebuild` uses a hard link there to publish the finished archive without
overwriting an existing file.

Pass the archive or a pristine extracted directory to `--data`. Share the
archive together with the checkout revision and the SHA-256 printed by
`rebuild`. Use trusted inputs. Checksums detect accidental corruption.
The archive contains the recipe, source IDs, SHA-256 inventory, local inputs,
expected values and [data notes](../workflow/demo/DATA.md). It excludes the
container, external databases, analysis outputs and credentials. The runtime
job in CI uploads this archive and the machine-readable results.

The default seed gives 98 CDS. It selects two real YABBY loci and one AHA per
species, ten artificial single-copy families and a family with a known loss
and duplication. It also builds an independent one-to-two synteny example.
Expression counts include tissue, species, transcript length and replicate
effects. The expression tables contain linear TPM. Two libraries each sample
3,000 read pairs from the simulated markers of one species.

To extend the dataset, copy the recipe and change the seed, marker count,
tissues, replicates, read depth, flanks or explicit transcript selections.
The species names, tree, reference species, lineage fixture and trait data
must agree. The extended WGD and orthogroup cases target the default seven
species and copy counts. Changing sample sizes can invalidate a test expectation.
Regenerate to a new location, inspect `truth/`, and run `verify` followed by
the workflow. Generation checks the exact original input digests. Update
source IDs, hashes and provenance together for any intentional source change.
Do not replace the curated inputs. Compressed bytes can vary between zlib
versions. Reproducibility tests compare two clean builds in the same runtime.

## What runs

Fractionation runs in a separate workspace. The other entrypoints share
the main workspace. Output manifests and resource records make disabled or
skipped required steps visible. A zero wrapper exit alone cannot pass the demo.

| Entrypoint | Flags | Evidence |
| --- | ---: | --- |
| input generation | 3 | Format and validate 7 species, compare every CDS sequence and length |
| transcriptome generation | 8 | Integrate paired reads, assemble with rnaSPAdes, select by length, quantify and merge. Match contigs to markers and check counts, TPM and mapping rates |
| genome annotation | 3 | Read the first species' existing models and check sequence lengths and GFF bounds |
| fractionation bias | 1 | Infer 16 known synteny links and check retention and plot integrity |
| genome evolution | 2 | Translate CDS and recover the 11 expected synthetic groups using OrthoFinder |
| gene evolution | 16 | Search YABBY, align, trim, infer and root a tree, map dN/dS with NWKIT, compare tips, branch IDs, TPM and artifact hashes |
| gene summary | 3 | Check presence, copies, tree and branch records, SQLite integrity and joins |
| progress summary | 0 | Check actual completion indicators for both libraries' species and the query family |

The supplied dated species tree is installed after the genome workflow.
No species-tree inference is credited in this quick case. The small taxonomy
cache is generated privately from the existing test lineage fixture. The
RNA assembly uses length-based ORF selection. The downstream family test
uses simulated multi-species expression independently of the assembly.
No annotations or biological predictions should be inferred from these
artificial examples. Small-sample or boundary warnings are expected in some
extended models.

Inspect `report.json` for each stage's CPU allocation, settings, actual steps,
elapsed seconds, peak individual-process RSS and results. Use `demo_seconds`
for total wall time because parallel stages overlap. Peak RSS covers a single
process, so it excludes memory used by other processes in the container.
`coverage.tsv` distinguishes each entrypoint's flags. Per-stage logs and
analysis results live under `workspace/`. For example, inspect
`workspace/output/query2family/tree_plot/YABBY_tree_plot.pdf` and
`workspace/output/query2family/mapdnds_branch/YABBY_mapdNdS.tsv`.
A clean run is targeted at under five minutes on four CPUs. Provisioning
and rebuilding a container are outside that measurement.

## Wider offline validation

```bash
bash ./dev demo wide --cpus 8 --out /tmp/plant-wide
# Or use a distributed archive in a second fresh workspace.
bash ./dev demo wide --cpus 8 --data /tmp/plants.tar.gz --out /tmp/plant-archive
```

Use the default seven-species recipe. This exercises all eight entrypoints
and 139 of 142 registered flags, including the 36 quick checks. The runner
builds its references inside the container and creates the larger diploid
read library in the run directory. Both regenerate from the existing demo
archive without external downloads. The synthetic labels, profiles and
models test software behavior. They cannot establish biological accuracy.

| Entrypoint | Flags | What the additional runs check |
| --- | ---: | --- |
| Input generation | 10 | Traits, taxonomy, BUSCO, model rescue, protein support and refinement |
| Transcriptome generation | 14 | Classification, removal of a known contaminant, BUSCO before and after filtering, assembly report |
| Genome annotation | 20 | Protein matches, localization, genome and CDS filtering, scaffold composition, diploid fits, JCVI, paralog Ks and refined transcript counts |
| Fractionation bias | 1 | Compare two genomes and measure within-genome retention |
| Genome evolution | 48 | BUSCO, OMArk summary, ASTRAL, dating, calibration diagnostics, reconciliation, copy-number models, CAFE, GO, WGD and synteny |
| Gene evolution | 34 | Protein, domain and motif searches, localization, GeneRax, ancestral reconstruction, dN/dS, CSUBST, dating, expression and duplication origin |
| Gene summary | 12 | Reconciliation, product database, HGT reports, CSUBST site summaries, candidate export and taxonomy |
| Progress summary | 0 | Check both family and transcriptome completion |

Up to four jobs share the requested CPUs. Tree inference starts after
input generation publishes BUSCO hits. Quantification waits for both
refinement and RNA metadata. The family analysis uses the simulated
tree and a separate count panel. The report records each workspace,
CPU allocation, elapsed time, observed stages and checked results.
A shared flag passes only when every scheduled case for it passes.

The offline controls include the following.

- The MMseqs2 database assigns Amborella Marker02 to another family.
  Each filtered FASTA must lose precisely that marker. Two BUSCO markers
  remain complete. The simulated diploid library must yield an AB peak
  and a successful diploid GenomeScope fit.
- In a private three-species panel, Marker08 is hidden in the CDS and GFF.
  The genome is unchanged. This offline case supplies a synthetic negative
  rRNA control and tests Swiss-Prot QC with the bundled proteins. It omits
  the external OMAmer and Swiss-Prot decision databases. Private work must
  be retired before quantification. The recovered CDS and per-library read counts
  must match the original simulation. The separate localization fixture
  trains a tiny cdskit model with arbitrary labels.
- JCVI must find 36 paired anchors on two synthetic chromosomes.
  With `run_paralog_ks=1`, DIAMOND and MCL independently recover those
  same 36 families from CDS. The test verifies every ID pair, 150 retained
  codons, finite positive Ks and Ka, their ratio and unit node weights.
  The [paralog Ks stage](main-stages-and-what-they-do.md#paralog-ks-distribution)
  runs from the original demo archive without additional downloads.
- GRAMPA uses a simulated rooted Marker00 tree with membership checked against
  OrthoFinder. The four dating chains must converge and pass calibration
  diagnostics. The CAFE run uses two gamma categories and checks branch
  changes and both simulated GO terms. Empty significant sets and the
  CSUBST report of no analyzable combinations are expected.

Inspect the exact exclusions from a completed run with

```bash
awk -F '\t' 'NR>1 && $2!="" && $6!="passed" {print $1, $2, $6}' /tmp/plant-wide/coverage.tsv
```

Three flags remain outside this offline suite. The two `run_species_omark`
cases require OMAmer, OMArk and a compatible database. The independent
`run_build_species_omark_summary` case parses seven simulated `.sum` files.
Genome annotation's `run_subphaser` requires SubPhaser and matching
inputs. All three remain `not_run`.
Use the extended cases below for reference-backed tests. The quick, wide
and full commands have separate coverage reports.

## Extended validation

```bash
bash ./dev demo full --data /tmp/plants.tar.gz --resources /path/to/downloads
```

This command runs the quick demo first. It then uses new workspaces for
taxonomy, a separate twelve-family WGD count scan and optional reference-backed
analyses. WGD data serve as evidence for the classification stage only.
The count scan uses no bootstrap calibration. The family case enables all
34 gene evolution flags, including GeneRax, FIMO, PGLS, CSUBST and WGD
classification. It also checks the CSUBST summary. This case requires local
`cdskit_models` (targeting5-v1), `jaspar`, `pfam` and `uniprot_sprot`
subdirectories. When the localization model and Swiss-Prot caches are available,
the annotation case checks predicted classes, Swiss-Prot matches and the
scaffold histogram. The orthogroup case uses Swiss-Prot to annotate the
OrthoFinder catalog, selects the expanded group with at least eight genes,
then analyzes and summarizes that entire selected catalog. Copies of caches
can require several GiB of temporary space.

With a prepared `busco_downloads/lineages/embryophyta_odb12` cache, the
marker case separately checks the larger original CDS collection from this
checkout, the seven BUSCO tables and the merged summary. It keeps only markers with
one copy in every species. The reference dataset tested here produced one
such marker. The case checks alignment, trimming, concatenation, individual
and concatenated IQ-TREE analyses, ASTRAL, tip sets and plots. Amborella
serves as the outgroup. A species tree based on one marker is useful only
for testing the workflow. The original CDS digests must match the recipe.
This optional scan alone can take more than ten minutes. Neither the lineage
cache nor that larger CDS collection is part of the portable archive.

**The bundled cases cover a subset of the 142 flags.** A full run exits
nonzero with `incomplete` if any remain unverified. It never credits an
unexecuted option. In `coverage.tsv`, `failed` marks an attempted case that
did not pass all of its checks, `not_run` marks an unattempted flag and
`missing_references` indicates an unavailable cache.

Other scenarios require additional data or execution environments, including
prediction backends, several species-tree and population analyses and
external services. Continue to use the dedicated
[validation lanes](development-and-tests.md) for provider connections,
GPU qualification, multi-task arrays, recovery, failure and numerical tests.

For site-specific cases pass `--cases /path/to/cases.json` to `full`. The
runner reads this file once and checks the entire nonempty JSON array before
creating the run directory or starting the runtime. If the file is missing
or malformed, a workspace is missing, or any case has an invalid structure,
the command exits without writing a report. Case errors identify the file,
case number (starting at 1) and offending field.

Keep `--out` outside every case workspace. If you omit `--out`, the system
temporary directory must also be outside every workspace. The runner resolves
symlinks before checking these paths. A sibling directory is fine.

Each case names a registered `entrypoint` and an existing trusted `workspace`
directory. Relative workspace paths start at the directory containing the
JSON file. Supply all inputs and prerequisite caches there. Optional
`settings` map exact editable parameter names to strings, numbers or booleans.
Enable run flags only in `expect`, which must contain at least one flag
registered for that entrypoint.

Each flag needs an `output` path and a recorded `stage` name, a `producer`
JSON path, or both. Use paths relative to the case workspace. Optional
`rows` (a nonnegative integer) and `sha256` (64 lowercase hexadecimal digits)
add exact checks. Just before copying each fixture, the runner checks for
symlinks and verifies that the declared files are inside the workspace and
do not already exist. After execution it checks the nonempty output, any
named stage and the matching output digest in any declared producer record.

```json
[
  {
    "entrypoint": "genome_annotation",
    "workspace": "prepared-annotation",
    "settings": {"genome_annotation_backend": "none"},
    "expect": {
      "run_collect_gff_info": {
        "stage": "Gene trait extraction from gff files",
        "output": "output/species_gff_info/Amborella_trichopoda_gff_info.tsv",
        "rows": 13
      }
    }
  }
]
```

The bundled [coverage registry](../workflow/demo/coverage.tsv) is checked
against `bash ./dev config-schema json`. Register new flags with their
entrypoint, scenario, suite and evidence. Update the relevant output checker
and tests when changing demo behavior. Registry membership alone does not
count as a successful run.
