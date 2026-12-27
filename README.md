# GeneGalleon

![GeneGalleon banner](logo/banner.png)

[![Tests](https://github.com/kfuku52/genegalleon/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/kfuku52/genegalleon/actions/workflows/tests.yml)

GeneGalleon is a container-first comparative genomics and phylogenomics workflow suite.
It provides scheduler-ready staged pipelines for:

- transcriptome assembly and expression quantification,
- CDS/genome annotation with selectable [OrionGeno / ANNEVO prediction](docs/oriongeno-genome-annotation.md) and contamination filtering,
- optional [synteny-guided recovery of missing gene models](docs/gene-model-rescue.md) and
  [existing-model refinement and conserved isoform selection](docs/gene-model-refinement.md),
- local pairwise fractionation-bias and within-genome self-synteny retention analysis with LOCUSKIT,
- [pairwise genome synteny](docs/pairwise-synteny.md), including multi-species ribbon diagrams
  and combined pairwise dS dotplots with one colour scale,
- [reference-based fractionation reports](docs/main-stages-and-what-they-do.md#reference-based-fractionation-reports)
  with stable series colours and configurable publication plots,
- orthogroup inference,
- species-tree inference and dating,
- gene-family phylogeny and trait/evolutionary annotation,
- genome-evolution downstream analyses,
- orthogroup database generation.

The same entrypoints run through SLURM, UGE, PBS, or directly with Bash.

For repository development, `bash ./dev check fast` selects an authoritative
GeneGalleon SIF or Docker runtime automatically. See
[Development and Tests](docs/development-and-tests.md).

With a local container, run `bash ./dev demo` to exercise all eight entrypoints
in a fresh workspace. Use `bash ./dev demo wide --cpus 8` for broader offline
coverage. See the [reproducible plant demo](docs/demo.md).

## Quick Start

Clone the repository and run commands from its root:

```bash
git clone https://github.com/kfuku52/genegalleon.git
cd genegalleon
```

Prepare **one** runtime (see [host prerequisites](docs/container-build-and-runtime.md#host-prerequisites)):

```bash
# Linux/HPC with Apptainer or Singularity
IMAGE_SOURCE=public IMAGE=ghcr.io/kfuku52/genegalleon TAG=latest bash ./gg_container_build_entrypoint.sh

# Docker-only host
docker pull ghcr.io/kfuku52/genegalleon:latest
```

Then run the bundled query2family example:

```bash
bash workflow/gg_gene_evolution_entrypoint.sh
```

With no scheduler metadata or task override, this processes task 1 (`AHA` in
the bundled inputs), not every query file. Results go under
`workspace/output/query2family`. The default analysis may download the Pfam
database and CDSKIT model resources on first use; allow network access and
writable cache space. See [the example and rerun notes](docs/common-workflow-recipes.md#1-run-the-bundled-query2family-example).
Docker-only, local-build, HPC, and reproducible-tag options are covered in
[Container Build and Runtime](docs/container-build-and-runtime.md) and
[Common Workflow Recipes](docs/common-workflow-recipes.md).

## Output Examples

Query2family `AHA` tree plot with the bundled test-data panels, excluding the
expression pointplot:

![AHA query2family tree plot](docs/assets/example-plots/readme-aha-tree-plot.png)

Gene-family presence/absence and reference-gene ortholog summary for all three
bundled query families, with local synteny and gene-tree topology support:

![AHA, STRICTCHK, and YABBY ortholog presence with synteny and topology support](docs/assets/example-plots/readme-test-family-presence-absence.png)

All three families are detected in each of the seven test species.
The [presence/absence guide](docs/presence-absence.md) also covers optional
additional ortholog candidates selected by duplication confidence score and
duplication bars restricted to the displayed genes.

Orthogroup rarefaction from small illustrative test data. Curves show mean
counts across random species subsets; shaded bands show one standard deviation:

![Orthogroup rarefaction across random species subsets](docs/assets/example-plots/single-copy-ortholog-decay.svg)

See [Example Plots](docs/example-plots.md) for more outputs.

## Updating with an AI agent

To update GeneGalleon without losing project settings, use:

> Update GeneGalleon to the latest `origin/main`. Preserve all project-specific
> parameter values, scheduler settings, workspace inputs, and other local
> changes. Integrate upstream changes into the current configuration instead of
> replacing customized files wholesale. If a parameter was renamed or removed,
> migrate it appropriately or ask before proceeding. Do not use destructive Git
> commands or delete workspace data. Follow `AGENTS.md`, validate the updated
> version in a GeneGalleon container, and summarize the preserved settings,
> version change, and test results.

## Documentation

Detailed guides are split by topic:

- [Repository Layout](docs/repository-layout.md)
- [Execution Model](docs/execution-model.md)
- [Common Workflow Recipes](docs/common-workflow-recipes.md)
- [Gene-Tree Dating and OU Shifts](docs/gene-tree-dating.md)
- [Gene-Family Outputs and Progress Monitoring](docs/gene-family-outputs-and-progress-monitoring.md)
- [Reconciliation Database and Downstream Evidence](docs/gene-reconciliation-summary.md)
- [Presence/Absence Plots, Query Selection and Saved OG/HOG Anchors](docs/presence-absence.md)
- [Species-Tree Stage ZIP Storage](docs/species-tree-stage-zip-storage.md)
- [Migrating Legacy Unzipped Workspaces to ZIP Storage (audit, conversion, and rollback)](docs/workspace-storage-management.md)
- [Example Plots](docs/example-plots.md)
- [Container Build and Runtime](docs/container-build-and-runtime.md)
- [Workspace Layout and Data Model](docs/workspace-layout-and-data-model.md)
- [Input Conventions](docs/input-conventions.md)
- [Input Validation Performance](docs/input-validation-performance.md)
- [Formatted Input Cohort Aggregation and QC](docs/input-generation-cohorts.md)
- [BUSCO-Filtered Input Export Plans](docs/input-cohort-export.md)
- [Reliable Input Downloads](docs/download-reliability.md)
- [Main Stages and What They Do](docs/main-stages-and-what-they-do.md)
- [Pairwise Genome Synteny](docs/pairwise-synteny.md)
- [Native WGD Candidates and Duplication Origins (experimental)](docs/wgd-ssd.md)
- [Copy-number and CAFE Validation](docs/copy-number-cafe-validation.md)
- [GO Enrichment and Fixed-background Sensitivity](docs/go-enrichment.md)
- [GRAMPA Replacement with NWKIT MUL-Tree Reconciliation](docs/grampa-replacement.md)
- [Scheduler and Array Semantics](docs/scheduler-and-array-semantics.md)
- [Closed Scheduler-Log ZIP Storage](docs/scheduler-log-storage.md)
- [Input-Aware Resource Planning](docs/adaptive-resources.md)
- [Site Runtime Profiles](docs/site-runtime-profiles.md)
- [SHIROKANE AGE Guide](docs/shirokane-age.md)
- [Configuration and Common Parameters](docs/configuration-and-common-parameters.md)
- [HGT Detection Research](docs/hgt-detection-research.md)
- [Compression and FASTA Handling Policy](docs/compression-and-fasta-handling-policy.md)
- [Troubleshooting](docs/troubleshooting.md)
- [Development and Tests](docs/development-and-tests.md)
- [Shared NWKIT and CDSKIT APIs](docs/upstream-shared-apis.md)

## License

This repository is distributed under the MIT License. See [LICENSE](LICENSE).
