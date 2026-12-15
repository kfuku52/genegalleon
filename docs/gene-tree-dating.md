# Sequence dating and OU shifts

Gene-family dating (`run_tree_dating=1`) uses `nwkit radte --backend native`.
The native sequence engine remains the default; IQ-TREE is also selectable.
Native RADTE is an **experimental, exploratory estimator**. A nominal 95%
interval is not a demonstrated 95% guarantee across gene families. This also
applies when IQ-TREE supplies the sequence likelihood. Report ages as
"exploratory RADTE estimates with conditional, nominal intervals" and retain
the actual estimator and unavailable/calibration-limited interval diagnostics.
Dating is disabled by default (`run_tree_dating=0`). See the
[independent native validation record](native-dating-validation.md) for measured
coverage, numerical fixes and validation limits.
The species tree must be a dated, rooted, ultrametric chronogram with positive
branch lengths. An undated substitution tree is not a time calibration.

By default, RADTE treats the trimmed CDS alignment as nucleotide sites and
fits **`GTR+R4`**. Protein mode fits **`LG+R4`**. Both use four FreeRate
categories. Each fit estimates substitution parameters on an
unclocked tree and holds them fixed during dating. Both modes use native
`inference=auto`, `likelihood=auto`, and **95% profile intervals**.
Auto may use validated quadratic marginal inference or exact conditional joint
MAP; the actual estimator and diagnostics are recorded. Profile intervals are
conditional on the species ages, reconciliation, and fitted substitution model;
they are not MCMC posterior intervals. Failed or calibration-limited intervals
are reported by NWKIT, without silently changing uncertainty methods. In auto
mode, a failed quadratic check during profile exploration triggers a recorded
refit of both point estimates and profile intervals with exact likelihood.

### Species age intervals

Species ages stay fixed. The fitted interval for a fixed age has equal
endpoints when intervals are available. External intervals describe the
uncertainty reported by the species dating analysis. They are displayed
separately and do not change the calibration, the fitted gene ages or the
profile intervals for duplications.

With `radte_species_intervals_tsv=auto` (the default), GeneGalleon looks for
`mcmctree_95CI.nhx` beside the pruned species tree in `parameters/`, then in
`output/species_tree/mcmctree_main/`, as in the gene-summary plots. It
matches surviving splits to the pruned dated tree by their descendant
species, checks the ages, and discards splits collapsed during pruning.
Internal labels and child order can differ. Incompatible trees or malformed
intervals cause an error. Without the annotated tree, dating continues
without external intervals.

Families sharing the same pruned tree reuse
`parameters/dated_species_tree.pruned.intervals.tsv`. The cache tracks both
input trees and the generated table. RADTE receives the table through
`--species-node-intervals-tsv` and records the annotations in
`*.species.tsv` under `input_interval_*`. MCMCtree HPD intervals retain
their level and kind. Equal-tailed intervals use the `credible` kind.

To disable automatic annotation, set
`GG_GENE_EVOLUTION_RADTE_SPECIES_INTERVALS_TSV=none`. To override the
automatic source, set it to an absolute or workspace-relative TSV path.
Supply columns `node` (or `species_event_id`), `lower`, `upper`, `level`,
`kind`, and `source` for the pruned tree only. RADTE checks explicitly
supplied tables as given.

## Configuration

Edit `workflow/gg_gene_evolution_entrypoint.sh`, or use the corresponding
`GG_GENE_EVOLUTION_` environment overrides:

```sh
export GG_GENE_EVOLUTION_RUN_TREE_DATING=1
export GG_GENE_EVOLUTION_RUN_RECONCILIATION=1  # for the LCA route
export GG_GENE_EVOLUTION_RADTE_MODEL=auto
export GG_GENE_EVOLUTION_RADTE_SEQUENCE_THREADS=auto
```

Set `gene_tree_model` once to change IQ-TREE, GeneRax and RADTE together.
For example, use `GG_GENE_EVOLUTION_GENE_TREE_MODEL=GTR+R6` for CDS or
`GG_GENE_EVOLUTION_GENE_TREE_MODEL=LG+G4` for proteins. Leave `radte_model=auto`
to share the model. Automatic dating follows GTR, HKY, JC, JC69 or F81 on
CDS and LG or Poisson on protein. With a translated CDS tree or a different
base model it warns and uses the dating default for the original alignment.
The model modifiers must be supported by each program in use.

To override the dating step, `radte_model` accepts a complete model string
and forwards it to `nwkit radte -m`.
The native and IQ-TREE engines share this setting. The choice of engine
remains explicit. A bare model uses homogeneous rates. Use `+G4` for four
gamma categories or `+R4` to estimate four FreeRate rates and weights.
Native examples for the same trimmed coding alignment include
`GY+F3X4+R4` (codon sites) and `GTR+R4` (nucleotide sites). Their branch
rates have different units. For protein alignments try `LG+R4` or
`LG+F+I+R4`. Consult the [NWKIT model guide](https://github.com/kfuku52/nwkit/blob/master/docs/guides/RADTE.md)
for engine-specific support.

For a large family, `GG_GENE_EVOLUTION_RADTE_UNCERTAINTY=none` requests a
point estimate only. The default profile intervals require repeated fits
for each free age. Native automatic inference above the 600-edge quadratic
limit uses exact likelihood with conditional joint MAP.

| Parameter | Default | Meaning |
|---|---|---|
| `gene_tree_model` | `auto` | Shared tree model. Defaults to `GTR+R4` for CDS and `LG+R4` for proteins |
| `radte_initial_model` | `auto` | Native GTR or LG starting estimates with `+Rk` or `+Gk`. Choose `auto`, `iqtree`, `generax` or `none` |
| `radte_model` | `auto` | Follow the compatible tree model or set a complete dating model |
| `radte_sequence_threads` | `auto` | Per-fit thread cap for the selected engine. A positive integer requests a smaller cap. |
| `radte_sequence_engine` | `native` | `native` or `iqtree`; both use NWKIT dating constraints and conditional intervals |
| `radte_iqtree_interface` | `auto` | Use an installed external library worker when available; `cli` selects standard exports, `library` requires the worker |
| `radte_iqtree_worker` | empty | Optional path to an externally built `nwkit-iqtree-worker` |
| `radte_kappa`, `radte_omega` | empty | Estimate supported parameters; numbers fix them. ω is only for GY94, κ for HKY/GY94 |
| `radte_gamma_shape` | empty | Estimate gamma shape for `+G` models only |
| `radte_inference` | `auto` | `auto`, `marginal`, `joint-map` |
| `radte_likelihood` | `auto` | `auto`, `exact`, `quadratic` |
| `radte_uncertainty` | `profile` | `profile`, `laplace`, `bootstrap`, `none` |
| `radte_bootstrap_workers` | `1` | Concurrent bootstrap refits with NWKIT 0.47.7 or later. Use a positive integer or `auto` for the task's CPU allocation. |
| `radte_interval_level` | `0.95` | Nominal conditional interval level; general coverage is unvalidated |
| `radte_rate_sd` | empty | Estimate log-rate SD; a number fixes it |
| `radte_max_age` | `1000` | Upper age limit for above-root duplications, in the species tree's time units |
| `radte_maxiter`, `radte_seed` | `1000`, `1` | Optimizer iterations and random seed |
| `radte_species_intervals_tsv` | `auto` | MCMCtree annotations if present, `none`, or a workspace-relative or absolute interval table |

GeneGalleon caps each fit at the allocated task CPUs divided by concurrent
bootstrap workers, rounded down. For example, eight CPUs and two workers
allow four native or IQ-TREE threads per worker. Each worker needs memory
for its own refit. GeneGalleon limits nested BLAS threads to one during
parallel execution.

### Starting values from the same alignment

For CDS GTR and protein LG with `+Rk` or `+Gk`, `radte_initial_model=auto`
uses the initial IQ-TREE fit when available. The base model, rate distribution
and category count must match. For example, a `GTR+R5` fit can initialize
`GTR+F+R5`. Switching to `GTR+R6` or `GTR+G5` skips automatic transfer.
IQ-TREE must be enabled and the alignment must be unchanged. Orthogroup
extraction that changes the alignment disables reuse of the earlier fit.
Models with `+I`, `LG+F`, fixed gamma shape, legacy split settings and the
external IQ-TREE dating engine keep their usual starts.

| `radte_initial_model` | Source for the first native RADTE fit |
| --- | --- |
| `auto` | Initial IQ-TREE estimates when compatible, otherwise the usual starts |
| `none` | Usual starts |
| `iqtree` | Require the matching IQ-TREE fit |
| `generax` | Require GeneRax on this alignment and use its last gene optimization checkpoint |

The workflow passes FreeRate weights and rates or the gamma shape α via
`nwkit radte --initial-model`. GTR also passes exchangeabilities. RADTE
recomputes nucleotide frequencies. LG retains its published exchangeabilities
and amino acid frequencies. GeneRax estimates its own parameters and can
supply starts for RADTE. It does not take the IQ-TREE fit as a start.

Use a runtime with NWKIT support for the selected starting model.
RADTE re-estimates the supplied values, keeping its usual branch-length
initialization. FreeRate keeps a second independent start. Gamma uses one fit.
Local optima and run time can differ, so check the inferred dates when changing
this setting. The native manifest records the input string in
`options.initial_model` and the final estimates in `sequence_model`.

The initial IQ-TREE stage saves a small `.nwk.model` file beside its tree
when needed. Selecting `generax` also saves a `.nhx.model` file beside the
reconciliation. Producer manifests track the files. Downstream manifests
record the starting values used. A previous run without a required file
may need to rebuild the corresponding stage under the normal artifact
policy. A requested source must be available before dating can run.

### Migrating existing runs

Replace `generax_model` with `gene_tree_model` and
`GG_GENE_EVOLUTION_GENERAX_MODEL` with `GG_GENE_EVOLUTION_GENE_TREE_MODEL`.
The old names warn and apply the shared model. Conflicting values fail.

For the previous protein gamma model, set `gene_tree_model="LG+G4"`.
For the previous CDS models, set `gene_tree_model="GTR+G4"` for IQ-TREE and
GeneRax and `radte_model="GY+F3X4+G4"` for dating. Set
`iqtree_ufboot_reuse_model=0` and `radte_initial_model=none` to disable reuse.
The workflow records each resolved model in its stage manifest. If a tracked
result uses a different model, the default [stale-artifact policy](troubleshooting.md)
stops the run. To regenerate affected results after preserving prior outputs,
set `GG_GENE_EVOLUTION_ARTIFACT_STALE_POLICY=rebuild`.

With `radte_model=auto`, fixed CDS `radte_kappa` or `radte_omega` retain the
prior GY94 gamma model. A fixed `radte_gamma_shape` keeps an explicit compatible
native gamma tree model. With the default FreeRate tree it selects GY94 gamma
for CDS or LG gamma for protein. Leave all three empty for automatic starts. Deprecated split settings also require `auto`,
emit a deprecation warning and preserve the previous gamma defaults.
Clear the deprecated fields when switching to a complete model. Conflicting
configurations fail before estimation.

| Deprecated settings | Equivalent `radte_model` |
|---|---|
| `radte_substitution_model=gy94` with default frequencies and gamma | `GY+F3X4+G4` |
| `radte_substitution_model=gtr` and `radte_gamma_categories=1` | `GTR` |
| `radte_substitution_model=ecmk07` and `radte_codon_frequencies=f` | `ECMK07+F+G4` |
| `radte_iqtree_model=GY+F3X4+R4` with the IQ-TREE engine | `GY+F3X4+R4` with the same engine |

Codon models currently require standard genetic code 1 for every represented
species, including per-species overrides. Complete in-frame codon gaps and IUPAC
ambiguities are accepted; partial gaps, frames not divisible by three, and stop
codons are errors. GY94 permits only single-base changes. ECMrest uses published
single-base exchangeabilities; ECMK07 also permits multi-base changes. ECM has no
free κ/ω multiplier. The native engine records codon rates in expected nucleotide changes per
codon site per time unit. Its `RADTE.md` documents normalization and frequency
pseudocounts.

## Selecting IQ-TREE

```sh
export GG_GENE_EVOLUTION_RADTE_SEQUENCE_ENGINE=iqtree
export GG_GENE_EVOLUTION_RADTE_MODEL='GY+F3X4+R4'
```

For an explicit IQ-TREE model, leave `radte_kappa`, `radte_omega`, and
`radte_gamma_shape` empty and specify fixed parameters in the model string.
Use `radte_sequence_engine=native` with a supported native model to switch back.

IQ-TREE receives the reconciled topology and the same alignment used for dating.
NWKIT retains the species-age constraints, clock optimization and CI computation.
IQ-TREE model parameters are fitted once and frozen during dating. NWKIT uses
unmodified IQ-TREE 3 through its standard IQ2MC CLI (`iqtree3`) for the initial
model fit. For repeated branch evaluations, `auto` uses an installed external
library worker when available, otherwise the CLI. `library` explicitly requires
the worker. No analysis downloads or builds software. NWKIT computes full observed
curvature from branch scores, caches repeated evaluations and retains shared
marginal-profile matrices. Threads follow the per-fit CPU cap. No MCMCTree process is
launched and no upstream source extension is needed.

The adapter supports reversible NT models JC/HKY/GTR/F81, AA models
Poisson/LG/WAG/JTT, and codon models GY/MG/ECMK07/ECMrest, with compatible frequency,
`+I`, `+Gk`, and `+Rk` options. It requires at least three sequences and standard
code 1 for codons. ModelFinder, partitions and mixture models are not yet exposed.
Failed or unsupported IQ-TREE evaluations stop the stage and preserve the previous
published results; there is no implicit change of engine.

IQ-TREE uses its own frequency estimator and branch-length units. For ECMK07,
its codon-event rate differs from the native nucleotide-change rate. Compare
absolute rates only after converting units. The manifest records the engine,
requested/frozen model, fitted parameters and IQ-TREE executable identity. The
normal downstream filenames and fixed-species-age/display-only-CI policy apply
to both engines. The executable must be IQ-TREE 3 or later with IQ2MC support.

New standard GeneGalleon container builds include the official IQ-TREE 3 CLI
and external library worker. With `radte_sequence_engine=iqtree`, the default
`radte_iqtree_interface=auto` selects it automatically. Check availability with
`python -m nwkit.iqtree_library check --interface library` inside the container.

For development against a local NWKIT checkout, an overlay is also available:

```sh
BASE_IMAGE=local/genegalleon:dev \
IMAGE=local/genegalleon:iqtree3-dev \
bash container/build_iqtree3_overlay.sh /path/to/nwkit
```

The wrapper clones https://github.com/iqtree/iqtree3 recursively without source
changes. It builds the CLI and library from the same snapshot and installs the
library worker as a separate runtime executable, outside NWKIT’s Python package. The default branch is declared in `container/source_branches.env`;
`IQTREE_REPO_SHA` may select a one-off reproduction. Resolved revisions, source
checksums and binary identity are build metadata under `/opt/pg/logs`.
The worker identity is recorded in `iqtree3_library_worker.json`. For manual
setup outside this overlay, see the
[NWKIT library guide](https://github.com/kfuku52/nwkit/blob/master/IQTREE_LIBRARY.md).
Use `GG_CONTAINER_RUNTIME=docker` and
`GG_CONTAINER_DOCKER_IMAGE=local/genegalleon:iqtree3-dev` for this image.
Docker validation does not establish SIF compatibility. Historical custom-session
benchmark reports do not describe this official CLI path.

## Reconciliation, results and reruns

GeneRax NHX annotations or NWKIT LCA reconciliation TSVs identify species events.
Without GeneRax, enable `run_reconciliation=1` before dating; the stage writes
`reconciliation/<family>_reconciliation.tsv` from the same active rooted gene tree (after query-family extraction).
GeneRax's species-tree node names are mapped by descendant clades onto the dated
species tree, requiring identical rooted topology. GeneRax substitution branches
do not supply species ages. Transfer events fail explicitly.

Existing downstream paths remain `dated_tree/<family>_dated.nwk` and
`dated_tree_log/<family>_dated.log.txt`. The latter now contains the NWKIT run
manifest. Full native tables, likelihood summary, manifest, and PDF are stored
under `dated_tree_native/<family>_radte.*`. The orthogroup summary reads the actual
estimator, sequence model, uncertainty status, and interval level from this
manifest. Native results also retain `dating_interpretation` (exploratory,
conditional, with general coverage unestablished) and `dating_diagnostics` in
the orthogroup statistics. An unavailable interval remains unavailable even
when the point estimate completed. Historical text logs remain readable for
historical results.

The cache includes the alignment, reconciliation, species tree, model settings,
external interval table, genetic-code overrides, NWKIT identity, and the selected
sequence engine, IQ-TREE model/executable identity, selected interface and
external library/worker identity. Old RADTE
results do not satisfy this provenance. To recompute stale results, use the
workflow's explicit `artifact_stale_policy=rerun` setting. Output publication is
transactional: an inference or rendering failure preserves the previous bundle
and does not delete downstream analyses.

OU shift detection uses [NWKIT native OU analysis](native-ou-shifts.md), enabled
with `run_native_ou=1`. The default is AICc with an automatic shift cap and convergence search. JSON, TSV and PDF
outputs replace kfl1ou RData and tables; dated-tree inputs and the NWKIT source
identity participate in cache validation. The legacy RADTE R program and kfl1ou
are no longer installed in new containers. PAML remains available for the
separate species-tree workflow.

### IQ-TREE numerical limits

IQ-TREE can produce nonfinite scores near zero-length codon branches. NWKIT
rejects nonfinite exports and preserves the previous published bundle. It does
not patch IQ-TREE, floor branches or change the fitted model to conceal numerical
failures. Upstream numerical defects require an upstream fix. Validation of
ordinary Gamma and FreeRate inputs does not cover every numerical boundary.

The unmodified official IQ-TREE 3.1.4 validation also compares sibling codon
branches near `8e-11` and `6e-11` with independent SciPy matrix-exponential
pruning. This case passes at the existing IQ2MC text-export tolerances
(NLL absolute `2e-5`; score relative `1e-5`, absolute `3e-4`). It requires no
upstream patch and does not establish accuracy at every numerical boundary.

See the [official IQ-TREE 3 validation record](iqtree3-validation.md) for the
container build and completed checks.
