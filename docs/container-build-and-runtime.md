# Container Build and Runtime

## Host prerequisites

Clone the repository before running its wrappers; commands on this page start
at the repository root. Use Linux with Apptainer/Singularity for SIF execution,
or a running Docker daemon on Linux/macOS (including a Linux VM on Apple Silicon).
Published container platforms are `linux/amd64` and `linux/arm64`. Scientific
Python/R programs run inside the image rather than a host environment.
The arm64 profile excludes Trinity and the jellyfish CLI; see
[architecture limitations](../container/README.md#important-caveats) before
choosing transcriptome assembly settings.

Image retrieval and first-use reference/model downloads need network access.
Keep the workspace and its `downloads/` cache writable. Reference helpers reuse
available system databases or download into workspace caches; a pulled image
does not include every analysis database or model. See
[reference cache troubleshooting](troubleshooting.md#taxonomy-or-database-cache-issues).
Local image compilation is a substantial separate operation requiring Docker
Buildx or native Apptainer build support; pulling a published image avoids it.

### One-command build (local/public selectable)

```bash
IMAGE_SOURCE=local IMAGE=local/genegalleon TAG=dev bash ./gg_container_build_entrypoint.sh
```

Defaults:
- `IMAGE_SOURCE=auto`
- `MODE=load`
- `BUILD_TARGET=runtime` for local builds; `development` adds APT compilers and headers
- `PLATFORMS`: inferred from host arch (`linux/amd64` or `linux/arm64`)
- `BUILD_SIF`: `1` on Linux, `0` on macOS hosts where Apptainer/Singularity is typically unavailable
- `OUT=<repo-root>/genegalleon.sif`
- `IMAGE_SOURCE=local`: build from `container/Dockerfile` via Docker Buildx, or build a SIF natively with Apptainer/Singularity when Docker is unavailable and `BUILD_SIF=1`
- `IMAGE_SOURCE=public`: pull `docker://IMAGE:TAG` directly with Apptainer/Singularity
- `IMAGE_SOURCE=auto`: prefer local Docker builds when Docker Buildx is available; otherwise, when `BUILD_SIF=1`, pull a registry image directly or fall back to the published GHCR image

Useful overrides:
- `BUILD_SIF=0` to skip `.sif` conversion
- `BUILD_TARGET=development` to build a development image, or use `bash ./dev build`
- `GG_BUILD_JOBS=N` to limit jobs per native Make/R build (default: `2`)
- `ENGINE=singularity` to force Singularity instead of automatic runtime detection
- `NATIVE_BUILD_FAKEROOT=always` to force `--fakeroot` for native local builds on sites that support it

Local build and freshness wrappers require Python 3.9 or newer on the host to enumerate
Docker inputs. The runtime fingerprint covers files consumed by Docker `COPY`,
including untracked source files, while excluding bytecode, Python test caches,
and editor backups with the same rules as `.dockerignore`. Importing a build
helper therefore does not invalidate an otherwise unchanged runtime. Unsupported
`ADD` inputs and symlinked context inputs fail explicitly rather than receiving
an incomplete fingerprint.
Native SIF builds stage that same filtered source list, including
`source_branches.env`, instead of copying host caches and unrelated build helpers.

The build runs a bundled GeneRax reconciliation and checks for its output tree.
On Linux arm64 the Bioconda build `2.1.3 h140611f_3` exited with status 134
on this input. The existing fallback build `h140611f_2` produced the tree.
Recheck the same input with a newer normally resolved package before retiring
the fallback. [GeneRax smoke test](../container/scripts/ensure_generax_stable.sh)

Use `gg_container_build_entrypoint.sh` when you want the default SIF path pinned
to `<repo-root>/genegalleon.sif`. Bare `apptainer build ...` writes to the
current working directory unless you pass an explicit output path.

Public image example:

```bash
IMAGE_SOURCE=public IMAGE=ghcr.io/kfuku52/genegalleon TAG=latest bash ./gg_container_build_entrypoint.sh
```

Native local build example on a Docker-less host:

```bash
IMAGE_SOURCE=local IMAGE=local/genegalleon TAG=dev bash ./gg_container_build_entrypoint.sh
```

If your site requires explicit rootless escalation for definition-file builds, retry with:

```bash
NATIVE_BUILD_FAKEROOT=always IMAGE_SOURCE=local bash ./gg_container_build_entrypoint.sh
```

### Use CI-published GHCR images (recommended for users)

This repository now includes CI workflows that publish container images to GHCR:

- periodic publish: `.github/workflows/container-ghcr.yml`
  - schedule: daily at 04:00 JST
  - compares repository files, resolved moving branches, and the UTC daily
    security-refresh epoch with both published platform images
  - the new daily epoch forces a small final Ubuntu package refresh even when
    the earlier, expensive image layers remain cached
  - computes the shared build and runtime fingerprints in the preparation job
  - publishes `YYYYMMDD-<sha7>-<source-hash12>`, `sha-<sha7>`, and `latest` after both
    platform runtime suites pass against the built image digests. Each platform
    stops its suite at the first failure while the other platform continues.
  - passes digests as build job outputs so `Re-run failed jobs` can reuse
    successful builds and retry a failed platform validation
  - after publication, validates an amd64 SIF from the immutable tag and primes
    the exact SIF cache used by subsequent commit checks
- release publish + SIF build/upload workflow: `.github/workflows/release-sif.yml`
  - publishes image tags and an amd64 SIF with checksum and qualification metadata
  - stores the qualified SIF durably as a digest-addressed GHCR OCI artifact
  - uploads the SIF to the Release if it is smaller than 2 GiB; otherwise the
    Release contains a download notice and the exact `.oci.txt` locator

For retention and retrieval details, see the canonical
[release storage policy](../container/README.md#ci-publishing-and-reproducible-tags).
The one-day workflow artifact is only a release handoff. Retrieve an existing
qualified SIF by its recorded OCI manifest digest; rebuilding from an image is
an alternative recovery path, not retrieval of the original SIF.

For reproducible runs, use an existing immutable tag. The values below are
placeholders: replace them with a published tag or release before executing:

```bash
IMAGE_SOURCE=public IMAGE=ghcr.io/kfuku52/genegalleon TAG=20260304-abcd123-8f3a2c41d905 \
bash ./gg_container_build_entrypoint.sh
```

You can also use release tags:

```bash
IMAGE_SOURCE=public IMAGE=ghcr.io/kfuku52/genegalleon TAG=v1.2.3 \
bash ./gg_container_build_entrypoint.sh
```

### Build Docker image (multi-arch)

```bash
IMAGE=ghcr.io/<your-org>/genegalleon TAG=dev MODE=push ./container/buildx.sh
```

By default, upstream source installs follow the moving branches in
`container/source_branches.env` (`amalgkit`, `cdskit`, `csubst`, `nwkit`,
`BUSCO`, `paml`, `iqtree3`, `LOCUSKIT`, `kftools`, `rkftools`). The wrapper resolves
each branch once, concurrently, at build start so all architectures use one internally
consistent snapshot, without writing those commits back as repository
defaults. Downloaded `BioPP/testnh` and `CAFE5` tarballs are still verified by
SHA-256. The LOCUSKIT wheel provides the FractBias Python modules and the
`locuskit fractbias` command.

Docker builds each moving source in an independent stage and transfers only
its wheel, R package, or binary into the shared runtime. The separate IQ-TREE
worker also carries corresponding source/build materials and license notices. `runtime` is the
published target; `development` adds APT build dependencies without changing
the scientific package set. Native Apptainer uses the same artifact scripts,
then removes APT build dependencies for the runtime target. See
[container development](container-development.md) for the build graph, size
tradeoffs, and rebuild measurements. `BUILD_TARGET` does not modify images
pulled with `IMAGE_SOURCE=public`.

To test a different revision, set the matching `*_REPO_SHA` to a full commit
SHA. When overriding a repository URL to a fork, also supply a commit SHA that
exists in that fork.

Single-platform local load example:

```bash
IMAGE=local/genegalleon TAG=dev PLATFORMS=linux/arm64 MODE=load ./container/buildx.sh
```

Buildx's internal builder cache is used automatically. The additional local
cache export is opt-in (`USE_LOCAL_CACHE=1`) because this image's full cache is
large and exporting it on every invocation can dominate a warm build.
Unchanged `MODE=load` invocations are skipped using a shared build-input
fingerprint; scheduled and release builds calculate the same value and embed it
in `io.genegalleon.build-input`. Set `SKIP_UNCHANGED_LOAD=0` when BuildKit must
be forced to run. The fingerprint includes `SECURITY_REFRESH_EPOCH`, which
defaults to the current UTC date (`YYYY-MM-DD`). The final image layer updates
Ubuntu packages, verifies that no further distribution upgrade is available,
and records the value in `io.genegalleon.security-refresh-epoch` and
`/opt/pg/logs/security_refresh_epoch.txt`. OCI labels also carry the repository
version and MIT license.

Images additionally carry `io.genegalleon.runtime-input`. This second
fingerprint contains the build target, security epoch, exact moving-source
revisions, and container context, while intentionally excluding the
GeneGalleon Git revision and version metadata. CI uses it to reuse a validated
SIF when only mounted workflow code changed. It never reuses a SIF after an
`nwkit`, `csubst`, other upstream, Dockerfile, environment, validation-script,
or bundled `treevis` change.
The target is also recorded as `io.genegalleon.build-target`; freshness checks
read it from the image rather than assuming every local image is a development
build. Both targets can run the same workflow validation suite.
Platform and Singularity version are separate parts of the SIF cache key;
the runtime-content hash itself is platform independent. Both amd64 and arm64
published Docker images run the shared runtime validation manifest. Local
macOS Docker validation does not substitute for the amd64 SIF check on CI.

### Convert registry or Docker-daemon image to SIF

```bash
# From a registry image
IMAGE=ghcr.io/<your-org>/genegalleon TAG=dev ./container/apptainer_from_docker.sh

# From an image already loaded in the Docker daemon
SOURCE=docker-daemon IMAGE=local/genegalleon TAG=dev ./container/apptainer_from_docker.sh
```

Wrappers expect the SIF at repo root by default:

- `workflow/../genegalleon.sif`

On SHIROKANE, Apptainer is supplied as a compute-node module. Transfer a
completed amd64 SIF to the repository root:

```bash
rsync --partial --progress genegalleon.sif \
  shirokane-kf52:genegalleon/genegalleon.sif.incoming
```

Verify the checksum before renaming the transferred file to
`genegalleon.sif`. See the [SHIROKANE AGE Guide](shirokane-age.md) for the
complete commands.

On supported HPC environments, the normal workflow entrypoints apply automatic
site runtime setup, including module loading or versioned container-runtime
discovery. See [Site Runtime Profiles](site-runtime-profiles.md); separate
site-specific workflow wrappers are not required.

### Run wrappers against a Docker image directly

This opt-in mode keeps the existing `gg_*_entrypoint.sh` interface but swaps the
container launcher for a Docker-backed shim. It is intended for local/dev hosts
that have Docker but no usable Apptainer/Singularity installation.

Published image example:

```bash
docker pull ghcr.io/kfuku52/genegalleon:latest
bash workflow/gg_gene_evolution_entrypoint.sh
```

When the default repo-root `genegalleon.sif` is missing, wrappers auto-fallback
to `ghcr.io/kfuku52/genegalleon:latest` if that image has already been pulled.
Explicit `GG_CONTAINER_RUNTIME=docker` / `GG_CONTAINER_DOCKER_IMAGE=...` still
override auto-detection.

Local image example:

```bash
IMAGE_SOURCE=local BUILD_SIF=0 IMAGE=local/genegalleon TAG=dev MODE=load \
bash ./gg_container_build_entrypoint.sh

GG_CONTAINER_RUNTIME=docker \
GG_CONTAINER_DOCKER_IMAGE=local/genegalleon:dev \
bash workflow/gg_gene_evolution_entrypoint.sh
```

Runtime notes:

- missing repo-root `genegalleon.sif` triggers Docker auto-fallback when a
  pulled Docker image is available; current fallback priority is
  `ghcr.io/kfuku52/genegalleon:latest`, then `local/genegalleon:dev`
- `GG_CONTAINER_RUNTIME=docker` forces Docker-backed wrapper mode
- `GG_CONTAINER_DOCKER_IMAGE=<image:tag>` selects the image passed to `docker run`
- `gg_container_image_path` remains the SIF path knob; do not point it at a Docker image reference.
- The wrapper still binds the workspace to `/workspace` and the workflow tree to `/script`.

Runtime profile highlights in the current container scaffold:

- single conda runtime env: `base` (`biotools`/`r` split envs are obsolete),
- the official IQ-TREE 3 CLI and NWKIT library worker are built from the moving
  source branch (not a conda `3.*` pin),
- `pigz` is included for fast compression/decompression,
- NWKIT handles D/L rooting and reconciliation; no NOTUNG JAR is installed,
- Git-sourced programs, including `BUSCO`, `paml`, `iqtree3`, `kftools`, and
  `rkftools`, follow their configured moving branches; the
  effective per-build revisions are recorded in
  `/opt/pg/logs/source_revisions.tsv`,
- GitHub/GitLab source fetches prefer tarball/archive downloads and fall back to `git` retry logic when archive fetches fail,
- downloaded `BioPP/testnh` and `CAFE5` archives are SHA-256 verified before extraction.
