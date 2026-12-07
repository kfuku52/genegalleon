#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"
runtime="${GG_TEST_RUNTIME:-auto}"
sif_path="${GENEGALLEON_SIF:-${gg_container_image_path:-${repo_root}/genegalleon.sif}}"
docker_image="${GG_CONTAINER_DOCKER_IMAGE:-local/genegalleon:dev}"

usage() {
  cat <<'EOF'
Usage:
  bash workflow/tests/run_in_runtime.sh <command> [args...]

Selects an authoritative GeneGalleon validation runtime:
  GG_TEST_RUNTIME=auto    Prefer an available SIF runtime, otherwise Docker.
  GG_TEST_RUNTIME=sif     Require Apptainer/Singularity and a GeneGalleon SIF.
  GG_TEST_RUNTIME=docker  Require Docker and GG_CONTAINER_DOCKER_IMAGE.

Runtime freshness:
  GG_RUNTIME_FRESHNESS=daily  Check current container inputs and resolve moving
                              upstream branches at most once per UTC day (default).
  GG_RUNTIME_FRESHNESS=always Resolve upstream branches for every invocation.
  GG_RUNTIME_FRESHNESS=off    Explicitly allow a known older runtime offline.
  GG_RUNTIME_FRESHNESS_SCOPE=owned|all
                              Check owned sources only (default) or all sources.

Docker defaults to local/genegalleon:dev. SIF defaults to ./genegalleon.sif.
EOF
}

if [[ $# -eq 0 ]]; then
  usage >&2
  exit 2
fi

case "${runtime}" in
  auto|sif|docker)
    ;;
  *)
    echo "GG_TEST_RUNTIME must be one of: auto, sif, docker" >&2
    exit 2
    ;;
esac

container_engine=""
if [[ "${runtime}" != "docker" ]]; then
  # Use the same site/package discovery before selection and freshness checks
  # as the SIF dispatcher, including versioned HPC package installations.
  # shellcheck source=../support/gg_site_runtime.sh
  source "${repo_root}/workflow/support/gg_site_runtime.sh"
  gg_prepend_container_runtime_path \
    "${GG_CONTAINER_RUNTIME_PACKAGE_ROOT:-/opt/pkg}" \
    "${GG_CONTAINER_RUNTIME_LEGACY_DIR:-/bio/package/singularity/singularity_3.0/bin}"
  if command -v apptainer >/dev/null 2>&1; then
    container_engine="$(command -v apptainer)"
  elif command -v singularity >/dev/null 2>&1; then
    container_engine="$(command -v singularity)"
  fi
fi

has_sif_runtime() {
  [[ -f "${sif_path}" && -n "${container_engine}" ]]
}

has_docker_runtime() {
  command -v docker >/dev/null 2>&1 && docker info >/dev/null 2>&1
}

if [[ "${runtime}" == "auto" ]]; then
  if has_sif_runtime; then
    runtime="sif"
  elif has_docker_runtime; then
    runtime="docker"
  else
    cat >&2 <<EOF
No GeneGalleon validation runtime is available.

Provide ${sif_path} with Apptainer/Singularity, or start Docker and build:
  BUILD_SIF=0 IMAGE_SOURCE=local IMAGE=local/genegalleon TAG=dev bash ./gg_container_build_entrypoint.sh
EOF
    exit 1
  fi
fi

if [[ "${runtime}" == "sif" ]]; then
  if ! has_sif_runtime; then
    echo "The requested GeneGalleon SIF or Apptainer/Singularity runtime is unavailable: ${sif_path}" >&2
    exit 1
  fi
  bash "${repo_root}/container/scripts/check_runtime_freshness.sh" \
    --sif "${sif_path}" \
    --engine "${container_engine}"
  exec bash "${script_dir}/run_in_sif.sh" "$@"
fi

if ! has_docker_runtime; then
  echo "Docker is unavailable; cannot use GG_TEST_RUNTIME=docker." >&2
  exit 1
fi
# Resolve once so freshness inspection and execution use the same image even
# when another build changes the requested tag in between.
if ! docker_image_id="$(docker image inspect --format '{{.Id}}' "${docker_image}" 2>/dev/null)"; then
  cat >&2 <<EOF
GeneGalleon Docker image was not found: ${docker_image}

Build the current repository with:
  BUILD_SIF=0 IMAGE_SOURCE=local IMAGE=local/genegalleon TAG=dev bash ./gg_container_build_entrypoint.sh
EOF
  exit 1
fi
if [[ ! "${docker_image_id}" =~ ^sha256:[0-9a-f]{64}$ ]]; then
  echo "Docker returned an invalid image identity for ${docker_image}: ${docker_image_id}" >&2
  exit 1
fi
docker_image="${docker_image_id}"

bash "${repo_root}/container/scripts/check_runtime_freshness.sh" --docker "${docker_image}"

bind_args=(--volume "${repo_root}:${repo_root}")
if [[ -n "${GENEGALLEON_DOCKER_EXTRA_BINDS:-}" ]]; then
  while IFS= read -r bind_path; do
    [[ -z "${bind_path}" ]] && continue
    if [[ "${bind_path}" != /* || "${bind_path}" == *:* || ! -e "${bind_path}" ]]; then
      echo "Invalid GENEGALLEON_DOCKER_EXTRA_BINDS path: ${bind_path}" >&2
      exit 1
    fi
    bind_args+=(--volume "${bind_path}:${bind_path}:ro")
  done <<< "${GENEGALLEON_DOCKER_EXTRA_BINDS}"
fi

exec docker run --rm -i \
  --user "$(id -u):$(id -g)" \
  --env PYTHONDONTWRITEBYTECODE=1 \
  --env MPLCONFIGDIR=/tmp/matplotlib \
  "${bind_args[@]}" \
  --workdir "${repo_root}" \
  "${docker_image}" \
  "$@"
