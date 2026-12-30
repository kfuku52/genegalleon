#!/usr/bin/env bash
# Build a private overlay, or check it against the same base and current sources.
set -euo pipefail

usage() {
  echo "Usage: BASE_IMAGE=local/genegalleon:dev $0 [--check]" >&2
  echo "Optional: IMAGE, GG_BUILD_JOBS, MINTX_REPO_SHA, AIOI_REPO_SHA" >&2
}

die() {
  echo "Optional engines: $*" >&2
  exit 1
}

# Compare Docker's implicit tag, registry and official-image namespace before
# inspecting the destination. Keep the user's original references for Docker.
canonical_tag() {
  local ref="${1%%@*}"
  [[ "${ref##*/}" == *:* ]] || ref+=:latest
  if [[ "${ref}" == */* ]]; then
    case "${ref%%/*}" in
      docker.io|index.docker.io) ref="${ref#*/}" ;;
      localhost|*.*|*:*) printf '%s\n' "${ref}"; return ;;
    esac
  fi
  [[ "${ref}" == */* ]] || ref="library/${ref}"
  printf 'docker.io/%s\n' "${ref}"
}

if [[ $# -gt 1 || ( $# -eq 1 && "$1" != --check ) || -z "${BASE_IMAGE:-}" ]]; then
  usage
  exit 2
fi
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
# shellcheck source=source_branches.env
source "${script_dir}/source_branches.env"
dockerfile="${script_dir}/Dockerfile.optional_engines"
IMAGE=${IMAGE:-local/genegalleon:optional-engines}
GG_BUILD_JOBS=${GG_BUILD_JOBS:-2}
[[ "${GG_BUILD_JOBS}" =~ ^[1-9][0-9]*$ ]] || die "GG_BUILD_JOBS must be a positive integer"
[[ "${IMAGE}" =~ ^[a-z0-9][a-z0-9./:_-]*:[a-zA-Z0-9_][a-zA-Z0-9_.-]*$ ]] || die "IMAGE must include an explicit tag"
[[ "${BASE_IMAGE}" != -* && "$(canonical_tag "${BASE_IMAGE}")" != "$(canonical_tag "${IMAGE}")" ]] || die "Use a distinct output tag"
for sha in "${MINTX_REPO_SHA:-}" "${AIOI_REPO_SHA:-}"; do
  [[ -z "${sha}" || "${sha}" =~ ^[0-9a-fA-F]{40}$ ]] || die "Expected a full 40-hex-digit commit SHA"
done

# Other tags may also point at the base. Only replace an earlier optional build.
# An inspect error other than a missing tag must stop the build.
optional_label='{{with index .Config.Labels "io.genegalleon.optional-engines-input"}}{{.}}{{end}}'
guard_output() {
  local previous
  if previous="$(docker image inspect --format "${optional_label}" "${IMAGE}" 2>&1)"; then
    [[ "${previous}" =~ ^[0-9a-f]{64}$ ]] || die "Refusing to replace existing image ${IMAGE}"
  else
    case "${previous}" in
      *"No such image: ${IMAGE}"|*"No such object: ${IMAGE}") ;;
      *) die "Cannot inspect ${IMAGE}: ${previous}" ;;
    esac
  fi
}

base_format='{{.Id}}|{{.Os}}/{{.Architecture}}|{{index .Config.Labels "io.genegalleon.runtime-input"}}'
# A builder can resolve the same tag to another image. Compare the actual layer
# prefix and inherited settings before trusting the new image's optional labels.
inherited='{{index .Config.Labels "io.genegalleon.build-input"}}|{{index .Config.Labels "io.genegalleon.build-target"}}'
inherited+='|{{index .Config.Labels "io.genegalleon.security-refresh-epoch"}}|{{json .Config.Entrypoint}}|{{json .Config.Cmd}}'
inherited+='{{range .RootFS.Layers}}|{{.}}{{end}}'
base="$(docker image inspect --format "${base_format}|${optional_label}|${inherited}" "${BASE_IMAGE}")"
IFS='|' read -r base_id platform runtime_input overlay parent <<< "${base}"
[[ "${platform}" == linux/amd64 || "${platform}" == linux/arm64 ]] || die "Unsupported platform: ${platform}"
[[ -z "${overlay}" && "${runtime_input}" =~ ^[0-9a-f]{64}$ ]] || die "Expected an ordinary GeneGalleon base"
if [[ $# -eq 0 ]]; then
  guard_output
fi
[[ "${GG_RUNTIME_FRESHNESS:-}" != off ]] || die "Base freshness verification is required"
bash "${script_dir}/scripts/check_runtime_freshness.sh" --docker "${base_id}"

resolve_revision() {
  if [[ -n "$3" ]]; then
    printf '%s\n' "$3" | tr 'A-F' 'a-f'
  else
    bash "${script_dir}/scripts/resolve_git_branch_sha.sh" "$1" "$2"
  fi
}
mintx="$(resolve_revision https://github.com/kfuku52/mintx.git "${GG_SOURCE_MINTX_REPO_REF}" "${MINTX_REPO_SHA:-}")"
aioi="$(resolve_revision https://github.com/kfuku52/aioi.git "${GG_SOURCE_AIOI_REPO_REF}" "${AIOI_REPO_SHA:-}")"
identity="$(python3 - "${dockerfile}" "${base_id}" "${mintx}" "${aioi}" <<'PY'
import hashlib
import sys
from pathlib import Path

digest = hashlib.sha256(Path(sys.argv[1]).read_bytes())
for value in sys.argv[2:]:
    digest.update(b"\0" + value.encode())
print(digest.hexdigest())
PY
)"

check_image() {
  local metadata id
  local revisions='{{index .Config.Labels "io.genegalleon.mintx-revision"}}|{{index .Config.Labels "io.genegalleon.aioi-revision"}}'
  metadata="$(docker image inspect --format "${base_format}|${optional_label}|${revisions}|${inherited}" "$1")"
  id="${metadata%%|*}"
  [[ "${metadata#*|}" == "${platform}|${runtime_input}|${identity}|${mintx}|${aioi}|${parent}|"* ]] ||
    die "Stale or missing optional engines or mismatched base: $1"
  docker run --rm --entrypoint bash "${id}" /opt/pg/scripts/check_optional_engines.sh "${mintx}" "${aioi}"
}

echo "Optional engines: mintx=${mintx} aioi=${aioi} base=${base_id}"
if [[ $# -eq 1 ]]; then
  check_image "${IMAGE}"
  exit 0
fi

# Empty build context. Keep the previous tag intact until verification succeeds.
work="$(mktemp -d)"
trap 'rm -rf -- "${work}"' EXIT
docker build --load --platform "${platform}" --iidfile "${work}/image.id" \
  --build-arg "BASE_IMAGE=${BASE_IMAGE}" \
  --build-arg "GG_BUILD_JOBS=${GG_BUILD_JOBS}" \
  --build-arg "MINTX_REPO_SHA=${mintx}" \
  --build-arg "AIOI_REPO_SHA=${aioi}" \
  --build-arg "OPTIONAL_ENGINES_INPUT=${identity}" \
  - < "${dockerfile}"
built="$(cat "${work}/image.id")"
check_image "${built}"
[[ "$(docker image inspect --format '{{.Id}}' "${BASE_IMAGE}")" == "${base_id}" ]] || die "Base changed during build"
guard_output
docker image tag "${built}" "${IMAGE}"
echo "Built ${IMAGE}"
