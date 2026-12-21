#!/usr/bin/env bash
set -euo pipefail

# Contract capability for producers; older sealed releases remain unchanged.
GG_LAUNCH_STORAGE_CAPABILITY=readonly-hardlinks-v1
GG_NODE_RUNTIME_CACHE_CAPABILITY=verified-local-v1

gg_search_workflow_dir_from_base() {
  local base_dir=${1:-}
  local search_dir=""
  local parent_dir=""

  [[ -n "${base_dir}" ]] || return 1
  search_dir="$(cd "$(dirname "${base_dir}")" 2>/dev/null && pwd -P || true)"
  if [[ -d "${base_dir}" ]]; then
    search_dir="$(cd "${base_dir}" 2>/dev/null && pwd -P || true)"
  fi

  while [[ -n "${search_dir}" ]]; do
    if [[ -f "${search_dir}/support/gg_util.sh" ]]; then
      (cd "${search_dir}" && pwd -P)
      return 0
    fi
    if [[ -f "${search_dir}/workflow/support/gg_util.sh" ]]; then
      (cd "${search_dir}/workflow" && pwd -P)
      return 0
    fi
    parent_dir="$(dirname "${search_dir}")"
    if [[ "${parent_dir}" == "${search_dir}" ]]; then
      break
    fi
    search_dir="${parent_dir}"
  done

  return 1
}

gg_validate_explicit_runtime_release() {
  local release_root=${1:-}
  local expected_workflow=${2:-}
  local bootstrap_path=${3:-${BASH_SOURCE[0]:-}}
  local snapshot_sha256=${KFAUTO_RUNTIME_RELEASE_SNAPSHOT_SHA256:-}

  [[ -n "${release_root}" && -n "${expected_workflow}" ]] || {
    echo "Explicit runtime release requires a release root and workflow identity." >&2
    return 1
  }
  [[ "${snapshot_sha256}" =~ ^[0-9a-f]{64}$ ]] || {
    echo "Explicit runtime release snapshot marker is missing or invalid." >&2
    return 1
  }

  # This check runs before the container or the rest of gg_util is available.
  local interpreter=${GG_BOOTSTRAP_PYTHON:-python}
  if [[ -z "${GG_BOOTSTRAP_PYTHON:-}" ]] && ! command -v python >/dev/null 2>&1; then
    interpreter=python3
  fi
  "${interpreter}" - "${release_root}" "${expected_workflow}" "${bootstrap_path}" "${snapshot_sha256}" <<'PY'
import fcntl
import hashlib
import json
import os
import pathlib
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby

requested_release_root = pathlib.Path(sys.argv[1])
expected_workflow = sys.argv[2]
bootstrap_path = pathlib.Path(sys.argv[3])
expected_snapshot = sys.argv[4]


def fail(message):
    raise SystemExit(message)


def canonical_sha256(payload):
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


if requested_release_root.is_symlink() or not requested_release_root.is_dir():
    fail(
        "Explicit runtime release root is unavailable or symlinked: {}".format(
            requested_release_root
        )
    )
release_root = requested_release_root.resolve(strict=True)
workflow_dir = release_root / "workflow"
expected_bootstrap = workflow_dir / "support/gg_entrypoint_bootstrap.sh"
manifest_path = release_root / ".kfauto-release.json"
for required in (expected_bootstrap, manifest_path):
    if required.is_symlink() or not required.is_file():
        fail("Explicit runtime release contract file is unavailable or symlinked: {}".format(required))
if bootstrap_path.resolve(strict=True) != expected_bootstrap.resolve(strict=True):
    fail("Explicit runtime release bootstrap was shadowed: {}".format(bootstrap_path))

manifest_info = manifest_path.lstat()
try:
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes.decode("utf-8"))
except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
    fail("Explicit runtime release manifest is invalid: {}".format(exc))
if manifest.get("kind") != "immutable-genegalleon-runtime-release-v1":
    fail("Explicit runtime release manifest kind is invalid.")
if manifest.get("workflow") != expected_workflow:
    fail(
        "Explicit runtime release workflow changed: expected={} observed={}".format(
            expected_workflow, manifest.get("workflow")
        )
    )
manifest_release_root_text = manifest.get("release_root")
if not isinstance(manifest_release_root_text, str) or not manifest_release_root_text:
    fail("Explicit runtime release manifest root is invalid.")
manifest_release_root = pathlib.Path(manifest_release_root_text)
if not manifest_release_root.is_absolute():
    fail("Explicit runtime release manifest root is not absolute.")
try:
    manifest_physical_release_root = manifest_release_root.resolve(strict=True)
except OSError as exc:
    fail("Explicit runtime release manifest root is unavailable: {}".format(exc))
if manifest_physical_release_root != release_root:
    fail("Explicit runtime release manifest root changed.")
target_ref = str(manifest.get("target_ref", ""))
if len(target_ref) != 40 or any(char not in "0123456789abcdef" for char in target_ref):
    fail("Explicit runtime release target ref is invalid.")
contract_sha256 = str(manifest.get("contract_sha256", ""))
if len(contract_sha256) != 64 or any(char not in "0123456789abcdef" for char in contract_sha256):
    fail("Explicit runtime release contract hash is invalid.")
contract = {key: value for key, value in manifest.items() if key != "contract_sha256"}
if canonical_sha256(contract) != contract_sha256:
    fail("Explicit runtime release manifest contract hash changed.")

launch_storage = manifest.get("launch_storage", "")
if launch_storage not in {"", "readonly-hardlinks-v1"}:
    fail("Explicit runtime release storage policy is invalid.")
readonly_launch = launch_storage == "readonly-hardlinks-v1"

installed = manifest.get("installed_files")
if not isinstance(installed, list):
    fail("Explicit runtime release file inventory is unavailable.")
inventory = {}
for item in installed:
    if not isinstance(item, dict) or set(item) != {"path", "mode", "sha256"}:
        fail("Explicit runtime release file inventory is invalid.")
    relative = item["path"]
    mode = item["mode"]
    digest = item["sha256"]
    if not isinstance(relative, str) or not relative or "\x00" in relative:
        fail("Explicit runtime release file inventory contains an invalid path.")
    relative_path = pathlib.PurePosixPath(relative)
    if (
        relative_path.is_absolute()
        or relative_path.as_posix() != relative
        or any(part in {"", ".", ".."} for part in relative_path.parts)
    ):
        fail("Explicit runtime release file inventory contains an unsafe path: {}".format(relative))
    if not isinstance(mode, int) or isinstance(mode, bool) or not 0 <= mode <= 0o7777:
        fail("Explicit runtime release file inventory contains an invalid mode: {}".format(relative))
    if (
        not isinstance(digest, str)
        or len(digest) != 64
        or any(char not in "0123456789abcdef" for char in digest)
        or relative in inventory
    ):
        fail("Explicit runtime release file inventory contains an invalid entry.")
    if readonly_launch and mode not in {0o400, 0o444, 0o555}:
        fail("Explicit readonly launch file has a writable or unsupported mode: {}".format(relative))
    inventory[relative] = {
        "mode": mode,
        "sha256": digest,
        "parts": relative_path.parts,
    }

snapshot_paths = {
    "VERSION",
    "workflow/{}_entrypoint.sh".format(expected_workflow),
    "workflow/core/{}_core.sh".format(expected_workflow),
    "workflow/support/artifact_provenance.py",
    "workflow/support/gg_entrypoint_bootstrap.sh",
    "workflow/support/gg_util.sh",
}
required_paths = snapshot_paths.union(
    {
        "workflow/gg_common_params.sh",
        "workflow/gg_path_defaults.sh",
        "workflow/support/gg_core_bootstrap.sh",
        "workflow/support/gg_entrypoint_config_vars.sh",
        "workflow/support/resource_metrics.py",
        "workflow/support/gg_shared_lock.sh",
        "workflow/support/gg_site_runtime.sh",
        "workflow/support/gg_tmp_storage.sh",
    }
)
required_paths.update(
    "workflow/support/gg_util/{:02d}_{}.sh".format(number, name)
    for number, name in enumerate(
        (
            "runtime_config",
            "container_scheduler",
            "species_helpers",
            "busco_runtime",
            "workspace_io",
            "workspace_validation",
            "execution_runtime",
            "execution_reporting",
            "sequence_databases",
            "reference_databases",
            "fasta",
        ),
        start=1,
    )
)
if not required_paths.issubset(inventory):
    fail("Explicit runtime release support closure is incomplete.")

def fingerprint(info):
    return (info.st_dev, info.st_ino, info.st_mode, info.st_uid, info.st_gid,
            info.st_nlink, info.st_size, info.st_mtime_ns, info.st_ctime_ns)


def identity_changes(before, after):
    names = ("device", "inode", "mode", "uid", "gid", "links", "size", "mtime_ns", "ctime_ns")
    return ", ".join("{}={}->{}".format(name, left, right)
                     for name, left, right in zip(names, before, after) if left != right)


def content_identity(identity):
    # New readonly packages permit concurrent links. Mode/owner/inode/bytes and
    # mtime remain protected; legacy files retain their complete fingerprint.
    if readonly_launch and stat.S_ISREG(identity[2]) and not identity[2] & 0o222:
        return identity[:5] + identity[6:8]
    return identity


def directory_identity(info):
    return info.st_dev, info.st_ino, info.st_mode


class MetadataObservationChanged(Exception):
    pass


def file_identity_failure(before, after, message):
    # Shared-storage stat caches can disagree on mtime alone. Retry a complete
    # observation only for readonly files when every other field, including
    # ctime, is identical. Actual writes, replacements and mode changes still
    # fail immediately; a successful pass retains every original fence/hash.
    if (readonly_launch and stat.S_ISREG(before[2]) and not before[2] & 0o222
            and before[:7] + before[8:] == after[:7] + after[8:]
            and before[7] != after[7]):
        raise MetadataObservationChanged(message)
    fail(message)


# Open each shared directory once while traversing sorted inventory paths.
# Descriptor-relative O_NOFOLLOW opens retain the exact directory even during
# a rename; final path fences reject replacement before startup can continue.
# Keep only the current ancestry open, independently of inventory width.
def verify_inventory(root=release_root):
    inventory_manifest = root / manifest_path.name
    inventory_manifest_info = inventory_manifest.lstat()
    if (not stat.S_ISREG(inventory_manifest_info.st_mode)
            or inventory_manifest.read_bytes() != manifest_bytes
            or root == release_root and fingerprint(inventory_manifest_info) != fingerprint(manifest_info)):
        fail("Explicit runtime release manifest changed before verification.")
    verified_sha256 = {}
    directories = {}
    file_fences = {}
    stack = []
    pool = None
    sampled_files = 0
    sample_seconds = 0.0
    cpu_limits = [4]
    for variable in ("GG_TASK_CPUS", "SLURM_CPUS_PER_TASK", "NSLOTS", "PBS_NP"):
        value = os.environ.get(variable, "")
        if value.isdecimal() and int(value) > 0:
            cpu_limits.append(int(value))
    workers = min(cpu_limits)
    directory_flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW


    def verify_file(relative, parent_fd):
        item = inventory[relative]
        leaf = item["parts"][-1]
        leaf_info = os.stat(leaf, dir_fd=parent_fd, follow_symlinks=False)
        if not stat.S_ISREG(leaf_info.st_mode):
            fail("Explicit runtime release file is unavailable or symlinked: {}".format(relative))
        descriptor = os.open(leaf, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=parent_fd)
        with os.fdopen(descriptor, "rb") as stream:
            before = os.fstat(stream.fileno())
            if not stat.S_ISREG(before.st_mode):
                fail("Explicit runtime release opened file is not regular: {}".format(relative))
            if readonly_launch and before.st_uid != os.getuid():
                fail("Explicit runtime release file owner changed: {}".format(relative))
            if content_identity(fingerprint(before)) != content_identity(fingerprint(leaf_info)):
                file_identity_failure(fingerprint(leaf_info), fingerprint(before), "Explicit runtime release file identity changed between stat and open: {} ({}).".format(
                    relative, identity_changes(fingerprint(leaf_info), fingerprint(before))))
            hasher = hashlib.sha256()
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                hasher.update(chunk)
            after = os.fstat(stream.fileno())
            if content_identity(fingerprint(after)) != content_identity(fingerprint(before)):
                file_identity_failure(fingerprint(before), fingerprint(after), "Explicit runtime release file changed: {} (during read: {}).".format(
                    relative, identity_changes(fingerprint(before), fingerprint(after))))
            if fingerprint(after) != fingerprint(before):
                # A link may have appeared during the read. Hash the current body
                # again rather than treating metadata churn as a content proof.
                stream.seek(0)
                hasher = hashlib.sha256()
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    hasher.update(chunk)
                after = os.fstat(stream.fileno())
                if content_identity(fingerprint(after)) != content_identity(fingerprint(before)):
                    file_identity_failure(fingerprint(before), fingerprint(after), "Explicit runtime release file changed: {} (during re-read: {}).".format(
                        relative, identity_changes(fingerprint(before), fingerprint(after))))
        observed = hasher.hexdigest()
        if observed != item["sha256"] or stat.S_IMODE(before.st_mode) != item["mode"]:
            fail("Explicit runtime release file changed: {} (sha256={}; expected={}; mode={:o}; expected={:o}).".format(
                relative, observed, item["sha256"], stat.S_IMODE(before.st_mode), item["mode"]))
        return relative, observed, fingerprint(after)


    def remember(result):
        relative, observed, identity = result
        verified_sha256[relative] = observed
        file_fences[inventory[relative]["parts"]] = identity


    try:
        root_fd = os.open(root, directory_flags)
        stack.append(((), root_fd))
        directories[()] = directory_identity(os.fstat(root_fd))
        for parents, members in groupby(sorted(inventory), lambda name: inventory[name]["parts"][:-1]):
            while stack[-1][0] != parents[:len(stack[-1][0])]:
                os.close(stack.pop()[1])
            for part in parents[len(stack[-1][0]):]:
                prefix = stack[-1][0] + (part,)
                descriptor = os.open(part, directory_flags, dir_fd=stack[-1][1])
                stack.append((prefix, descriptor))
                identity = directory_identity(os.fstat(descriptor))
                if prefix in directories and directories[prefix] != identity:
                    fail("Explicit runtime release directory changed: {}".format("/".join(prefix)))
                directories[prefix] = identity
            parent_fd = stack[-1][1]
            members = iter(members)
            while pool is None and workers > 1:
                relative = next(members, None)
                if relative is None:
                    break
                started = time.monotonic()
                remember(verify_file(relative, parent_fd))
                sample_seconds += time.monotonic() - started
                sampled_files += 1
                # Recheck every eight files so warm initial metadata cannot hide
                # later shared-storage latency. Local reads remain serial.
                if sampled_files == 8:
                    if sample_seconds >= 0.08:
                        pool = ThreadPoolExecutor(max_workers=workers)
                    else:
                        sampled_files = 0
                        sample_seconds = 0.0
            results = (pool.map(lambda name: verify_file(name, parent_fd), members) if pool
                       else map(lambda name: verify_file(name, parent_fd), members))
            for result in results:
                remember(result)
        for parts, identity in directories.items():
            if directory_identity(root.joinpath(*parts).lstat()) != identity:
                fail("Explicit runtime release directory changed: {}".format("/".join(parts)))
        for parts, identity in file_fences.items():
            current = fingerprint(root.joinpath(*parts).lstat())
            if current != identity:
                if content_identity(current) != content_identity(identity):
                    file_identity_failure(identity, current, "Explicit runtime release file changed: {} (final path fence: {}).".format(
                        "/".join(parts), identity_changes(identity, current)))
                # Revalidate the whole body after late link/ctime changes, through
                # pinned no-follow directory descriptors. No legacy fence is waived.
                descriptor = os.dup(root_fd)
                try:
                    for part in parts[:-1]:
                        child = os.open(part, directory_flags, dir_fd=descriptor)
                        os.close(descriptor)
                        descriptor = child
                    _, _, checked = verify_file("/".join(parts), descriptor)
                    if content_identity(checked) != content_identity(identity):
                        file_identity_failure(identity, checked, "Explicit runtime release file changed: {} (late revalidation: {}).".format(
                            "/".join(parts), identity_changes(identity, checked)))
                finally:
                    os.close(descriptor)
        if fingerprint(inventory_manifest.lstat()) != fingerprint(inventory_manifest_info):
            fail("Explicit runtime release manifest changed during verification.")
    except OSError as exc:
        fail("Explicit runtime release file is unsafe or unreadable: {}".format(exc))
    finally:
        if pool is not None:
            pool.shutdown(wait=True)
        for _, descriptor in reversed(stack):
            os.close(descriptor)
    return verified_sha256


def verify_snapshot(verified_sha256):
    file_sha256 = {relative: verified_sha256[relative] for relative in sorted(snapshot_paths)}

    snapshot = {
        "schema_version": 1,
        "kind": "gridengine-runtime-release-snapshot-v1",
        "project_root": manifest.get("project_root"),
        "workflow": expected_workflow,
        "release_root": manifest_release_root_text,
        "target_ref": target_ref,
        "release_contract_sha256": contract_sha256,
        "file_sha256": file_sha256,
    }
    observed_snapshot = canonical_sha256(snapshot)
    if observed_snapshot != expected_snapshot:
        fail(
            "Explicit runtime release snapshot hash changed: expected={} observed={}".format(
                expected_snapshot, observed_snapshot
            )
        )


def verify_shared_inventory():
    for observation in range(3):
        try:
            verified_sha256 = verify_inventory()
            break
        except MetadataObservationChanged as exc:
            if observation == 2:
                fail(str(exc))
            print("Explicit runtime metadata observation was inconsistent; restarting complete verification ({}/3).".format(observation + 2), file=sys.stderr)
    return verified_sha256


def copy_runtime(destination):
    """Copy exact expected bytes from descriptor-relative, non-writable sources."""
    directory_flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW
    root_fd = os.open(release_root, directory_flags)
    try:
        for parents, members in groupby(sorted(inventory), lambda name: inventory[name]["parts"][:-1]):
            parent_fd = os.dup(root_fd)
            try:
                for part in parents:
                    child = os.open(part, directory_flags, dir_fd=parent_fd)
                    os.close(parent_fd)
                    parent_fd = child
                (destination.joinpath(*parents)).mkdir(mode=0o700, parents=True, exist_ok=True)
                for relative in members:
                    expected = inventory[relative]
                    leaf = expected["parts"][-1]
                    fd = os.open(leaf, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=parent_fd)
                    with os.fdopen(fd, "rb") as source:
                        info = os.fstat(source.fileno())
                        if (not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid()
                                or stat.S_IMODE(info.st_mode) != expected["mode"]):
                            fail("Explicit runtime cache source is unsafe: " + relative)
                        with (destination / relative).open("xb") as target:
                            shutil.copyfileobj(source, target, length=1024 * 1024)
                            os.fchmod(target.fileno(), expected["mode"])
            finally:
                os.close(parent_fd)
        (destination / manifest_path.name).write_bytes(manifest_bytes)
        (destination / manifest_path.name).chmod(0o400)
    finally:
        os.close(root_fd)


def verified_node_runtime():
    if not readonly_launch:
        fail("Explicit node runtime cache requires readonly launch storage.")
    local = pathlib.Path("/tmp").resolve(strict=True)
    filesystem = subprocess.check_output(["stat", "-f", "-c", "%T", "--", str(local)], text=True).strip()
    if filesystem not in {"tmpfs", "ext2/ext3", "xfs", "btrfs", "zfs", "overlayfs"}:
        fail("Explicit node runtime cache requires a node-local filesystem: " + filesystem)
    cache = local / (".genegalleon-runtime-cache-" + str(os.getuid()))
    cache.mkdir(mode=0o700, exist_ok=True)
    info = cache.lstat()
    if (not stat.S_ISDIR(info.st_mode) or info.st_uid != os.getuid()
            or stat.S_IMODE(info.st_mode) != 0o700):
        fail("Explicit node runtime cache is not an owner-private directory.")
    key = expected_snapshot + "-" + hashlib.sha256(manifest_bytes).hexdigest()
    destination = cache / key
    lock = os.open(cache / (key + ".lock"), os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
    with os.fdopen(lock, "rb") as guard:
        info = os.fstat(guard.fileno())
        if (not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid() or info.st_nlink != 1
                or stat.S_IMODE(info.st_mode) != 0o600):
            fail("Explicit node runtime cache lock is unsafe.")
        fcntl.flock(guard.fileno(), fcntl.LOCK_SH)
        if not os.path.lexists(destination):
            fcntl.flock(guard.fileno(), fcntl.LOCK_EX)
        if not os.path.lexists(destination):
            with tempfile.TemporaryDirectory(prefix=key + ".", dir=cache) as temporary:
                pending = pathlib.Path(temporary) / "runtime"
                pending.mkdir(mode=0o700)
                copy_runtime(pending)
                verify_snapshot(verify_inventory(pending))
                pending.rename(destination)
        else:
            details = destination.lstat()
            if (not stat.S_ISDIR(details.st_mode) or details.st_uid != os.getuid()
                    or stat.S_IMODE(details.st_mode) != 0o700):
                fail("Explicit node runtime cache contains an unsafe snapshot.")
            fcntl.flock(guard.fileno(), fcntl.LOCK_SH)
            verify_snapshot(verify_inventory(destination))
    return destination / "workflow"


if os.environ.get("KFAUTO_RUNTIME_NODE_CACHE") == "verified-local-v1":
    print(verified_node_runtime())
else:
    verify_snapshot(verify_shared_inventory())
    print(workflow_dir)
PY
}

gg_find_workflow_dir() {
  local entrypoint_path=${1:-}
  local bootstrap_path=${2:-${BASH_SOURCE[0]:-}}
  local expected_workflow=${3:-}
  local base_dir=""

  if [[ -n "${KFAUTO_RUNTIME_RELEASE_ROOT:-}" ]]; then
    gg_validate_explicit_runtime_release \
      "${KFAUTO_RUNTIME_RELEASE_ROOT}" \
      "${expected_workflow}" \
      "${BASH_SOURCE[0]:-}"
    return $?
  fi

  for base_dir in "${entrypoint_path}" "${bootstrap_path}"; do
    if gg_search_workflow_dir_from_base "${base_dir}"; then
      return 0
    fi
  done

  for base_dir in "${SLURM_SUBMIT_DIR:-}" "${PBS_O_WORKDIR:-}" "${PWD:-}"; do
    [[ -n "${base_dir}" ]] || continue
    if gg_search_workflow_dir_from_base "${base_dir}"; then
      return 0
    fi
  done

  return 1
}

gg_set_workflow_dir() {
  local entrypoint_path=${1:-${BASH_SOURCE[1]:-}}
  local bootstrap_path=${2:-${BASH_SOURCE[0]:-}}
  local expected_workflow=${3:-}
  local resolved_workflow_dir=""

  resolved_workflow_dir="$(gg_find_workflow_dir "${entrypoint_path}" "${bootstrap_path}" "${expected_workflow}")" || {
    echo "Failed to resolve workflow directory from entrypoint_path=${entrypoint_path:-unset}" >&2
    return 1
  }

  gg_workflow_dir="${resolved_workflow_dir}"
}

gg_source_common_params_if_available() {
  local resolved_workflow_dir=${1:-${gg_workflow_dir:-}}

  if [[ -n "${resolved_workflow_dir}" && -s "${resolved_workflow_dir}/gg_common_params.sh" ]]; then
    # shellcheck disable=SC1090
    source "${resolved_workflow_dir}/gg_common_params.sh"
  fi
}

gg_configure_python_pycacheprefix() {
  [[ -z "${PYTHONPYCACHEPREFIX:-}" ]] || return 0
  local storage_support
  storage_support=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P) || return 1
  # shellcheck disable=SC1090
  source "${storage_support}/gg_tmp_storage.sh"
  gg_set_python_pycacheprefix
}

gg_entrypoint_initialize() {
  local entrypoint_path=${1:-${BASH_SOURCE[1]:-}}
  local load_common_params=${2:-0}
  local expected_workflow=${3:-}

  if ! gg_set_workflow_dir "${entrypoint_path}" "${BASH_SOURCE[0]:-}" "${expected_workflow}"; then
    return 1
  fi
  # shellcheck disable=SC1090
  source "${gg_workflow_dir}/gg_path_defaults.sh"
  if [[ "${load_common_params}" -eq 1 ]]; then
    gg_source_common_params_if_available "${gg_workflow_dir}"
  fi
  gg_configure_python_pycacheprefix
}
