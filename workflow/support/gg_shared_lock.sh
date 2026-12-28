#!/usr/bin/env bash

gg_advisory_shared_lock_acquire() {
  local lock_file=${1:-}
  if [[ -z "${lock_file}" ]]; then
    echo "Advisory shared lock path is empty." >&2
    return 1
  fi
  if [[ -n "${GG_ADVISORY_SHARED_LOCK_TOKEN:-}" ]]; then
    echo "A gene-family shared lock is already held." >&2
    return 1
  fi
  local py_exec helper_script
  py_exec=$(gg_shared_lock_python) || return 1
  helper_script=$(gg_shared_lock_helper_script) || return 1
  helper_script="$(dirname "${helper_script}")/shared_namespace_lock.py"
  if [[ -n "${2:-}" ]]; then
    GG_ADVISORY_GATE_PATH=$2
    GG_ADVISORY_GATE_TOKEN=$("${py_exec}" "${helper_script}" acquire-shared \
      "$2" --owner-pid "$$" --timeout "$(gg_lock_acquire_timeout_seconds)") || return 1
  fi
  GG_ADVISORY_SHARED_LOCK_TOKEN=$("${py_exec}" "${helper_script}" acquire-shared \
    "${lock_file}" --owner-pid "$$" --timeout "$(gg_lock_acquire_timeout_seconds)") || {
    gg_advisory_shared_lock_release
    return 1
  }
  GG_ADVISORY_SHARED_LOCK_PATH=${lock_file}
}

gg_advisory_shared_lock_release() {
  if [[ -z "${GG_ADVISORY_SHARED_LOCK_TOKEN:-}" && -z "${GG_ADVISORY_GATE_TOKEN:-}" ]]; then
    return 0
  fi
  local py_exec helper_script
  py_exec=$(gg_shared_lock_python) || return 1
  helper_script=$(gg_shared_lock_helper_script) || return 1
  helper_script="$(dirname "${helper_script}")/shared_namespace_lock.py"
  if [[ -n "${GG_ADVISORY_SHARED_LOCK_TOKEN:-}" ]]; then
    "${py_exec}" "${helper_script}" release-shared "${GG_ADVISORY_SHARED_LOCK_PATH}" \
      --token "${GG_ADVISORY_SHARED_LOCK_TOKEN}" || return 1
    GG_ADVISORY_SHARED_LOCK_TOKEN=""
  fi
  if [[ -n "${GG_ADVISORY_GATE_TOKEN:-}" ]]; then
    "${py_exec}" "${helper_script}" release-shared "${GG_ADVISORY_GATE_PATH}" \
      --token "${GG_ADVISORY_GATE_TOKEN}" || return 1
    GG_ADVISORY_GATE_TOKEN=""
  fi
  GG_ADVISORY_SHARED_LOCK_TOKEN=""
  GG_ADVISORY_SHARED_LOCK_PATH=""
}

gg_lock_stale_seconds() {
  local stale_seconds="${GG_LOCK_STALE_SECONDS:-900}"
  if [[ ! "${stale_seconds}" =~ ^[0-9]+$ ]]; then
    stale_seconds=900
  fi
  if (( stale_seconds < 1 )); then
    stale_seconds=1
  fi
  echo "${stale_seconds}"
}

gg_lock_heartbeat_seconds() {
  local heartbeat_seconds="${GG_LOCK_HEARTBEAT_SECONDS:-60}"
  if [[ ! "${heartbeat_seconds}" =~ ^[0-9]+$ ]]; then
    heartbeat_seconds=60
  fi
  if (( heartbeat_seconds < 1 )); then
    heartbeat_seconds=1
  fi
  echo "${heartbeat_seconds}"
}

gg_lock_acquire_timeout_seconds() {
  local acquire_timeout_seconds="${GG_LOCK_ACQUIRE_TIMEOUT_SECONDS:-86400}"
  if [[ ! "${acquire_timeout_seconds}" =~ ^[0-9]+$ ]]; then
    acquire_timeout_seconds=86400
  fi
  if (( acquire_timeout_seconds < 1 )); then
    acquire_timeout_seconds=1
  fi
  echo "${acquire_timeout_seconds}"
}

gg_lock_poll_seconds() {
  local poll_seconds="${GG_LOCK_POLL_SECONDS:-5}"
  if [[ ! "${poll_seconds}" =~ ^[0-9]+$ ]]; then
    poll_seconds=5
  fi
  if (( poll_seconds < 1 )); then
    poll_seconds=1
  fi
  echo "${poll_seconds}"
}

gg_stat_mtime_epoch() {
  local target=$1
  if [[ ! -e "${target}" ]]; then
    echo ""
    return 0
  fi
  if stat --version >/dev/null 2>&1; then
    stat -c '%Y' "${target}" 2>/dev/null || true
  else
    stat -f '%m' "${target}" 2>/dev/null || true
  fi
}

gg_write_ready_marker() {
  local marker_path=$1
  mkdir -p "$(dirname "${marker_path}")"
  printf 'ready\n' > "${marker_path}"
}

gg_artifact_ready() {
  local artifact_path=$1
  if [[ -d "${artifact_path}" ]]; then
    return 0
  fi
  [[ -s "${artifact_path}" ]]
}

gg_array_expected_task_count() {
  local fallback_count=${1:-1}
  local first_task=""
  local last_task=""
  local task_step=""
  if [[ "${GG_ARRAY_TASK_COUNT:-}" =~ ^[1-9][0-9]*$ ]]; then
    echo "${GG_ARRAY_TASK_COUNT}"
    return 0
  fi
  if [[ "${SLURM_ARRAY_TASK_COUNT:-}" =~ ^[1-9][0-9]*$ ]]; then
    echo "${SLURM_ARRAY_TASK_COUNT}"
    return 0
  fi
  if [[ "${PBS_ARRAY_TASK_COUNT:-}" =~ ^[1-9][0-9]*$ ]]; then
    echo "${PBS_ARRAY_TASK_COUNT}"
    return 0
  fi
  first_task=${SGE_TASK_FIRST:-}
  last_task=${SGE_TASK_LAST:-}
  task_step=${SGE_TASK_STEPSIZE:-1}
  if [[ "${first_task}" =~ ^[1-9][0-9]*$ \
    && "${last_task}" =~ ^[1-9][0-9]*$ \
    && "${task_step}" =~ ^[1-9][0-9]*$ \
    && ${last_task} -ge ${first_task} ]]; then
    echo $(( ((last_task - first_task) / task_step) + 1 ))
    return 0
  fi
  if [[ -n "${PBS_ARRAY_INDEX:-${PBS_ARRAYID:-}}" \
    && "${fallback_count}" =~ ^[1-9][0-9]*$ ]]; then
    echo "${fallback_count}"
    return 0
  fi
  if [[ "${GG_SCHEDULER_KIND:-local}" != "local" \
    && "${fallback_count}" =~ ^[1-9][0-9]*$ ]]; then
    echo "${fallback_count}"
    return 0
  fi
  echo 1
}

gg_array_finalizer_claim() {
  local state_root=${1:-}
  local stage_name=${2:-}
  local fallback_count=${3:-1}
  local expected_count=""
  local run_id=""
  local task_id=""
  local run_dir=""
  local lock_file=""
  local ready_count=0
  if [[ -z "${state_root}" || -z "${stage_name}" ]]; then
    echo "gg_array_finalizer_claim requires STATE_ROOT and STAGE_NAME." >&2
    return 2
  fi
  if ! command -v flock >/dev/null 2>&1; then
    echo "Array finalizer coordination requires flock inside the runtime." >&2
    return 2
  fi
  expected_count=$(gg_array_expected_task_count "${fallback_count}")
  run_id=$(printf '%s' "${GG_ARRAY_JOB_ID:-${GG_JOB_ID:-local}}" | sed 's/[^[:alnum:]._-]/_/g')
  task_id=$(printf '%s' "${GG_ARRAY_TASK_ID:-1}" | sed 's/[^[:alnum:]._-]/_/g')
  stage_name=$(printf '%s' "${stage_name}" | sed 's/[^[:alnum:]._-]/_/g')
  # Local, non-array invocations commonly reuse the synthetic job ID "1".
  # Give each process its own state directory so a completed prior invocation
  # cannot suppress the summary in a later invocation.
  if [[ "${GG_SCHEDULER_KIND:-local}" == "local" && ${expected_count} -eq 1 ]]; then
    run_id="${run_id}.$$"
  fi
  run_dir="${state_root%/}/${stage_name}/${run_id}"
  lock_file="${run_dir}.lock"
  mkdir -p "${run_dir}"
  exec {GG_ARRAY_FINALIZER_LOCK_FD}>"${lock_file}" || return 2
  if ! flock -x "${GG_ARRAY_FINALIZER_LOCK_FD}"; then
    echo "Failed to acquire the array finalizer lock: ${lock_file}. Verify that the shared workspace provides cross-node flock semantics." >&2
    exec {GG_ARRAY_FINALIZER_LOCK_FD}>&-
    GG_ARRAY_FINALIZER_LOCK_FD=""
    return 2
  fi
  printf 'ready\n' > "${run_dir}/task.${task_id}.ready"
  ready_count=$(find "${run_dir}" -maxdepth 1 -type f -name 'task.*.ready' -print | wc -l | awk '{print $1}')
  if [[ -e "${run_dir}/done" || -e "${run_dir}/claim" || ${ready_count} -lt ${expected_count} ]]; then
    flock -u "${GG_ARRAY_FINALIZER_LOCK_FD}"
    exec {GG_ARRAY_FINALIZER_LOCK_FD}>&-
    GG_ARRAY_FINALIZER_LOCK_FD=""
    echo "Array finalizer ${stage_name}: ready ${ready_count}/${expected_count}; this task will not finalize."
    return 1
  fi
  printf '%s\n' "${task_id}" > "${run_dir}/claim"
  flock -u "${GG_ARRAY_FINALIZER_LOCK_FD}"
  exec {GG_ARRAY_FINALIZER_LOCK_FD}>&-
  GG_ARRAY_FINALIZER_LOCK_FD=""
  GG_ARRAY_FINALIZER_RUN_DIR="${run_dir}"
  echo "Array finalizer ${stage_name}: ready ${ready_count}/${expected_count}; task ${task_id} claimed finalization."
}

gg_array_finalizer_complete() {
  local run_dir=${GG_ARRAY_FINALIZER_RUN_DIR:-}
  if [[ -z "${run_dir}" || ! -d "${run_dir}" ]]; then
    echo "No array finalizer claim is active." >&2
    return 1
  fi
  exec {GG_ARRAY_FINALIZER_LOCK_FD}>"${run_dir}.lock" || return 1
  flock -x "${GG_ARRAY_FINALIZER_LOCK_FD}" || return 1
  rm -f -- "${run_dir}/claim"
  printf 'done\n' > "${run_dir}/done"
  flock -u "${GG_ARRAY_FINALIZER_LOCK_FD}"
  exec {GG_ARRAY_FINALIZER_LOCK_FD}>&-
  GG_ARRAY_FINALIZER_LOCK_FD=""
  GG_ARRAY_FINALIZER_RUN_DIR=""
}

gg_array_finalizer_release() {
  local run_dir=${GG_ARRAY_FINALIZER_RUN_DIR:-}
  if [[ -z "${run_dir}" ]]; then
    return 0
  fi
  exec {GG_ARRAY_FINALIZER_LOCK_FD}>"${run_dir}.lock" || return 1
  flock -x "${GG_ARRAY_FINALIZER_LOCK_FD}" || return 1
  rm -f -- "${run_dir}/claim"
  flock -u "${GG_ARRAY_FINALIZER_LOCK_FD}"
  exec {GG_ARRAY_FINALIZER_LOCK_FD}>&-
  GG_ARRAY_FINALIZER_LOCK_FD=""
  GG_ARRAY_FINALIZER_RUN_DIR=""
}

gg_stage_transaction_lock_acquire() {
  local state_root=${1:-}
  local stage_name=${2:-}
  local safe_stage_name=""
  local lock_file=""
  if [[ -z "${state_root}" || "${state_root}" == "/" || "${state_root}" == "." \
    || "${state_root}" == ".." || -z "${stage_name}" ]]; then
    echo "gg_stage_transaction_lock_acquire requires a safe STATE_ROOT and STAGE_NAME." >&2
    return 2
  fi
  if [[ -n "${GG_STAGE_TRANSACTION_LOCK_FILE:-}" ]]; then
    echo "A stage transaction lock is already held: ${GG_STAGE_TRANSACTION_LOCK_FILE}" >&2
    return 2
  fi
  safe_stage_name=$(printf '%s' "${stage_name}" | sed 's/[^[:alnum:]._-]/_/g')
  if [[ -z "${safe_stage_name}" ]]; then
    echo "The stage transaction name is empty after normalization." >&2
    return 2
  fi
  lock_file="${state_root%/}/stage_transactions/${safe_stage_name}.lock"
  if ! gg_shared_lock_acquire "${lock_file}" "${safe_stage_name} stage transaction"; then
    return 1
  fi
  gg_shared_lock_start_heartbeat "${lock_file}"
  GG_STAGE_TRANSACTION_LOCK_FILE="${lock_file}"
  GG_STAGE_TRANSACTION_LOCK_HEARTBEAT_PID="${GG_SHARED_LOCK_HEARTBEAT_PID:-}"
  echo "Acquired stage transaction lock: ${safe_stage_name}" >&2
}

gg_stage_transaction_lock_release() {
  local lock_file=${GG_STAGE_TRANSACTION_LOCK_FILE:-}
  local heartbeat_pid=${GG_STAGE_TRANSACTION_LOCK_HEARTBEAT_PID:-}
  local release_status=0
  if [[ -z "${lock_file}" ]]; then
    return 0
  fi
  gg_shared_lock_stop_heartbeat "${heartbeat_pid}" || release_status=$?
  gg_shared_lock_release "${lock_file}" || release_status=$?
  GG_STAGE_TRANSACTION_LOCK_FILE=""
  GG_STAGE_TRANSACTION_LOCK_HEARTBEAT_PID=""
  return "${release_status}"
}

gg_shared_lock_helper_script() {
  local helper_dir="${gg_support_dir:-}"
  if [[ -z "${helper_dir}" ]]; then
    helper_dir="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd 2>/dev/null || true)"
  fi
  if [[ -z "${helper_dir}" || ! -s "${helper_dir}/shared_lock.py" ]]; then
    echo "shared_lock.py was not found relative to gg_util.sh" >&2
    return 1
  fi
  printf '%s\n' "${helper_dir}/shared_lock.py"
}

gg_shared_lock_python() {
  if declare -F gg_find_python_exec >/dev/null 2>&1; then
    gg_find_python_exec
    return $?
  fi

  # gg_shared_lock.sh is also sourced directly by lightweight utilities and
  # tests, without the rest of gg_util.sh. Keep lock coordination usable in
  # that mode instead of spinning forever when the shared helper cannot run.
  local candidate
  for candidate in python python3 /opt/conda/bin/python /usr/bin/python3; do
    if [[ -x "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
    if command -v "${candidate}" >/dev/null 2>&1; then
      command -v "${candidate}"
      return 0
    fi
  done
  return 1
}

gg_lock_hostname() {
  hostname 2>/dev/null || uname -n
}

gg_lock_boot_id() {
  if [[ -r /proc/sys/kernel/random/boot_id ]]; then
    tr -d '\r\n' < /proc/sys/kernel/random/boot_id
    return 0
  fi
  if command -v sysctl >/dev/null 2>&1; then
    sysctl -n kern.bootsessionuuid 2>/dev/null | tr -d '[:space:]'
    return 0
  fi
  echo ""
}

gg_shared_lock_read_metadata() {
  local lock_file=$1
  local py_exec
  local helper_script
  py_exec=$(gg_shared_lock_python) || return 1
  helper_script=$(gg_shared_lock_helper_script) || return 1
  "${py_exec}" "${helper_script}" read-metadata "${lock_file}"
}

gg_shared_lock_owner_summary() {
  local lock_file=$1
  local py_exec
  local helper_script
  py_exec=$(gg_shared_lock_python) || return 1
  helper_script=$(gg_shared_lock_helper_script) || return 1
  "${py_exec}" "${helper_script}" owner-summary "${lock_file}"
}

gg_shared_lock_try_create() {
  local lock_file=$1
  local owner_pid=${2:-$$}
  local py_exec
  local helper_script
  local owner_index owner_token create_status
  py_exec=$(gg_shared_lock_python) || return 2
  helper_script=$(gg_shared_lock_helper_script) || return 2
  gg_shared_lock_owner_index "${lock_file}"
  owner_index=${GG_SHARED_LOCK_OWNER_INDEX}
  # Preserve the first acquisition if this shell tries the same path twice.
  [[ -z "${GG_SHARED_LOCK_OWNER_TOKENS[owner_index]}" ]] || return 1
  owner_token=$("${py_exec}" "${helper_script}" new-token) || return 2
  GG_SHARED_LOCK_OWNER_TOKENS[owner_index]=${owner_token}
  GG_SHARED_LOCK_PENDING_FILE=${lock_file}
  if "${py_exec}" "${helper_script}" try-create "${lock_file}" --pid "${owner_pid}" --token "${owner_token}"; then
    # Keep the owned slot visible to traps when clearing the pending path.
    if [[ "${3:-}" == --semaphore-slot ]]; then
      GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE=${lock_file}
    fi
    GG_SHARED_LOCK_PENDING_FILE=""
    return 0
  else
    create_status=$?
    GG_SHARED_LOCK_OWNER_TOKENS[owner_index]=""
    GG_SHARED_LOCK_PENDING_FILE=""
    return "${create_status}"
  fi
}

gg_shared_lock_owner_index() {
  local lock_file=$1
  local index
  # Indexed arrays also work in entrypoints launched by macOS's Bash 3.
  if ! declare -p GG_SHARED_LOCK_OWNER_PATHS >/dev/null 2>&1; then
    GG_SHARED_LOCK_OWNER_PATHS=("")
    GG_SHARED_LOCK_OWNER_TOKENS=("")
  fi
  for index in "${!GG_SHARED_LOCK_OWNER_PATHS[@]}"; do
    if [[ "${GG_SHARED_LOCK_OWNER_PATHS[index]}" == "${lock_file}" ]]; then
      GG_SHARED_LOCK_OWNER_INDEX=${index}
      return 0
    fi
  done
  GG_SHARED_LOCK_OWNER_INDEX=${#GG_SHARED_LOCK_OWNER_PATHS[@]}
  GG_SHARED_LOCK_OWNER_PATHS[GG_SHARED_LOCK_OWNER_INDEX]=${lock_file}
  GG_SHARED_LOCK_OWNER_TOKENS[GG_SHARED_LOCK_OWNER_INDEX]=""
}

gg_shared_lock_reclaim_if_stale() {
  local lock_file=$1
  local description=$2
  if [[ ! -e "${lock_file}" ]]; then
    return 1
  fi
  local stale_seconds
  stale_seconds=$(gg_lock_stale_seconds)
  local py_exec
  local helper_script
  local stale_summary=""
  py_exec=$(gg_shared_lock_python) || return 1
  helper_script=$(gg_shared_lock_helper_script) || return 1
  if stale_summary=$("${py_exec}" "${helper_script}" reclaim-if-stale "${lock_file}" --stale-seconds "${stale_seconds}"); then
    echo "Recovered stale shared lock: ${description} (${stale_summary})" >&2
    return 0
  else
    return $?
  fi
}

gg_shared_lock_start_heartbeat() {
  local lock_file=$1
  local interval_seconds owner_token py_exec helper_script control_file heartbeat_pid index deadline
  local heartbeat_parent_pid=${BASHPID:-0}
  GG_SHARED_LOCK_HEARTBEAT_PID=""
  gg_shared_lock_owner_index "${lock_file}"
  owner_token=${GG_SHARED_LOCK_OWNER_TOKENS[GG_SHARED_LOCK_OWNER_INDEX]}
  [[ -n "${owner_token}" ]] || return 1
  py_exec=$(gg_shared_lock_python) || return 1
  helper_script=$(gg_shared_lock_helper_script) || return 1
  interval_seconds=$(gg_lock_heartbeat_seconds)
  # The private job-local inode is both a startup acknowledgement and an
  # explicit lifetime. A lost early TERM must not strand a Bash sleep loop
  # while its publisher waits forever and retains an unrelated output stripe.
  if ! declare -p GG_SHARED_LOCK_HEARTBEAT_PIDS >/dev/null 2>&1; then
    GG_SHARED_LOCK_HEARTBEAT_PIDS=("")
    GG_SHARED_LOCK_HEARTBEAT_CONTROLS=("")
  fi
  index=${#GG_SHARED_LOCK_HEARTBEAT_PIDS[@]}
  control_file=$(mktemp "${TMPDIR:-/tmp}/gg-lock-heartbeat.XXXXXXXX") || return 1
  GG_SHARED_LOCK_HEARTBEAT_CONTROLS[index]=${control_file}
  "${py_exec}" "${helper_script}" heartbeat-loop "${lock_file}" \
    --token "${owner_token}" --interval "${interval_seconds}" \
    --control-file "${control_file}" --parent-pid "${heartbeat_parent_pid}" </dev/null >/dev/null &
  # Publish the PID to traps in the same command that registers it for shutdown.
  heartbeat_pid=$! GG_SHARED_LOCK_HEARTBEAT_PIDS[index]=$! GG_SHARED_LOCK_HEARTBEAT_PID=$!
  deadline=$((SECONDS + 30))
  while [[ ! -s "${control_file}" ]]; do
    if ! kill -0 "${heartbeat_pid}" 2>/dev/null || (( SECONDS >= deadline )); then
      gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
      GG_SHARED_LOCK_HEARTBEAT_PID=""
      echo "Shared lock heartbeat failed to acknowledge startup: ${lock_file}" >&2
      return 1
    fi
    sleep 0.01
  done
}

gg_shared_lock_stop_heartbeat() {
  local heartbeat_pid=${1:-}
  if [[ ! "${heartbeat_pid}" =~ ^[0-9]+$ ]]; then
    return 0
  fi
  local index
  if ! declare -p GG_SHARED_LOCK_HEARTBEAT_PIDS >/dev/null 2>&1; then
    return 0
  fi
  for index in "${!GG_SHARED_LOCK_HEARTBEAT_PIDS[@]}"; do
    if [[ "${GG_SHARED_LOCK_HEARTBEAT_PIDS[index]}" == "${heartbeat_pid}" ]]; then
      rm -f -- "${GG_SHARED_LOCK_HEARTBEAT_CONTROLS[index]}"
      kill "${heartbeat_pid}" 2>/dev/null || true
      wait "${heartbeat_pid}" 2>/dev/null || true
      GG_SHARED_LOCK_HEARTBEAT_PIDS[index]=""
      GG_SHARED_LOCK_HEARTBEAT_CONTROLS[index]=""
      return 0
    fi
  done
}

gg_shared_lock_release() {
  local lock_file=$1
  local owner_index owner_token py_exec helper_script
  gg_shared_lock_owner_index "${lock_file}"
  owner_index=${GG_SHARED_LOCK_OWNER_INDEX}
  owner_token=${GG_SHARED_LOCK_OWNER_TOKENS[owner_index]}
  [[ -n "${owner_token}" ]] || return 0
  py_exec=$(gg_shared_lock_python) || return 1
  helper_script=$(gg_shared_lock_helper_script) || return 1
  "${py_exec}" "${helper_script}" release "${lock_file}" --token "${owner_token}" || return 1
  GG_SHARED_LOCK_OWNER_TOKENS[owner_index]=""
}

gg_shared_lock_acquire() {
  local lock_file=$1
  local description=$2
  local task_id=${GG_ARRAY_TASK_ID:-1}
  local poll_seconds
  local timeout_seconds
  local wait_started
  local wait_logged=0
  local acquire_status
  poll_seconds=$(gg_lock_poll_seconds)
  timeout_seconds=$(gg_lock_acquire_timeout_seconds)
  wait_started=$(date +%s)
  mkdir -p "$(dirname "${lock_file}")"
  while true; do
    if gg_shared_lock_try_create "${lock_file}"; then
      return 0
    else
      acquire_status=$?
      [[ ${acquire_status} -eq 1 ]] || return "${acquire_status}"
    fi
    if gg_shared_lock_reclaim_if_stale "${lock_file}" "${description}"; then
      continue
    else
      acquire_status=$?
      [[ ${acquire_status} -eq 1 ]] || return "${acquire_status}"
    fi
    local owner_summary
    owner_summary=$(gg_shared_lock_owner_summary "${lock_file}")
    if [[ ${wait_logged} -eq 0 ]]; then
      echo "GG_ARRAY_TASK_ID=${task_id}: waiting for shared lock: ${description} (${owner_summary})" >&2
      wait_logged=1
    fi
    local now_epoch
    now_epoch=$(date +%s)
    if (( now_epoch - wait_started >= timeout_seconds )); then
      echo "GG_ARRAY_TASK_ID=${task_id}: timed out waiting for shared lock: ${description} (${owner_summary})" >&2
      return 1
    fi
    sleep "${poll_seconds}"
    # With --ready COMMAND [ARGS...], a reader may find the completed
    # artifact after waiting. Status 3 means ready without lock ownership.
    if [[ "${3:-}" == --ready && $# -ge 4 ]] && "${@:4}"; then
      return 3
    fi
  done
}

gg_shared_semaphore_max_slots() {
  local max_slots="${1:-1}"
  if [[ ! "${max_slots}" =~ ^[0-9]+$ ]]; then
    max_slots=1
  fi
  if (( max_slots < 0 )); then
    max_slots=1
  fi
  echo "${max_slots}"
}

gg_shared_semaphore_acquire() {
  local semaphore_dir=$1
  local requested_slots=$2
  local description=$3
  local max_slots
  local task_id=${GG_ARRAY_TASK_ID:-1}
  local poll_seconds
  local timeout_seconds
  local wait_started
  local wait_logged=0
  local slot_idx=0
  local slot_lock=""
  local acquire_status

  max_slots=$(gg_shared_semaphore_max_slots "${requested_slots}")
  if (( max_slots < 1 )); then
    GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE=""
    GG_SHARED_SEMAPHORE_SLOT_INDEX=""
    GG_SHARED_SEMAPHORE_MAX_SLOTS="${max_slots}"
    return 0
  fi

  poll_seconds=$(gg_lock_poll_seconds)
  timeout_seconds=$(gg_lock_acquire_timeout_seconds)
  wait_started=$(date +%s)
  mkdir -p "${semaphore_dir}"
  while true; do
    for (( slot_idx=1; slot_idx<=max_slots; slot_idx++ )); do
      slot_lock="${semaphore_dir}/slot.${slot_idx}.lock"
      if gg_shared_lock_try_create "${slot_lock}" "$$" --semaphore-slot; then
        GG_SHARED_SEMAPHORE_SLOT_INDEX="${slot_idx}"
        GG_SHARED_SEMAPHORE_MAX_SLOTS="${max_slots}"
        return 0
      else
        acquire_status=$?
        [[ ${acquire_status} -eq 1 ]] || return "${acquire_status}"
      fi
      if gg_shared_lock_reclaim_if_stale "${slot_lock}" "${description} slot ${slot_idx}/${max_slots}"; then
        if gg_shared_lock_try_create "${slot_lock}" "$$" --semaphore-slot; then
          GG_SHARED_SEMAPHORE_SLOT_INDEX="${slot_idx}"
          GG_SHARED_SEMAPHORE_MAX_SLOTS="${max_slots}"
          return 0
        else
          acquire_status=$?
          [[ ${acquire_status} -eq 1 ]] || return "${acquire_status}"
        fi
      else
        acquire_status=$?
        [[ ${acquire_status} -eq 1 ]] || return "${acquire_status}"
      fi
    done
    if [[ ${wait_logged} -eq 0 ]]; then
      echo "GG_ARRAY_TASK_ID=${task_id}: waiting for shared semaphore slot: ${description} (max_concurrent=${max_slots}; lock_dir=${semaphore_dir})" >&2
      wait_logged=1
    fi
    local now_epoch
    now_epoch=$(date +%s)
    if (( now_epoch - wait_started >= timeout_seconds )); then
      echo "GG_ARRAY_TASK_ID=${task_id}: timed out waiting for shared semaphore slot: ${description} (max_concurrent=${max_slots}; lock_dir=${semaphore_dir})" >&2
      return 1
    fi
    sleep "${poll_seconds}"
  done
}

gg_shared_semaphore_release() {
  local slot_lock="${1:-${GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE:-}}"
  if [[ -z "${slot_lock}" ]]; then
    return 0
  fi
  gg_shared_lock_release "${slot_lock}"
  if [[ "${slot_lock}" == "${GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE:-}" ]]; then
    GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE=""
    GG_SHARED_SEMAPHORE_SLOT_INDEX=""
    GG_SHARED_SEMAPHORE_MAX_SLOTS=""
  fi
}

gg_run_with_shared_semaphore() {
  local semaphore_dir=$1
  local requested_slots=$2
  local description=$3
  shift 3
  local task_id=${GG_ARRAY_TASK_ID:-1}
  local max_slots
  local command_exit_code=0
  local saved_exit_trap=""
  local saved_hup_trap=""
  local saved_int_trap=""
  local saved_term_trap=""

  max_slots=$(gg_shared_semaphore_max_slots "${requested_slots}")
  if (( max_slots < 1 )); then
    if "$@"; then
      return 0
    else
      return $?
    fi
  fi

  # Bash traps see the interrupted function's locals, including a candidate
  # slot_lock or an unset heartbeat_pid. Scope the helpers' results to this
  # invocation, then save them before the wrapped command can change them.
  local GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE="" GG_SHARED_SEMAPHORE_SLOT_INDEX="" GG_SHARED_SEMAPHORE_MAX_SLOTS=""
  local GG_SHARED_LOCK_PENDING_FILE="" GG_SHARED_LOCK_HEARTBEAT_PID=""
  local semaphore_slot_lock="" semaphore_heartbeat_pid=""

  cleanup_shared_semaphore() {
    if [[ -z "${semaphore_slot_lock:-}" ]]; then
      semaphore_slot_lock="${GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE:-${GG_SHARED_LOCK_PENDING_FILE:-}}"
      semaphore_heartbeat_pid="${GG_SHARED_LOCK_HEARTBEAT_PID:-}"
    fi
    [[ -n "${semaphore_slot_lock}" ]] || return 0
    gg_shared_lock_stop_heartbeat "${semaphore_heartbeat_pid:-}"
    gg_shared_semaphore_release "${semaphore_slot_lock}"
  }

  restore_shared_semaphore_traps() {
    trap - EXIT
    trap - HUP
    trap - INT
    trap - TERM
    if [[ -n "${saved_exit_trap}" ]]; then
      eval "${saved_exit_trap}"
    fi
    if [[ -n "${saved_hup_trap}" ]]; then
      eval "${saved_hup_trap}"
    fi
    if [[ -n "${saved_int_trap}" ]]; then
      eval "${saved_int_trap}"
    fi
    if [[ -n "${saved_term_trap}" ]]; then
      eval "${saved_term_trap}"
    fi
  }

  shared_semaphore_signal_handler() {
    local signal_name=$1
    cleanup_shared_semaphore
    restore_shared_semaphore_traps
    kill "-${signal_name}" "${BASHPID:-$$}"
  }

  saved_exit_trap=$(trap -p EXIT || true)
  saved_hup_trap=$(trap -p HUP || true)
  saved_int_trap=$(trap -p INT || true)
  saved_term_trap=$(trap -p TERM || true)
  trap 'if [[ ${semaphore_slot_lock+x} ]]; then cleanup_shared_semaphore; fi' EXIT
  trap 'shared_semaphore_signal_handler HUP' HUP
  trap 'shared_semaphore_signal_handler INT' INT
  trap 'shared_semaphore_signal_handler TERM' TERM

  if ! gg_shared_semaphore_acquire "${semaphore_dir}" "${max_slots}" "${description}"; then
    restore_shared_semaphore_traps
    return 1
  fi
  if [[ -z "${GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE:-}" ]]; then
    echo "Failed to resolve shared semaphore slot after acquire: ${description}" >&2
    cleanup_shared_semaphore
    restore_shared_semaphore_traps
    return 1
  fi

  # Bash 3 can unwind locals before EXIT. Capture only this invocation's
  # resources in the trap, quoting the path as shell input.
  local exit_cleanup
  printf -v exit_cleanup 'gg_shared_semaphore_release %q' "${GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE}"
  # shellcheck disable=SC2064
  trap "${exit_cleanup}" EXIT
  if ! gg_shared_lock_start_heartbeat "${GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE}"; then
    cleanup_shared_semaphore
    restore_shared_semaphore_traps
    return 1
  fi
  semaphore_heartbeat_pid=${GG_SHARED_LOCK_HEARTBEAT_PID:-}
  semaphore_slot_lock=${GG_SHARED_SEMAPHORE_SLOT_LOCK_FILE}
  printf -v exit_cleanup 'gg_shared_lock_stop_heartbeat %q; %s' "${semaphore_heartbeat_pid}" "${exit_cleanup}"
  # Capture the heartbeat PID now too, before Bash 3 unwinds the locals.
  # shellcheck disable=SC2064
  trap "${exit_cleanup}" EXIT
  echo "GG_ARRAY_TASK_ID=${task_id}: acquired shared semaphore slot ${GG_SHARED_SEMAPHORE_SLOT_INDEX:-?}/${GG_SHARED_SEMAPHORE_MAX_SLOTS:-${max_slots}}: ${description}" >&2
  if "$@"; then
    command_exit_code=0
  else
    command_exit_code=$?
  fi
  cleanup_shared_semaphore
  restore_shared_semaphore_traps
  return "${command_exit_code}"
}

gg_lock_pid_is_alive() {
  local pid=$1
  if [[ ! "${pid}" =~ ^[0-9]+$ ]]; then
    return 1
  fi
  kill -0 "${pid}" 2>/dev/null
}

gg_array_download_once() {
  local lock_file=$1
  local artifact_path=$2
  local description=$3
  shift 3
  local task_id=${GG_ARRAY_TASK_ID:-1}
  local heartbeat_pid=""
  local artifact_exit_code=0

  mkdir -p "$(dirname "${lock_file}")"

  if gg_artifact_ready "${artifact_path}"; then
    return 0
  fi
  if ! gg_shared_lock_acquire "${lock_file}" "${description}"; then
    return 1
  fi
  gg_shared_lock_start_heartbeat "${lock_file}"
  heartbeat_pid=${GG_SHARED_LOCK_HEARTBEAT_PID:-}

  if gg_artifact_ready "${artifact_path}"; then
    gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
    gg_shared_lock_release "${lock_file}"
    return 0
  fi

  echo "GG_ARRAY_TASK_ID=${task_id}: starting shared artifact preparation: ${description}" >&2
  # Artifact builders may run tools that log to stdout; keep caller-captured
  # return values, such as DB prefixes, clean.
  "$@" >&2
  artifact_exit_code=$?
  if [[ ${artifact_exit_code} -ne 0 ]]; then
    echo "GG_ARRAY_TASK_ID=${task_id}: shared artifact preparation failed: ${description}" >&2
    gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
    gg_shared_lock_release "${lock_file}"
    return "${artifact_exit_code}"
  fi
  if ! gg_artifact_ready "${artifact_path}"; then
    echo "Shared artifact was not ready after synchronization: ${artifact_path}" >&2
    gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
    gg_shared_lock_release "${lock_file}"
    return 1
  fi

  echo "GG_ARRAY_TASK_ID=${task_id}: shared artifact ready: ${description}" >&2
  gg_shared_lock_stop_heartbeat "${heartbeat_pid}"
  gg_shared_lock_release "${lock_file}"
}
