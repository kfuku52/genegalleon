# Reliable input downloads

Input generation retains one bounded retry budget per downloaded file, including
body interruptions. `GG_DOWNLOAD_ATTEMPTS` defaults to four consecutive failures
without meaningful resumable progress. A stable ETag/Last-Modified transfer
replenishes this budget after `GG_DOWNLOAD_MIN_PROGRESS_BYTES` (default 1 MiB
for most transfers, 16 KiB for validator-bound CNCB ranges).
`GG_DOWNLOAD_STALL_SECONDS` (default 900) rejects a tiny trickle or no progress,
and `GG_DOWNLOAD_MAX_TOTAL_SECONDS` (default 21600) bounds total recovery time.
These settings must be finite and positive. Unvalidated restarts and failed
integrity checks cannot replenish the retry budget. Transient backoff is shared
with other species through the existing provider admission limiter. Transient failures
use exponential backoff with jitter, capped at 300 seconds before applying a
server's `Retry-After` minimum. Permanent HTTP errors are not repeatedly retried.
The shared database limiter still applies cooldowns and per-database concurrency.
Metadata requests also honor `Retry-After` when the limiter is disabled.

Before reading a body, the downloader checks destination writability, reported
response size against available filesystem space, content type, encoding and
Range consistency. This is a per-response check, not a reservation or a quota
query; concurrent writers and user quotas can still exhaust storage. Metadata is
read from the GET response, avoiding HEAD-only failures or a duplicate request.
Existing manifest resolution checks local source paths before download execution.

CoGe GFF exports, including explicit manifest URLs and cached files, must contain
CDS features. Their checks run before the corresponding sequence downloads;
empty/header-only or gene-only exports fail without starting those transfers.
Relative export URLs returned by CoGe are resolved against its web base.
Whole-genome requests omit the optional chromosome argument and retain feature
annotation metadata. This also avoids the legacy header-only export variant
cached by CoGe; the returned payload still requires content validation.
An HTTP attachment named `.gff` or `.gff3` with an HTML content type requires
a GFF3 version header in the assembled body. Ordinary HTML responses and
HTML bodies remain rejected; CoGe feature/CDS validation still follows.

Each response has an elapsed-time limit of the larger of one hour and the socket
timeout. `GG_DOWNLOAD_MAX_RESPONSE_SECONDS` sets another finite nonnegative
limit; zero disables it. Incremental HTTP reads check the limit even when a
server continuously trickles bytes. A pending read is also bounded by the socket
timeout. Identified partials and the ordinary per-file retry budget are retained.

A `.part.identity.json` sidecar records the strong ETag (or Last-Modified) and
expected total size. Resume uses `If-Range`; a full response replaces the partial
file, and inconsistent ranges cannot be appended. Legacy partials without a
validator restart safely. Servers without validators use a single full response.
HTTP authorization/unavailability and disk/quota exhaustion preserve identified
partial files for a later run. A missing or changed resume validator causes a
fresh transfer, even when another validator type is present. A 416 response triggers a fresh request rather than declaring success
from the byte count alone.

CNGB transfers use sequential 128 MiB ranges and CNCB/GWH transfers use 8 MiB
ranges when the server supports validated ranges. Repeated transient CNCB failures
reduce the range ceiling toward 256 KiB within the existing recovery budget.
The verified representation and partial bytes are retained for the next attempt.
These bounded responses avoid
repeatedly restarting long connections while retaining ETag/Last-Modified and
byte-integrity checks. Set `GG_DOWNLOAD_RANGE_CHUNK_BYTES=0` to stream, or a positive byte count
to select a range size for all providers. This bounds connection lifetimes;
it does not imply measured improvements in throughput or failure rate. A server
ignoring Range falls back to its full response. Existing
`GG_INPUT_MAX_CONCURRENT_DOWNLOADS_<PROVIDER>` controls remain available; CNGB's
default is one. No extra parallel chunk workers are created.

Figshare uses an identifiable browser-compatible default User-Agent, while an
explicit header (case-insensitive) takes precedence. This is a compatibility
workaround for observed 403 responses, not a bypass for private data. Remove it
if controlled provider tests establish that the ordinary agent is consistently
accepted. HTML responses are rejected, and gzip is detected by its signature as
well as its extension, including numeric Figshare filenames. Empty files and
compressed or BOM/comment-prefixed HTML are rejected. Version-2 validation
receipts invalidate earlier checks so cached data receives these stronger checks.
The formatter also detects gzip and bzip2 input bytes without a compression
suffix; its text, binary, GFF feature and genome-reference readers agree.
Gzip CRC/truncation errors still fail, and a declared compression suffix never
permits a plain-text fallback. Output compression continues to follow the
destination filename.

NCBI Datasets uses the same resumable transport and retains its downloaded ZIP.
Extraction requires the requested accession/version and an unambiguous member;
ZIP member CRC and gzip integrity are checked before final publication. Failed
overwrite attempts retain the previous complete destination. Generic archive
members share the same validated, resumable archive download path. Local disk failures do not trigger
another network fallback. Existing provider resolvers supply official alternate
locations; the downloader never substitutes a different assembly version to make
a failed bundle succeed.

## Reuse across retry workspaces

Opt in by exporting these variables before starting the input job. The standard
input entrypoint forwards `GG_DOWNLOAD_*` settings into the container:

```bash
export GG_DOWNLOAD_SHARED_CACHE_DIR=/shared/project/input-download-cache
export GG_DOWNLOAD_EVENT_DIR=/shared/project/input-download-events
```

The cache keys URL, archive member and request headers without storing their
plaintext. A completed payload has a SHA-256/size receipt checked on every reuse;
an invalid or older receipt requires a fresh download. The materialized copy
is checked against the receipt before atomic publication. This verifies local cache integrity, not
publisher authenticity. Partial files survive job retries. Publication uses locks
and atomic replacement; destinations are independent copies so downstream edits
cannot alter cached bytes. Allow storage for both cache and materialized outputs.
Only use a private project directory visible and writable inside the container.
Output destinations must be outside the shared-cache directory.
These settings are opt-in and do not change existing running jobs or frozen plans.

The event directory contains one schema-version-1 JSON file per transport outcome:
`database`, `url_sha256`, `status` (`downloaded`, `materialized`, `reused`, `failed`), `http_status`,
`error_class`, `elapsed_seconds`, `retries`, and final `bytes`. URLs and headers are
omitted. `materialized` means a shared-cache copy with no new network download;
`reused` means the destination already matched. Event files appear atomically.
These are transport outcomes, not species completion or workflow success;
manifest cache skips before transport are not included. Compare counts within the
same collection scope, rather than treating these events as all historical jobs.

When the event directory is enabled, its `progress/` subdirectory contains one
atomically updated record per response, written at start, every 60 seconds as
reads return, and at body completion/failure. Records omit URLs and headers and
report database, URL hash, bytes, elapsed time and update time. `reading`,
`body-read` and `body-error` describe transport progress, not artifact validity.

## Troubleshooting `waiting for shared lock`

The Python downloader reports `[download-lock] waiting for shared lock` when
a destination, archive or cache entry is locked. This message does not
indicate a slow HTTP response.

The wait warning and `timed out waiting for shared lock` error each show a
snapshot of `host`, `pid`, `heartbeat_age` and the `lock` path. Warnings may
be buffered until the worker returns.

Check the owning job on the reported host. If it's active, let it finish.
Never delete a live lock. After a timeout, retry once the lock is released.

Each lock acquisition has its own timeout. During ordinary contention, the
downloader sleeps for the shorter of the poll interval and the remaining
time. When time runs out, it reports a timeout without polling again.

Each heartbeat refreshes the lock file's modification time. The downloader
can reclaim a lock when `heartbeat_age` reaches the stale threshold, or
sooner if the owner's PID is dead on the same host and boot.

| Python download setting | Default (seconds) |
| --- | --- |
| `GG_DOWNLOAD_LOCK_ACQUIRE_TIMEOUT_SECONDS` | 3600 |
| `GG_DOWNLOAD_LOCK_POLL_SECONDS` | 5.0 |
| `GG_DOWNLOAD_LOCK_HEARTBEAT_SECONDS` | 60 |
| `GG_DOWNLOAD_LOCK_STALE_SECONDS` | 900 |

## Validation

`workflow/tests/test_download_reliability.py` injects loopback HTTP failures for
midstream disconnects, changed validators, invalid ranges, HTML, corrupt
extensionless gzip, retry-budget exhaustion, shared-cache corruption and
accession-scoped extraction. It also checks failed-overwrite preservation,
quota/disk partial preservation, concurrent cache publication, stale receipts,
corrupted archive recovery and credential stripping on redirects with and
without the shared limiter. Run these with the existing download, limiter and
cache-validation tests in the GeneGalleon container, as described in
[agent runtime validation](agent-runtime-validation.md).
