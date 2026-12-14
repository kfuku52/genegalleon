"""Finite recovery for interrupted bodies that make validated byte progress."""
import math
import os
import time


def positive_setting(name, default):
    value = float(os.environ.get(name, default))
    if not math.isfinite(value) or value <= 0:
        raise ValueError(name + " must be finite and positive")
    return value


class DownloadRecovery:
    def __init__(self, attempts):
        self.attempts = attempts
        self.failures = 0
        self.started = self.last_progress = time.monotonic()
        self.total_seconds = positive_setting("GG_DOWNLOAD_MAX_TOTAL_SECONDS", 21600)
        self.stall_seconds = positive_setting("GG_DOWNLOAD_STALL_SECONDS", 900)
        self.min_bytes = positive_setting("GG_DOWNLOAD_MIN_PROGRESS_BYTES", 1024 * 1024)
        self.explicit_min_bytes = "GG_DOWNLOAD_MIN_PROGRESS_BYTES" in os.environ
        self.identity = None
        self.anchor = 0
        self.range_limit = 0
        self.validated_range = False

    def check(self):
        now = time.monotonic()
        if now - self.started >= self.total_seconds:
            raise TimeoutError("download recovery exceeded total elapsed-time limit")
        if now - self.last_progress >= self.stall_seconds:
            raise TimeoutError("download recovery exceeded meaningful-progress stall limit")

    def remaining(self):
        self.check()
        now = time.monotonic()
        return min(self.total_seconds - (now - self.started),
                   self.stall_seconds - (now - self.last_progress))

    def response(self, identity, offset, *, bounded_range=False):
        validator = identity.get("etag") or identity.get("last_modified")
        signature = (validator, identity.get("total")) if validator else None
        self.validated_range = bounded_range and signature is not None
        if signature is None or signature != self.identity:
            # Changing representations or repeatedly restarting at zero must
            # not itself replenish a retry or elapsed-time budget.
            self.identity = signature
            self.anchor = offset

    def progress(self, offset):
        self.check()
        threshold = self.min_bytes
        if self.validated_range and not self.explicit_min_bytes:
            threshold = min(threshold, 16 * 1024)
        if offset - self.anchor >= threshold:
            self.anchor = offset
            self.last_progress = time.monotonic()
            if self.identity is not None:
                self.failures = 0

    def retry(self):
        # Retain the accepted representation and verified prefix. The window
        # shrinks only for explicitly registered bounded transfers.
        if self.range_limit and self.failures >= 1:
            self.range_limit = max(min(256 * 1024, self.range_limit), self.range_limit // 2)
        self.check()
        self.failures += 1
        return self.failures < self.attempts
