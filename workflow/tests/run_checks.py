#!/usr/bin/env python3
"""Run the same declared validation commands in dev, CI, and published runtimes."""

import argparse
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
MANIFEST_PATH = Path(__file__).with_name("validation_manifest.json")
SUITES = ("smoke", "fast", "static", "integration-download", "integration-workflow",
          "runtime", "runtime-python", "runtime-extra", "full", "r")


def load_manifest():
    manifest = json.loads(MANIFEST_PATH.read_text())
    if manifest.get("version") != 1:
        raise ValueError("Unsupported validation manifest version")
    return manifest


def _only_duration_options(extra):
    # SIF CI adds timing reports to the complete runtime-extra check.
    args = iter(extra)
    for arg in args:
        option, equals, _ = arg.partition("=")
        if option not in {"--durations", "--durations-min"}:
            return False
        if not equals:
            next(args, None)  # pytest validates the separate option value.
    return True


def commands_for(suite, workers, extra):
    manifest = load_manifest()
    filtered_runtime = suite == "runtime" and bool(extra)
    explicit_extras = suite == "runtime-extra" and _only_duration_options(extra)
    commands = []
    if suite != "r":
        command = [sys.executable, "-m", "pytest", "-q"]
        if suite in {"fast", "integration-download", "integration-workflow", "runtime-python", "full"} or (
            suite == "runtime" and workers is not None
        ):
            # Keep all HGT cases on one worker in the combined selection.
            command += ["-n", workers or "2", "--dist", "loadfile" if filtered_runtime else "load"]
        if suite != "full" and not explicit_extras:
            # This option is defined in the test-directory conftest. Keeping
            # its value attached prevents pytest's initial parse from treating
            # it as a path before that conftest has been loaded via testpaths.
            lane = "runtime" if suite == "runtime-python" else suite
            if filtered_runtime:
                lane = "runtime-filtered"
            command += [f"--gg-suite={lane}"]
        if suite in {"runtime", "runtime-python", "runtime-extra", "full"}:
            command += ["--gg-strict-runtime"]
        if explicit_extras:
            # Name every required target so pytest fails if any have disappeared.
            command += manifest["runtime_extra_python"]
        # pytest's configured testpaths supplies the default; explicit file
        # paths and -k/-x/--lf retain their native meaning without a second root.
        commands.append(command + extra)
    if suite == "runtime" and not filtered_runtime:
        extra_command = [sys.executable, "-m", "pytest", "-q", "--gg-strict-runtime"]
        # The HGT integration cases can each use two CPUs.
        if workers is not None and (workers == "auto" or int(workers) > 1):
            extra_command += ["-n", "2", "--dist", "load"]
        commands.append(extra_command + manifest["runtime_extra_python"])
    if suite in {"runtime", "full", "r"}:
        commands.extend(manifest["r_commands"])
    return commands


def _valid_workers(workers):
    if workers in (None, "auto"):
        return True
    try:
        return workers.isdecimal() and int(workers) > 0
    except ValueError:
        # Even decimal strings can exceed Python's integer conversion limit.
        return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=SUITES)
    parser.add_argument("--workers", default=os.environ.get("GG_PYTEST_WORKERS") or None)
    parser.add_argument("--gg-shard", metavar="INDEX/COUNT", help="Run one partition of the selected Python tests")
    parser.add_argument("--list", action="store_true", help="Print commands without running them")
    args, extra = parser.parse_known_args()
    if not _valid_workers(args.workers):
        parser.error("--workers must be a positive integer or auto")
    if extra[:1] == ["--"]:
        extra = extra[1:]
    if args.gg_shard is not None:
        # Attach the value so pytest discovers testpaths/conftest before it
        # interprets an unknown custom option's value as a filesystem path.
        extra.append(f"--gg-shard={args.gg_shard}")
    if args.suite == "r" and extra:
        parser.error("pytest arguments apply only to Python suites")
    commands = commands_for(args.suite, args.workers, extra)
    if args.list:
        print(json.dumps(commands, indent=2))
        return 0
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if args.suite in {"runtime", "runtime-python", "runtime-extra", "full", "r"}:
        env.update(load_manifest()["environment"])
    for command in commands:
        print("[validation] " + shlex.join(command), flush=True)
        try:
            result = subprocess.run(command, cwd=REPO_ROOT, env=env, check=False)
        except OSError as error:
            print(f"[validation] cannot launch {command[0]}: {error.strerror or error}", file=sys.stderr)
            return 1
        if result.returncode:
            return result.returncode
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
