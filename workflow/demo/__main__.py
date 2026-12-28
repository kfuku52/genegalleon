"""Host-side CLI. Production entrypoints launch the actual analysis container."""

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from workflow.demo import dataset, runner


def load(data, dest, recipe):
    if not data:
        return dataset.rebuild(dest, recipe)
    elif data.is_file():
        return dataset.unpack(data, dest)
    else:
        dataset.verify(data)
        if dest.resolve().is_relative_to(data.resolve()):
            raise ValueError("Keep outputs outside the input dataset")
        shutil.copytree(data, dest)
    return dataset.verify(dest)


def _input_paths(args):
    return [path for path in (dataset.SOURCE, args.data, args.resources) if path is not None]


def _temporary_parent(args):
    parent = Path(tempfile.gettempdir()).resolve()
    for source in _input_paths(args):
        if parent.is_relative_to(source.resolve()):
            alternative = "" if args.action == "verify" else " or specify --out"
            raise ValueError(
                f"The temporary directory {parent} must be outside the input directory {source}. "
                f"Set TMPDIR to a different directory{alternative}."
            )
    return parent


def execute(args, config, rows):
    if args.out:
        dataset.check_destination(args.out, *_input_paths(args))
    cases = None
    if args.action == "full":
        from workflow.demo.extended import load_cases, run_extended

        if args.cases:
            cases = load_cases(args.cases, config, rows)

    # mkdtemp creates the directory immediately, so check and use the same parent.
    destination = args.out.resolve() if args.out else _temporary_parent(args)
    for i, (_, source, _, _) in enumerate(cases or (), 1):
        if destination.is_relative_to(source.resolve()):
            option = "--out" if args.out else "temporary directory"
            raise ValueError(
                f"{args.cases}: case {i}.workspace: {option} must be outside the fixture {source} (got {destination})"
            )
    if args.out:
        folder = destination
        folder.mkdir(parents=True)
    else:
        folder = Path(tempfile.mkdtemp(prefix="gg-demo-", dir=destination))
    print("Demo workspace", folder, flush=True)
    started = time.monotonic()
    report = {"status": "failed", "steps": {}, "cpus": args.cpus, "suite": args.action}
    try:
        report["runtime"] = runner.runtime()
        ws = folder / "workspace"
        load(args.data, ws, args.recipe)
        report["dataset"] = dataset.sha256(ws / "manifest.json")
        runner.prepare_taxonomy(ws)
        if args.action == "wide":
            from workflow.demo.wide import run_wide

            run_wide(folder, config, rows, report, args.cpus)
        else:
            runner.run_demo(ws, config, rows, report, args.cpus)
        report["demo_seconds"] = round(time.monotonic() - started, 3)
        if args.action == "full":
            run_extended(folder, config, rows, report, args, cases=cases)
        report["status"] = "passed"
    except Exception as exc:
        report["error"] = str(exc)
        raise
    finally:
        report["seconds"] = round(time.monotonic() - started, 3)
        states = {stage: r.get("status", "failed") for stage, r in report["steps"].items()}
        for row in rows:
            row.setdefault(
                "result", states.get(row["entrypoint"], "not_run") if row["planned_suite"] == "demo" else "not_run"
            )
        dataset.write_table(folder / "coverage.tsv", rows[0].keys(), [r.values() for r in rows])
        report["passed_flags"] = sum(bool(r["run_flag"]) and r["result"] == "passed" for r in rows)
        dataset.write(folder / "report.json", json.dumps(report, indent=2) + "\n")
        print(
            f"{report['status']}: {report['passed_flags']} flags, {report['seconds']} s. See {folder}/report.json",
            flush=True,
        )


def parse_args():
    parser = argparse.ArgumentParser(prog="bash ./dev demo", description=__doc__)
    parser.add_argument("action", choices=["run", "verify", "rebuild", "wide", "full"], nargs="?", default="run")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--recipe", type=Path, default=dataset.RECIPE)
    source.add_argument("--data", type=Path, help="Freshly unpacked input directory or .tar.gz")
    parser.add_argument("--out", type=Path, help="New directory to create")
    parser.add_argument("--archive", type=Path, help="Additional new .tar.gz file for rebuild")
    parser.add_argument("--cpus", type=int, default=4)
    parser.add_argument("--cases", type=Path, help="Extended cases JSON for full")
    parser.add_argument("--resources", type=Path, help="Local reference directory for full")
    args = parser.parse_args()
    if args.cpus < 1:
        parser.error("--cpus must be at least 1")
    if args.cases and args.action != "full":
        parser.error("--cases requires full")
    if args.resources and args.action != "full":
        parser.error("--resources requires full")
    if args.archive and args.action != "rebuild":
        parser.error("--archive requires rebuild")
    if args.action == "rebuild":
        if args.data:
            parser.error("rebuild does not accept --data")
        if not args.out:
            parser.error("rebuild requires --out")
    if args.action == "verify" and args.out:
        parser.error("verify does not accept --out")

    # Even runs with --data use dataset.write() to generate report.json.
    if sys.version_info < (3, 10) and not (args.action == "verify" and args.data):
        major, minor = sys.version_info[:2]
        parser.error(
            f"Generating demo data or running the demo requires Python 3.10+ (found {major}.{minor}). "
            "Put the directory containing a compatible python3 first on PATH."
        )
    return args


def main():
    args = parse_args()
    config = runner.schema()
    rows = runner.coverage(config)
    if args.action == "rebuild":
        dataset.rebuild(args.out, args.recipe, archive=args.archive)
        if args.archive:
            print(args.archive, args.archive.stat().st_size, "bytes", dataset.sha256(args.archive))
        print("Built", args.out)
    elif args.action == "verify":
        with tempfile.TemporaryDirectory(dir=_temporary_parent(args)) as td:
            root = Path(td) / "data"
            recipe = load(args.data, root, args.recipe)
            print(
                "Verified",
                len(recipe["species"]),
                "species,",
                len(dataset.table(root / "truth/loci.tsv")),
                "loci,",
                sum(bool(r["run_flag"]) for r in rows),
                "registered flags",
            )
    else:
        execute(args, config, rows)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, KeyError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Demo failed: {exc}")
