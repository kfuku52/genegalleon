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
        dataset.rebuild(dest, recipe)
    elif data.is_file():
        return dataset.unpack(data, dest)
    else:
        dataset.verify(data)
        if dest.resolve().is_relative_to(data.resolve()):
            raise ValueError("Keep outputs outside the input dataset")
        shutil.copytree(data, dest)
    return dataset.verify(dest)


def execute(args, config, rows):
    if args.out and (args.out.is_symlink() or args.out.exists()):
        raise ValueError(f"Choose a new output directory: {args.out}")
    if args.out and args.data and args.out.resolve().is_relative_to(args.data.resolve()):
        raise ValueError("Keep outputs outside the input dataset")
    folder = args.out.resolve() if args.out else Path(tempfile.mkdtemp(prefix="gg-demo-")).resolve()
    if args.out:
        folder.mkdir(parents=True)
    print("Demo workspace", folder, flush=True)
    started = time.monotonic()
    report = {"status": "failed", "steps": {}, "cpus": args.cpus, "suite": args.action}
    try:
        report["runtime"] = runner.runtime()
        ws = folder / "workspace"
        load(args.data, ws, args.recipe)
        report["dataset"] = dataset.sha256(ws / "manifest.json")
        runner.prepare_taxonomy(ws)
        for stage in runner.SETTINGS:
            if stage == "gene_evolution":
                runner.prepare_traits(ws)
            result = {}
            report["steps"][stage] = result
            runner.run_step(ws, stage, config, rows, report["runtime"], result, args.cpus)
        report["demo_seconds"] = round(time.monotonic() - started, 3)
        if args.action == "full":
            from workflow.demo.extended import run_extended

            run_extended(folder, config, rows, report, args)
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


def main():
    parser = argparse.ArgumentParser(prog="bash ./dev demo", description=__doc__)
    parser.add_argument("action", choices=["run", "verify", "rebuild", "full"], nargs="?", default="run")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--recipe", type=Path, default=dataset.RECIPE)
    source.add_argument("--data", type=Path, help="Freshly unpacked input directory or .tar.gz")
    parser.add_argument("--out", type=Path, help="New directory to create")
    parser.add_argument("--archive", type=Path, help="Additional new .tar.gz file for rebuild")
    parser.add_argument("--cpus", type=int, default=4)
    parser.add_argument("--cases", type=Path, help="Extended cases JSON for full")
    parser.add_argument("--resources", type=Path, help="Local reference directory for full")
    args = parser.parse_args()
    if (
        args.cpus < 1
        or ((args.cases or args.resources) and args.action != "full")
        or (args.archive and args.action != "rebuild")
    ):
        parser.error("Check --cpus, --resources and --archive")
    config = runner.schema()
    rows = runner.coverage(config)
    if args.action == "rebuild":
        if not args.out or args.data:
            parser.error("rebuild requires --out and uses --recipe")
        dataset.rebuild(args.out, args.recipe)
        if args.archive:
            dataset.pack(args.out, args.archive)
            print(args.archive, args.archive.stat().st_size, "bytes", dataset.sha256(args.archive))
        print("Built", args.out)
    elif args.action == "verify":
        if args.out:
            parser.error("verify uses temporary data. Omit --out")
        with tempfile.TemporaryDirectory() as td:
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
