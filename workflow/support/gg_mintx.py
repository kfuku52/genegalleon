"""Execute one explicitly approved, unmodified MinTx coassembly plan."""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import NamedTuple

from gg_mintx_aioi import (
    check_status,
    digest,
    inventory,
    invoke,
    production,
    read_json,
    receipt_digest,
    receipt_snapshot,
    separate_paths,
    stage,
    tool_identity,
    verify_receipts,
    write_json,
)
from gg_mintx_products import export
from gg_mintx_receipts import check_catalog, check_postprocessing, check_provenance, count_hits

STAGES = {"catalog": "catalog", "models": "models", "markers": "assessment",
          "annotation": "functions", "evidence": "evidence"}


def required(row, key):
    if not isinstance(row, dict):
        raise ValueError("Expected a MinTx plan object")
    value = row.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Missing {key} in MinTx plan")
    return value


class PlanSnapshot(NamedTuple):
    path: Path
    data: dict
    sha256: str

    def catalog_identity(self, catalog, compressed):
        return {"plan": str(self.path), "plan_sha256": self.sha256, "catalog": str(catalog),
                "gzip": compressed, "quant": True, "genetic_code": 1}

    def verify(self):
        if self.path.is_symlink() or digest(self.path) != self.sha256:
            raise ValueError(f"MinTx plan changed after approval: {self.path}")


def read_plan(plan):
    if plan.is_symlink():
        raise ValueError(f"Use a regular plan with a stable base directory: {plan}")
    contents = plan.read_bytes()
    data = json.loads(contents)
    if not isinstance(data, dict) or not data:
        raise ValueError(f"Expected a nonempty JSON object in {plan}")
    check_status(data, plan)
    return PlanSnapshot(plan, data, hashlib.sha256(contents).hexdigest())


def validate_plan(plan):
    if not isinstance(plan, PlanSnapshot):
        plan = read_plan(plan)
    data, plan = plan.data, plan.path
    taxid = data.get("taxid")
    species = required(data, "species").replace(" ", "_")
    if (data.get("schema") != 1 or type(taxid) is not int or taxid <= 0 or species != plan.stem
            or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*_[A-Za-z0-9_.-]+", species)
            or not isinstance(data.get("libraries"), list) or not data["libraries"]):
        raise ValueError(f"Invalid schema, species, taxid or libraries in {plan}")
    ids, files, sources, libraries = set(), set(), set(), set()
    reads = []
    for library in data["libraries"]:
        for key in ("sample", "tissue", "library", "library_type", "orientation", "trim"):
            required(library, key)
        if library["library"] in libraries:
            raise ValueError(f"Duplicate library: {library['library']}")
        libraries.add(library["library"])
        if (library.get("taxid") != taxid or library.get("layout") not in ("SE", "PE")
                or not library.get("runs")):
            raise ValueError(f"Invalid taxid, layout or runs in {library['library']}")
        for run in library["runs"]:
            name, source = required(run, "id"), required(run, "source")
            if name in ids or run.get("taxid") != taxid or source not in ("accession", "sra", "fastq"):
                raise ValueError(f"Duplicate run or invalid taxid/source: {name}")
            ids.add(name)
            sources.add(source)
            if source == "accession" and not re.fullmatch("[EDS]RR[0-9]+", name):
                raise ValueError(f"Invalid run accession: {name}")
            paired = source == "fastq" and library["layout"] == "PE"
            interleaved = run.get("interleaved", False)
            if (type(interleaved) is not bool or (interleaved and not paired)
                    or ("left" in run) != (source != "accession")
                    or ("right" in run) != (paired and not interleaved)):
                raise ValueError(f"Input paths disagree with source/layout: {name}")
            for key in ("left", "right"):
                if key in run:
                    path = plan.parent / required(run, key)
                    target = path.resolve()
                    if target in files:
                        raise ValueError(f"Reused local read path: {path}")
                    files.add(target)
                    # Preserve the plan path and its mate assignment across retargeting.
                    reads.append(path)
    return sources, reads


def read_identity(path):
    target = path.resolve(strict=True)
    if not target.is_file() or not target.stat().st_size:
        raise ValueError(f"Missing or empty local input: {path}")
    return {"target": str(target), "sha256": digest(target)}


def vdb_path(explicit):
    if explicit:
        candidates = [Path(explicit)]
    else:
        candidates = sorted(Path("/usr/lib").glob("*-linux-gnu/libncbi-vdb.so.3"))
        candidates.append(Path("/opt/conda/lib/libncbi-vdb.so.3"))
    for path in candidates:
        if path.is_absolute() and path.is_file() and path.stat().st_size:
            return str(path)
    raise ValueError("Set mintx_vdb_library to a trusted absolute container path to libncbi-vdb.so.3")


def coassemble(args, root, snapshot, sources, reads, tool, env):
    plan = snapshot.path
    catalog = root / "catalog"
    receipt, intent = root / "catalog.gg.json", root / "coassemble.json"
    snapshot.verify()
    identity = snapshot.catalog_identity(catalog, args.gzip)
    if catalog.is_symlink() or receipt.is_symlink() or intent.is_symlink():
        raise ValueError("Redirected MinTx catalog or provenance")
    if receipt.exists():
        saved = read_json(receipt)
        if saved["identity"] != identity:
            raise ValueError("Changed plan, location or compression. Use a fresh workspace.")
        if args.mode == "full":
            for path in reads:
                if path.exists() and saved["reads"].get(str(path)) != read_identity(path):
                    raise ValueError(f"Input changed since coassembly: {path}")
        reference, _, groups = check_catalog(catalog, snapshot, args.gzip, saved, saved["files"])
        snapshot.verify()
        return reference, groups, receipt_digest(receipt, saved)
    if args.mode == "postprocess":
        raise ValueError("Postprocessing requires a verified completed catalog")
    if catalog.exists() and not intent.exists():
        raise ValueError("Refusing to adopt an untracked catalog")
    args.scratch.mkdir(parents=True, exist_ok=True)
    command = ["mintx", "workflow", "coassemble", "--plan", plan, "--quant", "-t", args.threads,
               "-o", catalog, "--max-memory", f"{args.memory_gb}G", "--scratch-dir", args.scratch]
    if args.gzip:
        command.append("--gzip")
    decoding = env.copy()
    if sources & {"sra", "accession"}:
        decoding["MINTX_VDB_LIBRARY"] = vdb_path(args.vdb_library)
    cache = None
    if "accession" in sources:
        cache = args.sra_cache.resolve()
        cache.mkdir(parents=True, exist_ok=True)
        command.extend(["--sra-cache", cache])
        if args.download:
            command.append("--download")
    request = {"identity": identity, "mintx": tool, "reads": {str(p): read_identity(p) for p in reads},
               "cache": str(cache) if cache else None}
    if intent.exists():
        if read_json(intent) != request:
            raise ValueError("Cannot resume changed MinTx inputs. Use a fresh workspace.")
        if catalog.is_dir() and any(catalog.iterdir()):
            command.append("--resume")
    else:
        write_json(intent, request)
    snapshot.verify()
    invoke(*command, env=decoding)
    reference, files, groups = check_catalog(catalog, snapshot, args.gzip, request)
    if any(read_identity(p) != request["reads"][str(p)] for p in reads):
        raise ValueError("Inputs changed during coassembly")
    snapshot.verify()
    record = {**request, "command": list(map(str, command)), "files": files}
    write_json(receipt, record)
    return reference, groups, receipt_digest(receipt, record)


def plan_files(directory):
    return sorted(p for p in directory.iterdir() if not p.name.startswith(".") and p.suffix == ".json" and p.is_file())


@contextmanager
def protected_catalog(root):
    """Snapshot once, only for native writers. Replay always uses the original absolute catalog path."""
    catalog = root / "catalog"
    receipt = root / "catalog.gg.json"
    with tempfile.TemporaryDirectory(dir=root, prefix=".mintx-") as directory:
        backup = Path(directory) / "catalog"
        saved = Path(directory) / "catalog.gg.json"
        expected = None

        def run_checked(*args, env):
            nonlocal expected
            if expected is None:
                shutil.copyfile(receipt, saved)
                expected = read_json(saved)["files"]
                shutil.copytree(catalog, backup, symlinks=True)
                if inventory(backup) != expected:
                    raise ValueError("Catalog changed before postprocessing")
            try:
                invoke(*args, env=env)
            finally:
                try:
                    changed = inventory(catalog) != expected or digest(receipt) != digest(saved)
                except (OSError, ValueError):
                    changed = True
                if changed:
                    # Preserve unexpected files for inspection, including additions
                    # absent from the receipt. Restore the verified inputs for retry.
                    damaged = Path(tempfile.mkdtemp(dir=root, prefix=".damaged-"))
                    if catalog.exists() or catalog.is_symlink():
                        catalog.rename(damaged / "catalog")
                    backup.rename(catalog)
                    saved.replace(receipt)
                    raise ValueError(f"Native postprocessing changed the catalog. Restored inputs. Inspect {damaged}")

        yield run_checked


REFERENCE_KEYS = {"assessment": "db", "evidence": "fasta", "functions": "mapping"}


def verify_reference(name, inputs):
    """Check both the configured name and the target passed to MinTx."""
    if name not in REFERENCE_KEYS:
        return
    target = Path(inputs[REFERENCE_KEYS[name]])
    configured = Path(inputs.get("configured", target))
    if configured.resolve(strict=True) != target or (
        inventory(target) != inputs["files"] if name == "assessment" else digest(target) != inputs["sha256"]
    ):
        raise ValueError(f"MinTx {name} reference changed during processing")


def complete(root, plan, result=None, *, receipts=None):
    """Check progress without touching reads or re-running a native tool."""
    try:
        # Match coassembly's absolute keys even for relative progress CLI paths.
        root, plan = root.absolute(), plan.absolute()
        reporting = result is None
        checked = {}
        if reporting:
            marker = root / "complete.json"
            result, checked[marker] = receipt_snapshot(marker)
        if result["species"] != plan.stem or (result["annotation"] == "unmeasured") != (result["evidence"] == "unmeasured"):
            return False
        snapshot = read_plan(plan)
        catalog = root / "catalog"
        catalog_receipt = root / "catalog.gg.json"
        checked[catalog_receipt] = result["catalog"]
        record, _ = receipt_snapshot(catalog_receipt, result["catalog"])
        identity = record["identity"]
        if identity["gzip"] not in (0, 1) or identity != snapshot.catalog_identity(catalog, identity["gzip"]):
            return False
        # Progress has no producer in this process. Repeat the native checks
        # read-only. At publication the producer already checked these bytes.
        if reporting:
            reference, files, groups = check_catalog(catalog, snapshot, identity["gzip"], record, record["files"])
        else:
            files = inventory(catalog)
            if files != record["files"]:
                return False
            check_provenance(catalog, snapshot, record, files)
        for key, stage_name in STAGES.items():
            if key == "catalog" or (key in ("markers", "annotation", "evidence") and result[key] == "unmeasured"):
                continue
            receipt = root / (stage_name + ".gg.json")
            checked[receipt] = result[key]
            record, _ = receipt_snapshot(receipt, result[key])
            directory = root / stage_name
            inputs = record["inputs"]
            if inputs["catalog"] != result["catalog"] or inputs["mintx"] != result["mintx"]:
                return False
            if key == "models" and (inputs["summary"] != files["summary.json"] or inputs["prefix"] != plan.stem
                                    or inputs["complete_fallback"] is not True):
                return False
            if key == "annotation" and inputs["evidence"] != result["evidence"]:
                return False
            if inventory(directory) != record["files"]:
                return False
            verify_reference(stage_name, inputs)
            if reporting:
                if key == "models":
                    export(directory, plan.stem, reference, groups, verify_only=True)
                elif key == "evidence":
                    count_hits(directory / "hits.tsv.gz", reference)
                else:
                    check_postprocessing(directory, key, root / "evidence/hits.tsv.gz", inputs)
        verify_receipts(checked)
        if receipts is not None:
            receipts.update(checked)
        return True
    except (OSError, EOFError, KeyError, TypeError, ValueError):
        return False


def run(args):
    plans = plan_files(args.plans)
    if not 1 <= args.index <= len(plans):
        raise ValueError(f"MinTx array index {args.index} outside 1..{len(plans)}")
    if args.threads < 1 or args.memory_gb < 1 or args.genetic_code != 1:
        raise ValueError("MinTx requires positive CPU and memory budgets and genetic code 1")
    if bool(args.db_dir) != bool(args.lineage.strip()) or args.lineage.lower() == "auto":
        raise ValueError("Set both mintx_db_dir and an explicit mintx_lineage")
    if bool(args.swissprot_fasta) != bool(args.mapping) or (args.mapping and not args.source.strip()):
        raise ValueError("Swiss-Prot requires mintx_swissprot_fasta, mintx_mapping and mintx_source")
    plan = plans[args.index - 1].absolute()
    root = args.output.absolute() / plan.stem
    print(f"MinTx plan {args.index}/{len(plans)}: {plan}", flush=True)
    snapshot = read_plan(plan)
    sources, reads = validate_plan(snapshot)
    separate_paths([plan, *reads, args.db_dir, args.mapping, args.swissprot_fasta, args.vdb_library],
                   args.output, args.scratch, args.sra_cache)
    if args.db_dir and not Path(args.db_dir).is_dir():
        raise ValueError("MinTx marker database directory is missing")
    for path in (args.mapping, args.swissprot_fasta):
        if path and (not Path(path).is_file() or not Path(path).stat().st_size):
            raise ValueError(f"Missing or empty annotation input: {path}")
    configured = {key: Path(value).absolute() for key, value in (
        ("db", args.db_dir), ("fasta", args.swissprot_fasta), ("mapping", args.mapping)
    ) if value}
    targets = {key: path.resolve(strict=True) for key, path in configured.items()}
    tool = tool_identity("mintx")
    env = os.environ.copy()
    env.pop("MINTX_VDB_LIBRARY", None)
    with production(root, STAGES), protected_catalog(root) as derive:
        reference, groups, catalog_hash = coassemble(args, root, snapshot, sources, reads, tool, env)
        catalog = root / "catalog"
        contract = {"catalog": catalog_hash, "mintx": tool}
        results = {"species": plan.stem, **contract, "official_busco": "unmeasured",
                   "markers": "unmeasured", "annotation": "unmeasured", "evidence": "unmeasured",
                   "quantification": "native library QC"}
        force = args.mode == "postprocess"

        def optional_stage(key, inputs, build, check):
            name = STAGES[key]
            ref = REFERENCE_KEYS[name]
            inputs[ref] = str(targets[ref])
            if configured[ref] != targets[ref]:
                inputs["configured"] = str(configured[ref])

            def validate(path):
                check(path)
                verify_reference(name, inputs)

            verified = stage(root / name, {**contract, **inputs}, build, force=force, validate=validate)
            results[key] = receipt_digest(root / (name + ".gg.json"), verified)

        new_models = False

        def products(path):
            nonlocal new_models
            derive("mintx", "workflow", "products", "--sample", catalog, "--complete-fallback",
                   "--prefix", plan.stem, "-o", path, env=env)
            new_models = True

        models = stage(root / "models", {
            **contract, "prefix": plan.stem, "complete_fallback": True,
            "exporter": digest(Path(__file__).with_name("gg_mintx_products.py")),
            "summary": digest(catalog / "summary.json"),
        }, products, force=force, validate=lambda path: export(path, plan.stem, reference, groups, verify_only=not new_models))
        results["models"] = receipt_digest(root / "models.gg.json", models)
        if args.db_dir:
            db = targets["db"]
            database = inventory(db)

            def markers(path):
                derive("mintx", "workflow", "postprocess", "--catalog", catalog, "--db-dir", db,
                       "--lineage", args.lineage, "-o", path, env=env)

            optional_stage("markers", {"files": database, "lineage": args.lineage},
                           markers, lambda path: check_postprocessing(path, "markers", inputs={"lineage": args.lineage}))
        if args.mapping:
            fasta, mapping = targets["fasta"], targets["mapping"]
            hits = root / "evidence" / "hits.tsv.gz"

            def evidence(path):
                path.mkdir()
                derive("mintx", "swissprot", "annotate", "--mode", "native", "--query", reference,
                       "--genetic-code", 1, "--swissprot-fasta", fasta, "--no-auto-download-db",
                       "--evidence-out", hits, "--bind-query", env=env)

            optional_stage("evidence", {"sha256": digest(fasta)},
                           evidence, lambda path: count_hits(hits, reference))

            def annotate(path):
                derive("mintx", "workflow", "annotate", "--sample", catalog, "--hits", hits,
                       "--mapping", mapping, "--source", args.source, "-o", path, env=env)

            annotation_inputs = {"evidence": results["evidence"], "sha256": digest(mapping), "source": args.source}
            optional_stage("annotation", annotation_inputs, annotate,
                           lambda path: check_postprocessing(path, "annotation", hits, annotation_inputs))
        receipts = {}
        if not complete(root, plan, results, receipts=receipts):
            raise ValueError("MinTx products or receipts changed before publication")
        write_json(root / "complete.json", results, receipts=receipts)
        print(f"MinTx complete: {root}/complete.json. Refinement inputs: {root}/models/inputs.tsv")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("plans", "output", "scratch", "sra-cache"):
        parser.add_argument("--" + key, type=Path, required=True)
    for key in ("threads", "memory-gb", "index", "genetic-code"):
        parser.add_argument("--" + key, type=int, required=True)
    parser.add_argument("--mode", choices=("full", "postprocess"), default="full")
    parser.add_argument("--download", type=int, choices=(0, 1), default=0)
    parser.add_argument("--gzip", type=int, choices=(0, 1), default=1)
    for key in ("vdb-library", "db-dir", "lineage", "swissprot-fasta", "mapping"):
        parser.add_argument("--" + key, default="")
    parser.add_argument("--source", default="Swiss-Prot")
    return parser.parse_args(argv)


if __name__ == "__main__":
    try:
        run(parse_args())
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"MinTx failed: {error}") from error
