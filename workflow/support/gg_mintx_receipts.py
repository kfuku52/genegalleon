"""Verify MinTx coassembly and assessment receipts at their native boundaries."""

import csv
import json
import math
import re
from itertools import zip_longest
from pathlib import Path

from gg_mintx_aioi import check_status, digest, inventory, open_text, read_json
from gg_mintx_products import fasta_digests

LIBRARY_FIELDS = ("library", "sample", "tissue", "taxid", "layout", "library_type", "orientation", "trim")


def provenance_file(catalog, run, key, files):
    name = run.get(key)
    if not isinstance(name, str) or not name:
        raise ValueError(f"Missing native {key} path")
    path = catalog / name
    if (not path.is_relative_to(catalog) or ".." in path.parts
            or str(path.relative_to(catalog)) not in files or not path.stat().st_size
            or files[str(path.relative_to(catalog))] != run.get(key + "_sha256")):
        raise ValueError(f"Missing or inconsistent native {key} digest")
    return path


def stage_outputs(catalog, files, stages, name):
    stage = stages.get(name)
    if not isinstance(stage, dict) or not isinstance(stage.get("outputs"), dict) or not stage["outputs"]:
        raise ValueError(f"Missing native {name} stage receipt")
    check_status(stage, catalog)
    for basename, record in stage["outputs"].items():
        check_status(record, catalog)
        relative = f"{name}/{basename}"
        if (Path(basename).name != basename or not isinstance(record, dict) or relative not in files
                or record.get("sha256") != files[relative] or type(record.get("bytes")) is not int
                or record["bytes"] != (catalog / relative).stat().st_size):
            raise ValueError(f"Missing native output or digest mismatch: {relative}")
    return stage["outputs"]


def check_species(record, plan, path):
    if (str(record.get("taxid", plan["taxid"])) != str(plan["taxid"])
            or record.get("species", plan["species"]) != plan["species"]):
        raise ValueError(f"Conflicting native species in {path}")


def json_rows(data, path, plan):
    if isinstance(data, dict):
        check_status(data, path)
        check_species(data, plan, path)
    if isinstance(data, dict) and "libraries" in data:
        # Flattening runs alone would hide a split library or an
        # extra empty group, even when every run ID occurs once.
        remaining = {lib["library"] for lib in plan["libraries"]}
        for library in data["libraries"]:
            check_status(library, path)
            check_species(library, plan, path)
            name = library.get("library", library.get("library_id"))
            if name not in remaining or not library.get("runs"):
                raise ValueError(f"Unexpected, duplicate or empty library in {path}")
            remaining.remove(name)
            fields = {key: library[key] for key in (*LIBRARY_FIELDS, "library_id", "input_bases")
                      if key in library}
            for run in library["runs"]:
                if any(str(run[key]) != str(value) for key, value in fields.items() if key in run):
                    raise ValueError(f"Conflicting native run assignment in {path}")
                yield {**fields, **run}
        if remaining:
            raise ValueError(f"Missing library {min(remaining)} in {path}")
    else:
        yield from data["runs"] if isinstance(data, dict) else data


def provenance_rows(path, plan):
    with open_text(path) as stream:
        if path.name.removesuffix(".gz").endswith(".json"):
            data = json.load(stream)
            yield from json_rows(data, path, plan)
        else:
            reader = csv.DictReader(stream, delimiter="\t")
            if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
                raise ValueError(f"Invalid native provenance header: {path}")
            for row in reader:
                if None in row or None in row.values():
                    raise ValueError(f"Incomplete native run in {path}")
                yield row


def matches_library(row, library):
    return (row.get("library_id", library["library"]) == library["library"]
            and all(str(row[key]) == str(library[key]) for key in LIBRARY_FIELDS if key in row))


def check_run_source(row, approved, base, request, archives, layout, resolved):
    """Bind each accession to one concrete path across both native receipts."""
    source = approved["source"]
    supplied = row.get("source", source)
    mates = {key: row[key] for key in ("left", "right") if row.get(key) not in (None, "", ".")}
    if not all(isinstance(value, str) for value in mates.values()):
        raise ValueError(f"Invalid input path for {approved['id']}")
    if supplied == "sra" and "left" not in mates and "source" in row:
        raise ValueError(f"Missing SRA archive for {approved['id']}")
    if "interleaved" in row and row["interleaved"] != approved.get("interleaved", False):
        raise ValueError(f"Changed input layout for {approved['id']}")
    if source == "accession":
        run = approved["id"]
        if "left" not in mates and not mates and not resolved:
            if supplied != source:
                raise ValueError(f"Unexpected accession resolution for {run}")
            return
        cache = Path(request["cache"])
        paths = tuple(base / mates[key] for key in ("left", "right") if key in mates)
        if (not cache.is_absolute() or "left" not in mates or supplied not in ("accession", "sra")
                or any(not path.is_relative_to(cache) or ".." in path.parts for path in paths)):
            raise ValueError(f"Unexpected accession resolution for {run}")
        # Native offline resolution also accepts provider-verified FASTQ
        # pairs. Require both names and directories to match this accession.
        suffixes = ("_1", "_2") if layout == "PE" else ("",)
        fastq = any(paths == tuple(cache / provider / run / f"{run}{suffix}.fastq.{ext}" for suffix in suffixes)
                    for provider, ext in (("ena", "gz"), ("ddbj", "bz2")))
        archive = len(paths) == 1 and paths[0].name in (run, run + ".sra", run + ".sralite")
        if not archive and not (fastq and supplied == "accession"):
            raise ValueError(f"Unexpected cached archive for {run}")
        if archives.setdefault(run, paths) != paths:
            raise ValueError(f"Conflicting SRA archives or cached FASTQs for {run}")
        return
    if supplied != source:
        raise ValueError(f"Changed source for {approved['id']}")
    if "left" not in row and "right" not in row:
        return  # Membership-only manifest.
    if mates.keys() != (approved.keys() & {"left", "right"}):
        raise ValueError(f"Missing or unexpected mate for {approved['id']}")
    for key, value in mates.items():
        original = base / approved[key]
        target = Path(request["reads"][str(original)]["target"])
        if base / value not in (original, target):
            raise ValueError(f"Changed {key} input for {approved['id']}")


def check_runs(path, plan, base, request, archives, *, embedded=None, resolved=False):
    remaining = {run["id"]: (lib, run) for lib in plan["libraries"] for run in lib["runs"]}
    rows = provenance_rows(path, plan) if embedded is None else json_rows(embedded, path, plan)
    for row in rows:
        check_status(row, path, row=True)
        check_species(row, plan, path)
        identifiers = {row[key] for key in ("run_id", "id", "run") if key in row}
        if len(identifiers) != 1:
            raise ValueError(f"Missing or conflicting native run identity in {path}")
        run = identifiers.pop()
        library, approved = remaining.pop(run, (None, None))
        if not library or not ("library" in row or "library_id" in row) or not matches_library(row, library):
            raise ValueError(f"Unexpected run or library assignment for {run} in {path}")
        if "input_bases" in row and "input_bases" in library and str(row["input_bases"]) != str(library["input_bases"]):
            raise ValueError(f"Conflicting planned input bases for {run} in {path}")
        check_run_source(row, approved, base, request, archives, library["layout"], resolved)
    if remaining:
        raise ValueError(f"Missing run {min(remaining)} in {path}")


def quant_table(path, library, kind, catalog):
    entity = kind.removesuffix("s")
    with open_text(path) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        labels = [key for key in fields if key.lower() in (entity, entity + "_id", "name")]
        metrics = [key for key in fields if key.lower() in {"tpm", "estimated_count", "est_count"}]
        if len(labels) != 1 or not metrics or len(set(fields)) != len(fields):
            raise ValueError(f"Missing native {entity} abundance columns in {path}")
        measured = set()
        for row in reader:
            label = row[labels[0]]
            if (None in row or None in row.values() or label not in catalog or label in measured
                    or not matches_library(row, library)):
                raise ValueError(f"Incomplete or mismatched {entity} abundance in {path}")
            for key in metrics:
                value = float(row[key])
                if not math.isfinite(value) or value < 0:
                    raise ValueError(f"Invalid {key} in {path}")
            check_status(row, path, row=True)
            measured.add(label)
        if not measured or (kind == "transcripts" and measured != catalog):
            raise ValueError(f"Incomplete {entity} measurements in {path}")
        return measured


def fit_measurements(fit):
    if not isinstance(fit, dict):
        return {}
    measurements = {key: value for key, value in fit.items()
                    if re.fullmatch(r"(mapped|assigned|quantified|aligned|compatible)(_(reads|fragments|pairs))?", key)}
    if any(type(v) not in (int, float) or not math.isfinite(v) or v < 0 for v in measurements.values()):
        return {}
    return measurements


def check_quantification(results, approved, outputs, run_outputs, catalog):
    """Bind either native list to the same planned libraries and numbered tables."""
    libraries = approved["libraries"]
    if not isinstance(results, list) or len(results) != len(libraries):
        raise ValueError("Expected quantification for every approved library")
    tables, fits = {}, {}
    # Table numbers refer to the plan. The order in which libraries finish
    # quantification does not determine their identity.
    remaining = {library["library"]: (i, library) for i, library in enumerate(libraries, 1)}
    for result in results:
        if not isinstance(result, dict) or result.get("library") not in remaining:
            raise ValueError("Missing, duplicate or unexpected library quantification")
        index, library = remaining.pop(result["library"])
        measurements = fit_measurements(result.get("fit"))
        if (not measurements or not matches_library(result, library)
                or not matches_library(result["fit"], library)
                or "sample" not in result or "tissue" not in result):
            raise ValueError(f"Missing or mismatched quantification for {library['library']}")
        check_status(result, catalog)
        check_species(result, approved, catalog)
        check_species(result["fit"], approved, catalog)
        fits[result["library"]] = measurements
        for kind in ("transcripts", "groups"):
            name = result.get(kind)
            expected = f"{index:04}.{kind}.tsv"
            if (name not in (expected, expected + ".gz") or name not in outputs
                    or not matches_library(outputs[name], library)
                    or (name in run_outputs and not matches_library(run_outputs[name], library))):
                raise ValueError(f"Missing or mismatched native {kind} for {library['library']}")
            tables[name] = library, kind
    return tables, fits


def check_provenance(catalog, snapshot, request, files):
    """Verify plan and run identity from the catalog alone, including for progress reports."""
    run = read_json(catalog / "run.json")
    with open_text(catalog / "summary.json") as stream:
        summary = json.load(stream)
    if not isinstance(summary, dict):
        raise ValueError("Invalid MinTx summary")
    embedded = isinstance(summary.get("provenance"), dict)
    # Coassembly runs without the optional lineage DB. Only the later
    # assessment stage may establish a measured marker result.
    if embedded and summary.get("markers") == {"status": "unavailable", "reason": "no matching offline lineage"}:
        summary.pop("markers")
    check_status(summary, catalog)
    approved = snapshot.data
    libraries = approved["libraries"]
    check_species(run, approved, catalog)
    check_species(summary, approved, catalog)
    plan_hash = snapshot.sha256
    if (run.get("plan_sha256") != plan_hash or summary.get("plan_sha256", plan_hash) != plan_hash
            or summary.get("quant", run.get("quant") if embedded else None) is not True):
        raise ValueError("Missing or inconsistent MinTx plan, provenance or quantification request")
    archives = {}
    if embedded:
        if (summary["provenance"] != run or run.get("quant") is not True or run.get("mode") != "coassembly"
                or run.get("taxonomy", {}).get("input_taxid") != approved["taxid"]
                or not isinstance(run.get("manifest"), dict) or not isinstance(run.get("resolved"), list)):
            raise ValueError("Inconsistent embedded MinTx provenance")
        check_runs(catalog / "run.json", approved, snapshot.path.parent, request, archives, embedded=run["manifest"])
        check_runs(catalog / "run.json", approved, snapshot.path.parent, request, archives,
                   embedded={"libraries": run["resolved"]}, resolved=True)
    else:
        if summary.get("provenance") != "run.json":
            raise ValueError("Missing native MinTx provenance")
        manifest = provenance_file(catalog, run, "manifest", files)
        resolved = provenance_file(catalog, run, "resolved", files)
        if manifest == resolved:
            raise ValueError("Native manifest and resolved inputs must be distinct")
        for key, path in (("manifest", manifest), ("resolved", resolved)):
            checksum = key + "_sha256"
            if summary.get(checksum, run[checksum]) != run[checksum]:
                raise ValueError(f"Conflicting {key} digest in summary")
            check_runs(path, approved, snapshot.path.parent, request, archives)
    if isinstance(summary.get("libraries"), int) and summary["libraries"] != len(libraries):
        raise ValueError("MinTx library count disagrees with the approved plan")
    stages = summary.get("stages")
    if not isinstance(stages, dict):
        raise ValueError("Missing MinTx stage receipts")
    # run.json can also declare stage status without repeating output tables.
    declared = run.get("stages", {})
    if not isinstance(declared, dict):
        raise ValueError("Invalid MinTx run stages")
    repeated = {}
    for name in declared.keys() & {"assembly", "quant"}:
        if not isinstance(declared[name], dict):
            raise ValueError(f"Invalid native {name} stage")
        check_status(declared[name], catalog)
        if "outputs" in declared[name]:
            repeated[name] = stage_outputs(catalog, files, declared, name)
    assembly = stage_outputs(catalog, files, stages, "assembly")
    outputs = stage_outputs(catalog, files, stages, "quant")
    run_outputs = repeated.get("quant", {})
    tables, fits = check_quantification(summary.get("quantification"), approved, outputs, run_outputs, catalog)
    if "quantification" in run:
        other = check_quantification(run["quantification"], approved, outputs, run_outputs, catalog)
        if other != (tables, fits):
            raise ValueError("Quantification measurements disagree between run.json and summary.json")
    for name in files:
        if re.fullmatch(r"quant/[^/]+\.(transcripts|groups)\.tsv(\.gz)?", name) and Path(name).name not in tables:
            raise ValueError(f"Unexpected abundance table {name}")
    return assembly, tables, archives


def check_catalog(catalog, snapshot, compressed, request, expected_files=None):
    files = inventory(catalog)
    if expected_files is not None and files != expected_files:
        raise ValueError("Catalog digest mismatch. Restore the verified catalog.")
    assembly, tables, archives = check_provenance(catalog, snapshot, request, files)
    # Check physical uniqueness once per approved input. Replay needs only
    # the verified receipts, since raw reads may no longer be available.
    if expected_files is None:
        seen = set()
        targets = [Path(read["target"]) for read in request["reads"].values()]
        for archive in (p for paths in archives.values() for p in paths):
            if archive.resolve() != archive or not archive.is_file() or not archive.stat().st_size:
                raise ValueError(f"Invalid cached SRA archive: {archive}")
            targets.append(archive)
        for target in targets:
            info = target.stat()
            identity = (info.st_dev, info.st_ino)
            if identity in seen:
                raise ValueError(f"Reused input: {target}")
            seen.add(identity)
    reference = catalog / "assembly" / ("full.fa.gz" if compressed else "full.fa")
    if reference.name not in assembly:
        raise ValueError("Missing coassembly reference")
    transcripts = set()
    for name, size, _ in fasta_digests(reference):
        if not size or name in transcripts:
            raise ValueError("Duplicate or empty coassembly reference")
        transcripts.add(name)

    groups = None
    for name, (library, kind) in tables.items():
        measured = quant_table(catalog / "quant" / name, library, kind, transcripts)
        if kind == "groups":
            if groups is not None and groups != measured:
                raise ValueError("Inconsistent group measurements between libraries")
            groups = measured
    return reference, files, groups


def alignments(path, transcripts):
    """Read native headerless protein alignments. Zero hits is a valid measurement."""
    if path.suffix == ".gz" and not path.stat().st_size:
        raise ValueError(f"Missing compressed Swiss-Prot evidence in {path}")
    with open_text(path) as stream:
        for line in stream:
            fields = line.rstrip("\r\n").split("\t")
            if (len(fields) != 14 or not fields[0] or not fields[1] or fields[1] == "."
                    or (transcripts is not None and fields[0] not in transcripts)
                    or any(not math.isfinite(float(value)) for value in fields[2:12])
                    or not 0 <= float(fields[2]) <= 100 or int(fields[3]) <= 0
                    or float(fields[10]) < 0):
                raise ValueError(f"Invalid Swiss-Prot alignment in {path}")
            yield fields


def count_hits(path, reference=None):
    transcripts = {name for name, _, _ in fasta_digests(reference)} if reference else None
    return sum(1 for _ in alignments(path, transcripts))


def check_terms(directory, queries, mapped):
    if mapped is not None and (type(mapped) is not int or mapped < 0 or (mapped and not queries)):
        raise ValueError("Invalid mapped annotation count")
    assignments = set()
    has_table = False
    for table in directory.glob("*.tsv*"):
        if table.name == "alignments.tsv" or not table.name.endswith((".tsv", ".tsv.gz")):
            continue
        with open_text(table) as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            columns = reader.fieldnames or []
            query = next((k for k in ("transcript", "transcript_id", "query", "query_id") if k in columns), None)
            term = next((k for k in ("term", "term_id", "terms", "annotation") if k in columns), None)
            if not query or not term:
                continue
            if len(columns) != len(set(columns)):
                raise ValueError(f"Duplicate functional annotation columns in {table}")
            has_table = True
            for row in reader:
                if None in row or None in row.values():
                    raise ValueError(f"Incomplete functional annotation in {table}")
                check_status(row, table, row=True)
                if row[term].strip() in ("", "."):
                    continue
                if row[query] not in queries:
                    raise ValueError(f"Functional annotation without query evidence in {table}")
                assignments.add(row[query])
    if ((queries and not has_table) or (mapped is not None and len(assignments) != mapped)
            or (queries and mapped is None and not assignments)):
        raise ValueError("Missing or inconsistent mapped functions")


def verify_marker_table(path, data, lineage):
    markers = path / "markers"
    outputs = stage_outputs(path, {"markers/" + k: v for k, v in inventory(markers).items()},
                            data["stages"], "markers")
    if "completeness.tsv" not in outputs:
        raise ValueError("Missing native marker table")
    seen = set()
    with open_text(markers / "completeness.tsv") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            n, c, s, d, f, missing = (int(row[k]) for k in ("n", "C", "S", "D", "F", "M"))
            if (row["set"] in seen or (lineage and row["lineage"] != lineage)
                    or min(s, d, f, missing) < 0 or n <= 0 or c != s + d or n != c + f + missing):
                raise ValueError("Inconsistent native marker table")
            seen.add(row["set"])
    if seen != {"full", "representatives"}:
        raise ValueError("Incomplete marker sets")


def verify_annotation(path, data, hits, queries, inputs):
    for key, file in (("hits", hits), ("alignments", path / "alignments.tsv"), ("annotations", path / "annotations.tsv")):
        if digest(file) != data[key + "_sha256"]:
            raise ValueError(f"Inconsistent native {key} digest")
    if (data["aligned"] != len(queries) or (inputs and (data["mapping_sha256"] != inputs["sha256"]
            or data["source"] != inputs["source"]))):
        raise ValueError("Inconsistent native annotation evidence")
    seen = set()
    mapped = 0
    with open_text(path / "annotations.tsv") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["transcript"]
            if (not name or name in seen or (int(row["hits"]) > 0) != (name in queries)):
                raise ValueError("Conflicting annotation query")
            seen.add(name)
            status = row["status"]
            if status not in {"inferred", "inferred_uncertain", "no_hit", "unmapped"} or (
                    (status == "no_hit") != (name not in queries)):
                raise ValueError("Inconsistent native annotation status")
            if status in {"inferred", "inferred_uncertain"}:
                if name not in queries or not any(row[k] not in ("", ".") for k in ("go", "ec", "pfam")):
                    raise ValueError("Functional annotation without evidence")
                mapped += 1
    if not queries <= seen or mapped != data["mapped"] or len(seen) != data["total"]:
        raise ValueError("Inconsistent mapped transcript count")


def check_postprocessing(path, kind, hits=None, inputs=None):
    summary = path / "summary.json"
    data = read_json(summary) if summary.is_file() else {}
    if kind == "markers":
        markers = data.get("markers")
        if not isinstance(markers, dict) or markers.get("status") != "assessed":
            raise ValueError(f"Missing assessed native markers in {path}")
        if "stages" in data:
            verify_marker_table(path, data, inputs and inputs["lineage"])
            return
        counts = markers.get("counts", markers)
        if not isinstance(counts, dict) or ("complete" not in counts and not {"single_copy", "duplicated"} <= counts.keys()):
            raise ValueError(f"Missing complete marker count in {path}")
        fields = ("complete", "fragmented", "missing", "single_copy", "duplicated", "total")
        for key in fields:
            if key in markers and key in counts and markers[key] != counts[key]:
                raise ValueError(f"Conflicting marker {key} in {path}")
        counts = {**markers, **counts}
        if any(type(counts[k]) is not int or counts[k] < 0 for k in fields if k in counts):
            raise ValueError(f"Invalid native marker measurements in {path}")
        subtypes = counts.get("single_copy", 0) + counts.get("duplicated", 0)
        complete = counts.get("complete", subtypes)
        total = complete + counts.get("fragmented", 0) + counts.get("missing", 0)
        if (not total or counts.get("total", total) != total or subtypes > complete
                or ({"single_copy", "duplicated"} <= counts.keys() and subtypes != complete)):
            raise ValueError(f"Inconsistent native marker counts in {path}")
        return
    table = path / "alignments.tsv"
    if hits is None or not table.is_file():
        raise ValueError(f"Missing native annotation in {path}")
    count = 0
    queries = set()
    for evidence, alignment in zip_longest(alignments(hits, None), alignments(table, None)):
        if evidence != alignment:
            raise ValueError(f"Native annotation disagrees with Swiss-Prot evidence in {path}")
        queries.add(evidence[0])
        count += 1
    if (path / "annotation.json").is_file():
        verify_annotation(path, read_json(path / "annotation.json"), hits, queries, inputs)
        return
    annotation = data.get("annotation", data)
    reported = annotation.get("hits", annotation.get("alignments"))
    if type(reported) is not int or reported != count:
        raise ValueError(f"Missing or inconsistent annotation measurement in {path}")
    check_terms(path, queries, annotation.get("mapped"))
