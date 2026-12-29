"""Validate a single native quantification and its published inputs before advancing."""

import csv
import gzip
import re
import stat
import zlib
from pathlib import Path

from artifact_provenance import contract_comparison_payload, describe_paths
from detect_amalgkit_read_technology import RUN_PLATFORM_FIELDS, SHORT_READ_SPOT_LENGTH_THRESHOLD, estimate_spot_length
from fasta_sequence_store import open_text
from fastq_proof import quant_stats_digest
from filesystem_io import strict_descendants
from runtime_asset_io import file_sha
from transcript_quantification_qc import metric_value
from validate_transcriptome_quant_outputs import selected_runs, validate_quant_outputs
from workflow_observation import path_signature, strict_json_loads

OUTPUT = Path("output/transcriptome_quantification")
MATRICES = {"effective_length": "eff_length", "estimated_counts": "est_counts", "tpm": "tpm"}
SOURCE_LINKS = {"aws_link", "gcp_link", "ncbi_link"}
SAMPLE_FIELDS = ("sample_group", "biosample", "experiment", "bioproject")
SAMPLING_FIELDS = ("total_spots", "total_bases", "spot_length")
SOURCE_FIELDS = {*RUN_PLATFORM_FIELDS, "data_source", "read_count_status", "private_file", "is_private", "private",
                 "lib_source", "lib_strategy", "lib_selection"}
# AMALGKIT merge.GETFASTQ_STAGE_COLUMNS excludes acquisition-only counters
# such as bp_specified_for_extraction and the contamination filter statistics.
MERGED_STATS = {
    prefix + stage
    for prefix in ("num_", "bp_")
    for stage in ("dumped", "rejected", "written", "fastp_in", "fastp_out", "rrna_in", "rrna_out")
} | {"bp_discarded", "fastp_duplication_rate", "fastp_insert_size_peak"}
REMOVAL_MARKER = b"This fastq file was safely removed after downstream completion in gg_transcriptome_generation.\n"
# The unmodified quantification-only entrypoint, with no analysis overrides.
# Compare the complete contracts, including settings that govern read retention.
GETFASTQ_PARAMETERS = dict(
    rrna_filter="no", rrna_filter_jobs="1", rrna_filter_chunk_spots="5000000", rrna_filter_memory_limit="32G",
    contam_filter="no", contam_filter_rank="domain", read_name="trinity", remove_sra="yes", remove_tmp="yes",
    dump_print="yes", aws="yes", ncbi="yes", ena="yes", redo="no",
)
QUANT_PARAMETERS = dict(reference_type="species_transcript", quant_backend="auto", oarfish_seq_tech="auto",
                        oarfish_options="", clean_fastq="no", build_index="yes")


def physical(path):
    path = path.absolute()
    if path.resolve(strict=True) != path or re.search(r"[:,\\\x00-\x1f\x7f]", str(path)):
        raise ValueError(f"Unsafe or redirected path {path}")
    return path


def regular(path):
    path = physical(path)
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Expected a nonempty regular file at {path}")
    return path


def table(path):
    with open_text(path, newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if (not header or len(set(key.casefold() for key in header)) != len(header)
                or any(not key or key.strip() != key or not key.isprintable() for key in header)):
            raise ValueError(f"Missing, ambiguous or unsafe TSV header in {path}")
        for fields in reader:
            if len(fields) != len(header) or any("\0" in field for field in fields):
                raise ValueError(f"Invalid TSV row at {path} line {reader.line_num}")
            yield {key: fields[i] for i, key in enumerate(header)}


def check_public_source(row):
    """Apply the same accession restrictions before staging and after merge."""
    run = row["run"]
    if (row.get("data_source", "").lower() not in {"", "sra", "ncbi", "ena", "ddbj", "public"}
            or row.get("read_count_status", "").lower() not in {"", "reported", "measured"}):
        raise ValueError(f"Unsupported public read source or read count status for {run}")
    for field, value in row.items():
        key = field.lower()
        if key in SOURCE_FIELDS and key != field:
            raise ValueError(f"Use the native column spelling {key} for {run}")
        if not value:
            continue
        if key in {"private_file", "is_private", "private"} and value.lower() == "no":
            continue
        if key in SOURCE_LINKS and re.fullmatch(
            rf"(?:s3://sra-pub-run-odp/sra|gs://sra-pub-run-[0-9]+|https://sra-pub-run-odp\.s3\.amazonaws\.com/sra)/{run}/{run}", value
        ):
            continue
        if re.search(r"private|(^|_)(gsa|path|file|read_?[12]|fastq|url|uri|ftp|link)[12]?(_|$)", key):
            raise ValueError(f"Use public accession metadata without local paths or source overrides ({key}, {run})")


def check_sampling(row, original=None):
    """Apply the short-read bounds even to values first reported by merge."""
    for key in SAMPLING_FIELDS:
        value = metric_value(row, key) if key in row else None
        if original is not None and original.get(key) and value != metric_value(original, key):
            raise ValueError(f"Missing or mismatched {key} for {row['run']}")
        if not row.get(key) or (original is not None and value is None):
            continue
        if not value:
            raise ValueError(f"Expected a positive {key} for {row['run']}")
        if key != "spot_length":
            # Keep input counts in decimal form. Native merge can reformat them.
            whole = value.is_integer() if original is not None else re.fullmatch(r"[0-9]+(?:\.0+)?", row[key])
            if not whole:
                raise ValueError(f"Expected a whole number for {key} for {row['run']}")
    # A declared short spot length must not mask long reads in the totals.
    lengths = (estimate_spot_length(row), estimate_spot_length(dict(row, spot_length="")))
    if any(length is not None and not 0 < length <= SHORT_READ_SPOT_LENGTH_THRESHOLD for length in lengths):
        raise ValueError(f"Expected short reads for {row['run']}")


def fastq_prefix(stream):
    # Retirement must also catch interrupted copies. Stop at the first
    # separator, even for wrapped sequences or an incomplete quality line.
    if stream.read(1) != b"@" or not stream.readline().rstrip(b"\r\n"):
        return False
    sequence = False
    for line in stream:
        if line.startswith(b"+"):
            return sequence
        if line.rstrip(b"\r\n"):
            sequence = True
    return False


def check_retirement(workspace, scratch, reads, run, layout):
    # Include hidden files and quarantined copies. Only inspect this fresh
    # workspace's namespace on shared external storage.
    versions = {}
    for root in (workspace, scratch):
        if root is not None:
            versions[root] = path_signature(physical(root))
            versions.update((p, path_signature(p)) for p in strict_descendants(root))
    suffixes = ("_1", "_2") if layout == "paired" else ("",)
    expected = {f"{run}/{run}{suffix}.amalgkit.fastq.gz" for suffix in suffixes}
    markers = {reads / (name + ".safely_removed") for name in expected}
    stats = reads / run / "getfastq_stats.tsv"
    for path, version in versions.items():
        if version is None:
            raise ValueError(f"Disappearing output at {path}")
        mode = version[2]
        if stat.S_ISDIR(mode):
            continue
        if not stat.S_ISREG(mode):
            raise ValueError(f"Unexpected link or special file {path}")
        if path in markers:
            with path.open("rb") as stream:
                if stream.read(len(REMOVAL_MARKER) + 1) != REMOVAL_MARKER:
                    raise ValueError(f"Invalid FASTQ retirement marker at {path}")
            markers.remove(path)
        elif re.search(r"\.(fastq|fq|sra)(\.|$)", path.name, re.I):
            raise ValueError(f"Generated reads remain at {path}")
        elif path.name == stats.name and path != stats:
            raise ValueError(f"Unbound getfastq statistics at {path}")
    if markers:
        raise ValueError(f"Missing FASTQ retirement marker for {run}")
    completion = reads / "getfastq_completion.json"
    manifest = strict_json_loads(completion.read_bytes())
    if not isinstance(manifest["runs"], list):
        raise ValueError(f"Invalid getfastq Run list for {run}")
    entry, = manifest["runs"]
    if (type(manifest["schema_version"]) is not int or manifest["schema_version"] != 4
            or manifest["read_source"] != "amalgkit" or manifest["status"] != "complete"
            or type(manifest["run_count"]) is not int or manifest["run_count"] != 1
            or set(entry) != {"run", "status", "files", "stats"}
            or entry["run"] != run or entry["status"] != "complete" or not isinstance(entry["files"], list)
            or sorted(f["path"] for f in entry["files"]) != sorted(expected)
            or any(set(f) != {"path", "size", "sha256"} or type(f["size"]) is not int or f["size"] <= 0
                   or not re.fullmatch("[0-9a-f]{64}", f["sha256"]) for f in [*entry["files"], entry["stats"]])):
        raise ValueError(f"Invalid getfastq completion for {run}")
    size, digest = quant_stats_digest(stats, run)
    if entry["stats"] != dict(path=f"{run}/getfastq_stats.tsv", size=size, sha256=digest):
        raise ValueError(f"Invalid getfastq statistics for {run}")
    # The manifest identifies the original compressed bytes only. Probe
    # both expanded and recompressed files regardless of size or suffix.
    digests = {}
    for item in entry["files"]:
        digests.setdefault(item["size"], set()).add(item["sha256"])
    tmp = workspace / OUTPUT / "tmp"
    for path, version in versions.items():
        mode, size = version[2:4]
        # Native cleanup empties this single-job tmp tree (including any
        # .gg-tmp-retire-* staging area). task_tmp leaves only the scope lock.
        if path.parent == tmp or (path.name.startswith("run-") and path.parent.parent == scratch):
            raise ValueError(f"Unretired task scratch at {path}")
        if not stat.S_ISREG(mode) or not size:
            continue
        if size in digests and file_sha(path) in digests[size]:
            raise ValueError(f"Generated reads remain at {path}")
        with path.open("rb") as raw:
            if raw.peek(2).startswith(b"\x1f\x8b"):
                try:
                    with gzip.GzipFile(fileobj=raw, mode="rb") as stream:
                        remaining = fastq_prefix(stream)
                except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
                    raise ValueError(f"Cannot verify FASTQ retirement at {path}") from exc
            else:
                remaining = fastq_prefix(raw)
            if remaining:
                raise ValueError(f"Generated reads remain at {path}")
    return completion, stats, versions


def check_merged_metadata(merged, row, species, stats, info):
    run = row["run"]
    result, = table(merged)
    if (selected_runs(merged) != [run] or result["run"] != run or result["scientific_name"] != row["scientific_name"]
            or result["lib_layout"].lower() != row["lib_layout"].lower()
            or result.get("species_token", "") not in ("", species)
            or any(row.get(key) and not result.get(key, "").strip() for key in ("exclusion", "is_sampled"))
            or any(result.get(key, "") != row.get(key, "") for key in ("taxid", "taxid_species"))):
        raise ValueError(f"Wrong merged metadata for {run}")
    for field in SAMPLE_FIELDS:
        if row.get(field) and result.get(field) != row[field]:
            raise ValueError(f"Mismatched {field} for {run}")
    # The native merge canonicalizes species tokens and can change the
    # case of labels or serialize numeric metadata as floating point.
    for field in SOURCE_FIELDS:
        if result.get(field, "").strip().casefold() != row.get(field, "").strip().casefold():
            raise ValueError(f"Mismatched {field} for {run}")
    for field in row.keys() | result.keys():
        if field.lower() in SOURCE_LINKS and result.get(field, "") != row.get(field, ""):
            raise ValueError(f"Mismatched {field} for {run}")
    check_public_source(result)
    check_sampling(result, row)
    # Use the native QC reader's numeric and percent bounds. The quant
    # validator has already checked this Run's pseudoalignment percentage.
    rate = strict_json_loads(info.read_bytes())["p_pseudoaligned"]
    if metric_value(result, "mapping_rate") != float(rate):
        raise ValueError(f"Mismatched mapping_rate for {run}")
    source, = table(stats)
    if source["run"] != run:
        raise ValueError(f"Wrong statistics Run for {run}")
    for field in MERGED_STATS:
        observed = metric_value(result, field) if field in result else None
        expected = metric_value(source, field) if field in source else None
        if observed != expected:
            raise ValueError(f"Missing or mismatched {field} in merged metadata for {run}")


def check_outputs(workspace, metadata, row, species, reference, scratch):
    run = row["run"]
    output = workspace / OUTPUT
    quant = output / "amalgkit_quant" / species
    merge = output / "amalgkit_merge" / species
    reads = output / "amalgkit_getfastq" / species
    completion, stats, versions = check_retirement(workspace, scratch, reads, run, row["lib_layout"].lower())
    if list(table(metadata)) != [row]:
        raise ValueError(f"Staged metadata changed for {run}")
    for directory in (reads, quant, merge):
        # mv_out_replace_dir keeps its lock stripes beside the published tree.
        allowed = {directory}
        if directory in (reads, quant):
            allowed.add(directory.parent / ".gg_publish_lock_stripes-v1")
        if any(p not in allowed and (p.is_dir() or p.suffix == ".zip") for p in directory.parent.iterdir()):
            raise ValueError(f"Unexpected species outputs in {directory.parent}")
    validate_quant_outputs(metadata, quant, require_transcript_map=True)
    if any(path.is_dir() and path.name != run for path in quant.iterdir()):
        raise ValueError(f"Unexpected quantification directory alongside {run}")
    alias, = table(quant / "reference_aliases.tsv")
    if (alias["canonical_species_key"] != species or alias["metadata_prefix"] != species
            or alias["canonical_scientific_name"] != row["scientific_name"]
            or alias["metadata_scientific_name"] != row["scientific_name"]
            or alias["declared_taxid"] != (row.get("taxid_species") or row.get("taxid", ""))
            or alias["resolved_taxid"] or alias["resolution_method"] != "exact_species_key"
            or alias["reference_fasta"] != str(reference.fasta)
            or alias["alias_path"] != f"fasta/{species}_for_kallisto_index{''.join(reference.fasta.suffixes)}"):
        raise ValueError(f"Wrong quantification reference for {run}")
    mapping = quant / "transcript_gene.tsv"
    remaining = reference.genes.copy()
    for item in table(mapping):
        if remaining.pop(item["target_id"], None) != (item["gene_id"], item["source_transcript_id"]):
            raise ValueError(f"Invalid transcript map for {run}")
    if remaining:
        raise ValueError(f"Incomplete transcript map for {run}")
    abundance = {r["target_id"]: r for r in table(quant / run / f"{run}_abundance.tsv")}
    if (abundance.keys() != reference.lengths.keys()
            or any(float(record["length"]) != reference.lengths[key] for key, record in abundance.items())):
        raise ValueError(f"Abundance targets or lengths differ from the reference for {run}")
    matrices = {label: merge / f"{species}_{suffix}.tsv.gz" for label, suffix in MATRICES.items()}
    merged = merge / f"{species}_metadata.tsv"
    if set(merge.iterdir()) != {merged, *matrices.values()}:
        raise ValueError(f"Incomplete or ambiguous merge outputs for {run}")
    for label, path in matrices.items():
        remaining = abundance.copy()
        for record in table(path):
            target = remaining.pop(record["target_id"], None)
            if (list(record) != ["target_id", run] or target is None
                    or float(record[run]) != float(target[MATRICES[label]])):
                raise ValueError(f"Invalid single-Run matrix {path}")
        if remaining:
            raise ValueError(f"Incomplete matrix {path}")
    check_merged_metadata(merged, row, species, stats, quant / run / f"{run}_run_info.json")

    # Compare only known paths. Never follow a path supplied by an output manifest.
    def proof(stage, inputs, outputs, **parameters):
        path = output / "artifact_provenance" / f"{species}.{stage}.json"
        payload = strict_json_loads(path.read_bytes())
        logical = workspace / "output/.gg_global_artifacts"
        expected = dict(schema_version=1, step="transcriptome_" + stage, family_id=species, parameters=parameters,
                        inputs=describe_paths(inputs.items(), logical, workspace),
                        outputs=describe_paths(outputs.items(), logical, workspace), optional_outputs=[])
        if contract_comparison_payload(payload) != expected:
            raise ValueError(f"Mismatched native provenance in {path}")
        return payload

    proof("getfastq", dict(metadata=metadata), dict(completion_manifest=completion), **GETFASTQ_PARAMETERS)
    record = proof("quant", dict(metadata=metadata, getfastq_completion=completion, reference=reference.fasta),
                   dict(quant_directory=quant), **QUANT_PARAMETERS, transcript_gene_map_sha256=file_sha(mapping))
    if record["inputs"][-1]["sha256"] != reference.sha256:
        raise ValueError(f"Unverified transcript reference for {run}")
    proof("merge", dict(metadata=metadata, quant_directory=quant, getfastq_stats_1=stats),
          dict(**matrices, metadata_output=merged))
    return versions
