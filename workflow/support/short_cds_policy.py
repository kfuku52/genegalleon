"""Length admission for complete predicted genomic CDSs, after sequence QC."""

import csv
import hashlib
import io
import json
import re
import shutil
from pathlib import Path

DEFAULT_MIN_CDS_NT = 93
PROBLEM = "short_complete_cds"
AUDIT = "short_cds.tsv"
FIELDS = ("species", "source", "candidate_id", "seqid", "strand", "blocks_0based_half_open",
          "cds_nt", "min_cds_nt", "cds_sha256", "decision", "reason", "support", "justification")
EXCEPTION_FIELDS = ("species", "cds_sha256", "justification")


def floor(value):
    if isinstance(value, str) and re.fullmatch("[0-9]+", value):
        value = int(value)
    if type(value) is not int or value < 0:
        raise ValueError("min_cds_nt must be a nonnegative integer (0 disables)")
    return value


def add_arguments(parser):
    parser.add_argument("--min-cds-nt", type=floor, default=DEFAULT_MIN_CDS_NT,
                        help="Minimum complete predicted CDS length including stop (default 93, 0 disables)")
    parser.add_argument("--short-cds-exceptions", type=Path,
                        help="Reviewed TSV of species, cds_sha256 and justification")


def freeze(min_cds_nt=DEFAULT_MIN_CDS_NT, exceptions=None):
    """Parse exactly the bytes bound to the plan. A table can cover multiple species."""
    params = {"min_cds_nt": floor(min_cds_nt)}
    if exceptions is None:
        return params
    path = Path(exceptions).resolve(strict=True)
    raw = path.read_bytes()
    reader = csv.reader(io.StringIO(raw.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if tuple(next(reader, ())) != EXCEPTION_FIELDS:
        raise ValueError("Short CDS exceptions require TSV columns " + ", ".join(EXCEPTION_FIELDS))
    reasons = {}
    for row in reader:
        if len(row) != 3 or any(not v.strip() or any(c in v for c in "\t\r\n") for v in row):
            raise ValueError(f"Malformed short CDS exception at line {reader.line_num}")
        species, key, reason = map(str.strip, row)
        if not re.fullmatch("[0-9a-f]{64}", key) or key in reasons.setdefault(species, {}):
            raise ValueError(f"Invalid or duplicate short CDS exception at line {reader.line_num}")
        reasons[species][key] = reason
    params["short_cds_exceptions"] = {"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(),
                                      "reasons": reasons}
    return params


def verify(params):
    frozen = params.get("short_cds_exceptions")
    if frozen and freeze(params["min_cds_nt"], frozen["path"])["short_cds_exceptions"] != frozen:
        raise ValueError("Frozen short CDS exceptions changed")


def allows(params, species, source, model, audit=None, *, support=None):
    """Decide the length gate only. Input is the validated, spliced, stop-inclusive CDS."""
    minimum = floor(params.get("min_cds_nt", DEFAULT_MIN_CDS_NT))
    sequence = model.get("sequence") if "sequence" in model else model.get("cds")
    if not minimum or not isinstance(sequence, str) or not sequence or len(sequence) >= minimum:
        return True
    key = hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()
    reasons = params.get("short_cds_exceptions", {}).get("reasons", {})
    justification = reasons.get(species, {}).get(key, "")
    if audit is not None:
        identifier = next((model[k] for k in ("candidate_id", "native_transcript_id", "source_transcript_id",
                                              "model_id", "query") if model.get(k)), "")
        blocks = model["cds"] if isinstance(model.get("cds"), (list, tuple)) else model.get("blocks", [])
        evidence = support if support is not None else model.get("support") or model.get("evidence")
        audit.append((species, source, identifier, model.get("seqid", ""), model.get("strand", ""),
                      json.dumps(blocks, separators=(",", ":")), len(sequence), minimum, key,
                      "allow" if justification else "withhold", "reviewed_exact_cds" if justification else PROBLEM,
                      json.dumps(evidence, sort_keys=True, separators=(",", ":")) if evidence else "none", justification))
    return bool(justification)


def write(directory, rows, *, include=()):
    with (Path(directory) / AUDIT).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for directory in include:
            path = Path(directory) / AUDIT
            if path.is_file():  # Historical and transcriptome-only stages have no length decisions.
                with path.open(newline="", encoding="utf-8") as source:
                    reader = csv.reader(source, delimiter="\t")
                    if tuple(next(reader, ())) != FIELDS:
                        raise ValueError("Unexpected short CDS audit columns: " + str(path))
                    # Preserve arbitrary-length support fields without reparsing
                    # them under the csv module's field-size limit.
                    shutil.copyfileobj(source, handle)
        writer.writerows(rows)


def predicted_source(label):
    return label.lower() in {"genegalleon", "genegalleon_rescue", "oriongeno", "annevo"}


def filter_catalog(catalog, params, audit):
    """Exclude only known complete predictions from the genomic selection pool."""
    kept, withheld = [], []
    for locus in catalog["loci"]:
        remaining = []
        for c in locus["candidates"]:
            labels = c.get("source_annotation_sources", ())
            # A synthetic transcript parent alone cannot turn public CDS rows into predictions.
            predicted = (c.get("origin") == "predicted" or c.get("rescue_alternative_coding_path")
                         or (labels and all(map(predicted_source, labels))))
            if (predicted and c["quality"].get("valid_orf")
                    and not allows(params, catalog["species"], "input:" + ",".join(labels), c, audit,
                                   support={**c.get("support", {}), **c.get("rescue_path_selection", {})})):
                withheld.append(c["source_transcript_id"])
                for field in ("baseline_candidate_id", "source_baseline_candidate_id", "source_baseline_coding_candidate_id"):
                    if locus.get(field) == c["candidate_id"]:
                        locus.pop(field)
                        locus.pop("source_baseline_basis", None)
            else:
                remaining.append(c)
        if remaining:
            locus["candidates"] = remaining
            kept.append(locus)
        else:
            catalog.setdefault("withheld_short_loci", []).append(locus.get("gene_id"))
            catalog.setdefault("excluded_loci", []).append({**locus, "exclusion_reason": PROBLEM})
    if withheld:
        catalog["loci"] = kept
        catalog["withheld_short_transcripts"] = withheld
        candidates = [c for gene in kept for c in gene["candidates"]]
        excluded = catalog["excluded_loci"]
        catalog["summary"].update(loci=len(kept), candidates=len(candidates),
                                  usable_candidates=sum(c["quality"]["usable"] for c in candidates),
                                  coding_paths=len({c["coding_key"] for c in candidates}),
                                  rescue_alternative_coding_paths=sum(bool(c.get("rescue_alternative_coding_path"))
                                                                     for c in candidates),
                                  excluded_loci=len(excluded),
                                  excluded_candidates=sum(len(g["candidates"]) for g in excluded))
