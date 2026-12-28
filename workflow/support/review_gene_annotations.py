#!/usr/bin/env python3
"""Review completed GeneGalleon UTR audits and GFF3 product attributes as TSV."""

import argparse
import gzip
import json
import math
import re
import zlib
from pathlib import Path
from urllib.parse import unquote

COLUMNS = (
    "kind", "species", "gene_id", "transcript_id", "missing_ends",
    "utr5_length", "utr5_reason", "utr3_length", "utr3_reason",
    "native_status", "native_correspondence", "feature_id", "product",
    "issues", "evidence", "suggestion",
)
TRIM = "trimmed_at_ambiguous_utr_base"
NO_CANDIDATE = {"no_candidate", "no_source_utr"}
TSV_ESCAPES = str.maketrans({"\t": r"\t", "\n": r"\n", "\r": r"\r"})
NATIVE_CHECKS = {
    "mapped": "",
    "missing_prediction": "Check whether native predictions were supplied.",
    "no_native_prediction_on_contig": "Check native coverage and contig names.",
    "no_coding_overlap": "Check assembly and CDS coordinates against the native prediction.",
    "opposite_strand_coding_overlap": "Verify strand and CDS coordinates before considering a donor.",
    "ambiguous_coding_overlap": "Review competing loci and coding intron chains. Do not force an assignment.",
    "overlap_assigned_to_other_gene": "Check the assigned gene and overlapping CDSs before considering a donor.",
}
REPROJECT = "After interpreter fixes, reproject to a new output. Changed inputs require a new refinement."


def unique_fields(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate JSON field")
    return obj


def invalid_constant(value):
    raise ValueError(f"invalid JSON constant {value}")


def audit_records(stream):
    """Decode one object at a time, including in compact, single-line arrays."""
    decoder = json.JSONDecoder(object_pairs_hook=unique_fields, parse_constant=invalid_constant)
    chunk_size = 65536
    buffer, pos = "", 0

    def peek():
        nonlocal buffer, pos
        while True:
            while pos < len(buffer) and buffer[pos] in " \t\r\n":
                pos += 1
            if pos < len(buffer):
                return buffer[pos]
            buffer, pos = stream.read(chunk_size), 0
            if not buffer:
                return ""

    if peek() != "[":
        raise ValueError("expected a JSON array of transcript UTR audits")
    pos += 1
    if peek() != "]":
        while True:
            if peek() != "{":
                raise ValueError("expected a transcript object in the audit array")
            while True:
                try:
                    record, pos = decoder.raw_decode(buffer, pos)
                    break
                except json.JSONDecodeError as exc:
                    # A partial escape (backslash-u plus four digits), literal
                    # or exponent can fail near the boundary. Strings can span chunks.
                    if exc.pos + 6 < len(buffer) and not exc.msg.startswith("Unterminated string"):
                        raise
                    rest = stream.read(max(chunk_size, len(buffer) - pos))
                    if not rest:
                        raise
                    buffer, pos = buffer[pos:] + rest, 0
            yield record
            if peek() == "]":
                break
            if peek() != ",":
                raise ValueError("expected ',' or ']' after transcript object")
            pos += 1
    pos += 1
    if peek():
        raise ValueError("unexpected data after audit array")


def required_text(record, key):
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"missing or invalid {key}")
    return value


def check_projection(value, key):
    if not isinstance(value, dict) or type(value.get("length")) is not int or value["length"] < 0:
        raise ValueError(f"{key} requires a nonnegative integer length")
    reason = value.get("reason")
    if not value["length"] or reason not in (None, ""):
        required_text(value, "reason")
    if value["length"] and reason in NO_CANDIDATE:
        raise ValueError(f"{key} has retained bases but reports {reason}")
    if reason == TRIM:
        before = value.get("untrimmed_length")
        if type(before) is not int or before <= value["length"]:
            raise ValueError(f"{key} requires untrimmed_length above retained length")


def review_transcript(record):
    row = {key: required_text(record, key) for key in ("species", "gene_id", "transcript_id")}
    evidence = {key: record[key] for key in ("final_gene_id", "final_exported", "exon_path_basis") if key in record}
    row.update(kind="utr", evidence=evidence)
    if "status" in record:
        status = record["status"]
        if status not in ("unsupported_structure", "unexportable") or "utr5" in record or "utr3" in record:
            raise ValueError("unknown or inconsistent transcript status")
        if status == "unsupported_structure":
            evidence["reason"] = required_text(record, "reason")
            action = "Check transcript ownership, exon bounds and CDS/UTR containment."
        else:
            action = "Trace the selected transcript ID through the representative map and exported GFF3."
        return dict(row, issues=status, suggestion=f"{action} {REPROJECT}")

    if "annotation_basis" in record and record["annotation_basis"] != "projected_longest_per_side":
        raise ValueError("unsupported annotation_basis")
    native = record.get("native_correspondence")
    if not isinstance(native, dict) or required_text(native, "status") not in NATIVE_CHECKS:
        raise ValueError("missing or unsupported native_correspondence")
    detail = native["status"]
    coarse = required_text(record, "native_status")
    expected = detail if detail in ("missing_prediction", "mapped") else "no_unique_coding_overlap"
    if coarse != expected:
        raise ValueError("native_status contradicts native_correspondence")
    row.update(native_status=coarse, native_correspondence=detail)
    if not isinstance(native.get("candidates"), list) or not all(isinstance(c, dict) for c in native["candidates"]):
        raise ValueError("invalid native_correspondence candidates")
    if native["candidates"]:
        evidence["native_candidates"] = native["candidates"]

    candidates = record.get("candidates")
    missing, issues, checks = [], [], []
    for side in ("5", "3"):
        key = "utr" + side
        choice = record.get(key)
        check_projection(choice, key)
        if not isinstance(candidates, dict) or not isinstance(candidates.get(side), list):
            raise ValueError(f"missing or invalid candidates for {key}")
        others = []
        for donor in candidates[side]:
            check_projection(donor, key + " candidate")
            if donor["length"] > choice["length"]:
                raise ValueError(f"{key} candidate longer than the selected projection")
            if donor != choice and (not choice["length"] or donor.get("reason") == TRIM):
                others.append(donor)
        row[key + "_length"] = choice["length"]
        row[key + "_reason"] = choice.get("reason") or ""
        evidence[key] = {k: choice[k] for k in ("source", "source_gene", "source_transcript", "untrimmed_length")
                         if k in choice}
        if others:
            evidence[key]["other_candidates"] = others
        # A zero-length tie can hide a fully trimmed donor behind no_source_utr.
        reasons = {p.get("reason") for p in [choice, *others]}
        if TRIM in reasons:
            issues.append(key + "_ambiguity_trim")
            checks.append("Inspect ambiguous exonic bases from the CDS boundary outwards.")
        if not choice["length"]:
            missing.append(side + "prime")
            if reasons <= NO_CANDIDATE:
                issues.append(key + "_no_candidate")
                checks.append("Check original exon and UTR evidence. Leave unsupported ends absent.")
            elif reasons - NO_CANDIDATE - {TRIM}:
                issues.append(key + "_projection")
                checks.append("Compare donor exon paths and selected CDS boundaries.")

    if not issues:
        return None
    if missing and NATIVE_CHECKS[detail]:
        checks.append(NATIVE_CHECKS[detail])
    row["missing_ends"] = "both" if len(missing) == 2 else (missing[0] if missing else "none")
    return dict(row, issues=",".join(issues), suggestion=" ".join([*dict.fromkeys(checks), REPROJECT]))


def review_audit(stream):
    for number, record in enumerate(audit_records(stream), 1):
        try:
            row = review_transcript(record)
        except ValueError as exc:
            raise ValueError(f"audit record {number}: {exc}") from exc
        if row:
            yield row


LOCUS = re.compile(
    r"(?<![a-z0-9])(?:AT[1-5CM]G\d{5}|(?:LOC_)?Os\d{2}g\d{5,7}|LOC\d{5,}|"
    r"Solyc\d{2}g\d{6}|Glyma\.\d{2}G\d{6}|Zm\d{5}[a-z]\d{6})(?:\.\d+)?(?![a-z0-9])",
    re.IGNORECASE,
)
BARE_END = re.compile(r"\b(domain|family)\.?\s*$", re.IGNORECASE)


def decode(value):
    if re.search(r"%(?![0-9a-fA-F]{2})", value):
        raise ValueError("bad GFF3 percent escape")
    return unquote(value, errors="strict")


def attributes(field):
    result = {}
    if field == ".":
        return result
    for item in field.removesuffix(";").split(";"):
        key, separator, raw = item.partition("=")
        if not key or not separator or not raw:
            raise ValueError("expected GFF3 key=value attributes")
        # Only literal separators are syntax. A plus sign is not a space.
        result.setdefault(decode(key), []).extend(decode(part) for part in raw.split(","))
    if len(result.get("ID", [])) > 1:
        raise ValueError("multiple feature IDs")
    return result


def review_feature(fields, number):
    if len(fields) != 9 or not all(fields):
        raise ValueError("expected nine nonempty tab-separated GFF3 fields")
    seqid, _, kind, start, end, score, strand, phase, raw = fields
    if not start.isdecimal() or not end.isdecimal() or not 1 <= int(start) <= int(end):
        raise ValueError("invalid GFF3 coordinates")
    if strand not in ("+", "-", ".", "?") or phase not in ("0", "1", "2", "."):
        raise ValueError("invalid GFF3 strand or phase")
    if score != "." and not math.isfinite(float(score)):
        raise ValueError("invalid GFF3 score")
    seqid = decode(seqid)
    attrs = attributes(raw)
    for product in attrs.get("product", []):
        if not product.strip():
            raise ValueError("empty product")
        issues = []
        evidence = dict(line=number, seqid=seqid, feature_type=kind, parents=attrs.get("Parent", []))
        matches = LOCUS.findall(product)
        if matches:
            issues.append("locus_like_id")
            evidence["locus_ids"] = matches
        if ";" in product:
            issues.append("decoded_semicolon")
        ending = BARE_END.search(product)
        if ending:
            issues.append("bare_" + ending[1].lower())
        if issues:
            yield dict(kind="product", feature_id=attrs.get("ID", [""])[0], product=product,
                       issues=",".join(issues), evidence=evidence,
                       suggestion="Check the source product and supporting annotation before any manual edit.")


def review_gff(stream):
    seen = False
    for number, line in enumerate(stream, 1):
        line = line.rstrip("\r\n")
        if line.rstrip() == "##FASTA":
            break
        if line.startswith("##gff-version") and line.split()[1:] != ["3"]:
            raise ValueError(f"line {number}: expected GFF3")
        if not line.strip() or line.startswith("#"):
            continue
        try:
            yield from review_feature(line.split("\t"), number)
        except ValueError as exc:
            raise ValueError(f"line {number}: {exc}") from exc
        seen = True
    if not seen:
        raise ValueError("no GFF3 features found")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--utr-audit", type=Path, help="per-species utr_audit JSON array (.json or .json.gz)")
    parser.add_argument("--gff", "--gff3", type=Path, help="GFF3 features (.gff3 or .gff3.gz)")
    args = parser.parse_args(argv)
    if not (args.utr_audit or args.gff):
        parser.error("supply --utr-audit, --gff or both")
    print(*COLUMNS, sep="\t")
    for path, review in ((args.utr_audit, review_audit), (args.gff, review_gff)):
        if path is None:
            continue
        opener = gzip.open if path.suffix == ".gz" else open
        try:
            with opener(path, "rt", encoding="utf-8") as stream:
                for row in review(stream):
                    row["evidence"] = json.dumps(row["evidence"], ensure_ascii=False, separators=(",", ":"))
                    print(*(str(row.get(k, "")).translate(TSV_ESCAPES) for k in COLUMNS), sep="\t")
        except (OSError, EOFError, ValueError, RecursionError, zlib.error) as exc:
            parser.error(f"{path}: {exc}")


if __name__ == "__main__":
    main()
