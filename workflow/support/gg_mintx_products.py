"""Check the complete coding set and expose it to GeneGalleon refinement."""

import csv
import hashlib
import re
from collections import Counter, defaultdict
from itertools import zip_longest
from pathlib import Path

from gg_mintx_aioi import digest, open_text, read_json


def fasta_sequences(path):
    """Keep at most one record in memory, including for strand checks."""
    name, sequence = None, bytearray()
    with open_text(path) as stream:
        for line in stream:
            if line.startswith(">"):
                if name is not None:
                    yield name, sequence
                fields = line[1:].split()
                if not fields:
                    raise ValueError(f"Missing FASTA ID in {path}")
                name, sequence = fields[0], bytearray()
            elif line.strip():
                if name is None:
                    raise ValueError(f"Missing FASTA header in {path}")
                sequence.extend(line.strip().upper().encode("ascii"))
    if name is None:
        raise ValueError(f"Empty FASTA: {path}")
    yield name, sequence


def fasta_digests(path):
    for name, sequence in fasta_sequences(path):
        yield name, len(sequence), hashlib.sha256(sequence).digest()


def table(path, required):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)) or not set(required) <= set(columns):
            raise ValueError(f"Invalid columns: {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Incomplete row in {path}")
            yield row


def check_coding_sequences(reference, calls):
    """Compute expected products directly from the catalog, one transcript at a time."""
    from Bio.Data.CodonTable import TranslationError
    from Bio.Seq import reverse_complement, translate

    expected = {}
    seen = set()
    for transcript, sequence in fasta_sequences(reference):
        if not sequence or transcript in seen or transcript not in calls:
            raise ValueError(f"Unexpected or duplicate catalog transcript: {transcript}")
        seen.add(transcript)
        call = calls[transcript]
        if not call:
            continue
        product, strand, start, end = call
        if strand not in ("+", "-") or not 0 <= start < end <= len(sequence) or (end - start) % 3:
            raise ValueError(f"Invalid coding interval: {transcript}")
        cdna = {hashlib.sha256(sequence).digest()}
        coding = sequence[start:end].decode()
        if strand == "-":
            cdna.add(hashlib.sha256(reverse_complement(sequence.decode()).encode()).digest())
            coding = reverse_complement(coding)
        if not re.fullmatch("[ACGT]+", coding):
            raise ValueError(f"Ambiguous coding sequence: {transcript}")
        try:
            protein = translate(coding, table=1, cds=True)
        except TranslationError as error:
            raise ValueError(f"Invalid complete coding sequence: {transcript}") from error
        expected[product] = {"cdna": cdna, "cds": {hashlib.sha256(coding.encode()).digest()},
                             "proteins": {hashlib.sha256(protein.encode()).digest()}}
    if seen != calls.keys():
        raise ValueError("Product mapping does not cover the catalog")
    return expected


def export(models, species, reference, measured_groups=None, *, verify_only=False):
    """Validate native products, then write or compare the two refinement inputs."""
    counts = read_json(models / "counts.json")
    hashes = counts.get("sha256")
    products = {"mapping.tsv", "groups.tsv"} | {
        f"{group}.{kind}.fa" for group in ("isoforms", "representatives") for kind in ("cds", "cdna", "proteins")
    }
    if (counts.get("prefix") != species
            or counts.get("sample_summary_sha256") != digest(reference.parents[1] / "summary.json")
            or not isinstance(hashes, dict) or not products <= hashes.keys()):
        raise ValueError("Missing or inconsistent MinTx product provenance")
    for name, checksum in hashes.items():
        if Path(name).name != name or digest(models / name) != checksum:
            raise ValueError(f"Native product digest mismatch: {name}")

    members, selected, calls = {}, {}, {}
    totals = Counter()
    sizes = defaultdict(Counter)
    final_ids, baselines = {}, set()
    columns = ("product_id", "transcript", "group", "strand", "start", "end",
               "baseline_representative", "final_representative", "status", "partial_id")
    for row in table(models / "mapping.tsv", columns):
        status = row["status"]
        product, group, transcript = row["product_id"], row["group"], row["transcript"]
        final = row["final_representative"]
        if (transcript in calls or not re.fullmatch(r"[A-Za-z0-9_.-]+", group)
                or row["baseline_representative"] != group or final_ids.setdefault(group, final) != final):
            raise ValueError(f"Inconsistent transcript group: {row}")
        calls[transcript] = None
        if transcript == group:
            baselines.add(group)
        totals[status] += 1
        sizes[group]["members"] += 1
        identifier = f"{species}_{transcript}"
        partial = status == "partial_nonselected"
        if row["partial_id"] != (identifier if partial else "."):
            raise ValueError(f"Invalid partial identifier: {row}")
        if partial or status == "uncalled_nonselected":
            if product != "." or (not partial and any(row[k] != "." for k in ("strand", "start", "end"))):
                raise ValueError(f"Unexpected noncoding product: {row}")
            sizes[group]["partial"] += int(partial)
            continue
        if (status not in ("selected", "complete_nonselected") or product != identifier
                or (transcript == final) != (status == "selected")):
            raise ValueError(f"Invalid coding product: {row}")
        sizes[group]["complete"] += 1
        members[product] = group
        # MinTx reports one-based, inclusive coordinates on the original transcript.
        calls[transcript] = product, row["strand"], int(row["start"]) - 1, int(row["end"])
        if status == "selected":
            selected[group] = product, transcript
    if not selected or set(members.values()) != selected.keys():
        raise ValueError("Expected one selected representative per complete group")
    groups = set()
    replacements = 0
    for row in table(models / "groups.tsv", ("group", "baseline_representative", "final_representative",
                                            "product_id", "reason", "members", "complete", "partial")):
        group = row["group"]
        if group in groups or group not in sizes or any(
            int(row[key]) != sizes[group][key] for key in ("members", "complete", "partial")
        ):
            raise ValueError(f"Inconsistent group counts for {group}")
        product, final = selected.get(group, (".", "."))
        replacement = final not in (group, ".")
        if (row["baseline_representative"] != group or group not in baselines
                or (row["product_id"], row["final_representative"]) != (product, final)
                or final_ids[group] != final or (row["reason"] == "alternate_complete") != replacement
                or (calls[group] and final != group)):
            raise ValueError(f"Inconsistent representative of {group}")
        replacements += replacement
        groups.add(group)
    if groups != sizes.keys() or (measured_groups is not None and groups != measured_groups):
        raise ValueError("Group membership differs between products and quantification")
    expected_counts = {"groups": len(groups), "isoforms": len(members), "exported": len(selected),
                       "replacements": replacements, "partial_predictions": totals["partial_nonselected"]}
    for key, expected_count in expected_counts.items():
        if type(counts.get(key)) is not int or counts[key] != expected_count:
            raise ValueError(f"Missing or inconsistent {key} in counts.json")

    sequences = check_coding_sequences(reference, calls)
    for kind in ("cds", "cdna", "proteins"):
        expected = set(members)
        representatives = {}
        for name, sequence in fasta_sequences(models / f"isoforms.{kind}.fa"):
            checksum = hashlib.sha256(sequence).digest()
            if not sequence or name not in expected:
                raise ValueError(f"Empty, duplicate or unknown {kind} isoform: {name}")
            if checksum not in sequences[name][kind]:
                raise ValueError(f"Catalog coding prediction differs from {kind} isoform: {name}")
            expected.remove(name)
            if name == selected[members[name]][0]:
                representatives[name] = checksum
        if expected:
            raise ValueError(f"Missing {kind} isoform: {min(expected)}")
        for name, size, checksum in fasta_digests(models / f"representatives.{kind}.fa"):
            if not size or representatives.pop(name, None) != checksum:
                raise ValueError(f"Invalid selected {kind} record: {name}")
        if representatives:
            raise ValueError(f"Missing {kind} representative: {min(representatives)}")

    def mapping():
        yield "transcript_id\tgene_id\tbaseline\n"
        for product, group in members.items():
            yield f"{product}\t{species}_{group}\t{int(product == selected[group][0])}\n"

    inputs = ("species\tcds\ttranscript_gene_map\ttranscript\tgenetic_code\n",
              f"{species}\tisoforms.cds.fa\ttranscript_gene_map.tsv\tisoforms.cdna.fa\t1\n")
    generated = {}
    for name, lines in (("transcript_gene_map.tsv", mapping()), ("inputs.tsv", inputs)):
        if verify_only:
            with (models / name).open() as stream:
                if any(actual != expected for actual, expected in zip_longest(stream, lines)):
                    raise ValueError(f"Refinement input differs from native products: {name}")
            continue
        checksum = hashlib.sha256()
        with (models / name).open("xb") as stream:
            for line in lines:
                data = line.encode()
                checksum.update(data)
                stream.write(data)
        generated[name] = checksum.hexdigest()
    return generated
