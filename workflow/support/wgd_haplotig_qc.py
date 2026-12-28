"""Flag similar flanks and optional half depth without modifying the WGD screen."""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

try:
    from wgd_cross_synteny import coordinates
    from wgd_evidence import number, read_table
except ImportError:
    from .wgd_cross_synteny import coordinates
    from .wgd_evidence import number, read_table


FLANK = 5000
K = 21
MIN_WORDS = 1000
MIN_SHARED = .30
KEYS = ("species_event_id", "branch_id", "species", "family_id", "gene_a", "gene_b")
FIELDS = (*KEYS, "orientation", "left_shared", "right_shared", "similar_flanks",
          "libraries", "both_half_depth", "qc")
COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")


def _words(sequence):
    return {sequence[i:i+K] for match in re.finditer(b"[ACGT]+", sequence)
            for i in range(match.start(), match.end() - K + 1)}


def _compare(a, b):
    """Compare both orientations, excluding gene bodies and non-ACGT windows."""
    left, right = map(_words, a)
    first, last = map(_words, b)
    if min(map(len, (left, right, first, last))) < MIN_WORDS:
        return "NA", "NA", "NA", "NA"

    def shared(x, y):
        return len(x & y) / min(len(x), len(y))

    forward = shared(left, first), shared(right, last)
    reverse = (shared(left, _words(b[1].translate(COMPLEMENT)[::-1])),
               shared(right, _words(b[0].translate(COMPLEMENT)[::-1])))
    strand, (x, y) = max((("+", forward), ("-", reverse)), key=lambda row: min(row[1]))
    return strand, x, y, int(min(x, y) >= MIN_SHARED)


def _flanks(genome, genes, bed, intervals):
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    requested = defaultdict(list)
    for gene in genes:
        requested[bed[gene][0]].append(gene)
    flanks = {}
    seen = set()
    opener = gzip.open if Path(genome).suffix == ".gz" else open
    with opener(genome, "rt", encoding="ascii") as stream:
        for title, seq in SimpleFastaParser(stream):
            contig = title.split()[0]
            if contig not in requested:
                continue
            if contig in seen:
                raise ValueError(f"Duplicate reference contig: {contig}")
            seen.add(contig)
            for gene in requested[contig]:
                start, end = intervals[gene]
                if end > len(seq):
                    raise ValueError(f"BED locus outside reference: {gene}")
                flanks[gene] = (seq[max(0, start-FLANK):start].upper().encode("ascii"),
                                seq[end:end+FLANK].upper().encode("ascii"))
    if requested.keys() - seen:
        raise ValueError(f"Missing reference contig: {min(requested.keys() - seen)}")
    return flanks


def _depth(path, genes, bed):
    libraries = defaultdict(dict)
    if path is not None:
        for r in read_table(path):
            lib, gene = r["library"], r["gene_id"]
            value = number(r["relative_depth"])
            if not lib.strip() or gene not in bed or gene in libraries[lib] or value is None:
                raise ValueError(f"Invalid or duplicate depth for {lib}/{gene}")
            libraries[lib][gene] = value
        if not libraries or any(genes - row.keys() for row in libraries.values()):
            raise ValueError("Depth table must cover all tested loci in every library")
    return libraries


def classify_pair(a, b, bed, intervals, flanks, libraries):
    """Return sequence and optional depth diagnostics for two prepared loci."""
    sa, ea = intervals[a]
    sb, eb = intervals[b]
    # Do not compare any shared reference sequence with itself.
    if bed[a][0] == bed[b][0] and max(sa, sb) - min(ea, eb) < 2 * FLANK:
        orientation, left, right, similar = ("NA",) * 4
    else:
        orientation, left, right, similar = _compare(flanks[a], flanks[b])
    half = int(all(.3 <= lib[g] <= .7 for lib in libraries.values() for g in (a, b))) if libraries else "NA"
    if similar == "NA":
        status = "insufficient_flanks"
    elif similar == 0:
        status = "no_flank_signal"
    elif half == "NA":
        status = "sequence_only"
    else:
        status = "possible_haplotig" if half else "depth_discordant"
    return dict(orientation=orientation, left_shared=left, right_shared=right, similar_flanks=similar,
                libraries=len(libraries), both_half_depth=half, qc=status)


def audit(pairs, species, genome, bed_path, depth=None):
    """Inspect replicated pairs for one species. Preserve the branch and family identity."""
    intervals = {}
    bed = coordinates(bed_path, species, intervals=intervals)
    selected, genes = [], set()
    with Path(pairs).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = reader.fieldnames or []
        if not {*KEYS, "replicated_node"}.issubset(fields) or len(fields) != len(set(fields)):
            raise ValueError("Expected a self_tree_pairs.tsv table")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError("Malformed pair row")
            if row["species"] != species:
                continue
            a, b = row["gene_a"], row["gene_b"]
            if a == b or a not in bed or b not in bed or row["replicated_node"] not in {"0", "1"}:
                raise ValueError(f"Invalid pair or BED mismatch: {a}, {b}")
            if row["replicated_node"] == "1":
                selected.append({k: row[k] for k in KEYS})
                genes.update((a, b))
    libraries = _depth(depth, genes, bed)
    flanks = _flanks(genome, genes, bed, intervals) if genes else {}
    for row in selected:
        yield dict(row, **classify_pair(row["gene_a"], row["gene_b"], bed, intervals, flanks, libraries))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("pairs", "genome", "bed", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--species", required=True)
    parser.add_argument("--depth", type=Path, help="TSV with library, gene_id and relative_depth")
    args = parser.parse_args()
    rows = list(audit(args.pairs, args.species, args.genome, args.bed, args.depth))
    with args.output.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
