"""Review flanks of unique terminal-origins pairs for one species without calling duplications."""

import argparse
import csv
import sys
import zlib
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

if __package__:
    from . import wgd_haplotig_qc as qc
    from . import wgd_quartet_inputs as inputs
    from . import wgd_terminal_origins as origins
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_haplotig_qc as qc
        import wgd_quartet_inputs as inputs
        import wgd_terminal_origins as origins
    finally:
        sys.path.pop(0)


ORIGIN_FIELDS = (
    "branch_id", "species", "og_id", "x", "y", "chrom_x", "chrom_y",
    "copies", "candidate_pairs", "unique", "exact",
    *origins.edges.Coverage._fields, *origins.edges.Sample._fields, "missing_genes", "reason",
    *origins.Evidence._fields,
    "witness_species", "witness_gene1", "witness_gene2",
    "anchored_species", "anchored_gene1", "anchored_gene2",
    "tested_ancestors", "ancestor_hits", "ancestor_id", "event_id",
)
QC_FIELDS = (*qc.FIELDS[len(qc.KEYS):], "min_shared")
GROUPS = ("all", "eligible", "terminal", "witnessed", "assigned", "unresolved", "ineligible")
COUNTS = ("eligible", "witness_testable", "ancestor_testable", "witnessed", "assigned")
SCORED = ("no_flank_signal", "sequence_only", "depth_discordant", "possible_haplotig")


def count(row, field):
    value = row[field]
    if not value.isascii() or not value.isdecimal():
        raise ValueError(f"{row['og_id']}: invalid {field}")
    return int(value)


def check_sample(row, copies):
    """Check the reported opportunity for the terminal test, including its first exclusion."""
    og = row["og_id"]
    size, observed, absent, focal = (count(row, key) for key in origins.edges.Coverage._fields)
    missing = row["missing_genes"].split(",") if row["missing_genes"] else []
    if (not set(missing) <= {row["x"], row["y"]} or len(set(missing)) != len(missing)
            or size != observed + absent or absent < copies - focal
            or not 2 <= focal + len(missing) <= copies):
        raise ValueError(f"{og}: inconsistent coverage or missing genes")

    samples = {}
    counts = {}
    for name in ("sister", "outside"):
        n = count(row, f"n_{name}_genes")
        taxa = row[f"{name}_species"]
        gene = row[f"{name}_gene"]
        names = [inputs.identifier(item) for item in taxa.split(",")] if taxa else []
        if (bool(n) != bool(names) or bool(n) != bool(gene) or len(names) > n
                or row["species"] in names or len(names) != len(set(names))):
            raise ValueError(f"{og}: inconsistent {name} sample")
        if gene and inputs.identifier(gene) in (row["x"], row["y"]):
            raise ValueError(f"{og}: focal gene in {name} sample")
        samples[name] = set(names)
        counts[name] = n
    sister, outside = counts["sister"], counts["outside"]
    if observed < focal + sister + outside or samples["sister"] & samples["outside"]:
        raise ValueError(f"{og}: inconsistent observed gene sample")

    # Parent resolution isn't recoverable from pairs.tsv when S is empty.
    if not observed:
        reasons = ("missing_tree",)
    elif missing:
        reasons = ("missing_copy",)
    elif not sister:
        reasons = ("unresolved_parent", "missing_sister")
    else:
        reasons = ("",) if outside else ("no_outgroup",)
    if row["reason"] not in reasons:
        raise ValueError(f"{og}: inconsistent reason")
    return samples["sister"], not missing and sister > len(samples["sister"])


def check_evidence(row, copies):
    og, reason = row["og_id"], row["reason"]
    sisters, witness_testable = check_sample(row, copies)
    for field in ("unique", "exact", *origins.Evidence._fields):
        if row[field] not in ("0", "1"):
            raise ValueError(f"{og}: invalid flag {field}")
    flags = origins.Evidence(*(row[k] == "1" for k in origins.Evidence._fields))
    if (flags.eligible != (not reason)
            or flags.unresolved != (flags.eligible and not (flags.terminal or flags.witnessed or flags.assigned))
            or flags.terminal and (reason or flags.witnessed or flags.assigned or flags.ambiguous)):
        raise ValueError(f"{og}: inconsistent terminal flags")

    if (flags.witness_testable != witness_testable
            or flags.anchor_testable and not flags.witness_testable
            or flags.witnessed and not flags.witness_testable
            or flags.anchored and not (flags.witnessed and flags.anchor_testable)
            or flags.witness_no_outgroup != (flags.witnessed and reason == "no_outgroup")):
        raise ValueError(f"{og}: inconsistent witness flags")
    for prefix, found in (("witness", flags.witnessed), ("anchored", flags.anchored)):
        sp, a, b = (row[f"{prefix}_{key}"] for key in ("species", "gene1", "gene2"))
        if found:
            if sp not in sisters or inputs.identifier(a) == inputs.identifier(b) or {a, b} & {row["x"], row["y"]}:
                raise ValueError(f"{og}: invalid {prefix} genes")
        elif sp or a or b:
            raise ValueError(f"{og}: unexpected {prefix} identifiers")

    tests, hits = count(row, "tested_ancestors"), count(row, "ancestor_hits")
    ancestor = row["ancestor_id"]
    if (hits > tests or flags.ancestor_testable != bool(tests) or flags.ambiguous != (hits > 1)
            or tests and reason in ("missing_tree", "missing_copy", "no_outgroup")
            or flags.assigned != (hits == 1) or flags.assigned != bool(ancestor)
            or flags.assigned != bool(row["event_id"])
            or (flags.all_focal or flags.both_anchors) and not flags.assigned):
        raise ValueError(f"{og}: inconsistent ancestor flags")
    if ancestor and (inputs.identifier(ancestor) == row["branch_id"] or not count(row, "event_id")):
        raise ValueError(f"{og}: invalid ancestor or event")


def read_pairs(path, species, bed):
    """Validate the selected inventory before taking its one-pair OGs."""
    inputs.identifier(species)
    rows = inputs.table(path)
    header = next(rows)
    if not set(ORIGIN_FIELDS) <= set(header) or any(not f.isprintable() or f.strip() != f for f in header):
        raise ValueError("Expected terminal origins pairs.tsv columns")
    tip, other_tips, ancestors = None, set(), set()
    selected, expected, owners = {}, {}, {}
    pairs, members = defaultdict(set), defaultdict(set)
    for values in rows:
        row = dict(zip(header, values, strict=True))
        branch = inputs.identifier(row["branch_id"])
        if inputs.identifier(row["species"]) != species:
            other_tips.add(branch)
            continue
        if tip is not None and tip != branch:
            raise ValueError(f"Multiple tip IDs for {species}")
        tip = branch
        og = inputs.identifier(row["og_id"])
        x, y = row["x"], row["y"]
        for gene, chrom in ((x, row["chrom_x"]), (y, row["chrom_y"])):
            if gene not in bed or bed[gene][0] != chrom:
                raise ValueError(f"{og}: BED gene or chromosome mismatch for {gene}")
            if owners.setdefault(gene, og) != og:
                raise ValueError(f"{og}: repeated gene across OGs: {gene}")
        pair = tuple(sorted((x, y)))
        if x == y or pair in pairs[og]:
            raise ValueError(f"{og}: identical genes or repeated physical pair")
        pairs[og].add(pair)
        members[og].update(pair)
        copies, total = count(row, "copies"), count(row, "candidate_pairs")
        if (expected.setdefault(og, (copies, total)) != (copies, total)
                or len(members[og]) > copies or len(pairs[og]) > total
                or (row["unique"] == "1") != (total == 1)
                or (row["exact"] == "1") != (total == 1 and copies == 2)):
            raise ValueError(f"{og}: inconsistent candidate counts or unique/exact flags")
        check_evidence(row, copies)
        if row["ancestor_id"]:
            ancestors.add(row["ancestor_id"])
        if total == 1:
            selected[og] = row

    if tip is None:
        raise ValueError(f"No pairs for species {species}")
    if tip in other_tips:
        raise ValueError(f"Tip {tip} also used for another species")
    if ancestors & other_tips:
        raise ValueError("A tip ID was used as an ancestor")
    for og, (_, total) in expected.items():
        if len(pairs[og]) != total:
            raise ValueError(f"{og}: incomplete candidate pairs")
    return tip, [selected[og] for og in sorted(selected)]


def summarize(stream, tip, species, rows):
    origins.write(stream, "branch_id", "species", "subset", "group", "subset_pairs", "pairs",
                  *COUNTS, "assigned_witnessed", "evaluable", "no_score", *SCORED, "median_min_shared")
    for subset in ("unique", "exact"):
        cohort = [row for row in rows if row[subset] == "1"]
        for group in GROUPS:
            if group == "all":
                members = cohort
            elif group == "ineligible":
                members = [row for row in cohort if row["eligible"] == "0"]
            else:
                members = [row for row in cohort if row[group] == "1"]
            scores = [row["min_shared"] for row in members if row["min_shared"] != "NA"]
            statuses = Counter(row["qc"] for row in members)
            origins.write(
                stream, tip, species, subset, group, len(cohort), len(members),
                *(sum(row[key] == "1" for row in members) for key in COUNTS),
                sum(row["assigned"] == row["witnessed"] == "1" for row in members),
                len(scores), statuses["insufficient_flanks"], *(statuses[s] for s in SCORED),
                median(scores) if scores else "NA",
            )


def run(pairs, species, genome, bed_path, out, depth=None):
    with inputs.new_output(out) as stage:
        intervals = {}
        bed = qc.coordinates(bed_path, species, intervals=intervals)
        for gene, (chrom, rank) in bed.items():
            inputs.identifier(gene)
            # The origins BED reader accepts a UTF-8 signature. The QC reader
            # leaves it attached to the first contig. Only contig IDs matter here.
            bed[gene] = inputs.identifier(chrom.removeprefix("\ufeff")), rank
        tip, rows = read_pairs(pairs, species, bed)
        genes = {row[key] for row in rows for key in ("x", "y")}
        try:
            libraries = qc._depth(depth, genes, bed)
        except KeyError as exc:
            raise ValueError(f"Missing depth column: {exc}") from exc
        flanks = {}
        if genes:
            try:
                flanks = qc._flanks(genome, genes, bed, intervals)
            except IndexError as exc:
                raise ValueError("Missing FASTA contig name") from exc
        elif not Path(genome).is_file():
            raise ValueError(f"Missing genome file: {genome}")

        with (stage / "pairs.tsv").open("x", encoding="utf-8") as stream:
            fields = (*ORIGIN_FIELDS, *QC_FIELDS)
            origins.write(stream, *fields)
            for row in rows:
                result = qc.classify_pair(row["x"], row["y"], bed, intervals, flanks, libraries)
                row.update(result)
                row["min_shared"] = ("NA" if result["similar_flanks"] == "NA"
                                     else min(result["left_shared"], result["right_shared"]))
                origins.write(stream, *(row[key] for key in fields))
        with (stage / "summary.tsv").open("x", encoding="utf-8") as stream:
            summarize(stream, tip, species, rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", required=True, type=Path, help="original terminal origins pairs.tsv")
    parser.add_argument("--species", required=True)
    parser.add_argument("--genome", required=True, type=Path, help="matching assembly FASTA, optionally .gz")
    parser.add_argument("--bed", required=True, type=Path, help="matching species BED")
    parser.add_argument("--depth", type=Path, help="library, gene_id and relative_depth TSV")
    parser.add_argument("--out", required=True, type=Path, help="new directory for pairs.tsv and summary.tsv")
    args = parser.parse_args(argv)
    try:
        run(args.pairs, args.species, args.genome, args.bed, args.out, args.depth)
    except (OSError, ValueError, csv.Error, EOFError, zlib.error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
