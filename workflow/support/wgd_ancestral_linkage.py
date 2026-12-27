"""Discover ancestral linkage with training OGs and test it on held-out locations."""

import argparse
import hashlib
import json
import math
import random
import sys
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path
from typing import NamedTuple, Optional


def is_train(og):
    return hashlib.sha256(og.encode()).digest()[0] < 128


def identifier(value):
    if (
        value in {"", ".", ".."}
        or not value.isprintable()
        # ASCII space is the only whitespace that isprintable() allows.
        or " " in value
        or "," in value
        or "/" in value
        or "\\" in value
        or '"' in value
    ):
        raise ValueError(f"invalid identifier {value!r}")
    return value


def names(cell):
    return [identifier(part.strip(" ")) for part in cell.split(",")]


def table(path):
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if "" in header or len(set(header)) != len(header):
            raise ValueError(f"{path}: empty or duplicate column")
        yield header
        for number, line in enumerate(handle, 2):
            row = line.rstrip("\n").split("\t")
            if len(row) != len(header):
                raise ValueError(f"{path}:{number}: wrong column count")
            yield row


def read_members(path):
    rows = table(path)
    label, *species = next(rows)
    if label != "Orthogroup" or not species:
        raise ValueError("expected Orthogroup followed by species columns")
    members = {identifier(s): {} for s in species}
    multiple = {s: set() for s in species}
    seen = set()
    train = set()
    for og, *cells in rows:
        if identifier(og) in seen:
            raise ValueError(f"duplicate OG {og}")
        seen.add(og)
        if is_train(og):
            train.add(og)
        for s, cell in zip(species, cells, strict=True):
            if not cell:
                continue
            genes = names(cell)
            if len(genes) > 1:
                multiple[s].add(og)
            for gene in genes:
                if gene in members[s]:
                    raise ValueError(f"{s}: repeated gene {gene} in members")
                members[s][gene] = og
    return members, multiple, train


def read_branches(path, species):
    rows = table(path)
    header = next(rows)
    bid, taxa = (header.index(key) for key in ("branch_id", "descendant_taxa"))
    branches = {}
    for row in rows:
        branch = identifier(row[bid])
        items = names(row[taxa])
        group = set(items)
        if branch in branches or len(items) != len(group) or not group <= species:
            raise ValueError(f"{branch}: duplicate branch or duplicate/unknown taxon")
        for other in branches.values():
            if group == other or (group & other and not (group < other or other < group)):
                raise ValueError(f"{branch}: repeated or crossing clade")
        branches[branch] = group
    return branches


def daughters(group, branches):
    below = {b: g for b, g in branches.items() if g < group}
    return sorted(b for b, g in below.items() if not any(g < h for h in below.values()))


class Gene(NamedTuple):
    start: int
    end: int
    og: str
    name: str


class Block(NamedTuple):
    chrom: str
    start: int
    end: int
    region: int
    anchors: int


def inside(index, block):
    genes = index.get(block.chrom, [])
    for i in range(bisect_left(genes, (block.start,)), bisect_left(genes, (block.end,))):
        if genes[i].end <= block.end:
            yield genes[i]


@dataclass
class Genome:
    train: dict = field(default_factory=lambda: defaultdict(list))
    test: dict = field(default_factory=lambda: defaultdict(list))
    placed: set = field(default_factory=set)
    windows: list = field(default_factory=list)
    train_region: dict = field(default_factory=dict)
    test_region: dict = field(default_factory=dict)


def genome(path, members, multiple, train, args):
    data = Genome()
    seen, contigs = set(), set()
    previous, last = None, -1
    with path.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4 or not all(x.isascii() and x.isdecimal() for x in fields[1:3]):
                raise ValueError(f"{path}:{number}: expected BED with integer coordinates")
            chrom, name = identifier(fields[0]), identifier(fields[3])
            start, end = map(int, fields[1:3])
            unsorted = start < last if chrom == previous else chrom in contigs
            if end <= start or unsorted:
                raise ValueError(f"{path}:{number}: invalid or unsorted interval")
            previous, last = chrom, start
            contigs.add(chrom)
            if name in seen:
                raise ValueError(f"{path}: repeated BED gene {name}")
            seen.add(name)
            og = members.get(name)
            if og is None:
                continue
            gene = Gene(start, end, og, name)
            if og in train:
                data.train[chrom].append(gene)
            else:
                data.test[chrom].append(gene)
                data.placed.add(og)
                if og not in multiple:
                    data.test_region[og] = None  # Includes background outside all windows.

    # Build a potential reference once per species. Never measure gaps in test genes.
    for chrom, genes in data.train.items():
        unique = []
        for gene in genes:
            if gene.og not in multiple and (not unique or gene.start >= unique[-1].end):
                unique.append(gene)
        n = len(unique)
        if n < args.min_anchors:
            continue
        count = min(math.ceil(n / args.window), n // args.min_anchors)
        for i in range(count):
            part = unique[i * n // count : (i + 1) * n // count]
            rid = len(data.windows) + 1
            block = Block(chrom, part[0].start, part[-1].end, rid, len(part))
            data.windows.append(block)
            data.train_region.update((g.og, rid) for g in part)
            for g in inside(data.test, block):
                if g.og not in multiple:
                    data.test_region[g.og] = rid
    return data


def disjoint(candidates):
    """Weighted interval scheduling, maximizing distinct anchors within blocks."""
    candidates.sort(key=lambda b: b.end)
    ends = [b.end for b in candidates]
    scores, back = [0], []
    for i, block in enumerate(candidates):
        j = bisect_right(ends, block.start, 0, i)
        score = scores[j] + block.anchors
        back.append(j if score > scores[i] else None)
        scores.append(max(score, scores[i]))
    i = len(candidates)
    while i:
        j = back[i - 1]
        if j is None:
            i -= 1
        else:
            yield candidates[i - 1]
            i = j


def project(reference, descendant, args):
    """Runs of nearby training anchors, irrespective of orientation or copy phase."""
    for chrom, genes in descendant.train.items():
        positions = defaultdict(list)
        for i, gene in enumerate(genes):
            rid = reference.train_region.get(gene.og)
            if rid is not None:
                positions[rid].append(i)
        candidates = []
        for rid, indices in positions.items():
            first = 0
            for k, i in enumerate(indices, 1):
                if k < len(indices) and indices[k] - i <= args.max_gap + 1:
                    continue
                if k - first >= args.min_anchors:
                    run = [genes[j] for j in indices[first:k]]
                    anchors = len({g.og for g in run})
                    if anchors >= args.min_anchors:
                        candidates.append(
                            Block(chrom, run[0].start, max(g.end for g in run), rid, anchors)
                        )
                first = k
        yield from disjoint(candidates)


def upper_tail(n, hits, draws, found):
    """P[X >= found] sampling draws of n OGs without replacement."""
    if draws in (0, n) or hits in (0, n):
        return None
    total = sum(
        math.comb(hits, k) * math.comb(n - hits, draws - k)
        for k in range(found, min(hits, draws) + 1)
    )
    return total / math.comb(n, draws)


def relocated(reference, seed):
    locations = reference.test_region
    if seed is None:
        return locations
    ogs = sorted(locations)
    slots = [locations[og] for og in ogs]
    random.Random(seed).shuffle(slots)
    return dict(zip(ogs, slots, strict=True))


def write(handle, *values):
    handle.write("\t".join("NA" if v is None else str(v) for v in values) + "\n")


class Evidence(NamedTuple):
    population: int
    covered: int
    draws: int
    hits: int
    expected: Optional[float]
    p: Optional[float]
    multi_species: int
    split_species: int


class BranchMetrics(NamedTuple):
    shared_regions: int = 0
    tested_regions: int = 0
    split_regions: int = 0
    test_ogs: int = 0
    hit_ogs: int = 0
    best_region: Optional[int] = None
    p: Optional[float] = None


def evaluate(branch, window, sides, genomes, outgroup, targets, population, linkage, regions):
    """Pool each OG once per daughter, retaining individual genes for the linkage table."""
    reference = genomes[outgroup]
    rid = window.region
    details, stats = [], []
    all_draws, all_hits = set(), set()
    multi_interval = [set(), set()]
    shared = all(sides)
    for side, predictions in enumerate(sides):
        covered, draws, hits = set(), set(), set()
        multi = split = 0
        for species, blocks in predictions.items():
            data = genomes[species]
            draws.update(data.placed.intersection(targets))
            per_block = []
            for block in blocks:
                copy = f"{block.chrom}:{block.start}-{block.end}"
                matched = set()
                if shared:
                    for g in inside(data.train, block):
                        if reference.train_region.get(g.og) == rid:
                            write(linkage, branch, rid, species, copy, g.og, g.name, "train")
                for g in inside(data.test, block):
                    if g.og in reference.test_region:
                        covered.add(g.og)
                    if g.og in targets:
                        matched.add(g.og)
                        if shared:
                            write(linkage, branch, rid, species, copy, g.og, g.name, "test")
                hits.update(matched)
                per_block.append(matched)
                details.append((species, copy, block.anchors, len(matched)))
            multi += len(blocks) >= 2
            counts = Counter(og for block in per_block for og in block)
            # Require distinct intervals within one species before pooling across the daughter.
            multi_interval[side].update(og for og, count in counts.items() if count >= 2)
            split += sum(any(counts[og] == 1 for og in block) for block in per_block) >= 2
        n = population(frozenset(predictions))
        k, m, x = len(covered), len(draws), len(hits)
        p = upper_tail(n, k, m, x)
        stats.append(Evidence(n, k, m, x, k * m / n if n else None, p, multi, split))
        all_draws.update(draws)
        all_hits.update(hits)
    joint = None
    if not shared:
        status = "no_shared_prediction"
    elif not all(s.draws for s in stats):
        status = "missing_test_markers"
    elif any(s.p is None for s in stats):
        status = "constant_coverage"
    else:
        status = "tested"
        joint = max(s.p for s in stats)
    write(
        regions,
        branch,
        rid,
        status,
        outgroup,
        window.chrom,
        window.start,
        window.end,
        window.anchors,
        json.dumps(details, separators=(",", ":")),
        *stats[0],
        *stats[1],
        joint,
        len(multi_interval[0]),
        len(multi_interval[1]),
        len(multi_interval[0] & multi_interval[1]),
    )
    return joint, len(all_draws), len(all_hits), all(s.split_species for s in stats)


def analyze_regions(args, branch, groups, genomes, outgroup, regions, linkage):
    ref = genomes[outgroup]
    predictions = defaultdict(lambda: [defaultdict(list), defaultdict(list)])
    for i, daughter in enumerate(groups):
        for species in sorted(daughter):
            for block in project(ref, genomes[species], args):
                predictions[block.region][i][species].append(block)

    # One common reassignment for the whole clade preserves dependence.
    locations = defaultdict(set)
    for og, rid in relocated(ref, args.shuffle_seed).items():
        locations[rid].add(og)

    @cache
    def population(species):
        placed = set().union(*(genomes[s].placed for s in species))
        return len(ref.test_region.keys() & placed)

    shared = tested = split = draws = hits = 0
    best_region = p = None
    for window in ref.windows:
        sides = predictions[window.region]
        targets = locations[window.region]
        joint, m, x, both_split = evaluate(
            branch, window, sides, genomes, outgroup, targets, population, linkage, regions
        )
        if all(sides):
            shared += 1
            split += both_split
            draws += m
            hits += x
        if joint is not None:
            tested += 1
            if p is None or joint < p:
                p, best_region = joint, window.region
    if tested:
        status = "tested"
        p = min(1.0, p * shared)
    elif not shared:
        status = "no_shared_prediction"
    else:
        status = "unidentifiable"
    return status, BranchMetrics(shared, tested, split, draws, hits, best_region, p)


def analyze(args, branches, genomes, summary, regions, linkage):
    write(linkage, "branch_id", "region_id", "species", "copy_id", "og_id", "gene_id", "role")
    write(
        regions,
        "branch_id",
        "region_id",
        "status",
        "outgroup",
        "chrom",
        "start",
        "end",
        "anchors",
        "intervals",
        *(f"{side}_{k}" for side in "ab" for k in Evidence._fields),
        "p",
        "a_multi_interval_ogs",
        "b_multi_interval_ogs",
        "paired_2x2_ogs",
    )
    write(
        summary,
        "branch_id",
        "status",
        "daughter_a",
        "daughter_b",
        "outgroup",
        "missing_beds",
        *BranchMetrics._fields,
        "shuffle_seed",
        "panel_p",
    )

    @cache
    def support(outgroup, species):
        # Cache compact scores only. Each ordered pair is ranked at most once.
        best = {}
        for block in project(genomes[outgroup], genomes[species], args):
            best[block.region] = max(best.get(block.region, 0), block.anchors)
        return best

    def score(outgroup, groups):
        maxima = []
        for group in groups:
            best = Counter()
            for species in group:
                best |= Counter(support(outgroup, species))
            maxima.append(best)
        weights = (maxima[0] & maxima[1]).values()
        # Break ties in total support in favor of longer coherent segments.
        return sum(weights), sum(w * w for w in weights)

    missing = ",".join(sorted(s for s, data in genomes.items() if data is None))
    active = {s for s, data in genomes.items() if data and data.train}
    for branch, group in branches.items():
        children = daughters(group, branches)
        groups = [branches[b] for b in children]
        candidates = sorted(s for s in active - group if genomes[s].windows)
        reference_id = None
        metrics = BranchMetrics()
        if len(group) == 1:
            status = "terminal"
        elif len(groups) != 2 or groups[0] | groups[1] != group:
            status = "unresolved_daughters"
        elif not all(g & active for g in groups):
            status = "missing_daughter_train"
        elif not candidates:
            status = "no_usable_outgroup"
        else:
            available = [g & active for g in groups]
            reference_id = max(candidates, key=lambda s: score(s, available))
            status, metrics = analyze_regions(
                args, branch, available, genomes, reference_id, regions, linkage
            )
        a, b = children if len(children) == 2 else (None, None)
        # The input panel includes all non-root branches, even untestable ones.
        panel_p = min(1.0, metrics.p * len(branches)) if metrics.p is not None else None
        write(summary, branch, status, a, b, reference_id, missing, *metrics, args.shuffle_seed, panel_p)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    if sys.version_info < (3, 10):
        parser.error("requires Python 3.10 or newer")
    parser.add_argument("--branches", required=True, type=Path, help="hierarchy_branches.tsv")
    parser.add_argument("--members", required=True, type=Path, help="MCL_Orthogroups.tsv")
    parser.add_argument("--bed-dir", required=True, type=Path, help="sorted SPECIES.bed files")
    parser.add_argument("--out", required=True, type=Path, help="new output directory")
    parser.add_argument("--window", type=int, default=24, help="target training OGs per window")
    parser.add_argument("--min-anchors", type=int, default=3, help="minimum distinct training OGs")
    parser.add_argument("--max-gap", type=int, default=8, help="intervening training genes allowed")
    parser.add_argument("--shuffle-seed", type=int, help="relocate held-out outgroup markers")
    args = parser.parse_args(argv)
    if not 2 <= args.min_anchors <= args.window or args.max_gap < 0:
        parser.error("require 2 <= min-anchors <= window and nonnegative max-gap")
    try:
        if not args.bed_dir.is_dir():
            raise ValueError(f"missing BED directory {args.bed_dir}")
        members, multiple, train = read_members(args.members)
        branches = read_branches(args.branches, members.keys())
        genomes = {}
        for s in sorted(members):
            path = args.bed_dir / f"{s}.bed"
            genomes[s] = (
                genome(path, members.pop(s), multiple[s], train, args) if path.exists() else None
            )
        args.out.mkdir(parents=True)
        with (
            (args.out / "branches.tsv").open("w", encoding="utf-8") as summary,
            (args.out / "regions.tsv").open("w", encoding="utf-8") as regions,
            (args.out / "linkage.tsv").open("w", encoding="utf-8") as linkage,
        ):
            analyze(args, branches, genomes, summary, regions, linkage)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
