"""Test copy phase across conserved self-synteny blocks on ancestral WGD branches."""

import argparse
import csv
import gzip
import math
import re
from bisect import bisect_left, insort
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from pathlib import Path, PurePosixPath
from zipfile import BadZipFile, ZipFile

from Bio.Phylo.NewickIO import NewickError, Parser

if __package__:
    from . import wgd_dispersion as dispersion
    from .wgd_cross_synteny import PAIR_FIELDS
else:
    import wgd_dispersion as dispersion
    from wgd_cross_synteny import PAIR_FIELDS


def _direct(path, records):
    lookup = {(r["species_event_id"], r["branch_id"]): c for c, r in records.items()}
    genomes = defaultdict(dict)
    for row in dispersion._table(path, {"species_event_id", "branch_id", "species", "p"}):
        key = row["species_event_id"], row["branch_id"]
        clade = lookup.get(key)
        sp = row["species"]
        if not clade or sp not in clade or sp in genomes[clade]:
            raise ValueError(f"Mismatched or duplicate genome for {key} in {sp}")
        p = dispersion._probability(row["p"])
        if p is None:
            raise ValueError(f"Missing genome probability for {key} in {sp}")
        genomes[clade][sp] = p
    return {c: min(1., len(c) * min(genomes[c].values(), default=1.)) for c in records}


def _membership(path, tips):
    genes, families = {}, set()
    for row in dispersion._table(path, tips, allowed=tips | {"Orthogroup", "family_id"}):
        if ("Orthogroup" in row) == ("family_id" in row):
            raise ValueError("Expected one family ID column in membership")
        og = dispersion._identifier(row.get("Orthogroup", row.get("family_id")))
        if og in families or "," in og:
            raise ValueError(f"Duplicate or invalid family: {og}")
        families.add(og)
        for sp in tips:
            if not row[sp].strip():
                continue
            copies = row[sp].split(",")
            record = og, sp, len(copies) == 1
            for raw in copies:
                gene = raw.strip()
                if not gene.startswith(sp + "_") or gene == sp + "_" or gene in genes:
                    raise ValueError(f"Invalid or duplicate gene in {og} for {sp}: {gene}")
                genes[gene] = record
    if not families:
        raise ValueError("Empty membership table")
    return genes, families


def _bed(path, sp, genes):
    bed = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for line, row in enumerate(csv.reader(stream, delimiter="\t", strict=True), 1):
            if not row or row[0].startswith("#"):
                continue
            if len(row) != 6:
                raise ValueError(f"Expected six BED columns in {path} at line {line}")
            chrom, start, end, gene, _, _ = row
            start, end = int(start), int(end)
            if (not chrom or not 0 <= start < end or gene in bed or not gene.startswith(sp + "_")
                    or gene == sp + "_" or (gene in genes and genes[gene][1] != sp)):
                raise ValueError(f"Invalid or duplicate BED locus in {path}: {gene}")
            bed[gene] = chrom, start, end
    return bed


def _groups(path, bed):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as stream:
        number, pairs = 0, []
        for line in stream:
            line = line.strip()
            if line == "###":
                if pairs:
                    yield number, pairs
                number, pairs = number + 1, []
            elif line and not line.startswith("#"):
                fields = line.split()
                if len(fields) != 3 or not number or fields[0] not in bed or fields[1] not in bed:
                    raise ValueError(f"Invalid anchor or missing BED locus in {path}: {line}")
                pairs.append((fields[0], fields[1]))
        if pairs:
            yield number, pairs


@dataclass
class Block:
    number: int
    arms: tuple
    pairs: dict


def _arms(links, bed):
    spans = []
    for side in (0, 1):
        loci = [bed[pair[side]] for pair in links]
        chrom = loci[0][0]
        if any(c != chrom for c, _, _ in loci):
            return None
        spans.append((chrom, min(x for _, x, _ in loci), max(y for _, _, y in loci)))
    first, second = sorted(spans)
    if first[0] == second[0] and first[2] > second[1]:
        return None
    return first, second


class Genome:
    """Index blocks by duplicate family and unanchored singletons by BED position."""

    def __init__(self, bed, groups, genes):
        self.blocks = {}
        self.index = defaultdict(list)
        self.excluded = self.ambiguous = 0
        anchored = set()
        for number, links in groups:
            anchored.update(genes[g][0] for pair in links for g in pair if g in genes)
            arms = _arms(links, bed)
            if arms is None:
                self.excluded += 1
                continue
            candidates = defaultdict(set)
            for a, b in links:
                if a in genes and b in genes and genes[a][0] == genes[b][0]:
                    candidates[genes[a][0]].add((a, b) if bed[a] < bed[b] else (b, a))
            pairs = {og: next(iter(hits)) for og, hits in candidates.items() if len(hits) == 1}
            self.ambiguous += len(candidates) - len(pairs)
            if not pairs:
                self.excluded += 1
                continue
            self.blocks[number] = Block(number, arms, pairs)
            for og in pairs:
                self.index[og].append(number)
        self.singletons = sorted((*pos, genes[g][0]) for g, pos in bed.items()
                                 if g in genes and genes[g][2] and genes[g][0] not in anchored)

    def markers(self, block):
        result = {}
        for side, (chrom, start, end) in enumerate(block.arms):
            lo = bisect_left(self.singletons, (chrom, start))
            hi = bisect_left(self.singletons, (chrom, end))
            for _, _, stop, og in self.singletons[lo:hi]:
                if stop <= end:
                    result[og] = side
        return result


def _genomes(path, tips, genes):
    result = {}
    fields = set(PAIR_FIELDS)
    for row in dispersion._table(path, fields, allowed=fields):
        sp = row["species_a"]
        bed = (path.parent / row["bed_a"]).resolve()
        if (sp != row["species_b"] or sp not in tips or sp in result
                or bed != (path.parent / row["bed_b"]).resolve()):
            raise ValueError(f"Expected one self comparison with one BED per species: {sp}")
        loci = _bed(bed, sp, genes)
        result[sp] = Genome(loci, _groups(path.parent / row["anchors"], loci), genes)
    return result


def _overlaps(used, arm):
    chrom, start, end = arm
    i = bisect_left(used, (chrom, start))
    return ((i > 0 and used[i-1][0] == chrom and used[i-1][2] > start)
            or (i < len(used) and used[i][0] == chrom and used[i][1] < end))


@dataclass
class Region:
    a: Block
    b: Block
    sister: int
    calls: dict


def _select(a, b, sister, requests):
    """Greedy disjoint matching using only shared self-anchor potential."""
    potential = Counter()
    for og in a.index.keys() & b.index.keys():
        potential.update(product(a.index[og], b.index[og]))
    used_a, used_b, used_ogs = [], [], set()
    regions = []
    for i, j in sorted(potential, key=lambda key: (-potential[key], *key)):
        left, right = a.blocks[i], b.blocks[j]
        if (not used_ogs.isdisjoint(left.pairs) or not used_ogs.isdisjoint(right.pairs)
                or any(_overlaps(used_a, arm) for arm in left.arms)
                or any(_overlaps(used_b, arm) for arm in right.arms)):
            continue
        shared = left.pairs.keys() & right.pairs.keys()
        for arm in left.arms:
            insort(used_a, arm)
        for arm in right.arms:
            insort(used_b, arm)
        used_ogs.update(left.pairs, right.pairs)
        region = Region(left, right, sister, dict.fromkeys(sorted(shared), "missing_tree"))
        regions.append(region)
        for og in shared:
            requests[og].append(region)
    return len(potential), regions


class FamilyTree:
    """Parent pointers and descendant species masks for one rooted family."""

    def __init__(self, text, og, genes, bits):
        tree, = Parser.from_string(text).parse()
        root = tree.root
        flags = re.findall(r"\[&([ru])\]|\bnwkit_rooted=([^:\]]+)", text.lower())
        self.rooted = (bool(flags) or len(root.clades) == 2) and all(
            flag == "r" or value == "yes" for flag, value in flags)
        self.leaves, self.parent, self.mask = {}, {}, {}
        self.depth = {root: 0}
        nodes = [root]
        for node in nodes:
            for child in node.clades:
                nodes.append(child)
                self.parent[child] = node
                self.depth[child] = self.depth[node] + 1
        for node in reversed(nodes):
            mask = 0
            for child in node.clades:
                mask |= self.mask[child]
            if not node.clades:
                name = node.name
                if name in self.leaves or name not in genes or genes[name][0] != og:
                    raise ValueError(f"Duplicate or mismatched gene in tree {og}: {name}")
                self.leaves[name] = node
                mask = bits[genes[name][1]]
            self.mask[node] = mask
        self.full = self.mask[root]

    def project(self, quartet, sister):
        if not self.rooted:
            return "unresolved"
        if not self.full & sister:
            return "missing_outgroup"
        if any(g not in self.leaves for g in quartet):
            return "missing_copy"
        nodes = [self.leaves[g] for g in quartet]
        depth = min(self.depth[n] for n in nodes)
        for i, node in enumerate(nodes):
            while self.depth[node] > depth:
                node = self.parent[node]
            nodes[i] = node
        # Stop immediately below the quartet MRCA. Other descendants may
        # disagree with the global species split without changing these paths.
        while True:
            parents = [self.parent[n] for n in nodes]
            if len(set(parents)) == 1:
                break
            nodes = parents
        if self.mask[parents[0]] & sister:
            return "older"
        a1, a2, b1, b2 = nodes
        if a1 == a2 and b1 == b2:
            return "species_specific"
        if a1 == b1 and a2 == b2:
            return "diagonal"
        if a1 == b2 and a2 == b1:
            return "swapped"
        return "unresolved"


def _project_trees(path, requests, families, genes, bits):
    seen = set()
    with ZipFile(path) as archive:
        for member in archive.infolist():
            name = PurePosixPath(member.filename).name
            if member.is_dir() or not name.endswith("_root.nwk"):
                continue
            og = name.removesuffix("_root.nwk")
            if og in seen or og not in families:
                raise ValueError(f"Duplicate or unknown tree family: {og}")
            seen.add(og)
            if og not in requests:
                continue
            tree = FamilyTree(archive.read(member).decode("utf-8-sig"), og, genes, bits)
            for region in requests.pop(og):
                quartet = region.a.pairs[og] + region.b.pairs[og]
                region.calls[og] = tree.project(quartet, region.sister)


EXCLUDED = ("species_specific", "older", "unresolved", "missing_copy", "missing_outgroup", "missing_tree")
COUNTS = ("marker_diagonal", "marker_swapped", "agreements", "discordances", *EXCLUDED)
TOTALS = ("candidate_regions", "selected_regions", "seeded_regions", "agree_regions", "discordant_regions",
          "tied_regions", "informative_regions", *COUNTS)
PAIR_KEYS = ("species_event_id", "branch_id", "species_a", "species_b")
PAIR_COLUMNS = (*PAIR_KEYS, "status", "phase_p", "excluded_blocks_a", "excluded_blocks_b",
                "ambiguous_families_a", "ambiguous_families_b", *TOTALS)
REGION_COLUMNS = (*PAIR_KEYS, "block_a", "block_b",
                  *(f"{arm}_{field}" for arm in ("a1", "a2", "b1", "b2") for field in ("chrom", "start", "end")),
                  "phase_source", "seed_family", "predicted_phase", "vote", *COUNTS, *(f"{k}_ids" for k in COUNTS))


def _region(region, a, b):
    groups = defaultdict(list)
    left, right = a.markers(region.a), b.markers(region.b)
    for og in sorted(left.keys() & right.keys()):
        groups["marker_diagonal" if left[og] == right[og] else "marker_swapped"].append(og)
    balance = len(groups["marker_diagonal"]) - len(groups["marker_swapped"])
    phase = "diagonal" if balance > 0 else "swapped" if balance < 0 else None
    seed = None
    for og, call in region.calls.items():  # sorted before opening the archive
        if call in EXCLUDED:
            groups[call].append(og)
        elif phase is None:
            seed, phase = og, call
        else:
            groups["agreements" if call == phase else "discordances"].append(og)
    good, bad = len(groups["agreements"]), len(groups["discordances"])
    vote = "agree" if good > bad else "discordant" if bad > good else "tied" if good else "unscored"
    row = dict(block_a=region.a.number, block_b=region.b.number, predicted_phase=phase, seed_family=seed,
               phase_source="markers" if balance else "quartet" if seed else "unassigned", vote=vote)
    for i, arm in enumerate(region.a.arms + region.b.arms):
        label = ("a1", "a2", "b1", "b2")[i]
        row.update({label + "_chrom": arm[0], label + "_start": arm[1], label + "_end": arm[2]})
    for key in COUNTS:
        row[key] = len(groups[key])
        row[key + "_ids"] = ",".join(groups[key])
    return row


def _sign_test(agree, disagree):
    """Exact one-sided tail on non-tied, independently oriented regions."""
    n = agree + disagree
    if n < 2:
        return None
    ways = total = 1
    for i in range(disagree):
        ways = ways * (n - i) // (i + 1)
        total += ways
    return max(math.ulp(0.), total / (1 << n))


def _status(counts, tested):
    if tested:
        return "tested"
    if not counts["selected_regions"]:
        return "no_shared_blocks"
    return "limited_spread" if counts["informative_regions"] else "no_informative_regions"


def _write(writer, row):
    writer.writerow({k: "NA" if v is None else v for k, v in row.items()})


def _pair(identity, a, b, candidates, regions, writer):
    counts = Counter(dict.fromkeys(TOTALS, 0))
    counts.update(candidate_regions=candidates, selected_regions=len(regions))
    for region in regions:
        row = _region(region, a, b)
        _write(writer, dict(identity, **row))
        counts.update({key: row[key] for key in COUNTS})
        counts["seeded_regions"] += row["seed_family"] is not None
        if row["vote"] != "unscored":
            counts[row["vote"] + "_regions"] += 1
    counts["informative_regions"] = counts["agree_regions"] + counts["discordant_regions"]
    p = _sign_test(counts["agree_regions"], counts["discordant_regions"])
    status = _status(counts, p is not None) if a and b else "missing_self"
    return dict(identity, **counts, status=status, phase_p=p,
                excluded_blocks_a=a.excluded if a else None, excluded_blocks_b=b.excluded if b else None,
                ambiguous_families_a=a.ambiguous if a else None, ambiguous_families_b=b.ambiguous if b else None)


def _branch(record, pairs, groups, direct):
    counts = {key: sum(p[key] for p in pairs) for key in TOTALS}
    tested = [pair for pair in pairs if pair["phase_p"] is not None]
    best = min(tested, key=lambda r: r["phase_p"], default={})
    phase = min(1., len(pairs) * best["phase_p"]) if tested else None
    region = max(phase, direct) if tested else None
    status = _status(counts, tested)
    if not pairs:
        status = "nonbinary" if groups else "tip"
    elif all(pair["status"] == "missing_self" for pair in pairs):
        status = "missing_self"
    raw = [p for p in (record["baseline_p"], region) if p is not None]
    combined = min(1., (2 if groups else 1) * min(raw)) if raw else None
    return dict(record, status=status, phase_p=phase, direct_parent_p=direct, region_p=region,
                combined_p=combined, possible_pairs=len(pairs), tested_pairs=len(tested),
                best_species_a=best.get("species_a"), best_species_b=best.get("species_b"), **counts)


def _writer(stream, fields):
    writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    return writer


def run(tree, evidence, members, manifest, gene_trees, out):
    if out.exists():
        raise FileExistsError(f"Output already exists: {out}")
    tips, children = dispersion._topology(tree)
    sisters = {c: parent - c for parent, groups in children.items() for c in groups}
    records = dispersion._hierarchy(evidence / "hierarchy_branches.tsv", set(sisters))
    direct = _direct(evidence / "hierarchy_genomes.tsv", records)
    genes, families = _membership(members, tips)
    genomes = _genomes(manifest, tips, genes)
    bits = {sp: 1 << i for i, sp in enumerate(sorted(tips))}
    requests = defaultdict(list)
    panel = {}
    for clade in sorted(records, key=lambda c: int(records[c]["branch_id"])):
        panel[clade] = []
        if len(children[clade]) != 2:
            continue
        left, right = children[clade]
        sister = sum(bits[sp] for sp in sisters[clade])
        for x, y in product(sorted(left), sorted(right)):
            a, b = genomes.get(x), genomes.get(y)
            candidates, regions = _select(a, b, sister, requests) if a and b else (0, [])
            panel[clade].append((x, y, candidates, regions))
    _project_trees(gene_trees, requests, families, genes, bits)
    del genes, families, requests

    out.mkdir()
    branches = []
    with (out / "pairs.tsv").open("x", encoding="utf-8", newline="") as pair_stream, \
            (out / "regions.tsv").open("x", encoding="utf-8", newline="") as region_stream:
        pair_writer = _writer(pair_stream, PAIR_COLUMNS)
        region_writer = _writer(region_stream, REGION_COLUMNS)
        for clade, comparisons in panel.items():
            record = records[clade]
            pairs = []
            for x, y, candidates, regions in comparisons:
                identity = dict(species_event_id=record["species_event_id"], branch_id=record["branch_id"],
                                species_a=x, species_b=y)
                pair = _pair(identity, genomes.get(x), genomes.get(y), candidates, regions, region_writer)
                _write(pair_writer, pair)
                pairs.append(pair)
            branches.append(_branch(record, pairs, children[clade], direct[clade]))
    adjusted = dispersion._by([row["combined_p"] for row in branches])
    for i, row in enumerate(branches):
        q = adjusted[i]
        row.update(combined_q=q, assessment="unassessed" if q is None else
                   "supported" if q <= .05 else "not_significant")
    with (out / "branches.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = _writer(stream, list(branches[0]))
        for row in branches:
            _write(writer, row)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True, type=Path, help="Rooted species Newick")
    parser.add_argument("--evidence", required=True, type=Path, help="Directory containing both hierarchy TSVs")
    parser.add_argument("--members", required=True, type=Path, help="Full orthogroup membership TSV")
    parser.add_argument("--self", required=True, type=Path, dest="manifest", help="Self-synteny manifest TSV")
    parser.add_argument("--gene-trees", required=True, type=Path, help="Rooted family tree ZIP")
    parser.add_argument("--out", required=True, type=Path, help="New results directory")
    parser.add_argument("--cpus", type=int, default=1, help="CPU budget (serial implementation)")
    args = parser.parse_args(argv)
    if args.cpus < 1:
        parser.error("--cpus must be positive")
    try:
        run(args.tree, args.evidence, args.members, args.manifest, args.gene_trees, args.out)
    except (OSError, ValueError, csv.Error, BadZipFile, NewickError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
