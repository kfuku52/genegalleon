"""Describe self-syntenic pairs on displayed edges of unpruned gene families."""

import argparse
import json
import sys
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from lzma import LZMAError
from pathlib import Path
from typing import NamedTuple
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_quartet_inputs as inputs
    from .wgd_shared_quartets import FamilyTree, labels, write
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_quartet_inputs as inputs
        from wgd_shared_quartets import FamilyTree, labels, write
    finally:
        sys.path.pop(0)


class Pair(NamedTuple):
    species: str
    x: str
    y: str
    chrom_x: str
    chrom_y: str
    copies: int

    def daughter(self, branch):
        return "A" if self.species in branch.left else "B"


class Sample(NamedTuple):
    sister_species: str
    outside_species: str
    n_sister_genes: int
    n_outside_genes: int
    sister_gene: str
    outside_gene: str


class Coverage(NamedTuple):
    membership_genes: int
    observed_genes: int
    missing_gene_count: int
    observed_focal_genes: int


class Support(NamedTuple):
    all_focal: bool
    both_anchors: bool
    both_species: bool
    one_side: bool
    single_pair: bool
    complementary: bool
    complementary_singletons: bool
    complete: bool
    incomplete: bool


class Sensitivity(NamedTuple):
    unique: bool
    unique_both: bool
    exact: bool
    exact_both: bool
    both_all_focal: bool
    unique_all_focal: bool
    unique_both_all_focal: bool
    exact_all_focal: bool
    exact_both_all_focal: bool
    both_species_all_focal: bool


class Observation(NamedTuple):
    branch: inputs.Branch
    og: str
    tree: FamilyTree | None
    genes: dict
    sampled: Sample
    coverage: Coverage
    candidate_pairs: Counter[str]
    results: dict[Pair, str | tuple[tuple[str, ...], tuple[str, ...]]]


def read_candidates(panel, anchors):
    """Use the quartet readers up to the point of choosing physical pairs.

    Here distinct direct links in one species/OG can witness different edges.
    """
    species, copies, genes = inputs.membership(panel / "MCL_Orthogroups.tsv")
    branches = inputs.read_branches(panel / "hierarchy_branches.tsv", species)
    data = inputs.Panel(branches, set(copies), genes, links=defaultdict(set))
    beds = inputs.species_files(panel / "bed", ".bed", species)
    raw = inputs.species_files(anchors, ".anchors", species)
    if any(anchors.glob("*.anchors.gz")):
        raise ValueError("expected uncompressed self anchors")
    if not raw:
        raise ValueError("no self anchor files")
    for sp in sorted(species):
        bed = inputs.positions(beds[sp], sp, genes) if sp in beds else None
        if bed is None:
            data.missing_beds.append(sp)
        if sp not in raw:
            data.missing_anchors.append(sp)
            continue
        if not raw[sp].stat().st_size:
            data.empty_anchors.append(sp)
            continue
        for block in inputs.blocks(raw[sp], sp, genes, bed):
            if bed is None:
                continue
            if not inputs.valid_arms(block, bed):
                data.invalid_arms[sp] += 1
                continue
            for x, y in block:
                if x in genes and genes[x] == genes.get(y):
                    og = genes[x][0]
                    if bed[y] < bed[x]:
                        x, y = y, x
                    data.links[og].add(Pair(sp, x, y, bed[x].chrom, bed[y].chrom, copies[og][sp]))
    if len(data.empty_anchors) == len(raw):
        raise ValueError("all self anchor files are empty")
    return data, {og: sum(copies[og].values()) for og in data.links}


def split(paths, stem, pair, branch, genes):
    """Return the actual unordered arms, or the reason the node fails."""
    x_edges, y_edges = paths[pair.x] ^ stem, paths[pair.y] ^ stem
    x, y = [], []
    for gene, path in paths.items():
        # C lies beyond the LAST edge shared from the outside tip.
        if path & stem != stem:
            continue
        # The two suffixes leave on distinct edges. Sharing any suffix
        # edge means sharing its first. A third child leaves C != X | Y.
        if path & x_edges:
            x.append(gene)
        elif path & y_edges:
            y.append(gene)
        else:
            return "unresolved_split"
    sides = [{genes[g][1] for g in arm} for arm in (x, y)]
    if any(not side <= branch.taxa for side in sides):
        return "external_gene"
    if any(not side & branch.left or not side & branch.right for side in sides):
        return "insufficient_daughters"
    return tuple(sorted((tuple(sorted(x)), tuple(sorted(y)))))


def observe(branch, pairs, tree, genes, og, size, candidate_pairs):
    tips = tree.tips if tree else {}
    sister = sorted(branch.sister.intersection(tips))
    outside = sorted(branch.outside.intersection(tips))
    sampled = Sample(
        ",".join(sister),
        ",".join(outside),
        sum(len(tips[s]) for s in sister),
        sum(len(tips[s]) for s in outside),
        tips[sister[0]][0] if sister else "",
        tips[outside[0]][0] if outside else "",
    )
    paths = tree.paths if tree else {}
    focal = sum(len(tips[s]) for s in branch.taxa.intersection(tips))
    coverage = Coverage(size, len(paths), size - len(paths), focal)
    if sister and outside:
        reference = paths[sampled.outside_gene]
        paths = {g: path ^ reference for g, path in paths.items()}
    nodes, results = {}, {}
    for p in pairs:
        if tree is None:
            result = "missing_tree"
        elif p.x not in paths or p.y not in paths:
            result = "missing_copy"
        elif not branch.sister:
            result = "unresolved_parent"
        elif not sister:
            result = "missing_sister"
        elif not outside:
            result = "no_outgroup"
        else:
            # Every pair separating at this node sees the same two arms
            # (or the same multifurcation). Cache even failed inspections.
            stem = paths[p.x] & paths[p.y]
            if stem not in nodes:
                nodes[stem] = split(paths, stem, p, branch, genes)
            result = nodes[stem]
        results[p] = result
    return Observation(branch, og, tree, genes, sampled, coverage, candidate_pairs, results)


REASONS = (
    "missing_tree",
    "missing_copy",
    "unresolved_parent",
    "missing_sister",
    "no_outgroup",
    "unresolved_split",
    "external_gene",
    "insufficient_daughters",
    "ambiguous",
)
FLAGS = Support._fields + Sensitivity._fields
# Append sensitivity columns in each report to preserve existing positions.
COUNTS = ("pairs", "placed_pairs", "events", *REASONS, *(f"{k}_events" for k in Support._fields))
OGS = (
    "families",
    "complete_families",
    "incomplete_families",
    "placed_ogs",
    "unplaced_ogs",
    "multiple_ogs",
    *(f"{k}_ogs" for k in Support._fields),
)
SENSITIVITY_EVENTS = tuple(f"{k}_events" for k in Sensitivity._fields)
FAMILY_COUNTS = COUNTS + SENSITIVITY_EVENTS
BRANCH_SENSITIVITY = tuple(f"{k}_ogs" for k in Sensitivity._fields) + SENSITIVITY_EVENTS
KEY = "branch_id", "og_id"


def compact(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=False, sort_keys=True)


def event(stream, obs, number, arms, pairs, assignments):
    branch = obs.branch
    first, second = defaultdict(list), defaultdict(list)
    for arm, mapping in zip(arms, (first, second), strict=True):
        for g in arm:
            mapping[obs.genes[g][1]].append(g)
    shared = first.keys() & second.keys()
    a, b = shared & branch.left, shared & branch.right
    both = bool(a and b)
    other = branch.right if a else branch.left
    singletons = not both and all(len(obs.tree.tips[s]) == 1 for s in other & (first.keys() | second.keys()))
    left = 0
    unique_sides, exact_sides = set(), set()
    for p in pairs:
        daughter = p.daughter(branch)
        left += daughter == "A"
        if obs.candidate_pairs[p.species] == 1:
            unique_sides.add(daughter)
        if p.copies == 2:
            exact_sides.add(daughter)
    right = len(pairs) - left
    extra = obs.coverage.observed_focal_genes - len(arms[0]) - len(arms[1])
    complete = obs.coverage.missing_gene_count == 0
    flags = Support(
        all_focal=extra == 0,
        both_anchors=bool(left and right),
        both_species=both,
        one_side=not (left and right),
        single_pair=len(pairs) == 1,
        complementary=not both,
        complementary_singletons=singletons,
        complete=complete,
        incomplete=not complete,
    )
    unique, unique_both = bool(unique_sides), len(unique_sides) == 2
    exact, exact_both = bool(exact_sides), len(exact_sides) == 2
    sensitivity = Sensitivity(
        unique=unique,
        unique_both=unique_both,
        exact=exact,
        exact_both=exact_both,
        both_all_focal=flags.both_anchors and flags.all_focal,
        unique_all_focal=unique and flags.all_focal,
        unique_both_all_focal=unique_both and flags.all_focal,
        exact_all_focal=exact and flags.all_focal,
        exact_both_all_focal=exact_both and flags.all_focal,
        both_species_all_focal=flags.both_species and flags.all_focal,
    )
    witnesses = []
    arm1 = set(arms[0])
    for p in pairs:
        normal = p.x in arm1
        assignments[p] = number, 1 if normal else 2
        if normal:
            witnesses.append([p.species, p.x, p.y, p.chrom_x, p.chrom_y])
        else:
            witnesses.append([p.species, p.y, p.x, p.chrom_y, p.chrom_x])
    write(
        stream,
        branch.branch_id,
        obs.og,
        number,
        *obs.sampled,
        *obs.coverage,
        *map(int, flags),
        extra,
        len(arms[0]),
        len(arms[1]),
        len(first.keys() & branch.left),
        len(first.keys() & branch.right),
        len(second.keys() & branch.left),
        len(second.keys() & branch.right),
        len(pairs),
        left,
        right,
        len({p.species for p in pairs}),
        len(a),
        len(b),
        labels(a),
        labels(b),
        compact(first),
        compact(second),
        compact(witnesses),
        *map(int, sensitivity),
    )
    return flags + sensitivity


@dataclass
class Summary:
    total: Counter = field(default_factory=Counter)
    chromosomes: Counter = field(default_factory=Counter)
    species: Counter = field(default_factory=Counter)

    def add(self, counts, placed, complete):
        self.total.update(counts)
        self.total["families"] += 1
        self.total["complete_families" if complete else "incomplete_families"] += 1
        if not placed:
            self.total["unplaced_ogs"] += 1
            return
        self.total["placed_ogs"] += 1
        self.total["multiple_ogs"] += counts["events"] > 1
        for k in FLAGS:
            self.total[f"{k}_ogs"] += bool(counts[f"{k}_events"])
        # A deletion must hit EVERY spanning link, across all events.
        first = next(iter(placed))
        if all(p.species == first.species for p in placed):
            self.species[first.species] += 1
            for chrom in {first.chrom_x, first.chrom_y}:
                if all(chrom == p.chrom_x or chrom == p.chrom_y for p in placed):
                    self.chromosomes[first.species, chrom] += 1

    def row(self):
        yield from (self.total[k] for k in (*OGS, *COUNTS))
        for losses in (self.chromosomes, self.species):
            yield self.total["placed_ogs"] - max(losses.values(), default=0)
        yield from (self.total[k] for k in BRANCH_SENSITIVITY)


def headers(branches, families, pairs, events):
    write(
        branches,
        "branch_id",
        "status",
        "descendant_taxa",
        "parent_id",
        "daughter_a_taxa",
        "daughter_b_taxa",
        "sister_taxa",
        "outside_taxa",
        "missing_beds",
        "missing_anchors",
        "empty_anchors",
        "invalid_arms",
        *OGS,
        *COUNTS,
        "min_placed_ogs_after_chromosome",
        "min_placed_ogs_after_species",
        *BRANCH_SENSITIVITY,
    )
    write(families, *KEY, *Sample._fields, *Coverage._fields, "placed", *FAMILY_COUNTS)
    write(
        pairs,
        *KEY,
        *Pair._fields,
        "daughter",
        *Sample._fields,
        "missing_genes",
        "state",
        "event_id",
        "x_arm",
        "candidate_pairs",
    )
    write(
        events,
        *KEY,
        "event_id",
        *Sample._fields,
        *Coverage._fields,
        *Support._fields,
        "extra_focal_genes",
        "arm1_genes",
        "arm2_genes",
        "arm1_species_a",
        "arm1_species_b",
        "arm2_species_a",
        "arm2_species_b",
        "pairs",
        "pairs_a",
        "pairs_b",
        "n_anchor_species",
        "n_shared_a",
        "n_shared_b",
        "shared_a",
        "shared_b",
        "arm1",
        "arm2",
        "spanning_pairs",
        *Sensitivity._fields,
    )


def report(obs, hits, summary, families, pairs, events):
    key = obs.branch.branch_id, obs.og
    paths = obs.tree.paths if obs.tree else {}
    groups = defaultdict(list)
    rejected = {}
    for p, result in obs.results.items():
        if isinstance(result, str):
            rejected[p] = result
        elif hits[p] != 1:
            rejected[p] = "ambiguous"
        else:
            groups[result].append(p)
    counts = Counter(rejected.values())
    placed = {}
    for i, arms in enumerate(sorted(groups), 1):
        flags = event(events, obs, i, arms, groups[arms], placed)
        for name, flag in zip(FLAGS, flags, strict=True):
            counts[f"{name}_events"] += flag
    for p in obs.results:
        state = rejected.get(p, "placed")
        missing = ""
        if state in ("missing_tree", "missing_copy"):
            missing = labels(g for g in (p.x, p.y) if g not in paths)
        write(
            pairs,
            *key,
            *p,
            p.daughter(obs.branch),
            *obs.sampled,
            missing,
            state,
            *placed.get(p, ("", "")),
            obs.candidate_pairs[p.species],
        )
    counts.update(pairs=len(obs.results), events=len(groups), placed_pairs=len(placed))
    write(families, *key, *obs.sampled, *obs.coverage, int(bool(placed)), *(counts[k] for k in FAMILY_COUNTS))
    summary.add(counts, placed, obs.coverage.missing_gene_count == 0)


def score_family(og, size, tree, genes, candidates, candidate_pairs, totals, families, pairs, events):
    # Check uniqueness on the whole ancestral chain before emitting any
    # placements or aggregating deletion losses. Release results OG by OG.
    hits, observations = Counter(), []
    for b in sorted(candidates):
        obs = observe(b, candidates[b], tree, genes, og, size, candidate_pairs)
        hits.update(p for p, result in obs.results.items() if not isinstance(result, str))
        observations.append(obs)
    for obs in observations:
        report(obs, hits, totals[obs.branch], families, pairs, events)


def run(panel, anchors, gene_trees, out):
    with inputs.new_output(out) as stage:
        data, sizes = read_candidates(panel, anchors)
        totals = {b: Summary() for b in data.branches}
        testing = defaultdict(list)
        for b in data.branches:
            if b.left:
                for sp in b.taxa:
                    testing[sp].append(b)
        with (
            ZipFile(gene_trees) as archive,
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
            (stage / "families.tsv").open("x", encoding="utf-8") as families,
            (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs,
            (stage / "events.tsv").open("x", encoding="utf-8") as events,
        ):
            trees = inputs.tree_index(archive, data.ogs)
            headers(branches, families, pairs, events)
            for og in sorted(data.links):
                # Count distinct physical pairs before branch expansion or tree checks.
                candidate_pairs = Counter(p.species for p in data.links[og])
                candidates = defaultdict(list)
                for p in sorted(data.links.pop(og)):
                    for b in testing[p.species]:
                        candidates[b].append(p)
                if not candidates:
                    continue
                tree = None
                if og in trees:
                    tree = FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
                score_family(
                    og, sizes[og], tree, data.genes, candidates, candidate_pairs, totals, families, pairs, events
                )
            for b, summary in totals.items():
                write(
                    branches,
                    b.branch_id,
                    b.status,
                    labels(b.taxa),
                    b.parent_id,
                    labels(b.left),
                    labels(b.right),
                    labels(b.sister),
                    labels(b.outside),
                    labels(data.missing_beds),
                    labels(data.missing_anchors),
                    labels(data.empty_anchors),
                    sum(data.invalid_arms[s] for s in b.taxa),
                    *summary.row(),
                )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, type=Path, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", required=True, type=Path, help="raw SPECIES.anchors self blocks")
    parser.add_argument("--gene-trees", required=True, type=Path, help="ZIP of OGID_root.nwk trees")
    parser.add_argument("--out", required=True, type=Path, help="new directory for four descriptive TSVs")
    args = parser.parse_args(argv)
    try:
        run(args.panel, args.anchors, args.gene_trees, args.out)
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
