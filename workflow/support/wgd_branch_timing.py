"""Compare full-family splits and physical quartet origins on each nonroot branch."""

import argparse
import sys
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import product
from lzma import LZMAError
from pathlib import Path
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_family_edges as edges
    from . import wgd_quartet_inputs as inputs
    from . import wgd_quartet_origins as origins
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_family_edges as edges
        import wgd_quartet_inputs as inputs
        import wgd_quartet_origins as origins
    finally:
        sys.path.pop(0)

labels, write = edges.labels, edges.write
EDGE_FLAGS = (
    "placed",
    "unique",
    "unique_both",
    "unique_all_focal",
    "unique_both_all_focal",
    "exact_all_focal",
    "exact_both_all_focal",
)
CATEGORIES = ("local_only", "older_only", "mixed", "unresolved", "unavailable")
QUARTETS = ("quartets", "focal", "inherited", "local", "older", "unassigned", "missing_tree", "missing_copy")
JOINT = ("inherited_only", "unique_and_inherited_only", "unique_all_focal_and_inherited_only")
DIRECT = ("placed", "unique", "unique_all_focal", "quartet_local", "local_only")
TOTALS = (
    "candidate_ogs",
    *(f"{k}_ogs" for k in EDGE_FLAGS),
    "quartet_candidate_ogs",
    *(f"{k}_ogs" for k in CATEGORIES),
    *(f"{k}_ogs" for k in JOINT),
    *(f"unique_and_{k}_ogs" for k in CATEGORIES),
    "incoming_ogs",
    "incoming_descendant_reports",
    *(f"incoming_{k}_ogs" for k in DIRECT),
)
BRANCH_COLUMNS = (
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
    "ambiguous_pairs",
    *TOTALS,
)
FAMILY_COLUMNS = (
    "branch_id",
    "og_id",
    *edges.Coverage._fields,
    "pairs",
    "placed_pairs",
    "events",
    *EDGE_FLAGS,
    "quartet_category",
    "origin_branch_id",
    "resolved_origins",
    *QUARTETS,
    *JOINT,
)
REUSE_COLUMNS = (
    "origin_branch_id",
    "og_id",
    "descendant_branch_ids",
    "descendant_reports",
    *(f"target_{k}" for k in DIRECT),
    "target_quartet_category",
)


@dataclass
class Family:
    """One candidate branch in the current OG."""

    pairs: int
    coverage: edges.Coverage
    placed_pairs: int = 0
    events: int = 0
    flags: set[str] = field(default_factory=set)
    category: str = "unavailable"
    origin: str = ""
    resolved: str = ""
    counts: Counter = field(default_factory=Counter)

    def add_event(self, branch, arms, pairs, links):
        # Reduce each complete, unordered arm pair separately. Never pool
        # qualifying daughters or focal coverage across different splits.
        self.events += 1
        self.placed_pairs += len(pairs)
        self.flags.add("placed")
        all_focal = len(arms[0]) + len(arms[1]) == self.coverage.observed_focal_genes
        unique = {p.daughter(branch) for p in pairs if p.species in links}
        exact = {p.daughter(branch) for p in pairs if p.copies == 2}
        if unique:
            self.flags.add("unique")
            if len(unique) == 2:
                self.flags.add("unique_both")
        if all_focal:
            for name, sides in (("unique", unique), ("exact", exact)):
                if sides:
                    self.flags.add(f"{name}_all_focal")
                    if len(sides) == 2:
                        self.flags.add(f"{name}_both_all_focal")

    def add_quartets(self, group, route, left, right):
        seed = route.nodes[0].branch_id
        links = group.links
        offers = [(s, links[s], mask, route.steps[s]) for s, mask in group.observed if s in route.steps]
        cache = {}
        ballot = origins.Ballot()
        for sa, sb in product(left, right):
            a, b = links[sa], links[sb]
            obs = group.views[seed].score(a, b)
            result, extension = origins.trace(route, group.views, offers, cache, a, b, obs)
            keys = group.incident[sa] | group.incident[sb] | extension.keys if result.origin_branch_id else None
            ballot.add(obs, result, keys)
        # Use the scorer's full-set assignment. Its ancillary route and
        # chromosome totals are local to this one call.
        routes = defaultdict(lambda: (origins.Totals(),))
        self.category, _, self.origin, self.resolved = ballot.finish(seed, origins.Totals(), routes, 0)
        self.counts = ballot.counts
        if self.counts["inherited"] and not self.counts["focal"]:
            self.flags.add("inherited_only")
            for name in ("unique", "unique_all_focal"):
                if name in self.flags:
                    self.flags.add(f"{name}_and_inherited_only")


def family_splits(og, size, tree, genes, candidates, multiplicity, links):
    rows = {}
    hits = Counter()
    events = defaultdict(list)
    for branch, pairs in candidates.items():
        obs = edges.observe(branch, pairs, tree, genes, og, size, multiplicity)
        rows[branch.branch_id] = Family(len(pairs), obs.coverage)
        for pair, arms in obs.results.items():
            if not isinstance(arms, str):
                hits[pair] += 1
                events[branch, arms].append(pair)
    # A pair provisionally placed on several branches supports none of them.
    for (branch, arms), pairs in events.items():
        placed = [p for p in pairs if hits[p] == 1]
        if placed:
            rows[branch.branch_id].add_event(branch, arms, placed, links)
    return rows


def score_og(og, size, data, testing, routes, archive, trees):
    """Share one unpruned tree. Only compact branch summaries leave this call."""
    pairs = data.links.pop(og)
    multiplicity = Counter(p.species for p in pairs)
    data.ambiguous_pairs.update(s for s, n in multiplicity.items() if n > 1)
    links = {}
    candidates = defaultdict(list)
    for p in sorted(pairs):
        if multiplicity[p.species] == 1:
            links[p.species] = inputs.Link((p.x, p.y), (p.chrom_x, p.chrom_y), p.copies)
        for branch in testing[p.species]:
            candidates[branch].append(p)
    if not candidates:
        return {}

    tree = None
    if og in trees:
        tree = edges.FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
    rows = family_splits(og, size, tree, data.genes, candidates, multiplicity, links)
    seeds = {}
    for b in candidates:
        if (left := b.left.intersection(links)) and (right := b.right.intersection(links)):
            seeds[b] = sorted(left), sorted(right)
    if seeds:
        group = origins.Orthogroup(og, links, tree, seeds)
        for branch, (left, right) in seeds.items():
            key = branch.branch_id
            rows[key].add_quartets(group, routes[key], left, right)
    return rows


def report_og(og, rows, totals, families, reuse):
    incoming = defaultdict(list)
    for key, row in sorted(rows.items()):
        total = totals[key]
        total["candidate_ogs"] += 1
        total.update(f"{k}_ogs" for k in row.flags)
        total["quartet_candidate_ogs"] += row.category != "unavailable"
        total[f"{row.category}_ogs"] += 1
        if "unique" in row.flags:
            total[f"unique_and_{row.category}_ogs"] += 1
        if row.category == "older_only":
            incoming[row.origin].append(key)
        write(
            families,
            key,
            og,
            *row.coverage,
            row.pairs,
            row.placed_pairs,
            row.events,
            *(int(k in row.flags) for k in EDGE_FLAGS),
            row.category,
            row.origin,
            row.resolved,
            *(row.counts[k] for k in QUARTETS),
            *(int(k in row.flags) for k in JOINT),
        )

    # An assigned older target has links on both daughters. Its direct
    # evidence is already scored above, even if its ID sorts after the seed.
    for origin, descendants in sorted(incoming.items()):
        target = rows[origin]
        direct = (
            "placed" in target.flags,
            "unique" in target.flags,
            "unique_all_focal" in target.flags,
            target.counts["local"] > 0,
            target.category == "local_only",
        )
        total = totals[origin]
        total["incoming_ogs"] += 1
        total["incoming_descendant_reports"] += len(descendants)
        for name, supported in zip(DIRECT, direct, strict=True):
            total[f"incoming_{name}_ogs"] += supported
        write(reuse, origin, og, labels(descendants), len(descendants), *map(int, direct), target.category)


def run(panel, anchors, gene_trees, out):
    with inputs.new_output(out) as stage:
        data, sizes = edges.read_candidates(panel, anchors)
        by_id = {b.branch_id: b for b in data.branches}
        ids = {b.taxa: b.branch_id for b in data.branches}
        root = frozenset().union(*ids)
        routes = {k: origins.Route(b, by_id, ids, root) for k, b in by_id.items() if b.left}
        testing = defaultdict(list)
        for b in data.branches:
            if b.left:
                for sp in b.taxa:
                    testing[sp].append(b)
        totals = {key: Counter() for key in by_id}
        with (
            ZipFile(gene_trees) as archive,
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
            (stage / "families.tsv").open("x", encoding="utf-8") as families,
            (stage / "reuse.tsv").open("x", encoding="utf-8") as reuse,
        ):
            trees = inputs.tree_index(archive, data.ogs)
            write(branches, *BRANCH_COLUMNS)
            write(families, *FAMILY_COLUMNS)
            write(reuse, *REUSE_COLUMNS)
            for og in sorted(data.links):
                report_og(og, score_og(og, sizes[og], data, testing, routes, archive, trees), totals, families, reuse)

            inventory = labels(data.missing_beds), labels(data.missing_anchors), labels(data.empty_anchors)
            for key, b in by_id.items():
                write(
                    branches,
                    key,
                    b.status,
                    labels(b.taxa),
                    b.parent_id,
                    labels(b.left),
                    labels(b.right),
                    labels(b.sister),
                    labels(b.outside),
                    *inventory,
                    sum(data.invalid_arms[s] for s in b.taxa),
                    sum(data.ambiguous_pairs[s] for s in b.taxa),
                    *(totals[key][k] for k in TOTALS),
                )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True, metavar="DIR", help="membership, hierarchy and bed/")
    parser.add_argument("--anchors", type=Path, required=True, metavar="DIR", help="raw SPECIES.anchors files")
    parser.add_argument("--gene-trees", type=Path, required=True, metavar="ZIP", help="OGID_root.nwk trees")
    parser.add_argument("--out", type=Path, required=True, metavar="NEW", help="new directory for three TSVs")
    args = parser.parse_args(argv)
    try:
        run(args.panel, args.anchors, args.gene_trees, args.out)
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
