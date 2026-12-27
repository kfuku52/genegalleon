"""Trace physical cross quartets up a supplied hierarchy using unrooted gene-tree edges."""

import argparse
import sys
import zlib
from collections import Counter, defaultdict
from itertools import product
from lzma import LZMAError
from pathlib import Path
from typing import NamedTuple
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_shared_quartets as shared
    from .wgd_quartet_inputs import new_output, read_panel, tree_index
    from .wgd_quartet_splits import FamilyTree, Observation, Projection, two_by_two
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_shared_quartets as shared
        from wgd_quartet_inputs import new_output, read_panel, tree_index
        from wgd_quartet_splits import FamilyTree, Observation, Projection, two_by_two
    finally:
        sys.path.pop(0)

labels, write = shared.labels, shared.write


class Route:
    """Index each external species by its first containing ancestor, including the root."""

    def __init__(self, seed, branches, ids, root):
        self.local = Trace("local", "focal", seed.branch_id, seed.branch_id, 0, 0)
        self.nodes = [seed]
        self.steps = {}
        self.sisters = {}
        child = seed
        while child:
            parent = branches.get(child.parent_id)
            step = len(self.nodes)
            self.nodes.append(parent)
            self.sisters[step] = ids.get(child.sister, "")
            side = (parent.taxa if parent else root) - child.taxa
            self.steps.update(dict.fromkeys(side, step))
            child = parent


class Trace(NamedTuple):
    outcome: str
    reason: str
    candidate_branch_id: str = ""
    origin_branch_id: str = ""
    distance: int | str = ""
    candidate_root: int | str = ""
    continuity: str = ""
    gap_steps: str = ""
    gap_sister_ids: str = ""
    unresolved_steps: str = ""
    candidate_sister_species: str = ""
    candidate_outside_species: str = ""
    arm1_split: int | str = ""
    arm2_split: int | str = ""
    arms_split: int | str = ""


ANCHORS = "anchor_species anchor_gene1 anchor_gene2 anchor_chrom1 anchor_chrom2 anchor_copies anchor_steps".split()


class Extension(NamedTuple):
    """Evidence shared by seed quartets with identical oriented central edges."""

    result: Trace | None = None
    fields: tuple = ("",) * len(ANCHORS)
    keys: frozenset = frozenset()
    exact: bool = True
    boundary: int = 0
    reference: int = 0

    def place(self, a1, a2, b1, b2):
        # An external leaf may be attached to a particular seed gene.
        # Recheck the enclosing split with the actual four paths every time.
        result, ref = self.result, self.reference
        if not (self.boundary & (a1 ^ ref) & (a2 ^ ref) & (b1 ^ ref) & (b2 ^ ref)):
            return result
        if not (result.arm1_split and result.arm2_split):
            return result._replace(arms_split=1)
        return result._replace(
            outcome="older", reason="joint", origin_branch_id=result.candidate_branch_id, arms_split=1
        )


EMPTY = Extension()


def joint(view, common, a1, a2, hits):
    """The common edges separate the complete arms. Test three splits against ALL external tips."""
    sampled = labels(view.sister), labels(view.outside)
    if not view.parent_resolved:
        return "unresolved_parent", sampled, 0, 0
    if not view.sister:
        return "missing_sister", sampled, 0, 0
    if not view.outside:
        return "no_outgroup", sampled, 0, 0
    paths, ref = view.tree.paths, view.reference
    center = common & view.fixed
    first = int(bool(center & (a1 ^ ref)))
    second = int(bool(center & (a2 ^ ref)))
    boundary = view.fixed
    for _, x, y, *_ in hits:
        boundary &= (paths[x] ^ ref) & (paths[y] ^ ref)
    return "failed_splits", (*sampled, first, second, 0), boundary, ref


def extend(route, views, offers, paths, cross, a1, a2):
    common = cross
    hits = []
    covered = set()
    for sp, link, separating, step in offers:
        # Always query the original mask. Filtering on 'common' could
        # silently discard a conflicting witness, or a more distant one.
        edges = cross & separating
        if edges:
            common &= edges
            x, y = link.genes
            u, v = link.chroms
            if edges & (a1 ^ paths[x]):
                x, y, u, v = y, x, v, u
            hits.append((sp, x, y, u, v, link.copies, step))
            covered.add(step)
    if not hits:
        return EMPTY

    distance = max(covered)
    target = route.nodes[distance]
    candidate = target.branch_id if target else ""
    steps = range(1, distance + 1)
    unresolved = [k for k in steps if not route.sisters[k]]
    gaps = [k for k in steps if route.sisters[k] and k not in covered]
    continuity = "" if unresolved else ("gapped" if gaps else "continuous")
    outcome, detail = "inherited_unplaced", ()
    boundary = ref = 0
    if not common:
        outcome = reason = "conflict"
    elif not target:
        reason = "root"
    elif unresolved:
        reason = "unresolved_path"
    else:
        # A witness at the last step guarantees a link in the other
        # daughter, so this target also has its own seed projection.
        reason, detail, boundary, ref = joint(views[candidate], common, a1, a2, hits)
    result = Trace(
        outcome,
        reason,
        candidate,
        "",
        distance,
        int(not target),
        continuity,
        ",".join(map(str, gaps)),
        ",".join(route.sisters[k] for k in gaps),
        ",".join(map(str, unresolved)),
        *detail,
    )
    fields = tuple(",".join(map(str, col)) for col in zip(*hits, strict=True))
    keys = frozenset((s, c) for s, _, _, u, v, _, _ in hits for c in (u, v))
    return Extension(result, fields, keys, all(h[5] == 2 for h in hits), boundary, ref)


def trace(route, views, offers, cache, a, b, obs):
    if obs.topology != "cross":
        return Trace("unresolved", obs.state), EMPTY
    seed = route.nodes[0].branch_id
    if offers:
        paths = views[seed].tree.paths
        a1, a2 = paths[a.genes[0]], paths[a.genes[1]]
        b1, b2 = paths[b.genes[0]], paths[b.genes[1]]
        if b.genes[1] == obs.b_with_a1:
            b1, b2 = b2, b1
        cross = two_by_two(a1, b1, a2, b2)
        # On these edges a2 is opposite a1. No off-path bits or root
        # orientation are needed to select and phase every physical pair.
        key = cross, a1 & cross
        if key not in cache:
            cache[key] = extend(route, views, offers, paths, cross, a1, a2)
        extension = cache[key]
        if extension.result:
            return extension.place(a1, a2, b1, b2), extension
    if obs.state == "focal":
        return route.local, EMPTY
    reason = "sequence_only" if obs.state == "inherited" else obs.state
    return Trace("unresolved", reason), EMPTY


PAIRS = (
    *shared.QUARTETS,
    "local",
    "older",
    "continuous",
    "gapped",
    "direct_parent",
    "unassigned",
    "inherited_unplaced",
    "conflict",
    "sequence_only",
)
OLDER = ("older_only", "continuous_only", "gapped_only", "direct_parent")
UNIQUE = ("local_only", *OLDER)
FAMILIES = (
    "families",
    *(f"{k}_ogs" for k in UNIQUE),
    "mixed_ogs",
    "unresolved_ogs",
    "unanimous_local_ogs",
    "unanimous_older_ogs",
    "local_only_with_unassigned_ogs",
    "older_only_with_unassigned_ogs",
    "continuous_and_gapped_ogs",
    "conflict_ogs",
)
ASSIGNMENT = ("category", "unanimous", "origin_branch_id", "resolved_origins")
MINIMA = tuple(f"min_{k}_ogs_after_chromosome" for k in UNIQUE)


class Totals:
    def __init__(self):
        self.counts = Counter()
        self.lost = defaultdict(Counter)

    def credit(self, key, common):
        self.counts[key + "_ogs"] += 1
        self.lost[key].update(common)

    def values(self, columns, categories=UNIQUE):
        for key in columns:
            yield self.counts[key]
        for key in categories:
            yield self.counts[key + "_ogs"] - max(self.lost[key].values(), default=0)


class Ballot:
    """One branch, one OG, either all seed rows or the exact-copy subset."""

    def __init__(self):
        self.counts = Counter()
        self.origins = set()
        self.common = None

    def add(self, obs, result, keys):
        counts = self.counts
        shared.count(counts, obs)
        if not result.origin_branch_id:
            counts["unassigned"] += 1
            if result.outcome != "unresolved":
                counts[result.outcome] += 1
            if result.reason == "sequence_only":
                counts["sequence_only"] += 1
            return
        counts[result.outcome] += 1
        self.origins.add(result.origin_branch_id)
        if result.outcome == "older":
            counts[result.continuity] += 1
            if result.distance == 1:
                counts["direct_parent"] += 1
        # A deletion removes the vote only if it removes every supporter.
        self.common = keys if self.common is None else self.common & keys

    def finish(self, seed, total, routes, subset):
        counts = self.counts
        if not counts:
            return ("",) * len(ASSIGNMENT)
        total.counts.update(counts)
        total.counts["families"] += 1
        if counts["conflict"]:
            total.counts["conflict_ogs"] += 1
        if len(self.origins) != 1:
            category = "mixed" if self.origins else "unresolved"
            total.counts[category + "_ogs"] += 1
            return category, "", "", labels(self.origins)
        (origin,) = self.origins
        age = "local" if seed == origin else "older"
        category = age + "_only"
        unanimous = "" if counts["unassigned"] else age
        targets = [total]
        if age == "older":
            support = routes[seed, origin][subset]
            support.counts.update(counts)
            targets.append(support)
        for group in targets:
            group.credit(category, self.common)
            group.counts[f"unanimous_{age}_ogs" if unanimous else f"{category}_with_unassigned_ogs"] += 1
            if age == "older":
                if counts["continuous"] and counts["gapped"]:
                    group.counts["continuous_and_gapped_ogs"] += 1
                else:
                    group.credit("gapped_only" if counts["gapped"] else "continuous_only", self.common)
                if counts["direct_parent"]:
                    group.credit("direct_parent", self.common)
        return category, unanimous, origin, origin


class Orthogroup:
    """Prepare one tree's projections and physical pairs once for all eligible branches."""

    def __init__(self, og, links, tree, branches):
        self.og = og
        self.links = links
        self.views = {b.branch_id: Projection(tree, b, links) for b in branches}
        self.incident = {s: frozenset((s, c) for c in link.chroms) for s, link in links.items()}
        self.all_two = all(link.copies == 2 for link in links.values())
        self.observed = []
        if tree:
            for s in sorted(links):
                x, y = links[s].genes
                if x in tree.paths and y in tree.paths:
                    self.observed.append((s, tree.paths[x] ^ tree.paths[y]))


def summarize(group, route, left, right, totals, routes, pairs, families):
    seed = route.nodes[0].branch_id
    view, links = group.views[seed], group.links
    sampled = labels(view.sister), labels(view.outside)
    offers = [(s, links[s], mask, route.steps[s]) for s, mask in group.observed if s in route.steps]
    cache = {}
    full = Ballot()
    subset = full if group.all_two else Ballot()
    for sa, sb in product(left, right):
        a, b = links[sa], links[sb]
        obs = view.score(a, b)
        result, extension = trace(route, group.views, offers, cache, a, b, obs)
        exact = a.copies == b.copies == 2
        all_exact = exact and extension.exact
        keys = None
        if result.origin_branch_id:
            keys = group.incident[sa] | group.incident[sb] | extension.keys
        full.add(obs, result, keys)
        if subset is not full and all_exact:
            subset.add(obs, result, keys)
        missing = ""
        if obs.state == "missing_copy":
            missing = labels(g for g in (*a.genes, *b.genes) if g not in view.tree.paths)
        write(
            pairs,
            seed,
            group.og,
            sa,
            sb,
            a.copies,
            b.copies,
            int(exact),
            *a.genes,
            *b.genes,
            *a.chroms,
            *b.chroms,
            *sampled,
            missing,
            *obs,
            *result,
            int(all_exact),
            *extension.fields,
        )
    row = [seed, group.og, *sampled]
    for i, ballot in enumerate((full, subset)):
        row.extend(ballot.finish(seed, totals[i], routes, i))
        row.extend(ballot.counts[k] for k in PAIRS)
    write(families, *row)


def both(columns):
    return (*columns, *(f"exact_{k}" for k in columns))


BRANCH = (*PAIRS, *FAMILIES)
SUPPORT = (
    "older",
    "continuous",
    "gapped",
    "direct_parent",
    "unassigned",
    "older_only_ogs",
    "continuous_only_ogs",
    "gapped_only_ogs",
    "continuous_and_gapped_ogs",
    "direct_parent_ogs",
    "unanimous_older_ogs",
    "older_only_with_unassigned_ogs",
)


def headers(branches, families, pairs, origins):
    write(
        pairs,
        *(
            "branch_id og_id species_a species_b a_copies b_copies exact_2x2 a1_gene a2_gene "
            "b1_gene b2_gene a1_chrom a2_chrom b1_chrom b2_chrom sister_species outside_species "
            "missing_genes"
        ).split(),
        *Observation._fields,
        *Trace._fields,
        "exact_all",
        *ANCHORS,
    )
    write(families, "branch_id", "og_id", "sister_species", "outside_species", *both((*ASSIGNMENT, *PAIRS)))
    write(
        branches,
        *(
            "branch_id status descendant_taxa parent_id daughter_a_taxa daughter_b_taxa sister_taxa "
            "outside_taxa missing_beds missing_anchors invalid_arms ambiguous_pairs possible_pairs"
        ).split(),
        *both((*BRANCH, *MINIMA)),
        "empty_anchors",
    )
    write(origins, "branch_id", "origin_branch_id", "distance", *both((*SUPPORT, *MINIMA[1:])))


def run(panel, anchors, gene_trees, out):
    with new_output(out) as stage:
        data = read_panel(panel, anchors)
        by_id = {b.branch_id: b for b in data.branches}
        ids = {b.taxa: b.branch_id for b in data.branches}
        root = frozenset().union(*ids)
        paths = {k: Route(b, by_id, ids, root) for k, b in by_id.items() if b.left}
        totals = {k: (Totals(), Totals()) for k in by_id}
        routes = defaultdict(lambda: (Totals(), Totals()))
        with (
            ZipFile(gene_trees) as archive,
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
            (stage / "families.tsv").open("x", encoding="utf-8") as families,
            (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs,
            (stage / "origins.tsv").open("x", encoding="utf-8") as origins,
        ):
            trees = tree_index(archive, data.ogs)
            headers(branches, families, pairs, origins)
            for og in sorted(data.links):
                links = data.links.pop(og)
                if len(links) < 2:
                    continue
                candidates = {}
                for k in paths:
                    b = by_id[k]
                    if (left := b.left.intersection(links)) and (right := b.right.intersection(links)):
                        candidates[k] = sorted(left), sorted(right)
                if not candidates:
                    continue
                tree = None
                if og in trees:
                    text = archive.read(trees[og]).decode("utf-8-sig")
                    tree = FamilyTree(text, og, data.genes)
                group = Orthogroup(og, links, tree, (by_id[k] for k in candidates))
                for k, (left, right) in candidates.items():
                    summarize(group, paths[k], left, right, totals[k], routes, pairs, families)
            for k, b in by_id.items():
                write(
                    branches,
                    k,
                    b.status,
                    labels(b.taxa),
                    b.parent_id,
                    labels(b.left),
                    labels(b.right),
                    labels(b.sister),
                    labels(b.outside),
                    labels(data.missing_beds),
                    labels(data.missing_anchors),
                    sum(data.invalid_arms[s] for s in b.taxa),
                    sum(data.ambiguous_pairs[s] for s in b.taxa),
                    len(b.left) * len(b.right),
                    *(n for t in totals[k] for n in t.values(BRANCH)),
                    labels(data.empty_anchors),
                )
            for (seed, origin), values in sorted(routes.items()):
                distance = paths[seed].nodes.index(by_id[origin])
                write(origins, seed, origin, distance, *(n for t in values for n in t.values(SUPPORT, OLDER)))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True, metavar="DIR", help="membership, hierarchy and bed/")
    parser.add_argument("--anchors", type=Path, required=True, metavar="DIR", help="raw SPECIES.anchors files")
    parser.add_argument("--gene-trees", type=Path, required=True, metavar="ZIP", help="OGID_root.nwk members")
    parser.add_argument("--out", type=Path, required=True, metavar="NEW", help="new directory for four TSV reports")
    args = parser.parse_args(argv)
    try:
        run(args.panel, args.anchors, args.gene_trees, args.out)
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
