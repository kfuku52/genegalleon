"""Unrooted queries for one family's physical pairs."""

from collections import Counter, defaultdict
from typing import NamedTuple

if __package__:
    from . import wgd_family_edges as edges
else:
    import wgd_family_edges as edges


class Assignment(NamedTuple):
    ancestor_id: str = ""
    event_id: int | str = ""
    all_focal: bool = False
    both_anchors: bool = False


def placements(og, size, tree, genes, links, ancestors):
    """Use the family report's observations, including its global veto on multiple hits."""
    multiplicity = Counter({sp: len(pairs) for sp, pairs in links.items()})
    tested, hits = Counter(), Counter()
    events = []
    for branch in sorted({b for sp in links for b in ancestors[sp]}):
        seeds = [p for sp in sorted(branch.taxa.intersection(links)) for p in links[sp]]
        obs = edges.observe(branch, seeds, tree, genes, og, size, multiplicity)
        if not obs.sampled.n_sister_genes or not obs.sampled.n_outside_genes:
            continue
        groups = defaultdict(list)
        for pair, result in obs.results.items():
            if pair.x in tree.paths and pair.y in tree.paths:
                tested[pair] += 1
            if not isinstance(result, str):
                hits[pair] += 1
                groups[result].append(pair)
        if groups:
            events.append((branch, obs.coverage.observed_focal_genes, groups))

    # Match the one-based event IDs in wgd_family_edges.report. An excluded
    # seed cannot supply the other daughter or reserve an event number.
    assigned = {}
    for branch, focal, groups in events:
        number = 0
        for arms in sorted(groups):
            placed = [p for p in groups[arms] if hits[p] == 1]
            if placed:
                number += 1
                full = sum(map(len, arms)) == focal
                both = len({p.daughter(branch) for p in placed}) == 2
                event = Assignment(branch.branch_id, number, full, both)
                for pair in placed:
                    assigned[pair] = event
    return tested, hits, assigned


def isolates_pair(paths, pair):
    """Is there an edge shared by x and y against every other observed tip?"""
    x, y = paths[pair.x], paths[pair.y]
    common = ~(x ^ y)
    for gene, path in paths.items():
        if gene != pair.x and gene != pair.y:
            common &= x ^ path
            if not common:
                return False
    return common > 0


class Witness(NamedTuple):
    species: str = ""
    gene1: str = ""
    gene2: str = ""


def witness(paths, pair, options):
    """Return the first cross quartet, oriented to x and y."""
    x = paths[pair.x]
    axis = x ^ paths[pair.y]
    for species, s, t in options:
        # The projections differ exactly on the shared path segment.
        shared = axis & (paths[s] ^ paths[t])
        if shared:
            if shared & (x ^ paths[s]):
                s, t = t, s
            return Witness(species, s, t)
    return Witness()


class Result(NamedTuple):
    reason: str
    terminal: bool = False
    witness_testable: bool = False
    anchor_testable: bool = False
    sequence: Witness = Witness()
    anchored: Witness = Witness()


class TipSample:
    """Sample S and O once per candidate species in this OG."""

    def __init__(self, branch, tree, size, links):
        self.tree = tree
        self.resolved = bool(branch.sister)
        paths = tree.paths if tree else {}
        tips = tree.tips if tree else {}
        sister = sorted(branch.sister.intersection(tips))
        outside = sorted(branch.outside.intersection(tips))
        self.sample = edges.Sample(
            ",".join(sister),
            ",".join(outside),
            sum(len(tips[s]) for s in sister),
            sum(len(tips[s]) for s in outside),
            tips[sister[0]][0] if sister else "",
            tips[outside[0]][0] if outside else "",
        )
        (species,) = branch.taxa
        self.coverage = edges.Coverage(size, len(paths), size - len(paths), len(tips.get(species, ())))
        self.sequence, self.anchored = [], []
        for sp in sister:
            # If projections vary, some gene differs from the first.
            genes = tips[sp]
            self.sequence.extend((sp, genes[0], g) for g in genes[1:])
            # The first gene need not participate in ANY direct link.
            for p in links.get(sp, ()):
                if p.x in paths and p.y in paths:
                    self.anchored.append((sp, p.x, p.y))

    def query(self, pair):
        if self.tree is None:
            return Result("missing_tree")
        paths = self.tree.paths
        if pair.x not in paths or pair.y not in paths:
            return Result("missing_copy")
        if not self.resolved:
            return Result("unresolved_parent")
        if not self.sample.n_sister_genes:
            return Result("missing_sister")
        eligible = bool(self.sample.n_outside_genes)
        return Result(
            "" if eligible else "no_outgroup",
            eligible and isolates_pair(paths, pair),
            bool(self.sequence),
            bool(self.anchored),
            witness(paths, pair, self.sequence),
            witness(paths, pair, self.anchored),
        )
