"""Training-only, species-constrained graph alignment and held-out copy contrasts."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import combinations, product
from math import sqrt


@dataclass(eq=False)
class Block:
    species: str
    side: int
    copy: str
    chrom: str
    start: int
    end: int
    train: set = field(default_factory=set)
    test: set = field(default_factory=set)


def homologs(a, b, order):
    """Independent chromosomes spanning the same ancestral tract, not two pieces."""
    if a.chrom == b.chrom:
        return False
    if len(a.train & b.train) >= 2:
        return True
    # Interleaved exclusive anchors (ABAB or BABA) also witness differential loss.
    runs = []
    for og in sorted(a.train ^ b.train, key=order.get):
        side = og in a.train
        if not runs or runs[-1] != side:
            runs.append(side)
    return len(runs) >= 4


def assignment(weights, forbidden=None):
    """Maximum weight partial injection via Hungarian potentials and dummy columns."""
    n, m = len(weights), len(weights[0])
    size = m + n + 1
    u, v, owner, path = [0.0] * (n + 1), [0.0] * size, [0] * size, [0] * size
    for row in range(1, n + 1):
        owner[0] = row
        j = 0
        slack = [float("inf")] * size
        used = [False] * size
        while owner[j]:
            used[j] = True
            i = owner[j]
            delta = float("inf")
            for k in range(1, size):
                if used[k]:
                    continue
                w = weights[i - 1][k - 1] if k <= m and (i - 1, k - 1) != forbidden else 0
                cost = -w - u[i] - v[k]
                if cost < slack[k]:
                    slack[k], path[k] = cost, j
                if slack[k] < delta:
                    delta, nxt = slack[k], k
            for k in range(size):
                if used[k]:
                    u[owner[k]] += delta
                    v[k] -= delta
                else:
                    slack[k] -= delta
            j = nxt
        while j:
            owner[j] = owner[path[j]]
            j = path[j]
    pairs = {}
    for j in range(m):
        i = owner[j + 1] - 1
        if i >= 0 and weights[i][j] > 1e-12 and (i, j) != forbidden:
            pairs[i] = j
    return sum(weights[i][j] for i, j in pairs.items()), pairs


def margins(weights):
    best, pairs = assignment(weights)
    for i, j in pairs.items():
        yield i, j, best - assignment(weights, (i, j))[0]


def graph(by_species):
    """Signed edges. Center presence within species so ubiquitous anchors give zero."""
    profiles = {}
    for blocks in by_species.values():
        counts = Counter(og for x in blocks for og in x.train)
        n = len(blocks)
        for x in blocks:
            profiles[x] = {
                og: (og in x.train) - (c / n if n > 1 else 0) for og, c in sorted(counts.items()) if n == 1 or c < n
            }
    edges = {}
    for left, right in combinations(by_species.values(), 2):
        for a, b in product(left, right):
            x, y = profiles[a], profiles[b]
            weight = sum(val * y.get(og, 0) for og, val in x.items())
            if len(left) == len(right) == 1 or not any(x[og] > 0 and y.get(og, 0) > 0 for og in x):
                weight = min(0, weight)
            # Limit a prolific species' influence on the partition.
            edges[a, b] = edges[b, a] = weight / (len(left) * len(right))
    return edges


def matrix(blocks, groups, edges):
    return [[sum(edges[x, y] for y in group) for group in groups] for x in blocks]


def partition(species, edges):
    """Block coordinate ascent. Each species can leave, rejoin or start new groups."""
    groups = []
    while True:
        changed = False
        for blocks in species:
            s = blocks[0].species
            old = sum(edges[x, y] for g in groups for x in g if x.species == s for y in g if y != x)
            rest = [[x for x in g if x.species != s] for g in groups]
            rest = [g for g in rest if g]
            best, pairs = assignment(matrix(blocks, rest, edges))
            present = any(x.species == s for g in groups for x in g)
            if present and best <= old + 1e-12:
                continue
            for i, x in enumerate(blocks):
                if i in pairs:
                    rest[pairs[i]].append(x)
                else:
                    rest.append([x])
            changed = True
            groups = rest
        if not changed:
            return sum(edges[x, y] for g in groups for x, y in combinations(g, 2)), groups


def align(by_species, edges):
    """Report conditional margins and disagreements between tied restarts."""
    order = list(by_species.values())
    if not order:
        return {}, {}
    seeds = [order, order[::-1], sorted(order, key=lambda g: -len(g))]
    fits = [partition(seed, edges) for seed in seeds]
    best, groups = max(fits, key=lambda item: item[0])
    ids = {x: i for i, g in enumerate(groups) for x in g}
    gaps = dict.fromkeys(ids, 0.0)
    for blocks in order:
        rest = [[y for y in g if y.species != blocks[0].species] for g in groups]
        for i, j, gap in margins(matrix(blocks, rest, edges)):
            if ids[blocks[i]] == j and gap > 1e-12:
                gaps[blocks[i]] = gap
    for score, other in fits:
        if best - score <= 1e-12:
            for group in other:
                for x in group:
                    if set(group) != set(groups[ids[x]]):
                        gaps[x] = 0.0
    return ids, gaps


def eligible(blocks, order):
    return {x for x, y in product(blocks, repeat=2) if homologs(x, y, order)}


def contrast(sides, width):
    """Average unit, copy-centered retention vectors, one outer product per OG."""
    vectors = []
    for side in sides:
        mean = defaultdict(lambda: [0.0] * width)
        for mapping in side:
            hits = defaultdict(list)
            for i, block in mapping.items():
                for og in block.test:
                    hits[og].append(i)
            for og, occupied in hits.items():
                p = len(occupied) / len(mapping)
                if p == 1:
                    continue
                norm = sqrt(len(occupied) * (1 - p)) * len(side)
                for i in mapping:
                    mean[og][i] += ((i in occupied) - p) / norm
        vectors.append(mean)
    a, b = vectors
    ogs = sorted(a.keys() & b.keys())
    grid = [[sum(a[og][i] * b[og][j] for og in ogs) for j in range(width)] for i in range(width)]
    return grid, ogs


def pairwise(by_species, edges, usable, order):
    """Local ablation. Each daughter pair solves its own uncoordinated assignment."""
    ogs = set()
    scores = []
    left, right = [[g for g in by_species.values() if g[0].side == side] for side in range(2)]
    for a, b in product(left, right):
        pairs = [
            (a[i], b[j])
            for i, j, gap in margins([[edges[x, y] for y in b] for x in a])
            if gap > 1e-12 and a[i] in usable and b[j] in usable
        ]
        if len(pairs) < 2:
            continue
        if any(len(eligible(g, order)) != len(pairs) for g in zip(*pairs, strict=True)):
            continue
        sides = [[dict(enumerate(group))] for group in zip(*pairs, strict=True)]
        grid, observed = contrast(sides, len(pairs))
        scores.append(sum(row[i] for i, row in enumerate(grid)))
        ogs.update(observed)
    return sum(scores) / max(1, len(scores)), len(ogs)


@dataclass
class Match:
    ids: dict
    margins: dict
    used: dict
    grid: list
    ogs: list
    quality: float
    local: float
    local_n: int


def match(blocks, order, daughter_sizes=None):
    by_species = defaultdict(list)
    for x in sorted(blocks, key=lambda x: (x.side, x.species, x.copy)):
        by_species[x.species].append(x)
    edges = graph(by_species)
    ids, gaps = align(by_species, edges)
    usable = set().union(*(eligible(g, order) for g in by_species.values()))
    local, local_n = pairwise(by_species, edges, usable, order)
    # Peel phases lacking bilateral support and species lacking a physical contrast.
    used = {x: ids[x] for x in usable if gaps[x]}
    while used:
        common = set.intersection(*({i for x, i in used.items() if x.side == s} for s in range(2)))
        keep = set().union(*(eligible([x for x in g if used.get(x) in common], order) for g in by_species.values()))
        if len(keep) == len(used):
            break
        used = {x: used[x] for x in keep}
    # Stable physical order also ties null permutations along the chromosome.
    labels = sorted(set(used.values()), key=lambda i: min((x.side, x.species, x.copy) for x in used if used[x] == i))
    used = {x: labels.index(i) for x, i in used.items()}
    sides = [[], []]
    quality = 1.0
    for side in range(2):
        groups = [g for g in by_species.values() if g[0].side == side]
        for g in groups:
            mapping = {used[x]: x for x in g if x in used}
            if mapping:
                sides[side].append(mapping)
        population = daughter_sizes[side] if daughter_sizes else len(groups)
        quality *= len(sides[side]) / max(1, population)
    grid, ogs = contrast(sides, len(labels))
    return Match(ids, gaps, used, grid, ogs, sqrt(quality), local, local_n)
