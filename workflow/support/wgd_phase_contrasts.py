"""Training alignment and conditional randomizations for wgd_phase_inheritance."""

import math
import random
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import combinations, permutations, product

import wgd_multiway as multi


def homologous(blocks, order):
    return len(blocks) >= 2 and all(multi.homologs(x, y, order) for x, y in combinations(blocks, 2))


def cohorts(window, labels):
    """Peel phases without a physical, bilateral comparison in this contrast."""
    by_species = defaultdict(dict)
    for block, i in sorted(window.match.used.items(), key=lambda item: (item[0].species, item[1])):
        if i in labels:
            by_species[block.species][i] = block
    active = set(labels)
    while True:
        sides = [[], []]
        for mapping in by_species.values():
            subset = {i: x for i, x in mapping.items() if i in active}
            if len({labels[i] for i in subset}) >= 2 and homologous(subset.values(), window.order):
                sides[next(iter(subset.values())).side].append(subset)
        common = set.intersection(*({i for mapping in side for i in mapping} for side in sides))
        if common == active:
            return sides, sorted(common)
        active = common


def occupancy(mapping, order, positions, role):
    """Binary OG hits inside the shared ancestral span of these observed blocks."""
    spans = [[order[g] for g in x.train] for x in mapping.values()]
    left, right = max(map(min, spans)), min(map(max, spans))
    hits = defaultdict(list)
    for i, x in mapping.items():
        for og in sorted(getattr(x, role)):
            if left <= positions[og] <= right:
                hits[og].append(i)
    return hits


@dataclass
class Alignment:
    tracks: list
    status: str
    labels: dict = field(default_factory=dict)
    weights: dict = field(default_factory=dict)
    private_anchors: dict = field(default_factory=dict)
    within: dict = field(default_factory=dict)


def winner(scores):
    top = max(scores)
    best = [j for j, value in enumerate(scores) if top - value <= 1e-12]
    return best[0] if top > 1e-12 and len(best) == 1 else None


def training_scores(sides, active, order, tracks):
    k = len(tracks)
    sister = occupancy(dict(enumerate(tracks)), order, order, "train")
    weights = {i: [[0.0] * k for _ in sides] for i in active}
    for d, side in enumerate(sides):
        observed = Counter(i for mapping in side for i in mapping)
        for mapping in side:
            for og, hits in occupancy(mapping, order, order, "train").items():
                retained = sister.get(og)
                if not retained or len(retained) == k or len(hits) == len(mapping):
                    continue
                for i in hits:
                    scale = (1 - len(hits) / len(mapping)) / observed[i]
                    for j in range(k):
                        weights[i][d][j] += scale * ((j in retained) - len(retained) / k)
    return weights


def private_anchors(sides, phases, order, track):
    """Does each proposed subphase have its own direct A-B-S training witness?"""
    supports = []
    for side in sides:
        support = defaultdict(set)
        for mapping in side:
            for og, hits in occupancy(mapping, order, order, "train").items():
                if og in track.train:
                    support[og].update(hits)
        supports.append(support)
    a, b = supports
    anchors = {i: [] for i in phases}
    for og in sorted(a.keys() & b.keys()):
        hits = a[og] | b[og]
        if len(hits) == 1:
            anchors[hits.pop()].append(og)
    return anchors


def align(window, tracks):
    """Map each frozen phase independently, requiring both daughters to agree."""
    if not tracks:
        return Alignment(tracks, "no_projection")
    if len(tracks) == 1:
        return Alignment(tracks, "single_observed_track")
    order = window.order
    if not homologous(tracks, order):
        return Alignment(tracks, "incompatible_tracks")
    phases = {i: i for i in window.match.used.values()}
    sides, active = cohorts(window, phases)
    if not active:
        return Alignment(tracks, "no_focal_contrast")
    weights = training_scores(sides, active, order, tracks)
    labels = {}
    for i, (a, b) in weights.items():
        j = winner(a)
        if j is not None and j == winner(b):
            labels[i] = j
    # Multi-copy parent evidence requires a physical contrast *between*
    # mapped classes in each daughter, even to test within one of them.
    _, shared = cohorts(window, labels)
    status = "mapped" if shared else "unresolved_mapping"
    fit = Alignment(tracks, status, {i: labels[i] for i in shared}, weights)
    # Co-retention alone can assign a lost older copy to its surviving
    # neighbor. Require independent support from subphase-private anchors.
    for j in sorted(set(fit.labels.values())):
        subset = {i: i for i, t in fit.labels.items() if t == j}
        if len(subset) < 2:
            continue
        sides, phases = cohorts(window, subset)
        anchors = private_anchors(sides, phases, order, tracks[j])
        fit.private_anchors.update(anchors)
        confirmed = {i: i for i in phases if anchors[i]}
        sides, phases = cohorts(window, confirmed)
        if phases:
            fit.within[j] = sides, phases
    return fit


def matrix(n):
    return [[0.0] * n for _ in range(n)]


def varying(grid):
    # All permutation sums coincide iff the matrix is row + column effects.
    return any(
        abs(value - row[0] - grid[0][j] + grid[0][0]) > 1e-12 for row in grid[1:] for j, value in enumerate(row[1:], 1)
    )


def trace(grid, order):
    return math.fsum(row[j] for row, j in zip(grid, order, strict=True))


@dataclass
class Contrast:
    reason: str
    strata: dict = field(default_factory=dict)
    grids: dict = field(default_factory=dict)
    ogs: list = field(default_factory=list)
    cluster: str | None = None

    @property
    def score(self):
        if self.grids:
            return math.fsum(trace(grid, range(len(grid))) for grid in self.grids.values())
        return None


def positive(side, labels, order, positions):
    """One unit per species, split across occupied classes, then hit phases."""
    mean = defaultdict(Counter)
    for mapping in side:
        classes = {labels[i] for i in mapping}
        for og, hits in occupancy(mapping, order, positions, "test").items():
            counts = Counter(labels[i] for i in hits)
            if len(counts) == len(classes):
                continue
            for i in hits:
                mean[og][i] += 1 / (len(side) * len(counts) * counts[labels[i]])
    return mean


def inherited(window, fit, positions):
    """Hold joint focal retention fixed. Only sister columns are exchangeable."""
    if not fit.labels:
        return Contrast(fit.status)
    tracks = {j: fit.tracks[j] for j in sorted(set(fit.labels.values()))}
    sides, _ = cohorts(window, fit.labels)
    a, b = [positive(side, fit.labels, window.order, positions) for side in sides]
    sister = occupancy(tracks, window.order, positions, "test")
    k = len(tracks)
    grid, ogs = matrix(k), []
    for og in sorted(a.keys() & b.keys() & sister.keys()):
        retained = sister[og]
        if len(retained) == k:
            continue
        # Only positive agreement in the very same frozen phase counts.
        joint = Counter()
        for i in sorted(a[og].keys() & b[og].keys()):
            joint[fit.labels[i]] += min(a[og][i], b[og][i])
        if not joint or len(set(joint[j] for j in tracks)) == 1:
            continue
        ogs.append(og)
        for u, i in enumerate(tracks):
            for v, j in enumerate(tracks):
                grid[u][v] += joint[i] * ((j in retained) - len(retained) / k)
    result = Contrast("constant_or_missing", {"tracks": list(tracks)})
    if varying(grid):
        result.reason, result.grids, result.ogs = "informative", {0: grid}, ogs
    return result


def centered(mapping, phases, order, positions):
    """Unit contrasts within one species. Missing phases stay zero."""
    vectors = {}
    for og, hits in occupancy(mapping, order, positions, "test").items():
        p = len(hits) / len(mapping)
        if p == 1:
            continue
        norm = math.sqrt(len(hits) * (1 - p))
        vectors[og] = tuple(((i in hits) - p) / norm if i in mapping else 0 for i in phases)
    return vectors


def deviations(side, ogs, multiplicity, width):
    """Remove copy preference across genes, separately in each observed species."""
    result = {og: [0.0] * width for og in ogs}
    for vectors in side:
        observed = [g for g in ogs if g in vectors]
        if not observed:
            continue
        weight = math.fsum(1 / multiplicity[g] for g in observed)
        for i in range(width):
            mean = math.fsum(vectors[g][i] / multiplicity[g] for g in observed) / weight
            for g in observed:
                # Half the difference of two vectors of norm <= 1 is bounded by one.
                result[g][i] += (vectors[g][i] - mean) / (2 * len(side))
    return result


def residual(window, fit, positions):
    """Contrast A and B within a track. Keep every sister label fixed."""
    if not fit.labels:
        return Contrast(fit.status)
    if len(set(fit.labels.values())) != len(fit.tracks):
        return Contrast("unmapped_sister_track")
    if not fit.within:
        return Contrast("no_private_support" if fit.private_anchors else "no_within_track_contrast")
    strata, profiles = {}, {}
    multiplicity = Counter()
    observed = False
    for j, (sides, phases) in fit.within.items():
        track = fit.tracks[j]
        strata[j] = phases
        populations = [[centered(m, phases, window.order, positions) for m in side] for side in sides]
        a, b = [{g for v in side for g in v} for side in populations]
        ogs = sorted(a & b & track.test)
        if not ogs:
            continue
        observed = True
        # A uniformly preferred track, however well aligned, cannot distinguish
        # genes within this class. This check is invariant to column permutations.
        if not all(any(len({v[g] for g in ogs if g in v}) > 1 for v in side) for side in populations):
            continue
        profiles[j] = populations, ogs
        multiplicity.update(ogs)
    # A family observed in several strata still gets at most one vote.
    grids = {}
    for j, (populations, ogs) in profiles.items():
        width = len(strata[j])
        grid = matrix(width)
        a, b = [deviations(side, ogs, multiplicity, width) for side in populations]
        for og in ogs:
            for u, x in enumerate(a[og]):
                for v, y in enumerate(b[og]):
                    grid[u][v] += x * y / multiplicity[og]
        if varying(grid):
            grids[j] = grid
    if not grids:
        return Contrast("no_subphase_variation" if observed else "constant_or_missing", strata)
    ogs = sorted({og for j in grids for og in profiles[j][1]})
    return Contrast("informative", strata, grids, ogs)


def components(records):
    """Link windows transitively on the reference and participating physical tracks."""
    owners = {}
    parents = list(range(len(records)))

    def root(i):
        while i != parents[i]:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    for i, (_, chrom, tracks, _) in enumerate(records):
        for key in [(None, chrom), *tracks]:
            a, b = root(i), root(owners.setdefault(key, i))
            parents[max(a, b)] = min(a, b)
    clusters = defaultdict(list)
    for i, (_, _, _, test) in enumerate(records):
        test.cluster = records[root(i)][0]
        clusters[test.cluster].append(test)
    return clusters


def pool(tests):
    """Identical column permutation in a cluster for each stratum rank and width."""
    pooled = {}
    for test in tests:
        for slot, grid in test.grids.items():
            key = slot, len(grid)
            if key not in pooled:
                pooled[key] = matrix(len(grid))
            for i, row in enumerate(grid):
                for j, value in enumerate(row):
                    pooled[key][i][j] += value

    return pooled


def randomize(pooled, seed, count):
    values = [0.0] * (count + 1)
    for key, grid in sorted(pooled.items()):
        rng = random.Random(repr((seed, key)))
        order = list(range(len(grid)))
        for i in range(count + 1):
            if i:
                rng.shuffle(order)
            values[i] += trace(grid, order)
    return values


def enumerate_small(groups, drop, limit):
    """Exact scores, identity first, when cheaper than the requested sample."""
    grids = []
    size = 1
    for key, pooled in groups.items():
        if key == drop:
            continue
        for grid in pooled.values():
            size *= math.factorial(len(grid))
            if size > limit:
                return None
            grids.append(grid)
    options = [[trace(g, order) for order in permutations(range(len(g)))] for g in grids]
    return [math.fsum(row) for row in product(*options)]


def robust_tail(clusters, seed, count):
    """Largest upper tail among the full test and all single-cluster omissions."""
    groups = {key: pool(tests) for key, tests in clusters.items()}
    draws = {}
    p = floor = 0
    exact = 0
    for drop in [None, *groups]:
        values = enumerate_small(groups, drop, count + 1)
        if values is not None:
            exact += 1
        else:
            if not draws:
                draws = {k: randomize(g, (seed, k), count) for k, g in groups.items()}
                total = [math.fsum(row) for row in zip(*draws.values(), strict=True)]
            values = total if drop is None else [t - x for t, x in zip(total, draws[drop], strict=True)]
        exceed = sum(x >= values[0] - 1e-12 for x in values)
        p = max(p, exceed / len(values))
        floor = max(floor, 1 / len(values))
    method = "exact" if not draws else "mixed" if exact else "sampled"
    return p, floor, method


def summarize(records, seed, permutations, unavailable):
    """Use only training observability to count opportunities for panel correction."""
    trained = sum(bool(test.strata) for *_, test in records)
    active = [record for record in records if record[-1].grids]
    clusters = components(active)
    totals = [math.fsum(test.score for test in tests) for tests in clusters.values()]
    score = math.fsum(totals)
    weakest = score - max(totals, default=0.0)
    p = floor = method = None
    if not trained:
        reasons = {test.reason for *_, test in records}
        reason = unavailable or (reasons.pop() if len(reasons) == 1 else "no_eligible_strata")
    elif not active:
        reason = "constant_or_missing"
    elif len(clusters) == 1:
        reason = "single_cluster"
    else:
        p, floor, method = robust_tail(clusters, seed, permutations)
        reason = "tested" if weakest > 1e-12 else "no_distributed_agreement"
    return dict(
        trained_regions=trained,
        regions=len(active),
        chromosomes=len({chrom for _, chrom, _, _ in active}),
        clusters=len(clusters),
        positive_clusters=sum(value > 1e-12 for value in totals),
        ogs=sum(len(test.ogs) for *_, test in active),
        score=score if active else None,
        min_remaining_score=weakest if len(clusters) > 1 else None,
        eligible=int(p is not None),
        reason=reason,
        calibration=method,
        p_floor=floor,
        p=p,
    )
