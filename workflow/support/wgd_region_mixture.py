"""Conditional copy permutations and a two-component regional likelihood."""

import math
import random
from collections import defaultdict
from dataclasses import dataclass
from itertools import permutations
from statistics import NormalDist


def statistic(grid, order):
    return round(math.fsum(row[j] for row, j in zip(grid, order, strict=True)), 12)


def tilt(scores, quality):
    """Likelihood ratios vs uniform assignments. Integrate exp(-strength) on (0,1)."""
    top = max(scores)
    ratios = dict.fromkeys(sorted(set(scores)), 0.0)
    # Midpoint quadrature. Center at max for numerical stability.
    steps = 32
    for i in range(steps):
        q = (i + 0.5) / steps
        weights = {s: q ** ((top - s) * quality) for s in ratios}
        norm = math.fsum(weights[s] for s in scores) / len(scores)
        for s, w in weights.items():
            ratios[s] += w / norm / steps
    return ratios


@dataclass
class Region:
    chrom: str
    observed: float
    ratio: float
    null: list
    ratios: list
    p: float
    posterior: float | None = None


def evaluate(match, orders, chrom):
    """Condition on training, complete within-daughter profiles and observability."""
    grid = match.grid
    k = len(grid)
    if not match.ogs or k < 2:
        return None
    obs = statistic(grid, range(k))
    draws = [statistic(grid, order) for order in orders]
    support = [statistic(grid, p) for p in permutations(range(k))] if k <= 6 else [obs, *draws]
    if min(support) == max(support):
        return None
    ratios = tilt(support, match.quality)
    p = sum(s >= obs for s in support) / len(support)
    return Region(chrom, obs, ratios[obs], draws, [ratios[t] for t in draws], p)


def loglik(ratios, fraction):
    return math.fsum(math.log((1 - fraction) + fraction * r) if fraction < 1 or r else -math.inf for r in ratios)


def fit(ratios):
    """Concave profile in shared fraction. Return NA for a flat likelihood."""
    diffs = [r - 1 for r in ratios if r != 1]
    if not diffs:
        return None, 0.0
    if math.fsum(diffs) <= 0:
        return 0.0, 0.0
    if min(ratios) > 0 and math.fsum(1 - 1 / r for r in ratios) >= 0:
        return 1.0, loglik(ratios, 1)
    lo, hi = 0.0, 1.0
    for _ in range(36):
        mid = (lo + hi) / 2
        if math.fsum(d / (1 + mid * d) for d in diffs) > 0:
            lo = mid
        else:
            hi = mid
    return mid, loglik(ratios, mid)


def interval(ratios, estimate, peak):
    if estimate is None:
        return 0, 1
    cutoff = peak - NormalDist().inv_cdf(0.975) ** 2 / 2

    def bound(edge):
        ok = estimate
        if loglik(ratios, edge) >= cutoff:
            return edge
        for _ in range(40):
            mid = (ok + edge) / 2
            if loglik(ratios, mid) >= cutoff:
                ok = mid
            else:
                edge = mid
        return ok

    return bound(0), bound(1)


def evidence(chroms, ratios):
    fraction, peak = fit(ratios)
    by_chrom = defaultdict(float)
    if fraction:
        for chrom, r in zip(chroms, ratios, strict=True):
            by_chrom[chrom] += math.log((1 - fraction) + fraction * r)
    # Evaluate at the common fit after subtracting the strongest chromosome.
    trimmed = max(0, peak - max(by_chrom.values(), default=0))
    return fraction, peak, trimmed


def cluster_interval(regions, seed, draws):
    """Chromosome bootstrap. Count flat resamples as compatible with either endpoint."""
    by_chrom = defaultdict(list)
    for r in regions:
        by_chrom[r.chrom].append(r.ratio)
    blocks = list(by_chrom.values())
    if len(blocks) < 2:
        return None, None
    rng = random.Random(seed)
    bounds = []
    for _ in range(draws):
        resample = rng.choices(blocks, k=len(blocks))
        p, _ = fit([r for block in resample for r in block])
        bounds.append((0, 1) if p is None else (p, p))
    lower, upper = zip(*bounds, strict=True)
    tail = int(draws * 0.025)
    return sorted(lower)[tail], sorted(upper)[-tail - 1]


class Calibration:
    def __init__(self, seed, branch, permutations):
        self.seed = seed
        self.branch = branch
        self.permutations = permutations
        self.orders = {}
        self.regions = []

    def add(self, chrom, match):
        k = len(match.grid)
        if k < 2 or not match.ogs:
            return None
        if (chrom, k) not in self.orders:
            # One random priority per phase per chromosome and replicate, even
            # when the set of observable phases changes between adjacent windows.
            streams = [random.Random(repr((self.seed, self.branch, chrom, i))) for i in range(k)]
            self.orders[chrom, k] = [
                sorted(range(k), key=[rng.random() for rng in streams].__getitem__) for _ in range(self.permutations)
            ]
        region = evaluate(match, self.orders[chrom, k], chrom)
        if region:
            self.regions.append(region)
        return region

    def summary(self):
        regions = self.regions
        chroms = [r.chrom for r in regions]
        ratios = [r.ratio for r in regions]
        fraction, peak, trimmed = evidence(chroms, ratios)
        low, high = interval(ratios, fraction, peak)
        boot = cluster_interval(regions, repr((self.seed, self.branch, "bootstrap")), self.permutations)
        total = math.fsum(r.observed for r in regions)
        exceed = [1, 1, 1]
        if regions:
            for i in range(self.permutations):
                raw = math.fsum(r.null[i] for r in regions)
                _, ll, robust = evidence(chroms, [r.ratios[i] for r in regions])
                for j, (draw, observed) in enumerate(zip((raw, ll, robust), (total, peak, trimmed), strict=True)):
                    exceed[j] += draw >= observed - 1e-12
        if fraction is not None:
            for region in regions:
                signal = fraction * region.ratio
                region.posterior = signal / (1 - fraction + signal)
        raw_p, mixture_p, robust_p = [n / (1 + self.permutations) if regions else None for n in exceed]
        return dict(
            informative_regions=len(regions),
            chromosomes=len(set(chroms)),
            phase_score=total,
            phase_p=raw_p,
            fraction=fraction,
            profile_low=low,
            profile_high=high,
            bootstrap_low=boot[0],
            bootstrap_high=boot[1],
            log_lr=peak,
            mixture_p=mixture_p,
            trimmed_log_lr=trimmed,
            robust_p=robust_p,
        )
