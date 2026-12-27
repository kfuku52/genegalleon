"""Conditional copy permutations and a two-component regional likelihood."""

import math
import random
from collections import defaultdict
from dataclasses import dataclass
from itertools import permutations
from operator import index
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
    return _evaluate(match, orders, chrom, generated=False)


def _evaluate(match, orders, chrom, *, generated):
    grid = match.grid
    k = len(grid)
    if not match.ogs or k < 2:
        return None
    # Score each enumerated assignment once. Keep ties in the support
    # and look up draws in their original order, including repeats.
    scores = {p: statistic(grid, p) for p in permutations(range(k))} if k <= 6 else {}
    if scores and all(map(math.isfinite, scores.values())):
        obs = scores[tuple(range(k))]
        if generated:
            # Calibration constructs each order by sorting range(k).
            draws = [scores[tuple(order)] for order in orders]
        else:
            draws = []
            for order in orders:
                # Direct calls must still reject floats and support negative indices.
                key = tuple(map(index, order))
                score = scores.get(key)
                draws.append(score if score is not None else statistic(grid, key))
    else:
        # Evaluate nonfinite scores separately as before. Reusing a NaN
        # object would change dictionary lookups in the likelihood ratios.
        obs = statistic(grid, range(k))
        draws = [statistic(grid, order) for order in orders]
    support = scores.values() if scores else [obs, *draws]
    if min(support) == max(support):
        return None
    ratios = tilt(support, match.quality)
    p = sum(s >= obs for s in support) / len(support)
    return Region(chrom, obs, ratios[obs], draws, [ratios[t] for t in draws], p)


def loglik(ratios, fraction):
    return math.fsum(math.log((1 - fraction) + fraction * r) if fraction < 1 or r else -math.inf for r in ratios)


def _grid_fraction(diffs, at_zero):
    # After 35 bisections the endpoints are adjacent multiples of 2**-35.
    # The reference returns their midpoint (step 36), even for an exact tie.
    scale = 1 << 35
    lo, hi = 0, scale
    previous, previous_score = 0, at_zero
    probe = scale // 2
    attempts = 0
    while True:
        mid = probe / scale
        score = math.fsum(d / (1.0 + mid * d) for d in diffs)
        if score > 0:
            lo = probe
        else:
            hi = probe
        if hi - lo == 1:
            return (lo + hi) / (2 * scale)

        # A secant step only proposes a grid point. The same monotone
        # score test above certifies both ends. Fall back to bisection.
        next_probe = (lo + hi) // 2
        if attempts < 12 and score != previous_score:
            guess = probe + round((probe - previous) * score / (previous_score - score))
            if lo <= guess <= hi:
                next_probe = min(hi - 1, max(lo + 1, guess))
        previous, previous_score = probe, score
        probe = next_probe
        attempts += 1


def _fraction(ratios):
    diffs = [r - 1 for r in ratios if r != 1]
    if not diffs:
        return None
    at_zero = math.fsum(diffs)
    if at_zero <= 0:
        return 0.0
    minimum = min(ratios)
    if minimum > 0 and math.fsum(1 - 1 / r for r in ratios) >= 0:
        return 1.0
    if minimum >= 0 and math.isfinite(at_zero):
        return _grid_fraction(diffs, at_zero)
    # Retain the original evaluation order outside the finite ratio domain.
    lo, hi = 0.0, 1.0
    for _ in range(36):
        mid = (lo + hi) / 2
        if math.fsum(d / (1 + mid * d) for d in diffs) > 0:
            lo = mid
        else:
            hi = mid
    # Invalid ratios can make the logarithm fail even in a bootstrap
    # resample that only needs the fraction.
    loglik(ratios, mid)
    return mid


def fit(ratios):
    """Concave profile in shared fraction. Return NA for a flat likelihood."""
    fraction = _fraction(ratios)
    if fraction == 1:
        return 1.0, loglik(ratios, 1)
    return fraction, loglik(ratios, fraction) if fraction else 0.0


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
    fraction = _fraction(ratios)
    if not fraction:
        return fraction, 0.0, 0
    # Reuse the terms, preserving fsum for the peak and the original
    # left-to-right additions within each chromosome.
    base = 1 - fraction
    terms = [math.log(base + fraction * r) for r in ratios]
    peak = math.fsum(terms)
    by_chrom = defaultdict(float)
    for chrom, term in zip(chroms, terms, strict=True):
        by_chrom[chrom] += term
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
        p = _fraction([r for block in resample for r in block])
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
        region = _evaluate(match, self.orders[chrom, k], chrom, generated=True)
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
