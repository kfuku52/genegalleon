"""Outcome-blind physical matchings and intervals for their weighted means."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import exp, expm1, inf, isfinite, log, log1p, nextafter, ulp
from operator import attrgetter
from random import Random
from typing import NamedTuple


class Row(NamedTuple):
    row_id: int
    og_id: str
    species_a: str
    species_b: str
    keys: tuple[tuple[str, str], ...]  # Distinct focal (species, chromosome) pairs.


def matchings(rows, seed, branch_id, draws):
    """Yield greedy maximal sets in acceptance order, starting each shuffle afresh."""
    if draws < 1:
        raise ValueError("draws must be positive")
    order = sorted(rows, key=attrgetter("og_id", "species_a", "species_b"))
    if not order:
        return
    rng = Random(f"{seed}:{branch_id}")
    for _ in range(draws):
        shuffled = order.copy()
        rng.shuffle(shuffled)
        accepted, ogs, used = [], set(), set()
        for row in shuffled:
            # A rejection leaves the OG available for a later comparison.
            if row.og_id not in ogs and used.isdisjoint(row.keys):
                accepted.append(row)
                ogs.add(row.og_id)
                used.update(row.keys)
        yield accepted


@dataclass
class Design:
    """Integer numerators over a common denominator of draws."""

    draws: int
    selections: Counter
    keys: dict
    losses: Counter
    stats: dict


def design(rows, seed, branch_id, draws, report=None):
    """Stream the draws once. Retain just inclusion and chromosome totals."""
    selections = Counter()
    n_min, n_max = len(rows), 0
    for number, accepted in enumerate(matchings(rows, seed, branch_id, draws), 1):
        n_min = min(n_min, len(accepted))
        n_max = max(n_max, len(accepted))
        selections.update(row.row_id for row in accepted)
        if report is not None:
            report(number, accepted)

    keys = {}
    losses = Counter()
    matched_ogs = set()
    for row in rows:
        n = selections[row.row_id]
        if n:
            matched_ogs.add(row.og_id)
            keys[row.row_id] = row.keys
            for key in row.keys:
                losses[key] += n
    stats = dict(
        eligible=len(rows),
        n_eligible_ogs=len({row.og_id for row in rows}),
        n_eligible_pairs=len({(row.species_a, row.species_b) for row in rows}),
        n_eligible_chromosomes=len({key for row in rows for key in row.keys}),
        n_min=n_min,
        n_max=n_max,
        n_matched_rows=len(keys),
        n_matched_ogs=len(matched_ogs),
        n_matched_chromosomes=len(losses),
    )
    return Design(draws, selections, keys, losses, stats)


def _term(x, p, delta):
    """x log(x/p), with delta = p - x computed before taking complements."""
    if abs(delta) < x / 2:
        return -x * log1p(delta / x)
    ratio = x / p
    return x * (log(ratio) if isfinite(ratio) else log(x) - log(p))


def _endpoint(x, radius, outside):
    # Each endpoint increases with x. Round the center toward this endpoint.
    x = nextafter(x, outside)
    if x == outside:
        return outside
    inside = x
    while True:
        p = (inside + outside) / 2
        if p == inside or p == outside:
            return outside
        a = _term(x, p, p - x)
        b = _term(1 - x, 1 - p, x - p)
        # Near the center, two first-order terms cancel. Guard at their
        # scale, keeping uncertain points on the inside of the bracket.
        if a + b > radius + 16 * ulp(max(abs(a), abs(b), radius)):
            outside = p
        else:
            inside = p


def interval(successes, mass, tests):
    """Outward endpoints of M KL(s/M || p) <= log(6 tests / 0.05)."""
    if not isinstance(tests, int) or tests < 1:
        raise ValueError("tests must be a positive integer")
    if not isfinite(mass) or not 0 <= successes <= mass:
        raise ValueError("expected finite 0 <= successes <= mass")
    if not mass:
        return 0.0, 1.0
    radius = nextafter(nextafter(log(120 * tests), inf) / float(mass), inf)
    if successes == 0:
        return 0.0, nextafter(-expm1(-radius), 1.0)
    if successes == mass:
        return nextafter(exp(-radius), 0.0), 1.0
    x = float(successes / mass)
    return _endpoint(x, radius, 0.0), _endpoint(x, radius, 1.0)


@lru_cache(maxsize=65536)
def _weighted_interval(hits, total, draws, tests):
    # Many chromosomes remove identical counts. Divide after subtraction,
    # preserving the exact success fraction even for fractional mass.
    return interval(Fraction(hits, draws), Fraction(total, draws), tests)


def profile(plan, positives, tests):
    """Summarize a set of positive eligible row IDs on a fixed design."""
    total = plan.selections.total()
    hits = 0
    lost_hits = Counter()
    for row_id in positives:
        n = plan.selections[row_id]
        hits += n
        if n:
            for key in plan.keys[row_id]:
                lost_hits[key] += n

    stats = dict(
        **plan.stats,
        positives=len(positives),
        draws=plan.draws,
        tests=tests,
        available=int(bool(total)),
        mass=total / plan.draws,
        successes=hits / plan.draws,
        estimate=hits / total if total else "NA",
    )
    if not total:
        return dict(stats, lower="NA", upper="NA", envelope_lower="NA", envelope_upper="NA")

    lower, upper = _weighted_interval(hits, total, plan.draws, tests)
    lo, hi = lower, upper
    # Unselected keys leave the original interval unchanged. Every other
    # deletion removes the same key from all draws, with no replacements.
    for key, lost in plan.losses.items():
        left, right = _weighted_interval(hits - lost_hits[key], total - lost, plan.draws, tests)
        lo, hi = min(lo, left), max(hi, right)
    return dict(stats, lower=lower, upper=upper, envelope_lower=lo, envelope_upper=hi)
