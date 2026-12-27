"""Induced co-block graphs and conditional moments for WGD diagnostics."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from fractions import Fraction
from math import comb
from typing import NamedTuple

METRICS = (
    "eligible",
    "placed",
    "with_neighbors",
    "corroborated",
    "edges",
    "H",
    "expected_H",
    "expected_corroborated",
)
OG_METRICS = (
    "eligible_ogs",
    "placed_ogs",
    "corroborated_ogs",
    "both_daughters_ogs",
    "min_corroborated_ogs_after_chromosome",
)


class Local(NamedTuple):
    degree: int
    placed_neighbors: int
    corroborated: int


def moments(degrees, k):
    """Use the degree histogram of one stratum, including isolates."""
    n = sum(degrees.values())
    m = sum(d * count for d, count in degrees.items()) // 2
    t = sum(comb(d, 2) * count for d, count in degrees.items())

    def h(j):
        return Fraction(comb(k, j), comb(n, j)) if k >= j else Fraction(0)

    expected = m * h(2)
    second = expected + 2 * t * h(3) + (m * (m - 1) - 2 * t) * h(4)
    corroborated = Fraction(0)
    if k:
        # For a placed vertex, count subsets missing its entire neighborhood.
        denominator = comb(n - 1, k - 1)
        missed = sum(count * comb(n - 1 - d, k - 1) for d, count in degrees.items())
        corroborated = Fraction(k * (n * denominator - missed), n * denominator)
    return m, expected, second - expected**2, corroborated


def neighborhood(og, incidence, vertices, hits):
    # Union only blocks containing this vertex. Never follow a neighbor's links.
    adjacent = set()
    for block in incidence.get(og, ()):
        adjacent.update(block)
    adjacent.discard(og)
    adjacent.intersection_update(vertices)
    placed = len(adjacent & hits)
    return Local(len(adjacent), placed, int(og in hits and placed > 0))


def measure(eligible, placed, incidence, *, exact):
    """Rebuild the induced graph separately for each species and variant."""
    strata = defaultdict(set)
    for og, pair in eligible.items():
        if not exact or pair.copies == 2:
            # read_candidates orders the two spans by chromosome first.
            strata[pair.chrom_x, pair.chrom_y].add(og)

    local, totals = {}, Counter()
    for vertices in strata.values():
        hits = vertices & placed
        degrees = Counter()
        twice_h = corroborated = 0
        for og in vertices:
            row = neighborhood(og, incidence, vertices, hits)
            local[og] = row
            degrees[row.degree] += 1
            if og in hits:
                twice_h += row.placed_neighbors
                corroborated += row.corroborated
        m, expected, variance, expected_corroborated = moments(degrees, len(hits))
        totals.update(
            eligible=len(vertices),
            placed=len(hits),
            with_neighbors=len(vertices) - degrees[0],
            corroborated=corroborated,
            edges=m,
            H=twice_h // 2,
            expected_H=expected,
            variance_H=variance,
            expected_corroborated=expected_corroborated,
        )
    return local, totals


@dataclass
class BranchSummary:
    totals: Counter = field(default_factory=Counter)
    eligible: set = field(default_factory=set)
    placed: set = field(default_factory=set)
    by_daughter: dict = field(default_factory=lambda: {"A": set(), "B": set()})
    sole_pair: dict = field(default_factory=dict)

    def add(self, daughter, eligible, placed, local, totals):
        # Only counts and expectations are additive across species here.
        for key in METRICS:
            self.totals[key] += totals[key]
        self.eligible.update(local)
        self.placed.update(placed.intersection(local))
        for og, row in local.items():
            if row.corroborated:
                self.by_daughter[daughter].add(og)
                # A second species makes the OG immune to one local deletion.
                self.sole_pair[og] = None if og in self.sole_pair else eligible[og]

    def row(self):
        losses = Counter()
        for pair in self.sole_pair.values():
            if pair is not None:
                for chrom in {pair.chrom_x, pair.chrom_y}:
                    losses[pair.species, chrom] += 1
        yield from (self.totals[key] for key in METRICS)
        yield len(self.eligible)
        yield len(self.placed)
        yield len(self.sole_pair)
        yield len(self.by_daughter["A"] & self.by_daughter["B"])
        yield len(self.sole_pair) - max(losses.values(), default=0)
