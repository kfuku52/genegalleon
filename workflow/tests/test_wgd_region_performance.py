"""Exact regression checks for the regional calibration shortcuts."""

import math
import random
import sys
from collections import defaultdict
from itertools import permutations
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
import wgd_region_mixture as mixture  # noqa: E402


def bisect_fit(ratios):
    """Direct 36-step fit, with no interpolation or tolerance."""
    diffs = [r - 1 for r in ratios if r != 1]
    if not diffs:
        return None, 0.0
    if math.fsum(diffs) <= 0:
        return 0.0, 0.0
    if min(ratios) > 0 and math.fsum(1 - 1 / r for r in ratios) >= 0:
        return 1.0, math.fsum(math.log(r) for r in ratios)
    lo, hi = 0.0, 1.0
    for _ in range(36):
        mid = (lo + hi) / 2
        if math.fsum(d / (1 + mid * d) for d in diffs) > 0:
            lo = mid
        else:
            hi = mid
    return mid, math.fsum(math.log((1 - mid) + mid * r) for r in ratios)


@pytest.mark.parametrize(
    "ratios",
    [
        [],
        [1, 1.0],
        [0, 0.5, 1.0],
        [0.5, 1.5],
        [2, 2, 0.5],
        [3, 0],
        [2, 0.5],
        [2, math.nextafter(0.5, 0)],
        [2, math.nextafter(0.5, 1)],
        [math.nextafter(2, 3), 0],
        [2, 2, math.nextafter(0.5, 0)],
        [math.nextafter(1, 0), math.nextafter(1, 2)],
        [1e300, 1e-300, 1, 0, 2],
        [math.ulp(0.0), 1e250, 1e100],
        [0] + [1e12] * 149,
        [1e12] + [0] * 149,
    ],
)
def test_fit_grid_and_boundaries(ratios):
    assert mixture.fit(ratios) == bisect_fit(ratios)


def test_fits_with_mixed_scales_and_repeats():
    rng = random.Random(83)
    for _ in range(100):
        ratios = [rng.choice((0, 1, rng.uniform(0, 2), 10 ** rng.uniform(-12, 12))) for _ in range(53)]
        assert mixture.fit(ratios) == bisect_fit(ratios)


def match(k, shift, quality):
    grid = [[(2 if (i + shift) % k == j else -1) / (i + 1) for j in range(k)] for i in range(k)]
    return SimpleNamespace(grid=grid, quality=quality, ogs=["test"])


@pytest.mark.parametrize("k", [2, 3, 4, 6, 7])
def test_draw_order_and_tied_support(k):
    m = match(k, 1, 0.55)
    orders = [list(range(k)), list(reversed(range(k))), [*range(1, k), 0]] * 3
    obs = mixture.statistic(m.grid, range(k))
    draws = [mixture.statistic(m.grid, order) for order in orders]
    support = [mixture.statistic(m.grid, p) for p in permutations(range(k))] if k <= 6 else [obs, *draws]
    ratios = mixture.tilt(support, m.quality)
    p = sum(s >= obs for s in support) / len(support)
    expected = mixture.Region("a", obs, ratios[obs], draws, [ratios[s] for s in draws], p)
    assert mixture.evaluate(m, orders, "a") == expected
    cal = mixture.Calibration(23, "test", len(orders))
    region = cal.add("a", m)
    assert region == mixture.evaluate(m, cal.orders["a", k], "a")


def test_score_lookup_preserves_direct_order_indexing():
    m = match(2, 0, 1)
    assert mixture.evaluate(m, [[-2, -1]], "a") == mixture.evaluate(m, [[0, 1]], "a")
    with pytest.raises(ValueError):
        mixture.evaluate(m, [[0]], "a")
    with pytest.raises(TypeError):
        mixture.evaluate(m, [[0.0, 1.0]], "a")


def test_nonfinite_score_cannot_match_a_cached_nan_by_identity():
    m = match(2, 0, 1)
    m.grid[0][0] = math.nan
    with pytest.raises(KeyError):
        mixture.evaluate(m, [[0, 1]], "a")
    with pytest.raises(KeyError):
        mixture.Calibration(23, "test", 5).add("a", m)


def direct_evidence(chroms, ratios):
    fraction, peak = bisect_fit(ratios)
    totals = defaultdict(float)
    if fraction:
        for chrom, r in zip(chroms, ratios, strict=True):
            totals[chrom] += math.log((1 - fraction) + fraction * r)
    return fraction, peak, max(0, peak - max(totals.values(), default=0))


def test_seeded_calibration_and_report_values():
    seed, branch, draws = 19, "mixed", 79
    cal = mixture.Calibration(seed, branch, draws)
    blocks = defaultdict(list)
    for i, chrom in enumerate("abcde"):
        for k, shift in ((2, 0), (3 + i % 2, 0), (2, 1)):
            region = cal.add(chrom, match(k, shift, (i + 3) / 7))
            blocks[chrom].append(region.ratio)
    for (chrom, k), orders in cal.orders.items():
        streams = [random.Random(repr((seed, branch, chrom, i))) for i in range(k)]
        assert orders == [sorted(range(k), key=lambda j: streams[j].random()) for _ in range(draws)]

    chroms = [r.chrom for r in cal.regions]
    ratios = [r.ratio for r in cal.regions]
    fraction, peak, trimmed = direct_evidence(chroms, ratios)
    assert 0 < fraction < 1
    total = math.fsum(r.observed for r in cal.regions)
    raw, ll, robust = [], [], []
    for i in range(draws):
        raw.append(math.fsum(r.null[i] for r in cal.regions))
        values = [r.ratios[i] for r in cal.regions]
        expected = direct_evidence(chroms, values)
        assert mixture.evidence(chroms, values) == expected
        ll.append(expected[1])
        robust.append(expected[2])

    def tail(samples, observed):
        return (1 + sum(s >= observed - 1e-12 for s in samples)) / (1 + draws)

    rng = random.Random(repr((seed, branch, "bootstrap")))
    boot = []
    for _ in range(draws):
        resample = rng.choices(list(blocks.values()), k=len(blocks))
        boot.append(bisect_fit([r for block in resample for r in block])[0])
    boot.sort()
    index = int(draws * 0.025)
    low, high = mixture.interval(ratios, fraction, peak)
    assert cal.summary() == dict(
        informative_regions=len(ratios),
        chromosomes=len(blocks),
        phase_score=total,
        phase_p=tail(raw, total),
        fraction=fraction,
        profile_low=low,
        profile_high=high,
        bootstrap_low=boot[index],
        bootstrap_high=boot[-index - 1],
        log_lr=peak,
        mixture_p=tail(ll, peak),
        trimmed_log_lr=trimmed,
        robust_p=tail(robust, trimmed),
    )
    for region in cal.regions:
        signal = fraction * region.ratio
        assert region.posterior == signal / (1 - fraction + signal)


def test_flat_bootstrap_resamples_keep_both_bounds():
    regions = [SimpleNamespace(chrom=c, ratio=r) for c, r in (("a", 1), ("b", 2), ("b", 0.5))]
    assert mixture.cluster_interval(regions, 17, 99) == (0, 1)


def test_bootstrap_preserves_invalid_likelihood_error():
    regions = [SimpleNamespace(chrom=c, ratio=r) for c in "ab" for r in (10, -2)]
    with pytest.raises(ValueError):
        mixture.cluster_interval(regions, 17, 1)
