"""Branch effects and inclusive min-P calibration for partial foreground support."""

import json
from decimal import Decimal

import numpy as np
from scipy.special import stdtr

SCORE_DECIMALS = 12


def _combine(left, right):
    """Combine two independent Gaussian observations of a node value."""
    x, vx = left
    y, vy = right
    weight = vx / (vx + vy)
    return x + weight * (y - x), weight * vy


def branch_changes(tree, counts):
    """Return OG-by-edge mean increments and signed posterior probabilities.

    Brownian log1p dosage, flat root and log-uniform diffusion variance.
    Messages carry one mean per OG and a shared variance per unit diffusion.
    """
    n = len(tree.names)
    length = tree.lengths / tree.height
    inside = [(x, 0.0) for x in np.log1p(counts.T)]
    ss = np.zeros(len(counts))

    def at_parent(i):
        mean, var = inside[i]
        return mean, var + length[i]

    # Independent contrasts give the residual sum of squares for each OG.
    for a, b in tree.children:
        left, right = at_parent(a), at_parent(b)
        ss += (left[0] - right[0]) ** 2 / (left[1] + right[1])
        inside.append(_combine(left, right))

    # For each edge, contrast its child subtree with *all* other tips at
    # its parent. Condition the increment on that noisy endpoint difference.
    outside = [None] * len(inside)
    effects = np.empty((len(length), len(counts)))
    variance = np.empty(len(length))
    for parent in range(len(inside) - 1, n - 1, -1):
        a, b = tree.children[parent - n]
        for child, sibling in ((a, b), (b, a)):
            other = at_parent(sibling)
            if outside[parent] is not None:
                other = _combine(other, outside[parent])
            mean, var = inside[child]
            error = var + other[1]
            weight = length[child] / (length[child] + error)
            effects[child] = weight * (mean - other[0])
            variance[child] = weight * error
            outside[child] = other[0], other[1] + length[child]

    # Integrating the diffusion variance gives a Student t with n-1 df.
    # A constant OG has no contrasts and is assigned exactly zero support.
    scale = np.sqrt(variance[:, None] * (ss / (n - 1)))
    z = np.divide(effects, scale, out=np.zeros_like(effects), where=ss > 0)
    scores = 2 * stdtr(n - 1, z) - 1
    if not np.isfinite(scores).all() or not np.isfinite(effects).all():
        raise ValueError("Non-finite branch fit. Check tree lengths and copy numbers.")
    return effects.T, np.round(scores.T, SCORE_DECIMALS)


def _join_intervals(left, right):
    """Minimize the sum of distances to two optimal integer intervals."""
    lo = np.maximum(left[0], right[0])
    hi = np.minimum(left[1], right[1])
    # Intersection if they overlap, otherwise the entire gap between them.
    return np.minimum(lo, hi), np.maximum(lo, hi)


def wagner_gaps(tree, counts):
    """Largest signed change possible on each edge in any minimum-cost history.

    Cutting an edge leaves two independent subtrees. A subtree with optimal
    interval I sends its neighbor the minimum cost plus distance to I under
    unit cost per copy. Only I is needed to combine messages.
    """
    n = len(tree.names)
    # Count matrices can have an unsigned dtype, but a gap can be negative.
    counts = counts.astype(np.result_type(counts.dtype, np.int64), copy=False)
    inside = [(x, x) for x in counts.T]
    for a, b in tree.children:
        inside.append(_join_intervals(inside[a], inside[b]))

    # outside[child] describes the parent endpoint with this edge removed.
    # At the root a single sibling supplies the whole complementary interval.
    outside = [None] * len(inside)
    gaps = np.empty((len(tree.lengths), len(counts)), dtype=counts.dtype)
    for parent in range(len(inside) - 1, n - 1, -1):
        a, b = tree.children[parent - n]
        for child, sibling in ((a, b), (b, a)):
            other = inside[sibling]
            if outside[parent] is not None:
                other = _join_intervals(other, outside[parent])
            outside[child] = other
            child_lo, child_hi = inside[child]
            parent_lo, parent_hi = other
            gaps[child] = np.maximum(child_lo - parent_hi, 0) - np.maximum(parent_lo - child_hi, 0)
    return gaps.T


def branch_support(tree, counts, rule):
    """Score all edges once, before selecting any observed or simulated stems."""
    effects, raw = branch_changes(tree, counts)
    gaps = wagner_gaps(tree, counts)
    if rule == "wagner":
        scores = np.where(raw * gaps > 0, raw, 0.0)
    elif rule == "brownian":
        scores = raw
    else:
        raise ValueError(f"Unknown support rule: {rule}")
    return effects, raw, gaps, scores


class StemPool:
    """The observed pattern and all null draws, compressed without losing ties."""

    def __init__(self, observed, draws):
        self.observed = np.asarray(observed)
        self.total = len(draws) + 1
        patterns = np.vstack([self.observed, draws])
        patterns.sort(axis=1)
        self.stems, index, self.weights = np.unique(patterns, axis=0, return_inverse=True, return_counts=True)
        self.row = index.reshape(-1)[0]


def _calibrate_components(components, minima, pool):
    """Evaluate the weighted min-P CDF at each observed marginal tail count."""
    thresholds, index = np.unique([c["tail_count"] for c in components], return_inverse=True)
    # Bin each pattern at the first threshold that includes it. Larger
    # minima go in an unused final bin. Keep counts integral until division.
    bins = np.searchsorted(thresholds, minima, side="left")
    cumulative = np.bincount(bins, weights=pool.weights, minlength=len(thresholds)).astype(int).cumsum()
    for component, i in zip(components, index, strict=True):
        component["p_component_calibrated"] = cumulative[i] / pool.total


def _winner_fields(winners):
    directions = {v["direction"] for v in winners}
    return dict(
        direction="both" if len(directions) == 2 else next(iter(directions), "none"),
        best_k=",".join(map(str, sorted({v["k"] for v in winners}))),
        n_best=len(winners),
        winners=json.dumps(winners, separators=(",", ":")),
    )


def scan(scores, pool, sizes, auto=False):
    """Re-select the top k stems in every pattern, then rank the best tail.

    In auto mode calibrate all components now and leave winners empty until
    select_auto has the catalog cutoff. A tie can span every searched size.
    """
    observed = scores[pool.observed]
    total = pool.total
    # Every order statistic is either zero or an edge magnitude. Integer
    # codes allow exact inclusive ranks by histogram, with one sort per OG.
    values, codes = np.unique(np.abs(np.append(scores, 0.0)), return_inverse=True)
    ordered = None
    if len(values) > 1:
        signed = codes[:-1] * np.sign(scores).astype(int)
        ordered = signed[pool.stems]
        ordered.sort(axis=1)
    minima = np.full(len(pool.weights), total, dtype=int)
    components = []
    for direction, sign in (("increase", 1), ("decrease", -1)):
        for k in sizes:
            stat, tail, mean = 0.0, total, 0.0
            if ordered is not None:
                column = ordered[:, -k] if sign == 1 else -ordered[:, k - 1]
                ranks = np.maximum(column, 0)
                histogram = np.bincount(ranks, weights=pool.weights, minlength=len(values))
                tails = histogram[::-1].cumsum()[::-1].astype(int)[ranks]
                np.minimum(minima, tails, out=minima)
                stat, tail = values[ranks[pool.row]], tails[pool.row]
                mean = (histogram @ values - stat) / (total - 1)
            # IDs are 1-based in canonical foreground order. Never select
            # an arbitrary subset of stems tied at a positive boundary.
            supported = (np.flatnonzero(sign * observed >= stat) + 1).tolist() if stat > 0 else []
            tied = np.flatnonzero(sign * observed == stat) + 1 if stat > 0 else []
            components.append(
                dict(
                    direction=direction,
                    k=int(k),
                    statistic=stat,
                    null_mean=mean,
                    tail_count=int(tail),
                    p_component=tail / total,
                    n_supported=len(supported),
                    supported_ids=supported,
                    boundary_ids=",".join(map(str, tied)),
                )
            )

    best = minima[pool.row]
    if auto:
        _calibrate_components(components, minima, pool)
    winners = []
    for component in components:
        component["is_best"] = int(not auto and best < total and component["tail_count"] == best)
        if component["is_best"]:
            winners.append({key: component[key] for key in ("direction", "k", "supported_ids")})
        component["supported_ids"] = ",".join(map(str, component["supported_ids"]))
    if best < total:
        status = "tested"
    elif any(v["statistic"] > 0 for v in components):
        status = "uninformative"
    else:
        status = "no_support"
    summary = dict(
        status=status,
        foreground_clades=len(observed),
        n_increase=int((observed > 0).sum()),
        n_decrease=int((observed < 0).sum()),
        **_winner_fields(winners),
        min_p=best / total,
        p=pool.weights[minima <= best].sum() / total,
    )
    return summary, components


def step_up_cutoff(pvalues, alpha, adjustment="bh"):
    """Critical value at the largest passing OG rank, or zero for no rejections."""
    m = len(pvalues)
    # Round once to the precision of the reported P values. In particular,
    # multiplying and dividing alpha in binary can lose equality at a boundary.
    step = Decimal(str(alpha)) / m
    if adjustment == "by":
        step /= sum(Decimal(1) / i for i in range(1, m + 1))
    elif adjustment != "bh":
        raise ValueError(f"Unknown adjustment: {adjustment}")
    ordered = sorted(pvalues)
    for rank in range(m, 0, -1):
        cutoff = float(step * rank)
        if ordered[rank - 1] <= cutoff:
            return cutoff
    return 0.0


def select_auto(components, cutoff):
    """Flag all passing directions at the largest passing k and summarize them."""
    passing = [c for c in components if c["p_component_calibrated"] <= cutoff]
    largest = max((c["k"] for c in passing), default=None)
    selected = [c for c in passing if c["k"] == largest]
    for component in components:
        component["is_best"] = 0
    winners = []
    for component in selected:
        component["is_best"] = 1
        winners.append(
            dict(
                direction=component["direction"],
                k=component["k"],
                supported_ids=list(map(int, component["supported_ids"].split(","))),
            )
        )
    return dict(
        **_winner_fields(winners),
        selected_p=min((c["p_component_calibrated"] for c in selected), default=""),
    )
