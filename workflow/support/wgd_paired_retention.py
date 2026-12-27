"""Within-species homologs, label-invariant retention association and linked reversals."""

import math
import random
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, product

import wgd_multiway as multi

# Quantize once per window. All sums, deletions and comparisons then use integers.
SCALE = 10**10


@dataclass(frozen=True)
class Pair:
    tracks: tuple
    span: tuple


@dataclass(frozen=True)
class Plan:
    reason: str
    assignments: list
    pairs: list


def fit(window, daughter, sister):
    """Freeze all four-track contrasts using only physical blocks and training ranges."""
    sides = [defaultdict(list), defaultdict(list)]
    for x in window.blocks:
        if (x.species in daughter or x.species in sister) and x.train:
            sides[int(x.species in sister)][x.species].append(x)

    assignments, bounds = [], {}
    homologs = [[], []]
    for side, groups in enumerate(sides):
        for species in sorted(groups):
            # Physical order only defines how to read the two bits in the audit.
            blocks = sorted(groups[species], key=lambda x: x.copy)
            for x in blocks:
                starts = [window.order[g] for g in x.train]
                bounds[x] = min(starts), max(starts)
                assignments.append((side, species, x.copy, x.chrom, *bounds[x]))
            homologs[side].extend((x, y) for x, y in combinations(blocks, 2) if multi.homologs(x, y, window.order))

    pairs = []
    for tracks in product(*homologs):
        ranges = [bounds[x] for group in tracks for x in group]
        span = max(lo for lo, _ in ranges), min(hi for _, hi in ranges)
        if span[0] < span[1]:
            pairs.append(Pair(tracks, span))
    if pairs:
        reason = "trained"
    elif not sides[0]:
        reason = "no_daughter_projection"
    elif not sides[1]:
        reason = "no_sister_projection"
    elif not all(homologs):
        reason = "no_shared_homologs"
    else:
        reason = "no_common_span"
    return Plan(reason, assignments, pairs)


def compare(pair, order, positions, ordered):
    """Compute n times squared binary correlation in each order on the same OGs."""
    (x1, x2), (y1, y2) = pair.tracks
    lo, hi = pair.span
    profile = []
    for g in ordered:
        if g in order or not lo <= positions[g] <= hi:
            continue
        first_x, first_y = g in x1.test, g in y1.test
        if first_x != (g in x2.test) and first_y != (g in y2.test):
            profile.append([g, positions[g], int(first_x), int(first_y)])
    report = dict(
        species=(x1.species, y1.species),
        tracks=[(p.copy, q.copy) for p, q in pair.tracks],
        span=pair.span,
        profile=profile,
    )
    n = len(profile)
    if n < 2:
        return dict(report, reason="insufficient_comparable_ogs")
    left = [row[2] for row in profile]
    right = [row[3] for row in profile]
    a, b = sum(left), sum(right)
    denominator = a * (n - a) * b * (n - b)
    if not denominator:
        return dict(report, reason="constant_profile")

    def association(sister):
        k = math.sumprod(left, sister)
        return n * (n * k - a * b) ** 2 / denominator

    observed, reverse = association(right), association(reversed(right))
    return dict(report, reason="variable", observed=observed, reversed=reverse, score=observed - reverse)


@dataclass
class Result:
    reason: str
    profiles: list
    physical: set
    ogs: list
    observed: int | None = None
    reverse: int | None = None

    @property
    def score(self):
        return None if self.observed is None else self.observed - self.reverse


def evaluate(plan, order, positions):
    """Average over variable contrasts within species pairs, then over species pairs."""
    counts = Counter(positions.values())
    ordered = [g for g in sorted(positions, key=positions.get) if counts[positions[g]] == 1]
    profiles = []
    groups = defaultdict(list)
    physical, ogs = set(), set()
    for pair in plan.pairs:
        result = compare(pair, order, positions, ordered)
        profiles.append(result)
        if result["reason"] == "variable":
            groups[result["species"]].append(result)
            physical.update((x.species, x.chrom) for group in pair.tracks for x in group)
            ogs.update(row[0] for row in result["profile"])
    if not groups:
        reason = plan.reason
        if profiles:
            reasons = {r["reason"] for r in profiles}
            reason = "constant_profile" if "constant_profile" in reasons else profiles[0]["reason"]
        return Result(reason, profiles, physical, [])

    def average(key):
        means = (math.fsum(r[key] for r in group) / len(group) for group in groups.values())
        return round(math.fsum(means) / len(groups) * SCALE)

    observed, reverse = average("observed"), average("reversed")
    reason = "informative" if observed != reverse else "reversal_tie"
    return Result(reason, profiles, physical, sorted(ogs, key=positions.get), observed, reverse)


def changes_between_draws(names, seed, permutations, exact):
    """Yield just the columns changing sign, starting at the identity."""
    if exact:
        # Reflected Gray order visits every assignment once, flipping one bit.
        yield ()
        for i in range(1, 1 << len(names)):
            yield ((i & -i).bit_length() - 1,)
    else:
        # One stream per chromosome also couples shared parts of both assays.
        streams = [random.Random(repr((seed, "paired_retention", c))) for c in names]
        previous = [0] * len(names)
        for _ in range(permutations):
            current = [rng.getrandbits(1) for rng in streams]
            yield [i for i, bit in enumerate(current) if bit != previous[i]]
            previous = current


def tail(full, losses, observed, seed, permutations):
    """Randomize one statistic. A cancelled chromosome can matter after deletion."""
    # Sparse columns of deleted scores, one column per reference chromosome.
    # Identical deletions have the same effect under every combination of flips.
    unique = sorted({tuple(sorted((c, x) for c, x in lost.items() if x)) for lost in losses.values()})
    changes = defaultdict(list)
    for j, row in enumerate(unique):
        for chrom, x in row:
            # A sign change replaces x with -x or vice versa.
            changes[chrom].append((j, 2 * x))
    # The first Gray-code bit changes most often. Put the sparsest columns first.
    names = sorted(changes.keys() | {c for c, x in full.items() if x}, key=lambda c: (len(changes[c]), c))
    effects = [[(2 * full[c], changes[c]), (-2 * full[c], [(j, -x) for j, x in changes[c]])] for c in names]
    total = sum(full.values())
    deleted = [sum(x for _, x in row) for row in unique] + [0]  # Include no omission.
    size = 1 << len(names)
    exact = size <= max(65536, permutations + 1)
    hits = 0 if exact else 1
    for flips in changes_between_draws(names, seed, permutations, exact):
        for i in flips:
            states = effects[i]
            states.reverse()
            value, updates = states[0]
            total += value
            for j, x in updates:
                deleted[j] += x
        hits += total - max(deleted) >= observed
    denominator = size if exact else permutations + 1
    return hits / denominator, 1 / denominator, "exact" if exact else "sampled", len(names)


def summarize(records, reference, seed, permutations, unavailable=None):
    """Each record gives the reference chromosome, physical membership and integer score."""
    full = Counter()
    losses = defaultdict(Counter)
    for chrom, physical, value in records:
        full[chrom] += value
        for key in physical | {(reference, chrom)}:
            losses[key][chrom] += value
    score = sum(full.values())
    worst = None
    minimum = score
    effective = remaining = sum(bool(x) for x in full.values())
    for key in sorted(losses):
        lost = losses[key]
        residual = score - sum(lost.values())
        if residual < minimum:
            minimum, worst = residual, key
        n = effective + sum(bool(full[c] - x) - bool(full[c]) for c, x in lost.items())
        remaining = min(remaining, n)
    p = floor = method = dimensions = None
    if not full:
        reason = unavailable or "no_variable_profiles"
    elif not effective:
        reason = "no_chromosome_contrast"
    elif not remaining:
        reason = "single_reference_chromosome" if len(full) == 1 else "chromosome_concentration"
    else:
        p, floor, method, dimensions = tail(full, losses, minimum, (seed, reference), permutations)
        reason = "tested" if minimum > 0 else "no_distributed_agreement"
    return dict(
        reason=reason,
        eligible=int(p is not None),
        regions=len(records),
        chromosomes=len(full),
        effective_chromosomes=effective,
        min_chromosomes=remaining,
        flip_chromosomes=dimensions,
        deletions=len(losses),
        concentrated=int(bool(effective and not remaining)),
        score=score / SCALE if full else None,
        min_remaining_score=minimum / SCALE if full else None,
        worst_drop=worst,
        chromosome_scores={c: v / SCALE for c, v in full.items()},
        calibration=method,
        p_floor=floor,
        p=p,
    )
