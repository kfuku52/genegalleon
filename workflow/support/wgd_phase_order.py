"""Conditional agreement of held-out sister retention with frozen daughter phase."""

import json
import random
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, product

import wgd_multiway as multi


def compact(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True)


@dataclass(frozen=True)
class Plan:
    reason: str
    phases: tuple = ()
    pairs: tuple = ()
    span: tuple = ()
    anchors: int = 0
    margin: int = 0

    @property
    def direction(self):
        return (self.margin > 0) - (self.margin < 0)


def focal_pairs(window):
    """Only physical pairs of the *same* two scored phases in A and B."""
    by_species = defaultdict(dict)
    for x, phase in window.match.used.items():
        by_species[x.species][phase] = x
    pairs = defaultdict(lambda: ([], []))
    for species in sorted(by_species):
        mapping = by_species[species]
        for labels in combinations(sorted(mapping), 2):
            a, b = map(mapping.get, labels)
            if multi.homologs(a, b, window.order):
                pairs[labels][a.side].append((a, b))
    return {k: sides for k, sides in pairs.items() if all(sides)}


def loci(pairs, span, positions, role):
    """One binary contrast per OG. A or B can observe it. Disagreement abstains."""
    left, right = span
    tracks = [(getattr(x, role), getattr(y, role)) for x, y in pairs]
    counts = Counter(positions.values())
    for g in sorted(positions, key=positions.get):
        p = positions[g]
        if left <= p <= right and counts[p] == 1:
            a, b, s = ((g in x) - (g in y) for x, y in tracks)
            if a + b and s:
                yield g, a, b, s


def choose(window, sisters, unavailable=None):
    """Select one six-block contrast per window. Nothing here reads held-out data."""
    if not sisters:
        return Plan(unavailable or "no_projection")
    order = window.order
    sister_pairs = [
        (x, y) for tracks in sisters.values() for x, y in combinations(tracks, 2) if multi.homologs(x, y, order)
    ]
    if not sister_pairs:
        single = all(len(tracks) == 1 for tracks in sisters.values())
        return Plan("single_observed_track" if single else "incompatible_tracks")
    focal = focal_pairs(window)
    if not focal:
        return Plan("no_focal_contrast")
    best = None
    fit = Plan("unresolved_direction")
    for phases, sides in focal.items():
        for pairs in product(*sides, sister_pairs):
            bounds = [[order[g] for g in x.train] for pair in pairs for x in pair]
            span = max(map(min, bounds)), min(map(max, bounds))
            rows = list(loci(pairs, span, order, "train"))
            if not any(a for _, a, _, _ in rows) or not any(b for _, _, b, _ in rows):
                continue
            # Average the two training orders. Only the reversal-invariant
            # component can select the direction or the competing physical pair.
            margin = sum(
                (a or b) * s for (_, a, b, s), (_, _, _, rs) in zip(rows, reversed(rows), strict=True) if s == rs
            )
            if not margin:
                continue
            rank = abs(margin), len(rows), min(sum(span[0] <= p <= span[1] for p in v) for v in bounds)
            if best is None or rank > best:
                best = rank
                fit = Plan("trained", phases, pairs, span, len(rows), margin)
            elif rank == best:
                fit = Plan("ambiguous_pair")
    return fit


@dataclass
class Contrast:
    plan: Plan
    reason: str
    rows: tuple = ()
    observed: int | None = None
    reverse: int | None = None

    @property
    def score(self):
        if self.reason in {"informative", "constant_contrast"}:
            return self.observed - self.reverse
        return None


def evaluate(plan, positions):
    if not plan.pairs:
        return Contrast(plan, plan.reason)
    rows = tuple(loci(plan.pairs, plan.span, positions, "test"))
    # Require both signs within each daughter. Missingness alternating between
    # two uniformly preferred opposite copies cannot simulate a change of phase.
    if not all({r[i] for r in rows} >= {-1, 1} for i in (1, 2)):
        return Contrast(plan, "insufficient_daughter_variation", rows)
    observed = reverse = 0
    moving = set()
    for (_, a, b, s), (_, ra, rb, rs) in zip(rows, reversed(rows), strict=True):
        f = (a or b) * plan.direction
        observed += f == s
        reverse += f == rs
        if s != rs and (a or b) != (ra or rb):
            moving.update(i for i, v in enumerate((a, b)) if v)
    if observed == reverse:
        reason = "constant_contrast"
    elif len(moving) < 2:
        reason = "one_daughter_contrast"
    else:
        reason = "informative"
    return Contrast(plan, reason, rows, observed, reverse)


REGION_COLUMNS = (
    "reason phases tracks span train_ogs margin direction comparable profile observed reversed score og_count ogs"
).split()


def fields(test):
    plan = test.plan
    tracks = [[x.side, x.species, x.chrom, x.copy] for pair in plan.pairs for x in pair]
    ogs = [r[0] for r in test.rows] if test.reason == "informative" else []
    return (
        test.reason,
        compact(plan.phases),
        compact(tracks),
        compact(plan.span),
        plan.anchors,
        plan.margin,
        plan.direction,
        len(test.rows),
        compact(test.rows),
        test.observed,
        test.reverse,
        test.score,
        len(ogs),
        ",".join(ogs),
    )


def exact_tail(values):
    """A sign draw ties or exceeds identity iff the flipped subset sums to <= 0."""
    counts = Counter({0: 1})
    for x in values:
        counts.update({s + x: n for s, n in counts.items()})
    return sum(n for s, n in counts.items() if s <= 0) / (1 << len(values))


def robust_tail(full, losses, seed, permutations):
    """Keep the same reference flips across omissions. Re-pool after each deletion."""
    flips = {}
    tails = {}
    floor = 0
    methods = set()
    for drop, lost in [(None, {}), *losses.items()]:
        values = [x - lost.get(chrom, 0) for chrom, x in full.items()]
        values = [x for x in values if x]
        size = 1 << len(values)
        if size <= max(65536, permutations + 1):
            methods.add("exact")
            tails[drop] = exact_tail(values)
            floor = max(floor, 1 / size)
            continue
        methods.add("sampled")
        if not flips:
            totals = [0] * permutations
            for chrom, x in sorted(full.items()):
                rng = random.Random(repr((seed, "order", chrom)))
                flips[chrom] = [i for i in range(permutations) if rng.getrandbits(1)]
                for i in flips[chrom]:
                    totals[i] += x
        draws = totals.copy()
        for chrom, x in lost.items():
            for i in flips[chrom]:
                draws[i] -= x
        tails[drop] = (1 + sum(x <= 0 for x in draws)) / (1 + permutations)
        floor = max(floor, 1 / (1 + permutations))
    method = "mixed" if len(methods) > 1 else methods.pop()
    return tails, floor, method


def summarize(records, reference, seed, permutations, unavailable):
    full = Counter()
    losses = defaultdict(Counter)
    reasons = Counter()
    trained = ogs = regions = a_ogs = b_ogs = 0
    for chrom, test in records:
        reasons[test.reason] += 1
        trained += bool(test.plan.pairs)
        if test.reason != "informative":
            continue
        regions += 1
        ogs += len(test.rows)
        a_ogs += sum(bool(a) for _, a, _, _ in test.rows)
        b_ogs += sum(bool(b) for _, _, b, _ in test.rows)
        full[chrom] += test.score
        physical = {(x.species, x.chrom) for pair in test.plan.pairs for x in pair}
        physical.add((reference, chrom))
        for key in sorted(physical):
            losses[key][chrom] += test.score
    score = sum(full.values())
    weakest = score - max((sum(x.values()) for x in losses.values()), default=0)
    effective = sum(bool(x) for x in full.values())
    minimum = min(
        (sum(x != lost.get(c, 0) for c, x in full.items()) for lost in losses.values()),
        default=0,
    )
    p = floor = method = full_p = worst = None
    if not regions:
        reason = unavailable or (next(iter(reasons)) if len(reasons) == 1 else "no_informative_regions")
    elif not effective:
        reason = "constant_chromosome_contrast"
    elif not minimum:
        reason = "single_reference_chromosome" if len(full) == 1 else "chromosome_concentration"
    else:
        tails, floor, method = robust_tail(full, losses, seed, permutations)
        full_p = tails[None]
        worst = max(tails, key=tails.get)
        p = tails[worst]
        reason = "tested" if score > 0 and weakest > 0 else "no_distributed_agreement"
    return dict(
        trained_regions=trained,
        regions=regions,
        ogs=ogs,
        a_ogs=a_ogs,
        b_ogs=b_ogs,
        joint_ogs=a_ogs + b_ogs - ogs,
        chromosomes=len(full),
        chromosome_scores=compact(full),
        effective_chromosomes=effective,
        positive_chromosomes=sum(x > 0 for x in full.values()),
        min_chromosomes=minimum,
        deletions=len(losses),
        concentrated=int(bool(effective and not minimum)),
        region_counts=compact(reasons),
        score=score if regions else None,
        min_remaining_score=weakest if regions else None,
        eligible=int(p is not None),
        reason=reason,
        calibration=method,
        full_p=full_p,
        worst_drop=compact(worst) if worst else None,
        p_floor=floor,
        p=p,
    )


def adjust(row, tests):
    """Append one distinct family, after the historical calls have been finalized."""
    report = row.pop("order")
    report["tests"] = tests
    for key in ("p", "p_floor"):
        value = report[key]
        report["panel_p" if key == "p" else "panel_floor"] = None if value is None else min(1.0, tests * value)
    report["supported"] = int(report["reason"] == "tested" and report["panel_p"] <= 0.05)
    report["context"] = ("neither_supported", "order_only", "phase_only", "phase_and_order")[
        2 * row["phase_supported"] + report["supported"]
    ]
    row.update({f"order_{k}": v for k, v in report.items()})
