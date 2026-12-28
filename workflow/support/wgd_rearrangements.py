"""Conservative, training-only polarization of oriented chromosome contacts."""

import json
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import combinations, pairwise, product
from typing import NamedTuple


def reference_map(genome):
    """Nonoverlapping single-copy training anchors only."""
    return {og: genome.windows[i - 1].chrom for og, i in genome.train_region.items()}


def polarize(left, right, outgroup, maps, joins):
    """Demand conserved external context on *both* ancestral chromosomes."""
    ref = maps[outgroup]
    if left.chrom == right.chrom:
        return [], []
    support, conflict = [], []
    for s, other in sorted(maps.items()):
        if s == outgroup:
            continue
        flanks = []
        for w in (left, right):
            hits = Counter(other[og] for og in w.order if og in other)
            flanks.append({c for c, n in hits.items() if n >= 2})
        a, b = flanks
        if a & b:
            conflict.append(s)
        elif len(a) == len(b) == 1 and all(
            sum(other.get(og) in flank for og in block.train) >= 2
            for contacts in joins.values()
            for pair in contacts
            for block, flank in zip(pair, flanks, strict=True)
        ):
            # A broken reference alone, or small unplaced scaffolds, do not
            # establish ancestral separation. Require additional linked OGs.
            if all(
                sum(r == w.chrom and og not in w.order and other.get(og) in flank for og, r in ref.items()) >= 2
                for w, flank in zip((left, right), flanks, strict=True)
            ):
                support.append(s)
    return ([outgroup, *support] if support else []), conflict


def facing(w, block, genes, right):
    """Which ancestral end points at the join? Ignore repeated markers and ties."""
    i = bisect_left(genes, (block.start,))
    j = bisect_left(genes, (block.end,))
    markers = [g.og for g in genes[i:j] if g.og in block.train]
    counts = Counter(markers)
    ranks = [w.order[og] for og in markers if counts[og] == 1]
    if len(ranks) < 2:
        return None
    # Require a coherent ordered tract up to reversal.
    if ranks != sorted(ranks) and ranks != sorted(ranks, reverse=True):
        return None
    return "high" if (ranks[0] < ranks[-1]) == right else "low"


def contacts(windows, genomes, max_gap):
    tracks = defaultdict(list)
    for rid, w in windows.items():
        for x in w.blocks:
            tracks[x.species, x.chrom].append((x, rid))
    result = defaultdict(lambda: defaultdict(list))
    for (s, chrom), track in sorted(tracks.items()):
        genes = genomes[s].train[chrom]
        for (x, a), (y, b) in pairwise(sorted(track, key=lambda t: t[0].start)):
            if windows[a].chrom == windows[b].chrom:
                continue
            gap = y.start - x.end
            intervening = bisect_left(genes, (y.start,)) - bisect_left(genes, (x.end,))
            if gap < 0 or gap > max(x.end - x.start, y.end - y.start) or intervening > max_gap:
                continue
            u = facing(windows[a], x, genes, True)
            v = facing(windows[b], y, genes, False)
            if u and v:
                if a > b:
                    a, b, u, v, x, y = b, a, v, u, y, x
                result[a, b, u, v][s].append((x, y))
    return result


def extended(x, genome):
    """A separated copy needs positive context beyond its projected interval."""
    genes = genome.train[x.chrom]
    i = bisect_left(genes, (x.start,))
    j = bisect_left(genes, (x.end,))
    train = x.train
    first = None
    for flank in (range(i), range(j, len(genes))):
        for k in flank:
            og = genes[k].og
            if og in train:
                continue
            if first is None:
                first = og
            elif og != first:
                return True
    return False


def state(arms, joins, genome):
    """Observed number of joins among physically comparable copies, or unknown."""

    def comparable(p, q):
        # A split ancestral tract without duplicated markers can look like
        # two projections. Require independent duplicated anchors on each arm.
        return all(x.chrom != y.chrom and len(x.train & y.train) >= 2 for x, y in zip(p, q, strict=True))

    if any(comparable(p, q) for p, q in combinations(joins, 2)):
        return 2
    if len(joins) > 1:
        return None
    separated = [
        (x, y) for x, y in product(*arms) if x.chrom != y.chrom and extended(x, genome) and extended(y, genome)
    ]
    if joins:
        if any(comparable(joins[0], p) for p in separated):
            return 1
    elif any(comparable(p, q) and len({x.chrom for x in (*p, *q)}) == 4 for p, q in combinations(separated, 2)):
        return 0
    return None


def histories(a, b, incompatible=False):
    """Unit-cost parsimony. Allow loss of a join and recurrent joining."""
    if a is None or b is None or not (a or b):
        return None, None, None, "unresolved"
    before = 1 + (2 - a) + (2 - b)
    after = 1 + abs(a - 1) + abs(b - 1)
    separate = int(a > 0) + int(b > 0)
    if incompatible:
        return before, after, separate, "phase_conflict"
    if before < min(after, separate):
        timing = "before_multiplication"
    elif after < min(before, separate):
        timing = "after_multiplication"
    elif separate < min(before, after):
        timing = "lineage_specific"
    else:
        timing = "ambiguous"
    return before, after, separate, timing


class Junction(NamedTuple):
    left: str
    right: str
    end_left: str
    end_right: str
    outgroups: str
    conflicts: str
    state_a: int | None
    state_b: int | None
    before_cost: int | None
    after_cost: int | None
    separate_cost: int | None
    timing: str
    phase_linked: int
    independent: int
    observations: str


def junctions(windows, genomes, maps, groups, outgroup, max_gap):
    candidates = contacts(windows, genomes, max_gap)
    occupied = set()
    for key in sorted(candidates):
        a, b, u, v = key
        joins = candidates[key]
        pair = windows[a], windows[b]
        positive, conflicts = polarize(*pair, outgroup, maps, joins)
        seen = {}
        consensus = []
        phases = []
        resources = {(outgroup, w.chrom) for w in pair}
        for group in groups:
            states = set()
            labels = set()
            for s in sorted(group):
                arms = [[x for x in w.blocks if x.species == s] for w in pair]
                if not all(arms):
                    continue
                hits = joins.get(s, [])
                observed = state(arms, hits, genomes[s])
                matches = [(pair[0].match.used.get(x), pair[1].match.used.get(y)) for x, y in hits]
                seen[s] = dict(state=observed, joins=[[x.copy, y.copy] for x, y in hits], phases=matches)
                if observed is not None or hits:
                    states.add(observed)
                    resources.update((s, x.chrom) for arm in arms for x in arm)
                labels.update(p for p in matches if None not in p)
            consensus.append(next(iter(states)) if len(states) == 1 else None)
            phases.append(labels)
        # Both matched ends must occur together on a physical chromosome.
        linked = bool(phases[0] & phases[1])
        incompatible = all(phases) and not linked
        before, after, separate, timing = histories(*consensus, incompatible)
        if not positive or conflicts:
            timing = "unpolarized"
        reliable = timing in {"before_multiplication", "after_multiplication", "lineage_specific"}
        independent = reliable and not occupied.intersection(resources)
        if independent:
            occupied.update(resources)
        yield Junction(
            a,
            b,
            u,
            v,
            ",".join(positive),
            ",".join(conflicts),
            *consensus,
            before,
            after,
            separate,
            timing,
            int(linked),
            int(independent),
            json.dumps(seen, separators=(",", ":")),
        )


def summary(rows):
    counts = Counter(r.timing for r in rows if r.independent)
    before, after, separate = (counts[k] for k in ("before_multiplication", "after_multiplication", "lineage_specific"))
    timing = "unresolved"
    if before + after and separate:
        timing = "mixed_histories"
    elif before and after:
        timing = "both_orders"
    elif counts:
        timing = next(iter(counts))
    return dict(
        before=before,
        after=after,
        lineage_specific=separate,
        matched_joins=sum(r.independent * r.phase_linked for r in rows),
        junction_score=before + after - separate,
        timing=timing,
    )
