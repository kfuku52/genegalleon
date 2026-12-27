"""Sufficient counts and exact external-retention probabilities for a fixed cross."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import exp, expm1, fsum, log1p
from typing import NamedTuple

if __package__:
    from .wgd_quartet_splits import two_by_two
else:
    from wgd_quartet_splits import two_by_two


UNITS = ("gene", "species")


class Counts(NamedTuple):
    sister_genes: int
    outside_genes: int
    sister_species: int
    outside_species: int

    def sizes(self, unit):
        if unit == "gene":
            return self.sister_genes, self.outside_genes
        if unit == "species":
            return self.sister_species, self.outside_species
        raise ValueError(f"unknown retention unit {unit!r}")


class Probabilities(NamedTuple):
    focal: float
    inherited: float
    coverage: float


@dataclass(frozen=True)
class Profile:
    totals: Counts
    components: tuple[Counts, ...]
    # One row per witnessing sister species, one count per occupied position.
    positions: tuple[tuple[int, ...], ...]

    def minimum(self, unit):
        total = sum(self.totals.sizes(unit))
        sizes = (c.sizes(unit) for c in self.components)
        return min((total - s - o for s, o in sizes if s and o), default=None)

    def probabilities(self, unit, p):
        ns, no = self.totals.sizes(unit)
        # At high p, 1-p is exact. At low p it can round to 1.
        log_q = log1p(-p) if p < 0.5 else None

        def none(n):
            return exp(n * log_q) if log_q is not None else (1 - p) ** n

        def present(n):
            return -expm1(n * log_q) if log_q is not None else 1 - none(n)

        focal = fsum(
            none(ns + no - s - o) * present(s) * present(o)
            for s, o in (c.sizes(unit) for c in self.components)
            if s and o
        )
        inherited = (
            present(len(self.positions)) if unit == "species" else gene_inheritance(self.positions, none, present)
        )
        coverage = present(ns) * present(no)
        return Probabilities(min(coverage, focal), inherited, coverage)

    def verify(self, obs):
        """Always check the full-retention identity, even for grids omitting 1."""
        if bool(self.positions) != bool(obs.witness_species):
            raise ValueError("witness count disagrees with the shared projection")
        ns, no = self.totals.sizes("gene")
        if obs.state not in ("focal", "inherited"):
            other = "missing_sister" if not ns else "no_outgroup" if not no else "ambiguous"
            if obs.state != other:
                raise ValueError(f"external counts disagree with {obs.state}")
        expected = Probabilities(obs.state == "focal", obs.state == "inherited", bool(ns and no))
        for unit in UNITS:
            if self.probabilities(unit, 1.0) != expected:
                raise ValueError(f"full {unit} retention disagrees with {obs.state}")


def gene_inheritance(positions, none, present):
    """Partition the event by first witnessing species and first occupied position."""
    no_prior = 1.0
    terms = []
    for groups in positions:
        n = sum(groups)
        # No witness means no genes or exactly one occupied position. Its
        # complement can be tiny. Sum disjoint positive events directly.
        before = 0
        for size in groups[:-1]:
            after = n - before - size
            terms.append(no_prior * none(before) * present(size) * present(after))
            before += size
        no_prior *= fsum([none(n), *(none(n - k) * present(k) for k in groups)])
    return min(1.0, fsum(terms))


def profile(projection, a, b, obs):
    """Summarize all external tips, ignoring every other focal gene."""
    if obs.topology != "cross" or not projection.parent_resolved:
        return None
    tree = projection.tree
    a1, a2 = (tree.paths[g] for g in a.genes)
    b1, b2 = (tree.paths[g] for g in b.genes)
    if obs.b_with_a1 == b.genes[1]:
        b1, b2 = b2, b1
    central = two_by_two(a1, b1, a2, b2)
    trunk = a1 & a2 & b1 & b2
    totals = [0] * 4
    components = defaultdict(lambda: [0] * 4)
    witnesses = []
    for side, species in enumerate((projection.sister, projection.outside)):
        totals[side + 2] = len(species)
        for sp in species:
            genes = tree.tips[sp]
            totals[side] += len(genes)
            positions = Counter()
            offshoots = Counter()
            for gene in genes:
                path = tree.paths[gene]
                pos = (path ^ a1) & central
                if side == 0:
                    positions[pos] += 1
                if pos == 0 or pos == central:
                    continue
                # The intersection runs from the quartet subtree to this
                # tip. If it goes rootward at the quartet MRCA, take the
                # deepest common quartet edge. Otherwise the parent-first
                # numbering puts the attachment edge in the lowest bit.
                limb = (path ^ a1) & (path ^ a2) & (path ^ b1) & (path ^ b2)
                edge = 1 << (trunk.bit_length() - 1) if limb & trunk else limb & -limb
                offshoots[edge] += 1
            if len(positions) > 1:
                witnesses.append(tuple(sorted(positions.values())))
            for edge, count in offshoots.items():
                components[edge][side] += count
                # A species spanning offshoots (or also at an endpoint)
                # must disappear entirely for this component to succeed.
                if count == len(genes):
                    components[edge][side + 2] += 1
    valid = sorted(Counts(*c) for c in components.values() if c[0] and c[1])
    result = Profile(Counts(*totals), tuple(valid), tuple(sorted(witnesses)))
    result.verify(obs)
    return result
