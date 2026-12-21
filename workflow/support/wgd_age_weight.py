"""Age weighting of block-supported rooted duplications."""

import argparse
import math
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import numpy as np

try:
    from wgd_self_tree import SelfTreeScan, _assessment
    from wgd_tree_scan import scan_duplications
except ImportError:
    from .wgd_self_tree import SelfTreeScan, _assessment
    from .wgd_tree_scan import scan_duplications


class CalibrationUnavailable(ValueError):
    """Valid inputs lack the time or marker information required for calibration."""


@dataclass
class Calibration:
    ages: dict
    pairs: list
    metadata: dict


def node_ages(tree):
    """Use dated branch lengths in the input time unit. Allow Newick rounding."""
    if any(len(n.children) != 2 for n in tree.traverse() if not n.is_leaf):
        raise CalibrationUnavailable("Expected a binary species tree")
    depths = {tree: 0.}
    for node in tree.descendants("preorder"):
        if node.dist is None or not math.isfinite(node.dist) or node.dist < 0:
            raise ValueError("Expected finite nonnegative dated branch lengths")
        depths[node] = depths[node.up] + node.dist
    tips = [depths[node] for node in tree.leaves()]
    height = max(tips)
    if height <= 0 or height - min(tips) > 1e-5 * height:
        raise CalibrationUnavailable("Expected a dated ultrametric species tree")
    return {node: 0. if node.is_leaf else height - d for node, d in depths.items()}


def conserved_count(markers, radius):
    """Count shared singletons with two neighbours in the same relative orientation."""
    forward = [0] * len(markers)
    reverse = [0] * len(markers)
    start = 0
    for i, ((chrom, rank), (other, pos)) in enumerate(markers):
        while markers[start][0][0] != chrom or rank - markers[start][0][1] > radius:
            start += 1
        for j in range(start, i):
            contig, offset = markers[j][1]
            if contig == other and abs(pos - offset) <= radius:
                counts = forward if pos > offset else reverse
                counts[i] += 1
                counts[j] += 1
    return sum(f >= 2 or r >= 2 for f, r in zip(forward, reverse, strict=True))


def pair_rates(tree, ages, beds, members, radius):
    singletons = {}
    for sp, bed in beds.items():
        placed = {}
        for family, row in members.items():
            gene = row[sp].strip()
            if gene and "," not in gene and gene in bed:
                placed[family] = bed[gene]
        # Sort each genome once. Intersecting in the first genome order keeps the scan linear.
        singletons[sp] = dict(sorted(placed.items(), key=lambda item: item[1]))
    tips = {leaf.name: leaf for leaf in tree.leaves()}
    for a, b in combinations(sorted(beds), 2):
        first, second = singletons[a], singletons[b]
        markers = [(pos, second[k]) for k, pos in first.items() if k in second]
        age = ages[tree.common_ancestor([tips[a], tips[b]])]
        hits = conserved_count(markers, radius)
        yield dict(species_a=a, species_b=b, divergence_age=age, radius=radius, shared=len(markers),
                   conserved=hits, fraction=hits / len(markers) if markers else "NA")


def fit_decay(pairs, min_shared):
    """Estimate a common log decline conditional on additive species effects."""
    sample = [p for p in pairs if p["shared"] >= min_shared]
    names = sorted({p[k] for p in sample for k in ("species_a", "species_b")})
    if len(names) < 4:
        raise CalibrationUnavailable("Need informative singleton pairs across at least four genomes")
    if len({p["conserved"] / p["shared"] for p in sample}) < 2:
        raise CalibrationUnavailable("No variation in observed neighbourhood conservation")
    idx = {sp: i for i, sp in enumerate(names)}
    design = np.zeros((len(sample), len(names) + 1))
    observed = []
    for row, p in zip(design, sample, strict=True):
        row[idx[p["species_a"]]] = row[idx[p["species_b"]]] = 1.
        row[-1] = p["divergence_age"]
        observed.append(math.log((p["conserved"] + .5) / (p["shared"] + 1)))
    scale = design[:, -1].max()
    if scale <= 0:
        raise CalibrationUnavailable("Need positive divergence times")
    design[:, -1] /= scale
    coeffs, _, rank, _ = np.linalg.lstsq(design, observed, rcond=None)
    if rank != design.shape[1] or len(sample) <= rank:
        raise CalibrationUnavailable("Age decay is not identifiable separately from species effects")
    if coeffs[-1] >= -1e-12:
        raise CalibrationUnavailable("No decline of neighbourhood conservation with age")
    return -float(coeffs[-1]) / scale, dict(zip(names, coeffs[:-1], strict=True))


def mean_weight(rate, young, old):
    """Analytic mean of exp(-rate*t) over a uniform event age on a branch."""
    width = rate * (old - young)
    return math.exp(-rate * young) * (-math.expm1(-width) / width if width else 1.)


def calibrate(tree, members, positions, inputs, *, radius=10, min_shared=100):
    """Match the primary scan's genome precedence and exclude cross-only BEDs."""
    ages = node_ages(tree)
    native = defaultdict(dict)
    for row in positions:
        native[row["species"]][row["gene_id"]] = row["seqid"], int(row["rank"])
    beds = dict(native)
    if inputs is not None:
        coordinates, self_blocks = inputs
        for species in self_blocks:
            beds.setdefault(species, coordinates[species])
    if len(beds) < 4:
        raise CalibrationUnavailable("Need self-synteny inputs for at least four genomes")
    pairs = list(pair_rates(tree, ages, beds, members, radius))
    rate, effects = fit_decay(pairs, min_shared)
    for pair in pairs:
        pair["used"] = int(pair["shared"] >= min_shared)
    return Calibration(ages, pairs, dict(
        radius=radius, min_shared=min_shared, decay_rate=rate, half_life=math.log(2) / rate,
        log_species_effects={sp: float(v) for sp, v in effects.items()},
    ))


@dataclass
class FamilyTopology:
    """Family-local indices shared by the age and block screens."""
    leaves: dict
    projected: dict
    observed: dict
    replicated: dict


class AgeScan(SelfTreeScan):
    """Collect unanchored splits on exactly the same family and branch projection."""

    def __init__(self, tree, inputs, intervals, *, positions=(), anchors=()):
        super().__init__(tree, positions, anchors, inputs=inputs, intervals=intervals)
        self.duplicates = defaultdict(set)

    def observe(self, family, gene_tree, membership):
        leaves, projected = super().observe(family, gene_tree, membership)
        observed, placed, replicated = {}, {}, {}
        for gene in gene_tree.traverse("postorder"):
            if gene.is_leaf:
                observed[gene] = frozenset((membership[gene.name],))
                placed[gene] = observed[gene] if gene.name in self.genes else frozenset()
                continue
            observed[gene] = frozenset().union(*(observed[c] for c in gene.children))
            placed[gene] = frozenset().union(*(placed[c] for c in gene.children))
            node = projected.get(observed[gene])
            if node is None or len(gene.children) != 2:
                continue
            left, right = gene.children
            shared = placed[left] & placed[right]
            if all(shared & group for group in self.groups[node]):
                self.duplicates[node].add(family)
                replicated[gene] = node
        return FamilyTopology(leaves, projected, observed, replicated)

    def unanchored(self, node):
        # Exclude even partial placements and ancestor-conflicted hits at this event.
        return self.duplicates[node] - {m[0] for m in self.matches[node]}

    def tree_only_rows(self):
        for node in sorted(self.groups, key=self.ids.get):
            for family in sorted(self.unanchored(node)):
                yield dict(species_event_id=self.index.clade_id_for_node(node), branch_id=self.ids[node],
                           family_id=family, replicated=int(not node.is_leaf))

    def evidence(self, ages, min_score, min_blocks, *, strict=None):
        if strict is None:
            strict = self.rows([], min_score, min_blocks)
        clean = self.rows([], min_score, min_blocks, min_block_families=1)
        for node, row, relaxed in zip(sorted(self.groups, key=self.ids.get), strict, clean, strict=True):
            unanchored = self.unanchored(node)
            yield dict(species_event_id=row["species_event_id"], branch_id=row["branch_id"],
                       descendant_taxa=row["descendant_taxa"], young=ages[node], old=ages[node.up],
                       minimum_score=min_score, minimum_blocks=min_blocks,
                       eligible_families=row["eligible_families"], supporting_families=row["supporting_families"],
                       assessment=row["assessment"], block_assessment=row["block_assessment"],
                       block_supporting_families=row["block_supporting_families"],
                       clean_families=relaxed["block_supporting_families"],
                       clean_components=relaxed["block_fewest_components"],
                       tree_families=len(self.duplicates[node]), tree_only_families=len(unanchored),
                       replicated_tree_only=0 if node.is_leaf else len(unanchored))


def score_branch(row, rate, min_anchor_fraction=.25):
    """Keep dense observations, discount sparse and independently unanchored ones."""
    young, old = row["young"], row["old"]
    w = mean_weight(rate, young, old)
    # Uniform event age. Integrate the product, not the product of means.
    both = min(1., max(0., 1 - 2 * w + mean_weight(2 * rate, young, old)))
    n = row["eligible_families"]
    dense = row["block_supporting_families"]
    sparse = row["clean_families"] - dense
    tree = row["replicated_tree_only"]
    anchored = dense + (1 - w) * sparse
    support = anchored + both * tree

    def at(t):
        lost = -math.expm1(-rate * t)
        base = dense + lost * sparse
        return base + lost**2 * tree, base

    def assess(total, base, time):
        if not rate or not time:
            return row["block_assessment"]
        # Unanchored votes cannot satisfy the minimum number of anchored OGs or components.
        spread = min(row["clean_components"], row["clean_families"])
        result = _assessment(row["assessment"] != "missing_genome", n, total, spread,
                             row["minimum_score"], row["minimum_blocks"])
        if result == "supported" and base / n < min_anchor_fraction * row["minimum_score"]:
            return "tree_dominated"
        return result

    low, low_base = at(young)
    high, high_base = at(old)
    mean = assess(support, anchored, old)
    sensitive = (assess(low, low_base, young) == "supported") != (assess(high, high_base, old) == "supported")
    status = "age_sensitive" if sensitive else mean
    return dict(row, decay_rate=rate, minimum_anchor_fraction=min_anchor_fraction, density_weight=w,
                tree_weight=both if "," in row["descendant_taxa"] else 0.,
                density_only_score=anchored / n if n else "NA", age_score=support / n if n else "NA",
                young_score=low / n if n else "NA", old_score=high / n if n else "NA",
                mean_assessment=mean, age_assessment=status)


def run(args):
    if __package__:
        from . import wgd_ssd as wgd
    else:
        import wgd_ssd as wgd

    tree = wgd.species_tree(args.tree)
    species = sorted(tree.leaf_names())
    pairs = wgd.read_pairs(args.pairs, Path, set(species), lambda p: None)
    self_pairs = [p for p in pairs if p["species_a"] == p["species_b"]]
    rows, key = wgd.validated_members(dict(species=species, members=args.members, counts=args.counts))
    members = {row[key]: row for row in rows}
    intervals = {}
    inputs = wgd.cross_synteny_inputs(self_pairs, intervals=intervals)
    calibration = calibrate(tree, members, (), inputs, radius=args.radius, min_shared=args.min_shared)
    scan = AgeScan(tree, inputs, intervals)
    del inputs, intervals

    def family_members(family):
        row = members.get(family)
        if row is None:
            return None
        return {gene.strip(): sp for sp in species if row[sp].strip() for gene in row[sp].split(",")}

    _, count = scan_duplications(tree, args.archive, args.min_score, family_members=family_members,
                                 observe_topology=scan.observe)
    args.output.mkdir(parents=True, exist_ok=False)
    wgd.write_age_results(args.output, scan, calibration, count, args.min_score, args.min_blocks,
                          min_anchor_fraction=args.min_anchor_fraction)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, required=True, help="Dated, ultrametric binary species tree")
    parser.add_argument("--members", type=Path, required=True, help="OrthoFinder Orthogroups.tsv")
    parser.add_argument("--counts", type=Path, required=True, help="Matching Orthogroups.GeneCount.tsv")
    parser.add_argument("--archive", type=Path, required=True, help="GeneGalleon rooted_tree.zip")
    parser.add_argument("--pairs", type=Path, required=True, help="Cross-synteny manifest with self rows (paths from cwd)")
    parser.add_argument("--output", type=Path, required=True, help="New directory for the sensitivity analysis")
    parser.add_argument("--radius", type=int, default=10, help="Neighbourhood radius in genes per side")
    parser.add_argument("--min-shared", type=int, default=100, help="Minimum placed singleton OGs per genome pair")
    parser.add_argument("--min-score", type=float, default=.01)
    parser.add_argument("--min-blocks", type=int, default=3)
    parser.add_argument("--min-anchor-fraction", type=float, default=.25,
                        help="Minimum fraction of the score threshold supplied by clean anchors")
    args = parser.parse_args(argv)
    if not 0 <= args.min_anchor_fraction <= 1:
        parser.error("Require 0 <= min-anchor-fraction <= 1")
    if args.radius < 1 or args.min_shared < 3 or args.min_blocks < 1 or not 0 < args.min_score <= 1:
        parser.error("Require positive radius and min-blocks, min-shared >= 3 and 0 < min-score <= 1")
    if args.output.exists():
        parser.error("Specify a new output directory")
    run(args)


if __name__ == "__main__":
    main()
