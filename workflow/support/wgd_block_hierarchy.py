"""Genome-level WGD association with age and partially pooled genome effects."""

import json
import math
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import expit, logit
from scipy.stats import hypergeom

if __package__:
    from .wgd_block_calibration import adjust
else:
    from wgd_block_calibration import adjust


class ContextUnavailable(ValueError):
    """Valid calibration pairs cannot identify a declining context model."""


def genome_quality(positions, inputs, members, radius):
    """Fraction of marker OGs present times the observable flanking rank fraction."""
    beds = defaultdict(dict)
    for row in positions:
        beds[row["species"]][row["gene_id"]] = row["seqid"]
    if inputs is not None:
        coords, links = inputs
        for sp in links:
            if sp not in beds:
                beds[sp] = {gene: contig for gene, (contig, _) in coords[sp].items()}
    markers = [row for row in members.values()
               if 2 * sum(bool(row[s].strip()) and "," not in row[s] for s in beds) > len(beds)]
    result = {}
    for sp, genes in sorted(beds.items()):
        if not genes:
            continue
        covered = sum(any(g.strip() in genes for g in row[sp].split(",")) for row in markers)
        # Each separation d contributes 2*(length-d) directed neighbours.
        available = 0
        for size in Counter(genes.values()).values():
            end = min(radius, size - 1)
            available += end * (2 * size - end - 1)
        flank = available / (2 * radius * len(genes))
        result[sp] = dict(species=sp, placed=len(genes), markers=len(markers), covered=covered,
                          flanks=flank, quality=flank * (covered / len(markers) if markers else 1.))
    return result


@dataclass
class ContextFit:
    intercept: float
    age: float
    quality: float
    center: float
    genome_variance: float
    residual_variance: float
    quality_identifiable: bool
    quality_included: bool
    effects: dict

    def survival(self, sp, quality, young, old):
        """Branch-mean context probability for two copies in the same genome."""
        a = self.intercept + 2 * (self.quality * (quality - self.center) + self.effects.get(sp, 0.))
        lo, hi = a + self.age * young, a + self.age * old
        if abs(hi - lo) < 1e-7:
            return float(expit((hi + lo) / 2))
        return float((np.logaddexp(0., hi) - np.logaddexp(0., lo)) / (hi - lo))


def fit_context(pairs, quality, *, use_quality=False):
    """REML for marker log odds with crossed genome intercepts and pair error."""
    rows = [r for r in pairs if int(r["used"])]
    names = sorted({r[key] for r in rows for key in ("species_a", "species_b")})
    index = {s: i for i, s in enumerate(names)}
    q = np.array([quality[s]["quality"] for s in names])
    center = float(q.mean())
    age = np.array([r["divergence_age"] for r in rows], dtype=float)
    y = np.array([math.log((r["conserved"] + .5) / (r["shared"] - r["conserved"] + .5))
                  for r in rows])
    scale = float(age.max())
    if scale <= 0 or np.ptp(age) == 0:
        raise ContextUnavailable("No age contrast for hierarchical context model")
    a, b = (np.array([index[r[k]] for r in rows]) for k in ("species_a", "species_b"))
    x = np.column_stack((np.ones(len(y)), age / scale, q[a] + q[b] - 2 * center))
    identifiable = np.linalg.matrix_rank(x) == 3
    include = bool(use_quality and identifiable)
    if not include:
        x = x[:, :2]
    df = len(y) - x.shape[1]
    if df <= 0:
        raise ContextUnavailable("Insufficient pair contrasts for hierarchical context model")
    # Z has two ones per pair. Work in genome space instead of storing Z or
    # a dense, quadratic covariance matrix over all pairs.
    gram = np.zeros((len(names), len(names)))
    for i in (a, b):
        for j in (a, b):
            np.add.at(gram, (i, j), 1.)
    values, axes = np.linalg.eigh(gram)
    values = np.maximum(0., values)
    design = np.column_stack((x, y))
    marginal = np.zeros((len(names), design.shape[1]))
    for idx in (a, b):
        np.add.at(marginal, idx, design)
    projected = axes.T @ marginal
    cross = design.T @ design

    def solve(ratio):
        factor = ratio / (1 + ratio * values)
        precision = cross - projected.T @ (factor[:, None] * projected)
        fixed = precision[:-1, :-1]
        coef = np.linalg.solve(fixed, precision[:-1, -1])
        rss = precision[-1, -1] - precision[-1, :-1] @ coef
        variance = max(float(rss / df), np.finfo(float).eps)
        loss = df * math.log(variance) + np.log1p(ratio * values).sum() + np.linalg.slogdet(fixed)[1]
        return loss, coef, variance, factor

    fit = minimize_scalar(lambda z: solve(math.exp(z))[0], bounds=(-16, 16), method="bounded")
    if not fit.success:
        raise ValueError("REML context variance fit failed")
    ratio = math.exp(fit.x) if fit.fun < solve(0.)[0] else 0.
    _, coef, variance, factor = solve(ratio)
    random = axes @ (factor * (projected[:, -1] - projected[:, :-1] @ coef))
    if coef[1] >= 0:
        raise ContextUnavailable("Hierarchical marker fit does not support age decay")
    return ContextFit(float(coef[0]), float(coef[1] / scale), float(coef[2]) if include else 0.,
                      center, ratio * variance, variance, bool(identifiable), include,
                      dict(zip(names, map(float, random), strict=True)))


def exact_tail(strata):
    """Upper tail for total hits at linked pairs conditional on copy-count margins."""
    dist = np.ones(1)
    target = 0
    for size, paired, hits, linked in strata:
        low, high = max(0, hits + paired - size), min(hits, paired)
        target += linked - low
        if high > low:
            probability = hypergeom.pmf(np.arange(low, high+1), size, hits, paired)
            dist = np.convolve(dist, probability / probability.sum())
    return min(1., float(dist[target:].sum()))


def combine(tests, groups, weighted):
    """Weighted Bonferroni within daughters and intersection across daughters."""
    side_p = []
    for group in groups:
        active = [tests[s] for s in sorted(group) if s in tests and tests[s]["paired"]]
        if not active:
            return 1.
        weights = [r["context"] if weighted else 1. for r in active]
        total = math.fsum(weights)
        side_p.append(min((r["p"] * total / w for r, w in zip(active, weights, strict=True) if w > 0),
                          default=1.))
    return min(1., max(side_p))


def donor_offset(samples):
    """Random-effects mean of donor log odds relative to predicted context."""
    if not samples:
        return None, None
    estimates, variance = np.array(samples).T
    precision = 1 / variance
    mean = np.average(estimates, weights=precision)
    df = len(samples) - 1
    tau = 0.
    if df:
        dispersion = np.sum(precision * (estimates - mean)**2)
        tau = max(0., (dispersion - df) / (precision.sum() - np.average(precision, weights=precision)))
    return float(np.average(estimates, weights=1 / (variance + tau))), float(tau)


def _clip(value):
    eps = np.finfo(float).eps
    return min(1. - eps, max(eps, value))


class Hierarchy:
    def __init__(self, calibration, members, positions, inputs, *, use_quality=False):
        self.quality = genome_quality(positions, inputs, members, calibration.metadata["radius"])
        self.fit = fit_context(calibration.pairs, self.quality, use_quality=use_quality)
        self.counts = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0])))
        self.components = defaultdict(set)
        self.rows, self.folds, self.genomes = [], [], []
        self.context = {}

    def observe(self, data, tree, projected, pairs, genes, leaves, membership, ancestors, taxa):
        """Keep each genome's prespecified pair even when another species has a longer block."""
        scan = data.scan
        # A duplicated split cannot be replicated without two positioned
        # copies of at least one species in each daughter. Exclude such
        # structural zeros from both anchored and control opportunities.
        eligible = [node for node in projected.values()
                    if all(not group.isdisjoint(pairs.keys()) for group in scan.groups[node])]
        for sp, (_, a, b, block) in pairs.items():
            if sp not in ancestors:
                ancestors[sp] = tree.common_ancestor([leaves[a], leaves[b]])
                taxa[sp] = frozenset(membership[g] for g in ancestors[sp].leaf_names())
            node = projected.get(taxa[sp])
            split = ancestors[sp]
            if node is not None and len(split.children) == 2:
                sides = [{membership[g] for g in child.leaf_names() if g in scan.genes} for child in split.children]
                if not all(group & sides[0] & sides[1] for group in scan.groups[node]):
                    node = None
            else:
                node = None
            paired = block is not None
            for candidate in eligible:
                if sp in scan.taxa[candidate]:
                    cell = self.counts[candidate][sp][len(genes[sp])]
                    cell[0] += 1
                    cell[1] += paired
                    cell[2] += node is candidate
                    cell[3] += paired and node is candidate
            if node is not None and paired:
                self.components[node, sp].add(data.component[sp, block])

    def prepare(self, scan, rows):
        self.rows.clear()
        self.folds.clear()
        self.genomes.clear()
        for node, r in zip(sorted(scan.groups, key=scan.ids.get), rows, strict=True):
            self.context[node] = {
                s: _clip(self.fit.survival(s, self.quality[s]["quality"], r["young"], r["old"]))
                for s in sorted(scan.taxa[node] & self.quality.keys())
            }

    def screen(self, scan, rows):
        """Run the exact tests alone without storing any permutation panels."""
        self.prepare(scan, rows)
        for node, row in zip(sorted(scan.groups, key=scan.ids.get), rows, strict=True):
            if row["branch_id"] != scan.ids[node]:
                raise ValueError("Mismatched branch in genome screen")
            ident = dict(species_event_id=row["species_event_id"], branch_id=row["branch_id"])
            self.branch(scan, node, row, ident, (), {})

    def train(self, panels, donors, fold):
        samples = []
        for node in donors:
            panel = panels[node, 1-fold]
            positive = int(panel.y.sum()) - panel.expected
            if positive <= 0:
                continue
            negative = len(panel.y) - int(panel.y.sum())
            exposure = np.mean([np.average([self.context[node][s] for s, _ in blocks], weights=n)
                                for blocks, _, n, *_ in panel.sides])
            offset = math.log((positive + .5) / (negative + .5)) - logit(_clip(exposure))
            samples.append((offset, 1 / (positive + .5) + 1 / (negative + .5)))
        return donor_offset(samples)

    def parameters(self, node, blocks, offset):
        context = np.array([self.context[node][s] for s, _ in blocks], dtype=float)
        excess = None if offset is None else np.clip(expit(logit(context) + offset),
                                                    np.finfo(float).eps, 1 - np.finfo(float).eps)
        return context, excess

    def branch(self, scan, node, row, ident, refits, scores):
        tests = {}
        for sp, context in self.context[node].items():
            strata = self.counts[node][sp]
            cells = [strata[k] for k in sorted(strata)]
            total, paired, hits, linked = map(sum, zip(*cells, strict=True)) if cells else (0, 0, 0, 0)
            expected = sum(h * a / n for n, a, h, _ in cells)
            components = len(self.components[node, sp])
            p = exact_tail(cells) if components > 1 else 1.
            tests[sp] = dict(**ident, species=sp, daughter=scan._side[node][sp], context=context,
                             quality=self.quality[sp]["quality"], total=total, paired=paired, hits=hits,
                             linked=linked, expected=expected, components=components, p=p)
        self.genomes.extend(tests.values())
        # No single independent region can establish a genome-wide pattern.
        missing = row["assessment"] == "missing_genome"
        replicated = row["clean_components"] > 1 and row["clean_families"] > 1
        status = ("missing_genome" if missing else
                  "no_opportunities" if not any(t["total"] for t in tests.values()) else
                  "no_anchors" if not all(any(s in tests and tests[s]["paired"] for s in group)
                                          for group in scan.groups[node]) else "tested")
        result = dict(**ident, descendant_taxa=row["descendant_taxa"], status=status,
                      young=row["young"], old=row["old"], clean_families=row["clean_families"],
                      components=row["clean_components"], eligible=row["eligible_families"], **scores)
        if refits:
            result["restricted_p"] = min(1., 2 * min(r["p"] for r in refits))
        for prefix in ("equal_", ""):
            result[prefix + "p"] = combine(tests, scan.groups[node], not prefix) if replicated else 1.
        self.rows.append(result)
        self.folds.extend(refits)

    def write(self, output, alpha, write_table):
        prefixes = ("restricted_", "equal_", "") if self.folds else ("equal_", "")
        for prefix in prefixes:
            qvalues = adjust([r[prefix + "p"] for r in self.rows])
            for r, q in zip(self.rows, qvalues, strict=True):
                if r["status"] != "tested":
                    r[prefix + "p"] = r[prefix + "q"] = "NA"
                    r[prefix + "assessment"] = r["status"]
                else:
                    r[prefix + "q"] = q
                    r[prefix + "assessment"] = "enriched" if q <= alpha else "not_significant"
        for row in self.rows:
            call = row["assessment"]
            row["primary_assessment"] = "supported" if call == "enriched" else call
        quality = [dict(**r, random_effect=self.fit.effects.get(s, 0.), fitted=int(s in self.fit.effects))
                   for s, r in self.quality.items()]
        for name, rows in (("branches", self.rows), ("folds", self.folds),
                           ("genomes", self.genomes), ("quality", quality)):
            if rows:
                write_table(output / f"hierarchy_{name}.tsv", rows, list(rows[0]))
        with (output / "hierarchy_fit.json").open("w", encoding="utf8") as f:
            json.dump(asdict(self.fit), f, indent=2, sort_keys=True, allow_nan=False)
            f.write("\n")
        return {prefix + "enriched": sum(r[prefix+"assessment"] == "enriched" for r in self.rows)
                for prefix in prefixes}
