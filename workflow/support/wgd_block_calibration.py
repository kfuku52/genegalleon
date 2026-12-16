"""Conditional association of replicated gene-tree duplications with self-synteny."""

import hashlib
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import partial
from itertools import groupby
from random import Random

import numpy as np
from scipy.special import betaincc, betaln, expit


@dataclass(frozen=True)
class Opportunity:
    family: str
    stratum: tuple
    blocks: tuple
    hit: bool


def _seed(seed, label):
    return int.from_bytes(hashlib.blake2b(f"{seed}/{label}".encode(), digest_size=8).digest(), "little")


class BlockScan:
    """Pick one pair per daughter before examining the duplication topology."""

    def __init__(self, scan, seed, hierarchy=None, *, permutations=True):
        self.permutations = permutations
        self.hierarchy = hierarchy
        self.seed = seed
        self.scan = scan
        self.rows = defaultdict(list)
        self.available = defaultdict(Counter)
        self.size = Counter()
        self.component = {}
        owners = {}

        # Join overlapping self blocks through shared loci, separately by genome.
        def root(key):
            while self.component[key] != key:
                self.component[key] = self.component[self.component[key]]
                key = self.component[key]
            return key

        for gene, partners in scan.links.items():
            species = scan.genes[gene]
            for loci, blocks in partners.values():
                for block in blocks:
                    key = species, block
                    self.size[key] += 1
                    self.component.setdefault(key, key)
                    for locus in loci:
                        other = owners.setdefault((species, locus), key)
                        a, b = root(key), root(other)
                        if a != b:
                            self.component[max(a, b)] = min(a, b)
        self.component = {key: root(key) for key in self.component}
        if not permutations:
            return
        self.rank = {}
        sizes = defaultdict(Counter)
        for (species, _), n in self.size.items():
            sizes[species][n] += 1
        for species, counts in sizes.items():
            below = 0
            total = sum(counts.values())
            for n, count in sorted(counts.items()):
                self.rank[species, n] = (below + count / 2) / total
                below += count

    def observe(self, family, tree, membership):
        scan = self.scan
        leaves = {leaf.name: leaf for leaf in tree.leaves()}
        genes = defaultdict(list)
        for gene in sorted(leaves):
            if gene in scan.genes:
                genes[scan.genes[gene]].append(gene)
        # A missing block is a control. Never look up a second pair after a miss.
        pairs = {}
        linked = {}
        for sp, ids in genes.items():
            if len(ids) < 2:
                continue
            present = set(ids)
            candidates = [(-self.size[sp, block], a, b, block)
                          for a in ids for b, (_, blocks) in scan.links.get(a, {}).items()
                          if b in present for block in blocks]
            if self.permutations:
                linked[sp] = {(sp, block) for _, _, _, block in candidates}
            choice = min(candidates, default=None)
            if choice is None:
                # Identifier ordering can co-locate tandem genes. Sample controls
                # independently of genomic order and of the rooted topology.
                a, b = Random(_seed(self.seed, (family, sp))).sample(ids, 2)
                choice = (0, a, b, None)
            pairs[sp] = choice
        if not pairs:
            return
        full = frozenset(membership[g] for g in leaves)
        ancestors = {}
        taxa = {}
        projected = scan._project(full)
        if self.hierarchy is not None:
            self.hierarchy.observe(self, tree, projected, pairs, genes, leaves, membership, ancestors, taxa)
        if not self.permutations:
            return
        for represented, node in projected.items():
            for sp in represented.intersection(linked):
                self.available[node].update(linked[sp])
            chosen = []
            for side in scan.groups[node]:
                available = side.intersection(pairs)
                if not available:
                    break
                chosen.append(min(available, key=lambda s: (pairs[s][0], s)))
            else:
                splits = []
                blocks = []
                for sp in chosen:
                    _, a, b, block = pairs[sp]
                    if sp not in ancestors:
                        ancestors[sp] = tree.common_ancestor([leaves[a], leaves[b]])
                        taxa[sp] = frozenset(membership[g] for g in ancestors[sp].leaf_names())
                    splits.append(ancestors[sp])
                    if block is not None:
                        blocks.append((sp, block))
                # A selected pair straddles the split in every represented daughter.
                hit = (len(splits[0].children) == 2 and all(s is splits[0] for s in splits)
                       and taxa[chosen[0]] == represented)
                stratum = tuple((s, len(genes[s])) for s in chosen)
                self.rows[node].append(Opportunity(family, stratum, tuple(blocks), hit))

    def partitions(self, node, evidence):
        # Competing ancestral OGs are outcomes too. A held-out vote must not
        # change which training blocks survive or which donors qualify.
        parts = [[], []]
        for r in self.rows[node]:
            fold = _seed(self.seed, r.family) % 2
            if any(f != r.family and _seed(self.seed, f) % 2 == fold
                   for key in r.blocks if key in evidence for f in evidence[key]):
                continue
            parts[fold].append(r)
        return parts


def adjust(pvalues):
    """Benjamini-Yekutieli adjustment, including uninformative tests as p=1."""
    m = len(pvalues)
    factor = m * math.fsum(1 / i for i in range(1, m + 1))
    result = [1.] * m
    bound = 1.
    for rank, index in reversed(list(enumerate(sorted(range(m), key=pvalues.__getitem__), 1))):
        bound = min(bound, pvalues[index] * factor / rank)
        result[index] = bound
    return result


def _weights(k, n, p, rank, survival, excess):
    """Binomial working model. The null distribution is obtained by permutation."""
    k, n, p = np.broadcast_arrays(k, n, p)
    null = k * np.log(p) + (n - k) * np.log1p(-p)
    if excess is None:
        # Integrate a uniform enrichment fraction over [0,1].
        tail = betaincc(k + 1, n - k + 1, p)
        with np.errstate(divide="ignore"):
            alt = betaln(k + 1, n - k + 1) + np.log(tail) - np.log1p(-p)
        # In a large block both likelihoods can underflow. Integration by
        # parts gives the likelihood ratio directly in the lower tail.
        tiny = tail < np.finfo(float).tiny
        if np.any(tiny):
            alt = np.array(alt)
            for index in zip(*np.nonzero(np.atleast_1d(tiny)), strict=True):
                idx = index if k.ndim else ()
                odds = (1 - p[idx]) / p[idx]
                ratio = 1 / (n[idx] + 1)
                for j in range(1, int(k[idx]) + 1):
                    ratio = (1 + j * odds * ratio) / (n[idx] - j + 1)
                alt[idx] = null[idx] + math.log(ratio)
    else:
        q = np.minimum(p + (1 - p) * excess, np.nextafter(1., 0.))
        alt = k * np.log(q) + (n - k) * np.log1p(-q)
    support = expit(alt - null + np.log(rank) - np.log1p(-rank))
    return 1 - survival * (1 - support)


class Panel:
    """One branch and one held-out family partition."""

    def __init__(self, data, rows, survival, seed):
        self.seed = seed
        self.survival = survival
        self.total = len(rows)
        strata = defaultdict(list)
        for r in rows:
            strata[r.stratum].append(r)
        self.groups = []
        selected, background = [], []
        for stratum in sorted(strata):
            group = sorted(strata[stratum], key=lambda x: x.family)
            anchored = [r for r in group if len(r.blocks) == len(stratum)]
            if not anchored:
                continue
            hits = sum(r.hit for r in group)
            selected.extend(anchored)
            background.extend([(hits + .5) / (len(group) + 1)] * len(anchored))
            self.groups.append((len(group), hits, len(anchored)))
        self.y = np.array([r.hit for r in selected], dtype=np.int32)
        self.sides = []
        self.expected = sum(length * (hits / size) for size, hits, length in self.groups)
        for keys in zip(*(r.blocks for r in selected), strict=True):
            blocks = sorted(set(keys))
            index = {b: j for j, b in enumerate(blocks)}
            ids = np.array([index[b] for b in keys])
            n = np.bincount(ids)
            p = np.bincount(ids, weights=background) / n
            components = [data.component[b] for b in blocks]
            labels = {b: i for i, b in enumerate(sorted(set(components)))}
            comp = np.array([labels[b] for b in components])
            length = np.array([data.size[b] for b in blocks])
            rank = np.array([data.rank[b[0], count] for b, count in zip(blocks, length, strict=True)])
            self.sides.append((blocks, ids, n, p, comp, length, rank))

    def permutations(self, draws):
        # Conditional on each stratum's vote count, draws without replacement
        # give the same random assignment as shuffling all labels including controls.
        rng = np.random.default_rng(self.seed)
        for start in range(0, draws, 128):
            batch = min(draws - start, 128)
            y = np.empty((batch, len(self.y)), dtype=np.int32)
            offset = 0
            for size, hits, length in self.groups:
                chunk = y[:, offset:offset+length]
                if hits in (0, size):
                    chunk.fill(int(hits > 0))
                else:
                    # Assign the first 'length' elements of a random permutation.
                    ones = rng.hypergeometric(hits, size-hits, length, size=batch)
                    chunk[:] = np.arange(length) < ones[:, None]
                    rng.permuted(chunk, axis=1, out=chunk)
                offset += length
            yield y

    def evaluate(self, draws, excess=None, *, parameters=None):
        lookups, detail = [], []
        if not self.sides:
            return 0., 1., detail
        for blocks, ids, n, p, comp, length, rank in self.sides:
            # A ragged lookup table needs just sum(n) + number of blocks entries.
            start = np.cumsum(n + 1) - n - 1
            j = np.repeat(np.arange(len(n)), n + 1)
            k = np.arange(len(j)) - start[j]
            if parameters is None:
                survival = self.survival
            else:
                contexts, effects = parameters(blocks)
                survival = contexts[j]
                excess = effects[j] if effects is not None else None
            w = _weights(k, n[j], p[j], rank[j], survival, excess)
            lookups.append((ids, start, k * w, comp))
            observed = np.bincount(ids, weights=self.y).astype(int)
            for i, (sp, b) in enumerate(blocks):
                detail.append(dict(species=sp, block_id=b, pairs=int(length[i]), rank=float(rank[i]),
                                   n=int(n[i]), k=int(observed[i]), background=float(p[i]),
                                   weight=float(w[start[i] + observed[i]])))

        def statistic(y):
            # Remove the strongest linked region separately for every random draw.
            values = []
            for ids, start, lookup, comp in lookups:
                offsets = np.arange(len(y))[:, None] * len(start)
                counts = np.bincount((offsets + ids).ravel(), weights=y.ravel(),
                                     minlength=y.shape[0]*len(start)).reshape(len(y), -1)
                votes = lookup[start + counts.astype(int)]
                width = comp.max() + 1
                regions = np.bincount((np.arange(len(y))[:, None] * width + comp).ravel(),
                                      weights=votes.ravel()).reshape(len(y), width)
                values.append(regions.sum(axis=1) - regions.max(axis=1))
            return np.minimum.reduce(values)

        observed = float(statistic(self.y[None, :])[0])
        if observed <= 0:
            return 0., 1., detail
        extreme = sum(np.count_nonzero(statistic(y) >= observed - 1.e-12)
                      for y in self.permutations(draws))
        return observed, (extreme + 1) / (draws + 1), detail


def _refit(donors):
    # Pool excess concordance above the matched background. Half a failure
    # keeps a perfect training set away from the boundary at one.
    observed = sum(int(panel.y.sum()) for panel in donors)
    expected = sum(panel.expected for panel in donors)
    possible = sum(len(panel.y) for panel in donors)
    if observed <= expected:
        return None
    return (observed - expected) / (possible - expected + .5)


def _all_blocks(data, node, older, row, updates, refits):
    """Score all compatible splits. This selection is outside the randomization test."""
    scan = data.scan
    paths = defaultdict(list)
    support = defaultdict(set)
    for (family, _), matches in groupby(scan.matches[node], key=lambda m: (m[0], m[5])):
        sides = [set() for _ in scan.groups[node]]
        for _, a, b, replicated, _, _ in matches:
            if replicated:
                species = scan.genes[a]
                for block in scan.links[a][b][1]:
                    key = species, block
                    if not older.get(key, set()) - {family}:
                        sides[scan._side[node][species]].add(key)
        if all(sides):
            paths[family].append(sides)
            for side in sides:
                for key in side:
                    support[key].add(family)

    # Estimate the background among all projectable anchored OGs in this
    # genome and branch, counting each family once within each block.
    totals, successes = Counter(), Counter()
    for key, count in data.available[node].items():
        totals[key[0]] += count
        successes[key[0]] += len(support.get(key, ()))
    keys = sorted(support)
    n = np.asarray([data.available[node][key] for key in keys], dtype=int)
    k = np.asarray([len(support[key]) for key in keys], dtype=int)
    if np.any(k > n) or len(paths) != row["clean_families"]:
        raise ValueError("Continuous block evidence disagrees with the clean OG screen")
    p = np.asarray([(successes[s] + .5) / (totals[s] + 1) for s, _ in keys])
    rank = np.asarray([data.rank[key[0], data.size[key]] for key in keys])
    weights = [_weights(k, n, p, rank, row["density_weight"], excess) for excess in [None, *updates]]
    lookup = {key: i for i, key in enumerate(keys)}

    def vote(options, values):
        return max(min(max(values[lookup[b]] for b in side) for side in split) for split in options)

    plain = math.fsum(vote(options, weights[0]) for options in paths.values())
    fitted = math.fsum(vote(options, weights[1 + _seed(data.seed, family) % 2])
                       for family, options in paths.items())
    extra = row["tree_weight"] * row["replicated_tree_only"]
    denom = row["eligible_families"]
    scores = dict(clean_families=len(paths), eligible_families=denom, anchored_votes=plain,
                  refit_anchored_votes=fitted, tree_votes=extra,
                  score=(plain + extra) / denom if denom else "NA",
                  refit_score=(fitted + extra) / denom if denom else "NA")
    hierarchical = {}
    if data.hierarchy is not None:
        models = []
        for offset in [None, *(r["offset"] for r in refits)]:
            context, fitted_excess = data.hierarchy.parameters(node, keys, None if offset == "NA" else offset)
            models.append(_weights(k, n, p, rank, context, fitted_excess))
        initial = math.fsum(vote(options, models[0]) for options in paths.values())
        updated = math.fsum(vote(options, models[1 + _seed(data.seed, family) % 2])
                            for family, options in paths.items())
        hierarchical = dict(context_score=(initial + extra) / denom if denom else "NA",
                            score=(updated + extra) / denom if denom else "NA",
                            anchored_votes=updated, tree_votes=extra)
    detail = [dict(species=sp, block_id=b, pairs=data.size[sp, b], rank=rank[i], n=n[i], k=k[i],
                   background=p[i], weight=weights[0][i], refit_fold0=weights[1][i], refit_fold1=weights[2][i])
              for i, (sp, b) in enumerate(keys)]
    return scores, detail, hierarchical


def analyze(data, age_rows, draws, seed, alpha):
    """Cross-fit two disjoint OG halves. Keep raw and refitted tests separate."""
    if draws < 1 or seed < 0 or not 0 < alpha < 1:
        raise ValueError("Block calibration requires positive draws, nonnegative seed and 0 < alpha < 1")
    scan = data.scan
    # Ancestor exclusions must apply even where there is no focal hit.
    by_node = defaultdict(lambda: defaultdict(set))
    for node, hits in scan.matches.items():
        for family, a, b, matched, _, _ in hits:
            if matched:
                for block in scan.links[a][b][1]:
                    by_node[node][scan.genes[a], block].add(family)
    nodes = sorted(scan.groups, key=scan.ids.get)
    if data.hierarchy is not None:
        data.hierarchy.prepare(scan, age_rows)
    panels, first = {}, {}
    branches, folds, blocks, all_blocks = [], [], [], []

    def conflicts(node):
        older = defaultdict(set)
        for ancestor in node.ancestors():
            for key, families in by_node.get(ancestor, {}).items():
                older[key].update(families)
        return older

    for node, row in zip(nodes, age_rows, strict=True):
        if row["branch_id"] != scan.ids[node]:
            raise ValueError("Mismatched branch in block calibration")
        parts = data.partitions(node, conflicts(node))
        for fold, rows in enumerate(parts):
            rng_seed = _seed(seed, f"{row['species_event_id']}/{fold}")
            panel = Panel(data, rows, row["density_weight"], rng_seed)
            panels[node, fold] = panel
            first[node, fold] = panel.evaluate(draws)

    for node, row in zip(nodes, age_rows, strict=True):
        ident = dict(species_event_id=row["species_event_id"], branch_id=row["branch_id"])
        by_fold, refits = [], []
        for fold in range(2):
            panel = panels[node, fold]
            raw, p, details = first[node, fold]
            # Never use the target branch, overlapping clades, or its test OGs
            # in either donor selection or the update. Do not iterate on calls.
            donors = [other for other in nodes if panel.sides and scan.taxa[other].isdisjoint(scan.taxa[node])
                      and first[other, 1-fold][1] <= alpha / len(nodes)]
            excess = _refit([panels[d, 1-fold] for d in donors])
            score, new_p, fitted = (panel.evaluate(draws, excess) if excess is not None
                                    else first[node, fold])
            for block, other in zip(details, fitted, strict=True):
                blocks.append(dict(**ident, fold=fold, **block, refit_weight=other["weight"]))
            result = dict(**ident, fold=fold, opportunities=panel.total, paired=len(panel.y),
                          hits=int(panel.y.sum()), expected=panel.expected, statistic=raw, p=p,
                          training_branches=",".join(str(scan.ids[d]) for d in donors) or "NA",
                          excess=excess if excess is not None else "NA", refit_statistic=score, refit_p=new_p)
            folds.append(result)
            by_fold.append(result)
            if data.hierarchy is not None:
                offset, tau = data.hierarchy.train(panels, donors, fold)
                params = partial(data.hierarchy.parameters, node, offset=offset)
                t, hp, _ = panel.evaluate(draws, parameters=params)
                refits.append(dict(**ident, fold=fold, training_branches=result["training_branches"],
                                   offset=offset if offset is not None else "NA",
                                   donor_variance=tau if tau is not None else "NA", statistic=t, p=hp))
        updates = [None if r["excess"] == "NA" else r["excess"] for r in by_fold]
        scores, detail, hierarchical = _all_blocks(data, node, conflicts(node), row, updates, refits)
        if data.hierarchy is not None:
            data.hierarchy.branch(scan, node, row, ident, refits, hierarchical)
        all_blocks.extend(dict(**ident, **b) for b in detail)
        status = ("missing_genome" if row["assessment"] == "missing_genome" else
                  "no_opportunities" if not any(r["opportunities"] for r in by_fold) else
                  "no_anchors" if not any(r["paired"] for r in by_fold) else "tested")
        branch = dict(**ident, descendant_taxa=row["descendant_taxa"], **scores, status=status,
                      refit_folds=sum(r["excess"] != "NA" for r in by_fold))
        for field in ("opportunities", "paired", "hits", "expected"):
            branch[field] = sum(r[field] for r in by_fold)
        for prefix in ("", "refit_"):
            field = prefix + "p"
            branch[field] = min(1., 2 * min(r[field] for r in by_fold))
        branches.append(branch)

    for prefix in ("", "refit_"):
        qvalues = adjust([r[prefix + "p"] for r in branches])
        for r, q in zip(branches, qvalues, strict=True):
            if r["status"] != "tested":
                r[prefix + "p"] = r[prefix + "q"] = "NA"
                r[prefix + "assessment"] = r["status"]
            else:
                r[prefix + "q"] = q
                r[prefix + "assessment"] = "enriched" if q <= alpha else "not_significant"
    return branches, folds, blocks, all_blocks


def write_results(output, data, age_rows, draws, seed, alpha, write_table):
    if not draws:
        data.hierarchy.screen(data.scan, age_rows)
        return dict(alpha=alpha, correction="BY", seed=seed, draws=0,
                    hierarchy=data.hierarchy.write(output, alpha, write_table))
    branches, folds, blocks, all_blocks = analyze(data, age_rows, draws, seed, alpha)
    write_table(output / "block_branches.tsv", branches, list(branches[0]))
    write_table(output / "block_folds.tsv", folds, list(folds[0]))
    write_table(output / "block_test_weights.tsv", blocks, (
        "species_event_id", "branch_id", "fold", "species", "block_id", "pairs", "rank",
        "n", "k", "background", "weight", "refit_weight"))
    write_table(output / "block_weights.tsv", all_blocks, (
        "species_event_id", "branch_id", "species", "block_id", "pairs", "rank",
        "n", "k", "background", "weight", "refit_fold0", "refit_fold1"))
    extra = {}
    if data.hierarchy is not None:
        extra["hierarchy"] = data.hierarchy.write(output, alpha, write_table)
    return dict(draws=draws, seed=seed, alpha=alpha, correction="BY", folds=2, **extra,
                minimum_branch_p=min(1., 2 / (draws + 1)),
                enriched=sum(r["assessment"] == "enriched" for r in branches),
                refit_enriched=sum(r["refit_assessment"] == "enriched" for r in branches),
                updated_folds=sum(r["refit_folds"] for r in branches))
