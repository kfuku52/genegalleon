"""Sample maximal foreground stems conditional on positive tip and clade counts."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import product

import numpy as np

# Stationary binary CTMC grid used for GeneGalleon's conditional comparisons.
RATES = (0.25, 1.0, 4.0, 16.0)
FREQUENCIES = (0.2, 0.5, 0.8)


@dataclass
class Phylogeny:
    """Tips first, then internal nodes in postorder. Edge i ends at node i."""

    names: tuple
    children: list
    lengths: np.ndarray  # no incoming edge for the root

    def __post_init__(self):
        n = len(self.names)
        self.sizes = [1] * n
        for a, b in self.children:
            self.sizes.append(self.sizes[a] + self.sizes[b])
        self.height = np.dot(self.lengths, self.sizes[:-1]) / n
        if not np.isfinite(self.height) or self.height <= 0:
            raise ValueError("Expected a finite positive mean tip height.")

    def foreground(self, response):
        """Return the single entering edge and sorted tips of each pure clade."""
        positive = list(response)
        stems = {}
        for a, b in self.children:
            positive.append(positive[a] and positive[b])
            if positive[a] != positive[b]:
                edge = a if positive[a] else b
                # The maximal clades are disjoint. Visit each descendant
                # once, even on a ladder with many nested positive subtrees.
                tips = []
                stack = [edge]
                while stack:
                    node = stack.pop()
                    if node < len(self.names):
                        tips.append(self.names[node])
                    else:
                        stack.extend(self.children[node - len(self.names)])
                stems[edge] = sorted(tips)
        return dict(sorted(stems.items(), key=lambda item: item[1]))


def _transitions(tree):
    """Log transition matrices, indexed by edge, grid point, parent and child state."""
    rates = np.repeat(RATES, len(FREQUENCIES))
    freq = np.tile(FREQUENCIES, len(RATES))
    change = -np.expm1(-tree.lengths[:, None] / tree.height * rates)
    up, down = change * freq, change * (1 - freq)
    matrix = np.stack([1 - up, up, down, 1 - down], axis=-1).reshape(len(change), -1, 2, 2)
    # The root has the stationary prior regardless of the placeholder parent state.
    root = np.stack([1 - freq, freq], axis=-1)
    return np.log(np.concatenate([matrix, np.broadcast_to(root[:, None], (1, len(freq), 2, 2))]))


def _splits(left, right, *target):
    """Possible daughter counts of a mixed node with known totals."""
    for key in left:
        other = tuple(t - x for t, x in zip(target, key, strict=True))
        if other in right:
            yield key, other


def _prune(tree, target, transition, transcriptome=None):
    """Log P(subtree counts | grid point, parent state), summing over node states."""
    n = len(tree.names)
    if transcriptome is None:
        total, clades = target
        tables = [{(0, 0): t[:, :, 0], (1, 1): t[:, :, 1]} for t in transition[:n]]
    else:
        total, clades, positive_tx = target
        if np.shape(transcriptome) != (n,) or not np.isin(transcriptome, (0, 1)).all():
            raise ValueError("Expected one binary transcriptome indicator per tip.")
        tx_sizes = list(map(int, transcriptome))
        n_tx = sum(tx_sizes)
        tables = [
            {(0, 0, 0): t[:, :, 0], (1, 1, tx): t[:, :, 1]} for t, tx in zip(transition[:n], tx_sizes, strict=True)
        ]
    for node, (a, b) in enumerate(tree.children, n):
        size = tree.sizes[node]
        if transcriptome is not None:
            tx_sizes.append(tx_sizes[a] + tx_sizes[b])
            outside_tx = n_tx - tx_sizes[node]
            outside_genomes = n - size - outside_tx
        mass = {}
        left, right = tables[a], tables[b]
        # At the root only the observed totals matter. Avoid the largest
        # Cartesian product by looking up each complementary split directly.
        pairs = _splits(left, right, *target) if size == n else product(left, right)
        for lkey, rkey in pairs:
            p = lkey[0] + rkey[0]
            # Pure daughters coalesce into one lineage at a pure parent.
            k = 1 if p == size else lkey[1] + rkey[1]
            if p > total or size - p > n - total or k > clades or k + total - p < clades:
                continue
            key = p, k
            if transcriptome is not None:
                # Source counts add even when pure daughters coalesce. The
                # remaining positives of each source must fit outside this node.
                tx = lkey[2] + rkey[2]
                remaining_tx = positive_tx - tx
                if not (0 <= remaining_tx <= outside_tx and 0 <= total - p - remaining_tx <= outside_genomes):
                    continue
                key = p, k, tx
            mass[key] = np.logaddexp(mass.get(key, -np.inf), left[lkey] + right[rkey])
        t = transition[node]
        tables.append(
            {key: np.logaddexp(t[:, :, 0] + m[:, 0, None], t[:, :, 1] + m[:, 1, None]) for key, m in mass.items()}
        )
    return tables


def _sample_rows(rng, log_weights, groups):
    """One categorical draw per replicate, sharing a CDF within each group."""
    cdf = np.cumsum(np.exp(log_weights - log_weights.max(axis=1, keepdims=True)), axis=1)
    cdf /= cdf[:, -1:]
    u = rng.random(len(groups))
    choice = np.empty(len(groups), dtype=int)
    for g in np.unique(groups):
        take = groups == g
        choice[take] = np.searchsorted(cdf[g], u[take], side="right")
    return choice


def simulate_stems(tree, target, replicates, seed, transcriptome=None):
    """Draw i.i.d. stems given (positive tips, clades[, positive transcriptomes]).

    With a third count, supply binary transcriptome indicators in tree tip order.
    """
    rng = np.random.default_rng(seed)
    transition = _transitions(tree)
    tables = _prune(tree, target, transition, transcriptome)
    if target not in tables[-1]:
        raise ValueError("No foreground placement satisfies the requested counts.")
    # Uniform prior on grid points, updated by the probability of the counts.
    log_mass = tables[-1][target][:, 0]
    models = _sample_rows(rng, log_mass[None, :], np.zeros(replicates, dtype=int))
    draws = np.empty((replicates, target[1]), dtype=int)
    cursor = np.zeros(replicates, dtype=int)
    # Group draws reaching the same subtree with the same conditioning counts.
    # A group index encodes both the grid point and the state of the parent.
    pending = [defaultdict(list) for _ in tree.sizes]
    pending[-1][target].append((np.arange(replicates), 2 * models))
    n = len(tree.names)
    for node in range(len(tree.sizes) - 1, n - 1, -1):
        a, b = tree.children[node - n]
        for counts, parts in pending[node].items():
            rows, groups = (np.concatenate(x) for x in zip(*parts, strict=True))
            splits = list(_splits(tables[a], tables[b], *counts))
            joint = np.stack([tables[a][ka] + tables[b][kb] for ka, kb in splits], axis=-1)
            weights = transition[node][:, :, :, None] + joint[:, None, :, :]
            choice = _sample_rows(rng, weights.reshape(-1, 2 * len(splits)), groups)
            state, split = divmod(choice, len(splits))
            child_groups = 2 * models[rows] + state
            for index in np.unique(split):
                take = split == index
                subset = rows[take]
                for child, key in zip((a, b), splits[index], strict=True):
                    if key[0] == tree.sizes[child]:
                        draws[subset, cursor[subset]] = child
                        cursor[subset] += 1
                    elif key[0]:
                        pending[child][key].append((subset, child_groups[take]))
        pending[node].clear()
    if not np.all(cursor == target[1]):
        raise RuntimeError("Conditional simulation failed to preserve the foreground clade count.")
    return draws
