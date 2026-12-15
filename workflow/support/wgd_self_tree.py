"""All-branch, rooted duplication evidence from within-genome anchor pairs."""

from collections import Counter, defaultdict

try:
    from wgd_evidence import number, positional_feature, valid_position
except ImportError:
    from .wgd_evidence import number, positional_feature, valid_position


PAIR_FIELDS = ("species_event_id", "branch_id", "family_id", "species", "gene_a", "gene_b",
               "replicated_node", "ks_species_event_id", "ks_agreement")


def _components(observations):
    """Join blocks sharing matched loci. Count families lost on dropping one component."""
    parents, owners = {}, {}

    def root(k):
        while parents[k] != k:
            parents[k] = parents[parents[k]]
            k = parents[k]
        return k

    for _, species, loci, blocks in observations:
        for block in blocks:
            key = species, block
            parents.setdefault(key, key)
            for locus in loci:
                previous = owners.setdefault((species, locus), key)
                parents[root(previous)] = root(key)
    by_family = defaultdict(set)
    for family, species, _, blocks in observations:
        by_family[family].update(root((species, block)) for block in blocks)
    exclusive = Counter(next(iter(v)) for v in by_family.values() if len(v) == 1)
    return len({root(k) for k in parents}), max(exclusive.values(), default=0)


class SelfTreeScan:
    """One vote per OG, requiring the same ancestral duplication across daughters."""

    def __init__(self, tree, positions, anchors, *, inputs=None, intervals=None):
        from nwkit.clade_index import CladeIndex
        from nwkit.util import assign_branch_ids

        self.ids = assign_branch_ids(tree)
        self.index = CladeIndex(tree)
        self.taxa = {node: frozenset(node.leaf_names()) for node in tree.traverse()}
        self.groups = {node: tuple(self.taxa[c] for c in node.children) or (self.taxa[node],)
                       for node in tree.descendants()}
        self.sisters = {node: self.taxa[node.up] - self.taxa[node] for node in self.groups}
        self.clades = {self.taxa[node]: node for node in self.groups}
        self.eligible = Counter()
        self.complete = Counter()
        self.matches = defaultdict(list)
        self.genes = {}
        self.links = defaultdict(dict)
        pos = {r["gene_id"]: r for r in positions}
        if len(pos) != len(positions):
            raise ValueError("Duplicate self-synteny gene")
        for gene, row in pos.items():
            if not valid_position(row) or row["species"] not in self.taxa[tree]:
                raise ValueError(f"Invalid self-synteny coordinates for {gene}")
            self.genes[gene] = row["species"]
        for row in anchors:
            a, b = sorted((row["gene_a"], row["gene_b"]))
            if a not in pos or b not in pos or {self.genes[a], self.genes[b]} != {row["species"]}:
                raise ValueError("Self anchor does not match its species and coordinates")
            if positional_feature(a, b, pos)[0] in {"proximal", "distant_same_chromosome", "different_chromosomes"}:
                item = self.links[a].setdefault(b, ((pos[a]["locus_id"], pos[b]["locus_id"]), set()))
                item[1].add(row["block_id"])
        self.species = set(self.genes.values())
        if inputs is not None:
            beds, self_blocks = inputs
            for species, (links, _) in self_blocks.items():
                # Native genome coordinates have full annotation ranks and matched Ks.
                if species in self.species:
                    continue
                bed = beds[species]
                if not self.genes.keys().isdisjoint(bed):
                    raise ValueError("Shared gene identifiers across self-synteny inputs")
                self.species.add(species)
                self.genes.update(dict.fromkeys(bed, species))
                for (a, b), blocks in links.items():
                    if a >= b:
                        continue
                    ca, ra = bed[a]
                    cb, rb = bed[b]
                    if ca == cb:
                        sa, ea = intervals[a]
                        sb, eb = intervals[b]
                        if abs(ra - rb) <= 1 or max(sa, sb) < min(ea, eb):
                            continue
                    self.links[a][b] = ((a, b), blocks)

    def observe(self, family, gene_tree, membership):
        """Called by scan_duplications after checking archive and membership identity."""
        leaves = {n.name: n for n in gene_tree.leaves()}
        full = {membership[g] for g in leaves}
        placed = set()
        pairs = defaultdict(list)
        for a, leaf in leaves.items():
            if a in self.genes:
                if membership[a] != self.genes[a]:
                    raise ValueError("Self-synteny species differs from OG membership")
                placed.add(membership[a])
            for b in self.links.get(a, ()):
                if b in leaves:
                    pairs[gene_tree.common_ancestor([leaf, leaves[b]])].append((a, b))
        for node, groups in self.groups.items():
            if full & self.sisters[node] and all(placed & group for group in groups):
                self.eligible[node] += 1
                if self.taxa[node] <= full:
                    self.complete[node] += 1
        for ancestor, hits in pairs.items():
            if len(ancestor.children) != 2:
                continue
            copies = [{membership[g] for g in c.leaf_names()} for c in ancestor.children]
            node = self.clades.get(frozenset(copies[0] | copies[1]))
            if node is None or not full & self.sisters[node]:
                continue
            groups = self.groups[node]
            if not all(group & copy for group in groups for copy in copies):
                continue
            represented = {membership[a] for a, _ in hits}
            replicated = all(group & represented for group in groups)
            self.matches[node].extend((family, a, b, replicated) for a, b in hits)

    def pairs(self, anchors):
        """Annotate primary observations with optional Ks placements after scoring."""
        ages = {}
        for r in anchors:
            if (r.get("ks_status") == "ok" and r.get("placement_status") == "interval_supported"
                    and (number(r.get("ks")) or 0) > 0 and r.get("species_event_id")):
                key = tuple(sorted((r["gene_a"], r["gene_b"])))
                if ages.setdefault(key, r["species_event_id"]) != r["species_event_id"]:
                    raise ValueError("Inconsistent Ks assignment for one self pair")
        for node in sorted(self.matches, key=self.ids.get):
            clade = self.index.clade_id_for_node(node)
            for family, a, b, replicated in sorted(self.matches[node]):
                age = ages.get((a, b))
                yield dict(species_event_id=clade, branch_id=self.ids[node], family_id=family,
                           species=self.genes[a], gene_a=a, gene_b=b, replicated_node=int(replicated),
                           ks_species_event_id=age or "NA",
                           ks_agreement=("unavailable" if age is None else "same" if age == clade else "other"))

    def rows(self, anchors, min_score, min_blocks):
        agreement = Counter((r["branch_id"], r["ks_agreement"]) for r in self.pairs(anchors) if r["replicated_node"])
        result = []
        for node in sorted(self.groups, key=self.ids.get):
            groups = self.groups[node]
            branch = self.ids[node]
            matched, votes = set(), set()
            sides = [[] for group in groups]
            for family, a, b, replicated in self.matches[node]:
                matched.add(family)
                if replicated:
                    votes.add(family)
                    species = self.genes[a]
                    side = next(i for i, group in enumerate(groups) if species in group)
                    sides[side].append((family, species, *self.links[a][b]))
            counts, losses = zip(*(_components(side) for side in sides), strict=True)
            n = self.eligible[node]
            score = len(votes) / n if self.complete[node] else None
            if not all(group & self.species for group in groups):
                status = "missing_genome"
            elif not self.complete[node]:
                status = "insufficient_families"
            elif score < min_score or len(votes) < min_blocks:
                status = "below_threshold"
            elif min(counts) < min_blocks:
                status = "localized"
            else:
                status = "supported"
            result.append(dict(
                species_event_id=self.index.clade_id_for_node(node), branch_id=branch,
                descendant_taxa=self.index.csv_for_node(node), eligible_families=n,
                complete_families=self.complete[node], matched_families=len(matched),
                supporting_families=len(votes), self_tree_score=score if score is not None else "NA",
                minimum_score=min_score, minimum_blocks=min_blocks, fewest_components=min(counts),
                worst_one_component_score=(len(votes) - max(losses)) / n if self.complete[node] else "NA",
                assessment=status, ks_same_pairs=agreement[branch, "same"], ks_other_pairs=agreement[branch, "other"],
                ks_unavailable_pairs=agreement[branch, "unavailable"]))
        return result



def plot(tree, rows, output):
    """Draw one labelled row per non-root branch, even for zero-length edges."""
    from matplotlib import pyplot as plt
    from nwkit.clade_index import CladeIndex

    by_clade = {r["species_event_id"]: r for r in rows}
    index = CladeIndex(tree)
    nodes = list(tree.traverse("preorder"))
    order, depth = [], {tree: 0}
    stack = [(tree, False)]
    while stack:
        node, visit = stack.pop()
        if visit or node.is_leaf:
            order.append(node)
            continue
        for child in node.children:
            depth[child] = depth[node] + 1
        stack.extend((c, False) for c in reversed(node.children[1:]))
        stack.extend(((node, True), (node.children[0], False)))
    y = {node: i for i, node in enumerate(reversed(order))}
    height = max(depth.values())
    x = {node: depth[node] / height if not node.is_leaf else 1 for node in nodes}
    names = ("wgd_self_tree.pdf", "wgd_self_tree.png")
    fig, ax = plt.subplots(figsize=(14, 1.8 + .28 * len(nodes)))
    ax.set(xlim=(-.04, 3.45), ylim=(-.8, len(nodes) + 1.9))
    ax.axis("off")
    ax.text(0, len(nodes) + 1.1, "Self-synteny and rooted duplication screen   /   branching order only",
            fontsize=13, weight="bold")
    headers = ((1.08, "Branch"), (1.27, "Tip or clade"), (2.1, "OGs / eligible"), (2.5, "Score"),
               (2.72, "Assessment"), (3.17, "Ks agree / placed"))
    for col, label in headers:
        ax.text(col, len(nodes), label, weight="bold", fontsize=9)
    for node in nodes:
        if not node.is_leaf:
            ax.plot([x[node]] * 2, [y[node.children[0]], y[node.children[-1]]], color="#a7b5bf", lw=1)
        if node is tree:
            continue
        row = by_clade[index.clade_id_for_node(node)]
        status = row["assessment"]
        color = {"supported": "#00735a", "localized": "#a04a00", "below_threshold": "#43576a"}.get(status, "#81858c")
        bold = status == "supported"
        ax.plot([x[node.up], x[node]], [y[node]] * 2, lw=3 if bold else 1, color=color)
        ax.plot(x[node], y[node], "o", ms=4, color=color)
        ax.plot([x[node], 1.05], [y[node]] * 2, lw=.5, color="#c9cdd0", ls=":")
        name = node.name.replace("_", " ") if node.is_leaf else f"{len(list(node.leaf_names()))} taxa"
        score = row["self_tree_score"]
        same = int(row["ks_same_pairs"])
        placed = same + int(row["ks_other_pairs"])
        values = (row["branch_id"], name, f"{row['supporting_families']} / {row['eligible_families']}",
                  "NA" if score == "NA" else f"{float(score):.2%}", status.replace("_", " "),
                  f"{same} / {placed}" if placed else "NA")
        for (col, _), value in zip(headers, values, strict=True):
            ax.text(col, y[node], value, va="center", fontsize=9, color=color, weight="bold" if bold else "normal")
    fig.subplots_adjust(left=.02, right=.96, bottom=.02, top=.98)
    for name in names:
        fig.savefig(output / name, dpi=160, bbox_inches="tight")
    plt.close(fig)
    return names
