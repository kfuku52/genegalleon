"""All-branch, rooted duplication evidence from within-genome anchor pairs."""

from collections import Counter, defaultdict
from itertools import chain, combinations, product

try:
    from wgd_evidence import number, positional_feature, valid_position
except ImportError:
    from .wgd_evidence import number, positional_feature, valid_position


PAIR_FIELDS = ("species_event_id", "branch_id", "family_id", "species", "gene_a", "gene_b",
               "replicated_node", "ks_species_event_id", "ks_agreement", "complete_family")
COPY_FLAGS = ("nested_replicated", "depth_three", "triangle", "replicated_triangle")
WITNESS_FIELDS = ("species", "gene_a", "gene_b", "gene_c", "block_ab", "block_ac", "block_bc")
COPY_FIELDS = ("species_event_id", "branch_id", "family_id", *COPY_FLAGS, *WITNESS_FIELDS)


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
        self.copy_groups = defaultdict(dict)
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

        # Retain only linked loci for testing the two ends of an open three-copy path.
        self.coords = {}
        for a, partners in self.links.items():
            for gene in (a, *partners):
                if gene in self.coords:
                    continue
                if gene in pos:
                    r = pos[gene]
                    self.coords[gene] = (r["locus_id"], r["seqid"], int(r["rank"]), int(r["start"]), int(r["end"]))
                else:
                    chrom, rank = beds[self.genes[gene]][gene]
                    self.coords[gene] = (gene, chrom, rank, *intervals[gene])

    def _separate(self, a, b):
        la, ca, ra, sa, ea = self.coords[a]
        lb, cb, rb, sb, eb = self.coords[b]
        return la != lb and (ca != cb or (abs(ra - rb) > 1 and max(sa, sb) >= min(ea, eb)))

    def _triplets(self, copies, edges):
        """One gene per copy group, with two or three distinct self blocks in one genome."""
        group = {g: i for i, genes in enumerate(copies) for g in genes}
        neighbors = defaultdict(dict)
        for a, b in edges:
            blocks = self.links[a][b][1]
            neighbors[a][b] = neighbors[b][a] = blocks
        for a, links in neighbors.items():
            for b, c in combinations(sorted(links), 2):
                if group[b] == group[c] or not self._separate(b, c):
                    continue
                # All edges cross groups by construction. The outer ends can lack a direct link.
                closure = neighbors[b].get(c, set())
                for ab, ac in product(sorted(links[b]), sorted(links[c])):
                    if ab != ac:
                        third = closure - {ab, ac}
                        yield (bool(third), self.genes[a], a, b, c, ab, ac, min(third) if third else "NA")

    def _observe_copies(self, node, family, ancestor, pairs, membership):
        """Count three-clade patterns within a single replicated primary split."""
        groups = self.groups[node]
        for inner, other in (ancestor.children, reversed(ancestor.children)):
            if len(inner.children) != 2:
                continue
            copies = [list(c.leaf_names()) for c in (*inner.children, other)]
            if not all(group & {membership[g] for g in genes} for genes in copies[:2] for group in groups):
                continue
            inner_hits = pairs.get(inner, ())
            nested = {membership[a] for a, _ in inner_hits}
            result = self.copy_groups[node].setdefault(family, dict.fromkeys(COPY_FLAGS, 0))
            if all(group & nested for group in groups):
                result["nested_replicated"] = 1
            closed = set()
            for hit in self._triplets(copies, chain(pairs[ancestor], inner_hits)):
                if hit[0]:
                    closed.add(hit[1])
                if "witness" not in result or hit > result["witness"]:
                    result["witness"] = hit
            if closed:
                result["triangle"] = 1
            if all(group & closed for group in groups):
                result["replicated_triangle"] = 1
            if "witness" in result:
                result["depth_three"] = 1

    def copy_rows(self):
        for node in sorted(self.copy_groups, key=self.ids.get):
            for family, record in sorted(self.copy_groups[node].items()):
                hit = record.get("witness")
                yield dict(species_event_id=self.index.clade_id_for_node(node), branch_id=self.ids[node],
                           family_id=family, **{flag: record[flag] for flag in COPY_FLAGS},
                           **dict(zip(WITNESS_FIELDS, hit[1:] if hit else ["NA"] * len(WITNESS_FIELDS), strict=True)))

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
        # Project only absent tips. Retain the original sister and every daughter
        # so that two branches on a collapsed path cannot claim the same split.
        projected = {}
        for node, groups in self.groups.items():
            if not full & self.sisters[node] or not all(full & group for group in groups):
                continue
            projected[self.taxa[node] & full] = node
            if all(placed & group for group in groups):
                self.eligible[node] += 1
                if self.taxa[node] <= full:
                    self.complete[node] += 1
        for ancestor, hits in pairs.items():
            if len(ancestor.children) != 2:
                continue
            copies = [{membership[g] for g in c.leaf_names()} for c in ancestor.children]
            node = projected.get(frozenset(copies[0] | copies[1]))
            if node is None:
                continue
            groups = self.groups[node]
            if not all(group & copy for group in groups for copy in copies):
                continue
            represented = {membership[a] for a, _ in hits}
            replicated = all(group & represented for group in groups)
            complete = self.taxa[node] <= full
            self.matches[node].extend((family, a, b, replicated, complete) for a, b in hits)
            if replicated:
                self._observe_copies(node, family, ancestor, pairs, membership)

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
            for family, a, b, replicated, complete in sorted(self.matches[node]):
                age = ages.get((a, b))
                yield dict(species_event_id=clade, branch_id=self.ids[node], family_id=family,
                           species=self.genes[a], gene_a=a, gene_b=b, replicated_node=int(replicated),
                           ks_species_event_id=age or "NA", complete_family=int(complete),
                           ks_agreement=("unavailable" if age is None else "same" if age == clade else "other"))

    def rows(self, anchors, min_score, min_blocks):
        agreement = Counter((r["branch_id"], r["ks_agreement"]) for r in self.pairs(anchors) if r["replicated_node"])
        result = []
        for node in sorted(self.groups, key=self.ids.get):
            groups = self.groups[node]
            branch = self.ids[node]
            matched, votes, exact = set(), set(), set()
            sides = [[] for group in groups]
            for family, a, b, replicated, complete in self.matches[node]:
                matched.add(family)
                if replicated:
                    votes.add(family)
                    if complete:
                        exact.add(family)
                    species = self.genes[a]
                    side = next(i for i, group in enumerate(groups) if species in group)
                    sides[side].append((family, species, *self.links[a][b]))
            counts, losses = zip(*(_components(side) for side in sides), strict=True)
            n = self.eligible[node]
            score = len(votes) / n if n else None
            copies = self.copy_groups.get(node, {})
            if not all(group & self.species for group in groups):
                status = "missing_genome"
            elif not n:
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
                worst_one_component_score=(len(votes) - max(losses)) / n if n else "NA",
                assessment=status, ks_same_pairs=agreement[branch, "same"], ks_other_pairs=agreement[branch, "other"],
                ks_unavailable_pairs=agreement[branch, "unavailable"],
                complete_supporting_families=len(exact), partial_supporting_families=len(votes - exact),
                complete_case_score=len(exact) / self.complete[node] if self.complete[node] else "NA",
                strict_score=len(exact) / n if self.complete[node] else "NA",
                three_group_families=len(copies),
                **{flag + "_families": sum(r[flag] for r in copies.values()) for flag in COPY_FLAGS}))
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
    fig, ax = plt.subplots(figsize=(17, 1.8 + .28 * len(nodes)))
    ax.set(xlim=(-.04, 4.32), ylim=(-.8, len(nodes) + 1.9))
    ax.axis("off")
    ax.text(0, len(nodes) + 1.1, "Self-synteny and rooted duplication screen   /   branching order only",
            fontsize=13, weight="bold")
    headers = ((1.08, "Branch"), (1.27, "Tip or clade"), (2.1, "OGs / eligible"), (2.5, "Score"),
               (2.72, "Assessment"), (3.17, "Ks agree / placed"), (3.64, "Complete"),
               (3.93, "3 groups / triangles"))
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
                  f"{same} / {placed}" if placed else "NA",
                  "NA" if row.get("complete_case_score", "NA") == "NA" else f"{float(row['complete_case_score']):.2%}",
                  f"{row['three_group_families']} / {row['triangle_families']}" if "triangle_families" in row else "NA")
        for (col, _), value in zip(headers, values, strict=True):
            ax.text(col, y[node], value, va="center", fontsize=9, color=color, weight="bold" if bold else "normal")
    fig.subplots_adjust(left=.02, right=.96, bottom=.02, top=.98)
    for name in names:
        fig.savefig(output / name, dpi=160, bbox_inches="tight")
    plt.close(fig)
    return names
