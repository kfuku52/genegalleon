"""All-branch, rooted duplication evidence from within-genome anchor pairs."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import chain, combinations, groupby, product

try:
    from wgd_evidence import number, positional_feature, valid_position
except ImportError:
    from .wgd_evidence import number, positional_feature, valid_position


PAIR_FIELDS = ("species_event_id", "branch_id", "family_id", "species", "gene_a", "gene_b",
               "replicated_node", "ks_species_event_id", "ks_agreement", "complete_family")
BLOCK_FIELDS = ("species", "block_id", "species_event_id", "branch_id", "supporting_families",
                "ancestor_families", "ancestor_branch_ids", "family_ids", "placement", "leading_branch_id")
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


def _assessment(available, n, votes, components, min_score, min_blocks):
    if not available:
        return "missing_genome"
    if not n:
        return "insufficient_families"
    if votes / n < min_score or votes < min_blocks:
        return "below_threshold"
    return "localized" if components < min_blocks else "supported"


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
        self._side = {node: {species: i for i, group in enumerate(groups) for species in group}
                      for node, groups in self.groups.items()}
        self._project = lru_cache(maxsize=128)(self._project_branches)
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

    def _project_branches(self, full):
        # The original sister and every daughter must be present. Only missing tips
        # can be projected away. Cache the bounded set of recent taxon patterns.
        return {self.taxa[node] & full: node for node, groups in self.groups.items()
                if not full.isdisjoint(self.sisters[node]) and all(not full.isdisjoint(g) for g in groups)}

    def observe(self, family, gene_tree, membership):
        """Called by scan_duplications after checking archive and membership identity."""
        leaves = {n.name: n for n in gene_tree.leaves()}
        full = frozenset(membership[g] for g in leaves)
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
        projected = self._project(full)
        for node in projected.values():
            if all(not placed.isdisjoint(group) for group in self.groups[node]):
                self.eligible[node] += 1
                if self.taxa[node] <= full:
                    self.complete[node] += 1
        for split, (ancestor, hits) in enumerate(pairs.items()):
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
            self.matches[node].extend((family, a, b, replicated, complete, split) for a, b in hits)
            if replicated:
                self._observe_copies(node, family, ancestor, pairs, membership)
        return leaves, projected

    @staticmethod
    def _ages(anchors):
        ages = {}
        for r in anchors:
            if (r.get("ks_status") == "ok" and r.get("placement_status") == "interval_supported"
                    and (number(r.get("ks")) or 0) > 0 and r.get("species_event_id")):
                key = tuple(sorted((r["gene_a"], r["gene_b"])))
                if ages.setdefault(key, r["species_event_id"]) != r["species_event_id"]:
                    raise ValueError("Inconsistent Ks assignment for one self pair")
        return ages

    def pairs(self, anchors):
        """Annotate primary observations with optional Ks placements after scoring."""
        ages = self._ages(anchors)
        for node in sorted(self.matches, key=self.ids.get):
            clade = self.index.clade_id_for_node(node)
            for family, a, b, replicated, complete, _ in sorted(self.matches[node]):
                age = ages.get((a, b))
                yield dict(species_event_id=clade, branch_id=self.ids[node], family_id=family,
                           species=self.genes[a], gene_a=a, gene_b=b, replicated_node=int(replicated),
                           ks_species_event_id=age or "NA", complete_family=int(complete),
                           ks_agreement=("unavailable" if age is None else "same" if age == clade else "other"))

    def _block_votes(self, output, minimum):
        """Index distinct replicated OGs by genome and block, never by block number alone."""
        blocks = defaultdict(lambda: defaultdict(set))
        for node, matches in self.matches.items():
            for family, a, b, replicated, _, _ in matches:
                if replicated:
                    for block in self.links[a][b][1]:
                        blocks[self.genes[a], block][node].add(family)

        votes = defaultdict(dict)
        for (species, block), branches in sorted(blocks.items()):
            if output is not None:
                best = max(map(len, branches.values()))
                leaders = [n for n, ogs in branches.items() if len(ogs) == best]
                if best < minimum:
                    placement = "sparse"
                elif len(leaders) > 1:
                    placement = "tie"
                else:
                    placement = "mixed" if len(branches) > 1 else "concordant"
                lead = self.ids[leaders[0]] if placement in {"concordant", "mixed"} else "NA"
            for node, families in sorted(branches.items(), key=lambda item: self.ids[item[0]]):
                older = [other for other in branches if self.taxa[node] < self.taxa[other]]
                ancestors = set().union(*(branches[other] for other in older))
                votes[node][species, block] = len(families), ancestors
                if output is not None:
                    output.append(dict(species=species, block_id=block, branch_id=self.ids[node],
                                       species_event_id=self.index.clade_id_for_node(node),
                                       supporting_families=len(families), ancestor_families=len(ancestors),
                                       ancestor_branch_ids=",".join(map(str, sorted(self.ids[o] for o in older))) or "NA",
                                       family_ids=",".join(sorted(families)), placement=placement,
                                       leading_branch_id=lead))
        return votes

    def _block_support(self, node, evidence, minimum, allowed):
        """After filtering, require all daughters to retain evidence at the same split."""
        groups = self.groups[node]
        sides = [[] for _ in groups]
        dense_families, families = set(), set()
        # observe() appends all pairs from a given duplication consecutively.
        for (family, _), group in groupby(self.matches[node], key=lambda hit: (hit[0], hit[5])):
            retained = []
            dense, covered = set(), set()
            for _, a, b, replicated, _, _ in group:
                if not replicated:
                    continue
                species = self.genes[a]
                side = self._side[node][species]
                loci, blocks = self.links[a][b]
                keep = []
                for block in blocks:
                    count, older = evidence[species, block]
                    if count >= minimum:
                        dense.add(side)
                        if len(older) - (family in older) <= allowed:
                            keep.append(block)
                if keep:
                    covered.add(side)
                    retained.append((side, (family, species, loci, keep)))
            if len(dense) == len(groups):
                dense_families.add(family)
            if len(covered) == len(groups):
                families.add(family)
                for side, observation in retained:
                    sides[side].append(observation)
        return len(dense_families), len(families), min(_components(side)[0] for side in sides)

    def rows(self, anchors, min_score, min_blocks, *, block_output=None, min_block_families=3, max_ancestor_families=0):
        if min_block_families < 1 or max_ancestor_families < 0:
            raise ValueError("Invalid block concordance thresholds")
        blocks = self._block_votes(block_output, min_block_families)
        ages = self._ages(anchors)
        result = []
        for node in sorted(self.groups, key=self.ids.get):
            groups = self.groups[node]
            branch = self.ids[node]
            clade = self.index.clade_id_for_node(node)
            agreement = Counter()
            matched, votes, exact = set(), set(), set()
            sides = [[] for group in groups]
            for family, a, b, replicated, complete, _ in self.matches[node]:
                matched.add(family)
                if replicated:
                    votes.add(family)
                    if complete:
                        exact.add(family)
                    species = self.genes[a]
                    agreement[ages.get((a, b))] += 1
                    side = self._side[node][species]
                    sides[side].append((family, species, *self.links[a][b]))
            counts, losses = zip(*(_components(side) for side in sides), strict=True)
            n = self.eligible[node]
            score = len(votes) / n if n else None
            copies = self.copy_groups.get(node, {})
            available = all(group & self.species for group in groups)
            status = _assessment(available, n, len(votes), min(counts), min_score, min_blocks)
            dense, retained, spread = self._block_support(node, blocks[node], min_block_families, max_ancestor_families)
            screened = _assessment(available, n, retained, spread, min_score, min_blocks)
            review = "NA"
            if status == "supported" and screened != "supported":
                if screened == "localized":
                    review = "limited_spread"
                elif dense < min_blocks or dense / n < min_score:
                    review = "sparse_blocks"
                else:
                    review = "ancestor_conflict"
            result.append(dict(
                species_event_id=self.index.clade_id_for_node(node), branch_id=branch,
                descendant_taxa=self.index.csv_for_node(node), eligible_families=n,
                complete_families=self.complete[node], matched_families=len(matched),
                supporting_families=len(votes), self_tree_score=score if score is not None else "NA",
                minimum_score=min_score, minimum_blocks=min_blocks, fewest_components=min(counts),
                worst_one_component_score=(len(votes) - max(losses)) / n if n else "NA",
                assessment=status, ks_same_pairs=agreement[clade],
                ks_other_pairs=sum(agreement.values()) - agreement[clade] - agreement[None],
                ks_unavailable_pairs=agreement[None],
                complete_supporting_families=len(exact), partial_supporting_families=len(votes - exact),
                complete_case_score=len(exact) / self.complete[node] if self.complete[node] else "NA",
                strict_score=len(exact) / n if self.complete[node] else "NA",
                three_group_families=len(copies),
                **{flag + "_families": sum(r[flag] for r in copies.values()) for flag in COPY_FLAGS},
                min_block_families=min_block_families, max_ancestor_families=max_ancestor_families,
                block_supporting_families=retained, block_score=retained / n if n else "NA",
                block_fewest_components=spread, block_assessment=screened,
                block_sensitive=int(review != "NA"), dense_block_families=dense, block_review=review))
        return result


def _tree_pdf(path, tree, order, x, records, *, weighted, depths, genome_screen=False):
    """Fit the same branch data to the journal width using native Helvetica point metrics."""
    from matplotlib import pyplot as plt
    from matplotlib.backends.backend_pdf import RendererPdf
    from matplotlib.font_manager import FontProperties

    width, margin, pitch = 7.2 * 72, 7, 9.25
    headers = ["ID", "Tip or clade", "OGs/eligible", "Score", "Assessment", "Ks", "Complete", "Triples", "Block"]
    if genome_screen:
        headers[2:4] = ["Clean/eligible", "Adj. P"]
        headers[6:] = ["Regions", "Age %", "Age call"]
    elif weighted:
        headers[6], headers[7] = "Anchor", "Young-old"
    consensus = any("weighted_status" in r for r in depths.values())
    if depths:
        headers.extend(("Observed", "Weighted") if consensus else ("Depth", "Replication"))
    show_ks = any(values[5] != "NA" for values, _, _ in records.values())
    columns = [i for i in range(len(headers)) if i != 5 or show_ks]
    compact = (2, 3, 5, 6, 7) if genome_screen else (2, 3, 5, 6, 7, 8)
    cells = {}
    for node, (values, _, _) in records.items():
        row = [str(v) for v in values]
        for i in compact:
            row[i] = row[i].replace("%", "").replace(" ", "")
        cells[node] = row

    with plt.rc_context({"pdf.use14corefonts": True, "text.usetex": False, "savefig.bbox": None}):
        renderer = RendererPdf(None, 72, 1, 7.2)
        font = FontProperties(family="Helvetica", size=8, weight="normal", style="normal")

        @lru_cache(maxsize=1024)
        def measure(text):
            return renderer.get_text_width_height_descent(text, font, False)[0]

        def wrap(text, limit):
            lines = []
            while measure(text) > limit:
                end = 1
                while end < len(text) and measure(text[:end+1]) <= limit:
                    end += 1
                split = text.rfind(" ", 0, end+1)
                end = split if split > 0 else end
                lines.append(text[:end])
                text = text[end:].lstrip()
            return [*lines, text]

        # Reserve space for topology. Wrap unusually long labels rather than shrinking the font.
        widths = {i: max(measure(headers[i]), max(measure(r[i]) for r in cells.values())) for i in columns}
        available = width - 2 * margin - 60
        gap = min(7, max(4, (available - sum(widths.values())) / len(columns)))
        excess = sum(widths.values()) + gap * len(columns) - available
        for i in sorted(columns, key=lambda j: widths[j] - measure(headers[j]), reverse=True):
            if excess <= 0:
                break
            shrink = min(excess, widths[i] - measure(headers[i]))
            widths[i] -= shrink
            excess -= shrink
        right = width - margin
        positions = {}
        for i in reversed(columns):
            left = right - widths[i]
            positions[i] = (left, "left") if i in (1, 4, 10) else (right, "right")
            right = left - gap
        tx = {n: margin + f * (right - margin) for n, f in x.items()}
        body = {n: {i: wrap(row[i], widths[i]) for i in columns} for n, row in cells.items()}
        y = {}
        cursor = 32
        for node in order:
            if node is tree:
                continue
            advance = max(map(len, body[node].values())) * pitch
            y[node] = cursor + advance / 2
            cursor += advance
        metric = ("Genome tests use BY adjustment over branches. Age score and call are for comparison." if genome_screen else
                  "Age-weighted score, anchored component, young and old endpoints, and block score in %." if weighted else
                  "Score, complete-case and block scores in %. Triples = three groups / triangles.")
        notes = [metric + (" Ks = agreeing / placed pairs." if show_ks else " No Ks pairs placed.")]
        if consensus:
            notes.append("Weighted = depth (weight share, not probability). ? = one supporting reference. Split = targets disagree.")
        elif depths:
            notes.append("Depth counts target contigs replicated across reference contigs. Mixed shows support for the upper value.")
        height = cursor + 10 * len(notes) + 12
        fig = plt.figure(figsize=(7.2, height / 72))
        ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
        ax.axis("off")
        ink = "#193749"

        def label(pos, top, text, color=ink, align="left"):
            ax.text(pos, top, text, ha=align, va="center", fontproperties=font, color=color, parse_math=False)

        label(margin, 9, "Genome-level self-synteny and rooted gene duplications" if genome_screen else
              "Self-synteny and rooted gene duplications" + ("   /   Age-weighted" if weighted else ""))
        label(width - margin, 9, f"{len(y)} branches   /   Branching order only", align="right")
        marks = [(width / 2, 9)]
        label(width / 2 + 6, 9, "Supported WGD")
        ax.axhspan(16, 29, facecolor="#e6eef2", linewidth=0)
        for i, (pos, align) in positions.items():
            label(pos, 22.5, headers[i], align=align)
        for node in order:
            if not node.is_leaf:
                ax.plot([tx[node]] * 2, [y[c] for c in node.children], color="#869eab", lw=.55)
            if node is tree:
                continue
            _, color, highlight = records[node]
            if highlight:
                ax.axhspan(y[node] - pitch/2, y[node] + pitch/2, xmin=(right+1)/width,
                           facecolor="#eaf6f2", linewidth=0)
            ax.plot([tx[node.up], tx[node]], [y[node]] * 2, lw=1.5 if highlight else .6, color=color)
            if highlight:
                marks.append(((tx[node.up] + tx[node]) / 2, y[node]))
            else:
                ax.plot(tx[node], y[node], "o", ms=2.3, color=color, markeredgewidth=0)
            ax.plot([tx[node]+1.6, right+1.6], [y[node]] * 2, lw=.4, color="#a6b8c3", ls=":")
            for i, lines in body[node].items():
                pos, align = positions[i]
                for k, line in enumerate(lines):
                    label(pos, y[node] + pitch * (k - (len(lines)-1)/2), line, color, align)
        ax.plot(*zip(*marks, strict=True), marker="D", ls="none", ms=3.6, color="#89275e",
                markeredgecolor="white", markeredgewidth=.45, zorder=4)
        ax.plot([margin, width-margin], [cursor+2] * 2, color="#97b1bd", lw=.55)
        for i, text in enumerate(notes):
            label(margin, cursor+10+10*i, text)
        try:
            fig.savefig(path, format="pdf")
        finally:
            plt.close(fig)


def _weighted_cells(row):
    bins = row["repeated_depth_histogram"].split(",")
    observed = "/".join(b.split(":")[0] for b in bins if b)
    status = row["weighted_status"]
    if status in ("replicated", "one_reference"):
        flag = "?" if status == "one_reference" else ""
        label = f"{row['leading_depth']}x{flag} ({float(row['leading_share']):.0%})"
    elif status in ("not_supported", "no_unique_path"):
        label = "-"
    elif status == "target_conflict":
        label = "split"
    else:
        label = status.replace("_", " ")
    return (observed + "x" if observed else "-", label)


def plot(tree, rows, output, *, age_rows=(), genome_rows=(), depth_rows=()):
    """Draw one labelled row per non-root branch, even for zero-length edges."""
    from matplotlib import pyplot as plt
    from nwkit.clade_index import CladeIndex

    by_clade = {r["species_event_id"]: r for r in rows}
    weighted = {r["species_event_id"]: r for r in age_rows}
    if age_rows and (weighted.keys() != by_clade.keys() or len(weighted) != len(age_rows)):
        raise ValueError("Age and self-synteny branches must match")
    genomes = {r["species_event_id"]: r for r in genome_rows}
    if genome_rows and (not weighted or genomes.keys() != by_clade.keys() or len(genomes) != len(genome_rows)):
        raise ValueError("Genome, age and self-synteny branches must match")
    depths = {r["species_event_id"]: r for r in depth_rows}
    if depth_rows and (depths.keys() != by_clade.keys() or len(depths) != len(depth_rows)):
        raise ValueError("Depth and self-synteny branches must match")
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
    fig, ax = plt.subplots(figsize=(22 if depths else 19, 1.8 + .28 * len(nodes)))
    ax.set(xlim=(-.04, 5.86 if depths else 5.04), ylim=(-.8, len(nodes) + 1.9))
    ax.axis("off")
    title = "Self-synteny and rooted duplication screen"
    if genomes:
        title += "   /   genome tests with BY adjustment"
    elif weighted:
        title += "   /   age-weighted score, endpoint assessment"
    consensus = any("weighted_status" in r for r in depths.values())
    if consensus:
        title += "   /   ? = one supporting reference, split = targets disagree"
    elif depths:
        title += "   /   depth counts target contigs replicated across reference contigs"
    ax.text(0, len(nodes) + 1.1, title + "   /   branching order only", fontsize=13, weight="bold")
    headers = ((1.08, "Branch"), (1.27, "Tip or clade"), (2.1, "OGs / eligible"), (2.5, "Score"),
               (2.72, "Assessment"), (3.26, "Ks agree / placed"), (3.73, "Complete"),
               (4.02, "3 groups / triangles"), (4.55, "Block score"))
    if genomes:
        headers = (*headers[:2], (2.1, "Clean / eligible"), (2.5, "Adj. P"), *headers[4:6],
                   (3.73, "Regions"), (4.02, "Age score"), (4.42, "Age call"))
    elif weighted:
        headers = (*headers[:2], (2.1, "Basic / eligible"), (2.5, "Age score"), *headers[4:6],
                   (3.73, "Anchored"), (4.02, "Young to old"), (4.55, "Block score"))

    def percent(value):
        return "NA" if value == "NA" else f"{float(value):.2%}"

    if consensus:
        headers += ((4.98, "Observed"), (5.27, "Weighted share"))
    elif depths:
        headers += ((4.98, "Depth"), (5.24, "Replication"))
    for col, label in headers:
        ax.text(col, len(nodes), label, weight="bold", fontsize=9)
    records = {}
    for node in nodes:
        if not node.is_leaf:
            ax.plot([x[node]] * 2, [y[node.children[0]], y[node.children[-1]]], color="#a7b5bf", lw=1)
        if node is tree:
            continue
        row = by_clade[index.clade_id_for_node(node)]
        age = weighted.get(row["species_event_id"])
        genome = genomes.get(row["species_event_id"])
        status = genome["primary_assessment"] if genome else age["age_assessment"] if age else row["assessment"]
        color = {"supported": "#00735a", "localized": "#a04a00", "below_threshold": "#43576a",
                 "age_sensitive": "#ac541f", "tree_dominated": "#ac541f"}.get(status, "#81858c")
        bold = status == "supported"
        sensitive = str(row.get("block_sensitive", 0)) == "1"
        if not age and sensitive:
            color = "#ac541f"
            status = row["block_review"]
        block_score = row.get("block_score", "NA")
        ax.plot([x[node.up], x[node]], [y[node]] * 2, lw=3 if bold else 1, color=color)
        ax.plot(x[node], y[node], "o", ms=4, color=color)
        ax.plot([x[node], 1.05], [y[node]] * 2, lw=.5, color="#c9cdd0", ls=":")
        name = node.name.replace("_", " ") if node.is_leaf else f"{len(list(node.leaf_names()))} taxa"
        detail = "NA"
        if age:
            score = age["age_score"]
            if score != "NA":
                detail = f"{percent(age['young_score'])} - {percent(age['old_score'])}"
        else:
            score = row["self_tree_score"]
            if "triangle_families" in row:
                detail = f"{row['three_group_families']} / {row['triangle_families']}"
        same = int(row["ks_same_pairs"])
        placed = same + int(row["ks_other_pairs"])
        values = (row["branch_id"], name, f"{row['supporting_families']} / {row['eligible_families']}",
                  percent(score), status.replace("_", " "),
                  f"{same} / {placed}" if placed else "NA",
                  percent(age["density_only_score"] if age else row.get("complete_case_score", "NA")),
                  detail, percent(block_score))
        if genome:
            q = genome["q"]
            adjusted = "NA" if q == "NA" else "<1e-300" if float(q) < 1e-300 else f"{float(q):.2g}"
            values = (*values[:2], f"{genome['clean_families']} / {genome['eligible']}", adjusted, *values[4:6],
                      genome["components"], percent(age["age_score"]), age["age_assessment"].replace("_", " "))
        if depths:
            record = depths[row["species_event_id"]]
            estimate = record["repeated_depth"]
            evidence = record["depth_status"]
            if "weighted_status" in record:
                values += _weighted_cells(record)
            elif evidence == "discordant":
                high = record["max_repeated_depth"]
                values += (f"{record['min_repeated_depth']}-{high}x",
                           f"mixed ({record['pairs_at_max']}/{record['informative_pairs']} at {high}x)")
            else:
                values += (f"{estimate}x" if str(estimate) not in ("1", "NA") else "-",
                           evidence.replace("_", " ") if evidence != "not_supported" else "-")
        records[node] = values, color, bold
        for (col, _), value in zip(headers, values, strict=True):
            ax.text(col, y[node], value, va="center", fontsize=9, color=color, weight="bold" if bold else "normal")
    fig.subplots_adjust(left=.02, right=.96, bottom=.02, top=.98)
    fig.savefig(output / names[1], dpi=160, bbox_inches="tight")
    plt.close(fig)
    _tree_pdf(output / names[0], tree, order, x, records, weighted=weighted, depths=depths, genome_screen=bool(genomes))
    return names
