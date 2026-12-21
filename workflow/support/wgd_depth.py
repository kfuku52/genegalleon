"""Directional outgroup depth for existing rooted WGD screens.

Choose tracks by order alone, then measure support on the exact gene pairs.
No reference, tree, or window is treated as evidence for a new branch.
"""

from collections import Counter, defaultdict
from statistics import median

try:
    from wgd_cross_synteny import WINDOW_GENES, cross_synteny_inputs, iter_anchor_links
except ImportError:
    from .wgd_cross_synteny import WINDOW_GENES, cross_synteny_inputs, iter_anchor_links


MIN_OG = 4
MIN_SPAN = 8
MIN_SUPPORT = 2
PAIR = ("reference", "target")
WINDOW = (*PAIR, "reference_contig", "first_rank", "last_rank")
TRACK_FIELDS = (*WINDOW, "target_contig", "target_first_rank", "target_last_rank", "block",
                "ogs", "tested_ogs", "supported_ogs", "supporting_families")
WINDOW_FIELDS = (*WINDOW, "raw_depth", "depth_1og", "depth_2og", "depth_3og")
PAIR_FIELDS = (*PAIR, "species_event_id", "branch_id", "placement", "path_supported_branches",
               "windows", "covered", "raw_max", "max_1og", "max_2og", "max_3og",
               "windows_at_max", "contigs_at_max", "repeated_depth", "depth_histogram")
BRANCH_FIELDS = ("species_event_id", "branch_id", "assessment", "pairs", "informative_pairs",
                 "references", "targets", "daughters", "repeated_depth", "depth_status",
                 "min_repeated_depth", "max_repeated_depth", "pairs_at_max", "repeated_depth_histogram")


def ordered_chain(points):
    """Collapse each OG before finding the longest forward or reverse chain."""
    groups = defaultdict(list)
    for point in points:
        groups[point[2]].append(point)
    representatives = []
    for group in groups.values():
        if len(group) == 1:
            representatives.append(group[0])
            continue
        a = median(p[0] for p in group)
        b = median(p[1] for p in group)
        representatives.append(min(group, key=lambda p: (abs(p[0]-a) + abs(p[1]-b), p)))
    representatives.sort()
    best = []
    # Bounded by the number of distinct reference genes in one window.
    for sign in (1, -1):
        paths = []
        for point in representatives:
            previous = max((path for path in paths if sign * (point[1]-path[-1][1]) > 0),
                           key=len, default=[])
            path = [*previous, point]
            paths.append(path)
            if len(path) > len(best):
                best = path
    return best


def tag_families(bed, cells, family_ids):
    """Annotate the validated coordinate index once, including loci outside any OG."""
    families = {g.strip(): family for cell, family in zip(cells, family_ids, strict=True)
                if cell for g in cell.split(",")}
    return {g: (c, i, families.get(g)) for g, (c, i) in bed.items()}


def tracks(path, a, b):
    """Keep the longest track on each target contig, without looking at trees."""
    grouped = defaultdict(set)
    for x, y, block in iter_anchor_links(path, a, b):
        ca, i, og = a[x]
        cb, j, other = b[y]
        if og is not None and og == other:
            grouped[ca, i // WINDOW_GENES, cb, block].add((i, j, og, x, y))
    selected = defaultdict(dict)
    for (ca, window, cb, block), points in sorted(grouped.items()):
        if len(points) < MIN_OG:
            continue
        path = ordered_chain(points)
        first, last = path[0], path[-1]
        center = window * WINDOW_GENES + WINDOW_GENES // 2 - 1
        if (len(path) < MIN_OG or not first[0] < center < last[0]
                or last[0] - first[0] < MIN_SPAN or abs(first[1] - last[1]) < MIN_SPAN):
            continue
        tracks = selected[ca, window]
        if cb not in tracks or len(path) > len(tracks[cb][1]):
            tracks[cb] = block, path
    return [(ca, window, selected.get((ca, window), {}))
            for ca, size in sorted(Counter(c for c, _, _ in a.values()).items())
            for window in range(size // WINDOW_GENES)]


def observe_links(requests, gene_tree, membership, tested, support):
    """Test a family against exact daughter species sets, once per distinct common ancestor."""
    leaves = {leaf.name: leaf for leaf in gene_tree.leaves()}
    splits = {}
    for (x, y), (left, right) in requests.items():
        if x not in leaves or y not in leaves:
            continue
        tested.add((x, y))
        node = gene_tree.common_ancestor([leaves[x], leaves[y]])
        if len(node.children) != 2:
            continue
        if node not in splits:
            splits[node] = tuple({membership[g] for g in child.leaf_names()} for child in node.children)
        a, b = splits[node]
        if (a <= left and b <= right) or (a <= right and b <= left):
            support.add((x, y))


class DepthScan:
    """Request only preselected anchors from the shared rooted gene-tree scan."""

    def __init__(self, tree, pairs, members, family_key):
        self.tree = tree
        self.tips = {leaf.name: leaf for leaf in tree.leaves()}
        self.requests = defaultdict(dict)
        self.tested = set()
        self.support = set()
        self.comparisons = []
        if pairs:
            beds, _ = cross_synteny_inputs(pairs)
            family_ids = [r[family_key] for r in members]
            tagged = {sp: tag_families(bed, (r[sp] for r in members), family_ids) for sp, bed in beds.items()}
            self.add_pairs(pairs, (tracks(p["anchors"], tagged[p["species_a"]], tagged[p["species_b"]])
                                   for p in pairs))

    def add_pairs(self, pairs, comparisons):
        for row, windows in zip(pairs, comparisons, strict=True):
            ref, target = row["species_a"], row["species_b"]
            split = self.tree.common_ancestor([self.tips[ref], self.tips[target]])
            left, right = (frozenset(child.leaf_names()) for child in split.children)
            if ref in right:
                left, right = right, left
            self.comparisons.append((ref, target, split, windows))
            for _, _, tracks in windows:
                for _, path in tracks.values():
                    for _, _, og, x, y in path:
                        self.requests[og][x, y] = left, right

    def observe(self, family, gene_tree, membership):
        requests = self.requests.pop(family, None)
        if not requests:
            return
        observe_links(requests, gene_tree, membership, self.tested, self.support)

    def _measure(self, ref, target, windows, window_rows, track_rows):
        by_contig = Counter()
        counts = Counter()
        peaks = [0] * 4
        for ca, w, tracks in windows:
            start = w * WINDOW_GENES
            base = dict(reference=ref, target=target, reference_contig=ca,
                        first_rank=start + 1, last_rank=start + WINDOW_GENES)
            depths = [0] * 4
            for cb, (block, path) in sorted(tracks.items()):
                hits = [og for _, _, og, x, y in path if (x, y) in self.support]
                tested = sum((x, y) in self.tested for _, _, _, x, y in path)
                for cutoff in range(4):
                    depths[cutoff] += int(len(hits) >= cutoff)
                track_rows.append(dict(**base, target_contig=cb, target_first_rank=path[0][1] + 1,
                                       target_last_rank=path[-1][1] + 1, block=block, ogs=len(path),
                                       tested_ogs=tested, supported_ogs=len(hits),
                                       supporting_families=",".join(hits)))
            window_rows.append(dict(**base, raw_depth=depths[0], depth_1og=depths[1],
                                    depth_2og=depths[2], depth_3og=depths[3]))
            peaks = [max(a, b) for a, b in zip(peaks, depths, strict=True)]
            depth = depths[MIN_SUPPORT]
            counts[depth] += 1
            by_contig[ca] = max(by_contig[ca], depth)
        peak = peaks[MIN_SUPPORT]
        # The second largest per-contig peak is the highest depth seen on at least two contigs.
        repeated = sorted(by_contig.values(), reverse=True)[1:2]
        return dict(reference=ref, target=target, windows=len(windows), covered=len(windows) - counts[0],
                    raw_max=peaks[0], max_1og=peaks[1], max_2og=peak, max_3og=peaks[3],
                    windows_at_max=counts[peak] if peak else 0,
                    contigs_at_max=sum(v == peak for v in by_contig.values()) if peak else 0,
                    repeated_depth=(repeated[0] if repeated and repeated[0] else "NA"),
                    depth_histogram=",".join(f"{k}:{counts[k]}" for k in sorted(counts)))

    def results(self, primary):
        from nwkit.clade_index import CladeIndex
        from nwkit.util import assign_branch_ids

        index = CladeIndex(self.tree)
        ids = assign_branch_ids(self.tree)
        status = {r["species_event_id"]: r.get("age_assessment", r.get("assessment")) for r in primary}
        calls = {n: status[index.clade_id_for_node(n)] for n in self.tree.descendants()}
        pair_rows, window_rows, track_rows, branches = [], [], [], []
        placed = defaultdict(list)
        for ref, target, split, windows in self.comparisons:
            result = self._measure(ref, target, windows, window_rows, track_rows)
            node = self.tips[target]
            path = []
            while node is not split:
                if calls[node] == "supported":
                    path.append(node)
                node = node.up
            result.update(species_event_id="NA", branch_id="NA",
                          placement="multiple_supported" if path else "none_supported",
                          path_supported_branches=",".join(str(ids[n]) for n in reversed(path)))
            if len(path) == 1:
                node = path[0]
                result.update(species_event_id=index.clade_id_for_node(node), branch_id=ids[node],
                              placement="single_supported")
                placed[node].append(result)
            pair_rows.append(result)
        for node, assessment in sorted(calls.items(), key=lambda item: ids[item[0]]):
            rows = placed[node]
            informative = [r for r in rows if r["repeated_depth"] != "NA"]
            depths = Counter(r["repeated_depth"] for r in informative)
            high = max(depths, default="NA")
            targets = {r["target"] for r in informative}
            refs = {r["reference"] for r in informative}
            daughters = sum(bool(targets.intersection(child.leaf_names())) for child in node.children)
            depth = "NA"
            if assessment != "supported":
                label = "not_supported"
            elif not rows:
                label = "no_unique_path"
            elif not depths:
                label = "insufficient"
            elif len(depths) > 1:
                label = "discordant"
            else:
                depth = next(iter(depths))
                if depth == 1:
                    label = "unresolved"
                elif not node.is_leaf:
                    label = "both_daughters" if daughters == 2 else "one_daughter"
                else:
                    label = "multiple_references" if len(refs) > 1 else "one_reference"
            branches.append(dict(species_event_id=index.clade_id_for_node(node), branch_id=ids[node],
                                 assessment=assessment, pairs=len(rows), informative_pairs=len(informative),
                                 references=len(refs), targets=len(targets), daughters=daughters,
                                 repeated_depth=depth, depth_status=label,
                                 min_repeated_depth=min(depths, default="NA"), max_repeated_depth=high,
                                 pairs_at_max=depths[high],
                                 repeated_depth_histogram=",".join(f"{k}:{depths[k]}" for k in sorted(depths))))
        return (("depth_tracks", track_rows, TRACK_FIELDS), ("depth_windows", window_rows, WINDOW_FIELDS),
                ("depth_pairs", pair_rows, PAIR_FIELDS), ("depth_branches", branches, BRANCH_FIELDS))
