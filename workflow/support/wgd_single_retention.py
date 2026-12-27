"""Describe unrooted 2x1 retention patterns and mask exact shared quartets."""

import argparse
import sys
import zlib
from collections import Counter, defaultdict
from functools import cached_property
from itertools import chain, product
from lzma import LZMAError
from pathlib import Path
from typing import NamedTuple
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_shared_quartets as shared
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_shared_quartets as shared
    finally:
        sys.path.pop(0)

labels, write = shared.labels, shared.write
AGES = ("focal", "older")
MISSING = ("missing_tree", "missing_copy", "unresolved_parent", "missing_sister", "no_outgroup")
CONFLICTS = ("same_species", "unresolved", "other", "unplaced_cross", "ambiguous", "unavailable", "untested")
COUNTS = (
    "pairs",
    "informative",
    *AGES,
    "p_with_s",
    "q_with_s",
    "cross",
    *CONFLICTS,
    *MISSING,
)
FAMILIES = (
    "families",
    "focal_only_ogs",
    "older_only_ogs",
    "mixed_ogs",
    "neither_ogs",
    *(f"unanimous_{age}_ogs" for age in AGES),
    *(f"{k}_ogs" for k in CONFLICTS),
    *(f"{age}_only_with_{k}_ogs" for age in AGES for k in CONFLICTS),
)
UNITS = ("chromosome", "species", "species_a", "species_b")
PROJECTIONS = ("exact_2x2", "projection_missing_tree", "projection_missing_copy", "projected", "projected_ogs")
UNANIMOUS_DETAILS = (
    *(f"unanimous_{age}_{side}_ogs" for age in AGES for side in ("left", "right", "both")),
    *(f"unanimous_{age}_switch_ogs" for age in AGES),
)
COVERAGE = (
    "species_a",
    "species_b",
    "n_species",
    "species_pairs",
    "oriented_pairs",
    "focal_species",
    "focal_species_pairs",
    "older_species",
    "older_species_pairs",
)
SAMPLED = ("sister_species", "outside_species", "sister_leaves", "outside_leaves")


class Call(NamedTuple):
    topology: str
    state: str
    partner_gene: str = ""
    q_gene: str = ""
    placement: str = ""


class TrioProjection(shared.Projection):
    """One external sample for all natural pairs and masks of a branch/OG."""

    def __init__(self, tree, branch, links):
        super().__init__(tree, branch, links)
        self.branch = branch
        self.sampled = (
            labels(self.sister),
            labels(self.outside),
            sum(len(tree.tips[s]) for s in self.sister),
            sum(len(tree.tips[s]) for s in self.outside),
        )
        self.missing = ""
        if not self.parent_resolved:
            self.missing = "unresolved_parent"
        elif not self.sister:
            self.missing = "missing_sister"
        elif not self.outside:
            self.missing = "no_outgroup"

    @cached_property
    def separate(self):
        """Compute S vs O only if a cross needs the older-placement test."""
        # Projection.reference is the first S path. At a separating
        # edge, every S agrees with it and every O disagrees with it.
        edges = -1
        for sp in self.outside:
            for gene in self.tree.tips[sp]:
                edges &= self.tree.paths[gene] ^ self.reference
        for sp in self.sister:
            for gene in self.tree.tips[sp]:
                edges &= ~(self.tree.paths[gene] ^ self.reference)
        return edges

    def trio(self, x, y, z):
        if self.tree is None:
            return Call("untested", "missing_tree")
        paths = self.tree.paths
        ref = self.reference
        try:
            a, b, c = paths[x] ^ ref, paths[y] ^ ref, paths[z] ^ ref
        except KeyError:
            return Call("untested", "missing_copy")
        if not self.sister and not self.outside:
            return Call("untested", self.missing)

        # At fixed edges all external leaves agree. A one bit means
        # opposite the external reference. Orient x as the partner of z.
        fixed = self.fixed
        if fixed & b & c & ~a:
            x, y, a, b = y, x, b, a
        elif not (fixed & a & c & ~b):
            if fixed & a & b & ~c:
                topology = "same_species"
            elif ~fixed & ((a ^ b) | (b ^ c)):
                topology = "other"
            else:
                topology = "unresolved"
            return Call(topology, self.missing or topology)

        if self.missing:
            return Call("cross", self.missing, x, y)
        if fixed & a & b & c:
            return Call("cross", "focal", x, y, "trio")
        if self.separate & b & ~(a | c):
            return Call("cross", "older", x, y, "p_with_s")
        if self.separate & a & c & ~b:
            return Call("cross", "older", x, y, "q_with_s")
        return Call("cross", "ambiguous", x, y)


def coverage(seen, *, across_families=False):
    def breadth(pairs):
        # Roles are fixed by membership within an OG, but can reverse across OGs.
        return len({frozenset(pair) for pair in pairs}) if across_families else len(pairs)

    pairs = seen["all"]
    a, b = {x for x, _ in pairs}, {y for _, y in pairs}
    yield from (labels(a), labels(b), len(a | b), breadth(pairs), len(pairs))
    for age in AGES:
        yield labels({sp for pair in seen[age] for sp in pair})
        yield breadth(seen[age])


class Summary:
    def __init__(self):
        self.total = Counter()
        self.seen = defaultdict(set)
        self.lost = defaultdict(Counter)

    def add(self, counts, seen, links):
        for name, pairs in seen.items():
            self.seen[name].update(pairs)
        total = self.total
        total.update(counts)
        total["families"] += 1
        ages = [age for age in AGES if counts[age]]
        category = "mixed" if ages else "neither"
        unanimous = ""
        if len(ages) == 1:
            (age,) = ages
            category = f"{age}_only"
            if counts[age] == counts["pairs"]:
                unanimous = age
                total[f"unanimous_{age}_ogs"] += 1
            # A deletion must hit every supporting pair. Within an OG the
            # roles are disjoint and each paired species has one fixed link.
            for index, role in enumerate(("species_a", "species_b")):
                species = {pair[index] for pair in seen[age]}
                if len(species) != 1:
                    continue
                (sp,) = species
                self.lost[age, role][sp] += 1
                self.lost[age, "species"][sp] += 1
                if role == "species_a":
                    for chrom in set(links[sp].chroms):
                        self.lost[age, "chromosome"][sp, chrom] += 1
        total[f"{category}_ogs"] += 1
        for key in CONFLICTS:
            if counts[key]:
                total[f"{key}_ogs"] += 1
                if len(ages) == 1:
                    total[f"{category}_with_{key}_ogs"] += 1
        return category, unanimous

    def minima(self):
        for age in AGES:
            for unit in UNITS:
                yield self.total[f"{age}_only_ogs"] - max(self.lost[age, unit].values(), default=0)


def natural(key, view, oriented, links, singles, summary, pairs, families):
    counts, seen = Counter(), defaultdict(set)
    partners = defaultdict(set)
    for pair in oriented:
        sa, sb = pair
        link, z = links[sa], singles[sb]
        genes = *link.genes, z
        call = view.trio(*genes)
        state = call.state
        counts["pairs"] += 1
        counts[call.topology] += 1
        if state != call.topology:
            counts[state] += 1
        seen["all"].add(pair)
        if state in AGES:
            counts["informative"] += 1
            partners[sa].add(call.partner_gene)
            if state == "older":
                counts[call.placement] += 1
            seen[state].add(pair)
        elif call.topology == "cross":
            counts["unplaced_cross"] += 1
        if state in MISSING:
            counts["unavailable"] += 1
        missing = labels(g for g in genes if g not in view.tree.paths) if state == "missing_copy" else ""
        write(pairs, *key, sa, sb, 2, 1, *genes, *link.chroms, *view.sampled, missing, int(state in AGES), *call)
    category, unanimous = summary.add(counts, seen, links)
    side = switch = ""
    if unanimous:
        # Each supplier has one fixed link (x, y) and one row per opposite singleton.
        suppliers = partners.keys()
        if suppliers <= view.branch.left:
            side = "left"
        elif suppliers <= view.branch.right:
            side = "right"
        else:
            side = "both"
        switch = int(any(len(genes) == 2 for genes in partners.values()))
        summary.total[f"unanimous_{unanimous}_{side}_ogs"] += 1
        summary.total[f"unanimous_{unanimous}_switch_ogs"] += switch
    write(
        families, *key, category, unanimous, *view.sampled, *coverage(seen), *(counts[k] for k in COUNTS), side, switch
    )


def project(key, view, left, right, links, total, stream):
    n = len(left) * len(right)
    total["exact_2x2"] += n
    if view.tree is None:
        total["projection_missing_tree"] += n
        return

    def present(group):
        # Membership validation makes the two links' four IDs distinct.
        return [sp for sp in group if all(g in view.tree.paths for g in links[sp].genes)]

    kept = 0
    for sa, sb in product(present(left), present(right)):
        a, b = links[sa], links[sb]
        ref = view.score(a, b)
        a1, a2 = a.genes
        b1, b2 = b.genes
        write(
            stream,
            *key,
            sa,
            sb,
            a1,
            a2,
            b1,
            b2,
            *a.chroms,
            *b.chroms,
            *view.sampled,
            *ref,
            *view.trio(b1, b2, a2),
            *view.trio(b1, b2, a1),
            *view.trio(a1, a2, b2),
            *view.trio(a1, a2, b1),
        )
        kept += 1
    total["projection_missing_copy"] += n - kept
    total["projected"] += kept
    total["projected_ogs"] += int(kept > 0)


def headers(branches, families, pairs, projected):
    key = "branch_id", "og_id"
    identity = *key, "species_a", "species_b"
    write(
        pairs,
        *identity,
        "a_copies",
        "b_copies",
        "a1_gene",
        "a2_gene",
        "b1_gene",
        "a1_chrom",
        "a2_chrom",
        *SAMPLED,
        "missing_genes",
        "informative",
        *Call._fields,
    )
    tips = ("a1", "a2", "b1", "b2")
    write(
        projected,
        *identity,
        *(f"{t}_gene" for t in tips),
        *(f"{t}_chrom" for t in tips),
        *SAMPLED,
        "quartet_topology",
        "quartet_state",
        *shared.Observation._fields[2:],
        *(f"hide_{t}_{field}" for t in tips for field in Call._fields),
    )
    write(
        families, *key, "category", "unanimous", *SAMPLED, *COVERAGE, *COUNTS, "unanimous_anchor_side", "partner_switch"
    )
    write(
        branches,
        "branch_id",
        "status",
        "descendant_taxa",
        "parent_id",
        "daughter_a_taxa",
        "daughter_b_taxa",
        "sister_taxa",
        "outside_taxa",
        "missing_beds",
        "missing_anchors",
        "invalid_arms",
        "ambiguous_pairs",
        "non_exact_links",
        "possible_pairs",
        *COVERAGE,
        *COUNTS,
        *FAMILIES,
        *(f"min_{age}_only_ogs_after_{unit}" for age in AGES for unit in UNITS),
        *PROJECTIONS,
        "empty_anchors",
        *UNANIMOUS_DETAILS,
    )


def candidates(data):
    """Invert full membership once. None marks two or more genes, even if unseen."""
    singles = {og: {} for og, links in data.links.items() if any(a.copies == 2 for a in links.values())}
    for gene, (og, sp) in data.genes.items():
        row = singles.get(og)
        if row is not None:
            row[sp] = None if sp in row else gene
    for og in sorted(singles):
        links = data.links.pop(og)
        doubles = {sp for sp, link in links.items() if link.copies == 2}
        yield og, links, doubles, {s: g for s, g in singles.pop(og).items() if g is not None}


def run(panel, anchors, gene_trees, out):
    with (
        shared.new_output(out) as stage,
        ZipFile(gene_trees) as archive,
        (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
        (stage / "families.tsv").open("x", encoding="utf-8") as families,
        (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs,
        (stage / "projected.tsv").open("x", encoding="utf-8") as projected,
    ):
        data = shared.read_panel(panel, anchors)
        trees = shared.tree_index(archive, data.ogs)
        headers(branches, families, pairs, projected)
        summaries = {b.branch_id: Summary() for b in data.branches}
        binary = [b for b in data.branches if b.left]
        excluded = Counter(sp for links in data.links.values() for sp, a in links.items() if a.copies != 2)
        for og, links, doubles, singles in candidates(data):
            tree = None
            for b in binary:
                left = sorted(b.left.intersection(doubles))
                right = sorted(b.right.intersection(doubles))
                if not left and not right:
                    continue
                one_right = sorted(b.right.intersection(singles)) if left else []
                one_left = sorted(b.left.intersection(singles)) if right else []
                if not (one_right or one_left or (left and right)):
                    continue
                if tree is None and og in trees:
                    tree = shared.FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
                view = TrioProjection(tree, b, links)
                key = b.branch_id, og
                summary = summaries[b.branch_id]
                if one_right or one_left:
                    oriented = chain(product(left, one_right), product(right, one_left))
                    natural(key, view, oriented, links, singles, summary, pairs, families)
                if left and right:
                    project(key, view, left, right, links, summary.total, projected)

        for b in data.branches:
            summary = summaries[b.branch_id]
            write(
                branches,
                b.branch_id,
                b.status,
                labels(b.taxa),
                b.parent_id,
                labels(b.left),
                labels(b.right),
                labels(b.sister),
                labels(b.outside),
                labels(data.missing_beds),
                labels(data.missing_anchors),
                *(sum(counter[s] for s in b.taxa) for counter in (data.invalid_arms, data.ambiguous_pairs, excluded)),
                len(b.left) * len(b.right),
                *coverage(summary.seen, across_families=True),
                *(summary.total[k] for k in (*COUNTS, *FAMILIES)),
                *summary.minima(),
                *(summary.total[k] for k in PROJECTIONS),
                labels(data.empty_anchors),
                *(summary.total[k] for k in UNANIMOUS_DETAILS),
            )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, type=Path, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", required=True, type=Path, help="directory of SPECIES.anchors self blocks")
    parser.add_argument("--gene-trees", required=True, type=Path, help="ZIP of OGID_root.nwk trees")
    parser.add_argument("--out", required=True, type=Path, help="new directory for four descriptive TSVs")
    args = parser.parse_args(argv)
    try:
        run(**vars(args))
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
