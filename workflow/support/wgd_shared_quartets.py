"""Describe unrooted branch-timing patterns for replicated self-synteny."""

import argparse
import sys
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import product
from lzma import LZMAError
from pathlib import Path
from zipfile import BadZipFile, ZipFile

if __package__:
    from .wgd_quartet_inputs import new_output, read_panel, tree_index
    from .wgd_quartet_splits import FamilyTree, Observation, Projection
else:
    # Also support direct isolated execution, where the script's directory
    # is absent from the initial module search path.
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        from wgd_quartet_inputs import new_output, read_panel, tree_index
        from wgd_quartet_splits import FamilyTree, Observation, Projection
    finally:
        sys.path.pop(0)


TIMINGS = ("focal", "inherited")
QUARTETS = (
    "quartets",
    "tested",
    "cross",
    *TIMINGS,
    "inherited_anchored",
    "same_species",
    "unresolved",
    "unplaced_cross",
    "missing_sister",
    "no_outgroup",
    "ambiguous",
    "unresolved_parent",
    "untested",
    "missing_tree",
    "missing_copy",
)
CONFLICTS = ("same_species", "unresolved", "unplaced_cross", "ambiguous", "untested")
FAMILIES = (
    "families",
    "focal_only_ogs",
    "inherited_only_ogs",
    "mixed_ogs",
    "neither_ogs",
    "unanimous_focal_ogs",
    "unanimous_inherited_ogs",
    "inherited_anchored_ogs",
    *(f"{key}_ogs" for key in CONFLICTS),
    *(f"{age}_only_with_{key}_ogs" for age in TIMINGS for key in CONFLICTS),
)
COVERAGE = (
    "species_a",
    "species_b",
    "n_species",
    "species_pairs",
    "focal_species",
    "focal_species_pairs",
    "inherited_species",
    "inherited_species_pairs",
)
OMISSIONS = tuple(f"min_{age}_only_ogs_after_{unit}" for age in TIMINGS for unit in ("chromosome", "species"))


def write(stream, *fields):
    stream.write("\t".join(map(str, fields)) + "\n")


def labels(values):
    return ",".join(sorted(values))


def count(counts, obs):
    counts["quartets"] += 1
    counts[obs.state] += 1
    if obs.topology == "untested":
        counts["untested"] += 1
    else:
        counts["tested"] += 1
    if obs.topology == "cross":
        counts["cross"] += 1
        if obs.state not in TIMINGS:
            counts["unplaced_cross"] += 1
        if obs.witness_anchored:
            counts["inherited_anchored"] += 1


def vote(total, counts):
    """Increment a single family category, keeping discordance visible."""
    if not counts:
        return "", ""
    total.update(counts)
    total["families"] += 1
    ages = [age for age in TIMINGS if counts[age]]
    category = "mixed" if ages else "neither"
    unanimous = ""
    if len(ages) == 1:
        (age,) = ages
        category = f"{age}_only"
        if counts[age] == counts["quartets"]:
            unanimous = age
            total[f"unanimous_{age}_ogs"] += 1
        for key in CONFLICTS:
            if counts[key]:
                total[f"{category}_with_{key}_ogs"] += 1
    total[f"{category}_ogs"] += 1
    for key in (*CONFLICTS, "inherited_anchored"):
        if counts[key]:
            total[f"{key}_ogs"] += 1
    return category, unanimous


def coverage(pairs):
    left = {a for a, b in pairs["all"]}
    right = {b for a, b in pairs["all"]}
    yield from (labels(left), labels(right), len(left) + len(right), len(pairs["all"]))
    for age in TIMINGS:
        yield labels({sp for pair in pairs[age] for sp in pair})
        yield len(pairs[age])


@dataclass
class Summary:
    total: Counter = field(default_factory=Counter)
    exact: Counter = field(default_factory=Counter)
    pairs: dict = field(default_factory=lambda: defaultdict(set))
    lost_chrom: dict = field(default_factory=lambda: defaultdict(Counter))
    lost_species: dict = field(default_factory=lambda: defaultdict(Counter))

    def add(self, counts, exact, pairs, common):
        for key, seen in pairs.items():
            self.pairs[key].update(seen)
        category, unanimous = vote(self.total, counts)
        # Only the original single-timing families can survive a deletion.
        # A family disappears iff EVERY supporting quartet touches that key.
        if len(common) == 1:
            (age,) = common
            self.lost_chrom[age].update(common[age])
            # Each species has one fixed physical pair in this OG.
            self.lost_species[age].update({sp for sp, chrom in common[age]})
        return category, unanimous, *vote(self.exact, exact)

    def minima(self):
        for age in TIMINGS:
            n = self.total[f"{age}_only_ogs"]
            for losses in (self.lost_chrom, self.lost_species):
                yield n - max(losses[age].values(), default=0)


def headers(branches, families, pairs):
    identity = "branch_id", "og_id"
    sampled = "sister_species", "outside_species"
    write(
        pairs,
        *identity,
        "species_a",
        "species_b",
        "a_copies",
        "b_copies",
        "exact_2x2",
        "a1_gene",
        "a2_gene",
        "b1_gene",
        "b2_gene",
        "a1_chrom",
        "a2_chrom",
        "b1_chrom",
        "b2_chrom",
        *sampled,
        "missing_genes",
        *Observation._fields,
    )
    write(
        families,
        *identity,
        "category",
        "unanimous",
        "exact_category",
        "exact_unanimous",
        *sampled,
        *COVERAGE,
        *QUARTETS,
        *(f"exact_{k}" for k in QUARTETS),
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
        "possible_pairs",
        *COVERAGE,
        *QUARTETS,
        *FAMILIES,
        *OMISSIONS,
        *(f"exact_{k}" for k in (*QUARTETS, *FAMILIES)),
        "empty_anchors",
    )


def score_family(branch, og, left, right, links, tree, summary, families, pairs):
    projection = Projection(tree, branch, links)
    sampled = labels(projection.sister), labels(projection.outside)
    counts, exact = Counter(), Counter()
    seen = defaultdict(set)
    common = {}
    for sa, sb in product(left, right):
        a, b = links[sa], links[sb]
        obs = projection.score(a, b)
        is_exact = a.copies == b.copies == 2
        count(counts, obs)
        if is_exact:
            count(exact, obs)
        seen["all"].add((sa, sb))
        if obs.state in TIMINGS:
            seen[obs.state].add((sa, sb))
            keys = {(sa, c) for c in a.chroms} | {(sb, c) for c in b.chroms}
            if obs.state in common:
                common[obs.state].intersection_update(keys)
            else:
                common[obs.state] = keys
        missing = ""
        if obs.state == "missing_copy":
            missing = labels(g for g in (*a.genes, *b.genes) if g not in tree.paths)
        write(
            pairs,
            branch.branch_id,
            og,
            sa,
            sb,
            a.copies,
            b.copies,
            int(is_exact),
            *a.genes,
            *b.genes,
            *a.chroms,
            *b.chroms,
            *sampled,
            missing,
            *obs,
        )
    categories = summary.add(counts, exact, seen, common)
    write(
        families,
        branch.branch_id,
        og,
        *categories,
        *sampled,
        *coverage(seen),
        *(counts[k] for k in QUARTETS),
        *(exact[k] for k in QUARTETS),
    )


def write_branch(stream, branch, data, summary):
    group = branch.taxa
    write(
        stream,
        branch.branch_id,
        branch.status,
        labels(group),
        branch.parent_id,
        labels(branch.left),
        labels(branch.right),
        labels(branch.sister),
        labels(branch.outside),
        labels(data.missing_beds),
        labels(data.missing_anchors),
        sum(data.invalid_arms[s] for s in group),
        sum(data.ambiguous_pairs[s] for s in group),
        len(branch.left) * len(branch.right),
        *coverage(summary.pairs),
        *(summary.total[k] for k in (*QUARTETS, *FAMILIES)),
        *summary.minima(),
        *(summary.exact[k] for k in (*QUARTETS, *FAMILIES)),
        labels(data.empty_anchors),
    )


def run(panel, anchors, gene_trees, out):
    with new_output(out) as stage:
        data = read_panel(panel, anchors)
        summaries = {b.branch_id: Summary() for b in data.branches}
        binary = [b for b in data.branches if b.left]
        with (
            ZipFile(gene_trees) as archive,
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
            (stage / "families.tsv").open("x", encoding="utf-8") as families,
            (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs,
        ):
            trees = tree_index(archive, data.ogs)
            headers(branches, families, pairs)
            # OG-major traversal keeps only one tree and one branch/OG's
            # observations live. No Cartesian product across all families.
            for og in sorted(data.links):
                links = data.links.pop(og)
                if len(links) < 2:
                    continue
                tree = None
                for branch in binary:
                    left = branch.left.intersection(links)
                    if not left:
                        continue
                    right = branch.right.intersection(links)
                    if not right:
                        continue
                    if tree is None and og in trees:
                        text = archive.read(trees[og]).decode("utf-8-sig")
                        tree = FamilyTree(text, og, data.genes)
                    score_family(
                        branch,
                        og,
                        sorted(left),
                        sorted(right),
                        links,
                        tree,
                        summaries[branch.branch_id],
                        families,
                        pairs,
                    )
            for branch in data.branches:
                write_branch(branches, branch, data, summaries[branch.branch_id])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, type=Path, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", required=True, type=Path, help="directory of raw SPECIES.anchors self blocks")
    parser.add_argument("--gene-trees", required=True, type=Path, help="ZIP containing OGID_root.nwk trees")
    parser.add_argument("--out", required=True, type=Path, help="new directory for three descriptive TSVs")
    args = parser.parse_args(argv)
    try:
        run(args.panel, args.anchors, args.gene_trees, args.out)
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
