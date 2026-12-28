"""Audit terminal splits, sister witnesses and ancestral placements of physical pairs."""

import argparse
import sys
import zlib
from collections import Counter, defaultdict
from lzma import LZMAError
from pathlib import Path
from typing import NamedTuple
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_family_edges as edges
    from . import wgd_quartet_inputs as inputs
    from . import wgd_terminal_splits as splits
    from .wgd_shared_quartets import FamilyTree, labels, write
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_family_edges as edges
        import wgd_quartet_inputs as inputs
        import wgd_terminal_splits as splits
        from wgd_shared_quartets import FamilyTree, labels, write
    finally:
        sys.path.pop(0)


def read_candidates(panel, anchors):
    # Choose the reader before opening membership. The internal report
    # requires a nonempty inventory, whereas here every tip gets a row.
    if any(path.stat().st_size for path in anchors.glob("*.anchors")):
        return edges.read_candidates(panel, anchors)

    species, copies, genes = inputs.membership(panel / "MCL_Orthogroups.tsv")
    branches = inputs.read_branches(panel / "hierarchy_branches.tsv", species)
    data = inputs.Panel(branches, set(copies), genes)
    beds = inputs.species_files(panel / "bed", ".bed", species)
    raw = inputs.species_files(anchors, ".anchors", species)
    if any(anchors.glob("*.anchors.gz")):
        raise ValueError("expected uncompressed self anchors")
    for sp in sorted(species):
        inputs.collect_links(data, sp, copies, beds.get(sp), raw.get(sp))
    return data, {}


class Evidence(NamedTuple):
    eligible: bool
    terminal: bool
    witness_testable: bool
    anchor_testable: bool
    witnessed: bool
    anchored: bool
    witness_no_outgroup: bool
    ancestor_testable: bool
    ambiguous: bool
    assigned: bool
    all_focal: bool
    both_anchors: bool
    unresolved: bool


def evidence(result, tested, hits, event):
    eligible = not result.reason
    witnessed = bool(result.sequence.species)
    assigned = bool(event.ancestor_id)
    return Evidence(
        eligible=eligible,
        terminal=result.terminal,
        witness_testable=result.witness_testable,
        anchor_testable=result.anchor_testable,
        witnessed=witnessed,
        anchored=bool(result.anchored.species),
        witness_no_outgroup=witnessed and result.reason == "no_outgroup",
        ancestor_testable=bool(tested),
        ambiguous=hits > 1,
        assigned=assigned,
        all_focal=event.all_focal,
        both_anchors=event.both_anchors,
        unresolved=eligible and not (result.terminal or witnessed or assigned),
    )


REASONS = ("missing_tree", "missing_copy", "unresolved_parent", "missing_sister", "no_outgroup")
ELIGIBLE_COUNTS = (
    "witness_testable",
    "anchor_testable",
    "ancestor_testable",
    "witnessed",
    "anchored",
    "assigned",
    "assigned_witnessed",
    "assigned_anchored",
    "all_focal",
)
TIP_COUNTS = (
    *REASONS,
    *Evidence._fields,
    "assigned_witnessed",
    "assigned_anchored",
    *(f"eligible_{k}" for k in ELIGIBLE_COUNTS),
)
ROUTE_COUNTS = (
    "eligible",
    "all_focal",
    "both_anchors",
    "all_focal_both_anchors",
    "witness_testable",
    "anchor_testable",
    "witnessed",
    "anchored",
    "all_focal_anchored",
)


def measures(flags, reason):
    counts = flags._asdict()
    if reason:
        counts[reason] = 1
    counts.update(
        assigned_witnessed=flags.assigned and flags.witnessed,
        assigned_anchored=flags.assigned and flags.anchored,
        all_focal_both_anchors=flags.all_focal and flags.both_anchors,
        all_focal_anchored=flags.all_focal and flags.anchored,
    )
    if flags.eligible:
        counts.update({f"eligible_{k}": counts[k] for k in ELIGIBLE_COUNTS})
    return counts


def add(total, counts, metrics, unique, exact):
    # For a fixed tip and OG a unique supplier contributes precisely one
    # row, so its counters count distinct OGs without retaining OG sets.
    positive = [k for k in metrics if counts.get(k)]
    total["pairs"] += 1
    total.update(f"{k}_pairs" for k in positive)
    for prefix, include in (("unique", unique), ("exact", exact)):
        if include:
            total[f"{prefix}_ogs"] += 1
            total.update(f"{prefix}_{k}_ogs" for k in positive)


def columns(metrics):
    yield "pairs"
    yield from (f"{k}_pairs" for k in metrics)
    for prefix in ("unique", "exact"):
        yield f"{prefix}_ogs"
        yield from (f"{prefix}_{k}_ogs" for k in metrics)


def headers(pairs, tips, routes):
    key = "branch_id", "species"
    write(
        pairs,
        *key,
        "og_id",
        "x",
        "y",
        "chrom_x",
        "chrom_y",
        "copies",
        "candidate_pairs",
        "unique",
        "exact",
        *edges.Coverage._fields,
        *edges.Sample._fields,
        "missing_genes",
        "reason",
        *Evidence._fields,
        *(f"witness_{k}" for k in splits.Witness._fields),
        *(f"anchored_{k}" for k in splits.Witness._fields),
        "tested_ancestors",
        "ancestor_hits",
        "ancestor_id",
        "event_id",
    )
    write(
        tips,
        *key,
        "parent_id",
        "parent_resolved",
        "sister_taxa",
        "outside_taxa",
        "binary_ancestors",
        "missing_bed",
        "missing_anchor",
        "empty_anchor",
        "invalid_arms",
        "candidate_ogs",
        "multiple_ogs",
        *columns(TIP_COUNTS),
    )
    write(routes, *key, "ancestor_id", *columns(ROUTE_COUNTS))


def report_family(stream, og, size, tree, genes, seeds, tips, ancestors, totals, routes):
    links = defaultdict(list)
    for pair in sorted(seeds):
        links[pair.species].append(pair)
    tested, hits, assigned = splits.placements(og, size, tree, genes, links, ancestors)
    paths = tree.paths if tree else {}
    for sp in sorted(links, key=lambda s: tips[s].branch_id):
        branch = tips[sp]
        sample = splits.TipSample(branch, tree, size, links)
        count = len(links[sp])
        unique = count == 1
        total = totals[sp]
        total["candidate_ogs"] += 1
        total["multiple_ogs"] += not unique
        for pair in links[sp]:
            exact = unique and pair.copies == 2
            result = sample.query(pair)
            event = assigned.get(pair, splits.Assignment())
            flags = evidence(result, tested[pair], hits[pair], event)
            write(
                stream,
                branch.branch_id,
                sp,
                og,
                pair.x,
                pair.y,
                pair.chrom_x,
                pair.chrom_y,
                pair.copies,
                count,
                int(unique),
                int(exact),
                *sample.coverage,
                *sample.sample,
                labels(g for g in (pair.x, pair.y) if g not in paths),
                result.reason,
                *map(int, flags),
                *result.sequence,
                *result.anchored,
                tested[pair],
                hits[pair],
                event.ancestor_id,
                event.event_id,
            )
            counts = measures(flags, result.reason)
            add(total, counts, TIP_COUNTS, unique, exact)
            if flags.assigned:
                route = routes[branch.branch_id, sp, event.ancestor_id]
                add(route, counts, ROUTE_COUNTS, unique, exact)


def run(panel, anchors, gene_trees, out):
    with inputs.new_output(out) as stage:
        data, sizes = read_candidates(panel, anchors)
        tips, ancestors = {}, defaultdict(list)
        for branch in data.branches:
            if len(branch.taxa) == 1:
                (sp,) = branch.taxa
                tips[sp] = branch
            elif branch.left:
                for sp in branch.taxa:
                    ancestors[sp].append(branch)
        totals, routes = defaultdict(Counter), defaultdict(Counter)
        with (
            ZipFile(gene_trees) as archive,
            (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs,
            (stage / "tips.tsv").open("x", encoding="utf-8") as summary,
            (stage / "routes.tsv").open("x", encoding="utf-8") as destinations,
        ):
            trees = inputs.tree_index(archive, data.ogs)
            headers(pairs, summary, destinations)
            for og in sorted(data.links):
                tree = None
                if og in trees:
                    tree = FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
                report_family(
                    pairs, og, sizes[og], tree, data.genes, data.links.pop(og), tips, ancestors, totals, routes
                )
            for sp, branch in tips.items():
                total = totals[sp]
                write(
                    summary,
                    branch.branch_id,
                    sp,
                    branch.parent_id,
                    int(bool(branch.sister)),
                    labels(branch.sister),
                    labels(branch.outside),
                    len(ancestors[sp]),
                    int(sp in data.missing_beds),
                    int(sp in data.missing_anchors),
                    int(sp in data.empty_anchors),
                    data.invalid_arms[sp],
                    total["candidate_ogs"],
                    total["multiple_ogs"],
                    *(total[k] for k in columns(TIP_COUNTS)),
                )
            for key, total in sorted(routes.items()):
                write(destinations, *key, *(total[k] for k in columns(ROUTE_COUNTS)))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, type=Path, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", required=True, type=Path, help="raw SPECIES.anchors self blocks")
    parser.add_argument("--gene-trees", required=True, type=Path, help="ZIP of OGID_root.nwk trees")
    parser.add_argument("--out", required=True, type=Path, help="new directory for three descriptive TSVs")
    args = parser.parse_args(argv)
    try:
        run(args.panel, args.anchors, args.gene_trees, args.out)
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
