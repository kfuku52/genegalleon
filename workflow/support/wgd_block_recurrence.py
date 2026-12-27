"""Describe co-block recurrence of full-family placements without pruning trees."""

import argparse
import sqlite3
import sys
import zlib
from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass, field
from fractions import Fraction
from lzma import LZMAError
from pathlib import Path
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_block_neighbors as graph
    from . import wgd_family_edges as edges
    from . import wgd_quartet_inputs as inputs
    from .wgd_shared_quartets import labels, write
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_block_neighbors as graph
        import wgd_family_edges as edges
        import wgd_quartet_inputs as inputs
        from wgd_shared_quartets import labels, write
    finally:
        sys.path.pop(0)


VARIANTS = ("all", "exact")
COVERAGE = ("missing_tree", "missing_copy", "unresolved_parent", "missing_sister", "no_outgroup")
EXCLUSIONS = (*COVERAGE, "insufficient_opposite")
NONHITS = ("unresolved_split", "external_gene", "insufficient_daughters", "ambiguous")
INVENTORY = (
    "nonunique_ogs",
    "unique_pairs",
    "ineligible",
    *EXCLUSIONS,
    *(f"eligible_{state}" for state in NONHITS),
    "eligible_extra_copies",
)
SPECIES_METRICS = (*graph.METRICS, "variance_H")
NA_LOCAL = ("NA",) * len(graph.Local._fields)


@dataclass
class SpeciesLinks:
    unique: dict = field(default_factory=dict)
    nonunique: int = 0
    incidence: dict = field(default_factory=dict)


def block_index(panel, anchors, genes, sp, pairs):
    """Recover original block incidence after selection by read_candidates."""
    bed = inputs.positions(panel / "bed" / f"{sp}.bed", sp, genes)
    selected = {(p.x, p.y): og for og, p in pairs.items()}
    blocks = set()
    for block in inputs.blocks(anchors / f"{sp}.anchors", sp, genes, bed):
        # Validate before dropping foreign, cross-OG or nonunique links.
        if not inputs.valid_arms(block, bed):
            continue
        members = set()
        for x, y in block:
            link = (x, y) if bed[x] < bed[y] else (y, x)
            if link in selected:
                members.add(selected[link])
        if len(members) > 1:
            blocks.add(frozenset(members))
    incidence = defaultdict(list)
    for members in blocks:
        for og in members:
            incidence[og].append(members)
    return incidence


def family_rows(og, size, tree, genes, candidates, counts):
    """Resolve provisional hits over the whole chain before applying coverage."""
    hits, rows = Counter(), []
    tips = tree.tips if tree else {}
    for b, pairs in candidates.items():
        obs = edges.observe(b, pairs, tree, genes, og, size, counts)
        left = sum(len(tips[s]) for s in b.left.intersection(tips))
        right = obs.coverage.observed_focal_genes - left
        for p, result in obs.results.items():
            opposite = right if p.species in b.left else left
            if not isinstance(result, str):
                hits[p] += 1
                result = "placed"
            rows.append((b.branch_id, p, result, opposite))

    for branch_id, p, state, opposite in rows:
        if state == "placed" and hits[p] != 1:
            state = "ambiguous"
        if state in COVERAGE:
            reason = state
        elif opposite < 2:
            reason = "insufficient_opposite"
        else:
            reason = "eligible"
        yield branch_id, p.species, og, state, reason, opposite


def score(data, sizes, archive, db):
    # A private temporary index bridges OG-at-a-time reads and branch-at-a-time
    # reporting. No tree or branch-expanded table needs to stay in memory.
    db.execute(
        "CREATE TABLE results (branch TEXT, species TEXT, og TEXT, state TEXT, reason TEXT, "
        "opposite INTEGER, PRIMARY KEY (branch, species, og)) WITHOUT ROWID"
    )
    trees = inputs.tree_index(archive, data.ogs)
    testing = defaultdict(list)
    for b in data.branches:
        if b.left:
            for sp in b.taxa:
                testing[sp].append(b)
    links = defaultdict(SpeciesLinks)
    for og in sorted(data.links):
        pairs = data.links.pop(og)
        counts = Counter(p.species for p in pairs)
        for sp, n in counts.items():
            if n > 1:
                links[sp].nonunique += 1
        candidates = defaultdict(list)
        for p in sorted(pairs):
            if counts[p.species] == 1 and testing[p.species]:
                links[p.species].unique[og] = p
                for b in testing[p.species]:
                    candidates[b].append(p)
        if not candidates:
            continue
        tree = None
        if og in trees:
            tree = edges.FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
        rows = family_rows(og, sizes[og], tree, data.genes, candidates, counts)
        db.executemany("INSERT INTO results VALUES (?, ?, ?, ?, ?, ?)", rows)
    return links


def columns(metrics):
    return (f"{variant}_{key}" for variant in VARIANTS for key in metrics)


def headers(pairs, species, branches):
    write(
        pairs,
        "branch_id",
        "og_id",
        *edges.Pair._fields,
        "daughter",
        "n_opposite_genes",
        "eligible",
        "reason",
        "state",
        "placed",
        *columns(graph.Local._fields),
    )
    write(
        species,
        "branch_id",
        "status",
        "species",
        "daughter",
        "missing_bed",
        "missing_anchors",
        "empty_anchors",
        "has_invalid_arms",
        *INVENTORY,
        *columns((*SPECIES_METRICS, "variance_H_fraction")),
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
        "empty_anchors",
        "species_with_invalid_arms",
        *INVENTORY,
        *columns((*graph.METRICS, *graph.OG_METRICS)),
    )


def number(value):
    # Round only when emitting TSV, after all exact additions and subtraction.
    if isinstance(value, Fraction) and value.denominator != 1:
        return float(value)
    return value


def report_species(db, data, b, sp, links, summaries, pairs, species):
    daughter = "NA" if not b.left else "A" if sp in b.left else "B"
    rows = db.execute(
        "SELECT og, state, reason, opposite FROM results WHERE branch=? AND species=? ORDER BY og",
        (b.branch_id, sp),
    ).fetchall()
    counts = Counter(nonunique_ogs=links.nonunique, unique_pairs=len(rows))
    eligible, placed = {}, set()
    for og, state, reason, _ in rows:
        if reason != "eligible":
            counts["ineligible"] += 1
            counts[reason] += 1
            continue
        eligible[og] = links.unique[og]
        counts["eligible_extra_copies"] += eligible[og].copies > 2
        if state == "placed":
            placed.add(og)
        else:
            counts[f"eligible_{state}"] += 1

    graphs, metrics = [], []
    for variant in VARIANTS:
        local, totals = graph.measure(eligible, placed, links.incidence, exact=variant == "exact")
        summaries[variant].add(daughter, eligible, placed, local, totals)
        graphs.append(local)
        metrics.extend(number(totals[key]) for key in SPECIES_METRICS)
        metrics.append(totals["variance_H"])
    for og, state, reason, opposite in rows:
        write(
            pairs,
            b.branch_id,
            og,
            *links.unique[og],
            daughter,
            opposite,
            int(og in eligible),
            reason,
            state,
            int(og in placed),
            *(value for local in graphs for value in local.get(og, NA_LOCAL)),
        )
    write(
        species,
        b.branch_id,
        b.status,
        sp,
        daughter,
        int(sp in data.missing_beds),
        int(sp in data.missing_anchors),
        int(sp in data.empty_anchors),
        int(data.invalid_arms[sp] > 0),
        *(counts[key] for key in INVENTORY),
        *metrics,
    )
    return counts


def run(panel, anchors, gene_trees, out):
    with inputs.new_output(out) as stage, closing(sqlite3.connect("")) as db:
        data, sizes = edges.read_candidates(panel, anchors)
        with ZipFile(gene_trees) as archive:
            links = score(data, sizes, archive, db)
        for sp, source in links.items():
            if source.unique:
                source.incidence = block_index(panel, anchors, data.genes, sp, source.unique)
        with (
            (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs,
            (stage / "species.tsv").open("x", encoding="utf-8") as species,
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
        ):
            headers(pairs, species, branches)
            for b in data.branches:
                summaries = {v: graph.BranchSummary() for v in VARIANTS}
                counts = Counter()
                for sp in sorted(b.taxa):
                    counts.update(report_species(db, data, b, sp, links[sp], summaries, pairs, species))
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
                    labels(data.empty_anchors),
                    sum(data.invalid_arms[s] > 0 for s in b.taxa),
                    *(counts[key] for key in INVENTORY),
                    *(number(value) for v in VARIANTS for value in summaries[v].row()),
                )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, type=Path, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", required=True, type=Path, help="raw SPECIES.anchors self blocks")
    parser.add_argument("--gene-trees", required=True, type=Path, help="ZIP of OGID_root.nwk trees")
    parser.add_argument("--out", required=True, type=Path, help="new directory for three descriptive TSVs")
    args = parser.parse_args(argv)
    try:
        run(args.panel, args.anchors, args.gene_trees, args.out)
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError, sqlite3.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
