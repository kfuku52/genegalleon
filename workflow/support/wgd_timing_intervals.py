"""Profile unrooted timing indicators on physically matched anchored quartets."""

import argparse
import sys
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import product
from lzma import LZMAError
from pathlib import Path
from typing import NamedTuple
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_interval_matching as matching
    from .wgd_quartet_inputs import new_output, read_panel, tree_index
    from .wgd_quartet_splits import FamilyTree, Observation, Projection, two_by_two
    from .wgd_shared_quartets import COVERAGE, QUARTETS, TIMINGS, count, coverage, labels, write
else:
    # Also support direct isolated execution from outside the repository.
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_interval_matching as matching
        from wgd_quartet_inputs import new_output, read_panel, tree_index
        from wgd_quartet_splits import FamilyTree, Observation, Projection, two_by_two
        from wgd_shared_quartets import COVERAGE, QUARTETS, TIMINGS, count, coverage, labels, write
    finally:
        sys.path.pop(0)


class Resolution(NamedTuple):
    result: str
    reason: str = ""
    sister_split: int | str = ""
    outside_split: int | str = ""
    central_edge: str = ""


OBS_FIELDS = (
    "row_id",
    "branch_id",
    "og_id",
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
    "sister_species",
    "outside_species",
    "missing_genes",
    *Observation._fields,
    "sister_copies",
    "outside_copies",
    "cross_eligible",
    "cross_reason",
    "resolved_eligible",
    *Resolution._fields,
)
RESOLUTIONS = ("local", "alt1", "alt2")
COUNTS = (
    *QUARTETS,
    "cross_excluded",
    "excluded_no_outgroup",
    "cross_eligible",
    "cross_focal",
    "cross_inherited",
    "cross_inherited_anchored",
    "cross_ambiguous",
    "withheld",
    "not_isolated",
    "unresolved_central",
    "resolved_eligible",
    *RESOLUTIONS,
)


def arm(tree, species):
    """Representative path, edges varying within the arm and observed copy count."""
    if not species:
        return 0, 0, 0
    paths = (tree.paths[g] for sp in species for g in tree.tips[sp])
    reference, varying, n = next(paths), 0, 1
    for path in paths:
        varying |= path ^ reference
        n += 1
    return reference, varying, n


class TimingProjection(Projection):
    def __init__(self, tree, branch, links):
        super().__init__(tree, branch, links)
        self.s, sv, self.ns = arm(tree, self.sister)
        self.o, ov, self.no = arm(tree, self.outside)
        # S and O must each be intact, but can be on opposite sides.
        self.uniform = ~(sv | ov)

    def cross_reason(self, obs):
        if obs.topology != "cross" or not self.parent_resolved:
            return obs.state
        if not self.ns:
            return "missing_sister"
        if not self.no:  # Even an inherited witness can lack an outgroup.
            return "no_outgroup"
        return ""

    def resolve(self, a, b, obs):
        """Test the same four isolating splits for every central orientation."""
        paths = self.tree.paths
        x, y = (paths[g] for g in a.genes)
        bx, by = (paths[g] for g in b.genes)
        if obs.b_with_a1 != b.genes[0]:
            bx, by = by, bx
        s, o = self.s, self.o
        separate = self.uniform & (s ^ o)
        s_split = int(bool(separate & (s ^ x) & (s ^ y) & (s ^ bx) & (s ^ by)))
        o_split = int(bool(separate & (o ^ x) & (o ^ y) & (o ^ bx) & (o ^ by)))
        fixed = self.uniform & ~((x ^ bx) | (y ^ by))
        if obs.quartet_split:
            edge, result = "XY|SO", "local"
        elif fixed & two_by_two(x, s, y, o):
            edge, result = "XS|YO", "alt1"
        elif fixed & two_by_two(x, o, y, s):
            edge, result = "XO|YS", "alt2"
        else:
            edge, result = "", "withheld"
        if not (obs.pair1_split and obs.pair2_split and s_split and o_split):
            return Resolution("withheld", "not_isolated", s_split, o_split, edge)
        return Resolution(result, "" if edge else "unresolved_central", s_split, o_split, edge)


@dataclass
class Cohort:
    rows: list[matching.Row] = field(default_factory=list)
    outcomes: dict[int, str] = field(default_factory=dict)

    def add(self, row, outcome):
        self.rows.append(row)
        self.outcomes[row.row_id] = outcome

    def summarize(self, branch_id, name, seed, draws, tests, selections, intervals):
        cross = name == "cross"

        def report(number, accepted):
            frequencies = Counter(self.outcomes[row.row_id] for row in accepted)
            write(
                selections,
                branch_id,
                name,
                number,
                len(accepted),
                *(frequencies[k] if cross else "" for k in (*TIMINGS, "ambiguous")),
                *("" if cross else frequencies[k] for k in RESOLUTIONS),
                ",".join(str(row.row_id) for row in accepted),
            )

        plan = matching.design(self.rows, seed, branch_id, draws, report)
        for indicator in TIMINGS if cross else ("resolved",):
            target = indicator if cross else "local"
            positives = {i for i, value in self.outcomes.items() if value == target}
            record = dict(branch_id=branch_id, cohort=name, indicator=indicator, seed=seed)
            record.update(matching.profile(plan, positives, tests))
            if not intervals.tell():
                write(intervals, *record)
            write(intervals, *record.values())


def tally(c, obs, reason, strict):
    count(c, obs)
    if reason:
        c["cross_excluded"] += 1
        if reason == "no_outgroup":
            c["excluded_no_outgroup"] += 1
    else:
        c["cross_eligible"] += 1
        c[f"cross_{obs.state}"] += 1
        c["cross_inherited_anchored"] += obs.witness_anchored
        if strict.reason:
            c[strict.reason] += 1
    c[strict.result] += 1
    if strict.result != "withheld":
        c["resolved_eligible"] += 1


@dataclass
class Audit:
    cross: Cohort = field(default_factory=Cohort)
    resolved: Cohort = field(default_factory=Cohort)
    counts: Counter = field(default_factory=Counter)
    exact: Counter = field(default_factory=Counter)
    pairs: dict = field(default_factory=lambda: defaultdict(set))

    def record(self, row_id, og, sa, sb, physical, obs, reason, strict, exact):
        self.pairs["all"].add((sa, sb))
        if obs.state in TIMINGS:
            self.pairs[obs.state].add((sa, sb))
        tally(self.counts, obs, reason, strict)
        if exact:
            tally(self.exact, obs, reason, strict)
        if not reason:
            row = matching.Row(row_id, og, sa, sb, physical[sa] + physical[sb])
            self.cross.add(row, obs.state)
            if strict.result != "withheld":
                self.resolved.add(row, strict.result)

    def describe(self, branch, data, seed, draws, tests):
        fields = dict(
            branch_id=branch.branch_id,
            status=branch.status,
            parent_id=branch.parent_id,
            descendant_taxa=labels(branch.taxa),
            daughter_a_taxa=labels(branch.left),
            daughter_b_taxa=labels(branch.right),
            sister_taxa=labels(branch.sister),
            outside_taxa=labels(branch.outside),
            missing_beds=labels(data.missing_beds),
            missing_anchors=labels(data.missing_anchors),
            empty_anchors=labels(data.empty_anchors),
            invalid_arms=sum(data.invalid_arms[s] for s in branch.taxa),
            ambiguous_pairs=sum(data.ambiguous_pairs[s] for s in branch.taxa),
            possible_pairs=len(branch.left) * len(branch.right),
            families=self.counts["families"],
            seed=seed,
            draws=draws,
            tests=tests,
        )
        fields.update(zip(COVERAGE, coverage(self.pairs), strict=True))
        fields.update((k, self.counts[k]) for k in COUNTS)
        fields.update((f"exact_{k}", self.exact[k]) for k in COUNTS)
        return fields


def observations(data, archive, stream):
    trees = tree_index(archive, data.ogs)
    audits = {b.branch_id: Audit() for b in data.branches}
    candidates = [b for b in data.branches if b.left]
    write(stream, *OBS_FIELDS)
    row_id = 0
    for og in sorted(data.links):
        links = data.links.pop(og)
        if len(links) < 2:
            continue
        physical = {sp: tuple((sp, c) for c in dict.fromkeys(link.chroms)) for sp, link in links.items()}
        tree = None
        for branch in candidates:
            left = branch.left.intersection(links)
            right = branch.right.intersection(links)
            if not left or not right:
                continue
            if tree is None and og in trees:
                tree = FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
            projection = TimingProjection(tree, branch, links)
            sampled = labels(projection.sister), labels(projection.outside)
            audit = audits[branch.branch_id]
            audit.counts["families"] += 1
            for sa, sb in product(sorted(left), sorted(right)):
                row_id += 1
                a, b = links[sa], links[sb]
                obs = projection.score(a, b)
                reason = projection.cross_reason(obs)
                strict = Resolution("withheld", reason) if reason else projection.resolve(a, b, obs)
                exact = a.copies == b.copies == 2
                audit.record(row_id, og, sa, sb, physical, obs, reason, strict, exact)
                missing = ""
                if obs.state == "missing_copy":
                    missing = labels(g for g in (*a.genes, *b.genes) if g not in tree.paths)
                write(
                    stream,
                    row_id,
                    branch.branch_id,
                    og,
                    sa,
                    sb,
                    a.copies,
                    b.copies,
                    int(exact),
                    *a.genes,
                    *b.genes,
                    *a.chroms,
                    *b.chroms,
                    *sampled,
                    missing,
                    *obs,
                    projection.ns,
                    projection.no,
                    int(not reason),
                    reason,
                    int(strict.result != "withheld"),
                    *strict,
                )
    return audits


def run(panel, anchors, gene_trees, out, seed=17, draws=128, tests=None):
    if draws < 1:
        raise ValueError("draws must be positive")
    with new_output(out) as stage:
        data = read_panel(panel, anchors)
        minimum = max(1, sum(len(b.taxa) > 1 for b in data.branches))
        if tests is None:
            tests = minimum
        if tests < minimum:
            raise ValueError(f"tests must be at least {minimum} for this panel")
        with ZipFile(gene_trees) as archive, (stage / "observations.tsv").open("x", encoding="utf-8") as stream:
            audits = observations(data, archive, stream)
        data.genes.clear()
        data.ogs.clear()
        with (
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
            (stage / "draws.tsv").open("x", encoding="utf-8") as selections,
            (stage / "intervals.tsv").open("x", encoding="utf-8") as intervals,
        ):
            write(selections, "branch_id", "cohort", "draw", "n", *TIMINGS, "ambiguous", *RESOLUTIONS, "row_ids")
            for branch in data.branches:
                audit = audits.pop(branch.branch_id)
                fields = audit.describe(branch, data, seed, draws, tests)
                if not branches.tell():
                    write(branches, *fields)
                write(branches, *fields.values())
                for name, group in (("cross", audit.cross), ("resolved", audit.resolved)):
                    group.summarize(branch.branch_id, name, seed, draws, tests, selections, intervals)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, type=Path, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", required=True, type=Path, help="directory of raw SPECIES.anchors self blocks")
    parser.add_argument("--gene-trees", required=True, type=Path, help="ZIP containing OGID_root.nwk trees")
    parser.add_argument("--seed", type=int, default=17, help="predeclared integer matching seed (default 17)")
    parser.add_argument("--draws", type=int, default=128, help="positive number of matchings per cohort (default 128)")
    parser.add_argument("--tests", type=int, help="branch budget (defaults to nonroot internal count, at least 1)")
    parser.add_argument("--out", required=True, type=Path, help="new directory for four TSVs")
    try:
        run(**vars(parser.parse_args(argv)))
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
