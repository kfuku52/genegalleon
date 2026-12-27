"""Measure shared-quartet sensitivity to loss of observed external genes or species."""

import argparse
import json
import sys
import zlib
from collections import Counter, defaultdict
from dataclasses import astuple, dataclass, field
from decimal import Decimal, InvalidOperation
from itertools import product
from lzma import LZMAError
from pathlib import Path
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import wgd_shared_quartets as shared
    from .wgd_external_components import UNITS, Counts, profile
    from .wgd_quartet_inputs import new_output, read_panel, tree_index
    from .wgd_quartet_splits import FamilyTree, Observation, Projection
else:
    # Direct script invocation, including isolated Python (-I).
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_shared_quartets as shared
        from wgd_external_components import UNITS, Counts, profile
        from wgd_quartet_inputs import new_output, read_panel, tree_index
        from wgd_quartet_splits import FamilyTree, Observation, Projection
    finally:
        sys.path.pop(0)


EVIDENCE_FIELDS = (
    *(f"n_{name}" for name in Counts._fields),
    "witness_species_count",
    "min_gene_removals",
    "min_species_removals",
    "components",
    "position_groups",
)
PAIR_FIELDS = (
    "branch_id",
    "og_id",
    "species_a",
    "species_b",
    "a1_gene",
    "a2_gene",
    "b1_gene",
    "b2_gene",
    "missing_genes",
    *Observation._fields,
    *EVIDENCE_FIELDS,
)
EXPECTED_FIELDS = (
    "expected_focal_retained",
    "expected_new_focal_from_inherited",
    "expected_new_focal_from_other",
    "expected_inherited_remaining",
    "expected_so_coverage",
)
BRANCH_FIELDS = (
    "branch_id",
    "unit",
    "p",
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
    "invalid_arms",
    "ambiguous_pairs",
    "possible_pairs",
    *shared.COVERAGE,
    *shared.QUARTETS,
    "families",
    "eligible",
    "sister_present",
    "outside_present",
    "both_present",
    "focal_possible",
    *EXPECTED_FIELDS,
)


def parse_retentions(values):
    if isinstance(values, str):
        values = values.split(",")
    message = "expected a nonempty list of distinct finite retentions in [0,1]"
    # Check bounds before a decimal just outside the interval rounds to 0 or 1.
    try:
        decimals = tuple(Decimal(str(x)) for x in values)
    except InvalidOperation as exc:
        raise ValueError(message) from exc
    if not decimals or any(not p.is_finite() or not 0 <= p <= 1 for p in decimals):
        raise ValueError(message)
    ps = tuple(float(p) or 0.0 for p in decimals)
    if len(set(ps)) != len(ps):
        raise ValueError(message)
    return ps


@dataclass
class Expectations:
    retained: float = 0.0
    from_inherited: float = 0.0
    from_other: float = 0.0
    inherited: float = 0.0
    covered: float = 0.0

    def add(self, state, probabilities):
        if state == "focal":
            self.retained += probabilities.focal
        elif state == "inherited":
            self.from_inherited += probabilities.focal
        else:
            self.from_other += probabilities.focal
        self.inherited += probabilities.inherited
        self.covered += probabilities.coverage


@dataclass
class Summary:
    counts: Counter = field(default_factory=Counter)
    pairs: dict = field(default_factory=lambda: defaultdict(set))
    possible: Counter = field(default_factory=Counter)
    expected: dict = field(default_factory=lambda: defaultdict(Expectations))

    def add(self, sa, sb, obs, evidence, ps):
        shared.count(self.counts, obs)
        self.pairs["all"].add((sa, sb))
        if obs.state in shared.TIMINGS:
            self.pairs[obs.state].add((sa, sb))
        if evidence is None:
            return ("NA",) * len(EVIDENCE_FIELDS)

        ns, no = evidence.totals.sizes("gene")
        self.counts["eligible"] += 1
        self.counts["sister_present"] += bool(ns)
        self.counts["outside_present"] += bool(no)
        self.counts["both_present"] += bool(ns and no)
        minima = []
        for unit in UNITS:
            minimum = evidence.minimum(unit)
            self.possible[unit] += minimum is not None
            minima.append("NA" if minimum is None else minimum)
            for p in ps:
                self.expected[unit, p].add(obs.state, evidence.probabilities(unit, p))
        return (
            *evidence.totals,
            len(evidence.positions),
            *minima,
            json.dumps(evidence.components, separators=(",", ":")),
            json.dumps(evidence.positions, separators=(",", ":")),
        )

    def write(self, stream, branch, data, ps):
        label = shared.labels
        common = (
            branch.status,
            label(branch.taxa),
            branch.parent_id,
            label(branch.left),
            label(branch.right),
            label(branch.sister),
            label(branch.outside),
            label(data.missing_beds),
            label(data.missing_anchors),
            label(data.empty_anchors),
            sum(data.invalid_arms[s] for s in branch.taxa),
            sum(data.ambiguous_pairs[s] for s in branch.taxa),
            len(branch.left) * len(branch.right),
            *shared.coverage(self.pairs),
            *(self.counts[k] for k in shared.QUARTETS),
            self.counts["families"],
            self.counts["eligible"],
            self.counts["sister_present"],
            self.counts["outside_present"],
            self.counts["both_present"],
        )
        for unit, p in product(UNITS, ps):
            expected = self.expected.get((unit, p))
            values = astuple(expected) if expected else ("NA",) * len(EXPECTED_FIELDS)
            shared.write(stream, branch.branch_id, unit, p, *common, self.possible[unit], *values)


def score_family(stream, branch, og, left, right, links, tree, summary, ps):
    projection = Projection(tree, branch, links)
    summary.counts["families"] += 1
    for sa, sb in product(sorted(left), sorted(right)):
        a, b = links[sa], links[sb]
        obs = projection.score(a, b)
        missing = ""
        if obs.state == "missing_copy":
            missing = shared.labels(g for g in (*a.genes, *b.genes) if g not in tree.paths)
        evidence = profile(projection, a, b, obs)
        shared.write(
            stream,
            branch.branch_id,
            og,
            sa,
            sb,
            *a.genes,
            *b.genes,
            missing,
            *obs,
            *summary.add(sa, sb, obs, evidence, ps),
        )


def run(panel, anchors, gene_trees, retentions, out):
    ps = parse_retentions(retentions)
    with new_output(out) as stage:
        data = read_panel(panel, anchors)
        summaries = {b.branch_id: Summary() for b in data.branches}
        binary = [b for b in data.branches if b.left]
        with (
            ZipFile(gene_trees) as archive,
            (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs,
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
        ):
            trees = tree_index(archive, data.ogs)
            shared.write(pairs, *PAIR_FIELDS)
            shared.write(branches, *BRANCH_FIELDS)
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
                        tree = FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
                    score_family(pairs, branch, og, left, right, links, tree, summaries[branch.branch_id], ps)
            for branch in data.branches:
                summaries[branch.branch_id].write(branches, branch, data, ps)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, type=Path, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", required=True, type=Path, help="directory of raw self anchors")
    parser.add_argument("--gene-trees", required=True, type=Path, help="ZIP containing OGID_root.nwk trees")
    parser.add_argument("--retentions", required=True, help="comma-separated distinct probabilities in [0,1]")
    parser.add_argument("--out", required=True, type=Path, help="new directory for pairs.tsv and branches.tsv")
    args = parser.parse_args(argv)
    try:
        run(**vars(args))
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
