"""Exploratory association of physical self links with unrooted branch timing."""

import argparse
import hashlib
import math
import sys
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from lzma import LZMAError
from pathlib import Path
from tempfile import TemporaryFile
from zipfile import BadZipFile

if __package__:
    from . import wgd_component_balance as balance
    from .wgd_block_hierarchy import exact_tail
    from .wgd_directional_pairs import Observation, observations, read_panel
    from .wgd_quartet_inputs import new_output
    from .wgd_shared_quartets import labels, write
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import wgd_component_balance as balance
        from wgd_block_hierarchy import exact_tail
        from wgd_directional_pairs import Observation, observations, read_panel
        from wgd_quartet_inputs import new_output
        from wgd_shared_quartets import labels, write
    finally:
        sys.path.pop(0)


VARIANTS = {"": "primary", "all_": "all", "chrom_": "chrom", "strict_": "strict"}
PHYSICAL = (
    "invalid_arms",
    "two_copy_ogs",
    "no_physical_input",
    "missing_locus",
    "rejected_only",
    "same_chrom",
    "physical_cases",
    "physical_controls",
    "missing_tree",
    "missing_copy",
    "observed_pairs",
)
MISSING = ("missing_opposite", "missing_sister", "missing_outgroup")
COUNTS = ("cases", "case_hits", "controls", "control_hits")
TOTALS = (*COUNTS, "expected", "strata", "mixed_strata")
SPECIES = ("status", "available", "p", *TOTALS)
OUTCOME = (
    "status",
    "left_available",
    "right_available",
    "left_p",
    "right_p",
    "p",
    "panel_p",
    "adjusted_p",
    "supported",
)
BRANCH = (*OUTCOME, *TOTALS)
BOUNDS = ("left_p", "right_p", "p", "panel_p", "adjusted_p")
BALANCED_BRANCH = (*OUTCOME, *("log_" + name for name in BOUNDS), *balance.TOTALS)


def chosen_pairs(data, gene_trees, seed, stage):
    """Defer competing cases until all eligible OGs in their component are known."""

    @lru_cache
    def priority(species, og):
        # Reuse the same rank object across this pair's branch opportunities.
        key = f"{seed}\0{species}\0{og}".encode()
        return hashlib.sha256(key).digest(), og

    winners = defaultdict(dict)
    with TemporaryFile("w+t", encoding="utf-8", dir=stage) as pending:
        for competing, row in observations(data, gene_trees):
            if not competing:
                yield row, bool(row.component)
                continue
            group = winners[row.branch_id, row.species]
            rank = priority(row.species, row.og_id)
            if row.component not in group or rank < group[row.component]:
                group[row.component] = rank
            write(pending, *row)

        pending.seek(0)
        start = Observation._fields.index("opposite_species")
        for line in pending:
            fields = line.rstrip("\n").split("\t")
            row = Observation(*fields[:start], *map(int, fields[start:]))
            winner = winners[row.branch_id, row.species][row.component][1]
            yield row, row.og_id == winner


@dataclass(slots=True)
class Margin:
    cases: int = 0
    case_hits: int = 0
    controls: int = 0
    control_hits: int = 0

    def add(self, anchored, hit):
        if anchored:
            self.cases += 1
            self.case_hits += hit
        else:
            self.controls += 1
            self.control_hits += hit

    def cell(self):
        return self.cases + self.controls, self.cases, self.case_hits + self.control_hits, self.case_hits


def accumulate(pairs, data, gene_trees, seed, stage, *, balances=None):
    cells = defaultdict(lambda: defaultdict(Margin))
    write(pairs, *Observation._fields, "anchored", "chosen")
    for row, chosen in chosen_pairs(data, gene_trees, seed, stage):
        anchored = bool(row.component)
        write(pairs, *row, int(anchored), int(chosen))
        unit = row.branch_id, row.species
        key = row.opposite_species, row.opposite_multi
        chrom_key = (*key, *sorted((row.chrom1, row.chrom2)))
        if balances is not None:
            balances[unit].add(row, chrom_key)
        cells[unit, "all_"][key].add(anchored, row.hit)
        if chosen or not anchored:
            cells[unit, ""][key].add(anchored, row.hit)
            cells[unit, "strict_"][key].add(anchored, row.strict_hit)
            cells[unit, "chrom_"][chrom_key].add(anchored, row.hit)
    return cells


def unavailable(branch, counts):
    if branch.status != "binary":
        return branch.status
    if not branch.outside:
        return "no_outgroup"
    physical = counts["physical_cases"] + counts["physical_controls"]
    if not physical:
        return "no_pairs"
    if not counts["observed_pairs"]:
        if counts["missing_tree"] == physical:
            return "missing_tree"
        return "no_observed_pairs" if counts["missing_tree"] else "missing_copy"
    for reason in MISSING:
        if counts[reason] == counts["observed_pairs"]:
            return reason
    return "no_opportunities"


def species_result(strata, identity, prefix, margins, empty_status, tail):
    cells = []
    mixed = 0
    for key, m in sorted(margins.items()):
        n, a, h, k = m.cell()
        cells.append((n, a, h, k))
        mixed += 0 < a < n
        chroms = key[2:] or ("", "")
        write(
            strata,
            *identity,
            VARIANTS[prefix],
            *key[:2],
            *chroms,
            n,
            h,
            a,
            k,
            m.controls,
            m.control_hits,
            a * h / n,
            int(0 < a < n),
        )

    totals = {name: sum(getattr(m, name) for m in margins.values()) for name in COUNTS}
    totals.update(strata=len(cells), mixed_strata=mixed, expected=math.fsum(a * h / n for n, a, h, k in cells))
    if mixed:
        status = "tested"
    elif not cells:
        status = empty_status
    elif not totals["cases"]:
        status = "no_cases"
    elif not totals["controls"]:
        status = "no_controls"
    else:
        status = "no_mixed_stratum"
    return dict(status=status, available=int(bool(mixed)), p=tail(tuple(cells)) if mixed else None, **totals)


def combine(branch, results, panel_tests, tests, coverage, *, log_bounds=False):
    def correct(value, n):
        return min(0.0, value + math.log(n)) if log_bounds else min(1.0, n * value)

    fields = balance.COUNTS if log_bounds else TOTALS
    totals = {name: sum(r[name] for r in results.values()) for name in fields}
    if log_bounds:
        totals.update({name: math.fsum(r[name] for r in results.values()) for name in balance.WEIGHTS})
    bound = "log_p" if log_bounds else "p"
    sides = {}
    for side, group in (("left", branch.left), ("right", branch.right)):
        active = [results[sp][bound] for sp in group if results[sp]["available"]]
        sides[side + "_available"] = len(active)
        sides[side + "_p"] = correct(min(active), len(active)) if active else None
    left, right = sides["left_p"], sides["right_p"]
    p = panel_p = adjusted = None
    if left is not None and right is not None:
        status = "tested"
        p = max(left, right)
        panel_p = correct(p, panel_tests)
        adjusted = correct(p, tests)
    elif not totals["strata"]:
        status = unavailable(branch, coverage)
    elif left is None and right is None:
        status = "no_comparison"
    else:
        status = "missing_left" if left is None else "missing_right"
    result = dict(status=status, **sides, p=p, panel_p=panel_p, adjusted_p=adjusted)
    if log_bounds:
        for name in BOUNDS:
            value = result[name]
            result["log_" + name] = value
            result[name] = math.exp(value) if value is not None else None
    result["supported"] = int(result["adjusted_p"] is not None and result["adjusted_p"] <= 0.05)
    result.update(totals)
    return result


def headers(columns, variants=VARIANTS):
    return [prefix + name for prefix in variants for name in columns]


def values(results, columns, variants=VARIANTS):
    for prefix in variants:
        for name in columns:
            value = results[prefix][name]
            yield "NA" if value is None else value


def report(data, cells, branches, species, strata, seed, panel_tests, tests, *, balances=None, balance_file=None):
    # Identical conditional laws often recur across the four comparisons.
    tail = lru_cache(exact_tail)
    identity = ("branch_id", "species", "daughter")
    extra = balance.PREFIXES if balances is not None else ()
    if extra:
        write(balance_file, *identity, "variant", *balance.SPECIES)
    write(
        strata,
        *identity,
        "comparison",
        "opposite_species",
        "opposite_multi",
        "chrom1",
        "chrom2",
        "n",
        "hits",
        *COUNTS,
        "expected",
        "mixed",
    )
    write(species, *identity, *PHYSICAL, *MISSING, *headers(SPECIES))
    write(
        branches,
        "branch_id",
        "descendant_taxa",
        "parent_id",
        "left_taxa",
        "right_taxa",
        "sister_taxa",
        "outside_taxa",
        "panel_tests",
        "tests",
        "seed",
        "missing_beds",
        "missing_anchors",
        "empty_anchors",
        *PHYSICAL,
        *MISSING,
        *headers(BRANCH),
        *headers(BALANCED_BRANCH, extra),
    )
    for b in data.branches:
        coverage = Counter()
        summaries = {prefix: {} for prefix in (*VARIANTS, *extra)}
        for sp in sorted(b.taxa):
            unit = b.branch_id, sp
            counts = data.coverage[sp] + data.missing[unit]
            coverage.update(counts)
            if not b.left:
                continue
            if sp in data.missing_beds:
                empty = "missing_bed"
            elif sp in data.missing_anchors:
                empty = "missing_anchors"
            elif sp in data.empty_anchors:
                empty = "empty_anchors"
            else:
                empty = unavailable(b, counts)
            key = (*unit, "left" if sp in b.left else "right")
            row = {}
            for prefix in VARIANTS:
                row[prefix] = species_result(strata, key, prefix, cells.pop((unit, prefix), {}), empty, tail)
                summaries[prefix][sp] = row[prefix]
            write(species, *key, *(counts[k] for k in PHYSICAL + MISSING), *values(row, SPECIES))
            if extra:
                contrasts = balances[unit].results(empty)
                del balances[unit]
                for prefix in extra:
                    summaries[prefix][sp] = contrasts[prefix]
                    write(balance_file, *key, prefix[:-1], *values(contrasts, balance.SPECIES, (prefix,)))
        results = {
            p: combine(b, group, panel_tests, tests, coverage, log_bounds=p in extra) for p, group in summaries.items()
        }
        write(
            branches,
            b.branch_id,
            labels(b.taxa),
            b.parent_id,
            labels(b.left),
            labels(b.right),
            labels(b.sister),
            labels(b.outside),
            panel_tests,
            tests,
            seed,
            labels(data.missing_beds),
            labels(data.missing_anchors),
            labels(data.empty_anchors),
            *(coverage[k] for k in PHYSICAL + MISSING),
            *values(results, BRANCH),
            *values(results, BALANCED_BRANCH, extra),
        )


def run(panel, anchors, gene_trees, out, seed=17, tests=None):
    with new_output(out) as stage:
        data = read_panel(panel, anchors)
        panel_tests = max(1, sum(len(b.taxa) > 1 for b in data.branches))
        if tests is None:
            tests = panel_tests
        if tests < panel_tests:
            raise ValueError(f"--tests must be at least {panel_tests} for this panel")
        balances = defaultdict(balance.Balance)
        with (stage / "pairs.tsv").open("x", encoding="utf-8") as pairs:
            cells = accumulate(pairs, data, gene_trees, seed, stage, balances=balances)
        with (
            (stage / "branches.tsv").open("x", encoding="utf-8") as branches,
            (stage / "species.tsv").open("x", encoding="utf-8") as species,
            (stage / "strata.tsv").open("x", encoding="utf-8") as strata,
            (stage / "balance.tsv").open("x", encoding="utf-8") as balance_file,
        ):
            report(
                data,
                cells,
                branches,
                species,
                strata,
                seed,
                panel_tests,
                tests,
                balances=balances,
                balance_file=balance_file,
            )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True, help="membership, hierarchy and bed/ directory")
    parser.add_argument("--anchors", type=Path, required=True, help="raw SPECIES.anchors directory")
    parser.add_argument("--gene-trees", type=Path, required=True, help="ZIP of OGID_root.nwk trees")
    parser.add_argument("--seed", type=int, default=17, help="component selection seed (default 17)")
    parser.add_argument("--tests", type=int, help="Bonferroni family size (default internal nonroot count, minimum 1)")
    parser.add_argument("--out", type=Path, required=True, help="new directory for five TSVs")
    args = parser.parse_args(argv)
    try:
        run(**vars(args))
    except (OSError, ValueError, BadZipFile, RuntimeError, EOFError, zlib.error, LZMAError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
