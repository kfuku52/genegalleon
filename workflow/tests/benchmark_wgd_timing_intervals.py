"""Measure conditional interval coverage on synthetic physical matching designs."""

import argparse
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
from random import Random
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
try:
    from workflow.support import wgd_interval_matching as matching
    from workflow.support.wgd_quartet_inputs import new_output
    from workflow.support.wgd_shared_quartets import write
finally:
    sys.path.pop(0)


SCENARIOS = (
    "iid",
    "heterogeneous",
    "chromosome_repeats",
    "og_repeats",
    "overlap",
    "concentrated",
    "biased_ascertainment",
    "common_shock",
)


class Case(NamedTuple):
    row: matching.Row
    unit: int  # Rows sharing this index use the same latent uniform variate.
    probability: float


def cases(scenario):
    """One eligible cohort. Identical chromosome names in A and B are distinct keys."""
    if scenario not in SCENARIOS:
        raise ValueError(f"unknown scenario {scenario}")
    for i in range(96):
        a, b = "A", "B"
        ca = cb = og = str(i)
        unit, probability = i, 0.5
        if scenario == "heterogeneous":
            # 24 dispersed rows and eight groups of nine competitors.
            if i < 24:
                probability = 0.875
            else:
                block, position = divmod(i - 24, 9)
                ca = f"block{block}"
                probability = (position + 1) / 32
        elif scenario == "chromosome_repeats":
            unit = i // 12
            ca = str(unit)
        elif scenario == "og_repeats":
            unit, pair = divmod(i, 8)
            og = str(unit)
            a, b = f"A{pair}", f"B{pair}"
            probability = 0.375
        elif scenario == "overlap":
            # Three edges of a two-by-two bipartite graph. Taking the first
            # edge precludes both others, which can coexist with each other.
            block, edge = divmod(i, 3)
            unit = 2 * block + (edge == 2)
            ca = str(unit)
            cb = str(2 * block + (edge == 1))
            probability = (0.875, 0.125, 0.375)[edge]
        elif scenario == "concentrated":
            ca, unit = "shared", 0
        elif scenario == "biased_ascertainment":
            # Prior probability 0.5, retention probabilities 0.8 and 0.2
            # given a positive and negative. Simulate conditional on retention.
            probability = 0.8
        elif scenario == "common_shock":
            unit = 0  # The one intentional violation of within-set independence.
        yield Case(matching.Row(i + 1, og, a, b, ((a, ca), (b, cb))), unit, probability)


def trial(population, plan, truth, tests, rng):
    uniforms = {unit: rng.random() for unit in sorted({c.unit for c in population})}
    positives = {c.row.row_id for c in population if uniforms[c.unit] < c.probability}
    result = matching.profile(plan, positives, tests)
    low, high = result["lower"], result["upper"]
    elo, ehi = result["envelope_lower"], result["envelope_upper"]
    # The naive comparison gives each eligible row one independent vote.
    n = len(population)
    nlo, nhi = matching.interval(len(positives), n, tests)
    return dict(
        positives=len(positives),
        successes=result["successes"],
        estimate=result["estimate"],
        lower=low,
        upper=high,
        covered=int(low <= truth <= high),
        width=high - low,
        envelope_lower=elo,
        envelope_upper=ehi,
        envelope_covered=int(elo <= truth <= ehi),
        envelope_width=ehi - elo,
        naive_estimate=len(positives) / n,
        naive_lower=nlo,
        naive_upper=nhi,
        naive_covered=int(nlo <= truth <= nhi),
        naive_width=nhi - nlo,
    )


def benchmark(seed, tests, draws, replicates, out):
    if min(tests, draws, replicates) < 1:
        raise ValueError("tests, draws and replicates must be positive")
    with (
        new_output(out) as stage,
        (stage / "replicates.tsv").open("x", encoding="utf-8") as trials,
        (stage / "summary.tsv").open("x", encoding="utf-8") as summaries,
    ):
        for index, scenario in enumerate(SCENARIOS):
            population = list(cases(scenario))
            plan = matching.design([case.row for case in population], seed, scenario, draws)
            # Hold the realized weights fixed while independently resampling
            # outcomes. The finite-draw target can differ from the row mean.
            weights = plan.selections
            probabilities = {c.row.row_id: Fraction(c.probability) for c in population}
            truth = float(sum(n * probabilities[i] for i, n in weights.items()) / weights.total())
            info = dict(
                seed=seed,
                scenario=scenario,
                tests=tests,
                draws=draws,
                eligible=len(population),
                n_matched_ogs=plan.stats["n_matched_ogs"],
                n_matched_chromosomes=plan.stats["n_matched_chromosomes"],
                n_min=plan.stats["n_min"],
                n_max=plan.stats["n_max"],
                mass=weights.total() / draws,
                row_mean=float(sum(probabilities.values()) / len(population)),
                true_mean=truth,
            )
            sums = Counter()
            for number in range(1, replicates + 1):
                rng = Random(f"{seed}:{scenario}:outcomes:{number}")
                values = trial(population, plan, truth, tests, rng)
                record = dict(**info, replicate=number, **values)
                if index == 0 and number == 1:
                    write(trials, *record)
                write(trials, *record.values())
                sums.update(values)
            summary = dict(**info, replicates=replicates)
            for prefix in ("", "envelope_", "naive_"):
                count = sums[prefix + "covered"]
                summary[prefix + "covered"] = count
                summary[prefix + "coverage"] = count / replicates
                summary[prefix + "mean_width"] = sums[prefix + "width"] / replicates
            summary["mean_estimate"] = sums["estimate"] / replicates
            summary["naive_mean_estimate"] = sums["naive_estimate"] / replicates
            if index == 0:
                write(summaries, *summary)
            write(summaries, *summary.values())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", required=True, type=int, help="integer seed for designs and outcomes")
    parser.add_argument("--tests", required=True, type=int, help="positive branch budget")
    parser.add_argument("--draws", required=True, type=int, help="positive number of matchings per design")
    parser.add_argument("--replicates", required=True, type=int, help="positive number of outcome samples per design")
    parser.add_argument("--out", required=True, type=Path, help="new directory for replicates.tsv and summary.tsv")
    try:
        benchmark(**vars(parser.parse_args(argv)))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
