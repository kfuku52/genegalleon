"""Simulate rearranged raw linkage panels for the conditional sister order test."""

import argparse
import random
import tempfile
from collections import defaultdict
from functools import cache
from itertools import islice
from pathlib import Path
from statistics import mean
from types import SimpleNamespace

from benchmark_wgd_phase_inheritance import diagnostic, produce, producer, wilson
from benchmark_wgd_structural_history import markers

SCENARIOS = (
    "shared_rearranged",
    "shared_fragments",
    "shared_sparse",
    "shared_runs",
    "independent_sister",
    "independent_bias",
    "independent_runs",
    "independent_fragments",
    "concentrated_sister",
    "single_sister",
)
SPECIES = "absr"
CHROMOSOMES = 12
WINDOWS = 2
LENGTH = 48


@cache
def families():
    # Each 48-gene tract has exactly 24 training markers under the real split.
    return tuple(islice(markers(), CHROMOSOMES * WINDOWS * LENGTH))


def process(rng, bias, persistence):
    """Stationary copy preference, with occasional runs of the same retained copy."""
    state = int(rng.random() >= bias)
    for _ in range(LENGTH):
        if rng.random() >= persistence:
            state = int(rng.random() >= bias)
        yield (0, 1) if rng.random() < 0.18 else (state,)


def location(species, segment, physical, index, concentrated):
    # Staggered triples link the reference chromosomes transitively. No one
    # physical chromosome covers the genome except in the concentration control.
    if physical:
        return f"arm{segment // WINDOWS}", 10 * (segment * LENGTH + index)
    group = (segment + SPECIES.index(species)) % (CHROMOSOMES * WINDOWS) // 3
    if concentrated and species == "s":
        group = 0
    return f"join{group}", 10 * (segment * LENGTH + index)


def generate(panel, scenario, seed):
    if scenario not in SCENARIOS:
        raise ValueError(scenario)
    independent = scenario.startswith("independent")
    fragments = scenario in {"shared_fragments", "shared_sparse", "independent_fragments"}
    bias = 0.76 if scenario == "independent_bias" else 0.5
    persistence = 0.78 if scenario.endswith("_runs") else 0.0
    rng = random.Random(seed)
    bed = panel / "bed"
    bed.mkdir(parents=True)
    with (panel / "hierarchy_branches.tsv").open("w", encoding="utf-8") as out:
        producer.write(out, "branch_id", "descendant_taxa")
        producer.write(out, "focal", "a,b")
        producer.write(out, "outside", "s,r")
        for species in SPECIES:
            producer.write(out, "tip_" + species, species)

    records = defaultdict(list)
    with (panel / "MCL_Orthogroups.tsv").open("w", encoding="utf-8") as out:
        producer.write(out, "Orthogroup", *SPECIES)
        for segment in range(CHROMOSOMES * WINDOWS):
            chrom = segment // WINDOWS
            if not segment or scenario != "independent_bias":
                swaps = {s: rng.randrange(2) for s in "abs"}
            reverse = {(s, k): rng.randrange(2) for s in "abs" for k in range(2)}
            focal = list(process(rng, bias, persistence))
            sister = list(process(rng, bias, persistence)) if independent else focal
            for i in range(LENGTH):
                og = families()[segment * LENGTH + i]
                cells = []
                for s in "abs":
                    copies = sister[i] if s == "s" else focal[i]
                    if rng.random() < 0.04:
                        copies = (rng.randrange(2),)
                    # Shared endpoints make both projected copies observable.
                    if i in (0, 6, 40, 46):
                        copies = (0, 1)
                    elif scenario == "shared_sparse" and s == "abs"[(i // 2 + chrom) % 3]:
                        copies = ()
                    if s == "s" and scenario == "single_sister":
                        copies = (0,)
                    genes = []
                    if s == "s" and not 6 <= i < 42:
                        # Two non-overlapping edge pieces, never part of a real
                        # homolog pair. Adding them does not change the interior.
                        if fragments:
                            gene = f"{s}_{og}_edge"
                            genes.append(gene)
                            records[s].append((f"piece{segment}.{i // 42}", 10 * i, gene))
                    else:
                        for k in copies:
                            j = LENGTH - 1 - i if reverse[s, k] else i
                            track, pos = location(s, segment, k ^ swaps[s], j, scenario == "concentrated_sister")
                            for t in range(1 + (rng.random() < 0.04)):
                                gene = f"{s}_{og}_{k}_{t}"
                                genes.append(gene)
                                records[s].append((track, pos + 3 * t, gene))
                    cells.append(",".join(genes))
                reference = "r_" + og
                records["r"].append((f"chr{chrom}", 10 * (segment * LENGTH + i), reference))
                producer.write(out, og, *cells, reference)
    for s in SPECIES:
        with (bed / f"{s}.bed").open("w", encoding="utf-8") as out:
            for track, start, gene in sorted(records[s]):
                producer.write(out, track, start, start + 2, gene)
    produce(panel)
    return dict(bias=bias, persistence=persistence, fragments=int(fragments))


def simulate(scenario, seed, permutations):
    draw_seed = random.Random(repr((seed, "permutations"))).getrandbits(63)
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "panel"
        parameters = generate(panel, scenario, seed)
        args = SimpleNamespace(panel=panel, out=Path(tmp) / "report", seed=draw_seed, permutations=permutations)
        focal = diagnostic.run(args)[0]
    return dict(scenario=scenario, seed=seed, permutation_seed=focal.pop("seed"), **parameters, **focal)


def summarize(rows):
    n = len(rows)
    calls = sum(r["order_supported"] for r in rows)
    low, high = wilson(calls, n)
    scenario = rows[0]["scenario"]
    return dict(
        scenario=scenario,
        replicates=n,
        permutations=rows[0]["permutations"],
        phase_calls=sum(r["phase_supported"] for r in rows),
        inherited_calls=sum(r["inherited_supported"] for r in rows),
        inherited_single_cluster=sum(r["inherited_clusters"] == 1 for r in rows),
        order_mean_trained_regions=mean(r["order_trained_regions"] for r in rows),
        order_mean_regions=mean(r["order_regions"] for r in rows),
        order_mean_chromosomes=mean(r["order_chromosomes"] for r in rows),
        order_mean_ogs=mean(r["order_ogs"] for r in rows),
        order_tested=sum(r["order_eligible"] for r in rows),
        order_resolution_limited=sum(
            r["order_panel_floor"] is not None and r["order_panel_floor"] > 0.05 for r in rows
        ),
        order_calls=calls,
        order_with_phase=sum(r["order_supported"] and r["phase_supported"] for r in rows),
        order_false_positives=calls if scenario.startswith("independent") else None,
        order_rate=calls / n,
        order_wilson_low=low,
        order_wilson_high=high,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates.tsv and summary.tsv")
    parser.add_argument("--seed", type=int, default=17, help="master seed")
    parser.add_argument("--replicates", type=int, default=3, help="panels per scenario")
    parser.add_argument("--permutations", type=int, default=199, help="draws for sampled tests")
    args = parser.parse_args(argv)
    if min(args.replicates, args.permutations) <= 0:
        parser.error("replicates and permutations must be positive")
    try:
        args.out.mkdir(parents=True)
        with (
            (args.out / "replicates.tsv").open("x", encoding="utf-8") as raw,
            (args.out / "summary.tsv").open("x", encoding="utf-8") as summary,
        ):
            for j, scenario in enumerate(SCENARIOS):
                rows = []
                for i in range(args.replicates):
                    seed = random.Random(repr((args.seed, scenario, i))).getrandbits(63)
                    row = simulate(scenario, seed, args.permutations)
                    if not i and not j:
                        producer.write(raw, "replicate", *row)
                    producer.write(raw, i + 1, *row.values())
                    rows.append(row)
                report = summarize(rows)
                if not j:
                    producer.write(summary, *report)
                producer.write(summary, *report.values())
                raw.flush()
                summary.flush()
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
