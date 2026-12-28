"""Simulate BED panels and benchmark the production structural-history diagnostic."""

import argparse
import math
import random
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from statistics import NormalDist, mean
from types import SimpleNamespace

SUPPORT = Path(__file__).resolve().parents[1] / "support"
sys.path.insert(0, str(SUPPORT))

import wgd_ancestral_linkage as producer  # noqa: E402
import wgd_structural_history as history  # noqa: E402

SCENARIOS = (
    "shared",
    "lossy",
    "sparse",
    "triplicated",
    "bridge",
    "before",
    "after",
    "local_ssd",
    "independent",
    "separate_joins",
    "no_wgd",
    "fragmented",
    "reference_break",
    "one_sided",
    "recurrent",
)
NEGATIVES = {"local_ssd", "independent", "separate_joins", "no_wgd", "fragmented", "reference_break", "one_sided"}
SPECIES = ("a0", "a1", "b0", "b1", "r0", "r1")
DAUGHTERS = {"a": SPECIES[:2], "b": SPECIES[2:4]}


def markers():
    """Interleave independently named training and test families per window."""
    pools = [[], []]
    i = 0
    while True:
        while not all(pools):
            name = f"family{i}"
            pools[producer.is_train(name)].append(name)
            i += 1
        yield pools[1].pop()
        yield pools[0].pop()


def placement(s, chrom, copy, locus, scenario, n):
    # Paired chromosomes are adjacent in the synthetic ancestral coordinate order.
    join = (
        scenario == "before"
        or (scenario == "after" and copy == 0)
        or (scenario == "separate_joins" and (chrom // 2 % 2 == int(s[0] == "b")))
    )
    if s.startswith("r"):
        join = scenario == "reference_break" and s == "r1"
    elif scenario == "reference_break":
        join = True
    elif scenario == "recurrent":
        chrom = 0
    elif scenario == "fragmented":
        return f"piece{locus // 16}", locus * 10
    # Species-local copy IDs are deliberately permuted.
    physical = (copy + int(s[1]) + int(s[0] == "b")) % n
    track = f"pair{chrom // 2}" if join else f"chr{chrom}"
    return f"{track}.{physical}", locus * 10


def generate(panel, scenario, seed, chromosomes=12):
    """Generate raw members/coordinates, then run the unmodified linkage producer."""
    if scenario not in SCENARIOS:
        raise ValueError(scenario)
    rng = random.Random(seed)
    bed = panel / "bed"
    bed.mkdir(parents=True)
    hierarchy = panel / "hierarchy_branches.tsv"
    with hierarchy.open("w") as f:
        producer.write(f, "branch_id", "descendant_taxa", "assessment", "primary_assessment")
        groups = {"target": SPECIES[:4], **DAUGHTERS, **{s: [s] for s in SPECIES}}
        for key, group in groups.items():
            producer.write(f, key, ",".join(group), "unused", "unused")

    records = defaultdict(list)
    members = panel / "MCL_Orthogroups.tsv"
    n = 3 if scenario == "triplicated" else 2
    names = markers()
    with members.open("w") as out:
        producer.write(out, "Orthogroup", *SPECIES)
        for locus in range(chromosomes * 96):
            chrom, j = divmod(locus, 96)
            og = next(names)
            shared = scenario not in {"independent", "separate_joins"} and (scenario != "sparse" or chrom % 3 == 0)
            common = rng.randrange(n)
            retain_all = rng.random() < 0.25
            cells = []
            for side in DAUGHTERS:
                preferred = common if shared else rng.randrange(n)
                duplicated = retain_all if shared else rng.random() < 0.25
                for s in DAUGHTERS[side]:
                    copies = list(range(n)) if duplicated else [preferred]
                    single = (
                        scenario in {"fragmented", "no_wgd", "reference_break"}
                        or (scenario == "one_sided" and side == "b")
                        or (scenario == "local_ssd" and chrom != 0)
                    )
                    if single:
                        copies = [0]
                    if scenario in {"lossy", "sparse"}:
                        # Missing genes, copy loss, and erosion of the shared phase.
                        if rng.random() < 0.15:
                            copies = [rng.randrange(n)]
                        copies = [c for c in copies if rng.random() > 0.35]
                    if scenario == "bridge":
                        # a0 and b0 have no training intersection. Other species
                        # connect their profiles but have no observed test data.
                        if j % 2 and s.endswith("1"):
                            copies = []
                        if j % 2 == 0 and ((s == "a0" and j % 4 == 0) or (s == "b0" and j % 4 == 2)):
                            copies = []
                    genes = []
                    for c in copies:
                        gene = f"{s}_{og}_{c}"
                        genes.append(gene)
                        records[s].append((*placement(s, chrom, c, locus, scenario, n), gene))
                    cells.append(",".join(genes))
            for s in SPECIES[4:]:
                gene = f"{s}_{og}"
                records[s].append((*placement(s, chrom, 0, locus, scenario, n), gene))
                cells.append(gene)
            producer.write(out, og, *cells)
    for s, data in records.items():
        with (bed / f"{s}.bed").open("w") as out:
            for chrom, pos, gene in sorted(data):
                producer.write(out, chrom, pos, pos + 2, gene)
    dest = panel / "producer"
    producer.main(["--branches", str(hierarchy), "--members", str(members), "--bed-dir", str(bed), "--out", str(dest)])
    for file in dest.iterdir():
        file.rename(panel / file.name)
    dest.rmdir()


def simulate(scenario, seed, permutations):
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "panel"
        generate(panel, scenario, seed)
        args = SimpleNamespace(seed=seed, permutations=permutations, panel=panel, out=Path(tmp) / "diagnostic")
        rows = history.run(args)
        return next(row for row in rows if row["branch_id"] == "target")


def wilson(successes, n):
    z = NormalDist().inv_cdf(0.975)
    p = successes / n
    center = (p + z * z / (2 * n)) / (1 + z * z / n)
    width = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0, center - width), min(1, center + width)


def summarize(scenario, results):
    n = len(results)
    calls = sum(row["assessment"].startswith("shared_phase") for row in results)
    low, high = wilson(calls, n)
    expected = {
        "before": "before_multiplication",
        "recurrent": "before_multiplication",
        "after": "after_multiplication",
        "separate_joins": "lineage_specific",
    }.get(scenario, "unresolved")
    truth = {"independent": 0, "separate_joins": 0, "sparse": 1 / 3}.get(scenario, 1)
    identified = [r for r in results if r["fraction"] is not None]

    def average(key):
        data = [r[key] for r in results if r[key] is not None]
        return mean(data) if data else None

    return dict(
        scenario=scenario,
        replicates=n,
        identifiable=len(identified),
        calls=calls,
        call_rate=calls / n,
        wilson_low=low,
        wilson_high=high,
        false_positives=calls if scenario in NEGATIVES else None,
        mean_fraction=average("fraction"),
        mean_profile_width=mean(r["profile_high"] - r["profile_low"] for r in results),
        raw_phase_hits=sum(r["phase_p"] is not None and r["phase_p"] <= 0.05 for r in results),
        mixture_hits=sum(r["mixture_p"] is not None and r["mixture_p"] <= 0.05 for r in results),
        mean_local_ogs=average("local_ogs"),
        mean_phase_ogs=average("phase_ogs"),
        mean_local_score=average("local_score"),
        mean_phase_score=average("phase_score"),
        expected_timing=expected,
        timing_correct=sum(r["timing"] == expected for r in results),
        planted_fraction=truth if identified else None,
        profile_contains_truth=sum(r["profile_low"] <= truth <= r["profile_high"] for r in identified),
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates.tsv and summary.tsv")
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--replicates", type=int, default=3, help="independent panels per scenario")
    parser.add_argument("--permutations", type=int, default=199)
    args = parser.parse_args(argv)
    if min(args.replicates, args.permutations) <= 0:
        parser.error("replicates and permutations must be positive")
    try:
        args.out.mkdir(parents=True)
    except OSError as exc:
        parser.error(str(exc))
    rng = random.Random(args.seed)
    with (args.out / "replicates.tsv").open("x") as raw, (args.out / "summary.tsv").open("x") as summary:
        for scenario in SCENARIOS:
            results = []
            for i in range(args.replicates):
                result = simulate(scenario, rng.getrandbits(63), args.permutations)
                if not i and scenario == SCENARIOS[0]:
                    producer.write(raw, "scenario", "replicate", *result)
                producer.write(raw, scenario, i + 1, *result.values())
                results.append(result)
            metrics = summarize(scenario, results)
            if scenario == SCENARIOS[0]:
                producer.write(summary, *metrics)
            producer.write(summary, *metrics.values())


if __name__ == "__main__":
    main()
