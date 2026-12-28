"""Benchmark label-invariant sister associations on synthetic linkage panels."""

import argparse
import random
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
from types import SimpleNamespace

import benchmark_wgd_phase_inheritance as base
import benchmark_wgd_phase_order as spatial
import wgd_sister_projections as diagnostic
from benchmark_wgd_phase_inheritance import producer

# Reuse the spatial generator's biased and persistent retention processes.
STRESS = {
    "independent_bias": "independent_bias",
    "independent_runs": "independent_runs",
    "shared_runs": "shared_runs",
    "shared_disjoint": "shared_rearranged",
    "shared_unbalanced": "shared_rearranged",
    "independent_unbalanced": "independent_bias",
}
SCENARIOS = (*base.SCENARIOS, *STRESS)
# Opt in via replicate() to keep the original CLI scenario and seed schedule.
EXTRA_RUNS = {name + "_unbalanced": name for name in ("independent_runs", "shared_runs")}
PARAMETERS = ("loss", "erosion", "older_retention", "younger_retention", "bias", "persistence", "fragments")


def stress_panel(panel, scenario, seed):
    """Give the spatial panels a non-root parent and controlled lineage sampling."""
    rng = random.Random(repr((seed, "sampling")))
    disjoint = scenario == "shared_disjoint"
    extra = "def" if scenario.endswith("_unbalanced") else ""
    sister = "st" if disjoint else "s"
    taxa = "a" + extra + "b" + sister + "r"
    (panel / "bed").mkdir(parents=True)
    with (panel / "hierarchy_branches.tsv").open("w", encoding="utf-8") as out:
        producer.write(out, "branch_id", "descendant_taxa")
        producer.write(out, "stem", ",".join(taxa[:-1]))
        producer.write(out, "focal", ",".join("a" + extra + "b"))
        for i in range(1, len(extra) + 1):
            producer.write(out, f"left_{i}", ",".join("a" + extra[:i]))
        if disjoint:
            producer.write(out, "sisters", ",".join(sister))
        for s in taxa:
            producer.write(out, "tip_" + s, s)

    with tempfile.TemporaryDirectory() as tmp:
        template = Path(tmp) / "source"
        parameters = spatial.generate(template, (STRESS | EXTRA_RUNS)[scenario], seed)
        locations = {}
        for s in spatial.SPECIES:
            with (template / "bed" / f"{s}.bed").open(encoding="utf-8") as bed:
                for line in bed:
                    chrom, start, end, gene = line.split()
                    locations[s, gene] = chrom, int(start), int(end)
        records = defaultdict(list)
        missing_tracks = {}
        members = producer.table(template / "MCL_Orthogroups.tsv")
        header = next(members)[1:]
        with (panel / "MCL_Orthogroups.tsv").open("w", encoding="utf-8") as out:
            producer.write(out, "Orthogroup", *taxa)
            for i, (og, *values) in enumerate(members):
                cells = dict(zip(header, values, strict=True))
                # Whole tracts cycle through A/S, B/T and A/B only. R is
                # present throughout. No tract ever contains all three clades.
                observed = ("asr", "btr", "abr")[(i // spatial.LENGTH) % 3] if disjoint else taxa
                fields = []
                for s in taxa:
                    source = "a" if s in extra else "s" if s == "t" else s
                    genes = []
                    if s in observed and cells[source]:
                        for gene in cells[source].split(","):
                            chrom, start, end = locations[source, gene]
                            if s in extra:
                                if (s, chrom) not in missing_tracks:
                                    missing_tracks[s, chrom] = rng.random() < 0.15
                                if missing_tracks[s, chrom] or rng.random() < 0.2:
                                    continue
                            name = gene if s == source else s + "_" + gene
                            records[s].append((chrom, start, end, name))
                            genes.append(name)
                    fields.append(",".join(genes))
                producer.write(out, og, *fields)
    for s in taxa:
        with (panel / "bed" / f"{s}.bed").open("w", encoding="utf-8") as out:
            for record in sorted(records[s]):
                producer.write(out, *record)
    base.produce(panel)
    return parameters


def simulate(scenario, seed, permutations):
    null_seed = random.Random(repr((seed, "permutations"))).getrandbits(63)
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "panel"
        if scenario in base.SCENARIOS:
            parameters = base.generate(panel, scenario, seed)
            history = base.SCENARIOS[scenario]
        else:
            parameters = stress_panel(panel, scenario, seed)
            history = (1, int(scenario.startswith("shared")), 0)
        args = SimpleNamespace(panel=panel, out=Path(tmp) / "result", seed=null_seed, permutations=permutations)
        focal = next(row for row in diagnostic.run(args) if row["branch_id"] == "focal")
    return dict(
        scenario=scenario,
        seed=seed,
        permutation_seed=focal.pop("seed"),
        phase_planted=history[0],
        shared_planted=history[1],
        additional_planted=history[2],
        **{key: parameters.get(key) for key in PARAMETERS},
        **focal,
    )


def replicate(scenario, master_seed, index, permutations):
    """Replay one zero-based replicate without generating the other scenarios."""
    seed = random.Random(repr((master_seed, scenario, index))).getrandbits(63)
    return simulate(scenario, seed, permutations)


def summarize(rows):
    n = len(rows)
    calls = sum(r["supported"] for r in rows)
    low, high = base.wilson(calls, n)
    planted = rows[0]["shared_planted"]
    result = dict(
        scenario=rows[0]["scenario"],
        shared_planted=planted,
        replicates=n,
        permutations=rows[0]["permutations"],
        tested=sum(r["eligible"] for r in rows),
        resolution_limited=sum(r["panel_floor"] is not None and r["panel_floor"] > 0.05 for r in rows),
        supported=calls,
        false_positives=calls if not planted else None,
        rate=calls / n,
        wilson_low=low,
        wilson_high=high,
        statuses=diagnostic.compact(Counter(r["status"] for r in rows)),
    )
    for key in diagnostic.ASSAYS:
        result[key + "_tested"] = sum(r[key + "_eligible"] for r in rows)
        for column in ("regions", "chromosomes", "ogs"):
            result[f"mean_{key}_{column}"] = mean(r[f"{key}_{column}"] for r in rows)
    return result


def run(args):
    if min(args.replicates, args.permutations) <= 0:
        raise ValueError("replicates and permutations must be positive")
    args.out.mkdir(parents=True)
    with (
        (args.out / "replicates.tsv").open("x", encoding="utf-8") as raw,
        (args.out / "summary.tsv").open("x", encoding="utf-8") as summary,
    ):
        for j, scenario in enumerate(SCENARIOS):
            rows = []
            for i in range(args.replicates):
                row = replicate(scenario, args.seed, i, args.permutations)
                if not i and not j:
                    producer.write(raw, "replicate", *row)
                producer.write(raw, i + 1, *row.values())
                rows.append(row)
            metrics = summarize(rows)
            if not j:
                producer.write(summary, *metrics)
            producer.write(summary, *metrics.values())
            raw.flush()
            summary.flush()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates.tsv and summary.tsv")
    parser.add_argument("--seed", type=int, default=17, help="master simulation seed")
    parser.add_argument("--replicates", type=int, default=3, help="positive number of panels per scenario")
    parser.add_argument("--permutations", type=int, default=199, help="positive number of sampled draws")
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
