"""Simulate raw linkage panels and measure sister sharing and within-copy phase."""

import argparse
import json
import math
import random
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from statistics import NormalDist, mean
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
import wgd_ancestral_linkage as producer  # noqa: E402
import wgd_phase_inheritance as diagnostic  # noqa: E402

# Planted focal A/B sharing, sharing with S, additional shared subphases.
# These concern the history before observational loss or chromosome fusion.
SCENARIOS = {
    "ancestor_only": (1, 1, 0),
    "nested_one": (1, 1, 1),
    "nested_both": (1, 1, 1),
    "parallel_within": (1, 1, 0),
    "ancestor_loss": (1, 1, 0),
    "nested_loss": (1, 1, 1),
    "focal_only": (1, 0, 0),
    "independent_sister": (1, 0, 0),
    "separate": (0, 0, 0),
    "single_survivor": (1, 1, 0),
    "lost_parent": (1, 1, 0),
    "missing_sister": (1, 1, 1),
    "reference_only": (1, 0, 0),
    "no_multiplication": (0, 0, 0),
    "concentrated_sister": (1, 1, 1),
    "concentrated_focal": (1, 1, 0),
    "concentrated_reference": (1, 1, 1),
}


def duplicate(rng, both):
    return [0, 1] if rng.random() < both else [rng.randrange(2)]


def retention(rng, scenario, older, younger, multiplied, erosion):
    """Propagate one ancestral family through the successive splits and losses."""
    if scenario == "lost_parent":
        # Three older copies with complete loss of one in the sister. The
        # third focal phase has no corresponding sister copy to map onto.
        def triplicate():
            size = 1 + (rng.random() < older) + (rng.random() < older)
            return sorted(rng.sample(range(3), size))

        ancestor = triplicate()
        inherited = {s: triplicate() if rng.random() < erosion else ancestor for s in "abs"}
        return dict(
            a=[2 * c for c in inherited["a"]],
            b=[2 * c for c in inherited["b"]],
            s=[c for c in inherited["s"] if c != 2],
            r=[0],
        )
    ancestral = duplicate(rng, older)
    sister = ancestral
    if scenario in {"separate", "independent_sister"}:
        sister = duplicate(rng, older)
    elif scenario in {"focal_only", "reference_only", "no_multiplication"}:
        sister = [0]
    elif scenario == "single_survivor":
        sister = [c for c in sister if c == 0]
    elif rng.random() < erosion:
        sister = duplicate(rng, older)

    # Sisters diverge first. Multiplications confined to one parental copy
    # leave the other copy unsplit. Parallel subcopies arise after the A/B split.
    def expand(parents):
        return [2 * p + u for p in parents for u in (duplicate(rng, younger) if p in multiplied else [0])]

    shared = expand(ancestral)
    copies = {"s": sister, "r": [0]}
    for taxon in ("a", "b"):
        if scenario == "no_multiplication":
            copies[taxon] = [0]
        elif scenario == "separate" or rng.random() < erosion:
            copies[taxon] = expand(duplicate(rng, older))
        elif scenario == "parallel_within":
            copies[taxon] = expand(ancestral)
        else:
            copies[taxon] = shared
    return copies


def location(scenario, taxon, chrom, physical, position):
    if (
        (scenario == "concentrated_sister" and taxon == "s" and physical == 0)
        or (scenario == "concentrated_focal" and taxon == "a" and physical == 0)
        or (scenario == "concentrated_reference" and taxon == "r")
    ):
        return f"fused.{physical}", 2000 * chrom + position
    return f"chr{chrom:03d}.{physical}", position


def produce(panel):
    """Use the real linkage CLI and its default parameters."""
    dest = panel / "producer"
    producer.main(
        [
            "--branches",
            str(panel / "hierarchy_branches.tsv"),
            "--members",
            str(panel / "MCL_Orthogroups.tsv"),
            "--bed-dir",
            str(panel / "bed"),
            "--out",
            str(dest),
        ]
    )
    for path in dest.iterdir():
        path.replace(panel / path.name)
    dest.rmdir()


def generate(panel, scenario, seed, chromosomes=16):
    if scenario not in SCENARIOS:
        raise ValueError(scenario)
    rng = random.Random(seed)
    species = "abs" if scenario == "reference_only" else "absr"
    bed = panel / "bed"
    bed.mkdir(parents=True)
    with (panel / "hierarchy_branches.tsv").open("w", encoding="utf-8") as f:
        producer.write(f, "branch_id", "descendant_taxa")
        if "r" in species:
            producer.write(f, "stem", "a,b,s")
        producer.write(f, "focal", "a,b")
        for taxon in species:
            producer.write(f, f"tip_{taxon}", taxon)

    multiplied = set()
    if scenario == "nested_one":
        multiplied.add(rng.randrange(2))
    elif SCENARIOS[scenario][2] or scenario == "parallel_within":
        multiplied.update((0, 1))
    degraded = scenario in {"ancestor_loss", "nested_loss"}
    loss = rng.uniform(0.20, 0.35) if degraded else rng.uniform(0.02, 0.10)
    erosion = rng.uniform(0.10, 0.20) if degraded else rng.uniform(0.01, 0.06)
    older, younger = rng.uniform(0.32, 0.52), rng.uniform(0.2, 0.5)
    records = defaultdict(list)
    with (panel / "MCL_Orthogroups.tsv").open("w", encoding="utf-8") as out:
        producer.write(out, "Orthogroup", *species)
        for chrom in range(chromosomes):
            length = rng.randint(40, 55)
            tracks = {}
            for taxon in species:
                ids = [0, 2, *(2 * p + 1 for p in sorted(multiplied))] if taxon in "ab" else [0, 1]
                if scenario == "lost_parent" and taxon in "ab":
                    ids.append(4)
                rng.shuffle(ids)
                for i, c in enumerate(ids):
                    lost = degraded and taxon != "r" and rng.random() < 0.08
                    tracks[taxon, c] = i if taxon != "r" else 0, rng.choice([True, False]), lost
            for index in range(length):
                og = f"og{chrom}_{index}"
                copies = retention(rng, scenario, older, younger, multiplied, erosion)
                cells = []
                for taxon in species:
                    genes = []
                    for c in copies[taxon]:
                        physical, reverse, absent = tracks[taxon, c]
                        if absent or (taxon != "r" and rng.random() < loss):
                            continue
                        pos = 10 * (length - index if reverse else index)
                        name, start = location(scenario, taxon, chrom, physical, pos)
                        # Some family members are tandem repeats in one interval.
                        tandem = taxon != "r" and rng.random() < 0.03
                        for t in range(1 + tandem):
                            gene = f"{taxon}_{og}_{c}_{t}"
                            genes.append(gene)
                            records[taxon].append((name, start + 3 * t, start + 3 * t + 2, gene))
                    cells.append(",".join(genes))
                producer.write(out, og, *cells)
    for taxon in species:
        if scenario == "missing_sister" and taxon == "s":
            continue
        with (bed / f"{taxon}.bed").open("w", encoding="utf-8") as out:
            for record in sorted(records[taxon]):
                producer.write(out, *record)
    produce(panel)
    return dict(loss=loss, erosion=erosion, older_retention=older, younger_retention=younger)


TESTS = ("phase", "inherited", "residual")


def simulate(scenario, seed, permutations):
    null_seed = random.Random(repr((seed, "permutations"))).getrandbits(63)
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "panel"
        parameters = generate(panel, scenario, seed)
        args = SimpleNamespace(panel=panel, out=Path(tmp) / "diagnostic", seed=null_seed, permutations=permutations)
        rows = {r["branch_id"]: r for r in diagnostic.run(args)}
    focal = rows["focal"]
    stem = rows.get("stem", {})
    truth = {key + "_planted": flag for key, flag in zip(TESTS, SCENARIOS[scenario], strict=True)}
    return dict(
        scenario=scenario,
        seed=seed,
        permutation_seed=focal.pop("seed"),
        **truth,
        **parameters,
        stem_phase_p=stem.get("phase_p"),
        stem_phase_panel_p=stem.get("phase_panel_p"),
        **focal,
    )


def wilson(hits, n):
    z = NormalDist().inv_cdf(0.975)
    p = hits / n
    center = (hits + z * z / 2) / (n + z * z)
    half = z * math.sqrt(hits * (1 - p) + z * z / 4) / (n + z * z)
    return max(0, center - half), min(1, center + half)


def summarize(rows):
    n = len(rows)
    classes = Counter(r["classification"] for r in rows)
    result = dict(
        scenario=rows[0]["scenario"],
        replicates=n,
        permutations=rows[0]["permutations"],
        mean_mapped_regions=mean(r["mapped_regions"] for r in rows),
        inherited_and_residual=classes["inherited_and_residual"],
        classifications=json.dumps(classes, sort_keys=True, separators=(",", ":")),
    )
    for key in TESTS:
        planted = rows[0][key + "_planted"]
        calls = sum(r[key + "_supported"] for r in rows)
        low, high = wilson(calls, n)
        metrics = dict(
            planted=planted,
            tested=sum(r[key + "_p"] is not None for r in rows),
            calls=calls,
            false_positives=calls if not planted else None,
            rate=calls / n,
            wilson_low=low,
            wilson_high=high,
            mean_ogs=mean(r[key + "_ogs"] for r in rows),
        )
        result.update({f"{key}_{name}": value for name, value in metrics.items()})
        if key != "phase":
            result[key + "_resolution_limited"] = sum(
                r[key + "_panel_floor"] is not None and r[key + "_panel_floor"] > 0.05 for r in rows
            )
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates.tsv and summary.tsv")
    parser.add_argument("--seed", type=int, default=17, help="master seed for independent panels")
    parser.add_argument("--replicates", type=int, default=3, help="positive number of panels per scenario")
    parser.add_argument("--permutations", type=int, default=199, help="positive number of linked draws per test")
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
                metrics = summarize(rows)
                if not j:
                    producer.write(summary, *metrics)
                producer.write(summary, *metrics.values())
                raw.flush()
                summary.flush()
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
