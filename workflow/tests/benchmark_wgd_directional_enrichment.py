"""Run the directional diagnostic on generated panels with known assignments."""

import argparse
import csv
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
try:
    from wgd_component_balance import PREFIXES
    from wgd_directional_enrichment import BALANCED_BRANCH, VARIANTS, run
    from wgd_quartet_inputs import new_output
    from wgd_shared_quartets import write
finally:
    sys.path.pop(0)


FOCAL = "F"
SIZE = 24  # Per physical class and focal species.
MIXED_BLOCKS = 32
BLOCK_SIZE = 4
SCENARIOS = {
    "different_families": "both",
    "singleton_opposite": "both",
    "replicated_both": "both",
    "independent": "neither",
    "one_side": "left_only",
    "within_components": "neither",
    "across_components": "neither",
    "systematic_error": "neither",
    "chromosome_error": "neither",
    "older": "neither",
    "missing_controls": "both",
    "inaccessible_controls": "neither",
    "mixed_components": "both",
}
CLUSTERED = ("within_components", "across_components")
METRICS = (
    "status",
    "left_p",
    "right_p",
    "p",
    "panel_p",
    "adjusted_p",
    "supported",
    "cases",
    "case_hits",
    "controls",
    "control_hits",
    "expected",
)
TRUTH = (
    "families",
    "shared_families",
    "true_case_hits",
    "true_control_hits",
    "older_families",
    "erroneous_families",
    "missing_copies",
)


def assignments(scenario, target, rng):
    """Assign histories before imposing placement errors or loss of observation."""
    result = []
    if scenario == "mixed_components":
        # Keep each block contiguous, with both outcomes on the same arm pair.
        for block in range(MIXED_BLOCKS):
            hits = rng.randint(2, BLOCK_SIZE - 1)
            histories = ["focal"] * hits + ["private"] * (BLOCK_SIZE - hits)
            rng.shuffle(histories)
            result.extend((True, history, history, block % 2) for history in histories)
        for i in range(MIXED_BLOCKS):
            history = "focal" if i < 2 else "private"
            result.append((False, history, history, i % 2))
        return result

    for linked in (True, False):
        if scenario == "independent":
            hits = [rng.random() < 0.5 for _ in range(SIZE)]
        elif scenario == "one_side" and target == "B":
            hits = [i < SIZE // 2 for i in range(SIZE)]
        elif SCENARIOS[scenario] == "neither":
            hits = [False] * SIZE
        else:
            count = rng.randint(21, 23) if linked else rng.randint(1, 3)
            hits = [i < count for i in range(SIZE)]
        rng.shuffle(hits)
        affected = rng.randint(16, 20) if scenario in CLUSTERED and linked else 0
        for i, hit in enumerate(hits):
            history = "focal" if hit else "private"
            if scenario == "older" and linked:
                history = "older"
            chrom = i % 2
            error = False
            if scenario in CLUSTERED:
                chrom = 0
                error = i < affected
            elif scenario == "systematic_error":
                error = linked
            elif scenario == "chromosome_error":
                chrom = int(i < (22 if linked else 2))
                error = bool(chrom)
            result.append((linked, history, "focal" if error else history, chrom))
    rng.shuffle(result)
    return result


def newick(genes, target, topology, missing, rng):
    def join(*children):
        parts = [g for g in children if g]
        if len(parts) < 2:
            return "".join(parts)
        rng.shuffle(parts)
        return "(" + ",".join(parts) + ")"

    x, y = rng.sample(genes[target], 2)
    if missing:
        y = ""
    other = genes["B" if target == "A" else "A"].copy()
    rng.shuffle(other)
    s = genes["S"]
    o = genes["O"][0]
    if topology == "private":
        return join(join(x, y), join(*other), join(*s, o)) + ";"
    first, second = join(x, *other[::2]), join(y, *other[1::2])
    if topology == "older":
        return join(join(first, s[0]), join(second, s[1]), o) + ";"
    return join(first, second, join(*s, o)) + ";"


def generate(root, scenario, rng):
    bed, raw = root / "bed", root / "anchors"
    bed.mkdir()
    raw.mkdir()
    groups = [(FOCAL, "AB"), ("P", "ABS"), *((sp, sp) for sp in "ABSO")]
    with (root / "hierarchy_branches.tsv").open("w", encoding="utf-8") as hierarchy:
        write(hierarchy, "branch_id", "descendant_taxa")
        for branch, taxa in groups:
            write(hierarchy, branch, ",".join(taxa))

    totals = Counter()
    beds = defaultdict(list)
    blocks = {sp: defaultdict(list) for sp in "AB"}
    shared = scenario == "replicated_both"
    with (
        (root / "MCL_Orthogroups.tsv").open("w", encoding="utf-8") as members,
        ZipFile(root / "trees.zip", "w", compression=ZIP_DEFLATED) as archive,
    ):
        write(members, "Orthogroup", *"ABSO")
        for target in "A" if shared else "AB":
            for i, (linked, history, topology, chrom) in enumerate(assignments(scenario, target, rng)):
                og = f"{target}_{i:03}"
                singleton = scenario == "singleton_opposite" or (scenario == "inaccessible_controls" and not linked)
                copies = {"S": 2 if history == "older" else 1, "O": 1}
                for sp in "AB":
                    copies[sp] = 2 if shared or sp == target else (1 if singleton else 3)
                genes = {sp: [f"{og}_{sp}{j}" for j in range(n)] for sp, n in copies.items()}
                write(members, og, *(",".join(genes[sp]) for sp in "ABSO"))
                missing = scenario == "missing_controls" and target == "B" and not linked
                tree = newick(genes, target, topology, missing, rng)
                name = f"trees/{og}_root.nwk"
                if scenario == "mixed_components":
                    # Freeze member timestamps as well as the generated panel.
                    archive.writestr(ZipInfo(name), tree, compress_type=ZIP_DEFLATED)
                else:
                    archive.writestr(name, tree)
                totals["families"] += 1
                totals["shared_families"] += shared
                totals["missing_copies"] += missing
                totals["erroneous_families"] += topology != history
                totals["older_families"] += history == "older"
                for sp in "AB" if shared else target:
                    totals["true_case_hits" if linked else "true_control_hits"] += history == "focal"
                    x, y = rng.sample(genes[sp], 2)
                    for j, gene in enumerate((x, y)):
                        beds[sp].append(f"chr{2 * chrom + j}\t{3 * i}\t{3 * i + 2}\t{gene}\n")
                    if linked:
                        # Same synthetic errors, distinct physical grouping in the paired scenarios.
                        block = topology if scenario == "within_components" else og
                        if scenario == "mixed_components":
                            block = i // BLOCK_SIZE
                        blocks[sp][block].append(f"{x}\t{y}\t1\n")

    for sp in "AB":
        (bed / f"{sp}.bed").write_text("".join(beds[sp]), encoding="utf-8")
        with (raw / f"{sp}.anchors").open("w", encoding="utf-8") as anchors:
            for links in blocks[sp].values():
                anchors.write("###\n")
                anchors.writelines(links)
    return totals


def replicate(seed, scenario, number, tests):
    stream = "clustered" if scenario in CLUSTERED else scenario
    # For the mixed blocks only, --seed varies selection on identical files.
    rng = random.Random(f"{stream}/{number}" if scenario == "mixed_components" else f"{seed}/{stream}/{number}")
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        totals = generate(root, scenario, rng)
        out = root / "result"
        run(root, root / "anchors", root / "trees.zip", out, seed=seed, tests=tests)
        with (out / "branches.tsv").open(encoding="utf-8") as rows:
            (branch,) = (r for r in csv.DictReader(rows, delimiter="\t") if r["branch_id"] == FOCAL)
        return totals, branch


def benchmark(seed, replicates, tests, out):
    if replicates < 1:
        raise ValueError("replicates must be positive")
    identity = ("seed", "scenario", "branch_id", "tests", "truth")
    metrics = [p + key for p in VARIANTS for key in METRICS]
    metrics.extend(p + key for p in PREFIXES for key in BALANCED_BRANCH)
    comparisons = (*VARIANTS, *PREFIXES)
    aggregate = ("tested", "supported", "support_rate")
    with (
        new_output(out) as stage,
        (stage / "replicates.tsv").open("x", encoding="utf-8") as detail,
        (stage / "summary.tsv").open("x", encoding="utf-8") as summary,
    ):
        write(detail, *identity, "replicate", *TRUTH, *metrics)
        write(summary, *identity, "replicates", *(p + k for p in comparisons for k in aggregate))
        for scenario, truth in SCENARIOS.items():
            key = seed, scenario, FOCAL, tests, truth
            counts = Counter()
            for number in range(1, replicates + 1):
                totals, branch = replicate(seed, scenario, number, tests)
                write(detail, *key, number, *(totals[k] for k in TRUTH), *(branch[k] for k in metrics))
                for p in comparisons:
                    counts[p + "tested"] += branch[p + "p"] != "NA"
                    counts[p + "supported"] += int(branch[p + "supported"])
            for p in comparisons:
                n = counts[p + "tested"]
                counts[p + "support_rate"] = counts[p + "supported"] / n if n else "NA"
            write(summary, *key, replicates, *(counts[p + k] for p in comparisons for k in aggregate))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--replicates", type=int, required=True, help="positive number per scenario")
    parser.add_argument("--tests", type=int, required=True, help="Bonferroni family size (at least 2)")
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates and summary")
    try:
        benchmark(**vars(parser.parse_args(argv)))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
