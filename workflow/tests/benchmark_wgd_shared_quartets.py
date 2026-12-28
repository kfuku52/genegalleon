"""Generate synthetic panels and measure the shared-quartet scorer against known histories."""

import argparse
import csv
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
try:
    from wgd_quartet_inputs import new_output
    from wgd_shared_quartets import run
finally:
    sys.path.pop(0)

SPECIES = "ABCDSO"
FOCAL = "node@17"
SIZE = 24
SCENARIOS = (
    "recent_shared",
    "ancient_shared",
    "sister_loss",
    "loss",
    "no_multiplication",
    "independent",
    "topology_errors",
    "misplacement",
    "mixed_ages",
    "dispersed",
    "concentrated",
    "missing_outgroups",
)
METRICS = (
    "quartets",
    "cross",
    "focal",
    "inherited",
    "focal_only_ogs",
    "inherited_only_ogs",
    "families",
    "mixed_ogs",
    "neither_ogs",
    "same_species",
    "unresolved",
    "unplaced_cross",
    "missing_sister",
    "no_outgroup",
    "ambiguous",
    "inherited_anchored",
    "min_focal_only_ogs_after_chromosome",
    "min_inherited_only_ogs_after_chromosome",
    "min_focal_only_ogs_after_species",
    "min_inherited_only_ogs_after_species",
)
TRUTH = (
    "truth_recent_ogs",
    "truth_ancient_ogs",
    "truth_mixed_ogs",
    "truth_single_ogs",
    "truth_independent_ogs",
    "perturbed_ogs",
    "no_candidate_ogs",
    "recent_as_focal_ogs",
    "ancient_as_inherited_ogs",
    "recent_as_inherited_ogs",
    "ancient_as_focal_ogs",
    "mixed_as_mixed_ogs",
)


def design(scenario, i, rng):
    """Choose the history first. Change only the observed topology for errors."""
    if scenario == "no_multiplication":
        truth = "single"
    elif scenario == "independent":
        truth = "independent"
    elif scenario == "mixed_ages":
        truth = ("recent", "ancient", "mixed")[i % 3]
    elif scenario in ("loss", "dispersed", "concentrated", "misplacement"):
        truth = "ancient" if i % 2 else "recent"
    elif scenario == "missing_outgroups":
        truth = "ancient" if i % 3 else "recent"
    else:
        truth = "ancient" if scenario in ("ancient_shared", "sister_loss") else "recent"

    topology = truth
    if scenario == "topology_errors":
        topology = rng.choice(("recent", "star", "pendant", "independent"))
    if scenario == "misplacement" and (i < 2 or rng.random() < 0.5):
        topology = "recent" if truth == "ancient" else "ancient"

    copies = dict.fromkeys("ABCD", 1 if truth == "single" else 2)
    copies["S"] = 2 if truth in ("ancient", "mixed") or scenario == "misplacement" else 1
    copies["O"] = 1
    if scenario == "loss":
        for sp in "ABCDS":
            if rng.random() < 0.4:
                copies[sp] = 1
    if scenario == "sister_loss":
        copies["S"] = 1
    if scenario in ("dispersed", "concentrated"):
        copies["C"] = 1
    if scenario == "missing_outgroups":
        copies["S" if i % 3 == 1 else "O"] = 0
    return truth, topology, copies


def newick(topology, genes, rng):
    def join(*nodes):
        children = [n for n in nodes if n]
        if len(children) < 2:
            return children[0] if children else ""
        rng.shuffle(children)
        return "(" + ",".join(children) + ")"

    # Random physical copy phase, including which lineage survives a loss.
    phases = {}
    for sp in SPECIES:
        pair = genes[sp] + [""] * (2 - len(genes[sp]))
        if sp in "ABCD" or len(genes[sp]) == 2:
            rng.shuffle(pair)
        phases[sp] = pair
    s1, s2 = phases["S"]
    o = phases["O"][0]

    def clade(k, extra=""):
        return join(join(phases["A"][k], phases["C"][k], extra), join(phases["B"][k], phases["D"][k]))

    if topology == "ancient":
        tree = join(join(clade(0), s1), join(clade(1), s2), o)
    elif topology == "mixed":
        # A and B retain a younger pair in one of the two older lineages.
        # C and D retain the older pair. Cross-combinations group by species.
        a, b, c, d = (phases[sp] for sp in "ABCD")
        younger = join(join(a[0], b[0]), join(a[1], b[1]))
        tree = join(join(join(younger, join(c[0], d[0])), s1), join(join(c[1], d[1]), s2), o)
    elif topology in ("independent", "single"):
        a, b, c, d = (join(*phases[sp]) for sp in "ABCD")
        tree = join(join(join(a, c), join(b, d)), s1, o)
    elif topology == "star":
        tree = join(*(g for sp in SPECIES for g in genes[sp]))
    elif topology == "pendant":
        tree = join(clade(0, o), clade(1), s1)
    else:
        tree = join(join(clade(0), clade(1)), join(s1, s2), o)
    return tree + ";"


def generate(root, scenario, rng):
    bed, raw = root / "bed", root / "anchors"
    bed.mkdir()
    raw.mkdir()
    groups = [("d.4", "AC"), ("d.9", "BD"), (FOCAL, "ABCD"), ("up", "ABCDS")]
    groups.extend((f"leaf_{sp}", sp) for sp in SPECIES)
    (root / "hierarchy_branches.tsv").write_text(
        "branch_id\tdescendant_taxa\n" + "".join(f"{key}\t{','.join(group)}\n" for key, group in groups),
        encoding="utf-8",
    )
    beds, anchors = defaultdict(list), defaultdict(list)
    truth = {}
    perturbed = 0
    with (
        (root / "MCL_Orthogroups.tsv").open("w", encoding="utf-8") as members,
        ZipFile(root / "trees.zip", "w", compression=ZIP_DEFLATED) as archive,
    ):
        members.write("Orthogroup\t" + "\t".join(SPECIES) + "\n")
        for i in range(SIZE):
            og = f"OG{i:04}"
            history, topology, copies = design(scenario, i, rng)
            truth[og] = history
            perturbed += history != topology
            genes = {s: [f"{s}_{i}_{k}" for k in range(copies[s])] for s in SPECIES}
            members.write(og + "\t" + "\t".join(", ".join(genes[s]) for s in SPECIES) + "\n")
            archive.writestr(f"trees/{og}_root.nwk", newick(topology, genes, rng))
            for sp in SPECIES:
                if len(genes[sp]) != 2 or (sp == "S" and rng.random() < 0.5):
                    continue
                x, y = genes[sp]
                anchors[sp].append(f"###\n{x}\t{y}\t1\n")
                for k, gene in enumerate(genes[sp]):
                    start = 10 * i + 3 * k
                    chrom = rng.randrange(8)
                    if scenario == "concentrated" and sp == "A":
                        chrom = 0
                    beds[sp].append(f"chr{chrom}\t{start}\t{start + 2}\t{gene}\n")
    if not anchors:
        # A valid cross-OG background link supplies zero intra-OG pairs.
        anchors["A"].append("###\nA_0_0\tA_1_0\t1\n")
        beds["A"].append("chr0\t0\t2\tA_0_0\nchr1\t0\t2\tA_1_0\n")
    for sp in anchors:
        (bed / f"{sp}.bed").write_text("".join(beds[sp]), encoding="utf-8")
        (raw / f"{sp}.anchors").write_text("".join(anchors[sp]), encoding="utf-8")
    return truth, perturbed


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return [r for r in csv.DictReader(stream, delimiter="\t") if r["branch_id"] == FOCAL]


def replicate(scenario, seed, number):
    # Match every random draw in the two chromosome layouts.
    stream = "dispersed" if scenario == "concentrated" else scenario
    rng = random.Random(f"{stream}/{seed}/{number}")
    with TemporaryDirectory() as temp:
        root = Path(temp)
        truth, perturbed = generate(root, scenario, rng)
        out = root / "scored"
        run(root, root / "anchors", root / "trees.zip", out)
        (branch,) = rows(out / "branches.tsv")
        families = rows(out / "families.tsv")
        result = Counter({k: int(branch[k]) for k in METRICS})
        result.update(f"truth_{history}_ogs" for history in truth.values())
        result["perturbed_ogs"] = perturbed
        result["no_candidate_ogs"] = len(truth) - len(families)
        for family in families:
            history = truth[family["og_id"]]
            observed = family["category"].removesuffix("_only")
            result[f"{history}_as_{observed}_ogs"] += 1
        return result


def benchmark(seed, replicates, out):
    if replicates < 1:
        raise ValueError("replicates must be positive")
    keys = METRICS + TRUTH
    with (
        new_output(out) as stage,
        (stage / "replicates.tsv").open("x", encoding="utf-8", newline="") as detail,
        (stage / "summary.tsv").open("x", encoding="utf-8", newline="") as summary,
    ):
        trials = csv.writer(detail, delimiter="\t", lineterminator="\n")
        totals = csv.writer(summary, delimiter="\t", lineterminator="\n")
        trials.writerow(("scenario", "seed", "replicate", *keys))
        totals.writerow(("scenario", "seed", "replicates", *keys))
        for scenario in SCENARIOS:
            counts = Counter()
            for number in range(1, replicates + 1):
                row = replicate(scenario, seed, number)
                trials.writerow((scenario, seed, number, *(row[k] for k in keys)))
                counts.update(row)
            totals.writerow((scenario, seed, replicates, *(counts[k] for k in keys)))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--replicates", type=int, required=True, help="positive number per scenario")
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates and pooled totals")
    args = parser.parse_args(argv)
    try:
        benchmark(args.seed, args.replicates, args.out)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
