"""Generate temporary panels with planted quartet histories and measure the file diagnostic."""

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
    from wgd_quartet_origins import run
finally:
    sys.path.pop(0)


SPECIES = "ABCDSTUO"
SIZE = 24
FOCAL = "node@17"
LEVELS = {FOCAL: "local", "g.33": "parent", "before-7": "two_level", "edge:2": "deep"}
GROUPS = {"d.4": "AC", "d.9": "BD", **{key: SPECIES[: 4 + i] for i, key in enumerate(LEVELS)}}
SCENARIOS = (
    "local",
    "parent",
    "two_level",
    "gap",
    "deeper_unplaced",
    "sequence_only",
    "mixed",
    "two_older",
    "independent",
    "loss",
    "conflict",
    "topology_errors",
    "misplacement",
    "concentrated",
)
METRICS = (
    "families",
    "local_only_ogs",
    "older_only_ogs",
    "mixed_ogs",
    "unresolved_ogs",
    "continuous_only_ogs",
    "direct_parent_ogs",
    "gapped_only_ogs",
    "unanimous_local_ogs",
    "unanimous_older_ogs",
    "min_local_only_ogs_after_chromosome",
    "min_older_only_ogs_after_chromosome",
    "min_continuous_only_ogs_after_chromosome",
    "min_direct_parent_ogs_after_chromosome",
    "quartets",
    "cross",
    "same_species",
    "unresolved",
    "focal",
    "inherited",
    "inherited_anchored",
    "local",
    "older",
    "unassigned",
    "inherited_unplaced",
    "conflict",
    "sequence_only",
    "continuous",
    "gapped",
)
HISTORIES = (*LEVELS.values(), "mixed", "independent")
TRUTH = (
    *(f"truth_{k}_ogs" for k in HISTORIES),
    "no_candidate_ogs",
    "lost_copies",
    "withheld_links",
    "perturbed_ogs",
    "wrong_origin_ogs",
    *(f"{k}_as_{k}_ogs" for k in (*LEVELS.values(), "mixed")),
    *(f"{k}_as_unresolved_ogs" for k in HISTORIES),
    "local_as_parent_ogs",
    "parent_as_local_ogs",
    "parent_as_two_level_ogs",
    "two_level_as_parent_ogs",
)


def design(scenario, i, rng):
    """Choose planted timing before changing retention, anchors or topology."""
    history = {
        "gap": "two_level",
        "deeper_unplaced": "deep",
        "sequence_only": "parent",
        "two_older": "mixed",
        "conflict": "two_level",
        "topology_errors": "local",
        "concentrated": "parent",
    }.get(scenario, scenario)
    if scenario == "loss":
        history = ("local", "parent", "two_level")[i % 3]
    if scenario == "misplacement":
        history = ("local", "parent", "parent", "two_level")[i % 4]
    topology = history
    if scenario in ("conflict", "two_older"):
        topology = scenario
    if scenario == "topology_errors":
        choices = ("star", "pendant", "independent", "local")
        topology = choices[i] if i < len(choices) else rng.choice(choices)
    if scenario == "misplacement":
        topology = ("parent", "local", "two_level", "parent")[i % 4]

    # Unrelated sister duplications keep the leaf inventory fixed when
    # moving copies between an internal arm and an external sister clade.
    depth = {"parent": 1, "two_level": 2, "deep": 3, "mixed": 1}.get(history, 0)
    if scenario in ("misplacement", "two_older"):
        depth = 2
    copies = {s: 2 if s in SPECIES[: 4 + depth] else 1 for s in SPECIES}
    losses = 0
    if scenario == "loss":
        for sp, n in copies.items():
            if n == 2 and ((i == 0 and sp in "AC") or (i >= 3 and rng.random() < 0.4)):
                copies[sp] = 1
                losses += 1
    return history, topology, copies, losses


def newick(topology, genes, rng):
    def join(*children):
        nodes = [n for n in children if n]
        if len(nodes) < 2:
            return nodes[0] if nodes else ""
        rng.shuffle(nodes)
        return "(" + ",".join(nodes) + ")"

    phase = {}
    for sp, tips in genes.items():
        pair = tips + [""] * (2 - len(tips))
        rng.shuffle(pair)
        phase[sp] = pair

    def external(species):
        return join(*(join(*phase[s]) for s in species))

    def arm(i, sisters=""):
        node = join(join(phase["A"][i], phase["C"][i]), join(phase["B"][i], phase["D"][i]))
        for sp in sisters:
            node = join(node, phase[sp][i])
        return node

    a, b, c, d, s, t = (phase[sp] for sp in "ABCDST")
    if topology in ("mixed", "two_older"):
        # The A/B pair is nested inside one lineage of the C/D split.
        # In the second history it is also shared with S.
        if topology == "mixed":
            young = join(join(a[0], b[0]), join(a[1], b[1]))
            old, outside = s, "TUO"
        else:
            young = join(join(a[0], b[0], s[0]), join(a[1], b[1], s[1]))
            old, outside = t, "UO"
        tree = join(join(young, join(c[0], d[0]), old[0]), join(join(c[1], d[1]), old[1]), external(outside))
    elif topology == "independent":
        tree = join(external("ABCD"), external("STUO"))
    elif topology == "star":
        tree = join(*(g for tips in genes.values() for g in tips))
    elif topology == "pendant":
        tree = join(join(arm(0), *genes["O"]), arm(1), external("STU"))
    elif topology == "conflict":
        tree = join(join(join(arm(0), s[0]), s[1]), join(join(arm(1), t[0]), t[1]), external("UO"))
    else:
        depth = tuple(LEVELS.values()).index(topology)
        sisters = "STU"[:depth]
        tree = join(arm(0, sisters), arm(1, sisters), external("STUO"[depth:]))
    return tree + ";"


def generate(root, scenario, rng):
    bed, raw = root / "bed", root / "anchors"
    bed.mkdir()
    raw.mkdir()
    groups = {**GROUPS, **{f"leaf_{sp}": sp for sp in SPECIES}}
    (root / "hierarchy_branches.tsv").write_text(
        "branch_id\tdescendant_taxa\n" + "".join(f"{key}\t{','.join(g)}\n" for key, g in groups.items()),
        encoding="utf-8",
    )
    beds, blocks = defaultdict(list), defaultdict(list)
    truth, effects = {}, Counter()
    with (
        (root / "MCL_Orthogroups.tsv").open("w", encoding="utf-8") as members,
        ZipFile(root / "trees.zip", "w", compression=ZIP_DEFLATED) as archive,
    ):
        members.write("Orthogroup\t" + "\t".join(SPECIES) + "\n")
        for i in range(SIZE):
            og = f"OG{i:04}"
            history, topology, copies, losses = design(scenario, i, rng)
            truth[og] = history
            effects["lost_copies"] += losses
            effects["perturbed_ogs"] += topology != history and topology != "two_older"
            genes = {s: [f"{s}_{i}_{k}" for k in range(copies[s])] for s in SPECIES}
            members.write(og + "\t" + "\t".join(", ".join(genes[s]) for s in SPECIES) + "\n")
            archive.writestr(f"trees/{og}_root.nwk", newick(topology, genes, rng))
            for sp, pair in genes.items():
                if len(pair) < 2:
                    continue
                for k, gene in enumerate(pair):
                    chrom = rng.randrange(8)
                    if scenario == "concentrated" and sp == "S":
                        chrom = 0
                    start = 10 * i + 3 * k
                    beds[sp].append(f"chr{chrom}\t{start}\t{start + 2}\t{gene}\n")
                if scenario in ("gap", "sequence_only") and sp == "S":
                    effects["withheld_links"] += 1
                else:
                    blocks[sp].append(f"###\n{pair[0]}\t{pair[1]}\t1\n")
    for sp in beds:
        (bed / f"{sp}.bed").write_text("".join(beds[sp]), encoding="utf-8")
        (raw / f"{sp}.anchors").write_text("".join(blocks[sp]), encoding="utf-8")
    return truth, effects


def focal_rows(path):
    with path.open(encoding="utf-8") as stream:
        return [r for r in csv.DictReader(stream, delimiter="\t") if r["branch_id"] == FOCAL]


def replicate(scenario, seed, number):
    # Paired comparisons consume the same draws for trees and physical layout.
    stream = {"gap": "two_level", "sequence_only": "parent", "concentrated": "parent"}.get(scenario, scenario)
    rng = random.Random(f"{stream}/{seed}/{number}")
    with TemporaryDirectory() as temp:
        root = Path(temp)
        truth, counts = generate(root, scenario, rng)
        out = root / "result"
        run(root, root / "anchors", root / "trees.zip", out)
        (branch,) = focal_rows(out / "branches.tsv")
        families = focal_rows(out / "families.tsv")
        counts.update({k: int(branch[k]) for k in METRICS})
        counts.update(f"truth_{history}_ogs" for history in truth.values())
        counts["no_candidate_ogs"] = len(truth) - len(families)
        for family in families:
            history = truth[family["og_id"]]
            origin = family["origin_branch_id"]
            observed = LEVELS[origin] if origin else family["category"]
            counts[f"{history}_as_{observed}_ogs"] += 1
            if origin and observed != history:
                counts["wrong_origin_ogs"] += 1
        return counts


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
    parser.add_argument("--replicates", type=int, required=True, help="positive count per scenario")
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates and pooled counts")
    args = parser.parse_args(argv)
    try:
        benchmark(args.seed, args.replicates, args.out)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
