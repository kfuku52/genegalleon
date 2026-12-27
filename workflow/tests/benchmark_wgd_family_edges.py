"""Compare family-edge observations with planted histories in generated file panels."""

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
    from wgd_family_edges import run
    from wgd_quartet_inputs import new_output
    from wgd_shared_quartets import write
finally:
    sys.path.pop(0)

SPECIES = "ABCDSTO"
FOCAL = "node@17"
SIZE = 24
SCENARIOS = (
    "full_retained",
    "missing_side_bed",
    "complementary_singletons",
    "single_other_copy",
    "younger_independent",
    "older_retained",
    "serial",
    "local_extra_copies",
    "missing_sister",
    "no_outgroup",
    "missing_both",
    "incomplete_trees",
    "multifurcation",
    "false_topology",
    "outgroup_control",
    "outgroup_systematic_loss",
    "stochastic_loss",
    "dispersed",
    "concentrated",
)
METRICS = (
    "families",
    "placed_ogs",
    "all_focal_ogs",
    "both_species_ogs",
    "both_anchors_ogs",
    "one_side_ogs",
    "complementary_ogs",
    "complementary_singletons_ogs",
    "multiple_ogs",
    "complete_families",
    "incomplete_families",
    "complete_ogs",
    "incomplete_ogs",
    "pairs",
    "placed_pairs",
    "events",
    "one_side_events",
    "single_pair_events",
    "missing_tree",
    "missing_copy",
    "missing_sister",
    "no_outgroup",
    "unresolved_split",
    "external_gene",
    "insufficient_daughters",
    "ambiguous",
    "min_placed_ogs_after_chromosome",
    "min_placed_ogs_after_species",
)
HISTORY = (
    "generated_ogs",
    "truth_focal_ogs",
    "truth_younger_ogs",
    "truth_older_ogs",
    "truth_focal_events",
    "perturbed_ogs",
    "no_candidate_ogs",
    "observed_both_outgroups_ogs",
    "missing_genes",
    "true_positive_ogs",
    "false_positive_ogs",
    "true_negative_ogs",
    "false_negative_ogs",
    "errors",
    "missed_without_candidate_ogs",
    "excess_events",
    "missed_events",
    "daughter_placed_ogs",
    "parent_placed_ogs",
)


def clade(k):
    return ((f"A{k}", f"C{k}"), (f"B{k}", f"D{k}"))


def leaves(node):
    if isinstance(node, str):
        yield node
    else:
        for child in node:
            yield from leaves(child)


def design(scenario, i, rng):
    """Plant a history before applying gene loss or observation errors."""
    history = "focal"
    if scenario in ("older_retained", "outgroup_control", "outgroup_systematic_loss"):
        history = "older"
    elif scenario == "younger_independent" or (scenario == "false_topology" and i % 2):
        history = "younger"
    elif scenario == "stochastic_loss":
        history = ("focal", "older", "younger")[i % 3]
    truth = int(history == "focal") + int(scenario == "serial")
    topology = history
    if scenario == "false_topology":
        topology = "younger" if history == "focal" else "focal"

    x, y = clade(1), clade(2)
    focal = x, y
    external = "S1", ("T1", "O1")
    links = [(sp + "1", sp + "2") for sp in "ABCD"]
    lost, missing = set(), set()
    if topology == "younger":
        focal = (x[0], y[0]), (x[1], y[1])
    elif topology == "older":
        focal = (x, "S1"), (y, "S2")
        external = "T1", "O1"
        if scenario.startswith("outgroup_"):
            # The surviving S3 belongs to an older, external-only paralog.
            external = "S3", ("T1", "O1")
            if scenario == "outgroup_systematic_loss":
                lost.update(("S1", "S2"))
    elif scenario == "serial":
        focal = (x, y), clade(3)
        links = [("A1", "A2"), ("C1", "C2"), ("B2", "B3"), ("D1", "D3")]
    elif scenario == "local_extra_copies":
        focal = (((("A1", "A3"), "C1"), x[1]), y), "A4"
        links.extend([("A3", "A2"), ("A1", "A3")])
    elif scenario == "complementary_singletons":
        lost.update(rng.choice((("B1", "D2"), ("B2", "D1"))))
    elif scenario == "single_other_copy":
        lost.update(("B1", "B2", "D1", "D2"))
        lost.remove(rng.choice(sorted(lost)))
    elif scenario in ("dispersed", "concentrated"):
        links = [("A1", "A2")]
    elif scenario == "incomplete_trees":
        # Full membership stays fixed. One in six trees is absent.
        missing.update(((), ("A1",), ("S1",), ("O1", "T1"), ("D1",), ("B1", "B2", "D1", "D2"))[i % 6])
    if scenario in ("missing_sister", "missing_both"):
        lost.add("S1")
    if scenario in ("no_outgroup", "missing_both"):
        lost.update(("T1", "O1"))
    if scenario == "stochastic_loss":
        for sp in "ABCD":
            if i == 0 or rng.random() < 0.45:
                lost.add(sp + rng.choice("12"))
    tree = (*focal, *external) if scenario == "multifurcation" else (focal, *external)
    omit = scenario == "incomplete_trees" and i % 6 == 0
    return (history, truth), tree, links, lost, missing, omit


def newick(node, ids, missing, rng):
    if isinstance(node, str):
        return "" if node in missing else ids.get(node, "")
    children = [newick(child, ids, missing, rng) for child in node]
    children = [child for child in children if child]
    rng.shuffle(children)
    if len(children) < 2:
        return "".join(children)
    return "(" + ",".join(children) + ")"


def generate(root, scenario, rng):
    bed, raw = root / "bed", root / "anchors"
    bed.mkdir()
    raw.mkdir()
    with (root / "hierarchy_branches.tsv").open("x", encoding="utf-8") as branches:
        write(branches, "branch_id", "descendant_taxa")
        for sp in SPECIES:
            write(branches, "tip_" + sp, sp)
        for key, taxa in (("a", "AC"), ("b", "BD"), (FOCAL, "ABCD"), ("parent", "ABCDS"), ("up", "ABCDST")):
            write(branches, key, ",".join(taxa))
    truth = {}
    beds, anchors = defaultdict(list), defaultdict(list)
    with (
        (root / "MCL_Orthogroups.tsv").open("x", encoding="utf-8") as members,
        ZipFile(root / "trees.zip", "x", compression=ZIP_DEFLATED) as archive,
    ):
        write(members, "Orthogroup", *SPECIES)
        for i in range(SIZE):
            og = f"OG{i:04}"
            truth[og], tree, links, lost, missing, omit = design(scenario, i, rng)
            retained = sorted(set(leaves(tree)) - lost)
            ids = {}
            cells = []
            for sp in SPECIES:
                copies = [g for g in retained if g[0] == sp]
                rng.shuffle(copies)
                for j, g in enumerate(copies):
                    ids[g] = f"{sp}_{i}_{j}"
                    chrom = rng.randrange(8)
                    if scenario == "concentrated" and sp == "A":
                        chrom = 0
                    start = 100 * i + 5 * j
                    beds[sp].append(f"chr{chrom}\t{start}\t{start + 2}\t{ids[g]}\n")
                cells.append(", ".join(ids[g] for g in copies))
            write(members, og, *cells)
            if not omit:
                archive.writestr(f"nested/{og}_root.nwk", newick(tree, ids, missing, rng) + ";")
            for x, y in links:
                if x in ids and y in ids:
                    anchors[x[0]].append(f"###\n{ids[x]}\t{ids[y]}\t1\n")
    for sp, rows in beds.items():
        if scenario != "missing_side_bed" or sp not in "BD":
            (bed / f"{sp}.bed").write_text("".join(rows), encoding="utf-8")
    for sp, rows in anchors.items():
        (raw / f"{sp}.anchors").write_text("".join(rows), encoding="utf-8")
    return truth


def read_rows(path):
    with path.open(encoding="utf-8") as stream:
        yield from csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)


def replicate(scenario, seed, number):
    stream = {"concentrated": "dispersed", "missing_side_bed": "full_retained"}.get(scenario, scenario)
    rng = random.Random(f"{stream}/{seed}/{number}")
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        truth = generate(root, scenario, rng)
        out = root / "observed"
        run(root, root / "anchors", root / "trees.zip", out)
        (branch,) = [r for r in read_rows(out / "branches.tsv") if r["branch_id"] == FOCAL]
        families = list(read_rows(out / "families.tsv"))
    result = Counter({k: int(branch[k]) for k in METRICS})
    for name, clades in (("daughter", {"a", "b"}), ("parent", {"parent"})):
        placed = {r["og_id"] for r in families if r["branch_id"] in clades and int(r["placed"])}
        result[f"{name}_placed_ogs"] = len(placed)
    observed = {r["og_id"]: r for r in families if r["branch_id"] == FOCAL}
    result["generated_ogs"] = len(truth)
    result["no_candidate_ogs"] = len(truth) - len(observed)
    if scenario in ("false_topology", "multifurcation"):
        result["perturbed_ogs"] = len(truth)
    for og, (history, planted) in truth.items():
        result[f"truth_{history}_ogs"] += 1
        result["truth_focal_events"] += planted
        family = observed.get(og)
        events = int(family["events"]) if family else 0
        if family:
            result["observed_both_outgroups_ogs"] += bool(family["sister_species"] and family["outside_species"])
            result["missing_genes"] += int(family["missing_gene_count"])
        elif planted:
            result["missed_without_candidate_ogs"] += 1
        correct = bool(events) == bool(planted)
        outcome = "positive" if events else "negative"
        result[f"{'true' if correct else 'false'}_{outcome}_ogs"] += 1
        result["errors"] += not correct
        result["excess_events"] += max(0, events - planted)
        result["missed_events"] += max(0, planted - events)
    return result


def benchmark(seed, replicates, out):
    if replicates < 1:
        raise ValueError("replicates must be positive")
    keys = METRICS + HISTORY
    with (
        new_output(out) as stage,
        (stage / "replicates.tsv").open("x", encoding="utf-8") as detail,
        (stage / "summary.tsv").open("x", encoding="utf-8") as summary,
    ):
        write(detail, "scenario", "seed", "replicate", *keys)
        write(summary, "scenario", "seed", "replicates", *keys)
        for scenario in SCENARIOS:
            totals = Counter()
            for number in range(1, replicates + 1):
                row = replicate(scenario, seed, number)
                totals.update(row)
                write(detail, scenario, seed, number, *(row[k] for k in keys))
            write(summary, scenario, seed, replicates, *(totals[k] for k in keys))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--replicates", type=int, required=True, help="positive number per scenario")
    parser.add_argument("--out", type=Path, required=True, help="new directory for trials and scenario totals")
    args = parser.parse_args(argv)
    try:
        benchmark(args.seed, args.replicates, args.out)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
