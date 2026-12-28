"""Measure natural 2x1 and masked 2x2 observations on generated file panels."""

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
    from wgd_shared_quartets import write
    from wgd_single_retention import run
finally:
    sys.path.pop(0)

SPECIES = "ABCDSO"
FOCAL = "split@17"
SIZE = 24
SCENARIOS = (
    "young",
    "older_p",
    "older_q",
    "independent",
    "discordant",
    "mixed_ages",
    "missing",
    "topology_errors",
    "systematic_loss",
    "masked_2x2",
)
BRANCH = (
    "families",
    "focal_only_ogs",
    "older_only_ogs",
    "mixed_ogs",
    "neither_ogs",
    "unanimous_focal_ogs",
    "unanimous_older_ogs",
    "pairs",
    "informative",
    "focal",
    "older",
    "p_with_s",
    "q_with_s",
    "same_species",
    "unresolved",
    "other",
    "ambiguous",
    "unavailable",
    "missing_tree",
    "missing_copy",
    "missing_sister",
    "no_outgroup",
    "exact_2x2",
    "projected",
    "projected_ogs",
)
HISTORIES = ("focal", "older", "independent", "mixed")
MEASURES = (
    *BRANCH,
    *(f"truth_{history}_ogs" for history in HISTORIES),
    "perturbed_ogs",
    "no_candidate_ogs",
    "missed_timing_ogs",
    "timing_error_ogs",
    "focal_as_older_ogs",
    "older_as_focal_ogs",
    "independent_as_timed_ogs",
    "mixed_as_mixed_ogs",
    "reference_focal",
    "reference_inherited",
    "reference_ambiguous",
    "reference_same_species",
    "masks",
    "mask_focal",
    "mask_older",
    "mask_ambiguous",
    "mask_same_species",
    "mask_timing_errors",
    "focal_from_focal",
    "older_from_inherited",
    "ambiguous_from_inherited",
    "older_from_ambiguous",
)


def design(scenario, i, rng):
    """Generate histories before choosing tree errors or incomplete sampling."""
    kind = scenario
    if scenario == "masked_2x2":
        kind = ("young", "older_p", "both_s", "independent")[i % 4]
    elif scenario == "missing":
        kind = "young"
    elif scenario == "discordant":
        kind = "both_s" if i % 2 == 0 else "split_o"
    elif scenario == "topology_errors":
        kind = "young" if i % 2 == 0 else "older_q"

    if kind == "young":
        truth = "focal"
    elif kind == "independent":
        truth = "independent"
    elif kind == "mixed_ages":
        truth = "mixed"
    else:
        truth = "older"

    observed = kind
    if scenario == "topology_errors":
        reverse = "older_p" if truth == "focal" else "young"
        observed = reverse if i < 2 else rng.choice((kind, reverse, "star", "independent", "polytomy"))
    return truth, observed, observed != kind


def family(scenario, i, rng):
    truth, shape, changed = design(scenario, i, rng)
    a, c, b, d = rng.choice(("ACBD", "BDAC"))
    masked = scenario == "masked_2x2"
    loss = i % 8 if scenario == "missing" else -1
    copies = {a: 2, c: 2, b: 1, d: 1, "S": 1, "O": 1}
    if masked:
        copies[b] = copies[d] = 2
    if shape == "both_s":
        copies["S"] = 2
    if shape == "split_o":
        copies["O"] = 2
    if loss == 5:
        copies[b] = copies[d] = 0
    if loss == 7:
        copies[a] = copies[c] = 3
    genes = {sp: [f"u{i}_{sp}{k}" for k in range(n)] for sp, n in copies.items()}

    # Physical order and copy lineage are independent. Missing leaves below
    # affect the observed tree only, never the full membership table.
    phase = {}
    for sp, members in genes.items():
        pair = members[:2]
        rng.shuffle(pair)
        phase[sp] = pair + [""] * (2 - len(pair))
    if loss == 0:
        phase["S"][0] = ""
    elif loss == 1:
        phase["O"][0] = ""
    elif loss == 2:
        phase[b][0] = phase[d][0] = ""
    elif loss == 4:
        phase[a][1] = ""
    elif loss == 6:
        phase[a][1] = phase[c][1] = ""

    def join(*parts):
        nodes = [p for p in parts if p]
        rng.shuffle(nodes)
        if len(nodes) < 2:
            return nodes[0] if nodes else ""
        return "(" + ",".join(nodes) + ")"

    x, y = phase[a]
    u, v = phase[c]
    z, w = phase[b]
    r, t = phase[d]
    s, s2 = phase["S"]
    o, o2 = phase["O"]
    p = join(join(x, u), join(z, r))
    q = join(join(y, v), join(w, t))
    if shape == "young":
        body = join(join(p, q), s, o)
    elif shape == "older_p":
        body = join(join(p, s), q, o)
    elif shape == "older_q":
        body = join(p, join(q, s), o)
    elif shape == "both_s":
        body = join(join(p, s), join(q, s2), o)
    elif shape == "split_o":
        body = join(join(p, o), join(q, o2), s)
    elif shape == "independent":
        body = join(join(join(x, y), join(u, v)), join(join(z, w), join(r, t)), s, o)
    elif shape == "mixed_ages":
        # One lineage duplicates again after S. Species a retains this
        # younger pair, c retains one younger gene and the older copy v.
        younger = join(join(join(x, u), z), join(y, r))
        body = join(join(younger, s), v, o)
    elif shape == "systematic_loss":
        # Of two pre-O lineages, only one survives in S and O. Only the
        # other survives in F and it duplicated before S diverged.
        body = join(join(p, q), join(s, o))
    elif shape == "star":
        body = join(*(g for pair in phase.values() for g in pair))
    elif shape == "polytomy":
        body = join(p, q, s, o)
    else:
        raise ValueError(shape)
    return truth, changed, genes, None if loss == 3 else body + ";"


def generate(root, scenario, rng):
    bed, raw = root / "bed", root / "anchors"
    bed.mkdir()
    raw.mkdir()
    clades = [("l", "AC"), ("r", "BD"), (FOCAL, "ABCD"), ("parent", "ABCDS")]
    with (root / "hierarchy_branches.tsv").open("w", encoding="utf-8") as stream:
        write(stream, "branch_id", "descendant_taxa")
        for branch, group in clades:
            write(stream, branch, ",".join(group))
        for sp in SPECIES:
            write(stream, "leaf-" + sp, sp)
    truth = {}
    perturbed = 0
    beds, anchors = defaultdict(list), defaultdict(list)
    with (
        (root / "MCL_Orthogroups.tsv").open("w", encoding="utf-8") as stream,
        ZipFile(root / "trees.zip", "w", compression=ZIP_DEFLATED) as archive,
    ):
        write(stream, "Orthogroup", *SPECIES)
        for i in range(SIZE):
            og = f"OG{i:04}"
            truth[og], changed, genes, tree = family(scenario, i, rng)
            perturbed += changed
            write(stream, og, *(", ".join(genes[sp]) for sp in SPECIES))
            if tree:
                archive.writestr(f"trees/{og}_root.nwk", tree)
            for sp in "ABCD":
                if len(genes[sp]) < 2:
                    continue
                x, y = genes[sp][:2]
                anchors[sp].append(f"###\n{y} {x} 1\n")
                for k, g in enumerate((x, y)):
                    start = i * 10 + k * 4
                    chrom = rng.randrange(6)
                    beds[sp].append(f"chr{chrom}\t{start}\t{start + 2}\t{g}\n")
    for sp in anchors:
        (bed / f"{sp}.bed").write_text("".join(beds[sp]), encoding="utf-8")
        (raw / f"{sp}.anchors").write_text("".join(anchors[sp]), encoding="utf-8")
    return truth, perturbed


def rows(out, name):
    with (out / f"{name}.tsv").open(encoding="utf-8") as stream:
        return [r for r in csv.DictReader(stream, delimiter="\t") if r["branch_id"] == FOCAL]


def replicate(scenario, seed, number):
    rng = random.Random(f"{seed}/{scenario}/{number}")
    with TemporaryDirectory() as temp:
        root = Path(temp)
        truth, perturbed = generate(root, scenario, rng)
        out = root / "results"
        run(root, root / "anchors", root / "trees.zip", out)
        (branch,) = rows(out, "branches")
        result = Counter({k: int(branch[k]) for k in BRANCH})
        result["perturbed_ogs"] = perturbed
        result.update(f"truth_{kind}_ogs" for kind in truth.values())
        observations = {f["og_id"]: f["category"].removesuffix("_only") for f in rows(out, "families")}
        if scenario != "masked_2x2":
            for og, kind in truth.items():
                category = observations.get(og, "absent")
                result["no_candidate_ogs"] += category == "absent"
                if category in ("absent", "neither"):
                    result["missed_timing_ogs"] += kind != "independent"
                else:
                    result["timing_error_ogs"] += kind != category
                    if kind == "independent":
                        result["independent_as_timed_ogs"] += 1
                    else:
                        result[f"{kind}_as_{category}_ogs"] += 1
        for row in rows(out, "projected"):
            ref = row["quartet_state"]
            result[f"reference_{ref}"] += 1
            for tip in ("a1", "a2", "b1", "b2"):
                state = row[f"hide_{tip}_state"]
                result["masks"] += 1
                result[f"mask_{state}"] += 1
                result[f"{state}_from_{ref}"] += 1
                if state in ("focal", "older"):
                    result["mask_timing_errors"] += state != truth[row["og_id"]]
        return result


def benchmark(seed, replicates, out):
    if replicates < 1:
        raise ValueError("replicates must be positive")
    with (
        new_output(out) as stage,
        (stage / "replicates.tsv").open("x", encoding="utf-8") as detail,
        (stage / "summary.tsv").open("x", encoding="utf-8") as summary,
    ):
        write(detail, "scenario", "seed", "replicate", *MEASURES)
        write(summary, "scenario", "seed", "replicates", *MEASURES)
        for scenario in SCENARIOS:
            counts = Counter()
            for number in range(1, replicates + 1):
                row = replicate(scenario, seed, number)
                write(detail, scenario, seed, number, *(row[k] for k in MEASURES))
                counts.update(row)
            write(summary, scenario, seed, replicates, *(counts[k] for k in MEASURES))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--replicates", type=int, required=True, help="positive number per scenario")
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicate and summary TSVs")
    try:
        benchmark(**vars(parser.parse_args(argv)))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
