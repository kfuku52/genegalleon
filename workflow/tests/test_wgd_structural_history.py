"""Boundary, leakage, matching and likelihood checks for the standalone reader."""

import csv
import json
import os
import subprocess
import sys
from itertools import islice, permutations
from pathlib import Path
from types import SimpleNamespace

import pytest

TESTS = Path(__file__).resolve().parent
SCRIPT = TESTS.parent / "support" / "wgd_structural_history.py"
sys.path.insert(0, str(TESTS))
import benchmark_wgd_structural_history as bench  # noqa: E402

history = bench.history
multi = history.multi
mixture = sys.modules["wgd_region_mixture"]


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert all(None not in r and None not in r.values() for r in rows)
    return rows


def cli(panel, dest, count=39, salt="0"):
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--panel",
            str(panel),
            "--out",
            str(dest),
            "--seed",
            "17",
            "--permutations",
            str(count),
        ],
        capture_output=True,
        text=True,
        env=dict(os.environ, PYTHONHASHSEED=salt),
    )


def run(panel, dest):
    rows = history.run(SimpleNamespace(panel=panel, out=dest, seed=17, permutations=39))
    return {r["branch_id"]: r for r in rows}


def test_cli_deterministic_and_labels_are_annotations(tmp_path):
    p = tmp_path / "panel"
    bench.generate(p, "after", 17, 6)
    a, b = tmp_path / "first", tmp_path / "next"
    for dest, salt in ((a, "10"), (b, "777")):
        result = cli(p, dest, salt=salt)
        assert result.returncode == 0, result.stderr
    names = {"branches.tsv", "regions.tsv", "junctions.tsv", "matching.tsv"}
    assert {f.name for f in a.iterdir()} == names
    for name in names:
        assert (a / name).read_bytes() == (b / name).read_bytes()
        assert read(a / name)
    rows = read(a / "branches.tsv")
    assert [r["branch_id"] for r in rows] == [r["branch_id"] for r in read(p / "hierarchy_branches.tsv")]
    assert sum(r["status"] == "terminal" for r in rows) == 6
    assert rows[0]["timing"] == "after_multiplication"
    assert rows[0]["baseline_assessment"] == "unused"
    assert cli(p, b).returncode == 2
    assert (a / "branches.tsv").read_bytes() == (b / "branches.tsv").read_bytes()
    hierarchy = p / "hierarchy_branches.tsv"
    hierarchy.write_text(hierarchy.read_text().replace("unused", "relabelled"))
    c = tmp_path / "relabelled"
    run(p, c)
    for name in names:
        assert (a / name).read_text().replace("unused", "relabelled") == (c / name).read_text()


@pytest.mark.parametrize("n", ["0", "-1", "1.5"])
def test_invalid_permutations(tmp_path, n):
    dest = tmp_path / "result"
    result = cli(tmp_path, dest, n)
    assert result.returncode == 2 and "permutations" in result.stderr
    assert not dest.exists()


@pytest.mark.parametrize(
    "name,column,value,message",
    [
        ("branches", "outgroup", "a0", "invalid outgroup"),
        ("branches", "shuffle_seed", "83", "shuffled"),
        ("branches", "daughter_b", "a", "inconsistent daughters"),
        ("regions", "intervals", "{}", "intervals array"),
        ("regions", "intervals", "[[1]]", "invalid interval"),
        ("regions", "start", "-1", "reference interval"),
        ("linkage", "region_id", "nothing", "orphan"),
        ("linkage", "gene_id", "renamed", "inconsistent link"),
        ("linkage", "copy_id", "chr0:0-7", "inconsistent link"),
        ("linkage", "role", "test", "inconsistent link"),
        ("hierarchy_branches", "descendant_taxa", "outside", "unknown taxon"),
    ],
)
def test_invalid_join_fails_before_output(tmp_path, name, column, value, message):
    p, dest = tmp_path / "panel", tmp_path / "result"
    bench.generate(p, "shared", 17, 2)
    file = p / (name + ".tsv")
    rows = file.read_text().splitlines()
    header, row = [line.split("\t") for line in rows[:2]]
    index = header.index(column)
    assert row[index] != value
    row[index] = value
    rows[1] = "\t".join(row)
    file.write_text("\n".join(rows) + "\n")
    with pytest.raises(ValueError, match=message):
        run(p, dest)
    assert not dest.exists()


def test_missing_producer_and_missing_bed(tmp_path):
    p = tmp_path / "panel"
    bench.generate(p, "shared", 17, 2)
    for name in ("branches", "regions", "linkage"):
        file = p / (name + ".tsv")
        file.write_text("".join(line for line in file.read_text().splitlines(True) if not line.startswith("a\t")))
    (p / "bed" / "b0.bed").rename(p / "absent")
    results = run(p, tmp_path / "output")
    assert results["a"]["status"] == "missing_producer"
    assert results["target"]["status"] == "missing_bed"
    assert results["b"]["status"] == "missing_daughter"
    assert results["b0"]["status"] == "terminal"


def produce(p, new):
    bench.producer.main(
        [
            "--branches",
            str(p / "hierarchy_branches.tsv"),
            "--members",
            str(p / "MCL_Orthogroups.tsv"),
            "--bed-dir",
            str(p / "bed"),
            "--out",
            str(new),
        ]
    )
    for file in new.iterdir():
        file.replace(p / file.name)


def test_run_anchors_and_interval_membership(tmp_path):
    p = tmp_path / "panel"
    bed = p / "bed"
    bed.mkdir(parents=True)
    (p / "hierarchy_branches.tsv").write_text("branch_id\tdescendant_taxa\nab\ta,b\na\ta\nb\tb\n")
    a, held, b, _, c, _, d, _, gap = islice(bench.markers(), 9)
    spacers = [f"g{i}" for i in range(9)]
    with (p / "MCL_Orthogroups.tsv").open("w") as f:
        bench.producer.write(f, "Orthogroup", "a", "b", "ref")
        for og, gene in zip((a, b, c, d), "ABCD", strict=True):
            bench.producer.write(f, og, gene, gene, gene)
        bench.producer.write(f, held, "T1,T2", "T", "T")
        bench.producer.write(f, gap, ",".join(spacers), "", "")
    for species in ("ref", "b"):
        with (bed / f"{species}.bed").open("w") as f:
            for i, gene in enumerate("ABCTD"):
                bench.producer.write(f, "chr", i, i + 1, gene)
    # C spans the nine intervening training genes, so D is inside the
    # interval but outside the run. Both held-out genes count as one hit.
    with (bed / "a.bed").open("w") as f:
        for i, gene in enumerate(["A", "B", "C", *spacers, "D", "T1", "T2"]):
            bench.producer.write(f, "chr", i, 15 if gene == "C" else i + 1, gene)
    produce(p, tmp_path / "producer")
    regions = p / "regions.tsv"
    raw_intervals = read(regions)[0]["intervals"]
    intervals = json.loads(raw_intervals)
    assert intervals[0] == ["a", "chr:0-15", 3, 1]
    run(p, tmp_path / "valid")
    match = next(r for r in read(tmp_path / "valid" / "matching.tsv") if r["species"] == "a")
    assert set(match["train_ogs"].split(",")) == {a, b, c, d}
    assert match["test_ogs"] == held

    original = regions.read_text()
    for anchors, hits in ((4, 1), (3, 2)):
        intervals[0][2:] = [anchors, hits]
        regions.write_text(original.replace(raw_intervals, json.dumps(intervals)))
        with pytest.raises(ValueError, match="inconsistent anchor or hit count"):
            run(p, tmp_path / "invalid")

    regions.write_text(original)
    linkage = p / "linkage.tsv"
    links = linkage.read_text()
    for og, gene, role in ((d, "D", "train"), (held, "T2", "test")):
        link = f"ab\t1\ta\tchr:0-15\t{og}\t{gene}\t{role}\n"
        linkage.write_text(links.replace(link, ""))
        with pytest.raises(ValueError, match="missing or inconsistent link"):
            run(p, tmp_path / "invalid")


def test_copy_reassignment_on_nested_branches(tmp_path):
    p, first, second = tmp_path / "panel", tmp_path / "one", tmp_path / "two"
    bench.generate(p, "independent", 17, 4)
    before = run(p, first)
    # Swap all test copies of one species at the physical BED level, then
    # regenerate *all* producer projections, including overlapping clades.
    bed = p / "bed" / "b1.bed"
    entries = []
    for line in bed.read_text().splitlines():
        chrom, start, end, gene = line.split("\t")
        if not bench.producer.is_train(gene.split("_")[1]):
            prefix, c = chrom.split(".")
            chrom = f"{prefix}.{1 - int(c)}"
        entries.append((chrom, int(start), int(end), gene))
    with bed.open("w") as f:
        for entry in sorted(entries):
            bench.producer.write(f, *entry)
    produce(p, tmp_path / "regenerated")
    after = run(p, second)

    def discovery(directory):
        return [{k: v for k, v in r.items() if k != "test_ogs"} for r in read(directory / "matching.tsv")]

    assert discovery(first) == discovery(second)
    assert before["b"]["phase_score"] > 0 > after["b"]["phase_score"]
    assert before["target"]["phase_score"] != after["target"]["phase_score"]
    assert before["a"]["phase_score"] == after["a"]["phase_score"]
    assert (first / "junctions.tsv").read_bytes() == (second / "junctions.tsv").read_bytes()
    for b, result in after.items():
        if result["robust_p"] is not None:
            tests = sum(r["robust_p"] is not None for r in after.values())
            assert result["panel_p"] == min(1, tests * result["robust_p"])


def test_partial_assignment_and_ties():
    matrix = [[1, 2, 0], [2, 5, 3], [-1, -3, -2], [4, 0, 0]]
    score, pairs = multi.assignment(matrix)
    padded = [row + [0] * 4 for row in matrix]
    assert score == max(sum(padded[i][j] for i, j in enumerate(order)) for order in permutations(range(7), 4))
    assert 2 not in pairs and len(set(pairs.values())) == len(pairs)
    assert all(gap == 0 for _, _, gap in multi.margins([[1, 1], [1, 1]]))


def test_cycle_consistency_partial_triplication_and_unique_og_votes():
    order = {str(i): i for i in range(24)}
    blocks = []
    # One extra copy, one missing phase, and locally permuted identifiers.
    for s, labels in enumerate(("201", "1203", "02", "012")):
        for i, label in enumerate(labels):
            anchors = {str(j) for j in range(24) if j % 4 == int(label)}
            blocks.append(multi.Block(str(s), s // 2, str(i), str(i), 0, 100, anchors, {"T" + label}))
    match = multi.match(blocks, order)
    assert len(match.grid) == 3
    assert match.ogs == ["T0", "T1", "T2"]
    assert all("T3" not in x.test for x in match.used)
    assert len({(x.species, i) for x, i in match.ids.items()}) == len(blocks)
    for x in match.used:
        for y in match.used:
            assert (match.used[x] == match.used[y]) == (x.test == y.test)
    # Identical multi-copy retention contains no contrast, even with perfect synteny.
    for block in blocks:
        block.test = {"universal"}
    assert multi.match(blocks, order).ogs == []


def test_conditional_likelihood_uncertainty_and_linked_permutations():
    assert mixture.fit([]) == mixture.fit([1, 1]) == (None, 0)
    assert mixture.interval([1], None, 0) == (0, 1)
    f, ll = mixture.fit([2, 0.5])
    assert f == pytest.approx(0.5) and ll > 0
    low, high = mixture.interval([2, 0.5] * 100, f, ll * 100)
    assert 0 < low < f < high < 1
    scores = [-2, -1, -1, 0, 2]
    ratios = mixture.tilt(scores, 1)
    assert sum(ratios[s] for s in scores) == pytest.approx(len(scores))
    assert ratios[2] > mixture.tilt(scores, 0.1)[2] > 1
    cal = mixture.Calibration(19, "x", 99)
    match = SimpleNamespace(grid=[[1, -1], [-1, 1]], ogs=["x", "y"], quality=1)
    a, b = cal.add("c", match), cal.add("c", match)
    assert a.p == 0.5 and a.null == b.null and set(a.null) == {-2, 2}
    assert cal.summary()["robust_p"] == 1
    assert cal.summary()["bootstrap_low"] is None
    c = cal.add("other", match)
    assert c.null != a.null
    assert cal.summary()["bootstrap_low"] == 1
    match.grid = [[0, 0], [0, 0]]
    assert cal.add("c", match) is None


def test_exact_three_copy_null_and_observability():
    match = SimpleNamespace(grid=[[2, -1, -1], [-1, 2, -1], [-1, -1, 2]], quality=1, ogs=["test"])
    cal = mixture.Calibration(17, "clade", 19)
    result = cal.add("chrom", match)
    assert result.p == pytest.approx(1 / 6)
    assert set(result.null) <= {-3, 0, 6}
    anchors = [set("abc"), set("def")]
    blocks = [
        multi.Block(s, side, str(i), str(i), 0, 100, markers, {str(i)})
        for side, s in enumerate(("a", "b"))
        for i, markers in enumerate(anchors)
    ]
    order = {k: i for i, k in enumerate("abcdef")}
    # Span both homologs with independent co-retained markers.
    for x in blocks:
        x.train = x.train | set("gh")
    order.update(g=6, h=7)
    assert multi.match(blocks, order, (1, 1)).quality == 1
    assert multi.match(blocks, order, (2, 2)).quality == 0.5
