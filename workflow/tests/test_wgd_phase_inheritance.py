"""Regression, leakage and identifiability checks for the standalone sister test."""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

TESTS = Path(__file__).resolve().parent
ROOT = TESTS.parents[1]
SCRIPT = ROOT / "workflow/support/wgd_phase_inheritance.py"
BENCH = TESTS / "benchmark_wgd_phase_inheritance.py"
sys.path.insert(0, str(TESTS))
import benchmark_wgd_phase_inheritance as bench  # noqa: E402

diag = bench.diagnostic
stats = diag.contrasts
multi = diag.history.multi


def read(path):
    with path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        assert len(reader.fieldnames) == len(set(reader.fieldnames))
    assert all(None not in row and None not in row.values() for row in rows)
    return rows


def cli(tmp, script, *args, salt=0):
    return subprocess.run(
        [sys.executable, script, *map(str, args)],
        cwd=tmp,
        env=dict(os.environ, PYTHONHASHSEED=str(salt)),
        capture_output=True,
        text=True,
    )


def run(panel, out, draws=39):
    return diag.run(SimpleNamespace(panel=panel, out=out, seed=17, permutations=draws))


def test_cli_reproduces_frozen_history_and_ignores_labels(tmp_path):
    panel = tmp_path / "panel"
    bench.generate(panel, "nested_both", 17, 8)
    old = diag.history.run(SimpleNamespace(panel=panel, out=tmp_path / "old", seed=17, permutations=99))
    first, second = tmp_path / "first", tmp_path / "second"
    for out, salt in ((first, 13), (second, 480)):
        if out == second:
            hierarchy = panel / "hierarchy_branches.tsv"
            header, *rows = hierarchy.read_text().splitlines()
            with hierarchy.open("w") as f:
                bench.producer.write(f, header, "assessment", "primary_assessment")
                for row in rows:
                    bench.producer.write(f, row, "ignore", "unrelated")
        result = cli(tmp_path, SCRIPT, "--panel", panel, "--out", out, "--seed", 17, "--permutations", 99, salt=salt)
        assert result.returncode == 0, result.stderr
    assert {p.name for p in first.iterdir()} == {"branches.tsv", "regions.tsv"}
    assert cli(tmp_path, SCRIPT, "--panel", panel, "--out", second).returncode == 2
    for path in first.iterdir():
        assert path.read_bytes() == (second / path.name).read_bytes()
    rows = read(first / "branches.tsv")
    assert [r["branch_id"] for r in rows] == [r["branch_id"] for r in read(panel / "hierarchy_branches.tsv")]
    for row, prev in zip(rows, old, strict=True):
        for name in ("branch_id", "status", "daughter_a", "daughter_b", "outgroup", "phase_ogs", "phase_score"):
            assert row[name] == str(prev[name])
        for new, key in (("phase_p", "robust_p"), ("phase_panel_p", "panel_p")):
            assert row[new] == ("NA" if prev[key] is None else str(prev[key]))
        assert row["phase_concentrated"] == str(prev["concentrated"])
    assert rows[0]["sister_id"] == "tip_r" and rows[0]["sister_reason"] == "reference_only_sister"
    assert rows[1]["parent_id"] == "stem" and rows[1]["sister_taxon"] == "s"
    regions = read(first / "regions.tsv")
    for r, src in zip(regions, read(panel / "regions.tsv"), strict=True):
        assert all(r[k] == src[k] for k in ("branch_id", "region_id", "chrom", "start", "end", "outgroup"))
    for test in diag.CLAIMS:
        ogs = [g for r in regions if r["branch_id"] == "focal" for g in r[test + "_ogs"].split(",") if g]
        assert len(ogs) == len(set(ogs)) == int(rows[1][test + "_ogs"])
        assert all(not bench.producer.is_train(g) for g in ogs)


def swap_test_copies(panel, species):
    bed = panel / "bed" / f"{species}.bed"
    rows = []
    for line in bed.read_text().splitlines():
        chrom, start, end, gene = line.split("\t")
        og = "_".join(gene.split("_")[1:3])
        if not bench.producer.is_train(og):
            base, copy = chrom.split(".")
            chrom = f"{base}.{1 - int(copy)}"
        rows.append((chrom, int(start), int(end), gene))
    with bed.open("w") as out:
        for row in sorted(rows):
            bench.producer.write(out, *row)
    bench.produce(panel)


@pytest.mark.parametrize("species", ["s", "b"])
def test_heldout_changes_cannot_refit(panel_path, species):
    panel, first, second = panel_path, panel_path / "before", panel_path / "after"
    before = run(panel, first)[1]
    swap_test_copies(panel, species)
    after = run(panel, second)[1]
    assert before["inherited_score"] > 0
    assert before["sister_ranks"] == after["sister_ranks"]
    if species == "s":
        assert after["inherited_score"] < 0
        assert after["phase_p"] == before["phase_p"]
    else:
        assert after["phase_score"] < 0 < before["phase_score"]
        assert (after["inherited_score"] or 0) < before["inherited_score"]
    keys = (
        "branch_id region_id chrom focal_copies sister_tracks sister_train weights mapping_status "
        "phase_to_track private_anchors residual_strata"
    )

    def training(path):
        return [[row[k] for k in keys.split()] for row in read(path / "regions.tsv")]

    assert training(first) == training(second)


@pytest.fixture
def panel_path(tmp_path):
    panel = tmp_path / "panel"
    bench.generate(panel, "ancestor_only", 17, 5)
    return panel


@pytest.mark.parametrize(
    "filename,column,value",
    [
        ("branches", "shuffle_seed", "23"),
        ("branches", "shared_regions", "0"),
        ("branches", "missing_beds", "s"),
        ("branches", "outgroup", "a"),
        ("regions", "anchors", "0"),
        ("regions", "intervals", "[]"),
        ("regions", "status", "wrong"),
        ("linkage", "gene_id", "nonmember"),
        ("linkage", "role", "test"),
        ("hierarchy_branches", "descendant_taxa", "a,r,s"),
    ],
)
def test_reject_inconsistent_panel(panel_path, filename, column, value):
    path = panel_path / (filename + ".tsv")
    lines = path.read_text().splitlines()
    header, first = [line.split("\t") for line in lines[:2]]
    i = header.index(column)
    assert first[i] != value
    first[i] = value
    lines[1] = "\t".join(first)
    path.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError):
        run(panel_path, panel_path / "invalid")
    assert not (panel_path / "invalid").exists()


def test_missing_bed_must_be_reflected_in_producer(panel_path):
    (panel_path / "bed/s.bed").rename(panel_path / "absent")
    with pytest.raises(ValueError, match="missing_beds"):
        run(panel_path, panel_path / "stale")
    bench.produce(panel_path)
    row = run(panel_path, panel_path / "fresh")[1]
    assert row["phase_p"] is not None
    assert row["sister_reason"] == "missing_sister_bed"
    assert row["inherited_p"] is row["residual_p"] is None


def test_exact_sister_requires_binary_parent():
    branches = {"ab": set("ab"), "inside": set("abc"), **{s: {s} for s in "abcd"}}
    taxa = set("abcd")
    assert diag.sister_clade("inside", branches, taxa) == (None, "d")
    assert diag.sister_clade("ab", branches, taxa) == ("inside", "c")
    del branches["inside"]
    assert diag.sister_clade("ab", branches, taxa) == (None, None)
    del branches["c"]
    assert diag.sister_clade("ab", branches, taxa) == (None, None)
    branches["parent"] = set("abc")
    assert diag.sister_clade("ab", branches, taxa) == ("parent", None)


def test_reference_excluded_and_no_retry_using_sister_test_genes(panel_path):
    members = panel_path / "MCL_Orthogroups.tsv"
    header, *rows = members.read_text().splitlines()
    with members.open("w") as out:
        bench.producer.write(out, header, "z")
        for row in rows:
            bench.producer.write(out, row, row.split("\t")[3])
    hierarchy = panel_path / "hierarchy_branches.tsv"
    hierarchy.write_text(hierarchy.read_text().replace("stem\ta,b,s", "sisters\ts,z,r") + "tip_z\tz\n")
    bed = panel_path / "bed/s.bed"
    (panel_path / "bed/z.bed").write_bytes(bed.read_bytes())
    # Both candidates have identical training tracts. The lexical winner
    # has no held-out placements. The reader must not retry with z.
    training = [
        line
        for line in bed.read_text().splitlines(True)
        if bench.producer.is_train("_".join(line.split("\t")[3].split("_")[1:3]))
    ]
    bed.write_text("".join(training))
    bench.produce(panel_path)
    row = run(panel_path, panel_path / "both")[1]
    assert row["root_child"] and row["reference_in_sister"] and row["sister_id"] == "sisters"
    assert row["outgroup"] == "r" and row["sister_taxon"] == "s"
    ranks = json.loads(row["sister_ranks"])
    assert set(ranks) == {"s", "z"} and ranks["s"] == ranks["z"]
    assert row["mapped_regions"] and row["inherited_p"] is None
    bed.rename(panel_path / "removed")
    bench.produce(panel_path)
    row = run(panel_path, panel_path / "one")[1]
    assert row["sister_taxon"] == "z" and row["inherited_score"] > 0


def test_duplicate_link_and_missing_producer_branch_are_invalid(panel_path):
    linkage = panel_path / "linkage.tsv"
    original = linkage.read_text()
    linkage.write_text(original + original.splitlines(True)[1])
    with pytest.raises(ValueError, match="duplicate link"):
        run(panel_path, panel_path / "bad")
    linkage.write_text(original)
    branches = panel_path / "branches.tsv"
    branches.write_text("".join(branches.read_text().splitlines(True)[:-1]))
    with pytest.raises(ValueError, match="missing producer"):
        run(panel_path, panel_path / "bad")


def four_phases():
    order = {g: i for i, g in enumerate("L0123R")}
    blocks = [multi.Block(s, d, str(i), str(i), 0, 100, set(f"LR{i}")) for d, s in enumerate("ab") for i in range(4)]
    sister = [multi.Block("s", 2, str(j), str(j), 0, 100, set(g)) for j, g in enumerate(("LR01", "LR23"))]
    w = diag.history.Window("ref", order, blocks, multi.match(blocks, order))
    return w, sister


def test_many_to_one_one_vote_across_sister_strata_and_same_phase_required():
    w, tracks = four_phases()
    fit = stats.align(w, tracks)
    assert fit.labels == {0: 0, 1: 0, 2: 1, 3: 1}
    for x, i in w.match.used.items():
        if i in {0, 2}:
            x.test.add("both")
        if i == 0:
            x.test.add("joint")
        if i in {0, 1}:
            x.test.add("co-retained")
        if i == x.side:
            x.test.add("different")
        if i == 2 and x.side == 0:
            x.test.add("only_a")
    positions = dict.fromkeys(["both", "joint", "co-retained", "different", "only_a"], 2)
    tracks[0].test = {"both", "joint", "co-retained", "different"}
    tracks[1].test = {"both", "only_a"}
    inherited = stats.inherited(w, fit, positions)
    assert inherited.ogs == ["co-retained", "joint"]
    assert inherited.score == pytest.approx(1)
    assert stats.trace(inherited.grids[0], [1, 0]) == pytest.approx(-1)
    # A retains every informative gene on the same subphase in each class.
    assert stats.residual(w, fit, positions).reason == "no_subphase_variation"
    positions["other"] = 2
    for x, i in w.match.used.items():
        if i in {1, 3}:
            x.test.add("other")
    for track in tracks:
        track.test.add("other")
    residual = stats.residual(w, fit, positions)
    # "both" and "other" each carry half weight per class. The weighted
    # cross-product in each class is one before the two half scalings.
    assert residual.ogs == ["both", "different", "joint", "other"]
    assert residual.score == pytest.approx(0.5)
    assert set(residual.grids) == {0, 1}
    assert stats.trace(residual.grids[1], [1, 0]) == pytest.approx(-0.25)
    for (_, right), _ in fit.within.values():
        x, y = right[0].values()
        x.test, y.test = y.test, x.test
    refit = stats.align(w, tracks)
    assert refit.labels == fit.labels and refit.private_anchors == fit.private_anchors
    assert stats.residual(w, refit, positions).score == pytest.approx(-0.5)
    tracks[0].test.clear()
    tracks[1].test.clear()
    assert not stats.residual(w, fit, positions).grids
    assert not stats.inherited(w, fit, positions).grids


def test_no_evidence_from_unmatched_or_incompatible_tracks():
    w, tracks = four_phases()
    assert stats.align(w, tracks[:1]).status == "single_observed_track"
    tracks[1].chrom = tracks[0].chrom
    assert stats.align(w, tracks).status == "incompatible_tracks"
    tracks[1].chrom = "other"
    tracks[0].train = tracks[1].train
    tied = stats.align(w, tracks)
    assert not tied.labels and not stats.residual(w, tied, {}).strata
    w, tracks = four_phases()
    # One daughter contradicts the fit for phase 0. Keep only resolved labels.
    next(x for x in w.blocks if x.side == 1 and x.copy == "0").train = set("LR2")
    assert stats.align(w, tracks).labels == {1: 0, 2: 1, 3: 1}
    w, tracks = four_phases()
    for x in w.blocks:
        if x.side == 1:
            x.chrom = "same"
    assert not stats.align(w, tracks).labels


def test_co_retention_cannot_replace_a_missing_older_copy():
    w, tracks = four_phases()
    w.blocks = [x for x in w.blocks if x.copy != "3"]
    # Phase 1 survives in A and B. S lacks it, but retains an anchor on
    # track 0 that the focal phase shares with phase 0.
    tracks[0].train.remove("1")
    for x in w.blocks:
        if x.copy == "1":
            x.train.add("0")
    w.match = multi.match(w.blocks, w.order)
    fit = stats.align(w, tracks)
    assert fit.labels == {0: 0, 1: 0, 2: 1}
    assert fit.weights[1][0][0] > 0
    assert fit.private_anchors[1] == []
    assert stats.residual(w, fit, {}).reason == "no_private_support"


def test_no_private_witness_from_inconsistent_taxa():
    w, tracks = four_phases()
    a, b = [{0: w.blocks[i], 1: w.blocks[i + 1]} for i in (0, 4)]
    assert stats.private_anchors([[a], [b]], [0, 1], w.order, tracks[0]) == {0: ["0"], 1: ["1"]}
    # The same family on another observed subphase in a second species
    # cannot serve as a private witness for either of them.
    extra = {i: multi.Block("a2", 0, str(i), str(i), 0, 100, set(g)) for i, g in enumerate(("LR0", "LR01"))}
    assert stats.private_anchors([[a, extra], [b]], [0, 1], w.order, tracks[0]) == {0: [], 1: ["1"]}


def test_ignore_uncovered_edges_and_unobserved_phases():
    w, tracks = four_phases()
    tracks[0].test = {"left", "middle"}
    tracks[1].train.remove("L")
    tracks[1].train.update("1")
    hits = stats.occupancy(dict(enumerate(tracks)), w.order, {"left": 1, "middle": 3}, "test")
    assert hits == {"middle": [0]}
    w.blocks[0].test.add("x")
    vec = stats.centered({0: w.blocks[0], 2: w.blocks[2]}, [0, 1, 2], w.order, {"x": 2})["x"]
    assert vec == pytest.approx([2**-0.5, 0, -(2**-0.5)])


def test_cluster_linkage_and_leave_one_out_tail():
    def contrast():
        return stats.Contrast("informative", {0: [0, 1]}, {0: [[1, -1], [-1, 1]]}, ["og"])

    records = [
        ("1", "a", {("s", "x")}, contrast()),
        ("2", "a", {("b", "y")}, contrast()),
        ("3", "c", {("b", "y")}, contrast()),
    ]
    summary = stats.summarize(records, 17, 99, None)
    assert summary["clusters"] == 1 and summary["p"] is None
    draws = stats.randomize(stats.pool([record[3] for record in records]), "fixed", 99)
    assert draws[0] == 6 and set(draws) == {-6, 6}
    records.append(("4", "d", {("s", "y")}, contrast()))
    linked = stats.summarize(records, 17, 99, None)
    assert linked["clusters"] == 2 and linked["p"] == linked["p_floor"] == 0.5
    # Three connected windows permit only two permutations, just like one.
    clusters = stats.components(records)
    # The joint tail is 1/4. Each one-cluster omission leaves a tail of 1/2.
    assert stats.enumerate_small({k: stats.pool(v) for k, v in clusters.items()}, None, 4) == [8, 4, -4, -8]
    assert stats.robust_tail(clusters, 1, 99) == (0.5, 0.5, "exact")
    clusters["5"] = [contrast()]
    assert stats.robust_tail(clusters, 42, 99) == (0.25, 0.25, "exact")
    assert stats.robust_tail(clusters, 42, 4)[1:] == (0.25, "mixed")
    assert stats.robust_tail(clusters, 42, 1)[1:] == (0.5, "sampled")


def test_family_covers_both_claims_and_uninformative_heldout():
    def row(p, trained):
        return dict(
            phase_p=p,
            phase_chromosomes=10,
            phase_concentrated=0,
            status="tested",
            inherited_p=p,
            inherited_p_floor=0.005 if p else None,
            inherited_trained_regions=trained,
            inherited_reason="tested",
            residual_p=None,
            residual_p_floor=None,
            residual_trained_regions=0,
            residual_reason="constant_or_missing",
            sister_reason=None,
        )

    rows = [row(0.015, 1), row(None, 2), row(None, 0)]
    diag.adjust(rows)
    assert rows[0]["phase_panel_p"] == 0.015
    assert rows[0]["claim_tests"] == 4 and rows[0]["inherited_panel_p"] == 0.06
    assert rows[0]["inherited_panel_floor"] == 0.02
    assert rows[0]["classification"] == "phase_timing_unresolved"
    assert rows[1]["inherited_panel_p"] is None


@pytest.mark.parametrize("script", [SCRIPT, BENCH])
def test_documented_cli_and_positive_counts(tmp_path, script):
    doc = (ROOT / "docs/wgd-phase-inheritance.md").read_text()
    help_result = cli(tmp_path, script, "--help")
    assert help_result.returncode == 0, help_result.stderr
    flags = ["--seed", "--permutations", "--out", "--panel" if script == SCRIPT else "--replicates"]
    assert str(script.relative_to(ROOT)) in doc
    assert all(flag in help_result.stdout and flag in doc for flag in flags)
    for flag in ["--permutations"] if script == SCRIPT else ["--replicates", "--permutations"]:
        out = tmp_path / "invalid"
        panel = ["--panel", tmp_path] if script == SCRIPT else []
        result = cli(tmp_path, script, *panel, "--out", out, flag, 0)
        assert result.returncode == 2 and "positive" in result.stderr
        assert not out.exists()


def test_benchmark_cli_distinguishes_shared_and_nested_phase(tmp_path):
    out = tmp_path / "simulation"
    args = ["--out", out, "--replicates", 1, "--seed", 17, "--permutations", 199]
    result = cli(tmp_path, BENCH, *args)
    assert result.returncode == 0, result.stderr
    assert {p.name for p in out.iterdir()} == {"replicates.tsv", "summary.tsv"}
    assert cli(tmp_path, BENCH, *args).returncode == 2
    rows = read(out / "replicates.tsv")
    summary = read(out / "summary.tsv")
    assert [r["scenario"] for r in rows] == [r["scenario"] for r in summary] == list(bench.SCENARIOS)
    assert len({r[k] for r in rows for k in ("seed", "permutation_seed")}) == len(rows) * 2
    for row, metrics in zip(rows, summary, strict=True):
        for key in bench.TESTS:
            rate = float(metrics[key + "_rate"])
            assert float(metrics[key + "_wilson_low"]) <= rate <= float(metrics[key + "_wilson_high"])
            assert int(metrics[key + "_tested"]) == int(row[key + "_p"] != "NA")
            assert metrics[key + "_calls"] == row[key + "_supported"]
    cases = {r["scenario"]: r for r in rows}
    older = cases["ancestor_only"]
    assert float(older["stem_phase_panel_p"]) <= 0.05 and float(older["phase_panel_p"]) <= 0.05
    assert older["classification"] == "inherited_phase" and older["residual_p"] == "NA"
    for name in ("nested_one", "nested_both"):
        row = cases[name]
        assert row["classification"] == "inherited_and_residual"
        assert all(float(row[key + "_panel_p"]) <= 0.05 for key in bench.TESTS)
    parallel = cases["parallel_within"]
    assert parallel["residual_eligible"] == "1" and parallel["residual_supported"] == "0"
    assert cases["separate"]["phase_supported"] == "0"
    assert cases["independent_sister"]["inherited_supported"] == "0"
    assert cases["lost_parent"]["classification"] == "inherited_phase"
    assert cases["no_multiplication"]["phase_p"] == "NA"
    for name, reason in (
        ("focal_only", "single_observed_track"),
        ("single_survivor", "single_observed_track"),
        ("missing_sister", "missing_sister_bed"),
        ("reference_only", "reference_only_sister"),
    ):
        row = cases[name]
        assert row["phase_supported"] == "1" and row["sister_reason"] == reason
        assert row["inherited_p"] == row["residual_p"] == "NA"
    for taxon in ("reference", "sister", "focal"):
        row = cases["concentrated_" + taxon]
        assert row["inherited_clusters"] == "1" and row["inherited_p"] == "NA"
        assert row["residual_p"] == "NA"
