"""End-to-end positive, negative and timing controls with the actual producer."""

import csv
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import benchmark_wgd_structural_history as bench  # noqa: E402

rearr = bench.history.rearr


@pytest.mark.parametrize("scenario", ["no_wgd", "one_sided", "fragmented", "reference_break"])
def test_linkage_without_multiplication_is_uninformative(scenario):
    row = bench.simulate(scenario, 17, 99)
    assert row["producer_status"] == "tested"
    assert row["status"] == "unidentifiable"
    assert row["fraction"] is row["panel_p"] is None
    assert row["timing"] == "unresolved"
    assert (row["profile_low"], row["profile_high"]) == (0, 1)


@pytest.mark.parametrize("scenario", ["shared", "triplicated", "lossy", "bridge"])
def test_shared_phase_with_loss_and_incomplete_comparisons(scenario):
    row = bench.simulate(scenario, 17, 99)
    assert row["assessment"] == "shared_phase_timing_unresolved"
    assert row["profile_low"] > 0
    assert row["phase_score"] > 0
    if scenario == "bridge":
        assert row["phase_ogs"] and row["local_ogs"] == 0


@pytest.mark.parametrize(
    "scenario,field,order",
    [
        ("before", "before", "before_multiplication"),
        ("after", "after", "after_multiplication"),
        ("separate_joins", "lineage_specific", "lineage_specific"),
    ],
)
def test_timing_and_competing_histories(scenario, field, order):
    row = bench.simulate(scenario, 17, 99)
    assert row[field] >= 2 and row["timing"] == order
    if field == "lineage_specific":
        assert row["junction_score"] < 0
        assert row["assessment"] == "no_distributed_support"
    else:
        assert row["matched_joins"] == row[field]
        assert row["assessment"] == "shared_phase_polarized"


def test_single_assembly_and_uncertain_orders():
    assert rearr.histories(2, None)[-1] == "unresolved"
    assert rearr.histories(2, 1)[-1] == "ambiguous"
    assert rearr.histories(1, 1, True)[-1] == "phase_conflict"
    assert rearr.histories(0, 2)[-1] == "lineage_specific"
    assert rearr.histories(1, 1)[:3] == (3, 1, 2)
    assert rearr.histories(2, 2)[:3] == (1, 3, 2)


def test_repeated_chromosomes_and_local_duplicates():
    local = bench.simulate("local_ssd", 17, 99)
    assert local["chromosomes"] == 1 and local["robust_p"] == 1
    joined = bench.simulate("recurrent", 17, 99)
    assert joined["before"] == 1
    assert joined["chromosomes"] > 1 and joined["robust_p"] <= 0.05
    assert joined["concentrated"] and joined["assessment"] == local["assessment"] == "concentrated"


def test_independent_daughter_multiplication():
    row = bench.simulate("independent", 17, 99)
    assert row["informative_regions"] and row["phase_ogs"]
    assert row["assessment"] == "no_distributed_support"
    assert row["profile_low"] == 0


def test_reference_fragmentation_conflict_and_external_context():
    windows = [SimpleNamespace(chrom="X", order=set("abc")), SimpleNamespace(chrom="Y", order=set("def"))]
    hits = {"species": [(SimpleNamespace(train=set("abc")), SimpleNamespace(train=set("def")))]}
    template = dict.fromkeys("abcij", "X") | dict.fromkeys("defkl", "Y")
    maps = {"first": template}
    assert rearr.polarize(*windows, "first", maps, hits) == ([], [])
    maps["fragmented"] = {k: template[k] for k in "abcdef"}
    assert rearr.polarize(*windows, "first", maps, hits) == ([], [])
    maps["intact"] = dict.fromkeys(template, "one")
    maps["second"] = template
    support, conflict = rearr.polarize(*windows, "first", maps, hits)
    assert support == ["first", "second"] and conflict == ["intact"]


def test_remove_independent_outgroup_and_check_contact_audit(tmp_path):
    panel = tmp_path / "data"
    bench.generate(panel, "before", 17, 4)
    (panel / "bed" / "r1.bed").rename(panel / "unobserved")
    dest = tmp_path / "results"
    rows = bench.history.run(SimpleNamespace(panel=panel, out=dest, seed=17, permutations=19))
    assert rows[0]["timing"] == "unresolved"
    with (dest / "junctions.tsv").open() as f:
        events = [r for r in csv.DictReader(f, delimiter="\t") if r["branch_id"] == "target"]
    assert events and all(e["timing"] == "unpolarized" and e["independent"] == "0" for e in events)


def test_physical_gap_or_unconfirmed_homolog_cannot_date_a_join():
    block = bench.history.multi.Block
    left = block("s", 0, "one", "x", 0, 30, set("abc"))
    right = block("s", 0, "two", "x", 1000, 1030, set("def"))
    genes = [
        bench.producer.Gene(i, i + 1, og, og) for i, og in zip([1, 10, 20, 1001, 1010, 1020], "abcdef", strict=True)
    ]
    genome = SimpleNamespace(train={"x": genes})
    windows = {
        i: SimpleNamespace(chrom=i, blocks=[x], order={og: j for j, og in enumerate(sorted(x.train))})
        for i, x in enumerate([left, right])
    }
    assert not rearr.contacts(windows, {"s": genome}, 8)
    assert rearr.state([[left], [right]], [(left, right)], genome) is None
    # Two observations on a single chromosome are still one physical track.
    assert rearr.state([[left], [right]], [(left, right), (left, right)], genome) is None


def test_simulation_real_cli_and_summary(tmp_path):
    dest = tmp_path / "simulation"
    result = subprocess.run(
        [
            sys.executable,
            str(TESTS / "benchmark_wgd_structural_history.py"),
            "--out",
            str(dest),
            "--seed",
            "17",
            "--replicates",
            "1",
            "--permutations",
            "19",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    with (dest / "summary.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [r["scenario"] for r in rows] == list(bench.SCENARIOS)
    for row in rows:
        assert float(row["wilson_low"]) <= float(row["call_rate"]) <= float(row["wilson_high"])
        assert row["false_positives"] == (row["calls"] if row["scenario"] in bench.NEGATIVES else "NA")


def test_phase_pair_must_share_a_physical_track(tmp_path):
    panel = tmp_path / "data"
    bench.generate(panel, "before", 17, 2)
    branches, _, summaries, regions, links, genomes = bench.history.read_panel(panel)
    groups = [branches["a"], branches["b"]]
    ref = summaries["target"]["outgroup"]
    outside = {s: rearr.reference_map(genomes[s]) for s in ("r0", "r1")}
    windows = bench.history.projections(regions["target"], links["target"], groups, genomes[ref], genomes, 4)

    def contact():
        return next(rearr.junctions(windows, genomes, outside, groups, ref, 8))

    joined = contact()
    assert joined.phase_linked and joined.independent
    # Marginal phase sets still agree, but the observed (left, right) pairs
    # now disagree between daughters.
    right = windows[joined.right].match
    for block in right.used:
        if block.side == 1:
            right.used[block] = 1 - right.used[block]
    conflict = contact()
    assert not conflict.phase_linked and not conflict.independent
    assert conflict.timing == "phase_conflict"
