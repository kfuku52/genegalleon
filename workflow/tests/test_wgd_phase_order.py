"""Physical matching, linked reversals and raw-panel controls for sister order."""

import csv
import json
import os
import random
import subprocess
import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from types import SimpleNamespace

import pytest

TESTS = Path(__file__).resolve().parent
BENCH = TESTS / "benchmark_wgd_phase_order.py"
sys.path.insert(0, str(TESTS))
import benchmark_wgd_phase_order as bench  # noqa: E402

diag = bench.diagnostic
order = diag.order
multi = diag.history.multi


def table(path):
    with path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        assert len(reader.fieldnames) == len(set(reader.fieldnames))
    assert all(None not in r and None not in r.values() for r in rows)
    return rows


def pair(species, side=2):
    return tuple(multi.Block(species, side, str(i), str(i), 0, 100, set(g)) for i, g in enumerate(("LxzR", "LyR")))


def example():
    anchors = {g: i * 10 for i, g in enumerate("uvwLxyzR")}
    a, b, sister = pair("a", 0), pair("b", 1), pair("s")
    blocks = [*a, *b]
    w = diag.history.Window("ref", anchors, blocks, multi.match(blocks, anchors))
    # No triple hits. F = ++-++- in physical order, deliberately nonlexical.
    names = "qcdpme"
    positions = {g: 31 + names.index(g) for g in reversed(names)}
    a[0].test, a[1].test = set("qm"), {"d"}
    b[0].test, b[1].test = set("cp"), {"e"}
    sister[0].test, sister[1].test = set("qcpm"), set("de")
    return w, sister, positions


def test_hand_reversal_sign_and_observability():
    w, sister, pos = example()
    fit = order.choose(w, {"s": sister})
    assert (fit.phases, fit.span, fit.anchors, fit.margin) == ((0, 1), (30, 70), 3, 3)
    a, b, _ = fit.pairs
    # Outside common span, co-retention, missing, conflict and tied coordinates.
    pos.update(left=28, right=71, both=42, missing=43, conflict=44, tie1=46, tie2=46)
    sister[0].test.update(pos.keys() - set("qcdpme"))
    a[0].test.update(pos.keys() - set("qcdpme"))
    a[1].test.add("both")
    b[1].test.add("conflict")
    sister[0].test.remove("missing")
    result = order.evaluate(fit, pos)
    assert "".join(r[0] for r in result.rows) == "qcdpme"
    assert all(not (a and b) for _, a, b, _ in result.rows)
    assert (result.observed, result.reverse, result.score) == (6, 2, 4)
    # Preserve the 4:2 sister imbalance. Reverse only on comparable loci.
    sister[0].test.difference_update("qcdpme")
    sister[0].test.update("cdme")
    sister[1].test = set("qp")
    other = order.evaluate(fit, pos)
    assert (other.observed, other.reverse, other.score) == (2, 6, -4)
    assert order.choose(w, {"s": sister}) == fit
    sister[1].test.clear()
    sister[0].test.update("qcdpme")
    constant = order.evaluate(fit, pos)
    assert constant.score == 0 and constant.reason == "constant_contrast"


def test_training_pairs_ambiguous_single_and_fragmented_tracks():
    w, sister, pos = example()
    fit = order.choose(w, {"s": sister})
    fragment = multi.Block("s", 2, "extra", "arm", 0, 100, set("uvw"), set(pos))
    assert order.choose(w, {"s": [fragment, *sister]}) == fit
    assert order.choose(w, {"s": [fragment, sister[0]]}).reason == "incompatible_tracks"
    assert order.choose(w, {"s": sister[:1], "t": pair("t")[1:]}).reason == "single_observed_track"
    other = pair("t")
    assert order.choose(w, {"t": other, "s": sister}).reason == "ambiguous_pair"
    # Training coverage and direction alone select the pair. Make the winner
    # completely unobserved in test. The other species cannot replace it.
    other[0].train.remove("z")
    other[1].train.add("z")
    for x, y in zip(sister, other, strict=True):
        x.test, y.test = y.test, x.test
    frozen = order.choose(w, {"t": other, "s": sister})
    assert frozen == fit and not order.evaluate(frozen, pos).rows
    sister[0].chrom = sister[1].chrom
    assert order.choose(w, {"s": sister}).reason == "incompatible_tracks"
    w.blocks[0].chrom = w.blocks[1].chrom
    assert order.choose(w, {"t": other}).reason == "no_focal_contrast"


def test_orientation_and_bilateral_variation():
    w, sister, pos = example()
    sister[0].train, sister[1].train = sister[1].train, sister[0].train
    fit = order.choose(w, {"s": sister})
    assert fit.direction == -1 and order.evaluate(fit, pos).score == -4
    a, b, _ = fit.pairs
    b[1].test.clear()
    assert order.evaluate(fit, pos).reason == "insufficient_daughter_variation"
    # Either track preferred uniformly within each daughter. Their pooled
    # profile could still look variable under alternating missingness.
    a[0].test, a[1].test = set("qcpm"), set()
    b[0].test, b[1].test = set(), set("de")
    assert order.evaluate(fit, pos).score is None
    b[1].test.clear()
    assert order.evaluate(fit, pos).score is None
    assert order.choose(w, {"s": sister}) == fit
    # One of each sign in training, no reversal-invariant direction.
    sister[1].train.remove("z")
    assert order.choose(w, {"s": sister}).reason == "unresolved_direction"


def test_reversal_never_changes_eligibility_or_picks_a_direction():
    w, sister, pos = example()
    fit = order.choose(w, {"s": sister})
    # Each of the two variable mirror pairs now belongs to just one daughter.
    a, b, _ = fit.pairs
    a[1].test, b[1].test = b[1].test, a[1].test
    names = sorted(pos, key=pos.get)
    reasons = set()
    for signs in product((0, 1), repeat=len(names)):
        results = []
        for sequence in (names, reversed(names)):
            sister[0].test.clear()
            sister[1].test.clear()
            for name, i in zip(sequence, signs, strict=True):
                sister[i].test.add(name)
            results.append(order.evaluate(fit, pos))
        first, second = results
        reasons.add(first.reason)
        assert first.reason == second.reason
        assert (first.observed, first.reverse) == (second.reverse, second.observed)
    assert reasons == {"informative", "constant_contrast", "one_daughter_contrast"}


def brute(records, drop):
    """Delete whole windows and enumerate the joint group from scratch."""
    kept = [(c, v) for c, keys, v in records if drop not in keys]
    chroms = sorted({c for c, _ in kept})
    obs = sum(v for c, v in kept)
    draws = []
    for signs in product((-1, 1), repeat=len(chroms)):
        draws.append(sum(v * signs[chroms.index(c)] for c, v in kept))
    return obs, sum(x >= obs for x in draws) / len(draws), draws.count(max(draws)) / len(draws)


def test_all_deletions_vs_brute_force_with_cancellation_and_transitive_sharing():
    # Same strings in different genomes denote distinct physical chromosomes.
    data = [
        ("i", "x", "p", 6),
        ("i", "z", "q", -2),
        ("j", "x", "r", 2),
        ("j", "u", "q", 2),
        ("k", "v", "r", -2),
        ("k", "w", "s", 2),
        ("l", "w", "x", 4),
        ("m", "y", "x", 2),
    ]
    records, tests = [], []
    full, losses = Counter(), defaultdict(Counter)
    for i, (c, a, s, value) in enumerate(data):
        pairs = (pair("a", 0), pair("b", 1), pair("s"))
        for group in pairs:
            for block in group:
                block.chrom = f"{block.copy}_{i}"
        pairs[0][0].chrom, pairs[2][0].chrom = a, s
        keys = {(x.species, x.chrom) for group in pairs for x in group} | {("r", c)}
        full[c] += value
        for key in keys:
            losses[key][c] += value
        records.append((c, keys, value))
        fit = order.Plan("trained", pairs=pairs)
        tests.append((c, order.Contrast(fit, "informative", (), 6 + value, 6)))
    expected = {key: brute(records, key) for key in [None, *losses]}
    tails, floor, method = order.robust_tail(full, losses, 9, 7)
    assert method == "exact"
    assert tails == {k: row[1] for k, row in expected.items()}
    assert floor == max(row[2] for row in expected.values())
    result = order.summarize(tests, "r", 9, 7, None)
    assert result["full_p"] == expected[None][1]
    assert result["deletions"] == len(losses)
    assert result["min_remaining_score"] == min(expected[k][0] for k in losses)
    assert result["p"] == max(tails.values()) and result["p_floor"] == floor
    assert result["chromosomes"] == 5 and result["effective_chromosomes"] == 4
    assert result["min_chromosomes"] == 2


def test_seeded_add_one_with_reused_flips_and_exact_small_omission():
    full = {str(i): (1 if i % 3 else -1) * (i + 1) for i in range(18)}
    lost = {"one": {"1": 2}, "two": {"1": 2, "7": 8}, "partial": {"1": 1, "4": 2}}
    count = 119
    tails, floor, method = order.robust_tail(full, lost, 19, count)
    assert method == "mixed" and floor == 1 / (count + 1)
    streams = {k: random.Random(repr((19, "order", k))) for k in full}
    flips = [{k: (-1 if r.getrandbits(1) else 1) for k, r in streams.items()} for _ in range(count)]
    for key in (None, "one", "partial"):
        scores = {k: v - lost.get(key, {}).get(k, 0) for k, v in full.items()}
        draws = [sum(signs[k] * v for k, v in scores.items()) for signs in flips]
        assert tails[key] == (1 + sum(x >= sum(scores.values()) for x in draws)) / (count + 1)
    assert tails["two"] == order.exact_tail([v for k, v in full.items() if k not in lost["two"]])
    assert order.robust_tail(dict(reversed(full.items())), lost, 19, count)[0] == tails
    assert order.robust_tail(full, lost, 23, count)[0] != tails


@pytest.mark.parametrize("fixed", ["r", "a", "b", "s"])
def test_one_physical_chromosome_is_insufficient(fixed):
    records = []
    for i in range(10):
        w, sister, pos = example()
        for block in [*w.blocks, *sister]:
            if block.species != fixed or block.copy != "0":
                block.chrom += str(i)
        records.append(("c" if fixed == "r" else str(i), order.evaluate(order.choose(w, {"s": sister}), pos)))
    result = order.summarize(records, "r", 3, 199, None)
    assert result["regions"] == 10 and result["min_remaining_score"] == 0
    assert result["concentrated"]
    assert result["p"] is None and result["eligible"] == 0
    assert result["reason"] == ("single_reference_chromosome" if fixed == "r" else "chromosome_concentration")


def run(panel, dest):
    rows = diag.run(SimpleNamespace(panel=panel, out=dest, seed=31, permutations=99))
    regions = [r for r in table(dest / "regions.tsv") if r["branch_id"] == "focal"]
    assert all(r["order_tests"] == 2 for r in rows)
    assert rows[1]["order_eligible"] == 0
    return rows[0], regions


def test_order_family_and_context_are_separate_from_original_calls():
    for n in (3, 4):
        row = dict(phase_supported=0, classification="unresolved", claim_tests=2, phase_p=None)
        original = row.copy()
        row["order"] = dict(p=1 / 64, p_floor=1 / 64, reason="tested")
        order.adjust(row, n)
        assert row["order_panel_p"] == row["order_panel_floor"] == n / 64
        assert row["order_supported"] == (n == 3)
        assert row["order_context"] == ("order_only" if n == 3 else "neither_supported")
        assert original.items() <= row.items()


def test_all_sister_taxa_but_never_the_reference_supply_one_pair_per_window(tmp_path):
    panel = tmp_path / "panel"
    bench.generate(panel, "shared_rearranged", 12)
    before, _ = run(panel, tmp_path / "before")
    # Split complete sister tracts across two taxa on alternating windows.
    # The outside clade now also has an unresolved internal split.
    hierarchy = panel / "hierarchy_branches.tsv"
    hierarchy.write_text(hierarchy.read_text().replace("s,r", "s,t,r") + "tip_t\tt\n")
    path = panel / "MCL_Orthogroups.tsv"
    header, *rows = bench.producer.table(path)
    moved = set()
    with path.open("w") as out:
        bench.producer.write(out, *header, "t")
        for i, row in enumerate(rows):
            cell = ""
            if (i // bench.LENGTH) % 2:
                cell, row[3] = row[3], ""
                if cell:
                    moved.update(cell.split(","))
            bench.producer.write(out, *row, cell)
    bed = panel / "bed/s.bed"
    genes = bed.read_text().splitlines(True)
    with bed.open("w") as s, (panel / "bed/t.bed").open("w") as t:
        for gene in genes:
            (t if gene.split()[3] in moved else s).write(gene)
    bench.produce(panel)
    row, regions = run(panel, tmp_path / "after")
    assert row["outgroup"] == "r" and row["reference_in_sister"]
    assert row["projected_regions"] < row["order_regions"]
    assert row["order_chromosome_scores"] == before["order_chromosome_scores"]
    assert row["order_ogs"] == before["order_ogs"]
    taxa = set()
    for r in regions:
        tracks = json.loads(r["order_tracks"])
        if tracks:
            assert len(tracks) == 6 and tracks[4][1] == tracks[5][1]
            taxa.add(tracks[4][1])
    assert taxa == {"s", "t"}


def test_power_in_transitive_component_and_exact_fragment_repeat_invariance(tmp_path):
    panel = tmp_path / "before"
    bench.generate(panel, "shared_rearranged", 17)
    row, regions = run(panel, tmp_path / "plain")
    assert row["inherited_clusters"] == 1 and row["inherited_p"] is None
    assert row["phase_supported"] and row["order_supported"] and row["order_context"] == "phase_and_order"
    assert row["classification"] == "phase_timing_unresolved"
    assert row["order_panel_p"] == row["order_p"] * 2 <= 0.05
    assert row["order_regions"] > row["order_chromosomes"] > 1
    panel = tmp_path / "after"
    bench.generate(panel, "shared_fragments", 17)
    # Add an extra physical gene for every held-out S member at its original site.
    members = panel / "MCL_Orthogroups.tsv"
    membership = list(bench.producer.table(members))
    duplicates = set()
    with members.open("w") as out:
        bench.producer.write(out, *membership[0])
        for fields in membership[1:]:
            if fields[3] and not bench.producer.is_train(fields[0]):
                genes = fields[3].split(",")
                duplicates.update(genes)
                fields[3] += "," + ",".join(g + "_extra" for g in genes)
            bench.producer.write(out, *fields)
    bed = panel / "bed/s.bed"
    lines = bed.read_text().splitlines()
    with bed.open("w") as out:
        for line in lines:
            print(line, file=out)
            if line.split("\t")[-1] in duplicates:
                print(line + "_extra", file=out)
    bench.produce(panel)
    changed, other = run(panel, tmp_path / "decoys")
    assert changed["inherited_trained_regions"] == 0 and changed["claim_tests"] == 0
    for left, right in zip([row, *regions], [changed, *other], strict=True):
        assert all(right[k] == v for k, v in left.items() if k.startswith("order_"))


def test_sparse_no_triples_missing_sister_and_heldout_changes(tmp_path):
    panel = tmp_path / "panel"
    bench.generate(panel, "shared_sparse", 17)
    row, regions = run(panel, tmp_path / "sparse")
    assert row["order_supported"] and not row["inherited_supported"]
    assert row["order_joint_ogs"] == 0 and row["order_a_ogs"] + row["order_b_ogs"] == row["order_ogs"]
    ogs = [g for r in regions for g in r["order_ogs"].split(",") if g]
    assert len(ogs) == row["order_ogs"] == len(set(ogs))
    assert all(not bench.producer.is_train(g) for g in ogs)
    for region in regions:
        assert all(not (a and b) for g, a, b, s in json.loads(region["order_profile"]))
    bed = panel / "bed/s.bed"
    members, _, train = bench.producer.read_members(panel / "MCL_Orthogroups.tsv")
    lines = [line for line in bed.read_text().splitlines(True) if members["s"][line.split()[3]] in train]
    bed.write_text("".join(lines))
    bench.produce(panel)
    empty, modified = run(panel, tmp_path / "empty")
    assert empty["order_p"] is None and empty["order_trained_regions"] == row["order_trained_regions"]
    for a, b in zip(regions, modified, strict=True):
        for key in ("phases", "tracks", "span", "train_ogs", "margin", "direction"):
            assert a["order_" + key] == b["order_" + key]
    bed.rename(panel / "removed")
    bench.produce(panel)
    missing, _ = run(panel, tmp_path / "missing")
    assert missing["order_reason"] == "missing_sister_bed" and missing["order_p"] is None


def test_benchmark_cli_controls_replay_and_non_overwrite(tmp_path):
    def cli(out, salt, n=1, draws=39):
        return subprocess.run(
            [sys.executable, BENCH, "--out", out, "--replicates", str(n), "--seed", "17", "--permutations", str(draws)],
            cwd=tmp_path,
            text=True,
            capture_output=True,
            env=dict(os.environ, PYTHONHASHSEED=str(salt)),
        )

    first, second = tmp_path / "one", tmp_path / "two"
    assert cli(first, 13, n=0).returncode == cli(first, 13, draws=-1).returncode == 2
    for dest, salt in ((first, 29), (second, 131)):
        result = cli(dest, salt)
        assert result.returncode == 0, result.stderr
    assert cli(first, 29).returncode == 2
    assert {p.name for p in first.iterdir()} == {"replicates.tsv", "summary.tsv"}
    for path in first.iterdir():
        assert path.read_bytes() == (second / path.name).read_bytes()
    raw, summary = table(first / "replicates.tsv"), table(first / "summary.tsv")
    assert len({r[k] for r in raw for k in ("seed", "permutation_seed")}) == 2 * len(bench.SCENARIOS)
    for s, row, metrics in zip(bench.SCENARIOS, raw, summary, strict=True):
        assert row["scenario"] == metrics["scenario"] == s
        assert metrics["order_calls"] == row["order_supported"]
        assert metrics["order_tested"] == row["order_eligible"]
        if s in ("shared_rearranged", "shared_fragments"):
            assert row["order_supported"] == "1" and row["inherited_supported"] == "0"
        if s in ("single_sister", "concentrated_sister"):
            assert row["order_p"] == "NA"
        if s.startswith("independent"):
            assert metrics["order_false_positives"] == row["order_supported"]
