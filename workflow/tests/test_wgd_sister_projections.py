"""Generated examples and independent checks of the two sister projections."""

import csv
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from itertools import product
from pathlib import Path
from statistics import correlation
from types import SimpleNamespace
from unittest.mock import patch

TESTS = Path(__file__).resolve().parent
ROOT = TESTS.parents[1]
SCRIPT = ROOT / "workflow/support/wgd_sister_projections.py"
BENCH = TESTS / "benchmark_wgd_sister_projections.py"
sys.path.insert(0, str(TESTS))
import benchmark_wgd_sister_projections as bench  # noqa: E402

diag = bench.diagnostic
paired = diag.paired
multi = paired.multi
NAMES = "qcdpmeuvwxyz"


def example(patterns, k=2):
    order = {"L": 10, "R": 90, **{str(i): 30 + i for i in range(k)}}
    blocks = []
    for s, pattern in patterns.items():
        for i in map(str, range(k)):
            hits = {g for g, copies in zip(NAMES[: len(pattern)], pattern, strict=True) if i in copies}
            blocks.append(multi.Block(s, int(s not in "st"), i, i, 0, 100, {"L", "R", i}, hits))
    return diag.history.Window("ref", order, blocks, multi.match(blocks, order))


class Profiles(unittest.TestCase):
    def test_training_only_sides_and_whole_reversal(self):
        # Two uncovered edges, tied positions, co-retention and a missing observation.
        pattern = [*"0010011011", "01", "0"]
        w = example(dict(a=pattern, b="100100", s=[*pattern[:-1], ""]))
        pos = dict(zip(NAMES, (11, 12, 13, 14, 15, 16, 9, 91, 23, 23, 45, 50), strict=True))
        frozen = [(x.side, x.train.copy(), x.test.copy(), w.match.used.get(x)) for x in w.blocks]
        # No historical labels, no new alignment, and even reading .test fails.
        training = SimpleNamespace(blocks=w.blocks[::-1], order=w.order)
        with (
            patch.object(multi, "match", side_effect=AssertionError),
            patch.object(multi.Block, "test", property(), create=True),
        ):
            plans = [paired.fit(training, {s}, {"s"}) for s in "ab"]
        for s, plan in zip("ab", plans, strict=True):
            self.assertEqual({row[:2] for row in plan.assignments}, {(0, s), (1, "s")})
            self.assertEqual(len(plan.pairs), 1)
        self.assertEqual(frozen, [(x.side, x.train, x.test, w.match.used.get(x)) for x in w.blocks])
        a, b = [paired.evaluate(plan, w.order, pos) for plan in plans]
        self.assertEqual(a.ogs, list("qcdpme"))
        self.assertEqual(
            (a.observed, a.reverse, a.score), (6 * paired.SCALE, 3 * paired.SCALE // 2, 9 * paired.SCALE // 2)
        )
        self.assertEqual([row[2:] for row in a.profiles[0]["profile"]], [[int(x)] * 2 for x in "110110"])
        self.assertEqual(b.score, -a.score)
        reversed_w = example(dict(a="001001", s="100100"))
        plan = paired.fit(reversed_w, {"a"}, {"s"})
        self.assertEqual(plans[0].assignments, plan.assignments)
        self.assertEqual(paired.evaluate(plan, w.order, pos).score, -a.score)
        pal = example(dict(a="0010", s="0110"))
        tie = paired.evaluate(paired.fit(pal, {"a"}, {"s"}), pal.order, pos)
        self.assertEqual((tie.reason, tie.score), ("reversal_tie", 0))

    def test_independent_physical_label_switches(self):
        positions = {g: 15 + i for i, g in enumerate(NAMES)}
        for flip_a, flip_s in product((False, True), repeat=2):
            w = example(dict(a="001001", s="110110"))
            for (x, y), flip in zip((w.blocks[:2], w.blocks[2:]), (flip_a, flip_s), strict=True):
                if flip:
                    x.copy, y.copy = y.copy, x.copy
            result = paired.evaluate(paired.fit(w, {"a"}, {"s"}), w.order, positions)
            self.assertEqual(result.score, 9 * paired.SCALE // 2)
            self.assertEqual(result.profiles[0]["score"], 4.5)

    def test_all_short_binary_profiles_against_pearson(self):
        w = example(dict(a="", s=""))
        plan = paired.fit(w, {"a"}, {"s"})
        for n in range(6):
            positions = {g: 15 + i for i, g in enumerate(NAMES[:n])}
            for left, right in product(product((0, 1), repeat=n), repeat=2):
                for (x, y), bits in zip((w.blocks[:2], w.blocks[2:]), (left, right), strict=True):
                    x.test = {g for g, bit in zip(positions, bits, strict=True) if bit}
                    y.test = positions.keys() - x.test
                result = paired.evaluate(plan, w.order, positions)
                if n < 2 or len(set(left)) < 2 or len(set(right)) < 2:
                    self.assertIsNone(result.score)
                    self.assertEqual(result.reason, "insufficient_comparable_ogs" if n < 2 else "constant_profile")
                    continue
                for actual, bits in ((result.observed, right), (result.reverse, right[::-1])):
                    self.assertEqual(actual, round(n * correlation(left, bits) ** 2 * paired.SCALE))
                if n == 2:
                    self.assertEqual((result.reason, result.score), ("reversal_tie", 0))

    def test_four_actual_ranges_and_no_cross_species_anchors(self):
        w = example(dict(a="001001", s="001001"))
        # Interleaved private training anchors in A, identical tracks in S.
        for x, anchors in zip(w.blocks, ((10, 30, 50, 70), (20, 40, 60, 80), (25, 65, 75), (25, 65, 75)), strict=True):
            x.train = set(map(str, anchors))
        w.order = {g: int(g) for x in w.blocks for g in x.train}
        plan = paired.fit(w, {"a"}, {"s"})
        self.assertEqual(plan.pairs[0].span, (25, 70))
        positions = dict(zip("qcdpme", (24, 26, 42, 56, 69, 71), strict=True))
        # Even a stray training OG cannot be counted as a held-out hit.
        for x in w.blocks[::2]:
            x.test.add("30")
        result = paired.evaluate(plan, w.order, positions | {"30": 30})
        self.assertEqual(result.ogs, list("cdpm"))
        for x in w.blocks[2:]:
            x.train = {"70", "75", "80"}
        self.assertEqual(paired.fit(w, {"a"}, {"s"}).reason, "no_common_span")

    def test_no_pooled_switch_from_constant_species_or_unmatched_tracks(self):
        first = ["0", "0", "", "0", "0", ""]
        second = ["", "", "1", "", "", "1"]
        positions = {g: 15 + i for i, g in enumerate(NAMES)}
        for w in (example(dict(a=first, d=second, s="001001")), example(dict(a="001001", s=first, t=second))):
            plan = paired.fit(w, set("ad"), set("st"))
            result = paired.evaluate(plan, w.order, positions)
            self.assertEqual(len(result.profiles), 2)
            self.assertEqual(result.reason, "constant_profile")
            self.assertIsNone(result.score)
        w = example(dict(a="001001", s="001001"))
        w.blocks[-1].chrom = w.blocks[-2].chrom
        self.assertFalse(paired.fit(w, {"a"}, {"s"}).pairs)
        w.blocks[-1].chrom = "other"
        w.blocks[-1].train = w.blocks[-2].train
        self.assertEqual(paired.fit(w, {"a"}, {"s"}).reason, "trained")
        w.blocks[-1].train = {"L", "1"}
        self.assertEqual(paired.fit(w, {"a"}, {"s"}).reason, "no_shared_homologs")
        w.blocks[-1].train.clear()
        self.assertFalse(paired.fit(w, {"a"}, {"s"}).pairs)
        self.assertEqual(paired.fit(w, {"b"}, {"s"}).reason, "no_daughter_projection")
        self.assertEqual(paired.fit(w, {"a"}, {"t"}).reason, "no_sister_projection")

    def test_all_physical_pairs_and_one_og_union(self):
        w = example(dict.fromkeys("adst", ["0", "12", "1", "02"]), 3)
        plan = paired.fit(w, set("ad"), set("st"))
        positions = {g: 15 + i for i, g in enumerate(NAMES)}
        result = paired.evaluate(plan, w.order, positions)
        self.assertEqual(len(result.profiles), 4 * 3 * 3)
        self.assertEqual(sum(r["reason"] == "variable" for r in result.profiles), 4 * 7)
        self.assertEqual(len(result.physical), 12)
        self.assertEqual(result.ogs, list("qcdp"))
        # In each species pair one contrast scores four, six score two.
        self.assertEqual(result.observed, round(16 * paired.SCALE / 7))
        self.assertEqual(result.score, 0)

    def test_balance_species_keep_opposing_signs_and_delete_tied_tracks(self):
        w = example(dict(a="001001", d="210010", s="001001"), 3)
        plan = paired.fit(w, {"a", "d"}, {"s"})
        result = paired.evaluate(plan, w.order, {g: 15 + i for i, g in enumerate(NAMES)})
        # A/S contributes (6, 3/2). D/S averages (20/9, 5) and (4/3, 4/3).
        active = [r for r in result.profiles if r["reason"] == "variable"]
        self.assertEqual([r["score"] > 0 for r in active], [True, False, False])
        self.assertLess(active[1]["score"], 0)
        self.assertEqual(active[2]["score"], 0)
        self.assertEqual(result.observed, round(35 * paired.SCALE / 9))
        self.assertEqual(result.reverse, round(7 * paired.SCALE / 3))
        self.assertEqual(result.physical, set(product("ads", "01")) | {("d", "2")})
        # The only contribution of d:2 is a tie. Its deletion still drops the whole window.
        row = summarize([("x", result.physical, 1), ("y", {("d", "2")}, 1), ("z", set(), 1)])
        self.assertEqual((row["worst_drop"], row["min_remaining_score"]), (("d", "2"), 1))


def brute(records, signs):
    """Apply each deletion to the original windows anew under this draw."""
    drops = {None}
    for c, keys, _ in records:
        drops.update(keys, {("r", c)})
    return min(sum(signs[c] * x for c, keys, x in records if key not in keys and key != ("r", c)) for key in drops)


def summarize(records, n=99):
    return paired.summarize([(c, keys, x * paired.SCALE) for c, keys, x in records], "r", 31, n)


class Randomization(unittest.TestCase):
    def test_exact_retrim_with_ties_and_cancellation(self):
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
        records = [(c, {("a", a), ("s", s)}, x) for c, a, s, x in data]
        names = sorted({c for c, _, _ in records})
        draws = [brute(records, dict(zip(names, z, strict=True))) for z in product((1, -1), repeat=len(names))]
        self.assertEqual(draws[0], 6)
        self.assertGreater(draws.count(draws[0]), 1)
        for sign in (1, -1):
            signed = [(c, keys, x * sign) for c, keys, x in records]
            row = summarize(signed, 1)
            observed = brute(signed, dict.fromkeys(names, 1))
            self.assertEqual(row["score"], 14 * sign)
            self.assertEqual(row["min_remaining_score"], observed)
            self.assertEqual(row["p"], sum(x >= observed for x in draws) / len(draws))
            self.assertEqual(row["p_floor"], 1 / 32)
            self.assertEqual((row["effective_chromosomes"], row["flip_chromosomes"]), (4, 5))
        # Six equal positive chromosomes have one maximum, even though an
        # independently calibrated five-chromosome deletion has floor 1/32.
        row = summarize([(str(i), set(), 1) for i in range(6)])
        self.assertEqual(row["p"], 1 / 64)

    def test_sampled_add_one_recomputes_deletions(self):
        n = 173
        records = [(str(i), {("s", str(i % 4))}, (i % 6) - 2) for i in range(25)]
        records += [("0", {("s", "z")}, 1), ("2", {("a", "0")}, -4)]
        names = sorted({c for c, _, _ in records})
        streams = {c: random.Random(repr(((31, "r"), "paired_retention", c))) for c in names}
        observed = brute(records, dict.fromkeys(names, 1))
        draws = [brute(records, {c: (-1 if r.getrandbits(1) else 1) for c, r in streams.items()}) for _ in range(n)]
        row = summarize(records, n)
        self.assertEqual(row, summarize(records[::-1], n))
        self.assertEqual(row["calibration"], "sampled")
        self.assertTrue(min(draws) < observed < max(draws))
        self.assertIn(observed, draws)
        self.assertEqual(row["p"], (1 + sum(x >= observed for x in draws)) / (1 + n))
        self.assertEqual(row["p_floor"], 1 / (n + 1))

    def test_physical_concentration_and_no_signal(self):
        for fixed in "rabs":
            records = [("x" if fixed == "r" else str(i), {(fixed, "x")}, 1) for i in range(9)]
            row = summarize(records)
            self.assertEqual(row["min_remaining_score"], 0)
            self.assertEqual(row["concentrated"], 1)
            self.assertIsNone(row["p"])
        zero = summarize([("x", set(), 1), ("x", set(), -1)])
        self.assertEqual(zero["reason"], "no_chromosome_contrast")
        self.assertIsNone(zero["p"])

    def test_conjunction_requires_positive_minima_and_distributed_history(self):
        row = dict(tests=5, focal_distributed=1, parent_distributed=1, as_eligible=1, bs_eligible=1)
        for key in ("as", "bs", "focal", "parent"):
            row.update({key + "_p": 0.001, key + "_p_floor": 0.001, key + "_concentrated": 0})
        row.update(as_min_remaining_score=2, bs_min_remaining_score=1, parent_p=0.01)
        diag.conclude(row, None)
        self.assertEqual((row["p"], row["panel_p"], row["supported"]), (0.01, 0.05, 1))
        for update in (dict(tests=6), dict(bs_min_remaining_score=0), dict(as_min_remaining_score=-1)):
            candidate = dict(row, **update)
            diag.conclude(candidate, None)
            self.assertEqual(candidate["supported"], 0)
        row.update(parent_distributed=0, parent_concentrated=1)
        diag.conclude(row, None)
        self.assertIsNone(row["p"])


def table(path):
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


def simulation_seed(scenario):
    return random.Random(repr((17, scenario, 0))).getrandbits(63)


class Panels(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.panel = self.tmp / "panel"

    def run_panel(self, name):
        out = self.tmp / name
        rows = diag.run(SimpleNamespace(panel=self.panel, out=out, seed=17, permutations=39))
        return next(r for r in rows if r["branch_id"] == "focal"), table(out / "regions.tsv")

    def test_disjoint_species_windows_and_families_and_historical_parity(self):
        seed = simulation_seed("shared_disjoint")
        bench.stress_panel(self.panel, "shared_disjoint", seed)
        draw_seed = random.Random(repr((seed, "permutations"))).getrandbits(63)
        args = SimpleNamespace(panel=self.panel, out=self.tmp / "legacy", seed=draw_seed, permutations=199)
        old = {r["branch_id"]: r for r in bench.base.diagnostic.run(args)}
        self.assertEqual(old["focal"]["order_regions"], 0)
        first, second = self.tmp / "one", self.tmp / "two"
        for out, salt in ((first, 6), (second, 37)):
            result = cli(
                self.tmp,
                SCRIPT,
                "--panel",
                self.panel,
                "--out",
                out,
                "--seed",
                draw_seed,
                "--permutations",
                199,
                salt=salt,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(cli(self.tmp, SCRIPT, "--panel", self.panel, "--out", first).returncode, 2)
        self.assertEqual({f.name for f in first.iterdir()}, {"branches.tsv", "regions.tsv"})
        for file in first.iterdir():
            self.assertEqual(file.read_bytes(), (second / file.name).read_bytes())
        rows = table(first / "branches.tsv")
        self.assertEqual([r["branch_id"] for r in rows], list(old))
        for r in rows:
            self.assertEqual(r["tests"], "3")
            for prefix, key in (("focal", "branch_id"), ("parent", "parent_id")):
                for field in ("regions", "chromosomes", "concentrated", "ogs", "score", "p"):
                    expected = old.get(r[key], {}).get("phase_" + field)
                    self.assertEqual(r[prefix + "_" + field], str(expected) if expected is not None else "NA")
            if r["branch_id"].startswith("tip_"):
                self.assertEqual((r["status"], r["as_p"], r["bs_p"], r["supported"]), ("terminal", "NA", "NA", "0"))
        focal = next(r for r in rows if r["branch_id"] == "focal")
        self.assertEqual(focal["supported"], "1")
        self.assertEqual(float(focal["p"]), max(float(focal[k + "_p"]) for k in ("as", "bs", "focal", "parent")))
        self.assertEqual(float(focal["panel_p"]), 3 * float(focal["p"]))
        regions = [r for r in table(first / "regions.tsv") if r["branch_id"] == "focal"]
        membership = set()
        for key, sister in (("as", "s"), ("bs", "t")):
            used = [r for r in regions if r["assay"] == key and r["score"] != "NA"]
            self.assertEqual(len(used), int(focal[key + "_regions"]))
            self.assertEqual(sum(Decimal(r["score"]) for r in used), Decimal(focal[key + "_score"]))
            ogs = [g for r in used for g in r["ogs"].split(",")]
            self.assertEqual(len(ogs), int(focal[key + "_ogs"]))
            self.assertEqual(len(ogs), len(set(ogs)))
            self.assertFalse(any(bench.producer.is_train(g) for g in ogs))
            current = set(ogs) | {r["region_id"] for r in used}
            self.assertTrue(current.isdisjoint(membership))
            membership.update(current)
            for r in used:
                self.assertEqual(Decimal(r["score"]), Decimal(r["observed"]) - Decimal(r["reversed"]))
                tracks = {(s, copy): chrom for _, s, copy, chrom, *_ in json.loads(r["assignments"])}
                physical = {("r", r["chrom"])}
                for p in json.loads(r["profiles"]):
                    self.assertEqual(p["species"], [key[0], sister])
                    if p["reason"] != "variable":
                        continue
                    for s, copies in zip(p["species"], p["tracks"], strict=True):
                        self.assertEqual(len(copies), 2)
                        physical.update((s, tracks[s, copy]) for copy in copies)
                    ids, starts, left, right = zip(*p["profile"], strict=True)
                    self.assertEqual(list(ids), r["ogs"].split(","))
                    self.assertEqual(list(starts), sorted(set(starts)))
                    self.assertTrue(set(left) == set(right) == {0, 1})
                    self.assertAlmostEqual(p["observed"], len(ids) * correlation(left, right) ** 2)
                    self.assertAlmostEqual(p["reversed"], len(ids) * correlation(left, right[::-1]) ** 2)
                    self.assertEqual(p["score"], p["observed"] - p["reversed"])
                self.assertEqual(sorted(physical), list(map(tuple, json.loads(r["physical"]))))

    def test_parent_reference_can_differ_even_if_focal_test_unavailable(self):
        bench.base.generate(self.panel, "ancestor_only", 17)
        bed = self.panel / "bed/r.bed"
        bed.write_text("".join(line for line in bed.read_text().splitlines(True) if int(line[3:6]) < 4))
        bench.base.produce(self.panel)
        row, regions = self.run_panel("switched")
        self.assertEqual((row["focal_outgroup"], row["parent_outgroup"]), ("s", "r"))
        self.assertIsNone(row["focal_p"])
        self.assertTrue(row["as_eligible"] and row["bs_eligible"])
        self.assertIsNone(row["p"])
        self.assertEqual({r["outgroup"] for r in regions}, {"r"})
        parent = [r for r in table(self.panel / "regions.tsv") if r["branch_id"] == "stem"]
        self.assertEqual(len(regions), 2 * len(parent))

    def test_other_daughter_cannot_supply_tracks_or_heldout_profiles(self):
        bench.base.generate(self.panel, "ancestor_only", 17, 8)
        before, first = self.run_panel("first")
        bed = self.panel / "bed/b.bed"
        genes, _, train = bench.producer.read_members(self.panel / "MCL_Orthogroups.tsv")
        bed.write_text(
            "".join(line for line in bed.read_text().splitlines(True) if genes["b"][line.split()[3]] in train)
        )
        bench.base.produce(self.panel)
        after, second = self.run_panel("second")
        self.assertGreater(before["bs_score"], 0)
        self.assertIsNone(after["bs_p"])
        self.assertFalse(after["supported"])
        self.assertEqual(before["as_p"], after["as_p"])
        for left, right in zip(first, second, strict=True):
            if left["assay"] == "as":
                self.assertEqual(left, right)
            self.assertEqual(left["assignments"], right["assignments"])
            self.assertEqual(left["mapping_status"], right["mapping_status"])

    def test_unresolved_parent_still_counts(self):
        bench.base.generate(self.panel, "ancestor_only", 17, 4)
        path = self.panel / "hierarchy_branches.tsv"
        path.write_text("".join(line for line in path.read_text().splitlines(True) if not line.startswith("tip_s\t")))
        bench.base.produce(self.panel)
        row, regions = self.run_panel("unresolved")
        self.assertEqual((row["tests"], row["status"], row["p"], regions), (2, "unresolved_parent", None, []))

    def test_missing_sister_and_stale_tables(self):
        bench.base.generate(self.panel, "ancestor_only", 17, 6)
        (self.panel / "bed/s.bed").rename(self.tmp / "removed")
        with self.assertRaisesRegex(ValueError, "missing_beds"):
            self.run_panel("stale")
        self.assertFalse((self.tmp / "stale").exists())
        bench.base.produce(self.panel)
        row, regions = self.run_panel("missing")
        self.assertEqual(row["status"], "missing_sister_bed")
        self.assertIsNotNone(row["focal_p"])
        self.assertFalse(regions)
        self.assertIsNone(row["panel_p"])
        path = self.panel / "linkage.tsv"
        path.write_text(path.read_text() + path.read_text().splitlines(True)[1])
        with self.assertRaisesRegex(ValueError, "duplicate link"):
            self.run_panel("bad")
        self.assertFalse((self.tmp / "bad").exists())

    def test_optional_unbalanced_runs_are_separate(self):
        for scenario in ("independent_runs_unbalanced", "shared_runs_unbalanced"):
            self.assertNotIn(scenario, bench.SCENARIOS)
            row = bench.replicate(scenario, 17, 0, 199)
            self.assertEqual(row["seed"], simulation_seed(scenario))
            self.assertEqual((row["persistence"], row["tests"]), (0.78, 5))
            self.assertEqual(row["shared_planted"], int(scenario.startswith("shared")))
            self.assertTrue(row["as_trained_regions"] and row["bs_trained_regions"])

    def test_benchmark_cli_truth_seed_schedule_and_non_overwrite(self):
        out = self.tmp / "bench"
        args = ("--out", out, "--seed", 17, "--replicates", 1, "--permutations", 199)
        for script in (SCRIPT, BENCH):
            flags = ["--permutations"] if script == SCRIPT else ["--permutations", "--replicates"]
            panel = ["--panel", self.panel] if script == SCRIPT else []
            for flag in flags:
                result = cli(self.tmp, script, *panel, "--out", out, flag, 0)
                self.assertEqual(result.returncode, 2)
                self.assertIn("positive", result.stderr)
                self.assertFalse(out.exists())
        result = cli(self.tmp, BENCH, *args)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(cli(self.tmp, BENCH, *args).returncode, 2)
        rows = table(out / "replicates.tsv")
        summary = table(out / "summary.tsv")
        for scenario, r, metrics in zip(bench.SCENARIOS, rows, summary, strict=True):
            self.assertEqual((r["scenario"], metrics["scenario"]), (scenario, scenario))
            seed = simulation_seed(scenario)
            self.assertEqual(int(r["seed"]), seed)
            self.assertEqual(int(r["permutation_seed"]), random.Random(repr((seed, "permutations"))).getrandbits(63))
            self.assertEqual(metrics["tested"], r["eligible"])
            self.assertEqual(metrics["supported"], r["supported"])
            self.assertEqual(metrics["false_positives"], r["supported"] if r["shared_planted"] == "0" else "NA")
        cases = {r["scenario"]: r for r in rows}
        for scenario in ("independent_runs", "shared_runs"):
            replay = bench.replicate(scenario, 17, 0, 199)
            for field, value in replay.items():
                self.assertEqual(cases[scenario][field], "NA" if value is None else str(value))
            self.assertEqual(replay["persistence"], 0.78)
            self.assertEqual(replay["eligible"], 1)
            self.assertEqual(replay["supported"], int(scenario == "shared_runs"))
        self.assertEqual(cases["ancestor_only"]["supported"], "1")
        self.assertEqual(cases["nested_one"]["supported"], "1")
        self.assertEqual(cases["independent_sister"]["supported"], "0")
        self.assertEqual(cases["reference_only"]["status"], "no_explicit_parent")
        for name in ("concentrated_sister", "concentrated_focal", "concentrated_reference"):
            self.assertEqual(cases[name]["status"], "concentrated")
            self.assertEqual(cases[name]["p"], "NA")


if __name__ == "__main__":
    unittest.main()
