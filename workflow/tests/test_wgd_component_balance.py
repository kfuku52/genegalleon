"""Offline checks of fractional matching, evidence, reports and benchmark."""

import math
import random
import sys
import unittest
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
from zipfile import ZipFile

from scipy.integrate import quad
from scipy.special import betaln

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "support")]
try:
    import benchmark_wgd_directional_enrichment as bench
    import wgd_component_balance as balance
    import wgd_directional_enrichment as tool
    from test_wgd_directional_enrichment import BIG, BOTH, MISS, ONE, panel, save, table
finally:
    del sys.path[:2]


def integral(w, losses):
    return quad(lambda x: (1 + x) ** w * (1 - x) ** losses, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]


class Mixture(unittest.TestCase):
    def test_closed_forms_and_fractional(self):
        for w, losses, value in [(0, 0, 1), (0, 1.25, 1 / 2.25), (1, 0, 1.5), (1, 1, 2 / 3), (2, 1, 11 / 12)]:
            self.assertAlmostEqual(balance.log_mixture(w, losses), math.log(value), places=14)
        for w, losses in [(0.1, 0), (0.25, 1.5), (2.75, 0.125), (3.25, 3.25), (40.5, 2.5), (1.25, 210.5)]:
            self.assertAlmostEqual(balance.log_mixture(w, losses), math.log(integral(w, losses)), places=11)
        for bad in (-1, math.inf, math.nan):
            with self.assertRaises(ValueError):
                balance.log_mixture(bad, 1)
            with self.assertRaises(ValueError):
                balance.log_mixture(1, bad)

    def test_extreme_tails(self):
        for losses in (1200.5, 1e5, 1e12, 1e100):
            # Integrate the binomial series using the moments of (1-x)^L.
            for w in (0.375, 1, 2.25):
                terms = [1]
                for i in range(10):
                    terms.append(terms[-1] * (w - i) / (losses + 2 + i))
                want = math.log(math.fsum(terms)) - math.log1p(losses)
                self.assertAlmostEqual(balance.log_mixture(w, losses), want, places=12)
        n = 1e8
        symmetric = math.exp(betaln(0.5, n + 1)) / 2
        for w, value in [(n, symmetric), (n + 1, symmetric + 1 / (2 * (n + 1)))]:
            self.assertAlmostEqual(balance.log_mixture(w, n), math.log(value), places=12)
        self.assertAlmostEqual(balance.log_mixture(n, 0), (n + 1) * math.log(2) - math.log1p(n))
        want = (n + 2) * math.log(2) - math.log1p(n) - math.log(n + 2)
        self.assertAlmostEqual(balance.log_mixture(n, 1), want)
        # The mode and its width can be closer to one and zero respectively
        # than a direct evaluation of (W-L)/(W+L) can distinguish.
        self.assertAlmostEqual(balance.log_mixture(1e100, 1e80) / 1e100, math.log(2), places=14)


def estimate(rows):
    unit = balance.Balance()
    for row in rows:
        unit.add(row, (*row.key, *sorted(row.chrom)))
    return unit.results("no_opportunities")


def edges(rows, prefix):
    """Small exact oracle with an explicit rational weight for every edge."""
    sides = defaultdict(lambda: ([], []))
    for i, row in enumerate(rows):
        key = (*row.key, *sorted(row.chrom)) if prefix == "balanced_chrom_" else row.key
        sides[key][int(not row.component)].append(i)
    mixed = [(a, b) for a, b in sides.values() if a and b]
    sizes = Counter(rows[i].component for a, _ in mixed for i in a)
    components, controls, totals = Counter(), Counter(), Counter()
    score = "strict_hit" if prefix == "balanced_strict_" else "hit"
    for cases, unlinked in mixed:
        weights = {i: Fraction(1, sizes[rows[i].component]) for i in cases}
        for i, a in weights.items():
            for j in unlinked:
                weight = a / max(len(unlinked), sum(weights.values()))
                components[rows[i].component] += weight
                controls[j] += weight
                x, y = getattr(rows[i], score), getattr(rows[j], score)
                totals["M"] += weight
                totals["case_hit_weight"] += weight * x
                totals["control_hit_weight"] += weight * y
                totals["W"] += weight * (x > y)
                totals["L"] += weight * (x < y)
    assert all(v <= 1 for v in (*components.values(), *controls.values()))
    return totals


class Matching(unittest.TestCase):
    def test_against_exact_edges(self):
        rng = random.Random(274)
        for _ in range(40):
            rows = []
            for _ in range(45):
                hit = rng.randrange(2)
                rows.append(
                    SimpleNamespace(
                        key=(2, rng.randrange(3)),
                        chrom=rng.sample("abc", 2),
                        component=rng.choice(["", "", "A", "B", "C", "D"]),
                        hit=hit,
                        strict_hit=hit * rng.randrange(2),
                    )
                )
            results = estimate(rows)
            rng.shuffle(rows)
            assert results == estimate(rows)
            for prefix, result in results.items():
                exact = edges(rows, prefix)
                for key in balance.WEIGHTS:
                    self.assertAlmostEqual(result[key], float(exact[key]), places=13)
            for row in rows:
                row.hit = 1 - row.hit
                row.strict_hit = 0
            reversed_scores = estimate(rows)
            for prefix in ("balanced_", "balanced_chrom_"):
                a, b = results[prefix], reversed_scores[prefix]
                assert (a["M"], a["W"], a["L"]) == (b["M"], b["L"], b["W"])

    def test_many_strata_and_log_bounds(self):
        unit = balance.Balance()
        for i in range(2000):
            key = (i + 1, 1)
            unit.add(SimpleNamespace(component=str(i), hit=1, strict_hit=0), (*key, "a", "b"))
            unit.add(SimpleNamespace(component="", hit=0, strict_hit=0), (*key, "a", "b"))
        results = unit.results("unused")
        r = results["balanced_"]
        assert r["mixed_strata"] == r["M"] == r["W"] == 2000
        assert r["p"] == 0 and r["log_p"] < -1000
        assert results["balanced_strict_"]["p"] == 1
        branch = SimpleNamespace(left={"A", "C"}, right={"B"})
        combined = tool.combine(branch, dict.fromkeys("ABC", r), 4, 20, {}, log_bounds=True)
        assert combined["p"] == 0 and combined["supported"] == 1
        self.assertAlmostEqual(combined["log_adjusted_p"], math.log(40) - r["log_e"])

    def test_dense_stratum(self):
        # 400 million conceptual edges reduce to three groups.
        unit = balance.Balance()
        key = (1, 1, "a", "b")
        for i in range(20_000):
            unit.add(SimpleNamespace(component="x" if i < 5000 else "y", hit=int(i < 5000), strict_hit=0), key)
            unit.add(SimpleNamespace(component="", hit=int(i % 4 == 0), strict_hit=0), key)
        assert len(unit.chrom[key]) == 3
        r = unit.results("unused")["balanced_"]
        assert r["cases"] == r["controls"] == 20_000
        assert (r["M"], r["W"], r["L"], r["difference"]) == (2, 0.75, 0.25, 0.25)


class Reports(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def report(self, name="out", seed=17, tests=None, raw="raw"):
        out = self.root / name
        tool.run(self.root, self.root / raw, self.root / "trees.zip", out, seed=seed, tests=tests)
        branches = {r["branch_id"]: r for r in table(out / "branches.tsv")}
        rows = table(out / "balance.tsv")
        species = table(out / "species.tsv")
        assert len(rows) == len(species) * 3
        assert [(r["branch_id"], r["species"], r["daughter"], r["variant"]) for r in rows] == [
            (s["branch_id"], s["species"], s["daughter"], p[:-1]) for s in species for p in balance.PREFIXES
        ]
        return branches["F"], {(r["species"], r["variant"]): r for r in rows if r["branch_id"] == "F"}

    def test_component_across_strata_and_depleted_controls(self):
        # a,b,c,z share one physical component. z has no matching control.
        single_miss = "((A1,A2),B1,S1,O1);"
        trees = dict(
            a=ONE,
            b=single_miss,
            c=BOTH,
            d=ONE,
            e=ONE,
            f=MISS,
            u=single_miss,
            v=BOTH,
            w=MISS,
            z="((A1,B1,D1),A2,(S1,O1));",
            y="((A1,A2),B1,B2,D1,S1,O1);",
        )
        panel(self.root, trees, {"A": "abcdefz"}, BIG)
        blocks = ["abcz", "d", "e", "f"]
        save(
            self.root / "raw/A.anchors",
            "".join("###\n" + "".join(f"A1.{og} A2.{og} 1\n" for og in block) for block in blocks),
        )
        bed = self.root / "bed/A.bed"
        lines = []
        for line in bed.read_text(encoding="utf-8-sig").splitlines():
            chrom, rest = line.split("\t", 1)
            og = rest[-1]
            arm = int(chrom[1]) ^ int(og in "uw")
            lines.append(f"c{arm + 2 * (og in 'fvw')}\t{rest}\n")
        save(bed, "".join(lines))
        branch, rows = self.report()
        # h=(1,0): A=8/3, m=1. h=(1,1): A=4/3, m=2.
        # Chromosome matching removes c, leaving k=2 for a,b.
        for variant, mass, case, control, w, losses, diff in [
            ("balanced", 7 / 3, 29 / 24, 2 / 3, 25 / 24, 1 / 2, 13 / 56),
            ("balanced_strict", 7 / 3, 1 / 3, 2 / 3, 1 / 6, 1 / 2, -1 / 7),
            ("balanced_chrom", 2, 5 / 6, 1 / 2, 5 / 6, 1 / 2, 1 / 6),
        ]:
            r = rows["A", variant]
            assert r["status"] == "tested" and r["available"] == "1"
            assert [int(r[k]) for k in ("cases", "controls", "mixed_strata", "components")] == [7, 4, 2, 4]
            assert r["mixed_cases"] == ("5" if variant == "balanced_chrom" else "6")
            assert r["mixed_controls"] == "3" and r["case_hits"] == ("1" if variant == "balanced_strict" else "5")
            expected = dict(
                M=mass,
                case_hit_weight=case,
                control_hit_weight=control,
                W=w,
                L=losses,
                case_rate=case / mass,
                control_rate=control / mass,
                difference=diff,
            )
            evidence = integral(w, losses)
            expected.update(log_e=math.log(evidence), p=min(1, 1 / evidence))
            for field, value in expected.items():
                self.assertAlmostEqual(float(r[field]), value, places=12)
            assert branch[variant + "_status"] == "missing_right" and branch[variant + "_supported"] == "0"
            assert rows["B", variant]["status"] == "missing_bed"

    def test_no_comparable_pairs(self):
        panel(self.root, {"a": BOTH, "b": "((A1,A2),B1,S1,O1);"}, {"A": "a", "B": "a"})
        branch, rows = self.report()
        for prefix in balance.PREFIXES:
            assert rows["A", prefix[:-1]]["status"] == "no_mixed_stratum"
            assert rows["B", prefix[:-1]]["status"] == "no_controls"
            for sp in "AB":
                r = rows[sp, prefix[:-1]]
                assert all(float(r[k]) == 0 for k in balance.WEIGHTS)
                assert all(r[k] == "NA" for k in ("case_rate", "control_rate", "difference", "log_e", "p", "log_p"))
                assert r["available"] == "0"
            assert branch[prefix + "status"] == "no_comparison"
            assert branch[prefix + "supported"] == "0" and branch[prefix + "p"] == "NA"

    def test_component_sizes_are_local_to_each_branch(self):
        trees = {
            "a": "((A1,B1),A2,(C1,S1,O1));",
            "b": "((A1,C1),A2,(B1,O1));",  # Lacks the sister of F.
            "u": "((A1,A2),B1,C1,S1,O1);",
        }
        panel(self.root, trees, {"A": "ab"}, BIG)
        save(self.root / "raw/A.anchors", "###\nA1.a A2.a 1\nA1.b A2.b 1\n")
        self.report()
        rows = {
            r["branch_id"]: r
            for r in table(self.root / "out/balance.tsv")
            if r["species"] == "A" and r["variant"] == "balanced"
        }
        for branch, cases, wins in [("F", 1, 1), ("l", 2, 0.5)]:
            r = rows[branch]
            assert int(r["mixed_cases"]) == cases and int(r["components"]) == 1
            assert float(r["M"]) == 1 and float(r["W"]) == wins

    def test_daughter_corrections(self):
        trees, links = {}, {s: [] for s in "ABC"}
        for sp, n, other in [("A", 12, "D1"), ("C", 1, "D1"), ("B", 13, "A1")]:
            for i in range(2 * n):
                og = f"{sp.lower()}{i}"
                if i < n:
                    links[sp].append(og)
                if i < n and sp != "C":
                    trees[og] = f"(({sp}1,{other}),{sp}2,(S1,O1));"
                else:
                    trees[og] = f"(({sp}1,{sp}2),{other},S1,O1);"
        panel(self.root, trees, links, BIG)
        branch, rows = self.report(tests=20)
        assert rows["C", "balanced"]["available"] == "1" and float(rows["C", "balanced"]["p"]) == 1
        assert branch["balanced_left_available"] == "2" and branch["balanced_right_available"] == "1"
        left, right = 2 * 13 / (2**13 - 1), 14 / (2**14 - 1)
        for field, value in dict(left_p=left, right_p=right, p=left, panel_p=4 * left, adjusted_p=20 * left).items():
            self.assertAlmostEqual(float(branch["balanced_" + field]), value)
            self.assertAlmostEqual(float(branch["balanced_log_" + field]), math.log(value))
        assert branch["balanced_supported"] == "0" and float(branch["balanced_strict_p"]) == 1
        assert self.report("default")[0]["balanced_supported"] == "1"

    def test_seed_and_input_order(self):
        bench.generate(self.root, "mixed_components", random.Random("mixed_components/1"))
        original, rows = self.report(seed=1, raw="anchors")
        for sp in "AB":
            assert int(rows[sp, "balanced"]["components"]) == bench.MIXED_BLOCKS
        pairs = table(self.root / "out/pairs.tsv")
        groups = defaultdict(set)
        for row in pairs:
            if row["component"] and row["branch_id"] == "F":
                groups[row["component"]].add(row["hit"])
        assert len(groups) == 2 * bench.MIXED_BLOCKS and all(len(g) == 2 for g in groups.values())

        rng = random.Random(8)
        for path in [*self.root.glob("*.tsv"), *self.root.glob("bed/*.bed")]:
            lines = path.read_text().splitlines()
            header = [lines.pop(0)] if path.suffix == ".tsv" else []
            rng.shuffle(lines)
            save(path, "\n".join(header + lines) + "\n")
        for path in self.root.glob("anchors/*.anchors"):
            blocks = path.read_text().split("###\n")[1:]
            rng.shuffle(blocks)
            save(path, "".join("###\n" + block for block in blocks))
        path = self.root / "trees.zip"
        with ZipFile(path) as archive:
            entries = [(name, archive.read(name)) for name in reversed(archive.namelist())]
        with ZipFile(path, "w") as archive:
            for name, body in entries:
                archive.writestr(name, body)
        changed, _ = self.report("shuffled", seed=17, raw="anchors")
        assert changed["case_hits"] != original["case_hits"]
        assert (self.root / "out/balance.tsv").read_bytes() == (self.root / "shuffled/balance.tsv").read_bytes()
        for prefix in balance.PREFIXES:
            assert all(changed[prefix + k] == original[prefix + k] for k in tool.BALANCED_BRANCH)

    def test_benchmark(self):
        snapshots = []
        generate = bench.generate

        def capture(root, scenario, rng):
            totals = generate(root, scenario, rng)
            snapshots.append({p.relative_to(root): p.read_bytes() for p in root.rglob("*") if p.is_file()})
            return totals

        with patch.object(bench, "generate", capture):
            a, b = [bench.replicate(seed, "mixed_components", 1, 20)[1] for seed in (1, 17)]
        assert snapshots[0] == snapshots[1] and a["p"] != b["p"]
        assert all(a[k] == b[k] for k in a if k.startswith("balanced_"))

        out = self.root / "bench"
        bench.benchmark(27, 2, 20, out)
        detail = table(out / "replicates.tsv")
        summary = table(out / "summary.tsv")
        assert len(summary) == len(bench.SCENARIOS) >= 13 and len(detail) == 2 * len(summary)
        for s in summary:
            rows = [r for r in detail if r["scenario"] == s["scenario"]]
            for prefix in balance.PREFIXES:
                n = sum(r[prefix + "p"] != "NA" for r in rows)
                support = sum(int(r[prefix + "supported"]) for r in rows)
                assert int(s[prefix + "tested"]) == n and int(s[prefix + "supported"]) == support
                assert s[prefix + "support_rate"] == (str(support / n) if n else "NA")
                for r in rows:
                    adjusted = r[prefix + "adjusted_p"]
                    assert int(r[prefix + "supported"]) == (adjusted != "NA" and float(adjusted) <= 0.05)
            if s["scenario"] == "chromosome_error":
                for r in rows:
                    assert float(r["balanced_W"]) > float(r["balanced_L"])
                    assert float(r["balanced_chrom_W"]) == float(r["balanced_chrom_L"]) == 0
                    assert float(r["balanced_chrom_p"]) == 1
            if s["scenario"] in ("inaccessible_controls", "missing_controls"):
                assert all(s[p + "tested"] == "0" for p in balance.PREFIXES)


if __name__ == "__main__":
    unittest.main()
