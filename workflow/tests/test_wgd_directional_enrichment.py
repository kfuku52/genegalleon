"""Offline file tests with independent clade and conditional randomization oracles."""

import hashlib
import math
import random
import re
import subprocess
import sys
import unittest
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "support" / "wgd_directional_enrichment.py"
BENCH = HERE / "benchmark_wgd_directional_enrichment.py"
sys.path.insert(0, str(SCRIPT.parent))
sys.path.insert(0, str(HERE))
try:
    import benchmark_wgd_directional_enrichment as bench
    import wgd_directional_enrichment as tool
    import wgd_directional_pairs as pairs
finally:
    del sys.path[:2]

ONE = "((A1,B1),A2,(O1,S1));"
BOTH = "[&R](('A1':.5,B1)94,(A2,B2),(S1,O1));"
MISS = "((A1,A2),(B1,B2),S1,O1);"
BIG = {"F": "ABCD", "l": "AC", "r": "BD", "P": "ABCDS"}


def save(path, text):
    path.write_text(text, encoding="utf-8-sig")


def panel(root, trees, links, groups=None, extra=()):
    groups = dict({"F": "AB", "P": "ABS"} if groups is None else groups)
    species = "ABCDSO" if "l" in groups else "ABSO"
    groups.update({s: s for s in species})
    (root / "bed").mkdir()
    (root / "raw").mkdir()
    save(
        root / "hierarchy_branches.tsv",
        "branch_id\tdescendant_taxa\n" + "".join(f"{k}\t{', '.join(v)}\n" for k, v in groups.items()),
    )
    members = ["Orthogroup\t" + "\t".join(species)]
    beds = {s: [] for s in links}
    with ZipFile(root / "trees.zip", "w") as archive:
        for i, (og, tree) in enumerate(trees.items()):
            row = [og]
            for s in species:
                genes = [f"{s}{k}.{og}" for k in range(1, 4 if (s, og) in extra else 3)]
                row.append(", ".join(reversed(genes)))
                if s in links:
                    for j, gene in enumerate(genes):
                        beds[s].append(f"c{j}\t{2 * i}\t{2 * i + 1}\t{gene}\n")
            members.append("\t".join(row))
            if tree:
                text = re.sub(r"[A-Z][123]", r"\g<0>." + og, tree)
                archive.writestr(f"sub/{og}_root.nwk", text.encode("utf-8-sig"))
    save(root / "MCL_Orthogroups.tsv", "\n".join(members) + "\n")
    for s, cases in links.items():
        save(root / f"bed/{s}.bed", "".join(beds[s]))
        save(root / f"raw/{s}.anchors", "".join(f"###\n{s}1.{og} {s}2.{og} 1\n" for og in cases))


def table(path):
    keys, *rows = [s.split("\t") for s in path.read_text(encoding="utf-8").splitlines()]
    assert len(set(keys)) == len(keys)
    return [dict(zip(keys, row, strict=True)) for row in rows]


def files(root):
    return {p.name: p.read_bytes() for p in root.iterdir()}


def brute(groups):
    # Enumerate equally likely subsets, retaining multiplicity even for identical labels.
    laws = [[sum(c) for c in combinations(a + b, len(a))] for a, b in groups]
    scores = list(map(sum, product(*laws)))
    observed = sum(sum(a) for a, b in groups)
    return sum(x >= observed for x in scores) / len(scores), sum(scores) / len(scores)


class Directional(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.raw = self.root / "raw"
        self.zip = self.root / "trees.zip"
        self.out = self.root / "out"

    def run_tool(self, name="out", **kwargs):
        out = self.root / name
        tool.run(self.root, self.raw, self.zip, out, **kwargs)
        b, s, m, p = [table(out / f"{t}.tsv") for t in ("branches", "species", "strata", "pairs")]
        assert len({r["branch_id"] for r in b}) == len(b)
        assert len({(r["branch_id"], r["species"], r["og_id"]) for r in p}) == len(p)
        hits = [(r["species"], r["og_id"]) for r in p if int(r["hit"])]
        assert len(set(hits)) == len(hits)
        for r in b + s:
            physical = int(r["physical_cases"]) + int(r["physical_controls"])
            gaps = ("no_physical_input", "missing_locus", "same_chrom", "rejected_only")
            assert int(r["two_copy_ogs"]) == physical + sum(int(r[k]) for k in gaps)
            assert physical == sum(int(r[k]) for k in ("observed_pairs", "missing_tree", "missing_copy"))
        for r in m:
            assert int(r["n"]) == int(r["cases"]) + int(r["controls"])
            assert int(r["hits"]) == int(r["case_hits"]) + int(r["control_hits"])
            assert float(r["expected"]) == int(r["cases"]) * int(r["hits"]) / int(r["n"])
        return {r["branch_id"]: r for r in b}, {r["species"]: r for r in s if r["branch_id"] == "F"}, m, p

    def reject(self, **kwargs):
        with self.assertRaises((ValueError, OSError)):
            self.run_tool(**kwargs)
        assert not self.out.exists()

    def test_random_full_clades(self):
        rng = random.Random(734)
        tips = "A1 A2 B1 B2 B3 C1 S1 S2 O1 O2".split()
        owners = {g: ("g", g[0]) for g in tips}
        for _ in range(300):
            nodes = [(t, {t}) for t in tips]
            clades = []
            while len(nodes) > 1:
                rng.shuffle(nodes)
                kids = [nodes.pop() for _ in range(min(len(nodes), rng.choice([2, 2, 3, 4])))]
                for _, side in kids:
                    clades.append(set(tips) - side if "O1" in side else side)
                nodes.append(("(" + ",".join(t for t, s in kids) + ")", set.union(*(s for t, s in kids))))
            c = min((s for s in clades if {"A1", "A2"} <= s), key=len)
            x, y = [max((s for s in clades if s < c and g in s), key=len) for g in ("A1", "A2")]
            expected = [{g[0] for g in s} for s in (c, x, y)]
            rest = ",".join(t for t, s in reversed(kids[1:]))
            for tree in (nodes[0][0], f"({kids[0][0]},({rest}))"):
                actual = pairs.fork(pairs.FamilyTree(tree + ";", "g", owners), "A1", "A2", "O1")
                assert actual == (*expected, x | y == c)

    def test_opportunities(self):
        trees = {
            "one": ONE,
            "both": BOTH,
            "other": "((A1,D1),(B1,A2),(O1,S1));",
            "extra": "(((A1,C1),B1),A2,(B2,C2,S1,O1));",
            "third": "((A1,B1),(A2,B2),B3,(O1,S1));",
            "same": MISS,
            "old": "(((A1,B1),S1),((A2,B2),S2),O1);",
            "outside": "((A1,B1,O2),A2,(O1,S1));",
            "lower": "((A1,C1),(C2,A2),(B1,(S1,O1)));",
            "o": "((A1,B1),A2,S1);",
            "s": "((A1,B1),A2,O1);",
            "opp": "(A1,A2,S1,O1);",
            "copy": "(A1,B1,S1,O1);",
            "absent": None,
        }
        panel(self.root, trees, {"A": trees}, BIG, [("B", "third")])
        with patch.object(pairs, "FamilyTree", wraps=pairs.FamilyTree) as parse:
            b, s, _, rows = self.run_tool()
        assert parse.call_count == len(trees) - 1
        f = {r["og_id"]: r for r in rows if r["branch_id"] == "F"}
        assert set(f) == set(trees) - {"o", "s", "opp", "copy", "absent"}
        assert {k for k, r in f.items() if int(r["hit"])} == {"one", "both", "other", "extra"}
        assert {k for k, r in f.items() if int(r["strict_hit"])} == {"both", "other"}
        assert f["third"]["binary_fork"] == "0" and f["old"]["sister_in_clade"] == "1"
        assert f["outside"]["outside_in_clade"] == "1"
        assert any(r["og_id"] == "lower" and r["branch_id"] == "l" and int(r["hit"]) for r in rows)
        assert all(s["A"][k] == "1" for k in (*tool.MISSING, "missing_copy", "missing_tree"))
        assert b["P"]["status"] == "no_outgroup" and b["F"]["status"] == "no_comparison"
        assert b["F"]["supported"] == "0" and b["F"]["p"] == "NA"

    def test_exact_and_corrections(self):
        trees, links = {}, {s: [] for s in "ABC"}
        cells = [([1] * 4, [0] * 4), ([1, 1, 0], [1, 0, 0]), ([1, 1], [0, 0]), ([1], [])]
        for sp, groups in [("A", cells), ("C", [([0], [0])]), ("B", [([1] * 5, [0] * 5)])]:
            for i, (cases, controls) in enumerate(groups):
                opposite = ["D1", "D1,D2", "D1,B1", "D1,D2,B1"][i] if sp != "B" else "A1"
                for j, hit in enumerate(cases + controls):
                    og = f"g{len(trees)}"
                    if j < len(cases):
                        links[sp].append(og)
                    x, y = f"{sp}1", f"{sp}2"
                    trees[og] = f"(({x},{opposite}),{y},(S1,O1));" if hit else f"(({x},{y}),{opposite},S1,O1);"
        panel(self.root, trees, links, BIG)
        b, s, margins, _ = self.run_tool(tests=20)
        a, expected = brute(cells)
        assert math.isclose(float(s["A"]["p"]), a) and float(s["A"]["expected"]) == expected
        assert s["A"]["mixed_strata"] == "3" and s["C"]["p"] == "1.0"
        f = b["F"]
        assert f["left_available"] == "2" and f["right_available"] == "1"
        p = max(2 * a, 1 / math.comb(10, 5))
        for k, value in dict(left_p=2 * a, right_p=1 / 252, p=p, panel_p=4 * p, adjusted_p=20 * p).items():
            self.assertAlmostEqual(float(f[k]), value)
        assert f["supported"] == "0" and f["strict_p"] == "1.0"
        assert self.run_tool("default")[0]["F"]["supported"] == "1"
        rows = [r for r in margins if (r["branch_id"], r["species"], r["comparison"]) == ("F", "A", "primary")]
        assert [(int(r["cases"]), int(r["case_hits"]), int(r["controls"]), int(r["control_hits"])) for r in rows] == [
            (len(x), sum(x), len(y), sum(y)) for x, y in cells
        ]

    def test_physical_components_and_selection(self):
        trees = dict.fromkeys("abcdefgmuv", ONE)
        trees.update(b=MISS, u=MISS, v="((A1,B1),A2,O1);")
        panel(self.root, trees, {"A": "a"}, extra=[("A", "m")])
        bed = self.root / "bed/A.bed"
        lines = bed.read_text(encoding="utf-8-sig").splitlines()
        save(
            bed,
            "c0\t0\t1\t0extra\n"
            + "".join((s.replace("c0", "c1") if "A1.f" in s else s) + "\n" for s in lines if "A1.g" not in s),
        )
        blocks = [
            "A1.a A2.a 1\nA1.b A2.b 1",
            "A2.b A1.u 1",
            "A1.u A2.c 1\n0extra A2.c 1",
            "A1.c A2.c 1\nA1.v A2.v 1",
            "A2.d A1.d 2",
            "A1.d A2.d 1",
            "A1.m A2.m 1",
            "A1.e A2.e 1\nA2.b A1.b 1\nA1.d A2.d 1",
        ]
        raw = self.raw / "A.anchors"
        save(raw, "".join(f"###\n{x}\n" for x in blocks))
        b, s, _, rows = self.run_tool()
        by_og = {r["og_id"]: r for r in rows}
        assert set(by_og) == set("abcdu")
        assert {by_og[k]["component"] for k in "abc"} == {"0extra"}
        assert by_og["d"]["component"] == "A1.d" and by_og["u"]["anchored"] == "0"

        def rank(og):
            return hashlib.sha256(b"17\0A\0" + og.encode()).digest()

        assert sorted("abcv", key=rank)[:2] == ["v", "b"]  # v lacks S, b is a miss
        assert {k for k, r in by_og.items() if int(r["chosen"])} == {"b", "d"}
        assert [s["A"][k] for k in ("cases", "case_hits", "all_cases", "all_case_hits")] == ["2", "1", "4", "3"]
        assert all(b["F"][k] == "1" for k in ("rejected_only", "invalid_arms", "same_chrom", "missing_locus"))
        assert s["A"]["two_copy_ogs"] == "9" and s["B"]["no_physical_input"] == "10"
        assert {r["og_id"] for r in self.run_tool("new", seed=1)[3] if int(r["chosen"])} == {"a", "d"}
        save(raw, "".join(f"###\n{x}\n" for x in reversed(blocks)))
        for path in (bed, self.root / "MCL_Orthogroups.tsv", self.root / "hierarchy_branches.tsv"):
            lines = path.read_text(encoding="utf-8-sig").splitlines()
            save(path, "\n".join(lines[:1] + lines[:0:-1]) + "\n")
        self.run_tool("repeat")
        assert files(self.out) == files(self.root / "repeat")

    def test_selection_is_local_to_branch(self):
        trees = {"a": "((A1,C1),A2,(B1,S1,O1));", "b": ONE, "v": "((A1,C1),A2,(B1,O1));"}
        panel(self.root, trees, {"A": trees}, BIG)
        save(self.raw / "A.anchors", "###\n" + "".join(f"A1.{k} A2.{k} 1\n" for k in trees))
        _, _, _, rows = self.run_tool()
        assert all(r["reference"] == "O1." + r["og_id"] for r in rows)
        assert {(r["branch_id"], r["og_id"]) for r in rows if int(r["chosen"])} == {("l", "v"), ("F", "b")}

    def test_chromosome_pairs(self):
        panel(self.root, {"a": BOTH, "b": MISS}, {"A": "a", "B": "a"})
        for sp in "AB":
            bed = self.root / f"bed/{sp}.bed"
            lines = bed.read_text(encoding="utf-8-sig").splitlines()
            lines[2] = lines[2].replace("c0", "c1")
            lines[3] = lines[3].replace("c1", "c0" if sp == "A" else "c2")
            save(bed, "\n".join(lines) + "\n")
        b, s, _, _ = self.run_tool()
        assert s["A"]["chrom_p"] == s["A"]["p"] and s["B"]["chrom_status"] == "no_mixed_stratum"
        assert b["F"]["chrom_p"] == "NA" and b["F"]["chrom_status"] == "missing_right"
        assert float(b["F"]["p"]) == 0.5 and b["F"]["chrom_supported"] == "0"

    def test_empty_missing_and_hierarchy(self):
        panel(self.root, {"a": BOTH, "b": MISS}, {"A": "a", "B": "a"})
        a, b = (self.raw / f"{s}.anchors" for s in "AB")
        b.write_bytes(b"")
        branches, species, _, p = self.run_tool("zero")
        assert len(p) == 2 and species["B"]["status"] == "empty_anchors"
        assert all(r["empty_anchors"] == "B" and r["missing_anchors"] == "O,S" for r in branches.values())
        assert branches["F"]["left_p"] != "NA" and branches["F"]["adjusted_p"] == "NA"
        self.reject(tests=1)
        h = self.root / "hierarchy_branches.tsv"
        lines = h.read_text(encoding="utf-8-sig").splitlines()
        save(h, "\n".join(lines[:2] + lines[3:]))
        assert self.run_tool("unresolved")[0]["F"]["status"] == "unresolved_parent"
        save(h, "\n".join(lines[:1] + lines[2:]))
        assert self.run_tool("multi")[0]["P"]["status"] == "unresolved_daughters"
        save(h, "\n".join(lines[:1] + lines[3:] + ["root\tA,B,S,O"]))
        tips, s, m, p = self.run_tool("tips")
        assert set(tips) == set("ABSO") and not (s or m or p)
        assert all(r["status"] == "tip" and r["tests"] == "1" and r["p"] == "NA" for r in tips.values())
        self.reject(tests=0)
        for bad in (b"", b"###\n", b"# only\n", b" \n", b"\xef\xbb\xbf"):
            a.write_bytes(bad)
            self.reject()

    def test_reject_invalid_even_unused_trees(self):
        panel(self.root, {"g": ONE, "z": MISS}, {"A": "g"}, extra=[("A", "z")])
        for path, old, new in [
            ("raw/A.anchors", "A1.g", "B1.g"),
            ("raw/A.anchors", "A1.g", "absent"),
            ("bed/A.bed", "A1.g", "A2.g"),
            ("MCL_Orthogroups.tsv", "A2.g", "B2.g"),
            ("hierarchy_branches.tsv", "A, B", "A, O"),
        ]:
            file = self.root / path
            original = file.read_text(encoding="utf-8-sig")
            save(file, original.replace(old, new, 1))
            self.reject()
            save(file, original)
        for filename, body in [
            ("g", "A1.g;"),
            ("../z", "A1.z;"),
            ("z", ""),
            ("z", "(A1.z,A1.z);"),
            ("z", "(A1.g);"),
            ("z", "(A1.z); trailing"),
        ]:
            with ZipFile(self.zip, "w") as archive:
                archive.writestr("g_root.nwk", "(A1.g,A2.g,B1.g,O1.g,S1.g);")
                archive.writestr(f"sub/{filename}_root.nwk", body)
            self.reject()

    def test_cli_no_clobber(self):
        panel(self.root, {"g": BOTH}, {"A": "g"})
        args = [
            sys.executable,
            SCRIPT,
            "--panel",
            self.root,
            "--anchors",
            self.raw,
            "--gene-trees",
            self.zip,
            "--out",
            self.out,
        ]
        subprocess.run(args, check=True)
        assert {r["seed"] for r in table(self.out / "branches.tsv")} == {"17"}
        before = files(self.out)
        result = subprocess.run(args, capture_output=True)
        assert result.returncode == 2 and b"already exists" in result.stderr
        assert files(self.out) == before
        (self.root / "link").symlink_to(self.root / "absent")
        with self.assertRaises(FileExistsError):
            self.run_tool("link")

    def test_benchmark(self):
        subprocess.run(
            [sys.executable, BENCH, "--seed", "27", "--replicates", "2", "--tests", "20", "--out", self.out], check=True
        )
        bench.benchmark(27, 2, 20, self.root / "repeat")
        assert files(self.out) == files(self.root / "repeat")
        rows = table(self.out / "replicates.tsv")
        for r in rows:
            assert r["seed"] == "27" and r["truth"] == bench.SCENARIOS[r["scenario"]]
            if r["scenario"] in bench.CLUSTERED:
                assert int(r["erroneous_families"]) == int(r["all_case_hits"]) > 0
                assert r["true_case_hits"] == "0"
            if r["scenario"] in ("different_families", "replicated_both"):
                assert int(r["shared_families"]) == (48 if r["scenario"] == "replicated_both" else 0)
        summary = {r["scenario"]: r for r in table(self.out / "summary.tsv")}
        assert len(rows) == 2 * len(summary) and set(summary) == set(bench.SCENARIOS)
        for name, total in summary.items():
            group = [r for r in rows if r["scenario"] == name]
            assert [r["replicate"] for r in group] == ["1", "2"]
            for p in tool.VARIANTS:
                assert int(total[p + "tested"]) == sum(r[p + "p"] != "NA" for r in group)
                assert int(total[p + "supported"]) == sum(int(r[p + "supported"]) for r in group)
        for key in (
            "different_families",
            "singleton_opposite",
            "replicated_both",
            "across_components",
            "systematic_error",
            "chromosome_error",
        ):
            assert summary[key]["supported"] == "2"
        assert summary["within_components"]["all_supported"] == "2"
        assert (
            summary["singleton_opposite"]["strict_supported"] == summary["chromosome_error"]["chrom_supported"] == "0"
        )
        for key in ("within_components", "one_side", "older"):
            assert summary[key]["supported"] == "0"
        for key in ("missing_controls", "inaccessible_controls"):
            assert summary[key]["tested"] == "0"
        for n, tests in [(0, 2), (1, 1)]:
            with self.assertRaises(ValueError):
                bench.benchmark(17, n, tests, self.root / "bad")
            assert not (self.root / "bad").exists()


if __name__ == "__main__":
    unittest.main()
