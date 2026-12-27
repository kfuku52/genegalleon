"""Generated panels for the physical quartet origin diagnostic."""

import random
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "support" / "wgd_quartet_origins.py"
BENCH = HERE / "benchmark_wgd_quartet_origins.py"
sys.path[:0] = [str(HERE), str(SCRIPT.parent)]
try:
    import wgd_quartet_origins as tool
    import wgd_shared_quartets as shared
    from test_wgd_shared_quartets import OLD, RECENT, Q, panel, save, table
finally:
    del sys.path[:2]


P, G, H = "near:9", "far@22", "id-0"
GROUPS = {Q: "AB", P: "SAB", G: "TSAB", H: "UTSAB"}
WIDE = {Q: "ABCD", "left": "AC", "right": "BD", P: "ABCDS", G: "ABCDST", H: "ABCDSTU"}
LEFT, RIGHT = "((A1,B2),S2)", "((A2,B1),S1)"
PARENT = f"({LEFT},{RIGHT},(T1,O1));"
BOTH = f"(({LEFT},T1),({RIGHT},T2),(U1,O1));"
CLASH = "((((A1,B1),S1),S2),(((A2,B2),T1),T2),(U1,O1));"


def fields(row, keys):
    return tuple(row[k] for k in keys.split())


def subset(path, name):
    return [r for r in table(path / f"{name}.tsv") if r["branch_id"] == Q]


class Origins(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.raw = self.root / "anchors"
        self.zip = self.root / "trees.zip"
        self.out = self.root / "out"
        self.hierarchy = self.root / "hierarchy_branches.tsv"

    def build(self, trees, linked="ABST", extra="", groups=GROUPS):
        panel(self.root, trees, "ABSTUO", groups, linked, extra)

    def report(self, name="out"):
        out = self.root / name
        tool.run(self.root, self.raw, self.zip, out)
        rows = subset(out, "pairs")
        families = {r["og_id"]: r for r in subset(out, "families")}
        (branch,) = subset(out, "branches")
        self.assertEqual(int(branch["quartets"]), len(rows))
        self.assertEqual(int(branch["families"]), len(families))
        return {r["og_id"]: r for r in rows}, families, branch

    def reject(self):
        with self.assertRaises((OSError, ValueError)):
            tool.run(self.root, self.raw, self.zip, self.out)
        self.assertFalse(self.out.exists())

    def test_shared_start_and_one_read(self):
        trees = {
            "local": RECENT,
            "two": BOTH,
            "old": OLD,
            "clash": CLASH,
            "missing": None,
            "lost": "(B1,A1,A2,S1,T1,O1);",
            "same": "((A1,A2),(B1,B2),O1);",
            "star": "(A1,A2,B1,B2,S1,O1);",
            "bare": "((A1,B1),A2,B2);",
        }
        self.build(trees)
        with (
            patch.object(tool, "FamilyTree", wraps=tool.FamilyTree) as parse,
            patch.object(ZipFile, "read", autospec=True, side_effect=ZipFile.read) as reads,
        ):
            p, f, b = self.report()
        self.assertEqual(parse.call_count, len(trees) - 1)
        self.assertEqual(reads.call_count, parse.call_count)
        baseline = self.root / "shared"
        shared.run(self.root, self.raw, self.zip, baseline)
        old = table(baseline / "pairs.tsv")
        new = table(self.out / "pairs.tsv")
        self.assertEqual(old, [{k: r[k] for k in old[0]} for r in new])
        self.assertEqual(fields(p["lost"], "state missing_genes"), ("missing_copy", "B2.lost"))
        self.assertEqual(f["missing"]["category"], "unresolved")
        self.assertEqual(fields(b, "same_species unresolved untested"), ("1", "1", "2"))
        self.assertEqual(fields(p["local"], "outcome origin_branch_id distance"), ("local", Q, "0"))

    def test_orientation_rerooting_and_all_witnesses(self):
        self.build(
            {
                "two": BOTH,
                "root": "[&R](O1,(U1,((T2,(S1,(B1,A2))),(T1,(S2,(B2,A1))))));",
                "swap": "[&U]((O1,U1),((S1,(A2,B1)),T2),(T1,((B2,A1),S2)));",
                "one": PARENT,
                "clash": CLASH,
            }
        )
        p, _, b = self.report()
        for key in ("two", "swap", "root"):
            r = p[key]
            self.assertEqual(fields(r, "outcome origin_branch_id distance continuity"), ("older", G, "2", "continuous"))
            self.assertEqual(fields(r, "anchor_species anchor_steps gap_steps"), ("S,T", "1,2", ""))
            self.assertEqual(r["anchor_gene1"], f"S2.{key},T1.{key}")
            self.assertEqual(r["anchor_gene2"], f"S1.{key},T2.{key}")
            self.assertEqual(fields(r, "arm1_split arm2_split arms_split"), ("1", "1", "1"))
        self.assertEqual(fields(p["one"], "origin_branch_id distance"), (P, "1"))
        self.assertEqual(fields(p["clash"], "anchor_species outcome origin_branch_id"), ("S,T", "conflict", ""))
        self.assertEqual(
            fields(b, "older_only_ogs continuous_only_ogs direct_parent_ogs conflict_ogs"), ("4", "4", "1", "1")
        )
        origins = subset(self.out, "origins")
        self.assertEqual({r["origin_branch_id"]: r["older_only_ogs"] for r in origins}, {P: "1", G: "3"})

    def test_same_sibling_multiple_physical_pairs(self):
        panel(self.root, {"z": BOTH}, "ABSTUO", {Q: "AB", "other": "ST", G: "ABST", H: "ABSTU"}, "ABST", "T")
        p, f, b = self.report()
        self.assertEqual(fields(p["z"], "anchor_species anchor_steps distance"), ("S,T", "1,1", "1"))
        self.assertEqual(fields(p["z"], "exact_2x2 exact_all anchor_copies"), ("1", "0", "2,3"))
        self.assertEqual(f["z"]["exact_category"], "")
        self.assertEqual(fields(b, "older_only_ogs exact_families"), ("1", "0"))

    def test_independent_set_projections(self):
        rng = random.Random(430)
        trees, expected = {}, {}
        tips = set("A1 A2 B1 B2 S1 S2 T1 T2 U1 O1".split())
        for i in range(200):
            x, y = {"A1", "B1"}, {"A2", "B2"}
            nodes = [("(A1,B1)", x), ("(A2,B2)", y)]
            nodes += [(g, {g}) for g in sorted(tips - x - y)]
            sides = []
            while len(nodes) > 1:
                rng.shuffle(nodes)
                children = [nodes.pop() for _ in range(min(len(nodes), rng.choice([2, 2, 2, 3])))]
                union = set()
                for _, side in children:
                    sides.extend((side, tips - side))
                    union |= side
                nodes.append(("(" + ",".join(n for n, _ in children) + ")", union))
            trees[str(i)] = nodes[0][0] + ";"
            central = [s for s in sides if x <= s and not y & s]
            hits = {}
            for sp in "ST":
                pair = {sp + "1", sp + "2"}
                for side in central:
                    if len(pair & side) == 1:
                        hits[sp] = pair
                        x = x | (pair & side)
                        y = y | (pair - side)
                        break
            if not any(x <= s and not y & s for s in central):
                outcome = "conflict"
            else:
                # Project each side explicitly, dropping unwitnessed internal genes.
                external = tips - x - y
                if "T" in hits:
                    external = {"U1", "O1"}
                retained = x | y | external
                splits = [s & retained for s in sides]
                outcome = "older" if hits else "local"
                if not (x in splits and y in splits and x | y in splits):
                    outcome = "inherited_unplaced" if hits else "unresolved"
            expected[str(i)] = (outcome, ",".join(hits))
        self.build(trees)
        p, _, _ = self.report()
        self.assertEqual({key: fields(r, "outcome anchor_species") for key, r in p.items()}, expected)

    def test_joint_splits_and_missing_external(self):
        self.build(
            {
                "no_s": f"({LEFT},{RIGHT},O1);",
                "no_o": f"({LEFT},{RIGHT},T1);",
                "none": f"({LEFT},{RIGHT});",
                "middle": f"({LEFT},{RIGHT},T1,O1);",
                "arm": f"(((A1,B2),S2,(T1,O1)),{RIGHT});",
                "second_o": f"((((A1,O2),B2),S2),{RIGHT},(T1,O1));",
                "second_s": f"((((A1,T2),B2),S2),{RIGHT},(T1,O1));",
                "unused": f"(((((A1,A3),S3),B2),S2),{RIGHT},(T1,O1));",
            },
            linked="ABS",
            extra="AS",
        )
        p, _, b = self.report()
        for key in ("no_s", "none", "no_o"):
            self.assertEqual(p[key]["reason"], "no_outgroup" if key == "no_o" else "missing_sister")
        flags = "arm1_split arm2_split arms_split"
        self.assertEqual(fields(p["middle"], flags), ("1", "1", "0"))
        self.assertEqual(fields(p["arm"], flags), ("0", "1", "1"))
        self.assertEqual(fields(p["unused"], "origin_branch_id exact_all"), (P, "0"))
        for k, r in p.items():
            if k != "unused":
                self.assertEqual(
                    fields(r, "outcome candidate_branch_id origin_branch_id"), ("inherited_unplaced", P, "")
                )
        self.assertEqual(fields(b, "inherited_unplaced older_only_ogs"), ("7", "1"))

    def test_gap_and_sequence_only_missing_bed_empty_missing_or_ambiguous_link(self):
        self.build({"both": BOTH, "near": PARENT}, extra="S")
        link = self.raw / "S.anchors"
        original = link.read_bytes()
        save(link, link.read_text(encoding="utf-8-sig") + "###\nS1.both S3.both 1\n###\nS1.near S3.near 1\n")
        for case in ("ambiguous", "empty", "absent", "no_bed"):
            if case == "empty":
                link.write_bytes(b"")
            if case == "absent":
                link.unlink()
            if case == "no_bed":
                link.write_bytes(original)
                (self.root / "bed/S.bed").unlink()
            p, _, b = self.report(case)
            self.assertEqual(b["empty_anchors"], "S" if case == "empty" else "")
            self.assertEqual(b["missing_anchors"], "O,S,U" if case == "absent" else "O,U")
            self.assertEqual("S" in b["missing_beds"], case == "no_bed")
            self.assertEqual(
                fields(p["near"], "state reason outcome anchor_species"),
                ("inherited", "sequence_only", "unresolved", ""),
            )
            self.assertEqual(
                fields(p["both"], "origin_branch_id anchor_species anchor_steps exact_all"), (G, "T", "2", "1")
            )
            self.assertEqual(fields(p["both"], "gap_steps gap_sister_ids continuity"), ("1", "tip:S", "gapped"))
            self.assertEqual(fields(b, "continuous_only_ogs gapped_only_ogs"), ("0", "1"))
        (self.raw / "A.anchors").write_bytes(b"")
        self.assertEqual(self.report("no_a")[2]["quartets"], "0")

    def test_distant_witness_across_two_unsampled_steps(self):
        groups = {**GROUPS, "top": "ABSTUV"}
        panel(self.root, {"g": "((A1,B1,U2),(A2,B2,U1),(V1,O1));"}, "ABSTUVO", groups, "ABU")
        p, _, _ = self.report()
        self.assertEqual(
            fields(p["g"], "state origin_branch_id distance anchor_species"), ("missing_sister", H, "3", "U")
        )
        self.assertEqual(fields(p["g"], "continuity gap_steps gap_sister_ids"), ("gapped", "1,2", "tip:S,tip:T"))

    def test_actual_pair_must_straddle_and_be_observed(self):
        self.build(
            {"same_side": "(((A1,B1),S1,S2),((A2,B2),S3),(T1,O1));", "lost": "(((A1,B1),S1),((A2,B2),S3),(T1,O1));"},
            extra="S",
        )
        p, _, _ = self.report()
        for r in p.values():
            self.assertEqual(fields(r, "reason witness_anchored anchor_species"), ("sequence_only", "0", ""))

    def test_root_and_absent_intermediate_clade(self):
        self.build({"two": BOTH, "one": PARENT}, groups={Q: "AB", G: "ABST", H: "ABSTU"})
        p, _, _ = self.report()
        self.assertEqual(fields(p["two"], "reason candidate_branch_id unresolved_steps"), ("unresolved_path", G, "1"))
        text = self.hierarchy.read_text(encoding="utf-8-sig")
        save(self.hierarchy, text + f"x\tA,B,S\t{P}\n")
        self.assertEqual(self.report("resolved")[0]["two"]["origin_branch_id"], G)
        lines = [s for s in text.splitlines() if not s.endswith("\t" + G)]
        save(self.hierarchy, "\n".join(lines) + f"\nx\tA,B,S\t{P}\n")
        self.assertEqual(self.report("multi")[0]["one"]["reason"], "unresolved_parent")
        for explicit in (False, True):
            groups = f"x\tA,B\t{Q}\nx\tS,T,U,O\text\n"
            if explicit:
                groups += "x\tA,B,S,T,U,O\tROOT\n"
            save(self.hierarchy, "\n".join(text.splitlines()[:7]) + "\n" + groups)
            p, _, _ = self.report(str(explicit))
            self.assertEqual(
                fields(p["two"], "reason candidate_root candidate_branch_id origin_branch_id"), ("root", "1", "", "")
            )
            rows = table(self.root / str(explicit) / "branches.tsv")
            self.assertEqual(len(rows), 8)
            self.assertEqual(sum(r["status"] == "tip" for r in rows), 6)

    def test_shared_center_still_checks_individual_seed_boundary(self):
        tree = "((((A1,T1),O1),C1,B1,D1,S1),(A2,C2,B2,D2,S2));"
        panel(self.root, {"g": tree}, "ABCDSTUO", WIDE, "ABCDS")
        tool.run(self.root, self.raw, self.zip, self.out)
        rows = subset(self.out, "pairs")
        self.assertEqual([r["arms_split"] for r in rows], ["0", "0", "1", "1"])
        self.assertTrue(all(r["reason"] == "failed_splits" for r in rows))

    def test_same_origin_different_continuity_and_disjoint_chromosomes(self):
        groups = {**WIDE, G: "ABCDSTV", H: "ABCDSTVU", "other": "TV"}
        tree = "(((A1,B1,S1,T1),(A2,B2,S2,T2)),((C1,D1,V1),(C2,D2,V2)),(U1,O1));"
        panel(self.root, {"g": tree}, "ABCDSTVUO", groups, "ABCDSTV")
        tool.run(self.root, self.raw, self.zip, self.out)
        (f,) = subset(self.out, "families")
        self.assertEqual(fields(f, "origin_branch_id continuous gapped same_species"), (G, "1", "1", "2"))
        for name in ("origins", "branches"):
            (row,) = subset(self.out, name)
            self.assertEqual(
                fields(row, "continuous_only_ogs gapped_only_ogs continuous_and_gapped_ogs"), ("0", "0", "1")
            )
            self.assertEqual(row["min_older_only_ogs_after_chromosome"], "1")

    def test_serial_conflicts_and_chromosome_deletions(self):
        young = "((A1,B1),(A2,B2))"
        older = "((A1,B1,S1),(A2,B2,S2))"
        trees = {
            "mixed": f"(({young},(C1,D1),S1),((C2,D2),S2),(T1,O1));",
            "two": f"(({older},(C1,D1),T1),((C2,D2),T2),(U1,O1));",
            "local": "((A1,C1,B1,D1),(A2,C2,B2,D2),(S1,O1));",
            "parent": "((A1,C1,B1,D1,S1),(A2,C2,B2,D2,S2),(T1,O1));",
            "partial": PARENT,
        }
        panel(self.root, trees, "ABCDSTUO", WIDE, "ABCDST", "C")
        tool.run(self.root, self.raw, self.zip, self.out)
        f = {r["og_id"]: r for r in subset(self.out, "families")}
        (b,) = subset(self.out, "branches")
        self.assertEqual(
            fields(f["two"], "category resolved_origins exact_category"), ("mixed", f"{G},{P}", "older_only")
        )
        self.assertEqual(fields(f["mixed"], "category exact_category"), ("mixed", "local_only"))
        self.assertEqual(fields(f["partial"], "category unanimous unassigned"), ("older_only", "", "3"))
        self.assertEqual(fields(b, "older_only_ogs local_only_ogs mixed_ogs direct_parent_ogs"), ("2", "1", "2", "2"))
        self.assertEqual(fields(b, "unanimous_older_ogs older_only_with_unassigned_ogs"), ("1", "1"))
        # All the disjoint older seed pairs still depend on S:chr1.
        self.assertEqual(
            fields(b, "min_older_only_ogs_after_chromosome min_local_only_ogs_after_chromosome"), ("0", "1")
        )
        (row,) = subset(self.out, "origins")
        self.assertEqual(fields(row, "origin_branch_id older_only_ogs exact_older_only_ogs"), (P, "2", "3"))
        self.assertEqual(row["min_direct_parent_ogs_after_chromosome"], "0")

    def test_bad_input_never_publishes_partial_results(self):
        self.build({"a": PARENT, "z": BOTH})
        for name, old, new in (
            ("hierarchy_branches.tsv", "tip:A", Q),
            ("MCL_Orthogroups.tsv", "A1.a", "../a"),
            ("anchors/T.anchors", "T1.z", "S1.z"),
            ("bed/T.bed", "T1.z", "T2.z"),
        ):
            path = self.root / name
            text = path.read_text(encoding="utf-8-sig")
            save(path, text.replace(old, new))
            self.reject()
            save(path, text)
        data = self.zip.read_bytes()
        self.zip.unlink()
        self.reject()
        self.zip.write_bytes(data)
        with ZipFile(self.zip, "a") as z:
            z.writestr("other/z_root.nwk", "z;")
        self.reject()
        with ZipFile(self.zip, "w") as z:
            z.writestr("a_root.nwk", "(A1.a,B1.a);")
            z.writestr("z_root.nwk", "(T1.z,T1.z);")
        self.reject()

    def cli(self, script, *args):
        def invoke(out):
            return subprocess.run([sys.executable, "-I", "-B", script, *args, "--out", out], capture_output=True)

        again = self.root / "again"
        for out in (self.out, again):
            r = invoke(out)
            self.assertEqual(r.returncode, 0, r.stderr)
        r = invoke(self.out)
        self.assertEqual(r.returncode, 2)
        self.assertIn(b"already exists", r.stderr)
        self.assertEqual(*[{p.name: p.read_bytes() for p in out.iterdir()} for out in (self.out, again)])

    def test_cli(self):
        self.build({"a": BOTH, "b": CLASH})
        self.cli(SCRIPT, "--panel", self.root, "--anchors", self.raw, "--gene-trees", self.zip)

    def test_benchmark(self):
        self.cli(BENCH, "--seed", "31", "--replicates", "2")
        trials = table(self.out / "replicates.tsv")
        totals = {r["scenario"]: r for r in table(self.out / "summary.tsv")}
        for scenario, r in totals.items():
            group = [x for x in trials if x["scenario"] == scenario]
            self.assertEqual([x["replicate"] for x in group], ["1", "2"])
            for k in list(r)[3:]:
                self.assertEqual(int(r[k]), sum(int(x[k]) for x in group))
        for scenario, key in (
            ("local", "local_only"),
            ("parent", "direct_parent"),
            ("two_level", "continuous_only"),
            ("gap", "gapped_only"),
            ("deeper_unplaced", "unresolved"),
            ("mixed", "mixed"),
            ("two_older", "mixed"),
            ("sequence_only", "unresolved"),
            ("independent", "unresolved"),
            ("conflict", "unresolved"),
            ("misplacement", "wrong_origin"),
        ):
            self.assertEqual(totals[scenario][key + "_ogs"], "48")
        self.assertEqual(totals["concentrated"]["min_older_only_ogs_after_chromosome"], "0")
        self.assertGreater(int(totals["loss"]["no_candidate_ogs"]), 0)
        self.assertGreater(int(totals["topology_errors"]["perturbed_ogs"]), 0)


if __name__ == "__main__":
    unittest.main()
