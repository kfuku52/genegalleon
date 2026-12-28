"""File-level checks of natural retention, unrooted splits and quartet masks."""

import random
import subprocess
import sys
import unittest
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "support" / "wgd_single_retention.py"
BENCH = HERE / "benchmark_wgd_single_retention.py"
sys.path[:0] = [str(SCRIPT.parent), str(HERE)]
try:
    import test_wgd_shared_quartets as fixtures
    import wgd_single_retention as tool
    from test_wgd_shared_quartets import Q, save, table
finally:
    del sys.path[:2]

YOUNG = "((A1,B1),A2,(S1,O1));"
OLD = "(((A1,B1),S1),A2,O1);"
TIPS = ("a1", "a2", "b1", "b2")


def panel(root, trees, copies="2122", species="ABSO", linked="A", groups=None):
    """Use quartet fixtures, retaining the first n members independently of tree tips."""
    codes = dict.fromkeys(trees, copies) if isinstance(copies, str) else copies
    extra = {s for sizes in codes.values() for s, n in zip(species, sizes, strict=True) if n == "3"}
    fixtures.panel(root, trees, species, groups, linked, extra)
    path = root / "MCL_Orthogroups.tsv"
    header, *body = path.read_text(encoding="utf-8-sig").splitlines()
    rows = [header]
    for line in body:
        og, *cells = line.split("\t")
        row = [og]
        for cell, n in zip(cells, codes[og], strict=True):
            row.append(", ".join(cell.split(", ")[-int(n) :]) if n != "0" else "")
        rows.append("\t".join(row))
    save(path, "\n".join(rows) + "\n")


def random_case(rng, i):
    """Independent set intersections on an unrooted graph, including nuisance C tips."""
    s = set(["S1", "T1", "S2"][: 1 + i % 3])
    o = set(["O1", "W1", "O2"][: 1 + i // 3 % 3])
    trio = {"A1", "A2", "B1"}
    keep = s | o | trio
    nodes = [(g, {g}) for g in sorted(keep | {"C1", "C2"})]
    sides, adj = [], defaultdict(list)
    while len(nodes) > 1:
        root = f"n{len(nodes)}"
        rng.shuffle(nodes)
        group = set()
        for _ in range(min(len(nodes), rng.choice([2, 2, 2, 3, 4]))):
            child, tips = nodes.pop()
            adj[root].append(child)
            adj[child].append(root)
            sides.extend((tips & keep, keep - tips))
            group.update(tips)
        nodes.append((root, group))

    def serialize(node, parent):
        children = [serialize(n, node) for n in adj[node] if n != parent]
        rng.shuffle(children)
        if len(children) < 2:
            return children[0] if children else node
        return "(" + ",".join(children) + ")"

    def rooted(g):
        return f"({g},{serialize(adj[g][0], g)});"

    state = "other" if any(0 < len(t & trio) < 3 and 0 < len(t & (s | o)) < len(s | o) for t in sides) else "unresolved"
    if {"A1", "A2"} in sides:
        state = "same_species"
    placement = ""
    for x, y in (("A1", "A2"), ("A2", "A1")):
        p = {x, "B1"}
        if p in sides:
            state = "ambiguous"
            if trio in sides:
                state, placement = "focal", "trio"
            elif p | s in sides:
                state, placement = "older", "p_with_s"
            elif {y} | s in sides:
                state, placement = "older", "q_with_s"
    return rooted("A2"), rooted("O1"), (state, placement)


class SingleRetention(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.raw = self.root / "anchors"
        self.zip = self.root / "trees.zip"
        self.out = self.root / "out"

    def score(self, folder="out"):
        out = self.root / folder
        tool.run(self.root, self.raw, self.zip, out)
        branches = table(out / "branches.tsv")
        self.assertEqual(len(branches), len({r["branch_id"] for r in branches}))
        for row in branches:
            for age in ("focal", "older"):
                n = int(row[f"unanimous_{age}_ogs"])
                self.assertEqual(sum(int(row[f"unanimous_{age}_{side}_ogs"]) for side in ("left", "right", "both")), n)
                self.assertLessEqual(int(row[f"unanimous_{age}_switch_ogs"]), n)
        (branch,) = [r for r in branches if r["branch_id"] == Q]
        reports = []
        for name in ("families", "pairs", "projected"):
            rows = [r for r in table(out / f"{name}.tsv") if r["branch_id"] == Q]
            self.assertEqual(len(rows), int(branch[name]))
            reports.append(rows)
        families, pairs, projected = reports
        group = {r["og_id"]: r for r in families}
        self.assertEqual(len(group), len(families))
        for row in families:
            if not row["unanimous"]:
                self.assertEqual((row["unanimous_anchor_side"], row["partner_switch"]), ("", ""))
        for row in [branch, *families]:
            n = int(row["pairs"])
            self.assertEqual(n, sum(int(row[k]) for k in ("cross", "same_species", "other", "unresolved", "untested")))
            self.assertEqual(int(row["cross"]), int(row["informative"]) + int(row["unplaced_cross"]))
            self.assertEqual(int(row["older"]), int(row["p_with_s"]) + int(row["q_with_s"]))
        return branch, group, pairs, projected

    def test_reroot_permute_and_prune(self):
        rng = random.Random(811)
        trees, expected = {}, {}
        for i in range(240):
            first, second, exp = random_case(rng, i)
            for j, tree in enumerate((first, second)):
                og = f"g{i}_{j}"
                trees[og], expected[og] = tree, exp
        groups = {Q: "ABC", "left": "AC", "sis": "ST", "up": "ABCST", "out": "OW"}
        panel(self.root, trees, "2122222", "ABCSTOW", groups=groups)
        _, _, pairs, _ = self.score()
        self.assertEqual({r["og_id"]: (r["state"], r["placement"]) for r in pairs}, expected)

    def test_input_order_does_not_choose_the_pair(self):
        panel(self.root, {"g": YOUNG, "h": fixtures.OLD}, {"g": "2122", "h": "2222"}, linked="ABS")
        self.score()
        for name in ("MCL_Orthogroups.tsv", "hierarchy_branches.tsv"):
            path = self.root / name
            header, *rows = path.read_text(encoding="utf-8-sig").splitlines()
            lines = []
            for line in [header, *reversed(rows)]:
                key, *cells = line.split("\t")
                lines.append("\t".join([key, *(", ".join(reversed(c.split(", "))) for c in reversed(cells))]))
            save(path, "\n".join(lines) + "\n")
        self.score("permuted")
        for path in self.out.iterdir():
            self.assertEqual(path.read_bytes(), (self.root / "permuted" / path.name).read_bytes())

    def test_empty_anchors_on_all_branches(self):
        panel(self.root, {"g": YOUNG})
        (self.raw / "B.anchors").write_bytes(b"")
        b, f, _, _ = self.score()
        self.assertEqual(f["g"]["unanimous"], "focal")
        self.assertEqual(list(f["g"])[-3:], ["no_outgroup", "unanimous_anchor_side", "partner_switch"])
        ages = ("focal", "older")
        fields = [f"unanimous_{age}_{side}_ogs" for age in ages for side in ("left", "right", "both")]
        fields.extend(f"unanimous_{age}_switch_ogs" for age in ages)
        self.assertEqual(list(b)[-10:], ["projected_ogs", "empty_anchors", *fields])
        rows = table(self.out / "branches.tsv")
        self.assertEqual(sum(r["status"] == "tip" for r in rows), 4)
        for row in rows:
            self.assertEqual((row["missing_beds"], row["missing_anchors"], row["empty_anchors"]), ("B,O,S", "O,S", "B"))
            if row["status"] == "tip":
                self.assertEqual([row[k] for k in fields], ["0"] * len(fields))

    def test_unanimous_daughters_and_partner_switches(self):
        # Reverse the species columns. The hierarchy still puts AC on the left and BD on the right.
        cases = {
            "switch": ("111212", "((((C1,B1),(C2,D1)),A1),A2,(S1,O1));"),
            "right_switch": ("110121", "((B1,C1),(B2,A1),(S1,O1));"),
            "stable": ("112121", "(((B1,D2),(A1,C1)),(B2,D1),(S1,O1));"),
            "old_left": ("111022", "(((A1,D1),S1),(A2,B1,B2),O1);"),
            "old_switch": ("112121", "((((B1,D1),A1),S1),((B2,D2),C1),O1);"),
            "old_both": ("111122", "(((A1,B1,C1,D1),S1),(A2,B2),O1);"),
            "partial": ("111212", "((A1,B1),(A2,D1),(S1,O1));"),
        }
        trees = {og: tree for og, (_, tree) in cases.items()}
        copies = {og: sizes for og, (sizes, _) in cases.items()}
        panel(self.root, trees, copies, "OSDCBA", "ABCD", fixtures.BIG)
        b, f, pairs, _ = self.score()
        self.assertEqual((b["daughter_a_taxa"], b["daughter_b_taxa"]), ("A,C", "B,D"))
        self.assertEqual(
            {og: (r["unanimous"], r["unanimous_anchor_side"], r["partner_switch"]) for og, r in f.items()},
            {
                "switch": ("focal", "left", "1"),
                "right_switch": ("focal", "right", "1"),
                "stable": ("focal", "right", "0"),
                "old_left": ("older", "left", "0"),
                "old_switch": ("older", "right", "1"),
                "old_both": ("older", "both", "0"),
                "partial": ("", "", ""),
            },
        )
        # In old_left B also has a link, but no opposite singleton. In partial C's copies are missing.
        self.assertEqual(f["old_left"]["species_a"], "A")
        self.assertEqual(
            [r["partner_gene"] for r in pairs if r["og_id"] == "partial" and r["species_a"] == "A"],
            ["A1.partial", "A2.partial"],
        )
        # Only C switches in switch. Both B and D switch in old_switch, which counts once.
        for age, expected in (("focal", ["1", "2", "0", "2"]), ("older", ["1", "1", "1", "1"])):
            self.assertEqual([b[f"unanimous_{age}_{k}_ogs"] for k in ("left", "right", "both", "switch")], expected)

    def test_all_external_copies_and_availability(self):
        cases = {
            "young": (YOUNG, "focal"),
            "swap": ("[&U]((A2:0,B1)90,A1,(S1,O1));", "focal"),
            "old": (OLD, "older"),
            "q": ("((A1,B1),(A2,S1,S2),O1,O2);", "older"),
            "p": ("(((A1,B1),S1,S2),A2,O1,O2);", "older"),
            "split_s": ("(((A1,B1),S1),(A2,S2),O1);", "ambiguous"),
            "split_o": ("(((A1,B1),O1),(A2,O2),S1);", "ambiguous"),
            "one_edge": ("((A1,B1),A2,S1,O1);", "ambiguous"),
            "whole": ("((A1,A2,B1),S1,O1);", "unresolved"),
            "star": ("(A1,B1,A2,S1,O1);", "unresolved"),
            "pendant": ("((A1,S1),A2,(B1,O1));", "other"),
            "independent": ("((A1,A2),B1,S1,O1);", "same_species"),
            "no_s": ("((A1,B1),A2,O1);", "missing_sister"),
            "no_o": ("((A1,B1),A2,S1);", "no_outgroup"),
            "bare": ("((A1,B1),A2);", "missing_sister"),
            "no_x": ("(A2,B1,S1,O1);", "missing_copy"),
            "no_z": ("(A1,A2,S1,O1);", "missing_copy"),
            "absent": (None, "missing_tree"),
        }
        panel(self.root, {k: tree for k, (tree, _) in cases.items()})
        b, _, pairs, _ = self.score()
        by = {r["og_id"]: r for r in pairs}
        self.assertEqual({k: r["state"] for k, r in by.items()}, {k: v[1] for k, v in cases.items()})
        self.assertEqual(by["swap"]["partner_gene"], "A2.swap")
        self.assertEqual(by["swap"]["q_gene"], "A1.swap")
        self.assertEqual(by["q"]["placement"], "q_with_s")
        self.assertEqual(by["p"]["placement"], "p_with_s")
        self.assertEqual(by["p"]["outside_leaves"], "2")
        self.assertEqual(by["split_s"]["sister_leaves"], "2")
        self.assertEqual(by["no_z"]["missing_genes"], "B1.no_z")
        self.assertEqual(by["bare"]["topology"], "untested")
        self.assertEqual(by["no_o"]["informative"], "0")
        self.assertEqual((b["informative"], b["unavailable"], b["missing_beds"]), ("5", "6", "B,O,S"))

    def test_full_membership_and_physical_exclusions(self):
        codes = {
            "one": "2122",
            "reverse": "1222",
            "zero": "2022",
            "extra": "3122",
            "multi": "3122",
            "extra_b": "2322",
            "incomplete": "2222",
            "invalid": "2122",
        }
        trees = dict.fromkeys(codes, YOUNG)
        trees["reverse"] = "((B2,A1),B1,(S1,O1));"
        trees["zero"] = "(A1,A2,S1,O1);"
        panel(self.root, trees, codes, linked="AB")
        path = self.raw / "A.anchors"
        blocks = path.read_text(encoding="utf-8-sig").replace("A2.invalid A1.invalid 1", "A1.invalid A1.invalid 1")
        save(path, blocks + "###\nA1.multi A3.multi 1\n###\nA1.one A2.one 7\n")
        b, f, pairs, projected = self.score()
        self.assertEqual(set(f), {"one", "reverse"})
        self.assertEqual([(p["species_a"], p["species_b"]) for p in pairs], [("A", "B"), ("B", "A")])
        self.assertEqual((b["n_species"], b["species_pairs"], b["oriented_pairs"]), ("2", "1", "2"))
        self.assertEqual((b["non_exact_links"], b["invalid_arms"], b["ambiguous_pairs"]), ("2", "1", "1"))
        self.assertEqual(b["projection_missing_copy"], "1")
        self.assertFalse(projected)
        self.assertEqual(b["min_focal_only_ogs_after_species"], "0")
        self.assertEqual(b["min_focal_only_ogs_after_chromosome"], "1")

    def test_original_family_votes_and_deletion_minima(self):
        cases = {
            "all": "(((A1,C1),(B1,D1)),(A2,C2),(S1,O1));",
            "mixed": "(((((A1,C1),B1),(A2,D1)),S1),C2,O1);",
            "ab": YOUNG,
            "cd": YOUNG.replace("A", "C").replace("B", "D"),
            "ab_old": OLD,
            "cd_old": OLD.replace("A", "C").replace("B", "D"),
            "one_b": "(((A1,C1),B1),(A2,C2),(S1,O1));",
            "conflict": "((A1,B1),A2,(C1,C2),D1,(S1,O1));",
        }
        panel(self.root, cases, "212122", "ABCDSO", "AC", fixtures.BIG)
        # Only the second arms of ab and conflict share A's chr1. C has
        # the same chromosome name, but never the same physical key.
        path = self.root / "bed/A.bed"
        lines = path.read_text(encoding="utf-8-sig").splitlines()
        for i, line in enumerate(lines):
            if line.split("\t")[3] in ("A1.ab", "A1.conflict"):
                lines[i] = line.replace("chr1", f"arm{i}")
        save(path, "\n".join(lines) + "\n")
        b, f, pairs, _ = self.score()
        self.assertEqual(len(pairs), 32)
        self.assertEqual((b["focal_only_ogs"], b["older_only_ogs"], b["mixed_ogs"]), ("5", "2", "1"))
        self.assertEqual((f["mixed"]["focal"], f["mixed"]["older"]), ("2", "2"))
        self.assertEqual(f["mixed"]["category"], "mixed")
        self.assertEqual((f["all"]["unanimous"], b["unanimous_focal_ogs"]), ("focal", "1"))
        self.assertEqual((f["conflict"]["same_species"], f["conflict"]["unresolved"]), ("2", "1"))
        self.assertEqual(f["conflict"]["unanimous"], "")
        for key, n in (("unavailable", "3"), ("unresolved", "1"), ("same_species", "1")):
            self.assertEqual(b[f"focal_only_with_{key}_ogs"], n)
        # Removing B also loses one_b. Dropping A keeps its C-B support.
        for unit, n in (("chromosome", "3"), ("species_a", "3"), ("species_b", "2"), ("species", "2")):
            self.assertEqual(b[f"min_focal_only_ogs_after_{unit}"], n)
            self.assertEqual(b[f"min_older_only_ogs_after_{unit}"], "1")

    def test_both_directions_and_quartet_in_one_family(self):
        tree = "(((A1,C1),(B1,D1)),(A2,B2),(S1,O1));"
        panel(self.root, {"one": tree}, "221122", "ABCDSO", "AB", fixtures.BIG)
        with patch.object(tool.shared, "FamilyTree", wraps=tool.shared.FamilyTree) as parse:
            b, f, pairs, projected = self.score()
        self.assertEqual(parse.call_count, 1)
        self.assertEqual((f["one"]["unanimous_anchor_side"], f["one"]["partner_switch"]), ("both", "0"))
        self.assertEqual(b["unanimous_focal_both_ogs"], "1")
        self.assertEqual([(p["species_a"], p["species_b"]) for p in pairs], [("A", "D"), ("B", "C")])
        self.assertEqual((b["families"], b["focal"], b["projected_ogs"]), ("1", "2", "1"))
        self.assertEqual(projected[0]["quartet_state"], "focal")
        self.assertEqual(b["min_focal_only_ogs_after_species"], "1")

    def test_projected_join_symmetry_and_asymmetric_masks(self):
        cases = {
            "full": fixtures.RECENT,
            "old": fixtures.OLD,
            "swap": "((A1,B2),(B1,A2),(O1,S1));",
            "lost": "(((A1,B1),S1),(A2,B2),O1);",
            "pendant": "(((A1,O1),B1),(A2,B2),S1);",
            "same": "((A1,A2),(B1,B2),S1,O1);",
            "star": "(A1,A2,B1,B2,S1,O1);",
            "no_s": "((A1,B1),(A2,B2),O1);",
            "tip": YOUNG,
            "tree": None,
            "extra": fixtures.RECENT,
        }
        codes = dict.fromkeys(cases, "2222")
        codes["extra"] = "3222"
        panel(self.root, cases, codes, linked="ABS")
        b, f, pairs, projected = self.score()
        self.assertFalse(f or pairs)
        self.assertEqual((b["exact_2x2"], b["projection_missing_copy"], b["projection_missing_tree"]), ("10", "1", "1"))
        reference = self.root / "reference"
        tool.shared.run(self.root, self.raw, self.zip, reference)
        ref = {
            r["og_id"]: r
            for r in table(reference / "pairs.tsv")
            if r["branch_id"] == Q and r["exact_2x2"] == "1" and r["topology"] != "untested"
        }
        self.assertEqual(len(projected), len(ref))
        rows = {r["og_id"]: r for r in projected}
        self.assertEqual(set(ref), set(rows))
        for og, row in rows.items():
            for k in ("species_a", "species_b", *(f"{t}_gene" for t in TIPS), *tool.shared.Observation._fields):
                field = f"quartet_{k}" if k in ("topology", "state") else k
                self.assertEqual(row[field], ref[og][k], (og, k))

        def masks(og, field="state"):
            return [rows[og][f"hide_{t}_{field}"] for t in TIPS]

        for og, state in (
            ("full", "focal"),
            ("swap", "focal"),
            ("same", "same_species"),
            ("old", "ambiguous"),
            ("lost", "older"),
            ("star", "unresolved"),
            ("no_s", "missing_sister"),
        ):
            self.assertEqual(masks(og), [state] * 4)
        self.assertEqual(masks("swap", "partner_gene"), ["B1.swap", "B2.swap", "A1.swap", "A2.swap"])
        self.assertEqual(masks("lost", "placement"), ["q_with_s", "p_with_s"] * 2)
        self.assertEqual(masks("pendant"), ["older", "other"] * 2)

    def test_unresolved_hierarchy_and_tips(self):
        panel(self.root, {"g": YOUNG}, groups={Q: "AB"})
        b, _, pairs, _ = self.score()
        self.assertEqual((b["status"], pairs[0]["state"]), ("unresolved_parent", "unresolved_parent"))
        path = self.root / "hierarchy_branches.tsv"
        save(path, path.read_text(encoding="utf-8-sig").replace("A, B", "A, B, S") + "x\tA,B,S,O\troot\n")
        b, _, pairs, _ = self.score("multi")
        self.assertEqual(b["status"], "unresolved_daughters")
        self.assertFalse(pairs)
        rows = table(self.root / "multi/branches.tsv")
        self.assertEqual(len(rows), 5)
        self.assertEqual(sum(r["status"] == "tip" for r in rows), 4)

    def test_cli_opaque_labels_no_clobber_and_bad_input(self):
        panel(self.root, {"id:β": "(('A1','B1'),'A2',('S1','O1'));"})
        args = [
            sys.executable,
            "-I",
            "-B",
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
        (row,) = [r for r in table(self.out / "pairs.tsv") if r["branch_id"] == Q]
        self.assertEqual(row["partner_gene"], "A1.id:β")
        before = {p: p.read_bytes() for p in self.out.iterdir()}
        failed = subprocess.run(args, capture_output=True)
        self.assertEqual(failed.returncode, 2)
        self.assertIn(b"already exists", failed.stderr)
        self.assertEqual({p: p.read_bytes() for p in self.out.iterdir()}, before)
        with ZipFile(self.zip, "w") as archive:
            archive.writestr("id:β_root.nwk", "('A1.id:β','A1.id:β');")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.score("bad")
        self.assertFalse((self.root / "bad").exists())
        with ZipFile(self.zip, "w") as archive:
            archive.writestr("../id:β_root.nwk", "();")
        with self.assertRaisesRegex(ValueError, "invalid tree path"):
            self.score("bad")
        self.assertFalse((self.root / "bad").exists())

    def test_seeded_benchmark_and_truth(self):
        args = [sys.executable, "-I", "-B", BENCH, "--seed", "17", "--replicates", "2", "--out"]
        repeat = self.root / "repeat"
        for output in (self.out, repeat):
            subprocess.run([*args, output], check=True)
        self.assertEqual(subprocess.run([*args, repeat], capture_output=True).returncode, 2)
        for name in ("replicates.tsv", "summary.tsv"):
            self.assertEqual((self.out / name).read_bytes(), (repeat / name).read_bytes())
        trials = table(self.out / "replicates.tsv")
        totals = {r["scenario"]: r for r in table(self.out / "summary.tsv")}
        self.assertEqual(len(trials), 20)
        for name, total in totals.items():
            rows = [r for r in trials if r["scenario"] == name]
            self.assertEqual([r["replicate"] for r in rows], ["1", "2"])
            for k in list(total)[3:]:
                self.assertEqual(int(total[k]), sum(int(r[k]) for r in rows), (name, k))
        for scenario, key in (
            ("young", "focal"),
            ("older_p", "p_with_s"),
            ("older_q", "q_with_s"),
            ("independent", "same_species"),
            ("discordant", "ambiguous"),
        ):
            self.assertEqual(totals[scenario][key], "192")
        self.assertEqual(totals["mixed_ages"]["mixed_ogs"], "48")
        self.assertEqual(totals["missing"]["no_candidate_ogs"], "12")
        self.assertEqual(totals["systematic_loss"]["older_as_focal_ogs"], "48")
        for k in ("older_as_focal_ogs", "focal_as_older_ogs"):
            self.assertGreater(int(totals["topology_errors"][k]), 0)
        mask = totals["masked_2x2"]
        self.assertEqual((mask["families"], mask["projected"], mask["masks"]), ("0", "192", "768"))
        for k in ("focal_from_focal", "older_from_ambiguous", "ambiguous_from_inherited", "mask_same_species"):
            self.assertEqual(mask[k], "192")


if __name__ == "__main__":
    unittest.main()
