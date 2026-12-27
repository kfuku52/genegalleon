"""Generated file panels and a set-based oracle for the quartet diagnostic."""

import csv
import random
import re
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "support" / "wgd_shared_quartets.py"
BENCH = HERE / "benchmark_wgd_shared_quartets.py"
sys.path.insert(0, str(SCRIPT.parent))
try:
    import wgd_shared_quartets as tool
    from wgd_quartet_inputs import Branch, Link
finally:
    sys.path.pop(0)

Q = "node@9"
RECENT = "((A1,B1),(A2,B2),(S1,O1));"
OLD = "(((A1,B1),S1),((A2,B2),S2),O1);"
BIG = {Q: "ABCD", "y": "AC", "x": "BD", "up": "ABCDS"}
MIX = "(((A1,B1),(A2,B2)),((C1,D1),S1),((C2,D2),S2),O1);"


def save(path, text):
    path.write_text(text, encoding="utf-8-sig")


def panel(root, trees, species="ABSO", groups=None, linked="AB", extra=""):
    bed, raw = root / "bed", root / "anchors"
    bed.mkdir()
    raw.mkdir()
    clades = {f"tip:{s}": s for s in species}
    clades.update(groups if groups is not None else {Q: "BA", "up": "SAB"})
    save(
        root / "hierarchy_branches.tsv",
        "status\tdescendant_taxa\tbranch_id\n"
        + "".join(f"ignored\t{', '.join(group)}\t{key}\n" for key, group in clades.items()),
    )
    members = ["Orthogroup\t" + "\t".join(species)]
    beds = {s: [] for s in linked}
    blocks = {s: [] for s in linked}
    with ZipFile(root / "trees.zip", "w") as z:
        for i, (og, tree) in enumerate(trees.items()):
            row = [og]
            for s in species:
                genes = [f"{s}{k}.{og}" for k in range(1, 4 if s in extra else 3)]
                row.append(", ".join(reversed(genes)))
                if s in linked:
                    blocks[s].append(f"###\n{genes[1]} {genes[0]} 1\n")
                    for j, gene in enumerate(genes):
                        start = i * 20 + j * 4
                        beds[s].append(f"chr1\t{start}\t{start + 2}\t{gene}\t0\t+\n")
            members.append("\t".join(row))
            if tree:
                body = re.sub(r"[A-Z][123]", r"\g<0>." + og, tree)
                z.writestr(f"nested/{og}_root.nwk", body.encode("utf-8-sig"))
    save(root / "MCL_Orthogroups.tsv", "\n".join(members) + "\n")
    for s in linked:
        save(bed / f"{s}.bed", "".join(beds[s]))
        save(raw / f"{s}.anchors", "".join(blocks[s]))


def table(path):
    with path.open(encoding="utf-8") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        assert len(rows.fieldnames) == len(set(rows.fieldnames))
        result = list(rows)
        assert all(None not in r and None not in r.values() for r in result)
        return result


def oracle(sides):
    quartet = {"A1", "A2", "B1", "B2"}
    projected = [s & (quartet | {"S1", "S2", "O1", "O2"}) for s in sides]
    if any(s & quartet == {"A1", "A2"} for s in projected):
        return "same_species"
    for b in ("B1", "B2"):
        pair = {"A1", b}
        cross = [s for s in projected if s & quartet == pair]
        if cross:
            if any(len(s & {"S1", "S2"}) == 1 for s in cross):
                return "inherited"
            if pair in projected and quartet - pair in projected and quartet in projected:
                return "focal"
            return "ambiguous"
    return "unresolved"


class SharedQuartets(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.zip = self.root / "trees.zip"
        self.out = self.root / "out"

    def score(self, name="out"):
        root = self.root
        out = root / name
        tool.run(root, root / "anchors", self.zip, out)
        branches, families, pairs = [table(out / f"{t}.tsv") for t in ("branches", "families", "pairs")]
        b = {r["branch_id"]: r for r in branches}
        f = {r["og_id"]: r for r in families if r["branch_id"] == Q}
        p = [r for r in pairs if r["branch_id"] == Q]
        self.assertEqual(len(b), len(branches))
        self.assertEqual(int(b[Q]["quartets"]), len(p))
        self.assertEqual(int(b[Q]["families"]), len(f))
        return b, f, p

    def reject(self, pattern=".+"):
        with self.assertRaisesRegex((OSError, ValueError), pattern):
            self.score()
        self.assertFalse(self.out.exists())

    def test_generated_edge_sets_and_rerooting(self):
        rng = random.Random(832)
        tips = "A1 A2 A3 B1 B2 S1 S2 O1 O2".split()
        owners = {g: ("og", g[0]) for g in tips}
        branch = Branch(Q, set("AB"), "", {"A"}, {"B"}, {"S"}, {"O"})
        a, b = (Link((s + "1", s + "2"), ("1", "2"), 2) for s in "AB")
        for _ in range(240):
            nodes = [(g, {g}) for g in tips]
            sides = []
            while len(nodes) > 1:
                rng.shuffle(nodes)
                children = [nodes.pop() for _ in range(min(len(nodes), rng.choice([2, 2, 3, 4])))]
                union = set()
                for _, side in children:
                    sides.extend((side, set(tips) - side))
                    union.update(side)
                nodes.append(("(" + ",".join(n for n, s in children) + ")", union))
            # Re-root on the last child edge, reversing the other subtrees.
            rest = [n for n, s in reversed(children[:-1])]
            other = rest[0] if len(rest) == 1 else "(" + ",".join(rest) + ")"
            reroot = f"({children[-1][0]},{other})"
            observations = []
            for text in (nodes[0][0], reroot):
                tree = tool.FamilyTree(text + ";", "og", owners)
                observations.append(tool.Projection(tree, branch, {}).score(a, b))
            self.assertEqual(observations[0], observations[1])
            self.assertEqual(observations[0].state, oracle(sides))

    def test_topologies_and_missing_observations(self):
        cases = {
            "focal": "[&R] (('A1':.1,B1)90:1e-3,(B2,A2)'x''y',(O1,S1))root;",
            "reroot": "[&U](O1,(S1,((B2,A2),(B1,A1))));",
            "swapped": "((A1,B2),(B1,A2),(S1,O1));",
            "old": OLD,
            "old_no_o": "(((A1,B1),S1),((A2,B2),S2));",
            "pendant": "(((A1,O1),B1),(A2,B2),S1);",
            "whole_only": "(((A1,(S1,O1)),B1),(A2,B2));",
            "lost": "(((A1,B1),S1),(A2,B2),O1);",
            "missing_s": "(((A1,B1),O1),((A2,B2),O2));",
            "missing_o": "((A1,B1),(B2,A2),S1);",
            "bare": "((A1,B2),A2,B1);",
            "star": "(A1,A2,B1,B2,S1,O1);",
            "same": "((A1,A2),B1,B2,S1,O1);",
            "copy": "((A1,B1),B2,S1,O1);",
            "tree": None,
        }
        panel(self.root, cases)
        branches, families, pairs = self.score()
        b = branches[Q]
        self.assertEqual(
            [b[k] for k in ("quartets", "cross", "focal", "inherited", "unplaced_cross")], ["15", "11", "3", "2", "6"]
        )
        self.assertEqual(
            [r["state"] for r in sorted(pairs, key=lambda r: list(cases).index(r["og_id"]))],
            [
                "focal",
                "focal",
                "focal",
                "inherited",
                "inherited",
                "ambiguous",
                "ambiguous",
                "ambiguous",
                "missing_sister",
                "no_outgroup",
                "missing_sister",
                "unresolved",
                "same_species",
                "missing_copy",
                "missing_tree",
            ],
        )
        p = {r["og_id"]: r for r in pairs}
        self.assertEqual([p["bare"][k] for k in ("pair1_split", "pair2_split", "quartet_split")], ["1", "1", "0"])
        self.assertEqual(p["copy"]["missing_genes"], "A2.copy")
        self.assertEqual(p["swapped"]["b_with_a1"], "B2.swapped")
        self.assertEqual(p["whole_only"]["quartet_split"], "1")
        self.assertEqual(p["whole_only"]["pair1_split"], "0")
        self.assertEqual(families["tree"]["untested"], "1")
        self.assertEqual(b["missing_beds"], "O,S")
        self.assertEqual(b["min_focal_only_ogs_after_chromosome"], "0")
        self.assertEqual(b["min_inherited_only_ogs_after_species"], "0")

    def test_sister_witness_and_single_parse(self):
        cases = {
            "different": "(((A1,B1),S1),((A2,B2),T1),O1);",
            "direct": "(((A1,B1),S2,T1),((A2,B2),S1,T2),O1);",
            "unlinked": "(((A1,B1),S1,S2),((A2,B2),S3),O1);",
            "lost": "(((A1,B1),S1),((A2,B2),S3),O1);",
            "same_side": "(((A1,B1),S1,S2),((A2,B2),T1,T2),O1);",
        }
        panel(self.root, cases, "ABSTO", {Q: "AB", "p": "ABST", "side": "ST"}, "ABS", "S")
        with patch.object(tool, "FamilyTree", wraps=tool.FamilyTree) as parse:
            branches, _, pairs = self.score()
        self.assertEqual(parse.call_count, len(cases))
        self.assertEqual(branches["p"]["quartets"], "10")
        self.assertEqual(branches[Q]["inherited_anchored"], "1")
        p = {r["og_id"]: r for r in pairs}
        for key in ("different", "same_side"):
            self.assertEqual(p[key]["state"], "ambiguous")
        for key in ("unlinked", "lost"):
            self.assertEqual(p[key]["state"], "inherited")
            self.assertEqual(p[key]["witness_anchored"], "0")
            self.assertEqual(p[key]["witness_gene2"], f"S3.{key}")
        self.assertEqual(
            [p["direct"][k] for k in ("witness_species", "witness_gene1", "witness_gene2")],
            ["S", "S2.direct", "S1.direct"],
        )

    def test_family_votes_conflicts_and_physical_deletions(self):
        cases = {
            "all": "(((A1,C1),(B1,D1)),((A2,C2),(B2,D2)),(S1,O1));",
            "mix": MIX,
            "ab": RECENT,
            "cd": RECENT.replace("A", "C").replace("B", "D"),
            "old_ab": OLD,
            "old_cd": OLD.replace("A", "C").replace("B", "D"),
            "conflict": "(((A1,B1,D1),(A2,B2)),(C1,C2),D2,(S1,O1));",
        }
        panel(self.root, cases, "ABCDSO", BIG, "ABCD", "C")
        branches, f, pairs = self.score()
        b = branches[Q]
        self.assertEqual(len(pairs), 28)
        self.assertEqual(
            [b[k] for k in ("species_a", "species_b", "n_species", "species_pairs")], ["A,C", "B,D", "4", "4"]
        )
        self.assertEqual(
            [b[k] for k in ("families", "focal_only_ogs", "inherited_only_ogs", "mixed_ogs")], ["7", "4", "2", "1"]
        )
        self.assertEqual(f["mix"]["category"], "mixed")
        self.assertEqual(f["mix"]["exact_category"], "focal_only")
        self.assertEqual(f["mix"]["same_species"], "2")
        self.assertEqual(f["all"]["exact_focal"], "2")
        self.assertEqual(f["all"]["unanimous"], "focal")
        self.assertEqual(f["ab"]["unanimous"], "")
        self.assertEqual(b["unanimous_focal_ogs"], "1")
        for reason, n in (("untested", 2), ("same_species", 1), ("ambiguous", 1)):
            self.assertEqual(int(b[f"focal_only_with_{reason}_ogs"]), n)
        # All chromosomes are called chr1. Deleting A loses ab and conflict,
        # keeps cd and all, and must never convert mix into a new vote.
        for key in ("chromosome", "species"):
            self.assertEqual(b[f"min_focal_only_ogs_after_{key}"], "2")
            self.assertEqual(b[f"min_inherited_only_ogs_after_{key}"], "1")

    def test_arms_paralogs_and_absent_bed(self):
        panel(self.root, {"g": "(((A1,A3),B1),(A2,B2),(O1,S1));"}, extra="A")
        raw = self.root / "anchors/A.anchors"
        save(raw, "###\nA1.g A2.g 1\nA1.g A2.g 1\n###\nA2.g A1.g 2\n###\nA1.g A2.g 1\nA3.g A2.g 1\n")
        b, _, p = self.score()
        self.assertEqual(b[Q]["invalid_arms"], "1")
        self.assertEqual([(r["state"], r["exact_2x2"]) for r in p], [("focal", "0")])
        self.assertEqual(b[Q]["exact_families"], "0")
        save(raw, "###\nA1.g A2.g 1\n###\nA1.g A3.g 2\n")
        b, _, p = self.score("ambiguous")
        self.assertEqual(b[Q]["ambiguous_pairs"], "1")
        self.assertFalse(p)
        (self.root / "bed/A.bed").unlink()
        b, _, p = self.score("absent")
        self.assertEqual(b[Q]["missing_beds"], "A,O,S")
        self.assertFalse(p)

    def test_zero_byte_sister_anchors_keep_sequence_witness(self):
        panel(self.root, {"g": OLD}, linked="ABS")
        sister = self.root / "anchors/S.anchors"
        sister.write_bytes(b"")
        branches, families, pairs = self.score()
        self.assertEqual(list(branches[Q])[-1], "empty_anchors")
        for row in branches.values():
            self.assertEqual((row["empty_anchors"], row["missing_anchors"]), ("S", "O"))
        (pair,) = pairs
        self.assertEqual((pair["state"], pair["witness_species"], pair["witness_anchored"]), ("inherited", "S", "0"))
        self.assertEqual(branches[Q]["inherited_anchored"], "0")

        sister.unlink()
        absent, other_families, other_pairs = self.score("absent")
        self.assertEqual((absent[Q]["empty_anchors"], absent[Q]["missing_anchors"]), ("", "O,S"))
        self.assertEqual((other_families, other_pairs), (families, pairs))

    def test_zero_byte_focal_anchors_supply_no_candidates(self):
        panel(self.root, {"mix": MIX}, "DCABSO", BIG, "DCAB")
        raw = self.root / "anchors"
        for sp in "DC":
            (raw / f"{sp}.anchors").write_bytes(b"")
        data = tool.read_panel(self.root, raw)
        self.assertEqual(data.empty_anchors, ["C", "D"])
        self.assertEqual(data.missing_anchors, ["O", "S"])
        self.assertEqual(set(data.links["mix"]), {"A", "B"})
        branches, families, pairs = self.score()
        b = branches[Q]
        self.assertEqual(b["empty_anchors"], "C,D")
        self.assertEqual(
            [b[k] for k in ("possible_pairs", "quartets", "focal", "inherited", "untested")],
            ["4", "1", "1", "0", "0"],
        )
        self.assertEqual([(r["species_a"], r["species_b"]) for r in pairs], [("A", "B")])
        self.assertEqual(families["mix"]["category"], "focal_only")

    def test_anchor_inventory_requires_links(self):
        panel(self.root, {"g": RECENT})
        a, b = (self.root / f"anchors/{sp}.anchors" for sp in "AB")
        for contents in (b" \t\r\n", b"# comment\n", b"###\n", b"\xef\xbb\xbf"):
            with self.subTest(contents=contents):
                a.write_bytes(contents)
                self.reject("empty anchors")
        a.write_bytes(b"")
        bed = self.root / "bed/A.bed"
        bed.write_bytes(b"")
        self.reject("empty BED")
        bed.unlink()
        b.write_bytes(b"")
        self.reject("all self anchor files are empty")
        a.unlink()
        b.unlink()
        self.reject("no self anchor files")

    def test_root_and_unresolved_clades(self):
        panel(self.root, {"g": OLD}, groups={Q: "AB"})
        b, _, p = self.score()
        self.assertEqual(p[0]["state"], "unresolved_parent")
        self.assertEqual(p[0]["topology"], "cross")
        self.assertEqual(len(b), 5)
        self.assertTrue(all(b[f"tip:{s}"]["status"] == "tip" for s in "ABSO"))
        path = self.root / "hierarchy_branches.tsv"
        header = path.read_text(encoding="utf-8-sig")
        save(path, header + "x\tS,O\tother\n")
        self.assertEqual(self.score("root")[2][0]["state"], "inherited")
        save(path, header + "x\tS,O\tother\nx\tA,B,S,O\troot\n")
        branches, _, p = self.score("explicit")
        self.assertNotIn("root", branches)
        self.assertEqual(p[0]["state"], "inherited")
        save(path, header.replace("A, B", "A, B, S"))
        self.assertEqual(self.score("multi")[0][Q]["status"], "unresolved_daughters")

    def test_bad_inputs_leave_no_output(self):
        panel(self.root, {"g": RECENT})
        m, h = "MCL_Orthogroups.tsv", "hierarchy_branches.tsv"
        for name, old, bad in (
            (m, "\tA\tB", "\tA\tA"),
            (m, "A1.g", "B1.g"),
            (m, "A1.g", "../id"),
            (h, "tip:A", Q),
            (h, "B, A", "B, B"),
            (h, "B, A", "A, O"),
            ("bed/A.bed", "A1.g", "A2.g"),
            ("bed/A.bed", "A1.g", "B1.g"),
            ("bed/A.bed", "\t0\t2", "\t2\t2"),
            ("anchors/A.anchors", "###", ""),
            ("anchors/A.anchors", "A2.g", "absent"),
            ("anchors/A.anchors", "A2.g", "B2.g"),
        ):
            with self.subTest(name=name, bad=bad):
                path = self.root / name
                original = path.read_text(encoding="utf-8-sig")
                save(path, original.replace(old, bad, 1))
                self.reject()
                save(path, original)
        for name in (m, h, "bed/B.bed", "anchors/A.anchors"):
            path = self.root / name
            original = path.read_bytes()
            path.unlink()
            if name in (m, h):
                self.reject()
            path.write_bytes(b"###\nA1.g A2.g\n" if name.endswith(".anchors") else b"")
            self.reject()
            path.write_bytes(original)
        for name in ("bed/Z.bed", "anchors/X.anchors", "anchors/B.anchors.gz"):
            path = self.root / name
            path.touch()
            self.reject()
            path.unlink()
        self.zip.unlink()
        self.reject()

    def test_bad_archive_and_late_tree_failure(self):
        panel(self.root, {"g": RECENT, "z": OLD})
        valid = self.zip.read_bytes()
        with ZipFile(self.zip, "w"):
            pass
        self.reject("no .* trees")
        for name in ("g", "unknown", "/z", "C:/z", "../z", "bad\\z"):
            self.zip.write_bytes(valid)
            with ZipFile(self.zip, "a") as z:
                z.writestr(f"{name}_root.nwk", RECENT)
            self.reject("duplicate or unknown" if name in ("g", "unknown") else "invalid tree path")
        for newick in (
            "",
            "((A1.z)); extra",
            "(A1.z,A1.z);",
            "(A1.z,A2.g);",
            "(B1.z,foreign);",
            "(A1.z B1.z);",
            "(A1.z:1e999);",
            "(A1.z,);",
            "(A1.z,B1.z)",
            "('A1.z);",
        ):
            with self.subTest(newick=newick):
                with ZipFile(self.zip, "w") as z:
                    z.writestr("g_root.nwk", "(A1.g,A2.g,B1.g,B2.g);")
                    z.writestr("z_root.nwk", newick)
                self.reject()

    def test_cli_and_no_clobber(self):
        panel(self.root, {"g": RECENT})
        args = [
            sys.executable,
            "-I",
            "-B",
            SCRIPT,
            "--panel",
            self.root,
            "--anchors",
            self.root / "anchors",
            "--gene-trees",
            self.zip,
            "--out",
            self.out,
        ]
        subprocess.run(args, check=True)
        self.assertEqual(table(self.out / "pairs.tsv")[0]["state"], "focal")
        files = {p: p.read_bytes() for p in self.out.iterdir()}
        result = subprocess.run(args, capture_output=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn(b"already exists", result.stderr)
        self.assertEqual({p: p.read_bytes() for p in self.out.iterdir()}, files)

    def test_benchmark(self):
        outputs = [self.out, self.root / "repeat"]
        for out in outputs:
            subprocess.run([sys.executable, BENCH, "--seed", "91", "--replicates", "2", "--out", out], check=True)
        for name in ("replicates.tsv", "summary.tsv"):
            self.assertEqual(*(p.joinpath(name).read_bytes() for p in outputs))
        trials = table(self.out / "replicates.tsv")
        rows = {r["scenario"]: r for r in table(self.out / "summary.tsv")}
        for scenario, r in rows.items():
            group = [x for x in trials if x["scenario"] == scenario]
            self.assertEqual([x["replicate"] for x in group], ["1", "2"])
            for k in list(r)[3:]:
                self.assertEqual(int(r[k]), sum(int(x[k]) for x in group))
        for scenario, key in (
            ("recent_shared", "focal"),
            ("ancient_shared", "inherited"),
            ("sister_loss", "ambiguous"),
            ("independent", "same_species"),
        ):
            self.assertEqual(rows[scenario][key], "192")
        self.assertEqual(rows["no_multiplication"]["quartets"], "0")
        self.assertEqual(rows["mixed_ages"]["mixed_ogs"], "16")
        for age in ("focal", "inherited"):
            key = f"min_{age}_only_ogs_after_chromosome"
            self.assertEqual(rows["concentrated"][key], "0")
            self.assertGreater(int(rows["dispersed"][key]), 0)
        for key in ("recent_as_inherited_ogs", "ancient_as_focal_ogs"):
            self.assertGreater(int(rows["misplacement"][key]), 0)


if __name__ == "__main__":
    unittest.main()
