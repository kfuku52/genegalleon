"""End-to-end and signed witness checks for the optional phase audit."""

import csv
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from collections import defaultdict
from itertools import count
from pathlib import Path
from types import SimpleNamespace

TESTS = Path(__file__).resolve().parent
ROOT = TESTS.parents[1]
SCRIPT = ROOT / "workflow/support/wgd_phase_trace.py"
BENCH = TESTS / "benchmark_wgd_phase_trace.py"
sys.path.insert(0, str(TESTS))
import benchmark_wgd_phase_trace as bench  # noqa: E402

trace = bench.trace
sim = bench.simulation
producer = sim.producer


def read(path):
    with path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        if len(set(reader.fieldnames)) != len(reader.fieldnames) or any(None in r or None in r.values() for r in rows):
            raise ValueError(f"malformed table {path}")
        return rows


def artificial(panel, n=12):
    """Two ancestral tests, with different references and opposite daughter order."""
    species = "abcstr"
    bed = panel / "bed"
    bed.mkdir(parents=True)
    with (panel / "hierarchy_branches.tsv").open("w") as f:
        producer.write(f, "branch_id", "descendant_taxa")
        for branch, group in (("focal", "ab"), ("across", "cs"), ("stem", "abcs"), ("wide", "abcst")):
            producer.write(f, branch, ",".join(group))
        for s in species:
            producer.write(f, "tip_" + s, s)
    train = (str(i) for i in count() if producer.is_train(str(i)))
    test = (str(i) for i in count() if not producer.is_train(str(i)))
    records = defaultdict(list)
    ids = {}
    with (panel / "MCL_Orthogroups.tsv").open("w") as out:
        producer.write(out, "Orthogroup", *species)
        for chrom in range(n):
            # On chromosome zero, c and r anchor disjoint intervals carrying different
            # paralogs of the same families. Elsewhere only the left boundaries differ.
            halves = 2 if chrom == 0 else 1
            markers = []
            for h in range(halves):
                for j, copies in enumerate(("01", "01", "0", "1", "0", "1", "01")):
                    occ = {s: [(h, k) for k in copies] for s in "abst"}
                    if not h:
                        occ["c"] = [(h, "0")]
                    if h == halves - 1 and j:
                        occ["r"] = [(h, "0")]
                    markers.append((next(train), 160 if j == 6 else 10 * j, occ))
            # The four entries give retained copies in a, b, s and t respectively.
            for j, pattern in enumerate(
                ("0000", "0100", "0011", "1111", "0001", ("0", "0", "01", "0"), ("0", "01", "0", "0"))
            ):
                og = ids[chrom, j] = next(test)
                occ = {
                    s: [(h, k) for h in range(halves) for k in copies]
                    for s, copies in zip("abst", pattern, strict=True)
                }
                occ.update(c=[(0, "0")], r=[(halves - 1, "0")])
                if not j:
                    occ["a"] *= 2  # Tandems still cast just one vote.
                markers.append((og, 60 + j * 10, occ))
            for og, pos, occ in markers:
                cells = []
                for s in species:
                    genes = []
                    for i, (h, k) in enumerate(occ.get(s, [])):
                        gene = f"{s}_{og}_{i}"
                        name = f"x{n - chrom if s == 'c' else chrom:02d}.{int(k) ^ (s == 's')}"
                        start = h * 200 + pos + i
                        records[s].append((name, start, start + 1, gene))
                        genes.append(gene)
                    cells.append(",".join(genes))
                producer.write(out, og, *cells)
    for s in species:
        with (bed / f"{s}.bed").open("w") as out:
            for item in sorted(records[s]):
                producer.write(out, *item)
    sim.produce(panel)
    return ids


class AuditTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.tmp = Path(temp.name)
        self.panel = self.tmp / "panel"
        self.out = self.tmp / "trace"

    def cli(self, script, *args, salt=0, code=0):
        result = subprocess.run(
            [sys.executable, script, *map(str, args)],
            cwd=self.tmp,
            env=dict(os.environ, PYTHONHASHSEED=str(salt)),
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, code, result.stderr)
        return result

    def audit(self, draws=199):
        args = SimpleNamespace(panel=self.panel, out=self.out, seed=17, permutations=draws)
        return {r["branch_id"]: r for r in trace.run(args)}

    def test_two_ancestors_references_and_physical_identity(self):
        ids = artificial(self.panel)
        rows = self.audit()
        f = rows["focal"]
        self.assertEqual((f["ancestors"], f["supported_ancestors"]), (2, 2))
        self.assertEqual((f["outgroup"], rows["stem"]["outgroup"]), ("c", "r"))
        self.assertEqual((f["phase_score"], rows["stem"]["phase_score"]), (48, 30))
        self.assertAlmostEqual(rows["wide"]["phase_score"], 28)
        self.assertEqual((f["positive_ogs"], f["negative_ogs"], rows["stem"]["zero_ogs"]), (60, 12, 12))
        self.assertEqual([f[k] for k in trace.COUNTS], [72, 66, 55, 60, 55, 44])
        pairs = read(self.out / "comparisons.tsv")
        clades = {
            r["branch_id"]: set(r["descendant_taxa"].split(",")) for r in read(self.panel / "hierarchy_branches.tsv")
        }
        self.assertCountEqual(
            [(r["branch_id"], r["ancestor_id"]) for r in pairs],
            [(b, a) for b in clades for a in clades if clades[b] < clades[a]],
        )
        focal = [r for r in pairs if r["branch_id"] == "focal"]
        self.assertEqual([r["ancestor_id"] for r in focal], ["stem", "wide"])
        self.assertEqual([int(r["reused_ogs"]) for r in focal], [33, 33])
        loci = read(self.out / "loci.tsv")
        overlaps = {
            (r["ancestor_id"], r["og_id"]): r for r in loci if r["row_type"] == "overlap" and r["branch_id"] == "focal"
        }
        self.assertEqual(len(overlaps), 132)
        different = overlaps["stem", ids[0, 0]]
        self.assertEqual((different["score"], different["ancestor_score"]), ("1.0", "1.0"))
        self.assertEqual((different["physical"], different["shared_genes"], different["reused"]), ("0", "[]", "0"))
        negative = overlaps["stem", ids[1, 1]]
        self.assertEqual(
            [negative[k] for k in ("score", "ancestor_score", "physical", "paired", "reused")],
            ["-1.0", "0.0", "1", "0", "0"],
        )
        discordant = overlaps["stem", ids[1, 2]]
        self.assertEqual((discordant["paired"], discordant["ancestor_score"], discordant["reused"]), ("1", "-1.0", "0"))
        good = overlaps["stem", ids[1, 0]]
        self.assertNotEqual(good["region_id"], good["ancestor_region_id"])
        self.assertEqual(len(json.loads(good["shared_genes"])), 3)
        (x, y), (u, v, z) = json.loads(good["witness"])
        for before, after in ((x, u), (y, v)):
            self.assertEqual(before[1:3], after[1:3])
            self.assertNotEqual(before[3], after[3])
            self.assertNotEqual(before[4], after[4])
        self.assertEqual((x[4], y[4]), (0, 0))
        self.assertEqual((u[4], v[4], z[4]), (1, 1, 1))
        self.assertEqual(z[1], "s")
        self.assertEqual(json.loads(overlaps["wide", ids[1, 0]]["witness"])[1][2][1], "t")
        self.assertNotIn(("stem", ids[1, 5]), overlaps)  # Constant s is ineligible.
        self.assertEqual(overlaps["wide", ids[1, 5]]["reused"], "1")

    def test_phase_replication_conservation_and_reproducibility(self):
        sim.generate(self.panel, "nested_one", 17, 8)
        prior = sim.diagnostic.run(SimpleNamespace(panel=self.panel, out=self.tmp / "prior", seed=17, permutations=99))
        again = self.tmp / "again"
        for dest, salt in ((self.out, 1), (again, 811)):
            if dest == again:
                hierarchy = self.panel / "hierarchy_branches.tsv"
                header, *lines = hierarchy.read_text().splitlines()
                with hierarchy.open("w") as f:
                    producer.write(f, header, "assessment", "phase_supported", "outgroup")
                    for line in lines:
                        producer.write(f, line, "ignore", 1, "a")
                links = self.panel / "linkage.tsv"
                header, *lines = links.read_text().splitlines(keepends=True)
                links.write_text(header + "".join(reversed(lines)))
            self.cli(SCRIPT, "--out", dest, "--panel", self.panel, "--permutations", 99, "--seed", 17, salt=salt)
        self.assertEqual({p.name for p in self.out.iterdir()}, {"branches.tsv", "comparisons.tsv", "loci.tsv"})
        for p in self.out.iterdir():
            self.assertEqual(p.read_bytes(), (again / p.name).read_bytes())
        scores, windows = defaultdict(dict), defaultdict(dict)
        links = {
            (r["branch_id"], r["region_id"], r["og_id"], r["species"], r["gene_id"], r["copy_id"])
            for r in read(self.panel / "linkage.tsv")
            if r["role"] == "test"
        }
        for r in read(self.out / "loci.tsv"):
            if r["row_type"] == "score":
                b, og = r["branch_id"], r["og_id"]
                self.assertFalse(producer.is_train(og))
                self.assertNotIn(og, scores[b])
                scores[b][og] = float(r["score"])
                windows[b, r["region_id"]][og] = float(r["score"])
                for side, s, gene, copy, i in json.loads(r["genes"]):
                    self.assertIn((b, r["region_id"], og, s, gene, copy), links)
                    self.assertGreater(json.loads(r["profiles"])[s][0][i], 0)
        for region in read(self.tmp / "prior/regions.tsv"):
            values = windows.pop((region["branch_id"], region["region_id"]), {})
            self.assertEqual(",".join(sorted(values)), region["phase_ogs"])
            if values:
                self.assertAlmostEqual(math.fsum(values.values()), float(region["phase_score"]), places=9)
        self.assertFalse(windows)
        for row, prev in zip(read(self.out / "branches.tsv"), prior, strict=True):
            self.assertTrue({"phase_p", "phase_panel_p", "phase_supported", "phase_ogs", "phase_score"} <= row.keys())
            for k in row.keys() & prev.keys():
                self.assertEqual(row[k], "NA" if prev[k] is None else str(prev[k]), k)
            values = scores[row["branch_id"]].values()
            self.assertEqual(len(values), prev["phase_ogs"])
            self.assertAlmostEqual(math.fsum(values), prev["phase_score"], places=9)
            self.assertEqual(sum(v > 0 for v in values), int(row["positive_ogs"]))
        self.assertLess(min(scores["focal"].values()), 0)
        self.assertIn(0, scores["stem"].values())

    def test_unsupported_exposure_is_still_visible(self):
        artificial(self.panel, 3)
        f = self.audit(1)["focal"]
        self.assertEqual((f["tested_ancestors"], f["supported_ancestors"]), (2, 0))
        self.assertEqual((f["any_reused_ogs"], f["reused_ogs"]), (8, 0))
        self.assertEqual((f["any_positive_physical_ogs"], f["positive_physical_ogs"]), (10, 0))

    def test_positive_totals_cannot_replace_a_signed_triple(self):
        multi = trace.phase.history.multi
        og = next(str(i) for i in count() if not producer.is_train(str(i)))
        ref = SimpleNamespace(test_region={og: 1})

        def locus(left, right):
            sides = [[], []]
            used, genomes = {}, {}
            for side, group in enumerate((left, right)):
                for species, bits in group.items():
                    tracks = {}
                    genomes[species] = producer.Genome()
                    for i, bit in enumerate(bits):
                        block = tracks[i] = multi.Block(species, side, str(i), str(i), 0, 10)
                        used[block] = i
                        if bit == "1":
                            # Deliberately share gene names between species.
                            block.test.add(og)
                            genomes[species].test[str(i)].append(producer.Gene(1, 2, og, str(i)))
                    sides[side].append(tracks)
            grid, ogs = multi.contrast(sides, 5)
            match = SimpleNamespace(grid=grid, ogs=ogs, used=used)
            region = SimpleNamespace(observed=sum(row[i] for i, row in enumerate(grid)))
            w = SimpleNamespace(match=match, region=region)
            return trace.decompose("1", w, ref, genomes)[og]

        focal = locus({"a": "10000"}, {"b": "10000"})
        inside = {"a": "11000", "b": "11000", "c": "10110"}
        positive = locus(inside, {"s": "11000"})
        self.assertTrue(trace.compare(focal, positive).reused)
        # s shares phase 0 but disagrees with both a and b over all five phases.
        # t agrees with both but only on phase 1. Each supports its opposite mean.
        conflict = locus(inside, {"s": "10110", "t": "01000"})
        self.assertGreater(conflict.score, 0)
        self.assertTrue(all(p.agreement > 0 for p in conflict.profiles.values()))
        match = trace.compare(focal, conflict)
        self.assertTrue(match.paired)
        self.assertFalse(match.reused)
        # c on the same side of the ancestral split cannot supply the third gene.
        self.assertFalse(trace.compare(focal, locus(dict.fromkeys("abc", "11000"), {"t": "01000"})).reused)
        constant = locus({"a": "10000", "b": "11111", "c": "10000"}, {"s": "10000"})
        self.assertNotIn("b", constant.profiles)
        self.assertFalse(trace.compare(focal, constant).physical)
        # Identical physical genes, but the ancestor places them on different phases.
        moved = positive._replace(
            genes=tuple(g._replace(gene=str(1 - g.phase)) if g.species == "b" else g for g in positive.genes)
        )
        split = trace.compare(focal, moved)
        self.assertTrue(split.physical)
        self.assertFalse(split.paired)
        self.assertFalse(split.reused)

    def test_no_data_and_missing_beds(self):
        sim.generate(self.panel, "no_multiplication", 17, 0)
        rows = self.audit(9)
        self.assertEqual(len(rows), 6)
        self.assertTrue(all(r["phase_p"] is None and r["positive_ogs"] == r["reused_ogs"] == 0 for r in rows.values()))
        self.assertEqual(read(self.out / "loci.tsv"), [])
        self.assertEqual(len(read(self.out / "comparisons.tsv")), 6)
        self.panel, self.out = self.tmp / "missing", self.tmp / "missing-out"
        sim.generate(self.panel, "missing_sister", 17, 5)
        rows = self.audit(19)
        self.assertGreater(rows["focal"]["positive_ogs"], 0)
        self.assertEqual(rows["focal"]["any_overlap_ogs"], 0)
        self.assertIsNone(rows["stem"]["phase_p"])

    def test_invalid_panel_no_output_or_clobber(self):
        self.cli(SCRIPT, "--panel", self.tmp, "--out", self.out, code=2)
        artificial(self.panel, 2)
        for file, column, replacement in (
            ("linkage", "gene_id", "wrong"),
            ("regions", "intervals", "[]"),
            ("branches", "shuffle_seed", "7"),
            ("branches", "outgroup", "r"),
        ):
            path = self.panel / (file + ".tsv")
            original = path.read_text()
            header, *data = original.splitlines()
            i = next(i for i, line in enumerate(data) if file != "linkage" or line.endswith("\ttest"))
            parts = data[i].split("\t")
            parts[header.split("\t").index(column)] = replacement
            data[i] = "\t".join(parts)
            path.write_text("\n".join([header, *data]) + "\n")
            with self.assertRaises(ValueError):
                self.audit(1)
            self.assertFalse(self.out.exists())
            path.write_text(original)
        with self.assertRaisesRegex(ValueError, "inconsistent phase score"):
            trace.check_sum({}, 1.0, "broken")
        for script, extra in ((SCRIPT, ["--panel", self.panel]), (BENCH, [])):
            help_text = self.cli(script, "--help").stdout
            for flag in ("--permutations", "--out", "--seed", "--panel" if script == SCRIPT else "--replicates"):
                self.assertIn(flag, help_text)
            for flag in ["--permutations"] if script == SCRIPT else ["--permutations", "--replicates"]:
                error = self.cli(script, *extra, flag, 0, "--out", self.out, code=2)
                self.assertIn("positive", error.stderr)
                self.assertFalse(self.out.exists())
            self.cli(script, *extra, "--out", self.panel, code=2)

    def test_benchmark_totals_and_serial_reuse(self):
        self.cli(BENCH, "--out", self.out, "--seed", 17, "--replicates", 2, "--permutations", 99)
        rows = read(self.out / "replicates.tsv")
        totals = read(self.out / "summary.tsv")
        self.assertEqual([r["scenario"] for r in totals], list(sim.SCENARIOS))
        self.assertEqual(len({r[k] for r in rows for k in ("seed", "permutation_seed")}), 2 * len(rows))
        for total in totals:
            sample = [r for r in rows if r["scenario"] == total["scenario"]]
            self.assertEqual(len(sample), 2)
            for key in bench.TOTALS:
                self.assertEqual(sum(int(r[key]) for r in sample), int(total[key]))
            denom = int(total["positive_physical_ogs"])
            ratio = int(total["reused_ogs"]) / denom if denom else None
            self.assertEqual(total["reused_of_positive_physical"], str(ratio) if denom else "NA")
        cases = {r["scenario"]: r for r in totals}
        for name in ("ancestor_only", "nested_one", "nested_both", "ancestor_loss"):
            self.assertGreater(int(cases[name]["reused_ogs"]), 0)
        self.assertGreater(int(cases["independent_sister"]["any_reused_ogs"]), 0)
        for name in ("independent_sister", "missing_sister", "no_multiplication", "concentrated_sister"):
            self.assertEqual(cases[name]["reused_ogs"], "0")
        self.assertEqual(cases["no_multiplication"]["reused_of_positive"], "NA")


if __name__ == "__main__":
    unittest.main()
