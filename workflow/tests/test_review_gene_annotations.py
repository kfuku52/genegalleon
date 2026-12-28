#!/usr/bin/env python3
"""Offline stdlib tests for the read-only annotation review command."""

import csv
import gzip
import importlib
import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

SUPPORT = Path(__file__).resolve().parents[1] / "support"
sys.path.insert(0, str(SUPPORT))
review = importlib.import_module("review_gene_annotations")


def projection(length, reason=None, **extra):
    result = dict(source="existing", source_gene="g", source_transcript="t",
                  length=length, blocks=[[10, 10 + length]] if length else [])
    if reason is not None:
        result["reason"] = reason
    return {**result, **extra}


def transcript(five, three, detail="missing_prediction", tid="t"):
    # transcript_utrs.complete emits both choices and the per-side evaluations.
    coarse = detail if detail in ("mapped", "missing_prediction") else "no_unique_coding_overlap"
    return dict(species="Species_name", gene_id="g", transcript_id=tid,
                utr5=five, utr3=three, candidates={"5": [five], "3": [three]},
                native_status=coarse, native_correspondence=dict(status=detail, candidates=[]),
                annotation_basis="projected_longest_per_side", exon_path_basis="declared_or_cds_derived")


def feature(attrs):
    return f"chr1\tsource\tmRNA\t1\t90\t.\t+\t.\t{attrs}\n"


class ReviewTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def write(self, name, text):
        path = self.directory / name
        data = text.encode("utf-8")
        path.write_bytes(gzip.compress(data) if name.endswith(".gz") else data)
        return str(path)

    def run_cli(self, *args):
        def snapshot():
            return {p.name: p.read_bytes() for p in self.directory.iterdir()}

        before = snapshot()
        result = subprocess.run([sys.executable, "-B", str(SUPPORT / "review_gene_annotations.py"), *args],
                                cwd=self.directory, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, "")
        self.assertEqual(snapshot(), before)
        lines = result.stdout.splitlines()
        self.assertEqual(lines[0].split("\t"), list(review.COLUMNS))
        self.assertTrue(all(len(line.split("\t")) == len(review.COLUMNS) for line in lines))
        return list(csv.DictReader(lines, delimiter="\t"))

    def assert_invalid(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err), self.assertRaises(SystemExit) as caught:
            review.main(args)
        self.assertEqual(caught.exception.code, 2)
        self.assertIn("error:", err.getvalue())
        self.assertNotIn("Traceback", err.getvalue())
        self.assertNotIn("Traceback", out.getvalue())

    def test_missing_sides_preserve_reasons_and_identity(self):
        absent = projection(0, "no_source_utr")
        present = projection(12)
        records = [
            transcript(absent, projection(0, "no_candidate"), tid="both"),
            transcript(absent, present, tid="left"),
            transcript(present, projection(0, "boundary_outside_donor"), tid="right"),
            transcript(present, present, tid="complete"),
        ]
        records[1].update(final_gene_id="published", final_exported=False)
        rows = self.run_cli("--utr-audit", self.write("audit.json", json.dumps(records, indent=2)))
        self.assertEqual([r["transcript_id"] for r in rows], ["both", "left", "right"])
        self.assertEqual([r["missing_ends"] for r in rows], ["both", "5prime", "3prime"])
        self.assertEqual((rows[0]["species"], rows[0]["gene_id"]), ("Species_name", "g"))
        self.assertEqual((rows[0]["utr5_reason"], rows[0]["utr3_reason"]), ("no_source_utr", "no_candidate"))
        self.assertEqual(rows[0]["issues"], "utr5_no_candidate,utr3_no_candidate")
        self.assertEqual(rows[1]["utr3_length"], "12")
        self.assertFalse(json.loads(rows[1]["evidence"])["final_exported"])
        self.assertEqual(rows[2]["issues"], "utr3_projection")
        self.assertEqual(rows[2]["utr3_reason"], "boundary_outside_donor")
        self.assertIn("reproject to a new output", rows[2]["suggestion"])
        self.assertIn("Changed inputs require a new refinement", rows[2]["suggestion"])
        self.assertNotIn("partial", str(rows).lower())

    def test_chosen_and_losing_trims_with_and_without_retained_bases(self):
        missing = projection(0, "no_source_utr")
        lost = projection(0, "trimmed_at_ambiguous_utr_base", untrimmed_length=16,
                          source="oriongeno", source_transcript="native", source_gene="ng")
        kept = projection(4, "trimmed_at_ambiguous_utr_base", untrimmed_length=25)
        tied = transcript(missing, kept, "mapped")
        tied["candidates"]["5"].append(lost)
        full = transcript(kept, projection(9), tid="full")
        full["candidates"]["3"].append(projection(2, "trimmed_at_ambiguous_utr_base", untrimmed_length=7))
        records = [tied, full, transcript(projection(2), lost, "mapped", "zero")]
        rows = self.run_cli("--utr-audit", self.write("Species_name.json.gz", json.dumps(records)))
        self.assertEqual([r["missing_ends"] for r in rows], ["5prime", "none", "3prime"])
        self.assertEqual(rows[0]["utr5_reason"], "no_source_utr")
        self.assertEqual(rows[0]["issues"], "utr5_ambiguity_trim,utr3_ambiguity_trim")
        self.assertEqual(rows[1]["issues"], rows[0]["issues"])
        self.assertIn("ambiguous exonic", rows[0]["suggestion"])
        evidence = json.loads(rows[0]["evidence"])
        self.assertEqual(evidence["utr5"]["other_candidates"], [lost])
        self.assertEqual(evidence["utr3"]["untrimmed_length"], 25)
        self.assertEqual(rows[0]["utr3_length"], "4")
        self.assertEqual(rows[2]["utr3_length"], "0")
        self.assertEqual(rows[2]["issues"], "utr3_ambiguity_trim")

    def test_correspondence_detail_and_competing_loci(self):
        statuses = ["missing_prediction", "no_native_prediction_on_contig", "no_coding_overlap",
                    "opposite_strand_coding_overlap", "overlap_assigned_to_other_gene",
                    "ambiguous_coding_overlap", "mapped"]
        records = [transcript(projection(0, "no_source_utr"), projection(3), s, f"t{i}")
                   for i, s in enumerate(statuses)]
        candidate = dict(transcript_id="native", basis="ambiguous_coding_overlap",
                         assigned_gene=None, overlapping_genes=["g", "other"])
        records[5]["native_correspondence"]["candidates"].append(candidate)
        rows = self.run_cli("--utr-audit", self.write("audit.json", json.dumps(records)))
        self.assertEqual([r["native_correspondence"] for r in rows], statuses)
        self.assertEqual(len({r["suggestion"] for r in rows}), len(statuses))
        self.assertEqual(rows[5]["native_status"], "no_unique_coding_overlap")
        self.assertEqual(json.loads(rows[5]["evidence"])["native_candidates"], [candidate])
        self.assertIn("competing loci", rows[5]["suggestion"])

    def test_structure_and_unexportable_are_not_zero_lengths(self):
        ids = dict(species="S", gene_id="g", transcript_id="t")
        records = [dict(ids, status="unsupported_structure", reason="utr_outside_exons"),
                   dict(ids, status="unexportable", transcript_id="u")]
        rows = self.run_cli("--utr-audit", self.write("audit.json", json.dumps(records)))
        self.assertEqual([r["issues"] for r in rows], ["unsupported_structure", "unexportable"])
        self.assertEqual(json.loads(rows[0]["evidence"])["reason"], "utr_outside_exons")
        for row in rows:
            for key in ("missing_ends", "utr5_length", "utr3_length", "native_correspondence"):
                self.assertEqual(row[key], "")

    def test_gff_decodes_once_after_splitting_and_stops_at_fasta(self):
        gff = "##gff-version 3\n# product=AT1G12345\n"
        gff += feature("ID=t%3B1;Parent=g%2Ca,g2;product=K+%20AT1G12345.2%3b%20C2%2C%20domain;Note=x")
        gff += feature("Parent=p;product=kinase,ABC%20FAMILY;product=LOC_Os01g12345%20homolog;")
        gff += feature("ID=clean;product=C2%20domain-containing%20protein;Note=AT1G01010%3B")
        gff += feature("ID=ok;product=ABC1%253B;Name=family")
        gff += feature("ID=c;product=A%09B%0A%3D%3B%0Dend")
        gff += "##FASTA\n>chr1\nACTG\n" + feature("ID=ignore;product=domain")
        rows = self.run_cli("--gff", self.write("a.gff3.gz", gff))
        self.assertEqual(len(rows), 4)
        self.assertEqual(rows[0]["feature_id"], "t;1")
        self.assertEqual(rows[0]["product"], "K+ AT1G12345.2; C2, domain")
        self.assertEqual(rows[0]["issues"], "locus_like_id,decoded_semicolon,bare_domain")
        evidence = json.loads(rows[0]["evidence"])
        self.assertEqual(evidence["parents"], ["g,a", "g2"])
        self.assertEqual(evidence["line"], 3)
        self.assertEqual(evidence["locus_ids"], ["AT1G12345.2"])
        self.assertEqual(rows[1]["issues"], "bare_family")
        self.assertEqual(rows[2]["issues"], "locus_like_id")
        self.assertEqual(rows[3]["product"], r"A\tB\n=;\rend")

    def test_both_inputs_are_independent_and_clean_run_has_only_header(self):
        audit = self.write("audit.json", json.dumps([transcript(projection(0, "no_source_utr"), projection(3))]))
        gff = self.write("a.gff3", feature("ID=other;product=similar%20to%20LOC123456"))
        rows = self.run_cli("--gff3", gff, "--utr-audit", audit)
        self.assertEqual([r["kind"] for r in rows], ["utr", "product"])
        self.assertEqual(rows[1]["feature_id"], "other")
        self.assertEqual(rows[1]["gene_id"], "")
        clean = feature(".") + feature("ID=g;product=kinase%20family%20protein")
        self.assertEqual(self.run_cli("--gff", self.write("clean.gff3", clean)), [])

    def test_invalid_cli_and_files(self):
        self.assert_invalid()
        self.assert_invalid("--gff", str(self.directory / "missing"))
        for text in ("", "# empty", "##gff-version 2\n" + feature("."), "a\tb", feature("not-an-attribute"),
                     feature("product=bad%2"), feature("product=%ff"), feature("product="),
                     feature("ID=x").replace("\t90\t", "\t0\t")):
            with self.subTest(gff=text):
                self.assert_invalid("--gff", self.write("bad.gff3", text))
        broken = self.directory / "bad.gz"
        for raw in (b"not gzip", gzip.compress(b"[]")[:-5]):
            broken.write_bytes(raw)
            self.assert_invalid("--utr-audit", str(broken))

    def test_malformed_or_older_audits_are_never_missing_end_calls(self):
        for text in ("", "{}", "[", "[1]", "[{}]", "[]x", "[{},]", '[{"a":1,"a":2}]', '[{"x":NaN}]'):
            with self.subTest(json=text):
                self.assert_invalid("--utr-audit", self.write("bad.json", text))
        good = transcript(projection(0, "no_source_utr"), projection(2))
        for bad in (dict(good, utr3=None), dict(good, utr5={}), dict(good, utr5=projection(0)),
                    dict(good, native_status="mapped"), dict(good, native_correspondence={}),
                    dict(good, annotation_basis="legacy"),
                    {k: v for k, v in good.items() if k != "native_correspondence"},
                    dict(good, candidates={"5": [projection(2)], "3": []}),
                    dict(good, utr3=projection(2, "no_source_utr")),
                    dict(good, candidates={"5": [None], "3": []}), dict(good, status="unknown"),
                    dict(good, gene_id=""), dict(good, utr5=projection(0, "trimmed_at_ambiguous_utr_base")),
                    {k: v for k, v in good.items() if k != "utr3"}):
            with self.subTest(keys=list(bad)):
                self.assert_invalid("--utr-audit", self.write("bad.json", json.dumps([bad])))
        for length in (-1, True, 0.5, "0", None):
            with self.subTest(length=length):
                bad = dict(good, utr5={"length": length, "reason": "no_source_utr"})
                self.assert_invalid("--utr-audit", self.write("bad.json", json.dumps([bad])))
        for reason in (False, 0, [], {}):
            with self.subTest(reason=reason):
                bad = dict(good, utr3=projection(2, reason))
                self.assert_invalid("--utr-audit", self.write("bad.json", json.dumps([bad])))

    def test_incremental_single_line_array_handles_chunk_boundaries(self):
        class BoundedReader(io.StringIO):
            def read(self, size=-1):
                if size < 0:
                    raise AssertionError("unbounded read")
                return super().read(min(size, 37))

        record = transcript(projection(2), projection(0, "no_source_utr"), tid='λ"}\\' * 60)
        stream = BoundedReader(json.dumps([record] * 100))
        rows = review.review_audit(stream)
        self.assertEqual(next(rows)["transcript_id"], record["transcript_id"])
        self.assertLess(stream.tell(), len(stream.getvalue()) // 2)
        self.assertEqual(sum(1 for _ in rows), 99)
        for tail in ("", ",]", "] extra", " {}]"):
            with self.subTest(tail=tail), self.assertRaises(ValueError):
                list(review.audit_records(BoundedReader("[" + json.dumps(record) + tail)))


if __name__ == "__main__":
    unittest.main()
